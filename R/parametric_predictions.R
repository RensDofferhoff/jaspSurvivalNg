# Pure-R prediction, scenario, conditioning, custom-prediction (`manual`,
# `dataset`, secondary `predictionData`), probability-paper, density/component,
# contour, and residual computation helpers for `ParametricSurvivalAnalysis`
# and `ParametricMixtureSurvivalAnalysis`. Zero `ggplot2` / `scales` / disk I/O.

# ---- Shared Plot & Grid Utilities -------------------------------------------

.sap_plot_subgroup_fits <- function(fit_list) {
  keys <- vapply(fit_list, function(m) attr(m, "subgroup"), character(1L))
  fit_list[!duplicated(keys)]
}

.sap_plot_time_fit <- function(fit_list) {
  m <- fit_list[[1L]]
  attr(m, "dataset") <- .sap_safe_rbind(lapply(fit_list, function(x) attr(x, "dataset")))
  m
}

.sap_plot_observed_dataset <- function(fit) {
  ds <- attr(fit, "plotDataset", exact = TRUE)
  if (is.null(ds)) attr(fit, "dataset", exact = TRUE) else ds
}

.sap_plot_level_label <- function(level, fit, options, output) {
  if (!.sap_merge_plots_across_subgroups(options, output)) return(level)
  sg <- attr(fit, "subgroupLabel")
  ifelse(is.na(level) | !nzchar(level), sg, paste(sg, level, sep = " | "))
}

.sap_plot_pred_matrix <- function(predictions) {
  do.call(cbind, lapply(predictions, function(x) x[["est"]]))
}

.sap_adaptive_plot_times <- function(times, evaluate, x_transform = identity, x_inverse = identity,
                                     y_transform = identity, limits = NULL, minimum = 17L,
                                     maximum = 161L, anchors = numeric(0), scout_count = 129L) {
  xr <- try(x_transform(range(times)), silent = TRUE)
  if (inherits(xr, "try-error") || any(!is.finite(xr)) || diff(xr) <= 0) return(times)
  unif <- try(x_inverse(seq(xr[1L], xr[2L], length.out = scout_count)), silent = TRUE)
  if (inherits(unif, "try-error") || any(!is.finite(unif))) return(times)
  unif[c(1L, scout_count)] <- range(times)
  anchors <- anchors[is.finite(anchors) & anchors >= min(times) & anchors <= max(times)]
  scouts <- sort(unique(c(times, anchors, unif)))
  x <- try(x_transform(scouts), silent = TRUE)
  if (inherits(x, "try-error") || any(!is.finite(x))) return(times)
  keep_u <- !duplicated(x)
  scouts <- scouts[keep_u]
  x <- x[keep_u]
  raw <- try(evaluate(scouts), silent = TRUE)
  if (inherits(raw, "try-error") || !is.matrix(raw) || !is.numeric(raw) || nrow(raw) != length(scouts) || ncol(raw) == 0L) {
    return(times)
  }
  if (any(!is.finite(raw))) return(times)

  sel <- try({
    y <- y_transform(raw)
    if (is.function(limits)) limits <- limits(raw)
    if (anyNA(y) || (any(is.infinite(y)) && is.null(limits))) stop("invalid", call. = FALSE)
    if (!is.null(limits)) {
      limits <- range(limits) + c(-0.05, 0.05) * diff(range(limits))
      y[is.infinite(y) & y < 0] <- limits[1L]
      y[is.infinite(y) & y > 0] <- limits[2L]
    }
    clip_fn <- function(z) if (is.null(limits)) z else pmin(pmax(z, limits[1L]), limits[2L])
    actual <- clip_fn(y)
    span <- diff(range(actual))
    retained <- sort(unique(match(x_transform(unif[seq(1L, scout_count, length.out = minimum)]), x)))
    retained <- retained[!is.na(retained)]
    if (!is.null(limits)) {
      cross <- unique(unlist(lapply(limits, function(edge) {
        which(rowSums((y[-nrow(y), , drop = FALSE] < edge) != (y[-1L, , drop = FALSE] < edge)) > 0L)
      })))
      retained <- sort(unique(c(retained, cross, cross + 1L)))
      retained <- retained[retained >= 1L & retained <= length(scouts)]
    }
    if (length(retained) > maximum) return(times)
    while (span > 0 && length(retained) < maximum) {
      chord <- vapply(seq_len(ncol(y)), function(j) stats::approx(x[retained], y[retained, j], xout = x)$y, numeric(length(x)))
      err <- apply(abs(clip_fn(chord) - actual), 1L, max)
      err[retained] <- 0
      worst <- which.max(err)
      if (err[worst] <= 0.001 * span) break
      retained <- sort(c(retained, worst))
    }
    scouts[retained]
  }, silent = TRUE)
  if (inherits(sel, "try-error")) times else sel
}

.sap_plot_feature_times <- function(fit_list, times) {
  tail_p <- 10^seq(-6, -1, length.out = 21L)
  probs <- sort(unique(c(seq(0.005, 0.995, length.out = 41L), tail_p, 1 - tail_p)))
  anchors <- lapply(fit_list, function(m) {
    mix <- attr(m, "mixture", exact = TRUE)
    if (!is.null(mix)) {
      return(.sapm_component_plot_times(m, .sapm_family(mix[["family"]]), mix[["components"]], times, probs))
    }
    unlist(lapply(.sap_summary_predictions(m, type = "quantile", quantiles = probs, ci = FALSE), `[[`, "est"), use.names = FALSE)
  })
  anc <- unlist(anchors, use.names = FALSE)
  anc[is.finite(anc) & anc >= min(times) & anc <= max(times)]
}

# ---- Prediction Roles, Titles, Evaluation Grids & Axis Transforms -----------

.sap_selected_lifetime_summaries <- function(options) {
  sel <- vapply(.sap_lifetime_summary_options, function(nm) isTRUE(options[[nm]]), logical(1L))
  c("quantile", "median", "mean")[sel]
}

.sap_relative_measure <- function(measure) measure %in% c("timeRatio", "relativeSurvivalTime")

.sap_model_pred_axes <- function(options) {
  axes <- if (identical(options[["predictionsOutputPlotType"]], "contour")) {
    c(unlist(options[["predictionsContourXAxis"]], use.names = FALSE),
      unlist(options[["predictionsContourYAxis"]], use.names = FALSE))
  } else {
    unlist(options[["predictionsXAxisVariables"]], use.names = FALSE)
  }
  axes[!is.na(axes) & nzchar(axes)]
}

.sap_pred_contour_ready <- function(options) {
  axes <- .sap_model_pred_axes(options)
  length(axes) == 2L && length(unique(axes)) == 2L && all(axes %in% options[["covariates"]])
}

.sap_relative_life_available <- function(options) {
  if (!identical(options[["predictionsPredictFor"]], "variables")) return(FALSE)
  axes <- .sap_model_pred_axes(options)
  length(axes) > 0L && !(options[["predictionsLifetimeTimeId"]] %in% axes) &&
    identical(options[["predictionsOutputPlotType"]], "standard")
}

.sap_model_pred_active <- function(options) {
  if (!identical(options[["predictionsPredictFor"]], "variables")) return(FALSE)
  if (!(isTRUE(options[["predictionsOutputPlot"]]) || isTRUE(options[["predictionsOutputTable"]])) ||
      length(.sap_model_pred_axes(options)) == 0L) {
    return(FALSE)
  }
  if (identical(options[["predictionsOutputPlotType"]], "contour") && !.sap_pred_contour_ready(options)) {
    return(FALSE)
  }
  measures <- .sap_model_prediction_options
  if (!.sap_relative_life_available(options)) {
    measures <- setdiff(measures, c("predictionsOutcomeTimeRatio", "predictionsOutcomeRelativeSurvivalTime"))
  }
  if (length(.sap_selected_lifetime_summaries(options)) == 0L) {
    measures <- setdiff(measures, c("predictionsOutcomeSurvivalTime", "predictionsOutcomeTimeRatio", "predictionsOutcomeRelativeSurvivalTime"))
  }
  any(vapply(measures, function(nm) isTRUE(options[[nm]]), logical(1L)))
}

.sap_model_pred_time_role <- function(options) {
  tid <- options[["predictionsLifetimeTimeId"]]
  if (tid %in% options[["predictionsXAxisVariables"]]) return("x")
  if (tid %in% options[["predictionsSeparateLines"]]) return("lines")
  if (tid %in% options[["predictionsSeparatePlots"]]) return("panels")
  "lines"
}

.sap_prediction_title <- function(type, options, measure = type) {
  if (type %in% c("mean", "median")) {
    if (.sap_relative_measure(measure)) {
      if (identical(measure, "timeRatio")) {
        return(if (identical(type, "mean")) "Mean Time Ratio" else "Median Time Ratio")
      }
      return(if (identical(type, "mean")) "Mean Acceleration Factor" else "Median Acceleration Factor")
    }
    return(if (identical(type, "mean")) "Mean Survival Time" else "Median Survival Time")
  }
  if (.sap_relative_measure(measure)) {
    return(if (identical(measure, "timeRatio")) "Time Ratio" else "Acceleration Factor")
  }
  if (identical(measure, "failureProbability")) return("Failure Probability")
  switch(
    type,
    "quantile" = "Survival Time",
    "survival" = "Survival Probability",
    "hazard"   = "Hazard",
    "cumhaz"   = "Cumulative Hazard",
    "rmst"     = "Restricted Mean Survival Time",
    type
  )
}

.sap_pred_sequence_settings <- function(options, prefix, maximum, probability = FALSE) {
  defs <- c(From = 0, Step = maximum / 10, To = maximum)
  vals <- vapply(names(defs), function(fld) {
    txt <- trimws(as.character(options[[paste0(prefix, fld)]] %||% "")[1L])
    val <- if (nzchar(txt)) .sap_numeric_expression(txt) else defs[[fld]]
    if (!.sap_finite_numeric(val, expected_length = 1L)) {
      jaspNg::jasp_validation_error("Sequence values must be finite numeric expressions.")
    }
    as.numeric(val)
  }, numeric(1L))
  if (vals[["From"]] < 0 || vals[["To"]] <= vals[["From"]] || vals[["Step"]] <= 0 ||
      (probability && any(vals[c("From", "To")] > 100))) {
    jaspNg::jasp_validation_error(
      if (probability) "Percentile sequences require 0 <= From < To <= 100 and a positive Step."
      else "Time sequences require 0 <= From < To and a positive Step."
    )
  }
  vals
}

.sap_opts_to_pred_quantile <- function(options) {
  grid <- options[["predictionsLifetimePercentilesGrid"]]
  if (identical(grid, "quantiles")) {
    q <- seq(0, 100, length.out = as.integer(options[["predictionsLifetimePercentilesIntervals"]]) + 1L)
  } else if (identical(grid, "sequence")) {
    st <- .sap_pred_sequence_settings(options, "predictionsLifetimePercentiles", 100, probability = TRUE)
    q <- seq(st[["From"]], st[["To"]], by = st[["Step"]])
  } else {
    q <- sort(.sap_clean_custom_numbers(
      options[["predictionsLifetimePercentilesValues"]],
      "Lifetime percentiles must be finite values separated by commas, such as '25, 50, 75'."
    ))
    if (any(q < 0 | q > 100)) jaspNg::jasp_validation_error("Lifetime percentiles must be between 0 and 100.")
  }
  sort(unique(q)) / 100
}

.sap_pred_relative_times <- function(options) {
  pct <- .sap_clean_custom_numbers(
    options[["predictionsTimePercentages"]],
    "Follow-up percentages must be finite values separated by commas, such as '25, 50, 75'."
  )
  if (any(pct < 0 | pct > 100)) jaspNg::jasp_validation_error("Follow-up percentages must be between 0 and 100.")
  sort(unique(pct)) / 100
}

.sap_pred_absolute_times <- function(options) {
  vals <- .sap_clean_custom_numbers(
    options[["predictionsTimeValues"]],
    "Times or horizons must be finite values separated by commas."
  )
  if (any(vals < 0)) jaspNg::jasp_validation_error("Times or horizons must be greater than or equal to 0.")
  sort(unique(vals))
}

.sap_opts_to_pred_time <- function(options, fit, type = "time", plot = FALSE) {
  dataset <- attr(fit, "dataset")
  tm <- .sap_extract_surv_times(dataset, options)
  pos_tm <- tm[is.finite(tm) & tm > 0]
  min_t <- if (length(pos_tm) > 0L) min(pos_tm) else 1e-3
  max_t <- max(tm[is.finite(tm)], na.rm = TRUE)
  if (!is.finite(max_t) || max_t <= 0) max_t <- 1

  log_t <- if (type %in% c("mixtureComponents", "density")) {
    identical(options[[if (identical(type, "density")) "densityPlotXAxisTransformation" else "mixtureComponentPlotXAxisTransformation"]], "log")
  } else {
    isTRUE(plot) && identical(options[["predictionsXAxisTransformation"]], "log")
  }
  n_pts <- if (isTRUE(plot)) 101L else as.integer(options[["predictionsTimeIntervals"]]) + 1L
  grid <- options[["predictionsTimeGrid"]]

  if (identical(grid, "quantiles")) {
    if (log_t) {
      st <- exp(seq(log(min_t), log(max_t), length.out = n_pts))
    } else {
      st <- seq(0, max_t, length.out = n_pts)
      if (!isTRUE(plot) && isTRUE(options[["predictionsRoundTimeTableValues"]])) st <- unique(round(st))
    }
  } else if (identical(grid, "sequence")) {
    steps <- .sap_pred_sequence_settings(options, "predictionsTime", max_t)
    s_from <- steps[["From"]]
    s_to <- steps[["To"]]
    if (log_t && s_from == 0) s_from <- min_t
    if (isTRUE(plot)) {
      st <- if (log_t) exp(seq(log(s_from), log(s_to), length.out = n_pts)) else seq(s_from, s_to, length.out = n_pts)
    } else {
      st <- seq(s_from, s_to, by = steps[["Step"]])
      if (!log_t && isTRUE(options[["predictionsRoundTimeTableValues"]])) st <- unique(round(st))
    }
  } else {
    if (identical(grid, "customRelative")) {
      st <- .sap_pred_relative_times(options) * max_t
    } else {
      raw_tv <- trimws(as.character(options[["predictionsTimeValues"]] %||% "")[1L])
      st <- if (!nzchar(raw_tv) || identical(raw_tv, "0")) c(0.25, 0.5, 0.75) * max_t else .sap_pred_absolute_times(options)
    }
    if (log_t) st[st <= 0] <- min_t
    if (isTRUE(plot) && length(st) > 1L) {
      st <- sort(unique(c(st, seq(min(st), max(st), length.out = n_pts))))
    }
  }
  st
}

.sap_model_pred_at <- function(fit, options, type, time_role, plot = FALSE) {
  if (type %in% c("mean", "median")) return(0)
  if (identical(type, "quantile")) {
    vals <- .sap_opts_to_pred_quantile(options)
    if (isTRUE(plot) && identical(time_role, "x")) {
      pr <- if (identical(options[["predictionsLifetimePercentilesGrid"]], "sequence")) {
        .sap_pred_sequence_settings(options, "predictionsLifetimePercentiles", 100, probability = TRUE)[c("From", "To")] / 100
      } else range(vals)
      if (diff(pr) > 0) vals <- sort(unique(c(vals, seq(pr[1L], pr[2L], length.out = 101L))))
    }
    return(vals)
  }
  if (isTRUE(plot)) options[["predictionsRoundTimeTableValues"]] <- FALSE
  smooth <- isTRUE(plot) && identical(time_role, "x")
  .sap_opts_to_pred_time(options, fit, if (smooth) type else "time", smooth)
}

# Pure-R axis transformation helpers (no `scales` dependency)
.sap_pred_axis_settings <- function(options, variable) {
  if (identical(options[["predictionsOutputPlotType"]], "contour")) {
    pos <- if (identical(variable, unlist(options[["predictionsContourXAxis"]], use.names = FALSE)[1L])) "X" else "Y"
    pfx <- paste0("predictionsCovariateXAxisSettings", pos, "Axis")
    return(list(
      scale = options[[paste0(pfx, "Transformation")]] %||% "none",
      from  = options[[paste0(pfx, "From")]] %||% "",
      to    = options[[paste0(pfx, "To")]] %||% ""
    ))
  }
  if (identical(variable, options[["predictionsLifetimeTimeId"]])) {
    return(list(scale = options[["predictionsXAxisTransformation"]] %||% "none", from = "", to = ""))
  }
  rows <- options[["predictionsCovariateXAxisSettings"]] %||% list()
  if (length(rows) == 0L) return(list(scale = "none", from = "", to = ""))
  vars <- vapply(rows, function(r) as.character(r[["variable"]][[1L]]), character(1L))
  idx <- match(variable, vars)
  if (is.na(idx)) return(list(scale = "none", from = "", to = ""))
  r <- rows[[idx]]
  list(scale = r[["xAxisTransformation"]] %||% "none", from = r[["from"]] %||% "", to = r[["to"]] %||% "")
}

.sap_pred_axis_range <- function(fit, options, variable) {
  s2d <- options[["safeToDisplay"]] %||% list()
  st <- .sap_pred_axis_settings(options, variable)
  vals <- attr(fit, "dataset")[[variable]]
  if (identical(st[["scale"]], "log")) vals <- vals[vals > 0]
  if (length(vals) == 0L) stop("A logarithmic plot range requires positive predictor values.", call. = FALSE)
  bnds <- range(vals, na.rm = TRUE)
  for (i in 1:2) {
    txt <- trimws(as.character(st[[if (i == 1L) "from" else "to"]] %||% "")[1L])
    if (nzchar(txt)) {
      v <- .sap_numeric_expression(txt)
      if (!.sap_finite_numeric(v, expected_length = 1L)) {
        stop(sprintf("The plot range for %s requires finite scalar values.", .sap_decode_name(variable, s2d)), call. = FALSE)
      }
      bnds[i] <- as.numeric(v)
    }
  }
  if (bnds[1L] >= bnds[2L]) {
    stop(sprintf("From must be smaller than To for the plot range of %s.", .sap_decode_name(variable, s2d)), call. = FALSE)
  }
  if (identical(st[["scale"]], "log") && any(bnds <= 0)) {
    stop(sprintf("The logarithmic plot range for %s must be positive.", .sap_decode_name(variable, s2d)), call. = FALSE)
  }
  for (eq_trs in .sap_model_transformations(attr(fit, "modelTerms"))) {
    if (!is.null(eq_trs[[variable]]) && any(.sap_transformation_invalid(bnds, eq_trs[[variable]]))) {
      stop(sprintf("The plot range for %s is outside its fitted transformation's domain.", .sap_decode_name(variable, s2d)), call. = FALSE)
    }
  }
  bnds
}

.sap_pred_term_scale <- function(values, variable, spec, plot_range = range(values), weights, s2d = list()) {
  lbl <- .sap_decode_name(variable, s2d)
  if (is.null(spec)) {
    return(list(name = "identity", transform = identity, inverse = identity, title = lbl, specification = NULL, logarithmic = FALSE))
  }
  kind <- spec[["transformation"]]
  if (!identical(kind, "arrhenius")) spec[["temperatureUnit"]] <- NULL
  if (kind %in% c("polynomial", "naturalSpline", "eyring")) {
    stop("Polynomial, spline and Eyring specifications contain multiple model terms. Choose Linear or Log for this axis.", call. = FALSE)
  }
  ex <- switch(kind, reciprocal = -1, customExponent = , root = spec[["powerExponent"]], NULL)
  if (!is.null(ex)) {
    signed <- (identical(kind, "root") && .sap_odd_root(spec)) || (identical(kind, "customExponent") && abs(ex) %% 2 == 1)
    if ((!signed || ex < 0) && min(plot_range) < 0 && max(plot_range) > 0) {
      stop("This model-term transformation is not invertible across the displayed predictor range. Choose Linear or Log.", call. = FALSE)
    }
    neg <- max(plot_range) <= 0
    if (!signed) spec[["negativeBranch"]] <- neg
    tr_fn <- function(x) if (signed) sign(x) * abs(x)^ex else x^ex
    inv_fn <- function(x) if (signed) sign(x) * abs(x)^(1 / ex) else if (neg) -abs(x)^(1 / ex) else x^(1 / ex)
    title <- if (identical(kind, "reciprocal")) sprintf("1 / %s", lbl) else .sap_transformation_label(lbl, spec)
  } else if (kind %in% c("power", "customPower")) {
    base <- if (identical(kind, "customPower")) spec[["logBase"]] else exp(1)
    mult <- if (identical(kind, "customPower")) spec[["logMultiplier"]] else 1
    tr_fn <- function(x) mult * log(x, base = base)
    inv_fn <- function(x) base^(x / mult)
    title <- .sap_transformation_label(lbl, spec)
  } else if (identical(kind, "arrhenius")) {
    u <- spec[["temperatureUnit"]]
    kb <- spec[["boltzmannConstant"]]
    tr_fn <- function(x) 1 / (kb * .sap_kelvin(x, u))
    inv_fn <- function(x) {
      kel <- 1 / (kb * x)
      switch(u, kelvin = kel, celsius = kel - 273.15, fahrenheit = (kel - 273.15) * 9 / 5 + 32)
    }
    title <- sprintf("1 / (k_B %s) (eV^-1)", lbl)
  } else if (identical(kind, "scale")) {
    ctr <- .sap_weighted_mean(values, weights)
    dev <- .sap_weighted_sd(values, weights)
    spec[["center"]] <- ctr
    spec[["deviation"]] <- dev
    tr_fn <- function(x) (x - ctr) / dev
    inv_fn <- function(x) x * dev + ctr
    title <- sprintf("Standardized %s", lbl)
  } else {
    tr_fn <- identity
    inv_fn <- identity
    title <- lbl
  }
  spec[intersect(names(spec), c("logBaseExpression", "logMultiplierExpression", "powerExponentExpression", "rootDegreeExpression"))] <- NULL
  list(name = "modelTerm", transform = tr_fn, inverse = inv_fn, title = title, specification = spec, logarithmic = FALSE)
}

.sap_pred_axis_scale <- function(fit_list, variable, scale, time_axis = FALSE, options = NULL) {
  s2d <- if (!is.null(options)) options[["safeToDisplay"]] %||% list() else list()
  if (identical(scale, "none")) return(NULL)
  if (identical(scale, "log")) {
    return(list(name = "log10", transform = log10, inverse = function(x) 10^x, title = NULL, logarithmic = TRUE))
  }
  if (isTRUE(time_axis)) return(NULL)
  mappings <- unlist(lapply(fit_list, function(m) {
    terms <- attr(m, "modelTerms")
    eqs <- c(list(terms), terms[["ancillaryEquations"]])
    eqs <- Filter(function(eq) variable %in% unlist(eq[["components"]], use.names = FALSE), eqs)
    pr <- if (is.null(options)) range(attr(m, "dataset")[[variable]]) else .sap_pred_axis_range(m, options, variable)
    lapply(eqs, function(eq) {
      .sap_pred_term_scale(attr(m, "dataset")[[variable]], variable, eq[["transformations"]][[variable]],
                           pr, m[["data"]][["m"]][["(weights)"]] %||% rep(1.0, nrow(attr(m, "dataset"))), s2d)
    })
  }), recursive = FALSE)
  if (length(mappings) == 0L) stop("The selected predictor has no fitted model term. Choose Linear or Log.", call. = FALSE)
  if (!all(vapply(mappings, function(mp) identical(mp[["specification"]], mappings[[1L]][["specification"]]), logical(1L)))) {
    stop("The displayed models use different transformations for this predictor. Choose Linear or Log.", call. = FALSE)
  }
  mappings[[1L]]
}

.sap_pred_axis_plot_grid <- function(fit, options, variable, number) {
  st <- .sap_pred_axis_settings(options, variable)
  bnds <- .sap_pred_axis_range(fit, options, variable)
  ax <- .sap_pred_axis_scale(list(fit), variable, st[["scale"]], options = options)
  if (is.null(ax)) return(seq(bnds[1L], bnds[2L], length.out = number))
  if (isTRUE(ax[["logarithmic"]])) {
    bnds <- bnds[bnds > 0]
    if (length(bnds) < 2L) stop("A logarithmic axis requires positive predictor values.", call. = FALSE)
  }
  tr <- ax[["transform"]](range(bnds))
  ax[["inverse"]](seq(tr[1L], tr[2L], length.out = number))
}

# ---- Conditioning & Scenarios -----------------------------------------------

.sap_pred_table_variables <- function(options) {
  vars <- if (identical(options[["predictionsOutputPlotType"]], "contour")) {
    c(.sap_model_pred_axes(options), options[["predictionsContourSeparateLines"]], options[["predictionsContourSeparatePlots"]])
  } else {
    c(.sap_model_pred_axes(options), options[["predictionsSeparateLines"]], options[["predictionsSeparatePlots"]])
  }
  setdiff(unique(unlist(vars, use.names = FALSE)), options[["predictionsLifetimeTimeId"]])
}

.sap_pred_used_variables <- function(options, x_var = options[["predictionsXAxisVariables"]]) {
  if (identical(options[["predictionsOutputPlotType"]], "contour")) return(.sap_pred_table_variables(options))
  setdiff(unique(c(x_var, options[["predictionsSeparateLines"]], options[["predictionsSeparatePlots"]])),
          options[["predictionsLifetimeTimeId"]])
}

.sap_custom_pred_manual <- function(columns, variables) {
  if (length(columns) == 0L) stop("Add at least one observation to the prediction input table.", call. = FALSE)
  rows <- length(columns[[1L]][["values"]])
  if (length(variables) == 0L) return(data.frame(row.names = seq_len(rows)))
  col_rows <- vapply(columns, function(c_) length(c_[["values"]]), integer(1L))
  if (length(columns) != length(variables) || any(col_rows != rows)) {
    stop("The prediction input table does not match the predictors.", call. = FALSE)
  }
  df <- as.data.frame(lapply(columns, function(c_) as.character(unlist(c_[["values"]], use.names = FALSE))), stringsAsFactors = FALSE)
  names(df) <- variables
  df
}

.sap_pred_custom_values <- function(options) {
  vars <- .sap_options_variables(options)
  vals <- stats::setNames(rep("", length(vars)), vars)
  unassigned <- setdiff(vars, .sap_pred_table_variables(options))
  if (!identical(options[["predictionsUnassignedReferenceValues"]], "custom") || length(unassigned) == 0L) return(vals)
  raw_tbl <- options[["predictionsUnassignedReferenceValuesCustomValues"]]
  if (length(raw_tbl) == 0L) return(vals)
  df <- .sap_custom_pred_manual(raw_tbl, unassigned)
  if (nrow(df) != 1L) stop("Custom reference values require exactly one row.", call. = FALSE)
  vals[unassigned] <- vapply(df, function(v) trimws(v[1L]), character(1L))
  vals
}

.sap_pred_reference_value <- function(value, variable, options, weights, ref_level) {
  s2d <- options[["safeToDisplay"]] %||% list()
  mode <- options[["predictionsUnassignedReferenceValues"]]
  if (identical(mode, "population")) return(value[1L])
  txt <- .sap_pred_custom_values(options)[[variable]] %||% ""
  if (is.factor(value)) {
    lv <- if (identical(mode, "custom") && nzchar(txt)) txt else ref_level
    if (!(lv %in% levels(value))) {
      stop(sprintf("Reference value for %s must be an existing factor level.", .sap_decode_name(variable, s2d)), call. = FALSE)
    }
    return(factor(lv, levels = levels(value), ordered = is.ordered(value)))
  }
  num <- if (identical(mode, "reference")) {
    0
  } else if (identical(mode, "custom") && nzchar(txt)) {
    .sap_numeric_expression(txt)
  } else {
    .sap_weighted_mean(value, weights)
  }
  if (!.sap_finite_numeric(num, expected_length = 1L)) {
    stop(sprintf("Reference value for %s must be one finite number or expression.", .sap_decode_name(variable, s2d)), call. = FALSE)
  }
  as.numeric(num)
}

.sap_pred_marginal_factors <- function(fit, options, used) {
  if (identical(options[["predictionsUnassignedReferenceValues"]], "reference")) return(character(0))
  training <- attr(fit, "dataset")
  vars <- setdiff(.sap_model_variables(attr(fit, "modelTerms")), used)
  facs <- vars[vapply(training[vars], is.factor, logical(1L))]
  if (identical(options[["predictionsUnassignedReferenceValues"]], "custom")) {
    vals <- .sap_pred_custom_values(options)
    facs <- facs[!nzchar(vals[facs])]
  }
  facs
}

.sap_pred_condition_design <- function(fit, data, options, used) {
  s2d <- options[["safeToDisplay"]] %||% list()
  if (fit[["ncovs"]] == 0L) return(matrix(numeric(0), nrow = nrow(data), ncol = 0L))
  facs <- .sap_pred_marginal_factors(fit, options, used)
  training <- attr(fit, "dataset")
  grid <- if (length(facs) > 0L) {
    expand.grid(lapply(training[facs], levels), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  } else {
    data.frame(.grid = 1L)
  }
  rows <- rep(seq_len(nrow(data)), each = nrow(grid))
  expanded <- data[rows, , drop = FALSE]
  for (v in facs) {
    expanded[[v]] <- factor(rep(grid[[v]], nrow(data)), levels = levels(training[[v]]), ordered = is.ordered(training[[v]]))
  }
  for (trs in .sap_model_transformations(attr(fit, "modelTerms"))) {
    for (v in names(trs)) {
      if (any(.sap_transformation_invalid(as.numeric(as.character(expanded[[v]])), trs[[v]]))) {
        stop(sprintf("The reference value of %s is outside its transformation domain.", .sap_decode_name(v, s2d)), call. = FALSE)
      }
    }
  }
  nat <- .sap_pred_point_params(fit, newdata = expanded)
  des <- attr(nat, "X")
  avg <- rowsum(des, rows, reorder = FALSE) / nrow(grid)
  rownames(avg) <- NULL
  avg
}

.sap_pred_conditioned_fit <- function(fit, data, options, used) {
  if (identical(options[["predictionsUnassignedReferenceValues"]], "population")) {
    attr(fit, "predictionPopulation") <- .sap_population_designs(fit, data, options, used)
    training <- attr(fit, "dataset")
    tms <- .sap_extract_surv_times(training, options)
    keep <- is.finite(tms) & tms > 0
    attr(fit, "populationAnchor") <- if (any(keep)) log(.sap_frequency_quantile(tms[keep], .sap_case_weights(training, options)[keep], 0.5)) else 0
    attr(fit, "predictionX") <- NULL
    return(fit)
  }
  attr(fit, "predictionPopulation") <- NULL
  attr(fit, "predictionX") <- .sap_pred_condition_design(fit, data, options, used)
  attr(fit, "predictionLabels") <- NULL
  fit
}

.sap_pred_point_summary <- function(fit, data, type, at, transform = identity, fn = NULL) {
  pars <- .sap_pred_point_params(fit, X = attr(fit, "predictionX"))
  pars <- if (is.matrix(pars)) pars[rep(1L, nrow(data)), , drop = FALSE] else do.call(rbind, pars)
  nt <- length(at)
  exp_p <- pars[rep(seq_len(nrow(pars)), each = nt), fit[["dlist"]][["pars"]], drop = FALSE]
  if (is.null(fn)) fn <- .sap_native_pred_fn(fit, type)
  ests <- transform(do.call(fn, c(list(t = rep(at, times = nrow(data)), start = 0), as.list(as.data.frame(exp_p)), fit[["aux"]])))
  res <- lapply(seq_len(nrow(data)), function(i) {
    idx <- (i - 1L) * nt + seq_len(nt)
    data.frame(time = at, est = ests[idx], lcl = NA_real_, ucl = NA_real_)
  })
  attr(res, "X") <- attr(fit, "predictionX")
  res
}

.sap_population_summary <- function(fit, options, type, at, fast = FALSE) {
  msgs <- character(0)
  cap_w <- function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }
  pt <- withCallingHandlers(.sap_population_point_summary(fit, type, at), warning = cap_w)
  ci <- isTRUE(options[["predictionsDisplayConfidenceIntervals"]]) && !isTRUE(fast)
  if (ci && .sap_usable_covariance(fit)) {
    B <- as.integer(options[["confidenceIntervalSimulationDraws"]])
    draws <- .sap_joint_draws(fit, B, if (isTRUE(options[["setSeed"]])) options[["seed"]], options[["simulationContext"]])
    bnds <- withCallingHandlers(
      .sap_pred_bounds(fit, pt, type, NULL, 0, B, draws, identity, options[["simulationContext"]],
                       options[["predictionsDisplayConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]]),
      warning = cap_w
    )
    msgs <- c(msgs, attr(bnds, "predictionWarnings"))
    for (i in seq_along(pt)) {
      cols <- (i - 1L) * length(at) + seq_along(at)
      pt[[i]][["lcl"]] <- bnds["lower", cols]
      pt[[i]][["ucl"]] <- bnds["upper", cols]
    }
  } else if (ci && fit[["npars"]] == 0L && !.sap_constraint_active(fit)) {
    for (i in seq_along(pt)) {
      for (fld in .sap_bound_fields(options[["confidenceIntervalBounds"]])) pt[[i]][[fld]] <- pt[[i]][["est"]]
    }
  }
  if (anyNA(unlist(lapply(pt, `[[`, "est")))) {
    msgs <- c(msgs, "Some population predictions could not be evaluated and are shown as missing.")
  }
  if (any(is.infinite(unlist(lapply(pt, `[[`, "est"))))) {
    msgs <- c(msgs, "Some requested quantities are infinite or exceed numerical range.")
  }
  attr(pt, "predictionWarnings") <- unique(msgs)
  pt
}

.sap_pred_cov_labels <- function(values, variable, s2d = list()) {
  lbls <- format(signif(values, 4L), trim = TRUE)
  if (anyDuplicated(lbls)) lbls <- format(values, digits = 17L, trim = TRUE)
  sprintf("%s = %s", .sap_decode_name(variable, s2d), lbls)
}

.sap_pred_groups <- function(value, groups, variable, weights, s2d = list()) {
  if (is.factor(value)) {
    return(list(
      values    = factor(levels(value), levels = levels(value), ordered = is.ordered(value)),
      labels    = levels(value),
      rows      = lapply(levels(value), function(lv) which(value == lv)),
      collapsed = FALSE
    ))
  }
  cuts <- if (groups == 1L) numeric(0) else unique(.sap_frequency_quantile(value, weights, seq_len(groups - 1L) / groups))
  bins <- cut(value, breaks = c(-Inf, cuts, Inf), right = TRUE, labels = FALSE)
  g_rows <- split(seq_along(value), bins)
  reps <- unname(vapply(g_rows, function(rs) .sap_weighted_mean(value[rs], weights[rs]), numeric(1L)))
  list(
    values    = reps,
    labels    = .sap_pred_cov_labels(reps, variable, s2d),
    rows      = lapply(sort(unique(bins)), function(b) which(bins == b)),
    collapsed = length(reps) < groups
  )
}

.sap_pred_assigned_covariates <- function(options) {
  roles <- if (identical(options[["predictionsOutputPlotType"]], "contour")) {
    c(options[["predictionsContourSeparateLines"]], options[["predictionsContourSeparatePlots"]])
  } else {
    c(options[["predictionsSeparateLines"]], options[["predictionsSeparatePlots"]])
  }
  intersect(unlist(options[["covariates"]], use.names = FALSE), unlist(roles, use.names = FALSE))
}

.sap_pred_assigned_values <- function(options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  vars <- .sap_pred_assigned_covariates(options)
  if (length(vars) == 0L) return(list())
  df <- .sap_custom_pred_manual(options[["predictionsAssignedCovariateValuesCustomValues"]], vars)
  lapply(stats::setNames(vars, vars), function(v) {
    txt <- trimws(df[[v]])
    txt <- txt[nzchar(txt)]
    vals <- vapply(txt, function(s) {
      num <- .sap_numeric_expression(s)
      if (!.sap_finite_numeric(num, expected_length = 1L)) {
        stop(sprintf("Custom assigned values for %s must be finite numbers or expressions.", .sap_decode_name(v, s2d)), call. = FALSE)
      }
      as.numeric(num)
    }, numeric(1L))
    unique(unname(vals))
  })
}

.sap_pred_series_label <- function(...) {
  parts <- c(...)
  paste(parts[!is.na(parts) & nzchar(parts)], collapse = " | ")
}

.sap_pred_fit_labels <- function(fit_list, options, exclude = character(0)) {
  fams <- vapply(fit_list, function(m) attr(m, "distribution"), character(1L))
  comps <- vapply(fit_list, function(m) as.integer(attr(m, "components")), integer(1L))
  sgs <- vapply(fit_list, function(m) attr(m, "subgroupLabel"), character(1L))
  mods <- vapply(fit_list, function(m) attr(m, "modelTitle"), character(1L))
  vapply(seq_along(fit_list), function(i) {
    .sap_pred_series_label(
      if (!("distribution" %in% exclude) && length(unique(fams)) > 1L) fams[i] else "",
      if (length(unique(comps)) > 1L) .sap_components_label(comps[i]) else "",
      if (!("subgroup" %in% exclude) && length(unique(sgs)) > 1L) sgs[i] else "",
      if (length(unique(mods)) > 1L) mods[i] else ""
    )
  }, character(1L))
}

.sap_model_pred_eval_labels <- function(at, type) {
  if (identical(type, "quantile")) at <- 100 * at
  lbls <- as.character(signif(at, 6))
  if (anyDuplicated(lbls[!duplicated(at)])) lbls <- format(at, digits = 17L, trim = TRUE)
  paste0(if (identical(type, "quantile")) "Lifetime percentile" else "Time", " = ", lbls)
}

.sap_model_pred_scenarios <- function(fit, options, plot = FALSE, time_role = .sap_model_pred_time_role(options)) {
  s2d <- options[["safeToDisplay"]] %||% list()
  training <- attr(fit, "dataset")
  weights <- .sap_case_weights(training, options)
  tid <- options[["predictionsLifetimeTimeId"]]
  lines <- setdiff(unlist(options[["predictionsSeparateLines"]], use.names = FALSE), tid)
  panels <- setdiff(unlist(options[["predictionsSeparatePlots"]], use.names = FALSE), tid)
  vars <- unique(c(.sap_options_variables(options), lines, panels))
  x_var <- unlist(options[["predictionsXAxisVariables"]], use.names = FALSE)[1L] %||% tid
  time_axis <- identical(time_role, "x")
  if (!time_axis) vars <- unique(c(vars, x_var))
  vars <- vars[vars %in% names(training)]

  ref <- training[1L, vars, drop = FALSE]
  for (v in vars) {
    ref[[v]] <- .sap_pred_reference_value(
      training[[v]], v, options, weights,
      if (is.factor(training[[v]])) .sap_fitted_factor_reference(fit, v) else NULL
    )
  }

  roles <- unique(c(lines, panels))
  roles <- roles[roles %in% names(training)]
  is_cust <- identical(options[["predictionsAssignedCovariateValues"]], "custom")
  cnt <- if (is_cust) 1L else as.integer(options[["predictionsAssignedCovariateValuesQuantiles"]])
  assigned <- if (is_cust) .sap_pred_assigned_values(options) else list()
  groups <- lapply(roles, function(v) {
    if (is_cust && !is.factor(training[[v]])) {
      vs <- assigned[[v]]
      avgd <- length(vs) == 0L
      if (avgd) vs <- .sap_weighted_mean(training[[v]], weights)
      rs <- if (avgd) list(seq_len(nrow(training))) else lapply(vs, function(n_) which(training[[v]] == n_))
      list(values = vs, labels = .sap_pred_cov_labels(vs, v, s2d), rows = rs, collapsed = FALSE)
    } else if (!is.factor(training[[v]]) && isTRUE(options[["predictionsAssignedCovariateValuesGroupUniqueLevels"]]) &&
               length(unique(training[[v]])) <= as.integer(options[["predictionsAssignedCovariateValuesGroupUniqueLevelsLimit"]])) {
      lvls <- sort(unique(training[[v]]))
      list(values = lvls, labels = .sap_pred_cov_labels(lvls, v, s2d),
           rows = lapply(lvls, function(lv) which(training[[v]] == lv)), collapsed = FALSE)
    } else {
      .sap_pred_groups(training[[v]], cnt, v, weights, s2d)
    }
  })
  names(groups) <- roles

  if (!time_axis && (x_var %in% names(training))) {
    val <- training[[x_var]]
    ax_vals <- if (is.factor(val)) {
      factor(levels(val), levels = levels(val), ordered = is.ordered(val))
    } else if (isTRUE(plot)) {
      .sap_pred_axis_plot_grid(fit, options, x_var, 101L)
    } else {
      seq(min(val), max(val), length.out = as.integer(options[["predictionsPredictorValuesInTable"]]))
    }
    groups[[x_var]] <- list(values = ax_vals, labels = as.character(ax_vals), collapsed = FALSE)
  }

  indices <- if (length(groups) > 0L) {
    expand.grid(lapply(groups, function(g) seq_along(g[["values"]])), KEEP.OUT.ATTRS = FALSE)
  } else {
    data.frame(.scenario = 1L)
  }
  data <- ref[rep(1L, nrow(indices)), , drop = FALSE]
  for (v in names(groups)) data[[v]] <- groups[[v]][["values"]][indices[[v]]]

  make_lbl <- function(role) {
    role <- role[role %in% names(groups)]
    if (length(role) == 0L) return(rep("", nrow(indices)))
    vals <- lapply(role, function(v) {
      ls <- groups[[v]][["labels"]][indices[[v]]]
      if (is.factor(training[[v]])) paste0(.sap_decode_name(v, s2d), " = ", ls) else ls
    })
    do.call(paste, c(vals, sep = " | "))
  }
  notes <- vapply(roles[vapply(groups[roles], `[[`, logical(1L), "collapsed")], function(v) {
    sprintf("%s has %d nonempty groups instead of the requested %d; tied values remain together.",
            .sap_decode_name(v, s2d), length(groups[[v]][["values"]]), cnt)
  }, character(1L))

  rkeys <- if (length(roles) > 0L) do.call(paste, c(indices[roles], sep = "|")) else rep("", nrow(indices))
  u_roles <- which(!duplicated(rkeys))
  obs_grps <- lapply(u_roles, function(i) {
    rs <- seq_len(nrow(training))
    for (v in roles) rs <- intersect(rs, groups[[v]][["rows"]][[indices[[v]][i]]])
    rs
  })
  obs_rows <- obs_grps[match(rkeys, rkeys[u_roles])]

  list(
    data         = data,
    x            = if (!time_axis) data[[x_var]] else NULL,
    timeAxis     = time_axis,
    timeRole     = time_role,
    xVariable    = x_var,
    lines        = make_lbl(lines),
    panels       = make_lbl(panels),
    observedRows = obs_rows,
    notes        = notes
  )
}

.sap_pred_arguments <- function(fit, options, type, at = NULL, measure = type) {
  args <- list(
    fit       = fit,
    type      = type,
    ci        = isTRUE(options[["predictionsDisplayConfidenceIntervals"]]),
    cl        = options[["predictionsDisplayConfidenceIntervalsLevel"]],
    B         = as.integer(options[["confidenceIntervalSimulationDraws"]]),
    seed      = if (isTRUE(options[["setSeed"]])) options[["seed"]] else NULL,
    direction = options[["confidenceIntervalBounds"]],
    context   = options[["simulationContext"]],
    fn        = if (identical(measure, "failureProbability")) .sap_native_pred_fn(fit, "failure") else NULL
  )
  if (!is.null(at) && !(type %in% c("mean", "median"))) {
    args[[if (identical(type, "quantile")) "quantiles" else "t"]] <- at
  }
  args
}

.sap_pred_ratio_summary <- function(fit, scenarios, options, at, type = "quantile", measure = "relativeSurvivalTime") {
  s2d <- options[["safeToDisplay"]] %||% list()
  data <- scenarios[["data"]]
  v <- scenarios[["xVariable"]]
  ref <- data
  training <- attr(fit, "dataset")
  ref[[v]] <- .sap_pred_reference_value(
    training[[v]], v, options, .sap_case_weights(training, options),
    if (is.factor(training[[v]])) .sap_fitted_factor_reference(fit, v) else NULL
  )
  cur_fit <- .sap_pred_conditioned_fit(fit, data, options, .sap_pred_used_variables(options))
  ref_fit <- .sap_pred_conditioned_fit(fit, ref, options, setdiff(.sap_pred_used_variables(options), v))
  eval_m <- function(m) {
    if (!is.null(attr(m, "predictionPopulation"))) return(.sap_population_point_summary(m, type, at))
    args <- list(object = m, X = attr(m, "predictionX"), type = type, ci = FALSE,
                 fn = if (identical(type, "mean")) .sap_native_pred_fn(m, type) else NULL)
    if (identical(type, "quantile")) args[["quantiles"]] <- at
    do.call(summary, args)
  }
  pt <- eval_m(cur_fit)
  bl <- eval_m(ref_fit)
  if ((type %in% c("mean", "median")) && any(!is.finite(unlist(lapply(c(pt, bl), `[[`, "est"))))) {
    stop("Relative lifetime requires a finite summary for both the reference and current predictor values.", call. = FALSE)
  }
  bnds <- NULL
  if (isTRUE(options[["predictionsDisplayConfidenceIntervals"]]) && .sap_usable_covariance(fit)) {
    B <- as.integer(options[["confidenceIntervalSimulationDraws"]])
    seed <- if (isTRUE(options[["setSeed"]])) options[["seed"]] else NULL
    draws <- .sap_joint_draws(fit, B, seed, options[["simulationContext"]])
    bnds <- .sap_pred_bounds(
      cur_fit, pt, type, NULL, 0, B, draws, identity, options[["simulationContext"]],
      options[["predictionsDisplayConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]],
      reference = list(fit = ref_fit, point = bl, inverse = identical(measure, "timeRatio"))
    )
  }
  for (i in seq_along(pt)) {
    pt[[i]][["est"]] <- if (identical(measure, "timeRatio")) pt[[i]][["est"]] / bl[[i]][["est"]] else bl[[i]][["est"]] / pt[[i]][["est"]]
    idxs <- (i - 1L) * length(at) + seq_along(at)
    pt[[i]][["lcl"]] <- if (is.null(bnds)) NA_real_ else bnds["lower", idxs]
    pt[[i]][["ucl"]] <- if (is.null(bnds)) NA_real_ else bnds["upper", idxs]
    if (isTRUE(options[["predictionsDisplayConfidenceIntervals"]]) && fit[["npars"]] == 0L) {
      for (fld in .sap_bound_fields(options[["confidenceIntervalBounds"]])) pt[[i]][[fld]] <- pt[[i]][["est"]]
    }
  }
  vlbl <- .sap_decode_name(v, s2d)
  ref_lbl <- if (identical(options[["predictionsUnassignedReferenceValues"]], "population")) {
    sprintf("%s averaged over the fitting population", vlbl)
  } else if (v %in% .sap_pred_marginal_factors(fit, options, setdiff(.sap_pred_used_variables(options), v))) {
    sprintf("%s averaged equally over its factor levels (design average)", vlbl)
  } else {
    sprintf("%s = %s", vlbl, if (is.factor(ref[[v]])) as.character(ref[[v]][1L]) else format(signif(ref[[v]][1L], 6L), trim = TRUE))
  }
  attr(pt, "predictionWarnings") <- c(
    attr(bnds, "predictionWarnings"),
    sprintf("Reference: %s; line and panel predictors are held fixed.", ref_lbl),
    if (identical(measure, "timeRatio")) "Time ratio = current/reference lifetime. Values above 1 indicate longer survival."
    else "Acceleration factor = reference/current lifetime. Values above 1 indicate shorter survival."
  )
  pt
}

.sap_model_pred_values <- function(fit, scenarios, options, type, at, measure = type, fast = FALSE) {
  fit <- .sap_pred_conditioned_fit(fit, scenarios[["data"]], options, .sap_pred_used_variables(options))
  args <- .sap_pred_arguments(fit, options, type, at, measure)
  if (.sap_relative_measure(measure)) {
    result <- .sap_pred_ratio_summary(fit, scenarios, options, at, type, measure)
  } else if (identical(options[["predictionsUnassignedReferenceValues"]], "population")) {
    result <- .sap_population_summary(fit, options, if (identical(measure, "failureProbability")) "failure" else type, at, fast)
  } else if (isTRUE(fast)) {
    result <- .sap_pred_point_summary(fit, scenarios[["data"]], type, at, fn = args[["fn"]])
  } else {
    result <- do.call(.sap_summary_predictions, args)
  }

  warns <- attr(result, "predictionWarnings")
  if (fit[["ncovs"]] == 0L && length(result) == 1L) result <- rep(result, nrow(scenarios[["data"]]))
  rows <- lapply(seq_along(result), function(i) {
    pr <- result[[i]]
    val <- data.frame(
      at       = if (type %in% c("mean", "median")) 0 else pr[[1L]],
      estimate = pr[["est"]],
      lCi      = pr[["lcl"]],
      uCi      = pr[["ucl"]],
      stringsAsFactors = FALSE
    )
    val[["x"]] <- if (scenarios[["timeAxis"]]) {
      if (type %in% c("mean", "median")) factor(rep(" ", nrow(val))) else val[["at"]]
    } else {
      rep(scenarios[["x"]][i], nrow(val))
    }
    if (!is.null(scenarios[["y"]])) val[["y"]] <- rep(scenarios[["y"]][i], nrow(val))
    val[["Line"]]          <- scenarios[["lines"]][i]
    val[["ConditionLine"]] <- val[["Line"]]
    val[["Panel"]]         <- scenarios[["panels"]][i]
    if (!scenarios[["timeAxis"]] && !(type %in% c("mean", "median"))) {
      fld <- if (identical(scenarios[["timeRole"]], "lines")) "Line" else "Panel"
      lbls <- .sap_model_pred_eval_labels(val[["at"]], type)
      val[[fld]] <- vapply(lbls, function(lb) .sap_pred_series_label(val[[fld]][1L], lb), character(1L))
    }
    val[["Scenario"]]     <- i
    val[["Distribution"]] <- .sap_series_label(fit, options)
    val[["Subgroup"]]     <- attr(fit, "subgroupLabel")
    val
  })
  out <- do.call(rbind, rows)
  attr(out, "predictionWarnings") <- unique(c(scenarios[["notes"]], warns))
  out
}

.sap_pred_axis_options <- function(options, axis) {
  is_cust <- identical(options[["predictionsUnassignedReferenceValues"]], "custom")
  if (is_cust) vals <- .sap_pred_custom_values(options)
  options[["predictionsXAxisVariables"]] <- axis
  if (is_cust) {
    unassigned <- setdiff(.sap_options_variables(options), .sap_pred_table_variables(options))
    options[["predictionsUnassignedReferenceValuesCustomValues"]] <- lapply(vals[unassigned], function(v) list(values = list(v)))
  }
  options
}

.sap_pred_contour_settings <- function(options) {
  options[["predictionsXAxisVariables"]] <- unlist(options[["predictionsContourXAxis"]], use.names = FALSE)
  options[["predictionsSeparateLines"]]  <- unlist(options[["predictionsContourSeparateLines"]], use.names = FALSE)
  options[["predictionsSeparatePlots"]]  <- unlist(options[["predictionsContourSeparatePlots"]], use.names = FALSE)
  options
}

.sap_pred_contour_scenarios <- function(fit, settings, axes, number, plot = FALSE) {
  settings[["predictionsPredictorValuesInTable"]] <- number
  scen <- .sap_model_pred_scenarios(fit, settings, time_role = "panels")
  training <- attr(fit, "dataset")
  x <- if (isTRUE(plot)) .sap_pred_axis_plot_grid(fit, settings, axes[1L], number) else
    seq(min(training[[axes[1L]]]), max(training[[axes[1L]]]), length.out = number)
  y <- if (isTRUE(plot)) .sap_pred_axis_plot_grid(fit, settings, axes[2L], number) else
    seq(min(training[[axes[2L]]]), max(training[[axes[2L]]]), length.out = number)
  scen[["data"]][[axes[1L]]] <- x[match(scen[["data"]][[axes[1L]]], unique(scen[["data"]][[axes[1L]]]))]
  idx <- rep(seq_len(nrow(scen[["data"]])), each = length(y))
  scen[["data"]] <- scen[["data"]][idx, , drop = FALSE]
  scen[["data"]][[axes[2L]]] <- rep(y, times = length(idx) / length(y))
  scen[["x"]]      <- scen[["data"]][[axes[1L]]]
  scen[["y"]]      <- scen[["data"]][[axes[2L]]]
  scen[["lines"]]  <- scen[["lines"]][idx]
  scen[["panels"]] <- scen[["panels"]][idx]
  scen
}

.sap_pred_condition_notes <- function(fit, options, used = .sap_pred_table_variables(options)) {
  s2d <- options[["safeToDisplay"]] %||% list()
  if (identical(options[["predictionsUnassignedReferenceValues"]], "population")) {
    return("Predictions average survival over observed fitting-data profiles, holding displayed predictors fixed.")
  }
  training <- attr(fit, "dataset")
  vars <- setdiff(.sap_model_variables(attr(fit, "modelTerms")), used)
  if (length(vars) == 0L) return(character(0))
  facs <- vars[vapply(training[vars], is.factor, logical(1L))]
  nums <- setdiff(vars, facs)
  mode <- options[["predictionsUnassignedReferenceValues"]]
  nms_lbl <- function(vs) paste(.sap_decode_name(vs, s2d), collapse = ", ")
  vals_lbl <- function(vs, digits = 6L, sep = "; ") {
    paste(vapply(vs, function(v) {
      val <- .sap_pred_reference_value(
        training[[v]], v, options, .sap_case_weights(training, options),
        if (is.factor(training[[v]])) .sap_fitted_factor_reference(fit, v) else NULL
      )
      paste0(.sap_decode_name(v, s2d), " = ", if (is.factor(val)) as.character(val) else format(signif(val, digits), trim = TRUE))
    }, character(1L)), collapse = sep)
  }
  if (identical(mode, "average")) {
    if (length(facs) > 0L && length(nums) > 0L) {
      return(sprintf("Numerical predictors are at their sample means (%s) and categorical predictor contributions (%s) are averaged equally across their levels.", vals_lbl(nums, 4L, ", "), nms_lbl(facs)))
    }
    if (length(facs) > 0L) return(sprintf("Categorical predictor contributions (%s) are averaged equally across their levels.", nms_lbl(facs)))
    return(sprintf("Numerical predictors are at their sample means (%s).", vals_lbl(nums, 4L, ", ")))
  }
  if (identical(mode, "reference")) {
    if (length(nums) > 0L && length(facs) > 0L) {
      return(sprintf("Numerical predictors are at zero (%s) and categorical predictors use their default levels (%s).", vals_lbl(nums, 4L, ", "), vals_lbl(facs, sep = ", ")))
    }
    if (length(nums) > 0L) return(sprintf("Numerical predictors are at zero (%s).", vals_lbl(nums, 4L, ", ")))
    return(sprintf("Categorical predictors use their default levels (%s).", vals_lbl(facs, sep = ", ")))
  }
  cust <- .sap_pred_custom_values(options)
  ent <- vars[nzchar(cust[vars])]
  bn <- setdiff(nums, ent)
  bf <- setdiff(facs, ent)
  notes <- character(0)
  if (length(ent) > 0L) notes <- c(notes, sprintf("Custom values: %s.", vals_lbl(ent)))
  if (length(bn) > 0L) notes <- c(notes, sprintf("Numerical predictors are at their sample means (%s).", vals_lbl(bn, 4L, ", ")))
  if (length(bf) > 0L) notes <- c(notes, sprintf("Categorical predictor contributions (%s) are averaged equally across their levels.", nms_lbl(bf)))
  notes
}

.sap_km_step_data <- function(dataset, options, failure_prob = FALSE) {
  surv_e <- .sap_get_surv_expr(options)
  f <- .surv_as_formula(paste(surv_e, "~ 1"))
  km <- survival::survfit(f, type = "kaplan-meier", data = dataset,
                          weights = .sap_case_weights(dataset, options),
                          conf.int = options[["predictionsDisplayConfidenceIntervalsLevel"]])
  s <- summary(km)
  df <- data.frame(at = as.numeric(s$time), estimate = as.numeric(s$surv),
                   lCi = as.numeric(s$lower), uCi = as.numeric(s$upper))
  df <- rbind(data.frame(at = 0, estimate = 1, lCi = 1, uCi = 1), df)
  if (isTRUE(failure_prob)) {
    df$estimate <- 1 - df$estimate
    lo <- 1 - df$uCi
    hi <- 1 - df$lCi
    df$lCi <- lo
    df$uCi <- hi
  }
  max_t <- max(dataset[[options[["timeToEvent"]]]], na.rm = TRUE)
  if (nrow(df) > 0L && max(df$at) < max_t) {
    df <- rbind(df, data.frame(at = max_t, estimate = df$estimate[nrow(df)], lCi = df$lCi[nrow(df)], uCi = df$uCi[nrow(df)]))
  }
  df
}

# ---- Custom Predictions (Manual / Dataset / Secondary `predictionData`) -----

.sap_custom_pred_variables <- function(options) {
  vars <- unique(c(.sap_options_variables(options), unlist(options[["subgroup"]], use.names = FALSE)))
  vars[!is.na(vars) & nzchar(vars)]
}

.sap_custom_pred_spec <- function(options, fit) {
  measures <- list()
  if (isTRUE(options[["predictionsOutcomeSurvivalTime"]])) {
    for (sm in .sap_selected_lifetime_summaries(options)) {
      if (identical(sm, "quantile")) {
        pcts <- .sap_opts_to_pred_quantile(options)
        measures <- c(measures, lapply(pcts, function(p) {
          list(type = "quantile", probability = p, label = sprintf("Percentile %g", 100 * p), kind = "lifetime", id = "quantile")
        }))
      } else {
        measures[[length(measures) + 1L]] <- list(type = sm, label = .sap_prediction_title(sm, options), kind = "lifetime", id = sm)
      }
    }
  }
  sel <- vapply(.sap_model_prediction_time_options, function(nm) isTRUE(options[[nm]]), logical(1L))
  times <- if (any(sel)) .sap_model_pred_at(fit, options, "survival", "x") else numeric(0)
  ids <- setdiff(names(.sap_prediction_types), c("survivalTime", "timeRatio", "relativeSurvivalTime"))
  for (id in ids[sel]) {
    tp <- .sap_prediction_types[[id]]
    measures[[length(measures) + 1L]] <- list(
      type = tp, times = times, label = .sap_prediction_title(tp, options, id), kind = "time", id = id
    )
  }
  if (length(measures) == 0L) stop("Select a mean, percentile or time-evaluated measure for predictions.", call. = FALSE)
  lvls <- if (isTRUE(options[["predictionsDisplayConfidenceIntervals"]])) options[["predictionsDisplayConfidenceIntervalsLevel"]] else numeric(0)
  list(
    measures        = measures,
    levels          = lvls,
    direction       = options[["confidenceIntervalBounds"]],
    times           = times,
    plotTimes       = times,
    plotPercentiles = if (any(vapply(measures, function(m) identical(m[["type"]], "quantile"), logical(1L)))) .sap_opts_to_pred_quantile(options) else numeric(0)
  )
}

.sap_custom_pred_input <- function(original, fitting, options, required, pred_ds = NULL, alias_map = NULL) {
  s2d <- options[["safeToDisplay"]] %||% list()
  src <- options[["predictionsPredictFor"]]
  vars <- .sap_custom_pred_variables(options)
  data <- switch(
    src,
    dataset = original,
    csv     = .sap_prepare_secondary_dataset(pred_ds, required, alias_map),
    manual  = .sap_custom_pred_manual(options[["predictionsManualInput"]], vars)
  )
  if (src %in% c("dataset", "manual")) {
    for (v in intersect(vars, options[["subgroup"]])) {
      bl <- is.na(data[[v]]) | !nzchar(trimws(as.character(data[[v]])))
      if (any(bl)) data[[v]][bl] <- as.character(fitting[[v]][1L])
    }
  }
  if (identical(src, "dataset")) return(data)
  if (nrow(data) == 0L) stop("The prediction input contains no observations.", call. = FALSE)
  if (.sap_has_subgroups(options)) {
    for (v in options[["subgroup"]]) {
      inv <- is.na(data[[v]]) | !(as.character(data[[v]]) %in% levels(fitting[[v]]))
      if (any(inv)) {
        stop(sprintf("Prediction row %d: '%s' must be one of these subgroup levels: %s.",
                     which(inv)[1L], .sap_decode_name(v, s2d), paste(levels(fitting[[v]]), collapse = ", ")), call. = FALSE)
      }
    }
    combs <- unique(fitting[options[["subgroup"]]])
    supp <- vapply(seq_len(nrow(data)), function(r) {
      any(Reduce(`&`, lapply(options[["subgroup"]], function(v) as.character(combs[[v]]) == as.character(data[[v]][r]))))
    }, logical(1L))
    if (any(!supp)) {
      stop(sprintf("Prediction row %d specifies a subgroup combination absent from the fitting data.", which(!supp)[1L]), call. = FALSE)
    }
  }
  data
}

.sap_custom_pred_dataset_rows <- function(dataset, options) {
  preds <- .sap_custom_pred_variables(options)
  avail <- if (length(preds) > 0L) {
    Reduce(`|`, lapply(preds, function(v) !is.na(dataset[[v]]) & nzchar(trimws(as.character(dataset[[v]])))),
           init = rep(FALSE, nrow(dataset)))
  } else {
    rep(TRUE, nrow(dataset))
  }
  if (identical(options[["censoringType"]], "interval")) {
    miss <- !is.finite(dataset[[options[["intervalStart"]]]]) & !is.finite(dataset[[options[["intervalEnd"]]]])
  } else {
    tvs <- if (identical(options[["censoringType"]], "counting")) {
      c(options[["intervalStart"]], options[["intervalEnd"]])
    } else options[["timeToEvent"]]
    miss <- !stats::complete.cases(dataset[c(tvs, options[["eventStatus"]])])
  }
  which(avail & miss)
}

.sap_custom_pred_rows <- function(input, fit, options, original = input) {
  rows <- if (identical(options[["predictionsPredictFor"]], "dataset")) {
    .sap_custom_pred_dataset_rows(original, options)
  } else {
    seq_len(nrow(input))
  }
  training <- attr(fit, "dataset")
  if (.sap_has_subgroups(options) && !identical(attr(fit, "subgroupLabel"), "Full dataset")) {
    for (v in options[["subgroup"]]) {
      rows <- rows[!is.na(input[[v]][rows]) & as.character(input[[v]][rows]) == as.character(training[[v]][1L])]
    }
  }
  rows
}

.sap_custom_pred_data <- function(input, rows, fit, options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  vars <- .sap_model_variables(attr(fit, "modelTerms"))
  training <- attr(fit, "dataset")
  src <- options[["predictionsPredictFor"]]
  data <- input[rows, vars, drop = FALSE]
  valid <- rep(TRUE, length(rows))
  ref_notes <- character(0)

  for (v in vars) {
    val_chr <- as.character(data[[v]])
    bl <- is.na(val_chr) | !nzchar(trimws(val_chr))
    tr_v <- training[[v]]
    if (is.factor(tr_v)) {
      ref_lv <- .sap_fitted_factor_reference(fit, v)
      if ((src %in% c("manual", "dataset")) && any(bl)) {
        ref_notes <- c(ref_notes, sprintf("Blank values for %s in %s use the default profile level %s.",
                                          .sap_decode_name(v, s2d), attr(fit, "modelTitle"), ref_lv))
        val_chr[bl] <- ref_lv
      }
      inv <- is.na(val_chr) | !(val_chr %in% levels(tr_v))
      if (!identical(src, "dataset") && any(inv)) {
        stop(sprintf("Prediction row %d: '%s' must be one of these levels: %s.",
                     rows[which(inv)[1L]], .sap_decode_name(v, s2d), paste(levels(tr_v), collapse = ", ")), call. = FALSE)
      }
      data[[v]] <- factor(val_chr, levels = levels(tr_v), ordered = is.ordered(tr_v))
      valid <- valid & !inv
    } else {
      w <- .sap_case_weights(training, options)
      if (identical(src, "manual")) {
        nums <- rep(.sap_weighted_mean(tr_v, w), length(val_chr))
        nums[!bl] <- vapply(val_chr[!bl], function(ex) {
          r <- .sap_numeric_expression(ex)
          if (!.sap_finite_numeric(r, expected_length = 1L)) NA_real_ else as.numeric(r)
        }, numeric(1L))
      } else {
        nums <- suppressWarnings(as.numeric(val_chr))
        if (identical(src, "dataset")) nums[bl] <- .sap_weighted_mean(tr_v, w)
      }
      inv <- !is.finite(nums)
      if (!identical(src, "dataset") && any(inv)) {
        stop(sprintf("Prediction row %d: '%s' requires one finite numeric value.",
                     rows[which(inv)[1L]], .sap_decode_name(v, s2d)), call. = FALSE)
      }
      data[[v]] <- nums
      valid <- valid & !inv
    }
  }

  for (trs in .sap_model_transformations(attr(fit, "modelTerms"))) {
    for (v in names(trs)) {
      val <- suppressWarnings(as.numeric(as.character(data[[v]])))
      inv <- .sap_transformation_invalid(val, trs[[v]])
      if (!identical(src, "dataset") && any(inv)) {
        stop(sprintf("Prediction row %d: the value of '%s' is outside the domain of its model transformation.",
                     rows[which(inv)[1L]], .sap_decode_name(v, s2d)), call. = FALSE)
      }
      valid <- valid & !inv
    }
  }
  list(data = data[valid, , drop = FALSE], rows = rows[valid], omitted = sum(!valid), referenceNotes = unique(ref_notes))
}

.sap_custom_pred_vector <- function(result, col, fit, rows, evals = 1L) {
  vals <- unlist(lapply(result, function(r) r[[col]]), use.names = FALSE)
  if (fit[["ncovs"]] == 0L && length(vals) == evals) vals <- rep(vals, rows)
  vals
}

.sap_custom_pred_evals <- function(measure) {
  if (identical(measure[["type"]], "quantile")) length(measure[["probability"]])
  else if (identical(measure[["kind"]], "time")) length(measure[["times"]])
  else 1L
}

.sap_custom_pred_values <- function(fit, data, spec, options) {
  lvls <- spec[["levels"]]
  dir <- spec[["direction"]]
  attr(fit, "predictionX") <- attr(fit, "predictionLabels") <- NULL
  values <- list()
  warnings <- character(0)

  for (m in spec[["measures"]]) {
    ev <- .sap_custom_pred_evals(m)
    exp_n <- nrow(data) * ev
    rec <- list(estimate = numeric(exp_n))
    if (nrow(data) == 0L) {
      for (i in seq_along(lvls)) {
        for (sd in .sap_bound_fields(dir, "lower", "upper")) rec[[paste0(sd, i)]] <- numeric(0)
      }
      values[[length(values) + 1L]] <- as.data.frame(rec)
      next
    }
    at <- if (identical(m[["type"]], "quantile")) m[["probability"]] else m[["times"]]
    args <- .sap_pred_arguments(fit, options, m[["type"]], at, m[["id"]])
    args[["newdata"]] <- data
    args[["ci"]] <- length(lvls) > 0L
    args[["direction"]] <- dir
    for (i in seq_len(max(1L, length(lvls)))) {
      args[["cl"]] <- if (length(lvls) > 0L) lvls[i] else 0.95
      res <- do.call(.sap_summary_predictions, args)
      warnings <- c(warnings, attr(res, "predictionWarnings"))
      if (i == 1L) rec[["estimate"]] <- .sap_custom_pred_vector(res, "est", fit, nrow(data), ev)
      if (length(lvls) > 0L) {
        for (sd in .sap_bound_fields(dir, "lower", "upper")) {
          rec[[paste0(sd, i)]] <- .sap_custom_pred_vector(res, if (identical(sd, "lower")) "lcl" else "ucl", fit, nrow(data), ev)
        }
      }
    }
    values[[length(values) + 1L]] <- as.data.frame(rec)
  }
  if (nrow(data) == 0L) warnings <- "No observations with supported predictor values are available for this model."
  list(values = values, warnings = unique(warnings))
}

# ---- Observed Strata, Density & Mixture Component Data ----------------------

.sap_observed_strata_vars <- function(options, prefix) {
  if (!isTRUE(options[[paste0(prefix, "StratifyBy")]])) return(character(0))
  spec <- options[[paste0(prefix, "StratifyByVariables")]] %||% list()
  if (length(spec) == 0L) return(character(0))
  unique(vapply(Filter(function(r) isTRUE(r[["stratify"]]), spec), `[[`, character(1L), "variable"))
}

.sap_observed_strata <- function(dataset, variables, options, prefix) {
  s2d <- options[["safeToDisplay"]] %||% list()
  w <- .sap_case_weights(dataset, options)
  groups <- lapply(variables, function(v) {
    val <- dataset[[v]]
    lbl <- .sap_decode_name(v, s2d)
    if (is.factor(val)) {
      return(factor(paste0(lbl, "=", as.character(val)), levels = paste0(lbl, "=", levels(val))))
    }
    uv <- sort(unique(val))
    if (isTRUE(options[[paste0(prefix, "StratifyByGroupUniqueLevels")]]) &&
        length(uv) <= as.integer(options[[paste0(prefix, "StratifyByGroupUniqueLevelsLimit")]])) {
      ls <- .sap_pred_cov_labels(uv, v, s2d)
      return(factor(ls[match(val, uv)], levels = ls))
    }
    bins <- .sap_pred_groups(val, as.integer(options[[paste0(prefix, "StratifyByQuantiles")]]), v, w, s2d)
    bin_lbl <- function(d) vapply(bins[["rows"]], function(rs) {
      lim <- range(val[rs])
      sprintf("%s: %s to %s", lbl, format(lim[1L], digits = d, trim = TRUE), format(lim[2L], digits = d, trim = TRUE))
    }, character(1L))
    nms <- bin_lbl(8L)
    if (anyDuplicated(nms)) nms <- bin_lbl(17L)
    out_l <- character(length(val))
    for (i in seq_along(bins[["rows"]])) out_l[bins[["rows"]][[i]]] <- nms[i]
    factor(out_l, levels = nms)
  })
  labels <- rep("", nrow(dataset))
  s_lvls <- ""
  if (length(groups) > 0L) {
    keys <- .sap_predictor_groups(as.data.frame(groups, stringsAsFactors = FALSE))
    joined <- do.call(paste, c(groups, sep = ", "))
    ukeys <- unique(keys[do.call(order, groups)])
    nms <- joined[match(ukeys, keys)]
    if (anyDuplicated(nms)) nms <- sprintf("%s (stratum %d)", nms, seq_along(nms))
    labels <- nms[match(keys, ukeys)]
    s_lvls <- nms
  }
  stats::setNames(factor(labels, levels = s_lvls), rownames(dataset))
}

.sap_observed_strata_fits <- function(fit_list, options, prefix, mean_design = TRUE) {
  vars <- intersect(
    .sap_observed_strata_vars(options, prefix),
    unique(unlist(lapply(fit_list, function(m) .sap_model_variables(attr(m, "modelTerms"))), use.names = FALSE))
  )
  sgs <- if (.sap_has_subgroups(options)) vapply(fit_list, function(m) attr(m, "subgroup"), character(1L)) else rep("", length(fit_list))
  for (idxs in split(seq_along(fit_list), sgs)) {
    ds <- .sap_safe_rbind(lapply(fit_list[idxs], .sap_plot_observed_dataset))
    ids <- unlist(lapply(fit_list[idxs], function(m) rownames(.sap_plot_observed_dataset(m))), use.names = FALSE)
    ds <- ds[!duplicated(ids), , drop = FALSE]
    rownames(ds) <- unique(ids)
    strata <- .sap_observed_strata(ds, vars, options, prefix)
    for (ix in idxs) {
      m <- fit_list[[ix]]
      obs <- .sap_plot_observed_dataset(m)
      mem <- as.character(strata[rownames(obs)])
      rows <- split(seq_len(nrow(obs)), factor(mem, levels = levels(strata)), drop = TRUE)
      if (isTRUE(mean_design)) {
        des <- stats::model.matrix(m)
        d_rows <- match(rownames(obs), rownames(des))
        w <- .sap_case_weights(obs, options)
        ref <- do.call(rbind, lapply(rows, function(sel) .sap_weighted_col_means(des[d_rows[sel], , drop = FALSE], w[sel])))
        attr(m, "predictionX") <- ref
        attr(m, "predictionLabels") <- names(rows)
      }
      attr(m, paste0(prefix, "Strata"))     <- rows
      attr(m, paste0(prefix, "Membership")) <- mem
      attr(m, paste0(prefix, "Variables"))  <- vars
      fit_list[[ix]] <- m
    }
  }
  fit_list
}

.sapm_observed_density <- function(dataset, options, prefix = "densityPlot") {
  tm <- rep(dataset[[options[["timeToEvent"]]]], as.integer(round(.sap_case_weights(dataset, options))))
  log_t <- identical(options[[paste0(prefix, "XAxisTransformation")]], "log")
  if (log_t) {
    tm <- log(tm[is.finite(tm) & tm > 0])
    if (length(tm) == 0L) return(NULL)
  }
  if (length(unique(tm)) < 2L) return(NULL)
  bt <- options[[paste0(prefix, "ObservedDataBinWidthType")]] %||% "fd"
  if (identical(bt, "manual")) {
    bt <- as.integer(options[[paste0(prefix, "ObservedDataNumberOfBins")]] %||% 30L)
  } else if (identical(bt, "doane")) {
    n <- length(tm)
    ctr <- tm - mean(tm)
    vr <- mean(ctr^2)
    if (n > 2L && vr > 0) {
      sk <- mean(ctr^3) / vr^1.5
      sk_se <- sqrt(6 * (n - 2) / ((n + 1) * (n + 3)))
      bt <- max(2L, as.integer(round(1 + log2(n) + log2(1 + abs(sk) / sk_se))))
    } else bt <- "sturges"
  } else if (identical(bt, "fd") && grDevices::nclass.FD(tm) > 5000L) {
    bt <- 5000L
  }
  h <- jaspNg::jasp_with_sandbox_guards(graphics::hist(tm, breaks = bt, plot = FALSE))
  brks <- unique(if (log_t) h[["breaks"]] else pmax(0, h[["breaks"]]))
  occ <- cut(tm, breaks = brks, include.lowest = TRUE, labels = FALSE)
  if (length(unique(occ[!is.na(occ)])) < 2L) return(NULL)
  outcome <- .sap_get_surv_object(options, dataset)
  km <- survival::survfit(outcome ~ 1, weights = .sap_case_weights(dataset, options))
  mass <- -diff(c(1, km[["surv"]]))
  km_t <- if (log_t) log(km[["time"]]) else km[["time"]]
  bin <- as.integer(cut(km_t, breaks = brks, include.lowest = TRUE))
  prob <- vapply(seq_len(length(brks) - 1L), function(i) sum(mass[!is.na(bin) & bin == i]), numeric(1L))
  data.frame(
    lower   = if (log_t) exp(utils::head(brks, -1L)) else utils::head(brks, -1L),
    upper   = if (log_t) exp(utils::tail(brks, -1L)) else utils::tail(brks, -1L),
    density = prob / diff(brks),
    stringsAsFactors = FALSE
  )
}

.sapm_component_curve <- function(t, arguments, k, family, fit, type) {
  n <- max(length(t), lengths(arguments))
  t <- rep_len(t, n)
  pars <- lapply(stats::setNames(arguments[paste0(family[["pars"]], k)], family[["pars"]]), rep_len, length.out = n)
  val <- switch(
    type,
    survival                   = do.call(family[["p"]], c(list(t), pars, list(lower.tail = FALSE))),
    failureProbability         = do.call(family[["p"]], c(list(t), pars)),
    density                    = do.call(family[["d"]], c(list(t), pars)),
    hazard                     = exp(do.call(family[["d"]], c(list(t), pars, list(log = TRUE))) -
                                       do.call(family[["p"]], c(list(t), pars, list(lower.tail = FALSE, log.p = TRUE)))),
    cumulativeHazard           = -do.call(family[["p"]], c(list(t), pars, list(lower.tail = FALSE, log.p = TRUE))),
    restrictedMeanSurvivalTime = do.call(family[["rmst"]], c(list(t), pars))
  )
  if (!identical(type, "density")) return(val)
  comps <- attr(fit, "components")
  prob <- .sapm_stick_breaking(do.call(cbind, lapply(arguments[paste0("v", seq_len(comps - 1L))], rep_len, length.out = n)), n)[, k]
  out <- prob * val
  out[prob == 0] <- 0
  out
}

.sapm_component_plot_times <- function(fit, family, components, times,
                                       probabilities = seq(0.005, 0.995, length.out = 51L), newdata = NULL) {
  ct <- lapply(seq_len(components), function(k) {
    qfn <- function(t, start, ...) {
      args <- list(...)
      n <- max(length(t), lengths(args))
      pars <- lapply(stats::setNames(args[paste0(family[["pars"]], k)], family[["pars"]]), rep_len, length.out = n)
      do.call(family[["q"]], c(list(rep_len(t, n)), pars))
    }
    preds <- .sap_summary_predictions(fit, fn = qfn, t = probabilities, ci = FALSE, newdata = newdata)
    unlist(lapply(preds, `[[`, "est"), use.names = FALSE)
  })
  ct <- unlist(ct, use.names = FALSE)
  ct <- ct[is.finite(ct) & ct >= min(times) & ct <= max(times)]
  sort(unique(c(times, ct)))
}

.sap_density_plot_times <- function(dataset, options) {
  tm <- .sap_extract_surv_times(dataset, options)
  if (isTRUE(options[["densityPlotObservedData"]]) && identical(options[["censoringType"]], "right")) {
    h <- .sapm_observed_density(dataset, options, prefix = "densityPlot")
    if (!is.null(h)) tm <- c(tm, h[["lower"]], h[["upper"]])
  }
  if (identical(options[["densityPlotXAxisTransformation"]], "log")) {
    lims <- .sap_prob_time_range(tm)
    return(exp(seq(log(lims[1L]), log(lims[2L]), length.out = 101L)))
  }
  lims <- range(jaspGraphsNg::jg_pretty_breaks(min(c(0, tm[is.finite(tm)])), max(tm[is.finite(tm)]), n = 5L))
  seq(lims[1L], lims[2L], length.out = 101L)
}

.sapm_component_plot_data <- function(fit, options, dataset = attr(fit, "dataset"),
                                      prefix = "mixtureComponentPlot",
                                      type = options[["mixtureComponentPlotType"]], times = NULL) {
  s2d <- options[["safeToDisplay"]] %||% list()
  mix <- attr(fit, "mixture", exact = TRUE)
  family <- if (!is.null(mix)) .sapm_family(mix[["family"]]) else NULL
  comps <- attr(fit, "components")
  comp_idx <- if (identical(prefix, "mixtureComponentPlot") && comps > 1L) seq_len(comps) else integer(0)
  log_dens <- identical(type, "density") && identical(options[[paste0(prefix, "XAxisTransformation")]], "log")
  marginal <- identical(prefix, "densityPlot")

  pred_data <- NULL
  pred_w <- NULL
  if (marginal) {
    preds <- .sap_model_variables(attr(fit, "modelTerms"))
    grps <- .sap_predictor_groups(dataset[preds])
    pred_data <- dataset[!duplicated(grps), preds, drop = FALSE]
    r_idx <- match(grps, grps[!duplicated(grps)])
    w <- .sap_case_weights(dataset, options)
    pred_w <- vapply(seq_len(nrow(pred_data)), function(i) sum(w[r_idx == i]), numeric(1L))
    pred_w <- pred_w / sum(pred_w)
  }

  options[["predictionsRoundTimeTableValues"]] <- FALSE
  if (is.null(times)) {
    times <- .sap_opts_to_pred_time(options, fit, type = if (identical(prefix, "densityPlot")) "density" else "mixtureComponents", plot = TRUE)
  }
  if (comps > 1L && !is.null(family)) {
    times <- .sapm_component_plot_times(fit, family, comps, times, newdata = pred_data)
  }
  ci <- isTRUE(options[["predictionsDisplayConfidenceIntervals"]])
  lvl <- options[["predictionsDisplayConfidenceIntervalsLevel"]]

  marg_fn <- function(dens) {
    force(dens)
    fn <- function(t, start, ...) {
      vs <- dens(t, start, ...)
      vs <- matrix(vs, ncol = nrow(pred_data))
      rep(as.vector(vs %*% pred_w), nrow(pred_data))
    }
    attr(fn, "sharedScenarioValue") <- TRUE
    fn
  }
  mix_dens <- function(t, start, ...) fit[["dfns"]][["d"]](t, ...)
  if (marginal) mix_dens <- marg_fn(mix_dens)
  comp_fn <- function(k) {
    f_k <- function(t, start, ...) .sapm_component_curve(t, list(...), k, family, fit, type)
    if (marginal) marg_fn(f_k) else f_k
  }

  pred_call <- function(...) {
    pr <- .sap_summary_predictions(
      fit, ..., newdata = pred_data,
      B = as.integer(options[["confidenceIntervalSimulationDraws"]]),
      seed = if (isTRUE(options[["setSeed"]])) options[["seed"]] else NULL,
      direction = options[["confidenceIntervalBounds"]],
      context = options[["simulationContext"]]
    )
    ws <- attr(pr, "predictionWarnings")
    if (marginal) {
      pr <- pr[1L]
      attr(pr, "predictionWarnings") <- ws
    }
    pr
  }
  pred_mix <- function(tms, ...) {
    if (identical(type, "density")) return(pred_call(fn = mix_dens, t = tms, ...))
    tp_map <- switch(type, failureProbability = "survival", cumulativeHazard = "cumhaz",
                     restrictedMeanSurvivalTime = "rmst", type)
    pred_call(type = tp_map, t = tms, ..., transform = if (identical(type, "failureProbability")) function(v) 1 - v else identity)
  }

  eval_fn <- function(tms) {
    sm <- pred_mix(tms, ci = FALSE)
    vs <- .sap_plot_pred_matrix(sm)
    if (length(comp_idx) > 0L) {
      vs <- do.call(cbind, c(list(vs), lapply(comp_idx, function(k) .sap_plot_pred_matrix(pred_call(fn = comp_fn(k), t = tms, ci = FALSE)))))
    }
    if (log_dens) vs * tms else vs
  }
  log_t <- identical(options[[paste0(prefix, "XAxisTransformation")]], "log")
  anc <- try(.sap_plot_feature_times(list(fit), times), silent = TRUE)
  times <- .sap_adaptive_plot_times(
    times, eval_fn, minimum = if (ci) 49L else 17L, maximum = 201L,
    x_transform = if (log_t) log else identity, x_inverse = if (log_t) exp else identity,
    anchors = if (inherits(anc, "try-error")) numeric(0) else anc
  )

  mix_sum <- pred_mix(times, ci = ci, cl = lvl)
  comp_sums <- lapply(comp_idx, function(k) pred_call(fn = comp_fn(k), t = times, ci = FALSE))
  warns <- unique(c(attr(mix_sum, "predictionWarnings"), unlist(lapply(comp_sums, attr, "predictionWarnings"))))

  comp_lbls <- if (identical(prefix, "densityPlot")) {
    "Fitted density"
  } else if (comps == 1L) {
    "Component 1"
  } else {
    c("Mixture", sprintf("Component %d", comp_idx))
  }

  out <- list()
  for (j in seq_along(mix_sum)) {
    lvl_lbl <- if (length(mix_sum) > 1L) .sap_decode_name(names(mix_sum)[j], s2d) else NA_character_
    out[[length(out) + 1L]] <- data.frame(
      at        = mix_sum[[j]][[1L]],
      estimate  = mix_sum[[j]][["est"]],
      lCi       = if (ci) mix_sum[[j]][["lcl"]] else NA_real_,
      uCi       = if (ci) mix_sum[[j]][["ucl"]] else NA_real_,
      Component = comp_lbls[1L],
      Level     = lvl_lbl,
      stringsAsFactors = FALSE
    )
    for (k in comp_idx) {
      out[[length(out) + 1L]] <- data.frame(
        at        = comp_sums[[k]][[j]][["time"]],
        estimate  = comp_sums[[k]][[j]][["est"]],
        lCi       = NA_real_,
        uCi       = NA_real_,
        Component = comp_lbls[k + 1L],
        Level     = lvl_lbl,
        stringsAsFactors = FALSE
      )
    }
  }
  df <- do.call(rbind, out)
  df[["Component"]] <- factor(df[["Component"]], levels = comp_lbls)
  if (log_dens) {
    for (nm in c("estimate", "lCi", "uCi")) df[[nm]] <- df[["at"]] * df[[nm]]
  }
  for (nm in c("estimate", "lCi", "uCi")) df[[nm]][is.infinite(df[[nm]])] <- NA_real_
  attr(df, "predictionWarnings") <- warns
  df
}

# ---- Probability Paper Data Helpers -----------------------------------------

.sap_prob_canvas <- function(canvas) {
  switch(
    canvas,
    "exponential" = list(
      name = "exponentialProbability", label = "exponential", xTransform = "identity",
      xLabel = "Time", transform = function(p) -log1p(-p), inverse = function(x) -expm1(-x)
    ),
    "lognormal" = list(
      name = "lognormalProbability", label = "log-normal", xTransform = "log",
      xLabel = "Time (log scale)", transform = stats::qnorm, inverse = stats::pnorm
    ),
    "loglogistic" = list(
      name = "loglogisticProbability", label = "log-logistic", xTransform = "log",
      xLabel = "Time (log scale)", transform = stats::qlogis, inverse = stats::plogis
    ),
    list(
      name = "weibullProbability", label = "Weibull", xTransform = "log",
      xLabel = "Time (log scale)", transform = function(p) log(-log1p(-p)), inverse = function(x) -expm1(-exp(x))
    )
  )
}

.sap_prob_time_range <- function(tm) {
  tm <- tm[is.finite(tm) & tm > 0]
  if (length(tm) == 0L) stop("The probability plot requires positive time values.", call. = FALSE)
  r <- range(tm)
  if (r[1L] == r[2L]) r <- c(r[1L] * 0.8, r[2L] * 1.2)
  r
}

.sap_prob_ref_times <- function(fit, log_surv, ref) {
  log_f <- ifelse(log_surv < -log(2), log1p(-exp(log_surv)), log(-expm1(log_surv)))
  eval_rows <- function(rows) tryCatch({
    pars <- as.list(as.data.frame(ref[rows, , drop = FALSE]))
    adj <- suppressWarnings(do.call(fit[["dfns"]][["q"]], c(list(log_f[rows]), pars, list(lower.tail = TRUE, log.p = TRUE), fit[["aux"]])))
    mp <- suppressWarnings(do.call(fit[["dfns"]][["p"]], c(list(adj), pars, list(lower.tail = FALSE, log.p = TRUE), fit[["aux"]])))
    acc <- is.finite(adj) & !is.na(mp) & abs(mp - log_surv[rows]) <= 1e-10 * (1 + abs(log_surv[rows]))
    adj[which(is.na(acc) | !acc)] <- NA_real_
    adj
  }, error = function(e) rep(NA_real_, length(rows)))
  adj <- eval_rows(seq_along(log_surv))
  if (length(adj) > 1L) for (r in which(is.na(adj))) adj[r] <- eval_rows(r)
  adj
}

.sap_prob_display_dataset <- function(dataset, fit, options) {
  if (fit[["ncoveffs"]] == 0L) return(dataset)
  des <- stats::model.matrix(fit)
  rows <- match(rownames(dataset), rownames(des))
  des <- des[rows, , drop = FALSE]
  indiv <- .sap_pred_parameters(fit, des, .sap_pred_point_coefs(fit))
  ref <- .sap_pred_parameters(fit, attr(fit, "predictionX"), .sap_pred_point_coefs(fit))
  pars <- fit[["dlist"]][["pars"]]
  tm <- .sap_extract_surv_times(dataset, options)
  g_idx <- match(attr(fit, "probabilityPlotMembership"), names(attr(fit, "probabilityPlotStrata")))
  ref <- ref[g_idx, pars, drop = FALSE]
  if (all(abs(indiv - ref) <= 1e-12 * pmax(1, abs(ref)))) return(dataset)

  nm <- fit[["dlist"]][["name"]]
  loc <- fit[["dlist"]][["location"]]
  anc <- setdiff(pars, loc)
  common_anc <- all(abs(indiv[, anc, drop = FALSE] - ref[, anc, drop = FALSE]) <= 1e-12 * pmax(1, abs(ref[, anc, drop = FALSE])))
  aft <- nm %in% c("exp", "weibull", "gamma", "lnorm", "llogis", "gengamma", "gengamma.orig", "genf", "genf.orig")
  if (aft && common_anc) {
    off <- if (loc %in% c("mu", "meanlog")) ref[, loc] - indiv[, loc]
    else if (identical(loc, "rate")) log(indiv[, loc]) - log(ref[, loc])
    else log(ref[, loc]) - log(indiv[, loc])
    adj_t <- exp(log(tm) + off)
  } else {
    ls <- do.call(fit[["dfns"]][["p"]], c(list(tm), as.list(as.data.frame(indiv[, pars, drop = FALSE])),
                                          list(lower.tail = FALSE, log.p = TRUE), fit[["aux"]]))
    adj_t <- .sap_prob_ref_times(fit, ls, ref)
  }
  pos <- is.finite(tm) & tm > 0
  miss <- pos & (!is.finite(adj_t) | adj_t <= 0)
  if (any(miss)) {
    ls <- do.call(fit[["dfns"]][["p"]], c(list(tm), as.list(as.data.frame(indiv[, pars, drop = FALSE])),
                                          list(lower.tail = FALSE, log.p = TRUE), fit[["aux"]]))
    attr(dataset, "probabilityPlotRankTime")     <- stats::setNames(-ls, rownames(dataset))
    attr(dataset, "probabilityPlotOriginalTime") <- stats::setNames(tm, rownames(dataset))
    adj_t[miss] <- NA_real_
  }
  dataset[[options[["timeToEvent"]]]] <- adj_t
  attr(dataset, "probabilityPlotAdjusted") <- TRUE
  dataset
}

.sap_prob_johnson_ranks <- function(ord_df) {
  n <- nrow(ord_df)
  adj <- numeric(sum(ord_df[["event"]]))
  ft <- ord_df[["time"]][ord_df[["event"]]]
  f <- 0L
  prev <- 0
  for (i in seq_len(n)) {
    if (!ord_df[["event"]][i]) next
    rev_r <- n - i + 1
    prev <- prev + (n + 1 - prev) / (rev_r + 1)
    f <- f + 1L
    adj[f] <- prev
  }
  data.frame(time = ft, adjustedRank = adj)
}

.sap_prob_km_ranks <- function(ord_df) {
  n <- nrow(ord_df)
  adj <- numeric(n)
  prev <- 0
  for (i in seq_len(n)) {
    cur <- if (ord_df[["event"]][i]) 1 - ((1 - prev) * (n - i) / (n - i + 1)) else prev
    adj[i] <- cur
    prev <- cur
  }
  out <- data.frame(time = ord_df[["time"]][ord_df[["event"]]], adjustedRank = adj[ord_df[["event"]]])
  if (nrow(out) > 1L && isTRUE(all.equal(out[["adjustedRank"]][nrow(out)], 1))) {
    out[["adjustedRank"]][nrow(out)] <- 1 - ((1 - out[["adjustedRank"]][nrow(out) - 1L]) / 10)
  }
  out[["adjustedRank"]] <- out[["adjustedRank"]] * n
  out
}

.sap_prob_empirical_data <- function(dataset, options) {
  tm <- .sap_extract_surv_times(dataset, options)
  ev <- as.logical(dataset[[options[["eventStatus"]]]])
  w <- as.integer(round(.sap_case_weights(dataset, options)))
  orig_t <- attr(dataset, "probabilityPlotOriginalTime", exact = TRUE)
  rank_t <- attr(dataset, "probabilityPlotRankTime", exact = TRUE)
  orig_t <- if (is.null(orig_t)) tm else unname(orig_t[rownames(dataset)])
  rank_t <- if (is.null(rank_t)) tm else unname(rank_t[rownames(dataset)])
  keep <- is.finite(orig_t) & orig_t > 0 & !is.na(ev) & is.finite(w) & w > 0L
  tm <- tm[keep]; rank_t <- rank_t[keep]; ev <- ev[keep]; w <- w[keep]
  if (any(w > 1L)) {
    ix <- rep.int(seq_along(tm), w)
    tm <- tm[ix]; rank_t <- rank_t[ix]; ev <- ev[ix]
  }
  if (length(tm) == 0L || !any(ev) || anyNA(rank_t)) {
    return(data.frame(time = numeric(0), probability = numeric(0), label = character(0), stringsAsFactors = FALSE))
  }
  ord_df <- data.frame(time = rank_t, event = ev)
  ord_df <- ord_df[order(ord_df[["time"]], !ord_df[["event"]]), , drop = FALSE]
  n <- nrow(ord_df)
  rk <- if (identical(options[["probabilityPlotRankAdjustment"]], "kaplanMeier")) {
    .sap_prob_km_ranks(ord_df)
  } else {
    .sap_prob_johnson_ranks(ord_df)
  }
  if (nrow(rk) == 0L) return(data.frame(time = numeric(0), probability = numeric(0), label = character(0), stringsAsFactors = FALSE))
  ties <- options[["probabilityPlotTies"]]
  if (ties %in% c("highest", "lowest", "mean")) {
    ag <- stats::aggregate(rk[["adjustedRank"]], by = list(time = rk[["time"]]), FUN = function(x) c(lo = min(x), hi = max(x)))
    rk <- data.frame(
      time = ag[["time"]],
      adjustedRank = switch(ties, highest = ag[["x"]][, "hi"], lowest = ag[["x"]][, "lo"], mean = (ag[["x"]][, "hi"] + ag[["x"]][, "lo"]) / 2)
    )
    rk <- rk[order(rk[["time"]]), , drop = FALSE]
  }
  pp <- options[["probabilityPlotPlottingPosition"]]
  prob <- if (identical(pp, "kaplanMeier")) {
    p <- rk[["adjustedRank"]] / n
    if (length(p) > 0L && isTRUE(all.equal(rk[["adjustedRank"]][length(p)], n))) p[length(p)] <- length(p) / (n + 0.001)
    p
  } else {
    .surv_plotting_positions(rk[["adjustedRank"]], n, method = pp)
  }
  out_t <- tm[match(rk[["time"]], rank_t)]
  keep2 <- is.finite(out_t) & out_t > 0 & is.finite(prob)
  out_t <- out_t[keep2]
  prob <- pmin(pmax(prob[keep2], 1e-6), 1 - 1e-6)
  data.frame(
    time        = out_t,
    probability = prob,
    label       = sprintf("%s, %s%%", formatC(out_t, format = "fg", digits = 4), formatC(100 * prob, format = "fg", digits = 4)),
    stringsAsFactors = FALSE
  )
}

.sap_prob_censoring_data <- function(dataset, options) {
  tm <- .sap_extract_surv_times(dataset, options)
  ev <- as.logical(dataset[[options[["eventStatus"]]]])
  keep <- is.finite(tm) & tm > 0 & !is.na(ev) & !ev
  data.frame(time = sort(tm[keep]), stringsAsFactors = FALSE)
}

.sap_prob_predictions <- function(fit, options, times, ci) {
  args <- list(
    type      = "survival",
    t         = times,
    ci        = ci,
    cl        = options[["probabilityPlotConfidenceIntervalsLevel"]],
    B         = as.integer(options[["confidenceIntervalSimulationDraws"]]),
    seed      = if (isTRUE(options[["setSeed"]])) options[["seed"]] else NULL,
    direction = options[["confidenceIntervalBounds"]],
    context   = options[["simulationContext"]],
    transform = function(v) 1 - v
  )
  lbls <- attr(fit, "predictionLabels")
  if (fit[["ncoveffs"]] == 0L && length(lbls) > 1L) {
    attr(fit, "predictionX") <- attr(fit, "predictionLabels") <- NULL
    d <- do.call(.sap_summary_predictions, c(list(fit), args))
    res <- stats::setNames(rep(d, length(lbls)), lbls)
    attr(res, "predictionWarnings") <- attr(d, "predictionWarnings")
    return(res)
  }
  do.call(.sap_summary_predictions, c(list(fit), args))
}

.sap_prob_plot_data <- function(fit_list, options) {
  fit_list <- Filter(function(m) !is.null(m) && !.sap_is_try_error(m), fit_list)
  if (length(fit_list) == 0L) stop("The probability plot requires at least one fitted model.", call. = FALSE)
  if (any(vapply(fit_list, function(m) is.null(attr(m, "probabilityPlotStrata", exact = TRUE)), logical(1L)))) {
    fit_list <- .sap_observed_strata_fits(fit_list, options, "probabilityPlot", mean_design = TRUE)
  }
  disp_ds <- lapply(fit_list, function(m) .sap_prob_display_dataset(.sap_plot_observed_dataset(m), m, options))
  mapped_t <- unlist(lapply(disp_ds, .sap_extract_surv_times, options = options), use.names = FALSE)
  if (!any(is.finite(mapped_t) & mapped_t > 0)) {
    mapped_t <- unlist(lapply(fit_list, function(m) .sap_extract_surv_times(.sap_plot_observed_dataset(m), options)), use.names = FALSE)
  }
  t_rng <- .sap_prob_time_range(mapped_t)
  canvas <- .sap_prob_canvas(options[["probabilityPlotCanvas"]])
  t_seq <- if (identical(canvas[["xTransform"]], "log")) {
    exp(seq(log(t_rng[1L]), log(t_rng[2L]), length.out = 81L))
  } else {
    seq(t_rng[1L], t_rng[2L], length.out = 81L)
  }
  adjusted <- any(vapply(disp_ds, function(d) isTRUE(attr(d, "probabilityPlotAdjusted", exact = TRUE)), logical(1L)))

  get_lbls <- function(m) {
    ls <- names(attr(m, "probabilityPlotStrata"))
    show <- isTRUE(options[["probabilityPlotMergePlotsAcrossStrata"]]) && length(attr(m, "probabilityPlotVariables")) > 0L
    if (!show || (length(ls) == 1L && !nzchar(ls))) ls <- rep(NA_character_, length(ls))
    .sap_plot_level_label(ls, m, options, "probabilityPlot")
  }
  get_dist_lbl <- function(m) {
    d <- .sap_series_label(m, options)
    if (is.null(d) || !nzchar(d)) "Fitted" else d
  }

  emp_list <- list()
  cens_list <- list()
  for (i in seq_along(fit_list)) {
    m <- fit_list[[i]]
    grps <- attr(m, "probabilityPlotStrata")
    lbls <- get_lbls(m)
    dlbl <- get_dist_lbl(m)
    for (j in seq_along(grps)) {
      sub_d <- disp_ds[[i]][grps[[j]], , drop = FALSE]
      if (isTRUE(options[["probabilityPlotEmpiricalPoints"]])) {
        e <- .sap_prob_empirical_data(sub_d, options)
        if (nrow(e) > 0L) {
          e$Level <- lbls[j]
          e$Distribution <- dlbl
          emp_list[[length(emp_list) + 1L]] <- e
        }
      }
      if (isTRUE(options[["probabilityPlotCensoringEvents"]])) {
        ce <- .sap_prob_censoring_data(sub_d, options)
        if (nrow(ce) > 0L) {
          ce$Level <- lbls[j]
          ce$Distribution <- dlbl
          cens_list[[length(cens_list) + 1L]] <- ce
        }
      }
    }
  }
  emp_df <- .sap_safe_rbind(emp_list) %||% data.frame(time = numeric(0), probability = numeric(0), label = character(0), Level = character(0), Distribution = character(0), stringsAsFactors = FALSE)
  cens_df <- .sap_safe_rbind(cens_list) %||% data.frame(time = numeric(0), Level = character(0), Distribution = character(0), stringsAsFactors = FALSE)

  curve_df <- data.frame(time = numeric(0), probability = numeric(0), lCi = numeric(0), uCi = numeric(0),
                         Level = character(0), Distribution = character(0), Group = character(0), stringsAsFactors = FALSE)
  if (isTRUE(options[["probabilityPlotFittedCurve"]])) {
    c_list <- list()
    for (i in seq_along(fit_list)) {
      m <- fit_list[[i]]
      pr <- .sap_prob_predictions(m, options, t_seq[t_seq > 0], ci = isTRUE(options[["probabilityPlotConfidenceIntervals"]]))
      lbls <- get_lbls(m)
      dlbl <- get_dist_lbl(m)
      for (j in seq_along(pr)) {
        d <- pr[[j]]
        lv <- lbls[if (length(lbls) > 1L) j else 1L]
        c_list[[length(c_list) + 1L]] <- data.frame(
          time         = d[[1L]],
          probability  = pmin(pmax(d[["est"]], 1e-6), 1 - 1e-6),
          lCi          = ifelse(is.finite(d[["lcl"]]), pmin(pmax(d[["lcl"]], 1e-6), 1 - 1e-6), NA_real_),
          uCi          = ifelse(is.finite(d[["ucl"]]), pmin(pmax(d[["ucl"]], 1e-6), 1 - 1e-6), NA_real_),
          Level        = lv,
          Distribution = dlbl,
          Group        = paste(i, dlbl, lv, sep = " | "),
          stringsAsFactors = FALSE
        )
      }
    }
    curve_df <- .sap_safe_rbind(c_list) %||% curve_df
    curve_df <- curve_df[is.finite(curve_df$time) & curve_df$time > 0 & is.finite(curve_df$probability), , drop = FALSE]
  }
  list(empirical = emp_df, curve = curve_df, censoring = cens_df, timeRange = t_rng, adjusted = adjusted, canvas = canvas)
}

# ---- Residuals --------------------------------------------------------------

.sap_residual_values <- function(fit, type) {
  eqs <- c(list(attr(fit, "modelTerms")), attr(fit, "modelTerms")[["ancillaryEquations"]])
  surv <- stats::model.frame(fit, orig = TRUE)[[1L]]
  counting <- "start" %in% colnames(surv)
  if (!counting && all(lengths(.sap_model_transformations(attr(fit, "modelTerms"))) == 0L) &&
      all(vapply(eqs, function(eq) length(eq[["factorContrasts"]]) == 0L, logical(1L)))) {
    return(stats::residuals(fit, type = type))
  }
  dataset <- attr(fit, "dataset")
  if (identical(type, "response")) {
    mn <- stats::predict(fit, newdata = dataset, type = "response")[[".pred_time"]]
    tm <- surv[, if (counting) "stop" else 1L]
    return(unname(tm) - mn)
  }
  tm <- surv[, if (counting) "stop" else "time"]
  st <- if (counting) surv[, "start"] else 0
  summary(fit, type = "cumhaz", t = tm, start = st, newdata = dataset,
          cross = FALSE, ci = FALSE, se = FALSE, tidy = TRUE)[["est"]]
}

.sap_compute_residuals <- function(fit, options) {
  try({
    if (identical(options[["censoringType"]], "interval") && identical(options[["residualPlotResidualType"]], "coxSnell")) {
      stop("Cox-Snell residuals are not available for interval-censored data.", call. = FALSE)
    }
    .sap_residual_values(fit, switch(options[["residualPlotResidualType"]], response = "response", coxSnell = "coxsnell"))
  }, silent = TRUE)
}
