# Pure-R Parametric Survival Statistical Engine for `jaspSurvivalNg`.
# Covers all 10 `flexsurv` parametric distributions, frequency weights,
# predictor transformations (scale, power, customPower, Arrhenius, Eyring,
# reciprocal, customExponent, root, orthogonal polynomial, natural cubic spline),
# factor contrasts (treatment, SAS, sum, helmert, poly), ancillary parameter
# regressions, fixed baseline & regression parameter restrictions, native design
# standardization (including Gompertz time scaling), nested-model LRT checks,
# formatted model equations, simulation bounds, conditioning, and population
# standardization. Zero `jaspBase` / `ggplot2` / `scales` dependencies.

.sap_distributions <- c(
  exponential              = "exp",
  gamma                    = "gamma",
  generalizedF             = "genf",
  generalizedGamma         = "gengamma",
  gompertz                 = "gompertz",
  logLogistic              = "llogis",
  logNormal                = "lnorm",
  weibull                  = "weibull",
  generalizedGammaOriginal = "gengamma.orig",
  generalizedFOriginal     = "genf.orig"
)

.sap_distribution_options <- paste0(
  "selectedParametricDistributions",
  toupper(substring(names(.sap_distributions), 1L, 1L)),
  substring(names(.sap_distributions), 2L)
)

.sap_prediction_types <- c(
  survivalTime               = "quantile",
  timeRatio                  = "quantile",
  relativeSurvivalTime       = "quantile",
  survivalProbability        = "survival",
  failureProbability         = "survival",
  hazard                     = "hazard",
  cumulativeHazard           = "cumhaz",
  restrictedMeanSurvivalTime = "rmst"
)

.sap_model_prediction_options <- paste0(
  "predictionsOutcome",
  toupper(substring(names(.sap_prediction_types), 1L, 1L)),
  substring(names(.sap_prediction_types), 2L)
)

.sap_model_prediction_time_options <- setdiff(
  .sap_model_prediction_options,
  paste0("predictionsOutcome", c("SurvivalTime", "TimeRatio", "RelativeSurvivalTime"))
)

.sap_lifetime_summary_options <- paste0("predictionsLifetime", c("Percentiles", "Median", "Mean"))

# Exact SI Boltzmann constant in eV/K
.sap_boltzmann_ev <- 1.380649e-23 / 1.602176634e-19

.sap_interaction_symbol <- " \u273B "

.sap_is_try_error <- function(x) inherits(x, "try-error")

.sap_error_message <- function(x) {
  if (inherits(x, "try-error")) {
    cond <- attr(x, "condition", exact = TRUE)
    if (!is.null(cond)) return(conditionMessage(cond))
    return(as.character(x)[1L])
  }
  if (inherits(x, "condition")) return(conditionMessage(x))
  as.character(x)[1L]
}

.sap_set_seed <- function(options) {
  if (isTRUE(options[["setSeed"]])) {
    set.seed(as.integer(options[["seed"]] %||% 1L))
  }
  invisible(NULL)
}

.sap_has_subgroups <- function(options) {
  sg <- unlist(options[["subgroup"]], use.names = FALSE)
  length(sg) > 0L && any(nzchar(sg))
}

.sap_predictor_groups <- function(predictors) {
  if (ncol(predictors) == 0L) return(rep(1L, nrow(predictors)))
  interaction(lapply(predictors, function(x) match(x, unique(x))), drop = TRUE, lex.order = TRUE)
}

.sap_subgroup_factor <- function(dataset, options) {
  vars <- unlist(options[["subgroup"]], use.names = FALSE)
  vars <- vars[nzchar(vars)]
  .surv_subgroup_factor(dataset, vars)
}

.sap_option_to_dist <- function(opt_name) {
  unname(.sap_distributions[[opt_name]])
}

.sap_dist_display_name <- function(dist_or_opt) {
  if (dist_or_opt %in% names(.sap_distributions)) {
    dist_or_opt <- .sap_option_to_dist(dist_or_opt)
  }
  switch(
    dist_or_opt,
    "exp"           = "Exponential",
    "gamma"         = "Gamma",
    "genf"          = "Generalized F",
    "gengamma"      = "Generalized gamma",
    "gompertz"      = "Gompertz",
    "llogis"        = "Log-logistic",
    "lnorm"         = "Log-normal",
    "weibull"       = "Weibull",
    "gengamma.orig" = "Generalized gamma (original)",
    "genf.orig"     = "Generalized F (original)",
    dist_or_opt
  )
}

.sap_get_distributions <- function(options) {
  if (!(options[["distribution"]] %in% c("all", "bestAic", "bestBic"))) {
    if (identical(options[["distribution"]], "gompertz") && .sap_uses_eyring(options)) {
      jaspNg::jasp_validation_error(
        "Gompertz does not support the Eyring specification. Select another distribution or choose another term transformation."
      )
    }
    return(.sap_option_to_dist(options[["distribution"]]))
  }
  selected <- vapply(.sap_distribution_options, function(nm) isTRUE(options[[nm]]), logical(1L))
  dists <- unname(.sap_distributions[selected])
  if (.sap_uses_eyring(options)) {
    dists <- dists[dists != "gompertz"]
    if (length(dists) == 0L) {
      jaspNg::jasp_validation_error(
        "No selected distribution supports the Eyring specification. Select at least one distribution other than Gompertz."
      )
    }
  }
  if (length(dists) == 0L) {
    jaspNg::jasp_validation_error("No parametric distribution selected. Please select at least one parametric distribution.")
  }
  dists
}

.sap_components <- function(options) {
  if (!identical(options[["analysisType"]], "mixture")) return(1L)
  sel <- options[["mixtureComponents"]]
  if (sel %in% c("all", "bestAic", "bestBic")) {
    return(seq_len(as.integer(options[["mixtureMaximumComponents"]])))
  }
  as.integer(sel)
}

.sap_components_label <- function(k) {
  vapply(as.integer(k), function(n) {
    if (n == 1L) "1 component" else sprintf("%d components", n)
  }, character(1L))
}

.sap_multiple_models <- function(options) length(options[["modelTerms"]]) > 1L
.sap_best_model_selection <- function(options) {
  .sap_multiple_models(options) && (options[["interpretModel"]] %in% c("bestAic", "bestBic"))
}
.sap_family_selection <- function(options) options[["distribution"]]
.sap_multiple_families <- function(options) {
  (.sap_family_selection(options) %in% c("all", "bestAic", "bestBic")) && length(.sap_get_distributions(options)) > 1L
}
.sap_component_selection <- function(options) {
  if (!identical(options[["analysisType"]], "mixture")) return("1")
  options[["mixtureComponents"]]
}
.sap_multiple_components <- function(options) {
  identical(options[["analysisType"]], "mixture") &&
    (.sap_component_selection(options) %in% c("all", "bestAic", "bestBic")) &&
    as.integer(options[["mixtureMaximumComponents"]]) > 1L
}
.sap_selection_criterion <- function(sel) if (identical(sel, "bestBic")) "bic" else "aic"

.sap_series_label <- function(fit, options) {
  if (!identical(options[["analysisType"]], "mixture")) {
    return(attr(fit, "distribution"))
  }
  sprintf("%s, %d comp.", attr(fit, "distribution"), as.integer(attr(fit, "components")))
}

.sap_merge_plots_across_families <- function(options, output) {
  opt_nm <- if (identical(output, "modelPrediction")) {
    "predictionsMergeSeriesAcrossDistributions"
  } else {
    paste0(output, "MergePlotsAcrossDistributions")
  }
  isTRUE(options[[opt_nm]]) && identical(.sap_family_selection(options), "all") && !.sap_best_model_selection(options)
}

.sap_merge_plots_across_components <- function(options, output) {
  if (output %in% c("densityPlot", "mixtureComponentPlot")) return(FALSE)
  opt_nm <- if (identical(output, "modelPrediction")) {
    "predictionsMergeSeriesAcrossComponents"
  } else {
    paste0(output, "MergePlotsAcrossComponents")
  }
  identical(options[["analysisType"]], "mixture") &&
    isTRUE(options[[opt_nm]]) &&
    identical(.sap_component_selection(options), "all") &&
    !.sap_best_model_selection(options)
}

.sap_merge_plots_across_subgroups <- function(options, output) {
  if (output %in% c("densityPlot", "mixtureComponentPlot")) return(FALSE)
  opt_nm <- if (identical(output, "modelPrediction")) {
    "predictionsMergeSeriesAcrossSubgroups"
  } else {
    paste0(output, "MergePlotsAcrossSubgroups")
  }
  .sap_has_subgroups(options) && isTRUE(options[[opt_nm]])
}

.sap_merge_plots <- function(options, output) {
  .sap_merge_plots_across_families(options, output) ||
    .sap_merge_plots_across_components(options, output) ||
    .sap_merge_plots_across_subgroups(options, output)
}

.sap_safe_rbind <- function(dfs) {
  dfs <- dfs[!vapply(dfs, function(x) is.null(x) || length(x) == 0L || (is.data.frame(x) && nrow(x) == 0L), logical(1L))]
  if (length(dfs) == 0L) return(NULL)
  cols_u <- unique(unlist(lapply(dfs, colnames), use.names = FALSE))
  for (i in seq_along(dfs)) {
    miss <- setdiff(cols_u, colnames(dfs[[i]]))
    for (col in miss) dfs[[i]][[col]] <- NA
    dfs[[i]] <- dfs[[i]][, cols_u, drop = FALSE]
  }
  out <- do.call(rbind, dfs)
  rownames(out) <- NULL
  out
}

.sap_safe_simplify <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(df)
  for (col in c("model", "components", "distribution", "subgroup")) {
    df[[col]] <- factor(df[[col]], levels = unique(df[[col]]))
  }
  df <- do.call(rbind, lapply(split(df, df[["subgroup"]]), function(sg) {
    sg <- do.call(rbind, lapply(split(sg, sg[["distribution"]]), function(dist_df) {
      dist_df <- do.call(rbind, lapply(split(dist_df, dist_df[["components"]]), function(comp_df) {
        comp_df[["model"]][duplicated(comp_df[["model"]])] <- NA
        comp_df
      }))
      dist_df[["components"]][duplicated(dist_df[["components"]])] <- NA
      dist_df
    }))
    sg[["distribution"]][duplicated(sg[["distribution"]])] <- NA
    sg
  }))
  df[["subgroup"]][duplicated(df[["subgroup"]])] <- NA
  df[["model"]]        <- as.character(df[["model"]])
  df[["components"]]   <- suppressWarnings(as.integer(as.character(df[["components"]])))
  df[["distribution"]] <- as.character(df[["distribution"]])
  df[["subgroup"]]     <- as.character(df[["subgroup"]])
  rownames(df) <- NULL
  df
}

# ---- Safe Numeric Expression Parser -----------------------------------------

.sap_numeric_expression <- function(expression, multiple = FALSE, allow_spaces = FALSE) {
  if (!is.character(expression) || length(expression) != 1L) return(expression)
  text <- trimws(expression)
  if (multiple) text <- paste0("c(", gsub("[;|\r\n\t]+", ",", text), ")")

  evaluate <- function(txt) {
    allowed_fns <- c(
      "+", "-", "*", "/", "^", "%%", "%/%", "(", ":", "c", "seq", "seq_len", "seq_along", "rep",
      "abs", "sign", "sqrt", "exp", "expm1", "log", "log1p", "log2", "log10", "round", "signif",
      "floor", "ceiling", "trunc", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh",
      "min", "max", "sum", "prod", "mean", "median",
      "qnorm", "pnorm", "qchisq", "pchisq", "qt", "pt", "qf", "pf", "qgamma", "pgamma", "qbeta", "pbeta",
      "qweibull", "pweibull"
    )
    valid <- function(node) {
      if (is.numeric(node) || is.logical(node) || is.null(node)) return(TRUE)
      if (is.name(node)) return(as.character(node) %in% c("pi", "Inf", "NaN", "NA"))
      if (!is.call(node)) return(FALSE)
      head <- node[[1L]]
      ok <- if (is.name(head)) {
        as.character(head) %in% allowed_fns
      } else {
        is.call(head) && identical(head[[1L]], as.name("::")) &&
          is.name(head[[2L]]) && is.name(head[[3L]]) &&
          (as.character(head[[2L]]) %in% c("base", "stats")) &&
          (as.character(head[[3L]]) %in% allowed_fns)
      }
      ok && all(vapply(as.list(node)[-1L], valid, logical(1L)))
    }
    parsed <- parse(text = txt)
    if (length(parsed) != 1L || !valid(parsed[[1L]])) {
      stop("Expression inputs allow numeric arithmetic and mathematical functions only.", call. = FALSE)
    }
    fn_env <- stats::setNames(lapply(allowed_fns, function(nm) {
      if (exists(nm, envir = baseenv(), inherits = FALSE)) {
        get(nm, envir = baseenv())
      } else {
        getExportedValue("stats", nm)
      }
    }), allowed_fns)
    eval(parsed, envir = list2env(fn_env, parent = baseenv()))
  }

  val <- try(evaluate(text), silent = TRUE)
  if (multiple && allow_spaces && inherits(val, "try-error")) {
    txt2 <- gsub("[;|\r\n\t]+", ",", trimws(expression))
    txt2 <- paste(strsplit(txt2, "[[:space:]]+")[[1L]], collapse = ",")
    val <- try(evaluate(paste0("c(", txt2, ")")), silent = TRUE)
  }
  val
}

.sap_finite_numeric <- function(value, expected_length = NULL) {
  valid <- is.numeric(value) && !is.complex(value) && length(value) > 0L && all(is.finite(value))
  if (!is.null(expected_length)) valid <- valid && (length(value) == expected_length)
  valid
}

.sap_clean_custom_numbers <- function(x, message) {
  if (is.numeric(x) && length(x) > 0L) {
    if (any(!is.finite(x))) jaspNg::jasp_validation_error(message)
    return(as.numeric(x))
  }
  x <- as.character(x %||% "")[1L]
  x <- trimws(x)
  x <- sub("^c\\s*\\(", "", x)
  x <- sub("\\)$", "", x)
  x <- trimws(x)
  x <- gsub("^,+|,+$", "", x)
  if (!nzchar(x)) jaspNg::jasp_validation_error(message)
  parts <- trimws(strsplit(x, ",", fixed = TRUE)[[1L]])
  parts <- parts[nzchar(parts)]
  nums <- suppressWarnings(as.numeric(parts))
  if (length(nums) == 0L || any(!is.finite(nums))) jaspNg::jasp_validation_error(message)
  nums
}

# ---- Frequency Weights & Compressed Fitting ---------------------------------

.sap_case_weights <- function(dataset, options) {
  wcol <- options[["weights"]]
  if (!is.null(wcol) && nzchar(wcol) && (wcol %in% names(dataset))) {
    return(as.double(dataset[[wcol]]))
  }
  rep(1.0, nrow(dataset))
}

.sap_weighted_mean <- function(value, weights) {
  if (all(weights == 1)) return(mean(value))
  stats::weighted.mean(value, weights)
}

.sap_weighted_sd <- function(value, weights) {
  if (all(weights == 1)) return(stats::sd(value))
  center <- .sap_weighted_mean(value, weights)
  sqrt(sum(weights * (value - center)^2) / (sum(weights) - 1))
}

.sap_weighted_col_means <- function(design, weights) {
  stopifnot(nrow(design) == length(weights))
  if (all(weights == 1)) return(unname(colMeans(design)))
  unname(colSums(design * (weights / sum(weights))))
}

.sap_frequency_quantile <- function(value, weights, probabilities) {
  if (all(weights == 1)) return(stats::quantile(value, probabilities, names = FALSE, type = 7L))
  ord <- order(value)
  value <- value[ord]
  cum_w <- cumsum(weights[ord])
  sz <- sum(weights)
  pos <- 1 + (sz - 1) * probabilities
  lo <- floor(pos)
  frac <- pos - lo
  lo_i <- findInterval(lo - 1, cum_w) + 1L
  hi_i <- findInterval(pmin(lo + 1, sz) - 1, cum_w) + 1L
  (1 - frac) * value[lo_i] + frac * value[hi_i]
}

.sap_frequency_polynomial <- function(value, weights, degree) {
  center <- .sap_weighted_mean(value, weights)
  x <- value - center
  design <- outer(x, 0L:degree, `^`) * sqrt(weights)
  qr_obj <- qr(design)
  basis <- qr.qy(qr_obj, qr_obj$qr * (row(qr_obj$qr) == col(qr_obj$qr)))
  norm2 <- colSums(basis^2)
  alpha <- (colSums(x * basis^2) / norm2 + center)[seq_len(degree)]
  list(alpha = alpha, norm2 = c(1, norm2))
}

.sap_extract_surv_times <- function(dataset, options) {
  switch(
    options[["censoringType"]],
    "counting" = c(dataset[[options[["intervalStart"]]]], dataset[[options[["intervalEnd"]]]]),
    "interval" = stats::na.omit(c(dataset[[options[["intervalStart"]]]], dataset[[options[["intervalEnd"]]]])),
    dataset[[options[["timeToEvent"]]]]
  )
}

.sap_get_surv_object <- function(options, dataset) {
  if (identical(options[["censoringType"]], "left")) {
    tm <- as.numeric(dataset[[options[["timeToEvent"]]]])
    ev <- as.numeric(dataset[[options[["eventStatus"]]]])
    return(survival::Surv(time = ifelse(ev == 1, tm, -Inf), time2 = tm, type = "interval2"))
  }
  .surv_build_surv_object(
    df_safe        = dataset,
    censoring_type = options[["censoringType"]],
    time_col       = options[["timeToEvent"]],
    start_col      = options[["intervalStart"]],
    end_col        = options[["intervalEnd"]],
    event_col      = options[["eventStatus"]]
  )
}

.sap_get_surv_expr <- function(options) {
  if (identical(options[["censoringType"]], "left")) {
    return(sprintf(
      "Surv(time = ifelse(%2$s == 1, %1$s, -Inf), time2 = %1$s, type = 'interval2')",
      options[["timeToEvent"]], options[["eventStatus"]]
    ))
  }
  .surv_build_surv_expr(
    censoring_type = options[["censoringType"]],
    time_col       = options[["timeToEvent"]],
    start_col      = options[["intervalStart"]],
    end_col        = options[["intervalEnd"]],
    event_col      = options[["eventStatus"]]
  )
}

.sap_frequency_initials <- function(fit_call, distribution) {
  weights <- fit_call[["weights"]]
  if (is.null(weights) || all(weights == 1)) {
    if (!identical(distribution, "gompertz")) return(NULL)
    weights <- rep(1.0, nrow(fit_call[["data"]]))
  }
  f_eval <- fit_call[["formula"]]
  environment(f_eval) <- asNamespace("survival")
  response <- stats::model.response(stats::model.frame(f_eval, fit_call[["data"]]))
  counting <- identical(attr(response, "type"), "counting")
  if (!counting && !(distribution %in% c("gamma", "gengamma", "genf", "genf.orig", "gengamma.orig", "gompertz"))) {
    return(NULL)
  }
  Y <- get("check.flexsurv.response", envir = asNamespace("flexsurv"))(response)
  time <- ifelse(Y[, "status"] == 3 & is.finite(Y[, "time2"]),
                 (Y[, "time1"] + Y[, "time2"]) / 2, Y[, "time1"])
  mean_t <- .sap_weighted_mean(time, weights)
  pos <- time > 0
  log_t <- log(time[pos])
  mean_log <- .sap_weighted_mean(log_t, weights[pos])
  sd_log <- .sap_weighted_sd(log_t, weights[pos])
  switch(
    distribution,
    gamma = {
      v <- .sap_weighted_sd(time, weights)^2
      c(mean_t^2 / v, mean_t / v)
    },
    gengamma      = c(mean_log, sd_log, 0),
    genf          = c(mean_log, sd_log, 0, 1),
    genf.orig     = c(mean_log, sd_log, 1, 1),
    gengamma.orig = c(1, mean_t, 1),
    gompertz = {
      init <- c(0.001, 1 / mean_t)
      mx <- max(time)
      if (flexsurv::pgompertz(mx, shape = init[1L], rate = init[2L]) == 1) {
        init <- rep(1 / mx, 2L)
      }
      init
    },
    exp     = 1 / mean_t,
    weibull = c(1.64 / sd_log^2, exp(mean_log + 0.572)),
    lnorm   = c(mean_log, sd_log),
    llogis  = {
      sc <- .sap_frequency_quantile(time, weights, 0.5)
      sh <- 1 / log(.sap_frequency_quantile(time, weights, 0.25) / sc, base = 3)
      c(if (sh < 0) 1 else sh, sc)
    }
  )
}

.sap_frequency_fit_summary <- function(fit) {
  if (!inherits(fit, "flexsurvreg")) return(fit)
  weights <- fit[["data"]][["m"]][["(weights)"]]
  if (is.null(weights)) weights <- rep(1.0, nrow(fit[["data"]][["m"]]))
  means <- unlist(lapply(fit[["data"]][["mml"]], function(val) {
    if (is.null(val)) return(numeric(0))
    .sap_weighted_col_means(val[, -1L, drop = FALSE], weights)
  }), use.names = FALSE)
  fit[["datameans"]] <- stats::setNames(means, names(fit[["datameans"]]))
  fit[["N"]]         <- sum(weights)
  fit[["BIC"]]       <- -2 * fit[["loglik"]] + log(fit[["N"]]) * fit[["npars"]]
  fit[["events"]]    <- sum(weights * (fit[["data"]][["Y"]][, "status"] == 1))
  fit[["trisk"]]     <- sum(weights * fit[["data"]][["Y"]][, "time"])
  fit
}

.sap_compressed_fit <- function(fit_call, fit_fn = flexsurv::flexsurvreg) {
  dataset <- fit_call[["data"]]
  formulas <- c(list(fit_call[["formula"]]), fit_call[["anc"]])
  vars <- unique(unlist(lapply(formulas, all.vars), use.names = FALSE))
  keys <- lapply(dataset[vars], function(v) match(v, unique(v)))
  keys <- do.call(paste, c(keys, sep = "|"))
  rows <- which(!duplicated(keys))
  if (length(rows) > 0.9 * nrow(dataset)) {
    return(.sap_frequency_fit_summary(do.call(fit_fn, fit_call)))
  }

  idx <- match(keys, keys[rows])
  weights <- fit_call[["weights"]]
  if (is.null(weights)) weights <- rep(1.0, nrow(dataset))
  grp_w <- as.vector(rowsum(weights, idx, reorder = FALSE))

  if (identical(fit_fn, flexsurv::flexsurvreg) && is.null(fit_call[["inits"]])) {
    pilot <- fit_call
    pilot[["method"]]  <- "BFGS"
    pilot[["lower"]]   <- pilot[["upper"]] <- NULL
    pilot[["control"]] <- list(maxit = 0)
    pilot[["hessian"]] <- FALSE
    init_fit <- do.call(flexsurv::flexsurvreg, pilot)
    fit_call[["inits"]] <- unname(init_fit[["res"]][, "est"])
  }

  fit_call[["subset"]] <- rows
  fit_w <- weights
  fit_w[rows] <- grp_w
  fit_call[["weights"]] <- as.double(fit_w)
  fit <- do.call(fit_fn, fit_call)
  if (!inherits(fit, "flexsurvreg")) return(fit)

  expand_mat <- function(val) {
    if (is.null(val)) return(NULL)
    out <- val[idx, , drop = FALSE]
    for (a in setdiff(names(attributes(val)), c("dim", "dimnames"))) {
      attr(out, a) <- attr(val, a)
    }
    rownames(out) <- rownames(dataset)
    out
  }
  mf <- fit[["data"]][["m"]]
  fit[["data"]][["m"]] <- mf[idx, , drop = FALSE]
  mat_cols <- names(mf)[vapply(mf, is.matrix, logical(1L))]
  if (length(mat_cols) > 0L) {
    t_eval <- fit[["covdata"]][["terms"]]
    environment(t_eval) <- asNamespace("survival")
    full_mf <- stats::model.frame(formula = t_eval, data = dataset, na.action = stats::na.pass)
    fit[["data"]][["m"]][mat_cols] <- full_mf[mat_cols]
  }
  rownames(fit[["data"]][["m"]]) <- rownames(dataset)
  fit[["data"]][["m"]][["(weights)"]] <- as.double(weights)
  fit[["data"]][["Y"]]   <- expand_mat(fit[["data"]][["Y"]])
  fit[["data"]][["mml"]] <- lapply(fit[["data"]][["mml"]], expand_mat)
  fit[["logliki"]]       <- fit[["logliki"]][idx]
  .sap_frequency_fit_summary(fit)
}

# ---- Temperature & Eyring Helpers -------------------------------------------

.sap_kelvin <- function(value, unit) {
  switch(unit, kelvin = value, celsius = value + 273.15, fahrenheit = (value - 32) * 5 / 9 + 273.15, value)
}

.sap_temperature_expr <- function(variable, unit) {
  num_expr <- paste0("as.numeric(as.character(", variable, "))")
  switch(
    unit,
    kelvin     = num_expr,
    celsius    = paste0("(", num_expr, " + 273.15)"),
    fahrenheit = paste0("((", num_expr, " - 32) * 5/9 + 273.15)"),
    num_expr
  )
}

.sap_eyring_log_expr <- function(variable, unit) {
  paste(deparse(str2lang(paste0("log(", .sap_temperature_expr(variable, unit), ")")), width.cutoff = 500L), collapse = "")
}

.sap_temperature_unit_label <- function(unit) {
  switch(unit, kelvin = "from Kelvin", celsius = "from Celsius", fahrenheit = "from Fahrenheit", unit)
}

.sap_equation_has_eyring <- function(equation) {
  any(vapply(equation[["transformations"]], function(s) identical(s[["transformation"]], "eyring"), logical(1L)))
}

.sap_uses_eyring <- function(options) {
  any(vapply(options[["modelTerms"]], .sap_equation_has_eyring, logical(1L)))
}

.sap_check_eyring_models <- function(models) {
  for (m in models) {
    for (eq in m[["ancillaryEquations"]]) {
      if (.sap_equation_has_eyring(eq)) {
        jaspNg::jasp_validation_error(
          "The Eyring preset is available only for the location equation. Choose another transformation for ancillary parameters."
        )
      }
    }
  }
  invisible(NULL)
}

.sap_eyring_fixed <- function(dataset, equation, formula, family, parameter) {
  vars <- names(equation[["transformations"]])[vapply(
    equation[["transformations"]],
    function(s) identical(s[["transformation"]], "eyring"),
    logical(1L)
  )]
  if (length(vars) == 0L) return(numeric(0))
  if (!identical(parameter, family[["location"]]) || identical(family[["family"]], "gompertz")) {
    stop("The Eyring structural coefficient has no supported native parameter mapping.", call. = FALSE)
  }
  f_eval <- formula
  environment(f_eval) <- asNamespace("survival")
  mm <- stats::model.matrix(f_eval, stats::model.frame(f_eval, dataset))
  labels <- attr(stats::terms(f_eval), "term.labels")
  fixed <- numeric(0)
  for (v in vars) {
    expr <- .sap_eyring_log_expr(v, equation[["transformations"]][[v]][["temperatureUnit"]])
    idx <- which(attr(mm, "assign") == match(expr, labels))
    if (length(idx) != 1L) stop("The Eyring structural term does not match one native design column.", call. = FALSE)
    fixed[colnames(mm)[idx]] <- if (family[["family"]] %in% c("exp", "gamma")) 1 else -1
  }
  fixed
}

.sap_eyring_omission_note <- function(options) {
  if (.sap_uses_eyring(options) &&
      (options[["distribution"]] %in% c("all", "bestAic", "bestBic")) &&
      isTRUE(options[["selectedParametricDistributionsGompertz"]])) {
    return("Gompertz was omitted because it does not support the Eyring specification.")
  }
  NULL
}

.sap_eyring_initials <- function(fit_call, schema, fixed) {
  spec <- schema[["specification"]]
  if (length(spec[["structuralFixed"]]) == 0L) return(fit_call)
  if (is.null(fit_call[["inits"]])) {
    fit_call[["inits"]] <- unname(schema[["fit"]][["res"]][, "est"])
  }
  adjustments <- list()
  for (par_nm in names(spec[["equations"]])) {
    eq <- spec[["equations"]][[par_nm]]
    structural <- eq[["structuralFixed"]]
    if (length(structural) == 0L) next
    idx <- match(names(structural), spec[["parameterNames"]])
    diff_v <- fit_call[["inits"]][idx] - structural
    delta <- 0
    if (any(diff_v != 0) && !(par_nm %in% names(fixed))) {
      mat <- schema[["fit"]][["data"]][["mml"]][[par_nm]]
      cols <- match(names(structural), eq[["slopeNames"]]) + 1L
      w <- fit_call[["weights"]]
      if (is.null(w)) w <- rep(1.0, nrow(mat))
      if (length(w) != nrow(mat) || any(!is.finite(w) | w < 0) || any(!is.finite(mat[, cols, drop = FALSE]))) {
        stop("The Eyring initial values require finite design columns and finite nonnegative fitting weights.", call. = FALSE)
      }
      if (!any(w > 0)) {
        stop("The Eyring initial adjustment is undefined when the fitting weights have zero total.", call. = FALSE)
      }
      w <- w / max(w)
      means <- colSums(mat[, cols, drop = FALSE] * w) / sum(w)
      delta <- sum(means * diff_v)
      if (!is.finite(delta)) {
        stop("The Eyring structural initial adjustment exceeds the supported numerical range.", call. = FALSE)
      }
      if (delta != 0) {
        bl <- eq[["baselineIndex"]]
        eta <- eq[["transform"]](fit_call[["inits"]][bl]) + delta
        val <- eq[["inverseLink"]](eta)
        if (!is.finite(val) || !is.finite(eq[["transform"]](val))) {
          stop("The Eyring initial baseline cannot be represented on the native parameter scale.", call. = FALSE)
        }
        fit_call[["inits"]][bl] <- val
      }
    }
    fit_call[["inits"]][idx] <- structural
    adjustments[[par_nm]] <- delta
  }
  attr(fit_call, "structuralInitialAdjustment") <- adjustments
  fit_call
}

.sap_eyring_controls <- function(fit_call, schema) {
  spec <- schema[["specification"]]
  if (length(spec[["structuralFixed"]]) == 0L) return(fit_call)
  free <- setdiff(seq_along(spec[["parameterNames"]]), fit_call[["fixedpars"]])
  if (is.null(fit_call[["method"]])) fit_call[["method"]] <- "BFGS"
  if (identical(fit_call[["method"]], "BFGS") &&
      (is.null(fit_call[["control"]][["maxit"]]) || fit_call[["control"]][["maxit"]] != 0)) {
    fit_call[["control"]][["maxit"]]  <- 10000
    fit_call[["control"]][["reltol"]] <- 0
    fit_call[["control"]][["ndeps"]]  <- rep(1e-5, length(free))
  }
  fit_call
}

# ---- Factor Contrasts -------------------------------------------------------

.sap_factor_contrast_spec <- function(row) {
  coding <- row[["factorContrast"]] %||% "treatment"
  ref <- if (coding %in% c("treatment", "SAS")) row[["factorReference"]] else NULL
  list(contrast = coding, referenceLevel = ref)
}

.sap_factor_reference <- function(value, spec) {
  lvls <- levels(value)
  if (is.null(spec)) return(lvls[1L])
  coding <- spec[["contrast"]]
  if (!(coding %in% c("treatment", "SAS"))) return(lvls[1L])
  ref <- spec[["referenceLevel"]]
  if (is.null(ref) || !nzchar(ref)) return(lvls[1L])
  ref
}

.sap_factor_contrast_call <- function(value, spec) {
  lvls <- levels(value)
  lit <- vapply(lvls, function(lv) {
    pts <- utf8ToInt(enc2utf8(lv))
    if (any(pts > 127L)) {
      return(paste0("base::intToUtf8(", paste(deparse(as.numeric(pts), width.cutoff = 500L), collapse = ""), ")"))
    }
    paste(deparse(lv, width.cutoff = 500L), collapse = "")
  }, character(1L))
  lit <- paste0("c(", paste(lit, collapse = ", "), ")")
  cnt <- paste0("length(", lit, ")")
  coding <- spec[["contrast"]]
  switch(
    coding,
    treatment = ,
    SAS       = paste0("stats::contr.treatment(", cnt, ", base = ", match(.sap_factor_reference(value, spec), lvls), ")"),
    sum       = paste0("stats::contr.sum(", cnt, ")"),
    helmert   = paste0("stats::contr.helmert(", cnt, ")"),
    poly      = paste0("stats::contr.poly(", cnt, ")"),
    paste0("stats::contr.treatment(", cnt, ", base = 1L)")
  )
}

.sap_check_factor_data <- function(dataset, equation, s2d = list()) {
  for (v in equation[["factorVariables"]]) {
    val <- dataset[[v]]
    lbl <- .sap_decode_name(v, s2d)
    if (nlevels(val) < 2L) {
      jaspNg::jasp_validation_error(
        sprintf("Factor '%s' needs at least two observed levels in the fitting data.", lbl)
      )
    }
    ref <- .sap_factor_reference(val, equation[["factorContrasts"]][[v]])
    if (!(ref %in% levels(val))) {
      jaspNg::jasp_validation_error(sprintf(
        "The selected reference level '%s' for factor '%s' is absent from the fitting data. Choose a level present in this subgroup or change the subgroup selection.",
        ref, lbl
      ))
    }
  }
  invisible(NULL)
}

.sap_fitted_factor_reference <- function(fit, variable) {
  training <- attr(fit, "dataset")[[variable]]
  equations <- attr(fit, "equations")[["equations"]]
  for (detail in equations) {
    eq <- detail[["equation"]]
    if (variable %in% unlist(eq[["components"]], use.names = FALSE)) {
      return(.sap_factor_reference(training, eq[["factorContrasts"]][[variable]]))
    }
  }
  levels(training)[1L]
}

.sap_factor_coef_tokens <- function(fit, equation, s2d = list()) {
  dataset <- attr(fit, "dataset")
  repl <- character(0)
  for (v in names(equation[["factorContrasts"]])) {
    spec <- equation[["factorContrasts"]][[v]]
    expr <- .sap_predictor_expr(v, equation, dataset, rep(1.0, nrow(dataset)), s2d)
    coding <- spec[["contrast"]]
    mat <- eval(str2lang(.sap_factor_contrast_call(dataset[[v]], spec)))
    cols <- colnames(mat)
    if (is.null(cols)) cols <- as.character(seq_len(ncol(mat)))
    lbl <- .sap_decode_name(v, s2d)
    labels <- if (coding %in% c("treatment", "SAS")) {
      vapply(cols, function(col) sprintf("%s = %s", lbl, levels(dataset[[v]])[as.integer(col)]), character(1L))
    } else {
      ctype <- switch(coding, sum = "Sum", helmert = "Helmert", poly = "Orthogonal polynomial", coding)
      vapply(cols, function(col) sprintf("%s contrast %s (%s)", lbl, col, ctype), character(1L))
    }
    repl <- c(repl, stats::setNames(labels, paste0(expr, cols)))
  }
  repl
}

.sap_factor_design_columns <- function(fit, equation, columns, s2d = list()) {
  f_del <- stats::delete.response(stats::terms(equation[["formula"]]))
  labels <- attr(f_del, "term.labels")
  facs <- names(equation[["equation"]][["factorContrasts"]])
  if (length(facs) == 0L) return(character(0))
  dataset <- attr(fit, "dataset")
  terms <- vapply(
    facs,
    function(v) .sap_predictor_expr(v, equation[["equation"]], dataset, rep(1.0, nrow(dataset)), s2d),
    character(1L)
  )
  sel <- which(equation[["slopeTerms"]] %in% match(terms, labels))
  intersect(columns, colnames(equation[["matrix"]])[-1L][sel])
}

.sap_retained_contrast_warning <- function(w, fit) {
  exprs <- as.character(unique(unlist(lapply(fit[["all.contrasts"]], names), use.names = FALSE)))
  exprs <- exprs[startsWith(exprs, "stats::C(")]
  if (length(exprs) == 0L) return(FALSE)
  conditionMessage(w) %in% gettextf("contrasts dropped from factor %s", exprs, domain = "R-stats")
}

# ---- Predictor Transformations & Model Preparation --------------------------

.sap_prepare_model_terms <- function(options) {
  components <- max(.sap_components(options))
  mixture    <- identical(options[["analysisType"]], "mixture")
  ancillary  <- isTRUE(options[["modelAncillaryParameterRegression"]])
  s2d        <- options[["safeToDisplay"]] %||% list()

  options[["modelTerms"]] <- lapply(
    options[["modelTerms"]],
    .sap_prepare_equation,
    advanced   = isTRUE(options[["modelAdvancedSpecification"]]),
    modifiers  = options[["modelAdvancedSpecificationTerms"]],
    components = components,
    mixture    = mixture,
    factors    = options[["factors"]],
    s2d        = s2d
  )

  families <- .sap_get_distributions(options)
  slots <- max(vapply(families, function(fam) length(.sap_parameter_slots(fam)), integer(1L)), 0L)
  loc_keys <- vapply(options[["modelTerms"]], function(m) m[["name"]], character(1L))
  if (!identical(loc_keys, paste0("model", seq_along(loc_keys)))) {
    for (i in seq_along(options[["modelTerms"]])) {
      options[["modelTerms"]][[i]][["name"]] <- paste0("model", i)
    }
    loc_keys <- paste0("model", seq_along(options[["modelTerms"]]))
  }

  anc_models <- list()
  if (ancillary) {
    for (slot in seq_len(slots)) {
      pfx <- paste0("modelAncillaryParameter", slot)
      rows <- options[[paste0(pfx, "ModelTerms")]]
      # Pad/align ancillary model rows to match location model count when called programmatically
      while (length(rows) < length(loc_keys)) {
        k_idx <- length(rows) + 1L
        rows[[k_idx]] <- list(components = list(), name = paste0("ancillary", slot, "model", k_idx), title = paste("Model", k_idx))
      }
      rows <- rows[seq_along(loc_keys)]
      anc_models[[slot]] <- rows
    }
  }

  for (i in seq_along(options[["modelTerms"]])) {
    model <- options[["modelTerms"]][[i]]
    model[["ancillaryEquations"]] <- list()
    if (ancillary) {
      for (slot in seq_len(slots)) {
        pfx <- paste0("modelAncillaryParameter", slot)
        eq <- .sap_prepare_equation(
          anc_models[[slot]][[i]],
          advanced   = isTRUE(options[[paste0(pfx, "AdvancedSpecification")]]),
          modifiers  = options[[paste0(pfx, "AdvancedSpecificationTerms")]],
          components = components,
          mixture    = mixture,
          factors    = options[["factors"]],
          s2d        = s2d
        )
        eq[["name"]] <- model[["name"]]
        model[["ancillaryEquations"]][[as.character(slot)]] <- eq
      }
    }
    options[["modelTerms"]][[i]] <- model
  }
  .sap_check_eyring_models(options[["modelTerms"]])
  options
}

.sap_prepare_equation <- function(model, advanced, modifiers, components, mixture, factors, s2d = list()) {
  transformations <- list()
  factor_contrasts <- list()
  restrictions <- rep(list(list()), components)

  if (isTRUE(advanced) && length(modifiers) > 0L) {
    mod_idx <- which(vapply(modifiers, function(m) identical(m[["model"]], model[["name"]]), logical(1L)))
    if (length(mod_idx) > 0L) {
      rows <- unlist(lapply(modifiers[mod_idx], function(m) m[["predictors"]]), recursive = FALSE, use.names = FALSE)
      for (row in rows) {
        v <- row[["variable"]][[1L]]
        if (is.null(v) || !nzchar(v)) next
        vals <- .sap_model_term_restrictions(row, v, model[["title"]], components, mixture, s2d)
        for (k in seq_along(vals)) {
          if (length(vals[[k]]) > 0L) restrictions[[k]][[v]] <- vals[[k]]
        }
        if (v %in% factors) {
          factor_contrasts[[v]] <- .sap_factor_contrast_spec(row)
        } else {
          spec <- .sap_transformation_spec(row)
          if (!is.null(spec)) transformations[[v]] <- spec
        }
      }
    }
  }

  model[["transformations"]]       <- transformations
  model[["factorContrasts"]]       <- factor_contrasts
  model[["factorVariables"]]       <- intersect(unique(unlist(model[["components"]], use.names = FALSE)), factors)
  model[["parameterRestrictions"]] <- restrictions
  model[["advancedSpecification"]] <- isTRUE(advanced)
  model
}

.sap_transformation_spec <- function(row) {
  tr <- row[["predictorTransformation"]] %||% "none"
  if (identical(tr, "none")) return(NULL)
  spec <- list(transformation = tr, temperatureUnit = row[["predictorTransformationFrom"]] %||% "kelvin")
  if (identical(tr, "arrhenius")) spec[["boltzmannConstant"]] <- .sap_boltzmann_ev
  if (identical(tr, "customPower")) {
    base <- .sap_numeric_expression(row[["predictorTransformationBase"]])
    if (!.sap_finite_numeric(base, expected_length = 1L)) {
      jaspNg::jasp_validation_error("The custom logarithm base must be one finite number or expression.")
    }
    if (base <= 0) jaspNg::jasp_validation_error("The custom logarithm base must be positive.")
    if (base == 1) jaspNg::jasp_validation_error("The custom logarithm base must be different from 1.")
    spec[["logBase"]] <- base
    spec[["logBaseExpression"]] <- as.character(row[["predictorTransformationBase"]])
    mult <- .sap_numeric_expression(row[["predictorTransformationMultiplier"]])
    if (!.sap_finite_numeric(mult, expected_length = 1L) || mult == 0) {
      jaspNg::jasp_validation_error("The logarithm multiplier must be one finite, nonzero number or expression.")
    }
    spec[["logMultiplier"]] <- mult
    spec[["logMultiplierExpression"]] <- as.character(row[["predictorTransformationMultiplier"]])
  }
  if (tr %in% c("customExponent", "root")) {
    fld <- if (identical(tr, "root")) "rootDegree" else "powerExponent"
    inp <- row[[if (identical(tr, "root")) "predictorTransformationRootDegree" else "predictorTransformationExponent"]]
    ex <- .sap_numeric_expression(inp)
    if (!.sap_finite_numeric(ex, expected_length = 1L)) {
      jaspNg::jasp_validation_error("The exponent or root degree must be one finite number or expression.")
    }
    if (ex == 0) jaspNg::jasp_validation_error("The exponent or root degree must be different from 0.")
    spec[[fld]] <- ex
    spec[[paste0(fld, "Expression")]] <- as.character(inp)
    spec[["powerExponent"]] <- if (identical(tr, "root")) 1 / ex else ex
    if (!is.finite(spec[["powerExponent"]])) {
      jaspNg::jasp_validation_error("The root degree is too close to zero to evaluate its reciprocal.")
    }
  }
  if (identical(tr, "polynomial")) spec[["polynomialDegree"]] <- as.integer(row[["predictorTransformationDegree"]] %||% 2L)
  if (identical(tr, "naturalSpline")) spec[["splineDf"]] <- as.integer(row[["predictorTransformationDegreesOfFreedom"]] %||% 3L)
  spec
}

.sap_odd_root <- function(spec) {
  deg <- spec[["rootDegree"]]
  is.finite(deg) && (deg == round(deg)) && (abs(deg) %% 2 == 1)
}

.sap_variable_expr <- function(variable, tr, dataset, weights) {
  if (is.null(tr)) return(variable)
  num_expr <- paste0("as.numeric(as.character(", variable, "))")
  fmt_num <- function(val, sci = FALSE) format(val, digits = 17, scientific = sci, trim = TRUE)
  expr <- switch(
    tr[["transformation"]],
    scale = paste0(
      "I((", variable, " - ", fmt_num(.sap_weighted_mean(dataset[[variable]], weights), sci = TRUE),
      ") / ", fmt_num(.sap_weighted_sd(dataset[[variable]], weights), sci = TRUE), ")"
    ),
    power = paste0("log(", num_expr, ")"),
    customPower = paste0(
      "I(", fmt_num(tr[["logMultiplier"]]), " * log(", num_expr,
      ", base = ", fmt_num(tr[["logBase"]]), "))"
    ),
    arrhenius = paste0(
      "I(1/(", fmt_num(tr[["boltzmannConstant"]], sci = TRUE), " * ",
      .sap_temperature_expr(variable, tr[["temperatureUnit"]]), "))"
    ),
    eyring     = paste0("I(1/(", .sap_temperature_expr(variable, tr[["temperatureUnit"]]), "))"),
    reciprocal = paste0("I(1/", num_expr, ")"),
    customExponent = paste0("I(", num_expr, "^", fmt_num(tr[["powerExponent"]]), ")"),
    root = {
      signed <- .sap_odd_root(tr)
      val_e <- if (signed) paste0("abs(", num_expr, ")") else num_expr
      paste0("I(", if (signed) paste0("sign(", num_expr, ") * "), val_e, "^", fmt_num(tr[["powerExponent"]]), ")")
    },
    polynomial = {
      deg <- tr[["polynomialDegree"]]
      coefs <- if (!all(weights == 1)) {
        paste0(", coefs = ", paste(deparse(
          .sap_frequency_polynomial(as.numeric(as.character(dataset[[variable]])), weights, deg),
          width.cutoff = 500L, control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")
        ), collapse = ""))
      } else ""
      paste0("stats::poly(", num_expr, ", degree = ", deg, ", raw = FALSE", coefs, ")")
    },
    naturalSpline = {
      df <- tr[["splineDf"]]
      knots <- if (df > 1L) .sap_frequency_quantile(dataset[[variable]], weights, seq_len(df - 1L) / df) else numeric(0)
      basis <- splines::ns(dataset[[variable]], knots = knots, Boundary.knots = range(dataset[[variable]]))
      vec_s <- function(vs) paste0("c(", paste(fmt_num(vs, sci = TRUE), collapse = ", "), ")")
      paste0("splines::ns(", variable, ", knots = ", vec_s(attr(basis, "knots")),
             ", Boundary.knots = ", vec_s(attr(basis, "Boundary.knots")), ", intercept = FALSE)")
    },
    variable
  )
  paste(deparse(str2lang(expr), width.cutoff = 500L), collapse = "")
}

.sap_predictor_expr <- function(variable, equation, dataset, weights, s2d = list()) {
  coding <- equation[["factorContrasts"]][[variable]]
  if (is.null(coding)) {
    return(.sap_variable_expr(variable, equation[["transformations"]][[variable]], dataset, weights))
  }
  .sap_check_factor_data(dataset, equation, s2d)
  expr <- paste0("stats::C(", variable, ", contr = ", .sap_factor_contrast_call(dataset[[variable]], coding), ")")
  paste(deparse(str2lang(expr), width.cutoff = 500L), collapse = "")
}

.sap_transformation_invalid <- function(value, spec) {
  dom <- switch(
    spec[["transformation"]],
    power = , customPower = value <= 0,
    arrhenius = , eyring = {
      kel <- .sap_kelvin(value, spec[["temperatureUnit"]])
      !is.finite(kel) | kel <= 0
    },
    reciprocal     = value == 0,
    customExponent = !is.finite(suppressWarnings(value^spec[["powerExponent"]])),
    root           = !is.finite(suppressWarnings((if (.sap_odd_root(spec)) abs(value) else value)^spec[["powerExponent"]])),
    polynomial     = !is.finite(suppressWarnings(value^spec[["polynomialDegree"]])),
    rep(FALSE, length(value))
  )
  inv <- !is.finite(value) | dom
  inv[is.na(inv)] <- TRUE
  inv
}

.sap_check_transformation_data <- function(dataset, model_terms, s2d = list()) {
  .sap_check_factor_data(dataset, model_terms, s2d)
  for (eq in model_terms[["ancillaryEquations"]]) {
    .sap_check_transformation_data(dataset, eq, s2d)
  }
  for (v in names(model_terms[["transformations"]])) {
    spec <- model_terms[["transformations"]][[v]]
    tr <- spec[["transformation"]]
    val <- suppressWarnings(as.numeric(as.character(dataset[[v]])))
    lbl <- .sap_decode_name(v, s2d)
    inv <- .sap_transformation_invalid(val, spec)
    if (any(!is.finite(val))) {
      jaspNg::jasp_validation_error(sprintf("The transformation of '%s' requires finite numeric values.", lbl))
    }
    if (identical(tr, "scale")) {
      dv <- stats::sd(dataset[[v]])
      if (!is.finite(dv) || dv == 0) {
        jaspNg::jasp_validation_error(sprintf("Scaling '%s' requires a finite, nonzero standard deviation.", lbl))
      }
    }
    if ((tr %in% c("power", "customPower")) && any(inv)) {
      jaspNg::jasp_validation_error(sprintf("The logarithmic transformation of '%s' requires strictly positive stress values.", lbl))
    }
    if ((tr %in% c("arrhenius", "eyring")) && any(inv)) {
      jaspNg::jasp_validation_error(sprintf(
        "The temperature transformation of '%s' requires finite absolute temperatures above zero. Check the selected temperature units.",
        lbl
      ))
    }
    if (identical(tr, "reciprocal") && any(inv)) {
      jaspNg::jasp_validation_error(sprintf("The reciprocal transformation of '%s' requires nonzero stress values.", lbl))
    }
    if (tr %in% c("customExponent", "root")) {
      ex <- spec[["powerExponent"]]
      if (ex < 0 && any(val == 0)) {
        jaspNg::jasp_validation_error(sprintf("A negative exponent for '%s' requires nonzero values.", lbl))
      }
      if (ex != round(ex) && any(val < 0) && !(identical(tr, "root") && .sap_odd_root(spec))) {
        jaspNg::jasp_validation_error(sprintf("A fractional exponent for '%s' requires nonnegative values.", lbl))
      }
      if (any(inv)) {
        jaspNg::jasp_validation_error(sprintf("The power-transformed values of '%s' exceed the numeric range.", lbl))
      }
    }
    if (identical(tr, "naturalSpline")) {
      if (!is.numeric(dataset[[v]])) {
        jaspNg::jasp_validation_error(sprintf("Natural cubic splines require a continuous numeric predictor: '%s'.", lbl))
      }
      if (length(unique(val)) <= spec[["splineDf"]]) {
        jaspNg::jasp_validation_error(sprintf(
          "The natural cubic spline of '%s' requires at least %d distinct values.", lbl, spec[["splineDf"]] + 1L
        ))
      }
    }
    if (identical(tr, "polynomial")) {
      deg <- spec[["polynomialDegree"]]
      if (length(unique(val)) <= deg) {
        jaspNg::jasp_validation_error(sprintf(
          "The polynomial transformation of '%s' requires at least %d distinct values.", lbl, deg + 1L
        ))
      }
      if (any(inv)) {
        jaspNg::jasp_validation_error(sprintf("The polynomial transformation of '%s' exceeds the numeric range.", lbl))
      }
    }
  }
  invisible(NULL)
}

.sap_get_predictors <- function(model_terms, dataset, weights, s2d = list()) {
  t_out <- NULL
  for (i in seq_along(model_terms[["components"]])) {
    term <- vapply(
      model_terms[["components"]][[i]],
      function(v) .sap_predictor_expr(v, model_terms, dataset, weights, s2d),
      character(1L)
    )
    t_out <- c(t_out, if (length(term) == 1L) term else paste(unlist(term), collapse = ":"))
  }
  for (v in names(model_terms[["transformations"]])) {
    tr <- model_terms[["transformations"]][[v]]
    if (identical(tr[["transformation"]], "eyring")) {
      t_out <- c(t_out, .sap_eyring_log_expr(v, tr[["temperatureUnit"]]))
    }
  }
  t_out
}

.sap_get_formula <- function(options, model_terms, dataset) {
  s2d <- options[["safeToDisplay"]] %||% list()
  preds <- .sap_get_predictors(model_terms, dataset, .sap_case_weights(dataset, options), s2d)
  surv_e <- .sap_get_surv_expr(options)
  f_str <- paste(surv_e, "~", if (length(preds) == 0L) "1" else paste(preds, collapse = " + "))
  .surv_as_formula(f_str)
}

.sap_term_display_name <- function(var_name, variables, s2d = list()) {
  if (identical(var_name, "(Intercept)")) return("Intercept")
  if (identical(var_name, "Global")) return("Global")
  .surv_decode_term_label(var_name, s2d, interaction_sep = .sap_interaction_symbol)
}

.sap_transformation_label <- function(var_label, spec) {
  tr <- spec[["transformation"]]
  lbl <- switch(
    tr,
    scale          = "Scale",
    power          = "log",
    customPower    = "log",
    customExponent = "Power",
    root           = "Root",
    naturalSpline  = "Natural cubic spline",
    arrhenius      = "Arrhenius",
    eyring         = "Eyring",
    reciprocal     = "Reciprocal",
    tr
  )
  if (identical(tr, "customPower")) {
    lg <- paste0("log(", var_label, ", base = ", .sap_equation_constant(spec[["logBase"]]), ")")
    mult <- spec[["logMultiplier"]]
    if (mult == 1) return(lg)
    num <- .sap_equation_constant(mult)
    if (mult < 0) num <- paste0("(", num, ")")
    return(paste(num, "*", lg))
  }
  if (identical(tr, "customExponent")) return(sprintf("%s(%s, %s)", lbl, var_label, spec[["powerExponentExpression"]]))
  if (identical(tr, "root")) return(sprintf("%s(%s, %s)", lbl, var_label, spec[["rootDegreeExpression"]]))
  if (identical(tr, "arrhenius")) return(sprintf("%s(%s) [eV]", lbl, var_label))
  if (identical(tr, "eyring")) return(sprintf("%s(%s, %s)", lbl, var_label, .sap_temperature_unit_label(spec[["temperatureUnit"]])))
  paste0(lbl, "(", var_label, ")")
}

.sap_transformation_names <- function(coefficients, fit, equation = attr(fit, "modelTerms"), s2d = list()) {
  trs <- equation[["transformations"]]
  vars <- unique(unlist(equation[["components"]], use.names = FALSE))
  fac_toks <- .sap_factor_coef_tokens(fit, equation, s2d)
  for (i in seq_along(coefficients)) {
    orig_c <- coefficients[i]
    ph <- if (length(fac_toks) > 0L) paste0(".factorContrast", seq_along(fac_toks), ".") else character(0)
    for (idx in order(nchar(names(fac_toks)), decreasing = TRUE)) {
      coefficients[i] <- gsub(names(fac_toks)[idx], ph[idx], coefficients[i], fixed = TRUE)
    }
    orig_terms <- strsplit(coefficients[i], "(?<!:):(?!:)", perl = TRUE)[[1L]]
    disp_terms <- orig_terms
    for (v in names(trs)) {
      spec <- trs[[v]]
      expr <- .sap_variable_expr(v, spec, attr(fit, "dataset"), fit[["data"]][["m"]][["(weights)"]])
      vlbl <- .sap_decode_name(v, s2d)
      if (spec[["transformation"]] %in% c("polynomial", "naturalSpline")) {
        cnt <- if (identical(spec[["transformation"]], "polynomial")) spec[["polynomialDegree"]] else spec[["splineDf"]]
        lbl <- if (identical(spec[["transformation"]], "polynomial")) "Polynomial" else "Natural cubic spline"
        if (cnt == 1L) {
          disp_terms <- gsub(expr, sprintf("%s(%s, 1)", lbl, vlbl), disp_terms, fixed = TRUE)
        } else {
          for (deg in rev(seq_len(cnt))) {
            disp_terms <- gsub(paste0(expr, deg), sprintf("%s(%s, %d)", lbl, vlbl, deg), disp_terms, fixed = TRUE)
          }
        }
      } else {
        lbl <- .sap_transformation_label(vlbl, spec)
        disp_terms <- gsub(expr, lbl, disp_terms, fixed = TRUE)
        if (identical(spec[["transformation"]], "eyring")) {
          disp_terms <- gsub(
            .sap_eyring_log_expr(v, spec[["temperatureUnit"]]),
            sprintf("Eyring log temperature(%s, %s)", vlbl, .sap_temperature_unit_label(spec[["temperatureUnit"]])),
            disp_terms,
            fixed = TRUE
          )
        }
      }
    }
    ord_terms <- disp_terms == orig_terms &
      !vapply(disp_terms, function(tm) any(vapply(ph, grepl, logical(1L), x = tm, fixed = TRUE)), logical(1L))
    if (!all(ord_terms)) {
      disp_terms[ord_terms] <- vapply(orig_terms[ord_terms], .sap_term_display_name, character(1L),
                                      variables = vars, s2d = s2d)
      for (idx in seq_along(ph)) {
        disp_terms <- gsub(ph[idx], fac_toks[idx], disp_terms, fixed = TRUE)
      }
      coefficients[i] <- paste(disp_terms, collapse = .sap_interaction_symbol)
    } else {
      coefficients[i] <- orig_c
    }
  }
  coefficients
}

# ---- Fixed Parameters & Regression Restrictions -----------------------------

.sap_parse_param_restriction <- function(expression, variable, model_title, s2d = list()) {
  if (is.character(expression) && length(expression) == 1L && !nzchar(trimws(expression))) {
    return(numeric(0))
  }
  val <- .sap_numeric_expression(expression, multiple = TRUE, allow_spaces = TRUE)
  if (!.sap_finite_numeric(val)) {
    jaspNg::jasp_validation_error(sprintf(
      "The parameter restriction for '%s' in '%s' must contain finite numeric values or expressions, separated by commas or semicolons.",
      .sap_decode_name(variable, s2d), model_title
    ))
  }
  unname(val)
}

.sap_model_term_restrictions <- function(row, variable, model_title, components, mixture, s2d = list()) {
  if (!isTRUE(mixture)) {
    return(list(.sap_parse_param_restriction(row[["parameterRestriction"]] %||% "", variable, model_title, s2d)))
  }
  rows <- row[["componentParameterRestrictions"]] %||% list()
  if (length(rows) == 0L) {
    # Fallback to single restriction if componentParameterRestrictions wasn't passed
    r0 <- .sap_parse_param_restriction(row[["parameterRestriction"]] %||% "", variable, model_title, s2d)
    return(rep(list(r0), components))
  }
  keys <- vapply(rows, function(comp) as.character(comp[["component"]][[1L]]), character(1L))
  lapply(seq_len(components), function(k) {
    idx <- match(as.character(k), keys)
    if (is.na(idx)) return(numeric(0))
    ttl <- sprintf("%s, component %d", model_title, k)
    .sap_parse_param_restriction(rows[[idx]][["parameterRestriction"]] %||% "", variable, ttl, s2d)
  })
}

.sap_validate_param_restrictions <- function(dataset, options) {
  models <- options[["modelTerms"]]
  s2d <- options[["safeToDisplay"]] %||% list()
  validate_one <- function(data) {
    for (m in models) {
      for (eq in c(list(m), m[["ancillaryEquations"]])) {
        for (k in seq_len(max(.sap_components(options)))) {
          .sap_regression_fixed(data, eq, .sap_get_formula(options, eq, data), k,
                                .sap_case_weights(data, options), s2d)
        }
      }
    }
  }
  if (!.sap_has_subgroups(options) || isTRUE(options[["outputFormattingIncludeFullDatasetInSubgroupAnalysis"]])) {
    validate_one(dataset)
  }
  if (.sap_has_subgroups(options)) {
    sg <- .sap_subgroup_factor(dataset, options)
    for (g in levels(sg)) {
      validate_one(droplevels(dataset[sg == g, , drop = FALSE]))
    }
  }
  invisible(NULL)
}

.sap_regression_fixed <- function(dataset, model_terms, formula, component = 1L, weights, s2d = list()) {
  if (length(model_terms[["parameterRestrictions"]]) < component) return(numeric(0))
  restr <- model_terms[["parameterRestrictions"]][[component]]
  if (length(restr) == 0L) return(numeric(0))

  .sap_check_transformation_data(dataset, model_terms, s2d)
  f_eval <- formula
  environment(f_eval) <- asNamespace("survival")
  mf <- stats::model.frame(f_eval, dataset)
  mm <- stats::model.matrix(f_eval, mf)
  labels <- attr(stats::terms(f_eval), "term.labels")
  assigned <- attr(mm, "assign")
  fixed <- numeric(0)

  mtitle <- if (length(model_terms[["parameterRestrictions"]]) > 1L) {
    sprintf("%s, component %d", model_terms[["title"]], component)
  } else {
    model_terms[["title"]]
  }
  for (v in names(restr)) {
    tr <- model_terms[["transformations"]][[v]]
    expr <- .sap_predictor_expr(v, model_terms, dataset, weights, s2d)
    term <- match(expr, labels)
    idx <- which(assigned == term)
    val <- restr[[v]]
    lbl <- .sap_decode_name(v, s2d)
    if (length(idx) == 0L) {
      jaspNg::jasp_validation_error(sprintf(
        "No main-effect regression coefficient for '%s' is present in '%s'. Add its main effect or leave its parameter restriction empty.",
        lbl, mtitle
      ))
    }
    if (length(val) != 1L && length(val) != length(idx)) {
      if (is.factor(dataset[[v]]) && is.null(tr)) {
        jaspNg::jasp_validation_error(sprintf(
          "Factor '%s' in '%s' has %d regression coefficients (%d levels). Supply one value or %d values; %d were supplied.",
          lbl, mtitle, length(idx), nlevels(dataset[[v]]), length(idx), length(val)
        ))
      } else {
        jaspNg::jasp_validation_error(sprintf(
          "Term '%s' in '%s' has %d regression coefficients. Supply one value or %d values; %d were supplied.",
          lbl, mtitle, length(idx), length(idx), length(val)
        ))
      }
    }
    fixed[colnames(mm)[idx]] <- rep(val, length.out = length(idx))
  }
  attr(fixed, "parameterNames") <- colnames(mm)[-1L]
  fixed
}

.sap_model_terms_for_components <- function(model_terms, components) {
  model_terms[["ancillaryEquations"]] <- lapply(
    model_terms[["ancillaryEquations"]],
    .sap_model_terms_for_components,
    components = components
  )
  if (length(model_terms[["parameterRestrictions"]]) > components) {
    model_terms[["parameterRestrictions"]] <- model_terms[["parameterRestrictions"]][seq_len(components)]
  }
  model_terms
}

.sap_fixed_parameters <- function(options, distribution, components = 1L) {
  fixed <- rep(list(numeric(0)), components)
  if (!isTRUE(options[["restrictParameters"]])) return(fixed)
  rows <- options[["restrictParametersValues"]] %||% list()
  if (length(rows) == 0L) return(fixed)
  family <- flexsurv::flexsurv.dists[[distribution]]
  key <- names(.sap_distributions)[match(distribution, .sap_distributions)]
  keys <- vapply(rows, function(x) as.character(x[["restriction"]][[1L]]), character(1L))
  for (k in seq_len(components)) {
    row_idx <- match(paste0(key, ":", k), keys)
    if (is.na(row_idx)) next
    vals <- rows[[row_idx]]
    for (i in seq_along(family[["pars"]])) {
      par_nm <- family[["pars"]][i]
      expr <- vals[[par_nm]]
      if (is.null(expr) || (is.character(expr) && length(expr) == 1L && !nzchar(trimws(expr)))) next
      val <- .sap_numeric_expression(expr)
      ok <- .sap_finite_numeric(val, expected_length = 1L)
      if (ok) ok <- is.finite(suppressWarnings(family[["transforms"]][[i]](val)))
      if (!ok) {
        stop(sprintf(
          "The fixed value for %s in %s, component %d, must be a single finite number within the parameter's range.",
          par_nm, .sap_dist_display_name(distribution), k
        ), call. = FALSE)
      }
      fixed[[k]][par_nm] <- as.numeric(val)
    }
  }
  fixed
}

.sap_check_fixed_constraint <- function(fixed, constraint) {
  if (is.null(constraint)) return(invisible(NULL))
  for (k in seq_along(fixed)) {
    val <- fixed[[k]][constraint[["parameter"]]]
    if (length(val) == 0L || is.na(val)) next
    ok <- if (identical(constraint[["direction"]], "lower")) {
      val >= constraint[["naturalBound"]]
    } else {
      val <= constraint[["naturalBound"]]
    }
    if (!ok) {
      stop(sprintf(
        "The fixed %s in component %d conflicts with the minimum log-time standard deviation. Change the fixed value or the minimum spread.",
        constraint[["parameter"]], k
      ), call. = FALSE)
    }
  }
  invisible(NULL)
}

.sap_fixed_distribution <- function(dlist, fixed, parameter_names) {
  init_fn <- dlist[["inits"]]
  dlist[["inits"]] <- function(t, mf, mml, aux) {
    args <- list(t = t, mf = mf, mml = mml, aux = aux)
    inits <- do.call(init_fn, args[intersect(names(args), names(formals(init_fn)))])
    if (length(inits) < length(parameter_names)) {
      inits <- c(inits, rep(0, length(parameter_names) - length(inits)))
    }
    inits[match(names(fixed), parameter_names)] <- fixed
    inits
  }
  dlist
}

.sap_fixed_fit_call <- function(fit_call, fixed, parameter_names = NULL) {
  if (length(fixed) == 0L) return(fit_call)
  dlist <- fit_call[["dist"]]
  if (is.character(dlist)) dlist <- flexsurv::flexsurv.dists[[dlist]]
  if (is.null(parameter_names)) parameter_names <- dlist[["pars"]]
  idx <- match(names(fixed), parameter_names)
  if (anyNA(idx) || anyDuplicated(idx) || anyDuplicated(names(fixed))) {
    stop("Fixed coefficient names do not match unique native coefficients.", call. = FALSE)
  }
  fit_call[["fixedpars"]] <- sort(idx)
  if (!is.null(fit_call[["inits"]])) {
    fit_call[["inits"]][idx] <- fixed
  } else {
    dlist <- .sap_fixed_distribution(dlist, fixed, parameter_names)
  }
  fit_call[["dist"]] <- dlist
  attr(fit_call, "nativeFixedValues") <- fixed
  for (nm in c("lower", "upper")) {
    if (length(fit_call[[nm]]) > 1L) fit_call[[nm]] <- fit_call[[nm]][-idx]
  }
  if (length(fit_call[["control"]][["ndeps"]]) > 1L) {
    fit_call[["control"]][["ndeps"]] <- fit_call[["control"]][["ndeps"]][-idx]
  }
  fit_call
}

.sap_complete_fixed_fit <- function(fit, fixed, level, structural = numeric(0)) {
  if (length(fixed) == 0L || inherits(fit, "try-error")) return(fit)
  fit[["fixedpars"]] <- match(names(fixed), rownames(fit[["res"]]))
  fit[["optpars"]]   <- setdiff(seq_len(nrow(fit[["res"]])), fit[["fixedpars"]])
  attr(fit, "restrictParametersValues") <- fixed[!(names(fixed) %in% names(structural))]
  attr(fit, "structuralParameters")     <- structural
  fit[["res"]][names(fixed), "est"]     <- fixed

  if (fit[["npars"]] == 0L) {
    cols <- c("est", paste0(c("L", "U"), round(100 * level), "%"), "se")
    for (nm in c("res", "res.t")) {
      res <- matrix(NA_real_, nrow(fit[[nm]]), length(cols), dimnames = list(rownames(fit[[nm]]), cols))
      res[, "est"] <- fit[[nm]][, "est"]
      fit[[nm]] <- res
    }
    fit[["cl"]]           <- level
    fit[["coefficients"]] <- fit[["res.t"]][, "est"]
    fit[["cov"]]          <- matrix(numeric(0), 0L, 0L)
    fit[["opt"]]          <- list(convergence = 0L, par = numeric(0), hessian = matrix(numeric(0), 0L, 0L))
    prov <- attr(fit, "informationProvenance", exact = TRUE)
    if (!is.null(prov)) {
      prov["nativeH"]          <- list(NULL)
      prov[["nativeAttempt"]]  <- FALSE
      prov[["sourceSyntheticH"]] <- TRUE
      attr(fit, "informationProvenance") <- prov
      attr(fit, "informationOutcome")    <- "fullyFixed"
    }
  }
  fit
}

.sap_parameter_covariance <- function(fit) {
  pars <- rownames(fit[["res.t"]])
  cov_m <- matrix(0, length(pars), length(pars), dimnames = list(pars, pars))
  free <- setdiff(seq_along(pars), fit[["fixedpars"]])
  if (length(free) > 0L) {
    nat <- fit[["cov"]]
    cov_m[free, free] <- if (is.matrix(nat) && identical(dim(nat), c(length(free), length(free)))) nat else NA_real_
  }
  cov_m
}

# ---- Equations, Native Schema & Model Nesting -------------------------------

.sap_parameter_slots <- function(distribution) {
  native <- flexsurv::flexsurv.dists[[distribution]]
  setdiff(native[["pars"]], native[["location"]])
}

.sap_model_variables <- function(model_terms) {
  unique(c(
    unlist(model_terms[["components"]], use.names = FALSE),
    unlist(lapply(model_terms[["ancillaryEquations"]], .sap_model_variables), use.names = FALSE)
  ))
}

.sap_options_variables <- function(options) {
  models <- options[["modelTerms"]]
  vars <- unlist(lapply(models, function(m) m[["components"]]), use.names = FALSE)
  for (slot in as.character(1:3)) {
    vars <- c(vars, unlist(lapply(models, function(m) m[["ancillaryEquations"]][[slot]][["components"]]), use.names = FALSE))
  }
  unique(vars[nzchar(vars)])
}

.sap_model_transformations <- function(model_terms) {
  c(
    list(model_terms[["transformations"]]),
    unlist(lapply(model_terms[["ancillaryEquations"]], .sap_model_transformations), recursive = FALSE)
  )
}

.sap_family_equations <- function(model_terms, family) {
  eqs <- stats::setNames(list(model_terms), family[["location"]])
  eqs[[1L]][["ancillaryEquations"]] <- NULL
  slots <- .sap_parameter_slots(family[["family"]])
  for (i in seq_along(slots)) {
    eq <- model_terms[["ancillaryEquations"]][[as.character(i)]]
    if (!is.null(eq)) eqs[[slots[i]]] <- eq
  }
  eqs
}

.sap_model_terms_for_family <- function(model_terms, distribution) {
  slots <- as.character(seq_along(.sap_parameter_slots(distribution)))
  model_terms[["ancillaryEquations"]] <- model_terms[["ancillaryEquations"]][intersect(slots, names(model_terms[["ancillaryEquations"]]))]
  model_terms
}

.sap_native_par_identity <- function(family, components, native) {
  pars <- family[["pars"]]
  cat_df <- data.frame(
    parameter = rep(pars, components),
    component = rep(seq_len(components), each = length(pars)),
    native    = if (components == 1L) pars else as.vector(outer(pars, seq_len(components), paste0)),
    stringsAsFactors = FALSE
  )
  row <- which(cat_df[["native"]] == native)
  if (length(row) != 1L) stop("Native component parameter name is not uniquely defined.", call. = FALSE)
  list(parameter = cat_df[["parameter"]][row], component = cat_df[["component"]][row])
}

.sap_compile_equations <- function(dataset, options, family, model_terms, components = 1L) {
  s2d <- options[["safeToDisplay"]] %||% list()
  eqs <- .sap_family_equations(model_terms, family)
  forms <- lapply(eqs, function(eq) .sap_get_formula(options, eq, dataset))
  mats <- lapply(forms, function(f) {
    environment(f) <- asNamespace("survival")
    stats::model.matrix(f, stats::model.frame(f, dataset))
  })

  nat_loc <- if (components == 1L) family[["location"]] else paste0(family[["location"]], 1L)
  nat_pars <- if (components == 1L) family[["pars"]] else .sapm_parameter_names(family, components)[["componentPars"]]
  nat_eqs <- list()
  for (nat in nat_pars) {
    ident <- .sap_native_par_identity(family, components, nat)
    k <- ident[["component"]]
    par <- ident[["parameter"]]
    if (is.null(eqs[[par]])) next
    cols <- colnames(mats[[par]])[-1L]
    nms <- if (length(cols) == 0L) character(0) else if (identical(nat, nat_loc)) cols else paste0(nat, "(", cols, ")")
    fix <- .sap_regression_fixed(dataset, eqs[[par]], forms[[par]], k, .sap_case_weights(dataset, options), s2d)
    str_fix <- .sap_eyring_fixed(dataset, eqs[[par]], forms[[par]], family, par)
    fix <- c(fix, str_fix)
    p_idx <- match(par, family[["pars"]])
    nat_eqs[[nat]] <- list(
      parameter       = par,
      component       = k,
      equation        = eqs[[par]],
      formula         = forms[[par]],
      matrix          = mats[[par]],
      slopeNames      = nms,
      link            = if (identical(family[["transforms"]][[p_idx]], log)) "log" else "identity",
      transform       = family[["transforms"]][[p_idx]],
      inverseLink     = family[["inv.transforms"]][[p_idx]],
      slopeTerms      = attr(mats[[par]], "assign")[-1L],
      structuralFixed = stats::setNames(as.numeric(str_fix), nms[match(names(str_fix), cols)]),
      fixed           = stats::setNames(as.numeric(fix), nms[match(names(fix), cols)])
    )
  }

  ord <- c(nat_loc, setdiff(nat_pars, nat_loc))
  nat_eqs <- nat_eqs[intersect(ord, names(nat_eqs))]
  anc <- lapply(nat_eqs[setdiff(names(nat_eqs), nat_loc)], function(eq) eq[["formula"]][-2L])
  anc <- anc[vapply(anc, function(f) length(attr(stats::terms(f), "term.labels")) > 0L, logical(1L))]
  base_p <- if (components == 1L) family[["pars"]] else c(nat_pars, .sapm_parameter_names(family, components)[["weightPars"]])
  all_nms <- c(base_p, unlist(lapply(nat_eqs, function(eq) eq[["slopeNames"]]), use.names = FALSE))
  all_fix <- do.call(c, unname(lapply(nat_eqs, function(eq) eq[["fixed"]])))
  all_str <- do.call(c, unname(lapply(nat_eqs, function(eq) eq[["structuralFixed"]])))
  if (anyNA(all_nms) || anyDuplicated(all_nms) || anyNA(match(names(all_fix), all_nms)) || anyDuplicated(names(all_fix))) {
    stop("Native coefficient names do not form a unique equation mapping.", call. = FALSE)
  }
  list(
    formula         = forms[[family[["location"]]]],
    anc             = anc,
    equations       = nat_eqs,
    parameterNames  = all_nms,
    fixed           = all_fix,
    structuralFixed = all_str,
    components      = components,
    family          = family[["family"]]
  )
}

.sap_verify_native_schema <- function(fit, spec) {
  expected <- spec[["parameterNames"]]
  if (!identical(rownames(fit[["res.t"]]), expected)) {
    stop("Native coefficient order differs from the prepared equation specification.", call. = FALSE)
  }
  for (par_nm in names(spec[["equations"]])) {
    eq <- spec[["equations"]][[par_nm]]
    slope <- fit[["covpars"]][fit[["mx"]][[par_nm]]]
    if (!identical(unname(expected[slope]), unname(eq[["slopeNames"]]))) {
      stop("Native coefficient indices differ from the prepared equation specification.", call. = FALSE)
    }
    mat <- stats::model.matrix(fit, par = par_nm)
    if (length(slope) > 0L && !identical(colnames(mat), colnames(eq[["matrix"]]))) {
      stop("Native design columns differ from the prepared equation specification.", call. = FALSE)
    }
    eq[["baselineIndex"]] <- match(par_nm, expected)
    eq[["slopeIndices"]]  <- slope
    eq[["terms"]]         <- mat
    spec[["equations"]][[par_nm]] <- eq
  }
  spec
}

.sap_check_model_rank <- function(spec, fixed, s2d = list()) {
  full_def <- FALSE
  for (nat in names(spec[["equations"]])) {
    eq <- spec[["equations"]][[nat]]
    des <- eq[["matrix"]]
    cols <- c(nat, eq[["slopeNames"]])
    nrm <- sqrt(colSums(des^2))
    nrm[nrm == 0] <- 1
    des <- sweep(des, 2L, nrm, "/")
    full_def <- full_def || (qr(des)[["rank"]] < ncol(des))
    free <- which(!(cols %in% names(fixed)))
    if (length(free) == 0L) next
    dec <- qr(des[, free, drop = FALSE])
    if (dec[["rank"]] < length(free)) {
      red <- free[dec[["pivot"]][seq.int(dec[["rank"]] + 1L, length(free))]]
      terms <- paste(.sap_decode_name(colnames(eq[["matrix"]])[red], s2d), collapse = ", ")
      if (all(colSums(abs(des[, red, drop = FALSE])) == 0)) {
        stop(sprintf(
          "The equation for %s in component %d cannot be estimated. The following predictor terms are zero for every observation: %s.",
          eq[["parameter"]], eq[["component"]], terms
        ), call. = FALSE)
      }
      stop(sprintf(
        "The equation for %s in component %d cannot be estimated because the following predictor terms are linear combinations of other terms: %s.",
        eq[["parameter"]], eq[["component"]], terms
      ), call. = FALSE)
    }
  }
  full_def
}

.sap_baseline_initials <- function(seed, spec) {
  seed_fit <- suppressWarnings(suppressMessages(do.call(flexsurv::flexsurvreg, seed)))
  slopes <- unlist(lapply(spec[["equations"]], function(eq) eq[["slopeNames"]]), use.names = FALSE)
  baselines <- setdiff(spec[["parameterNames"]], slopes)
  if (!identical(rownames(seed_fit[["res"]]), baselines) || anyDuplicated(baselines) ||
      any(!is.finite(seed_fit[["res"]][, "est"]))) {
    stop("The native seed does not match the prepared baseline parameters.", call. = FALSE)
  }
  inits <- stats::setNames(rep(0, length(spec[["parameterNames"]])), spec[["parameterNames"]])
  inits[baselines] <- seed_fit[["res"]][baselines, "est"]
  unname(inits)
}

.sap_native_schema <- function(fit_call, spec, fixed, s2d = list()) {
  pilot <- fit_call
  pilot[["fixedpars"]] <- NULL
  pilot[["lower"]]     <- pilot[["upper"]] <- NULL
  pilot[["method"]]    <- "BFGS"
  pilot[["control"]]   <- list(maxit = 0)
  pilot[["hessian"]]   <- FALSE
  restr_seed <- is.null(fit_call[["inits"]]) && .sap_check_model_rank(spec, fixed, s2d)
  if (is.null(fit_call[["inits"]]) && (length(spec[["structuralFixed"]]) > 0L || restr_seed)) {
    seed <- pilot
    seed[["formula"]][[3L]] <- 1L
    seed[["anc"]] <- NULL
    pilot[["inits"]] <- .sap_baseline_initials(seed, spec)
  }
  fit <- suppressWarnings(suppressMessages(do.call(flexsurv::flexsurvreg, pilot)))
  list(
    fit                = fit,
    specification      = .sap_verify_native_schema(fit, spec),
    restrictedInitials = if (restr_seed) pilot[["inits"]] else NULL
  )
}

.sap_equation_matrices <- function(fit, family, component = 1L, components = 1L) {
  stats::setNames(lapply(family[["pars"]], function(par) {
    nat <- if (components == 1L) par else paste0(par, component)
    mat <- stats::model.matrix(fit, par = nat)
    if (is.null(mat)) return(matrix(numeric(0), nrow(fit[["data"]][["m"]]), 0L))
    mat[, -1L, drop = FALSE]
  }), family[["pars"]])
}

.sap_equation_betas <- function(fit, family, component = 1L, components = 1L) {
  stats::setNames(lapply(family[["pars"]], function(par) {
    nat <- if (components == 1L) par else paste0(par, component)
    idx <- fit[["covpars"]][fit[["mx"]][[nat]]]
    fit[["res.t"]][idx, "est"]
  }), family[["pars"]])
}

.sap_equation_varies <- function(fit, equation) {
  slopes <- equation[["slopeIndices"]]
  any(!(slopes %in% fit[["fixedpars"]]) | fit[["res.t"]][slopes, "est"] != 0)
}

.sap_regression_spaces <- function(fit) {
  family <- .sapm_family(attr(fit, "family"))
  pars <- if (attr(fit, "components") > 1L) {
    .sapm_parameter_names(family, attr(fit, "components"))[["componentPars"]]
  } else {
    family[["pars"]]
  }
  stats::setNames(lapply(pars, function(loc) {
    des <- stats::model.matrix(fit, par = loc)
    if (is.null(des)) {
      des <- matrix(1, nrow(fit[["data"]][["m"]]), 1L,
                    dimnames = list(rownames(fit[["data"]][["m"]]), "(Intercept)"))
    }
    p_idx <- c(match(loc, rownames(fit[["res.t"]])), fit[["covpars"]][fit[["mx"]][[loc]]])
    fix <- which(p_idx %in% fit[["fixedpars"]])
    off <- if (length(fix) > 0L) {
      as.vector(des[, fix, drop = FALSE] %*% fit[["res.t"]][p_idx[fix], "est"])
    } else {
      rep(0, nrow(des))
    }
    free <- setdiff(seq_len(ncol(des)), fix)
    bl <- match(loc, rownames(fit[["res.t"]]))
    iv <- c(-Inf, Inf)
    con <- attr(fit, "constraints", exact = TRUE)
    bnd <- !is.null(con) && (loc %in% con[["boundedParameters"]])
    if (bnd) {
      p_nm <- con[["parameter"]]
      val <- family[["transforms"]][[match(p_nm, family[["pars"]])]](con[["naturalBound"]])
      iv[if (identical(con[["direction"]], "lower")) 1L else 2L] <- val
    }
    bl_fix <- bl %in% fit[["fixedpars"]]
    bl_val <- fit[["res.t"]][bl, "est"]
    if (bl_fix) iv[] <- bl_val
    sl_fix <- setdiff(fix, 1L)
    sl_off <- if (length(sl_fix) > 0L) {
      as.vector(des[, sl_fix, drop = FALSE] %*% fit[["res.t"]][p_idx[sl_fix], "est"])
    } else {
      rep(0, nrow(des))
    }
    list(
      design        = des[, free, drop = FALSE],
      offset        = off,
      slopeDesign   = des[, setdiff(free, 1L), drop = FALSE],
      slopeOffset   = sl_off,
      baselineFixed = bl_fix,
      baselineValue = bl_val,
      bounded       = bnd,
      interval      = iv
    )
  }), pars)
}

.sap_models_nested <- function(fit0, fit1) {
  if (fit1[["npars"]] <= fit0[["npars"]]) return(FALSE)
  sp0 <- .sap_regression_spaces(fit0)
  sp1 <- .sap_regression_spaces(fit1)
  if (length(sp0) != length(sp1)) return(FALSE)
  normalize <- function(d) {
    nrm <- sqrt(colSums(d^2))
    nrm[nrm == 0] <- 1
    sweep(d, 2L, nrm, "/")
  }
  rk <- function(d) if (ncol(d) == 0L) 0L else qr(normalize(d))[["rank"]]
  for (k in seq_along(sp0)) {
    if (!identical(rownames(sp0[[k]][["design"]]), rownames(sp1[[k]][["design"]]))) return(FALSE)
    d0 <- sp0[[k]][["design"]]
    d1 <- sp1[[k]][["design"]]
    dif <- sp0[[k]][["offset"]] - sp1[[k]][["offset"]]
    if (sp1[[k]][["bounded"]]) {
      sm <- sp0[[k]]
      lg <- sp1[[k]]
      tol <- 64 * .Machine$double.eps * max(1, abs(c(sm[["baselineValue"]], lg[["baselineValue"]])))
      if (lg[["baselineFixed"]] && (!sm[["baselineFixed"]] || abs(sm[["baselineValue"]] - lg[["baselineValue"]]) > tol)) {
        return(FALSE)
      }
      if (sm[["interval"]][1L] < lg[["interval"]][1L] || sm[["interval"]][2L] > lg[["interval"]][2L]) {
        return(FALSE)
      }
      d0 <- sm[["slopeDesign"]]
      d1 <- lg[["slopeDesign"]]
      dif <- sm[["slopeOffset"]] - lg[["slopeOffset"]]
    }
    if (rk(cbind(d1, d0, dif)) != rk(d1)) return(FALSE)
  }
  TRUE
}

# ---- Native Design Standardization & Single Fit -----------------------------

.sap_info_record <- function(fit, method, outcome, provenance) {
  attr(fit, "informationMethod")     <- method
  attr(fit, "informationOutcome")    <- outcome
  attr(fit, "informationProvenance") <- provenance
  fit
}

.sap_info_note <- function(fit) {
  msgs <- attr(fit, "informationProvenance", exact = TRUE)[["nativeWarnings"]]
  unique(c(attr(fit, "inferenceUnavailable", exact = TRUE), msgs))
}

.sap_native_bounds <- function(fit_call, free, name) {
  val <- fit_call[[name]]
  if (length(val) == 0L) return(rep(if (identical(name, "lower")) -Inf else Inf, length(free)))
  if (length(val) == 1L) return(rep(val, length(free)))
  if (length(val) != length(free)) stop("Native optimization bounds do not match the free coefficient order.", call. = FALSE)
  val
}

.sap_native_standardization <- function(fit_call, schema, carrier) {
  gompertz <- identical(carrier[["dlist"]][["name"]], "gompertz")
  if (is.null(schema) || carrier[["npars"]] == 0L || (length(carrier[["covpars"]]) == 0L && !gompertz)) {
    return(NULL)
  }
  par_nms <- rownames(carrier[["res.t"]])
  n <- length(par_nms)
  free <- setdiff(seq_len(n), fit_call[["fixedpars"]])
  lower <- .sap_native_bounds(fit_call, free, "lower")
  upper <- .sap_native_bounds(fit_call, free, "upper")
  J <- G <- diag(n)
  dimnames(J) <- dimnames(G) <- list(par_nms, par_nms)
  centers <- stats::setNames(rep(0, n), par_nms)
  scales  <- stats::setNames(rep(1, n), par_nms)
  offset  <- stats::setNames(rep(0, n), par_nms)
  orig <- schema[["fit"]]
  dataset <- fit_call[["data"]]
  weights <- orig[["data"]][["m"]][["(weights)"]]
  if (is.null(weights)) weights <- rep(1.0, nrow(dataset))
  if (nrow(orig[["data"]][["m"]]) != nrow(dataset) || length(weights) != nrow(dataset)) {
    stop("Native standardization cohort differs from the prepared equation cohort.", call. = FALSE)
  }
  if (any(!is.finite(weights) | weights < 0) || !any(weights > 0)) {
    stop("Native design standardization requires finite nonnegative fitting weights with a positive total.", call. = FALSE)
  }
  weights <- weights / max(weights)
  weights <- weights / sum(weights)
  scaled_call <- fit_call
  formulas <- list()
  columns <- character(0)

  for (nat in names(schema[["specification"]][["equations"]])) {
    eq <- schema[["specification"]][["equations"]][[nat]]
    mat <- orig[["data"]][["mml"]][[nat]]
    indices <- eq[["slopeIndices"]]
    bl <- eq[["baselineIndex"]]
    if (length(indices) == 0L) next
    if (nrow(mat) != nrow(dataset) || ncol(mat) != length(indices) + 1L || any(!is.finite(mat))) {
      stop("Native standardization design does not match the prepared coefficient positions.", call. = FALSE)
    }
    bl_free <- match(bl, free)
    do_center <- !is.na(bl_free) && !is.finite(lower[bl_free]) && !is.finite(upper[bl_free])
    synth <- character(length(indices))
    for (j in seq_along(indices)) {
      idx <- indices[j]
      col <- mat[, j + 1L]
      mx <- max(abs(col))
      mn <- if (!do_center) {
        0
      } else if (all(col[weights > 0] == col[which(weights > 0)[1L]])) {
        col[which(weights > 0)[1L]]
      } else if (mx > 0) {
        sum(weights * (col / mx)) * mx
      } else 0
      shifted <- col - mn
      if (!is.finite(mn) || any(!is.finite(shifted))) {
        stop("The standardized design exceeds the supported numerical range.", call. = FALSE)
      }
      mx_s <- max(abs(shifted))
      sc <- if (mx_s > 0) mx_s * sqrt(sum(weights * (shifted / mx_s)^2)) else 1
      if (is.finite(sc) && sc == 0) sc <- 1
      if (!is.finite(sc) || sc <= 0 || any(!is.finite(shifted / sc))) {
        stop("The standardized design exceeds the supported numerical range.", call. = FALSE)
      }
      centers[idx]   <- mn
      scales[idx]    <- sc
      J[idx, idx]    <- 1 / sc
      J[bl, idx]     <- -mn / sc
      G[idx, idx]    <- sc
      G[bl, idx]     <- mn
      nm <- paste0(".jaspNativeColumn", idx)
      while (nm %in% c(names(dataset), columns)) nm <- paste0(nm, "_")
      synth[j] <- nm
      columns <- c(columns, nm)
      dataset[[nm]] <- shifted / sc
    }
    f_nat <- eq[["formula"]]
    f_nat[[3L]] <- stats::reformulate(synth)[[2L]]
    environment(f_nat) <- asNamespace("survival")
    formulas[[nat]] <- f_nat
  }

  time_scale <- 1
  if (gompertz) {
    resp <- stats::model.response(orig[["data"]][["m"]])
    t_cols <- seq_len(ncol(resp) - 1L)
    times <- as.numeric(resp[, t_cols, drop = FALSE])
    time_scale <- max(abs(times[is.finite(times)]))
    if (!is.finite(time_scale) || time_scale == 0) time_scale <- 1
    resp[, t_cols] <- resp[, t_cols, drop = FALSE] / time_scale
    r_nm <- ".jaspNativeTimeResponse"
    while (r_nm %in% names(dataset)) r_nm <- paste0(r_nm, "_")
    dataset[[r_nm]] <- resp
    sh_idx <- c(match("shape", par_nms), schema[["specification"]][["equations"]][["shape"]][["slopeIndices"]])
    J[, sh_idx]    <- J[, sh_idx, drop = FALSE] / time_scale
    G[sh_idx, ]    <- G[sh_idx, , drop = FALSE] * time_scale
    scales[sh_idx] <- scales[sh_idx] * time_scale
    offset[match("rate", par_nms)] <- -log(time_scale)
  }

  if (all(centers == 0 & scales == 1) && time_scale == 1) return(NULL)

  loc <- carrier[["dlist"]][["location"]]
  scaled_call[["formula"]] <- formulas[[loc]] %||% fit_call[["formula"]]
  if (gompertz) scaled_call[["formula"]][[2L]] <- as.name(r_nm)
  environment(scaled_call[["formula"]]) <- asNamespace("survival")
  scaled_call[["anc"]] <- lapply(formulas[setdiff(names(formulas), loc)], function(f) {
    f2 <- f[-2L]
    environment(f2) <- asNamespace("survival")
    f2
  })
  scaled_call[["data"]] <- dataset
  beta <- carrier[["res.t"]][, "est"]
  for (nm in c("lower", "upper")) {
    if (length(fit_call[[nm]]) > 0L) {
      scaled_call[[nm]] <- (.sap_native_bounds(fit_call, free, nm) - offset[free]) * scales[free]
    }
  }
  scaled_call[["control"]][["parscale"]] <- rep(1, length(free))
  list(
    call        = scaled_call,
    J           = J,
    G           = G,
    centers     = centers,
    scales      = scales,
    offset      = offset,
    timeScale   = time_scale,
    free        = free,
    fixed       = fit_call[["fixedpars"]],
    fixedValues = beta[fit_call[["fixedpars"]]]
  )
}

.sap_native_initials <- function(link_point, metadata, G = NULL, offset = NULL) {
  if (!is.numeric(link_point) || length(link_point) != nrow(metadata[["res.t"]]) || any(!is.finite(link_point))) {
    stop("The selected native link point is unavailable or does not match the fitted coefficient layout.", call. = FALSE)
  }
  gamma <- if (is.null(offset)) link_point else link_point - offset
  gamma <- if (is.null(G)) gamma else as.vector(G %*% gamma)
  inits <- gamma
  for (i in metadata[["basepars"]]) {
    inits[i] <- metadata[["dlist"]][["inv.transforms"]][[i]](gamma[i])
  }
  if (any(!is.finite(gamma)) || any(!is.finite(inits)) ||
      any(!vapply(metadata[["basepars"]], function(i) is.finite(metadata[["dlist"]][["transforms"]][[i]](inits[i])), logical(1L)))) {
    stop("The standardized initial baseline cannot be represented on the native parameter scale.", call. = FALSE)
  }
  unname(inits)
}

.sap_native_cov_issue <- function(H, V, p) {
  if (!is.matrix(H) || !is.matrix(V) || !identical(dim(H), c(p, p)) || !identical(dim(V), c(p, p)) ||
      any(!is.finite(H)) || any(!is.finite(V))) {
    return("The native information or covariance matrix is unavailable or nonfinite.")
  }
  if (p == 0L) return(NULL)
  if (!isSymmetric(H, tol = sqrt(.Machine$double.eps), check.attributes = FALSE) ||
      !isSymmetric(V, tol = sqrt(.Machine$double.eps), check.attributes = FALSE) ||
      any(diag(H) <= 0) || any(diag(V) <= 0)) {
    return("The native information or covariance matrix is not symmetric positive definite.")
  }
  curv <- sqrt(diag(H))
  R <- H / outer(curv, curv)
  S <- V * outer(curv, curv)
  if (any(!is.finite(R)) || any(!is.finite(S))) {
    return("The normalized native information or covariance matrix is nonfinite.")
  }
  eig_r <- tryCatch(eigen(R, symmetric = TRUE, only.values = TRUE)[["values"]], error = function(e) NULL)
  eig_v <- tryCatch(eigen(V, symmetric = TRUE, only.values = TRUE)[["values"]], error = function(e) NULL)
  if (is.null(eig_r) || is.null(eig_v) || any(!is.finite(eig_r)) || any(!is.finite(eig_v)) ||
      min(eig_r) <= 0 || min(eig_v) <= 0) {
    return("The native information or covariance matrix is not positive definite.")
  }
  resid <- norm(R %*% S - diag(p), "I")
  allow <- max(p * sqrt(.Machine$double.eps), 10 * p * .Machine$double.eps * norm(abs(R) %*% abs(S), "I"))
  if (!is.finite(resid) || !is.finite(allow) || resid > allow) {
    return("The native covariance matrix is inconsistent with the observed information. Standard errors and confidence intervals are unavailable.")
  }
  NULL
}

.sap_native_unavailable_inference <- function(fit, reason) {
  nms <- rownames(fit[["res.t"]])
  free <- setdiff(seq_along(nms), fit[["fixedpars"]])
  fit[["cov"]] <- matrix(NA_real_, length(free), length(free), dimnames = list(nms[free], nms[free]))
  for (fld in c("res", "res.t")) {
    fit[[fld]][, colnames(fit[[fld]]) != "est"] <- NA_real_
  }
  attr(fit, "inferenceUnavailable") <- reason
  fit
}

.sap_native_diagnostic_hessian <- function(fit) {
  prov <- attr(fit, "informationProvenance", exact = TRUE)
  if (identical(prov[["coordinates"]], "standardizedDesign")) return(prov[["nativeH"]])
  fit[["opt"]][["hessian"]]
}

.sap_native_run <- function(fit_call) {
  req_hess <- isTRUE(fit_call[["hessian"]])
  search_call <- fit_call
  search_call[["hessian"]] <- FALSE
  point <- do.call(flexsurv::flexsurvreg, search_call)
  fit <- point
  prov <- list(nativeH = NULL, nativeAttempt = FALSE, nativeCondition = NULL, nativeWarnings = character(0))
  final_ctrl <- NULL

  if (req_hess && point[["npars"]] > 0L) {
    prov[["nativeAttempt"]] <- TRUE
    final_call <- fit_call
    final_call[["inits"]]   <- unname(point[["res"]][, "est"])
    final_call[["method"]]  <- "BFGS"
    final_call[["lower"]]   <- final_call[["upper"]] <- NULL
    final_call[["control"]] <- list(maxit = 0)
    if (!is.null(fit_call[["control"]][["parscale"]])) {
      final_call[["control"]][["parscale"]] <- fit_call[["control"]][["parscale"]]
    }
    final_ctrl <- final_call[["control"]]
    cov_fn <- tryCatch(get(".hess_to_cov", envir = asNamespace("flexsurv"), inherits = FALSE), error = function(e) NULL)
    fit <- tryCatch(
      withCallingHandlers(
        do.call(flexsurv::flexsurvreg, final_call),
        warning = function(w) {
          prov[["nativeWarnings"]] <<- unique(c(prov[["nativeWarnings"]], conditionMessage(w)))
          invokeRestart("muffleWarning")
        },
        error = function(e) {
          if (!is.null(cov_fn)) {
            frames <- which(vapply(seq_len(sys.nframe()), function(fr) identical(sys.function(fr), cov_fn), logical(1L)))
            if (length(frames) > 0L) {
              prov[["nativeH"]] <<- get("hessian", envir = sys.frame(frames[length(frames)]), inherits = FALSE)
            }
          }
        }
      ),
      error = function(e) {
        prov[["nativeCondition"]] <<- conditionMessage(e)
        failed <- .sap_native_unavailable_inference(
          point,
          sprintf("Native covariance calculation failed: %s. Standard errors and confidence intervals are unavailable.", conditionMessage(e))
        )
        failed[["opt"]]["hessian"] <- list(prov[["nativeH"]])
        failed
      }
    )
    .sapm_check_final_point(fit, unname(point[["res"]][, "est"]), point[["loglik"]])
    if (fit[["npars"]] == 1L && is.numeric(fit[["opt"]][["hessian"]]) && length(fit[["opt"]][["hessian"]]) == 1L) {
      fit[["opt"]][["hessian"]] <- matrix(fit[["opt"]][["hessian"]], 1L, 1L)
    }
    if (is.null(prov[["nativeCondition"]])) {
      prov["nativeH"] <- list(fit[["opt"]][["hessian"]])
    }
    if (is.null(attr(fit, "inferenceUnavailable", exact = TRUE))) {
      issue <- .sap_native_cov_issue(prov[["nativeH"]], fit[["cov"]], as.integer(fit[["npars"]]))
      if (!is.null(issue)) fit <- .sap_native_unavailable_inference(fit, issue)
    }
  }
  for (fld in c("convergence", "counts", "message", "value")) {
    fit[["opt"]][[fld]] <- point[["opt"]][[fld]]
  }
  for (fld in c("loglik", "AIC", "BIC")) {
    fit[[fld]] <- point[[fld]]
  }
  list(fit = fit, provenance = prov, finalControl = final_ctrl)
}

.sap_native_original_fit <- function(carrier, selected, std) {
  free <- std[["free"]]
  J <- std[["J"]][free, free, drop = FALSE]
  G <- std[["G"]][free, free, drop = FALSE]
  nms <- rownames(carrier[["res.t"]])
  beta <- as.vector(std[["J"]] %*% selected[["res.t"]][, "est"]) + std[["offset"]]
  beta[std[["fixed"]]] <- std[["fixedValues"]]
  carrier[["res.t"]][, ] <- NA_real_
  carrier[["res.t"]][, "est"] <- beta
  H <- selected[["opt"]][["hessian"]]
  carrier[["opt"]] <- selected[["opt"]]
  carrier[["opt"]][["par"]] <- stats::setNames(beta[free], nms[free])
  carrier[["opt"]]["hessian"] <- list(
    if (is.matrix(H) && identical(dim(H), c(length(free), length(free)))) t(G) %*% H %*% G else NULL
  )
  carrier[["cov"]] <- matrix(NA_real_, length(free), length(free), dimnames = list(nms[free], nms[free]))
  unavail <- attr(selected, "inferenceUnavailable", exact = TRUE)

  if (is.null(unavail) && is.matrix(selected[["cov"]]) && all(is.finite(selected[["cov"]]))) {
    V <- J %*% selected[["cov"]] %*% t(J)
    if (all(is.finite(V)) && isSymmetric(V, tol = sqrt(.Machine$double.eps), check.attributes = FALSE)) {
      V <- (V + t(V)) / 2
      eigs <- tryCatch(eigen(V, symmetric = TRUE, only.values = TRUE)[["values"]], error = function(e) NULL)
      if (all(diag(V) > 0) && !is.null(eigs) && all(is.finite(eigs)) && min(eigs) > 0) {
        dimnames(V) <- list(nms[free], nms[free])
        carrier[["cov"]] <- V
        se <- sqrt(diag(V))
        z <- stats::qnorm(1 - (1 - selected[["cl"]]) / 2)
        carrier[["res.t"]][free, "se"] <- se
        carrier[["res.t"]][free, 2L]   <- beta[free] - z * se
        carrier[["res.t"]][free, 3L]   <- beta[free] + z * se
      } else {
        unavail <- "The covariance matrix cannot be represented as positive definite in the original coefficient units. Standard errors and confidence intervals are unavailable."
      }
    } else {
      unavail <- "The covariance matrix cannot be represented in the original coefficient units. Standard errors and confidence intervals are unavailable."
    }
  }
  carrier[["res"]] <- carrier[["res.t"]]
  for (i in carrier[["basepars"]]) {
    carrier[["res"]][i, 1:3] <- carrier[["dlist"]][["inv.transforms"]][[i]](carrier[["res.t"]][i, 1:3])
    if (identical(body(carrier[["dlist"]][["transforms"]][[i]]), body(log))) {
      carrier[["res"]][i, "se"] <- exp(beta[i]) * carrier[["res.t"]][i, "se"]
    } else if (!identical(carrier[["dlist"]][["transforms"]][[i]], identity)) {
      carrier[["res"]][i, "se"] <- NA_real_
    }
  }
  carrier[["res"]][std[["fixed"]], "est"] <- attr(std, "originalFixedNatural")
  carrier[["coefficients"]] <- stats::setNames(beta, nms)

  if (std[["timeScale"]] != 1) {
    events <- carrier[["data"]][["Y"]][, "status"] == 1
    weights <- carrier[["data"]][["m"]][["(weights)"]]
    if (is.null(weights)) weights <- rep(1.0, length(events))
    corr <- sum(weights * events) * log(std[["timeScale"]])
    selected[["loglik"]]        <- selected[["loglik"]] - corr
    selected[["logliki"]]       <- selected[["logliki"]] - events * log(std[["timeScale"]])
    selected[["AIC"]]           <- selected[["AIC"]] + 2 * corr
    selected[["BIC"]]           <- selected[["BIC"]] + 2 * corr
    carrier[["opt"]][["value"]] <- selected[["opt"]][["value"]] + corr
  }
  for (fld in c("loglik", "logliki", "AIC", "BIC", "cl")) {
    carrier[[fld]] <- selected[[fld]]
  }
  if (!is.null(unavail)) carrier <- .sap_native_unavailable_inference(carrier, unavail)
  carrier
}

.sap_native_fit <- function(fit_call, schema, censoring_type, search_prov = NULL, selected_point = NULL) {
  req_hess <- isTRUE(fit_call[["hessian"]])
  std <- NULL
  carrier <- NULL
  has_design <- !is.null(schema) && length(schema[["fit"]][["covpars"]]) > 0L &&
    length(fit_call[["fixedpars"]]) < nrow(schema[["fit"]][["res.t"]])
  has_tscale <- !is.null(schema) && identical(schema[["fit"]][["dlist"]][["name"]], "gompertz")
  if (has_design || has_tscale || (!is.null(selected_point) && is.null(schema))) {
    c_call <- fit_call
    c_call[["method"]]  <- "BFGS"
    c_call[["lower"]]   <- c_call[["upper"]] <- NULL
    c_call[["control"]] <- list(maxit = 0)
    c_call[["hessian"]] <- FALSE
    carrier <- do.call(flexsurv::flexsurvreg, c_call)
    if (!is.null(schema)) .sap_verify_native_schema(carrier, schema[["specification"]])
    std <- .sap_native_standardization(fit_call, schema, carrier)
  }
  nat_call <- if (is.null(std)) fit_call else std[["call"]]
  if (!is.null(std) || !is.null(selected_point)) {
    meta <- if (!is.null(carrier)) carrier else schema[["fit"]]
    lp <- if (is.null(selected_point)) meta[["res.t"]][, "est"] else selected_point
    nat_call[["inits"]] <- .sap_native_initials(
      link_point = lp,
      metadata   = meta,
      G          = if (is.null(std)) NULL else std[["G"]],
      offset     = if (is.null(std)) NULL else std[["offset"]]
    )
  }
  if (is.null(nat_call[["method"]])) nat_call[["method"]] <- "BFGS"
  native <- .sap_native_run(nat_call)
  fit <- native[["fit"]]
  prov <- native[["provenance"]]
  prov[["searchMethod"]] <- nat_call[["method"]]
  prov[["finalMethod"]]  <- if (!is.null(native[["finalControl"]])) "BFGS" else NULL

  if (!is.null(std)) {
    if (nrow(fit[["res.t"]]) != nrow(carrier[["res.t"]]) ||
        !identical(fit[["mx"]], carrier[["mx"]]) || !identical(fit[["covpars"]], carrier[["covpars"]])) {
      stop("Standardized native coefficient positions differ from the original equations.", call. = FALSE)
    }
    fix <- std[["fixed"]]
    orig_fix <- carrier[["res"]][fix, "est"]
    sup_fix <- attr(fit_call, "nativeFixedValues", exact = TRUE)
    if (length(sup_fix) > 0L) {
      orig_fix[match(names(sup_fix), rownames(carrier[["res"]])[fix])] <- sup_fix
    }
    attr(std, "originalFixedNatural") <- orig_fix
    prov[["standardizedPoint"]]   <- fit[["res.t"]][, "est"]
    prov[["J"]]                   <- std[["J"]]
    prov[["G"]]                   <- std[["G"]]
    prov[["centers"]]             <- std[["centers"]]
    prov[["scales"]]              <- std[["scales"]]
    prov[["offset"]]              <- std[["offset"]]
    prov[["timeScale"]]           <- std[["timeScale"]]
    prov[["fixed"]]               <- std[["fixed"]]
    prov[["originalFixedValues"]] <- std[["fixedValues"]]
    prov[["coordinates"]]         <- "standardizedDesign"
    fit <- .sap_native_original_fit(carrier, fit, std)
  } else {
    prov[["coordinates"]] <- "originalDesign"
  }
  if (!is.null(schema)) .sap_verify_native_schema(fit, schema[["specification"]])
  if (is.null(search_prov)) {
    search_prov <- list(opt = fit[["opt"]], method = nat_call[["method"]], control = nat_call[["control"]],
                        loglik = fit[["loglik"]], AIC = fit[["AIC"]], BIC = fit[["BIC"]])
  } else {
    .sapm_check_final_point(fit, if (is.null(selected_point)) fit_call[["inits"]] else selected_point,
                            search_prov[["loglik"]], link = !is.null(selected_point))
    for (fld in c("convergence", "counts", "message", "value")) fit[["opt"]][[fld]] <- search_prov[["opt"]][[fld]]
    for (fld in c("loglik", "AIC", "BIC")) fit[[fld]] <- search_prov[[fld]]
  }
  attr(fit, "nativeHessianWarning") <- length(prov[["nativeWarnings"]]) > 0L ||
    !is.null(attr(fit, "inferenceUnavailable", exact = TRUE))
  outcome <- if (fit[["npars"]] == 0L) {
    "fullyFixed"
  } else if (!req_hess) {
    "nativeNoH"
  } else if (!is.null(attr(fit, "inferenceUnavailable", exact = TRUE))) {
    "nativeUnavailable"
  } else {
    "nativeAvailable"
  }
  fit <- .sap_info_record(fit, "native", outcome, prov)
  attr(fit, "searchProvenance") <- search_prov
  attr(fit, "searchControl")    <- search_prov[["control"]]
  attr(fit, "nativeControl")    <- nat_call[["control"]]
  attr(fit, "finalControl")     <- native[["finalControl"]]
  attr(fit, "requestedHessian") <- req_hess
  fit
}

.sap_fit_single <- function(dataset, options, distribution, model_terms, hessian = TRUE) {
  s2d <- options[["safeToDisplay"]] %||% list()
  family <- .sapm_family(distribution)
  spec <- .sap_compile_equations(dataset, options, family, model_terms)
  fixed <- c(.sap_fixed_parameters(options, distribution)[[1L]], spec[["fixed"]])
  fit_call <- list(
    formula = spec[["formula"]],
    anc     = spec[["anc"]],
    data    = dataset,
    dist    = distribution,
    hessian = hessian,
    cl      = options[["coefficientsConfidenceIntervalsLevel"]]
  )
  if (nzchar(options[["weights"]])) {
    fit_call[["weights"]] <- .sap_case_weights(dataset, options)
  }
  fit_call[["inits"]] <- .sap_frequency_initials(fit_call, distribution)

  schema <- .sap_native_schema(fit_call, spec, fixed, s2d)
  if (!is.null(schema[["restrictedInitials"]])) fit_call[["inits"]] <- schema[["restrictedInitials"]]
  fit_call <- .sap_eyring_initials(fit_call, schema, fixed)
  fit_call <- .sap_fixed_fit_call(fit_call, fixed, spec[["parameterNames"]])
  fit_call <- .sap_eyring_controls(fit_call, schema)
  fit <- .sap_native_fit(fit_call, schema, options[["censoringType"]])
  attr(fit, "structuralInitialAdjustment") <- attr(fit_call, "structuralInitialAdjustment")
  attr(fit, "equations") <- .sap_verify_native_schema(fit, schema[["specification"]])
  .sap_complete_fixed_fit(fit, fixed, options[["coefficientsConfidenceIntervalsLevel"]], spec[["structuralFixed"]])
}

#' Fit one `(dataset, distribution, model_terms, components)` cell cleanly inside `.surv_with_null_pdf`.
.sap_fit_model_cell <- function(dataset, options, distribution, model_terms, components,
                                previous_solution = NULL, silent = TRUE) {
  .surv_with_null_pdf({
    s2d <- options[["safeToDisplay"]] %||% list()
    mt <- .sap_model_terms_for_components(model_terms, components)
    mt <- .sap_model_terms_for_family(mt, distribution)
    val <- try({
      .sap_check_transformation_data(dataset, mt, s2d)
      spec <- .sap_compile_equations(dataset, options, .sapm_family(distribution), mt, components)
      fix <- .sap_fixed_parameters(options, distribution, components)
      fix <- if (components > 1L) .sapm_fixed_native_parameters(fix) else fix[[1L]]
      .sap_check_model_rank(spec, c(fix, spec[["fixed"]]), s2d)
    }, silent = silent)

    if (.sap_is_try_error(val)) {
      fit <- val
    } else if (components > 1L) {
      fit <- try(.sapm_fit_mixture(dataset, options, distribution, mt, components, previous_solution), silent = silent)
    } else if (identical(options[["analysisType"]], "mixture") && isTRUE(options[["mixtureConstrainMinimumSpread"]])) {
      fit <- try(.sapm_fit_single(dataset, options, distribution, mt), silent = silent)
    } else {
      fit <- try(.sap_fit_single(dataset, options, distribution, mt), silent = silent)
    }

    fit <- .sap_frequency_fit_summary(fit)
    if (!.sap_is_try_error(fit) && !is.matrix(fit[["cov"]])) {
      pars <- rownames(fit[["res.t"]])[setdiff(seq_len(nrow(fit[["res.t"]])), fit[["fixedpars"]])]
      fit[["cov"]] <- matrix(NA_real_, length(pars), length(pars), dimnames = list(pars, pars))
    }

    if (!.sap_is_try_error(fit)) {
      fit[["call"]] <- NULL
    }
    attr(fit, "subgroup")      <- attr(dataset, "subgroup") %||% "Full dataset"
    attr(fit, "subgroupLabel") <- attr(dataset, "subgroupLabel") %||% "Full dataset"
    attr(fit, "modelTitle")    <- mt[["title"]]
    attr(fit, "modelId")       <- mt[["name"]]
    attr(fit, "modelTerms")    <- mt
    attr(fit, "distribution")  <- .sap_dist_display_name(distribution)
    attr(fit, "family")        <- distribution
    attr(fit, "components")    <- as.integer(components)
    attr(fit, "dataset")       <- dataset
    fit
  })
}

#' Strip formula/model environments cleanly for CAS storage while keeping
#' `flexsurvreg` methods (`summary`, `predict`, `normboot.flexsurvreg`, `model.matrix`) functional.
.sap_strip_fit <- function(fit) {
  if (is.null(fit)) return(NULL)
  if (.sap_is_try_error(fit)) {
    # Convert try-error condition into a clean lightweight serializable error record
    msg <- .sap_error_message(fit)
    mix_info <- attr(fit, "condition", exact = TRUE)[["mixture"]]
    err <- structure(msg, class = "try-error", condition = structure(
      list(message = msg, mixture = mix_info),
      class = c("simpleError", "error", "condition")
    ))
    for (anm in c("subgroup", "subgroupLabel", "modelTitle", "modelId", "modelTerms",
                  "distribution", "family", "components", "dataset")) {
      attr(err, anm) <- attr(fit, anm, exact = TRUE)
    }
    return(err)
  }
  fit[["call"]] <- NULL
  .surv_strip_model(fit)
}

# ---- Bounds, Simulation Draws & Model Equations Formatting ------------------

.sap_bound_critical <- function(level, direction) {
  stats::qnorm(if (identical(direction, "twoSided")) (1 + level) / 2 else level)
}

.sap_bound_fields <- function(direction, lower = "lcl", upper = "ucl") {
  if (identical(direction, "twoSided")) c(lower, upper) else if (identical(direction, "lower")) lower else upper
}

.sap_constraint_active <- function(fit) {
  con <- attr(fit, "constraints", exact = TRUE)
  !is.null(con) && isTRUE(con[["active"]])
}

.sap_usable_covariance <- function(fit) {
  !.sap_constraint_active(fit) &&
    !is.null(fit[["npars"]]) && fit[["npars"]] > 0L &&
    !is.null(dim(fit[["cov"]])) &&
    identical(dim(fit[["cov"]]), c(as.integer(fit[["npars"]]), as.integer(fit[["npars"]]))) &&
    all(is.finite(fit[["cov"]]))
}

.sap_fit_sim_signature <- function(fit) {
  list(
    names            = rownames(fit[["res.t"]]),
    coefficients     = fit[["res.t"]][, "est"],
    free             = fit[["optpars"]],
    freeCoefficients = fit[["opt"]][["par"]],
    fixed            = fit[["fixedpars"]],
    covariance       = fit[["cov"]]
  )
}

.sap_fit_sim_key <- function(fit) {
  paste(attr(fit, "subgroup"), attr(fit, "family"), attr(fit, "components"), attr(fit, "modelId"), sep = "\r")
}

.sap_coefficient_bounds <- function(fit, level, direction) {
  bounds <- matrix(NA_real_, nrow(fit[["res.t"]]), 2L,
                   dimnames = list(rownames(fit[["res.t"]]), c("lower", "upper")))
  if (!.sap_usable_covariance(fit)) return(bounds)
  crit <- .sap_bound_critical(level, direction)
  est <- fit[["res.t"]][, "est"]
  se <- fit[["res.t"]][, "se"]
  for (side in .sap_bound_fields(direction, "lower", "upper")) {
    val <- est + if (identical(side, "lower")) -crit * se else crit * se
    for (par in fit[["dlist"]][["pars"]]) {
      i <- match(par, rownames(fit[["res.t"]]))
      val[i] <- fit[["dlist"]][["inv.transforms"]][[match(par, fit[["dlist"]][["pars"]])]](val[i])
    }
    val[fit[["fixedpars"]]] <- NA_real_
    bounds[, side] <- val
  }
  bounds
}

.sap_equation_constant <- function(value) {
  vapply(value, function(num) {
    for (d in seq_len(17L)) {
      txt <- format(num, digits = d, trim = TRUE)
      if (identical(as.numeric(txt), as.numeric(num))) return(txt)
    }
    format(num, digits = 17L, trim = TRUE)
  }, character(1L))
}

.sap_equation_expression <- function(expression, s2d = list()) {
  if (is.numeric(expression)) {
    if (!is.null(attr(expression, "boltzmannConstant"))) return("k_B")
    return(.sap_equation_constant(expression))
  }
  if (is.logical(expression)) return(as.character(expression))
  if (is.name(expression)) {
    lbl <- .sap_decode_name(as.character(expression), s2d)
    if (make.names(lbl) != lbl) {
      lbl <- paste0("`", gsub("`", "\\`", gsub("\\", "\\\\", lbl, fixed = TRUE), fixed = TRUE), "`")
    }
    return(lbl)
  }
  op <- as.character(expression[[1L]])
  args <- as.list(expression)[-1L]
  if (length(op) == 1L && (op %in% c("I", "as.numeric", "as.character", "("))) {
    return(.sap_equation_expression(args[[1L]], s2d))
  }
  if (length(op) == 1L && identical(op, "log") && length(args) == 2L) {
    return(paste0("log(", .sap_equation_expression(args[[1L]], s2d), ", base = ",
                  .sap_equation_expression(args[[2L]], s2d), ")"))
  }
  vals <- vapply(args, .sap_equation_expression, character(1L), s2d = s2d)
  if (length(op) == 1L && (op %in% c("+", "-", "*", "/", "^"))) {
    inner <- if (length(vals) == 1L) paste0(op, vals) else paste(vals, collapse = paste0(" ", op, " "))
    return(paste0("(", inner, ")"))
  }
  lbl <- paste(deparse(expression[[1L]]), collapse = "")
  paste0(lbl, "(", paste(vals, collapse = ", "), ")")
}

.sap_equation_arrhenius_expr <- function(expression, variable, spec, fit) {
  quoted <- paste(deparse(as.name(variable), backtick = TRUE), collapse = "")
  expected <- str2lang(.sap_variable_expr(quoted, spec, attr(fit, "dataset"), fit[["data"]][["m"]][["(weights)"]]))
  if (identical(expression, expected)) {
    attr(expression[[2L]][[3L]][[2L]][[2L]], "boltzmannConstant") <- TRUE
  }
  expression
}

.sap_equation_root_expr <- function(expression, degree) {
  if (!is.call(expression)) return(expression)
  if (identical(expression[[1L]], as.name("^"))) {
    expression[[3L]] <- call("/", 1, degree)
  } else {
    for (idx in seq.int(2L, length(expression))) {
      expression[[idx]] <- .sap_equation_root_expr(expression[[idx]], degree)
    }
  }
  expression
}

.sap_equation_atoms <- function(fit, native, expression, coding, equation, index, s2d = list()) {
  val <- fit[["data"]][["m"]][[expression]]
  parsed <- str2lang(expression)
  v <- all.vars(parsed)[1L]
  spec <- equation[["transformations"]][[v]]
  if (!is.null(spec) && identical(spec[["transformation"]], "arrhenius")) {
    parsed <- .sap_equation_arrhenius_expr(parsed, v, spec, fit)
  }
  lbl <- .sap_equation_expression(parsed, s2d)
  if (is.factor(val)) {
    if (coding == 2L) {
      cols <- levels(val)
    } else {
      con <- fit[["all.contrasts"]][[native]][[expression]]
      if (!is.null(con)) stats::contrasts(val) <- con
      con <- stats::contrasts(val)
      cols <- colnames(con)
      if (is.null(cols)) cols <- as.character(seq_len(ncol(con)))
    }
    toks <- if (coding == 2L) character(0) else .sap_factor_coef_tokens(fit, equation, s2d)
    nms <- paste0(expression, cols)
    labels <- unname(toks[match(nms, names(toks))])
    miss <- is.na(labels)
    labels[miss] <- paste0(.sap_decode_name(v, s2d), " (", cols[miss], ")")
    return(list(names = nms, labels = paste0("(", labels, ")")))
  }
  if (is.matrix(val)) {
    cnt <- ncol(val)
    cols <- colnames(val)
    if (is.null(cols)) cols <- as.character(seq_len(cnt))
    sym <- paste0(if (identical(spec[["transformation"]], "polynomial")) "P" else "B", "[", native, ", ", index, ", ")
    arg <- .sap_equation_expression(as.name(v), s2d)
    labels <- paste0(sym, seq_len(cnt), "](", arg, ")")
    return(list(names = paste0(expression, if (cnt == 1L) "" else cols), labels = labels))
  }
  if (!is.null(spec) && identical(spec[["transformation"]], "root")) {
    lbl <- .sap_equation_expression(.sap_equation_root_expr(parsed, spec[["rootDegree"]]), s2d)
  }
  list(names = expression, labels = lbl)
}

.sap_equation_terms <- function(fit, native, detail, s2d = list()) {
  eq <- detail[["equation"]]
  if (length(detail[["designColumns"]]) == 0L) return(character(0))
  facs <- attr(stats::terms(eq[["formula"]]), "factors")
  labels <- character(length(detail[["designColumns"]]))
  for (term in unique(eq[["slopeTerms"]])) {
    sel <- which(facs[, term] > 0L)
    atoms <- lapply(sel, function(idx) {
      .sap_equation_atoms(fit, native, rownames(facs)[idx], facs[idx, term], eq[["equation"]], idx, s2d)
    })
    grid <- expand.grid(lapply(atoms, function(a) seq_along(a[["names"]])))
    nms <- apply(grid, 1L, function(row) {
      paste(vapply(seq_along(atoms), function(idx) atoms[[idx]][["names"]][row[idx]], character(1L)), collapse = ":")
    })
    disp <- apply(grid, 1L, function(row) {
      paste(vapply(seq_along(atoms), function(idx) atoms[[idx]][["labels"]][row[idx]], character(1L)), collapse = " * ")
    })
    cols <- which(eq[["slopeTerms"]] == term)
    mp <- match(detail[["designColumns"]][cols], nms)
    if (anyNA(mp)) stop("The fitted equation terms do not match the native design columns.", call. = FALSE)
    labels[cols] <- disp[mp]
  }
  labels
}

.sap_equation_details <- function(fit) {
  family <- .sapm_family(attr(fit, "family"))
  comps <- attr(fit, "components")
  nat_pars <- if (comps == 1L) family[["pars"]] else .sapm_parameter_names(family, comps)[["componentPars"]]
  spec <- attr(fit, "equations")[["equations"]]
  stats::setNames(lapply(nat_pars, function(par_nm) {
    eq <- spec[[par_nm]]
    idx <- match(par_nm, rownames(fit[["res.t"]]))
    ident <- .sap_native_par_identity(family, comps, par_nm)
    par <- ident[["parameter"]]
    slopes <- if (is.null(eq)) integer(0) else eq[["slopeIndices"]]
    p_i <- match(par, family[["pars"]])
    list(
      parameter     = par,
      component     = ident[["component"]],
      link          = if (identical(family[["transforms"]][[p_i]], log)) "log" else "identity",
      baselineIndex = idx,
      slopeIndices  = slopes,
      coefficients  = fit[["res.t"]][c(idx, slopes), "est"],
      designColumns = if (is.null(eq)) character(0) else colnames(eq[["matrix"]])[-1L],
      equation      = eq,
      structural    = c(idx, slopes) %in% match(names(attr(fit, "structuralParameters")), rownames(fit[["res.t"]])),
      fixed         = c(idx, slopes) %in% fit[["fixedpars"]]
    )
  }), nat_pars)
}

.sap_fitted_param_equation <- function(fit, native, detail, decimals, s2d = list()) {
  par <- detail[["parameter"]]
  if (length(detail[["slopeIndices"]]) == 0L) {
    return(paste(par, "=", .surv_equation_number(fit[["res"]][native, "est"], decimals)))
  }
  labels <- .sap_equation_terms(fit, native, detail, s2d)
  coefs <- detail[["coefficients"]]
  rhs <- .surv_equation_number(coefs[1L], decimals)
  for (i in seq_along(labels)) {
    val <- coefs[i + 1L]
    if (!is.finite(val) || val == 0) next
    rhs <- paste(rhs, if (val < 0) "\u2212" else "+", .surv_equation_number(abs(val), decimals), "*", labels[i])
  }
  lhs <- if (identical(detail[["link"]], "log")) paste0("log(", par, ")") else par
  paste(lhs, "=", rhs)
}

.sap_coefficient_labels <- function(fit, covariance = FALSE, s2d = list()) {
  labels <- rownames(fit[["res"]])
  transformed <- rep(FALSE, length(labels))
  for (nat in names(attr(fit, "equations")[["equations"]])) {
    eq <- attr(fit, "equations")[["equations"]][[nat]]
    idx <- eq[["slopeIndices"]]
    terms <- colnames(eq[["matrix"]])[-1L]
    if (length(idx) == 0L) next
    labels[idx] <- .sap_transformation_names(terms, fit, eq[["equation"]], s2d)
    transformed[idx] <- labels[idx] != terms
    if (!transformed[idx][1L]) {
      # Ensure ordinary factor/covariate terms are decoded cleanly for covariance headers
      ord_mask <- !transformed[idx]
      if (any(ord_mask)) {
        labels[idx[ord_mask]] <- vapply(
          terms[ord_mask],
          .sap_term_display_name,
          character(1L),
          variables = unlist(eq[["equation"]][["components"]], use.names = FALSE),
          s2d = s2d
        )
      }
    }
    if (isTRUE(covariance) || !identical(eq[["parameter"]], .sapm_family(attr(fit, "family"))[["location"]])) {
      labels[idx] <- paste0(if (isTRUE(covariance)) nat else eq[["parameter"]], "(", labels[idx], ")")
    }
  }
  attr(labels, "transformed") <- transformed
  labels
}

.sap_ic_weights <- function(ic) {
  ok <- is.finite(ic)
  if (!any(ok)) return(rep(NA_real_, length(ic)))
  v <- ic[ok]
  d <- v - min(v)
  rel <- exp(-0.5 * d)
  out <- rep(0, length(ic))
  out[ok] <- rel / sum(rel)
  out[!ok] <- NA_real_
  out
}

# ---- Conditioning & Population Standardization ------------------------------

.sap_native_pred_fn <- function(fit, type) {
  switch(
    type,
    survival = function(t, start, ...) {
      val <- exp(fit[["dfns"]][["p"]](t, ..., lower.tail = FALSE, log.p = TRUE) -
                   fit[["dfns"]][["p"]](start, ..., lower.tail = FALSE, log.p = TRUE))
      val[t < start] <- 1
      val
    },
    failure = function(t, start, ...) {
      val <- if (all(start == 0)) {
        fit[["dfns"]][["p"]](t, ...)
      } else {
        -expm1(fit[["dfns"]][["p"]](t, ..., lower.tail = FALSE, log.p = TRUE) -
                 fit[["dfns"]][["p"]](start, ..., lower.tail = FALSE, log.p = TRUE))
      }
      val[t < start] <- 0
      val
    },
    quantile = function(t, start, ...) {
      p <- fit[["dfns"]][["p"]](start, ...)
      fit[["dfns"]][["q"]](p + (1 - p) * t, ...)
    },
    median = function(t, start, ...) {
      p <- fit[["dfns"]][["p"]](start, ...)
      fit[["dfns"]][["q"]](p + (1 - p) / 2, ...)
    },
    mean = function(t, start, ...) {
      mf <- if (identical(fit[["dlist"]][["name"]], "gompertz")) .sap_mean_gompertz else fit[["dfns"]][["mean"]]
      mf(...)
    },
    hazard = function(t, start, ...) {
      val <- fit[["dfns"]][["h"]](t, ...)
      val[t < start] <- 0
      val
    },
    cumhaz = function(t, start, ...) {
      val <- fit[["dfns"]][["H"]](t, ...) - fit[["dfns"]][["H"]](start, ...)
      val[t < start] <- 0
      val
    },
    rmst = function(t, start, ...) fit[["dfns"]][["rmst"]](t, start = start, ...)
  )
}

.sap_pred_point_coefs <- function(fit) {
  matrix(fit[["res.t"]][, "est"], nrow = 1L, dimnames = list(NULL, rownames(fit[["res.t"]])))
}

.sap_pred_point_params <- function(fit, newdata = NULL, X = NULL) {
  fit[["cov"]] <- matrix(0, 1L, 1L)
  withCallingHandlers(
    flexsurv::normboot.flexsurvreg(
      fit, B = 1L, newdata = newdata, X = X,
      rawsim = .sap_pred_point_coefs(fit), transform = FALSE
    ),
    warning = function(w) {
      if (.sap_retained_contrast_warning(w, fit)) invokeRestart("muffleWarning")
    }
  )
}

.sap_pred_parameters <- function(fit, X, rawsim) {
  stopifnot(ncol(X) == fit[["ncoveffs"]])
  pars <- fit[["dlist"]][["pars"]]
  vals <- matrix(NA_real_, nrow(rawsim) * nrow(X), length(pars), dimnames = list(NULL, pars))
  for (i in seq_along(pars)) {
    p_nm <- pars[i]
    lin <- matrix(rawsim[, p_nm], nrow(rawsim), nrow(X))
    cols <- fit[["mx"]][[p_nm]]
    if (length(cols) > 0L) {
      lin <- lin + tcrossprod(rawsim[, fit[["covpars"]][cols], drop = FALSE], X[, cols, drop = FALSE])
    }
    vals[, i] <- fit[["dlist"]][["inv.transforms"]][[i]](as.vector(lin))
  }
  vals
}

.sap_population_designs <- function(fit, data, options, used) {
  s2d <- options[["safeToDisplay"]] %||% list()
  training <- attr(fit, "dataset")
  vars <- .sap_model_variables(attr(fit, "modelTerms"))
  assigned <- intersect(vars, used)
  weights <- .sap_case_weights(training, options)
  lapply(seq_len(nrow(data)), function(i) {
    if (fit[["ncovs"]] == 0L) return(list(X = matrix(numeric(0), 1L, 0L), weights = 1.0))
    profiles <- training[, vars, drop = FALSE]
    for (v in assigned) profiles[[v]] <- rep(data[[v]][i], nrow(profiles))
    for (trs in .sap_model_transformations(attr(fit, "modelTerms"))) {
      for (v in names(trs)) {
        if (any(.sap_transformation_invalid(as.numeric(as.character(profiles[[v]])), trs[[v]]))) {
          stop(sprintf("The prediction value of %s is outside its transformation domain.", .sap_decode_name(v, s2d)), call. = FALSE)
        }
      }
    }
    X <- attr(.sap_pred_point_params(fit, newdata = profiles), "X")
    keys <- apply(X, 1L, function(row) paste(sprintf("%a", row), collapse = "\r"))
    uniq <- !duplicated(keys)
    grp <- match(keys, keys[uniq])
    mass <- as.numeric(rowsum(weights, grp, reorder = FALSE))
    pos <- mass > 0
    list(X = X[uniq, , drop = FALSE][pos, , drop = FALSE], weights = mass[pos] / sum(mass))
  })
}

.sap_population_log_prob <- function(fit, parameters, time, lower_tail) {
  if (!identical(attr(fit, "family"), "weibull")) {
    return(do.call(
      fit[["dfns"]][["p"]],
      c(list(time), as.list(as.data.frame(parameters)), fit[["aux"]], list(lower.tail = lower_tail, log.p = TRUE))
    ))
  }
  comps <- if ("shape" %in% colnames(parameters)) 1L else sum(grepl("^shape[0-9]+$", colnames(parameters)))
  if (comps > 1L) {
    probs <- .sapm_stick_breaking(parameters[, paste0("v", seq_len(comps - 1L)), drop = FALSE], nrow(parameters))
    logs <- matrix(NA_real_, nrow(parameters), comps)
    comp_logs <- logs
  }
  for (k in seq_len(comps)) {
    sfx <- if ("shape" %in% colnames(parameters)) "" else k
    sh <- parameters[, paste0("shape", sfx)]
    sc <- parameters[, paste0("scale", sfx)]
    vals <- stats::pweibull(time, sh, sc, lower.tail = lower_tail, log.p = TRUE)
    ratio <- time / sc
    tail_i <- which(is.finite(time) & time > 0 & is.finite(sh) & sh > 0 & is.finite(sc) & sc > 0 & (ratio == 0 | is.infinite(ratio)))
    if (length(tail_i) > 0L) {
      lp <- sh[tail_i] * (log(time[tail_i]) - log(sc[tail_i]))
      pw <- exp(lp)
      vals[tail_i] <- if (lower_tail) ifelse(pw == 0, lp, log(-expm1(-pw))) else -pw
    }
    if (comps == 1L) return(vals)
    comp_logs[, k] <- vals
    comp_logs[probs[, k] == 0, k] <- 0
    logs[, k] <- log(probs[, k]) + vals
    logs[probs[, k] == 0, k] <- -Inf
  }
  res <- .surv_log_sum_exp(logs)
  near1 <- which(!is.na(res) & res > -log(2))
  if (length(near1) > 0L) {
    res[near1] <- log1p(
      rowSums(probs[near1, , drop = FALSE] * expm1(comp_logs[near1, , drop = FALSE])) /
        rowSums(probs[near1, , drop = FALSE])
    )
  }
  pmin(res, 0)
}

.sap_population_totals <- function(fit, parameters, weights, time, density = FALSE, lower_tail = FALSE) {
  draws <- nrow(parameters) / length(weights)
  args <- c(list(rep(rep_len(time, draws), length(weights))), as.list(as.data.frame(parameters)), fit[["aux"]])
  probs <- matrix(.sap_population_log_prob(fit, parameters, args[[1L]], lower_tail), draws)
  log_p <- .surv_log_sum_exp(sweep(probs, 2L, log(weights), "+"))
  near1 <- which(!is.na(log_p) & log_p > -log(2))
  if (length(near1) > 0L) {
    log_p[near1] <- log1p(as.vector(expm1(probs[near1, , drop = FALSE]) %*% weights) / sum(weights))
  }
  log_p <- pmin(log_p, 0)
  log_p[which(rep_len(time, draws) == 0)] <- if (lower_tail) -Inf else 0
  log_d <- if (isTRUE(density)) {
    vals <- do.call(fit[["dfns"]][["d"]], c(args, list(log = TRUE)))
    .surv_log_sum_exp(sweep(matrix(vals, draws), 2L, log(weights), "+"))
  } else NULL
  list(logProbability = log_p, logDensity = log_d)
}

.sap_population_quantile <- function(fit, parameters, weights, probability, initial = NULL) {
  draws <- nrow(parameters) / length(weights)
  if (probability == 0) return(rep(0, draws))
  if (probability == 1) return(rep(Inf, draws))
  lt <- probability < 0.5
  target <- if (lt) log(probability) else log1p(-probability)
  lo <- rep(log(.Machine$double.xmin * .Machine$double.eps), draws)
  hi <- rep(log(.Machine$double.xmax), draws)
  anchor <- attr(fit, "populationAnchor", exact = TRUE) %||% 0
  cur <- rep(min(max(anchor, lo[1L]), hi[1L]), draws)
  tight <- rep(FALSE, draws)
  sel_pars <- function(rows) {
    parameters[as.vector(outer(rows, (seq_along(weights) - 1L) * draws, `+`)), , drop = FALSE]
  }
  if (identical(attr(fit, "family"), "weibull") && ("shape" %in% colnames(parameters))) {
    lq <- matrix(log(parameters[, "scale"]) + log(-log1p(-probability)) / parameters[, "shape"], draws)
    mn <- apply(lq, 1L, min)
    mx <- apply(lq, 1L, max)
    tight <- is.finite(mn) & is.finite(mx) & (mn > lo + 1e-8) & (mx < hi - 1e-8)
    lo[tight] <- mn[tight] - 1e-8
    hi[tight] <- mx[tight] + 1e-8
    cur[tight] <- as.vector(lq[tight, , drop = FALSE] %*% weights)
  }
  result <- rep(NA_real_, draws)
  active <- tight
  rows <- which(!tight)
  if (length(rows) > 0L) {
    part <- sel_pars(rows)
    cure <- .sap_population_totals(fit, part, weights, Inf)$logProbability
    sm <- .sap_population_totals(fit, part, weights, exp(lo[rows]), lower_tail = lt)$logProbability
    lg <- .sap_population_totals(fit, part, weights, exp(hi[rows]), lower_tail = lt)$logProbability
    val <- rep(NA_real_, length(rows))
    val[which(probability >= -expm1(cure))] <- Inf
    if (lt) {
      val[which(target >= log(-expm1(cure)) | lg < target)] <- Inf
      val[which(sm > target)] <- 0
    } else {
      val[which(target <= cure | lg > target)] <- Inf
      val[which(sm < target)] <- 0
    }
    result[rows] <- val
    active[rows] <- is.na(val) & !is.na(sm) & !is.na(lg)
  }
  if (!is.null(initial)) {
    step <- initial$logTime + (probability - initial$probability) * exp(-initial$logTime - initial$logDensity)
    ok <- is.finite(step) & step > lo & step < hi
    cur[ok] <- step[ok]
  }
  solved_d <- rep(NA_real_, draws)
  for (iter in seq_len(100L)) {
    if (!any(active)) break
    rows <- which(active)
    ev <- .sap_population_totals(fit, sel_pars(rows), weights, exp(cur[rows]), density = TRUE, lower_tail = lt)
    dif <- corr <- rep(NA_real_, draws)
    dif[rows] <- ev$logProbability - target
    corr[rows] <- dif[rows] * exp(ev$logProbability - ev$logDensity - cur[rows])
    acc <- active & !is.na(dif) & abs(dif) <= 1e-9 &
      ((is.finite(corr) & abs(corr) <= 1e-10) | (hi - lo <= 1e-10))
    result[which(acc)] <- exp(cur[which(acc)])
    solved_d[rows[acc[rows]]] <- ev$logDensity[acc[rows]]
    active <- active & !acc & !is.na(dif)
    if (!any(active)) break
    below <- which(active & if (lt) dif < 0 else dif > 0)
    above <- which(active & if (lt) dif >= 0 else dif <= 0)
    lo[below] <- cur[below]
    hi[above] <- cur[above]
    step <- cur + (if (lt) -1 else 1) * corr
    ok <- is.finite(step) & step > lo & step < hi
    nxt <- ifelse(ok, step, (lo + hi) / 2)
    active <- active & (nxt != cur)
    cur <- nxt
  }
  attr(result, "populationQuantileState") <- list(logTime = log(result), logDensity = solved_d, probability = probability)
  result
}

.sap_population_means <- function(fit, parameters) {
  nm <- attr(fit, "family")
  inf_m <- rep(FALSE, nrow(parameters))
  if (length(nm) > 0L && (nm %in% c("llogis", "gengamma", "genf", "genf.orig"))) {
    family <- .sapm_family(nm)
    comps <- attr(fit, "components")
    probs <- .sapm_stick_breaking(
      if (comps > 1L) parameters[, paste0("v", seq_len(comps - 1L)), drop = FALSE],
      nrow(parameters)
    )
    for (k in seq_len(comps)) {
      sfx <- if (family[["pars"]][1L] %in% colnames(parameters)) "" else k
      part <- stats::setNames(as.list(as.data.frame(parameters[, paste0(family[["pars"]], sfx), drop = FALSE])), family[["pars"]])
      div <- switch(
        nm,
        llogis    = part$shape > 0 & part$shape <= 1,
        gengamma  = 1 + part$sigma * part$Q <= 0,
        genf.orig = part$s2 <= part$sigma,
        genf = {
          delta <- sqrt(part$Q^2 + 2 * part$P)
          thr <- ifelse(part$Q >= 0, (delta + part$Q) / part$P, 2 / (delta - part$Q))
          thr[which(part$P == 0 & part$Q >= 0)] <- Inf
          part$sigma >= thr
        }
      )
      inf_m[which(div & probs[, k] > 0)] <- TRUE
    }
  }
  vals <- rep(Inf, nrow(parameters))
  fin <- which(!inf_m)
  if (length(fin) > 0L) {
    vals[fin] <- do.call(
      .sap_native_pred_fn(fit, "mean"),
      c(list(t = 0, start = 0), as.list(as.data.frame(parameters[fin, , drop = FALSE])), fit[["aux"]])
    )
  }
  vals
}

.sap_population_values <- function(fit, parameters, weights, type, at) {
  draws <- nrow(parameters) / length(weights)
  if (identical(type, "mean")) {
    vals <- .sap_population_means(fit, parameters)
    return(matrix(as.vector(matrix(vals, draws) %*% weights), draws, length(at)))
  }
  if (type %in% c("quantile", "median")) {
    probs <- if (identical(type, "median")) rep(0.5, length(at)) else at
    vals <- matrix(NA_real_, draws, length(at))
    init <- NULL
    for (i in order(probs)) {
      val <- .sap_population_quantile(fit, parameters, weights, probs[i], init)
      vals[, i] <- val
      init <- attr(val, "populationQuantileState")
    }
    return(vals)
  }
  vapply(at, function(tm) {
    if (identical(type, "rmst")) {
      vals <- do.call(
        fit[["dfns"]][["rmst"]],
        c(list(t = rep(tm, nrow(parameters)), start = 0), as.list(as.data.frame(parameters)), fit[["aux"]])
      )
      return(as.vector(matrix(vals, draws) %*% weights))
    }
    tots <- .sap_population_totals(fit, parameters, weights, tm,
                                   density = identical(type, "hazard"),
                                   lower_tail = identical(type, "failure"))
    switch(
      type,
      survival = exp(tots$logProbability),
      failure  = exp(tots$logProbability),
      cumhaz   = -tots$logProbability,
      hazard   = exp(tots$logDensity - tots$logProbability)
    )
  }, numeric(draws))
}

.sap_population_draw_values <- function(fit, point, type, rawsim, transform = identity) {
  pops <- attr(point, "population")
  draws <- nrow(rawsim)
  times <- lapply(point, function(row) if (type %in% c("mean", "median")) rep(0, nrow(row)) else row[[1L]])
  vals <- matrix(NA_real_, draws, sum(lengths(times)))
  col <- 0L
  for (i in seq_along(pops)) {
    pop <- pops[[i]]
    blk <- max(1L, floor(250000 / (nrow(pop$X) * length(fit[["dlist"]][["pars"]]))))
    for (first in seq.int(1L, draws, by = blk)) {
      sel <- seq.int(first, min(draws, first + blk - 1L))
      pars <- .sap_pred_parameters(fit, pop$X, rawsim[sel, , drop = FALSE])
      vals[sel, col + seq_along(times[[i]])] <- transform(.sap_population_values(fit, pars, pop$weights, type, times[[i]]))
    }
    col <- col + length(times[[i]])
  }
  vals
}

.sap_population_point_summary <- function(fit, type, at) {
  pt <- lapply(
    attr(fit, "predictionPopulation"),
    function(pop) data.frame(time = at, est = NA_real_, lcl = NA_real_, ucl = NA_real_)
  )
  attr(pt, "population") <- attr(fit, "predictionPopulation")
  vals <- .sap_population_draw_values(fit, pt, type, .sap_pred_point_coefs(fit))
  for (i in seq_along(pt)) {
    pt[[i]][["est"]] <- vals[1L, (i - 1L) * length(at) + seq_along(at)]
  }
  pt
}

.sap_draw_bounds <- function(values, level, direction) {
  probs <- .surv_bound_probabilities(level, direction)
  bounds <- matrix(NA_real_, 2L, ncol(values), dimnames = list(c("lower", "upper"), NULL))
  for (j in seq_len(ncol(values))) {
    if (anyNA(values[, j])) next
    bounds[names(probs), j] <- stats::quantile(values[, j], probs, type = 7L, names = FALSE)
  }
  bounds
}

.sap_pred_draw_values <- function(fit, point, type, fn, start, B, rawsim, transform, context) {
  if (!is.null(attr(point, "population"))) {
    return(.sap_population_draw_values(fit, point, type, rawsim, transform))
  }
  X <- attr(point, "X")
  sig <- .sap_fit_sim_signature(fit)
  key <- .sap_fit_sim_key(fit)
  times <- lapply(point, function(row) if (type %in% c("mean", "median")) rep(0, nrow(row)) else row[[1L]])
  sims <- NULL
  if (!is.null(context)) {
    cond <- context$conditional[[key]]
    if (!is.null(cond) && identical(cond$signature, sig) && identical(cond$B, B) && identical(cond$X, X)) {
      sims <- cond$values
    }
  }
  if (is.null(sims)) {
    sims <- flexsurv::normboot.flexsurvreg(fit, B = B, X = X, rawsim = rawsim, transform = FALSE)
    if (!is.null(context)) {
      context$conditional[[key]] <- list(signature = sig, B = B, X = X, values = sims)
    }
  }
  if (is.matrix(sims)) sims <- list(sims)
  if (is.null(fn)) fn <- .sap_native_pred_fn(fit, type)
  nx <- length(point)
  nt <- nrow(point[[1L]])
  shared <- identical(attr(fn, "sharedScenarioValue"), TRUE)
  vals <- matrix(NA_real_, B, nt * if (shared) 1L else nx)
  blk <- max(1L, min(nt, floor(250000 / (B * nx))))
  for (first in seq.int(1L, nt, by = blk)) {
    sel <- seq.int(first, min(nt, first + blk - 1L))
    tm <- unlist(lapply(times, `[`, sel), use.names = FALSE)
    pars <- do.call(rbind, lapply(sims, function(sim) {
      sim[rep(seq_len(B), length(sel)), fit[["dlist"]][["pars"]], drop = FALSE]
    }))
    args <- c(
      list(t = rep(tm, each = B), start = rep(rep_len(start, length(tm)), each = B)),
      as.list(as.data.frame(pars)),
      fit[["aux"]]
    )
    res <- transform(do.call(fn, args))
    res <- matrix(res, nrow = B)
    if (shared) {
      vals[, sel] <- res[, seq_along(sel), drop = FALSE]
    } else {
      for (i in seq_len(nx)) {
        vals[, (i - 1L) * nt + sel] <- res[, (i - 1L) * length(sel) + seq_along(sel), drop = FALSE]
      }
    }
  }
  attr(vals, "sharedScenarioValue") <- shared
  vals
}

.sap_pred_bounds <- function(fit, point, type, fn, start, B, rawsim, transform, context,
                             level, direction, reference = NULL) {
  shared <- !is.null(fn) && identical(attr(fn, "sharedScenarioValue"), TRUE)
  nx <- if (shared) 1L else length(point)
  nt <- nrow(point[[1L]])
  bounds <- matrix(NA_real_, 2L, nx * nt, dimnames = list(c("lower", "upper"), NULL))
  failed <- evaluated <- 0L
  cells <- max(250000L, B)
  r_blk <- max(1L, min(nx, floor(cells / B)))
  t_blk <- max(1L, min(nt, floor(cells / (B * r_blk))))
  sub_pt <- function(val, rows, times) {
    if (shared) rows <- seq_along(val)
    part <- lapply(val[rows], function(fr) fr[times, , drop = FALSE])
    X <- attr(val, "X")
    attr(part, "X") <- if (!is.null(X)) X[rows, , drop = FALSE]
    attr(part, "population") <- attr(val, "population")[rows]
    part
  }
  for (first in seq.int(1L, nx, by = r_blk)) {
    rows <- seq.int(first, min(nx, first + r_blk - 1L))
    for (init_t in seq.int(1L, nt, by = t_blk)) {
      tms <- seq.int(init_t, min(nt, init_t + t_blk - 1L))
      cols <- as.vector(t(outer(rows - 1L, tms, function(r, tm) r * nt + tm)))
      p_start <- if (length(start) == 1L) start else start[(cols - 1L) %% length(start) + 1L]
      part <- sub_pt(point, rows, tms)
      vals <- .sap_pred_draw_values(fit, part, type, fn, p_start, B, rawsim, transform, context)
      if (!is.null(reference)) {
        bl <- sub_pt(reference[["point"]], rows, tms)
        num <- .sap_pred_draw_values(reference[["fit"]], bl, type, fn, p_start, B, rawsim, transform, context)
        vals <- if (isTRUE(reference[["inverse"]])) vals / num else num / vals
      }
      failed <- failed + sum(is.na(vals))
      evaluated <- evaluated + length(vals)
      bounds[, cols] <- .sap_draw_bounds(vals, level, direction)
    }
  }
  msgs <- character(0)
  if (failed > 0L) {
    msgs <- sprintf(
      "Some confidence bounds are missing because simulated predictions could not be evaluated (%d of %d evaluations).",
      failed, evaluated
    )
  }
  if (any(is.infinite(bounds))) {
    msgs <- c(msgs, "Some confidence bounds are infinite or exceed numerical range.")
  }
  if (length(msgs) > 0L) attr(bounds, "predictionWarnings") <- msgs
  bounds
}

.sap_joint_draws <- function(fit, B, seed, context) {
  sig <- .sap_fit_sim_signature(fit)
  key <- .sap_fit_sim_key(fit)
  if (!is.null(context)) {
    cur <- context$draws[[key]]
    if (!is.null(cur) && identical(cur$signature, sig) && identical(cur$B, B)) {
      return(cur$rawsim)
    }
    if (is.null(seed)) {
      if (is.null(context$default_seed)) context$default_seed <- 1L
      seed <- context$default_seed
    }
  }
  rawsim <- .sap_joint_draws_step(fit = .sap_strip_fit(fit), B = as.integer(B), seed = as.integer(seed %||% 1L))
  if (!is.null(context)) {
    context$draws[[key]] <- list(signature = sig, B = B, rawsim = rawsim)
  }
  rawsim
}

.sap_summary_predictions <- function(fit, ..., ci, seed = NULL, cl = 0.95, B = 1000L,
                                     direction = "twoSided", context = NULL,
                                     transform = identity, type = "survival", fn = NULL, start = 0) {
  if ((type %in% c("survival", "hazard", "mean")) && is.null(fn)) {
    fn <- .sap_native_pred_fn(fit, type)
  }
  active_bnd <- .sap_constraint_active(fit)
  include_ci <- isTRUE(ci) && .sap_usable_covariance(fit)
  messages <- character(0)
  pred_x <- attr(fit, "predictionX", exact = TRUE)
  cap_w <- function(w) {
    if (!.sap_retained_contrast_warning(w, fit)) {
      messages <<- c(messages, conditionMessage(w))
    }
    invokeRestart("muffleWarning")
  }
  data <- withCallingHandlers({
    if (is.null(pred_x)) {
      summary(fit, ..., type = type, fn = fn, start = start, ci = FALSE)
    } else {
      summary(fit, ..., X = pred_x, type = type, fn = fn, start = start, ci = FALSE)
    }
  }, warning = cap_w)

  bounds <- NULL
  if (include_ci) {
    bounds <- withCallingHandlers({
      rawsim <- .sap_joint_draws(fit, B, seed, context)
      .sap_pred_bounds(fit, data, type, fn, start, B, rawsim, transform, context, cl, direction)
    }, warning = cap_w)
    messages <- c(messages, attr(bounds, "predictionWarnings"))
  }

  pred_lbls <- attr(fit, "predictionLabels", exact = TRUE)
  if (!is.null(pred_lbls)) names(data) <- pred_lbls
  for (i in seq_along(data)) {
    data[[i]][["est"]] <- transform(data[[i]][["est"]])
    data[[i]][["lcl"]] <- rep(NA_real_, nrow(data[[i]]))
    data[[i]][["ucl"]] <- rep(NA_real_, nrow(data[[i]]))
    if (!is.null(bounds)) {
      shared <- ncol(bounds) == nrow(data[[i]])
      idx <- if (shared) seq_len(nrow(data[[i]])) else (i - 1L) * nrow(data[[i]]) + seq_len(nrow(data[[i]]))
      data[[i]][["lcl"]] <- bounds["lower", idx]
      data[[i]][["ucl"]] <- bounds["upper", idx]
    }
    if (isTRUE(ci) && !active_bnd && fit[["npars"]] == 0L) {
      for (fld in .sap_bound_fields(direction)) {
        fin <- is.finite(data[[i]][["est"]])
        data[[i]][[fld]][fin] <- data[[i]][["est"]][fin]
      }
    }
    if (anyNA(data[[i]][["est"]])) {
      messages <- c(messages, "Some predictions could not be evaluated and are shown as missing.")
    }
    if (any(is.infinite(data[[i]][["est"]]))) {
      messages <- c(messages, "Some requested quantities are infinite or exceed numerical range.")
    }
    if (isTRUE(ci) && !active_bnd && anyNA(data[[i]][.sap_bound_fields(direction)])) {
      messages <- c(messages, "Some confidence intervals could not be evaluated and are shown as missing.")
    }
  }
  attr(data, "predictionWarnings") <- unique(messages)
  data
}
