# Recurrent Event Analysis (`RecurrentEventAnalysis`)
# Powered by `ReliaGrowR` (`duane`, `nhpp`, `rga`, `predict_duane`, `predict_nhpp`,
# `predict_rga`, `mcf`) with automatic BLAKE3 CAS step caching, D11-safe handling,
# preserved subgroup factor ordering, Dunn-Smyth randomized quantile residuals,
# theme-free Vega-Lite v6 prediction/probability/MCF/residual plots, and declarative
# `report$output_column()` exports.

#' Options schema for `RecurrentEventAnalysis`.
#' @export
RecurrentEventAnalysisOptions <- jaspNg::jasp_options(
  time                                                      = jaspNg::opt_var(default = NULL),
  event_count                                               = jaspNg::opt_var(default = NULL),
  subgroup                                                  = jaspNg::opt_vars(default = character(0)),
  model                                                     = jaspNg::opt_enum(c("duane", "crowAmsaa", "logLinear", "piecewise"), default = "crowAmsaa"),
  estimation_method                                         = jaspNg::opt_enum(c("mle", "ls"), default = "mle"),
  time_type                                                 = jaspNg::opt_enum(c("cumulative", "interval"), default = "cumulative"),
  model_summary                                             = jaspNg::opt_bool(default = TRUE),
  data_summary                                              = jaspNg::opt_bool(default = FALSE),
  coefficients                                              = jaspNg::opt_bool(default = TRUE),
  coefficients_confidence_intervals                         = jaspNg::opt_bool(default = TRUE),
  coefficients_confidence_intervals_level                   = jaspNg::opt_ci(default = 0.95),
  coefficients_covariance_matrix                            = jaspNg::opt_bool(default = FALSE),
  piecewise_segment_estimates                               = jaspNg::opt_bool(default = TRUE),
  piecewise_change_points                                   = jaspNg::opt_bool(default = TRUE),
  fitted_model_equation                                     = jaspNg::opt_bool(default = FALSE),
  fitted_model_equation_decimals                            = jaspNg::opt_int(default = 3L, min = 0L, max = 15L),
  predictions_outcome_mission_reliability                   = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_survival_probability                  = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_failure_probability                   = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_cumulative_events                     = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_event_intensity                       = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_cumulative_mean_time_between_events   = jaspNg::opt_bool(default = FALSE),
  predictions_outcome_instantaneous_mean_time_between_events = jaspNg::opt_bool(default = FALSE),
  predictions_time_grid                                     = jaspNg::opt_enum(c("quantiles", "sequence", "customRelative", "customAbsolute"), default = "quantiles"),
  predictions_time_intervals                                = jaspNg::opt_int(default = 10L, min = 1L, max = 10000L),
  predictions_time_from                                     = jaspNg::opt_string(default = ""),
  predictions_time_step                                     = jaspNg::opt_string(default = ""),
  predictions_time_to                                       = jaspNg::opt_string(default = ""),
  predictions_time_percentages                              = jaspNg::opt_string(default = "25, 50, 75"),
  predictions_time_values                                   = jaspNg::opt_string(default = ""),
  predictions_mission_duration                              = jaspNg::opt_number(default = 1, min = 0),
  predictions_output_plot                                   = jaspNg::opt_bool(default = TRUE),
  predictions_output_table                                  = jaspNg::opt_bool(default = FALSE),
  predictions_output_table_format                           = jaspNg::opt_enum(c("long", "wide"), default = "wide"),
  predictions_y_axis_scale                                  = jaspNg::opt_enum(c("none", "log"), default = "none"),
  predictions_x_axis_transformation                         = jaspNg::opt_enum(c("none", "log"), default = "none"),
  predictions_display_confidence_intervals                  = jaspNg::opt_bool(default = TRUE),
  predictions_display_confidence_intervals_level            = jaspNg::opt_ci(default = 0.95),
  plot_legend                                               = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "right"),
  plot_theme                                                = jaspNg::opt_enum(c("jasp", "whiteBackground", "light", "minimal", "apa", "pubr", "detailed"), default = "jasp"),
  predictions_display_observed_data                         = jaspNg::opt_bool(default = TRUE),
  color_palette                                             = jaspNg::opt_string(default = "colorblind"),
  predictions_merge_series_across_subgroups                 = jaspNg::opt_bool(default = FALSE),
  predictions_merge_tables_across_measures                  = jaspNg::opt_bool(default = FALSE),
  predictions_round_time_table_values                       = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_vs_time                            = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_vs_predicted                       = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_histogram                          = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_type                               = jaspNg::opt_enum(c("regression", "response", "pearson", "deviance", "quantile"), default = "pearson"),
  probability_plot                                          = jaspNg::opt_bool(default = FALSE),
  probability_plot_canvas                                   = jaspNg::opt_enum(c("normal", "uniform"), default = "normal"),
  probability_plot_empirical_points                         = jaspNg::opt_bool(default = TRUE),
  probability_plot_empirical_points_coordinates             = jaspNg::opt_bool(default = FALSE),
  probability_plot_reference_line                           = jaspNg::opt_bool(default = TRUE),
  probability_plot_merge_plots_across_subgroups             = jaspNg::opt_bool(default = FALSE),
  probability_plot_reference_envelope                       = jaspNg::opt_bool(default = TRUE),
  probability_plot_reference_envelope_level                 = jaspNg::opt_ci(default = 0.9),
  probability_plot_grid                                     = jaspNg::opt_bool(default = TRUE),
  probability_plot_plotting_position                        = jaspNg::opt_enum(c("median", "benard", "hazen", "mean", "blom"), default = "median"),
  probability_plot_legend                                   = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "right"),
  probability_plot_color_palette                            = jaspNg::opt_string(default = "colorblind"),
  probability_plot_theme                                    = jaspNg::opt_enum(c("jasp", "detailed", "whiteBackground", "light", "minimal", "apa", "pubr"), default = "jasp"),
  export_column_prefix                                      = jaspNg::opt_string(default = "RecurrentEvents"),
  export_residuals_regression                               = jaspNg::opt_bool(default = FALSE),
  export_residuals_response                                 = jaspNg::opt_bool(default = FALSE),
  export_residuals_pearson                                  = jaspNg::opt_bool(default = FALSE),
  export_residuals_deviance                                 = jaspNg::opt_bool(default = FALSE),
  export_residuals_quantile                                 = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_cumulative_events                    = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_interval_events                      = jaspNg::opt_bool(default = FALSE),
  confidence_interval_bounds                                = jaspNg::opt_enum(c("twoSided", "lower", "upper"), default = "twoSided"),
  piecewise_starting_breakpoints                            = jaspNg::opt_bool(default = FALSE),
  piecewise_starting_breakpoints_values                     = jaspNg::opt_string(default = ""),
  set_seed                                                  = jaspNg::opt_bool(default = FALSE),
  seed                                                      = jaspNg::opt_int(default = 1L),
  plot_width                                                = jaspNg::opt_int(default = 480L, min = 100L),
  plot_height                                               = jaspNg::opt_int(default = 320L, min = 100L),
  # Optional non-parametric MCF extension (ReliaGrowR::mcf)
  show_mcf                                                  = jaspNg::opt_bool(default = FALSE),
  mcf_unit_id                                               = jaspNg::opt_var(default = NULL)
)

.sare_model_label <- function(model) {
  switch(
    model,
    "duane"     = "Duane",
    "crowAmsaa" = "Crow\u2013AMSAA",
    "logLinear" = "Log-linear NHPP",
    "piecewise" = "Piecewise power-law NHPP",
    model
  )
}

.sare_method_code <- function(model, estimation_method) {
  switch(
    model,
    "duane"     = "LS",
    "piecewise" = "LS",
    "logLinear" = "MLE",
    if (identical(estimation_method, "mle")) "MLE" else "LS"
  )
}

.sare_measure_label <- function(measure) {
  switch(
    measure,
    "missionReliability"                 = "Mission Reliability",
    "survivalProbability"                = "Survival Probability",
    "failureProbability"                 = "Failure Probability",
    "cumulativeEvents"                   = "Cumulative Events",
    "eventIntensity"                     = "Event Intensity",
    "cumulativeMeanTimeBetweenEvents"    = "Cumulative Mean Time Between Events",
    "instantaneousMeanTimeBetweenEvents" = "Instantaneous Mean Time Between Events",
    measure
  )
}

.sare_residual_label <- function(type) {
  switch(
    type,
    "regression" = "Regression Residuals",
    "response"   = "Response Residuals",
    "pearson"    = "Pearson Residuals",
    "deviance"   = "Deviance Residuals",
    "quantile"   = "Randomized Quantile Residuals",
    "Residuals"
  )
}

.sare_critical <- function(level, df, direction) {
  prob <- if (identical(direction, "twoSided")) (1 + level) / 2 else level
  if (is.finite(df)) stats::qt(prob, df) else stats::qnorm(prob)
}

.sare_breakpoints <- function(rec) {
  if (!identical(rec$model, "piecewise")) return(numeric(0))
  as.numeric(exp(rec$native$model$psi[, "Est."]))
}

.sare_fitted_cumulative_events <- function(rec) {
  if (identical(rec$model, "duane")) {
    return(as.numeric(rec$time / rec$native$Fitted_Values))
  }
  as.numeric(rec$native$fitted_values)
}

.sare_interval_mean <- function(rec) {
  mn <- diff(c(0, .sare_fitted_cumulative_events(rec)))
  if (any(!is.finite(mn) | mn <= 0)) {
    stop("The fitted curve does not give finite positive expected counts in every interval. Count residuals and probability diagnostics require a valid increasing NHPP cumulative mean.", call. = FALSE)
  }
  mn
}

.sare_poisson_deviance <- function(observed, mean) {
  dev <- stats::poisson()$dev.resids(observed, mean, rep(1, length(mean)))
  close <- observed > 0 & abs(mean - observed) < 0.01 * observed
  if (any(close)) {
    ratio <- (mean[close] - observed[close]) / observed[close]
    poly <- rep(1 / 12, length(ratio))
    for (p in 11:2) {
      poly <- (-1)^p / p + ratio * poly
    }
    dev[close] <- 2 * observed[close] * ratio^2 * poly
  }
  sign(observed - mean) * sqrt(pmax(0, dev))
}

.sare_poisson_quantiles <- function(observed, mean, uniform = stats::runif(length(observed))) {
  mass  <- stats::dpois(observed, mean, log = TRUE)
  lower <- .surv_log_sum_exp(cbind(stats::ppois(observed - 1, mean, log.p = TRUE), log(uniform) + mass))
  upper <- .surv_log_sum_exp(cbind(stats::ppois(observed, mean, lower.tail = FALSE, log.p = TRUE), log1p(-uniform) + mass))
  left  <- lower <= upper

  resid <- numeric(length(observed))
  resid[left]  <- stats::qnorm(lower[left], log.p = TRUE)
  resid[!left] <- stats::qnorm(upper[!left], lower.tail = FALSE, log.p = TRUE)
  if (any(!is.finite(resid))) {
    stop("Finite randomized quantile residuals could not be calculated for this fitted count model.", call. = FALSE)
  }
  resid
}

.sare_residual_value <- function(rec, type, quantile_res = NULL) {
  if (identical(type, "quantile")) {
    if (inherits(quantile_res, "error") || is.list(quantile_res) && !is.null(quantile_res$error)) {
      msg <- if (inherits(quantile_res, "error")) conditionMessage(quantile_res) else quantile_res$error
      stop(msg, call. = FALSE)
    }
    return(as.numeric(quantile_res))
  }
  if (identical(type, "regression")) {
    if (!identical(rec$method, "LS")) {
      stop("Regression residuals are available only for least-squares fits. Choose another residual type.", call. = FALSE)
    }
    return(as.numeric(stats::residuals(rec$native$model)))
  }
  mn <- .sare_interval_mean(rec)
  obs <- rec$counts
  diff_v <- obs - mn
  switch(
    type,
    "response" = diff_v,
    "pearson"  = diff_v / sqrt(mn),
    "deviance" = .sare_poisson_deviance(obs, mn),
    stop(sprintf("Unknown residual type '%s'.", type), call. = FALSE)
  )
}

.sare_fit_single_subgroup <- function(time_in, counts_in, time_type, model, method,
                                      use_breaks, breaks_text, set_seed, seed) {
  if (length(time_in) < 3L) {
    stop("At least three observation intervals are required in each subgroup.", call. = FALSE)
  }
  time <- if (identical(time_type, "interval")) cumsum(time_in) else time_in
  if (any(diff(time) <= 0)) {
    stop("Cumulative interval endpoints must be strictly increasing within each subgroup. Order the rows by time or choose Interval durations.", call. = FALSE)
  }

  breaks <- NULL
  if (identical(model, "piecewise") && isTRUE(use_breaks)) {
    breaks <- .surv_parse_positive_numbers(
      breaks_text,
      "Enter positive starting change-point times separated by commas."
    )
    if (length(breaks) == 0L || any(breaks <= min(time) | breaks >= max(time)) || anyDuplicated(breaks)) {
      stop("Starting change points must be distinct and lie strictly between the first and last observed endpoints.", call. = FALSE)
    }
  }

  scale <- if (identical(method, "MLE")) max(time) else 1
  warns <- character(0)

  fit_expr <- function() {
    withCallingHandlers({
      if (identical(model, "duane")) {
        ReliaGrowR::duane(diff(c(0, time)), counts_in)
      } else if (identical(model, "piecewise")) {
        ReliaGrowR::rga(
          times      = time,
          failures   = counts_in,
          times_type = "cumulative_failure_times",
          model_type = "Piecewise NHPP",
          breaks     = breaks,
          method     = "LS"
        )
      } else {
        tryCatch(
          ReliaGrowR::nhpp(
            time       = time / scale,
            event      = counts_in,
            model_type = if (identical(model, "logLinear")) "Log-Linear" else "Power Law",
            method     = method
          ),
          error = function(e) {
            cl <- conditionCall(e)
            if (identical(method, "MLE") && identical(model, "crowAmsaa") &&
                is.call(cl) && identical(cl[[1L]], quote(stats::optim))) {
              stop("The power-law fit did not converge. ReliaGrowR's optimizer fails when beta is close to zero, which happens when nearly all events occur early in follow-up. Consider the log-linear model or least-squares estimation.", call. = FALSE)
            }
            stop(e)
          }
        )
      }
    }, warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }

  native <- if (identical(model, "piecewise")) {
    jaspNg::jasp_with_optional_seed(set_seed, seed, fit_expr())
  } else {
    fit_expr()
  }

  # Reject ReliaGrowR boundary hits (exact Classic checks)
  if (identical(method, "MLE") && identical(model, "logLinear") &&
      (abs(native$params$b) >= 5 - 1e-4 || abs(native$params$a) >= 20 - 1e-4)) {
    stop("The log-linear estimate reached a numerical bound in ReliaGrowR. This fit cannot be reported reliably.", call. = FALSE)
  }
  if (identical(method, "MLE") && identical(model, "crowAmsaa") &&
      (native$params$beta <= 1e-6 * 1.01 || native$params$lambda <= 1e-10 * 1.01)) {
    stop("The power-law estimate reached a numerical bound in ReliaGrowR. This fit cannot be reported reliably.", call. = FALSE)
  }

  # Transform estimates & covariance to original time scale
  if (identical(method, "LS")) {
    mod_obj <- native$model
    estimates  <- stats::coef(mod_obj)
    covariance <- stats::vcov(mod_obj)
    df_val     <- stats::df.residual(mod_obj)
    if (identical(model, "piecewise")) {
      estimates[rownames(mod_obj$psi)] <- mod_obj$psi[, "Est."]
      positive <- rep(FALSE, length(estimates))
      labels   <- names(estimates)
    } else {
      estimates[1L] <- exp(estimates[1L])
      jac <- diag(c(estimates[1L], 1))
      covariance <- jac %*% covariance %*% jac
      positive <- c(TRUE, FALSE)
      labels   <- if (identical(model, "duane")) c("A", "alpha") else c("lambda", "beta")
    }
    ll_df <- as.integer(attr(stats::logLik(mod_obj), "df"))
    # Strip bulky model environments for clean CAS serialization
    native$model <- .surv_strip_model(native$model)
  } else if (identical(model, "logLinear")) {
    estimates  <- c(native$params$a - log(scale), native$params$b / scale)
    jac        <- diag(c(1, 1 / scale))
    covariance <- jac %*% native$vcov %*% jac
    positive   <- c(FALSE, FALSE)
    df_val     <- Inf
    labels     <- c("a", "b")
    ll_df      <- 2L
  } else {
    beta       <- native$params$beta
    lambda     <- native$params$lambda / scale^beta
    estimates  <- c(lambda, beta)
    # Native ReliaGrowR power-law covariance is ordered (beta, lambda); report (lambda, beta)
    jac        <- rbind(c(-lambda * log(scale), scale^(-beta)), c(1, 0))
    covariance <- jac %*% native$vcov %*% t(jac)
    positive   <- c(TRUE, TRUE)
    df_val     <- Inf
    labels     <- c("lambda", "beta")
    ll_df      <- 2L
  }

  names(estimates)     <- labels
  dimnames(covariance) <- list(labels, labels)

  fitted_vals <- native[[if (identical(model, "duane")) "Fitted_Values" else "fitted_values"]]
  if (any(!is.finite(estimates)) || any(!is.finite(fitted_vals))) {
    stop("The model returned non-finite estimates. The fit cannot be reported.", call. = FALSE)
  }

  inf_ok <- all(is.finite(covariance)) &&
    all(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values > 0)
  if (!inf_ok) {
    warns <- c(warns, "The covariance matrix is singular or not positive definite. Standard errors and confidence intervals are unavailable.")
  }

  # Full grouped Poisson log-likelihood includes the count-factorial constant
  constant <- if (identical(method, "MLE")) sum(lgamma(counts_in + 1)) else 0
  summary_stats <- list(
    logLik = as.numeric(native$logLik) - constant,
    aic    = as.numeric(native$AIC) + 2 * constant,
    bic    = as.numeric(native$BIC) + 2 * constant,
    df     = ll_df
  )

  list(
    native             = native,
    model              = model,
    method             = method,
    scale              = scale,
    time               = as.numeric(time),
    counts             = as.numeric(counts_in),
    cumulativeCounts   = cumsum(as.numeric(counts_in)),
    estimates          = estimates,
    covariance         = covariance,
    positive           = positive,
    df                 = df_val,
    inferenceAvailable = inf_ok,
    summaryStats       = summary_stats,
    warnings           = unique(warns)
  )
}

#' Cached Recurrent Event fit step across all subgroups.
.sare_fit_all_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, time_col, count_col, subgroup_cols, time_type, model, estimation_method,
    use_breaks, breaks_text, set_seed, seed) {
  .surv_with_null_pdf({
    df_raw <- view$to_data_frame(include_row_id = TRUE)
    n_orig <- nrow(df_raw)
    if (n_orig == 0L) {
      jaspNg::jasp_validation_error("No observations are available.")
    }

    req_cols <- unique(c(time_col, count_col, subgroup_cols))
    req_cols <- req_cols[!is.na(req_cols) & nzchar(req_cols)]
    if (any(!stats::complete.cases(df_raw[, req_cols, drop = FALSE]))) {
      jaspNg::jasp_validation_error("Time, event counts and subgroup variables cannot contain missing values. Complete the interval records rather than omitting them.")
    }

    time_lbl <- tryCatch(view$display_name(time_col), error = function(e) jaspNg::jasp_decode(time_col))
    time_vec <- .surv_coerce_numeric(df_raw[[time_col]], label = time_lbl,
                                     allow_ordinal_labels = TRUE, allow_na = FALSE, allow_inf = FALSE)
    if (any(time_vec <= 0)) {
      jaspNg::jasp_validation_error("All times must be finite and greater than zero.")
    }

    if (!is.null(count_col) && nzchar(count_col)) {
      cnt_lbl <- tryCatch(view$display_name(count_col), error = function(e) jaspNg::jasp_decode(count_col))
      cnt_vec <- .surv_coerce_numeric(df_raw[[count_col]], label = cnt_lbl,
                                      allow_ordinal_labels = TRUE, allow_na = FALSE, allow_inf = FALSE)
      if (any(cnt_vec < 0 | !.surv_is_whole_number(cnt_vec))) {
        jaspNg::jasp_validation_error("Event counts must be finite, non-negative integers.")
      }
      if (any(cnt_vec == 0)) {
        jaspNg::jasp_validation_error("ReliaGrowR currently requires a positive event count in every interval. Zero-count intervals cannot be removed because they contain exposure information.")
      }
      cnt_vec <- as.numeric(round(cnt_vec))
    } else {
      cnt_vec <- rep(1, n_orig)
    }

    has_subgroups <- length(subgroup_cols) > 0L
    if (has_subgroups) {
      sg_fac <- .surv_subgroup_factor(df_raw, subgroup_cols)
      sg_lvls <- levels(sg_fac)
      groups <- lapply(sg_lvls, function(lv) which(as.character(sg_fac) == lv))
      names(groups) <- sg_lvls
    } else {
      groups <- list("Full dataset" = seq_len(n_orig))
    }

    method <- .sare_method_code(model, estimation_method)
    row_ids <- as.integer(df_raw[["__row_id"]])

    fits <- lapply(seq_along(groups), function(i) {
      rows <- groups[[i]]
      lbl  <- names(groups)[i]
      res  <- tryCatch(
        .sare_fit_single_subgroup(
          time_in     = time_vec[rows],
          counts_in   = cnt_vec[rows],
          time_type   = time_type,
          model       = model,
          method      = method,
          use_breaks  = use_breaks,
          breaks_text = breaks_text,
          set_seed    = set_seed,
          seed        = seed
        ),
        error = function(e) list(error = conditionMessage(e))
      )
      res$label      <- lbl
      res$rows       <- rows
      res$row_ids    <- row_ids[rows]
      res$raw_time   <- time_vec[rows]
      res$raw_counts <- cnt_vec[rows]
      res
    })

    list(
      fits          = fits,
      has_subgroups = has_subgroups,
      method        = method,
      n_rows        = n_orig,
      row_ids       = row_ids
    )
  })
}

#' Cached Dunn-Smyth randomized quantile residuals step (shared by diagnostics, probability plot, and export).
.sare_quantile_residuals_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(fit_bundle, set_seed, seed) {
  .surv_with_null_pdf({
    valid_fits <- Filter(function(f) is.null(f$error), fit_bundle$fits)
    jaspNg::jasp_with_optional_seed(set_seed, seed, {
      lapply(valid_fits, function(f) {
        tryCatch(
          .sare_poisson_quantiles(f$counts, .sare_interval_mean(f)),
          error = function(e) list(error = conditionMessage(e))
        )
      })
    })
  })
}

#' Optional cached non-parametric MCF step via `ReliaGrowR::mcf`.
.sare_mcf_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, time_col, count_col,
                                                                   unit_id_col, subgroup_cols,
                                                                   time_type, conf_level) {
  .surv_with_null_pdf({
    df_raw <- view$to_data_frame(include_row_id = FALSE)
    time_vec <- .surv_coerce_numeric(df_raw[[time_col]], label = "Time", allow_ordinal_labels = TRUE, allow_na = FALSE)
    cnt_vec <- if (!is.null(count_col) && nzchar(count_col)) {
      .surv_coerce_numeric(df_raw[[count_col]], label = "Event Count", allow_ordinal_labels = TRUE, allow_na = FALSE)
    } else {
      rep(1, nrow(df_raw))
    }
    has_sg <- length(subgroup_cols) > 0L
    sg_fac <- if (has_sg) .surv_subgroup_factor(df_raw, subgroup_cols) else factor(rep("Full dataset", nrow(df_raw)))
    lvls <- levels(sg_fac)

    rows_list <- lapply(lvls, function(lv) {
      idx <- which(as.character(sg_fac) == lv)
      t_sub <- time_vec[idx]
      c_sub <- cnt_vec[idx]
      if (!is.null(unit_id_col) && nzchar(unit_id_col)) {
        id_sub <- as.character(df_raw[[unit_id_col]][idx])
      } else {
        id_sub <- rep("Unit1", length(idx))
      }
      if (identical(time_type, "interval")) {
        t_sub <- ave(t_sub, id_sub, FUN = cumsum)
      }
      # Expand event counts > 1 at each timestamp for ReliaGrowR::mcf (event = 1 per failure)
      rep_n <- as.integer(pmax(1L, round(c_sub)))
      mcf_in <- data.frame(
        id    = rep(id_sub, rep_n),
        time  = rep(t_sub, rep_n),
        event = rep(1L, sum(rep_n)),
        stringsAsFactors = FALSE
      )
      m_res <- ReliaGrowR::mcf(id = mcf_in$id, time = mcf_in$time, event = as.numeric(mcf_in$event), conf_level = conf_level)
      data.frame(
        subgroup = rep(lv, length(m_res$time)),
        time     = as.numeric(m_res$time),
        mcf      = as.numeric(m_res$mcf),
        lower    = if (!is.null(m_res$lower_bounds)) as.numeric(m_res$lower_bounds) else rep(NA_real_, length(m_res$time)),
        upper    = if (!is.null(m_res$upper_bounds)) as.numeric(m_res$upper_bounds) else rep(NA_real_, length(m_res$time)),
        stringsAsFactors = FALSE
      )
    })
    df_out <- do.call(rbind, rows_list)
    rownames(df_out) <- NULL
    list(df = df_out, group_order = lvls, has_subgroups = has_sg)
  })
}

# ---- Prediction Core (exact Classic parity) ---------------------------------

.sare_cumulative_gradient <- function(rec, times) {
  coefs <- rec$estimates
  log_t <- log(times)
  model <- rec$model
  if (identical(model, "piecewise")) {
    pts <- rec$native$model$psi[, "Est."]
    chgs <- coefs[grep("^U[0-9]+\\.log_times$", names(coefs))]
    hinges <- outer(log_t, pts, function(x, pt) pmax(x - pt, 0))
    log_mean <- coefs[["(Intercept)"]] + coefs[["log_times"]] * log_t + as.vector(hinges %*% chgs)
    grad <- cbind(1, log_t, hinges, -sweep(outer(log_t, pts, `>`), 2L, chgs, `*`))
  } else if (identical(model, "logLinear")) {
    a <- coefs[1L]; b <- coefs[2L]
    z <- b * times
    mn <- if (b == 0) exp(a) * times else exp(a) * expm1(z) / b
    deriv <- exp(a) * times^2 * (0.5 + z / 3 + z^2 / 8 + z^3 / 30)
    away <- abs(z) >= 1e-4
    if (any(away)) deriv[away] <- exp(a) * (exp(z[away]) * (z[away] - 1) + 1) / b^2
    return(list(logMean = log(mn), gradient = cbind(mn, deriv)))
  } else if (identical(model, "duane")) {
    log_mean <- (1 - coefs[2L]) * log_t - log(coefs[1L])
    grad <- cbind(-1 / coefs[1L], -log_t)
  } else {
    log_mean <- log(coefs[1L]) + coefs[2L] * log_t
    grad <- cbind(1 / coefs[1L], log_t)
  }
  list(logMean = log_mean, gradient = exp(log_mean) * grad)
}

.sare_mission_prediction <- function(rec, times, duration, level, direction) {
  if (!is.finite(duration) || duration <= 0) {
    stop("Mission duration must be strictly positive.", call. = FALSE)
  }
  end_t <- times + duration
  if (any(!is.finite(end_t) | end_t <= times)) {
    stop("The mission endpoints cannot be represented at these times. Adjust the duration or prediction range.", call. = FALSE)
  }
  if (identical(rec$model, "piecewise")) {
    bps <- .sare_breakpoints(rec)
    slopes <- rec$native$betas$log_times[, "Est."]
    for (i in seq_along(slopes)) {
      fr <- if (i == 1L) 0 else bps[i - 1L]
      to <- if (i > length(bps)) Inf else bps[i]
      if (slopes[i] <= 0 && any(times < to & end_t > fr)) {
        stop("Mission reliability requires a positive event rate throughout each mission. Choose another model or prediction range.", call. = FALSE)
      }
    }
  }

  start_m <- .sare_cumulative_gradient(rec, times)
  end_m   <- .sare_cumulative_gradient(rec, end_t)
  inc <- exp(start_m$logMean) * expm1(end_m$logMean - start_m$logMean)
  if (any(!is.finite(inc) | inc <= 0)) {
    stop("The model cannot provide finite positive expected event counts over these missions. Adjust the duration or prediction range.", call. = FALSE)
  }

  lower <- upper <- rep(NA_real_, length(times))
  if (isTRUE(rec$inferenceAvailable)) {
    grad <- (end_m$gradient - start_m$gradient) / inc
    v <- rowSums((grad %*% rec$covariance) * grad)
    hw <- .sare_critical(level, rec$df, direction) * sqrt(pmax(v, 0))
    lower <- exp(-exp(log(inc) + hw))
    upper <- exp(-exp(log(inc) - hw))
  }
  if (identical(direction, "lower")) upper[] <- NA_real_
  if (identical(direction, "upper")) lower[] <- NA_real_

  data.frame(
    time     = as.numeric(times),
    estimate = as.numeric(exp(-inc)),
    lower    = as.numeric(lower),
    upper    = as.numeric(upper),
    subgroup = rep(rec$label, length(times)),
    forecast = end_t > max(rec$time),
    stringsAsFactors = FALSE
  )
}

.sare_predict_values <- function(rec, times, measure, level, direction, mission_duration = 1) {
  if (identical(measure, "missionReliability")) {
    return(.sare_mission_prediction(rec, times, mission_duration, level, direction))
  }
  if (measure %in% c("survivalProbability", "failureProbability")) {
    mean_dir <- if (identical(measure, "survivalProbability")) {
      switch(direction, "twoSided" = "twoSided", "lower" = "upper", "upper" = "lower")
    } else {
      direction
    }
    pred <- .sare_predict_values(rec, times, "cumulativeEvents", level, mean_dir, mission_duration)
    if (identical(measure, "survivalProbability")) {
      est <- exp(-pred$estimate)
      lo  <- exp(-pred$upper)
      hi  <- exp(-pred$lower)
    } else {
      est <- -expm1(-pred$estimate)
      lo  <- -expm1(-pred$lower)
      hi  <- -expm1(-pred$upper)
    }
    pred$estimate <- est; pred$lower <- lo; pred$upper <- hi
    return(pred)
  }

  native <- rec$native
  native_lvl <- if (identical(direction, "twoSided")) level else abs(2 * level - 1)
  pkg_lvl <- if (native_lvl == 0) level else native_lvl

  pred_raw <- withCallingHandlers({
    if (identical(rec$model, "duane")) {
      ReliaGrowR::predict_duane(native, times, conf_level = pkg_lvl)
    } else if (identical(rec$model, "piecewise")) {
      ReliaGrowR::predict_rga(native, times, conf_level = pkg_lvl)
    } else {
      ReliaGrowR::predict_nhpp(native, times / rec$scale, conf_level = pkg_lvl)
    }
  }, warning = function(w) {
    if (grepl("Hindcasting is allowed", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })

  if (identical(rec$model, "duane")) {
    mn <- times / pred_raw$mtbf
    lo <- times / pred_raw$upper_bounds
    hi <- times / pred_raw$lower_bounds
  } else {
    mn <- pred_raw[[if (identical(rec$model, "piecewise")) "cum_failures" else "cum_events"]]
    lo <- pred_raw$lower_bounds
    hi <- pred_raw$upper_bounds
  }

  if (identical(measure, "cumulativeEvents")) {
    est <- mn
  } else if (identical(measure, "cumulativeMeanTimeBetweenEvents")) {
    est <- times / mn
    new_lo <- times / hi
    hi <- times / lo
    lo <- new_lo
  } else {
    coefs <- rec$estimates
    if (identical(rec$model, "logLinear")) {
      intens <- exp(coefs[1L] + coefs[2L] * times)
      grad   <- cbind(1, times)
    } else if (identical(rec$model, "piecewise")) {
      slopes <- native$betas$log_times[, "Est."]
      seg    <- findInterval(log(times), log(.sare_breakpoints(rec))) + 1L
      intens <- mn * slopes[seg] / times
      grad   <- NULL
    } else if (identical(rec$model, "duane")) {
      intens <- mn * (1 - coefs[2L]) / times
      grad   <- cbind(-1 / coefs[1L], -1 / (1 - coefs[2L]) - log(times))
    } else {
      intens <- mn * coefs[2L] / times
      grad   <- cbind(1 / coefs[1L], 1 / coefs[2L] + log(times))
    }
    est <- if (identical(measure, "eventIntensity")) intens else 1 / intens
    lo <- hi <- rep(NA_real_, length(times))
    if (!is.null(grad) && isTRUE(rec$inferenceAvailable)) {
      v  <- rowSums((grad %*% rec$covariance) * grad)
      hw <- abs(.sare_critical(level, rec$df, direction)) * sqrt(pmax(v, 0))
      lo <- exp(log(est) - hw)
      hi <- exp(log(est) + hw)
    }
  }

  if (native_lvl == 0) lo <- hi <- est
  if (!identical(direction, "twoSided") && level < 0.5) {
    tmp <- hi; hi <- lo; lo <- tmp
  }
  if (!isTRUE(rec$inferenceAvailable) ||
      (identical(rec$model, "piecewise") && measure %in% c("eventIntensity", "instantaneousMeanTimeBetweenEvents"))) {
    lo <- hi <- rep(NA_real_, length(times))
  }
  if (identical(direction, "lower")) hi[] <- NA_real_
  if (identical(direction, "upper")) lo[] <- NA_real_
  if (any(!is.finite(est) | est <= 0)) {
    stop("The model cannot provide finite positive predictions at these times. Reduce the prediction range or choose another model.", call. = FALSE)
  }

  data.frame(
    time     = as.numeric(times),
    estimate = as.numeric(est),
    lower    = as.numeric(lo),
    upper    = as.numeric(hi),
    subgroup = rep(rec$label, length(times)),
    forecast = times > max(rec$time),
    stringsAsFactors = FALSE
  )
}

.sare_eval_times <- function(rec, grid, intervals, t_from, t_step, t_to, t_pct, t_vals,
                             round_times, x_transform, for_plot = FALSE) {
  msg <- "Prediction times must be positive finite numbers. Enter numbers separated by commas."
  if (identical(grid, "customAbsolute")) {
    times <- sort(unique(.surv_parse_positive_numbers(t_vals, msg, max(rec$time) * c(0.25, 0.5, 0.75))))
  } else if (identical(grid, "customRelative")) {
    pcts <- .surv_parse_positive_numbers(t_pct, "Enter positive percentages of maximum follow-up, separated by commas.")
    if (length(pcts) == 0L) stop("Enter positive percentages of maximum follow-up, separated by commas.", call. = FALSE)
    times <- sort(unique(max(rec$time) * pcts / 100))
  } else if (identical(grid, "quantiles")) {
    if (intervals > 10000L) stop("Specify no more than 10,001 prediction times.", call. = FALSE)
    times <- seq(min(rec$time), max(rec$time), length.out = as.integer(intervals) + 1L)
  } else {
    from_v <- .surv_parse_positive_numbers(t_from, msg, min(rec$time))
    to_v   <- .surv_parse_positive_numbers(t_to, msg, max(rec$time))
    if (length(from_v) != 1L || length(to_v) != 1L || from_v > to_v) {
      stop("From and To must each contain one positive time, with From less than or equal to To.", call. = FALSE)
    }
    step_v <- .surv_parse_positive_numbers(
      t_step,
      "Step must contain one positive finite number.",
      if (from_v == to_v) from_v else (to_v - from_v) / 10
    )
    if (length(step_v) != 1L || (to_v - from_v) / step_v > 10000) {
      stop("Specify one positive step producing no more than 10,001 prediction times.", call. = FALSE)
    }
    times <- seq(from_v, to_v, by = step_v)
  }

  if (!isTRUE(for_plot) && grid %in% c("quantiles", "sequence") && isTRUE(round_times)) {
    times <- unique(round(times))
    if (any(times <= 0)) {
      stop("Rounding produces a non-positive evaluation time. Disable Round time table values to retain the original times.", call. = FALSE)
    }
  }
  if (length(times) > 10001L) stop("Specify no more than 10,001 prediction times.", call. = FALSE)

  if (isTRUE(for_plot) && length(times) > 1L) {
    tr <- range(times)
    dense <- if (identical(x_transform, "log")) {
      exp(seq(log(tr[1L]), log(tr[2L]), length.out = 200L))
    } else {
      seq(tr[1L], tr[2L], length.out = 200L)
    }
    times <- sort(unique(c(times, dense, .sare_breakpoints(rec))))
    times <- times[times >= tr[1L] & times <= tr[2L]]
  }
  unique(as.numeric(times))
}

#' Cached per-(subgroup, measure) prediction step — looped OUTSIDE the step!
.sare_predict_one_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    rec, measure, for_plot, grid, intervals, t_from, t_step, t_to, t_pct, t_vals,
    round_times, x_transform, ci_level, ci_direction, mission_duration) {
  .surv_with_null_pdf({
    tryCatch({
      ts <- .sare_eval_times(rec, grid, intervals, t_from, t_step, t_to, t_pct, t_vals,
                             round_times, x_transform, for_plot = for_plot)
      .sare_predict_values(rec, ts, measure, ci_level, ci_direction, mission_duration)
    }, error = function(e) list(error = conditionMessage(e)))
  })
}

.sare_coef_labels <- function(rec) {
  lbls <- names(rec$estimates)
  if (!identical(rec$model, "piecewise")) return(lbls)
  lbls[lbls == "(Intercept)"] <- "Intercept"
  lbls[lbls == "log_times"]   <- "Slope (segment 1)"
  chgs <- grep("^U[0-9]+\\.log_times$", lbls)
  if (length(chgs) > 0L) {
    lbls[chgs] <- sprintf("Slope change (change point %s)", sub("^U([0-9]+)\\.log_times$", "\\1", lbls[chgs]))
  }
  pts <- grep("^psi[0-9]+\\.log_times$", lbls)
  if (length(pts) > 0L) {
    lbls[pts] <- sprintf("Change point %s (log time)", sub("^psi([0-9]+)\\.log_times$", "\\1", lbls[pts]))
  }
  lbls
}

.sare_equation_strings <- function(rec, decimals) {
  fmt <- function(v) vapply(v, .surv_equation_number, character(1L), decimals = decimals)
  ests <- fmt(rec$estimates)
  switch(
    rec$model,
    "duane"     = paste0("t / M(t) = ", ests[1L], " * t^(", ests[2L], ")"),
    "crowAmsaa" = paste0("M(t) = ", ests[1L], " * t^(", ests[2L], ")"),
    "logLinear" = paste0("m(t) = exp(", ests[1L], " + (", ests[2L], ") * t)"),
    "piecewise" = {
      slopes <- rec$native$betas$log_times[, "Est."]
      scales <- rec$native$lambdas[, "Est."]
      bps <- .sare_breakpoints(rec)
      vapply(seq_along(slopes), function(i) {
        sprintf("Segment %d: M(t) = %s * t^(%s); %s < t <= %s",
                i, fmt(scales[i]), fmt(slopes[i]),
                if (i == 1L) "0" else fmt(bps[i - 1L]),
                if (i > length(bps)) "Inf" else fmt(bps[i]))
      }, character(1L))
    }
  )
}

#' Recurrent Event Analysis (ReliaGrowR Duane, Crow-AMSAA, Log-Linear NHPP, Piecewise NHPP,
#' optional Non-Parametric MCF, Predictions, Diagnostics, Probability Plot, and Column Exports).
#' @export
RecurrentEventAnalysis <- jaspNg::jasp_analysis(
  "RecurrentEventAnalysis",
  options    = RecurrentEventAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  time_col  <- opts$time
  count_col <- opts$event_count; if (!is.null(count_col) && !nzchar(count_col)) count_col <- NULL
  subgroups <- as.character(opts$subgroup %||% character(0)); subgroups <- subgroups[nzchar(subgroups)]
  unit_col  <- opts$mcf_unit_id; if (!is.null(unit_col) && !nzchar(unit_col)) unit_col <- NULL

  ready <- !is.null(time_col) && nzchar(time_col)
  has_sg <- length(subgroups) > 0L

  sum_cols <- c(
    if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
    list(
      jaspNg::jasp_col("logLik", "Log Lik.", "number"),
      jaspNg::jasp_col("df",     "df",       "int"),
      jaspNg::jasp_col("aic",    "AIC",      "number"),
      jaspNg::jasp_col("bic",    "BIC",      "number")
    )
  )

  if (!ready) {
    if (isTRUE(opts$model_summary)) {
      report$table("summary_table", "Model Summary", columns = sum_cols, rows = list())
    }
    return(report)
  }

  used_cols <- unique(c(time_col, count_col, subgroups, unit_col))
  used_cols <- used_cols[!is.na(used_cols) & nzchar(used_cols)]
  view <- data$select(used_cols)

  fit_bundle <- .sare_fit_all_step(
    view              = view,
    time_col          = time_col,
    count_col         = count_col %||% "",
    subgroup_cols     = subgroups,
    time_type         = opts$time_type,
    model             = opts$model,
    estimation_method = opts$estimation_method,
    use_breaks        = isTRUE(opts$piecewise_starting_breakpoints),
    breaks_text       = opts$piecewise_starting_breakpoints_values,
    set_seed          = isTRUE(opts$set_seed),
    seed              = opts$seed
  )

  all_fits   <- fit_bundle$fits
  valid_fits <- Filter(function(f) is.null(f$error), all_fits)
  fit_issues <- any(vapply(all_fits, function(f) length(c(f$error, f$warnings)) > 0L, logical(1L)))
  method     <- fit_bundle$method

  # 1. Data Summary Table
  if (isTRUE(opts$data_summary)) {
    ds_cols <- c(
      if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
      list(
        jaspNg::jasp_col("intervals",                       "Intervals",                           "int"),
        jaspNg::jasp_col("events",                          "Events",                              "int"),
        jaspNg::jasp_col("time",                            "Follow-up Time",                      "number"),
        jaspNg::jasp_col("cumulativeMeanTimeBetweenEvents", "Cumulative Mean Time Between Events", "number")
      )
    )
    ds_rows <- lapply(all_fits, function(f) {
      ev_tot <- sum(f$raw_counts)
      fu_t   <- if (identical(opts$time_type, "interval")) sum(f$raw_time) else max(f$raw_time)
      row <- list(
        intervals                       = as.integer(length(f$rows)),
        events                          = as.integer(round(ev_tot)),
        time                            = as.numeric(fu_t),
        cumulativeMeanTimeBetweenEvents = as.numeric(fu_t / ev_tot)
      )
      if (has_sg) row <- c(list(subgroup = f$label), row)
      row
    })
    report$table("data_summary_table", "Data Summary", columns = ds_cols, rows = ds_rows)
  }

  # 2. Model Summary Table
  if (isTRUE(opts$model_summary) || fit_issues) {
    s_rows <- lapply(all_fits, function(f) {
      if (!is.null(f$error)) {
        row <- list(logLik = NA_real_, df = NA_integer_, aic = NA_real_, bic = NA_real_)
      } else {
        row <- list(
          logLik = f$summaryStats$logLik,
          df     = as.integer(f$summaryStats$df),
          aic    = f$summaryStats$aic,
          bic    = f$summaryStats$bic
        )
      }
      if (has_sg) row <- c(list(subgroup = f$label), row)
      row
    })
    s_notes <- character(0)
    if (identical(method, "LS")) {
      s_notes <- c(s_notes, "Log-likelihood, AIC and BIC refer to log-scale regression of cumulative quantities and cannot be compared with grouped-count maximum-likelihood values.")
    }
    for (f in all_fits) {
      for (m in unique(c(f$error, f$warnings))) {
        s_notes <- c(s_notes, if (has_sg) sprintf("%s: %s", f$label, m) else m)
      }
    }
    report$table("summary_table", "Model Summary", columns = sum_cols, rows = s_rows, footnotes = s_notes)
  }

  # 3. Coefficients Summary Table
  ci_dir <- opts$confidence_interval_bounds
  if (isTRUE(opts$coefficients)) {
    coef_cols <- c(
      if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
      list(
        jaspNg::jasp_col("parameter", "",               "string"),
        jaspNg::jasp_col("estimate",  "Estimate",       "number"),
        jaspNg::jasp_col("se",        "Standard Error", "number")
      ),
      if (isTRUE(opts$coefficients_confidence_intervals)) {
        .surv_bound_cols(opts$coefficients_confidence_intervals_level, ci_dir)
      }
    )
    coef_rows <- list()
    for (f in valid_fits) {
      ests <- f$estimates
      pos  <- f$positive
      se   <- if (isTRUE(f$inferenceAvailable)) sqrt(diag(f$covariance)) else rep(NA_real_, length(ests))
      hw   <- .sare_critical(opts$coefficients_confidence_intervals_level, f$df, ci_dir) * se
      lo   <- ests - hw
      hi   <- ests + hw
      lo[pos] <- exp(log(ests[pos]) - hw[pos] / ests[pos])
      hi[pos] <- exp(log(ests[pos]) + hw[pos] / ests[pos])
      if (identical(ci_dir, "lower")) hi[] <- NA_real_
      if (identical(ci_dir, "upper")) lo[] <- NA_real_
      lbls <- .sare_coef_labels(f)
      for (k in seq_along(ests)) {
        r <- list(parameter = lbls[k], estimate = as.numeric(ests[k]), se = as.numeric(se[k]))
        if (isTRUE(opts$coefficients_confidence_intervals)) {
          if (!identical(ci_dir, "upper")) r$lower <- as.numeric(lo[k])
          if (!identical(ci_dir, "lower")) r$upper <- as.numeric(hi[k])
        }
        if (has_sg) r <- c(list(subgroup = if (k == 1L) f$label else ""), r)
        coef_rows[[length(coef_rows) + 1L]] <- r
      }
    }
    c_notes <- c(
      if (identical(opts$model, "piecewise")) "Coefficients describe the segmented regression of log cumulative events on log time. Change-point coefficients are reported as log times.",
      if (identical(method, "MLE")) "Confidence intervals are based on normal approximation."
      else "Standard errors and confidence intervals use native regression approximations that do not account for dependence between cumulative observations."
    )
    report$table("coefficients_table", "Coefficients Summary", columns = coef_cols, rows = coef_rows, footnotes = c_notes)
  }

  # 4. Coefficients Covariance Matrix
  if (isTRUE(opts$coefficients_covariance_matrix) && length(valid_fits) > 0L) {
    cov_children <- lapply(seq_along(valid_fits), function(i) {
      f <- valid_fits[[i]]
      p_lbls <- .sare_coef_labels(f)
      c_cols <- c(
        list(jaspNg::jasp_col("parameter", "", "string")),
        lapply(seq_along(p_lbls), function(j) jaspNg::jasp_col(paste0("p", j), p_lbls[j], "number"))
      )
      c_rows <- if (isTRUE(f$inferenceAvailable)) {
        lapply(seq_along(p_lbls), function(r_i) {
          row <- list(parameter = p_lbls[r_i])
          for (c_j in seq_along(p_lbls)) row[[paste0("p", c_j)]] <- as.numeric(f$covariance[r_i, c_j])
          row
        })
      } else {
        list()
      }
      c_notes <- if (!isTRUE(f$inferenceAvailable)) {
        c("A reliable covariance matrix is unavailable.")
      } else {
        c("The covariance matrix uses the same reported parameter scale as the coefficient estimates.")
      }
      t_title <- if (length(valid_fits) == 1L) "Coefficients Covariance Matrix" else f$label
      c_rep <- jaspNg::jasp_report()
      c_rep$table(id = paste0("covariance_", i), title = t_title, columns = c_cols, rows = c_rows, footnotes = c_notes)
      c_rep$to_document()$nodes[[1L]]
    })
    if (length(cov_children) == 1L) {
      f1 <- valid_fits[[1L]]
      p_lbls <- .sare_coef_labels(f1)
      c_cols <- c(
        list(jaspNg::jasp_col("parameter", "", "string")),
        lapply(seq_along(p_lbls), function(j) jaspNg::jasp_col(paste0("p", j), p_lbls[j], "number"))
      )
      c_rows <- if (isTRUE(f1$inferenceAvailable)) {
        lapply(seq_along(p_lbls), function(r_i) {
          row <- list(parameter = p_lbls[r_i])
          for (c_j in seq_along(p_lbls)) row[[paste0("p", c_j)]] <- as.numeric(f1$covariance[r_i, c_j])
          row
        })
      } else {
        list()
      }
      report$table("covariance_matrix", "Coefficients Covariance Matrix", columns = c_cols, rows = c_rows,
                   footnotes = c("The covariance matrix uses the same reported parameter scale as the coefficient estimates."))
    } else {
      report$section("covariance_matrices", "Coefficients Covariance Matrix", children = cov_children)
    }
  }

  # 5. Piecewise Segment Estimates & Change Points
  if (identical(opts$model, "piecewise") && length(valid_fits) > 0L) {
    if (isTRUE(opts$piecewise_segment_estimates)) {
      seg_cols <- c(
        if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
        list(
          jaspNg::jasp_col("segment",    "Segment",        "int"),
          jaspNg::jasp_col("slope",      "Estimate",       "number", overtitle = "Slope (\u03b2)"),
          jaspNg::jasp_col("slopeSe",    "Standard Error", "number", overtitle = "Slope (\u03b2)"),
          jaspNg::jasp_col("growthRate", "Growth Rate",    "number"),
          jaspNg::jasp_col("scale",      "Scale (\u03bb)", "number")
        )
      )
      seg_rows <- list()
      for (f in valid_fits) {
        slopes <- as.numeric(f$native$betas$log_times[, "Est."])
        ses    <- if (isTRUE(f$inferenceAvailable)) as.numeric(f$native$betas_se) else rep(NA_real_, length(slopes))
        grs    <- as.numeric(f$native$growth_rate)
        lams   <- as.numeric(f$native$lambdas[, "Est."])
        for (k in seq_along(slopes)) {
          r <- list(segment = as.integer(k), slope = slopes[k], slopeSe = ses[k], growthRate = grs[k], scale = lams[k])
          if (has_sg) r <- c(list(subgroup = if (k == 1L) f$label else ""), r)
          seg_rows[[length(seg_rows) + 1L]] <- r
        }
      }
      report$table("segment_estimates_table", "Segment Estimates", columns = seg_cols, rows = seg_rows)
    }

    if (isTRUE(opts$piecewise_change_points)) {
      cp_cols <- c(
        if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
        list(
          jaspNg::jasp_col("changePoint", "Change Point",                "int"),
          jaspNg::jasp_col("time",        "Time",                        "number"),
          jaspNg::jasp_col("logTimeSe",   "Standard Error (Log Time)",   "number")
        )
      )
      cp_rows <- list()
      for (f in valid_fits) {
        bps <- .sare_breakpoints(f)
        ses <- if (isTRUE(f$inferenceAvailable)) as.numeric(f$native$model$psi[, "St.Err"]) else rep(NA_real_, length(bps))
        for (k in seq_along(bps)) {
          r <- list(changePoint = as.integer(k), time = bps[k], logTimeSe = ses[k])
          if (has_sg) r <- c(list(subgroup = if (k == 1L) f$label else ""), r)
          cp_rows[[length(cp_rows) + 1L]] <- r
        }
      }
      report$table("change_points_table", "Change Points", columns = cp_cols, rows = cp_rows)
    }
  }

  # 6. Fitted Model Equations
  if (isTRUE(opts$fitted_model_equation) && length(valid_fits) > 0L) {
    eq_cols <- c(
      if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
      list(
        jaspNg::jasp_col("model",    "Model",    "string"),
        jaspNg::jasp_col("equation", "Equation", "string")
      )
    )
    eq_rows <- list()
    for (f in valid_fits) {
      eqs <- .sare_equation_strings(f, opts$fitted_model_equation_decimals)
      for (k in seq_along(eqs)) {
        r <- list(model = if (k == 1L) .sare_model_label(f$model) else "", equation = eqs[k])
        if (has_sg) r <- c(list(subgroup = if (k == 1L) f$label else ""), r)
        eq_rows[[length(eq_rows) + 1L]] <- r
      }
    }
    report$table(
      id        = "model_equations_table",
      title     = "Fitted Model Equations",
      columns   = eq_cols,
      rows      = eq_rows,
      footnotes = c("M(t) is expected cumulative events, m(t) is instantaneous event intensity, and t / M(t) is cumulative mean time between events.")
    )
  }

  # 7. Optional Non-Parametric Mean Cumulative Function (`ReliaGrowR::mcf`)
  if (isTRUE(opts$show_mcf)) {
    mcf_res <- tryCatch(
      .sare_mcf_step(
        view          = view,
        time_col      = time_col,
        count_col     = count_col %||% "",
        unit_id_col   = unit_col %||% "",
        subgroup_cols = subgroups,
        time_type     = opts$time_type,
        conf_level    = opts$predictions_display_confidence_intervals_level
      ),
      error = function(e) e
    )
    if (inherits(mcf_res, "error")) {
      report$callout("mcf_error", sprintf("Non-parametric MCF failed: %s", conditionMessage(mcf_res)), level = "warning")
    } else if (!is.null(mcf_res$df) && nrow(mcf_res$df) > 0L) {
      mcf_cols <- c(
        if (isTRUE(mcf_res$has_subgroups)) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
        list(
          jaspNg::jasp_col("time",  "Time",  "number"),
          jaspNg::jasp_col("mcf",   "MCF",   "number"),
          jaspNg::jasp_col("lower", "Lower", "number", overtitle = .surv_bound_title(opts$predictions_display_confidence_intervals_level, "twoSided")),
          jaspNg::jasp_col("upper", "Upper", "number", overtitle = .surv_bound_title(opts$predictions_display_confidence_intervals_level, "twoSided"))
        )
      )
      mcf_df_tbl <- if (isTRUE(mcf_res$has_subgroups)) mcf_res$df else mcf_res$df[, c("time", "mcf", "lower", "upper"), drop = FALSE]
      report$table("mcf_table", "Non-Parametric Mean Cumulative Function (MCF)", columns = mcf_cols, rows = .surv_df_to_rows(mcf_df_tbl))
      sp_mcf <- .surv_plot_mcf(
        time          = mcf_res$df$time,
        mcf           = mcf_res$df$mcf,
        lower         = mcf_res$df$lower,
        upper         = mcf_res$df$upper,
        group         = if (isTRUE(mcf_res$has_subgroups)) mcf_res$df$subgroup else NULL,
        group_order   = mcf_res$group_order,
        color_palette = opts$color_palette,
        legend_pos    = opts$plot_legend,
        width         = max(440L, as.integer(opts$plot_width)),
        height        = max(320L, as.integer(opts$plot_height))
      )
      if (!is.null(sp_mcf)) {
        report$plot("mcf_plot", "Mean Cumulative Function (MCF) Plot", sp_mcf)
      }
    }
  }

  # 8. Predictions (Plots & Tables) — looped outside per (measure, subgroup)!
  measure_flags <- c(
    missionReliability                 = isTRUE(opts$predictions_outcome_mission_reliability),
    survivalProbability                = isTRUE(opts$predictions_outcome_survival_probability),
    failureProbability                 = isTRUE(opts$predictions_outcome_failure_probability),
    cumulativeEvents                   = isTRUE(opts$predictions_outcome_cumulative_events),
    eventIntensity                     = isTRUE(opts$predictions_outcome_event_intensity),
    cumulativeMeanTimeBetweenEvents    = isTRUE(opts$predictions_outcome_cumulative_mean_time_between_events),
    instantaneousMeanTimeBetweenEvents = isTRUE(opts$predictions_outcome_instantaneous_mean_time_between_events)
  )
  sel_measures <- names(measure_flags)[measure_flags]

  if (length(sel_measures) > 0L && length(valid_fits) > 0L &&
      (isTRUE(opts$predictions_output_plot) || isTRUE(opts$predictions_output_table))) {
    preds_plot  <- list()
    preds_table <- list()
    for (m in sel_measures) {
      if (isTRUE(opts$predictions_output_plot)) {
        preds_plot[[m]] <- lapply(valid_fits, function(f) {
          .sare_predict_one_step(
            rec              = f,
            measure          = m,
            for_plot         = TRUE,
            grid             = opts$predictions_time_grid,
            intervals        = opts$predictions_time_intervals,
            t_from           = opts$predictions_time_from,
            t_step           = opts$predictions_time_step,
            t_to             = opts$predictions_time_to,
            t_pct            = opts$predictions_time_percentages,
            t_vals           = opts$predictions_time_values,
            round_times      = FALSE,
            x_transform      = opts$predictions_x_axis_transformation,
            ci_level         = opts$predictions_display_confidence_intervals_level,
            ci_direction     = ci_dir,
            mission_duration = opts$predictions_mission_duration
          )
        })
      }
      if (isTRUE(opts$predictions_output_table)) {
        preds_table[[m]] <- lapply(valid_fits, function(f) {
          .sare_predict_one_step(
            rec              = f,
            measure          = m,
            for_plot         = FALSE,
            grid             = opts$predictions_time_grid,
            intervals        = opts$predictions_time_intervals,
            t_from           = opts$predictions_time_from,
            t_step           = opts$predictions_time_step,
            t_to             = opts$predictions_time_to,
            t_pct            = opts$predictions_time_percentages,
            t_vals           = opts$predictions_time_values,
            round_times      = isTRUE(opts$predictions_round_time_table_values),
            x_transform      = opts$predictions_x_axis_transformation,
            ci_level         = opts$predictions_display_confidence_intervals_level,
            ci_direction     = ci_dir,
            mission_duration = opts$predictions_mission_duration
          )
        })
      }
    }

    # 8a. Prediction Plots
    if (isTRUE(opts$predictions_output_plot)) {
      merge_sg <- isTRUE(opts$predictions_merge_series_across_subgroups) && has_sg && length(valid_fits) > 1L
      grp_indices <- if (merge_sg) list(seq_along(valid_fits)) else as.list(seq_along(valid_fits))

      for (m in sel_measures) {
        m_lbl <- .sare_measure_label(m)
        is_prob <- m %in% c("survivalProbability", "failureProbability", "missionReliability")
        x_lbl <- if (identical(m, "missionReliability")) "Mission start time" else "Time"
        p_children <- list()

        for (g_i in seq_along(grp_indices)) {
          idxs <- grp_indices[[g_i]]
          sub_fits  <- valid_fits[idxs]
          sub_preds <- preds_plot[[m]][idxs]
          errs <- Filter(function(x) is.list(x) && !is.data.frame(x) && !is.null(x$error), sub_preds)
          if (length(errs) > 0L) {
            c_rep <- jaspNg::jasp_report()
            c_rep$callout(paste0("pred_plot_err_", m, "_", g_i),
                          paste(vapply(errs, `[[`, character(1L), "error"), collapse = "\n"),
                          level = "warning")
            p_children[[length(p_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
            next
          }
          df_p <- do.call(rbind, sub_preds)
          sg_order <- vapply(sub_fits, `[[`, character(1L), "label")

          obs_df <- NULL
          if (isTRUE(opts$predictions_display_observed_data) &&
              m %in% c("cumulativeEvents", "cumulativeMeanTimeBetweenEvents")) {
            obs_df <- do.call(rbind, lapply(sub_fits, function(f) {
              d <- data.frame(
                time     = f$time,
                estimate = if (identical(m, "cumulativeEvents")) f$cumulativeCounts else f$time / f$cumulativeCounts,
                subgroup = rep(f$label, length(f$time)),
                stringsAsFactors = FALSE
              )
              d[["_row_id"]] <- f$row_ids
              d
            }))
          }

          bps <- unlist(lapply(sub_fits, .sare_breakpoints), use.names = FALSE)
          fc_df <- NULL
          if (any(df_p$forecast)) {
            fc_df <- do.call(rbind, lapply(sub_fits, function(f) {
              data.frame(
                time     = max(f$time) - if (identical(m, "missionReliability")) opts$predictions_mission_duration else 0,
                subgroup = f$label,
                stringsAsFactors = FALSE
              )
            }))
            if (identical(m, "missionReliability")) {
              fc_df <- fc_df[fc_df$time >= min(df_p$time) & fc_df$time <= max(df_p$time), , drop = FALSE]
            }
          }

          sp <- tryCatch(
            .surv_plot_recurrent_prediction(
              data           = df_p,
              subgroup_order = sg_order,
              x_label        = x_lbl,
              y_label        = m_lbl,
              show_ci        = isTRUE(opts$predictions_display_confidence_intervals),
              ci_direction   = ci_dir,
              observed_df    = obs_df,
              breakpoints    = bps,
              forecast_times = fc_df,
              x_scale_type   = opts$predictions_x_axis_transformation,
              y_scale_type   = opts$predictions_y_axis_scale,
              is_probability = is_prob,
              color_palette  = opts$color_palette,
              legend_pos     = opts$plot_legend,
              width          = max(460L, as.integer(opts$plot_width)),
              height         = max(320L, as.integer(opts$plot_height))
            ),
            error = function(e) e
          )
          p_title <- if (has_sg && length(idxs) == 1L) sprintf("%s — %s", m_lbl, sub_fits[[1L]]$label) else m_lbl
          if (inherits(sp, "error")) {
            c_rep <- jaspNg::jasp_report()
            c_rep$callout(paste0("pred_plot_err_", m, "_", g_i), conditionMessage(sp), level = "warning")
            p_children[[length(p_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
          } else if (!is.null(sp)) {
            if (length(grp_indices) == 1L) {
              report$plot(id = paste0("pred_plot_", jaspNg::jasp_slug_id(m)), title = p_title, spec_or_chart = sp)
            } else {
              c_rep <- jaspNg::jasp_report()
              c_rep$plot(id = paste0("pred_plot_", jaspNg::jasp_slug_id(m), "_", g_i), title = sub_fits[[1L]]$label, spec_or_chart = sp)
              p_children[[length(p_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
            }
          }
        }
        if (length(grp_indices) > 1L && length(p_children) > 0L) {
          report$section(paste0("pred_plots_", jaspNg::jasp_slug_id(m)), m_lbl, children = p_children)
        }
      }
    }

    # 8b. Prediction Tables (Long or Wide; per measure or merged across measures)
    if (isTRUE(opts$predictions_output_table)) {
      table_groups <- if (isTRUE(opts$predictions_merge_tables_across_measures) && length(sel_measures) > 1L) {
        list(sel_measures)
      } else {
        as.list(sel_measures)
      }
      is_wide <- identical(opts$predictions_output_table_format, "wide")
      ci_on   <- isTRUE(opts$predictions_display_confidence_intervals)
      ci_lvl  <- opts$predictions_display_confidence_intervals_level
      ci_pct  <- format(round(100 * ci_lvl, 6), trim = TRUE, drop0trailing = TRUE)
      sg_labels <- vapply(valid_fits, `[[`, character(1L), "label")

      for (t_measures in table_groups) {
        merged_m <- length(t_measures) > 1L
        tbl_id   <- if (merged_m) "predictions_table" else paste0("pred_table_", jaspNg::jasp_slug_id(t_measures))
        tbl_ttl  <- if (merged_m) "Predictions" else .sare_measure_label(t_measures)

        errs <- character(0)
        any_fc <- FALSE
        m_dfs <- list()
        for (m in t_measures) {
          rows_m <- list()
          for (idx in seq_along(valid_fits)) {
            pr <- preds_table[[m]][[idx]]
            if (!is.data.frame(pr)) {
              errs <- c(errs, sprintf("%s: %s", valid_fits[[idx]]$label, pr$error %||% "Prediction failed."))
              next
            }
            any_fc <- any_fc || any(pr$forecast)
            pr$forecast <- NULL
            if (merged_m) {
              names(pr)[match(c("estimate", "lower", "upper"), names(pr))] <- paste0(m, "_", c("estimate", "lower", "upper"))
            }
            rows_m[[length(rows_m) + 1L]] <- pr
          }
          if (length(rows_m) > 0L) m_dfs[[m]] <- do.call(rbind, rows_m)
        }

        comb <- if (length(m_dfs) > 0L) {
          Reduce(function(x, y) merge(x, y, by = c("subgroup", "time"), all = TRUE, sort = FALSE), m_dfs)
        } else {
          NULL
        }

        t_cols <- if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")) else list()
        out_df <- NULL

        if (!is.null(comb) && nrow(comb) > 0L) {
          comb <- comb[order(match(comb$subgroup, sg_labels), comb$time), , drop = FALSE]
          if (!is_wide) {
            t_lbl <- if (identical(t_measures, "missionReliability")) "Mission Start Time" else "Time"
            t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col("time", t_lbl, "number")
            for (m in t_measures) {
              pfx <- if (merged_m) paste0(m, "_") else ""
              ov  <- .sare_measure_label(m)
              t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "estimate"), "Estimate", "number", overtitle = ov)
              if (ci_on) {
                if (!identical(ci_dir, "upper")) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "lower"), sprintf("Lower %s%%", ci_pct), "number", overtitle = ov)
                if (!identical(ci_dir, "lower")) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "upper"), sprintf("Upper %s%%", ci_pct), "number", overtitle = ov)
              }
            }
            keep_keys <- vapply(t_cols, `[[`, character(1L), "key")
            out_df <- comb[, intersect(keep_keys, names(comb)), drop = FALSE]
          } else {
            uniq_t <- sort(unique(comb$time))
            uniq_sg <- unique(comb$subgroup)
            out_df <- data.frame(subgroup = uniq_sg, stringsAsFactors = FALSE)
            for (m in t_measures) {
              pfx_in <- if (merged_m) paste0(m, "_") else ""
              for (ti in seq_along(uniq_t)) {
                ov <- sprintf("%s (Time: %s)", .sare_measure_label(m), format(uniq_t[ti], trim = TRUE))
                pfx_out <- paste0(pfx_in, "at", ti, "_")
                t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx_out, "estimate"), "Estimate", "number", overtitle = ov)
                if (ci_on) {
                  if (!identical(ci_dir, "upper")) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx_out, "lower"), sprintf("Lower %s%%", ci_pct), "number", overtitle = ov)
                  if (!identical(ci_dir, "lower")) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx_out, "upper"), sprintf("Upper %s%%", ci_pct), "number", overtitle = ov)
                }
                sub_t <- comb[comb$time == uniq_t[ti], , drop = FALSE]
                sel <- match(uniq_sg, sub_t$subgroup)
                out_df[[paste0(pfx_out, "estimate")]] <- sub_t[[paste0(pfx_in, "estimate")]][sel]
                if (ci_on) {
                  if (!identical(ci_dir, "upper")) out_df[[paste0(pfx_out, "lower")]] <- sub_t[[paste0(pfx_in, "lower")]][sel]
                  if (!identical(ci_dir, "lower")) out_df[[paste0(pfx_out, "upper")]] <- sub_t[[paste0(pfx_in, "upper")]][sel]
                }
              }
            }
            if (!has_sg) out_df$subgroup <- NULL
          }
        }

        notes <- errs
        if ("missionReliability" %in% t_measures) {
          notes <- c(notes, sprintf("Mission reliability is the probability of no events during a mission of duration %s starting at each listed time, assuming an NHPP.", format(opts$predictions_mission_duration, trim = TRUE)))
        }
        if (any(t_measures %in% c("survivalProbability", "failureProbability"))) {
          notes <- c(notes, "Probabilities assume an NHPP: survival is no events and failure is at least one event since time zero.")
        }
        if (identical(opts$model, "duane") && any(t_measures %in% c("survivalProbability", "failureProbability", "missionReliability"))) {
          notes <- c(notes, "Duane probabilities assume its fitted growth curve is the cumulative mean of an NHPP.")
        }
        if (ci_on && identical(method, "LS")) {
          notes <- c(notes, "Confidence intervals use native regression approximations that do not account for dependence between cumulative observations.")
        }
        if (ci_on && identical(opts$model, "piecewise") && any(t_measures %in% c("eventIntensity", "instantaneousMeanTimeBetweenEvents"))) {
          notes <- c(notes, "Confidence intervals for rate-based measures are unavailable for piecewise models.")
        }
        if (any_fc) {
          notes <- c(notes, "Predictions beyond observed follow-up extrapolate the fitted trend.")
        }

        report$table(id = tbl_id, title = tbl_ttl, columns = t_cols,
                     rows = if (!is.null(out_df)) .surv_df_to_rows(out_df) else list(),
                     footnotes = unique(notes))
      }
    }
  }

  # 9. Quantile residuals cache (shared across diagnostics, probability plot, and exports)
  need_q <- length(valid_fits) > 0L && (
    isTRUE(opts$probability_plot) ||
    isTRUE(opts$export_residuals_quantile) ||
    ((isTRUE(opts$residual_plot_residual_vs_time) ||
      isTRUE(opts$residual_plot_residual_vs_predicted) ||
      isTRUE(opts$residual_plot_residual_histogram)) &&
     identical(opts$residual_plot_residual_type, "quantile"))
  )
  q_list <- if (need_q) .sare_quantile_residuals_step(fit_bundle, isTRUE(opts$set_seed), opts$seed) else NULL

  # 10. Diagnostic Residual Plots
  want_r_time <- isTRUE(opts$residual_plot_residual_vs_time)
  want_r_pred <- isTRUE(opts$residual_plot_residual_vs_predicted)
  want_r_hist <- isTRUE(opts$residual_plot_residual_histogram)
  if (length(valid_fits) > 0L && (want_r_time || want_r_pred || want_r_hist)) {
    rtype <- opts$residual_plot_residual_type
    r_lbl <- .sare_residual_label(rtype)
    emit_diag_kind <- function(kind, sec_id, sec_title) {
      children <- list()
      for (i in seq_along(valid_fits)) {
        f <- valid_fits[[i]]
        rv <- tryCatch(.sare_residual_value(f, rtype, if (!is.null(q_list)) q_list[[i]] else NULL), error = function(e) e)
        if (inherits(rv, "error")) {
          c_rep <- jaspNg::jasp_report()
          c_rep$callout(paste0(sec_id, "_err_", i), conditionMessage(rv), level = "warning")
          children[[length(children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
          next
        }
        sp <- if (identical(kind, "histogram")) {
          .surv_plot_residuals_histogram(rv, x_label = r_lbl)
        } else if (identical(kind, "time")) {
          .surv_plot_residuals_scatter(f$time, rv, x_label = "Time", y_label = r_lbl, row_ids = f$row_ids)
        } else if (identical(rtype, "regression")) {
          x_v <- as.numeric(stats::fitted(f$native$model))
          x_l <- if (identical(f$model, "duane")) "Fitted Log Cumulative Mean Time Between Events" else "Fitted Log Cumulative Events"
          .surv_plot_residuals_scatter(x_v, rv, x_label = x_l, y_label = r_lbl, row_ids = f$row_ids)
        } else {
          .surv_plot_residuals_scatter(.sare_interval_mean(f), rv, x_label = "Fitted Interval Events", y_label = r_lbl, row_ids = f$row_ids)
        }
        if (!is.null(sp)) {
          if (length(valid_fits) == 1L) {
            ttl <- if (has_sg) sprintf("%s: %s", sec_title, f$label) else sec_title
            report$plot(id = sec_id, title = ttl, spec_or_chart = sp)
            return(invisible(NULL))
          }
          c_rep <- jaspNg::jasp_report()
          c_rep$plot(id = paste0(sec_id, "_", i), title = f$label, spec_or_chart = sp)
          children[[length(children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
        }
      }
      if (length(children) > 0L) {
        report$section(sec_id, sec_title, children = children)
      }
    }
    if (want_r_time) emit_diag_kind("time",      "residuals_vs_time",      "Residuals vs. Time")
    if (want_r_pred) emit_diag_kind("predicted", "residuals_vs_predicted", "Residuals vs. Predicted")
    if (want_r_hist) emit_diag_kind("histogram", "residual_histogram",     "Residual Histogram")
  }

  # 11. Probability Plot (Normal Q-Q or Uniform P-P of Dunn-Smyth quantile residuals)
  if (isTRUE(opts$probability_plot) && length(valid_fits) > 0L) {
    merge_p <- isTRUE(opts$probability_plot_merge_plots_across_subgroups) && has_sg && length(valid_fits) > 1L
    p_grps <- if (merge_p) list(seq_along(valid_fits)) else as.list(seq_along(valid_fits))
    is_norm <- identical(opts$probability_plot_canvas, "normal")
    tf <- if (is_norm) stats::qnorm else identity
    env_probs <- .surv_bound_probabilities(opts$probability_plot_reference_envelope_level, ci_dir)

    prob_children <- list()
    for (g_i in seq_along(p_grps)) {
      idxs <- p_grps[[g_i]]
      dfs <- list()
      errs <- character(0)
      for (idx in idxs) {
        qr <- q_list[[idx]]
        if (is.list(qr) && !is.null(qr$error)) {
          errs <- c(errs, sprintf("%s: %s", valid_fits[[idx]]$label, qr$error))
          next
        }
        r_vec <- as.numeric(qr)
        n_r <- length(r_vec)
        pos <- .surv_plotting_positions(seq_len(n_r), n_r, opts$probability_plot_plotting_position)
        lo_v <- if ("lower" %in% names(env_probs)) tf(stats::qbeta(env_probs[["lower"]], seq_len(n_r), n_r - seq_len(n_r) + 1)) else rep(NA_real_, n_r)
        hi_v <- if ("upper" %in% names(env_probs)) tf(stats::qbeta(env_probs[["upper"]], seq_len(n_r), n_r - seq_len(n_r) + 1)) else rep(NA_real_, n_r)
        dfs[[length(dfs) + 1L]] <- data.frame(
          theoretical = tf(pos),
          observed    = if (is_norm) sort(r_vec) else sort(stats::pnorm(r_vec)),
          lower       = as.numeric(lo_v),
          upper       = as.numeric(hi_v),
          subgroup    = rep(valid_fits[[idx]]$label, n_r),
          stringsAsFactors = FALSE
        )
      }
      if (length(dfs) == 0L) {
        if (length(errs) > 0L) {
          c_rep <- jaspNg::jasp_report()
          c_rep$callout(paste0("prob_plot_err_", g_i), paste(errs, collapse = "\n"), level = "warning")
          prob_children[[length(prob_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
        }
        next
      }
      p_df <- do.call(rbind, dfs)
      sg_ord <- vapply(valid_fits[idxs], `[[`, character(1L), "label")
      sp <- .surv_plot_probability(
        data                = p_df,
        subgroup_order      = sg_ord,
        canvas              = opts$probability_plot_canvas,
        show_points         = isTRUE(opts$probability_plot_empirical_points),
        show_coordinates    = isTRUE(opts$probability_plot_empirical_points_coordinates),
        show_reference_line = isTRUE(opts$probability_plot_reference_line),
        show_envelope       = isTRUE(opts$probability_plot_reference_envelope),
        ci_direction        = ci_dir,
        show_grid           = isTRUE(opts$probability_plot_grid),
        color_palette       = opts$probability_plot_color_palette,
        legend_pos          = opts$probability_plot_legend,
        width               = if (merge_p) 560L else 480L,
        height              = 380L
      )
      if (!is.null(sp)) {
        if (length(p_grps) == 1L) {
          ttl <- if (has_sg && length(idxs) == 1L) sprintf("Probability Plot: %s", valid_fits[[idxs[1L]]]$label) else "Probability Plot"
          report$plot(id = "probability_plot", title = ttl, spec_or_chart = sp)
        } else {
          c_rep <- jaspNg::jasp_report()
          c_rep$plot(id = paste0("probability_plot_", g_i), title = valid_fits[[idxs[1L]]]$label, spec_or_chart = sp)
          prob_children[[length(prob_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
        }
      }
    }
    if (length(p_grps) > 1L && length(prob_children) > 0L) {
      report$section("probability_plots", "Probability Plot", children = prob_children)
    }
  }

  # 12. Declarative Dataset Column Exports via `report$output_column(...)`
  exp_defs <- list(
    list(opt = "export_residuals_regression",          type = "regression", suffix = "RegressionResidual"),
    list(opt = "export_residuals_response",            type = "response",   suffix = "ResponseResidual"),
    list(opt = "export_residuals_pearson",             type = "pearson",    suffix = "PearsonResidual"),
    list(opt = "export_residuals_deviance",            type = "deviance",   suffix = "DevianceResidual"),
    list(opt = "export_residuals_quantile",            type = "quantile",   suffix = "QuantileResidual"),
    list(opt = "export_fitted_values_cumulative_events", type = "cumulative", suffix = "CumulativeEvents"),
    list(opt = "export_fitted_values_interval_events",   type = "interval",   suffix = "IntervalEvents")
  )
  selected_exp <- Filter(function(d) {
    isTRUE(opts[[d$opt]]) && (!identical(d$type, "regression") || identical(method, "LS"))
  }, exp_defs)

  if (length(selected_exp) > 0L && length(valid_fits) > 0L) {
    pfx <- trimws(as.character(opts$export_column_prefix %||% ""))
    if (!nzchar(pfx)) {
      jaspNg::jasp_validation_error("Enter a non-empty prefix for exported columns.")
    }
    exp_records <- list()
    exp_msgs    <- character(0)
    for (d in selected_exp) {
      vals <- rep(NA_real_, fit_bundle$n_rows)
      for (i in seq_along(valid_fits)) {
        f <- valid_fits[[i]]
        v <- tryCatch(
          switch(
            d$type,
            "cumulative" = .sare_fitted_cumulative_events(f),
            "interval"   = .sare_interval_mean(f),
            .sare_residual_value(f, d$type, if (!is.null(q_list)) q_list[[i]] else NULL)
          ),
          error = function(e) e
        )
        if (inherits(v, "error")) {
          exp_msgs <- c(exp_msgs, sprintf("%s, %s: %s", f$label, d$suffix, conditionMessage(v)))
          next
        }
        vals[f$rows] <- as.numeric(v)
      }
      exp_records[[length(exp_records) + 1L]] <- list(
        key         = d$suffix,
        name        = paste0(pfx, "_", d$suffix),
        values      = vals,
        type        = "scale",
        row_ids     = fit_bundle$row_ids,
        description = paste0("Recurrent Events: ", d$suffix)
      )
    }
    .surv_emit_output_columns(report, target_data = data, records = exp_records, messages = exp_msgs)
  }

  report
}
