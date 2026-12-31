# Semi-Parametric Survival Analysis (`SemiParametricSurvivalAnalysis`)
# Cox proportional hazards regression powered by `survival::coxph` and `survival::cox.zph`,
# supporting right & counting-process censoring, Breslow/Efron/exact ties, strata, weights,
# cluster robust SEs, gamma/gaussian/t frailty, offset, Schoenfeld PH diagnostics & plots,
# residual diagnostics, survival curves, and declarative `report$output_column()` exports.

#' Options schema for `SemiParametricSurvivalAnalysis`.
#' @export
SemiParametricSurvivalAnalysisOptions <- jaspNg::jasp_options(
  time_to_event                                            = jaspNg::opt_var(default = NULL),
  interval_start                                           = jaspNg::opt_var(default = NULL),
  interval_end                                             = jaspNg::opt_var(default = NULL),
  event_status                                             = jaspNg::opt_var(default = NULL),
  event_indicator                                          = jaspNg::opt_string(default = ""),
  covariates                                               = jaspNg::opt_vars(default = character(0)),
  factors                                                  = jaspNg::opt_vars(default = character(0)),
  weights                                                  = jaspNg::opt_var(default = NULL),
  offset                                                   = jaspNg::opt_var(default = NULL),
  censoring_type                                           = jaspNg::opt_enum(c("right", "counting"), default = "right"),
  censoring_summary                                        = jaspNg::opt_bool(default = FALSE),
  method                                                   = jaspNg::opt_enum(c("efron", "breslow", "exact"), default = "efron"),
  strata                                                   = jaspNg::opt_vars(default = character(0)),
  id                                                       = jaspNg::opt_var(default = NULL),
  cluster                                                  = jaspNg::opt_var(default = NULL),
  frailty                                                  = jaspNg::opt_var(default = NULL),
  frailty_distribution                                     = jaspNg::opt_enum(c("gamma", "gaussian", "t"), default = "gamma"),
  frailty_method                                           = jaspNg::opt_enum(c("em", "reml", "aic", "fixed"), default = "em"),
  frailty_method_t_df                                      = jaspNg::opt_number(default = 5, alias = "frailtyMethodTDf"),
  frailty_method_fixed                                     = jaspNg::opt_enum(c("theta", "df"), default = "theta"),
  frailty_method_fixed_theta                               = jaspNg::opt_number(default = 0),
  frailty_method_fixed_df                                  = jaspNg::opt_number(default = 0),
  model_terms                                              = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
  model_fit                                                = jaspNg::opt_bool(default = FALSE),
  tests_likelihood_ratio                                   = jaspNg::opt_bool(default = FALSE),
  tests_wald                                               = jaspNg::opt_bool(default = FALSE),
  tests_score                                              = jaspNg::opt_bool(default = FALSE),
  coefficient_estimate                                     = jaspNg::opt_bool(default = TRUE),
  vovk_sellke                                              = jaspNg::opt_bool(default = FALSE),
  coefficient_hazard_ratio_estimates                       = jaspNg::opt_bool(default = TRUE),
  coefficient_hazard_ratio_estimates_include_frailty       = jaspNg::opt_bool(default = FALSE),
  coefficients_confidence_intervals                        = jaspNg::opt_bool(default = TRUE),
  coefficients_confidence_intervals_level                  = jaspNg::opt_ci(default = 0.95),
  plot                                                     = jaspNg::opt_bool(default = FALSE),
  plot_type                                                = jaspNg::opt_enum(c("survival", "risk", "cumulativeHazard", "complementaryLogLog"), default = "survival"),
  plot_ci                                                  = jaspNg::opt_bool(default = TRUE),
  plot_risk_table                                          = jaspNg::opt_bool(default = FALSE),
  plot_risk_table_number_at_risk                           = jaspNg::opt_bool(default = TRUE),
  plot_risk_table_cumulative_number_of_observed_events     = jaspNg::opt_bool(default = TRUE),
  plot_risk_table_cumulative_number_of_censored_observations = jaspNg::opt_bool(default = FALSE),
  plot_risk_table_number_of_events_in_time_interval        = jaspNg::opt_bool(default = FALSE),
  plot_risk_table_number_of_censored_observations_in_time_interval = jaspNg::opt_bool(default = FALSE),
  plot_risk_table_as_a_single_line                         = jaspNg::opt_bool(default = FALSE),
  plot_add_quantile                                        = jaspNg::opt_bool(default = FALSE),
  plot_add_quantile_value                                  = jaspNg::opt_number(default = 0.5, min = 0, max = 1),
  plot_legend                                              = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "bottom"),
  color_palette                                            = jaspNg::opt_string(default = "colorblind"),
  plot_theme                                               = jaspNg::opt_enum(c("jasp", "ggsurvfit"), default = "jasp"),
  plot_width                                               = jaspNg::opt_int(default = 480L, min = 100L),
  plot_height                                              = jaspNg::opt_int(default = 320L, min = 100L),
  proportional_hazards_table                               = jaspNg::opt_bool(default = FALSE),
  proportional_hazards_plot                                = jaspNg::opt_bool(default = FALSE),
  proportional_hazards_transformation                      = jaspNg::opt_enum(c("km", "rank", "identity"), default = "km"),
  proportional_hazards_test_terms                          = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_vs_time                           = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_vs_predictors                     = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_vs_predicted                      = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_histogram                         = jaspNg::opt_bool(default = FALSE),
  residual_plot_residual_type                              = jaspNg::opt_enum(c("martingale", "deviance", "score", "schoenfeld", "scaledSchoenfeld"), default = "martingale"),
  export_column_prefix                                     = jaspNg::opt_string(default = ""),
  export_residuals_martingale                              = jaspNg::opt_bool(default = FALSE),
  export_residuals_deviance                                = jaspNg::opt_bool(default = FALSE),
  export_residuals_response                                = jaspNg::opt_bool(default = FALSE),
  export_residuals_cox_snell                               = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_relative_risk                       = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_linear_predictor                    = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_mean_survival_time                  = jaspNg::opt_bool(default = FALSE),
  export_fitted_values_median_survival_time                = jaspNg::opt_bool(default = FALSE),
  export_mixture_classification_component_probabilities    = jaspNg::opt_bool(default = FALSE),
  export_mixture_classification_component_index            = jaspNg::opt_bool(default = FALSE)
)

.sasp_frailty_expr <- function(frailty_safe, dist, fmethod, t_df, fixed_type, fixed_theta, fixed_df) {
  if (is.null(frailty_safe) || !nzchar(frailty_safe)) return(character(0))
  m_arg <- if (identical(fmethod, "fixed") && identical(fixed_type, "theta")) {
    "fixed"
  } else if (identical(fmethod, "fixed") && identical(fixed_type, "df")) {
    "df"
  } else {
    fmethod
  }
  fixed_part <- if (!identical(fmethod, "fixed")) {
    ""
  } else if (identical(fixed_type, "df")) {
    paste0(", df = ", format(as.numeric(fixed_df), digits = 12))
  } else {
    paste0(", theta = ", format(as.numeric(fixed_theta), digits = 12))
  }
  t_part <- if (identical(dist, "t")) {
    paste0(", tdf = ", format(as.numeric(t_df), digits = 12))
  } else {
    ""
  }
  sprintf("frailty(%s, distribution = '%s', method = '%s'%s%s)", frailty_safe, dist, m_arg, fixed_part, t_part)
}

.sasp_build_predictors <- function(parsed_terms, strata_orig, orig_to_safe, null = FALSE) {
  out <- character(0)
  for (tr in parsed_terms) {
    if (isTRUE(null) && !isTRUE(tr$is_nuisance)) next
    comps <- as.character(tr$components)
    comps <- comps[nzchar(comps)]
    if (length(comps) == 0L) next
    safe_comps <- vapply(comps, function(v) {
      sv <- orig_to_safe[[v]]
      if (v %in% strata_orig) sprintf("strata(%s)", sv) else sv
    }, character(1L))
    out <- c(out, paste(safe_comps, collapse = ":"))
  }
  unique(out)
}

.sasp_residual_label <- function(type) {
  switch(
    type,
    "martingale"       = "Martingale Residuals",
    "deviance"         = "Deviance Residuals",
    "score"            = "Score Residuals",
    "schoenfeld"       = "Schoenfeld Residuals",
    "scaledSchoenfeld" = "Scaled Schoenfeld Residuals",
    "Residuals"
  )
}

#' Cached Cox proportional hazards fit step (H1 & H0 models, stripped for fast CAS).
.sasp_fit_cox_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    view, censoring_type, time_col, start_col, end_col, event_col, event_indicator,
    covariates, factors, strata, weights_col, offset_col, cluster_col, frailty_col,
    frailty_dist, frailty_method, frailty_t_df, frailty_fixed_type,
    frailty_fixed_theta, frailty_fixed_df, parsed_terms, method) {
  jaspNg::jasp_with_sandbox_guards({
    df_raw <- view$to_data_frame(include_row_id = TRUE)
    n_orig <- nrow(df_raw)
    if (n_orig == 0L) {
      jaspNg::jasp_validation_error("No observations are available.")
    }

    term_vars <- unique(unlist(lapply(parsed_terms, `[[`, "components"), use.names = FALSE))
    time_vars <- if (identical(censoring_type, "counting")) c(start_col, end_col) else time_col
    all_cols <- unique(c(time_vars, event_col, covariates, factors, strata,
                         weights_col, offset_col, cluster_col, frailty_col, term_vars))
    all_cols <- all_cols[!is.na(all_cols) & nzchar(all_cols)]
    am <- .surv_make_alias_map(all_cols, data_or_view = view, prefix = "sv")

    # Build clean safe data.frame preserving exact factor level ordering
    df_safe <- data.frame(row.names = seq_len(n_orig))
    for (tv in time_vars) {
      df_safe[[am$orig_to_safe[[tv]]]] <- jaspNg::jasp_coerce_numeric(
        df_raw[[tv]], label = am$display_by_orig[[tv]],
        allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE
      )
    }
    df_safe[[am$orig_to_safe[[event_col]]]] <- .surv_recode_event_status(
      df_raw[[event_col]], indicator = event_indicator, allow_ordinal_labels = TRUE
    )
    for (cv in covariates) {
      df_safe[[am$orig_to_safe[[cv]]]] <- jaspNg::jasp_coerce_numeric(
        df_raw[[cv]], label = am$display_by_orig[[cv]],
        allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE
      )
    }
    cat_cols <- unique(c(factors, strata, cluster_col, frailty_col))
    cat_cols <- cat_cols[!is.na(cat_cols) & nzchar(cat_cols)]
    for (fc in cat_cols) {
      if (!(am$orig_to_safe[[fc]] %in% names(df_safe))) {
        df_safe[[am$orig_to_safe[[fc]]]] <- jaspNg::jasp_to_factor(df_raw[[fc]])
      }
    }
    if (!is.null(weights_col) && nzchar(weights_col)) {
      df_safe[[am$orig_to_safe[[weights_col]]]] <- jaspNg::jasp_coerce_numeric(
        df_raw[[weights_col]], label = am$display_by_orig[[weights_col]],
        allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE
      )
    }
    if (!is.null(offset_col) && nzchar(offset_col)) {
      df_safe[[am$orig_to_safe[[offset_col]]]] <- jaspNg::jasp_coerce_numeric(
        df_raw[[offset_col]], label = am$display_by_orig[[offset_col]],
        allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE
      )
    }

    keep <- stats::complete.cases(df_safe)
    missing_n <- as.integer(n_orig - sum(keep))
    df_safe <- df_safe[keep, , drop = FALSE]
    row_ids <- as.integer(df_raw[["__row_id"]][keep])
    if (nrow(df_safe) == 0L) {
      jaspNg::jasp_validation_error("No observations remain after excluding missing values.")
    }

    for (fc in cat_cols) {
      sf <- am$orig_to_safe[[fc]]
      if (is.factor(df_safe[[sf]])) df_safe[[sf]] <- droplevels(df_safe[[sf]])
    }

    # Validate survival times & weights
    for (tv in time_vars) {
      if (any(df_safe[[am$orig_to_safe[[tv]]]] < 0)) {
        jaspNg::jasp_validation_error(sprintf("Variable '%s' contains negative values.", am$display_by_orig[[tv]]))
      }
    }
    if (identical(censoring_type, "counting")) {
      if (any(df_safe[[am$orig_to_safe[[start_col]]]] >= df_safe[[am$orig_to_safe[[end_col]]]])) {
        jaspNg::jasp_validation_error("The end time must be larger than the start time.")
      }
    }

    w_num <- NULL
    if (!is.null(weights_col) && nzchar(weights_col)) {
      w_int <- .surv_check_frequency_weights(df_safe[[am$orig_to_safe[[weights_col]]]],
                                             label = am$display_by_orig[[weights_col]])
      # Store weights strictly as double (survival::cox.zph C code requires REAL, not INTSXP!)
      w_num <- as.numeric(w_int)
      df_safe[[am$orig_to_safe[[weights_col]]]] <- w_num
    }

    # Validate covariate variance
    for (cv in covariates) {
      vals <- df_safe[[am$orig_to_safe[[cv]]]]
      if (length(vals) < 2L || stats::var(vals) == 0) {
        jaspNg::jasp_validation_error(sprintf("Covariate '%s' has zero variance.", am$display_by_orig[[cv]]))
      }
    }

    # Build H1 and H0 formulas
    lhs <- .surv_build_surv_expr(
      censoring_type = censoring_type,
      time_col       = if (!is.null(time_col) && nzchar(time_col)) am$orig_to_safe[[time_col]] else NULL,
      start_col      = if (!is.null(start_col) && nzchar(start_col)) am$orig_to_safe[[start_col]] else NULL,
      end_col        = if (!is.null(end_col) && nzchar(end_col)) am$orig_to_safe[[end_col]] else NULL,
      event_col      = am$orig_to_safe[[event_col]]
    )
    strata_terms <- if (length(strata) > 0L) sprintf("strata(%s)", unname(am$orig_to_safe[strata])) else character(0)
    frailty_safe <- if (!is.null(frailty_col) && nzchar(frailty_col)) am$orig_to_safe[[frailty_col]] else NULL
    frailty_term <- .sasp_frailty_expr(frailty_safe, frailty_dist, frailty_method, frailty_t_df,
                                       frailty_fixed_type, frailty_fixed_theta, frailty_fixed_df)
    offset_term  <- if (!is.null(offset_col) && nzchar(offset_col)) sprintf("offset(%s)", am$orig_to_safe[[offset_col]]) else character(0)

    preds_h1 <- unique(c(.sasp_build_predictors(parsed_terms, strata, am$orig_to_safe, null = FALSE),
                         strata_terms, frailty_term, offset_term))
    preds_h0 <- unique(c(.sasp_build_predictors(parsed_terms, strata, am$orig_to_safe, null = TRUE),
                         strata_terms, frailty_term, offset_term))

    fm_h1 <- .surv_as_formula(paste(lhs, "~", if (length(preds_h1) == 0L) "1" else paste(preds_h1, collapse = " + ")))
    fm_h0 <- .surv_as_formula(paste(lhs, "~", if (length(preds_h0) == 0L) "1" else paste(preds_h0, collapse = " + ")))

    has_cluster <- !is.null(cluster_col) && nzchar(cluster_col) && is.null(frailty_safe) && !identical(method, "exact")
    cl_vec <- if (has_cluster) df_safe[[am$orig_to_safe[[cluster_col]]]] else NULL

    cox_warns <- character(0)
    run_cox <- function(fm, capture_warns = FALSE) {
      args_list <- list(formula = fm, data = df_safe, method = method, x = TRUE, y = TRUE, model = TRUE)
      if (!is.null(cl_vec)) args_list$cluster <- cl_vec
      if (!is.null(w_num))  args_list$weights <- w_num
      tryCatch(
        withCallingHandlers(
          do.call(survival::coxph, args_list),
          warning = function(w) {
            if (isTRUE(capture_warns)) cox_warns <<- c(cox_warns, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) e
      )
    }

    fit_h1 <- run_cox(fm_h1, capture_warns = TRUE)
    fit_h0 <- run_cox(fm_h0, capture_warns = FALSE)

    if (inherits(fit_h1, "error")) {
      jaspNg::jasp_validation_error(sprintf("The Cox model failed: %s", conditionMessage(fit_h1)))
    }

    # Precompute survival curve fit (for plot) & model frame info before stripping
    sf_h1 <- tryCatch(survival::survfit(fit_h1), error = function(e) NULL)
    time_end_safe <- if (identical(censoring_type, "counting")) am$orig_to_safe[[end_col]] else am$orig_to_safe[[time_col]]

    # Collect factor columns present in fitted model matrix for residual vs predictor plots
    mm_h1 <- tryCatch(stats::model.matrix(fit_h1), error = function(e) NULL)
    mf_h1 <- tryCatch(stats::model.frame(fit_h1), error = function(e) NULL)
    pred_df <- NULL
    if (!is.null(mm_h1) && ncol(mm_h1) > 0L) {
      pred_df <- as.data.frame(mm_h1, check.names = FALSE)
      fac_safe <- intersect(unname(am$orig_to_safe[factors]), names(mf_h1))
      if (length(fac_safe) > 0L) {
        c_arg <- fit_h1$contrasts
        if (!is.null(c_arg)) c_arg <- c_arg[intersect(names(c_arg), fac_safe)]
        fm_fac <- stats::model.matrix(stats::reformulate(fac_safe),
                                      data = mf_h1[, fac_safe, drop = FALSE],
                                      contrasts.arg = c_arg)
        fac_cols_mm <- intersect(setdiff(colnames(fm_fac), "(Intercept)"), colnames(pred_df))
        for (fc in fac_cols_mm) {
          pred_df[[fc]] <- factor(pred_df[[fc]])
        }
      }
    }

    # Decoded nuisance labels for footnotes
    nuisance_terms_raw <- .sasp_build_predictors(parsed_terms, strata, am$orig_to_safe, null = TRUE)
    nuisance_labels <- vapply(nuisance_terms_raw, .surv_decode_term_label, character(1L),
                              safe_to_display = am$safe_to_display)

    list(
      fit_h1          = jaspNg::jasp_strip_model_env(fit_h1),
      fit_h0          = if (inherits(fit_h0, "error")) list(error = conditionMessage(fit_h0)) else jaspNg::jasp_strip_model_env(fit_h0),
      survfit_h1      = jaspNg::jasp_strip_model_env(sf_h1),
      censoring_df    = .surv_censoring_summary(df_safe, censoring_type = censoring_type,
                                                event_col = am$orig_to_safe[[event_col]], weights = w_num),
      time_end_vec    = as.numeric(df_safe[[time_end_safe]]),
      pred_df         = pred_df,
      row_ids         = row_ids,
      safe_to_display = am$safe_to_display,
      display_by_orig = am$display_by_orig,
      missing_n       = missing_n,
      has_frailty     = !is.null(frailty_safe),
      has_cluster     = has_cluster,
      nuisance_labels = unname(nuisance_labels),
      cox_warnings    = unique(cox_warns)
    )
  })
}

#' Cached Schoenfeld proportional hazards test step (`survival::cox.zph`).
.sasp_zph_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(cox_res, transform, test_terms) {
  jaspNg::jasp_with_sandbox_guards({
    fit <- cox_res$fit_h1
    if (length(stats::coef(fit)) == 0L) return(NULL)
    survival::cox.zph(fit = fit, transform = transform, terms = isTRUE(test_terms))
  })
}

.sasp_extract_coef_df <- function(fit, model_label, safe_to_display, has_frailty, has_cluster,
                                  ci_enabled, ci_level, hr = FALSE, include_frailty_hr = FALSE,
                                  vovk_sellke = FALSE) {
  if (is.null(fit) || is.list(fit) && !inherits(fit, "coxph")) return(NULL)
  cf <- stats::coef(fit)
  if (length(cf) == 0L) return(NULL)

  if (isTRUE(hr)) {
    est <- exp(as.numeric(cf))
    nms <- names(cf)
    df <- data.frame(est = est, stringsAsFactors = FALSE)
    rownames(df) <- nms
    if (isTRUE(ci_enabled)) {
      ci <- tryCatch(exp(stats::confint(fit, level = ci_level)), error = function(e) NULL)
      if (!is.null(ci)) {
        if (is.null(dim(ci))) ci <- matrix(ci, nrow = 1L)
        df$lower <- as.numeric(ci[, 1L])
        df$upper <- as.numeric(ci[, 2L])
      } else {
        df$lower <- NA_real_
        df$upper <- NA_real_
      }
    }
    if (!isTRUE(include_frailty_hr)) {
      keep <- !grepl("frailty", rownames(df), fixed = TRUE)
      df <- df[keep, , drop = FALSE]
    }
    if (nrow(df) == 0L) return(NULL)
    out <- data.frame(
      model = c(model_label, rep("", nrow(df) - 1L)),
      param = vapply(rownames(df), .surv_decode_term_label, character(1L),
                     safe_to_display = safe_to_display),
      est   = df$est,
      stringsAsFactors = FALSE
    )
    if (isTRUE(ci_enabled)) {
      out$lower <- df$lower
      out$upper <- df$upper
    }
    rownames(out) <- NULL
    return(out)
  }

  # Standard coefficient table (use maxlabel = .Machine$integer.max to avoid truncation)
  smat <- summary(fit, maxlabel = .Machine$integer.max)$coefficients
  if (is.null(smat) || nrow(smat) == 0L) return(NULL)
  keep <- !grepl("frailty", rownames(smat))
  smat <- smat[keep, , drop = FALSE]
  if (nrow(smat) == 0L) return(NULL)

  cn <- colnames(smat)
  est <- as.numeric(smat[, "coef"])
  se  <- as.numeric(smat[, "se(coef)"])
  rse <- if ("robust se" %in% cn) as.numeric(smat[, "robust se"]) else NULL
  zval <- if (isTRUE(has_frailty) && "Chisq" %in% cn) {
    sign(est) * sqrt(pmax(0, as.numeric(smat[, "Chisq"])))
  } else if ("z" %in% cn) {
    as.numeric(smat[, "z"])
  } else {
    rep(NA_real_, length(est))
  }
  pval <- if (isTRUE(has_frailty) && "p" %in% cn) {
    as.numeric(smat[, "p"])
  } else if ("Pr(>|z|)" %in% cn) {
    as.numeric(smat[, "Pr(>|z|)"])
  } else {
    rep(NA_real_, length(est))
  }

  out <- data.frame(
    model = c(model_label, rep("", nrow(smat) - 1L)),
    param = vapply(rownames(smat), .surv_decode_term_label, character(1L),
                   safe_to_display = safe_to_display),
    est   = est,
    se    = se,
    stringsAsFactors = FALSE
  )
  if (!is.null(rse)) out$rse <- rse
  if (isTRUE(ci_enabled)) {
    crit <- stats::qnorm((1 - ci_level) / 2)
    err  <- if (!is.null(rse)) rse else se
    out$lower <- est + crit * err
    out$upper <- est - crit * err
  }
  out$zval <- zval
  out$pval <- pval
  if (isTRUE(vovk_sellke)) {
    out$vsmpr <- as.numeric(jaspStatsNg::js_vovk_sellke_mpr(pval))
  }
  rownames(out) <- NULL
  out
}

#' Semi-Parametric Survival Analysis (Cox Proportional Hazards Regression).
#' @export
SemiParametricSurvivalAnalysis <- jaspNg::jasp_analysis(
  "SemiParametricSurvivalAnalysis",
  options    = SemiParametricSurvivalAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  cens_type  <- opts$censoring_type
  time_col   <- opts$time_to_event
  start_col  <- opts$interval_start
  end_col    <- opts$interval_end
  event_col  <- opts$event_status
  covariates <- as.character(opts$covariates %||% character(0)); covariates <- covariates[nzchar(covariates)]
  factors    <- as.character(opts$factors %||% character(0));    factors    <- factors[nzchar(factors)]
  strata     <- as.character(opts$strata %||% character(0));     strata     <- strata[nzchar(strata)]
  weights    <- opts$weights; if (!is.null(weights) && !nzchar(weights)) weights <- NULL
  offset_col <- opts$offset;  if (!is.null(offset_col) && !nzchar(offset_col)) offset_col <- NULL
  cluster    <- opts$cluster; if (!is.null(cluster) && !nzchar(cluster)) cluster <- NULL
  frailty    <- opts$frailty; if (!is.null(frailty) && !nzchar(frailty)) frailty <- NULL

  has_frailty <- !is.null(frailty)
  waiting_frailty <- has_frailty && identical(opts$frailty_method, "fixed") && (
    (identical(opts$frailty_method_fixed, "theta") && opts$frailty_method_fixed_theta == 0) ||
    (identical(opts$frailty_method_fixed, "df")    && opts$frailty_method_fixed_df == 0)
  )

  ready <- !waiting_frailty && !is.null(event_col) && nzchar(event_col) && (
    if (identical(cens_type, "counting")) {
      !is.null(start_col) && nzchar(start_col) && !is.null(end_col) && nzchar(end_col)
    } else {
      !is.null(time_col) && nzchar(time_col)
    }
  )

  df_type <- if (has_frailty) "number" else "int"
  summary_cols <- list(
    jaspNg::jasp_col("mod",    "Model",    "string"),
    jaspNg::jasp_col("loglik", "Log Lik.", "number"),
    jaspNg::jasp_col("df",     "df",       df_type),
    jaspNg::jasp_col("aic",    "AIC",      "number"),
    jaspNg::jasp_col("bic",    "BIC",      "number")
  )

  if (!ready) {
    notes <- if (waiting_frailty) {
      c("Either 'theta' or 'df' must be set to a value larger than zero when using 'Fixed' frailty method.")
    } else {
      character(0)
    }
    report$table("summary_table", "Cox Proportional Hazards Summary Table",
                 columns = summary_cols, rows = list(), footnotes = notes)
    return(report)
  }

  # Parse model terms (auto-fallback to main effects of covariates + factors when omitted in API calls)
  parsed_terms <- jaspNg::jasp_parse_model_terms(
    opts$model_terms,
    default_factors      = character(0),
    default_covs         = unique(c(covariates, factors)),
    include_interactions = FALSE,
    include_nuisance     = TRUE
  )

  term_vars <- unique(unlist(lapply(parsed_terms, `[[`, "components"), use.names = FALSE))
  used_cols <- unique(c(
    if (identical(cens_type, "counting")) c(start_col, end_col) else time_col,
    event_col, covariates, factors, strata, weights, offset_col, cluster, frailty, term_vars
  ))
  used_cols <- used_cols[!is.na(used_cols) & nzchar(used_cols)]
  view <- data$select(used_cols)

  cox_res <- .sasp_fit_cox_step(
    view                = view,
    censoring_type      = cens_type,
    time_col            = time_col %||% "",
    start_col           = start_col %||% "",
    end_col             = end_col %||% "",
    event_col           = event_col,
    event_indicator     = opts$event_indicator,
    covariates          = covariates,
    factors             = factors,
    strata              = strata,
    weights_col         = weights %||% "",
    offset_col          = offset_col %||% "",
    cluster_col         = cluster %||% "",
    frailty_col         = frailty %||% "",
    frailty_dist        = opts$frailty_distribution,
    frailty_method      = opts$frailty_method,
    frailty_t_df        = opts$frailty_method_t_df,
    frailty_fixed_type  = opts$frailty_method_fixed,
    frailty_fixed_theta = opts$frailty_method_fixed_theta,
    frailty_fixed_df    = opts$frailty_method_fixed_df,
    parsed_terms        = parsed_terms,
    method              = opts$method
  )

  fit_h1 <- cox_res$fit_h1
  fit_h0 <- cox_res$fit_h0
  h0_ok  <- inherits(fit_h0, "coxph")

  # 1. Censoring Summary Table (optional)
  if (isTRUE(opts$censoring_summary)) {
    report$table(
      id      = "censoring_summary",
      title   = "Censoring Summary",
      columns = list(
        jaspNg::jasp_col("type",  "",      "string"),
        jaspNg::jasp_col("count", "Count", "int")
      ),
      rows    = cox_res$censoring_df
    )
  }

  # 2. Cox Proportional Hazards Summary Table
  sum_rows  <- list()
  sum_notes <- character(0)
  cast_df <- function(x) if (has_frailty) jaspNg::jasp_cell_num(x) else jaspNg::jasp_cell_int(x)
  if (h0_ok) {
    ll0 <- stats::logLik(fit_h0)
    sum_rows[[length(sum_rows) + 1L]] <- list(
      mod    = "H\u2080",
      loglik = jaspNg::jasp_cell_num(ll0),
      df     = cast_df(attr(ll0, "df")),
      aic    = jaspNg::jasp_cell_num(stats::AIC(fit_h0)),
      bic    = jaspNg::jasp_cell_num(stats::BIC(fit_h0))
    )
  } else if (is.list(fit_h0) && !is.null(fit_h0$error)) {
    sum_notes <- c(sum_notes, sprintf("The null model failed: %s", fit_h0$error))
  }
  ll1 <- stats::logLik(fit_h1)
  sum_rows[[length(sum_rows) + 1L]] <- list(
    mod    = "H\u2081",
    loglik = jaspNg::jasp_cell_num(ll1),
    df     = cast_df(attr(ll1, "df")),
    aic    = jaspNg::jasp_cell_num(stats::AIC(fit_h1)),
    bic    = jaspNg::jasp_cell_num(stats::BIC(fit_h1))
  )
  sum_notes <- c(sum_notes, sprintf("%d observations with %d events.", as.integer(fit_h1$n), as.integer(fit_h1$nevent)))
  if (cox_res$missing_n > 0L) {
    sum_notes <- c(sum_notes, sprintf("%d observations omitted due to missing values.", cox_res$missing_n))
  }
  if (length(cox_res$nuisance_labels) > 0L) {
    sum_notes <- c(sum_notes, sprintf("Null model contains nuisance parameters: %s.", paste(cox_res$nuisance_labels, collapse = ", ")))
  }
  if (length(strata) > 0L) {
    st_lbls <- unname(cox_res$display_by_orig[strata])
    sum_notes <- c(sum_notes, sprintf("Both models are stratified via: %s.", paste(st_lbls, collapse = ", ")))
  }
  if (isTRUE(cox_res$has_cluster)) {
    sum_notes <- c(sum_notes, sprintf("Robust variance estimation based on %s.", cox_res$display_by_orig[[cluster]]))
  }
  if (has_frailty) {
    sum_notes <- c(sum_notes, sprintf("Frailty based on %s.", cox_res$display_by_orig[[frailty]]))
  }
  if (length(cox_res$cox_warnings) > 0L) {
    sum_notes <- c(sum_notes, cox_res$cox_warnings)
  }
  report$table(
    id        = "summary_table",
    title     = "Cox Proportional Hazards Summary Table",
    columns   = summary_cols,
    rows      = sum_rows,
    footnotes = sum_notes
  )

  # 3. Frailty Summary Table (when frailty is specified)
  if (has_frailty) {
    fit_sum <- summary(fit_h1, maxlabel = .Machine$integer.max)
    hist_obj <- fit_h1$history[[1L]]
    var_est <- if (!is.null(hist_obj$history)) hist_obj$history[nrow(hist_obj$history), 1L] else hist_obj$theta
    fr_idx <- grep("frailty", rownames(fit_sum$coefficients))
    fr_rows <- if (length(fr_idx) > 0L) {
      list(list(
        param    = jaspNg::jasp_cell_str(cox_res$display_by_orig[[frailty]], default = ""),
        variance = jaspNg::jasp_cell_num(var_est),
        chisq    = jaspNg::jasp_cell_num(fit_sum$coefficients[fr_idx[1L], "Chisq"]),
        df       = jaspNg::jasp_cell_num(fit_sum$coefficients[fr_idx[1L], "DF"]),
        p        = jaspNg::jasp_cell_num(fit_sum$coefficients[fr_idx[1L], "p"])
      ))
    } else {
      list()
    }
    report$table(
      id      = "frailty_table",
      title   = "Frailty Summary Table",
      columns = list(
        jaspNg::jasp_col("param",    "",           "string"),
        jaspNg::jasp_col("variance", "Variance",   "number"),
        jaspNg::jasp_col("chisq",    "Chi Square", "number"),
        jaspNg::jasp_col("df",       "df",         "number"),
        jaspNg::jasp_col("p",        "p",          "pvalue")
      ),
      rows    = fr_rows
    )
  }

  # 4. Model Tests Table (LR, Wald, Score)
  if (isTRUE(opts$tests_likelihood_ratio) || isTRUE(opts$tests_wald) || isTRUE(opts$tests_score)) {
    test_cols <- list(
      jaspNg::jasp_col("test",   "Test",       "string"),
      jaspNg::jasp_col("chiSqr", "Chi Square", "number"),
      jaspNg::jasp_col("df",     "df",         df_type),
      jaspNg::jasp_col("p",      "p",          "pvalue")
    )
    if (length(stats::coef(fit_h1)) == 0L) {
      report$table("tests_table", "Model Tests Table", columns = test_cols, rows = list(),
                   footnotes = c("At least one factor or covariate needs to be specified."))
    } else {
      fs <- summary(fit_h1)
      t_rows  <- list()
      t_notes <- character(0)
      if (isTRUE(opts$tests_likelihood_ratio) && !is.null(fs$logtest)) {
        t_rows[[length(t_rows) + 1L]] <- list(
          test   = "Likelihood ratio",
          chiSqr = jaspNg::jasp_cell_num(fs$logtest[["test"]]),
          df     = cast_df(fs$logtest[["df"]]),
          p      = jaspNg::jasp_cell_num(fs$logtest[["pvalue"]])
        )
      }
      if (isTRUE(opts$tests_wald) && !has_frailty && !is.null(fs$waldtest)) {
        t_rows[[length(t_rows) + 1L]] <- list(
          test   = if (isTRUE(fs$used.robust)) "Robust Wald" else "Wald",
          chiSqr = jaspNg::jasp_cell_num(fs$waldtest[["test"]]),
          df     = cast_df(fs$waldtest[["df"]]),
          p      = jaspNg::jasp_cell_num(fs$waldtest[["pvalue"]])
        )
      }
      if (isTRUE(opts$tests_score) && !has_frailty && !is.null(fs$sctest)) {
        t_rows[[length(t_rows) + 1L]] <- list(
          test   = "Score",
          chiSqr = jaspNg::jasp_cell_num(fs$sctest[["test"]]),
          df     = cast_df(fs$sctest[["df"]]),
          p      = jaspNg::jasp_cell_num(fs$sctest[["pvalue"]])
        )
      }
      if (isTRUE(fs$used.robust) && (isTRUE(opts$tests_likelihood_ratio) || isTRUE(opts$tests_score))) {
        t_notes <- c(t_notes, "The likelihood-ratio and score tests assume independent observations and do not account for clustering. The robust Wald test accounts for clustering.")
      }
      t_notes <- c(t_notes, "Tests are based on the H\u2081 model.")
      report$table("tests_table", "Model Tests Table", columns = test_cols, rows = t_rows, footnotes = t_notes)
    }
  }

  # 5. Model Fit Summary Table (Concordance)
  if (isTRUE(opts$model_fit)) {
    mf_rows <- list()
    if (h0_ok && !is.null(fit_h0$concordance)) {
      mf_rows[[length(mf_rows) + 1L]] <- list(
        mod                 = "H\u2080",
        concordanceEstimate = jaspNg::jasp_cell_num(fit_h0$concordance[["concordance"]]),
        concordanceSe       = jaspNg::jasp_cell_num(fit_h0$concordance[["std"]])
      )
    }
    if (!is.null(fit_h1$concordance)) {
      mf_rows[[length(mf_rows) + 1L]] <- list(
        mod                 = "H\u2081",
        concordanceEstimate = jaspNg::jasp_cell_num(fit_h1$concordance[["concordance"]]),
        concordanceSe       = jaspNg::jasp_cell_num(fit_h1$concordance[["std"]])
      )
    }
    report$table(
      id      = "model_fit_table",
      title   = "Model Fit Summary Table",
      columns = list(
        jaspNg::jasp_col("mod",                 "Model",          "string"),
        jaspNg::jasp_col("concordanceEstimate", "Estimate",       "number", overtitle = "Concordance"),
        jaspNg::jasp_col("concordanceSe",       "Standard Error", "number", overtitle = "Concordance")
      ),
      rows    = mf_rows
    )
  }

  # 6. Coefficients Estimates Table
  ci_lvl  <- opts$coefficients_confidence_intervals_level
  ci_over <- sprintf("%.0f%% CI", 100 * ci_lvl)
  if (isTRUE(opts$coefficient_estimate)) {
    est_cols <- list(
      jaspNg::jasp_col("model", "Model",          "string"),
      jaspNg::jasp_col("param", "",               "string"),
      jaspNg::jasp_col("est",   "Estimate",       "number"),
      jaspNg::jasp_col("se",    "Standard Error", "number")
    )
    if (isTRUE(cox_res$has_cluster)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("rse", "Robust Standard Error", "number")
    }
    if (isTRUE(opts$coefficients_confidence_intervals)) {
      est_cols <- c(est_cols, list(
        jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_over),
        jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_over)
      ))
    }
    est_cols <- c(est_cols, list(
      jaspNg::jasp_col("zval", "z", "number"),
      jaspNg::jasp_col("pval", "p", "pvalue")
    ))
    est_notes <- character(0)
    if (isTRUE(opts$vovk_sellke)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR*", "number")
      est_notes <- c(est_notes, "Vovk-Sellke Maximum p-Ratio: Based on the p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001).")
    }

    est_h0 <- if (h0_ok) .sasp_extract_coef_df(fit_h0, "H\u2080", cox_res$safe_to_display, has_frailty,
                                                cox_res$has_cluster, opts$coefficients_confidence_intervals,
                                                ci_lvl, hr = FALSE, vovk_sellke = opts$vovk_sellke) else NULL
    est_h1 <- .sasp_extract_coef_df(fit_h1, "H\u2081", cox_res$safe_to_display, has_frailty,
                                    cox_res$has_cluster, opts$coefficients_confidence_intervals,
                                    ci_lvl, hr = FALSE, vovk_sellke = opts$vovk_sellke)
    est_df <- rbind(est_h0, est_h1)
    if (length(strata) > 0L) {
      est_notes <- c(est_notes, sprintf("Results are stratified via: %s.", paste(unname(cox_res$display_by_orig[strata]), collapse = ", ")))
    }
    if (length(cox_res$nuisance_labels) > 0L) {
      est_notes <- c(est_notes, sprintf("Null model contains nuisance parameters: %s.", paste(cox_res$nuisance_labels, collapse = ", ")))
    }
    report$table(
      id        = "estimates_table",
      title     = "Cox Proportional Hazards Estimates Table",
      columns   = est_cols,
      rows      = jaspNg::jasp_df_to_rows(est_df),
      footnotes = est_notes
    )
  }

  # 7. Hazard Ratios Table
  if (isTRUE(opts$coefficient_hazard_ratio_estimates)) {
    hr_cols <- list(
      jaspNg::jasp_col("model", "Model",        "string"),
      jaspNg::jasp_col("param", "",             "string"),
      jaspNg::jasp_col("est",   "Hazard Ratio", "number")
    )
    if (isTRUE(opts$coefficients_confidence_intervals)) {
      hr_cols <- c(hr_cols, list(
        jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_over),
        jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_over)
      ))
    }
    hr_h0 <- if (h0_ok) .sasp_extract_coef_df(fit_h0, "H\u2080", cox_res$safe_to_display, has_frailty,
                                               cox_res$has_cluster, opts$coefficients_confidence_intervals,
                                               ci_lvl, hr = TRUE, include_frailty_hr = opts$coefficient_hazard_ratio_estimates_include_frailty) else NULL
    hr_h1 <- .sasp_extract_coef_df(fit_h1, "H\u2081", cox_res$safe_to_display, has_frailty,
                                   cox_res$has_cluster, opts$coefficients_confidence_intervals,
                                   ci_lvl, hr = TRUE, include_frailty_hr = opts$coefficient_hazard_ratio_estimates_include_frailty)
    hr_df <- rbind(hr_h0, hr_h1)
    hr_notes <- if (length(cox_res$nuisance_labels) > 0L) {
      c(sprintf("Null model contains nuisance parameters: %s.", paste(cox_res$nuisance_labels, collapse = ", ")))
    } else {
      character(0)
    }
    report$table(
      id        = "hazard_ratio_table",
      title     = "Hazard Ratios Estimates Table",
      columns   = hr_cols,
      rows      = jaspNg::jasp_df_to_rows(hr_df),
      footnotes = hr_notes
    )
  }

  # 8. Survival / Hazard Curve Plot
  if (isTRUE(opts$plot) && !is.null(cox_res$survfit_h1)) {
    plot_title <- switch(
      opts$plot_type,
      "survival"            = "Survival Plot",
      "risk"                = "Risk Plot",
      "cumulativeHazard"    = "Cumulative Hazard Plot",
      "complementaryLogLog" = "Complementary Log-Log Plot"
    )
    rt_opts <- list(
      n_risk      = isTRUE(opts$plot_risk_table_number_at_risk),
      cum_event   = isTRUE(opts$plot_risk_table_cumulative_number_of_observed_events),
      cum_censor  = isTRUE(opts$plot_risk_table_cumulative_number_of_censored_observations),
      int_event   = isTRUE(opts$plot_risk_table_number_of_events_in_time_interval),
      int_censor  = isTRUE(opts$plot_risk_table_number_of_censored_observations_in_time_interval),
      single_line = isTRUE(opts$plot_risk_table_as_a_single_line)
    )
    spec <- .surv_plot_survival_curve(
      fit               = cox_res$survfit_h1,
      safe_to_display   = cox_res$safe_to_display,
      plot_type         = opts$plot_type,
      show_ci           = isTRUE(opts$plot_ci),
      show_censor_ticks = TRUE,
      add_quantile      = isTRUE(opts$plot_add_quantile),
      quantile_value    = opts$plot_add_quantile_value,
      show_risk_table   = isTRUE(opts$plot_risk_table),
      risk_table_opts   = rt_opts,
      legend_pos        = opts$plot_legend,
      color_palette     = opts$color_palette,
      width             = max(420L, as.integer(opts$plot_width)),
      height            = max(320L, as.integer(opts$plot_height))
    )
    if (!is.null(spec)) {
      report$plot(id = "survival_plot", title = plot_title, spec_or_chart = spec)
    }
  }

  # 9. Proportional Hazards Assumption Test Table & Schoenfeld Plots (`survival::cox.zph`)
  has_predictors <- length(stats::coef(fit_h1)) > 0L
  if (has_predictors && (isTRUE(opts$proportional_hazards_table) || isTRUE(opts$proportional_hazards_plot))) {
    zph <- tryCatch(
      .sasp_zph_step(cox_res, opts$proportional_hazards_transformation, opts$proportional_hazards_test_terms),
      error = function(e) e
    )
    if (inherits(zph, "error")) {
      report$callout("ph_test_error", sprintf("Proportional hazards test failed: %s", conditionMessage(zph)), level = "warning")
    } else if (!is.null(zph)) {
      ztab <- as.data.frame(zph$table, stringsAsFactors = FALSE)
      z_names <- rownames(zph$table)
      z_names[z_names == "GLOBAL"] <- "Global"
      z_labels <- vapply(z_names, .surv_decode_term_label, character(1L),
                         safe_to_display = cox_res$safe_to_display)

      if (isTRUE(opts$proportional_hazards_table)) {
        ph_df <- data.frame(
          param = unname(z_labels),
          chisq = as.numeric(ztab$chisq),
          df    = if (has_frailty) as.numeric(ztab$df) else as.integer(round(ztab$df)),
          p     = as.numeric(ztab$p),
          stringsAsFactors = FALSE
        )
        report$table(
          id        = "proportional_hazards_table",
          title     = "Proportional Hazards Assumption Test Table",
          columns   = list(
            jaspNg::jasp_col("param", "",           "string"),
            jaspNg::jasp_col("chisq", "Chi Square", "number"),
            jaspNg::jasp_col("df",    "df",         df_type),
            jaspNg::jasp_col("p",     "p",          "pvalue")
          ),
          rows      = ph_df,
          footnotes = c(sprintf("Tests are performed using the %s survival times transformation.", opts$proportional_hazards_transformation))
        )
      }

      if (isTRUE(opts$proportional_hazards_plot)) {
        n_vars <- ncol(zph$y)
        ph_children <- list()
        for (i in seq_len(n_vars)) {
          lbl <- z_labels[i]
          sp <- .surv_plot_schoenfeld(zph, var_index = i, term_label = lbl, width = 450L, height = 320L)
          if (!is.null(sp)) {
            c_rep <- jaspNg::jasp_report()
            c_rep$plot(id = paste0("ph_plot_", i), title = lbl, spec_or_chart = sp)
            ph_children[[length(ph_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
          }
        }
        if (length(ph_children) > 0L) {
          report$section("proportional_hazards_plots", "Proportional Hazards Assumption Test Plots", children = ph_children)
        }
      }
    }
  }

  # 10. Residual Diagnostic Plots
  want_resid_plots <- isTRUE(opts$residual_plot_residual_vs_time) ||
    isTRUE(opts$residual_plot_residual_vs_predictors) ||
    isTRUE(opts$residual_plot_residual_vs_predicted) ||
    isTRUE(opts$residual_plot_residual_histogram)
  if (want_resid_plots) {
    rtype <- opts$residual_plot_residual_type
    r_arg <- if (identical(rtype, "scaledSchoenfeld")) "scaledsch" else rtype
    res_vals <- tryCatch(stats::residuals(fit_h1, type = r_arg), error = function(e) e)
    if (inherits(res_vals, "error")) {
      report$callout("residual_plots_error", sprintf("Residuals could not be computed: %s", conditionMessage(res_vals)), level = "warning")
    } else {
      is_sch <- rtype %in% c("schoenfeld", "scaledSchoenfeld")
      if (is_sch) {
        resp   <- fit_h1$y
        status <- resp[, ncol(resp)]
        times  <- resp[, ncol(resp) - 1L]
        r_ord  <- if (is.null(fit_h1$strata)) order(times, -status) else order(as.integer(fit_h1$strata), times, -status)
        var_idx <- r_ord[status[r_ord] == 1]
      } else {
        var_idx <- seq_len(length(cox_res$time_end_vec))
      }
      r_lbl <- .sasp_residual_label(rtype)
      res_children <- list()

      # 10a. Residuals vs. Time (martingale / deviance)
      if (rtype %in% c("martingale", "deviance") && isTRUE(opts$residual_plot_residual_vs_time)) {
        sp <- .surv_plot_residuals_scatter(
          x       = cox_res$time_end_vec[var_idx],
          y       = as.numeric(res_vals),
          x_label = "Time",
          y_label = r_lbl,
          row_ids = cox_res$row_ids[var_idx]
        )
        if (!is.null(sp)) {
          c_rep <- jaspNg::jasp_report()
          c_rep$plot(id = "residuals_vs_time", title = "Residuals vs. Time", spec_or_chart = sp)
          res_children[[length(res_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
        }
      }

      # 10b. Residuals vs. Predictors
      if (isTRUE(opts$residual_plot_residual_vs_predictors) && !is.null(cox_res$pred_df) && ncol(cox_res$pred_df) > 0L) {
        p_df <- cox_res$pred_df
        is_mat <- is.matrix(res_vals) && (rtype %in% c("schoenfeld", "scaledSchoenfeld", "score"))
        for (i in seq_len(ncol(p_df))) {
          cn_i <- colnames(p_df)[i]
          if (grepl("frailty", cn_i)) next
          y_i <- if (is_mat && i <= ncol(res_vals)) as.numeric(res_vals[, i]) else as.numeric(res_vals)
          p_lbl <- .surv_decode_term_label(cn_i, cox_res$safe_to_display)
          sp <- .surv_plot_residuals_scatter(
            x       = p_df[var_idx, i],
            y       = y_i,
            x_label = p_lbl,
            y_label = r_lbl,
            row_ids = cox_res$row_ids[var_idx]
          )
          if (!is.null(sp)) {
            c_rep <- jaspNg::jasp_report()
            c_rep$plot(id = paste0("residuals_vs_pred_", i), title = sprintf("Residuals vs. %s", p_lbl), spec_or_chart = sp)
            res_children[[length(res_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
          }
        }
      }

      # 10c. Residuals vs. Predicted Survival (martingale / deviance)
      if (rtype %in% c("martingale", "deviance") && isTRUE(opts$residual_plot_residual_vs_predicted)) {
        pred_surv <- tryCatch(exp(-stats::predict(fit_h1, type = "expected")[var_idx]), error = function(e) NULL)
        if (!is.null(pred_surv)) {
          sp <- .surv_plot_residuals_scatter(
            x         = as.numeric(res_vals),
            y         = as.numeric(pred_surv),
            x_label   = r_lbl,
            y_label   = "Predicted Survival",
            row_ids   = cox_res$row_ids[var_idx],
            zero_line = FALSE
          )
          if (!is.null(sp)) {
            c_rep <- jaspNg::jasp_report()
            c_rep$plot(id = "residuals_vs_predicted", title = "Residuals vs. Predicted", spec_or_chart = sp)
            res_children[[length(res_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
          }
        }
      }

      # 10d. Residuals Histogram (martingale / deviance)
      if (rtype %in% c("martingale", "deviance") && isTRUE(opts$residual_plot_residual_histogram)) {
        sp <- .surv_plot_residuals_histogram(as.numeric(res_vals), x_label = r_lbl)
        if (!is.null(sp)) {
          c_rep <- jaspNg::jasp_report()
          c_rep$plot(id = "residuals_histogram", title = "Residuals Histogram", spec_or_chart = sp)
          res_children[[length(res_children) + 1L]] <- c_rep$to_document()$nodes[[1L]]
        }
      }

      if (length(res_children) > 0L) {
        report$section("residual_plots", "Residual Plots", children = res_children)
      }
    }
  }

  # 11. Declarative Output Columns via `report$output_column(...)`
  exp_pfx <- trimws(as.character(opts$export_column_prefix %||% ""))
  col_nm <- function(base) if (nzchar(exp_pfx)) paste0(exp_pfx, ": ", base) else base
  exp_records <- list()
  exp_msgs    <- character(0)

  add_export <- function(key, label, expr) {
    val <- tryCatch(expr, error = function(e) e)
    if (inherits(val, "error")) {
      exp_msgs <<- c(exp_msgs, sprintf("%s: %s", col_nm(label), conditionMessage(val)))
    } else {
      exp_records[[length(exp_records) + 1L]] <<- list(
        key         = key,
        name        = col_nm(label),
        values      = as.numeric(val),
        type        = "scale",
        row_ids     = cox_res$row_ids,
        description = label
      )
    }
  }

  if (isTRUE(opts$export_residuals_martingale)) {
    add_export("martingale_residual", "Martingale residual", stats::residuals(fit_h1, type = "martingale"))
  }
  if (isTRUE(opts$export_residuals_deviance)) {
    add_export("deviance_residual", "Deviance residual", stats::residuals(fit_h1, type = "deviance"))
  }
  if (isTRUE(opts$export_residuals_cox_snell)) {
    add_export("cox_snell_residual", "Cox-Snell residual", {
      ev_col_y <- fit_h1$y[, ncol(fit_h1$y)]
      as.numeric(ev_col_y) - as.numeric(stats::residuals(fit_h1, type = "martingale"))
    })
  }
  if (isTRUE(opts$export_fitted_values_relative_risk)) {
    add_export("fitted_relative_risk", "Fitted relative risk", stats::predict(fit_h1, type = "risk"))
  }
  if (isTRUE(opts$export_fitted_values_linear_predictor)) {
    add_export("fitted_linear_predictor", "Fitted linear predictor", stats::predict(fit_h1, type = "lp"))
  }

  if (length(exp_records) > 0L || length(exp_msgs) > 0L) {
    .surv_emit_output_columns(report, target_data = data, records = exp_records, messages = exp_msgs)
  }

  report
}
