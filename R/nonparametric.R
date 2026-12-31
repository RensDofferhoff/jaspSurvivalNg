# Non-Parametric Survival Analysis (`NonParametricSurvivalAnalysis`)
# Powered by `survival::survfit` and `survival::survdiff`, with automatic BLAKE3 CAS
# step caching, D11-safe alias maps, preserved factor level ordering, and theme-free
# Vega-Lite v6 plots via `jaspGraphsNg`.

#' Options schema for `NonParametricSurvivalAnalysis`.
#' @export
NonParametricSurvivalAnalysisOptions <- jaspNg::jasp_options(
  time_to_event                                            = jaspNg::opt_var(default = NULL),
  event_status                                             = jaspNg::opt_var(default = NULL),
  event_indicator                                          = jaspNg::opt_string(default = ""),
  strata                                                   = jaspNg::opt_vars(default = character(0)),
  weights                                                  = jaspNg::opt_var(default = NULL),
  censoring_summary                                        = jaspNg::opt_bool(default = FALSE),
  tests_log_rank                                           = jaspNg::opt_bool(default = FALSE),
  tests_peto_and_peto                                      = jaspNg::opt_bool(default = FALSE),
  tests_flemming_harrington                                = jaspNg::opt_bool(default = FALSE),
  tests_flemming_harrington_rho                            = jaspNg::opt_number(default = 0.5, min = 0, max = 1),
  life_table                                               = jaspNg::opt_bool(default = FALSE),
  life_table_steps_type                                    = jaspNg::opt_enum(c("default", "quantiles", "fixedSize"), default = "default"),
  life_table_steps_number                                  = jaspNg::opt_int(default = 10L, min = 1L),
  life_table_round_steps                                   = jaspNg::opt_bool(default = TRUE),
  life_table_steps_from                                    = jaspNg::opt_number(default = 0),
  life_table_steps_size                                    = jaspNg::opt_number(default = 1),
  life_table_steps_to                                      = jaspNg::opt_number(default = 0),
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
  estimator                                                = jaspNg::opt_enum(c("kaplan-meier", "fleming-harrington", "fh2"), default = "kaplan-meier")
)

.sanp_prepare_data <- function(view, time_col, event_col, event_indicator, strata_cols, weights_col) {
  df_raw <- view$to_data_frame(include_row_id = TRUE)
  n_orig <- nrow(df_raw)
  if (n_orig == 0L) {
    jaspNg::jasp_validation_error("No observations are available.")
  }

  all_cols <- unique(c(time_col, event_col, strata_cols, weights_col))
  all_cols <- all_cols[!is.na(all_cols) & nzchar(all_cols)]
  am <- .surv_make_alias_map(all_cols, data_or_view = view, prefix = "sv")

  time_lbl <- am$display_by_orig[[time_col]]
  time_vec <- jaspNg::jasp_coerce_numeric(df_raw[[time_col]], label = time_lbl,
                                          allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE)
  ev_vec   <- .surv_recode_event_status(df_raw[[event_col]], indicator = event_indicator,
                                        allow_ordinal_labels = TRUE)

  w_vec <- NULL
  if (!is.null(weights_col) && nzchar(weights_col)) {
    w_lbl <- am$display_by_orig[[weights_col]]
    w_vec <- jaspNg::jasp_coerce_numeric(df_raw[[weights_col]], label = w_lbl,
                                         allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = FALSE)
  }

  df_safe <- data.frame(
    .time  = time_vec,
    .event = ev_vec,
    stringsAsFactors = FALSE
  )
  names(df_safe) <- c(am$orig_to_safe[[time_col]], am$orig_to_safe[[event_col]])

  for (sc in strata_cols) {
    df_safe[[am$orig_to_safe[[sc]]]] <- jaspNg::jasp_to_factor(df_raw[[sc]])
  }
  if (!is.null(w_vec)) {
    df_safe[[am$orig_to_safe[[weights_col]]]] <- w_vec
  }

  keep <- stats::complete.cases(df_safe)
  missing_n <- as.integer(n_orig - sum(keep))
  df_safe <- df_safe[keep, , drop = FALSE]
  if (nrow(df_safe) == 0L) {
    jaspNg::jasp_validation_error("No observations remain after excluding missing values.")
  }

  # Drop unobserved factor levels after NA filtering while preserving original level order
  for (sc in strata_cols) {
    sc_safe <- am$orig_to_safe[[sc]]
    df_safe[[sc_safe]] <- droplevels(df_safe[[sc_safe]])
  }

  t_safe <- am$orig_to_safe[[time_col]]
  if (any(df_safe[[t_safe]] < 0)) {
    jaspNg::jasp_validation_error(sprintf("Variable '%s' contains negative values.", time_lbl))
  }

  # Expand integer frequency weights (matches Classic `.sanpWeightDataset`)
  if (!is.null(weights_col) && nzchar(weights_col)) {
    w_safe <- am$orig_to_safe[[weights_col]]
    w_int <- .surv_check_frequency_weights(df_safe[[w_safe]], label = am$display_by_orig[[weights_col]])
    df_safe <- df_safe[rep(seq_len(nrow(df_safe)), w_int), , drop = FALSE]
    rownames(df_safe) <- NULL
  }

  list(
    df_safe    = df_safe,
    am         = am,
    time_safe  = t_safe,
    event_safe = am$orig_to_safe[[event_col]],
    strata_safe = unname(am$orig_to_safe[strata_cols]),
    missing_n  = missing_n
  )
}

#' Cached Kaplan-Meier / Fleming-Harrington / Nelson-Aalen fit step.
.sanp_fit_km_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, time_col, event_col,
                                                                       event_indicator, strata_cols,
                                                                       weights_col, estimator) {
  jaspNg::jasp_with_sandbox_guards({
    prep <- .sanp_prepare_data(view, time_col, event_col, event_indicator, strata_cols, weights_col)
    df_safe <- prep$df_safe
    rhs <- if (length(prep$strata_safe) == 0L) "1" else paste(prep$strata_safe, collapse = " + ")
    lhs <- .surv_build_surv_expr("right", time_col = prep$time_safe, event_col = prep$event_safe)
    fm  <- .surv_as_formula(paste(lhs, "~", rhs))

    fit <- survival::survfit(formula = fm, data = df_safe, type = estimator)
    fit$call$formula <- fm

    # Extract summary table robustly (handles 1-stratum vector and multi-stratum matrix)
    tab_raw <- summary(fit)$table
    if (is.null(dim(tab_raw))) {
      tab_mat <- matrix(tab_raw, nrow = 1L, dimnames = list(NULL, names(tab_raw)))
    } else {
      tab_mat <- tab_raw
    }
    get_col <- function(nm) {
      if (nm %in% colnames(tab_mat)) as.numeric(tab_mat[, nm]) else rep(NA_real_, nrow(tab_mat))
    }
    summary_df <- data.frame(
      n                = as.integer(round(get_col("records"))),
      events           = as.integer(round(get_col("events"))),
      restrictedMean   = get_col("rmean"),
      restrictedMeanSe = get_col("se(rmean)"),
      median           = get_col("median"),
      lowerCI          = get_col("0.95LCL"),
      upperCI          = get_col("0.95UCL"),
      stringsAsFactors = FALSE
    )
    if (!is.null(fit$strata)) {
      strata_raw <- rownames(tab_mat) %||% names(fit$strata)
      summary_df$strata <- .surv_decode_strata_label(strata_raw, prep$am$safe_to_display)
      summary_df <- summary_df[, c("strata", "n", "events", "restrictedMean", "restrictedMeanSe",
                                   "median", "lowerCI", "upperCI"), drop = FALSE]
    }

    cens_df <- .surv_censoring_summary(df_safe, censoring_type = "right", event_col = prep$event_safe)

    list(
      fit             = jaspNg::jasp_strip_model_env(fit),
      summary_df      = summary_df,
      censoring_df    = cens_df,
      times           = as.numeric(df_safe[[prep$time_safe]]),
      safe_to_display = prep$am$safe_to_display,
      missing_n       = prep$missing_n,
      has_strata      = length(prep$strata_safe) > 0L
    )
  })
}

#' Cached single-test `survival::survdiff` step (looped outside per rho value).
.sanp_fit_survdiff_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, time_col, event_col,
                                                                             event_indicator, strata_cols,
                                                                             weights_col, rho) {
  jaspNg::jasp_with_sandbox_guards({
    prep <- .sanp_prepare_data(view, time_col, event_col, event_indicator, strata_cols, weights_col)
    rhs <- paste(prep$strata_safe, collapse = " + ")
    lhs <- .surv_build_surv_expr("right", time_col = prep$time_safe, event_col = prep$event_safe)
    fm  <- .surv_as_formula(paste(lhs, "~", rhs))

    sd_fit <- survival::survdiff(formula = fm, data = prep$df_safe, rho = as.numeric(rho))
    expected <- if (is.matrix(sd_fit$exp)) rowSums(sd_fit$exp) else sd_fit$exp
    df_val <- as.integer(max(0L, sum(expected > 0) - 1L))
    chisq_val <- as.numeric(sd_fit$chisq)
    p_val <- if (!is.null(sd_fit$pvalue)) {
      as.numeric(sd_fit$pvalue)
    } else if (df_val > 0L) {
      stats::pchisq(chisq_val, df = df_val, lower.tail = FALSE)
    } else {
      NA_real_
    }
    list(chisq = chisq_val, df = df_val, p = p_val)
  })
}

.sanp_life_table_times <- function(times, steps_type, steps_number, round_steps, from, size, to) {
  if (identical(steps_type, "quantiles")) {
    ts <- stats::quantile(times, probs = seq(0, 1, length.out = as.integer(steps_number)), names = FALSE)
    if (isTRUE(round_steps)) ts <- round(ts)
    return(unique(as.numeric(ts)))
  }
  if (identical(steps_type, "fixedSize")) {
    if (!is.finite(size) || size <= 0) {
      jaspNg::jasp_validation_error("Life table step size must be strictly positive.")
    }
    if (!is.finite(from) || !is.finite(to) || to < from) {
      jaspNg::jasp_validation_error("Life table 'To' time must be greater than or equal to 'From'.")
    }
    return(unique(as.numeric(seq(from = from, to = to, by = size))))
  }
  NULL
}

#' Non-Parametric Survival Analysis (Kaplan-Meier, Fleming-Harrington, Log-rank/Peto-Peto tests,
#' Life tables, and Vega-Lite v6 Survival / Risk / Cumulative Hazard / Log-Log plots).
#' @export
NonParametricSurvivalAnalysis <- jaspNg::jasp_analysis(
  "NonParametricSurvivalAnalysis",
  options    = NonParametricSurvivalAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  time_col   <- opts$time_to_event
  event_col  <- opts$event_status
  strata     <- as.character(opts$strata %||% character(0))
  strata     <- strata[nzchar(strata)]
  weights    <- opts$weights
  if (!is.null(weights) && !nzchar(weights)) weights <- NULL

  ready <- !is.null(time_col) && nzchar(time_col) && !is.null(event_col) && nzchar(event_col)

  # 1. Censoring Summary Table (optional)
  if (isTRUE(opts$censoring_summary)) {
    cens_cols <- list(
      jaspNg::jasp_col("type",  "",      "string"),
      jaspNg::jasp_col("count", "Count", "int")
    )
    if (!ready) {
      report$table("censoring_summary", "Censoring Summary", columns = cens_cols, rows = list())
    }
  }

  # Skeleton summary table when waiting for required variables
  ci_over <- "95% CI"
  km_cols <- list()
  if (length(strata) > 0L) {
    km_cols[[length(km_cols) + 1L]] <- jaspNg::jasp_col("strata", "Strata", "string")
  }
  km_cols <- c(km_cols, list(
    jaspNg::jasp_col("n",                "N",               "int"),
    jaspNg::jasp_col("events",           "Events",          "int"),
    jaspNg::jasp_col("restrictedMean",   "Restricted Mean", "number"),
    jaspNg::jasp_col("restrictedMeanSe", "Standard Error",  "number"),
    jaspNg::jasp_col("median",           "Median Survival", "number"),
    jaspNg::jasp_col("lowerCI",          "Lower",           "number", overtitle = ci_over),
    jaspNg::jasp_col("upperCI",          "Upper",           "number", overtitle = ci_over)
  ))

  if (!ready) {
    report$table("summary_table", "Kaplan-Meier Summary Table", columns = km_cols, rows = list())
    return(report)
  }

  # Projected column view so unrelated column edits hit CAS in <1 ms
  used_cols <- unique(c(time_col, event_col, strata, weights))
  view <- data$select(used_cols)

  km_res <- .sanp_fit_km_step(
    view            = view,
    time_col        = time_col,
    event_col       = event_col,
    event_indicator = opts$event_indicator,
    strata_cols     = strata,
    weights_col     = weights,
    estimator       = opts$estimator
  )

  # 1. Censoring Summary Table (populated)
  if (isTRUE(opts$censoring_summary)) {
    report$table(
      id      = "censoring_summary",
      title   = "Censoring Summary",
      columns = list(
        jaspNg::jasp_col("type",  "",      "string"),
        jaspNg::jasp_col("count", "Count", "int")
      ),
      rows    = km_res$censoring_df
    )
  }

  # 2. Kaplan-Meier Summary Table
  km_notes <- character(0)
  if (km_res$missing_n > 0L) {
    km_notes <- c(km_notes, sprintf("%d observations omitted due to missing values.", km_res$missing_n))
  }
  report$table(
    id        = "summary_table",
    title     = "Kaplan-Meier Summary Table",
    columns   = km_cols,
    rows      = km_res$summary_df,
    footnotes = km_notes
  )

  # 3. Equality Tests Table (looped outside per test for independent CAS keys!)
  want_tests <- isTRUE(opts$tests_log_rank) || isTRUE(opts$tests_peto_and_peto) || isTRUE(opts$tests_flemming_harrington)
  if (want_tests) {
    test_cols <- list(
      jaspNg::jasp_col("test",   "Test",       "string"),
      jaspNg::jasp_col("chiSqr", "Chi Square", "number"),
      jaspNg::jasp_col("df",     "df",         "int"),
      jaspNg::jasp_col("p",      "p",          "pvalue")
    )
    if (length(strata) == 0L) {
      report$table(
        id        = "tests_table",
        title     = "Tests Table",
        columns   = test_cols,
        rows      = list(),
        footnotes = c("At least one strata needs to be specified.")
      )
    } else {
      test_specs <- list()
      if (isTRUE(opts$tests_log_rank)) {
        test_specs[[length(test_specs) + 1L]] <- list(title = "Log-rank (Mantel-Haenszel)", rho = 0)
      }
      if (isTRUE(opts$tests_peto_and_peto)) {
        test_specs[[length(test_specs) + 1L]] <- list(title = "Peto and Peto", rho = 1)
      }
      if (isTRUE(opts$tests_flemming_harrington)) {
        test_specs[[length(test_specs) + 1L]] <- list(title = "Flemming-Harrington", rho = opts$tests_flemming_harrington_rho)
      }

      test_rows  <- list()
      test_notes <- character(0)
      for (ts in test_specs) {
        res <- tryCatch(
          .sanp_fit_survdiff_step(
            view            = view,
            time_col        = time_col,
            event_col       = event_col,
            event_indicator = opts$event_indicator,
            strata_cols     = strata,
            weights_col     = weights,
            rho             = ts$rho
          ),
          error = function(e) e
        )
        if (inherits(res, "error")) {
          test_notes <- c(test_notes, sprintf("Warning (%s): %s", ts$title, conditionMessage(res)))
        } else {
          test_rows[[length(test_rows) + 1L]] <- list(
            test   = jaspNg::jasp_cell_str(ts$title, default = ""),
            chiSqr = jaspNg::jasp_cell_num(res$chisq),
            df     = jaspNg::jasp_cell_int(res$df),
            p      = jaspNg::jasp_cell_num(res$p)
          )
        }
      }
      report$table(
        id        = "tests_table",
        title     = "Tests Table",
        columns   = test_cols,
        rows      = test_rows,
        footnotes = test_notes
      )
    }
  }

  # 4. Survival Plot (Vega-Lite v6 via jaspGraphsNg)
  if (isTRUE(opts$plot)) {
    plot_title <- switch(
      opts$plot_type,
      "survival"            = "Survival Plot",
      "risk"                = "Risk Plot",
      "cumulativeHazard"    = "Cumulative Hazard Plot",
      "complementaryLogLog" = "Complementary Log-Log Plot"
    )
    rt_opts <- list(
      n_risk       = isTRUE(opts$plot_risk_table_number_at_risk),
      cum_event    = isTRUE(opts$plot_risk_table_cumulative_number_of_observed_events),
      cum_censor   = isTRUE(opts$plot_risk_table_cumulative_number_of_censored_observations),
      int_event    = isTRUE(opts$plot_risk_table_number_of_events_in_time_interval),
      int_censor   = isTRUE(opts$plot_risk_table_number_of_censored_observations_in_time_interval),
      single_line  = isTRUE(opts$plot_risk_table_as_a_single_line)
    )
    spec <- .surv_plot_survival_curve(
      fit               = km_res$fit,
      safe_to_display   = km_res$safe_to_display,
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
    } else {
      report$callout("survival_plot_note", "No finite curve points are available for the selected plot transformation.", level = "warning")
    }
  }

  # 5. Life Table (optional)
  if (isTRUE(opts$life_table)) {
    lt_cols <- list(
      jaspNg::jasp_col("time",          "Time",           "number"),
      jaspNg::jasp_col("atRisk",        "At Risk",        "int"),
      jaspNg::jasp_col("events",        "Events",         "int"),
      jaspNg::jasp_col("survival",      "Survival",       "number"),
      jaspNg::jasp_col("standardError", "Standard Error", "number"),
      jaspNg::jasp_col("lowerCI",       "Lower",          "number", overtitle = ci_over),
      jaspNg::jasp_col("upperCI",       "Upper",          "number", overtitle = ci_over)
    )
    lt_times <- .sanp_life_table_times(
      times        = km_res$times,
      steps_type   = opts$life_table_steps_type,
      steps_number = opts$life_table_steps_number,
      round_steps  = opts$life_table_round_steps,
      from         = opts$life_table_steps_from,
      size         = opts$life_table_steps_size,
      to           = opts$life_table_steps_to
    )
    s_lt <- if (is.null(lt_times)) {
      summary(km_res$fit)
    } else {
      summary(km_res$fit, times = lt_times, extend = TRUE)
    }
    lt_df <- data.frame(
      time          = as.numeric(s_lt$time),
      atRisk        = as.integer(round(s_lt$n.risk)),
      events        = as.integer(round(s_lt$n.event)),
      survival      = as.numeric(s_lt$surv),
      standardError = as.numeric(s_lt$std.err),
      lowerCI       = if (!is.null(s_lt$lower)) as.numeric(s_lt$lower) else rep(NA_real_, length(s_lt$time)),
      upperCI       = if (!is.null(s_lt$upper)) as.numeric(s_lt$upper) else rep(NA_real_, length(s_lt$time)),
      stringsAsFactors = FALSE
    )

    if (is.null(s_lt$strata)) {
      report$table(id = "life_table", title = "Life Table", columns = lt_cols, rows = lt_df)
    } else {
      strata_dec <- .surv_decode_strata_label(as.character(s_lt$strata), km_res$safe_to_display)
      strata_ord <- unique(.surv_decode_strata_label(levels(s_lt$strata), km_res$safe_to_display))
      strata_ord <- strata_ord[strata_ord %in% strata_dec]
      children <- lapply(seq_along(strata_ord), function(i) {
        st <- strata_ord[i]
        sub_lt <- lt_df[strata_dec == st, , drop = FALSE]
        child_rep <- jaspNg::jasp_report()
        child_rep$table(
          id      = paste0("life_table_", i),
          title   = st,
          columns = lt_cols,
          rows    = sub_lt
        )
        child_rep$to_document()$nodes[[1L]]
      })
      report$section("life_table_section", "Life Table", children = children)
    }
  }

  report
}
