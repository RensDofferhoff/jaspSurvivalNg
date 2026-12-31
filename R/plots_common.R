# Reusable theme-free Vega-Lite v6 survival plot builders for `jaspSurvivalNg`
# (shared by Part 1 and Part 2 via `jaspGraphsNg`).
#
# Invariants:
#   - 100% theme-free VL6 specs (zero hardcoded fonts/backgrounds, zero `jasp_zoom`)
#   - `clip = TRUE` on every curve, ribbon, tick, point, rule, and text annotation
#   - `vl_text()` for text annotations (never `vl_t()`, which is temporal)
#   - Lazy `data.frame` values (enabling automatic Arrow IPC sidecars at > 3,000 rows)
#   - `as.list()` on 1-element discrete `vl_scale(domain/range)` so JSON emits arrays
#   - Consistent `color` encoding & `vl_resolve_scale/legend(color = "shared")` on
#     multi-series layered plots so compiled Vega specs always preserve legends

#' Extract tidy survival curve & censoring tick data from a `survival::survfit` object.
#' Prepends time 0 (`S(0) = 1`, `H(0) = 0`) per stratum so step curves start cleanly at 0.
.surv_extract_survfit_curves <- function(fit, safe_to_display = list(),
                                         plot_type = c("survival", "risk", "cumulativeHazard", "complementaryLogLog")) {
  plot_type <- match.arg(plot_type)
  s <- summary(fit, censored = TRUE, extend = TRUE)

  if (is.null(s$strata)) {
    strata_raw <- rep("Overall", length(s$time))
    strata_levels <- "Overall"
  } else {
    strata_chr <- as.character(s$strata)
    strata_raw <- .surv_decode_strata_label(strata_chr, safe_to_display)
    orig_lvls  <- levels(s$strata)
    strata_levels <- unique(.surv_decode_strata_label(orig_lvls, safe_to_display))
  }

  raw_df <- data.frame(
    time     = as.numeric(s$time),
    surv     = as.numeric(s$surv),
    lower    = if (!is.null(s$lower)) as.numeric(s$lower) else rep(NA_real_, length(s$time)),
    upper    = if (!is.null(s$upper)) as.numeric(s$upper) else rep(NA_real_, length(s$time)),
    cumhaz   = if (!is.null(s$cumhaz)) as.numeric(s$cumhaz) else -log(pmax(as.numeric(s$surv), .Machine$double.xmin)),
    n_risk   = as.numeric(s$n.risk),
    n_event  = as.numeric(s$n.event),
    n_censor = as.numeric(s$n.censor),
    stratum  = strata_raw,
    stringsAsFactors = FALSE
  )

  # Prepend time 0 anchor for each stratum when plot_type != complementaryLogLog
  pieces <- lapply(strata_levels, function(lv) {
    sub <- raw_df[raw_df$stratum == lv, , drop = FALSE]
    if (nrow(sub) == 0L) return(NULL)
    sub <- sub[order(sub$time), , drop = FALSE]
    if (plot_type != "complementaryLogLog" && min(sub$time, na.rm = TRUE) > 0) {
      t0 <- data.frame(
        time     = 0,
        surv     = 1,
        lower    = 1,
        upper    = 1,
        cumhaz   = 0,
        n_risk   = sub$n_risk[1L],
        n_event  = 0,
        n_censor = 0,
        stratum  = lv,
        stringsAsFactors = FALSE
      )
      sub <- rbind(t0, sub)
    }
    sub
  })
  df <- do.call(rbind, Filter(Negate(is.null), pieces))
  if (is.null(df) || nrow(df) == 0L) {
    return(list(curve = data.frame(), ticks = data.frame(), strata_levels = strata_levels))
  }

  # Transform estimate & confidence bounds according to `plot_type`
  if (plot_type == "survival") {
    df$estimate <- df$surv
    df$ci_lo    <- df$lower
    df$ci_hi    <- df$upper
    df$x        <- df$time
  } else if (plot_type == "risk") {
    df$estimate <- 1 - df$surv
    df$ci_lo    <- 1 - df$upper
    df$ci_hi    <- 1 - df$lower
    df$x        <- df$time
  } else if (plot_type == "cumulativeHazard") {
    df$estimate <- df$cumhaz
    df$ci_lo    <- ifelse(is.finite(df$upper) & df$upper > 0, -log(df$upper), NA_real_)
    df$ci_hi    <- ifelse(is.finite(df$lower) & df$lower > 0, -log(df$lower), NA_real_)
    df$x        <- df$time
  } else {
    # complementaryLogLog: log(-log(S(t))) vs log(t), valid for t > 0 and 0 < S(t) < 1
    df <- df[is.finite(df$time) & df$time > 0, , drop = FALSE]
    df$x <- log(df$time)
    cloglog <- function(p) ifelse(is.finite(p) & p > 0 & p < 1, log(-log(p)), NA_real_)
    df$estimate <- cloglog(df$surv)
    df$ci_lo    <- cloglog(df$upper)
    df$ci_hi    <- cloglog(df$lower)
  }

  df <- df[is.finite(df$x) & is.finite(df$estimate), , drop = FALSE]
  rownames(df) <- NULL
  ticks <- df[df$n_censor > 0, c("x", "time", "estimate", "stratum", "n_censor"), drop = FALSE]
  rownames(ticks) <- NULL

  list(curve = df, ticks = ticks, strata_levels = strata_levels)
}

#' Compute risk-table summary statistics at pretty time ticks from a `survival::survfit`.
.surv_compute_risk_table <- function(fit, safe_to_display = list(),
                                     time_breaks,
                                     show_at_risk = TRUE,
                                     show_cum_event = TRUE,
                                     show_cum_censor = FALSE,
                                     show_interval_event = FALSE,
                                     show_interval_censor = FALSE,
                                     single_line = FALSE) {
  stats_keys <- c(
    if (isTRUE(show_at_risk))         "n_risk",
    if (isTRUE(show_cum_event))       "cum_event",
    if (isTRUE(show_cum_censor))      "cum_censor",
    if (isTRUE(show_interval_event))  "int_event",
    if (isTRUE(show_interval_censor)) "int_censor"
  )
  if (length(stats_keys) == 0L || length(time_breaks) == 0L) return(NULL)

  stat_labels <- c(
    n_risk     = "At Risk",
    cum_event  = "Cum. Events",
    cum_censor = "Cum. Censored",
    int_event  = "Events",
    int_censor = "Censored"
  )

  s_all <- summary(fit, censored = TRUE)
  if (is.null(s_all$strata)) {
    raw_strata <- rep("Overall", length(s_all$time))
    strata_levels <- "Overall"
  } else {
    raw_strata <- .surv_decode_strata_label(as.character(s_all$strata), safe_to_display)
    strata_levels <- unique(.surv_decode_strata_label(levels(s_all$strata), safe_to_display))
  }

  s_at <- summary(fit, times = time_breaks, extend = TRUE)
  if (is.null(s_at$strata)) {
    at_strata <- rep("Overall", length(s_at$time))
  } else {
    at_strata <- .surv_decode_strata_label(as.character(s_at$strata), safe_to_display)
  }

  rows <- list()
  row_order <- character(0)
  multi_strata <- length(strata_levels) > 1L

  for (lv in strata_levels) {
    idx_all <- which(raw_strata == lv)
    t_all   <- s_all$time[idx_all]
    ev_all  <- s_all$n.event[idx_all]
    ce_all  <- s_all$n.censor[idx_all]

    idx_at <- which(at_strata == lv)
    # Match exact requested time_breaks
    n_risk_vec <- vapply(time_breaks, function(tb) {
      m <- idx_at[abs(s_at$time[idx_at] - tb) <= 1e-9]
      if (length(m) > 0L) as.integer(round(s_at$n.risk[m[1L]])) else 0L
    }, integer(1L))

    cum_ev_vec <- vapply(time_breaks, function(tb) as.integer(round(sum(ev_all[t_all <= tb]))), integer(1L))
    cum_ce_vec <- vapply(time_breaks, function(tb) as.integer(round(sum(ce_all[t_all <= tb]))), integer(1L))
    int_ev_vec <- c(cum_ev_vec[1L], diff(cum_ev_vec))
    int_ce_vec <- c(cum_ce_vec[1L], diff(cum_ce_vec))

    vals_map <- list(
      n_risk     = n_risk_vec,
      cum_event  = cum_ev_vec,
      cum_censor = cum_ce_vec,
      int_event  = int_ev_vec,
      int_censor = int_ce_vec
    )

    if (isTRUE(single_line)) {
      lbl <- if (multi_strata) lv else paste(stat_labels[stats_keys], collapse = " / ")
      row_order <- c(row_order, lbl)
      cell_txt <- vapply(seq_along(time_breaks), function(k) {
        paste(vapply(stats_keys, function(sk) as.character(vals_map[[sk]][k]), character(1L)), collapse = " / ")
      }, character(1L))
      rows[[length(rows) + 1L]] <- data.frame(
        x         = as.numeric(time_breaks),
        row_label = rep(lbl, length(time_breaks)),
        label     = cell_txt,
        stringsAsFactors = FALSE
      )
    } else {
      for (sk in stats_keys) {
        lbl <- if (multi_strata) sprintf("%s — %s", lv, stat_labels[[sk]]) else stat_labels[[sk]]
        row_order <- c(row_order, lbl)
        rows[[length(rows) + 1L]] <- data.frame(
          x         = as.numeric(time_breaks),
          row_label = rep(lbl, length(time_breaks)),
          label     = as.character(vals_map[[sk]]),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  list(df = df, row_order = unique(row_order))
}

#' Build a native theme-free Vega-Lite v6 Survival / Risk / Cumulative Hazard /
#' Complementary Log-Log plot (Kaplan-Meier, Nelson-Aalen, or Cox baseline/stratified),
#' with optional CI step ribbons, censoring ticks, quantile drop lines, and risk table.
.surv_plot_survival_curve <- function(fit,
                                      safe_to_display = list(),
                                      plot_type = c("survival", "risk", "cumulativeHazard", "complementaryLogLog"),
                                      show_ci = TRUE,
                                      show_censor_ticks = TRUE,
                                      add_quantile = FALSE,
                                      quantile_value = 0.5,
                                      show_risk_table = FALSE,
                                      risk_table_opts = list(),
                                      legend_pos = "bottom",
                                      color_palette = "colorblind",
                                      width = 480L,
                                      height = 340L) {
  plot_type <- match.arg(plot_type)
  ext <- .surv_extract_survfit_curves(fit, safe_to_display = safe_to_display, plot_type = plot_type)
  df <- ext$curve
  if (nrow(df) == 0L) {
    return(NULL)
  }

  strata_levels <- ext$strata_levels
  strata_levels <- strata_levels[strata_levels %in% unique(df$stratum)]
  multi_strata  <- length(strata_levels) > 1L

  x_title <- if (plot_type == "complementaryLogLog") "log(Time)" else "Time"
  y_title <- switch(
    plot_type,
    "survival"            = "Survival Probability",
    "risk"                = "Cumulative Risk (1 - S(t))",
    "cumulativeHazard"    = "Cumulative Hazard",
    "complementaryLogLog" = "log(-log(S(t)))"
  )

  # X scale domain & pretty ticks (shared with risk table when enabled)
  x_rng <- range(df$x, na.rm = TRUE)
  if (!is.finite(x_rng[1L]) || !is.finite(x_rng[2L])) x_rng <- c(0, 1)
  if (plot_type != "complementaryLogLog") {
    x_rng[1L] <- min(0, x_rng[1L])
  }
  if (x_rng[2L] <= x_rng[1L]) x_rng[2L] <- x_rng[1L] + 1
  x_breaks <- jaspGraphsNg::jg_pretty_breaks(x_rng[1L], x_rng[2L], n = 6L)
  if (plot_type != "complementaryLogLog") {
    x_breaks <- x_breaks[x_breaks >= 0]
    if (length(x_breaks) == 0L) x_breaks <- c(0, x_rng[2L])
  }
  x_dom <- range(c(x_rng, x_breaks))
  x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = (plot_type != "complementaryLogLog"))

  # Y scale domain (trimmed for cumhaz / cloglog when CI is huge, bounded [0, 1] for survival/risk)
  if (plot_type %in% c("survival", "risk")) {
    y_dom <- c(0, 1)
    y_scale <- jaspGraphsNg::vl_scale(domain = y_dom, zero = TRUE)
  } else {
    y_rng <- if (isTRUE(show_ci)) {
      .surv_plot_estimate_range(
        estimate   = df$estimate,
        l_ci       = df$ci_lo,
        u_ci       = df$ci_hi,
        bounded    = FALSE,
        trim_lower = (plot_type == "complementaryLogLog"),
        at         = df$x,
        group      = df$stratum
      )
    } else {
      range(df$estimate, na.rm = TRUE)
    }
    if (!all(is.finite(y_rng))) y_rng <- c(0, 1)
    if (y_rng[2L] <= y_rng[1L]) y_rng <- y_rng + c(-0.5, 0.5)
    y_breaks <- jaspGraphsNg::jg_pretty_breaks(y_rng[1L], y_rng[2L], n = 5L)
    y_dom <- range(c(y_rng, y_breaks))
    y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = (plot_type == "cumulativeHazard"))
  }

  x_enc <- jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale)
  y_enc <- jaspGraphsNg::vl_q("estimate", title = y_title, scale = y_scale)

  # Color scale & legend (consistent across ALL layers so multi-series legends never drop)
  pal_scale <- jaspGraphsNg::jg_discrete_color_scale(strata_levels, palette_name = color_palette)
  leg_obj <- .surv_make_legend("Strata", legend_pos = legend_pos, show = multi_strata)
  col_enc <- if (multi_strata) {
    jaspGraphsNg::vl_n(
      "stratum",
      title  = "Strata",
      sort   = as.list(strata_levels),
      scale  = pal_scale,
      legend = leg_obj
    )
  } else {
    NULL
  }

  layers <- list()

  # 1. Step-after CI ribbon layer
  if (isTRUE(show_ci)) {
    ci_df <- df[is.finite(df$ci_lo) & is.finite(df$ci_hi), c("x", "ci_lo", "ci_hi", "stratum"), drop = FALSE]
    if (nrow(ci_df) > 0L) {
      # Clamp ribbon coordinates to y_dom so clipping stays clean
      ci_df$ci_lo <- pmax(y_dom[1L], pmin(y_dom[2L], ci_df$ci_lo))
      ci_df$ci_hi <- pmax(y_dom[1L], pmin(y_dom[2L], ci_df$ci_hi))
      rib <- jaspGraphsNg::vl_chart(ci_df) |>
        jaspGraphsNg::vl_mark_area(interpolate = "step-after", opacity = 0.18, clip = TRUE)
      if (multi_strata) {
        rib <- rib |> jaspGraphsNg::vl_encode(
          x     = x_enc,
          y     = jaspGraphsNg::vl_q("ci_lo", title = y_title, scale = y_scale),
          y2    = jaspGraphsNg::vl_field("ci_hi"),
          color = col_enc
        )
      } else {
        rib <- rib |> jaspGraphsNg::vl_encode(
          x  = x_enc,
          y  = jaspGraphsNg::vl_q("ci_lo", title = y_title, scale = y_scale),
          y2 = jaspGraphsNg::vl_field("ci_hi")
        )
      }
      layers[[length(layers) + 1L]] <- rib
    }
  }

  # 2. Step-after survival curve layer
  line_layer <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 2, clip = TRUE)
  if (multi_strata) {
    line_layer <- line_layer |> jaspGraphsNg::vl_encode(
      x       = x_enc,
      y       = y_enc,
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("stratum:N", title = "Strata"),
        jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
        jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_title),
        jaspGraphsNg::vl_tooltip("n_risk:Q", format = "d", title = "At Risk")
      )
    )
  } else {
    line_layer <- line_layer |> jaspGraphsNg::vl_encode(
      x       = x_enc,
      y       = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
        jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_title),
        jaspGraphsNg::vl_tooltip("n_risk:Q", format = "d", title = "At Risk")
      )
    )
  }
  layers[[length(layers) + 1L]] <- line_layer

  # 3. Censoring tick marks
  if (isTRUE(show_censor_ticks) && nrow(ext$ticks) > 0L) {
    tick_layer <- jaspGraphsNg::vl_chart(ext$ticks) |>
      jaspGraphsNg::vl_mark_tick(thickness = 1.5, size = 8, orient = "vertical", clip = TRUE)
    if (multi_strata) {
      tick_layer <- tick_layer |> jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("stratum:N", title = "Strata"),
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Censored Time"),
          jaspGraphsNg::vl_tooltip("n_censor:Q", format = "d", title = "Censored")
        )
      )
    } else {
      tick_layer <- tick_layer |> jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Censored Time"),
          jaspGraphsNg::vl_tooltip("n_censor:Q", format = "d", title = "Censored")
        )
      )
    }
    layers[[length(layers) + 1L]] <- tick_layer
  }

  # 4. Quantile reference line(s)
  if (isTRUE(add_quantile)) {
    p_q <- as.numeric(quantile_value)
    if (is.finite(p_q) && p_q > 0 && p_q < 1) {
      y_q <- switch(
        plot_type,
        "survival"            = 1 - p_q,
        "risk"                = p_q,
        "cumulativeHazard"    = -log1p(-p_q),
        "complementaryLogLog" = log(-log1p(-p_q))
      )
      if (is.finite(y_q) && y_q >= y_dom[1L] && y_q <= y_dom[2L]) {
        h_df <- data.frame(y_q = y_q)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(h_df) |>
          jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.2, opacity = 0.65, clip = TRUE) |>
          jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y_q", title = y_title, scale = y_scale))

        # Drop vertical quantile lines where each stratum crosses S(t) <= 1 - p_q
        q_res <- tryCatch(stats::quantile(fit, probs = p_q, conf.int = FALSE), error = function(e) NULL)
        q_times <- if (is.matrix(q_res)) as.numeric(q_res[, 1L]) else as.numeric(q_res)
        q_times <- q_times[is.finite(q_times)]
        if (plot_type == "complementaryLogLog") {
          q_times <- log(q_times[q_times > 0])
        }
        q_times <- q_times[is.finite(q_times) & q_times >= x_dom[1L] & q_times <= x_dom[2L]]
        if (length(q_times) > 0L) {
          v_df <- data.frame(x_q = q_times, y_lo = rep(y_dom[1L], length(q_times)), y_hi = rep(y_q, length(q_times)))
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(v_df) |>
            jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.2, opacity = 0.65, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x  = jaspGraphsNg::vl_q("x_q", title = x_title, scale = x_scale),
              y  = jaspGraphsNg::vl_q("y_lo", title = y_title, scale = y_scale),
              y2 = jaspGraphsNg::vl_field("y_hi")
            )
        }
      }
    }
  }

  main_chart <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (multi_strata) {
    main_chart <- main_chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }

  # 5. Optional Risk Table stacked below via `vl_vconcat` (for non-log-time curves)
  if (isTRUE(show_risk_table) && plot_type != "complementaryLogLog") {
    rt <- .surv_compute_risk_table(
      fit                  = fit,
      safe_to_display      = safe_to_display,
      time_breaks          = x_breaks,
      show_at_risk         = isTRUE(risk_table_opts$n_risk %||% TRUE),
      show_cum_event       = isTRUE(risk_table_opts$cum_event %||% TRUE),
      show_cum_censor      = isTRUE(risk_table_opts$cum_censor %||% FALSE),
      show_interval_event  = isTRUE(risk_table_opts$int_event %||% FALSE),
      show_interval_censor = isTRUE(risk_table_opts$int_censor %||% FALSE),
      single_line          = isTRUE(risk_table_opts$single_line %||% FALSE)
    )
    if (!is.null(rt) && nrow(rt$df) > 0L) {
      rt_height <- max(54L, as.integer(22L * length(rt$row_order)))
      rt_chart <- jaspGraphsNg::vl_chart(rt$df) |>
        jaspGraphsNg::vl_mark_text(fontSize = 10, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q(
            "x",
            title = NULL,
            scale = x_scale,
            axis  = jaspGraphsNg::vl_axis(values = as.list(as.numeric(x_breaks)), grid = FALSE, domain = FALSE, ticks = FALSE, labels = FALSE)
          ),
          y    = jaspGraphsNg::vl_n(
            "row_label",
            title = NULL,
            sort  = as.list(rt$row_order),
            axis  = jaspGraphsNg::vl_axis(grid = FALSE, domain = FALSE, ticks = FALSE)
          ),
          text = jaspGraphsNg::vl_text("label")
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = rt_height)

      return(jaspGraphsNg::vl_vconcat(main_chart, rt_chart))
    }
  }

  main_chart
}

#' Build a native theme-free Vega-Lite v6 Schoenfeld Proportional Hazards plot
#' (`Beta(t)` smooth spline + CI ribbon + residuals vs transformed time).
.surv_plot_schoenfeld <- function(zph, var_index, term_label,
                                  width = 450L, height = 320L) {
  smooth_obj <- .surv_with_null_pdf(try(graphics::plot(zph, plot = FALSE, var = var_index), silent = TRUE))
  if (inherits(smooth_obj, "try-error") || is.null(smooth_obj$x) || is.null(smooth_obj$y)) {
    return(NULL)
  }

  pts_x <- as.numeric(zph$x)
  pts_y <- as.numeric(zph$y[, var_index])
  if (identical(zph$transform, "log")) {
    pts_x <- exp(pts_x)
  }

  pred_x  <- as.numeric(smooth_obj$x)
  pred_y  <- as.numeric(smooth_obj$y[, 1L])
  pred_lo <- as.numeric(smooth_obj$y[, 2L])
  pred_hi <- as.numeric(smooth_obj$y[, 3L])

  y_rng <- .surv_plot_estimate_range(
    estimate   = c(pts_y, pred_y),
    l_ci       = pred_lo,
    u_ci       = pred_hi,
    bounded    = FALSE,
    trim_lower = TRUE,
    at         = pred_x
  )
  y_breaks <- jaspGraphsNg::jg_pretty_breaks(y_rng[1L], y_rng[2L], n = 5L)
  y_dom <- range(c(y_rng, y_breaks))
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE)

  x_dom <- range(c(pts_x, pred_x), na.rm = TRUE)
  if (!all(is.finite(x_dom)) || diff(x_dom) <= 0) x_dom <- c(0, 1)
  x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = FALSE)

  # Map x-axis ticks to original time scale when feasible
  indx <- !duplicated(pts_x) & is.finite(pts_x) & is.finite(zph$time)
  x_axis <- if (sum(indx) >= 2L) {
    apr <- stats::approx(pts_x[indx], zph$time[indx], xout = seq(min(pts_x[indx]), max(pts_x[indx]), length.out = 5L))
    # Build Vega labelExpr mapping approximate transformed-x tick values to original times
    tick_x <- as.numeric(apr$x)
    tick_lbl <- format(signif(apr$y, 3), trim = TRUE)
    expr_parts <- vapply(seq_along(tick_x), function(k) {
      sprintf("abs(datum.value - %s) < 1e-4 ? '%s'", format(tick_x[k], digits = 8), tick_lbl[k])
    }, character(1L))
    lbl_expr <- paste0(paste(expr_parts, collapse = " : "), " : format(datum.value, '.2f')")
    jaspGraphsNg::vl_axis(values = as.list(tick_x), labelExpr = lbl_expr, title = "Time")
  } else {
    jaspGraphsNg::vl_axis(title = "Time")
  }

  x_enc <- jaspGraphsNg::vl_q("x", title = "Time", scale = x_scale, axis = x_axis)
  y_lbl <- sprintf("Beta(t) for %s", jaspNg::jasp_decode(term_label))

  rib_df <- data.frame(
    x  = pred_x,
    lo = pmax(y_dom[1L], pmin(y_dom[2L], pred_lo)),
    hi = pmax(y_dom[1L], pmin(y_dom[2L], pred_hi))
  )
  rib_df <- rib_df[is.finite(rib_df$x) & is.finite(rib_df$lo) & is.finite(rib_df$hi), , drop = FALSE]

  line_df <- data.frame(x = pred_x, y = pred_y)
  line_df <- line_df[is.finite(line_df$x) & is.finite(line_df$y), , drop = FALSE]

  pts_df <- data.frame(x = pts_x, y = pts_y, time = as.numeric(zph$time))
  pts_df <- pts_df[is.finite(pts_df$x) & is.finite(pts_df$y), , drop = FALSE]

  layers <- list()
  if (nrow(rib_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rib_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lo", title = y_lbl, scale = y_scale),
        y2 = jaspGraphsNg::vl_field("hi")
      )
  }

  if (y_dom[1L] <= 0 && y_dom[2L] >= 0) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y0 = 0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.1, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = y_lbl, scale = y_scale))
  }

  if (nrow(line_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(line_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale)
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 42, opacity = 0.78, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Scaled Schoenfeld")
      )
    )

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a native theme-free Vega-Lite v6 diagnostic residual scatter plot
#' (supports numeric X or categorical factor X with deterministic jitter and `_row_id` selection).
.surv_plot_residuals_scatter <- function(x, y, x_label, y_label,
                                         row_ids = NULL,
                                         zero_line = TRUE,
                                         width = 450L, height = 320L) {
  x_lbl <- jaspNg::jasp_decode(x_label)
  y_lbl <- jaspNg::jasp_decode(y_label)
  is_cat <- is.factor(x) || is.character(x)

  y_num <- as.numeric(y)
  keep <- if (is_cat) !is.na(x) & is.finite(y_num) else is.finite(as.numeric(x)) & is.finite(y_num)
  if (!any(keep)) return(NULL)

  y_num <- y_num[keep]
  rids <- if (!is.null(row_ids) && length(row_ids) == length(y)) as.integer(row_ids[keep]) else NULL
  selectable <- !is.null(rids)

  y_rng <- range(y_num)
  if (isTRUE(zero_line)) y_rng <- range(c(y_rng, 0))
  y_pad <- if (diff(y_rng) > 0) 0.05 * diff(y_rng) else 1
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(c(y_rng[1L] - y_pad, y_rng[2L] + y_pad)), zero = FALSE)

  layers <- list()
  if (isTRUE(zero_line)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y0 = 0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.1, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = y_lbl, scale = y_scale))
  }

  if (is_cat) {
    x_fac <- .surv_to_factor(x[keep], observed_only = TRUE)
    lvls <- levels(x_fac)
    # Deterministic small horizontal jitter in [-0.12, 0.12] around integer level positions
    idx_pos <- as.numeric(x_fac)
    jit <- if (length(idx_pos) > 1L) {
      ((seq_along(idx_pos) * 0.61803398875) %% 1 - 0.5) * 0.24
    } else {
      0
    }
    pts_df <- data.frame(
      x_pos = idx_pos + jit,
      x_cat = as.character(x_fac),
      y     = y_num,
      stringsAsFactors = FALSE
    )
    if (selectable) pts_df[["_row_id"]] <- rids

    tick_vals <- seq_along(lvls)
    expr_parts <- vapply(tick_vals, function(k) {
      esc <- gsub("'", "\\\\'", lvls[k], fixed = TRUE)
      sprintf("datum.value == %d ? '%s'", k, esc)
    }, character(1L))
    lbl_expr <- paste0(paste(expr_parts, collapse = " : "), " : ''")
    x_enc <- jaspGraphsNg::vl_q(
      "x_pos",
      title = x_lbl,
      scale = jaspGraphsNg::vl_scale(domain = as.numeric(c(0.5, length(lvls) + 0.5)), zero = FALSE),
      axis  = jaspGraphsNg::vl_axis(values = as.list(as.numeric(tick_vals)), labelExpr = lbl_expr, title = x_lbl)
    )
    pt_layer <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_circle(size = 46, opacity = 0.82, clip = TRUE)
    if (selectable) {
      pt_layer <- pt_layer |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
        jaspGraphsNg::vl_encode(
          x       = x_enc,
          y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
          opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.2),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
          )
        )
    } else {
      pt_layer <- pt_layer |>
        jaspGraphsNg::vl_encode(
          x       = x_enc,
          y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
          )
        )
    }
    layers[[length(layers) + 1L]] <- pt_layer
  } else {
    x_num <- as.numeric(x[keep])
    pts_df <- data.frame(x = x_num, y = y_num)
    if (selectable) pts_df[["_row_id"]] <- rids
    x_enc <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    pt_layer <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_circle(size = 46, opacity = 0.82, clip = TRUE)
    if (selectable) {
      pt_layer <- pt_layer |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
        jaspGraphsNg::vl_encode(
          x       = x_enc,
          y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
          opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.2),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
          )
        )
    } else {
      pt_layer <- pt_layer |>
        jaspGraphsNg::vl_encode(
          x       = x_enc,
          y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
          )
        )
    }
    layers[[length(layers) + 1L]] <- pt_layer
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a native theme-free Vega-Lite v6 residual histogram via `jaspGraphsNg::jg_histogram`.
.surv_plot_residuals_histogram <- function(values, x_label = "Residuals",
                                           width = 450L, height = 320L) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return(NULL)
  jaspGraphsNg::jg_histogram(
    values       = vals,
    x_label      = jaspNg::jasp_decode(x_label),
    show_density = FALSE,
    width        = as.integer(width),
    height       = as.integer(height)
  )
}

#' Build a native theme-free Vega-Lite v6 non-parametric Mean Cumulative Function (MCF)
#' step-after curve plot (compatible with `ReliaGrowR::mcf()` outputs).
.surv_plot_mcf <- function(time, mcf, lower = NULL, upper = NULL, group = NULL,
                           group_order = NULL,
                           x_label = "Time",
                           y_label = "Mean Cumulative Function",
                           color_palette = "colorblind",
                           legend_pos = "right",
                           width = 480L, height = 320L) {
  df <- data.frame(
    time = as.numeric(time),
    mcf  = as.numeric(mcf),
    lo   = if (!is.null(lower)) as.numeric(lower) else rep(NA_real_, length(time)),
    hi   = if (!is.null(upper)) as.numeric(upper) else rep(NA_real_, length(time)),
    grp  = if (!is.null(group)) as.character(group) else rep("Overall", length(time)),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$time) & is.finite(df$mcf), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)

  lvls <- if (!is.null(group_order)) as.character(group_order) else unique(df$grp)
  lvls <- lvls[lvls %in% unique(df$grp)]
  multi <- length(lvls) > 1L

  x_enc <- jaspGraphsNg::vl_q("time", title = jaspNg::jasp_decode(x_label), scale = jaspGraphsNg::vl_scale(zero = TRUE))
  y_enc <- jaspGraphsNg::vl_q("mcf", title = jaspNg::jasp_decode(y_label), scale = jaspGraphsNg::vl_scale(zero = TRUE))
  pal_scale <- jaspGraphsNg::jg_discrete_color_scale(lvls, palette_name = color_palette)
  leg_obj <- .surv_make_legend("Group", legend_pos = legend_pos, show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("grp", title = "Group", sort = as.list(lvls), scale = pal_scale, legend = leg_obj)
  } else {
    NULL
  }

  layers <- list()
  ci_df <- df[is.finite(df$lo) & is.finite(df$hi), , drop = FALSE]
  if (nrow(ci_df) > 0L) {
    rib <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_area(interpolate = "step-after", opacity = 0.18, clip = TRUE)
    if (multi) {
      rib <- rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo", title = jaspNg::jasp_decode(y_label)), y2 = jaspGraphsNg::vl_field("hi"), color = col_enc)
    } else {
      rib <- rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo", title = jaspNg::jasp_decode(y_label)), y2 = jaspGraphsNg::vl_field("hi"))
    }
    layers[[length(layers) + 1L]] <- rib
  }

  ln <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 2, clip = TRUE)
  if (multi) {
    ln <- ln |> jaspGraphsNg::vl_encode(
      x = x_enc, y = y_enc, color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("grp:N", title = "Group"),
        jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_label),
        jaspGraphsNg::vl_tooltip("mcf:Q", format = ".4f", title = y_label)
      )
    )
  } else {
    ln <- ln |> jaspGraphsNg::vl_encode(
      x = x_enc, y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_label),
        jaspGraphsNg::vl_tooltip("mcf:Q", format = ".4f", title = y_label)
      )
    )
  }
  layers[[length(layers) + 1L]] <- ln

  chart <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (multi) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  chart
}

#' Build a native theme-free Vega-Lite v6 Recurrent Events prediction curve plot
#' (supporting single/merged subgroups, 2-sided ribbons or 1-sided bound lines,
#' singleton points, observed cumulative overlay, piecewise breakpoints, forecast rules,
#' and linear or log X/Y scales).
.surv_plot_recurrent_prediction <- function(data,
                                            subgroup_order,
                                            x_label = "Time",
                                            y_label = "Cumulative Events",
                                            show_ci = TRUE,
                                            ci_direction = "twoSided",
                                            observed_df = NULL,
                                            breakpoints = numeric(0),
                                            forecast_times = NULL,
                                            x_scale_type = "none",
                                            y_scale_type = "none",
                                            is_probability = FALSE,
                                            color_palette = "colorblind",
                                            legend_pos = "right",
                                            width = 500L, height = 340L) {
  df <- data
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  if (identical(x_scale_type, "log")) {
    df <- df[is.finite(df$time) & df$time > 0, , drop = FALSE]
  }
  if (identical(y_scale_type, "log")) {
    df <- df[is.finite(df$estimate) & df$estimate > 0, , drop = FALSE]
    if (nrow(df) == 0L) {
      jaspNg::jasp_validation_error("No finite positive predictions remain after the selected log transformation.")
    }
    df$lower[!is.finite(df$lower) | df$lower <= 0] <- NA_real_
    df$upper[!is.finite(df$upper) | df$upper <= 0] <- NA_real_
  }
  if (nrow(df) == 0L) return(NULL)

  lvls <- as.character(subgroup_order)
  lvls <- lvls[lvls %in% unique(as.character(df$subgroup))]
  multi <- length(lvls) > 1L

  x_lbl <- jaspNg::jasp_decode(x_label)
  y_lbl <- jaspNg::jasp_decode(y_label)

  x_sc <- if (identical(x_scale_type, "log")) {
    jaspGraphsNg::vl_scale(type = "log")
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }
  y_sc <- if (identical(y_scale_type, "log")) {
    jaspGraphsNg::vl_scale(type = "log")
  } else if (isTRUE(is_probability)) {
    jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }

  x_enc <- jaspGraphsNg::vl_q("time", title = x_lbl, scale = x_sc)
  y_enc <- jaspGraphsNg::vl_q("estimate", title = y_lbl, scale = y_sc)

  pal_scale <- jaspGraphsNg::jg_discrete_color_scale(lvls, palette_name = color_palette)
  leg_obj <- .surv_make_legend("Subgroup", legend_pos = legend_pos, show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("subgroup", title = "Subgroup", sort = as.list(lvls), scale = pal_scale, legend = leg_obj)
  } else {
    NULL
  }

  # Partition single-timepoint vs multi-timepoint subgroups
  n_uniq <- tapply(df$time, df$subgroup, function(v) length(unique(v)))
  single_grps <- names(n_uniq)[n_uniq == 1L]
  curve_df  <- df[!(df$subgroup %in% single_grps), , drop = FALSE]
  single_df <- df[df$subgroup %in% single_grps, , drop = FALSE]

  layers <- list()

  # 1. Confidence intervals (ribbon for two-sided, dashed line for one-sided)
  if (isTRUE(show_ci)) {
    if (nrow(curve_df) > 0L) {
      if (identical(ci_direction, "twoSided")) {
        rib_df <- curve_df[is.finite(curve_df$lower) & is.finite(curve_df$upper), , drop = FALSE]
        if (nrow(rib_df) > 0L) {
          rib <- jaspGraphsNg::vl_chart(rib_df) |>
            jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE)
          if (multi) {
            rib <- rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("upper"), color = col_enc)
          } else {
            rib <- rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("upper"))
          }
          layers[[length(layers) + 1L]] <- rib
        }
      } else {
        bcol <- if (identical(ci_direction, "lower")) "lower" else "upper"
        bnd_df <- curve_df[is.finite(curve_df[[bcol]]), , drop = FALSE]
        if (nrow(bnd_df) > 0L) {
          bnd_df$bound_val <- bnd_df[[bcol]]
          bl <- jaspGraphsNg::vl_chart(bnd_df) |>
            jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE)
          if (multi) {
            bl <- bl |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("bound_val", title = y_lbl, scale = y_sc), color = col_enc)
          } else {
            bl <- bl |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("bound_val", title = y_lbl, scale = y_sc))
          }
          layers[[length(layers) + 1L]] <- bl
        }
      }
    }
    if (nrow(single_df) > 0L) {
      s_ci <- single_df
      if (identical(ci_direction, "twoSided")) {
        s_ci <- s_ci[is.finite(s_ci$lower) & is.finite(s_ci$upper), , drop = FALSE]
        if (nrow(s_ci) > 0L) {
          eb <- jaspGraphsNg::vl_chart(s_ci) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, clip = TRUE)
          if (multi) {
            eb <- eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("upper"), color = col_enc)
          } else {
            eb <- eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("upper"))
          }
          layers[[length(layers) + 1L]] <- eb
        }
      } else {
        bcol <- if (identical(ci_direction, "lower")) "lower" else "upper"
        s_ci <- s_ci[is.finite(s_ci[[bcol]]), , drop = FALSE]
        if (nrow(s_ci) > 0L) {
          s_ci$bound_val <- s_ci[[bcol]]
          eb <- jaspGraphsNg::vl_chart(s_ci) |>
            jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), strokeWidth = 1.4, clip = TRUE)
          if (multi) {
            eb <- eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("estimate", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("bound_val"), color = col_enc)
          } else {
            eb <- eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("estimate", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("bound_val"))
          }
          layers[[length(layers) + 1L]] <- eb
        }
      }
    }
  }

  # 2. Piecewise change-point vertical dotted lines
  bp <- as.numeric(breakpoints)
  bp <- bp[is.finite(bp)]
  if (identical(x_scale_type, "log")) bp <- bp[bp > 0]
  if (length(bp) > 0L) {
    bp_df <- data.frame(time = unique(bp))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bp_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(2, 3), strokeWidth = 1.2, opacity = 0.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc)
  }

  # 3. Forecast boundary vertical dashed line(s)
  if (!is.null(forecast_times) && nrow(forecast_times) > 0L) {
    fc_df <- forecast_times[is.finite(forecast_times$time), , drop = FALSE]
    if (identical(x_scale_type, "log")) fc_df <- fc_df[fc_df$time > 0, , drop = FALSE]
    if (nrow(fc_df) > 0L) {
      fc_layer <- jaspGraphsNg::vl_chart(fc_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.3, opacity = 0.65, clip = TRUE)
      if (multi) {
        fc_layer <- fc_layer |> jaspGraphsNg::vl_encode(x = x_enc, color = col_enc)
      } else {
        fc_layer <- fc_layer |> jaspGraphsNg::vl_encode(x = x_enc)
      }
      layers[[length(layers) + 1L]] <- fc_layer
    }
  }

  # 4. Main fitted curve & singleton point estimates
  if (nrow(curve_df) > 0L) {
    ln <- jaspGraphsNg::vl_chart(curve_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE)
    if (multi) {
      ln <- ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("subgroup:N", title = "Subgroup"),
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    } else {
      ln <- ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    }
    layers[[length(layers) + 1L]] <- ln
  }
  if (nrow(single_df) > 0L) {
    sp <- jaspGraphsNg::vl_chart(single_df) |>
      jaspGraphsNg::vl_mark_circle(size = 56, clip = TRUE)
    if (multi) {
      sp <- sp |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc)
    } else {
      sp <- sp |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
    layers[[length(layers) + 1L]] <- sp
  }

  # 5. Optional observed cumulative data points
  if (!is.null(observed_df) && nrow(observed_df) > 0L) {
    obs <- observed_df[is.finite(observed_df$time) & is.finite(observed_df$estimate), , drop = FALSE]
    if (identical(x_scale_type, "log")) obs <- obs[obs$time > 0, , drop = FALSE]
    if (identical(y_scale_type, "log")) obs <- obs[obs$estimate > 0, , drop = FALSE]
    if (nrow(obs) > 0L) {
      has_rids <- "_row_id" %in% names(obs)
      obs_layer <- jaspGraphsNg::vl_chart(obs) |>
        jaspGraphsNg::vl_mark_circle(size = 44, opacity = 0.85, clip = TRUE)
      if (has_rids) {
        obs_layer <- obs_layer |> jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points())
      }
      if (multi) {
        if (has_rids) {
          obs_layer <- obs_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc, color = col_enc,
            opacity = jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("subgroup:N", title = "Subgroup"),
              jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
              jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = paste("Observed", y_lbl))
            )
          )
        } else {
          obs_layer <- obs_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc, color = col_enc,
            tooltip = list(
              jaspGraphsNg::vl_tooltip("subgroup:N", title = "Subgroup"),
              jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
              jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = paste("Observed", y_lbl))
            )
          )
        }
      } else {
        if (has_rids) {
          obs_layer <- obs_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc,
            opacity = jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
              jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = paste("Observed", y_lbl))
            )
          )
        } else {
          obs_layer <- obs_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc,
            tooltip = list(
              jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = x_lbl),
              jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = paste("Observed", y_lbl))
            )
          )
        }
      }
      layers[[length(layers) + 1L]] <- obs_layer
    }
  }

  chart <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (multi) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  chart
}

#' Build a native theme-free Vega-Lite v6 Probability Plot (Normal Q-Q or Uniform P-P)
#' reusable by Recurrent Events and Part 2 Parametric / Mixture probability plots.
.surv_plot_probability <- function(data,
                                   subgroup_order = NULL,
                                   canvas = c("normal", "uniform"),
                                   show_points = TRUE,
                                   show_coordinates = FALSE,
                                   show_reference_line = TRUE,
                                   show_envelope = TRUE,
                                   ci_direction = "twoSided",
                                   show_grid = TRUE,
                                   color_palette = "colorblind",
                                   legend_pos = "right",
                                   width = 480L, height = 380L) {
  canvas <- match.arg(canvas)
  if (is.null(data) || nrow(data) == 0L) return(NULL)
  df <- data
  if (!("subgroup" %in% names(df))) df$subgroup <- "Overall"

  lvls <- if (!is.null(subgroup_order)) as.character(subgroup_order) else unique(as.character(df$subgroup))
  lvls <- lvls[lvls %in% unique(as.character(df$subgroup))]
  multi <- length(lvls) > 1L

  is_uniform <- identical(canvas, "uniform")
  x_lbl <- if (is_uniform) "Theoretical Probability" else "Theoretical Normal Quantile"
  y_lbl <- if (is_uniform) "Observed Probability" else "Observed Quantile Residual"

  all_x <- df$theoretical[is.finite(df$theoretical)]
  all_y <- c(
    df$observed[is.finite(df$observed)],
    if (isTRUE(show_envelope)) df$lower[is.finite(df$lower)] else numeric(0),
    if (isTRUE(show_envelope)) df$upper[is.finite(df$upper)] else numeric(0)
  )
  if (is_uniform) {
    x_dom <- c(0, 1)
    y_dom <- c(0, 1)
  } else {
    rng <- range(c(all_x, all_y), na.rm = TRUE)
    if (!all(is.finite(rng)) || diff(rng) <= 0) rng <- c(-2, 2)
    pad <- 0.05 * diff(rng)
    x_dom <- range(all_x, na.rm = TRUE) + c(-pad, pad)
    y_dom <- c(rng[1L] - pad, rng[2L] + pad)
  }

  x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE)
  x_axis  <- jaspGraphsNg::vl_axis(title = x_lbl, grid = isTRUE(show_grid))
  y_axis  <- jaspGraphsNg::vl_axis(title = y_lbl, grid = isTRUE(show_grid))

  x_enc <- jaspGraphsNg::vl_q("theoretical", title = x_lbl, scale = x_scale, axis = x_axis)
  y_enc <- jaspGraphsNg::vl_q("observed", title = y_lbl, scale = y_scale, axis = y_axis)

  pal_scale <- jaspGraphsNg::jg_discrete_color_scale(lvls, palette_name = color_palette)
  leg_obj <- .surv_make_legend("Subgroup", legend_pos = legend_pos, show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("subgroup", title = "Subgroup", sort = as.list(lvls), scale = pal_scale, legend = leg_obj)
  } else {
    NULL
  }

  layers <- list()

  # 1. Reference envelope (order-statistic CI ribbon or 1-sided dashed bound)
  if (isTRUE(show_envelope)) {
    if (identical(ci_direction, "twoSided")) {
      env_df <- df[is.finite(df$theoretical) & is.finite(df$lower) & is.finite(df$upper), , drop = FALSE]
      if (nrow(env_df) > 0L) {
        rib <- jaspGraphsNg::vl_chart(env_df) |>
          jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE)
        if (multi) {
          rib <- rib |> jaspGraphsNg::vl_encode(
            x     = x_enc,
            y     = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_scale, axis = y_axis),
            y2    = jaspGraphsNg::vl_field("upper"),
            color = col_enc
          )
        } else {
          rib <- rib |> jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("lower", title = y_lbl, scale = y_scale, axis = y_axis),
            y2 = jaspGraphsNg::vl_field("upper")
          )
        }
        layers[[length(layers) + 1L]] <- rib
      }
    } else {
      bcol <- if (identical(ci_direction, "lower")) "lower" else "upper"
      env_df <- df[is.finite(df$theoretical) & is.finite(df[[bcol]]), , drop = FALSE]
      if (nrow(env_df) > 0L) {
        env_df$bound_val <- env_df[[bcol]]
        bl <- jaspGraphsNg::vl_chart(env_df) |>
          jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE)
        if (multi) {
          bl <- bl |> jaspGraphsNg::vl_encode(
            x     = x_enc,
            y     = jaspGraphsNg::vl_q("bound_val", title = y_lbl, scale = y_scale, axis = y_axis),
            color = col_enc
          )
        } else {
          bl <- bl |> jaspGraphsNg::vl_encode(
            x = x_enc,
            y = jaspGraphsNg::vl_q("bound_val", title = y_lbl, scale = y_scale, axis = y_axis)
          )
        }
        layers[[length(layers) + 1L]] <- bl
      }
    }
  }

  # 2. Identity reference line (y = x)
  if (isTRUE(show_reference_line)) {
    ref_lo <- max(x_dom[1L], y_dom[1L])
    ref_hi <- min(x_dom[2L], y_dom[2L])
    if (ref_hi <= ref_lo) {
      ref_lo <- x_dom[1L]
      ref_hi <- x_dom[2L]
    }
    ref_df <- data.frame(theoretical = c(ref_lo, ref_hi), observed = c(ref_lo, ref_hi))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.3, opacity = 0.65, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  }

  # 3. Empirical points + optional coordinate text annotations
  if (isTRUE(show_points)) {
    pts_df <- df[is.finite(df$theoretical) & is.finite(df$observed), , drop = FALSE]
    if (nrow(pts_df) > 0L) {
      pt_layer <- jaspGraphsNg::vl_chart(pts_df) |>
        jaspGraphsNg::vl_mark_circle(size = 48, opacity = 0.85, clip = TRUE)
      if (multi) {
        pt_layer <- pt_layer |> jaspGraphsNg::vl_encode(
          x = x_enc, y = y_enc, color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("subgroup:N", title = "Subgroup"),
            jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("observed:Q", format = ".3f", title = y_lbl)
          )
        )
      } else {
        pt_layer <- pt_layer |> jaspGraphsNg::vl_encode(
          x = x_enc, y = y_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("observed:Q", format = ".3f", title = y_lbl)
          )
        )
      }
      layers[[length(layers) + 1L]] <- pt_layer

      if (isTRUE(show_coordinates)) {
        pts_df$coord_label <- sprintf("(%.3f, %.3f)", pts_df$theoretical, pts_df$observed)
        txt_layer <- jaspGraphsNg::vl_chart(pts_df) |>
          jaspGraphsNg::vl_mark_text(dy = -9, fontSize = 9, clip = TRUE)
        if (multi) {
          txt_layer <- txt_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("coord_label"), color = col_enc
          )
        } else {
          txt_layer <- txt_layer |> jaspGraphsNg::vl_encode(
            x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("coord_label")
          )
        }
        layers[[length(layers) + 1L]] <- txt_layer
      }
    }
  }

  # Ensure at least one valid mark layer if user turned off points, line, and envelope
  if (length(layers) == 0L) {
    layers[[1L]] <- jaspGraphsNg::vl_chart(df[1L, c("theoretical", "observed"), drop = FALSE]) |>
      jaspGraphsNg::vl_mark_point(opacity = 0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  }

  chart <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (multi) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  chart
}
