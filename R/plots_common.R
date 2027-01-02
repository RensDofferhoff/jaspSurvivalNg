# Reusable theme-free Vega-Lite v6 survival plot builders for `jaspSurvivalNg`
# (shared by Part 1 and Part 2 via Phase 1 `jaspGraphsNg` primitives:
# `jg_step_curve`, `jg_curve_with_bands`, `jg_pp_plot`, `jg_probability_paper`,
# `jg_residuals_plot`, and `jg_histogram`).

#' Prepend/append raw VL6 layer specs onto a `jaspGraphsNg` chart while preserving
#' dimensions, title, and shared multi-series color scales/legends.
.surv_vl_append_layers <- function(chart, extra = list(), prepend = list(), has_group = FALSE) {
  extra <- Filter(Negate(is.null), extra)
  prepend <- Filter(Negate(is.null), prepend)
  if (length(extra) == 0L && length(prepend) == 0L) return(chart)
  s <- unclass(chart)
  w <- s$width; h <- s$height; ttl <- s$title
  base_layers <- if (!is.null(s$layer)) {
    unclass(s$layer)
  } else {
    b <- s; b[["$schema"]] <- NULL; b$width <- NULL; b$height <- NULL; b$title <- NULL
    list(b)
  }
  strip_s <- function(ls) lapply(ls, function(l) { u <- unclass(l); u[["$schema"]] <- NULL; u })
  out <- jaspGraphsNg::vl_layer(c(strip_s(prepend), base_layers, strip_s(extra)))
  if (isTRUE(has_group)) {
    out <- out |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  if (!is.null(w) && !is.null(h)) {
    out <- out |> jaspGraphsNg::vl_properties(width = as.integer(w), height = as.integer(h))
  }
  if (!is.null(ttl)) out <- out |> jaspGraphsNg::vl_properties(title = ttl)
  out
}

#' Apply non-truncating, width-respecting legend configuration across all layers
#' (including the primary view of a `vconcat` chart) so long strata/series labels
#' are never truncated and bottom/top legends wrap cleanly into multiple rows.
.surv_apply_legend_config <- function(chart, legend_pos = "right", labels = character(0),
                                      width = 480L, title = NULL) {
  if (is.null(chart)) return(chart)
  pos <- .surv_normalize_legend_pos(legend_pos, default = "right")
  n_items <- max(1L, length(labels))
  max_chars <- if (length(labels) > 0L) max(nchar(as.character(labels)), na.rm = TRUE) else 10L
  if (!is.finite(max_chars) || max_chars < 1L) max_chars <- 10L

  build_leg <- function(existing_title) {
    ttl <- if (!is.null(title) && nzchar(title)) jaspNg::jasp_decode(title) else existing_title
    if (identical(pos, "none")) return(NULL)
    if (pos %in% c("bottom", "top")) {
      item_px <- max_chars * 6.5 + 32
      n_cols <- max(1L, min(n_items, as.integer(floor(as.numeric(width) / item_px))))
      if (n_items > 1L && n_cols == 1L && item_px <= as.numeric(width) * 0.56) {
        n_cols <- 2L
      }
      return(jaspGraphsNg::vl_legend(
        title         = ttl,
        orient        = pos,
        direction     = "horizontal",
        columns       = as.integer(n_cols),
        labelLimit    = 0L,
        columnPadding = 14L
      ))
    }
    jaspGraphsNg::vl_legend(title = ttl, orient = pos, labelLimit = 0L)
  }

  patch_node <- function(node) {
    if (is.null(node) || !is.list(node)) return(node)
    if (!is.null(node$vconcat) && is.list(node$vconcat)) {
      node$vconcat[[1L]] <- patch_node(node$vconcat[[1L]])
      return(node)
    }
    if (!is.null(node$layer) && is.list(node$layer)) {
      for (k in seq_along(node$layer)) {
        node$layer[[k]] <- patch_node(node$layer[[k]])
      }
      return(node)
    }
    if (!is.null(node$encoding) && is.list(node$encoding)) {
      for (ch_nm in c("color", "fill")) {
        if (!is.null(node$encoding[[ch_nm]]) && is.list(node$encoding[[ch_nm]]) &&
            !is.null(node$encoding[[ch_nm]]$field)) {
          ex_ttl <- if (is.list(node$encoding[[ch_nm]]$legend)) node$encoding[[ch_nm]]$legend$title else node$encoding[[ch_nm]]$title
          leg <- build_leg(ex_ttl)
          if (is.null(leg)) {
            node$encoding[[ch_nm]]["legend"] <- list(NULL)
          } else {
            node$encoding[[ch_nm]]$legend <- leg
          }
        }
      }
    }
    node
  }

  patch_node(chart)
}

#' Encode a VL6 chart with optional `color` channel (eliminates `if (multi)` duplication).
.surv_vl_encode_opt <- function(chart, ..., color = NULL) {
  enc <- list(...)
  if (!is.null(color)) enc$color <- color
  do.call(jaspGraphsNg::vl_encode, c(list(chart), enc))
}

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
    strata_raw    <- .surv_decode_strata_label(as.character(s$strata), safe_to_display)
    strata_levels <- unique(.surv_decode_strata_label(levels(s$strata), safe_to_display))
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

  pieces <- lapply(strata_levels, function(lv) {
    sub <- raw_df[raw_df$stratum == lv, , drop = FALSE]
    if (nrow(sub) == 0L) return(NULL)
    sub <- sub[order(sub$time), , drop = FALSE]
    if (plot_type != "complementaryLogLog" && min(sub$time, na.rm = TRUE) > 0) {
      t0 <- data.frame(
        time = 0, surv = 1, lower = 1, upper = 1, cumhaz = 0,
        n_risk = sub$n_risk[1L], n_event = 0, n_censor = 0, stratum = lv,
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

  if (plot_type == "survival") {
    df$estimate <- df$surv; df$ci_lo <- df$lower; df$ci_hi <- df$upper; df$x <- df$time
  } else if (plot_type == "risk") {
    df$estimate <- 1 - df$surv; df$ci_lo <- 1 - df$upper; df$ci_hi <- 1 - df$lower; df$x <- df$time
  } else if (plot_type == "cumulativeHazard") {
    # Consistent -log(S) cumulative hazard matching CI bounds (-log(upper)/-log(lower))
    # and Classic ggsurvfit / Python NG (preserve +Inf at terminal S(t) = 0 for clamping)
    df$estimate <- ifelse(
      is.finite(df$surv) & df$surv > 0,
      pmax(-log(df$surv), 0),
      ifelse(is.finite(df$surv) & df$surv == 0, Inf, NA_real_)
    )
    df$ci_lo    <- ifelse(is.finite(df$upper) & df$upper > 0, pmax(-log(df$upper), 0), NA_real_)
    df$ci_hi    <- ifelse(is.finite(df$lower) & df$lower > 0, pmax(-log(df$lower), 0), NA_real_)
    df$x        <- df$time
  } else {
    df <- df[is.finite(df$time) & df$time > 0, , drop = FALSE]
    df$x <- log(df$time)
    cloglog <- function(p) ifelse(is.finite(p) & p > 0 & p < 1, log(-log(p)), NA_real_)
    df$estimate <- cloglog(df$surv)
    df$ci_lo    <- cloglog(df$upper)
    df$ci_hi    <- cloglog(df$lower)
  }

  keep_est <- if (plot_type == "cumulativeHazard") {
    is.finite(df$estimate) | (is.infinite(df$estimate) & df$estimate > 0)
  } else {
    is.finite(df$estimate)
  }
  df <- df[is.finite(df$x) & keep_est, , drop = FALSE]
  rownames(df) <- NULL
  ticks <- df[df$n_censor > 0 & is.finite(df$estimate), c("x", "time", "estimate", "stratum", "n_censor"), drop = FALSE]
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
    n_risk = "At Risk", cum_event = "Cum. Events", cum_censor = "Cum. Censored",
    int_event = "Events", int_censor = "Censored"
  )

  s_all <- summary(fit, censored = TRUE)
  if (is.null(s_all$strata)) {
    raw_strata <- rep("Overall", length(s_all$time))
    strata_levels <- "Overall"
  } else {
    raw_strata    <- .surv_decode_strata_label(as.character(s_all$strata), safe_to_display)
    strata_levels <- unique(.surv_decode_strata_label(levels(s_all$strata), safe_to_display))
  }

  s_at <- summary(fit, times = time_breaks, extend = TRUE)
  at_strata <- if (is.null(s_at$strata)) {
    rep("Overall", length(s_at$time))
  } else {
    .surv_decode_strata_label(as.character(s_at$strata), safe_to_display)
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
    n_risk_vec <- vapply(time_breaks, function(tb) {
      m <- idx_at[abs(s_at$time[idx_at] - tb) <= 1e-9]
      if (length(m) > 0L) as.integer(round(s_at$n.risk[m[1L]])) else 0L
    }, integer(1L))
    cum_ev_vec <- vapply(time_breaks, function(tb) as.integer(round(sum(ev_all[t_all <= tb]))), integer(1L))
    cum_ce_vec <- vapply(time_breaks, function(tb) as.integer(round(sum(ce_all[t_all <= tb]))), integer(1L))
    vals_map <- list(
      n_risk = n_risk_vec, cum_event = cum_ev_vec, cum_censor = cum_ce_vec,
      int_event = c(cum_ev_vec[1L], diff(cum_ev_vec)),
      int_censor = c(cum_ce_vec[1L], diff(cum_ce_vec))
    )

    if (isTRUE(single_line)) {
      lbl <- if (multi_strata) lv else paste(stat_labels[stats_keys], collapse = " / ")
      row_order <- c(row_order, lbl)
      cell_txt <- vapply(seq_along(time_breaks), function(k) {
        paste(vapply(stats_keys, function(sk) as.character(vals_map[[sk]][k]), character(1L)), collapse = " / ")
      }, character(1L))
      rows[[length(rows) + 1L]] <- data.frame(
        x = as.numeric(time_breaks), row_label = rep(lbl, length(time_breaks)), label = cell_txt,
        stringsAsFactors = FALSE
      )
    } else {
      for (sk in stats_keys) {
        lbl <- if (multi_strata) sprintf("%s — %s", lv, stat_labels[[sk]]) else stat_labels[[sk]]
        row_order <- c(row_order, lbl)
        rows[[length(rows) + 1L]] <- data.frame(
          x = as.numeric(time_breaks), row_label = rep(lbl, length(time_breaks)), label = as.character(vals_map[[sk]]),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  list(df = df, row_order = unique(row_order))
}

#' Build a theme-free Vega-Lite v6 Survival / Risk / Cumulative Hazard /
#' Complementary Log-Log step plot via `jaspGraphsNg::jg_step_curve()`.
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
  if (nrow(df) == 0L) return(NULL)

  strata_levels <- ext$strata_levels[ext$strata_levels %in% unique(df$stratum)]
  multi_strata  <- length(strata_levels) > 1L
  df <- df[order(match(df$stratum, strata_levels), df$x), , drop = FALSE]

  x_title <- if (plot_type == "complementaryLogLog") "log(Time)" else "Time"
  y_title <- switch(
    plot_type,
    "survival"            = "Survival Probability",
    "risk"                = "Cumulative Risk (1 - S(t))",
    "cumulativeHazard"    = "Cumulative Hazard",
    "complementaryLogLog" = "log(-log(S(t)))"
  )

  x_rng <- range(df$x, na.rm = TRUE)
  if (!all(is.finite(x_rng))) x_rng <- c(0, 1)
  if (plot_type != "complementaryLogLog") x_rng[1L] <- min(0, x_rng[1L])
  if (x_rng[2L] <= x_rng[1L]) x_rng[2L] <- x_rng[1L] + 1
  x_breaks <- jaspGraphsNg::jg_pretty_breaks(x_rng[1L], x_rng[2L], n = 6L)
  if (plot_type != "complementaryLogLog") {
    x_breaks <- x_breaks[x_breaks >= 0]
    if (length(x_breaks) == 0L) x_breaks <- c(0, x_rng[2L])
  }
  x_dom <- range(c(x_rng, x_breaks))

  y_breaks <- NULL
  if (plot_type %in% c("survival", "risk")) {
    y_dom <- c(0, 1)
  } else {
    est_fin <- df$estimate[is.finite(df$estimate)]
    y_rng <- if (isTRUE(show_ci)) {
      .surv_plot_estimate_range(
        estimate = df$estimate, l_ci = df$ci_lo, u_ci = df$ci_hi,
        bounded = FALSE, trim_lower = (plot_type == "complementaryLogLog"),
        at = df$x, group = df$stratum
      )
    } else if (length(est_fin) > 0L) {
      range(est_fin, na.rm = TRUE)
    } else {
      c(0, 1)
    }
    if (!all(is.finite(y_rng))) y_rng <- c(0, 1)
    if (plot_type == "cumulativeHazard") y_rng[1L] <- min(0, y_rng[1L])
    if (y_rng[2L] <= y_rng[1L]) {
      y_rng <- if (plot_type == "cumulativeHazard") c(y_rng[1L], y_rng[1L] + 1) else y_rng + c(-0.5, 0.5)
    }
    y_breaks <- jaspGraphsNg::jg_pretty_breaks(y_rng[1L], y_rng[2L], n = 5L)
    if (plot_type == "cumulativeHazard") {
      y_breaks <- y_breaks[y_breaks >= 0]
      if (length(y_breaks) == 0L) y_breaks <- c(0, y_rng[2L])
    }
    y_dom <- range(c(y_rng, y_breaks))
  }

  # Clamp terminal +Inf cumulative hazard (S(t) = 0) to y_dom[2] so step-after
  # preserves the horizontal segment up to the final event time and vertical jump
  if (plot_type == "cumulativeHazard") {
    inf_est <- is.infinite(df$estimate) & df$estimate > 0
    if (any(inf_est)) {
      df$estimate[inf_est] <- y_dom[2L]
    }
  }

  has_ci <- isTRUE(show_ci) && any(is.finite(df$ci_lo) & is.finite(df$ci_hi))
  if (has_ci) {
    df$ci_lo <- ifelse(is.finite(df$ci_lo), pmax(y_dom[1L], pmin(y_dom[2L], df$ci_lo)), NA_real_)
    df$ci_hi <- ifelse(is.finite(df$ci_hi), pmax(y_dom[1L], pmin(y_dom[2L], df$ci_hi)), NA_real_)
  }

  # Quantile reference drop lines
  ref_lines <- NULL
  if (isTRUE(add_quantile)) {
    p_q <- as.numeric(quantile_value)
    if (is.finite(p_q) && p_q > 0 && p_q < 1) {
      y_q <- switch(
        plot_type,
        "survival" = 1 - p_q, "risk" = p_q,
        "cumulativeHazard" = -log1p(-p_q), "complementaryLogLog" = log(-log1p(-p_q))
      )
      if (is.finite(y_q) && y_q >= y_dom[1L] && y_q <= y_dom[2L]) {
        q_res <- tryCatch(stats::quantile(fit, probs = p_q, conf.int = FALSE), error = function(e) NULL)
        q_times <- if (is.matrix(q_res)) as.numeric(q_res[, 1L]) else as.numeric(q_res)
        q_times <- q_times[is.finite(q_times)]
        if (plot_type == "complementaryLogLog") q_times <- log(q_times[q_times > 0])
        q_times <- q_times[is.finite(q_times) & q_times >= x_dom[1L] & q_times <= x_dom[2L]]
        ref_lines <- if (length(q_times) > 0L) {
          data.frame(x = q_times, y = rep(y_q, length(q_times)))
        } else {
          list(h = y_q)
        }
      }
    }
  }

  # Optional stacked number-at-risk table
  rt <- NULL
  rk_df <- NULL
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
      rk_df <- data.frame(x = rt$df$x, label = rt$df$label, stratum = rt$df$row_label, stringsAsFactors = FALSE)
    }
  }

  chart <- jaspGraphsNg::jg_step_curve(
    df              = df,
    x               = "x",
    y               = "estimate",
    group           = if (multi_strata) "stratum" else NULL,
    ci_lower        = if (has_ci) "ci_lo" else NULL,
    ci_upper        = if (has_ci) "ci_hi" else NULL,
    censor_df       = if (isTRUE(show_censor_ticks) && nrow(ext$ticks) > 0L) ext$ticks else NULL,
    risk_df         = rk_df,
    reference_lines = ref_lines,
    interpolate     = "step-after",
    x_label         = x_title,
    y_label         = y_title,
    group_label     = "Strata",
    group_order     = strata_levels,
    y_domain        = as.numeric(y_dom),
    width           = as.integer(width),
    height          = as.integer(height)
  )

  # Apply explicit pretty x-ticks (and y-ticks for unbounded scales) so ticks never crowd
  # (e.g. 0..120 by 20 instead of dense 10-step ticks crowding 110 and 120)
  patch_axes <- function(view_node, set_x_domain = TRUE) {
    view_node <- .surv_apply_axis_ticks(view_node, x_values = x_breaks, y_values = y_breaks)
    patch_scales <- function(enc) {
      if (is.null(enc) || !is.list(enc)) return(enc)
      if (isTRUE(set_x_domain) && !is.null(enc$x) && is.list(enc$x)) {
        enc$x$scale <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = FALSE, nice = FALSE)
      }
      if (!is.null(y_breaks) && !is.null(enc$y) && is.list(enc$y)) {
        enc$y$scale <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE, nice = FALSE)
      }
      enc
    }
    if (!is.null(view_node$layer) && is.list(view_node$layer)) {
      for (k in seq_along(view_node$layer)) {
        if (!is.null(view_node$layer[[k]]$encoding)) {
          view_node$layer[[k]]$encoding <- patch_scales(view_node$layer[[k]]$encoding)
        }
      }
    } else if (!is.null(view_node$encoding)) {
      view_node$encoding <- patch_scales(view_node$encoding)
    }
    view_node
  }

  # Preserve full row height, row order, and untruncated labels on the risk table
  if (!is.null(rt) && !is.null(chart$vconcat) && length(chart$vconcat) >= 2L) {
    chart$vconcat[[1L]] <- patch_axes(chart$vconcat[[1L]], set_x_domain = FALSE)
    if (!identical(rt$row_order, strata_levels)) {
      chart$vconcat[[2L]]$height <- max(54L, as.integer(22L * length(rt$row_order) + 14L))
      chart$vconcat[[2L]]$encoding$y$sort <- I(as.character(rt$row_order))
    }
    if (!is.null(chart$vconcat[[2L]]$encoding$y)) {
      if (is.null(chart$vconcat[[2L]]$encoding$y$axis)) chart$vconcat[[2L]]$encoding$y$axis <- list()
      chart$vconcat[[2L]]$encoding$y$axis$labelLimit <- 0L
      chart$vconcat[[2L]]$encoding$y$axis$labelPadding <- 8L
    }
  } else {
    chart <- patch_axes(chart, set_x_domain = TRUE)
  }

  if (isTRUE(multi_strata)) {
    chart <- .surv_apply_legend_config(
      chart,
      legend_pos = legend_pos,
      labels     = strata_levels,
      width      = as.integer(width),
      title      = "Strata"
    )
  }

  chart
}

#' Build a native theme-free Vega-Lite v6 Schoenfeld Proportional Hazards plot
#' (`Beta(t)` smooth spline + CI ribbon + residuals vs transformed time).
.surv_plot_schoenfeld <- function(zph, var_index, term_label,
                                  width = 450L, height = 320L) {
  smooth_obj <- jaspNg::jasp_with_sandbox_guards(
    try(graphics::plot(zph, plot = FALSE, var = var_index), silent = TRUE)
  )
  if (inherits(smooth_obj, "try-error") || is.null(smooth_obj$x) || is.null(smooth_obj$y)) {
    return(NULL)
  }

  pts_x <- as.numeric(zph$x)
  pts_y <- as.numeric(zph$y[, var_index])
  if (identical(zph$transform, "log")) pts_x <- exp(pts_x)

  pred_x  <- as.numeric(smooth_obj$x)
  pred_y  <- as.numeric(smooth_obj$y[, 1L])
  pred_lo <- as.numeric(smooth_obj$y[, 2L])
  pred_hi <- as.numeric(smooth_obj$y[, 3L])

  y_rng <- .surv_plot_estimate_range(
    estimate = c(pts_y, pred_y), l_ci = pred_lo, u_ci = pred_hi,
    bounded = FALSE, trim_lower = TRUE, at = pred_x
  )
  y_dom   <- range(c(y_rng, jaspGraphsNg::jg_pretty_breaks(y_rng[1L], y_rng[2L], n = 5L)))
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE)
  x_dom   <- range(c(pts_x, pred_x), na.rm = TRUE)
  if (!all(is.finite(x_dom)) || diff(x_dom) <= 0) x_dom <- c(0, 1)
  x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = FALSE)

  indx <- !duplicated(pts_x) & is.finite(pts_x) & is.finite(zph$time)
  y_lbl <- sprintf("Beta(t) for %s", jaspNg::jasp_decode(term_label))
  curve_df <- data.frame(
    x  = pred_x,
    y  = pred_y,
    lo = pmax(y_dom[1L], pmin(y_dom[2L], pred_lo)),
    hi = pmax(y_dom[1L], pmin(y_dom[2L], pred_hi))
  )
  curve_df <- curve_df[is.finite(curve_df$x) & is.finite(curve_df$y), , drop = FALSE]
  if (nrow(curve_df) == 0L) return(NULL)
  pts_df <- data.frame(x = pts_x, y = pts_y)
  pts_df <- pts_df[is.finite(pts_df$x) & is.finite(pts_df$y), , drop = FALSE]
  has_ci <- any(is.finite(curve_df$lo) & is.finite(curve_df$hi))

  ch <- jaspGraphsNg::jg_curve_with_bands(
    df        = curve_df,
    x         = "x",
    y         = "y",
    ci_lower  = if (has_ci) "lo" else NULL,
    ci_upper  = if (has_ci) "hi" else NULL,
    hlines    = if (y_dom[1L] <= 0 && y_dom[2L] >= 0) 0 else NULL,
    points_df = if (nrow(pts_df) > 0L) pts_df else NULL,
    x_label   = "Time",
    y_label   = y_lbl,
    x_scale   = x_scale,
    y_scale   = y_scale,
    width     = as.integer(width),
    height    = as.integer(height)
  )

  if (sum(indx) >= 2L) {
    apr <- stats::approx(pts_x[indx], zph$time[indx], xout = seq(min(pts_x[indx]), max(pts_x[indx]), length.out = 5L))
    tick_x   <- as.numeric(apr$x)
    tick_lbl <- format(signif(apr$y, 3), trim = TRUE)
    expr_parts <- vapply(seq_along(tick_x), function(k) {
      sprintf("abs(datum.value - %s) < 1e-4 ? '%s'", format(tick_x[k], digits = 8), tick_lbl[k])
    }, character(1L))
    x_axis <- jaspGraphsNg::vl_axis(
      values    = tick_x,
      labelExpr = paste0(paste(expr_parts, collapse = " : "), " : format(datum.value, '.2f')"),
      title     = "Time"
    )
    if (!is.null(ch$layer)) {
      for (k in seq_along(ch$layer)) {
        if (!is.null(ch$layer[[k]]$encoding$x)) ch$layer[[k]]$encoding$x$axis <- x_axis
      }
    } else if (!is.null(ch$encoding$x)) {
      ch$encoding$x$axis <- x_axis
    }
  }
  ch
}

#' Build a native theme-free Vega-Lite v6 diagnostic residual scatter plot.
#' Delegates numeric X to `jaspGraphsNg::jg_residuals_plot()`; supports categorical
#' factor X with deterministic golden-ratio jitter and `_row_id` selection.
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
  rids  <- if (!is.null(row_ids) && length(row_ids) == length(y)) as.integer(row_ids[keep]) else NULL
  selectable <- !is.null(rids)

  if (!is_cat) {
    return(jaspGraphsNg::jg_residuals_plot(
      fitted     = as.numeric(x[keep]),
      residuals  = y_num,
      row_ids    = rids,
      x_label    = x_lbl,
      y_label    = y_lbl,
      add_smooth = FALSE,
      zero_line  = isTRUE(zero_line),
      selectable = selectable,
      width      = as.integer(width),
      height     = as.integer(height)
    ))
  }

  y_rng <- if (isTRUE(zero_line)) range(c(y_num, 0)) else range(y_num)
  y_pad <- if (diff(y_rng) > 0) 0.05 * diff(y_rng) else 1
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(c(y_rng[1L] - y_pad, y_rng[2L] + y_pad)), zero = FALSE)

  x_fac <- jaspNg::jasp_to_factor(x[keep])
  lvls  <- levels(x_fac)
  idx_pos <- as.numeric(x_fac)
  jit <- if (length(idx_pos) > 1L) ((seq_along(idx_pos) * 0.61803398875) %% 1 - 0.5) * 0.24 else 0
  pts_df <- data.frame(x_pos = idx_pos + jit, x_cat = as.character(x_fac), y = y_num, stringsAsFactors = FALSE)
  if (selectable) pts_df[["_row_id"]] <- rids

  tick_vals <- seq_along(lvls)
  expr_parts <- vapply(tick_vals, function(k) {
    sprintf("datum.value == %d ? '%s'", k, gsub("'", "\\\\'", lvls[k], fixed = TRUE))
  }, character(1L))
  x_enc <- jaspGraphsNg::vl_q(
    "x_pos",
    title = x_lbl,
    scale = jaspGraphsNg::vl_scale(domain = as.numeric(c(0.5, length(lvls) + 0.5)), zero = FALSE),
    axis  = jaspGraphsNg::vl_axis(values = as.numeric(tick_vals), labelExpr = paste0(paste(expr_parts, collapse = " : "), " : ''"), title = x_lbl)
  )

  layers <- list()
  if (isTRUE(zero_line)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y0 = 0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.1, opacity = 0.55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = y_lbl, scale = y_scale))
  }

  pt_layer <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(size = 46, opacity = 0.82, clip = TRUE)
  pt_enc <- list(
    x       = x_enc,
    y       = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_scale),
    tooltip = list(
      jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl),
      jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
    )
  )
  if (selectable) {
    pt_layer <- pt_layer |> jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points())
    pt_enc$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.2)
  }
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(pt_layer), pt_enc))

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Build a native theme-free Vega-Lite v6 residual histogram via `jaspGraphsNg::jg_histogram`
#' with x-ticks strictly bracketing all bin edges and y-axis headroom above the tallest bar.
.surv_plot_residuals_histogram <- function(values, x_label = "Residuals",
                                           width = 450L, height = 320L,
                                           non_negative = FALSE) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return(NULL)
  x_lbl <- jaspNg::jasp_decode(x_label)
  ch <- jaspGraphsNg::jg_histogram(
    values       = vals,
    x_label      = x_lbl,
    show_density = FALSE,
    width        = as.integer(width),
    height       = as.integer(height)
  )
  s <- unclass(ch)
  bar_df <- if (is.list(s$data) && is.data.frame(s$data$values)) {
    s$data$values
  } else if (!is.null(s$layer) && is.list(s$layer) && is.data.frame(s$layer[[1L]]$data$values)) {
    s$layer[[1L]]$data$values
  } else NULL

  is_non_neg <- isTRUE(non_negative) || (min(vals) >= 0 && grepl("cox", x_lbl, ignore.case = TRUE))
  if (!is.null(bar_df) && all(c("bin_start", "bin_end", "y") %in% names(bar_df))) {
    x_lo <- min(as.numeric(bar_df$bin_start), na.rm = TRUE)
    x_hi <- max(as.numeric(bar_df$bin_end), na.rm = TRUE)
    if (is_non_neg) {
      x_br <- sort(unique(as.numeric(jaspGraphsNg::jg_pretty_breaks(0, x_hi, n = 7L))))
      x_br <- x_br[is.finite(x_br) & x_br >= -1e-12]
      if (length(x_br) == 0L || x_br[1L] > 1e-12) x_br <- c(0, x_br)
      x_step <- if (length(x_br) >= 2L) stats::median(diff(x_br)) else max(x_hi / 5, 1e-6)
      while (x_br[length(x_br)] < x_hi - 1e-12) x_br <- c(x_br, x_br[length(x_br)] + x_step)
      x_br <- round(x_br, 12)
      x_scale <- jaspGraphsNg::vl_scale(domainMin = 0, domainMax = x_br[length(x_br)], zero = TRUE, nice = FALSE)
      x_axis  <- jaspGraphsNg::vl_axis(title = x_lbl, values = as.numeric(x_br))
    } else {
      x_br <- sort(unique(as.numeric(jaspGraphsNg::jg_pretty_breaks(x_lo, x_hi, n = 7L))))
      x_br <- x_br[is.finite(x_br)]
      if (length(x_br) < 2L) x_br <- c(x_lo, x_hi)
      x_step <- stats::median(diff(x_br))
      if (!is.finite(x_step) || x_step <= 0) x_step <- max((x_hi - x_lo) / 5, 1e-6)
      while (x_br[1L] > x_lo + 1e-12) x_br <- c(x_br[1L] - x_step, x_br)
      while (x_br[length(x_br)] < x_hi - 1e-12) x_br <- c(x_br, x_br[length(x_br)] + x_step)
      x_br <- round(x_br, 12)
      x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(c(x_br[1L], x_br[length(x_br)])), zero = FALSE, nice = FALSE)
      x_axis  <- jaspGraphsNg::vl_axis(title = x_lbl, values = as.numeric(x_br))
    }

    y_max <- max(c(1, as.numeric(bar_df$y)), na.rm = TRUE)
    y_hi_tgt <- max(1, y_max * 1.10)
    y_br <- sort(unique(as.numeric(jaspGraphsNg::jg_pretty_breaks(0, y_hi_tgt, n = 5L))))
    y_br <- y_br[is.finite(y_br) & y_br >= -1e-12]
    if (length(y_br) == 0L || y_br[1L] > 1e-12) y_br <- c(0, y_br)
    y_step <- if (length(y_br) >= 2L) stats::median(diff(y_br)) else max(y_hi_tgt / 4, 1)
    while (y_br[length(y_br)] <= y_max + 1e-12) y_br <- c(y_br, y_br[length(y_br)] + y_step)
    y_br <- round(y_br, 12)
    y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(c(0, y_br[length(y_br)])), zero = TRUE, nice = FALSE)
    y_axis  <- jaspGraphsNg::vl_axis(title = "Counts", values = as.numeric(y_br))

    patch_node <- function(nd) {
      if (is.list(nd$mark)) nd$mark$clip <- TRUE
      if (!is.null(nd$encoding$x)) {
        nd$encoding$x$scale <- x_scale
        nd$encoding$x$axis  <- x_axis
      }
      if (!is.null(nd$encoding$y)) {
        nd$encoding$y$scale <- y_scale
        nd$encoding$y$axis  <- y_axis
      }
      nd
    }
    if (!is.null(s$encoding)) {
      s <- patch_node(s)
    } else if (!is.null(s$layer) && is.list(s$layer)) {
      lyrs <- unclass(s$layer)
      for (k in seq_along(lyrs)) lyrs[[k]] <- patch_node(lyrs[[k]])
      s$layer <- I(lyrs)
    }
    ch <- structure(s, class = class(ch))
  } else if (is_non_neg) {
    if (!is.null(s$encoding) && !is.null(s$encoding$x)) {
      s$encoding$x$scale <- jaspGraphsNg::vl_scale(domainMin = 0, zero = TRUE)
    } else if (!is.null(s$layer) && is.list(s$layer)) {
      for (k in seq_along(s$layer)) {
        if (!is.null(s$layer[[k]]$encoding$x)) {
          s$layer[[k]]$encoding$x$scale <- jaspGraphsNg::vl_scale(domainMin = 0, zero = TRUE)
        }
      }
    }
    ch <- structure(s, class = class(ch))
  }
  ch
}

#' Build a native theme-free Vega-Lite v6 non-parametric Mean Cumulative Function (MCF)
#' step-after curve plot via `jaspGraphsNg::jg_step_curve()`.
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
  df <- df[order(match(df$grp, lvls), df$time), , drop = FALSE]
  has_ci <- any(is.finite(df$lo) & is.finite(df$hi))

  jaspGraphsNg::jg_step_curve(
    df          = df,
    x           = "time",
    y           = "mcf",
    group       = if (multi) "grp" else NULL,
    ci_lower    = if (has_ci) "lo" else NULL,
    ci_upper    = if (has_ci) "hi" else NULL,
    interpolate = "step-after",
    x_label     = x_label,
    y_label     = y_label,
    group_label = "Group",
    group_order = lvls,
    width       = as.integer(width),
    height      = as.integer(height)
  )
}

#' Build a native theme-free Vega-Lite v6 Recurrent Events prediction curve plot
#' via `jaspGraphsNg::jg_curve_with_bands()` (with extensions for 1-sided bounds
#' and single-timepoint predictions).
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
  if (identical(x_scale_type, "log")) df <- df[is.finite(df$time) & df$time > 0, , drop = FALSE]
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

  x_sc <- if (identical(x_scale_type, "log")) "log" else jaspGraphsNg::vl_scale(zero = FALSE)
  y_sc <- if (identical(y_scale_type, "log")) {
    "log"
  } else if (isTRUE(is_probability)) {
    jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }
  x_sc_obj <- if (identical(x_sc, "log")) jaspGraphsNg::vl_scale(type = "log") else x_sc
  y_sc_obj <- if (identical(y_sc, "log")) jaspGraphsNg::vl_scale(type = "log") else y_sc

  n_uniq <- tapply(df$time, df$subgroup, function(v) length(unique(v)))
  single_grps <- names(n_uniq)[n_uniq == 1L]
  curve_df  <- df[!(df$subgroup %in% single_grps), , drop = FALSE]
  single_df <- df[df$subgroup %in% single_grps, , drop = FALSE]

  obs <- NULL
  if (!is.null(observed_df) && nrow(observed_df) > 0L) {
    obs <- observed_df[is.finite(observed_df$time) & is.finite(observed_df$estimate), , drop = FALSE]
    if (identical(x_scale_type, "log")) obs <- obs[obs$time > 0, , drop = FALSE]
    if (identical(y_scale_type, "log")) obs <- obs[obs$estimate > 0, , drop = FALSE]
    if (nrow(obs) == 0L) obs <- NULL
  }

  v_all <- as.numeric(breakpoints)
  if (!is.null(forecast_times) && nrow(forecast_times) > 0L) {
    v_all <- c(v_all, as.numeric(forecast_times$time))
  }
  v_all <- unique(v_all[is.finite(v_all) & (!identical(x_scale_type, "log") | v_all > 0)])

  # Standard curve path via `jaspGraphsNg::jg_curve_with_bands()`
  if (nrow(curve_df) > 0L) {
    curve_df <- curve_df[order(match(curve_df$subgroup, lvls), curve_df$time), , drop = FALSE]
    use_two_ci <- isTRUE(show_ci) && identical(ci_direction, "twoSided") &&
      any(is.finite(curve_df$lower) & is.finite(curve_df$upper))
    ch <- jaspGraphsNg::jg_curve_with_bands(
      df          = curve_df,
      x           = "time",
      y           = "estimate",
      group       = if (multi) "subgroup" else NULL,
      ci_lower    = if (use_two_ci) "lower" else NULL,
      ci_upper    = if (use_two_ci) "upper" else NULL,
      vlines      = if (length(v_all) > 0L) v_all else NULL,
      points_df   = obs,
      x_label     = x_lbl,
      y_label     = y_lbl,
      group_label = "Subgroup",
      group_order = lvls,
      x_scale     = x_sc,
      y_scale     = y_sc,
      width       = as.integer(width),
      height      = as.integer(height)
    )

    extra <- list()
    col_g <- if (multi) jaspGraphsNg::vl_n("group", title = "Subgroup", sort = lvls, legend = jaspGraphsNg::vl_legend(title = "Subgroup")) else NULL
    x_e <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc_obj)
    y_e <- jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc_obj)

    if (isTRUE(show_ci) && !identical(ci_direction, "twoSided")) {
      bcol <- if (identical(ci_direction, "lower")) "lower" else "upper"
      bnd_df <- curve_df[is.finite(curve_df[[bcol]]), , drop = FALSE]
      if (nrow(bnd_df) > 0L) {
        bdf <- data.frame(x = bnd_df$time, y = bnd_df[[bcol]], group = bnd_df$subgroup, stringsAsFactors = FALSE)
        extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE),
          x = x_e, y = y_e, color = col_g
        )
      }
    }
    if (nrow(single_df) > 0L) {
      sdf <- data.frame(x = single_df$time, y = single_df$estimate, group = single_df$subgroup, stringsAsFactors = FALSE)
      extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(sdf) |> jaspGraphsNg::vl_mark_circle(size = 56, clip = TRUE),
        x = x_e, y = y_e, color = col_g
      )
    }
    return(.surv_vl_append_layers(ch, extra = extra, has_group = multi))
  }

  # Singleton-only fallback (when only 1 timepoint is evaluated)
  x_enc <- jaspGraphsNg::vl_q("time", title = x_lbl, scale = x_sc_obj)
  y_enc <- jaspGraphsNg::vl_q("estimate", title = y_lbl, scale = y_sc_obj)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("subgroup", title = "Subgroup", sort = lvls,
                       scale = jaspGraphsNg::jg_discrete_color_scale(lvls, palette_name = color_palette),
                       legend = .surv_make_legend("Subgroup", legend_pos = legend_pos, show = TRUE))
  } else NULL
  layers <- list()
  if (isTRUE(show_ci)) {
    s_ci <- single_df
    s_ci$b_lo <- if (identical(ci_direction, "upper")) s_ci$estimate else s_ci$lower
    s_ci$b_hi <- if (identical(ci_direction, "lower")) s_ci$estimate else s_ci$upper
    s_ci <- s_ci[is.finite(s_ci$b_lo) & is.finite(s_ci$b_hi), , drop = FALSE]
    if (nrow(s_ci) > 0L) {
      layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(s_ci) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, clip = TRUE),
        x = x_enc, y = jaspGraphsNg::vl_q("b_lo", title = y_lbl, scale = y_sc_obj), y2 = jaspGraphsNg::vl_field("b_hi"), color = col_enc
      )
    }
  }
  layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
    jaspGraphsNg::vl_chart(single_df) |> jaspGraphsNg::vl_mark_circle(size = 56, clip = TRUE),
    x = x_enc, y = y_enc, color = col_enc
  )
  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (multi) ch <- ch |> jaspGraphsNg::vl_resolve_scale(color = "shared") |> jaspGraphsNg::vl_resolve_legend(color = "shared")
  ch
}

#' Build a native theme-free Vega-Lite v6 Probability Plot (Normal Q-Q or Uniform P-P)
#' via `jaspGraphsNg::jg_pp_plot()` and `jaspGraphsNg::jg_probability_paper()`.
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

  lvls  <- if (!is.null(subgroup_order)) as.character(subgroup_order) else unique(as.character(df$subgroup))
  lvls  <- lvls[lvls %in% unique(as.character(df$subgroup))]
  multi <- length(lvls) > 1L
  is_uniform <- identical(canvas, "uniform")
  x_lbl <- if (is_uniform) "Theoretical Probability" else "Theoretical Normal Quantile"
  y_lbl <- if (is_uniform) "Observed Probability" else "Observed Quantile Residual"

  pts_df <- df[is.finite(df$theoretical) & is.finite(df$observed), , drop = FALSE]
  if (nrow(pts_df) == 0L) return(NULL)
  pts_df <- pts_df[order(match(pts_df$subgroup, lvls), pts_df$theoretical), , drop = FALSE]

  style_qq_layers <- function(chart, dash_ref = TRUE) {
    s <- unclass(chart)
    if (!is.null(s$layer) && is.list(s$layer)) {
      for (k in seq_along(s$layer)) {
        mk <- s$layer[[k]]$mark
        mtype <- if (is.list(mk)) mk$type else as.character(mk)[1L]
        if (identical(mtype, "area")) {
          if (!is.list(mk)) mk <- list(type = "area")
          mk$opacity <- 0.28
          s$layer[[k]]$mark <- mk
        } else if (isTRUE(dash_ref) && identical(mtype, "line")) {
          if (!is.list(mk)) mk <- list(type = "line")
          mk$strokeDash  <- c(5, 4)
          mk$strokeWidth <- 1.4
          mk$opacity     <- 0.75
          s$layer[[k]]$mark <- mk
        }
      }
    }
    structure(s, class = class(chart))
  }

  # 1. Single-series Uniform P-P with identity line + two-sided CI -> `jaspGraphsNg::jg_pp_plot()`
  if (!multi && is_uniform && isTRUE(show_points) && isTRUE(show_reference_line) &&
      !isTRUE(show_coordinates) && identical(ci_direction, "twoSided")) {
    use_env <- isTRUE(show_envelope) && any(is.finite(pts_df$lower) & is.finite(pts_df$upper))
    ch <- jaspGraphsNg::jg_pp_plot(
      theoretical = pts_df$theoretical,
      empirical   = pts_df$observed,
      ci_lower    = if (use_env) pts_df$lower else NULL,
      ci_upper    = if (use_env) pts_df$upper else NULL,
      x_label     = x_lbl,
      y_label     = y_lbl,
      width       = as.integer(width),
      height      = as.integer(height)
    )
    return(style_qq_layers(ch, dash_ref = TRUE))
  }

  # 2. General Normal Q-Q / Uniform P-P (grouped or with coordinates / 1-sided bounds) -> `jg_probability_paper()`
  if (isTRUE(show_points)) {
    use_two_env <- isTRUE(show_envelope) && identical(ci_direction, "twoSided") &&
      any(is.finite(pts_df$lower) & is.finite(pts_df$upper))
    fit_df <- if (isTRUE(show_reference_line)) {
      fd <- data.frame(x = pts_df$theoretical, y = pts_df$theoretical, stringsAsFactors = FALSE)
      if (multi) fd$group <- pts_df$subgroup
      if (use_two_env) {
        fd$ci_lower <- pts_df$lower
        fd$ci_upper <- pts_df$upper
      }
      fd
    } else NULL

    ch <- jaspGraphsNg::jg_probability_paper(
      x           = pts_df$theoretical,
      y           = pts_df$observed,
      fit_df      = fit_df,
      ci_lower    = if (is.null(fit_df) && use_two_env) pts_df$lower else NULL,
      ci_upper    = if (is.null(fit_df) && use_two_env) pts_df$upper else NULL,
      group       = if (multi) factor(pts_df$subgroup, levels = lvls) else NULL,
      x_label     = x_lbl,
      y_label     = y_lbl,
      group_label = "Subgroup",
      width       = as.integer(width),
      height      = as.integer(height)
    )
    ch <- style_qq_layers(ch, dash_ref = isTRUE(show_reference_line))

    extra <- list()
    col_g <- if (multi) jaspGraphsNg::vl_n("group", title = "Subgroup", sort = lvls, legend = jaspGraphsNg::vl_legend(title = "Subgroup")) else NULL
    x_e <- jaspGraphsNg::vl_q("x", scale = jaspGraphsNg::vl_scale(zero = FALSE))
    y_e <- jaspGraphsNg::vl_q("y", scale = jaspGraphsNg::vl_scale(zero = FALSE))

    if (isTRUE(show_envelope) && !identical(ci_direction, "twoSided")) {
      bcol <- if (identical(ci_direction, "lower")) "lower" else "upper"
      eb <- pts_df[is.finite(pts_df[[bcol]]), , drop = FALSE]
      if (nrow(eb) > 0L) {
        bdf <- data.frame(x = eb$theoretical, y = eb[[bcol]], group = eb$subgroup, stringsAsFactors = FALSE)
        extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE),
          x = x_e, y = y_e, color = col_g
        )
      }
    }
    if (isTRUE(show_coordinates)) {
      tdf <- data.frame(
        x = pts_df$theoretical, y = pts_df$observed,
        coord_label = sprintf("(%.3f, %.3f)", pts_df$theoretical, pts_df$observed),
        group = pts_df$subgroup, stringsAsFactors = FALSE
      )
      extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(tdf) |> jaspGraphsNg::vl_mark_text(dy = -9, fontSize = 9, clip = TRUE),
        x = x_e, y = y_e, text = jaspGraphsNg::vl_text("coord_label"), color = col_g
      )
    }
    return(.surv_vl_append_layers(ch, extra = extra, has_group = multi))
  }

  # 3. Points-hidden fallback (reference line / envelope only)
  ch_fb <- jaspGraphsNg::jg_curve_with_bands(
    df          = data.frame(x = pts_df$theoretical, y = pts_df$theoretical,
                             lo = pts_df$lower, hi = pts_df$upper, group = pts_df$subgroup, stringsAsFactors = FALSE),
    x           = "x", y = "y",
    group       = if (multi) "group" else NULL,
    ci_lower    = if (isTRUE(show_envelope) && identical(ci_direction, "twoSided")) "lo" else NULL,
    ci_upper    = if (isTRUE(show_envelope) && identical(ci_direction, "twoSided")) "hi" else NULL,
    x_label     = x_lbl, y_label = y_lbl, group_label = "Subgroup", group_order = lvls,
    width       = as.integer(width), height = as.integer(height)
  )
  style_qq_layers(ch_fb, dash_ref = isTRUE(show_reference_line))
}
