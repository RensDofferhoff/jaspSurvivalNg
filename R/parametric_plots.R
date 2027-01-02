# Theme-free Vega-Lite v6 plot builders for `ParametricSurvivalAnalysis` and
# `ParametricMixtureSurvivalAnalysis` built on Phase 1 `jaspGraphsNg` primitives
# (`jg_curve_with_bands`, `jg_contour_plot`, `jg_probability_paper`).

.sap_vl_escape_js <- function(s) {
  gsub("'", "\\\\'", as.character(s), fixed = TRUE)
}

.sap_vl_tick_label_expr <- function(vals, labels, tol = 1e-3) {
  if (length(vals) == 0L) return(NULL)
  parts <- vapply(seq_along(vals), function(k) {
    sprintf("abs(datum.value - %s) < %s ? '%s'",
            format(vals[k], digits = 8, scientific = FALSE, trim = TRUE),
            format(tol, scientific = TRUE),
            .sap_vl_escape_js(labels[k]))
  }, character(1L))
  paste0(paste(parts, collapse = " : "), " : ''")
}

.sap_vl_grid_concat <- function(charts, ncol = 2L) {
  n <- length(charts)
  if (n == 0L) return(NULL)
  if (n == 1L) return(charts[[1L]])
  rows <- list()
  for (i in seq.int(1L, n, by = ncol)) {
    slice <- charts[i:min(n, i + ncol - 1L)]
    rows[[length(rows) + 1L]] <- if (length(slice) == 1L) slice[[1L]] else do.call(jaspGraphsNg::vl_hconcat, slice)
  }
  if (length(rows) == 1L) rows[[1L]] else do.call(jaspGraphsNg::vl_vconcat, rows)
}

# ---- 1. Model Prediction Plot (Curves & Categorical Points) -----------------

.sap_vl_prediction_single_panel <- function(df,
                                            x_label,
                                            y_label,
                                            categorical = FALSE,
                                            connect_levels = TRUE,
                                            x_scale_obj = NULL,
                                            y_scale_type = "none",
                                            is_probability = FALSE,
                                            is_percentile_x = FALSE,
                                            is_relative = FALSE,
                                            show_ci = TRUE,
                                            ci_direction = "twoSided",
                                            pred_range_df = NULL,
                                            km_df = NULL,
                                            obs_df = NULL,
                                            rug_df = NULL,
                                            color_palette = "colorblind",
                                            legend_pos = "right",
                                            panel_title = NULL,
                                            width = 480L,
                                            height = 320L) {
  if (is.null(df) || nrow(df) == 0L) return(NULL)

  use_logmlogmp <- isTRUE(is_probability) && identical(y_scale_type, "logmlogmp")
  use_logy      <- identical(y_scale_type, "log")
  y_tr <- function(v) {
    v <- as.numeric(v)
    if (use_logmlogmp) {
      out <- rep(NA_real_, length(v))
      ok <- is.finite(v) & v > 1e-6 & v < 1 - 1e-6
      out[ok] <- log(-log1p(-v[ok]))
      return(out)
    }
    if (use_logy) v[!is.finite(v) | v <= 0] <- NA_real_
    v
  }

  use_x_custom <- !categorical && !is.null(x_scale_obj) && identical(x_scale_obj[["name"]], "modelTerm")
  use_x_log    <- !categorical && !is.null(x_scale_obj) && isTRUE(x_scale_obj[["logarithmic"]])
  x_tr <- function(v) {
    v <- as.numeric(v)
    if (use_x_custom) return(suppressWarnings(x_scale_obj[["transform"]](v)))
    if (use_x_log) v[!is.finite(v) | v <= 0] <- NA_real_
    if (isTRUE(is_percentile_x)) v <- 100 * v
    v
  }

  df <- df
  df$y_val  <- y_tr(df$estimate)
  df$lo_val <- y_tr(df$lCi)
  df$hi_val <- y_tr(df$uCi)
  if (!categorical) {
    df$x_val <- x_tr(df$x)
    df <- df[is.finite(df$x_val) & is.finite(df$y_val), , drop = FALSE]
  } else {
    df$x_cat <- as.character(df$x)
    df <- df[!is.na(df$x_cat) & is.finite(df$y_val), , drop = FALSE]
  }
  if (nrow(df) == 0L) return(NULL)

  series_lvls <- unique(c(
    as.character(df$Series),
    if (!is.null(km_df) && nrow(km_df) > 0L) as.character(km_df$Series) else character(0)
  ))
  series_lvls <- series_lvls[!is.na(series_lvls) & nzchar(series_lvls)]
  if (length(series_lvls) == 0L) {
    df$Series <- "Prediction"
    series_lvls <- "Prediction"
  }
  multi <- length(series_lvls) > 1L

  x_lbl <- jaspNg::jasp_decode(if (use_x_custom && !is.null(x_scale_obj$title)) x_scale_obj$title else x_label)
  y_lbl <- jaspNg::jasp_decode(y_label)

  # Build X & Y scales
  x_brks <- NULL
  y_brks <- NULL
  if (categorical) {
    x_lvls <- if (is.factor(df$x)) levels(df$x) else unique(df$x_cat)
    x_lvls <- x_lvls[x_lvls %in% unique(df$x_cat)]
    x_pos_map <- stats::setNames(seq_along(x_lvls), x_lvls)
    n_ser <- length(series_lvls)
    ser_off <- if (n_ser > 1L) stats::setNames(seq(-0.14, 0.14, length.out = n_ser), series_lvls) else stats::setNames(0, series_lvls)
    df$x_val <- unname(x_pos_map[df$x_cat]) + unname(ser_off[as.character(df$Series)])
    x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(c(0.5, length(x_lvls) + 0.5)), zero = FALSE)
    x_ax <- jaspGraphsNg::vl_axis(values = as.numeric(seq_along(x_lvls)), labelExpr = .sap_vl_tick_label_expr(seq_along(x_lvls), x_lvls, tol = 0.25), title = x_lbl)
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc, axis = x_ax)
  } else if (use_x_log) {
    xr <- range(df$x_val[is.finite(df$x_val) & df$x_val > 0], na.rm = TRUE)
    if (!all(is.finite(xr)) || length(xr) < 2L) xr <- c(0.1, 10)
    lx <- .surv_nice_log_domain_and_ticks(xr[1L], xr[2L])
    x_brks <- lx$ticks
    x_sc <- jaspGraphsNg::vl_scale(type = "log", domain = as.numeric(lx$domain), nice = FALSE)
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc, axis = jaspGraphsNg::vl_axis(values = I(as.numeric(x_brks)), title = x_lbl))
  } else {
    xr <- range(df$x_val, na.rm = TRUE)
    if (diff(xr) <= 0) xr <- xr + c(-0.5, 0.5)
    x_brks <- jaspGraphsNg::jg_pretty_breaks(xr[1L], xr[2L], n = 6L)
    x_dom <- c(min(xr[1L], x_brks[1L]), max(xr[2L], x_brks[length(x_brks)]))
    x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = FALSE, nice = FALSE)
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc, axis = jaspGraphsNg::vl_axis(values = I(as.numeric(x_brks)), title = x_lbl))
  }

  if (use_logmlogmp) {
    p_ticks <- c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
    yt_vals <- log(-log1p(-p_ticks))
    yt_lbls <- paste0(formatC(100 * p_ticks, format = "fg", digits = 3), "%")
    yr <- range(c(df$y_val, if (isTRUE(show_ci)) c(df$lo_val, df$hi_val)), na.rm = TRUE)
    yr <- c(max(min(yt_vals) - 0.5, yr[1L]), min(max(yt_vals) + 0.5, yr[2L]))
    if (!all(is.finite(yr)) || diff(yr) <= 0) yr <- range(yt_vals)
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(yr), zero = FALSE)
    y_ax <- jaspGraphsNg::vl_axis(values = yt_vals, labelExpr = .sap_vl_tick_label_expr(yt_vals, yt_lbls, tol = 1e-2), title = y_lbl)
  } else if (use_logy) {
    y_sc <- jaspGraphsNg::vl_scale(type = "log")
    y_ax <- jaspGraphsNg::vl_axis(title = y_lbl)
  } else if (isTRUE(is_probability)) {
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
    y_ax <- jaspGraphsNg::vl_axis(title = y_lbl)
  } else {
    yr <- if (isTRUE(show_ci)) {
      .surv_plot_estimate_range(
        estimate = df$y_val, l_ci = df$lo_val, u_ci = df$hi_val,
        bounded = FALSE, trim_lower = FALSE, at = df$x_val, group = df$Series
      )
    } else range(df$y_val, na.rm = TRUE)
    if (!is.null(pred_range_df) && nrow(pred_range_df) > 0L) {
      yr <- range(c(yr, y_tr(pred_range_df$lower), y_tr(pred_range_df$upper)), na.rm = TRUE)
    }
    if (!all(is.finite(yr))) yr <- c(0, 1)
    if (diff(yr) <= 0) yr <- yr + c(-0.5, 0.5)
    y_brks <- jaspGraphsNg::jg_pretty_breaks(yr[1L], yr[2L], n = 5L)
    y_dom <- c(min(yr[1L], y_brks[1L]), max(yr[2L], y_brks[length(y_brks)]))
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE, nice = FALSE)
    y_ax <- jaspGraphsNg::vl_axis(values = I(as.numeric(y_brks)), title = y_lbl)
  }

  # Canonical fast path via `jaspGraphsNg::jg_curve_with_bands()` for continuous-X curves
  if (!categorical && !use_logmlogmp && is.null(pred_range_df) && is.null(km_df) && is.null(rug_df) &&
      (!isTRUE(show_ci) || identical(ci_direction, "twoSided"))) {
    df_ord <- df[order(match(df$Series, series_lvls), df$x_val), , drop = FALSE]
    has_ci <- isTRUE(show_ci) && any(is.finite(df_ord$lo_val) & is.finite(df_ord$hi_val))
    obs_pts <- NULL
    if (!is.null(obs_df) && nrow(obs_df) > 0L) {
      ob <- data.frame(x_val = x_tr(obs_df$x), y_val = y_tr(obs_df$estimate))
      ob <- ob[is.finite(ob$x_val) & is.finite(ob$y_val), , drop = FALSE]
      if (nrow(ob) > 0L) obs_pts <- ob
    }
    ch <- jaspGraphsNg::jg_curve_with_bands(
      df          = df_ord,
      x           = "x_val",
      y           = "y_val",
      group       = if (multi) "Series" else NULL,
      ci_lower    = if (has_ci) "lo_val" else NULL,
      ci_upper    = if (has_ci) "hi_val" else NULL,
      hlines      = if (isTRUE(is_relative) && is.finite(y_tr(1))) y_tr(1) else NULL,
      points_df   = obs_pts,
      x_label     = x_lbl,
      y_label     = y_lbl,
      group_label = "Series",
      group_order = series_lvls,
      x_scale     = x_sc,
      y_scale     = y_sc,
      width       = as.integer(width),
      height      = as.integer(height)
    )
    ch <- .surv_apply_axis_ticks(ch, x_values = x_brks, y_values = y_brks)
    if (isTRUE(multi)) {
      ch <- .surv_apply_legend_config(ch, legend_pos = legend_pos, labels = series_lvls, width = as.integer(width), title = "Series")
    }
    if (!is.null(panel_title) && nzchar(panel_title)) {
      ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(panel_title))
    }
    return(ch)
  }

  y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)
  y_lo_enc <- function(fld) jaspGraphsNg::vl_q(fld, title = y_lbl, scale = y_sc, axis = y_ax)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n(
      "Series", title = "Series", sort = series_lvls,
      scale  = jaspGraphsNg::jg_discrete_color_scale(series_lvls, palette_name = color_palette),
      legend = .surv_make_legend("Series", legend_pos = legend_pos, show = TRUE)
    )
  } else NULL

  layers <- list()

  # 1. Prediction interval ribbon / linerange (event-time variability)
  if (!is.null(pred_range_df) && nrow(pred_range_df) > 0L) {
    pr <- pred_range_df
    pr$lo_val <- y_tr(pr$lower); pr$hi_val <- y_tr(pr$upper)
    if (categorical) {
      pr$x_val <- unname(x_pos_map[as.character(pr$x)]) + unname(ser_off[as.character(pr$Series)])
      pr <- pr[is.finite(pr$x_val) & is.finite(pr$lo_val) & is.finite(pr$hi_val), , drop = FALSE]
      if (nrow(pr) > 0L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pr) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 5, opacity = 0.25, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_lo_enc("lo_val"), y2 = jaspGraphsNg::vl_field("hi_val"))
      }
    } else {
      pr$x_val <- x_tr(pr$x)
      pr <- pr[is.finite(pr$x_val) & is.finite(pr$lo_val) & is.finite(pr$hi_val), , drop = FALSE]
      pr <- pr[order(pr$Series, pr$x_val), , drop = FALSE]
      if (nrow(pr) > 0L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pr) |>
          jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_lo_enc("lo_val"), y2 = jaspGraphsNg::vl_field("hi_val"), detail = jaspGraphsNg::vl_n("Group"))
      }
    }
  }

  # 2. Confidence intervals (ribbon, 1-sided dashed line, or categorical errorbar)
  if (isTRUE(show_ci)) {
    if (categorical) {
      eb <- df
      eb$b_lo <- if (identical(ci_direction, "upper")) eb$y_val else eb$lo_val
      eb$b_hi <- if (identical(ci_direction, "lower")) eb$y_val else eb$hi_val
      eb <- eb[is.finite(eb$b_lo) & is.finite(eb$b_hi), , drop = FALSE]
      if (nrow(eb) > 0L) {
        layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(eb) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, clip = TRUE),
          x = x_enc, y = y_lo_enc("b_lo"), y2 = jaspGraphsNg::vl_field("b_hi"), color = col_enc
        )
      }
    } else if (identical(ci_direction, "twoSided")) {
      rib <- df[is.finite(df$lo_val) & is.finite(df$hi_val), , drop = FALSE]
      rib <- rib[order(rib$Series, rib$x_val), , drop = FALSE]
      if (nrow(rib) > 0L) {
        layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(rib) |> jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE),
          x = x_enc, y = y_lo_enc("lo_val"), y2 = jaspGraphsNg::vl_field("hi_val"), color = col_enc
        )
      }
    } else {
      bcol <- if (identical(ci_direction, "lower")) "lo_val" else "hi_val"
      bnd <- df[is.finite(df[[bcol]]), , drop = FALSE]
      bnd <- bnd[order(bnd$Series, bnd$x_val), , drop = FALSE]
      if (nrow(bnd) > 0L) {
        bnd$b_val <- bnd[[bcol]]
        layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(bnd) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE),
          x = x_enc, y = y_lo_enc("b_val"), color = col_enc
        )
      }
    }
  }

  # 3. Reference line y = 1 for Time Ratio / Acceleration Factor
  if (isTRUE(is_relative) && is.finite(y_tr(1))) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y_ref = y_tr(1))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_lo_enc("y_ref"))
  }

  # 4. Kaplan-Meier step-after overlay
  if (!is.null(km_df) && nrow(km_df) > 0L && !categorical) {
    km <- km_df
    km$x_val <- x_tr(km$at); km$y_val <- y_tr(km$estimate); km$lo_val <- y_tr(km$lCi); km$hi_val <- y_tr(km$uCi)
    km <- km[is.finite(km$x_val) & is.finite(km$y_val), , drop = FALSE]
    km <- km[order(km$Series, km$x_val), , drop = FALSE]
    if (nrow(km) > 0L) {
      if (isTRUE(show_ci)) {
        km_ci <- km[is.finite(km$lo_val) & is.finite(km$hi_val), , drop = FALSE]
        if (nrow(km_ci) > 0L) {
          layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
            jaspGraphsNg::vl_chart(km_ci) |> jaspGraphsNg::vl_mark_area(interpolate = "step-after", opacity = 0.14, clip = TRUE),
            x = x_enc, y = y_lo_enc("lo_val"), y2 = jaspGraphsNg::vl_field("hi_val"), color = col_enc
          )
        }
      }
      layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(km) |> jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 1.8, strokeDash = c(4, 3), clip = TRUE),
        x = x_enc, y = y_enc, color = col_enc
      )
    }
  }

  # 5. Main predicted curve / points
  tt_base <- list(
    if (categorical) jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl) else jaspGraphsNg::vl_tooltip("x_val:Q", format = ".3f", title = x_lbl),
    jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
  )
  tt_all <- if (multi) c(list(jaspGraphsNg::vl_tooltip("Series:N", title = "Series")), tt_base) else tt_base

  if (categorical) {
    if (isTRUE(connect_levels) && length(unique(df$x_cat)) > 1L) {
      layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(df[order(df$Series, df$x_val), , drop = FALSE]) |> jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE),
        x = x_enc, y = y_enc, color = col_enc
      )
    }
    layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
      jaspGraphsNg::vl_chart(df) |> jaspGraphsNg::vl_mark_circle(size = 64, clip = TRUE),
      x = x_enc, y = y_enc, color = col_enc, tooltip = tt_all
    )
  } else {
    layers[[length(layers) + 1L]] <- .surv_vl_encode_opt(
      jaspGraphsNg::vl_chart(df[order(df$Series, df$x_val), , drop = FALSE]) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE),
      x = x_enc, y = y_enc, color = col_enc, tooltip = tt_all
    )
  }

  # 6. Optional observed event points & censoring rug ticks
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    ob <- obs_df; ob$y_val <- y_tr(ob$estimate)
    ob$x_val <- if (categorical) {
      unname(x_pos_map[as.character(ob$x)]) + ((seq_len(nrow(ob)) * 0.61803398875) %% 1 - 0.5) * 0.18
    } else x_tr(ob$x)
    ob <- ob[is.finite(ob$x_val) & is.finite(ob$y_val), , drop = FALSE]
    if (nrow(ob) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ob) |>
        jaspGraphsNg::vl_mark_circle(size = 36, opacity = 0.5, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
  }
  if (!is.null(rug_df) && nrow(rug_df) > 0L && !categorical) {
    rg <- rug_df; rg$x_val <- x_tr(rg$x)
    rg <- rg[is.finite(rg$x_val), , drop = FALSE]
    if (nrow(rg) > 0L) {
      rg$y_val <- rep(min(df$y_val, na.rm = TRUE), nrow(rg))
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rg) |>
        jaspGraphsNg::vl_mark_tick(thickness = 1.2, size = 7, orient = "vertical", opacity = 0.55, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
  }

  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (!is.null(panel_title) && nzchar(panel_title)) {
    ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(panel_title))
  }
  if (multi) {
    ch <- ch |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  ch
}

.sap_vl_prediction_plot <- function(df, x_label, y_label, categorical = FALSE,
                                    connect_levels = TRUE, x_scale_obj = NULL,
                                    y_scale_type = "none", is_probability = FALSE,
                                    is_percentile_x = FALSE, is_relative = FALSE,
                                    show_ci = TRUE, ci_direction = "twoSided",
                                    pred_range_df = NULL, km_df = NULL,
                                    obs_df = NULL, rug_df = NULL,
                                    color_palette = "colorblind", legend_pos = "right",
                                    width = 480L, height = 320L) {
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  panels <- unique(as.character(df$Panel))
  panels <- panels[!is.na(panels)]
  if (length(panels) <= 1L) {
    return(.sap_vl_prediction_single_panel(
      df = df, x_label = x_label, y_label = y_label, categorical = categorical,
      connect_levels = connect_levels, x_scale_obj = x_scale_obj, y_scale_type = y_scale_type,
      is_probability = is_probability, is_percentile_x = is_percentile_x, is_relative = is_relative,
      show_ci = show_ci, ci_direction = ci_direction, pred_range_df = pred_range_df, km_df = km_df,
      obs_df = obs_df, rug_df = rug_df, color_palette = color_palette, legend_pos = legend_pos,
      panel_title = if (length(panels) == 1L && nzchar(panels[1L])) panels[1L] else NULL,
      width = width, height = height
    ))
  }

  sub_w <- max(280L, as.integer(round(width * 0.72)))
  sub_h <- max(220L, as.integer(round(height * 0.78)))
  charts <- Filter(Negate(is.null), lapply(panels, function(pn) {
    sub_df <- df[as.character(df$Panel) == pn, , drop = FALSE]
    sub_pr <- if (!is.null(pred_range_df)) pred_range_df[as.character(pred_range_df$Panel) == pn, , drop = FALSE] else NULL
    sub_km <- if (!is.null(km_df)) km_df[as.character(km_df$Panel) == pn, , drop = FALSE] else NULL
    sub_ob <- if (!is.null(obs_df)) obs_df[as.character(obs_df$Panel) == pn, , drop = FALSE] else NULL
    sub_rg <- if (!is.null(rug_df)) rug_df[as.character(rug_df$Panel) == pn, , drop = FALSE] else NULL
    .sap_vl_prediction_single_panel(
      df = sub_df, x_label = x_label, y_label = y_label, categorical = categorical,
      connect_levels = connect_levels, x_scale_obj = x_scale_obj, y_scale_type = y_scale_type,
      is_probability = is_probability, is_percentile_x = is_percentile_x, is_relative = is_relative,
      show_ci = show_ci, ci_direction = ci_direction, pred_range_df = sub_pr, km_df = sub_km,
      obs_df = sub_ob, rug_df = sub_rg, color_palette = color_palette, legend_pos = legend_pos,
      panel_title = pn, width = sub_w, height = sub_h
    )
  }))
  .sap_vl_grid_concat(charts, ncol = 2L)
}

# ---- 2. 2D Contour / Heatmap Plot via `jaspGraphsNg::jg_contour_plot()` ----

.sap_vl_contour_single_panel <- function(surface_df,
                                         x_label,
                                         y_label,
                                         z_label,
                                         levels = numeric(0),
                                         separate_lines = FALSE,
                                         heatmap_log = FALSE,
                                         obs_df = NULL,
                                         color_palette = "colorblind",
                                         legend_pos = "right",
                                         panel_title = NULL,
                                         width = 380L,
                                         height = 340L) {
  df <- surface_df[is.finite(surface_df$x) & is.finite(surface_df$y) & is.finite(surface_df$estimate), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)
  x_lbl <- jaspNg::jasp_decode(x_label)
  y_lbl <- jaspNg::jasp_decode(y_label)
  z_lbl <- jaspNg::jasp_decode(z_label)

  xs <- sort(unique(df$x))
  ys <- sort(unique(df$y))
  if (length(xs) < 2L || length(ys) < 2L) return(NULL)
  line_grps <- unique(as.character(df$Line))

  obs_layer <- NULL
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    ob <- obs_df[is.finite(obs_df$x) & is.finite(obs_df$y), , drop = FALSE]
    if (nrow(ob) > 0L) {
      obs_layer <- jaspGraphsNg::vl_chart(ob) |>
        jaspGraphsNg::vl_mark_circle(size = 34, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_lbl), y = jaspGraphsNg::vl_q("y", title = y_lbl))
    }
  }

  # 1. Single-surface heatmap+contours or single-group contour lines -> `jaspGraphsNg::jg_contour_plot()`
  if (!isTRUE(separate_lines) || length(line_grps) <= 1L) {
    hm <- df[as.character(df$Line) == line_grps[1L], , drop = FALSE]
    if (!isTRUE(separate_lines) && isTRUE(heatmap_log)) hm <- hm[hm$estimate > 0, , drop = FALSE]
    if (nrow(hm) == 0L) return(NULL)
    ch <- jaspGraphsNg::jg_contour_plot(
      grid_df      = hm,
      x            = "x",
      y            = "y",
      z            = "estimate",
      x_label      = x_lbl,
      y_label      = y_lbl,
      z_label      = z_lbl,
      levels       = if (length(levels) > 0L) levels else NULL,
      show_heatmap = !isTRUE(separate_lines),
      show_lines   = TRUE,
      show_labels  = TRUE,
      color_scheme = color_palette,
      width        = as.integer(width),
      height       = as.integer(height)
    )
    if (!isTRUE(separate_lines) && isTRUE(heatmap_log) && !is.null(ch$layer) && length(ch$layer) >= 1L) {
      ch$layer[[1L]]$encoding$color$scale$type <- "log"
    }
    ch <- .surv_vl_append_layers(ch, extra = list(obs_layer), has_group = FALSE)
    if (!is.null(panel_title) && nzchar(panel_title)) {
      ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(panel_title))
    }
    return(ch)
  }

  # 2. Multi-surface separate-lines comparison (color by level + strokeDash by Line group)
  x_enc <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(domain = as.numeric(range(xs)), zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("y", title = y_lbl, scale = jaspGraphsNg::vl_scale(domain = as.numeric(range(ys)), zero = FALSE))
  contour_lines_list <- list()
  piece_counter <- 0L
  jaspNg::jasp_with_sandbox_guards({
    for (lg in line_grps) {
      sub <- df[as.character(df$Line) == lg, , drop = FALSE]
      zmat <- matrix(NA_real_, nrow = length(xs), ncol = length(ys))
      zmat[cbind(match(sub$x, xs), match(sub$y, ys))] <- sub$estimate
      if (length(levels) > 0L && any(is.finite(zmat))) {
        cl <- tryCatch(grDevices::contourLines(x = xs, y = ys, z = zmat, levels = levels), error = function(e) list())
        for (seg in cl) {
          if (length(seg$x) < 2L) next
          piece_counter <- piece_counter + 1L
          contour_lines_list[[length(contour_lines_list) + 1L]] <- data.frame(
            x         = as.numeric(seg$x),
            y         = as.numeric(seg$y),
            level_num = rep(seg$level, length(seg$x)),
            level_lbl = rep(format(signif(seg$level, 4), trim = TRUE), length(seg$x)),
            Line      = rep(if (nzchar(lg)) lg else "Surface", length(seg$x)),
            piece_id  = rep(paste0("p", piece_counter), length(seg$x)),
            vertex_i  = seq_along(seg$x),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  })
  cl_df <- .sap_safe_rbind(contour_lines_list)
  if (is.null(cl_df) || nrow(cl_df) == 0L) return(NULL)
  lvl_ord <- unique(cl_df$level_lbl[order(cl_df$level_num)])
  col_enc <- jaspGraphsNg::vl_n(
    "level_lbl", title = z_lbl, sort = lvl_ord,
    scale  = jaspGraphsNg::jg_discrete_color_scale(lvl_ord, palette_name = color_palette),
    legend = .surv_make_legend(z_lbl, legend_pos = legend_pos, show = TRUE)
  )
  layers <- list(
    jaspGraphsNg::vl_chart(cl_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        strokeDash = jaspGraphsNg::vl_n("Line", title = "Group", legend = .surv_make_legend("Group", legend_pos = legend_pos, show = TRUE)),
        detail = jaspGraphsNg::vl_n("piece_id"), order = jaspGraphsNg::vl_q("vertex_i")
      )
  )
  if (!is.null(obs_layer)) layers[[length(layers) + 1L]] <- obs_layer
  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (!is.null(panel_title) && nzchar(panel_title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(panel_title))
  if (length(lvl_ord) > 1L) ch <- ch |> jaspGraphsNg::vl_resolve_scale(color = "shared") |> jaspGraphsNg::vl_resolve_legend(color = "shared")
  ch
}

# ---- 3. Custom Prediction Plot (Manual / Dataset / Secondary) ---------------

.sap_vl_custom_prediction_plot <- function(df,
                                           y_label,
                                           scalar = FALSE,
                                           y_scale_type = "none",
                                           is_probability = FALSE,
                                           show_ci = TRUE,
                                           ci_direction = "twoSided",
                                           pred_range_df = NULL,
                                           series_title = "Series",
                                           color_palette = "colorblind",
                                           legend_pos = "right",
                                           width = 480L,
                                           height = 320L) {
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  df$x <- df$Observation
  df$Panel <- ""
  if (isTRUE(scalar)) df$Series <- "Prediction"
  .sap_vl_prediction_single_panel(
    df = df, x_label = "Observation", y_label = y_label, categorical = TRUE,
    connect_levels = length(unique(as.character(df$Observation))) > 1L,
    y_scale_type = y_scale_type, is_probability = is_probability,
    show_ci = show_ci, ci_direction = ci_direction, pred_range_df = pred_range_df,
    color_palette = color_palette, legend_pos = legend_pos, width = width, height = height
  )
}

# ---- 4. Density Diagnostic & Mixture Component Plot via `jg_curve_with_bands()` ----

.sap_vl_distribution_plot <- function(plot_data,
                                      y_label = "Density",
                                      log_x = TRUE,
                                      log_y = FALSE,
                                      is_probability = FALSE,
                                      show_ci = FALSE,
                                      ci_direction = "twoSided",
                                      observed_hist = NULL,
                                      color_palette = "colorblind",
                                      legend_pos = "right",
                                      title = NULL,
                                      width = 500L,
                                      height = 320L) {
  if (is.null(plot_data) || nrow(plot_data) == 0L) return(NULL)
  df <- plot_data
  if (isTRUE(log_x)) df <- df[is.finite(df$at) & df$at > 0, , drop = FALSE]
  if (isTRUE(log_y)) df <- df[is.finite(df$estimate) & df$estimate > 0, , drop = FALSE]
  df <- df[is.finite(df$at) & is.finite(df$estimate), , drop = FALSE]
  if (nrow(df) == 0L) return(NULL)

  has_dist <- "Distribution" %in% names(df) && length(unique(as.character(df$Distribution))) > 1L
  has_comp <- "Component" %in% names(df) && length(unique(as.character(df$Component))) > 1L
  if (has_dist && has_comp) {
    df$Series <- paste(as.character(df$Distribution), as.character(df$Component), sep = ": ")
    leg_title <- "Distribution / Component"
  } else if (has_dist) {
    df$Series <- as.character(df$Distribution)
    leg_title <- "Distribution"
  } else if (has_comp) {
    df$Series <- as.character(df$Component)
    leg_title <- "Component"
  } else {
    df$Series <- as.character(df$Component %||% "Fitted")
    leg_title <- "Series"
  }
  df$is_main <- as.character(df$Component) == levels(factor(df$Component))[1L]
  ser_lvls <- unique(df$Series)
  multi <- length(ser_lvls) > 1L
  df <- df[order(match(df$Series, ser_lvls), df$at), , drop = FALSE]

  # Restrict CI ribbons/bounds to the primary mixture/fitted curve(s)
  if ("lCi" %in% names(df)) df$lCi[!df$is_main] <- NA_real_
  if ("uCi" %in% names(df)) df$uCi[!df$is_main] <- NA_real_

  x_lbl <- if (isTRUE(log_x)) "Time (log scale)" else "Time"
  y_lbl <- if (isTRUE(log_y)) sprintf("%s (log scale)", y_label) else y_label

  x_vals <- c(df$at, if (!is.null(observed_hist)) c(observed_hist$lower, observed_hist$upper))
  x_vals <- x_vals[is.finite(x_vals) & (!isTRUE(log_x) | x_vals > 0)]
  x_rng <- range(x_vals)
  if (!all(is.finite(x_rng)) || diff(x_rng) <= 0) x_rng <- c(if (log_x) 0.1 else 0, 1)
  x_brks <- NULL
  if (isTRUE(log_x)) {
    lx <- .surv_nice_log_domain_and_ticks(x_rng[1L], x_rng[2L])
    x_brks <- lx$ticks
    x_sc <- jaspGraphsNg::vl_scale(type = "log", domain = as.numeric(lx$domain), nice = FALSE)
  } else {
    x_lo <- min(0, x_rng[1L])
    x_brks <- jaspGraphsNg::jg_pretty_breaks(x_lo, x_rng[2L], n = 6L)
    x_dom <- c(min(x_lo, x_brks[1L]), max(x_rng[2L], x_brks[length(x_brks)]))
    x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(x_dom), zero = TRUE, nice = FALSE)
  }

  y_brks <- NULL
  if (isTRUE(log_y)) {
    y_sc <- jaspGraphsNg::vl_scale(type = "log")
  } else if (isTRUE(is_probability)) {
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
  } else {
    yr <- .surv_plot_estimate_range(
      estimate = c(df$estimate, if (!is.null(observed_hist)) c(observed_hist$density, 0)),
      l_ci     = if (isTRUE(show_ci) && "lCi" %in% names(df)) df$lCi else numeric(0),
      u_ci     = if (isTRUE(show_ci) && "uCi" %in% names(df)) df$uCi else numeric(0),
      bounded  = FALSE
    )
    if (!all(is.finite(yr)) || diff(yr) <= 0) yr <- c(0, 1)
    y_lo <- min(0, yr[1L])
    y_brks <- jaspGraphsNg::jg_pretty_breaks(y_lo, yr[2L], n = 5L)
    y_dom <- c(min(y_lo, y_brks[1L]), max(yr[2L], y_brks[length(y_brks)]))
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = TRUE, nice = FALSE)
  }

  use_two_ci <- isTRUE(show_ci) && identical(ci_direction, "twoSided") &&
    all(c("lCi", "uCi") %in% names(df)) && any(is.finite(df$lCi) & is.finite(df$uCi))

  ch <- jaspGraphsNg::jg_curve_with_bands(
    df          = df,
    x           = "at",
    y           = "estimate",
    group       = if (multi) "Series" else NULL,
    ci_lower    = if (use_two_ci) "lCi" else NULL,
    ci_upper    = if (use_two_ci) "uCi" else NULL,
    x_label     = x_lbl,
    y_label     = y_lbl,
    group_label = leg_title,
    group_order = ser_lvls,
    x_scale     = x_sc,
    y_scale     = y_sc,
    width       = as.integer(width),
    height      = as.integer(height)
  )

  prepend <- list()
  if (!is.null(observed_hist) && nrow(observed_hist) > 0L && !isTRUE(log_y)) {
    hb <- observed_hist
    if (isTRUE(log_x)) hb$lower <- pmax(hb$lower, x_rng[1L])
    hb <- hb[is.finite(hb$lower) & is.finite(hb$upper) & hb$upper > hb$lower & is.finite(hb$density), , drop = FALSE]
    if (nrow(hb) > 0L) {
      prepend[[1L]] <- jaspGraphsNg::vl_chart(hb) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.35, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("lower", title = x_lbl, scale = x_sc, bin = list(binned = TRUE)),
          x2 = jaspGraphsNg::vl_field("upper"),
          y  = jaspGraphsNg::vl_q("density", title = y_lbl, scale = y_sc)
        )
    }
  }

  extra <- list()
  if (isTRUE(show_ci) && !identical(ci_direction, "twoSided")) {
    bcol <- if (identical(ci_direction, "lower")) "lCi" else "uCi"
    if (bcol %in% names(df)) {
      bnd <- df[df$is_main & is.finite(df[[bcol]]), , drop = FALSE]
      if (nrow(bnd) > 0L) {
        bdf <- data.frame(x = bnd$at, y = bnd[[bcol]], group = bnd$Series, stringsAsFactors = FALSE)
        col_g <- if (multi) jaspGraphsNg::vl_n("group", title = leg_title, sort = ser_lvls, legend = jaspGraphsNg::vl_legend(title = leg_title)) else NULL
        extra[[1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE),
          x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
          y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc),
          color = col_g
        )
      }
    }
  }

  ch <- .surv_vl_append_layers(ch, extra = extra, prepend = prepend, has_group = multi)
  ch <- .surv_apply_axis_ticks(ch, x_values = x_brks, y_values = y_brks)
  if (isTRUE(multi)) {
    ch <- .surv_apply_legend_config(ch, legend_pos = legend_pos, labels = ser_lvls, width = as.integer(width), title = leg_title)
  }
  if (!is.null(title) && nzchar(title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(title))
  ch
}

# ---- 5. Probability Paper Plot via `jaspGraphsNg::jg_probability_paper()` ----

.sap_vl_probability_paper <- function(prob_data,
                                      options,
                                      title = NULL,
                                      width = 500L,
                                      height = 380L) {
  emp   <- prob_data$empirical
  crv   <- prob_data$curve
  cens  <- prob_data$censoring
  canv  <- prob_data$canvas
  log_x <- identical(canv[["xTransform"]], "log")

  all_dists <- unique(stats::na.omit(c(crv$Distribution, emp$Distribution, cens$Distribution)))
  all_lvls  <- unique(stats::na.omit(c(crv$Level, emp$Level, cens$Level)))
  has_dist  <- length(all_dists) > 1L
  has_lvl   <- length(all_lvls) > 1L
  make_ser <- function(d) {
    if (nrow(d) == 0L) return(character(0))
    if (has_dist && has_lvl) {
      ifelse(is.na(d$Level) | !nzchar(d$Level), as.character(d$Distribution),
             paste(as.character(d$Distribution), as.character(d$Level), sep = " | "))
    } else if (has_dist) as.character(d$Distribution)
    else if (has_lvl) as.character(d$Level)
    else rep("Fitted", nrow(d))
  }
  emp$Series  <- make_ser(emp)
  crv$Series  <- make_ser(crv)
  cens$Series <- make_ser(cens)
  ser_lvls <- unique(c(crv$Series, emp$Series, cens$Series))
  ser_lvls <- ser_lvls[!is.na(ser_lvls) & nzchar(ser_lvls)]
  if (length(ser_lvls) == 0L) ser_lvls <- "Fitted"
  multi <- length(ser_lvls) > 1L
  leg_title <- if (has_dist && has_lvl) "Series" else if (has_dist) "Distribution" else "Strata"

  y_fn  <- canv[["transform"]]
  p_dom <- c(0.001, 0.999)
  y_dom <- range(y_fn(p_dom))
  clamp_y <- function(p) y_fn(pmin(pmax(as.numeric(p), p_dom[1L]), p_dom[2L]))

  p_ticks <- if (identical(canv[["name"]], "exponentialProbability")) {
    c(0.01, 0.30, 0.50, 0.70, 0.80, 0.90, 0.95, 0.99)
  } else {
    c(0.001, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 0.999)
  }
  y_ticks <- list(
    values = y_fn(p_ticks),
    labels = paste0(formatC(100 * p_ticks, format = "fg", digits = 3), "%")
  )

  x_lbl <- if (isTRUE(prob_data$adjusted)) {
    if (log_x) "Adjusted time (log scale)" else "Adjusted time"
  } else canv[["xLabel"]]
  y_lbl <- sprintf("Failure Probability (%s scale)", canv[["label"]])

  t_vals <- c(emp$time, crv$time, cens$time)
  t_vals <- t_vals[is.finite(t_vals) & t_vals > 0]
  if (length(t_vals) == 0L) return(NULL)
  t_rng <- range(t_vals)
  if (t_rng[1L] == t_rng[2L]) t_rng <- c(t_rng[1L] * 0.8, t_rng[2L] * 1.2)

  x_fn <- if (log_x) log else identity
  x_ticks <- if (log_x) {
    tb <- jaspNg::jasp_with_sandbox_guards(grDevices::axisTicks(log10(t_rng), log = TRUE))
    tb <- tb[is.finite(tb) & tb > 0]
    if (length(tb) > 0L) list(values = log(tb), labels = formatC(tb, format = "fg", digits = 3)) else NULL
  } else NULL

  show_fit <- nrow(crv) > 0L && isTRUE(options[["probabilityPlotFittedCurve"]])
  show_ci  <- show_fit && isTRUE(options[["probabilityPlotConfidenceIntervals"]])
  ci_dir   <- options[["confidenceIntervalBounds"]] %||% "twoSided"

  fit_df <- NULL
  one_sided_df <- NULL
  if (show_fit) {
    crv <- crv[is.finite(crv$time) & crv$time > 0 & is.finite(crv$probability), , drop = FALSE]
    crv <- crv[order(match(crv$Series, ser_lvls), crv$time), , drop = FALSE]
    if (nrow(crv) > 0L) {
      crv$x_val  <- x_fn(crv$time)
      crv$y_val  <- clamp_y(crv$probability)
      crv$lo_val <- ifelse(is.finite(crv$lCi), clamp_y(crv$lCi), NA_real_)
      crv$hi_val <- ifelse(is.finite(crv$uCi), clamp_y(crv$uCi), NA_real_)
      fit_df <- data.frame(x = crv$x_val, y = crv$y_val, stringsAsFactors = FALSE)
      if (multi) fit_df$group <- crv$Series
      if (show_ci && identical(ci_dir, "twoSided")) {
        fit_df$ci_lower <- crv$lo_val
        fit_df$ci_upper <- crv$hi_val
      } else if (show_ci) {
        bcol <- if (identical(ci_dir, "lower")) "lo_val" else "hi_val"
        ok_b <- is.finite(crv[[bcol]])
        if (any(ok_b)) {
          one_sided_df <- data.frame(x = crv$x_val[ok_b], y = crv[[bcol]][ok_b], group = crv$Series[ok_b], stringsAsFactors = FALSE)
        }
      }
    }
  }

  emp_ok <- emp[is.finite(emp$time) & emp$time > 0 & is.finite(emp$probability), , drop = FALSE]
  show_pts <- nrow(emp_ok) > 0L && isTRUE(options[["probabilityPlotEmpiricalPoints"]])

  if (show_pts) {
    emp_ok$x_val <- x_fn(emp_ok$time)
    emp_ok$y_val <- clamp_y(emp_ok$probability)
    ch <- jaspGraphsNg::jg_probability_paper(
      x           = emp_ok$x_val,
      y           = emp_ok$y_val,
      fit_df      = fit_df,
      group       = if (multi) factor(emp_ok$Series, levels = ser_lvls) else NULL,
      x_ticks     = x_ticks,
      y_ticks     = y_ticks,
      x_label     = x_lbl,
      y_label     = y_lbl,
      group_label = leg_title,
      width       = as.integer(width),
      height      = as.integer(height)
    )

    extra <- list()
    col_g <- if (multi) jaspGraphsNg::vl_n("group", title = leg_title, sort = ser_lvls, legend = jaspGraphsNg::vl_legend(title = leg_title)) else NULL
    x_e <- jaspGraphsNg::vl_q("x", scale = jaspGraphsNg::vl_scale(zero = FALSE))
    y_e <- jaspGraphsNg::vl_q("y", scale = jaspGraphsNg::vl_scale(zero = FALSE))

    if (!is.null(one_sided_df) && nrow(one_sided_df) > 0L) {
      extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(one_sided_df) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE),
        x = x_e, y = y_e, color = col_g
      )
    }
    if (isTRUE(options[["probabilityPlotEmpiricalPointsCoordinates"]])) {
      tdf <- data.frame(x = emp_ok$x_val, y = emp_ok$y_val, label = emp_ok$label, group = emp_ok$Series, stringsAsFactors = FALSE)
      extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
        jaspGraphsNg::vl_chart(tdf) |> jaspGraphsNg::vl_mark_text(dy = -9, fontSize = 9, clip = TRUE),
        x = x_e, y = y_e, text = jaspGraphsNg::vl_text("label"), color = col_g
      )
    }
    if (nrow(cens) > 0L && isTRUE(options[["probabilityPlotCensoringEvents"]])) {
      ce <- cens[is.finite(cens$time) & cens$time > 0, , drop = FALSE]
      if (nrow(ce) > 0L) {
        y_floor <- min(c(emp_ok$y_val, if (!is.null(fit_df)) fit_df$y else y_dom[1L]), na.rm = TRUE)
        cdf <- data.frame(x = x_fn(ce$time), y = rep(y_floor, nrow(ce)), group = ce$Series, stringsAsFactors = FALSE)
        extra[[length(extra) + 1L]] <- .surv_vl_encode_opt(
          jaspGraphsNg::vl_chart(cdf) |> jaspGraphsNg::vl_mark_tick(thickness = 1.4, size = 8, orient = "vertical", opacity = 0.65, clip = TRUE),
          x = x_e, y = y_e, color = col_g
        )
      }
    }
    ch <- .surv_vl_append_layers(ch, extra = extra, has_group = multi)
    if (!is.null(title) && nzchar(title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(title))
    return(ch)
  }

  # Curve-only fallback when empirical points are hidden
  if (is.null(fit_df) || nrow(fit_df) == 0L) return(NULL)
  ch <- jaspGraphsNg::jg_curve_with_bands(
    df          = fit_df,
    x           = "x",
    y           = "y",
    group       = if (multi) "group" else NULL,
    ci_lower    = if ("ci_lower" %in% names(fit_df)) "ci_lower" else NULL,
    ci_upper    = if ("ci_upper" %in% names(fit_df)) "ci_upper" else NULL,
    x_label     = x_lbl,
    y_label     = y_lbl,
    group_label = leg_title,
    group_order = ser_lvls,
    width       = as.integer(width),
    height      = as.integer(height)
  )
  if (!is.null(title) && nzchar(title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(title))
  ch
}
