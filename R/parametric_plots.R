# Theme-free Vega-Lite v6 plot builders for `ParametricSurvivalAnalysis` and
# `ParametricMixtureSurvivalAnalysis` via `jaspGraphsNg`.
#
# Invariants:
#   - 100% theme-free VL6 specs (zero hardcoded fonts/backgrounds, zero `jasp_zoom`)
#   - `clip = TRUE` on every mark (curve, ribbon, point, tick, rule, rect, bar, text)
#   - `vl_text()` for text marks (never `vl_t()`)
#   - `as.list()` on 1-element discrete `sort`/`domain`/`range`/`values`
#   - Consistent `color` encoding + `vl_resolve_scale/legend(color = "shared")` on
#     every multi-series layered plot so compiled Vega specs preserve legends.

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

  # Helper for Y coordinate transforms (`none`, `log`, `logmlogmp`)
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
    if (use_logy) {
      v[!is.finite(v) | v <= 0] <- NA_real_
    }
    v
  }

  # Helper for X coordinate transforms (modelTerm transformed in R; log via VL scale)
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
  df$y_val <- y_tr(df$estimate)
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

  # Build X encoding
  x_lbl <- jaspNg::jasp_decode(if (use_x_custom && !is.null(x_scale_obj$title)) x_scale_obj$title else x_label)
  if (categorical) {
    x_lvls <- if (is.factor(df$x)) levels(df$x) else unique(df$x_cat)
    x_lvls <- x_lvls[x_lvls %in% unique(df$x_cat)]
    # Numeric positions with deterministic dodge for multi-series categorical plots
    x_pos_map <- stats::setNames(seq_along(x_lvls), x_lvls)
    n_ser <- length(series_lvls)
    dodge_step <- if (n_ser > 1L) 0.28 / (n_ser - 1L) else 0
    ser_off <- if (n_ser > 1L) stats::setNames(seq(-0.14, 0.14, length.out = n_ser), series_lvls) else stats::setNames(0, series_lvls)
    df$x_val <- unname(x_pos_map[df$x_cat]) + unname(ser_off[as.character(df$Series)])
    t_expr <- .sap_vl_tick_label_expr(seq_along(x_lvls), x_lvls, tol = 0.25)
    x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(c(0.5, length(x_lvls) + 0.5)), zero = FALSE)
    x_ax <- jaspGraphsNg::vl_axis(values = as.list(as.numeric(seq_along(x_lvls))), labelExpr = t_expr, title = x_lbl)
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc, axis = x_ax)
  } else if (use_x_log) {
    x_sc <- jaspGraphsNg::vl_scale(type = "log")
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc)
  } else {
    xr <- range(df$x_val, na.rm = TRUE)
    if (diff(xr) <= 0) xr <- xr + c(-0.5, 0.5)
    x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(xr), zero = FALSE)
    x_enc <- jaspGraphsNg::vl_q("x_val", title = x_lbl, scale = x_sc)
  }

  # Build Y encoding
  y_lbl <- jaspNg::jasp_decode(y_label)
  if (use_logmlogmp) {
    p_ticks <- c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
    yt_vals <- log(-log1p(-p_ticks))
    yt_lbls <- paste0(formatC(100 * p_ticks, format = "fg", digits = 3), "%")
    yr <- range(c(df$y_val, if (isTRUE(show_ci)) c(df$lo_val, df$hi_val)), na.rm = TRUE)
    yr <- c(max(min(yt_vals) - 0.5, yr[1L]), min(max(yt_vals) + 0.5, yr[2L]))
    if (!all(is.finite(yr)) || diff(yr) <= 0) yr <- range(yt_vals)
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(yr), zero = FALSE)
    y_ax <- jaspGraphsNg::vl_axis(values = as.list(yt_vals), labelExpr = .sap_vl_tick_label_expr(yt_vals, yt_lbls, tol = 1e-2), title = y_lbl)
    y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)
  } else if (use_logy) {
    y_sc <- jaspGraphsNg::vl_scale(type = "log")
    y_ax <- jaspGraphsNg::vl_axis(title = y_lbl)
    y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)
  } else if (isTRUE(is_probability)) {
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
    y_ax <- jaspGraphsNg::vl_axis(title = y_lbl)
    y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)
  } else {
    yr <- if (isTRUE(show_ci)) {
      .surv_plot_estimate_range(
        estimate = df$y_val, l_ci = df$lo_val, u_ci = df$hi_val,
        bounded = FALSE, trim_lower = FALSE, at = df$x_val, group = df$Series
      )
    } else {
      range(df$y_val, na.rm = TRUE)
    }
    if (!is.null(pred_range_df) && nrow(pred_range_df) > 0L) {
      yr <- range(c(yr, y_tr(pred_range_df$lower), y_tr(pred_range_df$upper)), na.rm = TRUE)
    }
    if (!all(is.finite(yr))) yr <- c(0, 1)
    if (diff(yr) <= 0) yr <- yr + c(-0.5, 0.5)
    yb <- jaspGraphsNg::jg_pretty_breaks(yr[1L], yr[2L], n = 5L)
    y_dom <- range(c(yr, yb))
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE)
    y_ax <- jaspGraphsNg::vl_axis(title = y_lbl)
    y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)
  }

  # Consistent shared color scale & legend across all layers
  pal_sc <- jaspGraphsNg::jg_discrete_color_scale(series_lvls, palette_name = color_palette)
  leg_obj <- .surv_make_legend("Series", legend_pos = legend_pos, show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("Series", title = "Series", sort = as.list(series_lvls), scale = pal_sc, legend = leg_obj)
  } else NULL

  layers <- list()

  # 1. Prediction interval ribbon / linerange (event-time variability)
  if (!is.null(pred_range_df) && nrow(pred_range_df) > 0L) {
    pr <- pred_range_df
    pr$lo_val <- y_tr(pr$lower)
    pr$hi_val <- y_tr(pr$upper)
    if (categorical) {
      pr$x_val <- unname(x_pos_map[as.character(pr$x)]) + unname(ser_off[as.character(pr$Series)])
      pr <- pr[is.finite(pr$x_val) & is.finite(pr$lo_val) & is.finite(pr$hi_val), , drop = FALSE]
      if (nrow(pr) > 0L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pr) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 5, opacity = 0.25, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax),
            y2 = jaspGraphsNg::vl_field("hi_val")
          )
      }
    } else {
      pr$x_val <- x_tr(pr$x)
      pr <- pr[is.finite(pr$x_val) & is.finite(pr$lo_val) & is.finite(pr$hi_val), , drop = FALSE]
      pr <- pr[order(pr$Series, pr$x_val), , drop = FALSE]
      if (nrow(pr) > 0L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pr) |>
          jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x      = x_enc,
            y      = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax),
            y2     = jaspGraphsNg::vl_field("hi_val"),
            detail = jaspGraphsNg::vl_n("Group")
          )
      }
    }
  }

  # 2. Confidence intervals (ribbon for continuous two-sided, dashed line for one-sided, errorbar for categorical)
  if (isTRUE(show_ci)) {
    if (categorical) {
      eb <- df
      eb$b_lo <- if (identical(ci_direction, "upper")) eb$y_val else eb$lo_val
      eb$b_hi <- if (identical(ci_direction, "lower")) eb$y_val else eb$hi_val
      eb <- eb[is.finite(eb$b_lo) & is.finite(eb$b_hi), , drop = FALSE]
      if (nrow(eb) > 0L) {
        l_eb <- jaspGraphsNg::vl_chart(eb) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, clip = TRUE)
        if (multi) {
          l_eb <- l_eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_lo", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("b_hi"), color = col_enc)
        } else {
          l_eb <- l_eb |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_lo", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("b_hi"))
        }
        layers[[length(layers) + 1L]] <- l_eb
      }
    } else if (identical(ci_direction, "twoSided")) {
      rib <- df[is.finite(df$lo_val) & is.finite(df$hi_val), , drop = FALSE]
      rib <- rib[order(rib$Series, rib$x_val), , drop = FALSE]
      if (nrow(rib) > 0L) {
        l_rib <- jaspGraphsNg::vl_chart(rib) |> jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE)
        if (multi) {
          l_rib <- l_rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"), color = col_enc)
        } else {
          l_rib <- l_rib |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"))
        }
        layers[[length(layers) + 1L]] <- l_rib
      }
    } else {
      bcol <- if (identical(ci_direction, "lower")) "lo_val" else "hi_val"
      bnd <- df[is.finite(df[[bcol]]), , drop = FALSE]
      bnd <- bnd[order(bnd$Series, bnd$x_val), , drop = FALSE]
      if (nrow(bnd) > 0L) {
        bnd$b_val <- bnd[[bcol]]
        l_bnd <- jaspGraphsNg::vl_chart(bnd) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE)
        if (multi) {
          l_bnd <- l_bnd |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc, axis = y_ax), color = col_enc)
        } else {
          l_bnd <- l_bnd |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc, axis = y_ax))
        }
        layers[[length(layers) + 1L]] <- l_bnd
      }
    }
  }

  # 3. Reference line y = 1 for Time Ratio / Acceleration Factor
  if (isTRUE(is_relative)) {
    y_ref <- y_tr(1)
    if (is.finite(y_ref)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y_ref = y_ref)) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y_ref", title = y_lbl, scale = y_sc, axis = y_ax))
    }
  }

  # 4. Kaplan-Meier step-after overlay
  if (!is.null(km_df) && nrow(km_df) > 0L && !categorical) {
    km <- km_df
    km$x_val <- x_tr(km$at)
    km$y_val <- y_tr(km$estimate)
    km$lo_val <- y_tr(km$lCi)
    km$hi_val <- y_tr(km$uCi)
    km <- km[is.finite(km$x_val) & is.finite(km$y_val), , drop = FALSE]
    km <- km[order(km$Series, km$x_val), , drop = FALSE]
    if (nrow(km) > 0L) {
      if (isTRUE(show_ci)) {
        km_ci <- km[is.finite(km$lo_val) & is.finite(km$hi_val), , drop = FALSE]
        if (nrow(km_ci) > 0L) {
          l_kci <- jaspGraphsNg::vl_chart(km_ci) |>
            jaspGraphsNg::vl_mark_area(interpolate = "step-after", opacity = 0.14, clip = TRUE)
          if (multi) {
            l_kci <- l_kci |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"), color = col_enc)
          } else {
            l_kci <- l_kci |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"))
          }
          layers[[length(layers) + 1L]] <- l_kci
        }
      }
      l_km <- jaspGraphsNg::vl_chart(km) |>
        jaspGraphsNg::vl_mark_line(interpolate = "step-after", strokeWidth = 1.8, strokeDash = c(4, 3), clip = TRUE)
      if (multi) {
        l_km <- l_km |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc)
      } else {
        l_km <- l_km |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
      }
      layers[[length(layers) + 1L]] <- l_km
    }
  }

  # 5. Main predicted curve / points
  if (categorical) {
    if (isTRUE(connect_levels) && length(unique(df$x_cat)) > 1L) {
      df_ln <- df[order(df$Series, df$x_val), , drop = FALSE]
      l_ln <- jaspGraphsNg::vl_chart(df_ln) |> jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE)
      if (multi) {
        l_ln <- l_ln |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc)
      } else {
        l_ln <- l_ln |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
      }
      layers[[length(layers) + 1L]] <- l_ln
    }
    l_pt <- jaspGraphsNg::vl_chart(df) |> jaspGraphsNg::vl_mark_circle(size = 64, clip = TRUE)
    if (multi) {
      l_pt <- l_pt |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Series:N", title = "Series"),
          jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    } else {
      l_pt <- l_pt |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x_cat:N", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    }
    layers[[length(layers) + 1L]] <- l_pt
  } else {
    df_ln <- df[order(df$Series, df$x_val), , drop = FALSE]
    l_ln <- jaspGraphsNg::vl_chart(df_ln) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE)
    if (multi) {
      l_ln <- l_ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Series:N", title = "Series"),
          jaspGraphsNg::vl_tooltip("x_val:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    } else {
      l_ln <- l_ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x_val:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_lbl)
        )
      )
    }
    layers[[length(layers) + 1L]] <- l_ln
  }

  # 6. Optional observed event points
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    ob <- obs_df
    ob$y_val <- y_tr(ob$estimate)
    if (categorical) {
      jit <- ((seq_len(nrow(ob)) * 0.61803398875) %% 1 - 0.5) * 0.18
      ob$x_val <- unname(x_pos_map[as.character(ob$x)]) + jit
    } else {
      ob$x_val <- x_tr(ob$x)
    }
    ob <- ob[is.finite(ob$x_val) & is.finite(ob$y_val), , drop = FALSE]
    if (nrow(ob) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ob) |>
        jaspGraphsNg::vl_mark_circle(size = 36, opacity = 0.5, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
  }

  # 7. Optional censoring rug ticks along X axis
  if (!is.null(rug_df) && nrow(rug_df) > 0L && !categorical) {
    rg <- rug_df
    rg$x_val <- x_tr(rg$x)
    rg <- rg[is.finite(rg$x_val), , drop = FALSE]
    if (nrow(rg) > 0L) {
      y_base <- min(df$y_val, na.rm = TRUE)
      rg$y_val <- rep(y_base, nrow(rg))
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

# ---- 2. 2D Contour / Heatmap Plot (Pure R `contourLines` + VL6) -------------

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
  dx <- stats::median(diff(xs))
  dy <- stats::median(diff(ys))

  x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(range(xs)), zero = FALSE)
  y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(range(ys)), zero = FALSE)
  x_enc <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc)
  y_enc <- jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc)

  # Extract iso-contour polylines per Line surface via `grDevices::contourLines`
  contour_lines_list <- list()
  contour_labels_list <- list()
  piece_counter <- 0L
  line_grps <- unique(as.character(df$Line))
  for (lg in line_grps) {
    sub <- df[as.character(df$Line) == lg, , drop = FALSE]
    zmat <- matrix(NA_real_, nrow = length(xs), ncol = length(ys))
    ix <- match(sub$x, xs)
    iy <- match(sub$y, ys)
    zmat[cbind(ix, iy)] <- sub$estimate
    if (length(levels) > 0L && any(is.finite(zmat))) {
      cl <- tryCatch(grDevices::contourLines(x = xs, y = ys, z = zmat, levels = levels), error = function(e) list())
      for (seg in cl) {
        if (length(seg$x) < 2L) next
        piece_counter <- piece_counter + 1L
        lvl_str <- format(signif(seg$level, 4), trim = TRUE)
        contour_lines_list[[length(contour_lines_list) + 1L]] <- data.frame(
          x         = as.numeric(seg$x),
          y         = as.numeric(seg$y),
          level_num = rep(seg$level, length(seg$x)),
          level_lbl = rep(lvl_str, length(seg$x)),
          Line      = rep(if (nzchar(lg)) lg else "Surface", length(seg$x)),
          piece_id  = rep(paste0("p", piece_counter), length(seg$x)),
          vertex_i  = seq_along(seg$x),
          stringsAsFactors = FALSE
        )
        if (!isTRUE(separate_lines) && length(seg$x) >= 5L) {
          mid <- ceiling(length(seg$x) / 2L)
          contour_labels_list[[length(contour_labels_list) + 1L]] <- data.frame(
            x     = seg$x[mid],
            y     = seg$y[mid],
            label = lvl_str,
            n_pts = length(seg$x),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  cl_df <- .sap_safe_rbind(contour_lines_list)
  cl_lbl_df <- .sap_safe_rbind(contour_labels_list)
  if (!is.null(cl_lbl_df) && nrow(cl_lbl_df) > 0L) {
    cl_lbl_df <- cl_lbl_df[order(cl_lbl_df$n_pts, decreasing = TRUE), , drop = FALSE]
    cl_lbl_df <- cl_lbl_df[!duplicated(cl_lbl_df$label), , drop = FALSE]
  }

  layers <- list()
  has_multi_color <- FALSE

  if (!isTRUE(separate_lines)) {
    # Heatmap rect grid + neutral contour lines + level labels
    hm <- df[as.character(df$Line) == line_grps[1L], , drop = FALSE]
    hm$x0 <- hm$x - dx / 2
    hm$x1 <- hm$x + dx / 2
    hm$y0 <- hm$y - dy / 2
    hm$y1 <- hm$y + dy / 2
    if (isTRUE(heatmap_log)) hm <- hm[hm$estimate > 0, , drop = FALSE]
    if (nrow(hm) > 0L) {
      leg_hm <- .surv_make_legend(z_lbl, legend_pos = legend_pos, show = TRUE)
      c_sc <- if (isTRUE(heatmap_log)) jaspGraphsNg::vl_scale(type = "log") else jaspGraphsNg::vl_scale()
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hm) |>
        jaspGraphsNg::vl_mark_rect(clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x0", title = x_lbl, scale = x_sc),
          x2    = jaspGraphsNg::vl_field("x1"),
          y     = jaspGraphsNg::vl_q("y0", title = y_lbl, scale = y_sc),
          y2    = jaspGraphsNg::vl_field("y1"),
          color = jaspGraphsNg::vl_q("estimate", title = z_lbl, scale = c_sc, legend = leg_hm),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_lbl),
            jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = z_lbl)
          )
        )
    }
    if (!is.null(cl_df) && nrow(cl_df) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cl_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 1.1, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x      = x_enc,
          y      = y_enc,
          detail = jaspGraphsNg::vl_n("piece_id"),
          order  = jaspGraphsNg::vl_q("vertex_i")
        )
    }
    if (!is.null(cl_lbl_df) && nrow(cl_lbl_df) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cl_lbl_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = 9, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x    = x_enc,
          y    = y_enc,
          text = jaspGraphsNg::vl_text("label")
        )
    }
  } else {
    # Separate-lines contour mode: color by contour level, strokeDash by Line group
    if (is.null(cl_df) || nrow(cl_df) == 0L) return(NULL)
    lvl_ord <- unique(cl_df$level_lbl[order(cl_df$level_num)])
    pal_sc <- jaspGraphsNg::jg_discrete_color_scale(lvl_ord, palette_name = color_palette)
    leg_c <- .surv_make_legend(z_lbl, legend_pos = legend_pos, show = TRUE)
    has_multi_color <- length(lvl_ord) > 1L
    col_enc <- jaspGraphsNg::vl_n("level_lbl", title = z_lbl, sort = as.list(lvl_ord), scale = pal_sc, legend = leg_c)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cl_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x          = x_enc,
        y          = y_enc,
        color      = col_enc,
        strokeDash = jaspGraphsNg::vl_n("Line", title = "Group", legend = .surv_make_legend("Group", legend_pos = legend_pos, show = length(line_grps) > 1L)),
        detail     = jaspGraphsNg::vl_n("piece_id"),
        order      = jaspGraphsNg::vl_q("vertex_i")
      )
  }

  # Optional observed covariate points
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    ob <- obs_df[is.finite(obs_df$x) & is.finite(obs_df$y), , drop = FALSE]
    if (nrow(ob) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ob) |>
        jaspGraphsNg::vl_mark_circle(size = 34, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
  }

  if (length(layers) == 0L) return(NULL)
  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (!is.null(panel_title) && nzchar(panel_title)) {
    ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(panel_title))
  }
  if (has_multi_color) {
    ch <- ch |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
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
    df             = df,
    x_label        = "Observation",
    y_label        = y_label,
    categorical    = TRUE,
    connect_levels = length(unique(as.character(df$Observation))) > 1L,
    y_scale_type   = y_scale_type,
    is_probability = is_probability,
    show_ci        = show_ci,
    ci_direction   = ci_direction,
    pred_range_df  = pred_range_df,
    color_palette  = color_palette,
    legend_pos     = legend_pos,
    width          = width,
    height         = height
  )
}

# ---- 4. Density Diagnostic & Mixture Component Plot -------------------------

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

  x_lbl <- if (isTRUE(log_x)) "Time (log scale)" else "Time"
  y_lbl <- if (isTRUE(log_y)) sprintf("%s (log scale)", y_label) else y_label

  x_vals <- c(df$at, if (!is.null(observed_hist)) c(observed_hist$lower, observed_hist$upper))
  x_vals <- x_vals[is.finite(x_vals) & (!isTRUE(log_x) | x_vals > 0)]
  x_rng <- range(x_vals)
  if (!all(is.finite(x_rng)) || diff(x_rng) <= 0) x_rng <- c(if (log_x) 0.1 else 0, 1)
  x_sc <- if (isTRUE(log_x)) {
    jaspGraphsNg::vl_scale(type = "log", domain = as.numeric(x_rng))
  } else {
    jaspGraphsNg::vl_scale(domain = as.numeric(x_rng), zero = TRUE)
  }
  x_enc <- jaspGraphsNg::vl_q("at", title = x_lbl, scale = x_sc)

  if (isTRUE(log_y)) {
    y_sc <- jaspGraphsNg::vl_scale(type = "log")
  } else if (isTRUE(is_probability)) {
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0, 1), zero = TRUE)
  } else {
    yr <- .surv_plot_estimate_range(
      estimate = c(df$estimate, if (!is.null(observed_hist)) c(observed_hist$density, 0)),
      l_ci     = if (isTRUE(show_ci)) df$lCi else numeric(0),
      u_ci     = if (isTRUE(show_ci)) df$uCi else numeric(0),
      bounded  = FALSE
    )
    if (!all(is.finite(yr)) || diff(yr) <= 0) yr <- c(0, 1)
    y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(c(min(0, yr[1L]), yr[2L])), zero = TRUE)
  }
  y_enc <- jaspGraphsNg::vl_q("estimate", title = y_lbl, scale = y_sc)

  pal_sc <- jaspGraphsNg::jg_discrete_color_scale(ser_lvls, palette_name = color_palette)
  leg_obj <- .surv_make_legend(leg_title, legend_pos = legend_pos, show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("Series", title = leg_title, sort = as.list(ser_lvls), scale = pal_sc, legend = leg_obj)
  } else NULL

  layers <- list()

  # 1. Optional observed KM-weighted density histogram (`bin = list(binned = TRUE)`!)
  if (!is.null(observed_hist) && nrow(observed_hist) > 0L && !isTRUE(log_y)) {
    hb <- observed_hist
    if (isTRUE(log_x)) hb$lower <- pmax(hb$lower, x_rng[1L])
    hb <- hb[is.finite(hb$lower) & is.finite(hb$upper) & hb$upper > hb$lower & is.finite(hb$density), , drop = FALSE]
    if (nrow(hb) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hb) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.35, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("lower", title = x_lbl, scale = x_sc, bin = list(binned = TRUE)),
          x2 = jaspGraphsNg::vl_field("upper"),
          y  = jaspGraphsNg::vl_q("density", title = y_lbl, scale = y_sc)
        )
    }
  }

  # 2. Optional CI ribbon / bounds on main curve(s)
  if (isTRUE(show_ci)) {
    band <- df[df$is_main, , drop = FALSE]
    if (identical(ci_direction, "twoSided")) {
      rib <- band[is.finite(band$lCi) & is.finite(band$uCi), , drop = FALSE]
      rib <- rib[order(rib$Series, rib$at), , drop = FALSE]
      if (nrow(rib) > 0L) {
        l_r <- jaspGraphsNg::vl_chart(rib) |> jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE)
        if (multi) {
          l_r <- l_r |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lCi", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("uCi"), color = col_enc)
        } else {
          l_r <- l_r |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lCi", title = y_lbl, scale = y_sc), y2 = jaspGraphsNg::vl_field("uCi"))
        }
        layers[[length(layers) + 1L]] <- l_r
      }
    } else {
      bcol <- if (identical(ci_direction, "lower")) "lCi" else "uCi"
      bnd <- band[is.finite(band[[bcol]]), , drop = FALSE]
      bnd <- bnd[order(bnd$Series, bnd$at), , drop = FALSE]
      if (nrow(bnd) > 0L) {
        bnd$b_val <- bnd[[bcol]]
        l_b <- jaspGraphsNg::vl_chart(bnd) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE)
        if (multi) {
          l_b <- l_b |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc), color = col_enc)
        } else {
          l_b <- l_b |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc))
        }
        layers[[length(layers) + 1L]] <- l_b
      }
    }
  }

  # 3. Dashed component curves (when mixture has > 1 component)
  comp_df <- df[!df$is_main, , drop = FALSE]
  if (nrow(comp_df) > 0L) {
    comp_df <- comp_df[order(comp_df$Series, comp_df$at), , drop = FALSE]
    l_c <- jaspGraphsNg::vl_chart(comp_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.6, clip = TRUE)
    if (multi) {
      l_c <- l_c |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Series:N", title = leg_title),
          jaspGraphsNg::vl_tooltip("at:Q", format = ".3f", title = "Time"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_label)
        )
      )
    } else {
      l_c <- l_c |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
    layers[[length(layers) + 1L]] <- l_c
  }

  # 4. Solid main mixture / fitted curve(s)
  main_df <- df[df$is_main, , drop = FALSE]
  if (nrow(main_df) > 0L) {
    main_df <- main_df[order(main_df$Series, main_df$at), , drop = FALSE]
    l_m <- jaspGraphsNg::vl_chart(main_df) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE)
    if (multi) {
      l_m <- l_m |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Series:N", title = leg_title),
          jaspGraphsNg::vl_tooltip("at:Q", format = ".3f", title = "Time"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_label)
        )
      )
    } else {
      l_m <- l_m |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("at:Q", format = ".3f", title = "Time"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".4f", title = y_label)
        )
      )
    }
    layers[[length(layers) + 1L]] <- l_m
  }

  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (!is.null(title) && nzchar(title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(title))
  if (multi) {
    ch <- ch |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  ch
}

# ---- 5. Probability Paper Diagnostic Plot (Weibull / Exp / Lognormal / Loglogistic) ----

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

  # Determine series column (Distribution vs Level)
  all_dists <- unique(stats::na.omit(c(crv$Distribution, emp$Distribution, cens$Distribution)))
  all_lvls  <- unique(stats::na.omit(c(crv$Level, emp$Level, cens$Level)))
  has_dist  <- length(all_dists) > 1L
  has_lvl   <- length(all_lvls) > 1L
  make_ser <- function(d) {
    if (nrow(d) == 0L) return(character(0))
    if (has_dist && has_lvl) {
      ifelse(is.na(d$Level) | !nzchar(d$Level), as.character(d$Distribution),
             paste(as.character(d$Distribution), as.character(d$Level), sep = " | "))
    } else if (has_dist) {
      as.character(d$Distribution)
    } else if (has_lvl) {
      as.character(d$Level)
    } else {
      rep("Fitted", nrow(d))
    }
  }
  emp$Series  <- make_ser(emp)
  crv$Series  <- make_ser(crv)
  cens$Series <- make_ser(cens)
  ser_lvls <- unique(c(crv$Series, emp$Series, cens$Series))
  ser_lvls <- ser_lvls[!is.na(ser_lvls) & nzchar(ser_lvls)]
  if (length(ser_lvls) == 0L) ser_lvls <- "Fitted"
  multi <- length(ser_lvls) > 1L
  leg_title <- if (has_dist && has_lvl) "Series" else if (has_dist) "Distribution" else "Strata"

  # Transform failure probability onto paper Y coordinate
  y_fn <- canv[["transform"]]
  p_dom <- c(0.001, 0.999)
  y_dom <- range(y_fn(p_dom))
  p_ticks <- if (identical(canv[["name"]], "exponentialProbability")) {
    c(0.01, 0.30, 0.50, 0.70, 0.80, 0.90, 0.95, 0.99)
  } else {
    c(0.001, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 0.999)
  }
  yt_vals <- y_fn(p_ticks)
  yt_lbls <- paste0(formatC(100 * p_ticks, format = "fg", digits = 3), "%")

  x_lbl <- if (isTRUE(prob_data$adjusted)) {
    if (log_x) "Adjusted time (log scale)" else "Adjusted time"
  } else {
    canv[["xLabel"]]
  }
  y_lbl <- sprintf("Failure Probability (%s scale)", canv[["label"]])

  t_vals <- c(emp$time, crv$time, cens$time)
  t_vals <- t_vals[is.finite(t_vals) & t_vals > 0]
  if (length(t_vals) == 0L) return(NULL)
  t_rng <- range(t_vals)
  if (t_rng[1L] == t_rng[2L]) t_rng <- c(t_rng[1L] * 0.8, t_rng[2L] * 1.2)

  show_grid <- isTRUE(options[["probabilityPlotGrid"]])
  x_sc <- if (log_x) {
    jaspGraphsNg::vl_scale(type = "log", domain = as.numeric(t_rng))
  } else {
    jaspGraphsNg::vl_scale(domain = as.numeric(t_rng), zero = FALSE)
  }
  x_ax <- jaspGraphsNg::vl_axis(title = x_lbl, grid = show_grid)
  y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(y_dom), zero = FALSE)
  y_ax <- jaspGraphsNg::vl_axis(
    values    = as.list(yt_vals),
    labelExpr = .sap_vl_tick_label_expr(yt_vals, yt_lbls, tol = 1e-2),
    title     = y_lbl,
    grid      = show_grid
  )

  x_enc <- jaspGraphsNg::vl_q("time", title = x_lbl, scale = x_sc, axis = x_ax)
  y_enc <- jaspGraphsNg::vl_q("y_val", title = y_lbl, scale = y_sc, axis = y_ax)

  pal_sc <- jaspGraphsNg::jg_discrete_color_scale(ser_lvls, palette_name = options[["probabilityPlotColorPalette"]] %||% "colorblind")
  leg_obj <- .surv_make_legend(leg_title, legend_pos = options[["probabilityPlotLegend"]] %||% "right", show = multi)
  col_enc <- if (multi) {
    jaspGraphsNg::vl_n("Series", title = leg_title, sort = as.list(ser_lvls), scale = pal_sc, legend = leg_obj)
  } else NULL

  clamp_y <- function(p) {
    p <- pmin(pmax(as.numeric(p), p_dom[1L]), p_dom[2L])
    y_fn(p)
  }

  layers <- list()

  # 1. Fitted curve CI ribbon / one-sided bounds
  if (nrow(crv) > 0L && isTRUE(options[["probabilityPlotFittedCurve"]])) {
    crv$y_val <- clamp_y(crv$probability)
    crv$lo_val <- ifelse(is.finite(crv$lCi), clamp_y(crv$lCi), NA_real_)
    crv$hi_val <- ifelse(is.finite(crv$uCi), clamp_y(crv$uCi), NA_real_)
    ci_dir <- options[["confidenceIntervalBounds"]] %||% "twoSided"

    if (isTRUE(options[["probabilityPlotConfidenceIntervals"]])) {
      if (identical(ci_dir, "twoSided")) {
        rib <- crv[is.finite(crv$lo_val) & is.finite(crv$hi_val), , drop = FALSE]
        rib <- rib[order(rib$Series, rib$time), , drop = FALSE]
        if (nrow(rib) > 0L) {
          l_r <- jaspGraphsNg::vl_chart(rib) |> jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE)
          if (multi) {
            l_r <- l_r |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"), color = col_enc)
          } else {
            l_r <- l_r |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo_val", title = y_lbl, scale = y_sc, axis = y_ax), y2 = jaspGraphsNg::vl_field("hi_val"))
          }
          layers[[length(layers) + 1L]] <- l_r
        }
      } else {
        bcol <- if (identical(ci_dir, "lower")) "lo_val" else "hi_val"
        bnd <- crv[is.finite(crv[[bcol]]), , drop = FALSE]
        bnd <- bnd[order(bnd$Series, bnd$time), , drop = FALSE]
        if (nrow(bnd) > 0L) {
          bnd$b_val <- bnd[[bcol]]
          l_b <- jaspGraphsNg::vl_chart(bnd) |> jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE)
          if (multi) {
            l_b <- l_b |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc, axis = y_ax), color = col_enc)
          } else {
            l_b <- l_b |> jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("b_val", title = y_lbl, scale = y_sc, axis = y_ax))
          }
          layers[[length(layers) + 1L]] <- l_b
        }
      }
    }

    # 2. Fitted curve line
    crv <- crv[order(crv$Series, crv$time), , drop = FALSE]
    l_ln <- jaspGraphsNg::vl_chart(crv) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE)
    if (multi) {
      l_ln <- l_ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("Series:N", title = leg_title),
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
          jaspGraphsNg::vl_tooltip("probability:Q", format = ".4f", title = "Failure Probability")
        )
      )
    } else {
      l_ln <- l_ln |> jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
          jaspGraphsNg::vl_tooltip("probability:Q", format = ".4f", title = "Failure Probability")
        )
      )
    }
    layers[[length(layers) + 1L]] <- l_ln
  }

  # 3. Empirical failure points + optional coordinates
  if (nrow(emp) > 0L && isTRUE(options[["probabilityPlotEmpiricalPoints"]])) {
    emp$y_val <- clamp_y(emp$probability)
    emp <- emp[is.finite(emp$time) & emp$time > 0 & is.finite(emp$y_val), , drop = FALSE]
    if (nrow(emp) > 0L) {
      l_pt <- jaspGraphsNg::vl_chart(emp) |> jaspGraphsNg::vl_mark_circle(size = 48, opacity = 0.85, clip = TRUE)
      if (multi) {
        l_pt <- l_pt |> jaspGraphsNg::vl_encode(
          x = x_enc, y = y_enc, color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("Series:N", title = leg_title),
            jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
            jaspGraphsNg::vl_tooltip("probability:Q", format = ".4f", title = "Empirical Probability")
          )
        )
      } else {
        l_pt <- l_pt |> jaspGraphsNg::vl_encode(
          x = x_enc, y = y_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("time:Q", format = ".3f", title = "Time"),
            jaspGraphsNg::vl_tooltip("probability:Q", format = ".4f", title = "Empirical Probability")
          )
        )
      }
      layers[[length(layers) + 1L]] <- l_pt

      if (isTRUE(options[["probabilityPlotEmpiricalPointsCoordinates"]])) {
        l_tx <- jaspGraphsNg::vl_chart(emp) |> jaspGraphsNg::vl_mark_text(dy = -9, fontSize = 9, clip = TRUE)
        if (multi) {
          l_tx <- l_tx |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("label"), color = col_enc)
        } else {
          l_tx <- l_tx |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("label"))
        }
        layers[[length(layers) + 1L]] <- l_tx
      }
    }
  }

  # 4. Censoring event ticks along bottom of canvas
  if (nrow(cens) > 0L && isTRUE(options[["probabilityPlotCensoringEvents"]])) {
    cens$y_val <- rep(y_dom[1L], nrow(cens))
    l_ce <- jaspGraphsNg::vl_chart(cens) |>
      jaspGraphsNg::vl_mark_tick(thickness = 1.4, size = 8, orient = "vertical", opacity = 0.65, clip = TRUE)
    if (multi) {
      l_ce <- l_ce |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc)
    } else {
      l_ce <- l_ce |> jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    }
    layers[[length(layers) + 1L]] <- l_ce
  }

  if (length(layers) == 0L) return(NULL)
  ch <- do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  if (!is.null(title) && nzchar(title)) ch <- ch |> jaspGraphsNg::vl_properties(title = jaspNg::jasp_decode(title))
  if (multi) {
    ch <- ch |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  ch
}
