# Shared survival analysis helpers for `jaspSurvivalNg` (Part 1 & Part 2).
# Built on Phase 1 shared primitives in `jaspNg`, `jaspGraphsNg`, and `jaspStatsNg`:
# D11-safe alias maps, event recoding, censoring/Surv builders, CI helpers,
# and declarative `jaspNg::jasp_emit_output_column()` exports.

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Check whether numeric values are whole integers within machine tolerance.
.surv_is_whole_number <- function(x, tolerance = .Machine$double.eps^0.5) {
  is.finite(x) & (abs(x - round(x)) < tolerance)
}

#' Recode an event status column into logical `TRUE` (event) / `FALSE` (censored),
#' preserving `NA`s and supporting numeric-labeled factors (`allow_ordinal_labels = TRUE`).
.surv_recode_event_status <- function(raw, indicator = "", allow_ordinal_labels = TRUE) {
  n <- length(raw)
  if (n == 0L) return(logical(0))

  ind_raw <- jaspNg::jasp_unwrap_scalar(indicator)
  ind_chr <- if (is.null(ind_raw) || length(ind_raw) == 0L) "" else trimws(as.character(ind_raw[1L]))
  if (is.na(ind_chr)) ind_chr <- ""

  # Match QML DropDown `onCountChanged: currentIndex = 1` when indicator is omitted
  if (!nzchar(ind_chr)) {
    lvls <- jaspNg::jasp_factor_levels(raw, observed_only = TRUE)
    if (length(lvls) >= 2L) {
      ind_chr <- lvls[2L]
    } else if (length(lvls) == 1L) {
      ind_chr <- lvls[1L]
    }
  }

  raw_chr <- ifelse(is.na(raw), NA_character_, trimws(as.character(raw)))
  out <- rep(NA, n)
  non_na <- !is.na(raw_chr)
  if (!any(non_na)) return(as.logical(out))

  eq <- raw_chr[non_na] == ind_chr
  if (isTRUE(allow_ordinal_labels) && !all(eq)) {
    ind_num <- suppressWarnings(as.numeric(ind_chr))
    if (is.finite(ind_num)) {
      raw_num <- suppressWarnings(as.numeric(raw_chr[non_na]))
      num_eq <- is.finite(raw_num) & (abs(raw_num - ind_num) <= 1e-12)
      eq <- eq | num_eq
    }
  }
  out[non_na] <- eq
  as.logical(out)
}

#' Validate integer frequency weights (>= 1, finite, non-missing).
.surv_check_frequency_weights <- function(weights, label = "Weights") {
  if (anyNA(weights)) {
    jaspNg::jasp_validation_error(sprintf("The %s variable must not contain missing values.", tolower(label)))
  }
  if (any(!is.finite(weights))) {
    jaspNg::jasp_validation_error(sprintf("The %s variable must not contain infinite values.", tolower(label)))
  }
  if (!all(.surv_is_whole_number(weights))) {
    jaspNg::jasp_validation_error("The weights variable must be an integer.")
  }
  if (any(weights < 1)) {
    jaspNg::jasp_validation_error("The weights variable must be positive.")
  }
  as.integer(round(weights))
}

#' Build a D11-safe alias map (`orig -> safe`, `safe -> orig`, `safe -> display`)
#' so `survival` / `flexsurv` formulas never encounter long encoded tokens or backticks.
.surv_make_alias_map <- function(cols, data_or_view = NULL, prefix = "sv") {
  cols <- unique(as.character(cols))
  cols <- cols[!is.na(cols) & nzchar(cols)]
  am <- jaspNg::jasp_alias_map(cols, prefix = prefix)
  display_by_orig <- vapply(cols, function(col) {
    if (!is.null(data_or_view) && is.function(data_or_view$display_name)) {
      dn <- tryCatch(data_or_view$display_name(col), error = function(e) NULL)
      if (is.character(dn) && length(dn) == 1L && nzchar(dn)) return(dn)
    }
    jaspNg::jasp_decode(col)
  }, character(1L))
  names(display_by_orig) <- cols
  safe_to_display <- stats::setNames(unname(display_by_orig[am$cols]), unname(am$to_safe[am$cols]))
  list(
    cols            = am$cols,
    orig_to_safe    = am$to_safe,
    safe_to_orig    = am$to_orig,
    safe_to_display = safe_to_display,
    display_by_orig = display_by_orig
  )
}

.surv_as_alias_vec <- function(safe_to_display) {
  if (is.null(safe_to_display) || length(safe_to_display) == 0L) return(NULL)
  if (is.list(safe_to_display)) {
    v <- unlist(safe_to_display, use.names = TRUE)
    if (length(v) == 0L) return(NULL)
    return(stats::setNames(as.character(v), names(v)))
  }
  safe_to_display
}

#' Decode a single model term / coefficient / `cox.zph` label from safe aliases back
#' to clean display names via `jaspNg::jasp_decode_model_term()`, adding survival-specific
#' formatting for `(Intercept)`, `GLOBAL`, `coxph` frailty prefixes, `strata(...)` level
#' suffixes, and digit-starting factor levels on `svK` aliases.
.surv_decode_term_label <- function(raw_name, safe_to_display, interaction_sep = " \u273B ") {
  s <- as.character(raw_name)[1L]
  if (is.na(s) || !nzchar(s)) return("")
  if (identical(s, "(Intercept)")) return("Intercept")
  if (identical(s, "Global") || identical(s, "GLOBAL")) return("Global")

  s2d_vec <- .surv_as_alias_vec(safe_to_display)
  if (grepl("^(gamma|gauss|t):", s)) {
    rest <- sub("^(gamma|gauss|t):", "", s)
    pfx  <- sub(":.*$", ":", s)
    return(paste0("(frailty) ", pfx, .surv_replace_aliases_in_text(rest, s2d_vec)))
  }
  if (grepl("^frailty\\(", s)) {
    return(.surv_replace_aliases_in_text(s, s2d_vec))
  }

  aliases <- names(s2d_vec)
  if (length(aliases) > 0L) aliases <- aliases[order(nchar(aliases), decreasing = TRUE)]

  parts <- strsplit(s, ":", fixed = TRUE)[[1L]]
  decoded_parts <- vapply(parts, function(comp) {
    if (grepl("^strata\\(([^)]+)\\)(.+)$", comp)) {
      inner  <- sub("^strata\\(([^)]+)\\).*$", "\\1", comp)
      suffix <- sub("^strata\\([^)]+\\)", "", comp)
      inner_dec <- jaspNg::jasp_decode_model_term(inner, alias_map = s2d_vec)
      return(sprintf("strata(%s) (%s)", inner_dec, jaspNg::jasp_decode(suffix)))
    }
    dec <- jaspNg::jasp_decode_model_term(comp, alias_map = s2d_vec, sep = interaction_sep)
    if (identical(dec, comp) && length(aliases) > 0L) {
      # Fallback for numeric factor levels appended to digit-ending aliases (e.g. `sv32` -> `ecog.ps (2)`)
      for (al in aliases) {
        if (startsWith(comp, al) && nchar(comp) > nchar(al)) {
          return(sprintf("%s (%s)", s2d_vec[[al]], jaspNg::jasp_decode(substring(comp, nchar(al) + 1L))))
        }
      }
    }
    dec
  }, character(1L))

  paste(decoded_parts, collapse = interaction_sep)
}

#' Replace safe aliases occurring as whole identifiers in free text via `jaspNg::jasp_decode_model_term()`.
.surv_replace_aliases_in_text <- function(txt, safe_to_display) {
  out <- as.character(txt)[1L]
  if (is.na(out) || !nzchar(out)) return("")
  jaspNg::jasp_decode_model_term(out, alias_map = .surv_as_alias_vec(safe_to_display))
}

#' Decode `survival::survfit` strata labels like `"sv1=Maintained, sv2=High"` -> `"x=Maintained, grp=High"`.
.surv_decode_strata_label <- function(raw_stratum, safe_to_display) {
  out <- as.character(raw_stratum)
  if (length(out) == 0L) return(character(0))
  res <- jaspNg::jasp_decode_model_term(out, alias_map = .surv_as_alias_vec(safe_to_display))
  ifelse(is.na(res), "", res)
}

#' Build a `Surv(...)` response expression string on safe alias column names.
#' Uses unqualified `Surv(...)` paired with `.surv_as_formula()` so `survival::coxph`
#' and `survival::survfit` recognize all survival specials without attaching `survival`.
#' Reusable across Part 1 (right, counting) and Part 2 (right, left, counting, interval).
.surv_build_surv_expr <- function(censoring_type,
                                  time_col = NULL,
                                  start_col = NULL,
                                  end_col = NULL,
                                  event_col = NULL) {
  switch(
    censoring_type,
    "counting" = sprintf("Surv(time = %s, time2 = %s, event = %s, type = 'counting')",
                         start_col, end_col, event_col),
    "interval" = sprintf("Surv(time = %s, time2 = %s, type = 'interval2')",
                         start_col, end_col),
    "left"     = sprintf("Surv(time = %s, event = %s, type = 'left')",
                         time_col, event_col),
    sprintf("Surv(time = %s, event = %s, type = 'right')",
            time_col, event_col)
  )
}

#' Build a formula whose environment is `asNamespace("survival")` so `Surv()`,
#' `strata()`, `frailty()`, `cluster()`, and `offset()` resolve cleanly without `library(survival)`.
.surv_as_formula <- function(formula_str) {
  stats::as.formula(formula_str, env = asNamespace("survival"))
}

#' Build a `survival::Surv` object directly from a prepared safe data.frame.
.surv_build_surv_object <- function(df_safe, censoring_type,
                                    time_col = NULL,
                                    start_col = NULL,
                                    end_col = NULL,
                                    event_col = NULL) {
  switch(
    censoring_type,
    "counting" = survival::Surv(
      time  = df_safe[[start_col]],
      time2 = df_safe[[end_col]],
      event = df_safe[[event_col]],
      type  = "counting"
    ),
    "interval" = survival::Surv(
      time  = df_safe[[start_col]],
      time2 = df_safe[[end_col]],
      type  = "interval2"
    ),
    "left"     = survival::Surv(
      time  = df_safe[[time_col]],
      event = df_safe[[event_col]],
      type  = "left"
    ),
    survival::Surv(
      time  = df_safe[[time_col]],
      event = df_safe[[event_col]],
      type  = "right"
    )
  )
}

#' Combine one or more subgroup factor columns preserving exact `jasp_factor_levels()` order.
.surv_subgroup_factor <- function(df, subgroup_cols) {
  subgroup_cols <- as.character(subgroup_cols)
  subgroup_cols <- subgroup_cols[nzchar(subgroup_cols)]
  if (length(subgroup_cols) == 0L) {
    return(factor(rep("Full dataset", nrow(df)), levels = "Full dataset"))
  }
  if (length(subgroup_cols) == 1L) {
    return(jaspNg::jasp_to_factor(df[[subgroup_cols[1L]]]))
  }
  # Preserve exact factor level order in each variable (never alphabetical sort)
  facs <- lapply(subgroup_cols, function(col) jaspNg::jasp_to_factor(df[[col]]))
  codes <- lapply(facs, as.integer)
  key <- interaction(codes, drop = TRUE, lex.order = TRUE)
  # Order combined levels by first occurrence in level-order tuple
  lvls <- levels(key)
  labels <- vapply(lvls, function(lv) {
    idx <- match(lv, as.character(key))
    paste(vapply(facs, function(f) as.character(f[idx]), character(1L)), collapse = " / ")
  }, character(1L))
  factor(key, levels = lvls, labels = make.unique(labels))
}

#' Compute Censoring Summary rows (supports right, left, counting, interval,
#' optional case weights, and optional subgroup breakdown for Part 2).
.surv_censoring_summary <- function(df, censoring_type = "right",
                                    event_col = NULL,
                                    start_col = NULL,
                                    end_col = NULL,
                                    weights = NULL,
                                    subgroup_factor = NULL) {
  one_slice <- function(sub_df, sub_w) {
    w <- if (is.null(sub_w)) rep(1, nrow(sub_df)) else as.numeric(sub_w)
    if (censoring_type %in% c("right", "left", "counting")) {
      ev <- as.logical(sub_df[[event_col]])
      data.frame(
        type  = c("Events", "Censored"),
        count = as.integer(round(c(sum(w[ev]), sum(w[!ev])))),
        stringsAsFactors = FALSE
      )
    } else {
      t1 <- sub_df[[start_col]]
      t2 <- sub_df[[end_col]]
      left_na  <- is.na(t1)
      right_na <- is.na(t2)
      ev       <- !left_na & !right_na & (t1 == t2)
      interv   <- !left_na & !right_na & (t1 != t2)
      data.frame(
        type  = c("Events", "Left censored", "Right censored", "Interval censored"),
        count = as.integer(round(c(sum(w[ev]), sum(w[left_na]), sum(w[right_na]), sum(w[interv])))),
        stringsAsFactors = FALSE
      )
    }
  }

  if (is.null(subgroup_factor)) {
    return(one_slice(df, weights))
  }

  lvls <- levels(subgroup_factor)
  pieces <- lapply(lvls, function(lv) {
    idx <- which(as.character(subgroup_factor) == lv)
    out <- one_slice(df[idx, , drop = FALSE], if (is.null(weights)) NULL else weights[idx])
    out$subgroup <- lv
    out$.ord <- seq_len(nrow(out))
    out
  })
  res <- do.call(rbind, pieces)
  res <- res[order(res$.ord), c("type", "subgroup", "count"), drop = FALSE]
  res$type[duplicated(res$type)] <- NA_character_
  rownames(res) <- NULL
  res
}

#' Row-wise numerically stable log-sum-exp (delegates 1D / 1-row inputs to
#' `jaspStatsNg::js_log_sum_exp()`; preserves fast vectorized row-wise matrix path
#' for EM / Dunn-Smyth hot loops).
.surv_log_sum_exp <- function(x) {
  if (!is.matrix(x)) return(jaspStatsNg::js_log_sum_exp(x))
  if (nrow(x) == 1L) return(jaspStatsNg::js_log_sum_exp(x[1L, ]))
  maximum <- Reduce(pmax, lapply(seq_len(ncol(x)), function(k) x[, k]))
  out <- maximum + log(rowSums(exp(x - maximum)))
  out[!is.finite(maximum)] <- maximum[!is.finite(maximum)]
  out
}

#' Plotting positions shared by Recurrent Events (uncensored `1:n`) and Part 2
#' probability paper (fractional Johnson / KM adjusted ranks). Delegates standard
#' `1:n` non-exact methods to `jaspStatsNg::js_plotting_positions()` while retaining
#' exact Beta `"median"` and fractional censored rank support.
.surv_plotting_positions <- function(rank, n, method = "median") {
  if (identical(method, "median")) {
    return(stats::qbeta(0.5, rank, n - rank + 1))
  }
  if (length(rank) == n && isTRUE(all.equal(as.numeric(rank), as.numeric(seq_len(n))))) {
    js_m <- if (identical(method, "mean")) "weibull" else method
    if (js_m %in% c("benard", "hazen", "weibull", "blom")) {
      return(jaspStatsNg::js_plotting_positions(n, method = js_m))
    }
  }
  switch(
    method,
    "benard" = (rank - 0.3) / (n + 0.4),
    "hazen"  = (rank - 0.5) / n,
    "mean"   = rank / (n + 1),
    "blom"   = (rank - 0.375) / (n + 0.25),
    stats::qbeta(0.5, rank, n - rank + 1)
  )
}

#' Confidence/envelope bound probabilities for two-sided or one-sided intervals.
.surv_bound_probabilities <- function(level, direction = "twoSided") {
  if (identical(direction, "twoSided")) {
    return(c(lower = (1 - level) / 2, upper = (1 + level) / 2))
  }
  if (identical(direction, "lower")) {
    return(c(lower = 1 - level))
  }
  c(upper = level)
}

#' Formatted overtitle for confidence intervals / one-sided bounds.
.surv_bound_title <- function(level, direction = "twoSided") {
  pct <- round(100 * level, 6)
  pct_str <- format(pct, trim = TRUE, drop0trailing = TRUE)
  switch(
    direction,
    "twoSided" = sprintf("%s%% CI", pct_str),
    "lower"    = sprintf("%s%% Lower Bound", pct_str),
    "upper"    = sprintf("%s%% Upper Bound", pct_str),
    sprintf("%s%% CI", pct_str)
  )
}

#' Build `jasp_col` column definitions for lower/upper CI bounds.
.surv_bound_cols <- function(level, direction = "twoSided",
                             lower_key = "lower", upper_key = "upper",
                             overtitle = NULL) {
  if (is.null(overtitle)) overtitle <- .surv_bound_title(level, direction)
  cols <- list()
  if (!identical(direction, "upper")) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(lower_key, "Lower", "number", overtitle = overtitle)
  }
  if (!identical(direction, "lower")) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(upper_key, "Upper", "number", overtitle = overtitle)
  }
  cols
}

#' Format a numeric constant for fitted model equations (exact Classic `.sapEquationNumber`).
.surv_equation_number <- function(value, decimals = 3L) {
  decimals <- as.integer(decimals)
  if (is.finite(value) && value != 0 && round(value, decimals) == 0) {
    return(formatC(value, format = "e", digits = max(1L, decimals)))
  }
  formatC(value, format = "f", digits = decimals)
}

#' Parse a comma/semicolon/whitespace-separated string of positive numbers.
.surv_parse_positive_numbers <- function(text, message, empty = numeric(0)) {
  txt <- if (is.null(text) || length(text) == 0L) "" else as.character(text[1L])
  if (is.na(txt) || !nzchar(trimws(txt))) return(empty)
  tokens <- strsplit(trimws(txt), "[,;[:space:]]+")[[1L]]
  tokens <- tokens[nzchar(tokens)]
  numbers <- suppressWarnings(as.numeric(tokens))
  if (length(numbers) == 0L || any(!is.finite(numbers) | numbers <= 0)) {
    jaspNg::jasp_validation_error(message)
  }
  numbers
}

#' Compute tight enclosing 1-2-5 log-scale `(domain, ticks)` so Vega-Lite neither
#' over-extends to the next power of 10 nor leaves data outside range-frame spines.
.surv_nice_log_domain_and_ticks <- function(lo, hi) {
  lo <- as.numeric(lo)[1L]
  hi <- as.numeric(hi)[1L]
  if (!is.finite(lo) || lo <= 0) lo <- 0.1
  if (!is.finite(hi) || hi <= 0) hi <- max(lo * 10, 1)
  if (hi <= lo) {
    lo <- lo * 0.5
    hi <- hi * 2.0
  }

  exp_lo <- as.integer(floor(log10(lo))) - 1L
  exp_hi <- as.integer(ceiling(log10(hi))) + 1L
  exps <- seq.int(exp_lo, exp_hi)

  cands_125 <- sort(unique(as.numeric(outer(c(1, 2, 5), 10^exps))))
  cands_125 <- cands_125[is.finite(cands_125) & cands_125 > 0]

  below <- cands_125[cands_125 <= lo * (1 + 1e-9)]
  above <- cands_125[cands_125 >= hi * (1 - 1e-9)]
  dom_lo <- if (length(below) > 0L) below[length(below)] else cands_125[1L]
  dom_hi <- if (length(above) > 0L) above[1L] else cands_125[length(cands_125)]

  ticks <- cands_125[cands_125 >= dom_lo * (1 - 1e-9) & cands_125 <= dom_hi * (1 + 1e-9)]
  if (length(ticks) < 4L) {
    cands_fine <- sort(unique(as.numeric(outer(c(1, 1.5, 2, 3, 5, 7), 10^exps))))
    cands_fine <- cands_fine[is.finite(cands_fine) & cands_fine >= dom_lo * (1 - 1e-9) & cands_fine <= dom_hi * (1 + 1e-9)]
    ticks <- sort(unique(c(dom_lo, dom_hi, cands_fine)))
  } else if (length(ticks) > 9L) {
    p10 <- 10^exps
    p10 <- p10[p10 >= dom_lo * (1 - 1e-9) & p10 <= dom_hi * (1 + 1e-9)]
    interior <- p10[(log10(p10) - log10(dom_lo) > 0.16) & (log10(dom_hi) - log10(p10) > 0.16)]
    ticks <- sort(unique(c(dom_lo, interior, dom_hi)))
  }
  list(domain = as.numeric(c(dom_lo, dom_hi)), ticks = as.numeric(ticks))
}

#' Attach explicit axis tick `values` across every layer of a Vega-Lite v6 chart
#' so JASP's range-frame axis spines always span the full data domain cleanly.
.surv_apply_axis_ticks <- function(chart, x_values = NULL, y_values = NULL) {
  if (is.null(chart)) return(chart)
  patch_enc <- function(enc) {
    if (is.null(enc) || !is.list(enc)) return(enc)
    if (!is.null(x_values) && length(x_values) > 0L && !is.null(enc$x) && is.list(enc$x)) {
      if (is.null(enc$x$axis) || !is.list(enc$x$axis)) enc$x$axis <- list()
      enc$x$axis$values <- I(as.numeric(x_values))
    }
    if (!is.null(y_values) && length(y_values) > 0L && !is.null(enc$y) && is.list(enc$y)) {
      if (is.null(enc$y$axis) || !is.list(enc$y$axis)) enc$y$axis <- list()
      enc$y$axis$values <- I(as.numeric(y_values))
    }
    enc
  }
  if (!is.null(chart$layer) && is.list(chart$layer)) {
    for (k in seq_along(chart$layer)) {
      if (!is.null(chart$layer[[k]]$encoding)) {
        chart$layer[[k]]$encoding <- patch_enc(chart$layer[[k]]$encoding)
      }
    }
  } else if (!is.null(chart$encoding)) {
    chart$encoding <- patch_enc(chart$encoding)
  }
  chart
}

#' Trim extreme asymptotic CI explosions while keeping all estimates and
#' well-behaved CI ribbons unclipped.
.surv_plot_estimate_range <- function(estimate, l_ci = numeric(0), u_ci = numeric(0),
                                      bounded = FALSE, trim_lower = FALSE,
                                      at = NULL, group = NULL, max_pad_factor = 3.0) {
  est_fin <- estimate[is.finite(estimate)]
  lo_fin <- l_ci[is.finite(l_ci)]
  hi_fin <- u_ci[is.finite(u_ci)]
  all_vals <- c(est_fin, lo_fin, hi_fin)
  if (length(all_vals) == 0L) return(c(0, 1))
  full <- range(all_vals)

  if (isTRUE(bounded) || (length(lo_fin) == 0L && length(hi_fin) == 0L)) return(full)

  nodes <- NULL
  if (!is.null(at) && length(at) > 0L && (length(l_ci) == length(at) || length(u_ci) == length(at))) {
    grp <- if (is.null(group)) rep(1L, length(at)) else group
    nodes <- numeric(length(at))
    has_lo <- if (length(l_ci) == length(at)) is.finite(l_ci) else rep(FALSE, length(at))
    has_hi <- if (length(u_ci) == length(at)) is.finite(u_ci) else rep(FALSE, length(at))
    idx_fin <- which(is.finite(at) & (has_lo | has_hi))
    for (idx in split(idx_fin, factor(grp[idx_fin], exclude = NULL))) {
      idx <- idx[order(at[idx])]
      gaps <- diff(at[idx])
      if (length(gaps) == 0L || sum(gaps) == 0) {
        nodes[idx] <- 1 / length(idx)
      } else {
        nodes[idx] <- (c(0, gaps) + c(gaps, 0)) / (2 * sum(gaps))
      }
    }
  }

  w_quantile <- function(vals, w, p) {
    if (length(vals) == 0L) return(NA_real_)
    if (!is.null(w) && length(w) == length(vals)) {
      keep <- is.finite(vals) & w > 0
      v <- vals[keep]; ww <- w[keep]
    } else {
      keep <- is.finite(vals)
      v <- vals[keep]; ww <- rep(1, length(v))
    }
    if (length(v) == 0L) return(NA_real_)
    ord <- order(v)
    cw <- cumsum(ww[ord]) / sum(ww)
    hit <- which(cw >= p)
    v[ord[if (length(hit) > 0L) hit[1L] else length(ord)]]
  }

  q_lo <- if (length(lo_fin) > 0L) w_quantile(l_ci, nodes, if (isTRUE(trim_lower)) 0.025 else 0) else full[1L]
  q_hi <- if (length(hi_fin) > 0L) w_quantile(u_ci, nodes, if (isTRUE(trim_lower)) 0.975 else 0.95) else full[2L]
  if (!is.finite(q_lo)) q_lo <- full[1L]
  if (!is.finite(q_hi)) q_hi <- full[2L]

  if (length(est_fin) > 0L) {
    line_rng <- range(est_fin)
    line_span <- diff(line_rng)
    if (line_span == 0) line_span <- max(abs(line_rng), 1)
    pad <- max_pad_factor * line_span
    lim_lo <- if (isTRUE(trim_lower)) min(line_rng[1L], max(full[1L], min(q_lo, line_rng[1L] - pad))) else min(line_rng[1L], full[1L])
    lim_hi <- max(line_rng[2L], min(full[2L], max(q_hi, line_rng[2L] + pad)))
    return(c(lim_lo, lim_hi))
  }
  range(c(q_lo, q_hi))
}

#' Emit per-observation exported columns via `jaspNg::jasp_emit_output_column()`
#' with non-finite sanitization and optional export-warning message table.
#'
#' Each element of `records` is `list(key = ..., name = ..., values = ..., type = "scale"|"nominal", row_ids = ..., description = ...)`.
.surv_emit_output_columns <- function(report, target_data, records,
                                      messages = character(0),
                                      messages_table_id = "export_messages") {
  out_msgs <- as.character(messages)
  for (rec in records) {
    vals <- rec$values
    col_type <- rec$type %||% "scale"
    if (identical(col_type, "scale")) {
      vals <- as.numeric(vals)
      non_fin <- !is.na(vals) & !is.finite(vals)
      if (any(non_fin)) {
        out_msgs <- c(out_msgs, sprintf("%s: non-finite values were exported as missing.", rec$name))
        vals[non_fin] <- NA_real_
      }
    }
    jaspNg::jasp_emit_output_column(
      report      = report,
      target      = target_data,
      key         = jaspNg::jasp_slug_id(rec$key),
      name        = as.character(rec$name)[1L],
      values      = vals,
      row_ids     = rec$row_ids,
      column_type = col_type,
      description = rec$description %||% rec$name
    )
  }

  out_msgs <- unique(out_msgs[nzchar(out_msgs)])
  if (length(out_msgs) > 0L) {
    report$table(
      id      = messages_table_id,
      title   = "Export",
      columns = list(jaspNg::jasp_col("message", "Message", "string")),
      rows    = lapply(out_msgs, function(m) list(message = m))
    )
  }
  invisible(TRUE)
}

#' Normalize a QML `plotLegend` position (`bottom`/`right`/`left`/`top`/`none`).
.surv_normalize_legend_pos <- function(pos, default = "right") {
  p <- tolower(trimws(as.character(pos %||% default)[1L]))
  if (p %in% c("bottom", "right", "left", "top", "none")) p else default
}

#' Build consistent `jaspGraphsNg::vl_legend(...)` or `NULL` (when hidden).
.surv_make_legend <- function(title, legend_pos = "right", show = TRUE) {
  pos <- .surv_normalize_legend_pos(legend_pos)
  if (!isTRUE(show) || identical(pos, "none")) return(NULL)
  jaspGraphsNg::vl_legend(title = jaspNg::jasp_decode(title), orient = pos)
}
