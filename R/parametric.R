# `ParametricSurvivalAnalysis` & `ParametricMixtureSurvivalAnalysis`
# Shared NEO R NG report builder & exported `jasp_analysis(..., input_mode = "multi")`
# entry points supporting single-dataset and secondary `predictionData` invocations,
# granular CAS step caching, D11-safe alias decoding, theme-free Vega-Lite v6 plots,
# and declarative `report$output_column()` exports.

# ---- Table Column & Row Helpers ---------------------------------------------

.sap_emit_section <- function(parent, id, title, builder_fn) {
  sub <- jaspNg::jasp_report(output_dir = parent$.default_output_dir)
  builder_fn(sub)
  nodes <- sub$to_document()$nodes
  if (length(nodes) > 0L) {
    parent$section(id = id, title = title, children = nodes)
  }
  invisible(NULL)
}

.sap_model_cols_spec <- function(options, output, include_model = TRUE) {
  always <- isTRUE(options[["outputFormattingAlwaysDisplayModelInformation"]])
  grouped <- output %in% c("modelSummary", "coefficients")
  show_sg <- .sap_has_subgroups(options) && (
    (grouped && !.sap_multiple_families(options) && !.sap_multiple_components(options) && !.sap_multiple_models(options)) ||
      (identical(output, "coefficientsCovarianceMatrix") && always)
  )
  show_dist <- always ||
    (identical(output, "modelSummary") && .sap_multiple_families(options)) ||
    (identical(output, "coefficients") && identical(.sap_family_selection(options), "all"))
  show_comp <- identical(options[["analysisType"]], "mixture") &&
    (always || (grouped && .sap_multiple_components(options)))
  show_mod <- isTRUE(include_model) && (
    always ||
      (identical(output, "modelSummary") && .sap_multiple_models(options)) ||
      (identical(output, "coefficients") && .sap_multiple_models(options) && identical(options[["interpretModel"]], "all"))
  )

  cols <- list()
  if (show_sg)   cols[[length(cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  if (show_dist) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("distribution", "Distribution", "string")
  if (show_comp) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("components", "Components", "int")
  if (show_mod)  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("model", "Model", "string")
  cols
}

.sap_row_model_info <- function(fit) {
  data.frame(
    subgroup     = as.character(attr(fit, "subgroup") %||% "Full dataset"),
    model        = as.character(attr(fit, "modelTitle") %||% "Model 1"),
    distribution = as.character(attr(fit, "distribution") %||% ""),
    components   = as.integer(attr(fit, "components") %||% 1L),
    stringsAsFactors = FALSE
  )
}

.sap_add_row_model_info <- function(df, fit) {
  info <- .sap_row_model_info(fit)
  for (col in c("subgroup", "distribution", "components", "model")) {
    df[[col]] <- if (identical(col, "components")) NA_integer_ else NA_character_
    if (nrow(df) > 0L) df[[col]][1L] <- info[[col]][1L]
  }
  df
}

.sap_collect_fit_errors <- function(fits, options) {
  errs <- character(0)
  for (m in fits) {
    if (.sap_is_try_error(m)) {
      if (identical(options[["analysisType"]], "mixture")) {
        errs <- c(errs, sprintf("%s failed with the following message: %s",
                                .sapm_cell_label(m, options), .sap_error_message(m)))
      } else {
        sg_s <- if (.sap_has_subgroups(options)) paste0(" (", attr(m, "subgroupLabel"), ")") else ""
        errs <- c(errs, sprintf("%s model %s%s failed with the following message: %s",
                                attr(m, "distribution"), attr(m, "modelTitle"), sg_s, .sap_error_message(m)))
      }
    }
  }
  unique(errs)
}

.sap_selection_footnote <- function(data, options) {
  if (is.null(data) || nrow(data) == 0L) return(character(0))
  mc <- .sap_multiple_components(options) && (.sap_component_selection(options) %in% c("bestAic", "bestBic"))
  mf <- .sap_family_selection(options) %in% c("bestAic", "bestBic")
  if (mc && !.sap_best_model_selection(options) &&
      (isTRUE(options[["outputFormattingCompareModelsAcrossComponents"]]) || !.sap_multiple_models(options))) {
    if (mf && (isTRUE(options[["outputFormattingCompareModelsAcrossDistributions"]]) || !.sap_multiple_models(options))) {
      sel_d <- data[["distribution"]][which.min(data[[.sap_selection_criterion(.sap_family_selection(options))]])]
      dd <- data[data[["distribution"]] %in% sel_d, , drop = FALSE]
      sel_k <- which.min(dd[[.sap_selection_criterion(.sap_component_selection(options))]])
      if (length(sel_k) > 0L) {
        return(sprintf("All following output is based on the best fitting %s distribution with %s.",
                       dd[["distribution"]][sel_k], .sap_components_label(dd[["components"]][sel_k])))
      }
    } else if (!.sap_multiple_families(options)) {
      sel_k <- which.min(data[[.sap_selection_criterion(.sap_component_selection(options))]])
      if (length(sel_k) > 0L) {
        return(sprintf("All following output is based on the best fitting number of components (%s).",
                       .sap_components_label(data[["components"]][sel_k])))
      }
    } else {
      return("All following output is based on the best fitting number of components within each distribution.")
    }
  } else if (mf && !.sap_best_model_selection(options) &&
             (isTRUE(options[["outputFormattingCompareModelsAcrossDistributions"]]) || !.sap_multiple_models(options))) {
    sel <- which.min(data[[.sap_selection_criterion(.sap_family_selection(options))]])
    if (length(sel) > 0L) {
      return(sprintf("All following output is based on the best fitting %s distribution.", data[["distribution"]][sel]))
    }
  }
  character(0)
}

.sap_selected_model_message <- function(fits, options) {
  if (length(fits) == 0L) return(character(0))
  mm <- .sap_multiple_models(options)
  mf <- .sap_multiple_families(options)
  mc <- .sap_multiple_components(options) && (.sap_component_selection(options) %in% c("bestAic", "bestBic"))
  sel_d <- mf && (.sap_family_selection(options) %in% c("bestAic", "bestBic"))
  sel_m <- mm && !identical(options[["interpretModel"]], "all")

  dist_nm <- attr(fits[[1L]], "distribution")
  mod_nm  <- attr(fits[[1L]], "modelTitle")
  comp_nm <- .sap_components_label(attr(fits[[1L]], "components"))

  if (mc) {
    if (sel_d) {
      return(sprintf("Results are based on %s with %s distribution and %s.", mod_nm, dist_nm, comp_nm))
    }
    return(sprintf("Results are based on %s (%s).", comp_nm, dist_nm))
  }
  if (!mm) {
    if (sel_d) return(sprintf("Results are based on %s distribution which was the best fitting distribution.", dist_nm))
    return(character(0))
  }
  if (sel_m && sel_d) {
    return(sprintf("Results are based on %s with %s distribution.", mod_nm, dist_nm))
  }
  if (sel_m) {
    return(sprintf("Results are based on %s.", mod_nm))
  }
  if (sel_d) {
    return(sprintf("Results are based on %s distribution which was the best fitting distribution.", dist_nm))
  }
  character(0)
}

.sap_emit_section_tables <- function(report, groups, id_base, title, build_fn) {
  if (length(groups) == 0L) return(invisible(NULL))
  if (length(groups) == 1L) {
    spec <- build_fn(groups[[1L]])
    if (is.null(spec)) return(invisible(NULL))
    if (!is.null(spec$callout)) {
      report$callout(id = jaspNg::jasp_slug_id(id_base), title = title, content = spec$callout, level = "warning")
      return(invisible(NULL))
    }
    report$table(
      id        = jaspNg::jasp_slug_id(id_base),
      title     = title,
      columns   = spec$columns,
      rows      = spec$rows,
      footnotes = spec$footnotes %||% list()
    )
    return(invisible(NULL))
  }
  .sap_emit_section(report, jaspNg::jasp_slug_id(paste0(id_base, "_section")), title, function(sec) {
    for (i in seq_along(groups)) {
      spec <- build_fn(groups[[i]])
      if (is.null(spec)) next
      lbl <- attr(groups[[i]], "label", exact = TRUE)
      sub_ttl <- if (!is.null(lbl) && nzchar(lbl)) lbl else sprintf("%s (%d)", title, i)
      sub_id <- jaspNg::jasp_slug_id(paste0(id_base, "_", i))
      if (!is.null(spec$callout)) {
        sec$callout(id = sub_id, title = sub_ttl, content = spec$callout, level = "warning")
      } else {
        sec$table(
          id        = sub_id,
          title     = sub_ttl,
          columns   = spec$columns,
          rows      = spec$rows,
          footnotes = spec$footnotes %||% list()
        )
      }
    }
  })
  invisible(NULL)
}

# ---- Core Statistical Tables Builders ---------------------------------------

.sap_build_summary_table <- function(fits, options) {
  compare <- length(fits) > 1L && length(unique(lapply(fits, attr, which = "subgroup"))) == 1L
  cols <- c(
    .sap_model_cols_spec(options, "modelSummary"),
    list(
      jaspNg::jasp_col("logLik", "Log Lik.", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("aic", "AIC", "number"),
      jaspNg::jasp_col("bic", "BIC", "number")
    )
  )
  if (isTRUE(options[["modelSummaryAicWeights"]]) && compare) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("aicWeight", "AIC Weight", "number")
  }
  if (isTRUE(options[["modelSummaryBicWeights"]]) && compare) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("bicWeight", "BIC Weight", "number")
  }
  if (isTRUE(options[["modelSummaryRankModels"]]) && compare) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("rank", "Rank", "int")
  }

  data <- .sap_safe_rbind(lapply(fits, function(m) {
    if (.sap_is_try_error(m)) return(.sap_row_model_info(m))
    ll <- stats::logLik(m)
    cbind(
      .sap_row_model_info(m),
      data.frame(
        logLik = as.numeric(ll),
        df     = as.integer(attr(ll, "df")),
        aic    = as.numeric(stats::AIC(m)),
        bic    = as.numeric(stats::BIC(m)),
        stringsAsFactors = FALSE
      )
    )
  }))

  if (!is.null(data) && nrow(data) > 0L) {
    if (isTRUE(options[["modelSummaryAicWeights"]]) && compare && ("aic" %in% names(data))) {
      data$aicWeight <- jaspStatsNg::js_ic_weights(data[["aic"]])
    }
    if (isTRUE(options[["modelSummaryBicWeights"]]) && compare && ("bic" %in% names(data))) {
      data$bicWeight <- jaspStatsNg::js_ic_weights(data[["bic"]])
    }
    rank_by <- options[["modelSummaryRankModelsBy"]]
    if (isTRUE(options[["modelSummaryRankModels"]]) && compare && (rank_by %in% names(data))) {
      data <- data[order(data[[rank_by]], decreasing = identical(rank_by, "logLik"), na.last = TRUE), , drop = FALSE]
      data$rank <- seq_len(nrow(data))
      data$rank[is.na(data[[rank_by]])] <- NA_integer_
    }
  }

  notes <- c(.sap_selection_footnote(data, options), .sap_eyring_omission_note(options))
  if (length(fits) > 1L && !compare) {
    notes <- c(notes, "Models cannot be compared because they are fitted to different datasets.")
  }
  errs <- .sap_collect_fit_errors(fits, options)
  if (length(errs) > 0L) notes <- c(notes, paste0("Error: ", errs))
  mix_m <- .sapm_summary_messages(fits, options)
  notes <- c(notes, mix_m$notes, if (length(mix_m$warnings) > 0L) paste0("Warning: ", mix_m$warnings))
  if (length(fits) > 0L) {
    ds0 <- attr(fits[[1L]], "dataset", exact = TRUE)
    n_miss <- as.integer(attr(ds0, "missingObservations", exact = TRUE) %||% 0L)
    if (n_miss > 0L) notes <- c(notes, sprintf("%d observations omitted due to missing values.", n_miss))
  }

  col_keys <- vapply(cols, `[[`, character(1L), "key")
  rows <- if (!is.null(data) && nrow(data) > 0L) {
    for (ck in setdiff(col_keys, names(data))) data[[ck]] <- NA
    data[, col_keys, drop = FALSE]
  } else list()

  list(columns = cols, rows = rows, footnotes = as.list(unique(notes[nzchar(notes)])))
}

.sap_build_sequential_table <- function(fits, options) {
  if (length(fits) < 2L) return(NULL)
  cols <- c(
    .sap_model_cols_spec(options, "coefficients", include_model = FALSE),
    list(
      jaspNg::jasp_col("model0", "H\u2080", "string"),
      jaspNg::jasp_col("model1", "H\u2081", "string"),
      jaspNg::jasp_col("chi2", "\u03C7\u00B2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
  )
  rows_df <- list()
  any_non_nested <- FALSE
  for (i in seq_len(length(fits) - 1L)) {
    f0 <- fits[[i]]
    f1 <- fits[[i + 1L]]
    if (!identical(attr(f0, "family"), attr(f1, "family")) ||
        !identical(attr(f0, "components"), attr(f1, "components"))) {
      next
    }
    if (.sap_is_try_error(f0) || .sap_is_try_error(f1)) {
      rows_df[[length(rows_df) + 1L]] <- data.frame(
        subgroup = attr(f0, "subgroup"), distribution = attr(f0, "distribution"),
        components = attr(f0, "components"), model0 = attr(f0, "modelTitle"),
        model1 = attr(f1, "modelTitle"), chi2 = NA_real_, df = NA_integer_, pValue = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }
    df_diff <- as.integer(f1$npars - f0$npars)
    nested <- .sap_models_nested(f0, f1)
    if (!nested) any_non_nested <- TRUE
    if (.sap_constraint_active(f0) || .sap_constraint_active(f1) || !nested) {
      chi2 <- pval <- NA_real_
    } else {
      chi2 <- max(0, 2 * (f1$loglik - f0$loglik))
      pval <- stats::pchisq(chi2, df = df_diff, lower.tail = FALSE)
    }
    rows_df[[length(rows_df) + 1L]] <- data.frame(
      subgroup = attr(f0, "subgroup"), distribution = attr(f0, "distribution"),
      components = attr(f0, "components"), model0 = attr(f0, "modelTitle"),
      model1 = attr(f1, "modelTitle"), chi2 = chi2, df = df_diff, pValue = pval,
      stringsAsFactors = FALSE
    )
  }
  data <- .sap_safe_rbind(rows_df)
  if (is.null(data) || nrow(data) == 0L) return(NULL)
  notes <- if (any(vapply(fits, function(f) !.sap_is_try_error(f) && .sap_constraint_active(f), logical(1L)))) {
    "Comparisons involving an active spread bound have no likelihood-ratio statistic or p-value; other comparisons use the \u03C7\u00B2 approximation."
  } else {
    "Likelihood ratio test for nested models based on \u03C7\u00B2 distribution."
  }
  if (any_non_nested) {
    notes <- c(notes, "A likelihood-ratio test is reported only when the second model extends the first model. Compare non-nested relationships using AIC or BIC.")
  }
  col_keys <- vapply(cols, `[[`, character(1L), "key")
  list(columns = cols, rows = data[, col_keys, drop = FALSE], footnotes = as.list(notes))
}

.sap_build_coefficients_table <- function(fits, options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  if (all(vapply(fits, .sap_is_try_error, logical(1L)))) {
    return(list(callout = paste(.sap_collect_fit_errors(fits, options), collapse = "\n")))
  }
  any_reg <- any(vapply(fits, function(m) {
    !.sap_is_try_error(m) && length(.sap_model_variables(attr(m, "modelTerms"))) > 0L
  }, logical(1L)))

  cols <- .sap_model_cols_spec(options, "coefficients")
  if (identical(options[["analysisType"]], "mixture")) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("mixtureComponent", "Component", "int")
  }
  cols <- c(
    cols,
    list(
      jaspNg::jasp_col("coefficient", "", "string"),
      jaspNg::jasp_col("est", "Estimate", "number"),
      jaspNg::jasp_col("se", "Standard Error", "number")
    )
  )
  if (isTRUE(options[["coefficientsConfidenceIntervals"]])) {
    cols <- c(cols, .surv_bound_cols(options[["coefficientsConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]]))
  }
  if (any_reg) {
    cols <- c(
      cols,
      list(
        jaspNg::jasp_col("z", "z", "number"),
        jaspNg::jasp_col("pValue", "p", "pvalue")
      )
    )
  }

  pieces <- lapply(fits, function(m) {
    if (.sap_is_try_error(m)) return(.sap_row_model_info(m))
    res_mat <- m[["res"]]
    df <- data.frame(
      .sap_row_model_info(m),
      coefficient = rownames(res_mat),
      est         = as.numeric(res_mat[, "est"]),
      se          = as.numeric(res_mat[, "se"]),
      stringsAsFactors = FALSE
    )
    bnds <- .sap_coefficient_bounds(m, options[["coefficientsConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]])
    df$lower <- bnds[, "lower"]
    df$upper <- bnds[, "upper"]
    df$isRegressionCoefficient <- seq_len(nrow(res_mat)) %in% m[["covpars"]]
    df$nativeParameter <- NA_character_
    df$transformedCoefficient <- FALSE
    for (eq in attr(m, "equations")[["equations"]]) {
      idxs <- eq[["slopeIndices"]]
      if (length(idxs) == 0L) next
      terms <- colnames(eq[["matrix"]])[-1L]
      lbls <- .sap_transformation_names(terms, m, eq[["equation"]], s2d)
      df$nativeParameter[idxs]        <- eq[["parameter"]]
      df$transformedCoefficient[idxs] <- lbls != terms
      df$coefficient[idxs]            <- lbls
    }
    if (!is.null(attr(m, "mixture", exact = TRUE))) {
      df <- .sapm_coefficients_names(df, m, options)
    } else if (identical(options[["analysisType"]], "mixture")) {
      df$mixtureComponent <- 1L
    }
    if (.sap_constraint_active(m)) df[c("se", "lower", "upper")] <- NA_real_
    df
  })

  data <- .sap_safe_rbind(pieces)
  if (is.null(data) || nrow(data) == 0L) return(NULL)
  if (identical(options[["analysisType"]], "mixture") && ("mixtureComponent" %in% names(data))) {
    dup <- duplicated(data[c("subgroup", "model", "distribution", "components", "mixtureComponent")])
    data[["mixtureComponent"]][dup] <- NA_integer_
  }
  data <- .sap_safe_simplify(data)

  notes <- character(0)
  if (any_reg) {
    is_reg <- isTRUE_vec <- !is.na(data$isRegressionCoefficient) & data$isRegressionCoefficient
    data$z <- NA_real_
    data$pValue <- NA_real_
    if (any(is_reg)) {
      data$z[is_reg] <- data$est[is_reg] / data$se[is_reg]
      data$pValue[is_reg] <- 2 * stats::pnorm(-abs(data$z[is_reg]))
      ord_t <- is_reg & !(!is.na(data$transformedCoefficient) & data$transformedCoefficient)
      if (any(ord_t)) {
        data$coefficient[ord_t] <- vapply(
          data$coefficient[ord_t],
          .sap_term_display_name,
          character(1L),
          variables = c(options[["covariates"]], options[["factors"]]),
          s2d = s2d
        )
      }
      if (isTRUE(options[["modelAncillaryParameterRegression"]])) {
        data$coefficient[is_reg] <- paste0("[", data$nativeParameter[is_reg], "] ", data$coefficient[is_reg])
      }
    }
    notes <- c(notes, "P-values are based on a Wald test.")
    links <- unique(unlist(lapply(fits, function(m) {
      if (.sap_is_try_error(m)) return(character(0))
      eqs <- attr(m, "equations")[["equations"]]
      vapply(eqs[lengths(lapply(eqs, `[[`, "slopeIndices")) > 0L],
             function(eq) sprintf("Regression coefficients for %s act on its %s link.", eq[["parameter"]], eq[["link"]]),
             character(1L))
    }), use.names = FALSE))
    notes <- c(notes, links)
  }

  notes <- c(notes, .sap_selected_model_message(fits, options), unique(unlist(lapply(fits, function(m) if (!.sap_is_try_error(m)) .sap_info_note(m)))))
  fixed_f <- vapply(fits, function(m) !.sap_is_try_error(m) && length(attr(m, "restrictParametersValues", exact = TRUE)) > 0L, logical(1L))
  if (any(fixed_f)) {
    notes <- c(notes, "Fixed parameters are specified by the user; their standard errors and confidence intervals are not estimated.")
  }
  if (any(vapply(fits, function(m) !.sap_is_try_error(m) && length(attr(m, "structuralParameters", exact = TRUE)) > 0L, logical(1L)))) {
    notes <- c(notes, "Eyring log-temperature coefficients are fixed by the preset; their standard errors and confidence intervals are not estimated.")
  }
  if (any(vapply(fits, function(m) !.sap_is_try_error(m) && attr(m, "components") > 1L, logical(1L)))) {
    notes <- c(notes, "The standard errors and confidence intervals of the mixing probabilities are based on the delta method.")
  }

  col_keys <- vapply(cols, `[[`, character(1L), "key")
  for (ck in setdiff(col_keys, names(data))) data[[ck]] <- NA
  list(columns = cols, rows = data[, col_keys, drop = FALSE], footnotes = as.list(unique(notes[nzchar(notes)])))
}

.sap_build_covariance_table <- function(fit, options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  if (.sap_is_try_error(fit)) {
    return(list(callout = .sap_error_message(fit)))
  }
  cov_mat <- .sap_parameter_covariance(fit)
  if (.sap_constraint_active(fit)) cov_mat[, ] <- NA_real_
  labels <- .sap_coefficient_labels(fit, covariance = TRUE, s2d = s2d)
  n_p <- length(labels)
  col_keys <- paste0("p", seq_len(n_p))

  cols <- c(
    .sap_model_cols_spec(options, "coefficientsCovarianceMatrix"),
    list(jaspNg::jasp_col("coefficient", "", "string")),
    lapply(seq_len(n_p), function(i) jaspNg::jasp_col(col_keys[i], labels[i], "number"))
  )

  df <- data.frame(coefficient = labels, stringsAsFactors = FALSE)
  for (i in seq_len(n_p)) df[[col_keys[i]]] <- as.numeric(cov_mat[, i])
  df <- .sap_add_row_model_info(df, fit)

  notes <- c("The covariance matrix uses the estimation scale: distribution parameters constrained to be positive are log-transformed.")
  if (!is.null(attr(fit, "mixture", exact = TRUE))) {
    notes <- c(notes, "The v parameters are conditional stick-breaking weights on the logit scale, not the component mixing probabilities reported in the coefficients table.")
  }
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  list(columns = cols, rows = df[, all_keys, drop = FALSE], footnotes = as.list(notes))
}

.sap_build_equations_table <- function(fits, options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  if (all(vapply(fits, .sap_is_try_error, logical(1L)))) {
    return(list(callout = paste(.sap_collect_fit_errors(fits, options), collapse = "\n")))
  }
  fams <- unique(vapply(fits, function(m) attr(m, "family"), character(1L)))
  fam_pars <- lapply(fams, function(f) .sapm_family(f)[["pars"]])
  numbered <- length(fams) > 1L
  pars <- if (numbered) paste0("parameter", seq_len(max(lengths(fam_pars)))) else unique(unlist(fam_pars, use.names = FALSE))

  cols <- c(
    .sap_model_cols_spec(options, "coefficients", include_model = FALSE),
    list(jaspNg::jasp_col("model", "Model", "string")),
    if (identical(options[["analysisType"]], "mixture")) list(jaspNg::jasp_col("mixtureComponent", "Component", "int")),
    lapply(seq_along(pars), function(i) {
      jaspNg::jasp_col(pars[i], if (numbered) sprintf("Parameter %d", i) else pars[i], "string")
    })
  )

  data <- .sap_safe_rbind(lapply(fits, function(m) {
    if (.sap_is_try_error(m)) return(.sap_row_model_info(m))
    details <- .sap_equation_details(m)
    mpars <- .sapm_family(attr(m, "family"))[["pars"]]
    .sap_safe_rbind(lapply(seq_len(attr(m, "components")), function(k) {
      row <- .sap_row_model_info(m)
      if (identical(options[["analysisType"]], "mixture")) row[["mixtureComponent"]] <- as.integer(k)
      for (nat in names(details)) {
        d <- details[[nat]]
        if (d[["component"]] == k) {
          col_nm <- if (numbered) paste0("parameter", match(d[["parameter"]], mpars)) else d[["parameter"]]
          row[[col_nm]] <- .sap_fitted_param_equation(m, nat, d, options[["fittedModelEquationDecimals"]], s2d)
        }
      }
      row
    }))
  }))
  if (is.null(data) || nrow(data) == 0L) return(NULL)
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  for (ck in setdiff(all_keys, names(data))) data[[ck]] <- NA
  notes <- .sap_collect_fit_errors(fits, options)
  list(columns = cols, rows = data[, all_keys, drop = FALSE], footnotes = as.list(notes))
}

# ---- Mixture-Specific Tables Builders ---------------------------------------

.sapm_build_components_table <- function(fit, options) {
  if (.sap_is_try_error(fit)) return(list(callout = .sap_error_message(fit)))
  cols <- c(
    .sap_model_cols_spec(options, "coefficientsCovarianceMatrix"),
    list(
      jaspNg::jasp_col("component", "Component", "string"),
      jaspNg::jasp_col("quantity", "", "string"),
      jaspNg::jasp_col("est", "Estimate", "number"),
      jaspNg::jasp_col("se", "Standard Error", "number")
    ),
    if (isTRUE(options[["coefficientsConfidenceIntervals"]])) {
      .surv_bound_cols(options[["coefficientsConfidenceIntervalsLevel"]], options[["confidenceIntervalBounds"]])
    }
  )
  data <- .sapm_components_table_data(
    fit, options[["coefficientsConfidenceIntervalsLevel"]],
    kinds = c("mean", "median"), direction = options[["confidenceIntervalBounds"]]
  )
  data <- .sap_add_row_model_info(data, fit)
  notes <- c("Standard errors and confidence intervals are based on the delta method.")
  if (anyNA(data[["est"]])) {
    notes <- c(notes, "Some component means or medians are infinite or could not be evaluated numerically and are shown as missing.")
  }
  if (length(fit[["covpars"]]) > 0L) {
    notes <- c(notes, "The component means and medians correspond to the baseline design (reference factor levels and zero covariates).")
  }
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  list(columns = cols, rows = data[, all_keys, drop = FALSE], footnotes = as.list(notes))
}

.sapm_build_classification_table <- function(fit, options) {
  if (.sap_is_try_error(fit)) return(list(callout = .sap_error_message(fit)))
  cols <- c(
    .sap_model_cols_spec(options, "coefficientsCovarianceMatrix"),
    list(
      jaspNg::jasp_col("component", "Component", "string"),
      jaspNg::jasp_col("probability", "Mixing probability", "number"),
      jaspNg::jasp_col("count", "Count", "int", overtitle = "Classified"),
      jaspNg::jasp_col("proportion", "Proportion", "number", overtitle = "Classified"),
      jaspNg::jasp_col("meanPosterior", "Mean posterior probability", "number", overtitle = "Classified")
    )
  )
  mix <- attr(fit, "mixture")
  comps <- mix[["components"]]
  post <- mix[["posterior"]]
  ds <- attr(fit, "dataset")
  w <- .sap_case_weights(ds, options)
  assigned <- max.col(post, ties.method = "first")
  probs <- .sapm_component_estimates(fit, .sapm_family(mix[["family"]]), comps)[["probabilities"]]
  counts <- vapply(seq_len(comps), function(k) as.integer(round(sum(w[assigned == k]))), integer(1L))
  mean_p <- vapply(seq_len(comps), function(k) {
    if (!any(assigned == k)) return(NA_real_)
    stats::weighted.mean(post[assigned == k, k], w[assigned == k])
  }, numeric(1L))
  data <- data.frame(
    component     = sprintf("Component %d", seq_len(comps)),
    probability   = probs,
    count         = counts,
    proportion    = counts / sum(w),
    meanPosterior = mean_p,
    stringsAsFactors = FALSE
  )
  data <- .sap_add_row_model_info(data, fit)
  ent <- -sum(w * rowSums(ifelse(post > 0, post * log(post), 0)))
  rel_ent <- 1 - ent / (sum(w) * log(comps))
  notes <- sprintf(
    "Observations are classified to the component with the highest posterior probability. The relative entropy of the classification is %.3f (values close to 1 indicate low uncertainty in the assignments).",
    rel_ent
  )
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  list(columns = cols, rows = data[, all_keys, drop = FALSE], footnotes = list(notes))
}

.sapm_build_diagnostics_table <- function(fits, options) {
  if (length(fits) == 0L) return(NULL)
  cols <- list(
    if (.sap_has_subgroups(options)) jaspNg::jasp_col("subgroup", "Subgroup", "string"),
    jaspNg::jasp_col("distribution", "Distribution", "string"),
    jaspNg::jasp_col("model", "Model", "string"),
    jaspNg::jasp_col("components", "Components", "int"),
    jaspNg::jasp_col("starts", "Starts", "int"),
    jaspNg::jasp_col("failedStarts", "Failed Starts", "int"),
    jaspNg::jasp_col("replication", "Replications", "int"),
    jaspNg::jasp_col("logLik", "Log Lik.", "number"),
    jaspNg::jasp_col("nextBest", "Next Best Log Lik.", "number"),
    jaspNg::jasp_col("degenerate", "Degenerate Candidates", "int"),
    jaspNg::jasp_col("minEss", "Min. Component n (ESS)", "number"),
    jaspNg::jasp_col("minEvents", "Min. Component Events", "number"),
    jaspNg::jasp_col("converged", "Optimizer Converged", "string"),
    jaspNg::jasp_col("hessian", "Hessian Positive Definite", "string")
  )
  cols <- Filter(Negate(is.null), cols)

  rows_df <- lapply(fits, function(m) {
    if (.sap_is_try_error(m)) {
      mx <- attr(m, "condition", exact = TRUE)[["mixture"]]
      d <- .sap_row_model_info(m)
      d$starts <- if (!is.null(mx)) as.integer(mx$starts) else NA_integer_
      d$failedStarts <- if (!is.null(mx)) as.integer(mx$failedStarts) else NA_integer_
      return(d)
    }
    mx <- attr(m, "mixture")
    cbind(
      .sap_row_model_info(m),
      data.frame(
        starts       = as.integer(mx[["starts"]]),
        failedStarts = as.integer(mx[["failedStarts"]]),
        replication  = as.integer(mx[["replication"]]),
        logLik       = as.numeric(m[["loglik"]]),
        nextBest     = as.numeric(mx[["nextBest"]]),
        degenerate   = as.integer(mx[["degenerate"]]),
        minEss       = as.numeric(mx[["minEss"]]),
        minEvents    = as.numeric(mx[["minEvents"]]),
        converged    = if (isTRUE(mx[["converged"]])) "yes" else "no",
        hessian      = if (is.na(mx[["hessianPositiveDefinite"]])) NA_character_ else if (isTRUE(mx[["hessianPositiveDefinite"]])) "yes" else "no",
        stringsAsFactors = FALSE
      )
    )
  })
  data <- .sap_safe_rbind(rows_df)
  if (is.null(data) || nrow(data) == 0L) return(NULL)
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  for (ck in setdiff(all_keys, names(data))) data[[ck]] <- NA
  list(columns = cols, rows = data[, all_keys, drop = FALSE], footnotes = list())
}

# ---- Predictions Report Emission (Variables Mode & Custom Mode) -------------

.sap_emit_variables_predictions <- function(report, tree, options) {
  if (!identical(options[["predictionsPredictFor"]], "variables")) return(invisible(NULL))
  s2d <- options[["safeToDisplay"]] %||% list()
  selected <- names(.sap_prediction_types)[vapply(.sap_model_prediction_options, function(nm) isTRUE(options[[nm]]), logical(1L))]
  if (length(selected) == 0L) return(invisible(NULL))
  is_contour <- identical(options[["predictionsOutputPlotType"]], "contour")
  merge_tables <- isTRUE(options[["predictionsMergeTablesAcrossMeasures"]]) && !is_contour
  axes <- .sap_model_pred_axes(options)
  if (length(axes) == 0L) return(invisible(NULL))
  if (is_contour && !.sap_pred_contour_ready(options)) return(invisible(NULL))

  # 1. Prediction Plots
  if (isTRUE(options[["predictionsOutputPlot"]])) {
    for (measure in selected) {
      lifetime <- measure %in% c("survivalTime", "timeRatio", "relativeSurvivalTime")
      if (.sap_relative_measure(measure) && !.sap_relative_life_available(options)) next
      summaries <- if (lifetime) .sap_selected_lifetime_summaries(options) else "quantile"
      for (sm in summaries) {
        type <- if (lifetime && !identical(sm, "quantile")) sm else .sap_prediction_types[[measure]]
        ttl <- .sap_prediction_title(type, options, measure)
        id_base <- paste0("pred_plot_", measure, "_", sm)
        fit_grps <- if (.sap_merge_plots(options, "modelPrediction")) {
          .sap_extract_fits(tree, options, type = "byModel", output = "modelPrediction")
        } else {
          .sap_nest_fits(.sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options))
        }
        .sap_emit_pred_plot_groups(report, fit_grps, options, type, measure, ttl, id_base, is_contour)
      }
    }
  }

  # 2. Prediction Tables
  if (isTRUE(options[["predictionsOutputTable"]])) {
    flat_fits <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)
    for (measure in selected) {
      lifetime <- measure %in% c("survivalTime", "timeRatio", "relativeSurvivalTime")
      if (.sap_relative_measure(measure) && !.sap_relative_life_available(options)) next
      if (!lifetime && merge_tables) next
      summaries <- if (lifetime) .sap_selected_lifetime_summaries(options) else "quantile"
      for (sm in summaries) {
        type <- if (lifetime && !identical(sm, "quantile")) sm else .sap_prediction_types[[measure]]
        ttl <- .sap_prediction_title(type, options, measure)
        id_base <- paste0("pred_table_", measure, "_", sm)
        .sap_emit_section_tables(report, flat_fits, id_base, ttl, function(m) {
          .sap_build_pred_vars_table(m, options, stats::setNames(list(type), measure), merged = FALSE)
        })
      }
    }
    if (merge_tables) {
      time_sel <- setdiff(selected, c("survivalTime", "timeRatio", "relativeSurvivalTime"))
      if (length(time_sel) > 0L) {
        m_list <- as.list(.sap_prediction_types[time_sel])
        .sap_emit_section_tables(report, flat_fits, "life_time_table", "Life Time Table", function(m) {
          .sap_build_pred_vars_table(m, options, m_list, merged = TRUE)
        })
      }
    }
  }
  invisible(NULL)
}

.sap_emit_pred_plot_groups <- function(report, fit_grps, options, type, measure, title, id_base, is_contour) {
  s2d <- options[["safeToDisplay"]] %||% list()
  axes <- .sap_model_pred_axes(options)
  time_id <- options[["predictionsLifetimeTimeId"]]

  build_one_group <- function(models, grp_id, grp_title, target) {
    models <- Filter(function(m) !.sap_is_try_error(m), models)
    if (length(models) == 0L) return(invisible(NULL))

    if (isTRUE(is_contour)) {
      ch <- try(.sap_build_contour_vl(models, options, type, measure), silent = TRUE)
      if (.sap_is_try_error(ch)) {
        target$callout(id = jaspNg::jasp_slug_id(grp_id), title = grp_title, content = .sap_error_message(ch), level = "warning")
      } else if (!is.null(ch)) {
        target$plot(id = jaspNg::jasp_slug_id(grp_id), title = grp_title, spec_or_chart = ch)
      }
      return(invisible(NULL))
    }

    build_for_axis <- function(ax) {
      ax_opts <- .sap_pred_axis_options(options, ax)
      time_role <- .sap_model_pred_time_role(ax_opts)
      eval_fit <- if (!identical(time_role, "x")) .sap_plot_time_fit(models) else NULL
      recs <- lapply(models, function(m) {
        scen <- .sap_model_pred_scenarios(m, ax_opts, plot = TRUE, time_role = time_role)
        at <- .sap_model_pred_at(if (identical(time_role, "x")) m else eval_fit, ax_opts, type, scen[["timeRole"]], plot = TRUE)
        .sap_model_pred_values(m, scen, ax_opts, type, at, measure)
      })
      df <- do.call(rbind, recs)
      if (is.null(df) || nrow(df) == 0L || !any(is.finite(df$estimate))) {
        stop("No finite predictions are available for this plot.", call. = FALSE)
      }
      fit_lbls <- .sap_pred_fit_labels(models, ax_opts)
      mod_idx <- rep(seq_along(recs), vapply(recs, nrow, integer(1L)))
      df$Series <- vapply(seq_len(nrow(df)), function(i) .sap_pred_series_label(fit_lbls[mod_idx[i]], df$Line[i]), character(1L))
      df$Series[!nzchar(df$Series)] <- "Prediction"

      time_ax <- identical(ax, time_id)
      cat_ax <- is.factor(df$x)
      x_lbl <- if (time_ax) {
        if (type %in% c("mean", "median")) "" else if (identical(type, "quantile")) "Lifetime percentile (%)" else "Time"
      } else .sap_decode_name(ax, s2d)
      y_lbl <- .sap_prediction_title(type, ax_opts, measure)
      x_sc_obj <- if (!cat_ax) {
        .sap_pred_axis_scale(models, ax, .sap_pred_axis_settings(ax_opts, ax)[["scale"]], time_ax, ax_opts)
      } else NULL
      y_sc_tp <- if (type %in% c("quantile", "mean", "median")) {
        ax_opts[["predictionsSurvivalTimeYAxisScale"]]
      } else if (identical(type, "survival")) {
        ax_opts[["predictionsProbabilityYAxisScale"]]
      } else "none"

      # Optional prediction interval
      pr_df <- NULL
      if ((type %in% c("quantile", "mean", "median")) && !time_ax && isTRUE(ax_opts[["predictionsDisplayPredictionInterval"]]) && !.sap_relative_measure(measure)) {
        probs <- unname(.surv_bound_probabilities(ax_opts[["predictionsDisplayPredictionIntervalLevel"]], "twoSided"))
        po <- ax_opts; po[["predictionsDisplayConfidenceIntervals"]] <- FALSE
        pr_df <- .sap_safe_rbind(lapply(seq_along(models), function(i) {
          sc <- .sap_model_pred_scenarios(models[[i]], po, plot = TRUE)
          vs <- .sap_model_pred_values(models[[i]], sc, po, "quantile", probs)
          lo <- vs[vs$at == probs[1L], , drop = FALSE]
          hi <- vs[vs$at == probs[2L], , drop = FALSE]
          out <- data.frame(x = lo$x, lower = lo$estimate, upper = hi$estimate, Panel = sc$panels,
                            Series = vapply(sc$lines, function(l) .sap_pred_series_label(fit_lbls[i], l), character(1L)),
                            Group = paste(i, sc$lines, sc$panels, sep = "|"), stringsAsFactors = FALSE)
          out$Series[!nzchar(out$Series)] <- "Prediction"
          out
        }))
      }

      # Optional Kaplan-Meier overlay
      km_df <- NULL
      if (time_ax && identical(type, "survival") && identical(ax_opts[["censoringType"]], "right") && isTRUE(ax_opts[["predictionsDisplayKaplanMeier"]])) {
        km_list <- lapply(.sap_plot_subgroup_fits(models), function(m) {
          ds <- .sap_plot_observed_dataset(m)
          sc <- .sap_model_pred_scenarios(m, ax_opts)
          roles_df <- data.frame(Line = sc$lines, Panel = sc$panels, stringsAsFactors = FALSE)
          .sap_safe_rbind(lapply(which(!duplicated(roles_df)), function(i) {
            rs <- sc$observedRows[[i]]
            if (length(rs) == 0L) return(NULL)
            k_d <- .sap_km_step_data(ds[rs, , drop = FALSE], ax_opts, failure_prob = identical(measure, "failureProbability"))
            k_d$Panel <- sc$panels[i]
            k_d$Series <- .sap_pred_series_label("Kaplan-Meier", if (.sap_has_subgroups(ax_opts)) attr(m, "subgroupLabel") else "", sc$lines[i])
            k_d
          }))
        })
        km_df <- .sap_safe_rbind(km_list)
      }

      # Optional observed event points
      obs_df <- NULL
      if ((type %in% c("quantile", "mean", "median")) && !time_ax && !.sap_relative_measure(measure) && isTRUE(ax_opts[["predictionsDisplayObservedData"]])) {
        obs_df <- .sap_safe_rbind(lapply(.sap_plot_subgroup_fits(models), function(m) {
          ds <- .sap_plot_observed_dataset(m)
          sv <- .sap_get_surv_object(ax_opts, ds)
          ev <- sv[, ncol(sv)] == 1
          tm <- if (identical(ax_opts[["censoringType"]], "counting")) sv[, 2L] else sv[, 1L]
          if (!any(ev)) return(NULL)
          data.frame(x = ds[[ax]][ev], estimate = tm[ev], Panel = "", stringsAsFactors = FALSE)
        }))
      }

      # Optional censoring rug ticks
      rug_df <- NULL
      if (!.sap_relative_measure(measure) && identical(ax_opts[["censoringType"]], "right") && isTRUE(ax_opts[["predictionsDisplayCensoringEvents"]]) && time_ax && !identical(type, "quantile")) {
        rug_df <- .sap_safe_rbind(lapply(.sap_plot_subgroup_fits(models), function(m) {
          ds <- .sap_plot_observed_dataset(m)
          cens <- !as.logical(ds[[ax_opts[["eventStatus"]]]])
          if (!any(cens)) return(NULL)
          data.frame(x = ds[[ax_opts[["timeToEvent"]]]][cens], Panel = "", stringsAsFactors = FALSE)
        }))
      }

      .sap_vl_prediction_plot(
        df              = df,
        x_label         = x_lbl,
        y_label         = y_lbl,
        categorical     = cat_ax,
        connect_levels  = isTRUE(ax_opts[["predictionsDisplayConnectXAxisLevels"]]),
        x_scale_obj     = x_sc_obj,
        y_scale_type    = y_sc_tp,
        is_probability  = identical(type, "survival"),
        is_percentile_x = time_ax && identical(type, "quantile"),
        is_relative     = .sap_relative_measure(measure),
        show_ci         = isTRUE(ax_opts[["predictionsDisplayConfidenceIntervals"]]),
        ci_direction    = ax_opts[["confidenceIntervalBounds"]],
        pred_range_df   = pr_df,
        km_df           = km_df,
        obs_df          = obs_df,
        rug_df          = rug_df,
        color_palette   = ax_opts[["colorPalette"]],
        legend_pos      = ax_opts[["plotLegend"]],
        width           = ax_opts[["plotWidth"]],
        height          = ax_opts[["plotHeight"]]
      )
    }

    if (length(axes) == 1L) {
      ch <- try(build_for_axis(axes[1L]), silent = TRUE)
      if (.sap_is_try_error(ch)) {
        target$callout(id = jaspNg::jasp_slug_id(grp_id), title = grp_title, content = .sap_error_message(ch), level = "warning")
      } else if (!is.null(ch)) {
        target$plot(id = jaspNg::jasp_slug_id(grp_id), title = grp_title, spec_or_chart = ch)
      }
    } else if (isTRUE(options[["predictionsDisplayCombinePredictorPlots"]])) {
      charts <- Filter(Negate(is.null), lapply(axes, function(ax) tryCatch(build_for_axis(ax), error = function(e) NULL)))
      if (length(charts) > 0L) {
        target$plot(id = jaspNg::jasp_slug_id(grp_id), title = grp_title, spec_or_chart = .sap_vl_grid_concat(charts, ncol = 2L))
      }
    } else {
      .sap_emit_section(target, jaspNg::jasp_slug_id(paste0(grp_id, "_axes")), grp_title, function(sub_sec) {
        for (ai in seq_along(axes)) {
          ch <- try(build_for_axis(axes[ai]), silent = TRUE)
          ax_ttl <- .sap_decode_name(axes[ai], s2d)
          if (.sap_is_try_error(ch)) {
            sub_sec$callout(id = jaspNg::jasp_slug_id(paste0(grp_id, "_ax_", ai)), title = ax_ttl, content = .sap_error_message(ch), level = "warning")
          } else if (!is.null(ch)) {
            sub_sec$plot(id = jaspNg::jasp_slug_id(paste0(grp_id, "_ax_", ai)), title = ax_ttl, spec_or_chart = ch)
          }
        }
      })
    }
  }

  if (length(fit_grps) == 1L) {
    build_one_group(fit_grps[[1L]], id_base, title, report)
  } else if (length(fit_grps) > 1L) {
    .sap_emit_section(report, jaspNg::jasp_slug_id(paste0(id_base, "_sec")), title, function(sec) {
      for (i in seq_along(fit_grps)) {
        lbl <- attr(fit_grps[[i]], "label", exact = TRUE)
        st <- if (!is.null(lbl) && nzchar(lbl)) lbl else sprintf("%s (%d)", title, i)
        build_one_group(fit_grps[[i]], paste0(id_base, "_", i), st, sec)
      }
    })
  }
  invisible(NULL)
}

.sap_build_contour_vl <- function(models, options, type, measure) {
  s2d <- options[["safeToDisplay"]] %||% list()
  axes <- .sap_model_pred_axes(options)
  settings <- .sap_pred_contour_settings(options)
  settings[["predictionsDisplayConfidenceIntervals"]] <- FALSE
  fit_lbls <- .sap_pred_fit_labels(models, options)
  eval_fit <- .sap_plot_time_fit(models)

  recs <- lapply(seq_along(models), function(i) {
    scen <- .sap_pred_contour_scenarios(models[[i]], settings, axes, 33L, plot = TRUE)
    at <- .sap_model_pred_at(eval_fit, settings, type, "panels")
    val <- .sap_model_pred_values(models[[i]], scen, settings, type, at, measure, fast = TRUE)
    if (length(models) > 1L) {
      val$Panel <- vapply(val$Panel, function(pn) .sap_pred_series_label(fit_lbls[i], pn), character(1L))
    }
    val
  })
  data <- .sap_safe_rbind(recs)
  if (is.null(data) || nrow(data) == 0L || !any(is.finite(data$estimate))) {
    stop("No finite contour predictions are available.", call. = FALSE)
  }

  # Determine contour levels
  suffix <- paste0(toupper(substring(measure, 1L, 1L)), substring(measure, 2L))
  sep_lines <- length(options[["predictionsContourSeparateLines"]]) > 0L
  hm_log <- identical(options[[paste0("predictionsHeatmapScale", suffix, "Transformation")]], "log")

  get_levels <- function(vals) {
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0L || diff(range(vals)) == 0) return(numeric(0))
    if (identical(options[["predictionsContoursLevels"]], "custom")) {
      txt <- trimws(options[[paste0("predictionsContoursLevels", suffix)]] %||% "")
      if (nzchar(txt)) {
        lv <- .sap_numeric_expression(txt, multiple = TRUE)
        if (.sap_finite_numeric(lv)) return(sort(unique(lv)))
      }
    }
    br <- jaspGraphsNg::jg_pretty_breaks(min(vals), max(vals), n = as.integer(options[["predictionsContoursLevelsNumber"]]) + 1L)
    br[is.finite(br) & br > min(vals) & br < max(vals)]
  }
  common_lvls <- if (isTRUE(options[["predictionsContoursCommonAcrossFigures"]])) get_levels(data$estimate) else NULL

  obs_df <- if (isTRUE(options[["predictionsDisplayObservedData"]])) {
    .sap_safe_rbind(lapply(.sap_plot_subgroup_fits(models), function(m) {
      tr <- attr(m, "dataset")
      data.frame(x = tr[[axes[1L]]], y = tr[[axes[2L]]], stringsAsFactors = FALSE)
    }))
  } else NULL

  panels <- unique(as.character(data$Panel))
  charts <- Filter(Negate(is.null), lapply(panels, function(pn) {
    sub <- data[as.character(data$Panel) == pn, , drop = FALSE]
    lvls <- if (!is.null(common_lvls)) common_lvls else get_levels(sub$estimate)
    .sap_vl_contour_single_panel(
      surface_df     = sub,
      x_label        = .sap_decode_name(axes[1L], s2d),
      y_label        = .sap_decode_name(axes[2L], s2d),
      z_label        = .sap_prediction_title(type, options, measure),
      levels         = lvls,
      separate_lines = sep_lines,
      heatmap_log    = hm_log,
      obs_df         = obs_df,
      color_palette  = options[["colorPalette"]],
      legend_pos     = options[["plotLegend"]],
      panel_title    = if (length(panels) > 1L || nzchar(pn)) pn else NULL
    )
  }))
  .sap_vl_grid_concat(charts, ncol = 2L)
}

.sap_build_pred_vars_table <- function(fit, options, measures, merged = FALSE) {
  if (.sap_is_try_error(fit)) return(list(callout = .sap_error_message(fit)))
  s2d <- options[["safeToDisplay"]] %||% list()
  variables <- .sap_pred_table_variables(options)
  var_cols <- stats::setNames(paste0("var", seq_along(variables)), variables)
  type <- measures[[1L]]
  wide <- identical(options[["predictionsOutputTableFormat"]], "wide") && !(type %in% c("mean", "median"))
  is_contour <- identical(options[["predictionsOutputPlotType"]], "contour")
  axes <- .sap_model_pred_axes(options)
  if (is_contour) axes <- axes[1L]
  show_pi <- (type %in% c("quantile", "mean", "median")) && !merged && !.sap_relative_measure(names(measures)[1L]) &&
    isTRUE(options[["predictionsDisplayPredictionInterval"]]) && !is_contour &&
    !(options[["predictionsLifetimeTimeId"]] %in% axes)

  recs <- try(lapply(axes, function(ax) {
    settings <- if (is_contour) .sap_pred_contour_settings(options) else .sap_pred_axis_options(options, ax)
    sc <- if (is_contour) {
      .sap_pred_contour_scenarios(fit, settings, .sap_model_pred_axes(options), as.integer(options[["predictionsPredictorValuesInTable"]]))
    } else {
      .sap_model_pred_scenarios(fit, settings)
    }
    at <- .sap_model_pred_at(fit, settings, type, sc[["timeRole"]])
    vals <- stats::setNames(lapply(names(measures), function(m_nm) {
      .sap_model_pred_values(fit, sc, settings, measures[[m_nm]], at, m_nm)
    }), names(measures))
    first <- vals[[1L]]
    df <- data.frame(at = if (identical(type, "quantile")) 100 * first[["at"]] else first[["at"]], stringsAsFactors = FALSE)
    marg <- .sap_pred_marginal_factors(fit, settings, .sap_pred_used_variables(settings))
    for (v in variables) {
      vv <- sc[["data"]][[v]][first[["Scenario"]]]
      if (v %in% marg) vv <- rep(NA_character_, nrow(first)) else if (is.factor(vv)) vv <- as.character(vv)
      df[[var_cols[[v]]]] <- vv
    }
    notes <- character(0)
    for (m_nm in names(measures)) {
      pfx <- if (merged) paste0(m_nm, "_") else ""
      for (fld in c("estimate", "lCi", "uCi")) df[[paste0(pfx, fld)]] <- vals[[m_nm]][[fld]]
      notes <- unique(c(notes, attr(vals[[m_nm]], "predictionWarnings")))
    }
    if (show_pi) {
      po <- settings; po[["predictionsDisplayConfidenceIntervals"]] <- FALSE
      probs <- unname(.surv_bound_probabilities(options[["predictionsDisplayPredictionIntervalLevel"]], "twoSided"))
      rng <- .sap_model_pred_values(fit, sc, po, "quantile", probs, "survivalTime")
      df$predictionLower <- rng$estimate[rng$at == probs[1L]][first$Scenario]
      df$predictionUpper <- rng$estimate[rng$at == probs[2L]][first$Scenario]
    }
    list(data = .sap_add_row_model_info(df, fit), scenarios = first$Scenario, notes = notes)
  }), silent = TRUE)
  if (.sap_is_try_error(recs)) return(list(callout = .sap_error_message(recs)))

  cols <- .sap_model_cols_spec(options, "coefficientsCovarianceMatrix")
  for (v in variables) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(
      var_cols[[v]], .sap_decode_name(v, s2d),
      if (v %in% options[["covariates"]]) "number" else "string", overtitle = "Variables"
    )
  }

  show_ci <- isTRUE(options[["predictionsDisplayConfidenceIntervals"]])
  ci_lvl <- options[["predictionsDisplayConfidenceIntervalsLevel"]]
  ci_dir <- options[["confidenceIntervalBounds"]]

  if (wide) {
    at_vals <- unique(unlist(lapply(recs, function(r) r$data$at), use.names = FALSE))
    for (m_nm in names(measures)) {
      for (k in seq_along(at_vals)) {
        pfx <- paste0(if (merged) paste0(m_nm, "_") else "", "at", k, "_")
        ttl <- .sap_prediction_title(measures[[m_nm]], options, m_nm)
        ov <- if (identical(measures[[m_nm]], "quantile")) sprintf("%s (Percentile: %g)", ttl, at_vals[k])
        else if (identical(measures[[m_nm]], "rmst")) sprintf("%s (Horizon: %g)", ttl, at_vals[k])
        else sprintf("%s (Time: %g)", ttl, at_vals[k])
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "est"), "Estimate", "number", overtitle = ov)
        if (show_ci) {
          pct <- format(round(100 * ci_lvl, 6), trim = TRUE, drop0trailing = TRUE)
          if (!identical(ci_dir, "upper")) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "lo"), sprintf("Lower %s%%", pct), "number", overtitle = ov)
          if (!identical(ci_dir, "lower")) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "hi"), sprintf("Upper %s%%", pct), "number", overtitle = ov)
        }
      }
    }
    wide_pieces <- lapply(recs, function(r) {
      d <- r$data; sc <- r$scenarios
      keep_r <- which(!duplicated(sc))
      pfxs <- if (merged) paste0(names(measures), "_") else ""
      flds <- unlist(lapply(pfxs, function(p) paste0(p, c("estimate", "lCi", "uCi"))), use.names = FALSE)
      wdf <- d[keep_r, setdiff(names(d), c("at", flds)), drop = FALSE]
      for (mi in seq_along(measures)) {
        p_in <- if (merged) paste0(names(measures)[mi], "_") else ""
        for (k in seq_along(at_vals)) {
          p_out <- paste0(p_in, "at", k, "_")
          sel <- which(d$at == at_vals[k])
          sel <- sel[match(sc[keep_r], sc[sel])]
          wdf[[paste0(p_out, "est")]] <- d[[paste0(p_in, "estimate")]][sel]
          wdf[[paste0(p_out, "lo")]]  <- d[[paste0(p_in, "lCi")]][sel]
          wdf[[paste0(p_out, "hi")]]  <- d[[paste0(p_in, "uCi")]][sel]
        }
      }
      wdf
    })
    data <- .sap_safe_rbind(wide_pieces)
  } else {
    if (!(type %in% c("mean", "median"))) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("at", if (identical(type, "quantile")) "Percentile" else "Time", "number")
    }
    for (m_nm in names(measures)) {
      pfx <- if (merged) paste0(m_nm, "_") else ""
      ttl <- .sap_prediction_title(measures[[m_nm]], options, m_nm)
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "estimate"), ttl, "number")
      if (show_ci) {
        ov <- if (merged) paste(ttl, .surv_bound_title(ci_lvl, ci_dir)) else .surv_bound_title(ci_lvl, ci_dir)
        cols <- c(cols, .surv_bound_cols(ci_lvl, ci_dir, paste0(pfx, "lCi"), paste0(pfx, "uCi"), overtitle = ov))
      }
    }
    if (show_pi) {
      cols <- c(cols, .surv_bound_cols(options[["predictionsDisplayPredictionIntervalLevel"]], "twoSided",
                                       "predictionLower", "predictionUpper",
                                       overtitle = sprintf("%g%% Prediction range", 100 * options[["predictionsDisplayPredictionIntervalLevel"]])))
    }
    data <- .sap_safe_rbind(lapply(recs, `[[`, "data"))
  }

  notes <- unique(c(unlist(lapply(recs, `[[`, "notes"), use.names = FALSE), .sap_pred_condition_notes(fit, options)))
  all_keys <- vapply(cols, `[[`, character(1L), "key")
  for (ck in setdiff(all_keys, names(data))) data[[ck]] <- NA
  list(columns = cols, rows = data[, all_keys, drop = FALSE], footnotes = as.list(notes[nzchar(notes)]))
}

.sap_emit_custom_predictions <- function(report, tree, original_df, fitting_df, pred_ds, alias_map, options) {
  if (identical(options[["predictionsPredictFor"]], "variables")) return(list())
  s2d <- options[["safeToDisplay"]] %||% list()
  sel_any <- any(vapply(.sap_model_prediction_time_options, function(nm) isTRUE(options[[nm]]), logical(1L))) ||
    (isTRUE(options[["predictionsOutcomeSurvivalTime"]]) && length(.sap_selected_lifetime_summaries(options)) > 0L)
  if (!sel_any) return(list())
  do_export <- identical(options[["predictionsPredictFor"]], "dataset") && isTRUE(options[["predictionsOutputExportPredictionsToDataset"]])
  if (!isTRUE(options[["predictionsOutputPlot"]]) && !isTRUE(options[["predictionsOutputTable"]]) && !do_export) {
    return(list())
  }

  flat_fits <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)
  required <- unique(c(
    unlist(lapply(flat_fits, function(f) if (!.sap_is_try_error(f)) .sap_model_variables(attr(f, "modelTerms"))), use.names = FALSE),
    unlist(options[["subgroup"]], use.names = FALSE)
  ))
  required <- required[nzchar(required)]

  setup <- try(list(
    spec  = .sap_custom_pred_spec(options, .sap_plot_time_fit(Filter(function(f) !.sap_is_try_error(f), flat_fits))),
    input = .sap_custom_pred_input(original_df, fitting_df, options, required, pred_ds = pred_ds, alias_map = alias_map)
  ), silent = TRUE)
  if (.sap_is_try_error(setup)) {
    report$callout(id = "custom_predictions_error", title = "Predictions", content = .sap_error_message(setup), level = "warning")
    return(list())
  }

  spec <- setup$spec
  labels <- .sap_pred_fit_labels(flat_fits, options)
  export_recs <- list()
  base_rids <- attr(original_df, "baseRowIds", exact = TRUE) %||% (seq_len(nrow(original_df)) - 1L)

  .sap_emit_section(report, "custom_predictions", "Predictions", function(sec) {
    for (i in seq_along(flat_fits)) {
      m <- flat_fits[[i]]
      mlbl <- if (nzchar(labels[i])) labels[i] else "Predictions"
      rec <- try({
        if (.sap_is_try_error(m)) stop(.sap_error_message(m), call. = FALSE)
        rows <- .sap_custom_pred_rows(setup$input, m, options, original_df)
        prep <- .sap_custom_pred_data(setup$input, rows, m, options)
        pred <- .sap_custom_pred_values(m, prep$data, spec, options)
        c(list(fit = m), prep, pred)
      }, silent = TRUE)

      if (.sap_is_try_error(rec)) {
        sec$callout(id = jaspNg::jasp_slug_id(paste0("custom_pred_err_", i)), title = mlbl,
                    content = .sap_error_message(rec), level = "warning")
        next
      }

      emit_custom_body <- function(target) {
        # Custom Prediction Plots
        if (isTRUE(options[["predictionsOutputPlot"]]) && nrow(rec$data) > 0L) {
          measures <- spec$measures
          pct_idx <- which(vapply(measures, function(x) identical(x$type, "quantile"), logical(1L)))
          plot_ms <- measures[vapply(measures, function(x) !identical(x$type, "quantile"), logical(1L))]
          if (length(pct_idx) > 0L) {
            plot_ms <- c(list(list(type = "quantile", probability = spec$plotPercentiles, label = "Survival Time", kind = "lifetime", id = "quantile")), plot_ms)
          }
          for (pi in seq_along(plot_ms)) {
            pm <- plot_ms[[pi]]
            scalar <- pm$type %in% c("mean", "median")
            if (identical(pm$kind, "time")) pm$times <- spec$plotTimes
            cs <- spec; cs$measures <- list(pm)
            pr <- try(.sap_custom_pred_values(rec$fit, rec$data, cs, options), silent = TRUE)
            if (.sap_is_try_error(pr)) next
            val <- pr$values[[1L]]
            at <- if (scalar) 0 else if (identical(pm$type, "quantile")) pm$probability else pm$times
            pdf <- data.frame(
              at          = rep(at, times = length(rec$rows)),
              estimate    = val$estimate,
              lCi         = if (length(spec$levels) > 0L && !identical(spec$direction, "upper")) val$lower1 else NA_real_,
              uCi         = if (length(spec$levels) > 0L && !identical(spec$direction, "lower")) val$upper1 else NA_real_,
              Observation = factor(rep(rec$rows, each = length(at)), levels = rec$rows),
              stringsAsFactors = FALSE
            )
            ser <- unique(at)
            pdf$Series <- as.character(factor(pdf$at, levels = ser, labels = if (identical(pm$type, "quantile")) paste0(100 * ser, "%") else as.character(ser)))
            ch <- .sap_vl_custom_prediction_plot(
              df             = pdf,
              y_label        = pm$label,
              scalar         = scalar,
              y_scale_type   = if (pm$type %in% c("quantile", "mean", "median")) options[["predictionsSurvivalTimeYAxisScale"]] else if (identical(pm$type, "survival")) options[["predictionsProbabilityYAxisScale"]] else "none",
              is_probability = identical(pm$type, "survival"),
              show_ci        = length(spec$levels) > 0L,
              ci_direction   = spec$direction,
              color_palette  = options[["colorPalette"]],
              legend_pos     = options[["plotLegend"]],
              width          = options[["plotWidth"]],
              height         = options[["plotHeight"]]
            )
            if (!is.null(ch)) {
              target$plot(id = jaspNg::jasp_slug_id(paste0("cpred_plot_", i, "_", pi)), title = pm$label, spec_or_chart = ch)
            }
          }
        }

        # Custom Prediction Tables
        if (isTRUE(options[["predictionsOutputTable"]])) {
          wide <- identical(options[["predictionsOutputTableFormat"]], "wide")
          add_custom_tbl <- function(indices, timed, tbl_title, tbl_id) {
            pct_mode <- !timed && identical(spec$measures[[indices[1L]]]$type, "quantile")
            at <- if (timed) spec$times else if (pct_mode) 100 * vapply(spec$measures[indices], `[[`, numeric(1L), "probability") else numeric(0)
            cols <- list(jaspNg::jasp_col("row", "Observation", "int"))
            if (timed && !wide) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("time", "Time or Horizon", "number")
            if (pct_mode && !wide) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("percentile", "Percentile", "number")
            for (j in seq_along(rec$data)) {
              cols[[length(cols) + 1L]] <- jaspNg::jasp_col(
                paste0("pred", j), .sap_decode_name(names(rec$data)[j], s2d),
                if (is.factor(rec$data[[j]])) "string" else "number"
              )
            }
            evals <- if ((timed || pct_mode) && !wide) length(at) else 1L
            tdf <- data.frame(row = as.integer(rep(rec$rows, each = evals)), stringsAsFactors = FALSE)
            if ((timed || pct_mode) && !wide) tdf[[if (timed) "time" else "percentile"]] <- rep(at, times = length(rec$rows))
            for (j in seq_along(rec$data)) {
              v <- rec$data[[j]]
              tdf[[paste0("pred", j)]] <- rep(if (is.factor(v)) as.character(v) else v, each = evals)
            }
            grps <- if (pct_mode && !wide) list(indices) else as.list(indices)
            for (g in grps) {
              mi <- g[1L]
              ms <- spec$measures[[mi]]
              for (k in seq_len(if (timed && wide) length(at) else 1L)) {
                lbl <- if (pct_mode && !wide) .sap_prediction_title("quantile", options) else ms$label
                pfx <- paste0("m", mi, if (timed && wide) paste0("_t", k) else "", "_")
                val <- rec$values[[mi]]
                if (timed && wide) {
                  lbl <- if (identical(ms$type, "rmst")) sprintf("%s (Horizon: %g)", lbl, at[k]) else sprintf("%s (Time: %g)", lbl, at[k])
                  val <- val[(seq_along(rec$rows) - 1L) * length(at) + k, , drop = FALSE]
                } else if (pct_mode && !wide) {
                  val <- do.call(rbind, rec$values[g])
                  val <- val[order(rep(seq_along(rec$rows), times = length(g))), , drop = FALSE]
                }
                cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "estimate"), "Estimate", "number", overtitle = lbl)
                if (length(spec$levels) > 0L) {
                  pct_s <- format(round(100 * spec$levels[1L], 6), trim = TRUE, drop0trailing = TRUE)
                  if (!identical(spec$direction, "upper")) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "lower1"), sprintf("Lower %s%%", pct_s), "number", overtitle = lbl)
                  if (!identical(spec$direction, "lower")) cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(pfx, "upper1"), sprintf("Upper %s%%", pct_s), "number", overtitle = lbl)
                }
                names(val) <- paste0(pfx, names(val))
                tdf <- cbind(tdf, val)
              }
            }
            all_keys <- vapply(cols, `[[`, character(1L), "key")
            for (ck in setdiff(all_keys, names(tdf))) tdf[[ck]] <- NA
            notes <- unique(c(rec$warnings, rec$referenceNotes,
                              if (rec$omitted > 0L) sprintf("%d observations have missing or unsupported predictor values and were not predicted.", rec$omitted)))
            target$table(id = jaspNg::jasp_slug_id(tbl_id), title = tbl_title, columns = cols,
                         rows = tdf[, all_keys, drop = FALSE], footnotes = as.list(notes))
          }

          lt_idx <- which(vapply(spec$measures, function(x) identical(x$kind, "lifetime"), logical(1L)))
          for (tp in unique(vapply(spec$measures[lt_idx], `[[`, character(1L), "type"))) {
            ix <- lt_idx[vapply(spec$measures[lt_idx], function(x) identical(x$type, tp), logical(1L))]
            add_custom_tbl(ix, FALSE, .sap_prediction_title(tp, options), paste0("cpred_lt_", i, "_", tp))
          }
          tm_idx <- which(vapply(spec$measures, function(x) identical(x$kind, "time"), logical(1L)))
          tm_grps <- if (isTRUE(options[["predictionsMergeTablesAcrossMeasures"]]) && length(tm_idx) > 0L) list(tm_idx) else as.list(tm_idx)
          for (gi in seq_along(tm_grps)) {
            ix <- tm_grps[[gi]]
            tt <- if (length(ix) == 1L) spec$measures[[ix]]$label else "At Specified Times"
            add_custom_tbl(ix, TRUE, tt, paste0("cpred_tm_", i, "_", gi))
          }
        }
      }

      if (length(flat_fits) > 1L) {
        .sap_emit_section(sec, jaspNg::jasp_slug_id(paste0("custom_pred_m_", i)), mlbl, emit_custom_body)
      } else {
        emit_custom_body(sec)
      }

      # Dataset missing-outcome prediction export records
      if (do_export) {
        po <- options
        po[["exportColumnPrefix"]] <- options[["predictionsOutputExportPredictionsToDatasetColumnPrefix"]]
        pfx <- .sap_export_model_prefix(m, po, length(flat_fits) > 1L)
        for (mi in seq_along(rec$values)) {
          ms <- spec$measures[[mi]]
          ev <- .sap_custom_pred_evals(ms)
          for (at_i in seq_len(ev)) {
            for (fld in names(rec$values[[mi]])) {
              ttl <- ms$label
              if (identical(ms$kind, "time")) ttl <- sprintf("%s at %g", ttl, ms$times[at_i])
              sfx <- if (identical(fld, "estimate")) ttl else paste(ttl, .surv_bound_title(spec$levels[1L], spec$direction), if (startsWith(fld, "lower")) "lower" else "upper")
              vals <- rec$values[[mi]][[fld]][seq.int(at_i, length.out = length(rec$rows), by = ev)]
              aligned <- rep(NA_real_, nrow(original_df))
              aligned[rec$rows] <- ifelse(is.finite(vals), vals, NA_real_)
              cname <- paste0(pfx, sfx)
              export_recs[[length(export_recs) + 1L]] <<- list(
                key = paste0("cpred_", i, "_", mi, "_", at_i, "_", fld), name = cname,
                values = aligned, type = "scale", row_ids = base_rids, description = cname
              )
            }
          }
        }
      }
    }
  })
  export_recs
}

# ---- Diagnostics Emission (Residuals, Density, Component, Probability) ------

.sap_emit_diagnostics <- function(report, tree, options) {
  s2d <- options[["safeToDisplay"]] %||% list()
  flat_sel <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)

  # 1. Residual Plots
  res_lbl <- if (identical(options[["residualPlotResidualType"]], "coxSnell")) "Cox-Snell Residuals" else "Response Residuals"
  emit_res_grp <- function(opt_nm, id_base, title, fn) {
    if (!isTRUE(options[[opt_nm]])) return(invisible(NULL))
    if (identical(opt_nm, "residualPlotResidualVsTime") && !identical(options[["censoringType"]], "right")) return(invisible(NULL))
    valid <- Filter(function(m) !.sap_is_try_error(m), flat_sel)
    if (length(valid) == 0L) return(invisible(NULL))
    emit_loop <- function(target) {
      for (i in seq_along(valid)) {
        m <- valid[[i]]
        lbl <- attr(m, "label", exact = TRUE)
        st <- if (length(valid) > 1L && nzchar(lbl)) lbl else title
        fn(m, target, paste0(id_base, "_", i), st)
      }
    }
    if (length(valid) > 1L) {
      .sap_emit_section(report, jaspNg::jasp_slug_id(paste0(id_base, "_sec")), title, emit_loop)
    } else {
      emit_loop(report)
    }
  }

  emit_res_grp("residualPlotResidualVsTime", "res_vs_time", "Residuals vs. Time", function(m, target, pid, st) {
    res <- .sap_compute_residuals(m, options)
    if (.sap_is_try_error(res)) {
      target$callout(id = jaspNg::jasp_slug_id(pid), title = st, content = .sap_error_message(res), level = "warning")
      return()
    }
    ds <- attr(m, "dataset")
    tm <- .sap_extract_surv_times(ds, options)
    rids <- attr(ds, "baseRowIds", exact = TRUE)
    ch <- .surv_plot_residuals_scatter(tm, res, "Time", res_lbl, row_ids = rids)
    if (!is.null(ch)) target$plot(id = jaspNg::jasp_slug_id(pid), title = st, spec_or_chart = ch)
  })

  emit_res_grp("residualPlotResidualVsPredictors", "res_vs_pred", "Residuals vs. Predictors", function(m, target, pid, st) {
    res <- .sap_compute_residuals(m, options)
    if (.sap_is_try_error(res)) {
      target$callout(id = jaspNg::jasp_slug_id(pid), title = st, content = .sap_error_message(res), level = "warning")
      return()
    }
    mm <- stats::model.matrix(m)
    if (is.null(mm) || ncol(mm) == 0L) return()
    ds <- attr(m, "dataset")
    rids <- attr(ds, "baseRowIds", exact = TRUE)
    spec <- attr(m, "equations")
    has_anc <- !is.null(spec) && any(vapply(spec$equations, function(eq) {
      !identical(eq$parameter, .sapm_family(attr(m, "family"))$location) && length(eq$slopeIndices) > 0L
    }, logical(1L)))
    if (has_anc) {
      eqs1 <- spec$equations[vapply(spec$equations, function(eq) eq$component == 1L, logical(1L))]
      idxs <- unlist(lapply(eqs1, `[[`, "slopeIndices"), use.names = FALSE)
      mm <- mm[, match(idxs, m$covpars), drop = FALSE]
      col_lbls <- .sap_coefficient_labels(m, s2d = s2d)[idxs]
    } else {
      if (!is.null(attr(m, "mixture", exact = TRUE))) {
        mm <- mm[, m$mx[[m$dlist$location]], drop = FALSE]
      }
      col_lbls <- vapply(colnames(mm), function(cn) {
        tr <- .sap_transformation_names(cn, m, s2d = s2d)
        if (identical(tr, cn)) .sap_term_display_name(cn, c(options$covariates, options$factors), s2d) else tr
      }, character(1L))
    }
    if (ncol(mm) == 0L) return()
    .sap_emit_section(target, jaspNg::jasp_slug_id(paste0(pid, "_grp")), st, function(sec) {
      for (j in seq_len(ncol(mm))) {
        x_v <- mm[, j]
        ch <- .surv_plot_residuals_scatter(x_v, res, col_lbls[j], res_lbl, row_ids = rids)
        if (!is.null(ch)) sec$plot(id = jaspNg::jasp_slug_id(paste0(pid, "_p", j)), title = sprintf("Residuals vs. %s", col_lbls[j]), spec_or_chart = ch)
      }
    })
  })

  emit_res_grp("residualPlotResidualVsPredicted", "res_vs_fitted", "Residuals vs. Predicted", function(m, target, pid, st) {
    res <- .sap_compute_residuals(m, options)
    if (.sap_is_try_error(res)) {
      target$callout(id = jaspNg::jasp_slug_id(pid), title = st, content = .sap_error_message(res), level = "warning")
      return()
    }
    ds <- attr(m, "dataset")
    pred <- try(stats::predict(m, newdata = ds)[[".pred_time"]], silent = TRUE)
    if (.sap_is_try_error(pred)) {
      target$callout(id = jaspNg::jasp_slug_id(pid), title = st, content = "The model failed to produce predictions.", level = "warning")
      return()
    }
    ch <- .surv_plot_residuals_scatter(pred, res, "Predicted Time", res_lbl, row_ids = attr(ds, "baseRowIds", exact = TRUE))
    if (!is.null(ch)) target$plot(id = jaspNg::jasp_slug_id(pid), title = st, spec_or_chart = ch)
  })

  emit_res_grp("residualPlotResidualHistogram", "res_hist", "Residual Histogram", function(m, target, pid, st) {
    res <- .sap_compute_residuals(m, options)
    if (.sap_is_try_error(res)) {
      target$callout(id = jaspNg::jasp_slug_id(pid), title = st, content = .sap_error_message(res), level = "warning")
      return()
    }
    w <- as.integer(round(.sap_case_weights(attr(m, "dataset"), options)))
    ch <- .surv_plot_residuals_histogram(
      rep(res, w),
      x_label = res_lbl,
      non_negative = identical(options[["residualPlotResidualType"]], "coxSnell")
    )
    if (!is.null(ch)) target$plot(id = jaspNg::jasp_slug_id(pid), title = st, spec_or_chart = ch)
  })

  # 2. Density Plot & Mixture Component Plot (shared distribution-plot builder)
  emit_dist_plot <- function(prefix, type, id_base, title) {
    fit_grps <- if (.sap_merge_plots_across_families(options, prefix)) {
      .sap_extract_fits(tree, options, type = "byModel", output = prefix)
    } else {
      .sap_nest_fits(flat_sel)
    }
    if (length(fit_grps) == 0L) return(invisible(NULL))

    y_lbl <- switch(
      type,
      "survival"                   = "Survival Probability",
      "failureProbability"         = "Failure Probability",
      "density"                    = "Density",
      "hazard"                     = "Hazard",
      "cumulativeHazard"           = "Cumulative Hazard",
      "restrictedMeanSurvivalTime" = "RMST",
      "Density"
    )
    log_x <- identical(options[[paste0(prefix, "XAxisTransformation")]], "log")
    log_y <- identical(prefix, "mixtureComponentPlot") && identical(options[["mixtureComponentPlotYAxisTransformation"]], "log")
    leg_pos <- if (identical(prefix, "mixtureComponentPlot")) options[["mixtureComponentPlotLegend"]] else options[["plotLegend"]]
    show_ci <- identical(prefix, "densityPlot") && isTRUE(options[["densityPlotConfidenceIntervals"]])

    do_one_grp <- function(models, gid, gtitle, target) {
      valid <- Filter(function(m) !.sap_is_try_error(m), models)
      if (length(valid) == 0L) return(invisible(NULL))
      valid <- .sap_observed_strata_fits(valid, options, prefix, mean_design = identical(prefix, "mixtureComponentPlot"))
      strata_lbls <- unique(unlist(lapply(valid, function(m) names(attr(m, paste0(prefix, "Strata")))), use.names = FALSE))
      emit_strata <- function(sub_target) {
        for (si in seq_along(strata_lbls)) {
          sl <- strata_lbls[si]
          sel_ms <- list()
          for (m in valid) {
            grps <- attr(m, paste0(prefix, "Strata"))
            ix <- match(sl, names(grps))
            if (is.na(ix)) next
            rows <- grps[[ix]]
            attr(m, "plotDataset") <- .sap_plot_observed_dataset(m)[rows, , drop = FALSE]
            if (identical(prefix, "mixtureComponentPlot")) {
              attr(m, "predictionX") <- attr(m, "predictionX")[ix, , drop = FALSE]
              attr(m, "predictionLabels") <- sl
            } else {
              attr(m, "predictionX") <- NULL
              attr(m, "predictionLabels") <- NULL
            }
            sel_ms[[length(sel_ms) + 1L]] <- m
          }
          if (length(sel_ms) == 0L) next
          ds <- .sap_plot_observed_dataset(sel_ms[[1L]])
          if (nrow(ds) == 0L) next
          p_opts <- options
          p_opts[["predictionsDisplayConfidenceIntervals"]] <- show_ci
          if (identical(prefix, "densityPlot")) p_opts[["predictionsDisplayConfidenceIntervalsLevel"]] <- options[["densityPlotConfidenceIntervalsLevel"]]
          tms <- if (identical(prefix, "densityPlot")) .sap_density_plot_times(ds, options) else NULL
          p_data <- try({
            crvs <- lapply(sel_ms, function(m) {
              d <- .sapm_component_plot_data(m, p_opts, .sap_plot_observed_dataset(m), prefix = prefix, type = type, times = tms)
              d$Distribution <- attr(m, "distribution")
              d
            })
            dd <- do.call(rbind, crvs)
            dd$Distribution <- factor(dd$Distribution, levels = unique(dd$Distribution))
            dd
          }, silent = TRUE)
          obs_hist <- if (identical(prefix, "densityPlot") && isTRUE(options[["densityPlotObservedData"]]) && identical(options[["censoringType"]], "right")) {
            .sapm_observed_density(ds, options, prefix = "densityPlot")
          } else NULL

          pttl <- if (length(strata_lbls) > 1L && nzchar(sl)) sl else gtitle
          pid <- if (length(strata_lbls) > 1L) paste0(gid, "_s", si) else gid
          if (.sap_is_try_error(p_data)) {
            sub_target$callout(id = jaspNg::jasp_slug_id(pid), title = pttl, content = .sap_error_message(p_data), level = "warning")
          } else {
            ch <- .sap_vl_distribution_plot(
              plot_data      = p_data,
              y_label        = y_lbl,
              log_x          = log_x,
              log_y          = log_y,
              is_probability = type %in% c("survival", "failureProbability"),
              show_ci        = show_ci,
              ci_direction   = options[["confidenceIntervalBounds"]],
              observed_hist  = obs_hist,
              color_palette  = options[["colorPalette"]],
              legend_pos     = leg_pos,
              width          = options[["plotWidth"]],
              height         = options[["plotHeight"]]
            )
            if (!is.null(ch)) sub_target$plot(id = jaspNg::jasp_slug_id(pid), title = pttl, spec_or_chart = ch)
          }
        }
      }
      if (length(strata_lbls) > 1L) {
        .sap_emit_section(target, jaspNg::jasp_slug_id(paste0(gid, "_st")), gtitle, emit_strata)
      } else {
        emit_strata(target)
      }
    }

    if (length(fit_grps) == 1L) {
      do_one_grp(fit_grps[[1L]], id_base, title, report)
    } else {
      .sap_emit_section(report, jaspNg::jasp_slug_id(paste0(id_base, "_sec")), title, function(sec) {
        for (i in seq_along(fit_grps)) {
          lbl <- attr(fit_grps[[i]], "label", exact = TRUE)
          st <- if (!is.null(lbl) && nzchar(lbl)) lbl else sprintf("%s (%d)", title, i)
          do_one_grp(fit_grps[[i]], paste0(id_base, "_", i), st, sec)
        }
      })
    }
  }

  if (isTRUE(options[["densityPlot"]])) {
    emit_dist_plot("densityPlot", "density", "density_plot", "Density Plot")
  }
  if (identical(options[["analysisType"]], "mixture") && isTRUE(options[["mixtureComponentPlot"]])) {
    emit_dist_plot("mixtureComponentPlot", options[["mixtureComponentPlotType"]], "mixture_component_plot", "Mixture Components")
  }

  # 3. Probability Plot (right censoring only)
  if (isTRUE(options[["probabilityPlot"]]) && identical(options[["censoringType"]], "right")) {
    fit_grps <- if (.sap_merge_plots(options, "probabilityPlot")) {
      .sap_extract_fits(tree, options, type = "byModel", output = "probabilityPlot")
    } else {
      .sap_nest_fits(flat_sel)
    }
    if (length(fit_grps) > 0L) {
      do_prob_grp <- function(models, gid, gtitle, target) {
        valid <- Filter(function(m) !.sap_is_try_error(m), models)
        if (length(valid) == 0L) return(invisible(NULL))
        valid <- .sap_observed_strata_fits(valid, options, "probabilityPlot", mean_design = TRUE)
        strata_lbls <- unique(unlist(lapply(valid, function(m) names(attr(m, "probabilityPlotStrata"))), use.names = FALSE))

        if (isTRUE(options[["probabilityPlotMergePlotsAcrossStrata"]]) || length(strata_lbls) < 2L) {
          pd <- try(.sap_prob_plot_data(valid, options), silent = TRUE)
          if (.sap_is_try_error(pd)) {
            target$callout(id = jaspNg::jasp_slug_id(gid), title = gtitle, content = .sap_error_message(pd), level = "warning")
          } else {
            ch <- .sap_vl_probability_paper(pd, options, width = max(480L, options[["plotWidth"]]), height = max(360L, options[["plotHeight"]]))
            if (!is.null(ch)) target$plot(id = jaspNg::jasp_slug_id(gid), title = gtitle, spec_or_chart = ch)
          }
        } else {
          .sap_emit_section(target, jaspNg::jasp_slug_id(paste0(gid, "_st")), gtitle, function(sub_sec) {
            for (si in seq_along(strata_lbls)) {
              sl <- strata_lbls[si]
              sel_ms <- list()
              for (m in valid) {
                grps <- attr(m, "probabilityPlotStrata")
                ix <- match(sl, names(grps))
                if (is.na(ix)) next
                rows <- grps[[ix]]
                attr(m, "plotDataset") <- .sap_plot_observed_dataset(m)[rows, , drop = FALSE]
                attr(m, "predictionX") <- attr(m, "predictionX")[ix, , drop = FALSE]
                attr(m, "predictionLabels") <- sl
                attr(m, "probabilityPlotStrata") <- stats::setNames(list(seq_along(rows)), sl)
                attr(m, "probabilityPlotMembership") <- rep(sl, length(rows))
                sel_ms[[length(sel_ms) + 1L]] <- m
              }
              pd <- try(.sap_prob_plot_data(sel_ms, options), silent = TRUE)
              if (.sap_is_try_error(pd)) {
                sub_sec$callout(id = jaspNg::jasp_slug_id(paste0(gid, "_s", si)), title = sl, content = .sap_error_message(pd), level = "warning")
              } else {
                ch <- .sap_vl_probability_paper(pd, options, width = max(480L, options[["plotWidth"]]), height = max(360L, options[["plotHeight"]]))
                if (!is.null(ch)) sub_sec$plot(id = jaspNg::jasp_slug_id(paste0(gid, "_s", si)), title = sl, spec_or_chart = ch)
              }
            }
          })
        }
      }

      if (length(fit_grps) == 1L) {
        do_prob_grp(fit_grps[[1L]], "probability_plot", "Probability Plot", report)
      } else {
        .sap_emit_section(report, "probability_plot_sec", "Probability Plot", function(sec) {
          for (i in seq_along(fit_grps)) {
            lbl <- attr(fit_grps[[i]], "label", exact = TRUE)
            st <- if (!is.null(lbl) && nzchar(lbl)) lbl else sprintf("Probability Plot (%d)", i)
            do_prob_grp(fit_grps[[i]], paste0("probability_plot_", i), st, sec)
          }
        })
      }
    }
  }
  invisible(NULL)
}

# ---- Declarative Output Column Exports --------------------------------------

.sap_export_model_prefix <- function(fit, options, multiple) {
  parts <- trimws(as.character(options[["exportColumnPrefix"]] %||% "")[1L])
  if (isTRUE(multiple)) {
    fam_code <- switch(
      attr(fit, "family"),
      "exp" = "EXP", "gamma" = "GA", "gengamma" = "GG", "gengamma.orig" = "GGO",
      "genf" = "GF", "genf.orig" = "GFO", "gompertz" = "GO", "llogis" = "LL",
      "lnorm" = "LN", "weibull" = "WB", toupper(attr(fit, "family"))
    )
    m_idx <- match(attr(fit, "modelId"), vapply(options[["modelTerms"]], function(x) x[["name"]], character(1L)))
    mpfx <- paste0(fam_code, "-M", m_idx,
                   if (identical(options[["analysisType"]], "mixture")) paste0("-Mix", attr(fit, "components")) else "")
    if (.sap_has_subgroups(options)) {
      sg <- if (identical(attr(fit, "subgroupLabel"), "Full dataset")) "All" else paste0("G-", attr(fit, "subgroup"))
      mpfx <- paste0(mpfx, "-", sg)
    }
    parts <- c(parts, mpfx)
  }
  parts <- parts[nzchar(parts)]
  if (length(parts) > 0L) paste0(paste(parts, collapse = ": "), ": ") else ""
}

.sap_emit_exports <- function(report, primary_ds, tree, original_df, custom_export_recs, options) {
  export_flags <- c(
    "exportResidualsResponse", "exportResidualsCoxSnell",
    "exportFittedValuesMeanSurvivalTime", "exportFittedValuesMedianSurvivalTime",
    if (identical(options[["analysisType"]], "mixture")) c("exportMixtureClassificationComponentProbabilities", "exportMixtureClassificationComponentIndex")
  )
  do_normal <- any(vapply(export_flags, function(nm) isTRUE(options[[nm]]), logical(1L)))
  if (!do_normal && length(custom_export_recs) == 0L) return(invisible(NULL))

  records <- list()
  messages <- character(0)
  base_rids <- attr(original_df, "baseRowIds", exact = TRUE) %||% (seq_len(nrow(original_df)) - 1L)
  n_orig <- nrow(original_df)

  if (do_normal) {
    flat_fits <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)
    res_avail <- !identical(options[["censoringType"]], "interval")

    align_vals <- function(fit, vals, is_nom = FALSE) {
      ds <- attr(fit, "dataset")
      rnames <- attr(ds, "exportRowNames", exact = TRUE) %||% rownames(original_df)
      idx <- match(rownames(ds), rnames)
      out <- if (is_nom) rep(NA_character_, length(rnames)) else rep(NA_real_, length(rnames))
      keep <- !is.na(idx) & !duplicated(idx)
      out[idx[keep]] <- if (is_nom) as.character(vals[keep]) else as.numeric(vals[keep])
      out
    }

    for (fi in seq_along(flat_fits)) {
      m <- flat_fits[[fi]]
      pfx <- .sap_export_model_prefix(m, options, length(flat_fits) > 1L)
      if (.sap_is_try_error(m)) {
        messages <- c(messages, paste0(pfx, .sap_error_message(m)))
        next
      }
      ds <- attr(m, "dataset")
      add_rec <- function(slug, label, val, col_type = "scale") {
        cname <- paste0(pfx, label)
        if (.sap_is_try_error(val)) {
          messages <<- c(messages, paste0(cname, ": ", .sap_error_message(val)))
          return()
        }
        records[[length(records) + 1L]] <<- list(
          key = paste0("exp_", fi, "_", slug), name = cname,
          values = align_vals(m, val, is_nom = identical(col_type, "nominal")),
          type = col_type, row_ids = base_rids, description = cname
        )
      }

      if (isTRUE(options[["exportFittedValuesMeanSurvivalTime"]]) || (isTRUE(options[["exportResidualsResponse"]]) && res_avail)) {
        mn <- try(.sap_custom_pred_vector(.sap_summary_predictions(m, newdata = ds, type = "mean", t = 0, ci = FALSE), "est", m, nrow(ds)), silent = TRUE)
        if (isTRUE(options[["exportFittedValuesMeanSurvivalTime"]])) {
          add_rec("mean", "Fitted mean survival time", mn)
        }
        if (isTRUE(options[["exportResidualsResponse"]]) && res_avail) {
          tcol <- if (identical(options[["censoringType"]], "counting")) options[["intervalEnd"]] else options[["timeToEvent"]]
          rr <- if (.sap_is_try_error(mn)) mn else ds[[tcol]] - mn
          add_rec("resp_res", "Response residual", rr)
        }
      }
      if (isTRUE(options[["exportFittedValuesMedianSurvivalTime"]])) {
        md <- try(stats::predict(m, newdata = ds, type = "quantile", p = 0.5)[[".pred_quantile"]], silent = TRUE)
        add_rec("median", "Fitted median survival time", md)
      }
      if (isTRUE(options[["exportResidualsCoxSnell"]]) && res_avail) {
        cs <- try(.sap_residual_values(m, type = "coxsnell"), silent = TRUE)
        add_rec("cs_res", "Cox-Snell residual", cs)
      }
      if (identical(options[["analysisType"]], "mixture") &&
          (isTRUE(options[["exportMixtureClassificationComponentProbabilities"]]) || isTRUE(options[["exportMixtureClassificationComponentIndex"]]))) {
        post <- if (attr(m, "components") == 1L) matrix(1, nrow(ds), 1L) else attr(m, "mixture")[["posterior"]]
        if (isTRUE(options[["exportMixtureClassificationComponentProbabilities"]])) {
          for (k in seq_len(ncol(post))) {
            add_rec(paste0("comp_prob_", k), sprintf("Component %d probability", k), post[, k])
          }
        }
        if (isTRUE(options[["exportMixtureClassificationComponentIndex"]])) {
          add_rec("comp_idx", "Component index", as.character(max.col(post, ties.method = "first")), col_type = "nominal")
        }
      }
    }
  }

  all_recs <- c(records, custom_export_recs)
  if (length(all_recs) > 0L) {
    nms <- vapply(all_recs, `[[`, character(1L), "name")
    if (anyDuplicated(nms)) {
      jaspNg::jasp_validation_error(sprintf(
        "More than one export requests the column '%s'. Specify distinct export prefixes.",
        nms[which(duplicated(nms))[1L]]
      ))
    }
    .surv_emit_output_columns(report, primary_ds, all_recs, messages = messages)
  } else if (length(messages) > 0L) {
    .surv_emit_output_columns(report, primary_ds, list(), messages = messages)
  }
  invisible(NULL)
}

# ---- Shared Unified Analysis Driver -----------------------------------------

.sap_run_analysis <- function(datasets, opts, analysis_type = c("parametric", "mixture")) {
  analysis_type <- match.arg(analysis_type)
  report <- jaspNg::jasp_report()

  primary_ds <- jaspNg::jasp_resolve_dataset(datasets, slot = "data", index = 1L, fallback_first = TRUE)
  pred_ds    <- if (is.list(datasets) && !inherits(datasets, "jasp_dataset") && !inherits(datasets, "jasp_dataset_view")) {
    jaspNg::jasp_resolve_dataset(datasets, slot = "predictionData", fallback_first = FALSE)
  } else {
    NULL
  }
  if (is.null(primary_ds)) {
    report$callout(id = "no_data", title = "Survival Analysis", content = "No primary dataset provided.", level = "info")
    return(report)
  }

  orig_cols <- intersect(.sap_collect_required_orig_cols(opts), primary_ds$columns)
  alias_map <- .surv_make_alias_map(orig_cols, primary_ds, prefix = "sv")
  options <- .sap_build_internal_options(opts, analysis_type, alias_map)
  options <- .sap_prepare_model_terms(options)

  # Empty state before survival variables are assigned
  if (!.sap_ready(options)) {
    report$table(
      id      = "summary_table",
      title   = "Model Summary",
      columns = c(
        .sap_model_cols_spec(options, "modelSummary"),
        list(
          jaspNg::jasp_col("logLik", "Log Lik.", "number"),
          jaspNg::jasp_col("df", "df", "int"),
          jaspNg::jasp_col("aic", "AIC", "number"),
          jaspNg::jasp_col("bic", "BIC", "number")
        )
      ),
      rows = list()
    )
    return(report)
  }

  # Prepare dataset & validate
  prep <- .sap_prepare_primary_data(primary_ds, options, alias_map)
  fitting_df  <- prep$fitting
  original_df <- prep$original

  if (identical(analysis_type, "mixture")) {
    .sapm_check_dataset(fitting_df, options)
  }
  .sap_validate_param_restrictions(fitting_df, options)

  # Censoring Summary Table
  if (isTRUE(options[["censoringSummary"]])) {
    w_vec <- if (nzchar(options[["weights"]])) fitting_df[[options[["weights"]]]] else NULL
    sg_fac <- if (.sap_has_subgroups(options)) .sap_subgroup_factor(fitting_df, options) else NULL
    cs_df <- .surv_censoring_summary(
      df              = fitting_df,
      censoring_type  = options[["censoringType"]],
      event_col       = if (!identical(options[["censoringType"]], "interval")) options[["eventStatus"]] else NULL,
      start_col       = if (options[["censoringType"]] %in% c("counting", "interval")) options[["intervalStart"]] else NULL,
      end_col         = if (options[["censoringType"]] %in% c("counting", "interval")) options[["intervalEnd"]] else NULL,
      weights         = w_vec,
      subgroup_factor = sg_fac
    )
    cs_cols <- list(
      jaspNg::jasp_col("type", "", "string"),
      if (!is.null(sg_fac)) jaspNg::jasp_col("subgroup", "Subgroup", "string"),
      jaspNg::jasp_col("count", "Count", "int")
    )
    cs_cols <- Filter(Negate(is.null), cs_cols)
    report$table(id = "censoring_summary", title = "Censoring Summary", columns = cs_cols, rows = cs_df)
  }

  # Fit all requested (subgroup, distribution, components, model) cells via granular CAS steps
  tree <- .sap_fit_all_models(fitting_df, options)

  # Transient per-invocation simulation context (backed by `.sap_joint_draws_step` CAS)
  sim_ctx <- new.env(parent = emptyenv())
  sim_ctx$draws <- list()
  sim_ctx$conditional <- list()
  sim_ctx$default_seed <- if (isTRUE(options[["setSeed"]])) as.integer(options[["seed"]]) else 1L
  options[["simulationContext"]] <- sim_ctx

  # Fit errors notice when modelSummary is hidden
  if (!isTRUE(options[["modelSummary"]])) {
    all_flat <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "all"), options)
    msgs <- c(.sap_collect_fit_errors(all_flat, options), .sap_eyring_omission_note(options))
    if (length(msgs) > 0L) {
      report$table(
        id      = "fit_errors",
        title   = "Model Fitting",
        columns = list(jaspNg::jasp_col("message", "Message", "string")),
        rows    = lapply(unique(msgs), function(m) list(message = m))
      )
    }
  }

  # Statistics Tables
  if (isTRUE(options[["modelSummary"]])) {
    grps <- .sap_extract_fits(tree, options, type = "all")
    .sap_emit_section_tables(report, grps, "summary_table", "Model Summary",
                             function(g) .sap_build_summary_table(g, options))
  }
  if (isTRUE(options[["sequentialModelComparison"]]) && length(options[["modelTerms"]]) >= 2L) {
    grps <- .sap_extract_fits(tree, options, type = "byDistribution")
    .sap_emit_section_tables(report, grps, "sequential_comparison", "Sequential Model Comparison",
                             function(g) .sap_build_sequential_table(g, options))
  }
  if (isTRUE(options[["coefficients"]])) {
    grps <- .sap_extract_fits(tree, options, type = "selected")
    .sap_emit_section_tables(report, grps, "coefficients_table", "Coefficients Summary",
                             function(g) .sap_build_coefficients_table(g, options))
  }
  if (isTRUE(options[["coefficientsCovarianceMatrix"]])) {
    flat <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)
    .sap_emit_section_tables(report, flat, "covariance_matrix", "Coefficients Covariance Matrix",
                             function(m) .sap_build_covariance_table(m, options))
  }
  if (isTRUE(options[["fittedModelEquation"]])) {
    grps <- .sap_extract_fits(tree, options, type = "selected")
    .sap_emit_section_tables(report, grps, "model_equations", "Fitted Model Equations",
                             function(g) .sap_build_equations_table(g, options))
  }

  # Mixture-Specific Tables
  if (identical(analysis_type, "mixture")) {
    flat_sel <- .sap_flatten_fits(.sap_extract_fits(tree, options, type = "selected"), options)
    mix_only <- Filter(function(m) attr(m, "components") > 1L, flat_sel)
    if (isTRUE(options[["mixtureMeanAndMedian"]]) && length(mix_only) > 0L) {
      .sap_emit_section_tables(report, mix_only, "mixture_components", "Component Mean and Median",
                               function(m) .sapm_build_components_table(m, options))
    }
    if (isTRUE(options[["mixtureClassification"]]) && length(mix_only) > 0L) {
      .sap_emit_section_tables(report, mix_only, "mixture_classification", "Mixture Classification",
                               function(m) .sapm_build_classification_table(m, options))
    }
    if (isTRUE(options[["mixtureEstimationDiagnostics"]]) && length(mix_only) > 0L) {
      spec <- .sapm_build_diagnostics_table(mix_only, options)
      if (!is.null(spec)) {
        report$table(id = "mixture_diagnostics", title = "Estimation Diagnostics",
                     columns = spec$columns, rows = spec$rows, footnotes = spec$footnotes)
      }
    }
  }

  # Predictions (Variables mode & Custom mode)
  .sap_emit_variables_predictions(report, tree, options)
  custom_exports <- .sap_emit_custom_predictions(report, tree, original_df, fitting_df, pred_ds, alias_map, options)

  # Diagnostics (Residuals, Density, Mixture Components, Probability Paper)
  .sap_emit_diagnostics(report, tree, options)

  # Declarative Dataset Column Exports
  .sap_emit_exports(report, primary_ds, tree, original_df, custom_exports, options)

  report
}

# ---- Exported NEO R NG Analysis Entry Points --------------------------------

#' Parametric Survival Analysis (`ParametricSurvivalAnalysis`).
#' @export
ParametricSurvivalAnalysis <- jaspNg::jasp_analysis(
  "ParametricSurvivalAnalysis",
  options    = ParametricSurvivalAnalysisOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  .sap_run_analysis(datasets, opts, analysis_type = "parametric")
}

#' Parametric Mixture Survival Analysis (`ParametricMixtureSurvivalAnalysis`).
#' @export
ParametricMixtureSurvivalAnalysis <- jaspNg::jasp_analysis(
  "ParametricMixtureSurvivalAnalysis",
  options    = ParametricMixtureSurvivalAnalysisOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  .sap_run_analysis(datasets, opts, analysis_type = "mixture")
}
