# Granular CAS-cached `jasp_step()` units for `ParametricSurvivalAnalysis` and
# `ParametricMixtureSurvivalAnalysis`.
#
# Invariant: loop OUTSIDE the step over (subgroup, distribution, components, model),
# strip UI-only titles & display-only options from the step arguments so toggling
# display/CI/plot/table/equation options hits CAS in milliseconds with
# `misses_skipped_unserializable == 0`.

#' Build the minimal fit-relevant subset of options for CAS keying.
.sap_fit_core_options <- function(options, distribution, components) {
  # Restrict parameters only for the active distribution & component count
  fixed_vals <- if (isTRUE(options[["restrictParameters"]])) {
    .sap_fixed_parameters(options, distribution, components)
  } else {
    rep(list(numeric(0)), components)
  }
  list(
    analysisType                                    = options[["analysisType"]],
    censoringType                                   = options[["censoringType"]],
    timeToEvent                                     = options[["timeToEvent"]],
    eventStatus                                     = options[["eventStatus"]],
    intervalStart                                   = options[["intervalStart"]],
    intervalEnd                                     = options[["intervalEnd"]],
    weights                                         = options[["weights"]],
    factors                                         = options[["factors"]],
    covariates                                      = options[["covariates"]],
    restrictParameters                              = isTRUE(options[["restrictParameters"]]),
    restrictParametersValues                        = if (isTRUE(options[["restrictParameters"]])) options[["restrictParametersValues"]] else NULL,
    fixedSignature                                  = fixed_vals,
    coefficientsConfidenceIntervalsLevel            = 0.95,
    # Mixture fitting controls (only relevant when analysisType == "mixture")
    mixtureConstrainMinimumSpread                   = isTRUE(options[["mixtureConstrainMinimumSpread"]]),
    mixtureConstrainMinimumSpreadType               = options[["mixtureConstrainMinimumSpreadType"]],
    mixtureMinimumLogTimeSdRelative                 = options[["mixtureMinimumLogTimeSdRelative"]],
    mixtureMinimumLogTimeSd                         = options[["mixtureMinimumLogTimeSd"]],
    mixtureStartingValuesKMeans                     = isTRUE(options[["mixtureStartingValuesKMeans"]]),
    mixtureStartingValuesQuantiles                  = isTRUE(options[["mixtureStartingValuesQuantiles"]]),
    mixtureStartTails                               = isTRUE(options[["mixtureStartTails"]]),
    mixtureStartingValuesSplitOfThePreviousSolution = isTRUE(options[["mixtureStartingValuesSplitOfThePreviousSolution"]]),
    mixtureStartingValuesRandom                     = isTRUE(options[["mixtureStartingValuesRandom"]]),
    mixtureStartingValuesRandomCount                = as.integer(options[["mixtureStartingValuesRandomCount"]]),
    mixtureStartMembershipProbabilities             = options[["mixtureStartMembershipProbabilities"]],
    mixtureEmIterations                             = as.integer(options[["mixtureEmIterations"]]),
    setSeed                                         = isTRUE(options[["setSeed"]]),
    seed                                            = as.integer(options[["seed"]]),
    safeToDisplay                                   = options[["safeToDisplay"]]
  )
}

#' Strip UI-only titles from a prepared `modelTerms` object before CAS keying.
.sap_strip_model_titles <- function(mt) {
  mt[["title"]] <- ""
  if (length(mt[["ancillaryEquations"]]) > 0L) {
    mt[["ancillaryEquations"]] <- lapply(mt[["ancillaryEquations"]], .sap_strip_model_titles)
  }
  mt
}

#' Granular cached fitting step for a SINGLE `(subgroup_df, distribution, components, model)` cell.
.sap_fit_cell_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  subgroup_df,
  distribution,
  components,
  model_terms_key,
  core_opts,
  previous_solution = NULL
) {
  fit <- .sap_fit_model_cell(
    dataset           = subgroup_df,
    options           = core_opts,
    distribution      = distribution,
    model_terms       = model_terms_key,
    components        = as.integer(components),
    previous_solution = previous_solution,
    silent            = TRUE
  )
  .sap_strip_fit(fit)
}

#' Granular cached simulation-draws step for `flexsurv::normboot.flexsurvreg(raw = TRUE)`.
.sap_joint_draws_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(fit, B, seed) {
  jaspNg::jasp_with_sandbox_guards({
    set.seed(as.integer(seed))
    flexsurv::normboot.flexsurvreg(fit, B = as.integer(B), raw = TRUE, transform = TRUE)
  })
}

#' Fit the full `(subgroup -> family -> components -> model)` tree by looping
#' OUTSIDE `.sap_fit_cell_step()`, restoring current UI titles after cache lookup.
.sap_fit_all_models <- function(dataset, options) {
  distributions <- .sap_get_distributions(options)
  components_vec <- .sap_components(options)
  models <- options[["modelTerms"]]

  # Build subgroup slices
  slices <- list()
  if (!.sap_has_subgroups(options) || isTRUE(options[["outputFormattingIncludeFullDatasetInSubgroupAnalysis"]])) {
    ds_full <- dataset
    attr(ds_full, "subgroup")      <- "Full dataset"
    attr(ds_full, "subgroupLabel") <- "Full dataset"
    slices[["fullDataset"]] <- list(
      key   = "fullDataset",
      label = "Full dataset",
      is_sg = FALSE,
      df    = ds_full
    )
  }
  if (.sap_has_subgroups(options)) {
    sg <- .sap_subgroup_factor(dataset, options)
    for (lv in levels(sg)) {
      sub_df <- droplevels(dataset[sg == lv, , drop = FALSE])
      attr(sub_df, "missingObservations") <- attr(dataset, "missingObservations", exact = TRUE)
      attr(sub_df, "exportRowNames")      <- attr(dataset, "exportRowNames", exact = TRUE)
      attr(sub_df, "baseRowIds")          <- attr(dataset, "baseRowIds", exact = TRUE)[sg == lv]
      attr(sub_df, "subgroup")            <- as.character(lv)
      attr(sub_df, "subgroupLabel")       <- sprintf("Subgroup: %s", lv)
      skey <- paste0("subgroup", lv)
      slices[[skey]] <- list(
        key   = skey,
        label = sprintf("Subgroup: %s", lv),
        is_sg = TRUE,
        df    = sub_df
      )
    }
  }

  tree <- list()
  for (skey in names(slices)) {
    sl <- slices[[skey]]
    sg_node <- list()
    for (dist in distributions) {
      dist_node <- list()
      for (k in components_vec) {
        k_chr <- as.character(k)
        k_prev_chr <- as.character(k - 1L)
        prev_list <- if (k > 1L && (k_prev_chr %in% names(dist_node))) dist_node[[k_prev_chr]] else NULL
        k_models <- vector("list", length(models))
        core_opts <- .sap_fit_core_options(options, dist, k)
        for (mi in seq_along(models)) {
          jaspNg::jasp_check_cancelled()
          mt <- .sap_model_terms_for_family(.sap_model_terms_for_components(models[[mi]], k), dist)
          mt_key <- .sap_strip_model_titles(mt)

          # Extract previous (k-1) lightweight solution if available for split starts
          prev_sol <- NULL
          if (k > 1L && isTRUE(options[["mixtureStartingValuesSplitOfThePreviousSolution"]]) &&
              !is.null(prev_list) && length(prev_list) >= mi && !.sap_is_try_error(prev_list[[mi]])) {
            surv_obj <- .sap_get_surv_object(core_opts, sl$df)
            prev_sol <- tryCatch(
              .sapm_extract_previous_solution(prev_list[[mi]], .sapm_family(dist), k, surv_obj),
              error = function(e) NULL
            )
          }

          fit <- .sap_fit_cell_step(
            subgroup_df       = sl$df,
            distribution      = dist,
            components        = as.integer(k),
            model_terms_key   = mt_key,
            core_opts         = core_opts,
            previous_solution = prev_sol
          )
          # Restore live UI model/subgroup titles without busting cache
          attr(fit, "modelTitle")    <- mt[["title"]]
          attr(fit, "label")         <- mt[["title"]]
          attr(fit, "modelTerms")    <- mt
          attr(fit, "subgroup")      <- attr(sl$df, "subgroup")
          attr(fit, "subgroupLabel") <- attr(sl$df, "subgroupLabel")
          attr(fit, "dataset")       <- sl$df
          k_models[[mi]] <- fit
        }
        attr(k_models, "distribution") <- dist
        attr(k_models, "components")   <- as.integer(k)
        attr(k_models, "label")        <- .sap_components_label(k)
        dist_node[[k_chr]] <- k_models
      }
      attr(dist_node, "distribution") <- dist
      attr(dist_node, "label")        <- .sap_dist_display_name(dist)
      sg_node[[dist]] <- dist_node
    }
    attr(sg_node, "label")         <- sl$label
    attr(sg_node, "dataset")       <- sl$df
    attr(sg_node, "isSubgroup")    <- sl$is_sg
    attr(sg_node, "distributions") <- distributions
    tree[[skey]] <- sg_node
  }
  tree
}

# ---- Tree Indexing, Selection & Grouping (matching Classic `.sapExtractFit`) --

.sap_fit_index <- function(tree, options) {
  comps <- as.character(.sap_components(options))
  rows <- list()
  for (sg in names(tree)) {
    for (fam in names(tree[[sg]])) {
      for (k in comps) {
        if (is.null(tree[[sg]][[fam]][[k]])) next
        for (mi in seq_along(tree[[sg]][[fam]][[k]])) {
          fit <- tree[[sg]][[fam]][[k]][[mi]]
          is_err <- .sap_is_try_error(fit)
          rows[[length(rows) + 1L]] <- data.frame(
            subgroup      = sg,
            subgroupLabel = attr(tree[[sg]], "label"),
            family        = fam,
            distribution  = attr(fit, "distribution"),
            components    = as.integer(k),
            model         = mi,
            modelId       = attr(fit, "modelId"),
            aic           = if (is_err) NA_real_ else stats::AIC(fit),
            bic           = if (is_err) NA_real_ else stats::BIC(fit),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  if (length(rows) == 0L) return(data.frame())
  idx <- do.call(rbind, rows)
  idx[["row"]] <- seq_len(nrow(idx))
  if (.sap_has_subgroups(options) && !isTRUE(options[["outputFormattingIncludeFullDatasetInSubgroupAnalysis"]])) {
    idx <- idx[idx[["subgroup"]] != "fullDataset", , drop = FALSE]
  }
  idx
}

.sap_select_index <- function(index, options, type) {
  if (nrow(index) == 0L) return(index)
  axes <- list(
    list(col = "family",     multi = .sap_multiple_families(options),   sel = .sap_family_selection(options)),
    list(col = "components", multi = .sap_multiple_components(options), sel = .sap_component_selection(options)),
    list(col = "modelId",    multi = .sap_multiple_models(options) && !identical(type, "byDistribution"), sel = options[["interpretModel"]])
  )
  groups <- split(index, factor(index[["subgroup"]], levels = unique(index[["subgroup"]])))
  for (ax in axes) {
    if (!isTRUE(ax[["multi"]])) next
    if (identical(ax[["sel"]], "all")) {
      groups <- do.call(c, lapply(unname(groups), function(g) {
        unname(split(g, factor(g[[ax[["col"]]]], levels = unique(g[[ax[["col"]]]]))))
      }))
    } else if (ax[["sel"]] %in% c("bestAic", "bestBic")) {
      crit <- .sap_selection_criterion(ax[["sel"]])
      groups <- lapply(groups, function(g) {
        best <- which.min(g[[crit]])
        if (length(best) == 0L) return(g)
        g[g[[ax[["col"]]]] == g[[ax[["col"]]]][best], , drop = FALSE]
      })
    } else {
      groups <- lapply(groups, function(g) g[g[[ax[["col"]]]] == ax[["sel"]], , drop = FALSE])
    }
  }
  sel_rows <- unlist(lapply(groups, function(g) g[["row"]]), use.names = FALSE)
  index[index[["row"]] %in% sel_rows, , drop = FALSE]
}

.sap_group_index <- function(index, options) {
  if (nrow(index) == 0L) return(list())
  mm <- .sap_multiple_models(options)
  mf <- .sap_multiple_families(options)
  mc <- .sap_multiple_components(options)

  if (!mm && !mf && !mc) {
    index[["groupLabel"]] <- NA_character_
    index[["fitName"]]    <- index[["subgroup"]]
    return(list(index))
  }

  split_f <- mm && mf && !isTRUE(options[["outputFormattingCompareModelsAcrossDistributions"]])
  split_c <- mm && mc && !isTRUE(options[["outputFormattingCompareModelsAcrossComponents"]])
  span_f  <- mf && !split_f
  span_c  <- mc && !split_c

  lbl_parts <- list()
  if (.sap_has_subgroups(options) || (!split_f && !split_c)) lbl_parts[["sg"]] <- index[["subgroupLabel"]]
  if (split_f) lbl_parts[["fam"]] <- index[["distribution"]]
  if (split_c) lbl_parts[["cmp"]] <- .sap_components_label(index[["components"]])

  index[["groupLabel"]] <- do.call(paste, c(unname(lbl_parts), sep = " | "))
  index[["fitName"]] <- if (span_f || span_c) {
    paste0(
      if (span_f) index[["family"]] else "",
      if (span_c) paste0("components", index[["components"]]) else "",
      if (mm) index[["model"]] else ""
    )
  } else {
    NA_character_
  }
  gkey <- paste(index[["subgroup"]], if (split_f) index[["family"]] else "", if (split_c) index[["components"]] else "", sep = "|")
  unname(split(index, factor(gkey, levels = unique(gkey))))
}

.sap_group_index_models <- function(index, options, output) {
  if (nrow(index) == 0L) return(list())
  mm <- .sap_multiple_models(options)
  split_sg <- !.sap_merge_plots_across_subgroups(options, output)
  merge_sel_m <- !split_sg && .sap_best_model_selection(options)
  split_f <- .sap_multiple_families(options) && identical(.sap_family_selection(options), "all") && !.sap_merge_plots_across_families(options, output)
  split_c <- .sap_multiple_components(options) && identical(.sap_component_selection(options), "all") && !.sap_merge_plots_across_components(options, output)
  span_c <- .sap_multiple_components(options) && !split_c

  lbl_parts <- list()
  if (.sap_has_subgroups(options) && split_sg) lbl_parts[["sg"]] <- index[["subgroupLabel"]]
  if (split_f) lbl_parts[["fam"]] <- index[["distribution"]]
  if (split_c) lbl_parts[["cmp"]] <- .sap_components_label(index[["components"]])
  if (mm && !merge_sel_m) {
    lbl_parts[["mod"]] <- vapply(options[["modelTerms"]][index[["model"]]], function(x) x[["title"]], character(1L))
  }

  index[["groupLabel"]] <- if (length(lbl_parts) > 0L) do.call(paste, c(unname(lbl_parts), sep = " | ")) else ""
  index[["fitName"]] <- paste0(
    if (!split_sg) paste0(index[["subgroup"]], "|") else "",
    index[["family"]],
    if (span_c) paste0("components", index[["components"]]) else ""
  )
  gkey <- paste(
    if (split_sg) index[["subgroup"]] else "",
    if (merge_sel_m) rep("", nrow(index)) else index[["model"]],
    if (split_f) index[["family"]] else "",
    if (split_c) index[["components"]] else "",
    sep = "|"
  )
  unname(split(index, factor(gkey, levels = unique(gkey))))
}

.sap_index_fits <- function(tree, index) {
  fits <- lapply(seq_len(nrow(index)), function(i) {
    tree[[index[["subgroup"]][i]]][[index[["family"]][i]]][[as.character(index[["components"]][i])]][[index[["model"]][i]]]
  })
  if (nrow(index) > 0L && !anyNA(index[["fitName"]])) names(fits) <- index[["fitName"]]
  if (nrow(index) > 0L && !is.na(index[["groupLabel"]][1L])) attr(fits, "label") <- index[["groupLabel"]][1L]
  fits
}

.sap_extract_fits <- function(tree, options, type = "all", output = NULL) {
  idx <- .sap_fit_index(tree, options)
  if (nrow(idx) == 0L) return(list())
  if (type %in% c("selected", "byDistribution", "byModel")) {
    idx <- .sap_select_index(idx, options, type)
  }
  groups <- if (identical(type, "byModel")) {
    .sap_group_index_models(idx, options, output)
  } else {
    .sap_group_index(idx, options)
  }
  lapply(groups, .sap_index_fits, tree = tree)
}

.sap_flatten_fits <- function(fit_groups, options) {
  out <- list()
  mm <- .sap_multiple_models(options)
  mf <- .sap_multiple_families(options)
  mc <- .sap_multiple_components(options)
  for (i in seq_along(fit_groups)) {
    for (j in seq_along(fit_groups[[i]])) {
      m <- fit_groups[[i]][[j]]
      lbl_parts <- c(
        if (.sap_has_subgroups(options)) attr(m, "subgroupLabel"),
        if (mf) paste0(attr(m, "distribution"), " distribution"),
        if (mc) .sap_components_label(attr(m, "components")),
        if (mm) attr(m, "modelTitle")
      )
      attr(m, "label") <- paste(lbl_parts, collapse = " | ")
      out[[length(out) + 1L]] <- m
    }
  }
  out
}

.sap_nest_fits <- function(flat_fits) {
  lapply(seq_along(flat_fits), function(i) {
    el <- flat_fits[i]
    attr(el, "label") <- attr(flat_fits[[i]], "label")
    el
  })
}
