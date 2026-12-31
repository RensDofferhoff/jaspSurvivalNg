# Comprehensive Layers 0-3 Verification Suite for `jaspSurvivalNg` — Part 1
# Scoped strictly to the 3 Part 1 analyses (`NonParametricSurvivalAnalysis`,
# `SemiParametricSurvivalAnalysis`, `RecurrentEventAnalysis`) so Part 2 (`B7-3b`)
# can append its own tests without modifying or breaking Part 1 tests.

# ---- Shared Test Fixtures & Helpers -----------------------------------------

.surv_leukemia_df <- function() {
  p <- testthat::test_path("fixtures", "Leukemia.csv")
  df <- utils::read.csv(p, stringsAsFactors = FALSE)
  df$status <- factor(as.character(df$status), levels = c("0", "1"))
  # Intentionally non-alphabetical level order to verify factor order preservation
  df$x <- factor(df$x, levels = c("Nonmaintained", "Maintained"))
  df
}

.surv_cox_rich_df <- function() {
  set.seed(42L)
  n <- 48L
  grp <- factor(rep(c("Control", "LowDose", "HighDose"), each = 16L),
                levels = c("Control", "LowDose", "HighDose"))
  strata_v <- factor(rep(c("Center B", "Center A"), length.out = n),
                     levels = c("Center B", "Center A"))
  cl_v <- factor(paste0("Cl", rep(1:12, each = 4L)), levels = paste0("Cl", 1:12))
  age <- round(stats::rnorm(n, mean = 55, sd = 10), 2)
  biomarker <- round(stats::rnorm(n, mean = 0, sd = 1), 3)
  lin <- 0.04 * (age - 55) + 0.5 * (grp == "LowDose") - 0.6 * (grp == "HighDose") + 0.35 * biomarker
  t_raw <- round(stats::rexp(n, rate = 0.05 * exp(lin)) + 0.5, 2)
  c_raw <- round(stats::rexp(n, rate = 0.025) + 1.0, 2)
  time <- pmin(t_raw, c_raw)
  ev <- as.integer(t_raw <= c_raw)
  if (sum(ev) < 15L) ev[seq_len(15L)] <- 1L
  data.frame(
    time      = time,
    status    = factor(as.character(ev), levels = c("0", "1")),
    grp       = grp,
    strata    = strata_v,
    cluster   = cl_v,
    age       = age,
    biomarker = biomarker,
    weight    = rep(c(1L, 2L), length.out = n),
    offset    = round(stats::rnorm(n, 0, 0.15), 3),
    stringsAsFactors = FALSE
  )
}

.surv_counting_df <- function() {
  data.frame(
    tstart = c(0, 5, 0, 8, 0, 4, 0, 6, 0, 3, 0, 7, 0, 5, 0, 9),
    tstop  = c(5, 14, 8, 19, 4, 12, 6, 15, 3, 11, 7, 21, 5, 13, 9, 25),
    event  = factor(c("0", "1", "0", "1", "0", "1", "0", "1", "0", "1", "0", "1", "0", "0", "0", "1"),
                    levels = c("0", "1")),
    treat  = factor(c("No", "Yes", "No", "Yes", "No", "No", "No", "Yes",
                      "No", "Yes", "No", "No", "No", "Yes", "No", "Yes"),
                    levels = c("No", "Yes")),
    score  = c(1.2, 2.1, 0.8, 1.9, 1.5, 1.6, 2.3, 3.0, 0.5, 1.1, 1.8, 2.0, 1.0, 2.4, 0.9, 1.7),
    stringsAsFactors = FALSE
  )
}

.surv_recurrent_df <- function() {
  t_a <- seq(10, 160, by = 10)
  c_a <- c(6, 7, 8, 8, 8, 8, 9, 8, 4, 3, 4, 3, 3, 3, 3, 3)
  t_b <- c(50, 120, 210, 330, 480, 650)
  c_b <- c(4, 5, 4, 5, 4, 3)
  data.frame(
    time   = c(t_a, t_b),
    counts = c(c_a, c_b),
    # Non-alphabetical subgroup factor order to verify preservation
    system = factor(c(rep("System Beta", length(t_a)), rep("System Alpha", length(t_b))),
                    levels = c("System Beta", "System Alpha")),
    unit   = c(rep(c("U1", "U2"), length.out = length(t_a)), rep(c("U3", "U4"), length.out = length(t_b))),
    stringsAsFactors = FALSE
  )
}

.qml_wrap <- function(val, types = "scale") {
  list(types = as.list(types), value = val)
}

# Global collector of emitted Vega-Lite v6 specs across tests for strict Node compilation
.vl6_collector <- new.env(parent = emptyenv())
.vl6_collector$items <- list()

.record_doc_plots <- function(doc, analysis_name, expect_legend_ids = character(0)) {
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        .vl6_collector$items[[length(.vl6_collector$items) + 1L]] <- list(
          analysis      = analysis_name,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = (n$id %in% expect_legend_ids)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  if (is.list(doc) && is.list(doc$nodes)) walk(doc$nodes)
}

.find_node_by_id <- function(doc, target_id) {
  hit <- NULL
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$id, target_id)) {
        hit <<- n
        return(invisible(NULL))
      }
      if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
        if (!is.null(hit)) return(invisible(NULL))
      }
    }
  }
  walk(doc$nodes)
  hit
}

.find_vl6_node_modules <- function() {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    pnpm_dir <- file.path(cur, "web", "node_modules", ".pnpm")
    if (dir.exists(pnpm_dir)) {
      hits <- list.dirs(pnpm_dir, full.names = TRUE, recursive = FALSE)
      vl6 <- hits[grepl("^vega-lite@6\\.", basename(hits))]
      if (length(vl6) > 0L) {
        cand <- file.path(vl6[1L], "node_modules")
        if (dir.exists(file.path(cand, "vega-lite")) && dir.exists(file.path(cand, "vega"))) {
          return(cand)
        }
      }
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.compile_vl6_specs <- function(plot_entries) {
  node_mods <- .find_vl6_node_modules()
  testthat::skip_if(is.null(node_mods), "web/node_modules vega-lite@6 not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node executable not found")

  tmp_in <- tempfile("surv_vl6_", fileext = ".jsonl")
  tmp_js <- tempfile("surv_vl6_", fileext = ".mjs")
  on.exit(unlink(c(tmp_in, tmp_js)), add = TRUE)
  lines <- vapply(plot_entries, function(it) jaspNg::jasp_to_json(it), character(1L))
  writeLines(lines, tmp_in, useBytes = TRUE)

  vl_entry <- file.path(node_mods, "vega-lite", "build", "index.js")
  vg_entry <- file.path(node_mods, "vega", "build", "vega.module.js")

  js_script <- paste(
    'import fs from "fs";',
    'import { pathToFileURL } from "url";',
    'const vl = await import(pathToFileURL(process.argv[2]).href);',
    'const vega = await import(pathToFileURL(process.argv[3]).href);',
    'const lines = fs.readFileSync(process.argv[4], "utf8").trim().split(/\\r?\\n/).filter(Boolean);',
    'let errs = 0, warns = 0, seen = new Set(), checked = 0, legendCount = 0, missingLegends = 0;',
    'const messages = [];',
    'for (const line of lines) {',
    '  const it = JSON.parse(line);',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig);',
    '  checked++;',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; messages.push("WARN " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; messages.push("ERR  " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    const countLegends = (node) => {',
    '      if (!node || typeof node !== "object") return 0;',
    '      let c = Array.isArray(node.legends) ? node.legends.length : 0;',
    '      if (Array.isArray(node.marks)) {',
    '        for (const m of node.marks) c += countLegends(m);',
    '      }',
    '      return c;',
    '    };',
    '    const nLeg = countLegends(compiled.spec);',
    '    if (nLeg > 0) legendCount++;',
    '    if (it.expect_legend && nLeg < 1) {',
    '      missingLegends++;',
    '      messages.push("LEGEND " + it.analysis + " " + it.id + ": expected legends.length >= 1, got " + nLeg);',
    '    }',
    '  } catch (e) {',
    '    errs++;',
    '    messages.push("EXC  " + it.analysis + " " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ vlVersion: vl.version, checked, total: lines.length, errs, warns, legendCount, missingLegends, messages }));',
    sep = "\n"
  )
  writeLines(js_script, tmp_js, useBytes = TRUE)

  out <- system2(node_bin, args = c(shQuote(tmp_js), shQuote(vl_entry), shQuote(vg_entry), shQuote(tmp_in)),
                 stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("Node VL6 check failed: ", paste(out, collapse = "\n"), call. = FALSE)
  }
  jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = TRUE)
}

# =============================================================================
# LAYER 0: Static Manifest, QML Options, Component Audit & Hygiene
# =============================================================================

testthat::test_that("Layer 0: jasp_check + nested QML audit + hygiene pass with 0 warnings", {
  mod <- jaspSurvivalNg::MODULE
  pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)

  # 1. Strict jasp_check
  warns <- jaspNg::jasp_check(mod, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  # 2. Manifest schema check (Part 1 analyses present)
  manifest <- jsonlite::fromJSON(file.path(pkg_dir, "inst", "jasp-module.json"), simplifyVector = FALSE)
  testthat::expect_identical(manifest$protocol_version, 2L)
  testthat::expect_identical(manifest$runner, "r-ng")
  testthat::expect_identical(manifest$runtime, "r-ng")
  testthat::expect_identical(manifest$name, "jaspSurvivalNg")
  testthat::expect_identical(manifest$package, "jaspSurvivalNg")
  part1 <- c("NonParametricSurvivalAnalysis", "SemiParametricSurvivalAnalysis", "RecurrentEventAnalysis")
  testthat::expect_true(all(part1 %in% unlist(manifest$analyses)))

  # 3. Recursive qml_components check for the 3 Part 1 analyses
  qml_dir  <- file.path(pkg_dir, "inst", "qml")
  comp_dir <- file.path(qml_dir, "qml_components")
  comp_warns <- character(0)
  for (aname in part1) {
    spec <- attr(mod$analyses[[aname]], "jasp_analysis")
    acc  <- jaspNg::options_accepted_names(spec$options)
    qtxt <- paste(readLines(file.path(qml_dir, paste0(aname, ".qml")), warn = FALSE), collapse = "\n")
    seen <- character(0)
    queue <- sub("^SA\\.", "", unique(regmatches(qtxt, gregexpr("SA\\.[A-Za-z0-9_]+", qtxt))[[1L]]))
    while (length(queue) > 0L) {
      cn <- queue[1L]; queue <- queue[-1L]
      if (cn %in% seen) next
      seen <- c(seen, cn)
      cf <- file.path(comp_dir, paste0(cn, ".qml"))
      if (!file.exists(cf)) next
      ctxt <- paste(readLines(cf, warn = FALSE), collapse = "\n")
      for (cand in sub("\\.qml$", "", list.files(comp_dir, pattern = "\\.qml$"))) {
        if (grepl(paste0("\\b", cand, "\\s*\\{"), ctxt) && !(cand %in% seen)) queue <- c(queue, cand)
      }
      cclean <- gsub("(?s)/\\*.*?\\*/", "", ctxt, perl = TRUE)
      lines <- strsplit(cclean, "\n", fixed = TRUE)[[1L]]
      lines <- lines[!grepl("^\\s*//", lines)]
      cclean <- paste(lines, collapse = "\n")
      cclean <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", cclean, perl = TRUE)
      hits <- regmatches(cclean, gregexpr('\\bname\\s*:\\s*"([^"]+)"', cclean, perl = TRUE))[[1L]]
      nms <- unique(sub('^.*name\\s*:\\s*"([^"]+)".*$', "\\1", hits, perl = TRUE))
      unk <- sort(setdiff(nms, acc))
      if (length(unk) > 0L) {
        comp_warns <- c(comp_warns, sprintf("%s -> %s.qml: %s", aname, cn, paste(unk, collapse = ", ")))
      }
    }
  }
  testthat::expect_identical(comp_warns, character(0))

  # 4. Zero active FileSelector controls anywhere in inst/qml/, and verify ParametricPredictions replacement
  qml_files <- list.files(qml_dir, pattern = "\\.qml$", recursive = TRUE, full.names = TRUE)
  active_fs <- character(0)
  for (qf in qml_files) {
    txt <- paste(readLines(qf, warn = FALSE), collapse = "\n")
    no_blk <- gsub("(?s)/\\*.*?\\*/", "", txt, perl = TRUE)
    lines <- strsplit(no_blk, "\n", fixed = TRUE)[[1L]]
    lines <- lines[!grepl("^\\s*//", lines)]
    if (any(grepl("\\bFileSelector\\b", lines))) active_fs <- c(active_fs, basename(qf))
  }
  testthat::expect_identical(active_fs, character(0))
  pp_txt <- paste(readLines(file.path(comp_dir, "ParametricPredictions.qml"), warn = FALSE), collapse = "\n")
  testthat::expect_true(grepl("Secondary dataset", pp_txt, fixed = TRUE))
  testthat::expect_true(grepl("predictionData", pp_txt, fixed = TRUE))

  # 5. Zero forbidden dependencies in DESCRIPTION or R/, and zero host disk I/O in R/
  forbidden <- c("jaspBase", "jaspGraphs", "ggplot2", "svglite", "gridExtra", "patchwork",
                 "ggsci", "ggsurvfit", "flexplot", "scales", "jaspResults", "jaspDescriptives", "jaspbayes-rs")
  desc_txt <- paste(readLines(file.path(pkg_dir, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  for (fb in forbidden) {
    testthat::expect_false(grepl(paste0("\\b", fb, "\\b"), desc_txt), info = paste("DESCRIPTION forbidden:", fb))
  }
  r_files <- list.files(file.path(pkg_dir, "R"), pattern = "\\.R$", full.names = TRUE)
  for (rf in r_files) {
    rtxt <- paste(readLines(rf, warn = FALSE), collapse = "\n")
    for (fb in forbidden) {
      testthat::expect_false(grepl(paste0("\\b", fb, "\\s*::|library\\s*\\(\\s*\"?", fb), rtxt),
                             info = paste(basename(rf), "forbidden:", fb))
    }
    testthat::expect_false(grepl("\\b(read\\.csv|write\\.csv|write\\.table|saveRDS|readRDS)\\s*\\(", rtxt),
                           info = paste(basename(rf), "host disk I/O"))
  }
})

# =============================================================================
# LAYER 1: Statistical Parity vs Direct CRAN `survival` and `ReliaGrowR`
# =============================================================================

testthat::test_that("Layer 1: NonParametricSurvivalAnalysis matches survival::survfit & survdiff", {
  df <- .surv_leukemia_df()
  res <- jaspNg::jasp_test_run(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent                    = "time",
      eventStatus                    = "status",
      eventIndicator                 = "1",
      strata                         = list("x"),
      censoringSummary               = TRUE,
      testsLogRank                   = TRUE,
      testsPetoAndPeto               = TRUE,
      testsFlemmingHarrington        = TRUE,
      testsFlemmingHarringtonRho     = 0.5,
      lifeTable                      = TRUE,
      lifeTableStepsType             = "default",
      plot                           = TRUE,
      plotType                       = "survival",
      plotCi                         = TRUE,
      plotAddQuantile                = TRUE,
      plotAddQuantileValue           = 0.5,
      plotRiskTable                  = TRUE,
      plotRiskTableNumberAtRisk      = TRUE,
      plotRiskTableCumulativeNumberOfObservedEvents = TRUE,
      plotRiskTableCumulativeNumberOfCensoredObservations = TRUE,
      plotLegend                     = "right"
    )
  )
  jaspNg::expect_valid_document(res$document)
  .record_doc_plots(res$document, "NonParametricSurvivalAnalysis", expect_legend_ids = c("survival_plot"))

  # Direct CRAN oracle
  fit_ref <- survival::survfit(survival::Surv(time, as.character(status) == "1") ~ x, data = df, type = "kaplan-meier")
  ref_tab <- summary(fit_ref)$table

  # Verify exact non-alphabetical level preservation: Nonmaintained first, Maintained second!
  km_rows <- res$table("summary_table")$rows
  testthat::expect_length(km_rows, 2L)
  testthat::expect_identical(km_rows[[1L]]$strata, "x=Nonmaintained")
  testthat::expect_identical(km_rows[[2L]]$strata, "x=Maintained")

  for (i in 1:2) {
    testthat::expect_equal(km_rows[[i]]$n,                as.integer(ref_tab[i, "records"]))
    testthat::expect_equal(km_rows[[i]]$events,           as.integer(ref_tab[i, "events"]))
    testthat::expect_equal(km_rows[[i]]$restrictedMean,   as.numeric(ref_tab[i, "rmean"]), tolerance = 1e-10)
    testthat::expect_equal(km_rows[[i]]$restrictedMeanSe, as.numeric(ref_tab[i, "se(rmean)"]), tolerance = 1e-10)
    testthat::expect_equal(km_rows[[i]]$median,           as.numeric(ref_tab[i, "median"]), tolerance = 1e-10)
    testthat::expect_equal(km_rows[[i]]$lowerCI,          as.numeric(ref_tab[i, "0.95LCL"]), tolerance = 1e-10)
  }

  # Censoring summary parity
  cens_rows <- res$table("censoring_summary")$rows
  testthat::expect_equal(cens_rows[[1L]]$count, 18L)
  testthat::expect_equal(cens_rows[[2L]]$count, 5L)

  # Log-rank, Peto-Peto, Fleming-Harrington parity
  t_rows <- res$table("tests_table")$rows
  testthat::expect_length(t_rows, 3L)
  rhos <- c(0, 1, 0.5)
  for (k in seq_along(rhos)) {
    sd_ref <- survival::survdiff(survival::Surv(time, as.character(status) == "1") ~ x, data = df, rho = rhos[k])
    testthat::expect_equal(t_rows[[k]]$chiSqr, as.numeric(sd_ref$chisq), tolerance = 1e-10)
    testthat::expect_equal(t_rows[[k]]$df, 1L)
    testthat::expect_equal(t_rows[[k]]$p, as.numeric(sd_ref$pvalue), tolerance = 1e-10)
  }

  # Life table section parity
  lt_sec <- .find_node_by_id(res$document, "life_table_section")
  testthat::expect_false(is.null(lt_sec))
  testthat::expect_length(lt_sec$children, 2L)
  testthat::expect_identical(lt_sec$children[[1L]]$title, "x=Nonmaintained")
  s_ref <- summary(fit_ref)
  idx1 <- which(as.character(s_ref$strata) == "x=Nonmaintained")
  testthat::expect_equal(lt_sec$children[[1L]]$rows[[1L]]$survival, s_ref$surv[idx1[1L]], tolerance = 1e-10)

  # Additional plot modes (risk, cumulativeHazard, complementaryLogLog) + single-line risk table + weights + quantiles life table
  df_w <- df
  df_w$w <- rep(c(1L, 2L), length.out = nrow(df_w))
  for (pt in c("risk", "cumulativeHazard", "complementaryLogLog")) {
    r_pt <- jaspNg::jasp_test_run(
      jaspSurvivalNg::NonParametricSurvivalAnalysis,
      data    = df_w,
      options = list(
        timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
        strata = list("x"), weights = "w",
        lifeTable = TRUE, lifeTableStepsType = "quantiles", lifeTableStepsNumber = 5L,
        plot = TRUE, plotType = pt, plotCi = TRUE, plotAddQuantile = TRUE,
        plotRiskTable = (pt == "risk"), plotRiskTableAsASingleLine = TRUE,
        plotLegend = "bottom"
      )
    )
    jaspNg::expect_valid_document(r_pt$document)
    .record_doc_plots(r_pt$document, "NonParametricSurvivalAnalysis", expect_legend_ids = c("survival_plot"))
  }

  # Unstratified Fleming-Harrington (Nelson-Aalen) + fixedSize life table
  r_fh <- jaspNg::jasp_test_run(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      estimator = "fleming-harrington",
      lifeTable = TRUE, lifeTableStepsType = "fixedSize",
      lifeTableStepsFrom = 0, lifeTableStepsSize = 20, lifeTableStepsTo = 60,
      plot = TRUE, plotType = "cumulativeHazard"
    )
  )
  jaspNg::expect_valid_document(r_fh$document)
  .record_doc_plots(r_fh$document, "NonParametricSurvivalAnalysis")
  ref_fh <- survival::survfit(survival::Surv(time, as.character(status) == "1") ~ 1, data = df, type = "fleming-harrington")
  testthat::expect_equal(r_fh$table("summary_table")$rows[[1L]]$restrictedMean,
                         as.numeric(summary(ref_fh)$table[["rmean"]]), tolerance = 1e-10)
})

testthat::test_that("Layer 1: SemiParametricSurvivalAnalysis matches survival::coxph & cox.zph across modes", {
  df <- .surv_cox_rich_df()

  # 1. Right-censored Cox with strata, weights, offset, ties (efron/breslow/exact), nuisance H0, VS-MPR, PH test & plots, residuals & exports
  for (tie_m in c("efron", "breslow", "exact")) {
    r_cox <- jaspNg::jasp_test_run(
      jaspSurvivalNg::SemiParametricSurvivalAnalysis,
      data    = df,
      options = list(
        timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
        covariates = list("age", "biomarker"), factors = list("grp"),
        strata = if (tie_m == "efron") list("strata") else list(),
        weights = if (tie_m == "breslow") "weight" else "",
        offset = if (tie_m == "efron") "offset" else "",
        method = tie_m,
        censoringSummary = TRUE,
        modelFit = TRUE,
        testsLikelihoodRatio = TRUE, testsWald = TRUE, testsScore = TRUE,
        coefficientEstimate = TRUE, vovkSellke = TRUE,
        coefficientHazardRatioEstimates = TRUE,
        coefficientsConfidenceIntervals = TRUE, coefficientsConfidenceIntervalsLevel = 0.95,
        modelTerms = list(
          list(components = list("age"), isNuisance = TRUE),
          list(components = list("biomarker"), isNuisance = FALSE),
          list(components = list("grp"), isNuisance = FALSE)
        ),
        plot = (tie_m == "efron"), plotType = "survival", plotRiskTable = (tie_m == "efron"), plotLegend = "right",
        proportionalHazardsTable = (tie_m != "exact"),
        proportionalHazardsPlot  = (tie_m == "efron"),
        proportionalHazardsTransformation = "km",
        residualPlotResidualVsTime       = (tie_m == "efron"),
        residualPlotResidualVsPredictors = (tie_m == "efron"),
        residualPlotResidualVsPredicted  = (tie_m == "efron"),
        residualPlotResidualHistogram    = (tie_m == "efron"),
        residualPlotResidualType         = "martingale",
        exportColumnPrefix               = if (tie_m == "efron") "Cox" else "",
        exportResidualsMartingale        = (tie_m == "efron"),
        exportResidualsDeviance          = (tie_m == "efron"),
        exportResidualsCoxSnell          = (tie_m == "efron"),
        exportFittedValuesRelativeRisk   = (tie_m == "efron"),
        exportFittedValuesLinearPredictor = (tie_m == "efron")
      )
    )
    jaspNg::expect_valid_document(r_cox$document)
    if (tie_m == "efron") {
      .record_doc_plots(r_cox$document, "SemiParametricSurvivalAnalysis", expect_legend_ids = c("survival_plot"))
    }

    # Direct CRAN coxph parity
    ev_bool <- as.character(df$status) == "1"
    df_ref <- df; df_ref$ev <- ev_bool; df_ref$w_num <- as.numeric(df$weight)
    if (tie_m == "efron") {
      fm_ref <- stats::as.formula("Surv(time, ev) ~ age + biomarker + grp + strata(strata) + offset(offset)",
                                  env = asNamespace("survival"))
      fit_ref <- survival::coxph(fm_ref, data = df_ref, method = "efron", x = TRUE, y = TRUE, model = TRUE)
    } else if (tie_m == "breslow") {
      fm_ref <- stats::as.formula("Surv(time, ev) ~ age + biomarker + grp", env = asNamespace("survival"))
      fit_ref <- survival::coxph(fm_ref, data = df_ref, weights = w_num, method = "breslow", x = TRUE, y = TRUE, model = TRUE)
    } else {
      fm_ref <- stats::as.formula("Surv(time, ev) ~ age + biomarker + grp", env = asNamespace("survival"))
      fit_ref <- survival::coxph(fm_ref, data = df_ref, method = "exact", x = TRUE, y = TRUE, model = TRUE)
    }

    sum_rows <- r_cox$table("summary_table")$rows
    testthat::expect_equal(sum_rows[[2L]]$loglik, as.numeric(stats::logLik(fit_ref)), tolerance = 1e-9)
    testthat::expect_equal(sum_rows[[2L]]$aic,    stats::AIC(fit_ref), tolerance = 1e-9)
    testthat::expect_equal(sum_rows[[2L]]$bic,    stats::BIC(fit_ref), tolerance = 1e-9)

    est_rows <- r_cox$table("estimates_table")$rows
    # H0 has 1 row (age nuisance), H1 has 4 rows (age, biomarker, grp LowDose, grp HighDose)
    h1_rows <- est_rows[(length(est_rows) - length(stats::coef(fit_ref)) + 1L):length(est_rows)]
    ref_coefs <- summary(fit_ref)$coefficients
    for (k in seq_along(stats::coef(fit_ref))) {
      testthat::expect_equal(h1_rows[[k]]$est,  as.numeric(ref_coefs[k, "coef"]), tolerance = 1e-9)
      testthat::expect_equal(h1_rows[[k]]$se,   as.numeric(ref_coefs[k, "se(coef)"]), tolerance = 1e-9)
      testthat::expect_equal(h1_rows[[k]]$pval, as.numeric(ref_coefs[k, "Pr(>|z|)"]), tolerance = 1e-9)
      testthat::expect_equal(h1_rows[[k]]$vsmpr, as.numeric(jaspStatsNg::js_vovk_sellke_mpr(ref_coefs[k, "Pr(>|z|)"])), tolerance = 1e-9)
    }

    if (tie_m == "efron") {
      # Verify cox.zph parity
      zph_ref <- survival::cox.zph(fit_ref, transform = "km", terms = FALSE)
      ph_rows <- r_cox$table("proportional_hazards_table")$rows
      testthat::expect_equal(ph_rows[[nrow(zph_ref$table)]]$chisq, as.numeric(zph_ref$table["GLOBAL", "chisq"]), tolerance = 1e-9)
      testthat::expect_equal(ph_rows[[nrow(zph_ref$table)]]$p,     as.numeric(zph_ref$table["GLOBAL", "p"]), tolerance = 1e-9)

      # Verify all 5 output_column exports match survival residuals/predict to 1e-9
      out_cols <- r_cox$data_outputs$columns
      testthat::expect_length(out_cols, 5L)
      mart_ref <- as.numeric(stats::residuals(fit_ref, type = "martingale"))
      dev_ref  <- as.numeric(stats::residuals(fit_ref, type = "deviance"))
      cs_ref   <- as.numeric(fit_ref$y[, ncol(fit_ref$y)]) - mart_ref
      rr_ref   <- as.numeric(stats::predict(fit_ref, type = "risk"))
      lp_ref   <- as.numeric(stats::predict(fit_ref, type = "lp"))
      testthat::expect_identical(r_cox$output_column_descriptor("martingale_residual")$display_name, "Cox: Martingale residual")
      testthat::expect_equal(as.numeric(r_cox$output_column("martingale_residual")), mart_ref, tolerance = 1e-9)
      testthat::expect_equal(as.numeric(r_cox$output_column("deviance_residual")), dev_ref, tolerance = 1e-9)
      testthat::expect_equal(as.numeric(r_cox$output_column("cox_snell_residual")), cs_ref, tolerance = 1e-9)
      testthat::expect_equal(as.numeric(r_cox$output_column("fitted_relative_risk")), rr_ref, tolerance = 1e-9)
      testthat::expect_equal(as.numeric(r_cox$output_column("fitted_linear_predictor")), lp_ref, tolerance = 1e-9)
    }
  }

  # 2. Cluster robust SE + scaled Schoenfeld residual vs predictors
  r_cl <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      covariates = list("age"), cluster = "cluster",
      testsWald = TRUE,
      residualPlotResidualVsPredictors = TRUE, residualPlotResidualType = "scaledSchoenfeld"
    )
  )
  jaspNg::expect_valid_document(r_cl$document)
  .record_doc_plots(r_cl$document, "SemiParametricSurvivalAnalysis")
  fit_cl_ref <- survival::coxph(survival::Surv(time, as.character(status) == "1") ~ age, data = df, cluster = cluster)
  testthat::expect_equal(r_cl$table("estimates_table")$rows[[1L]]$rse,
                         as.numeric(summary(fit_cl_ref)$coefficients[1L, "robust se"]), tolerance = 1e-9)
  testthat::expect_identical(r_cl$table("tests_table")$rows[[1L]]$test, "Robust Wald")

  # 3. Gamma frailty model
  r_fr <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      covariates = list("age"), frailty = "cluster",
      frailtyDistribution = "gamma", frailtyMethod = "em",
      testsLikelihoodRatio = TRUE,
      coefficientHazardRatioEstimates = TRUE,
      coefficientHazardRatioEstimatesIncludeFrailty = TRUE
    )
  )
  jaspNg::expect_valid_document(r_fr$document)
  fm_fr_ref <- stats::as.formula("Surv(time, as.character(status) == '1') ~ age + frailty(cluster, distribution = 'gamma', method = 'em')",
                                 env = asNamespace("survival"))
  fit_fr_ref <- survival::coxph(fm_fr_ref, data = df)
  testthat::expect_equal(r_fr$table("estimates_table")$rows[[1L]]$est,
                         as.numeric(stats::coef(fit_fr_ref)[["age"]]), tolerance = 1e-8)
  testthat::expect_true(is.finite(r_fr$table("frailty_table")$rows[[1L]]$variance))

  # 3b. Gaussian REML frailty + fixed frailty waiting guard + NA row-aligned output_column check
  r_fr_g <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      covariates = list("age"), frailty = "cluster",
      frailtyDistribution = "gaussian", frailtyMethod = "reml"
    )
  )
  jaspNg::expect_valid_document(r_fr_g$document)
  testthat::expect_true(is.finite(r_fr_g$table("frailty_table")$rows[[1L]]$variance))

  r_fr_wait <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      covariates = list("age"), frailty = "cluster",
      frailtyDistribution = "gamma", frailtyMethod = "fixed", frailtyMethodFixed = "theta", frailtyMethodFixedTheta = 0
    )
  )
  jaspNg::expect_valid_document(r_fr_wait$document)
  testthat::expect_length(r_fr_wait$table("summary_table")$rows, 0L)

  df_na <- df
  df_na$age[c(2L, 7L)] <- NA_real_
  r_na <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df_na,
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      covariates = list("age"),
      exportResidualsMartingale = TRUE
    )
  )
  jaspNg::expect_valid_document(r_na$document)
  exp_frame <- r_na$output_column_frames[["martingale_residual"]]
  testthat::expect_equal(nrow(exp_frame), nrow(df_na) - 2L)
  testthat::expect_false(any(c(1L, 6L) %in% as.integer(exp_frame[["__row_id"]])))

  # 4. Counting-process (start, stop, event) time-varying covariates
  df_cp <- .surv_counting_df()
  r_cp <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df_cp,
    options = list(
      censoringType = "counting",
      intervalStart = "tstart", intervalEnd = "tstop",
      eventStatus = "event", eventIndicator = "1",
      covariates = list("score"), factors = list("treat"),
      censoringSummary = TRUE,
      plot = TRUE, plotType = "cumulativeHazard",
      exportResidualsCoxSnell = TRUE
    )
  )
  jaspNg::expect_valid_document(r_cp$document)
  .record_doc_plots(r_cp$document, "SemiParametricSurvivalAnalysis")
  fit_cp_ref <- survival::coxph(survival::Surv(tstart, tstop, as.character(event) == "1") ~ score + treat, data = df_cp)
  testthat::expect_equal(r_cp$table("estimates_table")$rows[[1L]]$est,
                         as.numeric(stats::coef(fit_cp_ref)[["score"]]), tolerance = 1e-9)
  testthat::expect_length(r_cp$data_outputs$columns, 1L)
})

testthat::test_that("Layer 1: RecurrentEventAnalysis matches ReliaGrowR across all models, MCF, diagnostics & exports", {
  df_all <- .surv_recurrent_df()
  df_b <- df_all[df_all$system == "System Alpha", , drop = FALSE]

  # 1. Crow-AMSAA MLE parity vs ReliaGrowR::nhpp + full Poisson logLik
  r_mle <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_b,
    options = list(
      time = "time", eventCount = "counts",
      model = "crowAmsaa", estimationMethod = "mle", timeType = "cumulative",
      dataSummary = TRUE, modelSummary = TRUE, coefficients = TRUE,
      coefficientsCovarianceMatrix = TRUE, fittedModelEquation = TRUE,
      predictionsOutcomeCumulativeEvents = TRUE,
      predictionsOutcomeMissionReliability = TRUE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutcomeEventIntensity = TRUE,
      predictionsMissionDuration = 50,
      predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      predictionsOutputTableFormat = "long", predictionsMergeTablesAcrossMeasures = TRUE,
      residualPlotResidualVsTime = TRUE, residualPlotResidualVsPredicted = TRUE,
      residualPlotResidualHistogram = TRUE, residualPlotResidualType = "pearson",
      probabilityPlot = TRUE, probabilityPlotCanvas = "normal",
      probabilityPlotEmpiricalPointsCoordinates = TRUE,
      setSeed = TRUE, seed = 42L,
      exportColumnPrefix = "RE",
      exportResidualsResponse = TRUE, exportResidualsPearson = TRUE,
      exportResidualsDeviance = TRUE, exportResidualsQuantile = TRUE,
      exportFittedValuesCumulativeEvents = TRUE, exportFittedValuesIntervalEvents = TRUE
    )
  )
  jaspNg::expect_valid_document(r_mle$document)
  .record_doc_plots(r_mle$document, "RecurrentEventAnalysis")

  nat_ref <- ReliaGrowR::nhpp(df_b$time / max(df_b$time), df_b$counts, model_type = "Power Law", method = "MLE")
  ll_ref  <- sum(stats::dpois(df_b$counts, diff(c(0, nat_ref$fitted_values)), log = TRUE))
  testthat::expect_equal(r_mle$table("summary_table")$rows[[1L]]$logLik, ll_ref, tolerance = 1e-8)
  testthat::expect_equal(r_mle$table("summary_table")$rows[[1L]]$aic, -2 * ll_ref + 4, tolerance = 1e-8)
  beta_ref <- nat_ref$params$beta
  lam_ref  <- nat_ref$params$lambda / max(df_b$time)^beta_ref
  c_rows <- r_mle$table("coefficients_table")$rows
  testthat::expect_equal(c_rows[[1L]]$estimate, lam_ref, tolerance = 1e-8)
  testthat::expect_equal(c_rows[[2L]]$estimate, beta_ref, tolerance = 1e-8)
  testthat::expect_length(r_mle$data_outputs$columns, 6L)

  # 2. Duane LS (with interval durations) + Log-linear NHPP MLE + Piecewise NHPP LS (with starting breakpoints)
  df_a <- df_all[df_all$system == "System Beta", , drop = FALSE]
  df_a_int <- df_a
  df_a_int$dt <- diff(c(0, df_a$time))

  r_duane <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_a_int,
    options = list(
      time = "dt", eventCount = "counts", timeType = "interval",
      model = "duane", estimationMethod = "ls",
      fittedModelEquation = TRUE,
      predictionsOutcomeCumulativeMeanTimeBetweenEvents = TRUE,
      predictionsOutcomeFailureProbability = TRUE,
      predictionsTimeGrid = "customRelative", predictionsTimePercentages = "25, 50, 100, 125",
      predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE, predictionsOutputTableFormat = "wide",
      predictionsXAxisTransformation = "log", predictionsYAxisScale = "log",
      residualPlotResidualVsPredicted = TRUE, residualPlotResidualType = "regression",
      exportResidualsRegression = TRUE
    )
  )
  jaspNg::expect_valid_document(r_duane$document)
  .record_doc_plots(r_duane$document, "RecurrentEventAnalysis")
  du_ref <- ReliaGrowR::duane(df_a_int$dt, df_a_int$counts)
  testthat::expect_equal(r_duane$table("coefficients_table")$rows[[1L]]$estimate,
                         exp(as.numeric(stats::coef(du_ref$model)[1L])), tolerance = 1e-8)
  testthat::expect_equal(r_duane$table("coefficients_table")$rows[[2L]]$estimate,
                         as.numeric(stats::coef(du_ref$model)[2L]), tolerance = 1e-8)

  r_ll <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_b,
    options = list(
      time = "time", eventCount = "counts", model = "logLinear", estimationMethod = "mle",
      fittedModelEquation = TRUE,
      confidenceIntervalBounds = "lower",
      predictionsOutcomeInstantaneousMeanTimeBetweenEvents = TRUE,
      predictionsOutputPlot = TRUE,
      probabilityPlot = TRUE, probabilityPlotCanvas = "uniform",
      setSeed = TRUE, seed = 7L
    )
  )
  jaspNg::expect_valid_document(r_ll$document)
  .record_doc_plots(r_ll$document, "RecurrentEventAnalysis")
  ll_nat <- ReliaGrowR::nhpp(df_b$time / max(df_b$time), df_b$counts, model_type = "Log-Linear", method = "MLE")
  testthat::expect_equal(r_ll$table("coefficients_table")$rows[[1L]]$estimate,
                         ll_nat$params$a - log(max(df_b$time)), tolerance = 1e-8)
  testthat::expect_equal(r_ll$table("coefficients_table")$rows[[2L]]$estimate,
                         ll_nat$params$b / max(df_b$time), tolerance = 1e-8)

  r_pw <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_a,
    options = list(
      time = "time", eventCount = "counts", model = "piecewise", estimationMethod = "ls",
      piecewiseStartingBreakpoints = TRUE, piecewiseStartingBreakpointsValues = "60",
      piecewiseSegmentEstimates = TRUE, piecewiseChangePoints = TRUE,
      fittedModelEquation = TRUE,
      predictionsOutcomeCumulativeEvents = TRUE, predictionsOutputPlot = TRUE,
      setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_pw$document)
  .record_doc_plots(r_pw$document, "RecurrentEventAnalysis")
  set.seed(1L)
  pw_ref <- ReliaGrowR::rga(df_a$time, df_a$counts, times_type = "cumulative_failure_times",
                            model_type = "Piecewise NHPP", breaks = 60, method = "LS")
  testthat::expect_equal(r_pw$table("change_points_table")$rows[[1L]]$time,
                         as.numeric(exp(pw_ref$model$psi[, "Est."])), tolerance = 1e-6)
  testthat::expect_equal(r_pw$table("segment_estimates_table")$rows[[1L]]$slope,
                         as.numeric(pw_ref$betas$log_times[1L, "Est."]), tolerance = 1e-6)

  # 3. Multi-subgroup merged plots (with legend!) + Non-parametric MCF (`ReliaGrowR::mcf`)
  r_sg <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_all,
    options = list(
      time = "time", eventCount = "counts", subgroup = list("system"),
      model = "crowAmsaa", estimationMethod = "mle",
      predictionsOutcomeCumulativeEvents = TRUE,
      predictionsOutputPlot = TRUE, predictionsMergeSeriesAcrossSubgroups = TRUE,
      plotLegend = "right",
      probabilityPlot = TRUE, probabilityPlotMergePlotsAcrossSubgroups = TRUE,
      probabilityPlotLegend = "bottom",
      showMcf = TRUE, mcfUnitId = "unit",
      setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r_sg$document)
  # Verify preserved non-alphabetical subgroup order ("System Beta" first, "System Alpha" second)
  testthat::expect_identical(r_sg$table("summary_table")$rows[[1L]]$subgroup, "System Beta")
  testthat::expect_identical(r_sg$table("summary_table")$rows[[2L]]$subgroup, "System Alpha")
  testthat::expect_true(length(r_sg$table("mcf_table")$rows) > 0L)
  .record_doc_plots(
    r_sg$document,
    "RecurrentEventAnalysis",
    expect_legend_ids = c("pred_plot_cumulativeEvents", "probability_plot", "mcf_plot")
  )

  # 4. ReliaGrowR optimizer boundary rejection is reported cleanly without crashing
  df_bnd <- data.frame(time = as.numeric(1:10), counts = round(exp(0.8 * (1:10))))
  r_bnd <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_bnd,
    options = list(time = "time", eventCount = "counts", model = "logLinear", estimationMethod = "mle")
  )
  jaspNg::expect_valid_document(r_bnd$document)
  fn_txt <- paste(vapply(r_bnd$table("summary_table")$footnotes, `[[`, character(1L), "text"), collapse = " ")
  testthat::expect_true(grepl("numerical bound", fn_txt, fixed = TRUE))

  # 5. Not-ready empty states across all 3 Part 1 analyses produce valid skeleton documents
  for (fn_a in list(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    jaspSurvivalNg::RecurrentEventAnalysis
  )) {
    r_empty <- jaspNg::jasp_test_run(fn_a, data = df_all, options = list())
    jaspNg::expect_valid_document(r_empty$document)
  }
})

# =============================================================================
# LAYER 2: Step DAG & Local Disk CAS Warm Hits
# =============================================================================

testthat::test_that("Layer 2: BLAKE3 local disk CAS achieves warm hits across all 3 Part 1 analyses", {
  cas_dir <- tempfile("surv_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. NonParametricSurvivalAnalysis warm hit when toggling plot/lifeTable/censoringSummary
  df_km <- .surv_leukemia_df()
  r1 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    data = df_km,
    options = list(timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
                   strata = list("x"), testsLogRank = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  r2 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    data = df_km,
    options = list(timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
                   strata = list("x"), testsLogRank = TRUE, censoringSummary = TRUE,
                   lifeTable = TRUE, plot = TRUE, plotType = "risk"),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r2$stats$hits, 2L)

  # 2. SemiParametricSurvivalAnalysis warm hit when toggling display/plot/export options
  df_cox <- .surv_cox_rich_df()
  c1 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data = df_cox,
    options = list(timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
                   covariates = list("age"), factors = list("grp")),
    cache = cas, cas_threshold_ms = 0
  )
  c2 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data = df_cox,
    options = list(timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
                   covariates = list("age"), factors = list("grp"),
                   modelFit = TRUE, vovkSellke = TRUE, testsLikelihoodRatio = TRUE,
                   plot = TRUE, exportResidualsMartingale = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(c2$stats$hits, 1L)

  # 3. RecurrentEventAnalysis warm hit when toggling equations/covariance/exports/plots
  df_re <- .surv_recurrent_df()
  df_re_sub <- df_re[df_re$system == "System Alpha", , drop = FALSE]
  e1 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data = df_re_sub,
    options = list(time = "time", eventCount = "counts", model = "crowAmsaa", estimationMethod = "mle",
                   probabilityPlot = TRUE, setSeed = TRUE, seed = 9L),
    cache = cas, cas_threshold_ms = 0
  )
  e2 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data = df_re_sub,
    options = list(time = "time", eventCount = "counts", model = "crowAmsaa", estimationMethod = "mle",
                   fittedModelEquation = TRUE, coefficientsCovarianceMatrix = TRUE,
                   probabilityPlot = TRUE, exportResidualsQuantile = TRUE,
                   setSeed = TRUE, seed = 9L),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(e2$stats$hits, 2L)
})

# =============================================================================
# LAYER 3: D11 `_end` Encoded Columns, Numeric Factors, QML Envelopes & VL6 Gate
# =============================================================================

testthat::test_that("Layer 3: D11 _end tokens + QML {types, value} envelopes + zero leaked tokens", {
  # Build encoded dataset with spaces, punctuation, Unicode, numeric 0/1 factor, and non-alpha strata
  df_base <- .surv_cox_rich_df()
  df_d11 <- data.frame(
    `Time (months)`       = df_base$time,
    `Event / Status`      = df_base$status,
    `Treatment [α]`       = df_base$grp,
    `Stratum — Site`      = df_base$strata,
    `Covariate #1 (age)`  = df_base$age,
    `Cluster / Unit`      = df_base$cluster,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # 1. NonParametricSurvivalAnalysis with D11 encoding & QML envelopes
  res_np <- jaspNg::jasp_test_run(
    jaspSurvivalNg::NonParametricSurvivalAnalysis,
    data    = df_d11,
    options = list(
      timeToEvent     = .qml_wrap("Time (months)", "scale"),
      eventStatus     = .qml_wrap("Event / Status", "nominal"),
      eventIndicator  = "1",
      strata          = .qml_wrap(list("Stratum — Site"), list("nominal")),
      censoringSummary = TRUE,
      testsLogRank    = TRUE,
      lifeTable       = TRUE,
      plot            = TRUE,
      plotRiskTable   = TRUE,
      plotLegend      = "right"
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(res_np$document)
  jaspNg::expect_no_leaked_tokens(res_np$document, check_ids = TRUE)
  testthat::expect_true(grepl("Stratum — Site=Center B", res_np$table("summary_table")$rows[[1L]]$strata, fixed = TRUE))
  .record_doc_plots(res_np$document, "NonParametricSurvivalAnalysis_D11", expect_legend_ids = c("survival_plot"))

  # 2. SemiParametricSurvivalAnalysis with D11 encoding & QML envelopes + output columns
  res_sp <- jaspNg::jasp_test_run(
    jaspSurvivalNg::SemiParametricSurvivalAnalysis,
    data    = df_d11,
    options = list(
      timeToEvent     = .qml_wrap("Time (months)", "scale"),
      eventStatus     = .qml_wrap("Event / Status", "nominal"),
      eventIndicator  = "1",
      covariates      = .qml_wrap(list("Covariate #1 (age)"), list("scale")),
      factors         = .qml_wrap(list("Treatment [α]"), list("nominal")),
      strata          = .qml_wrap(list("Stratum — Site"), list("nominal")),
      cluster         = .qml_wrap("Cluster / Unit", "nominal"),
      modelTerms      = list(optionKey = "components", value = list(
        list(components = list("Covariate #1 (age)"), isNuisance = FALSE),
        list(components = list("Treatment [α]"), isNuisance = FALSE)
      )),
      modelFit = TRUE, testsLikelihoodRatio = TRUE, testsWald = TRUE,
      plot = TRUE, plotLegend = "bottom",
      proportionalHazardsTable = TRUE, proportionalHazardsPlot = TRUE,
      residualPlotResidualVsPredictors = TRUE, residualPlotResidualType = "deviance",
      exportColumnPrefix = "CoxD11",
      exportResidualsMartingale = TRUE, exportFittedValuesRelativeRisk = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(res_sp$document)
  jaspNg::expect_no_leaked_tokens(res_sp$document, check_ids = TRUE)
  # Ensure decoded labels contain actual column display names (no `sv1` leaks either!)
  est_params <- vapply(res_sp$table("estimates_table")$rows, `[[`, character(1L), "param")
  testthat::expect_true(any(grepl("Covariate #1 \\(age\\)", est_params)))
  testthat::expect_true(any(grepl("Treatment \\[α\\]", est_params)))
  testthat::expect_false(any(grepl("\\bsv[0-9]+\\b", est_params)))
  .record_doc_plots(res_sp$document, "SemiParametricSurvivalAnalysis_D11", expect_legend_ids = c("survival_plot"))

  # 3. RecurrentEventAnalysis with D11 encoding & QML envelopes + numeric-labeled time/count factor
  df_re <- .surv_recurrent_df()
  df_re_d11 <- data.frame(
    `Follow-up Time [h]`  = df_re$time,
    `Events / Interval`   = factor(as.character(df_re$counts)),
    `Fleet — Group (α)`   = df_re$system,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  res_re <- jaspNg::jasp_test_run(
    jaspSurvivalNg::RecurrentEventAnalysis,
    data    = df_re_d11,
    options = list(
      time       = .qml_wrap("Follow-up Time [h]", "scale"),
      eventCount = .qml_wrap("Events / Interval", "scale"),
      subgroup   = .qml_wrap(list("Fleet — Group (α)"), list("nominal")),
      model      = "crowAmsaa", estimationMethod = "mle",
      dataSummary = TRUE, fittedModelEquation = TRUE,
      predictionsOutcomeCumulativeEvents = TRUE,
      predictionsOutputPlot = TRUE, predictionsMergeSeriesAcrossSubgroups = TRUE,
      probabilityPlot = TRUE, probabilityPlotMergePlotsAcrossSubgroups = TRUE,
      exportFittedValuesCumulativeEvents = TRUE,
      setSeed = TRUE, seed = 5L
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(res_re$document)
  jaspNg::expect_no_leaked_tokens(res_re$document, check_ids = TRUE)
  testthat::expect_identical(res_re$table("summary_table")$rows[[1L]]$subgroup, "System Beta")
  .record_doc_plots(
    res_re$document,
    "RecurrentEventAnalysis_D11",
    expect_legend_ids = c("pred_plot_cumulativeEvents", "probability_plot")
  )
})

testthat::test_that("Layer 3: Strict Node vega-lite@6 + vega.parse() compilation & zero Rplots.pdf leaks", {
  items <- .vl6_collector$items
  testthat::expect_gt(length(items), 15L)
  res <- .compile_vl6_specs(items)
  testthat::expect_identical(as.integer(res$errs), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_identical(as.integer(res$warns), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_identical(as.integer(res$missingLegends), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_gt(as.integer(res$legendCount), 0L)

  # Verify zero Rplots.pdf leaks in working directory or package root
  pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path(pkg_dir, "Rplots.pdf")))
})
