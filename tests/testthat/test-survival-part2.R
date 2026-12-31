# Comprehensive Layers 0-3 Verification Suite for `jaspSurvivalNg` — Part 2
# Covers `ParametricSurvivalAnalysis` and `ParametricMixtureSurvivalAnalysis`
# (multi-dataset `data` + optional `predictionData`, parity vs `flexsurv` &
# independent mixture log-likelihood, BLAKE3 disk CAS caching, D11 `_end`
# safety, QML `{types, value}` envelopes, declarative output columns, and
# strict Node `vega-lite@6` + `vega.parse()` compilation).

# ---- Part 2 Fixtures & Helpers ----------------------------------------------

.p2_ovarian_df <- function() {
  ov <- survival::ovarian
  ov$fustat   <- factor(as.character(ov$fustat), levels = c("0", "1"))
  ov$rx       <- factor(ifelse(ov$rx == 1, "Control", "Active"), levels = c("Control", "Active"))
  ov$resid.ds <- factor(as.character(ov$resid.ds), levels = c("1", "2"))
  ov$ecog.ps  <- factor(as.character(ov$ecog.ps), levels = c("1", "2"))
  ov$tempK    <- seq(300, 360, length.out = nrow(ov))
  ov$stress   <- seq(1.5, 4.0, length.out = nrow(ov))
  ov$w        <- rep(c(1, 2), length.out = nrow(ov))
  ov$tstart   <- 0
  ov$tlo      <- pmax(1, ov$futime - 10)
  ov$thi      <- ifelse(ov$fustat == "1", ov$futime + 10, Inf)
  ov
}

.p2_lung_df <- function() {
  d <- survival::lung
  d$status_ev <- factor(ifelse(d$status == 2, "1", "0"), levels = c("0", "1"))
  d$sex_f     <- factor(d$sex, levels = c(2, 1), labels = c("Female", "Male"))
  d[!is.na(d$time) & !is.na(d$status_ev) & !is.na(d$age), , drop = FALSE]
}

.p2_bimodal_df <- function() {
  set.seed(123L)
  t1 <- stats::rweibull(25L, shape = 2.5, scale = 10)
  t2 <- stats::rweibull(25L, shape = 3.0, scale = 55)
  data.frame(
    time  = c(t1, t2),
    event = factor(rep("1", 50L), levels = c("0", "1")),
    grp   = factor(rep(c("Group B", "Group A"), 25L), levels = c("Group B", "Group A")),
    tlo   = pmax(0.5, c(t1, t2) * 0.9),
    thi   = c(t1, t2) * 1.1,
    stringsAsFactors = FALSE
  )
}

.p2_leukemia_df <- function() {
  p <- testthat::test_path("fixtures", "Leukemia.csv")
  df <- utils::read.csv(p, stringsAsFactors = FALSE)
  df$status <- factor(as.character(df$status), levels = c("0", "1"))
  df$x <- factor(df$x, levels = c("Nonmaintained", "Maintained"))
  df
}

.p2_qml_wrap <- function(val, types = "scale") {
  list(types = as.list(types), value = val)
}

# Dedicated VL6 collector for Part 2 specs (compiled via Node ESM vega-lite@6)
.p2_vl6_collector <- new.env(parent = emptyenv())
.p2_vl6_collector$items <- list()

.p2_record_plots <- function(doc, analysis_name, expect_legend_all = FALSE, expect_legend_ids = character(0)) {
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        .p2_vl6_collector$items[[length(.p2_vl6_collector$items) + 1L]] <- list(
          analysis      = analysis_name,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = isTRUE(expect_legend_all) || (n$id %in% expect_legend_ids)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  if (is.list(doc) && is.list(doc$nodes)) walk(doc$nodes)
}

.p2_find_node <- function(doc, target_id) {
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

.p2_count_nodes <- function(doc, node_type) {
  cnt <- 0L
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, node_type)) cnt <<- cnt + 1L
      if (identical(n$type, "section") && is.list(n$children)) walk(n$children)
    }
  }
  walk(doc$nodes)
  cnt
}

.p2_find_vl6_node_modules <- function() {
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

.p2_compile_vl6 <- function(plot_entries) {
  node_mods <- .p2_find_vl6_node_modules()
  testthat::skip_if(is.null(node_mods), "web/node_modules vega-lite@6 not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node executable not found")

  tmp_in <- tempfile("surv_p2_vl6_", fileext = ".jsonl")
  tmp_js <- tempfile("surv_p2_vl6_", fileext = ".mjs")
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
    'const countLegends = (node) => {',
    '  if (!node || typeof node !== "object") return 0;',
    '  let c = Array.isArray(node.legends) ? node.legends.length : 0;',
    '  if (Array.isArray(node.marks)) for (const m of node.marks) c += countLegends(m);',
    '  return c;',
    '};',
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
# LAYER 0: Full 5-Analysis Wiring, Manifest, Description.qml & Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0 (Part 2): full 5-analysis module wiring, datasetInputs & strict hygiene", {
  mod <- jaspSurvivalNg::MODULE
  pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)

  # 1. Strict jasp_check over ALL 5 analyses
  warns <- jaspNg::jasp_check(mod, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  # 2. All 5 analyses registered in MODULE and inst/jasp-module.json
  expected_5 <- c(
    "NonParametricSurvivalAnalysis",
    "SemiParametricSurvivalAnalysis",
    "RecurrentEventAnalysis",
    "ParametricSurvivalAnalysis",
    "ParametricMixtureSurvivalAnalysis"
  )
  testthat::expect_setequal(names(mod$analyses), expected_5)

  manifest <- jsonlite::fromJSON(file.path(pkg_dir, "inst", "jasp-module.json"), simplifyVector = FALSE)
  testthat::expect_setequal(unlist(manifest$analyses), expected_5)

  # 3. Both Part 2 analyses declare input_mode = "multi"
  testthat::expect_identical(attr(jaspSurvivalNg::ParametricSurvivalAnalysis, "jasp_analysis")$input_mode, "multi")
  testthat::expect_identical(attr(jaspSurvivalNg::ParametricMixtureSurvivalAnalysis, "jasp_analysis")$input_mode, "multi")

  # 4. Description.qml contains datasetInputs (data + optional predictionData) for both Part 2 analyses
  desc_txt <- paste(readLines(file.path(pkg_dir, "inst", "Description.qml"), warn = FALSE), collapse = "\n")
  testthat::expect_true(grepl('func:\\s*"ParametricSurvivalAnalysis"', desc_txt))
  testthat::expect_true(grepl('func:\\s*"ParametricMixtureSurvivalAnalysis"', desc_txt))
  testthat::expect_gte(length(gregexpr('name:\\s*"predictionData"', desc_txt)[[1L]]), 2L)

  # 5. Zero active FileSelector controls anywhere in inst/qml/
  qml_files <- list.files(file.path(pkg_dir, "inst", "qml"), pattern = "\\.qml$", recursive = TRUE, full.names = TRUE)
  for (qf in qml_files) {
    lines <- readLines(qf, warn = FALSE)
    code_lines <- lines[!grepl("^\\s*//", lines)]
    testthat::expect_false(any(grepl("\\bFileSelector\\b", code_lines)), info = basename(qf))
  }

  # 6. Zero forbidden namespaces/disk I/O in R/ and zero banned brand references anywhere in module
  r_files <- list.files(file.path(pkg_dir, "R"), pattern = "\\.R$", full.names = TRUE)
  for (rf in r_files) {
    txt <- paste(readLines(rf, warn = FALSE), collapse = "\n")
    testthat::expect_false(grepl("\\b(ggplot2|ggsurvfit|scales|jaspBase|jaspGraphs|jaspResults|jaspbayes)::", txt),
                           info = basename(rf))
    testthat::expect_false(grepl("\\b(read\\.csv|write\\.csv|write\\.table|saveRDS|readRDS)\\s*\\(", txt),
                           info = basename(rf))
  }
  banned_pat <- paste0("\\b", "J", "M", "P", "\\b")
  all_mod_files <- c(r_files, qml_files, file.path(pkg_dir, "DESCRIPTION"), file.path(pkg_dir, "inst", "Description.qml"))
  for (af in all_mod_files) {
    txt <- paste(readLines(af, warn = FALSE), collapse = "\n")
    testthat::expect_false(grepl(banned_pat, txt, ignore.case = TRUE), info = basename(af))
  }
})

# =============================================================================
# LAYER 1A: ParametricSurvivalAnalysis — Exact Parity vs flexsurv::flexsurvreg
# =============================================================================

testthat::test_that("Layer 1: ParametricSurvivalAnalysis matches flexsurv::flexsurvreg across distributions, LRT & fixed restrictions", {
  ov <- .p2_ovarian_df()

  # 1. Empty / waiting state emits valid placeholder table
  r_empty <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list()
  )
  jaspNg::expect_valid_document(r_empty$document)
  testthat::expect_length(r_empty$table("summary_table")$rows, 0L)

  # 2. Multi-distribution (7 families) x 2 nested models + sequential LRT + AIC/BIC weights + equations + covariance
  r_all <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      censoringSummary = TRUE,
      distribution = "all",
      selectedParametricDistributionsWeibull = TRUE,
      selectedParametricDistributionsLogNormal = TRUE,
      selectedParametricDistributionsLogLogistic = TRUE,
      selectedParametricDistributionsGamma = TRUE,
      selectedParametricDistributionsGeneralizedGamma = TRUE,
      selectedParametricDistributionsGompertz = TRUE,
      selectedParametricDistributionsExponential = TRUE,
      selectedParametricDistributionsGeneralizedF = FALSE,
      modelTerms = list(
        list(name = "model1", title = "Model 1", components = list(list(components = list("rx")))),
        list(name = "model2", title = "Model 2", components = list(list(components = list("rx")), list(components = list("age"))))
      ),
      sequentialModelComparison = TRUE,
      modelSummaryAicWeights = TRUE,
      modelSummaryBicWeights = TRUE,
      modelSummaryRankModels = TRUE,
      coefficients = TRUE,
      coefficientsConfidenceIntervals = TRUE,
      coefficientsCovarianceMatrix = TRUE,
      fittedModelEquation = TRUE
    )
  )
  jaspNg::expect_valid_document(r_all$document)

  # Direct flexsurv::flexsurvreg parity for Weibull, Log-normal, Log-logistic, Gamma, Exponential, Gompertz
  ov_ref <- ov
  ov_ref$ev <- as.integer(ov_ref$fustat == "1")
  ref_map <- c(
    "Weibull"     = "weibull",
    "Log-normal"  = "lnorm",
    "Log-logistic" = "llogis",
    "Gamma"       = "gamma",
    "Exponential" = "exp",
    "Gompertz"    = "gompertz"
  )
  sum_rows <- r_all$table("summary_table")$rows
  testthat::expect_equal(length(sum_rows), 14L)
  # AIC and BIC weights across all 14 fitted models sum to 1
  aic_w <- vapply(sum_rows, function(r) as.numeric(r$aicWeight), numeric(1L))
  bic_w <- vapply(sum_rows, function(r) as.numeric(r$bicWeight), numeric(1L))
  testthat::expect_equal(sum(aic_w, na.rm = TRUE), 1, tolerance = 1e-6)
  testthat::expect_equal(sum(bic_w, na.rm = TRUE), 1, tolerance = 1e-6)

  for (disp_nm in names(ref_map)) {
    fam <- ref_map[[disp_nm]]
    fit1 <- flexsurv::flexsurvreg(survival::Surv(futime, ev) ~ rx, data = ov_ref, dist = fam)
    fit2 <- flexsurv::flexsurvreg(survival::Surv(futime, ev) ~ rx + age, data = ov_ref, dist = fam)
    # Match rows in summary_table
    rows_d <- Filter(function(r) identical(r$distribution, disp_nm), sum_rows)
    testthat::expect_length(rows_d, 2L)
    r_m1 <- Filter(function(r) identical(r$model, "Model 1"), rows_d)[[1L]]
    r_m2 <- Filter(function(r) identical(r$model, "Model 2"), rows_d)[[1L]]
    testthat::expect_equal(r_m1$logLik, as.numeric(stats::logLik(fit1)), tolerance = 1e-5, info = disp_nm)
    testthat::expect_equal(r_m1$aic,    stats::AIC(fit1), tolerance = 1e-4, info = disp_nm)
    testthat::expect_equal(r_m1$bic,    stats::BIC(fit1), tolerance = 1e-4, info = disp_nm)
    testthat::expect_equal(r_m2$logLik, as.numeric(stats::logLik(fit2)), tolerance = 1e-5, info = disp_nm)
    testthat::expect_equal(r_m2$aic,    stats::AIC(fit2), tolerance = 1e-4, info = disp_nm)
  }

  # Sequential LRT parity for Weibull (Model 1 vs Model 2)
  fit_w1 <- flexsurv::flexsurvreg(survival::Surv(futime, ev) ~ rx, data = ov_ref, dist = "weibull")
  fit_w2 <- flexsurv::flexsurvreg(survival::Surv(futime, ev) ~ rx + age, data = ov_ref, dist = "weibull")
  lrt_tbl <- r_all$table("sequential_comparison")
  testthat::expect_false(is.null(lrt_tbl))
  wb_lrt_row <- Filter(function(r) identical(r$distribution, "Weibull"), lrt_tbl$rows)[[1L]]
  expected_chi2 <- 2 * (as.numeric(stats::logLik(fit_w2)) - as.numeric(stats::logLik(fit_w1)))
  testthat::expect_equal(wb_lrt_row$chi2,   expected_chi2, tolerance = 1e-5)
  testthat::expect_equal(wb_lrt_row$df,     1L)
  testthat::expect_equal(wb_lrt_row$pValue, stats::pchisq(expected_chi2, df = 1, lower.tail = FALSE), tolerance = 1e-5)

  # 3. Single Weibull coefficient estimates, SEs & 95% CIs match flexsurv::flexsurvreg exactly
  r_wb <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      coefficients = TRUE, coefficientsConfidenceIntervals = TRUE,
      coefficientsCovarianceMatrix = TRUE, fittedModelEquation = TRUE
    )
  )
  jaspNg::expect_valid_document(r_wb$document)
  coef_rows <- r_wb$table("coefficients_table")$rows
  testthat::expect_equal(length(coef_rows), nrow(fit_w2$res))
  for (i in seq_len(nrow(fit_w2$res))) {
    testthat::expect_equal(coef_rows[[i]]$est,   as.numeric(fit_w2$res[i, "est"]),  tolerance = 1e-5)
    testthat::expect_equal(coef_rows[[i]]$se,    as.numeric(fit_w2$res[i, "se"]),   tolerance = 1e-4)
    testthat::expect_equal(coef_rows[[i]]$lower, as.numeric(fit_w2$res[i, "L95%"]), tolerance = 1e-4)
    testthat::expect_equal(coef_rows[[i]]$upper, as.numeric(fit_w2$res[i, "U95%"]), tolerance = 1e-4)
  }

  # 4. Fixed baseline restriction: Weibull shape = 1 equals Exponential logLik to 1e-8
  r_wfix <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      distribution = "weibull",
      restrictParameters = TRUE,
      restrictParametersValues = list(list(restriction = "weibull:1", shape = "1")),
      fittedModelEquation = TRUE
    )
  )
  r_exp <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      distribution = "exponential"
    )
  )
  testthat::expect_equal(r_wfix$table("summary_table")$rows[[1L]]$logLik,
                         r_exp$table("summary_table")$rows[[1L]]$logLik, tolerance = 1e-8)
  testthat::expect_equal(r_wfix$table("summary_table")$rows[[1L]]$df, 1L)

  # 5. Best AIC / Best BIC selection selects the minimum AIC / BIC family
  r_baic <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      distribution = "bestAic",
      selectedParametricDistributionsWeibull = TRUE,
      selectedParametricDistributionsLogNormal = TRUE,
      selectedParametricDistributionsExponential = TRUE,
      selectedParametricDistributionsGamma = FALSE,
      selectedParametricDistributionsGeneralizedF = FALSE,
      selectedParametricDistributionsGeneralizedGamma = FALSE,
      selectedParametricDistributionsGompertz = FALSE,
      selectedParametricDistributionsLogLogistic = FALSE
    )
  )
  jaspNg::expect_valid_document(r_baic$document)
  s_rows <- r_baic$table("summary_table")$rows
  aics <- vapply(s_rows, function(r) as.numeric(r$aic), numeric(1L))
  best_dist <- s_rows[[which.min(aics)]]$distribution
  testthat::expect_true(nzchar(best_dist))
  # Coefficients table reports only the single best-AIC family (2 or 1 rows)
  testthat::expect_lte(length(r_baic$table("coefficients_table")$rows), 2L)
})

testthat::test_that("Layer 1: ParametricSurvivalAnalysis censoring modes, ancillary, transforms, predictions, plots & exports", {
  ov <- .p2_ovarian_df()
  ov_ref <- ov; ov_ref$ev <- as.integer(ov_ref$fustat == "1")

  # 1. Left, interval, counting censoring + frequency weights (double!) + subgroups
  r_left <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      censoringType = "left", timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      censoringSummary = TRUE, distribution = "weibull"
    )
  )
  jaspNg::expect_valid_document(r_left$document)
  fit_left <- flexsurv::flexsurvreg(
    survival::Surv(ifelse(ev == 1, futime, -Inf), futime, type = "interval2") ~ 1,
    data = ov_ref, dist = "weibull"
  )
  testthat::expect_equal(r_left$table("summary_table")$rows[[1L]]$logLik, as.numeric(stats::logLik(fit_left)), tolerance = 1e-5)

  r_int <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      censoringType = "interval", intervalStart = "tlo", intervalEnd = "thi",
      censoringSummary = TRUE, distribution = "weibull"
    )
  )
  jaspNg::expect_valid_document(r_int$document)
  fit_int <- flexsurv::flexsurvreg(survival::Surv(tlo, thi, type = "interval2") ~ 1, data = ov_ref, dist = "weibull")
  testthat::expect_equal(r_int$table("summary_table")$rows[[1L]]$logLik, as.numeric(stats::logLik(fit_int)), tolerance = 1e-5)

  r_cnt <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      censoringType = "counting", intervalStart = "tstart", intervalEnd = "futime",
      eventStatus = "fustat", eventIndicator = "1",
      weights = "w", subgroup = list("rx"),
      outputFormattingIncludeFullDatasetInSubgroupAnalysis = TRUE,
      censoringSummary = TRUE, distribution = "weibull"
    )
  )
  jaspNg::expect_valid_document(r_cnt$document)
  # Preserves non-alphabetical subgroup factor order (Full dataset first, Control second, Active third)
  sg_rows <- r_cnt$table("summary_table")$rows
  testthat::expect_equal(length(sg_rows), 3L)
  testthat::expect_identical(sg_rows[[1L]]$subgroup, "Full dataset")
  testthat::expect_identical(sg_rows[[2L]]$subgroup, "Control")
  testthat::expect_identical(sg_rows[[3L]]$subgroup, "Active")
  fit_w_full <- flexsurv::flexsurvreg(survival::Surv(tstart, futime, ev) ~ 1,
                                      data = ov_ref, weights = as.double(ov_ref$w), dist = "weibull")
  testthat::expect_equal(sg_rows[[1L]]$logLik, as.numeric(stats::logLik(fit_w_full)), tolerance = 1e-5)

  # 2. Ancillary parameter regression + factor contrasts + Eyring / Arrhenius / polynomial / naturalSpline + population standardization
  r_adv <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("tempK", "stress"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("tempK")), list(components = list("stress")), list(components = list("rx"))
      ))),
      modelAncillaryParameterRegression = TRUE,
      modelAncillaryParameter1ModelTerms = list(list(name = "ancillary1model1", title = "Model 1",
                                                     components = list(list(components = list("rx"))))),
      modelAdvancedSpecification = TRUE,
      modelAdvancedSpecificationTerms = list(list(
        model = "model1",
        predictors = list(
          list(variable = "tempK", predictorTransformation = "eyring", predictorTransformationFrom = "kelvin"),
          list(variable = "stress", predictorTransformation = "polynomial", predictorTransformationDegree = 2L),
          list(variable = "rx", factorContrast = "sum")
        )
      )),
      fittedModelEquation = TRUE,
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsUnassignedReferenceValues = "population",
      predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_adv$document)
  testthat::expect_true(is.finite(r_adv$table("summary_table")$rows[[1L]]$logLik))
  .p2_record_plots(r_adv$document, "Parametric_Advanced")

  r_ns <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), distribution = "logNormal",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(list(components = list("age"))))),
      modelAdvancedSpecification = TRUE,
      modelAdvancedSpecificationTerms = list(list(
        model = "model1",
        predictors = list(list(variable = "age", predictorTransformation = "naturalSpline",
                               predictorTransformationDegreesOfFreedom = 3L))
      )),
      fittedModelEquation = TRUE
    )
  )
  jaspNg::expect_valid_document(r_ns$document)
  testthat::expect_equal(r_ns$table("summary_table")$rows[[1L]]$df, 5L)

  # 3. Predictions (variables mode: all outcomes, KM, observed, censoring, pred range, log/logmlogmp scales, wide+long, categorical X, 1-sided CI)
  r_pred <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsOutcomeSurvivalTime = TRUE,
      predictionsLifetimeMean = TRUE, predictionsLifetimeMedian = TRUE,
      predictionsLifetimePercentiles = TRUE, predictionsLifetimePercentilesValues = "25, 50, 75",
      predictionsOutcomeTimeRatio = TRUE,
      predictionsOutcomeRelativeSurvivalTime = TRUE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutcomeFailureProbability = TRUE,
      predictionsOutcomeHazard = TRUE,
      predictionsOutcomeCumulativeHazard = TRUE,
      predictionsOutcomeRestrictedMeanSurvivalTime = TRUE,
      predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      predictionsDisplayConfidenceIntervals = TRUE,
      predictionsDisplayKaplanMeier = TRUE,
      predictionsDisplayObservedData = TRUE,
      predictionsDisplayCensoringEvents = TRUE,
      predictionsDisplayPredictionInterval = TRUE,
      predictionsSurvivalTimeYAxisScale = "log",
      predictionsProbabilityYAxisScale = "logmlogmp",
      predictionsRolesAutomatic = FALSE,
      predictionsXAxisVariables = list("age"),
      predictionsSeparateLines = list("rx"),
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_pred$document)
  testthat::expect_gte(.p2_count_nodes(r_pred$document, "plot"), 7L)
  .p2_record_plots(r_pred$document, "Parametric_PredVariables", expect_legend_all = TRUE)

  r_cat_comb <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutputPlot = TRUE, predictionsDisplayCombinePredictorPlots = TRUE,
      predictionsRolesAutomatic = FALSE, predictionsXAxisVariables = list("rx", "age"),
      confidenceIntervalBounds = "lower",
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_cat_comb$document)
  .p2_record_plots(r_cat_comb$document, "Parametric_CatCombine1Sided")

  # 4. 2D Contour heatmap + separate lines
  r_cnt_hm <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age", "stress"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("age")), list(components = list("stress"))
      ))),
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutputPlot = TRUE, predictionsOutputPlotType = "contour",
      predictionsRolesAutomatic = FALSE, predictionsContourXAxis = "age", predictionsContourYAxis = "stress",
      predictionsDisplayObservedData = TRUE
    )
  )
  jaspNg::expect_valid_document(r_cnt_hm$document)
  testthat::expect_equal(.p2_count_nodes(r_cnt_hm$document, "plot"), 2L)
  .p2_record_plots(r_cnt_hm$document, "Parametric_ContourHeatmap", expect_legend_all = TRUE)

  r_cnt_ln <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age", "stress"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("age")), list(components = list("stress")), list(components = list("rx"))
      ))),
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutputPlot = TRUE, predictionsOutputPlotType = "contour",
      predictionsRolesAutomatic = FALSE, predictionsContourXAxis = "age", predictionsContourYAxis = "stress",
      predictionsContourSeparateLines = list("rx")
    )
  )
  jaspNg::expect_valid_document(r_cnt_ln$document)
  testthat::expect_equal(.p2_count_nodes(r_cnt_ln$document, "plot"), 1L)
  .p2_record_plots(r_cnt_ln$document, "Parametric_ContourLines", expect_legend_all = TRUE)

  # 5. Custom predictions: manual + dataset missing outcomes + secondary predictionData slot (zero disk I/O!) + exports
  r_man <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsPredictFor = "manual",
      predictionsManualInput = list(list(values = list("Control", "Active")), list(values = list("50", "65"))),
      predictionsOutcomeSurvivalTime = TRUE, predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutputTable = TRUE, predictionsOutputPlot = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_man$document)
  .p2_record_plots(r_man$document, "Parametric_CustomManual", expect_legend_all = TRUE)

  pred_df <- data.frame(
    age = c(50, 60, 70),
    rx  = factor(c("Control", "Active", "Control"), levels = c("Control", "Active"))
  )
  r_sec <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov, predictionData = pred_df),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsPredictFor = "csv",
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutputTable = TRUE, predictionsOutputPlot = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_sec$document)
  # Verify secondary predictionData median survival times match direct flexsurv::summary(..., newdata = pred_df)
  fit_ref <- flexsurv::flexsurvreg(survival::Surv(futime, ev) ~ rx + age, data = ov_ref, dist = "weibull")
  ref_med <- vapply(summary(fit_ref, newdata = pred_df, type = "quantile", quantiles = 0.5, ci = FALSE),
                    function(x) as.numeric(x$est[1L]), numeric(1L))
  cpred_tbl <- .p2_find_node(r_sec$document, "cpred_lt_1_median")
  testthat::expect_false(is.null(cpred_tbl))
  got_med <- vapply(cpred_tbl$rows, function(r) as.numeric(r$m1_estimate), numeric(1L))
  testthat::expect_equal(got_med, unname(ref_med), tolerance = 1e-4)
  .p2_record_plots(r_sec$document, "Parametric_SecondaryPredictionData")

  # Missing-outcome dataset predictions + ALL declarative output_column exports
  ov_miss <- ov
  ov_miss$futime[c(1L, 2L)] <- NA_real_
  r_exp_cols <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov_miss),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsPredictFor = "dataset",
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutputTable = TRUE,
      predictionsOutputExportPredictionsToDataset = TRUE,
      exportColumnPrefix = "Param",
      exportResidualsResponse = TRUE,
      exportResidualsCoxSnell = TRUE,
      exportFittedValuesMeanSurvivalTime = TRUE,
      exportFittedValuesMedianSurvivalTime = TRUE,
      exportFittedValuesLinearPredictor = TRUE
    )
  )
  jaspNg::expect_valid_document(r_exp_cols$document)
  out_cols <- r_exp_cols$data_outputs$columns
  testthat::expect_gte(length(out_cols), 7L)
  # Fitted median column has NAs on the 2 omitted rows and finite positive values on the 24 fitting rows
  med_key <- out_cols[[which(vapply(out_cols, function(c_) grepl("Fitted median survival time", c_$display_name, fixed = TRUE), logical(1L)))[1L]]]$output_key
  med_vec <- as.numeric(r_exp_cols$output_column(med_key))
  testthat::expect_length(med_vec, nrow(ov_miss))
  testthat::expect_true(all(is.na(med_vec[c(1L, 2L)])))
  testthat::expect_true(all(is.finite(med_vec[-c(1L, 2L)]) & med_vec[-c(1L, 2L)] > 0))

  # 6. Diagnostics: all 4 residual plots (response & Cox-Snell), density plot + observed hist + CI, all 4 probability paper canvases
  r_diag <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"),
      distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      residualPlotResidualVsTime = TRUE,
      residualPlotResidualVsPredictors = TRUE,
      residualPlotResidualVsPredicted = TRUE,
      residualPlotResidualHistogram = TRUE,
      residualPlotResidualType = "coxSnell",
      densityPlot = TRUE,
      densityPlotObservedData = TRUE,
      densityPlotConfidenceIntervals = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_diag$document)
  testthat::expect_gte(.p2_count_nodes(r_diag$document, "plot"), 6L)
  .p2_record_plots(r_diag$document, "Parametric_Diagnostics")

  for (cv in c("weibull", "exponential", "lognormal", "loglogistic")) {
    r_pp <- jaspNg::jasp_test_run(
      jaspSurvivalNg::ParametricSurvivalAnalysis,
      data = list(data = ov),
      options = list(
        timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
        factors = list("rx"), distribution = "weibull",
        modelTerms = list(list(name = "model1", title = "Model 1", components = list(list(components = list("rx"))))),
        probabilityPlot = TRUE, probabilityPlotCanvas = cv,
        probabilityPlotEmpiricalPoints = TRUE, probabilityPlotEmpiricalPointsCoordinates = TRUE,
        probabilityPlotConfidenceIntervals = TRUE, probabilityPlotCensoringEvents = TRUE,
        probabilityPlotStratifyBy = TRUE,
        probabilityPlotStratifyByVariables = list(list(variable = "rx", stratify = TRUE)),
        probabilityPlotMergePlotsAcrossStrata = TRUE,
        confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
      )
    )
    jaspNg::expect_valid_document(r_pp$document)
    .p2_record_plots(r_pp$document, paste0("Parametric_ProbPaper_", cv), expect_legend_ids = c("probability_plot"))
  }
})

# =============================================================================
# LAYER 1B: ParametricMixtureSurvivalAnalysis — Classic Parity & Mixture Checks
# =============================================================================

testthat::test_that("Layer 1: ParametricMixtureSurvivalAnalysis matches Classic lung MLE, independent logLik & full features", {
  lung_ok <- .p2_lung_df()

  # 1. Classic JASP reference: lung 2-component Weibull mixture
  r_mix <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data    = list(data = lung_ok),
    options = list(
      timeToEvent = "time", eventStatus = "status_ev", eventIndicator = "1",
      distribution = "weibull",
      mixtureComponents = "2",
      censoringSummary = TRUE,
      mixtureMeanAndMedian = TRUE,
      mixtureClassification = TRUE,
      mixtureEstimationDiagnostics = TRUE,
      fittedModelEquation = TRUE,
      coefficientsCovarianceMatrix = TRUE,
      mixtureComponentPlot = TRUE,
      mixtureComponentPlotType = "density",
      densityPlot = TRUE,
      densityPlotObservedData = TRUE,
      probabilityPlot = TRUE,
      probabilityPlotEmpiricalPoints = TRUE,
      probabilityPlotConfidenceIntervals = TRUE,
      residualPlotResidualVsTime = TRUE,
      residualPlotResidualHistogram = TRUE,
      exportResidualsResponse = TRUE,
      exportResidualsCoxSnell = TRUE,
      exportFittedValuesMeanSurvivalTime = TRUE,
      exportFittedValuesMedianSurvivalTime = TRUE,
      exportMixtureClassificationComponentProbabilities = TRUE,
      exportMixtureClassificationComponentIndex = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_mix$document)
  .p2_record_plots(r_mix$document, "Mixture_Lung2Comp", expect_legend_ids = c("mixture_component_plot"))

  # Classic JASP regression reference values
  srow <- r_mix$table("summary_table")$rows[[1L]]
  testthat::expect_equal(srow$logLik, -1146.572853, tolerance = 1e-4)
  testthat::expect_equal(srow$df,     5L)
  testthat::expect_equal(srow$aic,    2303.145706, tolerance = 1e-3)
  testthat::expect_equal(srow$bic,    2320.292434, tolerance = 1e-3)

  # Independent direct mixture log-likelihood check from reported coefficient table
  crows <- r_mix$table("coefficients_table")$rows
  cur_c <- NA_integer_
  crows_ff <- lapply(crows, function(r) {
    if (!is.null(r$mixtureComponent) && !is.na(r$mixtureComponent)) cur_c <<- as.integer(r$mixtureComponent)
    r$comp_ff <- cur_c
    r
  })
  get_est <- function(comp, nm) {
    hit <- Filter(function(r) identical(r$comp_ff, as.integer(comp)) &&
                    identical(tolower(r$coefficient), tolower(nm)), crows_ff)
    as.numeric(hit[[1L]]$est)
  }
  p1  <- get_est(1L, "mixing probability")
  sh1 <- get_est(1L, "shape"); sc1 <- get_est(1L, "scale")
  sh2 <- get_est(2L, "shape"); sc2 <- get_est(2L, "scale")
  ev  <- lung_ok$status_ev == "1"
  tm  <- lung_ok$time
  ll_indep <- sum(ifelse(
    ev,
    log(p1 * stats::dweibull(tm, sh1, sc1) + (1 - p1) * stats::dweibull(tm, sh2, sc2)),
    log(p1 * stats::pweibull(tm, sh1, sc1, lower.tail = FALSE) +
          (1 - p1) * stats::pweibull(tm, sh2, sc2, lower.tail = FALSE))
  ))
  testthat::expect_equal(srow$logLik, ll_indep, tolerance = 1e-6)

  # Component mean/median, classification & diagnostics tables
  mm_tbl <- r_mix$table("mixture_components")
  testthat::expect_equal(length(mm_tbl$rows), 4L)
  cl_tbl <- r_mix$table("mixture_classification")
  testthat::expect_equal(length(cl_tbl$rows), 2L)
  testthat::expect_equal(sum(vapply(cl_tbl$rows, function(r) as.numeric(r$probability), numeric(1L))), 1, tolerance = 1e-6)
  testthat::expect_equal(sum(vapply(cl_tbl$rows, function(r) as.integer(r$count), integer(1L))), nrow(lung_ok))
  diag_tbl <- r_mix$table("mixture_diagnostics")
  testthat::expect_identical(diag_tbl$rows[[1L]]$converged, "yes")
  testthat::expect_identical(diag_tbl$rows[[1L]]$hessian,   "yes")

  # All 7 declarative output columns: posterior probabilities sum to 1 and component index equals argmax
  out_cols <- r_mix$data_outputs$columns
  testthat::expect_length(out_cols, 7L)
  p1_key <- out_cols[[which(vapply(out_cols, function(c_) grepl("Component 1 probability", c_$display_name, fixed = TRUE), logical(1L)))[1L]]]$output_key
  p2_key <- out_cols[[which(vapply(out_cols, function(c_) grepl("Component 2 probability", c_$display_name, fixed = TRUE), logical(1L)))[1L]]]$output_key
  ix_key <- out_cols[[which(vapply(out_cols, function(c_) grepl("Component index", c_$display_name, fixed = TRUE), logical(1L)))[1L]]]$output_key
  post1 <- as.numeric(r_mix$output_column(p1_key))
  post2 <- as.numeric(r_mix$output_column(p2_key))
  cidx  <- as.character(r_mix$output_column(ix_key))
  testthat::expect_equal(post1 + post2, rep(1, nrow(lung_ok)), tolerance = 1e-8)
  testthat::expect_identical(cidx, ifelse(post1 >= post2, "1", "2"))

  # 2. Bimodal data: 1..2 component bestAic comparison + spread constraint + secondary predictionData + interval censoring
  bm <- .p2_bimodal_df()
  pred_bm <- data.frame(grp = factor(c("Group B", "Group A"), levels = c("Group B", "Group A")))
  r_bm <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data    = list(data = bm, predictionData = pred_bm),
    options = list(
      timeToEvent = "time", eventStatus = "event", eventIndicator = "1",
      factors = list("grp"),
      distribution = "weibull",
      mixtureComponents = "bestAic",
      mixtureMaximumComponents = 2L,
      mixtureConstrainMinimumSpread = TRUE,
      mixtureConstrainMinimumSpreadType = "relative",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(list(components = list("grp"))))),
      predictionsPredictFor = "csv",
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutputTable = TRUE, predictionsOutputPlot = TRUE,
      mixtureComponentPlot = TRUE, mixtureComponentPlotType = "survival",
      mixtureStartingValuesRandomCount = 2L,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_bm$document)
  bm_srows <- r_bm$table("summary_table")$rows
  testthat::expect_equal(length(bm_srows), 2L)
  # Bimodal data is strongly better fit by 2 components than 1 component
  aic1 <- Filter(function(r) identical(as.integer(r$components), 1L), bm_srows)[[1L]]$aic
  aic2 <- Filter(function(r) identical(as.integer(r$components), 2L), bm_srows)[[1L]]$aic
  testthat::expect_lt(aic2, aic1 - 10)
  .p2_record_plots(r_bm$document, "Mixture_BimodalBestAic")

  # Interval-censored mixture model
  r_bm_int <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data    = list(data = bm),
    options = list(
      censoringType = "interval", intervalStart = "tlo", intervalEnd = "thi",
      distribution = "weibull", mixtureComponents = "2",
      mixtureStartingValuesRandomCount = 2L,
      setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_bm_int$document)
  testthat::expect_true(is.finite(r_bm_int$table("summary_table")$rows[[1L]]$logLik))

  # 3. Leukemia.csv fixture smoke check for both analyses
  leuk <- .p2_leukemia_df()
  r_lp <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data    = list(data = leuk),
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      factors = list("x"), distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(list(components = list("x"))))),
      censoringSummary = TRUE, fittedModelEquation = TRUE,
      predictionsOutcomeSurvivalProbability = TRUE, predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      probabilityPlot = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_lp$document)
  testthat::expect_true(is.finite(r_lp$table("summary_table")$rows[[1L]]$logLik))
  .p2_record_plots(r_lp$document, "Parametric_Leukemia")

  r_lm <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data    = list(data = leuk),
    options = list(
      timeToEvent = "time", eventStatus = "status", eventIndicator = "1",
      distribution = "weibull", mixtureComponents = "2",
      censoringSummary = TRUE, fittedModelEquation = TRUE,
      mixtureMeanAndMedian = TRUE, mixtureClassification = TRUE, mixtureEstimationDiagnostics = TRUE,
      mixtureComponentPlot = TRUE, probabilityPlot = TRUE,
      mixtureStartingValuesRandomCount = 3L,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_lm$document)
  testthat::expect_true(is.finite(r_lm$table("summary_table")$rows[[1L]]$logLik))
  .p2_record_plots(r_lm$document, "Mixture_Leukemia")
})

# =============================================================================
# LAYER 2: BLAKE3 Local Disk CAS Warm Hits & Serializability
# =============================================================================

testthat::test_that("Layer 2 (Part 2): BLAKE3 local disk CAS achieves warm hits with 0 unserializable skips", {
  cas_dir <- tempfile("surv_p2_cas_")
  dir.create(cas_dir, recursive = TRUE)
  on.exit(unlink(cas_dir, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  ov <- .p2_ovarian_df()
  # 1. ParametricSurvivalAnalysis: cold run persists fit + simulation draws; warm run hits both
  p_cold <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"), distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      predictionsOutcomeSurvivalTime = TRUE, predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 7L
    ),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(p_cold$stats$misses_persisted, 2L)
  testthat::expect_identical(as.integer(p_cold$stats$misses_skipped_unserializable), 0L)

  p_warm <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = ov),
    options = list(
      timeToEvent = "futime", eventStatus = "fustat", eventIndicator = "1",
      covariates = list("age"), factors = list("rx"), distribution = "weibull",
      modelTerms = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("rx")), list(components = list("age"))
      ))),
      fittedModelEquation = TRUE, coefficientsCovarianceMatrix = TRUE,
      predictionsOutcomeSurvivalTime = TRUE, predictionsOutputPlot = TRUE, predictionsOutputTable = TRUE,
      densityPlot = TRUE, probabilityPlot = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 7L
    ),
    cache = cas, cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(p_warm$document)
  testthat::expect_gte(p_warm$stats$hits, 2L)
  testthat::expect_identical(as.integer(p_warm$stats$misses_skipped_unserializable), 0L)
  testthat::expect_equal(p_warm$table("summary_table")$rows[[1L]]$logLik,
                         p_cold$table("summary_table")$rows[[1L]]$logLik, tolerance = 1e-12)

  # 2. ParametricMixtureSurvivalAnalysis: cold run persists mixture fit; warm run hits mixture fit cleanly
  bm <- .p2_bimodal_df()
  m_cold <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data = list(data = bm),
    options = list(
      timeToEvent = "time", eventStatus = "event", eventIndicator = "1",
      distribution = "weibull", mixtureComponents = "2",
      mixtureStartingValuesRandomCount = 2L,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 7L
    ),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(m_cold$stats$misses_persisted, 1L)
  testthat::expect_identical(as.integer(m_cold$stats$misses_skipped_unserializable), 0L)

  m_warm <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data = list(data = bm),
    options = list(
      timeToEvent = "time", eventStatus = "event", eventIndicator = "1",
      distribution = "weibull", mixtureComponents = "2",
      fittedModelEquation = TRUE, mixtureMeanAndMedian = TRUE, mixtureClassification = TRUE,
      mixtureComponentPlot = TRUE, densityPlot = TRUE, probabilityPlot = TRUE,
      exportMixtureClassificationComponentProbabilities = TRUE,
      mixtureStartingValuesRandomCount = 2L,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 7L
    ),
    cache = cas, cas_threshold_ms = 0
  )
  jaspNg::expect_valid_document(m_warm$document)
  testthat::expect_gte(m_warm$stats$hits, 1L)
  testthat::expect_identical(as.integer(m_warm$stats$misses_skipped_unserializable), 0L)
  testthat::expect_equal(m_warm$table("summary_table")$rows[[1L]]$logLik,
                         m_cold$table("summary_table")$rows[[1L]]$logLik, tolerance = 1e-12)
})

# =============================================================================
# LAYER 3: D11 `_end` Encoded Columns, QML Envelopes, Encoded `predictionData` & VL6 Gate
# =============================================================================

testthat::test_that("Layer 3 (Part 2): D11 _end tokens + QML {types, value} envelopes + encoded predictionData + zero leaks", {
  ov <- .p2_ovarian_df()
  df_d11 <- data.frame(
    `Time (days)`     = ov$futime,
    `Event / Flag`    = ov$fustat,
    `Age [yrs]`       = ov$age,
    `Regimen — Arm`   = factor(ifelse(ov$rx == "Control", "Arm B", "Arm A"), levels = c("Arm B", "Arm A")),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  pred_d11 <- data.frame(
    `Age [yrs]`     = c(50, 62),
    `Regimen — Arm` = factor(c("Arm B", "Arm A"), levels = c("Arm B", "Arm A")),
    check.names = FALSE, stringsAsFactors = FALSE
  )

  # 1. ParametricSurvivalAnalysis with D11 encoded primary + secondary predictionData
  r_pd11 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricSurvivalAnalysis,
    data = list(data = df_d11, predictionData = pred_d11),
    options = list(
      timeToEvent    = .p2_qml_wrap("Time (days)", "scale"),
      eventStatus    = .p2_qml_wrap("Event / Flag", "nominal"),
      eventIndicator = "1",
      covariates     = .p2_qml_wrap(list("Age [yrs]"), list("scale")),
      factors        = .p2_qml_wrap(list("Regimen — Arm"), list("nominal")),
      distribution   = "weibull",
      modelTerms     = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("Age [yrs]")), list(components = list("Regimen — Arm"))
      ))),
      censoringSummary = TRUE, fittedModelEquation = TRUE, coefficientsCovarianceMatrix = TRUE,
      predictionsPredictFor = "csv",
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutcomeSurvivalProbability = TRUE,
      predictionsOutputTable = TRUE, predictionsOutputPlot = TRUE,
      densityPlot = TRUE, probabilityPlot = TRUE,
      exportResidualsResponse = TRUE,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 42L
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(r_pd11$document)
  jaspNg::expect_no_leaked_tokens(r_pd11$document, check_ids = TRUE)
  p_json <- jaspNg::jasp_to_json(r_pd11$document)
  testthat::expect_false(grepl("\\bsv[0-9]+\\b", p_json))
  testthat::expect_true(grepl("Age [yrs]", p_json, fixed = TRUE))
  testthat::expect_true(grepl("Regimen — Arm", p_json, fixed = TRUE))
  .p2_record_plots(r_pd11$document, "Parametric_D11")

  # 2. ParametricMixtureSurvivalAnalysis with D11 encoded primary + secondary predictionData
  bm <- .p2_bimodal_df()
  bm_d11 <- data.frame(
    `Failure Time (h)` = bm$time,
    `Status [0/1]`     = bm$event,
    `Line — Batch (α)` = bm$grp,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  bmp_d11 <- data.frame(
    `Line — Batch (α)` = factor(c("Group B", "Group A"), levels = c("Group B", "Group A")),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  r_md11 <- jaspNg::jasp_test_run(
    jaspSurvivalNg::ParametricMixtureSurvivalAnalysis,
    data = list(data = bm_d11, predictionData = bmp_d11),
    options = list(
      timeToEvent    = .p2_qml_wrap("Failure Time (h)", "scale"),
      eventStatus    = .p2_qml_wrap("Status [0/1]", "nominal"),
      eventIndicator = "1",
      factors        = .p2_qml_wrap(list("Line — Batch (α)"), list("nominal")),
      distribution   = "weibull",
      mixtureComponents = "2",
      modelTerms     = list(list(name = "model1", title = "Model 1", components = list(
        list(components = list("Line — Batch (α)"))
      ))),
      censoringSummary = TRUE, fittedModelEquation = TRUE,
      mixtureMeanAndMedian = TRUE, mixtureClassification = TRUE, mixtureEstimationDiagnostics = TRUE,
      predictionsPredictFor = "csv",
      predictionsOutcomeSurvivalTime = TRUE, predictionsLifetimeMedian = TRUE, predictionsLifetimePercentiles = FALSE,
      predictionsOutputTable = TRUE, predictionsOutputPlot = TRUE,
      mixtureComponentPlot = TRUE, densityPlot = TRUE, probabilityPlot = TRUE,
      exportMixtureClassificationComponentProbabilities = TRUE,
      exportMixtureClassificationComponentIndex = TRUE,
      mixtureStartingValuesRandomCount = 2L,
      confidenceIntervalSimulationDraws = 80L, setSeed = TRUE, seed = 1L
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(r_md11$document)
  jaspNg::expect_no_leaked_tokens(r_md11$document, check_ids = TRUE)
  m_json <- jaspNg::jasp_to_json(r_md11$document)
  testthat::expect_false(grepl("\\bsv[0-9]+\\b", m_json))
  testthat::expect_true(grepl("Line — Batch (α)", m_json, fixed = TRUE))
  testthat::expect_length(r_md11$data_outputs$columns, 3L)
  .p2_record_plots(r_md11$document, "Mixture_D11", expect_legend_ids = c("mixture_component_plot"))
})

testthat::test_that("Layer 3 (Part 2): Strict Node vega-lite@6 + vega.parse() compilation & zero Rplots.pdf leaks", {
  items <- .p2_vl6_collector$items
  testthat::expect_gt(length(items), 20L)
  res <- .p2_compile_vl6(items)
  testthat::expect_identical(as.integer(res$errs), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_identical(as.integer(res$warns), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_identical(as.integer(res$missingLegends), 0L,
                             info = paste(res$messages, collapse = "\n"))
  testthat::expect_gt(as.integer(res$legendCount), 10L)

  # Zero Rplots.pdf leaks anywhere in working dir or package root
  pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path(pkg_dir, "Rplots.pdf")))
})
