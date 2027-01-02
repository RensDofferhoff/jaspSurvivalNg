# Regression tests for R NG survival plot layouts, axis bounds, CI ribbons, and legends.

testthat::test_that(".surv_nice_log_domain_and_ticks returns tight enclosing 1-2-5 bounds", {
  r1 <- jaspSurvivalNg:::.surv_nice_log_domain_and_ticks(1.65, 148.41)
  testthat::expect_equal(r1$domain, c(1, 200))
  testthat::expect_equal(r1$ticks[1L], 1)
  testthat::expect_equal(r1$ticks[length(r1$ticks)], 200)
  testthat::expect_lt(r1$domain[2L], 1000)

  r2 <- jaspSurvivalNg:::.surv_nice_log_domain_and_ticks(12.18, 90.02)
  testthat::expect_equal(r2$domain, c(10, 100))
  testthat::expect_true(r2$ticks[1L] <= 12.18 && r2$ticks[length(r2$ticks)] >= 90.02)
})

testthat::test_that(".surv_plot_estimate_range keeps smooth CI ribbons unclipped while capping explosions", {
  x <- seq(0, 117, length.out = 50)
  est <- seq(0, 2.72, length.out = 50)
  lo <- seq(0, 1.95, length.out = 50)
  hi <- seq(0, 3.92, length.out = 50)
  rng <- jaspSurvivalNg:::.surv_plot_estimate_range(est, lo, hi, at = x)
  testthat::expect_true(rng[2L] >= 3.92)

  # Extreme singularity at t = 0 is still bounded so main curves stay readable
  hi_expl <- c(500, seq(0.1, 1.5, length.out = 49))
  rng_expl <- jaspSurvivalNg:::.surv_plot_estimate_range(seq(0, 1, length.out = 50), rep(0, 50), hi_expl, at = x)
  testthat::expect_lt(rng_expl[2L], 50)
  testthat::expect_gte(rng_expl[2L], 1.5)
})

testthat::test_that("NonParametricSurvivalAnalysis wraps multi-strata bottom legend without label truncation", {
  set.seed(11L)
  n <- 120L
  df <- data.frame(
    time    = pmin(pmax(stats::rexp(n, 0.03), 1.0), 118.0),
    status  = factor(sample(c("0", "1"), n, replace = TRUE, prob = c(0.25, 0.75)), levels = c("0", "1")),
    group   = factor(rep(c("Control", "LowDose", "HighDose"), each = n / 3L), levels = c("Control", "LowDose", "HighDose")),
    stratum = factor(rep(c("Site B", "Site A"), length.out = n), levels = c("Site B", "Site A")),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("surv_leg_")
  ds <- jaspNg::jasp_test_dataset(df, dest_dir = tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  res <- jaspNg::jasp_run_analysis(
    jaspSurvivalNg:::MODULE$analyses[["NonParametricSurvivalAnalysis"]],
    ds,
    list(
      timeToEvent     = "time",
      eventStatus     = "status",
      eventIndicator  = "1",
      strata          = c("group", "stratum"),
      plot            = TRUE,
      plotType        = "cumulativeHazard",
      plotCi          = TRUE,
      plotLegend      = "bottom"
    )
  )
  doc <- res$document %||% res
  plot_node <- Filter(function(n) identical(n$type, "plot"), doc$nodes)[[1L]]
  spec <- jsonlite::fromJSON(jaspNg::jasp_to_json(plot_node$vegaLiteSpec %||% plot_node$spec), simplifyVector = FALSE)
  line_layer <- Filter(function(l) identical(l$mark$type, "line"), spec$layer)[[1L]]
  leg <- line_layer$encoding$color$legend
  testthat::expect_equal(leg$orient, "bottom")
  testthat::expect_equal(leg$direction, "horizontal")
  testthat::expect_true(leg$columns >= 1L && leg$columns <= 3L)
  testthat::expect_equal(leg$labelLimit, 0L)
})

testthat::test_that("ParametricSurvivalAnalysis prediction and density plots enclose CI ribbons, bars, and axis spines", {
  set.seed(42L)
  n <- 90L
  df <- data.frame(
    time   = pmin(pmax(stats::rlnorm(n, meanlog = 3.4, sdlog = 0.7), 1.5), 117.0),
    status = factor(sample(c("0", "1"), n, replace = TRUE, prob = c(0.2, 0.8)), levels = c("0", "1")),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("surv_param_")
  ds <- jaspNg::jasp_test_dataset(df, dest_dir = tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  res <- jaspNg::jasp_run_analysis(
    jaspSurvivalNg:::MODULE$analyses[["ParametricSurvivalAnalysis"]],
    list(data = ds),
    list(
      censoringType                          = "right",
      timeToEvent                            = "time",
      eventStatus                            = "status",
      eventIndicator                         = "1",
      distribution                           = "gamma",
      predictionsOutcomeHazard               = TRUE,
      predictionsOutcomeCumulativeHazard     = TRUE,
      predictionsOutputPlot                  = TRUE,
      predictionsDisplayConfidenceIntervals  = TRUE,
      densityPlot                            = TRUE,
      densityPlotObservedData                = TRUE,
      densityPlotXAxisTransformation         = "log",
      confidenceIntervalSimulationDraws      = 300L,
      setSeed                                = TRUE,
      seed                                   = 1L
    )
  )
  doc <- res$document %||% res
  collect_plots <- function(nodes) {
    out <- list()
    for (nd in nodes) {
      if (identical(nd$type, "plot")) out[[length(out) + 1L]] <- nd
      if (is.list(nd$children)) out <- c(out, collect_plots(nd$children))
      if (is.list(nd$nodes)) out <- c(out, collect_plots(nd$nodes))
    }
    out
  }
  plots <- collect_plots(doc$nodes)
  testthat::expect_gte(length(plots), 3L)

  # Check prediction plots: x-ticks enclose max data x AND y-domain encloses max ci_hi
  pred_plots <- Filter(function(p) grepl("pred_plot", p$id %||% ""), plots)
  testthat::expect_gte(length(pred_plots), 2L)
  for (pp in pred_plots) {
    spec <- jsonlite::fromJSON(jaspNg::jasp_to_json(pp$vegaLiteSpec %||% pp$spec), simplifyVector = FALSE)
    area_layer <- Filter(function(l) identical(l$mark$type, "area"), spec$layer)[[1L]]
    xs <- vapply(area_layer$data$values, function(r) as.numeric(r$x), numeric(1L))
    his <- vapply(area_layer$data$values, function(r) as.numeric(r$ci_hi), numeric(1L))
    x_dom <- unlist(area_layer$encoding$x$scale$domain)
    x_vals <- unlist(area_layer$encoding$x$axis$values)
    y_dom <- unlist(area_layer$encoding$y$scale$domain)
    y_vals <- unlist(area_layer$encoding$y$axis$values)
    testthat::expect_gte(x_dom[2L], max(xs))
    testthat::expect_gte(x_vals[length(x_vals)], max(xs))
    testthat::expect_gte(y_dom[2L], max(his))
    testthat::expect_gte(y_vals[length(y_vals)], max(his))
  }

  # Check density plot: tight log-x domain encloses bar edges AND y-ticks enclose tallest bar
  dens_plots <- Filter(function(p) grepl("density_plot", p$id %||% ""), plots)
  testthat::expect_gte(length(dens_plots), 1L)
  dspec <- jsonlite::fromJSON(jaspNg::jasp_to_json(dens_plots[[1L]]$vegaLiteSpec %||% dens_plots[[1L]]$spec), simplifyVector = FALSE)
  bar_layer <- Filter(function(l) identical(l$mark$type, "bar"), dspec$layer)[[1L]]
  lowers <- vapply(bar_layer$data$values, function(r) as.numeric(r$lower), numeric(1L))
  uppers <- vapply(bar_layer$data$values, function(r) as.numeric(r$upper), numeric(1L))
  dens_v <- vapply(bar_layer$data$values, function(r) as.numeric(r$density), numeric(1L))
  x_dom <- unlist(bar_layer$encoding$x$scale$domain)
  x_vals <- unlist(bar_layer$encoding$x$axis$values)
  y_dom <- unlist(bar_layer$encoding$y$scale$domain)
  y_vals <- unlist(bar_layer$encoding$y$axis$values)

  testthat::expect_equal(bar_layer$encoding$x$scale$type, "log")
  testthat::expect_lte(x_dom[1L], min(lowers))
  testthat::expect_gte(x_dom[2L], max(uppers))
  testthat::expect_lte(x_vals[1L], min(lowers))
  testthat::expect_gte(x_vals[length(x_vals)], max(uppers))
  testthat::expect_gte(y_dom[2L], max(dens_v))
  testthat::expect_gte(y_vals[length(y_vals)], max(dens_v))
})
