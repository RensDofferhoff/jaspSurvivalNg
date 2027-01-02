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

testthat::test_that("NonParametricSurvivalAnalysis cumhaz uses -log(S) matching CI, retains S=0 step, and avoids crowded x-ticks", {
  df <- data.frame(
    time   = c(10.0, 20.0, 40.0, 59.5, 64.0, 15.0, 35.0, 60.0, 90.0, 117.0),
    status = factor(c("Event", "Event", "Event", "Event", "Event",
                      "Event", "Event", "Event", "Censored", "Censored"),
                    levels = c("Censored", "Event")),
    group  = factor(c(rep("A", 5L), rep("B", 5L)), levels = c("A", "B")),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("surv_cumhaz_")
  ds <- jaspNg::jasp_test_dataset(df, dest_dir = tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  res <- jaspNg::jasp_run_analysis(
    jaspSurvivalNg:::MODULE$analyses[["NonParametricSurvivalAnalysis"]],
    ds,
    list(
      timeToEvent    = "time",
      eventStatus    = "status",
      eventIndicator = "Event",
      strata         = c("group"),
      plot           = TRUE,
      plotType       = "cumulativeHazard",
      plotCi         = TRUE,
      plotLegend     = "bottom"
    )
  )
  doc <- res$document %||% res
  plot_node <- Filter(function(n) identical(n$type, "plot"), doc$nodes)[[1L]]
  spec <- jsonlite::fromJSON(jaspNg::jasp_to_json(plot_node$vegaLiteSpec %||% plot_node$spec), simplifyVector = FALSE)
  line_layer <- Filter(function(l) identical(l$mark$type, "line"), spec$layer)[[1L]]

  # X-axis ticks should be clean spaced breaks (0, 20, ..., 120), never dense 10-step crowding 110 & 120
  x_vals <- as.numeric(unlist(line_layer$encoding$x$axis$values))
  testthat::expect_equal(x_vals, c(0, 20, 40, 60, 80, 100, 120))
  testthat::expect_equal(as.numeric(unlist(line_layer$encoding$x$scale$domain)), c(0, 120))

  # Curve uses consistent -log(S) estimator (NOT Nelson-Aalen) and clamps terminal S=0 step to y_dom[2]
  y_dom <- as.numeric(unlist(line_layer$encoding$y$scale$domain))
  rows_a <- Filter(function(r) identical(r$group, "group=A"), line_layer$data$values)
  xs_a <- vapply(rows_a, function(r) as.numeric(r$x), numeric(1L))
  ys_a <- vapply(rows_a, function(r) as.numeric(r$y), numeric(1L))
  testthat::expect_true(59.5 %in% xs_a)
  testthat::expect_true(64.0 %in% xs_a)
  # S(59.5) = 1/5 -> -log(0.2) = 1.609438 (Nelson-Aalen would be 1/5+1/4+1/3+1/2 = 1.283333)
  testthat::expect_equal(ys_a[xs_a == 59.5], -log(0.2), tolerance = 1e-6)
  # Terminal S(64.0) = 0 -> clamped cleanly to top of finite y_dom
  testthat::expect_equal(ys_a[xs_a == 64.0], y_dom[2L], tolerance = 1e-9)
  testthat::expect_true(all(is.finite(ys_a)))
})

testthat::test_that("Wave 8: Cox-Snell histogram anchors domainMin = 0 and Q-Q plot uses 0.28 ribbon + dashed ref line", {
  # 1. Cox-Snell residual histogram must anchor x-scale at domainMin = 0
  cs_vals <- c(0.02, 0.08, 0.15, 0.25, 0.42, 0.65, 1.1, 1.8, 3.2, 5.9)
  h_spec <- unclass(jaspSurvivalNg:::.surv_plot_residuals_histogram(
    cs_vals, x_label = "Cox-Snell Residuals", non_negative = TRUE
  ))
  testthat::expect_equal(h_spec$encoding$x$scale$domainMin, 0)
  testthat::expect_true(isTRUE(h_spec$encoding$x$scale$zero))

  # 2. Recurrent Q-Q plot raises CI ribbon opacity to 0.28 and uses dashed reference line
  qq_df <- data.frame(
    theoretical = seq(-1.7, 1.7, length.out = 12L),
    observed    = seq(-1.4, 1.2, length.out = 12L),
    lower       = seq(-2.5, 0.9, length.out = 12L),
    upper       = seq(-0.9, 2.5, length.out = 12L),
    subgroup    = rep("Unit A", 12L),
    stringsAsFactors = FALSE
  )
  qq_spec <- unclass(jaspSurvivalNg:::.surv_plot_probability(
    qq_df, canvas = "normal", show_points = TRUE, show_reference_line = TRUE, show_envelope = TRUE
  ))
  area_ly <- Filter(function(l) identical(l$mark$type, "area"), qq_spec$layer)[[1L]]
  line_ly <- Filter(function(l) identical(l$mark$type, "line"), qq_spec$layer)[[1L]]
  testthat::expect_equal(area_ly$mark$opacity, 0.28)
  testthat::expect_equal(as.numeric(line_ly$mark$strokeDash), c(5, 4))
})

testthat::test_that("Wave 9: Martingale residual histogram brackets rightmost bar (>= 1.0) and adds y headroom", {
  mart <- c(
    -5.22, -3.3, -2.3, -1.8,
    seq(-1.5, -0.5, length.out = 16L),
    seq(-0.45, 0.45, length.out = 60L),
    seq(0.56, 0.99, length.out = 40L)
  )
  h_spec <- unclass(jaspSurvivalNg:::.surv_plot_residuals_histogram(
    mart, x_label = "Martingale Residuals"
  ))
  bar_df <- h_spec$data$values
  x_tks <- as.numeric(unlist(h_spec$encoding$x$axis$values))
  x_dom <- as.numeric(unlist(h_spec$encoding$x$scale$domain))
  y_tks <- as.numeric(unlist(h_spec$encoding$y$axis$values))
  y_dom <- as.numeric(unlist(h_spec$encoding$y$scale$domain))

  testthat::expect_lte(min(x_tks), min(bar_df$bin_start))
  testthat::expect_gte(max(x_tks), max(bar_df$bin_end))
  testthat::expect_gte(max(x_tks), 1.0)
  testthat::expect_equal(x_dom, c(min(x_tks), max(x_tks)))
  testthat::expect_gt(max(y_tks), max(bar_df$y))
  testthat::expect_equal(y_dom, c(0, max(y_tks)))
  testthat::expect_true(isTRUE(h_spec$mark$clip))
})
