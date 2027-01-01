.simulate_quietly <- function(...) sim_trend_stack(..., verbose = FALSE)

.real_series <- function() {
  withr::with_seed(1, {
    values <- matrix(stats::rnorm(48 * 12), 48) + 5 +
      outer(rep(c(0, 0.3), 24), 1:12)
  })
  values[7, 3] <- NA
  terra::rast(array(values, c(6, 8, 12)), crs = "EPSG:25830")
}

test_that("signal_cells fixes the number of cells with a trend", {
  for (shape in c("block", "square", "rectangle", "ellipse")) {
    for (location in c("centre", "random")) {
      sizes <- vapply(1:8, function(seed) {
        sim <- .simulate_quietly(
          10, 12, 4, trend_shape = shape, signal_cells = 17,
          signal_location = location, signal_angle = "random", seed = seed)
        sum(terra::values(sim$true_signal))
      }, numeric(1))
      expect_true(all(sizes == 17))
    }
  }
  one <- function(seed) {
    terra::values(.simulate_quietly(
      20, 20, 2, trend_shape = "ellipse", signal_cells = 20,
      signal_axis_ratio = c(0.4, 1), signal_angle = "random",
      constant_block = FALSE, seed = seed)$true_signal)
  }
  expect_gt(length(unique(lapply(1:10, one))), 5)
  expect_identical(one(1), one(1))
  # Centred on an even grid: as many cells on each side.
  centred <- terra::rast(matrix(one(1), 20, byrow = TRUE))
  cells <- terra::rowColFromCell(centred, which(one(1) == 1))
  expect_equal(unname(colMeans(cells)), c(10.5, 10.5))
  null <- .simulate_quietly(10, 10, 3, trend_shape = "square",
                            signal_cells = 9, trend_fraction = 0, seed = 1)
  expect_equal(null$diagnostics$signal_cells, 0)
})

test_that("signal_cells is validated", {
  square <- function(...) {
    .simulate_quietly(5, 5, 3, trend_shape = "square", seed = 1, ...)
  }
  expect_error(square(signal_cells = 2.5), "one positive integer")
  expect_error(square(signal_cells = 24), "available cells \\(21\\)")
  expect_error(square(signal_cells = 4, trend_fraction = 0.5),
               "must be 1")
  expect_warning(.simulate_quietly(5, 5, 3, signal_cells = 4, seed = 1),
                 "No effect.*signal_cells")
  expect_error(square(signal_axis_ratio = c(1, 2, 3)), "signal_axis_ratio")
})

test_that("a dipole gives the requested correlations", {
  sim <- .simulate_quietly(
    6, 6, 4000, trend_strength = 0, ar1 = 0, spatial_model = "independent",
    dipole_rho = 0.5, constant_block = FALSE, seed = 1)
  correlation <- stats::cor(t(terra::values(sim$series)))
  half <- rep(rep(1:2, each = 3), 6)
  same <- outer(half, half, "==")
  expect_equal(mean(correlation[same & upper.tri(same)]), 0.5,
               tolerance = 0.06)
  expect_equal(mean(correlation[!same]), -0.5, tolerance = 0.06)
  expect_equal(stats::sd(terra::values(sim$series)), 1, tolerance = 0.05)

  sim <- .simulate_quietly(
    12, 12, 2000, trend_strength = 0, ar1 = 0.4, spatial_model = "gaussian",
    spatial_rho = 0.6, dipole_rho = 0.3, constant_block = FALSE, seed = 2)
  expect_equal(sim$diagnostics$target_lag1_correlation, 0.72)
  expect_equal(sim$diagnostics$observed_lag1_correlation, 0.72,
               tolerance = 0.05)
  expect_equal(sim$diagnostics$observed_ar1, 0.4, tolerance = 0.1)

  expect_error(.simulate_quietly(5, 5, 3, dipole_rho = 0.5), "formal")
  expect_error(.simulate_quietly(5, 1, 3, dipole_rho = 0.5,
                                 spatial_model = "independent"),
               "two columns")
  expect_error(.simulate_quietly(5, 5, 3, dipole_rho = 1), "in \\[0, 1\\)")
})

test_that("a real series supplies noise, level, grid and missing cells", {
  real <- .real_series()
  sim <- .simulate_quietly(reference = real, trend_strength = 0.5,
                           trend_shape = "square", signal_cells = 10,
                           ar1 = 0, seed = 1)
  expect_true(terra::compareGeom(sim$series, real, lyrs = FALSE))
  expect_equal(terra::nlyr(sim$series), 12)
  missing <- rowSums(is.na(terra::values(real))) > 0
  expect_equal(sum(missing), 1)
  expect_identical(is.na(terra::values(sim$true_slope, mat = FALSE)), missing)
  expect_identical(is.na(terra::values(sim$true_break, mat = FALSE)), missing)
  expect_equal(sum(terra::values(sim$true_signal), na.rm = TRUE), 10)

  # Without trend, every simulated step is one detrended step of the data.
  sim <- .simulate_quietly(reference = real, trend_strength = 0, ar1 = 0,
                           n_time = 20, seed = 1)
  values <- terra::values(real)[!missing, ]
  residuals <- t(apply(values, 1, function(y) {
    stats::residuals(stats::lm(y ~ seq_along(y)))
  })) * sqrt(12 / 10)
  noise <- terra::values(sim$series)[!missing, ] - rowMeans(values)
  distance <- apply(noise, 2, function(step) {
    min(colSums(abs(residuals - step)))
  })
  expect_equal(unname(distance), rep(0, 20), tolerance = 1e-8)
  expect_equal(sim$diagnostics$covariance_model, "reference")
  expect_output(print(sim), "spatial model: reference")
})

test_that("independent resampling removes the spatial dependence", {
  common <- withr::with_seed(3, stats::rnorm(40))
  values <- withr::with_seed(4, {
    matrix(rep(common, each = 100) + stats::rnorm(4000, sd = 0.3), 100)
  })
  real <- terra::rast(array(values, c(10, 10, 40)))
  observed <- function(sampling) {
    .simulate_quietly(reference = real, trend_strength = 0, ar1 = 0,
                      n_time = 200, reference_sampling = sampling,
                      seed = 1)$diagnostics$observed_lag1_correlation
  }
  expect_gt(observed("synchronous"), 0.8)
  expect_lt(abs(observed("independent")), 0.05)
})

test_that("reference is validated", {
  real <- .real_series()
  expect_error(.simulate_quietly(reference = 1), "must be a SpatRaster")
  expect_error(.simulate_quietly(nrow = 3, reference = real), "leave them out")
  empty <- real
  terra::values(empty) <- NA
  expect_error(.simulate_quietly(reference = empty), "complete data")
  expect_warning(
    .simulate_quietly(reference = real, noise_sd = 2, dipole_rho = 0.2,
                      seed = 1), "noise_sd, dipole_rho")
  expect_warning(
    .simulate_quietly(5, 5, 3, reference_sampling = "independent", seed = 1),
    "reference_sampling")
})

test_that("requested and obtained correlations are reported together", {
  sim <- .simulate_quietly(
    20, 20, 200, trend_strength = 0, ar1 = 0, spatial_model = "exponential",
    spatial_rho = 0.7, constant_block = FALSE, seed = 1)
  report <- withr::with_output_sink(tempfile(), summary(sim))
  expect_equal(report$SpatialCorrelation, 0.7)
  expect_equal(report$ObservedSpatialCorrelation, 0.7, tolerance = 0.03)
  expect_equal(report$ObservedAR1, 0, tolerance = 0.03)
  short <- .simulate_quietly(3, 3, 1, seed = 1)
  expect_true(is.na(short$diagnostics$observed_ar1))
})

.detection_benchmark <- function(..., n_replicates = 4) {
  scenarios <- simulation_design(
    trend_strength = c(0, 0.3, 1),
    constants = list(nrow = 6, ncol = 6, n_time = 8, trend_shape = "square",
                     signal_cells = 9, spatial_model = "independent"),
    verbose = FALSE)
  methods <- list(
    first = function(series, simulation) {
      trend_test(series, method = "MK", report = FALSE,
                 verbose = FALSE)$stats$p <= 0.05
    },
    random = function(series, simulation) stats::runif(36) < 0.2)
  benchmark_methods(scenarios, methods, n_replicates = n_replicates,
                    seed = 1, verbose = FALSE, ...)
}

test_that("the main measures match a direct calculation", {
  result <- .detection_benchmark()
  main <- benchmark_summary(result, verbose = FALSE, measures = "main")
  expect_equal(nrow(main), 6)
  for (i in seq_len(nrow(main))) {
    x <- result[result$Scenario == main$Scenario[i] &
                  result$Method == main$Method[i], ]
    expect_equal(main$FDR[i], mean(x$FP / pmax(x$FP + x$TP, 1)))
    if (main$trend_strength[i] == 0) {
      expect_equal(main$FWERWithoutSignal[i], mean(x$FP > 0))
      expect_equal(main$FDR[i], main$FWERWithoutSignal[i])
      expect_true(is.na(main$FWERWithSignal[i]))
      expect_true(is.na(main$GlobalPower[i]))
    } else {
      expect_true(is.na(main$FWERWithoutSignal[i]))
      expect_equal(main$FWERWithSignal[i], mean(x$FP > 0))
      expect_equal(main$GlobalPower[i], mean(x$TP > 0))
      expect_equal(main$WithinImagePower[i], mean(x$TP) / 9)
    }
  }
  slope <- structure(
    data.frame(Scenario = "a", Replicate = 1, Method = "m", Bias = 0),
    class = c("sptrends_benchmark", "data.frame"))
  expect_error(benchmark_summary(slope, verbose = FALSE, measures = "main"),
               "requires a trend, FDR or FWER")
})

test_that("an interrupted benchmark continues where it stopped", {
  folder <- withr::local_tempdir()
  folder <- file.path(folder, "new", "benchmark")
  complete <- .detection_benchmark(checkpoint_dir = folder)
  files <- list.files(folder, "^scenario")
  expect_length(files, 3)
  unlink(file.path(folder, files[2]))
  resumed <- .detection_benchmark(checkpoint_dir = folder)
  columns <- setdiff(names(complete), "Elapsed")
  expect_equal(resumed[columns], complete[columns])
  # Finished scenarios are read, not run again: even their times are equal.
  kept <- complete$Scenario != unique(complete$Scenario)[2]
  expect_identical(resumed$Elapsed[kept], complete$Elapsed[kept])
  expect_equal(.detection_benchmark()[columns], complete[columns])
  expect_error(
    .detection_benchmark(checkpoint_dir = folder, n_replicates = 5),
    "different benchmark")
  expect_error(.detection_benchmark(checkpoint_dir = 1), "one folder")
  file <- withr::local_tempfile(lines = "a")
  expect_error(
    suppressWarnings(.detection_benchmark(
      checkpoint_dir = file.path(file, "b"))), "could not be created")
})

test_that("a checkpoint recognises rasters and reports what it read", {
  folder <- withr::local_tempdir()
  mask <- terra::rast(matrix(1, 5, 5))
  run <- function(mask) {
    benchmark_methods(
      list(a = list(nrow = 5, ncol = 5, n_time = 5)),
      list(all = function(series, simulation) rep(TRUE, 25)),
      n_replicates = 1, evaluation_mask = mask, checkpoint_dir = folder)
  }
  suppressMessages(utils::capture.output(run(mask)))
  expect_message(utils::capture.output(run(mask)), "1 of 1 scenarios read")
  mask[1] <- 0
  expect_error(suppressMessages(run(mask)), "different benchmark")
})

test_that("workspace objects used by the methods are found", {
  withr::defer(rm(list = c(".t172_limit", ".t172_helper", ".t172_raster"),
                  envir = globalenv()))
  assign(".t172_limit", 0.05, envir = globalenv())
  assign(".t172_helper", eval(quote(function(x) x < .t172_limit),
                              globalenv()), envir = globalenv())
  assign(".t172_raster", terra::rast(matrix(1, 2, 2)), envir = globalenv())
  method <- eval(quote(function(p, s) .t172_helper(p)), globalenv())
  found <- sptrends:::.benchmark_globals(
    list(methods = list(a = method, b = sum), prepare = NULL,
         simulator = sim_trend_stack))
  expect_setequal(found, c(".t172_limit", ".t172_helper"))
  # Arguments and variables of the methods are not workspace objects, even if
  # a raster of the workspace has the same name.
  own <- eval(quote(function(p, .t172_raster) {
    for (.t172_limit in 1:2) p[1, ] <- 0
    .t172_helper <- function(.t172_raster) .t172_raster
    .t172_helper(p)
  }), globalenv())
  expect_length(sptrends:::.benchmark_globals(list(own)), 0)
  raster <- eval(quote(function(p, s) .t172_raster), globalenv())
  expect_error(sptrends:::.benchmark_globals(list(raster)), ".t172_raster")
})

test_that("a worker returns its rows and warnings", {
  mask <- terra::rast(matrix(1, 5, 5))
  settings <- list(
    simulator = sim_trend_stack, prepare = NULL,
    methods = list(all = function(series, simulation) {
      warning("from the method")
      rep(TRUE, 25)
    }), evaluator = NULL, stage = "trend_test", metrics = "fdr",
    evaluation_mask = terra::wrap(mask), silence_simulator = TRUE,
    scenario_argument_names = c("nrow", "ncol", "n_time"))
  result <- sptrends:::.benchmark_worker(
    list(scenario = 1, replicate = 1, seed = 1, method_seed = 2),
    list(a = list(nrow = 5, ncol = 5, n_time = 5)), settings)
  expect_equal(nrow(result$rows), 1)
  expect_equal(result$warnings, "from the method")
  expect_null(sptrends:::.benchmark_start_worker(
    .libPaths(), "stats", RNGkind()))
})

test_that("parallel replicates give the same results", {
  .skip_unless_parallel_tests()
  sequential <- .detection_benchmark()
  parallel <- .detection_benchmark(n_cores = 2)
  columns <- setdiff(names(sequential), "Elapsed")
  expect_equal(parallel[columns], sequential[columns])
  mask <- terra::rast(matrix(rep(0:1, c(5, 31)), 6))
  expect_equal(
    .detection_benchmark(n_cores = 2, evaluation_mask = mask)[columns],
    .detection_benchmark(evaluation_mask = mask)[columns])
  withr::defer(rm(".t172_limit", envir = globalenv()))
  assign(".t172_limit", 0.5, envir = globalenv())
  method <- eval(quote(function(series, simulation) {
    warning("noted")
    rep(.t172_limit > 0, 25)
  }), globalenv())
  expect_warning(
    result <- benchmark_methods(
      list(a = list(nrow = 5, ncol = 5, n_time = 5)), list(m = method),
      n_replicates = 3, n_cores = 2, verbose = FALSE), "noted")
  expect_equal(nrow(result), 3)
})

test_that("different coordinate reference systems are rejected", {
  plain <- terra::rast(matrix(1, 4, 4))
  first <- second <- plain
  terra::crs(first) <- "EPSG:4326"
  terra::crs(second) <- "EPSG:25830"
  expect_error(compare_detections(list(a = first), second, verbose = FALSE),
               "coordinate reference system")
  expect_equal(
    compare_detections(list(a = first), plain, verbose = FALSE)$TP, 16)
  expect_equal(
    compare_detections(list(a = first), first, verbose = FALSE)$TP, 16)
})

test_that("benchmark plots share scale, legend and nominal level", {
  result <- .detection_benchmark()
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  drawn <- list()
  record <- function(name) function(...) {
    drawn[[name]] <<- c(drawn[[name]], list(list(...)))
  }
  testthat::local_mocked_bindings(
    legend = record("legend"), abline = record("abline"),
    lines = record("lines"), .package = "graphics")
  plot(result, metric = "FWER")
  limits <- graphics::par("usr")
  expect_lte(limits[3], 0)
  expect_gte(limits[4], 1)
  expect_equal(drawn$lines[[1]][[1]], c(0, 0.3, 1))
  expect_equal(drawn$abline[[1]]$h, 0.05)
  drawn <- list()
  plot(result, metric = c("FDR", "GlobalPower", "WithinImagePower"),
       type = "profile", nominal = 0.1)
  expect_length(drawn$legend, 1)
  expect_length(drawn$abline, 1)
  expect_equal(drawn$abline[[1]]$h, 0.1)
  drawn <- list()
  plot(result, metric = "FDR", type = "bar", nominal = NULL)
  expect_null(drawn$abline)
  expect_error(plot(result, nominal = 2), "'nominal' must be")
})

test_that("yes-or-no metrics have exact binomial intervals", {
  result <- .detection_benchmark(n_replicates = 5)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  drawn <- list()
  testthat::local_mocked_bindings(
    polygon = function(x, y, ...) drawn <<- c(drawn, list(y)),
    .package = "graphics")
  plot(result, metric = "FWER", level = 0.9)
  first <- result[result$Method == "first", ]
  expected <- vapply(unique(first$Scenario), function(name) {
    hits <- first$FP[first$Scenario == name] > 0
    stats::binom.test(sum(hits), 5, conf.level = 0.9)$conf.int[1:2]
  }, numeric(2))
  expect_equal(drawn[[1]], unname(c(expected[1, ], rev(expected[2, ]))))
})

test_that("methods scored on different cells are rejected", {
  part <- c(NA, rep(1, 24))
  scenarios <- list(a = list(nrow = 5, ncol = 5, n_time = 5))
  methods <- list(all = function(series, simulation) rep(1, 25),
                  part = function(series, simulation) part)
  for (stage in c("trend_test", "slope")) {
    expect_error(
      benchmark_methods(scenarios, methods, n_replicates = 1, stage = stage,
                        verbose = FALSE), "different valid evaluation domains")
  }
})

test_that("a constant error metric can still be plotted", {
  result <- benchmark_methods(
    list(a = list(nrow = 5, ncol = 5, n_time = 5, trend_strength = 0)),
    list(zero = function(series, simulation) rep(0, 25),
         one = function(series, simulation) rep(1, 25)),
    n_replicates = 2, stage = "slope", verbose = FALSE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (method in c("zero", "one")) {
    selected <- result[result$Method == method, ]
    expect_no_error(plot(selected, metric = "Bias"))
    expect_gt(diff(graphics::par("usr")[3:4]), 0)
  }
})

test_that("the processes are closed if they cannot be prepared", {
  .skip_unless_parallel_tests()
  testthat::local_mocked_bindings(
    .benchmark_start_worker = function(...) stop("not ready"),
    .package = "sptrends")
  expect_error(.detection_benchmark(n_cores = 2), "not ready")
})
