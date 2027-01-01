.shape_cells <- function(nrow, ncol, shape, size, angle = 0,
                         location = "centre") {
  which(matrix(.simulation_signal_mask(nrow, ncol, shape, size, location,
                                       angle, 1),
               nrow, byrow = TRUE), arr.ind = TRUE)
}

test_that("signal regions are centred on even and odd grids", {
  for (shape in c("ellipse", "square", "rectangle", "block")) {
    for (angle in c(0, 30, 90)) {
      cells <- .shape_cells(20, 20, shape, c(4, 6), angle)
      expect_equal(unname(colMeans(cells)), c(10.5, 10.5))
      cells <- .shape_cells(21, 21, shape, c(5, 7), angle)
      expect_equal(unname(colMeans(cells)), c(11, 11))
    }
  }
})

test_that("rotating a region keeps its number of cells", {
  for (shape in c("ellipse", "rectangle")) {
    sizes <- vapply(c(0, 7, 30, 45, 90, 137), function(angle) {
      nrow(.shape_cells(20, 20, shape, c(3.6, 6), angle))
    }, integer(1))
    expect_length(unique(sizes), 1L)
  }
  expect_equal(nrow(.shape_cells(20, 20, "ellipse", 1)), 1L)
  expect_equal(nrow(.shape_cells(20, 20, "ellipse", c(1, 6))), 6L)
})

test_that("a region cut by the border is reported", {
  cut <- suppressWarnings(vapply(1:40, function(seed) {
    withr::with_seed(seed, nrow(.shape_cells(12, 12, "square", 6,
                                             location = "random")))
  }, integer(1)))
  expect_true(any(cut < 36) && any(cut == 36))
  expect_warning(
    withr::with_seed(which(cut < 36)[1], .shape_cells(
      12, 12, "square", 6, location = "random")), "cut by the raster border")
  expect_no_warning(
    withr::with_seed(which(cut == 36)[1], .shape_cells(
      12, 12, "square", 6, location = "random")))
})

test_that("a signed custom mask keeps its direction", {
  mask <- matrix(0, 6, 6)
  mask[1:2, 3:4] <- 1
  mask[5:6, 3:4] <- -1
  mask[3, 1] <- NA
  sim <- sim_trend_stack(6, 6, 5, trend_strength = 0.2,
                         trend_shape = "custom", custom_mask = mask,
                         trend_fraction = 1, constant_block = FALSE,
                         seed = 1, verbose = FALSE)
  expected <- as.vector(t(mask))
  expected[is.na(expected)] <- 0
  expect_equal(terra::values(sim$true_slope, mat = FALSE), 0.2 * expected)
  expect_equal(terra::values(sim$true_direction, mat = FALSE), expected)
})

test_that("misleading or unused simulation options are reported", {
  simulate <- function(...) {
    sim_trend_stack(8, 8, 4, constant_block = FALSE, seed = 1,
                    verbose = FALSE, ...)
  }
  expect_warning(simulate(spatial_model = "exponential"), "same noise")
  expect_warning(simulate(spatial_model = "gaussian"), "same noise")
  expect_warning(simulate(spatial_model = "exponential", spatial_rho = 0.5,
                          spatial_range = 3), "No effect.*spatial_range")
  expect_warning(simulate(spatial_model = "matern", spatial_rho = 0.5),
                 "No effect.*spatial_rho")
  expect_warning(simulate(spatial_model = "independent", smooth_radius = 2),
                 "No effect.*smooth_radius")
  expect_warning(simulate(signal_size = 3, signal_axis_ratio = 2),
                 "signal_size, signal_axis_ratio")
  expect_warning(simulate(break_magnitude = 3), "break_magnitude")
  expect_no_warning(simulate())
  expect_no_warning(simulate(spatial_model = "independent", spatial_rho = 0))
  expect_no_warning(simulate(spatial_model = "matern", spatial_range = 2))
})

test_that("losing signal through the default trend_fraction is reported", {
  simulate <- function(seed, ...) {
    sim_trend_stack(10, 10, 3, trend_shape = "square", signal_size = 6,
                    constant_block = FALSE, seed = seed, verbose = FALSE, ...)
  }
  complete <- vapply(1:12, function(seed) {
    sim <- suppressWarnings(simulate(seed))
    sum(terra::values(sim$true_signal)) == 36
  }, logical(1))
  expect_true(any(complete) && any(!complete))
  expect_warning(simulate(which(!complete)[1]), "trend_fraction = 1")
  expect_no_warning(simulate(which(complete)[1]))
  expect_no_warning(simulate(which(!complete)[1], trend_fraction = 0.9))
  expect_no_warning(simulate(1, trend_fraction = 0))
})

test_that("one spectrum per simulation gives the same fields", {
  draw <- function(model, ...) {
    withr::with_seed(3, .simulate_gaussian_field(
      9, 11, model, 0.6, 2, 1, sd = 1, ...))
  }
  for (model in c("gaussian", "exponential", "matern", "independent")) {
    spectrum <- .simulation_spectrum(9, 11, model, 0.6, 2, 1, sd = 1)
    expect_identical(draw(model, spectrum = spectrum), draw(model))
  }
})

test_that("rasters on different grids cannot be compared", {
  truth <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0,
                       ymax = 5, vals = rep(0:1, length.out = 25))
  shifted <- terra::shift(truth, dx = 2)
  strip <- terra::rast(nrows = 1, ncols = 25, xmin = 0, xmax = 5, ymin = 0,
                       ymax = 5, vals = terra::values(truth))
  for (other in list(shifted, strip)) {
    expect_error(compare_detections(list(a = other), truth, verbose = FALSE),
                 "same extent")
    expect_error(compare_detections(
      list(a = list(significant = truth, direction = other)), truth,
      verbose = FALSE), "same extent")
    expect_error(compare_detections(list(a = truth), truth,
                                    evaluation_mask = other, verbose = FALSE),
                 "same extent")
    expect_error(compare_detections(list(a = truth), truth,
                                    truth_direction = other, verbose = FALSE),
                 "same extent")
    expect_error(.benchmark_score(
      list(a = other), list(true_slope = truth), "slope", NULL, NULL, NULL),
      "same extent")
  }
  expect_equal(compare_detections(list(a = truth), terra::values(truth),
                                  verbose = FALSE)$FP, 0)
})

test_that("GlobalPower is undefined without a true signal", {
  result <- compare_detections(list(a = c(TRUE, FALSE)), c(FALSE, FALSE),
                               metrics = "global_power", verbose = FALSE)
  expect_true(is.na(result$GlobalPower))
})

test_that("the benchmark describes the cells actually scored", {
  methods <- list(partial = function(series, simulation) {
    c(rep(NA, 5), rep(TRUE, 20))
  })
  scenarios <- list(a = list(nrow = 5, ncol = 5, n_time = 4,
                             trend_shape = "square", signal_size = 3,
                             trend_fraction = 1, constant_block = FALSE))
  expect_silent(result <- benchmark_methods(
    scenarios, methods, n_replicates = 2, verbose = FALSE))
  expect_equal(result$DomainCells, c(20, 20))
  expect_equal(result$TrueNulls, c(11, 11))
  expect_equal(result$Pi0, c(11, 11) / 20)
  slopes <- list(partial = function(series, simulation) c(NA, rep(0, 24)))
  result <- benchmark_methods(scenarios, slopes, n_replicates = 1,
                              stage = "slope", verbose = FALSE)
  expect_equal(result$DomainCells, 24)
})

test_that("a benchmark shows each simulator warning once", {
  methods <- list(none = function(series, simulation) rep(FALSE, 36))
  scenarios <- list(a = list(nrow = 6, ncol = 6, n_time = 4,
                             spatial_model = "exponential"))
  shown <- testthat::capture_warnings(benchmark_methods(
    scenarios, methods, n_replicates = 5, verbose = FALSE))
  expect_length(shown, 1L)
})

test_that("benchmark plots accept the user's graphical arguments", {
  withr::local_pdf(NULL)
  methods <- list(all = function(series, simulation) rep(TRUE, 36),
                  none = function(series, simulation) rep(FALSE, 36))
  design <- simulation_design(
    trend_strength = c(0, 0.1), ar1 = c(0, 0.3),
    constants = list(nrow = 6, ncol = 6, n_time = 4), verbose = FALSE)
  result <- benchmark_methods(design, methods, n_replicates = 2,
                              verbose = FALSE)
  for (type in c("line", "bar", "boxplot")) {
    expect_no_error(plot(result, type = type, ylim = c(0, 1), main = "A",
                         xlab = "Slope", ylab = "Rate"))
  }
  expect_no_error(plot(result, type = "heatmap", facet = "ar1", main = "A",
                       col = c("white", "black")))
})
