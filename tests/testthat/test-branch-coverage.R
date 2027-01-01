# Alternative branches of messages, labels and plots that no other test
# reaches. They protect the wording and the absence of errors, not
# statistical results.

small_raster <- function(seed = 1) {
  withr::local_seed(seed)
  r <- terra::rast(nrows = 5, ncols = 5, nlyrs = 12)
  terra::values(r) <- rnorm(25 * 12)
  r
}

test_that("workflows name the selected trend test in their messages", {
  withr::local_pdf(NULL)
  r <- small_raster()
  labels <- c(MK = "classic Mann-Kendall", OLS = "OLS trend test",
              MMK = "modified Mann-Kendall")
  for (method in names(labels)) {
    args <- list(method = method)
    expect_message(
      suppressWarnings(workflow_rta(r, cmk_args = args, report = FALSE)),
      labels[[method]])
    expect_message(
      suppressWarnings(workflow_tst(r, prewhiten = FALSE, cmk_args = args,
                                    report = FALSE)),
      labels[[method]])
  }
  # An unknown name is shown as written, before trend_test() rejects it.
  bad <- list(method = "other")
  expect_message(try(workflow_rta(r, cmk_args = bad, report = FALSE),
                     silent = TRUE), "other")
  expect_message(try(workflow_tst(r, prewhiten = FALSE, cmk_args = bad,
                                  report = FALSE), silent = TRUE), "other")
})

test_that("messages adapt to connectivity, statistic and number", {
  r <- small_raster()
  expect_message(trend_test(r, connectivity = "rook", report = FALSE),
                 "Rook 3x3")
  expect_message(
    spatial_autocorrelation(abs(r[[1]]), method = "getis_ord", scope = "local",
                            nperm = 19, seed = 1, report = FALSE),
    "local Gi\\*")
  expect_message(
    spatial_autocorrelation(r[[1]], scope = "local", nperm = 19, seed = 1,
                            report = FALSE),
    "local Moran")
  expect_error(.check_reserved_args(list(x = 1, t = 2), c("x", "t"), "args"),
               "arguments: x, t")
  empty <- terra::setValues(r[[1]], NA_real_)
  expect_message(.safe_categorical_plot(empty, 0:1, c("red", "blue"),
                                        c("a", "b")), "this raster")
  other <- structure(list(slope = r[[1]], method = "other",
                          smoothed = FALSE), class = c("slope", "sptrends"))
  expect_output(print(other), "<other slope result>")
})

test_that("plots cover both sides and the constant case", {
  withr::local_pdf(NULL)
  null <- list(null_dist = seq(-0.1, 0.1, length.out = 50), statistic = -2,
               method = "moran", p_value = 0.01, p = 0.01)
  expect_no_error(spatial_autocorrelation_null_plot(null))
  null$statistic <- 2
  expect_no_error(spatial_autocorrelation_null_plot(null))
  r <- small_raster()
  expect_no_error(.plot_ts_small_multiples(
    terra::setValues(r, NA_real_), 1:12, cells = 7:8, centre_cell = 7,
    slope_method = "TS"))

  # Time axis labelled in years when the raster has real dates.
  s <- sim_trend_stack(nrow = 5, ncol = 5, n_time = 12, seed = 2,
                       verbose = FALSE)$series
  terra::time(s, tstep = "years") <- 2001:2012
  pw <- prewhiten(s, t = 2001:2012, report = FALSE, verbose = FALSE)
  expect_no_error(.inspect_ts_cell_core(s, cell = 13, prewhitened = pw,
                                        verbose = FALSE))

  # A metric that never varies still needs a drawable vertical range.
  for (value in c(0, 0.5)) {
    flat <- data.frame(ar1 = rep(c(0, 0.5), each = 4), Method = "MK",
                       TypeI = value)
    expect_no_error(.plot_benchmark_panel(
      flat, "TypeI", "Type I", scenario = "ar1", group = "Method",
      facet_value = NULL, type = "line", interval = "ci", level = 0.95))
  }
})

test_that("rectangular signals and plain numeric slopes are supported", {
  s <- sim_trend_stack(nrow = 8, ncol = 8, n_time = 8,
                       trend_shape = "rectangle", seed = 1, verbose = FALSE)
  expect_s3_class(s, "sptrends_simulation")
  truth <- s$true_slope
  if (inherits(truth, "SpatRaster")) truth <- terra::values(truth)[, 1]
  plain <- list(true_slope = truth)
  score <- .benchmark_score(list(exact = truth), plain, "slope", NULL, NULL,
                            evaluation_mask = NULL)
  expect_equal(score$RMSE, 0)
  score <- .benchmark_score(list(raw = s$series), plain, "prewhitening",
                            NULL, NULL, evaluation_mask = NULL)
  expect_equal(score$OutputLength, 8)
})
