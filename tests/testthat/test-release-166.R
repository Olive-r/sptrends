.map_series <- function(rho = 0.6, n_cells = 60, n = 30) {
  noise <- withr::with_seed(
    166, matrix(stats::rnorm(n_cells * n), n_cells)
  )
  for (k in 2:n) noise[, k] <- rho * noise[, k - 1] + noise[, k]
  r <- terra::rast(nrows = n_cells / 10, ncols = 10, nlyrs = n,
                   xmin = 0, xmax = 10, ymin = 0, ymax = n_cells / 10,
                   crs = "EPSG:3857")
  terra::setValues(r, noise + outer(rep(c(-0.1, 0.1), n_cells / 2),
                                    seq_len(n)))
}

test_that("every map accepts the three legend positions", {
  withr::local_pdf(NULL)
  r <- .map_series()
  tst <- suppressWarnings(suppressMessages(
    workflow_tst(r, report = FALSE, verbose = FALSE)
  ))
  for (legend in c("right", "bottom", "none")) {
    for (which in c("direction", "significance", "trend", "slope",
                    "slope_map", "slope_direction", "pvalue_map",
                    "pvalue_significance")) {
      expect_no_error(plot(tst, which = which, legend = legend))
    }
    expect_no_error(plot(tst$prewhiten, legend = legend))
  }
  expect_no_error(plot(tst, legend = FALSE))
  expect_error(plot(tst, legend = "left"), "should be one of")
})

test_that("legend and palette last for one call only, even after an error", {
  withr::local_pdf(NULL)
  slope <- slope_estimator(.map_series(), report = FALSE, verbose = FALSE)
  green <- c("saddlebrown", "grey92", "darkgreen")
  plot(slope, legend = "bottom", palette = green)
  expect_identical(.map_style$legend, "right")
  expect_null(.map_style$palette)
  expect_error(plot(slope, which = "unknown", legend = "bottom",
                    palette = green))
  expect_identical(.map_style$legend, "right")
  expect_null(.map_style$palette)
})

test_that("palette is validated and used by the maps centred on zero", {
  withr::local_pdf(NULL)
  slope <- slope_estimator(.map_series(), report = FALSE, verbose = FALSE)
  for (bad in list("red", 1:3, c("red", NA), c("red", "not-a-colour"))) {
    expect_error(plot(slope, palette = bad), "at least two colours")
  }
  old <- .set_map_style(palette = c("#000000", "#FFFFFF"))
  withr::defer(do.call(.set_map_style, old))
  expect_identical(.map_palette("diverging", 2), c("#000000", "#FFFFFF"))
  expect_false(identical(.map_palette("dw", 2), c("#000000", "#FFFFFF")))
})

test_that("negative autocorrelation is not hidden by the rho map", {
  drawn <- NULL
  local_mocked_bindings(
    .continuous_map = function(x, type, range, main, ...) {
      drawn <<- list(type = type, range = range)
    }
  )
  rho <- terra::rast(nrows = 10, ncols = 20, vals = rep(0.4, 200))
  .rho_map(rho, "rho")
  expect_identical(drawn, list(type = "rho", range = c(0, 1)))
  rho[1:2] <- -0.3
  .rho_map(rho, "rho")
  expect_identical(drawn, list(type = "rho", range = c(0, 1)))
  rho[3:4] <- -0.3
  .rho_map(rho, "rho")
  expect_identical(drawn, list(type = "rho_signed", range = c(-1, 1)))
})
