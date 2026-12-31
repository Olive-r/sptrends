.ar1_raster <- function(level = 0, n_cells = 60, n = 40, rho = 0.7,
                        slope = 0.05, seed = 165) {
  noise <- withr::with_seed(
    seed, matrix(stats::rnorm(n_cells * n), n_cells)
  )
  for (k in 2:n) noise[, k] <- rho * noise[, k - 1] + noise[, k]
  M <- level + noise + outer(rep(slope, n_cells), seq_len(n))
  r <- terra::rast(nrows = n_cells / 10, ncols = 10, nlyrs = n,
                   xmin = 0, xmax = 10, ymin = 0, ymax = n_cells / 10,
                   crs = "EPSG:3857")
  terra::setValues(r, M)
}

.quiet_prewhiten <- function(x, ...) {
  prewhiten(x, ..., report = FALSE, verbose = FALSE)
}

test_that("adding a constant changes neither the trend test nor the slope", {
  configurations <- list(
    list(method = "TFPW_WS"),
    list(method = "TFPW_WS", refit_method = "TS"),
    list(method = "TFPW_Z"),
    list(method = "TFPW_Z", refit_method = "TS"),
    list(method = "TFPW_Y"),
    list(method = "VCTFPW")
  )
  for (configuration in configurations) {
    fits <- lapply(c(0, 50, -50), function(level) {
      pw <- do.call(.quiet_prewhiten,
                    c(list(.ar1_raster(level)), configuration))
      series <- pw$series
      if (configuration$method == "TFPW_Y") series <- series[[-1]]
      list(
        S = terra::values(trend_test(series, method = "MK", report = FALSE,
                                     verbose = FALSE)$stats[["S"]]),
        slope = terra::values(slope_estimator(series, report = FALSE,
                                              verbose = FALSE)$slope)
      )
    })
    label <- paste(unlist(configuration), collapse = " ")
    expect_false(isTRUE(all.equal(
      fits[[1]]$S,
      terra::values(trend_test(.ar1_raster(0), method = "MK", report = FALSE,
                               verbose = FALSE)$stats[["S"]])
    )), label = label)
    for (k in 2:3) {
      expect_equal(fits[[k]]$S, fits[[1]]$S, label = label)
      expect_equal(fits[[k]]$slope, fits[[1]]$slope, tolerance = 1e-8,
                   label = label)
    }
  }
})

test_that("TFPW first observation follows the Prais-Winsten definition", {
  x <- .ar1_raster(level = 5)
  X <- terra::values(x)
  n <- ncol(X)
  for (method in c("TFPW_WS", "TFPW_Z")) {
    pw <- .quiet_prewhiten(x, method = method)
    W <- terra::values(pw$series)
    diagnostics <- terra::values(pw$diagnostics)
    cells <- which(diagnostics[, "Modified"] == 1)
    expect_gt(length(cells), 0)
    for (cell in cells) {
      rho <- diagnostics[cell, "Rho"]
      u <- seq_len(n) + rho / (1 - rho)
      line <- stats::lm.fit(cbind(1, u[-1]), W[cell, -1])$coefficients
      deviation <- X[cell, 1] - (line[1] + line[2])
      expected <- line[1] + line[2] * u[1] +
        deviation * sqrt((1 + rho) / (1 - rho))
      expect_equal(unname(W[cell, 1]), unname(expected), tolerance = 1e-8)
    }
  }
})

test_that("later observations and unmodified cells keep their definition", {
  x <- .ar1_raster(level = 5)
  X <- terra::values(x)
  n <- ncol(X)
  pw <- .quiet_prewhiten(x)
  W <- terra::values(pw$series)
  diagnostics <- terra::values(pw$diagnostics)
  modified <- diagnostics[, "Modified"] == 1
  rho <- diagnostics[modified, "Rho"]
  expect_equal(unname(W[!modified, ]), unname(X[!modified, ]))
  expect_equal(unname(W[modified, -1]),
               unname((X[modified, -1] - rho * X[modified, -n]) / (1 - rho)))
})

test_that("an irregular time axis gives a finite, level-free first value", {
  t <- cumsum(rep(c(1, 2, 1, 3), 10))
  low <- .quiet_prewhiten(.ar1_raster(0), t = t)
  high <- .quiet_prewhiten(.ar1_raster(50), t = t)
  expect_true(all(is.finite(terra::values(low$series))))
  expect_equal(terra::values(high$series) - 50, terra::values(low$series),
               tolerance = 1e-8)
})
