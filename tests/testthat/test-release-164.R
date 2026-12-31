.series_raster <- function(M, ncol = 10) {
  r <- terra::rast(nrows = nrow(M) / ncol, ncols = ncol, nlyrs = ncol(M),
                   xmin = 0, xmax = ncol, ymin = 0, ymax = nrow(M) / ncol,
                   crs = "EPSG:3857")
  terra::setValues(r, M)
}

.noise_raster <- function(n_cells = 100, n = 20, seed = 164) {
  .series_raster(withr::with_seed(
    seed, matrix(stats::rnorm(n_cells * n), n_cells)
  ))
}

test_that("cells excluded for incomplete series are counted, empty cells are not", {
  r <- .noise_raster()
  M <- terra::values(r)
  M[1:3, 5] <- NA
  M[4, ] <- NA
  x <- terra::setValues(r, M)

  expect_message(trend_test(x, report = FALSE), "3 of 99 cells with data")
  expect_message(slope_estimator(x, report = FALSE),
                 "3 of 99 cells with data")
  expect_message(prewhiten(x, report = FALSE), "3 of 99 cells with data")
  expect_no_message(trend_test(x, report = FALSE, verbose = FALSE))

  messages <- testthat::capture_messages(trend_test(r, report = FALSE))
  expect_false(any(grepl("excluded", messages)))
})

test_that("a non-finite value behaves exactly like a missing one", {
  r <- .noise_raster()
  M <- terra::values(r)
  M_na <- M
  M_na[45, 3] <- NA
  for (bad in c(Inf, -Inf, NaN)) {
    M_bad <- M
    M_bad[45, 3] <- bad
    for (method in c("CMK", "MK", "OLS", "MMK")) {
      f <- function(m) {
        terra::values(trend_test(terra::setValues(r, m), method = method,
                                 report = FALSE, verbose = FALSE)$stats)
      }
      expect_equal(f(M_bad), f(M_na), info = method)
      expect_true(is.na(f(M_bad)[45, "p"]), info = method)
      if (method == "CMK") expect_equal(sum(is.na(f(M_bad)[, "p"])), 1)
    }
    for (method in c("TS", "OLS", "RM")) {
      slope <- terra::values(slope_estimator(
        terra::setValues(r, M_bad), method = method, report = FALSE,
        verbose = FALSE
      )$slope, mat = FALSE)
      expect_equal(which(is.na(slope)), 45, info = method)
    }
  }
})

test_that("workflow_tst() warns about prewhitening combined with MMK", {
  r <- .noise_raster()
  expect_warning(
    workflow_tst(r, cmk_args = list(method = "MMK"), report = FALSE,
                 verbose = FALSE),
    "both correct temporal autocorrelation"
  )
  expect_no_warning(
    workflow_tst(r, prewhiten = FALSE, cmk_args = list(method = "MMK"),
                 report = FALSE, verbose = FALSE)
  )
  expect_no_warning(workflow_tst(r, report = FALSE, verbose = FALSE))
})

test_that("supplying a seed leaves the caller's random state untouched", {
  r <- .noise_raster()
  calls <- list(
    slope = function() {
      slope_estimator(r, max_pairs = 50, seed = 1, report = FALSE,
                      verbose = FALSE)
    },
    simulation = function() {
      sim_trend_stack(nrow = 5, ncol = 5, n_time = 10, seed = 1,
                      verbose = FALSE)
    },
    global = function() {
      spatial_autocorrelation(r[[1]], nperm = 19, seed = 1,
                              report = FALSE, verbose = FALSE)
    },
    local = function() {
      spatial_autocorrelation(r[[1]], scope = "local", nperm = 19,
                              seed = 1, report = FALSE, verbose = FALSE)
    },
    benchmark = function() {
      benchmark_methods(
        methods = list(MK = function(x, simulation) {
          trend_test(x, method = "MK", report = FALSE,
                     verbose = FALSE)$stats$p < 0.05
        }),
        scenarios = list(base = list(nrow = 5, ncol = 5, n_time = 10)),
        n_replicates = 1, seed = 1, verbose = FALSE
      )
    }
  )
  for (name in names(calls)) {
    expected <- withr::with_seed(9, stats::runif(3))
    observed <- withr::with_seed(9, {
      calls[[name]]()
      stats::runif(3)
    })
    expect_identical(observed, expected, info = name)
  }
})

test_that("very small p-values keep their magnitude", {
  n <- 60
  M <- withr::with_seed(5, t(vapply(
    1:100, function(i) 1:n + stats::rnorm(n, sd = 0.1), numeric(n)
  )))
  r <- .series_raster(M)
  for (method in c("CMK", "MK", "OLS")) {
    p <- terra::values(trend_test(r, method = method, report = FALSE,
                                  verbose = FALSE)$stats$p, mat = FALSE)
    expect_true(all(p > 0 & p < 1e-16), info = method)
  }
  out <- trend_test(r, method = "MK", report = FALSE, verbose = FALSE)
  v <- terra::values(out$stats)
  z <- (v[, "S"] - sign(v[, "S"])) / sqrt(v[, "VarS"])
  expect_equal(log(v[, "p"]),
               log(2) + stats::pnorm(-abs(z), log.p = TRUE))
})

test_that("subsampled internal Theil-Sen pairs are reported", {
  long <- .noise_raster(n = 70)
  short <- .noise_raster(n = 60)
  expect_message(prewhiten(long, method = "VCTFPW", report = FALSE),
                 "fixed random sample of 2000")
  expect_message(prewhiten(long, method = "TFPW_Z", refit_method = "TS",
                           report = FALSE),
                 "fixed random sample of 2000")
  expect_message(trend_test(long, method = "MMK", report = FALSE),
                 "fixed random sample of 2000")
  messages <- testthat::capture_messages(
    prewhiten(short, method = "VCTFPW", report = FALSE)
  )
  expect_false(any(grepl("random sample", messages)))
})

test_that("t = NULL means evenly spaced steps in every function", {
  r <- .noise_raster()
  for (method in c("TS", "OLS", "RM")) {
    expect_equal(
      terra::values(slope_estimator(r, method = method, t = NULL,
                                    report = FALSE, verbose = FALSE)$slope),
      terra::values(slope_estimator(r, method = method, report = FALSE,
                                    verbose = FALSE)$slope)
    )
  }
  expect_equal(
    terra::values(prewhiten(r, t = NULL, report = FALSE,
                            verbose = FALSE)$series),
    terra::values(prewhiten(r, report = FALSE, verbose = FALSE)$series)
  )
})

test_that("repeated median matches a cell-by-cell calculation exactly, ties and gaps included", {
  upper <- function(v) sort(v)[floor((length(v) + 2) / 2)]
  for (n in c(11, 12)) {
    M <- withr::with_seed(n, matrix(round(stats::rnorm(50 * n), 1), 50))
    M[7, 2] <- NA
    expected <- apply(M, 1, function(y) {
      if (anyNA(y)) return(c(NA_real_, NA_real_))
      inner <- vapply(seq_len(n), function(i) {
        j <- setdiff(seq_len(n), i)
        b <- (y[j] - y[i]) / (j - i)
        c(upper(b), upper(y[i] - b * i))
      }, numeric(2))
      c(upper(inner[1, ]), upper(inner[2, ]))
    })
    out <- slope_estimator(.series_raster(M), method = "RM",
                           report = FALSE, verbose = FALSE)
    expect_identical(terra::values(out$slope, mat = FALSE), expected[1, ])
    expect_identical(terra::values(out$intercept, mat = FALSE),
                     expected[2, ])
  }
})
