cp <- function(...) changepoint_test(..., report = FALSE, verbose = FALSE)
supw <- function(x, ...) {
  prewhiten(x, method = "SUPW", ..., report = FALSE, verbose = FALSE)
}
cp_values <- function(...) terra::values(cp(...)$stats)

to_raster <- function(M) {
  r <- terra::rast(nrows = 1, ncols = nrow(M), nlyrs = ncol(M))
  terra::values(r) <- M
  r
}

# Rows with an increase, a decrease, no change and tied values.
known_series <- function(n, n_rows = 24) {
  M <- matrix(rnorm(n_rows * n), n_rows)
  after <- seq_len(n) > n %/% 2
  M[1:6, after] <- M[1:6, after] + 2
  M[7:12, after] <- M[7:12, after] - 2
  M[13:16, ] <- round(M[13:16, ])
  M
}

# External references ---------------------------------------------------

test_that("tests for a change in level match the trend package", {
  skip_if_not_installed("trend")
  withr::local_seed(1)
  reference <- list(Pettitt = trend::pettitt.test, SNHT = trend::snh.test,
                    BuishandR = trend::br.test, BuishandU = trend::bu.test)
  for (n in c(25, 40)) {
    M <- known_series(n)
    for (method in names(reference)) {
      out <- cp_values(to_raster(M), method = method)
      expected <- apply(M, 1, function(y) {
        test <- if (method == "Pettitt") {
          reference[[method]](y)
        } else {
          reference[[method]](y, m = 10)
        }
        c(test$statistic, test$estimate[1])
      })
      expect_equal(unname(abs(out[, "statistic"])), expected[1, ],
                   info = method)
      expect_equal(unname(out[, "changepoint"]), expected[2, ],
                   info = method)
    }
  }
})

test_that("Pettitt's p-value matches the trend package", {
  skip_if_not_installed("trend")
  withr::local_seed(2)
  M <- known_series(30)
  expect_equal(unname(cp_values(to_raster(M))[, "p"]),
               apply(M, 1, function(y) trend::pettitt.test(y)$p.value))
})

test_that("simulated p-values agree with those of the trend package", {
  skip_if_not_installed("trend")
  withr::local_seed(3)
  M <- known_series(30, 16)[c(1, 7, 13:16), ]
  reference <- list(SNHT = trend::snh.test, BuishandU = trend::bu.test)
  for (method in names(reference)) {
    expected <- apply(M, 1, function(y) {
      reference[[method]](y, m = 5000)$p.value
    })
    expect_lt(max(abs(cp_values(to_raster(M), method = method)[, "p"] -
                        expected)), 0.04)
  }
})

test_that("SUPW and Pettitt match stats::lm() and trend::pettitt.test()", {
  skip_if_not_installed("trend")
  withr::local_seed(4)
  n <- 40
  M <- known_series(n)
  for (j in 2:n) M[17:24, j] <- 0.6 * M[17:24, j - 1] + M[17:24, j]
  expected <- apply(M, 1, function(y) {
    position <- trend::pettitt.test(y)$estimate[[1]]
    step <- seq_len(n) > position
    r <- coef(lm(y[-1] ~ y[-n] + step[-1]))[[2]]
    r <- min(max((n * r + 2) / (n - 4), -0.99), 0.99)
    test <- trend::pettitt.test(y[-1] - r * y[-n])
    c(r, position, test$statistic, test$p.value, test$estimate[1])
  })
  pw <- supw(to_raster(M))
  expect_equal(unname(terra::values(pw$diagnostics)),
               unname(t(expected[1:2, ])))
  out <- cp_values(pw$series)
  expect_equal(unname(abs(out[, "statistic"])), expected[3, ])
  expect_equal(unname(out[, "p"]), expected[4, ])
  expect_equal(unname(out[, "changepoint"]), expected[5, ])
})

test_that("SUPW is defined for a change at either end of the series", {
  for (size in c(1, 9, 19)) {
    M <- rbind(rep(c(0, 9), c(size, 20 - size)) + sin(1:20) / 100)
    fit <- sptrends:::.supw(M)
    step <- 1:20 > fit$index
    r <- coef(lm(M[-1] ~ M[-20] + step[-1]))[[2]]
    expect_equal(fit$rho, min(max((20 * r + 2) / 16, -0.99), 0.99))
    expect_true(all(is.finite(fit$series)))
  }
})

test_that("SUPW keeps the level and the size of the change", {
  withr::local_seed(5)
  E <- matrix(rnorm(500 * 60), 500)
  for (j in 2:60) E[, j] <- 0.5 * E[, j - 1] + sqrt(0.75) * E[, j]
  M <- 100 + E + outer(rep(2, 500), 1:60 > 30)
  pw <- supw(to_raster(M))
  size <- cp_values(pw$series)[, "magnitude"]
  expect_equal(median(size), 2, tolerance = 0.1)
  expect_equal(mean(terra::values(pw$series[[5:20]])), 100, tolerance = 0.005)
  rho <- median(terra::values(pw$diagnostics$Rho))
  expect_gt(rho, 0.35)
  expect_lt(rho, 0.55)
})

test_that("CUSUM and its step match residuals and coefficients of lm()", {
  withr::local_seed(6)
  M <- known_series(30)
  time <- c(1:20, 25:34)
  for (trend in c("linear", "quadratic")) {
    out <- cp_values(to_raster(M), method = "CUSUM", trend = trend, t = time)
    degree <- if (trend == "linear") 1 else 2
    expected <- apply(M, 1, function(y) {
      e <- residuals(lm(y ~ poly(time, degree)))
      total <- cumsum(e)[-length(y)]
      i <- which.max(abs(total))
      step <- seq_along(y) > i
      c(-total[i] / sqrt(mean(e^2) * length(y)), time[i],
        coef(lm(y ~ poly(time, degree) + step))[["stepTRUE"]])
    })
    expect_equal(unname(out[, c(1, 3, 4)]), unname(t(expected)), info = trend)
  }
})

# Properties ------------------------------------------------------------

test_that("signs follow the direction of the change", {
  withr::local_seed(7)
  M <- known_series(40)
  for (method in c("Pettitt", "SNHT", "BuishandR", "BuishandU")) {
    out <- cp_values(to_raster(M), method = method)
    expect_true(all(out[1:6, c("statistic", "magnitude")] > 0), info = method)
    expect_true(all(out[7:12, c("statistic", "magnitude")] < 0), info = method)
  }
})

test_that("the median shift is the difference between medians", {
  M <- rbind(c(1, 2, 3, 4, 11, 12, 13, 14, 15), c(9:5, 1, 1, 2, 2))
  out <- cp_values(to_raster(M))
  for (i in 1:2) {
    after <- 1:9 > out[i, "changepoint"]
    expect_equal(out[[i, "magnitude"]],
                 median(M[i, after]) - median(M[i, !after]))
  }
})

test_that("positions are expressed in the units of t", {
  M <- matrix(rep(c(0, 5), c(6, 8)), 2, 14, byrow = TRUE)
  M[2, ] <- -M[2, ]
  out <- cp(to_raster(M), t = 2001:2014)
  expect_equal(terra::values(out$stats$changepoint, mat = FALSE),
               c(2006, 2006))
  expect_identical(out$t, 2001:2014 + 0)
})

test_that("series without variation have no change", {
  M <- rbind(rep(3, 20), rep(0, 20), rep(1e6, 20))
  for (method in names(sptrends:::.changepoint_methods())) {
    out <- cp_values(to_raster(M), method = method)
    expect_equal(unname(out[, "statistic"]), rep(0, 3), info = method)
    expect_equal(unname(out[, "p"]), rep(1, 3), info = method)
    expect_true(all(is.na(out[, c("changepoint", "magnitude")])),
                info = method)
  }
  expect_equal(unname(terra::values(supw(to_raster(M))$series)), M[, -1])
  exact <- cp_values(to_raster(t(3 + 0.3 * 1:20)), method = "CUSUM")
  expect_equal(exact[[1, "p"]], 1)
})

test_that("a noiseless step is found also after SUPW", {
  M <- rbind(rep(c(1, 3), c(10, 20)), rep(c(1, 3), c(29, 1)))
  pw <- supw(to_raster(M), t = 1991:2020)
  expect_equal(terra::values(pw$diagnostics$Changepoint, mat = FALSE),
               c(2000, 2019))
  out <- cp_values(pw$series, t = 1992:2020)
  expect_true(all(is.finite(out[, c("statistic", "p")])))
  expect_equal(out[[1, "changepoint"]], 2000)
  expect_lt(out[[1, "p"]], 0.01)
})

test_that("type I error is close to the nominal level", {
  withr::local_seed(8)
  n_rows <- 4000
  E <- matrix(rnorm(n_rows * 30), n_rows)
  rate <- function(M, ...) mean(cp_values(to_raster(M), ...)[, "p"] <= 0.05)
  expect_lt(rate(E), 0.05)
  for (method in c("SNHT", "BuishandR", "BuishandU", "CUSUM")) {
    expect_equal(rate(E, method = method), 0.05, tolerance = 0.3,
                 info = method)
  }
  trended <- sweep(E, 2, 0.1 * 1:30, `+`)
  expect_equal(rate(trended, method = "CUSUM"), rate(E, method = "CUSUM"))
  for (j in 2:30) E[, j] <- 0.5 * E[, j - 1] + sqrt(0.75) * E[, j]
  white <- terra::values(supw(to_raster(E))$series)
  expect_lt(rate(white), rate(E) / 2)
})

test_that("results do not change the random number generator", {
  withr::local_seed(9)
  r <- to_raster(matrix(rnorm(60), 3))
  before <- .Random.seed
  first <- cp_values(r, method = "SNHT")
  expect_identical(.Random.seed, before)
  expect_identical(cp_values(r, method = "SNHT"), first)
})

# Input -----------------------------------------------------------------

test_that("incomplete series are excluded and reported", {
  withr::local_seed(10)
  M <- matrix(rnorm(80), 4)
  M[2, 5] <- NA
  M[3, ] <- NA
  expect_message(
    out <- changepoint_test(to_raster(M), report = FALSE),
    "1 cells with data excluded")
  p <- terra::values(out$stats$p, mat = FALSE)
  expect_identical(is.na(p), c(FALSE, TRUE, TRUE, FALSE))
  complete <- cp_values(to_raster(M[c(1, 4), ]))
  expect_equal(terra::values(out$stats)[c(1, 4), ], complete)
  M[] <- NA
  M[, 1] <- 1
  expect_error(cp(to_raster(M)), "nothing to test")
})

test_that("arguments are validated", {
  withr::local_seed(11)
  r <- to_raster(matrix(rnorm(60), 3))
  expect_error(cp(1:10), "SpatRaster")
  expect_error(cp(r, method = "other"), "arg")
  expect_error(cp(r, trend = "linear"), "only applicable")
  expect_error(cp(r[[1:3]]), "at least 4 layers")
  expect_error(cp(r[[1:9]], method = "CUSUM"), "at least 10 layers")
  expect_error(supw(r[[1:9]]), "at least 10 layers")
  expect_error(cp(r, t = 1:3), "t")
  expect_error(cp(r, alpha = 2), "alpha")
})

# Output ----------------------------------------------------------------

test_that("the result has the documented structure", {
  withr::local_seed(12)
  r <- to_raster(known_series(20))
  out <- cp(r)
  expect_s3_class(out, c("changepoint_test", "sptrends"), exact = TRUE)
  expect_named(out, c("stats", "method", "trend", "t"))
  expect_named(out$stats, c("statistic", "p", "changepoint", "magnitude"))
  expect_null(out$trend)
  expect_identical(cp(r, method = "CUSUM", trend = "quadratic")$trend,
                   "quadratic")
  expect_no_error(fdr_correction(out$stats$p, report = FALSE,
                                 verbose = FALSE))
})

test_that("print(), summary() and plot() describe the result", {
  withr::local_seed(13)
  withr::local_pdf(NULL)
  M <- known_series(30)
  r <- terra::rast(nrows = 4, ncols = 6, nlyrs = 30)
  terra::values(r) <- M
  out <- cp(r)
  expect_output(print(out), "Pettitt change-point result")
  expect_output(print(cp(r, method = "CUSUM")), "CUSUM.*linear trend")
  expect_output(table <- summary(out, alpha = c(0.05, 1)), "n_increase")
  expect_equal(table$n_significant[2], 24)
  expect_equal(table$n_significant[1],
               sum(terra::values(out$stats$p) <= 0.05))
  expect_no_error(plot(out))
  expect_no_error(plot(out, panels = "magnitude", alpha = 0.1))
  expect_output(changepoint_test(r, verbose = FALSE), "median_changepoint")
  none <- cp(to_raster(matrix(5, 4, 12)))
  expect_true(is.na(summary(none, verbose = FALSE)$median_changepoint[1]))
  expect_no_error(plot(none, panels = c("direction", "changepoint")))
})

test_that("SUPW warns if it is combined with another prewhitening method", {
  withr::local_seed(15)
  r <- to_raster(known_series(20))
  expect_no_warning(white <- supw(r)$series)
  expect_true(all(endsWith(names(white), "_SUPW_prewhitened")))
  other <- prewhiten(r, report = FALSE, verbose = FALSE)$series
  expect_warning(supw(other), "apply it to the original series")
  expect_warning(supw(white), "already prewhitened")
  expect_warning(prewhiten(white, report = FALSE, verbose = FALSE),
                 "another prewhitening method")
  expect_no_warning(prewhiten(other, report = FALSE, verbose = FALSE))
})

test_that("SUPW results can be printed, summarised and drawn", {
  withr::local_seed(14)
  withr::local_pdf(NULL)
  M <- known_series(20)
  M[3, 4] <- NA
  r <- terra::rast(nrows = 4, ncols = 6, nlyrs = 20)
  terra::values(r) <- M
  expect_message(pw <- prewhiten(r, method = "SUPW"), "together with")
  expect_identical(pw$method, "SUPW")
  expect_equal(terra::nlyr(pw$series), 19)
  expect_true(all(is.na(terra::values(pw$series)[3, ])))
  expect_output(print(pw), "SUPW.*all 23 valid cells")
  expect_message(summary(pw), "corrected for bias")
  expect_no_error(plot(pw))
  expect_no_error(plot(pw, which = "histograms"))
  expect_error(workflow_trends(r, prewhiten_method = "SUPW"), "arg")
})

test_that("the range reproduces the percentiles of Buishand (1981, Fig. 2)", {
  withr::local_seed(16)
  n <- 73
  M <- matrix(rnorm(20000 * n), 20000)
  method <- sptrends:::.changepoint_methods()$BuishandR
  size <- abs(method$statistic(M, list(t = 1:n, degree = 0L))$statistic)
  # His standard deviation is over n, and the range is not divided by sqrt(n).
  size <- size * sqrt(n) * sqrt(n / (n - 1))
  expect_equal(unname(quantile(size, c(0.5, 0.95, 0.99))), c(9.4, 13.6, 15.7),
               tolerance = 0.02)
})
