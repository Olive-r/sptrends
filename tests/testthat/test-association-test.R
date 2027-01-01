at <- function(...) association_test(..., report = FALSE, verbose = FALSE)

# Pairs as association_test() builds them, prepared independently.
lagged <- function(x, y, lag) {
  n <- length(x)
  i <- if (lag >= 0) seq_len(n - lag) else (1 - lag):n
  list(x = x[i], y = y[i + lag], t = i)
}

make_raster <- function(M, nrow, ncol, crs = "EPSG:3035") {
  r <- terra::rast(nrows = nrow, ncols = ncol, nlyrs = ncol(M), crs = crs,
                   xmin = 0, xmax = ncol, ymin = 0, ymax = nrow)
  terra::values(r) <- M
  r
}

ar_rows <- function(n_rows, n, phi) {
  E <- matrix(rnorm(n_rows * (n + 50)), n_rows)
  for (j in 2:ncol(E)) E[, j] <- phi * E[, j - 1] + E[, j]
  E[, -(1:50)]
}

# External references ---------------------------------------------------

test_that("the three methods match stats::cor.test()", {
  withr::local_seed(11)
  for (i in 1:60) {
    n <- sample(14:50, 1)
    x <- rnorm(n)
    y <- 0.3 * x + rnorm(n)
    if (i %% 3 == 0) {
      x <- round(x)
      y <- round(y)
    }
    if (i %% 2 == 0) {
      x[3] <- NA
      y[n - 2] <- NA
    }
    lag <- c(-2, 0, 1)[i %% 3 + 1]
    alternative <- c("two.sided", "less", "greater")[i %% 3 + 1]
    pairs <- lagged(x, y, lag)
    for (method in c("pearson", "spearman", "kendall")) {
      got <- at(x, y, method, lag = lag, alternative = alternative)$stats
      ref <- suppressWarnings(stats::cor.test(
        pairs$x, pairs$y, method = method, alternative = alternative,
        exact = FALSE))
      expect_equal(got$estimate, unname(ref$estimate), tolerance = 1e-10)
      expect_equal(got$p, ref$p.value, tolerance = 1e-10)
      if (method != "spearman") {
        expect_equal(got$statistic, unname(ref$statistic), tolerance = 1e-10)
      }
      expect_equal(got$n, sum(stats::complete.cases(pairs$x, pairs$y)))
    }
  }
})

test_that("detrended Pearson matches the equivalent regression", {
  withr::local_seed(12)
  for (i in 1:30) {
    n <- sample(12:50, 1)
    x <- 0.05 * seq_len(n) + rnorm(n)
    y <- 0.2 * x - 0.03 * seq_len(n) + rnorm(n)
    if (i %% 2 == 0) x[c(2, 7)] <- NA
    lag <- c(-1, 0, 2)[i %% 3 + 1]
    pairs <- lagged(x, y, lag)
    got <- at(x, y, "pearson", lag = lag, detrend = TRUE)$stats
    ref <- summary(stats::lm(y ~ x + t, data = pairs))$coefficients
    expect_equal(got$statistic, ref["x", "t value"], tolerance = 1e-9)
    expect_equal(got$p, ref["x", "Pr(>|t|)"], tolerance = 1e-9)
  }
})

test_that("detrending uses the real time axis when steps are irregular", {
  withr::local_seed(13)
  t <- c(1, 2, 3, 7, 8, 12, 13, 14, 20, 21)
  x <- 0.3 * t + rnorm(10)
  y <- -0.2 * t + rnorm(10)
  got <- at(x, y, "pearson", t = t, detrend = TRUE)$stats
  ref <- summary(stats::lm(y ~ x + t))$coefficients
  expect_equal(got$p, ref["x", 4], tolerance = 1e-9)
  expect_error(at(x, y, "pearson", t = t, detrend = TRUE, lag = 1),
               "evenly spaced")
  expect_no_error(at(x, y, "pearson", t = t, lag = 1))
})

test_that("Kendall's tau-b matches the Kendall package, with ties", {
  skip_if_not_installed("Kendall")
  withr::local_seed(14)
  for (i in 1:20) {
    x <- sample(6, 25, replace = TRUE)
    y <- sample(6, 25, replace = TRUE)
    expect_equal(at(x, y, "kendall")$stats$estimate,
                 as.numeric(Kendall::Kendall(x, y)$tau), tolerance = 1e-6)
  }
})

# Calibration -----------------------------------------------------------

test_that("unrelated series give the nominal rate of false positives", {
  withr::local_seed(15)
  X <- ar_rows(6000, 42, 0)
  Y <- ar_rows(6000, 42, 0)
  for (method in c("pearson", "spearman", "kendall")) {
    for (alternative in c("two.sided", "greater")) {
      p <- .association_engine(X, Y, method, alternative = alternative)[, "p"]
      expect_lt(abs(mean(p <= 0.05) - 0.05), 0.012)
    }
  }
  p <- .association_engine(X, Y, "pearson", time = 1:42)[, "p"]
  expect_lt(abs(mean(p <= 0.05) - 0.05), 0.012)
})

test_that("detrend removes the effect of a shared trend, not of AR(1)", {
  withr::local_seed(16)
  trend <- matrix(0.05 * (1:42), 6000, 42, byrow = TRUE)
  X <- ar_rows(6000, 42, 0) + trend
  Y <- ar_rows(6000, 42, 0) + trend
  rate <- function(X, Y, time = NULL) {
    mean(.association_engine(X, Y, "pearson", time = time)[, "p"] <= 0.05)
  }
  expect_gt(rate(X, Y), 0.3)
  expect_lt(abs(rate(X, Y, 1:42) - 0.05), 0.012)
  X <- ar_rows(6000, 42, 0.7)
  Y <- ar_rows(6000, 42, 0.7)
  expect_gt(rate(X, Y, 1:42), 0.12)
})

test_that("real association is detected with the correct sign", {
  withr::local_seed(17)
  X <- ar_rows(500, 42, 0)
  Y <- -0.9 * X + 0.5 * ar_rows(500, 42, 0)
  for (method in c("pearson", "spearman", "kendall")) {
    res <- .association_engine(X, Y, method)
    expect_true(all(res[, "estimate"] < 0))
    expect_true(all(res[, "p"] < 0.001))
  }
})

# Contract used by FDR, resampling and cluster procedures ---------------

test_that("the function and the engine give identical results", {
  withr::local_seed(18)
  X <- ar_rows(30, 20, 0.3)
  Y <- ar_rows(30, 20, 0.3)
  X[4, 5] <- NA
  a <- at(make_raster(X, 5, 6), make_raster(Y, 5, 6), "spearman", lag = 1)
  e <- .association_engine(X[, 1:19], Y[, 2:20], "spearman", min_obs = 10)
  expect_equal(unname(terra::values(a$stats)), unname(e))

  # The same must hold for series in any other order.
  o <- sample(20)
  a <- at(make_raster(X[, o], 5, 6), make_raster(Y, 5, 6), "pearson")
  e <- .association_engine(X[, o], Y, "pearson", min_obs = 5)
  expect_equal(unname(terra::values(a$stats)), unname(e))
})

test_that("z is signed and carries the two-sided p-value in every method", {
  withr::local_seed(19)
  X <- ar_rows(200, 15, 0)
  Y <- 0.5 * X + ar_rows(200, 15, 0)
  X[1:50, 1:4] <- NA
  for (method in c("pearson", "spearman", "kendall")) {
    e <- .association_engine(X, Y, method)
    expect_equal(2 * stats::pnorm(-abs(e[, "z"])), e[, "p"],
                 tolerance = 1e-8)
    expect_true(all(sign(e[, "z"]) == sign(e[, "estimate"])))
  }
  # z keeps the sign of the association with a one-sided alternative.
  g <- .association_engine(X, Y, "pearson", alternative = "greater")
  expect_equal(g[, "z"], .association_engine(X, Y, "pearson")[, "z"])
  # Extremely small p-values do not produce an infinite z.
  x <- matrix(1:400 + 0, 1)
  strong <- .association_engine(x, x + 20 * sin(x), "pearson")
  expect_equal(strong[, "p"], c(p = 0))
  expect_true(is.finite(strong[, "z"]))
})

test_that("the p-value layer goes directly into fdr_correction()", {
  withr::local_seed(20)
  X <- ar_rows(100, 20, 0)
  Y <- X + 0.3 * ar_rows(100, 20, 0)
  Y[51:100, ] <- ar_rows(50, 20, 0)
  a <- at(make_raster(X, 10, 10), make_raster(Y, 10, 10), "pearson")
  f <- fdr_correction(a$stats$p, method = "BH", report = FALSE,
                      verbose = FALSE)
  expect_s3_class(f, "fdr")
  expected <- sum(stats::p.adjust(terra::values(a$stats$p), "BH") <= 0.05)
  expect_gte(expected, 50)
  expect_output(print(f), as.character(expected))
})

test_that("blocks and parallel execution do not change the result", {
  withr::local_seed(21)
  X <- ar_rows(57, 15, 0)
  Y <- ar_rows(57, 15, 0)
  all_at_once <- .association_engine(X, Y, "kendall")
  expect_identical(.association_run(X, Y, "kendall", block_size = 10),
                   all_at_once)
  .skip_unless_parallel_tests()
  expect_identical(.association_run(X, Y, "kendall", n_cores = 2),
                   all_at_once)
})

test_that("the settings needed to repeat the test are stored", {
  a <- at(1:30 + sin(1:30), cos(1:30), "pearson", t = 1991:2020, lag = -2,
          detrend = TRUE, alternative = "less")
  expect_s3_class(a, c("association_test", "sptrends"), exact = TRUE)
  expect_identical(a$lag, -2L)
  expect_match(a$leads, "^y leads x by 2")
  expect_true(a$detrend)
  expect_identical(a$alternative, "less")
  expect_equal(a$interval, list(x = c(1993, 2020), y = c(1991, 2018)))
  expect_identical(a$min_obs, 6L)
  expect_identical(a$input, c(x = "vector", y = "vector"))
})

# Inputs ----------------------------------------------------------------

test_that("the four input combinations agree", {
  withr::local_seed(22)
  X <- ar_rows(12, 20, 0)
  v <- rnorm(20)
  r <- make_raster(X, 3, 4)
  rv <- at(r, v, "pearson", lag = 1)
  vr <- at(v, r, "pearson", lag = -1)
  expect_equal(terra::values(rv$stats), terra::values(vr$stats))
  rr <- at(r, make_raster(matrix(v, 12, 20, byrow = TRUE), 3, 4), "pearson",
           lag = 1)
  expect_equal(terra::values(rv$stats), terra::values(rr$stats))
  vv <- at(X[5, ], v, "pearson", lag = 1)$stats
  expect_equal(unlist(vv), terra::values(rv$stats)[5, ])
  expect_true(terra::compareGeom(rv$stats, r, lyrs = FALSE))
  expect_named(rv$stats, c("estimate", "statistic", "z", "p", "n"))
})

test_that("missing, infinite and constant series are handled by cell", {
  withr::local_seed(23)
  X <- ar_rows(6, 20, 0)
  Y <- ar_rows(6, 20, 0)
  X[1, ] <- NA
  X[2, ] <- 0.1
  X[3, 1:12] <- NA
  Y[4, 2] <- Inf
  X[5, ] <- 0.1 * (1:20) + 1e6
  for (method in c("pearson", "spearman", "kendall")) {
    p <- .association_engine(X, Y, method, min_obs = 10)
    expect_equal(unname(is.na(p[, "p"])),
                 c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
    expect_equal(p[[4, "n"]], 19)
    expect_false(any(is.nan(p)))
  }
  # A perfect line has nothing left after removing its trend.
  p <- .association_engine(X, Y, "pearson", time = 1:20, min_obs = 10)
  expect_true(is.na(p[5, "p"]))
  expect_false(is.na(p[6, "p"]))
  expect_message(
    association_test(make_raster(X, 2, 3), make_raster(Y, 2, 3), "kendall",
                     report = FALSE),
    "2 of 5 cells with data not tested")
})

test_that("identical series give an association of exactly one", {
  x <- c(3, 1, 4, 1.5, 9, 2.6, 5, 3.5, 8, 9.7, 11, 0)
  for (method in c("pearson", "spearman", "kendall")) {
    expect_equal(at(x, x, method)$stats$estimate, 1)
    expect_equal(at(x, -x, method)$stats$estimate, -1)
  }
})

test_that("invalid requests stop with a specific message", {
  x <- sin(1:20)
  y <- cos(1:20)
  expect_error(at(x, y), "'method' must be one of")
  expect_error(at(x, y, c("pearson", "kendall")), "no default")
  expect_error(at(x, y, "other"), "'method' must be one of")
  expect_error(at(x, y, "spearman", detrend = TRUE), "only available with")
  expect_error(at(x, y, "kendall", detrend = TRUE), "only available with")
  expect_error(at(x, y, "pearson", detrend = NA), "TRUE or FALSE")
  expect_error(at(x, y, "pearson", lag = 1.5), "integer")
  expect_error(at(x, y, "pearson", lag = 17), "time steps remain")
  expect_error(at(x, y, "pearson", lag = 40), "Only 0 time steps")
  expect_error(at(x, y, "pearson", min_obs = 2), "at least 3")
  expect_error(at(x, y, "pearson", alpha = c(0.1, 0.05)), "alpha")
  expect_error(at(x, y[-1], "pearson"), "same number of time steps")
  expect_error(at("a", y, "pearson"), "numeric vector")
  expect_error(at(as.matrix(x), y, "pearson"), "numeric vector")
  expect_error(at(rep(1, 20), y, "pearson"), "No series could be tested")
  r <- make_raster(matrix(rnorm(80), 4), 2, 2)
  other <- make_raster(matrix(rnorm(80), 4), 1, 4)
  expect_error(at(r, other, "pearson"), "same grid")
})

test_that("dates are recovered, compared and reported", {
  withr::local_seed(24)
  r <- make_raster(matrix(rnorm(80), 4), 2, 2)
  s <- make_raster(matrix(rnorm(80), 4), 2, 2)
  v <- rnorm(20)
  expect_message(association_test(r, s, "pearson", report = FALSE),
                 "paired by position")
  terra::time(r) <- as.Date(sprintf("%d-07-01", 2001:2020))
  expect_message(association_test(r, v, "pearson", report = FALSE),
                 "only one variable has dates")
  terra::time(s) <- as.Date(sprintf("%d-07-01", 2002:2021))
  expect_error(at(r, s, "pearson"), "different dates")
  expect_error(at(r, s, "pearson", t = 1:20), "different dates")
  terra::time(s) <- terra::time(r)
  a <- at(r, s, "pearson", lag = 1, detrend = TRUE)
  expect_true(a$time$verified)
  expect_identical(format(a$interval$y), c("2002-07-01", "2020-07-01"))
  expect_error(
    at(r, v, "pearson", t = as.Date(sprintf("%d-07-01", 2011:2030))),
    "does not match")
})

test_that("annual and monthly dates count as evenly spaced", {
  regular <- function(d) .trend_axis(as.Date(d))$regular
  expect_true(regular(seq(as.Date("2000-01-01"), by = "month",
                          length.out = 30)))
  expect_true(regular(seq(as.Date("2000-03-01"), by = "year",
                          length.out = 10)))
  expect_true(regular(seq(as.Date("2000-01-01"), by = "16 days",
                          length.out = 10)))
  expect_true(regular(c("2001-01-31", "2001-02-28", "2001-03-31")))
  expect_false(regular(c("2001-01-01", "2001-02-01", "2001-04-01")))
})

# Output ----------------------------------------------------------------

test_that("warnings on trend and autocorrelation appear when they apply", {
  withr::local_seed(25)
  t <- 1:40
  x <- 0.2 * t + rnorm(40)
  y <- 0.2 * t + rnorm(40)
  expect_message(association_test(x, y, "pearson", report = FALSE),
                 "both variables have a linear trend")
  quiet <- at(x, y, "pearson", detrend = TRUE)
  expect_false(any(grepl("linear trend", .association_notes(quiet))))
  ar <- ar_rows(2, 40, 0.9)
  expect_match(.association_notes(at(ar[1, ], ar[2, ], "spearman")),
               "autocorrelated", all = FALSE)
})

test_that("raster output points to fdr_correction(); a single test does not", {
  withr::local_seed(26)
  a <- at(make_raster(ar_rows(25, 20, 0), 5, 5),
          make_raster(ar_rows(25, 20, 0), 5, 5), "kendall")
  expect_output(print(a), "uncorrected for multiple testing")
  expect_output(print(a), "fdr_correction\\(\\)")
  expect_output(tab <- summary(a, alpha = c(0.05, 0.01)), "fdr_correction")
  expect_equal(nrow(tab), 2)
  expect_equal(tab$n_significant, tab$n_positive + tab$n_negative)
  single <- at(rnorm(20), rnorm(20), "kendall")
  printed <- paste(capture.output(print(single)), collapse = " ")
  expect_match(printed, "Estimate")
  expect_no_match(printed, "multiple testing")
})

test_that("maps, histograms and the report run without error", {
  withr::local_seed(27)
  withr::local_pdf(NULL)
  r <- make_raster(ar_rows(25, 20, 0), 5, 5)
  s <- make_raster(ar_rows(25, 20, 0), 5, 5)
  a <- at(r, s, "pearson")
  expect_no_error(plot(a))
  expect_no_error(plot(a, panels = "estimate", legend = "bottom",
                       palette = c("brown", "white", "darkgreen")))
  expect_no_error(plot(a, which = "histograms"))
  expect_message(plot(at(rnorm(20), rnorm(20), "pearson")), "no map")
  expect_output(association_test(r, s, "pearson", verbose = FALSE),
                "Cells tested: 25")
  path <- withr::local_tempfile()
  association_maps(a, panels = "pvalue", path = path)
  association_histograms(a, path = path)
  expect_true(file.exists(paste0(path, "_pvalue_map.png")))
  csv <- withr::local_tempfile(fileext = ".csv")
  capture.output(suppressMessages(association_summary(a, path = csv)))
  expect_true(file.exists(csv))
})

test_that("the bundled MEI.v2 index matches the years of the NDVI data", {
  mei <- utils::read.csv(example_data("mei_v2/mei_v2_annual.csv"))
  expect_identical(mei$year, 1982:2023)
  expect_false(anyNA(mei$mei))
  ndvi <- read_ordered_stack(example_data("vhp_ndvi"), report = FALSE,
                             verbose = FALSE)
  a <- at(mei$mei, ndvi, "pearson", t = mei$year, lag = 1, detrend = TRUE)
  expect_equal(a$interval, list(x = c(1982, 2022), y = c(1983, 2023)))
  expect_gt(sum(terra::values(a$stats$n) == 41, na.rm = TRUE), 15000)
})

test_that("printed results cover two vectors without dates and datetimes", {
  withr::local_seed(28)
  x <- 0.2 * (1:40) + rnorm(40)
  y <- 0.2 * (1:40) + rnorm(40)
  a <- at(x, y, "pearson")
  out <- paste(capture.output(tab <- summary(a)), collapse = " ")
  expect_match(out, "positions, no dates")
  expect_match(out, "Note: both variables have a linear trend")
  expect_equal(tab$n_valid, 1)
  for (method in c("spearman", "kendall")) {
    expect_output(print(at(x, y, method)), .association_label(method))
  }

  r <- make_raster(matrix(rnorm(160), 4), 2, 2)
  s <- make_raster(matrix(rnorm(160), 4), 2, 2)
  hours <- as.POSIXct("2020-01-01", tz = "UTC") + 3600 * (0:39)
  terra::time(r) <- hours
  terra::time(s) <- hours
  b <- at(r, s, "pearson", detrend = TRUE)
  expect_true(b$time$verified)
  expect_output(summary(b), "Shared linear trend: removed")

  X <- ar_rows(20, 40, 0) + rep(0.2 * (1:40), each = 20)
  Y <- ar_rows(20, 40, 0) + rep(0.2 * (1:40), each = 20)
  trending <- at(make_raster(X, 4, 5), make_raster(Y, 4, 5), "pearson")
  expect_output(print(trending), "linear trend in [0-9]+% of cells")
  few <- .association_engine(X[, 1:3], Y[, 1:3], "pearson", min_obs = 4)
  expect_true(all(is.na(few[, "p"])))
})

test_that("dates are compared between classes, and never verified unseen", {
  withr::local_seed(29)
  r <- make_raster(ar_rows(4, 20, 0), 2, 2)
  y <- rnorm(20)
  days <- as.Date(sprintf("%d-07-01", 2001:2020))
  other <- as.Date(sprintf("%d-07-01", 1961:1980))
  clock <- function(d) as.POSIXct(paste(d, "12:00"), tz = "UTC")
  check <- function(stored, t) {
    terra::time(r) <- stored
    at(r, y, "pearson", t = t)$time$verified
  }
  for (stored in list(days, clock(days))) {
    for (good in list(days, clock(days), 2001:2020)) {
      expect_true(check(stored, good))
    }
    for (bad in list(other, clock(other), 1961:1980)) {
      expect_error(check(stored, bad), "does not match")
    }
    expect_false(check(stored, 1:20))
  }
  expect_error(check(clock(days), clock(days) + 3600), "does not match")
  terra::time(r) <- days
  expect_message(association_test(r, y, "pearson", t = 1:20, report = FALSE),
                 "calendar is not verified")
  s <- r
  terra::time(s) <- clock(days)
  expect_true(at(r, s, "pearson")$time$verified)
  terra::time(s) <- clock(other)
  expect_error(at(r, s, "pearson"), "different dates")
  expect_false(.same_time(1:3, 1:4))
  terra::time(r, tstep = "years") <- 2001:2020
  expect_true(at(r, y, "pearson", t = days)$time$verified)
  expect_error(at(r, y, "pearson", t = other), "does not match")
})

test_that("autocorrelation is reported when both have the same sign", {
  withr::local_seed(30)
  plus <- ar_rows(300, 60, 0.7)
  minus <- ar_rows(300, 60, -0.7)
  share <- function(X, Y) {
    mean(.association_diagnostics(X, Y, 1:60, FALSE, rep(TRUE, 300))[, 2])
  }
  expect_gt(share(plus, plus[300:1, ]), 0.9)
  expect_gt(share(minus, minus[300:1, ]), 0.9)
  expect_equal(share(plus, minus), 0)
  expect_match(.association_notes(at(minus[1, ], minus[2, ], "kendall")),
               "same sign", all = FALSE)
})

test_that("cells with and without missing values give the same results", {
  withr::local_seed(31)
  X <- ar_rows(60, 30, 0.3)
  X[41:60, 7] <- NA
  X[1, ] <- 1e8 + 1e-9 * (1:30)
  y <- matrix(ar_rows(1, 30, 0.3), 1)
  for (method in c("pearson", "spearman", "kendall")) {
    mixed <- .association_engine(X, y, method)
    swapped <- .association_engine(y, X, method)
    apart <- rbind(.association_engine(X[1:40, ], y, method),
                   .association_engine(X[41:60, ], y, method))
    full <- .association_engine(X, y[rep(1, 60), ], method)
    expect_equal(mixed, apart, tolerance = 1e-12)
    expect_equal(mixed, swapped, tolerance = 1e-12)
    expect_equal(mixed, full, tolerance = 1e-12)
  }
  tested <- rep(TRUE, 60)
  flags <- .association_diagnostics(X, y, 1:30, FALSE, tested)
  expect_equal(flags, .association_diagnostics(y, X, 1:30, FALSE, tested))
  expect_false(anyNA(flags))
  expect_equal(flags[1, "shared_trend"], c(shared_trend = 0))
  # The same checks computed cell by cell.
  one <- t(vapply(1:60, function(i) {
    u <- is.finite(X[i, ])
    z <- (1:30)[u]
    e <- function(v) {
      w <- numeric(30)
      w[u] <- resid(lm(v[u] ~ z))
      r <- sum(w[-1] * w[-30]) / sum(w^2)
      sign(r) * (abs(r) > qnorm(0.95) / sqrt(sum(u)))
    }
    p <- function(v) cor.test(v[u], z)$p.value
    c(p(X[i, ]) <= 0.05 && p(y[1, ]) <= 0.05, e(X[i, ]) * e(y[1, ]) > 0)
  }, numeric(2)))
  expect_equal(unname(flags[-1, ]), one[-1, ])
})
