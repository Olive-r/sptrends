# Change-point methods. Each one is described here and nowhere else, so that a
# new method is added by writing one entry. Every method works on a matrix
# (cells in rows, time steps in columns) without missing values, and receives
# 'setup', a list with the time of each layer ('t') and the degree of the
# trend ('degree'):
#   label       name shown to the user
#   min_layers  shortest series accepted
#   uses_trend  whether the 'trend' argument applies
#   prepare     computed once per cell; its columns can be permuted in time,
#               so a permutation loop does not repeat this step
#   statistic   signed statistic (positive: increase) and index of the last
#               time step before the change
#   magnitude   size of the change at that position
#   p_value     two-sided p-value of the statistic
#' @noRd
.changepoint_methods <- function() {
  list(
    Pettitt = list(
      label = "Pettitt", min_layers = 4L, uses_trend = FALSE,
      prepare = function(X) .row_ranks(X, is.finite(X)),
      statistic = .pettitt_statistic, magnitude = .median_shift,
      p_value = .pettitt_p_value),
    SNHT = .partial_sum_method("SNHT"),
    BuishandR = .partial_sum_method("Buishand range"),
    BuishandU = .partial_sum_method("Buishand U"),
    CUSUM = .partial_sum_method("CUSUM", min_layers = 10L, uses_trend = TRUE)
  )
}

# Entry of a method based on the partial sums of the residuals.
#' @noRd
.partial_sum_method <- function(label, min_layers = 4L, uses_trend = FALSE) {
  statistic <- function(X, setup) .partial_sum_statistic(X, setup, label)
  list(
    label = label, min_layers = min_layers, uses_trend = uses_trend,
    prepare = identity, statistic = statistic, magnitude = .fitted_step,
    p_value = function(x, setup) .simulated_p_value(x, setup, statistic))
}

# Column position of every value of X, sorted within its row.
#' @noRd
.changepoint_order <- function(X) {
  order(rep(seq_len(nrow(X)), ncol(X)), as.vector(X), method = "radix")
}

#' @noRd
.changepoint_medians <- function(X) {
  n <- ncol(X)
  values <- matrix(as.vector(X)[.changepoint_order(X)], nrow(X), n,
                   byrow = TRUE)
  (values[, floor((n + 1) / 2)] + values[, ceiling((n + 1) / 2)]) / 2
}

# U[t] = 2 * (sum of the first t ranks) - t * (n + 1); K = max |U|. U is
# negative when the values before t are the lowest, so the sign is reversed.
#' @noRd
.pettitt_statistic <- function(ranks, setup = NULL) {
  n <- ncol(ranks)
  total <- largest <- numeric(nrow(ranks))
  index <- rep(NA_integer_, nrow(ranks))
  for (i in seq_len(n - 1L)) {
    total <- total + ranks[, i]
    U <- i * (n + 1) - 2 * total
    higher <- abs(U) > abs(largest)
    largest[higher] <- U[higher]
    index[higher] <- i
  }
  list(statistic = largest, index = index)
}

#' @noRd
.pettitt_p_value <- function(statistic, setup) {
  n <- length(setup$t)
  pmin(1, 2 * exp(-6 * statistic^2 / (n^3 + n^2)))
}

# Median after the change minus median before it.
#' @noRd
.median_shift <- function(X, index, setup) {
  n <- ncol(X)
  shift <- rep(NA_real_, nrow(X))
  for (i in unique(stats::na.omit(index))) {
    cells <- which(index == i)
    before <- X[cells, seq_len(i), drop = FALSE]
    after <- X[cells, (i + 1L):n, drop = FALSE]
    shift[cells] <- .changepoint_medians(after) - .changepoint_medians(before)
  }
  shift
}

# Orthonormal basis of a polynomial trend over the time of the layers; of
# degree 0, a constant level.
#' @noRd
.trend_basis <- function(setup) {
  time <- setup$t - mean(setup$t)
  qr.Q(qr(outer(time / max(abs(time)), 0:setup$degree, `^`)))
}

# Tests based on S[i], the sum of the first i residuals of the level or the
# trend, divided by their standard deviation s:
#   SNHT            max of S[i]^2 / s^2 * n / (i * (n - i))
#   Buishand range  (max S - min S) / (s * sqrt(n))
#   Buishand U      sum of S[i]^2 / s^2 / (n * (n + 1))
#   CUSUM           max of |S[i]| / (s * sqrt(n)), with s over n
# The change is at the largest term and, for both Buishand tests, at the
# largest |S|. S is negative when the values before the change are low, so the
# sign is reversed. Series that follow the level or the trend exactly have no
# residuals to test.
#' @noRd
.partial_sum_statistic <- function(X, setup, test) {
  n <- ncol(X)
  basis <- .trend_basis(setup)
  residuals <- X - tcrossprod(X %*% basis, basis)
  variance <- rowSums(residuals^2) / if (test == "CUSUM") n else n - 1
  exact <- variance <= 1e-24 * rowMeans(X^2)
  variance[exact] <- 1
  residuals[exact, ] <- 0
  position <- seq_len(n - 1L)
  weight <- if (test == "SNHT") n / (position * (n - position)) else
    rep(1, n - 1L)
  total <- direction <- largest <- squares <- top <- bottom <-
    numeric(nrow(X))
  index <- rep(NA_integer_, nrow(X))
  for (i in position) {
    total <- total + residuals[, i]
    term <- total^2 * weight[i]
    squares <- squares + total^2
    top <- pmax(top, total)
    bottom <- pmin(bottom, total)
    higher <- term > largest
    largest[higher] <- term[higher]
    direction[higher] <- -sign(total[higher])
    index[higher] <- i
  }
  size <- switch(test,
    SNHT = largest / variance,
    `Buishand range` = (top - bottom) / sqrt(variance * n),
    `Buishand U` = squares / variance / (n * (n + 1)),
    CUSUM = sqrt(largest / variance / n))
  list(statistic = size * direction, index = index)
}

# Size of the step when it is fitted together with the level or the trend;
# without a trend, the difference between the means.
#' @noRd
.fitted_step <- function(X, index, setup) {
  basis <- .trend_basis(setup)
  size <- rep(NA_real_, nrow(X))
  for (i in unique(stats::na.omit(index))) {
    cells <- which(index == i)
    after <- as.numeric(seq_along(setup$t) > i)
    after <- after - drop(basis %*% crossprod(basis, after))
    size[cells] <- drop(X[cells, , drop = FALSE] %*% after) / sum(after^2)
  }
  size
}

# The null distribution depends only on the time of the layers and the trend:
# it is simulated once, with a fixed seed, for all the cells.
#' @noRd
.simulated_p_value <- function(x, setup, statistic, n_sim = 100000L) {
  n <- length(setup$t)
  null <- withr::with_seed(1, {
    matrix(stats::rnorm(n_sim * n), n_sim, n)
  })
  null <- sort(abs(statistic(null, setup)$statistic))
  above <- n_sim - findInterval(abs(x), null, left.open = TRUE)
  (above + 1) / (n_sim + 1)
}

# Statistic, position and size of the change in a block of complete series.
# The column for the p-values is filled when all the blocks are finished.
#' @noRd
.changepoint_block <- function(X, method, setup) {
  found <- method$statistic(method$prepare(X), setup)
  cbind(found$statistic, NA_real_, found$index,
        method$magnitude(X, found$index, setup))
}

#' Cell-wise test for an abrupt change
#'
#' Tests, in every cell of a raster time series, whether the series has an
#' abrupt change in level, and returns its statistic, p-value, position and
#' size. The p-values can be passed directly to [fdr_correction()].
#'
#' **Function type:** **Core function** -- a cell-wise test, independent of
#' TST and RTA. Typically followed by [fdr_correction()].
#'
#' @section Typical use:
#'
#' Use it when the question is *when* a series changed, rather than whether it
#' increases or decreases steadily: a fire, a dam, a change of land use or of
#' sensor. For a gradual change use [trend_test()].
#'
#' Start with the default, Pettitt's test. If the series may also have a
#' gradual trend, as most climate and vegetation series do, compare it with
#' `method = "CUSUM"`. If consecutive time steps are correlated, use
#' [prewhiten()] first, with `method = "SUPW"`. Then apply [fdr_correction()]
#' to `p`.
#'
#' @section Methodological details:
#'
#' **One change per series**
#'
#' Every method looks for a single change. A series with several is not
#' divided into parts, and two changes in opposite directions may cancel out.
#' `"BuishandR"` is the most sensitive to them, although it gives a single
#' position.
#'
#' **Abrupt or gradual change**
#'
#' A test for an abrupt change does not prove that the change was abrupt. Most
#' of them compare "the level is constant" with "the level changed once". A
#' gradual trend is neither, but it is much further from the first than from
#' the second: the values at the end differ from those at the beginning, the
#' test is significant, and the change is placed near the middle of the
#' series, where nothing happened. Lund et al. (2023) describe this as one of
#' the common pitfalls of change-point analysis.
#'
#' The methods answer two different questions:
#'
#' - *Did the level change?* `"Pettitt"`, `"SNHT"`, `"BuishandR"` and
#'   `"BuishandU"`. They are powerful, and significant with any change, abrupt
#'   or gradual. Read them as tests of homogeneity.
#' - *Is there an abrupt change in addition to the gradual one?* `"CUSUM"`. The
#'   gradual trend is part of the null hypothesis, so it does not count as a
#'   change.
#'
#' The second answer depends on the shape given to the trend. A linear trend
#' has no effect on `trend = "linear"`, nor a parabola on
#' `trend = "quadratic"`, but a gradual change of another shape, such as one
#' that accelerates and then stops, may still be reported as abrupt. No method
#' separates both in every case: a gradual change completed in a few time
#' steps and an abrupt one are almost the same series.
#'
#' It also has a price. Part of an abrupt change resembles a trend and is
#' absorbed by it, so that `"CUSUM"` detects fewer real changes, and
#' `trend = "quadratic"` hardly detects those near the ends of the series. A
#' result that is not significant does not mean that there was no abrupt
#' change.
#'
#' In practice, compare both answers. If only the first group is significant,
#' a gradual change is a sufficient explanation. If `"CUSUM"` is significant
#' too, an abrupt change is supported, provided that consecutive time steps
#' are not strongly correlated: `"CUSUM"` does not correct serial
#' correlation, which also produces false changes in it. Look at the series
#' with [inspect_ts_cell()] before describing a change as a break.
#'
#' Prewhitening does not solve this: it removes serial correlation, not the
#' gradual trend, and Pettitt's test is still significant with it.
#'
#' A seasonal cycle has the same effect as a trend: the mean is not constant
#' without any change (Lund et al., 2023). Use annual series, or remove the
#' cycle first with [compute_anomalies()].
#'
#' **What a significant result means**
#'
#' The null hypothesis is that the series has no change. A small *p*-value
#' says that differences as large as the one observed are rare in series
#' without change. It does not say that the change was abrupt, that there was
#' only one, or what caused it. Nor does it measure the size of the change,
#' given by `magnitude`: in long series a very small change can be
#' significant.
#'
#' The *p*-value already takes into account that every position was tried: the
#' position is not chosen first and tested later as if it were known.
#'
#' One test is carried out per cell, so that many cells without change are
#' significant by chance. Apply [fdr_correction()] to `p` before reporting
#' which cells changed. This correction takes the *p*-values as they are: it
#' deals with the number of tests, and does not repair *p*-values that are too
#' small because of a gradual trend or serial correlation.
#'
#' **Methods for a change in level**
#'
#' - `"Pettitt"` (Pettitt, 1979) compares the ranks of the values before and
#'   after every possible position. It assumes no distribution and is little
#'   affected by extreme values. Its *p*-value is the approximation given by
#'   Pettitt, conservative in short series.
#' - `"SNHT"` (Alexandersson, 1986), the standard normal homogeneity test,
#'   compares means. It is the most sensitive to changes near the ends of the
#'   series, and extreme values produce false changes.
#' - `"BuishandR"` and `"BuishandU"` (Buishand, 1982) use the range and the sum
#'   of squares of the partial sums of deviations from the mean. The range is
#'   suitable when the level changes for some time and then returns, and has
#'   little power when that period is short (Buishand, 1981). Except for a
#'   constant, `"BuishandU"` is the sum of squared CUSUM statistics that Lund
#'   et al. (2023) recommend for a single change.
#'
#' **CUSUM test with a trend**
#'
#' The trend is fitted to the whole series and removed, and the statistic is
#' the largest partial sum of the residuals, in absolute value.
#' `trend = "linear"` is the test of Gallagher et al. (2013);
#' `trend = "quadratic"` applies the same statistic to a curved trend, based on
#' the partial sums of polynomial regression residuals (MacNeill, 1978).
#'
#' **Simulated *p*-values**
#'
#' Except for Pettitt's test, the *p*-value is obtained from 100,000 simulated
#' series without change, of the same length, with independent normal values.
#' The smallest one possible is therefore 0.00001.
#'
#' **Serial correlation and prewhitening**
#'
#' All the methods assume independent time steps. In many environmental series
#' a high value tends to be followed by another high value. The series then
#' stays above or below its mean for several steps, which looks like a change,
#' and the tests find many false ones (Robbins et al., 2011; Serinaldi and
#' Kilsby, 2016). Lund et al. (2023) recommend prewhitening correlated series
#' before testing for a single change.
#'
#' As in the analysis of trends, prewhitening is a separate step, carried out
#' before the test with [prewhiten()]:
#'
#' ```
#' prewhiten(x, method = "SUPW")    removes serial correlation
#'     |
#' changepoint_test()               tests the change
#'     |
#' fdr_correction()                 corrects for multiple testing
#' ```
#'
#' There are two options:
#'
#' - **`"SUPW"`, recommended here.** Serinaldi and Kilsby (2016) proposed it
#'   for Pettitt's test. It estimates the correlation together with the
#'   change, so that the change is not taken for correlation. SUPW is a
#'   prewhitening method, not another change-point test: the *p*-value is
#'   still that of Pettitt's test.
#' - **The methods for trends**, such as `"TFPW_WS"` or `"TFPW_Z"`. They
#'   preserve a linear trend, not a change in level: part of the change is
#'   taken for correlation, and fewer real changes are usually detected.
#'   `"TFPW_Y"` may leave many false changes, and `"VCTFPW"` may hide most of
#'   the real ones.
#'
#' Choose one of them. They are alternatives, not successive steps: `"SUPW"` is
#' already a complete prewhitening and should not be combined with another
#' method.
#'
#' In both cases there are fewer false changes, but also fewer real ones
#' detected, and more so the stronger the correlation. In short series with
#' strong correlation some excess of false changes remains. Without serial
#' correlation, prewhitening is unnecessary.
#'
#' `"SUPW"` and `"TFPW_Y"` return one time step fewer, the first one: give the
#' remaining times in `t`.
#'
#' **Position and size of the change**
#'
#' They are calculated in every cell, also where the test is not significant,
#' and have no meaning there. Where it is significant, the size is somewhat
#' overestimated, because the position was chosen for being the most
#' different.
#'
#' **Large rasters**
#'
#' Series are read and tested in blocks of cells, and only the results are
#' kept in memory.
#'
#' @section Quality assurance:
#'
#' The statistics and positions of `"Pettitt"`, `"SNHT"`, `"BuishandR"` and
#' `"BuishandU"` match those of the `trend` package, and those of `"CUSUM"`,
#' with both trends, match the OLS-CUSUM process of `strucchange` (Zeileis et
#' al., 2002), which divides by the residual standard error instead of the
#' standard deviation over `n`. The *p*-values of `strucchange` are not used:
#' they do not take into account that a trend was fitted.
#'
#' As in `trend`, the range is divided by the standard deviation over `n - 1`
#' and by the square root of `n`. Buishand (1981) uses the standard deviation
#' over `n`; the *p*-value is the same. The percentiles published there for 73
#' years are reproduced.
#'
#' @param x A `terra::SpatRaster`; each layer is one time step, in
#'   increasing chronological order. Cells with a missing or non-finite value
#'   in any layer are excluded.
#' @param method Change-point test. `"Pettitt"` (default), `"SNHT"`,
#'   `"BuishandR"` (range) and `"BuishandU"` detect a change in level, abrupt
#'   or gradual; `"CUSUM"` detects an abrupt change in addition
#'   to a gradual trend.
#' @param trend Shape of the gradual trend for `method = "CUSUM"`: `"linear"`
#'   (default) or `"quadratic"`.
#' @param t Numeric vector with the time of each layer, such as the years,
#'   finite and strictly increasing. Used to express the position of the
#'   change and to fit the trend of `"CUSUM"`. Default `NULL`: `1:nlyr(x)`.
#' @param alpha Numeric vector of significance thresholds for the report,
#'   uncorrected for multiple testing.
#' @param report Logical. If `TRUE` (default), print a summary and draw the
#'   maps.
#' @param verbose Logical. Print progress messages and elapsed time.
#'
#' @return A list of class `c("changepoint_test", "sptrends")`, with:
#'   \item{stats}{A four-layer `SpatRaster`: `statistic`, positive for an
#'     increase and negative for a decrease (`K`, `T0`, `R`, `U` or the
#'     largest sum); `p`;
#'     `changepoint`, the last time **before** the change, in the units of
#'     `t`; and `magnitude`, the size of the change: the median after it
#'     minus the median before it for Pettitt, the difference between means
#'     for SNHT and Buishand, and the step fitted together with the trend for
#'     CUSUM. Series that are constant, or follow the
#'     trend of CUSUM exactly, have `statistic = 0`, `p = 1` and no position
#'     or magnitude.}
#'   \item{method}{The test used.}
#'   \item{trend}{The trend of `"CUSUM"`, or `NULL`.}
#'   \item{t}{The time of each layer.}
#'
#' @references
#' Methods for a change in level:
#' - Pettitt, A.N. (1979) A non-parametric approach to the change-point
#'   problem. Applied Statistics, 28(2), 126-135. \doi{10.2307/2346729}
#' - Alexandersson, H. (1986) A homogeneity test applied to precipitation
#'   data. Journal of Climatology, 6(6), 661-675.
#'   \doi{10.1002/joc.3370060607}
#' - Buishand, T.A. (1981) The analysis of homogeneity of long-term rainfall
#'   records in the Netherlands. Scientific Report WR 81-7, Royal Netherlands
#'   Meteorological Institute (KNMI), De Bilt.
#' - Buishand, T.A. (1982) Some methods for testing the homogeneity of
#'   rainfall records. Journal of Hydrology, 58(1-2), 11-27.
#'   \doi{10.1016/0022-1694(82)90066-X}
#'
#' Abrupt change in addition to a gradual trend (`method = "CUSUM"`):
#' - Gallagher, C., Lund, R. and Robbins, M. (2013) Changepoint Detection in
#'   Climate Time Series with Long-Term Trends. Journal of Climate, 26(14),
#'   4994-5006. \doi{10.1175/JCLI-D-12-00704.1}
#' - MacNeill, I.B. (1978) Properties of Sequences of Partial Sums of
#'   Polynomial Regression Residuals with Applications to Tests for Change of
#'   Regression at Unknown Times. The Annals of Statistics, 6(2), 422-433.
#'   \doi{10.1214/aos/1176344133}
#'
#' On gradual trends, serial correlation and other pitfalls:
#' - Lund, R.B., Beaulieu, C., Killick, R., Lu, Q. and Shi, X. (2023) Good
#'   Practices and Common Pitfalls in Climate Time Series Changepoint
#'   Techniques: A Review. Journal of Climate, 36(23), 8041-8057.
#'   \doi{10.1175/JCLI-D-22-0954.1}
#' - Robbins, M., Gallagher, C., Lund, R. and Aue, A. (2011) Mean shift
#'   testing in correlated data. Journal of Time Series Analysis, 32(5),
#'   498-511. \doi{10.1111/j.1467-9892.2010.00707.x}
#' - Serinaldi, F. and Kilsby, C.G. (2016) The importance of prewhitening in
#'   change point analysis under persistence. Stochastic Environmental
#'   Research and Risk Assessment, 30(2), 763-777.
#'   \doi{10.1007/s00477-015-1041-5}
#'
#' Software used for validation:
#' - Zeileis, A., Leisch, F., Hornik, K. and Kleiber, C. (2002) strucchange:
#'   An R Package for Testing for Structural Change in Linear Regression
#'   Models. Journal of Statistical Software, 7(2), 1-38.
#'   \doi{10.18637/jss.v007.i02}
#'
#' @seealso [prewhiten()] for serial correlation, [trend_test()] for gradual
#'   changes, [fdr_correction()] for
#'   multiple testing and `break_type` in [sim_trend_stack()] to simulate
#'   known breaks.
#'
#' @examples
#' # Annual mean NDVI from the bundled environmental dataset.
#' r <- read_ordered_stack(example_data("vhp_ndvi"), verbose = FALSE)
#'
#' # 1. Serial correlation: SUPW prewhitening, without the first year.
#' pw <- prewhiten(r, method = "SUPW", report = FALSE, verbose = FALSE)
#'
#' # 2. Cells with a change in level.
#' change <- changepoint_test(pw$series, t = 1983:2023, report = FALSE,
#'                            verbose = FALSE)
#' change
#'
#' # 3. Multiple testing.
#' fdr <- fdr_correction(change$stats$p, report = FALSE, verbose = FALSE)
#' print(fdr)
#'
#' \donttest{
#' # An abrupt change in the original series, in addition to a linear trend.
#' step <- changepoint_test(r, method = "CUSUM", report = FALSE)
#' plot(step, panels = "changepoint")
#' }
#'
#' @family Trend test functions
#' @export
changepoint_test <- function(x, method = c("Pettitt", "SNHT", "BuishandR",
                                         "BuishandU", "CUSUM"),
                             trend = c("linear", "quadratic"), t = NULL,
                             alpha = c(0.1, 0.05, 0.01), report = TRUE,
                             verbose = TRUE) {
  finish_timer <- .sptrends_elapsed_timer("changepoint_test()", verbose)
  on.exit(finish_timer(), add = TRUE)
  trend_given <- !missing(trend)
  method <- match.arg(method)
  trend <- match.arg(trend)
  definition <- .changepoint_methods()[[method]]
  if (!inherits(x, "SpatRaster")) stop("'x' must be a terra SpatRaster.")
  alpha <- .validate_probability(alpha, "alpha", vector = TRUE)
  if (trend_given && !definition$uses_trend) {
    stop("'trend' is only applicable when method = \"CUSUM\".")
  }
  n <- terra::nlyr(x)
  if (n < definition$min_layers) {
    stop("'x' must have at least ", definition$min_layers,
         " layers (time steps) for method = \"", method, "\".")
  }
  t <- .validate_time_axis(if (is.null(t)) seq_len(n) else t, n)

  setup <- list(t = t, degree = 0L)
  if (definition$uses_trend) {
    setup$degree <- match(trend, c("linear", "quadratic"))
  }

  results <- matrix(NA_real_, terra::ncell(x), 4L)
  terra::readStart(x)
  on.exit(terra::readStop(x), add = TRUE)
  blocks <- terra::blocks(x, n = 8)
  progress <- .sptrends_progress(blocks$n, "Testing for changes", verbose)
  partial <- 0
  for (b in seq_len(blocks$n)) {
    X <- terra::readValues(x, row = blocks$row[b], nrows = blocks$nrows[b],
                           mat = TRUE)
    n_finite <- rowSums(is.finite(X))
    ok <- n_finite == n
    partial <- partial + sum(!ok & n_finite > 0)
    if (any(ok)) {
      cells <- (blocks$row[b] - 1) * terra::ncol(x) + which(ok)
      results[cells, ] <- .changepoint_block(X[ok, , drop = FALSE],
                                             definition, setup)
    }
    .sptrends_progress_step(progress, b)
  }
  .sptrends_progress_close(progress)
  if (all(is.na(results[, 1L]))) {
    stop("No cell has a complete time series: there is nothing to test.")
  }
  if (verbose && partial > 0) {
    message("Note: ", partial, " cells with data excluded (missing or ",
            "non-finite values in at least one layer).")
  }
  tested <- which(!is.na(results[, 1L]))
  results[tested, 2L] <- definition$p_value(results[tested, 1L], setup)
  results[, 3L] <- t[results[, 3L]]

  stats <- terra::rast(x, nlyrs = 4L)
  terra::values(stats) <- results
  names(stats) <- c("statistic", "p", "changepoint", "magnitude")
  result <- structure(list(stats = stats, method = method,
                           trend = if (definition$uses_trend) trend, t = t),
                      class = c("changepoint_test", "sptrends"))
  if (isTRUE(report)) {
    .summary_changepoint_test(result, alpha = alpha)
    .plot_changepoint_test(result, alpha = .reference_alpha(alpha))
  }
  result
}
