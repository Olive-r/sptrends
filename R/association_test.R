# Temporal association between two variables. The work is split in layers
# so that other inferential procedures (for example, resampling) can call
# the same computation without repeating input checks, messages or maps:
#
#   .as_series_input()     raster or vector -> matrix of series + metadata
#   .align_time()          common time axis, or an error
#   .apply_lag()           pairs x[t] with y[t + lag], trimming the ends
#   .association_engine()  matrices in, estimate/statistic/z/p/n out
#   association_test()     public interface around the four steps above
#
# The engine is deterministic, has no side effects and never reads a
# raster. Results computed from reordered series are therefore directly
# comparable with the observed result.

# Input -----------------------------------------------------------------

#' @noRd
.as_series_input <- function(x, arg) {
  if (inherits(x, "SpatRaster")) {
    time <- terra::time(x)
    if (length(time) != terra::nlyr(x) || anyNA(time)) time <- NULL
    return(list(values = terra::values(x, mat = TRUE), time = time,
                template = x[[1]], type = "raster"))
  }
  if (!is.numeric(x) || !is.null(dim(x))) {
    stop("'", arg, "' must be a terra SpatRaster or a numeric vector.")
  }
  list(values = matrix(as.numeric(x), nrow = 1L), time = NULL,
       template = NULL, type = "vector")
}

#' @noRd
.validate_association_time <- function(t, n) {
  if (inherits(t, "Date") || inherits(t, "POSIXt")) {
    .validate_time_axis(as.numeric(t), n)
    return(t)
  }
  .validate_time_axis(t, n)
}

# Do two time axes describe the same steps? NA when they cannot be compared:
# dates against numbers that are not calendar years.
#' @noRd
.same_time <- function(a, b) {
  kind <- function(z) {
    if (inherits(z, "POSIXt")) "datetime" else if (inherits(z, "Date")) {
      "date"
    } else {
      "number"
    }
  }
  if (length(a) != length(b)) return(FALSE)
  kinds <- c(kind(a), kind(b))
  if (kinds[1] == kinds[2]) {
    return(isTRUE(all.equal(as.numeric(a), as.numeric(b),
                            tolerance = 1e-10)))
  }
  if (!"number" %in% kinds) {
    return(all(format(a, "%Y-%m-%d") == format(b, "%Y-%m-%d")))
  }
  years <- if (kinds[1] == "number") a else b
  dates <- if (kinds[1] == "number") b else a
  if (any(years != round(years) | years < 1000 | years > 3000)) return(NA)
  all(years == as.integer(format(dates, "%Y")))
}

# One time axis for both variables. Dates stored in the rasters are
# compared whenever both have them, even if 't' is supplied.
#' @noRd
.align_time <- function(x, y, t) {
  nx <- ncol(x$values)
  ny <- ncol(y$values)
  if (nx != ny) {
    stop("'x' and 'y' must have the same number of time steps (", nx,
         " and ", ny, ").")
  }
  if (!is.null(x$time) && !is.null(y$time) &&
      !isTRUE(.same_time(x$time, y$time))) {
    stop("'x' and 'y' have different dates. Both must cover the same ",
         "time steps.")
  }
  known <- if (!is.null(x$time)) x$time else y$time
  if (!is.null(t)) {
    t <- .validate_association_time(t, nx)
    match <- if (is.null(known)) TRUE else .same_time(known, t)
    if (isFALSE(match)) {
      stop("'t' does not match the dates stored in the raster.")
    }
    return(list(time = t, source = "t", verified = isTRUE(match)))
  }
  if (is.null(known)) {
    return(list(time = seq_len(nx), source = "position", verified = FALSE))
  }
  list(time = .validate_association_time(known, nx), source = "raster",
       verified = !is.null(x$time) && !is.null(y$time))
}

# Numeric axis used to remove the linear trend. Annual and monthly dates
# are regular calendar steps even though their length in days varies.
#' @noRd
.trend_axis <- function(time) {
  value <- as.numeric(time)
  if (inherits(time, "Date") || inherits(time, "POSIXt")) {
    parts <- as.POSIXlt(time, tz = if (inherits(time, "Date")) "UTC" else "")
    month <- 12 * (parts$year + 1900) + parts$mon
    month_end <- as.POSIXlt(as.Date(time) + 1)$mday == 1L
    same_day <- length(unique(parts$mday)) == 1L || all(month_end)
    same_hour <- length(unique(parts$hour)) == 1L
    if (same_day && same_hour && all(diff(month) > 0)) value <- month
  }
  step <- diff(value)
  regular <- length(step) == 0L ||
    max(abs(step - step[1])) <= 1e-6 * abs(step[1])
  list(value = value, regular = regular)
}

# lag > 0 pairs x[t] with y[t + lag]; the ends are trimmed, never wrapped.
#' @noRd
.apply_lag <- function(n, lag) {
  ix <- if (lag >= 0L) seq_len(n - lag) else seq.int(1L - lag, n)
  list(x = ix, y = ix + lag)
}

# Engine ----------------------------------------------------------------

# Average ranks by row, leaving unused positions as NA. Equivalent to
# apply(X, 1, rank) on the used values, without a loop over cells.
#' @noRd
.row_ranks <- function(X, used) {
  X[!used] <- NA_real_
  n <- ncol(X)
  value <- as.vector(t(X))
  cell <- rep(seq_len(nrow(X)), each = n)
  o <- order(cell, value, method = "radix", na.last = TRUE)
  v <- value[o]
  k <- cell[o]
  len <- length(v)
  start <- rep(TRUE, len)
  if (len > 1L) {
    same <- k[-1L] == k[-len] & v[-1L] == v[-len]
    start[-1L] <- !(same %in% TRUE)
  }
  run <- cumsum(start)
  first <- which(start)
  last <- c(first[-1L] - 1L, len)
  position <- (first + last) / 2
  rank <- position[run] - (k - 1) * n
  rank[is.na(v)] <- NA_real_
  out <- numeric(len)
  out[o] <- rank
  matrix(out, nrow = nrow(X), ncol = n, byrow = TRUE)
}

# Centre each row on its used values, optionally removing its linear
# trend; 'r_time' is then the correlation with time before removing it.
# Unused positions are 0. Series without variation are flagged:
# the tolerance only absorbs rounding error. Complete data, the usual
# case, skip the masks.
#' @noRd
.centre_rows <- function(X, used, time = NULL) {
  complete <- all(used)
  if (!complete) X[!used] <- 0
  n <- if (complete) rep(ncol(X), nrow(X)) else rowSums(used)
  out <- X - rowSums(X) / n
  if (!complete) out <- out * used
  r_time <- NULL
  if (!is.null(time)) {
    before <- rowSums(out^2)
    tm <- time - mean(time)
    if (complete) {
      products <- drop(out %*% tm)
      ss_time <- sum(tm^2)
      out <- out - tcrossprod(products / ss_time, tm)
    } else {
      tm <- matrix(tm, nrow(X), ncol(X), byrow = TRUE) * used
      tm <- (tm - rowSums(tm) / n) * used
      products <- rowSums(out * tm)
      ss_time <- rowSums(tm^2)
      out <- out - tm * (products / ss_time)
    }
    r_time <- products / sqrt(before * ss_time)
    r_time[.is_flat(before, n, X)] <- 0
  }
  ss <- rowSums(out^2)
  list(values = out, ss = ss, flat = .is_flat(ss, n, X), r_time = r_time)
}

# The largest value is only needed in the few rows that could be flat: the
# sum of squares is never smaller than its square.
#' @noRd
.is_flat <- function(ss, n, X) {
  tolerance <- n * (64 * .Machine$double.eps)^2
  flat <- ss <= tolerance * rowSums(X^2)
  for (i in which(flat)) flat[i] <- ss[i] <= tolerance[i] * max(abs(X[i, ]))^2
  flat
}

#' @noRd
.pearson_rows <- function(X, Y, used, time = NULL) {
  a <- .centre_rows(X, used, time)
  # A single row of Y is shared by every row of X, without missing values.
  shared <- nrow(Y) == 1L && nrow(X) > 1L
  b <- .centre_rows(Y, if (shared) is.finite(Y) else used, time)
  products <- if (shared) {
    drop(a$values %*% b$values[1L, ])
  } else {
    rowSums(a$values * b$values)
  }
  r <- products / sqrt(a$ss * b$ss)
  r[a$flat | b$flat] <- NA_real_
  r <- pmin(1, pmax(-1, r))
  df <- rowSums(used) - if (is.null(time)) 2 else 3
  statistic <- r * sqrt(df / (1 - r^2))
  # log scale: keeps z finite when p is too small for a double.
  log_p <- stats::pt(-abs(statistic), df, log.p = TRUE)
  z <- -sign(r) * stats::qnorm(log_p, log.p = TRUE)
  list(estimate = r, statistic = statistic, z = z,
       upper = stats::pt(statistic, df, lower.tail = FALSE),
       lower = stats::pt(statistic, df))
}

# Kendall's tau-b with the tie-corrected normal approximation.
#' @noRd
.kendall_rows <- function(X, Y, used) {
  X[!used] <- NA_real_
  Y[!used] <- NA_real_
  m <- ncol(X)
  S <- numeric(nrow(X))
  tied_x <- tied_y <- matrix(0, nrow(X), m)
  for (i in seq_len(m - 1L)) {
    j <- (i + 1L):m
    dx <- sign(X[, j, drop = FALSE] - X[, i])
    dy <- sign(Y[, j, drop = FALSE] - Y[, i])
    S <- S + rowSums(dx * dy, na.rm = TRUE)
    ex <- (dx == 0) %in% TRUE
    ey <- (dy == 0) %in% TRUE
    dim(ex) <- dim(ey) <- dim(dx)
    tied_x[, i] <- tied_x[, i] + rowSums(ex)
    tied_y[, i] <- tied_y[, i] + rowSums(ey)
    tied_x[, j] <- tied_x[, j] + ex
    tied_y[, j] <- tied_y[, j] + ey
  }
  n <- rowSums(used)
  # With g the size of a tie group, each of its members has g - 1 ties, so
  # sums over members of f(g) / g give the usual sums over groups.
  g2x <- rowSums(tied_x)
  g2y <- rowSums(tied_y)
  g3x <- rowSums(tied_x * (tied_x - 1))
  g3y <- rowSums(tied_y * (tied_y - 1))
  gvx <- rowSums(tied_x * (2 * tied_x + 7))
  gvy <- rowSums(tied_y * (2 * tied_y + 7))
  pairs <- n * (n - 1)
  scale <- sqrt((pairs - g2x) * (pairs - g2y)) / 2
  tau <- S / scale
  variance <- (pairs * (2 * n + 5) - gvx - gvy) / 18 +
    g2x * g2y / (2 * pairs) + g3x * g3y / (9 * pairs * (n - 2))
  z <- S / sqrt(pmax(variance, 0))
  flat <- scale <= 0 | variance <= 0
  tau[flat] <- NA_real_
  z[flat] <- NA_real_
  list(estimate = tau, statistic = z, z = z,
       upper = stats::pnorm(z, lower.tail = FALSE), lower = stats::pnorm(z))
}

# Association between the rows of X and Y, already lagged and in the same
# order. Either may have a single row, which is then used for every row of
# the other. 'time' is only supplied to remove the linear trend.
#' @noRd
.association_engine <- function(X, Y, method, time = NULL,
                                alternative = "two.sided", min_obs = 3L) {
  n_cells <- max(nrow(X), nrow(Y))
  used <- is.finite(.expand_rows(X, n_cells)) &
    is.finite(.expand_rows(Y, n_cells))
  n <- rowSums(used)
  out <- matrix(NA_real_, n_cells, 5L, dimnames = list(
    NULL, c("estimate", "statistic", "z", "p", "n")))
  out[, "n"] <- n
  # Cells without missing values are computed apart: they need no masks.
  complete <- n == ncol(X)
  for (ok in list(which(n >= min_obs & complete),
                  which(n >= min_obs & !complete))) {
    if (length(ok)) {
      pick <- function(M) if (nrow(M) == n_cells) M[ok, , drop = FALSE] else M
      out[ok, 1:4] <- .association_block(
        pick(X), pick(Y), used[ok, , drop = FALSE], method, time, alternative)
    }
  }
  out
}

# One group of cells with enough valid pairs: all complete, or none.
#' @noRd
.association_block <- function(X, Y, used, method, time, alternative) {
  # The coefficients are symmetric: a shared series always goes second, and
  # is kept as one row only when no cell has missing values.
  if (nrow(X) < nrow(Y)) {
    swap <- X
    X <- Y
    Y <- swap
  }
  if (method == "kendall" || !all(used)) Y <- .expand_rows(Y, nrow(used))
  ranks <- function(M) {
    .row_ranks(M, if (nrow(M) == nrow(used)) used else is.finite(M))
  }
  res <- switch(method,
    pearson = .pearson_rows(X, Y, used, time),
    spearman = .pearson_rows(ranks(X), ranks(Y), used),
    kendall = .kendall_rows(X, Y, used)
  )
  p <- switch(alternative,
    two.sided = pmin(1, 2 * pmin(res$lower, res$upper)),
    greater = res$upper,
    less = res$lower
  )
  p[is.na(res$estimate)] <- NA_real_
  cbind(res$estimate, res$statistic, res$z, p)
}

# Repeats a single series for n cells.
#' @noRd
.expand_rows <- function(M, n) {
  if (nrow(M) == n) M else M[rep(1L, n), , drop = FALSE]
}

# Runs the engine by blocks of cells: bounds memory use and is the unit of
# work when n_cores > 1.
#' @noRd
.association_run <- function(X, Y, method, time = NULL,
                             alternative = "two.sided", min_obs = 3L,
                             n_cores = 1L, verbose = FALSE,
                             block_size = 20000L) {
  n_cells <- max(nrow(X), nrow(Y))
  n_blocks <- max(ceiling(n_cells / block_size), min(n_cores, n_cells))
  pick <- function(M, i) if (nrow(M) == 1L) M else M[i, , drop = FALSE]
  blocks <- parallel::splitIndices(n_cells, n_blocks)
  work <- .association_worker(method, time, alternative, min_obs)
  if (n_cores > 1L && n_blocks > 1L) {
    parts <- .sptrends_parallel_lapply(
      lapply(blocks, function(i) list(X = pick(X, i), Y = pick(Y, i))),
      work, n_cores = n_cores)
  } else {
    pb <- .sptrends_progress(n_blocks, "Computing association", verbose)
    on.exit(.sptrends_progress_close(pb), add = TRUE)
    parts <- vector("list", n_blocks)
    for (b in seq_len(n_blocks)) {
      i <- blocks[[b]]
      parts[[b]] <- work(list(X = pick(X, i), Y = pick(Y, i)))
      .sptrends_progress_step(pb, b)
    }
  }
  do.call(rbind, parts)
}

# A factory, so that workers receive only these four values and not the
# complete data of the calling function.
#' @noRd
.association_worker <- function(method, time, alternative, min_obs) {
  force(method)
  force(time)
  force(alternative)
  force(min_obs)
  function(block) {
    .association_engine(block$X, block$Y, method, time, alternative, min_obs)
  }
}

# Diagnostics -----------------------------------------------------------

# Two conditions that make the p-value too small: both series have a
# linear trend, or both remain autocorrelated, with the same sign, after
# removing it. They are reported, never corrected.
#' @noRd
.association_diagnostics <- function(X, Y, time, detrend, tested) {
  flags <- matrix(NA_real_, length(tested), 2L, dimnames = list(
    NULL, c("shared_trend", "autocorrelation")))
  finite <- function(M) rowSums(is.finite(M)) == ncol(M)
  complete <- finite(X) & finite(Y)
  for (group in list(which(tested & complete), which(tested & !complete))) {
    n_blocks <- ceiling(length(group) / 20000)
    for (i in parallel::splitIndices(length(group), n_blocks)) {
      i <- group[i]
      a <- if (nrow(X) == 1L) X else X[i, , drop = FALSE]
      b <- if (nrow(Y) == 1L) Y else Y[i, , drop = FALSE]
      # With missing values, both series are checked on their valid pairs.
      if (!complete[i[1L]]) {
        a <- .expand_rows(a, length(i))
        b <- .expand_rows(b, length(i))
        unused <- !is.finite(a) | !is.finite(b)
        a[unused] <- NA_real_
        b[unused] <- NA_real_
      }
      a <- .series_checks(a, time)
      b <- .series_checks(b, time)
      if (!detrend) flags[i, 1L] <- a$trend & b$trend
      flags[i, 2L] <- a$autocorrelation * b$autocorrelation > 0
    }
  }
  flags
}

# For each row: is its linear trend significant at 5%, and the sign of its
# lag-1 autocorrelation around that trend (0 when within the 5% limit).
#' @noRd
.series_checks <- function(M, time) {
  used <- is.finite(M)
  n <- rowSums(used)
  res <- .centre_rows(M, used, time)
  critical <- stats::qt(0.975, n - 2)
  e <- res$values
  m <- ncol(e)
  rho <- rowSums(e[, -1L, drop = FALSE] * e[, -m, drop = FALSE]) / res$ss
  rho[res$flat] <- 0
  list(trend = abs(res$r_time) >= critical / sqrt(n - 2 + critical^2),
       autocorrelation = sign(rho) * (abs(rho) > stats::qnorm(0.95) / sqrt(n)))
}

#' @noRd
.association_notes <- function(x) {
  share <- x$diagnostics_share
  single <- !inherits(x$stats, "SpatRaster")
  # 10%: a few cells are expected by chance, since each check is a test.
  flagged <- function(name) isTRUE(share[[name]] > if (single) 0 else 0.1)
  where <- function(name) {
    if (single) "" else sprintf(" in %.0f%% of cells", 100 * share[[name]])
  }
  c(
    if (flagged("shared_trend")) {
      paste0("both variables have a linear trend", where("shared_trend"),
             "; the association may only reflect it. See 'detrend'.")
    },
    if (flagged("autocorrelation")) {
      paste0("both variables are autocorrelated with the same sign",
             where("autocorrelation"), "; p-values may be too small.")
    }
  )
}

#' @noRd
.association_leads <- function(lag) {
  if (lag == 0L) return("none (same time step)")
  sprintf("%s leads %s by %d time step%s", if (lag > 0L) "x" else "y",
          if (lag > 0L) "y" else "x", abs(lag), if (abs(lag) > 1L) "s" else "")
}

# Public function --------------------------------------------------------

#' Temporal association tests for two variables
#'
#' Tests whether two variables vary together through time, either between
#' two rasters (cell by cell), between a raster and a single series such as
#' a climate index, or between two single series. `association_test()` is
#' the two-variable counterpart of [trend_test()]: it returns one
#' coefficient and one raw p-value per cell, and is followed by
#' multiple-testing correction ([fdr_correction()]).
#'
#' Three coefficients are available through one interface: Pearson
#' (`"pearson"`), Spearman (`"spearman"`) and Kendall's tau-b
#' (`"kendall"`). See `method` and "Methods and method selection" below.
#'
#' **Function type:** **Core function** -- an inferential step equivalent
#' to [trend_test()] for two variables; it is not part of TST or RTA.
#' Typically followed by [fdr_correction()], once this function's own
#' p-values exist for every spatial cell.
#'
#' @section Typical use:
#' ```
#' two raster time series, or one raster and one index
#'     |
#' association_test()
#'     |
#' coefficient + raw p-value raster (`result$stats$p`)
#'     |
#' fdr_correction()
#' ```
#' Use [compute_anomalies()] first when the series have a seasonal cycle:
#' two monthly series may be associated only because they share seasons, and
#' `detrend` does not remove that cycle.
#'
#' @section Methodological details:
#' **What is tested**
#'
#' The null hypothesis is no association between the paired values of `x`
#' and `y` in each cell. The result describes association through time
#' within a cell; it does not describe spatial association between two
#' maps, and it does not establish causation.
#'
#' **Order of operations**
#'
#' 1. Apply `lag`, trimming the ends of both series.
#' 2. Select the valid pairs: time steps with finite values in both.
#' 3. If `detrend = TRUE`, remove the linear trend of both series, fitted
#'    on those same pairs.
#' 4. Compute the coefficient and its test.
#'
#' No other transformation is applied. Trend removal, prewhitening and
#' anomalies change the association being measured, so they are never
#' applied silently.
#'
#' **Methods and method selection**
#'
#' | `method` | Association | Test |
#' | --- | --- | --- |
#' | `"pearson"` | Linear | Student t, `n - 2` degrees of freedom |
#' | `"spearman"` | Monotonic, on ranks | Student t approximation, `n - 2` |
#' | `"kendall"` | Monotonic, on pairs (tau-b) | Normal, corrected for ties |
#'
#' The two rank methods are less sensitive to outliers. Their p-values are
#' approximations, without continuity correction, which is why their
#' default `min_obs` is larger. They reproduce
#' `stats::cor.test(exact = FALSE)`, not its exact small-sample option.
#'
#' **Shared trends**
#'
#' Two unrelated series that both increase over time are correlated. This
#' problem has been known since Yule (1926). `detrend = TRUE` correlates
#' what remains after removing a straight line from each series, and answers
#' a different question: whether the departures from the trend vary
#' together. It is equivalent to including time in the regression (Frisch
#' and Waugh, 1933), so the test uses `n - 3` degrees of
#' freedom, as for a partial correlation (Kim, 2015). Applying
#' `stats::cor.test()` to the residuals would wrongly use `n - 2`.
#'
#' `detrend = TRUE` is restricted to Pearson because that result does not
#' extend to ranks; the other methods stop with an error.
#'
#' **Temporal autocorrelation**
#'
#' When both series are autocorrelated, `n` overstates the information they
#' contain and p-values are too small (Bartlett, 1935; Pyper and Peterman,
#' 1998). What matters is the product of both autocorrelations: two negative
#' ones have the same effect as two positive ones, while opposite signs make
#' the test conservative. This function reports the problem but does not
#' correct it.
#' [prewhiten()] is not a remedy for a shared trend: it preserves the trend
#' by design.
#'
#' Percentage of false positives at 0.05 between unrelated series (20,000
#' pairs, 42 time steps; the correct value is 5), according to the
#' autocorrelation and trend present in both:
#'
#' | AR(1) | Trend | Pearson | Detrended Pearson | Spearman | Kendall |
#' | --- | --- | --- | --- | --- | --- |
#' | 0 | No | 4.9 | 4.8 | 5.0 | 5.1 |
#' | 0.4 | No | 8.6 | 8.6 | 8.4 | 8.4 |
#' | 0.7 | No | 23.0 | 21.5 | 21.8 | 21.2 |
#' | 0 | Yes | 42.6 | 4.9 | 41.5 | 41.3 |
#' | 0.4 | Yes | 45.5 | 9.2 | 44.3 | 43.6 |
#' | 0.7 | Yes | 50.7 | 21.3 | 48.6 | 47.8 |
#' | -0.7 | No | 23.6 | 23.3 | 22.8 | 22.6 |
#'
#' The script is `inst/validation/association_false_positives.R`.
#'
#' **Diagnostics**
#'
#' Two conditions are checked in every tested cell: whether both series have
#' a linear trend (p <= 0.05), and whether both keep lag-1 autocorrelation
#' of the same sign after removing it (5% limit on each side). A note
#' appears when a condition affects more than 10% of the cells, since some
#' cells meet it by chance. These are screening checks, not tests to report.
#'
#' **p-values are not corrected for multiple testing**
#'
#' The returned p-values are local and **uncorrected for multiple testing**.
#' With raster input, one test is performed per valid cell, so some cells
#' will fall below `alpha` by chance alone. Do not treat them as a final
#' significance map: pass `result$stats$p` to [fdr_correction()] (see
#' Gutiérrez-Hernández and García, 2025). FDR correction does not repair
#' p-values distorted by shared trends or temporal autocorrelation.
#'
#' Trying several lags or methods and keeping the best one is also multiple
#' testing, and correcting across cells does not account for it. Two single
#' series give one test, with nothing to correct.
#'
#' **Limitations**
#'
#' Only linear or monotonic association at one fixed lag is considered. The
#' whole cell-by-time matrix is held in memory.
#'
#' **Quality assurance**
#'
#' Tests compare the three methods with `stats::cor.test()` (ties, missing
#' values, lags and one-sided alternatives), tau-b with the `Kendall`
#' package, and `detrend = TRUE` with the regression `lm(y ~ x + t)`. They
#' also verify the rate of false positives, constant series, dates and
#' input combinations.
#'
#' @param x,y The two variables: each a `terra::SpatRaster` with one layer
#'   per time step, in increasing chronological order, or a numeric vector
#'   with one value per time step. Both must have the same number of time
#'   steps, and two rasters must share the same grid.
#'
#'   | `x` | `y` | Result |
#'   | --- | --- | --- |
#'   | vector | vector | one association |
#'   | raster | vector | one association per cell, with the same series |
#'   | vector | raster | the same, with the roles exchanged |
#'   | raster | raster | one association per pair of matching cells |
#' @param method Character. `"pearson"`, `"spearman"` or `"kendall"`. There
#'   is no default: the choice must be explicit. See "Methods and method
#'   selection" below.
#' @param t Time of each step: a numeric vector (e.g. years), or a `Date` or
#'   `POSIXct` vector, common to `x` and `y`. If `NULL` (default), the dates
#'   stored in the rasters (`terra::time()`) are used, and must match when
#'   both have them. Without any dates, values are paired by position, and a
#'   message states that neither frequency nor calendar can be checked. If
#'   the rasters have dates, `t` must match them: by day between `Date` and
#'   `POSIXct`, by year when `t` are years. Any other numbers are accepted,
#'   but the calendar is then not verified. `t` also defines the time axis
#'   used by `detrend`. Values must be unique and strictly increasing.
#' @param lag Integer number of time steps, default `0L`. `lag > 0` pairs
#'   `x[t]` with `y[t + lag]`, so `x` comes first; `lag < 0` means that `y`
#'   comes first. The ends are trimmed, never wrapped around. It counts
#'   steps, not years or days: with irregular dates its duration varies.
#' @param detrend Logical. `FALSE` (default) uses the series as supplied.
#'   `TRUE` removes the linear trend of both series; only available with
#'   `method = "pearson"`, and it requires evenly spaced time steps when
#'   `lag` is not zero. Annual and monthly dates count as evenly spaced.
#' @param alternative `"two.sided"` (default), `"greater"` (positive
#'   association) or `"less"` (negative association).
#' @param min_obs Integer. Minimum number of valid pairs needed to test a
#'   cell; cells below it are `NA`. If `NULL` (default): 5 for Pearson (6
#'   with `detrend = TRUE`) and 10 for Spearman and Kendall.
#' @param alpha Numeric. One significance threshold, default `0.05`, used by
#'   the printed result, the summary and the maps. It does not change the
#'   p-values. It applies to **uncorrected** p-values: use
#'   [fdr_correction()] before reporting which cells are significant.
#' @param n_cores Integer. Number of cores. `1` (default) is sequential.
#'   Only worthwhile for very large rasters or long series.
#' @param report Logical. If `TRUE` (default), print the summary and, with
#'   raster input, draw the histograms and maps. Set to `FALSE` for
#'   programmatic use.
#' @param verbose Logical. Print progress messages, notes and elapsed time.
#'
#' @return Returns a list of class `c("association_test", "sptrends")`,
#'   with:
#'   \item{stats}{A 5-layer `SpatRaster`, or a one-row data frame for two
#'     vectors: `estimate` (the coefficient); `statistic` (Student t, or the
#'     normal statistic for Kendall); `z` (the signed standard normal value
#'     equivalent to the test, comparable between methods and between cells
#'     with different numbers of pairs); `p` (local p-value,
#'     **uncorrected**: see [fdr_correction()]); `n` (valid pairs).}
#'   \item{method, lag, detrend, alternative, min_obs, alpha}{The settings
#'     used.}
#'   \item{leads}{Which variable comes first, according to `lag`.}
#'   \item{interval}{First and last time used for `x` and for `y`, after
#'     applying `lag`.}
#'   \item{time}{The time axis, where it came from, and whether the calendar
#'     of both variables was verified. It is `FALSE` if `t` cannot be compared
#'     with the dates of a raster.}
#'   \item{input}{Type of `x` and `y`: `"raster"` or `"vector"`.}
#'   \item{diagnostics}{`shared_trend` and `autocorrelation`: 1 where both
#'     series meet the condition, 0 otherwise. `shared_trend` is `NA` when
#'     `detrend = TRUE`.}
#'   \item{diagnostics_share}{Proportion of tested cells meeting each
#'     condition.}
#'   Use `print()`/`summary()`/`plot()` -- see [print.sptrends()],
#'   [summary.sptrends()], and [plot.sptrends()].
#'
#' @references
#' `method = "pearson"`, coefficient and its test:
#' - Pearson, K. (1895) Note on regression and inheritance in the case of
#'   two parents. Proceedings of the Royal Society of London, 58, 240-242.
#'   \doi{10.1098/rspl.1895.0041}
#' - Student (1908) Probable error of a correlation coefficient. Biometrika,
#'   6(2-3), 302-310. \doi{10.1093/biomet/6.2-3.302}
#'
#' `method = "spearman"`:
#' - Spearman, C. (1904) The Proof and Measurement of Association between
#'   Two Things. The American Journal of Psychology, 15(1), 72-101.
#'   \doi{10.2307/1412159}
#'
#' `method = "kendall"`, coefficient and treatment of ties:
#' - Kendall, M.G. (1938) A new measure of rank correlation. Biometrika,
#'   30(1-2), 81-93. \doi{10.1093/biomet/30.1-2.81}
#' - Kendall, M.G. (1945) The treatment of ties in ranking problems.
#'   Biometrika, 33(3), 239-251. \doi{10.1093/biomet/33.3.239}
#'
#' Shared trends, and removing them:
#' - Yule, G.U. (1926) Why do we Sometimes get Nonsense-Correlations between
#'   Time-Series? -- A Study in Sampling and the Nature of Time-Series.
#'   Journal of the Royal Statistical Society, 89(1), 1-63.
#'   \doi{10.2307/2341482}
#' - Frisch, R. and Waugh, F.V. (1933) Partial Time Regressions as Compared
#'   with Individual Trends. Econometrica, 1(4), 387-401.
#'   \doi{10.2307/1907330}
#' - Kim, S. (2015) ppcor: An R Package for a Fast Calculation to
#'   Semi-partial Correlation Coefficients. Communications for Statistical
#'   Applications and Methods, 22(6), 665-674.
#'   \doi{10.5351/CSAM.2015.22.6.665}
#'
#' Temporal autocorrelation in correlation analysis:
#' - Bartlett, M.S. (1935) Some Aspects of the Time-Correlation Problem in
#'   Regard to Tests of Significance. Journal of the Royal Statistical
#'   Society, 98(3), 536-543. \doi{10.2307/2342284}
#' - Pyper, B.J. and Peterman, R.M. (1998) Comparison of methods to account
#'   for autocorrelation in correlation analyses of fish data. Canadian
#'   Journal of Fisheries and Aquatic Sciences, 55(9), 2127-2140.
#'   \doi{10.1139/f98-104}
#'
#' On why uncorrected p-values are not a final significance result:
#' - Gutiérrez-Hernández, O. and García, L.V. (2025) The ghost of selective
#'   inference in spatiotemporal trend analysis. Science of The Total
#'   Environment, 958, 177832. \doi{10.1016/j.scitotenv.2024.177832}
#'
#' @seealso [fdr_correction()] for multiplicity across valid cells, the next
#'   step with raster input; [trend_test()] for the trend of one variable;
#'   [compute_anomalies()] to remove a seasonal cycle first.
#'
#' @examples
#' # Two small rasters with a known answer (values are simulated). Both
#' # increase over time. In the upper half x and y are also related year by
#' # year; in the lower half they only share the trend.
#' set.seed(1)
#' trend <- matrix(0.1 * (1:30), 100, 30, byrow = TRUE)
#' a <- matrix(rnorm(3000), 100)
#' b <- matrix(rnorm(3000), 100)
#' b[1:50, ] <- a[1:50, ] + 0.5 * b[1:50, ]
#' x <- y <- terra::rast(nrows = 10, ncols = 10, nlyrs = 30)
#' terra::values(x) <- a + trend
#' terra::values(y) <- b + trend
#'
#' # With the trend, unrelated cells also appear as significant.
#' raw <- association_test(x, y, method = "pearson", t = 1991:2020,
#'                         report = FALSE, verbose = FALSE)
#' raw
#'
#' # Without it, only the related half should remain.
#' clean <- association_test(x, y, method = "pearson", t = 1991:2020,
#'                           detrend = TRUE, report = FALSE,
#'                           verbose = FALSE)
#' clean
#' plot(clean, panels = "significance")
#'
#' \donttest{
#' # Real data: is El Nino (MEI.v2 index) associated with the NDVI of the
#' # following year? x is the index and lag = 1 pairs it with the next year.
#' ndvi <- read_ordered_stack(example_data("vhp_ndvi"), report = FALSE)
#' mei <- read.csv(example_data("mei_v2/mei_v2_annual.csv"))
#' enso <- association_test(mei$mei, ndvi, method = "pearson",
#'                          t = mei$year, lag = 1, detrend = TRUE,
#'                          report = FALSE, verbose = FALSE)
#' summary(enso)
#' plot(enso, panels = "estimate")
#'
#' # These p-values are uncorrected: one test was made per cell. Correct
#' # them before reporting significant cells.
#' fdr <- fdr_correction(enso$stats$p, method = "BKY", report = FALSE,
#'                       verbose = FALSE)
#' fdr
#' plot(fdr)
#'
#' # Two single series: global mean NDVI and the index.
#' global <- terra::global(ndvi, "mean", na.rm = TRUE)$mean
#' association_test(mei$mei, global, method = "spearman", t = mei$year,
#'                  report = FALSE, verbose = FALSE)
#' }
#'
#' @family Association test functions
#' @export
association_test <- function(x, y, method, t = NULL, lag = 0L,
                             detrend = FALSE,
                             alternative = c("two.sided", "less", "greater"),
                             min_obs = NULL, alpha = 0.05, n_cores = 1,
                             report = TRUE, verbose = TRUE) {
  finish_timer <- .sptrends_elapsed_timer("association_test()", verbose)
  on.exit(finish_timer(), add = TRUE)
  methods <- c("pearson", "spearman", "kendall")
  if (missing(method) || !is.character(method) || length(method) != 1L ||
      !method %in% methods) {
    stop("'method' must be one of \"pearson\", \"spearman\" or ",
         "\"kendall\"; it has no default.")
  }
  alternative <- match.arg(alternative)
  if (!is.logical(detrend) || length(detrend) != 1L || is.na(detrend)) {
    stop("'detrend' must be TRUE or FALSE.")
  }
  if (detrend && method != "pearson") {
    stop("'detrend = TRUE' is only available with method = \"pearson\": ",
         "the inference of Spearman and Kendall on residuals has not been ",
         "validated in this package.")
  }
  if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) ||
      lag != round(lag)) {
    stop("'lag' must be one integer number of time steps.")
  }
  lag <- as.integer(lag)
  alpha <- .validate_probability(alpha, "alpha")
  n_cores <- .validate_positive_integer(n_cores, "n_cores")

  xs <- .as_series_input(x, "x")
  ys <- .as_series_input(y, "y")
  if (xs$type == "raster" && ys$type == "raster" &&
      !isTRUE(terra::compareGeom(xs$template, ys$template,
                                 stopOnError = FALSE, messages = FALSE))) {
    stop("'x' and 'y' must share the same grid (extent, resolution, ",
         "dimensions and CRS).")
  }
  axis <- .align_time(xs, ys, t)
  if (verbose && axis$source == "position") {
    message("Note: no dates available; time steps are paired by position. ",
            "Neither frequency nor calendar can be checked.")
  } else if (verbose && axis$source == "t" && !axis$verified) {
    message("Note: 't' cannot be compared with the dates stored in the ",
            "raster; its calendar is not verified.")
  } else if (verbose && !axis$verified) {
    message("Note: only one variable has dates; the other is paired by ",
            "position and its calendar cannot be checked.")
  }

  n_time <- ncol(xs$values)
  floor_obs <- if (detrend) 4L else 3L
  if (is.null(min_obs)) {
    min_obs <- if (method == "pearson") floor_obs + 2L else 10L
  } else {
    min_obs <- .validate_positive_integer(min_obs, "min_obs")
    if (min_obs < floor_obs) {
      stop("'min_obs' must be at least ", floor_obs, ".")
    }
  }
  if (n_time - abs(lag) < min_obs) {
    stop("Only ", max(0L, n_time - abs(lag)), " time steps remain after ",
         "applying 'lag'; at least ", min_obs, " are needed (see ",
         "'min_obs').")
  }
  trend_axis <- .trend_axis(axis$time)
  if (detrend && lag != 0L && !trend_axis$regular) {
    stop("'detrend = TRUE' with a lag requires evenly spaced time steps.")
  }

  index <- .apply_lag(n_time, lag)
  X <- xs$values[, index$x, drop = FALSE]
  Y <- ys$values[, index$y, drop = FALSE]
  tm <- trend_axis$value[index$x]
  stats <- .association_run(X, Y, method, if (detrend) tm else NULL,
                            alternative, min_obs, n_cores, verbose)

  tested <- !is.na(stats[, "p"])
  has_data <- stats[, "n"] > 0
  if (!any(tested)) {
    stop("No series could be tested: fewer than ", min_obs, " valid pairs, ",
         "or no variation, in every case.")
  }
  if (verbose && any(has_data & !tested)) {
    message(sprintf(
      paste0("Note: %d of %d cells with data not tested (fewer than %d ",
             "valid pairs, or a constant series)."),
      sum(has_data & !tested), sum(has_data), min_obs))
  }
  flags <- .association_diagnostics(X, Y, tm, detrend, tested)

  template <- if (!is.null(xs$template)) xs$template else ys$template
  to_output <- function(M) {
    if (is.null(template)) return(as.data.frame(M))
    r <- terra::rast(template, nlyrs = ncol(M))
    terra::time(r) <- NULL
    terra::values(r) <- M
    names(r) <- colnames(M)
    r
  }
  if (!is.null(template)) stats[!has_data, "n"] <- NA_real_
  out <- list(
    stats = to_output(stats),
    method = method,
    lag = lag,
    leads = .association_leads(lag),
    detrend = detrend,
    alternative = alternative,
    min_obs = min_obs,
    alpha = alpha,
    interval = list(x = axis$time[range(index$x)],
                    y = axis$time[range(index$y)]),
    time = list(values = axis$time, source = axis$source,
                verified = axis$verified),
    input = c(x = xs$type, y = ys$type),
    diagnostics = to_output(flags),
    diagnostics_share = as.list(colMeans(flags[tested, , drop = FALSE]))
  )
  class(out) <- c("association_test", "sptrends")
  if (verbose) {
    for (note in .association_notes(out)) message("Note: ", note)
  }
  if (isTRUE(report)) {
    association_summary(out)
    if (!is.null(template)) {
      association_histograms(out)
      association_maps(out)
    }
  }
  out
}
