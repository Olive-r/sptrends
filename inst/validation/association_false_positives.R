# False positives of association_test() between unrelated series.
# Each rate is the percentage of p <= 0.05 among 20,000 independent pairs of
# 42-step series; a calibrated test gives 5 (Monte Carlo error: about 0.15).
# 'trend' adds the same linear trend to both series. Run time: seconds.

library(sptrends)
set.seed(170)
n_pairs <- 20000
n_time <- 42

ar1 <- function(phi) {
  E <- matrix(rnorm(n_pairs * (n_time + 100)), n_pairs)
  for (j in 2:ncol(E)) E[, j] <- phi * E[, j - 1] + sqrt(1 - phi^2) * E[, j]
  E[, -(1:100)]
}
rate <- function(X, Y, method, detrend = FALSE) {
  a <- sptrends:::.association_engine(
    X, Y, method, time = if (detrend) seq_len(n_time))
  round(100 * mean(a[, "p"] <= 0.05), 1)
}

design <- expand.grid(phi = c(0, 0.4, 0.7), trend = c(0, 0.05))
# Negative autocorrelation in both series has the same effect as positive.
design <- rbind(design, data.frame(phi = -0.7, trend = 0))
result <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
  slope <- matrix(design$trend[i] * seq_len(n_time), n_pairs, n_time,
                  byrow = TRUE)
  X <- ar1(design$phi[i]) + slope
  Y <- ar1(design$phi[i]) + slope
  data.frame(design[i, ],
             pearson = rate(X, Y, "pearson"),
             pearson_detrended = rate(X, Y, "pearson", TRUE),
             spearman = rate(X, Y, "spearman"),
             kendall = rate(X, Y, "kendall"))
}))
print(result, row.names = FALSE)
