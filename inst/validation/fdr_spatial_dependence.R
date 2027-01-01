# FDR of BH, BKY and BY under positive spatial dependence. BKY is run in its
# two versions: the default of sptrends (also that of multtest) and the one
# in the original paper.
# Each scenario has 10,000 maps of 60 x 60 cells. Errors are Gaussian with
# exponential spatial correlation of the given range (in cells; 0 is
# independence). "dipole" adds a component of opposite sign in each half of
# the map. A block with the given share of cells has a true effect of 3
# standard deviations. Tests are two-sided and the target is q = 0.05.
# Output per scenario: mean Moran's I of the errors, mean FDR, and share of
# maps where more than 20% of the discoveries are false (all in %, except
# Moran's I).
# Run time: about 15 minutes. Does not need the package: the four rules are
# written here from their published definitions.

n_maps <- 10000L
n <- 60L
m <- n * n
torus <- 128L
cell <- expand.grid(y = seq_len(n), x = seq_len(n))

# Square root of the eigenvalues of the covariance on a torus, which allows
# simulating the fields with the fast Fourier transform.
side <- pmin(0:(torus - 1), torus - 0:(torus - 1))
distance <- sqrt(outer(side^2, side^2, "+"))
spectrum <- lapply(c("2" = 2, "5" = 5, "10" = 10, "20" = 20), function(r) {
  e <- pmax(Re(fft(exp(-distance / r))), 0)
  matrix(sqrt(e / mean(e)), torus)
})

# Two independent error maps, in columns.
two_fields <- function(range) {
  if (range == "0") return(matrix(rnorm(2 * m), m))
  noise <- matrix(complex(real = rnorm(torus^2), imaginary = rnorm(torus^2)),
                  torus)
  z <- (fft(spectrum[[range]] * noise) / torus)[seq_len(n), seq_len(n)]
  cbind(c(Re(z)), c(Im(z)))
}

# Moran's I with queen neighbours.
moran <- function(z) {
  a <- matrix(z - mean(z), n)
  total <- pairs <- 0
  for (h in list(c(0, 1), c(1, 0), c(1, 1), c(1, -1))) {
    i <- seq_len(n - h[1])
    j <- if (h[2] >= 0) seq_len(n - h[2]) else 2:n
    total <- total + sum(a[i, j] * a[i + h[1], j + h[2]])
    pairs <- pairs + length(i) * length(j)
  }
  total / pairs / mean(a^2)
}

# Number of rejections of the step-up rule at level q.
step_up <- function(sorted, q) {
  below <- which(sorted <= q * seq_len(m) / m)
  if (length(below)) max(below) else 0L
}
rejections <- function(sorted, q = 0.05) {
  first <- step_up(sorted, q / (1 + q))
  bky <- if (first %in% c(0L, m)) first else {
    step_up(sorted, q / (1 + q) * m / (m - first))
  }
  default <- if (first == m) m else step_up(sorted, q * m / (m - first))
  c(BH = step_up(sorted, q), BKY = default, BKY_original = bky,
    BY = step_up(sorted, q / sum(1 / seq_len(m))))
}

run_scenario <- function(dependence, share) {
  signal <- cell$x <= round(n * share)
  half <- ifelse(cell$y <= n / 2, 1, -1)
  fdp <- matrix(0, n_maps, 4L)
  i_moran <- numeric(0)
  for (k in seq_len(n_maps / 2)) {
    errors <- if (dependence == "dipole") {
      sqrt(0.5) * outer(half, rnorm(2)) + sqrt(0.5) * two_fields("5")
    } else {
      two_fields(dependence)
    }
    for (column in 1:2) {
      z <- errors[, column]
      if (length(i_moran) < 300L) i_moran <- c(i_moran, moran(z))
      p <- 2 * pnorm(-abs(z + 3 * signal))
      o <- order(p, method = "radix")
      found <- rejections(p[o])
      false <- cumsum(!signal[o])
      fdp[2 * (k - 1) + column, ] <- ifelse(
        found > 0, false[pmax(found, 1)] / pmax(found, 1), 0)
    }
  }
  data.frame(dependence, share, method = c("BH", "BKY", "BKY_original", "BY"),
             moran = round(mean(i_moran), 2),
             fdr = round(100 * colMeans(fdp), 1),
             over_20 = round(100 * colMeans(fdp > 0.2), 1))
}

design <- expand.grid(
  dependence = c("0", "2", "5", "10", "20", "dipole"),
  share = c(0, 0.05, 0.2, 0.5), stringsAsFactors = FALSE)
# Four parts with their own seed, so that they can also be run separately.
part <- (seq_len(nrow(design)) - 1L) %% 4L
if (!exists("parts")) parts <- 0:3
result <- do.call(rbind, lapply(parts, function(k) {
  set.seed(700 + k)
  rows <- design[part == k, ]
  do.call(rbind, Map(run_scenario, rows$dependence, rows$share))
}))
result <- result[order(result$method, result$share), ]
print(result, row.names = FALSE)
