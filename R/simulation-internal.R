# Internal engines for calibrated spatiotemporal simulation -----------------

#' Correlation function used by the formal spatial simulator
#' @noRd
.simulation_correlation <- function(distance, model, rho, range, smoothness) {
  if (model == "independent") return(as.numeric(distance == 0))
  if (model == "exponential") {
    return(exp(log(rho) * distance))
  }
  if (model == "gaussian") {
    return(exp(log(rho) * distance^2))
  }
  scaled <- distance / range
  answer <- distance
  answer[] <- 1
  positive <- scaled > 0
  answer[positive] <- (2^(1 - smoothness) / gamma(smoothness)) *
    scaled[positive]^smoothness *
    besselK(scaled[positive], nu = smoothness)
  answer
}

#' Draw a Gaussian random field by circulant embedding and FFT
#' @noRd
.simulate_gaussian_field_exact <- function(nrow, ncol, model, rho, range,
                                           smoothness, sd) {
  coordinates <- cbind(
    rep(seq_len(nrow), each = ncol),
    rep(seq_len(ncol), times = nrow)
  )
  squared_norm <- rowSums(coordinates^2)
  squared_distance <- outer(squared_norm, squared_norm, "+") -
    2 * tcrossprod(coordinates)
  distance <- sqrt(pmax(squared_distance, 0))
  covariance <- sd^2 * .simulation_correlation(
    distance, model, rho, range, smoothness)
  decomposition <- eigen(covariance, symmetric = TRUE)
  tolerance <- 1e-10 * max(1, max(abs(decomposition$values)))
  if (min(decomposition$values) < -tolerance) {
    stop("The requested spatial covariance matrix is not positive ",
         "semidefinite.")
  }
  eigenvalues <- pmax(decomposition$values, 0)
  draw <- decomposition$vectors %*%
    (sqrt(eigenvalues) * stats::rnorm(nrow * ncol))
  matrix(as.vector(draw), nrow = nrow, ncol = ncol, byrow = TRUE)
}

#' Spectrum of the circulant embedding, or NULL if none is admissible
#' @noRd
.simulation_spectrum <- function(nrow, ncol, model, rho, range, smoothness,
                                 sd, max_expansions = 6L) {
  if (model == "independent") return(NULL)
  base_rows <- max(2L, 2L * nrow)
  base_cols <- max(2L, 2L * ncol)
  for (expansion in 0:max_expansions) {
    embed_rows <- 2^ceiling(log2(base_rows * 2^expansion))
    embed_cols <- 2^ceiling(log2(base_cols * 2^expansion))
    row_distance <- pmin(0:(embed_rows - 1L),
                         embed_rows - 0:(embed_rows - 1L))
    col_distance <- pmin(0:(embed_cols - 1L),
                         embed_cols - 0:(embed_cols - 1L))
    distance <- outer(row_distance^2, col_distance^2, "+")^0.5
    covariance <- sd^2 * .simulation_correlation(
      distance, model, rho, range, smoothness)
    eigenvalues <- Re(stats::fft(covariance))
    tolerance <- 1e-10 * max(1, max(abs(eigenvalues)))
    if (min(eigenvalues) >= -tolerance) {
      eigenvalues[eigenvalues < 0] <- 0
      return(sqrt(eigenvalues))
    }
  }
  NULL
}

#' Draw a Gaussian random field by circulant embedding and FFT
#' @noRd
.simulate_gaussian_field <- function(
    nrow, ncol, model, rho, range, smoothness, sd, max_expansions = 6L,
    spectrum = .simulation_spectrum(nrow, ncol, model, rho, range,
                                    smoothness, sd, max_expansions)) {
  if (model == "independent") {
    return(matrix(stats::rnorm(nrow * ncol, sd = sd), nrow, ncol))
  }
  if (!is.null(spectrum)) {
    embed_rows <- nrow(spectrum)
    embed_cols <- ncol(spectrum)
    white <- matrix(stats::rnorm(embed_rows * embed_cols),
                    embed_rows, embed_cols)
    field <- Re(stats::fft(spectrum * stats::fft(white), inverse = TRUE)) /
      (embed_rows * embed_cols)
    return(field[seq_len(nrow), seq_len(ncol), drop = FALSE])
  }
  if (nrow * ncol <= 2500L) {
    return(.simulate_gaussian_field_exact(
      nrow, ncol, model, rho, range, smoothness, sd))
  }
  stop("The requested covariance could not be embedded with a non-negative ",
       "spectrum, and the grid is too large for the exact covariance ",
       "fallback. Increase 'spatial_range', reduce 'spatial_smoothness', ",
       "reduce the grid size, or use another spatial model.")
}

#' Draw one innovation field with the requested marginal distribution
#' @noRd
.simulate_spatial_innovation <- function(nrow, ncol, model, rho, range,
                                         smoothness, sd, dist, df,
                                         spectrum = .simulation_spectrum(
                                           nrow, ncol, model, rho, range,
                                           smoothness, sd = 1),
                                         dipole_rho = 0, pole = NULL) {
  gaussian <- .simulate_gaussian_field(
    nrow, ncol, model, rho, range, smoothness, sd = 1, spectrum = spectrum)
  if (dipole_rho > 0) {
    # One value shared by the whole field, with opposite sign in each half:
    # it adds dipole_rho to the correlation within a half and subtracts it
    # between halves, keeping unit variance.
    gaussian <- sqrt(1 - dipole_rho) * gaussian +
      sqrt(dipole_rho) * stats::rnorm(1) * pole
  }
  if (dist == "gaussian") return(sd * gaussian)
  if (df <= 2) {
    stop("'t_df' must be > 2 for the t-distribution to have finite variance.")
  }
  uniforms <- stats::pnorm(gaussian)
  uniforms <- pmin(pmax(uniforms, .Machine$double.eps),
                   1 - .Machine$double.eps)
  sd * sqrt((df - 2) / df) * stats::qt(uniforms, df = df)
}

#' Build an exact geometric signal mask
#' @noRd
.simulation_signal_mask <- function(nrow, ncol, shape, size, location,
                                    angle, axis_ratio, custom_mask = NULL,
                                    cells = NULL, available = NULL) {
  ncell <- nrow * ncol
  if (shape == "custom") {
    if (is.null(custom_mask)) {
      stop("'custom_mask' is required when trend_shape = 'custom'.")
    }
    if (inherits(custom_mask, "SpatRaster")) {
      custom_mask <- terra::values(custom_mask, mat = FALSE)
    } else if (is.matrix(custom_mask)) {
      if (!all(dim(custom_mask) == c(nrow, ncol))) {
        stop("A matrix 'custom_mask' must have dimensions nrow by ncol.")
      }
      custom_mask <- as.vector(t(custom_mask))
    }
    if (length(custom_mask) != ncell) {
      stop("'custom_mask' must contain exactly nrow * ncol values.")
    }
    signal <- !is.na(custom_mask) & custom_mask != 0
    attr(signal, "sign") <- ifelse(signal & custom_mask < 0, -1, 1)
    return(signal)
  }
  if (!shape %in% c("block", "square", "rectangle", "ellipse")) {
    return(rep(TRUE, ncell))
  }

  if (length(size) == 1L) size <- rep(size, 2L)
  height <- size[[1]]
  width <- size[[2]]
  if (shape == "ellipse") width <- width * axis_ratio
  rows <- rep(seq_len(nrow), each = ncol)
  cols <- rep(seq_len(ncol), times = nrow)
  if (location == "centre") {
    # A region thinner than two cells cannot straddle the middle of an even
    # dimension, so it keeps a cell as its centre.
    centre_row <- (nrow + 1) / 2
    centre_col <- (ncol + 1) / 2
    if (is.null(cells) && height < 2) centre_row <- floor(centre_row)
    if (is.null(cells) && width < 2) centre_col <- floor(centre_col)
  } else {
    centre_row <- sample.int(nrow, 1L)
    centre_col <- sample.int(ncol, 1L)
  }

  # Distance to the centre along the axes of the rotated region.
  region_order <- function(row_offset, col_offset) {
    theta <- angle * pi / 180
    along_col <- abs(col_offset * cos(theta) + row_offset * sin(theta))
    along_row <- abs(-col_offset * sin(theta) + row_offset * cos(theta))
    distance <- if (shape == "ellipse") {
      (along_row / height)^2 + (along_col / width)^2
    } else {
      pmax(along_row / height, along_col / width)
    }
    # Later keys keep each cell next to its opposite one when distances tie.
    order(round(distance, 9), abs(row_offset), abs(col_offset),
          abs(row_offset + col_offset))
  }
  if (!is.null(cells)) {
    # Exact number of cells: the closest available ones inside the raster.
    if (cells > sum(available)) {
      stop("'signal_cells' is larger than the number of available cells (",
           sum(available), ").", call. = FALSE)
    }
    closest <- region_order(rows - centre_row, cols - centre_col)
    closest <- closest[available[closest]]
    return(seq_len(ncell) %in% closest[seq_len(cells)])
  }

  upright <- function(rows, cols) {
    if (shape == "ellipse") {
      return(((rows - centre_row) / (height / 2))^2 +
               ((cols - centre_col) / (width / 2))^2 <= 1)
    }
    cells_high <- max(1L, as.integer(round(height)))
    cells_wide <- max(1L, as.integer(round(width)))
    row_start <- floor(centre_row - (cells_high - 1L) / 2)
    col_start <- floor(centre_col - (cells_wide - 1L) / 2)
    rows >= row_start & rows < row_start + cells_high &
      cols >= col_start & cols < col_start + cells_wide
  }

  # The complete region is built on a lattice larger than the raster, so a
  # region cut by the border can be recognised.
  margin <- ceiling(min(sqrt(height^2 + width^2) / 2 + 1,
                        3 * max(nrow, ncol)))
  lattice_rows <- seq(1 - margin, nrow + margin)
  lattice_cols <- seq(1 - margin, ncol + margin)
  all_rows <- rep(lattice_rows, each = length(lattice_cols))
  all_cols <- rep(lattice_cols, times = length(lattice_rows))
  region <- upright(all_rows, all_cols)
  if (angle %% 180 != 0) {
    # Rotation keeps the number of cells: the cells closest to the centre,
    # measured along the axes of the rotated region.
    closest <- region_order(all_rows - centre_row, all_cols - centre_col)
    n_cells <- sum(region)
    region[] <- FALSE
    region[closest[seq_len(n_cells)]] <- TRUE
  }
  inside <- all_rows >= 1 & all_rows <= nrow &
    all_cols >= 1 & all_cols <= ncol
  if (location == "random" && any(region & !inside)) {
    warning("The randomly located signal region was cut by the raster ",
            "border, so it has fewer cells than requested.", call. = FALSE)
  }
  region[inside]
}

#' Warn about options that mislead or have no effect
#' @noRd
.simulation_option_notes <- function(
    trend_shape, noise_dist, t_df, smooth_radius, spatial_rho, spatial_model,
    spatial_range, spatial_smoothness, signal_size, signal_location,
    signal_angle, signal_axis_ratio, custom_mask, break_type, break_time,
    break_fraction, break_magnitude, signal_cells = NULL, noise_sd = 1,
    dipole_rho = 0, reference = FALSE, reference_sampling = "synchronous") {
  if (reference) {
    # The noise comes from the data, so nothing that shapes it applies.
    ignored <- c(
      noise_sd = noise_sd != 1, noise_dist = noise_dist != "gaussian",
      spatial_model = spatial_model != "legacy", dipole_rho = dipole_rho > 0)
    noise_dist <- "gaussian"
    spatial_model <- "reference"
  } else {
    ignored <- c(reference_sampling = reference_sampling != "synchronous")
  }
  covariance <- spatial_model %in% c("gaussian", "exponential")
  if (covariance && spatial_rho == 1) {
    warning("spatial_rho = 1 gives every cell the same noise when ",
            "spatial_model = \"", spatial_model, "\". Choose a value below 1.",
            call. = FALSE)
  }
  matern <- spatial_model == "matern"
  legacy <- spatial_model == "legacy"
  region <- trend_shape %in% c("block", "square", "rectangle", "ellipse")
  broken <- break_type != "none"
  # Only values that differ from the default are reported, so an option the
  # user never touched is not mentioned.
  unused <- c(
    ignored,
    spatial_range = !matern && spatial_range != 1,
    spatial_smoothness = !matern && spatial_smoothness != 0.5,
    spatial_rho = !(covariance || legacy) && !spatial_rho %in% c(0, 1),
    smooth_radius = !legacy && !smooth_radius %in% c(0, 1),
    signal_size = !region && !is.null(signal_size),
    signal_cells = !region && !is.null(signal_cells),
    signal_location = !region && signal_location != "centre",
    signal_angle = !region && signal_angle != 0,
    signal_axis_ratio = trend_shape != "ellipse" && signal_axis_ratio != 1,
    custom_mask = trend_shape != "custom" && !is.null(custom_mask),
    t_df = noise_dist != "t" && t_df != 4,
    break_time = !broken && !is.null(break_time),
    break_fraction = !broken && !break_fraction %in% c(0, 0.3),
    break_magnitude = !broken && !break_magnitude %in% c(0, 2))
  if (any(unused)) {
    warning("No effect with the chosen settings: ",
            paste(names(unused)[unused], collapse = ", "), ".",
            call. = FALSE)
  }
  invisible(NULL)
}

#' Residuals of a real series around its own linear trend
#' @noRd
.simulation_reference <- function(reference) {
  values <- terra::values(reference, mat = TRUE)
  valid <- rowSums(!is.finite(values)) == 0L
  if (!any(valid)) {
    stop("'reference' has no cell with complete data.")
  }
  values[!valid, ] <- 0
  n <- ncol(values)
  centred_time <- seq_len(n) - (n + 1) / 2
  level <- rowMeans(values)
  slope <- as.vector(values %*% centred_time) / sum(centred_time^2)
  residuals <- values - level - outer(slope, centred_time)
  # Two degrees of freedom went into the trend line.
  list(residuals = unname(residuals) * sqrt(n / (n - 2)),
       level = unname(level), valid = unname(valid))
}

#' Resample the time steps of a real series
#' @noRd
.simulation_resample <- function(reference, n_time, sampling, ar1, progress) {
  residuals <- reference$residuals
  n_cells <- nrow(residuals)
  n_source <- ncol(residuals)
  noise <- matrix(0, n_cells, n_time)
  for (k in seq_len(n_time)) {
    innovation <- if (sampling == "synchronous") {
      # The same time step in every cell keeps the spatial dependence.
      residuals[, sample.int(n_source, 1L)]
    } else {
      # A different one in each cell removes it.
      residuals[cbind(seq_len(n_cells),
                      sample.int(n_source, n_cells, replace = TRUE))]
    }
    noise[, k] <- if (k == 1L) {
      innovation
    } else {
      ar1 * noise[, k - 1L] + sqrt(1 - ar1^2) * innovation
    }
    .sptrends_progress_step(progress, k)
  }
  noise
}

#' Correlation between adjacent cells and time steps actually simulated
#' @noRd
.simulation_observed <- function(noise, nrow, ncol, pole = NULL) {
  # The noise has zero mean by construction, so it is not centred again.
  correlation <- function(x, y) {
    scale <- sqrt(sum(x^2) * sum(y^2))
    if (scale == 0) NA_real_ else sum(x * y) / scale
  }
  index <- matrix(seq_len(nrow * ncol), nrow, ncol, byrow = TRUE)
  first <- c(index[, -ncol], index[-nrow, ])
  second <- c(index[, -1L], index[-1L, ])
  if (!is.null(pole)) {
    same <- pole[first] == pole[second]
    first <- first[same]
    second <- second[same]
  }
  n_time <- ncol(noise)
  list(
    spatial = correlation(noise[first, ], noise[second, ]),
    temporal = correlation(noise[, -n_time], noise[, -1L]))
}
