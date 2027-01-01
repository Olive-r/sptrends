#' @noRd
.print_changepoint_test <- function(x, ...) {
  p <- terra::values(x$stats$p, mat = FALSE)
  n_valid <- sum(!is.na(p))
  n_sig <- sum(p <= 0.05, na.rm = TRUE)
  cat(sprintf("<%s change-point result%s>\n",
              .changepoint_methods()[[x$method]]$label,
              if (is.null(x$trend)) "" else paste0(", ", x$trend, " trend")))
  cat(sprintf(paste0("Cells tested: %d | significant at alpha=0.05 ",
                     "(uncorrected): %d (%.1f%%)\n"),
              n_valid, n_sig, 100 * n_sig / n_valid))
  invisible(x)
}

#' @noRd
.summary_changepoint_test <- function(object, alpha = c(0.1, 0.05, 0.01),
                                      verbose = TRUE, ...) {
  values <- terra::values(object$stats)
  values <- values[!is.na(values[, "p"]), , drop = FALSE]
  table <- do.call(rbind, lapply(alpha, function(a) {
    sig <- values[values[, "p"] <= a, , drop = FALSE]
    data.frame(alpha = a, n_valid = nrow(values), n_significant = nrow(sig),
               n_increase = sum(sig[, "statistic"] > 0),
               n_decrease = sum(sig[, "statistic"] < 0),
               median_changepoint = if (nrow(sig) > 0) {
                 stats::median(sig[, "changepoint"])
               } else {
                 NA_real_
               })
  }))
  if (verbose) print(table, row.names = FALSE)
  invisible(table)
}

# The position and size of the change are drawn only in significant cells.
#' @noRd
.plot_changepoint_test <- function(
    x, panels = c("statistic", "direction", "changepoint", "magnitude"),
    alpha = 0.05, ...) {
  panels <- match.arg(panels, several.ok = TRUE)
  stats <- x$stats
  sig <- stats$p <= alpha
  note <- sprintf("(alpha=%.2f, uncorrected)", alpha)
  if ("statistic" %in% panels) {
    .continuous_map(stats$statistic, "diverging",
                    range = .robust_diverging_range(stats$statistic),
                    main = paste(x$method, "-- change-point statistic"))
  }
  if ("direction" %in% panels) {
    .safe_categorical_plot(
      terra::ifel(sig, sign(stats$statistic), 0), values = c(-1, 0, 1),
      colours = c("#1f77b4", "#D9D9D9", "#d62728"),
      labels = c("Decrease", "Not significant", "Increase"),
      main = paste("Direction of the change", note), reverse = TRUE)
  }
  if (!any(terra::values(sig, mat = FALSE), na.rm = TRUE)) {
    return(invisible(x))
  }
  shown <- terra::mask(stats, sig, maskvalues = c(0, NA))
  if ("changepoint" %in% panels) {
    .continuous_map(shown$changepoint, "diverging", range = range(x$t),
                    main = paste("Last time before the change", note),
                    col = grDevices::hcl.colors(100, "Viridis"),
                    smooth = FALSE, colNA = "#D9D9D9")
  }
  if ("magnitude" %in% panels) {
    .continuous_map(shown$magnitude, "diverging",
                    range = .robust_diverging_range(shown$magnitude),
                    main = paste("Size of the change", note),
                    smooth = FALSE, colNA = "#D9D9D9")
  }
  invisible(x)
}
