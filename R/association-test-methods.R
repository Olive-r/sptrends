#' @noRd
.association_label <- function(method) {
  switch(method, pearson = "Pearson", spearman = "Spearman",
         kendall = "Kendall tau-b")
}

#' @noRd
.association_header <- function(x) {
  span <- function(v) paste(format(v, trim = TRUE), collapse = " to ")
  cat(sprintf("<%s association result>\n", .association_label(x$method)))
  cat(sprintf("Lag: %d | leads: %s | detrend: %s | alternative: %s\n",
              x$lag, x$leads, x$detrend, x$alternative))
  no_dates <- x$time$source == "position"
  cat(sprintf("Interval: x %s | y %s%s\n", span(x$interval$x),
              span(x$interval$y),
              if (no_dates) " (positions, no dates)" else ""))
}

# The reminder is omitted for two vectors: a single test has no
# multiplicity to correct.
#' @noRd
.association_footer <- function(x) {
  for (note in .association_notes(x)) cat("Note: ", note, "\n", sep = "")
  if (inherits(x$stats, "SpatRaster")) {
    cat("p-values are uncorrected for multiple testing: see",
        "fdr_correction().\n")
  }
}

#' @noRd
.association_values <- function(x, layer) {
  if (inherits(x$stats, "SpatRaster")) {
    terra::values(x$stats[[layer]], mat = FALSE)
  } else {
    x$stats[[layer]]
  }
}

#' @noRd
.print_association_test <- function(x, ...) {
  .association_header(x)
  if (inherits(x$stats, "SpatRaster")) {
    p <- .association_values(x, "p")
    n_valid <- sum(!is.na(p))
    n_sig <- sum(p <= x$alpha, na.rm = TRUE)
    cat(sprintf(
      paste0("Cells tested: %d | significant at alpha=%.2g (uncorrected): ",
             "%d (%.1f%%)\n"),
      n_valid, x$alpha, n_sig, 100 * n_sig / n_valid))
  } else {
    cat(sprintf("Estimate: %.3f | statistic: %.3f | p: %s | pairs: %d\n",
                x$stats$estimate, x$stats$statistic,
                format.pval(x$stats$p, digits = 3), as.integer(x$stats$n)))
  }
  .association_footer(x)
  invisible(x)
}

#' @noRd
.summary_association_test <- function(object, ...) {
  association_summary(object, ...)
}

#' @noRd
.plot_association_test <- function(x, which = c("maps", "histograms"),
                                   alpha = x$alpha, ...) {
  which <- match.arg(which)
  if (!inherits(x$stats, "SpatRaster")) {
    message("Note: two vectors give a single test -- there is no map to ",
            "draw.")
    return(invisible(x))
  }
  if (which == "maps") {
    association_maps(x, alpha = alpha, ...)
  } else {
    association_histograms(x, ...)
  }
  invisible(x)
}

# Table with one row per alpha, as trend_summary() does.
#' @noRd
association_summary <- function(x, alpha = x$alpha, path = NULL) {
  alpha <- .validate_probability(alpha, "alpha", vector = TRUE)
  p <- .association_values(x, "p")
  est <- .association_values(x, "estimate")
  n <- .association_values(x, "n")[!is.na(p)]
  n_valid <- sum(!is.na(p))
  tab <- do.call(rbind, lapply(alpha, function(a) {
    sig <- p <= a
    n_sig <- sum(sig, na.rm = TRUE)
    data.frame(alpha = a, n_significant = n_sig,
               n_positive = sum(sig & est > 0, na.rm = TRUE),
               n_negative = sum(sig & est < 0, na.rm = TRUE),
               pct_significant = round(100 * n_sig / n_valid, 2),
               n_valid = n_valid)
  }))
  if (inherits(x$stats, "SpatRaster")) {
    .association_header(x)
    est_valid <- est[!is.na(p)]
    cat(sprintf("Cells tested: %d | valid pairs: %d to %d\n", n_valid,
                as.integer(min(n)), as.integer(max(n))))
    cat(sprintf("Estimate: median %.3f, range [%.3f, %.3f]\n",
                stats::median(est_valid), min(est_valid), max(est_valid)))
    share <- x$diagnostics_share
    trend <- sprintf("%.1f%% of cells", 100 * share$shared_trend)
    if (x$detrend) trend <- "removed"
    cat(sprintf(
      "Shared linear trend: %s | shared autocorrelation: %.1f%% of cells\n",
      trend, 100 * share$autocorrelation))
    print(tab, row.names = FALSE)
    .association_footer(x)
  } else {
    .print_association_test(x)
  }
  if (!is.null(path)) {
    utils::write.csv(tab, path, row.names = FALSE)
    message(sprintf("Table written to: %s", path))
  }
  invisible(tab)
}

#' @noRd
association_histograms <- function(x, path = NULL) {
  draw_estimate <- function() {
    graphics::hist(.association_values(x, "estimate"), breaks = 40,
                   col = "steelblue", border = "white",
                   main = "Distribution of the association",
                   xlab = .association_label(x$method))
    graphics::abline(v = 0, col = "red", lwd = 2, lty = 2)
  }
  draw_estimate()
  .plot_pvalue_hist(x$stats)
  if (!is.null(path)) {
    .save_current_plot(paste0(path, "_estimate.png"), draw_estimate)
    .save_current_plot(paste0(path, "_p.png"),
                       function() .plot_pvalue_hist(x$stats))
  }
  invisible(NULL)
}

#' @noRd
association_maps <- function(x, alpha = x$alpha,
                             panels = c("estimate", "pvalue", "significance",
                                        "direction"),
                             path = NULL) {
  panels <- match.arg(panels, several.ok = TRUE)
  alpha <- .validate_probability(alpha, "alpha")
  estimate <- x$stats$estimate
  draw <- list(
    estimate = function() {
      .continuous_map(estimate, "diverging",
                      range = .robust_diverging_range(estimate),
                      main = paste(.association_label(x$method),
                                   "-- association"))
    },
    pvalue = function() .plot_pvalue_map(x$stats),
    significance = function() .plot_pvalue_significance(x$stats, alpha),
    direction = function() {
      sig <- x$stats$p <= alpha
      cls <- terra::ifel(sig & estimate > 0, 1,
                         terra::ifel(sig & estimate < 0, -1, 0))
      .safe_categorical_plot(
        cls, values = c(-1, 0, 1),
        colours = c("#1f77b4", "#D9D9D9", "#d62728"),
        labels = c("Negative", "Not significant", "Positive"),
        main = sprintf("Direction of association (alpha=%.2f, uncorrected)",
                       alpha),
        reverse = TRUE)
    }
  )
  for (panel in panels) {
    draw[[panel]]()
    if (!is.null(path)) {
      .save_current_plot(paste0(path, "_", panel, "_map.png"), draw[[panel]])
    }
  }
  invisible(NULL)
}
