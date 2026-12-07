# Keep required figure paths stable even when a valid analysis has no rows to
# plot. A labeled page distinguishes "not applicable" from a missing output.
write_no_data_diagnostic <- function(path, title, heading, detail,
                                     width = 11, height = 8.5) {
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off())
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  graphics::text(0.06, 0.91, title, adj = 0, font = 2, cex = 1.14,
                 col = "#23364D")
  graphics::segments(0.06, 0.86, 0.94, 0.86, col = "#CBD5E1", lwd = 1.3)
  graphics::text(0.5, 0.57, heading, font = 2, cex = 1.28, col = "#23364D")
  graphics::text(0.5, 0.46, paste(strwrap(detail, width = 76), collapse = "\n"),
                 cex = 1, col = "#465569")
  invisible(path)
}

# Use the same test for plotting and recovering the pre-fix diagnostic. Do
# not treat a missing or malformed audit column as evidence of zero comparisons.
rare_fragment_plot_rows <- function(audit) {
  required <- c("rt_difference_minutes", "spectral_distance")
  numeric_or_all_missing <- function(values) {
    is.numeric(values) || (is.logical(values) && all(is.na(values)))
  }
  if (!all(required %in% names(audit)) ||
      !all(vapply(audit[required], numeric_or_all_missing, logical(1)))) {
    stop("Rare-fragment audit has missing or nonnumeric RT/spectral distance columns.")
  }
  audit[is.finite(audit$rt_difference_minutes) &
          is.finite(audit$spectral_distance), , drop = FALSE]
}

# Keep the message pages identical for fresh and recovered runs.
write_empty_raw_dad_diagnostic <- function(path, title_prefix,
                                           reconciliation_rows = 0L) {
  note <- switch(
    basename(path),
    "rare_fragment_reconciliation_diagnostics.pdf" = list(
      title = "low-prevalence reconciliation audit",
      heading = "No eligible comparisons to plot",
      detail = if (reconciliation_rows > 0L) {
        paste(
          "Low-prevalence detections were reviewed, but none had a comparison",
          "with both finite retention-time and spectral distances. See the",
          "rare-fragment reconciliation audit for individual decisions."
        )
      } else "No low-prevalence detections entered the reconciliation review."
    ),
    "sample_by_peak_detection_matrix_strict.pdf" = list(
      title = "strict sample-by-peak detection matrix",
      heading = "No features passed the strict alignment filter",
      detail = paste(
        "The complete matrix retains all aligned features. Check the review",
        "matrix and alignment audit before using these data for inference."
      )
    ),
    "sample_by_peak_detection_matrix_review_features.pdf" = list(
      title = "excluded/review feature detection matrix",
      heading = "No features were excluded by the strict alignment filter",
      detail = paste(
        "The strict and complete feature sets are identical. This describes",
        "alignment only; it does not imply that every feature has a library label."
      )
    ),
    stop("No defined empty diagnostic for: ", path)
  )
  write_no_data_diagnostic(
    path, paste(title_prefix, note$title), note$heading, note$detail
  )
}
