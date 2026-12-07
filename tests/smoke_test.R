## Lightweight release check that requires no private raw `.D` files.
## Run from the repository root with: Rscript tests/smoke_test.R

required_files <- c(
  "RUN_AGILENT_DAD.R",
  "00_library_inputs.R",
  "00_diagnostic_figures.R",
  "01_raw_agilent_dad_alignment.R",
  "02_nonlinear_compound_similarity.R",
  "03_comprehensive_unsupervised_analysis.R",
  "08_raw_dad_genus_pseudochromatograms.R",
  "09_organize_raw_dad_outputs.R",
  "VALIDATE_LIBRARY.R",
  "VALIDATE_OUTPUTS.R",
  "library/Absorbance_StandardLibrary_RawDAD.csv",
  "library/Absorbance_StandardLibrary_IdentityAnchors.csv",
  "library/compound_class_dictionary.csv",
  "library/compound_chromophore_dictionary.csv"
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing release files: ", paste(missing_files, collapse = ", "))
}

# Only code folders belong in the release check. Do not traverse private raw
# inputs or previous analysis folders, which may be cloud-only placeholders.
r_scripts <- c(
  list.files(".", pattern = "[.]R$", full.names = TRUE),
  list.files("tests", pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
)
invisible(lapply(r_scripts, parse))
cat("Parsed", length(r_scripts), "R scripts successfully.\n")

# Empty and all-NA audit files have logical columns after read.csv(). Confirm
# they do not produce plot points, but a real comparison is never dropped.
source("00_diagnostic_figures.R")
empty_audit <- data.frame(
  rt_difference_minutes = logical(), spectral_distance = logical()
)
missing_distances <- data.frame(
  rt_difference_minutes = NA, spectral_distance = NA
)
complete_audit <- data.frame(
  rt_difference_minutes = c(0.04, NA), spectral_distance = c(0.01, NA)
)
stopifnot(
  nrow(rare_fragment_plot_rows(empty_audit)) == 0L,
  nrow(rare_fragment_plot_rows(missing_distances)) == 0L,
  identical(rare_fragment_plot_rows(complete_audit),
            complete_audit[1, , drop = FALSE])
)

# Each known empty diagnostic still writes a PDF meeting the validator's
# minimum-size check. These tests need only base R, no private sample data.
diagnostic_test_dir <- tempfile("empty-diagnostics-")
dir.create(diagnostic_test_dir)
empty_pdfs <- file.path(diagnostic_test_dir, c(
  "rare_fragment_reconciliation_diagnostics.pdf",
  "sample_by_peak_detection_matrix_strict.pdf",
  "sample_by_peak_detection_matrix_review_features.pdf"
))
for (path in empty_pdfs) {
  write_empty_raw_dad_diagnostic(path, "Smoke test", reconciliation_rows = 1L)
}
stopifnot(all(file.exists(empty_pdfs)), all(file.info(empty_pdfs)$size > 1000))
unlink(diagnostic_test_dir, recursive = TRUE)

validation_status <- system2(
  file.path(R.home("bin"), "Rscript"), "VALIDATE_LIBRARY.R"
)
if (!identical(validation_status, 0L)) {
  stop("Packaged library validation failed.")
}

cat("Release smoke test passed.\n")
