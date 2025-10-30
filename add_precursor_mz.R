#!/usr/bin/env Rscript
# Script to add Precursor.Mz from report-lib.tsv to report.tsv

library(dplyr)
library(readr)

# Function to add Precursor.Mz to report.tsv
add_precursor_mz <- function(report_path, lib_path, output_path = NULL) {

  if(is.null(output_path)) {
    output_path <- report_path
  }

  cat("Reading report.tsv...\n")
  report <- read_tsv(report_path, col_types = cols())

  cat("Reading report-lib.tsv...\n")
  lib <- read_tsv(lib_path, col_types = cols())

  # Extract run name from FileName in lib
  lib <- lib %>%
    mutate(Run = basename(tools::file_path_sans_ext(FileName)))

  # Extract Precursor.Id from transition_name (everything before first underscore+number pattern)
  # transition_name format: PEPTIDESEQ4_98_1_0_9
  # Precursor.Id format: PEPTIDESEQ4
  lib <- lib %>%
    mutate(Precursor.Id = sub("_[0-9]+_.*$", "", transition_name))

  # Get unique Precursor.Mz per Run and Precursor.Id
  lib_unique <- lib %>%
    group_by(Run, Precursor.Id) %>%
    summarise(Precursor.Mz = first(PrecursorMz), .groups = "drop")

  cat(sprintf("Found %d unique Precursor.Mz values\n", nrow(lib_unique)))

  # Check if Precursor.Mz already exists
  if("Precursor.Mz" %in% colnames(report)) {
    cat("Precursor.Mz already exists in report.tsv, will be replaced\n")
    report <- report %>% select(-Precursor.Mz)
  }

  # Merge with report
  cat("Merging...\n")
  report_merged <- report %>%
    left_join(lib_unique, by = c("Run", "Precursor.Id"))

  # Check how many rows got Precursor.Mz
  n_with_mz <- sum(!is.na(report_merged$Precursor.Mz))
  n_total <- nrow(report_merged)
  cat(sprintf("Added Precursor.Mz to %d/%d rows (%.1f%%)\n",
              n_with_mz, n_total, 100*n_with_mz/n_total))

  # Write output
  cat(sprintf("Writing to %s...\n", output_path))
  write_tsv(report_merged, output_path)

  cat("Done!\n")

  return(invisible(report_merged))
}

# Command line interface
if(!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)

  if(length(args) < 2) {
    cat("Usage: Rscript add_precursor_mz.R <report.tsv> <report-lib.tsv> [output.tsv]\n")
    cat("\nExample:\n")
    cat("  Rscript add_precursor_mz.R report.tsv report-lib.tsv report_with_mz.tsv\n")
    cat("  Rscript add_precursor_mz.R report.tsv report-lib.tsv  # overwrites report.tsv\n")
    quit(status = 1)
  }

  report_path <- args[1]
  lib_path <- args[2]
  output_path <- if(length(args) >= 3) args[3] else report_path

  add_precursor_mz(report_path, lib_path, output_path)
}
