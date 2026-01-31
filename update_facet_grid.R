#!/usr/bin/env Rscript
# Script to update all DIA-NN modules with facet grid configuration

library(stringr)

# List of files to update (excluding instrument_09 which is already updated)
files_to_update <- c(
  "modules/dia-nn/020_Ion_Sampling/instrument_01_DIA_MS1_int_ID_Label.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_02_IDs_by_RT.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_03_DIA_MS1_int_ID.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_04_DIA_MS1_Intersected_int.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_05_DIA_MS1_Intersected_int_Norm.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_06_charge_count.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_07_DIA_MS2_Intersected_int.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_08_DIA_MS2_Intersected_int_Norm.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_10_DIA_IM_Intersected_int_Norm.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_11_ms1_fill_time_dist.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_12_ms1_tic.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_13_ms1_fill_times.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_14_ms2_fill_time_dist.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_15_ms2_fill_times.R",
  "modules/dia-nn/020_Ion_Sampling/Instrument_16_ms2_fill_time_matrix.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_17_DIA_MS1_counts.R",
  "modules/dia-nn/020_Ion_Sampling/instrument_20_DIA_MS1_MS2_Ratio.R",
  "modules/dia-nn/030_Identifications/01_ms1vsms2_IDs.R",
  "modules/dia-nn/030_Identifications/10_miscleavage_K.R",
  "modules/dia-nn/030_Identifications/10_miscleavage_R.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/20_total_IDs.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/21_channel_ids.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/24_protein_IDs.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/30_channel_intensity.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/31_quantification_variability_MS1.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/32_quantification_variability_MS2.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/40_ms1_ids.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/50_missing_data_precursor.R",
  "modules/dia-nn/050_plex-DIA_Diagnostics/51_missing_data_proteins.R",
  "modules/dia-nn/060_Feature_Detection/01_charge_distribution.R",
  "modules/dia-nn/060_Feature_Detection/02_nIsotopes.R",
  "modules/dia-nn/060_Feature_Detection/03_nscans.R",
  "modules/dia-nn/060_Feature_Detection/04_RT_length_base.R",
  "modules/dia-nn/060_Feature_Detection/041_IDs_by_RT.R",
  "modules/dia-nn/060_Feature_Detection/042_IDs_by_mz.R",
  "modules/dia-nn/060_Feature_Detection/05_intensity_distribution.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/01_charge_distribution_TIMS.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/02_nIsotopes_TIMS.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/04_RT_length_base_TIMS.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/041_IDs_by_RT_TIMS.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/042_IDs_by_mz_TIMS.R",
  "modules/dia-nn/070_Feature_Detection_TIMS/05_intensity_distribution_TIMS.R"
)

update_file <- function(file_path) {
  cat("Processing:", file_path, "\n")

  # Read file content
  content <- readLines(file_path, warn = FALSE)

  # Find .plot function
  plot_func_start <- which(str_detect(content, "^\\.plot <- function\\("))

  if (length(plot_func_start) == 0) {
    cat("  WARNING: .plot function not found in", file_path, "\n")
    return(FALSE)
  }

  # Check if already updated (has get_facet_grid_params call)
  if (any(str_detect(content, "get_facet_grid_params"))) {
    cat("  SKIP: Already updated\n")
    return(TRUE)
  }

  # Find facet_wrap line
  facet_line_idx <- which(str_detect(content, "facet_wrap\\(~Raw\\.file"))

  if (length(facet_line_idx) == 0) {
    cat("  WARNING: facet_wrap(~Raw.file) not found\n")
    return(FALSE)
  }

  # Take the first facet_wrap occurrence (should be in .plot function)
  facet_line_idx <- facet_line_idx[1]

  # Get the original facet_wrap line
  original_line <- content[facet_line_idx]

  # Extract indentation
  indent_match <- str_match(original_line, "^(\\s+)")
  indent <- ifelse(is.na(indent_match[1,2]), "    ", indent_match[1,2])

  # Create new lines
  new_lines <- c(
    paste0(indent, "# Get facet grid settings"),
    paste0(indent, "facet_params <- get_facet_grid_params(input)"),
    paste0(indent, "")
  )

  # Replace facet_wrap pattern
  # Old: facet_wrap(~Raw.file, nrow = 1, scales = "free_x")
  # New: facet_wrap(~Raw.file, nrow = facet_params$nrow, ncol = facet_params$ncol, scales = facet_params$scales)
  updated_line <- str_replace(
    original_line,
    "facet_wrap\\(~Raw\\.file,\\s*nrow\\s*=\\s*1(,\\s*scales\\s*=\\s*\"[^\"]+\")?",
    "facet_wrap(~Raw.file, nrow = facet_params$nrow, ncol = facet_params$ncol,\n               scales = facet_params$scales"
  )

  # Insert new lines before facet_wrap line
  new_content <- c(
    content[1:(facet_line_idx - 1)],
    new_lines,
    updated_line,
    content[(facet_line_idx + 1):length(content)]
  )

  # Write updated content
  writeLines(new_content, file_path)

  cat("  SUCCESS: Updated\n")
  return(TRUE)
}

# Process all files
cat("Starting facet grid update for", length(files_to_update), "files\n\n")

success_count <- 0
skip_count <- 0
warning_count <- 0

for (file in files_to_update) {
  result <- tryCatch({
    update_file(file)
  }, error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n")
    return(FALSE)
  })

  if (result) {
    if (any(str_detect(readLines(file, warn = FALSE), "SKIP"))) {
      skip_count <- skip_count + 1
    } else {
      success_count <- success_count + 1
    }
  } else {
    warning_count <- warning_count + 1
  }
}

cat("\n==============================================\n")
cat("Update Summary:\n")
cat("  Total files:", length(files_to_update), "\n")
cat("  Successfully updated:", success_count, "\n")
cat("  Already updated (skipped):", skip_count, "\n")
cat("  Warnings/Errors:", warning_count, "\n")
cat("==============================================\n")
