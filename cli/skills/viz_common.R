# ============================================================
# DO-MS DIA-NN Visualization Common Functions
# Purpose: Shared utilities for all visualization sub-agents
# ============================================================

library(data.table)
library(ggplot2)
library(viridis)
library(yaml)

# ============================================================
# Group Assignment Function (Vectorized)
# ============================================================
assign_groups_vectorized <- function(data, run_col = "Run") {
  unique_runs <- unique(data[[run_col]])
  run_mapping <- data.table(Run = unique_runs)
  setnames(run_mapping, "Run", run_col)

  # Vectorized pattern matching
  run_mapping[, Condition := fifelse(
    grepl("1103_Control|20251030", get(run_col)), "Control",
    fifelse(grepl("1105_Test|20251105", get(run_col)), "Test", NA_character_)
  )]
  run_mapping[, Gradient := fifelse(
    grepl("_30min_", get(run_col)), "30min",
    fifelse(grepl("_60min_", get(run_col)), "60min",
    fifelse(grepl("_90min_", get(run_col)), "90min", NA_character_))
  )]
  run_mapping[, Replicate := fifelse(
    grepl("_01\\.raw$|_01$", get(run_col)), "1",
    fifelse(grepl("_02\\.raw$|_02$", get(run_col)), "2",
    fifelse(grepl("_03\\.raw$|_03$", get(run_col)), "3",
    fifelse(grepl("_04\\.raw$|_04$", get(run_col)), "4", NA_character_)))
  )]
  run_mapping[, Group := paste(Condition, Gradient, sep = "_")]
  run_mapping[, Run_short := paste0(
    substr(Condition, 1, 1),
    gsub("min", "", Gradient),
    "_R", Replicate
  )]

  # Merge back
  data <- merge(data, run_mapping, by = run_col, all.x = TRUE)

  # Factor ordering
  data[, Group := factor(Group, levels = c(
    "Control_30min", "Control_60min", "Control_90min",
    "Test_30min", "Test_60min", "Test_90min"
  ))]
  data[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

  return(data)
}

# ============================================================
# Common Theme
# ============================================================
theme_doms <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )
}

# ============================================================
# Gradient Labeller
# ============================================================
gradient_labeller <- labeller(
  Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
)

# ============================================================
# Color Palettes
# ============================================================
condition_colors <- c("Control" = "#377EB8", "Test" = "#E41A1C")
ms_level_colors <- c("1" = "#E41A1C", "2" = "#377EB8")

# ============================================================
# Save Plot Helper
# ============================================================
save_plot <- function(plot, filename, output_dir, width = 12, height = 6, dpi = 150) {
  filepath <- file.path(output_dir, filename)
  ggsave(filepath, plot, width = width, height = height, dpi = dpi)
  cat(sprintf("Saved: %s\n", filename))
  return(filepath)
}

# ============================================================
# Configuration
# ============================================================
get_config <- function() {
  list(
    input_dir = "C:/Users/KBSI/Downloads/variable_doms_1105",
    output_dir = "C:/Rwd/DO-MS-2.1.0/cli/output_grouped",
    group_file = "C:/Rwd/DO-MS-2.1.0/cli/sample_groups.yaml"
  )
}

cat("viz_common.R loaded successfully\n")
