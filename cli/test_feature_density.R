# Feature Density Visualization Test
# Purpose: Visualize feature distribution in RT x m/z space
# Data: features.tsv from variable_doms_1105

library(data.table)
library(ggplot2)
library(viridis)
library(hexbin)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/features.tsv"
output_dir <- "C:/Rwd/DO-MS-2.1.0/cli/output"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Data
# ============================================================
cat("Loading features data...\n")
features <- fread(input_file)
cat(sprintf("Loaded %d rows\n", nrow(features)))
cat(sprintf("Columns: %s\n", paste(names(features), collapse=", ")))

# ============================================================
# Data Summary
# ============================================================
cat("\n=== Data Summary ===\n")
cat(sprintf("Unique runs: %d\n", length(unique(features$Run))))
cat(sprintf("RT range: %.2f - %.2f min\n", min(features$rtApex), max(features$rtApex)))
cat(sprintf("m/z range: %.1f - %.1f\n", min(features$mz), max(features$mz)))
cat(sprintf("Charge states: %s\n", paste(sort(unique(features$charge)), collapse=", ")))
cat(sprintf("Intensity range: %.2e - %.2e\n", min(features$intensitySum), max(features$intensitySum)))

# ============================================================
# Visualization 1: Hexbin Density (All Features)
# ============================================================
cat("\n=== Generating Hexbin Density Plot ===\n")

p1 <- ggplot(features, aes(x = rtApex, y = mz)) +
  geom_hex(bins = 100) +
  scale_fill_viridis(
    name = "Feature\nCount",
    option = "plasma",
    trans = "log10"
  ) +
  labs(
    title = "Feature Density Map (All Runs)",
    subtitle = sprintf("%s features total", format(nrow(features), big.mark=",")),
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "feature_density_hexbin.png"),
  plot = p1,
  width = 12, height = 8, dpi = 150
)
cat("Saved: feature_density_hexbin.png\n")

# ============================================================
# Visualization 2: Density by Charge State
# ============================================================
cat("\n=== Generating Charge State Density ===\n")

# Filter to common charge states (2-5)
features_filtered <- features[charge %in% c(2, 3, 4, 5)]

p2 <- ggplot(features_filtered, aes(x = rtApex, y = mz)) +
  geom_hex(bins = 60) +
  facet_wrap(~paste("Charge", charge), ncol = 2) +
  scale_fill_viridis(
    name = "Count",
    option = "viridis",
    trans = "log10"
  ) +
  labs(
    title = "Feature Density by Charge State",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "feature_density_by_charge.png"),
  plot = p2,
  width = 12, height = 10, dpi = 150
)
cat("Saved: feature_density_by_charge.png\n")

# ============================================================
# Visualization 3: Intensity-weighted Density
# ============================================================
cat("\n=== Generating Intensity-weighted Density ===\n")

# Sample for performance (if needed)
set.seed(42)
if(nrow(features) > 100000) {
  sample_idx <- sample(nrow(features), 100000)
  plot_data <- features[sample_idx]
  sample_note <- "(100K sample)"
} else {
  plot_data <- features
  sample_note <- ""
}

p3 <- ggplot(plot_data, aes(x = rtApex, y = mz, color = log10(intensitySum))) +
  geom_point(alpha = 0.1, size = 0.3) +
  scale_color_viridis(
    name = expression(log[10](Intensity)),
    option = "plasma"
  ) +
  labs(
    title = paste("Feature Intensity Distribution", sample_note),
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "feature_intensity_scatter.png"),
  plot = p3,
  width = 12, height = 8, dpi = 150
)
cat("Saved: feature_intensity_scatter.png\n")

# ============================================================
# Visualization 4: Averagine Correlation Quality
# ============================================================
cat("\n=== Generating Averagine Correlation Analysis ===\n")

p4 <- ggplot(features, aes(x = averagineCorr, fill = factor(charge))) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
  facet_wrap(~paste("Charge", charge), scales = "free_y", ncol = 3) +
  scale_fill_viridis(discrete = TRUE, name = "Charge") +
  labs(
    title = "Isotope Pattern Quality (Averagine Correlation)",
    subtitle = "Higher correlation = better isotope pattern match",
    x = "Averagine Correlation",
    y = "Feature Count"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(output_dir, "feature_averagine_quality.png"),
  plot = p4,
  width = 14, height = 8, dpi = 150
)
cat("Saved: feature_averagine_quality.png\n")

# ============================================================
# Visualization 5: FWHM by RT
# ============================================================
cat("\n=== Generating FWHM Analysis ===\n")

# Bin RT and calculate median FWHM
features[, rt_bin := round(rtApex)]
fwhm_summary <- features[, .(
  fwhm_median = median(fwhm, na.rm = TRUE),
  fwhm_q25 = quantile(fwhm, 0.25, na.rm = TRUE),
  fwhm_q75 = quantile(fwhm, 0.75, na.rm = TRUE),
  n = .N
), by = .(Run, rt_bin)]

p5 <- ggplot(fwhm_summary, aes(x = rt_bin, y = fwhm_median)) +
  geom_ribbon(aes(ymin = fwhm_q25, ymax = fwhm_q75, group = Run),
              alpha = 0.1, fill = "blue") +
  geom_line(aes(group = Run, color = Run), alpha = 0.5) +
  labs(
    title = "Peak Width (FWHM) Across Gradient",
    subtitle = "Ribbon shows IQR, lines show median per run",
    x = "Retention Time (min)",
    y = "FWHM (min)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "none"  # Too many runs for legend
  ) +
  coord_cartesian(ylim = c(0, quantile(fwhm_summary$fwhm_median, 0.99)))

ggsave(
  filename = file.path(output_dir, "feature_fwhm_by_rt.png"),
  plot = p5,
  width = 12, height = 6, dpi = 150
)
cat("Saved: feature_fwhm_by_rt.png\n")

# ============================================================
# Visualization 6: Per-Run Feature Comparison
# ============================================================
cat("\n=== Generating Per-Run Comparison ===\n")

run_summary <- features[, .(
  n_features = .N,
  median_intensity = median(intensitySum),
  median_fwhm = median(fwhm, na.rm = TRUE),
  median_charge = median(charge)
), by = Run]

run_summary[, Run_short := gsub(".*_([0-9]+)$", "Run_\\1", Run)]

p6 <- ggplot(run_summary, aes(x = reorder(Run_short, -n_features), y = n_features)) +
  geom_bar(stat = "identity", fill = "#7570B3") +
  geom_text(aes(label = format(n_features, big.mark=",")),
            vjust = -0.3, size = 2.5) +
  labs(
    title = "Feature Count by Run",
    x = "Run",
    y = "Number of Features"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8)
  )

ggsave(
  filename = file.path(output_dir, "feature_count_by_run.png"),
  plot = p6,
  width = 14, height = 6, dpi = 150
)
cat("Saved: feature_count_by_run.png\n")

cat("\n=== Complete ===\n")
cat("Generated 6 feature visualizations for evaluation.\n")
