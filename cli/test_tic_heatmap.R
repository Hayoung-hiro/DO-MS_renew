# TIC Heatmap Visualization Test
# Purpose: Visualize Total Ion Current across RT x m/z space
# Data: tic.tsv from variable_doms_1105

library(data.table)
library(ggplot2)
library(viridis)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/tic.tsv"
output_file <- "C:/Rwd/DO-MS-2.1.0/cli/output/tic_heatmap.png"

# Create output directory
dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Data
# ============================================================
cat("Loading TIC data...\n")
tic_data <- fread(input_file)
cat(sprintf("Loaded %d rows\n", nrow(tic_data)))
cat(sprintf("Columns: %s\n", paste(names(tic_data), collapse=", ")))
cat(sprintf("Unique runs: %d\n", length(unique(tic_data$Raw.File))))

# ============================================================
# Data Summary
# ============================================================
cat("\n=== Data Summary ===\n")
cat(sprintf("RT range: %.1f - %.1f min\n", min(tic_data$RT), max(tic_data$RT)))
cat(sprintf("MZ range: %.0f - %.0f\n", min(tic_data$MZ), max(tic_data$MZ)))
cat(sprintf("TIC range: %.2e - %.2e\n", min(tic_data$TIC), max(tic_data$TIC)))

# ============================================================
# Visualization 1: Single Run TIC Heatmap
# ============================================================
cat("\n=== Generating Single Run Heatmap ===\n")

# Select first run for initial visualization
first_run <- unique(tic_data$Raw.File)[1]
plot_data <- tic_data[Raw.File == first_run]

p1 <- ggplot(plot_data, aes(x = RT, y = MZ, fill = log10(TIC))) +
  geom_tile() +
  scale_fill_viridis(
    name = expression(log[10](TIC)),
    option = "plasma"
  ) +
  labs(
    title = "TIC Heatmap (Single Run)",
    subtitle = first_run,
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = gsub(".png", "_single.png", output_file),
  plot = p1,
  width = 12, height = 8, dpi = 150
)
cat(sprintf("Saved: %s\n", gsub(".png", "_single.png", output_file)))

# ============================================================
# Visualization 2: All Runs Faceted
# ============================================================
cat("\n=== Generating Faceted Heatmap (All Runs) ===\n")

p2 <- ggplot(tic_data, aes(x = RT, y = MZ, fill = log10(TIC))) +
  geom_tile() +
  facet_wrap(~Raw.File, ncol = 4) +
  scale_fill_viridis(
    name = expression(log[10](TIC)),
    option = "plasma"
  ) +
  labs(
    title = "TIC Heatmap Comparison Across Runs",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 6),
    axis.text = element_text(size = 6),
    legend.position = "bottom",
    legend.key.width = unit(2, "cm")
  )

ggsave(
  filename = gsub(".png", "_faceted.png", output_file),
  plot = p2,
  width = 16, height = 20, dpi = 150
)
cat(sprintf("Saved: %s\n", gsub(".png", "_faceted.png", output_file)))

# ============================================================
# Visualization 3: Averaged TIC Across Runs
# ============================================================
cat("\n=== Generating Averaged TIC Heatmap ===\n")

avg_tic <- tic_data[, .(TIC_mean = mean(TIC), TIC_sd = sd(TIC)), by = .(RT, MZ)]

p3 <- ggplot(avg_tic, aes(x = RT, y = MZ, fill = log10(TIC_mean))) +
  geom_tile() +
  scale_fill_viridis(
    name = expression(log[10](Mean~TIC)),
    option = "viridis"
  ) +
  labs(
    title = "Average TIC Heatmap (All Runs)",
    subtitle = sprintf("Averaged across %d runs", length(unique(tic_data$Raw.File))),
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = gsub(".png", "_averaged.png", output_file),
  plot = p3,
  width = 12, height = 8, dpi = 150
)
cat(sprintf("Saved: %s\n", gsub(".png", "_averaged.png", output_file)))

# ============================================================
# Visualization 4: TIC CV (Coefficient of Variation)
# ============================================================
cat("\n=== Generating TIC CV Heatmap ===\n")

avg_tic[, CV := TIC_sd / TIC_mean * 100]

p4 <- ggplot(avg_tic, aes(x = RT, y = MZ, fill = CV)) +
  geom_tile() +
  scale_fill_viridis(
    name = "CV (%)",
    option = "inferno",
    limits = c(0, 100),
    oob = scales::squish
  ) +
  labs(
    title = "TIC Coefficient of Variation",
    subtitle = "Lower CV = more reproducible signal",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = gsub(".png", "_cv.png", output_file),
  plot = p4,
  width = 12, height = 8, dpi = 150
)
cat(sprintf("Saved: %s\n", gsub(".png", "_cv.png", output_file)))

cat("\n=== Complete ===\n")
cat("Generated 4 TIC visualizations for evaluation.\n")
