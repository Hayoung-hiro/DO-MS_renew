# Feature Analysis with Group Comparison
# Purpose: Group-aware feature QC and comparison
# Focus: Replicate consistency, group differences, outlier detection

library(data.table)
library(ggplot2)
library(viridis)
library(yaml)
library(hexbin)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/features.tsv"
group_file <- "C:/Rwd/DO-MS-2.1.0/cli/sample_groups.yaml"
output_dir <- "C:/Rwd/DO-MS-2.1.0/cli/output_grouped"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Group Configuration
# ============================================================
cat("Loading group configuration...\n")
config <- yaml::read_yaml(group_file)

# ============================================================
# Load Data
# ============================================================
cat("Loading features data...\n")
features <- fread(input_file)
cat(sprintf("Loaded %d features from %d runs\n", nrow(features), length(unique(features$Run))))

# ============================================================
# Assign Groups (vectorized for performance)
# ============================================================
cat("Assigning groups (vectorized)...\n")

# Create mapping table from unique runs first
unique_runs <- unique(features$Run)
run_mapping <- data.table(Run = unique_runs)

# Vectorized pattern matching
run_mapping[, Condition := fifelse(
  grepl("1103_Control|20251030", Run), "Control",
  fifelse(grepl("1105_Test|20251105", Run), "Test", NA_character_)
)]
run_mapping[, Gradient := fifelse(
  grepl("_30min_", Run), "30min",
  fifelse(grepl("_60min_", Run), "60min",
  fifelse(grepl("_90min_", Run), "90min", NA_character_))
)]
run_mapping[, Replicate := fifelse(
  grepl("_01\\.raw$|_01$", Run), "1",
  fifelse(grepl("_02\\.raw$|_02$", Run), "2",
  fifelse(grepl("_03\\.raw$|_03$", Run), "3",
  fifelse(grepl("_04\\.raw$|_04$", Run), "4", NA_character_)))
)]
run_mapping[, Group := paste(Condition, Gradient, sep = "_")]
run_mapping[, Run_short := paste0(
  substr(Condition, 1, 1),
  gsub("min", "", Gradient),
  "_R", Replicate
)]

# Join back to main data
features <- merge(features, run_mapping, by = "Run", all.x = TRUE)

# Factor ordering
features[, Group := factor(Group, levels = c(
  "Control_30min", "Control_60min", "Control_90min",
  "Test_30min", "Test_60min", "Test_90min"
))]
features[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

cat("Group assignment complete.\n")

# ============================================================
# Visualization 1: Feature Count Comparison by Group
# ============================================================
cat("\n=== Generating Feature Count by Group ===\n")

run_counts <- features[, .(n_features = .N), by = .(Run, Run_short, Condition, Gradient, Replicate, Group)]

# Calculate group means for reference lines
group_means <- run_counts[, .(mean_count = mean(n_features)), by = Group]

p1 <- ggplot(run_counts, aes(x = Replicate, y = n_features, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_hline(data = group_means, aes(yintercept = mean_count),
             linetype = "dashed", color = "black", linewidth = 0.5) +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Feature Count by Replicate and Group",
    subtitle = "Dashed line = group mean | Compare replicate consistency",
    x = "Replicate",
    y = "Number of Features"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "feature_count_by_group.png"), p1, width = 12, height = 8, dpi = 150)
cat("Saved: feature_count_by_group.png\n")

# ============================================================
# Visualization 2: Feature Count CV within Groups (QC)
# ============================================================
cat("\n=== Generating Feature Count QC ===\n")

group_cv <- run_counts[, .(
  mean_count = mean(n_features),
  sd_count = sd(n_features),
  cv = sd(n_features) / mean(n_features) * 100,
  min_count = min(n_features),
  max_count = max(n_features)
), by = .(Group, Condition, Gradient)]

p2 <- ggplot(group_cv, aes(x = Group, y = cv, fill = Condition)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Feature Count Variability (CV%) by Group",
    subtitle = "Lower CV = better replicate reproducibility | Red line = 10% threshold",
    x = "Group",
    y = "Coefficient of Variation (%)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

ggsave(file.path(output_dir, "feature_count_cv.png"), p2, width = 10, height = 6, dpi = 150)
cat("Saved: feature_count_cv.png\n")

# ============================================================
# Visualization 3: Feature Density by Group (Hexbin)
# ============================================================
cat("\n=== Generating Feature Density by Group ===\n")

# Aggregate features per group (not per run) for cleaner comparison
p3 <- ggplot(features, aes(x = rtApex, y = mz)) +
  geom_hex(bins = 60) +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_viridis(
    name = "Feature\nCount",
    option = "plasma",
    trans = "log10"
  ) +
  labs(
    title = "Feature Density Distribution by Group",
    subtitle = "RT x m/z feature detection pattern comparison",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "feature_density_by_group.png"), p3, width = 14, height = 8, dpi = 150)
cat("Saved: feature_density_by_group.png\n")

# ============================================================
# Visualization 4: FWHM by Group (Chromatography QC)
# ============================================================
cat("\n=== Generating FWHM Analysis by Group ===\n")

# Bin RT and calculate FWHM statistics per group
features[, RT_bin := round(rtApex)]

fwhm_by_group <- features[!is.na(fwhm), .(
  fwhm_median = median(fwhm),
  fwhm_q25 = quantile(fwhm, 0.25),
  fwhm_q75 = quantile(fwhm, 0.75),
  n = .N
), by = .(Group, Condition, Gradient, RT_bin)]

p4 <- ggplot(fwhm_by_group, aes(x = RT_bin, y = fwhm_median, color = Condition)) +
  geom_ribbon(aes(ymin = fwhm_q25, ymax = fwhm_q75, fill = Condition),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Peak Width (FWHM) Across Gradient by Group",
    subtitle = "Line = median, ribbon = IQR | Compare chromatography consistency",
    x = "Retention Time (min)",
    y = "FWHM (min)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  ) +
  coord_cartesian(ylim = c(0, quantile(fwhm_by_group$fwhm_q75, 0.95, na.rm = TRUE)))

ggsave(file.path(output_dir, "feature_fwhm_by_group.png"), p4, width = 14, height = 6, dpi = 150)
cat("Saved: feature_fwhm_by_group.png\n")

# ============================================================
# Visualization 5: Intensity Distribution by Group
# ============================================================
cat("\n=== Generating Intensity Distribution by Group ===\n")

p5 <- ggplot(features, aes(x = log10(intensitySum), fill = Condition)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Feature Intensity Distribution by Group",
    subtitle = "Compare intensity profiles between conditions",
    x = expression(log[10](Intensity)),
    y = "Density"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "feature_intensity_by_group.png"), p5, width = 12, height = 5, dpi = 150)
cat("Saved: feature_intensity_by_group.png\n")

# ============================================================
# Visualization 6: Averagine Correlation QC by Group
# ============================================================
cat("\n=== Generating Isotope Pattern QC ===\n")

avg_corr_summary <- features[, .(
  median_corr = median(averagineCorr, na.rm = TRUE),
  q10_corr = quantile(averagineCorr, 0.1, na.rm = TRUE),
  pct_high_quality = sum(averagineCorr > 0.9, na.rm = TRUE) / .N * 100
), by = .(Run_short, Group, Condition, Gradient, Replicate)]

avg_corr_summary[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

p6 <- ggplot(avg_corr_summary, aes(x = Run_short, y = pct_high_quality, fill = Condition)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "High-Quality Isotope Pattern Features (Averagine Corr > 0.9)",
    subtitle = "Percentage of features with excellent isotope pattern matching",
    x = "Run",
    y = "% High Quality Features"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "feature_isotope_qc.png"), p6, width = 14, height = 6, dpi = 150)
cat("Saved: feature_isotope_qc.png\n")

# ============================================================
# Visualization 7: Charge State Distribution by Gradient
# ============================================================
cat("\n=== Generating Charge Distribution by Gradient ===\n")

charge_summary <- features[charge %in% 2:5, .N, by = .(Condition, Gradient, charge)]
charge_summary[, pct := N / sum(N) * 100, by = .(Condition, Gradient)]

p7 <- ggplot(charge_summary, aes(x = factor(charge), y = pct, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Charge State Distribution by Group",
    subtitle = "Compare ionization patterns between conditions",
    x = "Charge State",
    y = "Percentage (%)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "feature_charge_by_group.png"), p7, width = 12, height = 5, dpi = 150)
cat("Saved: feature_charge_by_group.png\n")

# ============================================================
# Summary Statistics
# ============================================================
cat("\n=== QC Summary ===\n")
cat("Feature count summary by group:\n")
print(run_counts[, .(
  mean = mean(n_features),
  sd = sd(n_features),
  cv = sd(n_features)/mean(n_features)*100
), by = Group][order(Group)])

cat("\n=== Complete ===\n")
cat("Generated 7 group-aware feature visualizations.\n")
