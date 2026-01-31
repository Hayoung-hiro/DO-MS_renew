# TIC Heatmap with Group Analysis
# Purpose: Group-aware TIC visualization for QC and outlier detection
# Key insight: Identify problematic runs via replicate CV comparison

library(data.table)
library(ggplot2)
library(viridis)
library(yaml)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/tic.tsv"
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
cat("Loading TIC data...\n")
tic_data <- fread(input_file)
cat(sprintf("Loaded %d rows, %d runs\n", nrow(tic_data), length(unique(tic_data$Raw.File))))

# ============================================================
# Assign Groups Based on Patterns
# ============================================================
cat("Assigning sample groups...\n")

assign_factor <- function(run_name, factor_config) {
  for (level in factor_config$levels) {
    if (grepl(level$pattern, run_name, perl = TRUE)) {
      return(level$id)
    }
  }
  return(NA_character_)
}

tic_data[, Condition := sapply(Raw.File, function(x) assign_factor(x, config$factors$condition))]
tic_data[, Gradient := sapply(Raw.File, function(x) assign_factor(x, config$factors$gradient))]
tic_data[, Replicate := sapply(Raw.File, function(x) assign_factor(x, config$factors$replicate))]
tic_data[, Group := paste(Condition, Gradient, sep = "_")]

# Short label for plotting
tic_data[, Run_short := paste0(
  substr(Condition, 1, 1),  # C or T
  gsub("min", "", Gradient), # 30, 60, 90
  "_R", Replicate
)]

cat("Group assignment:\n")
print(tic_data[, .N, by = .(Condition, Gradient, Replicate)][order(Condition, Gradient, Replicate)])

# ============================================================
# Visualization 1: Faceted by Group (Condition x Gradient)
# ============================================================
cat("\n=== Generating Group-Faceted TIC Heatmap ===\n")

# Order groups logically
tic_data[, Group := factor(Group, levels = c(
  "Control_30min", "Control_60min", "Control_90min",
  "Test_30min", "Test_60min", "Test_90min"
))]

p1 <- ggplot(tic_data, aes(x = RT, y = MZ, fill = log10(TIC))) +
  geom_tile() +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_viridis(
    name = expression(log[10](TIC)),
    option = "plasma"
  ) +
  labs(
    title = "TIC Heatmap by Experimental Group",
    subtitle = "Rows: Condition | Columns: Gradient Length",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(2, "cm")
  )

ggsave(file.path(output_dir, "tic_by_group.png"), p1, width = 14, height = 8, dpi = 150)
cat("Saved: tic_by_group.png\n")

# ============================================================
# Visualization 2: Within-Group CV Heatmap (QC Focus)
# ============================================================
cat("\n=== Generating Within-Group CV Heatmap ===\n")

# Calculate CV within each group (across replicates)
group_cv <- tic_data[, .(
  TIC_mean = mean(TIC),
  TIC_sd = sd(TIC),
  TIC_cv = sd(TIC) / mean(TIC) * 100,
  n_reps = .N
), by = .(Group, Condition, Gradient, RT, MZ)]

p2 <- ggplot(group_cv, aes(x = RT, y = MZ, fill = TIC_cv)) +
  geom_tile() +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_viridis(
    name = "CV (%)",
    option = "inferno",
    limits = c(0, 50),
    oob = scales::squish
  ) +
  labs(
    title = "Within-Group TIC Reproducibility (CV%)",
    subtitle = "Lower CV = better replicate agreement | High CV regions indicate instability",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(2, "cm")
  )

ggsave(file.path(output_dir, "tic_cv_by_group.png"), p2, width = 14, height = 8, dpi = 150)
cat("Saved: tic_cv_by_group.png\n")

# ============================================================
# Visualization 3: Outlier Detection - Deviation from Group Mean
# ============================================================
cat("\n=== Generating Outlier Detection Plot ===\n")

# Calculate each run's deviation from its group mean
tic_with_group_mean <- merge(
  tic_data,
  group_cv[, .(Group, RT, MZ, TIC_mean)],
  by = c("Group", "RT", "MZ")
)
tic_with_group_mean[, TIC_deviation := (TIC - TIC_mean) / TIC_mean * 100]
tic_with_group_mean[, TIC_zscore := (TIC - TIC_mean) / group_cv[
  .(Group, RT, MZ), TIC_sd, on = c("Group", "RT", "MZ")
]]

# Summarize deviation per run
run_deviation <- tic_with_group_mean[, .(
  mean_deviation = mean(abs(TIC_deviation), na.rm = TRUE),
  median_deviation = median(abs(TIC_deviation), na.rm = TRUE),
  max_deviation = max(abs(TIC_deviation), na.rm = TRUE),
  outlier_count = sum(abs(TIC_deviation) > 50, na.rm = TRUE)
), by = .(Raw.File, Run_short, Group, Condition, Gradient, Replicate)]

# Order by group
run_deviation[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

p3 <- ggplot(run_deviation, aes(x = Run_short, y = mean_deviation, fill = Condition)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 20, linetype = "dashed", color = "red") +
  annotate("text", x = 1, y = 22, label = "QC threshold (20%)", hjust = 0, color = "red", size = 3) +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Run Deviation from Group Mean TIC",
    subtitle = "Higher values indicate potential outlier runs",
    x = "Run",
    y = "Mean Absolute Deviation (%)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "tic_outlier_detection.png"), p3, width = 14, height = 6, dpi = 150)
cat("Saved: tic_outlier_detection.png\n")

# ============================================================
# Visualization 4: High-CV Region Summary
# ============================================================
cat("\n=== Generating High-CV Region Analysis ===\n")

# Identify regions with consistently high CV
high_cv_threshold <- 30
high_cv_regions <- group_cv[TIC_cv > high_cv_threshold, .(
  n_groups = .N,
  mean_cv = mean(TIC_cv)
), by = .(RT, MZ)]

# Which RT/MZ regions are problematic across multiple groups?
p4 <- ggplot(high_cv_regions[n_groups >= 2], aes(x = RT, y = MZ, color = mean_cv, size = n_groups)) +
  geom_point(alpha = 0.7) +
  scale_color_viridis(
    name = "Mean CV (%)",
    option = "magma"
  ) +
  scale_size_continuous(name = "# Groups\nAffected", range = c(1, 5)) +
  labs(
    title = "Consistently High-CV Regions Across Groups",
    subtitle = sprintf("Regions with CV > %d%% in 2+ groups", high_cv_threshold),
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "tic_high_cv_regions.png"), p4, width = 12, height = 8, dpi = 150)
cat("Saved: tic_high_cv_regions.png\n")

# ============================================================
# Visualization 5: Condition Comparison (Test vs Control)
# ============================================================
cat("\n=== Generating Condition Comparison ===\n")

# Average within condition for each gradient
condition_avg <- tic_data[, .(TIC_mean = mean(TIC)), by = .(Condition, Gradient, RT, MZ)]
condition_wide <- dcast(condition_avg, Gradient + RT + MZ ~ Condition, value.var = "TIC_mean")
condition_wide[, log2FC := log2(Test / Control)]

p5 <- ggplot(condition_wide, aes(x = RT, y = MZ, fill = log2FC)) +
  geom_tile() +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_gradient2(
    name = expression(log[2](Test/Control)),
    low = "#377EB8", mid = "white", high = "#E41A1C",
    midpoint = 0,
    limits = c(-1, 1),
    oob = scales::squish
  ) +
  labs(
    title = "TIC Difference: Test vs Control",
    subtitle = "Blue = higher in Control | Red = higher in Test",
    x = "Retention Time (min)",
    y = "m/z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom",
    legend.key.width = unit(2, "cm")
  )

ggsave(file.path(output_dir, "tic_condition_diff.png"), p5, width = 14, height = 6, dpi = 150)
cat("Saved: tic_condition_diff.png\n")

# ============================================================
# Summary Statistics
# ============================================================
cat("\n=== QC Summary ===\n")
cat("Runs with high deviation (>20%):\n")
print(run_deviation[mean_deviation > 20, .(Run_short, Group, mean_deviation)])

cat("\nGroup CV summary:\n")
group_cv_summary <- group_cv[, .(
  median_cv = median(TIC_cv, na.rm = TRUE),
  q95_cv = quantile(TIC_cv, 0.95, na.rm = TRUE)
), by = Group]
print(group_cv_summary[order(Group)])

cat("\n=== Complete ===\n")
cat("Generated 5 group-aware TIC visualizations.\n")
