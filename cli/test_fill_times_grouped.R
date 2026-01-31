# Fill Time Analysis with Group Comparison
# Purpose: Group-aware ion sampling analysis for QC
# Focus: MS1/MS2 fill time patterns, window efficiency, replicate consistency

library(data.table)
library(ggplot2)
library(viridis)
library(yaml)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/fill_times.tsv"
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
cat("Loading fill_times data...\n")
fill_times <- fread(input_file)
cat(sprintf("Loaded %d rows from %d runs\n", nrow(fill_times), length(unique(fill_times$Run))))

# ============================================================
# Assign Groups (vectorized for performance)
# ============================================================
cat("Assigning groups (vectorized)...\n")

# Create mapping table from unique runs first
unique_runs <- unique(fill_times$Run)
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
fill_times <- merge(fill_times, run_mapping, by = "Run", all.x = TRUE)

# Factor ordering
fill_times[, Group := factor(Group, levels = c(
  "Control_30min", "Control_60min", "Control_90min",
  "Test_30min", "Test_60min", "Test_90min"
))]
fill_times[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

cat("Group assignment complete.\n")

# ============================================================
# Visualization 1: MS1 vs MS2 Fill Time by Group
# ============================================================
cat("\n=== Generating MS Level Fill Time by Group ===\n")

# Summarize by run and MS level
ms_summary <- fill_times[, .(
  mean_fill = mean(Fill.Time),
  median_fill = median(Fill.Time),
  q25 = quantile(Fill.Time, 0.25),
  q75 = quantile(Fill.Time, 0.75)
), by = .(Run_short, Group, Condition, Gradient, Replicate, Ms.Level)]

ms_summary[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

p1 <- ggplot(ms_summary, aes(x = Run_short, y = mean_fill, fill = factor(Ms.Level))) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("1" = "#E41A1C", "2" = "#377EB8"), name = "MS Level") +
  labs(
    title = "Mean Fill Time by Run and MS Level",
    subtitle = "MS1 (red) vs MS2 (blue) ion accumulation times",
    x = "Run",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_ms_level_by_run.png"), p1, width = 14, height = 6, dpi = 150)
cat("Saved: fill_time_ms_level_by_run.png\n")

# ============================================================
# Visualization 2: Fill Time CV within Groups (QC)
# ============================================================
cat("\n=== Generating Fill Time CV by Group ===\n")

# Calculate CV within each group for MS2 (more variable)
ms2_data <- fill_times[Ms.Level == 2]
ms2_run_summary <- ms2_data[, .(mean_fill = mean(Fill.Time)), by = .(Run, Group, Condition, Gradient)]

group_cv <- ms2_run_summary[, .(
  mean_fill = mean(mean_fill),
  sd_fill = sd(mean_fill),
  cv = sd(mean_fill) / mean(mean_fill) * 100
), by = .(Group, Condition, Gradient)]

p2 <- ggplot(group_cv, aes(x = Group, y = cv, fill = Condition)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "MS2 Fill Time Variability (CV%) by Group",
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

ggsave(file.path(output_dir, "fill_time_cv_by_group.png"), p2, width = 10, height = 6, dpi = 150)
cat("Saved: fill_time_cv_by_group.png\n")

# ============================================================
# Visualization 3: Fill Time Trend Across Gradient by Group
# ============================================================
cat("\n=== Generating Fill Time Trend by Group ===\n")

# Bin RT and calculate fill time statistics per group
fill_times[, RT_bin := round(RT.Start)]
ms2_data[, RT_bin := round(RT.Start)]

fill_trend <- fill_times[Ms.Level == 2, .(
  mean_fill = mean(Fill.Time),
  q25 = quantile(Fill.Time, 0.25),
  q75 = quantile(Fill.Time, 0.75)
), by = .(Group, Condition, Gradient, RT_bin)]

p3 <- ggplot(fill_trend, aes(x = RT_bin, y = mean_fill, color = Condition)) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = Condition), alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "MS2 Fill Time Trend Across Gradient by Group",
    subtitle = "Line = mean, ribbon = IQR | Compare ion sampling efficiency",
    x = "Retention Time (min)",
    y = "Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_trend_by_group.png"), p3, width = 14, height = 6, dpi = 150)
cat("Saved: fill_time_trend_by_group.png\n")

# ============================================================
# Visualization 4: Window Fill Time Heatmap by Group
# ============================================================
cat("\n=== Generating Window Fill Time Heatmap ===\n")

# Aggregate by window and group
ms2_data[, Window_mid := (Window.Lower + Window.Upper) / 2]

window_group_summary <- ms2_data[, .(
  mean_fill = mean(Fill.Time)
), by = .(Group, Condition, Gradient, Window_mid)]

p4 <- ggplot(window_group_summary, aes(x = Window_mid, y = Group, fill = mean_fill)) +
  geom_tile() +
  scale_fill_viridis(
    name = "Mean Fill\nTime (ms)",
    option = "plasma"
  ) +
  labs(
    title = "MS2 Fill Time by Window and Group",
    subtitle = "Identify windows with different ion sampling efficiency",
    x = "Window Center (m/z)",
    y = "Group"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "fill_time_window_heatmap.png"), p4, width = 14, height = 6, dpi = 150)
cat("Saved: fill_time_window_heatmap.png\n")

# ============================================================
# Visualization 5: Fill Time Matrix (RT x Window) by Group
# ============================================================
cat("\n=== Generating Fill Time Matrix by Group ===\n")

# Aggregate by RT bin and window per group
rt_window_group <- ms2_data[, .(
  mean_fill = mean(Fill.Time)
), by = .(Condition, Gradient, RT_bin, Window_mid)]

p5 <- ggplot(rt_window_group, aes(x = RT_bin, y = Window_mid, fill = mean_fill)) +
  geom_tile() +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_viridis(
    name = "Fill Time\n(ms)",
    option = "plasma"
  ) +
  labs(
    title = "MS2 Fill Time Matrix by Group",
    subtitle = "RT x m/z ion sampling pattern comparison",
    x = "Retention Time (min)",
    y = "Window Center (m/z)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "fill_time_matrix_by_group.png"), p5, width = 14, height = 10, dpi = 150)
cat("Saved: fill_time_matrix_by_group.png\n")

# ============================================================
# Visualization 6: Fill Time Distribution Comparison
# ============================================================
cat("\n=== Generating Fill Time Distribution Comparison ===\n")

p6 <- ggplot(fill_times[Ms.Level == 2], aes(x = Fill.Time, fill = Condition)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "MS2 Fill Time Distribution by Group",
    subtitle = "Compare ion accumulation time profiles between conditions",
    x = "Fill Time (ms)",
    y = "Density"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  ) +
  coord_cartesian(xlim = c(0, quantile(fill_times[Ms.Level == 2]$Fill.Time, 0.99)))

ggsave(file.path(output_dir, "fill_time_distribution_by_group.png"), p6, width = 12, height = 5, dpi = 150)
cat("Saved: fill_time_distribution_by_group.png\n")

# ============================================================
# Summary Statistics
# ============================================================
cat("\n=== QC Summary ===\n")
cat("MS2 Fill Time summary by group:\n")
print(ms2_run_summary[, .(
  mean = mean(mean_fill),
  sd = sd(mean_fill),
  cv = sd(mean_fill)/mean(mean_fill)*100
), by = Group][order(Group)])

cat("\n=== Complete ===\n")
cat("Generated 6 group-aware fill time visualizations.\n")
