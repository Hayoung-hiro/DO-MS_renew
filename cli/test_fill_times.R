# Fill Time Analysis Visualization Test
# Purpose: Analyze ion sampling efficiency across DIA windows
# Data: fill_times.tsv from variable_doms_1105

library(data.table)
library(ggplot2)
library(viridis)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/fill_times.tsv"
output_dir <- "C:/Rwd/DO-MS-2.1.0/cli/output"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Data
# ============================================================
cat("Loading fill_times data...\n")
fill_times <- fread(input_file)
cat(sprintf("Loaded %d rows\n", nrow(fill_times)))
cat(sprintf("Columns: %s\n", paste(names(fill_times), collapse=", ")))

# ============================================================
# Data Summary
# ============================================================
cat("\n=== Data Summary ===\n")
cat(sprintf("Unique runs: %d\n", length(unique(fill_times$Run))))
cat(sprintf("MS levels: %s\n", paste(unique(fill_times$Ms.Level), collapse=", ")))
cat(sprintf("RT range: %.2f - %.2f min\n", min(fill_times$RT.Start), max(fill_times$RT.Start)))
cat(sprintf("Fill time range: %.1f - %.1f ms\n", min(fill_times$Fill.Time), max(fill_times$Fill.Time)))

# Get unique windows
ms2_data <- fill_times[Ms.Level == 2]
cat(sprintf("Unique MS2 windows: %d\n", length(unique(paste(ms2_data$Window.Lower, ms2_data$Window.Upper)))))

# ============================================================
# Visualization 1: Fill Time Distribution by MS Level
# ============================================================
cat("\n=== Generating Fill Time Distribution ===\n")

p1 <- ggplot(fill_times, aes(x = Fill.Time, fill = factor(Ms.Level))) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity") +
  facet_wrap(~paste("MS Level", Ms.Level), scales = "free_y") +
  scale_fill_manual(values = c("1" = "#E41A1C", "2" = "#377EB8"), name = "MS Level") +
  labs(
    title = "Fill Time Distribution by MS Level",
    subtitle = "MS1 vs MS2 ion accumulation times",
    x = "Fill Time (ms)",
    y = "Count"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(output_dir, "fill_time_distribution.png"),
  plot = p1,
  width = 12, height = 5, dpi = 150
)
cat("Saved: fill_time_distribution.png\n")

# ============================================================
# Visualization 2: MS2 Fill Time Matrix (RT x Window)
# ============================================================
cat("\n=== Generating MS2 Fill Time Matrix ===\n")

# Aggregate MS2 data
ms2_agg <- ms2_data[, .(
  mean_fill = mean(Fill.Time),
  median_fill = median(Fill.Time),
  n = .N
), by = .(Run, Window.Lower, Window.Upper)]

ms2_agg[, Window_label := paste0(Window.Lower, "-", Window.Upper)]
ms2_agg[, Window_mid := (Window.Lower + Window.Upper) / 2]

# For first run only (matrix view)
first_run <- unique(ms2_agg$Run)[1]
plot_data <- ms2_agg[Run == first_run]

# Create RT bins
ms2_rt <- ms2_data[Run == first_run]
ms2_rt[, RT_bin := round(RT.Start)]
rt_window_agg <- ms2_rt[, .(mean_fill = mean(Fill.Time)),
                         by = .(RT_bin, Window.Lower, Window.Upper)]
rt_window_agg[, Window_mid := (Window.Lower + Window.Upper) / 2]

p2 <- ggplot(rt_window_agg, aes(x = RT_bin, y = Window_mid, fill = mean_fill)) +
  geom_tile() +
  scale_fill_viridis(
    name = "Fill Time\n(ms)",
    option = "plasma"
  ) +
  labs(
    title = "MS2 Fill Time Matrix",
    subtitle = paste("Run:", substr(first_run, nchar(first_run)-20, nchar(first_run))),
    x = "Retention Time (min)",
    y = "Window Center (m/z)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "fill_time_matrix.png"),
  plot = p2,
  width = 12, height = 8, dpi = 150
)
cat("Saved: fill_time_matrix.png\n")

# ============================================================
# Visualization 3: Fill Time by Window Width
# ============================================================
cat("\n=== Generating Fill Time by Window Width ===\n")

ms2_agg[, Window_width := Window.Upper - Window.Lower]

p3 <- ggplot(ms2_agg, aes(x = factor(round(Window_width, 1)), y = mean_fill)) +
  geom_boxplot(fill = "#377EB8", alpha = 0.7) +
  labs(
    title = "MS2 Fill Time by Window Width",
    subtitle = "Wider windows may have different sampling efficiency",
    x = "Window Width (m/z)",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  filename = file.path(output_dir, "fill_time_by_window_width.png"),
  plot = p3,
  width = 10, height = 6, dpi = 150
)
cat("Saved: fill_time_by_window_width.png\n")

# ============================================================
# Visualization 4: Fill Time Trend Across Gradient
# ============================================================
cat("\n=== Generating Fill Time Trend ===\n")

# Aggregate by RT bins
fill_times[, RT_bin := round(RT.Start)]
rt_trend <- fill_times[, .(
  mean_fill = mean(Fill.Time),
  median_fill = median(Fill.Time),
  q25 = quantile(Fill.Time, 0.25),
  q75 = quantile(Fill.Time, 0.75)
), by = .(Ms.Level, RT_bin)]

p4 <- ggplot(rt_trend, aes(x = RT_bin, y = mean_fill, color = factor(Ms.Level))) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = factor(Ms.Level)), alpha = 0.2, color = NA) +
  geom_line(size = 1) +
  scale_color_manual(values = c("1" = "#E41A1C", "2" = "#377EB8"), name = "MS Level") +
  scale_fill_manual(values = c("1" = "#E41A1C", "2" = "#377EB8"), name = "MS Level") +
  labs(
    title = "Fill Time Trend Across Gradient",
    subtitle = "Mean with IQR ribbon",
    x = "Retention Time (min)",
    y = "Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "bottom"
  )

ggsave(
  filename = file.path(output_dir, "fill_time_trend.png"),
  plot = p4,
  width = 12, height = 6, dpi = 150
)
cat("Saved: fill_time_trend.png\n")

# ============================================================
# Visualization 5: Run Comparison - Mean Fill Times
# ============================================================
cat("\n=== Generating Run Comparison ===\n")

run_summary <- fill_times[, .(
  ms1_mean = mean(Fill.Time[Ms.Level == 1]),
  ms2_mean = mean(Fill.Time[Ms.Level == 2]),
  ms1_median = median(Fill.Time[Ms.Level == 1]),
  ms2_median = median(Fill.Time[Ms.Level == 2])
), by = Run]

run_summary[, Run_short := gsub(".*_([0-9]+)$", "Run_\\1", Run)]

# Melt for plotting
run_melt <- melt(run_summary[, .(Run_short, ms1_mean, ms2_mean)],
                 id.vars = "Run_short",
                 variable.name = "MS_Level",
                 value.name = "Mean_Fill_Time")
run_melt[, MS_Level := ifelse(MS_Level == "ms1_mean", "MS1", "MS2")]

p5 <- ggplot(run_melt, aes(x = Run_short, y = Mean_Fill_Time, fill = MS_Level)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("MS1" = "#E41A1C", "MS2" = "#377EB8"), name = "MS Level") +
  labs(
    title = "Mean Fill Time by Run",
    x = "Run",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(
  filename = file.path(output_dir, "fill_time_run_comparison.png"),
  plot = p5,
  width = 14, height = 6, dpi = 150
)
cat("Saved: fill_time_run_comparison.png\n")

# ============================================================
# Visualization 6: Window-wise Fill Time Heatmap (All Runs)
# ============================================================
cat("\n=== Generating Window Fill Time Heatmap (All Runs) ===\n")

window_run_summary <- ms2_agg[, .(mean_fill = mean(mean_fill)), by = .(Run, Window_mid)]
window_run_summary[, Run_short := gsub(".*_([0-9]+)$", "\\1", Run)]

p6 <- ggplot(window_run_summary, aes(x = Window_mid, y = Run_short, fill = mean_fill)) +
  geom_tile() +
  scale_fill_viridis(
    name = "Mean Fill\nTime (ms)",
    option = "viridis"
  ) +
  labs(
    title = "MS2 Fill Time by Window and Run",
    subtitle = "Identify problematic windows across experiments",
    x = "Window Center (m/z)",
    y = "Run"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 6),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "fill_time_window_run_heatmap.png"),
  plot = p6,
  width = 14, height = 10, dpi = 150
)
cat("Saved: fill_time_window_run_heatmap.png\n")

cat("\n=== Complete ===\n")
cat("Generated 6 fill time visualizations for evaluation.\n")
