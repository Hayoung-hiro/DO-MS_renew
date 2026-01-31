# Fill Time Analysis with Group Comparison - v2
# Purpose: QC-focused ion sampling analysis
# Key insight: High fill time = ion-starved region
# Note: Control uses fixed window (38 windows, 16 m/z each)
#       Test uses variable window (optimized for precursor density)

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
# Load Data
# ============================================================
cat("Loading fill_times data...\n")
fill_times <- fread(input_file)
cat(sprintf("Loaded %d rows from %d runs\n", nrow(fill_times), length(unique(fill_times$Run))))

# ============================================================
# Assign Groups (vectorized)
# ============================================================
cat("Assigning groups...\n")

unique_runs <- unique(fill_times$Run)
run_mapping <- data.table(Run = unique_runs)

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

fill_times <- merge(fill_times, run_mapping, by = "Run", all.x = TRUE)
fill_times[, Group := factor(Group, levels = c(
  "Control_30min", "Control_60min", "Control_90min",
  "Test_30min", "Test_60min", "Test_90min"
))]
fill_times[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

# Add derived columns
fill_times[, RT_bin := round(RT.Start)]
fill_times[, Window_width := Window.Upper - Window.Lower]
fill_times[, Window_mid := (Window.Lower + Window.Upper) / 2]

# Separate MS2 data
ms2_data <- fill_times[Ms.Level == 2]

cat("Group assignment complete.\n")

# ============================================================
# Determine max fill time threshold
# ============================================================
max_fill_threshold <- 60  # Consider >60ms as "ion-starved"
cat(sprintf("Using %.0f ms as ion-starved threshold\n", max_fill_threshold))

# ============================================================
# Visualization 1: Window Scheme Comparison
# ============================================================
cat("\n=== Generating Window Scheme Comparison ===\n")

# Get unique windows per condition
window_schemes <- ms2_data[, .(
  n_unique_windows = length(unique(paste(Window.Lower, Window.Upper))),
  min_width = min(Window_width),
  max_width = max(Window_width),
  median_width = median(Window_width),
  mean_width = mean(Window_width)
), by = .(Condition, Gradient)]

# Windows per cycle (approximate - count per RT bin)
windows_per_cycle <- ms2_data[, .(
  windows_in_cycle = length(unique(paste(Window.Lower, Window.Upper)))
), by = .(Run, Condition, Gradient, RT_bin)]

cycle_summary <- windows_per_cycle[, .(
  mean_windows = mean(windows_in_cycle),
  median_windows = median(windows_in_cycle),
  max_windows = max(windows_in_cycle)
), by = .(Condition, Gradient)]

p1 <- ggplot(windows_per_cycle, aes(x = windows_in_cycle, fill = Condition)) +
  geom_histogram(bins = 30, alpha = 0.7, position = "identity") +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "DIA Window Scheme: Fixed (Control) vs Variable (Test)",
    subtitle = "Number of MS2 windows per cycle | Control: 38 fixed | Test: variable by precursor density",
    x = "Windows per Cycle",
    y = "Count (RT bins)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_window_scheme.png"), p1, width = 12, height = 5, dpi = 150)
cat("Saved: fill_time_window_scheme.png\n")

# ============================================================
# Visualization 2: Window Width Distribution
# ============================================================
cat("\n=== Generating Window Width Distribution ===\n")

# Get unique windows with their widths
unique_windows <- ms2_data[, .(
  Window_width = unique(Window_width)[1]
), by = .(Condition, Gradient, Window.Lower, Window.Upper)]

p2 <- ggplot(unique_windows, aes(x = Window_width, fill = Condition)) +
  geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Window Width Distribution",
    subtitle = "Control: fixed 16 m/z | Test: variable 7-75 m/z (optimized for precursor density)",
    x = "Window Width (m/z)",
    y = "Number of Unique Windows"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_window_width_dist.png"), p2, width = 12, height = 5, dpi = 150)
cat("Saved: fill_time_window_width_dist.png\n")

# ============================================================
# Visualization 3: Fill Time vs Window Width (Test only - variable windows)
# ============================================================
cat("\n=== Generating Fill Time vs Window Width ===\n")

# For Test condition only (variable windows)
test_window_fill <- ms2_data[Condition == "Test", .(
  mean_fill = mean(Fill.Time),
  median_fill = median(Fill.Time),
  n_scans = .N
), by = .(Gradient, Window_width)]

p3 <- ggplot(test_window_fill, aes(x = Window_width, y = mean_fill)) +
  geom_point(aes(size = n_scans), alpha = 0.6, color = "#E41A1C") +
  geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.8) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_size_continuous(name = "# Scans", range = c(1, 6)) +
  labs(
    title = "Fill Time vs Window Width (Variable Window - Test)",
    subtitle = "Narrower windows may have longer fill times due to fewer ions",
    x = "Window Width (m/z)",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "fill_time_vs_window_width.png"), p3, width = 14, height = 5, dpi = 150)
cat("Saved: fill_time_vs_window_width.png\n")

# ============================================================
# Visualization 4: Ion-Starved Regions (High Fill Time)
# ============================================================
cat("\n=== Generating Ion-Starved Region Analysis ===\n")

# Calculate percentage of high fill time scans per RT x m/z region
ms2_data[, is_ion_starved := Fill.Time >= max_fill_threshold]

ion_starved_by_region <- ms2_data[, .(
  total_scans = .N,
  starved_scans = sum(is_ion_starved),
  pct_starved = sum(is_ion_starved) / .N * 100,
  mean_fill = mean(Fill.Time)
), by = .(Condition, Gradient, RT_bin)]

p4 <- ggplot(ion_starved_by_region, aes(x = RT_bin, y = pct_starved, color = Condition)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Ion-Starved Scans Across Gradient",
    subtitle = sprintf("Percentage of MS2 scans with fill time >= %d ms", max_fill_threshold),
    x = "Retention Time (min)",
    y = "% Ion-Starved Scans"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_ion_starved_by_rt.png"), p4, width = 14, height = 5, dpi = 150)
cat("Saved: fill_time_ion_starved_by_rt.png\n")

# ============================================================
# Visualization 5: Fill Time by m/z Region
# ============================================================
cat("\n=== Generating Fill Time by m/z Region ===\n")

# Bin by m/z (using window midpoint)
ms2_data[, mz_bin := round(Window_mid / 50) * 50]  # 50 m/z bins

fill_by_mz <- ms2_data[, .(
  mean_fill = mean(Fill.Time),
  pct_starved = sum(is_ion_starved) / .N * 100
), by = .(Condition, Gradient, mz_bin)]

p5 <- ggplot(fill_by_mz, aes(x = mz_bin, y = mean_fill, color = Condition)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Mean Fill Time by m/z Region",
    subtitle = "Higher fill time = lower ion abundance in that m/z range",
    x = "m/z (binned)",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_by_mz_region.png"), p5, width = 14, height = 5, dpi = 150)
cat("Saved: fill_time_by_mz_region.png\n")

# ============================================================
# Visualization 6: MS1 vs MS2 Fill Time Comparison
# ============================================================
cat("\n=== Generating MS1 vs MS2 Fill Time ===\n")

ms_level_summary <- fill_times[, .(
  mean_fill = mean(Fill.Time),
  median_fill = median(Fill.Time),
  pct_high = sum(Fill.Time >= max_fill_threshold) / .N * 100
), by = .(Run_short, Group, Condition, Gradient, Ms.Level)]

ms_level_summary[, Run_short := factor(Run_short,
  levels = unique(Run_short[order(Condition, Gradient, as.numeric(gsub(".*_R", "", Run_short)))]))]

p6 <- ggplot(ms_level_summary, aes(x = Run_short, y = mean_fill, fill = factor(Ms.Level))) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("1" = "#E41A1C", "2" = "#377EB8"),
                    labels = c("1" = "MS1", "2" = "MS2"),
                    name = "MS Level") +
  labs(
    title = "Mean Fill Time by Run: MS1 vs MS2",
    subtitle = "MS1 typically has lower fill time (more abundant ions)",
    x = "Run",
    y = "Mean Fill Time (ms)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "fill_time_ms1_vs_ms2.png"), p6, width = 14, height = 6, dpi = 150)
cat("Saved: fill_time_ms1_vs_ms2.png\n")

# ============================================================
# Visualization 7: Fill Time Heatmap (RT x m/z) - Separate by Condition
# ============================================================
cat("\n=== Generating Fill Time Heatmap ===\n")

# Aggregate by RT bin and m/z bin
heatmap_data <- ms2_data[, .(
  mean_fill = mean(Fill.Time)
), by = .(Condition, Gradient, RT_bin, mz_bin)]

p7 <- ggplot(heatmap_data, aes(x = RT_bin, y = mz_bin, fill = mean_fill)) +
  geom_tile() +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_viridis(
    name = "Mean Fill\nTime (ms)",
    option = "plasma"
  ) +
  labs(
    title = "MS2 Fill Time Heatmap (RT x m/z)",
    subtitle = "Higher fill time regions indicate lower ion abundance",
    x = "Retention Time (min)",
    y = "m/z (binned)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "fill_time_heatmap_rt_mz.png"), p7, width = 14, height = 8, dpi = 150)
cat("Saved: fill_time_heatmap_rt_mz.png\n")

# ============================================================
# Summary Statistics
# ============================================================
cat("\n=== QC Summary ===\n")

cat("Window Scheme Summary:\n")
print(window_schemes)

cat("\nWindows per Cycle Summary:\n")
print(cycle_summary)

cat("\nIon-Starved Scan Summary (fill time >= 60ms):\n")
starved_summary <- ms2_data[, .(
  total_scans = .N,
  starved_scans = sum(is_ion_starved),
  pct_starved = round(sum(is_ion_starved) / .N * 100, 3)
), by = .(Condition, Gradient)]
print(starved_summary[order(Condition, Gradient)])

cat("\n=== Complete ===\n")
cat("Generated 7 QC-focused fill time visualizations.\n")
