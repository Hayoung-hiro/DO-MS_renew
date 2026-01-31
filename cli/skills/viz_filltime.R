# ============================================================
# Fill Time Visualization Skill
# Purpose: Ion sampling QC visualizations
# Key insight: Fill time at maxIT = ion-starved region
# ============================================================

source("C:/Rwd/DO-MS-2.1.0/cli/skills/viz_common.R")
library(hexbin)

run_filltime_visualizations <- function() {
  config <- get_config()
  input_file <- file.path(config$input_dir, "fill_times.tsv")
  output_dir <- config$output_dir

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cat("=== Fill Time Visualization Agent ===\n")
  cat("Loading fill_times data...\n")
  fill_times <- fread(input_file)
  cat(sprintf("Loaded %d rows, %d runs\n", nrow(fill_times), length(unique(fill_times$Run))))

  # Assign groups
  fill_times <- assign_groups_vectorized(fill_times, "Run")

  # Add derived columns
  fill_times[, RT_bin := round(RT.Start)]
  fill_times[, Window_width := Window.Upper - Window.Lower]
  fill_times[, Window_mid := (Window.Lower + Window.Upper) / 2]

  # Determine maxIT from data
  maxIT <- max(fill_times$Fill.Time)
  cat(sprintf("Detected maxIT: %.1f ms\n", maxIT))

  # Separate MS2 data
  ms2_data <- fill_times[Ms.Level == 2]
  ms2_data[, is_at_maxIT := Fill.Time >= (maxIT * 0.99)]  # 99% of maxIT

  results <- list()

  # ----------------------------------------------------------
  # Plot 1: Window Width Distribution
  # ----------------------------------------------------------
  cat("\n[1/5] Window Width Distribution\n")
  unique_windows <- ms2_data[, .(Window_width = unique(Window_width)[1]),
                              by = .(Condition, Gradient, Window.Lower, Window.Upper)]

  p1 <- ggplot(unique_windows, aes(x = Window_width, fill = Condition)) +
    geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "DIA Window Width Distribution",
      subtitle = "Control: fixed 16 m/z | Test: variable 7-75 m/z (precursor density optimized)",
      x = "Window Width (m/z)", y = "Number of Unique Windows"
    ) +
    theme_doms()

  results$window_width <- save_plot(p1, "fill_time_window_width_dist.png", output_dir, 12, 5)

  # ----------------------------------------------------------
  # Plot 2: Fill Time vs Window Width (Test only)
  # ----------------------------------------------------------
  cat("[2/5] Fill Time vs Window Width\n")
  test_window_fill <- ms2_data[Condition == "Test", .(
    mean_fill = mean(Fill.Time),
    pct_maxIT = sum(is_at_maxIT) / .N * 100,
    n_scans = .N
  ), by = .(Gradient, Window_width)]

  p2 <- ggplot(test_window_fill, aes(x = Window_width, y = mean_fill)) +
    geom_point(aes(size = n_scans, color = pct_maxIT), alpha = 0.7) +
    geom_smooth(method = "loess", se = TRUE, color = "black", linewidth = 0.8) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_size_continuous(name = "# Scans", range = c(1, 6)) +
    scale_color_viridis(name = "% at maxIT", option = "plasma") +
    labs(
      title = "Fill Time vs Window Width (Variable Window - Test)",
      subtitle = "Narrower windows may require longer fill times",
      x = "Window Width (m/z)", y = "Mean Fill Time (ms)"
    ) +
    theme_doms() +
    theme(legend.position = "right")

  results$fill_vs_width <- save_plot(p2, "fill_time_vs_window_width.png", output_dir, 14, 5)

  # ----------------------------------------------------------
  # Plot 3: Ion-Starved Regions (at maxIT)
  # ----------------------------------------------------------
  cat("[3/5] Ion-Starved Region Analysis\n")
  ion_starved_by_rt <- ms2_data[, .(
    total_scans = .N,
    maxIT_scans = sum(is_at_maxIT),
    pct_maxIT = sum(is_at_maxIT) / .N * 100
  ), by = .(Condition, Gradient, RT_bin)]

  p3 <- ggplot(ion_starved_by_rt, aes(x = RT_bin, y = pct_maxIT, color = Condition)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_color_manual(values = condition_colors) +
    labs(
      title = "Ion-Starved Scans Across Gradient",
      subtitle = sprintf("Percentage of MS2 scans at maxIT (%.0f ms) = ion accumulation limit reached", maxIT),
      x = "Retention Time (min)", y = "% Scans at maxIT"
    ) +
    theme_doms()

  results$ion_starved <- save_plot(p3, "fill_time_ion_starved_by_rt.png", output_dir, 14, 5)

  # ----------------------------------------------------------
  # Plot 4: MS1 vs MS2 Fill Time
  # ----------------------------------------------------------
  cat("[4/5] MS1 vs MS2 Fill Time\n")
  ms_level_summary <- fill_times[, .(
    mean_fill = mean(Fill.Time),
    pct_maxIT = sum(Fill.Time >= (maxIT * 0.99)) / .N * 100
  ), by = .(Run_short, Group, Condition, Gradient, Ms.Level)]

  ms_level_summary[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, as.numeric(gsub(".*_R", "", Run_short)))]))]

  p4 <- ggplot(ms_level_summary, aes(x = Run_short, y = mean_fill, fill = factor(Ms.Level))) +
    geom_bar(stat = "identity", position = "dodge") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = gradient_labeller) +
    scale_fill_manual(values = ms_level_colors, labels = c("1" = "MS1", "2" = "MS2"), name = "MS Level") +
    labs(
      title = "Mean Fill Time by Run: MS1 vs MS2",
      subtitle = "MS1 typically has shorter fill time (more abundant ions)",
      x = "Run", y = "Mean Fill Time (ms)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

  results$ms1_vs_ms2 <- save_plot(p4, "fill_time_ms1_vs_ms2.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 5: Fill Time Heatmap (RT x m/z)
  # ----------------------------------------------------------
  cat("[5/5] Fill Time Heatmap (RT x m/z)\n")
  ms2_data[, mz_bin := round(Window_mid / 25) * 25]  # 25 m/z bins for better resolution

  heatmap_data <- ms2_data[, .(
    mean_fill = mean(Fill.Time),
    pct_maxIT = sum(is_at_maxIT) / .N * 100
  ), by = .(Condition, Gradient, RT_bin, mz_bin)]

  p5 <- ggplot(heatmap_data, aes(x = RT_bin, y = mz_bin, fill = mean_fill)) +
    geom_tile() +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_viridis(name = "Mean Fill\nTime (ms)", option = "plasma") +
    labs(
      title = "MS2 Fill Time Heatmap (RT x m/z)",
      subtitle = "Higher fill time = lower ion abundance in that region",
      x = "Retention Time (min)", y = "m/z"
    ) +
    theme_doms() +
    theme(legend.position = "right")

  results$heatmap <- save_plot(p5, "fill_time_heatmap_rt_mz.png", output_dir, 14, 8)

  # Summary
  cat("\n=== Fill Time QC Summary ===\n")
  summary_stats <- ms2_data[, .(
    mean_fill = mean(Fill.Time),
    pct_at_maxIT = round(sum(is_at_maxIT) / .N * 100, 2)
  ), by = .(Condition, Gradient)]
  print(summary_stats[order(Condition, Gradient)])

  cat("\n=== Fill Time Visualization Complete ===\n")
  cat(sprintf("Generated %d visualizations\n", length(results)))

  return(results)
}

# Run if executed directly
if (!interactive()) {
  run_filltime_visualizations()
}
