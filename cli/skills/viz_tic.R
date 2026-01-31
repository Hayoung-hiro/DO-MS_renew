# ============================================================
# TIC Visualization Skill
# Purpose: TIC heatmap and QC visualizations
# ============================================================

source("C:/Rwd/DO-MS-2.1.0/cli/skills/viz_common.R")

run_tic_visualizations <- function() {
  config <- get_config()
  input_file <- file.path(config$input_dir, "tic.tsv")
  output_dir <- config$output_dir

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cat("=== TIC Visualization Agent ===\n")
  cat("Loading TIC data...\n")
  tic_data <- fread(input_file)
  cat(sprintf("Loaded %d rows, %d runs\n", nrow(tic_data), length(unique(tic_data$Raw.File))))

  # Assign groups
  tic_data <- assign_groups_vectorized(tic_data, "Raw.File")

  results <- list()

  # ----------------------------------------------------------
  # Plot 1: TIC Heatmap by Group
  # ----------------------------------------------------------
  cat("\n[1/4] TIC Heatmap by Group\n")
  p1 <- ggplot(tic_data, aes(x = RT, y = MZ, fill = log10(TIC))) +
    geom_tile() +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_viridis(name = expression(log[10](TIC)), option = "plasma") +
    labs(
      title = "TIC Heatmap by Experimental Group",
      subtitle = "Rows: Condition | Columns: Gradient Length",
      x = "Retention Time (min)", y = "m/z"
    ) +
    theme_doms() +
    theme(legend.key.width = unit(2, "cm"))

  results$tic_by_group <- save_plot(p1, "tic_by_group.png", output_dir, 14, 8)

  # ----------------------------------------------------------
  # Plot 2: Within-Group CV Heatmap
  # ----------------------------------------------------------
  cat("[2/4] Within-Group CV Heatmap\n")
  group_cv <- tic_data[, .(
    TIC_mean = mean(TIC),
    TIC_cv = sd(TIC) / mean(TIC) * 100
  ), by = .(Group, Condition, Gradient, RT, MZ)]

  p2 <- ggplot(group_cv, aes(x = RT, y = MZ, fill = TIC_cv)) +
    geom_tile() +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_viridis(name = "CV (%)", option = "inferno", limits = c(0, 50), oob = scales::squish) +
    labs(
      title = "Within-Group TIC Reproducibility (CV%)",
      subtitle = "Lower CV = better replicate agreement",
      x = "Retention Time (min)", y = "m/z"
    ) +
    theme_doms() +
    theme(legend.key.width = unit(2, "cm"))

  results$tic_cv_by_group <- save_plot(p2, "tic_cv_by_group.png", output_dir, 14, 8)

  # ----------------------------------------------------------
  # Plot 3: Outlier Detection
  # ----------------------------------------------------------
  cat("[3/4] Outlier Detection\n")
  tic_with_mean <- merge(tic_data, group_cv[, .(Group, RT, MZ, TIC_mean)], by = c("Group", "RT", "MZ"))
  tic_with_mean[, TIC_deviation := abs(TIC - TIC_mean) / TIC_mean * 100]

  run_deviation <- tic_with_mean[, .(
    mean_deviation = mean(TIC_deviation, na.rm = TRUE)
  ), by = .(Raw.File, Run_short, Group, Condition, Gradient, Replicate)]

  run_deviation[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

  p3 <- ggplot(run_deviation, aes(x = Run_short, y = mean_deviation, fill = Condition)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 20, linetype = "dashed", color = "red") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Run Deviation from Group Mean TIC",
      subtitle = "Higher values = potential outlier | Red line = 20% threshold",
      x = "Run", y = "Mean Absolute Deviation (%)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  results$tic_outlier <- save_plot(p3, "tic_outlier_detection.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 4: Condition Comparison (Fold Change)
  # ----------------------------------------------------------
  cat("[4/4] Condition Comparison\n")
  condition_avg <- tic_data[, .(TIC_mean = mean(TIC)), by = .(Condition, Gradient, RT, MZ)]
  condition_wide <- dcast(condition_avg, Gradient + RT + MZ ~ Condition, value.var = "TIC_mean")
  condition_wide[, log2FC := log2(Test / Control)]

  p4 <- ggplot(condition_wide, aes(x = RT, y = MZ, fill = log2FC)) +
    geom_tile() +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_fill_gradient2(
      name = expression(log[2](Test/Control)),
      low = "#377EB8", mid = "white", high = "#E41A1C",
      midpoint = 0, limits = c(-1, 1), oob = scales::squish
    ) +
    labs(
      title = "TIC Difference: Test vs Control",
      subtitle = "Blue = higher in Control | Red = higher in Test",
      x = "Retention Time (min)", y = "m/z"
    ) +
    theme_doms() +
    theme(legend.key.width = unit(2, "cm"))

  results$tic_condition_diff <- save_plot(p4, "tic_condition_diff.png", output_dir, 14, 6)

  cat("\n=== TIC Visualization Complete ===\n")
  cat(sprintf("Generated %d visualizations\n", length(results)))

  return(results)
}

# Run if executed directly
if (!interactive()) {
  run_tic_visualizations()
}
