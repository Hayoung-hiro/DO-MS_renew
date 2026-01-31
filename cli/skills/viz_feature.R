# ============================================================
# Feature Visualization Skill
# Purpose: MS1 feature detection QC visualizations
# ============================================================

source("C:/Rwd/DO-MS-2.1.0/cli/skills/viz_common.R")
library(hexbin)

run_feature_visualizations <- function() {
  config <- get_config()
  input_file <- file.path(config$input_dir, "features.tsv")
  output_dir <- config$output_dir

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cat("=== Feature Visualization Agent ===\n")
  cat("Loading features data...\n")
  features <- fread(input_file)
  cat(sprintf("Loaded %d features from %d runs\n", nrow(features), length(unique(features$Run))))

  # Assign groups
  features <- assign_groups_vectorized(features, "Run")

  results <- list()

  # ----------------------------------------------------------
  # Plot 1: Feature Count by Group
  # ----------------------------------------------------------
  cat("\n[1/6] Feature Count by Group\n")
  run_counts <- features[, .(n_features = .N),
                          by = .(Run, Run_short, Condition, Gradient, Replicate, Group)]

  p1 <- ggplot(run_counts, aes(x = Replicate, y = n_features, fill = Condition)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.7) +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    scale_y_continuous(labels = scales::comma) +
    labs(
      title = "Feature Count by Replicate and Group",
      subtitle = "Compare feature detection depth across conditions",
      x = "Replicate", y = "Number of Features"
    ) +
    theme_doms()

  results$count_by_group <- save_plot(p1, "feature_count_by_group.png", output_dir, 12, 8)

  # ----------------------------------------------------------
  # Plot 2: Feature Count CV (QC)
  # ----------------------------------------------------------
  cat("[2/6] Feature Count CV\n")
  group_cv <- run_counts[, .(
    mean_count = mean(n_features),
    cv = sd(n_features) / mean(n_features) * 100
  ), by = .(Group, Condition, Gradient)]

  p2 <- ggplot(group_cv, aes(x = Group, y = cv, fill = Condition)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Feature Count Variability (CV%) by Group",
      subtitle = "Lower CV = better reproducibility | Red line = 10% threshold",
      x = "Group", y = "Coefficient of Variation (%)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

  results$count_cv <- save_plot(p2, "feature_count_cv.png", output_dir, 10, 6)

  # ----------------------------------------------------------
  # Plot 3: Feature Density (RT x m/z)
  # ----------------------------------------------------------
  cat("[3/6] Feature Density by Group\n")
  p3 <- ggplot(features, aes(x = rtApex, y = mz)) +
    geom_hex(bins = 60) +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_viridis(name = "Feature\nCount", option = "plasma", trans = "log10") +
    labs(
      title = "Feature Density Distribution by Group",
      subtitle = "RT x m/z feature detection pattern",
      x = "Retention Time (min)", y = "m/z"
    ) +
    theme_doms() +
    theme(legend.position = "right")

  results$density <- save_plot(p3, "feature_density_by_group.png", output_dir, 14, 8)

  # ----------------------------------------------------------
  # Plot 4: FWHM by Group (Chromatography QC)
  # ----------------------------------------------------------
  cat("[4/6] FWHM Analysis\n")
  features[, RT_bin := round(rtApex)]

  fwhm_by_group <- features[!is.na(fwhm), .(
    fwhm_median = median(fwhm),
    fwhm_q25 = quantile(fwhm, 0.25),
    fwhm_q75 = quantile(fwhm, 0.75)
  ), by = .(Condition, Gradient, RT_bin)]

  p4 <- ggplot(fwhm_by_group, aes(x = RT_bin, y = fwhm_median, color = Condition)) +
    geom_ribbon(aes(ymin = fwhm_q25, ymax = fwhm_q75, fill = Condition), alpha = 0.2, color = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_color_manual(values = condition_colors) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Peak Width (FWHM) Across Gradient by Group",
      subtitle = "Line = median, ribbon = IQR | Chromatography consistency check",
      x = "Retention Time (min)", y = "FWHM (min)"
    ) +
    theme_doms() +
    coord_cartesian(ylim = c(0, quantile(fwhm_by_group$fwhm_q75, 0.95, na.rm = TRUE)))

  results$fwhm <- save_plot(p4, "feature_fwhm_by_group.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 5: Intensity Distribution
  # ----------------------------------------------------------
  cat("[5/6] Intensity Distribution\n")
  p5 <- ggplot(features, aes(x = log10(intensitySum), fill = Condition)) +
    geom_density(alpha = 0.5) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Feature Intensity Distribution by Group",
      subtitle = "Compare intensity profiles between conditions",
      x = expression(log[10](Intensity)), y = "Density"
    ) +
    theme_doms()

  results$intensity <- save_plot(p5, "feature_intensity_by_group.png", output_dir, 12, 5)

  # ----------------------------------------------------------
  # Plot 6: Isotope Pattern QC (Averagine Correlation)
  # ----------------------------------------------------------
  cat("[6/6] Isotope Pattern QC\n")
  avg_corr_summary <- features[, .(
    pct_high_quality = sum(averagineCorr > 0.9, na.rm = TRUE) / .N * 100
  ), by = .(Run_short, Group, Condition, Gradient, Replicate)]

  avg_corr_summary[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

  p6 <- ggplot(avg_corr_summary, aes(x = Run_short, y = pct_high_quality, fill = Condition)) +
    geom_bar(stat = "identity") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "High-Quality Isotope Pattern Features (Averagine Corr > 0.9)",
      subtitle = "Percentage of features with excellent isotope pattern matching",
      x = "Run", y = "% High Quality Features"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  results$isotope_qc <- save_plot(p6, "feature_isotope_qc.png", output_dir, 14, 6)

  # Summary
  cat("\n=== Feature QC Summary ===\n")
  print(run_counts[, .(
    mean = round(mean(n_features)),
    cv = round(sd(n_features)/mean(n_features)*100, 1)
  ), by = Group][order(Group)])

  cat("\n=== Feature Visualization Complete ===\n")
  cat(sprintf("Generated %d visualizations\n", length(results)))

  return(results)
}

# Run if executed directly
if (!interactive()) {
  run_feature_visualizations()
}
