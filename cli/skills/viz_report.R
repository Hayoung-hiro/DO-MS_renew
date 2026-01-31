# ============================================================
# Report Quality Visualization Skill
# Purpose: DIA-NN identification quality QC visualizations
# ============================================================

source("C:/Rwd/DO-MS-2.1.0/cli/skills/viz_common.R")
library(hexbin)

run_report_visualizations <- function() {
  config <- get_config()
  input_file <- file.path(config$input_dir, "report.tsv")
  output_dir <- config$output_dir

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cat("=== Report Quality Visualization Agent ===\n")
  cat("Loading report data...\n")

  cols_to_read <- c("Run", "PEP", "Q.Value", "Global.Q.Value", "Protein.Q.Value",
                    "Precursor.Charge", "RT", "Predicted.RT", "Spectrum.Similarity",
                    "Ms1.Area", "Precursor.Quantity", "Proteotypic",
                    "Protein.Group", "Stripped.Sequence", "Precursor.Id")

  report <- fread(input_file, select = cols_to_read)
  cat(sprintf("Loaded %d rows from %d runs\n", nrow(report), length(unique(report$Run))))

  # Assign groups
  report <- assign_groups_vectorized(report, "Run")

  results <- list()

  # ----------------------------------------------------------
  # Plot 1: Precursor ID Count by Group
  # ----------------------------------------------------------
  cat("\n[1/7] Precursor ID Count by Group\n")
  run_counts <- report[, .(
    n_precursors = .N,
    n_proteins = length(unique(Protein.Group)),
    n_peptides = length(unique(Stripped.Sequence))
  ), by = .(Run, Run_short, Condition, Gradient, Replicate, Group)]

  p1 <- ggplot(run_counts, aes(x = Replicate, y = n_precursors, fill = Condition)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.7) +
    facet_grid(Condition ~ Gradient, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    scale_y_continuous(labels = scales::comma) +
    labs(
      title = "Precursor Identifications by Replicate and Group",
      subtitle = "Compare identification depth across conditions",
      x = "Replicate", y = "Number of Precursor IDs"
    ) +
    theme_doms()

  results$id_count <- save_plot(p1, "report_id_count_by_group.png", output_dir, 12, 8)

  # ----------------------------------------------------------
  # Plot 2: ID Count CV
  # ----------------------------------------------------------
  cat("[2/7] ID Count CV\n")
  group_cv <- run_counts[, .(
    mean_count = mean(n_precursors),
    cv = sd(n_precursors) / mean(n_precursors) * 100
  ), by = .(Group, Condition, Gradient)]

  p2 <- ggplot(group_cv, aes(x = Group, y = cv, fill = Condition)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
    geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Precursor ID Count Variability (CV%) by Group",
      subtitle = "Lower CV = better reproducibility | Red line = 10% threshold",
      x = "Group", y = "Coefficient of Variation (%)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

  results$id_cv <- save_plot(p2, "report_id_cv_by_group.png", output_dir, 10, 6)

  # ----------------------------------------------------------
  # Plot 3: Cumulative IDs vs PEP
  # ----------------------------------------------------------
  cat("[3/7] Cumulative ID Curve\n")
  pep_thresholds <- 10^seq(-6, 0, length.out = 50)

  cumulative_ids <- report[, {
    pep_sorted <- sort(PEP)
    data.table(
      pep_thresh = pep_thresholds,
      n_ids = sapply(pep_thresholds, function(p) sum(pep_sorted <= p))
    )
  }, by = .(Group, Condition, Gradient)]

  cumulative_group <- cumulative_ids[, .(
    mean_ids = mean(n_ids),
    sd_ids = sd(n_ids)
  ), by = .(Condition, Gradient, pep_thresh)]

  p3 <- ggplot(cumulative_group, aes(x = pep_thresh, y = mean_ids, color = Condition)) +
    geom_ribbon(aes(ymin = mean_ids - sd_ids, ymax = mean_ids + sd_ids, fill = Condition),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 1) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_x_log10(breaks = c(1e-5, 1e-3, 0.01, 0.1),
                  labels = scales::trans_format("log10", scales::math_format(10^.x))) +
    scale_color_manual(values = condition_colors) +
    scale_fill_manual(values = condition_colors) +
    scale_y_continuous(labels = scales::comma) +
    coord_flip() +
    labs(
      title = "Cumulative Precursor IDs vs PEP Threshold",
      subtitle = "Line = mean, ribbon = ±SD across replicates",
      x = "PEP Threshold", y = "Number of Precursors"
    ) +
    theme_doms()

  results$cumulative_pep <- save_plot(p3, "report_cumulative_pep_by_group.png", output_dir, 14, 8)

  # ----------------------------------------------------------
  # Plot 4: PEP Distribution
  # ----------------------------------------------------------
  cat("[4/7] PEP Distribution\n")
  p4 <- ggplot(report[PEP > 0], aes(x = log10(PEP), fill = Condition)) +
    geom_density(alpha = 0.5) +
    geom_vline(xintercept = log10(0.01), color = "red", linetype = "dashed") +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "PEP Distribution by Group",
      subtitle = "Red line = PEP 0.01 threshold | Left shift = better quality",
      x = expression(log[10](PEP)), y = "Density"
    ) +
    theme_doms()

  results$pep_dist <- save_plot(p4, "report_pep_distribution_by_group.png", output_dir, 12, 5)

  # ----------------------------------------------------------
  # Plot 5: RT Prediction Accuracy
  # ----------------------------------------------------------
  cat("[5/7] RT Prediction Accuracy\n")
  report[, RT_error := abs(RT - Predicted.RT)]

  rt_summary <- report[!is.na(RT_error), .(
    median_error = median(RT_error)
  ), by = .(Run_short, Group, Condition, Gradient, Replicate)]

  rt_summary[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

  p5 <- ggplot(rt_summary, aes(x = Run_short, y = median_error, fill = Condition)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "RT Prediction Accuracy by Run",
      subtitle = "Lower = better | Median absolute RT error (min)",
      x = "Run", y = "Median |RT - Predicted RT| (min)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  results$rt_accuracy <- save_plot(p5, "report_rt_accuracy_by_group.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 6: Spectrum Similarity
  # ----------------------------------------------------------
  cat("[6/7] Spectrum Similarity\n")
  sim_summary <- report[!is.na(Spectrum.Similarity), .(
    pct_high = sum(Spectrum.Similarity > 0.9) / .N * 100
  ), by = .(Run_short, Group, Condition, Gradient, Replicate)]

  sim_summary[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

  p6 <- ggplot(sim_summary, aes(x = Run_short, y = pct_high, fill = Condition)) +
    geom_bar(stat = "identity") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "High-Quality Spectrum Matches (Similarity > 0.9)",
      subtitle = "Percentage of identifications with excellent library matching",
      x = "Run", y = "% High Similarity IDs"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  results$spectrum_sim <- save_plot(p6, "report_spectrum_similarity_by_group.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 7: IDs by RT
  # ----------------------------------------------------------
  cat("[7/7] IDs by RT\n")
  report[, RT_bin := round(RT)]
  rt_ids_per_run <- report[, .N, by = .(Run, Group, Condition, Gradient, RT_bin)]
  rt_ids_avg <- rt_ids_per_run[, .(
    mean_ids = mean(N),
    sd_ids = sd(N)
  ), by = .(Condition, Gradient, RT_bin)]

  p7 <- ggplot(rt_ids_avg, aes(x = RT_bin, y = mean_ids, color = Condition)) +
    geom_ribbon(aes(ymin = pmax(0, mean_ids - sd_ids), ymax = mean_ids + sd_ids, fill = Condition),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~Gradient, ncol = 3, labeller = gradient_labeller) +
    scale_color_manual(values = condition_colors) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "Identification Distribution Across Gradient",
      subtitle = "Line = mean, ribbon = ±SD | Compare ID density patterns",
      x = "Retention Time (min)", y = "Precursor IDs per min"
    ) +
    theme_doms()

  results$ids_by_rt <- save_plot(p7, "report_ids_by_rt_by_group.png", output_dir, 14, 6)

  # Summary
  cat("\n=== Report QC Summary ===\n")
  print(run_counts[, .(
    mean_precursors = round(mean(n_precursors)),
    cv = round(sd(n_precursors)/mean(n_precursors)*100, 1),
    mean_proteins = round(mean(n_proteins))
  ), by = Group][order(Group)])

  cat("\n=== Report Visualization Complete ===\n")
  cat(sprintf("Generated %d visualizations\n", length(results)))

  return(results)
}

# Run if executed directly
if (!interactive()) {
  run_report_visualizations()
}
