# ============================================================
# Advanced QC Visualization Skill
# Purpose: Additional QC metrics for run-level and replicate analysis
# ============================================================

source("C:/Rwd/DO-MS-2.1.0/cli/skills/viz_common.R")

run_advanced_qc_visualizations <- function() {
  config <- get_config()
  input_file <- file.path(config$input_dir, "report.tsv")
  output_dir <- config$output_dir

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  cat("=== Advanced QC Visualization Agent ===\n")
  cat("Loading report data...\n")

  cols_to_read <- c("Run", "Precursor.Id", "Stripped.Sequence", "Protein.Group",
                    "RT", "Predicted.RT", "Precursor.Quantity", "Ms1.Area",
                    "PEP", "Q.Value", "Precursor.Charge")

  report <- fread(input_file, select = cols_to_read)
  cat(sprintf("Loaded %d rows from %d runs\n", nrow(report), length(unique(report$Run))))

  # Assign groups
  report <- assign_groups_vectorized(report, "Run")

  results <- list()

  # ----------------------------------------------------------
  # Plot 1: Individual Run ID Profile (RT distribution)
  # ----------------------------------------------------------
  cat("\n[1/4] Individual Run ID Profile\n")

  report[, RT_bin := round(RT)]
  run_rt_profile <- report[, .N, by = .(Run, Run_short, Condition, Gradient, Replicate, RT_bin)]

  # Create individual run profiles - one line per run
  run_rt_profile[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, as.numeric(gsub(".*_R", "", Run_short)))]))]

  # Facet by Gradient, color by Run
  p1 <- ggplot(run_rt_profile, aes(x = RT_bin, y = N, color = Run_short, group = Run_short)) +
    geom_line(alpha = 0.7, linewidth = 0.6) +
    facet_wrap(~Gradient, ncol = 3, scales = "free", labeller = gradient_labeller) +
    scale_color_viridis_d(name = "Run", option = "turbo") +
    labs(
      title = "Individual Run ID Profile Across Gradient",
      subtitle = "Each line = one run | Identify runs with abnormal ID patterns",
      x = "Retention Time (min)",
      y = "Precursor IDs"
    ) +
    theme_doms() +
    theme(legend.position = "right", legend.text = element_text(size = 7))

  results$run_id_profile <- save_plot(p1, "qc_run_id_profile.png", output_dir, 16, 6)

  # ----------------------------------------------------------
  # Plot 2: Precursor Overlap Matrix (within group)
  # ----------------------------------------------------------
  cat("[2/4] Precursor Overlap Matrix\n")

  # Calculate overlap within each group
  # For each pair of runs in same group, calculate % shared precursors

  overlap_results <- list()

  for (grp in unique(report$Group)) {
    grp_data <- report[Group == grp]
    runs <- unique(grp_data$Run_short)

    if (length(runs) < 2) next

    # Get precursors per run
    precursors_by_run <- grp_data[, .(precursors = list(unique(Precursor.Id))), by = Run_short]

    for (i in 1:(length(runs) - 1)) {
      for (j in (i + 1):length(runs)) {
        run1 <- runs[i]
        run2 <- runs[j]

        prec1 <- precursors_by_run[Run_short == run1, precursors][[1]]
        prec2 <- precursors_by_run[Run_short == run2, precursors][[1]]

        shared <- length(intersect(prec1, prec2))
        union_count <- length(union(prec1, prec2))
        jaccard <- shared / union_count * 100

        overlap_results[[length(overlap_results) + 1]] <- data.table(
          Group = grp,
          Run1 = run1,
          Run2 = run2,
          Shared = shared,
          Jaccard = jaccard
        )
      }
    }
  }

  overlap_df <- rbindlist(overlap_results)

  # Make symmetric matrix for heatmap
  overlap_symmetric <- rbind(
    overlap_df[, .(Group, Run1, Run2, Jaccard)],
    overlap_df[, .(Group, Run1 = Run2, Run2 = Run1, Jaccard)]
  )

  # Add diagonal (100% self-overlap)
  all_runs <- unique(c(overlap_df$Run1, overlap_df$Run2))
  diag_data <- data.table(
    Group = report[match(all_runs, Run_short), Group],
    Run1 = all_runs,
    Run2 = all_runs,
    Jaccard = 100
  )
  overlap_full <- rbind(overlap_symmetric, diag_data)

  # Extract gradient from run name for faceting
  overlap_full[, Gradient := gsub("^[CT]", "", gsub("_R.*", "", Run1))]
  overlap_full[, Gradient := paste0(Gradient, "min")]
  overlap_full[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

  p2 <- ggplot(overlap_full, aes(x = Run1, y = Run2, fill = Jaccard)) +
    geom_tile() +
    geom_text(aes(label = sprintf("%.0f", Jaccard)), size = 2.5) +
    facet_wrap(~Gradient, scales = "free", labeller = gradient_labeller) +
    scale_fill_viridis(name = "Overlap %", option = "plasma", limits = c(50, 100)) +
    labs(
      title = "Precursor Overlap Between Replicates (Jaccard %)",
      subtitle = "Higher = better replicate consistency | Compare within gradient",
      x = "", y = ""
    ) +
    theme_doms() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      legend.position = "right"
    )

  results$precursor_overlap <- save_plot(p2, "qc_precursor_overlap.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 3: RT Deviation for Top Precursors
  # ----------------------------------------------------------
  cat("[3/4] RT Deviation Analysis\n")

  # Select top precursors (by frequency across runs)
  precursor_freq <- report[, .(n_runs = length(unique(Run))), by = Precursor.Id]
  top_precursors <- precursor_freq[n_runs >= 20][order(-n_runs)][1:min(500, .N), Precursor.Id]

  rt_subset <- report[Precursor.Id %in% top_precursors]

  # Calculate RT deviation from mean per precursor within each gradient
  rt_stats <- rt_subset[, .(
    mean_RT = mean(RT),
    sd_RT = sd(RT),
    n = .N
  ), by = .(Precursor.Id, Gradient)]

  # Merge back to get deviation per observation
  rt_subset <- merge(rt_subset, rt_stats[, .(Precursor.Id, Gradient, mean_RT)],
                     by = c("Precursor.Id", "Gradient"))
  rt_subset[, RT_deviation := RT - mean_RT]

  # Summarize deviation per run
  rt_deviation_summary <- rt_subset[, .(
    median_deviation = median(RT_deviation),
    mad_deviation = mad(RT_deviation),
    mean_abs_deviation = mean(abs(RT_deviation))
  ), by = .(Run_short, Condition, Gradient, Replicate)]

  rt_deviation_summary[, Run_short := factor(Run_short,
    levels = unique(Run_short[order(Condition, Gradient, as.numeric(gsub(".*_R", "", Run_short)))]))]

  p3 <- ggplot(rt_deviation_summary, aes(x = Run_short, y = mean_abs_deviation, fill = Condition)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
    facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = gradient_labeller) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = "RT Deviation from Mean (Top 500 Precursors)",
      subtitle = "Lower = better RT alignment | Red line = 0.5 min threshold",
      x = "Run",
      y = "Mean Absolute RT Deviation (min)"
    ) +
    theme_doms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  results$rt_deviation <- save_plot(p3, "qc_rt_deviation.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Plot 4: Intensity Correlation Between Replicates
  # ----------------------------------------------------------
  cat("[4/4] Intensity Correlation\n")

  # Calculate pairwise correlation within each group
  correlation_results <- list()

  for (grp in unique(report$Group)) {
    grp_data <- report[Group == grp & !is.na(Precursor.Quantity) & Precursor.Quantity > 0]
    runs <- unique(grp_data$Run_short)

    if (length(runs) < 2) next

    # Wide format: precursors x runs
    wide_data <- dcast(grp_data, Precursor.Id ~ Run_short, value.var = "Precursor.Quantity",
                       fun.aggregate = function(x) if(length(x) > 0) mean(x, na.rm = TRUE) else NA_real_)

    for (i in 1:(length(runs) - 1)) {
      for (j in (i + 1):length(runs)) {
        run1 <- runs[i]
        run2 <- runs[j]

        if (run1 %in% names(wide_data) && run2 %in% names(wide_data)) {
          x <- wide_data[[run1]]
          y <- wide_data[[run2]]
          valid <- !is.na(x) & !is.na(y) & x > 0 & y > 0

          if (sum(valid) > 100) {
            cor_val <- cor(log10(x[valid]), log10(y[valid]), method = "pearson")

            correlation_results[[length(correlation_results) + 1]] <- data.table(
              Group = grp,
              Run1 = run1,
              Run2 = run2,
              Correlation = cor_val,
              N_shared = sum(valid)
            )
          }
        }
      }
    }
  }

  cor_df <- rbindlist(correlation_results)

  # Make symmetric
  cor_symmetric <- rbind(
    cor_df[, .(Group, Run1, Run2, Correlation)],
    cor_df[, .(Group, Run1 = Run2, Run2 = Run1, Correlation)]
  )

  # Add diagonal
  all_runs <- unique(c(cor_df$Run1, cor_df$Run2))
  diag_cor <- data.table(
    Group = report[match(all_runs, Run_short), Group],
    Run1 = all_runs,
    Run2 = all_runs,
    Correlation = 1.0
  )
  cor_full <- rbind(cor_symmetric, diag_cor)

  cor_full[, Gradient := gsub("^[CT]", "", gsub("_R.*", "", Run1))]
  cor_full[, Gradient := paste0(Gradient, "min")]
  cor_full[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

  p4 <- ggplot(cor_full, aes(x = Run1, y = Run2, fill = Correlation)) +
    geom_tile() +
    geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.5) +
    facet_wrap(~Gradient, scales = "free", labeller = gradient_labeller) +
    scale_fill_viridis(name = "Pearson r\n(log10)", option = "viridis",
                       limits = c(0.9, 1.0), oob = scales::squish) +
    labs(
      title = "Intensity Correlation Between Replicates",
      subtitle = "Pearson correlation of log10(Precursor.Quantity) | Higher = better quantitative reproducibility",
      x = "", y = ""
    ) +
    theme_doms() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      legend.position = "right"
    )

  results$intensity_correlation <- save_plot(p4, "qc_intensity_correlation.png", output_dir, 14, 6)

  # ----------------------------------------------------------
  # Summary
  # ----------------------------------------------------------
  cat("\n=== Advanced QC Summary ===\n")

  cat("\nPrecursor Overlap (Jaccard %):\n")
  print(overlap_df[, .(
    mean_overlap = mean(Jaccard),
    min_overlap = min(Jaccard),
    max_overlap = max(Jaccard)
  ), by = .(Gradient = gsub("^[CT]", "", gsub("_R.*", "", Run1)))][order(Gradient)])

  cat("\nRT Deviation Summary:\n")
  print(rt_deviation_summary[, .(
    mean_deviation = mean(mean_abs_deviation),
    max_deviation = max(mean_abs_deviation)
  ), by = Gradient][order(Gradient)])

  cat("\nIntensity Correlation Summary:\n")
  print(cor_df[, .(
    mean_cor = mean(Correlation),
    min_cor = min(Correlation)
  ), by = .(Gradient = gsub("^[CT]", "", gsub("_R.*", "", Run1)))][order(Gradient)])

  cat("\n=== Advanced QC Visualization Complete ===\n")
  cat(sprintf("Generated %d visualizations\n", length(results)))

  return(results)
}

# Run if executed directly
if (!interactive()) {
  run_advanced_qc_visualizations()
}
