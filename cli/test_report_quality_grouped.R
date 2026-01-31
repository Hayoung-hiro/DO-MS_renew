# Report Quality Analysis with Group Comparison
# Purpose: Group-aware identification quality metrics from DIA-NN report
# Focus: PEP distribution, ID counts, RT prediction, replicate consistency

library(data.table)
library(ggplot2)
library(viridis)
library(yaml)
library(hexbin)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/report.tsv"
group_file <- "C:/Rwd/DO-MS-2.1.0/cli/sample_groups.yaml"
output_dir <- "C:/Rwd/DO-MS-2.1.0/cli/output_grouped"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Group Configuration
# ============================================================
cat("Loading group configuration...\n")
config <- yaml::read_yaml(group_file)

# ============================================================
# Load Data (select columns for memory efficiency)
# ============================================================
cat("Loading report data (selected columns)...\n")

cols_to_read <- c("Run", "PEP", "Q.Value", "Global.Q.Value", "Protein.Q.Value",
                  "Precursor.Charge", "RT", "Predicted.RT", "Spectrum.Similarity",
                  "Ms1.Area", "Precursor.Quantity", "Proteotypic",
                  "Protein.Group", "Stripped.Sequence", "Precursor.Id")

report <- fread(input_file, select = cols_to_read)
cat(sprintf("Loaded %d rows from %d runs\n", nrow(report), length(unique(report$Run))))

# ============================================================
# Assign Groups (vectorized for performance)
# ============================================================
cat("Assigning groups (vectorized)...\n")

# Create mapping table from unique runs first
unique_runs <- unique(report$Run)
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
report <- merge(report, run_mapping, by = "Run", all.x = TRUE)

# Factor ordering
report[, Group := factor(Group, levels = c(
  "Control_30min", "Control_60min", "Control_90min",
  "Test_30min", "Test_60min", "Test_90min"
))]
report[, Gradient := factor(Gradient, levels = c("30min", "60min", "90min"))]

cat("Group assignment complete.\n")

# ============================================================
# Visualization 1: Precursor ID Count by Group
# ============================================================
cat("\n=== Generating Precursor ID Count by Group ===\n")

run_counts <- report[, .(
  n_precursors = .N,
  n_proteins = length(unique(Protein.Group)),
  n_peptides = length(unique(Stripped.Sequence))
), by = .(Run, Run_short, Condition, Gradient, Replicate, Group)]

# Calculate group means for reference lines
group_means <- run_counts[, .(mean_count = mean(n_precursors)), by = Group]

p1 <- ggplot(run_counts, aes(x = Replicate, y = n_precursors, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  facet_grid(Condition ~ Gradient, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Precursor Identifications by Replicate and Group",
    subtitle = "Compare identification depth across conditions",
    x = "Replicate",
    y = "Number of Precursor IDs"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_id_count_by_group.png"), p1, width = 12, height = 8, dpi = 150)
cat("Saved: report_id_count_by_group.png\n")

# ============================================================
# Visualization 2: ID Count CV within Groups (QC)
# ============================================================
cat("\n=== Generating ID Count CV ===\n")

group_cv <- run_counts[, .(
  mean_count = mean(n_precursors),
  sd_count = sd(n_precursors),
  cv = sd(n_precursors) / mean(n_precursors) * 100
), by = .(Group, Condition, Gradient)]

p2 <- ggplot(group_cv, aes(x = Group, y = cv, fill = Condition)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Precursor ID Count Variability (CV%) by Group",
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

ggsave(file.path(output_dir, "report_id_cv_by_group.png"), p2, width = 10, height = 6, dpi = 150)
cat("Saved: report_id_cv_by_group.png\n")

# ============================================================
# Visualization 3: Cumulative IDs vs PEP by Group
# ============================================================
cat("\n=== Generating Cumulative ID Curve by Group ===\n")

# Calculate cumulative IDs at different PEP thresholds per group
pep_thresholds <- 10^seq(-6, 0, length.out = 50)

cumulative_ids <- report[, {
  pep_sorted <- sort(PEP)
  data.table(
    pep_thresh = pep_thresholds,
    n_ids = sapply(pep_thresholds, function(p) sum(pep_sorted <= p))
  )
}, by = .(Group, Condition, Gradient)]

# Average across replicates
cumulative_group <- cumulative_ids[, .(
  mean_ids = mean(n_ids),
  sd_ids = sd(n_ids)
), by = .(Group, Condition, Gradient, pep_thresh)]

p3 <- ggplot(cumulative_group, aes(x = pep_thresh, y = mean_ids, color = Condition)) +
  geom_ribbon(aes(ymin = mean_ids - sd_ids, ymax = mean_ids + sd_ids, fill = Condition),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_x_log10(breaks = c(1e-5, 1e-3, 0.01, 0.1),
                labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_y_continuous(labels = scales::comma) +
  coord_flip() +
  labs(
    title = "Cumulative Precursor IDs vs PEP Threshold",
    subtitle = "Line = mean, ribbon = ±SD across replicates",
    x = "PEP Threshold",
    y = "Number of Precursors"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_cumulative_pep_by_group.png"), p3, width = 14, height = 8, dpi = 150)
cat("Saved: report_cumulative_pep_by_group.png\n")

# ============================================================
# Visualization 4: PEP Distribution by Group
# ============================================================
cat("\n=== Generating PEP Distribution by Group ===\n")

p4 <- ggplot(report[PEP > 0], aes(x = log10(PEP), fill = Condition)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = log10(0.01), color = "red", linetype = "dashed") +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "PEP Distribution by Group",
    subtitle = "Red line = PEP 0.01 threshold | Left shift = better quality",
    x = expression(log[10](PEP)),
    y = "Density"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_pep_distribution_by_group.png"), p4, width = 12, height = 5, dpi = 150)
cat("Saved: report_pep_distribution_by_group.png\n")

# ============================================================
# Visualization 5: RT Prediction Accuracy by Group
# ============================================================
cat("\n=== Generating RT Prediction Accuracy by Group ===\n")

report[, RT_error := abs(RT - Predicted.RT)]

rt_summary <- report[!is.na(RT_error), .(
  median_error = median(RT_error),
  q90_error = quantile(RT_error, 0.9)
), by = .(Run_short, Group, Condition, Gradient, Replicate)]

rt_summary[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

p5 <- ggplot(rt_summary, aes(x = Run_short, y = median_error, fill = Condition)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "RT Prediction Accuracy by Run",
    subtitle = "Lower = better | Median absolute RT error (min)",
    x = "Run",
    y = "Median |RT - Predicted RT| (min)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_rt_accuracy_by_group.png"), p5, width = 14, height = 6, dpi = 150)
cat("Saved: report_rt_accuracy_by_group.png\n")

# ============================================================
# Visualization 6: Spectrum Similarity by Group
# ============================================================
cat("\n=== Generating Spectrum Similarity by Group ===\n")

sim_summary <- report[!is.na(Spectrum.Similarity), .(
  median_sim = median(Spectrum.Similarity),
  pct_high = sum(Spectrum.Similarity > 0.9) / .N * 100
), by = .(Run_short, Group, Condition, Gradient, Replicate)]

sim_summary[, Run_short := factor(Run_short, levels = unique(Run_short[order(Condition, Gradient, Replicate)]))]

p6 <- ggplot(sim_summary, aes(x = Run_short, y = pct_high, fill = Condition)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "High-Quality Spectrum Matches (Similarity > 0.9)",
    subtitle = "Percentage of identifications with excellent library matching",
    x = "Run",
    y = "% High Similarity IDs"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_spectrum_similarity_by_group.png"), p6, width = 14, height = 6, dpi = 150)
cat("Saved: report_spectrum_similarity_by_group.png\n")

# ============================================================
# Visualization 7: IDs by RT by Group
# ============================================================
cat("\n=== Generating IDs by RT by Group ===\n")

report[, RT_bin := round(RT)]
rt_ids <- report[, .N, by = .(Group, Condition, Gradient, RT_bin)]

# Average across replicates (groups already have replicates merged by the .N calculation)
# Need to recalculate per run then average
rt_ids_per_run <- report[, .N, by = .(Run, Group, Condition, Gradient, RT_bin)]
rt_ids_avg <- rt_ids_per_run[, .(
  mean_ids = mean(N),
  sd_ids = sd(N)
), by = .(Condition, Gradient, RT_bin)]

p7 <- ggplot(rt_ids_avg, aes(x = RT_bin, y = mean_ids, color = Condition)) +
  geom_ribbon(aes(ymin = pmax(0, mean_ids - sd_ids), ymax = mean_ids + sd_ids, fill = Condition),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Gradient, ncol = 3, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Identification Distribution Across Gradient",
    subtitle = "Line = mean, ribbon = ±SD | Compare ID density patterns",
    x = "Retention Time (min)",
    y = "Precursor IDs per min"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_ids_by_rt_by_group.png"), p7, width = 14, height = 6, dpi = 150)
cat("Saved: report_ids_by_rt_by_group.png\n")

# ============================================================
# Visualization 8: Protein/Precursor Ratio by Group
# ============================================================
cat("\n=== Generating Protein Coverage by Group ===\n")

run_counts[, precursor_per_protein := n_precursors / n_proteins]

p8 <- ggplot(run_counts, aes(x = Run_short, y = precursor_per_protein, fill = Condition)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Gradient, scales = "free_x", nrow = 1, labeller = labeller(
    Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min")
  )) +
  scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
  labs(
    title = "Precursors per Protein by Group",
    subtitle = "Higher = deeper coverage per protein",
    x = "Run",
    y = "Precursors / Protein"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(output_dir, "report_coverage_by_group.png"), p8, width = 14, height = 6, dpi = 150)
cat("Saved: report_coverage_by_group.png\n")

# ============================================================
# Summary Statistics
# ============================================================
cat("\n=== QC Summary ===\n")
cat("Precursor ID summary by group:\n")
print(run_counts[, .(
  mean_precursors = mean(n_precursors),
  sd_precursors = sd(n_precursors),
  cv = sd(n_precursors)/mean(n_precursors)*100,
  mean_proteins = mean(n_proteins)
), by = Group][order(Group)])

cat("\nRT prediction accuracy by group:\n")
print(rt_summary[, .(
  mean_error = mean(median_error),
  max_error = max(median_error)
), by = Group][order(Group)])

cat("\n=== Complete ===\n")
cat("Generated 8 group-aware report quality visualizations.\n")
