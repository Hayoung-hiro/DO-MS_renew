# Report Quality Visualization Test
# Purpose: Analyze identification quality metrics from DIA-NN report
# Data: report.tsv from variable_doms_1105

library(data.table)
library(ggplot2)
library(viridis)

# ============================================================
# Configuration
# ============================================================
input_file <- "C:/Users/KBSI/Downloads/variable_doms_1105/report.tsv"
output_dir <- "C:/Rwd/DO-MS-2.1.0/cli/output"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Load Data (select columns for memory efficiency)
# ============================================================
cat("Loading report data (selected columns)...\n")

# Read only necessary columns for quality analysis
cols_to_read <- c("Run", "PEP", "Q.Value", "Global.Q.Value", "Protein.Q.Value",
                  "Precursor.Charge", "RT", "Predicted.RT", "Spectrum.Similarity",
                  "Ms1.Area", "Precursor.Quantity", "Proteotypic",
                  "Protein.Group", "Stripped.Sequence", "Precursor.Id")

report <- fread(input_file, select = cols_to_read)
cat(sprintf("Loaded %d rows\n", nrow(report)))

# Standardize column names (handle potential variations)
if("Run" %in% names(report)) setnames(report, "Run", "Raw.file", skip_absent = TRUE)

# ============================================================
# Data Summary
# ============================================================
cat("\n=== Data Summary ===\n")
cat(sprintf("Unique runs: %d\n", length(unique(report$Raw.file))))
cat(sprintf("Unique precursors: %d\n", length(unique(report$Precursor.Id))))
cat(sprintf("Unique proteins: %d\n", length(unique(report$Protein.Group))))
cat(sprintf("PEP range: %.2e - %.2e\n", min(report$PEP, na.rm=T), max(report$PEP, na.rm=T)))
cat(sprintf("Q.Value range: %.2e - %.2e\n", min(report$Q.Value, na.rm=T), max(report$Q.Value, na.rm=T)))

# ============================================================
# Visualization 1: PEP Distribution
# ============================================================
cat("\n=== Generating PEP Distribution ===\n")

p1 <- ggplot(report[PEP > 0], aes(x = log10(PEP))) +
  geom_histogram(bins = 100, fill = "#377EB8", alpha = 0.8) +
  geom_vline(xintercept = log10(0.01), color = "red", linetype = "dashed", size = 1) +
  annotate("text", x = log10(0.01) + 0.3, y = Inf, label = "PEP = 0.01",
           vjust = 2, color = "red") +
  labs(
    title = "Posterior Error Probability (PEP) Distribution",
    subtitle = "Lower PEP = higher confidence identification",
    x = expression(log[10](PEP)),
    y = "Count"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))

ggsave(
  filename = file.path(output_dir, "report_pep_distribution.png"),
  plot = p1,
  width = 10, height = 6, dpi = 150
)
cat("Saved: report_pep_distribution.png\n")

# ============================================================
# Visualization 2: Cumulative IDs vs FDR (like existing module)
# ============================================================
cat("\n=== Generating Cumulative ID Curve ===\n")

# Calculate cumulative IDs for each run at different PEP thresholds
pep_thresholds <- 10^seq(-8, 0, length.out = 100)

cumulative_ids <- report[, {
  pep_sorted <- sort(PEP)
  n_total <- .N
  data.table(
    pep_thresh = pep_thresholds,
    n_ids = sapply(pep_thresholds, function(p) sum(pep_sorted <= p))
  )
}, by = Raw.file]

# Rank runs by total IDs
run_ranks <- cumulative_ids[pep_thresh == max(pep_thresholds),
                             .(max_ids = max(n_ids)), by = Raw.file]
run_ranks <- run_ranks[order(-max_ids)]
run_ranks[, rank := .I]

cumulative_ids <- merge(cumulative_ids, run_ranks[, .(Raw.file, rank)], by = "Raw.file")

# Color palette based on rank
n_runs <- length(unique(cumulative_ids$Raw.file))
colors <- scales::seq_gradient_pal("red", "blue", "Lab")(seq(0, 1, length.out = n_runs))

p2 <- ggplot(cumulative_ids, aes(x = pep_thresh, y = n_ids, color = factor(rank), group = Raw.file)) +
  geom_line(size = 0.8) +
  scale_x_log10(breaks = c(1e-7, 1e-5, 1e-3, 0.01, 0.1),
                labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_color_manual(values = colors, guide = "none") +
  coord_flip() +
  labs(
    title = "Cumulative Precursor Identifications vs PEP Threshold",
    subtitle = "Color gradient: red = most IDs, blue = fewest IDs",
    x = "PEP Threshold",
    y = "Number of Precursors"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    panel.grid.major.x = element_line(color = "grey80")
  )

ggsave(
  filename = file.path(output_dir, "report_cumulative_ids.png"),
  plot = p2,
  width = 10, height = 8, dpi = 150
)
cat("Saved: report_cumulative_ids.png\n")

# ============================================================
# Visualization 3: Spectrum Similarity Distribution
# ============================================================
cat("\n=== Generating Spectrum Similarity Distribution ===\n")

p3 <- ggplot(report[!is.na(Spectrum.Similarity)], aes(x = Spectrum.Similarity)) +
  geom_histogram(bins = 50, fill = "#4DAF4A", alpha = 0.8) +
  geom_vline(xintercept = 0.5, color = "red", linetype = "dashed") +
  labs(
    title = "Spectrum Similarity Distribution",
    subtitle = "Library spectrum vs observed spectrum correlation",
    x = "Spectrum Similarity",
    y = "Count"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))

ggsave(
  filename = file.path(output_dir, "report_spectrum_similarity.png"),
  plot = p3,
  width = 10, height = 6, dpi = 150
)
cat("Saved: report_spectrum_similarity.png\n")

# ============================================================
# Visualization 4: RT Prediction Accuracy
# ============================================================
cat("\n=== Generating RT Prediction Accuracy ===\n")

rt_data <- report[!is.na(RT) & !is.na(Predicted.RT)]
rt_data[, RT_diff := RT - Predicted.RT]

# Sample for performance
set.seed(42)
if(nrow(rt_data) > 50000) {
  rt_sample <- rt_data[sample(.N, 50000)]
} else {
  rt_sample <- rt_data
}

p4 <- ggplot(rt_sample, aes(x = Predicted.RT, y = RT)) +
  geom_hex(bins = 80) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed", size = 1) +
  scale_fill_viridis(trans = "log10", name = "Count") +
  labs(
    title = "RT Prediction Accuracy",
    subtitle = sprintf("Median error: %.2f min", median(abs(rt_data$RT_diff), na.rm = TRUE)),
    x = "Predicted RT (min)",
    y = "Observed RT (min)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold")) +
  coord_fixed()

ggsave(
  filename = file.path(output_dir, "report_rt_prediction.png"),
  plot = p4,
  width = 10, height = 10, dpi = 150
)
cat("Saved: report_rt_prediction.png\n")

# ============================================================
# Visualization 5: Q.Value vs Spectrum Similarity
# ============================================================
cat("\n=== Generating Quality Correlation ===\n")

quality_data <- report[!is.na(Q.Value) & !is.na(Spectrum.Similarity) & Q.Value > 0]

# Sample for performance
if(nrow(quality_data) > 50000) {
  quality_sample <- quality_data[sample(.N, 50000)]
} else {
  quality_sample <- quality_data
}

p5 <- ggplot(quality_sample, aes(x = Spectrum.Similarity, y = -log10(Q.Value))) +
  geom_hex(bins = 60) +
  scale_fill_viridis(trans = "log10", name = "Count") +
  labs(
    title = "Identification Confidence vs Spectrum Quality",
    subtitle = "Higher -log10(Q.Value) = more confident",
    x = "Spectrum Similarity",
    y = expression(-log[10](Q.Value))
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))

ggsave(
  filename = file.path(output_dir, "report_quality_correlation.png"),
  plot = p5,
  width = 10, height = 8, dpi = 150
)
cat("Saved: report_quality_correlation.png\n")

# ============================================================
# Visualization 6: Charge State Distribution by Run
# ============================================================
cat("\n=== Generating Charge State Distribution ===\n")

charge_summary <- report[, .N, by = .(Raw.file, Precursor.Charge)]
charge_summary[, Run_short := gsub(".*_([0-9]+)$", "\\1", Raw.file)]

p6 <- ggplot(charge_summary, aes(x = factor(Precursor.Charge), y = N, fill = factor(Precursor.Charge))) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, name = "Charge") +
  labs(
    title = "Charge State Distribution Across Runs",
    x = "Precursor Charge",
    y = "Count per Run"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(output_dir, "report_charge_distribution.png"),
  plot = p6,
  width = 10, height = 6, dpi = 150
)
cat("Saved: report_charge_distribution.png\n")

# ============================================================
# Visualization 7: Run Comparison Summary
# ============================================================
cat("\n=== Generating Run Summary ===\n")

run_summary <- report[, .(
  n_precursors = .N,
  n_proteins = length(unique(Protein.Group)),
  median_pep = median(PEP, na.rm = TRUE),
  median_similarity = median(Spectrum.Similarity, na.rm = TRUE)
), by = Raw.file]

run_summary[, Run_short := gsub(".*_([0-9]+)$", "Run_\\1", Raw.file)]

p7 <- ggplot(run_summary, aes(x = reorder(Run_short, -n_precursors))) +
  geom_bar(aes(y = n_precursors), stat = "identity", fill = "#377EB8", alpha = 0.7) +
  geom_point(aes(y = n_proteins * 10), color = "#E41A1C", size = 3) +
  scale_y_continuous(
    name = "Precursor IDs",
    sec.axis = sec_axis(~./10, name = "Protein Groups")
  ) +
  labs(
    title = "Identification Summary by Run",
    subtitle = "Bars = Precursors, Points = Proteins",
    x = "Run"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.title.y.left = element_text(color = "#377EB8"),
    axis.title.y.right = element_text(color = "#E41A1C")
  )

ggsave(
  filename = file.path(output_dir, "report_run_summary.png"),
  plot = p7,
  width = 14, height = 6, dpi = 150
)
cat("Saved: report_run_summary.png\n")

# ============================================================
# Visualization 8: IDs by RT
# ============================================================
cat("\n=== Generating IDs by RT ===\n")

report[, RT_bin := round(RT)]
rt_ids <- report[, .N, by = .(Raw.file, RT_bin)]

p8 <- ggplot(rt_ids, aes(x = RT_bin, y = N, group = Raw.file)) +
  geom_line(alpha = 0.3, color = "#377EB8") +
  stat_summary(aes(group = 1), fun = mean, geom = "line", color = "red", size = 1.2) +
  labs(
    title = "Identification Distribution Across Gradient",
    subtitle = "Grey = individual runs, Red = mean",
    x = "Retention Time (min)",
    y = "Precursor IDs"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))

ggsave(
  filename = file.path(output_dir, "report_ids_by_rt.png"),
  plot = p8,
  width = 12, height = 6, dpi = 150
)
cat("Saved: report_ids_by_rt.png\n")

cat("\n=== Complete ===\n")
cat("Generated 8 report quality visualizations for evaluation.\n")
