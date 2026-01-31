# Analyze Fill Time characteristics and window structure
library(data.table)

ft <- fread("C:/Users/KBSI/Downloads/variable_doms_1105/fill_times.tsv")

# Check max fill time
cat("Fill Time range:", min(ft$Fill.Time), "-", max(ft$Fill.Time), "ms\n")
cat("Fill Time at max (>=59ms) percentage:", round(sum(ft$Fill.Time >= 59) / nrow(ft) * 100, 2), "%\n\n")

# Window analysis for MS2
ms2 <- ft[Ms.Level == 2]
ms2[, Window_width := Window.Upper - Window.Lower]

# Check window structure by condition pattern
ms2[, Condition := fifelse(grepl("1103_Control|20251030", Run), "Control", "Test")]

cat("=== Window structure by Condition ===\n")
window_summary <- ms2[, .(
  n_windows = length(unique(paste(Window.Lower, Window.Upper))),
  min_width = min(Window_width),
  max_width = max(Window_width),
  median_width = median(Window_width)
), by = Condition]
print(window_summary)

cat("\n=== Unique windows per condition ===\n")
control_windows <- unique(ms2[Condition == "Control", .(Window.Lower, Window.Upper, Window_width)])
test_windows <- unique(ms2[Condition == "Test", .(Window.Lower, Window.Upper, Window_width)])
cat("Control unique windows:", nrow(control_windows), "\n")
cat("Test unique windows:", nrow(test_windows), "\n")

cat("\n=== Sample windows (first 10) ===\n")
cat("Control:\n")
print(head(control_windows[order(Window.Lower)], 10))
cat("\nTest:\n")
print(head(test_windows[order(Window.Lower)], 10))

cat("\n=== Max fill time (>=59ms) analysis ===\n")
max_fill_analysis <- ms2[, .(
  total_scans = .N,
  max_fill_scans = sum(Fill.Time >= 59),
  pct_max_fill = round(sum(Fill.Time >= 59) / .N * 100, 2)
), by = Condition]
print(max_fill_analysis)
