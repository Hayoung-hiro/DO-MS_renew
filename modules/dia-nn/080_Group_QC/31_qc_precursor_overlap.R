init <- function() {

  type <- 'plot'
  box_title <- 'Precursor Overlap Matrix'
  help_text <- 'Jaccard similarity index of precursor identifications between replicates. Higher values indicate better replicate consistency.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('Precursor.Id' %in% colnames(data()[['report']]),
                  paste0('Precursor.Id column required')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']][, c('Raw.file', 'Precursor.Id')]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))
    report$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", report$Raw.file))
    report$Run_short <- paste0(substr(report$Condition, 1, 1),
                               gsub("min", "", report$Gradient), "_R", report$Replicate)
    report$Group <- paste0(report$Condition, "_", report$Gradient)

    # Calculate pairwise overlap within groups
    overlap_results <- list()

    for (grp in unique(report$Group)) {
      grp_data <- report[report$Group == grp, ]
      runs <- unique(grp_data$Run_short)

      if (length(runs) < 2) next

      # Get precursors per run
      for (i in 1:(length(runs) - 1)) {
        for (j in (i + 1):length(runs)) {
          run1 <- runs[i]
          run2 <- runs[j]

          prec1 <- unique(grp_data$Precursor.Id[grp_data$Run_short == run1])
          prec2 <- unique(grp_data$Precursor.Id[grp_data$Run_short == run2])

          shared <- length(intersect(prec1, prec2))
          union_count <- length(union(prec1, prec2))
          jaccard <- shared / union_count * 100

          overlap_results[[length(overlap_results) + 1]] <- data.frame(
            Group = grp,
            Run1 = run1,
            Run2 = run2,
            Jaccard = jaccard
          )
        }
      }
    }

    overlap_df <- do.call(rbind, overlap_results)

    # Make symmetric
    overlap_symmetric <- rbind(
      overlap_df[, c("Group", "Run1", "Run2", "Jaccard")],
      data.frame(Group = overlap_df$Group, Run1 = overlap_df$Run2,
                 Run2 = overlap_df$Run1, Jaccard = overlap_df$Jaccard)
    )

    # Add diagonal (100%)
    all_runs <- unique(c(overlap_df$Run1, overlap_df$Run2))
    run_groups <- unique(report[, c("Run_short", "Group")])
    diag_data <- data.frame(
      Group = run_groups$Group[match(all_runs, run_groups$Run_short)],
      Run1 = all_runs,
      Run2 = all_runs,
      Jaccard = 100
    )

    plotdata <- rbind(overlap_symmetric, diag_data)

    # Extract gradient for faceting
    plotdata$Gradient <- gsub("^[A-Za-z]+_", "", plotdata$Group)
    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Run1, y = Run2, fill = Jaccard)) +
      geom_tile() +
      geom_text(aes(label = sprintf("%.0f", Jaccard)), size = 2.5) +
      facet_wrap(~Gradient, scales = "free",
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_viridis_c(name = "Overlap %", option = "plasma", limits = c(50, 100)) +
      labs(title = "Precursor Overlap Between Replicates (Jaccard %)",
           subtitle = "Higher = better replicate consistency",
           x = "", y = "") +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.text.y = element_text(size = 8),
            strip.background = element_rect(fill = "grey90"),
            legend.position = "right")
  }

  return(list(
    type=type,
    box_title=box_title,
    help_text=help_text,
    source_file=source_file,
    validate_func=.validate,
    plotdata_func=.plotdata,
    plot_func=.plot,
    box_width=12,
    plot_height=500
  ))
}
