init <- function() {

  type <- 'plot'
  box_title <- 'Intensity Correlation Matrix'
  help_text <- 'Pearson correlation of log10 precursor intensity between replicates. Higher values indicate better quantitative reproducibility.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('Precursor.Id' %in% colnames(data()[['report']]),
                  paste0('Precursor.Id column required')))
    validate(need('Precursor.Quantity' %in% colnames(data()[['report']]) |
                  'Ms1.Area' %in% colnames(data()[['report']]),
                  paste0('Precursor.Quantity or Ms1.Area column required')))
  }

  .plotdata <- function(data, input) {
    # Determine intensity column
    intensity_col <- if ('Precursor.Quantity' %in% colnames(data()[['report']])) {
      'Precursor.Quantity'
    } else {
      'Ms1.Area'
    }

    report <- data()[['report']][, c('Raw.file', 'Precursor.Id', intensity_col)]
    colnames(report)[3] <- 'Intensity'

    report <- report[!is.na(report$Intensity) & report$Intensity > 0, ]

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

    # Calculate pairwise correlation within groups
    correlation_results <- list()

    for (grp in unique(report$Group)) {
      grp_data <- report[report$Group == grp, ]
      runs <- unique(grp_data$Run_short)

      if (length(runs) < 2) next

      # Wide format: precursors x runs
      wide_data <- reshape2::dcast(grp_data, Precursor.Id ~ Run_short,
                                   value.var = "Intensity",
                                   fun.aggregate = function(x) if(length(x) > 0) mean(x, na.rm = TRUE) else NA)

      for (i in 1:(length(runs) - 1)) {
        for (j in (i + 1):length(runs)) {
          run1 <- runs[i]
          run2 <- runs[j]

          if (run1 %in% colnames(wide_data) && run2 %in% colnames(wide_data)) {
            x <- wide_data[[run1]]
            y <- wide_data[[run2]]
            valid <- !is.na(x) & !is.na(y) & x > 0 & y > 0

            if (sum(valid) > 100) {
              cor_val <- cor(log10(x[valid]), log10(y[valid]), method = "pearson")

              correlation_results[[length(correlation_results) + 1]] <- data.frame(
                Group = grp,
                Run1 = run1,
                Run2 = run2,
                Correlation = cor_val
              )
            }
          }
        }
      }
    }

    cor_df <- do.call(rbind, correlation_results)

    # Make symmetric
    cor_symmetric <- rbind(
      cor_df[, c("Group", "Run1", "Run2", "Correlation")],
      data.frame(Group = cor_df$Group, Run1 = cor_df$Run2,
                 Run2 = cor_df$Run1, Correlation = cor_df$Correlation)
    )

    # Add diagonal (1.0)
    all_runs <- unique(c(cor_df$Run1, cor_df$Run2))
    run_groups <- unique(report[, c("Run_short", "Group")])
    diag_data <- data.frame(
      Group = run_groups$Group[match(all_runs, run_groups$Run_short)],
      Run1 = all_runs,
      Run2 = all_runs,
      Correlation = 1.0
    )

    plotdata <- rbind(cor_symmetric, diag_data)

    # Extract gradient for faceting
    plotdata$Gradient <- gsub("^[A-Za-z]+_", "", plotdata$Group)
    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Run1, y = Run2, fill = Correlation)) +
      geom_tile() +
      geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.5) +
      facet_wrap(~Gradient, scales = "free",
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_viridis_c(name = "Pearson r\n(log10)", option = "viridis",
                           limits = c(0.9, 1.0), oob = scales::squish) +
      labs(title = "Intensity Correlation Between Replicates",
           subtitle = "Pearson r of log10(Intensity) | Higher = better quantitative reproducibility",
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
