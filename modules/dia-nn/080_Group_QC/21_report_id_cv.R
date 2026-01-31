init <- function() {

  type <- 'plot'
  box_title <- 'ID Count Variability (CV%)'
  help_text <- 'Coefficient of variation of precursor ID counts within each experimental group. Lower CV indicates better reproducibility.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))
    report$Group <- paste0(report$Condition, "_", report$Gradient)

    # Count per run
    run_counts <- report %>%
      dplyr::group_by(Raw.file, Group, Condition, Gradient) %>%
      dplyr::summarise(n_precursors = dplyr::n(), .groups = "drop")

    # Calculate CV per group
    plotdata <- run_counts %>%
      dplyr::group_by(Group, Condition, Gradient) %>%
      dplyr::summarise(
        mean_count = mean(n_precursors),
        cv = sd(n_precursors) / mean(n_precursors) * 100,
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Group, y = cv, fill = Condition)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
      geom_text(aes(label = sprintf("%.1f%%", cv)), vjust = -0.3, size = 3) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "Precursor ID Count Variability",
           subtitle = "Lower CV = better reproducibility | Red line = 10% threshold",
           x = "Group", y = "Coefficient of Variation (%)") +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")
  }

  return(list(
    type=type,
    box_title=box_title,
    help_text=help_text,
    source_file=source_file,
    validate_func=.validate,
    plotdata_func=.plotdata,
    plot_func=.plot,
    box_width=6,
    plot_height=400
  ))
}
