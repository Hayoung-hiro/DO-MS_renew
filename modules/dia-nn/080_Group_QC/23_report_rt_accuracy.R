init <- function() {

  type <- 'plot'
  box_title <- 'RT Prediction Accuracy'
  help_text <- 'Median absolute error between observed and predicted retention time per run. Lower values indicate better RT calibration.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('RT' %in% colnames(data()[['report']]) & 'Predicted.RT' %in% colnames(data()[['report']]),
                  paste0('RT and Predicted.RT columns required')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']][, c('Raw.file', 'RT', 'Predicted.RT')]

    report$RT_error <- abs(report$RT - report$Predicted.RT)

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))
    report$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", report$Raw.file))
    report$Run_short <- paste0(substr(report$Condition, 1, 1),
                               gsub("min", "", report$Gradient), "_R", report$Replicate)

    # Summarize per run
    plotdata <- report %>%
      dplyr::filter(!is.na(RT_error)) %>%
      dplyr::group_by(Run_short, Condition, Gradient, Replicate) %>%
      dplyr::summarise(
        median_error = median(RT_error, na.rm = TRUE),
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    # Order runs
    plotdata$Run_short <- factor(plotdata$Run_short,
      levels = unique(plotdata$Run_short[order(plotdata$Condition, plotdata$Gradient, plotdata$Replicate)]))

    ggplot(plotdata, aes(x = Run_short, y = median_error, fill = Condition)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
      facet_wrap(~Gradient, scales = "free_x", nrow = 1,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "RT Prediction Accuracy by Run",
           subtitle = "Median |RT - Predicted RT| | Lower = better | Red line = 1 min threshold",
           x = "Run", y = "Median RT Error (min)") +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            strip.background = element_rect(fill = "grey90"),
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
    box_width=12,
    plot_height=400
  ))
}
