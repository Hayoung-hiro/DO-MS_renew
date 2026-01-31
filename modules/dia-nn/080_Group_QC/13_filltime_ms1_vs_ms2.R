init <- function() {

  type <- 'plot'
  box_title <- 'MS1 vs MS2 Fill Time'
  help_text <- 'Comparison of fill times between MS1 and MS2 scans. MS1 typically has shorter fill times due to full scan accumulation.'
  source_file <- 'fill_times'

  .validate <- function(data, input) {
    validate(need(data()[['fill_times']], paste0('Upload fill_times.tsv')))
    validate(need((nrow(data()[['fill_times']]) > 1), paste0('No Rows selected')))
    validate(need('MS.Level' %in% colnames(data()[['fill_times']]),
                  paste0('MS.Level column not found')))
  }

  .plotdata <- function(data, input) {
    fill_times <- data()[['fill_times']]

    # Assign groups
    fill_times$Condition <- ifelse(grepl("Control|20251030", fill_times$Raw.file), "Control",
                                   ifelse(grepl("Test|20251105", fill_times$Raw.file), "Test", NA))
    fill_times$Gradient <- ifelse(grepl("_30_|_30min", fill_times$Raw.file), "30min",
                                  ifelse(grepl("_60_|_60min", fill_times$Raw.file), "60min",
                                         ifelse(grepl("_90_|_90min", fill_times$Raw.file), "90min", NA)))
    fill_times$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", fill_times$Raw.file))
    fill_times$Run_short <- paste0(substr(fill_times$Condition, 1, 1),
                                   gsub("min", "", fill_times$Gradient), "_R", fill_times$Replicate)

    fill_times$MS_Level <- paste0("MS", fill_times$MS.Level)

    # Summarize by run and MS level
    plotdata <- fill_times %>%
      dplyr::group_by(Run_short, Condition, Gradient, MS_Level) %>%
      dplyr::summarise(
        median_fill = median(Fill.Time, na.rm = TRUE),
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
      levels = unique(plotdata$Run_short[order(plotdata$Condition, plotdata$Gradient,
                                                as.numeric(gsub(".*_R", "", plotdata$Run_short)))]))

    ggplot(plotdata, aes(x = Run_short, y = median_fill, fill = MS_Level)) +
      geom_bar(stat = "identity", position = "dodge", width = 0.7) +
      facet_wrap(~Gradient, scales = "free_x", nrow = 1,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("MS1" = "#4DAF4A", "MS2" = "#984EA3")) +
      labs(title = "MS1 vs MS2 Fill Time by Run",
           subtitle = "Compare ion accumulation between scan types",
           x = "Run", y = "Median Fill Time (ms)") +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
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
    plot_height=450
  ))
}
