init <- function() {

  type <- 'plot'
  box_title <- 'DIA Window Width Distribution'
  help_text <- 'Distribution of DIA isolation window widths comparing fixed vs variable window schemes. Shows m/z range coverage differences.'
  source_file <- 'fill_times'

  .validate <- function(data, input) {
    validate(need(data()[['fill_times']], paste0('Upload fill_times.tsv')))
    validate(need((nrow(data()[['fill_times']]) > 1), paste0('No Rows selected')))
    validate(need('Window.Width' %in% colnames(data()[['fill_times']]),
                  paste0('Window.Width column not found')))
  }

  .plotdata <- function(data, input) {
    fill_times <- data()[['fill_times']]

    # Filter MS2 only
    if ('MS.Level' %in% colnames(fill_times)) {
      fill_times <- fill_times[fill_times$MS.Level == 2, ]
    }

    # Assign groups
    fill_times$Condition <- ifelse(grepl("Control|20251030", fill_times$Raw.file), "Control",
                                   ifelse(grepl("Test|20251105", fill_times$Raw.file), "Test", NA))
    fill_times$Gradient <- ifelse(grepl("_30_|_30min", fill_times$Raw.file), "30min",
                                  ifelse(grepl("_60_|_60min", fill_times$Raw.file), "60min",
                                         ifelse(grepl("_90_|_90min", fill_times$Raw.file), "90min", NA)))

    # Summarize window widths per condition
    plotdata <- fill_times %>%
      dplyr::group_by(Condition, Window.Width) %>%
      dplyr::summarise(count = dplyr::n(), .groups = "drop")

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Window.Width, y = count, fill = Condition)) +
      geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      scale_y_log10(labels = scales::comma) +
      labs(title = "DIA Window Width Distribution",
           subtitle = "Compare fixed (narrow peak) vs variable (spread) window schemes",
           x = "Window Width (m/z)", y = "Count (log scale)") +
      theme_bw(base_size = 12) +
      theme(legend.position = "right")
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
