init <- function() {

  type <- 'plot'
  box_title <- 'Fill Time vs Window Width'
  help_text <- 'Relationship between MS2 fill time and DIA window width. Wider windows typically show lower fill times due to more ions.'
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

    # Bin window width for summary
    fill_times$Width_bin <- round(fill_times$Window.Width / 5) * 5

    plotdata <- fill_times %>%
      dplyr::group_by(Condition, Gradient, Width_bin) %>%
      dplyr::summarise(
        mean_fill = mean(Fill.Time, na.rm = TRUE),
        sd_fill = sd(Fill.Time, na.rm = TRUE),
        n = dplyr::n(),
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Width_bin, y = mean_fill, color = Condition)) +
      geom_point(aes(size = n), alpha = 0.6) +
      geom_smooth(method = "loess", se = TRUE, alpha = 0.2) +
      facet_wrap(~Gradient, ncol = 3,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      scale_size_continuous(name = "Count", range = c(1, 5)) +
      labs(title = "Fill Time vs Window Width",
           subtitle = "Wider windows = more ions = lower fill time",
           x = "Window Width (m/z)", y = "Mean Fill Time (ms)") +
      theme_bw(base_size = 12) +
      theme(strip.background = element_rect(fill = "grey90"),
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
    plot_height=400
  ))
}
