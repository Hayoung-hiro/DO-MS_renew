init <- function() {

  type <- 'plot'
  box_title <- 'Fill Time Heatmap (RT x m/z)'
  help_text <- 'MS2 fill time distribution across retention time and m/z space. Identifies ion-sparse regions requiring longer accumulation.'
  source_file <- 'fill_times'

  .validate <- function(data, input) {
    validate(need(data()[['fill_times']], paste0('Upload fill_times.tsv')))
    validate(need((nrow(data()[['fill_times']]) > 1), paste0('No Rows selected')))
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

    # Determine m/z column
    mz_col <- if ('Precursor.Mz' %in% colnames(fill_times)) 'Precursor.Mz' else 'Window.Center'
    if (!mz_col %in% colnames(fill_times)) {
      fill_times$mz_center <- 700  # default
    } else {
      fill_times$mz_center <- fill_times[[mz_col]]
    }

    # Bin RT and m/z
    fill_times$RT_bin <- round(fill_times$RT.Start / 2) * 2
    fill_times$mz_bin <- round(fill_times$mz_center / 50) * 50

    # Aggregate
    plotdata <- fill_times %>%
      dplyr::group_by(Condition, Gradient, RT_bin, mz_bin) %>%
      dplyr::summarise(
        mean_fill = mean(Fill.Time, na.rm = TRUE),
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = RT_bin, y = mz_bin, fill = mean_fill)) +
      geom_tile() +
      facet_grid(Condition ~ Gradient,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_viridis_c(name = "Fill Time\n(ms)", option = "plasma") +
      labs(title = "Fill Time Heatmap (RT x m/z)",
           subtitle = "Bright regions = longer fill time = ion-sparse regions",
           x = "Retention Time (min)", y = "m/z") +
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
    plot_height=500
  ))
}
