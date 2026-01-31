init <- function() {

  type <- 'plot'
  box_title <- 'ID Distribution Across Gradient'
  help_text <- 'Number of precursor identifications across retention time. Shows ID density patterns and gradient utilization.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('RT' %in% colnames(data()[['report']]),
                  paste0('RT column required')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']][, c('Raw.file', 'RT')]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))

    report$RT_bin <- round(report$RT)

    # Count per condition, gradient, RT bin
    rt_counts <- report %>%
      dplyr::group_by(Raw.file, Condition, Gradient, RT_bin) %>%
      dplyr::summarise(N = dplyr::n(), .groups = "drop")

    # Average across replicates
    plotdata <- rt_counts %>%
      dplyr::group_by(Condition, Gradient, RT_bin) %>%
      dplyr::summarise(
        mean_ids = mean(N, na.rm = TRUE),
        sd_ids = sd(N, na.rm = TRUE),
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = RT_bin, y = mean_ids, color = Condition)) +
      geom_ribbon(aes(ymin = pmax(0, mean_ids - sd_ids), ymax = mean_ids + sd_ids, fill = Condition),
                  alpha = 0.2, color = NA) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~Gradient, ncol = 3,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_color_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "Identification Distribution Across Gradient",
           subtitle = "Line = mean, ribbon = +/- SD | Compare ID density patterns",
           x = "Retention Time (min)", y = "Precursor IDs per min") +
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
