init <- function() {

  type <- 'plot'
  box_title <- 'Individual Run ID Profile'
  help_text <- 'Precursor identification profiles across retention time for each individual run. Helps identify runs with abnormal patterns.'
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
    report$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", report$Raw.file))
    report$Run_short <- paste0(substr(report$Condition, 1, 1),
                               gsub("min", "", report$Gradient), "_R", report$Replicate)

    report$RT_bin <- round(report$RT)

    # Count per run and RT bin
    plotdata <- report %>%
      dplyr::group_by(Run_short, Condition, Gradient, Replicate, RT_bin) %>%
      dplyr::summarise(N = dplyr::n(), .groups = "drop")

    # Order runs
    plotdata$Run_short <- factor(plotdata$Run_short,
      levels = unique(plotdata$Run_short[order(plotdata$Condition, plotdata$Gradient, plotdata$Replicate)]))

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = RT_bin, y = N, color = Run_short, group = Run_short)) +
      geom_line(alpha = 0.7, linewidth = 0.6) +
      facet_wrap(~Gradient, ncol = 3, scales = "free",
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_color_viridis_d(name = "Run", option = "turbo") +
      labs(title = "Individual Run ID Profile Across Gradient",
           subtitle = "Each line = one run | Identify runs with abnormal ID patterns",
           x = "Retention Time (min)", y = "Precursor IDs") +
      theme_bw(base_size = 12) +
      theme(strip.background = element_rect(fill = "grey90"),
            legend.position = "right",
            legend.text = element_text(size = 7))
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
