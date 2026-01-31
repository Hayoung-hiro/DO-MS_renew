init <- function() {

  type <- 'plot'
  box_title <- 'RT Deviation from Mean'
  help_text <- 'Mean absolute RT deviation from group average for top 500 most consistent precursors. Detects RT drift or calibration issues.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('RT' %in% colnames(data()[['report']]) & 'Precursor.Id' %in% colnames(data()[['report']]),
                  paste0('RT and Precursor.Id columns required')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']][, c('Raw.file', 'Precursor.Id', 'RT')]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))
    report$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", report$Raw.file))
    report$Run_short <- paste0(substr(report$Condition, 1, 1),
                               gsub("min", "", report$Gradient), "_R", report$Replicate)

    # Select top precursors (by frequency across runs)
    precursor_freq <- report %>%
      dplyr::group_by(Precursor.Id) %>%
      dplyr::summarise(n_runs = length(unique(Raw.file)), .groups = "drop")

    top_precursors <- precursor_freq %>%
      dplyr::filter(n_runs >= 20) %>%
      dplyr::arrange(dplyr::desc(n_runs)) %>%
      dplyr::slice_head(n = 500) %>%
      dplyr::pull(Precursor.Id)

    rt_subset <- report[report$Precursor.Id %in% top_precursors, ]

    # Calculate mean RT per precursor within gradient
    rt_stats <- rt_subset %>%
      dplyr::group_by(Precursor.Id, Gradient) %>%
      dplyr::summarise(mean_RT = mean(RT, na.rm = TRUE), .groups = "drop")

    rt_subset <- dplyr::left_join(rt_subset, rt_stats, by = c("Precursor.Id", "Gradient"))
    rt_subset$RT_deviation <- rt_subset$RT - rt_subset$mean_RT

    # Summarize deviation per run
    plotdata <- rt_subset %>%
      dplyr::group_by(Run_short, Condition, Gradient, Replicate) %>%
      dplyr::summarise(
        mean_abs_deviation = mean(abs(RT_deviation), na.rm = TRUE),
        .groups = "drop"
      )

    plotdata$Run_short <- factor(plotdata$Run_short,
      levels = unique(plotdata$Run_short[order(plotdata$Condition, plotdata$Gradient, plotdata$Replicate)]))

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = Run_short, y = mean_abs_deviation, fill = Condition)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
      facet_wrap(~Gradient, scales = "free_x", nrow = 1,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "RT Deviation from Mean (Top 500 Precursors)",
           subtitle = "Lower = better RT alignment | Red line = 0.5 min threshold",
           x = "Run", y = "Mean Absolute RT Deviation (min)") +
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
