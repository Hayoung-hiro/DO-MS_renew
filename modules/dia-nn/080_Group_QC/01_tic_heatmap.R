init <- function() {

  type <- 'plot'
  box_title <- 'TIC Heatmap by Group'
  help_text <- 'Displays Total Ion Current (TIC) as heatmap across retention time, grouped by experimental condition and gradient length.'
  source_file <- 'tic'

  .validate <- function(data, input) {
    validate(need(data()[['tic']], paste0('Upload tic.tsv')))
    validate(need((nrow(data()[['tic']]) > 1), paste0('No Rows selected')))
  }

  .plotdata <- function(data, input) {
    tic <- data()[['tic']]

    # Assign groups based on Run name patterns
    tic$Condition <- ifelse(grepl("Control|20251030", tic$Raw.file), "Control",
                            ifelse(grepl("Test|20251105", tic$Raw.file), "Test", NA))

    tic$Gradient <- ifelse(grepl("_30_|_30min", tic$Raw.file), "30min",
                           ifelse(grepl("_60_|_60min", tic$Raw.file), "60min",
                                  ifelse(grepl("_90_|_90min", tic$Raw.file), "90min", NA)))

    tic$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", tic$Raw.file))

    tic$Group <- paste0(tic$Condition, "_", tic$Gradient)

    # Create short run names
    tic$Run_short <- paste0(substr(tic$Condition, 1, 1),
                            gsub("min", "", tic$Gradient), "_R", tic$Replicate)

    # Bin retention time
    tic$RT_bin <- round(tic$Retention.time)

    # Aggregate TIC
    plotdata <- tic %>%
      dplyr::group_by(Run_short, Condition, Gradient, RT_bin) %>%
      dplyr::summarise(TIC = sum(TIC, na.rm = TRUE), .groups = "drop")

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

    ggplot(plotdata, aes(x = RT_bin, y = Run_short, fill = log10(TIC + 1))) +
      geom_tile() +
      facet_wrap(~Gradient, scales = "free_y", ncol = 3,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_viridis_c(name = "log10(TIC)", option = "plasma") +
      labs(title = "TIC Heatmap by Experimental Group",
           subtitle = "Compare TIC patterns across runs within each gradient",
           x = "Retention Time (min)", y = "Run") +
      theme_bw(base_size = 12) +
      theme(axis.text.y = element_text(size = 8),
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
    plot_height=600,
    dynamic_width=300,
    dynamic_width_base=50
  ))
}
