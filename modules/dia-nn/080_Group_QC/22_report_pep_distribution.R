init <- function() {

  type <- 'plot'
  box_title <- 'PEP Distribution by Group'
  help_text <- 'Distribution of Posterior Error Probability (PEP) values across groups. Left shift indicates better identification quality.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('PEP' %in% colnames(data()[['report']]),
                  paste0('PEP column not found')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']][, c('Raw.file', 'PEP')]

    report <- report[report$PEP > 0, ]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))

    report$log10_PEP <- log10(report$PEP)
    report$Gradient <- factor(report$Gradient, levels = c("30min", "60min", "90min"))

    return(report)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = log10_PEP, fill = Condition)) +
      geom_density(alpha = 0.5) +
      geom_vline(xintercept = log10(0.01), color = "red", linetype = "dashed") +
      facet_wrap(~Gradient, ncol = 3,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "PEP Distribution by Group",
           subtitle = "Red line = PEP 0.01 threshold | Left shift = better quality",
           x = expression(log[10](PEP)), y = "Density") +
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
    plot_height=350
  ))
}
