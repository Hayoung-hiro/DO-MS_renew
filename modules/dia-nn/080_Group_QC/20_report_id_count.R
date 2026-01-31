init <- function() {

  type <- 'plot'
  box_title <- 'Precursor IDs by Group'
  help_text <- 'Number of precursor identifications per run, grouped by condition and gradient length. Compare identification depth across experiments.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
  }

  .plotdata <- function(data, input) {
    report <- data()[['report']]

    # Assign groups
    report$Condition <- ifelse(grepl("Control|20251030", report$Raw.file), "Control",
                               ifelse(grepl("Test|20251105", report$Raw.file), "Test", NA))
    report$Gradient <- ifelse(grepl("_30_|_30min", report$Raw.file), "30min",
                              ifelse(grepl("_60_|_60min", report$Raw.file), "60min",
                                     ifelse(grepl("_90_|_90min", report$Raw.file), "90min", NA)))
    report$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", report$Raw.file))

    # Count IDs per run
    plotdata <- report %>%
      dplyr::group_by(Raw.file, Condition, Gradient, Replicate) %>%
      dplyr::summarise(
        n_precursors = dplyr::n(),
        n_proteins = length(unique(Protein.Group)),
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = factor(Replicate), y = n_precursors, fill = Condition)) +
      geom_bar(stat = "identity", position = "dodge", width = 0.7) +
      facet_grid(Condition ~ Gradient,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      scale_y_continuous(labels = scales::comma) +
      labs(title = "Precursor Identifications by Replicate",
           subtitle = "Compare ID depth across conditions and gradient lengths",
           x = "Replicate", y = "Number of Precursor IDs") +
      theme_bw(base_size = 12) +
      theme(strip.background = element_rect(fill = "grey90"),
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
    plot_height=500
  ))
}
