init <- function() {

  type <- 'plot'
  box_title <- 'TIC Variability (CV%) by Group'
  help_text <- 'Coefficient of variation of TIC across retention time within each experimental group. Lower CV indicates better technical reproducibility.'
  source_file <- 'tic'

  .validate <- function(data, input) {
    validate(need(data()[['tic']], paste0('Upload tic.tsv')))
    validate(need((nrow(data()[['tic']]) > 1), paste0('No Rows selected')))
  }

  .plotdata <- function(data, input) {
    tic <- data()[['tic']]

    # Assign groups
    tic$Condition <- ifelse(grepl("Control|20251030", tic$Raw.file), "Control",
                            ifelse(grepl("Test|20251105", tic$Raw.file), "Test", NA))
    tic$Gradient <- ifelse(grepl("_30_|_30min", tic$Raw.file), "30min",
                           ifelse(grepl("_60_|_60min", tic$Raw.file), "60min",
                                  ifelse(grepl("_90_|_90min", tic$Raw.file), "90min", NA)))
    tic$Group <- paste0(tic$Condition, "_", tic$Gradient)
    tic$RT_bin <- round(tic$Retention.time)

    # Calculate CV per group and RT bin
    plotdata <- tic %>%
      dplyr::group_by(Group, Condition, Gradient, RT_bin) %>%
      dplyr::summarise(
        mean_tic = mean(TIC, na.rm = TRUE),
        sd_tic = sd(TIC, na.rm = TRUE),
        cv = sd(TIC, na.rm = TRUE) / mean(TIC, na.rm = TRUE) * 100,
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No data available')))

    ggplot(plotdata, aes(x = RT_bin, y = Group, fill = cv)) +
      geom_tile() +
      facet_wrap(~Gradient, scales = "free", ncol = 3,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_viridis_c(name = "CV%", option = "inferno", limits = c(0, 50),
                           oob = scales::squish) +
      labs(title = "TIC Variability Within Groups",
           subtitle = "Lower CV = better reproducibility | Yellow regions indicate high variability",
           x = "Retention Time (min)", y = "Group") +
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
