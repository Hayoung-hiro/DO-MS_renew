init <- function() {

  type <- 'plot'
  box_title <- 'TIC Outlier Detection'
  help_text <- 'Identifies runs with TIC profiles that deviate significantly from the group mean. Uses Z-score across retention time.'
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
    tic$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", tic$Raw.file))
    tic$Group <- paste0(tic$Condition, "_", tic$Gradient)
    tic$Run_short <- paste0(substr(tic$Condition, 1, 1),
                            gsub("min", "", tic$Gradient), "_R", tic$Replicate)
    tic$RT_bin <- round(tic$Retention.time)

    # Run-level TIC
    run_tic <- tic %>%
      dplyr::group_by(Raw.file, Run_short, Group, Condition, Gradient, RT_bin) %>%
      dplyr::summarise(TIC = sum(TIC, na.rm = TRUE), .groups = "drop")

    # Group mean and SD
    group_stats <- run_tic %>%
      dplyr::group_by(Group, RT_bin) %>%
      dplyr::summarise(
        mean_tic = mean(TIC, na.rm = TRUE),
        sd_tic = sd(TIC, na.rm = TRUE),
        .groups = "drop"
      )

    # Calculate Z-score per run
    run_tic <- dplyr::left_join(run_tic, group_stats, by = c("Group", "RT_bin"))
    run_tic$z_score <- (run_tic$TIC - run_tic$mean_tic) / run_tic$sd_tic
    run_tic$z_score[!is.finite(run_tic$z_score)] <- 0

    # Summarize deviation per run
    plotdata <- run_tic %>%
      dplyr::group_by(Run_short, Group, Condition, Gradient) %>%
      dplyr::summarise(
        mean_abs_z = mean(abs(z_score), na.rm = TRUE),
        max_abs_z = max(abs(z_score), na.rm = TRUE),
        pct_outlier = sum(abs(z_score) > 2, na.rm = TRUE) / dplyr::n() * 100,
        .groups = "drop"
      )

    plotdata$Gradient <- factor(plotdata$Gradient, levels = c("30min", "60min", "90min"))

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

    ggplot(plotdata, aes(x = Run_short, y = mean_abs_z, fill = Condition)) +
      geom_bar(stat = "identity") +
      geom_hline(yintercept = 1, linetype = "dashed", color = "orange") +
      geom_hline(yintercept = 2, linetype = "dashed", color = "red") +
      facet_wrap(~Gradient, scales = "free_x", nrow = 1,
                 labeller = labeller(Gradient = c("30min" = "30 min", "60min" = "60 min", "90min" = "90 min"))) +
      scale_fill_manual(values = c("Control" = "#377EB8", "Test" = "#E41A1C")) +
      labs(title = "TIC Outlier Detection by Run",
           subtitle = "Mean |Z-score| from group mean | Orange = 1 SD, Red = 2 SD thresholds",
           x = "Run", y = "Mean |Z-score|") +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            strip.background = element_rect(fill = "grey90"))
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
