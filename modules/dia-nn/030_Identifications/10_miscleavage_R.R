init <- function() {

  type <- 'plot'
  box_title <- 'Miscleavage Rate (R), PEP < 0.01'
  help_text <- 'Plotting frequency of arginine miscleavages in confidently identified precursors.'
  source_file <- 'report'

  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.txt')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
  }

  .get_internal_occurence <- function(string, char){
    occurence <- str_count(string, pattern = paste0(char,"."))
    occurence_w_proline <- str_count(string, pattern = paste0(char,"P"))
    return(occurence-occurence_w_proline)
  }

  .plotdata <- function(data, input) {
    plotdata <- data()[['report']][,c('Raw.file', 'Stripped.Sequence', 'PEP','Ms1.Area')]
    plotdata <- plotdata[plotdata$PEP<0.01, ]
    plotdata <- plotdata[plotdata$Ms1.Area>0, ]

    plotdata$Missed.cleavages = sapply(plotdata$Stripped.Sequence, .get_internal_occurence, char="R")

    plotdata <- plotdata %>%
      dplyr::group_by(Raw.file, Missed.cleavages) %>%
      dplyr::tally()

    return(plotdata)
  }

  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    plotdata <- plotdata %>% dplyr::filter(!is.na(Missed.cleavages))

    validate(need((nrow(plotdata) > 1), paste0('No Rows selected')))

    # Get facet grid settings - read input values directly to ensure reactive dependency


    nrow_val <- if(!is.null(input$facet_grid_nrow) && input$facet_grid_nrow > 0) input$facet_grid_nrow else NULL


    ncol_val <- if(!is.null(input$facet_grid_ncol) && input$facet_grid_ncol > 0) input$facet_grid_ncol else NULL


    scales_val <- if(!is.null(input$facet_grid_scales)) input$facet_grid_scales else 'free_x'


    ggplot(plotdata, aes(x=factor(Missed.cleavages), y=n, fill=factor(Missed.cleavages), colour=factor(Missed.cleavages))) +
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
                 scales = scales_val) +
      geom_bar(stat="identity", alpha=0.7) +
      labs(x='Missed R Cleavages', y='Count') +
      theme_base(input=input, show_legend=T)+
      theme_diann(input=input, show_legend=T) +
      scale_fill_manual(name = "", values = custom_colors)+
      scale_color_manual(name = "", values = custom_colors)+
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            legend.position = "bottom")
  }

  return(list(
    type=type,
    box_title=box_title,
    help_text=help_text,
    source_file=source_file,
    validate_func=.validate,
    plotdata_func=.plotdata,
    plot_func=.plot,
    dynamic_width=200,
    dynamic_width_base=50
  ))
}
