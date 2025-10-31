init <- function() {
  
  type <- 'plot'
  box_title <- 'Isotopic Peaks Identified per Feature'
  help_text <- 'The number of isotopic peaks identified is shown for features detected in the Dinosaur search.'
  source_file <- 'features'
  
  .validate <- function(data, input) {
    validate(need(data()[['features']], paste0('Please provide a features.tsv file')))
  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['features']][,c('Raw.file', 'mz', 'rtStart','charge','rtApex','rtEnd','nIsotopes')]
    
    plotdata$nIsotopes[plotdata$nIsotopes > 5] <- 5
    
    plotdata <- plotdata %>%
      dplyr::group_by(Raw.file, nIsotopes) %>%
      dplyr::tally()
    
    return(plotdata)
  }
  
  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)
    validate(need((nrow(plotdata) > 1), paste0('No Rows selected')))

    # Get facet grid settings - read input values directly to ensure reactive dependency


    nrow_val <- if(!is.null(input$facet_grid_nrow) && input$facet_grid_nrow > 0) input$facet_grid_nrow else NULL


    ncol_val <- if(!is.null(input$facet_grid_ncol) && input$facet_grid_ncol > 0) input$facet_grid_ncol else NULL


    scales_val <- if(!is.null(input$facet_grid_scales)) input$facet_grid_scales else 'free_x'

    
    maxIsotopes <- max(plotdata$nIsotopes)

    ggplot(plotdata, aes(x=factor(nIsotopes), y=n, fill=factor(nIsotopes), colour=factor(nIsotopes))) +
      geom_col(alpha=0.7) +
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
                 scales = scales_val) +
      labs(x='Number of Isotopic Peaks', y='Features identified', fill='Isotopes', colour='Isotopes') +
      scale_fill_manual(values = custom_colors)+
      scale_color_manual(values = custom_colors)+
      theme_diann(input=input, show_legend=T) +
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            legend.position = "bottom") +
      guides(fill = guide_legend(override.aes = list(color = NA)),
             color = 'none',
             shape = 'none') 

    
    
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
