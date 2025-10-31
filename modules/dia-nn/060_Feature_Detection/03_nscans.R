init <- function() {
  
  type <- 'plot'
  box_title <- 'Number of Scans per feature'
  help_text <- 'The number of MS1 scans is shown for all features identified in the Dinosaur search.'
  source_file <- 'features'
  
  .validate <- function(data, input) {
    validate(need(data()[['features']], paste0('Please provide a features.tsv file')))
  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['features']][,c('Raw.file', 'mz', 'rtStart','charge','rtApex','rtEnd','nScans')]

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

    
    
    
    # Thresholding data at 1 and 99th percentiles
    ceiling <- quantile(plotdata$nScans, probs=.99, na.rm = TRUE)
    floor <- quantile(plotdata$nScans, probs=.01, na.rm = TRUE)
    
    plotdata <- dplyr::filter(plotdata, is.finite(nScans))
    
    plotdata[plotdata$nScans >= ceiling, 'nScans'] <- ceiling
    plotdata[plotdata$nScans <= floor, 'nScans'] <- floor
    
    maxScans <- max(plotdata$nScans)
    
    ggplot(plotdata, aes(nScans)) + 
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
 
                 scales = scales_val) + 
      geom_histogram(bins=30, fill=custom_colors[[6]]) + 
      coord_flip() + 
      xlim(0, maxScans) +
      labs(x='Number of Scans', y='Features identified') +
      theme_diann(input=input, show_legend=T)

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
