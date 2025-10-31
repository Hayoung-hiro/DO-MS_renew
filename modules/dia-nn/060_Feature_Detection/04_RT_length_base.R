init <- function() {
  
  type <- 'plot'
  box_title <- 'Retention Length of Features at Base'
  help_text <- 'Plotting the retention length of identified features at the base.'
  source_file <- 'report'
  
  .validate <- function(data, input) {
    validate(need(data()[['features']], paste0('Please provide a features.tsv file')))
  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['features']][,c('Raw.file', 'mz', 'rtStart','charge','rtApex','rtEnd')]

    # Apply retention time filter as specified in settings.yaml
    plotdata <- plotdata %>% 
      filter(rtStart > config[['RT.Start']]) %>% 
      filter(rtStart < config[['RT.End']])

    plotdata <- dplyr::mutate(plotdata, RT.Length = (rtEnd-rtStart)*60)
    
    
    # Thresholding data at 1 and 99th percentiles
    ceiling <- quantile(plotdata$RT.Length, probs=.99, na.rm = TRUE)
    floor <- quantile(plotdata$RT.Length, probs=.01, na.rm = TRUE)
    
    plotdata <- dplyr::filter(plotdata, is.finite(RT.Length))
    
    plotdata[plotdata$RT.Length >= ceiling, "RT.Length"] <- ceiling
    plotdata[plotdata$RT.Length <= floor, "RT.Length"] <- floor
    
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

    
    ggplot(plotdata, aes(RT.Length)) + 
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
 
                 scales = scales_val) + 
      geom_histogram(bins=50, fill=custom_colors[[6]]) + 
      coord_flip() + 
      labs(x='Retention Lengths at base (sec)', y='Features identified') +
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
