init <- function() {
  
  type <- 'plot'
  box_title <- 'MS1 Intensity summed over all Channels.'
  help_text <- 'Plotting the MS1 intensity for all precursors summed over all channels.'
  source_file <- 'report'
  
  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.txt')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    
  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['report']][,c('Raw.file', 'Ms1.Area', 'Precursor.Id','Label' )]

    

    
    plotdata %>% 
      group_by(Raw.file, Precursor.Id) %>% 
        summarise(Ms1.Area = sum(Ms1.Area), .groups = "drop")
    
    plotdata <- dplyr::filter(plotdata, Ms1.Area>0)
    plotdata$Intensity <- log10(plotdata$Ms1.Area)
    
    # Thresholding data at 1 and 99th percentiles
    ceiling <- quantile(plotdata$Intensity, probs=.99, na.rm = TRUE)
    floor <- quantile(plotdata$Intensity, probs=.01, na.rm = TRUE)
    
    plotdata <- dplyr::filter(plotdata, is.finite(Intensity))
    if(nrow(plotdata) > 0){
      plotdata[plotdata$Intensity >= ceiling, 2] <- ceiling
      plotdata[plotdata$Intensity <= floor, 2] <- floor
    }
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

    medianData = plotdata %>% group_by(Raw.file) %>%
      summarise(median = median(Intensity), .groups = "drop")


    ggplot(plotdata, aes(Intensity)) +
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
                 scales = scales_val) + 
      geom_histogram(bins=50, fill=custom_colors[[6]]) + 
      coord_flip() + 
      labs(x=expression(bold('Log'[10]*' Precursor Intensity')), y='Number of Precursors') +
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
