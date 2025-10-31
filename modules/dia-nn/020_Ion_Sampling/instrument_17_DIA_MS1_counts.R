init <- function() {
  
  type <- 'plot'
  box_title <- 'Channel-wise MS1 Copy Number for Precursors'
  help_text <- 'Plotting the MS1 copy numbers for all precursors associated with one of the defined channels. The copy numbers are calculated using the signal-to-noise ratio as described in Derks et al. 2022. By default, a resolution of 70,000 is used during preprocessing. It can be changed with the –resolution parameter.'
  source_file <- 'report'
  
  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.txt')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['report']][,c('Raw.file','Precursor.Id', 'Copy.Number')]
    plotdata <- translate_diann_channel_format(plotdata, columns = c("Precursor.Id"))
    plotdata <- separate_channel_info(plotdata)

    plotdata$Intensity <- log10(plotdata$Copy.Number)
    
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

    
    ggplot(plotdata, aes(x=Intensity, color = Label)) + 
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
 
                 scales = scales_val) + 
      
      stat_bin(aes(y=..count..), size = 0.8, bins=100,position = "identity",geom="step")+

      
      coord_flip() + 
      labs(x=expression(bold('Log'[10]*' Copy Number')), y='Number of Precursors') +
      scale_fill_manual(name = "", values = custom_colors)+
      scale_color_manual(name = "", values = custom_colors)+
      theme(legend.position = "bottom")+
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
