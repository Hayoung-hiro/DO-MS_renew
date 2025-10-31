init <- function() {
  
  type <- 'plot'
  box_title <- 'MS1 Fill Time Distribution'
  help_text <- 'Histogram showing the distribution of all MS1 fill times.'
  source_file <- 'report'
  
  .validate <- function(data, input) {
    validate(need(data()[['fill_times']],paste0('Upload fill_times.txt')))
  }
  
  .plotdata <- function(data, input) {
    plotdata <- data()[['fill_times']]
    
    plotdata <- plotdata[plotdata$RT.Start > config[['RT.Start']], ]
    
    plotdata <- plotdata %>% 
      filter(Ms.Level == 1)
    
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

    
    hist_bins <- 15
    
    maxFT <- max(plotdata$Fill.Time)
    minFT <- min(plotdata$Fill.Time)
    rangeFT <- maxFT - minFT
    minFT <- minFT - rangeFT/(15)
    maxFT <- maxFT + rangeFT/(15)
    
    ggplot(plotdata) + 
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val,
 
                 scales = scales_val) + 
      xlim(minFT, maxFT) +
      geom_histogram(aes(x=Fill.Time), bins=15, fill=custom_colors[[6]])+
      labs(x='Fill times in ms', y=' Number of Scans') + 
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
    box_width=12,
    plot_height=300, # pixels
    dynamic_width=300,
    dynamic_width_base=50
  ))
}
