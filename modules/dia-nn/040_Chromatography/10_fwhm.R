init <- function() {
  
  type <- 'plot'
  box_title <- 'FWHM'
  help_text <- 'Estimated FWHM of identified precursors. Serves as an indication of peak shape.'
  source_file <- 'report'
  
  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv or report.parquet')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    validate(need('FWHM' %in% colnames(data()[['report']]),
                  paste0('FWHM column not found. This feature requires DIA-NN 2.0.2 or later.')))
  }

  
  .plotdata <- function(data, input) {

    report <- data()[['report']][,c('Raw.file', 'FWHM', 'Precursor.Id')] #FWHM is supported by diann2.0.2

    plotdata <- report[report$FWHM > 0,]
    plotdata$FWHM <- plotdata$FWHM * 60


    # Thresholding data at 1 and 99th percentiles
    ceiling <- quantile(plotdata$FWHM, probs=.99, na.rm = TRUE)
    floor <- quantile(plotdata$FWHM, probs=.01, na.rm = TRUE)
    
    plotdata <- dplyr::filter(plotdata, is.finite(FWHM))
    
    plotdata[plotdata$FWHM >= ceiling, 2] <- ceiling
    plotdata[plotdata$FWHM <= floor, 2] <- floor
    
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

    ggplot(plotdata, aes(x=FWHM)) +
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val, scales = scales_val) +
      stat_bin(aes(y=..count..), size = 0.8, bins=100,position = "identity",geom="step")+
      coord_flip() +
      xlim(mean(plotdata$FWHM) - (sd(plotdata$FWHM)), mean(plotdata$FWHM) + (sd(plotdata$FWHM))) +
      labs(x='FWHM (secs)', y='Number of Precursors') +
      scale_color_manual(values=c(custom_colors[[1]], custom_colors[[6]]))+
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

