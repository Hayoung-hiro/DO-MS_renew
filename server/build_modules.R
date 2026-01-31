#########################################################
###                                                   ###
### BUILD MODULES                                     ###
### Load modules and tabs. Attach functionality and   ###
### define the UI layout                              ###
###                                                   ###
#########################################################

# attach module outputs/buttons to functions
attach_module_outputs <- function(input, output, filtered_data, exp_sets) {

  # Create debounced reactive values for plot settings to prevent excessive re-rendering
  # These will only trigger plot updates 500ms after user stops changing values
  figure_title_font_size_d <- debounce(reactive(input$figure_title_font_size), 500)
  figure_axis_font_size_d <- debounce(reactive(input$figure_axis_font_size), 500)
  figure_facet_font_size_d <- debounce(reactive(input$figure_facet_font_size), 500)
  figure_line_width_d <- debounce(reactive(input$figure_line_width), 500)
  facet_grid_nrow_d <- debounce(reactive(input$facet_grid_nrow), 500)
  facet_grid_ncol_d <- debounce(reactive(input$facet_grid_ncol), 500)
  ppi_d <- debounce(reactive(input$ppi), 500)
  download_figure_width_d <- debounce(reactive(input$download_figure_width), 500)
  download_figure_height_d <- debounce(reactive(input$download_figure_height), 500)

  # helper function to generate figure widths for figures with dynamic widths
  dynamic_fig_width <- function(num_exps, width_per_exp) {
    # convert initial dynamic width (in pixels) to inches using PPI
    width_per_exp <- width_per_exp / input$ppi

    return(ceiling((width_per_exp * num_exps) + 1))
  }
  
  # helper function to download figure
  download_figure <- function(module, format) { function(file) {

    # create progress bar
    progress <- shiny::Progress$new()
    on.exit(progress$close())
    progress$set(message='Generating Figure...', value=0)

    # use dynamic width, based on number of experiments
    fig_width <- input$download_figure_width
    if(!is.null(module$dynamic_width)) {
      fig_width <- dynamic_fig_width(isolate(length(exp_sets())), module$dynamic_width)
    }

    # IMPORTANT: Generate plot inside reactive context
    # We must call filtered_data() to get actual data, not the reactive expression
    plot_obj <- isolate({
      module$plot_func(filtered_data, input)
    })

    ggsave(filename=file, plot=plot_obj,
           device=format,
           units=input$download_figure_units,
           width=fig_width,
           height=input$download_figure_height,
           dpi=input$ppi)

    # finish progress bar
    progress$inc(1, detail='')
  }}
  
  # helper function to download data
  download_data <- function(module) { function(file) {
    # create progress bar
    progress <- shiny::Progress$new()
    on.exit(progress$close())
    progress$set(message='Gathering Data...', value=0)
    
    module$validate_func(filtered_data, input)
    plotdata <- module$plotdata_func(filtered_data, input)
    # TODO: options to configure output format (CSV, delimeters, quotes, etc)
    write_tsv(plotdata, file=file)
    
    # finish progress bar
    progress$inc(1, detail='')
  }}
  
  # load each module from the module list via. callModule
  # each module is loaded by passing the moduleFunc field of the module
  # data is only in one reactive named list -- passing in filtered_data
  #
  # need local({}) to isolate each instance of the for loop - or else the output
  # of each iteration will default to to the last one.
  # see: https://gist.github.com/wch/5436415/
  
  for(t in 1:length(tabs)) { for(m in 1:length(modules[[t]])) { local({
    
    # need to create copies of these indices in the local environment
    # otherwise, the indices will be frozen for each iteration, only generating the last one
    .t <- t; .m <- m
    
    module <- modules[[.t]][[.m]]
    ns <- NS(module$id)
    
    # simple table output, no javascript
    if(module$type == 'table') {
      output[[ns('table')]] <- renderTable({
        filtered_data()  # Force reactive dependency
        .df <- module$plot_func(filtered_data, input)
        .df <- .df %>%
          dplyr::mutate_all(sanitize_text_output) %>%
          dplyr::rename_all(sanitize_text_output)
        .df
      })
      output[[ns('plot.ui')]] <- renderUI({
        tableOutput(ns('table'))
      })
    }

    # datatable (from DT package)
    else if (module$type == 'datatable') {
      # pull datatable options (customization) from module def
      datatable_options <- module$datatable_options
      if(is.null(datatable_options)) datatable_options <- list() # set to empty if not defined

      output[[ns('table')]] <- renderDataTable({
        filtered_data()  # Force reactive dependency
        .df <- module$plot_func(filtered_data, input)
        .df <- .df %>%
          dplyr::mutate_all(sanitize_text_output) %>%
          dplyr::rename_all(sanitize_text_output)
        .df
      }, options=datatable_options)
      output[[ns('plot.ui')]] <- renderUI({
        dataTableOutput(ns('table'), width='100%', height='auto')
      })
    }

    # plain, unformatted text output
    else if (module$type == 'text') {
      output[[ns('text')]] <- renderText({
        filtered_data()  # Force reactive dependency
        sanitize_text_output(
          module$plot_func(filtered_data, input)
        )
      })
      output[[ns('plot.ui')]] <- renderUI({
        verbatimTextOutput(ns('text'))
      })
    }
    
    # plot output (image/plot object/ggplot object)
    else if (module$type == 'plot') {
      output[[ns('plot')]] <- renderPlot({
        # Force reactive dependency on all plot settings by reading them explicitly
        # This ensures plots update when any setting changes

        # Facet grid settings (debounced to prevent excessive re-rendering)
        facet_grid_nrow_d()
        facet_grid_ncol_d()
        input$facet_grid_scales  # No debounce for dropdown (instant change)

        # Figure display options (debounced)
        figure_title_font_size_d()
        figure_axis_font_size_d()
        figure_facet_font_size_d()
        figure_line_width_d()
        input$figure_show_grid  # No debounce for checkbox (instant change)

        # Figure download options (debounced)
        input$download_figure_units  # No debounce for dropdown
        download_figure_width_d()
        download_figure_height_d()

        # PPI setting (debounced)
        ppi_d()

        # CRITICAL: Call exp_sets() and filtered_data() to establish reactive dependencies
        # This ensures plot updates when Exp_Sets or other filters change
        # We MUST call these to force Shiny to track changes
        exp_sets()
        filtered_data()

        # Pass the reactive expression itself (not the value) to module
        module$plot_func(filtered_data, input)
      })
      output[[ns('plot.ui')]] <- renderUI({
        
        # use dynamic width, based on number of experiments
        # INCREASED multiplier from 0.5 to 1.2 for larger plots
        plot_width <- '100%'
        if(!is.null(module$dynamic_width)) {
          if(!is.null(exp_sets())) {

            num_files <- length(exp_sets())
            plot_width <- (num_files * module$dynamic_width * 1.2) + 100

            # add dynamic_width_base
            if(!is.null(module$dynamic_width_base)) {
              plot_width <- plot_width + module$dynamic_width_base
            } else {
              # by default add 300px (increased from 150px)
              plot_width <- plot_width + 300
            }
            plot_width <- paste0(plot_width, 'px')

          } else plot_width='600px' # default width when no data is loaded (increased from 400px)
        }
        
        # pull plot height from module def. if null, default to 700px for better visibility
        plot_height <- module$plot_height
        if(is.null(plot_height)) plot_height <- 700

        plotOutput(ns('plot'), width=plot_width, height=paste0(plot_height, 'px'))
      })
      
    }
    
    output[[ns('downloadPDF')]] <- downloadHandler(
      filename=function() { paste0(gsub('\\s', '_', module$box_title), '.pdf') },
      content=download_figure(module, 'pdf')
    )
    
    output[[ns('downloadPNG')]] <- downloadHandler(
      filename=function() { paste0(gsub('\\s', '_', module$box_title), '.png') },
      content=download_figure(module, 'png')
    )
    
    output[[ns('downloadData')]] <- downloadHandler(
      filename=function() { paste0(gsub('\\s', '_', module$box_title), '.txt') },
      content=download_data(module)
    )
  }) }}
}


plot_footer <- function(ns) {
  # only display the below buttons when the plot is displayed
  # (i.e. the required data is loaded)
  conditionalPanel(
    condition=paste0('output[\"', ns('plot'),'\"] != undefined'),
    div(class='row', style='height:30px',
        column(width=4, downloadButtonFixed(ns('downloadPDF'), label='PDF')),
        column(width=4, downloadButtonFixed(ns('downloadPNG'), label='PNG')),
        column(width=4, downloadButtonFixed(ns('downloadData'), label='Data'))
    )
  )
}

table_footer <- function(ns) {
  conditionalPanel(
    condition=paste0('output[\"', ns('table'),'\"] != undefined'),
    div(class='row', style='height:30px',
        column(width=12, downloadButtonFixed(ns('downloadData'), label='Data'))
    )
  )
}

no_footer <- function(ns) { div(class='empty-footer') }


render_modules <- function(input, output) {
  # need local({}) to isolate each instance of the for loop - or else the output
  # of each iteration will default to to the last one.
  # see: https://gist.github.com/wch/5436415/
  for(t in 1:length(tabs)) { local({
    
    # need to create copies of these indices in the local environment
    # otherwise, the indices will be frozen for each iteration, only generating the last one
    .t <- t
    tab <- tabs[.t]
    modules_in_tab <- modules[[.t]]
    
    plots <- lapply(modules_in_tab, function(module) {
      ns <- NS(module$id)
      
      # derive box height from plot height from module def. if null, default to 700px for better visibility
      plot_height <- module$plot_height
      if(is.null(plot_height)) plot_height <- 700
      box_height <- plot_height + 35 # add footer_height (30px) + padding to hide vertical scroll bar (5px)
      
      # pull box width from module def. if null, default to 6 (50%)
      box_width <- module$box_width
      if(is.null(box_width)) box_width <- 6
      box_width <- round(box_width) # enforce integer
      if(box_width < 1) box_width <- 1; if(box_width > 12) box_width <- 12 # enforce limits (1-12)
      
      # instead of using box() as provided by shinydashboard,
      # we're going to hack in a similar div since we have to shove in additional elements
      # taken from: https://github.com/rstudio/shinydashboard/blob/master/R/boxes.R
      return(div(class=paste0('col-sm-', box_width), div(class='box box-solid', style='',
        # header
        div(class='box-header',
          h3(class='box-title', module$box_title),
           
            # tooltip information:
            # https://getbootstrap.com/docs/3.3/javascript/#tooltips
            
            tags$button(class='btn btn-secondary tooltip-btn', 
                       `data-toggle`='tooltip', `data-placement`='right', title=module$help_text,
                       icon('question-sign', lib='glyphicon')  
            ),
           
            div(class='box-tools pull-right',
                tags$button(class='btn btn-box-tool', `data-widget`='collapse', shiny::icon('minus'))
          )
        ),
        div(class='box-body plot-module-body', style=paste0('height:', box_height, 'px;'),
          uiOutput(ns('plot.ui'))
        ),
        div(class='box-footer', 
          switch(module$type,
                 plot=plot_footer(ns),
                 table=table_footer(ns),
                 datatable=table_footer(ns),
                 text=no_footer(ns))
        )
      )))
    })
    output[[tab]] <- renderUI(plots)
  }) }
}