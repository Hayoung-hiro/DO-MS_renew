# DO-MS Module Pattern Reference

## Overview

DO-MS (Data-driven Optimization of Mass Spectrometry) uses a modular Shiny architecture where each visualization module is a self-contained R script with a standardized `init()` function pattern.

## Module Structure

### Directory Organization
```
modules/
└── {mode}/                    # e.g., dia-nn, max_quant
    └── {NNN}_{TabName}/       # e.g., 020_Ion_Sampling, 080_Group_QC
        └── {NN}_{module_name}.R  # e.g., 01_tic_heatmap.R
```

- Tab folders are sorted by numeric prefix (e.g., `020_`, `030_`)
- Module files are sorted by numeric prefix within tabs
- Folders/files starting with `__` are ignored (commented out)

### Core init() Function Pattern

```r
init <- function() {

  # === METADATA ===
  type <- 'plot'              # 'plot' or 'table'
  box_title <- 'Module Title' # Displayed in UI header
  help_text <- 'Description'  # Tooltip/help text
  source_file <- 'report'     # 'report', 'tic', 'fill_times', 'features', etc.

  # === VALIDATION FUNCTION ===
  .validate <- function(data, input) {
    validate(need(data()[['report']], paste0('Upload report.tsv')))
    validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))
    # Optional: validate specific columns
    validate(need('ColumnName' %in% colnames(data()[['report']]),
                  paste0('ColumnName not found. Requires DIA-NN 2.0.2+')))
  }

  # === DATA PROCESSING FUNCTION ===
  .plotdata <- function(data, input) {
    # Access reactive data
    plotdata <- data()[['report']][, c('Raw.file', 'Column1', 'Column2')]

    # Data transformations
    plotdata <- plotdata %>%
      dplyr::filter(Column1 > 0) %>%
      dplyr::group_by(Raw.file) %>%
      dplyr::summarise(mean_val = mean(Column1), .groups = "drop")

    return(plotdata)
  }

  # === PLOT FUNCTION ===
  .plot <- function(data, input) {
    .validate(data, input)
    plotdata <- .plotdata(data, input)

    validate(need((nrow(plotdata) > 1), paste0('No Rows selected')))

    # Facet grid settings from input
    nrow_val <- if(!is.null(input$facet_grid_nrow) && input$facet_grid_nrow > 0)
                   input$facet_grid_nrow else NULL
    ncol_val <- if(!is.null(input$facet_grid_ncol) && input$facet_grid_ncol > 0)
                   input$facet_grid_ncol else NULL
    scales_val <- if(!is.null(input$facet_grid_scales))
                     input$facet_grid_scales else 'free_x'

    # ggplot construction
    ggplot(plotdata, aes(x = x_var, y = y_var)) +
      facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val, scales = scales_val) +
      geom_line() +
      labs(x = 'X Label', y = 'Y Label') +
      theme_diann(input = input, show_legend = TRUE)
  }

  # === RETURN MODULE CONFIGURATION ===
  return(list(
    type = type,
    box_title = box_title,
    help_text = help_text,
    source_file = source_file,
    validate_func = .validate,
    plotdata_func = .plotdata,
    plot_func = .plot,
    # Optional layout parameters
    box_width = 12,           # Bootstrap grid width (1-12)
    plot_height = 700,        # Fixed height in pixels
    dynamic_width = 200,      # Width per facet
    dynamic_width_base = 50,  # Base width
    report_plot_width = 12,   # PDF report width (inches)
    report_plot_height = 8    # PDF report height (inches)
  ))
}
```

## Key Patterns

### 1. Data Access Pattern
```r
# Reactive data access via data()[[source_file]]
report <- data()[['report']]
tic <- data()[['tic']]
fill_times <- data()[['fill_times']]
features <- data()[['features']]
```

### 2. Validation Pattern
```r
.validate <- function(data, input) {
  # Check data exists
  validate(need(data()[['report']], paste0('Upload report.tsv')))

  # Check row count
  validate(need((nrow(data()[['report']]) > 1), paste0('No Rows selected')))

  # Check required columns
  validate(need('FWHM' %in% colnames(data()[['report']]),
                paste0('FWHM column not found.')))

  # Check config settings
  validate(need(config[['RT.Start']],
                paste0('Please specify RT.Start in settings')))
}
```

### 3. Facet Grid Integration
```r
# Read facet settings from Shiny input
nrow_val <- if(!is.null(input$facet_grid_nrow) && input$facet_grid_nrow > 0)
               input$facet_grid_nrow else NULL
ncol_val <- if(!is.null(input$facet_grid_ncol) && input$facet_grid_ncol > 0)
               input$facet_grid_ncol else NULL
scales_val <- if(!is.null(input$facet_grid_scales))
                 input$facet_grid_scales else 'free_x'

# Apply in ggplot
facet_wrap(~Raw.file, nrow = nrow_val, ncol = ncol_val, scales = scales_val)
```

### 4. Theme Pattern
```r
# Use DO-MS theme with input controls
theme_diann(input = input, show_legend = TRUE)

# Or standard ggplot2 theme
theme_bw(base_size = 12) +
theme(
  axis.text.x = element_text(angle = 45, hjust = 1),
  strip.background = element_rect(fill = "grey90"),
  legend.position = "right"
)
```

### 5. Color Scales
```r
# Viridis for continuous
scale_fill_viridis_c(name = "Value", option = "plasma")
scale_fill_viridis(discrete = FALSE)

# Custom colors (defined in global)
scale_color_manual(values = c(custom_colors[[1]], custom_colors[[6]]))

# Gradient colors for ranking
cc <- scales::seq_gradient_pal('red', 'blue', 'Lab')(seq(0, 1, length.out = n))
```

### 6. Config Access
```r
# Access global config from settings.yaml
rt_start <- config[['RT.Start']]
rt_end <- config[['RT.End']]
```

## Data Sources

| source_file | File | Key Columns |
|-------------|------|-------------|
| report | report.tsv | Raw.file, PEP, Q.Value, RT, Precursor.Id, Protein.Group, ... |
| tic | tic.tsv | Raw.file, Retention.time, MZ, TIC |
| fill_times | fill_times.tsv | Raw.file, Fill.Time, RT.Start, Window.Width, ... |
| features | features.tsv | Raw.file, RT.Start, RT.Stop, Charge, Intensity, ... |

## Module Output Options

```r
return(list(
  # Required
  type = 'plot',           # or 'table'
  box_title = 'Title',
  help_text = 'Description',
  source_file = 'report',
  validate_func = .validate,
  plotdata_func = .plotdata,
  plot_func = .plot,       # or table_func for type='table'

  # Optional - Layout
  box_width = 12,          # 1-12 (Bootstrap grid)
  plot_height = 700,       # pixels

  # Optional - Dynamic sizing
  dynamic_width = 200,     # pixels per facet panel
  dynamic_width_base = 50, # base pixels

  # Optional - Report export
  report_plot_width = 12,  # inches
  report_plot_height = 8   # inches
))
```

## Group-Based Analysis Pattern

For experimental group comparisons:

```r
# Assign groups from filename patterns
data$Condition <- ifelse(grepl("Control|20251030", data$Raw.file), "Control",
                         ifelse(grepl("Test|20251105", data$Raw.file), "Test", NA))

data$Gradient <- ifelse(grepl("_30_|_30min", data$Raw.file), "30min",
                        ifelse(grepl("_60_|_60min", data$Raw.file), "60min",
                               ifelse(grepl("_90_|_90min", data$Raw.file), "90min", NA)))

data$Replicate <- as.numeric(gsub(".*_R([0-9]+).*", "\\1", data$Raw.file))

data$Group <- paste0(data$Condition, "_", data$Gradient)

# Short run labels
data$Run_short <- paste0(substr(data$Condition, 1, 1),
                         gsub("min", "", data$Gradient), "_R", data$Replicate)
```

## Best Practices

1. **Keep .plotdata pure**: No plotting logic, only data transformation
2. **Validate early**: Check data availability before processing
3. **Use dplyr pipes**: Consistent with existing codebase style
4. **Support facet controls**: Allow users to customize grid layout
5. **Document column requirements**: Clear error messages for missing columns
6. **Return list with all options**: Even if using defaults

## Example: Complete Module

See `modules/dia-nn/080_Group_QC/01_tic_heatmap.R` for a complete working example.
