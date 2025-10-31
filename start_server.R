#!/bin/R

repos <- getOption('repos')
repos['CRAN'] <- 'https://cloud.r-project.org'

options(repos=repos)

library(shiny)

# Enable debugging
options(shiny.error = browser)      # Open debugger on error
options(shiny.trace = TRUE)         # Trace all reactive expressions
options(shiny.fullstacktrace = TRUE) # Full stack trace on error

port <- 8083
host <- '127.0.0.1'

cat("\n===========================================\n")
cat("DO-MS Server Starting in DEBUG MODE\n")
cat("===========================================\n\n")

shiny::runApp(getwd(), host=host, port=port, launch.browser = T)
