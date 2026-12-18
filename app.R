###############################################################################
#                                                                             #
#   MetaRank - standalone app                                                #
#                                                                             #
#   Runs the MetaRank module of the MetaOmixTools suite on its own.          #
#   The module code under modules/ is identical to the one in the suite:      #
#   https://github.com/EMEKATE00/MetaOmixTools                                #
#                                                                             #
###############################################################################

#-------------------------------------------------------------------------------
# Dependencies (same as the suite)
#-------------------------------------------------------------------------------

library(shiny)
library(shinycssloaders)
library(shinyWidgets)
library(shinyBS)
library(shinyjs)
library(bslib)
library(dplyr)
library(DT)
library(ggplot2)
library(processx)
library(plotly)
library(R.utils)
library(markdown)
library(jsonlite)
library(digest)
library(base64enc)

options(shiny.maxRequestSize = 30 * 1024^2)

# Shared helpers must be sourced BEFORE the module that uses them
source("./modules/shared/download_helpers.R")
source("./modules/shared/params_helpers.R")
source("./modules/shared/report_helpers.R")

source("./modules/metarank/mod_metarank.R")

help_page <- function(src) {
  tags$iframe(src = src, width = "100%", height = "900px", style = "border:none;")
}

#-------------------------------------------------------------------------------
# UI
#-------------------------------------------------------------------------------

ui <- tagList(
  useShinyjs(),
  tags$head(
    includeCSS("www/style.css"),
    includeCSS("www/standalone.css"),
    tags$link(rel = "preconnect", href = "https://fonts.googleapis.com"),
    tags$link(rel = "preconnect", href = "https://fonts.gstatic.com", crossorigin = "anonymous"),
    tags$link(href = "https://fonts.googleapis.com/css2?family=Lato:wght@300;400;700&display=swap",
              rel = "stylesheet")
  ),

  div(style = "display: flex; flex-direction: column; min-height: 100vh;",
      page_navbar(
        title    = "MetaRank",
        id       = "app_navbar",
        bg       = "#34495e",
        inverse  = TRUE,

        nav_panel("MetaRank",
                  div(class = "mot-fill-panel", mod_metaRank_ui("metarank1"))),

        nav_panel("User Guide",
                  navlistPanel(
                    widths = c(3, 9),
                    "User Guide",
                    tabPanel("MetaRank",               help_page("metarank_readme.html")),
                    tabPanel("MetaRank Example Usage", help_page("metarank_example.html")))),

        nav_menu("About",
                 nav_panel("FAQ",     help_page("FAQ_readme.html")),
                 nav_panel("Contact", help_page("contact.html"))),

        nav_spacer(),
        nav_item(tags$a(shiny::icon("github"), "GitHub",
                        href = "https://github.com/EMEKATE00/MetaRank", target = "_blank")),
        nav_item(tags$a("Full suite",
                        href = "https://github.com/EMEKATE00/MetaOmixTools", target = "_blank"))
      ),

      div(class = "footer-section",
          div(class = "footer-content",
              div(class = "footer-left",
                  HTML("&copy; "), format(Sys.Date(), "%Y"),
                  HTML(", MetaRank &mdash; part of the MetaOmixTools suite.")),
              div(class = "footer-right",
                  span("Developed by The Centro de Investigación Príncipe Felipe (CIPF)"),
                  div(class = "logo-container",
                      tags$a(href = "https://www.cipf.es/", target = "_blank",
                             tags$img(src = "images/5.png", alt = "CIPF Logo"))))))
  )
)

#-------------------------------------------------------------------------------
# Server
#-------------------------------------------------------------------------------

server <- function(input, output, session) {
  mod_metaRank_server("metarank1")
}

shinyApp(ui = ui, server = server)
