###############################################################################
#                                                                             #
#   Shared download helpers for plot downloads across MetaOmixTools modules.  #
#                                                                             #
#   Centralises the UI dropdown and the {PNG, JPG, PDF, SVG, HTML}            #
#   downloadHandler registration that was previously duplicated across        #
#   MetaRank (heatmap, enrichment plot) and MetaEnrichGO (combined plot,     #
#   per-dataset plots).                                                       #
#                                                                             #
#   NOTE: the UpSet plot in MetaRank is intentionally NOT routed through      #
#   these helpers, because (a) it uses a fluidRow layout (not dropdownButton) #
#   and (b) it is not a ggplot object — UpSetR plots require print() inside  #
#   raw graphics devices. Keeping that case inline is clearer than           #
#   parameterising the helper to cover it.                                    #
#                                                                             #
###############################################################################


#-------------------------------------------------------------------------------
# UI: dropdown with download buttons
#-------------------------------------------------------------------------------
# ns          : NS function from the calling module (e.g. session$ns or ns)
# base_id     : common prefix for handler IDs. Suffixes "HTML","PNG","JPG",
#               "PDF","SVG" will be appended automatically.
#               Example: base_id = "downloadHeatmap" -> downloadHeatmapPNG, ...
# id_suffix   : optional string appended AFTER the format suffix. Used by the
#               per-dataset loop in MetaEnrichGO, where IDs follow the pattern
#               <base_id><FORMAT>_ind_<safe>. Defaults to "".
# label       : text shown on the dropdown trigger
# formats     : which formats to include. Default: all five.
# width       : dropdown width (CSS string)
#-------------------------------------------------------------------------------
plot_download_dropdown_ui <- function(ns,
                                      base_id,
                                      id_suffix = "",
                                      label   = "Download Plot",
                                      formats = c("HTML", "PNG", "JPG", "PDF", "SVG"),
                                      width   = "300px") {
  
  buttons <- lapply(formats, function(fmt) {
    shiny::downloadButton(ns(paste0(base_id, fmt, id_suffix)), fmt, class = "btn-block")
  })
  
  do.call(shinyWidgets::dropdownButton,
          c(list(label    = label,
                 icon     = shiny::icon("download"),
                 circle   = FALSE,
                 status   = "secondary",
                 width    = width,
                 shiny::tags$h4("Download Format")),
            buttons))
}


#-------------------------------------------------------------------------------
# SERVER: register PNG/JPG/PDF/SVG (and optionally HTML) downloadHandlers
#         for a single ggplot reactive.
#-------------------------------------------------------------------------------
# output           : Shiny output list of the calling module
# base_id          : same prefix used in plot_download_dropdown_ui()
# id_suffix        : same suffix used in plot_download_dropdown_ui() (default "")
# plot_reactive    : a reactive() returning a ggplot object
# filename_prefix  : string used as filename root (date is appended).
#                    Can also be a function returning a string, useful when
#                    the filename depends on reactive state (e.g. dataset name
#                    in a per-dataset loop).
# width            : plot width in inches (raster and vector formats)
# height           : plot height in inches. Can be a number OR a function
#                    returning a number (useful for dynamic-height plots).
# pdf_width        : optional override width in inches used ONLY for PDF and SVG.
#                    Use this to fit plots to a standard page size (e.g. A4
#                    landscape = 11.69 in) so PDF viewers do not open them
#                    zoomed out. Defaults to width if not specified.
# pdf_height       : optional override height in inches for PDF and SVG only.
#                    Can also be a function. Defaults to height if not specified.
# dpi              : raster resolution (only used for PNG/JPG)
# html_content_fn  : optional function(file) that writes an HTML widget.
#                    If NULL, no HTML handler is registered (caller is
#                    expected to add it manually or use the formats arg in UI
#                    to skip HTML). If provided, it overrides any default
#                    HTML behaviour with the caller's custom logic
#                    (e.g. plotly width/height pinning).
# formats          : which formats to register. Must match the UI choice.
#-------------------------------------------------------------------------------
register_plot_downloads <- function(output,
                                    base_id,
                                    plot_reactive,
                                    filename_prefix,
                                    width,
                                    height,
                                    id_suffix       = "",
                                    dpi             = 96,
                                    pdf_width       = NULL,
                                    pdf_height      = NULL,
                                    html_content_fn = NULL,
                                    formats         = c("HTML", "PNG", "JPG", "PDF", "SVG")) {
  
  # Resolve height: allow a number or a function
  resolve_height <- function() {
    if (is.function(height)) height() else height
  }
  
  resolve_pdf_width  <- function() {
    if (!is.null(pdf_width))  { if (is.function(pdf_width))  pdf_width()  else pdf_width  }
    else                        width
  }
  resolve_pdf_height <- function() {
    if (!is.null(pdf_height)) { if (is.function(pdf_height)) pdf_height() else pdf_height }
    else                        resolve_height()
  }
  
  make_id <- function(fmt) paste0(base_id, fmt, id_suffix)
  
  make_filename <- function(ext) {
    function() {
      prefix <- if (is.function(filename_prefix)) filename_prefix() else filename_prefix
      paste0(prefix, "_", Sys.Date(), ".", ext)
    }
  }
  
  raster_handler <- function(device, ext) {
    shiny::downloadHandler(
      filename = make_filename(ext),
      content  = function(file) {
        ggplot2::ggsave(file,
                        plot   = plot_reactive(),
                        device = device,
                        width  = width,
                        height = resolve_height(),
                        units  = "in",
                        dpi    = dpi)
      }
    )
  }
  
  vector_handler <- function(device, ext) {
    shiny::downloadHandler(
      filename = make_filename(ext),
      content  = function(file) {
        ggplot2::ggsave(file,
                        plot   = plot_reactive(),
                        device = device,
                        width  = resolve_pdf_width(),
                        height = resolve_pdf_height(),
                        units  = "in")
      }
    )
  }
  
  if ("HTML" %in% formats && !is.null(html_content_fn)) {
    output[[make_id("HTML")]] <- shiny::downloadHandler(
      filename = make_filename("html"),
      content  = html_content_fn
    )
  }
  if ("PNG" %in% formats) output[[make_id("PNG")]] <- raster_handler("png",  "png")
  if ("JPG" %in% formats) output[[make_id("JPG")]] <- raster_handler("jpeg", "jpg")
  if ("PDF" %in% formats) output[[make_id("PDF")]] <- vector_handler(grDevices::cairo_pdf, "pdf")
  if ("SVG" %in% formats) output[[make_id("SVG")]] <- vector_handler("svg", "svg")
  
  invisible(NULL)
}