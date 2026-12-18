###############################################################################
#  Shared helper for self-contained HTML report generation.
#
#  API:
#    render_html_report(output_file, app_name, title, payload,
#                       sections, parameter_labels, include_params)
#
#  `sections` is an ordered list of elements to render, each a list with:
#    $type    : "plot", "table", or "heading"
#    $title   : section title (h3 for plot/table, h2 for heading)
#    $content : ggplot/UpSetR object (type="plot") or data.frame (type="table")
#    $height  : (plot only) height in inches — computed by caller from n_terms
#    $width   : (plot only) width in inches (default 9)
#
#  This lets callers control the exact order (plot then its table, etc.)
#  and pass per-plot heights computed from the actual number of enriched terms.
#
#  Backward-compatible helpers `plots=` and `tables=` still work but render
#  all plots first, then all tables (old behaviour).
###############################################################################

REPORT_CSS <- "
body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Arial,sans-serif;
     color:#222;line-height:1.55;margin:0;padding:0;background:#f5f6fa;}
.wrap{max-width:1100px;margin:0 auto;padding:2rem 2.5rem;background:#fff;
      box-shadow:0 2px 10px rgba(0,0,0,.08);}
h1{color:#1a73e8;border-bottom:3px solid #1a73e8;padding-bottom:.4em;margin-bottom:.3em;}
h2{color:#333;border-bottom:1px solid #ddd;padding-bottom:.25em;margin-top:2em;}
h3{color:#555;margin-top:1.6em;}
.meta{color:#777;font-size:.9em;margin-bottom:1.8em;}
.footer{color:#888;font-size:.85em;margin-top:2.5em;border-top:1px solid #eee;padding-top:1em;}
.tbl-wrap{width:100%;overflow-x:auto;margin:.5em 0 1.4em;}
table.rt{border-collapse:collapse;min-width:100%;font-size:.82em;}
table.rt th{background:#f2f4f8;font-weight:600;border:1px solid #ccc;
            padding:6px 10px;text-align:left;white-space:nowrap;}
table.rt td{border:1px solid #ddd;padding:5px 10px;
            max-width:260px;overflow:hidden;text-overflow:ellipsis;
            white-space:nowrap;vertical-align:top;}
table.rt tr:nth-child(even){background:#fafbfc;}
.tbl-note{font-size:.78em;color:#888;margin-bottom:3px;}
code{background:#f3f4f6;padding:1px 4px;border-radius:3px;font-size:.88em;}
pre{background:#f3f4f6;padding:.8em;border-radius:4px;overflow-x:auto;
    font-size:.82em;max-height:200px;}
img.plot{max-width:100%;height:auto;display:block;margin:1em auto;
         border-radius:4px;box-shadow:0 1px 5px rgba(0,0,0,.1);}
.swatch{display:inline-block;width:12px;height:12px;border:1px solid #999;
        vertical-align:middle;margin-right:4px;border-radius:2px;}
.badge{background:#e8f0fe;color:#1a73e8;border-radius:3px;
       padding:1px 6px;font-size:.8em;font-family:monospace;}
"

html_esc <- function(x) {
  x <- as.character(x)
  x <- gsub("&",  "&amp;",  x, fixed = TRUE)
  x <- gsub("<",  "&lt;",   x, fixed = TRUE)
  x <- gsub(">",  "&gt;",   x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

# ggplot -> base64 PNG <img>
ggplot_to_img <- function(p, width_in, height_in, dpi = 96, alt = "Plot") {
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  ok <- tryCatch({
    ggplot2::ggsave(tmp, plot = p, device = "png",
                    width = width_in, height = height_in,
                    units = "in", dpi = dpi)
    TRUE
  }, error = function(e) FALSE)
  if (!ok || !file.exists(tmp) || file.size(tmp) == 0L) return("")
  b64 <- base64enc::base64encode(tmp)
  sprintf('<img class="plot" src="data:image/png;base64,%s" alt="%s">',
          b64, html_esc(alt))
}

# UpSetR object -> base64 PNG <img>
upsetr_to_img <- function(p, width_in, height_in, dpi = 96, alt = "UpSet plot") {
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  ok <- tryCatch({
    grDevices::png(tmp,
                   width  = round(width_in  * dpi),
                   height = round(height_in * dpi),
                   res    = dpi, bg = "white")
    print(p)
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    tryCatch(grDevices::dev.off(), error = function(e2) NULL)
    FALSE
  })
  if (!ok || !file.exists(tmp) || file.size(tmp) == 0L) return("")
  b64 <- base64enc::base64encode(tmp)
  sprintf('<img class="plot" src="data:image/png;base64,%s" alt="%s">',
          b64, html_esc(alt))
}

# Auto-dispatch ggplot vs UpSetR
plot_to_img <- function(p, width_in, height_in, dpi = 96, alt = "Plot") {
  if (is.null(p)) return("")
  if (any(class(p) %in% c("upset", "UpSetR")))
    return(upsetr_to_img(p, width_in, height_in, dpi, alt))
  if (inherits(p, "ggplot"))
    return(ggplot_to_img(p, width_in, height_in, dpi, alt))
  tryCatch(ggplot_to_img(p, width_in, height_in, dpi, alt),
           error = function(e) "")
}

# data.frame -> static HTML table (first 100 rows)
df_to_html <- function(df, max_rows = 100) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0)
    return("<p><em>No data available.</em></p>")
  note <- ""
  if (nrow(df) > max_rows) {
    note <- sprintf(
      '<p class="tbl-note">Showing first %d of %s rows. Full table available in the app.</p>',
      max_rows, format(nrow(df), big.mark = ","))
    df <- head(df, max_rows)
  }
  df[] <- lapply(df, function(col) {
    if (is.character(col) || is.factor(col)) {
      col <- as.character(col)
      ifelse(nchar(col) > 60, paste0(substr(col, 1, 57), "..."), col)
    } else col
  })
  header <- paste0(
    "<thead><tr>",
    paste0("<th>", html_esc(colnames(df)), "</th>", collapse = ""),
    "</tr></thead>")
  body_rows <- apply(df, 1, function(r)
    paste0("<tr>",
           paste0("<td>", html_esc(as.character(r)), "</td>", collapse = ""),
           "</tr>"))
  paste0(note,
         '<div class="tbl-wrap"><table class="rt">',
         header, "<tbody>",
         paste(body_rows, collapse = "\n"),
         "</tbody></table></div>")
}

fmt_value <- function(v) {
  if (is.null(v) || length(v) == 0) return("<em>&mdash;</em>")
  if (is.logical(v))                return(if (v) "TRUE" else "FALSE")
  if (length(v) > 1)                return(html_esc(paste(v, collapse = ", ")))
  s <- as.character(v)
  if (grepl("^#[0-9A-Fa-f]{6,8}$", s))
    return(sprintf('<span class="swatch" style="background:%s"></span><code>%s</code>',
                   s, html_esc(s)))
  if (nchar(s) > 120)
    return(sprintf('<pre>%s</pre>', html_esc(substr(s, 1, 400))))
  html_esc(s)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------------
# enrich_plot_height_in
#
# Compute the plot height in inches for an enrichment plot, replicating the
# same formula used in the Shiny UI (dynamic_plot_height reactive).
#
# n_terms   : number of terms actually shown (nrow of the plot data)
# base_px   : minimum pixels (default 600, same as app)
# px_per_term : pixels added per term (default 25, same as app)
# extra_px  : fixed overhead pixels (default 200, MetaRank formula)
# dpi       : dots per inch (default 96)
# ---------------------------------------------------------------------------
enrich_plot_height_in <- function(n_terms,
                                  base_px      = 600,
                                  px_per_term  = 25,
                                  extra_px     = 0,
                                  dpi          = 96) {
  height_px <- max(base_px, extra_px + n_terms * px_per_term)
  height_px / dpi
}

# ---------------------------------------------------------------------------
# report_section helpers — build a section list entry
# ---------------------------------------------------------------------------
report_plot <- function(title, content, height_in = 6, width_in = 9) {
  list(type = "plot", title = title, content = content,
       height = height_in, width = width_in)
}
report_table <- function(title, content) {
  list(type = "table", title = title, content = content)
}
report_heading <- function(title) {
  list(type = "heading", title = title)
}

# ---------------------------------------------------------------------------
# render_html_report
# ---------------------------------------------------------------------------
# sections        : ordered list of report_plot() / report_table() /
#                   report_heading() entries. Controls both order and
#                   per-plot dimensions.
# plots, tables   : legacy named lists (backward compat). If `sections` is
#                   provided they are ignored.
# include_params  : if FALSE, skip data + parameters blocks
# plot_width      : default width for legacy `plots=` path
# plot_height     : default height for legacy `plots=` path
# ---------------------------------------------------------------------------
render_html_report <- function(output_file,
                               app_name,
                               title,
                               payload,
                               sections          = NULL,
                               plots             = list(),
                               tables            = list(),
                               parameter_labels  = character(0),
                               include_params    = TRUE,
                               plot_width        = 9,
                               plot_height       = 6) {
  
  generated_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC")
  meta_html <- sprintf(
    '<p class="meta">Generated by <strong>%s</strong> &mdash; MetaOmixTools &nbsp;|&nbsp; %s</p>',
    html_esc(app_name), html_esc(generated_at))
  
  # ---- DATA SECTION --------------------------------------------------------
  data_html <- ""
  if (include_params) {
    db <- payload$data
    data_html <- "<h2>Input data</h2>"
    if (!is.null(db)) {
      data_html <- paste0(data_html,
                          sprintf('<p><strong>Input method:</strong> <span class="badge">%s</span></p>',
                                  html_esc(db$input_method %||% "unknown")))
      if (length(db$files) > 0) {
        rows <- vapply(db$files, function(f)
          sprintf("<tr><td>%s</td><td>%s</td><td><code>%s&hellip;</code></td></tr>",
                  html_esc(f$name %||% "?"),
                  format(f$n_rows %||% NA_integer_, big.mark = ","),
                  html_esc(substr(f$sha256 %||% "", 1, 16))), character(1))
        data_html <- paste0(data_html,
                            '<div class="tbl-wrap"><table class="rt">',
                            '<thead><tr><th>File</th><th>Rows</th><th>SHA-256 (first 16)</th></tr></thead>',
                            '<tbody>', paste(rows, collapse = ""), '</tbody></table></div>')
      } else if (!is.null(db$pasted_preview)) {
        data_html <- paste0(data_html,
                            '<p><em>Pasted input preview:</em></p>',
                            '<pre>', html_esc(db$pasted_preview), '</pre>')
      } else {
        data_html <- paste0(data_html,
                            "<p><em>No file or paste information recorded.</em></p>")
      }
    }
  }
  
  # ---- PARAMETERS SECTION --------------------------------------------------
  params_html <- ""
  if (include_params) {
    params <- payload$parameters %||% list()
    params_html <- "<h2>Parameters</h2>"
    if (length(params) > 0) {
      rows <- vapply(names(params), function(id) {
        lbl <- if (id %in% names(parameter_labels)) parameter_labels[[id]] else id
        sprintf("<tr><td><strong>%s</strong><br><code>%s</code></td><td>%s</td></tr>",
                html_esc(lbl), html_esc(id), fmt_value(params[[id]]))
      }, character(1))
      params_html <- paste0(params_html,
                            '<div class="tbl-wrap"><table class="rt">',
                            '<thead><tr><th style="width:42%%">Parameter</th><th>Value</th></tr></thead>',
                            '<tbody>', paste(rows, collapse = "\n"), '</tbody></table></div>')
    } else {
      params_html <- paste0(params_html, "<p><em>No parameters recorded.</em></p>")
    }
  }
  
  # ---- BODY SECTIONS -------------------------------------------------------
  # If sections= is provided, use it. Otherwise fall back to legacy plots/tables.
  body_html <- ""
  
  if (!is.null(sections) && length(sections) > 0) {
    for (sec in sections) {
      if (is.null(sec) || is.null(sec$type)) next
      if (sec$type == "heading") {
        body_html <- paste0(body_html,
                            sprintf('<h2>%s</h2>', html_esc(sec$title %||% "")))
        
      } else if (sec$type == "plot") {
        p <- sec$content
        if (is.null(p)) next
        w <- sec$width  %||% plot_width
        h <- sec$height %||% plot_height
        img <- plot_to_img(p, width_in = w, height_in = h, alt = sec$title %||% "Plot")
        if (nzchar(img))
          body_html <- paste0(body_html,
                              sprintf('<h3>%s</h3>%s', html_esc(sec$title %||% ""), img))
        
      } else if (sec$type == "table") {
        df <- sec$content
        if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) next
        body_html <- paste0(body_html,
                            sprintf('<h3>%s</h3>', html_esc(sec$title %||% "")),
                            df_to_html(df))
      }
    }
  } else {
    # Legacy: all plots first, then all tables
    valid_plots <- Filter(Negate(is.null), plots)
    if (length(valid_plots) > 0) {
      body_html <- paste0(body_html, "<h2>Plots</h2>")
      for (nm in names(valid_plots)) {
        img <- plot_to_img(valid_plots[[nm]],
                           width_in  = plot_width,
                           height_in = plot_height,
                           alt       = nm)
        if (nzchar(img))
          body_html <- paste0(body_html,
                              sprintf("<h3>%s</h3>%s", html_esc(nm), img))
      }
    }
    valid_tables <- Filter(
      function(x) !is.null(x) && is.data.frame(x) && nrow(x) > 0, tables)
    if (length(valid_tables) > 0) {
      body_html <- paste0(body_html, "<h2>Results tables</h2>")
      for (nm in names(valid_tables))
        body_html <- paste0(body_html,
                            sprintf("<h3>%s</h3>", html_esc(nm)),
                            df_to_html(valid_tables[[nm]]))
    }
  }
  
  # ---- FOOTER --------------------------------------------------------------
  footer_html <- sprintf(
    '<div class="footer">Report by <strong>%s</strong> &mdash; MetaOmixTools. ',
    html_esc(app_name))
  footer_html <- paste0(footer_html,
                        'To reproduce: re-upload the original data and use ',
                        '<em>Load parameters</em> with the accompanying .json file.</div>')
  
  # ---- ASSEMBLE ------------------------------------------------------------
  html <- paste0(
    '<!DOCTYPE html><html lang="en"><head>',
    '<meta charset="UTF-8">',
    '<meta name="viewport" content="width=device-width,initial-scale=1">',
    sprintf('<title>%s</title>', html_esc(title)),
    '<style>', REPORT_CSS, '</style>',
    '</head><body><div class="wrap">',
    sprintf('<h1>%s</h1>', html_esc(title)),
    meta_html, data_html, params_html,
    body_html, footer_html,
    '</div></body></html>')
  
  writeLines(html, con = output_file, useBytes = FALSE)
  invisible(output_file)
}