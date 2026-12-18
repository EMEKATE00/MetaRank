###############################################################################
#                                                                             #
#   Shared helpers for parameter export / import.                             #
#                                                                             #
#   These helpers enable reproducibility: a user can export the full set of   #
#   parameters used in an analysis to a JSON file, and re-import that file    #
#   later to restore the exact configuration of inputs in the UI.             #
#                                                                             #
#   The JSON schema is intentionally simple and forward-compatible:           #
#                                                                             #
#   {                                                                         #
#     "meta": {                                                               #
#       "app":          "MetaRank" | "MetaEnrichGO",                          #
#       "schema":       "1.0",                                                #
#       "exported_at":  "2026-05-26T15:42:01Z",                               #
#       "session_id":   "<random-uuid>"                                       #
#     },                                                                      #
#     "data": {                                                               #
#       "files": [                                                            #
#         {"name": "dataset_a.tsv", "sha256": "abc...", "n_rows": 12345},     #
#         ...                                                                 #
#       ],                                                                    #
#       "input_method": "upload" | "paste" | "example",                       #
#       "pasted_preview": "<first 500 chars>"   (only if pasted)              #
#     },                                                                      #
#     "parameters": {                                                         #
#       "<input_id>": <value>,                                                #
#       ...                                                                   #
#     }                                                                       #
#   }                                                                         #
#                                                                             #
#   On import, the helper verifies (a) the app name matches, (b) the schema   #
#   is recognised, and (c) restores every parameter via the appropriate       #
#   update*() function based on the value's type. Unknown inputs are          #
#   silently ignored (forward-compatibility).                                 #
#                                                                             #
###############################################################################


# Current schema version. Bump when introducing breaking changes.
PARAMS_SCHEMA_VERSION <- "1.0"


#-------------------------------------------------------------------------------
# compute_data_metadata
#-------------------------------------------------------------------------------
# Build the "data" section of the JSON.
#
# files_df       : data.frame from a fileInput() value, OR NULL if no upload.
#                  Columns expected: name, datapath, size, type.
# input_method   : one of "upload", "paste", "example".
# pasted_text    : optional pasted content, used when input_method == "paste".
# row_counter    : optional function(datapath) -> integer that returns the
#                  number of data rows in a file. Defaults to a generic
#                  tab/comma/whitespace-aware counter.
#-------------------------------------------------------------------------------
compute_data_metadata <- function(files_df,
                                  input_method,
                                  pasted_text = NULL,
                                  row_counter = NULL) {
  
  default_row_counter <- function(path) {
    tryCatch({
      con <- file(path, "r", encoding = "UTF-8")
      on.exit(close(con), add = TRUE)
      n <- 0L
      while (length(readLines(con, n = 1, warn = FALSE)) > 0) n <- n + 1L
      # Subtract 1 if first line looks like a header (heuristic)
      n
    }, error = function(e) NA_integer_)
  }
  
  rc <- if (is.null(row_counter)) default_row_counter else row_counter
  
  files_meta <- list()
  if (!is.null(files_df) && nrow(files_df) > 0) {
    files_meta <- lapply(seq_len(nrow(files_df)), function(i) {
      list(
        name   = files_df$name[i],
        sha256 = digest::digest(file = files_df$datapath[i], algo = "sha256"),
        n_rows = rc(files_df$datapath[i])
      )
    })
  }
  
  data_block <- list(
    files        = files_meta,
    input_method = input_method
  )
  
  if (identical(input_method, "paste") && !is.null(pasted_text) && nzchar(pasted_text)) {
    data_block$pasted_preview <- substr(pasted_text, 1, 500)
    data_block$pasted_sha256  <- digest::digest(pasted_text, algo = "sha256")
    data_block$pasted_length  <- nchar(pasted_text)
  }
  
  data_block
}


#-------------------------------------------------------------------------------
# build_params_payload
#-------------------------------------------------------------------------------
# Assemble the full JSON structure (as an R list, not yet serialised).
#
# app_name     : "MetaRank" or "MetaEnrichGO"
# input        : the module's input object
# param_ids    : character vector of input IDs to capture (the whitelist).
# data_block   : output of compute_data_metadata().
#-------------------------------------------------------------------------------
build_params_payload <- function(app_name, input, param_ids, data_block) {
  
  parameters <- list()
  for (id in param_ids) {
    val <- input[[id]]
    # Skip NULL/unset inputs (e.g. conditional UI not currently rendered)
    if (is.null(val)) next
    # Skip reactive file uploads (these are tables, handled in data block)
    if (is.data.frame(val) && all(c("name", "datapath") %in% names(val))) next
    parameters[[id]] <- val
  }
  
  # Collect key package versions for reproducibility tracking.
  # Only query packages that are actually installed and loaded.
  get_ver <- function(pkg) tryCatch(as.character(packageVersion(pkg)),
                                    error = function(e) "N/A")
  
  list(
    meta = list(
      app         = app_name,
      schema      = PARAMS_SCHEMA_VERSION,
      exported_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      session_id  = paste0(sample(c(0:9, letters), 12, replace = TRUE), collapse = ""),
      random_seed = 123L,   # set.seed value used in all permutation-based analyses
      software_versions = list(
        R              = R.version.string,
        shiny          = get_ver("shiny"),
        RankProd       = get_ver("RankProd"),
        RobustRankAggreg = get_ver("RobustRankAggreg"),
        clusterProfiler  = get_ver("clusterProfiler"),
        ReactomePA     = get_ver("ReactomePA"),
        org.Hs.eg.db   = get_ver("org.Hs.eg.db"),
        org.Mm.eg.db   = get_ver("org.Mm.eg.db"),
        org.Rn.eg.db   = get_ver("org.Rn.eg.db"),
        GO.db          = get_ver("GO.db"),
        reactome.db    = get_ver("reactome.db"),
        ggplot2        = get_ver("ggplot2"),
        BiocManager    = get_ver("BiocManager")
      )
    ),
    data       = data_block,
    parameters = parameters
  )
}


#-------------------------------------------------------------------------------
# serialise_params_to_json
#-------------------------------------------------------------------------------
# Convert the payload to pretty-printed JSON text.
#-------------------------------------------------------------------------------
serialise_params_to_json <- function(payload) {
  jsonlite::toJSON(payload,
                   auto_unbox = TRUE,
                   pretty     = TRUE,
                   null       = "null",
                   na         = "null")
}


#-------------------------------------------------------------------------------
# read_params_file
#-------------------------------------------------------------------------------
# Read a JSON file and return the parsed R list, or a list(error = "...") if
# something goes wrong. Performs schema and app-name validation.
#
# path          : path to the JSON file on disk
# expected_app  : "MetaRank" or "MetaEnrichGO" — the caller's identity.
#-------------------------------------------------------------------------------
read_params_file <- function(path, expected_app) {
  payload <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (is.null(payload)) {
    return(list(error = "Not a valid JSON file."))
  }
  if (is.null(payload$meta) || is.null(payload$parameters)) {
    return(list(error = "JSON does not look like a MetaOmixTools parameter file."))
  }
  if (!identical(payload$meta$app, expected_app)) {
    return(list(error = sprintf(
      "This file was exported from '%s', but the current tool is '%s'.",
      payload$meta$app %||% "unknown", expected_app)))
  }
  if (!identical(payload$meta$schema, PARAMS_SCHEMA_VERSION)) {
    payload$warning <- sprintf(
      "File schema version is '%s', current is '%s'. Some parameters may be ignored.",
      payload$meta$schema, PARAMS_SCHEMA_VERSION)
  }
  payload
}


# NULL-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a


#-------------------------------------------------------------------------------
# restore_params_to_inputs
#-------------------------------------------------------------------------------
# Apply restored parameters to the UI using the appropriate update*() function
# based on the value's R type. This is heuristic but covers all input types
# used by MetaOmixTools.
#
# session     : Shiny session object
# parameters  : named list of parameter values from the payload
# input_types : optional named list giving the input type for each id, used
#               to disambiguate cases where the heuristic might choose the
#               wrong update function. Example:
#                 list(textSize = "slider", colorHigh = "colorPickr",
#                      Run      = "skip")
#               Recognised types:
#                 "slider", "numeric", "select", "text", "textarea",
#                 "checkbox", "radio", "switch", "colorPickr", "skip"
#               Anything not listed falls back to the heuristic.
#
# Returns a list(applied = c(...), skipped = c(...)) with the IDs handled.
#-------------------------------------------------------------------------------
restore_params_to_inputs <- function(session, parameters, input_types = list()) {
  
  applied <- character(0)
  skipped <- character(0)
  
  for (id in names(parameters)) {
    val      <- parameters[[id]]
    declared <- input_types[[id]]
    
    if (identical(declared, "skip")) {
      skipped <- c(skipped, id); next
    }
    
    type <- declared %||% guess_input_type(val)
    
    ok <- tryCatch({
      switch(type,
             "slider"     = shiny::updateSliderInput(session, id, value = val),
             "numeric"    = shiny::updateNumericInput(session, id, value = val),
             "select"     = shiny::updateSelectInput(session, id, selected = val),
             "text"       = shiny::updateTextInput(session, id, value = val),
             "textarea"   = shiny::updateTextAreaInput(session, id, value = val),
             "checkbox"   = shiny::updateCheckboxInput(session, id, value = isTRUE(val)),
             "radio"      = shiny::updateRadioButtons(session, id, selected = val),
             "switch"     = shinyWidgets::updateSwitchInput(session, id, value = isTRUE(val)),
             "colorPickr" = shinyWidgets::updateColorPickr(session, id, value = val),
             # Fallback: try the most generic
             shiny::updateSelectInput(session, id, selected = val)
      )
      TRUE
    }, error = function(e) FALSE)
    
    if (ok) applied <- c(applied, id) else skipped <- c(skipped, id)
  }
  
  list(applied = applied, skipped = skipped)
}


#-------------------------------------------------------------------------------
# guess_input_type
#-------------------------------------------------------------------------------
# Best-effort heuristic when the caller hasn't declared a type. This is only
# used as a fallback; the recommended path is to pass an explicit input_types
# map so the restoration is deterministic.
#-------------------------------------------------------------------------------
guess_input_type <- function(val) {
  if (is.logical(val))                                 return("checkbox")
  if (is.numeric(val) && length(val) == 1)             return("numeric")
  if (is.character(val) && length(val) == 1 &&
      grepl("^#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?$", val)) return("colorPickr")
  if (is.character(val) && length(val) == 1 &&
      nchar(val) > 80)                                  return("textarea")
  if (is.character(val))                                return("select")
  "select"
}