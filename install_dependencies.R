# Installs the R packages needed to run the app locally.
#
# Usage (from the repository folder, or with the full path to this file):
#   Rscript install_dependencies.R
#   Rscript install_dependencies.R --all   # also packages to rebuild annotations / benchmark
#
# Only missing packages are installed. BiocManager is used for everything
# because some CRAN packages (e.g. metap) depend on Bioconductor packages.

runtime_pkgs <- c(
  # CRAN
  "shiny", "bslib", "shinyjs", "shinyWidgets", "shinycssloaders", "shinyBS",
  "DT", "plotly", "ggplot2", "UpSetR", "RColorBrewer", "viridis",
  "dplyr", "data.table", "jsonlite", "digest", "base64enc",
  "htmltools", "htmlwidgets", "markdown", "magick", "processx", "R.utils", "zip",
  "RobustRankAggreg", "metap", "msigdbr",
  # Bioconductor
  "RankProd", "clusterProfiler", "ReactomePA", "reactome.db",
  "org.Hs.eg.db", "org.Mm.eg.db"
)

# Only needed for database_annotations/get_annotations.R and the benchmark script
optional_pkgs <- c("org.Rn.eg.db", "GO.db", "AnnotationDbi", "biomaRt", "KEGGREST",
                   "patchwork", "scales")

pkgs <- if ("--all" %in% commandArgs(trailingOnly = TRUE)) c(runtime_pkgs, optional_pkgs) else runtime_pkgs

if (getRversion() < "4.6.0") {
  message("Note: the published app was built with R 4.6 / Bioconductor 3.23. ",
          "Older R versions may work but are not tested.")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) == 0) {
  message("All required packages are already installed.")
} else {
  message("Installing ", length(missing), " package(s): ", paste(missing, collapse = ", "))
  BiocManager::install(missing, update = FALSE, ask = FALSE)
  still_missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
  if (length(still_missing)) {
    stop("Could not install: ", paste(still_missing, collapse = ", "),
         "\nOn Linux, 'magick' needs ImageMagick (e.g. sudo apt install libmagick++-dev).")
  }
  message("Done.")
}
