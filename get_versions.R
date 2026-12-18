###############################################################################
#  get_versions.R
#
#  Run this script ONCE on your deployment server to collect the exact
#  versions of R, all packages, and annotation databases used by
#  MetaOmixTools. Paste the output into the User Guide / manuscript.
#
#  Usage:
#    Rscript get_versions.R
#  or inside an R session:
#    source("get_versions.R")
###############################################################################

cat("=========================================================\n")
cat("  MetaOmixTools — Software & Database Version Report\n")
cat("  Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("=========================================================\n\n")

# ----- R version -------------------------------------------------------------
cat("## R version\n")
cat(R.version.string, "\n")
cat("Platform:", R.version$platform, "\n\n")

# ----- Core packages used by MetaOmixTools -----------------------------------
pkgs <- c(
  # Shiny framework
  "shiny", "bslib", "shinyjs", "shinyWidgets", "shinycssloaders",
  # Meta-analysis
  "RankProd", "RobustRankAggreg",
  # Functional enrichment
  "clusterProfiler", "ReactomePA", "DOSE",
  # Annotation databases
  "org.Hs.eg.db", "org.Mm.eg.db", "org.Rn.eg.db",
  "GO.db", "reactome.db", "KEGGREST",
  # Visualisation
  "ggplot2", "plotly", "UpSetR", "ComplexHeatmap", "pheatmap",
  "RColorBrewer", "viridis",
  # Data handling
  "dplyr", "tidyr", "reshape2", "data.table",
  # Tables
  "DT",
  # Report & export
  "htmltools", "htmlwidgets", "jsonlite", "digest", "base64enc",
  # Markdown
  "markdown",
  # Other utilities
  "BiocManager"
)

cat("## Package versions\n")
cat(sprintf("%-30s  %s\n", "Package", "Version"))
cat(paste(rep("-", 50), collapse = ""), "\n")

installed <- installed.packages()[, c("Package", "Version")]

for (pkg in pkgs) {
  if (pkg %in% installed[, "Package"]) {
    ver <- installed[installed[, "Package"] == pkg, "Version"]
    cat(sprintf("%-30s  %s\n", pkg, ver))
  } else {
    cat(sprintf("%-30s  NOT INSTALLED\n", pkg))
  }
}

# ----- Bioconductor version --------------------------------------------------
cat("\n## Bioconductor version\n")
tryCatch({
  cat("BiocManager version:", as.character(packageVersion("BiocManager")), "\n")
  cat("Bioconductor release:", as.character(BiocManager::version()), "\n")
}, error = function(e) cat("BiocManager not available\n"))

# ----- Annotation database build dates / versions ---------------------------
cat("\n## Annotation database versions\n")
cat("(These are the critical versions for reproducibility)\n\n")

db_list <- list(
  "GO.db"        = "GO.db",
  "org.Hs.eg.db" = "org.Hs.eg.db",
  "org.Mm.eg.db" = "org.Mm.eg.db",
  "org.Rn.eg.db" = "org.Rn.eg.db",
  "reactome.db"  = "reactome.db"
)

for (db_name in names(db_list)) {
  pkg <- db_list[[db_name]]
  tryCatch({
    suppressMessages(library(pkg, character.only = TRUE))
    ver <- as.character(packageVersion(pkg))
    # Try to get the db build date from metadata
    meta <- tryCatch(
      dbGetQuery(get(paste0(pkg, "_dbconn"))(), 
                 "SELECT value FROM metadata WHERE name='DBSCHEMAVERSION'"),
      error = function(e) NULL)
    build <- tryCatch({
      m <- dbGetQuery(get(paste0(pkg, "_dbconn"))(),
                     "SELECT value FROM metadata WHERE name='DBDATE' OR name='Db Date'")
      if (nrow(m) > 0) m$value[1] else "N/A"
    }, error = function(e) "N/A")
    cat(sprintf("%-20s  version %-12s  build date: %s\n", db_name, ver, build))
  }, error = function(e) {
    cat(sprintf("%-20s  NOT AVAILABLE\n", db_name))
  })
}

# KEGG — queried live, so report the access date
cat(sprintf("%-20s  (live API)             access date: %s\n",
            "KEGG", format(Sys.Date(), "%Y-%m-%d")))

# ----- Random seed -----------------------------------------------------------
cat("\n## Reproducibility settings\n")
cat("Random seed used in all permutation-based analyses: 123\n")
cat("  set.seed(123) is called immediately before each RankProducts(),\n")
cat("  RP.advance(), RankScore(), and RSadvance() call in MetaRank_Functions.R\n")

# ----- Session info (full) ---------------------------------------------------
cat("\n## Full session info\n")
print(sessionInfo())
