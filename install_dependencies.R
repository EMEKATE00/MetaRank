# Installs the R packages listed in dependencies.csv.
#
# Usage (from the repository folder):
#   Rscript install_dependencies.R           # install missing required packages
#   Rscript install_dependencies.R --check   # only show what is installed / missing
#   Rscript install_dependencies.R --all     # also install the optional packages
#
# dependencies.csv is the single list of packages: open it to see each
# package, where it comes from (CRAN or Bioconductor), the version the app
# was tested with and what it is used for.
#
# Only missing packages are installed; nothing already installed is updated.
# BiocManager is used for everything because some CRAN packages depend on
# Bioconductor packages.

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args
with_optional <- "--all" %in% args

# Find dependencies.csv next to this script (works from any working directory)
script_dir <- tryCatch({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}, error = function(e) getwd())
csv <- file.path(script_dir, "dependencies.csv")
if (!file.exists(csv)) csv <- "dependencies.csv"
if (!file.exists(csv)) stop("dependencies.csv not found. Run this script from the repository folder.")

deps <- utils::read.csv(csv, stringsAsFactors = FALSE)
wanted <- if (with_optional) deps else deps[deps$required == "yes", ]

# Check installation without loading the packages (loading them here can
# interfere with installing packages later in the same session)
is_installed <- function(p) nzchar(system.file(package = p))
installed <- vapply(wanted$package, is_installed, logical(1))
version <- vapply(wanted$package, function(p)
  if (is_installed(p)) utils::packageDescription(p)$Version else "-", character(1))

cat(sprintf("R %s | %d packages (%s)\n\n", getRversion(), nrow(wanted),
            if (with_optional) "required + optional" else "required"))
cat(sprintf("  %-18s %-13s %-10s %-12s %s\n", "package", "source", "required", "tested", "installed"))
for (i in seq_len(nrow(wanted))) {
  cat(sprintf("  %-18s %-13s %-10s %-12s %s\n", wanted$package[i], wanted$source[i],
              wanted$required[i], wanted$tested_version[i],
              if (installed[i]) version[i] else "MISSING"))
}
missing <- wanted$package[!installed]
cat("\n")

if (getRversion() < "4.6.0") {
  message("Note: the app was tested with R 4.6 / Bioconductor 3.23. ",
          "Older R versions may work but are not tested.")
}

if (length(missing) == 0) {
  message("All packages are installed. Start the app with: shiny::runApp(\".\")")
} else if (check_only) {
  message(length(missing), " package(s) missing: ", paste(missing, collapse = ", "),
          "\nRun 'Rscript install_dependencies.R' to install them.")
} else {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  message("Installing ", length(missing), " package(s): ", paste(missing, collapse = ", "),
          "\n(the first installation can take a while)")
  BiocManager::install(missing, update = FALSE, ask = FALSE)
  still_missing <- missing[!vapply(missing, is_installed, logical(1))]
  if (length(still_missing)) {
    stop("Could not install: ", paste(still_missing, collapse = ", "),
         "\nOn Linux, 'magick' needs ImageMagick (e.g. sudo apt install libmagick++-dev).")
  }
  message("Done. Start the app with: shiny::runApp(\".\")")
}
