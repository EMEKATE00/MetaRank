# Generates a ~27 MB plain-text file to manually test the upload size limit.
#
# app.R sets options(shiny.maxRequestSize = 30 * 1024^2) (30 MB).
# Upload the generated file in MetaEnrich or MetaRank to check how the app
# handles a file just under the limit (it contains no gene identifiers).
#
# Usage (from the repository root):
#   Rscript tests/make_upload_limit_test_file.R
#
# The output file is git-ignored (*_29mb.txt) so it is never committed.

out <- file.path("tests", "test_29mb.txt")
line <- strrep("X", 1023)            # 1023 chars + newline = 1 KiB per line
writeLines(rep(line, 27648), out)    # 27648 KiB = 27 MiB
message(sprintf("Wrote %s (%.1f MB)", out, file.size(out) / 1024^2))
