# ===========================================================================
# results_json.R — single accumulated results file for the whole pipeline
# ---------------------------------------------------------------------------
# Each stage sources this file and calls save_results("stage_x", list(...)).
# The function does a READ-MODIFY-WRITE on Outputs/results.json, so stages can
# be run in any order / independently and each only updates its own block.
# The Rmd then reads ONE file: jsonlite::fromJSON("Outputs/results.json").
#
# Conventions:
#   - Scalars are stored unboxed (single values, not length-1 arrays).
#   - data.table/data.frame results are stored as arrays of row-records
#     (dataframe = "rows"), so the Rmd gets a tidy data.frame back per table.
#   - Numeric columns are rounded (jdt helper) for a compact, diff-friendly file.
# ===========================================================================
suppressMessages(library(jsonlite))
suppressMessages(library(data.table))

RESULTS_JSON <- file.path("Outputs", "results.json")

.read_results <- function() {
  if (file.exists(RESULTS_JSON))
    tryCatch(jsonlite::fromJSON(RESULTS_JSON, simplifyVector = FALSE),
             error = function(e) { warning("results.json unreadable, starting fresh"); list() })
  else list()
}

# Save a named list `payload` under top-level key `stage`, merging into the
# existing file. Overwrites only that stage's block.
save_results <- function(stage, payload) {
  dir.create("Outputs", showWarnings = FALSE, recursive = TRUE)
  res <- .read_results()
  res[[stage]] <- payload
  meta <- if (is.list(res[["_meta"]])) res[["_meta"]] else list()
  meta[["updated"]]        <- as.character(Sys.time())
  meta[[paste0(stage, "_at")]] <- as.character(Sys.time())
  res[["_meta"]] <- meta
  jsonlite::write_json(res, RESULTS_JSON, auto_unbox = TRUE, pretty = TRUE,
                       dataframe = "rows", digits = 6, na = "null")
  cat(sprintf("  [results.json] block '%s' written (%s)\n", stage, RESULTS_JSON))
  invisible(res)
}

# Coerce a table to a rounded data.table for compact JSON records.
jdt <- function(x, dig = 4) {
  x <- as.data.table(copy(x))
  for (n in names(x)) if (is.numeric(x[[n]])) x[[n]] <- round(x[[n]], dig)
  x[]
}
