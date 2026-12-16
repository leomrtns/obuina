# SPDX-License-Identifier: GPL-3.0-or-later
# Run both reference comparisons in one R session. Keep CLI scratch files in
# R's temporary directory and write only the combined report to the build.
script <- grep("^--file=", commandArgs(), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L, args[1L] %in% c("quick", "release"))
profile <- args[1L]
cli <- normalizePath(args[2L], mustWork = TRUE)
destination <- args[3L]

# These are the reference versions used for the numerical comparisons.
pins <- c(ape = "5.8-1", MASS = "7.3-65", mvtnorm = "1.3-3", phytools = "2.4-4", caper = "1.0.4")
cases <- list()
metrics <- list()
results <- list()

bt_case <- function(id, dataset, tips, seed = NA, simulations = NA, source = "", design = "") {
  stopifnot(!id %in% names(cases))
  cases[[id]] <<- data.frame(case = id, dataset, tips, seed, simulations, source, design, suite)
  scratch <- tempfile(paste0(id, "-"))
  stopifnot(dir.create(scratch))
  scratch
}

bt_cli <- function(directory, command, args) {
  prefix <- file.path(directory, "obuina")
  output <- system2(cli, shQuote(c(command, args, "--prefix", prefix)), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(output, "status")))
    stop(sprintf("Obuina %s failed: %s", command, paste(output, collapse = "\n")), call. = FALSE)
  prefix
}

bt_summary <- function(prefix) {
  table <- read.delim(paste0(prefix, ".summary.tsv"), colClasses = "character", quote = "",
                      na.strings = character())
  stopifnot(identical(names(table), c("metric", "value")), !anyDuplicated(table$metric))
  setNames(table$value, table$metric)
}

bt_metric <- function(id, check, actual, reference, tolerance) {
  stopifnot(id %in% names(cases), length(actual) == 1L, length(reference) == 1L,
            length(tolerance) == 1L, is.finite(tolerance), tolerance >= 0)
  difference <- abs(actual - reference)
  passed <- is.finite(difference) && difference <= tolerance
  metrics[[length(metrics) + 1L]] <<-
    data.frame(case = id, check, actual, reference, difference, tolerance, passed)
  invisible(passed)
}

bt_results <- function(id, values) {
  stopifnot(id %in% names(cases), !id %in% names(results), !is.null(names(values)))
  results[[id]] <<- values
}

revision <- function(repository) {
  if (!nzchar(Sys.which("git")) || !file.exists(file.path(repository, ".git"))) return("unavailable")
  # A commit identifies the run only if the checked-out files match it.
  read_git <- function(arguments)
    suppressWarnings(system2("git", c("-C", shQuote(repository), arguments), stdout = TRUE, stderr = TRUE))
  hash <- read_git(c("rev-parse", "HEAD"))
  status <- read_git(c("status", "--porcelain"))
  if (!is.null(attr(hash, "status")) || !is.null(attr(status, "status"))) return("unavailable")
  paste0(hash, if (length(status)) " (working tree has changes)" else "")
}

md_row <- function(values) {
  text <- vapply(as.list(values), function(x)
    if (is.na(x)) "—" else if (is.numeric(x)) format(x, digits = 12, trim = TRUE) else as.character(x),
    character(1))
  text <- gsub("|", "&#124;", gsub("[\r\n]+", " ", text), fixed = TRUE)
  paste0("| ", paste(text, collapse = " | "), " |")
}

md_table <- function(header, rows) {
  c(md_row(header), md_row(rep("---", length(header))),
    vapply(rows, md_row, character(1)), "")
}

result_table <- function(suite, header) {
  # Preserve the order the comparison registered its cases.
  ids <- names(results)[vapply(cases[names(results)], function(case) case$suite == suite, logical(1))]
  md_table(c("Dataset", "Tips", header), lapply(ids, function(id)
    c(list(cases[[id]]$dataset, cases[[id]]$tips), as.list(results[[id]]))))
}

started <- format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC")
# Write a fresh status before loading packages so a failed setup or interrupted
# run cannot leave a previous passing report in place.
writeLines(c("# External validation", "Run incomplete."), destination)
errors <- character()
ready <- tryCatch({
  for (package in names(pins)) {
    installed <- if (requireNamespace(package, quietly = TRUE)) packageDescription(package, fields = "Version")
                 else "not available"
    if (installed != pins[[package]])
      stop(sprintf("%s: expected %s, found %s. See validation/REPORT.md.", package, pins[[package]], installed))
  }
  TRUE
}, error = function(e) {
  errors <<- conditionMessage(e)
  FALSE
})

if (ready) for (suite in c("anc_ml", "phylo_d")) {
  tryCatch({
    previous <- length(metrics)
    source(file.path(directory, paste0(suite, ".R")))
    get(paste0("validate_", suite))(profile)
    if (length(metrics) == previous) stop("No checks were run.")
  }, error = function(e) errors <<- c(errors, paste(suite, conditionMessage(e), sep = ": ")))
}

# An error or a case without results is distinct from a failed numeric check.
if (!length(errors) && (!setequal(names(cases), names(results)) ||
                        !setequal(names(cases), vapply(metrics, function(item) item$case, character(1)))))
  errors <- "One or more validation cases did not produce results."
failed <- sum(vapply(metrics, function(item) !item$passed, logical(1)))
passed <- !length(errors) && !failed

report <- c("# External validation results",
  sprintf("**%s profile · %s.** %d checks across %d cases, %d failed.", profile,
          if (passed) "Passed" else "Failed", length(metrics), length(cases), failed),
  if (length(errors)) c("", errors),
  "",
  "## Brownian ancestral reconstruction",
  "Obuina's Morley compatibility estimator compared with `phytools::anc.ML`.",
  "",
  result_table("anc_ml", c("Obuina rate", "phytools rate", "Largest ancestral error", "Joint log likelihood error")),
  "## Binary phylogenetic signal",
  "Obuina compared with `caper::phylo.d`. CDF gaps compare the simulated reference distributions.",
  "",
  result_table("phylo_d", c("Obuina D", "caper D", "Observed score", "Obuina random p-score", "caper random p-score",
                         "Obuina BM p-score", "caper BM p-score", "Random CDF gap", "BM CDF gap")),
  "## Run details",
  paste("Started", started, "on", R.version$platform),
  "",
  md_table(c("Item", "Value"), list(
    c("Obuina version", system2(cli, "--version", stdout = TRUE)[1L]),
    c("Obuina commit", revision(args[4L])),
    c("Curupixa commit", revision(args[5L])),
    c("R", as.character(getRversion())),
    c("Reference packages", paste(names(pins), pins, collapse = ", ")))),
  md_table(c("Case", "Dataset", "Tips", "Seed", "Draws per null", "Source", "Design"),
           lapply(cases, function(case) case[names(case) != "suite"])),
  "## Individual checks", "",
  md_table(c("Case", "Check", "Obuina or diagnostic", "Reference or target", "Absolute difference", "Tolerance", "Pass"),
           metrics))
writeLines(report, destination)
cat(sprintf("External validation: %d checks, %d failed. Report: %s\n", length(metrics), failed, destination))
if (!passed) quit(status = 1L)
