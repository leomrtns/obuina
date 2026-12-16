# SPDX-License-Identifier: GPL-3.0-or-later
script <- grep("^--file=", commandArgs(), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
source(file.path(directory, "common.R"))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
root <- args[1L]
cli <- args[2L]
library_file <- args[3L]
configuration <- args[4L]
cmake <- args[5L]
sources <- file.path(dirname(configuration), "sources.tsv")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(root, mustWork = TRUE)
configuration_table <- bt_read(configuration)
expected <- bt_sha256(cmake, c(cli, library_file, sources, configuration))

# Compare against the currently built executable, library and source manifest.
# A passing suite from a different build must not substantiate this report.
read_attempt <- function(suite) {
  tryCatch({
    latest <- file.path(root, suite, "latest.txt")
    if (!file.exists(latest)) stop("No recorded attempt")
    name <- readLines(latest, warn = FALSE)
    if (length(name) != 1L || !grepl("^attempt-[[:alnum:]]+$", name)) stop("Invalid attempt index")
    path <- file.path(root, suite, name)
    run <- bt_read(file.path(path, "run.tsv"))
    state <- setNames(run$value, run$key)
    if (state[["status"]] == "running") stop("Latest attempt did not finish")
    if (!identical(state[["suite"]], suite) || !identical(state[["profile"]], basename(root)) ||
        !identical(unname(state[c("cli_sha256", "library_sha256", "sources_sha256")]), expected[1:3]) ||
        !identical(bt_sha256(cmake, file.path(path, "configuration.tsv")), expected[4L]))
      stop("Recorded attempt belongs to a different build or profile")
    manifest <- bt_read(file.path(path, "artefacts.tsv"))
    files <- sort(setdiff(list.files(path, recursive = TRUE, all.files = TRUE), "artefacts.tsv"))
    if (!identical(files, manifest$path) ||
        !identical(bt_sha256(cmake, file.path(path, files)), manifest$sha256))
      stop("Validation artefact manifest does not match the files on disk")
    list(suite = suite, path = file.path(suite, name), state = state,
         cases = bt_read(file.path(path, "cases.tsv")), metrics = bt_read(file.path(path, "metrics.tsv")),
         session = readLines(file.path(path, "session-info.txt"), warn = FALSE),
         warnings = readLines(file.path(path, "warnings.txt"), warn = FALSE),
         error = if (file.exists(file.path(path, "error.txt"))) readLines(file.path(path, "error.txt")) else NULL)
  }, error = function(error) list(suite = suite, problem = conditionMessage(error)))
}

suites <- lapply(c("anc_ml", "phylo_d"), read_attempt)
valid <- vapply(suites, function(suite) is.null(suite$problem), logical(1))
passed <- vapply(suites, function(suite) is.null(suite$problem) && suite$state[["status"]] == "passed", logical(1))

cell <- function(value) gsub("|", "&#124;", gsub("[\r\n]+", " ", value), fixed = TRUE)
row <- function(values) paste0("| ", paste(cell(values), collapse = " | "), " |")
rows <- function(table) {
  vapply(seq_len(nrow(table)), function(i) row(unlist(table[i, ], use.names = FALSE)), character(1))
}
block <- function(lines) c("\`\`\`text", lines, "\`\`\`")
pins <- bt_read(file.path(directory, "reference-packages.tsv"))
summaries <- lapply(suites, function(suite) {
  if (!is.null(suite$problem)) return(row(c(suite$suite, "unverified", "—", "—", suite$problem)))
  row(c(suite$suite, suite$state[["status"]], nrow(suite$cases), nrow(suite$metrics), suite$path))
})
lines <- c("# Obuina external validation report",
  sprintf("Profile **%s**. %d of %d external suites passed for this build.", basename(root), sum(passed), length(suites)),
  "",
  "The anc.ML suite compares Brownian joint-rate normalisation, ancestral point estimates and likelihood checks with phytools. The D suite compares the observed sister-clade score and simulations with caper. Both programs receive the same exported tree and data in each case. The reference tools are used only in this maintainer suite.",
  "## Run summary", "",
  "| Suite | Status | Cases | Checks | Attempt or blocker |",
  "|---|---|---:|---:|---|", unlist(summaries), "",
  "This run checks the cases and implementations listed below. It covers the BM compatibility estimator and binary-trait D, with the published trait and topology held fixed. Confidence intervals, other phytools models, and agreement between ShiVa search procedures require separate comparisons.",
  "## Build identity", "",
  "| Item | Value |", "|---|---|", rows(configuration_table),
  row(c("CLI SHA-256", expected[1L])), row(c("Shared library SHA-256", expected[2L])),
  row(c("Source manifest SHA-256", expected[3L])), "",
  "Git HEAD identifies the base revision. The source manifest identifies the compiled and validation inputs, including working-tree edits. Every verified attempt contains a copy of that manifest and a SHA-256 inventory of its own inputs and outputs.",
  "## Reproduce the comparisons",
  "Prepare a dedicated R library with the versions below and an existing Curupixa source checkout. Run these commands from the Obuina source directory. Replace the Curupixa path and select the same profile as this report.",
  "",
  "\`\`\`sh",
  paste0("cmake -S . -B build-validation -DCMAKE_BUILD_TYPE=Release -DBT_VALIDATE_EXTERNAL=ON -DBT_EXTERNAL_PROFILE=", basename(root), " \\"),
  "  -DBT_CURUPIXA_SOURCE_DIR=/path/to/curupixa",
  "cmake --build build-validation",
  "ctest --test-dir build-validation -L external --output-on-failure",
  "cmake --build build-validation --target bt_external_report",
  "\`\`\`",
  "",
  "| Package | Version | Source |", "|---|---|---|", rows(pins),
  "",
  "The per-case artefacts contain the exact Newick and trait inputs, Obuina command arguments, standard output and errors, both implementations' results, and the thresholds used for that comparison. The run-level record includes R session details, seeds and checksums. Brownian rate and point-estimate comparisons use absolute tolerances on the recorded metrics. The two D simulations use separate random streams from their counterparts. Their tolerances account for Monte Carlo variation.",
  "")
for (suite in suites[valid]) {
  lines <- c(lines, paste("##", suite$suite),
             paste("Attempt directory", paste0("`", suite$path, "`")),
             sprintf("Started %s and finished %s. R %s on %s.", suite$state[["started_utc"]],
                     suite$state[["finished_utc"]], suite$state[["r_version"]], suite$state[["r_platform"]]),
             "", "| Case | Dataset | Tips | Recorded seed | Replicates per reference | Source | Design |",
             "|---|---|---:|---:|---:|---|---|", rows(suite$cases), "",
             "| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |",
             "|---|---|---:|---:|---:|---:|---|", rows(suite$metrics), "")
  if (suite$suite == "phylo_d") {
    # The acceptance check records distance outside the simulation envelope.
    # Also show the two D estimates themselves, so empirical values can be
    # cited directly without recomputing them from the reference means.
    cases <- suite$cases$case
    files <- file.path(root, suite$path, cases, "d-envelope.tsv")
    available <- file.exists(files)
    if (any(available)) {
      estimates <- do.call(rbind, lapply(files[available], bt_read))
      estimates <- cbind(case = cases[available], estimates)
      lines <- c(lines, "### D estimates", "",
                 "| Case | Obuina D | caper D | Envelope lower | Envelope upper |",
                 "|---|---:|---:|---:|---:|", rows(estimates), "",
                 "The envelope propagates the simulation allowances on both null means. It is a comparison criterion for this run, rather than an interval for the biological trait.", "")
    }
  }
  if (length(suite$error)) lines <- c(lines, "### Execution error", block(suite$error), "")
  if (length(suite$warnings)) lines <- c(lines, "### Warnings", block(suite$warnings), "")
  lines <- c(lines, "### R session", block(suite$session), "")
}
destination <- file.path(root, "report.md")
writeLines(lines, destination, useBytes = TRUE)
cat("External validation report:", destination, "\n")
if (!all(passed)) quit(status = 1L)
