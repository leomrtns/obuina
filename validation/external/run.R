# SPDX-License-Identifier: GPL-3.0-or-later
script <- grep("^--file=", commandArgs(), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
source(file.path(directory, "common.R"))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 9L, args[1L] %in% c("anc_ml", "phylo_d"), args[2L] %in% c("quick", "release"))
suite <- args[1L]
profile <- args[2L]
inputs <- normalizePath(args[c(3L, 4L, 6L, 7L)], mustWork = TRUE)
cli <- inputs[1L]
library_file <- inputs[2L]
configuration <- inputs[3L]
cmake <- inputs[4L]
sources <- file.path(dirname(configuration), "sources.tsv")
suite_directory <- file.path(args[5L], suite)
dir.create(suite_directory, recursive = TRUE, showWarnings = FALSE)
output <- tempfile("attempt-", tmpdir = normalizePath(suite_directory, mustWork = TRUE))
stopifnot(dir.create(output))
# Point to this attempt even if it is interrupted, so a report cannot fall back
# silently to a previous successful run. Each attempt has its own artefacts.
writeLines(basename(output), file.path(suite_directory, "latest.txt"))

bt_state <- new.env(parent = emptyenv())
bt_state$output <- output
bt_state$cli <- cli
bt_state$cases <- data.frame(case = character(), dataset = character(), tips = integer(), seed = integer(),
                             simulations = integer(), source = character(), design = character())
bt_state$metrics <- data.frame(case = character(), check = character(), actual = double(), reference = double(),
                               difference = double(), tolerance = double(), passed = logical())
stopifnot(all(file.copy(c(configuration, sources), file.path(output, c("configuration.tsv", "sources.tsv")))))
config <- bt_read(file.path(output, "configuration.tsv"))
sha <- bt_sha256(cmake, c(cli, library_file, file.path(output, "sources.tsv")))
run <- data.frame(key = c(config$key, "suite", "profile", "started_utc", "cli_sha256", "library_sha256",
                          "sources_sha256", "r_version", "r_platform", "locale", "rng_kind"),
                  value = c(config$value, suite, profile, format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                            sha, as.character(getRversion()), R.version$platform, Sys.getlocale(),
                            paste(RNGkind(), collapse = " / ")))
bt_write(rbind(run, data.frame(key = "status", value = "running")), file.path(output, "run.tsv"))
notes <- character()
error <- tryCatch(withCallingHandlers({
  # CTest can be invoked without a build after editing either source tree.
  # Check that it will use the oracle scripts and build inputs we report.
  manifest <- bt_read(file.path(output, "sources.tsv"))
  source_roots <- setNames(args[8:9], c("obuina", "curupixa"))
  current_sources <- file.path(source_roots[manifest$project], manifest$path)
  if (!identical(bt_sha256(cmake, current_sources), manifest$sha256))
    stop("Source files changed since configuration. Rebuild before running external validation.")
  bt_write(bt_pins(directory), file.path(output, "reference-packages.tsv"))
  source(file.path(directory, paste0(suite, ".R")))
  get(paste0("validate_", suite))(profile)
  if (!nrow(bt_state$cases) || !nrow(bt_state$metrics) ||
      !setequal(bt_state$cases$case, bt_state$metrics$case)) stop("Missing validation cases or checks")
  NULL
}, warning = function(warning) {
  notes <<- c(notes, conditionMessage(warning))
}), error = function(error) conditionMessage(error))

bt_write(bt_state$cases, file.path(output, "cases.tsv"))
bt_write(bt_state$metrics, file.path(output, "metrics.tsv"))
writeLines(capture.output(sessionInfo()), file.path(output, "session-info.txt"))
writeLines(notes, file.path(output, "warnings.txt"))
if (!is.null(error)) writeLines(error, file.path(output, "error.txt"))
passed <- is.null(error) && all(bt_state$metrics$passed)
bt_write(rbind(run, data.frame(key = c("finished_utc", "status"),
                              value = c(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                                        if (passed) "passed" else "failed"))), file.path(output, "run.tsv"))
files <- sort(list.files(output, recursive = TRUE, all.files = TRUE))
bt_write(data.frame(path = files, sha256 = bt_sha256(cmake, file.path(output, files))),
         file.path(output, "artefacts.tsv"))
cat(sprintf("%s (%s): %d checks, %d failed. Artefacts: %s\n", suite, profile, nrow(bt_state$metrics),
            sum(!bt_state$metrics$passed), output))
if (!is.null(error)) message(error)
if (!passed) quit(status = 1L)
