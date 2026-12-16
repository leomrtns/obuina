# SPDX-License-Identifier: MIT
# CTest and the explicit archive target use the same two comparisons.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 8:9, args[8] %in% c("full", "subset"))
cli <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
source_dir <- file.path(args[3], "validation")
profile <- args[8]
archive <- length(args) == 9
if (archive) stopifnot(args[9] == "--archive", profile == "full")
pins <- c(ape = "5.8-1", MASS = "7.3-65", mvtnorm = "1.3-3", phytools = "2.4-4", caper = "1.0.4")
cases <- list()
metrics <- list()
results <- list()
commands <- character()

bt_write <- function(table, path) {
  write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

# Give each case its own filename prefix. Both programs read exactly the
# files retained here, including the serialised Newick branch lengths.
bt_case <- function(id, dataset, tips, seed = NA, simulations = NA, source = "", design = "") {
  stopifnot(!id %in% names(cases))
  cases[[id]] <<- data.frame(case = id, dataset, tips, seed, simulations, source, design, suite)
  function(suffix) file.path(evidence, paste(id, suffix, sep = "."))
}

bt_cli <- function(case_file, command, args) {
  prefix <- case_file("obuina")
  arguments <- c(command, args, "--prefix", prefix)
  # Use relative paths in the log so commands still work after archiving.
  commands <<- c(commands, paste(c("obuina", basename(arguments)), collapse = " "))
  log <- system2(cli, shQuote(arguments), stdout = TRUE, stderr = TRUE)
  if (length(log)) writeLines(log, case_file("obuina.log"))
  if (!is.null(attr(log, "status")))
    stop(trimws(sprintf("Obuina %s exited with status %d. %s", command, attr(log, "status"),
                        paste(log, collapse = "\n"))), call. = FALSE)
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

timestamp <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
revisions <- function() {
  upstream <- if (args[4] == "installed") "unavailable (installed package)" else revision(args[4])
  c(Obuina = revision(args[3]), Curupixa = upstream)
}
started <- timestamp()
commits <- revisions()
if (archive && !all(grepl("^[0-9a-f]{40}$", commits)))
  stop("Archiving needs clean Obuina and Curupixa Git checkouts. Use CTest to test work in progress.")

# Mark the build report incomplete before loading any packages. Keep each
# run separate until it finishes so a smaller run cannot inherit old files.
dir.create(output, showWarnings = FALSE)
destination <- file.path(output, "README.md")
writeLines(c("# Obuina validation", paste("Run incomplete. Started", started)), destination)
evidence <- tempfile("evidence-", tmpdir = output)
stopifnot(dir.create(evidence), file.copy(file.path(source_dir, "evidence", "README.md"), evidence))
errors <- character()
for (package in names(pins)) {
  installed <- if (requireNamespace(package, quietly = TRUE)) packageDescription(package, fields = "Version")
               else "not available"
  if (installed != pins[[package]])
    errors <- c(errors, sprintf("%s requires %s, found %s.", package, pins[[package]], installed))
}

if (!length(errors)) for (suite in c("anc_ml", "phylo_d")) {
  tryCatch({
    previous <- length(metrics)
    source(file.path(source_dir, paste0(suite, ".R")))
    get(paste0("validate_", suite))(profile)
    if (length(metrics) == previous) stop("No checks were run.")
  }, error = function(e) errors <<- c(errors, paste(suite, conditionMessage(e), sep = ": ")))
}

if (!length(errors) && (!setequal(names(cases), names(results)) ||
                        !setequal(names(cases), vapply(metrics, function(item) item$case, character(1)))))
  errors <- "One or more cases did not produce results."
if (!identical(commits, revisions())) errors <- c(errors, "Source revisions changed during validation.")
failed <- sum(vapply(metrics, function(item) !item$passed, logical(1)))
passed <- !length(errors) && failed == 0
finished <- timestamp()
writeLines(commands, file.path(evidence, "commands.txt"))
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(evidence, "session-info.txt"))
if (length(metrics)) bt_write(do.call(rbind, metrics), file.path(evidence, "metrics.tsv"))

# Keep the published cases at the top. Tables below contain the same results
# at higher precision, with the complete list of checks folded on GitHub.
published <- character()
if (passed) {
  fish <- results[["anc-ml-sunfish"]]
  birds <- results[["d-british-birds-red-list"]]
  published <- c(
    sprintf(paste("**Centrarchidae.** For gape width in %d species, Obuina estimated a Brownian diffusion variance",
      "of %.11f and `phytools::anc.ML` estimated %.11f. The largest absolute difference between",
      "matched ancestral estimates was %.3g."), cases[["anc-ml-sunfish"]]$tips, fish["native_rate"],
      fish["reference_rate"], fish["max_ancestral_error"]), "",
    sprintf(paste("**BritishBirds.** Among %d species, %d were red-listed. Obuina estimated **D = %.5f**",
      "and `caper::phylo.d` estimated **D = %.5f**. The observed scores agreed within tolerance.",
      "Each program used %s draws per reference distribution."), cases[["d-british-birds-red-list"]]$tips,
      birds["ones"], birds["native_d"], birds["reference_d"],
      format(cases[["d-british-birds-red-list"]]$simulations, big.mark = ",")))
}

result_table <- function(suite, header, fields) {
  ids <- names(results)[vapply(cases[names(results)], function(case) case$suite == suite, logical(1))]
  md_table(c("Dataset", "Tips", header), lapply(ids, function(id)
    c(list(cases[[id]]$dataset, cases[[id]]$tips), as.list(signif(results[[id]][fields], 7)))))
}

tables <- c(
  sprintf("**%s** · %s · %d checks across %d cases.", if (passed) "Passed" else "Failed",
          if (profile == "full") "Full comparison" else "Development subset", length(metrics), length(cases)),
  if (failed) sprintf("%d numerical checks failed.", failed),
  "", errors, published,
  "### Brownian motion",
  result_table("anc_ml", c("Obuina rate", "phytools rate", "Largest ancestral error", "Joint log likelihood error"),
    c("native_rate", "reference_rate", "max_ancestral_error", "joint_logl_error")),
  "### Binary phylogenetic signal",
  result_table("phylo_d", c("Ones", "Observed score", "Obuina D", "caper D", "Random CDF gap", "Brownian CDF gap"),
    c("ones", "observed", "native_d", "reference_d", "random_cdf_gap", "brownian_cdf_gap")),
  "### Empirical tail proportions (p-scores)",
  result_table("phylo_d", c("Obuina random", "caper random", "Obuina Brownian", "caper Brownian"),
    c("native_random_p", "reference_random_p", "native_brownian_p", "reference_brownian_p")),
  "### Run details",
  md_table(c("Item", "Value"), list(
    c("Started (UTC)", started), c("Finished (UTC)", finished),
    c("Obuina version", system2(cli, "--version", stdout = TRUE)[1L]),
    c("Obuina commit", commits["Obuina"]), c("Curupixa commit", commits["Curupixa"]),
    c("Build", trimws(paste(args[5], "with CMake", args[6], args[7]))),
    c("R", paste(getRversion(), "on", R.version$platform)),
    c("Required package versions", paste(names(pins), pins, collapse = ", ")))),
  "<details>", "<summary>Acceptable ranges for D given simulation uncertainty</summary>", "",
  result_table("phylo_d", c("Lower limit", "Obuina D", "Upper limit"), c("lower", "native_d", "upper")),
  "</details>", "",
  "<details>", "<summary>Case names, seeds and simulation settings</summary>", "",
  md_table(c("Prefix", "Dataset", "Tips", "Seed", "Draws per reference", "Source", "Design"),
           lapply(cases, function(case) case[names(case) != "suite"])), "</details>", "",
  "<details>", "<summary>Individual checks and tolerances</summary>", "",
  paste("A zero target denotes a discrepancy or diagnostic tested against zero.",
        "Strict tail checks use each program's own draws. The D envelope check reports the distance",
        "outside the acceptable range."), "",
  md_table(c("Case", "Check", "Obuina or diagnostic", "Reference or target", "Absolute difference", "Tolerance", "Pass"),
           metrics), "</details>")

# Edit the methods and reproduction instructions in the report itself. Replace
# only the marked results, leaving the prose in one place for readers and authors.
guide <- readLines(file.path(source_dir, "README.md"))
first <- grep("^<!-- Generated by run.R", guide)
last <- which(guide == "<!-- End of generated results. -->")
stopifnot(length(first) == 1, length(last) == 1, first < last)
report <- c(guide[seq_len(first)], tables, guide[last:length(guide)])
report <- report[nzchar(report) | !startsWith(c(report[-1], ""), "#")]

# Stage the report on the destination filesystem. Keep the old data until
# both renames succeed, so a write failure cannot mix two runs.
publish_run <- function(root, data) {
  target <- file.path(root, "evidence")
  old <- tempfile("previous-", tmpdir = root)
  updated <- tempfile("report-", tmpdir = root)
  writeLines(report, updated)
  if (dir.exists(target)) stopifnot(file.rename(target, old))
  moved <- file.rename(data, target)
  if (!moved || !file.rename(updated, file.path(root, "README.md"))) {
    if (moved) stopifnot(file.rename(target, data))
    if (dir.exists(old)) stopifnot(file.rename(old, target))
    stop("Unable to update ", root)
  }
  if (dir.exists(old)) unlink(old, recursive = TRUE)
}

# Take the archive copy from this run before making the build results public.
# CTest may subsequently replace the build copy with a development subset.
if (archive && passed) {
  private <- system2("git", c("-C", shQuote(args[3]), "status", "--porcelain", "--ignored", "--",
                              "validation/evidence"), stdout = TRUE, stderr = TRUE)
  if (length(private) || !is.null(attr(private, "status")))
    stop("The evidence directory contains local changes or ignored files. The archive was left untouched.")
  staged <- tempfile("validated-", tmpdir = source_dir)
  files <- list.files(evidence, full.names = TRUE)
  stopifnot(length(files) > 1, dir.create(staged), all(file.copy(files, staged)))
}
publish_run(output, evidence)
cat(sprintf("External validation %s. Checks: %d. Report: %s\n", if (passed) "passed" else "failed",
            length(metrics), destination))
if (!passed) quit(status = 1L)
if (archive) publish_run(source_dir, staged)
