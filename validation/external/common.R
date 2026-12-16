# SPDX-License-Identifier: GPL-3.0-or-later
# Shared I/O for the two independent external oracles. It keeps the exact
# inputs, program outputs, tolerances and reference versions for each check.
bt_read <- function(path) {
  read.delim(path, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "")
}

bt_write <- function(table, path) {
  write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

bt_pins <- function(directory) {
  pins <- bt_read(file.path(directory, "reference-packages.tsv"))
  pins$installed <- vapply(pins$package, function(package) {
    if (!requireNamespace(package, quietly = TRUE)) return("missing or not loadable")
    packageDescription(package, fields = "Version")
  }, character(1))
  wrong <- pins$installed != pins$version
  if (any(wrong)) {
    msg <- paste(sprintf("%s: expected %s, found %s", pins$package, pins$version, pins$installed)[wrong],
                 collapse = "\n")
    stop(paste0("Use a validation-only R library with the pinned packages:\n", msg), call. = FALSE)
  }
  pins
}

bt_sha256 <- function(cmake, paths) {
  if (!length(paths)) return(character())
  # Batch paths to avoid shell command-length limits when checks write many
  # artefacts. CMake is already available in the maintainer build.
  groups <- split(seq_along(paths), (seq_along(paths) - 1L) %/% 40L)
  unlist(lapply(groups, function(i) {
    lines <- system2(cmake, c("-E", "sha256sum", shQuote(paths[i])), stdout = TRUE)
    sums <- substr(lines, 1L, 64L)
    if (!is.null(attr(lines, "status")) || length(sums) != length(i) ||
        any(!grepl("^[0-9a-f]{64}$", sums))) stop("Could not hash validation artefact", call. = FALSE)
    sums
  }), use.names = FALSE)
}

bt_case <- function(id, dataset, tips, seed = NA, simulations = NA, source = "", design = "") {
  state <- bt_state
  if (!grepl("^[a-zA-Z0-9_-]+$", id) || id %in% state$cases$case) stop("Invalid or duplicate case ID")
  state$cases[nrow(state$cases) + 1L, ] <- list(id, dataset, tips, seed, simulations, source, design)
  directory <- file.path(state$output, id)
  dir.create(directory)
  directory
}

bt_cli <- function(directory, command, args) {
  prefix <- file.path(directory, "obuina")
  stdout <- file.path(directory, paste0(command, ".stdout.txt"))
  stderr <- file.path(directory, paste0(command, ".stderr.txt"))
  arguments <- c(command, args, "--prefix", prefix)
  # Save one argument per line to retain boundaries without relying on shell syntax.
  writeLines(c(bt_state$cli, arguments), file.path(directory, paste0(command, ".arguments.txt")))
  status <- system2(bt_state$cli, shQuote(arguments), stdout = stdout, stderr = stderr)
  if (status != 0L) {
    stop(sprintf("Obuina %s failed in %s: %s", command, basename(directory),
                 paste(readLines(stderr, warn = FALSE), collapse = " ")), call. = FALSE)
  }
  prefix
}

bt_summary <- function(prefix) {
  table <- bt_read(paste0(prefix, ".summary.tsv"))
  if (!identical(names(table), c("metric", "value")) || anyDuplicated(table$metric))
    stop("Unexpected Obuina summary schema", call. = FALSE)
  setNames(table$value, table$metric)
}

bt_metric <- function(id, check, actual, reference, tolerance) {
  state <- bt_state
  stopifnot(id %in% state$cases$case, length(actual) == 1L, length(reference) == 1L,
            length(tolerance) == 1L, is.finite(tolerance), tolerance >= 0,
            !any(state$metrics$case == id & state$metrics$check == check))
  difference <- abs(actual - reference)
  passed <- is.finite(difference) && difference <= tolerance
  state$metrics[nrow(state$metrics) + 1L, ] <-
    list(id, check, actual, reference, difference, tolerance, passed)
  invisible(passed)
}
