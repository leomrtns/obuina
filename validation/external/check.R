# SPDX-License-Identifier: GPL-3.0-or-later
script <- grep("^--file=", commandArgs(), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", script), mustWork = TRUE))
source(file.path(directory, "common.R"))
invisible(bt_pins(directory))
