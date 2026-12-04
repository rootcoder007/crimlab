# SPDX-License-Identifier: AGPL-3.0-or-later
#
# Every C_ symbol the R code calls must exist in the shared object.
#
# This is the check that would have caught the morie defect before release:
# eight .Call sites named a symbol the package never registered, and nothing
# failed until a test asked. Here it is cheap, because the symbols are in the
# object file's dynamic table.
#
#   Rscript dev/symbols.R src/crimlab.so
#
# Exit status is 1 if anything the R code calls is absent, so CI can gate on
# it. Symbols defined but never called are reported and do not fail: some are
# reached from C, or from clab_jrun(), or are entry points for the other
# language bindings.

args <- commandArgs(trailingOnly = TRUE)
so <- if (length(args)) args[1] else "src/crimlab.so"

if (!file.exists(so)) {
  stop("no shared object at ", so, "; build the package first", call. = FALSE)
}

nm <- suppressWarnings(system2("nm", c("-D", "--defined-only", so),
                               stdout = TRUE, stderr = FALSE))
if (!length(nm)) {
  stop("nm returned nothing; is binutils installed?", call. = FALSE)
}
defined <- sub("^[0-9a-fA-F]+\\s+[A-Za-z]\\s+", "", nm)
defined <- unique(defined[nzchar(defined)])

files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
txt <- unlist(lapply(files, readLines, warn = FALSE), use.names = FALSE)
called <- unique(unlist(regmatches(txt, gregexpr("[.]Call\\(\\s*`?(C_[A-Za-z0-9_]+)", txt))))
called <- sub("^[.]Call\\(\\s*`?", "", called)

missing <- sort(setdiff(called, defined))
unused <- sort(setdiff(grep("^C_clab_", defined, value = TRUE), called))

cat("shared object :", so, "\n")
cat("defined C_    :", length(grep("^C_", defined)), "\n")
cat("called from R :", length(called), "\n")

if (length(missing)) {
  cat("\nMISSING, called from R but not in the object:\n")
  for (s in missing) cat("  ", s, "\n")
} else {
  cat("\nevery symbol the R code calls is defined\n")
}

if (length(unused)) {
  cat("\ndefined but not called from R (may be reached from C or another binding):\n")
  for (s in head(unused, 20)) cat("  ", s, "\n")
  if (length(unused) > 20) cat("  ... and", length(unused) - 20, "more\n")
}

if (length(missing)) quit(status = 1L)
