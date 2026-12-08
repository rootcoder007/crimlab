# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# For dev/rdeqn.py.
#   Rscript dev/rdeqn.R txt SYN OUT.json   the text Rd2txt writes for each
#     equation of the pages in SYN (between QQkQQ markers), by page
#   Rscript dev/rdeqn.R cmp OLD NEW         stop unless every page of NEW
#     renders to the same LaTeX, text and HTML as the page of OLD
a <- commandArgs(TRUE)
mac <- if (a[1] == "cmp") tools::loadPkgRdMacros(dirname(normalizePath(a[3])))
rd <- function(f) if (is.null(mac)) tools::parse_Rd(f, encoding = "UTF-8") else tools::parse_Rd(f, macros = mac, encoding = "UTF-8")
fs <- list.files(a[2], "\\.Rd$")

if (a[1] == "txt") {
  out <- list()
  for (f in fs) {
    o <- tempfile()
    tools::Rd2txt(rd(file.path(a[2], f)), o, options = list(width = 1e6L, underline_titles = FALSE))
    x <- paste(readLines(o, encoding = "UTF-8"), collapse = "\n")
    k <- 0L; t <- character()
    repeat {
      m <- regmatches(x, regexec(sprintf("QQ%dQQ (.*?) QQ%dQQ", k, k), x))[[1]]
      if (!length(m)) break
      t <- c(t, m[2]); k <- k + 1L
    }
    out[[f]] <- t
  }
  jsonlite::write_json(out, a[3], auto_unbox = FALSE)
} else {
  bad <- character()
  for (f in fs) {
    r <- lapply(c(a[2], a[3]), function(d) {
      x <- rd(file.path(d, f)); o <- tempfile()
      c(latex = paste(capture.output(tools::Rd2latex(x, stdout())), collapse = "\n"),
        txt = { tools::Rd2txt(x, o, package = "crimlab"); paste(readLines(o), collapse = "\n") },
        html = paste(capture.output(tools::Rd2HTML(x, stdout(), package = "crimlab")), collapse = "\n"))
    })
    d <- names(r[[1]])[r[[1]] != r[[2]]]
    if (length(d)) bad <- c(bad, paste(f, paste(d, collapse = ",")))
  }
  if (length(bad)) {
    writeLines(sub(" .*", "", bad), file.path(dirname(a[2]), "bad.txt"))
    writeLines(c("rdeqn: pages that render differently:", head(bad, 20)))
    quit(status = 1)
  }
  cat("rdeqn:", length(fs), "pages render the same in LaTeX, text and HTML\n")
}
