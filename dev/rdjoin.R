# SPDX-License-Identifier: GPL-3.0-or-later
# The lines of each paragraph of the help pages joined into one, in the copy
# of man/ that dev/cran_build.sh puts in the CRAN tarball (never in the
# repository, whose Rd is what roxygen writes).
#
# Why: R's Rd parser makes a node of every source line, and the time R CMD
# check spends turning the 774 pages into HTML (twice), LaTeX and text grows
# with the number of nodes; roxygen keeps the line breaks of the comments
# it reads. A paragraph on one line renders exactly as the same paragraph on
# several: HTML and LaTeX both treat a line break inside a paragraph as a
# space. Measured: 13% less time in Rd2HTML, identical pages.
#
# Proof, for every page: the HTML and the LaTeX of the page before and after
# are equal once runs of white space are made one space, and the page parses
# again without warnings. Any page that fails is left as it was and the
# build stops.
#
#   Rscript dev/rdjoin.R man
dir <- commandArgs(TRUE)[1]
tag <- function(x) { t <- attr(x, "Rd_tag"); if (is.null(t)) "" else t }
para <- function(e) grepl("^[ \t]*\n$", e)   # a blank line: a paragraph break
join <- function(x) {
  if (!is.list(x)) return(x)
  a <- attributes(x)
  y <- lapply(x, join)
  r <- list()
  i <- 1L
  while (i <= length(y)) {
    e <- y[[i]]
    if (tag(e) == "TEXT" && !para(e) && grepl("\n$", e)) {
      at <- attributes(e)
      s <- e
      j <- i + 1L
      while (j <= length(y) && tag(y[[j]]) == "TEXT" && !para(y[[j]]) &&
             grepl("\n$", s)) {
        s <- paste0(sub("[ \t]*\n$", " ", s), sub("^[ \t]+", "", y[[j]]))
        j <- j + 1L
      }
      e <- s
      attributes(e) <- at
      i <- j
    } else {
      i <- i + 1L
    }
    r[[length(r) + 1L]] <- e
  }
  a$names <- NULL
  attributes(r) <- a
  r
}
norm <- function(f) gsub("[[:space:]]+", " ", paste(readLines(f, warn = FALSE), collapse = " "))
render <- function(rd) {
  h <- tempfile(); l <- tempfile()
  suppressWarnings({
    tools::Rd2HTML(rd, h, stages = c("build", "install", "render"))
    tools::Rd2latex(rd, l, stages = c("build", "install", "render"))
  })
  c(norm(h), norm(l))
}
files <- list.files(dir, pattern = "[.]Rd$", full.names = TRUE)
n0 <- n1 <- 0
bad <- character()
for (f in files) {
  rd <- tools::parse_Rd(f, encoding = "UTF-8")
  out <- paste(as.character(join(rd), deparse = TRUE), collapse = "")
  g <- tempfile(fileext = ".Rd")
  writeLines(enc2utf8(out), g, sep = "", useBytes = TRUE)
  ok <- tryCatch({
    rd2 <- withCallingHandlers(tools::parse_Rd(g, encoding = "UTF-8"),
                               warning = function(w) stop(w))
    identical(render(rd), render(rd2))
  }, error = function(e) FALSE)
  if (!ok) { bad <- c(bad, basename(f)); next }
  n0 <- n0 + length(readLines(f, warn = FALSE))
  n1 <- n1 + length(readLines(g, warn = FALSE))
  file.copy(g, f, overwrite = TRUE)
}
cat(sprintf("rdjoin: %d pages, %d lines became %d\n", length(files), n0, n1))
if (length(bad)) {
  cat("rdjoin: these pages would render differently and were left as they were:\n ",
      paste(bad, collapse = "\n  "), "\n")
  quit(status = 1)
}
