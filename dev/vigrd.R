# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Reads a package's help pages and writes, for each page, what a vignette
# generator needs: aliases, title, the first paragraph of the description and
# the example code as R CMD check runs it. A first paragraph that ends at a
# display formula (in ":" or ",") is cut back to its last full sentence, or
# else replaced by the title.
#   Rscript vigrd.R <package dir> <out.json>
a <- commandArgs(TRUE)
pkg <- a[1L]
out <- a[2L]
esc <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  s <- gsub("\r", "", s, fixed = TRUE)
  gsub("\n", "\\n", s, fixed = TRUE)
}
txt <- function(rd, tag) {
  i <- which(vapply(rd, function(x) identical(attr(x, "Rd_tag"), tag), NA))
  if (!length(i)) return("")
  tf <- tempfile()
  on.exit(unlink(tf))
  x <- rd[[i[1L]]]
  s <- paste(utils::capture.output(tools::Rd2txt(
    structure(list(x), class = "Rd"), fragment = TRUE,
    options = list(underline_titles = FALSE, width = 10000L,
                   code_quote = TRUE, itemBullet = "* "))), collapse = "\n")
  s
}
# rd with the full stops of formulas, code and links hidden (as U+2024),
# so that none of them ends a sentence.
quiet <- c("\\eqn", "\\deqn", "\\code", "\\verb", "\\samp", "\\link",
           "\\url", "\\href", "\\doi", "\\pkg", "\\file")
hide <- function(x, inside = FALSE) {
  inside <- inside || isTRUE(attr(x, "Rd_tag") %in% quiet)
  a <- attributes(x)
  if (is.list(x)) {
    x <- lapply(x, hide, inside = inside)
  } else if (inside && is.character(x)) {
    x <- gsub(".", "\u2024", x, fixed = TRUE)
  }
  attributes(x) <- a
  x
}
# words whose full stop ends no sentence (and single capitals, initials)
abbr <- c("e.g", "i.e", "cf", "vs", "al", "etc", "approx", "ca", "no",
          "eq", "eqs", "fig", "sec", "ch", "ed", "eds", "p", "pp", "vol",
          "st", "dr", "mr", "mrs", "ms", "jr", "inc", "co", "ltd", "u.s")
# s cut back to its last full sentence when it does not end in ".", "?" or
# "!"; ti when no full sentence is left.
cut <- function(s, ti) {
  if (grepl("[.?!]$", s)) return(s)
  at <- gregexpr(". ", s, fixed = TRUE)[[1L]]
  at <- at[at > 0L]
  end <- vapply(at, function(i) {
    w <- sub(".*[[:space:](\"\u2018\u201c]", "", substr(s, 1L, i - 1L))
    !(tolower(w) %in% abbr || grepl("^[A-Z]$", w))
  }, NA)
  at <- at[end]
  if (length(at)) substr(s, 1L, max(at)) else ti
}
fs <- sort(list.files(file.path(pkg, "man"), pattern = "[.]Rd$", full.names = TRUE))
rows <- character(0)
for (f in fs) {
  rd <- tools::parse_Rd(f, permissive = TRUE)
  tags <- vapply(rd, function(x) attr(x, "Rd_tag"), "")
  al <- vapply(rd[tags == "\\alias"], function(x) paste(unlist(x), collapse = ""), "")
  kw <- vapply(rd[tags == "\\keyword"], function(x) paste(unlist(x), collapse = ""), "")
  if ("internal" %in% kw) next
  ti <- gsub("\\s+", " ", trimws(paste(unlist(rd[tags == "\\title"]), collapse = "")))
  de <- txt(hide(rd), "\\description")
  de <- trimws(strsplit(sub("^Description:\\s*", "", de), "\n[ \t]*\n")[[1L]])
  de <- de[nzchar(de) & !grepl("^Description:$", de)]
  de <- if (length(de)) gsub("\\s+", " ", de[1L]) else ""
  de <- gsub("\u2024", ".", cut(de, ti), fixed = TRUE)
  ex <- ""
  if ("\\examples" %in% tags) {
    tf <- tempfile(fileext = ".R")
    tools::Rd2ex(rd, tf, commentDontrun = TRUE, commentDonttest = FALSE)
    if (file.exists(tf)) {
      l <- readLines(tf, warn = FALSE)
      k <- grep("^### \\*\\* Examples", l)
      if (length(k)) l <- l[-seq_len(k[1L])]
      l <- l[!grepl("^## (No test|End\\(No test\\)|Don't show|End\\(Don't show\\))", l)]
      while (length(l) && !nzchar(trimws(l[1L]))) l <- l[-1L]
      while (length(l) && !nzchar(trimws(l[length(l)]))) l <- l[-length(l)]
      # @examplesIf is written by Rd2ex as a gate around the whole example.
      # The guide shows the example, not the gate that decides whether
      # examples run at all, so the wrapper is removed here.
      if (length(l) >= 2L && grepl("^if [(]isTRUE[(]getOption", l[1L])) {
        l <- l[-1L]
        if (grepl("^[}][)] # examplesIf", l[length(l)])) l <- l[-length(l)]
      }
      ex <- paste(l, collapse = "\n")
      unlink(tf)
    }
  }
  rows[length(rows) + 1L] <- sprintf(
    "{\"file\":\"%s\",\"aliases\":[%s],\"title\":\"%s\",\"desc\":\"%s\",\"ex\":\"%s\"}",
    esc(basename(f)), paste(sprintf("\"%s\"", esc(al)), collapse = ","),
    esc(ti), esc(de), esc(ex))
}
writeLines(c("[", paste(rows, collapse = ",\n"), "]"), out, useBytes = TRUE)
cat(length(rows), "pages ->", out, "\n")
