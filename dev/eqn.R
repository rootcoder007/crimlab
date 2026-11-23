# The \eqn{} and \deqn{} of the help pages that hold a LaTeX command and
# have no ASCII form, which the text help shows as raw LaTeX; "garbled"
# are those whose text rendering runs a command into the next
# (\hat\theta printed as \hattheta). From the repository root:
#   Rscript dev/eqn.R          # counts, and the garbled ones
#   Rscript dev/eqn.R all      # every such formula, page by page
#   Rscript dev/eqn.R first    # the first such \eqn of each exported page
all <- "all" %in% commandArgs(TRUE)
first <- "first" %in% commandArgs(TRUE)
ex <- sub("^export\\((.*)\\)$", "\\1",
          grep("^export\\(", readLines("NAMESPACE"), value = TRUE))
txt <- function(x) paste(unlist(x), collapse = "")
walk <- function(x, out = character()) {
  for (e in x) {
    tg <- attr(e, "Rd_tag")
    if (identical(tg, "\\eqn") || identical(tg, "\\deqn")) {
      s <- txt(e[[1L]])
      if (length(e) == 1L && grepl("\\\\[A-Za-z]", s)) {
        out <- c(out, stats::setNames(s, tg))
      }
    } else if (is.list(e)) {
      out <- walk(e, out)
    }
  }
  out
}
# the commands the text help leaves in that are not in the source
rend <- function(s, tg) {
  f <- tempfile(fileext = ".Rd")
  writeLines(c("\\name{x}\\alias{x}\\title{x}",
               paste0("\\description{", tg, "{", s, "}}")), f)
  o <- paste(utils::capture.output(tools::Rd2txt(f)), collapse = " ")
  got <- regmatches(o, gregexpr("\\\\[A-Za-z]+", o))[[1L]]
  src <- regmatches(s, gregexpr("\\\\[A-Za-z]+", s))[[1L]]
  # a command printed without its backslash runs into the letter before it
  # (z\sqrt printed as zsqrt)
  gone <- substring(setdiff(src, got), 2L)
  glued <- gone[vapply(gone, function(g) {
    grepl(paste0("[A-Za-z]\\\\", g, "(?![A-Za-z])"), s, perl = TRUE)
  }, NA)]
  c(setdiff(got, src), glued)
}
n <- c(eqn = 0L, deqn = 0L)
pg <- 0L
for (f in list.files("man", "\\.Rd$", full.names = TRUE)) {
  rd <- tools::parse_Rd(f, encoding = "UTF-8")
  q <- walk(rd)
  if (!length(q)) next
  e1 <- q[names(q) == "\\eqn"]
  n <- n + c(length(e1), length(q) - length(e1))
  pg <- pg + (length(e1) > 0L)
  al <- vapply(Filter(function(e) identical(attr(e, "Rd_tag"), "\\alias"),
                      rd), txt, "")
  for (i in seq_along(q)) {
    g <- rend(q[[i]], names(q)[[i]])
    if (length(g)) cat("garbled", basename(f), q[[i]], "->", g, "\n")
  }
  if (all) cat(basename(f), ":", paste(q, collapse = " | "), "\n")
  if (first && length(e1) && any(al %in% ex)) {
    cat(basename(f), ":", e1[[1L]], "\n")
  }
}
cat(n[["eqn"]], "one-argument \\eqn with a LaTeX command, on", pg,
    "pages;", n[["deqn"]], "such \\deqn\n")
