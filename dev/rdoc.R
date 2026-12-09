# The function reference of the bindings, made from the help pages
# (man/*.Rd), the one source of their notation, formulas, variances,
# algorithms, assumptions and references, so that no binding's text
# drifts from R's. From the repository root, after roxygen:
#   Rscript dev/rdoc.R          write every file below
#   Rscript dev/rdoc.R check    exit 1, naming them, when one is stale
#   Rscript dev/rdoc.R list     the documentation elements of each page,
#                               as a table on standard output
# Written: the docstrings of py/crimlab/*.py (between `.. rdoc` lines:
# Parameters and Returns where a docstring has none, the details with
# LaTeX in `.. math::` and :math:, the references); bindings/rust/fdoc.md
# (read by build.rs: Markdown, LaTeX for KaTeX); cli/fdoc.txt
# (read by tools/vendor.sh: plain text); bindings/java/.../Fns.java and
# bindings/npm/lib/fns.d.ts (plain text, the displayed formulas also in
# LaTeX for the typings); cli/fdoc.h (`crimlab help FN`) and
# cli/crimlab-fn.7 (plain text). The arguments listed are those of the
# binding (the table of cli/jrun.cpp, the signature of the Python
# function); their descriptions, and everything else, are the page's.
a <- commandArgs(TRUE)
mode <- if (length(a)) a[1L] else "write"
stopifnot(mode %in% c("write", "check", "list"))
options(useFancyQuotes = FALSE, warn = 1L)

tag <- function(x) {
  t <- attr(x, "Rd_tag")
  if (is.null(t)) "" else t
}
tags <- function(x) vapply(x, tag, "")
flat <- function(x) paste(unlist(x), collapse = "")

# a \doi{} reaches Rd_db() as an \Sexpr: written back as its URL
undoi <- function(x) {
  if (tag(x) == "\\Sexpr") {
    d <- regmatches(flat(x), regexec('Rd_expr_doi\\("([^"]+)"\\)', flat(x)))[[1L]]
    if (length(d) == 2L) {
      # a # of a DOI is part of it, not a fragment
      u <- paste0("https://doi.org/", gsub("#", "%23", d[2L], fixed = TRUE))
      return(structure(list(structure(u, Rd_tag = "VERB")),
                       Rd_tag = "\\url"))
    }
    return(x)
  }
  if (is.list(x)) {
    a <- attributes(x)
    x <- lapply(x, undoi)
    attributes(x) <- a
  }
  x
}
db <- lapply(tools::Rd_db(dir = "."), undoi)
names(db) <- basename(names(db))
page <- list()
for (f in names(db)) {
  rd <- db[[f]]
  for (al in vapply(rd[tags(rd) == "\\alias"], flat, "")) {
    if (is.null(page[[al]])) page[[al]] <- f
  }
}

# the table of cli/jrun.cpp: name -> argument names ("?" marks an
# optional one)
tbl <- local({
  l <- readLines("cli/jrun.cpp")
  i <- grep("^const Ent ents\\[\\] = \\{", l)
  l <- l[(i + 1L):length(l)]
  l <- l[seq_len(match(TRUE, startsWith(l, "};")) - 1L)]
  m <- regmatches(l, regexec('^\\s*\\{"([^"]+)", "([^"]*)"', l))
  m <- m[lengths(m) == 3L]
  stats::setNames(lapply(m, function(x) {
    if (nzchar(x[3L])) strsplit(x[3L], " ", fixed = TRUE)[[1L]] else character()
  }), vapply(m, `[`, "", 2L))
})

# the page of a function without its usage and examples, and of the
# arguments only those in `args` (NULL: all)
part <- function(rd, args = NULL, title = TRUE) {
  keep <- c("\\description", "\\arguments", "\\value", "\\details",
            "\\section", "\\note", "\\references", "\\seealso",
            if (title) "\\title")
  meta <- c("\\name", "\\alias", "\\docType", "\\encoding", "\\keyword",
            "\\concept")
  tg <- tags(rd)
  rd[!(tg %in% c(keep, meta))] <- NULL
  if (!is.null(args)) {
    i <- which(tags(rd) == "\\arguments")
    if (length(i)) {
      it <- rd[[i]]
      drop <- vapply(it, function(e) {
        if (tag(e) != "\\item") return(tag(e) != "TEXT")
        nm <- trimws(strsplit(flat(e[[1L]]), ",", fixed = TRUE)[[1L]])
        !any(nm %in% args)
      }, NA)
      it[drop] <- NULL
      if (any(tags(it) == "\\item")) rd[[i]] <- it else rd[i] <- NULL
    }
  }
  rd
}

# ---- plain text: R's own text rendering (the ASCII form of each formula)
txt <- function(rd) {
  f <- tempfile()
  tools::Rd2txt(rd, out = f, outputEncoding = "UTF-8",
                options = list(underline_titles = FALSE, width = 76L,
                               itemBullet = "* ", sectionIndent = 0L,
                               sectionExtra = 2L, showURLs = TRUE))
  l <- readLines(f, warn = FALSE, encoding = "UTF-8")
  unlink(f)
  l <- sub("\\s+$", "", l)
  # one blank line between paragraphs, none at either end
  l <- l[!(l == "" & c(FALSE, head(l, -1L) == ""))]
  while (length(l) && l[1L] == "") l <- l[-1L]
  while (length(l) && l[length(l)] == "") l <- l[-length(l)]
  l
}

# ---- markup with LaTeX: "md" (rustdoc Markdown, KaTeX) or "rst"
# (Sphinx/numpydoc)
esc <- function(s, fl) {
  if (fl == "md") gsub("([][\\\\`*_<>#|~$&{}!])", "\\\\\\1", s)
  else gsub("([\\\\`*|])", "\\\\\\1", gsub("_(?=\\W|$)", "\\\\_", s,
                                           perl = TRUE))
}
# every ASCII punctuation escaped: the Markdown text is the LaTeX itself
mesc <- function(s) gsub("([[:punct:]])", "\\\\\\1", s)
lx <- function(e) {
  s <- trimws(gsub("\\s+", " ", flat(e[[1L]])))
  s
}
# the characters an autolink cannot hold
uenc <- function(u) {
  for (c1 in c("<", ">", " ", "`")) {
    u <- gsub(c1, sprintf("%%%02X", utf8ToInt(c1)), u, fixed = TRUE)
  }
  u
}
code <- function(s, fl) {
  s <- trimws(gsub("\\s+", " ", s))
  if (fl == "md") {
    if (grepl("`", s, fixed = TRUE)) paste0("`` ", s, " ``")
    else paste0("`", s, "`")
  } else {
    paste0("``", s, "``")
  }
}
# a block (display formula, list) is set off by blank lines: \001 marks
# a paragraph break the prose joiner keeps
brk <- "\001"
mk <- function(x, fl) {
  if (is.character(x) && is.null(attr(x, "Rd_tag"))) return(esc(x, fl))
  t <- tag(x)
  ch <- function(y = x) paste(vapply(y, mk, "", fl = fl), collapse = "")
  switch(t,
    TEXT = esc(flat(x), fl),
    VERB = , RCODE = esc(flat(x), fl),
    COMMENT = "",
    "\\R" = "R",
    "\\dots" = , "\\ldots" = "...",
    "\\cr" = brk,
    "\\tab" = " | ",
    "\\code" = , "\\samp" = , "\\verb" = , "\\env" = , "\\option" = ,
    "\\file" = , "\\command" = , "\\kbd" = , "\\var" = ,
    "\\preformatted" = code(flat(x), fl),
    "\\pkg" = , "\\acronym" = , "\\abbr" = , "\\dfn" = , "\\sQuote" = ,
    "\\dQuote" = , "\\link" = , "\\linkS4class" = , "\\special" = ch(),
    "\\emph" = paste0("*", ch(), "*"),
    "\\bold" = , "\\strong" = paste0("**", ch(), "**"),
    "\\url" = {
      u <- uenc(flat(x))
      # an explicit link: a bare URL ends at the first ( : < or # it cannot hold
      if (fl == "md") paste0("<", u, ">") else paste0("`", u, " <", u, ">`__")
    },
    "\\href" = {
      u <- flat(x[[1L]])
      if (fl == "md") paste0("[", ch(x[[2L]]), "](", u, ")")
      else paste0(ch(x[[2L]]), " (", u, ")")
    },
    "\\doi" = {
      u <- paste0("https://doi.org/", flat(x))
      if (fl == "md") paste0("<", uenc(u), ">") else u
    },
    "\\enc" = ch(x[[1L]]),
    "\\eqn" = {
      s <- lx(x)
      if (fl == "md") paste0("\\\\\\(", mesc(s), "\\\\\\)")
      else paste0(":math:`", s, "`")
    },
    "\\deqn" = {
      s <- lx(x)
      if (fl == "md") paste0(brk, "\\$\\$", mesc(s), "\\$\\$", brk)
      else paste0(brk, ".. math::", brk, "\002", s, brk)
    },
    "\\itemize" = , "\\enumerate" = {
      out <- character()
      for (e in x) {
        if (tag(e) == "\\item") out <- c(out, "")
        else if (length(out)) out[length(out)] <- paste0(out[length(out)],
                                                        mk(e, fl))
      }
      paste0(brk, paste0("- ", squash(out), collapse = "\n"), brk)
    },
    "\\describe" = {
      it <- x[tags(x) == "\\item"]
      out <- vapply(it, function(e) {
        paste0("- ", if (fl == "md") "**" else "*", squash(ch(e[[1L]])),
               if (fl == "md") "**" else "*", ": ", squash(ch(e[[2L]])))
      }, "")
      paste0(brk, paste(out, collapse = "\n"), brk)
    },
    "\\tabular" = paste0(brk, squash(ch(x[[2L]])), brk),
    "\\if" = if (grepl("html|text", flat(x[[1L]]))) ch(x[[2L]]) else "",
    "\\ifelse" = if (grepl("html|text", flat(x[[1L]]))) ch(x[[2L]])
                 else ch(x[[3L]]),
    "\\Sexpr" = , "\\figure" = , "\\out" = , "USERMACRO" = ,
    "\\newcommand" = , "\\renewcommand" = "",
    ch()
  )
}
# lines of at most w characters; a line that would start a list item,
# a heading or a quotation (even inside a code span) is joined to the one
# before
wrap <- function(q, w) {
  l <- strwrap(q, width = w)
  k <- 2L
  while (k <= length(l)) {
    if (grepl("^([-+*>#]|[0-9]+[.)])( |$)|^#|^=+$", l[k])) {
      l[k - 1L] <- paste(l[k - 1L], l[k])
      l <- l[-k]
    } else {
      k <- k + 1L
    }
  }
  l
}
# reStructuredText: an inline literal or math role is not broken across
# lines (its spaces held as \004 until the lines are made), and one that
# touches a letter or digit is set off by an escaped space
rspan <- function(q) {
  m <- gregexpr("``[^`]+``|:math:`[^`]+`", q)[[1L]]
  if (m[1L] < 0) return(q)
  len <- attr(m, "match.length")
  out <- ""
  at <- 1L
  for (k in seq_along(m)) {
    a <- m[k]
    z <- a + len[k] - 1L
    pre <- substr(q, at, a - 1L)
    if (grepl("[[:alnum:]]$", pre)) pre <- paste0(pre, "\\ ")
    sp <- gsub(" ", "\004", substr(q, a, z), fixed = TRUE)
    nx <- substr(q, z + 1L, z + 1L)
    if (grepl("[[:alnum:]]", nx)) sp <- paste0(sp, "\\ ")
    out <- paste0(out, pre, sp)
    at <- z + 1L
  }
  paste0(out, substr(q, at, nchar(q)))
}
squash <- function(s) trimws(gsub("[[:space:]\001]+", " ", s))
# paragraphs: lines joined, blank lines and the \001 marks kept
para <- function(s, fl) {
  s <- gsub("\n[ \t]*\n", brk, s)
  p <- strsplit(s, brk, fixed = TRUE)[[1L]]
  p <- vapply(p, function(q) {
    if (startsWith(q, "- ") && fl == "rst") {
      l <- vapply(strsplit(q, "\n", fixed = TRUE)[[1L]], rspan, "")
      return(paste(gsub("\004", " ", l, fixed = TRUE), collapse = "\n"))
    }
    if (startsWith(q, "\002") || startsWith(q, "- ") ||
        q == ".. math::") {
      return(sub("^\002", "   ", q))
    }
    q <- squash(q)
    # a paragraph that would start a list, heading or block
    q <- if (fl == "md") sub("^([-+=]|[0-9]+[.)])", "\\\\\\1", q)
    else sub("^([-+#]|[0-9]+[.)]|\\.\\.)", "\\\\\\1", q)
    if (fl == "rst") q <- rspan(q)
    l <- wrap(q, if (fl == "md") 92L else 84L)
    paste(gsub("\004", " ", l, fixed = TRUE), collapse = "\n")
  }, "", USE.NAMES = FALSE)
  p <- p[nzchar(trimws(p))]
  out <- character()
  for (q in p) {
    # the formula of a `.. math::` block is indented under it
    if (fl == "rst" && startsWith(q, "   ") && length(out) &&
        out[length(out)] == ".. math::") {
      out <- c(out, "", q)
    } else {
      out <- c(out, if (length(out)) "", q)
    }
  }
  out
}
mkp <- function(x, fl) para(mk(x, fl), fl)

sec <- function(rd, t) rd[tags(rd) == t]
# the details, the sections and the note of a page, then its references
body <- function(rd, fl, refs = TRUE) {
  h <- function(s) if (fl == "md") paste("###", s) else paste0("**", s, "**")
  out <- character()
  for (e in sec(rd, "\\details")) out <- c(out, mkp(e, fl))
  for (e in sec(rd, "\\section")) {
    out <- c(out, if (length(out)) "", h(squash(mk(e[[1L]], fl))), "",
             mkp(e[[2L]], fl))
  }
  for (e in sec(rd, "\\note")) {
    out <- c(out, if (length(out)) "", h("Note"), "", mkp(e, fl))
  }
  if (refs) {
    for (e in sec(rd, "\\references")) {
      out <- c(out, if (length(out)) "", h("References"), "", mkp(e, fl))
    }
  }
  out
}

# ---- the files
fdoc <- function(fun) {
  # one block per function: "@@ name", then its lines
  out <- character()
  for (n in names(tbl)) {
    p <- page[[n]]
    if (is.null(p)) next
    out <- c(out, paste("@@", n), fun(n, db[[p]], sub("\\?$", "", tbl[[n]])))
  }
  out
}
# the plain text of each function, rendered once
memo <- new.env()
asc <- function(n, rd, args) {
  if (is.null(memo[[n]])) memo[[n]] <- txt(part(rd, args, title = FALSE))
  memo[[n]]
}
title <- function(rd) squash(mk(sec(rd, "\\title")[[1L]], "md"))
ttl <- function(rd) squash(flat(sec(rd, "\\title")[[1L]]))

rust <- function(n, rd, args) {
  arg <- character()
  for (e in sec(part(rd, args), "\\arguments")) {
    for (it in e[tags(e) == "\\item"]) {
      arg <- c(arg, paste0("- ", code(squash(flat(it[[1L]])), "md"), ": ",
                           squash(mk(it[[2L]], "md"))))
    }
  }
  v <- unlist(lapply(sec(rd, "\\value"), mkp, fl = "md"))
  c(paste0(title(rd), "."), "",
    unlist(lapply(sec(rd, "\\description"), mkp, fl = "md")),
    if (length(arg)) c("", "### Arguments", "", arg),
    if (length(v)) c("", "### Value", "", v),
    { b <- body(rd, "md"); if (length(b)) c("", b) })
}

wr <- function(f, l) {
  new <- enc2utf8(paste0(paste(l, collapse = "\n"), "\n"))
  old <- if (file.exists(f)) {
    paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  }
  if (!identical(old, sub("\n$", "", new))) {
    stale <<- c(stale, f)
    if (mode == "write") {
      con <- file(f, "wb")
      writeBin(charToRaw(new), con)
      close(con)
    }
  }
}
stale <- character()

cstr <- function(l) {
  # C string literal pieces, one per line; bytes above 127 as octal
  s <- gsub("([\"\\\\])", "\\\\\\1", l)
  s <- vapply(s, function(x) {
    b <- as.integer(charToRaw(enc2utf8(x)))
    paste(ifelse(b > 127L, sprintf("\\%03o", b), rawToChar(as.raw(b),
                                                           multiple = TRUE)),
          collapse = "")
  }, "", USE.NAMES = FALSE)
  paste0("    \"", s, "\\n\"")
}

jkw <- c("abstract", "assert", "boolean", "break", "byte", "case", "catch",
         "char", "class", "const", "continue", "default", "do", "double",
         "else", "enum", "extends", "final", "finally", "float", "for",
         "goto", "if", "implements", "import", "instanceof", "int",
         "interface", "long", "native", "new", "package", "private",
         "protected", "public", "return", "short", "static", "strictfp",
         "super", "switch", "synchronized", "this", "throw", "throws",
         "transient", "try", "void", "volatile", "while", "true", "false",
         "null", "var", "record", "yield")
html <- function(l) {
  l <- gsub("&", "&amp;", l, fixed = TRUE)
  l <- gsub("<", "&lt;", l, fixed = TRUE)
  l <- gsub(">", "&gt;", l, fixed = TRUE)
  l <- gsub("@", "&#64;", l, fixed = TRUE)
  l <- gsub("\\", "&#92;", l, fixed = TRUE)
  gsub("*/", "*&#47;", l, fixed = TRUE)
}
dsp <- function(rd, inl = FALSE) {
  # the LaTeX of every displayed formula of a page (and with `inl`, of
  # every inline one that holds more than a symbol)
  r <- character()
  walk <- function(e) {
    if (tag(e) == "\\deqn" ||
        inl && tag(e) == "\\eqn" && grepl("[\\\\^_=]", lx(e))) {
      r <<- c(r, lx(e))
    }
    else if (is.list(e)) for (k in e) walk(k)
  }
  walk(rd)
  r
}
argd <- function(n) {
  a <- tbl[[n]]
  if (length(a)) paste0("arguments: ", paste(a, collapse = " "),
                        "; ? marks an optional one")
  else "no arguments"
}

files <- function() {
  # REUSE-IgnoreStart
  sp <- c("// SPDX-License-Identifier: GPL-3.0-or-later",
          "// Copyright 2026 Vansh Singh Ruhela (rootcoder007)")
  # REUSE-IgnoreEnd
  made <- "Made by dev/rdoc.R from man/*.Rd and cli/jrun.cpp; do not edit."
  # Rust and Go: read by build.rs and tools/vendor.sh
  wr("bindings/rust/fdoc.md", c(paste("<!--", made, "-->"), fdoc(rust)))
  wr("cli/fdoc.txt", c(paste("#", made), fdoc(asc)))
  # the command line
  ent <- character()
  man <- character()
  for (n in names(tbl)) {
    p <- page[[n]]
    if (is.null(p)) next
    rd <- db[[p]]
    l <- c(paste0(n, ": ", ttl(rd)), paste0("(", argd(n), ")"), "",
           asc(n, rd, sub("\\?$", "", tbl[[n]])))
    ent <- c(ent, paste0("  {\"", n, "\","), cstr(l), "  },")
    m <- gsub("\\", "\\e", l, fixed = TRUE)
    m <- sub("^([.'])", "\\\\&\\1", m)
    man <- c(man, ".SS", n, ".nf", m, ".fi")
  }
  wr("cli/fdoc.h", c(sp, paste("//", made), "// crimlab help FN prints",
                     "// the entry of FN.",
                     "struct Fdoc {", "  const char *n, *d;", "};",
                     "static const Fdoc fdoc[] = {", ent, "};"))
  # REUSE-IgnoreStart
  wr("cli/crimlab-fn.7", c(
    ".\\\" SPDX-License-Identifier: GPL-3.0-or-later",
    ".\\\" Copyright 2026 Vansh Singh Ruhela (rootcoder007)",
    paste(".\\\"", made),
    ".TH CRIMLAB-FN 7 2026-11-29 crimlab \"Miscellaneous\"",
    ".SH NAME",
    "crimlab-fn \\- the functions of crimlab, their formulas and references",
    ".SH DESCRIPTION",
    "Each function of",
    ".BR crimlab (1)",
    "with its arguments and, from its R help page, what it returns, its",
    "notation, formulas, variance, algorithm, assumptions and references,",
    "the formulas in plain text. The same text is printed by",
    ".B crimlab help",
    ".IR fn .",
    ".SH FUNCTIONS", man,
    ".SH SEE ALSO", ".BR crimlab (1)"))
  # REUSE-IgnoreEnd
  # Java
  jv <- character()
  for (n in names(tbl)) {
    p <- page[[n]]
    m <- if (n %in% jkw) paste0(n, "_") else n
    d <- if (is.null(p)) character() else {
      rd <- db[[p]]
      c(html(paste0(ttl(rd), ".")), "",
        "<pre>", html(asc(n, rd, sub("\\?$", "", tbl[[n]]))), "</pre>")
    }
    jv <- c(jv, "", "  /**",
            paste0("   * ", c(paste0("{@code ", n, "()} of the R package (",
                                     argd(n), ")."), "", d), "") |>
              sub(pattern = " +$", replacement = ""),
            "   *",
            "   * @param args the named arguments, a JSON object",
            "   * @return the result as JSON",
            "   */",
            paste0("  public static String ", m,
                   "(String args) {"),
            paste0("    return Crimlab.jrun(\"", n, "\", args);"), "  }")
  }
  wr("bindings/java/src/main/java/io/github/rootcoder007/crimlab/Fns.java",
     c(sp, "", paste("//", made), "", "package io.github.rootcoder007.crimlab;",
       "", "/**",
       " * Every function of the table, by its R name (one that is a Java",
       " * keyword with {@code _} after it): {@code Fns.cramerv(json)} is",
       " * {@code Crimlab.jrun(\"cramerv\", json)}. Each entry is the R help",
       " * page of the function: what it returns, its notation, formulas,",
       " * variance, algorithm, assumptions and references, the formulas in",
       " * plain text.",
       " */",
       "public final class Fns {", "  private Fns() {}", jv, "}"))
  # TypeScript
  ts <- character()
  for (n in names(tbl)) {
    p <- page[[n]]
    d <- if (is.null(p)) character() else {
      rd <- db[[p]]
      f <- unique(dsp(rd, inl = TRUE))
      c(paste0(ttl(rd), "."), "", asc(n, rd, sub("\\?$", "", tbl[[n]])),
        if (length(f)) c("", "The formulas in LaTeX:", "",
                         "```latex", f, "```"))
    }
    d <- gsub("*/", "*\\/", c(paste0("`", n, "()` of the R package (",
                                     argd(n), ")."), "", d), fixed = TRUE)
    d <- sub("^(\\s*)@", "\\1(at)", d)
    ts <- c(ts, "  /**", sub(" +$", "", paste0("   * ", d)), "   */",
            paste0("  ", n, "(args?: Record<string, unknown> | string): Json;"))
  }
  wr("bindings/npm/lib/fns.d.ts",
     c(sp, paste("//", made), "import type { Json } from \"./index.js\";",
       "/** Every function as a method, by its R name. */",
       "export interface Fns {", ts, "}"))
  # the bibliography of the Python manual
  wr("py/docs/refs.bib", c(paste("%", made), bib()))
  # Python
  py()
}

# every reference of the pages, once, as a BibTeX entry whose title is
# the reference as the page writes it (the pages hold no fields to
# split it into) and whose doi or url is the one the page gives
bib <- function() {
  seen <- character()
  keys <- character()
  out <- character()
  for (f in sort(names(db), method = "radix")) {
    for (e in sec(db[[f]], "\\references")) {
      for (r in para(mk(e, "rst"), "rst")) {
        r <- squash(gsub("\\\\([\\\\`*|_])", "\\1", r))
        r <- gsub("\\*", "", r, fixed = FALSE)
        r <- gsub("`([^ `]+) <[^>]*>`__", "\\1", r)
        for (c1 in c("<", ">", " ", "`", "#")) {
          r <- gsub(sprintf("%%%02X", utf8ToInt(c1)), c1, r, fixed = TRUE)
        }
        if (!nzchar(r) || r %in% seen) next
        seen <- c(seen, r)
        u <- regmatches(r, regexpr("https?://[^ ]+[^ .,;)]", r))
        d <- sub("^https://doi.org/", "", u[startsWith(u, "https://doi.org/")])
        t <- trimws(sub("https?://[^ ]+$", "", r))
        k <- tolower(gsub("[^A-Za-z]", "", strsplit(t, "[ ,]")[[1L]][1L]))
        y <- regmatches(t, regexpr("(1[89]|20)[0-9]{2}", t))
        k <- paste0(if (nzchar(k)) k else "ref", if (length(y)) y)
        k0 <- k
        i <- 1L
        while (k %in% keys) {
          k <- paste0(k0, letters[i])
          i <- i + 1L
        }
        keys <- c(keys, k)
        tb <- gsub("([&%#_$])", "\\\\\\1", t)
        out <- c(out, paste0("@misc{", k, ","),
                 paste0("  title = {{", tb, "}},"),
                 if (length(y)) paste0("  year = {", y, "},"),
                 if (length(d)) paste0("  doi = {", d[1L], "},")
                 else if (length(u)) paste0("  url = {", u[1L], "},"),
                 paste0("  note = {", f, "}"), "}", "")
      }
    }
  }
  out
}

# ---- Python: the docstrings of the functions with a help page
py <- function() {
  for (f in sort(Sys.glob("py/crimlab/*.py"), method = "radix")) {
    l <- readLines(f, warn = FALSE, encoding = "UTF-8")
    wr(f, pydoc(l, basename(f) == "_j.py"))
  }
}
pdef <- function(l, i) {
  # the def starting at line i: its argument names and the line of its
  # docstring's opening quotes
  j <- i
  while (!grepl("\\)\\s*(->.*)?:\\s*(#.*)?$", l[j])) j <- j + 1L
  sig <- paste(l[i:j], collapse = " ")
  inner <- sub("^def\\s+\\w+\\((.*)\\)\\s*(->.*)?:\\s*$", "\\1", sig)
  # top-level commas only
  dep <- 0L
  cur <- ""
  parts <- character()
  for (c1 in strsplit(inner, "")[[1L]]) {
    if (c1 %in% c("(", "[", "{")) dep <- dep + 1L
    if (c1 %in% c(")", "]", "}")) dep <- dep - 1L
    if (c1 == "," && dep == 0L) {
      parts <- c(parts, cur)
      cur <- ""
    } else {
      cur <- paste0(cur, c1)
    }
  }
  parts <- trimws(c(parts, cur))
  an <- sub("^\\*{0,2}(\\w+).*$", "\\1", parts[grepl("^\\*{0,2}\\w", parts)])
  list(args = an, end = j)
}
pydoc <- function(l, jpy) {
  # drop what an earlier run wrote
  b <- grep("^\\s*\\.\\. rdoc begin", l)
  e <- grep("^\\s*\\.\\. rdoc end", l)
  stopifnot(length(b) == length(e))
  if (length(b)) {
    drop <- unlist(Map(function(x, y) {
      k <- x:y
      if (y < length(l) && l[y + 1L] == "") k <- c(k, y + 1L)
      if (x > 1L && l[x - 1L] == "") k <- c(x - 1L, k)
      k
    }, b, e))
    l <- l[-drop]
  }
  i <- length(l)
  while (i >= 1L) {
    m <- regmatches(l[i], regexec("^def ([a-z][A-Za-z0-9_]*)\\(", l[i]))[[1L]]
    if (length(m) == 2L && !is.null(page[[m[2L]]])) {
      l <- pyone(l, i, m[2L], jpy)
    }
    i <- i - 1L
  }
  l
}
pyone <- function(l, i, n, jpy) {
  d <- pdef(l, i)
  q <- d$end + 1L
  if (q > length(l) || !grepl('^    r?"""', l[q])) return(l)
  raw <- grepl('^    r"""', l[q])
  # the docstring's last line
  if (grepl('""".*"""', l[q])) {
    # a one-line docstring, written over three lines
    l <- append(l, c("", '    """'), q)
    l[q] <- sub('"""\\s*$', "", l[q])
  }
  z <- q + 1L
  while (!grepl('"""', l[z])) z <- z + 1L
  ds <- l[q:z]
  rd <- db[[page[[n]]]]
  hd <- which(grepl("^    -{3,}$", ds) & c(FALSE, grepl("^    \\w", head(ds, -1L))))
  hn <- trimws(ds[hd - 1L])
  pos <- function(s) {
    k <- hd[hn %in% s]
    if (length(k)) min(k) - 1L else length(ds)
  }
  ind <- function(x) ifelse(nzchar(x), paste0("    ", x), "")
  blk <- function(x) {
    x <- unlist(lapply(x, function(y) {
      if (nzchar(y)) strsplit(y, "\n", fixed = TRUE)[[1L]] else ""
    }))
    c("", "    .. rdoc begin", "", ind(x), "", "    .. rdoc end", "")
  }
  # Parameters and Returns where the docstring has none (each)
  hp <- any(grepl("^    Parameters$", ds))
  hr <- any(grepl("^    Returns$", ds))
  if (!hp || !hr) {
    pa <- character()
    ar <- sec(rd, "\\arguments")
    for (a in if (hp) character() else setdiff(d$args, "self")) {
      ra <- sub("_$", "", a)
      for (e in ar) for (it in e[tags(e) == "\\item"]) {
        nm <- trimws(strsplit(flat(it[[1L]]), ",", fixed = TRUE)[[1L]])
        if (ra %in% nm) {
          w <- strwrap(rspan(squash(mk(it[[2L]], "rst"))), width = 84L,
                       indent = 4L, exdent = 4L)
          pa <- c(pa, a, gsub("\004", " ", w, fixed = TRUE))
          break
        }
      }
    }
    v <- if (hr) character() else {
      unlist(lapply(sec(rd, "\\value"), mkp, fl = "rst"))
    }
    g <- c(if (length(pa)) c("Parameters", "----------", pa),
           if (length(v)) c(if (length(pa)) "", "Returns", "-------", v))
    if (length(g)) {
      # before the first section, or after Parameters when that is there
      k <- hd
      if (hp) k <- k[k > hd[hn == "Parameters"][1L]]
      at <- if (length(k)) min(k) - 2L else length(ds) - 1L
      ds <- append(ds, blk(g), at)
    }
  }
  # Notes: the details, sections and references
  hd <- which(grepl("^    -{3,}$", ds) & c(FALSE, grepl("^    \\w", head(ds, -1L))))
  hn <- trimws(ds[hd - 1L])
  nb <- body(rd, "rst")
  if (length(nb)) {
    if ("Notes" %in% hn) {
      k <- hd[hn == "Notes"][1L]
      nxt <- hd[hd > k]
      at <- if (length(nxt)) min(nxt) - 2L else length(ds) - 1L
      # in _j.py, the Notes were the plain formulas of the page: replaced
      if (jpy) {
        if (at > k) ds <- ds[-((k + 1L):at)]
        at <- k
      }
      ds <- append(ds, blk(c("From the R help page:", "", nb)), at)
    } else {
      at <- pos(c("References", "Examples")) - 1L
      ds <- append(ds, blk(c("Notes", "-----", "", nb)), at)
    }
  }
  if (!raw) ds <- gsub("\\", "\\\\", ds, fixed = TRUE) |> unesc(ds0 = l[q:z])
  c(l[seq_len(q - 1L)], ds, l[-seq_len(z)])
}
# the docstring lines that were there before keep their backslashes
unesc <- function(ds, ds0) {
  k <- match(gsub("\\", "\\\\", ds0, fixed = TRUE), ds)
  ds[k[!is.na(k)]] <- ds0[!is.na(k)]
  ds
}

# ---- list: the documentation elements of each page
lst <- function() {
  ex <- sub("^export\\((.*)\\)$", "\\1",
            grep("^export\\(", readLines("NAMESPACE"), value = TRUE))
  cat(paste("page", "fns", "kind", "notation", "formula", "ascii",
            "variance", "algorithm", "assumptions", "refs", "doi",
            sep = "\t"), "\n", sep = "")
  for (f in sort(names(db), method = "radix")) {
    rd <- db[[f]]
    al <- vapply(sec(rd, "\\alias"), flat, "")
    fx <- intersect(al, ex)
    if (!length(fx)) next
    dt <- flat(sec(rd, "\\docType"))
    tl <- tolower(ttl(rd))
    s <- tolower(paste(vapply(rd[tags(rd) %in% c("\\details", "\\section",
                                                 "\\value")], flat, ""),
                       collapse = " "))
    sh <- tolower(vapply(sec(rd, "\\section"), function(e) flat(e[[1L]]), ""))
    kind <- if (dt %in% c("data", "package")) dt
      else if (all(grepl("^(print|format|summary|plot|autoplot|as)\\.", fx)))
        "method"
      else if (grepl(paste0("^(read|write|download|fetch|get|plot|draw|map|",
                            "palette|colour|color|list|open|cache|save|",
                            "export|import|print|show|figure|update)"), tl) ||
               grepl("data set|dataset|palette|downloads|reads |writes ", tl))
        "noncomp"
      else "comp"
    eq <- dsp(rd)
    has <- function(p) as.integer(grepl(p, s, perl = TRUE))
    two <- local({
      r <- TRUE
      walk <- function(e) {
        if (tag(e) %in% c("\\eqn", "\\deqn") && length(e) < 2L &&
            grepl("\\\\[A-Za-z]", flat(e[[1L]]))) r <<- FALSE
        else if (is.list(e)) for (k in e) walk(k)
      }
      walk(rd)
      r
    })
    inl <- grepl("\\eqn", paste(deparse(rd), collapse = ""), fixed = TRUE)
    rf <- vapply(sec(rd, "\\references"), flat, "")
    cat(paste(f, paste(fx, collapse = ","), kind,
              as.integer(any(grepl("notation", sh)) ||
                         grepl("notation", s, fixed = TRUE)),
              as.integer(length(eq) > 0L || inl), as.integer(two),
              has("varian|standard error|confidence|interval"),
              as.integer(any(grepl("algorithm", sh))) +
                has("iterat|newton|converge|bisection|optimi[sz]|closed form|em algorithm|irls|quadrature|simplex"),
              has("assum"),
              as.integer(length(rf) > 0L),
              as.integer(any(grepl("doi|https?://", rf)) ||
                         any(grepl("\\doi", vapply(sec(rd, "\\references"),
                                                   function(e) paste(deparse(e), collapse = ""), ""),
                                   fixed = TRUE))),
              sep = "\t"), "\n", sep = "")
  }
}

if (mode == "list") {
  lst()
} else {
  files()
  if (length(stale)) {
    cat(if (mode == "check") "rdoc.R: stale (run Rscript dev/rdoc.R):" else
        "rdoc.R: wrote", stale, sep = "\n  ")
    cat("\n")
    if (mode == "check") quit(status = 1L)
  } else {
    cat("rdoc.R: every file is current\n")
  }
}
