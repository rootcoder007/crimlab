# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Forecasts from a kept forest, in R and outside it
#'
#' `rfprd()` forecasts new rows from a forest kept by [rfor()] or [rfcls()]
#' with `keep = TRUE`: the result itself, its `mdl`, or that model as JSON
#' text or a JSON file. The command line, Python and the other bindings
#' have the same function on the same model (`crimlab rfprd`), and the
#' forecasts are the same to the last bit. `frmdl()` writes the model as
#' JSON (to `file`, when given) and reads JSON back into a result that
#' [predict()] takes.
#'
#' @section Setting and notation:
#' A kept forest is \eqn{B} trees over \eqn{p} columns. Node \eqn{k} (from
#' 0, over the whole forest) is a split on column \eqn{j_k \ge 0}{j_k >= 0}
#' or a leaf (\eqn{j_k = -1}{j_k = -1}). A numeric split sends a row
#' \eqn{x} to its left child when \eqn{x_{j_k} \le c_k}{x_(j_k) <= c_k};
#' a split of [rfcls()] on a column of \eqn{L} categories sends category
#' \eqn{l} (from 0; \eqn{-1} for one the forest did not see) left when
#' `cs[cat_k + l + 1]` is 1. For [rfor()] the forecast is the mean of the
#' leaf values reached,
#' \deqn{\hat f(x) = \frac{1}{B} \sum_{b = 1}^{B} v_{\ell_b(x)},}{f(x) =
#' (1 / B) sum_(b = 1..B) v_(l_b(x)),}
#' (summed in tree order and then divided by \eqn{B}, as `predict()`
#' does). For [rfcls()] the vote share of class \eqn{c} is
#' \deqn{s_c(x) = \frac{1}{B} \sum_{b = 1}^{B} 1\{\kappa_{\ell_b(x)} =
#' c\},}{s_c(x) = (1 / B) sum_(b = 1..B) 1(kappa_(l_b(x)) = c),}
#' \eqn{\kappa}{kappa} the class of a leaf; `type = "class"` gives the class
#' of the largest share (the first of tied ones), `type = "clogit"` the
#' centred log shares \eqn{\log \max(s_c, \epsilon) - K^{-1} \sum_{c'}
#' \log \max(s_{c'}, \epsilon)}{log(max(s_c, eps)) - (1 / K) sum_c'
#' log(max(s_c', eps))}, \eqn{\epsilon}{eps} the machine epsilon and the
#' mean computed as [rowMeans()] computes it.
#'
#' @section The portable form (format "crimlab forest", version 1):
#' One JSON object (in R a list) with the fields, in this order: `fmt`,
#' the text "crimlab forest"; `ver`, 1; `kind`, "rfor" or "rfcls"; `p`,
#' the number of columns; for "rfcls" also `lev` (the class labels, in
#' the order of `vote`), `nm` (the column names), `ncat` (the categories
#' of each column, 0 for a numeric one) and `xlev` (the labels of those
#' categories, an empty array for a numeric column); then the trees: `off`
#' (\eqn{B + 1} whole numbers, tree \eqn{b} at nodes `off[b]` to `off[b +
#' 1] - 1`), `var` (\eqn{j_k}), `cut` (\eqn{c_k}, 0 at a leaf) and, for
#' "rfor", `lft` and `rgt` (the children, -1 at a leaf) and `val` (the
#' leaf values); for "rfcls", `cat` (-1 for a numeric split, else the
#' start of the split's block in `cs`), `cs` (0 or 1), `rgt` (the right
#' child; the left one is the next node) and `lc` (the class of a leaf,
#' from 0). A one-value vector may be written as that value. Doubles are
#' written with the shortest digits that read back the same, in R as on
#' the command line, and read as the nearest double, without the C
#' library, so the model reads back exactly on every system.
#' Every index is checked when a model is read: each child lies after its
#' node and inside its tree, so a walk ends; a model that fails a check is
#' refused, not walked. A later version of the form is refused with its number.
#'
#' @section What it does not do:
#' Nothing is refitted: the forest forecasts only from its trees; the
#' training rows, out-of-bag quantities and importances are not in the
#' model. The command line fits [rfcls()] on numeric columns only, but
#' forecasts from a model with categories that R wrote (`newx` as an
#' object of columns, text in the columns of categories).
#'
#' @param mdl A kept forest: an [rfor()] or [rfcls()] result fitted with
#'   `keep = TRUE`, its `mdl`, or that model as JSON text or the path of a
#'   JSON file.
#' @param newx The rows to forecast: a numeric matrix with the columns of
#'   `x` (for a forest with categories, a data frame, as `x` was).
#' @param type For [rfcls()]: `"class"` (the default), `"vote"` (the vote
#'   shares, one column per class) or `"clogit"` (the centred log shares).
#' @param x For `frmdl()`: a kept forest (a result or its `mdl`) to write,
#'   or JSON text or a file path to read.
#' @param file For `frmdl()` writing: `NULL` (return the text) or a file
#'   to write it to.
#' @return `rfprd()`: a list with `pred`, the forecasts (one number per
#'   row; for [rfcls()] the classes, or a matrix of one row per row and
#'   one column per class), and for [rfcls()] `lev`, the classes.
#'   `frmdl()` writing: the JSON text (invisibly the file, with `file`);
#'   reading: a result of class `rfor` or `rfcls` holding `mdl` (and for
#'   `rfcls` the classes and columns) for [predict()].
#' @references Breiman, L. (2001). Random forests. *Machine Learning*,
#'   45(1), 5-32. \doi{10.1023/A:1010933404324}
#' @seealso [rfor()], [rfcls()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(200), 100)
#' y <- x[, 1] + rnorm(100, sd = 0.3)
#' k <- rfor(x, y, ntree = 20, keep = TRUE)
#' j <- frmdl(k)
#' identical(rfprd(j, x[1:3, ])$pred, predict(k, x[1:3, ]))
#' @export
rfprd <- function(mdl, newx, type = c("class", "vote", "clogit")) {
  fn <- "rfprd"
  o <- .frobj(mdl, fn)
  if (inherits(o, "rfor")) {
    return(list(pred = predict.rfor(o, newx)))
  }
  type <- .ckmarg("type", fn)
  list(pred = predict.rfcls(o, newx, type), lev = o$lev)
}

#' @rdname rfprd
#' @export
frmdl <- function(x, file = NULL) {
  fn <- "frmdl"
  if (is.character(x)) {
    return(.frobj(x, fn))
  }
  m <- if (inherits(x, c("rfor", "rfcls"))) x$mdl else x
  .frobj(m, fn)
  txt <- .frjs(m)
  if (is.null(file)) {
    return(txt)
  }
  writeLines(txt, file, useBytes = TRUE)
  invisible(file)
}

#' The head of the portable form of a kept forest.
#' @noRd
.frhead <- function(kind, p) {
  list(fmt = "crimlab forest", ver = 1L, kind = kind, p = as.integer(p))
}

#' The portable form as JSON (of a forest, or of a learner's model for
#' lrmdl()): each field an array (the head as values; a matrix an array
#' of rows; NA null), doubles with the shortest digits that read back
#' the same, written in C++ (src/dfmt.h) and not by the C library's
#' printf, which can miss the last digit (Windows on arm64).
#' @noRd
.frjs <- function(m) {
  es <- function(s) {
    s <- gsub('"', '\\"', gsub("\\", "\\\\", enc2utf8(s), fixed = TRUE),
              fixed = TRUE)
    for (k in c(1:31, 127)) {
      s <- gsub(intToUtf8(k), sprintf("\\u%04x", k), s, fixed = TRUE)
    }
    paste0('"', s, '"')
  }
  one <- function(v) {
    s <- if (is.character(v)) es(v) else if (is.integer(v)) sprintf("%d", v)
         else .Call(C_clab_r_dfmt, as.double(v))
    s[is.na(v)] <- "null"
    s
  }
  # a matrix as an array of its rows
  ar <- function(v) {
    if (is.matrix(v)) {
      return(paste0("[", paste(apply(v, 1L, ar), collapse = ","), "]"))
    }
    if (length(v)) paste0("[", paste(one(v), collapse = ","), "]") else "[]"
  }
  f <- vapply(names(m), function(k) {
    v <- m[[k]]
    if (k %in% c("fmt", "ver", "kind", "p")) return(one(v))
    if (is.list(v)) {
      return(paste0("[", paste(vapply(v, ar, ""), collapse = ","), "]"))
    }
    ar(v)
  }, "")
  paste0("{", paste0(es(names(m)), ":", f, collapse = ","), "}")
}

#' A kept forest as a result predict() takes: from a result, its model,
#' JSON text or a JSON file; the model checked as rfprd() on the command
#' line checks it, in the same words.
#' @noRd
.frobj <- function(mdl, fn) {
  if (inherits(mdl, c("rfor", "rfcls"))) {
    if (is.null(mdl$mdl)) {
      .ckstop(fn, "the forest was not kept: fit it with `keep = TRUE`")
    }
    return(mdl)
  }
  if (is.character(mdl) && length(mdl) == 1L && !is.na(mdl)) {
    if (!grepl("^\\s*\\{", mdl) && file.exists(mdl)) {
      mdl <- paste(readLines(mdl, warn = FALSE, encoding = "UTF-8"),
                   collapse = "\n")
    }
    mdl <- tryCatch(.odjson(mdl), error = function(e) NULL)
  }
  bad <- function(f, ...) .ckstop(fn, paste0("`mdl", f), ...)
  kd <- .frkind(mdl, fn)
  cl <- kd == "rfcls"
  p <- .frint(mdl, "p", 1, .Machine$integer.max, fn)
  if (length(p) != 1L) bad("$p` must be one whole number")
  off <- .frint(mdl, "off", 0, .Machine$integer.max, fn)
  var <- .frint(mdl, "var", -1, p - 1, fn)
  nn <- length(var)
  if (length(off) < 2L || off[1L] != 0L || off[length(off)] != nn) {
    bad("$off` must start at 0 and end at the number of nodes, %d", nn)
  }
  if (any(diff(off) <= 0L)) bad("$off` must rise: every tree has a node")
  cut <- .frv(mdl$cut)
  if (!is.numeric(cut) || length(cut) != nn) {
    bad("$cut` must be %d numbers, one per node", nn)
  }
  if (!all(is.finite(cut))) bad("$cut` must be finite numbers")
  rgt <- .frint(mdl, "rgt", -1, .Machine$integer.max, fn)
  if (length(rgt) != nn) bad("$rgt` must have one value per node")
  # each node's tree, the end of that tree
  tr <- findInterval(seq_len(nn) - 1L, off, rightmost.closed = FALSE)
  end <- off[tr + 1L]
  k <- seq_len(nn) - 1L
  sp <- var >= 0L
  z <- if (cl) .frcls(mdl, p, nn, sp, k, fn) else .frreg(mdl, nn, fn)
  lft <- z$lft
  out <- sp & (lft <= k | lft >= end | rgt <= k | rgt >= end)
  if (any(out)) bad("`: node %d has a child outside its tree", k[out][1L])
  if (cl) .frcs(z, var, sp, k, fn)
  .frmk(kd, p, z, off, var, cut, rgt)
}

#' The forest result of .frobj() from the checked fields: an "rfor" or
#' "rfcls" object holding its model `mdl`.
#' @keywords internal
#' @noRd
.frmk <- function(kd, p, z, off, var, cut, rgt) {
  cl <- kd == "rfcls"
  m <- c(.frhead(kd, p), if (cl) list(lev = z$lev, nm = z$nm, ncat = z$nc,
                                      xlev = z$xl),
         list(off = off, var = var, cut = as.double(cut)))
  if (!cl) {
    m <- c(m, list(lft = z$lft, rgt = rgt, val = as.double(z$val)))
    return(structure(list(mdl = m), class = "rfor"))
  }
  m <- c(m, list(cat = z$cat, cs = z$cs, rgt = rgt, lc = z$lc))
  structure(list(lev = z$lev, xi = list(ncat = z$nc, lev = z$xl, nm = z$nm),
                 mdl = m), class = "rfcls")
}

#' The format, version and kind of a kept forest read by .frobj(): the
#' kind, "rfor" or "rfcls".
#' @keywords internal
#' @noRd
.frkind <- function(mdl, fn) {
  bad <- function(f, ...) .ckstop(fn, paste0("`mdl", f), ...)
  if (!is.list(mdl) || !identical(.frv(mdl$fmt), "crimlab forest")) {
    .ckstop(fn, paste("`mdl` must be a kept forest: the `mdl` of rfor() or",
                      "rfcls() with `keep = TRUE`"))
  }
  ver <- .frv(mdl$ver)
  if (!is.numeric(ver) || length(ver) != 1L || ver != 1) {
    bad("` is a forest of format version %s; this crimlab reads version 1",
        format(ver))
  }
  kd <- .frv(mdl$kind)
  if (!(identical(kd, "rfor") || identical(kd, "rfcls"))) {
    bad("$kind` must be \"rfor\" or \"rfcls\"")
  }
  kd
}

#' The fields of a kept rfcls() forest read by .frobj(): classes, column
#' names, categories and their levels, the category splits and leaf
#' classes, checked; `p` columns, `nn` nodes, `sp` the splits, `k` the
#' node numbers from 0.
#' @keywords internal
#' @noRd
.frcls <- function(mdl, p, nn, sp, k, fn) {
  bad <- function(f, ...) .ckstop(fn, paste0("`mdl", f), ...)
  lev <- .frtxt(mdl$lev)
  if (is.null(lev) || !length(lev)) {
    bad("$lev` must name at least one class")
  }
  nm <- .frtxt(mdl$nm)
  if (length(nm) != p) bad("$nm` must name the %d columns", p)
  nc <- .frint(mdl, "ncat", 0, .Machine$integer.max, fn)
  if (length(nc) != p) bad("$ncat` must have one value per column")
  xl <- mdl$xlev
  if (!is.list(xl) || length(xl) != p) {
    bad("$xlev` must hold the levels of each of the %d columns", p)
  }
  xl <- lapply(xl, function(l) as.character(.frtxt(l)))
  for (j in seq_len(p)) {
    if (length(xl[[j]]) != nc[j]) {
      bad("$xlev` must hold `mdl$ncat` levels for column %d", j)
    }
  }
  cat <- .frint(mdl, "cat", -1, .Machine$integer.max, fn)
  cs <- .frint(mdl, "cs", 0, 1, fn)
  lc <- .frint(mdl, "lc", -1, length(lev) - 1, fn)
  if (length(cat) != nn || length(lc) != nn) {
    bad("$cat` and `mdl$lc` must have one value per node")
  }
  lf <- !sp & lc < 0L
  if (any(lf)) bad("`: leaf %d has no class", k[lf][1L])
  list(lev = lev, nm = nm, nc = nc, xl = xl, cat = cat, cs = cs, lc = lc,
       lft = k + 1L)
}

#' The left children and node values of a kept rfor() forest read by
#' .frobj(), checked; `nn` nodes.
#' @keywords internal
#' @noRd
.frreg <- function(mdl, nn, fn) {
  bad <- function(f, ...) .ckstop(fn, paste0("`mdl", f), ...)
  lft <- .frint(mdl, "lft", -1, .Machine$integer.max, fn)
  if (length(lft) != nn) bad("$lft` must have one value per node")
  val <- .frv(mdl$val)
  if (!is.numeric(val) || length(val) != nn) {
    bad("$val` must be %d numbers, one per node", nn)
  }
  if (!all(is.finite(val))) bad("$val` must be finite numbers")
  list(lft = lft, val = val)
}

#' The refusal of a category split of a kept rfcls() forest whose bits
#' run past `mdl$cs`; `z` the fields from .frcls().
#' @keywords internal
#' @noRd
.frcs <- function(z, var, sp, k, fn) {
  bad <- function(f, ...) .ckstop(fn, paste0("`mdl", f), ...)
  cb <- sp & z$cat >= 0L
  hi <- as.double(z$cat) + z$nc[pmax(var, 0L) + 1L] + 1
  cb <- cb & hi > length(z$cs)
  if (any(cb)) {
    bad("`: node %d has a category split outside `mdl$cs`", k[cb][1L])
  }
  invisible(NULL)
}

#' A field as a vector (JSON arrays read as lists).
#' @noRd
.frv <- function(v) if (is.list(v)) unlist(v) else v

#' A field of whole numbers in \[lo, hi\], as integers.
#' @noRd
.frint <- function(m, k, lo, hi, fn) {
  if (is.list(m[[k]]) && !length(m[[k]])) {
    return(integer(0))
  }
  v <- .frv(m[[k]])
  if (!is.numeric(v)) .ckstop(fn, "`mdl$%s` must be whole numbers", k)
  if (anyNA(v) || !all(is.finite(v)) || any(v != floor(v)) || any(v < lo) ||
        any(v > hi)) {
    .ckstop(fn, "`mdl$%s` must be whole numbers from %s to %s", k,
            format(lo, scientific = FALSE), format(hi, scientific = FALSE))
  }
  as.integer(v)
}

#' A field of texts (NULL when it is not texts).
#' @noRd
.frtxt <- function(v) {
  v <- .frv(v)
  if (is.null(v)) {
    return(character(0))
  }
  if (is.character(v)) v else NULL
}
