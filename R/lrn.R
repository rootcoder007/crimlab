# Helpers shared by the learners cartr(), rfcls(), sgbst(), svmfit(),
# mlpfit() and bartfx().

#' The predictors of a learner: a numeric matrix, or a data frame whose
#' numeric columns (and ordered factors, by the order of their levels)
#' are numbers and whose factor, text and logical columns are categories
#' (`cat = FALSE`: refused). At least `min` rows and one column, no
#' missing or infinite value. Returns `x`, a double matrix (a category as
#' the code of its level from 0); `ncat`, the levels of each column (0:
#' numeric); `lev`, their labels; `nm`, the column names (x1, x2, ...
#' where one is missing).
#' @noRd
.lrnx <- function(x, fn, what = "x", min = 2L, cat = TRUE, na = FALSE) {
  df <- is.data.frame(x)
  if (!(df || (is.matrix(x) && is.numeric(x))) || nrow(x) < min ||
        !ncol(x)) {
    .ckstop(fn, paste("`%s` must be a numeric matrix or a data frame with",
                      "at least %s and one column"), what,
            if (min > 1L) "two rows" else "one row")
  }
  p <- ncol(x)
  nm <- colnames(x)
  if (is.null(nm)) nm <- rep("", p)
  e <- is.na(nm) | !nzchar(nm)
  nm[e] <- paste0("x", which(e))
  lev <- vector("list", p)
  if (df) {
    m <- matrix(0, nrow(x), p)
    for (j in seq_len(p)) {
      v <- x[[j]]
      if (is.numeric(v) || is.ordered(v)) {
        m[, j] <- as.numeric(v)
        next
      }
      if (!(is.factor(v) || is.character(v) || is.logical(v))) {
        .ckstop(fn, "column `%s` of `%s` must be numbers or categories",
                nm[j], what)
      }
      if (!cat) {
        .ckstop(fn, paste("column `%s` of `%s` is categorical: %s() takes",
                          "numbers, so code its levels as 0/1 columns"),
                nm[j], what, fn)
      }
      if (is.character(v)) .cktxt(v, what, fn)
      lev[[j]] <- if (is.factor(v)) {
        levels(droplevels(v))
      } else {
        as.character(sort(unique(v), method = "radix"))
      }
      m[, j] <- match(as.character(v), lev[[j]]) - 1
    }
    x <- m
  }
  if (!all(is.finite(x) | (na & is.na(x)))) {
    j <- which(colSums(!is.finite(x) & !(na & is.na(x))) > 0)[1L]
    .ckstop(fn, paste("`%s` must have no missing or infinite value",
                      "(column `%s` has some)"), what, nm[j])
  }
  storage.mode(x) <- "double"
  dimnames(x) <- NULL
  list(x = x, ncat = lengths(lev), lev = lev, nm = nm)
}

#' The rows to predict, coded as the columns `xi` of the training rows
#' (the result of .lrnx()): a matrix when no column is categorical, or a
#' data frame with the same columns in the same order. A level that the
#' training rows did not have is coded -1. na: TRUE to accept missing
#' values (NA; a model with surrogate splits sends them on).
#' @noRd
.lrnnew <- function(newx, xi, fn, na = FALSE) {
  p <- length(xi$nm)
  df <- is.data.frame(newx)
  ok <- (df || (is.matrix(newx) && is.numeric(newx))) && ncol(newx) == p &&
    nrow(newx) >= 1L
  if (!ok || (!df && any(xi$ncat > 0L))) {
    .ckstop(fn, paste("`newx` must be a %s with the %d columns of `x` and",
                      "at least one row"),
            if (any(xi$ncat > 0L)) "data frame" else "numeric matrix", p)
  }
  nn <- colnames(newx)
  if (!is.null(nn) && !identical(nn, xi$nm)) {
    .ckstop(fn, "the columns of `newx` must be those of `x`, in order: %s",
            toString(xi$nm))
  }
  if (df) {
    m <- matrix(0, nrow(newx), p)
    for (j in seq_len(p)) {
      v <- newx[[j]]
      cj <- xi$ncat[j] > 0L
      if (cj != !(is.numeric(v) || is.ordered(v))) {
        .ckstop(fn, "column `%s` of `newx` must be %s, as in `x`", xi$nm[j],
                if (cj) "categories" else "numbers")
      }
      if (cj) {
        k <- match(as.character(v), xi$lev[[j]]) - 1
        k[is.na(k)] <- -1
        k[is.na(v)] <- NA
        m[, j] <- k
      } else {
        m[, j] <- as.numeric(v)
      }
    }
  } else {
    m <- newx
  }
  if (!all(is.finite(m) | (na & is.na(m)))) {
    j <- which(colSums(!is.finite(m) & !(na & is.na(m))) > 0)[1L]
    .ckstop(fn, paste("`newx` must have no missing or infinite value",
                      "(column `%s` has some)"), xi$nm[j])
  }
  storage.mode(m) <- "double"
  dimnames(m) <- NULL
  m
}

#' The classes of an outcome: `k`, the class of each row from 0, and
#' `lev`, the labels. A factor keeps the order of its levels (those
#' present); other values are sorted (text in the C locale).
#' @noRd
.lrncls <- function(y, n, fn) {
  ok <- is.factor(y) || is.character(y) || is.logical(y) || is.numeric(y)
  if (!ok || length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  if (anyNA(y)) .ckstop(fn, "`y` must have no missing values")
  if (is.character(y)) .cktxt(y, "y", fn)
  if (is.factor(y)) {
    y <- droplevels(y)
    lev <- levels(y)
    k <- as.integer(y) - 1L
  } else {
    lev <- sort(unique(y), method = "radix")
    k <- match(y, lev) - 1L
    lev <- as.character(lev)
  }
  if (length(lev) < 2L) .ckstop(fn, "`y` is constant")
  list(k = k, lev = lev)
}

#' Case weights: NULL for ones, or one finite number per row, none
#' negative, at least two positive.
#' @noRd
.lrnw <- function(w, n, fn) {
  if (is.null(w)) {
    return(rep(1, n))
  }
  w <- as.numeric(.cknum(w, "w", fn, scalar = FALSE, min = 0))
  if (length(w) != n) {
    .ckstop(fn, "`w` must have one value per row of `x`, %d", n)
  }
  if (sum(w > 0) < 2L) .ckstop(fn, "`w` must be positive in at least two rows")
  w
}

#' A seed of the compiled generator: one whole number from 0 to 2^32 - 1.
#' @noRd
.lrnseed <- function(seed, fn) {
  .cknum(seed, "seed", fn, min = 0, max = 4294967295, whole = TRUE)
}

#' Folds: a whole number K (the rows are dealt into K folds from `seed`
#' by the compiled generator, as suplrn() does), or the fold of each row.
#' Returns the folds from 0 and their number; every fold must hold a row
#' of `ok` and leave one out.
#' @noRd
.lrnfold <- function(fold, n, seed, ok, fn) {
  f <- .cknum(fold, "fold", fn, scalar = FALSE, min = 1, whole = TRUE)
  if (length(f) == 1L) {
    if (f < 2 || f > sum(ok)) {
      .ckstop(fn, "`fold` must be from 2 to the %d rows of positive weight",
              sum(ok))
    }
    g <- integer(n)
    g[ok] <- .Call(C_clab_r_lrnfold, sum(ok), as.integer(f), seed)
    return(list(fold = g, nf = as.integer(f)))
  }
  if (length(f) != n) {
    .ckstop(fn, "`fold` must be one number or one fold per row of `x`, %d", n)
  }
  nf <- max(f)
  if (nf < 2 || !all(seq_len(nf) %in% f[ok])) {
    .ckstop(fn, paste("`fold` must number at least two folds, each with a",
                      "row of positive weight"))
  }
  list(fold = as.integer(f) - 1L, nf = as.integer(nf))
}
