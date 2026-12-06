# Helpers shared by gelbd(), medpth(), cfair(), ldasrc(), fbloop(),
# rcours(), roemer(), fdrep() and ladrbd(): labels, reference groups,
# numeric columns, weighted least squares with influence functions, and
# normal and percentile intervals. Every refusal names the function.

#' Group labels as a factor: an atomic vector or factor, or a list of them
#' (their intersections, "a:b"). Levels: a factor's own (those present),
#' otherwise the sorted distinct values. Missing labels stay NA.
#' @noRd
.fmlab <- function(x, n, what, fn) {
  if (is.list(x) && !is.data.frame(x)) x <- as.data.frame(x)
  if (is.data.frame(x)) {
    if (!ncol(x)) .ckstop(fn, "`%s` must hold at least one column", what)
    v <- lapply(x, .fmlab, n, what, fn)
    return(interaction(v, sep = ":", lex.order = TRUE, drop = TRUE))
  }
  if (is.null(x) || !is.atomic(x) || is.complex(x) || is.raw(x)) {
    .ckstop(fn, "`%s` must be labels (text, numbers or a factor)", what)
  }
  if (length(x) != n) {
    .ckstop(fn, "`%s` must have one value per row (%d), not %d", what, n,
            length(x))
  }
  .cktxt(x, what, fn)
  if (is.factor(x)) return(droplevels(x))
  factor(x, levels = sort(unique(x[!is.na(x)])))
}

#' The position of a reference level: NULL gives 1; a label or a position.
#' @noRd
.fmref <- function(ref, lev, what, fn) {
  if (is.null(ref)) return(1L)
  if (length(ref) != 1L || is.na(ref)) {
    .ckstop(fn, "`%s` must be one label or position", what)
  }
  k <- match(as.character(ref), lev)
  if (is.na(k) && is.numeric(ref) && ref == round(ref) && ref >= 1 &&
        ref <= length(lev)) {
    k <- as.integer(ref)
  }
  if (is.na(k)) {
    .ckstop(fn, "`%s` names no group: %s", what, format(ref))
  }
  k
}

#' Numbers, NA allowed (refused later unless narm), one per row.
#' @noRd
.fmnum <- function(x, n, what, fn) {
  if (is.null(x) || is.factor(x) || !(is.numeric(x) || is.logical(x)) ||
        is.list(x)) {
    .ckstop(fn, "`%s` must be numeric", what)
  }
  v <- as.numeric(x)
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per row (%d), not %d", what, n,
            length(v))
  }
  v[!is.finite(v)] <- NA
  v
}

#' A numeric matrix from a vector, matrix or data frame of numeric columns
#' (with fac = TRUE, factor and text columns become indicators of every
#' level but the first). Column names default to x1, x2, ...; attribute
#' "var" gives the input column each matrix column came from.
#' @noRd
.fmmat <- function(x, n, what, fn, fac = FALSE) {
  if (is.null(x)) {
    m <- matrix(0, n, 0L)
    attr(m, "var") <- character(0)
    return(m)
  }
  x <- .fmdf(x, n, what, fn)
  nm <- names(x)
  nm[!nzchar(nm)] <- paste0(what, which(!nzchar(nm)))
  # a name twice would keep only the last such column (as apx.R refuses)
  tw <- nm[duplicated(nm)]
  if (length(tw)) .ckstop(fn, "`%s` has two columns named %s", what, tw[1L])
  cols <- list()
  var <- character(0)
  for (j in seq_along(x)) {
    v <- x[[j]]
    if (is.numeric(v) || is.logical(v)) {
      v <- as.numeric(v)
      v[!is.finite(v)] <- NA
      cols[[nm[j]]] <- v
      var <- c(var, nm[j])
    } else if (fac && (is.factor(v) || is.character(v))) {
      f <- .fmlab(v, n, nm[j], fn)
      for (l in levels(f)[-1L]) {
        e <- as.numeric(f == l)
        k <- paste0(nm[j], l)
        if (k %in% names(cols)) {
          .ckstop(fn, "`%s`: two columns would be named %s", what, k)
        }
        cols[[k]] <- e
        var <- c(var, nm[j])
      }
    } else {
      .ckstop(fn, "`%s`: column `%s` must be numeric", what, nm[j])
    }
  }
  m <- if (length(cols)) do.call(cbind, cols) else matrix(0, n, 0L)
  attr(m, "var") <- var
  m
}

#' The input of .fmmat() as a data frame of n rows (a vector becomes its
#' one column, named `what`).
#' @noRd
.fmdf <- function(x, n, what, fn) {
  if (is.atomic(x) && is.null(dim(x))) {
    x <- data.frame(x)
    names(x) <- what
  }
  if (is.matrix(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!is.data.frame(x)) {
    .ckstop(fn, "`%s` must be a vector, a matrix or a data frame", what)
  }
  if (nrow(x) != n) {
    .ckstop(fn, "`%s` must have one row per case (%d), not %d", what, n,
            nrow(x))
  }
  x
}

#' level: one number strictly between 0 and 1.
#' @noRd
.fmlev <- function(level, fn) {
  v <- .cknum(level, "level", fn)
  if (v <= 0 || v >= 1) .ckstop(fn, "`level` must be between 0 and 1")
  v
}

#' nboot: a whole number from 0.
#' @noRd
.fmnb <- function(nboot, fn, what = "nboot") {
  .cknum(nboot, what, fn, min = 0, max = 2^31 - 1, whole = TRUE)
}

#' Weights: NULL gives 1 each; otherwise numbers from 0, NA allowed.
#' @noRd
.fmw <- function(w, n, fn) {
  if (is.null(w)) return(rep(1, n))
  v <- .fmnum(w, n, "w", fn)
  if (any(v < 0, na.rm = TRUE)) .ckstop(fn, "`w` must be 0 or more")
  v
}

#' Weighted least squares of y on X (weights w): coefficients, residuals
#' and the influence rows psi (n x p), psi_i = (X'WX)^{-1} x_i w_i e_i,
#' so that sum psi_i psi_i' is the HC0 sandwich. A column that is a linear
#' combination of the others is refused by name.
#' @noRd
.fmols <- function(y, X, w, fn) {
  sw <- sqrt(w)
  q <- qr(X * sw, tol = 1e-9)
  if (q$rank < ncol(X)) {
    bad <- colnames(X)[q$pivot[seq(q$rank + 1L, ncol(X))]]
    .ckstop(fn, "the column%s %s %s collinear with the others: drop %s",
            if (length(bad) > 1L) "s" else "",
            toString(paste0("`", bad, "`")),
            if (length(bad) > 1L) "are" else "is",
            if (length(bad) > 1L) "them" else "it")
  }
  b <- qr.coef(q, y * sw)
  names(b) <- colnames(X)
  e <- drop(y - X %*% b)
  A <- chol2inv(qr.R(q))[order(q$pivot), order(q$pivot), drop = FALSE]
  psi <- (X * (w * e)) %*% A
  colnames(psi) <- colnames(X)
  list(b = b, e = e, A = A, psi = psi)
}

#' Normal interval and two-sided p from est and se.
#' @noRd
.fmci <- function(est, se, level) {
  z <- stats::qnorm((1 + level) / 2)
  data.frame(est = est, se = se, lo = est - z * se, hi = est + z * se,
             p = 2 * stats::pnorm(-abs(est / se)))
}

#' Percentile interval of the columns of a replicate matrix, with the
#' replicates' standard deviation (src/eszk.h) and the normal p from it.
#' @noRd
.fmpct <- function(est, rep, level) {
  r <- .Call(C_clab_r_svk, "fmpck",
             list(rep = as.matrix(rep) + 0, level = level))
  nm <- colnames(rep)
  se <- stats::setNames(r$se, nm)
  data.frame(est = est, se = se, lo = stats::setNames(r$lo, nm),
             hi = stats::setNames(r$hi, nm),
             p = 2 * stats::pnorm(-abs(est / se)))
}

#' expr under seed (NULL: R's current stream, nothing restored).
#' @noRd
.fmseed <- function(seed, fn, expr) {
  if (is.null(seed)) return(expr)
  .clseed(.ckseed(seed, "seed", fn), expr)
}
