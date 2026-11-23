# Helpers shared by flgcmp(), lckbox(), jdgbal(), cntrct(), rernkr(),
# jdgdm() and prxaud(): evaluation of a rule against decision-makers when
# outcomes are seen only for the cases they released.

#' A numeric argument, one value per case (n), missing values allowed
#' (they are dealt with by .j2keep()), the others finite.
#' @noRd
.j2v <- function(x, what, fn, n) {
  if (is.logical(x) && all(is.na(x))) x <- as.numeric(x)
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n) {
    .ckstop(fn, "`%s` must be numbers, one per case, %d", what, n)
  }
  x <- as.numeric(x)
  if (any(is.infinite(x))) .ckstop(fn, "`%s` must be finite", what)
  x[is.nan(x)] <- NA_real_
  x
}

#' A 0/1 (or TRUE/FALSE) argument as logical, one per case, missing
#' values allowed.
#' @noRd
.j2b <- function(x, what, fn, n) {
  ok <- (is.numeric(x) || is.logical(x)) && is.null(dim(x)) &&
    length(x) == n && all(is.na(x) | x == 0 | x == 1)
  if (!ok) {
    .ckstop(fn, "`%s` must be 0 or 1 (or TRUE or FALSE), one per case, %d",
            what, n)
  }
  as.logical(x)
}

#' Labels as text, one per case, missing values allowed.
#' @noRd
.j2l <- function(x, what, fn, n) {
  ok <- (is.character(x) || is.numeric(x) || is.factor(x) ||
           is.logical(x)) && is.null(dim(x)) && length(x) == n
  if (!ok) {
    .ckstop(fn, "`%s` must be labels (numbers, text or a factor), one per %s",
            what, sprintf("case, %d", n))
  }
  .cktxt(as.character(x), what, fn)
}

#' Codes from 1 by the sorted distinct labels (byte order); a missing
#' label has the code NA.
#' @noRd
.j2code <- function(s) {
  lev <- sort(unique(s[!is.na(s)]), method = "radix")
  list(code = match(s, lev), lev = lev)
}

#' Weights: NULL for ones, else numbers from 0, one per case, missing
#' values allowed.
#' @noRd
.j2wt <- function(w, fn, n) {
  if (is.null(w)) {
    return(rep(1, n))
  }
  w <- .j2v(w, "w", fn, n)
  if (any(w < 0, na.rm = TRUE)) .ckstop(fn, "`w` must be at least 0")
  w
}

#' Outcomes as an n by K matrix of 0, 1 and NA with column names: a
#' vector (one outcome, named "y"), a matrix or a data frame.
#' @noRd
.j2ym <- function(y, fn, n, what = "y") {
  if (is.data.frame(y)) y <- as.matrix(y)
  if (is.null(dim(y))) y <- matrix(y, ncol = 1L, dimnames = list(NULL, what))
  ok <- (is.numeric(y) || is.logical(y)) && length(dim(y)) == 2L &&
    nrow(y) == n && ncol(y) >= 1L && all(is.na(y) | y == 0 | y == 1)
  if (!ok) {
    .ckstop(fn, "`%s` must be 0 or 1, one row per case, %d", what, n)
  }
  nm <- colnames(y)
  if (is.null(nm)) nm <- paste0(what, seq_len(ncol(y)))
  if (anyNA(nm) || anyDuplicated(nm) || !all(nzchar(nm))) {
    .ckstop(fn, "the columns of `%s` must have distinct names", what)
  }
  matrix(as.numeric(y), n, ncol(y), dimnames = list(NULL, nm))
}

#' The cases to keep: those with no missing value in any of the
#' arguments of the named list a (vectors or matrices). Without narm a
#' missing value is refused, naming the argument.
#' @noRd
.j2keep <- function(a, narm, fn) {
  narm <- .ckflag(narm, "narm", fn)
  keep <- NULL
  for (k in names(a)) {
    v <- a[[k]]
    if (is.null(v)) next
    m <- if (is.matrix(v)) rowSums(is.na(v)) > 0 else is.na(v)
    if (any(m) && !narm) {
      .ckstop(fn, "`%s` has missing values (`narm = TRUE` drops those cases)",
              k)
    }
    keep <- if (is.null(keep)) !m else keep & !m
  }
  keep
}

#' Bins 1..nb of x by the weighted distribution function F, the bin of
#' x being ceiling(nb F(x)): equal values share a bin.
#' @noRd
.j2bins <- function(x, w, nb) {
  u <- sort(unique(x))
  k <- match(x, u)
  cw <- cumsum(rowsum(w, k)[, 1L])
  b <- pmin(nb, pmax(1, ceiling(nb * cw / cw[[length(cw)]] - 1e-9)))
  as.integer(b[k])
}

#' Leniency groups 1 (most lenient) to q of the decision-makers within
#' each cell: in a cell with J decision-makers of positive weight, they
#' are ordered by release rate (largest first; equal rates by label) and
#' the one in position p has group ceiling(q p / J). Cells with fewer
#' than minj decision-makers have none (NA). dm and cell are codes.
#' Returns the group of each case, the cells without groups and the
#' number of decision-maker by cell units grouped.
#' @noRd
.j2len <- function(dm, rel, cell, w, q, minj) {
  nd <- max(dm)
  u <- (cell - 1) * nd + dm
  uc <- sort(unique(u))
  k <- match(u, uc)
  ws <- rowsum(w, k)[, 1L]
  rs <- rowsum(w * rel, k)[, 1L]
  ucell <- (uc - 1) %/% nd + 1
  udm <- (uc - 1) %% nd + 1
  g <- rep(NA_integer_, length(uc))
  bad <- integer(0)
  for (cc in sort(unique(ucell))) {
    i <- which(ucell == cc & ws > 0)
    if (length(i) < minj) {
      bad <- c(bad, cc)
      next
    }
    o <- i[order(-rs[i] / ws[i], udm[i])]
    g[o] <- as.integer(ceiling(q * seq_along(o) / length(o) - 1e-9))
  }
  list(g = g[k], bad = bad, nu = sum(!is.na(g)))
}

#' The leniency group of each case for fn: `len` when given (labels,
#' missing = in no group), else groups made by .j2len() from `dm`, `rel`
#' and `strata`. Returns codes, labels, the number of cells without
#' groups and whether the groups were made here.
#' @noRd
.j2grp <- function(len, dm, rel, cell, w, q, minj, fn) {
  if (!is.null(len)) {
    z <- .j2code(len)
    return(list(code = z[["code"]], lev = z[["lev"]], ncell = 0L,
                made = FALSE))
  }
  if (is.null(dm)) {
    return(NULL)
  }
  q <- .cknum(q, "q", fn, min = 2, max = 1000, whole = TRUE)
  minj <- if (is.null(minj)) q else
    .cknum(minj, "minj", fn, min = 2, max = 1e6, whole = TRUE)
  z <- .j2len(dm, rel, cell, w, q, minj)
  lev <- as.character(seq_len(q))
  list(code = z[["g"]], lev = lev, ncell = length(z[["bad"]]), made = TRUE)
}

#' How many times each unit (codes 1..G, each within one stratum) is
#' drawn when the units of every stratum are resampled with replacement,
#' as many as the stratum holds: the unit drawn by the uniform u is the
#' floor(u G_s) + 1 th of its stratum in code order. ustr: the stratum of
#' each unit; u: G uniforms, taken stratum by stratum.
#' @noRd
.j2bc <- function(ustr, u) {
  cnt <- integer(length(ustr))
  o <- order(ustr, seq_along(ustr))
  pos <- 0L
  for (s in unique(ustr[o])) {
    i <- o[ustr[o] == s]
    gs <- length(i)
    d <- pmin(gs, floor(u[pos + seq_len(gs)] * gs) + 1)
    cnt[i] <- tabulate(d, gs)
    pos <- pos + gs
  }
  cnt
}

#' The resampling units of a cluster bootstrap: decision-makers within
#' strata. Returns the unit of each case and the stratum of each unit.
#' @noRd
.j2unit <- function(dm, cell) {
  nd <- max(dm)
  u <- (cell - 1) * nd + dm
  uc <- sort(unique(u))
  list(unit = match(u, uc), ustr = as.integer((uc - 1) %/% nd + 1))
}

#' Percentile interval of the rows of the replicate matrix b (a column
#' per replicate): quantiles of type 7 of the finite values at (1 -
#' level) / 2 and 1 - (1 - level) / 2; NA with fewer than two.
#' @noRd
.j2ci <- function(b, level) {
  a <- (1 - level) / 2
  t(apply(b, 1L, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2L) {
      return(c(NA_real_, NA_real_))
    }
    stats::quantile(v, c(a, 1 - a), names = FALSE, type = 7)
  }))
}

#' The value at x of the piecewise linear function through (xs, ys), xs
#' increasing; NA outside its range (within 1e-12 of an end: the end).
#' @noRd
.j2at <- function(xs, ys, x) {
  n <- length(xs)
  if (is.na(x) || x < xs[[1L]] - 1e-12 || x > xs[[n]] + 1e-12) {
    return(NA_real_)
  }
  x <- min(max(x, xs[[1L]]), xs[[n]])
  j <- findInterval(x, xs, rightmost.closed = TRUE)
  if (j >= n) {
    return(ys[[n]])
  }
  ys[[j]] + (ys[[j + 1L]] - ys[[j]]) * (x - xs[[j]]) / (xs[[j + 1L]] - xs[[j]])
}

#' The smallest x at which the piecewise linear function through (xs,
#' ys), monotone, first reaches the value v: ys falling to v (down) or
#' rising to v; NA when it never does.
#' @noRd
.j2inv <- function(xs, ys, v, down = TRUE) {
  hit <- if (down) ys <= v + 1e-12 else ys >= v - 1e-12
  j <- which(hit)[1L]
  if (is.na(j)) {
    return(NA_real_)
  }
  if (j == 1L) {
    return(xs[[1L]])
  }
  d <- ys[[j]] - ys[[j - 1L]]
  f <- if (d == 0) 1 else min(1, max(0, (v - ys[[j - 1L]]) / d))
  xs[[j - 1L]] + f * (xs[[j]] - xs[[j - 1L]])
}

#' The seed of a function that draws: `seed` checked, or drawn from R's
#' generator when NULL.
#' @noRd
.j2seed <- function(seed, fn) {
  .xpseed(seed, fn)
}

#' Area under the ROC curve of the score s for the 0/1 outcome y, ties
#' counted one half (Mann-Whitney); NaN when y has one value.
#' @noRd
.j2auc <- function(s, y) {
  n1 <- sum(y == 1)
  n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) {
    return(NaN)
  }
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' The inputs shared by cntrct(), rernkr() and jdgdm(): outcomes (known
#' where `rel` is TRUE; others set to 0), decisions, one score, weights,
#' the labels of decision-makers and cells as codes, and the leniency
#' groups of .j2grp() formed on the cases kept. A missing `len` only puts
#' a case in no group.
#' @noRd
.j2in <- function(fn, y, rel, s, sname, len, dm, strata, w, narm, q, minj,
                  ex = NULL) {
  n <- length(rel)
  rel <- .j2b(rel, "rel", fn, n)
  y <- .j2ym(y, fn, n)
  s <- .j2v(s, sname, fn, n)
  w <- .j2wt(w, fn, n)
  lab <- function(x, nm) if (!is.null(x)) .j2l(x, nm, fn, n)
  dm <- lab(dm, "dm")
  strata <- lab(strata, "strata")
  len <- lab(len, "len")
  yk <- y
  yk[which(!rel), ] <- 0
  a <- list(rel = rel, y = yk, s = s, w = w, dm = dm, strata = strata)
  names(a)[3L] <- sname
  a <- c(a, ex)
  keep <- .j2keep(a, narm, fn)
  k <- which(keep)
  d <- list(y = yk[k, , drop = FALSE], rel = rel[k], s = s[k], w = w[k],
            dm = if (!is.null(dm)) .j2code(dm[k])[["code"]],
            cell = if (!is.null(strata)) .j2code(strata[k])[["code"]] else
              rep(1L, length(k)),
            ex = lapply(ex, function(v) {
              if (is.matrix(v)) v[k, , drop = FALSE] else v[k]
            }))
  if (sum(d[["w"]]) <= 0) .ckstop(fn, "`w` must have a positive total")
  g <- .j2grp(if (!is.null(len)) len[k], d[["dm"]], d[["rel"]], d[["cell"]],
              d[["w"]], q, minj, fn)
  list(d = d, g = g, keep = keep, ndrop = sum(!keep))
}

#' The seeds of nrep replicates drawn from seed, as jdgdsp() draws those
#' of its permutations: floor(2^52 u) of cunif(nrep, seed).
#' @noRd
.j2each <- function(nrep, seed) {
  floor(cunif(nrep, seed) * 2^52)
}

#' The weights of each replicate of the bootstrap of decision-makers
#' within cells: w times the number of draws of the case's unit. Returns
#' an n by nboot matrix (NULL when nboot is 0 or there is no `dm`).
#' @noRd
.j2bw <- function(d, nboot, seed, fn) {
  if (nboot == 0) {
    return(NULL)
  }
  if (is.null(d[["dm"]])) {
    .ckstop(fn, "`dm` must be given for intervals (`nboot` above 0)")
  }
  u <- .j2unit(d[["dm"]], d[["cell"]])
  each <- .j2each(nboot, seed)
  g <- length(u[["ustr"]])
  vapply(each, function(e) {
    d[["w"]] * .j2bc(u[["ustr"]], cunif(g, e))[u[["unit"]]]
  }, numeric(length(d[["w"]])))
}

#' The largest x at which the non-decreasing piecewise linear function
#' through (xs, ys) is at most v: the last knot at or below v, then the
#' crossing to the next knot; NA when ys starts above v.
#' @noRd
.j2last <- function(xs, ys, v) {
  k <- which(ys <= v + 1e-12)
  if (!length(k) || k[[1L]] != 1L) {
    return(NA_real_)
  }
  k <- max(k)
  n <- length(xs)
  if (k == n) {
    return(xs[[n]])
  }
  xs[[k]] + (xs[[k + 1L]] - xs[[k]]) * (v - ys[[k]]) / (ys[[k + 1L]] - ys[[k]])
}

#' The reference group: `ref` (a label of lev) or the group with the
#' largest weighted release rate (the first in lev on ties).
#' @noRd
.j2ref <- function(ref, g, rel, w, fn) {
  lev <- g[["lev"]]
  if (!is.null(ref)) {
    ref <- as.character(ref)
    if (length(ref) != 1L || is.na(ref) || !(ref %in% lev)) {
      .ckstop(fn, "`ref` must be one of the leniency groups")
    }
    return(match(ref, lev))
  }
  if (isTRUE(g[["made"]])) {
    return(1L)
  }
  r <- vapply(seq_along(lev), function(j) {
    i <- which(g[["code"]] == j)
    sum(w[i] * rel[i]) / sum(w[i])
  }, 0)
  r[!is.finite(r)] <- -1
  which.max(r)
}
