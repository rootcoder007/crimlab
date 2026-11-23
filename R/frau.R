# Shared readers of the forensic functions of 0.1.0 (scrlr(), lrperf(),
# bbxerr(), semilr(), alfreq(), hapmp(), lrfpp(), ncntst(), dviscr(), hwex(),
# betaw(), sslr(), lrverb(), ncpost(), lrdec()): profiles, frequency tables
# and likelihood ratios in the shapes gmixlr() and pedlr() take.

#' "a, b and c" from a vector of words.
#' @noRd
.frand <- function(x) {
  if (length(x) < 2L) {
    return(x)
  }
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

#' A data frame with the columns cols (NULL passes when null is TRUE).
#' @noRd
.frdf <- function(d, cols, what, fn, null = FALSE) {
  if (null && is.null(d)) {
    return(NULL)
  }
  if (!is.data.frame(d) || !all(cols %in% names(d))) {
    .ckstop(fn, "`%s` must be %sa data frame with columns %s", what,
            if (null) "NULL or " else "", .frand(cols))
  }
  d
}

#' Labels of a column as text: numbers as R prints them, no missing values.
#' @noRd
.frlab <- function(x, what, fn) {
  if (is.factor(x)) x <- as.character(x)
  if (!(is.character(x) || is.numeric(x) || is.logical(x)) || anyNA(x)) {
    .ckstop(fn, "`%s` must be labels with no missing values", what)
  }
  .cktxt(as.character(x), what, fn)
}

#' Likelihood ratios: numbers from 0, Inf allowed, at least one, none
#' missing.
#' @noRd
.frlr <- function(x, what, fn, pos = FALSE) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x < 0) ||
        (pos && any(x == 0 | !is.finite(x)))) {
    .ckstop(fn, "`%s` must be %s numbers, at least one", what,
            if (pos) "positive finite" else "non-negative")
  }
  as.numeric(x)
}

#' The frequency table as a list by marker of named frequencies (above 0,
#' at most 1, summing to at most 1 at a marker), markers in order of first
#' appearance.
#' @noRd
.frfq <- function(freq, fn, what = "freq", col = "freq") {
  .frdf(freq, c("locus", "allele", col), what, fn)
  lc <- .frlab(freq[["locus"]], paste0(what, "$locus"), fn)
  al <- .frlab(freq[["allele"]], paste0(what, "$allele"), fn)
  f <- freq[[col]]
  if (!is.numeric(f) || anyNA(f) || any(f <= 0 | f > 1)) {
    .ckstop(fn, "`%s$%s` must be numbers above 0 and at most 1", what, col)
  }
  if (!length(f)) .ckstop(fn, "`%s` must have at least one row", what)
  if (anyDuplicated(paste(lc, al, sep = "\r"))) {
    .ckstop(fn, "`%s` lists an allele twice at one marker", what)
  }
  out <- lapply(split(seq_along(lc), factor(lc, unique(lc))),
                function(i) stats::setNames(as.numeric(f[i]), al[i]))
  s <- vapply(out, sum, 0)
  if (any(s > 1 + 1e-9)) {
    .ckstop(fn, "`%s` sums above 1 at marker %s", what,
            names(s)[s > 1 + 1e-9][1L])
  }
  out
}

#' Profiles (id, locus, a1, a2) as a list by id of lists by marker of two
#' allele labels.
#' @noRd
.frref <- function(ref, fn, what = "ref") {
  if (is.null(ref)) {
    return(list())
  }
  .frdf(ref, c("id", "locus", "a1", "a2"), what, fn, null = TRUE)
  id <- .frlab(ref[["id"]], paste0(what, "$id"), fn)
  lc <- .frlab(ref[["locus"]], paste0(what, "$locus"), fn)
  a1 <- .frlab(ref[["a1"]], paste0(what, "$a1"), fn)
  a2 <- .frlab(ref[["a2"]], paste0(what, "$a2"), fn)
  if (anyDuplicated(paste(id, lc, sep = "\r"))) {
    .ckstop(fn, "`%s` gives one profile two genotypes at one marker", what)
  }
  lapply(split(seq_along(id), factor(id, unique(id))), function(i) {
    stats::setNames(lapply(i, function(j) c(a1[j], a2[j])), lc[i])
  })
}

#' Ids that must be profiles of ref (NULL: none).
#' @noRd
.frids <- function(x, ref, what, fn) {
  if (is.null(x)) {
    return(character(0))
  }
  x <- .frlab(x, what, fn)
  bad <- setdiff(x, names(ref))
  if (length(bad)) {
    .ckstop(fn, "`%s` names %s, not a profile of `ref`", what, bad[1L])
  }
  if (anyDuplicated(x)) .ckstop(fn, "`%s` names a profile twice", what)
  x
}

#' The genotype of profile id at marker l, or a refusal naming both.
#' @noRd
.frgt <- function(ref, id, l, fn) {
  g <- ref[[id]][[l]]
  if (is.null(g)) {
    .ckstop(fn, "profile %s has no genotype at marker %s", id, l)
  }
  g
}

#' The chance of drawing the alleles al in turn by the sampling formula of
#' Balding and Nichols, given the counts cnt of the alleles already seen
#' (named, every allele of al among the names) and frequencies p.
#' @noRd
.frsf <- function(al, p, cnt, theta) {
  n <- sum(cnt)
  pr <- 1
  for (a in al) {
    pr <- pr * (cnt[[a]] * theta + (1 - theta) * p[[a]]) /
      (1 + (n - 1) * theta)
    cnt[[a]] <- cnt[[a]] + 1
    n <- n + 1
  }
  pr
}

#' The unordered genotypes of k allele codes as a two-column matrix (i <= j).
#' @noRd
.frgts <- function(k) {
  g <- which(upper.tri(diag(k), diag = TRUE), arr.ind = TRUE)
  g <- g[order(g[, 1L], g[, 2L]), , drop = FALSE]
  unname(g)
}

#' P_x(U) of mixlr(): x unknowns carry only alleles of the mixture (summed
#' frequency P) and between them every allele of U (frequencies pu), by
#' inclusion and exclusion.
#' @noRd
.frpx <- function(P, pu, x) {
  k <- length(pu)
  if (k > 2 * x) {
    return(0)
  }
  s <- 0
  for (m in 0:k) {
    sub <- if (m == 0L) list(integer(0)) else
      utils::combn(k, m, simplify = FALSE)
    for (t in sub) s <- s + (-1)^m * (P - sum(pu[t]))^(2 * x)
  }
  max(s, 0)
}

#' The alleles seen (locus, allele) as a list by marker, in order of first
#' appearance, with the frequency table of those markers; every allele seen
#' must be listed in freq.
#' @noRd
.frmix <- function(mix, freq, fn, what = "mix") {
  .frdf(mix, c("locus", "allele"), what, fn)
  if (!nrow(mix)) .ckstop(fn, "`%s` must have at least one allele", what)
  lc <- .frlab(mix[["locus"]], paste0(what, "$locus"), fn)
  al <- .frlab(mix[["allele"]], paste0(what, "$allele"), fn)
  f <- .frfq(freq, fn)
  e <- lapply(split(al, factor(lc, unique(lc))), unique)
  for (l in names(e)) {
    bad <- setdiff(e[[l]], names(f[[l]]))
    if (length(bad)) {
      .ckstop(fn, "allele %s at marker %s is not in `freq`", bad[1L], l)
    }
  }
  list(e = e, f = f)
}
