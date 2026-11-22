# Experiments and trials: randomisation tests, Latin squares, two-level
# factorials, blinding indices and covariate adjustment. The command line
# and the other languages compute the same in C++ (cli/jtrl.inc).

#' Randomisation test and interval for two arms
#'
#' The randomisation test of a two-arm experiment that was completely
#' randomised, paired or randomised in blocks, with the interval for a
#' constant effect that the test gives when inverted. [blkprm()] gives the
#' test within blocks alone, drawing with its own generator and with the
#' two-sided p-value of \eqn{|T^*| \ge |T|}; prefer `rndtst()` for the
#' interval, the rank statistic, or a two-sided p-value that agrees with
#' the interval (twice the smaller one-sided one), and [blkprm()] for the
#' plain difference in means over all units of a blocked design.
#'
#' The test of Fisher (1935) and Pitman (1937) for an experiment that
#' assigned a treatment at random: the statistic is recomputed for every
#' assignment the design could have made, and the observed value is
#' compared with them. Nothing is assumed about the outcome's distribution;
#' the randomisation itself is the basis of the inference (Ernst 2004).
#' The interval inverts the test under a constant additive effect: it
#' holds the effects \eqn{\tau} for which the outcomes with \eqn{\tau}
#' taken from the treated, \eqn{y_i - \tau z_i}, are not rejected
#' (Rosenbaum 2002, ch. 2).
#'
#' The design is read from `block`: none, a completely randomised
#' experiment (`"complete"`); blocks of two units with one treated each,
#' a paired one (`"paired"`); other blocks, a randomised block design
#' (`"blocked"`). The assignments kept are those that leave each block
#' with its number of treated units. With \eqn{m_b} units in block
#' \eqn{b}, \eqn{n_{1b}} of them treated, \eqn{n_{0b} = m_b - n_{1b}} and
#' \eqn{N} units in all, the statistic of an assignment \eqn{z} and of
#' values \eqn{v} is the block-weighted difference in means
#' \deqn{T(z, v) = \sum_b \frac{m_b}{N} \left( \frac{1}{n_{1b}}
#'   \sum_{i \in b} z_i v_i - \frac{1}{n_{0b}} \sum_{i \in b}
#'   (1 - z_i) v_i \right),}
#' the difference in means of the two arms without blocks, the mean of the
#' pairs' differences with pairs. `stat = "diff"` takes \eqn{v = y};
#' `"rank"` takes the aligned ranks of Hodges and Lehmann (1962): the
#' ranks over all units of \eqn{y} less its block's mean (the plain ranks,
#' and the Wilcoxon rank-sum test, without blocks).
#'
#' When the design has at most `nperm` assignments
#' (\eqn{\prod_b \binom{m_b}{n_{1b}}}) all are enumerated and the p-value
#' is the share at least as extreme as the observed one, the observed
#' assignment included. Otherwise `nperm` assignments are drawn, block by
#' block the units with the smallest of uniforms from [cunif()] at `seed`
#' (the same draws in every language), and
#' \eqn{p = (1 + k) / (1 + nperm)} with \eqn{k} of them at least as
#' extreme (Phipson and Smyth 2010). Values within
#' \eqn{10^{-9}(|T| + \max|v|)} of the observed one count as at least as
#' extreme. The two-sided p-value is twice the smaller one-sided one, at
#' most 1.
#'
#' With `stat = "diff"` the statistic of \eqn{y - \tau z} under an
#' assignment \eqn{\pi} is \eqn{a_\pi - \tau b_\pi}, with
#' \eqn{a_\pi = T(\pi, y)} and \eqn{b_\pi = T(\pi, z) \le 1}, so each
#' one-sided p-value is a step function of \eqn{\tau} that jumps at
#' \eqn{\tau_\pi = (a_\pi - T_0) / (b_\pi - 1)}: the ends of the interval
#' are order statistics of the \eqn{\tau_\pi}, exactly. With
#' `stat = "rank"` they are found by 60 bisections between
#' \eqn{\pm 2 (\max y - \min y)}. The interval at `level` is two-sided for
#' `alt = "two.sided"` (each end at \eqn{(1 - level) / 2}) and one-sided
#' otherwise. When too few assignments exist to reject anything, an end is
#' infinite: the honest answer.
#'
#' Errors: `y` not finite numbers; `tr` not 0 or 1, one per value of `y`;
#' `block` not labels, one per value; an arm, or a block's arm, empty;
#' `level` not strictly between 0 and 1; `nperm` not a whole number from 1
#' to 1000000, or `nperm` times the units above 10000000; `seed` not a
#' whole number from 0 to 2147483647.
#'
#' @param y The outcome: finite numbers, one per unit.
#' @param tr The treatment of each unit: 0 or 1 (or `FALSE`, `TRUE`).
#' @param block `NULL` (a completely randomised experiment) or the block
#'   (or pair) of each unit: labels.
#' @param stat `"diff"` (the difference in means) or `"rank"` (in aligned
#'   ranks).
#' @param alt The alternative: `"two.sided"`, `"greater"` (the treated
#'   higher) or `"less"`.
#' @param level The level of the interval: one number strictly between 0
#'   and 1.
#' @param nperm The most assignments enumerated, and the number drawn when
#'   there are more: a whole number from 1 to 1000000.
#' @param seed `NULL` (drawn from R's generator, so [set.seed()] fixes it)
#'   or a whole number from 0 to 2147483647; not used when every
#'   assignment is enumerated.
#' @return A list: `tab`, one row: `est` (the block-weighted difference in
#'   means of `y`), `stat` (the observed statistic), `p`, `lo` and `hi`
#'   (the interval for a constant effect, in the units of `y`); `design`;
#'   `stat`; `alt`; `level`; `exact` (`TRUE` when every assignment was
#'   enumerated); `nassign` (the assignments used); `seed` (`NA` with
#'   `exact`); and `dist`, the statistic under each assignment used.
#' @references
#'   Fisher, R. A. (1935). *The Design of Experiments*. Oliver and Boyd.
#'
#'   Pitman, E. J. G. (1937). Significance tests which may be applied to
#'   samples from any populations. *Supplement to the Journal of the Royal
#'   Statistical Society*, 4(1), 119-130. \doi{10.2307/2984124}
#'
#'   Hodges, J. L. and Lehmann, E. L. (1962). Rank methods for combination
#'   of independent experiments in analysis of variance. *The Annals of
#'   Mathematical Statistics*, 33(2), 482-497. \doi{10.1214/aoms/1177704575}
#'
#'   Rosenbaum, P. R. (2002). *Observational Studies*, 2nd ed. Springer.
#'   \doi{10.1007/978-1-4757-3692-2}
#'
#'   Ernst, M. D. (2004). Permutation methods: a basis for exact inference.
#'   *Statistical Science*, 19(4), 676-685.
#'   \doi{10.1214/088342304000000396}
#'
#'   Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never
#'   be zero: calculating exact p-values when permutations are randomly
#'   drawn. *Statistical Applications in Genetics and Molecular Biology*,
#'   9(1), 39. \doi{10.2202/1544-6115.1585}
#'
#'   Taback, N. (2022). *Design and Analysis of Experiments and
#'   Observational Studies using R*, ch. 3. Chapman and Hall/CRC.
#'   \doi{10.1201/9781003033691}
#' @seealso [blkprm()] for the test within blocks with its own draws;
#'   [rndalc()] for the randomisation lists; [pwrsim()] for power.
#' @examples
#' # ten units, five treated: 252 assignments, all enumerated
#' y <- c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6)
#' tr <- c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0)
#' rndtst(y, tr)$tab
#' # six pairs (64 assignments)
#' rndtst(c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), rep(c(1, 0), 6),
#'        block = rep(1:6, each = 2), stat = "rank")$tab
#' # more assignments than nperm: drawn
#' set.seed(2)
#' z <- rep(0:1, 20)
#' rndtst(rnorm(40) + 0.5 * z, z, nperm = 999, seed = 3)$tab
#' try(rndtst(y, rep(1, 10)))
#' @export
rndtst <- function(
  y,
  tr,
  block = NULL,
  stat = c("diff", "rank"),
  alt = c("two.sided", "greater", "less"),
  level = 0.95,
  nperm = 2000,
  seed = NULL
) {
  f <- "rndtst"
  y <- .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  tr <- .trl01(tr, n, "y", f)
  b <- .trlblk(block, tr, n, f)
  stat <- .ckmarg("stat", f)
  alt <- .ckmarg("alt", f)
  level <- .xpopen(level, "level", f)
  nperm <- .cknum(nperm, "nperm", f, min = 1, max = 1e6, whole = TRUE)
  if (n * nperm > 1e7) {
    .ckstop(f, "`nperm` times the number of units must be at most 10000000")
  }
  exact <- prod(choose(b$m, b$n1)) <= nperm
  if (exact) {
    seed <- NA_real_
    z <- .trlenum(b)
  } else {
    seed <- .xpseed(seed, f)
    z <- .trlmc(b, nperm, seed)
  }
  w <- .trlwts(b, n)
  v <- if (stat == "diff") y else .trlrk(y, b$c)
  a <- .trlT(z, v, w)
  t0 <- .trlT(tr == 1, v, w)
  cc <- if (exact) 0 else 1
  p <- .trlp(a, t0, max(abs(v)), cc, alt)
  ci <- if (stat == "diff") {
    .trlcid(a, .trlT(z, tr, w), colSums(z != (tr == 1)) == 0, t0, alt,
            level, cc)
  } else {
    .trlcir(y, tr, b$c, z, w, alt, level, cc)
  }
  des <- if (length(b$m) == 1L) "complete" else if (all(b$m == 2L)) {
    "paired"
  } else {
    "blocked"
  }
  list(tab = data.frame(est = .trlT(tr == 1, y, w), stat = t0, p = p,
                        lo = ci[[1L]], hi = ci[[2L]]),
       design = des, stat = stat, alt = alt, level = level, exact = exact,
       nassign = ncol(z), seed = seed, dist = a)
}

# 0 or 1 (or FALSE, TRUE) treatments, n of them, as doubles.
.trl01 <- function(tr, n, what, f) {
  ok <- (is.numeric(tr) || is.logical(tr)) && length(tr) == n &&
    !anyNA(tr) && all(tr %in% c(0, 1))
  if (!ok) {
    .ckstop(f, "`tr` must be 0 or 1 (or FALSE, TRUE), one per value of `%s`",
            what)
  }
  as.numeric(tr)
}

# Labels, n of them and none missing, as codes from 1 in the order of the
# sorted distinct labels (by bytes, as in every language).
.trllab <- function(x, what, n, f) {
  ok <- (is.numeric(x) || is.character(x) || is.factor(x) ||
           is.logical(x)) && length(x) == n && !anyNA(x)
  if (!ok) {
    .ckstop(f, "`%s` must be labels, one per value of `y`, none missing",
            what)
  }
  s <- as.character(x)
  lev <- sort(unique(s), method = "radix")
  list(c = match(s, lev), lev = lev)
}

# The blocks: codes c, sizes m and treated n1; every block with both arms.
.trlblk <- function(block, tr, n, f) {
  cd <- if (is.null(block)) rep(1L, n) else .trllab(block, "block", n, f)$c
  m <- tabulate(cd)
  n1 <- tabulate(cd[tr == 1], length(m))
  if (any(n1 == 0L | n1 == m)) {
    .ckstop(f, if (is.null(block)) {
      "`tr` must hold treated and control units"
    } else {
      "every block must hold treated and control units"
    })
  }
  list(c = cd, m = m, n1 = n1)
}

# Every assignment that keeps each block's number of treated: an N x M
# logical matrix, block 1's choice varying fastest, each block's choices
# in the order of combn().
.trlenum <- function(b) {
  ix <- lapply(seq_along(b$m), function(k) which(b$c == k))
  cm <- lapply(seq_along(b$m), function(k) {
    utils::combn(b$m[[k]], b$n1[[k]])
  })
  g <- expand.grid(lapply(cm, function(x) seq_len(ncol(x))))
  z <- matrix(FALSE, length(b$c), nrow(g))
  for (k in seq_along(ix)) {
    r <- ix[[k]][cm[[k]][, g[[k]]]]
    z[cbind(r, rep(seq_len(nrow(g)), each = b$n1[[k]]))] <- TRUE
  }
  z
}

# nperm assignments drawn: in draw j, in each block, the units with the
# n1 smallest of the uniforms (j - 1) N + 1 to j N of cunif(N nperm, seed)
# (ties by position).
.trlmc <- function(b, nperm, seed) {
  n <- length(b$c)
  u <- matrix(cunif(n * nperm, seed), n)
  z <- matrix(FALSE, n, nperm)
  for (k in seq_along(b$m)) {
    ib <- which(b$c == k)
    ub <- u[ib, , drop = FALSE]
    o <- order(col(ub), ub)
    r <- (o - 1L) %% length(ib) + 1L
    pick <- rep(seq_along(ib) <= b$n1[[k]], nperm)
    zb <- matrix(FALSE, length(ib), nperm)
    zb[cbind(r[pick], rep(seq_len(nperm), each = b$n1[[k]]))] <- TRUE
    z[ib, ] <- zb
  }
  z
}

# The weights of T(): a = w1 + w0 and w0, with w1 = m_b / (N n1_b) and
# w0 = m_b / (N n0_b), so that T(z, v) = sum(z a v) - sum(w0 v).
.trlwts <- function(b, n) {
  m <- b$m[b$c]
  w0 <- m / (n * (m - b$n1[b$c]))
  list(a = m / (n * b$n1[b$c]) + w0, w0 = w0)
}

# T() of each column of z (a logical matrix or vector) for the values v.
.trlT <- function(z, v, w) {
  colSums(as.matrix(z) * (w$a * v)) - sum(w$w0 * v)
}

# The aligned ranks: the ranks over all units of v less its block's mean
# (the plain ranks with one block).
.trlrk <- function(v, cd) {
  if (all(cd == 1L)) {
    return(rank(v))
  }
  mu <- vapply(seq_len(max(cd)), function(k) sum(v[cd == k]), 0) /
    tabulate(cd)
  rank(v - mu[cd])
}

# The one-sided p-values c(greater, less) of t0 among a (cc = 1: a drawn,
# the observed counted once more); without alt, else the p-value of alt.
.trlp <- function(a, t0, vmax, cc, alt = NULL) {
  tol <- 1e-9 * (abs(t0) + vmax)
  m <- length(a) + cc
  p <- c((cc + sum(a >= t0 - tol)) / m, (cc + sum(a <= t0 + tol)) / m)
  if (is.null(alt)) {
    return(p)
  }
  switch(alt, greater = p[[1L]], less = p[[2L]], min(1, 2 * min(p)))
}

# The share of each tail of the interval.
.trlal <- function(alt, level) {
  if (alt == "two.sided") (1 - level) / 2 else 1 - level
}

# The interval of the difference in means: the ends are order statistics
# of (a - t0) / (b - 1) over the assignments other than the observed one.
.trlcid <- function(a, bb, same, t0, alt, level, cc) {
  al <- .trlal(alt, level)
  d <- sort((a[!same] - t0) / (bb[!same] - 1))
  j <- floor(al * (length(a) + cc) - cc - sum(same)) + 1
  lo <- if (j <= 0) -Inf else d[[j]]
  hi <- if (j <= 0) Inf else d[[length(d) + 1L - j]]
  c(if (alt == "less") -Inf else lo, if (alt == "greater") Inf else hi)
}

# The interval of the aligned-rank statistic, by bisection.
.trlcir <- function(y, tr, cd, z, w, alt, level, cc) {
  al <- .trlal(alt, level)
  r <- max(y) - min(y)
  h <- 2 * (if (r > 0) r else 1)
  pk <- function(d, k) {
    v <- .trlrk(y - d * tr, cd)
    .trlp(.trlT(z, v, w), .trlT(tr == 1, v, w), max(abs(v)), cc)[[k]]
  }
  lo <- if (alt == "less") -Inf else {
    .trlbis(function(d) pk(d, 1L) > al, -h, h, -Inf)
  }
  hi <- if (alt == "greater") Inf else {
    .trlbis(function(d) pk(d, 2L) <= al, -h, h, Inf)
  }
  c(lo, hi)
}

# Where ok() turns from FALSE to TRUE between a and b, by 60 bisections;
# out when it does not (ok(a) already, or not ok(b)).
.trlbis <- function(ok, a, b, out) {
  if (ok(a) || !ok(b)) {
    return(out)
  }
  for (i in seq_len(60L)) {
    m <- (a + b) / 2
    if (ok(m)) b <- m else a <- m
  }
  (a + b) / 2
}
