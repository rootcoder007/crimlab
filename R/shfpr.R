# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Shift of proportions of a target collision type after a treatment
#'
#' Whether a treatment changed the share of one kind of collision (fatal
#' and injury, night, rear-end) among all collisions at the treated sites:
#' the average after-minus-before difference in proportions and the
#' Wilcoxon signed-rank test of the Highway Safety Manual's shift of
#' proportions method (section 9.4.3, appendix 9A.3), with the exact
#' two-sided p-value in place of the manual's table lookup.
#'
#' @section Notation and estimator:
#' Treated sites \eqn{i = 1..n}: target collisions \eqn{x_{iB}} of
#' \eqn{N_{iB}} before and \eqn{x_{iA}} of \eqn{N_{iA}} after. With
#' \eqn{p_{iB} = x_{iB}/N_{iB}}, \eqn{p_{iA} = x_{iA}/N_{iA}} and \eqn{d_i
#' = p_{iA} - p_{iB}} (HSM eq. 9A.3-1 to 9A.3-3) the average shift is
#' \deqn{\bar d = \frac{1}{n}\sum_i d_i.}{dbar = mean(d).}
#' (eq. 9A.3-4). The test (eq. 9A.3-5 to 9A.3-7) ranks \eqn{|d_i|} of the
#' \eqn{n^*} sites with \eqn{d_i \ne 0}{d_i != 0}, ties at their average rank,
#' and
#' sums the ranks of the positive differences,
#' \deqn{T^+ = \sum_{d_i > 0} \mathrm{rank}(|d_i|).}{T+ = sum of the ranks
#'   of the positive d.}
#' Under the null hypothesis that the differences are symmetric about 0,
#' each sign is + or - with probability 1/2 independently given the
#' ranks; the exact law of \eqn{T^+} given the (tied) ranks is computed by
#' convolution over the doubled ranks (whole numbers), and the two-sided
#' p-value is \eqn{\min\{1, 2\min[P(T^+ \ge t), P(T^+ \le t)]\}}{min(1, 2
#' min[P(T^(+) >= t), P(T^(+) <= t)])}. This is
#' exact with or without ties (conditional on the ranks), and equals
#' `stats::wilcox.test(d, exact = TRUE)` when there are no ties or zeros.
#' The manual's rule, significant when \eqn{T^+} is outside its two
#' tabled critical values, is replaced by \eqn{p \le 1 - }{p <= 1 -}`level`.
#'
#' @section Assumptions and failure:
#' Sites independent; the change in proportion is measured against no
#' comparison group, so anything else that changed the share of the type
#' (reporting thresholds, injury coding) is credited to the treatment.
#' Proportions are unweighted: a site with two collisions counts as much
#' as one with forty. A site with no collisions in a period has no
#' proportion and is refused in words; all differences zero is refused
#' (no test). The convolution has \eqn{O(n^{*3})} cost; \eqn{n^*} up to
#' a few thousand is fast.
#'
#' Reproduces Highway Safety Manual (2010) section 9.12 (13 passing-lane
#' sites, fatal-and-injury share: average shift 0.10, \eqn{T^+ = 54},
#' not significant at 90 per cent).
#'
#' @param xb,nb Target and all collisions of each site before.
#' @param xa,na Target and all collisions of each site after.
#' @param level The confidence level of the decision (default 0.9).
#' @return A list of class `shfpr`: `tab` (`pb`, `pa`, `d`, `rank`, the
#'   rank `NA` at a zero difference), `dbar`, `tplus`, `nstar`, `p`,
#'   `sig`, `level`.
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 9,
#'   sample problem 9.12 (pp. 9-31 to 9-33) and appendix 9A.3 (equations
#'   9A.3-1 to 9A.3-7, pp. 9-41 to 9-43). AASHTO, Washington, DC.
#'   ISBN 978-1-56051-477-0.
#'
#'   Hollander, M. and Wolfe, D. A. (1973). *Nonparametric Statistical
#'   Methods*. Wiley, New York (the edition the HSM cites; the signed-rank
#'   law is computed here, not read from it).
#' @seealso [cgba()], [ebsafe()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' shfpr(xb = c(9, 3, 2, 6, 1), nb = c(17, 6, 6, 17, 1),
#'       xa = c(3, 2, 2, 2, 1), na = c(3, 3, 3, 3, 2))
#' @export
shfpr <- function(xb, nb, xa, na, level = 0.9) {
  fn <- "shfpr"
  xb <- as.vector(.cknum(xb, "xb", fn, scalar = FALSE, min = 0))
  n <- length(xb)
  a <- list(nb = nb, xa = xa, na = na)
  for (v in names(a)) {
    a[[v]] <- as.vector(.cknum(a[[v]], v, fn, scalar = FALSE, min = 0))
    if (length(a[[v]]) != n) {
      .ckstop(fn, "`%s` must have one value per value of `xb`, %d", v, n)
    }
  }
  .eblev(level, fn)
  if (any(a$nb == 0) || any(a$na == 0)) {
    .ckstop(fn, "every site needs collisions in both periods")
  }
  if (any(xb > a$nb) || any(a$xa > a$na)) {
    .ckstop(fn, "target collisions must not exceed all collisions")
  }
  pb <- xb / a$nb
  pa <- a$xa / a$na
  d <- pa - pb
  nz <- d != 0
  if (!any(nz)) .ckstop(fn, "every difference is zero: no test")
  rk <- rep(NA_real_, n)
  rk[nz] <- rank(abs(d[nz]))
  tp <- sum(rk[nz & d > 0])
  p <- .srexact(rk[nz], tp)
  structure(list(tab = data.frame(pb = pb, pa = pa, d = d, rank = rk),
                 dbar = mean(d), tplus = tp, nstar = sum(nz), p = p,
                 sig = p <= 1 - level, level = level), class = "shfpr")
}

#' @export
print.shfpr <- function(x, ...) {
  cat("shfpr: shift of proportions at", nrow(x$tab), "sites\n")
  cat("average shift ", format(x$dbar, digits = 4), "; T+ = ",
      format(x$tplus), " of n* = ", x$nstar, "; exact p = ",
      format(x$p, digits = 3), if (x$sig) " (significant)" else
        " (not significant)", " at ", 100 * x$level, "%\n", sep = "")
  invisible(x)
}

#' Exact two-sided p-value of T+ given (mid)ranks r.
#' @noRd
.srexact <- function(r, t) {
  h <- as.integer(round(2 * r))
  f <- c(1, numeric(sum(h)))
  for (v in h) {
    g <- f
    s <- seq.int(v + 1L, length(f))
    g[s] <- g[s] + f[s - v]
    f <- g / 2
  }
  k <- as.integer(round(2 * t))
  up <- sum(f[(k + 1L):length(f)])
  lo <- sum(f[1:(k + 1L)])
  min(1, 2 * min(up, lo))
}
