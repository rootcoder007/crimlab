# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Before-after evaluation with a comparison group
#'
#' The safety effectiveness of a treatment (a camera, a campaign, a
#' redesign) from before and after collisions at treated sites, with the
#' change at untreated comparison sites standing for what would have
#' happened without it: the comparison-group method of the Highway Safety
#' Manual (section 9.4.2, appendix 9A.2), an odds ratio per treated site
#' pooled on the log scale with inverse-variance weights.
#'
#' @section Notation and estimator:
#' Treated sites \eqn{i = 1..n} with observed \eqn{X_{iB}, X_{iA}} and
#' SPF-predicted \eqn{P_{iB}, P_{iA}} collisions summed over the before and
#' after periods; comparison sites \eqn{j = 1..m} with \eqn{X_{jB}, X_{jA},
#' P_{jB}, P_{jA}}; period lengths in years \eqn{Y_{BT}, Y_{AT}, Y_{BC},
#' Y_{AC}} (`yrs`). For each pair (HSM eq. 9A.2-1 to 9A.2-8)
#' \deqn{a_{ijB} = \frac{P_{iB}}{P_{jB}}\frac{Y_{BT}}{Y_{BC}},\quad
#'   a_{ijA} = \frac{P_{iA}}{P_{jA}}\frac{Y_{AT}}{Y_{AC}},\quad
#'   C_{iB} = \sum_j X_{jB} a_{ijB},\quad C_{iA} = \sum_j X_{jA} a_{ijA},}{
#'   a_ijB = (P_iB / P_jB)(Y_BT / Y_BC), a_ijA = (P_iA / P_jA)(Y_AT / Y_AC),
#'   C_iB = sum_j X_jB a_ijB, C_iA = sum_j X_jA a_ijA,}
#' the comparison ratio \eqn{r_i = C_{iA}/C_{iB}}, the expected after
#' collisions without treatment \eqn{\hat X_{iA} = X_{iB} r_i}{X_hat_iA = X_iB
#' r_i}, and
#' (eq. 9A.2-9 to 9A.2-17)
#' \deqn{\mathrm{OR}_i = X_{iA}/\hat X_{iA},\quad R_i = \ln \mathrm{OR}_i,
#'   \quad s_i^2 = \frac{1}{X_{iB}} + \frac{1}{X_{iA}} + \frac{1}{C_{iB}} +
#'   \frac{1}{C_{iA}},\quad w_i = 1/s_i^2,}{OR_i = X_iA / Xhat_iA, R_i =
#'   log OR_i, s2_i = 1/X_iB + 1/X_iA + 1/C_iB + 1/C_iA, w_i = 1 / s2_i,}
#' \deqn{R = \frac{\sum_i w_i R_i}{\sum_i w_i},\quad \mathrm{OR} = e^R,\quad
#'   \mathrm{SE} = 100\,\frac{\mathrm{OR}}{\sqrt{\sum_i w_i}},}{R = sum(w R)
#'   / sum(w), OR = exp(R), SE = 100 OR / sqrt(sum w),}
#' and the safety effectiveness \eqn{100(1 - \mathrm{OR})}{100(1 - OR)} per
#' cent (the
#' manual's eq. 9A.2-16 prints \eqn{1 - R}; its sample problem computes
#' \eqn{1 - \mathrm{OR}}{1 - OR}, as here). SE is the delta-method standard
#' error
#' of \eqn{100\,e^R}{100 exp(R)}. `z` is effectiveness / SE; the manual
#' calls \eqn{|z| \ge 1.7}{|z| >= 1.7} significant at about 90 per cent and
#' \eqn{\ge 2}{>= 2}
#' at about 95 per cent. The interval of OR is \eqn{\exp(R \pm
#' z_{1-\alpha/2} / \sqrt{\sum w_i})}{exp(R +- z / sqrt(sum w))} (normal on
#' the log scale; not in the manual).
#'
#' @section Algorithm:
#' Closed forms: for each treated site the sums over the comparison
#' sites, then the pooling; of the order of \eqn{n m}{n m} operations.
#'
#' @section Assumptions and failure:
#' The comparison sites share the treated sites' trends in traffic,
#' weather and reporting (the comparison ratio carries them), and the
#' treated sites were not chosen for high before counts (no correction for
#' regression to the mean: use [ebsafe()] for that). Collisions are Poisson
#' (the variance terms are \eqn{1/X}). A treated site with no collisions in
#' one of the periods has no log odds ratio: it is left out of the pooling with
#' a warning and `NA` in its row (the manual's sample problem drops three
#' such sites); every comparison sum \eqn{C_{iB}, C_{iA}} must be positive.
#'
#' Reproduces Highway Safety Manual (2010) section 9.11 (13 passing-lane
#' sites, 15 comparison sites: OR = 1.391, safety effectiveness -39.1 per
#' cent, sum of weights 17.78, not significant).
#'
#' @param trt The treated sites: a data frame with columns `xb`, `xa`
#'   (observed before and after) and `pb`, `pa` (predicted before and
#'   after, summed over each period).
#' @param cmp The comparison sites: a data frame with the same columns.
#' @param yrs The lengths of the periods in years: `c(tb, ta, cb, ca)`,
#'   treated before and after, comparison before and after.
#' @param level The level of the interval of OR. Default `0.95`.
#' @return A list of class `cgba`: `tab`, one row per treated site (`xb`,
#'   `xa`, `cb`, `ca`, `r`, `exa`, `or`, `lor`, `s2`, `w`); `or`, `lor`,
#'   `eff`, `se`, `z`, `lo`, `hi` (interval of OR), `sw` (sum of weights),
#'   `used` (sites pooled), `level`.
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 9,
#'   section 9.4.2 and sample problem 9.11 (pp. 9-23 to 9-31), appendix 9A.2
#'   (equations 9A.2-1 to 9A.2-17, pp. 9-38 to 9-41). AASHTO, Washington,
#'   DC. ISBN 978-1-56051-477-0.
#'
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Chapter 7 (before-after studies).
#' @seealso [ebsafe()] (empirical Bayes before-after), [shfpr()], [didfe()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' trt <- data.frame(xb = c(16, 6, 17, 9), xa = c(2, 2, 9, 5),
#'                   pb = c(13.2, 13.1, 8.3, 5.8), pa = c(5.3, 5.2, 3.3, 2.1))
#' cmp <- data.frame(xb = c(27, 5, 21, 26, 12), xa = c(4, 5, 2, 11, 4),
#'                   pb = c(19, 21, 13, 13, 8), pa = c(8, 9, 5, 5, 3))
#' cgba(trt, cmp, yrs = c(5, 2, 7, 3))
#' @export
cgba <- function(trt, cmp, yrs, level = 0.95) {
  fn <- "cgba"
  t <- .cgdf(trt, "trt", fn)
  k <- .cgdf(cmp, "cmp", fn)
  y <- as.vector(.cknum(yrs, "yrs", fn, scalar = FALSE, positive = TRUE))
  if (length(y) != 4L) .ckstop(fn, "`yrs` must be four numbers: tb, ta, cb, ca")
  .eblev(level, fn)
  cb <- vapply(t$pb, function(p) sum(k$xb * (p / k$pb) * (y[1] / y[3])), 1)
  ca <- vapply(t$pa, function(p) sum(k$xa * (p / k$pa) * (y[2] / y[4])), 1)
  if (any(cb <= 0) || any(ca <= 0)) {
    .ckstop(fn, "the comparison sites have no collisions in a period")
  }
  r <- ca / cb
  ex <- t$xb * r
  ok <- t$xb > 0 & t$xa > 0
  if (!all(ok)) {
    warning(sprintf(paste("cgba: %d treated site(s) with no collisions in a",
                          "period left out (no log odds ratio)"), sum(!ok)),
            call. = FALSE)
  }
  if (!any(ok)) .ckstop(fn, "no treated site has collisions in both periods")
  or <- ifelse(ok, t$xa / ex, NA_real_)
  lr <- log(or)
  s2 <- ifelse(ok, 1 / t$xb + 1 / t$xa + 1 / cb + 1 / ca, NA_real_)
  w <- 1 / s2
  sw <- sum(w[ok])
  rr <- sum(w[ok] * lr[ok]) / sw
  o <- exp(rr)
  eff <- 100 * (1 - o)
  se <- 100 * o / sqrt(sw)
  z <- stats::qnorm(1 - (1 - level) / 2)
  tab <- data.frame(xb = t$xb, xa = t$xa, cb = cb, ca = ca, r = r, exa = ex,
                    or = or, lor = lr, s2 = s2, w = w)
  structure(list(tab = tab, or = o, lor = rr, eff = eff, se = se,
                 z = eff / se, lo = exp(rr - z / sqrt(sw)),
                 hi = exp(rr + z / sqrt(sw)), sw = sw, used = sum(ok),
                 level = level), class = "cgba")
}

#' @export
print.cgba <- function(x, ...) {
  cat("cgba: comparison-group before-after,", x$used, "of", nrow(x$tab),
      "treated sites pooled\n")
  print(format(x$tab, digits = 4), row.names = FALSE)
  cat("odds ratio ", format(x$or, digits = 4), " (", format(x$lo, digits = 4),
      " to ", format(x$hi, digits = 4), "); safety effectiveness ",
      format(x$eff, digits = 3), "% (SE ", format(x$se, digits = 3),
      ", z ", format(x$z, digits = 3), ")\n", sep = "")
  invisible(x)
}

#' @param x A result of [cgba()].
#' @param ... Passed to [graphics::plot()].
#' @return `plot()`: each pooled site's log odds ratio with its interval
#'   \eqn{R_i \pm z_{1-\alpha/2} s_i}{R_i +- z s_i} at the fit's `level`,
#'   the pooled \eqn{R} dashed; invisibly, the data drawn (`site`, `lor`,
#'   `lo`, `hi`).
#' @rdname cgba
#' @export
plot.cgba <- function(x, ...) {
  .pck(x, "cgba", "tab")
  t <- x$tab
  i <- which(!is.na(t$lor))
  se <- sqrt(t$s2[i])
  # the fit's level, as its interval of OR
  z <- stats::qnorm(1 - (1 - x$level) / 2)
  lo <- t$lor[i] - z * se
  hi <- t$lor[i] + z * se
  graphics::plot(t$lor[i], seq_along(i), xlim = range(c(lo, hi, 0)),
                 pch = 15, cex = sqrt(t$w[i] / max(t$w[i])) * 1.5,
                 yaxt = "n", xlab = "log odds ratio", ylab = "site", ...)
  graphics::axis(2, at = seq_along(i), labels = i, las = 1)
  graphics::segments(lo, seq_along(i), hi, seq_along(i))
  graphics::abline(v = c(0, x$lor), lty = c(1, 2))
  invisible(data.frame(site = i, lor = t$lor[i], lo = lo, hi = hi))
}

#' A data frame of sites with xb, xa, pb, pa.
#' @noRd
.cgdf <- function(d, what, fn) {
  if (!is.data.frame(d) || !all(c("xb", "xa", "pb", "pa") %in% names(d))) {
    .ckstop(fn, "`%s` must be a data frame with columns xb, xa, pb, pa", what)
  }
  if (!nrow(d)) .ckstop(fn, "`%s` must have at least one site", what)
  for (v in c("xb", "xa")) {
    .cknum(d[[v]], paste0(what, "$", v), fn, scalar = FALSE, min = 0)
  }
  for (v in c("pb", "pa")) {
    .cknum(d[[v]], paste0(what, "$", v), fn, scalar = FALSE, positive = TRUE)
  }
  lapply(d[c("xb", "xa", "pb", "pa")], as.numeric)
}
