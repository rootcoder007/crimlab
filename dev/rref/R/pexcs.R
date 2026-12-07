# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Probability that a crash type is over-represented, and its excess
#'
#' Network screening by proportions (Highway Safety Manual, sections
#' 4.4.2.9 and 4.4.2.10): for each site, the probability that the
#' long-term proportion of a target crash type (angle, rear-end, night,
#' fatal and injury, ...) is above the proportion of its reference
#' population, from a beta-binomial model whose beta prior is fitted to
#' the sites by moments; and the excess proportion of the sites whose
#' probability passes a limit. Useful to direct enforcement at sites where
#' one kind of collision is unusually common.
#'
#' @section Notation and estimator:
#' Sites \eqn{i} of one reference population, target crashes \eqn{x_i}
#' out of \eqn{n_i} crashes, observed proportion \eqn{p_i = x_i / n_i}
#' (HSM equation 4-18). Only sites with \eqn{x_i \ge 2}{x_i >= 2} enter the
#' estimates below and receive a probability (the HSM's rule, eq. 4-20,
#' 4-21; such a site also has \eqn{n_i \ge 2}{n_i >= 2}); `m` is their number.
#' The threshold proportion (eq. 4-19) is, unless given in `pstar`,
#' \deqn{p^* = \sum_i x_i \big/ \sum_i n_i}{p* = sum(x) / sum(n)}
#' over all sites of the population. With the sites \eqn{x_i \ge 2}{x_i >= 2},
#' \deqn{s^2 = \frac{1}{m-1}\left[\sum_i \frac{x_i^2 - x_i}{n_i^2 - n_i}
#'   - \frac{1}{m}\Big(\sum_i p_i\Big)^2\right], \qquad \bar p =
#'   \frac{1}{m}\sum_i p_i,}{s2 = [sum((x^2 - x) / (n^2 - n)) - (sum p)^2
#'   / m] / (m - 1), pbar = mean(p),}
#' (eq. 4-20, 4-21; \eqn{(x^2-x)/(n^2-n)} is the unbiased estimate of
#' \eqn{\pi_i^2}{pi_i^2} under binomial sampling, so \eqn{s^2} estimates the
#' between-site variance of the true proportions \eqn{\pi_i}{pi_i}), and the
#' beta prior by moments (eq. 4-22, 4-23)
#' \deqn{\alpha = \frac{\bar p^2 - \bar p^3 - s^2 \bar p}{s^2}, \qquad
#'   \beta = \frac{\alpha}{\bar p} - \alpha.}{alpha = (pbar^2 - pbar^3 -
#'   s2 pbar) / s2, beta = alpha / pbar - alpha.}
#' The posterior of \eqn{\pi_i}{pi_i} is \eqn{\mathrm{Beta}(\alpha + x_i,
#' \beta + n_i - x_i)}{Beta(alpha + x_i, beta + n_i - x_i)} and the reported
#' probability (eq. 4-24) is
#' \deqn{P(\pi_i > p^* \mid x_i, n_i) = 1 - I_{p^*}(\alpha + x_i, \beta +
#'   n_i - x_i),}{prob = 1 - pbeta(p*, alpha + x, beta + n - x),}
#' \eqn{I} the regularised incomplete beta function. The excess
#' proportion (eq. 4-25) is \eqn{p_i - p^*} for sites whose probability is
#' at least `lim`, `NA` for the others. Sites are ranked by `prob` and,
#' among those passing `lim`, by `excess`.
#'
#' @section Algorithm, assumptions and failure:
#' Closed form; the beta distribution function is that of R
#' (`stats::pbeta`, the C++ of the other languages uses the same
#' algorithm, TOMS 708). Assumptions: within a population the true
#' proportions are exchangeable draws from one beta law, and given
#' \eqn{\pi_i}{pi_i} the target crashes are binomial; volume is not used. A
#' population whose estimated between-site variance is not positive, or
#' whose \eqn{\alpha}{alpha} or \eqn{\beta}{beta} is not positive (sites more
#' alike
#' than binomial sampling allows), is refused in words: no beta prior
#' exists. Fewer than two sites with \eqn{x_i \ge 2}{x_i >= 2} are refused.
#' A site with fewer than two target crashes gets `NA` (as in the HSM).
#'
#' Reproduces Highway Safety Manual (2010) section 4.4.2.9 sample problem
#' (angle crashes at the 20 intersections of Table 4-5: \eqn{p^*} 0.22
#' and 0.34, \eqn{s^2} = 0.037 for the two-way stop-controlled sites,
#' probability 0.13 at intersection 7, and the ranking table) and the
#' excess proportions of section 4.4.2.10 (0.38, 0.27, 0.12, 0.10 at a
#' limit of 0.6). The manual's table of step 4 prints \eqn{s^2} 0.034,
#' \eqn{\alpha}{alpha} 0.91, \eqn{\beta}{beta} 3.2, its worked line 0.037,
#' 0.80, 2.84:
#' the latter agree with equation 4-20 and are what is computed. The
#' manual's probabilities of the two-way stop-controlled sites are
#' reproduced; those of its signalised sites (0.99, 0.81, 0.71, ... at
#' intersections 11, 9, 12) are not obtained from equations 4-20 to 4-24
#' with the data of Table 4-5 under any reading tried (sample or
#' population variance, \eqn{\bar p}{pbar} or \eqn{p^*} in eq. 4-22): this
#' function gives 0.96, 0.72, 0.62 there, with the same ranking of the top
#' four sites. The manual's excess proportions subtract proportions already
#' rounded to two decimals (0.61 - 0.34 = 0.27 for 0.262).
#'
#' @param x Target crashes of each site: whole numbers from 0.
#' @param n All crashes of each site: whole numbers, at least `x`.
#' @param grp `NULL` (one population), or the reference population of
#'   each site: labels.
#' @param pstar `NULL` (the threshold proportion of each population, eq.
#'   4-19), or one number in (0, 1), or one per population named by its label.
#' @param lim The limiting probability of the excess proportion. Default 0.9.
#' @param site `NULL`, or the names of the sites.
#' @return A list of class `pexcs`: `tab`, a data frame with one row per
#'   site (`site`, `grp`, `x`, `n`, `p`, `pstar`, `alpha`, `beta`,
#'   `prob`, `excess`, `rank`); `pop`, one row per population (`grp`,
#'   `pstar`, `m`, `s2`, `pbar`, `alpha`, `beta`); `lim`.
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 4,
#'   sections 4.4.2.9 and 4.4.2.10, pp. 4-52 to 4-58, equations 4-18 to
#'   4-25. AASHTO, Washington, DC. ISBN 978-1-56051-477-0.
#'
#'   Srinivasan, R., Gross, F., Lan, B. and Bahar, G. (2016). *Reliability
#'   of Safety Management Methods: Network Screening*. FHWA-SA-16-037.
#'   Federal Highway Administration, Office of Safety, Washington, DC.
#'   Table 1, p. 5 (both measures are not affected by regression to the
#'   mean when based on a long period).
#'
#'   Federal Highway Administration (n.d.). *Screening Your Network to
#'   Improve Roadway Safety Performance - Getting Started*. FHWA-SA-17-008.
#'   Federal Highway Administration, Washington, DC. (A worked example of
#'   the method with HSM equations 4-18 to 4-23; its alpha uses the
#'   threshold proportion where equation 4-21 uses the mean proportion.)
#'
#'   Midwest Research Institute (2002). *White Paper for Module 1: Network
#'   Screening*. Federal Highway Administration, U.S. Department of
#'   Transportation, Washington, DC. As cited in the Highway Safety Manual
#'   (2010), chapter 4, reference 6, p. 4-84 (not read here).
#' @seealso [crtrt()], [ebsafe()], [ebshr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(21, 2, 5, 2, 1, 2, 0, 12, 3, 9)
#' n <- c(35, 23, 34, 17, 17, 13, 11, 30, 20, 25)
#' pexcs(x, n, lim = 0.6)
#' @export
pexcs <- function(x, n, grp = NULL, pstar = NULL, lim = 0.9, site = NULL) {
  fn <- "pexcs"
  x <- as.vector(.cknum(x, "x", fn, scalar = FALSE, min = 0, whole = TRUE))
  m <- length(x)
  n <- as.vector(.cknum(n, "n", fn, scalar = FALSE, min = 0, whole = TRUE))
  if (length(n) != m) {
    .ckstop(fn, "`n` must have one value per value of `x`, %d", m)
  }
  if (any(n < x)) .ckstop(fn, "`n` must be at least `x` at every site")
  .cknum(lim, "lim", fn, min = 0, max = 1)
  g <- if (is.null(grp)) {
    rep("all", m)
  } else {
    l <- .eblab(grp, "grp", fn, m)
    l$lev[l$code]
  }
  s <- if (is.null(site)) {
    as.character(seq_len(m))
  } else {
    l <- .eblab(site, "site", fn, m)
    l$lev[l$code]
  }
  lev <- sort(unique(g), method = "radix")
  ps <- .pxstar(pstar, lev, fn)
  pop <- do.call(rbind, lapply(lev, function(u) {
    .pxpop(x[g == u], n[g == u], ps[[u]], u, fn)
  }))
  j <- match(g, pop$grp)
  .pexcs2(x, n, pstar, lim, m, g, s, pop, j)
}

#' @export
print.pexcs <- function(x, ...) {
  cat("pexcs: probability of a crash type above its threshold,",
      nrow(x$tab), "sites\n")
  t <- x$tab[order(x$tab$rank), ]
  print(format(t, digits = 3), row.names = FALSE)
  invisible(x)
}

#' @export
plot.pexcs <- function(x, ...) {
  .pck(x, "pexcs", "tab")
  t <- x$tab[!is.na(x$tab$prob), ]
  t <- t[order(t$prob), ]
  op <- graphics::par(mar = c(4, 6, 2, 1))
  on.exit(graphics::par(op), add = TRUE)
  graphics::barplot(t$prob, names.arg = t$site, horiz = TRUE, las = 1,
                    xlim = c(0, 1), xlab = "P(true proportion > threshold)",
                    col = ifelse(t$prob >= x$lim, "grey30", "grey80"), ...)
  graphics::abline(v = x$lim, lty = 2)
  invisible(x)
}

#' pexcs() from here on, split off to keep it short.
#' @noRd
.pexcs2 <- function(x, n, pstar, lim, m, g, s, pop, j) {
  a <- pop$alpha[j]
  b <- pop$beta[j]
  pt <- pop$pstar[j]
  ok <- x >= 2
  pr <- ifelse(ok, stats::pbeta(pt, a + x, b + n - x, lower.tail = FALSE),
               NA_real_)
  p <- ifelse(n > 0, x / n, NA_real_)
  ex <- ifelse(ok & pr >= lim, p - pt, NA_real_)
  o <- order(-ifelse(is.na(pr), -Inf, pr), -ifelse(is.na(ex), -Inf, ex))
  rk <- integer(m)
  rk[o] <- seq_len(m)
  rk[is.na(pr)] <- NA_integer_
  tab <- data.frame(site = s, grp = g, x = x, n = n, p = p, pstar = pt,
                    alpha = a, beta = b, prob = pr, excess = ex, rank = rk,
                    stringsAsFactors = FALSE)
  structure(list(tab = tab, pop = pop, lim = lim), class = "pexcs")
}

#' The threshold of each population: NULL, one number, or named numbers.
#' @noRd
.pxstar <- function(pstar, lev, fn) {
  r <- stats::setNames(vector("list", length(lev)), lev)
  if (is.null(pstar)) return(r)
  v <- .cknum(pstar, "pstar", fn, scalar = FALSE, min = 0, max = 1)
  if (any(v <= 0 | v >= 1)) .ckstop(fn, "`pstar` must be in (0, 1)")
  if (length(v) == 1L && is.null(names(pstar))) {
    for (u in lev) r[[u]] <- v
    return(r)
  }
  if (is.null(names(pstar)) || !all(lev %in% names(pstar))) {
    .ckstop(fn, "`pstar` must be one number or one per population, named")
  }
  for (u in lev) r[[u]] <- as.numeric(v)[match(u, names(pstar))]
  r
}

#' One population's beta prior (HSM eq. 4-19 to 4-23).
#' @noRd
.pxpop <- function(x, n, ps, u, fn) {
  if (sum(n) == 0) .ckstop(fn, "population %s has no crashes", u)
  if (is.null(ps)) ps <- sum(x) / sum(n)
  k <- x >= 2
  m <- sum(k)
  if (m < 2L) {
    .ckstop(fn, "population %s needs two sites with 2 or more target crashes",
            u)
  }
  xx <- x[k]
  nn <- n[k]
  p <- xx / nn
  s2 <- (sum((xx^2 - xx) / (nn^2 - nn)) - sum(p)^2 / m) / (m - 1)
  pb <- mean(p)
  a <- (pb^2 - pb^3 - s2 * pb) / s2
  b <- a / pb - a
  if (anyNA(c(s2, a, b)) || min(s2, a, b) <= 0) {
    .ckstop(fn, paste("population %s: the proportions vary less than",
                      "binomial sampling allows; no beta prior (s2 = %g)"),
            u, s2)
  }
  data.frame(grp = u, pstar = ps, m = m, s2 = s2, pbar = pb, alpha = a,
             beta = b, stringsAsFactors = FALSE)
}
