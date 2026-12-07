# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Empirical Bayes safety: expected collisions and before-after effects
#'
#' The expected number of collisions at each site, the observed count
#' pulled toward what a safety performance function predicts for sites of
#' its kind (the empirical Bayes estimate that corrects regression to the
#' mean), with its variance, the final-year estimate and the excess over
#' the prediction used to rank sites; and with a before and an after
#' period, the index of effectiveness of a treatment (a camera, an
#' enforcement campaign, a redesign) over the treated sites.
#'
#' @section Expected collisions:
#' Site \eqn{i}, years \eqn{t = 1, \dots, Y}{t = 1, ..., Y}, observed
#' \eqn{X_{it}},
#' predicted \eqn{P_{it}} (from a safety performance function, SPF, with
#' overdispersion parameter \eqn{k} of its negative binomial model: \eqn{
#' \mathrm{Var} = \mu + k\mu^2}{Var = mu + k mu^2}). With \eqn{P_i =
#' \sum_t P_{it}}{P_i = sum_t P_it} and \eqn{X_i = \sum_t X_{it}}{X_i = sum_t
#' X_it},
#' \deqn{w_i = \frac{1}{1 + k P_i}, \qquad N_i = w_i P_i + (1 - w_i) X_i,
#'   \qquad \mathrm{Var}(N_i) = (1 - w_i) N_i,}{w = 1 / (1 + k P), N = w P
#'   + (1 - w) X, Var(N) = (1 - w) N,}
#' the mean and variance of the gamma posterior of the site's mean over
#' the period (HSM equations C-8, C-9 and 4-26; Lord, Qin and Geedipally
#' 2021, section 7.4.1, equations 7.20 to 7.22). The final-year
#' estimate follows the HSM's yearly form
#' (equations 4-25 to 4-32): \eqn{C_t = P_{it}/P_{i1}}, \eqn{N_{i1} = w_i
#' P_{i1} + (1 - w_i) X_i / \sum_t C_t}{N_i1 = w_i P_i1 + (1 - w_i) X_i / sum_t
#' C_t}, \eqn{N_{iY} = N_{i1} C_Y}, with
#' \eqn{\mathrm{Var}(N_{iY}) = N_{iY} (1 - w_i) C_Y / \sum_t C_t}{Var =
#' N_Y (1 - w) C_Y / sum C}; note \eqn{N_{i1}\sum_t C_t = N_i}{N_i1 sum_t C_t =
#' N_i}. The excess
#' \eqn{N_i - P_i} ranks sites by how far they are above sites like them.
#'
#' @section Before-after evaluation:
#' Rows marked `after` belong to the after period. For each treated site
#' the EB estimate of the before period \eqn{N_{iB}} is carried to the
#' after period by the ratio of predictions \eqn{r_i = P_{iA} / P_{iB}}:
#' \eqn{\lambda_i = r_i N_{iB}}{lambda_i = r_i N_iB}, \eqn{\mathrm{Var}(
#' \lambda_i) = r_i^2 (1 - w_i) N_{iB} = \lambda_i r_i (1 - w_i)}{Var =
#' lambda r (1 - w)}, the collisions expected after had nothing been done;
#' \eqn{\pi = \sum_i X_{iA}}{pi = sum X_A} is what was observed. With
#' \eqn{\lambda = \sum_i \lambda_i}{lambda = sum_i lambda_i} and \eqn{V = \sum_i
#' \mathrm{Var}(\lambda_i)}{V = sum_i Var(lambda_i)},
#' \deqn{\hat\theta = \frac{\pi / \lambda}{1 + V/\lambda^2}, \qquad
#'   \mathrm{Var}(\hat\theta) = \frac{(\pi/\lambda)^2 (1/\pi +
#'   V/\lambda^2)}{(1 + V/\lambda^2)^2},}{theta = (pi / lambda) / (1 + V /
#'   lambda^2), Var(theta) = (pi / lambda)^2 (1 / pi + V / lambda^2) / (1 +
#'   V / lambda^2)^2,}
#' the index of effectiveness (an odds ratio; below 1: fewer collisions
#' than expected) and its variance with \eqn{\mathrm{Var}(\pi)}{Var(pi)}
#' estimated
#' by \eqn{\pi}{pi} (Poisson), as the Highway Safety Manual's EB before/after
#' procedure computes them (chapter 9 and appendix 9A: equations 9A.1-1 to
#' 9A.1-13; the variance carries the unadjusted ratio
#' \eqn{\pi/\lambda}{pi/lambda},
#' its \eqn{OR'}). `sd` is its square root, the interval \eqn{\hat\theta
#' \pm z\,\mathrm{SD}}{theta +- z SD} (normal approximation), and `chg`
#' is \eqn{100(1 - \hat\theta)}{100 (1 - theta)} per cent fewer collisions
#' (the manual's "safety effectiveness"). The manual's sample problem
#' (section 9.10, 13 passing-lane sites: \eqn{\hat\theta = 0.695}{theta_hat =
#' 0.695},
#' SE 0.138, 30.5 per cent) is reproduced in the tests.
#'
#' @section Algorithm:
#' For each site, over its before rows sorted by year: the sums
#' \eqn{P_i}{P_i} and \eqn{X_i}{X_i}, the weight \eqn{w_i}{w_i}, the
#' estimate \eqn{N_i}{N_i} and its variance, and the final-year estimate;
#' with `after`, the after sums, \eqn{r_i}{r_i}, \eqn{\lambda_i}{lambda_i}
#' and its variance. Then the sums over the sites, \eqn{\hat\theta}{theta}
#' and its variance. Closed forms.
#'
#' @section Assumptions:
#' The SPF is calibrated to sites like these (same type, region, years)
#' and its \eqn{k} is right; the predictions carry the effect of traffic
#' changes between periods; the treated sites were not chosen for a
#' reason the SPF does not see beyond their counts (which EB handles);
#' collisions are independent across sites. No comparison group is used
#' (a trend in reporting would be credited to the treatment).
#'
#' Errors: `obs` or `pred` not numbers from 0 (`pred` positive) of one
#' length; `k` not numbers from 0, one or one per row and constant within
#' a site; `site` not one label per row; `year` not numbers, or repeated
#' within a site and period; `after` not logical; a treated site without
#' before or after rows; no after collisions observed (\eqn{\pi = 0}{pi = 0});
#' `level` outside (0, 1).
#'
#' @param obs The observed collisions of each row (a site and year).
#' @param pred The collisions the SPF predicts for each row.
#' @param k The overdispersion parameter of the SPF: one number from 0,
#'   or one per row (constant within a site).
#' @param site `NULL` (each row a site), or the site of each row: labels.
#' @param year `NULL` (rows in time order within a site), or the year of
#'   each row.
#' @param after `NULL`, or `TRUE` for the rows of the after period. With
#'   `NULL`, the default, every row is in one period and no before-after
#'   evaluation is made.
#' @param level The level of the interval of \eqn{\theta}{theta}.
#'   Default `0.95`.
#' @return A list of class `ebsafe`: `tab`, a data frame with a row per
#'   site (`site`, `pred`, `obs`, `w`, `eb`, `var`, `last`, `vlast`,
#'   `excess`, of the before period when `after` is given, and then
#'   `pa`, `xa`, `lam`, `vlam`); with `after` also `theta`, `sd`, `lo`,
#'   `hi`, `chg`, `lam`, `vlam`, `pi`; `level`.
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Cambridge, MA.
#'   ISBN 978-0-12-816818-9 (chapter 7, section 7.4.1).
#'
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
#'   screening), section 4.4.2.11, and chapter 9 (safety effectiveness
#'   evaluation). AASHTO, Washington, DC. Chapter 4, equations 4-25 to
#'   4-32; Part C introduction, equations C-8 and C-9; Part C appendix,
#'   equations A-4 and A-5; chapter 9, section 9.10 and appendix 9A
#'   (equations 9A.1-1 to 9A.1-13).
#' @seealso [crtrt()] for screening by rates, [trfx()], [enfal()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(site = rep(c("a", "b", "c"), each = 6),
#'                 year = rep(2018:2023, 3),
#'                 obs = c(9, 11, 10, 4, 3, 5, 2, 3, 1, 2, 2, 3,
#'                         6, 5, 7, 4, 4, 3),
#'                 pred = c(rep(5, 6), rep(2, 6), rep(5, 6)))
#' ebsafe(d$obs, d$pred, k = 0.3, site = d$site, year = d$year,
#'        after = d$year >= 2021)
#' @export
ebsafe <- function(obs, pred, k, site = NULL, year = NULL, after = NULL,
                   level = 0.95) {
  fn <- "ebsafe"
  obs <- as.vector(.cknum(obs, "obs", fn, scalar = FALSE, min = 0))
  m <- length(obs)
  pred <- as.vector(.cknum(pred, "pred", fn, scalar = FALSE,
                           positive = TRUE))
  if (length(pred) != m) {
    .ckstop(fn, "`pred` must have one value per value of `obs`, %d", m)
  }
  k <- as.vector(.cknum(k, "k", fn, scalar = FALSE, min = 0))
  if (!length(k) %in% c(1L, m)) {
    .ckstop(fn, "`k` must be one number or one per row, %d", m)
  }
  k <- rep_len(k, m)
  .eblev(level, fn)
  s <- if (is.null(site)) {
    as.character(seq_len(m))
  } else {
    l <- .eblab(site, "site", fn, m)
    l$lev[l$code]
  }
  yr <- if (is.null(year)) seq_len(m) else
    as.vector(.cknum(year, "year", fn, scalar = FALSE))
  if (length(yr) != m) {
    .ckstop(fn, "`year` must have one value per row, %d", m)
  }
  af <- if (is.null(after)) rep(FALSE, m) else after
  if (!is.logical(af) || length(af) != m || anyNA(af)) {
    .ckstop(fn, "`after` must be TRUE or FALSE for each row, %d", m)
  }
  lev <- sort(unique(s), method = "radix")
  rows <- lapply(lev, function(u) {
    .ebs1(u, s, yr, af, obs, pred, k, fn, !is.null(after))
  })
  tab <- do.call(rbind, rows)
  r <- list(tab = tab)
  .ebsafe2(after, level, fn, tab, r)
}

#' @export
print.ebsafe <- function(x, ...) {
  cat("ebsafe: empirical Bayes estimates of", nrow(x[["tab"]]), "sites\n")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  if (!is.null(x[["theta"]])) {
    cat("index of effectiveness ", format(x$theta, digits = 4), " (",
        format(x$lo, digits = 4), " to ", format(x$hi, digits = 4), "), ",
        format(x$chg, digits = 3), "% change\n", sep = "")
  }
  invisible(x)
}

#' One site's row.
#' @noRd
.ebs1 <- function(u, s, yr, af, obs, pred, k, fn, ba) {
  i <- which(s == u)
  if (length(unique(k[i])) != 1L) {
    .ckstop(fn, "`k` must be the same on every row of site %s", u)
  }
  b <- i[!af[i]]
  a <- i[af[i]]
  if (!length(b) || (ba && !length(a))) {
    .ckstop(fn, "site %s needs rows %s", u,
            if (length(b)) "after" else "before")
  }
  b <- b[order(yr[b])]
  if (anyDuplicated(yr[b]) || anyDuplicated(yr[a])) {
    .ckstop(fn, "site %s has a year twice in one period", u)
  }
  kk <- k[i[1L]]
  p <- sum(pred[b])
  x <- sum(obs[b])
  w <- 1 / (1 + kk * p)
  eb <- w * p + (1 - w) * x
  cc <- pred[b] / pred[b[1L]]
  cy <- cc[length(cc)]
  last <- (w * pred[b[1L]] + (1 - w) * x / sum(cc)) * cy
  d <- data.frame(site = u, pred = p, obs = x, w = w, eb = eb,
                  var = (1 - w) * eb, last = last,
                  vlast = last * (1 - w) * cy / sum(cc), excess = eb - p,
                  stringsAsFactors = FALSE)
  if (ba) {
    pa <- sum(pred[a])
    rr <- pa / p
    d$pa <- pa
    d$xa <- sum(obs[a])
    d$lam <- rr * eb
    d$vlam <- rr * eb * rr * (1 - w)
  }
  d
}

#' ebsafe() from here on, split off to keep it short.
#' @noRd
.ebsafe2 <- function(after, level, fn, tab, r) {
  if (!is.null(after)) {
    lam <- sum(tab$lam)
    v <- sum(tab$vlam)
    p <- sum(tab$xa)
    if (p == 0) .ckstop(fn, "no collisions were observed after: no index")
    q <- 1 + v / lam^2
    th <- (p / lam) / q
    sd <- sqrt((p / lam)^2 * (1 / p + v / lam^2)) / q
    z <- stats::qnorm(1 - (1 - level) / 2)
    r <- c(r, list(theta = th, sd = sd, lo = th - z * sd, hi = th + z * sd,
                   chg = 100 * (1 - th), lam = lam, vlam = v, pi = p))
  }
  r$level <- level
  structure(r, class = "ebsafe")
}
