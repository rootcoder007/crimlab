# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Critical crash rate: network screening of sites against their population
#'
#' Flags the road sections or intersections whose observed collision rate
#' is above the rate that chance alone would rarely reach given their
#' exposure, the critical rate method of network screening (Highway
#' Safety Manual, chapter 4): a first list of sites for a closer look and,
#' for police, for traffic enforcement.
#'
#' @section Method:
#' Sites \eqn{i} in a reference population (sites of one type: signalised
#' intersections, two-lane rural segments), collisions \eqn{n_i} and
#' exposure \eqn{M_i} (million entering vehicles, or million
#' vehicle-kilometres, from [trfx()]). The observed rate is \eqn{R_i =
#' n_i / M_i}, the population's average rate
#' \deqn{R_a = \frac{\sum_i M_i R_i}{\sum_i M_i} = \frac{\sum_i n_i}{\sum_i
#'   M_i}}{R_a = sum(M R) / sum(M) = sum(n) / sum(M)}
#' (the HSM weights by entering vehicles per day, which is the same when
#' all sites cover the same years), and the critical rate
#' \deqn{R_{c,i} = R_a + P \sqrt{R_a / M_i} + \frac{1}{2 M_i},}{R_c = R_a +
#'   P sqrt(R_a / M) + 1 / (2 M),}
#' with \eqn{P} the one-sided standard normal quantile of the confidence
#' level (`level`: \eqn{P} = 1.036, 1.282, 1.645, 2.326 and 2.576 at 85,
#' 90, 95, 99 and 99.5 per cent, the values of HSM exhibit 4-46 from the
#' PIARC Road Safety Manual, 2003, are `qnorm(level)` rounded); a site
#' with \eqn{R_i > R_{c,i}} is flagged. The term \eqn{P\sqrt{R_a/M_i}}{P
#' sqrt(R_a / M)} is the normal approximation to a Poisson count of mean
#' \eqn{R_a M_i}, and \eqn{1/(2M_i)} its continuity correction. Worked
#' case of the HSM: \eqn{R_a = 1.03}, MEV = 24.1 at 95 per cent, for which
#' the HSM prints \eqn{R_c = 1.40} (p. 4-39); the formula gives 1.391, the
#' printed value carrying the rounding of its intermediate steps. The
#' default level, 0.95, is the one the HSM's worked case uses; `p` gives
#' \eqn{P} directly.
#'
#' @section Assumptions:
#' Collisions at each site are Poisson with mean proportional to exposure
#' at the population's rate; the flag is a screening rule, not a test with
#' a stated error rate over many sites (no multiplicity correction), and
#' regression to the mean makes sites flagged on a high year look better
#' afterwards whatever is done: confirm with [ebsafe()].
#'
#' The critical rate is an upper control limit: \eqn{R_{c,i} > R_a} needs
#' \eqn{P \ge 0}{P >= 0}, so `level` must be above 0.5 (usual values 0.90, 0.95
#' and 0.99, with \eqn{P} = 1.282, 1.645 and 2.326).
#'
#' Errors: `n` or `expo` not numbers from 0 (`expo` positive), of
#' different lengths; `grp` not one label per site; `level` outside
#' (0.5, 1); `p` not positive; a population without exposure.
#'
#' @param n The collisions of each site: numbers from 0.
#' @param expo The exposure of each site (MEV or MVKM): positive numbers.
#' @param grp `NULL` (one population), or the reference population of each
#'   site: labels.
#' @param level The one-sided confidence level of \eqn{P}. Default `0.95`.
#' @param p `NULL`, or \eqn{P} itself: one positive number (then `level`
#'   is not used).
#' @return A data frame of class `crtrt` with a row per site: `grp`, `n`,
#'   `expo`, `rate`, `ra`, `rc`, `flag`, `ratio` (`rate / rc`) and `rel`
#'   (`rate / ra`: the crash rate method of Lord, Qin and Geedipally (2021,
#'   section 8.2.2) flags sites above twice the reference rate, `rel > 2`).
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Cambridge, MA.
#'   ISBN 978-0-12-816818-9 (sections 8.2.2 and 8.2.3, equations 8.1 to
#'   8.3, exercise 8.3).
#'
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
#'   screening), section 4.4.2.5. AASHTO, Washington, DC. Chapter 4,
#'   equations 4-10 and 4-11 and exhibit 4-46, sample problem pp. 4-36 to 4-39.
#' @seealso [trfx()] for exposures, [ebsafe()] for expected crashes with
#'   regression to the mean, [enfal()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' crtrt(n = c(34, 12, 5, 20), expo = c(24.1, 10.9, 8.5, 21.3))
#' @export
crtrt <- function(n, expo, grp = NULL, level = 0.95, p = NULL) {
  fn <- "crtrt"
  n <- as.vector(.cknum(n, "n", fn, scalar = FALSE, min = 0))
  expo <- as.vector(.cknum(expo, "expo", fn, scalar = FALSE,
                           positive = TRUE))
  if (length(expo) != length(n)) {
    .ckstop(fn, "`expo` must have one value per value of `n`, %d", length(n))
  }
  .eblev(level, fn)
  if (level <= 0.5) {
    .ckstop(fn, paste("`level` must be above 0.5: the critical rate is an",
                      "upper limit above the average rate"))
  }
  pp <- if (is.null(p)) stats::qnorm(level) else
    .cknum(p, "p", fn, positive = TRUE)
  g <- if (is.null(grp)) rep("all", length(n)) else
    .eblab(grp, "grp", fn, length(n))$lev[.eblab(grp, "grp", fn,
                                                  length(n))$code]
  # the group rates and critical rates (src/bcrtrt.cpp)
  gc <- match(g, unique(g))
  k <- .Call(C_clab_r_crtrt, as.double(n), as.double(expo), gc, max(gc), pp)
  ra <- k$ra
  rc <- k$rc
  r <- n / expo
  d <- data.frame(grp = g, n = n, expo = expo, rate = r, ra = ra, rc = rc,
             flag = r > rc, ratio = r / rc, rel = r / ra,
                  stringsAsFactors = FALSE)
  class(d) <- c("crtrt", "data.frame")
  d
}
