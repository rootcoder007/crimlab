# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Predictive method: SPF times crash modification factors and calibration
#'
#' The predicted average crash frequency of road sites from a safety
#' performance function (SPF) for base conditions, the crash modification
#' factors (CMFs) of the site's departures from those conditions and a
#' local calibration factor, as in Part C of the Highway Safety Manual;
#' with observed collisions also the site-specific empirical Bayes
#' expected frequency and the calibration factor of a calibration sample.
#'
#' @section Notation and estimator:
#' Sites \eqn{i}: \eqn{N_{\mathrm{spf},i}} (`nspf`, base-condition
#' prediction for the period), CMFs \eqn{\mathrm{CMF}_{1i}, \dots,
#' \mathrm{CMF}_{yi}} (`cmf`: one value per site, a vector of factors
#' common to all sites when there is one site, or a matrix with a row per
#' site), calibration factor \eqn{C} (`cal`). HSM eq. C-1 / 10-1:
#' \deqn{N_{\mathrm{pred},i} = N_{\mathrm{spf},i} \Big(\prod_{l}
#'   \mathrm{CMF}_{li}\Big) C.}{Npred = Nspf prod(CMF) C.}
#' With observed collisions \eqn{X_i} of the same period and the SPF's
#' overdispersion \eqn{k_i} (eq. A-4, A-5):
#' \deqn{w_i = \frac{1}{1 + k_i N_{\mathrm{pred},i}},\quad
#'   N_{\mathrm{exp},i} = w_i N_{\mathrm{pred},i} + (1 - w_i) X_i,\quad
#'   \mathrm{Var} = (1 - w_i) N_{\mathrm{exp},i},}{w = 1 / (1 + k Npred),
#'   Nexp = w Npred + (1 - w) X, Var = (1 - w) Nexp,}
#' the variance being that of the gamma posterior (HSM eq. C-9 form, as in
#' [ebsafe()]). The calibration factor of the sites as a calibration
#' sample is (eq. A-1, computed with \eqn{C = 1})
#' \deqn{\hat C = \sum_i X_i \Big/ \sum_i N_{\mathrm{spf},i}\prod_l
#'   \mathrm{CMF}_{li}.}{Chat = sum(X) / sum(Nspf prod(CMF)).}
#'
#' @section Assumptions and limits:
#' The SPF, its \eqn{k} and the CMFs fit the site type; CMFs act
#' multiplicatively and independently (the HSM's assumption); the
#' observed and predicted counts cover the same years. The SPF itself is
#' not evaluated here (its coefficients are data of the manual: compute
#' `nspf` from them, or fit one with [nbreg()]); \eqn{k} per unit length
#' must be divided by the length before the call. The project-level EB
#' method (HSM A.2.5) is not done.
#'
#' Reproduces Highway Safety Manual (2010) section 10.12.1 sample problem
#' 1 (rural two-lane tangent, 1.5 mi, 10,000 veh/day: \eqn{N_{\mathrm{spf}}}
#' 4.008, CMFs 1.17, 1.09, 1.01, 1.07, \eqn{C = 1.10}: 6.1 crashes a year).
#'
#' @param nspf The SPF prediction of each site: positive numbers.
#' @param cmf `NULL` (all 1), the combined CMF of each site, or a matrix
#'   of CMFs with a row per site (with one site: a vector of its CMFs).
#' @param cal The calibration factor: positive.
#' @param obs `NULL`, or the observed collisions of each site.
#' @param k `NULL`, or the overdispersion (one, or one per site) for the
#'   EB estimate.
#' @return A list of class `spfprd`: `tab` with one row per site
#'   (`nspf`, `cmf`, `npred`, and with `obs`: `obs`, and with `k`: `w`,
#'   `nexp`, `var`); `cal`; `chat` (with `obs`).
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 2, Part C
#'   introduction (equation C-1), chapter 10 (equation 10-1, sample
#'   problem 10.12.1, pp. 10-35 to 10-38) and Part C appendix A (equations
#'   A-1, A-4, A-5). AASHTO, Washington, DC. ISBN 978-1-56051-477-0.
#'
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#' @seealso [ebsafe()], [nbreg()], [cgba()], [curepl()].
#' @examples
#' n0 <- 10000 * 1.5 * 365 * 1e-6 * exp(-0.312)
#' spfprd(n0, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.10)
#' spfprd(c(2.1, 3.4, 0.8), cmf = c(1, 1.2, 0.9), obs = c(4, 2, 1), k = 0.24)
#' @export
spfprd <- function(nspf, cmf = NULL, cal = 1, obs = NULL, k = NULL) {
  fn <- "spfprd"
  n0 <- as.vector(.cknum(nspf, "nspf", fn, scalar = FALSE, positive = TRUE))
  m <- length(n0)
  cf <- if (is.null(cmf)) rep(1, m) else {
    v <- .cknum(cmf, "cmf", fn, scalar = FALSE, positive = TRUE)
    if (is.matrix(v)) {
      if (nrow(v) != m) .ckstop(fn, "`cmf` must have a row per site, %d", m)
      apply(v, 1, prod)
    } else if (m == 1L) {
      prod(v)
    } else {
      if (length(v) != m) {
        .ckstop(fn, "`cmf` must have one value per site, %d, or be a matrix",
                m)
      }
      as.vector(v)
    }
  }
  .cknum(cal, "cal", fn, positive = TRUE)
  np <- n0 * cf * cal
  tab <- data.frame(nspf = n0, cmf = cf, npred = np)
  r <- list(cal = cal)
  if (!is.null(obs)) {
    x <- as.vector(.cknum(obs, "obs", fn, scalar = FALSE, min = 0))
    if (length(x) != m) .ckstop(fn, "`obs` must have one value per site, %d", m)
    tab$obs <- x
    r$chat <- sum(x) / sum(n0 * cf)
    if (!is.null(k)) {
      kk <- as.vector(.cknum(k, "k", fn, scalar = FALSE, min = 0))
      if (!length(kk) %in% c(1L, m)) {
        .ckstop(fn, "`k` must be one number or one per site, %d", m)
      }
      w <- 1 / (1 + kk * np)
      tab$w <- w
      tab$nexp <- w * np + (1 - w) * x
      tab$var <- (1 - w) * tab$nexp
    }
  } else if (!is.null(k)) {
    .ckstop(fn, "`k` needs `obs`")
  }
  structure(c(list(tab = tab), r), class = "spfprd")
}

#' @export
print.spfprd <- function(x, ...) {
  cat("spfprd: predicted crashes of", nrow(x$tab), "sites, C =",
      format(x$cal), "\n")
  print(format(x$tab, digits = 4), row.names = FALSE)
  if (!is.null(x$chat)) {
    cat("calibration factor of these sites:", format(x$chat, digits = 4),
        "\n")
  }
  invisible(x)
}
