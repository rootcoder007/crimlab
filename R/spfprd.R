# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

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
#' Sites \eqn{i}: \eqn{N_{\mathrm{spf},i}}{N_(spf,i)} (`nspf`, base-condition
#' prediction for the period), CMFs \eqn{\mathrm{CMF}_{1i}, \dots,
#' \mathrm{CMF}_{yi}}{CMF_1i, ..., CMF_yi} (`cmf`: one value per site, a vector
#' of factors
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
#' must be divided by the length before the call. No variance is given
#' for the project-level estimate (the HSM gives none).
#'
#' @section Project-level EB:
#' With `proj = TRUE`, `obs` is the observed total of the project (its
#' sites' crashes not assigned to sites) and the HSM Part C appendix
#' A.2.5 combination is computed (eq. A-8 to A-14), with \eqn{N_p =
#' \sum_i N_{\mathrm{pred},i}}{N_p = sum_i N_(pred,i)}:
#' \deqn{N_{w0} = \sum_i k_iN_{\mathrm{pred},i}^2,\quad N_{w1} = \sum_i
#'   \sqrt{k_iN_{\mathrm{pred},i}},\quad w_0 = \frac{1}{1 + N_{w0}/N_p},
#'   \quad w_1 = \frac{1}{1 + N_{w1}/N_p},}{Nw0 = sum k Npred^2, Nw1 =
#'   sum sqrt(k Npred), w0 = 1 / (1 + Nw0 / Np), w1 = 1 / (1 + Nw1 / Np),}
#' \deqn{N_0 = w_0N_p + (1 - w_0)X,\quad N_1 = w_1N_p + (1 - w_1)X,\quad
#'   N_{\mathrm{exp}} = (N_0 + N_1)/2,}{N0 = w0 Np + (1 - w0) X, N1 = w1 Np
#'   + (1 - w1) X, Nexp = (N0 + N1) / 2,}
#' \eqn{w_0} treating the sites' crash frequencies as independent,
#' \eqn{w_1} as perfectly correlated, and the estimate the mean of the
#' two. A severity share of \eqn{N_{\mathrm{exp}}}{N_exp} is
#' \eqn{N_{\mathrm{exp}}}{N_exp} times that severity's share of \eqn{N_p}
#' (worksheet SP6B): multiply `proj$nexp` by it.
#'
#'
#' Reproduces Highway Safety Manual (2010) section 10.12.1 sample problem
#' 1 (rural two-lane tangent, 1.5 mi, 10,000 veh/day:
#' \eqn{N_{\mathrm{spf}}}{N_spf}
#' 4.008, CMFs 1.17, 1.09, 1.01, 1.07, \eqn{C = 1.10}: 6.1 crashes a year).
#' Reproduces sample problem 6 of chapter 10 (project-level EB, worksheet
#' SP6A, pp. 10-63 to 10-65: \eqn{N_p} 9.466, 15 observed, \eqn{w_0}
#' 0.463, \eqn{N_0} 12.438, \eqn{w_1} 0.739, \eqn{N_1} 10.910, 11.674).
#'
#' @param nspf The SPF prediction of each site: positive numbers.
#' @param cmf `NULL` (all 1), the combined CMF of each site, or a matrix
#'   of CMFs with a row per site (with one site: a vector of its CMFs).
#' @param cal The calibration factor: positive (default 1).
#' @param obs `NULL` (the default: no EB estimate and no `chat`), or the
#'   observed collisions of each site.
#' @param k `NULL` (the default: no EB estimate), or the overdispersion
#'   (one, or one per site) for the EB estimate.
#' @param proj `TRUE` for the project-level EB method: `obs` is then the
#'   project's observed total (one number) and `k` is needed (default `FALSE`).
#' @return A list of class `spfprd`: `tab` with one row per site
#'   (`nspf`, `cmf`, `npred`, and with `obs`: `obs`, and with `k`: `w`,
#'   `nexp`, `var`; with `proj`: `k`, `nw0`, `nw1`); `cal`; `chat` (with
#'   `obs`); with `proj`, `proj`: one row of `npred`, `obs`, `nw0`, `nw1`,
#'   `w0`, `n0`, `w1`, `n1`, `nexp`.
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 2, Part C
#'   introduction (equation C-1), chapter 10 (equation 10-1, sample
#'   problem 10.12.1, pp. 10-35 to 10-38; sample problem 6, pp. 10-63 to
#'   10-65) and Part C appendix A (equations A-1, A-4, A-5, A-8 to A-14).
#'   AASHTO, Washington, DC. ISBN 978-1-56051-477-0.
#'
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#' @seealso [ebsafe()], [nbreg()], [cgba()], [curepl()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' n0 <- 10000 * 1.5 * 365 * 1e-6 * exp(-0.312)
#' spfprd(n0, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.10)
#' spfprd(c(2.1, 3.4, 0.8), cmf = c(1, 1.2, 0.9), obs = c(4, 2, 1), k = 0.24)
#' @export
spfprd <- function(nspf, cmf = NULL, cal = 1, obs = NULL, k = NULL,
                   proj = FALSE) {
  fn <- "spfprd"
  n0 <- as.vector(.cknum(nspf, "nspf", fn, scalar = FALSE, positive = TRUE))
  m <- length(n0)
  cf <- if (is.null(cmf)) {
    rep(1, m)
  } else {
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
  if (!is.logical(proj) || length(proj) != 1L || is.na(proj)) {
    .ckstop(fn, "`proj` must be TRUE or FALSE")
  }
  if (proj) return(.spproj(tab, r, n0, cf, np, obs, k, fn))
  .spfprd2(obs, k, fn, n0, m, cf, np, tab, r)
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

#' The project-level EB method (HSM Part C, A.2.5, eq. A-8 to A-14), by
#' the kernel spfeb (src/rsfk.cpp).
#' @noRd
.spproj <- function(tab, r, n0, cf, np, obs, k, fn) {
  m <- length(np)
  if (is.null(obs) || is.null(k)) .ckstop(fn, "`proj` needs `obs` and `k`")
  x <- .cknum(obs, "obs", fn, min = 0)
  kk <- as.vector(.cknum(k, "k", fn, scalar = FALSE, min = 0))
  if (!length(kk) %in% c(1L, m)) {
    .ckstop(fn, "`k` must be one number or one per site, %d", m)
  }
  e <- .Call(C_clab_r_svk, "spfeb", list(np = np, nb = n0 * cf, x = x,
                                         k = kk, pj = TRUE))
  tab$k <- e$k
  tab$nw0 <- e$nw0
  tab$nw1 <- e$nw1
  r$chat <- e$chat
  p <- as.list(e$proj)
  names(p) <- c("npred", "obs", "nw0", "nw1", "w0", "n0", "w1", "n1", "nexp")
  r$proj <- as.data.frame(p)
  structure(c(list(tab = tab), r), class = "spfprd")
}

#' spfprd() from here on, split off to keep it short.
#' @noRd
.spfprd2 <- function(obs, k, fn, n0, m, cf, np, tab, r) {
  if (!is.null(obs)) {
    x <- as.vector(.cknum(obs, "obs", fn, scalar = FALSE, min = 0))
    if (length(x) != m) .ckstop(fn, "`obs` must have one value per site, %d", m)
    tab$obs <- x
    kk <- NULL
    if (!is.null(k)) {
      kk <- as.vector(.cknum(k, "k", fn, scalar = FALSE, min = 0))
      if (!length(kk) %in% c(1L, m)) {
        .ckstop(fn, "`k` must be one number or one per site, %d", m)
      }
    }
    e <- .Call(C_clab_r_svk, "spfeb", list(np = np, nb = n0 * cf, x = x,
                                           k = kk, pj = FALSE))
    r$chat <- e$chat
    if (!is.null(kk)) {
      tab$w <- e$w
      tab$nexp <- e$nexp
      tab$var <- e$var
    }
  } else if (!is.null(k)) {
    .ckstop(fn, "`k` needs `obs`")
  }
  structure(c(list(tab = tab), r), class = "spfprd")
}
