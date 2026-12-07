#' Specific-source likelihood ratio of a normal measurement
#'
#' The weight of a trace measurement (a fingerprint feature vector, a glass
#' refractive index, an elemental profile) for "the trace comes from this
#' known source" against "it comes from another source of the population",
#' when the known source is measured by control replicates and sources and
#' measurements are normal. Unlike the common-source ratio of [tlvlr()],
#' the known source is fixed, not a random member of the population.
#'
#' @section Setting and notation:
#' A trace measurement \eqn{e_u}{e_u}, a vector of \eqn{p} features, and
#' \eqn{m} control measurements \eqn{e_{s1}, \dots, e_{sm}}{e_s1, ...,
#' e_sm} of the known source, with mean \eqn{\bar e_s}{ebar_s}. The model is
#' that of equation 13.2 of Neumann, Hendricks and Ausdemore (2020): under
#' \eqn{H_0}{H0} (the known source left the trace) \eqn{e_u = \mu_d + u}{e_u
#' = mu_d + u} and \eqn{e_{sj} = \mu_d + s_j}{e_sj = mu_d + s_j}; under
#' \eqn{H_1}{H1} (another source did) \eqn{e_u = \mu + d + u}{e_u = mu + d
#' + u}, with \eqn{d \sim N(0, C)}{d ~ N(0, C)} the between-source
#' variation, \eqn{u \sim N(0, U)}{u ~ N(0, U)} the variation of a trace,
#' \eqn{s_j \sim N(0, S)}{s_j ~ N(0, S)} that of a control measurement, all
#' independent; \eqn{\mu}{mu}, \eqn{C}, \eqn{U} and \eqn{S} are known
#' (estimated from background data, by [tlvc()] for example) and
#' \eqn{\mu_d}{mu_d}, the known source's mean, is not.
#'
#' @section Estimator:
#' Equation 13.4 there, \eqn{\mathrm{LR} = f(e_u \mid H_0) / f(e_u \mid
#' H_1)}{LR = f(e_u | H0) / f(e_u | H1)} (the controls have the same
#' density under both and cancel). With a flat prior on \eqn{\mu_d}{mu_d},
#' its posterior given the controls is \eqn{N(\bar e_s, S/m)}{N(ebar_s, S /
#' m)}, so the predictive density of the trace under \eqn{H_0}{H0} is
#' normal and
#' \deqn{\mathrm{LR} = \frac{\phi_p(e_u;\ \bar e_s,\ U + S/m)}{\phi_p(e_u;\
#' \mu,\ C + U)},}{LR = phi_p(e_u; ebar_s, U + S / m) / phi_p(e_u; mu, C +
#' U),}
#' with \eqn{\phi_p(x; a, V) = (2\pi)^{-p/2} |V|^{-1/2} \exp\{-\tfrac12 (x -
#' a)^\top V^{-1} (x - a)\}}{phi_p(x; a, V) = (2 pi)^(-p/2) |V|^(-1/2)
#' exp(-(x - a)' V^-1 (x - a) / 2)}. As \eqn{m \to \infty}{m -> Inf} the
#' numerator tends to the density at a known \eqn{\mu_d}{mu_d}. The
#' integration over \eqn{\mu_d}{mu_d} is the derivation of this function,
#' not a formula printed in the handbook.
#'
#' @section Variance and intervals:
#' None: \eqn{\mu}{mu}, \eqn{C}, \eqn{U}, \eqn{S} are taken as known; their
#' estimation error is not carried.
#'
#' @section Algorithm:
#' Log densities by the Cholesky factor of each covariance (refused when
#' not positive definite); \eqn{O(p^3)}.
#'
#' @section Assumptions:
#' Normal measurements; the background parameters describe the relevant
#' population and the conditions of the trace; the control measurements
#' are independent replicates of the known source.
#'
#' @param eu The trace measurement: \eqn{p} finite numbers.
#' @param es The control measurements: a numeric vector (\eqn{p = 1}) or a
#'   matrix with one row per control and \eqn{p} columns.
#' @param mu The population mean: \eqn{p} numbers.
#' @param cb The between-source covariance \eqn{C}: a positive number
#'   (\eqn{p = 1}) or a \eqn{p \times p}{p x p} positive definite matrix.
#' @param cu The covariance \eqn{U} of a trace measurement, same form.
#' @param cs The covariance \eqn{S} of a control measurement, same form;
#'   by default `cu`.
#' @return A list: `lr`, `log10lr`; `ln0` and `ln1`, the natural log
#'   densities of the trace under the two propositions; `m`, the number of
#'   controls.
#'
#'   Errors: non-finite measurements; dimensions that disagree; a
#'   covariance that is not symmetric positive definite.
#' @references
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 13, section 13.3, equations 13.2 and 13.4. Chapman
#'   and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-13}
#' @seealso [tlvlr()] for the common-source ratio, [scrlr()] for scores.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' sslr(eu = 9.5, es = c(9.2, 8.8, 9.1), mu = 10, cb = 10, cu = 2, cs = 1)
#' @export
sslr <- function(eu, es, mu, cb, cu, cs = cu) {
  nm <- "sslr"
  eu <- .cknum(eu, "eu", nm, scalar = FALSE)
  p <- length(eu)
  es <- .cknum(es, "es", nm, scalar = FALSE)
  es <- if (is.null(dim(es))) {
    if (p != 1L) .ckstop(nm, "`es` must be a matrix with %d columns", p)
    matrix(es, ncol = 1L)
  } else {
    es
  }
  if (ncol(es) != p) .ckstop(nm, "`es` must have %d columns", p)
  mu <- .cknum(mu, "mu", nm, scalar = FALSE)
  if (length(mu) != p) {
    .ckstop(nm, "`mu` must have one value per feature, %d", p)
  }
  v <- list(cb = cb, cu = cu, cs = cs)
  for (k in names(v)) v[[k]] <- .sscov(v[[k]], k, p, nm)
  m <- nrow(es)
  l0 <- .ssld(eu, colMeans(es), v[["cu"]] + v[["cs"]] / m, "cu + cs / m", nm)
  l1 <- .ssld(eu, mu, v[["cb"]] + v[["cu"]], "cb + cu", nm)
  list(lr = exp(l0 - l1), log10lr = (l0 - l1) / log(10), ln0 = l0, ln1 = l1,
       m = m)
}

#' A covariance argument as a p x p symmetric matrix.
#' @noRd
.sscov <- function(x, what, p, fn) {
  x <- .cknum(x, what, fn, scalar = FALSE)
  if (is.null(dim(x))) {
    if (p != 1L || length(x) != 1L) {
      .ckstop(fn, "`%s` must be a %d x %d matrix", what, p, p)
    }
    x <- matrix(x, 1L, 1L)
  }
  if (!identical(dim(x), c(p, p)) || max(abs(x - t(x))) > 1e-10 * max(abs(x))) {
    .ckstop(fn, "`%s` must be a symmetric %d x %d matrix", what, p, p)
  }
  x
}

#' The normal log density of x with mean a and covariance V.
#' @noRd
.ssld <- function(x, a, v, what, fn) {
  r <- tryCatch(chol(v), error = function(e) NULL)
  if (is.null(r) || any(diag(r) <= 0)) {
    .ckstop(fn, "`%s` must be positive definite", what)
  }
  z <- backsolve(r, x - a, transpose = TRUE)
  -0.5 * length(x) * log(2 * pi) - sum(log(diag(r))) - 0.5 * sum(z^2)
}
