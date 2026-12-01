#' GMM-UBM score for forensic voice comparison
#'
#' Trains a Gaussian mixture model with diagonal covariances on feature
#' vectors pooled from a sample of the relevant population (the universal
#' background model, UBM) by the EM algorithm, adapts its means to the
#' known speaker's feature vectors by maximum a posteriori (MAP) adaptation,
#' and scores the questioned recording by the mean over its feature vectors
#' of the log ratio of the two mixture densities (Morrison, Enzinger,
#' Ramos, Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.4; Reynolds,
#' Quatieri and Dunn 2000).
#'
#' @section Setting and notation:
#' Feature vectors in \eqn{\mathbb{R}^d}{R^d} (for example MFCCs after
#' mismatch compensation; their extraction is not done here): \eqn{x_1,
#' \dots, x_N}{x_1, ..., x_N} from the background sample (`bg`), \eqn{z_1,
#' \dots, z_M}{z_1, ..., z_M} from the known speaker (`kn`) and \eqn{y_1,
#' \dots, y_Q}{y_1, ..., y_Q} from the questioned recording (`q`). A
#' \eqn{G}{G}-component mixture with diagonal covariances has density
#' \deqn{p(x) = \sum_{g=1}^{G} w_g \prod_{j=1}^{d} \phi(x_j; \mu_{gj},
#' \sigma^2_{gj}), \quad \sum_g w_g = 1, \ w_g \ge 0}{p(x) = sum_g w_g prod_j
#' phi(x_j; mu_gj, sigma2_gj), sum_g w_g = 1, w_g >= 0}
#' (eq. 20.1), \eqn{\phi}{phi} the normal density.
#'
#' @section EM for the UBM:
#' Start: means from k-means of the background vectors into \eqn{G}{G}
#' clusters (`stats::kmeans`, one start, Hartigan-Wong, at most 50
#' iterations; the overall mean when \eqn{G = 1}{G = 1}) or the user's
#' `init`; every variance the variance (divisor \eqn{N}{N}) of its
#' dimension over all background vectors; weights \eqn{1/G}{1/G}. E step
#' (eq. 20.2):
#' \deqn{\gamma_{gi} = \frac{w_g p_g(x_i)}{\sum_h w_h p_h(x_i)},}{gamma_gi =
#' w_g p_g(x_i) / sum_h w_h p_h(x_i),}
#' computed on the log scale (log-sum-exp). M step (eq. 20.3-20.5), with
#' \eqn{n_g = \sum_i \gamma_{gi}}{n_g = sum_i gamma_gi}:
#' \deqn{\mu_g = \frac{1}{n_g} \sum_i \gamma_{gi} x_i, \quad
#' \sigma^2_{gj} = \frac{1}{n_g} \sum_i \gamma_{gi} (x_{ij} - \mu_{gj})^2,
#' \quad w_g = \frac{n_g}{N}.}{mu_g = (1 / n_g) sum_i gamma_gi x_i,
#' sigma2_gj = (1 / n_g) sum_i gamma_gi (x_ij - mu_gj)^2, w_g = n_g / N.}
#' (The handbook's eq. 20.4 omits the square.) Each variance is floored at
#' `vfl` times the overall variance of its dimension, so that a component
#' cannot collapse on a point; a component whose \eqn{n_g}{n_g} falls below
#' \eqn{10^{-10}}{1e-10} keeps its previous mean and variance. The mean
#' log-likelihood \eqn{\bar\ell = N^{-1} \sum_i \log p(x_i)}{lbar = (1 / N)
#' sum_i log p(x_i)} does not decrease from one iteration to the next
#' (without flooring); iterations stop when it changes by less than `tol`
#' times \eqn{\max(1, |\bar\ell|)}{max(1, |lbar|)} or after `maxit`
#' (`conv` is then `FALSE` and a warning is given). The likelihood has
#' local maxima: another `seed` may give another fit. Cost per iteration
#' \eqn{O(N G d)}{O(N G d)}.
#'
#' @section MAP adaptation and score:
#' With the UBM responsibilities \eqn{\gamma_{gm}}{gamma_gm} of the known
#' speaker's vectors and \eqn{n_g = \sum_m \gamma_{gm}}{n_g = sum_m
#' gamma_gm}, one adaptation step of the means only (eq. 20.6):
#' \deqn{\mu^{k}_{g} = \alpha_g \frac{\sum_m \gamma_{gm} z_m}{n_g} + (1 -
#' \alpha_g) \mu_g, \quad \alpha_g = \frac{n_g}{n_g + \tau},}{mu^k_g =
#' alpha_g (sum_m gamma_gm z_m) / n_g + (1 - alpha_g) mu_g, alpha_g = n_g /
#' (n_g + tau),}
#' \eqn{\tau}{tau} = `tau` (the relevance factor; 16 in Reynolds et al.); the
#' known-speaker model keeps the UBM weights and variances. The per-frame
#' log likelihood ratio and the score (eq. 20.7-20.8, natural logarithms):
#' \deqn{\lambda_i = \log \frac{p_k(y_i)}{p_{\mathrm{UBM}}(y_i)}, \quad S =
#' \frac{1}{Q} \sum_{i=1}^{Q} \lambda_i.}{lambda_i = log(p_k(y_i) /
#' p_UBM(y_i)), S = (1 / Q) sum_i lambda_i.}
#' \eqn{S}{S} is a score, not a calibrated likelihood ratio: frames are not
#' independent and the models are approximations; convert it with a
#' calibration model trained on same- and different-speaker scores (for
#' example [lrcal()]). Weight and variance adaptation, i-vectors and
#' PLDA are not provided.
#'
#' @section Assumptions:
#' The background sample represents the relevant population of speakers
#' under the recording conditions of the case; the feature vectors are
#' treated as independent draws (they are not: consecutive frames are
#' correlated), so \eqn{S}{S} is a score to be calibrated, not a
#' likelihood ratio. The diagonal covariance and the number of components
#' \eqn{G}{G} are modelling choices.
#'
#' @param bg Background feature vectors: a numeric matrix (or data frame),
#'   one row per vector, at least `g` distinct rows.
#' @param kn Known-speaker feature vectors: a numeric matrix with the
#'   columns of `bg`.
#' @param q Questioned-recording feature vectors: a numeric matrix with the
#'   columns of `bg`.
#' @param g \eqn{G}{G}, the number of components: a whole number at least
#'   1. Default `8`.
#' @param tau The relevance factor \eqn{\tau}{tau}: at least 0. Default `16`.
#' @param init `NULL` for k-means starting means, or a `g` by `ncol(bg)`
#'   matrix of starting means.
#' @param maxit Largest number of EM iterations: a whole number at least 1.
#'   Default `200`.
#' @param tol Relative tolerance on the mean log-likelihood: positive.
#'   Default `1e-08`.
#' @param vfl Variance floor as a share of each dimension's overall
#'   variance: at least 0 and below 1. Default `0.001`.
#' @param seed `NULL` (k-means draws from the caller's random stream), or a
#'   seed for the k-means start (the caller's random stream is restored).
#' @return A list: `score` (\eqn{S}{S}), `llr` (the \eqn{\lambda_i}{lambda_i}),
#'   `ubm` (a list of `w`, `mu` (g by d), `var` (g by d)), `mu` (the adapted
#'   means, g by d), `alpha`, `loglik` (\eqn{\bar\ell}{lbar} at the end),
#'   `iter` and `conv`.
#'
#'   Errors: non-numeric or missing values; matrices with different
#'   columns; fewer distinct background vectors than `g`; a dimension with
#'   no variation in `bg`; `init` of the wrong size.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.4. \doi{10.1201/9780367527709-20}
#'
#'   Reynolds, D. A., Quatieri, T. F. and Dunn, R. B. (2000). Speaker
#'   verification using adapted Gaussian mixture models. *Digital Signal
#'   Processing*, 10(1-3), 19-41. \doi{10.1006/dspr.1999.0361}
#'
#'   Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977). Maximum
#'   likelihood from incomplete data via the EM algorithm. *Journal of the
#'   Royal Statistical Society, Series B*, 39(1), 1-22.
#'   \doi{10.1111/j.2517-6161.1977.tb01600.x}
#' @seealso [lrcal()], [cllr()], [tlvlr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' bg <- rbind(matrix(rnorm(400, 0), 200), matrix(rnorm(400, 3), 200))
#' kn <- matrix(rnorm(60, 0.5), 30)
#' q <- matrix(rnorm(40, 0.5), 20)
#' gmmubm(bg, kn, q, g = 2, seed = 1)$score
#' @export
gmmubm <- function(bg, kn, q, g = 8, tau = 16, init = NULL, maxit = 200,
                   tol = 1e-8, vfl = 1e-3, seed = NULL) {
  fn <- "gmmubm"
  bg <- .gumat(bg, "bg", NULL, fn)
  kn <- .gumat(kn, "kn", ncol(bg), fn)
  q <- .gumat(q, "q", ncol(bg), fn)
  g <- .cknum(g, "g", fn, min = 1, whole = TRUE)
  tau <- .cknum(tau, "tau", fn, min = 0)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  vfl <- .cknum(vfl, "vfl", fn, min = 0, max = 1)
  if (vfl >= 1) .ckstop(fn, "`vfl` must be below 1")
  v0 <- apply(bg, 2L, stats::var) * (nrow(bg) - 1) / nrow(bg)
  if (!all(is.finite(v0)) || any(v0 <= 0)) {
    .ckstop(fn, "a column of `bg` has no variation")
  }
  if (nrow(unique(bg)) < g) {
    .ckstop(fn, "`bg` must have at least `g` (%d) distinct rows", g)
  }
  mu <- .guinit(bg, g, init, seed, fn)
  m <- .guem(bg, mu, v0, maxit, tol, vfl)
  if (!m$conv) {
    warning(sprintf("gmmubm: EM did not converge in %d iterations.", maxit),
            call. = FALSE)
  }
  ga <- exp(.gulp(kn, m$w, m$mu, m$var)$lr)
  ng <- colSums(ga)
  al <- ng / (ng + tau)
  em <- crossprod(ga, kn) / pmax(ng, .Machine$double.xmin)
  mk <- al * em + (1 - al) * m$mu
  llr <- .gulp(q, m$w, mk, m$var)$ll - .gulp(q, m$w, m$mu, m$var)$ll
  list(score = mean(llr), llr = llr,
       ubm = list(w = m$w, mu = m$mu, var = m$var), mu = mk, alpha = al,
       loglik = m$ll, iter = m$it, conv = m$conv)
}

#' A feature matrix: numeric, finite, the columns of bg.
#' @noRd
.gumat <- function(x, w, d, fn) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.numeric(x) && is.null(dim(x)) && identical(d, 1L)) {
    x <- matrix(x, ncol = 1L)
  }
  if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !all(is.finite(x))) {
    .ckstop(fn, "`%s` must be a numeric matrix of finite values", w)
  }
  if (!is.null(d) && ncol(x) != d) {
    .ckstop(fn, "`%s` must have the %d columns of `bg`", w, d)
  }
  unname(x)
}

#' Starting means: the user's, or k-means centres.
#' @noRd
.guinit <- function(bg, g, init, seed, fn) {
  if (!is.null(init)) {
    if (!is.matrix(init) || !is.numeric(init) || nrow(init) != g ||
          ncol(init) != ncol(bg) || !all(is.finite(init))) {
      .ckstop(fn, "`init` must be a %d by %d numeric matrix", g, ncol(bg))
    }
    return(unname(init))
  }
  if (g == 1L) {
    return(matrix(colMeans(bg), 1L))
  }
  km <- function() stats::kmeans(bg, g, iter.max = 50L)$centers
  if (!is.null(seed)) {
    seed <- .ckseed(seed, "seed", fn)
    return(unname(.clseed(seed, km())))
  }
  unname(km())
}

#' Log densities of the components (n by g, weights included), the log
#' mixture density ll and the log responsibilities lr.
#' @noRd
.gulp <- function(x, w, mu, v) {
  n <- nrow(x)
  lp <- vapply(seq_along(w), function(k) {
    z <- (x - rep(mu[k, ], each = n))^2 / rep(v[k, ], each = n)
    log(w[k]) - 0.5 * (rowSums(z) + sum(log(2 * pi * v[k, ])))
  }, numeric(n))
  lp <- matrix(lp, n)
  mx <- apply(lp, 1L, max)
  ll <- mx + log(rowSums(exp(lp - mx)))
  list(ll = ll, lr = lp - ll)
}

#' EM for a diagonal Gaussian mixture.
#' @noRd
.guem <- function(x, mu, v0, maxit, tol, vfl) {
  n <- nrow(x)
  g <- nrow(mu)
  w <- rep(1 / g, g)
  v <- matrix(v0, g, ncol(x), byrow = TRUE)
  fl <- vfl * v0
  old <- -Inf
  for (it in seq_len(maxit)) {
    e <- .gulp(x, w, mu, v)
    ll <- mean(e$ll)
    if (abs(ll - old) < tol * max(1, abs(ll))) {
      return(list(w = w, mu = mu, var = v, ll = ll, it = it - 1L,
                  conv = TRUE))
    }
    old <- ll
    ga <- exp(e$lr)
    ng <- colSums(ga)
    ok <- ng > 1e-10
    m1 <- crossprod(ga, x) / pmax(ng, 1e-300)
    for (k in which(ok)) {
      dk <- (x - rep(m1[k, ], each = n))^2
      v[k, ] <- pmax(colSums(ga[, k] * dk) / ng[k], fl)
    }
    mu[ok, ] <- m1[ok, ]
    w <- ng / n
  }
  ll <- mean(.gulp(x, w, mu, v)$ll)
  list(w = w, mu = mu, var = v, ll = ll, it = maxit,
       conv = abs(ll - old) < tol * max(1, abs(ll)))
}
