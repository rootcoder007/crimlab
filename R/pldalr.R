#' Two-covariance PLDA likelihood ratio for pairs of i-vectors
#'
#' The probabilistic linear discriminant analysis (PLDA) of Morrison,
#' Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.3,
#' eq. 20.10-20.17) in its two-covariance version: Gaussian within- and
#' between-speaker distributions estimated from a sample of the relevant
#' population, and for each pair of a questioned- and a known-speaker
#' vector the ratio of their joint density under a common speaker to the
#' product of their densities under different speakers. The output is
#' used as a score, to be calibrated ([scrlr()]), as the chapter says.
#'
#' @section Setting and notation:
#' Training vectors \eqn{x_i \in \mathbb{R}^p}{x_i in R^p} of \eqn{S}{S}
#' speakers (rows of `x`, speakers `spk`); speaker means \eqn{\hat
#' \mu_s}{muhat_s}; \eqn{\hat\mu_b = S^{-1} \sum_s \hat\mu_s}{muhat_b =
#' (1 / S) sum_s muhat_s}; \eqn{\hat\Sigma_w}{Sigmahat_w} the pooled
#' within-speaker covariance (divisor \eqn{n - S}{n - S});
#' \eqn{\hat\Sigma_b}{Sigmahat_b} the covariance of the speaker means
#' (divisor \eqn{S - 1}{S - 1}). For a pair \eqn{(v_q, v_k)}{(v_q, v_k)}
#' (eq. 20.17):
#' \deqn{\Lambda_{q,k} = \frac{f\left(\begin{bmatrix} v_q \\ v_k
#' \end{bmatrix} \,\middle|\, \begin{bmatrix} \hat\mu_b \\ \hat\mu_b
#' \end{bmatrix}, \begin{bmatrix} \hat\Sigma_w + \hat\Sigma_b &
#' \hat\Sigma_b \\ \hat\Sigma_b & \hat\Sigma_w + \hat\Sigma_b
#' \end{bmatrix}\right)}{f(v_q \mid \hat\mu_b, \hat\Sigma_w +
#' \hat\Sigma_b)\, f(v_k \mid \hat\mu_b, \hat\Sigma_w +
#' \hat\Sigma_b)},}{Lambda = f([v_q; v_k] | [mu_b; mu_b], [[S_w + S_b,
#' S_b], [S_b, S_w + S_b]]) / (f(v_q | mu_b, S_w + S_b) f(v_k | mu_b, S_w +
#' S_b)),}
#' \eqn{f}{f} the normal density; `llr` is \eqn{\log
#' \Lambda_{q,k}}{log Lambda} (natural logarithm). It is the integral over
#' a normal speaker mean of the two within-speaker densities (eq. 20.15)
#' in closed form.
#'
#' @section Algorithm:
#' Means and cross-products in one pass; the three log densities from
#' Cholesky factors of the \eqn{p \times p}{p x p} and \eqn{2p \times 2p}{2p
#' x 2p} covariances; \eqn{O(n p^2 + p^3 + m p^2)}{O(n p^2 + p^3 + m
#' p^2)} for \eqn{m}{m} pairs. Reproduces the chapter's univariate example
#' (\eqn{\hat\mu_b = 0}{mu_b = 0}, \eqn{\hat\sigma_w^2 = 0.25}{s2_w =
#' 0.25}, \eqn{\hat\sigma_b^2 = 1}{s2_b = 1}, \eqn{v_k = -1.5}{v_k =
#' -1.5}, \eqn{v_q = -1}{v_q = -1}: \eqn{\Lambda = 2.4}{Lambda = 2.4}).
#'
#' @section Assumptions and limits:
#' Normal within- and between-speaker distributions, one within-speaker
#' covariance for all speakers (including the questioned and known
#' ones), training speakers a sample of the relevant population, and the
#' training recordings in the conditions of the case. Estimating
#' \eqn{\Sigma_b}{Sigma_b} by the covariance of the sample speaker means
#' (as the chapter does) includes within-speaker noise of those means,
#' which overstates between-speaker variance when speakers have few
#' recordings. The standard and simplified PLDA variants (Sizov et al.
#' 2014), length normalisation and whitening are not provided. The value
#' is a score; a likelihood ratio for a court needs calibration and
#' validation ([scrlr()], [cllr()], [tipplt()]).
#'
#' @param vq,vk Questioned- and known-speaker vectors: numeric vectors of
#'   length \eqn{p}{p} (one pair) or matrices of one pair per row.
#' @param x Training vectors (a matrix, one row per recording), or `NULL`
#'   with `par`.
#' @param spk Speaker of each row of `x`.
#' @param par `NULL`, or a list of `mu` (length \eqn{p}{p}), `sw` and `sb`
#'   (\eqn{p \times p}{p x p}, or numbers when \eqn{p = 1}{p = 1}) to use
#'   instead of estimates.
#' @return An object of class `"pldalr"`: `llr` (natural log likelihood
#'   ratios), `lr`, `mu`, `sw`, `sb`, `vq`, `vk`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.5.3. Reproduces the example of eq.
#'   20.16. \doi{10.1201/9780367527709-20}
#'
#'   Prince, S. J. D. and Elder, J. H. (2007). Probabilistic linear
#'   discriminant analysis for inferences about identity. In *Proceedings
#'   of the IEEE 11th International Conference on Computer Vision*, 1-8.
#'   \doi{10.1109/ICCV.2007.4409052}
#' @seealso [ivtrn()], [cldfr()], [scrlr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the chapter's univariate example: likelihood ratio 2.4
#' pldalr(-1, -1.5, par = list(mu = 0, sw = 0.25, sb = 1))$lr
#' set.seed(1)
#' spk <- rep(1:20, each = 4)
#' x <- rnorm(20)[spk] + rnorm(80, sd = 0.5)
#' p <- pldalr(cbind(c(0.2, 2)), cbind(c(0.3, -1)), x = cbind(x),
#'             spk = spk)
#' p
#' plot(p)
#' @export
pldalr <- function(vq, vk, x = NULL, spk = NULL, par = NULL) {
  fn <- "pldalr"
  pr <- function(v, what) {
    if (!.islab(v) && !is.data.frame(v)) {
      .ckstop(fn, "`%s` must hold finite numbers", what)
    }
    v <- if (is.matrix(v) || is.data.frame(v)) as.matrix(v) else rbind(v)
    if (!is.numeric(v) || !all(is.finite(v))) {
      .ckstop(fn, "`%s` must hold finite numbers", what)
    }
    storage.mode(v) <- "double"
    unname(v)
  }
  vq <- pr(vq, "vq")
  vk <- pr(vk, "vk")
  p <- ncol(vq)
  if (!identical(dim(vq), dim(vk))) {
    .ckstop(fn, "`vq` and `vk` must have the same size")
  }
  if (is.null(par) == is.null(x)) .ckstop(fn, "give `x` and `spk`, or `par`")
  .pldalr2(vq, vk, x, spk, par, fn, pr, p)
}

#' @rdname pldalr
#' @param ... Ignored (print) or passed to [graphics::contour()] (plot).
#' @export
print.pldalr <- function(x, ...) {
  cat(sprintf("Two-covariance PLDA, %d dimension%s, %d pair%s\n",
              length(x$mu), if (length(x$mu) > 1) "s" else "",
              length(x$llr), if (length(x$llr) > 1) "s" else ""))
  print(data.frame(pair = seq_along(x$llr), llr = x$llr, lr = x$lr),
        row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname pldalr
#' @export
plot.pldalr <- function(x, ...) {
  .pck(x, "pldalr", "mu")
  m <- x$mu[1]
  t2 <- x$sw[1] + x$sb[1]
  s <- sqrt(t2)
  g <- seq(m - 3 * s, m + 3 * s, length.out = 81)
  num <- outer(g, g, function(a, b) {
    q <- ((a - m)^2 + (b - m)^2 - 2 * x$sb[1] / t2 * (a - m) * (b - m)) /
      (t2 * (1 - (x$sb[1] / t2)^2))
    exp(-q / 2) / (2 * pi * t2 * sqrt(1 - (x$sb[1] / t2)^2))
  })
  den <- outer(stats::dnorm(g, m, s), stats::dnorm(g, m, s))
  graphics::contour(g, g, num, xlab = "v_q (dimension 1)",
                    ylab = "v_k (dimension 1)", ...)
  graphics::contour(g, g, den, add = TRUE, lty = 2)
  graphics::points(x$vq[, 1], x$vk[, 1], pch = 19)
  invisible(x)
}

#' pldalr() from here on, split off to keep it short.
#' @noRd
.pldalr2 <- function(vq, vk, x, spk, par, fn, pr, p) {
  if (!is.null(x)) {
    x <- pr(x, "x")
    if (ncol(x) != p) .ckstop(fn, "`x` must have %d columns", p)
    if (!.islab(spk) || length(spk) != nrow(x) || anyNA(spk)) {
      .ckstop(fn, "`spk` must give the speaker of each row of `x`")
    }
    f <- factor(spk)
    if (nlevels(f) < 2L || nrow(x) <= nlevels(f)) {
      .ckstop(fn, "need at least two speakers and a speaker with two rows")
    }
    r <- .Call(C_clab_r_pldalr, x, as.integer(f) - 1L, nlevels(f), NULL,
               NULL, NULL, vq, vk)
  } else {
    pm <- function(v, d, what) {
      v <- .cknum(v, what, fn, scalar = FALSE)
      if (length(v) != prod(d)) .ckstop(fn, "`par$%s` has the wrong size", what)
      v
    }
    r <- .Call(C_clab_r_pldalr, NULL, NULL, NULL, pm(par$mu, p, "mu"),
               pm(par$sw, c(p, p), "sw"), pm(par$sb, c(p, p), "sb"), vq, vk)
  }
  structure(list(llr = r$llr, lr = exp(r$llr), mu = r$mu, sw = r$sw,
                 sb = r$sb, vq = vq, vk = vk), class = "pldalr")
}
