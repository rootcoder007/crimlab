#' Canonical linear discriminant functions for i-vectors
#'
#' The i-vector domain mismatch compensation of Morrison, Enzinger, Ramos,
#' Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.2), called "LDA" in
#' the speaker-recognition literature: canonical linear discriminant
#' functions (Fisher 1936; Klecka 1980) trained on vectors of several
#' recordings per speaker, used to project vectors onto the few directions
#' with the largest ratio of between-speaker to within-speaker variance.
#' No classification is done. The plot draws the training vectors on the
#' first two functions by speaker (as figure 20.7).
#'
#' @section Setting and notation:
#' Vectors \eqn{x_i \in \mathbb{R}^p}{x_i in R^p}, \eqn{i = 1, \dots,
#' n}{i = 1, ..., n}, of \eqn{S}{S} speakers; speaker \eqn{s}{s} has
#' \eqn{n_s}{n_s} vectors with mean \eqn{\bar x_s}{xbar_s}; \eqn{\bar
#' x}{xbar} the overall mean. Within- and between-speaker covariances
#' \deqn{S_w = \frac{1}{n - S} \sum_i (x_i - \bar x_{s(i)})(x_i - \bar
#' x_{s(i)})^\top, \quad S_b = \frac{1}{S - 1} \sum_s n_s (\bar x_s - \bar
#' x)(\bar x_s - \bar x)^\top.}{S_w = (1 / (n - S)) sum_i (x_i -
#' xbar_s(i))(x_i - xbar_s(i))', S_b = (1 / (S - 1)) sum_s n_s (xbar_s -
#' xbar)(xbar_s - xbar)'.}
#' The functions \eqn{v_1, \dots, v_k}{v_1, ..., v_k} solve \eqn{S_b v =
#' \lambda S_w v}{S_b v = lambda S_w v}, \eqn{\lambda_1 \ge \lambda_2 \ge
#' \dots}{lambda_1 >= lambda_2 >= ...}, scaled so \eqn{v^\top S_w v =
#' 1}{v' S_w v = 1}: \eqn{\lambda_r}{lambda_r} is the ratio of between- to
#' within-speaker variance along \eqn{v_r}{v_r}. Projections \eqn{z =
#' W^\top (x - \bar x)}{z = W' (x - xbar)}, \eqn{W = (v_1, \dots,
#' v_k)}{W = (v_1, ..., v_k)}, \eqn{k \le \min(p, S - 1)}{k <= min(p, S -
#' 1)}.
#'
#' @section Algorithm:
#' \eqn{S_w = U^\top U}{S_w = U' U} (Cholesky); the symmetric problem
#' \eqn{U^{-\top} S_b U^{-1} u = \lambda u}{U^-T S_b U^-1 u = lambda u} by
#' cyclic Jacobi; \eqn{v = U^{-1} u}{v = U^-1 u}. The sign of each function
#' is arbitrary (fixed by the largest component of \eqn{u}{u} being
#' positive). The directions and the scaling are those of
#' `MASS::lda()$scaling` (up to sign). Cost \eqn{O(n p^2 + p^3)}{O(n p^2 +
#' p^3)}.
#'
#' @section Assumptions and limits:
#' Needs several recordings per speaker, in the conditions to be
#' compensated, and \eqn{n - S \ge p}{n - S >= p} for \eqn{S_w}{S_w} to be
#' invertible (refused otherwise). Compensation reduces, it does not
#' remove, condition effects; directions trained on one population of
#' speakers and conditions need not suit another.
#'
#' @param x Training vectors: a numeric matrix, one row per recording.
#'   For `print()` and `plot()`, a `cldfr` result.
#' @param spk Speaker of each row (any atomic vector; at least two
#'   speakers).
#' @param k Number of functions kept (default \eqn{\min(p, S - 1)}{min(p,
#'   S - 1)}).
#' @param new `NULL` (`new` of the result is `NULL`) or a matrix of
#'   further vectors to project.
#' @return An object of class `"cldfr"`: `W` (\eqn{p \times k}{p x k}),
#'   `ev` (the \eqn{\lambda_r}{lambda_r}), `ctr` (\eqn{\bar x}{xbar}), `z`
#'   (projected training vectors), `new` (projected `new` or `NULL`),
#'   `spk`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.5.2. \doi{10.1201/9780367527709-20}
#'
#'   Fisher, R. A. (1936). The use of multiple measurements in taxonomic
#'   problems. *Annals of Eugenics*, 7(2), 179-188.
#'   \doi{10.1111/j.1469-1809.1936.tb02137.x}
#'
#'   Klecka, W. R. (1980). *Discriminant Analysis*. Sage, Beverly Hills.
#'   \doi{10.4135/9781412983938}
#' @seealso [ivtrn()], [pldalr()]
#' @examples
#' set.seed(1)
#' spk <- rep(1:6, each = 5)
#' x <- matrix(rnorm(90), 30) + rnorm(6 * 3, sd = 3)[(spk - 1) * 3 + 1]
#' f <- cldfr(x, spk, k = 2)
#' f
#' plot(f)
#' @export
cldfr <- function(x, spk, k = NULL, new = NULL) {
  fn <- "cldfr"
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x) || !all(is.finite(x))) {
    .ckstop(fn, "`x` must be a finite numeric matrix")
  }
  if (!is.atomic(spk) || length(spk) != nrow(x) || anyNA(spk)) {
    .ckstop(fn, "`spk` must give the speaker of each row of `x`")
  }
  f <- factor(spk)
  S <- nlevels(f)
  p <- ncol(x)
  if (S < 2L) .ckstop(fn, "`spk` must have at least two speakers")
  .cldfr2(x, spk, k, new, fn, f, S, p)
}

#' @rdname cldfr
#' @param ... Ignored by `print()`; passed to [graphics::plot()] by
#'   `plot()`.
#' @export
print.cldfr <- function(x, ...) {
  cat(sprintf("Canonical discriminant functions: %d of %d dimensions\n",
              ncol(x$W), nrow(x$W)))
  cat("between / within speaker variance ratios:",
      format(x$ev, digits = 4), "\n")
  invisible(x)
}

#' @rdname cldfr
#' @export
plot.cldfr <- function(x, ...) {
  .pck(x, "cldfr", "spk")
  g <- as.integer(factor(x$spk))
  if (ncol(x$z) < 2L) {
    graphics::plot(x$z[, 1], g, pch = g, xlab = "function 1",
                   ylab = "speaker", ...)
  } else {
    graphics::plot(x$z[, 1:2], pch = g, col = g, xlab = "function 1",
                   ylab = "function 2", ...)
  }
  invisible(x)
}

#' cldfr() from here on, split off to keep it short.
#' @noRd
.cldfr2 <- function(x, spk, k, new, fn, f, S, p) {
  if (nrow(x) - S < p) {
    .ckstop(fn, "need at least %d rows (speakers + dimensions)", S + p)
  }
  km <- min(p, S - 1L)
  k <- if (is.null(k)) km else .cknum(k, "k", fn, whole = TRUE, min = 1,
                                      max = km)
  storage.mode(x) <- "double"
  r <- .Call(C_clab_r_cldfr, x, as.integer(f) - 1L, S, as.integer(k))
  prj <- function(m) sweep(m, 2, r$ctr) %*% r$W
  nw <- NULL
  if (!is.null(new)) {
    new <- as.matrix(new)
    if (!is.numeric(new) || ncol(new) != p || !all(is.finite(new))) {
      .ckstop(fn, "`new` must be a finite numeric matrix of %d columns", p)
    }
    nw <- prj(new)
  }
  structure(list(W = r$W, ev = r$ev, ctr = r$ctr, z = prj(x), new = nw,
                 spk = spk), class = "cldfr")
}
