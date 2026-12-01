#' Empirical orthogonal functions of a space-time matrix
#'
#' `eofst()` decomposes a matrix of counts or rates, one row per period
#' and one column per place, into empirical orthogonal functions (EOFs):
#' spatial patterns (the columns of `eofs`) whose weights over time (the
#' principal component series, the columns of `pcs`) reproduce the
#' centred matrix, ordered by the share of its variance each explains. A
#' leading pattern that loads on a cluster of places, with a series that
#' rises, is a hot spot that grows; a second pattern of opposite signs is
#' a shift of crime from one set of places to another.
#'
#' @details \strong{Setting and notation.} \eqn{z_{ts}}{z_ts} is the
#'   value of period \eqn{t = 1, \dots, n}{t = 1, ..., n} at place
#'   \eqn{s = 1, \dots, p}{s = 1, ..., p}; the matrix is fixed (no
#'   sampling model). Each column is centred on its mean over the periods,
#'   \deqn{A_{ts} = z_{ts} - \bar z_s, \quad
#'   \bar z_s = \frac{1}{n} \sum_{t=1}^n z_{ts},}{A_ts = z_ts - zbar_s,
#'   zbar_s = (1/n) sum_t z_ts,}
#'   and the centred \eqn{n \times p}{n x p} matrix \eqn{A} is decomposed as
#'   \deqn{A = U D V^\top}{A = U D V'}
#'   (Lorenz 1956; Hannachi, Jolliffe and Stephenson 2007), with \eqn{D}
#'   the diagonal of singular values \eqn{d_1 \ge d_2 \ge \dots}{d_1 >=
#'   d_2 >= ...}. The EOFs are the columns \eqn{v_j}{v_j} of \eqn{V}, the
#'   series the columns of \eqn{A V = U D}, and `explained` is
#'   \deqn{d_j^2 \Big/ \sum_{t,s} A_{ts}^2,}{d_j^2 / sum_ts A_ts^2,}
#'   the share of the total sum of squares; `sdev` is
#'   \eqn{d_j / \sqrt{n - 1}}{d_j / sqrt(n - 1)}, the standard
#'   deviation of each series, as [stats::prcomp()] gives it.
#'
#'   \strong{Algorithm.} With \eqn{q = \min(n, p)}{q = min(n, p)}, the
#'   compiled kernel forms the \eqn{q \times q}{q x q} cross-product
#'   \eqn{A^\top A}{A'A} when \eqn{p \le n}{p <= n}, else
#'   \eqn{A A^\top}{A A'}, and finds its eigenvalues \eqn{d_j^2}{d_j^2}
#'   (decreasing) and unit eigenvectors by cyclic Jacobi rotations until
#'   the off-diagonal mass is below
#'   \eqn{10^{-30}}{1e-30} of the total; non-convergence is an error. In
#'   the wide case \eqn{v_j = A^\top u_j / d_j}{v_j = A' u_j / d_j}.
#'   Components with \eqn{d_j^2 \le 10^{-10} d_1^2}{d_j^2 <= 1e-10 d_1^2}
#'   are dropped, so a matrix of \eqn{n} periods has at most \eqn{n - 1}
#'   components; `k` keeps the first \eqn{\min(k, \cdot)}{min(k, .)} of
#'   the rest. An EOF is defined up to its sign: each is signed so that
#'   its largest loading in absolute value (the first such place on a
#'   tie) is positive, and its series is \eqn{A v_j}{A v_j} after the
#'   sign is set. The work is \eqn{O(n p q)}{O(n p q)} for the
#'   cross-product plus \eqn{O(q^3)}{O(q^3)} per Jacobi sweep.
#'
#'   \strong{Assumptions.} None beyond a finite matrix: the decomposition
#'   is descriptive. EOFs describe how the variation is arranged; they
#'   are not separate causes, and a pattern can mix two processes that
#'   share a time course. Components with equal or nearly equal
#'   \eqn{d_j} are not separately identified (any rotation within their
#'   span fits as well). Places with large counts dominate the
#'   decomposition of counts: use rates, or standardise the columns
#'   first, to give places equal weight.
#'
#'   Errors: `z` not a numeric matrix or data frame of numbers, with a
#'   missing or infinite value, or with fewer than two rows; every column
#'   constant (no variation); `k` not `NULL` or one whole number from 1.
#'
#' @param z A numeric matrix (or a data frame of numeric columns) with no
#'   missing values: one row per period (at least two), one column per place.
#' @param k `NULL` (every component) or the most components to keep: one
#'   whole number from 1.
#' @param x For `print()`, an `eofst` result.
#' @inheritParams cemtch
#' @return An object of class `eofst`, a list: `eofs` (places by
#'   components), `pcs` (periods by components), `explained` (the share of
#'   the variance of each component), `sdev` and `center` (the column
#'   means taken out).
#' @references Lorenz, E. N. (1956). *Empirical Orthogonal Functions and
#'   Statistical Weather Prediction*. Statistical Forecasting Project,
#'   Scientific Report 1. Massachusetts Institute of Technology.
#'
#'   Hannachi, A., Jolliffe, I. T. and Stephenson, D. B. (2007). Empirical
#'   orthogonal functions and related techniques in atmospheric science: a
#'   review. *International Journal of Climatology*, 27(9), 1119-1152.
#'   \doi{10.1002/joc.1499}
#' @seealso [stats::prcomp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' yr <- 1:10
#' z <- outer(yr, c(1, 1, 1, 0, 0, 0)) + matrix(rnorm(60), 10)
#' colnames(z) <- paste0("ward", 1:6)
#' e <- eofst(z)
#' e
#' round(e$eofs[, 1], 2)
#' @export
eofst <- function(z, k = NULL) {
  f <- "eofst"
  z <- .eozmat(z, f)
  if (!is.null(k) && !.pnum1(k, 1, Inf, TRUE)) {
    .ckstop(f, "`k` must be NULL or one whole number from 1")
  }
  storage.mode(z) <- "double"
  kk <- if (is.null(k)) 0L else as.integer(min(k, dim(z)))
  r <- .Call(C_clab_r_eofst, z, kk)
  nm <- paste0("EOF", seq_along(r$d2))
  dimnames(r$eofs) <- list(colnames(z), nm)
  dimnames(r$pcs) <- list(rownames(z), nm)
  ce <- r$center
  names(ce) <- colnames(z)
  structure(
    list(eofs = r$eofs, pcs = r$pcs, explained = r$d2 / r$tot,
         sdev = sqrt(r$d2) / sqrt(nrow(z) - 1), center = ce),
    class = "eofst"
  )
}

#' @rdname eofst
#' @export
print.eofst <- function(x, ...) {
  cat("eofst: ", length(x[["sdev"]]), " components of ", nrow(x[["pcs"]]),
      " periods by ", nrow(x[["eofs"]]), " places\n", sep = "")
  e <- x[["explained"]]
  print(data.frame(component = seq_along(e), sdev = signif(x[["sdev"]], 4),
                   explained = signif(e, 4),
                   cumulative = signif(cumsum(e), 4)), row.names = FALSE)
  invisible(x)
}

#' The data checked: a finite numeric matrix (a data frame of numbers
#' made one) of at least two rows.
#' @noRd
.eozmat <- function(z, f) {
  if (is.data.frame(z) && length(z) && all(vapply(z, is.numeric, NA))) {
    z <- as.matrix(z)
  }
  if (!is.matrix(z) || !is.numeric(z) || nrow(z) < 2L || ncol(z) < 1L) {
    .ckstop(f, paste("`z` must be a numeric matrix of at least two rows:",
                     "periods by places"))
  }
  if (!all(is.finite(z))) .ckstop(f, "`z` must be finite")
  z
}
