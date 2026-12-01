#' i-vectors: total variability matrix and extraction
#'
#' Trains the total variability matrix \eqn{T}{T} of the i-vector model on
#' a set of recordings and extracts one i-vector per recording, as in
#' Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020,
#' sec. 20.5.1 and appendix 20A), after Dehak, Kenny, Dehak, Dumouchel and
#' Ouellet (2011) and Kenny, Boulianne and Dumouchel (2005). The universal
#' background model is that of [gmmubm()].
#'
#' @section Setting and notation:
#' A UBM of \eqn{G}{G} diagonal Gaussians, weights \eqn{w_g}{w_g}, means
#' \eqn{\mu_g}{mu_g} and covariances \eqn{\Sigma_g}{Sigma_g} in
#' \eqn{\mathbb{R}^M}{R^M}. Recording \eqn{j = 1, \dots, J}{j = 1, ..., J}
#' has frames \eqn{x_{j1}, \dots, x_{jN_j}}{x_j1, ..., x_jN_j}. Model
#' (eq. 20.9): the recording's supervector is \eqn{s = m + T\phi}{s = m +
#' T phi}, \eqn{\phi \sim N(0, I_R)}{phi ~ N(0, I_R)}; \eqn{T}{T} is
#' \eqn{GM \times R}{GM x R}, blocks \eqn{T_g}{T_g} of \eqn{M}{M} rows.
#' Baum-Welch statistics (eq. 20A.1-20A.3), \eqn{\gamma_{g,i}}{gamma_gi}
#' the UBM responsibilities:
#' \deqn{n_{g,j} = \sum_i \gamma_{g,i}, \qquad f_{g,j} = \sum_i
#' \gamma_{g,i} (x_{ji} - \mu_g).}{n_gj = sum_i gamma_gi, f_gj = sum_i
#' gamma_gi (x_ji - mu_g).}
#' Posterior of \eqn{\phi_j}{phi_j} (eq. 20A.4-20A.6):
#' \deqn{L_j = I + \sum_g n_{g,j} T_g^\top \Sigma_g^{-1} T_g, \quad
#' \langle\phi_j\rangle = L_j^{-1} \sum_g T_g^\top \Sigma_g^{-1} f_{g,j},
#' \quad \langle\phi_j\phi_j^\top\rangle = L_j^{-1} +
#' \langle\phi_j\rangle\langle\phi_j\rangle^\top.}{L_j = I + sum_g n_gj
#' T_g' Sigma_g^-1 T_g, <phi_j> = L_j^-1 sum_g T_g' Sigma_g^-1 f_gj,
#' <phi_j phi_j'> = L_j^-1 + <phi_j><phi_j>'.}
#' Maximisation (eq. 20A.7) and minimum divergence (eq. 20A.8-20A.10):
#' \deqn{T_g \leftarrow \Big(\sum_j f_{g,j}\langle\phi_j\rangle^\top\Big)
#' \Big(\sum_j n_{g,j}\langle\phi_j\phi_j^\top\rangle\Big)^{-1}, \quad
#' P^{-1} = \frac{1}{J}\sum_j \langle\phi_j\phi_j^\top\rangle = QQ^\top,
#' \quad T_g \leftarrow T_g Q.}{T_g <- (sum_j f_gj <phi_j>')(sum_j n_gj
#' <phi_j phi_j'>)^-1, P^-1 = (1 / J) sum_j <phi_j phi_j'> = Q Q', T_g <-
#' T_g Q.}
#' (The book prints the two factors of eq. 20A.7 in the other order; with
#' \eqn{T_g}{T_g} of \eqn{M}{M} rows the product is the one above.) The
#' i-vector of a recording is \eqn{\langle\phi_j\rangle}{<phi_j>} with the
#' final \eqn{T}{T} (step 4 of the appendix).
#'
#' @section Algorithm:
#' \eqn{T}{T} starts from standard normal draws (R's generator set by
#' `seed`, filled column by column, so `set.seed(seed); matrix(rnorm(G * M
#' * r), G * M)` is the start); `maxit` EM iterations, each with the
#' minimum-divergence step when `md` is `TRUE`; Q is the lower Cholesky
#' factor. No convergence test: the chapter gives none, and the
#' likelihood is not monitored. Responsibilities on the log scale.
#' Cost per iteration \eqn{O(J (G M R^2 + R^3) + G R^3)}{O(J (G M R^2 +
#' R^3) + G R^3)}; statistics once, \eqn{O(N G M)}{O(N G M)}.
#'
#' @section Assumptions and limits:
#' The UBM is held fixed; \eqn{\Sigma_g}{Sigma_g} are its covariances (not
#' re-estimated). The i-vector summarises a whole recording in
#' \eqn{R}{R} numbers: speaker, channel and session together ("total
#' variability"); compensate with [cldfr()] and compare with [pldalr()],
#' then calibrate ([scrlr()]). A useful \eqn{T}{T} needs many recordings
#' of many speakers (the chapter's systems use hundreds of dimensions and
#' thousands of recordings); with few, the i-vectors fit noise. The EM
#' result depends on the start (`seed`). Whitening and length
#' normalisation (Garcia-Romero and Espy-Wilson 2011) are offered in
#' [pldalr()].
#'
#' @param ubm The UBM: a list of `w` (G weights), `mu` and `var` (G by M
#'   matrices), as `gmmubm(...)$ubm`.
#' @param trn Training recordings: a list of numeric matrices (frames by
#'   M), at least two.
#' @param r Number of i-vector dimensions \eqn{R}{R}. Default `10`.
#' @param maxit Number of EM iterations. Default `10`.
#' @param md `TRUE` for the minimum-divergence step after each iteration.
#'   Default `TRUE`.
#' @param new `NULL` or a list of further recordings to extract i-vectors
#'   from with the trained \eqn{T}{T}.
#' @param seed Seed of the standard normal start of \eqn{T}{T}. Default `1`.
#' @return An object of class `"ivtrn"`: `T` (\eqn{GM \times R}{GM x R},
#'   rows component by component), `iv` (\eqn{J \times R}{J x R} training
#'   i-vectors), `new` (i-vectors of `new`, or `NULL`), `ubm`, `r`,
#'   `maxit`, `md`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.5.1 and appendix 20A.
#'   \doi{10.1201/9780367527709-20}
#'
#'   Dehak, N., Kenny, P. J., Dehak, R., Dumouchel, P. and Ouellet, P.
#'   (2011). Front-end factor analysis for speaker verification. *IEEE
#'   Transactions on Audio, Speech, and Language Processing*, 19(4),
#'   788-798. \doi{10.1109/TASL.2010.2064307}
#'
#'   Kenny, P., Boulianne, G. and Dumouchel, P. (2005). Eigenvoice modeling
#'   with sparse training data. *IEEE Transactions on Speech and Audio
#'   Processing*, 13(3), 345-354. \doi{10.1109/TSA.2004.840940}
#' @seealso [gmmubm()], [cldfr()], [pldalr()]
#' @examples
#' set.seed(1)
#' rec <- lapply(1:8, function(j) {
#'   matrix(rnorm(200, rep(c(j %% 2, -1), each = 100)), 100)
#' })
#' ubm <- list(w = c(0.5, 0.5), mu = rbind(c(0, -1), c(1, -1)),
#'             var = matrix(1, 2, 2))
#' iv <- ivtrn(ubm, rec, r = 2, maxit = 5)
#' iv
#' plot(iv)
#' @export
ivtrn <- function(ubm, trn, r = 10, maxit = 10, md = TRUE, new = NULL,
                  seed = 1) {
  fn <- "ivtrn"
  u <- .ivubm(ubm, fn)
  r <- .cknum(r, "r", fn, whole = TRUE, min = 1, max = 10000)
  maxit <- .cknum(maxit, "maxit", fn, whole = TRUE, min = 0, max = 1e6)
  md <- .ckflag(md, "md", fn)
  seed <- .cknum(seed, "seed", fn, whole = TRUE,
                 min = -.Machine$integer.max, max = .Machine$integer.max)
  s <- .ivstack(trn, ncol(u$mu), "trn", fn)
  if (length(trn) < 2L) .ckstop(fn, "`trn` must hold at least two recordings")
  f <- .Call(C_clab_r_ivtrn, u$w, u$mu, u$var, s$X, s$off, as.integer(r),
             as.integer(maxit), md, as.integer(seed), NULL)
  nw <- NULL
  if (!is.null(new)) {
    q <- .ivstack(new, ncol(u$mu), "new", fn)
    nw <- .Call(C_clab_r_ivtrn, u$w, u$mu, u$var, q$X, q$off, as.integer(r),
                0L, FALSE, 0L, f$T)$iv
  }
  structure(list(T = f$T, iv = f$iv, new = nw, ubm = u, r = r,
                 maxit = maxit, md = md), class = "ivtrn")
}

#' @rdname ivtrn
#' @param ... Ignored by `print()`; passed to [graphics::plot()] by
#'   `plot()`.
#' @param x An `"ivtrn"` object.
#' @export
print.ivtrn <- function(x, ...) {
  cat(sprintf(paste0("i-vectors of dimension %d from a UBM of %d components",
                     " in %d dimensions\n"), x$r, length(x$ubm$w),
              ncol(x$ubm$mu)))
  cat(sprintf("%d training recordings, %d EM iterations%s%s\n",
              nrow(x$iv), as.integer(x$maxit),
              if (x$md) " with minimum divergence" else "",
              if (is.null(x$new)) "" else
                sprintf("; %d new recordings", nrow(x$new))))
  invisible(x)
}

#' @rdname ivtrn
#' @export
plot.ivtrn <- function(x, ...) {
  .pck(x, "ivtrn", "r")
  if (x$r < 2L) {
    graphics::stripchart(x$iv[, 1], xlab = "i-vector", ...)
    return(invisible(x))
  }
  graphics::plot(x$iv[, 1:2], xlab = "dimension 1", ylab = "dimension 2",
                 ...)
  if (!is.null(x$new)) graphics::points(x$new[, 1:2], pch = 17)
  invisible(x)
}

#' The UBM list of gmmubm(): w, mu, var, checked.
#' @noRd
.ivubm <- function(ubm, fn) {
  if (!is.list(ubm) || !all(c("w", "mu", "var") %in% names(ubm))) {
    .ckstop(fn, "`ubm` must be a list of `w`, `mu` and `var` (gmmubm()$ubm)")
  }
  w <- .cknum(ubm$w, "ubm$w", fn, scalar = FALSE, positive = TRUE)
  mu <- ubm$mu
  v <- ubm$var
  ok <- is.matrix(mu) && is.matrix(v) && is.numeric(mu) && is.numeric(v) &&
    nrow(mu) == length(w) && all(dim(v) == dim(mu))
  if (!ok) {
    .ckstop(fn, "`ubm$mu` and `ubm$var` must be %d-row matrices of one size",
            length(w))
  }
  if (!all(is.finite(mu)) || !all(is.finite(v)) || any(v <= 0)) {
    .ckstop(fn, "`ubm` must have finite means and positive variances")
  }
  storage.mode(mu) <- "double"
  storage.mode(v) <- "double"
  list(w = as.double(w), mu = mu, var = v)
}

#' A list of recordings (frames by d matrices) stacked, with the offsets.
#' @noRd
.ivstack <- function(x, d, what, fn) {
  if (!is.list(x) || !length(x)) {
    .ckstop(fn, "`%s` must be a list of numeric matrices", what)
  }
  for (k in seq_along(x)) {
    m <- x[[k]]
    if (!is.matrix(m) || !is.numeric(m) || ncol(m) != d || nrow(m) < 1L ||
          !all(is.finite(m))) {
      .ckstop(fn, "`%s[[%d]]` must be a finite numeric matrix of %d columns",
              what, k, d)
    }
  }
  X <- do.call(rbind, lapply(x, function(m) unname(m + 0)))
  list(X = X, off = as.double(c(0, cumsum(vapply(x, nrow, 1L)))))
}
