#' Multiscale geographically weighted regression
#'
#' Geographically weighted regression in which each covariate has its own
#' bandwidth (MGWR): an effect that varies only at the scale of the whole
#' city gets a wide kernel, one that changes from block to block a narrow
#' one, instead of one bandwidth for all as in [gtwreg()].
#'
#' @section Setting and notation:
#' Observations \eqn{i = 1, \dots, n}{i = 1, ..., n} at planar locations
#' \eqn{(u_i, v_i)}{(u_i, v_i)} with response \eqn{y_i}{y_i} and
#' covariates \eqn{x_{ij}}{x_ij}, \eqn{j = 1, \dots, p}{j = 1, ..., p}
#' (the first a column of ones with `cons = TRUE`). The model is
#' \deqn{y_i = \sum_{j=1}^p \beta_{j}(u_i, v_i)\, x_{ij} + \varepsilon_i,
#'   \qquad \varepsilon_i \sim (0, \sigma^2)\ \text{independent},}{y_i =
#'   sum_j beta_j(u_i, v_i) x_ij + e_i,}
#' each surface \eqn{\beta_j}{beta_j} smooth at its own scale. The kernel
#' is the adaptive bisquare with \eqn{b_j}{b_j} nearest neighbours (the
#' point itself included): with \eqn{d_{i(b)}}{d_i(b)} the distance from
#' \eqn{i}{i} to its \eqn{b}{b}-th nearest point, \eqn{w_{ik} = (1 -
#' (d_{ik}/d_{i(b)})^2)^2}{w_ik = (1 - (d_ik / d_i(b))^2)^2} for
#' \eqn{d_{ik} < d_{i(b)}}{d_ik < d_i(b)} and 0 otherwise.
#'
#' @section Estimator:
#' Backfitting (Fotheringham, Yang and Kang 2017): from the least-squares
#' fit, for each \eqn{j}{j} in turn the partial residual \eqn{r^{(j)} = y -
#' \sum_{k \ne j} f_k}{r = y - sum_(k != j) f_k} (\eqn{f_k = x_k \circ
#' \hat\beta_k}{f_k = x_k * beta_k}) is smoothed by the univariate GWR
#' \deqn{\hat\beta_j(i) = \frac{\sum_k w_{ik} x_{kj} r^{(j)}_k}{\sum_k
#'   w_{ik} x_{kj}^2},}{beta_j(i) = sum_k w_ik x_kj r_k / sum_k w_ik x_kj^2,}
#' with \eqn{b_j}{b_j} chosen (unless `bw` is given) by a golden-section
#' search over whole numbers in \eqn{[n_{\min}, n]}{[nmin, n]} minimising
#' the AICc of that univariate fit, until the score of change
#' \eqn{\sqrt{\sum_j \lVert f_j^{new} - f_j^{old} \rVert^2 / \lVert \sum_j
#' f_j^{new} \rVert^2}}{sqrt(sum_j |f_j new - f_j old|^2 / |sum_j f_j
#' new|^2)} is below `tol`. With these bandwidths fixed the backfitting
#' is run again from the least-squares fit tracking the operators
#' \eqn{C_j}{C_j} with \eqn{\hat\beta_j = C_j y}{beta_j = C_j y}:
#' \eqn{C_j \leftarrow A_j (I - S + R_j)}{C_j <- A_j (I - S + R_j)},
#' \eqn{R_j = \mathrm{diag}(x_j) C_j}{R_j = diag(x_j) C_j}, \eqn{S = \sum_j
#' R_j}{S = sum_j R_j}, \eqn{A_j}{A_j} the univariate smoother (Yu et al.
#' 2020); `coef` is \eqn{C_j y}{C_j y} from this second run.
#'
#' @section Variance and criteria:
#' \eqn{\mathrm{tr}(S)}{tr(S)} is the effective number of parameters,
#' \eqn{\mathrm{ENP}_j = \mathrm{tr}(R_j)}{ENP_j = tr(R_j)} that of
#' covariate \eqn{j}{j}; \eqn{\hat\sigma^2 = RSS / (n -
#' \mathrm{tr}(S))}{sigma2 = RSS / (n - tr(S))};
#' \eqn{\mathrm{se}(\hat\beta_j(i)) = \hat\sigma \sqrt{\sum_k
#' C_j[i,k]^2}}{se = sigma sqrt(sum_k C_j[i, k]^2)} (the bandwidths taken
#' as fixed); \deqn{AICc = n \log(RSS/n) + n \log(2\pi) + n \frac{n +
#' \mathrm{tr}(S)}{n - 2 - \mathrm{tr}(S)}.}{AICc = n log(RSS / n) + n
#' log(2 pi) + n (n + tr(S)) / (n - 2 - tr(S)).}
#' The local t values `coef / se` are many correlated tests: Yu et al.
#' (2020) suggest the level \eqn{\alpha p / \mathrm{ENP}_j}{alpha p /
#' ENP_j} for covariate \eqn{j}{j} (not applied here).
#'
#' @section Algorithm:
#' Distances are sorted once per point (\eqn{O(n^2 \log n)}{O(n^2 log
#' n)}); a univariate fit costs \eqn{O(n b)}{O(n b)}, a search about 20
#' fits; the tracking run \eqn{O(p n^2 b)}{O(p n^2 b)} per round and
#' \eqn{p n^2}{p n^2} doubles of memory, so \eqn{n}{n} is capped near a
#' few thousand. `conv` is `FALSE` when either run stops at `maxit`.
#'
#' @section Assumptions and failure cases:
#' The bandwidths are estimated, but the standard errors treat them as
#' known. The search finds a local minimum of the AICc. Rescaling a
#' covariate rescales its coefficients and leaves the fit and its
#' bandwidth unchanged. Collinear columns, and a covariate that is 0 in a
#' whole neighbourhood, are refused. Missing values are refused. No
#' Gaussian or fixed-distance kernel; planar coordinates only.
#'
#' @section Relation to other software:
#' Same model, kernel and criterion as `mgwr` (Python, Oshan et al. 2019)
#' with `fixed = False`, `kernel = "bisquare"`, `criterion = "AICc"`,
#' `init` the least-squares fit and unstandardised variables (mgwr's
#' examples standardise them first), and as
#' `GWmodel::gwr.multiscale()` with adaptive bisquare kernels.
#'
#' @inheritParams splfit
#' @param x The covariates: a numeric matrix or data frame, one row per
#'   value of `y`.
#' @param u,v The planar coordinates of the observations.
#' @param cons `TRUE` to add a column of ones (named `(Intercept)`).
#' @param bw `NULL` to search, or one whole number of neighbours per
#'   column (intercept first).
#' @param nmin The smallest number of neighbours searched. Default 10.
#' @param tol,maxit The convergence tolerance and the most rounds of each
#'   backfitting run: `1e-5` and 200 by default.
#' @return A list of class `mgwreg`: `coef`, `se` (matrices, one row per
#'   observation and one column per covariate), `bw`, `enp` (named by
#'   covariate), `fitted`, `resid`, `trs`, `sigma2`, `rss`, `r2`, `aicc`,
#'   `iter` (rounds of the two runs), `conv`, and `u`, `v` (the
#'   coordinates, for the map).
#' @references Fotheringham, A. S., Yang, W. and Kang, W. (2017).
#'   Multiscale geographically weighted regression (MGWR). *Annals of the
#'   American Association of Geographers*, 107(6), 1247-1265.
#'   \doi{10.1080/24694452.2017.1352480}
#'
#'   Yu, H., Fotheringham, A. S., Li, Z., Oshan, T., Kang, W. and Wolf, L.
#'   J. (2020). Inference in multiscale geographically weighted regression.
#'   *Geographical Analysis*, 52(1), 87-106. \doi{10.1111/gean.12189}
#'
#'   Oshan, T. M., Li, Z., Kang, W., Wolf, L. J. and Fotheringham, A. S.
#'   (2019). mgwr: a Python implementation of multiscale geographically
#'   weighted regression. *ISPRS International Journal of
#'   Geo-Information*, 8(6), 269. \doi{10.3390/ijgi8060269}
#' @seealso [gtwreg()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' u <- runif(80)
#' v <- runif(80)
#' x1 <- rnorm(80)
#' y <- 1 + 2 * u * x1 + rnorm(80, sd = 0.3)
#' m <- mgwreg(y, cbind(x1 = x1), u, v)
#' m$bw
#' plot(m)
#' @export
mgwreg <- function(y, x, u, v, cons = TRUE, bw = NULL, nmin = 10,
                   tol = 1e-5, maxit = 200) {
  f <- "mgwreg"
  x <- .asmat(x, "x")
  if (!is.numeric(x)) .ckstop(f, "`x` must be numeric.")
  if (is.null(colnames(x)) && ncol(x)) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  if (isTRUE(cons)) x <- cbind(`(Intercept)` = 1, x)
  storage.mode(x) <- "double"
  r <- .sv(f, list(y = y, x = x, u = u, v = v, bw = bw, nmin = nmin,
                   tol = tol, maxit = maxit, nm = colnames(x)), "spfit")
  colnames(r$coef) <- colnames(r$se) <- colnames(x)
  if (!isTRUE(r$conv)) {
    warning("mgwreg: the backfitting did not converge in ", maxit,
            " rounds.", call. = FALSE)
  }
  r
}

#' @rdname mgwreg
#' @inheritParams plot.lnnidx
#' @param which The covariate whose local coefficients are drawn: a name
#'   or number; by default the last.
#' @inheritParams plot.grvty
#' @return `plot()`: what [ptmap()] returns, invisibly.
#' @export
plot.mgwreg <- function(x, ..., which = ncol(x$coef), main = NULL,
                        pal = NULL) {
  .pck(x, "mgwreg", c("coef", "u", "v"))
  b <- x$coef[, which]
  nm <- if (is.character(which)) which else colnames(x$coef)[which]
  br <- unique(stats::quantile(b, 0:5 / 5))
  k <- if (length(br) < 2L) rep(1L, length(b)) else
    cut(b, br, include.lowest = TRUE, labels = FALSE)
  ttl <- sprintf("Local coefficients of %s (bandwidth %g neighbours), %s",
                 nm, x$bw[[nm]], "quintiles")
  invisible(ptmap(x$u, x$v, cl = k, ..., main = .pmain(main, ttl),
                  pal = pal))
}
