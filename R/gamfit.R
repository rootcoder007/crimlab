#' Generalised additive model with a penalised spline for every column
#'
#' Fits \eqn{g(E[Y]) = \alpha + \sum_j f_j(x_j)}{g(E[Y]) = alpha + sum_j
#' f_j(x_j)}: one smooth function per column of `x`, each a cubic
#' P-spline (B-splines with a difference penalty), the smoothness of each
#' chosen by generalised cross-validation, for a numeric, binary or count
#' outcome. Returns the effective degrees of freedom of each smooth and
#' their standard errors, and plots the smooths with their bands (Berk
#' 2016, ch. 2; Hastie et al. 2009, ch. 9; James et al. 2021, ch. 7).
#'
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns) of at least two rows, no missing values; every column gets
#'   a smooth. For the methods, a `gamfit` object.
#' @param y The outcome: numbers (`"gaussian"`), 0/1 (`"binomial"`) or
#'   counts (`"poisson"`).
#' @param fam `"gaussian"` (identity link), `"binomial"` (logit) or
#'   `"poisson"` (log). Default `"gaussian"`.
#' @param nseg The segments of each spline's range (the basis has
#'   `nseg + 3` B-splines, one fewer after centring): from 1 to 100.
#'   Default `20`.
#' @param lambda `NULL` to choose the penalties by GCV, or one number from
#'   0 (recycled) or one per column.
#' @param w `NULL` (every weight 1), or prior weights, positive.
#' @param newx `NULL`, or rows to forecast, inside the range of `x`.
#' @param level The probability of the pointwise bands. Default `0.95`.
#' @param object A `gamfit` object (for `predict()`).
#' @param type For `predict()`: `"response"` (the default) or `"link"`.
#' @inheritParams cnfprd
#' @param main,col,pal Title, colours and palette of the plot.
#' @inheritParams adlas
#' @section Model and penalty:
#' Column \eqn{j} has the cubic B-spline basis \eqn{B_j} on `nseg` equal
#' segments of its range (as [splfit()] with `type = "ps"`), and the
#' second-order difference penalty \eqn{\beta_j^\top D^\top D
#' \beta_j}{b_j' D'D b_j} (Eilers and Marx 1996). To identify the
#' intercept, each smooth is centred, \eqn{\sum_i f_j(x_{ij}) = 0}{sum_i
#' f_j(x_ij) = 0}: with \eqn{c_j = B_j^\top 1}{c_j = B_j' 1} and \eqn{Z_j}
#' the last columns of the Q factor of \eqn{c_j}, the basis is \eqn{X_j =
#' B_j Z_j}{X_j = B_j Z_j} and the penalty \eqn{P_j = Z_j^\top D^\top D
#' Z_j}{P_j = Z_j' D'D Z_j} (Wood 2017, sec. 5.4.1). With \eqn{X = [1,
#' X_1, \dots, X_p]}{X = [1, X_1, ..., X_p]} and \eqn{S_\lambda =
#' \mathrm{diag}(0, \lambda_1 P_1, \dots, \lambda_p P_p)}{S = diag(0,
#' lambda_1 P_1, ..., lambda_p P_p)}, the coefficients maximise the
#' penalised log-likelihood \eqn{\ell(\beta) - \tfrac12 \beta^\top
#' S_\lambda \beta}{l(b) - (1/2) b' S b} (penalised least squares for
#' `"gaussian"`), computed by penalised iteratively reweighted least
#' squares: \eqn{\beta = (X^\top W X + S_\lambda)^{-1} X^\top W z}{b =
#' (X'WX + S)^-1 X'Wz} with the working weights \eqn{W} and response
#' \eqn{z} of the family, until the penalised deviance changes by less
#' than \eqn{10^{-10}}{1e-10} relative (at most 100 steps).
#' @section Smoothness, degrees of freedom and bands:
#' With \eqn{F = (X^\top W X + S_\lambda)^{-1} X^\top W X}{F = (X'WX +
#' S)^-1 X'WX} at convergence, the effective degrees of freedom are
#' \eqn{\tau = \mathrm{tr}(F)}{tau = tr(F)}, of smooth \eqn{j} the sum of
#' the diagonal of \eqn{F} over its columns. When `lambda` is `NULL`,
#' \eqn{\log \lambda_j}{log lambda_j} (bounded to \eqn{[-15, 15]}) are
#' chosen to minimise
#' \deqn{\mathrm{GCV}(\lambda) = \frac{n\, D(\lambda)}{(n -
#' \tau)^2}}{GCV = n D / (n - tau)^2}
#' with \eqn{D} the deviance (residual sum of squares for `"gaussian"`),
#' by quasi-Newton (BFGS with a backtracking line search) on central
#' differences of step \eqn{10^{-3}}{1e-3} in \eqn{\log \lambda}{log
#' lambda}, from \eqn{\lambda_j = 1}{lambda_j = 1}, in the portable core (so R,
#' the
#' command line and Python agree), the
#' fit at each \eqn{\lambda}{lambda} run to convergence (Craven and Wahba 1979;
#' for the other families Wood 2017, sec. 6.2, "outer" GCV). The
#' covariance of the coefficients is the Bayesian
#' \eqn{V = (X^\top W X + S_\lambda)^{-1} \phi}{V = (X'WX + S)^-1 phi},
#' \eqn{\phi = D / (n - \tau)}{phi = D / (n - tau)} for `"gaussian"`, 1
#' otherwise (Wahba 1983; Wood 2017, sec. 6.10); the band of smooth
#' \eqn{j} at \eqn{x} is \eqn{\hat f_j(x) \pm z_{(1 + level)/2}
#' \sqrt{b^\top V_j b}}{f_j(x) +- z sqrt(b' V_j b)}, \eqn{b} the row of
#' \eqn{X_j} at \eqn{x}, ignoring the uncertainty of \eqn{\lambda}{lambda}.
#' @section Assumptions, failure cases and what is not done:
#' Additivity: no interactions unless built into the columns. The bands
#' are pointwise, conditional on \eqn{\lambda}{lambda}, and Bayesian (their
#' frequentist coverage is close to nominal on average over \eqn{x}, not
#' at each \eqn{x}). New rows outside the range of `x` are refused (the
#' basis is not extrapolated). Columns with fewer than four distinct
#' values, a binary outcome separated by the smooths, and singular
#' systems are refused or end at the bounds of \eqn{\lambda}{lambda}. Not done:
#' linear or categorical terms, tensor-product smooths, REML, other
#' families, shrinkage of whole smooths to zero. `mgcv::gam(y ~ s(x1, bs
#' = "ps", k = nseg + 3) + ..., method = "GCV.Cp")` fits the same model;
#' its optimiser and its centring differ, so smooths agree closely, not exactly.
#' @return An object of class `gamfit`, a list: `coef`; `fitted` and
#'   `eta` (response and link scales); `edf`, the degrees of freedom of
#'   the intercept and each smooth; `lambda`; `gcv`; `dev`; `phi`;
#'   `fam`; `level`; `V`; with `newx`, `pred`; the bases for `plot()`;
#'   and `mdl`, the kept model (format "crimlab model", kind "gamfit":
#'   `fam`, `nseg`, `lo`, `hi`, `Z` (the centring of each column side by
#'   side), `coef`), from which `predict()`, [lrprd()], the command line
#'   and Python forecast by the same kernel. `predict()` returns the
#'   forecasts at
#'   `newx`; `plot()` draws each smooth with its band and a rug of the
#'   data, one panel per column; both `print()` and `plot()` return the
#'   object invisibly.
#' @references
#'   Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
#'   B-splines and penalties. *Statistical Science*, 11(2), 89-121.
#'   \doi{10.1214/ss/1038425655}
#'
#'   Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
#'   functions. *Numerische Mathematik*, 31(4), 377-403.
#'   \doi{10.1007/BF01404567}
#'
#'   Wahba, G. (1983). Bayesian "confidence intervals" for the
#'   cross-validated smoothing spline. *Journal of the Royal Statistical
#'   Society B*, 45(1), 133-150. \doi{10.1111/j.2517-6161.1983.tb01239.x}
#'
#'   Wood, S. N. (2017). *Generalized Additive Models: An Introduction
#'   with R*, 2nd ed. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9781315370279}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, ch. 9.
#'   \doi{10.1007/978-0-387-84858-7}
#' @seealso [splfit()] for one smooth, [lgtreg()], [rfor()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(age = runif(300, 18, 60), prior = runif(300, 0, 10))
#' y <- rbinom(300, 1, plogis(-1 + sin(x[, 1] / 8) + 0.2 * x[, 2]))
#' f <- gamfit(x, y, "binomial", nseg = 10)
#' f
#' plot(f)
#' @export
gamfit <- function(x, y, fam = c("gaussian", "binomial", "poisson"),
                   nseg = 20, lambda = NULL, w = NULL, newx = NULL,
                   level = 0.95) {
  fn <- "gamfit"
  fam <- .ckmarg("fam", fn)
  .gamfit2(x, y, fam, nseg, lambda, w, newx, level, fn)
}

#' @rdname gamfit
#' @export
predict.gamfit <- function(object, newx, type = c("response", "link"),
                           ...) {
  fn <- "predict.gamfit"
  type <- .ckmarg("type", fn)
  rg <- rbind(vapply(object$bs, `[[`, 0, "lo"),
              vapply(object$bs, `[[`, 0, "hi"))
  Z <- .gamchk(object$xi, newx, rg, fn)
  r <- .l2k("gamfit", list(mdl = object$mdl, newx = Z))
  if (type == "link") r$eta else r$pred
}


#' @rdname gamfit
#' @export
print.gamfit <- function(x, digits = 4L, ...) {
  cat("Additive model (", x$fam, "), P-splines; GCV ",
      format(x$gcv, digits = digits), ", deviance ",
      format(x$dev, digits = digits), "\n", sep = "")
  print(data.frame(edf = x$edf[-1L], lambda = x$lambda), digits = digits)
  invisible(x)
}

#' @rdname gamfit
#' @export
plot.gamfit <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "gamfit", c("bs", "coef", "V"))
  cl <- .pcols(1L, col, pal)
  p <- length(x$bs)
  op <- if (p > 1L) .ppanels(p) else .ppar()
  on.exit(graphics::par(op), add = TRUE)
  z <- stats::qnorm((1 + x$level) / 2)
  for (j in seq_len(p)) {
    b <- x$bs[[j]]
    g <- seq(b$lo, b$hi, length.out = 101L)
    D <- .ebbsp(g, b$lo, b$hi, b$nseg) %*% b$Z
    i <- x$ix[[j]]
    fj <- drop(D %*% x$coef[i])
    se <- sqrt(pmax(rowSums((D %*% x$V[i, i]) * D), 0))
    .pfrm(range(g), .prange(fj - z * se, fj + z * se),
          .pmain(main, x$xi$nm[j]), x$xi$nm[j], paste0("f(", x$xi$nm[j], ")"))
    graphics::lines(g, fj + z * se, lty = 2, col = cl)
    graphics::lines(g, fj - z * se, lty = 2, col = cl)
    graphics::lines(g, fj, lwd = 2)
    graphics::rug(b$v)
  }
  invisible(x)
}

#' gamfit() from here on, split off to keep it short.
#' @noRd
.gamfit2 <- function(x, y, fam, nseg, lambda, w, newx, level, fn) {
  xi <- .lrnx(x, fn, cat = FALSE)
  X0 <- xi$x
  n <- nrow(X0)
  p <- ncol(X0)
  y <- .gamy(y, fam, n, fn)
  w <- .gamw(w, n, fn)
  nseg <- .cknum(nseg, "nseg", fn, min = 1, max = 100, whole = TRUE)
  level <- .eblev(level, fn)
  for (j in seq_len(p)) {
    if (length(unique(X0[, j])) < 4L) {
      .ckstop(fn, "column `%s` has fewer than four distinct values",
              xi$nm[j])
    }
  }
  q <- 1L + p * (nseg + 2L)
  if (q >= n) .ckstop(fn, "`x` needs more rows than basis columns, %d", q)
  if (!is.null(lambda)) {
    lambda <- rep_len(.cknum(lambda, "lambda", fn, scalar = FALSE, min = 0), p)
  }
  nx <- if (!is.null(newx)) .gamchk(xi, newx, apply(X0, 2L, range), fn)
  r <- .l2k(fn, list(x = X0, y = y, fam = fam, nseg = nseg, lambda = lambda,
                     w = w, newx = nx))
  ix <- split(seq_len(q)[-1L], rep(seq_len(p), each = nseg + 2L))
  w2 <- nseg + 2L
  bs <- lapply(seq_len(p), function(j) {
    i <- (j - 1L) * w2 + seq_len(w2)
    list(x = r$X[, ix[[j]], drop = FALSE], pen = r$pen[, i, drop = FALSE],
         Z = r$Z[, i, drop = FALSE], lo = r$lo[j], hi = r$hi[j], nseg = nseg,
         v = X0[, j])
  })
  edf <- c("(Intercept)" = r$Fd[1L], vapply(ix, function(i) sum(r$Fd[i]), 0))
  names(edf)[-1L] <- xi$nm
  fy <- switch(fam, gaussian = stats::gaussian(), binomial = stats::binomial(),
               poisson = stats::poisson())
  o <- list(coef = r$coef, fitted = r$fitted, eta = r$eta, edf = edf,
            lambda = stats::setNames(r$lambda, xi$nm), gcv = r$gcv,
            dev = r$dev, phi = r$phi, fam = fam, level = level, V = r$V,
            bs = bs, ix = ix, xi = xi, fy = fy)
  if (!is.null(nx)) o$pred <- r$pred
  o$mdl <- .l2nm(r$mdl, xi$nm)
  class(o) <- "gamfit"
  o
}

#' The weights of gamfit(): 1 each, or n positive numbers.
#' @noRd
.gamw <- function(w, n, fn) {
  w <- if (is.null(w)) {
    rep(1, n)
  } else {
    .cknum(w, "w", fn, scalar = FALSE, positive = TRUE)
  }
  if (length(w) != n) {
    .ckstop(fn, "`w` must have one value per row of `x`, %d", n)
  }
  w
}

#' rows to forecast, inside the range (rows 1 and 2 of rg) of each column
#' @noRd
.gamchk <- function(xi, newx, rg, fn) {
  Z <- .lrnnew(newx, xi, fn)
  for (j in seq_len(ncol(Z))) {
    if (any(Z[, j] < rg[1L, j] | Z[, j] > rg[2L, j])) {
      .ckstop(fn, "column `%s` of `newx` lies outside the range of `x`",
              xi$nm[j])
    }
  }
  Z
}

#' The outcome of gamfit(): n numbers, 0 or 1 for binomial, counts for Poisson.
#' @noRd
.gamy <- function(y, fam, n, fn) {
  y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
  if (length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  if (fam == "binomial" && !all(y %in% c(0, 1))) {
    .ckstop(fn, "`y` must be 0 or 1")
  }
  if (fam == "poisson" && any(y < 0 | y != round(y))) {
    .ckstop(fn, "`y` must be counts, whole numbers from 0")
  }
  y
}
