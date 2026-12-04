# SPDX-License-Identifier: AGPL-3.0-or-later
#
# Linear mixed models with a random intercept.
#
# Crime data is clustered whether or not the analyst says so: repeated counts
# in the same police force, offenders nested in neighbourhoods, waves nested in
# respondents. Ignoring the clustering understates standard errors; the fix is
# a random intercept, and it is small enough to implement exactly rather than
# approximately.
#
# The model is y = X b + Z u + e, with u ~ N(0, sigma_b^2 I) and
# e ~ N(0, sigma_e^2 I). Write lambda = sigma_b^2 / sigma_e^2. For a given
# lambda, V = I + lambda Z Z' is inverted with the Woodbury identity, the fixed
# effects are generalised least squares, and the residual variance is the REML
# (or ML) estimate. Everything is profiled onto lambda, which is one dimension,
# so optimize() finds it exactly and there is no iteration to converge badly.

#' Linear mixed model with a random intercept
#'
#' Fits `y ~ x + (1 | group)` by restricted maximum likelihood, or by maximum
#' likelihood with `REML = FALSE`. One grouping factor and a random intercept;
#' random slopes are not implemented.
#'
#' The variance components are profiled: for each value of the ratio
#' `sigma_b^2 / sigma_e^2` the fixed effects are generalised least squares and
#' the residual variance has a closed form, so the likelihood is a function of
#' one variable and is maximised directly.
#'
#' @param formula A formula with one `(1 | group)` term.
#' @param data A data frame.
#' @param REML Use restricted maximum likelihood. `TRUE` is what `lme4` reports
#'   by default and is the better choice with few groups.
#' @return A list of class `hlmfit` with `coefficients`, `se`, `sigma_b`,
#'   `sigma_e`, `logLik`, `n`, `ngroups` and `REML`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' d <- data.frame(g = rep(1:10, each = 5), x = rnorm(50))
#' d$y <- 1 + 2 * d$x + rep(rnorm(10), each = 5) + rnorm(50, sd = 0.5)
#' hlmfit(y ~ x + (1 | g), d)
#' @export
hlmfit <- function(formula, data, REML = TRUE) {
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a formula", call. = FALSE)
  }
  parts <- cl_lmmparts(formula)
  gvar <- all.vars(parts$random)
  full <- stats::reformulate(
    c(attr(stats::terms(parts$fixed), "term.labels"), gvar),
    response = formula[[2L]]
  )
  mf <- stats::model.frame(full, data, na.action = stats::na.omit)
  y <- stats::model.response(mf)
  X <- stats::model.matrix(parts$fixed, mf)
  g <- factor(mf[[gvar]])
  Z <- matrix(0, length(y), nlevels(g))
  Z[cbind(seq_along(y), as.integer(g))] <- 1
  fit <- cl_lmmprofile(y, X, Z, REML)
  out <- list(
    coefficients = fit$beta,
    se = fit$se,
    sigma_b = sqrt(fit$lambda * fit$sigma2),
    sigma_e = sqrt(fit$sigma2),
    logLik = fit$logLik,
    n = length(y),
    ngroups = nlevels(g),
    REML = REML
  )
  class(out) <- "hlmfit"
  out
}

#' @noRd
cl_lmmparts <- function(formula) {
  found <- NULL
  fixed <- list()
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      walk(e[[2L]])
      walk(e[[3L]])
      return(invisible(NULL))
    }
    inner <- e
    if (is.call(e) && identical(e[[1L]], as.name("("))) {
      inner <- e[[2L]]
    }
    if (is.call(inner) && identical(inner[[1L]], as.name("|"))) {
      found <<- inner[[3L]]
      return(invisible(NULL))
    }
    fixed[[length(fixed) + 1L]] <<- e
  }
  walk(formula[[3L]])
  if (is.null(found)) {
    stop("the formula needs one random intercept, as in (1 | group)",
         call. = FALSE)
  }
  rhs <- paste(vapply(fixed, function(x) paste(deparse(x), collapse = ""),
                      character(1)), collapse = " + ")
  list(
    fixed = stats::reformulate(rhs, response = formula[[2L]]),
    random = stats::reformulate(paste(deparse(found), collapse = ""))
  )
}

#' @noRd
cl_lmmprofile <- function(y, X, Z, REML) {
  n <- length(y)
  p <- ncol(X)
  k <- ncol(Z)
  yy <- sum(y^2)
  zz <- crossprod(Z)
  xy <- crossprod(X, y)
  xz <- crossprod(Z, X)
  nll <- function(log_lambda) {
    lambda <- exp(log_lambda)
    # V = I + lambda Z Z'; V^-1 = I - Z (I/lambda + Z'Z)^-1 Z'
    inner <- diag(1 / lambda, k) + zz
    A <- solve(inner)
    ViX <- X - Z %*% (A %*% xz)
    Viy <- y - Z %*% (A %*% crossprod(Z, y))
    XtViX <- crossprod(X, ViX)
    beta <- solve(XtViX, crossprod(X, Viy))
    r <- y - X %*% beta
    rVir <- sum(r^2) - sum(crossprod(Z, r) * (A %*% crossprod(Z, r)))
    df <- if (REML) n - p else n
    sigma2 <- as.numeric(rVir) / df
    logdetV <- k * log(lambda) + as.numeric(determinant(inner, TRUE)$modulus)
    ll <- -0.5 * (df * log(2 * pi * sigma2) + logdetV +
                    as.numeric(determinant(XtViX, TRUE)$modulus) + df)
    if (!REML) {
      ll <- -0.5 * (n * log(2 * pi * sigma2) + logdetV + as.numeric(rVir))
    }
    if (!is.finite(ll)) return(1e10)
    -ll
  }
  opt <- stats::optimize(nll, interval = c(log(1e-8), log(1e8)),
                          tol = .Machine$double.eps^0.5)
  lambda <- exp(opt$minimum)
  inner <- diag(1 / lambda, k) + zz
  A <- solve(inner)
  ViX <- X - Z %*% (A %*% xz)
  Viy <- y - Z %*% (A %*% crossprod(Z, y))
  XtViX <- crossprod(X, ViX)
  beta <- solve(XtViX, crossprod(X, Viy))
  r <- y - X %*% beta
  rVir <- sum(r^2) - sum(crossprod(Z, r) * (A %*% crossprod(Z, r)))
  df <- if (REML) n - p else n
  sigma2 <- as.numeric(rVir) / df
  se <- sqrt(diag(solve(XtViX)) * sigma2)
  list(beta = as.numeric(beta), se = se, lambda = lambda, sigma2 = sigma2,
       logLik = -opt$objective)
}

#' @export
print.hlmfit <- function(x, ...) {
  cat("Linear mixed model with a random intercept",
      if (!x$REML) "(maximum likelihood)" else "(REML)", "\n")
  cat(sprintf("groups %d, n %d, logLik %.3f\n", x$ngroups, x$n, x$logLik))
  cat(sprintf("sd(group) %.4f, residual %.4f\n", x$sigma_b, x$sigma_e))
  print(round(cbind(estimate = x$coefficients, se = x$se), 6))
  invisible(x)
}
