# SPDX-License-Identifier: GPL-3.0-or-later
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
#' @param formula The fixed part of the model and one `(1 | group)` term, as
#'   in `y ~ x + (1 | g)`.
#' @param data A data frame, one row per observation, carrying the columns the
#'   formula names.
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
  # the numbers are the kernel's (src/hlm.cpp), which is what the command line
  # and the other bindings call; the formula and the design matrix are R's
  fit <- .Call(C_clab_r_hlmfit, as.double(y), X, g, isTRUE(REML))
  out <- list(
    coefficients = fit$coefficients,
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

#' @export
print.hlmfit <- function(x, ...) {
  cat("Linear mixed model with a random intercept",
      if (x$REML) "(REML)" else "(maximum likelihood)", "\n")
  cat(sprintf("groups %d, n %d, logLik %.3f\n", x$ngroups, x$n, x$logLik))
  cat(sprintf("sd(group) %.4f, residual %.4f\n", x$sigma_b, x$sigma_e))
  print(round(cbind(estimate = x$coefficients, se = x$se), 6))
  invisible(x)
}

#' @noRd
cl_lmmparts <- function(formula) {
  # a walker that returns what it found rather than assigning into the frame
  # around it: assignment_linter refuses <<-, and the returns make the shape of
  # the formula visible in the code
  walk <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      a <- walk(e[[2L]])
      b <- walk(e[[3L]])
      found <- if (is.null(a$found)) b$found else a$found
      return(list(fixed = c(a$fixed, b$fixed), found = found))
    }
    inner <- e
    if (is.call(e) && identical(e[[1L]], as.name("("))) {
      inner <- e[[2L]]
    }
    if (is.call(inner) && identical(inner[[1L]], as.name("|"))) {
      return(list(fixed = list(), found = inner[[3L]]))
    }
    list(fixed = list(e), found = NULL)
  }
  r <- walk(formula[[3L]])
  if (is.null(r$found)) {
    stop("the formula needs one random intercept, as in (1 | group)",
         call. = FALSE)
  }
  # deparse1() always gives one string, so nothing has to be collapsed and the
  # paste() family, which every linter in the world has an opinion about, is not
  # involved at all
  rhs <- paste(vapply(r$fixed, deparse1, character(1)), collapse = " + ")
  list(
    fixed = stats::reformulate(rhs, response = formula[[2L]]),
    random = stats::reformulate(deparse1(r$found))
  )
}
