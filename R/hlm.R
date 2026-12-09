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
#' likelihood with `REML = FALSE`. One grouping factor and a random intercept:
#' the formula carries exactly one random term, `(1 | g)` with `g` one
#' variable. Random slopes (`(x | g)`, `(0 + x | g)`), a second random term
#' (`(1 | a) + (1 | b)`) and nested or crossed groupings (`(1 | a/b)`,
#' `(1 | a:b)`) are not implemented and are refused, never dropped. The
#' grouping variable needs at least two groups.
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
  f <- "hlmfit"
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    .ckstop(f, "`formula` must be a formula with a response, y ~ x + (1 | g)")
  }
  if (!isTRUE(REML) && !isFALSE(REML)) {
    .ckstop(f, "`REML` must be TRUE or FALSE")
  }
  if (!is.list(data)) .ckstop(f, "`data` must be a data frame")
  parts <- cl_lmmparts(formula)
  gvar <- all.vars(parts$random)
  tf <- stats::terms(parts$fixed)
  # an offset would be dropped from the model frame below and so ignored
  if (!is.null(attr(tf, "offset"))) {
    .ckstop(f, "offset() terms are not fitted; take the offset from y first")
  }
  full <- stats::reformulate(
    c(attr(tf, "term.labels"), gvar),
    response = formula[[2L]]
  )
  mf <- stats::model.frame(full, data, na.action = stats::na.omit)
  y <- stats::model.response(mf)
  if (!is.numeric(y)) .ckstop(f, "the response must be numeric")
  X <- stats::model.matrix(parts$fixed, mf)
  g <- factor(mf[[gvar]])
  # one group leaves the variance ratio unidentified: the search would stop
  # at its bound and report that as an estimate
  if (nlevels(g) < 2L) {
    .ckstop(f, "the grouping variable `%s` needs at least two groups; %s %d",
            gvar, "it has", nlevels(g))
  }
  # the numbers are the kernel's (src/hlm.cpp), which is what the command line
  # and the other bindings call; the formula and the design matrix are R's
  fit <- .Call(C_clab_r_hlmfit, as.double(y), X, g, REML)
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

#' The terms of the right side e of a formula: `fixed`, the fixed ones, and
#' `found`, every random one (a | or || call, in parentheses or not). It
#' returns what it found rather than assigning into the frame around it:
#' assignment_linter refuses <<-, and the returns make the shape of the
#' formula visible in the code.
#' @noRd
cl_lmmwalk <- function(e) {
  if (cl_lmmop(e, "+")) {
    a <- cl_lmmwalk(e[[2L]])
    b <- cl_lmmwalk(e[[3L]])
    return(list(fixed = c(a$fixed, b$fixed), found = c(a$found, b$found)))
  }
  if (cl_lmmop(e, "-")) {
    return(cl_lmmminus(e))
  }
  inner <- e
  if (is.call(e) && identical(e[[1L]], as.name("("))) {
    inner <- e[[2L]]
  }
  if (is.call(inner) && as.character(inner[[1L]])[1L] %in% c("|", "||")) {
    return(list(fixed = list(), found = list(inner)))
  }
  list(fixed = list(e), found = list())
}

#' Whether e is a call of the binary operator op.
#' @noRd
cl_lmmop <- function(e, op) {
  is.call(e) && identical(e[[1L]], as.name(op)) && length(e) == 3L
}

#' A term taken away (y ~ x + (1 | g) - 1): the walk of the left side, and
#' the fixed terms of the right kept with their sign, after it; a random
#' term cannot be taken away.
#' @noRd
cl_lmmminus <- function(e) {
  a <- cl_lmmwalk(e[[2L]])
  b <- cl_lmmwalk(e[[3L]])
  if (length(b$found)) {
    .ckstop("hlmfit", "a random term cannot be taken away with `-`")
  }
  neg <- lapply(b$fixed, function(t) call("-", t))
  list(fixed = c(a$fixed, neg), found = a$found)
}

#' The one random term of found, (1 | g) with g a name; any other random
#' part is refused, so that none is dropped.
#' @noRd
cl_lmmone <- function(found) {
  f <- "hlmfit"
  if (!length(found)) {
    .ckstop(f, "the formula needs one random intercept, as in (1 | group)")
  }
  one <- "hlmfit() fits one random intercept, (1 | g), with g one variable"
  if (length(found) > 1L) {
    .ckstop(f, "%s; the formula has %d random terms", one, length(found))
  }
  re <- found[[1L]]
  if (!identical(re[[1L]], as.name("|")) || !cl_lmmis1(re[[2L]]) ||
        !is.name(re[[3L]])) {
    .ckstop(f, "%s; (%s) is not one (random slopes and %s)", one,
            deparse1(re), "nested or crossed groupings are not implemented")
  }
  re
}

#' Whether r is the intercept of a random term: 1 (or 1L).
#' @noRd
cl_lmmis1 <- function(r) is.numeric(r) && length(r) == 1L && isTRUE(r == 1)

#' @noRd
cl_lmmparts <- function(formula) {
  r <- cl_lmmwalk(formula[[3L]])
  re <- cl_lmmone(r$found)
  # deparse1() always gives one string, so nothing has to be collapsed and the
  # paste() family, which every linter in the world has an opinion about, is not
  # involved at all; no fixed term is the intercept alone
  # a term taken away is a call to `-` of one argument, deparsed "-x",
  # which joins the others as " + -x"; formula() reads that as " - x"
  rhs <- if (length(r$fixed)) {
    paste(vapply(r$fixed, deparse1, character(1)), collapse = " + ")
  } else {
    "1"
  }
  list(
    fixed = stats::reformulate(rhs, response = formula[[2L]]),
    random = stats::reformulate(deparse1(re[[3L]]))
  )
}
