#' Conditional logit of crime location choice
#'
#' McFadden's conditional logit for a choice among alternatives described
#' by their own attributes: which neighbourhood an offender chooses to
#' offend in, given its distance from home, its targets and its guardians
#' (Bernasco and Nieuwbeerta 2005), as in the discrete choice chapters of
#' CrimeStat IV. Each case (an offence) has one chosen alternative among
#' its alternatives (all areas, or a sample of them).
#'
#' @section Setting and notation:
#' Cases \eqn{n = 1, \dots, N}{n = 1, ..., N}, each with a set
#' \eqn{C_n}{C_n} of at least two alternatives; \eqn{x_{nj}}{x_nj} the
#' \eqn{p}{p} attributes of alternative \eqn{j}{j} for case \eqn{n}{n}
#' (they may depend on the case, as distance from the offender's home
#' does); \eqn{y_{nj} = 1}{y_nj = 1} for the chosen alternative. With
#' utilities \eqn{U_{nj} = x_{nj}^\top\beta + \varepsilon_{nj}}{U_nj =
#' x_nj' b + e_nj} and independent type I extreme value errors,
#' \deqn{P(y_{nj} = 1) = \frac{\exp(x_{nj}^\top\beta)}{\sum_{k \in C_n}
#'   \exp(x_{nk}^\top\beta)}}{P(y_nj = 1) = exp(x_nj' b) / sum_(k in C_n)
#'   exp(x_nk' b)}
#' (Train 2009, ch. 3). There is no intercept: a term constant over the
#' alternatives of every case cancels and is refused. `or` is
#' \eqn{e^{\beta_j}}{exp(b_j)}, the factor by which the odds of choosing an
#' alternative change when its attribute is one unit higher, the others fixed.
#'
#' @section Estimator and variance:
#' \eqn{\hat\beta}{b} maximises \eqn{\ell(\beta) = \sum_n [x_{nc_n}^\top
#' \beta - \log \sum_{k \in C_n} \exp(x_{nk}^\top\beta)]}{l(b) = sum_n
#' (x_nc' b - log sum_k exp(x_nk' b))}, \eqn{c_n}{c_n} the chosen
#' alternative. The gradient is \eqn{\sum_n (x_{nc_n} - \bar x_n)}{sum_n
#' (x_nc - xbar_n)} with \eqn{\bar x_n = \sum_k P_{nk} x_{nk}}{xbar_n =
#' sum_k P_nk x_nk}, and the information
#' \deqn{\mathcal I(\beta) = \sum_n \sum_{k \in C_n} P_{nk} (x_{nk} - \bar
#'   x_n)(x_{nk} - \bar x_n)^\top.}{I(b) = sum_n sum_k P_nk (x_nk -
#'   xbar_n)(x_nk - xbar_n)'.}
#' `se` are the square roots of the diagonal of \eqn{\mathcal
#' I(\hat\beta)^{-1}}{I(b)^-1} (model based); `z` the Wald statistics with
#' two-sided normal `p`; `lo`, `hi` the Wald interval of level `level`
#' for \eqn{\beta}{b}, exponentiated. `ll0` \eqn{= -\sum_n \log
#' |C_n|}{= -sum_n log |C_n|} is the log likelihood at \eqn{\beta = 0}{b =
#' 0} (equal shares), `rho2` \eqn{= 1 - \ell(\hat\beta)/\ell_0}{= 1 -
#' ll / ll0} McFadden's pseudo R-squared, `aic` \eqn{= -2\ell + 2p}{=
#' -2 ll + 2 p}.
#'
#' @section Algorithm:
#' Newton-Raphson from \eqn{\beta = 0}{b = 0} with the step halved (up to
#' 40 times) until the log likelihood does not fall; stops when the change
#' in the log likelihood is at most `tol` times its size, or after `maxit`
#' steps (`conv` FALSE, with a warning in R). The log-sum-exp is computed
#' with the largest term factored out. Each step is
#' \eqn{O(\mathrm{rows} \cdot p^2 + p^3)}{O(rows p^2 + p^3)}.
#'
#' @section Assumptions and failure cases:
#' Independence of irrelevant alternatives: the odds between two
#' alternatives do not depend on the others; with a random sample of
#' non-chosen alternatives per case the estimates stay consistent (McFadden
#' 1978), which is how large choice sets of areas are made small. Cases
#' are independent (an offender with several offences gives correlated
#' cases: the model-based standard errors are then too small; no
#' cluster-robust variance is computed here). Refused: a case with no or
#' several chosen alternatives or a single alternative; an attribute
#' constant within every case (named); collinear attributes; perfect
#' prediction (separation). Missing values are refused: drop the rows
#' first. No nested or mixed logit.
#'
#' @section Relation to other software:
#' Agrees with `survival::clogit(y ~ x + strata(case))` (exact
#' likelihood, which is this one when each stratum has one event) and
#' with `mlogit::mlogit()` on alternative-specific variables without
#' alternative constants.
#'
#' @param data A data frame in long form: one row per case and alternative.
#' @param y The name of the column that is 1 for the chosen alternative,
#'   0 otherwise.
#' @param x The names of the numeric attribute columns.
#' @param case The name of the column identifying the case.
#' @inheritParams ppmlfe
#' @param tol,maxit The convergence tolerance and the most Newton steps.
#'   Defaults `tol = 1e-10`, `maxit = 100`.
#' @return A list of class `clgt`: `coef` (a data frame: `term`, `est`,
#'   `se`, `z`, `p`, `or`, `lo`, `hi`), `vcov`, `ll`, `ll0`, `rho2`,
#'   `aic`, `ncase`, `nobs` (rows), `iter`, `conv`, `level`.
#' @references Levine, N. (2013). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, NCJ 242960
#'   (program version 4.02), ch. 21-22. Ned Levine & Associates, Houston, and
#'   the National Institute of Justice, Washington, DC.
#'
#'   McFadden, D. (1974). Conditional logit analysis of qualitative choice
#'   behavior. In P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142.
#'   Academic Press, New York.
#'
#'   McFadden, D. (1978). Modelling the choice of residential location. In
#'   A. Karlqvist et al. (eds.), *Spatial Interaction Theory and Planning
#'   Models*, 75-96. North-Holland, Amsterdam.
#'
#'   Bernasco, W. and Nieuwbeerta, P. (2005). How do residential burglars
#'   select target areas? *British Journal of Criminology*, 45(3), 296-315.
#'   \doi{10.1093/bjc/azh070}
#'
#'   Train, K. E. (2009). *Discrete Choice Methods with Simulation*, 2nd
#'   ed., ch. 3. Cambridge University Press.
#'   \doi{10.1017/CBO9780511805271}
#' @seealso [mnlogt()] (attributes of the chooser, not the alternatives)
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' d <- expand.grid(alt = 1:6, case = 1:150)
#' d$dist <- runif(nrow(d), 0, 5)
#' d$targets <- rpois(nrow(d), 20)
#' u <- -0.8 * d$dist + 0.05 * d$targets + -log(-log(runif(nrow(d))))
#' d$y <- as.numeric(ave(u, d$case, FUN = function(v) v == max(v)))
#' clgt(d, "y", c("dist", "targets"), "case")$coef
#' @export
clgt <- function(data, y, x, case, level = 0.95, tol = 1e-10, maxit = 100) {
  f <- "clgt"
  if (!is.data.frame(data)) .ckstop(f, "`data` must be a data frame.")
  for (v in c(y, x, case)) {
    if (!is.character(v) || !v %in% names(data)) {
      .ckstop(f, "`%s` is not a column of `data`.", v)
    }
  }
  .clgt2(data, y, x, case, level, tol, maxit, f)
}

#' @export
print.clgt <- function(x, ...) {
  cat("Conditional logit: ", x$ncase, " cases, ", x$nobs,
      " alternatives; log likelihood ", format(x$ll, digits = 6),
      ", rho2 ", format(x$rho2, digits = 4), "\n", sep = "")
  print(x$coef, row.names = FALSE, digits = 4)
  invisible(x)
}

#' clgt() from here on, split off to keep it short.
#' @noRd
.clgt2 <- function(data, y, x, case, level, tol, maxit, f) {
  for (v in c(y, x)) {
    if (!is.numeric(data[[v]]) && !is.logical(data[[v]])) {
      .ckstop(f, "column `%s` must be numeric.", v)
    }
  }
  cs <- data[[case]]
  cs <- if (is.numeric(cs)) cs else as.numeric(factor(cs))
  X <- as.matrix(data[x])
  storage.mode(X) <- "double"
  r <- .sv(f, list(y = as.numeric(data[[y]]), x = X, case = cs,
                   level = level, tol = tol, maxit = maxit, xn = x),
           "spfit")
  r$coef <- as.data.frame(r$coef, stringsAsFactors = FALSE)
  dimnames(r$vcov) <- list(x, x)
  if (!isTRUE(r$conv)) {
    warning("clgt: no convergence in ", r$iter, " steps.", call. = FALSE)
  }
  r
}
