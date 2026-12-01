#' Age-period-cohort model by the intrinsic estimator
#'
#' Asks how much of the change in a rate (arrests, imprisonment,
#' victimisation per head) over the years belongs to age, to the period
#' and to the generation (cohort) people were born into. From a table of
#' counts by age group (rows) and period (columns), with equal widths, and
#' the population at risk in each cell, the Poisson log-linear model
#' \deqn{\log E(y_{ij}) = \log(expo_{ij}) + \mu + \alpha_i + \beta_j +
#' \gamma_{j - i + A}}{log E(y_ij) = log(expo_ij) + mu + alpha_i +
#' beta_j + gamma_(j - i + A)}
#' has effects of age, period and cohort, each summing to 0. Because cohort
#' = period - age, the three linear trends cannot be told apart: the
#' design has one null direction, and the data fit equally well along it.
#' The intrinsic estimator (Yang, Fu and Land 2004) picks the solution with
#' no component along that direction, the one a principal-components
#' (minimum-norm) fit gives; its covariance is the model-based one
#' projected the same way. With \eqn{A} ages, \eqn{P} periods and \eqn{C
#' = A + P - 1} cohorts, \eqn{b} the effect-coded coefficients (the
#' intercept, then the first \eqn{A - 1} age, \eqn{P - 1} period and
#' \eqn{C - 1} cohort effects) of any one solution and \eqn{V} its
#' covariance, the null vector \eqn{B_0} has 0 for the intercept,
#' \eqn{i - (A + 1)/2} for age \eqn{i}, \eqn{-(j - (P + 1)/2)} for period
#' \eqn{j} and \eqn{k - (C + 1)/2} for cohort \eqn{k}, and
#' \deqn{\hat b_{IE} = \Big(I - \frac{B_0 B_0'}{B_0'B_0}\Big) b, \qquad
#'   V_{IE} = \Big(I - \frac{B_0 B_0'}{B_0'B_0}\Big) V \Big(I - \frac{B_0
#'   B_0'}{B_0'B_0}\Big);}{b_IE = (I - B0 B0' / B0'B0) b, V_IE = (I - B0 B0'
#'   / B0'B0) V (I - B0 B0' / B0'B0);}
#' the last level of each factor is minus the sum of the others. An effect
#' of 0.2 for an age group means a rate \eqn{e^{0.2}}{exp(0.2)} times the
#' geometric mean over ages, the period and cohort held. The model is
#' fitted by iteratively reweighted least squares in the compiled core of
#' [cntreg()], the steps of `glm.fit()`.
#'
#' The constraint is a choice, like any other that identifies the model:
#' the age, period and cohort trends it reports are one of many that fit
#' the same counts, and differ from another constraint's by a linear trend
#' in each. The curvatures (deviations from the trends) are identified
#' whatever the constraint.
#'
#' @section Setting and notation:
#' Age groups \eqn{i = 1, \dots, A}{i = 1, ..., A} (rows of `y`), periods
#' \eqn{j = 1, \dots, P}{j = 1, ..., P} (columns), cohorts \eqn{k = j - i +
#' A}{k = j - i + A}, \eqn{k = 1, \dots, C}{k = 1, ..., C} (1 the oldest);
#' \eqn{y_{ij}}{y_ij} the count and \eqn{expo_{ij}}{expo_ij} the population
#' at risk, \eqn{y_{ij} \sim \mathrm{Poisson}(expo_{ij}
#' \lambda_{ij})}{y_ij ~ Poisson(expo_ij lambda_ij)} independent, with
#' \eqn{\log \lambda_{ij} = \mu + \alpha_i + \beta_j + \gamma_k}{log
#' lambda_ij = mu + alpha_i + beta_j + gamma_k}, \eqn{\sum_i \alpha_i =
#' \sum_j \beta_j = \sum_k \gamma_k = 0}{sum alpha = sum beta = sum gamma
#' = 0}. \eqn{X}{X} the \eqn{AP}{AP} by \eqn{q = A + P + C - 2}{q = A + P +
#' C - 2} effect-coded design (rank \eqn{q - 1}{q - 1}, \eqn{X B_0 =
#' 0}{X B0 = 0}) and \eqn{P_0 = I - B_0 B_0^\top / (B_0^\top B_0)}{P0 = I -
#' B0 t(B0) / (t(B0) B0)}.
#'
#' @section Variance and intervals:
#' \eqn{V}{V} is the model-based covariance of the Poisson fit with
#' dispersion 1, \eqn{(X_r^\top W X_r)^{-1}}{(t(X_r) W X_r)^-1} for the
#' design \eqn{X_r}{X_r} without its aliased column (zeros there), \eqn{W}{W}
#' the fitted means. \eqn{V_{IE} = P_0 V P_0}{V_IE = P0 V P0} is the
#' Moore-Penrose inverse of \eqn{X^\top W X}{t(X) W X} whichever solution
#' \eqn{b}{b} it starts from. The se of a last level, \eqn{-\sum_{l < L}
#' b_l}{-sum_(l < L) b_l}, is \eqn{(L^\top V_{IE} L)^{1/2}}{sqrt(t(L) V_IE
#' L)} with \eqn{L}{L} the vector of \eqn{-1}{-1}s. The interval is the
#' Wald interval \eqn{\hat b \pm z_{(1 + \mathrm{level})/2}\,
#' \mathrm{se}}{b_hat +- z_((1 + level)/2) se} on the log-rate scale (no
#' back-transformation; \eqn{e^{lo}, e^{hi}}{exp(lo), exp(hi)} are the
#' limits of the rate ratios). No overdispersion correction is made.
#' `df` is \eqn{AP - (q - 1)}{AP - (q - 1)} and `deviance` the Poisson
#' deviance.
#'
#' @section Algorithm:
#' (1) The effect-coded design and the offset \eqn{\log expo_{ij}}{log
#' expo_ij}. (2) The Poisson fit of [cntreg()]: iteratively reweighted
#' least squares as `glm.fit()` runs it, from \eqn{\mu = y + 0.1}{mu = y + 0.1},
#' stopping when the relative change of the deviance, \eqn{|D - D_{old}| /
#' (|D| + 0.1)}{|D - D_old| / (|D| + 0.1)}, is below \eqn{10^{-10}}{1e-10},
#' at most `maxit` steps (`conv` 0 when that is reached), the pivoted QR
#' setting the one aliased coefficient to 0 (an error if not exactly one
#' column is aliased). (3) \eqn{\hat b_{IE} = P_0 b}{b_IE = P0 b},
#' \eqn{V_{IE} = P_0 V P_0}{V_IE = P0 V P0}, and the last levels. Cost
#' \eqn{O(AP q^2)}{O(AP q^2)} per step.
#'
#' @section Assumptions:
#' Independent Poisson counts with the exposure as offset, effects
#' additive on the log scale (no interactions beyond the cohort), equal
#' widths of the age groups and periods (so the cohorts are diagonals).
#' The intrinsic estimator is unbiased for the parameters only when the
#' true parameter vector has no component along \eqn{B_0}{B0}; in general
#' it estimates the projection \eqn{P_0 \theta}{P0 theta}, and its trends
#' can mislead when the true trends are not of that kind.
#'
#' @param y The counts: a numeric matrix with one row per age group (youngest
#'   first) and one column per period (earliest first), at least three of
#'   each, numbers from 0, not all 0. Row and column names label the effects.
#' @param expo The population at risk of each cell: a matrix of the same
#'   dimensions, positive.
#' @param level The confidence level of the Wald intervals: one number
#'   strictly between 0 and 1. Default `0.95`.
#' @param maxit The steps of the fit: one whole number from 1. Default `100`.
#' @return An object of class `apcie`, a list: `coef`, one row for the
#'   intercept and for every age group, period and cohort (`term`, `level`,
#'   `est`, `se`, `lo`, `hi`; cohorts numbered from 1, the oldest, the
#'   oldest age group in the first period); `fit`, a named vector
#'   (`deviance`, `df`, `loglik`, `iter`, `conv`); and `dims`.
#' @references Yang, Y., Fu, W. J. and Land, K. C. (2004). A methodological
#'   comparison of age-period-cohort models: the intrinsic estimator and
#'   conventional generalized linear models. *Sociological Methodology*,
#'   34(1), 75-110. \doi{10.1111/j.0081-1750.2004.00148.x}
#' @seealso [cntreg()] for the Poisson fit with other designs
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # arrests by five-year age group (rows) and five-year period (columns)
#' set.seed(11)
#' ag <- c(-1, 0.5, 0.2, -0.3, -0.6)
#' pe <- c(-0.2, 0, 0.1, 0.1)
#' co <- seq(-0.4, 0.4, length.out = 8)
#' ck <- outer(1:5, 1:4, function(i, j) j - i + 5)
#' eta <- outer(ag, pe, "+") + matrix(co[ck], 5)
#' pop <- matrix(1e5, 5, 4)
#' y <- matrix(rpois(20, pop * exp(-6 + eta)), 5,
#'             dimnames = list(c("15-19", "20-24", "25-29", "30-34", "35-39"),
#'                             c(2000, 2005, 2010, 2015)))
#' apcie(y, pop)
#' @export
apcie <- function(y, expo, level = 0.95, maxit = 100) {
  .Call(C_clab_r_apcie, y, expo, level, maxit)
}

#' @export
print.apcie <- function(x, ...) {
  f <- x[["fit"]]
  d <- x[["dims"]]
  cat(
    "apcie: ",
    d[["ages"]],
    " ages, ",
    d[["periods"]],
    " periods, ",
    d[["cohorts"]],
    " cohorts; deviance ",
    format(signif(f[["deviance"]], 5)),
    " on ",
    f[["df"]],
    " df\n",
    sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  invisible(x)
}
