#' Calibration test of predicted treatment effects
#'
#' Tests whether predicted treatment effects are right on average and
#' whether they detect heterogeneity, by the best linear predictor
#' regression of Chernozhukov et al. (2025) in the form of the
#' `test_calibration()` of 'grf': the outcome residual is regressed on
#' the mean prediction and on the deviation of each row's prediction from
#' the mean, both multiplied by the treatment residual. A coefficient of
#' 1 on the first says the mean prediction is right; a coefficient of 1
#' on the second says the predictions vary as the true effects do, and
#' a coefficient significantly above 0 that there is heterogeneity the
#' predictions capture.
#'
#' The predicted effects `tau` and the nuisances must be out of fold (as
#' [cfrst()] returns them) or out of bag: with in-sample predictions the
#' test is invalid. The test is a heuristic for small samples in the
#' words of 'grf': its asymptotic claim holds for predictions from an
#' independent sample. A coefficient not distinguishable from 0 does not
#' show the effect is constant. The function does not fit anything but
#' the regression.
#'
#' @section Setting and notation:
#' Row \eqn{i} has outcome \eqn{Y_i}, treatment \eqn{D_i \in \{0,
#' 1\}}{D_i in {0, 1}}, covariates \eqn{X_i}, the outcome regression
#' \eqn{m(x) = E[Y_i \mid X_i = x]}{m(x) = E[Y_i | X_i = x]}, the
#' propensity \eqn{e(x) = P(D_i = 1 \mid X_i = x)}{e(x) = P(D_i = 1 | X_i
#' = x)} and the effect \eqn{\tau(x)}{tau(x)} of [blproj()]. Under
#' unconfoundedness, \eqn{E[Y_i - m(X_i) \mid X_i, D_i] = \tau(X_i) \{D_i
#' - e(X_i)\}}{E[Y_i - m(X_i) | X_i, D_i] = tau(X_i) (D_i - e(X_i))}.
#' Given predictions \eqn{\hat\tau_i}{tau_i} with mean \eqn{\bar\tau =
#' n^{-1} \sum_i \hat\tau_i}{tbar = mean(tau_i)}, the estimands are the
#' coefficients \eqn{(\alpha, \beta)}{(alpha, beta)} of the population
#' least-squares fit
#' \deqn{Y_i - m(X_i) = \alpha\, \bar\tau \{D_i - e(X_i)\} + \beta\,
#'   (\hat\tau_i - \bar\tau) \{D_i - e(X_i)\} + \varepsilon_i,}{Y_i -
#'   m(X_i) = alpha tbar (D_i - e(X_i)) + beta (tau_i - tbar) (D_i -
#'   e(X_i)) + eps_i,}
#' which are \eqn{\alpha = \beta = 1}{alpha = beta = 1} when
#' \eqn{\hat\tau_i = \tau(X_i)}{tau_i = tau(X_i)}, and \eqn{\beta =
#' 0}{beta = 0} when the predictions are unrelated to the effects.
#'
#' @section Estimator, variance and tests:
#' With \eqn{a_i = \bar\tau (D_i - \hat e_i)}{a_i = tbar (D_i - e_i)},
#' \eqn{b_i = (\hat\tau_i - \bar\tau)(D_i - \hat e_i)}{b_i = (tau_i -
#' tbar) (D_i - e_i)}, \eqn{Z} the \eqn{n \times 2}{n x 2} matrix of rows
#' \eqn{(a_i, b_i)} and \eqn{r_i = Y_i - \hat m_i}{r_i = Y_i - m_i},
#' \deqn{(\hat\alpha, \hat\beta)^\top = (Z^\top Z)^{-1} Z^\top r}{(alpha,
#'   beta)' = (Z'Z)^-1 Z'r}
#' (no intercept), with the HC3 covariance of [blproj()]. `t` is the
#' estimate over its standard error and `p` the one-sided p-value
#' \eqn{P(T_{n - 2} > t)}{P(T_(n-2) > t)} against Student's t with \eqn{n
#' - 2} degrees of freedom, for \eqn{H_0: \alpha \le 0}{H0: alpha <= 0}
#' and \eqn{H_0: \beta \le 0}{H0: beta <= 0}: the test of 'grf'. The
#' interval is two-sided, \eqn{\pm t_{n - 2, 1 - (1 - level)/2}\,
#' \widehat{se}}{+- qt(1 - (1 - level) / 2, n - 2) se}. When `m1` and `m0`
#' are given instead of `m`, \eqn{\hat m_i = \hat e_i \hat m_{1i} + (1 -
#' \hat e_i) \hat m_{0i}}{m_i = e_i m_1i + (1 - e_i) m_0i}.
#'
#' @section From doubly robust scores:
#' Given `score` (\eqn{\Gamma_i = \Gamma_{i1} - \Gamma_{i0}}{G_i = G_i1 -
#' G_i0}, the effect scores of [polval()], with \eqn{E[\Gamma_i \mid X_i]
#' = \tau(X_i)}{E[G_i | X_i] = tau(X_i)}), the regression is instead
#' \deqn{\Gamma_i = \alpha\, \bar\tau + \beta\, (\hat\tau_i - \bar\tau)
#'   + \varepsilon_i}{G_i = alpha tbar + beta (tau_i - tbar) + eps_i}
#' (no intercept; \eqn{Z} has rows \eqn{(\bar\tau, \hat\tau_i -
#' \bar\tau)}{(tbar, tau_i - tbar)} and \eqn{r_i = \Gamma_i}{r_i =
#' G_i}), the doubly robust form of the best linear predictor of
#' Chernozhukov et al. (2025) and of the projection of [blproj()] on the
#' prediction. The estimands, the HC3 covariance, the tests and the
#' intervals are as above; \eqn{\alpha = \beta = 1}{alpha = beta = 1}
#' when \eqn{\hat\tau_i = \tau(X_i)}{tau_i = tau(X_i)}. It does not
#' reproduce `grf::test_calibration()`, which uses the residual form.
#'
#' @section Algorithm:
#' The two columns of \eqn{Z}{Z} are formed, the no-intercept least
#' squares solved by a QR decomposition (a column of zeros, as when every
#' \eqn{\hat\tau_i}{tau_i} is equal, is refused by name), the leverages
#' and the HC3 covariance computed, then the one-sided tests and the
#' intervals. Closed form; \eqn{O(n)}{O(n)}.
#'
#' @section Assumptions:
#' Unconfoundedness and overlap (as in [blproj()]), independent rows, and
#' predictions and nuisances that do not use the row's own outcome
#' (cross-fitted or out of bag). The test of \eqn{\beta}{beta} has power
#' only against heterogeneity that the predictions track; a weak
#' prediction gives \eqn{\hat\beta}{beta_hat} near 0 even when effects vary.
#'
#' @section Relation to 'grf':
#' With a causal forest's `Y.hat`, `W.hat` and out-of-bag predictions
#' the coefficients, standard errors and p-values equal those of
#' `grf::test_calibration()` (without clusters or sample weights, which
#' this function does not take).
#'
#' @section Edge cases:
#' Missing values are refused. Predictions that are all equal, or all
#' 0, leave a column of zeros and are refused by name (`dif`, `mean`).
#'
#' @inheritParams blproj
#' @inheritParams polval
#' @inheritParams ctrhon
#' @param tau The predicted effect of each row, out of fold.
#' @param m `NULL` (formed from `m1`, `m0` and `ps`), or the predicted
#'   outcome of each row given its covariates alone, out of fold.
#' @param ps The probability of treatment of each row (one number for a
#'   trial), above 0 and below 1. Not needed with `score`.
#' @param m1 With `m0`, in place of `m`: the predicted outcome of each
#'   row if treated.
#' @param score `NULL` (the residual form), or doubly robust scores: an
#'   n x 2 matrix (untreated, treated), a vector of effect scores, or the
#'   result of [dmlx()] with `arm = TRUE` (its `score`); `y`, `d`, `m`,
#'   `ps`, `m1` and `m0` are then not used.
#' @return An object of class `catcal`, a list: `coef`, a data frame
#'   with rows `mean` (the mean prediction) and `dif` (the differential
#'   prediction) and columns `term`, `est`, `se`, `t`, `p` (one-sided),
#'   `lo`, `hi`; `vcov`, the HC3 covariance; `n`; `df`; `tbar`, the mean
#'   prediction; `level`.
#' @references
#'   Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I.
#'   (2025). Fisher-Schultz lecture: generic machine learning inference
#'   on heterogeneous treatment effects in randomized experiments, with
#'   an application to immunization in India. *Econometrica*, 93(4),
#'   1121-1164. \doi{10.3982/ECTA19303}
#'
#'   Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
#'   forests. *The Annals of Statistics*, 47(2), 1148-1178.
#'   \doi{10.1214/18-AOS1709}
#' @seealso [cfrst()], [cateq()], [blproj()], [ratetc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 500
#' x <- runif(n)
#' d <- rbinom(n, 1, 0.5)
#' y <- x + d * 2 * x + rnorm(n)
#' tau <- 2 * x + rnorm(n, sd = 0.2)  # stands for an out-of-fold fit
#' catcal(y, d, tau, m = 2 * x, ps = 0.5)
#' @export
catcal <- function(y = NULL, d = NULL, tau, m = NULL, ps = NULL,
                   m1 = NULL, m0 = NULL, score = NULL, level = 0.95) {
  fn <- "catcal"
  lv <- .pqlv(level, fn)
  if (!is.null(score)) {
    g <- .pqdf(fn, NULL, NULL, NULL, NULL, NULL, score)
    tau <- .pqvec(tau, "tau", fn, length(g))
    tb <- mean(tau)
    return(.pqcal(fn, cbind(mean = tb, dif = tau - tb), g, tb, lv))
  }
  if (is.null(ps)) .ckstop(fn, "`ps` must be given, or `score`")
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  n <- length(y)
  d <- .pqvec(d, "d", fn, n)
  if (!all(d %in% c(0, 1))) .ckstop(fn, "`d` must be 0 or 1")
  tau <- .pqvec(tau, "tau", fn, n)
  ps <- .pqvec(ps, "ps", fn, n)
  if (any(ps <= 0 | ps >= 1)) {
    .ckstop(fn, "`ps` must be above 0 and below 1")
  }
  if (is.null(m)) {
    if (is.null(m1) || is.null(m0)) {
      .ckstop(fn, "give `m`, or both `m1` and `m0`")
    }
    m <- ps * .pqvec(m1, "m1", fn, n) + (1 - ps) * .pqvec(m0, "m0", fn, n)
  }
  m <- .pqvec(m, "m", fn, n)
  tb <- mean(tau)
  .pqcal(fn, cbind(mean = tb * (d - ps), dif = (tau - tb) * (d - ps)),
         y - m, tb, lv)
}

#' @rdname catcal
#' @param x A result of `catcal()`.
#' @export
print.catcal <- function(x, ...) {
  cat("catcal: calibration of predicted effects, ", x[["n"]],
      " rows; one-sided p-values, HC3\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  invisible(x)
}

# The calibration regression of r on the two columns of z, no intercept.
.pqcal <- function(fn, z, r, tb, lv) {
  n <- nrow(z)
  f <- .pqols(fn, z, r)
  tv <- as.vector(f$coef / f$se)
  q <- stats::qt(1 - (1 - lv) / 2, f$df)
  cf <- data.frame(term = colnames(z), est = as.vector(f$coef),
                   se = as.vector(f$se), t = tv,
                   p = stats::pt(tv, f$df, lower.tail = FALSE),
                   lo = as.vector(f$coef - q * f$se),
                   hi = as.vector(f$coef + q * f$se),
                   stringsAsFactors = FALSE, row.names = NULL)
  structure(list(coef = cf, vcov = f$vcov, n = n, df = f$df, tbar = tb,
                 level = lv), class = "catcal")
}
