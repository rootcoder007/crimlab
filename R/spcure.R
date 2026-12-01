#' Split-population (cure) model of recidivism
#'
#' Asks two questions that an ordinary survival model runs together: what
#' share of people released will ever be reconvicted, and how soon those
#' who are reconvicted fail. A Kaplan-Meier curve of time to reconviction
#' levels off well above 0: many released people never fail, however long
#' they are followed. Schmidt and Witte (1989) model this with a
#' split population: person \eqn{i} would eventually fail with chance
#' \deqn{\delta_i = \frac{1}{1 + \exp(-x_i^\top \gamma)}}{delta_i = 1 / (1 +
#'   exp(-x_i' gamma))}
#' (the `"fail"` part), and the time to failure of those who would fail
#' has scale \eqn{\lambda_i = \exp(x_i^\top \beta)}{lambda_i = exp(x_i'
#' beta)} (the `"time"` part): a Weibull with a common shape \eqn{k},
#' \eqn{S_i(t) = \exp(-(t / \lambda_i)^k)}{S_i(t) = exp(-(t / lambda_i)^k)};
#' an exponential (\eqn{k = 1}); or a lognormal,
#' \eqn{S_i(t) = 1 - \Phi((\log t - x_i^\top \beta) / \sigma)}{S_i(t) = 1 -
#' Phi((log t - x_i' beta) / sigma)} with a common \eqn{\sigma}{sigma}
#' (\eqn{f_i = -S_i'} the density). The log-likelihood is
#' \deqn{\ell = \sum_{i:\,\mathrm{failed}} \log\left(\delta_i f_i(t_i)
#'   \right) + \sum_{i:\,\mathrm{censored}} \log\left(1 - \delta_i +
#'   \delta_i S_i(t_i)\right),}{l = sum over failures of log(delta_i
#'   f_i(t_i)) + sum over censored of log(1 - delta_i + delta_i S_i(t_i)),}
#' and the shape is estimated on the log scale (the row `log(shape)` or
#' `log(sigma)`). A positive coefficient in the `"fail"` part raises the
#' chance of ever failing; in the `"time"` part it lengthens the time to
#' failure. The model estimates shares and times for groups of people with
#' the same covariates; it is not a prediction that any one person will
#' or will not be reconvicted.
#' The parameters are estimated by maximum
#' likelihood (quasi-Newton steps with the analytic gradient) with standard
#' errors from the inverse of the Hessian.
#'
#' The two parts are told apart by the long right tail of the follow-up: if
#' everyone is followed only briefly, a low share failing and slow failure
#' look alike and the estimates are unstable (large standard errors).
#' `pfail` is the mean of `delta` over the people, the estimated share who
#' would ever fail.
#'
#' @details
#' \strong{Notation.} People \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' follow-up \eqn{t_i > 0}{t_i > 0} and failure indicator
#' \eqn{d_i \in \{0, 1\}}{d_i in {0, 1}} (`event`); \eqn{x_i} the row
#' of `x` with an intercept first, the same \eqn{p + 1} columns in both
#' parts; \eqn{\gamma}{gamma} the `"fail"` and \eqn{\beta}{beta} the `"time"`
#' coefficients, \eqn{\eta_i = x_i^\top \beta}{eta_i = x_i' beta}. The
#' parameter vector is \eqn{\theta = (\gamma, \beta, \log k)}{theta =
#' (gamma, beta, log k)} (Weibull), \eqn{(\gamma, \beta)}{(gamma, beta)}
#' (exponential,
#' \eqn{k = 1}) or \eqn{(\gamma, \beta, \log\sigma)}{(gamma, beta,
#' log sigma)} (lognormal). The Weibull densities are
#' \eqn{\log f_i(t) = \log k - k\eta_i + (k - 1)\log t - (t /
#' \lambda_i)^k}{log f_i(t) = log k - k eta_i + (k - 1) log t - (t /
#' lambda_i)^k}, as R's `dweibull(t, shape = k, scale = lambda_i)` gives
#' them; the lognormal is `dlnorm(t, eta_i, sigma)`.
#'
#' \strong{Algorithm.} \eqn{\hat\theta}{theta_hat} maximises
#' \eqn{\ell}{l} above by BFGS on the inverse Hessian with the analytic
#' gradient and a backtracking (Armijo, constant \eqn{10^{-4}}{1e-4},
#' halving, at most 60 halvings) line search, from
#' \eqn{\gamma_0 = \operatorname{logit}(\min(0.95, \bar d + 0.05))}{gamma_0
#' = logit(min(0.95, dbar + 0.05))} with \eqn{\bar d}{dbar} the share failing,
#' \eqn{\beta_0}{beta_0} the mean log time of the failures, the slopes 0, and
#' \eqn{\log k = 0}{log k = 0} (Weibull) or \eqn{\log\sigma}{log sigma} the log
#' standard deviation (divisor the number of failures, at least
#' \eqn{10^{-2}}{0.01}) of the failures' log times (lognormal). It stops
#' when the largest gradient element is at most \eqn{10^{-8} (1 +
#' |\ell|)}{1e-8 (1 + |l|)}, when no step lowers \eqn{-\ell}{-l} even
#' down the gradient, or when three accepted steps in a row lower it by no
#' more than its rounding (all three count as converged, `conv = 1`), or
#' after `maxit` steps (`conv = 0`, the last point returned).
#'
#' \strong{Standard errors and intervals.} \eqn{\widehat{\mathrm{Var}}(\hat
#' \theta) = H^{-1}}{Var_hat(theta_hat) = H^-1}, \eqn{H} the Hessian of
#' \eqn{-\ell}{-l} at \eqn{\hat\theta}{theta_hat} by central differences
#' of the analytic gradient (step \eqn{10^{-5} \max(1,
#' |\hat\theta_k|)}{1e-5 max(1, |theta_k|)}), symmetrised; when it is not
#' positive definite every `se` is `NA`. Each row has the Wald interval
#' \eqn{\hat\theta_k \pm z_{1-\alpha/2}\, \mathrm{se}_k}{theta_k +/-
#' z_(1 - alpha/2) se_k} on the scale shown (the shape on the log scale),
#' \eqn{z = \hat\theta_k / \mathrm{se}_k}{z = theta_k / se_k} and the
#' two-sided normal \eqn{p = 2\Phi(-|z|)}{p = 2 Phi(-|z|)}, all
#' asymptotic. `aic` \eqn{= -2\ell + 2 m}{= -2 l + 2 m} with \eqn{m} the
#' number of parameters; `pfail` \eqn{= n^{-1} \sum_i
#' \hat\delta_i}{= mean of delta_i_hat}.
#'
#' \strong{Assumptions.} Censoring independent of the failure time given
#' \eqn{x_i}; the logistic and the chosen time distribution correct; the
#' same covariates in both parts. The share who never fail is identified
#' only by the plateau of the follow-up; with short follow-up the model
#' is weakly identified, and the Wald intervals (especially for
#' \eqn{\gamma}{gamma}) can be far from their nominal coverage. Times must be
#' positive, `event` must contain both failures and censored times, and
#' the model is refused when the likelihood is not finite at the start.
#'
#' @param time The time each person was followed to failure or to the end
#'   of follow-up: positive numbers.
#' @param event Whether each time is a failure (1 or `TRUE`) or the end of
#'   follow-up (0 or `FALSE`); failures and censored times both.
#' @param x `NULL` (the default: the intercepts alone) or the covariates
#'   of both parts: a numeric matrix, a data frame or list of numeric
#'   columns, or one numeric vector, one row per person.
#' @param dist The time to failure: `"weibull"`, `"exp"` or `"lognormal"`
#'   (default `"weibull"`).
#' @param maxit The quasi-Newton steps: one whole number from 1 (default 500).
#' @inheritParams apcie
#' @return An object of class `spcure`, a list: `coef`, one row per
#'   parameter (`part`: `"fail"`, `"time"` or `"shape"`; `term`, `est`,
#'   `se`, `lo`, `hi`, `z`, `p`); `fit`, a named vector (`loglik`, `aic`,
#'   `iter`, `conv` (1 when converged), `pfail`); `dist`; and `n`.
#' @references
#'   Schmidt, P. and Witte, A. D. (1989). Predicting criminal recidivism
#'   using 'split population' survival time models. *Journal of
#'   Econometrics*, 40(1), 141-159. \doi{10.1016/0304-4076(89)90034-1}
#'
#'   Maltz, M. D. (1984). *Recidivism*. Academic Press, Orlando.
#' @seealso [kmrec()] for the Kaplan-Meier curve.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(10)
#' n <- 600
#' prior <- rbinom(n, 1, 0.4)
#' fail <- rbinom(n, 1, plogis(-0.5 + 1.2 * prior))
#' tt <- ifelse(fail == 1, rweibull(n, 1.3, 300), Inf)
#' cens <- runif(n, 365, 1500)
#' r <- spcure(pmin(tt, cens), as.numeric(tt <= cens), data.frame(prior))
#' r
#' @export
spcure <- function(
  time,
  event,
  x = NULL,
  dist = "weibull",
  level = 0.95,
  maxit = 500
) {
  .Call(C_clab_r_spcure, time, event, x, dist, level, maxit)
}

#' @export
print.spcure <- function(x, ...) {
  f <- x[["fit"]]
  cat(
    "spcure: ",
    x[["n"]],
    " people, ",
    x[["dist"]],
    " times; share who would ",
    "ever fail ",
    format(signif(f[["pfail"]], 4)),
    "; log-likelihood ",
    format(signif(f[["loglik"]], 6)),
    if (f[["conv"]] != 1) " (not converged)",
    "\n",
    sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  invisible(x)
}
