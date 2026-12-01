#' ETAS: a self-exciting process with marks and the Omori law
#'
#' Asks whether larger or more serious events (a magnitude, the number of
#' victims, the severity of an incident) set off more events after them,
#' and how slowly that effect fades. Fits the temporal epidemic-type
#' aftershock sequence (ETAS) model of Ogata (1988) to event times with
#' marks: \deqn{\lambda(t) = \mu + K \sum_{t_j < t} e^{\alpha (m_j - m_0)}
#' (t - t_j + c)^{-p},}{lambda(t) = mu + K sum_(t_j < t) exp(alpha (m_j -
#' m0)) (t - t_j + c)^(-p),} with \eqn{\mu}{mu} the background rate per unit
#' of time, \eqn{K} the productivity, \eqn{m_j} the mark of event \eqn{j},
#' \eqn{m_0} the reference mark (`m0`), \eqn{\alpha}{alpha} the gain in
#' triggering per unit of mark, and \eqn{c > 0} and \eqn{p > 1} the offset
#' and power of the decay. So bigger events trigger more, and the
#' triggering decays as a power of the time since (the modified Omori
#' law). Without marks, or with constant ones, \eqn{\alpha}{alpha} is fixed at 0
#' and the model is a Hawkes process with a Lomax kernel (that of
#' [hwkfit()] with shape \eqn{p - 1} and scale \eqn{c}).
#'
#' The log-likelihood over `[0, hor]` is \deqn{\ell = \sum_i \log
#' \lambda(t_i) - \mu\, \mathrm{hor} - K \sum_j e^{\alpha (m_j - m_0)}
#' \frac{c^{-(p-1)} - (\mathrm{hor} - t_j + c)^{-(p-1)}}{p - 1};}{l =
#' sum_i log lambda(t_i) - mu hor - K sum_j exp(alpha (m_j - m0)) (c^(-(p -
#' 1)) - (hor - t_j + c)^(-(p - 1))) / (p - 1);} it is maximised with its
#' analytic gradient by BFGS over the logarithms of \eqn{\mu}{mu}, \eqn{K},
#' \eqn{c} and \eqn{p - 1} (and \eqn{\alpha}{alpha} itself), from two starts or
#' `start`; standard errors from the numerical Hessian of the gradient.
#' `aic` is \eqn{-2\ell + 2q}{-2 l + 2 q}, with \eqn{q} = 5 parameters,
#' or 4 when \eqn{\alpha}{alpha} is fixed. `branch` is the branching ratio
#' \deqn{K \, \overline{e^{\alpha (m - m_0)}} \, \frac{c^{1 - p}}{p -
#' 1},}{K mean(exp(alpha (m - m0))) c^(1 - p) / (p - 1),} the mean number
#' of events each event triggers, with the mean taken over the observed
#' marks; below 1 the process is stable, at 1 or above it explodes.
#' Events at one instant do not excite each other: the sum runs over
#' strictly earlier events; tied times are warned about.
#'
#' On data with little power-law tail the likelihood rises towards the
#' exponential limit of the kernel (`c` and `p` growing together): the
#' fit then stops with `conv` `FALSE`, and [hwkfit()]'s exponential
#' kernel is the better model. The fit describes the timing of recorded
#' events; it does not say which event caused which, and a branching
#' ratio near 1 can also come from a trend or season the constant
#' \eqn{\mu}{mu} leaves out.
#'
#' Errors: fewer than 10 times, times not sorted or outside `[0, hor]`, a
#' non-finite mark, `mag` of another length than `times`, a `start` with
#' `mu`, `k` or `c` not above 0, `p` not above 1 or `alpha` not finite.
#'
#' The Omori kernel is the branching ratio times a Lomax density:
#' `proof("etasf")`.
#'
#' @section Setting and notation:
#' Events \eqn{i = 1, \dots, n}{i = 1, ..., n} at times \eqn{t_i} with
#' marks \eqn{m_i}; \eqn{\lambda(t)}{lambda(t)}, \eqn{\mu}{mu}, \eqn{K},
#' \eqn{\alpha}{alpha}, \eqn{c}, \eqn{p}, \eqn{m_0} as above; \eqn{q} the
#' parameters, \eqn{\ell}{l} the log-likelihood.
#'
#' @section Algorithm:
#' The likelihood and its gradient by a direct sum over earlier events
#' (\eqn{O(n^2)}); BFGS from two starts (or `start`), the better kept;
#' standard errors from the numerical Hessian of the analytic gradient.
#'
#' @section Assumptions:
#' The events follow the ETAS process on the window (constant background,
#' the Omori decay, the exponential mark effect), started empty; the
#' standard errors are large-sample.
#'
#' @param times Event times: numbers sorted in `[0, hor]`, at least 10.
#' @inheritParams hwksim
#' @param mag `NULL` or the mark of each event: finite numbers.
#' @param m0 `NULL` (the least mark) or the reference mark: one number.
#' @param start `NULL` or the starting `mu`, `k`, `alpha`, `c` and `p`.
#' @inheritParams hwkfit
#' @return An object of class `etasf`, a list: `par`, `se` and `cov` of
#'   (`mu`, `k`, `alpha`, `c`, `p`; `alpha`'s are `NA` when it is fixed);
#'   `loglik`, `aic`; `branch`; `conv`, `iter`; `afree`, whether `alpha`
#'   was estimated; `n` and `hor`.
#' @references
#'   Ogata, Y. (1988). Statistical models for earthquake occurrences and
#'   residual analysis for point processes. *Journal of the American
#'   Statistical Association*, 83(401), 9-27.
#'   \doi{10.1080/01621459.1988.10478560}
#' @seealso [hwkfit()], [mvhwk()], [sthwk()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- hwksim(c(log(0.3), 0.5, 0.6, 1), 800, kernel = "lomax", seed = 5)
#' etasf(x$t, 800)
#' @export
etasf <- function(times, hor, mag = NULL, m0 = NULL, start = NULL,
                  maxit = 500) {
  .Call(C_clab_r_etasf, times, hor, mag, m0, start, maxit)
}

#' @export
print.etasf <- function(x, ...) {
  cat("etasf: ", x[["n"]], " events in [0, ", format(x[["hor"]]), "]",
      if (!x[["afree"]]) "; no marks, alpha fixed at 0", "\n", sep = "")
  print(data.frame(est = x[["par"]], se = x[["se"]]))
  cat("branching ratio ", format(x[["branch"]]), "; log-likelihood ",
      format(x[["loglik"]]), ", AIC ", format(x[["aic"]]), "\n", sep = "")
  invisible(x)
}

#' Multivariate Hawkes process: types that excite each other
#'
#' Asks whether events of one kind raise the rate of events of another
#' kind soon after (retaliation between gangs, one crime type leading to
#' another). Fits a multivariate Hawkes process with exponential kernels
#' to event times of several types (offence types, gangs, areas):
#' \deqn{\lambda_c(t) = \mu_c + \beta \sum_l A_{cl} \sum_{t_j < t, \,
#' \mathrm{type}_j = l} e^{-\beta (t - t_j)},}{lambda_c(t) = mu_c + beta
#' sum_l A_cl sum_(t_j < t, type_j = l) exp(-beta (t - t_j)),} with
#' \eqn{\mu_c}{mu_c} the background rate of type \eqn{c}, \eqn{\beta}{beta} the
#' decay
#' rate shared by all pairs, and \eqn{A_{cl}} the expected number of events
#' of type \eqn{c} triggered by one event of type \eqn{l}. The
#' log-likelihood over `[0, hor]` is \deqn{\ell = \sum_i \log
#' \lambda_{c_i}(t_i) - \mathrm{hor} \sum_c \mu_c - \sum_j \sum_c
#' A_{c\,l_j} \big(1 - e^{-\beta (\mathrm{hor} - t_j)}\big),}{l = sum_i
#' log lambda_(c_i)(t_i) - hor sum_c mu_c - sum_j sum_c A_(c, l_j) (1 -
#' exp(-beta (hor - t_j))),} with \eqn{c_i} and \eqn{l_j} the types of
#' events \eqn{i} and \eqn{j}. The rates, the matrix and the shared decay
#' `beta` (or a given one) are fitted by maximum likelihood with the
#' analytic gradient (Ozaki's recursion, O(n k)) by BFGS over their
#' logarithms, from \eqn{\mu_c = n_c / (2\, \mathrm{hor})}{mu_c = n_c /
#' (2 hor)} (\eqn{n_c} the events of type \eqn{c}), every \eqn{A_{cl} =
#' 0.1} and \eqn{\beta = n / \mathrm{hor}}{beta = n / hor}, or from
#' `start`. Standard errors come from the numerical Hessian. `aic` is
#' \eqn{-2\ell + 2q}{-2 l + 2 q}, with \eqn{q = k + k^2}{q = k + k^2}
#' parameters plus one when `beta` is estimated. The process is
#' stationary when the spectral radius `rad` of \eqn{A} (its largest
#' eigenvalue, found by power iteration) is below 1; with one type it is
#' the exponential process of [hwkfit()] with `eta` \eqn{= A}. Events at
#' one instant do not excite each other.
#'
#' An entry of \eqn{A} is a pattern in the timing of recorded events: it
#' does not show that events of one type cause those of another, and a
#' shared trend or season (both types rising in summer) can show up as
#' mutual excitation.
#'
#' Errors: fewer than 10 times, times not sorted or outside `[0, hor]`,
#' more than 10 types, a `beta` not above 0, a `start` with a value not
#' above 0.
#'
#' @section Setting and notation:
#' Events \eqn{i} at times \eqn{t_i} of types \eqn{c_i \in \{1, \dots,
#' k\}}{c_i in {1, ..., k}}; \eqn{\mu_c}{mu_c}, \eqn{A = (A_{cl})}{A},
#' \eqn{\beta}{beta}, \eqn{n_c} as above; `rad` the spectral radius of
#' \eqn{A}.
#'
#' @section Assumptions:
#' A multivariate Hawkes process with exponential kernels of one shared
#' decay and constant backgrounds, on the window, started empty;
#' stationarity needs `rad` below 1. Standard errors are large-sample.
#'
#' @param type The type of each event: labels, at most 10 types.
#' @inheritParams hwksim
#' @inheritParams etasf
#' @param beta `NULL` to estimate the decay, or a given one: one positive
#'   number.
#' @param start `NULL` or the starting parameters in the order of `par`
#'   (positive).
#' @param maxit The most BFGS steps: one whole number from 1. Default 500.
#' @return An object of class `mvhwk`, a list: `par`, `se` and `cov` (named
#'   `mu.<type>`, `a.<to>.<from>`, `beta`); `mu`, the rates; `a`, the
#'   matrix (rows the triggered type, columns the triggering type);
#'   `beta`; `rad`; `loglik`, `aic`; `conv`, `iter`; `n` and `hor`.
#' @references
#'   Hawkes, A. G. (1971). Spectra of some self-exciting and mutually
#'   exciting point processes. *Biometrika*, 58(1), 83-90.
#'   \doi{10.1093/biomet/58.1.83}
#'
#'   Linderman, S. W. and Adams, R. P. (2014). Discovering latent network
#'   structure in point process data. *Proceedings of the 31st
#'   International Conference on Machine Learning*, 32(2), 1413-1421.
#'   <https://proceedings.mlr.press/v32/linderman14.html>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' a <- hwksim(c(log(0.3), 0.3, 1), 400, seed = 1)
#' b <- hwksim(c(log(0.2), 0.4, 1), 400, seed = 2)
#' d <- rbind(data.frame(t = a$t, type = "a"), data.frame(t = b$t, type = "b"))
#' d <- d[order(d$t), ]
#' mvhwk(d$t, d$type, 400)
#' @export
mvhwk <- function(times, type, hor, beta = NULL, start = NULL, maxit = 500) {
  .Call(C_clab_r_mvhwk, times, type, hor, beta, start, maxit)
}

#' @export
print.mvhwk <- function(x, ...) {
  cat("mvhwk: ", x[["n"]], " events of ", length(x[["mu"]]),
      " types; beta ", format(x[["beta"]]), ", spectral radius ",
      format(x[["rad"]]), "\nbackground rates:\n", sep = "")
  print(x[["mu"]])
  cat("excitation (row: triggered, column: triggering):\n")
  print(x[["a"]])
  invisible(x)
}

#' Space-time Hawkes process
#'
#' Asks whether crimes come in near-repeat clusters: whether one event
#' raises the rate of events close to it in space and soon after it.
#' Fits the self-exciting point process of crime in space and time of
#' Mohler et al. (2011): \deqn{\lambda(t, x, y) = \mu + \eta \sum_{t_j <
#' t} \beta e^{-\beta (t - t_j)} \phi_\sigma(x - x_j, y - y_j),}{lambda(t,
#' x, y) = mu + eta sum_(t_j < t) beta exp(-beta (t - t_j)) phi_sigma(x -
#' x_j, y - y_j),} with \eqn{\phi_\sigma(u, v) = e^{-(u^2 + v^2) / (2
#' \sigma^2)} / (2 \pi \sigma^2)}{phi_sigma(u, v) = exp(-(u^2 + v^2) / (2
#' sigma^2)) / (2 pi sigma^2)} the circular normal density: a constant
#' background \eqn{\mu}{mu} per unit area and time over the window and, after
#' each event, `eta` expected offspring at exponential lags (rate `beta`)
#' and normal offsets (standard deviation `sigma`, in the units of `x` and
#' `y`). The log-likelihood is \deqn{\ell = \sum_i \log \lambda(t_i, x_i,
#' y_i) - \mu\, \mathrm{hor}\, |W| - \eta \sum_j \big(1 - e^{-\beta
#' (\mathrm{hor} - t_j)}\big),}{l = sum_i log lambda(t_i, x_i, y_i) - mu
#' hor |W| - eta sum_j (1 - exp(-beta (hor - t_j))),} with \eqn{|W|} the
#' area of the window (`area`): it takes the spatial kernel's mass as 1
#' inside the window (events near its edge lose a little offspring mass
#' outside). It is maximised with its analytic gradient by BFGS over the
#' logarithms of `mu`, `beta`, `sigma` and the logit of `eta` (so a fit
#' has `0 < eta < 1`), from two starts or `start`; standard errors from
#' the numerical Hessian; `aic` is \eqn{-2\ell + 8}{-2 l + 8} (four
#' parameters). With `par` nothing is fitted: the log-likelihood is
#' evaluated there. `at` gives the conditional intensity at query points,
#' from the events strictly before each. [hwksim()] simulates from a fit.
#' Events at one instant do not excite each other.
#'
#' The intensity at a place is an expected rate of recorded events, a
#' screen for where to look; it is not a statement about any person, and
#' it inherits the gaps and biases of the records it was fitted to.
#'
#' Errors: fewer than 10 times, times not sorted or outside `[0, hor]`,
#' places not finite, an event outside `win`, all events on a line
#' without `win`, `at` without columns `t`, `x` and `y` of one length,
#' `par` or `start` with `mu`, `beta` or `sigma` not above 0 (or a
#' `start` with `eta` not below 1).
#'
#' @section Setting and notation:
#' Events \eqn{i} at times \eqn{t_i} and places \eqn{(x_i, y_i)} in the
#' window \eqn{W} of area \eqn{|W|}; \eqn{\mu}{mu}, \eqn{\eta}{eta},
#' \eqn{\beta}{beta}, \eqn{\sigma}{sigma} as above.
#'
#' @section Assumptions:
#' The space-time Hawkes process with a constant background, exponential
#' lags and circular normal offsets, the offspring mass taken as 1 inside
#' the window (an edge approximation); standard errors are large-sample.
#'
#' @param x,y The places of the events: finite numbers in planar units.
#' @param hor The end of the window in time: one positive number.
#' @param win `NULL` (the events' bounding box) or the rectangle
#'   `c(xmin, xmax, ymin, ymax)` holding every event.
#' @param par `NULL` to fit, or the parameters `mu`, `eta`, `beta`,
#'   `sigma` at which to evaluate.
#' @param at `NULL` or query points: a data frame or list with `t`, `x`
#'   and `y`.
#' @param start `NULL` or the starting parameters, as `par`.
#' @inheritParams etasf
#' @inheritParams hwkfit
#' @return An object of class `sthwk`, a list: `par`, `se` and `cov`
#'   (`mu`, `eta`, `beta`, `sigma`); `loglik`, `aic`; `conv`, `iter`;
#'   `fit` (`FALSE` when `par` was given); `n`, `hor`, `win`, `area`; and
#'   `lam`, the intensities at `at` (`NULL` without it).
#' @references
#'   Mohler, G. O., Short, M. B., Brantingham, P. J., Schoenberg, F. P. and
#'   Tita, G. E. (2011). Self-exciting point process modeling of crime.
#'   *Journal of the American Statistical Association*, 106(493), 100-108.
#'   \doi{10.1198/jasa.2011.ap09546}
#'
#'   Reinhart, A. (2018). A review of self-exciting spatio-temporal point
#'   processes and their applications. *Statistical Science*, 33(3),
#'   299-318. \doi{10.1214/17-STS629}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- hwksim(c(log(0.02), 0.5, 1), 100, win = c(0, 10, 0, 10),
#'             sigma = 0.3, seed = 3)
#' f <- sthwk(s$t, s$x, s$y, 100, win = c(0, 10, 0, 10))
#' f
#' sthwk(s$t, s$x, s$y, 100, win = c(0, 10, 0, 10), par = f$par,
#'       at = data.frame(t = 50, x = 5, y = 5))$lam
#' @export
sthwk <- function(
  times,
  x,
  y,
  hor,
  win = NULL,
  par = NULL,
  at = NULL,
  start = NULL,
  maxit = 500
) {
  .Call(C_clab_r_sthwk, times, x, y, hor, win, par, at, start, maxit)
}

#' @export
print.sthwk <- function(x, ...) {
  cat("sthwk: ", x[["n"]], " events in [0, ", format(x[["hor"]]),
      "] over an area of ", format(x[["area"]]),
      if (!x[["fit"]]) "; evaluated at the given parameters", "\n",
      sep = "")
  print(data.frame(est = x[["par"]], se = x[["se"]]))
  cat("log-likelihood ", format(x[["loglik"]]), "\n", sep = "")
  invisible(x)
}
