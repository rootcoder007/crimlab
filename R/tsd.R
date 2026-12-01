# Counts over time and across categories: thin wrappers over the kernels
# of src/tsd.cpp (src/svk.h).

#' ARIMA(1,1,1) forecast of a count series
#'
#' Fits ARIMA(1,1,1) to a series of counts (monthly incidents, calls for
#' service, admissions) by exact maximum likelihood, the Kalman filter on
#' the state-space form with the conditional-sum-of-squares fit as its
#' start, as [stats::arima()] does by default, and forecasts `h` periods
#' ahead with their standard errors. The model, with \eqn{B} the backshift
#' operator and \eqn{\varepsilon_t}{e_t} white noise of variance
#' \eqn{\sigma^2}{sigma2}, is
#' \deqn{(1 - \phi B)(1 - B) y_t = (1 + \theta B) \varepsilon_t,}{(1 - phi
#'   B)(1 - B) y_t = (1 + theta B) e_t,}
#' with no mean (the series is differenced), `ar1` \eqn{= \phi}{= phi} and
#' `ma1` \eqn{= \theta}{= theta}. AIC is \eqn{-2 \log L + 2(k + 1)}{-2 log L
#' + 2 (k + 1)}; BIC is \eqn{\mathrm{AIC} + (k + 1)(\log n - 2)}{AIC + (k +
#' 1)(log n - 2)}, that is \eqn{-2 \log L + (k + 1) \log n}{-2 log L + (k +
#' 1) log n}, with \eqn{k} the ARMA coefficients. A forecast interval
#' \eqn{\hat y \pm 1.96\, \mathrm{se}}{fc +/- 1.96 se} treats the counts as
#' Gaussian; for small counts it can run below 0, and it does not include
#' the error in the estimated coefficients.
#'
#' Errors: `y` with fewer than 24 values or not finite; `h` not a whole
#' number from 1 to \eqn{2^{26}}{2^26}; a series that is constant once
#' differenced; a fit that fails.
#'
#' @details
#' \strong{Notation.} Counts \eqn{y_1, \dots, y_n}{y_1, ..., y_n};
#' \eqn{\phi}{phi}, \eqn{\theta}{theta}, \eqn{\sigma^2}{sigma2} as above;
#' \eqn{L} the exact Gaussian likelihood of the differenced series.
#'
#' \strong{Algorithm.} A conditional-sum-of-squares fit gives the start;
#' the exact likelihood is then maximised with the Kalman filter on the
#' state-space form, as `stats::arima(method = "CSS-ML")`; forecasts and
#' their standard errors come from the filter's predictions.
#'
#' \strong{Assumptions.} A stationary, invertible ARMA(1,1) after one
#' difference, with Gaussian white noise; counts treated as continuous.
#'
#' @param y The counts, in time order, 24 at least.
#' @param h The periods to forecast, at most 67108864 (2^26). Default 12.
#' @return A list of class `arimfc`: `fc` and `se` (forecasts and their
#'   standard errors), `coef` (ar1, ma1), `sigma2`, `aic`, `bic` and `n`.
#' @references Box, G. E. P. and Jenkins, G. M. (1970). *Time Series
#'   Analysis: Forecasting and Control*. Holden-Day.
#'
#'   Gardner, G., Harvey, A. C. and Phillips, G. D. A. (1980). Algorithm
#'   AS 154: an algorithm for exact maximum likelihood estimation of
#'   autoregressive-moving average models by means of Kalman filtering.
#'   *Journal of the Royal Statistical Society C*, 29(3), 311-322.
#'   \doi{10.2307/2346910}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 48 simulated months of counts
#' set.seed(1)
#' y <- rpois(48, 50 + 10 * sin(1:48 / 6))
#' arimfc(y, h = 6)$fc
#' @family counts over time
#' @export
arimfc <- function(y, h = 12) .sv("arimfc", list(y = y, h = h), "tsfit")

#' Seasonal ARIMA forecast with a hold-out check
#'
#' Fits SARIMA\eqn{(p,d,q)(P,D,Q)_s} (by the method of [arimfc()]) to
#' all but the last `h` values of a count series, forecasts those `h`,
#' and scores the forecasts against them: the mean absolute percentage
#' error (each error over the larger of the count and 1) and the root
#' mean square error. The model must difference the series once at
#' least (`order[2]` or `seasonal[2]` above 0), so it has no mean:
#' \deqn{\phi(B) \Phi(B^s) (1 - B)^d (1 - B^s)^D y_t = \theta(B)
#'   \Theta(B^s) \varepsilon_t,}{phi(B) Phi(B^s) (1 - B)^d (1 - B^s)^D y_t =
#'   theta(B) Theta(B^s) e_t,}
#' with \eqn{\phi}{phi}, \eqn{\theta}{theta}, \eqn{\Phi}{Phi},
#' \eqn{\Theta}{Theta} polynomials of degrees \eqn{p, q, P, Q}. With
#' \eqn{a_i} the held-out counts and \eqn{f_i} their forecasts,
#' \deqn{\mathrm{MAPE} = \frac{100}{h} \sum_i \frac{|a_i - f_i|}{\max(a_i,
#'   1)}, \qquad \mathrm{RMSE} = \sqrt{\frac{1}{h} \sum_i (a_i -
#'   f_i)^2};}{mape = 100 / h sum |a_i - f_i| / max(a_i, 1), rmse =
#'   sqrt(mean((a_i - f_i)^2));}
#' AIC and BIC are those of [arimfc()] on the training values. One
#' hold-out of \eqn{h} values is a rough guide to accuracy, not a
#' guarantee.
#'
#' Errors: `y` with fewer than 36 values, or fewer than 24 before the last
#' `h`; a seasonal period below 1; no differencing; orders that are not
#' whole numbers from 0; a fit that fails.
#'
#' @details
#' \strong{Notation.} As above: orders \eqn{(p, d, q)(P, D, Q)_s}, the
#' last \eqn{h} values held out.
#'
#' \strong{Algorithm.} The fit of [arimfc()] on the training values, the
#' \eqn{h}-step forecast, then the two scores in closed form.
#'
#' \strong{Assumptions.} Those of the SARIMA model with Gaussian noise;
#' one hold-out window.
#'
#' @param y The counts, in time order, 36 at least.
#' @param h The values held out (default 12).
#' @param order \eqn{(p, d, q)} (default `c(1, 1, 1)`).
#' @param seasonal \eqn{(P, D, Q, s)}, \eqn{s} the period (12 for
#'   months). Default `c(0, 1, 1, 12)`.
#' @return A list of class `sarfc`: `fc`, `actual`, `coef`, `aic`, `bic`
#'   (with the training length), `mape` (percent), `rmse` and `ntrain`.
#' @references Box, G. E. P. and Jenkins, G. M. (1970). *Time Series
#'   Analysis: Forecasting and Control*. Holden-Day.
#'
#'   Gardner, G., Harvey, A. C. and Phillips, G. D. A. (1980). Algorithm
#'   AS 154: an algorithm for exact maximum likelihood estimation of
#'   autoregressive-moving average models by means of Kalman filtering.
#'   *Journal of the Royal Statistical Society C*, 29(3), 311-322.
#'   \doi{10.2307/2346910}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- rpois(60, 50 + 10 * sin(2 * pi * (1:60) / 12))
#' sarfc(y, h = 6)[c("mape", "rmse")]
#' @family counts over time
#' @export
sarfc <- function(y, h = 12, order = c(1, 1, 1), seasonal = c(0, 1, 1, 12)) {
  .sv("sarfc", list(y = y, h = h, order = order, seasonal = seasonal),
      "tsfit")
}

#' Correlation of counts per unit between categories
#'
#' Counts the events of each category (offence type, call type) by unit
#' (neighbourhood, beat, district), over the union of the units with a 0
#' where a category has none, and gives the Pearson correlations of those
#' counts between every pair of categories: whether the same places score
#' high on both.
#'
#' With \eqn{c_{up}}{c_up} the count of category \eqn{p} in unit \eqn{u}
#' of \eqn{U} units and \eqn{\bar c_p}{cbar_p} its mean over the units,
#' \deqn{r_{pq} = \frac{\sum_u (c_{up} - \bar c_p)(c_{uq} - \bar
#'   c_q)}{\sqrt{\sum_u (c_{up} - \bar c_p)^2 \sum_u (c_{uq} - \bar
#'   c_q)^2}}.}{r_pq = sum_u (c_up - cbar_p)(c_uq - cbar_q) / sqrt(sum_u (c_up
#'   - cbar_p)^2 sum_u (c_uq - cbar_q)^2).}
#' Only units with at least one event of some category enter, so a place
#' with no event of any kind does not count. Larger units have more of
#' everything, which makes the correlations positive; divide by a
#' population or area first when that is not the question. No test is
#' given: counts of events by place are not independent.
#'
#' Errors: `units` not a named list of two categories at least, of
#' character vectors; fewer than two units in all.
#'
#' @details
#' \strong{Notation.} Units \eqn{u = 1, \dots, U}{u = 1, ..., U},
#' categories \eqn{p}, counts \eqn{c_{up}}{c_up} as above.
#'
#' \strong{Algorithm.} One tabulation of the units by category, then
#' Pearson's correlations in closed form (`NA` for a category whose
#' counts do not vary).
#'
#' \strong{Assumptions.} Descriptive only (no test, as said above).
#'
#' @param units A named list, one element per category: the unit of each
#'   event (`NA` dropped).
#' @return A list of class `catcor`: `r` (categories by categories, `NA`
#'   for a category of one count everywhere), `counts` (units by
#'   categories), `units` and `cats` (sorted).
#' @references Pearson, K. (1896). Mathematical contributions to the
#'   theory of evolution. III. Regression, heredity, and panmixia.
#'   *Philosophical Transactions of the Royal Society A*, 187, 253-318.
#'   \doi{10.1098/rsta.1896.0007}
#'
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated events of three categories in 20 areas
#' set.seed(1)
#' a <- sprintf("%02d", 1:20)
#' u <- list(theft = sample(a, 200, TRUE), assault = sample(a, 80, TRUE),
#'           fraud = sample(a, 50, TRUE))
#' catcor(u)$r
#' @family counts over time
#' @export
catcor <- function(units) {
  if (!is.list(units)) {
    stop("catcor: `units` must be a named list of categories.", call. = FALSE)
  }
  u <- lapply(units, function(e) as.character(e[!is.na(e)]))
  r <- .sv("catcor", list(units = u), "tsfit")
  dimnames(r$r) <- list(r$cats, r$cats)
  dimnames(r$counts) <- list(r$units, r$cats)
  r
}

#' Ornstein-Uhlenbeck (Langevin) fit and simulation of a count series
#'
#' Treats a daily count series as a noisy mean-reverting intensity,
#' \deqn{dX_t = \theta (\mu - X_t)\, dt + \sigma\, dW_t,}{dX_t = theta (mu
#'   - X_t) dt + sigma dW_t,}
#' with \eqn{W} a Wiener process. \eqn{\theta}{theta}, \eqn{\mu}{mu} and
#' \eqn{\sigma}{sigma} come from the least-squares line \eqn{y_{t+1} - y_t
#' = a + b y_t}{y_(t+1) - y_t = a + b y_t}: \eqn{\theta = -b}{theta = -b}
#' (at least \eqn{10^{-6}}{1e-6}), \eqn{\mu = -a/b}{mu = -a / b}, and
#' \eqn{\sigma}{sigma} the residual standard error of that regression,
#' \eqn{\hat\sigma^2 = \sum_t \hat e_t^2 / (n - 3)}{sigma^2 = sum e_t^2 /
#' (n - 3)} with \eqn{n} the length of `y`: the regression has \eqn{n - 1}
#' pairs and estimates two coefficients, \eqn{a} and \eqn{b}, so its
#' residuals have \eqn{n - 3} degrees of freedom (as `lm()` gives;
#' \eqn{\mu}{mu} and \eqn{\theta}{theta} are functions of \eqn{a} and
#' \eqn{b}, not further parameters of the regression). With three values the fit
#' is exact and \eqn{\sigma = 0}{sigma = 0}. The time step of `y` is taken as 1.
#' The paths follow the Euler-Maruyama scheme (Kloeden and Platen 1992)
#' \deqn{X_{k+1} = X_k + \theta (\mu - X_k) \Delta + \sigma \sqrt\Delta\,
#'   Z_k,}{X_(k+1) = X_k + theta (mu - X_k) dt + sigma sqrt(dt) Z_k,}
#' \eqn{\Delta}{dt} = `dt`, \eqn{Z_k} standard normal, from the last value:
#' each path takes \eqn{m = \max(1, \lfloor \mathrm{days} / \Delta
#' \rfloor)}{m = max(1, floor(days / dt))} steps and has \eqn{m + 1}
#' points, the first the last value of `y`, the last at time
#' \eqn{m \Delta}{m dt} (`days` when `dt` divides it). `halflife`
#' is \eqn{\log 2 / \theta}{log 2 / theta}, the time for a gap from
#' \eqn{\mu}{mu} to halve. Draws come from `seed`, as [set.seed()] takes
#' it. The model is a smooth stand-in for a count: paths can go below 0,
#' and the quantiles are a spread of plausible levels, not a forecast
#' interval with a stated coverage.
#'
#' Errors: `y` with fewer than three values or not finite; `npath` not a
#' whole number from 1; `days` outside 0 to \eqn{10^7}{1e7}; `dt` not
#' positive; `npath` times the steps above \eqn{10^8}{1e8}.
#'
#' @details
#' \strong{Notation.} Values \eqn{y_t}, \eqn{t = 1, \dots, n}{t = 1, ...,
#' n}; \eqn{a}, \eqn{b} the least-squares line above; \eqn{X} a path.
#'
#' \strong{Algorithm.} Closed-form fit; `npath` Euler-Maruyama paths with
#' normal draws from R's generator after `set.seed(seed)`; the quantiles
#' of the path values at the last time.
#'
#' \strong{Assumptions.} A linear mean reversion with constant noise,
#' the discretely observed series approximated by its Euler step at unit
#' time; a stand-in for a count, as said above.
#'
#' @param y The counts, in time order, three at least.
#' @param npath The paths (default 100).
#' @param days The horizon, in the time unit of `y` (default 365).
#' @param dt The step (default 1).
#' @inheritParams bamscl
#' @return A list of class `ousim`: `theta`, `mu`, `sigma`, `halflife`
#'   (\eqn{\log 2 / \theta}{log(2) / theta}), `q` (the 5%, 50% and 95% points at
#'   the last time, `days`), `paths` (paths by the \eqn{m + 1} times) and `n`.
#' @references Uhlenbeck, G. E. and Ornstein, L. S. (1930). On the theory
#'   of the Brownian motion. *Physical Review*, 36(5), 823-841.
#'   \doi{10.1103/PhysRev.36.823}
#'
#'   Kloeden, P. E. and Platen, E. (1992). *Numerical Solution of
#'   Stochastic Differential Equations*. Springer.
#'   \doi{10.1007/978-3-662-12616-5}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- rpois(200, 20)
#' ousim(y, npath = 20, days = 30)$q
#' @family counts over time
#' @export
ousim <- function(y, npath = 100, days = 365, dt = 1, seed = 42) {
  .sv("ousim", list(y = y, npath = npath, days = days, dt = dt, seed = seed),
      "tsfit")
}

#' Fokker-Planck evolution of a count density
#'
#' The density of the Ornstein-Uhlenbeck process fitted as in [ousim()],
#' evolved by the Fokker-Planck equation \eqn{\partial_t p = -\partial_x
#' (\theta (\mu - x) p) + \frac{1}{2} \sigma^2 \partial_x^2 p}{dp/dt = -d/dx
#' (theta (mu - x) p) + (1/2) sigma^2 d^2p/dx^2}. The scheme is explicit and
#' conservative on `ngrid` points \eqn{x_i} from 0 to 1.5 times the largest
#' count plus 1 (step \eqn{\Delta}{d}): the flux between neighbours is
#' \deqn{F_{i+1/2} = v_{i+1/2} \frac{p_i + p_{i+1}}{2} - \frac{\sigma^2}{2}
#'   \frac{p_{i+1} - p_i}{\Delta}, \qquad v_{i+1/2} = \theta \left(\mu -
#'   \frac{x_i + x_{i+1}}{2}\right),}{F = v (p_i + p_(i+1)) / 2 - (sigma^2
#'   / 2) (p_(i+1) - p_i) / d, v = theta (mu - (x_i + x_(i+1)) / 2),}
#' none flows through the edges, and \eqn{p_i} changes by
#' \eqn{-h (F_{i+1/2} - F_{i-1/2}) / \Delta}{-h (F_(i+1/2) - F_(i-1/2)) /
#' d}. Each of the `nstep` steps of 0.05 is taken in the fewest equal
#' sub-steps \eqn{h} that keep \eqn{\sigma^2 h / (2 \Delta^2)}{sigma^2 h /
#' (2 d^2)} and \eqn{\max |v| h / \Delta}{max |v| h / d} at or below 0.4,
#' within the stability limit of the explicit scheme (Press et al. 2007,
#' section 20.2). The density is kept non-negative and integrates to 1
#' (\eqn{\sum_i p_i \Delta = 1}{sum p_i d = 1}). It
#' starts as a normal curve at the last count with standard deviation
#' \eqn{\sigma + 1}{sigma + 1} and tends to the stationary normal density of
#' mean
#' \eqn{\mu}{mu} and variance \eqn{\sigma^2 / (2 \theta)}{sigma^2 / (2 theta)}
#' (`statvar`).
#' A grid so fine that the steps would exceed \eqn{10^{10}}{1e10} point
#' updates is refused.
#'
#' Errors: `y` with fewer than three values or not finite; `ngrid` not a
#' whole number from 3 to \eqn{2^{26}}{2^26}; `nstep` not a whole number
#' from 0.
#'
#' @details
#' \strong{Notation.} Grid points \eqn{x_i}, density values \eqn{p_i},
#' \eqn{\theta}{theta}, \eqn{\mu}{mu}, \eqn{\sigma}{sigma} as in
#' [ousim()].
#'
#' \strong{Algorithm.} The explicit conservative scheme above, `nstep`
#' steps of 0.05 in stable sub-steps.
#'
#' \strong{Assumptions.} Those of [ousim()]; the zero-flux edges and the
#' grid from 0 truncate the density.
#'
#' @inheritParams ousim
#' @param ngrid The grid points, at most 67108864 (2^26). Default 64.
#' @param nstep The steps (default 200).
#' @return A list of class `fpdens`: `theta`, `mu`, `sigma`, `grid`,
#'   `density`, `peak` (the grid point of the highest density) and
#'   `statvar`.
#' @references Risken, H. (1989). *The Fokker-Planck Equation*, 2nd ed.
#'   Springer. \doi{10.1007/978-3-642-61544-3}
#'
#'   Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P.
#'   (2007). *Numerical Recipes: The Art of Scientific Computing*, 3rd ed.
#'   Cambridge University Press.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' f <- fpdens(rpois(200, 20))
#' f$peak
#' @family counts over time
#' @export
fpdens <- function(y, ngrid = 64, nstep = 200) {
  .sv("fpdens", list(y = y, ngrid = ngrid, nstep = nstep), "tsfit")
}

#' Lotka-Volterra rates of a yearly count series
#'
#' Treats yearly counts as the prey \eqn{x(t)} and their three-year
#' trailing mean as a stand-in predator \eqn{y(t)} (an enforcement series
#' can take its place) in
#' \deqn{\dot x = \alpha x - \beta x y, \qquad \dot y = \delta x y - \gamma
#'   y:}{dx/dt = alpha x - beta x y, dy/dt = delta x y - gamma y:}
#' with \eqn{x_t = \max(c_t, 1)}{x_t = max(c_t, 1)}, \eqn{c_t} the count of
#' year \eqn{t}, \eqn{y_t} the mean
#' of \eqn{x_{t-2}, x_{t-1}, x_t}{x_(t-2), x_(t-1), x_t} (\eqn{x_t} itself
#' for the first two years), and \eqn{\mathrm{med}}{med} the median,
#' \deqn{\alpha = \mathrm{med}_t \log\frac{x_{t+1}}{x_t} + 0.05, \quad
#'   \gamma = -\mathrm{med}_t \log\frac{y_{t+1}}{y_t} + 0.05, \quad \beta =
#'   \frac{\alpha}{\mathrm{med}(y)}, \quad \delta =
#'   \frac{\gamma}{\mathrm{med}(x)},}{alpha = med log(x_(t+1) / x_t) + 0.05,
#'   gamma = -med log(y_(t+1) / y_t) + 0.05, beta = alpha / med(y), delta =
#'   gamma / med(x),}
#' and the linearised cycle has period \eqn{2\pi / \sqrt{\alpha\gamma}}{2
#' pi / sqrt(alpha gamma)} (D'Orsogna and Perc 2015, section 3.4), with
#' \eqn{\alpha\gamma}{alpha gamma} floored at \eqn{10^{-6}}{1e-6}. The
#' 0.05 offsets keep the rates positive; they are a convention, not
#' estimated. The rates describe the series; they are not a fitted
#' dynamical model, and the period is not a forecast of a turning point.
#'
#' Errors: `y` with fewer than five values or below 0; `year` of another length.
#'
#' @details
#' \strong{Notation.} Years \eqn{t}, \eqn{x_t}, \eqn{y_t} as above.
#'
#' \strong{Algorithm.} Closed form (medians of log ratios); no fit of the
#' differential equations is made.
#'
#' \strong{Assumptions.} None that would make the rates estimates of a
#' dynamical system: they are descriptive conventions, as said above.
#'
#' @param y The yearly counts (counts below 1 count as 1), five at least.
#' @param year `NULL` (default; the years are numbered 1, 2, ...) or the
#'   year of each count.
#' @return A list of class `lvfit`: `alpha`, `beta`, `gamma`, `delta`,
#'   `period`, `year`, `prey` and `pred`.
#' @references D'Orsogna, M. R. and Perc, M. (2015). Statistical physics
#'   of crime: a review. *Physics of Life Reviews*, 12, 1-21.
#'   \doi{10.1016/j.plrev.2014.11.001}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lvfit(c(410, 455, 430, 470, 520, 498, 515), year = 2017:2023)$period
#' @family counts over time
#' @export
lvfit <- function(y, year = NULL) {
  .sv("lvfit", list(y = y, year = year), "tsfit")
}
