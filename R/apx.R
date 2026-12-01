# Exposure and crime: counts by place and day against a daily exposure
# (air pollution, heat, noise), with the estimators and instruments of
# Bondy, Roth and Sager (2020) and Herrnstadt, Heyes, Muehlegger and
# Saberian (2019, 2021). The numerics are in src/apx.cpp and src/cnt.cpp;
# these wrappers check the arguments and build the results.

#' Poisson pseudo-maximum likelihood with absorbed fixed effects
#'
#' Fits a count model with one or two sets of fixed effects, such as place
#' and day, absorbed rather than estimated as columns, an optional exposure
#' (offset) and robust standard errors of several kinds. This is the
#' estimator of Bondy, Roth and Sager (2020): daily counts of offences by
#' ward, ward fixed effects and time effects, and ward population as the
#' offset. It applies to any count by place and period and any exposure.
#'
#' The model is
#' \deqn{E(y_{it} \mid x_{it}) = \mu_{it} = \exp(x_{it}'b + a_i + g_t +
#'   \log expo_{it}),}{E(y_it | x_it) = mu_it = exp(x_it'b + a_i + g_t +
#'   log(expo_it)),}
#' \eqn{a_i} the place and \eqn{g_t} the day effects, and the estimate
#' solves the Poisson score equations
#' \eqn{\sum_{i,t} (y_{it} - \hat\mu_{it}) \, (x_{it}, d_{it}) = 0}{sum
#' (y_it - mu_it) (x_it, d_it) = 0}, \eqn{d_{it}}{d_it} the indicators of
#' the effects. With \eqn{\tilde X}{X} the regressors demeaned by the
#' effects with weights \eqn{\hat\mu}{mu}, \eqn{W = \mbox{diag}(\hat\mu)}{W =
#' diag(mu)} and \eqn{s_g = \sum_{(i,t) \in g} (y_{it} -
#' \hat\mu_{it}) \tilde x_{it}}{s_g = sum_(it in g) (y_it - mu_it) x_it} the
#' score of cluster \eqn{g}, the clustered variance is
#' \deqn{\hat V = c \, (\tilde X' W \tilde X)^{-1} \Big(\sum_g s_g
#'   s_g'\Big) (\tilde X' W \tilde X)^{-1},}{V = c (X'WX)^-1 (sum_g s_g
#'   s_g') (X'WX)^-1,}
#' \eqn{c} the small-sample factor `ssc` below. \eqn{\exp(b_k)}{exp(b_k)}
#' is the rate ratio per unit of regressor \eqn{k}; \eqn{100 (e^{b_k} -
#' 1)}{100 (exp(b_k) - 1)} the percent change. Poisson
#' pseudo-maximum likelihood (Santos Silva and Tenreyro 2006) needs only
#' that mean to be right: the counts need not be Poisson, their variance
#' need not equal their mean, and zero counts are kept (a regression of
#' the log of the count would have to drop them). The fixed effects take
#' out everything about a place that does not change from day to day, and
#' everything about a day that is common to all places; the coefficients
#' are then identified from changes within a place over days, relative to
#' the other places on the same day. What is left that moves with the
#' exposure from day to day in one place and not the others (traffic, an
#' event, the weather if it is not a regressor) still biases them: that is
#' what the instruments of [ivfe()] and [ppmlcf()] are for.
#'
#' The fit is iteratively reweighted least squares in which each step
#' demeans the working response and the regressors by the fixed effects
#' (alternating projections, until the group means left are below `tol` of
#' each column's largest value; with three or more sets each sweep takes
#' every set in turn), starting
#' from `mu = (y + mean(y)) / 2`,
#' until the relative change of the deviance is below 1e-10. A regressor
#' that does not vary within the fixed effects is refused.
#'
#' Separation (`sep`). The Poisson estimates may not exist: the
#' likelihood can rise without end as a coefficient goes to infinity.
#' Santos Silva and Tenreyro (2010, p. 311) show that this happens when
#' regressors are perfectly collinear on the rows with positive counts
#' (for instance a regressor that is 0 wherever the count is positive),
#' depending on their range among the zeros; a fit that converges anyway
#' then fits the zeros almost exactly. A place (or a day) whose counts are
#' all zero is the simplest case: its fixed effect is minus infinity and
#' says nothing about the other coefficients. `sep = "fe"` (the default)
#' drops the rows of such groups with a warning, the rule of 'fixest' and
#' of Stata's ppmlhdfe. `sep = "sst"` does that and then the check of
#' Santos Silva and Tenreyro (p. 311, steps 1 to 3): on the rows with
#' positive counts, the regressors that are linear combinations of the
#' others after the fixed effects (found in order, as least squares drops
#' aliased columns) are dropped from the fit with a warning naming them
#' (`xdrop`); as the authors say, this drops every regressor that might
#' cause the problem, including some that do not, so each should be
#' looked at again. `sep = "none"` keeps everything (the fit then
#' converges slowly towards the boundary). Correia, Guimaraes and Zylkin
#' (2020, p. 101-102) drop the separated rows instead of the regressors,
#' which always restores existence, by the iterative rectifier ("ir") and
#' other methods of Correia, Guimaraes and Zylkin (2019); their 2020 paper
#' names these methods but does not state them, so they are not built.
#' Neither Bondy, Roth and Sager nor Herrnstadt and others discuss separation.
#'
#' The mechanism. Laboratory and field studies in psychology report that
#' polluted air raises anxiety and unethical behaviour (Lu et al. 2018),
#' summarised in a meta-analysis (Lu et al. 2020); a commentary with new
#' studies argued that the effect is limited in generality (Heck et al.
#' 2020). These experiments and the meta-analysis supply no estimator; they
#' are cited for the mechanism that motivates the designs here, and for its
#' critique.
#'
#' Standard errors (`se`), all from the rows' scores `s_i` at the final fit
#' and the bread `(X'WX)^-1` of the demeaned regressors `X`:
#' `"cluster"` (the default; `sum_g s_g s_g'` over the clusters of the
#' first `clus` column); `"twoway"` (Cameron, Gelbach and Miller 2011,
#' `V1 + V2 - V12`; Bondy, Roth and Sager cluster by ward and year-month, table
#' 2; Herrnstadt and others 2019 by monitor and date; given two `clus`
#' columns, `"cluster"` means this too); `"hc1"` (each row alone, the
#' robust errors of Herrnstadt and others 2021); `"nw"` (Newey-West within
#' each unit of the first `clus` column over the days of `time`, Bartlett
#' weights `1 - d / (lag + 1)` for days `d` apart up to `lag`; by default
#' the automatic bandwidth of Newey and West (1994, equation 2.2, p. 634,
#' and p. 635) for the Bartlett kernel without their prewhitening:
#' `lag = floor(gamma T^(1/3))`,
#' `gamma = 1.1447 ((s1 / s0)^2)^(1/3)`,
#' `s1 = 2 sum_j j sigma_j`,
#' `s0 = sigma_0 + 2 sum_j sigma_j` over `j = 1..n`,
#' `n = floor(4 (T / 100)^(2/9))`,
#' `T` the most days of a unit and `sigma_j` the sum of the
#' products of the rows' scores (summed over the coefficients) of one unit
#' `j` days apart (`n` is their lag-selection parameter, not the lag); the
#' appendix of
#' Herrnstadt and others 2021); `"boot"` (a cluster bootstrap
#' over the first `clus` column, `nboot` draws from R's generator, each
#' refitting the model); `"quasi"` (the quasi-Poisson variance, the
#' model-based `(X'WX)^-1` times the dispersion `psi`, Pearson's
#' chi-squared over the residual degrees of freedom `n - K` with `K` the
#' coefficients and the effects' levels less one each and the
#' intercept, as Armstrong, Gasparrini and Tobias (2014, p. 4) estimate
#' the overdispersion of a case-crossover count, returned as `psi`; not
#' robust to correlation, and `ssc` does not apply). The small-sample
#' factor `ssc`: `"G"` (the default)
#' `G / (G - 1)` with `G` the (smaller) number of clusters, or `n / (n - 1)`
#' for `"hc1"` and `"nw"`; `"nk"` that times `(n - 1) / (n - K)`, `K` the
#' coefficients, an intercept and the levels less one of each fixed effect
#' not nested in a cluster (fixest's default for clustered errors); `"none"`
#' no factor. `"cluster"` with `"G"` equals `fixest::fepois()` with
#' `ssc(K.adj = FALSE, G.adj =` `TRUE, G.df = "min")`.
#'
#' Two-way clustering (`twc`, `psd`), as Cameron, Gelbach and Miller (2011,
#' p. 241) give it: `twc = "min"` (the default, their second method and
#' fixest's) puts the one factor of `G = min(G, H)` on all three
#' components; `"each"` (their first, which they use in their simulations
#' and applications) gives each component its own, `G`, `H` and `I`, the
#' number of intersections. The two-way matrix need not be positive
#' semi-definite; `psd = "eig"` sets its negative eigenvalues to 0 (their
#' p. 241-242, after Politis 2007), `"none"` (the default) leaves it.
#'
#' @section Setting and notation:
#' Rows \eqn{(i, t)}{(i, t)}: a place \eqn{i}{i} (the first `fe` column)
#' and a period \eqn{t}{t} (the second), \eqn{n}{n} rows in all after
#' separated groups are dropped; \eqn{y_{it} \ge 0}{y_it >= 0} the count,
#' \eqn{x_{it} \in \mathbb{R}^p}{x_it} the regressors (`x`),
#' \eqn{expo_{it}}{expo_it} the exposure, \eqn{b}{b} the \eqn{p}{p}
#' coefficients (the \eqn{\beta}{beta} of the shared notation),
#' \eqn{a_i, g_t}{a_i, g_t} the absorbed effects (a third set adds one more
#' term to the index). Clusters \eqn{g = 1, \dots, G}{g = 1, ..., G};
#' \eqn{K}{K} the coefficients plus the levels less one of each effect
#' plus the intercept. The estimand is \eqn{b}{b} of the conditional mean;
#' \eqn{\hat b}{b_hat} solves the score equations, and each interval is
#' \eqn{\hat b_k \pm z_{1 - \alpha/2}\, \mathrm{se}_k}{b_k +- z_(1 -
#' alpha/2) se_k} on the log scale (`stat` = \eqn{\hat b_k /
#' \mathrm{se}_k}{b_k / se_k}, `p` two-sided from the normal), with
#' `rr` = \eqn{e^{\hat b_k}}{exp(b_k)} and the limits exponentiated for
#' the rate ratio.
#'
#' @section Assumptions:
#' Consistency needs only the conditional mean to be right, \eqn{E(y_{it}
#' \mid x, a, g) = \mu_{it}}{E(y_it | x, a, g) = mu_it}, with the
#' regressors strictly exogenous given the effects (no feedback from past
#' counts to the exposure). No correction for incidental-parameter bias
#' is made. The clustered variance is valid as the number of clusters grows (a
#' few dozen at least); with few clusters use `"boot"` or `ssc = "nk"` and
#' read the intervals with care. A causal reading needs the exposure to be
#' as good as random within place and day, which is what the instruments of
#' [ivfe()] and [ppmlcf()] relax.
#'
#' @param data A data frame, one row per place and period.
#' @param y The name of the count column: numbers from 0, not all 0.
#' @param x The names of the regressors: the exposure and any controls
#'   (numeric columns). For `print()` and `plot()`, an object of class
#'   `ppmlfe`.
#' @param fe The names of one or more fixed-effect columns (labels), for
#'   example `c("area", "day")`, or `c("area", "day", "hour")` for a third
#'   set: each is absorbed (see the alternating projections above).
#' @param expo `NULL` (no offset) or the name of a column of positive
#'   exposures (population): its logarithm is the offset.
#' @param clus `NULL` (the fixed effects: the first, or both for
#'   `se = "twoway"`) or the names of one or two cluster columns.
#' @param se The standard errors: `"cluster"`, `"twoway"`, `"hc1"`, `"nw"`,
#'   `"boot"` or `"quasi"`.
#' @param ssc The small-sample factor: `"G"`, `"nk"` or `"none"`.
#' @param time The name of the day column (numbers or dates), for
#'   `se = "nw"`.
#' @param lag `NULL` (the rule above) or the Newey-West lag in days.
#' @param nboot,seed The bootstrap draws (at least 2) and `NULL` (the
#'   generator as it stands) or a whole number set for the draws, with the
#'   generator's state put back afterwards, for `se = "boot"`.
#' @param twc,psd The two-way factors, `"min"` or `"each"`, and `"none"`
#'   or `"eig"`: see Two-way clustering.
#' @param sep `"fe"`, `"sst"` or `"none"`: see Separation.
#' @param level The confidence level of the intervals. Default `0.95`.
#' @param tol The convergence tolerance of the demeaning. Default `1e-12`.
#' @param maxit The most iterations of the fit. Default `100`.
#' @param object An object of class `ppmlfe`.
#' @param ... Not used by `print()` and `summary()`; for `plot()`, passed
#'   to the base-graphics call.
#' @return An object of class `ppmlfe`, a list: `coef`, a data frame with
#'   one row per regressor (`term`, `est` on the log scale, `se`, `stat`
#'   (z), `p`, `lo`, `hi`, and `rr`, `exp(est)`, the rate ratio of one more
#'   unit); `vcov`; `n`, the rows used; `nsep`, the rows dropped for
#'   separation; `xdrop`, the regressors dropped by `sep = "sst"`; `psi`,
#'   the dispersion for `se = "quasi"` (else `NA`); `ncl`, the
#'   number of clusters (rows for `"hc1"` and
#'   `"nw"`); `se`, `ssc`, `lag`; `iter`, `conv`, `dev` and `loglik` of the
#'   fit; `draws` for the bootstrap; `fe`, `clus` and `level`. `summary()`
#'   returns `coef`, ready to plot.
#' @references
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2021). Air
#'   pollution and criminal activity: microgeographic evidence from
#'   Chicago. *American Economic Journal: Applied Economics*, 13(4),
#'   70-100. \doi{10.1257/app.20190091}
#'
#'   Armstrong, B. G., Gasparrini, A. and Tobias, A. (2014). Conditional
#'   Poisson models: a flexible alternative to conditional logistic case
#'   cross-over analysis. *BMC Medical Research Methodology*, 14, 122.
#'   \doi{10.1186/1471-2288-14-122}
#'
#'   Santos Silva, J. M. C. and Tenreyro, S. (2010). On the existence of
#'   the maximum likelihood estimates in Poisson regression. *Economics
#'   Letters*, 107(2), 310-312. \doi{10.1016/j.econlet.2010.02.020}
#'
#'   Correia, S., Guimaraes, P. and Zylkin, T. (2020). Fast Poisson
#'   estimation with high-dimensional fixed effects. *The Stata Journal*,
#'   20(1), 95-115. \doi{10.1177/1536867X20909691}
#'
#'   Santos Silva, J. M. C. and Tenreyro, S. (2006). The log of gravity.
#'   *Review of Economics and Statistics*, 88(4), 641-658.
#'   \doi{10.1162/rest.88.4.641}
#'
#'   Cameron, A. C., Gelbach, J. B. and Miller, D. L. (2011). Robust
#'   inference with multiway clustering. *Journal of Business and Economic
#'   Statistics*, 29(2), 238-249. \doi{10.1198/jbes.2010.07136}
#'
#'   Newey, W. K. and West, K. D. (1994). Automatic lag selection in
#'   covariance matrix estimation. *Review of Economic Studies*, 61(4),
#'   631-653. \doi{10.2307/2297912}
#'
#'   Lu, J. G., Lee, J. J., Gino, F. and Galinsky, A. D. (2018). Polluted
#'   morality: air pollution predicts criminal activity and unethical
#'   behavior. *Psychological Science*, 29(3), 340-355.
#'   \doi{10.1177/0956797617735807}
#'
#'   Lu, J. G., Lee, J. J., Gino, F. and Galinsky, A. D. (2020). Air
#'   pollution, state anxiety, and unethical behavior: a meta-analytic
#'   review. *Psychological Science*, 31(6), 748-755.
#'   \doi{10.1177/0956797620924765}
#'
#'   Heck, D. W., Thielmann, I., Klein, S. A. and Hilbig, B. E. (2020). On
#'   the limited generality of air pollution and anxiety as causal
#'   determinants of unethical behavior: commentary on Lu, Lee, Gino, and
#'   Galinsky (2018). *Psychological Science*, 31(6), 741-747.
#'   \doi{10.1177/0956797619866627}
#' @seealso [ivfe()], [ppmlcf()], [plcday()], [expjn()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated counts in 12 areas over 40 days
#' set.seed(1)
#' d <- expand.grid(day = 1:40, area = 1:12)
#' d$pop <- rep(round(runif(12, 1000, 5000)), each = 40)
#' d$pm <- rnorm(nrow(d), 20, 5)
#' d$temp <- rnorm(nrow(d), 15, 4)
#' d$crimes <- rpois(nrow(d), d$pop / 1000 *
#'   exp(0.02 * d$pm + 0.01 * d$temp + rnorm(12, 0, 0.3)[d$area]))
#' f <- ppmlfe(d, "crimes", c("pm", "temp"), fe = c("area", "day"),
#'             expo = "pop")
#' f
#' plot(f)
#' # two-way clustering by area and day; Newey-West within areas
#' summary(ppmlfe(d, "crimes", c("pm", "temp"), fe = c("area", "day"),
#'                expo = "pop", se = "twoway"))
#' summary(ppmlfe(d, "crimes", c("pm", "temp"), fe = c("area", "day"),
#'                expo = "pop", se = "nw", time = "day", lag = 3))
#' @export
ppmlfe <- function(
  data,
  y,
  x,
  fe,
  expo = NULL,
  clus = NULL,
  se = c("cluster", "twoway", "hc1", "nw", "boot", "quasi"),
  ssc = c("G", "nk", "none"),
  time = NULL,
  lag = NULL,
  nboot = 199,
  seed = NULL,
  sep = c("fe", "sst", "none"),
  level = 0.95,
  tol = 1e-12,
  maxit = 100,
  twc = c("min", "each"),
  psd = c("none", "eig")
) {
  f <- "ppmlfe"
  se <- .ckmarg("se", f)
  ssc <- .ckmarg("ssc", f)
  twc <- .ckmarg("twc", f)
  psd <- .ckmarg("psd", f)
  sep <- .ckmarg("sep", f)
  d <- .axdat(data, f)
  a <- .axppck(d, y, x, fe, expo, clus, se, level, tol, maxit, f)
  clus <- a$clus
  se <- a$se
  level <- a$level
  tol <- a$tol
  maxit <- a$maxit
  rw <- .axpprows(d, y, x, fe, expo, sep, tol, f)
  d <- rw$d
  x <- rw$x
  r <- .axppfit(d, y, x, fe, expo, NULL, tol, maxit, f)
  if (r$st[2L] != 1) {
    warning(f, ": the fit did not converge in ", maxit, " iterations.",
            call. = FALSE)
  }
  vv <- .axppv(r, d, y, x, fe, expo, clus, se, ssc, time, lag, nboot, seed,
               sep, tol, maxit, twc, psd, f)
  tab <- .axtab(x, r$beta, vv$sev, level)
  tab$rr <- exp(tab$est)
  structure(
    list(
      coef = tab,
      vcov = vv$v,
      n = nrow(d),
      nsep = sum(!rw$k),
      xdrop = rw$xdrop,
      ncl = vv$g,
      se = se,
      ssc = ssc,
      lag = vv$lg,
      psi = vv$psi,
      iter = r$st[1L],
      conv = r$st[2L] == 1,
      dev = r$st[3L],
      loglik = r$st[4L],
      draws = vv$dr,
      fe = fe,
      clus = clus,
      level = level
    ),
    class = "ppmlfe"
  )
}

#' @rdname ppmlfe
#' @export
print.ppmlfe <- function(x, ...) {
  cat(
    "ppmlfe: Poisson pseudo-likelihood, ",
    x[["n"]],
    " rows, fixed effects ",
    paste(x[["fe"]], collapse = " and "),
    "; ",
    .axsen(x[["se"]]),
    " errors (",
    toString(x[["clus"]]),
    "; ",
    paste(x[["ncl"]], collapse = " and "),
    ")\n",
    sep = ""
  )
  if (x[["nsep"]] > 0) {
    cat(x[["nsep"]], " row(s) dropped for groups with no counts\n", sep = "")
  }
  print(x[["coef"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname ppmlfe
#' @export
summary.ppmlfe <- function(object, ...) object[["coef"]]

#' Two-stage least squares with absorbed fixed effects
#'
#' Estimates the effect of an exposure that is measured with error or
#' shares unmeasured causes with the outcome, by instrumental variables:
#' each endogenous column is first regressed on the excluded instruments
#' and the controls (the first stage), and the outcome on the fitted values
#' and the controls (the second stage), with one or two sets of fixed
#' effects absorbed throughout. This is the linear estimator of
#' Herrnstadt, Heyes, Muehlegger and Saberian (2019): the log of daily
#' assaults near each monitor on ozone, instrumented by a westerly wind,
#' with monitor and time fixed effects and errors clustered by monitor and
#' by date. Without `endo` and `inst` it is least squares with the fixed
#' effects. In symbols, with \eqn{\tilde y}{y}, \eqn{\tilde X}{X} (the
#' endogenous columns and the controls) and \eqn{\tilde Z}{Z} (the excluded
#' instruments and the controls) demeaned by the fixed effects,
#' \deqn{\hat b = (\tilde X' P_Z \tilde X)^{-1} \tilde X' P_Z \tilde y,
#'   \qquad P_Z = \tilde Z (\tilde Z'\tilde Z)^{-1} \tilde Z',}{b = (X'P_Z
#'   X)^-1 X'P_Z y, P_Z = Z (Z'Z)^-1 Z',}
#' the effect of one unit of exposure on the outcome among the places and
#' days whose exposure the instrument moves (a local effect when effects
#' differ between them).
#'
#' What an instrument must satisfy. Relevance: it moves the
#' exposure, after the fixed effects and controls. Exclusion: it changes
#' the outcome only through the exposure. Wind direction moves pollution,
#' but if it also moves where people are (a wind off a lake on a warm day)
#' the exclusion fails; no statistic can show that it holds. With effects
#' that differ between places, two-stage least squares estimates a
#' weighted average of them over the places and days the instrument moves,
#' and only if the instrument pushes the exposure the same way everywhere
#' (monotonicity; Bondy, Roth and Sager let wind act differently by region
#' for that reason: see [windiv()]).
#'
#' First-stage strength, in `first`: `wald`, the robust Wald statistic of
#' the excluded instruments divided by their number (the "F-test" Bondy,
#' Roth and Sager report, as far as their text says); `kp`, the
#' Kleibergen-Paap rk Wald statistic divided by the number of instruments
#' (the "rk Wald F" of Herrnstadt and others 2019, table 7): for one
#' endogenous column it is the same robust Wald statistic over `q`; for
#' more, the rk statistic of Kleibergen and Paap (2006, equation 22,
#' p. 104) that the instruments' first-stage coefficients have rank one less
#' than the endogenous columns, with their normalisation `Theta = G Pi F'`,
#' `F F'` the instruments' cross products and `G'G` the inverse of the
#' endogenous columns' (p. 103), all after the controls and the effects,
#' and the clustered covariance of `Pi`; under that null the rk statistic
#' (`kp` times `ninst`) is chi-squared on `ninst - length(endo) + 1`
#' degrees of freedom (their Corollary 1); dividing by `ninst` is the
#' convention of the "F" form, not the paper's. `eff`, the effective F of
#' Montiel Olea and Pflueger (2013, equation 3, p. 360), `b'Qb / tr(V Q)`
#' with `b` the instruments' first-stage coefficients, `V` their robust
#' covariance and `Q` their cross products after the controls and the
#' fixed effects: the paper's `Y'ZZ'Y / (S tr(W2))` once the instruments
#' are made orthonormal (their step 1), checked to be the same; `keff`,
#' its effective degrees of freedom for their simplified test (equation 4
#' with `x = 1 / tau`, `tau = 10%`), and `cv`, the simplified test's 5%
#' critical value, the upper 5% point of a noncentral chi-squared on
#' `keff` degrees of freedom with noncentrality `10 keff`, over `keff`
#' (section 2.2.2 and table 1; 23.1 for one instrument): the Nagar bias of
#' two-stage least squares is less than 10% of the benchmark when `eff`
#' exceeds `cv`. `eff`, `keff` and `cv` are for one endogenous column only.
#' The generalised test, which needs their function `B_e`, is not built. The
#' first-stage statistics use the clusters of
#' `se` (each row for `"hc1"`, the first `clus` column for `"nw"` and
#' `"boot"`).
#'
#' Over-identification. With more instruments than endogenous columns,
#' `overid` gives the two statistics the review of Yamada (2026, section
#' 4.3, section 7 and table 8, item 6) asks for, across instrument definitions:
#' the Sargan statistic `n u'Z(Z'Z)^-1 Z'u / u'u` at the two-stage least
#' squares residuals `u`, and the cluster-robust Hansen J, `u2'Z S^-1
#' Z'u2`, with `S` the sum over the clusters of `(Z_g'u_g)(Z_g'u_g)'` at
#' `u` (two-way: `S1 + S2 - S12`) and `u2` the residuals of the two-step
#' GMM estimate `(X'Z S^-1 Z'X)^-1 X'Z S^-1 Z'y` (returned as `gmm`), all
#' after the fixed effects, `Z` the excluded instruments and the
#' controls. Both are chi-squared on the number of instruments less the
#' number of endogenous columns when all the instruments are valid (the J
#' statistic of Hansen as Mullahy 1997, p. 590, states it for GMM). The
#' clusters are those of the first stage (below). Instruments from two
#' families (pressure-level and surface inversions, say) put together in
#' `inst` give the review's cross-family test.
#'
#' Standard errors (`se`, `ssc`, `time`, `lag`, `nboot`, `seed`) are as in
#' [ppmlfe()], on the second-stage design with the structural residuals
#' (the outcome less the actual, not the fitted, endogenous columns times
#' their coefficients). With `"cluster"` and `ssc = "G"` they equal
#' `fixest::feols()` with `ssc(K.adj = FALSE, G.adj =` `TRUE, G.df = "min")`.
#' Tests use the t distribution on `G - 1` degrees of freedom for
#' clustered errors and the normal otherwise.
#'
#' Other designs this estimator fits. Hener (2022, sec. 3) instruments the
#' daily noise of the municipalities near Frankfurt Airport by the landing
#' direction: with the tailwind component on the westbound approach
#' ([tailwd()]) above 2.6 m/s the airport lands from the west, so the
#' instrument is 1 when the tailwind exceeds 2.6 m/s for a municipality
#' under the eastbound approach, 1 when it is at most 2.6 m/s for one
#' under the westbound approach, and 0 otherwise; municipality, year,
#' month and weekday effects, with the errors clustered by "treatment
#' group-year-quarter". Sarmiento (2020, eqs 6-8) regresses the log count
#' of crimes within two kilometres of a monitoring station on its hourly
#' pollution, instrumented by the wind direction, with hour, weekday,
#' month, year and station effects and errors clustered by station.
#' Batkeyev and DeRemer (2023, sec. 4.4) instrument the log of PM2.5 by
#' mountain winds and inversions ([windiv()], [invsn()]) with the errors
#' of Driscoll and Kraay (`se = "dk"`, below), and report the
#' Kleibergen-Paap first-stage statistic (`first$kp`).
#'
#' `se = "dk"` (beyond those of [ppmlfe()]): the errors of Driscoll and
#' Kraay, robust to correlation across units and over time. With `h_t`
#' the sum of the rows' scores over the rows of time `t` (the `time`
#' column), the middle of the sandwich is `sum_t h_t h_t'` plus, for each
#' pair of times `d` apart with `0 < d <= lag`, `(1 - d / (lag + 1)) (h_a`
#' `h_b' + h_b h_a')`, the Newey-West estimator of the series of the
#' summed scores. Batkeyev and DeRemer (2023) do not give their lag; the
#' default is the bandwidth of Newey and West (1994) of `"nw"` computed on
#' that one series. The small-sample factor `"G"` is `T / (T - 1)` with
#' `T` the times; the first-stage statistics cluster by the first `clus`
#' column, as for `"nw"`. Ayesh (2023, eqs
#' 1-3) and Bao and Da (2026, sec. 4) instrument district- and
#' county-level pollution by downwind exposure ([dwnexp()]). Singh and
#' Visaria (2021, eqs 2 and 4) regress the daily complaints of each police
#' station of Bihar on PM2.5 instrumented by octant-by-division wind
#' indicators ([windiv()]), with weather in quartile indicators, station,
#' year, month, calendar-week and weekday effects and errors clustered by
#' station. Without `endo` this is least squares with absorbed effects, as
#' Wesselbaum (2022, eq 1) fits the hourly counts of crimes near each pair
#' of weather and pollution stations on the pollutants and their squares,
#' with station, year, month, day and hour effects and errors clustered by
#' hour (each crime matched to the nearest stations).
#'
#' @section Setting and notation:
#' Rows \eqn{r = 1, \dots, n}{r = 1, ..., n} (place and period), outcome
#' \eqn{y_r}{y_r}, endogenous columns \eqn{D_r}{D_r} (`endo`, \eqn{m}{m}
#' of them), excluded instruments \eqn{Z^{ex}_r}{Zex_r} (`inst`, \eqn{q
#' \ge m}{q >= m}) and controls \eqn{x_r}{x_r} (`x`); \eqn{X = (D,
#' x)}{X = (D, x)}, \eqn{Z = (Z^{ex}, x)}{Z = (Zex, x)}, a tilde the
#' column demeaned by the absorbed effects (unweighted). The model is
#' \eqn{y_r = D_r^\top b_D + x_r^\top b_x + a_{i(r)} + g_{t(r)} +
#' e_r}{y_r = t(D_r) b_D + t(x_r) b_x + a_i(r) + g_t(r) + e_r} with
#' \eqn{E[Z_r e_r] = 0}{E[Z_r e_r] = 0} after the effects. The structural
#' residuals are \eqn{\hat e = \tilde y - \tilde X \hat b}{e = y - X b}.
#' The variance is the sandwich of [ppmlfe()] with bread \eqn{(\tilde X^\top
#' P_Z \tilde X)^{-1}}{(t(X) P_Z X)^-1} and the scores \eqn{(P_Z \tilde
#' X)_r \hat e_r}{(P_Z X)_r e_r} summed over each cluster, times
#' `ssc`; intervals are \eqn{\hat b_k \pm t_{G-1, 1 - \alpha/2}\,
#' \mathrm{se}_k}{b_k +- t_(G-1, 1 - alpha/2) se_k} for clustered errors
#' (\eqn{G}{G} the clusters, the smaller number for two-way) and with
#' \eqn{z_{1 - \alpha/2}}{z_(1 - alpha/2)} otherwise.
#'
#' @section Algorithm:
#' (1) The outcome, the endogenous columns, the instruments and the
#' controls are demeaned by the effects as [ppmlfe()] demeans them (a
#' third or further set by alternating projections, each set in turn until
#' the group means left are below `tol` times the column's largest
#' value). (2) The
#' first stage, \eqn{\tilde D}{D} on \eqn{\tilde Z}{Z}, by least squares
#' (and its statistics). (3) The second stage, \eqn{\tilde y}{y} on
#' \eqn{P_Z \tilde X}{P_Z X}, giving \eqn{\hat b}{b_hat}. (4) The
#' variance from the structural residuals; for `"boot"` the whole of (1) to
#' (3) on each cluster resample. A column with no variation left after the
#' effects is refused, as are collinear columns in either stage.
#'
#' @section Assumptions:
#' Relevance and exclusion as above, the effects additive, and for the
#' variance independence across clusters (or the weaker dependence each
#' `se` allows). With weak instruments (`eff` below `cv`) the estimate is
#' biased towards least squares and the Wald intervals undercover; no
#' weak-instrument-robust interval (Anderson-Rubin) is computed. A model
#' of a log count drops the zero counts and is not the Poisson model: for
#' counts see [ppmlcf()].
#'
#' @param y The name of the outcome column (numeric).
#' @param endo `NULL` or the names of the endogenous columns (the exposure).
#' @param inst `NULL` or the names of the excluded instruments, at least as
#'   many as `endo` (from [windiv()] or [invsn()], say).
#' @param x `NULL` or the names of the exogenous controls. For
#'   `print()` and `plot()`, an object of class `ivfe`.
#' @param fe,clus,se,ssc,time,lag,nboot,seed,level,tol,twc,psd As in
#'   [ppmlfe()], except that `se` takes `"dk"` (above) in place of
#'   `"quasi"`.
#' @param object An object of class `ivfe`.
#' @inheritParams ppmlfe
#' @return An object of class `ivfe`, a list: `coef` (as in [ppmlfe()],
#'   without `rr`); `first`, one row per endogenous column (`endo`, `wald`,
#'   `kp`, `eff`, `keff`, `cv`, `ninst`); `overid`, with more instruments
#'   than endogenous columns, two rows (`test` `"sargan"` and `"hansen"`,
#'   `stat`, `df`, `p`; else `NULL`); `gmm`, the two-step GMM estimates
#'   behind the J test (else `NULL`); `fstab`, the first-stage coefficient
#'   of each
#'   excluded instrument (`endo`, `inst`, `est`, `se`, and `rel`, `est`
#'   over the mean of the endogenous column; `NULL` without `endo`);
#'   `vcov`; `n`; `ncl`; `se`, `ssc`, `lag`; `rss`, the sum of squared
#'   structural residuals;
#'   `draws` for the bootstrap; `fe`, `clus` and `level`. `summary()`
#'   returns `coef`.
#' @references
#'   Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2019). Air
#'   pollution as a cause of violent crime. Working paper.
#'
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Kleibergen, F. and Paap, R. (2006). Generalized reduced rank tests
#'   using the singular value decomposition. *Journal of Econometrics*,
#'   133(1), 97-126. \doi{10.1016/j.jeconom.2005.02.011}
#'
#'   Chen, S. and Li, T. (2020). The effect of air pollution on criminal
#'   activities: evidence from the NOx Budget Trading Program. *Regional
#'   Science and Urban Economics*, 83, 103528.
#'   \doi{10.1016/j.regsciurbeco.2020.103528}
#'
#'   Hener, T. (2022). Noise pollution and violent crime. *Journal of
#'   Public Economics*, 215, 104748. \doi{10.1016/j.jpubeco.2022.104748}
#'
#'   Sarmiento, L. (2020). I am innocent: hourly variations in air
#'   pollution and crime behavior. DIW Berlin Discussion Paper.
#'   \doi{10.2139/ssrn.3639084}
#'
#'   Batkeyev, B. and DeRemer, D. R. (2023). Mountains of evidence: the
#'   effects of abnormal air pollution on crime. *Journal of Economic
#'   Behavior and Organization*, 210, 288-319.
#'   \doi{10.1016/j.jebo.2023.04.009}
#'
#'   Ayesh, A. (2023). Burned agricultural biomass, air pollution and
#'   crime. *Journal of Environmental Economics and Management*,
#'   122, 102887. \doi{10.1016/j.jeem.2023.102887}
#'
#'   Singh, T. P. and Visaria, S. (2021). Up in the air: air pollution and
#'   crime. Evidence from India. Working paper, Hong Kong University of
#'   Science and Technology. \doi{10.31235/osf.io/hs4xj}
#'
#'   Wesselbaum, D. (2022). Violent crimes and homicide in New York City:
#'   the role of weather and pollution. *Journal of Forensic and Legal
#'   Medicine*, 91, 102430. \doi{10.1016/j.jflm.2022.102430}
#'
#'   Bao, J. and Da, Y. (2026). Wildfire smoke and crime: evidence from
#'   California. Selected paper, 2026 AAEA Annual Meeting, Kansas City, MO.
#'   \doi{10.22004/ag.econ.404441}
#'
#'   Driscoll, J. and Kraay, A. (1998). Consistent covariance matrix
#'   estimation with spatially dependent panel data. *Review of Economics
#'   and Statistics*, 80(4), 549-560. \doi{10.1162/003465398557825}
#'
#'   Carrillo, P. E., Lopez-Luzuriaga, A. and Malik, A. S. (2018).
#'   Pollution or crime: the effect of driving restrictions on criminal
#'   activity. *Journal of Public Economics*, 164, 50-69.
#'   \doi{10.1016/j.jpubeco.2018.05.007}
#'
#'   Montiel Olea, J. L. and Pflueger, C. (2013). A robust test for weak
#'   instruments. *Journal of Business and Economic Statistics*, 31(3),
#'   358-369. \doi{10.1080/00401706.2013.806694}
#'
#'   Yamada, H. (2026). When the air doesn't move the data: the thermal
#'   inversion instrument in developing countries. Keio-IES Discussion
#'   Paper DP2026-018, Keio University.
#' @seealso [ppmlcf()] for counts, [windiv()], [invsn()], [plcday()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated: an unmeasured daily shock u raises both the exposure and
#' # the outcome; the wind moves the exposure only
#' set.seed(2)
#' d <- expand.grid(day = 1:60, area = 1:12)
#' d$wind <- runif(nrow(d), 0, 360)
#' w <- windiv(d$wind, width = 90)
#' d <- cbind(d, w)
#' u <- rnorm(nrow(d))
#' d$oz <- 3 * w[, 1] - 2 * w[, 2] + u + rnorm(nrow(d))
#' d$out <- 0.5 * d$oz + u + rnorm(nrow(d))
#' f <- ivfe(d, "out", endo = "oz", inst = colnames(w), fe = c("area", "day"),
#'           se = "twoway")
#' f
#' f$first
#' f$fstab
#' plot(f)
#'
#' # shaped as Chen and Li (2020, equations 4-5, p. 4): county-season-year
#' # cells, the triple difference (treated state x summer x after) as the
#' # instrument of the AQI, county-by-year and state-by-season effects
#' # absorbed, the county-by-season effects as indicator columns, errors
#' # clustered by state (simulated)
#' set.seed(14)
#' g <- expand.grid(county = 1:30, season = c("s", "w"), year = 2000:2007)
#' g$state <- (g$county - 1) %/% 3 + 1
#' g$ddd <- as.numeric(g$state <= 5 & g$season == "s" & g$year >= 2003)
#' g$aqi <- 50 - 6 * g$ddd + rnorm(nrow(g), 0, 3)
#' g$lcrime <- 2 + 0.01 * g$aqi + rnorm(nrow(g), 0, 0.1)
#' g$cy <- paste(g$county, g$year)
#' g$ss <- paste(g$state, g$season)
#' # county x summer, less the first county of each state (the rest is
#' # absorbed by the two sets of effects)
#' for (k in unique(g$county[g$county %% 3 != 1])) {
#'   g[[paste0("cs", k)]] <- as.numeric(g$county == k & g$season == "s")
#' }
#' ivfe(g, "lcrime", endo = "aqi", inst = "ddd",
#'      x = grep("^cs", names(g), value = TRUE), fe = c("cy", "ss"),
#'      clus = "state")$coef[1, ]
#'
#' # shaped as Carrillo, Lopez-Luzuriaga and Malik (2018): the difference
#' # in differences of equation (4), p. 7 (city-day-hour counts, the
#' # treated city after the start, year-month and hour-by-weekday
#' # effects, errors clustered by week) and the spatial regression
#' # discontinuity of equation (6), p. 8 (counts by distance bin, the
#' # inside indicator, a line on each side, within a window)
#' set.seed(15)
#' h <- expand.grid(city = c("quito", "other"), day = 1:120, hour = 0:23)
#' h$after <- as.numeric(h$day > 60)
#' h$treat <- h$after * (h$city == "quito")
#' h$ym <- (h$day - 1) %/% 30
#' h$hd <- paste(h$hour, h$day %% 7)
#' h$week <- (h$day - 1) %/% 7
#' h$crimes <- rpois(nrow(h), 2 + 0.3 * h$treat)
#' h$q <- as.numeric(h$city == "quito")
#' ivfe(h, "crimes", x = c("treat", "q"), fe = c("ym", "hd"),
#'      clus = "week")$coef[1, ]
#' b <- data.frame(dist = seq(-975, 975, by = 50))
#' b$inside <- as.numeric(b$dist > 0)
#' b$dside <- b$dist * b$inside
#' b$n <- rpois(nrow(b), 20 + 5 * b$inside)
#' b$one <- 1
#' ivfe(b[abs(b$dist) <= 800, ], "n", x = c("inside", "dist", "dside"),
#'      fe = "one", se = "hc1")$coef[1, ]
#' @export
ivfe <- function(
  data,
  y,
  endo = NULL,
  inst = NULL,
  x = NULL,
  fe,
  clus = NULL,
  se = c("cluster", "twoway", "hc1", "nw", "boot", "dk"),
  ssc = c("G", "nk", "none"),
  time = NULL,
  lag = NULL,
  nboot = 199,
  seed = NULL,
  level = 0.95,
  tol = 1e-12,
  twc = c("min", "each"),
  psd = c("none", "eig")
) {
  f <- "ivfe"
  se <- .ckmarg("se", f)
  ssc <- .ckmarg("ssc", f)
  twc <- .ckmarg("twc", f)
  psd <- .ckmarg("psd", f)
  d <- .axdat(data, f)
  a <- .axivck(d, y, endo, inst, x, fe, clus, se, level, tol, f)
  clus <- a$clus
  se <- a$se
  level <- a$level
  tol <- a$tol
  fc <- .axfc(d, se, clus, f)
  r <- .axivfit(d, y, endo, inst, x, fe, NULL, fc, tol, f)
  tm <- c(endo, x)
  vv <- .axivv(r, d, y, endo, inst, x, fe, clus, se, ssc, time, lag, nboot,
               seed, tol, twc, psd, tm, f)
  oi <- .axivoid(d, y, endo, inst, x, fe, fc, tol, tm, f)
  fstab <- .axivfst(d, endo, inst, x, fe, clus, se, ssc, time, lag, level,
                    tol, twc, psd)
  structure(
    list(
      coef = .axtab(tm, r$beta, vv$sev, level, df = vv$df),
      first = .axfirst(endo, r$fst, length(inst)),
      fstab = fstab,
      overid = oi$overid,
      gmm = oi$gmm,
      vcov = vv$v,
      n = nrow(d),
      ncl = vv$g,
      se = se,
      ssc = ssc,
      lag = vv$lg,
      rss = r$st[3L],
      draws = vv$dr,
      fe = fe,
      clus = clus,
      level = level
    ),
    class = "ivfe"
  )
}

#' @rdname ivfe
#' @export
print.ivfe <- function(x, ...) {
  iv <- nrow(x[["first"]]) > 0L
  cat(
    "ivfe: ",
    if (iv) "two-stage least squares" else "least squares",
    ", ",
    x[["n"]],
    " rows, fixed effects ",
    paste(x[["fe"]], collapse = " and "),
    "; ",
    .axsen(x[["se"]]),
    " errors (",
    toString(x[["clus"]]),
    "; ",
    paste(x[["ncl"]], collapse = " and "),
    ")\n",
    sep = ""
  )
  print(x[["coef"]], row.names = FALSE, digits = 4)
  if (iv) {
    cat("first stage: robust Wald F, Kleibergen-Paap rk Wald F, effective F,",
        "its keff and 5% critical value (tau 10%):\n")
    print(x[["first"]], row.names = FALSE, digits = 4)
  }
  if (!is.null(x[["overid"]])) {
    cat("over-identification: Sargan, and Hansen J clustered as the first ",
        "stage:\n", sep = "")
    print(x[["overid"]], row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' @rdname ivfe
#' @export
summary.ivfe <- function(object, ...) object[["coef"]]

#' Instrumental variables for a count outcome with fixed effects
#'
#' Instruments an exposure in the count model of [ppmlfe()], in one of two
#' ways (`how`). The first stages regress each endogenous column on the
#' excluded instruments and the controls with the fixed effects (as in
#' [ivfe()]). Then:
#'
#' `how = "cf"` (the default), the control function: the first-stage
#' residuals are added to the Poisson pseudo-likelihood fit with the same
#' fixed effects and offset. The residual takes up the part of the exposure
#' that moves with unmeasured causes of the outcome; its own coefficient
#' tests whether the exposure was endogenous at all. With a log link this
#' is consistent when the first-stage residual enters the mean as a linear
#' index (Wooldridge 2014), and it is the default for that reason.
#'
#' `how = "plug"`, the fitted exposure (the exposure less its first-stage
#' residual) in place of the exposure in the Poisson fit: the second stage
#' as Bondy, Roth and Sager (2020, equation 3, p. 565) write it, with
#' "AQI-hat". With a log link the plug-in is not consistent in general
#' (the mean of `exp()` of a fitted value is not `exp()` of the mean); it
#' is offered to reproduce the paper's specification.
#'
#' In symbols, with \eqn{e_{it}} the endogenous column, \eqn{z_{it}} the
#' instruments, \eqn{w_{it}} the controls and \eqn{\alpha}{alpha},
#' \eqn{\gamma}{gamma}
#' the fixed effects, the first stage is the least-squares fit
#' \deqn{e_{it} = z_{it}'\pi + w_{it}'\delta + \alpha^1_i + \gamma^1_t +
#'   v_{it}, \quad \hat v_{it} = e_{it} - \hat e_{it},}{e_it = z_it' pi +
#'   w_it' delta + a1_i + g1_t + v_it, vhat_it = e_it - ehat_it,}
#' and the second stage is the Poisson pseudo-likelihood fit of
#' \deqn{E[y_{it} | \cdot] = \exp(\log o_{it} + \beta e_{it} + w_{it}'\theta
#'   + \rho \hat v_{it} + \alpha_i + \gamma_t)}{E[y_it | .] = exp(log o_it
#'   + beta e_it + w_it' theta + rho vhat_it + a_i + g_t)}
#' for `"cf"` (\eqn{\rho}{rho} is the `vhat:` row; \eqn{\rho = 0}{rho = 0} is
#' the test of
#' exogeneity), or of the same mean with \eqn{\hat e_{it}}{e_hat_it} in place of
#' \eqn{e_{it}} and no \eqn{\hat v}{v_hat} for `"plug"`; \eqn{o_{it}} is `expo`
#' (1 without it). `rr` is \eqn{\exp(\hat\beta)}{exp(beta)}, the rate ratio of
#' one unit of exposure. With `se = "boot"` the standard error is the standard
#' deviation of the \eqn{B} fitted draws and the interval and p-value are
#' normal, \eqn{\hat\beta \pm z_{1 - (1 - level)/2} \, se}{beta +- z se};
#' the full-sample fit gives the estimate. An instrumental-variable effect
#' rests on the exclusion restriction (the wind, the pipes, reach crime
#' only through the exposure), which the data cannot test.
#'
#' Standard errors (`se`): `"boot"` (the default), a cluster bootstrap that
#' refits both stages on each of `nboot` draws of the clusters of `clus`,
#' made on the R side with R's generator (so `set.seed()` or `seed`
#' reproduce them), each draw weighting a cluster by how often it was
#' drawn; `"naive"`, the clustered errors of the second-stage Poisson fit
#' alone, which treat the first-stage residual or fitted value as data and
#' are therefore wrong (too small, as a rule): they are given only to
#' reproduce papers that report them. Bondy, Roth and Sager do not say how
#' their second-stage errors account for the first stage. The exponential
#' generalised method of moments of Mullahy (1997) and Windmeijer and
#' Santos Silva (1997), which needs no first-stage model, is [expgmm()].
#'
#' The negative binomial second stage (`family = "nb"`): Feigenbaum and
#' Muller (2016, secs. 5-6 and table 2) model city homicides as negative
#' binomial with the population as the exposure (`expo`) and instrument a
#' city's use of lead pipes by its rail distance to the nearest lead
#' refinery, estimating "the IV negative binomial regressions following the
#' control function procedure described by Cameron and Trivedi (2013, p.
#' 401-406)" with errors from "a bootstrap resampling at the city level".
#' Here the first stage is as above, by least squares on the instruments,
#' the controls and the fixed effects; the second stage is the negative
#' binomial maximum-likelihood fit (variance `mu + mu^2 / theta`, `theta`
#' estimated, as `MASS::glm.nb()` fits it) of the outcome on the
#' endogenous columns, the controls, the first-stage residuals, an
#' intercept and the fixed effects as indicator columns (not absorbed: a
#' negative binomial fit has no within transformation, and many levels
#' bring the incidental-parameter bias of a nonlinear model); `se = "boot"`
#' refits both stages on each draw of the clusters (rows of a cluster
#' drawn twice enter twice), `"naive"` takes the clustered sandwich of the
#' second stage alone. Separation is checked as for the Poisson fit. A
#' systematic review of individual-level studies of lead and crime is
#' Talayero et al. (2023); see [cemtch()].
#'
#' Karamik and von Graevenitz (2022, eqs 2-3) use the control function
#' with the wind sectors of [windiv()] as instruments (one set per region),
#' area, weekday and month-year effects, the group's population as the
#' offset (`expo`) and a bootstrap of both stages with the groups as
#' clusters and 1,000 draws (`se = "boot"`, `nboot = 1000`); Batkeyev and
#' DeRemer (2023, appendix) report the same design beside their linear one.
#'
#' Separation is handled as in [ppmlfe()] (groups of zeros dropped), in the
#' full sample and in each draw; a draw that cannot be fitted (an
#' instrument without variation in it, say) is left out and counted in
#' `nfail`. The first-stage table is that of [ivfe()], clustered by `clus`.
#'
#' @section Setting and notation:
#' As in [ppmlfe()] and [ivfe()]: rows \eqn{(i, t)}{(i, t)}, count
#' \eqn{y_{it}}{y_it}, endogenous column \eqn{e_{it}}{e_it} (one or more),
#' instruments \eqn{z_{it}}{z_it}, controls \eqn{w_{it}}{w_it}, offset
#' \eqn{\log o_{it}}{log o_it}; \eqn{\hat v_{it} = e_{it} - \hat
#' e_{it}}{v_hat_it = e_it - e_hat_it} the first-stage residual (with the
#' effects), \eqn{\hat\beta}{beta_hat} the coefficient of \eqn{e}{e},
#' \eqn{\hat\rho}{rho_hat} that of \eqn{\hat v}{v_hat}. Clusters \eqn{c = 1,
#' \dots, G}{c = 1, ..., G} (`clus`); bootstrap draws \eqn{b = 1, \dots,
#' B}{b = 1, ..., B} with weights \eqn{m_{bc}}{m_bc}, the times cluster
#' \eqn{c}{c} was drawn; \eqn{\mathrm{se}_{boot}}{se_boot} the standard
#' deviation (divisor \eqn{B' - 1}{B' - 1}) of the \eqn{B'}{B'} draws that
#' could be fitted.
#'
#' @section Algorithm:
#' (1) The first stages by least squares with the absorbed effects, as in
#' [ivfe()].
#'
#' (2) The second stage by the iteratively reweighted least squares of
#' [ppmlfe()] (the same start, demeaning, separation rule and convergence
#' test, at most `maxit` steps), with \eqn{\hat v}{v_hat} (`"cf"`) or
#' \eqn{\hat e}{e_hat} (`"plug"`) as a column; for `family = "nb"` the
#' negative binomial fit with the effects as indicator columns.
#'
#' (3) For `se = "boot"`, the cluster draws are made in R, `nboot` times
#' `sample.int(G, G, replace = TRUE)`, and steps (1) and (2) rerun with
#' each row weighted by \eqn{m_{bc}}{m_bc}; a draw that fails is left out.
#'
#' Cost \eqn{B + 1}{B + 1} fits of both stages.
#'
#' @section Assumptions:
#' The control function needs \eqn{e_{it} = z_{it}^\top \pi + w_{it}^\top
#' \delta + \alpha_i + \gamma_t + v_{it}}{e_it = t(z_it) pi + t(w_it)
#' delta + alpha_i + gamma_t + v_it} with \eqn{v}{v} independent of the
#' instruments and controls, and the unmeasured cause of the count to
#' enter its mean only as \eqn{\exp(\rho v_{it})}{exp(rho v_it)} times a
#' term independent of the instruments (Wooldridge 2014): then
#' \eqn{\hat\beta}{beta_hat} is consistent. The instruments must be
#' excluded from the count's mean. The bootstrap treats clusters as
#' independent; with fewer than about 30 clusters its standard error is
#' itself unstable. The plug-in is inconsistent under a log link, as above.
#'
#' @param data,y,fe,expo,level,tol,maxit As in [ppmlfe()].
#' @param endo The names of the endogenous columns.
#' @param inst The names of the excluded instruments, at least as many.
#' @param x `NULL` or the names of the exogenous controls. For
#'   `print()` and `plot()`, an object of class `ppmlcf`.
#' @param clus `NULL` (the first fixed effect) or the name of one cluster
#'   column: the unit the bootstrap draws and the naive errors cluster by.
#' @param how `"cf"` or `"plug"`.
#' @param se `"boot"` or `"naive"`.
#' @param family `"poisson"` (the default) or `"nb"`: the second stage's
#'   likelihood (`"nb"` needs `how = "cf"`).
#' @param ssc The small-sample factor of the naive errors, as in [ppmlfe()].
#' @param nboot The number of bootstrap draws, at least 2.
#' @param seed `NULL` (the generator's current state) or one whole number,
#'   set for the draws, with the generator's state put back afterwards.
#' @param object An object of class `ppmlcf`.
#' @inheritParams ppmlfe
#' @return An object of class `ppmlcf`, a list: `coef` (as in [ppmlfe()],
#'   the endogenous columns, the controls, then for `"cf"` the residual
#'   terms `"vhat:<endo>"`); `first` (as in [ivfe()]); `draws`, the
#'   bootstrap estimates (one row per draw; `NULL` for `"naive"`); `nfail`,
#'   the draws that could not be fitted; `n`; `nsep`; `ncl`; `nboot` (0 for
#'   `"naive"`); `how`, `se`; `fe`, `clus` and `level`;
#'   with `family = "nb"`, `family` and `theta`. `summary()` returns
#'   `coef`.
#' @references
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Wooldridge, J. M. (2014). Quasi-maximum likelihood estimation and
#'   testing for nonlinear models with endogenous explanatory variables.
#'   *Journal of Econometrics*, 182(1), 226-234.
#'   \doi{10.1016/j.jeconom.2014.04.020}
#'
#'   Feigenbaum, J. J. and Muller, C. (2016). Lead exposure and violent
#'   crime in the early twentieth century. *Explorations in Economic
#'   History*, 62, 51-86. \doi{10.1016/j.eeh.2016.03.002}
#'
#'   Cameron, A. C. and Trivedi, P. K. (2013). *Regression Analysis of
#'   Count Data*, 2nd ed. Cambridge University Press.
#'   \doi{10.1017/CBO9781139013567}
#'
#'   Talayero, M. J., Robbins, C. R., Smith, E. R. and Santos-Burgoa, C.
#'   (2023). The association between lead exposure and crime: a systematic
#'   review. *PLOS Global Public Health*, 3(8), e0002177.
#'   \doi{10.1371/journal.pgph.0002177}
#'
#'   Karamik, Y. and von Graevenitz, K. (2022). Gone with the wind: the
#'   effect of air pollution on crime. Evidence from Germany. ZEW Mannheim
#'   working paper. \doi{10.2139/ssrn.4130091}
#'
#'   Batkeyev, B. and DeRemer, D. R. (2023). Mountains of evidence: the
#'   effects of abnormal air pollution on crime. *Journal of Economic
#'   Behavior and Organization*, 210, 288-319.
#'   \doi{10.1016/j.jebo.2023.04.009}
#' @seealso [ppmlfe()], [ivfe()], [expgmm()], [windiv()], [invsn()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated counts; the shock u raises pollution and crime together
#' set.seed(3)
#' d <- expand.grid(day = 1:50, area = 1:15)
#' d$wind <- runif(nrow(d), 0, 360)
#' w <- windiv(d$wind, width = 90)
#' d <- cbind(d, w)
#' u <- rnorm(nrow(d), 0, 0.5)
#' d$pm <- 2 * w[, 1] - w[, 3] + u + rnorm(nrow(d))
#' d$crimes <- rpois(nrow(d), exp(1 + 0.1 * d$pm + 0.5 * u))
#' f <- ppmlcf(d, "crimes", endo = "pm", inst = colnames(w),
#'             fe = c("area", "day"), nboot = 49, seed = 1)
#' f
#' plot(f)
#' # the paper's plug-in, with its naive errors
#' summary(ppmlcf(d, "crimes", endo = "pm", inst = colnames(w),
#'                fe = c("area", "day"), how = "plug", se = "naive"))
#' @export
ppmlcf <- function(
  data,
  y,
  endo,
  inst,
  x = NULL,
  fe,
  expo = NULL,
  clus = NULL,
  how = c("cf", "plug"),
  se = c("boot", "naive"),
  ssc = c("G", "nk", "none"),
  nboot = 199,
  seed = NULL,
  level = 0.95,
  tol = 1e-12,
  maxit = 100,
  family = c("poisson", "nb")
) {
  f <- "ppmlcf"
  how <- .ckmarg("how", f)
  se <- .ckmarg("se", f)
  family <- .ckmarg("family", f)
  if (family == "nb" && how != "cf") {
    .ckstop(f, "`family = \"nb\"` needs `how = \"cf\"`")
  }
  ssc <- .ckmarg("ssc", f)
  d <- .axdat(data, f)
  a <- .axcfck(d, y, endo, inst, x, fe, expo, clus, level, tol, maxit, f)
  clus <- a$clus
  level <- a$level
  tol <- a$tol
  maxit <- a$maxit
  rw <- .axcfrows(d, y, fe, expo, f)
  d <- rw$d
  cl <- .axcl(d, clus, f)
  tm <- c(endo, x, if (how == "cf") paste0("vhat:", endo))
  if (family == "nb") {
    return(.axcfnbr(d, y, rw$yv, endo, inst, x, fe, rw$off, clus, cl, se,
                    ssc, nboot, seed, level, tol, maxit, rw$k, f))
  }
  if (se == "naive") {
    return(.axcfnv(d, y, endo, inst, x, fe, expo, clus, how, se, ssc, level,
                   tol, maxit, cl, tm, rw$k, rw$yv, f))
  }
  b <- .axcfboot(d, rw$yv, endo, inst, x, rw$off, .axfe(d, fe), cl, nboot,
                 seed, how, tol, maxit, tm, f)
  .axcfbres(b, tm, endo, length(inst), rw, cl, how, se, fe, clus, level)
}

#' @rdname ppmlcf
#' @export
print.ppmlcf <- function(x, ...) {
  cat("ppmlcf: ",
      if (identical(x[["family"]], "nb")) "negative binomial " else "Poisson ",
      if (x[["how"]] == "cf") "control function" else "plug-in",
      ", ", x[["n"]], " rows, fixed effects ",
      paste(x[["fe"]], collapse = " and "), "; ",
      if (x[["se"]] == "boot") {
        paste0(
          x[["nboot"]],
          " bootstrap draws of ",
          x[["ncl"]],
          " clusters (",
          x[["clus"]],
          ")"
        )
      } else {
        "naive second-stage errors (they ignore the first stage)"
      }, "\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  cat("first stage: robust Wald F, Kleibergen-Paap rk Wald F, effective F,",
      "its keff and 5% critical value (tau 10%):\n")
  print(x[["first"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname ppmlcf
#' @export
summary.ppmlcf <- function(object, ...) object[["coef"]]

#' Exponential-mean GMM for a count with an endogenous exposure
#'
#' Estimates `E(y | x) = exp(x'b + log(expo))` with some regressors
#' endogenous, by the generalised method of moments on the first-order
#' moment conditions alone, as Mullahy (1997) and Windmeijer and Santos
#' Silva (1997) set it out: `sum_i z_i u_i(b) = 0` with `z` the excluded
#' instruments and the exogenous regressors. The residual (`err`):
#'
#' `"mult"` (the default), `u = y exp(-x'b) - 1`, the transformed residual
#' "IV-T" of Mullahy (1997, equations 4-5, p. 589) and the multiplicative
#' model of Windmeijer and Santos Silva (1997, equation 3, p. 284). It is
#' consistent when the unmeasured causes multiply the mean, `y =
#' exp(x'b) h + e` with `E(h | z) = 1`: the omitted-variable model in which
#' observed and unobserved causes enter alike, which Mullahy argues is the
#' natural one, and the default for that reason.
#'
#' `"add"`, `u = y - exp(x'b)`, the additive error of Windmeijer and Santos
#' Silva (1997, equation 2, p. 283; Mullahy's "IV-A", p. 588, which he shows
#' inconsistent under the multiplicative model). The same instruments are
#' not in general orthogonal to both residuals; which holds is an
#' empirical matter that the J test speaks to (Windmeijer and Santos Silva
#' 1997, p. 284; in their application the additive form passes and the
#' multiplicative is rejected, p. 291).
#'
#' The weighting (`step`): `"two"` (the default), the efficient two-step
#' estimator: a first step with `W = (Z'Z)^-1`, the nonlinear
#' instrumental-variables estimator, then `W = S^-1` with `S` the
#' variance of the moments at the first estimate (Windmeijer and Santos
#' Silva 1997, p. 283; Mullahy 1997, p. 589, "a preliminary consistent
#' estimate (e.g., nonlinear two-stage least squares)"); `"one"`, the
#' first step alone; `"iter"`, `S` and the estimate updated in turn until
#' the estimate settles (the "GMM iterated until convergence" of
#' Windmeijer and Santos Silva, table 2 notes). Each step minimises
#' `g'Wg` by Gauss-Newton from the Poisson start below, halving any step
#' that does not lower it.
#'
#' Variance. `S` is the sum over the clusters of `clus` of `(Z_g'u_g)
#' (Z_g'u_g)'` (`se = "cluster"`), or over the rows (`"hc1"`, the
#' `sum_i (y_i - mu_i)^2 z_i z_i'` of Windmeijer and Santos Silva, p. 283).
#' Two-step and iterated: `(G'S^-1 G)^-1`, `G = sum_i z_i du_i / db'`
#' (Mullahy, p. 589; Windmeijer and Santos Silva, p. 284), with `S` from
#' the previous estimate; one step: the sandwich `(G'WG)^-1 G'W S W G
#' (G'WG)^-1` with `S` at the estimate. `ssc = "G"` multiplies it by `G /
#' (G - 1)`, `G` the clusters (rows for `"hc1"`); `"none"` does not.
#' Tests use the normal.
#'
#' In symbols, with \eqn{\eta_i = \log o_i + x_i'b}{eta_i = log o_i + x_i'b},
#' the residual is \eqn{u_i = y_i e^{-\eta_i} - 1}{u_i = y_i exp(-eta_i) - 1}
#' (`"mult"`) or \eqn{u_i = y_i - e^{\eta_i}}{u_i = y_i - exp(eta_i)} (`"add"`),
#' the moments \eqn{g(b) = \sum_i z_i u_i(b)}{g(b) = sum_i z_i u_i(b)} and
#' \eqn{G = \partial g / \partial b'}{G = dg / db'}, and each step solves
#' \deqn{\hat b = \arg\min_b \; g(b)' W g(b), \quad W_1 = (Z'Z)^{-1}, \quad
#'   W_2 = \hat S^{-1}, \quad \hat S = \sum_c (Z_c'u_c)(Z_c'u_c)',}{b =
#'   argmin g(b)' W g(b), W_1 = (Z'Z)^-1, W_2 = S^-1, S = sum_c (Z_c' u_c)
#'   (Z_c' u_c)',}
#' the sum over clusters \eqn{c} (single rows for `"hc1"`, so that
#' \eqn{\hat S = \sum_i u_i^2 z_i z_i'}{S = sum_i u_i^2 z_i z_i'}: the
#' form quoted above for the additive residual, with the multiplicative
#' residual in its place for `"mult"`). Then
#' \deqn{V = (G'\hat S^{-1}G)^{-1} \; (two, iter), \quad V = (G'WG)^{-1}
#'   G'W\hat S W G (G'WG)^{-1} \; (one),}{V = (G' S^-1 G)^-1 (two, iter), V
#'   = (G'WG)^-1 G'W S W G (G'WG)^-1 (one),}
#' times \eqn{G_c / (G_c - 1)} for `ssc = "G"`, and \eqn{J = g(\hat b)'
#' \hat S^{-1} g(\hat b)}{J = g(b)' S^-1 g(b)} on \eqn{q - k} degrees of
#' freedom, \eqn{q} the moment conditions and \eqn{k} the coefficients
#' (with the effects in both, the excluded instruments less the endogenous
#' columns). A small J p-value says the instruments disagree; a large one
#' does not show they are valid.
#'
#' Hansen's J. The criterion `g'S^-1 g` at the two-step (or iterated)
#' estimate, chi-squared on the number of instruments less the number of
#' endogenous columns when they are valid (Mullahy 1997, p. 590); not
#' given for `step = "one"` (its weight is not the efficient one) or when
#' exactly identified.
#'
#' Fixed effects. They enter as indicator columns in both the regressors
#' and the instruments (every level of the first `fe` column, standing for
#' the constant, all but one of the second), so at most 200 levels in all;
#' groups with no counts are dropped first, as in [ppmlfe()]. As `S` has
#' rank at most the number of clusters, the moment conditions (the
#' instruments, the controls and the indicator columns) must be fewer than
#' the clusters: place effects with errors clustered by place cannot be
#' had, and are refused. For many place effects use [ppmlcf()]; the
#' concentrated (mean-scaled) GMM that would absorb them is not built, as
#' neither paper gives it. The start is Poisson-like: each first-set
#' effect at the log of its group's counts over its exposure (the constant
#' at the overall one), everything else at 0.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, count \eqn{y_i}{y_i}, offset
#' \eqn{\log o_i}{log o_i} (`expo`; 0 without it), regressors \eqn{x_i \in
#' \mathbb{R}^k}{x_i} (the endogenous columns, the controls and the
#' effects' indicators), instruments \eqn{z_i \in \mathbb{R}^q}{z_i}
#' (`inst`, the controls and the same indicators), \eqn{q \ge k}{q >= k};
#' \eqn{Z}{Z} the \eqn{n}{n} by \eqn{q}{q} matrix of them. \eqn{W}{W} the
#' weight of the step, \eqn{\hat S}{S_hat} the estimated variance of the
#' moments, \eqn{G_c}{G_c} the number of clusters. The estimand is the
#' \eqn{b}{b} of \eqn{E[y_i \mid x_i, h_i] = o_i e^{x_i^\top b} h_i}{E[y_i
#' | x_i, h_i] = o_i exp(t(x_i) b) h_i}, \eqn{E[h_i \mid z_i] = 1}{E[h_i |
#' z_i] = 1} (`"mult"`), or of \eqn{E[y_i - o_i e^{x_i^\top b} \mid z_i] =
#' 0}{E[y_i - o_i exp(t(x_i) b) | z_i] = 0} (`"add"`); `rr` is
#' \eqn{e^{\hat b_k}}{exp(b_k)} and the intervals \eqn{\hat b_k \pm z_{1 -
#' \alpha/2} \mathrm{se}_k}{b_k +- z_(1 - alpha/2) se_k} on the log scale.
#'
#' @section Assumptions:
#' The moment conditions at the true \eqn{b}{b} (instruments uncorrelated
#' with the residual of the chosen form), identification (\eqn{G}{G} of
#' full column rank \eqn{k}{k} near the solution), and clusters independent
#' with their number large against \eqn{q}{q} (the efficient weight
#' \eqn{\hat S^{-1}}{S^-1} is poor when \eqn{q}{q} is close to \eqn{G_c}{G_c};
#' two-step standard errors are then too small, and no Windmeijer
#' correction is applied). With weak instruments the estimator is biased
#' towards the Poisson fit. The two residuals rest on different models,
#' and the data cannot choose between them beyond the J test.
#'
#' @param data,y,expo,level As in [ppmlfe()].
#' @inheritParams ppmlcf
#' @param x `NULL` or the names of the exogenous controls. For
#'   `print()` and `plot()`, an object of class `expgmm`.
#' @param fe `NULL` (no effects: a constant alone) or the names of one or
#'   two fixed-effect columns, as indicator columns (see Fixed effects).
#' @param clus `NULL` (the first `fe` column) or the name of one cluster
#'   column, for `se = "cluster"`.
#' @param err `"mult"` or `"add"`: the residual.
#' @param step `"two"`, `"one"` or `"iter"`: the weighting.
#' @param se `"cluster"` or `"hc1"`.
#' @param ssc `"G"` or `"none"`: the small-sample factor.
#' @param tol The convergence tolerance: the largest change of a
#'   coefficient relative to 1 plus its size. Default `1e-10`.
#' @param maxit The most Gauss-Newton iterations of a step (and the most
#'   weights for `"iter"`). Default `100`.
#' @param object An object of class `expgmm`.
#' @inheritParams ppmlfe
#' @return An object of class `expgmm`, a list: `coef` (as in [ppmlfe()],
#'   with `rr`; the endogenous columns, then the controls; the effects are
#'   not shown); `j`, one row (`stat`, `df`, `p`; `NA` where not given);
#'   `vcov`; `n`; `nsep`; `ncl`; `err`, `step`, `se`, `ssc`; `iter`,
#'   `conv` and `nw`, the Gauss-Newton iterations of the last step, whether
#'   it converged and the weights used; `fe`, `clus` and `level`.
#'   `summary()` returns `coef`.
#' @references
#'   Mullahy, J. (1997). Instrumental-variable estimation of count data
#'   models: applications to models of cigarette smoking behavior. *Review
#'   of Economics and Statistics*, 79(4), 586-593.
#'   \doi{10.1162/003465397557169}
#'
#'   Windmeijer, F. A. G. and Santos Silva, J. M. C. (1997). Endogeneity in
#'   count data models: an application to demand for health care. *Journal
#'   of Applied Econometrics*, 12(3), 281-294.
#'   \doi{10.1002/(SICI)1099-1255(199705)12:3<281::AID-JAE436>3.0.CO;2-1}
#' @seealso [ppmlcf()], [ppmlfe()], [ivfe()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated: an unmeasured shock v multiplies the mean and moves the
#' # exposure; two instruments, day effects, errors clustered by area
#' set.seed(4)
#' d <- expand.grid(day = 1:10, area = 1:40)
#' d$z1 <- rnorm(nrow(d))
#' d$z2 <- rnorm(nrow(d))
#' v <- rnorm(nrow(d), 0, 0.5)
#' d$pm <- 0.6 * d$z1 - 0.4 * d$z2 + v + rnorm(nrow(d), 0, 0.5)
#' d$crimes <- rpois(nrow(d), exp(0.5 + 0.2 * d$pm + v))
#' f <- expgmm(d, "crimes", endo = "pm", inst = c("z1", "z2"), fe = "day",
#'             clus = "area")
#' f
#' f$j
#' plot(f)
#' # the additive residual, one step
#' summary(expgmm(d, "crimes", endo = "pm", inst = c("z1", "z2"),
#'                fe = "day", clus = "area", err = "add", step = "one"))
#' @export
expgmm <- function(
  data,
  y,
  endo,
  inst,
  x = NULL,
  fe = NULL,
  expo = NULL,
  clus = NULL,
  err = c("mult", "add"),
  step = c("two", "one", "iter"),
  se = c("cluster", "hc1"),
  ssc = c("G", "none"),
  level = 0.95,
  tol = 1e-10,
  maxit = 100
) {
  f <- "expgmm"
  err <- .ckmarg("err", f)
  step <- .ckmarg("step", f)
  se <- .ckmarg("se", f)
  ssc <- .ckmarg("ssc", f)
  d <- .axdat(data, f)
  a <- .axgmck(d, y, endo, inst, x, fe, expo, clus, se, level, tol, maxit, f)
  clus <- a$clus
  level <- a$level
  tol <- a$tol
  maxit <- a$maxit
  rw <- .axgmrows(d, y, fe, expo, f)
  d <- rw$d
  k <- rw$k
  yv <- rw$yv
  m <- .axgmdes(d, endo, inst, x, fe, clus, se, f)
  nc <- m$nc
  r <- .axgmfit(d, yv, rw$off, m$xm, m$zm, m$cc, nc, fe, endo, x, err, step,
                maxit, tol, f)
  tm <- c(endo, x)
  o <- .axgmtab(r, tm, nc, ssc, level)
  v <- o$v
  tab <- o$tab
  jt <- o$jt
  structure(
    list(
      coef = tab,
      j = jt,
      vcov = v,
      n = length(yv),
      nsep = sum(!k),
      ncl = nc,
      err = err,
      step = step,
      se = se,
      ssc = ssc,
      iter = as.integer(r$st[3L]),
      conv = r$st[4L] == 1,
      nw = as.integer(r$st[5L]),
      fe = fe,
      clus = clus,
      level = level
    ),
    class = "expgmm"
  )
}

#' @rdname expgmm
#' @export
print.expgmm <- function(x, ...) {
  cat(
    "expgmm: exponential-mean GMM, ",
    if (x[["err"]] == "mult") "multiplicative" else "additive",
    " residual, ",
    c(one = "one step", two = "two-step", iter = "iterated")[[x[["step"]]]],
    ", ",
    x[["n"]],
    " rows; ",
    if (x[["se"]] == "cluster") {
      paste0("errors clustered by ", x[["clus"]], " (", x[["ncl"]], ")")
    } else {
      "heteroskedasticity-robust errors"
    },
    "\n",
    sep = ""
  )
  if (x[["nsep"]] > 0) {
    cat(x[["nsep"]], " row(s) dropped for groups with no counts\n", sep = "")
  }
  print(x[["coef"]], row.names = FALSE, digits = 4)
  j <- x[["j"]]
  if (!is.na(j$stat)) {
    cat("Hansen J = ", format(j$stat, digits = 4), " on ", j$df,
        " df, p = ", format(j$p, digits = 4), "\n", sep = "")
  }
  invisible(x)
}

#' @rdname expgmm
#' @export
summary.expgmm <- function(object, ...) object[["coef"]]

#' Wind-direction instruments
#'
#' Turns wind directions into indicators of the sector the wind blows
#' from, one sector left out, optionally one set per area so that the same
#' wind may act differently in different parts of a city; from hourly
#' directions it first makes one per day.
#'
#' The choices, and which paper made which:
#'
#' Sectors (`width`, `start`, `edges`). Bondy, Roth and Sager (2020,
#' footnote 18) use quadrants "0-90, 91-180, 181-270" degrees with the
#' fourth left out, whole degrees closed at the top: `edges = "paper"`.
#' The default `"halfopen"` puts a boundary direction in the sector it
#' opens, `[lo, hi)`, which is the same for directions that are not whole
#' numbers. Bondy, Roth and Sager let each of five regions of London have
#' its own set (`area`), 15 instruments; their appendix also ranks four or
#' eight directions by each ward's long-run pollution (table A3), which is
#' not built here.
#'
#' One sector (`sect`). Herrnstadt, Heyes, Muehlegger and Saberian (2019,
#' footnote 24) use one indicator, wind from between 225 and 285 degrees
#' (60 degrees); their table 5 widens it to 75 and 90 degrees without
#' saying where the wider sectors start, so give `sect` as you choose it
#' (for example `c(217.5, 292.5)` for 75 degrees about the same centre).
#'
#' From hours to days (`by`, `avg`, `share`). With `by`, `dir` holds
#' several directions per day (hours) and each group gives one row. `avg =
#' "vector"` (the default) takes the direction of the mean wind vector,
#' `atan2(mean(sin), mean(cos))`, weighted by `spd` when given: Herrnstadt
#' and Muehlegger (2015, footnote 7) point out that 1 and 359 degrees
#' average to north, not south. `avg = "mode"` takes the sector most hours
#' fall in (ties: the first), the "predominant wind direction" of Bondy,
#' Roth and Sager's figure A1. `avg = "mean"` is the plain mean of the
#' angles, wrong across north and given only for comparison. `share =
#' TRUE` instead gives the share of each group's hours in each sector,
#' Bondy, Roth and Sager's instrument ("the share of hours in the 24 hours
#' of each day", footnote 18); `avg` is then not used.
#'
#' Other papers that use the indicators, and their choices. Karamik and
#' von Graevenitz (2022, sec. 3.1) cut the circle into four 90-degree
#' bins, "North-East is equivalent to [0 till 90)", with "the South-West
#' ... the most common wind direction in Germany" left out (`width = 90,
#' base = 3`), the direction averaged per region and day and allowed to act
#' differently in each region (`area`; their robustness check narrows the
#' bins to 60 degrees). Batkeyev and DeRemer (2023, sec. 4.3) use "the
#' `[0,1]` share of weather observations within each time period for which
#' winds are blowing from the southeast, south-by-southeast, or
#' east-by-southeast", the three 22.5-degree points from 101.25 to 168.75
#' degrees (`sect = c(101.25, 168.75)`, `by` the period, `share = TRUE`),
#' for the city's five southern districts and 0 for the northern ones.
#' Singh and Visaria (2021, eq 4) assign each police station the wind of
#' the nearest grid point and use "eight wind direction bins ... based on
#' the octant from which the wind blows", interacted with the nine
#' administrative divisions of Bihar, with "wind from the east as the base"
#' (63 instruments); with octants centred on the compass points that is
#' `width = 45, start = 22.5, base = 2` and `area` the division (the paper
#' does not say where its octants start).
#' Sarmiento (2020, eqs 7-8) enters "wind direction" in an hourly
#' station-level first stage without saying in what form; the sectors here
#' are one form, and the choice should be reported.
#'
#' In symbols, with \eqn{a = (\theta - start) \bmod 360}{a = (theta -
#' start) mod 360} and \eqn{w} = `width`, the sector of direction
#' \eqn{\theta}{theta} is \eqn{\lfloor a / w \rfloor + 1}{floor(a / w) + 1}
#' (`"halfopen"`) or \eqn{\lceil a / w \rceil}{ceiling(a / w)}, with
#' \eqn{a = 0} in the first (`"paper"`). The vector average of the
#' directions \eqn{\theta_h}{theta_h} of a group, with speeds \eqn{s_h} (1
#' without
#' `spd`), is
#' \deqn{\bar\theta = atan2\left(\frac{1}{H} \sum_h s_h \sin\theta_h,
#'   \frac{1}{H} \sum_h s_h \cos\theta_h\right) \bmod 360,}{theta-bar =
#'   atan2(mean(s_h sin theta_h), mean(s_h cos theta_h)) mod 360,}
#' and is `NA` when the mean vector is no longer than \eqn{10^{-9}} times
#' the mean speed.
#'
#' Directions are where the wind blows from, in degrees clockwise from
#' north; 360 is 0. The indicators are instruments only if the wind
#' direction affects the outcome through the exposure alone (see [ivfe()]).
#'
#' @section Setting and notation:
#' Readings \eqn{h = 1, \dots, H}{h = 1, ..., H} of a group (all readings
#' when `by` is `NULL`, each then its own group), direction
#' \eqn{\theta_h}{theta_h} in degrees (where the wind blows from), speed
#' \eqn{s_h}{s_h}; \eqn{w}{w} = `width`, \eqn{m = 360 / w}{m = 360 / w}
#' sectors, \eqn{b}{b} = `base`; with `area`, \eqn{R}{R} areas. The
#' result has \eqn{(m - 1) R}{(m - 1) R} indicator columns, one per sector
#' but the base and area, or with `sect` one column (per area).
#'
#' @section Algorithm:
#' Each direction is reduced modulo 360 and its sector found by the floor
#' (or ceiling) rule above; the indicator of every sector but `base` is
#' set, and with `area` multiplied by the area's indicator. With `by`, the
#' group's direction is first formed by `avg`: `"vector"`, the mean vector
#' above; `"mean"`, the arithmetic mean of the degrees (not circular: 350
#' and 10 average to 180); `"mode"`, the most frequent sector (ties to the
#' lowest-numbered), placed at its middle. `share = TRUE` gives instead
#' the share of the group's readings in each sector. Missing readings are
#' left out of a group. \eqn{O(n)}{O(n)} plus the grouping.
#'
#' @section Assumptions:
#' The directions are in degrees from north, of where the wind comes
#' from; a source that reports where it blows to must be turned by 180
#' first. As instruments the indicators need the exclusion restriction of
#' [ivfe()]; with many sectors by many areas the first stage is weak per
#' instrument, which `eff` in [ivfe()] measures.
#'
#' @param dir Wind directions in degrees (numbers; `NA` gives a row of
#'   `NA`, and is left out of a group's average).
#' @param width The width of a sector in degrees; it must divide 360 into
#'   at most 67108864 (2^26) sectors. Default `90`.
#' @param start Where the first sector begins, in degrees. Default `0`.
#' @param area `NULL` or the area of each direction (labels; constant
#'   within a `by` group): one set of indicators per area, in sorted order
#'   of the labels.
#' @param base The sector left out, counted from 1. Default `1`.
#' @param sect `NULL`, or two numbers `c(from, to)` in degrees: then one
#'   indicator, 1 when the wind blows from between `from` (included) and
#'   `to` (excluded), going clockwise; `width`, `start`, `base` and `edges`
#'   are not used.
#' @param edges `"halfopen"` or `"paper"`.
#' @param by `NULL`, or a group (day, or place and day) for each direction.
#' @param avg `"vector"`, `"mode"` or `"mean"`: how a group's directions
#'   become one.
#' @param share `TRUE` for the shares of each group's directions in each
#'   sector. Default `FALSE`.
#' @param spd `NULL` (every reading weighted 1) or wind speeds, weights
#'   of the vector average.
#' @return A numeric matrix, one row per direction (or per `by` group,
#'   named by it), columns named `"w<from>_<to>"`, with `":<area>"` added
#'   when `area` is given. With `by`, the attribute `"dir"` holds the
#'   group's direction (for `share`, its vector average); a group whose
#'   winds cancel, or are calm, has no direction (`NA`) and no sector.
#' @references
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2019). Air
#'   pollution as a cause of violent crime. Working paper.
#'
#'   Herrnstadt, E. and Muehlegger, E. (2015). Air pollution and criminal
#'   activity: evidence from Chicago microdata. NBER Working Paper 21787.
#'   \doi{10.3386/w21787}
#'
#'   Karamik, Y. and von Graevenitz, K. (2022). Gone with the wind: the
#'   effect of air pollution on crime. Evidence from Germany. ZEW Mannheim
#'   working paper. \doi{10.2139/ssrn.4130091}
#'
#'   Batkeyev, B. and DeRemer, D. R. (2023). Mountains of evidence: the
#'   effects of abnormal air pollution on crime. *Journal of Economic
#'   Behavior and Organization*, 210, 288-319.
#'   \doi{10.1016/j.jebo.2023.04.009}
#'
#'   Sarmiento, L. (2020). I am innocent: hourly variations in air
#'   pollution and crime behavior. DIW Berlin Discussion Paper.
#'   \doi{10.2139/ssrn.3639084}
#'
#'   Singh, T. P. and Visaria, S. (2021). Up in the air: air pollution and
#'   crime. Evidence from India. Working paper, Hong Kong University of
#'   Science and Technology. \doi{10.31235/osf.io/hs4xj}
#' @seealso [ivfe()], [ppmlcf()], [invsn()], [dwnexp()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' windiv(c(10, 100, 200, 300))
#' # the paper's whole-degree quadrants: 90 is in the first
#' windiv(c(90, 91), edges = "paper")
#' # quadrants by region, as in London
#' windiv(c(10, 100, 200, 300), area = c("east", "east", "west", "west"))
#' # one westerly sector
#' windiv(c(230, 300), sect = c(225, 285))
#' # hours to days: 350 and 10 degrees average to north
#' windiv(c(350, 10, 100, 120), by = c(1, 1, 2, 2))
#' windiv(c(350, 10, 100, 120), by = c(1, 1, 2, 2), share = TRUE)
#' @export
windiv <- function(
  dir,
  width = 90,
  start = 0,
  area = NULL,
  base = 1,
  sect = NULL,
  edges = c("halfopen", "paper"),
  by = NULL,
  avg = c("vector", "mode", "mean"),
  share = FALSE,
  spd = NULL
) {
  f <- "windiv"
  edges <- .ckmarg("edges", f)
  avg <- .ckmarg("avg", f)
  a <- .axwdck(dir, width, start, area, base, sect, share, spd, f)
  dir <- a$dir
  width <- a$width
  start <- a$start
  base <- a$base
  nb <- a$nb
  gl <- NULL
  if (!is.null(by)) {
    g <- .axwdby(dir, by, spd, area, share, sect, width, start, base, edges,
                 avg, nb, f)
    if (share) return(g$m)
    dir <- g$dir
    area <- g$area
    gl <- g$gl
  }
  m <- .axwdbin(dir, sect, width, start, area, base, edges, nb)
  if (!is.null(gl)) {
    rownames(m) <- gl
    attr(m, "dir") <- dir
  }
  m
}

#' Temperature inversions
#'
#' The instrument of Bondy, Roth and Sager (2020, p. 566-567): "the
#' continuous difference between temperatures at the ground level and
#' temperatures at circa 750 m altitude (925 hectopascals (hPa) pressure
#' level)". On most days the air cools with height; in an inversion it is
#' warmer above than at the ground, and pollutants are trapped near the ground.
#'
#' The choices. The paper does not say which temperature is subtracted
#' from which: `sign = "upper"` (the default) gives the upper temperature
#' less the ground one, positive in an inversion; `sign = "ground"` the
#' reverse, as the paper's words run. `inv` is 1 in an inversion (upper
#' warmer than ground) whatever the sign; the indicator, rather than the
#' continuous difference, is the other common form of the instrument. With
#' `brk`, `bin` gives the strength in bins of the difference (by the
#' chosen sign), for an instrument that lets weak and strong inversions act
#' differently.
#'
#' From readings to days (`by`, `rule`). Batkeyev and DeRemer (2023, sec.
#' 4.3, p. 297) compare a station at the city's elevation with one in its
#' high southeast corner, read every three hours, and define "a dummy
#' which equals 1 if within a day all low-elevation temperature readings
#' are less than high-elevation temperature readings" (`by` the day, `rule
#' = "all"`, the default), a demanding standard that still finds
#' inversions on more than 35% of their days; where evening readings were
#' missing they use the readings there are, as `"all"` does here.
#' `"any"` and `"mean"` are weaker rules, and `diff` (the mean difference)
#' is the continuous form of their appendix (sec. A3). Their other
#' instrument, the share of a period's readings with the wind from the
#' mountains (from the southeast, south-by-southeast or east-by-southeast,
#' 101.25 to 168.75 degrees), set to 0 for the districts far from the
#' mountains, is [windiv()] with `sect = c(101.25, 168.75)`, `by` the
#' period and `share = TRUE`.
#'
#' Cautions. Inversions cover large areas (the paper's satellite readings
#' are on a grid of about 110 by 70 km), so they vary little between places
#' in a city; Bondy, Roth and Sager use them at the borough and city level
#' and report a weaker first stage there than for wind (their table 5). As
#' an instrument the inversion must affect the outcome only through the
#' exposure; inversions come with cold, still, clear weather, which may
#' change what people do as well, so weather controls matter (see [ivfe()]).
#'
#' Cautions from a review of 81 studies that use the instrument (Yamada
#' 2026, section 7 and table 8, pp. 24-25), whose nine checks the help
#' here follows. The instrument's strong first stages, mostly from China,
#' do not carry over: in Sub-Saharan Africa and South Asia definitions
#' drawn from published practice gave first stages that were strong yet
#' second stages of opposite sign, and an inversion day moved PM2.5 by
#' about one microgram per cubic metre, small beside the direct effects of
#' the cold, still weather that comes with it, so the exclusion
#' restriction fails through weather and season. The checks: (1) the
#' reference layers must lie above ground everywhere in the study area;
#' (2) the temperatures should be taken at local dawn; (3) report the
#' share of zeros and the support of the instrument (the `diag` attribute
#' of the result gives them); (4) estimate with both a pressure-level and
#' a surface-layer definition and report both; (5) report the first stage
#' in physical units relative to the mean exposure, not only its F (the
#' `fstab` table of [ivfe()]); (6) where two definitions are available,
#' test them against each other (an over-identification test across
#' them; not computed here); (7) run a placebo outcome without a pollution
#' pathway (any outcome in [ivfe()] or [ppmlcf()]); (8) check robustness
#' to place-by-month fixed effects; (9) validate the exposure against
#' ground monitors at the scale of the contrasts used.
#'
#' @section Setting and notation:
#' Readings \eqn{h}{h} (rows), groups \eqn{g}{g} (`by`). With \eqn{T^{up}}{T^up}
#' and \eqn{T^{low}}{T^low} the two temperatures,
#' \eqn{\Delta = T^{up} - T^{low}}{Delta = T^up - T^low} (`"upper"`) or
#' \eqn{-\Delta}{-Delta}
#' (`"ground"`) is `diff` and \eqn{inv = 1(\Delta > 0)}{inv = 1 when Delta >
#' 0}. With `by`, over the \eqn{n_g} readings of group \eqn{g} with both
#' temperatures, `diff` is the mean difference and \eqn{inv_g =
#' \prod_h 1(\Delta_h > 0)}{inv_g = 1 when every Delta_h > 0} (`"all"`),
#' \eqn{\max_h 1(\Delta_h > 0)}{1 when some Delta_h > 0} (`"any"`) or
#' \eqn{1(\bar\Delta_g > 0)}{1 when mean Delta_g > 0} (`"mean"`).
#'
#' @section Algorithm:
#' Element by element: the difference by `sign`, the indicator \eqn{\Delta
#' > 0}{Delta > 0} (equal temperatures are not an inversion), the bins by
#' `cut(diff, brk)` (right-closed). With `by`, the readings with both
#' temperatures are grouped (groups sorted), `n` counted, `diff` averaged
#' and `inv` set by `rule`; a group without such a reading has `NA`.
#' `diag` counts the rows (or groups) with a value, the share with
#' \eqn{inv = 0}{inv = 0} and the range of `diff`. \eqn{O(n)}{O(n)}.
#'
#' @section Assumptions:
#' The two series are at the same place and time and in the same unit;
#' the upper one is a real layer above the ground everywhere (check 1
#' above), and readings near dawn are what an inversion measure needs
#' (check 2). The rule `"all"` over readings with gaps judges a day by
#' the readings it has, which favours inversions on days with few.
#'
#' @param tlow Temperatures at the ground (numbers, `NA` allowed).
#' @param tup Temperatures aloft, at the same places and times, in the same
#'   unit.
#' @param sign `"upper"` or `"ground"`: which temperature comes first.
#' @param brk `NULL` or the breaks of the bins of the difference (as in
#'   [cut()], right-closed).
#' @param by `NULL` or the group of each reading (a day, say): one row per
#'   group, as below.
#' @param rule With `by`, when a group is an inversion: `"all"` (every
#'   reading with both temperatures inverted), `"any"` or `"mean"` (the
#'   mean difference above 0).
#' @return A data frame: `diff`, the difference by `sign`; `inv`, 1 when
#'   `tup` is above `tlow` and 0 otherwise (`NA` where a temperature is
#'   missing); and with `brk`, `bin`, a factor. With `by`, one row per
#'   group, sorted: `by`, `n` (the readings with both temperatures), `diff`
#'   (their mean difference), `inv` (by `rule`; `NA` without a reading)
#'   and `bin`. The attribute `"diag"` is a one-row data frame: `n`, the
#'   rows (groups) with both temperatures; `zero`, the share of them
#'   without an inversion; `min`, `max`, the support of `diff`.
#' @references
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Yamada, H. (2026). When the air doesn't move the data: the thermal
#'   inversion instrument in developing countries. Keio-IES Discussion
#'   Paper DP2026-018, Keio University.
#'
#'   Batkeyev, B. and DeRemer, D. R. (2023). Mountains of evidence: the
#'   effects of abnormal air pollution on crime. *Journal of Economic
#'   Behavior and Organization*, 210, 288-319.
#'   \doi{10.1016/j.jebo.2023.04.009}
#' @seealso [windiv()], [ivfe()], [ppmlcf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' invsn(c(10, 5, 2), c(8, 6, 2))
#' # three-hourly readings, one row per day: inverted when every reading is
#' invsn(c(1, 2, 3, 1, 2, 3), c(4, 5, 6, 4, 1, 6), by = c(1, 1, 1, 2, 2, 2))
#' invsn(c(10, 5, 2), c(8, 6, 2), sign = "ground", brk = c(-Inf, -1, 0, Inf))
#' # the share of days without an inversion and the support (check 3)
#' attr(invsn(c(10, 5, 2), c(8, 6, 2)), "diag")
#' @export
invsn <- function(tlow, tup, sign = c("upper", "ground"), brk = NULL,
                  by = NULL, rule = c("all", "any", "mean")) {
  f <- "invsn"
  sign <- .ckmarg("sign", f)
  rule <- .ckmarg("rule", f)
  .axinck(tlow, tup, f)
  up <- as.numeric(tup) - as.numeric(tlow)
  if (!is.null(by)) return(.axinby(up, by, sign, rule, brk, f))
  r <- data.frame(
    diff = if (sign == "upper") up else -up,
    inv = as.integer(up > 0)
  )
  if (!is.null(brk)) {
    .axinbrk(brk, f)
    r$bin <- .axcut(r$diff, brk)
  }
  attr(r, "diag") <- .axindg(up, r$diff)
  r
}

#' Irrelevant-day placebo
#'
#' Refits an estimator with the exposure taken from other days of the same
#' place, leads and lags in one call, and returns one table of
#' coefficients, the same day first. This is the placebo of Bondy, Roth
#' and Sager (2020, table A1 and footnote 27: 7, 31 and 365 days back and
#' forward) and of Herrnstadt, Heyes, Muehlegger and Saberian (2019, table
#' 9: 100 days); `shifts = c(-365, -100, -31,` `-7, 7, 31, 100, 365)` runs both.
#'
#' What it can show: if pollution on irrelevant days predicts crime as
#' well as pollution on the day does, the estimate is picking up something
#' slow (a season, a trend, a place that is polluted and violent for other
#' reasons) that the fixed effects did not remove. What it cannot show: a
#' cause on the same day that moves with the exposure (a heat wave, an
#' event) passes this test, and so does a wrong instrument; a null placebo
#' is necessary for, not proof of, a causal reading. Shifted exposure is
#' correlated with same-day exposure when pollution persists, so a small
#' placebo coefficient is expected even then.
#'
#' The shift is by the day's value, \eqn{\tilde x_{u,t} = x_{u,t+s}}{x~_u,t
#' = x_u,t+s} for shift \eqn{s}: row `(place, day)` gets the value of
#' `(place, day + shift)` and is dropped when that row does not exist;
#' `n` reports the rows left. For the instrumental-variable estimators the
#' papers do not say what is moved: `shift = "both"` (the default) moves
#' the exposure `var` and the columns in `with` (the instruments) together,
#' a placebo of the whole design on another day; `"x"` moves the exposure
#' alone and keeps the same-day instruments; `"z"` moves the instruments
#' alone (a reduced-form placebo).
#'
#' @section Setting and notation:
#' Places \eqn{u}{u} (`unit`), days \eqn{t}{t} (`day`), the exposure
#' \eqn{x_{u,t}}{x_u,t} (`var`) and the moved columns; shifts \eqn{s \in
#' S}{s in S} (`shifts`), with \eqn{s = 0}{s = 0} the original fit.
#' \eqn{\hat b(s)}{b_hat(s)} is the coefficient of `var` of the estimator
#' fitted on the rows \eqn{(u, t)}{(u, t)} for which \eqn{(u, t + s)}{(u, t
#' + s)} exists, with \eqn{x_{u,t}}{x_u,t} replaced by \eqn{x_{u,t+s}}{x_u,t+s};
#' `se`, `lo`, `hi` and `p` are that fit's own.
#'
#' @section Algorithm:
#' For each shift the day of every row is moved by \eqn{s}{s} (days as
#' numbers, dates as day counts), the shifted values are matched by place
#' and day, unmatched rows dropped, and `est` is called on the rest with
#' `...`; one fit per shift and one for \eqn{s = 0}{s = 0}. No adjustment
#' for testing several shifts is made.
#'
#' @section Assumptions:
#' The placebo is informative only when the exposure has little
#' persistence beyond the shift: the correlation of \eqn{x_{u,t}}{x_u,t}
#' with \eqn{x_{u,t+s}}{x_u,t+s} makes \eqn{\hat b(s)}{b_hat(s)} about
#' that correlation times \eqn{\hat b(0)}{b_hat(0)} even with no bias.
#' The fits at different shifts use different rows, so their differences
#' are not tests of equal coefficients.
#'
#' @inheritParams smkiv
#' @inheritParams dosebin
#' @param unit,day The names of the place and day columns; days are
#'   numbers or dates (one per unit at most).
#' @param shifts The leads and lags in days, whole numbers other than 0;
#'   negative is the past.
#' @param est The estimator: [ppmlfe()], [ivfe()] or [ppmlcf()], or
#'   another function with a `data` argument returning a list with `coef`
#'   holding a row whose `term` is `var`.
#' @param with `NULL` or the names of other columns to move (the instruments).
#' @param shift `"both"`, `"x"` or `"z"`: what is moved.
#' @param ... The other arguments of `est` (`y`, `x`, `fe`, ...).
#'   For `plot()`, passed to the base-graphics call.
#' @param object,x An object of class `plcday` (for the methods).
#' @return An object of class `plcday`, a list: `tab`, a data frame with
#'   one row per shift, 0 (the same day) first (`shift`, `est`, `se`,
#'   `lo`, `hi`, `p`, `n`); `var`, `shift`. `summary()` returns `tab`.
#' @references
#'   Bondy, M., Roth, S. and Sager, L. (2020). Crime is in the air: the
#'   contemporaneous relationship between air pollution and crime.
#'   *Journal of the Association of Environmental and Resource Economists*,
#'   7(3), 555-585. \doi{10.1086/707127}
#'
#'   Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2019). Air
#'   pollution as a cause of violent crime. Working paper.
#' @seealso [ppmlfe()], [ivfe()], [ppmlcf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated: crime responds to same-day pollution only
#' set.seed(4)
#' d <- expand.grid(day = 1:80, area = 1:12)
#' d$pm <- rnorm(nrow(d), 20, 5)
#' d$crimes <- rpois(nrow(d), exp(0.5 + 0.03 * d$pm))
#' p <- plcday(d, "pm", "area", "day", shifts = c(-7, 7), y = "crimes",
#'             x = "pm", fe = c("area", "day"))
#' p
#' plot(p)
#' @export
plcday <- function(
  data,
  var,
  unit,
  day,
  shifts = c(-365, -31, -7, 7, 31, 365),
  est = ppmlfe,
  with = NULL,
  shift = c("both", "x", "z"),
  ...
) {
  f <- "plcday"
  shift <- .ckmarg("shift", f)
  d <- .axdat(data, f)
  tv <- .axpdck(d, var, unit, day, with, shift, est, shifts, f)
  uc <- .axcode(d[[unit]])$c
  mv <- switch(shift, both = c(var, with), x = var, z = with)
  fit <- function(ds) .clas(f, est(data = ds, ...))
  rows <- lapply(c(0, shifts), .axpdrow, d = d, uc = uc, tv = tv, mv = mv,
                 var = var, fit = fit, f = f)
  structure(
    list(tab = do.call(rbind, rows), var = var, shift = shift),
    class = "plcday"
  )
}

#' @rdname plcday
#' @export
print.plcday <- function(x, ...) {
  cat("plcday: the coefficient of ", x[["var"]],
      " with values of other days (shift 0 is the same day; moved: ",
      x[["shift"]], ")\n", sep = "")
  print(x[["tab"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname plcday
#' @export
summary.plcday <- function(object, ...) object[["tab"]]

#' The upwind and downwind design around a road or a point source
#'
#' Compares counts on the downwind side of a pollution source with counts
#' on its upwind side on the same day, the design of Herrnstadt, Heyes,
#' Muehlegger and Saberian (2021) for the interstates of Chicago (first as
#' Herrnstadt and Muehlegger 2015). The upwind side shares the day's
#' weather and everything else about the day near that road, so it is the
#' control for the downwind side; the side fixed effects take out what
#' differs between the two sides on every day.
#'
#' What a user must supply, for any city and any source: planar
#' coordinates (projected, in one unit such as metres) of each area and of
#' each source; the daily wind direction at each row (where the wind blows
#' from, degrees clockwise from north, the direction of the day's mean
#' wind vector: see [windiv()]); and the count of each area and day. A
#' source is a straight segment (`x1`, `y1` given; split a bending road
#' into straight segments, as the paper splits I-90) or a point (`x1`,
#' `y1` `NA`: a stack, a port, an airport).
#'
#' The classification (crimlab's kernel, following the paper's rules). An
#' area belongs to a source within `band` of it. For a segment, the side of
#' the area is set by which side of the line it lies on; the area is
#' downwind on a day when the direction the wind blows to is within `tol`
#' degrees of the line orthogonal to the road pointing to its side, upwind
#' when within `tol` of the opposite direction, and the day is dropped for
#' that road otherwise (wind along the road). For a point source the same
#' rule applies to the direction from the source to the area: this extends
#' the design and is not in the papers. In symbols, with \eqn{\theta}{theta} the
#' direction the wind blows from, the wind blows to \eqn{t = (-\sin\theta,
#' -\cos\theta)}{t = (-sin(theta), -cos(theta))} (east, north); with
#' \eqn{\nu}{nu}
#' the normal of the road towards the area (for a point, the vector from the
#' source to the area) and \eqn{\phi}{phi} the angle between \eqn{t} and
#' \eqn{\nu}{nu} in
#' degrees, the row is downwind when \eqn{\phi \le tol}{phi <= tol}, upwind when
#' \eqn{\phi
#' \ge 180 - tol}{phi >= 180 - tol}, and along otherwise. The distance to a
#' segment is to its
#' nearest point (the foot of the perpendicular, clamped to the ends); an
#' area on the line itself is `onsource`.
#'
#' The choices, with the paper's own first:
#'
#' * `tol`: 60 degrees in the paper's main results (p. 12); 30 to 90 in its
#'   robustness table (pp. 15-16).
#' * `band`: one mile (1609 m) in the paper (footnote 23); a quarter mile
#'   to one mile in its robustness table. `dist` (breaks of distance) gives
#'   one downwind coefficient per ring instead, the paper's finding that
#'   the effect declines with distance.
#' * `twin`, areas within `band` of two sources: `"drop"` as the paper
#'   (p. 11-12); `"near"` gives them to the nearer source; `"keep"` counts
#'   them for each source.
#' * `norm`, the outcome: `"mean"`, counts divided by their mean over the
#'   rows used, least squares (the paper's main tables: the coefficient is
#'   a share of the mean count); `"none"`, raw counts, least squares;
#'   `"log"`, `log(1 + y)`, least squares; `"pois"`, the Poisson
#'   pseudo-likelihood of [ppmlfe()] (the paper's appendix table A.1).
#' * `wx`: weather columns interacted with the side effects, the paper's
#'   equation (4), p. 14, which lets each side respond to the weather in
#'   its own way (one side's interactions are left out: the route-date
#'   effects absorb the weather itself).
#' * `se`: `"hc1"` (the default), robust errors as the paper reports;
#'   `"cluster"` (by `clus`, such as side-month or side-year as in its
#'   appendix table A.2), `"twoway"`, `"nw"` (Newey-West within each side
#'   over days, its appendix too) or `"boot"`, as in [ppmlfe()]. Stata's
#'   robust errors use `n / (n - K)`; here that is `ssc = "nk"`.
#'
#' The estimate is the paper's equation (3), p. 12,
#' \deqn{y_{ist} = a_{is} + g_{it} + b \, downwind_{ist} + e_{ist},}{y_ist =
#'   a_is + g_it + b downwind_ist + e_ist,}
#' with route-side fixed effects \eqn{a_{is}} and route-date fixed effects
#' \eqn{g_{it}}; with `agg = TRUE` the counts of the
#' areas on one side of one segment are summed by day first, as the paper
#' counts crimes by interstate side and day. Without aggregation (and for
#' point sources) the first effect is the area.
#'
#' Placebos. Run the design on an outcome the exposure should not affect
#' (the paper uses property crime); and, with `offs`, move every segment
#' sideways by each offset and re-estimate, the paper's placebo
#' interstates drawn parallel to I-290 a mile apart (pp. 17-18): the effect
#' should peak at offset 0.
#'
#' @section Setting and notation:
#' Routes (sources) \eqn{i}{i}, sides \eqn{s}{s} (the two sides of a
#' segment; for a point source, the areas), days \eqn{t}{t}; areas
#' \eqn{a}{a} with coordinates \eqn{(x_a, y_a)}{(x_a, y_a)};
#' \eqn{downwind_{ist}}{downwind_ist} the indicator of the classification
#' above (one per ring with `dist`), \eqn{y_{ist}}{y_ist} the outcome as
#' `norm` makes it. The estimand \eqn{b}{b} is the difference in the
#' outcome between the downwind and the upwind side of the same route on
#' the same day, averaged over routes and days; with `norm = "mean"` it is
#' a share of the mean count and with `"pois"` a log rate ratio.
#'
#' @section Algorithm:
#' (1) Each area is assigned to the sources within `band` (by the
#' distance to the segment or point; `twin` settles areas near two), and
#' its side found by the sign of the cross product with the segment's
#' direction. (2) Each row is classified from \eqn{\phi}{phi}; rows along
#' the road, without a source or with a missing wind are dropped and
#' counted in `class`. (3) With `agg`, the counts are summed by route,
#' side and day. (4) The outcome is transformed by `norm` and fitted with
#' [ivfe()] (least squares) or [ppmlfe()] (`"pois"`) with the route-side
#' and route-date effects absorbed, `wx` interactions added as columns,
#' and the errors of `se`. (5) With `offs`, steps (1) to (4) rerun with
#' every segment moved by each offset along its left normal.
#'
#' @section Assumptions:
#' Identification comes from the day-to-day change of which side is
#' downwind: it needs the wind direction to be as good as random with
#' respect to other causes of the outcome that differ between the two
#' sides on the same day, and the side effects to capture fixed
#' differences between the sides. Straight segments and one wind per row
#' are assumed; the planar coordinates must be projected (in degrees of
#' longitude and latitude the angles are distorted). The rows of one side
#' are correlated over days: robust (`"hc1"`) errors ignore that, and
#' clustering by side or Newey-West errors are safer.
#'
#' @param data A data frame, one row per area and day.
#' @inheritParams rddens
#' @inheritParams jntx
#' @param ax,ay The names of the columns of the areas' planar coordinates.
#' @param day The name of the day column.
#' @param wind The name of the wind-direction column (degrees, blowing from).
#' @param src A data frame of sources: columns `x0`, `y0`, and `x1`, `y1`
#'   (`NA` for a point source; the columns may be left out when every
#'   source is a point).
#' @param area `NULL` or the name of the area column (needed for point
#'   sources and for `agg = FALSE`).
#' @param tol The angle in degrees, above 0 and at most 90. Default `60`.
#' @param band The largest distance of an area from its source, in the
#'   coordinates' unit. Default `Inf`.
#' @param dist `NULL` (one downwind term) or increasing breaks of distance
#'   from 0 for rings.
#' @param twin `"drop"`, `"near"` or `"keep"`.
#' @param agg `TRUE` to sum the areas on each side of each segment by day.
#'   Default `TRUE`.
#' @param norm `"mean"`, `"none"`, `"log"` or `"pois"`.
#' @param wx `NULL` or the names of weather columns, constant within a side
#'   and day.
#' @param se,ssc,lag,nboot,seed As in [ppmlfe()]; the units of `"nw"` are
#'   the sides (areas) and the time is `day`. Default `nboot = 199`.
#' @param clus `NULL` (for `"cluster"`, the sides) or the names of cluster
#'   columns, constant within each side (area) and day.
#' @param offs `NULL` or offsets (in the coordinates' unit, positive to the
#'   left of each segment) for the placebo segments; segments only.
#' @param object,x An object of class `updwn` (for the methods).
#' @return An object of class `updwn`, a list: `coef`, the rows of the
#'   downwind terms (one, or one per ring); `class`, the rows by outcome of
#'   the classification (`downwind`, `upwind`, `along` (wind along the road
#'   or crosswind), `nosource`, `twosources`, `onsource`, `missing`); `n`,
#'   the rows of the fit; `fit`, the fit; `placebo`, `NULL` or one row per
#'   offset (`off`, `est`, `se`, `lo`, `hi`, `p`, `n`); `norm`, `tol`,
#'   `band`. `summary()` returns `coef`, with the placebo rows when there
#'   are any.
#' @references
#'   Herrnstadt, E., Heyes, A., Muehlegger, E. and Saberian, S. (2021). Air
#'   pollution and criminal activity: microgeographic evidence from
#'   Chicago. *American Economic Journal: Applied Economics*, 13(4),
#'   70-100. \doi{10.1257/app.20190091}
#'
#'   Herrnstadt, E. and Muehlegger, E. (2015). Air pollution and criminal
#'   activity: evidence from Chicago microdata. NBER Working Paper 21787.
#'   \doi{10.3386/w21787}
#' @seealso [ppmlfe()], [ivfe()], [gplume()] for the concentration
#'   downwind of a stack
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated: a road along the x axis, areas on both sides, crime up 10%
#' # on the downwind side
#' set.seed(5)
#' a <- data.frame(area = 1:40, ax = runif(40, 0, 5000),
#'                 ay = runif(40, -4000, 4000))
#' d <- merge(a, data.frame(day = 1:120))
#' d$wind <- runif(120, 0, 360)[d$day]
#' blowsn <- cos((d$wind + 180) * pi / 180)  # +1 when the wind blows north
#' dn <- abs(d$ay) < 1600 &
#'   ((d$ay > 0 & blowsn > 0.5) | (d$ay < 0 & blowsn < -0.5))
#' d$crimes <- rpois(nrow(d), 3 * (1 + 0.1 * dn))
#' road <- data.frame(x0 = 0, y0 = 0, x1 = 5000, y1 = 0)
#' u <- updwn(d, "crimes", "ax", "ay", "day", "wind", road, band = 1600,
#'            offs = c(-1600, 0, 1600))
#' u
#' plot(u)
#' # the Poisson model and two distance rings
#' summary(updwn(d, "crimes", "ax", "ay", "day", "wind", road, band = 1600,
#'               norm = "pois", dist = c(0, 500, 1600)))
#' @export
updwn <- function(
  data,
  y,
  ax,
  ay,
  day,
  wind,
  src,
  area = NULL,
  tol = 60,
  band = Inf,
  dist = NULL,
  twin = c("drop", "near", "keep"),
  agg = TRUE,
  norm = c("mean", "none", "log", "pois"),
  wx = NULL,
  se = c("hc1", "cluster", "twoway", "nw", "boot"),
  ssc = c("G", "nk", "none"),
  clus = NULL,
  lag = NULL,
  nboot = 199,
  seed = NULL,
  offs = NULL,
  level = 0.95
) {
  f <- "updwn"
  twin <- .ckmarg("twin", f)
  norm <- .ckmarg("norm", f)
  se <- .ckmarg("se", f)
  ssc <- .ckmarg("ssc", f)
  d <- .axdat(data, f)
  sc <- .axudsrc(d, y, ax, ay, day, wind, area, clus, wx, src, f)
  s0 <- sc$s0
  t0 <- sc$t0
  s1 <- sc$s1
  t1 <- sc$t1
  line <- sc$line
  a <- .axudck(tol, band, dist, agg, area, line, offs, se, clus, level, f)
  tol <- a$tol
  band <- a$band
  level <- a$level
  p <- .axudprep(d, y, ax, ay, day, wind, wx, area, se, f)
  run <- function(a0, b0, a1, b1) {
    kc <- .axudcls(p$xy, p$wd, a0, b0, a1, b1, band, tol, twin)
    ce <- .axudcell(kc$k, dist, line, agg, area, p$av, p$dv, d, clus, wx, f)
    ed <- .axuddat(p$yv, ce$rw, ce$ring, ce$sr, ce$dn, ce$g, ce$cell,
                   ce$sdy, p$tnum, d, dist, clus, wx)
    r <- .axudfit(ed$e, ed$xs, se, ssc, clus, norm, lag, nboot, seed, level,
                  f)
    list(
      fit = r,
      tab = kc$tb,
      n = nrow(ed$e),
      coef = r$coef[r$coef$term %in% ed$xs, , drop = FALSE]
    )
  }
  r0 <- run(s0, t0, s1, t1)
  pl <- NULL
  if (!is.null(offs)) pl <- .axudplc(offs, s0, t0, s1, t1, run, f)
  structure(
    list(coef = r0$coef, class = r0$tab, n = r0$n, fit = r0$fit, placebo = pl,
         norm = norm, tol = tol, band = band),
    class = "updwn"
  )
}

#' @rdname updwn
#' @export
print.updwn <- function(x, ...) {
  cat(
    "updwn: downwind against upwind, ",
    x[["n"]],
    " side (area) days, outcome ",
    c(
      mean = "over its mean",
      none = "as counts",
      log = "log(1 + y)",
      pois = "by Poisson"
    )[[x[["norm"]]]],
    ", tolerance ",
    format(x[["tol"]]),
    " degrees\n",
    sep = ""
  )
  print(x[["coef"]], row.names = FALSE, digits = 4)
  cat("rows by classification:\n")
  print(x[["class"]])
  if (!is.null(x[["placebo"]])) {
    cat("placebo segments moved sideways:\n")
    print(x[["placebo"]], row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' @rdname updwn
#' @export
summary.updwn <- function(object, ...) {
  cf <- object[["coef"]]
  if (is.null(object[["placebo"]])) return(cf)
  cbind(off = c(rep(NA, nrow(cf)), object[["placebo"]][["off"]]),
        rbind(cf[c("est", "se", "lo", "hi", "p")],
              object[["placebo"]][c("est", "se", "lo", "hi", "p")]))
}

#' Join an exposure table to counts by place and day
#'
#' Makes the analysis table of the estimators of this family: the rows of
#' the outcome table (place, day, count, ...) with the exposure of the same
#' place and day joined on. Exposure may come from monitors (assigned to
#' areas beforehand, for example by inverse squared distance from the three
#' nearest, as Bondy, Roth and Sager do) or from crimlab's dispersion
#' functions ([gplume()], [plmfld()]).
#'
#' Duplicate keys in either table are refused: a place with two exposures
#' on one day has no single value to join. Outcome rows without an
#' exposure are left out of `data` and counted in `nout` (their keys in
#' `unout`); exposure rows without an outcome are counted in `nexp`. Keys
#' are compared as text, so a day given as a date in one table must be a
#' date in the other.
#'
#' Errors: `expo` or `outc` not a data frame; `by` not names, or with
#' duplicates; a key column missing from either table, or with missing
#' values; `expo` with no column besides the keys; a column other than the
#' keys in both tables; duplicate keys in either table; no outcome row
#' with an exposure.
#'
#' @param expo The exposure table: a data frame with the key columns and
#'   one or more value columns.
#' @param outc The outcome table: a data frame with the key columns.
#' @param by The names of the key columns, in both tables (default
#'   `c("area", "day")`).
#' @param object,x An object of class `expjn`.
#' @inheritParams freqtbl
#' @return An object of class `expjn`, a list: `data`, the joined table
#'   (an inner join: the outcome rows that have an exposure, in the
#'   outcome table's order, with its columns and types, then the
#'   exposure's other columns with theirs; row names reset); `nout` and
#'   `nexp` (integer counts of the outcome rows without an exposure and of
#'   the exposure rows without an outcome); `unout`, a data frame of the
#'   key columns of the outcome rows left out, in their order.
#'   `summary()` returns the counts as a data frame. Nothing is computed:
#'   values are copied. In the example, outcome row (`b`, 2) has no
#'   exposure, so `data` has three rows, `nout` is 1 and `nexp` 0.
#' @seealso [ppmlfe()], [plmfld()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ex <- data.frame(
#'   area = c("a", "a", "b"),
#'   day = c(1, 2, 1),
#'   pm = c(10, 12, 8)
#' )
#' oc <- data.frame(area = c("a", "a", "b", "b"), day = c(1, 2, 1, 2),
#'                  crimes = c(3, 1, 0, 2))
#' j <- expjn(ex, oc)
#' j
#' j$data
#' @export
expjn <- function(expo, outc, by = c("area", "day")) {
  f <- "expjn"
  e <- .axdat(expo, f, "expo")
  o <- .axdat(outc, f, "outc")
  if (!is.character(by) || !length(by) || anyNA(by) || anyDuplicated(by)) {
    .ckstop(f, "`by` must name the key columns")
  }
  val <- .axjnck(e, o, by, f)
  key <- function(t) do.call(.clkey, unname(as.list(t[by])))
  ke <- key(e)
  ko <- key(o)
  if (anyDuplicated(ke)) {
    .ckstop(f, "`expo` has %d duplicate key(s)", sum(duplicated(ke)))
  }
  if (anyDuplicated(ko)) {
    .ckstop(f, "`outc` has %d duplicate key(s)", sum(duplicated(ko)))
  }
  m <- match(ko, ke)
  hit <- !is.na(m)
  if (!any(hit)) {
    .ckstop(f, "no outcome row has an exposure: check that the keys agree")
  }
  dd <- cbind(o[hit, , drop = FALSE], e[m[hit], val, drop = FALSE])
  rownames(dd) <- NULL
  un <- o[!hit, by, drop = FALSE]
  rownames(un) <- NULL
  structure(
    list(data = dd, nout = sum(!hit), nexp = sum(!ke %in% ko), unout = un),
    class = "expjn"
  )
}

#' @rdname expjn
#' @export
print.expjn <- function(x, ...) {
  cat("expjn: ", nrow(x[["data"]]), " rows joined; ", x[["nout"]],
      " outcome row(s) without an exposure left out; ", x[["nexp"]],
      " exposure row(s) without an outcome\n", sep = "")
  invisible(x)
}

#' @rdname expjn
#' @export
summary.expjn <- function(object, ...) {
  data.frame(joined = nrow(object[["data"]]), nout = object[["nout"]],
             nexp = object[["nexp"]])
}

#' A data frame argument.
#' @noRd
.axdat <- function(data, fn, what = "data") {
  if (!is.data.frame(data)) {
    .ckstop(fn, "`%s` must be a data frame, got %s", what, class(data)[1L])
  }
  if (!nrow(data)) .ckstop(fn, "`%s` has no rows", what)
  .cktxtdf(data, what, fn)
}

#' Column names: character, present in d, no missing values in them.
#' @noRd
.axcols <- function(d, cols, what, fn, n = NULL, null = FALSE) {
  if (is.null(cols)) {
    if (null) return(NULL)
    .ckstop(fn, "`%s` must name columns of `data`, got NULL", what)
  }
  if (!is.character(cols) || anyNA(cols) || !length(cols)) {
    .ckstop(fn, "`%s` must name columns of `data`", what)
  }
  if (!is.null(n) && !length(cols) %in% n) {
    .ckstop(
      fn,
      "`%s` must name %s column(s)",
      what,
      paste(n, collapse = " or ")
    )
  }
  miss <- setdiff(cols, names(d))
  if (length(miss)) {
    .ckstop(fn, "`%s` names columns not in `data`: %s", what,
            toString(miss))
  }
  if (anyDuplicated(cols)) .ckstop(fn, "`%s` names a column twice", what)
  # a name `data` has twice is refused where the call uses it: which of the
  # two is meant cannot be told (two unused columns of one name are no one's
  # concern)
  twice <- intersect(cols, names(d)[duplicated(names(d))])
  if (length(twice)) {
    .ckstop(fn, "`data` has two columns named %s", twice[[1L]])
  }
  for (k in cols) {
    if (anyNA(d[[k]])) .ckstop(fn, "column `%s` has missing values", k)
  }
  cols
}

#' The column names of several arguments (a list), each checked to be text
#' before they are joined (c() of a date and a name would read the name as
#' a date), then as .axcols() checks them.
#' @noRd
.axcolsj <- function(d, cols, what, fn, n) {
  if (!all(vapply(cols, function(v) is.character(v) && !is.object(v), NA))) {
    .ckstop(fn, "`%s` must name columns of `data`", what)
  }
  .axcols(d, unlist(cols), what, fn, n = n)
}

#' Numeric columns as a matrix (n x 0 for none), finite.
#' @noRd
.axmat <- function(d, cols, fn) {
  if (!length(cols)) return(matrix(numeric(0), nrow(d), 0L))
  for (k in cols) {
    v <- d[[k]]
    if (!is.numeric(v) && !is.logical(v)) {
      .ckstop(fn, "column `%s` must be numeric, got %s", k, class(v)[1L])
    }
    if (!all(is.finite(v))) .ckstop(fn, "column `%s` must be finite", k)
  }
  m <- matrix(as.numeric(unlist(d[cols], use.names = FALSE)), nrow(d))
  colnames(m) <- cols
  m
}

#' Codes from 0 of a label column, in order of first appearance.
#' @noRd
.axcode <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  u <- unique(v)
  list(c = match(v, u) - 1L, n = length(u))
}

#' The effects as codes: the first two columns, and any more as an n x m
#' integer matrix cx with their counts nx (NULL for none).
#' @noRd
.axfe <- function(d, fe) {
  a <- .axcode(d[[fe[1L]]])
  b <- if (length(fe) >= 2L) .axcode(d[[fe[2L]]]) else list(c = NULL, n = 0L)
  cx <- nx <- NULL
  if (length(fe) > 2L) {
    m <- lapply(fe[-(1:2)], function(v) .axcode(d[[v]]))
    cx <- matrix(as.integer(unlist(lapply(m, `[[`, "c"))), nrow(d))
    nx <- vapply(m, `[[`, 1L, "n")
  }
  list(c1 = a$c, n1 = a$n, c2 = b$c, n2 = b$n, cx = cx, nx = nx)
}

#' The rows kept by the separation of the effects: a group of any set
#' without counts goes (clab_fesep on the first two sets, then on each
#' further set alone; dropping zeros changes no other group's total).
#' @noRd
.axfesep <- function(y, f) {
  k <- .Call(C_clab_r_fesep, y, f$c1, f$n1, f$c2, f$n2)
  for (j in seq_along(f$nx)) {
    k <- k & .Call(C_clab_r_fesep, y, f$cx[, j], f$nx[j], NULL, 0L)
  }
  k
}

#' The clusters (one or two columns) as codes; refuses one cluster, warns
#' under ten, as didfe() does.
#' @noRd
.axcl <- function(d, clus, fn) {
  a <- .axcode(d[[clus[1L]]])
  b <- if (length(clus) == 2L) {
    .axcode(d[[clus[2L]]])
  } else {
    list(c = NULL, n = 0L)
  }
  g <- c(a$n, if (length(clus) == 2L) b$n)
  if (any(g < 2L)) {
    .ckstop(fn, paste0("`clus` has one cluster: a cluster-robust variance ",
                       "needs two or more"))
  }
  if (any(g < 10L)) {
    warning(fn, ": fewer than ten clusters; cluster-robust errors are ",
            "unreliable with so few (wcbx() is made for this case).",
            call. = FALSE)
  }
  list(c1 = a$c, n1 = a$n, c2 = b$c, n2 = b$n, g = g)
}

#' `level` checked as one number strictly between 0 and 1, returned as a plain
#'   number.
#' @noRd
.axlevel <- function(level, fn) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) {
    .ckstop(fn, "`level` must be one number strictly between 0 and 1")
  }
  # one plain number: a 1 x 1 matrix would be recycled with a warning
  as.vector(level)
}

#' The coefficient table: est, se, stat, p and the interval; t on df
#' degrees of freedom, or the normal when df is NULL.
#' @noRd
.axtab <- function(term, est, se, level, df = NULL) {
  st <- est / se
  if (is.null(df)) {
    q <- stats::qnorm(0.5 + level / 2)
    p <- 2 * stats::pnorm(-abs(st))
  } else {
    q <- stats::qt(0.5 + level / 2, df)
    p <- 2 * stats::pt(-abs(st), df)
  }
  data.frame(term = term, est = est, se = se, stat = st, p = p,
             lo = est - q * se, hi = est + q * se, row.names = NULL)
}

#' The rows kept after separation by the effects, with a warning naming
#' how many rows and groups went.
#' @noRd
.axsep <- function(y, d, fe, fn) {
  k <- .axfesep(y, .axfe(d, fe))
  if (!all(k)) {
    warning(fn, ": ", sum(!k), " row(s) dropped: a group of `",
            paste(fe, collapse = "` or `"), "` with no counts at all ",
            "(its effect would be minus infinity; it carries nothing for the ",
            "other coefficients).", call. = FALSE)
  }
  k
}

#' The regressors to drop by the check of Santos Silva and Tenreyro (2010,
#' p. 311, steps 1 and 2): those that are linear combinations of the
#' others (after the effects) on the rows with positive counts, found as
#' least squares finds them, in order (qr() with its default tolerance on
#' the regressors demeaned by the effects on those rows).
#'
#' The effects are regressors too. One they absorb on those rows (it is
#' the same within each place there, or a place part plus a day part) is
#' left by the demeaning as rounding noise, and qr() judges a column
#' against its own size, so it would keep the noise as a column of full
#' rank. Such a column is set to zero first: what is left of it is below
#' qr()'s own tolerance, 1e-7, of its spread before the demeaning.
#' @noRd
.axsst <- function(d, yv, x, fe, tol, fn) {
  pos <- yv > 0
  dp <- d[pos, , drop = FALSE]
  fx <- .axfe(dp, fe)
  x0 <- .axmat(dp, x, fn)
  m <- .Call(C_clab_r_demean, x0, fx$c1, fx$n1, fx$c2,
             fx$n2, fx$cx, fx$nx, tol)
  s0 <- sqrt(colSums(sweep(x0, 2L, colMeans(x0))^2))
  m[, sqrt(colSums(m^2)) <= 1e-7 * s0] <- 0
  q <- qr(m)
  if (q$rank == length(x)) return(character())
  # with rank 0 the index below, -seq_len(0), would select nothing: every
  # regressor is aliased, and every one is named
  if (q$rank == 0L) return(x)
  x[sort(q$pivot[-seq_len(q$rank)])]
}

#' Whether each level of f falls in one level of c (the effect is nested
#' in the clusters).
#' @noRd
.axnest <- function(f, c) {
  u <- unique(data.frame(a = as.character(f), b = as.character(c),
                         stringsAsFactors = FALSE))
  !anyDuplicated(u$a)
}

#' A time column as numbers (numbers or dates).
#' @noRd
.axtime <- function(d, time, fn, se = "nw") {
  if (is.null(time)) {
    .ckstop(fn, "`se = \"%s\"` needs `time`, the name of the day column", se)
  }
  .axcols(d, time, "time", fn, n = 1L)
  tv <- d[[time]]
  if (!is.numeric(tv) && !inherits(tv, "Date")) {
    .ckstop(fn, "column `%s` must hold numbers or dates", time)
  }
  as.numeric(tv)
}

#' The variance of a fit from its rows' scores (r$sco, r$brd), as `se`
#' asks: cluster (kind 0), twoway (1), hc1 (2), nw (3); the small-sample
#' factor by `ssc`. Returns the matrix, the cluster counts and the lag.
#' @noRd
.axvar <- function(r, d, se, clus, time, lag, ssc, fe, fn, twc = "min",
                   psd = "none") {
  n <- nrow(r$sco)
  p <- ncol(r$sco)
  if (se == "quasi") {
    # the model-based (X~'WX~)^-1 times the Pearson dispersion
    k <- .axvark(character(), p, fe, d)
    psi <- r$st[7L] / (n - k)
    v <- r$brd * psi
    return(list(v = v, g = n, lag = NA_integer_, k = k, psi = psi))
  }
  cl <- .axvarcl(r, d, se, clus, time, lag, fe, fn, p)
  g <- cl$g
  k <- cl$k
  gm <- min(g)
  fac <- switch(
    ssc,
    G = gm / (gm - 1),
    nk = gm / (gm - 1) * (n - 1) / (n - k),
    none = 1
  )
  v <- .axvarvc(r, se, twc, ssc, cl, fac, n, k)
  if (se == "twoway" && psd == "eig") {
    # the eigenvalues below 0 set to 0 (Cameron, Gelbach and Miller 2011,
    # p. 241-242, after Politis 2007)
    e <- eigen(v, symmetric = TRUE)
    v <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  }
  list(v = v, g = g, lag = if (se %in% c("nw", "dk")) cl$lg else NA_integer_,
       k = k)
}

#' The Newey-West (1994) bandwidth for the Bartlett kernel, without
#' prewhitening: with h the row scores summed over the coefficients (the
#' weight vector w of ones; their w = (0, 1, ..., 1)' drops a constant's
#' entry, and the absorbed effects leave none), sigma_j the sum of h_i h_i'
#' over the pairs of rows of one unit j days apart, n = \[4 (T / 100)^(2/9)\]
#' (T the most days of a unit), s1 = 2 sum_j j sigma_j, s0 = sigma_0 + 2
#' sum_j sigma_j (j = 1..n), gamma = 1.1447 ((s1 / s0)^2)^(1/3), the lag is
#' \[gamma T^(1/3)\] (their equation 2.2, p. 634, and m = \[gamma T^(1/3)\],
#' p. 635).
#' @noRd
.axnwlag <- function(sco, u, tv) {
  h <- rowSums(sco)
  tt <- max(tabulate(u + 1L))
  nn <- floor(4 * (tt / 100)^(2 / 9))
  key <- paste(u, tv)
  sg <- vapply(0:nn, function(j) {
    i <- match(paste(u, tv - j), key)
    sum(h * h[i], na.rm = TRUE)
  }, 1)
  j <- seq_len(nn)
  s1 <- 2 * sum(j * sg[-1L])
  s0 <- sg[1L] + 2 * sum(sg[-1L])
  if (!is.finite(s1 / s0)) return(0)
  floor(1.1447 * ((s1 / s0)^2)^(1 / 3) * tt^(1 / 3))
}

#' The default lag of Driscoll and Kraay's variance: the bandwidth of
#' .axnwlag() for the one series of the scores summed over the rows of
#' each time.
#' @noRd
.axdklag <- function(sco, tv) {
  ut <- sort(unique(tv))
  h <- rowsum(sco, match(tv, ut), reorder = TRUE)
  .axnwlag(h, integer(length(ut)), ut)
}

#' The cluster bootstrap: nboot draws of the clusters of column cl from R's
#' generator; fit(rows, w) returns the coefficients of the rows drawn with
#' their weights, or an error for a draw that cannot be fitted (left out).
#' A bootstrap seed for set.seed(): a whole number from 0 that an integer
#' holds (set.seed() refuses more, in its own words).
#' @noRd
.axseed <- function(seed, f) {
  .cknum(seed, "seed", f, min = 0, max = .Machine$integer.max, whole = TRUE)
}

#' The cluster bootstrap of a fit: `nboot` draws of the clusters of column
#'   `cl`.
#' @noRd
.axboot <- function(d, cl, nboot, seed, p, fit, fn) {
  cc <- .axcode(d[[cl]])
  if (cc$n < 2L) {
    .ckstop(fn, "the bootstrap needs two or more clusters in `%s`", cl)
  }
  # one row per draw, the draws made a block at a time (.axdraws())
  acc <- new.env(parent = emptyenv())
  acc$dr <- matrix(NA_real_, nboot, p)
  .axdraws(cc$n, nboot, seed, function(bm, i) {
    for (j in seq_len(ncol(bm))) {
      m <- bm[cc$c + 1L, j]
      k <- m > 0
      acc$dr[i + j, ] <- tryCatch(fit(which(k), m[k]),
                                  error = function(e) rep(NA_real_, p))
    }
  })
  dr <- acc$dr
  nf <- sum(!stats::complete.cases(dr))
  if (nf > 0L) {
    warning(
      fn,
      ": ",
      nf,
      " of ",
      nboot,
      " bootstrap draws could not be fitted and are ",
      "left out.",
      call. = FALSE
    )
  }
  if (nboot - nf < 2L) {
    .ckstop(fn, "fewer than two bootstrap draws could be fitted")
  }
  list(
    draws = dr,
    se = apply(dr, 2L, stats::sd, na.rm = TRUE),
    nfail = nf,
    g = cc$n
  )
}

#' The Poisson fit on the rows of d (codes made here), with weights w.
#' @noRd
.axppfit <- function(d, y, x, fe, expo, w, tol, maxit, fn) {
  fx <- .axfe(d, fe)
  off <- if (!is.null(expo)) log(d[[expo]])
  .Call(
    C_clab_r_ppmlfe,
    as.numeric(d[[y]]),
    .axmat(d, x, fn),
    off,
    w,
    fx$c1,
    fx$n1,
    fx$c2,
    fx$n2,
    fx$cx,
    fx$nx,
    NULL,
    0L,
    NULL,
    0L,
    tol,
    as.integer(maxit)
  )
}

#' The name in words of each kind of standard error.
#' @noRd
.axsen <- function(se) {
  c(
    cluster = "clustered",
    twoway = "two-way clustered",
    hc1 = "heteroskedasticity-robust",
    nw = "Newey-West",
    dk = "Driscoll-Kraay",
    boot = "cluster bootstrap",
    quasi = "quasi-Poisson"
  )[[se]]
}

#' The ivfe kernel on the rows of d with weights w; first-stage clusters
#' fc (codes) as the variance kind asks.
#' @noRd
.axivfit <- function(d, y, endo, inst, x, fe, w, fc, tol, fn) {
  fx <- .axfe(d, fe)
  .Call(
    C_clab_r_ivfe,
    as.numeric(d[[y]]),
    .axmat(d, endo, fn),
    .axmat(d, x, fn),
    .axmat(d, inst, fn),
    w,
    fx$c1,
    fx$n1,
    fx$c2,
    fx$n2,
    fx$cx,
    fx$nx,
    fc$c1,
    fc$n1,
    fc$c2,
    fc$n2,
    tol
  )
}

#' The clusters of the first-stage statistics: those of the variance for
#' "cluster" and "twoway", each row for "hc1", the first clus column for
#' "nw" and "boot".
#' @noRd
.axfc <- function(d, se, clus, fn) {
  if (se == "hc1") {
    return(list(c1 = seq_len(nrow(d)) - 1L, n1 = nrow(d), c2 = NULL, n2 = 0L))
  }
  a <- .axcode(d[[clus[1L]]])
  b <- if (se == "twoway") .axcode(d[[clus[2L]]]) else list(c = NULL, n = 0L)
  if (a$n < 2L || (se == "twoway" && b$n < 2L)) {
    .ckstop(fn, paste0("`clus` has one cluster: a cluster-robust variance ",
                       "needs two or more"))
  }
  list(c1 = a$c, n1 = a$n, c2 = b$c, n2 = b$n)
}

#' The table of first-stage statistics of the endogenous columns, with the
#'   critical value of the effective F of Montiel Olea and Pflueger.
#' @noRd
.axfirst <- function(endo, fst, q) {
  m <- matrix(fst, ncol = 4L)
  # the simplified test of Montiel Olea and Pflueger (2013, section
  # 2.2.2 and table 1): the upper 5% quantile of a noncentral chi-squared
  # on keff degrees of freedom with noncentrality x keff, over keff, x = 1
  # / tau = 10
  ke <- m[, 4L]
  cv <- rep(NA_real_, length(ke))
  ok <- is.finite(ke) & ke > 0
  cv[ok] <- stats::qchisq(0.95, ke[ok], ncp = 10 * ke[ok]) / ke[ok]
  data.frame(
    endo = as.character(endo),
    wald = m[, 1L],
    kp = m[, 2L],
    eff = m[, 3L],
    keff = ke,
    cv = cv,
    ninst = rep(q, length(endo)),
    stringsAsFactors = FALSE
  )
}

#' b draws of the clusters from R's generator as it stands: g x b counts.
#' @noRd
.axdraw1 <- function(g, b) {
  vapply(seq_len(b), function(i) {
    tabulate(sample.int(g, g, replace = TRUE), g)
  }, integer(g))
}

#' The bootstrap draws, how often each of g clusters is drawn in each of b
#' draws from R's generator (seed, when given, is used and the generator's
#' state put back), made a block at a time instead of all at once:
#' each(bm, i) is called with the g x k counts of draws i + 1 to i + k, in
#' order, so the draws are those of one g x b draw without a g x b
#' matrix being held. The blocks are of about 2^22 counts (the option
#' crimlab.drawblock, a number of draws, sets them for the tests).
#' @noRd
.axdraws <- function(g, b, seed, each) {
  if (!is.null(seed)) {
    env <- globalenv()
    had <- exists(".Random.seed", envir = env, inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = env, inherits = FALSE)
    on.exit(if (had) {
      assign(".Random.seed", old, envir = env)
    } else {
      rm(".Random.seed", envir = env)
    }, add = TRUE)
    set.seed(seed)
  }
  blk <- getOption("crimlab.drawblock", max(1, floor(2^22 / g)))
  i <- 0
  while (i < b) {
    k <- min(blk, b - i)
    each(.axdraw1(g, k), i)
    i <- i + k
  }
  invisible(NULL)
}

#' The sector (1..nb) of each direction, by the kernel's edges.
#' @noRd
.axsec <- function(dir, width, start, edges) {
  a <- (dir - start) %% 360
  b <- if (edges == "paper") {
    ifelse(a == 0, 0, ceiling(a / width) - 1)
  } else {
    floor(a / width)
  }
  pmin(b, round(360 / width) - 1) + 1
}

#' The checks of ppmlfe()'s columns and numbers, in their order: the
#' cluster columns (the first fixed effect, or both for two-way, by
#' default; two columns make the errors two-way), the level, tol and maxit.
#' @noRd
.axppck <- function(d, y, x, fe, expo, clus, se, level, tol, maxit, f) {
  .axcols(d, y, "y", f, n = 1L)
  .axcols(d, x, "x", f)
  .axcols(d, fe, "fe", f)
  .axcols(d, expo, "expo", f, n = 1L, null = TRUE)
  .axtwfe(clus, se, fe, f)
  if (is.null(clus)) clus <- if (se == "twoway") fe else fe[1L]
  .axcols(d, clus, "clus", f, n = 1:2)
  if (se == "cluster" && length(clus) == 2L) se <- "twoway"
  if (se == "twoway" && length(clus) != 2L) {
    .ckstop(f, "`se = \"twoway\"` needs two `clus` columns")
  }
  level <- .axlevel(level, f)
  tol <- .cknum(tol, "tol", f, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = .Machine$integer.max,
                   whole = TRUE)
  list(clus = clus, se = se, level = level, tol = tol, maxit = maxit)
}

#' Two-way errors without clus cluster by the two fixed effects: refused,
#' naming fe, when there are not two.
#' @noRd
.axtwfe <- function(clus, se, fe, f) {
  if (is.null(clus) && se == "twoway" && length(fe) != 2L) {
    .ckstop(f, paste0("`se = \"twoway\"` without `clus` clusters by the two ",
                      "fixed effects, and `fe` has %d: give two `clus` ",
                      "columns"), length(fe))
  }
}

#' cut() with the labels the command line writes: formatC() pads Inf to
#' " Inf", which put a space in one label only ("(0, Inf]").
#' @noRd
.axcut <- function(x, brk, low = FALSE) {
  b <- cut(x, brk, include.lowest = low)
  levels(b) <- sub(" Inf", "Inf", levels(b), fixed = TRUE)
  b
}

#' The rows and regressors ppmlfe() fits: the counts checked, the rows
#' separated by the effects (sep) left out, the regressors collinear on the
#' rows with counts dropped with a warning (sep = "sst"), the exposure
#' checked: list(d, k the rows kept, x, xdrop).
#' @noRd
.axpprows <- function(d, y, x, fe, expo, sep, tol, f) {
  yv <- .axmat(d, y, f)[, 1L]
  if (any(yv < 0)) .ckstop(f, "column `%s` must hold counts, at least 0", y)
  if (!any(yv > 0)) .ckstop(f, "column `%s` is all 0", y)
  k <- if (sep != "none") .axsep(yv, d, fe, f) else rep(TRUE, length(yv))
  d <- d[k, , drop = FALSE]
  xdrop <- character()
  if (sep == "sst") {
    xdrop <- .axsst(d, yv[k], x, fe, tol, f)
    if (length(xdrop) == length(x)) {
      .ckstop(f, "every regressor is collinear on the rows with counts")
    }
    if (length(xdrop)) {
      warning(f, ": regressor(s) dropped, collinear with the others on the ",
              "rows with positive counts (Santos Silva and Tenreyro 2010): ",
              toString(xdrop), ".", call. = FALSE)
      x <- setdiff(x, xdrop)
    }
  }
  .axmat(d, x, f)
  if (!is.null(expo) && any(.axmat(d, expo, f)[, 1L] <= 0)) {
    .ckstop(f, "column `%s` must be positive", expo)
  }
  list(d = d, k = k, x = x, xdrop = xdrop)
}

#' The covariance of a ppmlfe() fit r: by the cluster bootstrap (each draw
#' refitted, its separated rows left out as in the fit) or by .axvar():
#' list(v named by x, sev, g, lg, psi, dr the draws or NULL).
#' @noRd
.axppv <- function(r, d, y, x, fe, expo, clus, se, ssc, time, lag, nboot,
                   seed, sep, tol, maxit, twc, psd, f) {
  dr <- NULL
  psi <- NA_real_
  if (se == "boot") {
    nboot <- .cknum(nboot, "nboot", f, min = 2, max = 1e7, whole = TRUE)
    if (!is.null(seed)) seed <- .axseed(seed, f)
    b <- .axboot(d, clus[1L], nboot, seed, length(x), function(rows, w) {
      ds <- d[rows, , drop = FALSE]
      kk <- if (sep != "none") {
        .axfesep(as.numeric(ds[[y]]), .axfe(ds, fe))
      } else {
        rep(TRUE, nrow(ds))
      }
      .axppfit(
        ds[kk, , drop = FALSE],
        y,
        x,
        fe,
        expo,
        as.numeric(w[kk]),
        tol,
        maxit,
        f
      )$beta
    }, f)
    v <- stats::cov(b$draws, use = "complete.obs")
    sev <- b$se
    g <- b$g
    lg <- NA_integer_
    dr <- b$draws
    colnames(dr) <- x
  } else {
    vv <- .axvar(r, d, se, clus, time, lag, ssc, fe, f, twc, psd)
    v <- vv$v
    sev <- sqrt(pmax(diag(v), 0))
    g <- vv$g
    lg <- vv$lag
    psi <- if (se == "quasi") vv$psi else NA_real_
  }
  dimnames(v) <- list(x, x)
  list(v = v, sev = sev, g = g, lg = lg, psi = psi, dr = dr)
}

#' The checks of ivfe()'s columns and numbers, in their order: the cluster
#' columns as in .axppck(), the level and tol, then that the instruments,
#' the endogenous columns and the controls make a model.
#' @noRd
.axivck <- function(d, y, endo, inst, x, fe, clus, se, level, tol, f) {
  .axcols(d, y, "y", f, n = 1L)
  .axcols(d, endo, "endo", f, null = TRUE)
  .axcols(d, inst, "inst", f, null = TRUE)
  .axcols(d, x, "x", f, null = TRUE)
  .axcols(d, fe, "fe", f)
  .axtwfe(clus, se, fe, f)
  if (is.null(clus)) clus <- if (se == "twoway") fe else fe[1L]
  .axcols(d, clus, "clus", f, n = 1:2)
  if (se == "cluster" && length(clus) == 2L) se <- "twoway"
  if (se == "twoway" && length(clus) != 2L) {
    .ckstop(f, "`se = \"twoway\"` needs two `clus` columns")
  }
  level <- .axlevel(level, f)
  tol <- .cknum(tol, "tol", f, positive = TRUE)
  if (length(inst) < length(endo)) {
    .ckstop(
      f,
      "`inst` must give at least as many instruments as `endo` has columns"
    )
  }
  if (!length(endo) && length(inst)) {
    .ckstop(f, "`inst` needs `endo`: the columns it instruments")
  }
  if (!length(endo) && !length(x)) {
    .ckstop(f, "give `endo` or `x`: there is nothing to estimate")
  }
  if (length(intersect(c(endo, x), inst))) {
    .ckstop(f, "a column cannot be both a regressor and an excluded instrument")
  }
  .axmat(d, c(y, endo, x, inst), f)
  list(clus = clus, se = se, level = level, tol = tol)
}

#' The covariance of an ivfe() fit r over the terms tm: by the cluster
#' bootstrap or by .axvar(); df, the degrees of freedom of the t
#' intervals, is that of the clusters for clustered errors:
#' list(v named by tm, sev, g, lg, dr the draws or NULL, df).
#' @noRd
.axivv <- function(r, d, y, endo, inst, x, fe, clus, se, ssc, time, lag,
                   nboot, seed, tol, twc, psd, tm, f) {
  dr <- NULL
  df <- NULL
  if (se == "boot") {
    nboot <- .cknum(nboot, "nboot", f, min = 2, max = 1e7, whole = TRUE)
    if (!is.null(seed)) seed <- .axseed(seed, f)
    b <- .axboot(d, clus[1L], nboot, seed, length(tm), function(rows, w) {
      .axivfit(d[rows, , drop = FALSE], y, endo, inst, x, fe, as.numeric(w),
               list(c1 = NULL, n1 = 0L, c2 = NULL, n2 = 0L), tol, f)$beta
    }, f)
    v <- stats::cov(b$draws, use = "complete.obs")
    sev <- b$se
    g <- b$g
    lg <- NA_integer_
    dr <- b$draws
    colnames(dr) <- tm
  } else {
    vv <- .axvar(r, d, se, clus, time, lag, ssc, fe, f, twc, psd)
    v <- vv$v
    sev <- sqrt(pmax(diag(v), 0))
    g <- vv$g
    lg <- vv$lag
    if (se %in% c("cluster", "twoway")) df <- min(g) - 1
  }
  dimnames(v) <- list(tm, tm)
  list(v = v, sev = sev, g = g, lg = lg, dr = dr, df = df)
}

#' The over-identification tests of ivfe() (Yamada 2026, section 7 and
#' table 8, item 6): Sargan and the cluster-robust Hansen J of the two-step
#' estimate: list(overid, gmm), both NULL when exactly identified or
#' without endogenous columns.
#' @noRd
.axivoid <- function(d, y, endo, inst, x, fe, fc, tol, tm, f) {
  overid <- NULL
  gmm <- NULL
  if (length(inst) > length(endo) && length(endo)) {
    fx <- .axfe(d, fe)
    oi <- .Call(C_clab_r_ivoid, as.numeric(d[[y]]), .axmat(d, endo, f),
                .axmat(d, x, f), .axmat(d, inst, f), fx$c1, fx$n1, fx$c2,
                fx$n2, fx$cx, fx$nx, fc$c1, fc$n1, fc$c2, fc$n2, tol)
    st <- oi$st
    overid <- data.frame(
      test = c("sargan", "hansen"),
      stat = st[1:2],
      df = st[3L],
      p = stats::pchisq(st[1:2], st[3L], lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
    gmm <- stats::setNames(oi$beta, tm)
  }
  list(overid = overid, gmm = gmm)
}

#' The first stages of ivfe() in the exposure's units, per unit of each
#' instrument and over the exposure's mean (Yamada 2026, table 8, item 5):
#' one row per endogenous column and instrument, NULL without endogenous
#' columns.
#' @noRd
.axivfst <- function(d, endo, inst, x, fe, clus, se, ssc, time, lag, level,
                     tol, twc, psd) {
  fstab <- NULL
  if (length(endo)) {
    fstab <- do.call(rbind, lapply(endo, function(e) {
      s1 <- ivfe(d, e, x = c(inst, x), fe = fe, clus = clus,
                 se = if (se == "boot") "cluster" else se, ssc = ssc,
                 time = time, lag = lag, level = level, tol = tol,
                 twc = twc, psd = psd)$coef
      s1 <- s1[s1$term %in% inst, , drop = FALSE]
      data.frame(endo = e, inst = s1$term, est = s1$est, se = s1$se,
                 rel = s1$est / mean(d[[e]]))
    }))
  }
  fstab
}

#' The checks of ppmlcf()'s columns and numbers, in their order: the
#' cluster column (the first fixed effect by default), the level, tol and
#' maxit, and that the instruments are enough and apart from the regressors.
#' @noRd
.axcfck <- function(d, y, endo, inst, x, fe, expo, clus, level, tol, maxit,
                    f) {
  .axcols(d, y, "y", f, n = 1L)
  .axcols(d, endo, "endo", f)
  .axcols(d, inst, "inst", f)
  .axcols(d, x, "x", f, null = TRUE)
  .axcols(d, fe, "fe", f, n = 1:2)
  .axcols(d, expo, "expo", f, n = 1L, null = TRUE)
  if (is.null(clus)) clus <- fe[1L]
  .axcols(d, clus, "clus", f, n = 1L)
  level <- .axlevel(level, f)
  tol <- .cknum(tol, "tol", f, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = .Machine$integer.max,
                   whole = TRUE)
  if (length(inst) < length(endo)) {
    .ckstop(
      f,
      "`inst` must give at least as many instruments as `endo` has columns"
    )
  }
  if (length(intersect(c(endo, x), inst))) {
    .ckstop(f, "a column cannot be both a regressor and an excluded instrument")
  }
  list(clus = clus, level = level, tol = tol, maxit = maxit)
}

#' The rows ppmlcf() fits: the counts checked, the rows separated by the
#' effects left out, the log exposure as the offset:
#' list(d, k the rows kept, yv the counts kept, off).
#' @noRd
.axcfrows <- function(d, y, fe, expo, f) {
  yv <- .axmat(d, y, f)[, 1L]
  if (any(yv < 0)) .ckstop(f, "column `%s` must hold counts, at least 0", y)
  if (!any(yv > 0)) .ckstop(f, "column `%s` is all 0", y)
  k <- .axsep(yv, d, fe, f)
  d <- d[k, , drop = FALSE]
  yv <- yv[k]
  off <- NULL
  if (!is.null(expo)) {
    e <- .axmat(d, expo, f)[, 1L]
    if (any(e <= 0)) .ckstop(f, "column `%s` must be positive", expo)
    off <- log(e)
  }
  list(d = d, k = k, yv = yv, off = off)
}

#' ppmlcf() with se = "naive": the first stage by .axivfit(), its
#' residuals added (cf) or taken from the endogenous columns (plug), and
#' the Poisson fit of ppmlfe() with its errors, which ignore the first stage.
#' @noRd
.axcfnv <- function(d, y, endo, inst, x, fe, expo, clus, how, se, ssc, level,
                    tol, maxit, cl, tm, k, yv, f) {
  r1 <- .axivfit(d, y, endo, inst, x, fe, NULL,
                 list(c1 = cl$c1, n1 = cl$n1, c2 = NULL, n2 = 0L), tol, f)
  fr <- r1$fres
  e <- d
  if (how == "cf") {
    for (j in seq_along(endo)) e[[paste0("vhat:", endo[j])]] <- fr[, j]
  } else {
    for (j in seq_along(endo)) e[[endo[j]]] <- e[[endo[j]]] - fr[, j]
  }
  p <- ppmlfe(
    e,
    y,
    tm,
    fe,
    expo = expo,
    clus = clus,
    ssc = ssc,
    level = level,
    tol = tol,
    maxit = maxit,
    sep = "none"
  )
  structure(
    list(coef = p$coef, first = .axfirst(endo, r1$fst, length(inst)),
         draws = NULL, nfail = 0L, n = length(yv), nsep = sum(!k),
         ncl = cl$g, nboot = 0L, how = how, se = se, fe = fe, clus = clus,
         level = level),
    class = "ppmlcf"
  )
}

#' The result of ppmlcf(family = "nb") (.axcfnb()), with the first-stage
#' table of ivfe() and theta.
#' @noRd
.axcfnbr <- function(d, y, yv, endo, inst, x, fe, off, clus, cl, se, ssc,
                     nboot, seed, level, tol, maxit, k, f) {
  if (se == "boot") {
    nboot <- .cknum(nboot, "nboot", f, min = 2, max = 1e7, whole = TRUE)
    if (!is.null(seed)) seed <- .axseed(seed, f)
  }
  r1 <- .axivfit(d, y, endo, inst, x, fe, NULL,
                 list(c1 = cl$c1, n1 = cl$n1, c2 = NULL, n2 = 0L), tol, f)
  nb <- .axcfnb(d, yv, endo, inst, x, fe, off, clus, cl, se, ssc, nboot,
                seed, level, maxit, f)
  structure(
    list(coef = nb$coef, first = .axfirst(endo, r1$fst, length(inst)),
         draws = nb$draws, nfail = nb$nfail, n = length(yv), nsep = sum(!k),
         ncl = cl$g, nboot = if (se == "boot") nboot else 0L, how = "cf",
         se = se, fe = fe, clus = clus, level = level, family = "nb",
         theta = nb$theta),
    class = "ppmlcf"
  )
}

#' The bootstrap of ppmlcf(): the cluster draws of .axdraws(), every draw
#' refitted in src/apx.cpp a block at a time (.axdraws()); the draws that
#' fail are left out with a warning: list(r, dr the draws, nfail, nboot).
#' @noRd
.axcfboot <- function(d, yv, endo, inst, x, off, fx, cl, nboot, seed, how,
                      tol, maxit, tm, f) {
  nboot <- .cknum(nboot, "nboot", f, min = 2, max = 1e7, whole = TRUE)
  if (!is.null(seed)) seed <- .axseed(seed, f)
  me <- .axmat(d, endo, f)
  mx <- .axmat(d, x, f)
  mz <- .axmat(d, inst, f)
  acc <- new.env(parent = emptyenv())
  .axdraws(cl$n1, nboot, seed, function(bm, i) {
    storage.mode(bm) <- "integer"
    b <- .Call(C_clab_r_ppmlcf, yv, me, mx, mz, off, fx$c1, fx$n1, fx$c2,
               fx$n2, cl$c1, cl$n1, bm, if (how == "plug") 1L else 0L, tol,
               as.integer(maxit))
    if (i == 0) {
      # the full-sample fit is the same in every block: the first one's
      acc$r <- b
      acc$r$draw <- matrix(NA_real_, nboot, ncol(b$draw))
      acc$r$st[3L] <- 0
    }
    acc$r$draw[i + seq_len(ncol(bm)), ] <- b$draw
    acc$r$st[3L] <- acc$r$st[3L] + b$st[3L]
  })
  r <- acc$r
  dr <- r$draw
  colnames(dr) <- tm
  nfail <- as.integer(r$st[3L])
  if (nfail > 0L) {
    warning(f, ": ", nfail, " of ", nboot, " bootstrap draws could not be ",
            "fitted and are left out.", call. = FALSE)
  }
  if (nboot - nfail < 2L) {
    .ckstop(f, "fewer than two bootstrap draws could be fitted")
  }
  list(r = r, dr = dr, nfail = nfail, nboot = nboot)
}

#' The result of ppmlcf() with the bootstrap (.axcfboot()): the table of
#' the full-sample fit with the draws' standard errors and the rate ratios;
#' rw the rows of .axcfrows().
#' @noRd
.axcfbres <- function(b, tm, endo, q, rw, cl, how, se, fe, clus, level) {
  sev <- apply(b$dr, 2L, stats::sd, na.rm = TRUE)
  tab <- .axtab(tm, b$r$beta, sev, level)
  tab$rr <- exp(tab$est)
  structure(
    list(coef = tab, first = .axfirst(endo, b$r$fst, q), draws = b$dr,
         nfail = b$nfail, n = length(rw$yv), nsep = sum(!rw$k), ncl = cl$g,
         nboot = b$nboot, how = how, se = se, fe = fe, clus = clus,
         level = level),
    class = "ppmlcf"
  )
}

#' The checks of expgmm()'s columns and numbers, in their order: the
#' cluster column for se = "cluster" (the first fixed effect by default),
#' the level, tol and maxit, and that the instruments are enough and apart
#' from the regressors.
#' @noRd
.axgmck <- function(d, y, endo, inst, x, fe, expo, clus, se, level, tol,
                    maxit, f) {
  .axcols(d, y, "y", f, n = 1L)
  .axcols(d, endo, "endo", f)
  .axcols(d, inst, "inst", f)
  .axcols(d, x, "x", f, null = TRUE)
  .axcols(d, fe, "fe", f, n = 1:2, null = TRUE)
  .axcols(d, expo, "expo", f, n = 1L, null = TRUE)
  if (se == "cluster") {
    if (is.null(clus)) clus <- fe[1L]
    if (is.null(clus)) {
      .ckstop(f, "`se = \"cluster\"` needs `clus` (or `fe`, its first column)")
    }
    .axcols(d, clus, "clus", f, n = 1L)
  } else {
    clus <- NULL
  }
  level <- .axlevel(level, f)
  tol <- .cknum(tol, "tol", f, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = .Machine$integer.max,
                   whole = TRUE)
  if (length(inst) < length(endo)) {
    .ckstop(
      f,
      "`inst` must give at least as many instruments as `endo` has columns"
    )
  }
  if (length(intersect(c(endo, x), inst))) {
    .ckstop(f, "a column cannot be both a regressor and an excluded instrument")
  }
  list(clus = clus, level = level, tol = tol, maxit = maxit)
}

#' The rows expgmm() fits: the counts checked, with effects the rows they
#' separate left out, the log exposure as the offset:
#' list(d, k the rows kept, yv the counts kept, off).
#' @noRd
.axgmrows <- function(d, y, fe, expo, f) {
  yv <- .axmat(d, y, f)[, 1L]
  if (any(yv < 0)) .ckstop(f, "column `%s` must hold counts, at least 0", y)
  if (!any(yv > 0)) .ckstop(f, "column `%s` is all 0", y)
  k <- if (is.null(fe)) rep(TRUE, length(yv)) else .axsep(yv, d, fe, f)
  d <- d[k, , drop = FALSE]
  yv <- yv[k]
  off <- NULL
  if (!is.null(expo)) {
    e <- .axmat(d, expo, f)[, 1L]
    if (any(e <= 0)) .ckstop(f, "column `%s` must be positive", expo)
    off <- log(e)
  }
  list(d = d, k = k, yv = yv, off = off)
}

#' The design of expgmm(): no more than 200 levels of the effects (they
#' enter as indicator columns in src/apx.cpp, clab_expgmmd), the
#' regressors xm and instruments zm, and the cluster of each row (each row
#' its own for hc1), no fewer clusters than moment conditions:
#' list(xm, zm, cc, nc).
#' @noRd
.axgmdes <- function(d, endo, inst, x, fe, clus, se, f) {
  nl <- sum(vapply(fe, function(v) length(unique(d[[v]])), 1L))
  if (nl > 200L) {
    .ckstop(f, paste0("the fixed effects have %d levels; they enter as ",
                      "indicator columns, at most 200 (use ppmlcf() for ",
                      "many)"), nl)
  }
  xm <- .axmat(d, c(endo, x), f)
  zm <- .axmat(d, c(inst, x), f)
  if (se == "cluster") {
    cl <- .axcl(d, clus, f)
    cc <- cl$c1
    nc <- cl$n1
  } else {
    cc <- seq_len(nrow(d)) - 1L
    nc <- nrow(d)
  }
  nz <- ncol(zm) + if (is.null(fe)) 1L else nl - length(fe) + 1L
  if (nz > nc) {
    .ckstop(f, paste0("%d moment conditions but %d clusters: the weight ",
                      "matrix would be singular (fewer instruments, ",
                      "controls or effects, or more clusters)"),
            nz, nc)
  }
  list(xm = xm, zm = zm, cc = cc, nc = nc)
}

#' The GMM fit of expgmm(), clab_expgmmd in src/apx.cpp; a warning when it
#' does not converge.
#' @noRd
.axgmfit <- function(d, yv, off, xm, zm, cc, nc, fe, endo, x, err, step,
                     maxit, tol, f) {
  a <- if (is.null(fe)) list() else .axcode(d[[fe[1L]]])
  b <- if (length(fe) < 2L) list() else .axcode(d[[fe[2L]]])
  r <- .Call(C_clab_r_expgmm, as.numeric(yv), xm, zm, off, a$c, a$n, b$c,
             b$n, as.integer(cc), as.integer(nc), if (err == "mult") 0L else 1L,
             match(step, c("one", "two", "iter")), as.integer(maxit), tol)
  if (r$st[4L] != 1) {
    warning(f, ": the fit did not converge in ", maxit, " iterations.",
            call. = FALSE)
  }
  r
}

#' The coefficients of an expgmm() fit r over the terms tm, their
#' covariance with the small-sample factor, and Hansen's J test:
#' list(v, tab, jt).
#' @noRd
.axgmtab <- function(r, tm, nc, ssc, level) {
  p <- length(tm)
  fac <- if (ssc == "G") nc / (nc - 1) else 1
  v <- r$vc[seq_len(p), seq_len(p), drop = FALSE] * fac
  dimnames(v) <- list(tm, tm)
  tab <- .axtab(tm, r$beta[seq_len(p)], sqrt(pmax(diag(v), 0)), level)
  tab$rr <- exp(tab$est)
  jd <- r$st[2L]
  jt <- data.frame(
    stat = r$st[1L],
    df = jd,
    p = if (is.na(r$st[1L])) NA_real_ else
      stats::pchisq(r$st[1L], jd, lower.tail = FALSE)
  )
  list(v = v, tab = tab, jt = jt)
}

#' The checks of windiv()'s arguments, in their order; the sectors by
#' width: two or more, nb of them, and the base sector among them:
#' list(dir, width, start, base, nb NULL with sect).
#' @noRd
.axwdck <- function(dir, width, start, area, base, sect, share, spd, f) {
  nb <- NULL
  if (!is.numeric(dir) || !length(dir)) {
    .ckstop(f, "`dir` must be numeric directions in degrees")
  }
  dir <- as.numeric(dir)
  # a direction is reduced modulo 360: past 1e9 R's %% loses its digits
  if (any(abs(dir) > 1e9, na.rm = TRUE)) {
    .ckstop(f, "`dir` must be directions in degrees, at most 1e9 in size")
  }
  if (!is.logical(share) || length(share) != 1L || is.na(share)) {
    .ckstop(f, "`share` must be TRUE or FALSE")
  }
  if (!is.null(spd) && (!is.numeric(spd) || length(spd) != length(dir) ||
                          any(spd < 0, na.rm = TRUE))) {
    .ckstop(f, "`spd` must give one speed from 0 per direction")
  }
  if (!is.null(area) && (length(area) != length(dir) || anyNA(area))) {
    .ckstop(f, "`area` must give one label per direction, none missing")
  }
  if (is.null(sect)) {
    width <- .cknum(width, "width", f, positive = TRUE)
    start <- .cknum(start, "start", f, min = -1e9, max = 1e9)
    nb <- round(360 / width)
    if (width >= 360 || abs(360 / width - nb) > 1e-9) {
      .ckstop(f, "`width` must divide 360 into two or more sectors")
    }
    if (nb > 2^26) {
      .ckstop(f, "`width` must divide 360 into at most 67108864 sectors")
    }
    base <- .cknum(base, "base", f, min = 1, max = nb, whole = TRUE)
  } else if (!is.numeric(sect) || length(sect) != 2L || !all(is.finite(sect)) ||
               sect[1L] %% 360 == sect[2L] %% 360) {
    .ckstop(f, "`sect` must be two different finite directions in degrees")
  }
  list(dir = dir, width = width, start = start, base = base, nb = nb)
}

#' windiv() by groups: the mean direction of each group's vector (weighted
#' by the speeds), the area of each group, and either the shares of its
#' hours in the sectors (share; list(m)) or the group's direction by avg:
#' list(dir, area, gl the groups).
#' @noRd
.axwdby <- function(dir, by, spd, area, share, sect, width, start, base,
                    edges, avg, nb, f) {
  if (length(by) != length(dir) || anyNA(by)) {
    .ckstop(f, "`by` must give one group per direction, none missing")
  }
  gk <- .axcode(by)
  gl <- unique(as.character(by))
  rd <- dir * pi / 180
  wv <- if (is.null(spd)) rep(1, length(dir)) else as.numeric(spd)
  ok <- is.finite(dir) & is.finite(wv)
  vs <- function(fun) {
    as.numeric(tapply(ifelse(ok, fun(rd) * wv, NA), gk$c, mean, na.rm = TRUE))
  }
  vdir <- (atan2(vs(sin), vs(cos)) * 180 / pi) %% 360
  # winds that cancel, or calm, have no direction: a mean vector shorter
  # than 1e-9 of the mean speed is rounding
  vdir[sqrt(vs(sin)^2 + vs(cos)^2) <= 1e-9 * vs(function(r) 1)] <- NA
  if (!is.null(area)) {
    nar <- tapply(as.character(area), gk$c, function(v) length(unique(v)))
    if (any(nar > 1L)) {
      .ckstop(f, "`area` must be constant within each `by` group")
    }
    area <- as.character(area)[!duplicated(gk$c)]
  }
  if (share) {
    return(list(m = .axwdshr(dir, ok, gk, gl, area, vdir, width, start, base,
                             edges, sect, f)))
  }
  dir <- switch(avg,
    vector = vdir,
    mean = as.numeric(tapply(ifelse(ok, dir, NA), gk$c, mean, na.rm = TRUE)),
    mode = {
      if (!is.null(sect)) {
        .ckstop(f, "`avg = \"mode\"` needs sectors by `width`, not `sect`")
      }
      sc <- .axsec(dir, width, start, edges)
      md <- as.numeric(tapply(ifelse(ok, sc, NA), gk$c, function(v) {
        v <- v[!is.na(v)]
        if (!length(v)) return(NA)
        tb <- table(factor(v, levels = seq_len(nb)))
        as.numeric(names(which.max(tb)))
      }))
      # the middle of the sector, which falls in it under either edges
      (start + (md - 0.5) * width) %% 360
    })
  list(dir = dir, area = area, gl = gl)
}

#' The shares of each group's hours in the sectors (by area, with areas),
#' the rows named by group and the mean direction as attribute "dir".
#' @noRd
.axwdshr <- function(dir, ok, gk, gl, area, vdir, width, start, base, edges,
                     sect, f) {
  if (!is.null(sect)) {
    .ckstop(f, "`share` needs sectors by `width`, not `sect`")
  }
  full <- windiv(
    ifelse(ok, dir, NA),
    width,
    start,
    NULL,
    base = base,
    edges = edges
  )
  lev <- if (is.null(area)) NULL else sort(unique(area))
  m <- rowsum(ifelse(is.na(full), 0, full), gk$c, reorder = TRUE) /
    as.numeric(tabulate(gk$c[ok] + 1L, gk$n))
  if (!is.null(lev)) {
    ai <- match(area, lev)
    mm <- matrix(0, nrow(m), ncol(m) * length(lev))
    for (r in seq_len(nrow(m))) {
      mm[r, (ai[r] - 1L) * ncol(m) + seq_len(ncol(m))] <- m[r, ]
    }
    colnames(mm) <- paste0(rep(colnames(full), length(lev)), ":",
                           rep(lev, each = ncol(m)))
    m <- mm
  }
  rownames(m) <- gl
  attr(m, "dir") <- vdir
  m
}

#' The indicator columns of windiv(): one for the sector sect, or one per
#' sector by width but the base, by area with areas.
#' @noRd
.axwdbin <- function(dir, sect, width, start, area, base, edges, nb) {
  if (!is.null(sect)) {
    inside <- (dir - sect[1L]) %% 360 < (sect[2L] - sect[1L]) %% 360
    m <- matrix(as.numeric(inside))
    colnames(m) <- paste0("w", format(sect[1L]), "_", format(sect[2L]))
  } else {
    ac <- NULL
    na <- 1L
    lev <- NULL
    if (!is.null(area)) {
      lev <- if (is.factor(area)) {
        levels(droplevels(area))
      } else {
        sort(unique(as.character(area)))
      }
      ac <- match(as.character(area), lev) - 1L
      na <- length(lev)
    }
    m <- .Call(
      C_clab_r_windbin,
      dir,
      width,
      start,
      ac,
      na,
      as.integer(base - 1),
      if (edges == "paper") 1L else 0L
    )
    # each edge formatted once: a sector's upper edge is the next one's
    # lower edge (format() of 2^26 numbers is most of the time here)
    lo <- format((start + (seq_len(nb) - 1) * width) %% 360, trim = TRUE)
    nm <- sprintf("w%s_%s", lo, c(lo[-1L], lo[1L]))[-base]
    colnames(m) <- if (is.null(lev)) {
      nm
    } else {
      paste0(rep(nm, na), ":", rep(lev, each = nb - 1L))
    }
  }
  m
}

#' The column checks of updwn() and its sources: list(s0, t0, s1, t1, line
#' the sources that are segments).
#' @noRd
.axudsrc <- function(d, y, ax, ay, day, wind, area, clus, wx, src, f) {
  .axcols(d, y, "y", f, n = 1L)
  .axcolsj(d, list(ax, ay), "ax, ay", f, 2L)
  .axcols(d, day, "day", f, n = 1L)
  .axcols(d, wind, "wind", f, n = 1L)
  .axcols(d, area, "area", f, n = 1L, null = TRUE)
  .axcols(d, clus, "clus", f, n = 1:2, null = TRUE)
  .axcols(d, wx, "wx", f, null = TRUE)
  s <- .axdat(src, f, "src")
  if (!all(c("x0", "y0") %in% names(s))) {
    .ckstop(f, "`src` must have columns x0 and y0")
  }
  for (k in c("x1", "y1")) if (is.null(s[[k]])) s[[k]] <- NA_real_
  for (k in c("x0", "y0", "x1", "y1")) {
    if (!is.numeric(s[[k]]) && !all(is.na(s[[k]]))) {
      .ckstop(f, "`src` column %s must be numeric", k)
    }
  }
  s0 <- as.numeric(s$x0)
  t0 <- as.numeric(s$y0)
  s1 <- as.numeric(s$x1)
  t1 <- as.numeric(s$y1)
  if (!all(is.finite(s0) & is.finite(t0))) {
    .ckstop(f, "`src` x0 and y0 must be finite")
  }
  line <- is.finite(s1) & is.finite(t1)
  list(s0 = s0, t0 = t0, s1 = s1, t1 = t1, line = line)
}

#' The checks of updwn()'s other arguments, in their order:
#' list(tol, band, level).
#' @noRd
.axudck <- function(tol, band, dist, agg, area, line, offs, se, clus, level,
                    f) {
  tol <- .cknum(tol, "tol", f, positive = TRUE, min = 0, max = 90)
  if (!identical(band, Inf)) band <- .cknum(band, "band", f, positive = TRUE)
  if (!is.null(dist)) {
    if (!is.numeric(dist) || length(dist) < 2L || anyNA(dist) || dist[1L] < 0 ||
          is.unsorted(dist, strictly = TRUE)) {
      .ckstop(f, "`dist` must be two or more increasing distances from 0")
    }
  }
  if (!is.logical(agg) || length(agg) != 1L || is.na(agg)) {
    .ckstop(f, "`agg` must be TRUE or FALSE")
  }
  if (is.null(area) && (!agg || !all(line))) {
    .ckstop(f, "`area` is needed for point sources and for agg = FALSE")
  }
  if (!is.null(offs)) {
    if (!all(line)) {
      .ckstop(f, "`offs` moves segments: every source must be a segment")
    }
    if (!is.numeric(offs) || !length(offs) || !all(is.finite(offs))) {
      .ckstop(f, "`offs` must be finite numbers")
    }
  }
  if (se == "twoway" && length(clus) != 2L) {
    .ckstop(f, "`se = \"twoway\"` needs two `clus` columns")
  }
  level <- .axlevel(level, f)
  list(tol = tol, band = band, level = level)
}

#' The columns updwn() reads: the counts, the coordinates, the wind, the
#' day (as labels, and as numbers for se = "nw"), the area of each row:
#' list(yv, xy, wd, dv, tnum, av).
#' @noRd
.axudprep <- function(d, y, ax, ay, day, wind, wx, area, se, f) {
  yv <- .axmat(d, y, f)[, 1L]
  if (any(yv < 0)) .ckstop(f, "column `%s` must hold counts, at least 0", y)
  xy <- .axmat(d, c(ax, ay), f)
  wd <- .axmat(d, wind, f)[, 1L]
  if (length(wx)) .axmat(d, wx, f)
  dv <- as.character(d[[day]])
  tnum <- NULL
  if (is.numeric(d[[day]]) || inherits(d[[day]], "Date")) {
    tnum <- as.numeric(d[[day]])
  }
  if (se == "nw" && is.null(tnum)) {
    .ckstop(f, "`se = \"nw\"` needs a day column of numbers or dates")
  }
  av <- if (!is.null(area)) as.character(d[[area]])
  if (!is.null(area) && anyDuplicated(.clkey(av, dv))) {
    .ckstop(f, "an area has two rows on one day")
  }
  list(yv = yv, xy = xy, wd = wd, dv = dv, tnum = tnum, av = av)
}

#' The side of each area against the sources a0, b0, a1, b1 (src/apx.cpp),
#' each source on its own for twin = "keep", and the table of the rows by
#' side: list(k, tb).
#' @noRd
.axudcls <- function(xy, wd, a0, b0, a1, b1, band, tol, twin) {
  labs <- c(`1` = "downwind", `0` = "upwind", `-1` = "along", `-2` = "nosource",
            `-3` = "twosources", `-4` = "onsource", `-5` = "missing")
  if (twin == "keep") {
    k <- .axudkeep(xy, wd, a0, b0, a1, b1, band, tol)
    # an area near no source counts once in the table
    hit <- k$dn != -2L
    none <- setdiff(seq_len(nrow(xy)), k$row[hit])
    lab <- labs[as.character(c(k$dn[hit], rep(-2L, length(none))))]
    tb <- table(factor(lab, levels = labs))
  } else {
    k <- .Call(
      C_clab_r_updwn,
      xy[, 1L],
      xy[, 2L],
      wd,
      a0,
      b0,
      a1,
      b1,
      band,
      tol,
      if (twin == "near") 1L else 0L
    )
    k$row <- seq_len(nrow(xy))
    tb <- table(factor(labs[as.character(k$dn)], levels = labs))
  }
  list(k = k, tb = tb)
}

#' The rows upwind and downwind of a source, their rings, and the cells of
#' the design (a side, or an area, of a source on a day), with the checks
#' that the wind, the clusters and the weather are constant within a cell:
#' list(rw, ring, sr, sd0, dn, g, cell, sdy).
#' @noRd
.axudcell <- function(k, dist, line, agg, area, av, dv, d, clus, wx, f) {
  same <- function(v, cell) {
    any(tapply(v, cell, function(u) length(unique(u))) > 1L)
  }
  use <- k$dn >= 0L
  if (sum(use) < 2L) {
    .ckstop(f, "fewer than two rows are upwind or downwind of a source")
  }
  rw <- k$row[use]
  ring <- if (is.null(dist)) {
    rep("", sum(use))
  } else {
    as.character(.axcut(k$dst[use], dist, TRUE))
  }
  keep <- !is.na(ring)
  rw <- rw[keep]
  ring <- ring[keep]
  sr <- k$src[use][keep]
  sd0 <- k$side[use][keep]
  dn <- k$dn[use][keep]
  if (!length(rw)) .ckstop(f, "no row falls in the rings of `dist`")
  ln <- line[sr]
  g <- ifelse(
    ln & agg,
    .clkey("s", sr, sd0, ring),
    .clkey("a", if (is.null(area)) "" else av[rw], sr, ring)
  )
  cell <- .clkey(g, dv[rw])
  sdy <- .clkey(sr, dv[rw])
  if (same(dn, cell)) {
    .ckstop(
      f,
      paste0(
        "the wind differs between areas of one side and day: give one ",
        "direction per day, or agg = FALSE"
      )
    )
  }
  for (cc in c(clus, wx)) {
    if (same(as.character(d[[cc]])[rw], cell)) {
      .ckstop(
        f,
        "column `%s` must be constant within each side (area) and day",
        cc
      )
    }
  }
  list(rw = rw, ring = ring, sr = sr, sd0 = sd0, dn = dn, g = g,
       cell = cell, sdy = sdy)
}

#' The table updwn() fits: the counts summed by cell, the downwind
#' indicator (by ring, with rings), each side's own weather terms:
#' list(e, xs the downwind terms).
#' @noRd
.axuddat <- function(yv, rw, ring, sr, dn, g, cell, sdy, tnum, d, dist, clus,
                     wx) {
  o <- !duplicated(cell)
  e <- data.frame(
    y = as.numeric(rowsum(yv[rw], cell, reorder = FALSE)),
    g = g[o],
    sd = sdy[o],
    down = as.numeric(dn[o]),
    row = seq_len(sum(o))
  )
  if (!is.null(tnum)) e$t <- tnum[rw][o]
  for (cc in clus) e[[cc]] <- d[[cc]][rw][o]
  xs <- "down"
  if (!is.null(dist)) {
    rl <- ring[o]
    lv <- levels(.axcut(dist[-1L], dist, TRUE))
    xs <- character()
    for (l in lv[lv %in% rl]) {
      nm <- paste0("down:", l)
      e[[nm]] <- e$down * (rl == l)
      xs <- c(xs, nm)
    }
  }
  if (length(wx)) {
    # each side's own response to the weather, less one side per source
    # (the route-date effects absorb the weather of each route)
    gl <- unique(e$g)
    gs <- sr[o][match(gl, e$g)]
    for (w in wx) {
      wv <- as.numeric(d[[w]][rw][o])
      for (l in gl[duplicated(gs)]) {
        nm <- paste0(w, ":side", match(l, gl))
        e[[nm]] <- wv * (e$g == l)
      }
    }
  }
  list(e = e, xs = xs)
}

#' The fit of the updwn() table e: ppmlfe() for norm = "pois", ivfe() on the
#' normalised counts otherwise, with the side and source-day effects.
#' @noRd
.axudfit <- function(e, xs, se, ssc, clus, norm, lag, nboot, seed, level,
                     f) {
  xa <- setdiff(names(e), c("y", "g", "sd", "down", "row", "t", clus))
  xa <- c(xs, setdiff(xa, xs))
  cl <- if (se == "hc1") "row" else if (is.null(clus)) "g" else clus
  tcol <- if (se == "nw") "t" else NULL
  if (norm == "pois") {
    r <- ppmlfe(
      e,
      "y",
      xa,
      fe = c("g", "sd"),
      clus = cl,
      se = se,
      ssc = ssc,
      time = tcol,
      lag = lag,
      nboot = nboot,
      seed = seed,
      level = level
    )
  } else {
    e$y <- switch(norm, mean = {
      m <- mean(e$y)
      if (m <= 0) .ckstop(f, "the counts are all 0")
      e$y / m
    }, none = e$y, log = log1p(e$y))
    r <- ivfe(
      e,
      "y",
      x = xa,
      fe = c("g", "sd"),
      clus = cl,
      se = se,
      ssc = ssc,
      time = tcol,
      lag = lag,
      nboot = nboot,
      seed = seed,
      level = level
    )
  }
  r
}

#' The placebo estimates of updwn(): run() on the segments moved by each
#' offset, NA with a warning where a moved segment has too few areas.
#' @noRd
.axudplc <- function(offs, s0, t0, s1, t1, run, f) {
  len <- sqrt((s1 - s0)^2 + (t1 - t0)^2)
  nx <- -(t1 - t0) / len
  ny <- (s1 - s0) / len
  do.call(rbind, lapply(offs, function(o) {
    # a moved segment with areas on one side only has nothing to compare
    ro <- tryCatch(run(s0 + o * nx, t0 + o * ny, s1 + o * nx, t1 + o * ny),
                   error = function(e) NULL)
    if (is.null(ro)) {
      warning(f, ": no estimate for the segments moved by ", format(o),
              ": too few areas upwind and downwind of them.", call. = FALSE)
      return(data.frame(off = o, est = NA_real_, se = NA_real_, lo = NA_real_,
                        hi = NA_real_, p = NA_real_, n = 0L))
    }
    c0 <- ro$coef[1L, ]
    data.frame(off = o, est = c0$est, se = c0$se, lo = c0$lo, hi = c0$hi,
               p = c0$p, n = ro$n)
  }))
}

#' The sides of the areas against each source on its own (twin = "keep"):
#' the results of the sources one after another, each row with its source
#' and its row of the data.
#' @noRd
.axudkeep <- function(xy, wd, a0, b0, a1, b1, band, tol) {
  parts <- lapply(seq_along(a0), function(j) {
    k <- .Call(
      C_clab_r_updwn,
      xy[, 1L],
      xy[, 2L],
      wd,
      a0[j],
      b0[j],
      a1[j],
      b1[j],
      band,
      tol,
      0L
    )
    k$src[!is.na(k$src)] <- j
    k$row <- seq_len(nrow(xy))
    k
  })
  list(
    src = unlist(lapply(parts, `[[`, "src")),
    side = unlist(lapply(parts, `[[`, "side")),
    dn = unlist(lapply(parts, `[[`, "dn")),
    dst = unlist(lapply(parts, `[[`, "dst")),
    row = unlist(lapply(parts, `[[`, "row"))
  )
}

#' The keys of expjn()'s two tables: present and not missing in both, and
#' no value column of the exposure table in the outcome table: the names
#' of the exposure table's value columns.
#' @noRd
.axjnck <- function(e, o, by, f) {
  for (nm in c("expo", "outc")) {
    t <- if (nm == "expo") e else o
    miss <- setdiff(by, names(t))
    if (length(miss)) {
      .ckstop(
        f,
        "`%s` lacks the key columns: %s",
        nm,
        toString(miss)
      )
    }
    if (anyNA(t[by])) .ckstop(f, "`%s` has missing keys", nm)
  }
  val <- setdiff(names(e), by)
  if (!length(val)) .ckstop(f, "`expo` has no columns besides the keys")
  clash <- intersect(val, names(o))
  if (length(clash)) {
    .ckstop(
      f,
      "columns in both tables besides the keys: %s",
      toString(clash)
    )
  }
  val
}

#' The degrees of freedom of the fit for the small-sample factor "nk": the
#' p coefficients, the constant, and the levels of every fixed effect not
#' nested in a cluster column of cls.
#' @noRd
.axvark <- function(cls, p, fe, d) {
  k <- p + 1
  for (f in fe) {
    if (!any(vapply(cls, function(cc) .axnest(d[[f]], d[[cc]]), NA))) {
      k <- k + length(unique(d[[f]])) - 1
    }
  }
  k
}

#' The clusters of .axvar(): their codes for se = "cluster" or "twoway",
#' the unit codes, days and lag for se = "nw", and the kind of the
#' sandwich in src/apx.cpp: list(c1, n1, c2, n2, g, kind, k, tv, lg).
#' @noRd
.axvarcl <- function(r, d, se, clus, time, lag, fe, fn, p) {
  n <- nrow(r$sco)
  c1 <- c2 <- tv <- NULL
  n1 <- n2 <- 0L
  lg <- 0L
  if (se %in% c("cluster", "twoway")) {
    cl <- .axcl(d, clus, fn)
    c1 <- cl$c1
    n1 <- cl$n1
    c2 <- cl$c2
    n2 <- cl$n2
    g <- cl$g
    kind <- if (se == "twoway") 1L else 0L
    k <- .axvark(clus, p, fe, d)
  } else {
    g <- n
    kind <- match(se, c("hc1", "nw", "dk")) + 1L
    k <- .axvark(character(), p, fe, d)
    if (se == "nw") {
      u <- .axcode(d[[clus[1L]]])
      c1 <- u$c
      n1 <- u$n
      tv <- .axtime(d, time, fn, se)
      if (is.null(lag)) lag <- .axnwlag(r$sco, u$c, tv)
      lg <- as.integer(.cknum(lag, "lag", fn, min = 0, whole = TRUE))
    } else if (se == "dk") {
      tv <- .axtime(d, time, fn, se)
      g <- length(unique(tv))
      if (is.null(lag)) lag <- .axdklag(r$sco, tv)
      lg <- as.integer(.cknum(lag, "lag", fn, min = 0, whole = TRUE))
    }
  }
  list(c1 = c1, n1 = n1, c2 = c2, n2 = n2, g = g, kind = kind, k = k,
       tv = tv, lg = lg)
}

#' The sandwich of .axvar() with the clusters cl: each two-way component
#' with its own factor (twc = "each"), or all with fac.
#' @noRd
.axvarvc <- function(r, se, twc, ssc, cl, fac, n, k) {
  if (se == "twoway" && twc == "each") {
    # Cameron, Gelbach and Miller (2011, p. 241): each of the three
    # components with its own factor, G, H and I (the intersections)
    c12 <- .axcode(paste(cl$c1, cl$c2))
    f1 <- function(gg) {
      switch(ssc, G = gg / (gg - 1),
             nk = gg / (gg - 1) * (n - 1) / (n - k), none = 1)
    }
    one <- function(cc, nc) {
      .Call(C_clab_r_vcx, r$sco, r$brd, 0L, cc, nc, NULL, 0L, NULL, 0L,
            f1(nc))
    }
    v <- one(cl$c1, cl$n1) + one(cl$c2, cl$n2) - one(c12$c, c12$n)
  } else {
    v <- .Call(
      C_clab_r_vcx,
      r$sco,
      r$brd,
      cl$kind,
      cl$c1,
      cl$n1,
      cl$c2,
      cl$n2,
      cl$tv,
      as.integer(cl$lg),
      fac
    )
  }
  v
}

#' The check of invsn()'s temperatures.
#' @noRd
.axinck <- function(tlow, tup, f) {
  if (!is.numeric(tlow) || !is.numeric(tup) || length(tlow) != length(tup) ||
        !length(tlow)) {
    .ckstop(f, "`tlow` and `tup` must be numeric vectors of one length")
  }
  invisible(NULL)
}

#' The check of invsn()'s breaks.
#' @noRd
.axinbrk <- function(brk, f) {
  if (!is.numeric(brk) || length(brk) < 2L || anyNA(brk) ||
        is.unsorted(brk, strictly = TRUE)) {
    .ckstop(f, "`brk` must be two or more increasing numbers")
  }
  invisible(NULL)
}

#' invsn() by group (`by`): per group the readings with both
#' temperatures, the mean difference by `sign` and the inversion by `rule`
#' (every reading, any reading, or the mean difference above 0); NA for a
#' group without a reading. The "diag" attribute as for rows, over groups.
#' @noRd
.axinby <- function(up, by, sign, rule, brk, f) {
  if (!is.atomic(by) || length(by) != length(up) || anyNA(by)) {
    .ckstop(f, "`by` must give the group of each reading, with no NA")
  }
  if (!is.null(brk)) .axinbrk(brk, f)
  g <- sort(unique(by))
  k <- match(by, g)
  ok <- is.finite(up)
  s <- vapply(seq_along(g), function(j) {
    u <- up[k == j & ok]
    if (!length(u)) return(c(NA_real_, NA_real_))
    c(mean(u), switch(rule, all = all(u > 0), any = any(u > 0),
                      mean = mean(u) > 0))
  }, numeric(2))
  r <- data.frame(by = g, n = tabulate(k[ok], length(g)),
                  diff = if (sign == "upper") s[1L, ] else -s[1L, ],
                  inv = as.integer(s[2L, ]))
  if (!is.null(brk)) r$bin <- .axcut(r$diff, brk)
  h <- r$n > 0
  attr(r, "diag") <- data.frame(
    n = sum(h), zero = if (any(h)) mean(r$inv[h] == 0L) else NA_real_,
    min = if (any(h)) min(r$diff[h]) else NA_real_,
    max = if (any(h)) max(r$diff[h]) else NA_real_
  )
  r
}

#' The "diag" attribute of invsn(): the rows with both temperatures, the
#' share of them without an inversion and the support of the difference dv.
#' @noRd
.axindg <- function(up, dv) {
  ok <- is.finite(up)
  data.frame(
    n = sum(ok), zero = if (any(ok)) mean(up[ok] <= 0) else NA_real_,
    min = if (any(ok)) min(dv[ok]) else NA_real_,
    max = if (any(ok)) max(dv[ok]) else NA_real_
  )
}

#' The checks of plcday()'s columns, estimator, shifts and days, in their
#' order: the days as numbers.
#' @noRd
.axpdck <- function(d, var, unit, day, with, shift, est, shifts, f) {
  .axcols(d, var, "var", f, n = 1L)
  .axcols(d, unit, "unit", f, n = 1L)
  .axcols(d, day, "day", f, n = 1L)
  .axcols(d, with, "with", f, null = TRUE)
  if (shift == "z" && !length(with)) {
    .ckstop(f, "`shift = \"z\"` needs the instruments in `with`")
  }
  if (!.axest(est)) {
    .ckstop(f, "`est` must be an estimator function, such as ppmlfe")
  }
  .axpdsh(shifts, f)
  tv <- d[[day]]
  if (!is.numeric(tv) && !inherits(tv, "Date")) {
    .ckstop(f, "column `%s` must hold numbers or dates", day)
  }
  as.numeric(tv)
}

#' The check of plcday()'s shifts, in two steps: numbers, then whole,
#' not 0 and distinct.
#' @noRd
.axpdsh <- function(shifts, f) {
  m <- "`shifts` must be distinct whole numbers of days other than 0"
  if (!is.numeric(shifts) || !length(shifts) || !all(is.finite(shifts))) {
    .ckstop(f, m)
  }
  if (any(shifts != round(shifts)) || any(shifts == 0) ||
        anyDuplicated(shifts)) {
    .ckstop(f, m)
  }
  invisible(NULL)
}

#' One row of plcday()'s table: the columns mv moved by s days within the
#' place, fit() on the rows left, the coefficient of var.
#' @noRd
.axpdrow <- function(s, d, uc, tv, mv, var, fit, f) {
  ix <- .Call(C_clab_r_dshift, uc, tv, s)
  k <- !is.na(ix)
  if (sum(k) < 2L) {
    .ckstop(f, "a shift of %s days leaves fewer than two rows", format(s))
  }
  ds <- d[k, , drop = FALSE]
  for (v in mv) ds[[v]] <- d[[v]][ix[k]]
  r <- fit(ds)
  cf <- r[["coef"]]
  if (!is.data.frame(cf) || !var %in% cf[["term"]]) {
    .ckstop(f, "`est` returned no coefficient for `%s`", var)
  }
  cf <- cf[cf[["term"]] == var, , drop = FALSE]
  data.frame(shift = s, est = cf[["est"]], se = cf[["se"]], lo = cf[["lo"]],
             hi = cf[["hi"]], p = cf[["p"]], n = sum(k))
}
