#' An event study: the effect period by period around adoption
#'
#' Leads and lags of a policy's adoption from a two-way fixed-effects
#' regression on indicators of the time since adoption, with the joint test
#' that the leads are zero (no effect before the policy, the testable part
#' of parallel trends), and the raw mean outcome of each adoption cohort
#' around its adoption.
#'
#' With \eqn{G_i} the period unit \eqn{i} is first treated, the model is
#' \deqn{y_{it} = \sum_{k \ne r} \gamma_k 1(t - G_i = k) + x_{it}^\top
#'   \theta + \alpha_i + \mu_t + \varepsilon_{it}}{y_it = sum_(k != r)
#'   g_k 1(t - G_i = k) + x_it' theta + a_i + m_t + e_it}
#' for \eqn{k} from `-leads` to `lags`, with \eqn{x_{it}}{x_it} the
#' columns of `adj`, \eqn{\alpha_i}{a_i} and \eqn{\mu_t}{m_t} the unit
#' and period effects, and \eqn{r} = `ref` the period left out (the one
#' before adoption by default). Times beyond the window are binned into its
#' ends (`bin = TRUE`) or their rows dropped. Units never treated have every
#' indicator 0. The variance, the clusters and the degrees of freedom are
#' those of [didfe()]. The pre-trend test is the Wald statistic
#' \eqn{W = \hat\gamma_{pre}^\top V_{pre}^{-1} \hat\gamma_{pre}}{W =
#' g_pre' V_pre^-1 g_pre} over the \eqn{q} leads estimated, reported as
#' \eqn{F = W / q} on \eqn{q} and \eqn{G - 1} degrees of freedom,
#' \eqn{G} the clusters. A large p-value is weak comfort: a test of few
#' leads with wide intervals passes trends that would bias the effects
#' (Freyaldenhoven, Hansen and Shapiro 2019).
#'
#' With staggered adoption and effects that change over time, the lead and
#' lag coefficients can mix in effects from other periods (Sun and Abraham
#' 2021); [stgdid()] gives event-time effects free of that.
#'
#' `coh` is the mean outcome of each cohort (the units first treated in one
#' period) in each period, as a trailing moving average over `ma` periods,
#' by time since adoption within the window, and with `norm = TRUE` scaled
#' to 1 in the period before adoption: a check, before any model, that the
#' cohorts moved together before the policy.
#'
#' With `mbar`, the effects are bounded when the trend after adoption may
#' depart from parallel by up to `mbar` times the largest departure seen
#' before it (the relative magnitudes of Rambachan and Roth 2023): with
#' \eqn{D = \max_k |\gamma_{k+1} - \gamma_k|}{D = max_k |g_(k+1) - g_k|}
#' over the pre-period coefficients (the reference at 0), the bias at event
#' time \eqn{e \ge 0}{e >= 0} is at most \eqn{(e + 1) \bar M D}{(e + 1)
#' mbar D}, \eqn{\bar M}{mbar} = `mbar`, so the identified set of the
#' target (the mean effect after adoption, or the event time `target`) is
#' its estimate \eqn{\pm}{+-} the mean over its event times of
#' \eqn{(e + 1) \bar M D}{(e + 1) mbar D} (`lob`, `upb`). The interval
#' (`lo`, `hi`) draws
#' the coefficients `draws` times from their normal distribution with the
#' cluster-robust covariance, computes the bounds for each, and takes the
#' `(1 - level) / 2` quantile of the lower and the `(1 + level) / 2`
#' quantile of the upper: by Bonferroni it covers the identified set with
#' probability at least `level`. It is conservative; the conditional and
#' hybrid intervals of Rambachan and Roth are shorter. `brk` is the
#' smallest `mbar` (by bisection, up to 10; `Inf` beyond) whose interval
#' holds 0.
#'
#' Errors: `leads` not a whole number from 1, `lags` from 0, or the two
#' adding to more than the rows; `ref` outside `-leads` to `lags`; `time`
#' not whole numbers; no unit ever treated; an event time in the window
#' with no row; `ma` not a whole number from 1; `draws` not a whole
#' number from 100 to \eqn{2^{26}}{2^26}; `mbar` without a lead besides
#' the reference; `target` not an estimated event time from 0; `level`
#' not between 0 and 1; and the errors of [didfe()] for `y`, `unit`,
#' `adj`, `clus` and `w`.
#'
#' @section Setting and notation:
#' Units \eqn{i} observed in periods \eqn{t}, outcome \eqn{y_{it}}{y_it},
#' adoption period \eqn{G_i} (\eqn{G_i = \infty}{G_i = Inf} for a unit
#' never treated), event time \eqn{k = t - G_i}{k = t - G_i} (binned to
#' \eqn{[-leads, lags]} with `bin = TRUE`), reference \eqn{r}, \eqn{q}
#' the leads estimated besides \eqn{r}, \eqn{G} the clusters,
#' \eqn{\bar M}{mbar} the argument `mbar`. The estimands are the
#' \eqn{\gamma_k}{g_k}: the mean effect \eqn{k} periods after adoption
#' relative to period \eqn{r}, under the assumptions below.
#'
#' @section Assumptions:
#' Parallel trends (the untreated outcomes of all cohorts move together),
#' no anticipation before the leads, treatment that stays on, and, for
#' the \eqn{\gamma_k}{g_k} to be clean event-time effects, effects that
#' are the same across cohorts (else see [stgdid()]). The variance is
#' cluster-robust, valid with many clusters; with few the \eqn{F} on
#' \eqn{G - 1} degrees of freedom is an approximation. The sensitivity
#' bounds assume the relative-magnitude restriction holds with the given
#' \eqn{\bar M}{mbar}; they say nothing outside it.
#'
#' @inheritParams didfe
#' @param time The period of each row: whole numbers (a year, a month
#'   counted from a start); each unit at most once per period.
#' @param first The period each row's unit is first treated: numbers,
#'   constant within units; `NA`, 0 or `Inf` for a unit never treated.
#'   Treatment is taken to stay on.
#' @param leads,lags The periods before and after adoption estimated: whole
#'   numbers, `leads` at least 1 and `lags` at least 0, with `leads` plus
#'   `lags` at most the number of rows. Defaults `leads = 4`, `lags = 4`.
#' @param ref The event time left out: a whole number from `-leads` to
#'   `lags`. Default `-1`.
#' @param bin `TRUE` to bin event times beyond the window into its ends,
#'   `FALSE` to drop their rows. Default `TRUE`.
#' @param ma The width of the moving average of the cohort means: a whole
#'   number, at least 1 (1 for none). Default `1`.
#' @param norm `TRUE` to scale each cohort's means to 1 in the period
#'   before adoption. Default `TRUE`.
#' @param mbar `NULL` (the default: no sensitivity bounds), or the bounds
#'   on the departure from parallel trends
#'   relative to the largest before adoption: numbers from 0.
#' @param target `NULL` for the mean effect after adoption, or one event
#'   time from 0.
#' @param draws The normal draws of the sensitivity interval: a whole
#'   number from 100 to 67108864 (2^26). Default `5000`.
#' @param seed The seed of the draws: `NULL` to draw it from R's generator,
#'   or a whole number from 0.
#' @return An object of class `evtst`, a list: `est`, one row per event
#'   time (`evtm`, `est`, `se`, `lo`, `hi`, `stat`, `p`), the reference a
#'   row with `est` 0; `pre`, the pre-trend test (`f`, `df1`, `df2`, `p`;
#'   `NA` without leads to test); `vcov`, the variance of the estimated
#'   event times; `coh`, the cohort means (`cohort`, `evtm`, `value`); `n`,
#'   the rows used; `ncl`, the clusters; and `level`; with `mbar`, `sens`
#'   (`mbar`, `lob`, `upb`, `lo`, `hi`) and `brk`, else `NULL`.
#' @references
#'   Sun, L. and Abraham, S. (2021). Estimating dynamic treatment effects in
#'   event studies with heterogeneous treatment effects. *Journal of
#'   Econometrics*, 225(2), 175-199. \doi{10.1016/j.jeconom.2020.09.006}
#'
#'   Freyaldenhoven, S., Hansen, C. and Shapiro, J. M. (2019). Pre-event
#'   trends in the panel event-study design. *American Economic Review*,
#'   109(9), 3307-3338. \doi{10.1257/aer.20180609}
#'
#'   Rambachan, A. and Roth, J. (2023). A more credible approach to
#'   parallel trends. *The Review of Economic Studies*, 90(5), 2555-2591.
#'   \doi{10.1093/restud/rdad018}
#' @seealso [didfe()] for the variance, [stgdid()] for staggered adoption.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
#' i <- match(d$town, LETTERS)
#' d$first <- c(2019, 2019, 2019, 2019, 2021, 2021, 2021, 2021,
#'              NA, NA, NA, NA)[i]
#' on <- !is.na(d$first) & d$year >= d$first
#' d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * on + sin(seq_len(120))
#' e <- evtst(d$rate, d$town, d$year, d$first, leads = 3, lags = 3)
#' e
#' e$pre
#' # how far trends may bend before the effect is lost
#' evtst(d$rate, d$town, d$year, d$first, leads = 3, lags = 3,
#'       mbar = c(0, 1, 2), seed = 1)$sens
#' # the simulated panel of polex(): a reform with a known effect of -3
#' p <- polex()
#' evtst(p$crmrate, p$district, p$month, p$refmonth, leads = 3,
#'       lags = 3)$est
#' @export
evtst <- function(y, unit, time, first, leads = 4, lags = 4, ref = -1,
                  bin = TRUE, adj = NULL, clus = NULL, w = NULL, ma = 1,
                  norm = TRUE, mbar = NULL, target = NULL, draws = 5000,
                  seed = NULL, level = 0.95) {
  .Call(C_clab_r_evtst, y, unit, time, first, leads, lags, ref, bin, adj,
        clus, w, ma, norm, mbar, target, draws, seed, level)
}

#' @export
print.evtst <- function(x, ...) {
  cat("evtst: ", x[["n"]], " rows, ", x[["ncl"]], " clusters\n", sep = "")
  print(x[["est"]], row.names = FALSE)
  p <- x[["pre"]]
  if (!is.na(p[["f"]])) {
    cat("leads jointly zero: F = ", format(p[["f"]]), " on ", p[["df1"]],
        " and ", p[["df2"]], " df, p = ", format(p[["p"]]), "\n", sep = "")
  }
  if (!is.null(x[["sens"]])) {
    cat("bounds under departures from parallel trends:\n")
    print(x[["sens"]], row.names = FALSE)
    cat("breakdown mbar ", format(x[["brk"]]), "\n", sep = "")
  }
  invisible(x)
}
