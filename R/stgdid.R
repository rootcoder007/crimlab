#' Effects of a policy adopted at different times
#'
#' Difference-in-differences estimators for staggered adoption that never
#' use an already-treated unit as a control: the group-time effects of
#' Callaway and Sant'Anna (2021), optionally with covariates; the
#' regression on cohort-period cells of Wooldridge (2021); and, for a
#' treatment that switches on and off, the estimator of de Chaisemartin and
#' D'Haultfoeuille (2020) with its placebo. Standard errors come from the
#' cluster bootstrap.
#'
#' Let cohort \eqn{g} be the units first treated in period \eqn{g}, with
#' \eqn{n_g} units, \eqn{Y_{it}}{Y_it} the outcome of unit \eqn{i} in period
#' \eqn{t}, and the comparison units \eqn{C_{gt}}{C_gt} those never treated
#' (`ctrl = "never"`) or not yet treated by period \eqn{\max(t, b)}{max(t,
#' b)} (`"notyet"`, outside cohort \eqn{g}). For `mthd = "csa"` the
#' group-time effect is the cohort's mean change from the base period
#' \eqn{b} less the comparison units',
#' \deqn{\begin{aligned} \widehat{\mathrm{ATT}}(g, t) &= \frac{1}{n_g} \sum_{i
#'   \in g} \Delta_i - \frac{1}{|C_{gt}|} \sum_{i \in C_{gt}} \Delta_i, \\
#'   \Delta_i &= Y_{it} - Y_{ib}, \end{aligned}}{ATT(g, t) = mean_g(D) -
#'   mean_C(D), D_i =
#'   Y_it - Y_ib,}
#' with \eqn{b = g - 1} from adoption on (\eqn{t \ge g}{t >= g}) and
#' \eqn{b = t - 1} before (the `"varying"` base of the 'did' package), so an
#' effect before adoption is a placebo over one period. With `adj`,
#' parallel trends need hold only given the covariates \eqn{X_i}, taken at
#' the base period, and each cell is the estimator of Sant'Anna and Zhao
#' (2020) on the cohort and its comparison units:
#' \deqn{\begin{aligned} \widehat{\mathrm{ATT}}_{dr}(g, t) &= \frac{1}{n_g}
#'   \sum_{i \in g} \{\Delta_i - \hat m(X_i)\} - \frac{\sum_{i \in C} \omega_i
#'   \{\Delta_i - \hat m(X_i)\}}{\sum_{i \in C} \omega_i}, \\ \omega_i &=
#'   \frac{\hat p(X_i)}{1 - \hat p(X_i)}, \end{aligned}}{ATT_dr = mean_g(D -
#'   m(X)) - sum_C w (D -
#'   m(X)) / sum_C w, w = p / (1 - p),}
#' with \eqn{\hat m}{m} the least-squares fit of \eqn{\Delta}{D} on \eqn{X}
#' among the comparison units and \eqn{\hat p}{p} the logistic propensity of
#' belonging to the cohort, fitted on the cohort and its comparison units
#' (capped at \eqn{1 - 10^{-6}}{1 - 1e-6}). `"ipw"` is the same with
#' \eqn{\hat m = 0}{m = 0}; `"reg"` is the first term alone,
#' \eqn{n_g^{-1} \sum_{i \in g} \{\Delta_i - \hat m(X_i)\}}{mean_g(D -
#' m(X))}. Comparison units with \eqn{\hat p \ge 0.995}{p >= 0.995} get
#' weight 0, as 'DRDID' does. Use covariates fixed before treatment.
#'
#' For `mthd = "wool"`, the regression of the outcome on unit and period
#' effects and one indicator for every treated cohort-period cell,
#' \deqn{Y_{it} = \alpha_i + \lambda_t + \sum_{g} \sum_{s \ge g}
#'   \tau_{gs} 1\{G_i = g, t = s\} + \varepsilon_{it},}{Y_it = a_i + l_t +
#'   sum_g sum_(s >= g) tau_gs 1(G_i = g, t = s) + e_it,}
#' gives each \eqn{\mathrm{ATT}(g, t)}{ATT(g, t)} after adoption as
#' \eqn{\hat\tau_{gt}}{tau_gt} (without covariates this is the imputation
#' estimator); without units never treated, the periods from the last
#' adoption on are left out.
#'
#' The overall effect averages the effects after adoption weighted by
#' cohort size (the `"simple"` aggregation of 'did'), and the effect at
#' event time \eqn{e} averages over the cohorts observed at \eqn{e}:
#' \deqn{\begin{aligned} \hat\theta &= \frac{\sum_{(g, t): t \ge g} n_g
#'   \widehat{\mathrm{ATT}}(g, t)}{\sum_{(g, t): t \ge g} n_g}, \\ \hat\theta(e)
#'   &= \frac{\sum_g n_g \widehat{\mathrm{ATT}}(g, g + e)} {\sum_g n_g},
#'   \end{aligned}}{theta = sum_(t >= g) n_g ATT(g, t) / sum_(t >= g) n_g,
#'   theta(e) = sum_g n_g ATT(g, g + e) / sum_g n_g,}
#' over the cells that could be estimated. Event time counts observed
#' periods, so \eqn{e < 0} are the placebo cells. Units treated from the
#' first period are left out.
#'
#' For `mthd = "dcdh"`, in each period \eqn{t} the \eqn{N_{+,t}}{N+_t}
#' units that switch into treatment are compared with the units untreated
#' in \eqn{t - 1} and \eqn{t}, and the \eqn{N_{-,t}}{N-_t} units that
#' switch out with the units treated in both:
#' \deqn{\begin{aligned} \mathrm{DID}_{+,t} &= \bar\Delta_{\mathrm{join}} -
#'   \bar\Delta_{\mathrm{stay\,0}}, \\ \mathrm{DID}_{-,t} &=
#'   \bar\Delta_{\mathrm{stay\,1}} - \bar\Delta_{\mathrm{leave}}, \\
#'   \mathrm{DID}_M &= \frac{\sum_t (N_{+,t} \mathrm{DID}_{+,t} + N_{-,t}
#'   \mathrm{DID}_{-,t})}{\sum_t (N_{+,t} + N_{-,t})}, \end{aligned}}{DID+_t =
#'   mean(D, joiners) - mean(D, stayers at 0), DID-_t = mean(D, stayers at
#'   1) - mean(D, leavers), DID_M = sum_t (N+_t DID+_t + N-_t DID-_t) /
#'   sum_t (N+_t + N-_t),}
#' with \eqn{\bar\Delta}{mean(D)} the mean change \eqn{Y_{it} -
#' Y_{i,t-1}}{Y_it - Y_i,t-1} of each group; a period enters only for the
#' switchers that have a comparison group in it, and `n` counts those
#' switchers. The placebo runs the same comparison one period earlier
#' (change from \eqn{t - 2} to \eqn{t - 1}), for units whose treatment did
#' not change over those two periods; it should be near zero.
#'
#' Standard errors are the standard deviations (on \eqn{R - 1}) over the
#' \eqn{R} = `reps` bootstrap samples of the clusters (units by default),
#' drawn with replacement, with everything recomputed; a sample in which
#' an estimate cannot be computed is dropped for that estimate. Intervals
#' are normal: \eqn{\hat\theta \pm z_{1 - \alpha/2}\, \mathrm{se}}{theta
#' +/- z(1 - alpha/2) se}, with \eqn{1 - \alpha}{1 - alpha} the `level`.
#'
#' The effects are averages over the treated places under the parallel
#' trends assumption; they say nothing about why one place changed, and a
#' placebo far from zero is a warning that the assumption fails.
#'
#' Errors: an unbalanced panel; both or neither of `first` and `trt`;
#' `first` not one of the periods; `trt` not 0 or 1, or switching off for
#' `"csa"` and `"wool"`; `adj` with another `mthd`; `clus` not constant
#' within units, or one cluster; no unit first treated after the first
#' period; for `"dcdh"`, no switcher with a comparison; `reps` not a whole
#' number from 0; `level` outside 0 to 1.
#'
#' @details
#' \strong{Notation.} Units \eqn{i}, periods \eqn{t = 1, \dots, T}{t = 1,
#' ..., T} (the sorted distinct values of `time`), \eqn{G_i} the first
#' treated period of unit \eqn{i} (\eqn{\infty}{Inf} for never), cohort
#' \eqn{g = \{i : G_i = g\}}{g = {i : G_i = g}}, \eqn{D_{it} \in \{0,
#' 1\}}{D_it in {0, 1}} the treatment for `"dcdh"`; the other symbols as
#' in the displays above. The estimand of each cell is \eqn{\mathrm{ATT}(g,
#' t) = E[Y_{it}(g) - Y_{it}(\infty) \mid G_i = g]}{ATT(g, t) = E[Y_it(g) -
#' Y_it(Inf) | G_i = g]}.
#'
#' \strong{Algorithm.} `"csa"` without `adj`: means of changes, closed
#' form. With `adj`: the outcome regression by least squares and the
#' propensity by logistic regression, each by iteratively reweighted
#' least squares (tolerance \eqn{10^{-10}}{1e-10}, at most 50 steps); a
#' cell whose fit fails is `NaN` and left out of the aggregates.
#' `"wool"`: the two-way fixed-effects fit of [didfe()] (its iterative
#' projections, tolerance \eqn{10^{-10}}{1e-10}, at most 10000 iterations)
#' with one indicator per treated cohort-period cell. `"dcdh"`: means of
#' changes per period, closed form. The bootstrap redraws whole clusters
#' (only clusters with a unit the estimate uses), a unit drawn twice
#' entering twice, and recomputes everything, `reps` times from one
#' stream of the package's generator.
#'
#' \strong{Assumptions.} Parallel trends (unconditional, or given
#' \eqn{X_i} with `adj`) for the comparison chosen; no anticipation
#' before \eqn{g}; for `"dcdh"` also that the effect does not depend on
#' past treatment beyond the current one; with `adj`, overlap
#' (propensities below 1). Clusters independent. The bootstrap intervals
#' are pointwise and normal; with few clusters they are unreliable.
#'
#' @inheritParams didfe
#' @param first The period each row's unit is first treated (constant
#'   within units; `NA`, 0 or `Inf` for never), or `NULL` with `trt`.
#' @param trt The treatment of each row, 0 or 1, or `NULL` with `first`.
#'   For `mthd = "csa"` and `"wool"` it must stay on once on.
#' @param mthd `"csa"`, `"wool"` or `"dcdh"` (default `"csa"`).
#' @param ctrl `"notyet"` or `"never"`: the comparison units of `"csa"`
#'   (default `"notyet"`).
#' @param adj `NULL` (the default: no covariates) or covariates for
#'   `"csa"`: a data frame or list of columns, a numeric matrix or one
#'   vector, one value per row.
#' @param est With `adj`: `"dr"`, `"ipw"` or `"reg"` (default `"dr"`).
#' @param clus `NULL` (resample units) or the cluster of each row, constant
#'   within units.
#' @param reps The bootstrap samples: a whole number from 0 (no standard
#'   errors). Default 499.
#' @param seed The seed of the bootstrap: `NULL` to draw it from R's
#'   generator (so [set.seed()] fixes it), or a whole number from 0.
#' @return An object of class `stgdid`, a list: `att`, the group-time
#'   effects (`cohort`, `period`, `evtm`, `est`, `se`, `lo`, `hi`, `ncoh`
#'   the cohort's size; `NULL` for `"dcdh"`); `overall` (`term`, `est`,
#'   `se`, `lo`, `hi`, and for `"dcdh"` the rows `"effect"` and `"placebo"`
#'   with `n`, the switchers); `dynamic`, by event time (`evtm`, `est`,
#'   `se`, `lo`, `hi`; `NULL` for `"dcdh"`); `mthd`; `ctrl`; `reps`; and
#'   `level`.
#' @section Worked example:
#'   The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
#'   differences, synthetic control and synthetic difference in differences on
#'   the California tobacco panel (sec. 7.2.2 for difference in differences,
#'   with an event-study output for staggered adoption).
#' @references
#'   Callaway, B. and Sant'Anna, P. H. C. (2021). Difference-in-differences
#'   with multiple time periods. *Journal of Econometrics*, 225(2),
#'   200-230. \doi{10.1016/j.jeconom.2020.12.001}
#'
#'   Sant'Anna, P. H. C. and Zhao, J. (2020). Doubly robust
#'   difference-in-differences estimators. *Journal of Econometrics*,
#'   219(1), 101-122. \doi{10.1016/j.jeconom.2020.06.003}
#'
#'   Wooldridge, J. M. (2021). Two-way fixed effects, the two-way Mundlak
#'   regression, and difference-in-differences estimators.
#'   \doi{10.2139/ssrn.3906345}
#'
#'   de Chaisemartin, C. and D'Haultfoeuille, X. (2020). Two-way fixed
#'   effects estimators with heterogeneous treatment effects. *American
#'   Economic Review*, 110(9), 2964-2996. \doi{10.1257/aer.20181169}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [didfe()] for two-way fixed effects with one adoption date,
#'   [polex()] for the simulated panel.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
#' i <- match(d$town, LETTERS)
#' d$first <- c(2019, 2019, 2019, 2019, 2021, 2021, 2021, 2021,
#'              NA, NA, NA, NA)[i]
#' on <- !is.na(d$first) & d$year >= d$first
#' d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * on + sin(seq_len(120))
#' s <- stgdid(d$rate, d$town, d$year, d$first, reps = 99, seed = 1)
#' s$overall
#' s$dynamic
#' # a by-law some towns repeal
#' d$law <- as.integer(on & !(i == 1 & d$year >= 2022))
#' stgdid(d$rate, d$town, d$year, trt = d$law, mthd = "dcdh", reps = 49,
#'        seed = 1)$overall
#' # the simulated panel of polex(): a reform with a known effect of -3
#' p <- polex()
#' stgdid(p$crmrate, p$district, p$month, p$refmonth, reps = 49,
#'        seed = 1)$overall
#' @export
stgdid <- function(y, unit, time, first = NULL, trt = NULL, mthd = "csa",
                   ctrl = "notyet", adj = NULL, est = "dr", clus = NULL,
                   reps = 499, seed = NULL, level = 0.95) {
  .Call(C_clab_r_stgdid, y, unit, time, first, trt, mthd, ctrl, adj, est,
        clus, reps, seed, level)
}

#' @export
print.stgdid <- function(x, ...) {
  cat("stgdid: ", x[["mthd"]],
      if (x[["mthd"]] == "csa") paste0(", against units ", x[["ctrl"]]),
      ", ", x[["reps"]], " bootstrap samples\n", sep = "")
  print(x[["overall"]], row.names = FALSE)
  if (!is.null(x[["dynamic"]])) {
    cat("by event time:\n")
    print(x[["dynamic"]], row.names = FALSE)
  }
  invisible(x)
}
