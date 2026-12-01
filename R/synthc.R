#' Synthetic control for one treated unit
#'
#' A weighted average of units never treated that tracks the treated unit
#' before the policy, as its counterfactual after; with the placebo test
#' that runs the same method on every comparison unit.
#'
#' With \eqn{y_{1t}}{y_1t} the treated unit's outcome in period \eqn{t},
#' \eqn{y_{jt}}{y_jt} that of comparison unit \eqn{j = 1, \dots, J}{j = 1,
#' ..., J}, and \eqn{T_0} the periods before adoption, the weights solve
#' \deqn{\hat w = \arg\min_{w} \sum_{t \le T_0} \Big(y_{1t} - \sum_j w_j
#'   y_{jt}\Big)^2 \quad \text{subject to } w_j \ge 0, \ \sum_j w_j = 1.}{w
#'   = argmin sum_(t <= T0) (y_1t - sum_j w_j y_jt)^2 subject to w_j >= 0,
#'   sum_j w_j = 1.}
#' The problem is the nearest point of a convex hull to the origin, solved
#' exactly by Wolfe's (1976) minimum-norm-point algorithm. Without `x` the
#' weights match the outcomes before adoption only. The
#' effect in each period is the gap \eqn{\hat\alpha_t = y_{1t} - \sum_j
#' \hat w_j y_{jt}}{gap_t = y_1t - sum_j w_j y_jt}, and the fit is
#' summarised by the root mean squared gap before and after adoption,
#' \deqn{\mathrm{rmspe}_{pre} = \Big(\frac{1}{T_0} \sum_{t \le T_0}
#'   \hat\alpha_t^2\Big)^{1/2}, \qquad \mathrm{rmspe}_{post} =
#'   \Big(\frac{1}{T_1} \sum_{t > T_0} \hat\alpha_t^2\Big)^{1/2}, \qquad r =
#'   \frac{\mathrm{rmspe}_{post}}{\mathrm{rmspe}_{pre}},}{rmspepre =
#'   sqrt(mean_(t <= T0) gap_t^2), rmspepost = sqrt(mean_(t > T0) gap_t^2),
#'   ratio = rmspepost / rmspepre,}
#' with \eqn{T_1} the periods after. For inference each comparison unit in
#' turn is treated as if it had adopted, with the other \eqn{J - 1} as its
#' donors, giving its ratio \eqn{r_j}; the placebo \eqn{p}-value (Abadie,
#' Diamond and Hainmueller 2010) is
#' \deqn{p = \frac{1 + \#\{j : r_j \ge r\}}{1 + J}.}{p = (1 + #{j : r_j >=
#'   r}) / (1 + J).}
#' A placebo whose weights cannot be solved counts as below the treated
#' unit. The smallest \eqn{p} possible is \eqn{1 / (1 + J)}{1 / (1 + J)}, so
#' with few comparison units the test cannot reject at the usual levels.
#'
#' @details
#' \strong{Notation.} The treated unit \eqn{1}, comparison units \eqn{j =
#' 1, \dots, J}{j = 1, ..., J}, periods \eqn{t}, \eqn{T_0} before and
#' \eqn{T_1} after adoption; \eqn{w} the weights on the simplex.
#'
#' \strong{Algorithm.} Wolfe's minimum-norm-point algorithm on the
#' columns of the matched matrix (one per comparison unit), exact up to
#' rounding; the placebos repeat it with each comparison unit as the
#' treated one and the others as its pool.
#'
#' \strong{Assumptions.} As stated above: the treated unit's untreated
#' path is a convex combination of the comparison units' paths, no
#' spillover to the comparison units, and no anticipation.
#'
#' @section Predictors:
#' With `x`, \eqn{K} columns of predictors (Abadie, Diamond and Hainmueller
#' 2010: the covariates of their \eqn{X_1}, \eqn{X_0}), each unit's
#' predictor \eqn{k} is its mean over its periods before adoption,
#' \eqn{\bar x_{jk}}{xbar_jk}, divided by \eqn{s_k}, the standard deviation
#' of \eqn{\bar x_{\cdot k}}{xbar_.k} over all \eqn{J + 1} units
#' (denominator \eqn{J}), and the weights solve
#' \deqn{\min_{w} \sum_{t \le T_0} \Big(y_{1t} - \sum_j w_j y_{jt}\Big)^2 +
#'   \sum_{k = 1}^{K} \frac{v_k}{s_k^2} \Big(\bar x_{1k} - \sum_j w_j \bar
#'   x_{jk}\Big)^2}{min_w sum_(t <= T0) (y_1t - sum_j w_j y_jt)^2 +
#'   sum_k (v_k / s_k^2) (xbar_1k - sum_j w_j xbar_jk)^2}
#' over the same simplex, by the same algorithm (the \eqn{K} predictors
#' are \eqn{K} more rows of the matched matrix). `v` is the importance of
#' each standardised predictor against one period's outcome, fixed by the
#' user: 1 by default. The data-driven choice of Abadie, Diamond and
#' Hainmueller, \eqn{V} minimising the fit of the outcomes before adoption
#' over the weights it implies, is a nested non-convex problem and is not
#' done; nor are the outcomes dropped from the match, as they are when
#' only a few of their averages enter \eqn{X}. The gaps, `rmspepre` and
#' the placebos (each with the same `x` and `v`) are those of the
#' outcomes alone. A predictor with the same mean in every unit is
#' refused (it cannot be standardised and does not inform the weights).
#'
#' A good fit before adoption is needed for the gap after it to mean
#' anything: read `rmspepre` against the size of the effect. The method
#' assumes the treated unit lies within the range of the comparison units
#' (the weights cannot extrapolate) and that no comparison unit was itself
#' affected by the policy.
#'
#' Errors: an unbalanced panel; no treated unit or more than one; fewer
#' than two comparison units; an adoption period that is not a period of
#' `time` after the first; weights that cannot be solved (degenerate paths).
#'
#' @inheritParams evtst
#' @param time The period of each row: numbers; a balanced panel.
#' @param first The period the treated unit is first treated, on its rows;
#'   `NA`, 0 or `Inf` on the rows of the comparison units. Exactly one
#'   unit is treated, from a period after the first.
#' @param plac `TRUE` to run the placebo test (default `TRUE`).
#' @param x `NULL` (default; the outcomes alone are matched), or
#'   predictors: a numeric matrix (or vector) of finite
#'   numbers with one row per row of `y`; only the rows before adoption
#'   are read.
#' @param v The weight of each standardised predictor: one positive
#'   number, or one per column of `x` (default 1).
#' @return An object of class `synthc`, a list: `weights` (`unit`, `w`);
#'   `path` (`time`, `treated`, `synth`, `gap`); `fit`, one row:
#'   `rmspepre`, `rmspepost`, their `ratio` and the placebo `p` (`NA`
#'   without the placebos); `plac` (`unit`, `ratio`; `NULL` without); and
#'   `unit`, the treated unit.
#' @section Worked example:
#'   The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
#'   differences, synthetic control and synthetic difference in differences on
#'   the California tobacco panel (sec. 7.2.3 for the synthetic control).
#' @references
#'   Abadie, A., Diamond, A. and Hainmueller, J. (2010). Synthetic control
#'   methods for comparative case studies: estimating the effect of
#'   California's tobacco control program. *Journal of the American
#'   Statistical Association*, 105(490), 493-505.
#'   \doi{10.1198/jasa.2009.ap08746}
#'
#'   Wolfe, P. (1976). Finding the nearest point in a polytope.
#'   *Mathematical Programming*, 11(1), 128-149. \doi{10.1007/BF01580381}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [sdidx()] for several treated units adopting together,
#'   [stgdid()] for adoption at different times.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2010:2024, town = LETTERS[1:8])
#' i <- match(d$town, LETTERS)
#' d$first <- ifelse(d$town == "A", 2019, NA)
#' d$rate <- 20 + i + (d$year - 2010) * (0.2 + i / 20) +
#'   sin(seq_len(120)) - 3 * (d$town == "A" & d$year >= 2019)
#' s <- synthc(d$rate, d$town, d$year, d$first)
#' s
#' s$path
#' # with a predictor: a share of young residents, say
#' d$young <- 0.2 + i / 100 + (d$year - 2010) / 1000
#' synthc(d$rate, d$town, d$year, d$first, x = d$young, v = 5)$weights
#' @export
synthc <- function(y, unit, time, first, plac = TRUE, x = NULL, v = 1) {
  r <- .Call(C_clab_r_synthc, y, unit, time, first, plac, x, v)
  # the periods before adoption, for the line plot() draws at the adoption
  if (is.numeric(time) && is.numeric(first) && !all(is.na(first))) {
    attr(r$path, "pre") <- sort(unique(time[time < min(first, na.rm = TRUE)]))
  }
  r
}

#' @export
print.synthc <- function(x, ...) {
  f <- x[["fit"]]
  cat("synthc: unit ", x[["unit"]], ", root mean squared gap ",
      format(f[["rmspepre"]]), " before and ", format(f[["rmspepost"]]),
      " after", if (!is.na(f[["p"]])) paste0("; placebo p ",
                                             format(f[["p"]])),
      "\n", sep = "")
  w <- x[["weights"]]
  print(w[w[["w"]] > 0, ], row.names = FALSE)
  invisible(x)
}

#' Synthetic difference in differences
#'
#' The estimator of Arkhangelsky et al. (2021) for units adopting a policy
#' in one period: comparison units weighted so that their path before
#' adoption parallels the treated units', periods before adoption weighted
#' so that they predict the comparison units' level after, and the
#' difference in differences taken with both weights.
#'
#' With \eqn{N_0} comparison units, \eqn{N_1} treated, \eqn{T_0} periods
#' before adoption and \eqn{T_1} after, \eqn{\bar y_{1t}}{ybar_1t} the
#' treated units' mean in period \eqn{t} and \eqn{y_{jt}}{y_jt} comparison
#' unit \eqn{j}'s outcome, the unit weights solve
#' \deqn{(\hat\omega_0, \hat\omega) = \arg\min \frac{1}{T_0} \sum_{t \le
#'   T_0} \Big(\omega_0 + \sum_j \omega_j y_{jt} - \bar y_{1t}\Big)^2 +
#'   \zeta^2 \|\omega\|^2, \qquad \zeta = (N_1 T_1)^{1/4} \hat\sigma,}{min
#'   (1/T0) sum_(t <= T0) (w0 + sum_j w_j y_jt - ybar_1t)^2 + zeta^2
#'   ||w||^2, zeta = (N1 T1)^(1/4) sigma,}
#' over \eqn{\omega}{w} on the simplex (\eqn{\omega_j \ge 0}{w_j >= 0},
#' \eqn{\sum_j \omega_j = 1}{sum w_j = 1}) with a free intercept
#' \eqn{\omega_0}{w0}, and \eqn{\hat\sigma}{sigma} the standard deviation
#' (on \eqn{N_0 (T_0 - 1) - 1}{N0 (T0 - 1) - 1}) of the comparison units'
#' first differences before adoption. The time weights solve the same
#' problem across comparison units, predicting each unit's mean after
#' adoption \eqn{\bar y_{j,post}}{ybar_j,post} from its periods before:
#' \deqn{\min \frac{1}{N_0} \sum_j \Big(\lambda_0 + \sum_{t \le T_0}
#'   \lambda_t y_{jt} - \bar y_{j,post}\Big)^2 + \zeta_\lambda^2
#'   \|\lambda\|^2, \qquad \zeta_\lambda = 10^{-6} \hat\sigma,}{min (1/N0)
#'   sum_j (l0 + sum_(t <= T0) l_t y_jt - ybar_j,post)^2 + zl^2 ||l||^2, zl
#'   = 1e-6 sigma,}
#' over \eqn{\lambda}{l} on the simplex. The estimate is
#' \deqn{\hat\tau = \Big(\bar y_{1,post} - \sum_t \hat\lambda_t \bar
#'   y_{1t}\Big) - \sum_j \hat\omega_j \Big(\bar y_{j,post} - \sum_t
#'   \hat\lambda_t y_{jt}\Big).}{tau = (ybar_1,post - sum_t l_t ybar_1t) -
#'   sum_j w_j (ybar_j,post - sum_t l_t y_jt).}
#' The weights are the exact solutions of these convex problems (Wolfe's
#' minimum-norm point); the 'synthdid' package runs Frank-Wolfe steps and
#' then sparsifies, so its estimate differs slightly.
#'
#' The standard error is the placebo one when one unit is treated
#' (Arkhangelsky et al. 2021, algorithm 4): a comparison unit drawn at
#' random is treated as if adopting, the rest its comparison, the weights
#' solved again, \eqn{B} = `reps` times, and
#' \eqn{\mathrm{se} = \{(B - 1)/B\}^{1/2} s_B}{se = sqrt((B - 1) / B) s_B},
#' with \eqn{s_B} the standard deviation of the placebo estimates (draws
#' whose weights fail are dropped). Otherwise it is the jackknife over the
#' \eqn{N = N_0 + N_1} units with the weights held (algorithm 3): dropping
#' unit \eqn{i}, renormalising the remaining \eqn{\hat\omega}{w}, gives
#' \eqn{\hat\tau_{(i)}}{tau_(i)}, and \eqn{\mathrm{se}^2 = \frac{N - 1}{N}
#' \sum_i (\hat\tau_{(i)} - \bar\tau)^2}{se^2 = (N - 1) / N sum_i (tau_(i)
#' - mean(tau_(.)))^2}; `NA` when one comparison unit carries all the
#' weight. The interval is \eqn{\hat\tau \pm z_{1 - \alpha/2}
#' \mathrm{se}}{tau +/- z(1 - alpha/2) se}, with \eqn{1 - \alpha}{1 -
#' alpha} the `level`. The placebo standard error
#' assumes the comparison units are exchangeable with the treated one;
#' with few comparison units it is rough.
#'
#' Errors: an unbalanced panel; no treated unit; treated units with
#' different adoption periods; fewer than two comparison units; an
#' adoption period that is not a period of `time` after the first;
#' weights that cannot be solved; `reps` not a whole number from 2;
#' `level` outside 0 to 1.
#'
#' @details
#' \strong{Notation.} As in the displays above: \eqn{N_0}, \eqn{N_1},
#' \eqn{T_0}, \eqn{T_1}, unit weights \eqn{\omega}{w}, time weights
#' \eqn{\lambda}{l}.
#'
#' \strong{Algorithm.} Both weight problems are penalised least squares
#' over a simplex with a free intercept, solved exactly by Wolfe's
#' minimum-norm point as stated above.
#' The placebo replicates use the package's generator from `seed`.
#'
#' \strong{Assumptions.} Arkhangelsky et al. (2021): a latent factor
#' structure for the untreated outcomes, adoption at one period, no
#' spillover; the standard errors are asymptotic, and the placebo one
#' needs exchangeable units.
#'
#' @inheritParams synthc
#' @param first The period each row's unit is first treated, one period for
#'   every treated unit; `NA`, 0 or `Inf` for the comparison units.
#' @param reps The placebo draws: a whole number, at least 2 (default 200).
#' @param seed The seed of the placebo draws: `NULL` to draw it from R's
#'   generator, or a whole number from 0.
#' @inheritParams cbatt
#' @return An object of class `sdidx`, a list: `est` (`est`, `se`, `lo`,
#'   `hi`); `mthd` (`"placebo"` or `"jackknife"`); `unitw` (`unit`, `w`);
#'   `timew` (`time`, `w`); `path` (`time`, `treated`, the treated mean,
#'   and `synth`, the weighted comparison units); `level`.
#' @section Worked example:
#'   The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
#'   differences, synthetic control and synthetic difference in differences on
#'   the California tobacco panel; its synthetic difference-in-differences
#'   estimate (sec. 7.2.4.1) is -15.604, and `sdidx()` gives -15.605 on the same
#'   panel (placebo standard errors from 50 replicates, seed 1).
#' @references
#'   Arkhangelsky, D., Athey, S., Hirshberg, D. A., Imbens, G. W. and
#'   Wager, S. (2021). Synthetic difference-in-differences. *American
#'   Economic Review*, 111(12), 4088-4118. \doi{10.1257/aer.20190159}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [synthc()] for one treated unit with a placebo test,
#'   [stgdid()] for adoption at different times.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2010:2024, town = LETTERS[1:10])
#' i <- match(d$town, LETTERS)
#' d$first <- ifelse(i <= 3, 2019, NA)
#' d$rate <- 20 + i + (d$year - 2010) * (0.2 + i / 20) +
#'   sin(seq_len(150)) - 3 * (i <= 3 & d$year >= 2019)
#' sdidx(d$rate, d$town, d$year, d$first)
#' @export
sdidx <- function(y, unit, time, first, reps = 200, seed = NULL,
                  level = 0.95) {
  .Call(C_clab_r_sdidx, y, unit, time, first, reps, seed, level)
}

#' @export
print.sdidx <- function(x, ...) {
  cat("sdidx: standard error by ", x[["mthd"]], "\n", sep = "")
  print(x[["est"]], row.names = FALSE)
  invisible(x)
}
