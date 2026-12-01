#' Cox proportional-hazards regression
#'
#' How the hazard of an event (a first arrest, a reconviction, the end of
#' a placement, the disposition of a case) differs with covariates, with
#' no assumption about the shape of the hazard over time (Cox 1972).
#' `coxphr()` maximises the partial likelihood with Efron's or Breslow's
#' treatment of tied event times, within strata when asked, for durations
#' or for `(start, time]` intervals (left truncation, covariates that
#' change over time), with weights, and returns the coefficients and
#' hazard ratios with their intervals, the likelihood-ratio, score and
#' Wald tests, a variance robust to clustering, the baseline cumulative
#' hazard, absolute risks by given times, Schoenfeld residuals with the
#' test of proportional hazards of Grambsch and Therneau (1994), and
#' Harrell's concordance. With `coef` (and `base`) nothing is estimated:
#' a published model is applied to the data as it stands, which is the
#' external validation of a risk tool such as OxRec (Fazel et al. 2016).
#'
#' @section Setting and notation:
#' Row \eqn{i = 1, \dots, n}{i = 1, ..., n} is under observation on the
#' interval \eqn{(s_i, t_i]}{(s_i, t_i]} (`start`, minus infinity when
#' not given, and `time`), ends in an event when \eqn{\delta_i =
#' 1}{delta_i = 1} (`event`) and is censored otherwise, has the
#' covariate vector \eqn{x_i \in R^p}{x_i in R^p} (the columns of the
#' design made from `x`), the weight \eqn{w_i > 0} (`w`, 1 when not
#' given), the stratum \eqn{h_i} and the cluster \eqn{c_i}. The times,
#' covariates, strata and weights are taken as fixed; the events are
#' random. The model is the hazard
#' \deqn{\lambda(t \mid x_i) = \lambda_{0 h_i}(t) \exp(x_i^\top \beta),}{
#'   lambda(t | x_i) = lambda_0h(t) exp(x_i' beta),}
#' with an unspecified baseline hazard \eqn{\lambda_{0h}}{lambda_0h} in
#' each stratum; the estimand is \eqn{\beta}{beta}, and
#' \eqn{\exp(\beta_k)}{exp(beta_k)} is the ratio of the hazards of two
#' rows of one stratum that differ by one unit in covariate \eqn{k}
#' alone. A factor, text or logical column of `x` enters as indicators
#' of each level but the first (reference) level, named by the column
#' followed by the level.
#'
#' Within a stratum let \eqn{t_{(1)} < t_{(2)} < \dots}{t_(1) < t_(2) <
#' ...} be the distinct event times, \eqn{D_j} the \eqn{d_j} rows with
#' an event at \eqn{t_{(j)}}{t_(j)}, \eqn{R_j = \{i : s_i < t_{(j)} \le
#' t_i\}}{R_j = {i : s_i < t_(j) <= t_i}} the risk set, \eqn{r_i =
#' \exp(x_i^\top \beta)}{r_i = exp(x_i' beta)}, \eqn{\bar w_j = \sum_{i
#' \in D_j} w_i / d_j}{wbar_j = sum_(i in D_j) w_i / d_j}, and for
#' \eqn{q = 0, 1, 2}
#' \deqn{S^{(q)}_j = \sum_{i \in R_j} w_i r_i x_i^{\otimes q}, \qquad
#'   T^{(q)}_j = \sum_{i \in D_j} w_i r_i x_i^{\otimes q},}{S^(q)_j =
#'   sum_(i in R_j) w_i r_i x_i^(q), T^(q)_j = sum_(i in D_j) w_i r_i
#'   x_i^(q),}
#' where \eqn{x^{\otimes 0} = 1}{x^(0) = 1}, \eqn{x^{\otimes 1} =
#' x}{x^(1) = x} and \eqn{x^{\otimes 2} = x x^\top}{x^(2) = x x'}.
#' A tied time is taken in steps \eqn{k = 0, \dots, K_j - 1}{k = 0,
#' ..., K_j - 1}: with Efron's ties \eqn{K_j = d_j}, \eqn{f_{jk} = k /
#' d_j}{f_jk = k / d_j} and step weight \eqn{\omega_j = \bar
#' w_j}{omega_j = wbar_j}; with Breslow's one step, \eqn{K_j = 1},
#' \eqn{f_{j0} = 0}{f_j0 = 0} and \eqn{\omega_j = d_j \bar
#' w_j}{omega_j = d_j wbar_j}. For each step
#' \deqn{\phi_{jk} = S^{(0)}_j - f_{jk} T^{(0)}_j, \quad m_{jk} =
#'   \frac{S^{(1)}_j - f_{jk} T^{(1)}_j}{\phi_{jk}}, \quad V_{jk} =
#'   \frac{S^{(2)}_j - f_{jk} T^{(2)}_j}{\phi_{jk}} - m_{jk}
#'   m_{jk}^\top.}{phi_jk = S^(0)_j - f_jk T^(0)_j, m_jk = (S^(1)_j -
#'   f_jk T^(1)_j) / phi_jk, V_jk = (S^(2)_j - f_jk T^(2)_j) / phi_jk -
#'   m_jk m_jk'.}
#'
#' @section Estimator:
#' \eqn{\hat\beta}{beta^} maximises the log partial likelihood, summed
#' over the strata and their event times,
#' \deqn{\ell(\beta) = \sum_j \Big[\sum_{i \in D_j} w_i x_i^\top \beta -
#'   \omega_j \sum_{k=0}^{K_j - 1} \log \phi_{jk}\Big]}{l(beta) = sum_j
#'   [sum_(i in D_j) w_i x_i' beta - omega_j sum_(k=0)^(K_j - 1)
#'   log(phi_jk)]}
#' (Efron 1977; Breslow 1974, for whose ties the bracket is
#' \eqn{\sum_{i \in D_j} w_i x_i^\top \beta - d_j \bar w_j \log
#' S^{(0)}_j}{sum_(i in D_j) w_i x_i' beta - d_j wbar_j log S^(0)_j}).
#' The two agree when no two events of a stratum share a time. The exact
#' (discrete) partial likelihood for ties is not offered. The score and
#' the observed information are
#' \deqn{U(\beta) = \sum_j \Big[\sum_{i \in D_j} w_i x_i - \omega_j
#'   \sum_k m_{jk}\Big], \qquad I(\beta) = \sum_j \omega_j \sum_k
#'   V_{jk}.}{U(beta) = sum_j [sum_(i in D_j) w_i x_i - omega_j sum_k
#'   m_jk], I(beta) = sum_j omega_j sum_k V_jk.}
#'
#' @section Variance and intervals:
#' `nvar` is \eqn{I(\hat\beta)^{-1}}{I(beta^)^-1}, the model-based
#' variance. With `clus`, `var` is the grouped sandwich of Lin and Wei
#' (1989): with the score residual of row \eqn{i}
#' \deqn{L_i = \delta_i (x_i - \bar m_{j(i)}) - r_i \sum_{j : s_i <
#'   t_{(j)} \le t_i} \sum_k a_{ijk} \frac{\omega_j}{\phi_{jk}} (x_i -
#'   m_{jk}),}{L_i = delta_i (x_i - mbar_j(i)) - r_i sum_(j : s_i <
#'   t_(j) <= t_i) sum_k a_ijk (omega_j / phi_jk) (x_i - m_jk),}
#' where \eqn{j(i)} is the event time of row \eqn{i}, \eqn{\bar
#' m_j}{mbar_j} the mean of the \eqn{m_{jk}}{m_jk} over \eqn{k}, and
#' \eqn{a_{ijk} = 1 - f_{jk}}{a_ijk = 1 - f_jk} for \eqn{i \in D_j}{i
#' in D_j} and 1 otherwise (so that \eqn{\sum_i w_i L_i = U}{sum_i w_i
#' L_i = U}),
#' \deqn{\widehat{\mathrm{var}}(\hat\beta) = \sum_c D_c^\top D_c, \qquad
#'   D_c = \Big(\sum_{i : c_i = c} w_i L_i^\top\Big)
#'   I(\hat\beta)^{-1},}{var(beta^) = sum_c D_c' D_c, D_c = (sum_(i :
#'   c_i = c) w_i L_i') I(beta^)^-1,}
#' with no small-sample factor. Without `clus`, `var` is `nvar`. The
#' standard errors are the square roots of the diagonal of `var`, `z` is
#' \eqn{\hat\beta_k / \mathrm{se}_k}{beta^_k / se_k} with a two-sided
#' normal p-value, and the interval of the hazard ratio is
#' \eqn{\exp(\hat\beta_k \pm z_{(1 + level)/2}\,
#' \mathrm{se}_k)}{exp(beta^_k +/- z se_k)}.
#'
#' Weights. `w` multiplies each row's contribution, as
#' `survival::coxph(weights = )` does. Alone, the weights are taken as
#' frequencies: a row of weight 3 stands for three identical records (a
#' count of placements), and `nvar` is the variance the repeated rows
#' would give (exactly so with Breslow's ties; with Efron's, the ties
#' among the copies of one row are not multiplied). For sampling
#' weights give `clus` as well (the sampled unit, or
#' `seq_along(time)`): the sandwich then treats the weights as sampling
#' weights, as `coxph(robust = TRUE)` does. Give the person as `clus`
#' when one person has several rows.
#'
#' @section Tests:
#' That every coefficient is 0: the likelihood-ratio statistic
#' \eqn{2\{\ell(\hat\beta) - \ell(0)\}}{2 (l(beta^) - l(0))}, the score
#' statistic \eqn{U(0)^\top I(0)^{-1} U(0)}{U(0)' I(0)^-1 U(0)} and the
#' Wald statistic \eqn{\hat\beta^\top \widehat{\mathrm{var}}^{-1}
#' \hat\beta}{beta^' var^-1 beta^}, each referred to the chi-square
#' distribution on \eqn{p} degrees of freedom (asymptotic). Only the
#' Wald test uses `var`; the other two do not allow for clustering or
#' sampling weights.
#'
#' Proportional hazards: with \eqn{\hat S_{KM}}{S_KM} the Kaplan-Meier
#' estimate from all rows (unweighted, strata ignored, risk sets by
#' `(start, time]`), \eqn{g(t) = 1 - \hat S_{KM}(t-)}{g(t) = 1 -
#' S_KM(t-)} less its mean over the events, the Schoenfeld residual of
#' an event \eqn{s_i = x_i - \bar m_{j(i)}}{s_i = x_i - mbar_j(i)}, and
#' \deqn{u = \sum_{i : \delta_i = 1} w_i\, g(t_i)\, s_i, \qquad M =
#'   \begin{pmatrix} \sum g^0 V & \sum g^1 V \\ \sum g^1 V & \sum g^2 V
#'   \end{pmatrix}, \quad \sum g^q V = \sum_j g(t_{(j)})^q\, \omega_j
#'   \sum_k V_{jk},}{u = sum_(i : delta_i = 1) w_i g(t_i) s_i, M = [sum
#'   g^0 V, sum g^1 V; sum g^1 V, sum g^2 V], sum g^q V = sum_j
#'   g(t_(j))^q omega_j sum_k V_jk,}
#' the statistic of coefficient \eqn{k} is \eqn{u_k^2}{u_k^2} times the
#' last diagonal element of the inverse of \eqn{M} restricted to the
#' \eqn{p} coefficients and row \eqn{p + k}, on 1 degree of freedom,
#' and the `GLOBAL` statistic is \eqn{u^\top (M^{-1})_{22}\, u}{u'
#' (M^-1)_22 u} on \eqn{p}, \eqn{(M^{-1})_{22}}{(M^-1)_22} the lower
#' right block: the score test of adding \eqn{x\, g(t)}{x g(t)} to the
#' model (Grambsch and Therneau 1994), asymptotically chi-square. A
#' small p-value says the coefficient changes with time; the residuals
#' in `sch`, smoothed against time, show how.
#'
#' @section Baseline hazard and absolute risk:
#' The baseline cumulative hazard of a stratum, at covariates 0, is
#' Breslow's estimator with the denominators of the likelihood,
#' \deqn{\hat H_{0h}(t) = \sum_{t_{(j)} \le t} \sum_k
#'   \frac{\omega_j}{\phi_{jk}(\hat\beta)},}{H_0h(t) = sum_(t_(j) <= t)
#'   sum_k omega_j / phi_jk(beta^),}
#' which with Breslow's ties is \eqn{\sum_{t_{(j)} \le t} \sum_{i \in
#' D_j} w_i / S^{(0)}_j}{sum_(t_(j) <= t) sum_(i in D_j) w_i / S^(0)_j}.
#' `base` gives it at each event time with `surv`, \eqn{\exp(-\hat
#' H_{0h})}{exp(-H_0h)}. With `at`, `risk` gives the probability of an
#' event by each time of `at` for covariates \eqn{x},
#' \deqn{\hat\pi(t \mid x) = 1 - \exp\{-\hat H_{0h}(t) \exp(x^\top
#'   \hat\beta)\},}{pi(t | x) = 1 - exp(-H_0h(t) exp(x' beta^)),}
#' for the rows of `newx` in every stratum, or without `newx` for the
#' rows of the data in their own strata (\eqn{\hat H_{0h}(t)}{H_0h(t)}
#' is 0 before the first event time and constant after the last). No
#' standard error is given for the curve or the risks. The baseline at
#' covariates 0 can be far from the data (an age of 0); it is the form
#' in which published tools state it.
#'
#' With `coef`, \eqn{\beta}{beta} is taken as given: no iteration, no
#' standard errors, no tests (`test` and `zph` are `NULL`); `loglik`,
#' `conc`, `sch` and `lp` are computed at it, and `base` is Breslow's
#' estimator at it in these data (a recalibrated baseline) unless
#' `base` is given too, in which case the risks use the baseline given.
#' `rskval(risk, time = , event = , at = )` then measures the
#' calibration and discrimination of the published tool at the horizon.
#'
#' @section Concordance:
#' A pair is comparable when one row has an event at \eqn{t} and the
#' other is in the same stratum, under observation at \eqn{t}, and has
#' a later time or the same time without an event. It is concordant
#' when the row with the event has the higher \eqn{x^\top
#' \hat\beta}{x' beta^}, discordant when lower, tied when equal; a pair
#' counts \eqn{w_i w_j}. With the totals `con`, `dis` and `tie`, \eqn{N}
#' their sum and \eqn{c_i, d_i, e_i} the weights of the rows that row
#' \eqn{i} is concordant, discordant and tied with,
#' \deqn{C = \frac{\mathrm{con} + \mathrm{tie} / 2}{N}, \qquad
#'   \mathrm{se}(C) = \frac12 \Big(\sum_i U_i^2\Big)^{1/2}, \quad U_i =
#'   \frac{w_i}{N} \Big\{(c_i - d_i) - \frac{\mathrm{con} -
#'   \mathrm{dis}}{N} (c_i + d_i + e_i)\Big\},}{C = (con + tie / 2) / N,
#'   se(C) = sqrt(sum_i U_i^2) / 2, U_i = w_i ((c_i - d_i) - ((con -
#'   dis) / N) (c_i + d_i + e_i)) / N,}
#' the infinitesimal jackknife of Somers' d (the \eqn{U_i} are summed
#' within clusters first when `clus` is given), in which each row or
#' cluster is one unit whatever its weight (Harrell et al. 1982 for
#' \eqn{C}).
#'
#' @section Algorithm:
#' Newton-Raphson from \eqn{\beta = 0}{beta = 0} on covariates centred
#' at their means (the likelihood does not depend on the centring):
#' \eqn{\beta \leftarrow \beta + I(\beta)^{-1} U(\beta)}{beta <- beta +
#' I(beta)^-1 U(beta)}, the step halved, up to 30 times, while the
#' likelihood is not finite or falls. The iterations end when
#' \eqn{|\ell_{new} - \ell_{old}| \le tol \cdot \max(|\ell_{new}|,
#' 1)}{|l_new - l_old| <= tol max(|l_new|, 1)} (`conv` 1), after `maxit`
#' steps, or when \eqn{I} stops being positive definite (`conv` 0, with
#' a warning). Risk-set sums come from cumulative sums over the rows
#' sorted by time, so one iteration costs of the order of \eqn{(n + E)
#' p^2}{(n + E) p^2} operations after a sort, \eqn{E} the number of
#' tie steps (the events with Efron's ties, the event times with
#' Breslow's). The concordance takes of the order of \eqn{n \log n}{n
#' log n} operations by a binary indexed tree over the ranks of the
#' linear predictor, and of the order of the events times the rows
#' when `start` is given.
#'
#' When a covariate orders the events perfectly the likelihood has no
#' maximum: a coefficient runs to plus or minus infinity while the
#' likelihood converges (monotone likelihood). This is reported, with
#' the terms and `conv` 0, when after convergence the next Newton step
#' of a coefficient still exceeds both `tol` and \eqn{\sqrt{tol}}{
#' sqrt(tol)} times its size, or when the iterations run out with a
#' coefficient beyond 10 standard deviations of its covariate. The
#' coefficient reported is where the iterations stopped; its Wald test
#' and interval mean nothing, the likelihood-ratio test still does.
#'
#' @section Assumptions:
#' The estimates are consistent for \eqn{\beta}{beta} when the hazards
#' are proportional as modelled (the test above), the log hazard is
#' linear in the columns given, and censoring and late entry are
#' unrelated to the event given the covariates and stratum. When
#' hazards are not proportional \eqn{\exp(\hat\beta)}{exp(beta^)} is an
#' average ratio that depends on the censoring pattern. A hazard ratio
#' describes an association in these data given the covariates in the
#' model; recorded events (arrests, convictions) are events of
#' recording. With competing events, censoring the other causes gives
#' cause-specific hazards, and one minus `surv` is then not a
#' probability of the event: see [cmprk()].
#'
#' @section Edge cases:
#' Missing values are refused in every argument. `time` 0 is allowed.
#' No event, a constant column, or a column that is a linear
#' combination of earlier ones (within strata) is refused, naming the
#' column. One event, or separation, gives the monotone-likelihood
#' warning. A stratum without events adds nothing. Text levels are
#' sorted in the C locale; a factor keeps the order of its levels.
#'
#' @section Relation to other software:
#' The fit is that of `survival::coxph(Surv(start, time, event) ~ x +
#' strata(), weights, ties, cluster)`: coefficients, `nvar`
#' (`naive.var`), `var`, the log-likelihoods and the score test. `zph`
#' is `survival::cox.zph(fit, transform = "km", terms = FALSE)`, `conc`
#' is `survival::concordance(fit)`, `sch` is `residuals(fit,
#' "schoenfeld")`, and `base` is `survival::basehaz(fit, centered =
#' FALSE)`. `coxph` stops at a relative change of 1e-9, `coxphr()` at
#' `tol` = 1e-12, so the last digits differ.
#'
#' @param time The time to the event or to the end of observation:
#'   finite numbers from 0, none missing.
#' @param event 1 (or `TRUE`) where the time is an event and 0 (or
#'   `FALSE`) where it is censored; at least one event.
#' @param x The covariates: a data frame or list of columns, a numeric
#'   matrix, or one vector, one row per time. Factor, text and logical
#'   columns enter as indicators of each level but the first (a factor's
#'   levels in their order, text sorted in the C locale).
#' @param strata `NULL` (one stratum) or the stratum of each row: labels.
#'   Each stratum has its own baseline hazard.
#' @param clus `NULL` (no clusters: `var` is `nvar`) or the cluster of
#'   each row: labels, at least two clusters.
#' @param ties `"efron"` (the default) or `"breslow"`.
#' @param start `NULL` (every row at risk from minus infinity), or the
#'   time at which each row comes under observation: numbers below
#'   `time`. The row is at risk on `(start, time]`.
#' @param w `NULL` (weight 1) or the weight of each row: positive numbers,
#'   frequencies without `clus` and sampling weights with it.
#' @param at `NULL` (no absolute risks: `risk` is `NULL`) or the times by
#'   which `risk` gives the absolute risk: finite numbers from 0.
#' @param newx `NULL` (the rows of the data) or the covariates of the
#'   rows `risk` is for, in the form of `x` with the same column names;
#'   a text column needs only the levels it holds.
#' @param coef `NULL` (estimate), or coefficients to apply as given:
#'   finite numbers named by term, as `coef$term` of a fit names them.
#' @param base With `coef`, `NULL` (Breslow's estimator at `coef` in
#'   these data) or the baseline cumulative hazard at
#'   covariates 0 to use for `risk`: a data frame with the columns
#'   `time` and `haz` (and `strata`), as `base` of a fit.
#' @param level The confidence level of the intervals: one number
#'   strictly between 0 and 1. Default `0.95`.
#' @param maxit The most Newton-Raphson iterations: a whole number from
#'   1. Default `30`.
#' @param tol The relative change of the log-likelihood that ends the
#'   iterations: one positive number. Default `1e-12`.
#' @return An object of class `coxphr`, a list: `coef`, one row per
#'   coefficient (`term`, `est`, `se`, `z`, `p`, `hr`, `lo`, `hi`, the
#'   last three the hazard ratio and its interval); `loglik`, a named
#'   vector (`null`, `fit`); `test`, the tests that every coefficient is
#'   0 (`test`: `"lr"`, `"score"`, `"wald"`; `stat`, `df`, `p`); `conc`,
#'   a named vector (`c`, `se`, and the weighted numbers of pairs `con`,
#'   `dis`, `tie`); `zph`, the test of proportional hazards (`term`,
#'   `chisq`, `df`, `p`; the last row `GLOBAL`); `base`, one row per
#'   stratum and event time (`strata`, `time`, `nrisk`, the rows at
#'   risk, `nevent`, `haz`, the cumulative hazard at covariates 0, and
#'   `surv`); `sch`, one row per event in order of stratum and time
#'   (`strata`, `time`, then a column per coefficient); `var` and `nvar`,
#'   the variance matrices (the same without `clus`); `lp`, \eqn{(x_i -
#'   \bar x)^\top \hat\beta}{(x_i - xbar)' beta^} for each row; `means`,
#'   the column means \eqn{\bar x}{xbar}; `risk`, `NULL` without `at`,
#'   otherwise one row per stratum, row and time (`strata`, `row`,
#'   `time`, `lp`, here \eqn{x^\top \hat\beta}{x' beta^}, and `risk`);
#'   `n`, `nevent`, `ncl` (0 without `clus`), `iter`, `conv` (1 when
#'   converged, `NA` with `coef`), `frozen` (`TRUE` with `coef`), `ties`
#'   and `level`.
#' @references
#'   Cox, D. R. (1972). Regression models and life-tables. *Journal of
#'   the Royal Statistical Society, Series B*, 34(2), 187-202.
#'   \doi{10.1111/j.2517-6161.1972.tb00899.x}
#'
#'   Breslow, N. (1974). Covariance analysis of censored survival data.
#'   *Biometrics*, 30(1), 89-99. \doi{10.2307/2529620}
#'
#'   Efron, B. (1977). The efficiency of Cox's likelihood function for
#'   censored data. *Journal of the American Statistical Association*,
#'   72(359), 557-565. \doi{10.1080/01621459.1977.10480613}
#'
#'   Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati,
#'   R. A. (1982). Evaluating the yield of medical tests. *JAMA*,
#'   247(18), 2543-2546. \doi{10.1001/jama.1982.03320430047030}
#'
#'   Lin, D. Y. and Wei, L. J. (1989). The robust inference for the Cox
#'   proportional hazards model. *Journal of the American Statistical
#'   Association*, 84(408), 1074-1078.
#'   \doi{10.1080/01621459.1989.10478874}
#'
#'   Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards
#'   tests and diagnostics based on weighted residuals. *Biometrika*,
#'   81(3), 515-526. \doi{10.1093/biomet/81.3.515}
#'
#'   Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data:
#'   Extending the Cox Model*. Springer, New York.
#'   \doi{10.1007/978-1-4757-3294-8}
#'
#'   Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein,
#'   P., Larsson, H. and Mallett, S. (2016). Prediction of violent
#'   reoffending on release from prison: derivation and external
#'   validation of a scalable tool. *The Lancet Psychiatry*, 3(6),
#'   535-543. \doi{10.1016/S2215-0366(16)00103-6}
#' @seealso [kmrec()] for Kaplan-Meier curves and the log-rank test,
#'   [spcure()] for a split-population model, [cmprk()] for competing
#'   events, [rskval()] to validate predicted risks.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' n <- 200
#' prior <- rbinom(n, 1, 0.4)
#' age <- round(runif(n, 18, 50))
#' tt <- rexp(n, 0.01 * exp(0.7 * prior - 0.03 * (age - 30)))
#' cens <- runif(n, 50, 400)
#' d <- data.frame(prior, age)
#' r <- coxphr(pmin(tt, cens), tt <= cens, d)
#' r
#' r$zph
#' # the risk of an event within 100 and 200 days, 25 years old, a prior
#' coxphr(pmin(tt, cens), tt <= cens, d, at = c(100, 200),
#'        newx = data.frame(prior = 1, age = 25))$risk
#' # a published model applied as it stands: no refit
#' f <- coxphr(pmin(tt, cens), tt <= cens, d,
#'             coef = c(prior = 0.7, age = -0.03), at = 200)
#' f$conc
#' head(f$risk)
#' try(coxphr(c(1, 2, 3), c(0, 0, 0), c(1, 2, 3)))
#' @export
coxphr <- function(
  time,
  event,
  x,
  strata = NULL,
  clus = NULL,
  ties = c("efron", "breslow"),
  start = NULL,
  w = NULL,
  at = NULL,
  newx = NULL,
  coef = NULL,
  base = NULL,
  level = 0.95,
  maxit = 30,
  tol = 1e-12
) {
  fn <- "coxphr"
  ties <- .ckmarg("ties", fn)
  d <- .cxin(time, event, x, strata, clus, start, w, coef, fn)
  level <- .evlev(level, fn)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  if (!is.null(at)) at <- .cknum(at, "at", fn, scalar = FALSE, min = 0)
  nm <- colnames(d[["X"]])
  nx <- if (!is.null(newx)) .cxnew(newx, nm, NULL, "newx", fn)
  base <- .cxbase(base, coef, d, fn)
  s <- .cxset(d, ties == "efron")
  .cxbig(d, s, fn)
  if (is.null(coef)) {
    f <- .cxnr(d, s, maxit, tol)
    .cxwarn(f, nm, fn)
  } else {
    f <- list(f = .cxev(d, s, d[["coef"]]), frozen = TRUE)
  }
  r <- .cxout(d, s, f, level, ties)
  if (!is.null(base)) r[["base"]] <- base
  if (!is.null(at)) r[["risk"]] <- .cxrisk(r, d, at, nx)
  r
}

#' @export
print.coxphr <- function(x, ...) {
  cat(
    "coxphr: ", x[["n"]], " rows, ", x[["nevent"]], " events",
    if (x[["ncl"]] > 0L) paste0(", ", x[["ncl"]], " clusters"),
    "; ", x[["ties"]], " ties",
    if (x[["frozen"]]) "; coefficients as given",
    if (!x[["frozen"]] && x[["conv"]] != 1L) " (not converged)",
    "\n", sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  t <- x[["test"]]
  cat("log-likelihood ", format(x[["loglik"]][["fit"]]), sep = "")
  if (!is.null(t)) {
    cat("; likelihood-ratio chi-square ", format(t[["stat"]][1L]), " on ",
        t[["df"]][1L], " df, p ", format(t[["p"]][1L]), sep = "")
  }
  cat("\nconcordance ", format(x[["conc"]][["c"]]), " (se ",
      format(x[["conc"]][["se"]]), ")", sep = "")
  if (!is.null(x[["zph"]])) {
    cat("; proportional hazards, global p ",
        format(x[["zph"]][["p"]][nrow(x[["zph"]])]), sep = "")
  }
  cat("\n")
  invisible(x)
}

#' One confidence level strictly between 0 and 1.
#' @noRd
.evlev <- function(level, fn) {
  ok <- is.numeric(level) && length(level) == 1L && is.finite(level) &&
    level > 0 && level < 1
  if (!ok) {
    .ckstop(fn, "`level` must be one number strictly between 0 and 1")
  }
  as.numeric(level)
}

#' Numbers, one per row (n of them), none missing.
#' @noRd
.evnum <- function(v, what, n, fn, ...) {
  v <- .cknum(v, what, fn, scalar = FALSE, ...)
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per row, %d", what, n)
  }
  as.numeric(v)
}

#' 0 and 1 (or FALSE and TRUE), one per row, none missing.
#' @noRd
.ev01 <- function(v, what, n, fn) {
  ok <- (is.logical(v) || is.numeric(v)) && is.null(dim(v)) &&
    !anyNA(v) && all(v %in% c(0, 1))
  if (!ok) {
    .ckstop(fn, "`%s` must be 0 or 1 (or FALSE or TRUE), none missing", what)
  }
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per row, %d", what, n)
  }
  as.numeric(v)
}

#' The inverse of a symmetric positive definite matrix, or NULL when it
#' is not positive definite.
#' @noRd
.evinv <- function(a) {
  if (!all(is.finite(a))) {
    return(NULL)
  }
  r <- tryCatch(chol(a), error = function(e) NULL)
  if (is.null(r)) NULL else chol2inv(r)
}

#' The covariates as a numeric design matrix with named columns, no
#' intercept: numbers as they are, factor, text and logical columns as
#' indicators of each level but the first.
#' @noRd
.evx <- function(x, n, fn) {
  x <- .evxdf(x, fn)
  if (!length(x) || nrow(x) != n) {
    .ckstop(fn, "`x` must hold covariates, one row per time (%d)", n)
  }
  nm <- names(x)
  nm[!nzchar(nm)] <- paste0("x", which(!nzchar(nm)))
  if (anyDuplicated(nm)) {
    .ckstop(fn, "`x` has two columns named %s", nm[anyDuplicated(nm)])
  }
  cols <- lapply(seq_along(x), function(j) .evxcol(x[[j]], nm[j], fn))
  m <- do.call(cbind, cols)
  if (is.null(m) || !ncol(m)) {
    .ckstop(fn, "`x` has no column that varies")
  }
  m
}

#' x as a data frame of columns.
#' @noRd
.evxdf <- function(x, fn, what = "x") {
  if (is.matrix(x) && (is.numeric(x) || is.logical(x))) {
    cn <- colnames(x)
    x <- as.data.frame(x)
    names(x) <- if (is.null(cn)) paste0("x", seq_along(x)) else cn
    return(x)
  }
  if (is.data.frame(x)) {
    return(.cktxtdf(x, what, fn))
  }
  if (is.list(x)) {
    ok <- length(x) && all(vapply(x, is.atomic, NA)) &&
      length(unique(lengths(x))) == 1L
    if (!ok) {
      .ckstop(fn, "`%s` must be columns of one length", what)
    }
    if (is.null(names(x))) names(x) <- paste0("x", seq_along(x))
    return(.cktxtdf(as.data.frame(x, stringsAsFactors = FALSE), what, fn))
  }
  if (is.atomic(x) && !is.null(x) && is.null(dim(x))) {
    return(.cktxtdf(data.frame(x = x, stringsAsFactors = FALSE), what, fn))
  }
  .ckstop(fn, "`%s` must be a data frame, a numeric matrix or a vector",
          what)
}

#' The design columns of one covariate.
#' @noRd
.evxcol <- function(v, nm, fn) {
  if (anyNA(v)) {
    .ckstop(fn, "column `%s` of `x` has missing values", nm)
  }
  if (is.numeric(v) && !is.factor(v)) {
    if (!all(is.finite(v))) {
      .ckstop(fn, "column `%s` of `x` must be finite", nm)
    }
    return(matrix(as.numeric(v), ncol = 1L, dimnames = list(NULL, nm)))
  }
  if (!(is.factor(v) || is.character(v) || is.logical(v))) {
    .ckstop(fn, "column `%s` of `x` must be numbers, text, logical or %s",
            nm, "a factor")
  }
  s <- as.character(v)
  lev <- if (is.factor(v)) {
    levels(droplevels(v))
  } else {
    sort(unique(s), method = "radix")
  }
  lev <- lev[-1L]
  if (!length(lev)) {
    return(NULL)
  }
  m <- matrix(0, length(s), length(lev),
              dimnames = list(NULL, paste0(nm, lev)))
  for (k in seq_along(lev)) m[s == lev[k], k] <- 1
  m
}

#' The first column that is constant, or a linear combination of the
#' columns before it, within the groups g (0 when there is none).
#' @noRd
.evdep <- function(X, g) {
  q <- X
  for (j in seq_len(ncol(q))) {
    q[, j] <- X[, j] - stats::ave(X[, j], g)
  }
  for (j in seq_len(ncol(q))) {
    v <- q[, j]
    tot <- sum(v^2)
    for (k in seq_len(j - 1L)) {
      v <- v - sum(v * q[, k]) * q[, k]
    }
    s <- sum(v^2)
    if (s <= 1e-12 * tot) {
      return(j)
    }
    q[, j] <- v / sqrt(s)
  }
  0L
}

#' The arguments of coxphr(), checked.
#' @noRd
.cxin <- function(time, event, x, strata, clus, start, w, coef, fn) {
  t1 <- .cknum(time, "time", fn, scalar = FALSE, min = 0)
  n <- length(t1)
  ev <- .ev01(event, "event", n, fn)
  if (!any(ev == 1)) {
    .ckstop(fn, "`event` has no events: every time is censored")
  }
  if (!is.null(coef)) coef <- .cxcoef(coef, fn)
  X <- if (is.null(coef)) {
    .evx(x, n, fn)
  } else {
    .cxnew(x, names(coef), n, "x", fn)
  }
  t0 <- rep(-Inf, n)
  if (!is.null(start)) {
    t0 <- .evnum(start, "start", n, fn)
    if (any(t0 >= t1)) {
      .ckstop(fn, "`start` must be below `time` in every row")
    }
  }
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  st <- list(code = rep(1L, n), lev = "all")
  if (!is.null(strata)) st <- .eblab(strata, "strata", fn, n)
  cl <- NULL
  if (!is.null(clus)) {
    cl <- .eblab(clus, "clus", fn, n)
    if (length(cl[["lev"]]) < 2L) {
      .ckstop(fn, "`clus` must have at least two clusters")
    }
  }
  j <- if (is.null(coef)) .evdep(X, st[["code"]]) else 0L
  if (j > 0L) {
    .ckstop(fn, paste("column `%s` of `x` is constant%s or a linear",
                      "combination of the columns before it"),
            colnames(X)[j], if (is.null(strata)) "" else " within strata")
  }
  mu <- colMeans(X)
  list(t1 = as.numeric(t1), t0 = t0, ev = ev, X = sweep(X, 2L, mu), mu = mu,
       w = wt, st = st[["code"]], slev = st[["lev"]], cl = cl, n = n,
       trunc = !is.null(start), coef = as.numeric(coef))
}

#' Coefficients given, not estimated: finite numbers named by term.
#' @noRd
.cxcoef <- function(coef, fn) {
  nm <- names(coef)
  ok <- is.numeric(coef) && length(coef) && all(is.finite(coef)) &&
    !is.null(nm) && all(nzchar(nm)) && !anyDuplicated(nm)
  if (!ok) {
    .ckstop(fn, "`coef` must be finite numbers named by distinct terms")
  }
  coef
}

#' The design of the covariates x for the terms given (their names as
#' the fit made them): a numeric column of that name, or the indicator
#' of the level that follows the name of a text, factor or logical
#' column. n: the rows it must have, or NULL.
#' @noRd
.cxnew <- function(x, terms, n, what, fn) {
  x <- .evxdf(x, fn, what)
  if (!is.null(n) && nrow(x) != n) {
    .ckstop(fn, "`%s` must hold covariates, one row per time (%d)", what, n)
  }
  num <- vapply(x, function(v) is.numeric(v) && !is.factor(v), NA)
  m <- matrix(0, nrow(x), length(terms), dimnames = list(NULL, terms))
  for (t in terms) {
    k <- which(names(x) == t & num)
    if (!length(k)) {
      k <- which(!num & startsWith(t, names(x)) & nchar(names(x)) < nchar(t))
    }
    if (!length(k)) {
      .ckstop(fn, "`%s` has no column for the term %s", what, t)
    }
    v <- x[[k[1L]]]
    if (anyNA(v) || (num[k[1L]] && !all(is.finite(v)))) {
      .ckstop(fn, "column `%s` of `%s` must be finite, none missing",
              names(x)[k[1L]], what)
    }
    m[, t] <- if (num[k[1L]]) {
      as.numeric(v)
    } else {
      as.numeric(as.character(v) == substring(t, nchar(names(x)[k[1L]]) + 1L))
    }
  }
  m
}

#' A baseline cumulative hazard given with the coefficients: a data
#' frame of `time` and `haz` (and `strata`), as `base` of a fit.
#' @noRd
.cxbase <- function(base, coef, d, fn) {
  if (is.null(base)) {
    return(NULL)
  }
  if (is.null(coef)) {
    .ckstop(fn, "`base` is read with `coef` only")
  }
  ok <- is.data.frame(base) && nrow(base) > 0L &&
    all(c("time", "haz") %in% names(base)) && is.numeric(base[["time"]]) &&
    is.numeric(base[["haz"]]) && all(is.finite(base[["time"]])) &&
    all(is.finite(base[["haz"]])) && all(base[["haz"]] >= 0)
  if (!ok) {
    .ckstop(fn, paste("`base` must be a data frame with the columns `time`",
                      "and `haz`: finite numbers, `haz` from 0"))
  }
  st <- if (is.null(base[["strata"]])) {
    rep("all", nrow(base))
  } else {
    as.character(base[["strata"]])
  }
  if (anyNA(st) || (!is.null(base[["strata"]]) &&
                      !all(d[["slev"]] %in% st))) {
    .ckstop(fn, "`base` has no rows for a stratum of the data")
  }
  o <- order(st, base[["time"]], method = "radix")
  b <- data.frame(strata = st[o], time = as.numeric(base[["time"]][o]),
                  nrisk = NA_integer_, nevent = NA_integer_,
                  haz = as.numeric(base[["haz"]][o]))
  up <- c(TRUE, b[["strata"]][-1L] != b[["strata"]][-nrow(b)]) |
    c(TRUE, diff(b[["haz"]]) >= 0)
  if (!all(up) || anyDuplicated(b[c("strata", "time")])) {
    .ckstop(fn, "`base` must have distinct times and `haz` not falling")
  }
  b[["surv"]] <- exp(-b[["haz"]])
  b
}

#' The absolute risk by each time of `at`: 1 - exp(-H0(t) exp(x'b)) for
#' the rows of newx (in every stratum of the baseline) or, without
#' newx, for the rows of the data in their own strata.
#' @noRd
.cxrisk <- function(r, d, at, nx) {
  b <- r[["coef"]][["est"]]
  bs <- r[["base"]]
  own <- is.null(nx)
  if (own) nx <- sweep(d[["X"]], 2L, d[["mu"]], "+")
  lp <- drop(nx %*% b)
  one <- function(g, rows) {
    k <- bs[["strata"]] == g
    if (!any(k)) k <- bs[["strata"]] == "all"
    h <- c(0, bs[["haz"]][k])[findInterval(at, bs[["time"]][k]) + 1L]
    data.frame(strata = g, row = rep(rows, each = length(at)), time = at,
               lp = rep(lp[rows], each = length(at)),
               risk = 1 - exp(-h * rep(exp(lp[rows]), each = length(at))))
  }
  lev <- if (own) d[["slev"]] else unique(bs[["strata"]])
  o <- do.call(rbind, lapply(lev, function(g) {
    one(g, if (own) which(d[["slev"]][d[["st"]]] == g) else seq_along(lp))
  }))
  if (own) o <- o[order(o[["row"]]), ]
  row.names(o) <- NULL
  o
}

#' What does not change with the coefficients: the event times of each
#' stratum, where the risk set of each ends in the rows ordered by
#' falling `time` (and by falling `start`), and the steps of the ties.
#' @noRd
.cxset <- function(d, efron) {
  st <- d[["st"]]
  o1 <- order(st, -d[["t1"]])
  o0 <- order(st, -d[["t0"]])
  evr <- which(d[["ev"]] == 1)
  key <- .clkey(st, d[["t1"]])
  ue <- evr[!duplicated(key[evr])]
  ue <- ue[order(st[ue], d[["t1"]][ue])]
  es <- st[ue]
  et <- d[["t1"]][ue]
  J <- length(ue)
  ns <- tabulate(st, length(d[["slev"]]))
  off <- cumsum(c(0L, ns))[es]
  c1 <- c0 <- integer(J)
  for (g in unique(es)) {
    r <- st == g
    k <- es == g
    c1[k] <- sum(r) - findInterval(et[k], sort(d[["t1"]][r]),
                                   left.open = TRUE)
    c0[k] <- sum(r) - findInterval(et[k], sort(d[["t0"]][r]),
                                   left.open = TRUE)
  }
  ej <- match(key, key[ue])
  ej[d[["ev"]] != 1] <- 0L
  dj <- tabulate(ej[evr], J)
  wd <- as.numeric(rowsum(d[["w"]][evr], ej[evr]))
  jj <- if (efron) rep(seq_len(J), dj) else seq_len(J)
  fr <- if (efron) (sequence(dj) - 1) / dj[jj] else numeric(J)
  hw <- if (efron) (wd / dj)[jj] else wd
  p <- ncol(d[["X"]])
  ix <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  list(o1 = o1, o0 = o0, off = off, p1 = off + c1, p0 = off + c0,
       es = es, et = et, J = J, ej = ej, evr = evr, dj = dj, wd = wd,
       jj = jj, fr = fr, hw = hw, pa = ix[, 1L], pb = ix[, 2L],
       nrisk = c1 - c0)
}

#' The sums of the columns of v over the risk set of each event time.
#' @noRd
.cxsum <- function(v, d, s) {
  cs <- rbind(0, apply(v[s[["o1"]], , drop = FALSE], 2L, cumsum))
  r <- cs[s[["p1"]] + 1L, , drop = FALSE] -
    cs[s[["off"]] + 1L, , drop = FALSE]
  if (d[["trunc"]]) {
    cs <- rbind(0, apply(v[s[["o0"]], , drop = FALSE], 2L, cumsum))
    r <- r - (cs[s[["p0"]] + 1L, , drop = FALSE] -
                cs[s[["off"]] + 1L, , drop = FALSE])
  }
  r
}

#' The log partial likelihood at b with its score and information, and
#' the pieces the residuals need: per step of a tied time its event time
#' (jj), the hazard increment (h), the mean of the covariates (m) and the
#' information (iv, one column per pair of covariates).
#' @noRd
.cxev <- function(d, s, b) {
  X <- d[["X"]]
  p <- ncol(X)
  eta <- drop(X %*% b)
  r <- d[["w"]] * exp(eta)
  pa <- s[["pa"]]
  pb <- s[["pb"]]
  v <- cbind(r, r * X, r * X[, pa, drop = FALSE] * X[, pb, drop = FALSE])
  S <- .cxsum(v, d, s)
  e <- s[["evr"]]
  D <- rowsum(v[e, , drop = FALSE], s[["ej"]][e])
  jj <- s[["jj"]]
  A <- S[jj, , drop = FALSE] - s[["fr"]] * D[jj, , drop = FALSE]
  phi <- A[, 1L]
  m <- A[, 1L + seq_len(p), drop = FALSE] / phi
  hw <- s[["hw"]]
  iv <- hw * (A[, -seq_len(p + 1L), drop = FALSE] / phi -
                m[, pa, drop = FALSE] * m[, pb, drop = FALSE])
  I <- matrix(0, p, p)
  I[cbind(pa, pb)] <- colSums(iv)
  I[cbind(pb, pa)] <- I[cbind(pa, pb)]
  ll <- sum(d[["w"]][e] * eta[e]) - sum(hw * log(phi))
  U <- colSums(d[["w"]][e] * X[e, , drop = FALSE]) - colSums(hw * m)
  list(b = b, ll = ll, U = U, I = I, eta = eta, phi = phi, m = m, iv = iv)
}

#' Refuses weights so large that the log partial likelihood at 0 or its
#' information overflows (both are proportional to the weights).
#' @noRd
.cxbig <- function(d, s, fn) {
  f <- .cxev(d, s, numeric(ncol(d[["X"]])))
  if (!is.finite(f[["ll"]]) || !all(is.finite(f[["I"]]))) {
    .ckstop(fn, paste("`w` is too large: the log partial likelihood",
                      "overflows; divide `w` by a constant (the",
                      "coefficients stay the same)"))
  }
}

#' Newton-Raphson from 0 with step halving. conv: 1 converged, 0 the
#' iterations ran out or the information stopped being positive
#' definite; inf: the terms whose coefficient is still moving although
#' the likelihood has converged, whose information has vanished, or
#' that are implausibly large when the iterations ran out.
#' @noRd
.cxnr <- function(d, s, maxit, tol) {
  f <- f0 <- .cxev(d, s, numeric(ncol(d[["X"]])))
  iter <- 0L
  conv <- 0L
  sing <- FALSE
  while (iter < maxit && conv == 0L) {
    v <- .evinv(f[["I"]])
    if (is.null(v)) {
      sing <- TRUE
      break
    }
    iter <- iter + 1L
    g <- .cxstep(d, s, f, drop(v %*% f[["U"]]), tol)
    if (is.null(g)) break
    conv <- g[["conv"]]
    f <- g[["f"]]
  }
  v <- .evinv(f[["I"]])
  if (is.null(v)) {
    sing <- TRUE
    conv <- 0L
    inf <- which(diag(f[["I"]]) <= 1e-8 * diag(f0[["I"]]))
  } else if (conv == 1L) {
    stp <- abs(drop(v %*% f[["U"]]))
    inf <- which(stp > tol & stp > sqrt(tol) * abs(f[["b"]]))
    if (length(inf)) conv <- 0L
  } else {
    # the iterations ran out: a coefficient past 10 standard deviations
    # of its covariate is on its way to infinity
    inf <- which(abs(f[["b"]]) * sqrt(colMeans(d[["X"]]^2)) > 10)
  }
  list(f = f, f0 = f0, v = v, iter = iter, conv = conv, inf = inf,
       sing = sing)
}

#' One step from f along st, halved while the likelihood is not finite
#' or falls; NULL when no halving helps.
#' @noRd
.cxstep <- function(d, s, f, st, tol) {
  for (h in 0:30) {
    g <- .cxev(d, s, f[["b"]] + st)
    if (is.finite(g[["ll"]])) {
      if (abs(g[["ll"]] - f[["ll"]]) <= tol * max(abs(g[["ll"]]), 1)) {
        return(list(f = g, conv = 1L))
      }
      if (g[["ll"]] > f[["ll"]]) {
        return(list(f = g, conv = 0L))
      }
    }
    st <- st / 2
  }
  NULL
}

#' The warning of a fit that did not converge.
#' @noRd
.cxwarn <- function(f, terms, fn) {
  if (f[["conv"]] == 1L) {
    return(invisible())
  }
  if (length(f[["inf"]])) {
    warning(fn, ": the likelihood has no maximum in ",
            toString(terms[f[["inf"]]]), ": the coefficient runs to ",
            "infinity (monotone likelihood); its estimate, standard ",
            "error and Wald test mean nothing (`conv` is 0).",
            call. = FALSE)
  } else if (f[["sing"]]) {
    warning(fn, ": the information matrix is not positive definite; ",
            "the fit is not a maximum (`conv` is 0).", call. = FALSE)
  } else {
    warning(fn, ": no convergence in ", f[["iter"]], " iterations ",
            "(`conv` is 0).", call. = FALSE)
  }
}

#' The first and last event time (as positions in the event times of
#' all strata) inside each row's (start, time].
#' @noRd
.cxrng <- function(d, s) {
  lo <- hi <- integer(d[["n"]])
  base <- 0L
  for (g in unique(s[["es"]])) {
    r <- d[["st"]] == g
    tg <- s[["et"]][s[["es"]] == g]
    hi[r] <- base + findInterval(d[["t1"]][r], tg)
    lo[r] <- base + findInterval(d[["t0"]][r], tg)
    base <- base + length(tg)
  }
  # a row of a stratum with no event keeps lo = hi = 0: no event time
  list(lo = lo, hi = hi)
}

#' The score residuals (one row per row of the data, unweighted) and
#' the Schoenfeld residuals (one row per event), with the pieces by
#' event time: the hazard increments H and the means mb.
#' @noRd
.cxres <- function(d, s, f) {
  X <- d[["X"]]
  jj <- s[["jj"]]
  h <- s[["hw"]] / f[["phi"]]
  hm <- h * f[["m"]]
  H <- as.numeric(rowsum(h, jj))
  M <- rowsum(hm, jj)
  Hd <- as.numeric(rowsum((1 - s[["fr"]]) * h, jj))
  Md <- rowsum((1 - s[["fr"]]) * hm, jj)
  mb <- rowsum(f[["m"]], jj) / as.numeric(table(jj))
  cH <- c(0, cumsum(H))
  cM <- rbind(0, apply(M, 2L, cumsum))
  g <- .cxrng(d, s)
  ah <- cH[g[["hi"]] + 1L] - cH[g[["lo"]] + 1L]
  am <- cM[g[["hi"]] + 1L, , drop = FALSE] -
    cM[g[["lo"]] + 1L, , drop = FALSE]
  e <- s[["evr"]]
  j <- s[["ej"]][e]
  # an event is at risk at its own time with the falling share of the ties
  ah[e] <- ah[e] - H[j] + Hd[j]
  am[e, ] <- am[e, , drop = FALSE] - M[j, , drop = FALSE] +
    Md[j, , drop = FALSE]
  L <- -exp(f[["eta"]]) * (X * ah - am)
  sch <- X[e, , drop = FALSE] - mb[j, , drop = FALSE]
  L[e, ] <- L[e, , drop = FALSE] + sch
  list(L = L, sch = sch, H = H, j = j)
}

#' One minus the Kaplan-Meier estimate of all rows just before each
#' event time of s (strata and weights ignored), centred at its mean
#' over the events.
#' @noRd
.cxkm <- function(d, s) {
  e <- s[["evr"]]
  tm <- sort(unique(d[["t1"]][e]))
  dn <- tabulate(match(d[["t1"]][e], tm), length(tm))
  nr <- d[["n"]] - findInterval(tm, sort(d[["t1"]]), left.open = TRUE) -
    (d[["n"]] - findInterval(tm, sort(d[["t0"]]), left.open = TRUE))
  km <- cumprod(1 - dn / nr)
  g <- (1 - c(1, km))[match(s[["et"]], tm)]
  g - sum(g * s[["dj"]]) / sum(s[["dj"]])
}

#' The test of proportional hazards: the score test of x g(t) added to
#' the model, per coefficient and for all.
#' @noRd
.cxzph <- function(d, s, f, sch, j) {
  p <- ncol(d[["X"]])
  g <- .cxkm(d, s)
  ge <- g[s[["jj"]]]
  sym <- function(v) {
    m <- matrix(0, p, p)
    m[cbind(s[["pa"]], s[["pb"]])] <- v
    m[cbind(s[["pb"]], s[["pa"]])] <- v
    m
  }
  i0 <- sym(colSums(f[["iv"]]))
  i1 <- sym(colSums(ge * f[["iv"]]))
  i2 <- sym(colSums(ge^2 * f[["iv"]]))
  im <- rbind(cbind(i0, i1), cbind(i1, i2))
  u <- colSums(d[["w"]][s[["evr"]]] * g[j] * sch)
  one <- function(k) {
    kk <- c(seq_len(p), p + k)
    v <- .evinv(im[kk, kk, drop = FALSE])
    if (is.null(v)) NA_real_ else sum(u[k] * (v[-seq_len(p), -seq_len(p),
                                               drop = FALSE] %*% u[k]))
  }
  ch <- c(vapply(seq_len(p), one, 0), one(seq_len(p)))
  df <- c(rep(1, p), p)
  data.frame(term = c(colnames(d[["X"]]), "GLOBAL"), chisq = ch, df = df,
             p = stats::pchisq(ch, df, lower.tail = FALSE))
}

#' A binary indexed tree over m positions: add(i, v) adds v at the
#' positions i, sum(i) gives the totals over positions 1 to i.
#' @noRd
.evbit <- function(m) {
  e <- new.env()
  e$tr <- numeric(m)
  add <- function(i, v) {
    while (length(i)) {
      if (anyDuplicated(i)) {
        a <- rowsum(v, i)
        i <- as.integer(rownames(a))
        v <- a[, 1L]
      }
      e$tr[i] <- e$tr[i] + v
      i <- i + bitwAnd(i, -i)
      ok <- i <= m
      i <- i[ok]
      v <- v[ok]
    }
  }
  sum <- function(i) {
    r <- numeric(length(i))
    a <- i > 0L
    while (any(a)) {
      r[a] <- r[a] + e$tr[i[a]]
      i[a] <- i[a] - bitwAnd(i[a], -i[a])
      a <- i > 0L
    }
    r
  }
  list(add = add, sum = sum)
}

#' For each row of one stratum without late entry, the weight of the
#' rows it forms a concordant, a discordant and a tied pair with
#' (columns): a pair is an event and a row with a later time, or with
#' the same time and no event. Two passes over the distinct times with a
#' binary indexed tree over the ranks of eta.
#' @noRd
.cxcon1 <- function(t, e, eta, w) {
  n <- length(t)
  rk <- match(eta, sort(unique(eta)))
  rows <- split(seq_len(n), match(t, sort(unique(t))))
  out <- matrix(0, n, 3L)
  ask <- function(bt, tot, i, up) {
    lt <- bt$sum(rk[i] - 1L)
    le <- bt$sum(rk[i])
    hi <- tot - le
    cbind(if (up) hi else lt, if (up) lt else hi, le - lt)
  }
  # falling time: each event against the rows that outlast it
  bt <- .evbit(max(rk))
  tot <- 0
  for (k in rev(seq_along(rows))) {
    i <- rows[[k]]
    ev <- i[e[i] == 1]
    ce <- i[e[i] != 1]
    if (length(ce)) {
      bt$add(rk[ce], w[ce])
      tot <- tot + sum(w[ce])
    }
    if (length(ev)) {
      out[ev, ] <- out[ev, ] + ask(bt, tot, ev, FALSE)
      bt$add(rk[ev], w[ev])
      tot <- tot + sum(w[ev])
    }
  }
  # rising time: each row against the events before it
  bt <- .evbit(max(rk))
  tot <- 0
  for (k in seq_along(rows)) {
    i <- rows[[k]]
    ev <- i[e[i] == 1]
    ce <- i[e[i] != 1]
    if (length(ev)) {
      if (tot > 0) out[ev, ] <- out[ev, ] + ask(bt, tot, ev, TRUE)
      bt$add(rk[ev], w[ev])
      tot <- tot + sum(w[ev])
    }
    if (length(ce) && tot > 0) {
      out[ce, ] <- out[ce, ] + ask(bt, tot, ce, TRUE)
    }
  }
  out
}

#' The same for rows with late entry, every event against every row.
#' @noRd
.cxcon0 <- function(d, s, eta) {
  # note: O(events x rows) with late entry; the tree of .cxcon1() with
  # removals at entry would serve truncated data of this size
  n <- d[["n"]]
  w <- d[["w"]]
  out <- matrix(0, n, 3L)
  for (i in s[["evr"]]) {
    ti <- d[["t1"]][i]
    ok <- d[["st"]] == d[["st"]][i] & d[["t0"]] < ti &
      (d[["t1"]] > ti | (d[["t1"]] == ti & d[["ev"]] == 0))
    a <- ok & eta < eta[i]
    b <- ok & eta > eta[i]
    e <- ok & eta == eta[i]
    out[i, ] <- out[i, ] + c(sum(w[a]), sum(w[b]), sum(w[e]))
    out[a, 1L] <- out[a, 1L] + w[i]
    out[b, 2L] <- out[b, 2L] + w[i]
    out[e, 3L] <- out[e, 3L] + w[i]
  }
  out
}

#' Harrell's concordance of the linear predictor with its
#' infinitesimal-jackknife standard error (summed within clusters).
#' @noRd
.cxconc <- function(d, s, eta) {
  w <- d[["w"]]
  if (d[["trunc"]]) {
    m <- .cxcon0(d, s, eta)
  } else {
    m <- matrix(0, d[["n"]], 3L)
    for (g in unique(s[["es"]])) {
      i <- which(d[["st"]] == g)
      m[i, ] <- .cxcon1(d[["t1"]][i], d[["ev"]][i], eta[i], w[i])
    }
  }
  con <- sum(w * m[, 1L]) / 2
  dis <- sum(w * m[, 2L]) / 2
  tie <- sum(w * m[, 3L]) / 2
  np <- con + dis + tie
  if (np <= 0) {
    return(c(c = NA_real_, se = NA_real_, con = 0, dis = 0, tie = 0))
  }
  sd <- (con - dis) / np
  u <- w * ((m[, 1L] - m[, 2L]) - sd * rowSums(m)) / np
  if (!is.null(d[["cl"]])) u <- as.numeric(rowsum(u, d[["cl"]][["code"]]))
  c(c = (sd + 1) / 2, se = sqrt(sum(u^2)) / 2, con = con, dis = dis,
    tie = tie)
}

#' The result of coxphr().
#' @noRd
.cxout <- function(d, s, f, level, ties) {
  ft <- f[["f"]]
  frozen <- isTRUE(f[["frozen"]])
  nm <- colnames(d[["X"]])
  p <- length(nm)
  rs <- .cxres(d, s, ft)
  nv <- f[["v"]]
  if (is.null(nv)) nv <- matrix(NA_real_, p, p)
  rv <- nv
  ncl <- 0L
  if (!is.null(d[["cl"]])) {
    ncl <- length(d[["cl"]][["lev"]])
    D <- rowsum(d[["w"]] * rs[["L"]], d[["cl"]][["code"]]) %*% nv
    rv <- crossprod(D)
  }
  dimnames(nv) <- dimnames(rv) <- list(nm, nm)
  b <- ft[["b"]]
  se <- sqrt(diag(rv))
  z <- stats::qnorm(1 - (1 - level) / 2)
  co <- data.frame(term = nm, est = b, se = se, z = b / se,
                   p = 2 * stats::pnorm(-abs(b / se)), hr = exp(b),
                   lo = exp(b - z * se), hi = exp(b + z * se))
  f0 <- if (frozen) .cxev(d, s, numeric(p)) else f[["f0"]]
  te <- if (!frozen) .cxtest(ft, f0, rv, p)
  # the baseline at covariates 0: the fit is on centred covariates
  hz <- as.numeric(unlist(tapply(rs[["H"]], s[["es"]], cumsum))) *
    exp(-sum(d[["mu"]] * b))
  base <- data.frame(strata = d[["slev"]][s[["es"]]], time = s[["et"]],
                     nrisk = s[["nrisk"]], nevent = s[["dj"]], haz = hz,
                     surv = exp(-hz))
  e <- s[["evr"]]
  o <- order(d[["st"]][e], d[["t1"]][e])
  sch <- data.frame(strata = d[["slev"]][d[["st"]][e]][o],
                    time = d[["t1"]][e][o], rs[["sch"]][o, , drop = FALSE],
                    check.names = FALSE)
  structure(
    list(
      coef = co, loglik = c(null = f0[["ll"]], fit = ft[["ll"]]),
      test = te, conc = .cxconc(d, s, ft[["eta"]]),
      zph = if (!frozen) .cxzph(d, s, ft, rs[["sch"]], rs[["j"]]),
      base = base, sch = sch, var = rv, nvar = nv, lp = ft[["eta"]],
      means = d[["mu"]], risk = NULL, n = d[["n"]], nevent = length(e),
      ncl = ncl, iter = if (frozen) 0L else f[["iter"]],
      conv = if (frozen) NA_integer_ else f[["conv"]], frozen = frozen,
      ties = ties, level = level
    ),
    class = "coxphr"
  )
}

#' The likelihood-ratio, score and Wald tests that every coefficient
#' is 0.
#' @noRd
.cxtest <- function(ft, f0, rv, p) {
  b <- ft[["b"]]
  v0 <- .evinv(f0[["I"]])
  vi <- .evinv(rv)
  st <- c(
    2 * (ft[["ll"]] - f0[["ll"]]),
    if (is.null(v0)) NA_real_ else sum(f0[["U"]] * (v0 %*% f0[["U"]])),
    if (is.null(vi)) NA_real_ else sum(b * (vi %*% b))
  )
  data.frame(test = c("lr", "score", "wald"), stat = st, df = rep(p, 3L),
             p = stats::pchisq(st, p, lower.tail = FALSE))
}
