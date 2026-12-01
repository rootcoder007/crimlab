#' Validation of a risk score: discrimination, Brier score, calibration
#'
#' How well does a risk score (an actuarial tool's level, a predicted
#' probability of reconviction or of failing to appear) separate the
#' cases that had the outcome from those that did not, and, when it is a
#' probability, do the outcomes happen as often as it says? `rskval()`
#' gives the area under the ROC curve with DeLong's variance, overall and
#' by group, the test that two groups' areas are equal, the paired test
#' of two scores on the same cases, the Brier score with Murphy's
#' decomposition and its reference values, the calibration intercept and
#' slope, calibration in the large, the expected and maximum calibration
#' errors, the Hosmer-Lemeshow statistic, the table behind a calibration
#' plot, the outcome rates in risk bands, and sensitivity, specificity
#' and the predictive values at given cuts with a cost-weighted error.
#' The outcome is given as 0/1, or as a time and an event indicator with
#' a horizon. Report the table at the cut in use as well as the area:
#' discrimination alone does not show the costs of the two kinds of
#' error (Berk 2019, sec. 5.4).
#'
#' @section Setting and notation:
#' Case \eqn{i = 1, \dots, N}{i = 1, ..., N} has the score \eqn{s_i}
#' (higher means more risk), the outcome \eqn{y_i \in \{0, 1\}}{y_i in
#' {0, 1}}, a count \eqn{w_i > 0} (`w`, 1 when not given: the number of
#' identical cases the row stands for) and a group. Sums over cases are
#' weighted by \eqn{w_i} throughout, so every result is that of the rows
#' repeated \eqn{w_i} times; \eqn{m = \sum_i w_i y_i}{m = sum_i w_i y_i}
#' cases have the outcome, \eqn{n = \sum_i w_i (1 - y_i)}{n = sum_i w_i
#' (1 - y_i)} do not, \eqn{N = m + n}. When every score lies in 0 to 1
#' (or `prob = TRUE`) it is read as a probability \eqn{p_i = s_i} of the
#' outcome. Everything is computed for all cases (`grp` `"all"`) and
#' again within each group. The scores are taken as fixed, the outcomes
#' as independent draws.
#'
#' @section Discrimination:
#' The estimand is \eqn{A = P(s_i > s_j) + \frac12 P(s_i = s_j)}{A =
#' P(s_i > s_j) + P(s_i = s_j) / 2} for a random case \eqn{i} with the
#' outcome and \eqn{j} without. Its estimate is the Mann-Whitney
#' statistic (Hanley and McNeil 1982)
#' \deqn{\hat A = \frac{1}{m n} \sum_{i : y_i = 1} \sum_{j : y_j = 0}
#'   w_i w_j\, \psi(s_i, s_j), \qquad \psi(a, b) = \begin{cases} 1 & a >
#'   b \\ \tfrac12 & a = b \\ 0 & a < b. \end{cases}}{A^ = sum_(i : y_i =
#'   1) sum_(j : y_j = 0) w_i w_j psi(s_i, s_j) / (m n), psi(a, b) = 1
#'   if a > b, 1/2 if a = b, 0 if a < b.}
#' With the components
#' \deqn{V_{10,i} = \frac1n \sum_{j : y_j = 0} w_j\, \psi(s_i, s_j),
#'   \qquad V_{01,j} = \frac1m \sum_{i : y_i = 1} w_i\, \psi(s_i,
#'   s_j),}{V10_i = sum_(j : y_j = 0) w_j psi(s_i, s_j) / n, V01_j =
#'   sum_(i : y_i = 1) w_i psi(s_i, s_j) / m,}
#' DeLong, DeLong and Clarke-Pearson (1988) estimate
#' \deqn{\widehat{\mathrm{var}}(\hat A) = \frac{S_{10}}{m} +
#'   \frac{S_{01}}{n}, \quad S_{10} = \frac{\sum_{i : y_i = 1} w_i
#'   (V_{10,i} - \hat A)^2}{m - 1}, \quad S_{01} = \frac{\sum_{j : y_j =
#'   0} w_j (V_{01,j} - \hat A)^2}{n - 1}}{var(A^) = S10 / m + S01 / n,
#'   S10 = sum_(i : y_i = 1) w_i (V10_i - A^)^2 / (m - 1), S01 = sum_(j :
#'   y_j = 0) w_j (V01_j - A^)^2 / (n - 1)}
#' (`NA` unless \eqn{m > 1} and \eqn{n > 1}). The interval is on the
#' logit scale,
#' \deqn{\mathrm{expit}\Big(\mathrm{logit}\,\hat A \pm z_{(1 +
#'   level)/2}\, \frac{\mathrm{se}}{\hat A (1 - \hat A)}\Big),}{
#'   expit(logit(A^) +/- z se / (A^ (1 - A^))),}
#' `NA` when \eqn{\hat A}{A^} is 0 or 1. Two groups \eqn{g, h} are
#' independent samples: `dif` gives \eqn{\hat A_g - \hat A_h}{A^_g -
#' A^_h} with standard error \eqn{(\widehat{\mathrm{var}}_g +
#' \widehat{\mathrm{var}}_h)^{1/2}}{sqrt(var_g + var_h)} and a
#' two-sided normal test of equal areas. For a second score on the same
#' cases (`score2`), `pair` gives \eqn{\hat A_1 - \hat A_2}{A^_1 -
#' A^_2} with the variance above computed from the differences
#' \eqn{V^{(1)}_{10,i} - V^{(2)}_{10,i}}{V10(1)_i - V10(2)_i} and
#' \eqn{V^{(1)}_{01,j} - V^{(2)}_{01,j}}{V01(1)_j - V01(2)_j} centred
#' at the difference of the areas, which is DeLong's \eqn{L S L^\top}{L
#' S L'} for the contrast \eqn{L = (1, -1)}, and the normal test. The
#' sums are taken over the sorted distinct scores with cumulative
#' counts, in order \eqn{N \log N}{N log N} (the midrank identity of
#' Sun and Xu 2014); no matrix of pairs is formed. The area does not
#' depend on the base rate, and it is not a measure of fairness by
#' itself: groups can have equal areas and unequal error rates at any
#' cut.
#'
#' @section Brier score:
#' For probabilities, \eqn{\mathrm{BS} = \frac1N \sum_i w_i (p_i -
#' y_i)^2}{BS = sum_i w_i (p_i - y_i)^2 / N} (Brier 1950). With the
#' cases in bins \eqn{b} of \eqn{n_b} cases, mean score \eqn{\bar
#' p_b}{pbar_b} and outcome rate \eqn{\bar o_b}{obar_b}, and \eqn{\bar
#' o = m / N}{obar = m / N}, Murphy (1973) splits it into
#' \deqn{\mathrm{rel} = \frac1N \sum_b n_b (\bar p_b - \bar o_b)^2,
#'   \quad \mathrm{res} = \frac1N \sum_b n_b (\bar o_b - \bar o)^2,
#'   \quad \mathrm{unc} = \bar o (1 - \bar o),}{rel = sum_b n_b (pbar_b -
#'   obar_b)^2 / N, res = sum_b n_b (obar_b - obar)^2 / N, unc = obar (1
#'   - obar),}
#' and \eqn{\mathrm{BS} = \mathrm{rel} - \mathrm{res} +
#' \mathrm{unc}}{BS = rel - res + unc} exactly when every bin holds one
#' value of the score (at most `bins` distinct values); with more
#' values the bins pool neighbouring scores and the identity holds for
#' the binned score only. Two reference forecasts stand beside it:
#' `unc` is the Brier score of the cohort rate \eqn{\bar o}{obar} given
#' to everyone, and `zero`, equal to \eqn{\bar o}{obar}, that of the
#' forecast 0 for everyone. `scaled` is \eqn{1 - \mathrm{BS} /
#' \mathrm{unc}}{1 - BS / unc}, the share of the uncertainty the score
#' removes (0 for the cohort rate, negative for a worse forecast).
#'
#' @section Calibration:
#' The model \eqn{\mathrm{logit}\, P(y_i = 1) = a + b\,
#' \mathrm{logit}\, p_i}{logit P(y_i = 1) = a + b logit(p_i)} (Cox 1958)
#' has \eqn{a = 0}, \eqn{b = 1} for a calibrated score; \eqn{b < 1}
#' says the scores are too extreme. `int` and `slope` are the
#' maximum-likelihood estimates (Newton-Raphson from 0 until every
#' coefficient moves by less than 1e-10, at most 100 steps), with Wald
#' intervals \eqn{\hat a \pm z\, \mathrm{se}}{a^ +/- z se} from the
#' inverse information \eqn{(X^\top W X)^{-1}}{(X' W X)^-1}, \eqn{W =
#' \mathrm{diag}\{w_i \hat\pi_i (1 - \hat\pi_i)\}}{W = diag(w_i pi_i (1
#' - pi_i))}. `citl`, calibration in the large, is \eqn{\hat a}{a^}
#' with \eqn{b} fixed at 1 (an offset). `oe` is \eqn{\sum_i w_i y_i /
#' \sum_i w_i p_i}{sum_i w_i y_i / sum_i w_i p_i}, observed over
#' expected. The three regressions are `NA` when a score is exactly 0
#' or 1 or the likelihood has no finite maximum (separation: taken as a
#' coefficient past 30 in absolute value, or an information matrix that
#' is not positive definite). On the bins,
#' \deqn{\mathrm{ece} = \frac1N \sum_b n_b |\bar o_b - \bar p_b|, \qquad
#'   \mathrm{mce} = \max_b |\bar o_b - \bar p_b|, \qquad \mathrm{hl} =
#'   \sum_b \frac{(O_b - E_b)^2}{E_b (1 - E_b / n_b)},}{ece = sum_b n_b
#'   |obar_b - pbar_b| / N, mce = max_b |obar_b - pbar_b|, hl = sum_b
#'   (O_b - E_b)^2 / (E_b (1 - E_b / n_b)),}
#' with \eqn{O_b = n_b \bar o_b}{O_b = n_b obar_b} and \eqn{E_b = n_b
#' \bar p_b}{E_b = n_b pbar_b}; with at most `bins` distinct scores
#' `ece` is the mean over cases of the gap between a score and the
#' outcome rate of the cases that share it. The Hosmer-Lemeshow
#' statistic `hl` is referred to the chi-square distribution on the
#' number of bins less 2 degrees of freedom (`hldf`; `hlp` is `NA` below
#' 1); a bin predicted exactly 0 or 1 adds 0 when it is right and
#' infinity when not. That reference distribution was derived for a
#' model fitted to the same cases by deciles of risk; the statistic
#' depends on the bins, has little power in small samples and rejects
#' trivial miscalibration in large ones: read it with the slope and the
#' table, not alone.
#'
#' @section Bins, bands and cuts:
#' With at most `bins` distinct scores every distinct score is a bin
#' (the levels of a tool). Otherwise a case goes to bin \eqn{\lceil
#' \mathrm{bins} \cdot c_i / N - 10^{-9} \rceil}{ceiling(bins c_i / N -
#' 1e-9)}, \eqn{c_i} the number of cases with a score at or below its
#' own, so that the bins hold about equal numbers and equal scores stay
#' together; empty bins are dropped. `tab` gives per bin the cases, the
#' outcomes, the mean score and the outcome rate. With `cuts` \eqn{k_1
#' < \dots < k_K}{k_1 < ... < k_K}, `band` gives the same for the risk
#' bands \eqn{s \le k_1}{s <= k_1}, \eqn{k_1 < s \le k_2}{k_1 < s <=
#' k_2}, ..., \eqn{s > k_K} (low, medium, high). The interval of a rate
#' of \eqn{x} outcomes in \eqn{n} cases is the exact one of Clopper and
#' Pearson (1934),
#' \deqn{\mathrm{lo} = B^{-1}(\alpha / 2;\ x,\ n - x + 1), \qquad
#'   \mathrm{hi} = B^{-1}(1 - \alpha / 2;\ x + 1,\ n - x),}{lo =
#'   qbeta(alpha / 2, x, n - x + 1), hi = qbeta(1 - alpha / 2, x + 1, n
#'   - x),}
#' \eqn{B^{-1}}{qbeta} the quantile of the beta distribution and
#' \eqn{\alpha = 1 - level}{alpha = 1 - level} (0 at \eqn{x = 0}, 1 at
#' \eqn{x = n}).
#'
#' With `cut`, a case is predicted to have the outcome when \eqn{s_i >
#' k} (as in [fair()]). `thr` gives per group and cut the counts
#' \eqn{TP, FP, TN, FN}, the sensitivity \eqn{TP / (TP + FN)}, the
#' specificity \eqn{TN / (TN + FP)}, the positive and negative
#' predictive values \eqn{TP / (TP + FP)} and \eqn{TN / (TN + FN)},
#' each with its exact interval, and the cost-weighted error
#' \deqn{\mathrm{cerr} = \frac{c\, FN + FP}{c\, (TP + FN) + FP + TN},}{
#'   cerr = (c FN + FP) / (c (TP + FN) + FP + TN),}
#' the share of cases misclassified when a missed outcome weighs
#' \eqn{c} = `cost` times a false alarm (Berk 2019); with `cost = 1` it
#' is the error rate. The predictive values depend on the base rate of
#' these cases. The table read both ways for any number of classes,
#' and the choice of a cut for a cost ratio, are the business of
#' \code{cnftab()} and \code{cstcut()}; [fair()] compares the rates
#' between groups.
#'
#' @section Outcome by a time horizon:
#' With `time` \eqn{t_i}, `event` \eqn{\delta_i}{delta_i} and one
#' horizon `at` \eqn{= \tau}{= tau} in place of `y`, the outcome is
#' \eqn{y_i = 1} for an event by the horizon (\eqn{\delta_i = 1}{delta_i
#' = 1}, \eqn{t_i \le \tau}{t_i <= tau}) and \eqn{y_i = 0} for a case
#' still followed at the horizon without one (\eqn{t_i > \tau}{t_i >
#' tau}, or \eqn{t_i = \tau}{t_i = tau} and censored). A case censored
#' before the horizon has no known outcome.
#'
#' `cens = "drop"` leaves those cases out and proceeds as above, as
#' Fazel et al. (2016) did. The cases kept are not a random sample:
#' every early event is kept while early censored cases, most of whom
#' would have had no event, are not, so the outcome rate is too high and
#' the calibration measures are biased towards "predicts too little";
#' the area is affected less. The variances are those of the cases
#' kept.
#'
#' `cens = "ipcw"` (the default) weights each case with a known outcome
#' by the inverse of its probability of not being censored first (Graf
#' et al. 1999; Uno et al. 2007): with the Kaplan-Meier estimate of
#' remaining uncensored just before \eqn{u},
#' \deqn{\hat G(u-) = \prod_{c < u} \Big(1 - \frac{q_c}{r_c}\Big),
#'   \qquad r_c = \sum_i w_i 1\{t_i > c\} + \sum_i w_i 1\{t_i = c,\
#'   \delta_i = 0\},}{G(u-) = prod_(c < u) (1 - q_c / r_c), r_c = sum_i
#'   w_i 1(t_i > c) + sum_i w_i 1(t_i = c, delta_i = 0),}
#' over the distinct censoring times \eqn{c}, \eqn{q_c} the (weighted)
#' number censored at \eqn{c} (events at a time come before censorings
#' at it), the count of case \eqn{i} becomes
#' \deqn{w_i^* = \frac{w_i}{\hat G(t_i-)} \ (y_i = 1), \qquad w_i^* =
#'   \frac{w_i}{\hat G(\tau-)} \ (y_i = 0),}{w*_i = w_i / G(t_i-) for
#'   y_i = 1, w*_i = w_i / G(tau-) for y_i = 0,}
#' and every estimate above is computed with \eqn{w^*}{w*} (the area is
#' then the cumulative/dynamic area at \eqn{\tau}{tau}; the Brier score
#' is that of Graf et al.). \eqn{\hat G}{G} is estimated from all cases
#' together, whatever their group or score. The estimates are
#' consistent when censoring is unrelated to the event time, the score
#' and the group. The formulas for standard errors, intervals and tests
#' above do not hold for estimated weights, so they are returned as
#' `NA` whenever a weight differs from 1 (no case censored before an
#' event or the horizon: then the two methods agree and the variances
#' stand); use `cens = "drop"` or resampling for them. `n`, `n1`, `n0`
#' and the counts of the tables are then sums of \eqn{w^*}{w*}.
#'
#' @section By group:
#' With `grp` every table is computed within each group as well. One
#' use is the check of Kleinberg et al. (2018) on whether strict and
#' lenient decision-makers select on things a score does not see: fit
#' a model on the cases released by the most lenient group of
#' decision-makers, predict for held-out released cases, and give
#' `rskval()` those predictions, their outcomes and the leniency group
#' as `grp`. If stricter groups screened out risk the score misses,
#' their released cases fail less often than predicted, `oe` below 1
#' and `citl` below 0, the more so the stricter the group; equal
#' calibration across the groups says they did not. The comparison is
#' of calibration within released cases only and takes the cases as
#' allotted to decision-makers as good as at random.
#'
#' @section Label choice:
#' A score is validated against the outcome it was built to predict,
#' and that outcome is a choice of label: a recorded rearrest stands for
#' offending, a cost of care for a need. Where the label is recorded
#' more often for one group than the target is (more patrols, more
#' contact), a score can be calibrated for the label in every group and
#' not for the target (Obermeyer et al. 2019; Barocas, Hardt and
#' Narayanan 2023, ch. 2). Two checks follow. (1) Validate the same
#' score against each candidate label in turn, `rskval(p, y = rearrest,
#' grp = g)` and `rskval(p, y = reconviction, grp = g)`, and compare
#' `cal` (`oe`, `citl`) and `tab` by group: calibration that holds by
#' group for one label and not for the other says the groups differ in
#' how the two labels relate. (2) Give a measure that is not 0/1 as
#' `alt`. With the bins \eqn{b} of the score for all cases (those of
#' `tab` for group `"all"`) and \eqn{a_i} the measure, `alt` gives for
#' all cases and for each group \eqn{g} in each bin the count
#' \eqn{n_{gb} = \sum_{i \in g, b} w_i}{n_gb = sum_(i in g, b) w_i},
#' the mean and its standard error
#' \deqn{\bar a_{gb} = \frac{1}{n_{gb}} \sum_{i \in g, b} w_i a_i,
#'   \qquad \mathrm{se}_{gb} = \Big(\frac{\sum_{i \in g, b} w_i (a_i -
#'   \bar a_{gb})^2}{(n_{gb} - 1)\, n_{gb}}\Big)^{1/2}}{abar_gb =
#'   sum_(i in g, b) w_i a_i / n_gb, se_gb = sqrt(sum_(i in g, b) w_i
#'   (a_i - abar_gb)^2 / ((n_gb - 1) n_gb))}
#' (the mean `NA` in an empty cell, the standard error `NA` unless
#' \eqn{n_{gb} > 1}{n_gb > 1}) and the normal interval \eqn{\bar a_{gb}
#' \pm z\, \mathrm{se}_{gb}}{abar_gb +/- z se_gb}. `altdif` gives
#' \eqn{\bar a_{gb} - \bar a_{hb}}{abar_gb - abar_hb} for each pair of
#' groups in each bin, with standard error \eqn{(\mathrm{se}_{gb}^2 +
#' \mathrm{se}_{hb}^2)^{1/2}}{sqrt(se_gb^2 + se_hb^2)} and a two-sided
#' normal test (independent groups; one test per bin, no correction for
#' their number). A higher mean of the other measure in one group at the
#' same score is the pattern Obermeyer et al. found: at equal risk
#' scores one group was sicker. The comparison holds the score fixed,
#' not the cases: it does not say why the measures differ, and a measure
#' recorded with the same bias as the label repeats it. With weights
#' from a horizon (`cens = "ipcw"`) the standard errors are `NA` as
#' above.
#'
#' @section Assumptions and limits:
#' The cases are independent; `w` are counts, not sampling weights, and
#' no survey design enters any variance. DeLong's variance is
#' asymptotic. Calibration of a score on the cases it was fitted to is
#' optimistic. The measures describe the score on these cases; they say
#' nothing about any one person scored. Not offered: time-dependent
#' areas over a range of horizons, decision curves, smoothed
#' calibration curves.
#'
#' @section Edge cases:
#' Missing values are refused. `y` must hold both outcomes overall; a
#' group with one outcome only gets `NA` for the measures that need
#' both. Equal scores count one half in the area; all scores equal
#' gives 0.5. Groups are ordered by their labels sorted in the C
#' locale. A score that is not a probability (a level 1 to K) gets the
#' area, `tab`, `band` and `thr`; `brier` and `cal` are `NULL`.
#'
#' @section Relation to other software:
#' `auc`, its variance and the tests are those of `pROC::auc()`,
#' `pROC::var(method = "delong")` and `pROC::roc.test(method =
#' "delong")`, paired and unpaired (pROC's default interval is
#' symmetric, not on the logit scale). `int`, `slope` and `citl` are
#' `stats::glm(y ~ qlogis(p), binomial)` and `glm(y ~ offset(qlogis(p)),
#' binomial)`. The intervals of rates are `stats::binom.test()`'s.
#'
#' @param score The score of each case: finite numbers, none missing;
#'   higher means more risk.
#' @param y The outcome of each case: 0 or 1 (or `FALSE` or `TRUE`),
#'   both present; `NULL` when `time`, `event` and `at` give it.
#' @param grp `NULL` or the group of each case: labels.
#' @param w `NULL` or the number of cases each row stands for: positive
#'   numbers.
#' @param score2 `NULL` or a second score of the same cases, compared
#'   with `score` by the paired test.
#' @param bins The number of bins: one whole number from 2 (default 10).
#' @param cut `NULL` or the cuts at which to classify: finite numbers.
#' @param cuts `NULL` or the limits between risk bands: increasing
#'   finite numbers.
#' @param cost The cost of a missed outcome relative to a false alarm:
#'   one positive number (default 1).
#' @param time,event,at `NULL`, or the time of each case (finite
#'   numbers from 0), whether it ended in the event (1 or `TRUE`) or was
#'   censored (0 or `FALSE`), and the horizon (one positive number): the
#'   outcome is the event by `at`.
#' @param cens With a horizon, `"ipcw"` (the default) to weight for the
#'   cases censored before it, or `"drop"` to leave them out.
#' @param prob `NULL` (the score is taken as a probability when every
#'   value lies in 0 to 1), or `TRUE` or `FALSE` to say whether it is
#'   one. The Brier score and the calibration measures are computed for
#'   probabilities only.
#' @param alt `NULL` or another measure of the same cases (a count or
#'   any number, such as later contacts, days in custody, a need):
#'   finite numbers, one per case. Its mean is given by bin of the score
#'   and group (`alt`, `altdif`): the label-choice audit below.
#' @inheritParams coxphr
#' @return An object of class `rskval`, a list of data frames with the
#'   group in `grp` (`"all"` for all cases, then one row per group):
#'   `auc` (`grp`, `n`, `n1`, `n0`, the cases with and without the
#'   outcome, `auc`, `se`, `lo`, `hi`); `dif`, `NULL` without `grp`,
#'   otherwise one row per pair of groups (`g1`, `g2`, `dif`, the first
#'   area less the second, `se`, `z`, `p`); `pair`, `NULL` without
#'   `score2`, otherwise (`grp`, `auc1`, `auc2`, `dif`, `se`, `z`, `p`);
#'   `brier` (`grp`, `brier`, `rel`, `res`, `unc`, `zero`, `scaled`) and
#'   `cal` (`grp`, `int`, `intlo`, `inthi`, `slope`, `slopelo`,
#'   `slopehi`, `citl`, `citllo`, `citlhi`, `oe`, `ece`, `mce`, `hl`,
#'   `hldf`, `hlp`), both `NULL` when the score is not a probability;
#'   `tab`, one row per group and bin (`grp`, `bin`, `n`, `events`,
#'   `pred`, the mean score, `obs`, the outcome rate, `lo`, `hi`);
#'   `thr`, `NULL` without `cut`, otherwise one row per group and cut
#'   (`grp`, `cut`, `tp`, `fp`, `tn`, `fn`, then `sens`, `spec`, `ppv`
#'   and `npv` each followed by its interval, as `senslo`, `senshi`, and
#'   `cerr`); `band`, `NULL` without `cuts`, otherwise one row per group
#'   and band (`grp`, `band`, `n`, `events`, `pred`, `obs`, `lo`, `hi`);
#'   `alt`, `NULL` without `alt`, otherwise one row per group and bin
#'   of `tab` for all cases (`grp`, `bin`, `n`, `mean`, `se`, `lo`,
#'   `hi`); `altdif`, `NULL` without `alt` or `grp`, otherwise one row
#'   per pair of groups and bin (`bin`, `g1`, `g2`, `dif`, the first
#'   mean less the second, `se`, `z`, `p`); and `n`, `prob`, `bins`,
#'   `cost`, `at`, `cens` (both `NULL` without
#'   a horizon) and `level`. A measure that cannot be computed in a
#'   group is `NA`.
#' @references
#'   Hanley, J. A. and McNeil, B. J. (1982). The meaning and use of the
#'   area under a receiver operating characteristic (ROC) curve.
#'   *Radiology*, 143(1), 29-36. \doi{10.1148/radiology.143.1.7063747}
#'
#'   DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988).
#'   Comparing the areas under two or more correlated receiver operating
#'   characteristic curves: a nonparametric approach. *Biometrics*,
#'   44(3), 837-845. \doi{10.2307/2531595}
#'
#'   Sun, X. and Xu, W. (2014). Fast implementation of DeLong's algorithm
#'   for comparing the areas under correlated receiver operating
#'   characteristic curves. *IEEE Signal Processing Letters*, 21(11),
#'   1389-1393. \doi{10.1109/LSP.2014.2337313}
#'
#'   Brier, G. W. (1950). Verification of forecasts expressed in terms of
#'   probability. *Monthly Weather Review*, 78(1), 1-3.
#'   \doi{10.1175/1520-0493(1950)078<0001:VOFEIT>2.0.CO;2}
#'
#'   Murphy, A. H. (1973). A new vector partition of the probability
#'   score. *Journal of Applied Meteorology*, 12(4), 595-600.
#'   \doi{10.1175/1520-0450(1973)012<0595:ANVPOT>2.0.CO;2}
#'
#'   Cox, D. R. (1958). Two further applications of a model for binary
#'   regression. *Biometrika*, 45(3-4), 562-565.
#'   \doi{10.1093/biomet/45.3-4.562}
#'
#'   Hosmer, D. W. and Lemeshow, S. (1980). Goodness of fit tests for the
#'   multiple logistic regression model. *Communications in Statistics -
#'   Theory and Methods*, 9(10), 1043-1069.
#'   \doi{10.1080/03610928008827941}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Graf, E., Schmoor, C., Sauerbrei, W. and Schumacher, M. (1999).
#'   Assessment and comparison of prognostic classification schemes for
#'   survival data. *Statistics in Medicine*, 18(17-18), 2529-2545.
#'   \doi{10.1002/(sici)1097-0258(19990915/30)18:17/18<2529::aid-sim274>3.0.co;2-5}
#'
#'   Obermeyer, Z., Powers, B., Vogeli, C. and Mullainathan, S. (2019).
#'   Dissecting racial bias in an algorithm used to manage the health of
#'   populations. *Science*, 366(6464), 447-453.
#'   \doi{10.1126/science.aax2342}
#'
#'   Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and
#'   Machine Learning: Limitations and Opportunities*. MIT Press,
#'   Cambridge, MA.
#'
#'   Uno, H., Cai, T., Tian, L. and Wei, L. J. (2007). Evaluating
#'   prediction rules for t-year survivors with censored regression
#'   models. *Journal of the American Statistical Association*,
#'   102(478), 527-537. \doi{10.1198/016214507000000149}
#'
#'   Steyerberg, E. W., Vickers, A. J., Cook, N. R., Gerds, T., Gonen,
#'   M., Obuchowski, N., Pencina, M. J. and Kattan, M. W. (2010).
#'   Assessing the performance of prediction models: a framework for
#'   traditional and novel measures. *Epidemiology*, 21(1), 128-138.
#'   \doi{10.1097/EDE.0b013e3181c30fb2}
#'
#'   Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein,
#'   P., Larsson, H. and Mallett, S. (2016). Prediction of violent
#'   reoffending on release from prison: derivation and external
#'   validation of a scalable tool. *The Lancet Psychiatry*, 3(6),
#'   535-543. \doi{10.1016/S2215-0366(16)00103-6}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#' @seealso [fair()] and [fairdf()] for error rates at one cut by group,
#'   [coxphr()] for the risks of a Cox model by a horizon, [lnroc()] for
#'   lineup ROC curves.
#' @examples
#' set.seed(3)
#' n <- 500
#' g <- sample(c("a", "b"), n, TRUE)
#' lp <- rnorm(n, -0.5)
#' y <- rbinom(n, 1, plogis(lp))
#' p <- plogis(1.4 * lp + 0.2) # too extreme, and too high
#' r <- rskval(p, y, grp = g, cut = 0.5, cuts = c(0.2, 0.5))
#' r
#' r$cal[1, c("int", "slope", "citl", "oe")]
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' # a tool with four levels, given as a table of counts
#' lv <- rskval(c(1, 2, 3, 4, 1, 2, 3, 4), rep(0:1, each = 4),
#'              w = c(120, 90, 60, 20, 10, 25, 40, 35), cut = 2:3,
#'              cost = 5)
#' lv$tab
#' lv$thr[c("cut", "sens", "spec", "ppv", "npv", "cerr")]
#' # the outcome by day 365 from follow-up times
#' tt <- rexp(n, 0.002 * exp(lp))
#' cc <- runif(n, 100, 900)
#' rskval(1 - exp(-0.002 * 365 * exp(lp)), time = pmin(tt, cc),
#'        event = tt <= cc, at = 365)$cal[c("oe", "slope")]
#' # label choice: the same score against rearrest and against
#' # reconviction, and a count of later contacts by score bin and group
#' grp <- sample(c("a", "b"), n, TRUE)
#' off <- rbinom(n, 1, plogis(lp))
#' rearr <- pmax(off, rbinom(n, 1, ifelse(grp == "b", 0.25, 0.05)))
#' conv <- off * rbinom(n, 1, 0.8)
#' cont <- rpois(n, exp(0.5 + lp + 0.6 * (grp == "b")))
#' ph <- plogis(lp)
#' rskval(ph, rearr, grp = grp)$cal[c("grp", "oe", "citl")]
#' rskval(ph, conv, grp = grp)$cal[c("grp", "oe", "citl")]
#' rskval(ph, off, grp = grp, bins = 4, alt = cont)$altdif
#' # calibration by leniency group: the strict judges also see `u`
#' m <- 3000
#' len <- sample(c("lenient", "middle", "strict"), m, TRUE)
#' x <- rnorm(m)
#' u <- rnorm(m)
#' fail <- rbinom(m, 1, plogis(-1 + x + u))
#' out <- ifelse(len == "strict", x + u, x) <
#'   c(lenient = 1.5, middle = 0.7, strict = 0.7)[len]
#' fit <- glm(fail ~ x, binomial, subset = out & len == "lenient")
#' ph <- predict(fit, data.frame(x), type = "response")
#' rskval(ph[out], fail[out], grp = len[out])$cal[c("grp", "oe", "citl")]
#' try(rskval(c(0.1, 0.2), c(1, 1)))
#' @export
rskval <- function(
  score,
  y = NULL,
  grp = NULL,
  w = NULL,
  score2 = NULL,
  bins = 10,
  cut = NULL,
  cuts = NULL,
  cost = 1,
  time = NULL,
  event = NULL,
  at = NULL,
  cens = c("ipcw", "drop"),
  prob = NULL,
  alt = NULL,
  level = 0.95
) {
  fn <- "rskval"
  cens <- .ckmarg("cens", fn)
  hz <- .rvhor(y, time, event, at, w, cens, fn)
  d <- .rvin(score, y, grp, w, score2, prob, hz, alt, fn)
  bins <- .cknum(bins, "bins", fn, min = 2, whole = TRUE)
  if (!is.null(cut)) cut <- .cknum(cut, "cut", fn, scalar = FALSE)
  if (!is.null(cuts)) {
    cuts <- .cknum(cuts, "cuts", fn, scalar = FALSE)
    if (is.unsorted(cuts, strictly = TRUE)) {
      .ckstop(fn, "`cuts` must be increasing")
    }
  }
  cost <- .cknum(cost, "cost", fn, positive = TRUE)
  d[c("cut", "cuts", "cost")] <- list(cut, cuts, cost)
  level <- .evlev(level, fn)
  z <- stats::qnorm(1 - (1 - level) / 2)
  lab <- c("all", d[["glev"]])
  parts <- lapply(seq_along(lab), function(k) {
    i <- if (k == 1L) rep(TRUE, length(d[["s"]])) else d[["g"]] == k - 1L
    .rvone(d, i, lab[k], bins, z, level)
  })
  bind <- function(nm) {
    r <- do.call(rbind, lapply(parts, `[[`, nm))
    if (!is.null(r)) row.names(r) <- NULL
    r
  }
  auc <- bind("auc")
  r <- list(
    auc = auc[setdiff(names(auc), "var")],
    dif = if (length(lab) > 1L) .rvdif(auc[-1L, ]),
    pair = bind("pair"), brier = bind("brier"), cal = bind("cal"),
    tab = bind("tab"), thr = bind("thr"), band = bind("band"),
    alt = if (!is.null(d[["alt"]])) .rvalt(d, bins, z),
    altdif = if (!is.null(d[["alt"]]) && length(lab) > 2L) {
      .rvaltd(d, bins, z)
    },
    n = sum(d[["w"]]), prob = d[["prob"]], bins = bins, cost = cost,
    at = at, cens = if (!is.null(at)) cens, level = level
  )
  if (d[["noci"]]) r <- .rvnoci(r)
  structure(r, class = "rskval")
}

#' @rdname rskval
#' @param x A result of [rskval()].
#' @param ... Not used by `print()`; passed to [graphics::plot()] by
#'   `plot()`.
#' @export
print.rskval <- function(x, ...) {
  cat("rskval: ", format(x[["n"]]), " cases",
      if (!is.null(x[["at"]])) {
        paste0(", outcome by time ", format(x[["at"]]), " (", x[["cens"]],
               ")")
      },
      "; area under the ROC curve (", format(100 * x[["level"]]),
      "% intervals)\n", sep = "")
  print(x[["auc"]], row.names = FALSE)
  if (!is.null(x[["dif"]])) {
    cat("difference of areas between groups:\n")
    print(x[["dif"]], row.names = FALSE)
  }
  if (!is.null(x[["pair"]])) {
    cat("score against score2, paired:\n")
    print(x[["pair"]], row.names = FALSE)
  }
  if (!is.null(x[["thr"]])) {
    cat("at the cuts (cost of a missed outcome ", format(x[["cost"]]),
        "):\n", sep = "")
    print(x[["thr"]], row.names = FALSE)
  }
  if (!is.null(x[["band"]])) {
    cat("risk bands:\n")
    print(x[["band"]], row.names = FALSE)
  }
  if (!is.null(x[["brier"]])) {
    cat("Brier score:\n")
    print(x[["brier"]], row.names = FALSE)
    cat("calibration:\n")
    print(x[["cal"]][c("grp", "int", "slope", "citl", "oe", "ece", "hlp")],
          row.names = FALSE)
  }
  invisible(x)
}

#' @rdname rskval
#' @param main `NULL` (a default title) or one string.
#' @param col `NULL` (the palette) or colours, one per group drawn.
#' @param pal `NULL` (the session palette, see [plotopt()]) or a palette
#'   name for [blpal()].
#' @details `print()` gives the areas under the curve, their differences,
#'   the risk bands, the Brier score and the calibration. `plot()` draws
#'   the observed rate in each bin of the score against its mean
#'   prediction, with its interval, one line per group (the groups only
#'   when there are several), the diagonal for probabilities; it returns
#'   the rows drawn invisibly.
#' @export
plot.rskval <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "rskval", "tab")
  fn <- "rskval"
  d <- x[["tab"]]
  gs <- unique(d[["grp"]])
  if (length(gs) > 1L) gs <- gs[-1L]
  d <- d[d[["grp"]] %in% gs, ]
  cl <- .pcols(length(gs), col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  yl <- c(0, max(d[["hi"]], if (x[["prob"]]) 1 else 0))
  graphics::plot(
    range(d[["pred"]], if (x[["prob"]]) c(0, 1)), yl, type = "n",
    xlab = if (x[["prob"]]) "Predicted probability" else "Score",
    ylab = "Observed rate", ...
  )
  graphics::title(main = .pmain(main, "Observed rate by score", fn),
                  font.main = 2, cex.main = 1.05)
  if (x[["prob"]]) graphics::abline(0, 1, lty = 2, col = "grey50")
  for (k in seq_along(gs)) {
    s <- d[d[["grp"]] == gs[k], ]
    graphics::segments(s[["pred"]], s[["lo"]], s[["pred"]], s[["hi"]],
                       col = cl[k])
    graphics::lines(s[["pred"]], s[["obs"]], type = "b", pch = 19,
                    col = cl[k], lwd = 2)
  }
  if (length(gs) > 1L) {
    graphics::legend("topleft", legend = gs, col = cl, lwd = 2, bty = "n")
  }
  invisible(d)
}

#' The arguments of rskval(), checked.
#' @noRd
.rvin <- function(score, y, grp, w, score2, prob, hz, alt, fn) {
  s <- .cknum(score, "score", fn, scalar = FALSE)
  n <- length(s)
  if (is.null(hz)) {
    yy <- .ev01(y, "y", n, fn)
    hz <- list(y = yy, keep = rep(TRUE, n), hw = rep(1, n), noci = FALSE)
  } else if (length(hz[["y"]]) != n) {
    .ckstop(fn, "`time` must have one value per row, %d", n)
  }
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  s2 <- if (!is.null(score2)) .evnum(score2, "score2", n, fn)
  al <- if (!is.null(alt)) .evnum(alt, "alt", n, fn)
  gr <- list(code = rep(1L, n), lev = character())
  if (!is.null(grp)) gr <- .eblab(grp, "grp", fn, n)
  in01 <- all(s >= 0 & s <= 1)
  if (is.null(prob)) {
    prob <- in01
  } else if (.ckflag(prob, "prob", fn) && !in01) {
    .ckstop(fn, "`score` must lie in 0 to 1 to be a probability (`prob`)")
  }
  k <- hz[["keep"]]
  yy <- hz[["y"]][k]
  if (all(yy == 1) || all(yy == 0)) {
    .ckstop(fn, "`y` must hold both outcomes, 0 and 1")
  }
  list(s = as.numeric(s)[k], y = yy, w = (wt * hz[["hw"]])[k], s2 = s2[k],
       alt = al[k],
       g = gr[["code"]][k], glev = gr[["lev"]], prob = prob,
       noci = hz[["noci"]])
}

#' The outcome by the horizon `at` from times and events: 1 for an
#' event by `at`, 0 for a row still followed at `at` without one; a
#' row censored before `at` is left out (keep). hw: the inverse of the
#' probability of being uncensored, 1 with cens = "drop"; noci: some
#' weight is not 1, so the variances do not apply. NULL without a
#' horizon.
#' @noRd
.rvhor <- function(y, time, event, at, w, cens, fn) {
  if (is.null(time) && is.null(event) && is.null(at)) {
    return(NULL)
  }
  if (!is.null(y) || is.null(time) || is.null(event) || is.null(at)) {
    .ckstop(fn, "give `y`, or `time`, `event` and `at` without `y`")
  }
  t <- .cknum(time, "time", fn, scalar = FALSE, min = 0)
  n <- length(t)
  e <- .ev01(event, "event", n, fn)
  at <- .cknum(at, "at", fn, positive = TRUE)
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  y1 <- e == 1 & t <= at
  y0 <- t > at | (t == at & e == 0)
  hw <- rep(1, n)
  if (cens == "ipcw") {
    # the Kaplan-Meier estimate of staying uncensored, events before
    # censorings at one time; G(u-) is its value just before u
    cs <- sort(unique(t[e == 0]))
    m <- .evtab(match(t[e == 0], cs), wt[e == 0], length(cs))
    o <- order(t)
    lt <- c(0, cumsum(wt[o]))[findInterval(cs, t[o], left.open = TRUE) + 1L]
    ie <- e == 1 & t %in% cs
    # at risk of censoring at c: later times, and the censored at c
    nr <- sum(wt) - lt - .evtab(match(t[ie], cs), wt[ie], length(cs))
    g <- c(1, cumprod(1 - m / nr))
    gm <- function(u) g[findInterval(u, cs, left.open = TRUE) + 1L]
    hw <- ifelse(y1, 1 / gm(t), 1 / gm(at))
  }
  keep <- y1 | y0
  list(y = as.numeric(y1), keep = keep, hw = hw,
       noci = any(hw[keep] != 1))
}

#' Without the variances: the results under inverse-probability
#' weights keep their estimates only.
#' @noRd
.rvnoci <- function(r) {
  blank <- list(auc = c("se", "lo", "hi"), dif = c("se", "z", "p"),
                pair = c("se", "z", "p"),
                cal = c("intlo", "inthi", "slopelo", "slopehi", "citllo",
                        "citlhi", "hl", "hldf", "hlp"),
                tab = c("lo", "hi"), band = c("lo", "hi"),
                alt = c("se", "lo", "hi"), altdif = c("se", "z", "p"),
                thr = c("senslo", "senshi", "speclo", "spechi", "ppvlo",
                        "ppvhi", "npvlo", "npvhi"))
  for (k in names(blank)) {
    if (!is.null(r[[k]])) r[[k]][blank[[k]]] <- NA_real_
  }
  r
}

#' The mean of psi over the other outcome for each row: V10 for a row
#' with the outcome, V01 for one without, with the area and the weights
#' of the two outcomes.
#' @noRd
.rvpsi <- function(s, y, w) {
  u <- sort(unique(s))
  j <- match(s, u)
  a <- .evtab(j, w * y, length(u))
  b <- .evtab(j, w * (1 - y), length(u))
  m <- sum(a)
  n <- sum(b)
  v10 <- (cumsum(b) - b / 2) / n
  v01 <- (m - cumsum(a) + a / 2) / m
  v <- ifelse(y == 1, v10[j], v01[j])
  list(v = v, auc = sum(a * v10) / m, m = m, n = n)
}

#' DeLong's variance of the area (or of a difference of areas) from the
#' rows' components v, centred at est.
#' @noRd
.rvvar <- function(v, est, y, w, m, n) {
  if (m <= 1 || n <= 1) {
    return(NA_real_)
  }
  e <- w * (v - est)^2
  sum(e[y == 1]) / (m - 1) / m + sum(e[y == 0]) / (n - 1) / n
}

#' Every measure of the rows i, labelled g.
#' @noRd
.rvone <- function(d, i, g, bins, z, level) {
  s <- d[["s"]][i]
  y <- d[["y"]][i]
  w <- d[["w"]][i]
  n1 <- sum(w * y)
  n0 <- sum(w) - n1
  both <- n1 > 0 && n0 > 0
  a <- if (both) .rvpsi(s, y, w)
  est <- if (both) a[["auc"]] else NA_real_
  v <- if (both) .rvvar(a[["v"]], est, y, w, n1, n0) else NA_real_
  ci <- .rvlogit(est, sqrt(v), z)
  r <- list(auc = data.frame(grp = g, n = sum(w), n1 = n1, n0 = n0,
                             auc = est, se = sqrt(v), lo = ci[1L],
                             hi = ci[2L], var = v))
  if (!is.null(d[["s2"]])) {
    r[["pair"]] <- .rvpair(a, d[["s2"]][i], y, w, g, both)
  }
  b <- .rvbin(s, w, bins)
  r[["tab"]] <- .rvtab(b, s, y, w, g, level)
  if (!is.null(d[["cut"]])) {
    r[["thr"]] <- .rvthr(s, y, w, g, d[["cut"]], d[["cost"]], level)
  }
  if (!is.null(d[["cuts"]])) {
    b <- findInterval(s, d[["cuts"]], left.open = TRUE) + 1L
    bd <- .rvtab(b, s, y, w, g, level, length(d[["cuts"]]) + 1L)
    names(bd)[2L] <- "band"
    bd[["band"]] <- .rvblab(d[["cuts"]])
    r[["band"]] <- bd
  }
  if (d[["prob"]]) {
    r[["brier"]] <- .rvbrier(r[["tab"]], s, y, w, g)
    r[["cal"]] <- .rvcal(r[["tab"]], s, y, w, g, z)
  }
  r
}

#' The exact (Clopper-Pearson) interval of x successes in n at level:
#' a list of lo and hi (NA where n is 0).
#' @noRd
.rvcp <- function(x, n, level) {
  a <- 1 - level
  ok <- n > 0
  lo <- hi <- rep(NA_real_, length(x))
  lo[ok] <- ifelse(x[ok] > 0,
                   stats::qbeta(a / 2, x[ok], n[ok] - x[ok] + 1), 0)
  hi[ok] <- ifelse(x[ok] < n[ok],
                   stats::qbeta(1 - a / 2, x[ok] + 1, n[ok] - x[ok]), 1)
  list(lo = lo, hi = hi)
}

#' The labels of the bands cut at `cuts`.
#' @noRd
.rvblab <- function(cuts) {
  f <- format(cuts, trim = TRUE)
  k <- length(f)
  c(paste0("<= ", f[1L]),
    if (k > 1L) paste0("(", f[-k], ", ", f[-1L], "]"),
    paste0("> ", f[k]))
}

#' The classification of the rows at each cut (positive above it).
#' @noRd
.rvthr <- function(s, y, w, g, cut, cost, level) {
  m <- vapply(cut, function(k) {
    pos <- s > k
    c(sum(w[pos & y == 1]), sum(w[pos & y == 0]), sum(w[!pos & y == 0]),
      sum(w[!pos & y == 1]))
  }, numeric(4))
  tp <- m[1L, ]
  fp <- m[2L, ]
  tn <- m[3L, ]
  fn <- m[4L, ]
  se <- .rvcp(tp, tp + fn, level)
  sp <- .rvcp(tn, tn + fp, level)
  pp <- .rvcp(tp, tp + fp, level)
  np <- .rvcp(tn, tn + fn, level)
  data.frame(
    grp = g, cut = cut, tp = tp, fp = fp, tn = tn, fn = fn,
    sens = tp / (tp + fn), senslo = se[["lo"]], senshi = se[["hi"]],
    spec = tn / (tn + fp), speclo = sp[["lo"]], spechi = sp[["hi"]],
    ppv = tp / (tp + fp), ppvlo = pp[["lo"]], ppvhi = pp[["hi"]],
    npv = tn / (tn + fn), npvlo = np[["lo"]], npvhi = np[["hi"]],
    cerr = (cost * fn + fp) / (cost * (tp + fn) + fp + tn)
  )
}

#' The interval of an area on the logit scale (NA at 0, 1 or no se).
#' @noRd
.rvlogit <- function(a, se, z) {
  if (is.na(a) || is.na(se) || a <= 0 || a >= 1) {
    return(c(NA_real_, NA_real_))
  }
  h <- z * se / (a * (1 - a))
  stats::plogis(stats::qlogis(a) + c(-h, h))
}

#' The paired comparison of the two scores of the rows.
#' @noRd
.rvpair <- function(a, s2, y, w, g, both) {
  o <- data.frame(grp = g, auc1 = NA_real_, auc2 = NA_real_,
                  dif = NA_real_, se = NA_real_, z = NA_real_,
                  p = NA_real_)
  if (!both) {
    return(o)
  }
  b <- .rvpsi(s2, y, w)
  df <- a[["auc"]] - b[["auc"]]
  se <- sqrt(.rvvar(a[["v"]] - b[["v"]], df, y, w, a[["m"]], a[["n"]]))
  o[1L, -1L] <- c(a[["auc"]], b[["auc"]], df, se, df / se,
                  2 * stats::pnorm(-abs(df / se)))
  o
}

#' The differences of the areas of every pair of groups.
#' @noRd
.rvdif <- function(a) {
  k <- nrow(a)
  if (k < 2L) {
    return(NULL)
  }
  ij <- which(upper.tri(diag(k)), arr.ind = TRUE)
  ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
  i <- ij[, 1L]
  j <- ij[, 2L]
  df <- a[["auc"]][i] - a[["auc"]][j]
  se <- sqrt(a[["var"]][i] + a[["var"]][j])
  data.frame(g1 = a[["grp"]][i], g2 = a[["grp"]][j], dif = df, se = se,
             z = df / se, p = 2 * stats::pnorm(-abs(df / se)))
}

#' The bin of each row: every distinct score when there are at most
#' `bins`, otherwise `bins` groups of equal weight in order of the
#' score, equal scores together; numbered from 1 without gaps.
#' @noRd
.rvbin <- function(s, w, bins) {
  u <- sort(unique(s))
  j <- match(s, u)
  if (length(u) <= bins) {
    return(j)
  }
  wu <- .evtab(j, w, length(u))
  cw <- cumsum(wu)
  b <- pmin(pmax(ceiling(bins * cw / cw[length(cw)] - 1e-9), 1), bins)
  match(b, unique(b))[j]
}

#' The table of the bins.
#' @noRd
.rvtab <- function(b, s, y, w, g, level, nb = max(b)) {
  n <- .evtab(b, w, nb)
  ev <- .evtab(b, w * y, nb)
  ci <- .rvcp(ev, n, level)
  data.frame(grp = g, bin = seq_along(n), n = n, events = ev,
             pred = .evtab(b, w * s, nb) / n, obs = ev / n,
             lo = ci[["lo"]], hi = ci[["hi"]])
}

#' The Brier score and Murphy's decomposition on the bins of tab.
#' @noRd
.rvbrier <- function(tab, s, y, w, g) {
  N <- sum(w)
  ob <- sum(w * y) / N
  bs <- sum(w * (s - y)^2) / N
  unc <- ob * (1 - ob)
  data.frame(
    grp = g, brier = bs,
    rel = sum(tab[["n"]] * (tab[["pred"]] - tab[["obs"]])^2) / N,
    res = sum(tab[["n"]] * (tab[["obs"]] - ob)^2) / N, unc = unc,
    zero = ob, scaled = if (unc > 0) 1 - bs / unc else NA_real_
  )
}

#' The logistic regression of y on the columns of X with offset off and
#' counts w, by Newton-Raphson from 0: the coefficients and their
#' variance, or NULL when there is no finite maximum.
#' @noRd
.rvlgt <- function(X, y, w, off) {
  b <- numeric(ncol(X))
  for (it in 1:100) {
    p <- stats::plogis(off + drop(X %*% b))
    v <- .evinv(crossprod(X * (w * p * (1 - p)), X))
    if (is.null(v)) {
      return(NULL)
    }
    st <- drop(v %*% crossprod(X, w * (y - p)))
    b <- b + st
    if (!all(is.finite(b)) || max(abs(b)) > 30) {
      return(NULL)
    }
    if (max(abs(st)) < 1e-10) {
      return(list(b = b, v = v))
    }
  }
  NULL
}

#' The calibration measures.
#' @noRd
.rvcal <- function(tab, s, y, w, g, z) {
  N <- sum(w)
  o <- data.frame(grp = g, int = NA_real_, intlo = NA_real_,
                  inthi = NA_real_, slope = NA_real_, slopelo = NA_real_,
                  slopehi = NA_real_, citl = NA_real_, citllo = NA_real_,
                  citlhi = NA_real_, oe = sum(w * y) / sum(w * s))
  if (all(s > 0 & s < 1)) {
    lp <- stats::qlogis(s)
    f <- .rvlgt(cbind(1, lp), y, w, 0)
    if (!is.null(f)) {
      se <- sqrt(diag(f[["v"]]))
      o[1L, 2:7] <- c(f[["b"]][1L] + c(0, -z, z) * se[1L],
                      f[["b"]][2L] + c(0, -z, z) * se[2L])
    }
    f <- .rvlgt(matrix(1, length(y), 1L), y, w, lp)
    if (!is.null(f)) {
      o[1L, 8:10] <- f[["b"]] + c(0, -z, z) * sqrt(f[["v"]][1L])
    }
  }
  gap <- abs(tab[["obs"]] - tab[["pred"]])
  E <- tab[["n"]] * tab[["pred"]]
  # a bin predicted 0 or 1 adds nothing when it is right, infinity when not
  ok <- E > 0 & tab[["pred"]] < 1
  hl <- ifelse(tab[["events"]] == E, 0, Inf)
  hl <- sum(ifelse(ok, (tab[["events"]] - E)^2 / (E * (1 - tab[["pred"]])),
                   hl))
  df <- nrow(tab) - 2
  o[["ece"]] <- sum(tab[["n"]] * gap) / N
  o[["mce"]] <- max(gap)
  o[["hl"]] <- hl
  o[["hldf"]] <- df
  o[["hlp"]] <- if (df >= 1) {
    stats::pchisq(hl, df, lower.tail = FALSE)
  } else {
    NA_real_
  }
  o
}

#' The count, mean and standard error of the other measure of the rows
#' of group k (0: all) in each bin of the score for all cases.
#' @noRd
.rvam <- function(d, b, k, nb) {
  t(vapply(seq_len(nb), function(j) {
    i <- b == j & (k == 0L | d[["g"]] == k)
    w <- d[["w"]][i]
    a <- d[["alt"]][i]
    n <- sum(w)
    m <- if (n > 0) sum(w * a) / n else NA_real_
    se <- if (n > 1) sqrt(sum(w * (a - m)^2) / (n - 1) / n) else NA_real_
    c(n, m, se)
  }, numeric(3)))
}

#' The table `alt`.
#' @noRd
.rvalt <- function(d, bins, z) {
  b <- .rvbin(d[["s"]], d[["w"]], bins)
  nb <- max(b)
  lab <- c("all", d[["glev"]])
  r <- do.call(rbind, lapply(seq_along(lab), function(k) {
    m <- .rvam(d, b, k - 1L, nb)
    data.frame(grp = lab[k], bin = seq_len(nb), n = m[, 1L], mean = m[, 2L],
               se = m[, 3L], lo = m[, 2L] - z * m[, 3L],
               hi = m[, 2L] + z * m[, 3L])
  }))
  row.names(r) <- NULL
  r
}

#' The table `altdif`: every pair of groups in each bin.
#' @noRd
.rvaltd <- function(d, bins, z) {
  b <- .rvbin(d[["s"]], d[["w"]], bins)
  nb <- max(b)
  K <- length(d[["glev"]])
  m <- lapply(seq_len(K), function(k) .rvam(d, b, k, nb))
  ij <- which(upper.tri(diag(K)), arr.ind = TRUE)
  ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
  r <- do.call(rbind, lapply(seq_len(nrow(ij)), function(q) {
    a <- m[[ij[q, 1L]]]
    e <- m[[ij[q, 2L]]]
    df <- a[, 2L] - e[, 2L]
    se <- sqrt(a[, 3L]^2 + e[, 3L]^2)
    data.frame(bin = seq_len(nb), g1 = d[["glev"]][ij[q, 1L]],
               g2 = d[["glev"]][ij[q, 2L]], dif = df, se = se, z = df / se,
               p = 2 * stats::pnorm(-abs(df / se)))
  }))
  row.names(r) <- NULL
  r
}
