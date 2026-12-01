#' Design-based causal effects of a 0/1 treatment
#'
#' The battery of estimators of the effect of a 0/1 treatment `d` on an
#' outcome `y` given covariates `x` that do not learn the nuisances by
#' cross-fitting: Hajek-normalised inverse probability weighting,
#' g-computation, subclassification on the propensity, nearest-neighbour
#' matching on the propensity with a caliper, and entropy balancing,
#' covariate-balancing weights for the effect on the treated. [dmlx()]
#' gives the cross-fitted ones (augmented inverse probability weighting,
#' targeted maximum likelihood, the interactive model).
#'
#' The propensity is the logistic regression of `d` on an intercept and
#' `x` (the learner of [lgtreg()]) unless `ps` gives it. `tgt` picks the
#' average effect (`"ate"`), the effect on the treated (`"att"`) or on the
#' controls (`"atc"`).
#' * `"ipw"`: the weighted mean of the treated less that of the controls,
#'   each normalised to sum to one (Hajek), with weights `1 / e` and `1 /
#'   (1 - e)` (ATE), `1` and `e / (1 - e)` (ATT), `(1 - e) / e` and `1` (ATC).
#' * `"gcomp"`: least squares of `y` on `x` in each arm; the mean
#'   difference of the two predictions over the target units.
#' * `"sub"`: `nsub` subclasses cut at the quantiles of the propensity
#'   among the target units; the subclasses' differences of means weighted
#'   by their target units.
#' * `"psm"`: greedy `k`:1 matching without replacement on the propensity,
#'   the treated (ATT) or the controls (ATC) in decreasing propensity
#'   ('MatchIt''s default order), within `calip` standard deviations of the
#'   propensity. The estimate is the mean over the matched units of the
#'   treated outcome less its controls' mean; `med` is their median, the
#'   median causal effect of the matched pairs; the standard error is that
#'   of a mean of independent matched sets.
#' * `"ebal"`: entropy balancing (Hainmueller 2012): control weights
#'   proportional to `exp(l'x)`, the nearest to uniform in entropy whose
#'   weighted means equal the treated means exactly; the ATT is the treated
#'   mean less the weighted control mean.
#'
#' For the ATE, with propensity \eqn{e_i = P(d_i = 1 \mid x_i)}{e_i =
#' P(d_i = 1 | x_i)}, the IPW estimate is
#' \deqn{\hat\tau = \frac{\sum_i d_i y_i / e_i}{\sum_i d_i / e_i} -
#'   \frac{\sum_i (1 - d_i) y_i / (1 - e_i)}{\sum_i (1 - d_i) / (1 -
#'   e_i)},}{tau = sum(d y / e) / sum(d / e) - sum((1 - d) y / (1 - e)) /
#'   sum((1 - d) / (1 - e)),}
#' the other targets changing the weights as listed. Entropy balancing
#' chooses control weights \eqn{w_i \propto \exp(\lambda^\top x_i)}{w_i
#' proportional to exp(l' x_i)} with \eqn{\sum_{d_i = 0} w_i x_i =
#' \bar x_1}{sum over controls of w_i x_i = xbar_1}, \eqn{\sum w_i = 1}{sum w_i
#' = 1}.
#'
#' Every estimator here assumes no unmeasured confounding given `x` and
#' overlap (each unit could have been in either arm); check the second
#' with [smdbal()]. Neither assumption is tested by the estimate.
#'
#' Standard errors (but `"psm"`) are the standard deviations over `reps`
#' bootstrap samples of the units, with the propensity fitted again in
#' each; intervals are normal.
#'
#' Options (each off by default):
#' * `norm = FALSE` gives the Horvitz-Thompson form of `"ipw"`: each arm's
#'   weighted sum of outcomes divided by the number of target units
#'   (\eqn{n}, \eqn{n_1} or \eqn{n_0} for the ATE, ATT, ATC) instead of
#'   by the sum of its weights, \eqn{\hat\mu_1 = \sum_i a_i y_i / n}{mu1
#'   = sum(a y) / n} rather than \eqn{\sum_i a_i y_i / \sum_i a_i}{sum(a
#'   y) / sum(a)} (Horvitz and Thompson 1952). It is unbiased for known
#'   propensities but varies more; the Hajek form is the usual choice.
#' * `se = "if"` (with `"ipw"`) replaces the bootstrap by the
#'   influence-function standard error with the propensities taken as
#'   known (Lunceford and Davidian 2004), \eqn{\sqrt{\sum_i \phi_i^2} /
#'   n}{sqrt(sum(phi^2)) / n} with \eqn{\phi_i = \phi_{1i} -
#'   \phi_{0i}}{phi = phi1 - phi0}, each arm's \eqn{\phi_i = a_i (y_i -
#'   \hat\mu) / p}{a (y - mu) / p} (Hajek) or \eqn{(a_i y_i - b_i \hat\mu)
#'   / p}{(a y - b mu) / p} (Horvitz-Thompson), \eqn{a_i}{a} the arm's
#'   weight, \eqn{b_i}{b} 1 for a target unit and \eqn{p} the share of
#'   target units (1 for the ATE). For the ATE with propensities fitted by
#'   a correct model it is conservative; given `ps` from elsewhere, it is
#'   the error of the design. `reps` is then not used.
#' * `w` gives inverse probability weights of the average effect (`1 / e`
#'   for the treated, `1 / (1 - e)` for the controls, each above 1) in
#'   place of `ps`; the propensities are recovered from them. A weight of
#'   exactly 1 is a propensity of 1 or 0, which `ps` refuses as well: the
#'   logit of such a unit is infinite (`calsc = "logit"`), and it has no
#'   counterpart in the other arm. [hjkipw()] uses its weights as they are
#'   and so accepts 1.
#' * `x` may be `NULL` for `"ipw"`, `"sub"` and `"psm"` when `ps` or `w`
#'   is given: the covariates are then not needed.
#' * `repl = TRUE` matches with replacement (`"psm"`): every focal unit
#'   takes its `k` nearest units whatever the others took. The standard
#'   error is then that of Abadie and Imbens (2006) for the population
#'   effect, \eqn{\sqrt{\sum_i (\hat\tau_i - \hat\tau)^2 + \sum_j (K_j^2
#'   - K'_j) \hat\sigma_j^2} / m}{sqrt(sum (tau_i - tau)^2 + sum_j (K_j^2 -
#'   K'_j) s_j^2) / m} over the \eqn{m} matched focal units and the units
#'   \eqn{j} of the other arm, \eqn{K_j}{K_j} the sum of \eqn{1 / k_i} over
#'   the focal units that \eqn{j} matches (\eqn{k_i} their number of
#'   matches), \eqn{K'_j}{K'_j} the sum of \eqn{1 / k_i^2}, and
#'   \eqn{\hat\sigma_j^2 = (y_j - y_l)^2 / 2}{s_j^2 = (y_j - y_l)^2 / 2},
#'   \eqn{l} the nearest other unit of \eqn{j}'s arm (as
#'   `Matching::Match(replace = TRUE, Var.calc = 1, sample = FALSE)`);
#'   `w` returns the match weights, 1 for a matched focal unit and
#'   \eqn{K_j}{K_j} for the others. The scores are taken as known.
#' * `calsc = "logit"` measures the matching distance and the caliper's
#'   standard deviation on the logit of the propensity, as Austin (2011)
#'   advises (a caliper of 0.2 standard deviations of the logit).
#'
#' A `clpre` list from [clprep()] may be given as `y`: its elements fill
#' the arguments by name (the `otis-*-cbatt` presets).
#'
#' Errors, besides those of each argument: `"ebal"` with a target other
#' than the ATT; `"psm"` for the ATE; both `ps` and `w`; `se = "if"` with
#' an estimator other than `"ipw"`; no `x` where it is needed; `w` not
#' above 1; fewer than two units matched.
#'
#' @section Setting and notation:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{n_1}{n1} treated and
#' \eqn{n_0}{n0} controls; outcome \eqn{y_i}{y_i}, treatment \eqn{d_i}{d_i}
#' (the \eqn{D_i}{D_i} of the shared notation), covariates \eqn{x_i}{x_i},
#' propensity \eqn{e_i = e(x_i)}{e_i = e(x_i)}. Estimands: \eqn{\tau =
#' E[Y(1) - Y(0)]}{tau = E[Y(1) - Y(0)]} (ATE), \eqn{\tau_{ATT} = E[Y(1) -
#' Y(0) \mid D = 1]}{tau_ATT = E[Y(1) - Y(0) | D = 1]} and the same on the
#' controls (ATC). \eqn{B}{B} = `reps` bootstrap samples.
#'
#' @section Algorithm:
#' (1) The propensity by the logistic regression of [lgtreg()] (iteratively
#' reweighted least squares), unless `ps` or `w` gives it. (2) The
#' estimate: closed forms for `"ipw"`, `"gcomp"` (least squares per arm)
#' and `"sub"` (cut points the type-7 quantiles of the propensity over the
#' target units at \eqn{k / }{k /} `nsub`, a unit at a cut point in the
#' lower subclass; a subclass with target units but an empty arm makes the
#' estimate `NaN`); greedy matching for `"psm"`; for `"ebal"` the dual of
#' the entropy problem minimised by Newton's method with step halving (at
#' most 60 halvings), from \eqn{\lambda = 0}{l = 0}, until the largest
#' gradient element (weighted mean less treated mean) is below
#' \eqn{10^{-10}}{1e-10}, at most 200 steps (an error if not reached). (3)
#' For the standard error, \eqn{B}{B} resamples of the units with
#' replacement at `seed` with the propensity refitted and step (2) rerun;
#' the standard deviation of the \eqn{B}{B} estimates (divisor \eqn{B -
#' 1}{B - 1}) and the interval \eqn{\hat\tau \pm z_{1-\alpha/2}
#' \mathrm{se}}{tau +- z se}. Cost \eqn{O(B)}{O(B)} fits.
#'
#' @param y The outcome: finite numbers, one per unit.
#' @param d The treatment: 0 or 1 (or `FALSE` or `TRUE`), two units in each
#'   arm at least.
#' @param x The covariates: a numeric matrix, a data frame or list of
#'   numeric columns, or one numeric vector, one row per unit; or `NULL`
#'   for `"ipw"`, `"sub"` and `"psm"` with `ps` or `w`.
#' @param est `"ipw"`, `"gcomp"`, `"sub"`, `"psm"` or `"ebal"`. Default `"ipw"`.
#' @param tgt `"ate"`, `"att"` or `"atc"`. Default `"ate"`.
#' @param ps `NULL` (the logistic regression of `d` on `x`) or the
#'   propensity of each unit, strictly between 0 and 1.
#' @param k The controls matched to each unit: a whole number from 1.
#'   Default `1`.
#' @param calip `NULL` (no caliper) or the caliper in standard deviations
#'   of the propensity.
#' @param nsub The subclasses: a whole number from 2. Default `5`.
#' @param reps The bootstrap samples: a whole number from 0 (none).
#'   Default `499`.
#' @param seed The seed of the bootstrap: `NULL` to draw it from R's
#'   generator, or a whole number from 0.
#' @param level The confidence level of the normal interval. Default `0.95`.
#' @param norm `TRUE` for the Hajek form of `"ipw"`, `FALSE` for
#'   Horvitz-Thompson. Default `TRUE`.
#' @param se `"boot"` or, for `"ipw"`, `"if"`: the influence-function
#'   standard error. Default `"boot"`.
#' @param w `NULL` or inverse probability weights of the average effect,
#'   each above 1, in place of `ps`.
#' @param repl `TRUE` to match with replacement (`"psm"`), with the
#'   Abadie-Imbens standard error. Default `FALSE`.
#' @param calsc `"ps"` or `"logit"`: the scale of the matching distance and
#'   of the caliper. Default `"ps"`.
#' @return An object of class `cbatt`, a list: `res`, one row (`est`, `se`,
#'   `lo`, `hi`, `med`, `n1`, `n0`); `ps`, the propensities (`NA` for
#'   `"gcomp"` and `"ebal"`); `w`, the weights (`"ipw"`, `"ebal"`; else
#'   `NULL`; with `repl`, the match weights); `match` (`"psm"`: the rows of
#'   each `focal` unit and its `match`; else `NULL`); `est`; `tgt`; and
#'   `level`.
#' @references
#'   Hainmueller, J. (2012). Entropy balancing for causal effects: a
#'   multivariate reweighting method to produce balanced samples in
#'   observational studies. *Political Analysis*, 20(1), 25-46.
#'   \doi{10.1093/pan/mpr025}
#'
#'   Imbens, G. W. and Rubin, D. B. (2015). *Causal Inference for
#'   Statistics, Social, and Biomedical Sciences*. Cambridge: Cambridge
#'   University Press. \doi{10.1017/CBO9781139025751}
#'
#'   Austin, P. C. (2011). An introduction to propensity score methods for
#'   reducing the effects of confounding in observational studies.
#'   *Multivariate Behavioral Research*, 46(3), 399-424.
#'   \doi{10.1080/00273171.2011.568786}
#'
#'   Horvitz, D. G. and Thompson, D. J. (1952). A generalization of
#'   sampling without replacement from a finite universe. *Journal of the
#'   American Statistical Association*, 47(260), 663-685.
#'   \doi{10.1080/01621459.1952.10483446}
#'
#'   Lunceford, J. K. and Davidian, M. (2004). Stratification and weighting
#'   via the propensity score in estimation of causal treatment effects: a
#'   comparative study. *Statistics in Medicine*, 23(19), 2937-2960.
#'   \doi{10.1002/sim.1903}
#'
#'   Abadie, A. and Imbens, G. W. (2006). Large sample properties of
#'   matching estimators for average treatment effects. *Econometrica*,
#'   74(1), 235-267. \doi{10.1111/j.1468-0262.2006.00655.x}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(rnorm(400), 200)
#' d <- rbinom(200, 1, plogis(x[, 1]))
#' y <- 2 * d + x[, 1] - x[, 2] + rnorm(200)
#' cbatt(y, d, x, reps = 99, seed = 1)$res
#' cbatt(y, d, x, est = "ebal", tgt = "att", reps = 99, seed = 1)$res
#' cbatt(y, d, x, est = "psm", tgt = "att", calip = 0.2)$res
#' # given scores: Horvitz-Thompson with the influence-function error, and
#' # matching with replacement on the logit
#' e <- plogis(x[, 1])
#' cbatt(y, d, ps = e, norm = FALSE, se = "if")$res
#' cbatt(y, d, ps = e, est = "psm", tgt = "att", repl = TRUE,
#'       calsc = "logit", calip = 0.2)$res
#' try(cbatt(y, d, ps = e, est = "gcomp"))
#' @export
cbatt <- function(y, d, x = NULL, est = "ipw", tgt = "ate", ps = NULL, k = 1,
                  calip = NULL, nsub = 5, reps = 499, seed = NULL,
                  level = 0.95, norm = TRUE, se = "boot", w = NULL,
                  repl = FALSE, calsc = "ps") {
  if (inherits(y, "clpre")) {
    return(.prep(cbatt, y, match.call(), parent.frame()))
  }
  .Call(C_clab_r_cbatt, y, d, x, est, tgt, ps, k, calip, nsub, reps, seed,
        level, norm, se, w, repl, calsc)
}

#' @export
print.cbatt <- function(x, ...) {
  cat("cbatt: ", x[["est"]], ", ", toupper(x[["tgt"]]), "\n", sep = "")
  print(x[["res"]], row.names = FALSE)
  invisible(x)
}

#' Covariate balance and overlap
#'
#' The standardised mean difference and variance ratio of each covariate
#' between the treated and the controls, before and after weighting, with
#' a verdict by a threshold; and the overlap of the propensity between the arms.
#'
#' The standardised mean difference is
#' \eqn{(m_1 - m_0) / \sqrt{(s_1^2 + s_0^2) / 2}}{(m1 - m0) / sqrt((s1^2 +
#' s0^2) / 2)} (Imbens and Rubin 2015): means weighted by `w` when given, the
#' standard deviations always those of the unweighted arms, as 'cobalt'
#' computes it by default, so that weighting moves only the numerator.
#' Exactly, with \eqn{n_a} units in arm \eqn{a}, \eqn{m_a = \sum_{i \in a}
#' w_i x_i / \sum_{i \in a} w_i}{m_a = sum_(i in a) w_i x_i / sum_(i in a)
#' w_i} and \eqn{s_a^2 = \sum_{i \in a} (x_i - \bar x_a)^2 / (n_a - 1)}{s_a^2
#' = sum_(i in a) (x_i - xbar_a)^2 / (n_a - 1)}, \eqn{\bar x_a}{xbar_a} the
#' unweighted mean. Some texts and tutorials (the Golub Capital Social
#' Impact Lab 2023, sec. 3.7.1, among them) divide by
#' \eqn{\sqrt{s_1^2 + s_0^2}}{sqrt(s1^2 + s0^2)} instead: their values are
#' these divided by
#' \eqn{\sqrt 2}{sqrt(2)}, so a threshold of 0.1 here is one of about 0.071
#' there. `plot(b, type = "hist", data = list(x =, d =, w =, ps =))` draws
#' each covariate's density in each arm (weighted by `w` when given) and
#' that of the propensity (`ps`, or the logistic regression of `d` on `x`
#' fitted by [stats::glm.fit()]): the covariates and weights are not kept
#' in the result, so they are given again. The
#' variance ratio is `s1^2 / s0^2`, weighted when `w` is given (with the
#' unbiased correction for weights). `bal` is `TRUE` when every
#' difference (weighted, with `w`) is below `thr` in absolute value; 0.1 is
#' the usual rule.
#'
#' Overlap (Cole and Hernan 2008): the propensity's range in each arm, the
#' share of units outside the range both arms share (`out`), and the
#' largest inverse probability weight (`wmax`); `ovl` is `TRUE` when no unit
#' lies outside the common range. The propensity is the logistic
#' regression of `d` on `x` unless `ps` gives it.
#'
#' @inheritParams cbatt
#' @section Setting and notation:
#' Covariates \eqn{x_{ij}}{x_ij}, \eqn{j = 1, \dots, p}{j = 1, ..., p};
#' arms \eqn{a \in \{0, 1\}}{a in {0, 1}}; weights \eqn{w_i}{w_i};
#' \eqn{m_a, s_a^2}{m_a, s_a^2} as above; propensity \eqn{e_i}{e_i}. The
#' common range is \eqn{[\max(\min_1 e, \min_0 e), \min(\max_1 e,
#' \max_0 e)]}{[max(min1 e, min0 e), min(max1 e, max0 e)]}; `out` the share
#' of units outside it; `wmax` \eqn{\max_i \{d_i / e_i + (1 - d_i) / (1 -
#' e_i)\}}{max_i (d_i / e_i + (1 - d_i) / (1 - e_i))}.
#'
#' @section Algorithm:
#' Per covariate and arm: unweighted means and variances, weighted means,
#' the differences and ratios; the propensity by the logistic regression
#' of [cbatt()] unless given; then the ranges. Closed forms, \eqn{O(n
#' p)}{O(n p)}.
#'
#' @section Assumptions:
#' Balance of the means and variances of the covariates given is
#' necessary, not sufficient, for balance of their joint distribution;
#' interactions and other functions of the covariates should be checked
#' too. The 0.1 rule is a convention, not a test; no p-values are given
#' (they depend on the sample size, balance does not).
#'
#' @param x The covariates: a numeric matrix, a data frame or list of
#'   numeric columns, or one numeric vector, one row per unit.
#' @param w `NULL` (no weighted columns) or weights from 0, one per unit
#'   (from [cbatt()], say).
#' @param thr The threshold of the verdict: one positive number. Default `0.1`.
#' @return An object of class `smdbal`, a list: `tab`, one row per
#'   covariate (`var`, `m1`, `m0`, `smd`, `vr`, and with `w` also `m1w`,
#'   `m0w`, `smdw`, `vrw`); `overlap`, one row (`min1`, `max1`, `min0`,
#'   `max0`, `out`, `wmax`); `bal`; `ovl`; and `thr`.
#' @section Worked example:
#'   See the Golub Capital Social Impact Lab (2023, secs. 3.5 and 3.7) for a
#'   worked example of balance and overlap diagnostics.
#' @references
#'   Imbens, G. W. and Rubin, D. B. (2015). *Causal Inference for
#'   Statistics, Social, and Biomedical Sciences*. Cambridge: Cambridge
#'   University Press. \doi{10.1017/CBO9781139025751}
#'
#'   Cole, S. R. and Hernan, M. A. (2008). Constructing inverse probability
#'   weights for marginal structural models. *American Journal of
#'   Epidemiology*, 168(6), 656-664. \doi{10.1093/aje/kwn164}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- data.frame(age = rnorm(200, 40, 10), prior = rpois(200, 2))
#' d <- rbinom(200, 1, plogis((x$age - 40) / 10))
#' smdbal(x, d)
#' w <- cbatt(rnorm(200), d, x, est = "ebal", tgt = "att", reps = 0)$w
#' smdbal(x, d, w = w)$tab
#' @export
smdbal <- function(x, d, w = NULL, ps = NULL, thr = 0.1) {
  .Call(C_clab_r_smdbal, x, d, w, ps, thr)
}

#' @export
print.smdbal <- function(x, ...) {
  cat("smdbal: balanced at ", format(x[["thr"]]), ": ", x[["bal"]],
      "; overlap: ", x[["ovl"]], "\n", sep = "")
  print(x[["tab"]], row.names = FALSE)
  print(x[["overlap"]], row.names = FALSE)
  invisible(x)
}

#' E-values: how strong an unmeasured confounder must be
#'
#' The E-value of VanderWeele and Ding (2017): the smallest strength of
#' association, on the risk-ratio scale, that an unmeasured confounder
#' would need with both the treatment and the outcome to explain away an
#' estimate; and that of the confidence limit nearer the null.
#'
#' For a risk ratio \eqn{RR \ge 1}{RR >= 1} the E-value is
#' \deqn{E = RR + \sqrt{RR (RR - 1)};}{E = RR + sqrt(RR (RR - 1));}
#' a ratio below 1 is inverted first. An odds or hazard ratio is a risk
#' ratio when the outcome is rare (`rare = TRUE`); otherwise an odds ratio
#' is taken to \eqn{\sqrt{OR}}{sqrt(OR)} and a hazard ratio to
#' \eqn{(1 - 0.5^{\sqrt{HR}}) / (1 - 0.5^{\sqrt{1 / HR}})}{(1 -
#' 0.5^sqrt(HR)) / (1 - 0.5^sqrt(1 / HR))}. A standardised mean difference
#' \eqn{d} is taken to \eqn{\exp(0.91 d)}{exp(0.91 d)}, its limits to
#' \eqn{\exp(0.91 d \mp 1.78\, \mathrm{sd})}{exp(0.91 d -+ 1.78 sd)} from
#' its standard error `sd`. A large E-value says only a strong confounder
#' could explain the estimate away; it does not show that none exists.
#' The limit's E-value is 1 when the interval holds the null. These are
#' the conversions of the 'EValue' package.
#'
#' Against a true value other than the null (`true`, on the scale of `est`
#' and converted as it is), the estimate and its limits are divided by it
#' first: the strength a confounder would need to move the estimate to
#' `true`, as the `true` argument of the 'EValue' package.
#'
#' Such an analysis assumes a range for what is not observed; as Kleinberg et
#' al. (2018, sec. I, note 11) point out, the true size of an unmeasured
#' influence is not known, so a conclusion that holds over the range considered
#' may fail outside it.
#'
#' @section Setting and notation:
#' \eqn{\theta}{theta} the estimate (`est`) on its scale, \eqn{(L,
#' U)}{(L, U)} its limits, \eqn{\theta_0}{theta0} = `true`; \eqn{RR}{RR}
#' the risk ratio it is converted to by `type` (and `rare`), and
#' \eqn{RR^* = RR / RR_0}{RR* = RR / RR0} against the converted `true`;
#' \eqn{E(RR) = RR + \sqrt{RR (RR - 1)}}{E(RR) = RR + sqrt(RR (RR - 1))}
#' for \eqn{RR \ge 1}{RR >= 1} and \eqn{E(1 / RR)}{E(1 / RR)} below 1.
#'
#' @section Algorithm:
#' Convert, divide by the converted `true`, invert below 1, apply
#' \eqn{E}{E}; for the limits, the one nearer 1 (\eqn{L}{L} when
#' \eqn{RR^* > 1}{RR* > 1}, \eqn{U}{U} when below) is treated the same way,
#' and is 1 when the interval contains 1. Closed forms.
#'
#' @section Assumptions:
#' The bound of VanderWeele and Ding holds for any unmeasured confounder
#' (or set of them), on the risk-ratio scale, without assumptions on its
#' distribution; the conversions of odds ratios, hazard ratios and mean
#' differences are approximations (good for a common outcome with
#' \eqn{\sqrt{OR}}{sqrt(OR)}, for a normal outcome with
#' \eqn{e^{0.91 d}}{exp(0.91 d)}). Bias from selection or measurement is
#' not covered.
#'
#' @param est The estimate: one positive ratio, or one standardised difference.
#' @param lo,hi `NULL` or the confidence limits of a ratio.
#' @param type `"rr"`, `"or"`, `"hr"` or `"smd"`. Default `"rr"`.
#' @param rare `TRUE` when the outcome is rare (an odds or hazard ratio is
#'   then read as a risk ratio). Default `FALSE`.
#' @param sd `NULL` or the standard error of a standardised difference.
#' @param true `NULL` for the null (a ratio of 1, a difference of 0), or
#'   the true value to set the estimate against: one positive ratio, or one
#'   standardised difference.
#' @return A named numeric vector: `rr` (the estimate as a risk ratio),
#'   `evalue` and `evlim` (the limit's E-value; `NA` without limits).
#' @references
#'   VanderWeele, T. J. and Ding, P. (2017). Sensitivity analysis in
#'   observational research: introducing the E-value. *Annals of Internal
#'   Medicine*, 167(4), 268-274. \doi{10.7326/M16-2607}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' evlx(3.9, 1.8, 8.7)
#' evlx(0.8, 0.71, 0.91, type = "hr")
#' evlx(0.5, type = "smd", sd = 0.1)
#' # how strong a confounder must be to move a ratio of 3.9 down to 2
#' evlx(3.9, 1.8, 8.7, true = 2)
#' @export
evlx <- function(est, lo = NULL, hi = NULL, type = "rr", rare = FALSE,
                 sd = NULL, true = NULL) {
  .Call(C_clab_r_evlx, est, lo, hi, type, rare, sd, true)
}
