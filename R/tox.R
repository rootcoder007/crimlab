#' Calibration line of an assay
#'
#' Fits the calibration line of a quantitative assay (the response, an
#' analyte to internal standard peak-area ratio say, against the known
#' concentration of each calibrator) by weighted least squares, and reads
#' unknown samples off it. Weights `1/x^2` or `1/x` keep the precise low
#' calibrators from being swamped by the high ones, as is usual when the
#' error grows with the concentration. The limits of detection and of
#' quantitation follow the rule of ICH Q2(R2), section 3.2.3.3 (based on
#' the standard deviation of a linear response and a slope):
#' \deqn{\mathrm{lod} = \frac{k_1 \sigma_0}{|b|}, \qquad \mathrm{loq} =
#'   \frac{k_2 \sigma_0}{|b|}, \qquad \sigma_0 =
#'   \frac{s}{\sqrt{w(x_0)}},}{lod = k1 s0 / |b|, loq = k2 s0 / |b|,
#'   s0 = s / sqrt(w(x0)),}
#' with \eqn{b} the slope, \eqn{s} the weighted residual standard error
#' and \eqn{\sigma_0}{s0} the standard deviation of the response that the
#' weighted line gives at the lowest calibrator \eqn{x_0}{x0}, where the
#' guideline asks for it (calibrators "in the range of the DL and QL").
#' Without weights \eqn{\sigma_0 = s}{s0 = s}. The limits are then
#' concentrations under every weighting: they scale with the unit of
#' `conc`.
#'
#' With calibrators \eqn{(x_i, y_i)}, weights \eqn{w_i} and weighted means
#' \eqn{\bar x_w}{xbar_w}, \eqn{\bar y_w}{ybar_w}:
#' \deqn{b = \frac{\sum_i w_i (x_i - \bar x_w)(y_i - \bar y_w)}{\sum_i w_i
#'   (x_i - \bar x_w)^2}, \qquad a = \bar y_w - b \bar x_w, \qquad s =
#'   \sqrt{\frac{\sum_i w_i (y_i - a - b x_i)^2}{n - 2}},}{b = sum w (x -
#'   xbar)(y - ybar) / sum w (x - xbar)^2, a = ybar - b xbar, s = sqrt(sum w
#'   (y - a - b x)^2 / (n - 2)),}
#' \deqn{R^2 = 1 - \frac{\sum_i w_i (y_i - a - b x_i)^2}{\sum_i w_i (y_i -
#'   \bar y_w)^2}, \qquad \mathrm{LOD} = \frac{k_1 \sigma_0}{|b|}, \qquad
#'   \mathrm{LOQ} = \frac{k_2 \sigma_0}{|b|}, \qquad \hat x = \frac{y -
#'   a}{b},}{R2 = 1 - sum w e^2 / sum w (y - ybar)^2, lod = k1 s0 / |b|,
#'   loq = k2 s0 / |b|, conc = (resp - a) / b,}
#' \eqn{\sigma_0 = s / \sqrt{w_{i_0}}}{s0 = s / sqrt(w_i0)} with
#' \eqn{i_0} the lowest calibrator (the first of equal ones).
#' An unknown is `below_lod` when \eqn{\hat x <}{conc <} LOD, `below_loq`
#' when below LOQ, and `quantifiable` otherwise.
#'
#' With weights, \eqn{s} is in units of the response only where
#' \eqn{w = 1}, so the limits use \eqn{\sigma_0}{s0}. They rest on the
#' weighted model's variance function being right near the low end. A
#' concentration read off the line is an estimate with its own error; a flag is
#' a screen to be confirmed by the laboratory.
#'
#' Errors: fewer than three calibrators; `conc` not positive, `resp` not
#' finite or of another length; weights not positive; `k` not two
#' positive numbers; calibrators that give no line (`conc` constant or a
#' slope of 0).
#'
#' @details
#' \strong{Notation.} Calibrators \eqn{i = 1, \dots, n}{i = 1, ..., n}
#' with concentration \eqn{x_i}, response \eqn{y_i} and weight \eqn{w_i}
#' (\eqn{1 / x_i^2}{1 / x_i^2}, \eqn{1 / x_i}, 1, or as given); unknowns
#' with response \eqn{y}.
#'
#' \strong{Algorithm.} Closed-form weighted least squares; each unknown
#' is read off by inverting the line.
#'
#' \strong{Assumptions.} A straight line over the calibrated range with
#' independent errors whose variance is proportional to \eqn{1 / w_i};
#' no interval is attached to a concentration read off the line, and a
#' value outside the calibrated range is an extrapolation.
#'
#' @param conc The concentrations of the calibrators: positive numbers, at
#'   least three.
#' @param resp The response of each calibrator: finite numbers.
#' @param w The weights: `"1/x^2"`, `"1/x"`, `"none"`, or positive numbers,
#'   one per calibrator (default `"1/x^2"`).
#' @param unk `NULL` (default; no unknowns), or the responses of unknown
#'   samples: numbers or `NA`.
#' @param k The multipliers of the limits of detection and quantitation:
#'   two positive numbers (default `c(3.3, 10)`).
#' @return A list: `fit`, a named vector (`int` and `slope` of the line,
#'   `r2` the weighted R squared, `sigma` the weighted residual standard
#'   error on `n - 2` degrees of freedom, `lod` and `loq` the limits, in
#'   the unit of `conc`); `unk`, `NULL`
#'   or a data frame with one row per unknown (`resp`, `conc` the
#'   concentration read off the line, `flag`: `below_lod`, `below_loq` or
#'   `quantifiable`); `w`, the weighting.
#' @references
#'   ICH (2023). *ICH Harmonised Guideline Q2(R2): Validation of
#'   Analytical Procedures*, final version adopted 1 November 2023, section
#'   3.2.3.3. International Council for Harmonisation of Technical
#'   Requirements for Pharmaceuticals for Human Use.
#'   <https://database.ich.org/sites/default/files/ICH_Q2%28R2%29_Guideline_2023_1130.pdf>
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' conc <- c(5, 10, 25, 50, 100, 250)
#' resp <- c(0.051, 0.098, 0.26, 0.49, 1.02, 2.47)
#' txcal(conc, resp, unk = c(0.03, 0.6))
#' @export
txcal <- function(conc, resp, w = "1/x^2", unk = NULL, k = c(3.3, 10)) {
  .Call(C_clab_r_txcal, conc, resp, w, unk, k)
}

#' Values below the limit of detection
#'
#' Substitutes the values of an assay that fall below the limit of
#' detection (left-censored) by a fraction of that limit: `lod / 2`,
#' `lod / sqrt(2)` (Hornung and Reed 1990) or `lod` itself. A value not
#' measured (`NA`) stays `NA` and is not counted as censored. Substitution
#' is the simple choice; with much censoring it biases the mean and the
#' spread.
#'
#' With \eqn{L_i} the limit of value \eqn{x_i},
#' \deqn{\tilde x_i = \begin{cases} f L_i & x_i < L_i, \\ x_i &
#'   \text{otherwise,} \end{cases} \qquad f = \tfrac12,\ 1/\sqrt2 \text{ or }
#'   1,}{imp_i = f L_i if x_i < L_i, x_i otherwise; f = 1/2, 1/sqrt(2) or
#'   1,}
#' and `frac` is the censored values over the measured ones. Hornung and
#' Reed (1990) advise \eqn{L/\sqrt2}{L / sqrt(2)} for data that are not
#' highly skewed and \eqn{L/2}{L / 2} for skewed data; with much
#' censoring a likelihood method (a censored lognormal) is the better
#' choice.
#'
#' Errors: `lod` not positive, or neither one value nor one per value; an
#' unknown `mthd`.
#'
#' @details
#' \strong{Notation.} Values \eqn{x_i} with limits \eqn{L_i}; \eqn{f}
#' the fraction of `mthd`.
#'
#' \strong{Algorithm.} Elementwise substitution; `frac` counts the
#' censored among the measured.
#'
#' \strong{Assumptions.} Substitution assumes little censoring; it biases
#' the mean and understates the spread as censoring grows.
#'
#' @param x The measured values: numbers, `NA` for not measured. A `clpre`
#'   list from [clprep()] is taken too (the `tox-lodimp` preset): its
#'   elements fill the arguments by name.
#' @param lod The limit of detection: one positive number, or one per value
#'   (each sample's own limit).
#' @param mthd `"half"`, `"sqrt2"` or `"lod"` (default `"half"`).
#' @return A list: `tab`, a data frame with one row per value (`x`, `lod`,
#'   `imp` the value after substitution, `cens` whether it was below the
#'   limit); `frac`, the share of the measured values below the limit
#'   (`NA` when none was measured); `nmiss`, the values not measured.
#' @references
#'   Hornung, R. W. and Reed, L. D. (1990). Estimation of average
#'   concentration in the presence of nondetectable values. *Applied
#'   Occupational and Environmental Hygiene*, 5(1), 46-51.
#'   \doi{10.1080/1047322X.1990.10389587}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lodimp(c(0.4, 0.05, NA, 1.2, 0.08), lod = 0.1)
#' @export
lodimp <- function(x, lod, mthd = "half") {
  if (inherits(x, "clpre")) {
    return(.prep(lodimp, x, match.call(), parent.frame()))
  }
  .Call(C_clab_r_lodimp, x, lod, mthd)
}

#' Postmortem redistribution ratio
#'
#' After death drugs move from organs into the central blood vessels, so
#' that heart blood can read well above the concentration at death. The
#' ratio of the central (heart) to the peripheral (femoral) concentration
#' flags it: at most `cut[1]` (1) minimal, at most `cut[2]` (2) modest,
#' above that significant, when the peripheral value is the better guide
#' to the concentration at death.
#'
#' With \eqn{C} the central and \eqn{P} the peripheral concentration, the
#' ratio is \eqn{r = C / P}{r = C / P}, `minimal` when \eqn{r \le c_1}{r
#' <= c1}, `modest` when \eqn{c_1 < r \le c_2}{c1 < r <= c2}, and
#' `significant` above \eqn{c_2}{c2}. The cut points are conventions for
#' reading the ratio, not a test; the ratio varies by drug and by the
#' interval to the autopsy (Yarema and Becker 2005).
#'
#' Errors: `cen` or `per` not positive; `cut` not two increasing positive
#' numbers.
#'
#' @details
#' \strong{Notation and algorithm.} As in the display: elementwise.
#'
#' \strong{Assumptions.} The two samples are taken at one time and
#' analysed alike; the cut points are conventions, not tests.
#'
#' @param cen,per The central and peripheral blood concentrations: positive
#'   numbers, one per case.
#' @param cut The two cut points of the ratio: positive, increasing
#'   (default `c(1, 2)`).
#' @return A data frame with one row per case: `cen`, `per`, `ratio` (`cen /
#'   per`) and `redist`, a factor (`minimal`, `modest`, `significant`).
#' @references
#'   Yarema, M. C. and Becker, C. E. (2005). Key concepts in postmortem
#'   drug redistribution. *Clinical Toxicology*, 43(4), 235-241.
#'   \doi{10.1081/CLT-58950}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' pmrrat(c(0.4, 1.5, 0.9), c(0.5, 1, 0.2))
#' @export
pmrrat <- function(cen, per, cut = c(1, 2)) {
  .Call(C_clab_r_pmrrat, cen, per, cut)
}

#' Ethanol in a decomposed body: drunk before death or made after
#'
#' Microbes make ethanol in a body after death, and with it the higher
#' alcohols n-propanol and n-butanol; ethyl glucuronide, a metabolite, is
#' made only by a living body. So for each case: ethyl glucuronide present
#' (above 0) says the ethanol was taken before death; otherwise a higher
#' alcohol above `thr` says it was (at least partly) made after death;
#' otherwise the signals do not decide.
#'
#' With \eqn{h = \max(\mathrm{prop}, \mathrm{but})}{h = max(prop, but)}
#' (the one measured when the other is `NA`), the verdict is `antemortem`
#' when `etg` \eqn{> 0}{> 0}, else `postmortem` when \eqn{h >}{h >} `thr`,
#' else `indeterminate` (also when nothing beyond ethanol was measured).
#' A rule of thumb for screening a case, not a finding on its own; the
#' interpretation rests with the toxicologist.
#'
#' Errors: `eth` not a number from 0; `thr` not finite.
#'
#' @details
#' \strong{Notation and algorithm.} As in the rule above: elementwise,
#' no estimation.
#'
#' \strong{Assumptions.} Ethyl glucuronide is not made after death and a
#' measured 0 means absent; higher alcohols above `thr` come from
#' microbial production. A screening rule, not a probability.
#'
#' @param eth The ethanol concentration: numbers from 0, one per case.
#' @param prop,but The n-propanol and n-butanol concentrations: numbers or
#'   `NA` (not measured), one per case or one for all (default 0 each).
#' @param etg The ethyl glucuronide concentration: numbers or `NA` (not
#'   measured), one per case or one for all (default `NA`).
#' @param thr The level a higher alcohol must exceed: one number from 0
#'   (default 0).
#' @return A data frame with one row per case: `eth`, `prop`, `but`, `etg`,
#'   `higher` (the larger higher alcohol, `NA` when neither was measured)
#'   and `verdict`, a factor (`antemortem`, `postmortem`,
#'   `indeterminate`).
#' @references
#'   Kugelberg, F. C. and Jones, A. W. (2007). Interpreting results of
#'   ethanol analysis in postmortem specimens: a review of the literature.
#'   *Forensic Science International*, 165(1), 10-29.
#'   \doi{10.1016/j.forsciint.2006.05.004}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' etohlr(c(0.8, 0.5, 0.3), prop = c(0, 0.02, NA), etg = c(1.1, NA, NA))
#' @export
etohlr <- function(eth, prop = 0, but = 0, etg = NA, thr = 0) {
  .Call(C_clab_r_etohlr, eth, prop, but, etg, thr)
}

#' Reliability of specimen matrices in a submerged or decomposed body
#'
#' Ranks the specimen matrices of a case (vitreous humour, liver, femoral
#' blood) by how far their results can be trusted. Each matrix starts from
#' a reliability in a fresh body, `base`, which the user sets from the
#' literature for the analyte at hand; decomposition lowers every matrix by
#' `stage / smax`, at most by `scap`, and water dilutes the matrices marked
#' `dil` (blood, urine) by a further `days / dmax`, at most `dcap`. A
#' transparent ordering, not an estimate. The losses multiply:
#' \deqn{\mathrm{rel}_m = \mathrm{base}_m \{1 - \min(s / s_{\max},
#'   c_s)\} \{1 - \min(d / d_{\max}, c_d)\}^{\mathrm{dil}_m},}{rel_m =
#'   base_m (1 - min(stage / smax, scap)) (1 - min(days / dmax,
#'   dcap))^dil_m,}
#' with \eqn{s} the stage, \eqn{d} the days, and \eqn{\mathrm{dil}_m}{dil_m}
#' 1 for a matrix water dilutes and 0 otherwise. Ties keep the order of
#' `base`.
#'
#' Errors: `base` below 0; `days` or `stage` below 0; `dmax` or `smax`
#' not positive; `dcap` or `scap` outside 0 to 1.
#'
#' @details
#' \strong{Notation.} Matrices \eqn{m} with base reliability
#' \eqn{\mathrm{base}_m}{base_m}; \eqn{s}, \eqn{d} as above.
#'
#' \strong{Algorithm.} Elementwise, then a stable sort by decreasing
#' `rel`.
#'
#' \strong{Assumptions.} The linear capped losses are an ordering device
#' chosen by the user, not estimated from data.
#'
#' @param base The reliability of each matrix in a fresh body: numbers from
#'   0, named by matrix.
#' @param dil Whether water dilutes each matrix: `TRUE` or `FALSE`, one per
#'   matrix.
#' @param days The days the body was submerged: one number from 0 (default 0).
#' @param stage The decomposition stage (0 fresh): one number from 0
#'   (default 0).
#' @param dmax,smax The days and the stage at which the loss reaches its
#'   rate's full scale: positive numbers (defaults 30 and 10).
#' @param dcap,scap The largest losses to dilution and to decomposition:
#'   numbers from 0 to 1 (defaults 0.8 and 0.6).
#' @return A data frame with one row per matrix, the most reliable first:
#'   `matrix` (the names of `base`, or their numbers), `base`, `rel` the
#'   reliability after the losses, `dil`, `rank`.
#' @references
#'   Dinis-Oliveira, R. J., Carvalho, F., Duarte, J. A., Remiao, F.,
#'   Marques, A., Santos, A. and Magalhaes, T. (2010). Collection of
#'   biological samples in forensic toxicology. *Toxicology Mechanisms and
#'   Methods*, 20(7), 363-414. \doi{10.3109/15376516.2010.497976}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' base <- c(vitreous = 0.95, liver = 0.8, femoral = 0.55, heart = 0.35)
#' mtxrel(base, dil = c(FALSE, FALSE, TRUE, TRUE), days = 12, stage = 3)
#' @export
mtxrel <- function(base, dil, days = 0, stage = 0, dmax = 30, dcap = 0.8,
                   smax = 10, scap = 0.6) {
  .Call(C_clab_r_mtxrel, base, dil, days, stage, dmax, dcap, smax, scap)
}
