# Substances in the body: the one-compartment model of a concentration in
# plasma, and the doses of classic psychedelics in clinical research. The
# command line and the other languages compute the same in C++
# (cli/jtrl.inc).

#' Concentration of a substance in plasma over time
#'
#' The concentration in plasma that the one-compartment model with
#' first-order absorption and elimination gives after one or more doses:
#' an estimate of the average course of a drug in the body, for reading a
#' toxicology report against a timeline or a study's dosing against its
#' measurements. It is not a measurement. The parameters are population
#' averages, people differ widely around them (half-lives and volumes by a
#' factor of two or more between healthy adults in the studies below), and
#' the result is not a basis for a finding about one person without a
#' toxicologist.
#'
#' After a dose \eqn{D} taken at time \eqn{\tau}{tau} by mouth (`route =
#' "oral"`), with bioavailability \eqn{F}, volume of distribution \eqn{V}
#' (litres), absorption rate \eqn{k_a = \ln 2 / t_{1/2,a}}{k_a = ln 2 /
#' t_(1/2,a)} and elimination
#' rate \eqn{k_e = \ln 2 / t_{1/2}}{k_e = ln 2 / t_(1/2)}, the concentration at
#' \eqn{s = t - \tau \ge 0}{s = t - tau >= 0} is Bateman's function
#' \deqn{C(t) = \frac{F D k_a}{V (k_a - k_e)} (e^{-k_e s} - e^{-k_a s}),}{C(t) =
#' ((F D k_a) / (V (k_a - k_e))) (e^(-k_e s) - e^(-k_a s)),}
#' or \eqn{F D k_e s e^{-k_e s} / V} when \eqn{k_a = k_e}; after an
#' intravenous bolus (`"iv"`) it is \eqn{D e^{-k_e s} / V} (Gibaldi and
#' Perrier 1982). Doses add
#' (superposition). \eqn{V} is `vd` times the body weight, or the total
#' volume of the table when it gives one. The area under the curve to
#' infinity is \eqn{\sum F D / (V k_e)}{sum F D / (V k_e)}. The peak is the
#' highest
#' concentration after a dose (found by bisection on the derivative
#' between each dose and the single-dose peak time
#' \eqn{\ln(k_a / k_e) / (k_a - k_e)}{ln(k_a / k_e) / (k_a - k_e)} after it).
#' `tbelow` is the time at
#' which the concentration, falling after the last dose's single-dose
#' peak time, reaches `thr`; `NA` when it is below `thr` there already
#' (it may have crossed `thr` earlier: read `conc`).
#'
#' \strong{Setting and notation.} Doses \eqn{D_j} at times
#' \eqn{\tau_j}{tau_j}, \eqn{j = 1, \dots, J}{j = 1, ..., J}
#' (`dose`, `tdose`); \eqn{F} = `f` (1 for `"iv"`), \eqn{V} the volume in
#' litres, \eqn{k_a}, \eqn{k_e} per hour as above, all fixed (not
#' estimated). By superposition
#' \deqn{C(t) = \sum_{j: \tau_j \le t} c(t - \tau_j; D_j),}{C(t) =
#' sum over the doses with tau_j <= t of c(t - tau_j; D_j),}
#' \eqn{c(s; D)} the single-dose curve above, computed as \eqn{\frac{F D
#' k_a}{V} e^{-k_e s} \frac{-\mathrm{expm1}(-(k_a - k_e)s)}{k_a -
#' k_e}}{(F D k_a / V) exp(-k_e s) (-expm1(-(k_a - k_e) s)) / (k_a - k_e)}
#' so that close rates do not cancel. The single-dose peak time is
#' \eqn{t^* = \log(k_a / k_e) / (k_a - k_e)}{t* = log(k_a / k_e) / (k_a -
#' k_e)} (\eqn{1 / k_e} when \eqn{k_a = k_e}; 0 for `"iv"`); a weight in
#' pounds is multiplied by 0.45359237.
#'
#' \strong{Algorithm.} The peak: in each window from \eqn{\tau_j}{tau_j} to
#' \eqn{\min(\tau_j + t^*, \tau_{j+1})}{min(tau_j + t*, tau_j+1)}, 100
#' bisections on the sign of \eqn{C'(t)} when it is positive at the start
#' and negative at the end, else the window's two ends are candidates;
#' `tmax`, `cmax` are the candidate of highest concentration (the first at
#' a tie). `tbelow`: from \eqn{a = \tau_J + t^*}{a = tau_J + t*} the step
#' \eqn{h} = `thalf` doubles until \eqn{C(a + h) < } `thr`, then 100
#' bisections between \eqn{a} and \eqn{a + h}. Both are accurate to
#' rounding (100 halvings).
#'
#' \strong{Assumptions.} Linear one-compartment kinetics with first-order
#' absorption and elimination, constant over time and the same for every
#' dose; a second compartment, saturable metabolism (MDMA), metabolites
#' and between-person variation are not modelled, so the result is the
#' curve of the average parameters, with no interval.
#'
#' The concentration is in the unit of `dose` per litre: a dose in mg
#' gives mg/L (= \eqn{\mu}{mu}g/mL), in \eqn{\mu}{mu}g gives \eqn{\mu}{mu}g/L
#' (= ng/mL).
#'
#' `sub` fills, from published averages, the parameters not given; a
#' value the sources below do not give is not filled, and the function
#' asks for it. Oral studies estimate the apparent volume \eqn{V/F}; the
#' table pairs it with \eqn{F = 1}, which gives the same curve.
#' * `"psilocin"` (the active form, after oral psilocybin; give the dose
#'   of psilocin, or of psilocybin with `f` for its conversion):
#'   \eqn{t_{1/2}} 1.8 h, the unconjugated psilocin after 25 mg of
#'   psilocybin (Becker et al. 2022, table 2; 1.8, 1.4 and 1.8 h after
#'   15, 25 and 30 mg in Holze et al. 2023; Brown et al. 2017 reported
#'   3 h). `f`, `vd` and `tabs`: not given there.
#' * `"lsd"`: \eqn{t_{1/2}} 2.6 h, \eqn{V/F} 46 L in all (not per kg; the
#'   subjects weighed 68 kg on average) and \eqn{k_a} 1.4 per hour, so
#'   \eqn{t_{1/2,a} = \ln 2 / 1.4}{t_(1/2,a) = ln 2 / 1.4} h: the geometric
#'   means of the one-compartment fit after 100 \eqn{\mu}{mu}g by mouth
#'   (Dolder et al. 2017, table 1).
#' * `"mdma"`: \eqn{t_{1/2}} 6.9 h and \eqn{V/F} 5.5 L/kg after 1.0 mg/kg
#'   by mouth (Kolbrich et al. 2008, tables 2-3); `tabs`: not given (the
#'   analysis had no compartments). MDMA's kinetics are not linear: the
#'   concentration rises more than in proportion to the dose (de la Torre
#'   et al. 2000), which this model does not follow.
#' * `"ketamine"`: \eqn{t_{1/2}} 186 min, the terminal half-life of a
#'   two-compartment fit, and \eqn{F} 0.17 by mouth (0.93 by
#'   intramuscular injection) (Clements, Nimmo and Grant 1982); `vd` and
#'   `tabs`: not given in that abstract.
#'
#' Errors: `t`, `dose` or `tdose` not finite numbers (from 0; `dose`
#' positive), or `dose` neither one value nor one per time of `tdose`;
#' `weight`, `vd`, `tabs`, `thalf` or `thr` not one positive number, `f`
#' not one number above 0 and at most 1; a parameter neither given nor in
#' the table; `weight` missing where the volume is per kilogram; `sub`,
#' `route` or `unit` not one of the choices.
#'
#' @param t The times at which the concentration is wanted, in hours from
#'   the first dose's clock: numbers from 0.
#' @param dose The amount of each dose (any unit of mass): one, or one per
#'   time of `tdose`.
#' @param weight The body weight, in `unit`: one positive number; needed
#'   when the volume is per kilogram.
#' @param sub `NULL` or a substance of the table: `"psilocin"`, `"lsd"`,
#'   `"mdma"` or `"ketamine"`.
#' @param route `"oral"` (first-order absorption, the default) or `"iv"`
#'   (a bolus).
#' @param f The bioavailability: one number above 0 and at most 1; not
#'   used for `"iv"`. `NULL` takes it from the table of `sub`.
#' @param vd The volume of distribution, litres per kilogram; `NULL` takes
#'   it (or the table's total volume) from the table of `sub`.
#' @param tabs The absorption half-life, hours (`"oral"`); `NULL` takes it
#'   from the table of `sub`.
#' @param thalf The elimination half-life, hours; `NULL` takes it from the
#'   table of `sub`.
#' @param tdose The times of the doses, hours: numbers from 0. Default 0,
#'   one dose at the start.
#' @param thr `NULL` or a concentration (unit of `dose` per litre) whose
#'   crossing on the way down is wanted.
#' @inheritParams ebac
#' @return A list: `conc`, a data frame of `t` and `conc`; `tmax` and
#'   `cmax`, the peak; `auc`, the area under the curve to infinity (unit
#'   of `dose` times hours per litre); `tbelow` (`NA` without `thr`); and
#'   `par`, a one-row data frame of the parameters used (`sub`, `route`,
#'   `f`, `vol` in litres, `tabs`, `thalf`).
#' @references
#'   Gibaldi, M. and Perrier, D. (1982). *Pharmacokinetics*, 2nd ed.
#'   Marcel Dekker. ISBN 0-8247-1042-8.
#'
#'   Becker, A. M., Holze, F., Grandinetti, T., Klaiber, A., Toedtli,
#'   V. E., Kolaczynska, K. E., Duthaler, U., Varghese, N., Eckert, A.,
#'   Grünblatt, E. and Liechti, M. E. (2022). Acute effects of psilocybin
#'   after escitalopram or placebo pretreatment in a randomized,
#'   double-blind, placebo-controlled, crossover study in healthy
#'   subjects. *Clinical Pharmacology & Therapeutics*, 111(4), 886-895.
#'   \doi{10.1002/cpt.2487}
#'
#'   Holze, F., Becker, A. M., Kolaczynska, K. E., Duthaler, U. and
#'   Liechti, M. E. (2023). Pharmacokinetics and pharmacodynamics of oral
#'   psilocybin administration in healthy participants. *Clinical
#'   Pharmacology & Therapeutics*, 113(4), 822-831.
#'   \doi{10.1002/cpt.2821}
#'
#'   Brown, R. T., Nicholas, C. R., Cozzi, N. V., Gassman, M. C., Cooper,
#'   K. M., Muller, D., Thomas, C. D., Hetzel, S. J., Henriquez, K. M.,
#'   Ribaudo, A. S. and Hutson, P. R. (2017). Pharmacokinetics of
#'   escalating doses of oral psilocybin in healthy adults. *Clinical
#'   Pharmacokinetics*, 56(12), 1543-1554. \doi{10.1007/s40262-017-0540-6}
#'
#'   Dolder, P. C., Schmid, Y., Steuer, A. E., Kraemer, T., Rentsch,
#'   K. M., Hammann, F. and Liechti, M. E. (2017). Pharmacokinetics and
#'   pharmacodynamics of lysergic acid diethylamide in healthy subjects.
#'   *Clinical Pharmacokinetics*, 56(10), 1219-1230.
#'   \doi{10.1007/s40262-017-0513-9}
#'
#'   Kolbrich, E. A., Goodwin, R. S., Gorelick, D. A., Hayes, R. J.,
#'   Stein, E. A. and Huestis, M. A. (2008). Plasma pharmacokinetics of
#'   3,4-methylenedioxymethamphetamine after controlled oral
#'   administration to young adults. *Therapeutic Drug Monitoring*, 30(3),
#'   320-332. \doi{10.1097/FTD.0b013e3181684fa0}
#'
#'   de la Torre, R., Farré, M., Ortuño, J., Mas, M., Brenneisen, R.,
#'   Roset, P. N., Segura, J. and Camí, J. (2000). Non-linear
#'   pharmacokinetics of MDMA ('ecstasy') in humans. *British Journal of
#'   Clinical Pharmacology*, 49(2), 104-109.
#'   \doi{10.1046/j.1365-2125.2000.00121.x}
#'
#'   Clements, J. A., Nimmo, W. S. and Grant, I. S. (1982).
#'   Bioavailability, pharmacokinetics, and analgesic activity of ketamine
#'   in humans. *Journal of Pharmaceutical Sciences*, 71(5), 539-542.
#'   \doi{10.1002/jps.2600710516}
#' @seealso [psydose()] for the doses of the studies; [ebac()] for blood
#'   alcohol.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 100 micrograms of LSD by mouth: micrograms per litre (ng/mL)
#' p <- pkconc(0:12, 100, sub = "lsd", thr = 0.5)
#' p$cmax
#' p$tbelow
#' # MDMA, 1 mg/kg for 70 kg, a second half dose after 2 hours; the
#' # absorption half-life is not in the table, so it is given
#' pkconc(c(1, 2, 3, 6), c(70, 35), weight = 70, sub = "mdma", tabs = 0.5,
#'        tdose = c(0, 2))$conc
#' # an intravenous bolus of 10 mg, every parameter given
#' pkconc(0:4, 10, weight = 80, route = "iv", vd = 3, thalf = 3)$auc
#' try(pkconc(1, 25, sub = "psilocin"))
#' @export
pkconc <- function(
  t,
  dose,
  weight = NULL,
  sub = NULL,
  route = c("oral", "iv"),
  f = NULL,
  vd = NULL,
  tabs = NULL,
  thalf = NULL,
  tdose = 0,
  thr = NULL,
  unit = c("kg", "lb")
) {
  fn <- "pkconc"
  t <- .cknum(t, "t", fn, scalar = FALSE, min = 0)
  dose <- .cknum(dose, "dose", fn, scalar = FALSE, positive = TRUE)
  tdose <- .cknum(tdose, "tdose", fn, scalar = FALSE, min = 0)
  if (length(dose) != 1L && length(dose) != length(tdose)) {
    .ckstop(fn, "`dose` must hold one value, or one per time of `tdose`")
  }
  route <- .ckmarg("route", fn)
  unit <- .ckmarg("unit", fn)
  p <- .pkpar(sub, route, list(f = f, vd = vd, tabs = tabs, thalf = thalf),
              weight, unit, fn)
  if (!is.null(thr)) {
    thr <- .cknum(thr, "thr", fn, positive = TRUE)
  }
  o <- order(tdose)
  p$td <- tdose[o]
  p$amt <- rep_len(dose, length(tdose))[o]
  pk <- .pkpeak(p)
  list(conc = data.frame(t = t, conc = .pkc(t, p)), tmax = pk[[1L]],
       cmax = pk[[2L]], auc = sum(p$f * p$amt) / (p$vol * p$ke),
       tbelow = if (is.null(thr)) NA_real_ else .pkbelow(p, thr),
       par = data.frame(sub = p$sub, route = route, f = p$f, vol = p$vol,
                        tabs = p$tabs, thalf = p$thalf))
}

#' Doses of classic psychedelics in clinical research
#'
#' The doses of psilocybin and LSD given in published controlled studies,
#' with conversions: a dose per kilogram for a body weight, a fixed dose
#' to milligrams per kilogram, and a mass of dried *Psilocybe* mushrooms
#' to the range of psilocybin it may hold. An aid for reading research and
#' case files: it holds no guidance on use, and the effect of a dose
#' differs between people and settings.
#'
#' The literature checked for this function does not define bands such
#' as "low", "moderate" and "high" in one agreed table, so none is given:
#' each row is a dose a named study gave.
#' * Psilocybin 0.3, 0.45 and 0.6 mg/kg by mouth, and the fixed 25 mg that
#'   their simulation found to approximate the exposure of 0.3 mg/kg
#'   (Brown et al. 2017).
#' * Psilocybin 20 and 30 mg/70 kg (weight-adjusted), and about 25 mg
#'   fixed, in ten studies of 288 participants, where body weight (49 to
#'   113 kg) did not change the subjective effects (Garcia-Romeu et al. 2021).
#' * Psilocybin 15, 25 and 30 mg fixed (Holze et al. 2023).
#' * LSD 25, 50, 100 and 200 \eqn{\mu}{mu}g by mouth (Holze et al. 2021) and
#'   100 and 200 \eqn{\mu}{mu}g (Dolder et al. 2017).
#'
#' Mushrooms: psilocybin and psilocin together ran from 0.1% to nearly 2%
#' of the dry weight across collections of the species in use in the
#' Pacific Northwest (Beug and Bigwood 1982), and in one species varied by
#' a factor of four between harvests of one culture and over ten between
#' collections (Bigwood and Beug 1982). `mush` gives the range at 0.1% and
#' 2%, never a point value: the content of a given mushroom is unknown
#' without analysis.
#'
#' \strong{Notation.} With \eqn{w} the weight in kilograms (pounds times
#' 0.45359237) and \eqn{d} a study's dose, `atwt` \eqn{= d} (fixed),
#' \eqn{d w} (per kg) or \eqn{d w / 70} (per 70 kg), and `perkg` \eqn{=}
#' `atwt` \eqn{/ w}{/ w}; `conv` is `dose` \eqn{/ w}{/ w}; a mass
#' \eqn{g} of dried mushroom gives `lo` \eqn{= 0.001 \times 1000 g}{=
#' 0.001 * 1000 g} and `hi` \eqn{= 0.02 \times 1000 g}{= 0.02 * 1000 g} mg.
#' Nothing is estimated.
#'
#' \strong{Assumptions.} The table holds what the named studies gave; the
#' mushroom range assumes a content between the lowest and highest
#' shares reported (0.1% and 2% of dry weight), which a given sample can
#' fall outside.
#'
#' Errors: `weight` not one positive number, or missing where `dose` asks
#' for it; `dose` or `mush` not positive finite numbers; `unit` not
#' `"kg"` or `"lb"`.
#'
#' @param weight `NULL` or a body weight, in `unit`: adds to the table
#'   the amount each dose comes to for that weight (`atwt`) and per
#'   kilogram (`perkg`).
#' @param dose `NULL` or fixed doses to convert to amounts per kilogram
#'   (any unit; needs `weight`).
#' @param mush `NULL` or masses of dried mushroom in grams.
#' @inheritParams pkconc
#' @return A list: `tab`, the studies' doses (`sub`, `dose`, `unit`,
#'   `basis`: `"fixed"`, `"per kg"` or `"per 70 kg"`; `source`; and with
#'   `weight`, `atwt` and `perkg`); `conv` (with `dose`: `dose`, `perkg`;
#'   else `NULL`); and `mush` (with `mush`: `g`, `lo` and `hi`, milligrams
#'   of psilocybin and psilocin together; else `NULL`).
#' @references
#'   Brown, R. T., Nicholas, C. R., Cozzi, N. V., Gassman, M. C., Cooper,
#'   K. M., Muller, D., Thomas, C. D., Hetzel, S. J., Henriquez, K. M.,
#'   Ribaudo, A. S. and Hutson, P. R. (2017). Pharmacokinetics of
#'   escalating doses of oral psilocybin in healthy adults. *Clinical
#'   Pharmacokinetics*, 56(12), 1543-1554. \doi{10.1007/s40262-017-0540-6}
#'
#'   Garcia-Romeu, A., Barrett, F. S., Carbonaro, T. M., Johnson, M. W.
#'   and Griffiths, R. R. (2021). Optimal dosing for psilocybin
#'   pharmacotherapy: considering weight-adjusted and fixed dosing
#'   approaches. *Journal of Psychopharmacology*, 35(4), 353-361.
#'   \doi{10.1177/0269881121991822}
#'
#'   Holze, F., Becker, A. M., Kolaczynska, K. E., Duthaler, U. and
#'   Liechti, M. E. (2023). Pharmacokinetics and pharmacodynamics of oral
#'   psilocybin administration in healthy participants. *Clinical
#'   Pharmacology & Therapeutics*, 113(4), 822-831.
#'   \doi{10.1002/cpt.2821}
#'
#'   Holze, F., Vizeli, P., Ley, L., Müller, F., Dolder, P., Stocker, M.,
#'   Duthaler, U., Varghese, N., Eckert, A., Borgwardt, S. and Liechti,
#'   M. E. (2021). Acute dose-dependent effects of lysergic acid
#'   diethylamide in a double-blind placebo-controlled study in healthy
#'   subjects. *Neuropsychopharmacology*, 46(3), 537-544.
#'   \doi{10.1038/s41386-020-00883-6}
#'
#'   Dolder, P. C., Schmid, Y., Steuer, A. E., Kraemer, T., Rentsch,
#'   K. M., Hammann, F. and Liechti, M. E. (2017). Pharmacokinetics and
#'   pharmacodynamics of lysergic acid diethylamide in healthy subjects.
#'   *Clinical Pharmacokinetics*, 56(10), 1219-1230.
#'   \doi{10.1007/s40262-017-0513-9}
#'
#'   Beug, M. W. and Bigwood, J. (1982). Psilocybin and psilocin levels in
#'   twenty species from seven genera of wild mushrooms in the Pacific
#'   Northwest, U.S.A. *Journal of Ethnopharmacology*, 5(3), 271-285.
#'   \doi{10.1016/0378-8741(82)90013-7}
#'
#'   Bigwood, J. and Beug, M. W. (1982). Variation of psilocybin and
#'   psilocin levels with repeated flushes (harvests) of mature sporocarps
#'   of *Psilocybe cubensis* (Earle) Singer. *Journal of
#'   Ethnopharmacology*, 5(3), 287-291.
#'   \doi{10.1016/0378-8741(82)90014-9}
#' @seealso [pkconc()] for the concentration over time.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' psydose()$tab
#' psydose(weight = 85)$tab[1:7, ]
#' psydose(weight = 60, dose = 25)$conv
#' psydose(mush = c(1, 3.5))$mush
#' try(psydose(dose = 25))
#' @export
psydose <- function(weight = NULL, dose = NULL, mush = NULL,
                    unit = c("kg", "lb")) {
  fn <- "psydose"
  unit <- .ckmarg("unit", fn)
  tab <- .pkdose()
  w <- if (!is.null(weight)) .pkwt(weight, unit, fn)
  if (!is.null(w)) {
    tab$atwt <- tab$dose * c(1, w, w / 70)[match(tab$basis, c(
      "fixed", "per kg", "per 70 kg"
    ))]
    tab$perkg <- tab$atwt / w
  }
  conv <- NULL
  if (!is.null(dose)) {
    dose <- .cknum(dose, "dose", fn, scalar = FALSE, positive = TRUE)
    if (is.null(w)) {
      .ckstop(fn, "`weight` is needed to convert `dose`")
    }
    conv <- data.frame(dose = dose, perkg = dose / w)
  }
  ms <- NULL
  if (!is.null(mush)) {
    mush <- .cknum(mush, "mush", fn, scalar = FALSE, positive = TRUE)
    ms <- data.frame(g = mush, lo = mush * 1000 * 0.001,
                     hi = mush * 1000 * 0.02)
  }
  list(tab = tab, conv = conv, mush = ms)
}

# The published parameters (NA: not given by the sources of pkconc()):
# f, vd (L/kg), vtot (L), tabs and thalf (h). The volumes of the oral
# studies are V/F, with f = 1.
.pktab <- function() {
  data.frame(
    sub = c("psilocin", "lsd", "mdma", "ketamine"),
    f = c(NA, 1, 1, 0.17),
    vd = c(NA, NA, 5.5, NA),
    vtot = c(NA, 46, NA, NA),
    tabs = c(NA, log(2) / 1.4, NA, NA),
    thalf = c(1.8, 2.6, 6.9, 186 / 60)
  )
}

# The studies' doses of psydose().
.pkdose <- function() {
  b <- "Brown et al. 2017"
  g <- "Garcia-Romeu et al. 2021"
  h <- "Holze et al. 2023"
  data.frame(
    sub = c(rep("psilocybin", 10), rep("lsd", 6)),
    dose = c(0.3, 0.45, 0.6, 25, 20, 30, 25, 15, 25, 30, 25, 50, 100, 200,
             100, 200),
    unit = c(rep("mg", 10), rep("ug", 6)),
    basis = c(rep("per kg", 3), "fixed", "per 70 kg", "per 70 kg",
              rep("fixed", 10)),
    source = c(rep(b, 4), rep(g, 3), rep(h, 3),
               rep("Holze et al. 2021", 4), rep("Dolder et al. 2017", 2))
  )
}

# A body weight in kilograms.
.pkwt <- function(weight, unit, fn) {
  w <- .cknum(weight, "weight", fn, positive = TRUE)
  if (unit == "lb") w * 0.45359237 else w
}

# The model's parameters: those given, else the table's for sub; vol in
# litres, ka and ke per hour, iv.
.pkpar <- function(sub, route, a, weight, unit, fn) {
  tb <- .pktab()
  r <- if (!is.null(sub)) tb[tb$sub == .ckarg(sub, tb$sub, "sub", fn), ]
  iv <- route == "iv"
  miss <- function(nm) {
    if (is.null(r)) .ckstop(fn, "`%s` is needed", nm)
    .ckstop(fn, "`%s` is not in the table for \"%s\": give it", nm, r$sub)
  }
  get <- function(nm) {
    if (!is.null(a[[nm]])) {
      return(.cknum(a[[nm]], nm, fn, positive = TRUE, min = 0,
                    max = if (nm == "f") 1 else Inf))
    }
    v <- if (is.null(r)) NA_real_ else r[[nm]]
    if (is.na(v) && nm != "vd") miss(nm)
    v
  }
  f <- if (iv) 1 else get("f")
  ta <- if (iv) NA_real_ else get("tabs")
  th <- get("thalf")
  vd <- get("vd")
  if (is.na(vd) && !is.null(r) && !is.na(r$vtot)) {
    vol <- r$vtot
  } else {
    if (is.na(vd)) miss("vd")
    if (is.null(weight)) .ckstop(fn, "`weight` is needed with `vd`")
    vol <- vd * .pkwt(weight, unit, fn)
  }
  list(sub = if (is.null(r)) NA_character_ else r$sub, iv = iv, f = f,
       vol = vol, tabs = ta, thalf = th, ka = log(2) / ta, ke = log(2) / th)
}

# The concentration at the times tt (der: its derivative), every dose
# added.
.pkc <- function(tt, p, der = FALSE) {
  out <- numeric(length(tt))
  for (j in seq_along(p$td)) {
    s <- tt - p$td[[j]]
    on <- s >= 0
    s <- s[on]
    c0 <- p$f * p$amt[[j]] / p$vol
    v <- if (p$iv) {
      c0 * exp(-p$ke * s) * (if (der) -p$ke else 1)
    } else {
      # (exp(-ke s) - exp(-ka s)) / (ka - ke) as -exp(-ke s) h, with h =
      # expm1(-(ka - ke) s) / (ka - ke), -s in the limit: no cancellation
      # when the two rates are close
      dk <- p$ka - p$ke
      h <- if (dk == 0) -s else expm1(-dk * s) / dk
      c0 * p$ka * exp(-p$ke * s) * (if (der) p$ka * h + 1 else -h)
    }
    out[on] <- out[on] + v
  }
  out
}

# The time from a dose to the single-dose peak.
.pktm1 <- function(p) {
  if (p$iv) {
    0
  } else if (p$ka == p$ke) {
    1 / p$ke
  } else {
    log1p((p$ka - p$ke) / p$ke) / (p$ka - p$ke)
  }
}

# The peak c(tmax, cmax): in each window from a dose to its single-dose
# peak time (or the next dose), the root of the derivative by 100
# bisections when it changes sign there, else the window's ends.
.pkpeak <- function(p) {
  m1 <- .pktm1(p)
  nd <- length(p$td)
  cand <- unlist(lapply(seq_len(nd), function(j) {
    a <- p$td[[j]]
    b <- if (j < nd) min(a + m1, p$td[[j + 1L]]) else a + m1
    if (!(b > a && .pkc(a, p, TRUE) > 0 && .pkc(b, p, TRUE) < 0)) {
      return(c(a, b))
    }
    for (i in seq_len(100L)) {
      m <- (a + b) / 2
      if (.pkc(m, p, TRUE) > 0) a <- m else b <- m
    }
    (a + b) / 2
  }))
  cv <- .pkc(cand, p)
  k <- which.max(cv)
  c(cand[[k]], cv[[k]])
}

# The time the concentration, falling after the last dose's single-dose
# peak time, reaches thr: the step doubles until below, then 100
# bisections; NA when below thr there already.
.pkbelow <- function(p, thr) {
  a <- p$td[[length(p$td)]] + .pktm1(p)
  if (.pkc(a, p) < thr) {
    return(NA_real_)
  }
  h <- p$thalf
  while (.pkc(a + h, p) >= thr) {
    h <- 2 * h
  }
  b <- a + h
  for (i in seq_len(100L)) {
    m <- (a + b) / 2
    if (.pkc(m, p) >= thr) a <- m else b <- m
  }
  (a + b) / 2
}
