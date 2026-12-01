#' Capture-recapture estimates of a hidden population
#'
#' How many offenders, victims or incidents no list records, from the
#' overlap of two or three lists (police records, hospital records, a
#' survey). With \eqn{n_1} and \eqn{n_2} on the two lists and \eqn{m} on
#' both, the Lincoln-Petersen estimate \eqn{\hat N = n_1 n_2 / m}{N = n1
#' n2 / m} (Lincoln 1930) assumes the lists are independent; when being on
#' one list changes the odds of being on the other by at most a factor
#' \eqn{\kappa}{kappa} = `kappa`, the truth lies within
#' \eqn{[n_1 n_2 / (\kappa m), \kappa n_1 n_2 / m]}{[n1 n2 / (kappa m),
#' kappa n1 n2 / m]} (`lower`, `upper`), and no data can narrow that box.
#' Chapman's estimate and Seber's standard error are
#' \deqn{\tilde N = \frac{(n_1 + 1)(n_2 + 1)}{m + 1} - 1, \qquad
#'   \mathrm{se} = \sqrt{\frac{(n_1 + 1)(n_2 + 1)(n_1 - m)(n_2 - m)}{(m +
#'   1)^2 (m + 2)}}.}{N = (n1 + 1)(n2 + 1) / (m + 1) - 1, se = sqrt((n1 +
#'   1)(n2 + 1)(n1 - m)(n2 - m) / ((m + 1)^2 (m + 2))).}
#'
#' With three lists the seven observed cells identify the never-listed cell
#' only under an assumption on the three-way interaction of a log-linear
#' model: with none, it is
#' \deqn{\hat m_{000} = \frac{m_{100}\, m_{010}\, m_{001}\, m_{111}}{m_{110}\,
#'   m_{101}\, m_{011}},}{m000 = m100 m010 m001 m111 / (m110 m101 m011),}
#' and a three-way log interaction \eqn{t} multiplies it by
#' \eqn{e^{-t}}{exp(-t)}; `int` gives
#' that sensitivity. The pairwise estimates are given beside it, each at
#' least the number seen on either of its two lists (`floor`). See
#' `proof("crcap")`.
#'
#' Every estimate assumes a closed population (no one joins or leaves
#' between the lists) and that each person is matched correctly across
#' them; the dark number it gives is a model's figure, not a count.
#'
#' @section Setting and notation:
#' A closed population of \eqn{N}{N} (the estimand); two lists of sizes
#' \eqn{n_1, n_2}{n1, n2} with \eqn{m}{m} on both; with three lists,
#' \eqn{m_{abc}}{m_abc} the number on list 1 (\eqn{a = 1}{a = 1}) or not
#' (\eqn{a = 0}{a = 0}), and so on, \eqn{m_{000}}{m000} unobserved;
#' \eqn{\kappa \ge 1}{kappa >= 1} the bound on the odds ratio between the
#' lists; \eqn{t}{t} a three-way log interaction.
#'
#' @section Algorithm:
#' Closed forms: the Lincoln-Petersen and Chapman estimates, Seber's
#' standard error, the bounds by \eqn{\kappa}{kappa}; with three lists
#' the no-three-way-interaction estimate of \eqn{m_{000}}{m000} and its
#' value at each `int`, the total \eqn{\sum m_{abc}}{sum m_abc} plus it,
#' and the pairwise Lincoln-Petersen estimates on the margins (each
#' floored at the number seen on either list). No model is fitted; the
#' three-list estimate is the closed form of the log-linear model's MLE.
#'
#' @param x `c(n1, n2, m)`, the sizes of two lists and their overlap
#'   (named so or in that order), or the seven cells of three lists, named
#'   by membership: `"100"`, `"010"`, `"001"`, `"110"`, `"101"`, `"011"`,
#'   `"111"`. Counts from 0.
#' @param kappa The largest factor by which being on one list changes the
#'   odds of being on the other: one number from 1 (two lists). Default `1`.
#' @param int `NULL` (no `sens`), or three-way log interactions at which
#'   to give the missing cell (three lists).
#' @return An object of class `crcap`, a list: `type` (`"two"` or
#'   `"three"`); `est`, a named vector (two lists: `petersen`, `lower`,
#'   `upper`, `chapman`, `se`, `floor`; three: `observed`, `missing`,
#'   `total`); `pairs` (three lists: `lists`, `n1`, `n2`, `m`, `floor`,
#'   `petersen`, `chapman`) and `sens` (with `int`: `int`, `missing`,
#'   `total`), otherwise `NULL`.
#' @references
#'   Lincoln, F. C. (1930). *Calculating Waterfowl Abundance on the Basis
#'   of Banding Returns*. Circular 118. Washington, DC: United States
#'   Department of Agriculture.
#'
#'   Chapman, D. G. (1951). Some properties of the hypergeometric
#'   distribution with applications to zoological sample censuses.
#'   *University of California Publications in Statistics*, 1, 131-160.
#'
#'   Seber, G. A. F. (1970). The effects of trap response on tag recapture
#'   estimates. *Biometrics*, 26(1), 13-22.
#'   \doi{10.2307/2529040}
#'
#'   Fienberg, S. E. (1972). The multiple recapture census for closed
#'   populations and incomplete 2^k contingency tables. *Biometrika*,
#'   59(3), 591-603. \doi{10.1093/biomet/59.3.591}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' crcap(c(n1 = 500, n2 = 400, m = 80), kappa = 1.5)
#' crcap(c("100" = 120, "010" = 90, "001" = 60, "110" = 30, "101" = 20,
#'         "011" = 15, "111" = 8), int = c(-0.5, 0, 0.5))
#' @export
crcap <- function(x, kappa = 1, int = NULL) {
  structure(.Call(C_clab_r_crcap, x, kappa, int), class = "crcap")
}

#' The dark figure of crime: bounds instead of a point
#'
#' What recorded crime and a victimisation survey together say about the
#' crime that is never recorded, as intervals that hold under stated
#' limits on the errors (Manski 2003).
#'
#' * With a survey rate `v` and a recorded rate `r`, and survey false
#'   positives at most `amax` and false negatives at most `bmax`, the true
#'   rate lies in `[max(r, (v - amax) / (1 - amax)), min(1, v / (1 - bmax))]`
#'   and the dark figure (true minus recorded) in that interval shifted by
#'   `r`. Given `thr`, `brk` is the largest `bmax` under which
#'   the conclusion "the true rate is below `thr`" survives: `1 - v / thr`.
#' * When the survey covers only some offences (type A, `va` of them, `ra`
#'   recorded) and the recorded count of the rest is `rb`, recorded at no
#'   less than `lam` times A's rate, the total and the dark figure have the
#'   bounds in `cmp`.
#' * With `k`, the number of offences in each recorded incident, the
#'   hierarchy rule's arithmetic: one incident in the counts stands for
#'   between 1 and `max(k)` offences.
#'
#' See `proof("dkfig")`.
#'
#' @details
#' \strong{Rates.} Let \eqn{\theta}{theta} be the true victimisation rate,
#' \eqn{v} the survey's rate and \eqn{r} the recorded rate, and assume
#' \eqn{r \le \theta}{r <= theta} (recording never exceeds what happened)
#' and \eqn{v = \theta(1 - \beta) + (1 - \theta)\alpha}{v = theta (1 -
#' beta) + (1 - theta) alpha} with misclassification rates \eqn{0 \le
#' \alpha \le \alpha_{\max}}{0 <= alpha <= amax} and \eqn{0 \le \beta \le
#' \beta_{\max}}{0 <= beta <= bmax}. Then \eqn{\theta}{theta} lies in
#' \deqn{\Big[\max\Big(r, \frac{v - \alpha_{\max}}{1 -
#' \alpha_{\max}}\Big),\ \min\Big(1, \frac{v}{1 -
#' \beta_{\max}}\Big)\Big],}{[max(r, (v - amax) / (1 - amax)), min(1, v /
#' (1 - bmax))],}
#' the outer bounds over the error rates allowed (they are attained at
#' \eqn{\beta = 0, \alpha = \alpha_{\max}}{beta = 0, alpha = amax} and
#' \eqn{\alpha = 0, \beta = \beta_{\max}}{alpha = 0, beta = bmax}), and
#' the dark figure \eqn{\theta - r}{theta - r} in `[lo - r, hi - r]`;
#' `ratio` is `hi / r` (`NA` when \eqn{r = 0}). When the data contradict
#' the assumptions (\eqn{r > v / (1 - \beta_{\max})}{r > v / (1 - bmax)})
#' the set is empty: `lo`, `hi`, `dlo`, `dhi` and `ratio` are then `NaN`
#' for that row and a warning names the rows. `brk` \eqn{= 1 -
#' v/\mathrm{thr}}{= 1 -
#' v / thr} is
#' the supremum of \eqn{\beta_{\max}}{bmax} for which \eqn{v / (1 -
#' \beta_{\max}) < \mathrm{thr}}{v / (1 - bmax) < thr}, so the conclusion
#' \eqn{\theta < \mathrm{thr}}{theta < thr} holds for every smaller
#' \eqn{\beta_{\max}}{bmax}; it does not involve \eqn{r} or
#' \eqn{\alpha_{\max}}{amax}.
#'
#' \strong{Partial coverage.} With \eqn{V_A} = `va` offences of type A in
#' the survey (taken as their true number), \eqn{R_A} = `ra` of them
#' recorded, \eqn{R_B} = `rb` recorded offences of type B and B's
#' recording rate between \eqn{\kappa = \lambda R_A / V_A}{k = lam ra /
#' va} and 1,
#' \deqn{\mathrm{tot} \in \big[V_A + R_B,\ V_A + R_B / \kappa\big], \quad
#' \mathrm{dark} \in \big[V_A - R_A,\ V_A - R_A + R_B(1/\kappa -
#' 1)\big],}{tot in [va + rb, va + rb / k], dark in [va - ra, va - ra + rb
#' (1 / k - 1)],}
#' `width` \eqn{= R_B (1 - \kappa)/\kappa}{= rb (1 - k) / k}, `rate`
#' \eqn{= R_A / V_A}{= ra / va} and `rateup` \eqn{= (R_A + R_B)/(V_A +
#' R_B)}{= (ra + rb) / (va + rb)}, the overall recording rate when every
#' B offence is recorded.
#'
#' \strong{Hierarchy rule.} With \eqn{k_1, \dots, k_n}{k_1, ..., k_n}
#' offences in the \eqn{n} incidents, `offen` \eqn{= \sum k_i}{= sum k_i},
#' `ratio` \eqn{= \bar k}{= mean(k)}, `extra` \eqn{= \bar k - 1}{=
#' mean(k) - 1}, and `lower` \eqn{= n} and `upper` \eqn{= n \max_i
#' k_i}{= n max k_i}: the bounds on the offences that someone who sees
#' only the \eqn{n} counted incidents and the largest \eqn{k} can state.
#'
#' These are bounds, not estimates: no sampling error of \eqn{v} (a
#' survey estimate) is taken into account, and no interval for it is
#' formed. Every value is exact arithmetic on the inputs.
#'
#' @section Setting and notation:
#' \eqn{\theta}{theta}, \eqn{v}{v}, \eqn{r}{r}, \eqn{\alpha, \beta}{alpha,
#' beta} and their bounds, \eqn{V_A, R_A, R_B, \lambda, \kappa}{va, ra, rb,
#' lam, k} and \eqn{k_i}{k_i} as above; each row of `v`, `r` is one
#' population (recycled).
#'
#' @section Algorithm:
#' Element-wise closed forms; the empty set (data against the
#' assumptions) is detected by \eqn{r > v / (1 - \beta_{\max})}{r > v / (1
#' - bmax)} and reported as `NaN` with a warning. No iteration, no sampling.
#'
#' @param v `NULL` (no `bnd`), or the survey's victimisation rates:
#'   numbers from 0 to 1.
#' @param r The recorded rates, needed with `v`: one number or one per
#'   `v`, from 0 to 1.
#' @param amax,bmax The largest false-positive and false-negative rates of
#'   the survey: numbers from 0, with a sum below 1.
#'   Defaults `amax = 0`, `bmax = 0`.
#' @param thr `NULL` (no `brk`), or a threshold above every `v`.
#' @param va,ra,rb `NULL` (no `cmp`), or the survey's offences of the
#'   covered type, the recorded ones of that type (both above 0, `ra` at
#'   most `va`) and the recorded offences of the uncovered type (from 0).
#' @param lam The least ratio of the uncovered type's recording rate to the
#'   covered type's: above 0, at most 1. Default `1`.
#' @param k `NULL` (no `hier`), or the number of offences in each
#'   incident: whole numbers from 1.
#' @return An object of class `dkfig`, a list: `bnd` (with `v`: `v`, `r`,
#'   `lo`, `hi`, `dlo`, `dhi` the dark figure's bounds, `ratio` the upper
#'   bound over the recorded rate, and with `thr` `brk`), `cmp` (with `va`:
#'   `rate` A's recording rate, `rateup`, the total's bounds `totlo`,
#'   `tothi`, the dark figure's `dklo`, `dkhi` and `width`) and `hier`
#'   (with `k`: `incid`, `offen`, `ratio`, `extra`, `lower`, `upper`); the
#'   parts not asked for are `NULL`.
#' @references Manski, C. F. (2003). *Partial Identification of Probability
#'   Distributions*. New York: Springer. \doi{10.1007/b97478}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' dkfig(v = c(0.12, 0.08), r = 0.03, amax = 0.01, bmax = 0.2, thr = 0.15)
#' dkfig(va = 900, ra = 300, rb = 450, lam = 0.5)
#' dkfig(k = c(1, 1, 2, 1, 3))
#' @export
dkfig <- function(
  v = NULL,
  r = NULL,
  amax = 0,
  bmax = 0,
  thr = NULL,
  va = NULL,
  ra = NULL,
  rb = NULL,
  lam = 1,
  k = NULL
) {
  o <- .Call(C_clab_r_dkfig, v, r, amax, bmax, thr, va, ra, rb, lam, k)
  e <- which(is.na(o$bnd$lo))
  if (length(e)) {
    warning(
      "dkfig: `r` exceeds `v / (1 - bmax)` in row(s) ",
      toString(e),
      ": the assumptions contradict the data, the set is empty (NA bounds).",
      call. = FALSE
    )
  }
  structure(o, class = "dkfig")
}

#' @export
print.crcap <- function(x, ...) {
  cat("crcap:", if (x[["type"]] == "two") "two lists" else "three lists", "\n")
  print(x[["est"]])
  if (!is.null(x[["pairs"]])) {
    print(x[["pairs"]], row.names = FALSE)
  }
  if (!is.null(x[["sens"]])) {
    print(x[["sens"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.dkfig <- function(x, ...) {
  cat("dkfig: bounds on the dark figure\n")
  for (p in c("bnd", "cmp", "hier")) {
    if (!is.null(x[[p]])) print(x[[p]])
  }
  invisible(x)
}
