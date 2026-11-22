#' Veil-of-darkness test
#'
#' Compares each group's share of stops made in daylight, when a driver's
#' race can be seen, with its share in darkness, when it cannot. The ratio of
#' the two odds against a reference group is the factor by which visibility
#' changes that group's chance of being stopped; 1 means no change.
#'
#' The ratio identifies the visibility effect only when the mix of drivers on
#' the road is the same in daylight and darkness. `shift` states how much each
#' group's exposure differs between the two, and `adj` is the ratio with that
#' difference taken out. See `proof("vodtst")`.
#'
#' With \eqn{D_g} and \eqn{N_g} the stops of group \eqn{g} in daylight
#' and darkness, \eqn{r} the reference group and \eqn{\sigma_g} = `shift`,
#' \deqn{\mathrm{ratio}_g = \frac{D_g / D_r}{N_g / N_r}, \qquad
#'   \mathrm{adj}_g = \frac{\mathrm{ratio}_g}{\sigma_g / \sigma_r},}{ratio_g
#'   = (D_g / D_r) / (N_g / N_r), adj_g = ratio_g / (shift_g / shift_r),}
#' and `shday`, `shnight` are \eqn{D_g / \sum D} and \eqn{N_g / \sum N}.
#' A ratio above 1 is consistent with the group being stopped more when
#' it can be seen; it is a screen of a pattern of stops, not a finding
#' about any officer or stop.
#'
#' @param day Stops by group in daylight: non-negative numbers, as a numeric
#'   vector, a 1-d table, a list of single numbers or a one-row data frame.
#'   With `night` left out, one table of groups by stops: a matrix, 2-d table
#'   or data frame whose two columns are named `day` and `night`, in either
#'   order (columns are never taken by position).
#' @param night Stops by group in darkness: positive numbers, in the forms of
#'   `day`; named inputs are matched to `day` by name, and an error lists any
#'   group named in one and not the other. Unnamed inputs are matched by
#'   position: only names protect against a mismatch.
#' @param ref The reference group, by name (matched exactly, case included;
#'   a factor by its label) or by position in `day` as given.
#' @param shift `NULL`, or one positive number per group: daylight exposure
#'   over darkness exposure, in the forms of `day`, matched by name.
#' @return A data frame with one row per group, in the order of `day`:
#'   `group`, `ref` (`TRUE` for the reference group), `shday`,
#'   `shnight`, `ratio`, `sign` (the sign of `shday - shnight`)
#'   and, when `shift` is given, `adj`.
#' @references Grogger, J. and Ridgeway, G. (2006). Testing for racial
#'   profiling in traffic stops from behind a veil of darkness. *Journal of
#'   the American Statistical Association*, 101(475), 878-887.
#'   \doi{10.1198/016214506000000168}
#' @examples
#' vodtst(day = c(white = 600, black = 400),
#'        night = c(white = 700, black = 300))
#' # one table of groups by day and night
#' stops <- data.frame(day = c(600, 400), night = c(700, 300),
#'                     row.names = c("white", "black"))
#' vodtst(stops)
#' @export
vodtst <- function(day, night = NULL, ref = 1, shift = NULL) {
  .Call(C_clab_r_vodtst, day, night, ref, shift)
}

#' Risks behind an odds ratio
#'
#' An odds ratio is not a relative risk: it lies further from 1, and by more
#' the more common the outcome. Given the odds ratio, the overall rate of the
#' outcome and the share exposed, this returns the two risks and the relative
#' risk they imply. See `proof("orrisk")`.
#'
#' With \eqn{OR} = `or`, \eqn{q} = `rate` and \eqn{s} = `share`, the
#' risks \eqn{a} (exposed) and \eqn{b} (unexposed) solve
#' \deqn{s a + (1 - s) b = q, \qquad \frac{a / (1 - a)}{b / (1 - b)} =
#'   OR,}{s a + (1 - s) b = q,  (a / (1 - a)) / (b / (1 - b)) = OR,}
#' and `rr` is \eqn{a / b}.
#'
#' @param or The odds ratio: one positive number.
#' @param rate The overall rate of the outcome, strictly between 0 and 1.
#' @param share The exposed share of the population, strictly between 0 and 1.
#' @return A named numeric vector: `exposed` and `unexposed` (the two risks),
#'   `rr` (their ratio) and `or`. A risk closer to 1 than a double can hold
#'   is returned as 1.
#' @examples
#' orrisk(or = 3, rate = 0.4, share = 0.5)
#' @export
orrisk <- function(or, rate, share) {
  .Call(C_clab_r_orrisk, or, rate, share)
}

#' Outcome test
#'
#' The stop rate and the hit rate of a group searched whenever the chance of
#' guilt exceeds a threshold. Hit rates compare averages, not thresholds: two
#' groups held to the same threshold can show different hit rates, and a group
#' held to a lower threshold can show the higher one (infra-marginality). See
#' `proof("outtst")`.
#'
#' With chances of guilt \eqn{q_i}, weights \eqn{w_i} and threshold
#' \eqn{t}, \eqn{\mathrm{stop} = \sum_i w_i 1(q_i > t) / \sum_i w_i}{stop =
#' sum(w 1(q > t)) / sum(w)} and \eqn{\mathrm{hit} = \sum_i w_i q_i 1(q_i >
#' t) / \sum_i w_i 1(q_i > t)}{hit = sum(w q 1(q > t)) / sum(w 1(q > t))}.
#'
#' @param q The chances of guilt in the group: numbers in the interval 0 to 1.
#' @param t The search threshold: one number.
#' @param w `NULL` for equal weights, or one non-negative weight per element
#'   of `q` with a positive total; when both are named with unique names,
#'   `w` is matched to `q` by name.
#' @return A named numeric vector: `stop` (the weighted share searched) and
#'   `hit` (the weighted mean chance of guilt among them; `NaN` when nobody is
#'   searched).
#' @references
#'   Ayres, I. (2002). Outcome tests of racial disparities in police
#'   practices. *Justice Research and Policy*, 4(1-2), 131-142.
#'   \doi{10.3818/JRP.4.1.2002.131}
#'
#'   Simoiu, C., Corbett-Davies, S. and Goel, S. (2017). The problem of
#'   infra-marginality in outcome tests for discrimination. *The Annals of
#'   Applied Statistics*, 11(3), 1193-1216. \doi{10.1214/17-AOAS1058}
#' @examples
#' outtst(q = c(0.1, 0.5, 0.9), t = 0.3)
#' @export
outtst <- function(q, t, w = NULL) {
  .Call(C_clab_r_outtst, q, t, w)
}

#' Benchmark decomposition of a disparity
#'
#' Splits each group's disparity in force per resident, against a reference
#' group, into a disparity in contact per resident times a disparity in force
#' per contact. The split is a product, never a sum. See `proof("dspbm")`.
#'
#' With population \eqn{P_g}, contacts \eqn{C_g} and uses of force
#' \eqn{F_g} of group \eqn{g}, against the reference \eqn{r},
#' \deqn{\underbrace{\frac{F_g / P_g}{F_r / P_r}}_{rd} =
#'   \underbrace{\frac{C_g / P_g}{C_r / P_r}}_{cd} \times
#'   \underbrace{\frac{F_g / C_g}{F_r / C_r}}_{fd}.}{rd = cd x fd: (F_g /
#'   P_g) / (F_r / P_r) = [(C_g / P_g) / (C_r / P_r)] [(F_g / C_g) / (F_r /
#'   C_r)].}
#' Which benchmark (residents, contacts) is right is a question the
#' arithmetic does not settle.
#'
#' @param pop Residents by group: positive numbers, as a numeric vector, a
#'   1-d table, a list of single numbers or a one-row data frame.
#' @param contact Police contacts by group: positive numbers, in the forms of
#'   `pop`; named inputs are matched to `pop` by name, unnamed ones by
#'   position (only names protect against a mismatch).
#' @param force Uses of force by group: positive numbers, in the forms of
#'   `pop`, matched by name.
#' @param ref The reference group, by name (matched exactly, case included;
#'   a factor by its label) or by position in `pop` as given.
#' @return A data frame with one row per group, in the order of `pop`:
#'   `group`, `ref` (`TRUE` for the reference group), `cd` (contact per
#'   resident), `fd` (force per contact) and `rd` (force per resident), each
#'   against the reference group, with `rd = cd * fd`.
#' @examples
#' dspbm(pop = c(a = 9000, b = 1000), contact = c(a = 900, b = 300),
#'       force = c(a = 9, b = 6))
#' @export
dspbm <- function(pop, contact, force, ref = 1) {
  .Call(C_clab_r_dspbm, pop, contact, force, ref)
}

#' Dyadic offending rates
#'
#' Offences by one group against another, as a rate per member of the
#' offending group and as a rate per offender-victim pair exposed. The rate
#' per offender rises with the size of the victim group even when offenders
#' choose victims at random; the rate per pair does not. See
#' `proof("dyadrt")`.
#'
#' With \eqn{y_{ab}} the offences by group \eqn{a} against group \eqn{b},
#' populations \eqn{P_a} and \eqn{P = \sum_a P_a}{P = sum P_a}, the pairs
#' exposed are \eqn{E_{ab} = P_a P_b / P}{E_ab = P_a P_b / P}; the rates are
#' \eqn{y_{ab} / P_a}{y_ab / P_a} per offender and \eqn{y_{ab} /
#' E_{ab}}{y_ab / E_ab} per pair, and `ratio` is the rate per pair over the
#' pooled \eqn{\sum y / \sum E}{sum y / sum E}.
#'
#' @param count A square matrix (or 2-d table) of offence counts, offending
#'   group in rows and victim group in columns: non-negative numbers. When
#'   it names both its rows and its columns, the columns are matched to the
#'   rows by name, and both to `pop` when `pop` is named.
#' @param pop Group sizes: positive numbers, as a numeric vector, a 1-d
#'   table, a list of single numbers or a one-row data frame. Unnamed, they
#'   are taken in the order of the rows: only names protect against a
#'   mismatch.
#' @return A data frame with one row per dyad: `off`, `vic`, `count`,
#'   `rtoff`, `rtpair`, `nulloff` (the rate per offender under random
#'   mixing) and `ratio` (`rtpair` over the pooled pair rate; 1 under
#'   random mixing).
#' @references
#'   O'Brien, R. M. (1987). The interracial nature of violent crimes: a
#'   reexamination. *American Journal of Sociology*, 92(4), 817-835.
#'   \doi{10.1086/228584}
#' @examples
#' pop <- c(a = 800, b = 200)
#' dyadrt(count = outer(pop, pop) / 1000, pop = pop)
#' @export
dyadrt <- function(count, pop) {
  .Call(C_clab_r_dyadrt, count, pop)
}
