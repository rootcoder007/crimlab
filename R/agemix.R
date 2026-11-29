# The page below is the first of the PDF manual. The \if{latex} line in
# its description lets the lines of the whole manual stretch where a word
# cannot be broken (a formula in code font, a DOI), so none runs off the
# page; the lint job checks that the first page still carries it.
#' The age-crime curve of a mixture of offender types
#'
#' The aggregate age-crime curve is the share-weighted mean of the curves
#' of latent types (adolescence-limited, life-course persistent, and so
#' on), and one aggregate curve fits many mixtures: the aggregate alone
#' cannot tell one type from several (Moffitt 1993; Gottfredson and
#' Hirschi 1990). What does tell them apart is the covariance of an
#' individual's offending at two ages: with one type it is 0 (given the
#' type, ages are independent), with several it is the covariance across
#' types of their curves at the two ages, which `cov` gives for every pair
#' of ages. With a panel of individuals observed at two ages, the observed
#' covariance and its permutation test say whether one type is enough.
#' \if{latex}{\out{\global\emergencystretch=8em}}
#' See `proof("agemix")`.
#'
#' With \eqn{f_k(a)} the curve of type \eqn{k} at age \eqn{a} and
#' \eqn{w_k} its share (\eqn{\sum_k w_k = 1}{sum_k w_k = 1}), the aggregate
#' curve and the
#' covariance across types are
#' \deqn{\bar f(a) = \sum_k w_k f_k(a), \qquad
#'   C(a, b) = \sum_k w_k \{f_k(a) - \bar f(a)\}\{f_k(b) - \bar f(b)\}.}{
#'   fbar(a) = sum_k w_k f_k(a),
#'   C(a, b) = sum_k w_k (f_k(a) - fbar(a)) (f_k(b) - fbar(b)).}
#' With a panel of \eqn{n} individuals with outcomes \eqn{y_{i1}},
#' \eqn{y_{i2}} at two ages, the observed covariance is
#' \eqn{n^{-1} \sum_i y_{i1} y_{i2} - \bar y_1 \bar y_2}{mean(y1 y2) -
#' mean(y1) mean(y2)} (divisor \eqn{n}). The test permutes the second
#' age's outcomes `nperm` times; `p` is \eqn{(1 + G) / (1 + B)}, with
#' \eqn{B} = `nperm` and \eqn{G} the permutations whose covariance is at
#' least the observed one in absolute value (two-sided).
#'
#' A small `p` says the panel's outcomes at the two ages go together more
#' than one type with independent ages would allow; it does not say how
#' many types there are, nor which person belongs to which.
#'
#' Errors: neither `curves` (with `shares`) nor `panel`; `curves` with no
#' age, more than 30 types, or a value that is not finite; `shares` below
#' 0 or not summing to 1; `ages` not one per row; `panel` not two columns
#' of finite numbers, or fewer than three rows; `nperm` not a whole number
#' from 0; `seed` not `NULL` or a whole number from 0.
#'
#' @param curves `NULL`, or the curves of the types: a numeric matrix or a
#'   data frame, one row per age and one column per type (at most 30).
#' @param shares The share of each type: numbers from 0 that sum to 1.
#' @param ages `NULL` (1, 2, ...) or the age of each row of `curves`.
#' @param panel `NULL`, or the outcomes of individuals at two ages: a
#'   numeric matrix or data frame of two columns, at least three rows.
#' @param nperm The number of permutations of the second age's outcomes for
#'   the panel test: a whole number from 0.
#' @param seed `NULL` (the draws follow [set.seed()]) or a whole number
#'   from 0.
#' @return An object of class `agemix`, a list: `curve` (`age`, `agg` the
#'   aggregate, then the types' curves; with `curves`), `cov` (the
#'   covariance across types between ages, a matrix named by age; with
#'   `curves`) and `panel` (`cov`, `p` the permutation p-value, `NA`
#'   without permutations, `n`, `nperm`; with `panel`); the parts not asked
#'   for are `NULL`.
#' @references
#'   Moffitt, T. E. (1993). Adolescence-limited and life-course-persistent
#'   antisocial behavior: a developmental taxonomy. *Psychological Review*,
#'   100(4), 674-701. \doi{10.1037/0033-295X.100.4.674}
#'
#'   Gottfredson, M. R. and Hirschi, T. (1990). *A General Theory of
#'   Crime*. Stanford, CA: Stanford University Press.
#' @seealso [cumrsk()] for the share of a cohort with a first event.
#' @examples
#' ages <- 12:30
#' al <- dnorm(ages, 17, 2)
#' lcp <- rep(0.08, length(ages))
#' r <- agemix(cbind(al = al, lcp = lcp), c(0.8, 0.2), ages)
#' r$cov["15", "25"]
#' @export
agemix <- function(
  curves = NULL,
  shares = NULL,
  ages = NULL,
  panel = NULL,
  nperm = 2000,
  seed = NULL
) {
  r <- .Call(C_clab_r_agemix, curves, shares, ages, panel, nperm, seed)
  structure(r, class = "agemix")
}

#' Cumulative risk of a first event by age
#'
#' The share of a birth cohort that has had a first arrest, conviction or
#' prison admission by each age, from first events by age and the
#' population: the hazard at each age is the first events over those
#' still without one, and the cumulative risk is one minus the product of
#' the complements (Bonczar 2003; Pettit and Western 2004). With death
#' rates the first events count only among the cohort still alive, and no
#' interval is given.
#'
#' The interval is that of \eqn{\log(-\log S)}{log(-log S)}, with
#' \eqn{S} one less the cumulative risk and Greenwood's variance of
#' \eqn{\log S}{log S}, \eqn{V = \sum h_j / (n_j (1 - h_j))}{V =
#' sum h / (n (1 - h))} over the ages so far (\eqn{h_j}{h} the hazard,
#' \eqn{n_j}{n} those at risk):
#' \deqn{\mathrm{lo} = 1 - S^{\exp(w)}, \qquad \mathrm{hi} = 1 -
#'   S^{\exp(-w)}, \qquad w = \frac{z \sqrt{V}}{\log S},}{lo = 1 -
#'   S^exp(w), hi = 1 - S^exp(-w), w = z sqrt(V) / log S,}
#' with \eqn{z} the normal quantile of `level` (Kalbfleisch and Prentice
#' 2002; `conf.type = "log-log"` of `survival::survfit()`). Unlike the
#' interval on the log scale of \eqn{S} alone, it stays inside
#' \eqn{[0, 1]}: with few events and \eqn{S} near 1 that one gives a
#' lower limit below 0. Before any event (\eqn{S = 1}) the interval is
#' the point 0, and once every one has had an event it is the point 1.
#'
#' At age \eqn{a_j}, with \eqn{e_j} first events and \eqn{N_j} at risk
#' (`atrisk`, or the population \eqn{P_j} times \eqn{1 - F_{j-1}}), the
#' hazard is \eqn{h_j = e_j / N_j} and
#' \deqn{F_j = 1 - S_j, \qquad S_j = \prod_{i \le j} (1 - h_i),}{F_j = 1 -
#'   S_j, S_j = prod_(i <= j) (1 - h_i),}
#' with Greenwood's variance of \eqn{\log S_j}{log S_j},
#' \eqn{V_j = \sum_{i \le j} h_i / \{N_i (1 - h_i)\}}{V_j = sum_(i <= j)
#' h_i / (N_i (1 - h_i))}, the \eqn{V} of the interval above. With death
#' rates \eqn{q_i}, \eqn{F_j =
#' \sum_{i \le j} L_i h_i}{F_j = sum_(i <= j) L_i h_i}, with \eqn{L_1 = 1}
#' and \eqn{L_{i+1} = L_i (1 - h_i - q_i)}{L_(i+1) = L_i (1 - h_i - q_i)}
#' the share alive and without a first event.
#'
#' The cumulative risk is a synthetic-cohort figure: it applies the
#' hazards of one period to a single cohort, and reads as "the share who
#' would have a first event by this age if these rates held".
#'
#' Errors: `age` not increasing or not finite; `ev` below 0; `pop` or
#' `atrisk` not above 0; `dth` not from 0 to below 1; more first events
#' (and deaths) than people at risk at some age; `level` not between 0 and
#' 1.
#'
#' @param age The ages, increasing.
#' @param ev The first events at each age: numbers from 0.
#' @param pop The population at each age: positive numbers.
#' @param atrisk `NULL` (the population less those already with an event)
#'   or the number at risk at each age.
#' @param dth `NULL`, or the death rate at each age, from 0 to below 1.
#' @param level The level of the interval: one number between 0 and 1.
#' @return A data frame of class `cumrsk`: `age`, `hazard`, `atrisk`,
#'   `cumrisk`, `lo`, `hi` (`NA` with death rates). `hazard` and `cumrisk`
#'   are shares from 0 to 1.
#' @references
#'   Bonczar, T. P. (2003). *Prevalence of Imprisonment in the U.S.
#'   Population, 1974-2001*. Bureau of Justice Statistics Special Report,
#'   NCJ 197976. Washington, DC: U.S. Department of Justice.
#'
#'   Greenwood, M. (1926). *The Natural Duration of Cancer*. Reports on
#'   Public Health and Medical Subjects, 33. London: His Majesty's
#'   Stationery Office.
#'
#'   Kalbfleisch, J. D. and Prentice, R. L. (2002). *The Statistical
#'   Analysis of Failure Time Data*, 2nd ed. Hoboken, NJ: Wiley.
#'   \doi{10.1002/9781118032985}
#'
#'   Pettit, B. and Western, B. (2004). Mass imprisonment and the
#'   life course: race and class inequality in U.S. incarceration.
#'   *American Sociological Review*, 69(2), 151-169.
#'   \doi{10.1177/000312240406900201}
#' @seealso [agemix()].
#' @examples
#' cumrsk(18:22, c(120, 100, 80, 60, 40), rep(10000, 5))
#' @export
cumrsk <- function(age, ev, pop, atrisk = NULL, dth = NULL, level = 0.95) {
  r <- .Call(C_clab_r_cumrsk, age, ev, pop, atrisk, dth, level)
  structure(r, class = c("cumrsk", "data.frame"))
}

#' Rates between stages of the justice pipeline
#'
#' Cases moving from one stage to the next (charges to convictions,
#' admissions to releases) take time, so a rate of this period's outflow
#' over this period's inflow mixes cohorts. `jpipe()` divides the
#' numerator summed over a window by the denominator summed over the same
#' window moved back by the lag between the stages.
#'
#' With window \eqn{w} and lag \eqn{\ell}{l}, the rate at period \eqn{t} is
#' \deqn{r_t = \frac{\sum_{s = t - w + 1}^{t} y_s}{\sum_{s = t - \ell - w +
#'   1}^{t - \ell} x_s},}{r_t = sum(y[(t - w + 1):t]) / sum(x[(t - l - w +
#'   1):(t - l)]),}
#' \eqn{y} the later stage (`num`) and \eqn{x} the earlier (`den`),
#' within a group; `NA` until both windows are full, or where the
#' denominator is 0. The rate is a ratio of flows, not the share of one
#' cohort that moved on: it is close to that share only when the lag is
#' right and the flows are steady.
#'
#' Errors: `num` or `den` below 0, or of different lengths; `win` not a
#' whole number from 1; `lag` not a whole number from 0; `grp` not one
#' label per period.
#'
#' @param num The counts of the later stage, in time order: numbers from
#'   0.
#' @param den The counts of the earlier stage: numbers from 0, one per
#'   `num`.
#' @param win The window, in periods: a whole number from 1.
#' @param lag The lag between the stages, in periods: a whole number from
#'   0.
#' @param grp `NULL`, or the group of each period (each group in time
#'   order): labels.
#' @return A data frame of class `jpipe` with one row per period, the
#'   groups in label order: `group`, `index` (the period within its group),
#'   `num` and `den` (the window sums, `NA` until a full window), `rate`.
#' @examples
#' jpipe(num = c(5, 7, 6, 9, 8, 10), den = c(20, 22, 19, 25, 24, 26),
#'       win = 3, lag = 1)
#' @export
jpipe <- function(num, den, win = 12, lag = 0, grp = NULL) {
  r <- .Call(C_clab_r_jpipe, num, den, win, lag, grp)
  structure(r, class = c("jpipe", "data.frame"))
}

#' @export
print.agemix <- function(x, ...) {
  cat("agemix: age-crime curves of a mixture of types\n")
  if (!is.null(x[["curve"]])) {
    print(x[["curve"]], row.names = FALSE)
  }
  if (!is.null(x[["panel"]])) {
    print(x[["panel"]])
  }
  invisible(x)
}

#' @export
print.cumrsk <- function(x, ...) {
  cat("cumrsk: cumulative risk of a first event by age\n")
  print(as.data.frame(unclass(x)), row.names = FALSE)
  invisible(x)
}

#' @export
print.jpipe <- function(x, ...) {
  cat("jpipe: lagged rates between stages\n")
  print(as.data.frame(unclass(x)), row.names = FALSE)
  invisible(x)
}
