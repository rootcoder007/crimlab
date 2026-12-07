#' Probability that an eyewitness identification is accurate
#'
#' Estimates, by maximum likelihood from whether each witness chose someone
#' in a lineup, the probability \eqn{\theta}{theta} that the lineups held
#' the culprit, and from it each witness's probability of an accurate
#' decision, given each witness's classifier probabilities of choosing the
#' target and of not choosing when the target is absent (Liu, Kafadar,
#' Garrett and Yaffe 2020, sec. 21.7).
#'
#' @section Setting and notation:
#' Witnesses \eqn{i = 1, \dots, n}{i = 1, ..., n}, each shown one lineup;
#' \eqn{T = 1}{T = 1} when the lineup holds the culprit (target present,
#' TP) and \eqn{T = 0}{T = 0} when not (TA), with \eqn{\theta = P(T =
#' 1)}{theta = P(T = 1)} the same for all, the unknown. \eqn{x_i = 1}{x_i =
#' 1} when witness \eqn{i}{i} chose someone (target or filler) and 0 when not;
#' this is always observed, \eqn{T}{T} is not. Fixed, known for each
#' witness (in practice from classifiers fitted to experimental data):
#' \eqn{p_{1i} = P(\text{choose target} \mid TP)}{p1_i = P(choose target |
#' TP)}, \eqn{p_{2i} = P(\text{choose filler} \mid TP)}{p2_i = P(choose
#' filler | TP)} and \eqn{a_{1i} = P(\text{no choice} \mid TA)}{a1_i = P(no
#' choice | TA)}. (The handbook's eq. 21.29 writes the third TP probability
#' with a factor \eqn{P(TP)}{P(TP)}; with \eqn{p_1 + p_2 + p_3 = 1}{p1 + p2 +
#' p3 = 1} it is \eqn{P(\text{no choice} \mid TP)}{P(no choice | TP)}, as
#' used here.) An accurate decision is choosing the target when it is
#' present or choosing no one when it is absent.
#'
#' @section Estimator:
#' \deqn{P(x_i = 1) = a_i + b_i \theta, \quad a_i = 1 - a_{1i}, \quad b_i =
#' p_{1i} + p_{2i} + a_{1i} - 1,}{P(x_i = 1) = a_i + b_i theta, a_i = 1 -
#' a1_i, b_i = p1_i + p2_i + a1_i - 1,}
#' \deqn{\ell(\theta) = \sum_{i} x_i \log(a_i + b_i \theta) + (1 - x_i)
#' \log(1 - a_i - b_i \theta),}{l(theta) = sum_i x_i log(a_i + b_i theta) +
#' (1 - x_i) log(1 - a_i - b_i theta),}
#' and \eqn{\hat\theta = \arg\max_{0 \le \theta \le 1}
#' \ell(\theta)}{theta^ = argmax over 0 <= theta <= 1 of l(theta)} (eq.
#' 21.33-21.36). Each term is the logarithm of a linear function, so
#' \eqn{\ell}{l} is concave and the maximum is unique when some \eqn{b_i
#' \ne 0}{b_i != 0}; it is at 0 or 1 when the score
#' \eqn{\ell'(\theta) = \sum_i x_i b_i / (a_i + b_i \theta) - (1 - x_i) b_i
#' / (1 - a_i - b_i \theta)}{l'(theta) = sum_i x_i b_i / (a_i + b_i theta) -
#' (1 - x_i) b_i / (1 - a_i - b_i theta)} does not change sign on
#' \eqn{[0, 1]}{[0, 1]}. Then
#' \deqn{P(\mathrm{Acc}_i) = p_{1i} \hat\theta + a_{1i} (1 -
#' \hat\theta)}{P(Acc_i) = p1_i theta^ + a1_i (1 - theta^)}
#' (eq. 21.32).
#'
#' @section Standard error and interval:
#' `se` is \eqn{(-\ell''(\hat\theta))^{-1/2}}{(-l''(theta^))^(-1/2)}, the
#' observed information, with \eqn{-\ell''(\theta) = \sum_i b_i^2 [x_i /
#' (a_i + b_i \theta)^2 + (1 - x_i) / (1 - a_i - b_i \theta)^2]}{-l''(theta)
#' = sum_i b_i^2 [x_i / (a_i + b_i theta)^2 + (1 - x_i) / (1 - a_i - b_i
#' theta)^2]}; `NA` when \eqn{\hat\theta}{theta^} is 0 or 1. The interval
#' `ci` is the likelihood-ratio interval \eqn{\{\theta \in [0, 1] :
#' 2(\ell(\hat\theta) - \ell(\theta)) \le \chi^2_{1, \mathrm{level}}\}}{{theta
#' in \[0, 1\]: 2 (l(theta^) - l(theta)) <= qchisq(level, 1)}}, its ends found
#' by root finding (tolerance 1e-12), cut at 0 and 1; it is asymptotic
#' (the handbook gives no interval). `acc` carries no interval.
#'
#' @section Algorithm:
#' Bisection on the sign of the score over \eqn{[0, 1]}{[0, 1]} (the score
#' decreases), to an interval width of \eqn{10^{-14}}{1e-14}: O(n) per
#' step, about 50 steps. Witnesses with \eqn{b_i = 0}{b_i = 0} add nothing
#' to the score (their choice carries no information on
#' \eqn{\theta}{theta}).
#'
#' @section Assumptions and what is not done:
#' The witnesses are independent given \eqn{\theta}{theta}, and share one
#' \eqn{\theta}{theta}; the \eqn{p_{1i}, p_{2i}, a_{1i}}{p1_i, p2_i, a1_i} are
#' taken as known, so their own estimation error is not in `se` or `ci`.
#' Fitting the classifiers that give them is left to the user (for example
#' with [lgtreg()]). Whether the chosen person was the target or a filler is
#' not used, as in the handbook (it is not observed in casework). Missing
#' values: refused, or dropped row-wise with `narm = TRUE`.
#'
#' @param x Whether each witness chose someone: `TRUE`/`FALSE` or 1/0.
#' @param p1 Probability of choosing the target when present: one number,
#'   or one per witness, from 0 to 1.
#' @param p2 Probability of choosing a filler when the target is present:
#'   as `p1`, with `p1 + p2` at most 1.
#' @param a1 Probability of choosing no one when the target is absent: as
#'   `p1`.
#' @param level Level of the likelihood-ratio interval for
#'   \eqn{\theta}{theta}: one number strictly between 0 and 1. Default `0.95`.
#' @param narm `TRUE` to drop witnesses with a missing value in any
#'   argument; `FALSE` (the default) refuses them.
#' @return A list:
#'   \item{theta}{\eqn{\hat\theta}{theta^}, the estimated probability that a
#'     lineup holds the culprit.}
#'   \item{se}{Its standard error from the observed information (`NA` at 0
#'     or 1).}
#'   \item{ci}{Named `lo`, `hi`: the likelihood-ratio interval.}
#'   \item{acc}{Each witness's estimated probability of an accurate
#'     decision.}
#'   \item{loglik}{\eqn{\ell(\hat\theta)}{l(theta^)}.}
#'   \item{n}{Witnesses used.}
#'
#'   Errors: probabilities outside 0 to 1 or `p1 + p2` above 1; lengths
#'   other than 1 or the number of witnesses; every \eqn{b_i = 0}{b_i = 0}
#'   (\eqn{\theta}{theta} not identified); a choice of probability 0 for
#'   every \eqn{\theta}{theta}.
#' @references
#'   Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
#'   new statistical approaches to eyewitness evidence. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 499-539. Chapman and Hall/CRC, Boca Raton. Section 21.7.
#'   \doi{10.1201/9780367527709-21}
#' @seealso [lnroc()], [lgtreg()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ewacc(x = rep(c(TRUE, FALSE), 50), p1 = 0.6, p2 = 0.1, a1 = 0.7)
#' @export
ewacc <- function(x, p1, p2, a1, level = 0.95, narm = FALSE) {
  fn <- "ewacc"
  narm <- .ckflag(narm, "narm", fn)
  level <- .cknum(level, "level", fn)
  if (level <= 0 || level >= 1) {
    .ckstop(fn, "`level` must be one number strictly between 0 and 1")
  }
  v <- .ewck(x, list(p1 = p1, p2 = p2, a1 = a1), narm, fn)
  .ewfit(v$x, v$p1, v$p2, v$a1, level, fn)
}

#' The checked arguments of ewacc(): x and the three probabilities, one
#' per witness, rows with missing values dropped under narm.
#' @noRd
.ewck <- function(x, v, narm, fn) {
  if (is.logical(x)) x <- as.numeric(x)
  if (!is.numeric(x) || !length(x)) {
    .ckstop(fn, "`x` must be TRUE or FALSE, or 1 or 0, one per witness")
  }
  n <- length(x)
  for (k in names(v)) {
    y <- v[[k]]
    if (!is.numeric(y) || !(length(y) %in% c(1L, n))) {
      .ckstop(fn, "`%s` must be numbers, one or one per witness (%d)", k, n)
    }
    v[[k]] <- rep_len(as.numeric(y), n)
  }
  ok <- !is.na(x) & !is.na(v$p1) & !is.na(v$p2) & !is.na(v$a1)
  if (!all(ok)) {
    if (!narm) {
      .ckstop(fn, "missing values: give `narm = TRUE` to drop those witnesses")
    }
    x <- x[ok]
    v <- lapply(v, `[`, ok)
  }
  if (!length(x)) .ckstop(fn, "no witnesses left")
  if (!all(x %in% c(0, 1))) .ckstop(fn, "`x` must be 1 or 0, TRUE or FALSE")
  for (k in names(v)) .cknum(v[[k]], k, fn, scalar = FALSE, min = 0, max = 1)
  if (any(v$p1 + v$p2 > 1 + 1e-12)) .ckstop(fn, "`p1 + p2` must be at most 1")
  c(list(x = x), v)
}

#' The fit of ewacc(): maximum by bisection on the score, LR interval.
#' @noRd
.ewfit <- function(x, p1, p2, a1, level, fn) {
  a <- 1 - a1
  b <- p1 + p2 + a1 - 1
  if (all(b == 0)) {
    .ckstop(fn, "every witness has p1 + p2 + a1 = 1: theta is not identified")
  }
  ll <- function(t) {
    p <- a + b * t
    sum(ifelse(x == 1, log(p), log1p(-p)))
  }
  if (!is.finite(ll(0)) && !is.finite(ll(1)) && !is.finite(ll(0.5))) {
    .ckstop(fn, "a witness made a choice of probability 0 for every theta")
  }
  sc <- function(t) {
    p <- a + b * t
    s <- ifelse(x == 1, b / p, -b / (1 - p))
    s <- ifelse(b == 0, 0, s)
    sum(s)
  }
  th <- .ewmax(sc)
  l0 <- ll(th)
  p <- a + b * th
  info <- sum(b^2 * ifelse(x == 1, 1 / p^2, 1 / (1 - p)^2))
  se <- if (th > 0 && th < 1) 1 / sqrt(info) else NA_real_
  q <- stats::qchisq(level, 1)
  dv <- function(t) 2 * (l0 - ll(t)) - q
  list(
    theta = th, se = se,
    ci = c(lo = .ewend(0, th, dv), hi = .ewend(1, th, dv)),
    acc = p1 * th + a1 * (1 - th), loglik = l0, n = length(x)
  )
}

#' The maximum of ewacc() on \[0, 1\]: an end when the score `sc` does not
#' change sign, else bisection on the score to width 1e-14.
#' @keywords internal
#' @noRd
.ewmax <- function(sc) {
  if (sc(0) <= 0) {
    return(0)
  }
  if (sc(1) >= 0) {
    return(1)
  }
  lo <- 0
  hi <- 1
  while (hi - lo > 1e-14) {
    md <- (lo + hi) / 2
    if (sc(md) > 0) lo <- md else hi <- md
  }
  (lo + hi) / 2
}

#' One end of the likelihood-ratio interval of ewacc(): `e` (0 or 1) when
#' the deviance `dv` stays below the cut-off up to it, else the root of
#' `dv` between the maximum `th` and `e`.
#' @keywords internal
#' @noRd
.ewend <- function(e, th, dv) {
  if (e == th || !is.finite(dv(e)) || dv(e) > 0) {
    if (e == th) {
      return(e)
    }
    return(stats::uniroot(function(t) {
      d <- dv(t)
      if (is.finite(d)) d else 1e300
    }, sort(c(th, e)), tol = 1e-12)$root)
  }
  e
}
