#' Bayesian inspection of a consignment
#'
#' Decides, with a beta prior and a two-action loss, whether the proportion
#' of positive units (for example units holding an illegal drug) in a seized
#' consignment exceeds a threshold, from the number found positive among the
#' units inspected; gives the posterior probabilities of the two
#' propositions, the expected losses before and after the inspection, and
#' the number of units that must be inspected, all of them positive, for the
#' posterior probability of the exceedance to reach a stated level.
#'
#' @section Setting and notation:
#' A consignment of units of which an unknown proportion \eqn{\theta}{theta}
#' is positive. \eqn{n}{n} units are inspected at random, without replacement,
#' and \eqn{z}{z} of them are positive. The two propositions are
#' \eqn{H_1: \theta \le \theta^*}{H1: theta <= thr} and
#' \eqn{H_2: \theta > \theta^*}{H2: theta > thr} (`thr`), the two decisions
#' \eqn{d_1}{d1} (accept \eqn{H_1}{H1}) and \eqn{d_2}{d2} (accept
#' \eqn{H_2}{H2}). A correct decision costs 0; \eqn{l_1}{l1} (`loss[1]`)
#' is the loss of \eqn{d_1}{d1} when \eqn{H_2}{H2} is true and
#' \eqn{l_2}{l2} (`loss[2]`) that of \eqn{d_2}{d2} when \eqn{H_1}{H1} is
#' true (the "0 - l_i" loss of Taroni, Bozza and Biedermann).
#' @section Model:
#' Large consignment (`nc = NULL`): \eqn{\theta \sim \mathrm{Beta}(\alpha,
#' \beta)}{theta ~ Beta(a, b)} a priori (`a`, `b`) and \eqn{z \mid \theta
#' \sim \mathrm{Bin}(n, \theta)}{z | theta ~ Bin(n, theta)}, so that
#' \deqn{\theta \mid z \sim \mathrm{Beta}(\alpha + z, \beta + n - z), \quad
#' P(H_2 \mid z) = 1 - I_{\theta^*}(\alpha + z, \beta + n - z),}{theta | z ~
#' Beta(a + z, b + n - z), P(H2 | z) = 1 - I_thr(a + z, b + n - z),}
#' \eqn{I_x}{I_x} the regularised incomplete beta function (`pbeta`).
#'
#' Consignment of \eqn{N}{N} units (`nc`): \eqn{\theta = X / N}{theta = X / N}
#' with \eqn{X}{X} the number of positive units. The superpopulation
#' proportion has the beta prior, so that the number \eqn{Y}{Y} of positive
#' units among the \eqn{N - n}{N - n} not inspected is, given \eqn{z}{z},
#' beta-binomial:
#' \deqn{P(Y = y \mid z) = \binom{N - n}{y} \frac{B(\alpha + z + y, \beta +
#' n - z + N - n - y)}{B(\alpha + z, \beta + n - z)}, \quad y = 0, \dots,
#' N - n,}{P(Y = y | z) = choose(N - n, y) B(a + z + y, b + n - z + N - n -
#' y) / B(a + z, b + n - z), y = 0, ..., N - n,}
#' and \eqn{P(H_2 \mid z) = P(z + Y > \theta^* N \mid z)}{P(H2 | z) = P(z
#' + Y > thr N | z)}. The prior probabilities are the same expressions
#' with \eqn{n = z = 0}{n = z = 0}. (\eqn{\theta^* N}{thr N} within
#' \eqn{10^{-9}}{1e-9} of a whole number is taken as that number, so that
#' 0.95 x 100 is 95.)
#' @section Expected loss and decision:
#' \deqn{\mathrm{EL}(d_1) = P(H_2) \, l_1, \quad \mathrm{EL}(d_2) = P(H_1)
#' \, l_2;}{EL(d1) = P(H2) l1, EL(d2) = P(H1) l2;}
#' the decision with the smaller expected loss is taken, \eqn{d_1}{d1}
#' exactly when \eqn{P(H_2) < l_2 / (l_1 + l_2)}{P(H2) < l2 / (l1 + l2)}
#' (a tie, \eqn{P(H_2) = l_2 / (l_1 + l_2)}{P(H2) = l2 / (l1 + l2)}, is
#' reported as `"d1"`). `el0` and `dec0` use the prior, `el` and `dec` the
#' posterior. `evpi` is the expected loss of the posterior optimal
#' decision, \eqn{\min_i \mathrm{EL}(d_i)}{min_i EL(d_i)}: what perfect
#' knowledge of \eqn{\theta}{theta} would save, since a correct decision
#' costs 0. `vsi`, the value of the sample information as Taroni, Bozza and
#' Biedermann define it, is \eqn{\min_i \mathrm{EL}_0(d_i) - \min_i
#' \mathrm{EL}(d_i)}{min_i EL0(d_i) - min_i EL(d_i)}; for one realised
#' sample it can be negative (the expected value over samples, EVSI, is not
#' computed).
#' @section Sample size:
#' `nreq` is the smallest \eqn{m \ge 0}{m >= 0} such that, from the prior
#' (not from `z` and `n`), the posterior probability of \eqn{H_2}{H2} after
#' \eqn{m}{m} inspected units all found positive is at least `prob`:
#' \eqn{1 - I_{\theta^*}(\alpha + m, \beta) \ge p}{1 - I_thr(a + m, b) >=
#' prob} for a large consignment, \eqn{P(m + Y_m > \theta^* N) \ge p}{P(m +
#' Y_m > thr N) >= prob} with \eqn{Y_m \sim \mathrm{BetaBin}(N - m, \alpha +
#' m, \beta)}{Y_m ~ BetaBin(N - m, a + m, b)} for \eqn{N}{N} units. Both
#' probabilities increase with \eqn{m}{m}; the search doubles \eqn{m}{m}
#' until the level is reached and then bisects, exact in whole numbers.
#' Under the uniform prior and a large consignment it is the smallest
#' \eqn{m}{m} with \eqn{1 - (\theta^*)^{m + 1} \ge p}{1 - thr^(m + 1) >=
#' prob}: 58 for \eqn{\theta^* = p = 0.95}{thr = prob = 0.95}. For a large
#' consignment and \eqn{\beta}{b} small the level may need more units than
#' \eqn{2^{31}}{2^31}; `nreq` is then `NA`.
#' @section Algorithm:
#' The posterior is \eqn{\mathrm{Beta}(\alpha + z, \beta + n - z)}{Beta(a
#' + z, b + n - z)}; \eqn{P(H_2)}{P(H2)} is the regularised incomplete beta
#' function (`pbeta()`), or for a finite consignment the beta-binomial
#' tail summed term by term over the \eqn{N - n}{N - n} units not
#' inspected. The expected losses and decisions follow in closed form.
#' `nreq`: \eqn{m = 1, 2, 4, \dots}{m = 1, 2, 4, ...} until the level is
#' reached (or \eqn{m}{m} passes \eqn{2^{31}}{2^31}, then `NA`), then
#' bisection on the whole numbers between the last two values.
#'
#' @section Assumptions and what is not done:
#' The inspected units are a simple random sample of the consignment and
#' each is classified without error. The prior is the user's: the decision
#' can change with it, as the worked example shows. Expected values of
#' sample information over the possible outcomes (EVSI, ENVSI), costs of
#' inspection, and sample sizes that allow some negatives are not computed.
#' @section Worked example:
#' Taroni, Bozza and Biedermann (2020, sec. 5.3.2.3): before any
#' inspection, uniform prior, \eqn{\theta^* = 0.95}{thr = 0.95}, \eqn{l_1 =
#' l_2 = 100000}{l1 = l2 = 100000}: \eqn{\mathrm{EL}(d_1) = 5000}{EL(d1) =
#' 5000}, \eqn{\mathrm{EL}(d_2) = 95000}{EL(d2) = 95000}, \eqn{d_1}{d1}; with
#' a Beta(3, 0.3) prior \eqn{P(H_2) = 0.595}{P(H2) = 0.595} ("approximately
#' 0.6"), 59.5K against 40.5K (printed 60K and 40K from the rounded
#' probability), \eqn{d_2}{d2}.
#'
#' @param z Number of inspected units found positive: one whole number from
#'   0 to `n`.
#' @param n Number of units inspected: one whole number, at least 0.
#' @param thr The threshold proportion \eqn{\theta^*}{thr}: one number
#'   strictly between 0 and 1. Default `0.95`.
#' @param a,b Parameters of the beta prior: positive numbers (1 and 1: the
#'   uniform prior). Defaults `a = 1`, `b = 1`.
#' @param loss Two positive numbers: \eqn{l_1}{l1}, the loss of deciding
#'   \eqn{\theta \le \theta^*}{theta <= thr} when it is not, and
#'   \eqn{l_2}{l2}, the loss of deciding \eqn{\theta > \theta^*}{theta >
#'   thr} when it is not. Default `c(1, 1)`.
#' @param nc `NULL` for a large consignment, or the number of units in it: a
#'   whole number, at least 1 and `n` (and at most 1e6).
#' @param prob The level for `nreq`: one number strictly between 0 and 1.
#'   Default `0.95`.
#' @return A list:
#'   \item{prior}{Named numeric `h1`, `h2`: the prior probabilities.}
#'   \item{post}{Named numeric `h1`, `h2`: the posterior probabilities.}
#'   \item{el0}{Named numeric `d1`, `d2`: the prior expected losses.}
#'   \item{el}{Named numeric `d1`, `d2`: the posterior expected losses.}
#'   \item{dec0, dec}{`"d1"` or `"d2"`: the decision before and after the
#'     inspection.}
#'   \item{evpi}{The posterior expected loss of `dec`.}
#'   \item{vsi}{`min(el0) - min(el)`.}
#'   \item{nreq}{The number of all-positive units needed for `prob` (see
#'     Details); `NA` past 2^31 - 1.}
#'
#'   Errors: `z` above `n` or not whole; `thr`, `prob` not strictly between 0
#'   and 1; `a`, `b`, `loss` not positive; `nc` below `n` or above 1e6.
#' @references
#'   Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
#'   of Forensic Statistics*, 103-130. Chapman and Hall/CRC, Boca Raton.
#'   Section 5.3.2.3. \doi{10.1201/9780367527709-5}
#'
#'   Aitken, C. G. G. (1999). Sampling: how big a sample? *Journal of
#'   Forensic Sciences*, 44(4), 750-760. \doi{10.1520/jfs14549j}
#' @seealso [lrpost()], [smlci()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' cnsamp(0, 0, loss = c(1e5, 1e5))
#' cnsamp(0, 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
#' cnsamp(z = 20, n = 20, nc = 200)
#' @export
cnsamp <- function(z, n, thr = 0.95, a = 1, b = 1, loss = c(1, 1),
                   nc = NULL, prob = 0.95) {
  fn <- "cnsamp"
  n <- .cknum(n, "n", fn, min = 0, whole = TRUE)
  z <- .cknum(z, "z", fn, min = 0, whole = TRUE)
  if (z > n) .ckstop(fn, "`z` must be at most `n`")
  thr <- .cnopen(thr, "thr", fn)
  prob <- .cnopen(prob, "prob", fn)
  a <- .cknum(a, "a", fn, positive = TRUE)
  b <- .cknum(b, "b", fn, positive = TRUE)
  loss <- .cknum(loss, "loss", fn, scalar = FALSE, positive = TRUE)
  if (length(loss) != 2L) .ckstop(fn, "`loss` must be two numbers")
  if (!is.null(nc)) {
    nc <- .cknum(nc, "nc", fn, min = 1, max = 1e6, whole = TRUE)
    if (nc < n) .ckstop(fn, "`nc` must be at least `n`")
  }
  p0 <- .cnh2(0, 0, thr, a, b, nc)
  p1 <- .cnh2(z, n, thr, a, b, nc)
  el0 <- c(d1 = p0 * loss[1L], d2 = (1 - p0) * loss[2L])
  el <- c(d1 = p1 * loss[1L], d2 = (1 - p1) * loss[2L])
  dc <- function(e) if (e[["d2"]] < e[["d1"]]) "d2" else "d1"
  list(
    prior = c(h1 = 1 - p0, h2 = p0), post = c(h1 = 1 - p1, h2 = p1),
    el0 = el0, el = el, dec0 = dc(el0), dec = dc(el),
    evpi = min(el), vsi = min(el0) - min(el),
    nreq = .cnreq(thr, a, b, nc, prob)
  )
}

#' One number strictly between 0 and 1.
#' @noRd
.cnopen <- function(x, what, fn) {
  x <- .cknum(x, what, fn)
  if (x <= 0 || x >= 1) {
    .ckstop(fn, "`%s` must be one number strictly between 0 and 1", what)
  }
  x
}

#' P(theta > thr | z of n positive) under Beta(a, b); finite consignment of
#' nc units through the beta-binomial count of positives not inspected.
#' @noRd
.cnh2 <- function(z, n, thr, a, b, nc) {
  if (is.null(nc)) {
    return(stats::pbeta(thr, a + z, b + n - z, lower.tail = FALSE))
  }
  t <- thr * nc
  if (abs(t - round(t)) < 1e-9 * max(1, t)) t <- round(t)
  m <- nc - n
  y <- 0:m
  lp <- lchoose(m, y) + lbeta(a + z + y, b + n - z + m - y) -
    lbeta(a + z, b + n - z)
  p <- exp(lp)
  min(1, sum(p[z + y > t]) / sum(p))
}

#' Smallest m >= 0 with P(H2 | m of m positive) >= prob: doubling, then
#' bisection on whole numbers (the probability increases with m).
#' @noRd
.cnreq <- function(thr, a, b, nc, prob) {
  f <- function(m) .cnh2(m, m, thr, a, b, nc) >= prob
  if (f(0)) {
    return(0)
  }
  top <- if (is.null(nc)) 2^31 - 1 else nc
  hi <- 1
  while (hi < top && !f(hi)) hi <- min(top, 2 * hi)
  if (!f(hi)) {
    return(NA_real_)
  }
  lo <- floor(hi / 2)
  while (hi - lo > 1) {
    md <- floor((lo + hi) / 2)
    if (f(md)) hi <- md else lo <- md
  }
  hi
}
