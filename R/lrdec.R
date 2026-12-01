#' Decision analysis for a likelihood ratio
#'
#' Turns a likelihood ratio and a prior into the decision that maximises
#' expected utility among identification, inconclusive and exclusion, with
#' the utilities of Taroni, Bozza and Biedermann (2020) set by two
#' indifference probabilities, and, given a loss ratio, into the two-action
#' rule "identify when the posterior odds exceed the loss ratio" with the
#' smallest ratio that makes identification the better decision. The prior
#' and the utilities are the decision maker's, not the scientist's: the
#' function shows what follows from them.
#'
#' @section Setting and notation:
#' \eqn{\theta_1}{theta1}: the person of interest is the source;
#' \eqn{\theta_2}{theta2}: an unknown person is. \eqn{\pi = P(\theta_1)}{pi
#' = P(theta1)} is the prior, \eqn{\mathrm{LR}}{LR} the likelihood ratio of
#' the findings \eqn{E}, and the posterior is
#' \deqn{p = P(\theta_1 \mid E) = \frac{\pi\,\mathrm{LR}}{\pi\,\mathrm{LR}
#' + 1 - \pi}}{p = P(theta1 | E) = pi LR / (pi LR + 1 - pi)}
#' (1 when \eqn{\mathrm{LR} = \infty}{LR = Inf}).
#' @section Three decisions:
#' Decisions \eqn{d_1}{d1} identification, \eqn{d_2}{d2} inconclusive,
#' \eqn{d_3}{d3} exclusion, with the utilities of Table 5.3 of Taroni,
#' Bozza and Biedermann (2020) on a (0, 1) scale: \eqn{U(d_1, \theta_1) =
#' U(d_3, \theta_2) = 1}{U(d1, theta1) = U(d3, theta2) = 1}, \eqn{U(d_1,
#' \theta_2) = 0}{U(d1, theta2) = 0}, \eqn{U(d_2, \cdot) = 1 - \alpha}{U(d2,
#' .) = 1 - alpha}, \eqn{U(d_3, \theta_1) = 1 - \alpha^*}{U(d3, theta1) = 1 -
#' alpha*}, where \eqn{\alpha}{alpha} (`alpha`) is the chance of a false
#' identification at which the decision maker is indifferent between that
#' gamble and an inconclusive, and \eqn{\alpha^*}{alpha*} (`astar`) the same
#' for a false exclusion; coherence needs \eqn{0 < \alpha < \alpha^* <
#' 1}{0 < alpha < alpha* < 1}. The expected utilities are
#' \deqn{\mathrm{EU}(d_1) = p, \quad \mathrm{EU}(d_2) = 1 - \alpha, \quad
#' \mathrm{EU}(d_3) = (1 - \alpha^*) p + 1 - p,}{EU(d1) = p, EU(d2) = 1 -
#' alpha, EU(d3) = (1 - alpha*) p + 1 - p,}
#' and the decision is the one with the largest. The transition points in
#' \eqn{p} are \eqn{\alpha / \alpha^*}{alpha / alpha*} (exclusion to
#' inconclusive) and \eqn{1 - \alpha}{1 - alpha} (inconclusive to
#' identification) when \eqn{\alpha/\alpha^* \le 1 - \alpha}{alpha / alpha*
#' <= 1 - alpha}; otherwise inconclusive is never best and the single
#' transition, exclusion to identification, is at \eqn{1/(1 +
#' \alpha^*)}{1 / (1 + alpha*)}. At a tie the decision is inconclusive, then
#' exclusion: the handbook's \eqn{0.25 \le p \le 0.95}{0.25 <= p <= 0.95}
#' for inconclusive at \eqn{\alpha = 0.05}{alpha = 0.05}, \eqn{\alpha^* =
#' 0.2}{alpha* = 0.2}.
#' @section Two decisions and a loss ratio:
#' With a 0-\eqn{l} loss (no loss for a correct decision), identification
#' minimises expected loss iff the posterior odds exceed the loss ratio
#' \eqn{r = L(d_1, \theta_2) / L(d_2, \theta_1)}{r = L(d1, theta2) / L(d2,
#' theta1)} (equations 5.9 to 5.13 there):
#' \deqn{\frac{\pi}{1 - \pi}\,\mathrm{LR} > r \iff \mathrm{LR} >
#' \mathrm{LR}_{\min} = r\,\frac{1 - \pi}{\pi}.}{pi / (1 - pi) LR > r <=>
#' LR > LRmin = r (1 - pi) / pi.}
#' @section Assumptions and limits:
#' Two exhaustive, exclusive propositions; utilities that do not depend on
#' anything but the decision and the truth. No uncertainty in the ratio is
#' carried: pass several values to see how the decision moves.
#'
#' @section Algorithm:
#' Closed forms, ratio by ratio: the posterior, the expected utility of
#' each action and the largest; the threshold ratio from the loss ratio
#' and the prior odds.
#'
#' @param lr Likelihood ratios: numbers from 0 (`Inf` allowed).
#' @param prior The prior probability of the first proposition, strictly
#'   between 0 and 1: one value or one per ratio.
#' @param rl `NULL` (the default) for no two-action rule, or the loss
#'   ratio \eqn{r} of the two-action rule: one
#'   positive number.
#' @param alpha,astar The indifference probabilities: `alpha` that of a
#'   false identification against an inconclusive, `astar` that of a
#'   false exclusion, \eqn{0 < \alpha < \alpha^* < 1}{0 < alpha <
#'   alpha* < 1}. Defaults `alpha = 0.001`, `astar = 0.01`.
#' @return A list of class `lrdec` (plot method: expected utilities
#'   against the posterior, [plot.lrdec()]): `tab`, a data frame with one row
#'   per ratio: `lr`,
#'   `prior`, `post`, `eu1`, `eu2`, `eu3` (expected utilities of
#'   identification, inconclusive, exclusion) and `dec` (`"id"`, `"inc"`,
#'   `"excl"`), and, with `rl`, `lrmin` and `act` (`TRUE` where
#'   identification is the better of the two actions); and `cut`, the
#'   transition points in the posterior: `lo`, `hi` and `mid` (`NA` where
#'   they do not apply).
#'
#'   Errors: values out of range; `alpha` not below `astar`.
#' @references
#'   Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 5, sections 5.2.5-5.2.6 and 5.3.2.1,
#'   Tables 5.3 and 5.4. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-5}
#'
#'   Biedermann, A., Bozza, S. and Taroni, F. (2008). Decision theoretic
#'   properties of forensic identification: underlying logic and argumentative
#'   implications. *Forensic Science International*, 177(2-3), 120-132.
#'   \doi{10.1016/j.forsciint.2007.11.008}
#' @seealso [lrpost()], [lrverb()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lrdec(lr = c(10, 1e4, 1e7), prior = 1e-3)
#' lrdec(lr = 1e5, prior = 1e-3, rl = 100)$tab
#' @export
lrdec <- function(lr, prior, rl = NULL, alpha = 0.001, astar = 0.01) {
  nm <- "lrdec"
  lr <- .frlr(lr, "lr", nm)
  prior <- .cknum(prior, "prior", nm, scalar = FALSE, min = 0, max = 1)
  if (any(prior == 0 | prior == 1)) {
    .ckstop(nm, "`prior` must be strictly between 0 and 1")
  }
  if (!length(prior) %in% c(1L, length(lr))) {
    .ckstop(nm, "`prior` must have length 1 or that of `lr`")
  }
  alpha <- .cknum(alpha, "alpha", nm, min = 0, max = 1)
  astar <- .cknum(astar, "astar", nm, min = 0, max = 1)
  if (!(alpha > 0 && alpha < astar && astar < 1)) {
    .ckstop(nm, "`alpha` and `astar` must satisfy 0 < alpha < astar < 1")
  }
  prior <- rep_len(prior, length(lr))
  post <- ifelse(is.infinite(lr), 1, prior * lr / (prior * lr + 1 - prior))
  eu <- cbind(post, rep(1 - alpha, length(post)), (1 - astar) * post + 1 - post)
  # ties: inconclusive, then exclusion, then identification
  dec <- c("inc", "excl", "id")[max.col(eu[, c(2L, 3L, 1L), drop = FALSE],
                                        "first")]
  tab <- data.frame(lr = lr, prior = prior, post = post, eu1 = eu[, 1L],
                    eu2 = eu[, 2L], eu3 = eu[, 3L], dec = dec)
  if (!is.null(rl)) {
    rl <- .cknum(rl, "rl", nm, positive = TRUE)
    tab[["lrmin"]] <- rl * (1 - prior) / prior
    tab[["act"]] <- prior / (1 - prior) * lr > rl
  }
  lo <- alpha / astar
  cut <- if (lo <= 1 - alpha) {
    c(lo = lo, hi = 1 - alpha, mid = NA)
  } else {
    c(lo = NA, hi = NA, mid = 1 / (1 + astar))
  }
  structure(list(tab = tab, cut = cut), class = "lrdec")
}
