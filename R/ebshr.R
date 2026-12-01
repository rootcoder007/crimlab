#' Empirical-Bayes shrinkage of hot-spot counts
#'
#' The places with the highest counts in one period tend to fall in the
#' next by chance alone: a count `y = theta + e` is a true rate plus noise
#' of variance `v` (for Poisson counts, the mean count, the default). The
#' linear shrinkage estimate `(1 - B) y + B ybar` toward the weighted mean
#' has expected loss `(1 - B)^2 S_e + B^2 S_theta` when the noise has
#' weighted mean 0 and is uncorrelated with the rates, which is smallest at
#' `B* = S_e / (S_e + S_theta)`, where it never exceeds the loss of the raw
#' counts (James and Stein 1961; Efron and Morris 1975). `S_theta` is
#' estimated as the excess of the weighted scatter of `y` over `v` (0 if
#' negative). The predicted fall of a place is `B (y - ybar)`: the size of
#' the regression to the mean a hot-spot programme should expect without
#' doing anything. That `B*` lies in `[0, 1]`, minimises the loss and
#' never does worse than no shrinkage is proved in Lean: see
#' `proof("ebshr")`.
#'
#' With weights \eqn{w_i} (1 by default) and \eqn{W = \sum_i w_i}{W = sum_i
#' w_i}, the
#' estimates are
#' \deqn{\bar y = \frac{1}{W} \sum_i w_i y_i, \qquad S_y = \frac{1}{W}
#'   \sum_i w_i (y_i - \bar y)^2, \qquad \hat S_\theta = \max(S_y - v,
#'   0),}{ybar = sum(w y) / W,  S_y = sum(w (y - ybar)^2) / W,  S_theta =
#'   max(S_y - v, 0),}
#' \eqn{B^* = v / (v + \hat S_\theta)}{B* = v / (v + S_theta)} (0 when both
#' are 0), the shrunk value \eqn{(1 - B) y_i + B \bar y}{(1 - B) y_i + B
#' ybar} and the fall \eqn{B (y_i - \bar y)}{B (y_i - ybar)}, with
#' \eqn{v} = `v` (by default \eqn{\bar y}{ybar}) and \eqn{B} = `b` or
#' \eqn{B^*}{B*}. `S_y` has divisor \eqn{W}, not \eqn{W - 1}. The
#' guarantee that shrinkage does no worse holds at the true variances;
#' with \eqn{\hat S_\theta}{S_theta} estimated from a few places it holds
#' only approximately.
#'
#' The shrunk count is an estimate of a place's underlying rate, not a
#' forecast that it will fall; a place whose count does not fall by `fall`
#' after a programme is not thereby shown to have been helped or harmed.
#'
#' Errors: `y` not finite numbers, or fewer than two; `v` below 0; `w`
#' not one weight from 0 per place, or with a sum of 0; `b` not from 0 to 1.
#'
#' @section Setting and notation:
#' Places \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{y_i = \theta_i +
#' e_i}{y_i = theta_i + e_i}, weights \eqn{w_i}{w_i}; \eqn{S_e}{S_e} the
#' noise variance (`v`) and \eqn{S_\theta}{S_theta} the weighted scatter
#' of the true rates; the symbols above.
#'
#' @section Algorithm:
#' Closed forms in one pass: \eqn{\bar y}{ybar}, \eqn{S_y}{S_y},
#' \eqn{\hat S_\theta}{S_theta}, \eqn{B^*}{B*} (or `b`), the shrunk values
#' and the falls. No iteration.
#'
#' @section Assumptions:
#' The noise has weighted mean 0, equal variance \eqn{v}{v} at every place
#' and is uncorrelated with the rates; with Poisson counts of different
#' means the variance differs by place, which a single \eqn{v}{v} ignores
#' (places with large counts are shrunk too much, small ones too little).
#'
#' @param y The first-period counts (or rates): finite numbers, at least two.
#' @param v `NULL` for the weighted mean of `y` (Poisson noise), or the
#'   noise variance, a number from 0.
#' @param w `NULL` (the default: weight 1 for every place), or one weight
#'   from 0 per place, positive sum.
#' @param b `NULL` for `B*`, or a shrinkage factor from 0 to 1.
#' @return A list of class `ebshr`: `fit`, a named vector: `mean`, `total`
#'   (the weighted scatter of `y`), `noise` (`v`), `signal` (the estimated
#'   variance of the rates), `bstar` and `b` (the factor used); `est`, a
#'   data frame with one row per place: `y`, `shrunk` and `fall`.
#' @references
#'   James, W. and Stein, C. (1961). Estimation with quadratic loss. In
#'   J. Neyman (ed.), *Proceedings of the Fourth Berkeley Symposium on
#'   Mathematical Statistics and Probability*, Vol. 1, 361-379. Berkeley:
#'   University of California Press.
#'
#'   Efron, B. and Morris, C. (1975). Data analysis using Stein's
#'   estimator and its generalizations. *Journal of the American
#'   Statistical Association*, 70(350), 311-319.
#'   \doi{10.1080/01621459.1975.10479864}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(40, 12, 9, 25, 7, 31, 5, 18)
#' s <- ebshr(y)
#' s
#' s$est[which.max(y), ]
#' @export
ebshr <- function(y, v = NULL, w = NULL, b = NULL) {
  .Call(C_clab_r_ebshr, y, v, w, b)
}

#' @export
print.ebshr <- function(x, ...) {
  f <- x[["fit"]]
  cat("ebshr: shrinkage ", format(signif(f[["b"]], 4)), " (B* ",
      format(signif(f[["bstar"]], 4)), ") toward ",
      format(signif(f[["mean"]], 4)), "; signal variance ",
      format(signif(f[["signal"]], 4)), ", noise ",
      format(signif(f[["noise"]], 4)), "\n", sep = "")
  print(x[["est"]], row.names = FALSE)
  invisible(x)
}
