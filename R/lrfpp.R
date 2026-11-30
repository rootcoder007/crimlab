#' Likelihood ratio of a reported match with a laboratory error rate
#'
#' The weight of a reported DNA match when the laboratory can report a match
#' that is not there (a false positive, from contamination, a sample switch
#' or a misreading) and can miss one that is (a false negative). A false
#' positive probability far above the match probability caps the ratio near
#' its reciprocal, whatever the match probability: with a match probability
#' of one in a billion and a false positive probability of one in a
#' thousand the ratio is about 1000, not a billion.
#'
#' @section Setting and notation:
#' \eqn{H_p}{Hp}: the person of interest is the source of the trace;
#' \eqn{H_d}{Hd}: an unknown, unrelated person is. \eqn{R} is the event that
#' the laboratory reports a match. \eqn{m} is the match probability (the
#' chance that the true source's profile is the same as the person of
#' interest's under \eqn{H_d}{Hd}, as [gtmp()] gives it), \eqn{f =
#' P(R \mid \text{profiles differ})}{f = P(R | profiles differ)} the false
#' positive probability and \eqn{f_n = 1 - P(R \mid \text{profiles
#' agree})}{fn = 1 - P(R | profiles agree)} the false negative probability.
#' All three are fixed numbers given by the user.
#' @section Estimator:
#' Under \eqn{H_p}{Hp} the profiles agree, so \eqn{P(R \mid H_p) = 1 -
#' f_n}{P(R | Hp) = 1 - fn}. Under \eqn{H_d}{Hd} the profiles agree with
#' chance \eqn{m} and the match is then reported with chance \eqn{1 - f_n},
#' or they differ and a match is reported falsely with chance \eqn{f}:
#' \deqn{\mathrm{LR} = \frac{P(R \mid H_p)}{P(R \mid H_d)} = \frac{1 -
#' f_n}{m (1 - f_n) + f (1 - m)}.}{LR = P(R | Hp) / P(R | Hd) = (1 - fn) /
#' (m (1 - fn) + f (1 - m)).}
#' With \eqn{f_n = 0}{fn = 0} this is \eqn{1 / (m + f(1 - m))}{1 / (m + f (1
#' - m))} of Thompson, Taroni and Aitken (2003); the ratio never exceeds
#' \eqn{(1 - f_n) / (f (1 - m))}{(1 - fn) / (f (1 - m))} and, as \eqn{m \to
#' 0}{m -> 0}, tends to \eqn{(1 - f_n)/f}{(1 - fn) / f}.
#' @section Variance and intervals:
#' None: the inputs are taken as known. To carry the uncertainty of an error
#' rate estimated from a proficiency or black-box study, pass the ends of its
#' interval (from [bbxerr()] or [smlci()]) as further values of `f`: the
#' ratio decreases in \eqn{f}, so the upper end of \eqn{f} gives the lower
#' end of the ratio.
#' @section Assumptions:
#' The false positive probability applies to this case (proficiency results
#' need not); a false positive is equally likely whatever the true source's
#' profile; the reported match and the coincidental match are the only
#' routes to \eqn{R}; relatives of the person of interest are not among the
#' alternatives.
#' @section Edge cases:
#' Inputs are recycled to the longest; each must have length 1 or that
#' length. \eqn{m} must be above 0 (a match probability of 0 is no
#' probability), \eqn{f} and \eqn{f_n}{fn} below 1, so the denominator is
#' positive. With \eqn{f = 0}{f = 0} the result is \eqn{1/m}.
#' @section Relation to other functions:
#' [gtmp()] gives \eqn{m} and its reciprocal, the ratio with \eqn{f = 0}{f =
#' 0}; [lrpost()] turns the ratio into a posterior probability.
#'
#' @section Algorithm:
#' The closed form above, element by element (arguments recycled).
#'
#' @section Assumptions:
#' A false positive probability that is the same for every case of the
#' laboratory, independent of the profiles' match; its value is an input
#' (from proficiency tests, say), and its uncertainty is not carried.
#'
#' @param m The match probability: numbers above 0, at most 1.
#' @param f The false positive probability: numbers from 0, below 1.
#' @param fn The false negative probability: numbers from 0, below 1.
#'   Default `0`.
#' @return A data frame, one row per case: `m`, `f`, `fn`, `lr` and
#'   `log10lr`.
#'
#'   Errors: an input that is not numbers in its range, or of a length other
#'   than 1 and the longest.
#' @references
#'   Thompson, W. C., Taroni, F. and Aitken, C. G. G. (2003). How the
#'   probability of a false positive affects the value of DNA evidence.
#'   *Journal of Forensic Sciences*, 48(1), 47-54. \doi{10.1520/JFS2001171}
#'
#'   Aitken, C. and Taroni, F. (2020). The history of forensic inference and
#'   statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
#'   H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1,
#'   section 1.8.3. Chapman and Hall/CRC, Boca Raton.
#' @seealso [gtmp()], [bbxerr()], [lrpost()].
#' @examples
#' lrfpp(m = 1e-9, f = c(0, 1e-4, 1e-3))
#' @export
lrfpp <- function(m, f, fn = 0) {
  nm <- "lrfpp"
  m <- .cknum(m, "m", nm, scalar = FALSE, min = 0, max = 1)
  if (any(m == 0)) .ckstop(nm, "`m` must be above 0")
  f <- .cknum(f, "f", nm, scalar = FALSE, min = 0, max = 1)
  fn <- .cknum(fn, "fn", nm, scalar = FALSE, min = 0, max = 1)
  if (any(f == 1)) .ckstop(nm, "`f` must be below 1")
  if (any(fn == 1)) .ckstop(nm, "`fn` must be below 1")
  k <- max(length(m), length(f), length(fn))
  if (!all(c(length(m), length(f), length(fn)) %in% c(1L, k))) {
    .ckstop(nm, "`m`, `f` and `fn` must have one length, or length 1")
  }
  m <- rep_len(m, k)
  f <- rep_len(f, k)
  fn <- rep_len(fn, k)
  lr <- (1 - fn) / (m * (1 - fn) + f * (1 - m))
  data.frame(m = m, f = f, fn = fn, lr = lr, log10lr = log10(lr))
}
