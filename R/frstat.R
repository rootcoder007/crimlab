#' FRStat: the ratio of the two error rates at an observed score
#'
#' The statistic of the U.S. Defense Forensic Science Center (Swofford et
#' al. 2018) for a friction-ridge comparison: at the observed similarity
#' score of a case, the share of same-source (mated) comparisons that score
#' as low or lower (the rate of erroneous exclusion if the score were the
#' threshold) over the share of different-source (non-mated) comparisons
#' that score as high or higher (the rate of erroneous identification).
#' Neumann et al. (2020, sec. 13.6) explain why this ratio of tail
#' probabilities is not a likelihood ratio, nor a score-based likelihood
#' ratio: it is returned with its two rates so that it is not read as one.
#'
#' @section Setting and notation:
#' Calibration scores \eqn{s_1, \dots, s_{N_s}}{s_1, ..., s_Ns} of mated
#' and \eqn{d_1, \dots, d_{N_d}}{d_1, ..., d_Nd} of non-mated pairs, from a
#' design that samples one random pair per comparison (the common-source
#' sampling of sec. 13.4.2.1); a case score \eqn{x}. With `dir = "high"`
#' a larger score means more similar.
#'
#' @section Estimators:
#' \deqn{\mathrm{FRStat}(x) = \frac{\hat P(S \le x \mid
#' \text{mated})}{\hat P(S \ge x \mid \text{non-mated})} =
#' \frac{\mathrm{pex}(x)}{\mathrm{pid}(x)}.}{FRStat(x) = P(S <= x | mated)
#' / P(S >= x | non-mated) = pex(x) / pid(x).}
#' `mthd = "emp"`: the empirical shares, \eqn{\mathrm{pex} = N_s^{-1}
#' \sum_i 1(s_i \le x)}{pex = (1/Ns) sum_i 1(s_i <= x)}, \eqn{\mathrm{pid}
#' = N_d^{-1} \sum_j 1(d_j \ge x)}{pid = (1/Nd) sum_j 1(d_j >= x)}; a
#' ratio with \eqn{\mathrm{pid} = 0}{pid = 0} is `Inf` (0/0 is `NaN`).
#' `mthd = "gauss"`: normal tails with the class means and standard
#' deviations (divisor \eqn{N - 1}), \eqn{\mathrm{pex} = \Phi((x -
#' \hat\mu_s)/\hat\sigma_s)}{pex = Phi((x - mu_s) / sd_s)},
#' \eqn{\mathrm{pid} = 1 - \Phi((x - \hat\mu_d)/\hat\sigma_d)}{pid = 1 -
#' Phi((x - mu_d) / sd_d)}, computed with the upper tail directly so that
#' small rates keep their digits. Swofford et al. fit other parametric
#' families chosen by a Kolmogorov-Smirnov test; Neumann et al. note that
#' such a test does not check the tails that the ratio depends on. With
#' `dir = "low"` (a distance) the inequalities are reversed: \eqn{\hat P(S
#' \ge x \mid \text{mated}) / \hat P(S \le x \mid \text{non-mated})}{P(S
#' >= x | mated) / P(S <= x | non-mated)}.
#'
#' @section Assumptions and what is not done:
#' The calibration pairs represent the case's conditions; the statistic
#' addresses common-source propositions only and takes no account of the
#' rarity of the features of the trace (Neumann et al. 2020, limitations 1
#' to 3). No interval is computed. Ties at \eqn{x} count in both tails.
#'
#' @param x The case scores: finite numbers.
#' @param same,diff Calibration scores of mated and non-mated pairs: finite
#'   numbers, at least two each.
#' @param mthd `"emp"` (empirical tails) or `"gauss"` (normal tails).
#'   Default `"emp"`.
#' @param dir `"high"` (larger scores more similar) or `"low"` (a
#'   distance). Default `"high"`.
#' @return A data frame, one row per case score: `x`, `pex` (the rate of
#'   erroneous exclusion), `pid` (the rate of erroneous identification),
#'   `ratio` and `log10ratio`.
#'
#'   Errors: non-finite scores; fewer than two scores in a class; with
#'   `"gauss"`, a class whose scores do not vary.
#' @references
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 13, section 13.6. Chapman and Hall/CRC, Boca
#'   Raton. ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-13}
#'
#'   Swofford, H. J., Koertner, A. J., Zemp, F., Ausdemore, M., Liu, A. and
#'   Salyards, M. J. (2018). A method for the statistical interpretation of
#'   friction ridge skin impression evidence: method development and
#'   validation. *Forensic Science International*, 287, 113-126.
#'   \doi{10.1016/j.forsciint.2018.03.043}
#' @seealso [scrlr()] (score-based likelihood ratios), [detcrv()], [bbxerr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' s <- rnorm(200, 2)
#' d <- rnorm(500, -1)
#' frstat(c(0, 1, 2), s, d)
#' frstat(c(0, 1, 2), s, d, "gauss")
#' @export
frstat <- function(x, same, diff, mthd = c("emp", "gauss"),
                   dir = c("high", "low")) {
  fn <- "frstat"
  mthd <- .ckmarg("mthd", fn)
  dir <- .ckmarg("dir", fn)
  x <- .cknum(x, "x", fn, scalar = FALSE)
  same <- .cknum(same, "same", fn, scalar = FALSE)
  diff <- .cknum(diff, "diff", fn, scalar = FALSE)
  if (length(same) < 2L || length(diff) < 2L) {
    .ckstop(fn, "`same` and `diff` must have at least two scores each")
  }
  lo <- dir == "high"
  if (mthd == "emp") {
    r <- .Call(C_clab_r_svk, "frsek",
               list(x = as.double(x), same = as.double(same),
                    diff = as.double(diff), lo = lo))
    pex <- r$pex
    pid <- r$pid
  } else {
    ss <- stats::sd(same)
    sd0 <- stats::sd(diff)
    if (ss == 0 || sd0 == 0) {
      .ckstop(fn, "with mthd = \"gauss\" the scores of each class must vary")
    }
    pex <- stats::pnorm(x, mean(same), ss, lower.tail = lo)
    pid <- stats::pnorm(x, mean(diff), sd0, lower.tail = !lo)
  }
  r <- pex / pid
  data.frame(x = x, pex = pex, pid = pid, ratio = r, log10ratio = log10(r))
}
