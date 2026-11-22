#' Genotype match probability
#'
#' The chance that an unrelated person from the same population shares a DNA
#' profile, locus by locus and overall. With `theta = 0` this is the product
#' rule (`p^2` for a homozygote, `2pq` for a heterozygote). A positive `theta`
#' applies the Balding-Nichols correction for shared ancestry. That never
#' makes a homozygote match rarer than the product rule says; it can make a
#' heterozygote match rarer when both alleles are common. See
#' `proof("gtmp")`.
#'
#' With \eqn{p} and \eqn{q} the allele frequencies and \eqn{\theta} the
#' coancestry coefficient, the match probability at a locus is
#' \deqn{\frac{[2\theta + (1 - \theta) p]\,[3\theta + (1 - \theta)
#' p]}{(1 + \theta)(1 + 2\theta)}}{[2 theta + (1 - theta) p] [3 theta +
#' (1 - theta) p] / ((1 + theta)(1 + 2 theta))}
#' for a homozygote and
#' \deqn{\frac{2\,[\theta + (1 - \theta) p]\,[\theta + (1 - \theta)
#' q]}{(1 + \theta)(1 + 2\theta)}}{2 [theta + (1 - theta) p] [theta + (1
#' - theta) q] / ((1 + theta)(1 + 2 theta))}
#' for a heterozygote (Balding and Nichols 1994; National Research Council
#' 1996, equations 4.10). The profile's match probability is the product
#' over loci, which assumes the loci independent. Values of
#' \eqn{\theta} from 0.01 to 0.03 are usual for large populations, higher
#' for small or isolated ones.
#'
#' The match probability is the chance of the profile in an unrelated
#' person; it is not the chance that the person who matches is innocent,
#' nor that someone else left the trace (see [lrpost()]).
#'
#' @param p Frequency of the first allele at each locus: numbers above 0 and
#'   at most 1, optionally named by locus, as a numeric vector, a 1-d table, a
#'   list of single numbers or a one-row data frame.
#' @param q Frequency of the second allele at each locus; not read where
#'   `hom` is `TRUE`. Named inputs are matched to `p` by locus name, unnamed
#'   ones by position (only names protect against a mismatch).
#' @param hom `TRUE` where the genotype is homozygous: one value, or one per
#'   locus, matched to `p` by name when both are named.
#' @param theta The coancestry coefficient: one number from 0 up to, not
#'   including, 1.
#' @return A list: `locus`, a data frame with `locus`, `hom` and `mp`;
#'   `log10mp`, the base-10 logarithm of the profile match probability; and
#'   `log10lr`, the same with the sign changed, the weight of a single-source
#'   match against an unrelated alternative.
#'
#'   Errors: a frequency not above 0 and at most 1, two frequencies of a
#'   heterozygote that sum above 1, loci whose names differ, or a `theta`
#'   outside \eqn{[0, 1)}.
#' @references Balding, D. J. and Nichols, R. A. (1994). DNA profile match
#'   probability calculation: how to allow for population stratification,
#'   relatedness, database selection and single bands. *Forensic Science
#'   International*, 64(2-3),
#'   125-140. \doi{10.1016/0379-0738(94)90222-4}
#'
#'   National Research Council (1996). *The Evaluation of Forensic DNA
#'   Evidence*. National Academy Press, Washington, DC. Chapter 4.
#'   \doi{10.17226/5141}
#' @seealso [kinidx()] for relatives, [dbsrch()] for a database trawl.
#' @examples
#' gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
#'      theta = 0.03)
#' @export
gtmp <- function(p, q = NULL, hom = FALSE, theta = 0) {
  .Call(C_clab_r_gtmp, p, q, hom, theta)
}

#' Log-likelihood-ratio cost
#'
#' Scores a set of likelihood ratios against the truth. Ratios from
#' same-source comparisons should be large and ratios from different-source
#' comparisons small. The cost is 1 for a system that always answers 1. It
#' is above 0 for any set of ratios, and tends to 0 as the ratios of a
#' system that separates the two kinds perfectly grow without bound. See
#' `proof("cllr")` and [cllrmin()].
#'
#' With \eqn{N_s} same-source ratios \eqn{\mathrm{LR}_i}{LR_i} and \eqn{N_d}
#' different-source ratios \eqn{\mathrm{LR}_j}{LR_j},
#' \deqn{C_{\mathrm{llr}} = \frac{1}{2} \Big(\frac{1}{N_s} \sum_i
#' \log_2(1 + 1/\mathrm{LR}_i) + \frac{1}{N_d} \sum_j \log_2(1 +
#' \mathrm{LR}_j)\Big).}{Cllr = (1/2) ((1 / N_s) sum_i log2(1 + 1 / LR_i)
#' + (1 / N_d) sum_j log2(1 + LR_j)).}
#' A same-source ratio below 1 or a different-source ratio above 1 adds
#' more than 1 bit; a value above 1 overall means the ratios do worse
#' than reporting 1. [cllrmin()] splits the cost into discrimination and
#' calibration.
#'
#' @param same Likelihood ratios from same-source comparisons: positive
#'   numbers.
#' @param diff Likelihood ratios from different-source comparisons: positive
#'   numbers.
#' @return One number, the cost in bits.
#'
#'   Errors: either set empty, or a ratio that is not a positive number.
#' @references Brummer, N. and du Preez, J. (2006). Application-independent
#'   evaluation of speaker detection. *Computer Speech and Language*, 20(2-3),
#'   230-275. \doi{10.1016/j.csl.2005.08.001}
#' @examples
#' cllr(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#' @export
cllr <- function(same, diff) {
  .Call(C_clab_r_cllr, same, diff)
}

#' Posterior probability from a likelihood ratio
#'
#' Turns a likelihood ratio into the probability of the first hypothesis,
#' which needs a prior. A large ratio with a small prior can still leave that
#' probability low; reading the ratio as the probability is the prosecutor's
#' fallacy. See `proof("lrpost")`.
#'
#' By Bayes' rule in odds form, posterior odds are prior odds times the
#' ratio, so with \eqn{\pi} the prior and \eqn{\mathrm{LR}}{LR} the ratio,
#' \deqn{P = \frac{\pi\,\mathrm{LR}}{\pi\,\mathrm{LR} + 1 - \pi} =
#' \frac{1}{1 + (1 - \pi) / (\pi\,\mathrm{LR})}.}{P = pi LR / (pi LR + 1
#' - pi) = 1 / (1 + (1 - pi) / (pi LR)).}
#' The prior is not a matter for the DNA: it comes from the other
#' evidence, and a court may not let an expert state one.
#'
#' @param lr Likelihood ratios: positive numbers.
#' @param prior The prior probability of the first hypothesis, strictly
#'   between 0 and 1: one value, or one per ratio, matched to `lr` by name
#'   when both are named with unique names.
#' @return The posterior probabilities, one per ratio, between 0 and 1.
#'
#'   Errors: a ratio that is not a positive number; a prior not strictly
#'   between 0 and 1, or of a length neither 1 nor that of `lr`.
#' @references
#'   Thompson, W. C. and Schumann, E. L. (1987). Interpretation of
#'   statistical evidence in criminal trials: the prosecutor's fallacy and
#'   the defense attorney's fallacy. *Law and Human Behavior*, 11(3),
#'   167-187. \doi{10.1007/BF01044641}
#' @seealso [gtmp()], [kinidx()], [dbsrch()].
#' @examples
#' lrpost(lr = 1e6, prior = 1 / 5e6)
#' @export
lrpost <- function(lr, prior) {
  .Call(C_clab_r_lrpost, lr, prior)
}
