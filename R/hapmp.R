#' Match probability of a Y-STR or mitochondrial haplotype
#'
#' The chance that an unrelated man (Y chromosome) or person (mitochondrial
#' DNA) of the same population carries a haplotype seen in the person of
#' interest, from how often it appears in a database, with the coancestry
#' correction of Balding and Nichols. Lineage markers are inherited whole,
#' so loci are not multiplied: the haplotype is counted as one type.
#'
#' @section Setting and notation:
#' A database of \eqn{n} haplotypes holds \eqn{x} copies of haplotype
#' \eqn{A}, the type of the person of interest (the person's own entry not
#' counted). \eqn{\pi_A}{pi_A} is the population proportion of \eqn{A} and
#' \eqn{\theta}{theta} the chance that two haplotypes drawn from the
#' population are identical by descent (for 20 Y-STR loci of order
#' \eqn{10^{-5}}{1e-5}, Weir 2020).
#' @section Estimator:
#' The match probability is equation 11.4 of Weir (2020),
#' \deqn{P(A \mid A) = \theta + (1 - \theta)\,\hat\pi_A,}{P(A | A) = theta +
#' (1 - theta) pi_A,}
#' and the ratio is its reciprocal. `mthd` chooses \eqn{\hat\pi_A}{pi_A}:
#' `"aug"`, the count with the person of interest's haplotype added,
#' \eqn{(x + 1)/(n + 1)}; `"count"`, \eqn{x / n} (needs \eqn{x > 0});
#' `"cp"`, the one-sided upper Clopper-Pearson bound at `level`,
#' \deqn{\hat\pi_A = B^{-1}(\mathrm{level};\ x + 1,\ n - x),}{pi_A =
#' qbeta(level, x + 1, n - x),}
#' the quantile of the beta distribution (\eqn{1 - (1 -
#' \mathrm{level})^{1/n}}{1 - (1 - level)^(1/n)} when \eqn{x = 0}{x = 0};
#' 1 when \eqn{x = n}). The bound is the largest proportion not rejected by
#' the exact binomial test of one side, so the ratio it gives is a lower
#' bound for the ratio at the population proportion with confidence
#' `level`.
#' @section Variance and intervals:
#' None beyond `"cp"`, which is itself the interval end.
#' @section Assumptions:
#' The database is a random sample of the relevant population, and
#' \eqn{\theta}{theta} describes the relationship of the person of interest's
#' lineage to that population. Close paternal (Y) or maternal (mtDNA)
#' relatives share the haplotype by descent and are not covered.
#' @section Edge cases:
#' Inputs are recycled to the longest length. \eqn{x} may be 0 (an unseen
#' haplotype) except with `"count"`. For a haplotype never seen the match
#' probability tends to \eqn{\theta}{theta} as the database grows.
#' @section Relation to other functions:
#' [gtmp()] is the autosomal counterpart, multiplied over loci; [smlci()]
#' gives two-sided intervals for \eqn{x / n}.
#'
#' @section Algorithm:
#' Closed forms case by case; the Clopper-Pearson bound by the beta
#' quantile function (`qbeta`).
#'
#' @param x The number of copies of the haplotype in the database: whole
#'   numbers from 0.
#' @param n The size of the database: whole numbers from 1, not below `x`.
#' @param theta The coancestry coefficient: one number from 0, below 1.
#'   Default `0`.
#' @param mthd `"aug"`, `"count"` or `"cp"`, as in Details. Default `"aug"`.
#' @param level The one-sided confidence level of `"cp"`: one number in (0,
#'   1). Default `0.95`.
#' @return A data frame, one row per case: `x`, `n`, `pi` (the estimate of
#'   \eqn{\pi_A}{pi_A}), `mp` (the match probability), `lr` (its reciprocal)
#'   and `log10lr`.
#'
#'   Errors: counts that are not whole numbers in range; `x` of 0 with
#'   `"count"`; `theta` or `level` out of range.
#' @references
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11, section 11.3.4, equation 11.4. Chapman and
#'   Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-11}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial. *Biometrika*,
#'   26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#' @seealso [gtmp()], [smlci()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' hapmp(x = 0, n = 2e5, theta = 1e-5, mthd = "cp")
#' hapmp(x = c(0, 3), n = 2e5)
#' @export
hapmp <- function(x, n, theta = 0, mthd = c("aug", "count", "cp"),
                  level = 0.95) {
  nm <- "hapmp"
  mthd <- .ckmarg("mthd", nm)
  x <- .cknum(x, "x", nm, scalar = FALSE, min = 0, whole = TRUE)
  n <- .cknum(n, "n", nm, scalar = FALSE, min = 1, whole = TRUE)
  theta <- .cknum(theta, "theta", nm, min = 0, max = 1)
  if (theta == 1) .ckstop(nm, "`theta` must be below 1")
  level <- .cknum(level, "level", nm, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(nm, "`level` must be in (0, 1)")
  k <- max(length(x), length(n))
  if (!all(c(length(x), length(n)) %in% c(1L, k))) {
    .ckstop(nm, "`x` and `n` must have one length, or length 1")
  }
  x <- rep_len(x, k)
  n <- rep_len(n, k)
  if (any(x > n)) .ckstop(nm, "`x` must not be above `n`")
  if (mthd == "count" && any(x == 0)) {
    .ckstop(nm, "`x` must be above 0 with mthd \"count\"")
  }
  p <- switch(
    mthd,
    aug = (x + 1) / (n + 1),
    count = x / n,
    cp = ifelse(x < n, stats::qbeta(level, x + 1, pmax(n - x, 1)), 1)
  )
  mp <- theta + (1 - theta) * p
  data.frame(x = x, n = n, pi = p, mp = mp, lr = 1 / mp,
             log10lr = -log10(mp))
}
