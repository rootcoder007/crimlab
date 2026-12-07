#' Posterior on the number of contributors to a DNA mixture
#'
#' The probability of each number of unknown contributors to a mixture,
#' from the alleles seen at every marker, given the profiles of any
#' contributors taken as known, under the model of [mixlr()]: every allele
#' of every contributor is seen, nothing else is, people are unrelated and
#' markers independent. The number of contributors is otherwise an
#' assumption of every mixture ratio; this shows how far the alleles alone
#' constrain it (Dawid and Mortera 2020, section 8.6.1).
#'
#' @section Setting and notation:
#' At marker \eqn{l} the set \eqn{E_l} of alleles seen, with summed
#' frequency \eqn{P_l = \sum_{a \in E_l} p_a}{P_l = sum_(a in E_l) p_a};
#' known contributors \eqn{K} with the alleles \eqn{A_l(K)}; \eqn{U_l = E_l
#' \setminus A_l(K)}{U_l = E_l minus A_l(K)}, the alleles left to explain;
#' \eqn{x} unknown contributors, \eqn{x = x_0, \dots,
#' x_{\max}}{x = x0, ..., xmax}, \eqn{x_0 = 0}{x0 = 0} with known
#' contributors and 1 without; a prior \eqn{\pi(x)}{pi(x)}, uniform by
#' default.
#'
#' @section Estimator:
#' The probability that \eqn{x} unrelated people carry only alleles of
#' \eqn{E_l} and between them all of \eqn{U_l} is, by inclusion and
#' exclusion (Weir et al. 1997),
#' \deqn{P_x(U_l) = \sum_{T \subseteq U_l} (-1)^{|T|} \Big(P_l - \sum_{a
#' \in T} p_a\Big)^{2x},}{P_x(U_l) = sum_(T subset of U_l) (-1)^|T| (P_l -
#' sum_(a in T) p_a)^(2x),}
#' 0 when \eqn{A_l(K) \not\subseteq E_l}{A_l(K) is not a subset of E_l}.
#' The likelihood is \eqn{L(x) = \prod_l P_x(U_l)}{L(x) = prod_l P_x(U_l)}
#' and the posterior
#' \deqn{P(x \mid E) = \frac{\pi(x) L(x)}{\sum_{x'} \pi(x')
#' L(x')}.}{P(x | E) = pi(x) L(x) / sum_x' pi(x') L(x').}
#' Computed on the log scale.
#'
#' @section Algorithm:
#' For each marker and each \eqn{x}, the sum runs over all
#' \eqn{2^{|U_l|}}{2^|U_l|} subsets \eqn{T} (at most 20 alleles to
#' explain, else refused), and \eqn{P_x(U_l) = 0} at once when
#' \eqn{|U_l| > 2x}{|U_l| > 2x}; a sum that rounding leaves below 0 is set
#' to 0. The \eqn{\log_{10}}{log10} likelihoods are added over markers
#' (\eqn{-\infty}{-Inf} for a marker whose known alleles are not all
#' seen), the log prior added, the largest subtracted before
#' exponentiating, and the weights normalised. Nothing is iterated.
#' \eqn{O(\sum_l 2^{|U_l|} |U_l| \cdot x_{\max})}{O(sum_l 2^|U_l| |U_l|
#' xmax)} operations.
#'
#' @section Assumptions and limits:
#' No drop-out, drop-in or peak heights (see [semilr()] and [gmixlr()] for
#' those): a mixture with masked or dropped alleles makes too few
#' contributors look likely. No coancestry. The posterior depends on the
#' prior and on `xmax`.
#'
#' @param mix The alleles seen: a data frame with columns `locus` and
#'   `allele`, one row per allele per marker. Only these markers are used.
#' @param freq The allele frequencies: a data frame with columns `locus`,
#'   `allele` and `freq`; every allele of `mix` must be listed.
#' @param ref `NULL`, or reference profiles: a data frame with columns `id`,
#'   `locus`, `a1` and `a2`.
#' @param known The ids of `ref` taken as contributors (`NULL`: none).
#' @param xmax The largest number of unknown contributors: a whole number
#'   from 1 to 10. Default 4.
#' @param prior `NULL` (uniform) or the prior of \eqn{x_0, \dots,
#'   x_{\max}}{x0, ..., xmax}: non-negative numbers with a positive sum.
#' @return A data frame: `x` (unknowns), `nc` (all contributors),
#'   `log10lik` (\eqn{\log_{10} L(x)}{log10 L(x)}) and `post`.
#'
#'   Errors: an allele of `mix` not in `freq`; a known profile without a
#'   genotype at a marker; more than 20 alleles to explain; every
#'   likelihood 0 (the alleles cannot be explained).
#' @references
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
#'   science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
#'   *Handbook of Forensic Statistics*, chapter 8, section 8.6.1. Chapman
#'   and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-8}
#'
#'   Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I., Walsh, K. A.
#'   J. and Buckleton, J. (1997). Interpreting DNA mixtures. *Journal of
#'   Forensic Sciences*, 42(2), 213-222. \doi{10.1520/JFS14100J}
#' @seealso [mixlr()], [ncntst()], [semilr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' mix <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
#'                   allele = c(14, 15, 16, 17, 16, 17, 18))
#' freq <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
#'                    allele = c(14, 15, 16, 17, 16, 17, 18),
#'                    freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2))
#' ncpost(mix, freq)
#' @export
ncpost <- function(mix, freq, ref = NULL, known = NULL, xmax = 4,
                   prior = NULL) {
  nm <- "ncpost"
  m <- .frmix(mix, freq, nm)
  ref <- .frref(ref, nm)
  known <- .frids(known, ref, "known", nm)
  xmax <- .cknum(xmax, "xmax", nm, min = 1, max = 10, whole = TRUE)
  x <- (if (length(known)) 0 else 1):xmax
  if (is.null(prior)) prior <- rep(1, length(x))
  prior <- .cknum(prior, "prior", nm, scalar = FALSE, min = 0)
  if (length(prior) != length(x) || sum(prior) == 0) {
    .ckstop(nm, "`prior` must have %d values from 0 with a positive sum",
            length(x))
  }
  lc <- names(m[["e"]])
  pu <- vector("list", length(lc))
  pt <- ok <- numeric(length(lc))
  for (i in seq_along(lc)) {
    l <- lc[i]
    e <- m[["e"]][[l]]
    p <- m[["f"]][[l]]
    ka <- unique(unlist(lapply(known, function(k) .frgt(ref, k, l, nm))))
    if (!all(ka %in% e)) next
    u <- setdiff(e, ka)
    if (length(u) > 20L) .ckstop(nm, "more than 20 alleles to explain at %s", l)
    pu[[i]] <- p[u]
    pt[i] <- sum(p[e])
    ok[i] <- 1
  }
  # the likelihoods by inclusion and exclusion (src/rkb.h)
  r <- .Call(C_clab_r_svk, "ncpll", list(pu = pu, pt = pt, ok = ok,
                                          x = as.numeric(x), prior = prior))
  if (all(r$lw == -Inf)) {
    .ckstop(nm, "no number of contributors up to `xmax` explains the alleles")
  }
  data.frame(x = x, nc = x + length(known), log10lik = r$ll, post = r$post)
}
