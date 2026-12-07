#' Non-contributor test of a mixture likelihood ratio
#'
#' How often an unrelated person who did not contribute to a DNA mixture
#' would get a likelihood ratio at least as large as the person of
#' interest's: the person of interest is replaced by people drawn from the
#' population, and the share whose ratio reaches the observed one is the
#' tail probability \eqn{P(\mathrm{LR} \ge \mathrm{LR}_{\mathrm{POI}} \mid
#' H_d)}{P(LR >= LR_POI | Hd)} (Gill and Haned 2013; Weir 2020, section
#' 11.2; Kaye 2020, section 10.3.3). Under the model of [mixlr()] the
#' distribution is computed exactly when it is small enough, by simulation
#' otherwise.
#'
#' @section Setting and notation:
#' At marker \eqn{l}: alleles seen \eqn{E_l}, summed frequency \eqn{P_l};
#' undisputed known contributors \eqn{K} with alleles \eqn{A_l(K)}; the
#' person of interest \eqn{G}. \eqn{H_p}{Hp}: \eqn{K}, \eqn{G} and
#' \eqn{x_p}{xp} unknowns; \eqn{H_d}{Hd}: \eqn{K} and \eqn{x_d}{xd}
#' unknowns. With \eqn{P_x(U)} as in [mixlr()] and [ncpost()],
#' \deqn{\mathrm{LR}_l(g) = \frac{P_{x_p}(E_l \setminus (A_l(K) \cup
#' g))}{P_{x_d}(E_l \setminus A_l(K))}\, 1\{A_l(K) \cup g \subseteq
#' E_l\},}{LR_l(g) = P_xp(E_l minus (A_l(K) and g)) / P_xd(E_l minus A_l(K))
#' times 1(A_l(K) and g within E_l),}
#' and \eqn{\mathrm{LR}(g) = \prod_l \mathrm{LR}_l(g_l)}{LR(g) = prod_l
#' LR_l(g_l)}. The test statistic is \eqn{\mathrm{LR}_{\mathrm{POI}} =
#' \mathrm{LR}(G)}{LR_POI = LR(G)}, and its reference distribution that of
#' \eqn{\mathrm{LR}(g)}{LR(g)} for a random unrelated genotype \eqn{g}, drawn in
#' Hardy-Weinberg proportions independently across markers.
#'
#' @section Test:
#' \deqn{p = P\{\mathrm{LR}(g) \ge \mathrm{LR}_{\mathrm{POI}}\},}{p =
#' P(LR(g) >= LR_POI),}
#' one-sided, ties counted (a relative tolerance of \eqn{10^{-9}}{1e-9}).
#' The bound \eqn{p \le 1/\mathrm{LR}_{\mathrm{POI}}}{p <= 1 / LR_POI}
#' holds whenever \eqn{E[\mathrm{LR}(g)] \le 1}{E[LR(g)] <= 1} (Markov's
#' inequality), in particular when \eqn{x_d = x_p + 1}{xd = xp + 1}, where
#' \eqn{E[\mathrm{LR}(g)] = 1}{E[LR(g)] = 1} exactly; `mean` reports
#' \eqn{E[\mathrm{LR}(g)] = \prod_l E[\mathrm{LR}_l]}{E[LR(g)] = prod_l
#' E[LR_l]}, exact. Method `"exact"`: when the product over markers of the
#' numbers of genotypes with a positive ratio is at most `emax`, every
#' combination is enumerated and \eqn{p} is exact (`lo = hi = p`). Method
#' `"sim"`: `nsim` genotypes are drawn, marker by marker by the inverse of
#' the distribution function over the genotypes of positive ratio (alleles
#' in order of first appearance in `mix`, genotypes \eqn{(i, j)}, \eqn{i \le
#' j}{i <= j}, by \eqn{i} then \eqn{j}) and then all others, from the
#' uniforms of [cunif()] at `seed` (draw \eqn{s}, marker \eqn{l} uses the
#' \eqn{((s - 1)L + l)}-th), and \eqn{\hat p}{p} is the share reaching the
#' observed ratio with a two-sided Clopper-Pearson interval at `level`.
#'
#' @section Algorithm:
#' At each marker the genotypes \eqn{g = (i, j)}, \eqn{i \le j}{i <= j},
#' over the alleles of \eqn{E_l} are listed with their Hardy-Weinberg
#' probabilities \eqn{p_i^2} or \eqn{2 p_i p_j}{2 p_i p_j} (the
#' frequencies of `freq`, not renormalised) and their ratios
#' \eqn{\mathrm{LR}_l(g)}{LR_l(g)}; only those with a positive ratio are
#' kept, so a genotype carrying an allele outside \eqn{E_l} (ratio 0)
#' enters as the remaining probability \eqn{1 - \sum}{1 - sum}. When
#' \eqn{\mathrm{LR}_{\mathrm{POI}} = 0}{LR_POI = 0}, \eqn{p = 1} with no
#' computation. Otherwise, when the product of the numbers of kept
#' genotypes is at most `emax`, the outer products of the ratios and of
#' the probabilities over markers are formed and
#' \deqn{p = \sum_{g:\ \mathrm{LR}(g) \ge (1 - 10^{-9})
#' \mathrm{LR}_{\mathrm{POI}}} \prod_l P(g_l)}{p = sum over g with LR(g)
#' >= (1 - 1e-9) LR_POI of prod_l P(g_l)}
#' is summed (memory and time proportional to that product). Else the
#' simulated share \eqn{\hat p = k / B}{p = k / B} with \eqn{B} = `nsim`
#' and \eqn{k} the draws reaching \eqn{(1 - 10^{-9})
#' \mathrm{LR}_{\mathrm{POI}}}{(1 - 1e-9) LR_POI}, and the interval
#' \eqn{[B_{\alpha/2}(k, B - k + 1), B_{1-\alpha/2}(k + 1, B -
#' k)]}{[qbeta(alpha / 2, k, B - k + 1), qbeta(1 - alpha / 2, k + 1, B -
#' k)]}, 0 at \eqn{k = 0} and 1 at \eqn{k = B}, \eqn{B_q(a, b)} the
#' \eqn{q} quantile of the beta distribution and \eqn{\alpha = 1 -
#' \mathrm{level}}{alpha = 1 - level}.
#'
#' @section Assumptions:
#' The [mixlr()] model: no drop-out or drop-in, no peak heights, no
#' coancestry; the alternative contributor is unrelated to the person of
#' interest. The test describes the ratio's behaviour for non-contributors;
#' it is not the probability that the person of interest did not contribute.
#'
#' @param mix The alleles seen: a data frame with columns `locus` and
#'   `allele`.
#' @param freq The allele frequencies: a data frame with columns `locus`,
#'   `allele` and `freq`.
#' @param ref Reference profiles: a data frame with columns `id`, `locus`,
#'   `a1` and `a2`.
#' @param poi The id of the person of interest in `ref`.
#' @param known The ids of undisputed contributors in `ref` (`NULL`: none).
#' @param xp,xd The numbers of unknown contributors under \eqn{H_p}{Hp} and
#'   \eqn{H_d}{Hd}: whole numbers from 0 to 10; 0 and 1 by default.
#' @param nsim The number of draws when the exact distribution is too
#'   large. Default 10000.
#' @inheritParams alfreq
#' @param level The confidence level of the interval of a simulated
#'   \eqn{p}. Default 0.95.
#' @param emax The largest number of combinations enumerated exactly.
#'   Default `1e6`.
#' @return A list: `lr` and `log10lr` (the person of interest's), `p`,
#'   `lo`, `hi`, `bound` (\eqn{\min(1, 1/\mathrm{LR})}{min(1, 1 / LR)}),
#'   `mean`, `mthd`, `nsim` (0 when exact), `seed` (`NULL` when exact) and
#'   `locus`, a data frame (`locus`, `lr`, `mean`).
#'
#'   Errors: as [ncpost()]; a person of interest or known contributor not in
#'   `ref`; a mixture that the alleles of \eqn{H_d}{Hd} cannot explain.
#' @references
#'   Gill, P. and Haned, H. (2013). A new methodological framework to
#'   interpret complex DNA profiles using likelihood ratios. *Forensic
#'   Science International: Genetics*, 7(2), 251-263.
#'   \doi{10.1016/j.fsigen.2012.11.002}
#'
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11, section 11.2. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-11}
#'
#'   Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
#'   handbook, chapter 10, section 10.3.3. \doi{10.1201/9780367527709-10}
#' @seealso [mixlr()], [ncpost()], [semilr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' mix <- data.frame(locus = "L", allele = c("a", "b", "c", "d"))
#' freq <- data.frame(locus = "L", allele = c("a", "b", "c", "d"),
#'                    freq = c(0.1, 0.2, 0.05, 0.15))
#' ref <- data.frame(id = c("V", "S"), locus = "L", a1 = c("a", "c"),
#'                   a2 = c("b", "d"))
#' ncntst(mix, freq, ref, poi = "S", known = "V", xp = 0, xd = 1)
#' @export
ncntst <- function(mix, freq, ref, poi, known = NULL, xp = 0, xd = 1,
                   nsim = 10000, seed = NULL, level = 0.95, emax = 1e6) {
  nm <- "ncntst"
  m <- .frmix(mix, freq, nm)
  ref <- .frref(.frdf(ref, c("id", "locus", "a1", "a2"), "ref", nm), nm)
  poi <- .frids(poi, ref, "poi", nm)
  if (length(poi) != 1L) .ckstop(nm, "`poi` must be one id")
  known <- .frids(known, ref, "known", nm)
  xp <- .cknum(xp, "xp", nm, min = 0, max = 10, whole = TRUE)
  xd <- .cknum(xd, "xd", nm, min = 0, max = 10, whole = TRUE)
  nsim <- .cknum(nsim, "nsim", nm, min = 1, max = 1e7, whole = TRUE)
  emax <- .cknum(emax, "emax", nm, min = 1, max = 1e8, whole = TRUE)
  level <- .cknum(level, "level", nm, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(nm, "`level` must be in (0, 1)")
  lv <- lapply(names(m[["e"]]), function(l) {
    .ncloc(m[["e"]][[l]], m[["f"]][[l]], ref, known, poi, xp, xd, l, nm)
  })
  lpoi <- vapply(lv, `[[`, 0, "poi")
  mu <- vapply(lv, function(z) sum(z[["v"]] * z[["p"]]), 0)
  lr <- prod(lpoi)
  out <- list(lr = lr, log10lr = sum(log10(lpoi)), p = NA_real_,
              lo = NA_real_, hi = NA_real_, bound = min(1, 1 / lr),
              mean = prod(mu), mthd = "exact", nsim = 0, seed = NULL,
              locus = data.frame(locus = names(m[["e"]]), lr = lpoi,
                                 mean = mu))
  sz <- prod(vapply(lv, function(z) length(z[["v"]]), 0))
  if (lr == 0) {
    out[c("p", "lo", "hi")] <- list(1, 1, 1)
  } else if (sz <= emax) {
    p <- .ncex(lv, lr)
    out[c("p", "lo", "hi")] <- list(p, p, p)
  } else {
    seed <- .xpseed(seed, nm)
    k <- .ncsim(lv, lr, nsim, seed)
    a <- 1 - level
    out[c("p", "lo", "hi", "mthd", "nsim", "seed")] <- list(
      k / nsim, if (k > 0) stats::qbeta(a / 2, k, nsim - k + 1) else 0,
      if (k < nsim) stats::qbeta(1 - a / 2, k + 1, nsim - k) else 1,
      "sim", nsim, seed
    )
  }
  out
}

#' One marker: the person of interest's ratio and the positive ratios of
#' random genotypes with their probabilities.
#' @noRd
.ncloc <- function(e, f, ref, known, poi, xp, xd, l, fn) {
  p <- f[e]
  ka <- unique(unlist(lapply(known, function(k) .frgt(ref, k, l, fn))))
  pt <- sum(p)
  den <- if (all(ka %in% e)) .frpx(pt, p[setdiff(e, ka)], xd) else 0
  if (den == 0) {
    .ckstop(fn, "the alleles at marker %s cannot be explained under hd", l)
  }
  lrg <- function(g) {
    if (!all(c(ka, g) %in% e)) {
      return(0)
    }
    u <- setdiff(e, c(ka, g))
    if (length(u) > 20L) .ckstop(fn, "more than 20 alleles to explain at %s", l)
    .frpx(pt, p[u], xp) / den
  }
  gs <- .frgts(length(e))
  v <- apply(gs, 1L, function(ij) lrg(e[ij]))
  pr <- ifelse(gs[, 1L] == gs[, 2L], p[gs[, 1L]]^2,
               2 * p[gs[, 1L]] * p[gs[, 2L]])
  keep <- v > 0
  list(poi = lrg(.frgt(ref, poi, l, fn)), v = v[keep], p = unname(pr[keep]))
}

#' The exact tail probability by enumeration of the positive ratios.
#' @noRd
.ncex <- function(lv, lr) {
  v <- 1
  p <- 1
  for (z in lv) {
    v <- as.vector(outer(v, z[["v"]]))
    p <- as.vector(outer(p, z[["p"]]))
  }
  sum(p[v >= lr * (1 - 1e-9)])
}

#' The number of nsim simulated genotypes whose ratio reaches lr.
#' @noRd
.ncsim <- function(lv, lr, nsim, seed) {
  nl <- length(lv)
  u <- matrix(cunif(nsim * nl, seed), nl)
  tot <- rep(1, nsim)
  for (j in seq_len(nl)) {
    cp <- cumsum(lv[[j]][["p"]])
    k <- findInterval(u[j, ], cp) + 1L
    vv <- c(lv[[j]][["v"]], 0)
    tot <- tot * vv[k]
  }
  sum(tot >= lr * (1 - 1e-9))
}
