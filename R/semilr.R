#' Semi-continuous DNA mixture likelihood ratio (drop-out and drop-in)
#'
#' The weight of a DNA profile, possibly a mixture of low template, for one
#' account of its contributors against another, from which alleles were
#' seen, allowing alleles of a contributor to drop out and foreign alleles
#' to drop in: the semi-continuous model (Gill et al. 2006; Gill and Haned
#' 2013) that Weir (2020, section 11.4.1) describes. Peak heights are not
#' used ([gmixlr()] uses them); with no drop-out and no drop-in the ratio is
#' that of [mixlr()].
#'
#' @section Setting and notation:
#' At marker \eqn{l}: \eqn{E} the set of alleles seen; contributors
#' \eqn{k = 1, \dots, n_c}{k = 1, ..., nc}, those of the account's list
#' (`hp` or `hd`) with their reference genotypes, the rest unknown people
#' whose genotypes \eqn{g} are summed over; \eqn{m_a(g)} the number of
#' copies of allele \eqn{a} among all contributors. \eqn{D} (`d`) is the
#' chance that one copy of an allele drops out, independently of the
#' others (a homozygote drops out with \eqn{D^2}); \eqn{C} (`pc`) the drop-in
#' chance, \eqn{p_a} the frequencies. Alleles not seen are taken together as
#' one allele \eqn{Q} of frequency \eqn{1 - \sum_{a \in E} p_a}{1 - sum_(a
#' in E) p_a}, which is exact: all their copies must drop out whichever
#' they are.
#'
#' @section Estimator:
#' \deqn{P(E \mid g) = \Delta(g) \prod_{a \in E,\, m_a > 0} (1 - D^{m_a})
#' \prod_{a \notin E,\, m_a > 0} D^{m_a},}{P(E | g) = Delta(g) prod_(a in E,
#' m_a > 0) (1 - D^m_a) prod_(a not in E, m_a > 0) D^m_a,}
#' with the drop-in factor \eqn{\Delta(g) = 1 - C}{Delta(g) = 1 - C} when
#' every allele seen is carried by a contributor and \eqn{\Delta(g) =
#' \prod_{a \in E,\, m_a = 0} C p_a}{Delta(g) = prod_(a in E, m_a = 0) C
#' p_a} otherwise:
#' the LRmix convention (Haned 2011): an allele seen that a contributor
#' carries is that contributor's, each allele seen that no contributor
#' carries is a drop-in. The marker's likelihood is \eqn{L = \sum_g P(g)
#' P(E \mid g)}{L = sum_g P(g) P(E | g)} with \eqn{P(g)} the product, over
#' the unknowns' alleles drawn in turn, of the sampling formula
#' \deqn{\frac{x_a \theta + (1 - \theta) p_a}{1 + (n - 1)\theta},}{(x_a theta
#' + (1 - theta) p_a) / (1 + (n - 1) theta),}
#' \eqn{x_a} the copies of \eqn{a} among the \eqn{n} alleles of every
#' profile in `ref` typed at the marker and of the unknowns drawn before,
#' times 2 for each heterozygous unknown. Markers are independent:
#' \deqn{\mathrm{LR} = \prod_l \frac{L_l(H_p)}{L_l(H_d)}.}{LR = prod_l
#' L_l(Hp) / L_l(Hd).}
#'
#' @section Algorithm, assumptions and limits:
#' Exact enumeration of the unknowns' genotypes over the alleles seen and
#' \eqn{Q}: \eqn{(K(K + 1)/2)^u}{(K (K + 1) / 2)^u} terms for \eqn{K} such
#' alleles and \eqn{u} unknowns, refused above 2 million at a marker.
#' \eqn{D} and \eqn{C} are given, not estimated, the same for every
#' contributor and marker; integration over \eqn{D} is not done. No
#' relatives among the contributors, no stutter, no degradation. The
#' ratio weighs the two accounts only. Assumptions: independent drop-out
#' of copies, independent markers, Hardy-Weinberg (or the coancestry
#' formula) for the unknowns, and the number of contributors known.
#'
#' Errors: an allele seen that is not in `freq`; a contributor without a
#' genotype at a marker; more listed contributors than `nc`; too many
#' genotype combinations.
#'
#' @param alle The alleles seen: a data frame with columns `locus` and
#'   `allele`. A marker of `freq` with no allele seen counts (everything
#'   dropped out).
#' @param freq The allele frequencies: a data frame with columns `locus`,
#'   `allele` and `freq`; every allele seen must be listed.
#' @param ref `NULL` (the default) for none, or reference profiles: a data
#'   frame with columns `id`,
#'   `locus`, `a1` and `a2`. Every profile typed at a marker conditions the
#'   unknowns' genotypes when `theta` is above 0.
#' @param hp,hd The ids of the profiles of `ref` that contribute under each
#'   account (`NULL`: none).
#' @inheritParams alfreq
#' @inheritParams gmixlr
#' @param d The drop-out chance per allele copy: from 0, below 1 (default 0.1).
#' @param pc The drop-in chance per marker: from 0, below 1 (default 0.05).
#' @param theta The coancestry coefficient: from 0, below 1 (default 0).
#' @return A list: `lr`, `log10lr` and `locus`, a data frame (`locus`, `lp`,
#'   `ld`, the likelihoods under each account, and `log10lr`).
#' @references
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11, section 11.4.1. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-11}
#'
#'   Gill, P., Brenner, C. H., Buckleton, J. S., Carracedo, A., Krawczak,
#'   M., Mayr, W. R., Morling, N., Prinz, M., Schneider, P. M. and Weir, B.
#'   S. (2006). DNA commission of the International Society of Forensic
#'   Genetics: recommendations on the interpretation of mixtures. *Forensic
#'   Science International*, 160(2-3), 90-101.
#'   \doi{10.1016/j.forsciint.2006.04.009}
#'
#'   Gill, P. and Haned, H. (2013). A new methodological framework to
#'   interpret complex DNA profiles using likelihood ratios. *Forensic
#'   Science International: Genetics*, 7(2), 251-263.
#'   \doi{10.1016/j.fsigen.2012.11.002}
#' @seealso [mixlr()], [gmixlr()], [ncpost()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # one marker: the suspect is ab, only a is seen
#' alle <- data.frame(locus = "L", allele = "a")
#' freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2))
#' ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "b")
#' semilr(alle, freq, ref, hp = "S", nc = 1, d = 0.3, pc = 0.05)
#' @export
semilr <- function(alle, freq, ref = NULL, hp = NULL, nc, hd = NULL, d = 0.1,
                 pc = 0.05, theta = 0) {
  nm <- "semilr"
  f <- .frfq(freq, nm)
  .frdf(alle, c("locus", "allele"), "alle", nm)
  la <- .frlab(alle[["locus"]], "alle$locus", nm)
  aa <- .frlab(alle[["allele"]], "alle$allele", nm)
  if (length(setdiff(la, names(f)))) {
    .ckstop(nm, "marker %s of `alle` is not in `freq`",
            setdiff(la, names(f))[1L])
  }
  ref <- .frref(ref, nm)
  hp <- .frids(hp, ref, "hp", nm)
  hd <- .frids(hd, ref, "hd", nm)
  nc <- .cknum(nc, "nc", nm, min = 1, max = 5, whole = TRUE)
  if (length(hp) > nc || length(hd) > nc) {
    .ckstop(nm, "`nc` must be at least the number of profiles in `hp` and `hd`")
  }
  pr <- list(d = d, pc = pc, theta = theta)
  for (k in names(pr)) {
    pr[[k]] <- .cknum(pr[[k]], k, nm, min = 0, max = 1)
    if (pr[[k]] == 1) .ckstop(nm, "`%s` must be below 1", k)
  }
  ins <- unlist(lapply(names(f), function(l) {
    e <- unique(aa[la == l])
    bad <- setdiff(e, names(f[[l]]))
    if (length(bad)) {
      .ckstop(nm, "allele %s at marker %s is not in `freq`", bad[1L], l)
    }
    list(.scmk(e, f[[l]], ref, hp, nc, l, nm),
         .scmk(e, f[[l]], ref, hd, nc, l, nm))
  }), recursive = FALSE)
  pick <- function(k) lapply(ins, `[[`, k)
  tot <- .Call(C_clab_r_svk, "semk",
               list(p = pick("p"), cnt = pick("cnt"), m0 = pick("m0"),
                    u = vapply(ins, `[[`, 0, "u"), d = pr[["d"]],
                    pc = pr[["pc"]], theta = pr[["theta"]]))$tot
  lk <- matrix(tot, ncol = 2L, byrow = TRUE, dimnames = list(names(f), NULL))
  l10 <- log10(lk[, 1L]) - log10(lk[, 2L])
  list(lr = 10^sum(l10), log10lr = sum(l10),
       locus = data.frame(locus = names(f), lp = lk[, 1L], ld = lk[, 2L],
                          log10lr = l10, row.names = NULL))
}

#' The counts of one marker under one account, for the kernel: `p` the
#' frequencies of the alleles seen and, last, of those not seen, `cnt`
#' their counts in the reference profiles, `m0` in the account's profiles,
#' `u` the unknown contributors.
#' @noRd
.scmk <- function(e, f, ref, ids, nc, l, fn) {
  # note: the alleles not seen are one allele named "\r", which no label is
  a <- c(e, "\r")
  p <- c(f[e], max(0, 1 - sum(f[e])))
  names(p) <- a
  mp <- function(g) ifelse(g %in% e, g, "\r")
  cnt <- stats::setNames(numeric(length(a)), a)
  for (id in names(ref)) {
    g <- ref[[id]][[l]]
    if (!is.null(g)) for (x in mp(g)) cnt[[x]] <- cnt[[x]] + 1
  }
  m0 <- stats::setNames(numeric(length(a)), a)
  for (id in ids) for (x in mp(.frgt(ref, id, l, fn))) m0[[x]] <- m0[[x]] + 1
  u <- nc - length(ids)
  ng <- length(a) * (length(a) + 1) / 2
  if (ng^u > 2e6) {
    .ckstop(fn, "too many genotype combinations at marker %s (%.0f)", l, ng^u)
  }
  list(p = unname(p), cnt = unname(cnt), m0 = unname(m0), u = u)
}
