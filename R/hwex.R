#' Exact test of Hardy-Weinberg proportions
#'
#' Tests, marker by marker, whether the genotypes of a sample (an allele
#' frequency database, say) are in Hardy-Weinberg proportions, by the exact
#' conditional test given the allele counts: exactly for two alleles,
#' by permutation of the alleles for more. A database is checked this way
#' before its frequencies are multiplied into match probabilities (Weir
#' 2020, section 11.3.1); a small p-value says the genotypes are not
#' independent pairs of alleles, through population structure, typing
#' error (allele drop-out, null alleles) or chance among many markers.
#'
#' @section Setting and notation:
#' At a marker, \eqn{n} people, allele counts \eqn{n_1, \dots, n_k}{n_1,
#' ..., n_k} (\eqn{\sum n_u = 2n}{sum n_u = 2n}), genotype counts
#' \eqn{n_{uv}}{n_uv} (\eqn{u \le v}{u <= v}) and \eqn{H = \sum_{u < v}
#' n_{uv}}{H = sum_(u < v) n_uv} heterozygotes. Null hypothesis: the
#' \eqn{2n} alleles are paired at random.
#'
#' @section Test:
#' Given the allele counts, under the null every pairing of the \eqn{2n}
#' alleles is equally likely, so the genotype counts have the conditional
#' probability (Levene 1949)
#' \deqn{P(\{n_{uv}\} \mid \{n_u\}) = \frac{n!\, \prod_u n_u!\,
#' 2^H}{(2n)!\, \prod_{u \le v} n_{uv}!}.}{P(n_uv | n_u) = n! prod_u n_u!
#' 2^H / ((2n)! prod_(u <= v) n_uv!).}
#' The p-value is the total probability of the tables no more probable than
#' the observed one (a relative tolerance of \eqn{10^{-7}}{1e-7} counts ties
#' as equal), the test of Wigginton, Cutler and Abecasis (2005). For two
#' alleles every table is enumerated (by \eqn{H}, of the parity of the
#' minor count) and the p-value is exact. For more alleles the alleles are
#' permuted `nsim` times (Guo and Thompson 1992), each permutation the
#' order of \eqn{2n} uniforms from [cunif()] at a seed of its own,
#' \eqn{\lfloor 2^{52} u_s \rfloor}{floor(2^52 u_s)} with \eqn{u_s}{u_s}
#' the \eqn{s}-th of `cunif(nsim, seed + j - 1)` for the \eqn{j}-th marker
#' (the alleles listed as all first alleles, then all second alleles),
#' paired as (1, 2), (3, 4), ..., and the p-value is the share of permutations
#' whose table is no more probable than the observed; `se` is its binomial
#' standard error \eqn{\sqrt{p(1 - p)/\mathrm{nsim}}}{sqrt(p (1 - p) /
#' nsim)}. The command line draws the same permutations and gives the same
#' p-values.
#'
#' @section Edge cases:
#' A marker with one allele has p-value 1. Rows with a missing allele are
#' dropped with `narm = TRUE`. `ehet` is \eqn{n(1 - \sum_u \hat p_u^2)}{n (1
#' - sum_u p_u^2)}, the heterozygotes expected at the sample's allele
#' proportions.
#'
#' @section Assumptions:
#' Unrelated people sampled at random; one test per marker, so with many
#' markers some small p-values are expected by chance (see [p.adjust()]).
#'
#' @section Algorithm:
#' Two alleles: the probabilities of every table with the observed allele
#' counts, by \eqn{H}, summed where they do not exceed the observed one.
#' More alleles: `nsim` permutations as above, \eqn{O(\mathrm{nsim}\,
#' n)}{O(nsim n)} per marker; no stopping rule.
#'
#' @param geno The genotypes: a data frame with columns `locus`, `a1` and
#'   `a2`, one row per person and marker.
#' @param nsim The number of permutations for markers of more than two
#'   alleles: a whole number from 1 to 1e7. Default `10000`.
#' @inheritParams alfreq
#' @param narm `TRUE` to drop rows with a missing allele.
#' @return A list: `tab`, a data frame with one row per marker: `locus`,
#'   `n`, `nall` (alleles seen), `het`, `ehet`, `p`, `se` (0 when exact) and
#'   `mthd` (`"exact"`, `"perm"` or `"mono"`); and `seed`, the seed used.
#'
#'   Errors: `geno` not such a data frame; missing alleles without `narm`.
#' @references
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11, section 11.3.1. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-11}
#'
#'   Levene, H. (1949). On a matching problem arising in genetics. *The
#'   Annals of Mathematical Statistics*, 20(1), 91-94.
#'   \doi{10.1214/aoms/1177730093}
#'
#'   Guo, S. W. and Thompson, E. A. (1992). Performing the exact test of
#'   Hardy-Weinberg proportion for multiple alleles. *Biometrics*, 48(2),
#'   361-372. \doi{10.2307/2532296}
#'
#'   Wigginton, J. E., Cutler, D. J. and Abecasis, G. R. (2005). A note on
#'   exact tests of Hardy-Weinberg equilibrium. *American Journal of Human
#'   Genetics*, 76(5), 887-893. \doi{10.1086/429864}
#' @seealso [gtmp()], [betaw()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
#'                 a2 = c("a", rep("b", 8), "b"))
#' hwex(g)
#' @export
hwex <- function(geno, nsim = 10000, seed = NULL, narm = FALSE) {
  nm <- "hwex"
  .frdf(geno, c("locus", "a1", "a2"), "geno", nm)
  narm <- .ckflag(narm, "narm", nm)
  nsim <- .cknum(nsim, "nsim", nm, min = 1, max = 1e7, whole = TRUE)
  miss <- is.na(geno[["a1"]]) | is.na(geno[["a2"]]) | is.na(geno[["locus"]])
  if (any(miss)) {
    if (!narm) .ckstop(nm, "missing alleles: drop them or set `narm = TRUE`")
    geno <- geno[!miss, , drop = FALSE]
  }
  if (!nrow(geno)) .ckstop(nm, "`geno` must have at least one genotype")
  lc <- .frlab(geno[["locus"]], "geno$locus", nm)
  a1 <- .frlab(geno[["a1"]], "geno$a1", nm)
  a2 <- .frlab(geno[["a2"]], "geno$a2", nm)
  seed <- .xpseed(seed, nm)
  ls <- unique(lc)
  rows <- lapply(seq_along(ls), function(j) {
    i <- lc == ls[j]
    .hwex1(a1[i], a2[i], nsim, seed + j - 1)
  })
  out <- data.frame(locus = ls, do.call(rbind, rows))
  out[["mthd"]] <- c("mono", "exact", "perm")[out[["mthd"]]]
  list(tab = out, seed = seed)
}

#' The log of Levene's probability of a table of genotype codes, less its
#' constant: H log 2 - sum log n_uv!.
#' @noRd
.hwlp <- function(x, y) {
  h <- sum(x != y)
  k <- table(paste(pmin(x, y), pmax(x, y)))
  h * log(2) - sum(lfactorial(as.numeric(k)))
}

#' One marker: n, alleles, heterozygotes, expected, p, se, method code.
#' @noRd
.hwex1 <- function(a1, a2, nsim, seed) {
  al <- sort(unique(c(a1, a2)))
  x <- match(a1, al)
  y <- match(a2, al)
  n <- length(x)
  cnt <- tabulate(c(x, y), length(al))
  het <- sum(x != y)
  eh <- n * (1 - sum((cnt / (2 * n))^2))
  if (length(al) == 1L) {
    return(c(n = n, nall = 1, het = 0, ehet = 0, p = 1, se = 0, mthd = 1))
  }
  if (length(al) == 2L) {
    m <- min(cnt)
    h <- seq(m %% 2, m, by = 2)
    lp <- lfactorial(n) + sum(lfactorial(cnt)) - lfactorial(2 * n) +
      h * log(2) - lfactorial((m - h) / 2) - lfactorial(h) -
      lfactorial(n - h - (m - h) / 2)
    pr <- exp(lp)
    po <- pr[h == het]
    return(c(n = n, nall = 2, het = het, ehet = eh,
             p = min(1, sum(pr[pr <= po * (1 + 1e-7)])), se = 0, mthd = 2))
  }
  ob <- .hwlp(x, y)
  v <- c(x, y)
  m <- 2 * n
  each <- floor(cunif(nsim, seed) * 2^52)
  odd <- seq(1, m, by = 2)
  hit <- 0
  for (s in seq_len(nsim)) {
    w <- v[order(cunif(m, each[[s]]))]
    if (.hwlp(w[odd], w[odd + 1]) <= ob + 1e-7) hit <- hit + 1
  }
  p <- hit / nsim
  c(n = n, nall = length(al), het = het, ehet = eh, p = p,
    se = sqrt(p * (1 - p) / nsim), mthd = 3)
}
