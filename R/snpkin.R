#' Kinship of pairs of individuals from SNP genotypes
#'
#' Estimates the kinship coefficient of every pair of individuals typed at
#' many biallelic SNPs: by the allele-matching estimator of Weir and Goudet
#' (2017) described by Weir (2020, sec. 12.2.3), relative to the sample as
#' reference population, or by the KING-robust estimator of Manichaikul
#' et al. (2010), which needs no allele frequencies and is robust to
#' population structure between families.
#'
#' @section Setting and notation:
#' \eqn{X_{jl} \in \{0, 1, 2\}}{X_jl in {0, 1, 2}} is the dose of one
#' allele of individual \eqn{j = 1, \dots, n}{j = 1, ..., n} at SNP
#' \eqn{l = 1, \dots, L}{l = 1, ..., L}; \eqn{Z = X - 1}. The kinship
#' coefficient \eqn{\theta_{jj'}}{theta_jj'} is the probability that an
#' allele drawn from \eqn{j} and one from \eqn{j'} at a locus are identical
#' by descent (1/4 for parent and child or full sibs, 1/8 for half sibs,
#' 1/2 for an individual with itself or its identical twin, without inbreeding).
#'
#' @section Estimators:
#' `method = "wg"`: the matching proportion \eqn{\tilde M_{jj'l} = \{1 +
#' Z_{jl} Z_{j'l}\}/2}{M_jj'l = (1 + Z_jl Z_j'l) / 2} (0, 1/2 or 1), its
#' average over all ordered pairs \eqn{j \ne j'}{j != j'} typed at SNP
#' \eqn{l}, \eqn{\tilde M_{Bl}}{M_Bl}, and
#' \deqn{\hat\beta_{jj'} = \frac{\sum_l (\tilde M_{jj'l} - \tilde
#' M_{Bl})}{\sum_l (1 - \tilde M_{Bl})},}{beta_jj' = sum_l (M_jj'l - M_Bl)
#' / sum_l (1 - M_Bl),}
#' sums over the SNPs typed in both, numerator and denominator summed
#' separately (Weir 2020). \eqn{\hat\beta}{beta} is the kinship relative
#' to the average pair of the sample: negative for pairs less related than
#' that, and it changes with the sample chosen as reference. The diagonal
#' is the same formula with \eqn{j = j'}{j = j'}.
#'
#' `method = "king"`, over the SNPs typed in both: \eqn{N_{Aa,Aa}}{N_AaAa}
#' SNPs where both are heterozygous, \eqn{N_{AA,aa}}{N_AAaa} where they are
#' opposite homozygotes, \eqn{N^{(j)}_{Aa}}{N_j} the heterozygous SNPs of
#' \eqn{j}; with \eqn{j} the one with fewer heterozygous SNPs,
#' \deqn{\hat\phi_{jj'} = \frac{N_{Aa,Aa} - 2 N_{AA,aa}}{2 N^{(j)}_{Aa}} +
#' \frac{1}{2} - \frac{N^{(j)}_{Aa} + N^{(j')}_{Aa}}{4 N^{(j)}_{Aa}}}{phi_jj'
#' = (N_AaAa - 2 N_AAaa) / (2 N_j) + 1/2 - (N_j + N_j') / (4 N_j)}
#' (Manichaikul et al. 2010, the between-family estimator); `NaN` when the
#' smaller count is 0. Its diagonal is 1/2.
#'
#' @section Algorithm and assumptions:
#' Matrix products of the indicator matrices of typed, heterozygous and
#' homozygous genotypes, \eqn{O(n^2 L)}; missing genotypes drop the SNP
#' for the pairs involving them only. Unlinked SNPs (linked ones add no
#' bias but correlate the terms); `"wg"` needs a reference sample of the
#' population the pair is to be compared with; `"king"` assumes
#' Hardy-Weinberg proportions within each individual's ancestry. Neither
#' classifies relationships beyond the second degree reliably (Weir 2020,
#' sec. 12.2.4); no standard error is given.
#'
#' @param g The genotypes: a numeric matrix (or data frame) with one row
#'   per individual and one column per SNP, values 0, 1, 2 or `NA`; at
#'   least two rows.
#' @param method `"wg"` (Weir-Goudet allele matching) or `"king"`
#'   (KING-robust). Default `"wg"`.
#' @return A list: `kin`, the \eqn{n \times n}{n by n} matrix of estimates
#'   (row names of `g` as dimnames); `pairs`, a data frame with one row per
#'   pair \eqn{j < j'}{j < j'}: `id1`, `id2`, `kin`, `nsnp` (SNPs typed in
#'   both); `method`.
#'
#'   Errors: values other than 0, 1, 2 or `NA`; fewer than two individuals;
#'   with `"wg"`, no SNP where the sample varies.
#' @references
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
#'   section 12.2.3. Chapman and Hall/CRC, Boca Raton. ISBN
#'   978-1-138-29540-7. \doi{10.1201/9780367527709-12}
#'
#'   Weir, B. S. and Goudet, J. (2017). A unified characterization of
#'   population structure and relatedness. *Genetics*, 206(4), 2085-2103.
#'   \doi{10.1534/genetics.116.198424}
#'
#'   Manichaikul, A., Mychaleckyj, J. C., Rich, S. S., Daly, K., Sale, M.
#'   and Chen, W.-M. (2010). Robust relationship inference in genome-wide
#'   association studies. *Bioinformatics*, 26(22), 2867-2873.
#'   \doi{10.1093/bioinformatics/btq559}
#' @seealso [kinidx()], [patidx()], [betaw()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- runif(2000, 0.1, 0.9)
#' par1 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
#' par2 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
#' kid <- function() {
#'   par1[cbind(sample(2, 2000, TRUE), 1:2000)] +
#'     par2[cbind(sample(2, 2000, TRUE), 1:2000)]
#' }
#' un <- t(replicate(6, rbinom(2000, 2, p)))
#' g <- rbind(sib1 = kid(), sib2 = kid(), un)
#' round(snpkin(g)$kin[1:3, 1:3], 3)
#' round(snpkin(g, "king")$kin[1:3, 1:3], 3)
#' @export
snpkin <- function(g, method = c("wg", "king")) {
  fn <- "snpkin"
  method <- .ckmarg("method", fn)
  if (is.data.frame(g)) g <- as.matrix(g)
  if (!is.matrix(g) || !is.numeric(g) || nrow(g) < 2L || !ncol(g)) {
    .ckstop(fn, "`g` must be a numeric matrix of two or more rows")
  }
  if (!all(g[!is.na(g)] %in% c(0, 1, 2))) {
    .ckstop(fn, "`g` must hold genotype doses 0, 1, 2 or NA")
  }
  n <- nrow(g)
  id <- if (is.null(rownames(g))) as.character(seq_len(n)) else rownames(g)
  a <- !is.na(g)
  z <- g - 1
  z[!a] <- 0
  a <- a + 0
  k <- if (method == "wg") .snpwg(z, a, fn) else .snpkg(z, a)
  dimnames(k) <- list(id, id)
  ns <- tcrossprod(a)
  ij <- which(upper.tri(k), arr.ind = TRUE)
  ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
  pr <- data.frame(id1 = id[ij[, 1L]], id2 = id[ij[, 2L]], kin = k[ij],
                   nsnp = ns[ij], stringsAsFactors = FALSE)
  list(kin = k, pairs = pr, method = method)
}

#' Weir-Goudet allele matching relative to the sample.
#' @noRd
.snpwg <- function(z, a, fn) {
  m <- colSums(a)
  s <- colSums(z)
  s2 <- colSums(z^2)
  ok <- m >= 2
  mb <- rep(NA_real_, length(m))
  mb[ok] <- (1 + (s[ok]^2 - s2[ok]) / (m[ok] * (m[ok] - 1))) / 2
  ok <- ok & mb < 1
  if (!any(ok)) .ckstop(fn, "no SNP varies in the sample")
  z <- z[, ok, drop = FALSE]
  a <- a[, ok, drop = FALSE]
  mb <- mb[ok]
  num <- (tcrossprod(a) + tcrossprod(z)) / 2 - a %*% (mb * t(a))
  den <- a %*% ((1 - mb) * t(a))
  num / den
}

#' KING-robust between-family kinship.
#' @noRd
.snpkg <- function(z, a) {
  h <- (z == 0) * a
  p <- (z == 1) * a
  q <- (z == -1) * a
  nhh <- tcrossprod(h)
  nop <- tcrossprod(p, q) + tcrossprod(q, p)
  ni <- tcrossprod(h, a)
  nj <- t(ni)
  nm <- pmin(ni, nj)
  (nhh - 2 * nop) / (2 * nm) + 0.5 - (ni + nj) / (4 * nm)
}
