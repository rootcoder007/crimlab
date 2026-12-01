#' Allele-matching estimates of population structure and kinship
#'
#' Estimates the coancestry \eqn{\theta}{theta} of the sampling formula
#' from allele counts of several populations, as the population-specific
#' \eqn{\hat\beta_i}{beta_i} and their average \eqn{\hat\beta_W}{beta_W}
#' (Weir 2020, section 12.2.1; Goudet, Kay and Weir 2018), or the kinship of
#' every pair of people from SNP allele dosages (section 12.2.3; Weir and
#' Goudet 2017). Both measure relationship relative to the average pair of
#' the reference set, so they can be negative.
#'
#' Errors: both or neither input; counts not whole numbers from 0; fewer
#' than two populations, or two individuals; a population with fewer than
#' two alleles at a locus; dosages not 0, 1 or 2.
#'
#' @section Setting and notation:
#' Loci (or SNPs) \eqn{l}{l}, populations \eqn{i = 1, \dots, r}{i = 1,
#' ..., r} (\eqn{r}{r} those present at the locus), allele types
#' \eqn{u}{u}, individuals \eqn{j}{j}; \eqn{\tilde M}{M} a matching
#' proportion (within a population or pair, and \eqn{\tilde M_B}{M_B}
#' between), \eqn{\hat\beta}{beta} the estimate. The estimand is
#' \eqn{\beta_i = (\theta_i - \theta_B) / (1 - \theta_B)}{beta_i =
#' (theta_i - theta_B) / (1 - theta_B)}, the probability of identity by
#' descent within population \eqn{i}{i} relative to that between
#' populations (Weir and Goudet 2017).
#'
#' @section Populations:
#' At locus \eqn{l}, population \eqn{i} has \eqn{n_{il}}{n_il} alleles of
#' which \eqn{n_{ilu}}{n_ilu} are of type \eqn{u}, sample proportions
#' \eqn{\tilde p_{ilu}}{p_ilu}. The matching proportion of two distinct
#' alleles drawn from population \eqn{i} (without regard to who carries
#' them) and the average over pairs of distinct populations of the matching
#' proportion of one allele from each are
#' \deqn{\tilde M_{il} = \frac{\sum_u n_{ilu}(n_{ilu} - 1)}{n_{il}(n_{il} -
#' 1)}, \qquad \tilde M_{Bl} = \frac{1}{r(r - 1)} \sum_{i \ne i'} \sum_u
#' \tilde p_{ilu} \tilde p_{i'lu},}{M_il = sum_u n_ilu (n_ilu - 1) / (n_il
#' (n_il - 1)), M_Bl = (1 / (r (r - 1))) sum_(i != i') sum_u p_ilu p_i'lu,}
#' with \eqn{r} the number of populations, and, over loci (numerator and
#' denominator summed separately, as section 12.2.3 combines SNPs),
#' \deqn{\hat\beta_i = \frac{\sum_l (\tilde M_{il} - \tilde
#' M_{Bl})}{\sum_l (1 - \tilde M_{Bl})}, \qquad \hat\beta_W = \frac1r
#' \sum_i \hat\beta_i.}{beta_i = sum_l (M_il - M_Bl) / sum_l (1 - M_Bl),
#' beta_W = (1 / r) sum_i beta_i.}
#' A population missing at a locus is left out of that locus's sums.
#'
#' @section Individuals:
#' With dosages \eqn{X_{jl} \in \{0, 1, 2\}}{X_jl in {0, 1, 2}} (copies of
#' one allele of SNP \eqn{l}), the matching proportion of individuals
#' \eqn{j \ne j'}{j != j'} is \eqn{\tilde M_{jj'l} = [1 + (X_{jl} - 1)(X_{j'l}
#' - 1)]/2}{M_jj'l = (1 + (X_jl - 1)(X_j'l - 1)) / 2}, \eqn{\tilde
#' M_{Bl}}{M_Bl} its average over all pairs \eqn{j \ne j'}{j != j'}, and
#' \deqn{\hat\beta_{jj'} = \frac{\sum_l (\tilde M_{jj'l} - \tilde
#' M_{Bl})}{\sum_l (1 - \tilde M_{Bl})}.}{beta_jj' = sum_l (M_jj'l - M_Bl) /
#' sum_l (1 - M_Bl).}
#' The diagonal is `NA` (the inbreeding of an individual is not estimated
#' here). SNPs with a missing dosage are dropped with `narm = TRUE`.
#'
#' @section Algorithm:
#' Populations: per locus, the table of counts by population and allele,
#' \eqn{\tilde M_{il}}{M_il} for each population with a count, \eqn{\tilde
#' M_{Bl}}{M_Bl} from the products of the proportions of distinct
#' populations (the square of the summed proportions less the sum of the
#' squares, over \eqn{r(r - 1)}{r (r - 1)}), then the ratio of sums over
#' loci (for each population, the loci where it is present). Individuals:
#' with \eqn{Y = X - 1}{Y = X - 1}, \eqn{\sum_l \tilde M_{jj'l} = (L +
#' (Y Y^\top)_{jj'}) / 2}{sum_l M_jj'l = (L + (Y t(Y))_jj') / 2} for all
#' pairs at once, and \eqn{\tilde M_{Bl}}{M_Bl} from the column sums by
#' the same sum-of-squares identity. Closed forms, \eqn{O(n^2 L)}{O(n^2
#' L)} for \eqn{n}{n} individuals and \eqn{L}{L} SNPs.
#'
#' @section Assumptions:
#' Random samples of the populations (or individuals of the reference set);
#' no standard errors are given (Goudet et al. 2018 use resampling of
#' loci). The value describes the samples relative to their own average, so
#' it changes with the reference set.
#'
#' @param cnt Allele counts of populations: a data frame with columns `pop`,
#'   `locus`, `allele` and `n` (whole numbers from 0), or `NULL`.
#' @param dose SNP dosages: a numeric matrix with one row per individual
#'   (row names name them) and one column per SNP, values 0, 1 or 2, or
#'   `NULL`. Give exactly one of `cnt` and `dose`.
#' @param narm With `dose`: `TRUE` to drop SNPs with a missing dosage.
#'   Default `FALSE`.
#' @return With `cnt`, a list: `pop`, a data frame (`pop`, `beta`);
#'   `betaw`; `locus`, a data frame (`locus`, `mb`). With `dose`, a list:
#'   `beta`, the symmetric matrix of \eqn{\hat\beta_{jj'}}{beta_jj'}; `mb`,
#'   the \eqn{\tilde M_{Bl}}{M_Bl} by SNP; `nsnp`.
#' @references
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
#'   Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
#'   sections 12.2.1 and 12.2.3. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-12}
#'
#'   Weir, B. S. and Goudet, J. (2017). A unified characterization of
#'   population structure and relatedness. *Genetics*, 206(4), 2085-2103.
#'   \doi{10.1534/genetics.116.198424}
#'
#'   Goudet, J., Kay, T. and Weir, B. S. (2018). How to estimate kinship.
#'   *Molecular Ecology*, 27(20), 4121-4135. \doi{10.1111/mec.14833}
#' @seealso [gtmp()] for the sampling formula that takes the estimate.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' cnt <- data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
#'                   allele = c("a", "b", "a", "b"), n = c(50, 50, 90, 10))
#' betaw(cnt)
#' @export
betaw <- function(cnt = NULL, dose = NULL, narm = FALSE) {
  nm <- "betaw"
  if (is.null(cnt) == is.null(dose)) {
    .ckstop(nm, "give exactly one of `cnt` and `dose`")
  }
  narm <- .ckflag(narm, "narm", nm)
  if (!is.null(dose)) .bwind(dose, narm, nm) else .bwpop(cnt, nm)
}

#' Population-specific betas from allele counts.
#' @noRd
.bwpop <- function(cnt, fn) {
  .frdf(cnt, c("pop", "locus", "allele", "n"), "cnt", fn)
  pp <- .frlab(cnt[["pop"]], "cnt$pop", fn)
  lc <- .frlab(cnt[["locus"]], "cnt$locus", fn)
  al <- .frlab(cnt[["allele"]], "cnt$allele", fn)
  n <- cnt[["n"]]
  if (!is.numeric(n) || anyNA(n) || any(n < 0 | n != round(n))) {
    .ckstop(fn, "`cnt$n` must be whole numbers from 0")
  }
  ps <- unique(pp)
  if (length(ps) < 2L) .ckstop(fn, "`cnt` must have two populations or more")
  ls <- unique(lc)
  num <- matrix(0, length(ps), length(ls))
  den <- numeric(length(ls))
  mb <- numeric(length(ls))
  for (k in seq_along(ls)) {
    i <- lc == ls[k]
    tb <- tapply(n[i], list(factor(pp[i], ps), al[i]), sum)
    tb[is.na(tb)] <- 0
    tot <- rowSums(tb)
    hv <- tot > 0
    if (any(tot[hv] < 2)) {
      .ckstop(fn, "a population has fewer than two alleles at marker %s",
              ls[k])
    }
    if (sum(hv) < 2L) {
      .ckstop(fn, "marker %s is typed in fewer than two populations", ls[k])
    }
    p <- tb[hv, , drop = FALSE] / tot[hv]
    r <- nrow(p)
    mw <- rowSums(tb[hv, , drop = FALSE] * (tb[hv, , drop = FALSE] - 1)) /
      (tot[hv] * (tot[hv] - 1))
    s <- colSums(p)
    mb[k] <- (sum(s^2) - sum(p^2)) / (r * (r - 1))
    num[hv, k] <- mw - mb[k]
    den[k] <- 1 - mb[k]
    num[!hv, k] <- NA
  }
  b <- vapply(seq_along(ps), function(j) {
    ok <- !is.na(num[j, ])
    sum(num[j, ok]) / sum(den[ok])
  }, 0)
  list(pop = data.frame(pop = ps, beta = b), betaw = mean(b),
       locus = data.frame(locus = ls, mb = mb))
}

#' Pairwise kinship from SNP dosages.
#' @noRd
.bwind <- function(x, narm, fn) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) < 2L || !ncol(x)) {
    .ckstop(fn, "`dose` must be a numeric matrix, two rows or more")
  }
  bad <- colSums(is.na(x)) > 0
  if (any(bad)) {
    if (!narm) .ckstop(fn, "missing dosages: drop them or set `narm = TRUE`")
    x <- x[, !bad, drop = FALSE]
    if (!ncol(x)) .ckstop(fn, "every SNP has a missing dosage")
  }
  if (!all(x %in% c(0, 1, 2))) .ckstop(fn, "`dose` must hold 0, 1 or 2")
  y <- x - 1
  n <- nrow(y)
  cs <- colSums(y)
  # mean over pairs j != j' of (1 + y_j y_j') / 2 for each SNP
  mb <- (1 + (cs^2 - colSums(y^2)) / (n * (n - 1))) / 2
  m <- (ncol(y) + tcrossprod(y)) / 2
  b <- (m - sum(mb)) / sum(1 - mb)
  diag(b) <- NA
  dimnames(b) <- list(rownames(x), rownames(x))
  list(beta = b, mb = mb, nsnp = ncol(y))
}
