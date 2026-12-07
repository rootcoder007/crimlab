#' Sampling uncertainty of a profile match probability
#'
#' How much a profile's match probability could change because the allele
#' frequencies come from a database of limited size: the frequencies are
#' given the Dirichlet posterior of the database counts, the match
#' probability is computed for draws from it, and an upper quantile of the
#' draws gives a lower bound on the likelihood ratio (the approach Weir
#' 2020, section 11.2, attributes to Beecham and Weir 2011, and Dawid and
#' Mortera 2020, section 8.7.1, describe as a Dirichlet posterior).
#'
#' Errors: `prof` with a marker twice or missing from `cnt`; counts not
#' whole numbers from 0; a marker with no count.
#'
#' @section Setting and notation:
#' At marker \eqn{l} the database holds \eqn{n_{lu}}{n_lu} copies of allele
#' \eqn{u} among \eqn{N_l = \sum_u n_{lu}}{N_l = sum_u n_lu}; \eqn{K_l} alleles
#' are listed (a profile allele not listed is added with count 0). With a
#' symmetric Dirichlet prior of parameter \eqn{a} on the \eqn{K_l}
#' proportions, the posterior is \eqn{\mathrm{Dirichlet}(n_{lu} + a)}{
#' Dirichlet(n_lu + a)}. Only the profile's alleles matter, so the other
#' alleles are merged into one category of parameter \eqn{\sum (n_{lu} +
#' a)}{sum (n_lu + a)} over them, which is exact for a Dirichlet. The
#' profile's match probability is \eqn{\mathrm{MP} = \prod_l
#' m_l(\pi_l)}{MP = prod_l m_l(pi_l)}, \eqn{m_l} the Balding-Nichols formula
#' of [gtmp()] at \eqn{\theta}{theta}.
#'
#' @section Estimators:
#' `mp`: the match probability at the sample proportions \eqn{n_{lu} /
#' N_l}{n_lu / N_l} (0, and the ratio infinite, for an allele unseen).
#' `mean` and `up`: the mean and the `q` quantile (type 7) of
#' \eqn{\mathrm{MP}}{MP} over `nsim` posterior draws; `log10lr` is
#' \eqn{-\log_{10} \mathrm{mp}}{-log10 mp} and `log10lo` \eqn{-\log_{10}
#' \mathrm{up}}{-log10 up}, the ratio not exceeded with posterior
#' probability `q`. For \eqn{\theta = 0}{theta = 0} the posterior mean is
#' known exactly: \eqn{\alpha_u(\alpha_u + 1) / (\alpha_0(\alpha_0 + 1))}{
#' alpha_u (alpha_u + 1) / (alpha_0 (alpha_0 + 1))} for a homozygote and
#' \eqn{2\alpha_u\alpha_v / (\alpha_0(\alpha_0 + 1))}{2 alpha_u alpha_v /
#' (alpha_0 (alpha_0 + 1))} for a heterozygote, \eqn{\alpha_u = n_u +
#' a}{alpha_u = n_u + a}, \eqn{\alpha_0 = N + K a}{alpha_0 = N + K a}; the
#' Monte Carlo mean estimates it.
#'
#' @section Algorithm:
#' Draw \eqn{s} takes, for every marker in order and every category in
#' order (first allele, second allele if different, the rest), the next
#' uniform \eqn{u} of [cunif()] at `seed` and the gamma variate
#' \eqn{G^{-1}(u; \alpha)}{qgamma(u, alpha)}; the proportions are the
#' variates over their sum. The command line draws the same numbers.
#'
#' @section Assumptions:
#' The database is a random sample of the relevant population; markers are
#' independent; the prior parameter \eqn{a} matters for rare alleles
#' (0.5, the default, is Jeffreys's; 1 is uniform).
#'
#' @param prof The profile: a data frame with columns `locus`, `a1`, `a2`.
#' @param cnt The database counts: a data frame with columns `locus`,
#'   `allele` and `n` (whole numbers from 0); every marker of `prof` must
#'   appear.
#' @param theta The coancestry coefficient: from 0, below 1. Default `0`.
#' @param a The Dirichlet prior parameter: one positive number. Default `0.5`.
#' @param q The quantile of the match probability reported: in (0, 1).
#'   Default `0.99`.
#' @param nsim The number of posterior draws: 100 to 1e6. Default `10000`.
#' @param seed `NULL` (one is drawn from R's generator) or a whole number
#'   from 0 to 2147483647.
#' @return A list: `mp`, `mean`, `up`, `log10lr`, `log10lo`; `locus`, a
#'   data frame (`locus`, `a1`, `a2`, `mp`, `mean`, `up`, the marker's own
#'   figures); `nsim`; `seed`, the seed used (drawn when `seed` is `NULL`).
#' @references
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11, section 11.2. Chapman and Hall/CRC, Boca
#'   Raton. \doi{10.1201/9780367527709-11}
#'
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
#'   science. In the same handbook, chapter 8, section 8.7.1.
#'   \doi{10.1201/9780367527709-8}
#' @seealso [gtmp()], [hapmp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
#' cnt <- data.frame(locus = "L", allele = c("a", "b", "c"),
#'                   n = c(20, 40, 140))
#' alfreq(prof, cnt, nsim = 2000, seed = 7)[c("mp", "up", "log10lo")]
#' @export
alfreq <- function(prof, cnt, theta = 0, a = 0.5, q = 0.99, nsim = 10000,
                   seed = NULL) {
  nm <- "alfreq"
  k <- .afck(prof, cnt, theta, a, q, nsim, nm)
  pl <- k[["pl"]]
  g1 <- k[["g1"]]
  g2 <- k[["g2"]]
  seed <- .xpseed(seed, nm)
  cl <- k[["cl"]]
  ca <- k[["ca"]]
  n <- k[["n"]]
  theta <- k[["theta"]]
  a <- k[["a"]]
  q <- k[["q"]]
  nsim <- k[["nsim"]]
  cats <- lapply(seq_along(pl), function(j) {
    .afcat(pl[j], g1[j], g2[j], cl, ca, n, a, nm)
  })
  nc <- vapply(cats, function(z) length(z[["al"]]), 0L)
  u <- matrix(cunif(nsim * sum(nc), seed), sum(nc))
  off <- c(0L, cumsum(nc))
  mpl <- matrix(NA_real_, nsim, length(pl))
  for (j in seq_along(pl)) {
    z <- cats[[j]]
    gv <- stats::qgamma(u[off[j] + seq_len(nc[j]), , drop = FALSE], z[["al"]])
    pr <- t(gv) / colSums(gv)
    mpl[, j] <- .afmp(pr[, 1L], if (z[["hom"]]) NULL else pr[, 2L], theta)
  }
  pt <- vapply(cats, function(z) {
    .afmp(z[["p"]][1L], if (z[["hom"]]) NULL else z[["p"]][2L], theta)
  }, 0)
  tot <- apply(mpl, 1L, prod)
  qq <- function(v) stats::quantile(v, q, names = FALSE, type = 7)
  up <- qq(tot)
  list(mp = prod(pt), mean = mean(tot), up = up, log10lr = -log10(prod(pt)),
       log10lo = -log10(up),
       locus = data.frame(locus = pl, a1 = g1, a2 = g2, mp = pt,
                          mean = colMeans(mpl), up = apply(mpl, 2L, qq)),
       nsim = nsim, seed = seed)
}

#' The arguments checked; the labels and counts as text and numbers.
#' @noRd
.afck <- function(prof, cnt, theta, a, q, nsim, fn) {
  .frdf(prof, c("locus", "a1", "a2"), "prof", fn)
  .frdf(cnt, c("locus", "allele", "n"), "cnt", fn)
  pl <- .frlab(prof[["locus"]], "prof$locus", fn)
  if (!length(pl) || anyDuplicated(pl)) {
    .ckstop(fn, "`prof` must give each marker once")
  }
  g1 <- .frlab(prof[["a1"]], "prof$a1", fn)
  g2 <- .frlab(prof[["a2"]], "prof$a2", fn)
  cl <- .frlab(cnt[["locus"]], "cnt$locus", fn)
  ca <- .frlab(cnt[["allele"]], "cnt$allele", fn)
  n <- cnt[["n"]]
  if (!is.numeric(n) || anyNA(n) || any(n < 0 | n != round(n))) {
    .ckstop(fn, "`cnt$n` must be whole numbers from 0")
  }
  theta <- .cknum(theta, "theta", fn, min = 0, max = 1)
  if (theta == 1) .ckstop(fn, "`theta` must be below 1")
  a <- .cknum(a, "a", fn, positive = TRUE)
  q <- .cknum(q, "q", fn, min = 0, max = 1)
  if (q == 0 || q == 1) .ckstop(fn, "`q` must be in (0, 1)")
  nsim <- .cknum(nsim, "nsim", fn, min = 100, max = 1e6, whole = TRUE)
  list(pl = pl, g1 = g1, g2 = g2, cl = cl, ca = ca, n = n, theta = theta,
       a = a, q = q, nsim = nsim)
}

#' The Dirichlet parameters of the profile's alleles and the rest at one
#' marker, and their sample proportions.
#' @noRd
.afcat <- function(l, x, y, cl, ca, n, a, fn) {
  i <- cl == l
  if (!any(i)) .ckstop(fn, "marker %s of `prof` is not in `cnt`", l)
  al <- ca[i]
  nn <- n[i]
  if (anyDuplicated(al)) {
    .ckstop(fn, "`cnt` lists an allele twice at marker %s", l)
  }
  for (v in setdiff(unique(c(x, y)), al)) {
    al <- c(al, v)
    nn <- c(nn, 0)
  }
  if (sum(nn) == 0) .ckstop(fn, "marker %s has no count in `cnt`", l)
  pa <- unique(c(x, y))
  k <- match(pa, al)
  rest <- setdiff(seq_along(al), k)
  alp <- c(nn[k] + a, if (length(rest)) sum(nn[rest] + a))
  list(al = alp, p = nn[k] / sum(nn), hom = x == y)
}

#' The Balding-Nichols match probability (q NULL: homozygote).
#' @noRd
.afmp <- function(p, q, theta) {
  d <- (1 + theta) * (1 + 2 * theta)
  if (is.null(q)) {
    return((2 * theta + (1 - theta) * p) * (3 * theta + (1 - theta) * p) / d)
  }
  2 * (theta + (1 - theta) * p) * (theta + (1 - theta) * q) / d
}
