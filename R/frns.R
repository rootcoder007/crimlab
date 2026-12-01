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
#' With \eqn{p} and \eqn{q} the allele frequencies and \eqn{\theta}{theta} the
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
#' \eqn{\theta}{theta} from 0.01 to 0.03 are usual for large populations, higher
#' for small or isolated ones.
#'
#' The match probability is the chance of the profile in an unrelated
#' person; it is not the chance that the person who matches is innocent,
#' nor that someone else left the trace (see [lrpost()]).
#'
#' The two match probabilities are equations 11.3 of Weir (2020, ch. 11, sec.
#' 11.3.3), from the allelic sampling formula given there and as equation 12.3
#' of Weir (2020, ch. 12).
#'
#' @section A relative as the alternative source:
#' With `rel`, the alternative source is a relative of the person whose
#' profile matches, the relationship given by the probabilities
#' \eqn{k_0, k_1, k_2} that the two share 0, 1 or 2 alleles identical by
#' descent (the names of [kinidx()]: parent, sibling, half, cousin). The
#' four alleles of the two people reduce to the sets that are not
#' identical by descent, and the sampling formula
#' \eqn{\Pr(u \mid n_u \text{ of } n) = [n_u \theta + (1 - \theta)
#' p_u] / [1 + (n - 1) \theta]}{Pr(u | n_u of n) = (n_u theta + (1 -
#' theta) p_u) / (1 + (n - 1) theta)} (Weir 2020, eq. 12.3) gives each
#' set's chance, so that
#' \deqn{P(uu \mid uu) = k_0 M_{uu} + k_1 \frac{2\theta + (1 - \theta)
#' p}{1 + \theta} + k_2,}{P(uu | uu) = k0 M_uu + k1 (2 theta + (1 -
#' theta) p) / (1 + theta) + k2,}
#' \deqn{P(uv \mid uv) = k_0 M_{uv} + k_1 \frac{2\theta + (1 - \theta)
#' (p + q)}{2 (1 + \theta)} + k_2,}{P(uv | uv) = k0 M_uv + k1 (2 theta +
#' (1 - theta)(p + q)) / (2 (1 + theta)) + k2,}
#' with \eqn{M_{uu}}{M_uu} and \eqn{M_{uv}}{M_uv} the unrelated match
#' probabilities above (Weir 2020, sec. 12.2.2.1; checked by derivation
#' from the sampling formula). `mp` is then the chance that the relative
#' has the profile, and `log10lr` the weight of the evidence for the
#' person against the relative as the source. With \eqn{\theta = 0}{theta = 0}
#' and
#' full siblings a homozygote gives \eqn{(1 + p)^2 / 4}, the ratio
#' \eqn{4 / (1 + p)^2} of Weir (2020, sec. 12.2.2). `rel = c(1, 0, 0)`
#' gives the unrelated values. The loci are still multiplied, which
#' assumes that the relationship acts independently at each locus.
#'
#' @section Inbreeding:
#' With `f` above 0 (and \eqn{\theta = 0}{theta = 0}, no `rel`), `mp` is the
#' genotype probability within a population with inbreeding coefficient
#' \eqn{f} (also written \eqn{F_{IS}}), Weir (2020, eq. 12.1):
#' \deqn{P_{uu} = p^2 + f p (1 - p), \quad P_{uv} = 2 p q (1 - f).}{P_uu
#' = p^2 + f p (1 - p), P_uv = 2 p q (1 - f).}
#' It is the chance of the genotype in a person of that population, not a
#' match probability conditional on the matching person's genotype; the
#' combination of `f` with \eqn{\theta}{theta} or `rel` is not provided.
#'
#' @section A reference population of subpopulations:
#' With `w`, the reference population is a mixture of \eqn{S}
#' subpopulations in proportions \eqn{w_s}, and `p` and `q` are matrices
#' with a row per locus and a column per subpopulation. As in the
#' Bayesian networks of Dawid and Mortera (2020, sec. 8.7.2), the
#' alternative source belongs to one subpopulation for all loci, and given
#' it the loci are independent, so
#' \deqn{P = \sum_s w_s \prod_l P_{l}(s),}{P = sum_s w_s prod_l P_l(s),}
#' with \eqn{P_l(s)} the product-rule probability (or that with `f`) at
#' locus \eqn{l} with the frequencies of subpopulation \eqn{s}; this is
#' not the product rule on averaged frequencies. `log10mp` is
#' \eqn{\log_{10} P}{log10 P}, computed as \eqn{m + \log_{10} \sum_s w_s
#' 10^{L_s - m}}{m + log10 sum_s w_s 10^(L_s - m)} with \eqn{L_s} the
#' subpopulation's log10 probability and \eqn{m} their largest; `locus$mp`
#' is the mixed probability of each locus alone, \eqn{\sum_s w_s
#' P_l(s)}{sum_s w_s P_l(s)}, whose product is not \eqn{P}; `sub` gives
#' \eqn{L_s} and the posterior \eqn{w_s 10^{L_s} / \sum_t w_t
#' 10^{L_t}}{w_s 10^L_s / sum_t w_t 10^L_t} of each subpopulation given
#' the profile. `w` is not combined with \eqn{\theta}{theta} or `rel` here.
#'
#' @param p Frequency of the first allele at each locus: numbers above 0 and
#'   at most 1, optionally named by locus, as a numeric vector, a 1-d table, a
#'   list of single numbers or a one-row data frame.
#' @param q Frequency of the second allele at each locus; not read where
#'   `hom` is `TRUE`. Named inputs are matched to `p` by locus name, unnamed
#'   ones by position (only names protect against a mismatch). `NULL`, the
#'   default, gives no second allele, which suits homozygous loci only.
#' @param hom `TRUE` where the genotype is homozygous: one value, or one per
#'   locus, matched to `p` by name when both are named.
#' @param theta The coancestry coefficient: one number from 0 up to, not
#'   including, 1. Default `0`.
#' @param rel `NULL` (an unrelated alternative source) or the relationship
#'   of the alternative source to the person, as in [kinidx()]:
#'   `"parent"`, `"sibling"`, `"half"`, `"cousin"`, or the three
#'   probabilities of sharing 0, 1 and 2 alleles by descent.
#' @param f The inbreeding coefficient: one number from 0 to 1; above 0
#'   only with `theta = 0` and no `rel`. Default `0`.
#' @param w `NULL`, or the proportions of the subpopulations of a mixed
#'   reference population: positive numbers that sum to 1, optionally
#'   named; `p` and `q` are then numeric matrices with one column per
#'   subpopulation (row names name the loci). Only with `theta = 0` and no
#'   `rel`.
#' @section Setting and notation:
#' Loci \eqn{l = 1, \dots, L}{l = 1, ..., L}; at each the profile's
#' alleles of frequencies \eqn{p} (and \eqn{q} for a heterozygote) in the
#' reference population; \eqn{\theta}{theta} the coancestry coefficient
#' (\eqn{F_{ST}}{F_ST}), \eqn{f} the inbreeding coefficient, \eqn{k_0,
#' k_1, k_2} the identity-by-descent probabilities of `rel`, \eqn{w_s}
#' the weights of the subpopulations. `mp` is the match probability at a
#' locus, `log10mp` the base-10 logarithm of their product and `log10lr`
#' its negative.
#'
#' @section Algorithm:
#' Closed forms locus by locus; the product as a sum of base-10
#' logarithms (and, with `w`, the log-sum-exp above), so that a profile of
#' many loci does not underflow.
#'
#' @section Assumptions:
#' Hardy-Weinberg proportions within the (sub)population, independent
#' loci, frequencies known without error (their sampling error is not in
#' the result), and an alternative source drawn from the population given
#' by the frequencies (or the stated relative). The Balding-Nichols
#' formula assumes one \eqn{\theta}{theta} for the population.
#'
#' @return A list: `locus`, a data frame with `locus`, `hom` and `mp`;
#'   `log10mp`, the base-10 logarithm of the profile match probability; and
#'   `log10lr`, the same with the sign changed, the weight of a single-source
#'   match against the alternative source (unrelated, or the relative of
#'   `rel`). With `w`, also `sub`, a data frame with `sub` (the names of
#'   `w`, else the column names of `p`, else numbers), `w`, `log10mp` and
#'   `post` per subpopulation.
#'
#'   Errors: a frequency not above 0 and at most 1, two frequencies of a
#'   heterozygote that sum above 1, loci whose names differ, a `theta`
#'   outside \eqn{[0, 1)}, a `rel` as [kinidx()] refuses it, an `f`
#'   outside \eqn{[0, 1]} or above 0 with `theta` or `rel`, a `w` that
#'   is not positive weights summing to 1, or `w` with `theta` or `rel`,
#'   or `p`, `q` not matrices of its shape.
#' @references Balding, D. J. and Nichols, R. A. (1994). DNA profile match
#'   probability calculation: how to allow for population stratification,
#'   relatedness, database selection and single bands. *Forensic Science
#'   International*, 64(2-3),
#'   125-140. \doi{10.1016/0379-0738(94)90222-4}
#'
#'   National Research Council (1996). *The Evaluation of Forensic DNA
#'   Evidence*. National Academy Press, Washington, DC. Chapter 4.
#'   \doi{10.17226/5141}
#'
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-11}
#'
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12.
#'   Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-12}
#'
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
#'   science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, ch. 8. Chapman and
#'   Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-8}
#' @seealso [kinidx()] for relatives, [dbsrch()] for a database trawl.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
#'      theta = 0.03)
#' # the alternative source a full sibling
#' gtmp(p = 0.1, hom = TRUE, theta = 0.03, rel = "sibling")$locus
#' # two subpopulations, 70 and 30 percent
#' gtmp(p = cbind(a = c(0.1, 0.2), b = c(0.3, 0.1)),
#'      q = cbind(c(0.2, NA), c(0.1, NA)), hom = c(FALSE, TRUE),
#'      w = c(a = 0.7, b = 0.3))$sub
#' @export
gtmp <- function(p, q = NULL, hom = FALSE, theta = 0, rel = NULL, f = 0,
                 w = NULL) {
  if (!is.null(w)) return(.gtmpw(p, q, hom, theta, rel, f, w))
  .Call(C_clab_r_gtmp, p, q, hom, theta, rel, f)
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
#' Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.1 to 7.3.3) set
#' out \eqn{C_{llr}}{Cllr} as the empirical cross-entropy at even prior odds,
#' its split by the pool-adjacent-violators algorithm into discrimination and
#' calibration, and its place in validation.
#'
#' @param same Likelihood ratios from same-source comparisons: positive numbers.
#' @param diff Likelihood ratios from different-source comparisons: positive
#'   numbers.
#' @section Setting and notation:
#' \eqn{\mathrm{LR}_i}{LR_i}, \eqn{i = 1, \dots, N_s}{i = 1, ..., N_s}, the
#' ratios of comparisons known to be of the same source (`same`) and
#' \eqn{\mathrm{LR}_j}{LR_j}, \eqn{j = 1, \dots, N_d}{j = 1, ..., N_d}, of
#' different sources (`diff`).
#'
#' @section Algorithm:
#' A closed form: two means of \eqn{\log_2(1 + x)}{log2(1 + x)}
#' (computed as `log1p` over \eqn{\log 2}{log 2}).
#'
#' @section Assumptions:
#' The comparisons are a fair sample of the casework conditions the
#' system will meet, and the truth of each is known; the cost weighs the
#' two kinds equally (prior odds 1).
#'
#' @return One number, the cost in bits.
#'
#'   Errors: either set empty, or a ratio that is not a positive number.
#' @references Brummer, N. and du Preez, J. (2006). Application-independent
#'   evaluation of speaker detection. *Computer Speech and Language*, 20(2-3),
#'   230-275. \doi{10.1016/j.csl.2005.08.001}
#'
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation
#'   of forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
#'   chapter 7. Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-7}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' ratio, so with \eqn{\pi}{pi} the prior and \eqn{\mathrm{LR}}{LR} the ratio,
#' \deqn{P = \frac{\pi\,\mathrm{LR}}{\pi\,\mathrm{LR} + 1 - \pi} =
#' \frac{1}{1 + (1 - \pi) / (\pi\,\mathrm{LR})}.}{P = pi LR / (pi LR + 1
#' - pi) = 1 / (1 + (1 - pi) / (pi LR)).}
#' The prior is not a matter for the DNA: it comes from the other
#' evidence, and a court may not let an expert state one.
#'
#' The odds form is that of Kaye (2020, ch. 10, sec. 10.3.4). Banks and Tackett
#' (2020, ch. 3, sec. 3.2) work the ELISA example, whose 0.1848 `lrpost(0.997 /
#' 0.015, 0.0034)` reproduces; Sjerps (2020, ch. 14, sec. 14.5.3) discusses
#' reporting a table of prior against posterior probabilities.
#'
#' @param lr Likelihood ratios: positive numbers.
#' @param prior The prior probability of the first hypothesis, strictly
#'   between 0 and 1: one value, or one per ratio, matched to `lr` by name
#'   when both are named with unique names.
#' @section Setting and notation:
#' \eqn{\mathrm{LR}}{LR} the likelihood ratio of the first hypothesis
#' against the second, \eqn{\pi}{pi} the prior probability of the first,
#' \eqn{P} its posterior probability.
#'
#' @section Algorithm:
#' The closed form above, element by element (ratios and priors recycled).
#'
#' @section Assumptions:
#' The two hypotheses are exhaustive and exclusive, and the prior and the
#' ratio are about the same two; the result is only as good as the prior.
#'
#' @return The posterior probabilities, one per ratio, between 0 and 1.
#'
#'   Errors: a ratio that is not a positive number; a prior not strictly
#'   between 0 and 1, or of a length neither 1 nor that of `lr`.
#' @references
#'   Thompson, W. C. and Schumann, E. L. (1987). Interpretation of
#'   statistical evidence in criminal trials: the prosecutor's fallacy and
#'   the defense attorney's fallacy. *Law and Human Behavior*, 11(3),
#'   167-187. \doi{10.1007/BF01044641}
#'
#'   Kaye, D. H. (2020). Forensic statistics in the courtroom. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 10. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-10}
#'
#'   Banks, D. and Tackett, M. (2020). Bayesian methods and forensic inference.
#'   In the same handbook, chapter 3. \doi{10.1201/9780367527709-3}
#'
#'   Sjerps, M. J. (2020). Probabilistic considerations when interpreting
#'   database search and selection effects. In the same handbook, chapter
#'   14. \doi{10.1201/9780367527709-14}
#' @seealso [gtmp()], [kinidx()], [dbsrch()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lrpost(lr = 1e6, prior = 1 / 5e6)
#' @export
lrpost <- function(lr, prior) {
  .Call(C_clab_r_lrpost, lr, prior)
}

#' gtmp() for a reference population of subpopulations (`w`): gtmp() of
#' each column of `p` and `q`, mixed with the weights.
#' @noRd
.gtmpw <- function(p, q, hom, theta, rel, f, w) {
  fn <- "gtmp"
  ok <- is.numeric(w) && length(w) > 0L && !anyNA(w) && all(w > 0)
  if (!ok || abs(sum(w) - 1) > 1e-9) {
    .ckstop(fn, paste("`w` must be positive weights that sum to 1, one per",
                      "subpopulation"))
  }
  th0 <- is.numeric(theta) && length(theta) == 1L && !is.na(theta) &&
    theta == 0
  if (!th0 || !is.null(rel)) {
    .ckstop(fn, "`w` applies only with `theta = 0` and no `rel`")
  }
  ns <- length(w)
  if (!is.matrix(p) || !is.numeric(p) || ncol(p) != ns || !nrow(p)) {
    .ckstop(fn, paste("`p` must be a numeric matrix with one column per",
                      "subpopulation (`w`)"))
  }
  okq <- is.null(q) || (is.matrix(q) && (is.numeric(q) || all(is.na(q))) &&
                          identical(dim(q), dim(p)))
  if (!okq) .ckstop(fn, "`q` must be NULL or a matrix of the shape of `p`")
  col <- function(m, s) {
    v <- as.vector(m[, s])
    names(v) <- rownames(p)
    v
  }
  rs <- lapply(seq_len(ns), function(s) {
    .Call(C_clab_r_gtmp, col(p, s), if (!is.null(q)) col(q, s), hom, 0,
          NULL, f)
  })
  lg <- vapply(rs, function(r) r[["log10mp"]], 0)
  mix <- 0
  for (s in seq_len(ns)) mix <- mix + w[[s]] * rs[[s]][["locus"]][["mp"]]
  m <- max(lg)
  e <- w * 10^(lg - m)
  tot <- m + log10(sum(e))
  sn <- names(w)
  if (is.null(sn)) sn <- colnames(p)
  if (is.null(sn)) sn <- as.character(seq_len(ns))
  loc <- rs[[1L]][["locus"]]
  loc[["mp"]] <- mix
  list(locus = loc, log10mp = tot, log10lr = -tot,
       sub = data.frame(sub = sn, w = as.vector(w), log10mp = lg,
                        post = as.vector(e / sum(e))))
}
