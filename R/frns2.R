#' Kinship index
#'
#' The weight of two DNA profiles for a stated relationship against no
#' relationship, locus by locus and overall. Loci are taken as independent;
#' there is no allowance for mutation; coancestry enters through `theta`.
#' See `proof("kinidx")`.
#'
#' With \eqn{k_0, k_1, k_2} the probabilities that the two people share 0,
#' 1 and 2 alleles identical by descent under the stated relationship, the
#' index at a locus is
#' \deqn{\mathrm{KI} = k_0 + k_1 \frac{P(G_2 \mid G_1, 1)}{P(G_2)} + k_2
#' \frac{P(G_2 \mid G_1, 2)}{P(G_2)},}{KI = k0 + k1 P(G2 | G1, 1) / P(G2) +
#' k2 P(G2 | G1, 2) / P(G2),}
#' with \eqn{P(G_2)}{P(G2)} the product-rule chance of the second genotype
#' and \eqn{P(G_2 \mid G_1, j)}{P(G2 | G1, j)} its chance given the first
#' when \eqn{j} alleles are shared by descent. For \eqn{G_1 = ab}{G1 = ab}
#' with frequencies \eqn{p_a, p_b}, the second ratio is
#' \eqn{1/(2 p_a p_b)} when \eqn{G_2 = G_1} is heterozygous,
#' \eqn{1/p_a^2} when it is the homozygote \eqn{aa}, and 0 otherwise; the
#' first adds, for each allele of \eqn{G_1} that \eqn{G_2} carries,
#' \eqn{1/(4 p)} (or \eqn{1/(2 p)} when \eqn{G_2} is homozygous), with
#' \eqn{p} that allele's frequency. The named relationships use
#' \eqn{(k_0, k_1, k_2)} = (0, 1, 0) for parent and child, (1/4, 1/2, 1/4)
#' for full siblings, (1/2, 1/2, 0) for half siblings, grandparent or
#' uncle, and (3/4, 1/4, 0) for first cousins. The combined index is the
#' product over loci, \eqn{\mathrm{KI} = \prod_l \mathrm{KI}_l}{KI =
#' prod_l KI_l}, and `post` is \eqn{\mathrm{KI} / (1 + \mathrm{KI})}{KI / (1
#' + KI)}, the probability of the relationship when it and no relationship
#' were equally likely beforehand.
#'
#' @section Coancestry:
#' With \eqn{\theta}{theta} = `theta` above 0, the alleles of the two
#' people that are not identical by descent are drawn by the sampling
#' formula \eqn{\Pr(y \mid n_y \text{ of } n) = [n_y \theta + (1 -
#' \theta) p_y] / [1 + (n - 1) \theta]}{Pr(y | n_y of n) = (n_y theta +
#' (1 - theta) p_y) / (1 + (n - 1) theta)} (Weir 2020, eq. 12.3), as
#' Weir (2020, sec. 12.2.2.1) does for related people in a structured
#' population. For \eqn{G_1 = ab}{G1 = ab} and \eqn{G_2 = cd}{G2 = cd},
#' with \eqn{\Pr(\cdot \mid S)}{Pr(. | S)} the formula after the
#' alleles \eqn{S},
#' \deqn{P_0 = m \Pr(c \mid ab) \Pr(d \mid abc), \quad P_1 =
#' \sum_{(x, y)} \frac{n_x(ab)}{2} \Pr(y \mid ab), \quad
#' \mathrm{KI} = k_0 + k_1 \frac{P_1}{P_0} + k_2 \frac{1(G_2 =
#' G_1)}{P_0},}{P0 = m Pr(c | ab) Pr(d | abc), P1 = sum_(x, y) n_x(ab) / 2
#' Pr(y | ab), KI = k0 + k1 P1 / P0 + k2 1(G2 = G1) / P0,}
#' where \eqn{m} is 2 for a heterozygous \eqn{G_2}{G2} and 1 otherwise,
#' the sum runs over the orderings \eqn{(x, y)} of \eqn{G_2}{G2} (one
#' for a homozygote: \eqn{x} the allele shared by descent, \eqn{y} the
#' other), and \eqn{n_x(ab)} counts \eqn{x} in \eqn{G_1}{G1}. With
#' \eqn{\theta = 0}{theta = 0} this is the index above. For example
#' \eqn{G_1 = uv}{G1 = uv}, \eqn{G_2 = uw}{G2 = uw} gives
#' \eqn{k_0 + k_1 (1 + 2\theta) / (4 [\theta + (1 - \theta) p_u])}{k0 +
#' k1 (1 + 2 theta) / (4 (theta + (1 - theta) p_u))}. The frequency of an
#' allele of \eqn{G_2}{G2} that \eqn{G_1}{G1} lacks cancels, so `freq`
#' still holds only those of `g1`.
#'
#' The index weighs the DNA for one relationship against one alternative;
#' it is not the probability that the people are related, and `post`
#' depends on prior odds of 1 that a court or analyst may not accept.
#' Frequencies must come from a database for the relevant population; a
#' locus with a mutation between true relatives can give an index of 0.
#'
#' The k-coefficients and the ratios of a relationship against unrelated are
#' Tables 12.1 to 12.3 of Weir (2020, ch. 12); sec. 12.2.2.1 there adds
#' population structure (\eqn{\theta}{theta}).
#'
#' @param g1,g2 The two genotypes: two-column matrices of allele labels, one
#'   row per locus (row names name the loci), or two alleles for one locus.
#' @param freq The population frequencies of the alleles of `g1`, same shape.
#'   When `g1`, `g2` and `freq` all have row names, their rows are matched
#'   to `g1` by locus name (an error lists loci that differ); otherwise by
#'   position, so only names protect against a mismatch.
#' @param rel The relationship: `"parent"`, `"sibling"`, `"half"` (half
#'   siblings, grandparent or uncle) or `"cousin"`, or the three
#'   probabilities of sharing 0, 1 and 2 alleles by descent. Names are
#'   matched exactly, in lower case. Default `"parent"`.
#' @param theta The coancestry coefficient: one number from 0 up to, not
#'   including, 1 (0, the default, ignores population structure).
#' @section Setting and notation:
#' Two people with genotypes \eqn{G_1}{G1} (`g1`) and \eqn{G_2}{G2}
#' (`g2`) at loci \eqn{l}; \eqn{p_a, p_b}{p_a, p_b} the frequencies of
#' the alleles of \eqn{G_1}{G1} (`freq`); \eqn{(k_0, k_1, k_2)} of `rel`;
#' \eqn{\theta}{theta} the coancestry coefficient. \eqn{\mathrm{KI}_l}{KI_l}
#' the index of locus \eqn{l}, \eqn{\mathrm{KI}}{KI} their product.
#'
#' @section Algorithm:
#' Closed forms locus by locus, the product as a sum of base-10
#' logarithms; no iteration.
#'
#' @section Assumptions:
#' Independent loci, Hardy-Weinberg proportions, no mutation, no
#' relatives other than the stated one, frequencies known without error.
#'
#' @return A list: `locus`, a data frame with `locus` and `idx`; `log10idx`,
#'   the base-10 logarithm of the combined index; and `post`, the probability
#'   of the relationship at even prior odds.
#'
#'   Errors: genotypes or frequencies of different shapes, or loci whose
#'   names differ; a frequency not above 0 and at most 1, or two different
#'   frequencies for the alleles of a homozygote; a `rel` that is not one of
#'   the names nor three probabilities from 0 that sum to 1; a `theta`
#'   outside \eqn{[0, 1)}.
#' @references
#'   Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence:
#'   Statistical Genetics for Forensic Scientists*. Sinauer Associates,
#'   Sunderland, MA. Chapter 7.
#'
#'   Weir, B. S., Anderson, A. D. and Hepler, A. B. (2006). Genetic
#'   relatedness analysis: modern data and new challenges. *Nature Reviews
#'   Genetics*, 7(10), 771-780. \doi{10.1038/nrg1960}
#'
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12.
#'   Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-12}
#' @seealso [patidx()] for paternity with the mother typed, [gtmp()] for a
#'   match with an unrelated person or (`rel`) a relative.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), rel = "sibling")
#' kinidx(g1 = c(12, 14), g2 = c(12, 15), freq = c(0.1, 0.2), rel = "half",
#'        theta = 0.03)$locus
#' @export
kinidx <- function(g1, g2, freq, rel = "parent", theta = 0) {
  .Call(C_clab_r_kinidx, g1, g2, freq, rel, theta)
}

#' Paternity index
#'
#' The weight of the DNA evidence that an alleged father is the father of a
#' child, against an unrelated man, locus by locus and overall. With the
#' mother's genotype the index uses the allele the child must have received
#' from the father; without it the index is the parent-child [kinidx()].
#' Without `mu` there is no allowance for mutation, so one inconsistent
#' locus gives an index of 0; with `mu` such a locus gets the index of a
#' single mutation (below). See `proof("patidx")`.
#'
#' With the mother typed, the index at a locus is
#' \deqn{\mathrm{PI} = \frac{X}{Y}, \quad X = \tfrac{1}{4} \sum_{g \in M}
#' \sum_{h \in F} 1(\{g, h\} = C), \quad Y = \tfrac{1}{2} \sum_{g \in M}
#' p_{C \setminus g},}{PI = X / Y, X = (1/4) sum_(g in M) sum_(h in F)
#' 1({g, h} = C), Y = (1/2) sum_(g in M) p(C minus g),}
#' with \eqn{M} and \eqn{F} the two alleles of the mother and of the
#' alleged father, \eqn{C} the child's genotype, and
#' \eqn{p_{C \setminus g}}{p(C minus g)} the frequency of the child's
#' other allele when the mother passes \eqn{g} (0 when \eqn{g} is not in
#' \eqn{C}). \eqn{X} is the chance of the child's genotype given the
#' mother and the alleged father, \eqn{Y} its chance given the mother and
#' an unrelated man. The combined index is the product over loci and
#' `post` is \eqn{\mathrm{PI} / (1 + \mathrm{PI})}{PI / (1 + PI)}, as for
#' [kinidx()]. A probability of paternity at prior odds of 1 is a
#' convention, not a finding: other priors give other values.
#'
#' With \eqn{\theta}{theta} = `theta` above 0 (Weir 2020, sec. 12.2.2.2,
#' Table 12.4), \eqn{X} is unchanged and the paternal allele of an
#' unrelated father is drawn after the four alleles of the mother and the
#' alleged father, by the sampling formula of [kinidx()]:
#' \deqn{Y = \tfrac{1}{2} \sum_{g \in M} 1(g \in C) \frac{n_y \theta +
#' (1 - \theta) p_y}{1 + 3\theta}, \quad y = C \setminus g,}{Y = (1/2)
#' sum_(g in M) 1(g in C) (n_y theta + (1 - theta) p_y) / (1 + 3 theta),
#' y = C minus g,}
#' with \eqn{n_y} the copies of \eqn{y} among those four alleles. Every
#' row of Table 12.4 follows; the row with mother \eqn{uv}, child
#' \eqn{uu} and alleged father \eqn{uv} prints \eqn{\pi_v}{pi_v} where the
#' derivation, and its value \eqn{1/(2 p_u)} at \eqn{\theta = 0}{theta = 0},
#' give
#' \eqn{\pi_u}{pi_u}. Without the mother, `theta` goes to [kinidx()].
#'
#' \strong{Mutation.} With `mu` (and the mother typed), at a locus where
#' the trio is inconsistent (\eqn{X = 0}{X = 0}) the numerator counts every
#' way with exactly one mutation, either the alleged father's allele
#' \eqn{h}{h} becoming the child's paternal allele \eqn{y}{y} or the
#' mother's \eqn{g}{g} becoming the child's maternal one, while the
#' denominator keeps its no-mutation value (Buckleton, Bright and Taylor
#' 2016, ch. 11, "Mutation", pp. 386-390):
#' \deqn{X = \tfrac14 \sum_{g \in M} \sum_{h \in F} \big[1(g = c_1)
#' \mu^P_{h \to c_2} + 1(h = c_1) \mu^M_{g \to c_2}\big] + (c_1
#' \leftrightarrow c_2),}{X = (1/4) sum_(g in M) sum_(h in F) [1(g = c1)
#' muP(h -> c2) + 1(h = c1) muM(g -> c2)] + (the same with c1 and c2
#' swapped),}
#' each term only when the allele changes (the swap is not repeated for a
#' homozygous child). Double mutations and the \eqn{(1 - \mu)}{(1 - mu)}
#' factors are left out, as the book does ("a lot to complexity" for
#' "very little to accuracy", p. 387); at consistent loci the index is the
#' one without mutation. The transition probabilities follow the book's
#' advice when allele-specific rates are unavailable (p. 390): the locus
#' rate times the share of mutations of that step size, half of it each
#' way, \deqn{\mu_{x \to y} = \mu \, s_k / 2, \quad k = |x - y|,}{mu(x
#' -> y) = mu s_k / 2, k = |x - y|,}
#' with \eqn{s_k}{s_k} = `steps[k]` (\eqn{k}{k} a whole number of repeats up
#' to `length(steps)`; 0 otherwise, so a microvariant change has no
#' mutation route), \eqn{\mu}{mu} = `mu` for the father and `mum` for the
#' mother. For mother \eqn{A_M A_M}{AM AM}, alleged father \eqn{A_1 A_2}{A1
#' A2} and child \eqn{A_M A_P}{AM AP} this is the book's \deqn{\mathrm{PI}
#' \approx \frac{\mu^P_{A_1 \to A_P} + \mu^P_{A_2 \to A_P}}{2 p_{A_P}}}{PI ~
#' (muP(A1 -> AP) + muP(A2 -> AP)) / (2 p_AP)}
#' (p. 388), and for mother \eqn{ab}{ab}, child \eqn{ac}{ac}, alleged
#' father \eqn{aa}{aa} its \eqn{(\mu^M_{a \to c} + \mu^M_{b \to c} +
#' \mu^P_{a \to c}) / p_c}{(muM(a -> c) + muM(b -> c) + muP(a -> c)) / p_c}
#' (p. 388, after Dawid et al.). The book's description of the uniform,
#' proportional, decreasing and stepwise-stationary models of Dawid et
#' al. gives no formulas, so they are not offered. Alleles must be repeat
#' numbers when `mu` is given; `mu` with `theta` above 0 is refused (the
#' book's formulas have no coancestry), and so is `mu` without the mother.
#' The first edition of the book (2005) was not available to check; the
#' citation is to the second.
#'
#' Dawid and Mortera (2020, ch. 8, sec. 8.5.2) work a disputed paternity case at
#' marker D7S820 (likelihood ratio 3.01, which this function reproduces); Weir
#' (2020, ch. 12, Table 12.4) gives the paternity index for structured
#' populations, with \eqn{\theta}{theta}.
#'
#' @param child,father Genotypes: two-column matrices of allele labels, one
#'   row per locus, or two alleles for one locus.
#' @param freq The population frequencies of the child's alleles, same shape.
#' @param mother `NULL`, or the mother's genotype in the same form. When all
#'   the tables have row names, their rows are matched to `child` by locus
#'   name; otherwise by position.
#' @section Setting and notation:
#' At each locus \eqn{C}, \eqn{M}, \eqn{F} the genotypes of the child,
#' the mother (`mother`) and the alleged father (`father`), \eqn{p_y} the
#' frequency of allele \eqn{y} (`freq`, of the child's alleles),
#' \eqn{\theta}{theta}; \eqn{X}, \eqn{Y} and \eqn{\mathrm{PI} = X / Y}{PI =
#' X / Y} as above.
#'
#' @section Algorithm:
#' A closed form at each locus (the sums run over the two alleles of each
#' parent); the product as a sum of base-10 logarithms.
#'
#' @section Assumptions:
#' The mother is the child's mother; the alternative father is unrelated
#' to the alleged one; Mendelian transmission without mutation; independent
#' loci and frequencies known without error.
#'
#' @inheritParams kinidx
#' @param mu `NULL` for no mutation, or the paternal mutation rate per
#'   locus (one value, or one per locus).
#' @param mum The maternal mutation rate per locus (0: maternal mutation
#'   not considered). Default `0`.
#' @param steps The shares \eqn{s_1, s_2, \dots}{s_1, s_2, ...} of
#'   mutations of one, two, ... repeat steps (the book's example: 0.9 for
#'   single steps). Default `0.9`.
#' @return A list: `locus`, a data frame with `locus` and `idx` (`NaN` where
#'   the mother's genotype rules her out as mother); `log10idx`; and `post`,
#'   the probability of paternity at even prior odds.
#' @references
#'   Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence:
#'   Statistical Genetics for Forensic Scientists*. Sinauer Associates,
#'   Sunderland, MA. Chapter 7.
#'
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science.
#'   In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 8. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-8}
#'
#'   Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12.
#'   Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-12}
#'
#'   Buckleton, J. S., Bright, J.-A. and Taylor, D. (eds.) (2016).
#'   *Forensic DNA Evidence Interpretation*, 2nd ed. CRC Press, Boca Raton.
#'   Chapter 11, Parentage testing: "Mutation", pp. 386-390.
#'   ISBN 978-1-4822-5892-9 (eBook).
#' @seealso [kinidx()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
#'        mother = c(12, 12))
#' patidx(child = c(12, 12), father = c(12, 12), freq = c(0.1, 0.1),
#'        mother = c(12, 12), theta = 0.03)$locus
#' # an apparent one-step paternal mutation, rate 0.002
#' patidx(child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2),
#'        mother = c(12, 12), mu = 0.002)$locus
#' @export
patidx <- function(child, father, freq, mother = NULL, theta = 0,
                   mu = NULL, mum = 0, steps = 0.9) {
  .Call(C_clab_r_patidx, child, father, freq, mother, theta, mu, mum, steps)
}

#' Mixture likelihood ratio
#'
#' The weight of a DNA mixture at one locus for one account of who
#' contributed against another. Each account names the alleles of the
#' mixture its known contributors do not explain and the number of unknown
#' contributors who must explain them. Peak heights, drop-out and coancestry
#' are not modelled. See `proof("mixlr")`.
#'
#' With no alleles to explain and one unknown, the denominator is the chance
#' a random person is not excluded from the mixture.
#'
#' With \eqn{P = \sum_i p_i}{P = sum_i p_i} the summed frequency of the alleles
#' in the
#' mixture, \eqn{U} the alleles left unexplained and \eqn{x} the number of
#' unknown contributors, the chance that \eqn{x} unrelated people carry
#' only alleles of the mixture and between them every allele of \eqn{U}
#' is, by inclusion and exclusion,
#' \deqn{P_x(U) = \sum_{T \subseteq U} (-1)^{|T|} \Big(P - \sum_{j \in T}
#' p_j\Big)^{2x},}{P_x(U) = sum_(T subset of U) (-1)^|T| (P - sum_(j in T)
#' p_j)^(2x),}
#' (0 when \eqn{U} has more than \eqn{2x} alleles), and
#' \eqn{\mathrm{LR} = P_{x_p}(U_p) / P_{x_d}(U_d)}{LR = P_xp(U_p) /
#' P_xd(U_d)} (Weir et al. 1997). Combine loci by multiplying their ratios.
#' A mixture read without peak heights can be explained in more ways than
#' the two accounts compared; the ratio weighs only those two.
#'
#' Weir (2020, ch. 11, sec. 11.2) discusses the probability of a random man not
#' excluded, which is `den` with no alleles to explain and one unknown.
#'
#' @param p The population frequencies of the alleles in the mixture: named
#'   numbers above 0 with a sum of at most 1.
#' @param np,nd The alleles left unexplained under the first and the second
#'   account: names of `p` (or `character(0)`), at most 20.
#' @param xp,xd The number of unknown contributors under each account.
#' @section Setting and notation:
#' At one locus, \eqn{p_i} the frequencies of the alleles of the mixture
#' (`p`), \eqn{P} their sum; for the prosecution (`np`, `xp`) and the
#' defence (`nd`, `xd`) accounts, \eqn{x} the unknown contributors and
#' \eqn{U} the alleles they must explain (names of `p`).
#'
#' @section Algorithm:
#' The inclusion-exclusion sum over the \eqn{2^{|U|}}{2^|U|} subsets of
#' \eqn{U} (a closed form).
#'
#' @section Assumptions:
#' Unknown contributors unrelated to everyone and to each other, in
#' Hardy-Weinberg proportions, with no drop-out and no drop-in: every
#' allele of every contributor is in the mixture and every allele of the
#' mixture comes from a contributor.
#'
#' @return A named numeric vector: `num` (\eqn{P_{x_p}(U_p)}{P_xp(U_p)}),
#'   `den` (\eqn{P_{x_d}(U_d)}{P_xd(U_d)}) and `lr`, their ratio (`Inf` or
#'   `NaN` when `den` is 0).
#'
#'   Errors: `p` unnamed, with repeated names, a value not above 0 and at
#'   most 1, or a sum above 1; alleles that are not names of `p`, or more
#'   than 20; a negative number of unknowns.
#' @seealso [gtmp()] for a single-source profile.
#' @references Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I.,
#'   Walsh, K. A. J. and Buckleton, J. (1997). Interpreting DNA mixtures.
#'   *Journal of Forensic Sciences*, 42(2), 213-222.
#'   \doi{10.1520/JFS14100J}
#'
#'   Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 11. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-11}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # victim explains a and b; suspect would explain c and d
#' p <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15)
#' mixlr(p, np = character(0), xp = 0, nd = c("c", "d"), xd = 1)
#' @export
mixlr <- function(p, np, xp, nd, xd) {
  .Call(C_clab_r_mixlr, p, np, xp, nd, xd)
}

#' Database search
#'
#' What a match found by trawling a database is worth. `np` is the bound of
#' the second National Research Council report: the match probability times
#' the number of profiles searched. `any` is the exact chance of at least one
#' chance match among that many unrelated profiles, never above `np`. `post`
#' takes the other view (Balding and Donnelly): everyone else in the database
#' was excluded, so among `pop` possible sources with equal prior the matching
#' person's probability of being the source goes up, not down. See
#' `proof("dbsrch")`.
#'
#' With \eqn{m} the match probability, \eqn{n} the profiles searched and
#' \eqn{N} the possible sources,
#' \deqn{\mathrm{np} = \min(1, n m), \quad \mathrm{any} = 1 - (1 - m)^n,
#' \quad \mathrm{post} = \frac{1}{1 + (N - n) m}.}{np = min(1, n m), any =
#' 1 - (1 - m)^n, post = 1 / (1 + (N - n) m).}
#' `post` assumes every one of the \eqn{N} possible sources was equally
#' likely beforehand and that the others are unrelated to the matching
#' person; relatives, or other evidence, change it. None of the three is
#' the chance that the matching person is innocent of the offence.
#'
#' Sjerps (2020, ch. 14, secs. 14.2 and 14.4) derives `post`, whose odds are
#' \eqn{1 / ((N - n) m)} under equal priors, and the expected count \eqn{n m}
#' and the chance \eqn{1 - (1 - m)^n}{1 - (1 - m)^n} of at least one
#' adventitious match.
#'
#' @section Prior, two pairs of hypotheses, and Dawid's factor:
#' Following Sjerps (2020, sec. 14.2-14.3, after Dawid 2001), the evidence
#' \eqn{E} is that one person, Smith, of the \eqn{n} in the database
#' matches and the others do not; \eqn{\pi}{pi} = `prior` is the prior
#' probability that Smith is the donor and \eqn{\delta}{delta} = `delta` that
#' the donor is in the database (\eqn{\pi \le \delta}{pi <= delta}).
#' For \eqn{H_1}{H1}: Smith is the donor, against \eqn{H_2}{H2}: he is
#' not, and for \eqn{H_1'}{H1'}: the donor is in the database, against
#' \eqn{H_2'}{H2'}: he is not,
#' \deqn{\mathrm{lrs} = \frac{1 - \pi}{(1 - \delta) m}, \quad
#' \mathrm{lrd} = \frac{\pi}{\delta m}, \quad \mathrm{fac} =
#' \frac{\pi / (1 - \pi)}{\delta / (1 - \delta)},}{lrs = (1 - pi) /
#' ((1 - delta) m), lrd = pi / (delta m), fac = (pi / (1 - pi)) / (delta /
#' (1 - delta)),}
#' and both pairs give the posterior odds \eqn{\pi / ((1 - \delta)
#' m)}{pi / ((1 - delta) m)}, so `post` \eqn{= 1 / (1 + (1 - \delta)
#' m / \pi)}{= 1 / (1 + (1 - delta) m / pi)}. `fac`, at most 1, is the
#' factor moved from the prior odds to the likelihood ratio when the
#' second pair replaces the first: `lrd = fac * lrs`. With `pop` the
#' priors are uniform, \eqn{\pi = 1/N}{pi = 1/N} and \eqn{\delta = n/N}{delta =
#' n/N}, which
#' gives \eqn{\mathrm{lrs} = (N - 1)/((N - n) m)}{lrs = (N - 1) / ((N - n)
#' m)}, \eqn{\mathrm{lrd} = 1/(n m)}{lrd = 1 / (n m)} and the `post`
#' above. With \eqn{n = N} (`delta` of 1), `lrs` is infinite and `post`
#' 1. The match probability is treated as known and the same for everyone;
#' relatives and its estimation error are not allowed for.
#'
#' @section Matching pairs within the database:
#' `pair` is the chance that a database of \eqn{n} unrelated profiles, each
#' of profile probability \eqn{m}, holds at least one pair of matching
#' profiles (the birthday problem; Sjerps 2020, sec. 14.4):
#' \deqn{\mathrm{pair} = 1 - \prod_{k=1}^{n-1} (1 - k m) \approx 1 -
#' e^{-n(n-1)m/2}.}{pair = 1 - prod_(k = 1)^(n - 1) (1 - k m), about 1 -
#' exp(-n (n - 1) m / 2).}
#' The product is computed exactly, as the sum of \eqn{\log(1 - k m)}{log(1
#' - k m)}, for \eqn{n} up to \eqn{10^7}; above that from the first three
#' terms of its series, \eqn{-\sum_j m^j S_j / j}{-sum_j m^j S_j / j} with
#' \eqn{S_j = \sum_{k<n} k^j}{S_j = sum_(k < n) k^j}, whose omitted terms
#' are below double precision wherever `pair` is not already 1. `pair` is 1
#' when \eqn{(n - 1) m \ge 1}{(n - 1) m >= 1}, 0 for \eqn{n = 1}, and
#' `NA` when \eqn{n} is not a whole number.
#'
#' @section Setting and notation:
#' \eqn{m} the profile's match probability, \eqn{n} the database size,
#' \eqn{N} the possible sources (`pop`), \eqn{\pi}{pi} and
#' \eqn{\delta}{delta} the priors of the section above.
#'
#' @section Algorithm:
#' Closed forms; `pair` by the sum of logarithms or the series above.
#'
#' @param mp The profile match probability: one number above 0 and at most 1.
#' @param n The number of profiles searched, the match included.
#' @param pop `NULL`, or the number of possible sources, at least `n`.
#' @param prior,delta `NULL`, or (both together, not with `pop`) the prior
#'   probability that the matching person is the donor and that the donor
#'   is in the database: one number each, \eqn{0 < \pi \le \delta <
#'   1}{0 < prior <= delta < 1}.
#' @return A named numeric vector: `np`, `any`; when `pop` or `prior` and
#'   `delta` are given, `post`, `lrs`, `lrd` and `fac`; and `pair`.
#'
#'   Errors: `mp` not above 0 and at most 1; `n` below 1; `pop` below `n`;
#'   `pop` with `prior` or `delta`; `prior` or `delta` alone or outside
#'   \eqn{0 < \pi \le \delta < 1}{0 < prior <= delta < 1}.
#' @references
#'   National Research Council (1996). *The Evaluation of Forensic DNA
#'   Evidence*. National Academy Press, Washington, DC. Chapter 5.
#'   \doi{10.17226/5141}
#'
#'   Balding, D. J. and Donnelly, P. (1996). Evaluating DNA profile
#'   evidence when the suspect is identified through a database search.
#'   *Journal of Forensic Sciences*, 41(4), 603-607.
#'   \doi{10.1520/JFS13961J}
#'
#'   Dawid, A. P. (2001). Comment on Stockmarr's "Likelihood ratios for
#'   evaluating DNA evidence when the suspect is found through a database
#'   search". *Biometrics*, 57(3), 976-978.
#'   \doi{10.1111/j.0006-341X.2001.975_3_3.x}
#'
#'   Sjerps, M. J. (2020). Probabilistic considerations when interpreting
#'   database search and selection effects. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, ch. 14. Chapman and Hall/CRC, Boca Raton.
#'   ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-14}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
#' # a prior from other evidence; a database of 100000 profiles
#' dbsrch(mp = 1e-9, n = 1e5, prior = 1e-6, delta = 0.3)
#' @export
dbsrch <- function(mp, n, pop = NULL, prior = NULL, delta = NULL) {
  f <- "dbsrch"
  r <- .Call(C_clab_r_dbsrch, mp, n, pop)
  hp <- !is.null(prior) || !is.null(delta)
  if (hp && !is.null(pop)) {
    .ckstop(f, "give `pop`, or `prior` and `delta`, not both")
  }
  m <- as.double(mp)
  nv <- as.double(n)
  if (hp) {
    .dbpd(prior, delta, f)
    r <- .dbpost(r, m, as.double(prior), as.double(delta), TRUE)
  } else if (!is.null(pop)) {
    r <- .dbpost(r, m, 1 / as.double(pop), nv / as.double(pop), FALSE)
  }
  c(r, pair = .dbpair(m, nv))
}

#' Log-likelihood-ratio cost after recalibration
#'
#' Splits the cost of a set of likelihood ratios into `min`, their cost after
#' recalibration with the pool-adjacent-violators algorithm, which keeps
#' their order and gives each block of pooled ratios the value that costs
#' that block least, and `cal`, the rest (`cllr - min`). That `min` is the
#' least cost of every order-keeping recalibration, so that `cal` is never
#' negative, is not proved. A system can separate the two kinds of comparison
#' well and still report ratios that are too large or too small. See
#' `proof("cllrmin")` and `proof("lrcal")`.
#'
#' With \eqn{N_s} same-source and \eqn{N_d} different-source ratios,
#' \deqn{C_{\mathrm{llr}} = \frac{1}{2 \log 2} \Big(\frac{1}{N_s}
#' \sum_{i} \log(1 + 1/\mathrm{LR}_i) + \frac{1}{N_d} \sum_{j} \log(1 +
#' \mathrm{LR}_j)\Big),}{Cllr = (1 / (2 log 2)) ((1 / N_s) sum_i log(1 +
#' 1 / LR_i) + (1 / N_d) sum_j log(1 + LR_j)),}
#' the first sum over the same-source and the second over the
#' different-source ratios, and `min` is the same cost of the ratios of
#' [lrcal()]. The values are in bits: 0 is perfect, 1 is a system that
#' always reports 1.
#'
#' Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.2 and 7.3.3) set
#' out this split into discrimination and calibration and its place in
#' validation.
#'
#' @section Setting and notation:
#' \eqn{\mathrm{LR}_i}{LR_i} (\eqn{N_s} same-source) and
#' \eqn{\mathrm{LR}_j}{LR_j} (\eqn{N_d} different-source) as in [cllr()];
#' `min` the cost of the calibrated ratios of [lrcal()].
#'
#' @section Algorithm:
#' The pool-adjacent-violators fit of [lrcal()] (one pass over the sorted
#' ratios, \eqn{O(N \log N)}{O(N log N)} for the sort), then the cost of
#' both sets of ratios in closed form.
#'
#' @section Assumptions:
#' As for [cllr()]; in addition the calibration is fitted to the same
#' data, so `min` is optimistic for new data.
#'
#' @inheritParams cllr
#' @return A named numeric vector: `cllr`, `min` and `cal`, with
#'   `cllr = min + cal`.
#' @references Brummer, N. and du Preez, J. (2006). Application-independent
#'   evaluation of speaker detection. *Computer Speech and Language*, 20(2-3),
#'   230-275. \doi{10.1016/j.csl.2005.08.001}
#'
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation
#'   of forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
#'   chapter 7. Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-7}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' cllrmin(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#' @export
cllrmin <- function(same, diff) {
  .Call(C_clab_r_cllrmin, same, diff)
}

#' Calibrated likelihood ratios
#'
#' Recalibrates a set of likelihood ratios against the truth with the
#' pool-adjacent-violators algorithm, keeping their order. The result can
#' hold 0 and `Inf`: the data never contradicted those ratios. See
#' `proof("lrcal")`.
#'
#' All the ratios are sorted together (ties kept as one block) and each
#' is given the share \eqn{\hat q}{q} of same-source comparisons in its
#' block, the blocks pooled until those shares never fall as the ratio
#' grows (Ayer et al. 1955). The calibrated ratio is that share turned
#' back into a ratio, with the prior odds of the set removed:
#' \deqn{\mathrm{LR}^{\mathrm{cal}} = \frac{\hat q}{1 - \hat q}
#' \frac{N_d}{N_s},}{LR_cal = q / (1 - q) N_d / N_s,}
#' with \eqn{N_s} and \eqn{N_d} the numbers of same-source and
#' different-source ratios. The calibration is fitted to these data: on
#' the same data it flatters a system, so judge it on a separate set.
#'
#' Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, sec. 7.3.2) give the
#' pool-adjacent-violators algorithm as the means of separating discrimination
#' from calibration.
#'
#' @section Setting and notation:
#' \eqn{N_s}, \eqn{N_d} as in [cllr()]; \eqn{\hat q}{q} the share of
#' same-source comparisons in a pooled block of the sorted ratios.
#'
#' @section Algorithm:
#' Sort all \eqn{N_s + N_d}{N_s + N_d} ratios, form a block per distinct
#' value, then merge adjacent blocks while a share falls (pool adjacent
#' violators); each ratio takes its block's share, mapped as above.
#'
#' @section Assumptions:
#' The truth of every comparison is known and the set represents casework;
#' only the order of the ratios is used.
#'
#' @inheritParams cllr
#' @return A list: `same` and `diff`, the calibrated ratios in the order
#'   given.
#' @references
#'   Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E.
#'   (1955). An empirical distribution function for sampling with
#'   incomplete information. *The Annals of Mathematical Statistics*,
#'   26(4), 641-647. \doi{10.1214/aoms/1177728423}
#'
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation
#'   of forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K.,
#'   Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
#'   chapter 7. Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-7}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lrcal(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#' @export
lrcal <- function(same, diff) {
  .Call(C_clab_r_lrcal, same, diff)
}

#' Tippett plot
#'
#' For each value on the axis, the share of same-source and of
#' different-source likelihood ratios above it. A good system keeps the
#' same-source curve high to the right of 0 and the different-source curve
#' low; where each crosses 0 shows the rate of misleading evidence.
#' `proof()` records no theorem for this plot.
#'
#' The curves are drawn against \eqn{\log_{10}}{log10} of the ratio: a
#' point at \eqn{t} has height
#' \eqn{\frac{1}{N}\#\{i : \log_{10}\mathrm{LR}_i \ge t\}}{(1 / N)
#' #{i : log10 LR_i >= t}} over the \eqn{N} ratios of that kind. The
#' height of the different-source curve at 0 is the rate of misleading
#' evidence in favour of the same source; one minus the height of the
#' same-source curve just above 0 is the rate in favour of different
#' sources.
#'
#' Aitken and Taroni (2020, ch. 1, sec. 1.12) describe Tippett plots and the
#' rates of misleading evidence read off them; they count the values greater
#' than a point, the curves here those at or above it, which differs only at
#' ties.
#'
#' @section Setting and notation:
#' \eqn{\mathrm{LR}_i}{LR_i} of each kind as in [cllr()], \eqn{t} a point
#' on the \eqn{\log_{10}}{log10} axis, \eqn{N} the ratios of the kind.
#'
#' @section Algorithm:
#' Each kind sorted; the share at or above each of its distinct values (a
#' step function), in closed form.
#'
#' @section Assumptions:
#' The curves describe the given comparisons; read as rates of
#' misleading evidence they assume the comparisons represent casework.
#'
#' @inheritParams cllr
#' @inheritParams plot.cgba
#' @return Invisibly, a list of two data frames, `same` and `diff`, each with
#'   `log10lr` and `share` (the share of ratios at or above it).
#' @references Meuwly, D., Ramos, D. and Haraksim, R. (2017). A guideline
#'   for the validation of likelihood ratio methods used for forensic
#'   evidence evaluation. *Forensic Science International*, 276, 142-153.
#'   \doi{10.1016/j.forsciint.2016.03.048}
#'
#'   Aitken, C. and Taroni, F. (2020). The history of forensic inference and
#'   statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-1}
#' @seealso [cllr()], [eceplt()].
#' @srrstats {EA5.0} Curves differ by line type, not colour, and no
#'   typeface or text size is set.
#' @srrstats {EA5.0b} No colour is used, so colour vision does not matter.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' tipplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
#' @export
tipplt <- function(same, diff, ...) {
  r <- .Call(C_clab_r_tipplt, same, diff)
  s <- r[["same"]]
  d <- r[["diff"]]
  graphics::plot(range(s[["log10lr"]], d[["log10lr"]]), c(0, 1), type = "n",
                 xlab = "log10 likelihood ratio",
                 ylab = "share of ratios at or above", ...)
  graphics::lines(s[["log10lr"]], s[["share"]], type = "s", lty = 1)
  graphics::lines(d[["log10lr"]], d[["share"]], type = "s", lty = 2)
  graphics::abline(v = 0, lty = 3)
  graphics::legend("bottomleft", c("same source", "different source"),
                   lty = 1:2, bty = "n")
  invisible(r)
}

#' Empirical cross-entropy plot
#'
#' The information a set of likelihood ratios still leaves missing, across
#' prior odds: for the ratios as reported, for the same ratios after
#' calibration, and for a system that always reports 1. Reported ratios above
#' the last curve do harm at that prior. At even prior odds the first two
#' curves pass through the values of [cllrmin()]. `proof()` records no
#' theorem for this plot.
#'
#' With prior log10 odds \eqn{o}, prior odds \eqn{O = 10^o} and prior
#' probability \eqn{\pi = O / (1 + O)}{pi = O / (1 + O)}, the empirical
#' cross-entropy is
#' \deqn{\mathrm{ECE}(o) = \frac{\pi}{N_s} \sum_i \log_2\Big(1 +
#' \frac{1}{\mathrm{LR}_i O}\Big) + \frac{1 - \pi}{N_d} \sum_j
#' \log_2(1 + \mathrm{LR}_j O),}{ECE(o) = (pi / N_s) sum_i log2(1 + 1 /
#' (LR_i O)) + ((1 - pi) / N_d) sum_j log2(1 + LR_j O),}
#' the first sum over the same-source and the second over the
#' different-source ratios. `ece` uses the ratios as given, `min` those of
#' [lrcal()], and `ref` a ratio of 1 for every comparison. At \eqn{o = 0}
#' `ece` and `min` equal `cllr` and `min` of [cllrmin()].
#'
#' The empirical cross-entropy is the formula of Aitken and Taroni (2020, ch. 1,
#' sec. 1.12) and of Ramos et al. (2020, ch. 7, sec. 7.3.1).
#'
#' @section Setting and notation:
#' \eqn{o} the prior log10 odds (`lo`), \eqn{O = 10^o}{O = 10^o},
#' \eqn{\pi}{pi} the prior probability, \eqn{N_s}, \eqn{N_d} as in
#' [cllr()].
#'
#' @section Algorithm:
#' The calibrated ratios once ([lrcal()]), then the closed form at each
#' \eqn{o}: \eqn{O(N)} per point.
#'
#' @section Assumptions:
#' As for [cllr()]: the comparisons represent casework; `min` is fitted
#' to the same data.
#'
#' @inheritParams cllr
#' @inheritParams tipplt
#' @param lo The prior log10 odds to draw at.
#'   Default `seq(-2.5, 2.5, by = 0.05)`.
#' @return Invisibly, a data frame: `lo` (the prior log10 odds), `ece`,
#'   `min` and `ref` (each in bits, as above).
#' @references Ramos, D. and Gonzalez-Rodriguez, J. (2013). Reliable support:
#'   measuring calibration of likelihood ratios. *Forensic Science
#'   International*, 230(1-3), 156-169. \doi{10.1016/j.forsciint.2013.04.014}
#'
#'   Aitken, C. and Taroni, F. (2020). The history of forensic inference and
#'   statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H.
#'   and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780367527709-1}
#'
#'   Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation
#'   of forensic automatic likelihood ratio methods. In the same handbook,
#'   chapter 7. \doi{10.1201/9780367527709-7}
#' @srrstats {EA5.0a} Text sizes are the device defaults; `cex` and other
#'   graphical parameters reach graphics::plot() through `...`.
#' @srrstats {EA5.4} Axis ticks come from graphics::plot(), via pretty().
#' @srrstats {EA5.5} The vertical axis is labelled in bits; the others are
#'   log10 odds and shares, which have no unit.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' eceplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
#' @export
eceplt <- function(same, diff, lo = seq(-2.5, 2.5, by = 0.05), ...) {
  out <- .Call(C_clab_r_eceplt, same, diff, lo)
  graphics::plot(range(out[["lo"]]), c(0, max(out[["ece"]], out[["ref"]])),
                 type = "n", xlab = "prior log10 odds",
                 ylab = "empirical cross-entropy (bits)", ...)
  graphics::lines(out[["lo"]], out[["ece"]], lty = 1)
  graphics::lines(out[["lo"]], out[["min"]], lty = 2)
  graphics::lines(out[["lo"]], out[["ref"]], lty = 3)
  graphics::legend("topleft", c("reported", "calibrated", "always 1"),
                   lty = 1:3, bty = "n")
  invisible(out)
}

#' The refusal of dbsrch() unless `prior` and `delta` are one number each
#' with 0 < prior <= delta < 1.
#' @keywords internal
#' @noRd
.dbpd <- function(prior, delta, f) {
  one <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)
  ok <- one(prior) && one(delta) && prior > 0 && delta < 1 &&
    prior <= delta
  if (!ok) {
    .ckstop(f, paste("`prior` and `delta` must be one number each, with",
                     "0 < `prior` <= `delta` < 1"))
  }
  invisible(NULL)
}

#' The posterior, likelihood ratios and factor of dbsrch() from the prior
#' `a` and the share searched `d` (`hp`: from `prior` and `delta`, else the
#' kernel's posterior is kept).
#' @keywords internal
#' @noRd
.dbpost <- function(r, m, a, d, hp) {
  post <- if (hp) 1 / (1 + (1 - d) * m / a) else r[["post"]]
  c(r[c("np", "any")], post = post, lrs = (1 - a) / ((1 - d) * m),
    lrd = a / (d * m), fac = (a / (1 - a)) / (d / (1 - d)))
}

#' The chance of a matching pair among n profiles of probability m: the
#' product exactly up to 1e7 profiles, then three terms of its series.
#' @noRd
.dbpair <- function(m, n) {
  if (n != floor(n)) return(NA_real_)
  if (n < 2) return(0)
  if ((n - 1) * m >= 1) return(1)
  if (n > 1e7) {
    s1 <- n * (n - 1) / 2
    s2 <- (n - 1) * n * (2 * n - 1) / 6
    return(-expm1(-(m * s1 + m^2 * s2 / 2 + m^3 * s1^2 / 3)))
  }
  s <- 0
  k <- 1
  while (k <= n - 1) {
    e <- min(n - 1, k + 999999)
    s <- s + sum(log1p(-m * seq(k, e)))
    k <- e + 1
  }
  -expm1(s)
}
