#' Pedigree likelihood ratio
#'
#' The weight of DNA profiles for one family tree against another: is this
#' child the son of that man, are these remains the missing brother of the
#' people who reported him missing, are two people full or half siblings.
#' Each tree is a table of people and their parents; people who are not
#' typed (a dead parent, a missing relative) are summed over. The
#' likelihood of the profiles is computed under each tree, marker by
#' marker, and the ratio reported with its base-10 logarithm, the product
#' over independent markers.
#'
#' A founder (a person whose parents the table does not give) carries two
#' alleles drawn independently from the population frequencies
#' (Hardy-Weinberg, no coancestry); a child receives one of the two
#' alleles of each parent with probability 1/2, and that allele may change
#' as it passes, by the mutation model: `"none"`; `"equal"`, where an
#' allele mutates with probability `rate` to each other allele with equal
#' chance; or `"step"`, where it mutates with probability `rate` to the
#' other alleles in proportion to `range^d`, `d` the difference of the
#' repeat numbers (allele labels must then be whole numbers), so one-step
#' mutations are likeliest. These are the models of the Familias tradition
#' (Egeland et al. 2000; Simonsson and Mostad 2016); a mutation matrix is
#' used as it is, not made stationary, so a long chain of untyped people
#' can shift the allele frequencies slightly. Markers are taken as
#' independent (no linkage); the alleles not listed in `freq` at a marker
#' are taken together as one more allele (under `"equal"`, one more
#' allele to mutate to), which leaves the ratio unchanged without
#' mutation. At each marker a sum of the frequencies above
#' \eqn{1 + 10^{-9}}{1 + 1e-9} is refused. Under `"step"` a sum below
#' \eqn{1 - 10^{-6}}{1 - 1e-6} is refused and the frequencies are divided
#' by their sum. Under `"none"` and `"equal"` a sum \eqn{s < 1 - 10^{-9}}{s
#' < 1 - 1e-9} gets the rest \eqn{1 - s} as one more allele, however small
#' (so it adds an allele to mutate to under `"equal"`), and a sum within
#' \eqn{10^{-9}}{1e-9} of 1 is divided by its sum.
#'
#' The sum over the untyped people is exact: the alleles each person
#' received from the father and from the mother are eliminated one at a
#' time (Lauritzen and Sheehan 2003), which handles loops, inbreeding and
#' any number of generations; its cost grows with the number of untyped
#' people linked together and with the number of alleles, and a marker
#' whose elimination would need a table of more than 2^26 numbers is
#' refused. With `mut = "none"` and simple relationships the ratio equals
#' that of [kinidx()] and [patidx()]; mutation turns an inconsistent
#' marker from a ratio of 0 into a small positive one.
#'
#' In symbols, at marker \eqn{m} the likelihood of the profiles \eqn{G_m}
#' under a tree is \deqn{L_m = \sum \prod_{f} p_{a_f} p_{b_f} \prod_{c}
#' \prod_{s \in \{F, M\}} \tfrac12 \big(M^{(s)}_{u_s x_{cs}} + M^{(s)}_{w_s
#' x_{cs}}\big),}{L_m = sum prod_f p_(a_f) p_(b_f) prod_c prod_(s in F, M)
#' (M_s[u_s, x_cs] + M_s[w_s, x_cs]) / 2,} the sum over the alleles of
#' the untyped people (and the phases of the typed), with \eqn{a_f, b_f}
#' the two alleles of founder \eqn{f}, \eqn{p} the frequencies, and for
#' each child \eqn{c} and parent \eqn{s} (father or mother) with alleles
#' \eqn{u_s, w_s}, \eqn{x_{cs}}{x_cs} the allele the child received from
#' that parent and \eqn{M^{(s)}}{M_s} that parent's mutation matrix. The
#' matrices are \deqn{M_{ii} = 1 - r, \quad M_{ij} = \frac{r}{K - 1}
#' \;(\texttt{"equal"}), \quad M_{ij} = r \frac{\rho^{|i - j|}}{\sum_{k \ne
#' i} \rho^{|i - k|}} \;(\texttt{"step"}),}{M_ii = 1 - r, M_ij = r / (K -
#' 1) ("equal"), M_ij = r range^|i - j| / sum_(k != i) range^|i - k|
#' ("step"),} with \eqn{r} the parent's `rate`, \eqn{K} the alleles at
#' the marker (with the one added for the rest under `"equal"`),
#' \eqn{|i - j|} the difference of the repeat numbers of alleles \eqn{i}
#' and \eqn{j}, and \eqn{\rho}{range} `range`; `"none"` is the identity. The
#' ratio is \deqn{\mathrm{LR} =
#' \prod_m \frac{L_m(\mathtt{ped})}{L_m(\mathtt{alt})},}{LR = prod_m
#' L_m(ped) / L_m(alt),} above 1 when the profiles favour `ped`.
#'
#' \strong{Setting and notation.} People of a tree with two allele
#' variables each, \eqn{x_{cF}}{x_cF} received from the father and
#' \eqn{x_{cM}}{x_cM} from the mother (for a founder the pair
#' \eqn{(a_f, b_f)}{(a_f, b_f)}); a typed person's pair is restricted to
#' the two orders of their alleles (the phases), an untyped person's
#' ranges over all \eqn{K} alleles of the marker. \eqn{p_a} is the
#' frequency of allele \eqn{a} (`freq`, the rest lumped as one allele as
#' above), \eqn{r} the parent's `rate` (the first of two is the
#' maternal), \eqn{\rho}{range} = `range`. The markers \eqn{m} are those
#' of `freq` at which someone is typed.
#'
#' \strong{Algorithm.} Each marker is a product of factors (a founder's
#' two frequencies; each transmission a table over the child's allele and
#' the parent's two), summed by variable elimination: at each step the
#' variable whose elimination builds the smallest table is multiplied out
#' and summed (greedy minimum size; ties to the lower variable), the
#' tables rescaled with the logarithm of the scale kept, so \eqn{\log_{10}
#' L_m}{log10 L_m} does not underflow. Exact, not
#' iterative; a first or intermediate table of more than
#' \eqn{2^{26}}{2^26} cells is refused before it is built.
#'
#' \strong{Assumptions.} Hardy-Weinberg founders, no coancestry, no
#' linkage between markers, no drop-out, drop-in or typing error; the
#' trees and the frequencies are taken as known.
#'
#' The ratio weighs the profiles under two stated trees and frequencies;
#' it is not the probability that a tree is true, which needs prior odds
#' (see [lrpost()]). Wrong frequencies (a population other than the
#' family's), relatives left out of `alt`, or a lab error can move it
#' far, so report it with the assumptions it rests on.
#'
#' Errors: a tree that is not a valid pedigree (one parent missing, a
#' parent not in the table, a person both father and mother, a cycle), a
#' typed person not in `ped`, an allele or a locus of `geno` not in
#' `freq`, frequencies out of range or summing above 1 (or not to 1
#' under `"step"`), non-numeric allele labels under `"step"`, `rate` not
#' one or two numbers from 0 to 1, `range` not strictly between 0 and 1,
#' a marker too large for exact computation, nobody typed.
#'
#' Dawid and Mortera (2020, ch. 8, secs. 8.5.3 and 8.5.4) treat complex family
#' cases and mutation with object-oriented Bayesian networks; this function
#' computes such pedigree likelihoods by exact elimination.
#'
#' @param ped The first tree: a data frame with columns `id`, `fid` and
#'   `mid` (the person, the father, the mother), one row per person; a
#'   founder has both parents missing, `""` or `0`. A parent must be a
#'   person of the table, no one may be both a father and a mother, and no
#'   one their own ancestor.
#' @param geno The profiles: a data frame with columns `id`, `locus`, `a1`
#'   and `a2`, one row per typed person and marker (labels; both alleles
#'   missing for a marker not typed).
#' @param freq The allele frequencies: a data frame with columns `locus`,
#'   `allele` and `freq` (above 0, at most 1, summing to at most 1 at each
#'   marker). Every allele of `geno` must be listed at its marker.
#' @param alt The second tree, laid out as `ped`; `NULL` (the default) for
#'   every typed person unrelated to every other.
#' @param mut The mutation model: `"none"` (the default), `"equal"` or
#'   `"step"`.
#' @param rate The mutation rate per transmission: one number for both
#'   parents, or two, the maternal and the paternal rate. Default 0.001.
#' @param range The ratio of the chance of a mutation of `d + 1` steps to
#'   that of `d` steps under `"step"`: one number strictly between 0 and 1.
#'   Default 0.5.
#' @return An object of class `pedlr`, a list: `locus`, a data frame with
#'   `locus`, `l1` and `l2` (the base-10 log likelihoods under `ped` and
#'   `alt`) and `lr`, their ratio, for each marker of `freq` that someone
#'   is typed at; `log10lr`, the base-10 logarithm of the product of the
#'   ratios; `lr`, that product; and `mut`.
#' @references
#'   Elston, R. C. and Stewart, J. (1971). A general model for the genetic
#'   analysis of pedigree data. *Human Heredity*, 21(6), 523-542.
#'   \doi{10.1159/000152448}
#'
#'   Egeland, T., Mostad, P. F., Mevag, B. and Stenersen, M. (2000). Beyond
#'   traditional paternity and identification cases. *Forensic Science
#'   International*, 110(1), 47-59. \doi{10.1016/S0379-0738(00)00147-X}
#'
#'   Lauritzen, S. L. and Sheehan, N. A. (2003). Graphical models for
#'   genetic analyses. *Statistical Science*, 18(4), 489-514.
#'   \doi{10.1214/ss/1081443232}
#'
#'   Simonsson, I. and Mostad, P. (2016). Stationary mutation models.
#'   *Forensic Science International: Genetics*, 23, 217-225.
#'   \doi{10.1016/j.fsigen.2016.04.005}
#'
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science.
#'   In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 8. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-8}
#' @seealso [kinidx()] and [patidx()] for single relationships, [lrpost()]
#'   to combine a ratio with prior odds.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # is AF the father of C? The mother M is typed too.
#' trio <- data.frame(id = c("AF", "M", "C"), fid = c(NA, NA, "AF"),
#'                    mid = c(NA, NA, "M"))
#' alt <- data.frame(id = c("AF", "M", "C", "X"), fid = c(NA, NA, "X", NA),
#'                   mid = c(NA, NA, "M", NA))
#' geno <- data.frame(id = rep(c("AF", "M", "C"), 2),
#'                    locus = rep(c("D3", "vWA"), each = 3),
#'                    a1 = c(14, 15, 15, 16, 17, 17),
#'                    a2 = c(16, 17, 16, 18, 17, 19))
#' freq <- data.frame(locus = rep(c("D3", "vWA"), c(4, 4)),
#'                    allele = c(14, 15, 16, 17, 16, 17, 18, 19),
#'                    freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2, 0.1))
#' pedlr(trio, geno, freq, alt)
#' # the child's vWA allele 19 cannot come from AF without a mutation
#' pedlr(trio, geno, freq, alt, mut = "equal", rate = 0.002)
#' @export
pedlr <- function(
  ped,
  geno,
  freq,
  alt = NULL,
  mut = "none",
  rate = 0.001,
  range = 0.5
) {
  .Call(C_clab_r_pedlr, ped, geno, freq, alt, mut, rate, range)
}

#' @export
print.pedlr <- function(x, ...) {
  cat(
    "pedlr: ",
    nrow(x[["locus"]]),
    " markers, mutation model ",
    x[["mut"]],
    "\n",
    sep = ""
  )
  print(x[["locus"]], row.names = FALSE)
  cat(
    "log10 LR ",
    format(x[["log10lr"]]),
    "; LR ",
    format(x[["lr"]]),
    "\n",
    sep = ""
  )
  invisible(x)
}
