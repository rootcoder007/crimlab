#' The judge-leniency instrument
#'
#' When cases are assigned to judges at random, the judge's leniency is an
#' instrument for the decision (detention, a custodial sentence): the
#' difference in outcomes between lenient and strict judges over the
#' difference in decisions is the Wald ratio (Imbens and Angrist 1994).
#' It is the average effect on the compliers, the cases whose decision
#' depends on the judge, only if no case defies (is detained by the
#' lenient judge and released by the strict one). With a share of defiers
#' `s` whose effect is `e`, the compliers number the first stage plus `s`
#' and their effect is `(wald * fs + s * e) / (fs + s)`; `sens` gives it
#' over a grid, so a reader sees how far the conclusion rests on
#' monotonicity (de Chaisemartin 2017). Code `z` so that the first stage
#' is positive (1 for the judge whose decision is more often 1); `ceff` is
#' `NA` wherever the complier share `fs + s` is not above 0.
#'
#' In symbols, with \eqn{\bar y_z}{ybar_z} and \eqn{\bar d_z}{dbar_z} the
#' (weighted)
#' mean outcome and decision of the cases of judge \eqn{z},
#' \deqn{\mathrm{fs} = \bar d_1 - \bar d_0, \quad \mathrm{itt} = \bar
#' y_1 - \bar y_0, \quad \mathrm{wald} = \frac{\mathrm{itt}}{\mathrm{fs}},
#' \quad \mathrm{ceff}(s, e) = \frac{\mathrm{wald} \cdot \mathrm{fs} + s
#' e}{\mathrm{fs} + s},}{fs = d1 - d0, itt = y1 - y0, wald = itt / fs,
#' ceff(s, e) = (wald fs + s e) / (fs + s),}
#' with complier share \eqn{\mathrm{fs} + s}{fs + s}; without defiers the
#' always-takers are \eqn{\bar d_0}{d0} and the never-takers \eqn{1 -
#' \bar d_1}{1 - d1}. The ratio is causal only if assignment to judges is
#' as good as random and the judge affects the outcome only through the
#' decision (exclusion); neither is tested here.
#'
#' Given the decisions and outcomes of a whole population under both
#' judges (`z = NULL`, `d` and `y` two columns each), the exact
#' decomposition: the shares and mean effects of compliers, defiers,
#' always- and never-takers, the intention-to-treat effect and the first
#' stage, whose ratio is the compliers' effect when there are no defiers.
#' See `proof("jdgiv")`.
#'
#' Kleinberg et al. (2018, sec. IV.B) use the same as-good-as-random assignment
#' to judges not as an instrument for the effect of the decision but to compare
#' release rules with the decisions of judges of different leniency.
#'
#' @section Setting and notation:
#' Cases \eqn{i} with instrument \eqn{z_i \in \{0, 1\}}{z_i in {0, 1}}
#' (the strict or the lenient judge), decision \eqn{d_i}, outcome
#' \eqn{y_i}, weight \eqn{w_i}; \eqn{\bar y_z}{ybar_z}, \eqn{\bar
#' d_z}{dbar_z} the weighted means by \eqn{z}; \eqn{s} a defier share and
#' \eqn{e} the defiers' effect. The estimand is the local average
#' treatment effect \eqn{E[Y(1) - Y(0) \mid \text{complier}]}{E[Y(1) -
#' Y(0) | complier]}.
#'
#' @section Algorithm:
#' Weighted means and the closed forms above; the grid is every pair of
#' `dsh` and `deff`. No standard error is computed.
#'
#' @section Assumptions:
#' As-good-as-random assignment, exclusion, a non-zero first stage and,
#' for `wald` to be the compliers' effect, monotonicity (no defiers); the
#' grid shows what a violation of the last does.
#'
#' @param z `NULL`, or the instrument of each case: 0 or 1 (or `FALSE`,
#'   `TRUE`), 1 for the judge whose decision is more often 1 (the lenient
#'   judge when the decision is release, the strict one when it is detention).
#' @param d The decision of each case: 0 or 1; with `z = NULL`, two
#'   columns (a matrix or data frame), the decisions under the strict and
#'   under the lenient judge.
#' @param y The outcome of each case: numbers; with `z = NULL`, two
#'   columns, the outcomes without and with the decision.
#' @param w `NULL`, or a weight from 0 for each case.
#' @param dsh Defier shares for the sensitivity grid: shares from 0 to 1.
#'   Default `c(0, 0.05, 0.1)`.
#' @param deff Defier effects for the sensitivity grid: numbers. Default `0`.
#' @return An object of class `jdgiv`, a list: `type` (`"obs"` or
#'   `"pop"`); `est`, a named vector (observed: `fs` the first stage, `itt`,
#'   `wald`; population: `itt`, `fs`, `wald`, `ate`); `shares` (observed:
#'   `complier`, `always`, `never` if no one defies; population: also
#'   `defier`); and `sens` (observed: `dsh`, `deff`, `cshare` the complier
#'   share, `ceff` their effect) or `effects` (population: the mean effect
#'   of each type, `NA` for an empty one).
#' @seealso [jmono()] to check monotonicity across judges.
#' @references
#'   Imbens, G. W. and Angrist, J. D. (1994). Identification and
#'   estimation of local average treatment effects. *Econometrica*, 62(2),
#'   467-475. \doi{10.2307/2951620}
#'
#'   de Chaisemartin, C. (2017). Tolerating defiance? Local average
#'   treatment effects without monotonicity. *Quantitative Economics*,
#'   8(2), 367-396. \doi{10.3982/QE601}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' z <- rbinom(1000, 1, 0.5)
#' d <- rbinom(1000, 1, ifelse(z == 1, 0.5, 0.3))
#' y <- rbinom(1000, 1, 0.2 + 0.1 * d)
#' jdgiv(z, d, y)
#' @export
jdgiv <- function(z = NULL, d, y, w = NULL, dsh = c(0, 0.05, 0.1), deff = 0) {
  structure(.Call(C_clab_r_jdgiv, z, d, y, w, dsh, deff), class = "jdgiv")
}

#' Do judges' leniency rankings hold? Monotonicity checks
#'
#' The decision rate of each judge (with a chi-square test that the rate
#' is the same for all, and its range), and two checks of the
#' monotonicity a judge-leniency design rests on.
#'
#' * With outcomes `y` in `[lo, hi]`: if judges are nested (a stricter
#'   judge detains everyone a more lenient one detains), the outcome means
#'   of two judges differ by at most `(hi - lo)` times the difference in
#'   their rates: \eqn{|\bar y_j - \bar y_k| \le (hi - lo)\,|\bar d_j -
#'   \bar d_k|}{|y_j - y_k| <= (hi - lo) |d_j - d_k|}. Every pair is
#'   checked; a violation refutes the nesting of that pair. The ratio
#'   `late`, \eqn{(\bar y_j - \bar y_k) / (\bar d_j - \bar d_k)}{(y_j -
#'   y_k) / (d_j - d_k)}, is the effect on the marginal cases between them.
#' * With groups of cases `grp`: nested judges are ordered the same way in
#'   every group. For each pair of judges with at least `minn` cases in a
#'   group, the stricter judge overall should not be more lenient there;
#'   `z` is the pooled two-proportion statistic of the lenient judge's
#'   group rate over the stricter's, its one-sided p-value is adjusted
#'   over all comparisons, and `slopes` regresses each group's rates on the
#'   overall ones (Frandsen, Lefgren and Leslie 2023).
#'
#' See `proof("jmono")`.
#'
#' Comparing release rules across judges of different leniency, as Kleinberg et
#' al. (2018, sec. IV.B) do, rests on another assumption: that judges who
#' release the same share of a cell release people who are alike on average in
#' what the data do not show. These checks do not test it.
#'
#' @section Setting and notation:
#' Judges \eqn{j}, \eqn{k}; \eqn{\bar d_j}{d_j} and \eqn{\bar y_j}{y_j} the
#' (weighted) decision rate and mean outcome of judge \eqn{j}; \eqn{[lo,
#' hi]} the range of the outcome; groups \eqn{g} of cases.
#'
#' @section Algorithm:
#' Rates by judge; every pair of judges for the bound; for each group and
#' pair with at least `minn` cases each, the pooled two-proportion
#' \eqn{z}, its one-sided normal p-value and [stats::p.adjust()]; the
#' slopes by weighted least squares of the group rates on the overall
#' rates. \eqn{O(J^2 G)}{O(J^2 G)} for \eqn{J} judges and \eqn{G} groups.
#'
#' @section Assumptions:
#' The checks are necessary conditions of nested (monotone) judges under
#' random assignment: passing them does not establish monotonicity. The
#' z tests assume independent cases (large-sample).
#'
#' @param judge The judge of each case: labels.
#' @param d The decision of each case: 0 or 1 (or `FALSE`, `TRUE`).
#' @param y `NULL`, or the outcome of each case: numbers.
#' @param grp `NULL`, or the group of each case: labels.
#' @param w `NULL`, or a weight from 0 for each case (for the rates and
#'   outcome means; the tests use the counts).
#' @param lo,hi `NULL` (the smallest and largest outcome) or the bounds of
#'   the outcome.
#' @param minn The fewest cases a judge needs in a group to be compared
#'   there: one number from 0. Default `30`.
#' @param adj The adjustment of the p-values: `"none"`, `"bonferroni"`,
#'   `"holm"`, `"hochberg"`, `"BH"` or `"BY"`. Default `"holm"`.
#' @param alpha The level at which an adjusted p-value marks a reversal as
#'   significant. Default `0.05`.
#' @return An object of class `jmono`, a list: `judges` (`judge`, `n`,
#'   `rate`, with `y` `outcome`; most lenient first); `homog` (`chisq`,
#'   `df`, `p`, `min`, `max`); `slope`, with `y`, one row per pair (`j`
#'   the more lenient, `k`, `dp`, `dy`, `bound`, `viol`, `late`); `sub`,
#'   with `grp`, a list of `pairs` (`group`, `stricter`, `lenient`, their
#'   overall rates `rates`, `ratel`, their group rates `grates`, `gratel`,
#'   their cases `ns`, `nl`, `z`, `p`, `padj`, `reversed`, `signif`),
#'   `summary` (`pairs`, `reversed`, `share`, `signif`, `refuted` the pairs
#'   significantly reversed, `judges` in them) and `slopes` (`group`,
#'   `judges`, `cases`, `slope`); and `alpha`. The pairs grow as the square
#'   of the judges.
#' @references Frandsen, B. R., Lefgren, L. J. and Leslie, E. C. (2023).
#'   Judging judge fixed effects. *American Economic Review*, 113(1),
#'   253-277. \doi{10.1257/aer.20201860}
#'
#'   Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S.
#'   (2018). Human decisions and machine predictions. *The Quarterly Journal of
#'   Economics*, 133(1), 237-293. \doi{10.1093/qje/qjx032}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(9)
#' j <- sample(paste0("J", 1:6), 1200, TRUE)
#' len <- c(J1 = 0.2, J2 = 0.3, J3 = 0.35, J4 = 0.4, J5 = 0.5, J6 = 0.6)
#' d <- rbinom(1200, 1, len[j])
#' g <- sample(c("adult", "youth"), 1200, TRUE)
#' r <- jmono(j, d, grp = g)
#' r$sub$summary
#' @export
jmono <- function(
  judge,
  d,
  y = NULL,
  grp = NULL,
  w = NULL,
  lo = NULL,
  hi = NULL,
  minn = 30,
  adj = "holm",
  alpha = 0.05
) {
  r <- .Call(C_clab_r_jmono, judge, d, y, grp, w, lo, hi, minn, adj, alpha)
  structure(r, class = "jmono")
}

#' Sentences at, below and above a mandatory minimum
#'
#' The shares of sentences at the mandatory minimum, below it (where a
#' court found a way around it) and above it, and the mean excess of those
#' above, overall and by group (offence, court).
#'
#' @details
#' With \eqn{e_i = s_i - m_i}{e_i = s_i - m_i} the difference between the
#' sentence and its minimum and \eqn{n_g} the cases of group \eqn{g},
#' \deqn{\mathrm{at} = \frac{\#\{e_i = 0\}}{n_g}, \quad \mathrm{below} =
#' \frac{\#\{e_i < 0\}}{n_g}, \quad \mathrm{above} = \frac{\#\{e_i >
#' 0\}}{n_g}, \quad \mathrm{mexcess} = \frac{\sum_{e_i > 0}
#' e_i}{\#\{e_i > 0\}},}{at = #{e_i = 0} / n_g, below = #{e_i < 0} / n_g,
#' above = #{e_i > 0} / n_g, mexcess = mean of the e_i > 0,}
#' the equality \eqn{e_i = 0} exact in floating point (sentences in days
#' or months, whole numbers, compare exactly). The row `"all"` pools every
#' case. No interval or test is given; the shares are descriptive.
#'
#' @section Setting and notation:
#' Cases \eqn{i} with sentence \eqn{s_i}, minimum \eqn{m_i}, group
#' \eqn{g}; \eqn{e_i} and \eqn{n_g} as above.
#'
#' @section Algorithm:
#' Counts and means by group (closed form).
#'
#' @section Assumptions:
#' None: the shares describe the cases given, in one unit of sentence.
#'
#' @param sent The sentence of each case: numbers.
#' @param min The mandatory minimum: one number, or one per case.
#' @inheritParams jmono
#' @return A data frame of class `mmshr` with one row per group and a last
#'   row `"all"`: `group`, `n`, `at`, `below`, `above` (shares) and
#'   `mexcess` (0 when none is above).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' mmshr(c(365, 400, 300, 365, 730), 365, c("a", "a", "b", "b", "b"))
#' @export
mmshr <- function(sent, min, grp = NULL) {
  r <- .Call(C_clab_r_mmshr, sent, min, grp)
  structure(r, class = c("mmshr", "data.frame"))
}

#' @export
print.jdgiv <- function(x, ...) {
  cat("jdgiv:", if (x[["type"]] == "obs") "observed" else "population", "\n")
  print(x[["est"]])
  print(x[["shares"]])
  if (!is.null(x[["sens"]])) {
    print(x[["sens"]], row.names = FALSE)
  }
  if (!is.null(x[["effects"]])) {
    print(x[["effects"]])
  }
  invisible(x)
}

#' @export
print.jmono <- function(x, ...) {
  h <- x[["homog"]]
  cat(sprintf(
    "jmono: %d judges, rates %.3g to %.3g (chi-square p = %.3g)\n",
    nrow(x[["judges"]]),
    h[["min"]],
    h[["max"]],
    h[["p"]]
  ))
  if (!is.null(x[["slope"]])) {
    cat(sprintf(
      "slope test: %d of %d pairs violate the bound\n",
      sum(x[["slope"]][["viol"]]),
      nrow(x[["slope"]])
    ))
  }
  if (!is.null(x[["sub"]])) {
    print(x[["sub"]][["summary"]])
  }
  invisible(x)
}

#' @export
print.mmshr <- function(x, ...) {
  cat("mmshr: sentences against the minimum\n")
  print(as.data.frame(unclass(x)), row.names = FALSE)
  invisible(x)
}
