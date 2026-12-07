#' Balance of cases across leniency groups within cells
#'
#' Comparisons between lenient and strict decision-makers ([cntrct()],
#' [jdgiv()]) assume that, within a cell (a court and a day, say), cases
#' reach decision-makers as if at random. `jdgbal()` checks this as
#' Kleinberg et al. (2018, IV.B, Figure III) do: in each cell it computes
#' the one-way analysis-of-variance \eqn{F} statistic of an index of
#' baseline risk on the leniency groups, refers it to the permutation
#' distribution of the group labels within the cell, and reports the
#' cells' p-values, their histogram and a Kolmogorov-Smirnov statistic
#' against the uniform distribution they have when assignment is random.
#'
#' @section Setting and notation:
#' Cases \eqn{i} in cells \eqn{c = 1, \dots, K}{c = 1..K}; in cell
#' \eqn{c}, \eqn{n_c} cases with an index \eqn{x_i} (`idx`: the
#' prediction of the outcome from characteristics alone, so that the
#' covariates are weighted by how much they predict) and a leniency group
#' \eqn{g_i} taking \eqn{G_c \ge 2}{G_c >= 2} values with \eqn{n_{cg}}
#' cases each. The null hypothesis of a cell is that the group labels are
#' exchangeable given the cell's cases (random assignment within the
#' cell). Cases are not weighted.
#'
#' @section Test statistic:
#' With \eqn{\bar x_{cg}}{xbar_cg} and \eqn{\bar x_c}{xbar_c} the group and
#' cell means,
#' \deqn{F_c = \frac{\sum_g n_{cg} (\bar x_{cg} - \bar x_c)^2 / (G_c -
#'   1)}{\sum_g \sum_{g_i = g} (x_i - \bar x_{cg})^2 / (n_c - G_c)},}{F_c
#'   = [sum_g n_cg (xbar_cg - xbar_c)^2 / (G_c - 1)] / [sum_g sum over
#'   g_i = g of (x_i - xbar_cg)^2 / (n_c - G_c)],}
#' the \eqn{F} statistic of the regression of \eqn{x} on the group
#' indicators against the constant (Kleinberg et al.'s "F-test statistic
#' for the null hypothesis that the judge leniency indicators are jointly
#' zero"). Its reference distribution is the permutation distribution: the
#' p-value is \eqn{p_c = \#\{\pi : F_c(\pi) \ge F_c\} / A_c}{p_c = #(pi :
#' F_c(pi) >= F_c) / A_c} over all \eqn{A_c = n_c! / \prod_g n_{cg}!}{A_c =
#' n_c! / prod_g n_cg!} distinct arrangements of the labels when
#' \eqn{A_c \le}{A_c <=} `nperm` (exact), and otherwise \eqn{p_c = (1 +
#' \#\{b : F_c^{(b)} \ge F_c\}) / (1 + \mathrm{nperm})}{p_c = (1 + #(b :
#' F_c(b) >= F_c)) / (1 + nperm)} over `nperm` random permutations
#' (Kleinberg et al. use 1,000), exact in size as a randomisation test.
#' Values within \eqn{10^{-9} (1 + F_c)} of \eqn{F_c} count as ties. The
#' \eqn{F} distribution is not used. Over the cells,
#' \deqn{D = \max_{k} \max\Big(\frac{k}{m} - p_{(k)},\ p_{(k)} - \frac{k -
#'   1}{m}\Big)}{D = max over k of max(k / m - p_(k), p_(k) - (k - 1) / m)}
#' is the one-sample Kolmogorov-Smirnov statistic of the \eqn{m} p-values
#' against the uniform on (0, 1), with the asymptotic p-value
#' \eqn{P(K > \sqrt m D)}{P(K > sqrt(m) D)} of Kolmogorov's distribution
#' (as `ks.test(p, "punif", exact = FALSE)`). It is only a guide: the
#' permutation p-values are discrete, which the uniform law ignores, and
#' a uniform histogram is what random assignment predicts, not a proof of it.
#'
#' @section Algorithm:
#' Random permutation \eqn{b} draws `cunif(n, s_b)` for the cases of the
#' cells tested (in cell order, then row order), \eqn{s_b = \lfloor 2^{52}
#' u_b \rfloor}{s_b = floor(2^52 u_b)} with \eqn{u_b} the \eqn{b}-th of
#' `cunif(nperm, seed)`, and gives the labels of each cell, in row order,
#' to its cases in ascending order of their uniforms, as [jdgdsp()]
#' permutes decisions; the command line and Python give the same
#' p-values. Exact arrangements are enumerated in lexicographic order.
#' Cost \eqn{O(n \cdot \mathrm{nperm})}{O(n nperm)}.
#'
#' @section Assumptions and what is not done:
#' The test has power only against imbalance in the index: cases may
#' differ in what the index does not capture. Cells are tested separately
#' and not combined into one p-value beyond the Kolmogorov-Smirnov guide.
#'
#' @section Edge cases and conventions:
#' A cell is tested when it has at least two groups and more cases than
#' groups and its \eqn{F_c} is defined; a cell whose index is constant
#' within groups and differs between them has \eqn{F_c = \infty}{F_c =
#' Inf}; one whose index is constant has none (`f` `NaN`, not tested).
#' Cases with no group (missing `len`, or cells with fewer than `minj`
#' decision-makers when the groups are formed here as in [cntrct()]) take
#' no part. Missing `idx`, `strata`, `dm` or `rel` is refused unless
#' `narm = TRUE`.
#'
#' @param idx The index of baseline risk: numbers, one per case.
#' @param len `NULL` (the groups are then formed from `dm` and `rel`), or
#'   the leniency group of each case: labels.
#' @param strata `NULL` (one cell), or the cell of each case: labels.
#' @param dm `NULL`, or the decision-maker of each case: labels (to form
#'   the groups with `rel`).
#' @param rel `NULL`, or the decisions (released: `TRUE`/`FALSE`), to
#'   form the groups.
#' @param nperm The most arrangements enumerated, and the random
#'   permutations otherwise: a whole number from 1 to 1e6. Default `1000`.
#' @param seed `NULL` (drawn from R's generator) or a whole number from 0.
#' @inheritParams cntrct
#' @return A list of class `jdgbal`: `cells`, a data frame with a row per
#'   cell tested (`cell`, `n`, `groups`, `f`, `p`, `exact`, `nperm` the
#'   arrangements or permutations used); `ks`, a named vector (`d`, `p`,
#'   `m`); `hist`, the counts of p-values in (0, 0.1], ..., (0.9, 1];
#'   `nout` the cases in no group, `ncell` the cells without groups,
#'   `nskip` the cells not tested, `ndrop`, and `seed`.
#' @references Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
#'   Mullainathan, S. (2018). Human decisions and machine predictions.
#'   *The Quarterly Journal of Economics*, 133(1), 237-293.
#'   \doi{10.1093/qje/qjx032}
#'
#'   Marsaglia, G., Tsang, W. W. and Wang, J. (2003). Evaluating
#'   Kolmogorov's distribution. *Journal of Statistical Software*, 8(18).
#'   \doi{10.18637/jss.v008.i18}
#' @seealso [cntrct()], [jdgdsp()], [blkprm()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 600
#' cell <- sample(paste0("c", 1:12), n, TRUE)
#' len <- sample(1:3, n, TRUE)
#' r <- jdgbal(rnorm(n), len, cell, nperm = 199, seed = 3)
#' r$hist
#' r$ks
#' @export
jdgbal <- function(idx, len = NULL, strata = NULL, dm = NULL, rel = NULL,
                   q = 5, minj = NULL, nperm = 1000, seed = NULL,
                   narm = FALSE) {
  fn <- "jdgbal"
  n <- length(idx)
  x <- .j2v(idx, "idx", fn, n)
  lab <- function(v, nm) if (!is.null(v)) .j2l(v, nm, fn, n)
  st <- lab(strata, "strata")
  dm <- lab(dm, "dm")
  len <- lab(len, "len")
  rel <- if (!is.null(rel)) .j2b(rel, "rel", fn, n)
  if (is.null(len) && (is.null(dm) || is.null(rel))) {
    .ckstop(fn, "`len`, or `dm` and `rel` to form the groups, must be given")
  }
  keep <- .j2keep(list(idx = x, strata = st, dm = dm, rel = rel), narm, fn)
  nperm <- .cknum(nperm, "nperm", fn, min = 1, max = 1e6, whole = TRUE)
  seed <- .j2seed(seed, fn)
  k <- which(keep)
  cell <- if (is.null(st)) list(code = rep(1L, length(k)), lev = "all") else
    .j2code(st[k])
  g <- .j2grp(if (!is.null(len)) len[k], if (is.null(len)) .j2code(dm[k])$code,
              rel[k], cell$code, rep(1, length(k)), q, minj, fn)
  r <- .j2k("bal", x = x[k], g = ifelse(is.na(g$code), 0L, g$code),
            cell = cell$code, nperm = nperm, seed = seed)
  names(r$ks) <- c("d", "p", "m")
  r$ks[is.na(r$ks)] <- NaN
  r$cells <- cbind(cell = cell$lev[r$cells$cell], r$cells[, -1L])
  structure(c(r, list(nout = sum(is.na(g$code)), ncell = g$ncell,
                      ndrop = sum(!keep), seed = seed)),
            class = "jdgbal")
}

#' @export
print.jdgbal <- function(x, ...) {
  cat(sprintf("jdgbal: %d cells; Kolmogorov-Smirnov D = %.4g, p = %.4g\n",
              nrow(x[["cells"]]), x[["ks"]][["d"]], x[["ks"]][["p"]]))
  cat("p-values by tenth:", x[["hist"]], "\n")
  invisible(x)
}

#' One-sample Kolmogorov-Smirnov statistic of p against the uniform and
#' its asymptotic p-value.
#' @noRd
.j2ks <- function(p) {
  k <- .j2k("ks", p = as.double(p))$v
  k[is.na(k)] <- NaN
  stats::setNames(k, c("d", "p", "m"))
}

#' P(K > t) for Kolmogorov's distribution.
#' @noRd
.j2pk <- function(t) .j2k("pk", t = as.double(t))$v
