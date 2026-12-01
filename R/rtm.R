#' Circle hypothesis of a crime series
#'
#' Canter and Larkin's (1993) circle hypothesis: draw the circle whose
#' diameter joins the two crime sites of a series that lie farthest apart.
#' An offender whose home lies within it is a "marauder" (who travels out
#' from home), one whose home lies outside a "commuter". Gives the circle,
#' the share of the sites it holds (all of them, unless the series is far
#' from round) and, for each home given, whether it lies within.
#'
#' Of several pairs equally far apart, the first in the order of the sites
#' is used. A point lies within the circle when its distance from the
#' centre is at most \eqn{r + 10^{-12} \max(1, r)}{r + 1e-12 max(1, r)}.
#'
#' Notation: sites \eqn{s_1, \dots, s_n}{s_1, ..., s_n} in the plane,
#' \eqn{(j, k) = \arg\max_{j < k} \lVert s_j - s_k \rVert}{(j, k) = argmax
#' over j < k of ||s_j - s_k||} (Euclidean), centre \eqn{(s_j + s_k) / 2},
#' \eqn{r = \lVert s_j - s_k \rVert / 2}{r = ||s_j - s_k|| / 2}.
#' Algorithm: all \eqn{n(n-1)/2} pairs, \eqn{O(n^2)}{O(n^2)}, no
#' iteration. Assumptions: the sites belong to one offender, are complete
#' (an unrecorded offence can move the circle), and the projection keeps
#' distances; the hypothesis itself is an empirical generalisation that
#' fails for many offenders.
#'
#' @param x,y The coordinates of the crime sites: finite numbers, at least
#'   two sites, in a planar projection (metres, feet).
#' @param home `NULL` (the default; `mar` is then `NULL`), or the home of
#'   the offender: `c(x, y)`, or a matrix of two columns with one row per
#'   candidate home.
#' @return A list: `centre` (`x` and `y`), `r` the radius, `pair` the two
#'   sites (row numbers) on the diameter, `share` the share of the sites
#'   within the circle, and `mar`, `NULL` or for each home `TRUE` when it
#'   lies within (a marauder).
#' @references
#'   Canter, D. and Larkin, P. (1993). The environmental range of serial
#'   rapists. *Journal of Environmental Psychology*, 13(1), 63-69.
#'   \doi{10.1016/S0272-4944(05)80215-4}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' crchyp(c(0, 4, 2), c(0, 0, 1), home = c(2, -1))
#' @export
crchyp <- function(x, y, home = NULL) {
  .Call(C_clab_r_crchyp, x, y, home)
}

#' Hit score of a geographic profile
#'
#' A geographic profile ranks the cells of a search area; searched from the
#' highest score down, the hit score is the share of the area searched
#' before the offender's home is reached (Rossmo 2000), the smaller the
#' better. Cells scored the same as the home cell are counted both ways:
#' `hit` searches them after the home, `hitt` before it.
#'
#' @details
#' With \eqn{N} cells, scores \eqn{s_c} and the home cell \eqn{h},
#' \deqn{a_h = \#\{c : s_c > s_h\}, \quad t_h = \#\{c : s_c = s_h\}, \quad
#' \mathrm{hit} = 100\,\frac{a_h}{N}, \quad \mathrm{hitt} = 100\,\frac{a_h
#' + t_h}{N},}{a_h = #{c : s_c > s_h}, t_h = #{c : s_c = s_h}, hit = 100
#' a_h / N, hitt = 100 (a_h + t_h) / N,}
#' so `hit` counts the cells searched before the home under the most
#' favourable order of ties and `hitt` includes the home's cell and every
#' tie. Compare [jtacc()], whose `hitbest` is \eqn{(a_h + 1)/N} as a share.
#' The score depends only on the ranks of \eqn{s}; cells of unequal area
#' are counted equally. Algorithm: one pass over the cells per home,
#' \eqn{O(N)}, exact comparisons (no tolerance for ties). Assumptions: the
#' home is in the search area; the score measures the ranking, not its
#' uncertainty.
#'
#' @param s The scores of the cells: finite numbers, higher searched first
#'   (a profile from [jtsurf()], say).
#' @param home The cells holding the home: cell numbers from 1 to
#'   `length(s)`, one or several (several offenders, or candidate homes).
#' @return A data frame with one row per home: `home`, `above` (the cells
#'   scored higher), `ties` (the cells scored the same, the home included),
#'   `rank` (`above + 1`), and the hit scores in per cent, `hit` (`100 *
#'   above / length(s)`) and `hitt` (`100 * (above + ties) / length(s)`).
#' @references
#'   Rossmo, D. K. (2000). *Geographic Profiling*. CRC Press.
#'   \doi{10.1201/9781420048780}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' hitscr(c(0.9, 0.5, 0.7, 0.5, 0.1), home = 2)
#' @export
hitscr <- function(s, home) {
  .Call(C_clab_r_hitscr, s, home)
}

#' Risk terrain model
#'
#' Risk terrain modelling (Caplan, Kennedy and Miller 2011) relates the
#' crimes counted in the cells of a grid to risk layers, the presence or
#' density of features (bars, transit stops, vacant lots) around each cell,
#' by Poisson regression. The exponentiated coefficient of a layer is its
#' relative risk value; the cells' relative risk combines the layers.
#'
#' The layers are given either as columns (`cell` `NULL`: a matrix, a data
#' frame or a list with one value per cell each) or built here from the
#' coordinates of the features: `cell` holds the cells' centres and `lay`
#' a list of feature coordinates (one two-column matrix per layer), and a
#' cell's value is, by `kind`, 1 when a feature lies within `rad` and 0
#' otherwise (`"prox"`), the number of features within `rad` (`"dens"`), or
#' the Gaussian kernel density of the features with bandwidth `rad`,
#' standardised over the cells to mean 0 and standard deviation 1 (`"kde"`;
#' 0 everywhere when it does not vary). The fit is maximum likelihood by
#' iteratively reweighted least squares, as [stats::glm()] with
#' `family = poisson()` does; a layer that the others explain is aliased,
#' its coefficient `NA`.
#'
#' The model: with \eqn{y_i} the count of cell \eqn{i} and \eqn{z_{il}} its
#' value on layer \eqn{l},
#' \deqn{y_i \sim \mathrm{Poisson}(\mu_i), \qquad \log \mu_i = \beta_0 +
#'   \sum_l \beta_l z_{il},}{y_i ~ Poisson(mu_i), log mu_i = b0 + sum_l b_l
#'   z_il,}
#' (notation: cells \eqn{i = 1, \dots, n}{i = 1, ..., n}, layers \eqn{l
#' = 1, \dots, L}{l = 1, ..., L}, \eqn{z} the normal quantile of `level`;
#' built layers: \eqn{z_{il} = 1\{\min_f d_{if} \le \mathrm{rad}\}}{z_il =
#' 1{min_f d_if <= rad}}, \eqn{\sum_f 1\{d_{if} \le \mathrm{rad}\}}{sum_f
#' 1{d_if <= rad}}, or the standardised \eqn{\sum_f \exp\{-d_{if}^2 / (2
#' \mathrm{rad}^2)\}}{sum_f exp(-d_if^2 / (2 rad^2))}, mean 0 and
#' standard deviation 1 with divisor \eqn{n - 1}, \eqn{d_{if}}{d_if} the
#' Euclidean distance from cell \eqn{i} to feature \eqn{f}),
#' the relative risk value of layer \eqn{l} is \eqn{e^{\beta_l}}{exp(b_l)},
#' with the Wald interval \eqn{e^{\beta_l \mp z\,\mathrm{se}_l}}{exp(b_l -+
#' z se_l)}, and the relative risk of a cell is
#' \eqn{\mathrm{rr}_i = \prod_l (e^{\beta_l})^{z_{il}}}{rr_i = prod_l
#' exp(b_l)^z_il} (aliased layers left out); `score` is
#' \eqn{\mathrm{rr}_i / \min_j \mathrm{rr}_j}{rr_i / min rr}. A cell with a
#' score of 4 has four times the expected count of the least risky cell,
#' all else in the model equal. Assumptions: the counts are independent
#' Poisson given the layers (no overdispersion, no spatial dependence of
#' the residuals; both make the standard errors too small), and the
#' layers are measured without error. The scores rank places by their features,
#' not people; a high score is a reason to look at a place, and the counts
#' are of recorded crime, which follows where police look.
#'
#' @param y The crime counts of the cells: numbers from 0, not all 0.
#' @param lay The layers: columns with one value per cell (`cell` `NULL`),
#'   or a list of feature coordinates, a two-column matrix for each layer.
#'   Names of the columns or list elements name the layers.
#' @param cell `NULL` (the default) when `lay` holds the layers as columns,
#'   or the cells' centres: a matrix of two columns with one row per cell.
#' @param rad With `cell`: the distance within which features count, or the
#'   kernel bandwidth: one positive number. Default `NULL`, which only a
#'   call without `cell` accepts.
#' @param kind With `cell`: `"prox"`, `"dens"` or `"kde"` (default `"prox"`).
#' @param level The confidence level of the intervals: one number strictly
#'   between 0 and 1 (default 0.95).
#' @return A list: `coef`, a data frame with one row per term (`term`, `est`
#'   the coefficient, `se`, `z`, `p`, `rrv` the relative risk value
#'   `exp(est)` and its interval `lo`, `hi`); `cells`, a data frame with one
#'   row per cell (`rr` the relative risk, the product of the layers'
#'   relative risk values to the power of the cell's layer values; `score`,
#'   `rr` over its smallest value; `fitted`; `y`); `lay`, the matrix of
#'   layers; `dev` the deviance; `aic`; `conv`, whether the fit converged;
#'   `level`.
#' @references
#'   Caplan, J. M., Kennedy, L. W. and Miller, J. (2011). Risk terrain
#'   modeling: brokering criminological theory and GIS methods for crime
#'   forecasting. *Justice Quarterly*, 28(2), 360-381.
#'   \doi{10.1080/07418825.2010.486037}
#' @seealso [hitscr()] to score a profile against known homes.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' rtmfit(c(1, 2, 4, 8, 3, 5), list(bars = c(0, 1, 0, 1, 0, 1),
#'                                  stops = c(0, 0, 1, 1, 1, 0)))
#' # layers from feature locations
#' cell <- as.matrix(expand.grid(x = 1:4, y = 1:4))
#' bars <- rbind(c(1, 1), c(3, 4))
#' y <- c(3, 1, 0, 0, 2, 1, 0, 1, 0, 0, 1, 2, 0, 1, 2, 3)
#' rtmfit(y, list(bars = bars), cell = cell, rad = 1.5, kind = "dens")$coef
#' @export
rtmfit <- function(y, lay, cell = NULL, rad = NULL, kind = "prox",
                   level = 0.95) {
  .Call(C_clab_r_rtmfit, y, lay, cell, rad, kind, level)
}
