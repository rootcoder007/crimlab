#' Simulated records with a known disparity
#'
#' Incidents in segregated areas, whose true occurrence is the same for
#' every group but whose recording, and the risk an algorithm predicts for
#' them, differ by group by a set amount: data on which an audit's answer
#' is known (after Barman and Barman 2026). The first group is the reference.
#'
#' Each record draws its group by `props`, then an area among those its
#' group lives in (with `g` groups, areas 1, `g + 1`, `2 g + 1`, ... hold
#' the first group only, areas 2, `g + 2`, ... the second, and so on), then
#' `truth`, 1 with probability `base` whatever the
#' group; `det`, the recorded outcome, 1 with probability `base` in the
#' reference group and `base (1 - bias)` in the others (clamped to 0 and
#' 1), so that the other groups' incidents are recorded less when `bias` is
#' positive; and `risk`, normal with mean 250 in the reference group and
#' `250 + 100 bias` in the others and standard deviation 40, clamped to 0
#' and 500. So [fairdf()] on `det` should find a ratio near `1 - bias`,
#' [scrdsp()] on `risk` a gap near `100 bias`, and [calaud()] the other
#' groups' areas ranked as riskier than their recorded outcomes.
#'
#' In symbols, for a record of group \eqn{g} with \eqn{\beta}{beta} = `bias`,
#' \eqn{p_0} = `base` and \eqn{\delta_g = 0}{delta_g = 0} for the reference
#' group and
#' 1 for the others: \eqn{P(\mathrm{truth} = 1) = p_0}{P(truth = 1) =
#' p0}, \eqn{P(\mathrm{det} = 1) = \min(1, \max(0, p_0 (1 - \delta_g
#' \beta)))}{P(det = 1) = min(1, max(0, p0 (1 - d_g beta)))} and
#' \eqn{\mathrm{risk} \sim N(250 + 100 \delta_g \beta, 40^2)}{risk ~
#' N(250 + 100 d_g beta, 40^2)} clamped to \eqn{[0, 500]}. `truth`, `det`
#' and `risk` are drawn independently given the group.
#'
#' The records are made up, for testing an audit; they describe no real
#' place or people.
#'
#' @section Setting and notation:
#' Records \eqn{i = 1, \dots, n}{i = 1, ..., n}; groups \eqn{g = 1, \dots,
#' G}{g = 1, ..., G} (`groups`, the first the reference) with shares
#' \eqn{\pi_g}{pi_g} proportional to `props` (equal without it); areas
#' \eqn{a = 1, \dots, A}{a = 1, ..., A} (`nareas`); \eqn{p_0}, \eqn{\beta}{beta}
#' and \eqn{\delta_g}{delta_g} as above. Everything is a draw from the
#' stated model; nothing is estimated.
#'
#' @section Algorithm:
#' One generator (the package's, seeded by `seed`) and, for each record in
#' turn: the group (a uniform index, or by the cumulated `props`); an area
#' uniform among the \eqn{\lfloor (A - g) / G \rfloor + 1}{floor((A - g) /
#' G) + 1} areas \eqn{g, g + G, g + 2G, \dots}{g, g + G, g + 2G, ...} of
#' its group; `truth` and `det` from one uniform each; `risk` from a
#' standard normal by the Box-Muller transform (its cosine half), scaled
#' and clamped. \eqn{O(n)}.
#'
#' @section Assumptions:
#' The data obey the model exactly: equal true rates, a recording gap and
#' a risk gap fixed by `bias`, full segregation of areas. An audit run on
#' them is checked against this known truth; the model makes no claim
#' about real recording or real patrols.
#'
#' @param n The number of records: a whole number from 1. Default `2000`.
#' @param groups The group labels, at least two, the reference first.
#'   Default `c("A", "B")`.
#' @param props `NULL` for equal shares, or one weight from 0 per group (not
#'   all 0).
#' @param nareas The number of areas: a whole number, at least the number
#'   of groups. Default `20`.
#' @param base The true rate, and the reference group's recorded rate: one
#'   number from 0 to 1. Default `0.3`.
#' @param bias The disparity injected: one number from -1 to 1. Default `0.5`.
#' @param seed `NULL` to draw the seed from R's generator, or one whole
#'   number from 0; the records come from crimlab's own generator, the
#'   same on every platform.
#' @return A data frame with one row per record: `area` (a number from 1),
#'   `group`, `truth`, `det` and `risk`.
#' @references Barman, P. K. and Barman, P. K. (2026). Spatial disparities
#'   in simulated patrol detection: a reproducible generative-model audit
#'   across Baltimore and Chicago. arXiv preprint 2603.18987, version 3.
#'   \doi{10.48550/arXiv.2603.18987}
#' @seealso [nordet()], and the audits [fairdf()], [scrdsp()] and [calaud()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- fairsim(2000, seed = 1)
#' head(d)
#' # the injected ratio is 1 - 0.5
#' fairdf(d$det, d$group, base = "A")$tab[, c("group", "di", "dilo", "dihi")]
#' @export
fairsim <- function(n = 2000, groups = c("A", "B"), props = NULL,
                    nareas = 20, base = 0.3, bias = 0.5, seed = NULL) {
  .Call(C_clab_r_fairsim, n, groups, props, nareas, base, bias, seed)
}

#' Noisy-OR detection by patrols
#'
#' The chance that an incident is seen by patrols when each officer within
#' `radius` of it sees it independently with probability `p`: with `k`
#' officers in range, `1 - (1 - p)^k` (the detection model of Barman and
#' Barman 2026). With `draw = TRUE`, one detection outcome is drawn for
#' each incident. A model of who is seen, under stated assumptions; how
#' patrols are actually placed and how much they see are matters of fact
#' the model does not settle.
#'
#' With \eqn{k_i = \#\{j : \| x_i - o_j \| \le r\}}{k_i = #{j :
#' |x_i - o_j| <= r}} the officers within \eqn{r} = `radius` of incident
#' \eqn{i},
#' \deqn{P(\mathrm{seen}_i) = 1 - (1 - p)^{k_i},}{P(seen_i) = 1 - (1 -
#'   p)^k_i,}
#' 0 when no officer is in range.
#'
#' @section Setting and notation:
#' Incidents \eqn{i = 1, \dots, n}{i = 1, ..., n} at \eqn{x_i \in
#' \mathbb{R}^2}{x_i}; officers \eqn{j = 1, \dots, m}{j = 1, ..., m} at
#' \eqn{o_j}; \eqn{r} the radius, \eqn{p} the chance one officer in range
#' sees an incident, \eqn{k_i} the officers within \eqn{r} (Euclidean
#' distance, the boundary counted in).
#'
#' @section Algorithm:
#' Every pair of incident and officer, \eqn{O(n m)}; the probability by
#' \eqn{-\mathrm{expm1}(k_i \log(1 - p))}{-expm1(k_i log1p(-p))} (1 when
#' \eqn{p = 1} and \eqn{k_i > 0}{k_i > 0}); with `draw`, detection
#' \eqn{1\{u_i < P(\mathrm{seen}_i)\}}{1{u_i < P(seen_i)}} from one
#' uniform per incident of the package's generator, in incident order.
#'
#' @section Assumptions:
#' Officers detect independently and equally (the noisy-OR), only within
#' the radius, all with the same \eqn{p}; positions are fixed. None of
#' this is checked: it is the model the result follows from.
#'
#' @param x The incidents: a numeric matrix of two columns, or a data frame
#'   with columns `x` and `y` (or two columns), planar coordinates.
#' @param off The officers, in the same forms; `NULL` or no rows for none.
#' @param radius The range: one positive number, in the coordinates' units
#'   (distances are Euclidean; an officer exactly at `radius` counts).
#' @param p The chance one officer in range sees an incident: one number
#'   above 0 and at most 1. Default `0.85`.
#' @param draw `TRUE` to draw whether each incident is detected. Default
#'   `FALSE`.
#' @param seed `NULL` to draw the seed of the detections from R's
#'   generator, or one whole number from 0; read only with `draw`.
#' @return A data frame with one row per incident: `k` (officers in range),
#'   `prob` and, with `draw`, `det` (1 detected, 0 not).
#' @references
#'   Barman, P. K. and Barman, P. K. (2026). Spatial disparities in
#'   simulated patrol detection: a reproducible generative-model audit
#'   across Baltimore and Chicago. arXiv preprint 2603.18987, version 3.
#'   \doi{10.48550/arXiv.2603.18987}
#' @seealso [fairsim()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' inc <- matrix(runif(20), ncol = 2)
#' off <- matrix(runif(10), ncol = 2)
#' nordet(inc, off, radius = 0.3, p = 0.7)
#' @export
nordet <- function(x, off, radius, p = 0.85, draw = FALSE, seed = NULL) {
  .Call(C_clab_r_nordet, x, off, radius, p, draw, seed)
}
