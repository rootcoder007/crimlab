#' Line-of-sight ordering of object pairs from preference ratings
#'
#' Rabinowitz's (1976) procedure: from each individual's numerical rating of
#' each object it ranks the object pairs from most to least similar in a
#' way consistent with the multidimensional unfolding model. The result is
#' an ORDERING of the pairs (with ties), not a set of distances: it is the
#' input of a nonmetric scaling such as [nmdsf()] (`nmdsf(f$diss)`), which
#' uses only the order.
#'
#' @param R A \eqn{p \times q}{p x q} matrix of ratings, individuals in rows
#'   and objects in columns, low values favourable (as in the paper).
#' @param expo The exponent of DENSE in the adequacy measure (the paper's
#'   EXPO, 3). Default `3`.
#' @param rev `TRUE` when high values are favourable: each rating is then
#'   subtracted from the largest rating first.
#' @details
#' \strong{Notation} (the paper's). \eqn{r_{ij}}{r_ij} the response of
#' individual \eqn{i = 1, \dots, p}{i = 1, ..., p} to object \eqn{j = 1,
#' \dots, q}{j = 1, ..., q}; pairs \eqn{m = (j, k)}{m = (j, k)}, \eqn{j <
#' k}{j < k}, \eqn{m = 1, \dots, q(q-1)/2}{m = 1, ..., q (q - 1) / 2}, in
#' the order of the upper triangle taken column by column (`pairs`).
#'
#' \strong{Procedure} (section "Procedure", items 1-9):
#' \deqn{\begin{aligned} s^*_{im} &= r_{ij} + r_{ik}, \\ d^*_{im} &= |r_{ij} -
#'   r_{ik}|; \end{aligned}}{s*_im = r_ij + r_ik, d*_im = |r_ij - r_ik|;}
#' \eqn{S}{S} sorts each column of \eqn{S^*}{S*} increasingly and \eqn{D}{D}
#' each column of \eqn{D^*}{D*} decreasingly, so row \eqn{h}{h} is a level,
#' not an individual; \eqn{B = S + D}{B = S + D} and the cumulative
#' matrices \deqn{\begin{aligned} \hat b_{gm} &= \sum_{h=1}^g b_{hm}, \\ \hat
#'   s_{gm} &= \sum_{h=1}^g s_{hm}, \\ \hat d_{gm} &= \sum_{h=1}^g d_{hm}.
#'   \end{aligned}}{bhat_gm =
#' sum_(h <= g) b_hm, shat_gm = sum_(h <= g) s_hm, dhat_gm = sum_(h <= g)
#' d_hm.}
#' For each row \eqn{g}{g} of \eqn{\hat B}{Bhat},
#' \deqn{\begin{aligned} \mathrm{DISCRIM}_g &= \frac{\#\{\text{distinct } \hat
#'   b_{gm}\} - 1}{q(q-1)/2 - 1}, \\ \mathrm{DENSE}_g &= \frac{p - g}{p - 1}, \\
#'   \mathrm{ADEQU}_g &= \mathrm{DISCRIM}_g \, \mathrm{DENSE}_g^{\mathrm{EXPO}}.
#'   \end{aligned}}{DISCRIM_g
#' = (number of distinct bhat_gm - 1) / (q (q - 1) / 2 - 1), DENSE_g = (p -
#' g) / (p - 1), ADEQU_g = DISCRIM_g DENSE_g^EXPO.}
#' Rows are examined in turn; when ADEQU has not increased for
#' \eqn{\max(4, p/150)}{max(4, p / 150)} rows the search stops and the row
#' \eqn{g}{g} with the largest ADEQU (the first such row on ties) orders the
#' pairs: the smaller \eqn{\hat b_{gm}}{bhat_gm}, the more similar the
#' pair. `rank` holds the ranks of the pairs (ties share their average
#' rank), `diss` the values \eqn{\hat b_{gm}}{bhat_gm} (any monotone
#' transform carries the same order). Distinct values are counted with
#' exact equality.
#'
#' \strong{Goodness of fit.} `rho` is the Spearman correlation of
#' \eqn{\hat s_{g\cdot}}{shat_g.} and \eqn{\hat d_{g\cdot}}{dhat_g.} (average
#' ranks for ties): under the model both order the pairs alike, with random
#' data they are about uncorrelated.
#'
#' \strong{Assumptions and limits.} Ratings follow \eqn{r_{ij} =
#' f(d(V_i, C_j))}{r_ij = f(d(V_i, C_j))} for one increasing \eqn{f}{f}
#' (or a few shared ones) and any norm, and the individuals' ideal points
#' fill the space around the lines through object pairs (the paper's
#' line-of-sight theorem); then the first rows of \eqn{\hat S}{Shat} and
#' \eqn{\hat D}{Dhat} order the pairs correctly. Rankings (one monotone
#' function per individual) are not suitable data; the paper advises at
#' least six response categories, many individuals (it targets \eqn{p >
#' 500}{p > 500}), and repeating with a larger `expo` when the selected row
#' lies beyond \eqn{p/25}{p / 25} (the result reports `row` for that
#' check). Rows with missing ratings are refused: drop them first. The
#' procedure is heuristic beyond its first row, as the paper says; it
#' yields an ordering, not distances or a configuration.
#' @return A list of class `losord`: `rank` and `diss` (\eqn{q \times q}{q x
#'   q}, zero diagonal), `pairs`, `bhat`, `shat`, `dhat` (row `row` of the
#'   cumulative matrices, per pair), `row`, `adequ` (ADEQU of each row
#'   examined), `rho` and `expo`.
#' @references Rabinowitz, G. (1976). A procedure for ordering object
#'   pairs consistent with the multidimensional unfolding model.
#'   *Psychometrika*, 41(3), 349-373. \doi{10.1007/BF02293560}
#'
#'   Reproduces Rabinowitz (1976), Table 1 (the cumulative matrix
#'   \eqn{\hat B}{Bhat} of five individuals and three objects).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
#'            c(20, 60, 60, 60, 20))
#' f <- losord(R)
#' f$rank
#' @family scaling
#' @export
losord <- function(R, expo = 3, rev = FALSE) {
  .sv("losord", list(R = .asmat(R, "R"), expo = expo, rev = rev))
}
