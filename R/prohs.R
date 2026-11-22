#' Prospective hot-spotting: where the next burglaries are likely
#'
#' Asks which places are at most risk in the coming days, given where and
#' when crimes happened recently. Burglary risk is raised near a recent
#' burglary for a few weeks (the near-repeat pattern), so Bowers, Johnson
#' and Pease (2004) score each cell of a grid by the recent incidents near
#' it, each weighted down with its distance and its age:
#' \deqn{risk(u) = \sum_j \frac{1}{1 + d_j / cell} \cdot \frac{1}{1 +
#' (at - t_j) / tunit}}{risk(u) = sum_j 1 / (1 + d_j / cell) * 1 / (1 + (at -
#' t_j) / tunit)}
#' over the incidents \eqn{j} with times \eqn{t_j} in \eqn{[at - tw,
#' at)}{[at - tw, at)} whose distance \eqn{d_j} from the centre of cell
#' \eqn{u} is at most `bw` (an incident just outside `win` still raises
#' the cells near the edge) (in the paper, cells of 50
#' metres, 400 metres, two months, distances in cells and ages in weeks).
#' The `top` share of the cells with the highest risk are the hot cells,
#' and the incidents of the following `ahead` time units test them: the
#' share of those incidents that fell in hot cells (the hit rate) and that
#' share over the hot cells' share of the area, the predictive accuracy
#' index of Chainey, Tompson and Uhlig (2008): \deqn{\mathrm{hit} =
#' \frac{h}{N}, \quad \mathrm{area} = \frac{c_h}{C}, \quad \mathrm{pai} =
#' \frac{h / N}{c_h / C},}{hit = h / N, area = c_h / C, pai = (h / N) /
#' (c_h / C),} with \eqn{N} the incidents in \eqn{[at, at + ahead)}{[at,
#' at + ahead)} inside `win`, \eqn{h} those in hot cells, \eqn{c_h} the
#' hot cells and \eqn{C} all cells. A PAI of 1 is what cells picked at
#' random give; higher is better. Cells with no risk are never hot, so
#' fewer than `top` of the cells can be.
#'
#' The map forecasts where recorded incidents are likely; it says nothing
#' about any person in a hot cell, and patrols sent to hot cells record
#' more there, which can make the next forecast look better than it is.
#'
#' Errors: non-finite places or times, `cell`, `bw`, `tw` or `tunit` not
#' above 0, `top` outside (0, 1], `ahead` below 0, a grid of more than
#' 1e8 cells.
#'
#' @inheritParams kdsurf
#' @param t The time of each incident (days, say): finite numbers.
#' @param at The moment of the forecast: incidents before it make the
#'   risk, incidents from it on test it.
#' @param win The study rectangle `c(xmin, xmax, ymin, ymax)`, cut into
#'   square cells of side `cell` from its lower left corner.
#' @param cell The side of a cell: one positive number.
#' @param bw `NULL` for 8 cells, or the distance within which an incident
#'   raises a cell's risk: one positive number.
#' @param tw The time before `at` within which an incident counts: one
#'   positive number.
#' @param tunit The unit of age in the weight (7 for weeks when `t` is in
#'   days): one positive number.
#' @param top The share of the cells marked hot: above 0 and at most 1.
#' @param ahead The time after `at` whose incidents test the forecast: one
#'   number from 0.
#' @return An object of class `prohs`, a list: `x`, `y`, the centres of the
#'   grid's columns and rows; `z`, the risk, a matrix with one row per `x`
#'   and one column per `y`; `hot`, a logical matrix of the hot cells (the
#'   `ceiling(top * cells)` of highest risk with any, ties by position);
#'   `eval`, a named vector: `n`, the incidents in `[at, at + ahead)`
#'   inside `win`, `hits`, those in hot cells, `hit`, `area` (the hot share
#'   of the cells) and `pai`; and `par`.
#' @references
#'   Bowers, K. J., Johnson, S. D. and Pease, K. (2004). Prospective
#'   hot-spotting: the future of crime mapping? *British Journal of
#'   Criminology*, 44(5), 641-658. \doi{10.1093/bjc/azh036}
#'
#'   Chainey, S., Tompson, L. and Uhlig, S. (2008). The utility of hotspot
#'   mapping for predicting spatial patterns of crime. *Security Journal*,
#'   21(1-2), 4-28. \doi{10.1057/palgrave.sj.8350066}
#' @seealso [knxnr()] for the near-repeat pattern itself.
#' @examples
#' set.seed(6)
#' n <- 300
#' p <- cbind(x = runif(n, 0, 2000), y = runif(n, 0, 2000))
#' day <- sort(sample(1:120, n, TRUE))
#' r <- prohs(p, t = day, at = 100, win = c(0, 2000, 0, 2000), cell = 100,
#'            bw = 400, ahead = 14)
#' r$eval
#' image(r$x, r$y, r$z)
#' @export
prohs <- function(
  x,
  y = NULL,
  t,
  at,
  win,
  cell,
  bw = NULL,
  tw = 60,
  tunit = 7,
  top = 0.1,
  ahead = 7
) {
  .Call(C_clab_r_prohs, x, y, t, at, win, cell, bw, tw, tunit, top, ahead)
}

#' @export
print.prohs <- function(x, ...) {
  e <- x[["eval"]]
  cat(
    "prohs: ",
    length(x[["x"]]),
    " x ",
    length(x[["y"]]),
    " grid, ",
    sum(x[["hot"]]),
    " hot cells; of ",
    e[["n"]],
    " later incidents ",
    e[["hits"]],
    " in hot cells (PAI ",
    format(signif(e[["pai"]], 4)),
    ")\n",
    sep = ""
  )
  invisible(x)
}
