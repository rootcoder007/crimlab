#' Hot spots and how long they last
#'
#' Counts incidents in square grid cells of side `cell` (from the corner
#' `org`) for each period and marks as hot, in each period, the `k =
#' ceiling(top * m)` busiest of the `m` cells that ever hold an incident,
#' with every cell tied with the k-th; when a tie would make more than `2
#' k` cells hot the counts do not single them out and the tied cells are
#' left out (counted in `tiedout`). Each period gets its concentration (the
#' fewest cells holding half its incidents), the share of its incidents in
#' hot cells, and the Jaccard overlap of its hot set with the period
#' before (`NA` when either is empty); each cell gets the number of
#' periods it was hot and its longest run of successive hot periods, the
#' persistence that tells chronic hot spots from flare-ups (Weisburd,
#' Bushway, Lum and Yang 2004).
#'
#' In symbols, with \eqn{H_t} the hot cells of period \eqn{t},
#' \deqn{k = \lceil \mathrm{top} \cdot m \rceil, \quad
#' \mathrm{jacc}_t = \frac{|H_t \cap H_{t-1}|}{|H_t \cup H_{t-1}|},}{k =
#' ceiling(top m), jacc_t = |H_t and H_(t-1)| / |H_t or H_(t-1)|,}
#' so a Jaccard overlap of 1 means the same cells were hot in both
#' periods and 0 that none was. `nhalf` is the smallest number of cells,
#' taken from the busiest, whose incidents reach half the period's; a
#' small `shalf` means the incidents are concentrated in few places.
#'
#' The grid and the `top` share are choices: other cell sizes or origins
#' can move a hot spot across cell edges. A hot cell describes recorded
#' incidents, not the people of the place.
#'
#' @inheritParams cgstat
#' @section Setting and notation:
#' Incidents at \eqn{(x, y)} with period \eqn{t = 1, \dots, T}{t = 1, ...,
#' T}; cells of side `cell` from the origin; \eqn{m} the cells with any
#' incident in any period, \eqn{c_{st}}{c_st} the count of cell \eqn{s} in
#' period \eqn{t}, \eqn{k} as above, \eqn{H_t} the hot cells.
#'
#' @section Algorithm:
#' Each incident to its cell, \eqn{\lfloor (x - x_0) / \mathrm{cell}
#' \rfloor}{floor((x - x0) / cell)} and likewise for \eqn{y}; counts by
#' cell and period; in each period a sort of the counts gives \eqn{H_t}
#' (with the tie rule above), `nhalf` and the shares; the runs by one pass
#' over the periods of each cell. No iteration.
#'
#' @section Assumptions:
#' None for the counts; reading persistence as a property of places
#' assumes recording practices that do not change between periods.
#'
#' @param prd The period of each incident: labels (a year, a month, a
#'   quarter), taken in sorted order (a factor in the order of its levels),
#'   with no missing values.
#' @param cell The side of a cell: positive, in the unit of the coordinates
#'   (metres when `lonlat = TRUE`).
#' @param top The share of the active cells counted hot, above 0 and at
#'   most 1. Default `0.05`.
#' @param org `NULL` for the lowest `x` and `y`, or the grid's corner
#'   `c(x, y)` (projected, as the coordinates are, in metres when `lonlat =
#'   TRUE`).
#' @return A list of class `hsper`: `periods`, a data frame with one row per
#'   period: `period`, `n` (incidents), `active` (cells with any), `nhalf`
#'   and `shalf` (the fewest cells holding half the incidents, and that
#'   number over the active cells of all periods), `hot`, `tiedin` (hot
#'   cells beyond `k` from a tie), `tiedout`, `hotshr` (the share of
#'   incidents in hot cells) and `jacc`; `cells`, a data frame with one row
#'   per active cell: its centre `x`, `y` (in degrees when `lonlat =
#'   TRUE`), `n`, `nhot` and `run`; `hot`, a logical matrix of cells by
#'   periods; `cell`, each incident's cell (a row of `cells`); and `k`.
#'   Printing shows the table of periods.
#' @references Weisburd, D., Bushway, S., Lum, C. and Yang, S.-M. (2004).
#'   Trajectories of crime at places: a longitudinal study of street
#'   segments in the city of Seattle. *Criminology*, 42(2), 283-322.
#'   \doi{10.1111/j.1745-9125.2004.tb00521.x}
#' @seealso [hsacc()] for how well a map of hot spots predicts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' n <- 600
#' p <- cbind(x = c(rnorm(300, 2, 0.3), runif(300, 0, 10)),
#'            y = c(rnorm(300, 2, 0.3), runif(300, 0, 10)))
#' h <- hsper(p, prd = rep(2021:2024, length.out = n), cell = 1, top = 0.1)
#' h
#' subset(h$cells, nhot == 4)
#' @export
hsper <- function(x, y = NULL, prd, cell, top = 0.05, org = NULL,
                  lonlat = FALSE) {
  .Call(C_clab_r_hsper, x, y, prd, cell, top, org, lonlat)
}

#' @export
print.hsper <- function(x, ...) {
  cat("hsper: ", nrow(x[["cells"]]), " active cells, the ", x[["k"]],
      " busiest hot in each of ", nrow(x[["periods"]]), " periods\n",
      sep = "")
  print(x[["periods"]], row.names = FALSE)
  invisible(x)
}
