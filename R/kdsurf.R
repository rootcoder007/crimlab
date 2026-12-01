#' Kernel intensity surface of incidents
#'
#' Where incidents cluster: the intensity
#' \deqn{\hat\lambda(u) = \sum_j w_j\, \phi_{h_x}(u_x - p_{jx})\,
#' \phi_{h_y}(u_y - p_{jy})}{lambda(u) = sum_j w_j phi_hx(u_x - p_jx)
#' phi_hy(u_y - p_jy)}
#' with \eqn{\phi_h}{phi_h} the normal density of standard deviation
#' \eqn{h} (the product normal kernel, `h` along x and y), \eqn{p_j} the
#' points and \eqn{w_j} their weights (1 without `w`), in incidents per
#' unit area, on a regular grid or at given
#' locations. On a grid it is the surface of `MASS::kde2d()` times the
#' number of points, with the same default bandwidth (the normal reference
#' `1.06 min(sd, IQR / 1.34) n^(-1/5)` on each axis, a quarter of
#' `MASS::bandwidth.nrd()`). With a study rectangle `win` the edge
#' corrections of `spatstat.explore::density.ppp()` apply: `"uniform"`
#' divides the intensity at `u` by `e(u)`, the share of the kernel centred
#' at `u` inside `win` (Diggle 1985), and `"diggle"` divides each point's
#' kernel by its own share `e(p_j)` (Jones 1993). On a grid the smallest
#' sets of cells holding each share `cover` of the surface's mass (highest
#' density regions, Hyndman 1996) are reported with their area: half the
#' incidents in a few per cent of the map is concentration. The bandwidth
#' decides how sharp the surface is and should be reported with any map.
#' A surface of recorded incidents shows where incidents were recorded;
#' it is not a measure of the people who live in a hot area.
#'
#' @section Setting and notation:
#' Points \eqn{p_j \in \mathbb{R}^2}{p_j}, \eqn{j = 1, \dots, n}{j = 1, ...,
#' n}, with weights \eqn{w_j}; \eqn{u} an evaluation location;
#' \eqn{h_x}, \eqn{h_y} the bandwidths; \eqn{e(u)} the share of the kernel
#' at \eqn{u} inside the window; \eqn{\hat\lambda(u)}{lambda(u)} the
#' estimated intensity (incidents per unit area).
#'
#' @section Algorithm:
#' A direct sum over the points at every grid node or location
#' (\eqn{O(n\, n_x n_y)}{O(n nx ny)}); \eqn{e(\cdot)}{e(.)} in closed form
#' from the normal distribution function on the rectangle; the regions by
#' sorting the cells by intensity and accumulating their mass.
#'
#' @section Assumptions:
#' None for the surface as a smoother. Read as the intensity of a point
#' process it assumes a smooth intensity at the scale of the bandwidth
#' and, with the edge corrections, a process observed only in `win`.
#'
#' @param x,y The points in planar coordinates (project longitude and
#'   latitude with [eqproj()] first): `x` and `y` numeric vectors of equal
#'   length, or `x` a matrix or data frame with columns named `x` and `y`.
#'   At least two points; no missing values.
#' @param w `NULL`, or one weight from 0 per point.
#' @param h `NULL` for the normal reference bandwidths, or one or two
#'   positive numbers: the kernel's standard deviations along x and y.
#' @param win `NULL`, or the study rectangle `c(xmin, xmax, ymin, ymax)`:
#'   the grid's extent (otherwise the points' range widened by `3 h`), and
#'   needed by an edge correction.
#' @param nx,ny The grid's number of columns and rows: whole numbers from 2.
#'   Defaults `nx = 100`, `ny = nx`.
#' @param edge `"none"`, `"uniform"` or `"diggle"`. Default `"none"`.
#' @param at `NULL` for the grid; `"points"` for the intensity at each
#'   point, leaving the point itself out; or coordinates (as for `x`) to
#'   evaluate at.
#' @param cover Shares between 0 and 1 of the surface's mass for the
#'   regions. Default `c(0.5, 0.9)`.
#' @return A list of class `kdsurf`: `x`, `y` (the grid's coordinates, or
#'   the evaluation points), `z` (the intensity: a matrix with one row per
#'   `x` and one column per `y` on a grid, `NaN` where `win` holds none of
#'   the kernel, otherwise a vector), `h` (the standard deviations used)
#'   and `regions` (`NULL` off the grid): a data frame of `cover`, `level`
#'   (the lowest intensity in the region), `area` and `share` (of the
#'   grid's area).
#' @references Diggle, P. J. (1985). A kernel method for smoothing point
#'   process data. *Journal of the Royal Statistical Society, Series C*,
#'   34(2), 138-147. \doi{10.2307/2347366}
#'
#'   Jones, M. C. (1993). Simple boundary correction for kernel density
#'   estimation. *Statistics and Computing*, 3(3), 135-146.
#'   \doi{10.1007/BF00147776}
#'
#'   Hyndman, R. J. (1996). Computing and graphing highest density
#'   regions. *The American Statistician*, 50(2), 120-126.
#'   \doi{10.1080/00031305.1996.10474359}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' p <- cbind(x = c(rnorm(80, 2, 0.5), runif(40, 0, 6)),
#'            y = c(rnorm(80, 3, 0.5), runif(40, 0, 6)))
#' k <- kdsurf(p, win = c(0, 6, 0, 6), nx = 50, edge = "uniform")
#' k
#' image(k$x, k$y, k$z)
#' kdsurf(p, h = 0.4, at = "points")$z[1:5]
#' @export
kdsurf <- function(x, y = NULL, w = NULL, h = NULL, win = NULL, nx = 100,
                   ny = nx, edge = "none", at = NULL, cover = c(0.5, 0.9)) {
  .Call(C_clab_r_kdsurf, x, y, w, h, win, nx, ny, edge, at, cover)
}

#' @export
print.kdsurf <- function(x, ...) {
  h <- format(signif(x[["h"]], 4))
  if (is.null(x[["regions"]])) {
    cat("kdsurf: intensity at ", length(x[["z"]]), " points, sd ", h[1],
        " by ", h[2], "\n", sep = "")
    print(summary(x[["z"]]))
  } else {
    cat("kdsurf: ", length(x[["x"]]), " x ", length(x[["y"]]),
        " grid, sd ", h[1], " by ", h[2], ", peak ",
        format(signif(max(x[["z"]], na.rm = TRUE), 4)), "\n", sep = "")
    print(x[["regions"]], row.names = FALSE)
  }
  invisible(x)
}
