#' Dual kernel density: ratio, log ratio, difference or sum of two surfaces
#'
#' Two kernel intensity surfaces, of incidents and of a second set of
#' points (population at zone centroids, incidents of another year, another
#' offence), estimated with the same kernel and bandwidth on the same grid
#' and combined cell by cell, as in the dual kernel density routine of
#' CrimeStat IV: the ratio of incidents to population is a risk surface.
#'
#' @section Setting and notation:
#' Points \eqn{p_j}{p_j}, \eqn{j = 1, \dots, n_1}{j = 1, ..., n1}, with
#' weights \eqn{w_j}{w_j}, and points \eqn{q_l}{q_l}, \eqn{l = 1, \dots,
#' n_2}{l = 1, ..., n2}, with weights \eqn{w'_l}{w2_l} (1 without `w`,
#' `w2`); \eqn{\phi_h}{phi_h} is the normal density of standard deviation
#' \eqn{h}{h}. At each grid node \eqn{u}{u},
#' \deqn{\hat\lambda_1(u) = \sum_j w_j \phi_{h_x}(u_x - p_{jx})
#'   \phi_{h_y}(u_y - p_{jy}), \qquad \hat\lambda_2(u) = \sum_l w'_l
#'   \phi_{h_x}(u_x - q_{lx}) \phi_{h_y}(u_y - q_{ly}),}{lambda1(u) =
#'   sum_j w_j phi_hx(u_x - p_jx) phi_hy(u_y - p_jy);  lambda2(u) = sum_l
#'   w2_l phi_hx(u_x - q_lx) phi_hy(u_y - q_ly),}
#' the surfaces of [kdsurf()] with one bandwidth for both (with `win` and
#' an edge correction, each divided as in [kdsurf()]). With `rel = TRUE`
#' each is divided by its total weight, \eqn{\hat f_1 = \hat\lambda_1 /
#' \sum_j w_j}{f1 = lambda1 / sum w}, a probability density (the relative
#' densities of CrimeStat, per unit area of the coordinates). The result
#' is, with \eqn{a, b}{a, b} the two (relative) surfaces,
#' \deqn{\frac{a(u)}{b(u)}, \qquad \log\frac{a(u)}{b(u)}, \qquad a(u) -
#'   b(u), \qquad a(u) + b(u)}{a / b,  log(a / b),  a - b,  a + b}
#' for `op` = `"ratio"`, `"logratio"`, `"diff"`, `"sum"`. With `rel =
#' TRUE` the log ratio is the log relative risk surface of Kelsall and
#' Diggle (1995), which is 0 where incidents follow the second set.
#'
#' @section Algorithm:
#' Without `win` the grid spans both sets of points plus three bandwidths
#' on each side, `nx` by `ny` equally spaced nodes; with `win` it spans
#' `win`. The bandwidth `h` (one or two standard deviations) is used for
#' both surfaces; `NULL` takes the normal reference bandwidth of
#' [kdsurf()] computed on the first set, \eqn{1.06 \min(s, IQR/1.34)
#' n_1^{-1/5}}{1.06 min(sd, IQR / 1.34) n1^(-1/5)} on each axis. Each
#' surface costs \eqn{O((n_x + n_y) n + n_x n_y n)}{O((nx + ny) n + nx ny
#' n)}.
#'
#' @section Assumptions and failure cases:
#' The ratio is a risk only if the second set measures the population at
#' risk where it lives; it is unstable where the denominator surface is
#' small (a small bandwidth makes spikes at sparse edges: CrimeStat warns
#' of the same). Ratios and log ratios are `NA` where the denominator is
#' 0, and log ratios also where the numerator is 0. No variance or
#' tolerance contour is computed (no Monte Carlo test of the risk
#' surface); no adaptive bandwidth and no kernel but the normal.
#'
#' @section Relation to other software:
#' With `rel = TRUE`, `op = "ratio"` and a common bandwidth it is the
#' ratio of densities of `spatstat.explore::relrisk()` (which also offers
#' bandwidth selection and edge correction by its own rules).
#'
#' @param x,y The first points: `x` and `y` vectors, or a two-column
#'   matrix in `x` with `y = NULL`; planar.
#' @param x2,y2 The second points, in the same form.
#' @param w,w2 `NULL`, or one weight from 0 per point of each set.
#' @param h `NULL`, or one or two positive standard deviations of the
#'   kernel, used for both sets.
#' @param win `NULL`, or the study rectangle `c(xmin, xmax, ymin, ymax)`.
#' @inheritParams kdsurf
#' @param op `"ratio"`, `"logratio"`, `"diff"` or `"sum"`. Default `"ratio"`.
#' @param rel `TRUE` to divide each surface by its total weight first.
#'   Default `FALSE`.
#' @param edge `"none"`, `"uniform"` or `"diggle"`, as in [kdsurf()].
#'   Default `"none"`.
#' @return A list of class `kdsurf2`: `x`, `y` (the grid), `z` (the
#'   combined surface, one row per `x` and one column per `y`), `z1`, `z2`
#'   (the two surfaces, relative when `rel`), `h`, `op`, `rel`.
#' @references Levine, N. (2013). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, NCJ 242960
#'   (program version 4.02), ch. 10, pp. 10.22-10.33. Ned Levine & Associates,
#'   Houston, and the National Institute of Justice, Washington, DC.
#'
#'   Kelsall, J. E. and Diggle, P. J. (1995). Non-parametric estimation of
#'   spatial variation in relative risk. *Statistics in Medicine*,
#'   14(21-22), 2335-2342. \doi{10.1002/sim.4780142106}
#'
#'   Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied
#'   Spatial Data Analysis with R*, 2nd ed., ch. 7. Springer.
#'   \doi{10.1007/978-1-4614-7618-4}
#' @seealso [kdsurf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' pop <- cbind(runif(300), runif(300))
#' inc <- pop[runif(300) < pop[, 1], ]
#' r <- kdsurf2(inc, x2 = pop, h = 0.15, nx = 30, rel = TRUE,
#'              op = "logratio", win = c(0, 1, 0, 1))
#' range(r$z, na.rm = TRUE)
#' plot(r)
#' @export
kdsurf2 <- function(x, y = NULL, x2, y2 = NULL, w = NULL, w2 = NULL,
                    h = NULL, win = NULL, nx = 100, ny = nx, op = "ratio",
                    rel = FALSE, edge = "none") {
  p <- .p4xy(x, y, "kdsurf2")
  q <- .p4xy(x2, y2, "kdsurf2", "x2", "y2")
  .sv("kdsurf2", list(x = p$x, y = p$y, x2 = q$x, y2 = q$y, w = w, w2 = w2,
                      h = h, win = win, nx = nx, ny = ny, op = op, rel = rel,
                      edge = edge), "spfit")
}

#' @rdname kdsurf2
#' @inheritParams plot.grvty
#' @return `plot()`: what the surface plot returns, invisibly.
#' @export
plot.kdsurf2 <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "kdsurf2", c("x", "y", "z"))
  nm <- c(ratio = "Ratio", logratio = "Log ratio", diff = "Difference",
          sum = "Sum")
  ttl <- sprintf("%s of %s kernel surfaces", nm[[x$op]],
                 if (isTRUE(x$rel)) "relative" else "intensity")
  .psurf(x$x, x$y, x$z, .pmain(main, ttl), pal = pal, ...)
}
