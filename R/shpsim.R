#' Newton-Raphson against majorisation for the best-fitting circle
#'
#' The comparison of Van Deun and Groenen (2005, section 3) for the circle
#' fit of [shpfit()] (`p = 2`): from every start of a grid, the final
#' value of \eqn{L/n}{L / n} reached by a Newton-Raphson iteration and by
#' the majorisation (their Figure 4); from `nstart` starts uniform on the
#' disc of radius `rad` round the optimum, the smallest final value, the
#' range of the final values and the fewest and most iterations (their
#' Table 2, without computing times). Computed in the core.
#'
#' @param z An \eqn{n \times 2}{n x 2} matrix of points.
#' @param lim,step The grid of starts for both coordinates (theirs and the
#'   defaults: -20 to 20 by 2).
#' @param tol The convergence tolerance: on the change of \eqn{L}{L} for the
#'   grid, on the move of the centre for the disc starts (theirs:
#'   \eqn{10^{-5}}{1e-5} each). Default 1e-5.
#' @inheritParams shpfit
#' @param nstart,rad The disc starts (theirs and the defaults: 1000 on
#'   radius 1).
#' @param seed The seed of the disc starts (default 42).
#' @details
#' \strong{Newton-Raphson.} With \eqn{u_i = x - z_i}{u_i = x - z_i},
#' \eqn{d_i = \lVert u_i\rVert}{d_i = |u_i|}, \eqn{S = \sum_i d_i}{S = sum
#' d_i}, \eqn{a = \sum_i u_i/d_i}{a = sum u_i / d_i} and \eqn{Q = \sum_i
#' (I/d_i - u_i u_i^\top/d_i^3)}{Q = sum (I / d_i - u_i u_i' / d_i^3)},
#' \deqn{\nabla L = 2\sum_i u_i - \frac{2}{n} S a, \qquad \nabla^2 L = 2nI
#' - \frac{2}{n}(a a^\top + S Q),}{grad L = 2 sum u_i - (2 / n) S a, Hess L
#' = 2 n I - (2 / n) (a a' + S Q),}
#' and \eqn{x \leftarrow x - (\nabla^2 L)^{-1} \nabla L}{x <- x - Hess^-1
#' grad}, full steps, no safeguard: a singular Hessian, a non-finite
#' value or an iterate farther from the centroid than 1000 times the spread
#' of the points and the start (where \eqn{L}{L} flattens towards its limit
#' and the stop by `tol` would fall where rounding puts it) gives `NA` (the
#' gaps of their figure). Drezner, Steiner and
#' Wesolowsky (2002) apply Newton's method to the same criterion; the
#' paper does not give their safeguards, so this is the plain iteration.
#'
#' \strong{Majorisation.} \eqn{x^+ = n^{-1}\sum_i (z_i + \bar d_0 u_{i0} /
#' d_{i0})}{x+ = mean_i (z_i + mean(d0) u_i0 / d_i0)} (their eq. 16), the
#' relaxed step \eqn{2x^+ - x_0}{2 x+ - x0} taken when it does not raise
#' \eqn{L}{L}.
#' @return A list of class `shpnr`: `x`, `y` (the grid), `znr`, `zmaj` (the
#'   final \eqn{L/n}{L / n} per start), `table` (`method`, `minfit`,
#'   `range`, `miniter`, `maxiter`), `center` (the optimum) and `pts`.
#' @references
#' Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
#' inspecting circles, ellipses, squares, rectangles, and rhombi. Operations
#' Research, 53(6), 957-967. \doi{10.1287/opre.1050.0253}
#' @seealso [shpfit()], [shpsim()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' r <- shpnr(z, step = 4, nstart = 50)
#' r$table
#' @export
shpnr <- function(z, lim = c(-20, 20), step = 2, tol = 1e-5, maxit = 1000,
                  nstart = 1000, rad = 1, seed = 42) {
  .sv("shpnr", list(z = .asmat(z, "z"), lim = lim, step = step, tol = tol,
                    maxit = maxit, nstart = nstart, rad = rad, seed = seed),
      "list")
}

#' Simulation of circle fits to points on an arc
#'
#' The simulation of Van Deun and Groenen (2005, section 3): for each
#' number of points `n`, error level `err` and coverage angle `angle`,
#' `nrep` times, `n` points at angles uniform on \eqn{[0, a]}{[0, a]}
#' degrees and radius \eqn{1 + e Z}{1 + e Z} (\eqn{Z}{Z} standard normal)
#' round the origin, a start uniform on the unit disc, the majorisation of
#' [shpnr()] to `tol`, and the distance of the centre found to the true
#' centre (0, 0). The table is the analysis of variance of the log
#' distances with \eqn{n}{n} random (their Table 3). The paper's random
#' data are not published: the numbers differ, the design is theirs. The
#' paper does not say how "radius one plus e" draws the error; a normal
#' radial error with standard deviation `err` is assumed.
#'
#' @param n,err,angle The design factors (theirs and the defaults: 3, 4,
#'   6, 10, 20; 0 and 5%; 90, 180 and 360 degrees).
#' @param nrep Replications per cell (theirs: 100). Default 100.
#' @param tol,maxit The stopping rule (theirs: the centre moves less than
#'   \eqn{10^{-5}}{1e-5}). Defaults 1e-5 and 10000.
#' @param seed The seed (default 42).
#' @details
#' \strong{Analysis of variance.} For \eqn{y = \log(\mathrm{distance})}{y =
#' log(distance)} in the balanced \eqn{e \times a \times n}{e x a x n}
#' design with \eqn{r}{r} replications, the sums of squares of the main
#' effects and interactions from the cell and margin means,
#' \eqn{\mathrm{df}}{df}
#' the products of (levels - 1), and, with \eqn{n}{n} random and \eqn{e,
#' a}{e, a} fixed, \eqn{F_e = MS_e/MS_{e\times n}}{F_e = MS_e / MS_exn},
#' \eqn{F_a = MS_a/MS_{a\times n}}{F_a = MS_a / MS_axn}, \eqn{F_{e\times a} =
#' MS_{e\times a}/MS_{e\times a\times n}}{F_exa = MS_exa / MS_exaxn}, the
#' others against the residual mean square; the effect size is
#' \eqn{SS/SS_{\mathrm{total}}}{SS / SS_total}. Their F values match these
#' denominators.
#' @return A list of class `shpsim`: `runs` (`n`, `err`, `angle`, `dist`),
#'   `cells` and `box` (box statistics of \eqn{\log_{10}}{log10} distance
#'   per cell), `out` and `outc` (the values beyond the whiskers and their
#'   cell) and `table` (`source`, `SS`, `df`, `MS`, `F`, `effect`).
#' @references
#' Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
#' inspecting circles, ellipses, squares, rectangles, and rhombi. Operations
#' Research, 53(6), 957-967. \doi{10.1287/opre.1050.0253}
#' @seealso [shpnr()], [shpfit()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- shpsim(n = c(3, 6), angle = c(90, 360), nrep = 5)
#' as.data.frame(s$table)
#' @export
shpsim <- function(n = c(3, 4, 6, 10, 20), err = c(0, 0.05),
                   angle = c(90, 180, 360), nrep = 100, tol = 1e-5,
                   maxit = 10000, seed = 42) {
  r <- .sv("shpsim", list(n = n, err = err, angle = angle, nrep = nrep,
                          tol = tol, maxit = maxit, seed = seed), "list")
  r$runs <- as.data.frame(r$runs)
  r$cells <- as.data.frame(r$cells)
  r$table <- as.data.frame(r$table, stringsAsFactors = FALSE)
  r
}

#' Plot the circle-fit comparisons
#'
#' `shpnr`: the final \eqn{L/n}{L / n} by start as two shaded surfaces,
#' Newton-Raphson above and majorisation below, the points as stars (Van
#' Deun and Groenen 2005, Figure 4). `shpsim`: per coverage angle, box
#' plots of the distance to the true centre by number of points on a log
#' scale, for one error level (their Figures 5 and 6).
#'
#' @param x A [shpnr()] or [shpsim()] result.
#' @param err For `shpsim`: the error level drawn (default `x$cells$err[1]`).
#' @param theta,phi Viewing angles, as for [srf3d()] (defaults 40 and 25).
#' @inheritParams adlas
#' @inheritParams plot.losgeo
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' plot(shpnr(z, step = 4, nstart = 50))
#' @export
plot.shpnr <- function(x, theta = 40, phi = 25, ..., main = NULL) {
  .pck(x, "shpnr", c("x", "y", "znr", "zmaj", "pts"))
  op <- .ppar(mar = c(0.5, 0.5, 2.5, 0.5), mfrow = c(1L, 2L))
  on.exit(graphics::par(op), add = TRUE)
  tt <- c("(a) Newton-Raphson", "(b) Majorisation")
  # one height scale for both panels, from 0 (as the paper draws them)
  zl <- c(0, max(c(x$znr, x$zmaj), na.rm = TRUE))
  for (m in 1:2) {
    g <- srf3d(x$x, x$y, if (m == 1L) x$znr else x$zmaj, theta = theta,
               phi = phi, floor = 0, px = x$pts[, 1], py = x$pts[, 2],
               grid = TRUE, box = FALSE, zlim = zl)
    .p3d(g, .pmain(main, tt[m]), "x[1]", "x[2]", "Variance")
  }
  invisible(x)
}

#' @rdname plot.shpnr
#' @export
plot.shpsim <- function(x, err = x$cells$err[1], ..., main = NULL) {
  .pck(x, "shpsim", c("cells", "box"))
  ce <- x$cells
  an <- unique(ce$angle)
  op <- .ppar(mfrow = c(1L, length(an)))
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(cex = 1)
  yl <- c(floor(min(x$box, x$out)), ceiling(max(x$box, x$out)))
  for (a in an) {
    i <- which(ce$err == err & ce$angle == a)
    o <- x$outc %in% i
    graphics::bxp(list(stats = x$box[, i, drop = FALSE], n = rep(1, length(i)),
                       names = format(ce$n[i]), out = x$out[o],
                       group = match(x$outc[o], i)), ylim = yl, yaxt = "n",
                  xlab = "Number of points", ylab = "Distance to (0,0)",
                  main = .pmain(main, sprintf("%g degrees", a)),
                  boxfill = "black", medcol = "white", outpch = "-",
                  outcex = 1.6, whisklty = 3, boxwex = 0.45, staplewex = 0.6)
    k <- seq(yl[1], yl[2], by = 2)
    graphics::axis(2, at = k, labels = ifelse(k == 0, "1.0",
                                              sprintf("1.0e%d", k)))
  }
  invisible(x)
}
