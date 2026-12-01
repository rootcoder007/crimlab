#' Thin-plate spline surface
#'
#' `tpsurf()` fits a thin-plate spline to values measured at points in the
#' plane (rates at area centroids, say) and evaluates it on a grid over
#' their box: a smooth surface that passes through the values when `lam`
#' is 0 and is smoothed towards a plane as `lam` grows. It complements
#' [kdsurf()], which smooths the points themselves rather than values at them.
#'
#' @details With points \eqn{s_i = (x_i, y_i)} and values \eqn{z_i},
#'   \eqn{i = 1, \dots, n}{i = 1, ..., n}, the surface is
#'   \deqn{f(s) = \sum_i a_i\, \phi(\|s - s_i\|) + b_0 + b_1 x + b_2 y,
#'     \qquad \phi(r) = r^2 \log r}{f(s) = sum_i a_i phi(|s - s_i|) + b_0 +
#'     b_1 x + b_2 y, phi(r) = r^2 log r}
#'   (Duchon 1977), with \eqn{\phi(0) = 0}{phi(0) = 0}. The coefficients
#'   solve
#'   \deqn{(K + \lambda I)\, a + T b = z, \qquad T^\top a = 0,}{(K + lam I)
#'     a + T b = z, T'a = 0,}
#'   with \eqn{K_{ij} = \phi(\|s_i - s_j\|)}{K_ij = phi(|s_i - s_j|)} and
#'   \eqn{T} the rows \eqn{(1, x_i, y_i)} (Wahba 1990, ch. 2); this is the
#'   minimiser of \eqn{\sum_i (z_i - f(s_i))^2 + \lambda' J(f)}{sum (z_i -
#'   f(s_i))^2 + lam' J(f)}, with \eqn{J} the bending energy (the integral
#'   of the squared second derivatives) and \eqn{\lambda'}{lam'}
#'   proportional to \eqn{\lambda}{lam}. \eqn{\lambda}{lam} is in the units
#'   of \eqn{\phi}{phi}, so its useful size depends on the scale of the
#'   coordinates: try a few values and look at `resid`. The compiled
#'   kernel solves the system by LU decomposition and evaluates the grid.
#'   `fitted` is the surface at the points, so `resid` is 0 for `lam = 0`
#'   up to rounding. The grid spans the box of the points; values outside
#'   the convex hull of the points are extrapolated and should not be read
#'   as measured.
#'
#'   Errors: `x`, `y` and `z` not finite numbers of one length, or fewer
#'   than three points; more than 4000 points; points that all lie on one
#'   line (the plane is not determined); with `lam = 0`, points that repeat
#'   (the system is singular); `lam` below 0; `nx` or `ny` outside 2 to 1000.
#'
#' \strong{Notation.} As above: \eqn{K_{ij} = \phi(\lVert s_i - s_j
#' \rVert)}{K_ij = phi(|s_i - s_j|)}, \eqn{T} the \eqn{n \times 3}{n x 3}
#' matrix of \eqn{(1, x_i, y_i)}, \eqn{\lambda}{lam} = `lam`.
#'
#' \strong{Algorithm.} The \eqn{(n + 3) \times (n + 3)}{(n + 3) x (n +
#' 3)} linear system is solved directly (\eqn{O(n^3)}); the surface is
#' evaluated at each of the `nx` by `ny` grid points over the box of the points.
#'
#' \strong{Assumptions.} A smooth surface; `lam` is chosen by the user
#' (no cross-validation), the values are taken as exact when `lam = 0`,
#' and no standard error of the surface is given; outside the convex hull
#' of the points the surface extrapolates.
#'
#' @param x,y The coordinates of the points. For `print()` and `plot()`,
#'   `x` is a `tpsurf` result.
#' @param z The value at each point.
#' @param lam The smoothing: one number from 0 (0 interpolates). Default 0.
#' @param nx,ny The size of the grid: whole numbers from 2 to 1000
#'   (default 50; `ny` defaults to `nx`).
#' @param ... Not used by `print()`; for `plot()`, passed to
#'   [graphics::image()].
#' @inheritParams chomap
#' @param col Not used: the surface is shaded by `pal`.
#' @return An object of class `tpsurf`, a list: `x` and `y` (the grid),
#'   `z` (the surface on it, `nx` by `ny`, as [graphics::image()] takes
#'   it), `a` (the basis coefficients), `beta` (`const`, `x`, `y`),
#'   `fitted`, `resid` and `lam`. `plot()` draws the surface with its
#'   contours and returns `x`, `y` and `z` invisibly.
#' @references Duchon, J. (1977). Splines minimizing rotation-invariant
#'   semi-norms in Sobolev spaces. In W. Schempp and K. Zeller (eds.),
#'   *Constructive Theory of Functions of Several Variables*, Lecture Notes
#'   in Mathematics 571, 85-100. Springer. \doi{10.1007/BFb0086566}
#'
#'   Wahba, G. (1990). *Spline Models for Observational Data*. SIAM.
#'   \doi{10.1137/1.9781611970128}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- runif(40)
#' y <- runif(40)
#' s <- tpsurf(x, y, sin(4 * x) + y^2 + rnorm(40, sd = 0.05), lam = 0.001,
#'             nx = 30)
#' s
#' plot(s)
#' @export
tpsurf <- function(x, y, z, lam = 0, nx = 50L, ny = nx) {
  f <- "tpsurf"
  .tpchk(x, y, z, f)
  if (!.pnum1(lam, 0)) .ckstop(f, "`lam` must be one number from 0")
  if (!.pnum1(nx, 2, 1000, TRUE) || !.pnum1(ny, 2, 1000, TRUE)) {
    .ckstop(f, "`nx` and `ny` must be whole numbers from 2 to 1000")
  }
  if (length(x) > 4000L) .ckstop(f, "at most 4000 points")
  x <- as.numeric(x)
  y <- as.numeric(y)
  z <- as.numeric(z)
  gx <- seq(min(x), max(x), length.out = nx)
  gy <- seq(min(y), max(y), length.out = ny)
  r <- .Call(C_clab_r_tpsurf, x, y, z, as.numeric(lam), gx, gy)
  structure(
    list(x = gx, y = gy, z = r$z, a = r$a,
         beta = c(const = r$b[1L], x = r$b[2L], y = r$b[3L]),
         fitted = r$fit, resid = z - r$fit, lam = as.numeric(lam)),
    class = "tpsurf"
  )
}

#' @rdname tpsurf
#' @export
print.tpsurf <- function(x, ...) {
  cat("tpsurf: thin-plate spline of ", length(x[["a"]]), " points, lambda ",
      format(x[["lam"]]), ", residual sum of squares ",
      format(signif(sum(x[["resid"]]^2), 4)), "; grid ", length(x[["x"]]),
      " x ", length(x[["y"]]), "\n", sep = "")
  invisible(x)
}

#' @rdname tpsurf
#' @export
plot.tpsurf <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "tpsurf", c("x", "y", "z"))
  .psurf(x$x, x$y, x$z, .pmain(main, "Thin-plate spline surface"),
         pal = pal, ...)
}

#' The points: numbers of the same length, finite, at least three.
#' @noRd
.tpchk <- function(x, y, z, f) {
  if (!is.numeric(x) || !is.numeric(y) || !is.numeric(z) ||
        length(y) != length(x) || length(z) != length(x)) {
    .ckstop(f, "`x`, `y` and `z` must be numbers of the same length")
  }
  if (length(x) < 3L || !all(is.finite(c(x, y, z)))) {
    .ckstop(f, "`x`, `y` and `z` must be finite, at least three points")
  }
}
