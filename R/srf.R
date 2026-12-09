#' Drawing geometry of a surface seen in perspective
#'
#' Computes, in the package's C++ core, everything needed to draw the surface
#' \eqn{z(x, y)}{z(x, y)} given on a grid as a perspective view with the
#' contour lines of \eqn{z}{z} on the floor of the box below it, the way the
#' surface figures of Groenen, Heiser and Meulman (1999) and Van Deun and
#' Groenen (2005) are drawn. Every binding (R, the command line, Python)
#' draws these same polygons, segments and labels; [plot()] of the result
#' draws them in R.
#'
#' @param x,y Increasing grid values (at least two each).
#' @param z A `length(x)` by `length(y)` matrix, `z[i, j]` the height at
#'   `(x[i], y[j])`; `NA` cells are left out.
#' @param z2 `NULL` (the default: one surface) or a second surface over the
#'   same grid, drawn with the first in one back-to-front order (a
#'   majoriser over a loss).
#' @param theta,phi Viewing angles in degrees: the turn about the vertical
#'   axis and the elevation above the floor (0 to 90). Defaults -30 and 25.
#' @param shade `TRUE` for grey facets lit from `ltheta`, `lphi`; `FALSE`
#'   for a white wireframe (default `TRUE`).
#' @param ltheta,lphi The light, in degrees, turned and raised from the
#'   direction of the viewer (defaults -60 and 20).
#' @param expand The height of the box relative to its width (default 0.6).
#' @param levels `NULL` (the default: about `nlev` round levels) or the
#'   contour levels for the floor.
#' @param nlev About how many round contour levels when `levels` is `NULL`
#'   (default 10).
#' @param floor How far the floor lies below the lowest value, as a
#'   fraction of the range of the values (0: at the lowest value). Default 0.5.
#' @param px,py `NULL` (the default: none) or points marked on the floor
#'   (as stars).
#' @param zlim `NULL` (the default: the range of `z` and `z2`, nothing
#'   cut) or the range of heights of the box; cells with a corner outside
#'   it are left out (the surface is cut at the box).
#' @param grid `TRUE` for dotted grid lines on the back walls and floor
#'   (default `FALSE`).
#' @param box `TRUE` for the whole box; `FALSE` for the floor and the three
#'   far vertical edges (the look of Groenen, Heiser and Meulman 1999).
#'   Default `TRUE`.
#' @details
#' \strong{Projection.} With \eqn{(u, v, w)}{(u, v, w)} the box coordinates,
#' \eqn{u = 2(x - x_{\min})/(x_{\max} - x_{\min}) - 1}{u = 2 (x - xmin) /
#' (xmax - xmin) - 1}, \eqn{v}{v} likewise from \eqn{y}{y} and \eqn{w = e
#' (2(z - z_0)/(z_1 - z_0) - 1)}{w = e (2 (z - z0) / (z1 - z0) - 1)} (\eqn{e}{e}
#' = `expand`, \eqn{z_0}{z0} the floor, \eqn{z_1}{z1} the top), the page
#' coordinates are, for \eqn{\theta, \varphi}{theta, phi} the angles,
#' \deqn{a = u\cos\theta - v\sin\theta,\quad b = u\sin\theta + v\cos\theta,
#' \quad s_x = a,\quad s_y = w\cos\varphi + b\sin\varphi}{a = u cos(theta)
#' - v sin(theta), b = u sin(theta) + v cos(theta), sx = a, sy = w cos(phi)
#' + b sin(phi)}
#' (an orthographic view) and the depth is \eqn{\delta = -b\cos\varphi +
#' w\sin\varphi}{depth = -b cos(phi) + w sin(phi)}, larger nearer the viewer.
#'
#' \strong{Hidden surfaces.} The grid cells are drawn as quadrilaterals in
#' increasing order of the mean depth of their corners (the painter's
#' algorithm), after the floor contours and the back edges of the box and
#' before the three edges at the nearest top corner, so that the surface
#' hides what lies behind it. Exact for a surface over a grid seen from
#' \eqn{\varphi > 0}{phi > 0} with cells small against its curvature; two
#' surfaces (`z2`) that cross are sorted cell by cell, which can misorder
#' cells near the crossing.
#'
#' \strong{Shading.} With \eqn{n}{n} the normal of a cell (the cross product
#' of its diagonals) and \eqn{\ell}{l} the unit light vector, the grey level
#' is \eqn{0.2 + 0.8\,|n^\top\ell|/\lVert n\rVert}{0.2 + 0.8 |n'l| / |n|}
#' (1 = white; Lambert's cosine law with an ambient fifth; the absolute
#' cosine lights both sides of the surface).
#'
#' \strong{Contours.} Marching squares on each cell: the crossings of a
#' level on the four edges by linear interpolation; at a saddle (four
#' crossings) the pairs are joined by the side of the mean of the four
#' corners. The levels are `levels` or about `nlev` values at 1, 2 or 5
#' times a power of 10 within the range of `z`.
#'
#' @return A list of class `srf3d`: `fx`, `fy` (four page corners per facet,
#'   back to front), `fs` (grey level per facet), `fk` (1 or 2: the
#'   surface), `bx`, `by` (12 box edges, two points each), `bf` (1 for an
#'   edge drawn over the surface), `gx`, `gy` (grid segments), `tx`, `ty`
#'   (tick segments), `lx`, `ly`, `lab`, `lanc` (tick labels and their
#'   anchor: 0 left, 1 centre, 2 right), `ttx`, `tty` (places of the x, y
#'   and z titles), `cx`, `cy`, `cl` (contour segments in data coordinates
#'   and their level), `ux`, `uy` (the same on the floor, on the page),
#'   `mx`, `my` (the marked points on the page) and `lim` (the page extent).
#' @references
#' Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#' optimization in least-squares multidimensional scaling by distance
#' smoothing. Journal of Classification, 16(2), 225-254.
#' \doi{10.1007/s003579900055}
#'
#' Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
#' inspecting circles, ellipses, squares, rectangles, and rhombi. Operations
#' Research, 53(6), 957-967. \doi{10.1287/opre.1050.0253}
#' @seealso [smxsrf()], [shpsrf()], [plot.srf3d()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- seq(-2, 2, length.out = 21)
#' s <- srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2))
#' length(s$fs)
#' @export
srf3d <- function(x, y, z, z2 = NULL, theta = -30, phi = 25, shade = TRUE,
                  ltheta = -60, lphi = 20, expand = 0.6, levels = NULL,
                  nlev = 10, floor = 0.5, px = NULL, py = NULL, zlim = NULL,
                  grid = FALSE, box = TRUE) {
  .sv("srf3d", list(x = x, y = y, z = as.matrix(z),
                    z2 = if (is.null(z2)) NULL else as.matrix(z2),
                    theta = theta, phi = phi, shade = shade, ltheta = ltheta,
                    lphi = lphi, expand = expand, levels = levels,
                    nlev = nlev, floor = floor, px = px, py = py,
                    zlim = zlim, grid = grid, box = box), "list")
}

#' Stress as one point moves, with and without distance smoothing
#'
#' The (smoothed) raw Stress of a configuration as a function of the
#' location of point `k`, the other points fixed, on a grid: the surfaces of
#' Groenen, Heiser and Meulman (1999), Figures 1, 2, 4 and 5. Computed in
#' the C++ core; [plot()] draws them as perspective surfaces (`type =
#' "surface"`) or contours.
#'
#' @param X An \eqn{n \times 2}{n x 2} configuration.
#' @param D The \eqn{n \times n}{n x n} dissimilarities
#'   \eqn{\delta_{ij}}{delta_ij}.
#' @param k The point moved (default 1).
#' @param j `NULL` (the default: every pair with `k`), or one other point:
#'   only the error term of the pair \eqn{(k, j)}{(k, j)} (their Figures 1
#'   and 4).
#' @param eps Smoothing values \eqn{\varepsilon \ge 0}{eps >= 0}, one surface
#'   each (0: no smoothing). Default 0.
#' @param p The Minkowski exponent \eqn{q \ge 1}{q >= 1} (`Inf` allowed).
#'   Default 2.
#' @param xlim,ylim `NULL` (the range of `X` widened by half its width) or
#'   the grid's range for the two coordinates of point `k`.
#' @param ngrid Grid points per axis (at most 401). Default 41.
#' @param full `FALSE`: the terms of the pairs with `k` (the part of Stress
#'   that varies, as the paper plots it); `TRUE`: all pairs (default `FALSE`).
#' @param root `TRUE` for the square root of the sum, \eqn{\sigma}{sigma}
#'   itself (their Figures 2 and 5 plot \eqn{\sigma(x_{41},
#'   x_{42})}{sigma(x41, x42)}, whose square is the sum). Default `FALSE`.
#' @details
#' \strong{Definition.} With \eqn{h_\varepsilon(t) = t^2/(2\varepsilon) +
#' \varepsilon/2}{h_e(t) = t^2 / (2 e) + e / 2} for \eqn{|t| < \varepsilon}{|t|
#' < e} and \eqn{|t|}{|t|} otherwise (their eq. 5) and the smoothed distance
#' \eqn{d_{ij}(X \mid \varepsilon) = (\sum_s h_\varepsilon(x_{is} -
#' x_{js})^q)^{1/q}}{d_ij(X | e) = (sum_s h_e(x_is - x_js)^q)^(1/q)} (eq. 7;
#' \eqn{\max_s}{max_s} for \eqn{q = \infty}{q = Inf}; \eqn{\varepsilon = 0}{e
#' = 0} the Minkowski distance), the value at \eqn{(x_{k1}, x_{k2})}{(x_k1,
#' x_k2)} is \deqn{\sigma_\varepsilon(x_{k1}, x_{k2}) = \sum_{j \ne k}
#' (\delta_{kj} - d_{kj}(X \mid \varepsilon))^2}{sigma_e(x_k1, x_k2) =
#' sum_(j != k) (delta_kj - d_kj(X | e))^2}
#' (eq. 8 without weights, the terms not involving \eqn{k}{k} dropped),
#' over one pair with `j`, over all pairs \eqn{i < j}{i < j} with `full`;
#' with `root` its square root.
#' The paper's example (p. 227): \eqn{n = 4}{n = 4}, \eqn{x_1 = (0, 0)}{x1 =
#' (0, 0)}, \eqn{x_2 = (5, 0)}{x2 = (5, 0)}, \eqn{x_3 = (2, -1)}{x3 = (2,
#' -1)}, \eqn{\delta_{14} = 5}{delta_14 = 5}, \eqn{\delta_{24} = 3}{delta_24
#' = 3}, \eqn{\delta_{34} = 2}{delta_34 = 2}; see the examples.
#'
#' \strong{Algorithm.} Direct evaluation on the
#' \eqn{n_g \times n_g}{ng x ng} grid, \eqn{O(n_g^2 n)}{O(ng^2 n)} per
#' \eqn{\varepsilon}{e} (\eqn{O(n_g^2 n^2)}{O(ng^2 n^2)} with `full`).
#' @return A list of class `smxsrf`: `x`, `y` (the grid), `z` (an `ngrid`
#'   by `ngrid` by `length(eps)` array) and `eps`; the inputs the plot
#'   needs in the attribute `in`.
#' @references
#' Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#' optimization in least-squares multidimensional scaling by distance
#' smoothing. Journal of Classification, 16(2), 225-254.
#' \doi{10.1007/s003579900055}
#' @seealso [smacf()], [smxcrv()], [srf3d()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' X <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
#' D <- matrix(0, 4, 4)
#' D[4, 1:3] <- D[1:3, 4] <- c(5, 3, 2)
#' s <- smxsrf(X, D, k = 4, eps = c(2, 5), xlim = c(-2, 8),
#'             ylim = c(-4, 4), ngrid = 21, root = TRUE)
#' plot(s)
#' @export
smxsrf <- function(X, D, k = 1, j = NULL, eps = 0, p = 2, xlim = NULL,
                   ylim = NULL, ngrid = 41, full = FALSE, root = FALSE) {
  r <- .sv("smxsrf", list(X = .asmat(X, "X"), D = .asmat(D, "D"), k = k, j = j,
                          eps = eps, p = p, xlim = xlim, ylim = ylim,
                          ngrid = ngrid, full = full, root = root), "list")
  attr(r, "in") <- list(X = .asmat(X, "X"), k = k, j = j, root = root)
  r
}

#' The smoothers of the absolute value in distance smoothing
#'
#' \eqn{|t|}{|t|}, Pliner's smoother \eqn{g_\varepsilon(t)}{g_e(t)} and
#' Huber's \eqn{h_\varepsilon(t)}{h_e(t)}, and \eqn{h_\gamma(t)}{h_gamma(t)}
#' with \eqn{\gamma = .6922\varepsilon}{gamma = .6922 e}: the curves of
#' Groenen, Heiser and Meulman (1999), Figure 3 (computed in the core).
#'
#' @param eps \eqn{\varepsilon > 0}{e > 0} (default 1).
#' @param gamma The ratio \eqn{\gamma/\varepsilon}{gamma / e}; .692258 by
#'   default, the minimiser of their eq. 6.
#' @param n Points on the curve (default 401).
#' @param lim The curves are drawn for \eqn{|t| \le}{|t| <=} `lim` \eqn{\cdot
#'   \varepsilon}{* e} (default 1.6).
#' @details
#' \deqn{g_\varepsilon(t) = \begin{cases} t^2(3\varepsilon - |t|)/(3
#' \varepsilon^2) + \varepsilon/3 & |t| < \varepsilon \\ |t| &
#' \text{otherwise}\end{cases}, \qquad h_\varepsilon(t) = \begin{cases}
#' t^2/(2\varepsilon) + \varepsilon/2 & |t| < \varepsilon \\ |t| &
#' \text{otherwise}\end{cases}}{g_e(t) = t^2 (3 e - |t|) / (3 e^2) + e / 3
#' and h_e(t) = t^2 / (2 e) + e / 2 for |t| < e; both |t| otherwise}
#' (their eqs. 3 and 5). They choose \eqn{\gamma}{gamma} to minimise
#' \eqn{\tau(\gamma) = \int_0^\varepsilon (h_\gamma(t) - g_\varepsilon(t))^2
#' dt}{tau(gamma) = integral_0^e (h_gamma(t) - g_e(t))^2 dt} (eq. 6), which
#' gives \eqn{\gamma = .692258\varepsilon}{gamma = .692258 e}.
#' @return A list of class `smxcrv`: `t`, `abs`, `g`, `h`, `hg`
#'   (\eqn{h_\gamma}{h_gamma}), `eps` and `gamma` (\eqn{\gamma}{gamma} itself).
#' @references
#' Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
#' optimization in least-squares multidimensional scaling by distance
#' smoothing. Journal of Classification, 16(2), 225-254.
#' \doi{10.1007/s003579900055}
#' @seealso [smxsrf()], [smacf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' plot(smxcrv())
#' @export
smxcrv <- function(eps = 1, gamma = 0.692258, n = 401, lim = 1.6) {
  .sv("smxcrv", list(eps = eps, gamma = gamma, n = n, lim = lim), "list")
}

#' Variance of l_p distances over the centre, and its majoriser
#'
#' The loss \eqn{L(x)/n}{L(x) / n} of [shpfit()], the variance of the
#' \eqn{l_p}{l_p} distances from a centre \eqn{x}{x} to the points, on a grid
#' of centres (Van Deun and Groenen 2005, Figure 2); with `x0`, also the
#' quadratic majorising function at the supporting point `x0` (their
#' Figure 3). Computed in the core; [plot()] draws the surfaces.
#'
#' @inheritParams shpnr
#' @param p The Minkowski exponent \eqn{p \ge 1}{p >= 1} (`Inf` allowed).
#'   Default 2.
#' @param rot,w `NULL` (identity, weights 1) or the rotation \eqn{T} and
#'   weights of a [shpfit()] result (its `T` and `w`): the distances are
#'   taken between \eqn{W T^\top z_i}{W T'z_i} and \eqn{W T^\top c}{W T'c}.
#' @param xlim,ylim `NULL` (the range of `z` widened by a quarter of its
#'   width) or the range of the grid of centres.
#' @param ngrid Grid points per axis (at most 401). Default 41.
#' @param x0 `NULL` (the default: no majoriser) or the supporting point of
#'   the majoriser.
#' @details
#' \strong{Loss.} \eqn{L(x) = \sum_i d_i^2 - (\sum_i d_i)^2/n}{L(x) = sum_i
#' d_i^2 - (sum_i d_i)^2 / n} (their eq. 4), `z` the value \eqn{L/n}{L / n}.
#'
#' \strong{Majoriser.} With \eqn{u_{is} = x_s - v_{is}}{u_is = x_s - v_is}
#' and \eqn{a_{is}, b_{is}}{a_is, b_is} the coefficients of [shpfit()] at
#' \eqn{x_0}{x0} (their eqs. 7-13), \deqn{g(x \mid x_0) = \sum_{is} a_{is}
#' u_{is}^2 - 2\sum_{is} u_{is} b_{is} + k, \quad k: g(x_0 \mid x_0) =
#' L(x_0),}{g(x | x0) = sum a_is u_is^2 - 2 sum u_is b_is + k, k such that
#' g(x0 | x0) = L(x0),}
#' and `z2` is \eqn{g/n}{g / n}: \eqn{g \ge L}{g >= L} everywhere, equal at
#' \eqn{x_0}{x0} (the sandwich of their eq. 5). For \eqn{p = 2}{p = 2}
#' \eqn{g(x \mid x_0) = \sum_i d_i^2 - 2\bar d_0 \sum_i u_i^\top
#' u_{i0}/d_{i0} + k}{g(x | x0) = sum d_i^2 - 2 mean(d0) sum_i u_i'u_i0 /
#' d_i0 + k}.
#' @return A list of class `shpsrf`: `x`, `y`, `z` (`ngrid` by `ngrid`) and,
#'   with `x0`, `z2`, `x0` and `L0` (\eqn{L(x_0)/n}{L(x0) / n}).
#' @references
#' Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
#' inspecting circles, ellipses, squares, rectangles, and rhombi. Operations
#' Research, 53(6), 957-967. \doi{10.1287/opre.1050.0253}
#' @seealso [shpfit()], [srf3d()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' plot(shpsrf(z, xlim = c(-20, 20), ylim = c(-20, 20), ngrid = 31))
#' @export
shpsrf <- function(z, p = 2, rot = NULL, w = NULL, xlim = NULL, ylim = NULL,
                   ngrid = 41, x0 = NULL) {
  r <- .sv("shpsrf", list(z = .asmat(z, "z"), p = p, rot = rot, w = w,
                          xlim = xlim, ylim = ylim, ngrid = ngrid, x0 = x0),
           "list")
  attr(r, "in") <- list(pts = .asmat(z, "z"))
  r
}

# ---- drawing the core's geometry ---------------------------------------------

#' Plot a perspective surface
#'
#' Draws the geometry of [srf3d()] (or, through the methods below, of the
#' surfaces of [smxsrf()] and [shpsrf()]) with base graphics: the same
#' facets, edges, contours, ticks and labels the command line's `plotsvg`
#' draws. `type = "contour"` draws the contour lines in the plane instead.
#'
#' @param x A [srf3d()], [smxsrf()], [shpsrf()] or [smxcrv()] result.
#' @param type `"surface"` (perspective) or `"contour"` (default `"surface"`).
#' @param theta,phi,shade Viewing angles and shading, as for [srf3d()]
#'   (defaults `theta = -30` and `shade = FALSE` for an [smxsrf()] result,
#'   `theta = 40` and `shade = TRUE` for a [shpsrf()] one; `phi = 25`).
#' @inheritParams plot.losgeo
#' @inheritParams adlas
#' @return Invisibly, the geometry drawn (a list of [srf3d()] results for
#'   `smxsrf` with several smoothing values).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- seq(-2, 2, length.out = 21)
#' plot(srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2)))
#' @export
plot.srf3d <- function(x, ..., main = NULL) {
  .pck(x, "srf3d", c("fx", "lim"))
  op <- .ppar(mar = c(0.5, 0.5, 2.5, 0.5))
  on.exit(graphics::par(op), add = TRUE)
  .p3d(x, .pmain(main, ""), "x", "y", "z")
  invisible(x)
}

#' @rdname plot.srf3d
#' @param col,pal Colours of the contour lines, as for the package's other
#'   plots.
#' @param zlim For `shpsrf`: `NULL` (the default: nothing cut) or the
#'   height range drawn (their Figure 3a cuts the majoriser at 80).
#' @export
plot.smxsrf <- function(x, type = c("surface", "contour"), theta = -30,
                        phi = 25, shade = FALSE, ..., main = NULL,
                        col = NULL, pal = NULL) {
  .pck(x, "smxsrf", c("x", "y", "z", "eps"))
  if (is.null(attr(x, "in"))) {
    stop("plot: `x` must be a smxsrf() result.", call. = FALSE)
  }
  type <- .ckmarg("type", "plot")
  ne <- length(x$eps)
  op <- if (type == "surface") {
    .ppar(mar = c(0.5, 0.5, 2.5, 0.5), mfrow = c(1L, ne))
  } else {
    .ppar(mfrow = c(1L, ne))
  }
  on.exit(graphics::par(op), add = TRUE)
  out <- lapply(seq_len(ne), function(m) {
    .psmx(x, m, type, theta, phi, shade, main, col, pal)
  })
  invisible(out)
}

#' @rdname plot.srf3d
#' @export
plot.shpsrf <- function(x, type = c("surface", "contour"), theta = 40,
                        phi = 25, shade = TRUE, ..., main = NULL,
                        col = NULL, pal = NULL, zlim = NULL) {
  .pck(x, "shpsrf", c("x", "y", "z"))
  pts <- attr(x, "in")$pts
  if (is.null(pts)) stop("plot: `x` must be a shpsrf() result.", call. = FALSE)
  type <- .ckmarg("type", "plot")
  sf <- type == "surface"
  g <- srf3d(x$x, x$y, x$z, z2 = x$z2, theta = theta, phi = phi,
             shade = shade, nlev = if (sf) 10 else 20, floor = 0,
             px = pts[, 1], py = pts[, 2], grid = sf, box = !sf,
             zlim = zlim)
  op <- if (sf) .ppar(mar = c(0.5, 0.5, 2.5, 0.5)) else .ppar()
  on.exit(graphics::par(op), add = TRUE)
  if (sf) {
    .p3d(g, .pmain(main, if (is.null(x$z2)) "Variance over the centre" else
      "Loss and majoriser at x0"), "x[1]", "x[2]", "Variance")
  } else {
    .pfrm(range(x$x), range(x$y), .pmain(main, "Variance of the distances"),
          "x1", "x2", asp = 1)
    .psg(g$cx, g$cy, col = .pcols(1L, col, pal))
    graphics::points(pts, pch = 8)
  }
  invisible(g)
}

#' @rdname plot.srf3d
#' @export
plot.smxcrv <- function(x, ..., main = NULL) {
  .pck(x, "smxcrv", c("t", "abs", "g", "h", "hg", "eps", "gamma", "lx"))
  e <- x$eps
  gm <- x$gamma
  t <- x$t
  at <- function(v, u) v[which.min(abs(t - u))]
  op <- .ppar(mfrow = c(1L, 2L), mar = c(2.6, 1, 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  ttl <- list(quote(group("|", t, "|") * ", " * g[epsilon] * " (Pliner) and " *
                      h[epsilon] * " (Huber)"),
              quote(h[gamma] * " with " * gamma == 0.6922 * epsilon *
                      ", and " * g[epsilon]))
  for (r in 1:2) {
    hh <- if (r == 1L) x$h else x$hg
    graphics::plot(range(t), c(0, max(t)), type = "n", axes = FALSE,
                   xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    graphics::box()
    kn <- if (r == 1L) c(-e, 0, e) else c(-e, -gm, 0, gm, e)
    kl <- if (r == 1L) expression(-epsilon, 0, epsilon) else
      expression(-epsilon, -gamma, 0, gamma, epsilon)
    graphics::axis(1, at = kn, labels = kl)
    graphics::title(main = if (is.null(main)) ttl[[r]] else main,
                    font.main = 2, cex.main = 1.1)
    graphics::segments(0, 0, 0, max(t), col = "#636363", lty = 3)
    v <- if (r == 1L) c(-e, e) else c(-e, -gm, gm, e)
    graphics::segments(v, 0, v, vapply(v, function(u) {
      if (abs(u) < e) at(hh, u) else at(x$abs, u)
    }, 0))
    graphics::lines(t, x$abs, lwd = 1.2)
    graphics::lines(t, x$g, lty = if (r == 1L) 1 else 2, lwd = 1.7)
    graphics::lines(t, hh, lty = if (r == 1L) 2 else 1, lwd = 1.7)
    k <- which(x$lpan == r)
    for (q in k) {
      graphics::text(x$lx[q], x$ly[q], .pmx(x$ltxt[q]), adj = x$lanc[q] / 2)
      i <- 6L * (q - 1L) + c(1L, 3L, 5L)
      graphics::segments(x$sx[i], x$sy[i], x$sx[i + 1L], x$sy[i + 1L])
    }
  }
  invisible(x)
}

# a label in plot notation (x[41], sigma[epsilon], g[epsilon](t)) as an
# expression; other text as it is
.pmx <- function(s) {
  if (grepl("^[][A-Za-z0-9(),^ -]+$", s) && !grepl("^[0-9]", s)) {
    return(str2expression(s))
  }
  s
}

# segments from consecutive pairs of points
.psg <- function(x, y, ...) {
  if (!length(x)) return(invisible())
  i <- seq(1L, length(x) - 1L, by = 2L)
  graphics::segments(x[i], y[i], x[i + 1L], y[i + 1L], ...)
}

# one srf3d() geometry: back walls and edges, floor contours, the marked
# points as stars, the facets far to near, the front edges, ticks, labels
.p3d <- function(g, main, xl, yl, zl) {
  l <- g$lim
  wx <- diff(l[1:2])
  wy <- diff(l[3:4])
  graphics::plot.new()
  graphics::plot.window(c(l[1] - 0.08 * wx, l[2] + 0.03 * wx),
                        c(l[3] - 0.03 * wy, l[4] + 0.03 * wy), asp = 1)
  e <- rep(g$bf, each = 2L)
  .psg(g$gx, g$gy, col = "#9E9E9E", lty = 3, lwd = 0.7)
  .psg(g$bx[e == 0], g$by[e == 0], lwd = 0.9)
  .psg(g$ux, g$uy, lwd = 0.8)
  graphics::points(g$mx, g$my, pch = 8, cex = 0.9)
  nf <- length(g$fs)
  if (nf) {
    m <- rbind(matrix(g$fx, 4L), NA)
    n <- rbind(matrix(g$fy, 4L), NA)
    graphics::polygon(m, n, col = grDevices::grey(g$fs), border = "black",
                      lwd = 0.45)
  }
  .psg(g$bx[e == 1], g$by[e == 1], lwd = 0.9)
  .psg(g$tx, g$ty, lwd = 0.9)
  for (a in 0:2) {
    i <- g$lanc == a
    if (any(i)) {
      graphics::text(g$lx[i], g$ly[i], g$lab[i], adj = a / 2, cex = 0.8)
    }
  }
  for (q in 1:3) {
    graphics::text(g$ttx[q], g$tty[q], .pmx(c(xl, yl, zl)[q]),
                   srt = if (q == 3L) 90 else 0, cex = 0.9)
  }
  graphics::title(main = main, font.main = 2, cex.main = 1.05)
}

# the z title of a smxsrf() surface, in plot notation
.smxzl <- function(x, e) {
  a <- attr(x, "in")
  k <- a$k
  if (!is.null(a$j)) {
    kj <- paste0(min(k, a$j), max(k, a$j))
    return(sprintf("(delta[%s] - d[%s]%s)^2", kj, kj,
                   if (e > 0) "(epsilon)" else ""))
  }
  s <- if (e > 0) "sigma[epsilon]" else "sigma"
  if (isTRUE(a$root)) sprintf("%s(x[%d1], x[%d2])", s, k, k) else
    paste0(s, "^2")
}

# the surface (or its contours) of one slice m of a smxsrf() result
.psmx <- function(x, m, type, theta, phi, shade, main, col, pal) {
  k <- attr(x, "in")$k
  X <- attr(x, "in")$X
  e <- x$eps[m]
  sf <- type == "surface"
  g <- srf3d(x$x, x$y, x$z[, , m], theta = theta, phi = phi, shade = shade,
             nlev = if (sf) 10 else 15, px = if (sf) NULL else X[-k, 1],
             py = if (sf) NULL else X[-k, 2], box = !sf)
  if (sf) {
    .p3d(g, .pmain(main, if (length(x$eps) > 1 || e > 0)
      bquote(epsilon == .(e)) else ""), sprintf("x[%d1]", k),
      sprintf("x[%d2]", k), .smxzl(x, e))
  } else {
    .pfrm(range(x$x), range(x$y),
          .pmain(main, sprintf("Stress, point %d moved (e = %g)", k, e)),
          sprintf("x[%d,1]", k), sprintf("x[%d,2]", k))
    .psg(g$cx, g$cy, col = .pcols(1L, col, pal))
    graphics::points(X[-k, , drop = FALSE], pch = 8)
    graphics::points(X[k, 1], X[k, 2], pch = 19)
  }
  g
}
