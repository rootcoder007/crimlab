# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# Classes, print and plot methods of the results of cgstat(), sdell(),
# nnidx(), ripenv(), kmpart(), nnhclu() and stacel(). A result keeps the
# type it had (a named vector, a list or a data frame) with its class put
# first; print() shows it exactly as the bare value printed before.

#' @rdname cgstat
#' @export
print.cgstat <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname cgstat
#' @param main,col,pal Title, colours and palette as in [plotm].
#' @param ... Passed to [ptmap()] by `plot()` and to [print()] by
#'   `print()`.
#' @param pts `NULL`, or the points the result was computed from, drawn
#'   under it.
#' @return `print()` and `plot()` take the result of `cgstat()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: what [ptmap()] returns, invisibly: the mean centre
#'   (cross) with the circle of the standard distance, and the geometric
#'   and harmonic centres where they exist.
#' @export
plot.cgstat <- function(x, pts = NULL, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .spck(x, "cgstat", c("mx", "my", "sdd"))
  e <- .spell(x[["mx"]], x[["my"]], x[["sdd"]], x[["sdd"]], 0)
  .spmap(pts, NULL, list(e$x), list(e$y),
         c(x[["mx"]], x[["gx"]], x[["hx"]]),
         c(x[["my"]], x[["gy"]], x[["hy"]]),
         .pmain(main, sprintf("Centres, standard distance %.4g",
                              x[["sdd"]])), col, pal, ...)
}

#' @rdname sdell
#' @export
print.sdell <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname sdell
#' @param main,col,pal Title, colours and palette as in [plotm], for
#'   `plot.sdell()`.
#' @param pts `NULL`, or the points the ellipse was computed from, drawn
#'   under it.
#' @return `print()` and `plot()` take the result of `sdell()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: what [ptmap()] returns, invisibly: the ellipse and
#'   its centre.
#' @export
plot.sdell <- function(x, pts = NULL, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .spck(x, "sdell", c("mx", "my", "a", "b", "angle"))
  e <- .spell(x[["mx"]], x[["my"]], x[["a"]], x[["b"]], x[["angle"]])
  .spmap(pts, NULL, list(e$x), list(e$y), x[["mx"]], x[["my"]],
         .pmain(main, sprintf("Standard deviational ellipse, area %.4g",
                              x[["area"]])), col, pal, ...)
}

#' @rdname nnidx
#' @export
print.nnidx <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname nnidx
#' @param main,col,pal Title, colours and palette as in [plotm].
#' @param ... Passed to the plotting of lines (as in [plotm]) by
#'   `plot()` and to [print()] by `print()`.
#' @return `print()` and `plot()` take the result of `nnidx()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: the mean k-th neighbour distance and its expectation
#'   under complete spatial randomness, by order, invisibly the data drawn.
#' @export
plot.nnidx <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "nnidx", "order")
  o <- x$order
  k <- seq_len(nrow(o))
  invisible(.plines(k, list(observed = o$mean, `under CSR` = o$exp),
                    .pmain(main, "Mean k-th nearest neighbour distance"),
                    "Order k", "Distance", col, pal, ...))
}

#' @rdname ripenv
#' @export
print.ripenv <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname ripenv
#' @param main,col,pal Title, colours and palette as in [plotm], for
#'   `plot.ripenv()`.
#' @param ... Passed to the plotting of lines (as in [plotm]) by
#'   `plot()` and to [print()] by `print()`.
#' @return `print()` and `plot()` take the result of `ripenv()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: \eqn{L(r) - r}{L(r) - r} of the data with the
#'   pointwise envelope and the mean of the simulations, invisibly the data
#'   drawn.
#' @export
plot.ripenv <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "ripenv", c("env", "test"))
  e <- x$env
  na <- rep(NA_real_, nrow(e))
  ttl <- sprintf("L(r) - r with its envelope (max |dev| %.4g, p %.3g)",
                 x$test[["t"]], x$test[["p"]])
  invisible(.plines(e$r, list(observed = e$obs, `simulation mean` = e$mean),
                    .pmain(main, ttl), "r", "L(r) - r", col, pal,
                    lo = list(e$lo, na), hi = list(e$hi, na), ...))
}

#' @rdname kmpart
#' @export
print.kmpart <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname kmpart
#' @param main,col,pal Title, colours and palette as in [plotm], for
#'   `plot.kmpart()`.
#' @param pts `NULL`, or the points that were grouped, drawn in the colour
#'   of their group.
#' @return `print()` and `plot()` take the result of `kmpart()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: what [ptmap()] returns, invisibly: the points by group
#'   and the group centres.
#' @export
plot.kmpart <- function(x, pts = NULL, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "kmpart", c("cl", "cen"))
  .spmap(pts, x$cl, list(), list(), x$cen$x, x$cen$y,
         .pmain(main, sprintf("K-means partition, %d groups",
                              nrow(x$cen))), col, pal, ...)
}

#' @rdname nnhclu
#' @export
print.nnhclu <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname nnhclu
#' @param main,col,pal Title, colours and palette as in [plotm].
#' @param pts `NULL`, or the points that were clustered, drawn under the
#'   ellipses.
#' @return `print()` and `plot()` take the result of `nnhclu()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: what [ptmap()] returns, invisibly: the ellipse and the
#'   mean centre of every cluster of every order.
#' @export
plot.nnhclu <- function(x, pts = NULL, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "nnhclu", c("cl", "clusters"))
  .spclu(x$clusters, pts, x$cl[, 1L],
         sprintf("Nearest-neighbour hierarchical clusters, %d orders",
                 ncol(x$cl)), main, col, pal, ...)
}

#' @rdname stacel
#' @export
print.stacel <- function(x, ...) {
  .spout(x, ...)
  invisible(x)
}

#' @rdname stacel
#' @param ... Passed to [ptmap()] by `plot()` and to [print()] by
#'   `print()`.
#' @param main,col,pal Title, colours and palette as in [plotm], for
#'   `plot.stacel()`.
#' @param pts `NULL`, or the points searched, drawn under the ellipses.
#' @return `print()` and `plot()` take the result of `stacel()` as `x`;
#'   `print()` returns it invisibly.
#'   `plot()`: what [ptmap()] returns, invisibly: the ellipse and the
#'   mean centre of every hot-spot area.
#' @export
plot.stacel <- function(x, pts = NULL, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "stacel", c("cl", "clusters"))
  .spclu(x$clusters, pts, x$cl,
         sprintf("STAC hot-spot areas, %d", nrow(x$clusters)), main, col,
         pal, ...)
}

#' The ellipses and centres of a table of clusters.
#' @noRd
.spclu <- function(cl, pts, lab, ttl, main, col, pal, ...) {
  ex <- ey <- vector("list", nrow(cl))
  for (i in seq_len(nrow(cl))) {
    e <- .spell(cl$mx[i], cl$my[i], cl$a[i], cl$b[i], cl$angle[i])
    ex[[i]] <- e$x
    ey[[i]] <- e$y
  }
  .spmap(pts, lab, ex, ey, cl$mx, cl$my, .pmain(main, ttl), col, pal, ...)
}

#' The result r with class cls put before the classes it has.
#' @noRd
.spc <- function(r, cls) {
  structure(r, class = c(cls, oldClass(r)))
}

#' .pck() for a result that is a named numeric vector.
#' @noRd
.spck <- function(x, cls, need) {
  if (!is.numeric(x) || !all(need %in% names(x))) {
    stop("plot: `x` is not a complete ", cls, " result (it needs ",
         toString(need), ").", call. = FALSE)
  }
  invisible(x)
}

#' Print x as its bare value (without its first class), return x.
#' @noRd
.spout <- function(x, ...) {
  y <- x
  k <- oldClass(y)[-1L]
  oldClass(y) <- if (length(k)) k else NULL
  print(y, ...)
  invisible(x)
}

#' The points of an ellipse: centre (mx, my), semi-axes a and b, the
#' major axis at angle (radians anticlockwise from east).
#' @noRd
.spell <- function(mx, my, a, b, angle, n = 181L) {
  t <- seq(0, 2 * pi, length.out = n)
  list(x = mx + a * cos(t) * cos(angle) - b * sin(t) * sin(angle),
       y = my + a * cos(t) * sin(angle) + b * sin(t) * cos(angle))
}

#' Points (pts, or none), ellipses and centres drawn on one map.
#' @noRd
.spmap <- function(pts, cl, ex, ey, cx, cy, main, col, pal, ...) {
  xs <- c(unlist(ex), cx)
  ys <- c(unlist(ey), cy)
  ok <- is.finite(xs) & is.finite(ys)
  if (is.null(pts)) {
    # no points: the outlines and centres themselves set the map
    d <- ptmap(xs[ok], ys[ok], ..., main = main, col = col, pal = pal)
  } else {
    d <- ptmap(pts, cl = cl, ..., main = main, col = col, pal = pal)
  }
  for (i in seq_along(ex)) {
    if (all(is.finite(ex[[i]]))) {
      graphics::lines(ex[[i]], ey[[i]], col = "#252525")
    }
  }
  graphics::points(cx, cy, pch = 3, col = "#252525", lwd = 2)
  invisible(d)
}
