# Plots for distance smoothing (Groenen, Heiser and Meulman 1999), shape
# fits (Van Deun and Groenen 2005) and the line-of-sight ordering
# (Rabinowitz 1976).

#' Plot a shape fit
#'
#' `which = "fit"` draws the points with the fitted circle, ellipse, square,
#' rectangle or rhombus and its centre (as in Figures 7 and 8 of Van Deun
#' and Groenen 2005); `"contour"` draws the contours of the variance of the
#' distances, \eqn{L(x)/n}{L(x) / n}, over the centre with the weights and
#' rotation held at the fit; `"surface"` the same as a shaded perspective
#' surface with the contours on the floor and the points as stars (their
#' Figure 2), and with `x0` also the quadratic majoriser at `x0` (their
#' Figure 3); both through [shpsrf()].
#'
#' @param x A [shpfit()] result.
#' @param z The points the shape was fitted to.
#' @param which `"fit"` (the default), `"contour"` or `"surface"`.
#' @param ngrid Grid points per axis for `"contour"` and `"surface"`.
#'   Default 61.
#' @param x0 `NULL` or a supporting point: `"surface"` adds the majoriser.
#' @param xlim,ylim `NULL` or the range of the grid of centres.
#' @param ... Passed to the plotting frame.
#' @inheritParams plot.losgeo
#' @param col,pal Colours, as for the package's other plots.
#' @return Invisibly, the shape outline (`"fit"`) or the grid and values
#'   (the [srf3d()] geometry for `"contour"` and `"surface"`).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' plot(shpfit(z), z)
#' @export
plot.shpfit <- function(x, z, which = c("fit", "contour", "surface"),
                        ngrid = 61, ..., main = NULL, col = NULL, pal = NULL,
                        x0 = NULL, xlim = NULL, ylim = NULL) {
  .pck(x, "shpfit", c("x", "T", "w", "radius", "p"))
  which <- match.arg(which)
  z <- as.matrix(z)
  if (ncol(z) != 2L || length(x$x) != 2L) {
    stop("plot: `z` must be the two-column points of the fit.",
         call. = FALSE)
  }
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  if (which == "fit") {
    B <- .shball(x)
    r <- .prange(z, B)
    .pfrm(r, r, .pmain(main, sprintf("Fitted l_%s ball", format(x$p))),
          "First dimension", "Second dimension", asp = 1, ...)
    graphics::polygon(B, border = cl[1], lwd = 2)
    graphics::points(z, pch = 8)
    graphics::points(x$center[1], x$center[2], pch = 3, col = cl[1])
    return(invisible(B))
  }
  graphics::par(op)
  s <- shpsrf(z, p = x$p, rot = x$T, w = x$w, xlim = xlim, ylim = ylim,
              ngrid = ngrid, x0 = x0)
  g <- plot(s, type = which, main = main, col = col, pal = pal)
  if (which == "contour") {
    graphics::points(x$center[1], x$center[2], pch = 3, col = cl[2])
  }
  invisible(g)
}

#' Plot a line-of-sight ordering
#'
#' Left: the adequacy \eqn{\mathrm{DISCRIM} \cdot
#' \mathrm{DENSE}^{\mathrm{EXPO}}}{DISCRIM * DENSE^EXPO} of each row of
#' \eqn{\hat B}{Bhat} examined, the row used marked. Right: the ranks of the
#' pairs by the cumulative sums against those by the cumulative
#' differences at that row, whose Spearman correlation is `rho`
#' (Rabinowitz 1976, "Goodness of fit"). The paper has no figure of these.
#'
#' @param x A [losord()] result.
#' @param ... Passed to the plotting frame.
#' @inheritParams plot.losgeo
#' @param col,pal Colours, as for the package's other plots.
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
#'            c(20, 60, 60, 60, 20))
#' plot(losord(R))
#' @export
plot.losord <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "losord", c("adequ", "shat", "dhat", "row"))
  cl <- .pcols(2L, col, pal)
  op <- .ppar(mfrow = c(1L, 2L))
  on.exit(graphics::par(op), add = TRUE)
  a <- x$adequ
  .pfrm(c(1, length(a)), .prange(0, a),
        .pmain(main, "Adequacy by row of B-hat"), "Row g", "ADEQU", ...)
  graphics::lines(seq_along(a), a, type = "b", pch = 19, col = cl[1])
  graphics::points(x$row, a[x$row], pch = 1, cex = 2, col = cl[2])
  rs <- rank(x$shat)
  rd <- rank(x$dhat)
  .pfrm(.prange(rs), .prange(rd),
        sprintf("Sums vs differences, rho = %.3f", x$rho),
        "Rank by cumulative sum", "Rank by cumulative difference", ...)
  graphics::points(rs, rd, pch = 19, col = cl[1])
  invisible(x)
}

# The stress of each start (their Figures 6-8 summarise these by box plot).
.smxstarts <- function(x, main, col, pal, ...) {
  if (is.null(x$starts)) {
    stop("plot: `x` has one start; fit with `nstart` above 1.",
         call. = FALSE)
  }
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::boxplot(x$starts, col = .pcols(1L, col, pal), ylab = "Stress",
                    main = .pmain(main, "Stress over random starts"), ...)
  graphics::abline(h = min(x$starts), lty = 3)
  invisible(x$starts)
}

# The fitted l_p ball in the coordinates of z.
.shball <- function(x, k = 361) {
  a <- seq(0, 2 * pi, length.out = k)
  U <- cbind(cos(a), sin(a))
  nr <- if (is.infinite(x$p)) apply(abs(U), 1, max) else
    rowSums(abs(U)^x$p)^(1 / x$p)
  V <- sweep(x$radius * U / nr, 2, x$x, "+")
  t(x$T %*% (t(V) / x$w))
}
