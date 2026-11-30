# Plots for distance smoothing (Groenen, Heiser and Meulman 1999), shape
# fits (Van Deun and Groenen 2005) and the line-of-sight ordering
# (Rabinowitz 1976).

# h_e(t) (their eq. 5) and Pliner's g_e(t) (eq. 3); e = 0 gives |t|
.hsm <- function(t, e) {
  if (e <= 0) return(abs(t))
  ifelse(abs(t) < e, t^2 / (2 * e) + e / 2, abs(t))
}

.gsm <- function(t, e) {
  ifelse(abs(t) < e, t^2 * (3 * e - abs(t)) / (3 * e^2) + e / 3, abs(t))
}

# smoothed Minkowski distances (eq. 7) of the rows of X
.sdm <- function(X, p, e) {
  n <- nrow(X)
  D <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    h <- .hsm(X[i, ] - X[j, ], e)
    D[i, j] <- if (is.infinite(p)) max(h) else sum(h^p)^(1 / p)
  }
  D
}

# The smoothed stress as point k moves over a grid (their Figures 1, 4, 5).
.smxsurf <- function(x, D, k, eps, ngrid, main, col, pal, ...) {
  X <- x$coords
  if (is.null(D) || !all(dim(as.matrix(D)) == nrow(X))) {
    stop("plot: `D` must be the dissimilarities of the fit.", call. = FALSE)
  }
  if (ncol(X) != 2L) stop("plot: the surface needs two dimensions.",
                          call. = FALSE)
  D <- as.matrix(D)
  p <- if (is.null(x$p)) 2 else x$p
  r <- range(X)
  g <- seq(r[1] - diff(r) / 2, r[2] + diff(r) / 2, length.out = ngrid)
  ne <- length(eps)
  op <- .ppar(mfrow = c(1L, ne))
  on.exit(graphics::par(op), add = TRUE)
  out <- vector("list", ne)
  for (m in seq_len(ne)) {
    S <- matrix(0, ngrid, ngrid)
    for (a in seq_len(ngrid)) for (b in seq_len(ngrid)) {
      Y <- X
      Y[k, ] <- c(g[a], g[b])
      E <- .sdm(Y, p, eps[m])
      S[a, b] <- sum(((D - E)^2)[upper.tri(D)])
    }
    .pfrm(range(g), range(g),
          .pmain(main, sprintf("Stress, point %d moved (e = %g)", k, eps[m])),
          sprintf("x[%d,1]", k), sprintf("x[%d,2]", k), ...)
    graphics::contour(g, g, S, nlevels = 15, add = TRUE,
                      col = .pcols(1L, col, pal), drawlabels = FALSE)
    graphics::points(X[-k, , drop = FALSE], pch = 8)
    graphics::points(X[k, 1], X[k, 2], pch = 19)
    out[[m]] <- S
  }
  invisible(list(grid = g, stress = out, eps = eps))
}

# |t| and the two smoothers (their Figure 3, left panel).
.smxcurv <- function(eps, main, col, pal, ...) {
  t <- seq(-2 * eps, 2 * eps, length.out = 401)
  cl <- .pcols(3L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(range(t), c(0, 2 * eps), .pmain(main, "Smoothers of |t|"), "t",
        "", ...)
  graphics::lines(t, abs(t), col = cl[1], lty = 2)
  graphics::lines(t, .gsm(t, eps), col = cl[2], lty = 3, lwd = 2)
  graphics::lines(t, .hsm(t, eps), col = cl[3], lwd = 2)
  graphics::legend("top", c("|t|", "g (Pliner)", "h (Huber)"), col = cl,
                   lty = c(2, 3, 1), lwd = c(1, 2, 2), bty = "n")
  invisible(data.frame(t = t, abs = abs(t), g = .gsm(t, eps),
                       h = .hsm(t, eps)))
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

#' Plot a shape fit
#'
#' `which = "fit"` draws the points with the fitted circle, ellipse, square,
#' rectangle or rhombus and its centre (as in Figures 7 and 8 of Van Deun
#' and Groenen 2005); `"surface"` draws the contours of the variance of the
#' distances, \eqn{L(x)/n}{L(x) / n}, over the centre with the weights and
#' rotation held at the fit (their Figure 2, as contours).
#'
#' @param x A [shpfit()] result.
#' @param z The points the shape was fitted to.
#' @param which `"fit"` or `"surface"`.
#' @param ngrid Grid points per axis for `"surface"`.
#' @param ... Passed to the plotting frame.
#' @param main Title, or `NULL` for the default.
#' @param col,pal Colours, as for the package's other plots.
#' @return Invisibly, the shape outline (`"fit"`) or the grid and values
#'   (`"surface"`).
#' @examples
#' z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
#'            c(2, -1, 10, -10, 9, -5, 7, -7, 1))
#' plot(shpfit(z), z)
#' @export
plot.shpfit <- function(x, z, which = c("fit", "surface"), ngrid = 61,
                        ..., main = NULL, col = NULL, pal = NULL) {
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
  r <- .prange(z)
  g <- seq(r[1] - diff(r) / 4, r[2] + diff(r) / 4, length.out = ngrid)
  V <- sweep(z %*% x$T, 2, x$w, "*")
  L <- outer(g, g, Vectorize(function(a, b) {
    U <- abs(sweep(-V, 2, solve(x$T %*% diag(1 / x$w), c(a, b)), "+"))
    d <- if (is.infinite(x$p)) apply(U, 1, max) else
      rowSums(U^x$p)^(1 / x$p)
    mean((d - mean(d))^2)
  }))
  .pfrm(range(g), range(g), .pmain(main, "Variance of the distances"),
        "x1", "x2", asp = 1, ...)
  graphics::contour(g, g, L, nlevels = 20, add = TRUE, col = cl[1])
  graphics::points(z, pch = 8)
  graphics::points(x$center[1], x$center[2], pch = 3, col = cl[2])
  invisible(list(grid = g, var = L))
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
#' @param main Title, or `NULL` for the default.
#' @param col,pal Colours, as for the package's other plots.
#' @return Invisibly, `x`.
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
