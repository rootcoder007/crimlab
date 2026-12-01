# Plot methods of the scaling results: configurations, Shepard diagrams,
# stress scree, stress per point, Procrustes overlays, INDSCAL weights,
# bootstrap regions and biplots, as Borg and Groenen (2005) and Jacoby and
# Armstrong (2014) draw them. Base graphics through the kit of R/plot.R.

#' Plot methods for scaling results
#'
#' Pictures of the results of the scaling family, in the forms of Borg
#' and Groenen (2005) and Jacoby and Armstrong (2014). Each returns,
#' invisibly, the data it drew.
#'
#' @details
#' \strong{MDS fits} (`cmdsf`, `smacf`, `nmdsf`), by `which`:
#' * `"config"`: the configuration (dimensions `dims`, equal units on both
#'   axes), points labelled by the row names of `D` or 1 to n.
#' * `"shepard"`: the Shepard diagram (Borg and Groenen 2005, section
#'   3.3): each pair \eqn{i < j} at (\eqn{\delta_{ij}}{delta_ij},
#'   \eqn{d_{ij}}{d_ij}), with the d-hats as the line: \eqn{\hat d =
#'   \delta}{dhat = delta} for metric fits, the monotone
#'   (pool-adjacent-violators) regression of \eqn{d} on
#'   \eqn{\delta}{delta} as a step line for `nmdsf`.
#' * `"scree"`: stress against the dimensionality \eqn{1, \dots,}{1, ...,}
#'   `kmax` (section 3.5), each refitted with the defaults of the same
#'   function; for `cmdsf` and `nmdsf` their own `stress`, for `smacf` the
#'   normalised \eqn{(\sigma_r / \sum_{i<j} \delta_{ij}^2)^{1/2}}{sqrt(sigma_r
#'   / sum_(i<j) delta_ij^2)}.
#' * `"spp"`: the configuration with a bubble per point whose radius
#'   grows with the fit per point, \eqn{1 - \mathrm{SPP}_i}{1 - SPP_i}
#'   (section 3.4): with \eqn{e_{ij} = f (\hat d_{ij} - d_{ij})}{e_ij = f
#'   (dhat_ij - d_ij)}, \eqn{f} scaling the d-hats to \eqn{\sum_{i<j} \hat
#'   d_{ij}^2 = n(n-1)/2}{sum_(i<j) dhat_ij^2 = n(n - 1)/2},
#'   \eqn{\mathrm{SPP}_i = (n - 1)^{-1} \sum_{j \ne i} e_{ij}^2}{SPP_i =
#'   sum_(j != i) e_ij^2 / (n - 1)}, whose mean is the normalised stress;
#'   radii run linearly from half the largest (worst point) to the
#'   largest (best point), as in Figure 3.5.
#'
#' For `smacf` also (Groenen, Heiser and Meulman 1999): `"smooth"`, the
#' curves of \eqn{|t|}{|t|}, Pliner's \eqn{g_\varepsilon(t)}{g_e(t)} and
#' the smoother \eqn{h_\varepsilon(t)}{h_e(t)} the fit uses, at
#' \eqn{\varepsilon}{e} = the last of `eps` (their Figure 3, two panels,
#' through [smxcrv()]); `"contour"`, contours of the stress of the
#' distances smoothed with each of `eps` (0: unsmoothed) as point `k` moves
#' and the others stay at the solution, one panel per value (the stars are
#' the other points); `"surface"`, the same stress (the terms with point
#' `k`) as perspective wireframes with the contours on the floor, one panel
#' per value stacked (their Figures 1, 2, 4 and 5, through [smxsrf()]);
#' `"starts"`, a box plot of the raw stress of each
#' start (`nstart` above 1; their Figures 6-8 compare such distributions
#' between methods).
#'
#' `D` (the dissimilarities fitted) is needed by `"shepard"`, `"scree"`
#' and `"spp"` for `smacf` and `nmdsf`; `cmdsf` recovers it from its `B`,
#' \eqn{\delta_{ij}^2 = b_{ii} + b_{jj} - 2 b_{ij}}{delta_ij^2 = b_ii + b_jj
#' - 2 b_ij}. Distances are Minkowski with the `p` of the fit.
#'
#' \strong{Others.} `procrs`: the `target` (open circles) and the rotated
#' configuration (filled), each point joined to its target (section 20.3).
#' `indscl`: `"weights"`, the individuals' dimension weights as points
#' with a line from the origin (the subject space of section 22.1), or
#' `"config"`, the group stimulus space. `scboot`: each position with its
#' 95% region (`elo`, `ehi`) or percentile interval (`lo`, `hi`) as a dot
#' chart. `mdsbt`: the configuration with the confidence ellipse of each
#' stimulus (Jacoby and Armstrong 2014, Figure 2), drawn from the
#' covariance of its replicates around its full-data point; `reps = TRUE`
#' adds the aligned replicates. `gproc`: the centroid configuration with
#' each fitted configuration's points joined to it (Figure 21.4).
#' `corran`: the map of rows and columns, `map = "rowprin"` (rows
#' principal, columns standard: Borg and Groenen's eq. 24.6), `"colprin"`
#' or `"symmetric"` (both principal). `webip`: rows in principal
#' coordinates and the variables as arrows in contribution coordinates
#' (Greenacre and Groenen 2016, Figure 2). `vecunf`: objects as points,
#' individuals as arrows (scaled to the plot). `udscl`: the objects on a
#' line. `asymds`: the Gower diagram of bimension `dims` (`"gower"`), or
#' the configuration with the slide vector as an arrow from the origin
#' (`"slide"`).
#'
#' @param x A result of the function the method is for.
#' @param which For MDS fits `"config"` (the default), `"shepard"`,
#'   `"scree"` or `"spp"`, and for `smacf` also `"smooth"`, `"contour"`,
#'   `"surface"` or `"starts"`; for `indscl` `"weights"` (the default) or
#'   `"config"`.
#' @param D The dissimilarities the fit was made from (see Details).
#' @param dims The two dimensions drawn: `1:2` by default.
#' @param kmax The largest dimensionality of the scree: 5 by default.
#' @param k,eps,ngrid For `smacf` `"surface"` and `"contour"`: the point
#'   moved (1 by default), the smoothing values (one panel each;
#'   `c(0, 1)` by default) and the grid points per axis (41 by default);
#'   `eps` also sets the curves of `"smooth"`.
#' @param target For `procrs`: the target configuration.
#' @param reps For `mdsbt`: `TRUE` to draw the aligned replicates.
#' @param map For `corran`: `"rowprin"` (the default), `"colprin"` or
#'   `"symmetric"`.
#' @param labels `NULL` (row names, or numbers) or one label per point.
#' @param ... Passed to the base-graphics frame.
#' @param main The title, `NULL` for the default.
#' @param col,pal Colours, as for every plot of the package ([plotopt()]).
#' @return Invisibly, the data drawn (a data frame, or a list of them).
#' @references Borg, I. and Groenen, P. J. F. (2005). *Modern
#'   Multidimensional Scaling: Theory and Applications*, 2nd ed. Springer,
#'   sections 3.3-3.5, 20.3, 21.3, 22.1, 23.3, 24.2.
#'   \doi{10.1007/0-387-28981-X}
#'
#'   Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap confidence
#'   regions for multidimensional scaling solutions. *American Journal of
#'   Political Science*, 58(1), 264-278. \doi{10.1111/ajps.12056}
#'
#'   Greenacre, M. J. and Groenen, P. J. F. (2016). Weighted Euclidean
#'   biplots. *Journal of Classification*, 33(3), 442-459.
#'   \doi{10.1007/s00357-016-9213-7}
#' @name plotmds
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' D <- as.matrix(dist(matrix(rnorm(30), 10)))
#' f <- smacf(D)
#' plot(f)
#' plot(f, "shepard", D = D)
#' plot(f, "spp", D = D)
#' plot(cmdsf(D), "scree")
#' plot(nmdsf(D, maxit = 50), "shepard", D = D)
NULL

# ---- helpers ----------------------------------------------------------------

# ---- MDS fits ----------------------------------------------------------------

#' @rdname plotmds
#' @export
plot.cmdsf <- function(x, which = "config", D = NULL, dims = 1:2, kmax = 5,
                       labels = NULL, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .pck(x, "cmdsf", c("coords", "B"))
  .mdsplot(x, which, D, dims, kmax, labels, main, col, pal, ...)
}

#' @rdname plotmds
#' @export
plot.smacf <- function(x, which = "config", D = NULL, dims = 1:2, kmax = 5,
                       labels = NULL, ..., main = NULL, col = NULL,
                       pal = NULL, k = 1, eps = c(0, 1), ngrid = 41) {
  .pck(x, "smacf", "coords")
  if (identical(which, "smooth")) {
    return(invisible(plot(smxcrv(eps[length(eps)]), main = main)))
  }
  if (which %in% c("surface", "contour")) {
    if (is.null(D) || !all(dim(as.matrix(D)) == nrow(x$coords))) {
      stop("plot: `D` must be the dissimilarities of the fit.", call. = FALSE)
    }
    if (ncol(x$coords) != 2L) {
      stop("plot: the surface needs two dimensions.", call. = FALSE)
    }
    s <- smxsrf(x$coords, D, k = k, eps = eps,
                p = if (is.null(x$p)) 2 else x$p, ngrid = ngrid,
                full = which == "contour", root = which == "surface")
    plot(s, type = which, main = main, col = col, pal = pal)
    return(invisible(s))
  }
  if (identical(which, "starts")) return(.smxstarts(x, main, col, pal, ...))
  .mdsplot(x, which, D, dims, kmax, labels, main, col, pal, ...)
}

#' @rdname plotmds
#' @export
plot.nmdsf <- function(x, which = "config", D = NULL, dims = 1:2, kmax = 5,
                       labels = NULL, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .pck(x, "nmdsf", "coords")
  .mdsplot(x, which, D, dims, kmax, labels, main, col, pal, ...)
}

# ---- Procrustes, three-way ---------------------------------------------------

#' @rdname plotmds
#' @export
plot.procrs <- function(x, target = NULL, dims = 1:2, labels = NULL, ...,
                        main = NULL, col = NULL, pal = NULL) {
  .pck(x, "procrs", "rotated")
  R <- x$rotated
  if (is.null(target) || !all(dim(as.matrix(target)) == dim(R))) {
    stop("plot: `target` must be the target configuration of the fit.",
         call. = FALSE)
  }
  Tg <- as.matrix(target)
  if (ncol(R) < 2L) dims <- c(1L, 1L)
  cl <- .pcols(2L, col, pal)
  lab <- .mdslab(labels, Tg)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  a <- dims[1L]
  b <- dims[2L]
  .pfrm(.prange(R[, a], Tg[, a]), .prange(R[, b], Tg[, b]),
        .pmain(main, "Procrustes fit to the target"),
        paste("Dimension", a), paste("Dimension", b), asp = 1, ...)
  graphics::segments(Tg[, a], Tg[, b], R[, a], R[, b], col = "#969696")
  graphics::points(Tg[, a], Tg[, b], pch = 1, col = cl[1L], cex = 1.2)
  graphics::points(R[, a], R[, b], pch = 19, col = cl[2L])
  graphics::text(Tg[, a], Tg[, b], lab, pos = 3, cex = 0.8, xpd = NA)
  .pkey("topright", c("target", "fitted"), cl, pch = c(1, 19))
  invisible(data.frame(label = lab, tx = Tg[, a], ty = Tg[, b],
                       x = R[, a], y = R[, b], stringsAsFactors = FALSE))
}

#' @rdname plotmds
#' @export
plot.indscl <- function(x, which = "weights", dims = 1:2, labels = NULL,
                        ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "indscl", c("config", "weights"))
  which <- match.arg(which, c("weights", "config"))
  if (which == "config") {
    return(.mdsfrm(x$config, dims, .mdslab(labels, x$config),
                   .pmain(main, "Group stimulus space"), col, pal, ...))
  }
  W <- x$weights
  if (ncol(W) < max(dims)) {
    stop("plot: `dims` must be two of the ", ncol(W), " dimensions.",
         call. = FALSE)
  }
  lab <- .mdslab(labels, W)
  a <- W[, dims[1L]]
  b <- W[, dims[2L]]
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(c(0, max(a, 0.1)), c(0, max(b, 0.1)),
        .pmain(main, "Dimension weights of the individuals"),
        paste("Weight on dimension", dims[1L]),
        paste("Weight on dimension", dims[2L]), asp = 1, ...)
  graphics::segments(0, 0, a, b, col = "#969696")
  graphics::points(a, b, pch = 19, col = cl)
  graphics::text(a, b, lab, pos = 3, cex = 0.8, xpd = NA)
  invisible(data.frame(label = lab, w1 = a, w2 = b, stringsAsFactors = FALSE))
}

#' @rdname plotmds
#' @export
plot.gproc <- function(x, dims = 1:2, labels = NULL, ..., main = NULL,
                       col = NULL, pal = NULL) {
  .pck(x, "gproc", c("fitted", "centroid"))
  Z <- x$centroid
  fm <- x$fitted
  K <- dim(fm)[3L]
  if (ncol(Z) < 2L) dims <- c(1L, 1L)
  a <- dims[1L]
  b <- dims[2L]
  cl <- .pcols(K, col, pal)
  lab <- .mdslab(labels, Z)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(fm[, a, ]), .prange(fm[, b, ]),
        .pmain(main, "Centroid and fitted configurations"),
        paste("Dimension", a), paste("Dimension", b), asp = 1, ...)
  for (k in seq_len(K)) {
    graphics::segments(Z[, a], Z[, b], fm[, a, k], fm[, b, k], col = cl[k])
    graphics::points(fm[, a, k], fm[, b, k], pch = .ppch(k), col = cl[k],
                     cex = 0.7)
  }
  graphics::points(Z[, a], Z[, b], pch = 19, cex = 1.2)
  graphics::text(Z[, a], Z[, b], lab, pos = 3, cex = 0.8, xpd = NA)
  invisible(data.frame(label = rep(lab, K), set = rep(seq_len(K), each =
                         nrow(Z)), x = as.vector(fm[, a, ]),
                       y = as.vector(fm[, b, ]), stringsAsFactors = FALSE))
}

# ---- bootstrap ---------------------------------------------------------------

#' @rdname plotmds
#' @export
plot.scboot <- function(x, labels = NULL, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "scboot", c("lo", "hi"))
  est <- if (!is.null(x$est)) x$est else x$mean
  lo <- if (!is.null(x$elo)) x$elo else x$lo
  hi <- if (!is.null(x$ehi)) x$ehi else x$hi
  lab <- if (is.null(labels)) as.character(seq_along(est)) else labels
  if (length(lab) != length(est)) {
    stop("plot: `labels` must have one label per position.", call. = FALSE)
  }
  o <- order(est)
  .pdots(lab[o], est[o], lo[o], hi[o],
         .pmain(main, "Bootstrap positions with 95% regions"), "Position",
         col, pal, ...)
}

#' @rdname plotmds
#' @export
plot.mdsbt <- function(x, dims = 1:2, reps = FALSE, labels = NULL, ...,
                       main = NULL, col = NULL, pal = NULL) {
  .pck(x, "mdsbt", c("est", "cov", "crit"))
  X <- x$est
  if (ncol(X) < 2L || length(dims) != 2L || max(dims) > ncol(X)) {
    stop("plot: `dims` must be two of the dimensions; a one-dimensional ",
         "solution has intervals, not ellipses (see `se`).", call. = FALSE)
  }
  lab <- .mdslab(labels, X)
  # the shadow of the m-dimensional ellipsoid on the two axes drawn
  crit <- x$crit
  el <- lapply(seq_len(nrow(X)), function(i) {
    .mdsell(X[i, dims], x$cov[dims, dims, i], crit)
  })
  allx <- c(X[, dims[1L]], unlist(lapply(el, function(e) e[, 1L])))
  ally <- c(X[, dims[2L]], unlist(lapply(el, function(e) e[, 2L])))
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(allx), .prange(ally),
        .pmain(main, sprintf("%g%% bootstrap confidence ellipses",
                             100 * x$level)),
        paste("MDS axis", dims[1L]), paste("MDS axis", dims[2L]), asp = 1,
        ...)
  if (isTRUE(reps)) {
    graphics::points(x$reps[, , dims[1L]], x$reps[, , dims[2L]], pch = ".",
                     col = "#969696")
  }
  for (e in el) graphics::lines(e, col = cl)
  graphics::points(X[, dims[1L]], X[, dims[2L]], pch = 19, col = cl)
  graphics::text(X[, dims[1L]], X[, dims[2L]], lab, pos = 3, cex = 0.8,
                 xpd = NA)
  invisible(data.frame(label = rep(lab, each = 100),
                       x = unlist(lapply(el, function(e) e[, 1L])),
                       y = unlist(lapply(el, function(e) e[, 2L])),
                       stringsAsFactors = FALSE))
}

# ---- biplots and others ------------------------------------------------------

#' @rdname plotmds
#' @export
plot.corran <- function(x, dims = 1:2, map = "rowprin", ..., main = NULL,
                        col = NULL, pal = NULL) {
  .pck(x, "corran", c("rowp", "rows", "colp", "cols"))
  map <- match.arg(map, c("rowprin", "colprin", "symmetric"))
  .mdsdims(x$rowp, dims)
  A <- if (map == "colprin") x$rows else x$rowp
  B <- if (map == "rowprin") x$cols else x$colp
  pc <- sprintf("%.1f%%", 100 * x$share[dims])
  mn <- .pmain(main, paste0("Correspondence analysis (", pc[1L], ", ",
                            pc[2L], ")"))
  .mdsbi(A, B, .mdslab(NULL, A), .mdslab(NULL, B), dims, mn, col, pal,
         FALSE, ...)
}

#' @rdname plotmds
#' @export
plot.webip <- function(x, dims = 1:2, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .pck(x, "webip", c("rowp", "colc"))
  .mdsdims(x$rowp, dims)
  pc <- sprintf("%.1f%%", 100 * x$share[dims])
  mn <- .pmain(main, paste0("Weighted Euclidean biplot (", pc[1L], ", ",
                            pc[2L], ")"))
  .mdsbi(x$rowp, x$colc, .mdslab(NULL, x$rowp), .mdslab(NULL, x$colc), dims,
         mn, col, pal, TRUE, ...)
}

#' @rdname plotmds
#' @export
plot.vecunf <- function(x, dims = 1:2, ..., main = NULL, col = NULL,
                        pal = NULL) {
  .pck(x, "vecunf", c("coords", "vectors"))
  .mdsdims(x$coords, dims)
  Y <- x$vectors
  s <- max(abs(x$coords[, dims])) / max(sqrt(rowSums(Y[, dims,
                                                         drop = FALSE]^2)))
  .mdsbi(x$coords, Y * s, .mdslab(NULL, x$coords), .mdslab(NULL, Y), dims,
         .pmain(main, "Vector model of unfolding"), col, pal, TRUE, ...)
}

#' @rdname plotmds
#' @export
plot.udscl <- function(x, labels = NULL, ..., main = NULL, col = NULL,
                       pal = NULL) {
  .pck(x, "udscl", "coords")
  v <- x$coords
  lab <- .mdslab(labels, v)
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(v), c(-1, 1), .pmain(main, "Unidimensional scaling"),
        "Position", "", yaxt = "n", ...)
  graphics::abline(h = 0, col = "#BDBDBD")
  graphics::points(v, rep(0, length(v)), pch = 19, col = cl)
  graphics::text(v, rep(0, length(v)), lab, pos = 3, srt = 45, cex = 0.8,
                 xpd = NA)
  invisible(data.frame(label = lab, x = v, stringsAsFactors = FALSE))
}

#' @rdname plotmds
#' @export
plot.asymds <- function(x, dims = 1:2, labels = NULL, ..., main = NULL,
                        col = NULL, pal = NULL) {
  .pck(x, "asymds", "coords")
  X <- x$coords
  if (is.null(x$slide)) {
    if (ncol(X) < 2L) stop("plot: no bimension to draw.", call. = FALSE)
    d <- .mdsfrm(X, dims, .mdslab(labels, X),
                 .pmain(main, "Gower diagram"), col, pal, ...)
    graphics::segments(0, 0, d$x, d$y, col = "#BDBDBD")
    return(invisible(d))
  }
  if (ncol(X) < 2L) dims <- c(1L, 1L)
  d <- .mdsfrm(X, dims, .mdslab(labels, X),
               .pmain(main, "Slide-vector model"), col, pal, ...)
  z <- x$slide[dims]
  graphics::arrows(0, 0, z[1L], z[2L], length = 0.1, lwd = 2)
  invisible(d)
}

#' the configuration frame: equal units, labelled points
#' @noRd
.mdsfrm <- function(X, dims, lab, main, col, pal, ..., cex = 1, pch = 19) {
  if (!is.matrix(X) || ncol(X) < max(dims) || length(dims) != 2L) {
    stop("plot: `dims` must be two of the ", NCOL(X), " dimensions.",
         call. = FALSE)
  }
  x <- X[, dims[1L]]
  y <- X[, dims[2L]]
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(x), .prange(y), main, paste("Dimension", dims[1L]),
        paste("Dimension", dims[2L]), asp = 1, ...)
  graphics::points(x, y, pch = pch, col = cl, cex = cex)
  graphics::text(x, y, lab, pos = 3, cex = 0.8, xpd = NA)
  invisible(data.frame(label = lab, x = x, y = y, stringsAsFactors = FALSE))
}

#' labels: given, else row names, else 1..n
#' @noRd
.mdslab <- function(labels, X, D = NULL) {
  n <- NROW(X)
  if (!is.null(labels)) {
    if (length(labels) != n) {
      stop("plot: `labels` must have one label per point (", n, ").",
           call. = FALSE)
    }
    return(as.character(labels))
  }
  rn <- rownames(X)
  if (is.null(rn) && !is.null(D)) rn <- rownames(D)
  if (is.null(rn)) as.character(seq_len(n)) else rn
}

#' the dissimilarities of a fit: D given, else from cmdsf's B
#' @noRd
.mdsdel <- function(x, D) {
  if (is.null(D) && inherits(x, "cmdsf") && !is.null(x$B)) {
    B <- x$B
    d2 <- outer(diag(B), diag(B), "+") - 2 * B
    D <- sqrt(pmax(d2, 0))
  }
  if (is.null(D)) {
    stop("plot: this picture needs `D`, the dissimilarities fitted.",
         call. = FALSE)
  }
  D <- as.matrix(D)
  if (nrow(D) != nrow(x$coords) || ncol(D) != nrow(D)) {
    stop("plot: `D` must be the square matrix the fit was made from.",
         call. = FALSE)
  }
  D
}

#' Minkowski distances between the rows of X
#' @noRd
.mdsdist <- function(X, p = 2) {
  as.matrix(stats::dist(X, method = "minkowski", p = p))
}

#' pairs i < j: delta, distance and d-hat (identity, or monotone for nmdsf)
#' @noRd
.mdspairs <- function(x, D) {
  X <- x$coords
  p <- if (is.null(x$p)) 2 else x$p
  dx <- .mdsdist(X, p)
  u <- upper.tri(D)
  de <- D[u]
  dd <- dx[u]
  dh <- de
  if (inherits(x, "nmdsf")) {
    o <- order(de)
    dh <- numeric(length(de))
    dh[o] <- stats::isoreg(seq_along(o), dd[o])$yf
  }
  data.frame(i = row(D)[u], j = col(D)[u], delta = de, dist = dd,
             dhat = dh)
}

#' stress per point (Borg and Groenen 2005, section 3.4)
#' @noRd
.mdsspp <- function(pr, n) {
  f <- sqrt(n * (n - 1) / 2 / sum(pr$dhat^2))
  e2 <- (f * (pr$dhat - pr$dist))^2
  s <- numeric(n)
  for (k in seq_along(e2)) {
    s[pr$i[k]] <- s[pr$i[k]] + e2[k]
    s[pr$j[k]] <- s[pr$j[k]] + e2[k]
  }
  s / (n - 1)
}

.mdsplot <- function(x, which, D, dims, kmax, labels, main, col, pal, ...) {
  which <- match.arg(which, c("config", "shepard", "scree", "spp"))
  X <- x$coords
  if (is.null(X)) stop("plot: `x` has no `coords`.", call. = FALSE)
  # a one-dimensional fit: its dimension against itself ("config", "spp")
  if (ncol(X) < 2L) dims <- c(1L, 1L)
  if (which == "config") {
    return(.mdsfrm(X, dims, .mdslab(labels, X, D),
                   .pmain(main, "MDS configuration"), col, pal, ...))
  }
  D <- .mdsdel(x, D)
  if (which == "scree") return(.mdsscree(x, D, kmax, main, col, pal, ...))
  pr <- .mdspairs(x, D)
  if (which == "shepard") return(.mdsshep(x, pr, main, col, pal, ...))
  s <- .mdsspp(pr, nrow(X))
  fp <- 1 - s
  r <- if (diff(range(fp)) > 0) {
    0.5 + 0.5 * (fp - min(fp)) / diff(range(fp))
  } else {
    rep(1, length(fp))
  }
  d <- .mdsfrm(X, dims, .mdslab(labels, X, D),
               .pmain(main, "Fit per point"), col, pal, ..., cex = 0.6)
  graphics::symbols(d$x, d$y, circles = r * 0.06 * diff(range(d$x, d$y)),
                    inches = FALSE, add = TRUE, fg = .pcols(1L, col, pal),
                    xpd = NA)
  d$spp <- s
  d$fpp <- fp
  invisible(d)
}

.mdsshep <- function(x, pr, main, col, pal, ...) {
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(pr$delta), .prange(pr$dist, pr$dhat),
        .pmain(main, "Shepard diagram"), "Dissimilarities",
        "Distances and d-hats", ...)
  graphics::points(pr$delta, pr$dist, pch = 1, col = cl)
  o <- order(pr$delta)
  graphics::lines(pr$delta[o], pr$dhat[o],
                  type = if (inherits(x, "nmdsf")) "s" else "l", lwd = 2,
                  col = cl)
  invisible(pr)
}

.mdsscree <- function(x, D, kmax, main, col, pal, ...) {
  n <- nrow(D)
  k <- seq_len(max(1L, min(as.integer(kmax), n - 1L)))
  st <- vapply(k, function(m) {
    if (inherits(x, "cmdsf")) return(cmdsf(D, m)$stress)
    if (inherits(x, "nmdsf")) return(nmdsf(D, m)$stress)
    sqrt(smacf(D, m)$stress / sum(D[upper.tri(D)]^2))
  }, 0)
  d <- data.frame(ndim = k, stress = st)
  .pgrp(k, st, rep("", length(k)), .pmain(main, "Stress by dimensionality"),
        "Dimensions", "Stress", col, pal, ...)
  invisible(d)
}

#' points of the ellipse (z - m)' S^-1 (z - m) = crit
#' @noRd
.mdsell <- function(m, S, crit, np = 100) {
  e <- eigen(S, symmetric = TRUE)
  a <- seq(0, 2 * pi, length.out = np)
  u <- cbind(cos(a), sin(a)) %*% diag(sqrt(pmax(e$values, 0) * crit), 2)
  sweep(u %*% t(e$vectors), 2, m, "+")
}

#' two sets of points (rows filled, columns open) and optional arrows
#' @noRd
.mdsbi <- function(A, B, la, lb, dims, main, col, pal, arrows, ...) {
  cl <- .pcols(2L, col, pal)
  a <- dims[1L]
  b <- dims[2L]
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(A[, a], B[, a], 0), .prange(A[, b], B[, b], 0), main,
        paste("Dimension", a), paste("Dimension", b), asp = 1, ...)
  graphics::abline(h = 0, v = 0, col = "#BDBDBD", lty = 3)
  graphics::points(A[, a], A[, b], pch = 19, col = cl[1L])
  graphics::text(A[, a], A[, b], la, pos = 3, cex = 0.8, xpd = NA)
  if (arrows) {
    graphics::arrows(0, 0, B[, a], B[, b], length = 0.08, col = cl[2L])
  } else {
    graphics::points(B[, a], B[, b], pch = 2, col = cl[2L])
  }
  graphics::text(B[, a], B[, b], lb, pos = 1, cex = 0.8, col = cl[2L],
                 xpd = NA)
  invisible(list(
    rows = data.frame(label = la, x = A[, a], y = A[, b],
                      stringsAsFactors = FALSE),
    cols = data.frame(label = lb, x = B[, a], y = B[, b],
                      stringsAsFactors = FALSE)
  ))
}

.mdsdims <- function(M, dims) {
  if (ncol(M) < max(dims)) {
    stop("plot: `dims` must be two of the ", ncol(M), " dimensions.",
         call. = FALSE)
  }
  invisible(dims)
}
