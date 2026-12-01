#' Connected regions of a binary shoeprint image
#'
#' Segments the white (pattern) pixels of a binary image into contiguous
#' regions, the "contiguous (arbitrarily shaped) white regions" of the
#' element detection of Wiesner, Kaplan-Damary, Eltzner and Huckemann
#' (2020, sec. 17.7.2), with each region's size, position, extent and
#' convexity. The plot colours the regions and numbers them.
#'
#' @section Setting and notation:
#' Pixels \eqn{(r, c)}{(r, c)}, rows from the top, columns from the left.
#' Two white pixels are adjacent when they share a side (`conn = 4`) or a
#' side or a corner (`conn = 8`); a region is a maximal set of white
#' pixels joined by chains of adjacent white pixels. For region \eqn{R}{R}
#' of \eqn{|R|}{|R|} pixels: centroid \eqn{(\bar r, \bar c) = |R|^{-1}
#' \sum_{(r, c) \in R} (r, c)}{(rbar, cbar) = (1 / |R|) sum (r, c)}; the
#' convex hull \eqn{H}{H} of the union of its unit pixel squares, of area
#' \eqn{A_H}{A_H}; solidity \eqn{|R|/A_H \in (0, 1]}{|R| / A_H in (0,
#' 1]}, 1 for a filled rectangle, small for an irregular or ragged region
#' (the chapter's candidates for wear are "irregularly shaped" regions).
#'
#' @section Algorithm:
#' Depth-first flood fill from each unlabelled white pixel in column-major
#' order (so regions are numbered by their first pixel in that order),
#' \eqn{O(hw)}{O(hw)}; the hull by Andrew's monotone chain over the
#' corners of the leftmost and rightmost square of each row of the region,
#' which have the same hull as all the squares.
#'
#' @section Assumptions and limits:
#' Regions are only as good as the binary image: noise makes small
#' regions, touching elements merge. Element shapes (polygons, ellipses,
#' lines: BoofCV and the Line Sensor in the chapter) are not fitted here;
#' [shacc()] compares each region with its hull or moment ellipse.
#'
#' @param x A binary image: a logical or 0/1 matrix, or a [thrbin()] result.
#' @param conn 4 or 8 (default), the adjacency.
#' @return An object of class `"cclab"`: `lab` (integer matrix, 0 black,
#'   region numbers otherwise), `reg` (a data frame of `id`, `area`, `row`,
#'   `col` (centroid, 1-based), `rmin`, `rmax`, `cmin`, `cmax`, `hull`,
#'   `solid`), `conn`.
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section
#'   17.7.2. \doi{10.1201/9780367527709-17}
#' @seealso [thrbin()], [rgsl()], [shacc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' b <- matrix(FALSE, 20, 30)
#' b[3:8, 3:12] <- TRUE
#' b[12:18, 15:25] <- TRUE
#' b[14:16, 18:20] <- FALSE
#' r <- cclab(b)
#' r$reg
#' plot(r)
#' @export
cclab <- function(x, conn = 8) {
  fn <- "cclab"
  b <- .shbin(x, "x", fn)
  conn <- .cknum(conn, "conn", fn)
  if (!conn %in% c(4, 8)) .ckstop(fn, "`conn` must be 4 or 8")
  r <- .Call(C_clab_r_cclab, b, as.integer(conn))
  st <- r$st
  reg <- data.frame(id = seq_len(nrow(st)), area = st[, 1],
                    row = st[, 2] + 1, col = st[, 3] + 1,
                    rmin = st[, 4] + 1, rmax = st[, 5] + 1,
                    cmin = st[, 6] + 1, cmax = st[, 7] + 1,
                    hull = st[, 8], solid = st[, 9])
  structure(list(lab = r$lab, reg = reg, conn = conn), class = "cclab")
}

#' @rdname cclab
#' @param ... Ignored (print) or passed to [graphics::image()] (plot).
#' @export
print.cclab <- function(x, ...) {
  cat(sprintf("%d regions (%d-connected) in a %d x %d image\n",
              nrow(x$reg), as.integer(x$conn), ncol(x$lab), nrow(x$lab)))
  if (nrow(x$reg)) print(utils::head(x$reg, 10L), digits = 4)
  invisible(x)
}

#' @rdname cclab
#' @export
plot.cclab <- function(x, ...) {
  .pck(x, "cclab", "reg")
  k <- nrow(x$reg)
  .shimg(x$lab, col = c("black", grDevices::hcl.colors(max(k, 1L))), ...)
  if (k) {
    graphics::text(x$reg$col, nrow(x$lab) + 1 - x$reg$row, x$reg$id,
                   cex = 0.6, col = "white")
  }
  invisible(x)
}

#' A binary image as a logical matrix: logical or 0/1 numbers, or the img
#' of a thrbin() result.
#' @noRd
.shbin <- function(x, what, fn) {
  if (is.list(x) && !is.null(x$img)) x <- x$img
  ok <- is.matrix(x) && length(x) > 0L &&
    (is.logical(x) || (is.numeric(x) && all(x %in% c(0, 1))))
  if (!ok || anyNA(x)) {
    .ckstop(fn, "`%s` must be a binary image: a logical or 0/1 matrix", what)
  }
  storage.mode(x) <- "logical"
  x
}
