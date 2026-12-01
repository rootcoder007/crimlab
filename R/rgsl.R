#' Single-linkage clusters of image regions ("cluster elements")
#'
#' Groups the regions of a binary shoeprint image by single-linkage
#' clustering and cuts the tree at its largest distance gap, as Wiesner,
#' Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.2) propose for
#' patterned elements that break into many small regions (a dotted square,
#' a checkerboard: figure 17.5); the convex hull of each cluster is then
#' the candidate element. The plot shows the sorted merge heights with the
#' cut, and the image coloured by cluster.
#'
#' @section Setting and notation:
#' Regions \eqn{R_1, \dots, R_K}{R_1, ..., R_K} ([cclab()]); their
#' distance \eqn{d(R_a, R_b) = \min_{p \in R_a, q \in R_b} \lVert p -
#' q\rVert}{d(R_a, R_b) = min over p in R_a, q in R_b of |p - q|} over
#' pixel centres. Single linkage merges at the lengths \eqn{e_{(1)} \le
#' \dots \le e_{(K-1)}}{e_(1) <= ... <= e_(K-1)} of the edges of a minimum
#' spanning tree. With the cut \eqn{h^*}{h*}, two regions share a cluster
#' when a chain of tree edges shorter than \eqn{h^*}{h*} joins them. By
#' default
#' \deqn{h^* = \frac{e_{(j)} + e_{(j+1)}}{2}, \quad j = \arg\max_j
#' (e_{(j+1)} - e_{(j)}),}{h* = (e_(j) + e_(j+1)) / 2, j = argmax_j
#' (e_(j+1) - e_(j)),}
#' the middle of the largest gap (the first on ties); with fewer than
#' three regions there is no gap and every region stays alone unless `h`
#' is given.
#'
#' @section Algorithm:
#' Boundary pixels of each region (those with a 4-neighbour outside it),
#' all pairwise distances between boundaries, Prim's algorithm on the
#' \eqn{K \times K}{K x K} distances, union-find for the clusters:
#' \eqn{O(B^2 + K^2)}{O(B^2 + K^2)} for \eqn{B}{B} boundary pixels in all.
#' The cost is quadratic in the boundary pixels; for large images with many
#' regions crop to the area of interest first.
#'
#' @section Assumptions and limits:
#' "Largest gap" is a heuristic: the chapter proposes truncating where the
#' tree has a gap "with none or very few nodes"; a sole with several
#' spacings of elements has several gaps, and the largest may separate
#' sole areas rather than patterns. Set `h` from the known spacing when
#' there is one. Clusters are candidates for an examiner to accept.
#'
#' @param x A [cclab()] result, or a binary image (then labelled with
#'   8-adjacency).
#' @param h `NULL` for the largest-gap cut, or a cut height in pixels.
#' @return An object of class `"rgsl"`: `memb` (cluster of each region),
#'   `mst` (data frame `from`, `to`, `dist`), `h` (the cut used), `clus`
#'   (data frame per cluster: `id`, `nreg`, and the [cclab()] statistics
#'   of the union of its regions, `hull` its convex hull area), `lab`.
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section
#'   17.7.2. \doi{10.1201/9780367527709-17}
#'
#'   Gower, J. C. and Ross, G. J. S. (1969). Minimum spanning trees and
#'   single linkage cluster analysis. *Journal of the Royal Statistical
#'   Society, Series C*, 18(1), 54-64. \doi{10.2307/2346439}
#' @seealso [cclab()], [shacc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' b <- matrix(FALSE, 30, 40)
#' for (i in seq(3, 11, 4)) for (j in seq(3, 11, 4)) b[i, j] <- TRUE
#' b[20:26, 25:35] <- TRUE
#' g <- rgsl(b)
#' g
#' plot(g)
#' @export
rgsl <- function(x, h = NULL) {
  fn <- "rgsl"
  if (!inherits(x, "cclab")) x <- cclab(.shbin(x, "x", fn))
  k <- nrow(x$reg)
  if (k < 1L) .ckstop(fn, "the image has no white region")
  hc <- if (is.null(h)) NaN else .cknum(h, "h", fn, positive = TRUE)
  r <- .Call(C_clab_r_rgsl, x$lab, k, hc)
  st <- r$st
  clus <- data.frame(id = seq_len(nrow(st)),
                     nreg = tabulate(r$memb, nrow(st)), area = st[, 1],
                     row = st[, 2] + 1, col = st[, 3] + 1,
                     rmin = st[, 4] + 1, rmax = st[, 5] + 1,
                     cmin = st[, 6] + 1, cmax = st[, 7] + 1,
                     hull = st[, 8], solid = st[, 9])
  mst <- data.frame(from = r$mst[, 1], to = r$mst[, 2], dist = r$mst[, 3])
  structure(list(memb = r$memb, mst = mst, h = r$h, clus = clus,
                 lab = x$lab), class = "rgsl")
}

#' @rdname rgsl
#' @inheritParams print.cepnm
#' @export
print.rgsl <- function(x, ...) {
  cat(sprintf("%d regions in %d single-linkage clusters, cut at %g px\n",
              length(x$memb), nrow(x$clus), x$h))
  print(utils::head(x$clus[x$clus$nreg > 1, c("id", "nreg", "area",
                                                "hull", "solid")], 10L),
        digits = 4)
  invisible(x)
}

#' @rdname rgsl
#' @export
plot.rgsl <- function(x, ...) {
  .pck(x, "rgsl", "mst")
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op), add = TRUE)
  d <- sort(x$mst$dist)
  graphics::plot(seq_along(d), d, type = "h", xlab = "merge",
                 ylab = "single-linkage distance (px)", ...)
  graphics::abline(h = x$h, lty = 2)
  cl <- x$lab
  cl[cl > 0] <- x$memb[cl[cl > 0]]
  .shimg(cl, col = c("black", grDevices::hcl.colors(max(nrow(x$clus), 1L))))
  invisible(x)
}
