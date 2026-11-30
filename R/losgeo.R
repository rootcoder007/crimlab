#' Line-of-sight geometry of a pair of objects
#'
#' For ideal points \eqn{V_i}{V_i} of individuals and objects \eqn{C_j}{C_j}
#' in the plane, with ratings \eqn{r_{ij} = d(V_i, C_j)}{r_ij = d(V_i, C_j)}
#' (Euclidean), computes in the core what Rabinowitz (1976, Figures 1-3)
#' draws for a pair \eqn{(a, b)}{(a, b)}: the line through
#' \eqn{C_a}{C_a} and \eqn{C_b}{C_b}, and per individual the difference
#' \eqn{|r_{ia} - r_{ib}|}{|r_ia - r_ib|} and the sum \eqn{r_{ia} +
#' r_{ib}}{r_ia + r_ib}; and [losord()] of the ratings beside the true
#' distances of all pairs. [plot()] draws both.
#'
#' @param V An \eqn{n \times 2}{n x 2} matrix of ideal points.
#' @param C A \eqn{q \times 2}{q x 2} matrix of objects.
#' @param pair Two rows of `C`.
#' @param expo Passed to [losord()].
#' @details
#' \strong{Line of sight.} By the triangle inequality \eqn{|r_{ia} -
#' r_{ib}| \le d(C_a, C_b) \le r_{ia} + r_{ib}}{|r_ia - r_ib| <= d(C_a,
#' C_b) <= r_ia + r_ib}, the first an equality exactly when \eqn{V_i}{V_i}
#' lies on the line through the two objects outside the segment, the
#' second exactly on the segment (for the Euclidean norm): individuals near
#' the line "see" the distance of the pair, which is why the largest
#' differences and smallest sums order the pairs (their line-of-sight
#' theorem). `imax` and `imin` are the individuals attaining the largest
#' difference and the smallest sum.
#'
#' \strong{Order.} `diss` is [losord()]'s \eqn{\hat b_{gm}}{bhat_gm} of the
#' ratings (`rev = FALSE`: small is near), `dtrue` the distances
#' \eqn{d(C_j, C_k)}{d(C_j, C_k)} in the same pair order, `rtrue` their
#' Spearman correlation and `rho` [losord()]'s goodness of fit.
#'
#' Figures 4-6 of the paper (the proof's construction, the three schematic
#' distributions, the rating thermometer) are diagrams without data;
#' Figures 7-12 plot the 1968 election study, which the paper does not
#' print.
#' @return A list of class `losgeo`: `R`, `dif`, `sum`, `dab`
#'   (\eqn{d(C_a, C_b)}{d(C_a, C_b)}), `imax`, `imin`, `lx`, `ly` (the line's
#'   ends), `dtrue`, `diss`, `rho`, `rtrue`; the inputs in the attribute
#'   `in`.
#' @references
#' Rabinowitz, G. B. (1976). A procedure for ordering object pairs
#' consistent with the multidimensional unfolding model. Psychometrika,
#' 41(3), 349-373. \doi{10.1007/BF02293560}
#' @seealso [losord()]
#' @examples
#' set.seed(4)
#' V <- matrix(runif(400, -2, 2), 200)
#' C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
#' g <- losgeo(V, C, pair = c(1, 2))
#' c(g$dab, max(g$dif), min(g$sum))
#' plot(g)
#' @export
losgeo <- function(V, C, pair = c(1, 2), expo = 3) {
  r <- .sv("losgeo", list(V = as.matrix(V), C = as.matrix(C), pair = pair,
                          expo = expo), "list")
  attr(r, "in") <- list(V = as.matrix(V), C = as.matrix(C), pair = pair)
  r
}

#' Plot a line-of-sight geometry
#'
#' Left: the ideal points (dots), the objects (labelled circles), the line
#' through the pair (dashed) and its segment (solid), the individuals with
#' the largest difference and the smallest sum filled (the drawing of
#' Rabinowitz 1976, Figures 1-3, on data). Right: [losord()]'s order of the
#' pairs against their true distances.
#'
#' @param x A [losgeo()] result.
#' @param ... Not used.
#' @param main Title, or `NULL` for the default.
#' @return Invisibly, `x`.
#' @examples
#' set.seed(4)
#' V <- matrix(runif(400, -2, 2), 200)
#' C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
#' plot(losgeo(V, C))
#' @export
plot.losgeo <- function(x, ..., main = NULL) {
  .pck(x, "losgeo", c("lx", "ly", "imax", "imin", "dtrue", "diss"))
  op <- .ppar(mfrow = c(1L, 2L))
  on.exit(graphics::par(op), add = TRUE)
  V <- attr(x, "in")$V
  C <- attr(x, "in")$C
  a <- attr(x, "in")$pair
  .pfrm(.prange(V[, 1], C[, 1]), .prange(V[, 2], C[, 2]),
        .pmain(main, sprintf("Line of sight of C%d, C%d", a[1], a[2])),
        "First dimension", "Second dimension", asp = 1)
  graphics::points(V, pch = 20, cex = 0.5, col = "#737373")
  graphics::lines(x$lx, x$ly, lty = 2)
  graphics::lines(C[a, 1], C[a, 2], lwd = 2)
  graphics::points(V[c(x$imax, x$imin), , drop = FALSE], pch = 19, cex = 1.2)
  graphics::points(C, pch = 21, cex = 3.2, bg = "white")
  graphics::text(C[, 1], C[, 2], paste0("C", seq_len(nrow(C))), cex = 0.75)
  .pfrm(.prange(x$dtrue), .prange(x$diss),
        sprintf("Order of the pairs, Spearman %.3f", x$rtrue),
        "True distance of the pair", "Line-of-sight b-hat")
  graphics::points(x$dtrue, x$diss, pch = 19)
  invisible(x)
}
