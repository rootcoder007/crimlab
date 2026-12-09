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
#' @param pair Two rows of `C`. Default `c(1, 2)`.
#' @param expo Passed to [losord()]. Default `3`.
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
#' Figure 5 (the three distributions of the simulation) and Tables 2 and
#' 3 are [lossim()]; Figures 7-13 and Table 4 (the 1968 election study,
#' whose data the paper does not print) are [losjnt()] on other data.
#' Figure 4 (the construction of the proof of the line-of-sight theorem:
#' a conceptual drawing of points named in the proof, no data or
#' computation behind it) and Figure 6 (a picture of the interviewers'
#' feeling-thermometer card) are not displays of a procedure and are not drawn.
#' @return A list of class `losgeo`: `R`, `dif`, `sum`, `dab`
#'   (\eqn{d(C_a, C_b)}{d(C_a, C_b)}), `imax`, `imin`, `lx`, `ly` (the line's
#'   ends), `lv` (the anchors of the labels of `V`), `box` (the range of
#'   all points: x0, x1, y0, y1), `dtrue`, `diss`, `rho`, `rtrue`; the
#'   inputs in the attribute `in`.
#' @references
#' Rabinowitz, G. (1976). A procedure for ordering object pairs
#' consistent with the multidimensional unfolding model. Psychometrika,
#' 41(3), 349-373. \doi{10.1007/BF02293560}
#' @seealso [losord()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' V <- matrix(runif(400, -2, 2), 200)
#' C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
#' g <- losgeo(V, C, pair = c(1, 2))
#' c(g$dab, max(g$dif), min(g$sum))
#' plot(g)
#' @export
losgeo <- function(V, C, pair = c(1, 2), expo = 3) {
  r <- .sv("losgeo", list(V = .asmat(V, "V"), C = .asmat(C, "C"), pair = pair,
                          expo = expo), "list")
  attr(r, "in") <- list(V = .asmat(V, "V"), C = .asmat(C, "C"), pair = pair)
  r
}

#' Plot a line-of-sight geometry
#'
#' Panel 1: the ideal points (dots, labelled with `vlab`), the objects
#' (labelled circles) and, with `line`, the line through the pair
#' (dashed), its segment (solid) and, filled, the individuals with the
#' largest difference and the smallest sum: the drawing of Rabinowitz (1976),
#' Figures 1-3,
#' on data (his Figures 2 and 3 have no line: `line = FALSE`). Panel 2:
#' [losord()]'s order of the pairs against their true distances. Every
#' position comes from the core result (`lx`, `ly`, `lv`, `box`).
#'
#' @param x A [losgeo()] result.
#' @param which The panels drawn (1, 2 or both). Default `1:2`.
#' @param vlab `NULL` (the default: no labels), `TRUE` (`V1`, `V2`, ...) or the
#'   labels
#'   of the ideal points.
#' @param clab The labels of the objects (`NULL`: `C1`, `C2`, ...).
#' @param line Draw the line and segment of the pair and fill the two
#'   individuals. Default `TRUE`.
#' @inheritParams adlas
#' @param main Title, or `NULL` for the default.
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' V <- matrix(runif(400, -2, 2), 200)
#' C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
#' plot(losgeo(V, C))
#' # Rabinowitz's Figure 1: X, Y on the line through A and B
#' g <- losgeo(rbind(c(-3, 3), c(-2.3, 2.6), c(1.2, 0.6), c(1, -1)),
#'             rbind(c(-2, 2), c(2, -2)))
#' plot(g, which = 1, vlab = c("X", "X'", "Y'", "Y"), clab = c("A", "B"))
#' @export
plot.losgeo <- function(x, which = 1:2, vlab = NULL, clab = NULL,
                        line = TRUE, ..., main = NULL) {
  .pck(x, "losgeo", c("lx", "ly", "imax", "imin", "dtrue", "diss", "lv",
                      "box"))
  op <- .ppar(mfrow = c(1L, length(which)))
  on.exit(graphics::par(op), add = TRUE)
  V <- attr(x, "in")$V
  C <- attr(x, "in")$C
  a <- attr(x, "in")$pair
  if (isTRUE(vlab)) vlab <- paste0("V", seq_len(nrow(V)))
  if (is.null(clab)) clab <- paste0("C", seq_len(nrow(C)))
  if (1 %in% which) {
    .pfrm(x$box[1:2], x$box[3:4],
          .pmain(main, sprintf("Line of sight of %s, %s", clab[a[1]],
                               clab[a[2]])),
          "First dimension", "Second dimension", asp = 1)
    graphics::points(V, pch = 20, cex = if (is.null(vlab)) 0.5 else 1.2,
                     col = if (is.null(vlab)) "#737373" else "#000000")
    if (line) {
      graphics::lines(x$lx, x$ly, lty = 2)
      graphics::lines(C[a, 1], C[a, 2], lwd = 2)
      graphics::points(V[c(x$imax, x$imin), , drop = FALSE], pch = 19,
                       cex = 1.2)
    }
    if (!is.null(vlab)) {
      graphics::text(x$lv[, 1], x$lv[, 2], vlab, adj = c(0, 0), font = 2)
    }
    graphics::points(C, pch = 21, cex = 3.2, bg = "white")
    graphics::points(C, pch = 20, cex = 0.8)
    graphics::text(C[, 1], C[, 2], clab, cex = 0.75, pos = 4, offset = 0.3)
  }
  if (2 %in% which) {
    .pfrm(.prange(x$dtrue), .prange(x$diss),
          sprintf("Order of the pairs, Spearman %.3f", x$rtrue),
          "True distance of the pair", "Line-of-sight b-hat")
    graphics::points(x$dtrue, x$diss, pch = 19)
  }
  invisible(x)
}
