#' Congruent matching cells of two cartridge-case surfaces
#'
#' The congruent matching cells (CMC) score of Song (2013) for two breech
#' face impressions measured on the same pixel grid: the reference surface
#' is cut into square cells, each cell is registered on the compared
#' surface by the rotation and translation that maximise its correlation,
#' and a cell counts as congruent when its correlation is high and its
#' registration agrees with that of the other cells. The count is a
#' score: [detcrv()] gives its precision and recall against the cut-off
#' over a set of comparisons of known truth (VanderPlas et al. 2020,
#' sec. 16.4, Figures 16.6 and 16.8).
#'
#' @section Setting and notation:
#' Surfaces \eqn{A} and \eqn{B}, matrices of heights on one grid (rows
#' \eqn{y}, columns \eqn{x}), pre-processed (form removed, filtered) by
#' the user; `NA` marks pixels outside the breech face. Cells \eqn{C_k}
#' of \eqn{c \times c}{c by c} pixels tile \eqn{A}. For an angle
#' \eqn{\theta}{theta} and shifts \eqn{(\Delta x, \Delta y)}{(dx, dy)},
#' \eqn{B_\theta}{B_theta} is \eqn{B} rotated by \eqn{\theta}{theta} about
#' its centre (bilinear interpolation, `NA` outside) and
#' \deqn{\rho_k(\theta, \Delta x, \Delta y) = \mathrm{cor}\bigl(A[C_k],
#' B_\theta[C_k + (\Delta y, \Delta x)]\bigr),}{rho_k(theta, dx, dy) =
#' cor(A[C_k], B_theta[C_k + (dy, dx)]),}
#' the Pearson correlation over the pixels valid in both (the normalised
#' cross-correlation of the cell).
#'
#' @section Estimator:
#' For each cell, \eqn{(\hat\theta_k, \widehat{\Delta x}_k,
#' \widehat{\Delta y}_k)}{(theta_k, dx_k, dy_k)} maximise
#' \eqn{\rho_k}{rho_k} over the grid of `ang` and the integer shifts with
#' \eqn{|\Delta x|, |\Delta y| \le}{|dx|, |dy| <=} `maxs`, and
#' \eqn{\hat\rho_k}{rho_k} is the maximum. The consensus registration is
#' the median of each parameter over the cells with \eqn{\hat\rho_k \ge
#' T_\rho}{rho_k >= T_rho}, and cell \eqn{k} is a CMC when
#' \deqn{\hat\rho_k \ge T_\rho,\ |\hat\theta_k - \tilde\theta| \le
#' T_\theta,\ |\widehat{\Delta x}_k - \widetilde{\Delta x}| \le T_x,\
#' |\widehat{\Delta y}_k - \widetilde{\Delta y}| \le T_x}{rho_k >= T_rho,
#' |theta_k - median theta| <= T_theta, |dx_k - median dx| <= T_x, |dy_k -
#' median dy| <= T_x}
#' (`tccf`, `tang`, `ttr`); the score is the number of CMCs. Song (2013)
#' states the congruence by thresholds on these differences; Song et al.
#' (2018) model the count among non-matching pairs as binomial to give
#' error rates, which is not done here.
#'
#' @section Algorithm:
#' A full grid search: for each angle, \eqn{B} is rotated once; each cell
#' is correlated at every shift. The cost is \eqn{O(\text{cells} \times
#' \text{angles} \times (2\,\mathrm{maxs} + 1)^2 \times c^2)}{O(cells
#' angles (2 maxs + 1)^2 c^2)}: meant for modest images and search ranges
#' (an FFT search is the tool for large ones). A cell with less than
#' `minv` of its pixels valid in \eqn{A}, or a position with less than
#' `minv` of the cell valid in both, is skipped, as is a shift that moves
#' the cell off the grid or a position where either cell is constant; a
#' cell with no admissible
#' position has `NA` results and is not a CMC. Ties keep the first
#' maximum in the order angle, then \eqn{\Delta y}{dy}, then \eqn{\Delta
#' x}{dx}.
#'
#' @section Assumptions:
#' The two surfaces share the pixel size and orientation convention; the
#' thresholds depend on the instrument and the pre-processing and must be
#' set from validation data; a large count supports a common source only
#' as far as the score distributions of known pairs show (Figure 16.7).
#'
#' @param a,b The reference and compared surfaces: numeric matrices of
#'   one grid, with `NA` for missing pixels.
#' @param cell The cell side in pixels: a whole number from 3.
#' @param ang The rotation angles of `b` to try, in degrees. Default
#'   `seq(-30, 30, by = 3)`.
#' @param maxs The largest shift in pixels: a whole number from 0. Default `10`.
#' @param tccf,tang,ttr The thresholds \eqn{T_\rho, T_\theta, T_x}{T_rho,
#'   T_theta, T_x}: correlation, degrees, pixels.
#'   Defaults `tccf = 0.5`, `tang = 6`, `ttr = 5`.
#' @param minv The smallest share of valid pixels of a cell: in (0, 1].
#'   Default `0.5`.
#' @return A list of class `cmcnt`: `cells`, a data frame with one row per
#'   cell: `row`, `col` (the cell's position in the tiling), `ccf`, `ang`,
#'   `dx`, `dy`, `cmc`; `n`, the number of CMCs; `ncell`, the cells with a
#'   result; `reg`, the consensus `ang`, `dx`, `dy`; `cell`; `a` (for the
#'   plot). Its plot method draws `a` with the cells outlined, the CMCs
#'   filled (the figure type of Figure 16.6).
#'
#'   Errors: `a` and `b` not numeric matrices of one size; a cell larger
#'   than the surface; thresholds out of range.
#' @references
#'   VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
#'   (2020). An introduction to firearms examination for researchers in
#'   statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, chapter 16, section 16.4,
#'   Figures 16.6-16.8. Chapman and Hall/CRC, Boca Raton. ISBN
#'   978-1-138-29540-7. \doi{10.1201/9780367527709-16}
#'
#'   Song, J. (2013). Proposed NIST ballistics identification system (NBIS)
#'   based on 3D topography measurements on correlation cells. *AFTE
#'   Journal*, 45(2), 184-194.
#'
#'   Song, J., Vorburger, T. V., Chu, W., Yen, J., Soons, J. A., Ott, D.
#'   B. and Zhang, N. F. (2018). Estimating error rates for firearm
#'   evidence identifications in forensic science. *Forensic Science
#'   International*, 284, 15-32. \doi{10.1016/j.forsciint.2017.12.013}
#' @seealso [detcrv()], [blfeat()], [cmpsc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' a <- matrix(rnorm(40 * 40), 40)
#' b <- a[c(3:40, 1:2), ] + matrix(rnorm(1600, 0, 0.3), 40)
#' r <- cmcnt(a, b, cell = 10, ang = 0, maxs = 3)
#' r$n
#' r$reg
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' @export
cmcnt <- function(a, b, cell, ang = seq(-30, 30, by = 3), maxs = 10,
                  tccf = 0.5, tang = 6, ttr = 5, minv = 0.5) {
  fn <- "cmcnt"
  ok <- function(m) is.matrix(m) && is.numeric(m)
  if (!ok(a) || !ok(b) || !identical(dim(a), dim(b))) {
    .ckstop(fn, "`a` and `b` must be numeric matrices of one size")
  }
  cell <- .cknum(cell, "cell", fn, min = 3, whole = TRUE)
  if (cell > min(dim(a))) .ckstop(fn, "`cell` is larger than the surface")
  ang <- .cknum(ang, "ang", fn, scalar = FALSE, min = -360, max = 360)
  maxs <- .cknum(maxs, "maxs", fn, min = 0, max = 1e4, whole = TRUE)
  tccf <- .cknum(tccf, "tccf", fn, min = -1, max = 1)
  tang <- .cknum(tang, "tang", fn, min = 0)
  ttr <- .cknum(ttr, "ttr", fn, min = 0)
  minv <- .cknum(minv, "minv", fn, min = 0, max = 1)
  if (minv == 0) .ckstop(fn, "`minv` must be in (0, 1]")
  nr <- floor(nrow(a) / cell)
  nc <- floor(ncol(a) / cell)
  bs <- lapply(ang, function(t) .cmrot(b, t))
  out <- vector("list", nr * nc)
  k <- 0L
  for (cj in seq_len(nc)) {
    for (ci in seq_len(nr)) {
      k <- k + 1L
      ri <- (ci - 1L) * cell + seq_len(cell)
      cc <- (cj - 1L) * cell + seq_len(cell)
      out[[k]] <- c(ci, cj, .cmbest(a[ri, cc], ri, cc, bs, ang, maxs, minv))
    }
  }
  m <- do.call(rbind, out)
  d <- data.frame(row = m[, 1L], col = m[, 2L], ccf = m[, 3L],
                  ang = m[, 4L], dx = m[, 5L], dy = m[, 6L])
  hi <- !is.na(d$ccf) & d$ccf >= tccf
  reg <- c(ang = stats::median(d$ang[hi]), dx = stats::median(d$dx[hi]),
           dy = stats::median(d$dy[hi]))
  d$cmc <- hi & abs(d$ang - reg[["ang"]]) <= tang &
    abs(d$dx - reg[["dx"]]) <= ttr & abs(d$dy - reg[["dy"]]) <= ttr
  d$cmc[is.na(d$cmc)] <- FALSE
  structure(list(cells = d, n = sum(d$cmc), ncell = sum(!is.na(d$ccf)),
                 reg = reg, cell = cell, a = a), class = "cmcnt")
}

#' @rdname cmcnt
#' @param ... Further graphical arguments, for `plot.cmcnt()`.
#' @param x A `cmcnt` result.
#' @param main,col,pal The title, the colour of the CMC cells, and the
#'   palette of the surface.
#' @export
plot.cmcnt <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "cmcnt", c("cells", "a", "cell"))
  a <- x$a
  cl <- .pcols(1L, col, NULL)
  sh <- blpal(.palnm(if (is.null(pal)) "sequential" else pal, "plot"), 9L)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  # rows of the matrix run down the picture, as an image is read
  graphics::image(seq_len(ncol(a)), seq_len(nrow(a)),
                  t(a[rev(seq_len(nrow(a))), , drop = FALSE]), col = sh,
                  main = "", xlab = "x (pixel)", ylab = "y (pixel)",
                  asp = 1, ...)
  graphics::title(main = .pmain(main, sprintf("Congruent matching cells: %d",
                                              x$n)),
                  font.main = 2, cex.main = 1.05)
  d <- x$cells
  s <- x$cell
  x0 <- (d$col - 1) * s + 0.5
  y1 <- nrow(a) - (d$row - 1) * s + 0.5
  graphics::rect(x0, y1 - s, x0 + s, y1,
                 col = ifelse(d$cmc, grDevices::adjustcolor(cl, 0.45), NA),
                 border = "#636363")
  invisible(d)
}

#' b rotated by t degrees about its centre, bilinear, NA outside.
#' @noRd
.cmrot <- function(b, t) {
  if (t %% 360 == 0) {
    return(b)
  }
  nr <- nrow(b)
  nc <- ncol(b)
  ci <- (nr + 1) / 2
  cj <- (nc + 1) / 2
  th <- t * pi / 180
  ii <- rep(seq_len(nr), nc) - ci
  jj <- rep(seq_len(nc), each = nr) - cj
  sx <- cos(th) * jj + sin(th) * ii + cj
  sy <- -sin(th) * jj + cos(th) * ii + ci
  x0 <- floor(sx)
  y0 <- floor(sy)
  fx <- sx - x0
  fy <- sy - y0
  at <- function(y, x) {
    v <- rep(NA_real_, length(x))
    w <- x >= 1 & x <= nc & y >= 1 & y <= nr
    v[w] <- b[cbind(y[w], x[w])]
    v
  }
  # a source exactly on the last row or column needs no neighbour beyond it
  x1 <- ifelse(fx == 0, x0, x0 + 1)
  y1 <- ifelse(fy == 0, y0, y0 + 1)
  v <- (1 - fx) * (1 - fy) * at(y0, x0) + fx * (1 - fy) * at(y0, x1) +
    (1 - fx) * fy * at(y1, x0) + fx * fy * at(y1, x1)
  matrix(v, nr, nc)
}

#' The best angle and shift of one cell: ccf, angle, dx, dy.
#' @noRd
.cmbest <- function(ca, ri, cc, bs, ang, maxs, minv) {
  va <- !is.na(ca)
  n <- length(ca)
  best <- c(NA_real_, NA_real_, NA_real_, NA_real_)
  if (sum(va) < minv * n) {
    return(best)
  }
  nr <- nrow(bs[[1L]])
  nc <- ncol(bs[[1L]])
  for (t in seq_along(ang)) {
    for (dy in -maxs:maxs) {
      r2 <- ri + dy
      if (r2[1L] < 1 || r2[length(r2)] > nr) next
      for (dx in -maxs:maxs) {
        c2 <- cc + dx
        if (c2[1L] < 1 || c2[length(c2)] > nc) next
        pb <- bs[[t]][r2, c2]
        w <- va & !is.na(pb)
        if (sum(w) < minv * n) next
        x <- ca[w]
        y <- pb[w]
        if (stats::var(x) == 0 || stats::var(y) == 0) next
        r <- stats::cor(x, y)
        if (is.na(best[1L]) || r > best[1L]) best <- c(r, ang[t], dx, dy)
      }
    }
  }
  best
}
