#' Phase-only and normalised cross-correlation of two images
#'
#' Scores the similarity of a questioned impression and a reference image
#' and finds the translation that aligns them, by phase-only correlation
#' (Kuglin and Hines 1975) or normalised cross-correlation, computed with
#' the package's FFT in two dimensions. This goes beyond the methods of
#' Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, ch. 17), which
#' describe no comparison score; it is offered for score-based likelihood
#' ratios built from same-source and different-source scores ([scrlr()]).
#' The plot draws the correlation surface with its peak.
#'
#' @section Setting and notation:
#' Images \eqn{a, b}{a, b} of \eqn{H \times W}{H x W} pixels (padded to
#' powers of 2, see below), \eqn{x = (r, c)}{x = (r, c)} taken modulo the
#' size, \eqn{A, B}{A, B} their discrete Fourier transforms. Normalised
#' cross-correlation (the Pearson correlation of \eqn{a}{a} with
#' \eqn{b}{b} shifted circularly by \eqn{s}{s}):
#' \deqn{\rho(s) = \frac{\sum_x (a(x) - \bar a)(b(x - s) - \bar b)}{HW
#' \sigma_a \sigma_b},}{rho(s) = sum_x (a(x) - abar)(b(x - s) - bbar) / (H W
#' sd_a sd_b),}
#' \eqn{\sigma}{sd} with divisor \eqn{HW}{HW}. Phase-only correlation:
#' \deqn{q(s) = \frac{1}{HW} \sum_k \frac{A(k)\overline{B(k)}}{|A(k)
#' \overline{B(k)}|} e^{2\pi \mathrm{i} \langle k, s\rangle},}{q(s) = (1 /
#' (H W)) sum_k A(k) conj(B(k)) / |A(k) conj(B(k))| exp(2 pi i <k, s>),}
#' terms with \eqn{|A\bar B|}{|A conj(B)|} below \eqn{10^{-12}}{1e-12} of
#' its maximum set to 0. If \eqn{b}{b} is \eqn{a}{a} shifted circularly by
#' \eqn{-d}{-d}, both peak at \eqn{s = d}{s = d}, with value 1. `shift`
#' reports the peak as signed offsets in \eqn{(-H/2, H/2]}{(-H/2, H/2]}
#' rows and \eqn{(-W/2, W/2]}{(-W/2, W/2]} columns: moving \eqn{b}{b} by
#' `shift` aligns it with \eqn{a}{a}.
#'
#' @section Algorithm:
#' Images whose sides are not powers of 2 are padded at the bottom and
#' right to the next powers of 2 with each image's mean (so the padding
#' adds nothing to the centred products of the NCC). Two forward 2-D FFTs
#' (radix-2 along columns, then rows), the cross-power spectrum, one
#' inverse: \eqn{O(HW \log(HW))}{O(H W log(H W))}. The peak is the first
#' maximum in column-major order.
#'
#' @section Assumptions and limits:
#' Circular shifts: content leaving one side re-enters on the other, so
#' with large shifts and padding the peak value falls below what a linear
#' overlap would give. Rotation and scale are not searched (no
#' Fourier-Mellin or log-polar step): align the images first. A high peak
#' says the two images are similar; it says nothing by itself about how
#' many other shoes would give as high a peak. For a likelihood ratio,
#' compute the score for many known same-source and different-source
#' pairs from a relevant population and calibrate ([scrlr()], [cllr()],
#' [tipplt()]).
#'
#' @param a,b Two grey images of the same size: numeric matrices, or
#'   [pnmrd()], [shprep()] or [thrbin()] results.
#' @param mthd `"poc"` (phase-only, the default) or `"ncc"`.
#' @return An object of class `"phcorr"`: `peak` (the score), `shift`
#'   (rows, columns), `surf` (the surface, shifts \eqn{0, 1, \dots}{0, 1,
#'   ...} along each side), `mthd`, `dim` (the padded size).
#' @references
#'   Kuglin, C. D. and Hines, D. C. (1975). The phase correlation image
#'   alignment method. In *Proceedings of the IEEE International
#'   Conference on Cybernetics and Society*, New York, 163-165. Equations
#'   (1) and (2), p. 163.
#'
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton.
#'   \doi{10.1201/9780367527709-17}
#' @seealso [shprep()], [scrlr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' a <- outer(1:32, 1:64, function(i, j) sin(i / 3) * cos(j / 5) + (i > 20))
#' b <- a[c(5:32, 1:4), c(9:64, 1:8)]  # a shifted by -(4, 8)
#' p <- phcorr(a, b)
#' p
#' plot(p)
#' @export
phcorr <- function(a, b, mthd = c("poc", "ncc")) {
  fn <- "phcorr"
  mthd <- .ckmarg("mthd", fn)
  a <- .shmat(a, "a", fn)
  b <- .shmat(b, "b", fn)
  if (!identical(dim(a), dim(b))) {
    .ckstop(fn, "`a` and `b` must have the same size")
  }
  p2 <- function(n) 2^ceiling(log2(n))
  H <- p2(nrow(a))
  W <- p2(ncol(a))
  if (H * W > 2^28) .ckstop(fn, "the images are too large")
  pad <- function(m) {
    o <- matrix(mean(m), H, W)
    o[seq_len(nrow(m)), seq_len(ncol(m))] <- m
    o
  }
  r <- .Call(C_clab_r_phcorr, pad(a), pad(b), as.integer(mthd == "poc"))
  sg <- function(u, n) if (u > n / 2) u - n else u
  structure(list(peak = r$pk[1], shift = c(row = sg(r$pk[2], H),
                                           col = sg(r$pk[3], W)),
                 surf = r$surf, mthd = mthd, dim = c(H, W)),
            class = "phcorr")
}

#' @rdname phcorr
#' @param x A `"phcorr"` object.
#' @inheritParams print.cclab
#' @export
print.phcorr <- function(x, ...) {
  cat(sprintf("%s: peak %.4f at a shift of %g rows, %g columns (%d x %d)\n",
              c(poc = "Phase-only correlation",
                ncc = "Normalised cross-correlation")[[x$mthd]], x$peak,
              x$shift[1], x$shift[2], as.integer(x$dim[2]),
              as.integer(x$dim[1])))
  invisible(x)
}

#' @rdname phcorr
#' @export
plot.phcorr <- function(x, ...) {
  .pck(x, "phcorr", "dim")
  H <- x$dim[1]
  W <- x$dim[2]
  ri <- c((H / 2 + 1):H, 1:(H / 2))
  ci <- c((W / 2 + 1):W, 1:(W / 2))
  if (H == 1) ri <- 1
  if (W == 1) ci <- 1
  u <- c(seq_len(H) - 1)[ri]
  u[u >= H / 2 & H > 1] <- u[u >= H / 2 & H > 1] - H
  v <- c(seq_len(W) - 1)[ci]
  v[v >= W / 2 & W > 1] <- v[v >= W / 2 & W > 1] - W
  graphics::image(v, u, t(x$surf[ri, ci, drop = FALSE]),
                  xlab = "column shift", ylab = "row shift",
                  col = grDevices::hcl.colors(64), ...)
  graphics::points(x$shift[2], x$shift[1], pch = 3, cex = 2)
  invisible(x)
}
