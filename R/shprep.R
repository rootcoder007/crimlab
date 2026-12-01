#' Preprocessing of shoeprint images: contrast and filters
#'
#' The preprocessing of the ElementAccidentalSensor of Wiesner,
#' Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1): inversion so
#' that the pattern is bright on a dark background, global or local
#' contrast adjustment by brightness maps \eqn{I_-}{I-} and \eqn{I_+}{I+},
#' and Gaussian and Laplacian filters in either order. The result goes to
#' [thrbin()]. The plot shows the original and the processed image side
#' by side (as the columns of figure 17.1).
#'
#' @section Setting and notation:
#' A grey image \eqn{I(x, y) \in [0, 1]}{I(x, y) in [0, 1]}, rows
#' \eqn{x}{x}, columns \eqn{y}{y}. Inversion: \eqn{I \leftarrow 1 -
#' I}{I <- 1 - I} (with `inv = NA` when the median pixel is brighter than
#' the mid-range \eqn{(\min I + \max I)/2}{(min I + max I) / 2}, that is
#' when the bright pixels are the majority and so taken for background:
#' a heuristic; set `inv` when it errs). Contrast (the chapter's
#' formulas): the image is cut into square blocks of `blk` pixels (the
#' last row and column of blocks may be smaller); for block centre
#' \eqn{(x, y)}{(x, y)} with minimum, maximum and mean brightness
#' \eqn{B_{min}, B_{max}, B_{mean}}{Bmin, Bmax, Bmean},
#' \deqn{B_+ = \min(B_{max}, 2B_{mean} - B_{min}), \quad B_- =
#' B_{min};}{B+ = min(Bmax, 2 Bmean - Bmin), B- = Bmin;}
#' when \eqn{B_+ - B_{min} < d_{min}}{B+ - Bmin < dmin},
#' \deqn{B_+ \leftarrow (B_+ + B_{min} + d_{min})/2, \quad B_- \leftarrow
#' (B_+ + B_{min} - d_{min})/2,}{B+ <- (B+ + Bmin + dmin) / 2, B- <- (B+ +
#' Bmin - dmin) / 2,}
#' shifted to \eqn{[1 - d_{min}, 1]}{[1 - dmin, 1]} or \eqn{[0,
#' d_{min}]}{[0, dmin]} when they leave \eqn{[0, 1]}{[0, 1]}. Local maps
#' (Gaussian interpolation over the block centres \eqn{(x, y)}{(x, y)}):
#' \deqn{I_\pm(a, b) = \frac{\sum_{(x, y)} e^{-|(a, b) - (x, y)|^2/(2L^2)}
#' B_\pm(x, y)}{\sum_{(x, y)} e^{-|(a, b) - (x, y)|^2/(2L^2)}};}{I+-(a, b)
#' = sum exp(-|(a, b) - (x, y)|^2 / (2 L^2)) B+-(x, y) / sum exp(-|(a, b)
#' - (x, y)|^2 / (2 L^2));}
#' global: one block, the whole image. Then \eqn{\tilde I = (I -
#' I_-)/(I_+ - I_-)}{I~ = (I - I-) / (I+ - I-)}. Filters: Gaussian
#' smoothing with standard deviation `sig` pixels, and Laplacian
#' sharpening \eqn{I - \lambda \nabla^2 I}{I - lambda Lap(I)} with
#' \eqn{\nabla^2 I(a, b) = I(a{\pm}1, b) + I(a, b{\pm}1) - 4I(a, b)}{Lap
#' I(a, b) = I(a-1, b) + I(a+1, b) + I(a, b-1) + I(a, b+1) - 4 I(a, b)}
#' (\eqn{\lambda}{lambda} = `lap`). The result is clipped to \eqn{[0,
#' 1]}{[0, 1]}.
#'
#' @section Algorithm:
#' Block statistics in one pass; interpolation over all block centres for
#' every pixel, \eqn{O(hw \cdot hw/\mathrm{blk}^2)}{O(h w (h w / blk^2))};
#' the Gaussian filter separable with radius \eqn{\lceil 3\sigma
#' \rceil}{ceiling(3 sigma)} and weights summing to 1; edges replicated
#' for both filters. The chapter gives the Gaussian and Laplacian filters
#' only as "generic" with adjustable variance and magnitude: the
#' sharpening form above is this function's reading, and the "global"
#' contrast is the chapter's block rule with one block.
#'
#' @section Assumptions and limits:
#' The chapter notes that local adjustment suits a homogeneous background
#' with an unevenly bright print, and global adjustment a background of
#' varying brightness (local adjustment then amplifies the background).
#' Preprocessing changes what the later steps see: report the settings
#' with any result, and expect spurious accidentals from noise.
#'
#' @param x A grey image: a numeric matrix with values in \eqn{[0, 1]}{[0,
#'   1]}, or a [pnmrd()] result. For `print()` and `plot()`, a `shprep` result.
#' @param inv `NA` (decide as above), `TRUE` or `FALSE`.
#' @param mthd `"local"`, `"global"` or `"none"` (no contrast step).
#'   Default `"local"`.
#' @param blk Block size in pixels (local contrast). Default 32.
#' @param dmin Minimal contrast \eqn{d_{min}}{dmin}, in \eqn{(0, 1]}{(0,
#'   1]} (default 0.1).
#' @param L Interpolation length in pixels; `NULL` (the default) takes
#'   `blk`.
#' @param sig Standard deviation of the Gaussian filter in pixels (0:
#'   none). Default 0.
#' @param lap Laplacian magnitude \eqn{\lambda}{lambda} (0: none). Default 0.
#' @param ord `"gl"` (Gaussian first) or `"lg"` (default `"gl"`).
#' @return An object of class `"shprep"`: `img` (the processed image),
#'   `orig`, `lo` and `hi` (the maps \eqn{I_-, I_+}{I-, I+}; 0 and 1 for
#'   `"none"`), `inv` (whether inverted), and the settings.
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section
#'   17.7.1. \doi{10.1201/9780367527709-17}
#'
#'   Eltzner, B., Wollnik, C., Gottschlich, C., Huckemann, S. and
#'   Rehfeldt, F. (2015). The filament sensor for near real-time detection
#'   of cytoskeletal fiber structures. *PLoS ONE*, 10(5), e0126346.
#'   \doi{10.1371/journal.pone.0126346}
#' @seealso [pnmrd()], [thrbin()], [cclab()], [shacc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # a synthetic tread: bright bars on a dark ground, lit unevenly
#' m <- outer(1:60, 1:40, function(i, j) {
#'   (0.2 + 0.5 * ((i %/% 6) %% 2)) * (0.5 + j / 80)
#' })
#' p <- shprep(m, inv = FALSE, blk = 10)
#' p
#' plot(p)
#' @export
shprep <- function(x, inv = NA, mthd = c("local", "global", "none"),
                   blk = 32, dmin = 0.1, L = NULL, sig = 0, lap = 0,
                   ord = c("gl", "lg")) {
  fn <- "shprep"
  mthd <- .ckmarg("mthd", fn)
  ord <- .ckmarg("ord", fn)
  I <- .shmat(x, "x", fn)
  if (any(I < 0 | I > 1)) .ckstop(fn, "`x` must have values in [0, 1]")
  if (!is.logical(inv) || length(inv) != 1L) {
    .ckstop(fn, "`inv` must be NA, TRUE or FALSE")
  }
  blk <- .cknum(blk, "blk", fn, whole = TRUE, min = 1, max = 1e6)
  dmin <- .cknum(dmin, "dmin", fn, positive = TRUE, max = 1)
  L <- if (is.null(L)) blk else .cknum(L, "L", fn, positive = TRUE)
  sig <- .cknum(sig, "sig", fn, min = 0, max = 1e4)
  lap <- .cknum(lap, "lap", fn, min = 0)
  r <- .Call(C_clab_r_shprep, I, if (is.na(inv)) -1L else as.integer(inv),
             match(mthd, c("none", "global", "local")) - 1L,
             as.integer(blk), dmin, L, sig, lap, as.integer(ord == "lg"))
  structure(c(r, list(orig = I, mthd = mthd, blk = blk, dmin = dmin, L = L,
                      sig = sig, lap = lap, ord = ord)), class = "shprep")
}

#' @rdname shprep
#' @inheritParams print.cclab
#' @export
print.shprep <- function(x, ...) {
  cat(sprintf("Preprocessed image %d x %d (width x height)%s\n",
              ncol(x$img), nrow(x$img), if (x$inv) ", inverted" else ""))
  cat(sprintf(paste0("contrast %s (blocks %d, d_min %g, L %g); Gaussian ",
                     "sigma %g, Laplacian %g, order %s\n"), x$mthd,
              as.integer(x$blk), x$dmin, x$L, x$sig, x$lap, x$ord))
  invisible(x)
}

#' @rdname shprep
#' @export
plot.shprep <- function(x, ...) {
  .pck(x, "shprep", "orig")
  op <- graphics::par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
  on.exit(graphics::par(op), add = TRUE)
  .shimg(x$orig, main = "original", ...)
  .shimg(x$img, main = paste("contrast:", x$mthd), ...)
  invisible(x)
}
