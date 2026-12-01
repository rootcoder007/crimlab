#' Rotation- and scale-invariant registration (Fourier-Mellin)
#'
#' Estimates the rotation, scale and translation that carry a reference
#' image onto a questioned impression, by the Fourier-Mellin method
#' (Reddy and Chatterji 1996): the magnitude spectrum ignores translation,
#' and in log-polar coordinates rotation and scale become shifts found by
#' phase-only correlation; the image is then rotated and scaled back and
#' the translation found by a cross-correlation on the common support. An
#' aid for comparing
#' shoeprints beyond the methods of Wiesner, Kaplan-Damary, Eltzner and
#' Huckemann (2020, ch. 17). The plot shows `a`, `b` and `b` brought back.
#'
#' @section Setting and notation:
#' Images on an \eqn{n \times n}{n x n} grid (padded, below), centre
#' \eqn{c = (n/2, n/2)}{c = (n/2, n/2)}, points \eqn{p = (x, y)}{p = (x,
#' y)} with \eqn{x}{x} the column and \eqn{y}{y} the row. The model
#' \deqn{b(p) = a\big(T^{-1}(p - t - c) + c\big), \quad T = s
#' \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta
#' \end{pmatrix},}{b(p) = a(T^-1 (p - t - c) + c), T = s
#' R(theta),}
#' (\eqn{a}{a} rotated by \eqn{\theta}{theta} and scaled by \eqn{s}{s}
#' about \eqn{c}{c}, then moved by \eqn{t}{t}), so
#' \eqn{|B(k)| = s^2 |A(s R(-\theta) k)|}{|B(k)| = s^2 |A(s R(-theta)
#' k)|}: on log-polar coordinates \eqn{(\varphi, \log \lVert k\rVert)}{(phi,
#' log |k|)} of the magnitude spectra, \eqn{b}{b} is \eqn{a}{a} shifted by
#' \eqn{(\theta, -\log s)}{(theta, -log s)} up to sign. Estimates: with the
#' phase-only peak at \eqn{(u, v)}{(u, v)} (signed, refined by a parabola
#' through the peak and its two neighbours in each direction),
#' \deqn{\hat\theta = -\frac{180\,u}{n_a}, \quad \hat s = \exp\Big(\frac{v
#' \log(n/2 - 1)}{n_r}\Big).}{theta = -180 u / na, s = exp(v log(n/2 - 1) /
#' nr).}
#' The magnitude spectrum is symmetric (\eqn{|A(-k)| = |A(k)|}{|A(-k)| =
#' |A(k)|}), so angles are only found modulo 180 degrees: both
#' \eqn{\hat\theta}{theta} and \eqn{\hat\theta + 180}{theta + 180} are
#' tried. For each, \eqn{b}{b} is warped back, \eqn{b'(p) = b(T(p - c) +
#' c)}{b'(p) = b(T (p - c) + c)} (so that \eqn{b'(p) = a(p -
#' T^{-1}t)}{b'(p) = a(p - T^-1 t)}), on the support \eqn{S}{S} where its
#' source lies in the frame; both images are centred by their weighted
#' means and multiplied by the same weight \eqn{m = 1_S w}{m = 1_S w},
#' \eqn{w}{w} the separable Hann window (one common apodisation), and
#' cross-correlated circularly:
#' \deqn{\rho(e) = \frac{\sum_x \tilde a(x) \tilde b'(x - e)}{\lVert
#' \tilde a\rVert \lVert \tilde b'\rVert}.}{rho(e) = sum_x a~(x) b'~(x
#' - e) / (|a~| |b'~|).}
#' The angle with the higher \eqn{q = \max_e \rho(e)}{q = max rho(e)} is
#' kept; its peak \eqn{\hat e}{e} is refined by a parabola in each
#' direction around that peak, and `shift` is \eqn{\hat t = -T\hat
#' e}{t = -T e}, in pixels of \eqn{b}{b} (rows down, columns right).
#' `qual` is \eqn{q}{q}, a correlation in \eqn{[-1, 1]}{[-1, 1]}.
#'
#' @section Algorithm:
#' Images padded to an \eqn{n \times n}{n x n} power of 2 with their means;
#' centred, multiplied by a separable Hann window, 2-D FFT, \eqn{\log(1 +
#' |F|)}{log(1 + |F|)}, centred; resampled by bilinear interpolation on
#' \eqn{n_a}{na} angles in \eqn{[0, \pi)}{[0, pi)} and \eqn{n_r}{nr} radii
#' \eqn{\rho_j = (n/2 - 1)^{j/n_r}}{rho_j = (n/2 - 1)^(j / nr)}; phase-only
#' correlation; two bilinear warps and two more correlations: \eqn{O(n^2
#' \log n + n_a n_r \log(n_a n_r))}{O(n^2 log n + na nr log(na nr))}.
#'
#' @section Assumptions and limits:
#' Resolution: one log-polar step is \eqn{180/n_a}{180 / na} degrees and a
#' factor \eqn{(n/2 - 1)^{1/n_r}}{(n/2 - 1)^(1 / nr)} of scale (0.70
#' degrees and 3.3% with the defaults at \eqn{n = 128}{n = 128}); the
#' parabolic refinement usually does better, but errors of half a step
#' remain possible, more for small or low-texture images. Scales far from
#' 1 (beyond about 2) and large translations lose common content and fail.
#' The 180-degree choice fails when the pattern itself is symmetric under a
#' half turn (both peaks then agree). Do not trust a registration with
#' `qual` below 0.85: on the synthetic treads of the tests (aperiodic
#' blobs on bars, 128 pixels) correct registrations gave 0.91 to 0.97,
#' and registrations against ten unrelated images carrying the same bars
#' 0.54 to 0.73; 0.85 lies between. A strongly periodic pattern can
#' align at a wrong period with a high `qual`, which no threshold detects:
#' compare `aligned` with `a`. The images must show the same
#' surface: partial, smeared or noisy crime-scene marks lower the peaks. A
#' registration is a step before a comparison, not evidence of a common source.
#'
#' @param a,b Two grey images (numeric matrices, or [pnmrd()],
#'   [shprep()] or [thrbin()] results) of the same size.
#' @param na,nr Numbers of angles and radii of the log-polar grid (powers
#'   of 2). Defaults `na = 256`, `nr = 128`.
#' @return An object of class `"fmreg"`: `angle` (degrees, in \eqn{(-180,
#'   180]}{(-180, 180]}), `scale`, `shift` (rows, columns: \eqn{\hat
#'   t}{t}), `qual` (\eqn{q}{q}), `lpeak` (of the log-polar correlation), `res`
#'   (the angle step and the scale factor step), `aligned` (`b` warped back,
#'   on the padded grid), `a` and `b` (padded).
#' @references
#'   Reddy, B. S. and Chatterji, B. N. (1996). An FFT-based technique for
#'   translation, rotation, and scale-invariant image registration. *IEEE
#'   Transactions on Image Processing*, 5(8), 1266-1271.
#'   \doi{10.1109/83.506761}
#' @seealso [phcorr()], [shprep()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' f <- function(x, y) {
#'   sin(x / 2.3) * cos(y / 3.1) + ((x %/% 6 + y %/% 9) %% 2)
#' }
#' a <- outer(0:63, 0:63, function(r, c) f(c, r))
#' t <- 20 * pi / 180
#' b <- outer(0:63, 0:63, function(r, c) {
#'   x <- c - 32
#'   y <- r - 32
#'   f((cos(t) * x + sin(t) * y) / 1.1 + 32, (-sin(t) * x + cos(t) * y) / 1.1 +
#'     32)
#' })
#' g <- fmreg(a, b)
#' g
#' plot(g)
#' @export
fmreg <- function(a, b, na = 256, nr = 128) {
  fn <- "fmreg"
  a <- .shmat(a, "a", fn)
  b <- .shmat(b, "b", fn)
  if (!identical(dim(a), dim(b))) {
    .ckstop(fn, "`a` and `b` must have the same size")
  }
  ck <- function(v, w) {
    v <- .cknum(v, w, fn, whole = TRUE, min = 4, max = 2^14)
    if (bitwAnd(v, v - 1) != 0) .ckstop(fn, "`%s` must be a power of 2", w)
    as.integer(v)
  }
  na <- ck(na, "na")
  nr <- ck(nr, "nr")
  n <- max(8, 2^ceiling(log2(max(dim(a)))))
  if (n > 4096) .ckstop(fn, "the images are too large (side above 4096)")
  pad <- function(m) {
    o <- matrix(mean(m), n, n)
    o[seq_len(nrow(m)), seq_len(ncol(m))] <- m
    o
  }
  a <- pad(a)
  b <- pad(b)
  r <- .Call(C_clab_r_fmreg, a, b, na, nr)
  e <- r$est
  structure(list(angle = e[1], scale = e[2],
                 shift = c(row = e[3], col = e[4]),
                 qual = e[5], lpeak = e[6],
                 res = c(angle = 180 / na, scale = (n / 2 - 1)^(1 / nr)),
                 aligned = r$bw, a = a, b = b), class = "fmreg")
}

#' @rdname fmreg
#' @param x An `"fmreg"` object.
#' @inheritParams print.cclab
#' @export
print.fmreg <- function(x, ...) {
  cat(sprintf("Fourier-Mellin: rotation %.2f degrees, scale %.4f, then shift",
              x$angle, x$scale), sprintf("%g rows, %g columns\n", x$shift[1],
                                          x$shift[2]))
  cat(sprintf(paste0("quality %.3f (log-polar peak %.3f); resolution %.2f ",
                     "degrees, scale factor %.4f per step\n"), x$qual, x$lpeak,
              x$res[1], x$res[2]))
  invisible(x)
}

#' @rdname fmreg
#' @export
plot.fmreg <- function(x, ...) {
  .pck(x, "fmreg", "a")
  op <- graphics::par(mfrow = c(1, 3), mar = c(1, 1, 2, 1))
  on.exit(graphics::par(op), add = TRUE)
  .shimg(x$a, main = "a", ...)
  .shimg(x$b, main = "b", ...)
  .shimg(x$aligned, main = "b rotated and scaled back", ...)
  invisible(x)
}
