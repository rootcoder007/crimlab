#' Framed power spectra (spectrogram) of a recording
#'
#' Cuts a signal into overlapping frames, multiplies each by a Hamming
#' window and computes its power spectrum by a fast Fourier transform:
#' steps 1 and 2 of the extraction of mel-frequency cepstral coefficients
#' in Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2021,
#' sec. 20.2.1, figure 20.1). The plot method draws the spectrogram.
#'
#' @section Setting and notation:
#' A signal \eqn{x_0, \dots, x_{n-1}}{x_0, ..., x_(n-1)} sampled at
#' \eqn{f_s}{fs} Hz. Optional pre-emphasis with coefficient \eqn{a}{a}
#' (`pre`): \eqn{y_0 = x_0}{y_0 = x_0}, \eqn{y_t = x_t - a x_{t-1}}{y_t =
#' x_t - a x_(t-1)}. Frame length \eqn{L}{L} = `round(wlen * rate)`
#' samples, advance \eqn{H}{H} = `round(step * rate)`, number of frames
#' \eqn{F = 1 + \lfloor (n - L)/H \rfloor}{F = 1 + floor((n - L) / H)};
#' samples after the last whole frame are not used. The Hamming window
#' (Harris 1978)
#' \deqn{w_i = 0.54 - 0.46 \cos\left(\frac{2\pi i}{L - 1}\right), \quad i
#' = 0, \dots, L - 1.}{w_i = 0.54 - 0.46 cos(2 pi i / (L - 1)), i = 0, ...,
#' L - 1.}
#' Frame \eqn{f}{f} padded with zeros to \eqn{K}{K} = `nfft` points (a
#' power of 2 at least \eqn{L}{L}) has the discrete Fourier transform and
#' power spectrum
#' \deqn{X_{fk} = \sum_{i=0}^{L-1} w_i y_{fH+i} e^{-2\pi \mathrm{i}
#' k i/K}, \quad P_{fk} = |X_{fk}|^2, \quad k = 0, \dots, K/2,}{X_fk = sum_i
#' w_i y_(fH+i) exp(-2 pi i k i / K), P_fk = |X_fk|^2, k = 0, ..., K/2,}
#' at frequencies \eqn{k f_s / K}{k fs / K} Hz. No scaling by
#' \eqn{K}{K} or by the window energy: \eqn{P}{P} is what R's
#' `Mod(fft(c(w * y, zeros)))^2` gives, rows of frames, columns of
#' frequencies. Phase is discarded, as in the chapter.
#'
#' @section Algorithm:
#' An in-place radix-2 decimation-in-time FFT of its own (twiddle factors
#' from the cosine and sine of each angle), \eqn{O(F K \log K)}{O(F K log
#' K)}; it agrees with R's `fft()` to rounding. Times reported are frame
#' centres, \eqn{(fH + (L-1)/2)/f_s}{(f H + (L - 1) / 2) / fs} seconds.
#'
#' @section Assumptions and limits:
#' The spectrum of a frame describes the frame only; speech is treated as
#' stationary within about 20 ms, the usual premise of short-time
#' analysis. The chapter does not use pre-emphasis; `pre = 0.97` is the
#' common choice of speech toolkits and is offered, not the default. The
#' spectrogram is a description of the recording: it is not evidence of
#' who is speaking by itself.
#'
#' @param x The signal: a numeric vector, or a [wavrd()] result (its
#'   rate is then used).
#' @param rate Sampling rate in Hz (ignored for a [wavrd()] result).
#' @param wlen Frame length in seconds (0.02 in the chapter).
#' @param step Frame advance in seconds (0.01: 50% overlap).
#' @param pre Pre-emphasis coefficient \eqn{a}{a}, from 0 to below 1.
#' @param nfft `NULL` for the smallest power of 2 at least the frame
#'   length, or a power of 2 at least that.
#' @return An object of class `"spgrm"`: `P` (frames by `nfft / 2 + 1`
#'   power values), `freq` (Hz), `time` (s, frame centres), `win` (the
#'   window), `rate`, `len` (\eqn{L}{L}), `hop` (\eqn{H}{H}), `nfft`,
#'   `pre`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2021). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.2.1.
#'
#'   Harris, F. J. (1978). On the use of windows for harmonic analysis
#'   with the discrete Fourier transform. *Proceedings of the IEEE*,
#'   66(1), 51-83. \doi{10.1109/PROC.1978.10837}
#' @seealso [mfccx()], [wavrd()], [vadrm()]
#' @examples
#' t <- (0:7999) / 8000
#' x <- sin(2 * pi * 500 * t) + 0.5 * sin(2 * pi * 1500 * t)
#' s <- spgrm(x, 8000)
#' s
#' plot(s)
#' @export
spgrm <- function(x, rate = NULL, wlen = 0.02, step = 0.01, pre = 0,
                  nfft = NULL) {
  fn <- "spgrm"
  if (inherits(x, "wavrd")) {
    rate <- x$rate
    x <- x$x
  }
  x <- .cknum(x, "x", fn, scalar = FALSE)
  if (anyNA(x) || !all(is.finite(x))) {
    .ckstop(fn, "`x` must hold finite numbers")
  }
  rate <- .cknum(rate, "rate", fn, positive = TRUE)
  wlen <- .cknum(wlen, "wlen", fn, positive = TRUE)
  step <- .cknum(step, "step", fn, positive = TRUE)
  pre <- .cknum(pre, "pre", fn, min = 0, max = 1)
  if (pre >= 1) .ckstop(fn, "`pre` must be below 1")
  L <- as.integer(round(wlen * rate))
  H <- as.integer(round(step * rate))
  if (L < 2L) .ckstop(fn, "`wlen` must span at least 2 samples")
  if (H < 1L) .ckstop(fn, "`step` must span at least 1 sample")
  if (length(x) < L) {
    .ckstop(fn, "`x` (%d samples) is shorter than one frame (%d)",
            length(x), L)
  }
  if (is.null(nfft)) {
    nfft <- 2L^ceiling(log2(L))
  } else {
    nfft <- .cknum(nfft, "nfft", fn, whole = TRUE, min = L)
    if (nfft > 2^30 || bitwAnd(nfft, nfft - 1L) != 0L) {
      .ckstop(fn, "`nfft` must be a power of 2 at least the frame (%d)", L)
    }
  }
  r <- .Call(C_clab_r_spgrm, as.double(x), L, H, as.integer(nfft), pre)
  nf <- nrow(r$P)
  structure(list(P = r$P, freq = (0:(nfft %/% 2)) * rate / nfft,
                 time = ((0:(nf - 1)) * H + (L - 1) / 2) / rate,
                 win = r$win, rate = rate, len = L, hop = H,
                 nfft = as.integer(nfft), pre = pre), class = "spgrm")
}

#' @rdname spgrm
#' @param ... Ignored (print) or passed to [graphics::image()] (plot).
#' @export
print.spgrm <- function(x, ...) {
  cat(sprintf(paste0(
    "Spectrogram: %d frames of %d samples (%g ms), advance %d, ",
    "FFT of %d points\n"), nrow(x$P), x$len, 1000 * x$len / x$rate, x$hop,
    x$nfft))
  cat(sprintf("%d frequencies from 0 to %g Hz; pre-emphasis %g\n",
              ncol(x$P), x$rate / 2, x$pre))
  invisible(x)
}

#' @rdname spgrm
#' @param db Floor of the plot in decibels below the largest power.
#' @export
plot.spgrm <- function(x, db = 80, ...) {
  .pck(x, "spgrm", "P")
  z <- 10 * log10(pmax(x$P, max(x$P) * 10^(-db / 10)))
  graphics::image(x$time, x$freq, z, xlab = "time (s)",
                  ylab = "frequency (Hz)",
                  col = grDevices::gray.colors(64, 1, 0), ...)
  invisible(x)
}
