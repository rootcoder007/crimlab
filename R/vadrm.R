#' Voice activity detection by RMS amplitude
#'
#' Marks the frames of a recording whose root-mean-square (RMS) amplitude
#' is within `thr` decibels of the loudest frame: the simple voice-activity
#' detector of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
#' Lozano-Diez (2020, sec. 20.2.3), which "simply finds louder parts of
#' the recording". The frames are those of [spgrm()] and [mfccx()] with
#' the same `wlen` and `step`, so `m$c[v$keep, ]` keeps the coefficients of
#' the active frames. The plot method draws the level track and the threshold.
#'
#' @section Setting and notation:
#' Frames of \eqn{L}{L} samples advanced by \eqn{H}{H} as in [spgrm()]
#' (no window, no pre-emphasis). For frame \eqn{t}{t}
#' \deqn{r_t = \Big(\frac{1}{L} \sum_{i=0}^{L-1} x_{tH+i}^2\Big)^{1/2},
#' \quad D_t = 20 \log_{10} \frac{r_t}{\max_s r_s}, \quad a_t = 1\{D_t \ge
#' \theta\},}{r_t = sqrt((1 / L) sum_i x_(tH+i)^2), D_t = 20 log10(r_t /
#' max_s r_s), a_t = 1(D_t >= theta),}
#' \eqn{\theta \le 0}{theta <= 0} = `thr` (dB); a frame of zeros has
#' \eqn{D_t = -\infty}{D_t = -Inf}.
#'
#' @section Algorithm:
#' One pass for \eqn{r_t}{r_t} and its maximum, one for \eqn{D_t}{D_t}:
#' \eqn{O(n L / H)}{O(n L / H)}. No smoothing of the decisions and no
#' hangover.
#'
#' @section Assumptions and limits:
#' Loudness is not speech: background noise, music, other talkers and
#' transients louder than `thr` below the peak are kept, and quiet speech
#' is dropped. The chapter warns that such detectors may perform poorly
#' with the background noise common in forensic recordings (Mandasari,
#' McLaren and van Leeuwen 2012); check the marked frames by listening and
#' correct them by hand. Separating the speaker of interest from other
#' speakers (diarization) is not done.
#'
#' @param x A numeric signal or a [wavrd()] result. For `print()` and
#'   `plot()`, a `vadrm` result.
#' @param rate Sampling rate (Hz) of a numeric signal; `NULL` (default)
#'   when `x` is a [wavrd()] result, which carries its rate.
#' @inheritParams mfccx
#' @param thr Threshold \eqn{\theta}{theta} in dB below the loudest frame
#'   (at most 0). Default -30.
#' @param wlen,step Frame length and advance in seconds, as [spgrm()].
#' @return An object of class `"vadrm"`: `db` (\eqn{D_t}{D_t}), `keep`
#'   (logical \eqn{a_t}{a_t}), `time` (frame centres, s), `thr`, `rate`,
#'   `len`, `hop`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.2.3. \doi{10.1201/9780367527709-20}
#'
#'   Mandasari, M. I., McLaren, M. and van Leeuwen, D. A. (2012). The
#'   effect of noise on modern automatic speaker recognition systems. In
#'   *Proceedings of the 2012 IEEE International Conference on Acoustics,
#'   Speech and Signal Processing (ICASSP)*, 4249-4252.
#'   \doi{10.1109/ICASSP.2012.6288857}
#' @seealso [spgrm()], [mfccx()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' t <- (0:15999) / 8000
#' x <- sin(2 * pi * 200 * t) * (t > 0.5 & t < 1.5) + 0.001 * sin(t)
#' v <- vadrm(x, 8000)
#' v
#' plot(v)
#' @export
vadrm <- function(x, rate = NULL, thr = -30, wlen = 0.02, step = 0.01) {
  fn <- "vadrm"
  if (inherits(x, "wavrd")) {
    rate <- x$rate
    x <- x$x
  }
  x <- .cknum(x, "x", fn, scalar = FALSE)
  rate <- .cknum(rate, "rate", fn, positive = TRUE)
  thr <- .cknum(thr, "thr", fn, max = 0)
  wlen <- .cknum(wlen, "wlen", fn, positive = TRUE)
  step <- .cknum(step, "step", fn, positive = TRUE)
  L <- as.integer(round(wlen * rate))
  H <- as.integer(round(step * rate))
  if (L < 1L || H < 1L) .ckstop(fn, "`wlen` and `step` must span a sample")
  if (length(x) < L) {
    .ckstop(fn, "`x` (%d samples) is shorter than one frame (%d)",
            length(x), L)
  }
  r <- .Call(C_clab_r_vadrm, as.double(x), L, H, thr)
  nf <- length(r$db)
  structure(list(db = r$db, keep = r$keep,
                 time = ((0:(nf - 1)) * H + (L - 1) / 2) / rate, thr = thr,
                 rate = rate, len = L, hop = H), class = "vadrm")
}

#' @rdname vadrm
#' @param ... Ignored by `print()`; passed to [graphics::plot()] by
#'   `plot()`.
#' @export
print.vadrm <- function(x, ...) {
  cat(sprintf("RMS voice activity: %d of %d frames kept (%.1f%%), %g dB\n",
              sum(x$keep), length(x$keep), 100 * mean(x$keep), x$thr))
  invisible(x)
}

#' @rdname vadrm
#' @export
plot.vadrm <- function(x, ...) {
  .pck(x, "vadrm", "db")
  y <- pmax(x$db, min(x$db[is.finite(x$db)], x$thr) - 10)
  graphics::plot(x$time, y, type = "s", xlab = "time (s)",
                 ylab = "level (dB below the loudest frame)", ...)
  graphics::abline(h = x$thr, lty = 2)
  graphics::points(x$time[x$keep], y[x$keep], pch = 20, cex = 0.4)
  invisible(x)
}
