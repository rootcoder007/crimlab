#' Read a PCM WAV recording
#'
#' Reads an uncompressed RIFF/WAVE file (integer PCM of 8, 16, 24 or 32
#' bits, or IEEE floats of 32 or 64 bits, any number of channels) into one
#' mono signal, the input of the feature extraction of automatic forensic
#' voice comparison (Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
#' Lozano-Diez 2020, sec. 20.2). The file is read on this machine only;
#' nothing is sent anywhere. No other audio format is decoded.
#'
#' @section Setting and notation:
#' A file of \eqn{C}{C} channels and \eqn{N}{N} frames holds integer codes
#' \eqn{v_{tc}}{v_tc}, \eqn{t = 1, \dots, N}{t = 1, ..., N}, \eqn{c = 1,
#' \dots, C}{c = 1, ..., C}, of \eqn{b}{b} bits (or floats). Each code is
#' scaled to \eqn{[-1, 1)}{[-1, 1)}:
#' \deqn{u_{tc} = \begin{cases} (v_{tc} - 128)/128 & b = 8
#' \text{ (unsigned)} \\ v_{tc}/2^{b-1} & b = 16, 24, 32 \text{ (signed)}
#' \\ v_{tc} & \text{floats,} \end{cases}}{u_tc = (v_tc - 128) / 128 for 8
#' bits (unsigned), v_tc / 2^(b - 1) for 16, 24, 32 bits (signed), v_tc for
#' floats,}
#' and the mono signal is the channel mean
#' \deqn{x_t = \frac{1}{C} \sum_{c=1}^{C} u_{tc}.}{x_t = (1 / C) sum_c
#' u_tc.}
#'
#' @section Algorithm:
#' The RIFF chunks are walked from byte 12 (each chunk padded to an even
#' length); the `fmt ` chunk gives the encoding, channels, rate and bits
#' (for WAVE_FORMAT_EXTENSIBLE the encoding is read from the sub-format);
#' the first `data` chunk holds the frames, little-endian, channels
#' interleaved. A partial last frame is dropped; a block alignment that
#' disagrees with bits times channels is recomputed from them. Chunks after
#' `data` are not read. Cost \eqn{O(NC)}{O(NC)}.
#'
#' @section Assumptions and limits:
#' Averaging the channels is right for a recording of one talker made with
#' several microphones; when channels carry different talkers (a telephone
#' call recorded on two channels), split them before this function (read
#' the file in other software) or the talkers are mixed. No resampling, no
#' level normalisation, no removal of a direct-current offset: the values
#' are those of the file. Refused, each in words: a file that is not
#' RIFF/WAVE, compressed encodings (A-law, mu-law, ADPCM, MP3 inside WAV:
#' convert to PCM WAV first), other bit depths, a missing `fmt ` or
#' `data` chunk, a truncated file.
#'
#' @param file Path of the WAV file on this machine.
#' @return An object of class `"wavrd"`: a list with `x` (the mono signal,
#'   \eqn{N}{N} values), `rate` (sampling rate, Hz), `chan` (channels in
#'   the file), `bits` and `enc` (`"pcm"` or `"float"`).
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.2. \doi{10.1201/9780367527709-20}
#' @seealso [spgrm()], [mfccx()], [vadrm()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # a synthetic 16-bit mono file: 0.1 s of a 440 Hz tone
#' f <- tempfile(fileext = ".wav")
#' s <- round(0.5 * 32767 * sin(2 * pi * 440 * (0:799) / 8000))
#' con <- file(f, "wb")
#' writeBin(charToRaw("RIFF"), con)
#' writeBin(36L + 2L * length(s), con, size = 4, endian = "little")
#' writeBin(charToRaw("WAVEfmt "), con)
#' writeBin(16L, con, size = 4, endian = "little")
#' writeBin(c(1L, 1L), con, size = 2, endian = "little")
#' writeBin(c(8000L, 16000L), con, size = 4, endian = "little")
#' writeBin(c(2L, 16L), con, size = 2, endian = "little")
#' writeBin(charToRaw("data"), con)
#' writeBin(2L * length(s), con, size = 4, endian = "little")
#' writeBin(as.integer(s), con, size = 2, endian = "little")
#' close(con)
#' w <- wavrd(f)
#' w
#' unlink(f)
#' @export
wavrd <- function(file) {
  fn <- "wavrd"
  if (!is.character(file) || length(file) != 1L || is.na(file)) {
    .ckstop(fn, "`file` must be one path")
  }
  .ckpath(file, fn)
  if (!file.exists(file) || dir.exists(file)) {
    .ckstop(fn, "`file` (%s) does not exist", file)
  }
  n <- file.size(file)
  b <- readBin(file, "raw", n)
  r <- .Call(C_clab_r_wavrd, b)
  structure(r, class = "wavrd")
}

#' @rdname wavrd
#' @param x A `"wavrd"` object.
#' @inheritParams print.cepnm
#' @export
print.wavrd <- function(x, ...) {
  n <- length(x$x)
  cat(sprintf(
    "WAV recording: %d samples at %g Hz (%.3f s), %d channel%s averaged,\n",
    n, x$rate, n / x$rate, as.integer(x$chan), if (x$chan > 1) "s" else ""
  ))
  cat(sprintf("%d-bit %s; range of the signal %s\n", as.integer(x$bits),
              x$enc, paste(format(range(x$x), digits = 4), collapse = " to ")))
  invisible(x)
}

#' @rdname wavrd
#' @export
plot.wavrd <- function(x, ...) {
  .pck(x, "wavrd", "x")
  t <- (seq_along(x$x) - 1) / x$rate
  graphics::plot(t, x$x, type = "l", xlab = "time (s)", ylab = "amplitude",
                 ...)
  invisible(x)
}
