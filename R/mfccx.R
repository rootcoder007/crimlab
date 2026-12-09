#' Mel-frequency cepstral coefficients with deltas
#'
#' Computes mel-frequency cepstral coefficients (MFCCs) and their deltas
#' and double deltas from a recording or from its [spgrm()] spectra:
#' steps 3 to 6 of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
#' Lozano-Diez (2020, sec. 20.2.1-20.2.2, figure 20.1), following Davis
#' and Mermelstein (1980) for the coefficients and Furui (1986) for the
#' deltas. The plot method draws the coefficients as a heat map over time.
#'
#' @section Setting and notation:
#' \eqn{P_{tk}}{P_tk}, the power of frame \eqn{t = 1, \dots, T}{t = 1, ...,
#' T} at frequency \eqn{\varphi_k = k f_s/K}{phi_k = k fs / K}
#' ([spgrm()]). The mel scale \eqn{m(f) = 2595 \log_{10}(1 + f/700)}{m(f)
#' = 2595 log10(1 + f / 700)} (the usual formula; the chapter cites
#' Stevens, Volkmann and Newman 1937 for the scale). \eqn{J}{J} = `nfilt`
#' filters with edges \eqn{e_0 < \dots < e_{J+1}}{e_0 < ... < e_(J+1)}
#' equally spaced in mel from \eqn{f_{lo}}{flo} to \eqn{f_{hi}}{fhi}
#' (`band`), so each filter overlaps half of each neighbour:
#' \deqn{H_j(\varphi) = \begin{cases} \frac{\varphi - e_{j-1}}{e_j -
#' e_{j-1}} & e_{j-1} \le \varphi \le e_j \\ \frac{e_{j+1} - \varphi}{e_{j+1}
#' - e_j} & e_j < \varphi \le e_{j+1} \\ 0 & \text{otherwise.}
#' \end{cases}}{H_j(phi) = (phi - e_(j-1)) / (e_j - e_(j-1)) on [e_(j-1),
#' e_j], (e_(j+1) - phi) / (e_(j+1) - e_j) on (e_j, e_(j+1)], else 0.}
#' Log filter-bank energies and the orthonormal discrete cosine transform
#' (DCT-II), coefficient 0 (the mean level) dropped:
#' \deqn{\begin{aligned} E_{tj} &= \log \max\Big(\sum_k H_j(\varphi_k) P_{tk},
#'   10^{-300}\Big), \\ c_{tr} &= \sqrt{\frac{2}{J}} \sum_{j=1}^{J} E_{tj}
#'   \cos\Big(\frac{\pi r (j - 1/2)}{J}\Big), \\ r &= 1, \dots, R.
#'   \end{aligned}}{E_tj = log(max(sum_k H_j(phi_k) P_tk, 1e-300)), c_tr =
#'   sqrt(2
#'   / J)
#' sum_j E_tj cos(pi r (j - 1/2) / J), r = 1, ..., R.}
#' Deltas are the least-squares slopes over \eqn{\pm k}{+-k} frames, the
#' end frames repeated beyond the ends; double deltas the same applied to
#' the deltas:
#' \deqn{\Delta c_{tr} = \frac{\sum_{i=1}^{k} i\,(c_{t+i,r} - c_{t-i,r})}{2
#' \sum_{i=1}^{k} i^2}.}{d_tr = sum_i i (c_(t+i),r - c_(t-i),r) / (2 sum_i
#' i^2).}
#'
#' @section Algorithm:
#' Filter weights on the FFT bins (not rounded to bins), a weighted sum per
#' frame and filter, the DCT by direct summation: \eqn{O(T J (K + R))}{O(T
#' J (K + R))}. Natural logarithms. Energies below \eqn{10^{-300}}{1e-300}
#' (digital silence) are floored there, so such frames give large negative
#' values rather than \eqn{-\infty}{-Inf}; remove them first ([vadrm()]).
#' A filter that covers no FFT bin (a band too narrow for the frequency
#' resolution) has zero energy: a warning is given.
#'
#' @section Assumptions and limits:
#' MFCCs summarise the spectral envelope of each frame; they carry
#' information about the speaker, but also about the channel, the
#' language, the speaking style and the noise. The chapter notes there is
#' no principled reason for mel scaling in speaker recognition; it is the
#' common choice. Apply mismatch compensation ([cepnm()]) after this
#' function (deltas are computed on the raw coefficients, as the chapter
#' says) and model the vectors with [gmmubm()] or [ivtrn()]; a likelihood
#' ratio needs calibration ([scrlr()]) and validation ([cllr()],
#' [tipplt()]). Choices of other toolkits that differ: HTK's liftering,
#' its \eqn{c_0}{c0} or energy term, filters with unit area.
#'
#' @param x A numeric signal, a [wavrd()] result or a [spgrm()] result.
#' @param rate Sampling rate (Hz) of a numeric signal.
#' @param nfilt Number of mel filters \eqn{J}{J}: 26 by default, as in the
#'   chapter.
#' @param band `NULL` (0 to the Nyquist frequency) or two frequencies in
#'   Hz, e.g. `c(300, 3400)` for landline telephone speech.
#' @param ncep Number of coefficients \eqn{R}{R} kept, below `nfilt`.
#'   Default 14.
#' @param ord 0 (coefficients only), 1 (with deltas) or 2 (with deltas and
#'   double deltas, the default).
#' @param k Half-width of the delta regression window (2 or 3 in the
#'   chapter). Default 2.
#' @param ... Framing arguments of [spgrm()] (`wlen`, `step`, `pre`,
#'   `nfft`) for a signal; ignored for a [spgrm()] result.
#' @return An object of class `"mfccx"`: `c` (frames by \eqn{R(1 +
#'   ord)}{R (1 + ord)}, columns `c1`.., `d1`.., `dd1`..), `time` (s),
#'   `fb` (the filter weights, `nfilt` by bins), `lE` (the log energies,
#'   frames by `nfilt`), `freq` (bin frequencies), `band`, `ord`, `k`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Sections 20.2.1-20.2.2.
#'   \doi{10.1201/9780367527709-20}
#'
#'   Davis, S. and Mermelstein, P. (1980). Comparison of parametric
#'   representations for monosyllabic word recognition in continuously
#'   spoken sentences. *IEEE Transactions on Acoustics, Speech, and Signal
#'   Processing*, 28(4), 357-366. \doi{10.1109/TASSP.1980.1163420}
#'
#'   Furui, S. (1986). Speaker-independent isolated word recognition using
#'   dynamic features of speech spectrum. *IEEE Transactions on Acoustics,
#'   Speech, and Signal Processing*, 34(1), 52-59.
#'   \doi{10.1109/TASSP.1986.1164788}
#' @seealso [spgrm()], [cepnm()], [vadrm()], [gmmubm()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' t <- (0:7999) / 8000
#' x <- sin(2 * pi * 300 * t) * (1 + t) + 0.3 * sin(2 * pi * 1200 * t)
#' m <- mfccx(x, 8000, band = c(100, 3800))
#' m
#' plot(m)
#' @export
mfccx <- function(x, rate = NULL, nfilt = 26, band = NULL, ncep = 14,
                  ord = 2, k = 2, ...) {
  fn <- "mfccx"
  s <- if (inherits(x, "spgrm")) x else .clas("mfccx", spgrm(x, rate, ...))
  nfilt <- .cknum(nfilt, "nfilt", fn, whole = TRUE, min = 2)
  ncep <- .cknum(ncep, "ncep", fn, whole = TRUE, min = 1)
  if (ncep >= nfilt) .ckstop(fn, "`ncep` must be below `nfilt` (%d)", nfilt)
  ord <- .cknum(ord, "ord", fn, whole = TRUE, min = 0, max = 2)
  k <- .cknum(k, "k", fn, whole = TRUE, min = 1)
  ny <- s$rate / 2
  band <- if (is.null(band)) c(0, ny) else .cknum(band, "band", fn,
                                                  scalar = FALSE, min = 0)
  if (length(band) != 2L || band[1] >= band[2] || band[2] > ny) {
    .ckstop(fn, "`band` must be two increasing frequencies from 0 to %g Hz",
            ny)
  }
  r <- .Call(C_clab_r_mfccx, s$P, s$rate, as.integer(nfilt), as.double(band),
             as.integer(ncep), as.integer(k), as.integer(ord))
  if (any(rowSums(r$fb) == 0)) {
    warning("mfccx: some mel filters cover no FFT bin; widen `band`, ",
            "use fewer filters or a longer `nfft`.", call. = FALSE)
  }
  pf <- c("c", "d", "dd")[seq_len(ord + 1)]
  colnames(r$c) <- paste0(rep(pf, each = ncep), seq_len(ncep))
  structure(list(c = r$c, time = s$time, fb = r$fb, lE = r$lE,
                 freq = s$freq, band = band, ord = ord, k = k),
            class = "mfccx")
}

#' @rdname mfccx
#' @export
print.mfccx <- function(x, ...) {
  cat(sprintf("MFCCs: %d frames by %d values (%d coefficients%s)\n",
              nrow(x$c), ncol(x$c), ncol(x$c) %/% (x$ord + 1),
              c("", " + deltas", " + deltas + double deltas")[x$ord + 1]))
  cat(sprintf("%d mel filters from %g to %g Hz; delta window +-%d frames\n",
              nrow(x$fb), x$band[1], x$band[2], as.integer(x$k)))
  print(utils::head(round(x$c, 3), 3L))
  invisible(x)
}

#' @rdname mfccx
#' @export
plot.mfccx <- function(x, ...) {
  .pck(x, "mfccx", "c")
  nc <- ncol(x$c)
  graphics::image(x$time, seq_len(nc), x$c, xlab = "time (s)",
                  ylab = "coefficient", yaxt = "n", ...)
  graphics::axis(2, at = seq_len(nc), labels = colnames(x$c), las = 1,
                 cex.axis = 0.6)
  invisible(x)
}
