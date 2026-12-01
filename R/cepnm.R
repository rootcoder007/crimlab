#' Cepstral mean and variance normalisation and feature warping
#'
#' Mismatch compensation in the feature domain (Morrison, Enzinger, Ramos,
#' Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.3): cepstral mean
#' subtraction (CMS; Furui 1981), cepstral mean and variance normalisation
#' (CMVN; Viikki and Laurila 1998) and feature warping to a standard
#' normal distribution (Pelecanos and Sridharan 2001), globally or over a
#' sliding window, each dimension separately. The plot method compares
#' the distribution of one dimension before and after (as figure 20.3).
#'
#' @section Setting and notation:
#' Feature values \eqn{x_{tj}}{x_tj}, frames \eqn{t = 1, \dots, n}{t = 1,
#' ..., n}, dimensions \eqn{j}{j}. The window of frame \eqn{t}{t} is
#' \eqn{W_t = \{s : |s - t| \le h, 1 \le s \le n\}}{W_t = {s : |s - t| <=
#' h, 1 <= s <= n}} with \eqn{h = (w - 1)/2}{h = (w - 1) / 2} (`win` =
#' \eqn{w}{w}, odd; truncated at the ends) or all frames (`win = 0`),
#' \eqn{N_t = |W_t|}{N_t = |W_t|}, \eqn{\bar x_{tj}}{xbar_tj} and
#' \eqn{s^2_{tj} = N_t^{-1} \sum_{s \in W_t} (x_{sj} - \bar
#' x_{tj})^2}{s2_tj = (1 / N_t) sum_(s in W_t) (x_sj - xbar_tj)^2} its
#' mean and variance (divisor \eqn{N_t}{N_t}). Then
#' \deqn{\text{CMS: } x_{tj} - \bar x_{tj}, \qquad \text{CMVN: } \frac{x_{tj}
#' - \bar x_{tj}}{s_{tj}}, \qquad \text{warping: } \Phi^{-1}\Big(\frac{r_{tj}
#' - 1/2}{N_t}\Big),}{CMS: x_tj - xbar_tj; CMVN: (x_tj - xbar_tj) / s_tj;
#' warping: qnorm((r_tj - 1/2) / N_t),}
#' \eqn{r_{tj} = \#\{s \in W_t : x_{sj} < x_{tj}\} + (\#\{s \in W_t :
#' x_{sj} = x_{tj}\} + 1)/2}{r_tj = #{s in W_t: x_sj < x_tj} + (#{s in W_t:
#' x_sj = x_tj} + 1) / 2} the mid-rank of the value in its window: the
#' empirical distribution function mapped to the target normal one
#' (steps 1-5 of sec. 20.3.2).
#'
#' @section Algorithm:
#' Direct sums over each window, \eqn{O(n w d)}{O(n w d)}
#' (\eqn{O(n^2 d)}{O(n^2 d)} for global warping). The rank offset
#' \eqn{1/2}{1/2} keeps the probability inside \eqn{(0, 1)}{(0, 1)}; with
#' \eqn{N}{N} distinct values the warped values are the normal quantiles at
#' \eqn{(i - 1/2)/N}{(i - 1/2) / N}. Pelecanos and Sridharan state the
#' rank mapping in an equivalent form; their exact offset convention may
#' differ by this half rank.
#'
#' @section Assumptions and limits:
#' CMS assumes a channel that is linear and time invariant, additive in
#' the log spectral (cepstral) domain; it also removes the speaker's own
#' mean, and can lower performance when there is no channel mismatch
#' (sec. 20.3.1). Warping assumes the channel and noise change slowly
#' compared with the window (about 3 s). None of these removes
#' differences of speaking style, language or noise that vary quickly.
#' Compute deltas ([mfccx()]) before normalising, as the chapter says.
#'
#' @param x A numeric matrix of frames by dimensions, or an [mfccx()]
#'   result (its `c`). For `print()` and `plot()`, a `cepnm` result.
#' @param mthd `"cms"` (the default), `"cmvn"` or `"warp"`.
#' @param win `NULL` (the whole recording for CMS and CMVN, 301 frames for
#'   warping, as in the chapter), 0 (the whole recording) or an odd
#'   number of frames.
#' @return An object of class `"cepnm"`: `x` (the normalised matrix, the
#'   input's dimension names), `raw` (the input), `mthd`, `win`.
#' @references
#'   Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
#'   Lozano-Diez, A. (2020). Statistical models in forensic voice
#'   comparison. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 451-497. Chapman and
#'   Hall/CRC, Boca Raton. Section 20.3. \doi{10.1201/9780367527709-20}
#'
#'   Furui, S. (1981). Cepstral analysis technique for automatic speaker
#'   verification. *IEEE Transactions on Acoustics, Speech, and Signal
#'   Processing*, 29(2), 254-272. \doi{10.1109/TASSP.1981.1163530}
#'
#'   Viikki, O. and Laurila, K. (1998). Cepstral domain segmental feature
#'   vector normalization for noise robust speech recognition. *Speech
#'   Communication*, 25(1-3), 133-147. \doi{10.1016/S0167-6393(98)00033-8}
#'
#'   Pelecanos, J. and Sridharan, S. (2001). Feature warping for robust
#'   speaker verification. In *Proceedings of Odyssey 2001: The Speaker
#'   Recognition Workshop*, 213-218. International Speech Communication
#'   Association.
#' @seealso [mfccx()], [gmmubm()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(rnorm(500, 3, 2), rexp(500))
#' w <- cepnm(x, "warp", win = 101)
#' w
#' plot(w)
#' @export
cepnm <- function(x, mthd = c("cms", "cmvn", "warp"), win = NULL) {
  fn <- "cepnm"
  mthd <- .ckmarg("mthd", fn)
  if (inherits(x, "mfccx")) x <- x$c
  if (!is.matrix(x) || !is.numeric(x) || length(x) < 1L) {
    .ckstop(fn, "`x` must be a numeric matrix of frames by dimensions")
  }
  if (!all(is.finite(x))) .ckstop(fn, "`x` must hold finite numbers")
  if (is.null(win)) win <- if (mthd == "warp") 301 else 0
  win <- .cknum(win, "win", fn, whole = TRUE, min = 0)
  if (win > 0 && win %% 2 == 0) .ckstop(fn, "`win` must be odd (or 0)")
  if (win > .Machine$integer.max) .ckstop(fn, "`win` is too large")
  storage.mode(x) <- "double"
  m <- match(mthd, c("cms", "cmvn", "warp")) - 1L
  o <- .Call(C_clab_r_cepnm, x, m, as.integer(win))
  structure(list(x = o, raw = x, mthd = mthd, win = win), class = "cepnm")
}

#' @rdname cepnm
#' @param ... Ignored (print) or passed to [graphics::plot()] (plot).
#' @export
print.cepnm <- function(x, ...) {
  cat(sprintf("%s of %d frames by %d dimensions, %s\n",
              c(cms = "Cepstral mean subtraction", cmvn = "CMVN",
                warp = "Feature warping")[[x$mthd]], nrow(x$x), ncol(x$x),
              if (x$win == 0) "whole recording" else
                sprintf("window of %d frames", as.integer(x$win))))
  invisible(x)
}

#' @rdname cepnm
#' @param dim The dimension (column) to draw. Default `1`.
#' @export
plot.cepnm <- function(x, dim = 1, ...) {
  .pck(x, "cepnm", "x")
  dim <- .cknum(dim, "dim", "plot.cepnm", whole = TRUE, min = 1,
                max = ncol(x$x))
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op), add = TRUE)
  graphics::hist(x$raw[, dim], breaks = 30, main = "before",
                 xlab = "value", ...)
  graphics::hist(x$x[, dim], breaks = 30, main = paste("after", x$mthd),
                 xlab = "value", ...)
  invisible(x)
}
