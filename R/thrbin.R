#' Binarisation by minimum cross entropy or Otsu thresholds
#'
#' Sets every pixel of a grey image to white (pattern) or black
#' (background) by one global threshold, chosen by the minimum cross
#' entropy criterion of Li and Lee (1993) as in the ElementAccidentalSensor
#' of Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1),
#' or by Otsu's (1979) between-class variance. The plot shows the binary
#' image and the criterion against the threshold.
#'
#' @section Setting and notation:
#' Grey values \eqn{I \in [0, 1]}{I in [0, 1]} are put on the levels
#' \eqn{i = \lfloor 255 I \rfloor + 1 \in \{1, \dots, 256\}}{i = floor(255
#' I) + 1 in 1..256} with counts \eqn{h_i}{h_i}. For a threshold \eqn{t
#' \in \{2, \dots, 256\}}{t in 2..256} the classes are \eqn{i < t}{i < t}
#' (background) and \eqn{i \ge t}{i >= t} (pattern), with sizes
#' \eqn{n_1, n_2}{n_1, n_2}, shares \eqn{\omega_k = n_k/N}{w_k = n_k / N}
#' and mean levels \eqn{\mu_1(t), \mu_2(t)}{mu_1(t), mu_2(t)}. Minimum
#' cross entropy (the cross entropy between the image and its two-level
#' version, its constant term dropped; levels start at 1 so the
#' logarithms exist):
#' \deqn{\eta(t) = -\sum_{i<t} i h_i \log\mu_1(t) - \sum_{i \ge t} i h_i
#' \log\mu_2(t), \qquad t^* = \arg\min_t \eta(t);}{eta(t) = -sum_(i<t) i
#' h_i log mu_1(t) - sum_(i>=t) i h_i log mu_2(t), t* = argmin eta(t);}
#' Otsu: \eqn{t^* = \arg\max_t \omega_1\omega_2(\mu_1 - \mu_2)^2}{t* =
#' argmax w_1 w_2 (mu_1 - mu_2)^2}. Only thresholds with both classes
#' non-empty; the smallest on ties. A pixel is white when its level is at
#' least \eqn{t^*}{t*}, that is when \eqn{I \ge (t^* - 1)/255}{I >= (t* -
#' 1) / 255} (`thr`).
#'
#' @section Algorithm:
#' The 256-bin histogram and its cumulative sums, every threshold in turn:
#' \eqn{O(N + 256)}{O(N + 256)}. Exhaustive search, not the iterative
#' scheme of later papers, so the global optimum on the levels is found.
#'
#' @section Assumptions and limits:
#' One threshold for the whole image assumes the pattern and background
#' have separable grey levels after preprocessing ([shprep()]); uneven
#' lighting left in the image becomes false pattern or false background,
#' and so false candidate accidentals. Quantisation to 256 levels is
#' applied to 16-bit images too.
#'
#' @param x A grey image: a numeric matrix in \eqn{[0, 1]}{[0, 1]}, or a
#'   [pnmrd()] or [shprep()] result. For `print()` and `plot()`, a
#'   `thrbin` result.
#' @param mthd `"li"` (minimum cross entropy, the chapter's choice) or
#'   `"otsu"` (default `"li"`).
#' @return An object of class `"thrbin"`: `img` (logical matrix, `TRUE`
#'   white), `thr`, `crit` (the criterion for \eqn{t = 2, \dots, 256}{t =
#'   2, ..., 256}, `NaN` where a class is empty), `mthd`.
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section
#'   17.7.1. \doi{10.1201/9780367527709-17}
#'
#'   Li, C. H. and Lee, C. K. (1993). Minimum cross entropy thresholding.
#'   *Pattern Recognition*, 26(4), 617-625.
#'   \doi{10.1016/0031-3203(93)90115-D}
#'
#'   Otsu, N. (1979). A threshold selection method from gray-level
#'   histograms. *IEEE Transactions on Systems, Man, and Cybernetics*,
#'   9(1), 62-66. \doi{10.1109/TSMC.1979.4310076}
#' @seealso [shprep()], [cclab()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' m <- outer(1:40, 1:40, function(i, j) 0.2 + 0.6 * ((i %/% 5) %% 2))
#' m[] <- pmin(1, pmax(0, m + rnorm(1600, sd = 0.05)))
#' b <- thrbin(m)
#' b
#' plot(b)
#' @export
thrbin <- function(x, mthd = c("li", "otsu")) {
  fn <- "thrbin"
  mthd <- .ckmarg("mthd", fn)
  I <- .shmat(x, "x", fn)
  if (any(I < 0 | I > 1)) .ckstop(fn, "`x` must have values in [0, 1]")
  r <- .Call(C_clab_r_thrbin, I, as.integer(mthd == "otsu"))
  structure(c(r, list(mthd = mthd)), class = "thrbin")
}

#' @rdname thrbin
#' @inheritParams print.cclab
#' @export
print.thrbin <- function(x, ...) {
  cat(sprintf("Binary image %d x %d, %s threshold %.4f: %.1f%% white\n",
              ncol(x$img), nrow(x$img),
              c(li = "minimum cross entropy", otsu = "Otsu")[[x$mthd]],
              x$thr, 100 * mean(x$img)))
  invisible(x)
}

#' @rdname thrbin
#' @export
plot.thrbin <- function(x, ...) {
  .pck(x, "thrbin", "img")
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op), add = TRUE)
  .shimg(x$img + 0, col = c("black", "white"), ...)
  graphics::plot((1:255) / 255, x$crit, type = "l", xlab = "threshold",
                 ylab = if (x$mthd == "li") "cross entropy" else
                   "between-class variance")
  graphics::abline(v = x$thr, lty = 2)
  invisible(x)
}
