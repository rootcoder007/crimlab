# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Multiple changes in mean by PELT
#'
#' The exact penalised least-squares segmentation of a series into
#' stretches of constant mean (crime counts before and after a policy,
#' a patrol change, a recording change), found by the pruned exact
#' linear time (PELT) search of Killick, Fearnhead and Eckley (2012).
#'
#' @section Setting and notation:
#' Values \eqn{y_1, \dots, y_n}{y_1..y_n} in time order; a segmentation
#' \eqn{0 = \tau_0 < \tau_1 < \dots < \tau_m < \tau_{m+1} = n}{0 = tau_0 <
#' tau_1 < ... < tau_(m+1) = n} into \eqn{m + 1} segments; noise variance
#' \eqn{\sigma^2}{s2}; penalty \eqn{\beta}{pen} per change.
#'
#' @section Estimator:
#' \deqn{\min_{m, \tau} \sum_{i=0}^{m} \frac{1}{\sigma^2}
#'   \sum_{t=\tau_i+1}^{\tau_{i+1}} (y_t - \bar y_{(\tau_i,
#'   \tau_{i+1}]})^2 + m\beta,}{min over m, tau of sum_i sum_(t in
#'   segment i) (y_t - mean of segment i)^2 / s2 + m pen,}
#' twice the negative normal log-likelihood of a piecewise-constant mean
#' with known variance plus the penalty. The default
#' \eqn{\beta = 2\log n}{pen = 2 log(n)} is the BIC charge for the two
#' parameters a change adds (its place and the new mean); the default
#' \eqn{\sigma^2}{s2} is the robust estimate \eqn{(\mathrm{MAD}(\Delta
#' y)/\sqrt 2)^2}{(mad(diff(y)) / sqrt(2))^2}, which a change in mean
#' hardly moves.
#'
#' @section Algorithm:
#' Optimal partitioning \eqn{F(t) = \min_{s < t} [F(s) + C(y_{s+1:t}) +
#' \beta]}{F(t) = min over s < t of F(s) + C(y_(s+1..t)) + pen},
#' \eqn{F(0) = -\beta}{F(0) = -pen}, with segment costs from cumulative
#' sums of the centred series, and the PELT pruning: \eqn{s} is dropped
#' for good once \eqn{F(s) + C(y_{s+1:t}) > F(t)}{F(s) + C(y_(s+1..t)) >
#' F(t)} (valid because adding a change never raises this cost). Exact;
#' \eqn{O(n)} expected when changes are spread through the series,
#' \eqn{O(n^2)} at worst. Segments are at least `minseg` long.
#'
#' @section Assumptions:
#' Independent errors of constant variance around the segment means.
#' Autocorrelated or overdispersed counts produce too many changes:
#' raise `pen` or give `s2` from a model of the noise. The penalty sets
#' the number of changes; no test or interval for the change places is given.
#'
#' @section Relation to other software:
#' With `s2 = 1` and `pen = p`, the changes are those of
#' `changepoint::cpt.mean(y, method = "PELT", penalty = "Manual",
#' pen.value = p)`.
#'
#' @param y The series in time order: finite numbers, at least two.
#' @param pen The penalty per change: one number from 0. `NULL` (the
#'   default) is `2 * log(length(y))`.
#' @param s2 The noise variance: one number above 0. `NULL` (the default)
#'   takes the robust estimate above, or the variance of `y` when that is
#'   0, or 1 when both are 0.
#' @param minseg The shortest segment: one whole number from 1. Default `1`.
#' @return A list of class `cpelt`: `cpts` the last period of every
#'   segment but the final one; `seg`, a data frame (`start`, `end`, `n`,
#'   `mean`); `cost` the penalised cost; `pen`, `s2`, `minseg`; `y`.
#' @references
#' Killick, R., Fearnhead, P. and Eckley, I. A. (2012). Optimal detection
#' of changepoints with a linear computational cost. *Journal of the
#' American Statistical Association* 107(500), 1590-1598.
#' \doi{10.1080/01621459.2012.737745}
#'
#' Jackson, B., Scargle, J. D. et al. (2005). An algorithm for optimal
#' partitioning of
#' data on an interval. *IEEE Signal Processing Letters* 12(2), 105-108.
#' \doi{10.1109/lsp.2001.838216}
#' @seealso [stpcp()] for a single change.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- c(rnorm(40, 10), rnorm(30, 14), rnorm(30, 11))
#' p <- cpelt(y)
#' p
#' plot(p)
#' @export
cpelt <- function(y, pen = NULL, s2 = NULL, minseg = 1) {
  fn <- "cpelt"
  y <- .cknum(y, "y", fn, scalar = FALSE)
  n <- length(y)
  if (n < 2L) .ckstop(fn, "`y` must have at least two values")
  pen <- if (is.null(pen)) 2 * log(n) else .cknum(pen, "pen", fn, min = 0)
  s2 <- .pelts2(y, s2, fn)
  minseg <- .cknum(minseg, "minseg", fn, min = 1, max = n, whole = TRUE)
  yc <- y - mean(y)
  s1 <- c(0, cumsum(yc))
  sq <- c(0, cumsum(yc^2))
  cst <- function(s, t) {
    (sq[t + 1] - sq[s + 1] - (s1[t + 1] - s1[s + 1])^2 / (t - s)) / s2
  }
  f <- c(-pen, rep(Inf, n))
  last <- integer(n + 1)
  r <- 0L
  for (t in seq_len(n)) {
    ok <- r[t - r >= minseg]
    if (!length(ok)) next
    v <- f[ok + 1] + cst(ok, t) + pen
    i <- which.min(v)
    f[t + 1] <- v[i]
    last[t + 1] <- ok[i]
    # note: candidates still too close to t stay; the rest are pruned
    keep <- (t - r < minseg) | (c(f[r + 1] + cst(r, t)) <= f[t + 1])
    r <- c(r[keep], if (t <= n - minseg) t)
  }
  cp <- integer(0)
  .pelt2(y, pen, s2, minseg, n, f, last, i, cp)
}

#' @export
print.cpelt <- function(x, ...) {
  cat("cpelt: ", length(x$cpts), " change", if (length(x$cpts) != 1) "s",
      " in mean (pen = ", format(x$pen, digits = 4), ", s2 = ",
      format(x$s2, digits = 4), ")\n", sep = "")
  print(format(x$seg, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname cpelt
#' @param x A `cpelt` result.
#' @param ... Graphical parameters passed to `plot()`.
#' @param main The title (default a description).
#' @param col Two colours: the series and the segment means.
#' @param pal A palette name for the colours.
#' @details `plot()` draws the series with the mean of each segment as a
#'   horizontal line and the changes as dotted vertical lines (the usual
#'   change-point display); it returns the segments.
#' @export
plot.cpelt <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "cpelt", "seg")
  fn <- "cpelt"
  s <- x[["seg"]]
  cl <- .pcols(2L, col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(seq_along(x$y), x$y, type = "l", col = cl[1],
                 xlab = "Time", ylab = "Value", ...)
  graphics::segments(s$start - 0.5, s$mean, s$end + 0.5, s$mean,
                     col = cl[2], lwd = 3)
  if (length(x$cpts)) graphics::abline(v = x$cpts + 0.5, lty = 3)
  graphics::title(main = .pmain(main, "Changes in mean (PELT)", fn),
                  font.main = 2, cex.main = 1.05)
  invisible(s)
}

#' The noise variance: given, or from the differences of y (MAD), else the
#' variance of y, else 1.
#' @noRd
.pelts2 <- function(y, s2, fn) {
  if (!is.null(s2)) return(.cknum(s2, "s2", fn, positive = TRUE))
  s2 <- (stats::mad(diff(y)) / sqrt(2))^2
  if (is.na(s2) || s2 <= 0) s2 <- stats::var(y)
  if (is.na(s2) || s2 <= 0) s2 <- 1
  s2
}

#' cpelt() from here on, split off to keep it short.
#' @noRd
.pelt2 <- function(y, pen, s2, minseg, n, f, last, i, cp) {
  t <- n
  while (t > 0) {
    s <- last[t + 1]
    if (s > 0) cp <- c(s, cp)
    t <- s
  }
  st <- c(1L, cp + 1L)
  en <- c(cp, n)
  mn <- vapply(seq_along(st), function(i) mean(y[st[i]:en[i]]), 0)
  structure(list(cpts = cp, seg = data.frame(start = st, end = en,
                                             n = en - st + 1L, mean = mn),
                 cost = f[n + 1], pen = pen, s2 = s2, minseg = minseg,
                 y = y),
            class = "cpelt")
}
