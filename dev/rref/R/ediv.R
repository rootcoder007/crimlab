# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Multiple change points in distribution by energy statistics
#'
#' The e-divisive method of Matteson and James (2014): a nonparametric
#' hierarchical search for changes in the whole distribution of a series
#' (mean, spread or shape; one or several columns), each new change
#' kept only while a permutation test finds it significant.
#'
#' @section Setting and notation:
#' Observations \eqn{Z_1, \dots, Z_T}{Z_1..Z_T} in time order (numbers,
#' or rows of a matrix), \eqn{|\cdot|}{|*|} the Euclidean distance, an index
#' \eqn{\alpha \in (0, 2)}{alpha in (0, 2)}. For samples \eqn{X} of size
#' \eqn{n} and \eqn{Y} of size \eqn{m}
#' \deqn{\hat E(X, Y; \alpha) = \frac{2}{nm}\sum_{i,j}|X_i - Y_j|^\alpha -
#'   \binom{n}{2}^{-1}\sum_{i<k}|X_i - X_k|^\alpha - \binom{m}{2}^{-1}
#'   \sum_{j<k}|Y_j - Y_k|^\alpha,}{E(X, Y) = 2/(n m) sum |X_i - Y_j|^a -
#'   sum_(i<k) |X_i - X_k|^a / choose(n, 2) - sum_(j<k) |Y_j - Y_k|^a /
#'   choose(m, 2),}
#' an estimate of the energy distance, which is 0 exactly when the two
#' laws agree (for \eqn{\alpha < 2}{alpha < 2}), and \eqn{\hat Q =
#' \frac{nm}{n+m}
#' \hat E}{Q = n m / (n + m) E}.
#'
#' @section Estimator:
#' In a segment \eqn{a..b} the best split maximises \eqn{\hat Q}{Q_hat} of
#' \eqn{X = Z_{a..\tau}}{X = Z_(a..tau)} and \eqn{Y = Z_{\tau+1..\kappa}}{Y
#' = Z_(tau+1..kappa)} over \eqn{\tau}{tau} and \eqn{\kappa \le b}{kappa
#' <= b}, both segments at least `minseg` long. Among the current
#' segments the one with the largest \eqn{\hat Q}{Q_hat} is split at its
#' \eqn{\hat\tau}{tau}, provided the permutation p-value
#' \eqn{\hat p = (1 + \#\{r : \hat Q^{(r)} \ge \hat Q\})/(R + 1)}{p = (1 +
#' #(Q_r >= Q)) / (R + 1)} is at most `sig`, where \eqn{\hat
#' Q^{(r)}}{Q_hat^((r))} is
#' the same maximum (over all segments) after the observations are
#' permuted within each current segment. The search stops at the first
#' split that is not significant.
#'
#' @section Algorithm:
#' The distance matrix once (\eqn{O(T^2)} memory), its column cumulative
#' sums for each permutation, and for each \eqn{\tau}{tau} the sums over
#' \eqn{\kappa}{kappa} as cumulative sums, so one best split costs
#' \eqn{O(T^2)}; \eqn{O(kRT^2)} in all for \eqn{k} changes. Permutations
#' come from the package generator ([cunif()], from `seed`): the same
#' seed gives the same result in every language.
#'
#' @section Assumptions:
#' Independent observations within segments (serial dependence inflates
#' the statistic and the number of changes); finite \eqn{\alpha}{alpha}-th
#' moments. Change places are point estimates; the p-values are those
#' of the sequential tests.
#'
#' @section Relation to other software:
#' The method of `ecp::e.divisive()` (defaults `sig.lvl = 0.05`, `R =
#' 199`, `min.size = 30`, `alpha = 1` there and here); results can
#' differ through the random permutations.
#'
#' @param x The series: finite numbers in time order, or a matrix with a
#'   row per time. For `plot()`, an `ediv` result.
#' @param sig The significance level of each split: one number in (0, 1\].
#'   Default `0.05`.
#' @param nperm The permutations of each test: one whole number from 1.
#'   Default `199`.
#' @param minseg The shortest segment: one whole number from 2. Default `30`.
#' @param alpha The distance index: one number in (0, 2]. Default `1`.
#' @param seed `NULL` (the default: drawn from R's generator, so
#'   [set.seed()] fixes it) or the seed of the permutations: a whole
#'   number from 0 to 2147483647.
#' @return A list of class `ediv`: `cpts` the last time of every segment
#'   but the final one, in time order; `seg`, a data frame (`start`,
#'   `end`, `n`); `found`, a data frame of the splits in the order found
#'   (`cpt`, `q`, `p`), with the first split not kept as its last row
#'   (`cpt` `NA` when no segment can be split); `x`; `seed` and the arguments.
#' @references
#' Matteson, D. S. and James, N. A. (2014). A nonparametric approach for
#' multiple change point analysis of multivariate data. *Journal of the
#' American Statistical Association* 109(505), 334-345.
#' \doi{10.1080/01621459.2013.849605}
#'
#' Szekely, G. J. and Rizzo, M. L. (2005). Hierarchical clustering via
#' joint between-within distances: extending Ward's minimum variance
#' method. *Journal of Classification* 22(2), 151-183.
#' \doi{10.1007/s00357-005-0012-9}
#' @seealso [cpelt()] for changes in mean with a penalty.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- c(rnorm(60), rnorm(60, 0, 3), rnorm(60, 2))
#' e <- ediv(x, nperm = 99, seed = 1)
#' e
#' plot(e)
#' @export
ediv <- function(x, sig = 0.05, nperm = 199, minseg = 30, alpha = 1,
                 seed = NULL) {
  fn <- "ediv"
  z <- if (is.matrix(x)) x else matrix(x, ncol = 1L)
  z <- matrix(.cknum(as.vector(z), "x", fn, scalar = FALSE), nrow(z))
  tt <- nrow(z)
  sig <- .cknum(sig, "sig", fn, positive = TRUE, max = 1)
  nperm <- .cknum(nperm, "nperm", fn, min = 1, whole = TRUE)
  minseg <- .cknum(minseg, "minseg", fn, min = 2, whole = TRUE)
  alpha <- .cknum(alpha, "alpha", fn, positive = TRUE, max = 2)
  if (tt < 2 * minseg) {
    .ckstop(fn, "`x` must have at least 2 * `minseg` = %d rows", 2 * minseg)
  }
  seed <- .xpseed(seed, fn)
  d <- as.matrix(stats::dist(z))^alpha
  sg <- c(1, tt)
  found <- data.frame(cpt = integer(0), q = numeric(0), p = numeric(0))
  tst <- 0
  repeat {
    bs <- .edbest(d, sg, minseg)
    if (is.na(bs[1])) {
      found[nrow(found) + 1L, ] <- list(NA_integer_, NA_real_, NA_real_)
      break
    }
    # note: one stream per test, seeds seed, seed + 1, ... (mod 2^31 - 1)
    u <- cunif(nperm * tt, (seed + tst) %% .Machine$integer.max)
    tst <- tst + 1
    ge <- 0
    for (r in seq_len(nperm)) {
      pm <- .edperm(sg, u[(r - 1) * tt + seq_len(tt)])
      ge <- ge + (.edbest(d[pm, pm], sg, minseg)[2] >= bs[2])
    }
    p <- (1 + ge) / (nperm + 1)
    found[nrow(found) + 1L, ] <- list(as.integer(bs[1]), bs[2], p)
    if (p > sig) break
    sg <- sort(c(sg, bs[1], bs[1] + 1))
  }
  cp <- sort(found$cpt[found$p <= sig & !is.na(found$p)])
  .ediv2(x, sig, nperm, minseg, alpha, seed, tt, found, cp)
}

#' @export
print.ediv <- function(x, ...) {
  cat("ediv: ", length(x$cpts), " change", if (length(x$cpts) != 1) "s",
      " in distribution (alpha = ", format(x$alpha), ", ", x$nperm,
      " permutations, level ", format(x$sig), ", seed ", x$seed, ")\n",
      sep = "")
  print(format(x$seg, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname ediv
#' @param pal A palette name for the colours, for `plot.ediv()`.
#' @param main The title (default a description), for `plot.ediv()`.
#' @param ... Graphical parameters passed to `plot()`, for `plot.ediv()`.
#' @param col One colour per segment.
#' @details `plot()` draws the series (the first column of a matrix)
#'   coloured by segment with the changes as dotted lines; it returns the
#'   segments.
#' @export
plot.ediv <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "ediv", "seg")
  fn <- "ediv"
  s <- x[["seg"]]
  y <- if (is.matrix(x$x)) x$x[, 1] else x$x
  cl <- .pcols(nrow(s), col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(seq_along(y), y, type = "n", xlab = "Time",
                 ylab = "Value", ...)
  for (i in seq_len(nrow(s))) {
    j <- s$start[i]:s$end[i]
    graphics::points(j, y[j], col = cl[i], pch = 19, cex = 0.6)
  }
  if (length(x$cpts)) graphics::abline(v = x$cpts + 0.5, lty = 3)
  graphics::title(main = .pmain(main, "Changes in distribution (e-divisive)",
                                fn), font.main = 2, cex.main = 1.05)
  invisible(s)
}

#' ediv() from here on, split off to keep it short.
#' @noRd
.ediv2 <- function(x, sig, nperm, minseg, alpha, seed, tt, found, cp) {
  st <- c(1L, cp + 1L)
  en <- c(cp, tt)
  structure(list(cpts = cp, seg = data.frame(start = st, end = en,
                                             n = en - st + 1L),
                 found = found, x = x, seed = seed, sig = sig,
                 nperm = nperm, minseg = minseg, alpha = alpha),
            class = "ediv")
}

#' The best split over all segments: c(tau, Q), or NA when none fits.
#' Segments are the pairs (sg\[1\], sg\[2\]), (sg\[3\], sg\[4\]), ...
#' @noRd
.edbest <- function(d, sg, ms) {
  cs <- rbind(0, apply(d, 2L, cumsum))
  best <- c(NA_real_, -Inf)
  for (g in seq_len(length(sg) / 2)) {
    a <- sg[2 * g - 1]
    b <- sg[2 * g]
    if (b - a + 1 < 2 * ms) next
    wx <- 0
    for (tau in a:(b - ms)) {
      if (tau > a) wx <- wx + cs[tau, tau] - cs[a, tau]
      n <- tau - a + 1
      if (n < ms) next
      kp <- (tau + 1):b
      bxy <- cumsum(cs[tau + 1, kp] - cs[a, kp])
      wy <- cumsum(cs[cbind(kp, kp)] - cs[tau + 1, kp])
      m <- kp - tau
      ok <- m >= ms
      q <- n * m / (n + m) * (2 * bxy / (n * m) - wx / choose(n, 2) -
                                wy / choose(m, 2))
      q <- q[ok]
      if (length(q) && max(q) > best[2]) best <- c(tau, max(q))
    }
  }
  best
}

#' A permutation within each segment from uniforms u (order of u).
#' @noRd
.edperm <- function(sg, u) {
  pm <- seq_along(u)
  for (g in seq_len(length(sg) / 2)) {
    i <- sg[2 * g - 1]:sg[2 * g]
    pm[i] <- i[order(u[i])]
  }
  pm
}
