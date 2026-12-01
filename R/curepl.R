# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Cumulative residual (CURE) plot of a crash-frequency model
#'
#' The cumulative residuals of a count model (a safety performance
#' function, a regression of collisions or calls) in increasing order of
#' a covariate or of the fitted values, with the limits a well-fitting
#' model's cumulative residuals stay within: where the curve leaves the
#' band or drifts steadily, the model's form in that variable is wrong.
#'
#' @section Notation and estimator:
#' Observations \eqn{i}, observed \eqn{y_i}, fitted \eqn{\hat\mu_i}{mu_hat_i},
#' and
#' the variable \eqn{x_i} (`x`; by default the fitted values). Sort by
#' \eqn{x} (ties kept in input order) and let \eqn{r_{(j)} = y_{(j)} -
#' \hat\mu_{(j)}}{r_(j) = y_(j) - mu_hat_(j)}. Then
#' \deqn{S_j = \sum_{l \le j} r_{(l)},\quad \sigma^2_j = \sum_{l \le j}
#'   r_{(l)}^2,\quad \sigma^{*2}_j = \sigma^2_j\big(1 - \sigma^2_j /
#'   \sigma^2_n\big),}{S_j = cumsum(r), s2_j = cumsum(r^2), s2*_j = s2_j (1
#'   - s2_j / s2_n),}
#' and the limits are \eqn{\pm z\,\sigma^*_j}{+- z s*_j} with \eqn{z = 2}
#' by default (Lord et al. 2021, eq. 2.25-2.26, after Hauer and Bamfo
#' 1997): \eqn{\sigma^{*2}_j}{sigma^(*2)_j} is the variance of the cumulative
#' residual
#' at \eqn{j} given its value at \eqn{n} (a random walk conditioned to end
#' at \eqn{S_n}), estimated with each residual's square as its variance.
#' With `adj = TRUE` the curve is the cumulative residual less the straight
#' line from \eqn{(x_{(1)}, S_1)} to \eqn{(x_{(n)}, S_n)} in \eqn{x}, so
#' that it starts and ends at 0 (the adjustment Lord et al. describe for
#' comparing models).
#'
#' @section Algorithm:
#' Order the rows by \eqn{x}{x} (a stable sort), then the cumulative sums
#' of the residuals and of their squares, \eqn{\sigma^*_j}{s*_j} and the
#' limits; with `adj`, the straight line taken off (when all \eqn{x}{x}
#' are equal, \eqn{S_1}{S_1} alone). One pass after the sort. A set of
#' residuals that are all 0 is refused: there is no band.
#'
#' @section Assumptions and use:
#' Residuals independent; the band is pointwise and approximate (about
#' 95 per cent at \eqn{z = 2} for a Gaussian walk). A curve outside the
#' band over a range of \eqn{x}, or long runs up or down, show bias of
#' the fitted values there. The model is not refitted here: pass the
#' fitted values of [nbreg()], [cntreg()] or [spfprd()].
#'
#' Reproduces Lord, Qin and Geedipally (2021) Table 2.9 (the limits at
#' ranks 1 and 2: 24.7 and 64.9 from cumulative squared residuals 152.6
#' and 1,054.7 of a total 1,660,753.9).
#'
#' @param y Observed counts.
#' @param mu Fitted means, one per count.
#' @param x `NULL` (the fitted values), or the variable to order by.
#' @param z The multiplier of the limits. Default `2`.
#' @param adj `TRUE` for the curve adjusted to start and end at 0.
#'   Default `FALSE`.
#' @return A data frame of class `curepl`, sorted by `x`: `x`, `res`,
#'   `cum`, `s2` (cumulative squared residuals), `sd`
#'   (\eqn{\sigma^*}{sigma^(*)}),
#'   `lo`, `hi`, `out` (`cum` outside the limits).
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 2.7.2.8, pp. 50-53, equations 2.25 and 2.26, table 2.9.
#'
#'   Hauer, E. and Bamfo, J. (1997). Two tools for finding what function
#'   links the dependent variable to the explanatory variables. In
#'   *Proceedings of the ICTCT 1997 Conference*, Lund, Sweden (cited from
#'   Lord et al.; not read here).
#' @seealso [nbreg()], [spfprd()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' f <- runif(200, 500, 20000)
#' y <- rpois(200, 0.002 * f^0.8)
#' r <- curepl(y, 0.002 * f^0.8, x = f)
#' plot(r)
#' @export
curepl <- function(y, mu, x = NULL, z = 2, adj = FALSE) {
  fn <- "curepl"
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  n <- length(y)
  mu <- as.vector(.cknum(mu, "mu", fn, scalar = FALSE))
  if (length(mu) != n) {
    .ckstop(fn, "`mu` must have one value per value of `y`, %d", n)
  }
  x <- if (is.null(x)) mu else as.vector(.cknum(x, "x", fn, scalar = FALSE))
  if (length(x) != n) {
    .ckstop(fn, "`x` must have one value per value of `y`, %d", n)
  }
  .cknum(z, "z", fn, positive = TRUE)
  o <- order(x)
  r <- (y - mu)[o]
  xs <- x[o]
  s <- cumsum(r)
  s2 <- cumsum(r^2)
  if (s2[n] == 0) .ckstop(fn, "every residual is zero: no band")
  sd <- sqrt(pmax(s2 * (1 - s2 / s2[n]), 0))
  if (adj) {
    s <- if (xs[n] > xs[1L]) {
      s - (s[1L] + (s[n] - s[1L]) * (xs - xs[1L]) / (xs[n] - xs[1L]))
    } else {
      s - s[1L]
    }
  }
  structure(data.frame(x = xs, res = r, cum = s, s2 = s2, sd = sd,
                       lo = -z * sd, hi = z * sd,
                       out = s < -z * sd | s > z * sd),
            class = c("curepl", "data.frame"))
}

#' @export
plot.curepl <- function(x, ...) {
  .pck(x, "curepl", "x")
  graphics::plot(x$x, x$cum, type = "s", ylim = range(c(x$cum, x$lo, x$hi)),
                 xlab = "x", ylab = "cumulative residual", ...)
  graphics::lines(x$x, x$hi, lty = 2)
  graphics::lines(x$x, x$lo, lty = 2)
  graphics::abline(h = 0, col = "grey60")
  invisible(x)
}
