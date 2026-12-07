# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Markovian queues with a waiting-room limit, a finite source or
#' state-dependent service
#'
#' The stationary law of the birth-death queue M/M/c/K (a station that
#' holds at most `k` people), of the finite-source (machine-repair) queue
#' M/M/c//M (`src` units that each call for service at rate `lam` while
#' working) and of a queue whose servers work at a lower rate `mu0` while
#' fewer than `ks` people are present: blocking, numbers present and
#' waiting, waits and the share of the time each server is idle.
#'
#' @section Setting and notation:
#' State \eqn{n} = people present (in service and waiting), \eqn{c}
#' servers, capacity \eqn{K} (`k`), source size \eqn{M} (`src`); the top
#' state is \eqn{N = \min(K, M)}{N = min(K, M)} (possibly infinite).
#' Birth rates \eqn{\lambda_n = \lambda}{lam_n = lam} for an infinite
#' source and \eqn{\lambda_n = (M - n)\lambda}{lam_n = (M - n) lam} for a
#' finite one, \eqn{n < N}; death rates
#' \eqn{\mu_n = \min(n, c)\,\mu^{(n)}}{mu_n = min(n, c) mu(n)} with
#' \eqn{\mu^{(n)} = \mu_0}{mu(n) = mu0} for \eqn{n < k_s}{n < ks} and
#' \eqn{\mu}{mu} otherwise.
#'
#' @section Estimator:
#' \deqn{p_n = p_0 \prod_{i=1}^{n} \frac{\lambda_{i-1}}{\mu_i},\qquad
#'   \sum_n p_n = 1;}{p_n = p_0 prod_(i=1..n) lam_(i-1) / mu_i, sum p_n = 1;}
#' \eqn{L = \sum n p_n}{L = sum n p_n},
#' \eqn{L_q = \sum (n - c)^+ p_n}{Lq = sum max(n - c, 0) p_n}, the
#' effective arrival rate \eqn{\lambda_e = \sum \lambda_n p_n}{lam_e = sum
#' lam_n p_n}, \eqn{W = L/\lambda_e}{W = L / lam_e},
#' \eqn{W_q = L_q/\lambda_e}{Wq = Lq / lam_e} (Little's law), the idle
#' share of a server \eqn{1 - \sum \min(n, c) p_n / c}{1 - sum min(n, c)
#' p_n / c}, and for an infinite source the blocking probability
#' \eqn{p_K}{p_K} (an arrival finding the station full is lost: \eqn{\lambda
#' p_K}{lam p_K} per unit time). Shortle et al. (2018) equations
#' 3.47-3.50 (M/M/c/K), 3.59-3.63 (finite source) and 3.70-3.71
#' (state-dependent service) are the special cases.
#'
#' @section Algorithm:
#' Logarithms of the products summed term by term and normalised by the
#' largest (no overflow for large `c`, `k` or `src`). With no limit
#' (\eqn{N = \infty}{N = Inf}), above \eqn{N_0 = \max(c, k_s)}{N0 = max(c, ks)}
#' the
#' law is geometric with ratio \eqn{\rho = \lambda/(c\mu)}{rho = lam/(c
#' mu)}, so the sums are finished in closed form:
#' \eqn{\sum_{j \ge 1}\rho^j = \rho/(1-\rho)}{sum rho^j = rho/(1-rho)},
#' \eqn{\sum_{j \ge 1} j\rho^j = \rho/(1-\rho)^2}{sum j rho^j =
#' rho/(1-rho)^2}; `p` then holds states 0 to \eqn{N_0} and `ptail` the
#' rest. \eqn{O(N)} or \eqn{O(N_0)}.
#'
#' @section Assumptions:
#' Poisson arrivals (each working unit fails at rate `lam` for a finite
#' source), exponential service, first-come first-served, blocked arrivals
#' lost. With no limit the queue is stable only when \eqn{\rho < 1}{rho < 1}
#' (refused otherwise); with a limit every rate is allowed.
#'
#' @section Relation to other software:
#' With `k`, `src` infinite and `mu0 = mu` the results equal the Erlang C
#' model of `erlq()`; with `k = c` the blocking is Erlang B. Reproduces
#' Shortle et al. (2018) Examples 3.6, 3.9 and 3.10.
#'
#' @param lam The arrival rate (for a finite source: the rate at which one
#'   working unit calls for service): one number above 0.
#' @param mu The service rate of one server: one number above 0.
#' @param c The servers: one whole number from 1. Default `1`.
#' @param k The most people the station holds (in service and waiting):
#'   one whole number from `c`, or `Inf` (no limit). Default `Inf`.
#' @param src The size of the calling population: one whole number from 1,
#'   or `Inf` (Poisson arrivals). Default `Inf`.
#' @param mu0 The service rate of one server while fewer than `ks` people
#'   are present: one number above 0 (default `mu`).
#' @param ks The number present from which servers work at `mu`: one whole
#'   number from 0 (default 0: always `mu`).
#' @return A list of class `bdq`: `p` the state probabilities from 0 (to
#'   the top state, or to \eqn{\max(c, k_s)}{max(c, ks)} with no limit);
#'   `ptail` the probability of the states beyond `p`; `l`, `lq`, `w`,
#'   `wq`; `leff` the effective arrival rate; `pk` the probability the
#'   station is full (0 with no limit); `lost` the arrivals lost per unit
#'   time; `idle` the idle share of each server; `rho`
#'   \eqn{\lambda/(c\mu)}{lam/(c mu)}; and the arguments.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Sections 3.5 (M/M/c/K, Example 3.6), 3.7 (finite
#' source, Example 3.9) and 3.8 (state-dependent service, Example 3.10).
#' @seealso [erlq()], [mgq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Example 3.6: three stalls, room for seven cars, one car a minute,
#' # six-minute inspections
#' bdq(lam = 1, mu = 1 / 6, c = 3, k = 7)
#' # Example 3.9: five robots, two repairers
#' bdq(lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
#' # Example 3.10: high speed from two cars present
#' bdq(lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
#' @export
bdq <- function(lam, mu, c = 1, k = Inf, src = Inf, mu0 = mu, ks = 0) {
  fn <- "bdq"
  lam <- .cknum(lam, "lam", fn, positive = TRUE)
  mu <- .cknum(mu, "mu", fn, positive = TRUE)
  c <- .cknum(c, "c", fn, min = 1, whole = TRUE)
  # note: Inf (no limit) is the one non-finite value allowed
  if (!identical(k, Inf)) k <- .cknum(k, "k", fn, min = c, whole = TRUE)
  if (!identical(src, Inf)) {
    src <- .cknum(src, "src", fn, min = 1, whole = TRUE)
  }
  mu0 <- .cknum(mu0, "mu0", fn, positive = TRUE)
  ks <- .cknum(ks, "ks", fn, min = 0, whole = TRUE)
  top <- min(k, src)
  rho <- lam / (c * mu)
  if (is.infinite(top) && rho >= 1) {
    .ckstop(fn, paste("the utilisation `lam / (c mu)` = %s is not below 1",
                      "with no limit: give `k` or `src`"),
            format(rho, digits = 15))
  }
  .bdq2(lam, mu, c, k, src, mu0, ks, top, rho)
}

#' @export
print.bdq <- function(x, ...) {
  cat("bdq: M/M/", x$c, "/", format(x$k), "/", format(x$src),
      if (x$ks > 0) paste0(", rate ", format(x$mu0, digits = 4),
                           " below ", x$ks, " present"),
      "; rho = ", format(x$rho, digits = 4), "\n", sep = "")
  d <- data.frame(l = x$l, lq = x$lq, w = x$w, wq = x$wq, leff = x$leff,
                  pk = x$pk, lost = x$lost, idle = x$idle)
  print(format(d, digits = 4), row.names = FALSE)
  invisible(x)
}

#' bdq() from here on, split off to keep it short.
#' @noRd
.bdq2 <- function(lam, mu, c, k, src, mu0, ks, top, rho) {
  nn <- if (is.finite(top)) top else max(c, ks)
  n <- 0:nn
  bir <- if (is.finite(src)) (src - n) * lam else rep(lam, nn + 1)
  dea <- pmin(n, c) * ifelse(n < ks, mu0, mu)
  lp <- c(0, cumsum(log(bir[-(nn + 1)]) - log(dea[-1])))
  p <- exp(lp - max(lp))
  g <- if (is.finite(top)) 0 else rho / (1 - rho)
  g2 <- if (is.finite(top)) 0 else rho / (1 - rho)^2
  tot <- sum(p) + p[nn + 1] * g
  p <- p / tot
  pn <- p[nn + 1]
  tl <- pn * g
  l <- sum(n * p) + pn * (nn * g + g2)
  lq <- sum(pmax(n - c, 0) * p) + pn * ((nn - c) * g + g2)
  bs <- sum(pmin(n, c) * p) + c * tl
  leff <- if (is.finite(top)) sum(bir[-(nn + 1)] * p[-(nn + 1)]) else lam
  pk <- if (is.finite(top)) pn else 0
  lost <- if (is.finite(top)) bir[nn + 1] * pn else 0
  structure(list(p = p, ptail = tl, l = l, lq = lq, w = l / leff,
                 wq = lq / leff, leff = leff, pk = pk, lost = lost,
                 idle = 1 - bs / c, rho = rho, lam = lam, mu = mu, c = c,
                 k = k, src = src, mu0 = mu0, ks = ks),
            class = "bdq")
}
