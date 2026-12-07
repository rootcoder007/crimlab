# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Waits with general service: M/G/1 exactly, G/G/c approximately
#'
#' The mean wait in queue, time in system and numbers waiting and present
#' for a queue whose service (and, optionally, arrival) times are not
#' exponential, from the first two moments only: the Pollaczek-Khinchine
#' formula for one server with Poisson arrivals, and the Allen-Cunneen
#' approximation (Kingman's heavy-traffic form for one server) otherwise.
#'
#' @section Setting and notation:
#' Arrivals at rate \eqn{\lambda}{lam} with squared coefficient of
#' variation of the interarrival time \eqn{C_A^2}{ca2} (1 for Poisson);
#' \eqn{c}{c} identical servers, service time \eqn{S} with mean
#' \eqn{1/\mu}{1/mu} and squared coefficient of variation
#' \eqn{C_B^2 = \mu^2 \mathrm{Var}(S)}{cs2 = mu^2 Var(S)} (1 exponential,
#' 0 constant). Offered load \eqn{r = \lambda/\mu}{r = lam/mu},
#' utilisation \eqn{\rho = r/c}{rho = r/c}, which must be below 1.
#'
#' @section Estimator:
#' One server, Poisson arrivals (\eqn{c = 1}, \eqn{C_A^2 = 1}): the
#' Pollaczek-Khinchine formula, exact,
#' \deqn{W_q = \frac{\rho}{1-\rho}\,\frac{1 + C_B^2}{2}\,\frac{1}{\mu}
#'   = \frac{\lambda E[S^2]}{2(1-\rho)}.}{Wq = rho/(1-rho) (1+cs2)/2 / mu.}
#' Otherwise the Allen-Cunneen approximation (Shortle et al. 2018,
#' equation 8.21)
#' \deqn{\hat W_q = \frac{C_A^2 + C_B^2}{2}\,
#'   \frac{C(c, r)}{c(1-\rho)}\,\frac{1}{\mu},}{Wq = (ca2+cs2)/2
#'   C(c,r) / (c (1-rho)) / mu,}
#' with \eqn{C(c, r)} the Erlang C probability that an arrival waits in
#' the M/M/c queue of the same means; for \eqn{c = 1},
#' \eqn{C(1, r) = \rho}{C(1, r) = rho} and this is Kingman's (Marchal's) G/G/1
#' form. Then
#' \eqn{W = W_q + 1/\mu}{W = Wq + 1/mu}, \eqn{L_q = \lambda W_q}{Lq = lam
#' Wq} and \eqn{L = \lambda W}{L = lam W} (Little's law).
#' No variance is returned: the formulas give means only.
#'
#' @section Algorithm:
#' \eqn{C(c, r)} from the Erlang B recursion
#' \eqn{B_0 = 1}, \eqn{B_k = r B_{k-1}/(k + r B_{k-1})}{B_k = r B_(k-1) /
#' (k + r B_(k-1))}, then \eqn{C = B_c/(1 - \rho(1 - B_c))}{C = B_c / (1 -
#' rho (1 - B_c))}: no factorials, no overflow; \eqn{O(c)}.
#'
#' @section Assumptions:
#' Stationarity (\eqn{\rho < 1}{rho < 1}, refused otherwise), first-come
#' first-served,
#' independent interarrival and service times. The M/G/1 result is exact;
#' the G/G/c result is an approximation, good in heavy traffic and exact
#' for M/M/c (\eqn{C_A^2 = C_B^2 = 1}); with \eqn{C_A^2 \ne 1}{ca2 != 1} it
#' can be poor in light traffic.
#'
#' @section Relation to other software:
#' For \eqn{C_A^2 = C_B^2 = 1} the waits equal those of the Erlang C
#' model of `erlq()`. Reproduces Shortle et al. (2018) Example 6.2 (Table 6.2).
#'
#' @inheritParams erlcost
#' @param mu The service rate (1 over the mean service time): one number
#'   above 0, in the time unit of `lam`.
#' @param cs2 The squared coefficient of variation of the service time
#'   (variance times `mu^2`): one number from 0; 1 (the default) is
#'   exponential service.
#' @inheritParams bdq
#' @param ca2 The squared coefficient of variation of the interarrival
#'   time: one number from 0; 1 (the default) is Poisson arrivals.
#' @return A list of class `mgq`: `lam`, `mu`, `c`, `cs2`, `ca2`; `rho`
#'   the utilisation; `pw` the Erlang C probability of waiting of the
#'   M/M/c queue of the same means; `wq`, `w`, `lq`, `l` the mean wait in
#'   queue, time in system, number waiting and number present; `method`
#'   `"PK"` (exact) or `"AC"` (approximation).
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 6.1.1 (the Pollaczek-Khinchine formula,
#' Example 6.2) and Section 8.2.1 (equation 8.21, the Allen-Cunneen
#' approximation).
#'
#' Allen, A. O. (1990). *Probability, Statistics, and Queueing Theory with
#' Computer Science Applications*, 2nd ed. Academic Press, New York.
#'
#' Kingman, J. F. C. (1962). On queues in heavy traffic. *Journal of the
#' Royal Statistical Society B* 24(2), 383-392.
#' \doi{10.1111/j.2517-6161.1962.tb00465.x}
#' @seealso [erlq()] for exponential service with abandonment.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Example 6.2: 10 calls an hour, mean 5.5 min, sd 4 min (one server)
#' mgq(lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
#' # three call takers, less variable arrivals
#' mgq(lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
#' @export
mgq <- function(lam, mu, cs2 = 1, c = 1, ca2 = 1) {
  fn <- "mgq"
  lam <- .cknum(lam, "lam", fn, positive = TRUE)
  mu <- .cknum(mu, "mu", fn, positive = TRUE)
  cs2 <- .cknum(cs2, "cs2", fn, min = 0)
  c <- .cknum(c, "c", fn, min = 1, whole = TRUE)
  ca2 <- .cknum(ca2, "ca2", fn, min = 0)
  r <- lam / mu
  rho <- r / c
  if (rho >= 1) {
    .ckstop(fn, paste("the utilisation `lam / (c mu)` = %s is not below 1:",
                      "the queue grows without bound"),
            format(rho, digits = 15))
  }
  pk <- c == 1 && ca2 == 1
  q <- .Call(C_clab_r_svk, "mgq", list(lam = lam, mu = mu, cs2 = cs2, c = c,
                                       ca2 = ca2, r = r, rho = rho))
  structure(list(lam = lam, mu = mu, c = c, cs2 = cs2, ca2 = ca2,
                 rho = rho, pw = q$pw, wq = q$wq, w = q$w, lq = q$lq,
                 l = q$l, method = if (pk) "PK" else "AC"),
            class = "mgq")
}

#' @export
print.mgq <- function(x, ...) {
  cat("mgq: ", if (x$method == "PK") "M/G/1, Pollaczek-Khinchine (exact)"
      else "G/G/c, Allen-Cunneen (approximate)", "; c = ", x$c,
      ", rho = ", format(x$rho, digits = 4), "\n", sep = "")
  d <- data.frame(wq = x$wq, w = x$w, lq = x$lq, l = x$l, pw = x$pw)
  print(format(d, digits = 4), row.names = FALSE)
  invisible(x)
}

#' Erlang C probability of waiting, C(c, r), from the Erlang B recursion.
#' @noRd
.w6erc <- function(r, c) {
  .Call(C_clab_r_svk, "w6erc", list(r = r, c = c))
}
