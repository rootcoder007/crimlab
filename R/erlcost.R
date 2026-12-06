# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Cost-optimal number of servers of an M/M/c queue
#'
#' The number of servers (call takers, officers on a desk) that minimises
#' the expected cost rate: a cost per server per unit time plus a cost per
#' customer present (or waiting) per unit time.
#'
#' @section Setting and notation:
#' Poisson arrivals at rate \eqn{\lambda}{lam}, exponential service at
#' rate \eqn{\mu}{mu} per server, \eqn{r = \lambda/\mu}{r = lam/mu};
#' \eqn{C_S}{cs} the cost of a server per unit time, \eqn{C_W}{cw} the
#' cost of a customer present per unit time.
#'
#' @section Estimator:
#' \deqn{E[C](c) = c\,C_S + C_W L(c),\qquad c^* = \arg\min_{c > r}
#'   E[C](c),}{E[C](c) = c cs + cw L(c), c* = argmin over c > r,}
#' with \eqn{L(c) = r + C(c, r)\,\rho/(1-\rho)}{L(c) = r + C(c, r) rho /
#' (1 - rho)}, \eqn{\rho = r/c}{rho = r/c}, \eqn{C(c, r)} Erlang C
#' (Shortle et al. 2018, section 7.6.1, the cost \eqn{cC_S + C_W L}{c cs +
#' cw L} of Hillier and Lieberman). With `on = "lq"` the waiting cost is
#' charged on \eqn{L_q} only (customers in service not charged).
#'
#' @section Algorithm:
#' \eqn{E[C]} is evaluated at every \eqn{c} from the smallest stable
#' \eqn{\lfloor r \rfloor + 1}{floor(r) + 1} to `cmax`; \eqn{L(c)} is
#' convex and decreasing in \eqn{c}, so \eqn{E[C]} is convex and the
#' first minimum on the grid is the global one when the grid reaches
#' past it (a warning is given when the minimum is at `cmax`).
#'
#' @section Assumptions:
#' Those of M/M/c in steady state; linear costs; one facility (the book
#' notes travel time to the facility is not modelled).
#'
#' @param lam The arrival rate: one number above 0.
#' @inheritParams bdq
#' @param cs The cost of one server per unit time: one number from 0.
#' @param cw The cost of one customer per unit time: one number from 0.
#' @param on `"l"` (default: customers present) or `"lq"` (waiting).
#' @param cmax The largest number of servers tried: `NULL` (the default:
#'   20 above the smallest stable number) or one whole number from the
#'   smallest stable number.
#' @return A list of class `erlcost`: `tab` (`c`, `l`, `lq`, `cost`),
#'   `cstar` the optimal servers, `cost` its expected cost rate, and the
#'   arguments.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 7.6.1 (queueing design problems).
#'
#' Hillier, F. S. and Lieberman, G. J. (1967). *Introduction to Operations
#' Research*. Holden-Day, San Francisco.
#' @seealso [bdq()], [erlq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 12 calls an hour, 15 min each; a call taker costs 30 an hour and a
#' # caller kept in the system is valued at 40 an hour
#' erlcost(lam = 12, mu = 4, cs = 30, cw = 40)
#' @export
erlcost <- function(lam, mu, cs, cw, on = c("l", "lq"), cmax = NULL) {
  fn <- "erlcost"
  lam <- .cknum(lam, "lam", fn, positive = TRUE)
  mu <- .cknum(mu, "mu", fn, positive = TRUE)
  cs <- .cknum(cs, "cs", fn, min = 0)
  cw <- .cknum(cw, "cw", fn, min = 0)
  on <- .ckarg(on, c("l", "lq"), "on", fn)
  r <- lam / mu
  c0 <- floor(r) + 1
  cmax <- if (is.null(cmax)) c0 + 20 else
    .cknum(cmax, "cmax", fn, min = c0, whole = TRUE)
  o <- .Call(C_clab_r_svk, "erlcost", list(lam = lam, mu = mu, cs = cs,
                                           cw = cw, on = on, cmax = cmax))
  cc <- o$c
  cost <- o$cost
  i <- o$i
  if (i == length(cc) && length(cc) > 1L) {
    warning("erlcost: the least cost is at `cmax` = ", cmax,
            ": try a larger `cmax`", call. = FALSE)
  }
  structure(list(tab = data.frame(c = cc, l = o$l, lq = o$lq, cost = cost),
                 cstar = cc[i], cost = cost[i], lam = lam, mu = mu,
                 cs = cs, cw = cw, on = on),
            class = "erlcost")
}

#' @export
print.erlcost <- function(x, ...) {
  cat("erlcost: c* = ", x$cstar, " servers, expected cost ",
      format(x$cost, digits = 6), " per unit time (waiting charged on ",
      x$on, ")\n", sep = "")
  print(format(utils::head(x$tab, 8L), digits = 4), row.names = FALSE)
  invisible(x)
}
