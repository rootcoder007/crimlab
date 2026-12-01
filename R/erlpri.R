# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Waiting by priority class in an M/M/c queue
#'
#' The mean wait of each priority class of calls (emergency, urgent,
#' routine) when free units always take the waiting call of the highest
#' class first and do not interrupt a call in service (non-preemptive
#' priority), all classes needing the same mean service time: the closed
#' form of Cobham (1954).
#'
#' @section Formulas:
#' Classes \eqn{k = 1, \dots, K}{k = 1, ..., K} in order of priority (1 first),
#' Poisson
#' arrivals \eqn{\lambda_k}{lam_k}, one exponential service rate \eqn{\mu}{mu}
#' for all, \eqn{c} servers, \eqn{\sigma_k = \sum_{j \le k} \lambda_j /
#' (c\mu)}{s_k = sum_{j<=k} lam_j / (c mu)} (\eqn{\sigma_0 = 0}{sigma_0 = 0}),
#' and
#' \eqn{C} the Erlang C probability of waiting at the total load \eqn{a =
#' \sum_k \lambda_k/\mu}{a = sum lam / mu} ([erlq()]):
#' \deqn{W_k = \frac{C}{c\mu\,(1 - \sigma_{k-1})(1 - \sigma_k)},}{W_k = C /
#'   (c mu (1 - s_{k-1})(1 - s_k)),}
#' the mean wait in queue of class \eqn{k}, finite while \eqn{\sigma_K <
#' 1}{s_K < 1}. The arrival-weighted mean of the \eqn{W_k} is the
#' first-come first-served mean wait \eqn{C/(c\mu - \lambda)}{C / (c mu -
#' lam)} (the conservation of work, which the tests check).
#'
#' @section Algorithm:
#' Erlang C at the total load, the cumulative loads \eqn{\sigma_k}{s_k},
#' then \eqn{W_k}{W_k} for each class. Closed form.
#'
#' @section Assumptions:
#' Those of Erlang C, with one service rate for every class; with
#' different service times by class there is no such closed form for
#' \eqn{c > 1} and the function does not approximate one. Preemption (a
#' unit leaving a routine call for an emergency) is not modelled.
#'
#' Errors: `lam` not numbers from 0 with a positive total; `mu` not one
#' positive number; `c` not one whole number from 1; a total load not
#' below `c`.
#'
#' @param lam The arrival rate of each class, highest priority first.
#' @param mu The service rate, the same for all classes.
#' @param c The servers.
#' @return A list of class `erlpri`: `tab`, a data frame with a row per
#'   class (`cls`, the names of `lam` or the class numbers; `lam`; `sig`,
#'   \eqn{\sigma_k}{sigma_k}; `wq`); `pw`, the Erlang C probability of waiting;
#'   `wfcfs`, the first-come first-served mean wait.
#' @references
#'   Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#'   *Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
#'   \doi{10.1002/9781119453765}
#'   (section 4.4.2.3, multiple servers, pp. 186-187).
#'
#'   Cobham, A. (1954). Priority assignment in waiting line problems.
#'   *Journal of the Operations Research Society of America*, 2(1), 70-76.
#'   \doi{10.1287/opre.2.1.70}
#' @seealso [erlq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' erlpri(c(emergency = 2, urgent = 5, routine = 8), mu = 1.5, c = 12)
#' @export
erlpri <- function(lam, mu, c) {
  fn <- "erlpri"
  nm <- names(lam)
  l <- as.vector(.cknum(lam, "lam", fn, scalar = FALSE, min = 0))
  if (sum(l) == 0) .ckstop(fn, "`lam` must have a positive total")
  mu <- .cknum(mu, "mu", fn, positive = TRUE)
  c <- .cknum(c, "c", fn, min = 1, whole = TRUE)
  a <- sum(l) / mu
  if (a >= c) {
    .ckstop(fn, "the load `sum(lam) / mu` = %s is not below `c` = %s",
            format(a, digits = 15), format(c, digits = 15))
  }
  pw <- .erl1(sum(l), mu, c, 0, 0)[2L]
  sg <- cumsum(l) / (c * mu)
  s0 <- c(0, sg[-length(sg)])
  wq <- pw / (c * mu * (1 - s0) * (1 - sg))
  cl <- if (!is.null(nm)) nm else as.character(seq_along(l))
  structure(list(tab = data.frame(cls = cl, lam = l, sig = sg, wq = wq,
                                  stringsAsFactors = FALSE),
                 pw = pw, wfcfs = pw / (c * mu - sum(l))),
            class = "erlpri")
}

#' @export
print.erlpri <- function(x, ...) {
  cat("erlpri: non-preemptive priority, P(wait) = ",
      format(x[["pw"]], digits = 4), "; first-come first-served wait ",
      format(x[["wfcfs"]], digits = 4), "\n", sep = "")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  invisible(x)
}
