# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Deterministic fluid queue: cumulative arrival and departure curves
#'
#' The queue of a road incident, a checkpoint or a signal treated as a
#' fluid: arrivals at a piecewise-constant rate, served at a
#' piecewise-constant capacity; the cumulative arrival and departure
#' curves \eqn{A(t)}, \eqn{D(t)}, the total and mean delay, the longest
#' queue and the time the queue clears, exactly.
#'
#' @section Setting and notation:
#' Breakpoints \eqn{t_0 < t_1 < \dots < t_m}{t_0 < ... < t_m} (`tb`);
#' on \eqn{(t_{j-1}, t_j]}{(t_(j-1), t_j]} the arrival rate is
#' \eqn{\lambda_j}{lam_j} and the service capacity \eqn{\mu_j}{mu_j};
#' the queue is empty at \eqn{t_0}. \eqn{A(t) = \int_{t_0}^t
#' \lambda}{A(t) = integral of lam}, \eqn{Q(t) = A(t) - D(t)}.
#'
#' @section Estimator:
#' The departure curve solves (Shortle et al. 2018, equations 8.31-8.32)
#' \deqn{\frac{dD}{dt} = \mu(t) \textrm{ if } A(t) > D(t), \qquad
#'   \min(\lambda(t), \mu(t)) \textrm{ if } A(t) = D(t).}{dD/dt = mu(t)
#'   if A(t) > D(t), min(lam(t), mu(t)) if A(t) = D(t).}
#' The total delay is the area between the curves,
#' \eqn{T = \int Q(t)\,dt}{T = integral of Q(t) dt}; the mean delay per
#' arrival \eqn{T / A(t_m)}{T / A(t_m)}; the longest queue
#' \eqn{\max_t Q(t)}{max Q(t)}; the clearance time the last time
#' \eqn{Q} returns to 0 (`NA` when it never forms or has not cleared by
#' \eqn{t_m}). Deterministic: no variance.
#'
#' @section Algorithm:
#' \eqn{Q} is piecewise linear: on each interval it moves at slope
#' \eqn{\lambda_j - \mu_j}{lam_j - mu_j} while positive (or while
#' \eqn{\lambda_j > \mu_j}{lam_j > mu_j}) and stays 0 otherwise; the time
#' it reaches 0 inside an interval is \eqn{Q/(\mu_j - \lambda_j)}{Q /
#' (mu_j - lam_j)}. The area is summed by trapezoids over these vertices,
#' so the result is exact; \eqn{O(m)}.
#'
#' @section Assumptions:
#' A deterministic fluid: random fluctuations are ignored, so the delay
#' is a first-order approximation that is good when the queue is long
#' (heavy congestion) and understates delay near capacity; first-in
#' first-out, no one leaves the queue.
#'
#' @section Relation to other software:
#' Reproduces Shortle et al. (2018) Examples 8.5 (time-varying arrivals)
#' and 8.6 (a signal: capacity 0 on red).
#'
#' @param tb The breakpoints: increasing finite numbers, at least two.
#' @param lam The arrival rate on each interval: `length(tb) - 1` numbers
#'   from 0 (recycled).
#' @param mu The service capacity on each interval: numbers from 0 (recycled).
#' @return A list of class `fluidq`: `path`, a data frame of the vertices
#'   of the curves (`t`, `a` = A, `d` = D, `q` = Q); `tot` the total
#'   delay; `mean` the mean delay per arrival; `qmax` and `tmax` the
#'   longest queue and when it is first reached; `clear` the clearance
#'   time; `qend` the queue at the last breakpoint; `n` the arrivals.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 8.3 (deterministic fluid queues, Examples
#' 8.5 and 8.6).
#'
#' Daganzo, C. F. (1997). *Fundamentals of Transportation and Traffic
#' Operations*. Pergamon, Oxford. \doi{10.1108/9780585475301}
#' @seealso [bdq()] for the stochastic queue in steady state.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Example 8.5: a road of capacity 20 cars a minute and a rush hour
#' f <- fluidq(tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
#' f
#' plot(f)
#' # Example 8.6: red 5, green 10, arrivals 5, discharge 10
#' fluidq(tb = c(0, 5, 15), lam = 5, mu = c(0, 10))
#' @export
fluidq <- function(tb, lam, mu) {
  fn <- "fluidq"
  tb <- .cknum(tb, "tb", fn, scalar = FALSE)
  m <- length(tb) - 1L
  if (m < 1L || any(diff(tb) <= 0)) {
    .ckstop(fn, "`tb` must be at least two increasing numbers")
  }
  lam <- rep_len(.cknum(lam, "lam", fn, scalar = FALSE, min = 0), m)
  mu <- rep_len(.cknum(mu, "mu", fn, scalar = FALSE, min = 0), m)
  tt <- tb[1]
  qq <- 0
  q <- 0
  tot <- 0
  clr <- NA_real_
  .fluidq2(tb, lam, mu, m, tt, qq, q, tot, clr)
}

#' @export
print.fluidq <- function(x, ...) {
  cat("fluidq: ", x$n, " arrivals; total delay ", format(x$tot, digits = 6),
      ", mean ", format(x$mean, digits = 4), "; longest queue ",
      format(x$qmax, digits = 4), " at ", format(x$tmax, digits = 4),
      "; clears at ", if (is.na(x$clear)) "-" else
        format(x$clear, digits = 4), "\n", sep = "")
  invisible(x)
}

#' @rdname fluidq
#' @param pal A palette name for the colours, for `plot.fluidq()`.
#'   `NULL` (the default) is the session palette.
#' @param main The title (default a description), for `plot.fluidq()`.
#' @param ... Graphical parameters passed to `plot()`, for `plot.fluidq()`.
#' @param x A `fluidq` result.
#' @param col Two colours: arrivals and departures.
#'   `NULL` (the default) takes them from `pal`.
#' @details `plot()` draws the cumulative arrival curve \eqn{A(t)} and
#'   departure curve \eqn{D(t)} against time with the queue between them
#'   shaded (the area is the total delay), as in Shortle et al. (2018)
#'   Figures 8.8 and 8.9; it returns the path it drew.
#' @export
plot.fluidq <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "fluidq", "path")
  fn <- "fluidq"
  p <- x[["path"]]
  cl <- .pcols(2L, col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(range(p$t), range(0, p$a), type = "n", xlab = "Time",
                 ylab = "Cumulative number", ...)
  graphics::polygon(c(p$t, rev(p$t)), c(p$a, rev(p$d)), border = NA,
                    col = grDevices::adjustcolor(cl[1], alpha.f = 0.2))
  graphics::lines(p$t, p$a, col = cl[1], lwd = 2)
  graphics::lines(p$t, p$d, col = cl[2], lwd = 2, lty = 2)
  graphics::legend("topleft", c("A(t) arrivals", "D(t) departures"),
                   col = cl, lwd = 2, lty = 1:2, bty = "n")
  graphics::title(main = .pmain(main, "Fluid queue", fn), font.main = 2,
                  cex.main = 1.05)
  invisible(p)
}

#' fluidq() from here on, split off to keep it short.
#' @noRd
.fluidq2 <- function(tb, lam, mu, m, tt, qq, q, tot, clr) {
  for (j in seq_len(m)) {
    d <- tb[j + 1] - tb[j]
    s <- lam[j] - mu[j]
    if (q > 0 && s < 0 && q / -s < d) {
      te <- q / -s
      tot <- tot + q * te / 2
      tt <- c(tt, tb[j] + te)
      qq <- c(qq, 0)
      clr <- tb[j] + te
      q <- 0
    } else if (q > 0 || s > 0) {
      q1 <- max(q + s * d, 0)
      tot <- tot + (q + q1) / 2 * d
      if (q1 == 0 && q > 0) clr <- tb[j + 1]
      q <- q1
    }
    tt <- c(tt, tb[j + 1])
    qq <- c(qq, q)
  }
  if (q > 0) clr <- NA_real_
  a <- c(0, cumsum(lam * diff(tb)))
  av <- stats::approx(tb, a, tt, ties = "ordered")$y
  n <- a[m + 1]
  i <- which.max(qq)
  structure(list(path = data.frame(t = tt, a = av, d = av - qq, q = qq),
                 tot = tot, mean = if (n > 0) tot / n else 0,
                 qmax = qq[i], tmax = tt[i], clear = clr, qend = q,
                 n = n),
            class = "fluidq")
}
