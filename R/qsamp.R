# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Queue bookkeeping from observed arrival and service times
#'
#' The waits, departures and server of every call of a log (for example a
#' dispatch log: time a call arrives, time it takes), served first come
#' first served by `c` servers, by Lindley's recursion for one server and
#' its many-server form; the sample path \eqn{N(t)} of the number present
#' and the sample measures of a queue: mean waits, time-average numbers
#' present and waiting, arrival rate, utilisation.
#'
#' @section Setting and notation:
#' Customers \eqn{n = 1, \dots, m}{n = 1..m} in arrival order, arrival
#' times \eqn{A^{(n)}}{A(n)}, service times \eqn{S^{(n)}}{S(n)},
#' interarrival times \eqn{T^{(n)} = A^{(n+1)} - A^{(n)}}{T(n) = A(n+1) -
#' A(n)}; start of service \eqn{U^{(n)}}{U(n)}, departure
#' \eqn{D^{(n)} = U^{(n)} + S^{(n)}}{D(n) = U(n) + S(n)}, wait in queue
#' \eqn{W_q^{(n)} = U^{(n)} - A^{(n)}}{Wq(n) = U(n) - A(n)}, time in
#' system \eqn{W^{(n)} = W_q^{(n)} + S^{(n)}}{W(n) = Wq(n) + S(n)}.
#'
#' @section Estimator:
#' One server: \eqn{U^{(n+1)} = \max\{D^{(n)}, A^{(n+1)}\}}{U(n+1) =
#' max(D(n), A(n+1))}, equivalently Lindley's equation
#' \deqn{W_q^{(n+1)} = \max\{W_q^{(n)} + S^{(n)} - T^{(n)}, 0\}.}{Wq(n+1)
#'   = max(Wq(n) + S(n) - T(n), 0).}
#' \eqn{c} servers: \eqn{U^{(n)} = \max\{A^{(n)}, \min_k F_k\}}{U(n) =
#' max(A(n), min_k F_k)} with \eqn{F_k} the time server \eqn{k} next
#' falls free; the customer takes the server that frees first (lowest
#' number on ties). Over the horizon \eqn{[A^{(1)}, \max_n D^{(n)}]}{[A(1),
#' max D(n)]} of length \eqn{H}, \eqn{N(t)} = arrivals minus departures in
#' \eqn{[A^{(1)}, t]}, and
#' \deqn{\bar L = \frac{1}{H}\int N(t)\,dt = \frac{\sum_n W^{(n)}}{H},
#'   \qquad \bar L_q = \frac{\sum_n W_q^{(n)}}{H},}{L = integral N(t) dt
#'   / H = sum W(n) / H, Lq = sum Wq(n) / H,}
#' \eqn{\hat\lambda = m/H}{lam = m / H}, utilisation \eqn{\sum S^{(n)}/(c
#' H)}{sum S(n) / (c H)}: Little's law holds exactly on this horizon
#' because the system starts and ends empty. Sample measures of one
#' path: no variance is returned (the waits of successive customers are
#' dependent, so a naive standard error would be too small).
#'
#' @section Algorithm:
#' One pass in arrival order; \eqn{O(mc)}. The path lists every arrival
#' and departure time with \eqn{N} just after it (departures before
#' arrivals at equal times).
#'
#' @section Assumptions:
#' First-come first-served, no abandonment, servers identical; arrival
#' times in the order given must not decrease (refused otherwise: sort the
#' log first). No probability law is assumed: the results describe the
#' log.
#'
#' @section Relation to other software:
#' Reproduces Shortle et al. (2018) Table 1.6 and the sample measures
#' that follow it (\eqn{W_q = 29/12}, \eqn{W = 56/12}, \eqn{L_q = 1},
#' \eqn{L = 56/29}).
#'
#' @param at The arrival times, in order: finite numbers, not decreasing.
#' @param st The service times: finite numbers from 0, one per arrival.
#' @param c The servers: one whole number from 1.
#' @return A list of class `qsamp`: `tab`, a data frame with a row per
#'   customer (`n`, `a`, `s`, `t` (NA for the last), `u`, `d`, `wq`, `w`,
#'   `srv` the server); `path`, a data frame (`t`, `n`) of the sample path
#'   \eqn{N(t)}; `wq`, `w` the mean waits; `lq`, `l` the time averages;
#'   `lam`, `util`, `pwait` (share who waited), `wqmax`, `h` the horizon
#'   and `c`.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 1.6 (Tables 1.4-1.6, equation 1.7,
#' Figures 1.12-1.13).
#'
#' Lindley, D. V. (1952). The theory of queues with a single server.
#' *Mathematical Proceedings of the Cambridge Philosophical Society* 48,
#' 277-289. \doi{10.1017/S0305004100027638}
#'
#' Kiefer, J. and Wolfowitz, J. (1955). On the theory of queues with
#' many servers. *Transactions of the American Mathematical Society* 78,
#' 1-18.
#' @seealso [bdq()], [mgq()] for the models a log can be compared with.
#' @examples
#' # Table 1.4 of Shortle et al. (2018)
#' q <- qsamp(at = c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26),
#'            st = c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3))
#' q
#' plot(q)
#' @export
qsamp <- function(at, st, c = 1) {
  fn <- "qsamp"
  at <- .cknum(at, "at", fn, scalar = FALSE)
  st <- .cknum(st, "st", fn, scalar = FALSE, min = 0)
  c <- .cknum(c, "c", fn, min = 1, whole = TRUE)
  m <- length(at)
  if (m < 1L) .ckstop(fn, "`at` must hold at least one arrival")
  if (length(st) != m) {
    .ckstop(fn, "`st` must have one value per arrival (%d), not %d", m,
            length(st))
  }
  if (any(diff(at) < 0)) {
    .ckstop(fn, "`at` must not decrease: sort the log by arrival time")
  }
  fr <- rep(-Inf, c)
  u <- d <- numeric(m)
  sv <- integer(m)
  for (i in seq_len(m)) {
    k <- which.min(fr)
    u[i] <- max(at[i], fr[k])
    d[i] <- u[i] + st[i]
    fr[k] <- d[i]
    sv[i] <- k
  }
  wq <- u - at
  w <- wq + st
  h <- max(d) - at[1]
  ev <- c(d, at)
  o <- order(ev, rep(1:2, each = m))
  nt <- cumsum(rep(c(-1, 1), each = m)[o])
  tab <- data.frame(n = seq_len(m), a = at, s = st,
                    t = c(diff(at), NA), u = u, d = d, wq = wq, w = w,
                    srv = sv)
  structure(list(tab = tab, path = data.frame(t = c(at[1], ev[o]),
                                              n = c(0, nt)),
                 wq = mean(wq), w = mean(w),
                 lq = if (h > 0) sum(wq) / h else 0,
                 l = if (h > 0) sum(w) / h else 0,
                 lam = if (h > 0) m / h else NA_real_,
                 util = if (h > 0) sum(st) / (c * h) else 0,
                 pwait = mean(wq > 0), wqmax = max(wq), h = h, c = c),
            class = "qsamp")
}

#' @export
print.qsamp <- function(x, ...) {
  cat("qsamp: ", nrow(x$tab), " customers, ", x$c, " server",
      if (x$c != 1) "s", ", horizon ", format(x$h, digits = 6), "\n",
      sep = "")
  d <- data.frame(wq = x$wq, w = x$w, lq = x$lq, l = x$l, lam = x$lam,
                  util = x$util, pwait = x$pwait, wqmax = x$wqmax)
  print(format(d, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname qsamp
#' @param x A `qsamp` result.
#' @param ... Graphical parameters passed to `plot()`.
#' @param main The title (default a description).
#' @param col One colour for the path.
#' @param pal A palette name for the colour.
#' @details `plot()` draws the sample path \eqn{N(t)} as a step function
#'   with its time average \eqn{\bar L}{L} as a dashed line, as in Shortle
#'   et al. (2018) Figure 1.13; it returns the path.
#' @export
plot.qsamp <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "qsamp", "path")
  fn <- "qsamp"
  p <- x[["path"]]
  cl <- .pcols(1L, col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(p$t, p$n, type = "s", col = cl[1], lwd = 2,
                 xlab = "Time", ylab = "Number in system N(t)", ...)
  graphics::abline(h = x$l, lty = 2, col = cl[1])
  graphics::title(main = .pmain(main, "Sample path of the queue", fn),
                  font.main = 2, cex.main = 1.05)
  invisible(p)
}
