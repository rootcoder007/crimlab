# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Time to collision and post-encroachment time (surrogate safety)
#'
#' Surrogate measures of conflict severity from vehicle trajectories (video
#' or radar): the time to collision of a following vehicle at each time
#' step, its minimum, the time exposed (TET) and time integrated (TIT)
#' below a threshold; and, from the times two road users occupy a conflict
#' area, the post-encroachment time. Useful where collisions are too rare
#' to evaluate a site or an enforcement measure by counts.
#'
#' @section Definitions:
#' At time steps \eqn{t = 1..T} of length \eqn{\tau}{tau} (`dt`), the gap
#' \eqn{D_t} between the front of the follower and the rear of the leader
#' and their speeds \eqn{V_t} (follower) and \eqn{V_{t}^{l}} (leader):
#' \deqn{\mathrm{TTC}_t = \frac{D_t}{V_t - V_t^{l}}\quad (V_t > V_t^{l}),}{
#'   TTC = D / (V - Vl) when V > Vl,}
#' and `Inf` when the follower is not faster (no collision course; Lord et
#' al. 2021, eq. 11.1, after Hayward 1971). With threshold \eqn{T^*}
#' (`thr`) and \eqn{\delta_t = 1\{0 \le \mathrm{TTC}_t \le T^*\}}{delta_t = 1(0
#' <= TTC_t <= T^(*))}
#' (eq. 11.2, 11.3, sums for the integral):
#' \deqn{\mathrm{TET} = \sum_t \delta_t \tau,\qquad \mathrm{TIT} = \sum_t
#'   \delta_t (T^* - \mathrm{TTC}_t)\tau.}{TET = sum(delta) dt, TIT =
#'   sum(delta (T* - TTC)) dt.}
#' Post-encroachment time of an event: \eqn{\mathrm{PET} = t_{\mathrm{in}}
#' - t_{\mathrm{out}}}{PET = t_in - t_out}, the time the second road user
#' enters the conflict
#' area less the time the first left it (Lord et al. 2021, section
#' 11.5.2); negative values (both inside together) are refused.
#'
#' @section Assumptions:
#' Constant speeds over the prediction (TTC ignores acceleration and
#' evasive action; the modified TTC of eq. 11.4 is not computed), one
#' leader-follower pair on one path, distances and speeds in consistent
#' units (metres and metres per second give seconds). Missing values are
#' refused. Threshold values in the literature range from 1 to 3 s
#' (Lord et al. 2021, p. 377). Peaks over a threshold of these measures
#' can be modelled with [gpdmle()].
#'
#' @param gap The gap \eqn{D_t} at each time step; `NULL` (default) with
#'   only PET.
#' @param vf,vl The speeds of the follower and the leader (default
#'   `NULL`; needed with `gap`).
#' @param dt The time step \eqn{\tau}{tau} (default 0.1).
#' @param thr The TTC threshold \eqn{T^*} (default 1.5).
#' @param tout,tin `NULL` (default; no PET), or for each event the time the
#'   first road user left the conflict area and the time the second entered it.
#' @return A list of class `ttcpet`: `ttc` (per step), `min`, `tet`, `tit`,
#'   `thr`, `dt` (with `gap`), and `pet` (with `tout`, `tin`).
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Chapter 11, section 11.5.2, pp. 376-377, equations 11.1 to 11.3.
#'
#'   Hayward, J. C. (1971). Near misses as a measure of safety at urban
#'   intersection. Master's thesis, The Pennsylvania State University
#'   (cited from Lord et al.; not read here).
#'
#'   Jiao, Y., Calvert, S. C., van Cranenburgh, S. and van Lint, H. (2026).
#'   Learning collision risk proactively from naturalistic driving data at
#'   scale. *Nature Machine Intelligence*, 8(3), 337-350.
#'   \doi{10.1038/s42256-026-01189-w}. arXiv:2505.13556. A recent source on
#'   two-dimensional surrogate safety measures (its Table 4).
#' @seealso [gpdmle()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- c(30, 25, 20, 15, 12, 10, 11, 13)
#' ttcpet(g, vf = c(20, 20, 20, 20, 19, 17, 15, 14), vl = rep(14, 8),
#'        dt = 0.5, thr = 3)
#' ttcpet(tout = c(10.2, 33.0), tin = c(11.5, 33.8))
#' @export
ttcpet <- function(gap = NULL, vf = NULL, vl = NULL, dt = 0.1, thr = 1.5,
                   tout = NULL, tin = NULL) {
  fn <- "ttcpet"
  r <- list()
  if (is.null(gap) && is.null(tout)) {
    .ckstop(fn, "give `gap`, `vf` and `vl`, or `tout` and `tin`")
  }
  if (!is.null(gap)) {
    d <- as.vector(.cknum(gap, "gap", fn, scalar = FALSE, min = 0))
    n <- length(d)
    f <- as.vector(.cknum(vf, "vf", fn, scalar = FALSE))
    l <- as.vector(.cknum(vl, "vl", fn, scalar = FALSE))
    if (length(f) != n || length(l) != n) {
      .ckstop(fn, "`vf` and `vl` must have one value per value of `gap`, %d",
              n)
    }
    .cknum(dt, "dt", fn, positive = TRUE)
    .cknum(thr, "thr", fn, positive = TRUE)
    # the TTC, its minimum, TET and TIT: the kernel ttcpk (src/sk4.h)
    r <- .Call(C_clab_r_svk, "ttcpk", list(d = d, vf = f, vl = l, dt = dt,
                                           thr = thr))
    r$thr <- thr
    r$dt <- dt
  }
  if (!is.null(tout) || !is.null(tin)) {
    a <- as.vector(.cknum(tout, "tout", fn, scalar = FALSE))
    e <- as.vector(.cknum(tin, "tin", fn, scalar = FALSE))
    if (length(a) != length(e)) {
      .ckstop(fn, "`tin` must have one value per value of `tout`, %d",
              length(a))
    }
    if (any(e < a)) {
      .ckstop(fn, "`tin` before `tout`: the road users overlap (no PET)")
    }
    r$pet <- e - a
  }
  structure(r, class = "ttcpet")
}

#' @export
print.ttcpet <- function(x, ...) {
  if (!is.null(x$ttc)) {
    cat("ttcpet: minimum TTC ", format(x$min, digits = 4), "; below ",
        format(x$thr), ": TET ", format(x$tet, digits = 4), ", TIT ",
        format(x$tit, digits = 4), "\n", sep = "")
  }
  if (!is.null(x$pet)) {
    cat("PET of", length(x$pet), "events:", format(x$pet, digits = 4), "\n")
  }
  invisible(x)
}

#' @export
plot.ttcpet <- function(x, ...) {
  .pck(x, "ttcpet", "ttc")
  t <- (seq_along(x$ttc) - 1) * x$dt
  y <- ifelse(is.finite(x$ttc), x$ttc, NA)
  graphics::plot(t, y, type = "l", xlab = "time", ylab = "TTC",
                 ylim = c(0, max(c(y, x$thr), na.rm = TRUE)), ...)
  b <- !is.na(y) & y <= x$thr
  graphics::segments(t[b], y[b], t[b], x$thr, col = "grey60")
  graphics::abline(h = x$thr, lty = 2)
  invisible(x)
}
