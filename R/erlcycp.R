# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Plots of cyclic staffing: the figures of Green, Kolesar and Soares
#'
#' `plot()` methods for [erlcyc()], [erlinf()] and [erlisa()], drawn with
#' the package's plotting layer as the figures of Green, Kolesar and Soares
#' (2001) and Green, Kolesar and Whitt (2007) show them; `plotsvg()` draws
#' the same in the other languages.
#'
#' @section What each draws:
#' \describe{
#'   \item{erlcyc, `type = "rate"`}{For a sinusoid (the paper's figure 1):
#'     the arrival rate over the cycle as a line against the left axis,
#'     and the staffing of `rule` as steps against the right axis ("Number
#'     of Servers"), the right axis scaled so that the largest staffing
#'     sits at the largest rate. For a step rate (figure 4): the rates as
#'     points joined by lines ("Actual") and the nearest sinusoid ("rate$fit",
#'     "Sinusoidal Model").}
#'   \item{erlcyc, `type = "pd"`}{The probability of delay \eqn{p_D(t)}{pD(t)}
#'     at the record points under `rule` (figures 2, 3, 5, 6), the target
#'     as a horizontal line labelled "Target pD".}
#'   \item{erlinf}{The infinite-server mean, the pointwise stationary load
#'     and the lagged one over the cycle (2007, figures 4 and 5).}
#'   \item{erlisa}{The staffing as steps with the offered load
#'     \eqn{\lambda(t)/\mu}{lam(t) / mu}, and the probability of delay it
#'     achieves against the target.}
#' }
#' For [erlcyc()] the title gives the scenario as the paper's figures print
#' it (RA, PP, T the target, Lam the mean rate, Mu, Method); the rate plot
#' of a step rate has no title unless `main` gives one.
#'
#' @param x A result of [erlcyc()], [erlinf()] or [erlisa()].
#' @param type `"pd"` (the default) or `"rate"`.
#' @param rule `NULL` (the first rule of `x`) or the rule drawn.
#' @param main `NULL` (the default title: for [erlcyc()] the scenario) or
#'   a title: one string.
#' @param pal `NULL` (the session palette) or a palette name of [blpal()].
#' @param ... Passed to the frame ([graphics::plot()]).
#' @return The data drawn, invisibly.
#' @references
#'   Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#'   approach for staffing service systems that have cyclic demands.
#'   *Operations Research*, 49(4), 549-564.
#'   \doi{10.1287/opre.49.4.549.11228}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2, rules = "savg")
#' op <- par(no.readonly = TRUE)
#' plot(e, type = "rate")
#' plot(e)
#' par(op)
#' @name erlcycp
NULL

#' @rdname erlcycp
#' @export
plot.erlcyc <- function(x, type = c("pd", "rate"), rule = NULL, ...,
                        main = NULL, pal = NULL) {
  .pck(x, "erlcyc", c("tab", "curve", "stf", "rate"))
  type <- .ckmarg("type", "plot")
  rl <- if (is.null(rule)) x$tab$rule[1L] else rule
  if (!is.character(rl) || length(rl) != 1L || !rl %in% x$tab$rule) {
    stop("plot: `rule` must be one of ", toString(x$tab$rule), ".",
         call. = FALSE)
  }
  lab <- x$tab$lab[x$tab$rule == rl]
  cl <- .pcols(2L, NULL, pal)
  op <- .ppar(mar = c(4.2, 4.6, 3, if (type == "rate") 4.6 else 1))
  on.exit(graphics::par(op), add = TRUE)
  ttl <- .pmain(main, .erlcyt(x, lab))
  if (type == "pd") return(invisible(.erlcpd(x, rl, cl, ttl, ...)))
  r <- x$rate
  if (x$kind == "grid") return(invisible(.erlcgr(x, r, cl, main, ...)))
  s <- x$stf[x$stf$rule == rl, ]
  yl <- c(0, max(pretty(c(0, r$lam * 1.15))))
  f <- max(r$lam) / max(s$s)
  .pfrm(c(0, x$cyc), yl, ttl, "Time (Hour)", "Arrival Rate", xaxt = "n",
        ...)
  .erlcyx(x$cyc)
  graphics::lines(r$t, r$lam, col = cl[2L], lwd = 2)
  graphics::lines(c(s$t0, x$cyc), f * c(s$s, s$s[nrow(s)]), type = "s",
                  col = cl[1L], lwd = 1.5)
  at <- pretty(c(0, yl[2L] / f))
  at <- at[at * f <= yl[2L]]
  graphics::axis(4, at = at * f, labels = at)
  graphics::mtext("Number of Servers", side = 4, line = 2.6, las = 0)
  .pkey("topright", c("Arrival Rate", "Number of Servers on Duty"), cl[2:1],
        lty = c(1, 1))
  invisible(data.frame(t0 = s$t0, s = s$s))
}

#' @rdname erlcycp
#' @export
plot.erlinf <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "erlinf", "curve")
  d <- x$curve
  .opslines(rep(d$t, 3L), c(d$psa, d$lpsa, d$m),
            rep(c("PSA", "lagged PSA", "Exact = MOL"), each = nrow(d)),
            .pmain(main, "Infinite-server mean number in system"),
            "Time", "Mean number in system m(t)", pal = pal, type = "l",
            ...)
}

#' @rdname erlcycp
#' @export
plot.erlisa <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "erlisa", "curve")
  d <- x$curve
  op <- graphics::par(mfrow = c(2L, 1L))
  on.exit(graphics::par(op), add = TRUE)
  a <- .opslines(c(d$t, d$t), c(d$s, d$lam / x$mu),
                 rep(c("servers s(t)", "offered load"), each = nrow(d)),
                 .pmain(main, "Iterative staffing"), "Time", "Servers",
                 pal = pal, type = "s", ...)
  b <- .pgrp(d$t, d$pd, rep("P(delay)", nrow(d)),
             "Probability of delay under the staffing", "Time",
             "Probability of Delay", pal = pal, type = "l", ref = x$tgt,
             lo = d$pdlo, hi = d$pdhi)
  invisible(list(staff = a, delay = b))
}

#' where a label of the target fits: the start, among 39 places in the
#' first 80 per cent of the cycle, of the window of 22 per cent of the
#' cycle whose largest value is least (the first that stays below the
#' target `tg` when one does), and that value
#' @noRd
.erlcyl <- function(t, y, cyc, tg) {
  a <- seq(0, 0.8 * cyc, length.out = 39L)
  m <- vapply(a, function(z) max(y[t >= z & t <= z + 0.22 * cyc]), 0)
  k <- if (any(m < tg)) which(m < tg)[1L] else which.min(m)
  c(a[k], m[k])
}

#' the title line of a scenario, as the paper prints it
#' @noRd
.erlcyt <- function(x, lab) {
  paste0(if (x$kind == "sin") {
    paste0("RA = ", format(x$ra), ", ")
  } else {
    "Grid rate, "
  }, "PP = ", format(x$plen), ", T = ", format(x$tgt), ", Lam = ",
  format(signif(x$lbar, 6)), ", Mu = ", format(x$mu), ", Method = ", lab)
}

#' an hour axis 0 .. cyc - 1 when the cycle is short enough, else pretty
#' @noRd
.erlcyx <- function(cyc) {
  at <- if (cyc <= 48) seq(0, cyc - 1) else pretty(c(0, cyc))
  graphics::axis(1, at = at, cex.axis = if (cyc > 24) 0.6 else 0.75,
                 gap.axis = -1)
  # the paper's dotted lines at the value ticks
  graphics::abline(h = graphics::axTicks(2), lty = 3, col = "#BDBDBD")
}

#' plot.erlcyc(type = "pd"): the probability of delay over the cycle of
#' rule rl, the target and its label; the curve drawn (t, pd).
#' @noRd
.erlcpd <- function(x, rl, cl, ttl, ...) {
  d <- x$curve[x$curve$rule == rl, c("t", "pd")]
  # the cycle closed: the value at its end is the one at its start
  d <- rbind(d, data.frame(t = x$cyc, pd = d$pd[1L]))
  yl <- c(0, max(pretty(c(0, d$pd, 1.25 * x$tgt))))
  .pfrm(c(0, x$cyc), yl, ttl, "Time (Hour)", "Probability of Delay",
        xaxt = "n", ...)
  .erlcyx(x$cyc)
  graphics::abline(h = x$tgt, col = cl[2L], lwd = 2.5)
  graphics::lines(d$t, d$pd, col = cl[1L], lwd = 1.5)
  # the label over the stretch where the curve stays lowest; an arrow
  # to the target line when it has to sit high (the paper's figure 2)
  w <- .erlcyl(d$t, d$pd, x$cyc, x$tgt)
  h <- yl[2L]
  y0 <- min(0.95 * h, max(x$tgt + 0.05 * h, w[2L] + 0.07 * h))
  graphics::text(w[1L], y0, paste("Target pD =", format(x$tgt)), pos = 4,
                 cex = 0.8, font = 2)
  if (y0 > x$tgt + 0.09 * h) {
    graphics::arrows(w[1L] + 0.1 * x$cyc, y0 - 0.03 * h,
                     w[1L] + 0.12 * x$cyc, x$tgt, length = 0.06)
  }
  d
}

#' plot.erlcyc(type = "rate") of a fitted grid: the cells' rates and the
#' sinusoid; the rows drawn.
#' @noRd
.erlcgr <- function(x, r, cl, main, ...) {
  yl <- c(0, max(pretty(c(0, r$lam, r$fit))))
  .pfrm(c(0, x$cyc), yl, .pmain(main, ""), "Hour of Day",
        "Calls per Hour", xaxt = "n", ...)
  .erlcyx(x$cyc)
  graphics::lines(r$t, r$fit, col = cl[2L], lwd = 1.5, lty = 1)
  tc <- (seq_len(x$ncell) - 1) * x$cyc / x$ncell
  k <- findInterval(tc + 1e-9 * x$cyc, r$t)
  graphics::lines(r$t[k], r$lam[k], type = "o", pch = 15, cex = 0.6,
                  col = cl[1L], lwd = 1.2)
  .pkey("topleft", c("Actual", "Sinusoidal Model"), cl, lty = c(1, 1),
        pch = c(15, NA))
  r[k, ]
}
