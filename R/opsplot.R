# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Plots of the police operations and traffic results
#'
#' `plot()` methods for the results of [erlq()], [erlstf()], [erlcmp()],
#' [rotcov()], [shmin()], [howprf()], [hwfc()], [fcroll()], [trfgr()],
#' [crtrt()] and [ebsafe()], drawn with the package's plotting layer (the
#' same series, titles, axis labels and reference lines as `plotsvg()` draws
#' for the other languages). Each returns, invisibly, the data it drew.
#'
#' @section What each draws:
#' \describe{
#'   \item{erlq}{The probability of waiting (Erlang C) against the number
#'     of servers, one curve per distinct load among the periods (at most
#'     six), from \eqn{\lfloor a \rfloor + 1}{floor(a) + 1} servers to
#'     \eqn{\lceil a + 4\sqrt{a} \rceil + 5}{ceiling(a + 4 sqrt(a)) + 5}.}
#'   \item{erlstf}{The arrival rate and the capacity \eqn{c_i\mu}{c_i mu} of
#'     the staffing as steps over the periods; with `tv = TRUE` a second
#'     panel, the probability of delay over the cycle against the target
#'     (the two figure types of Green, Kolesar and Soares 2001).}
#'   \item{erlcmp}{The probability of delay over the cycle under each rule
#'     against the target, and the largest probability of delay of each
#'     rule as bars.}
#'   \item{rotcov}{The officers on duty by hour of the week (the mean over
#'     the weeks of the horizon) as steps, the requirement dashed.}
#'   \item{shmin}{The cover and the demand by hour as steps.}
#'   \item{howprf}{The mean events by hour of the week as a heat map, days
#'     down, hours across.}
#'   \item{hwfc}{The series, the one-step fitted values, and the forecasts
#'     with their interval shaded.}
#'   \item{fcroll}{The mean absolute error by horizon, one line per method.}
#'   \item{trfgr}{The volumes by year of each station (at most six) with the
#'     fitted log-linear trend.}
#'   \item{crtrt}{Each site's rate against its exposure, the critical rate
#'     of its population as a curve over the exposure, flagged sites filled.}
#'   \item{ebsafe}{By site, the collisions expected after without treatment
#'     and those observed (with `after`), or the empirical Bayes estimate,
#'     the observed and the predicted counts.}
#' }
#'
#' @param x A result of one of the functions named above.
#' @param ... Passed to the plotting layer's frame ([graphics::plot()]).
#'   For `plot.howprf()`, `cells = TRUE` or `FALSE` always shows or never
#'   shows the means in the cells; by default (`NA`) they are shown when
#'   they fit, and otherwise a line under the title gives the range the
#'   shading spans.
#' @param main `NULL` (the default title) or a title: one string.
#' @inheritParams plot.erlinf
#' @return The data drawn, invisibly.
#' @seealso `plotsvg()` for the same plots as SVG in every language.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' op <- par(no.readonly = TRUE)
#' plot(erlq(c(20, 40, 80), mu = 15, c = c(3, 5, 8)))
#' plot(shmin(c(3, 2, 2, 4, 6, 8, 8, 7, 6, 5, 5, 4), len = 4))
#' par(op)
#' @name opsplot
NULL

#' @rdname opsplot
#' @export
plot.erlq <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "erlq", "tab")
  t <- x$tab
  ld <- utils::head(unique(t$load[t$load > 0]), 6L)
  mu <- t$mu[1L]
  xs <- ys <- numeric(0)
  g <- character(0)
  for (a in ld) {
    cc <- seq(floor(a) + 1, ceiling(a + 4 * sqrt(a)) + 5)
    p <- vapply(cc, function(k) .erl1(a * mu, mu, k, 0, 0)[2L], 0)
    xs <- c(xs, cc)
    ys <- c(ys, p)
    g <- c(g, rep(paste("load", format(a, digits = 3)), length(cc)))
  }
  .opslines(xs, ys, g, .pmain(main, "Probability of waiting by servers"),
        "Servers", "P(wait)", pal = pal, ...)
}

#' @rdname opsplot
#' @export
plot.erlstf <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "erlstf", "tab")
  t <- x$tab
  i <- seq_len(nrow(t))
  tv <- !is.null(x$tv)
  if (tv) {
    op <- graphics::par(mfrow = c(2L, 1L))
    on.exit(graphics::par(op), add = TRUE)
  }
  ys <- c(t$lam, t$c * t$mu)
  d <- .opslines(c(i, i), ys,
             rep(c("arrival rate", "capacity c mu"), each = length(i)),
             .pmain(main, "Arrivals and staffing"), "Period", "Rate",
             pal = pal, type = "s", ...)
  if (!tv) return(invisible(d))
  e <- .pgrp(x$tv$t, x$tv$pd, rep("P(delay)", nrow(x$tv)),
             "Probability of delay over the cycle", "Time", "P(delay)",
             pal = pal, type = "l", ref = if (x$by == "pw") x$tgt, ...)
  invisible(list(staff = d, delay = e))
}

#' @rdname opsplot
#' @export
plot.erlcmp <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "erlcmp", c("tab", "curve"))
  op <- graphics::par(mfrow = c(2L, 1L))
  on.exit(graphics::par(op), add = TRUE)
  d <- .opslines(x$curve$t, x$curve$pd, x$curve$rule,
             .pmain(main, "Probability of delay by rule"), "Time",
             "P(delay)", pal = pal, type = "l", ref = x$tgt, ...)
  b <- .pbars(x$tab$pdmax, x$tab$rule, "Largest probability of delay",
              "P(delay)", pal = pal, ref = x$tgt)
  invisible(list(curve = d, max = b))
}

#' @rdname opsplot
#' @export
plot.rotcov <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "rotcov", "how")
  h <- 0:167
  .pgrp(h, x$how, rep("on duty", 168L),
        .pmain(main, "Officers on duty by hour of week"), "Hour of week",
        "Officers", pal = pal, type = "s", ...)
}

#' @rdname opsplot
#' @export
plot.shmin <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "shmin", c("cov", "dem"))
  h <- seq_along(x$cov) - 1
  .opslines(c(h, h), c(x$cov, x$dem),
        rep(c("cover", "demand"), each = length(h)),
        .pmain(main, "Cover and demand by hour"), "Hour", "Staff",
        pal = pal, type = "s", ...)
}

#' @rdname opsplot
#' @export
plot.howprf <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "howprf", "tab")
  m <- t(matrix(x$tab$mean, 24L,
                dimnames = list(0:23, unique(x$tab$day))))
  .pmat(m, .pmain(main, "Mean events by hour of week"), "Hour", "",
        pal = pal, ...)
}

#' @rdname opsplot
#' @export
plot.hwfc <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "hwfc", c("y", "fit", "fc"))
  n <- length(x$y)
  f <- length(x$fit)
  h <- nrow(x$fc)
  xs <- c(seq_len(n), seq_len(f) + n - f, n + seq_len(h))
  g <- c(rep("observed", n), rep("fitted", f), rep("forecast", h))
  lo <- c(rep(NA_real_, n + f), x$fc$lo)
  hi <- c(rep(NA_real_, n + f), x$fc$hi)
  ys <- c(x$y, x$fit, x$fc$fit)
  .opslines(xs, ys, g, .pmain(main, "Holt-Winters forecast"), "Time", "",
        pal = pal, lo = lo, hi = hi, type = "l", ...)
}

#' @rdname opsplot
#' @export
plot.fcroll <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "fcroll", "tab")
  t <- x$tab
  .opslines(t$h, t$mae, t$mthd, .pmain(main, "Mean absolute error by horizon"),
        "Horizon", "MAE", pal = pal, ...)
}

#' @rdname opsplot
#' @export
plot.trfgr <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "trfgr", c("tab", "dat"))
  d <- x$dat
  st <- utils::head(x$tab$grp[!is.na(x$tab$b)], 6L)
  xs <- ys <- numeric(0)
  g <- character(0)
  for (u in st) {
    i <- d$grp == u & !is.na(d$aadt) & d$aadt > 0
    yr <- d$year[i]
    o <- order(yr)
    b <- x$tab$b[x$tab$grp == u]
    a0 <- mean(log(d$aadt[i])) - b * mean(yr)
    xs <- c(xs, yr[o], yr[o])
    ys <- c(ys, d$aadt[i][o], exp(a0 + b * yr[o]))
    g <- c(g, rep(u, sum(i)), rep(paste(u, "trend"), sum(i)))
  }
  .opslines(xs, ys, g, .pmain(main, "Volume by year"), "Year", "AADT",
        pal = pal, ...)
}

#' @rdname opsplot
#' @export
plot.crtrt <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "crtrt", c("rate", "expo", "rc"))
  pp <- (x$rc - x$ra - 1 / (2 * x$expo)) / sqrt(x$ra / x$expo)
  pp <- pp[is.finite(pp)][1L]
  xs <- ys <- numeric(0)
  g <- character(0)
  for (u in unique(x$grp)) {
    ra <- x$ra[x$grp == u][1L]
    m <- exp(seq(log(min(x$expo)), log(max(x$expo)), length.out = 60L))
    xs <- c(xs, m)
    ys <- c(ys, ra + pp * sqrt(ra / m) + 1 / (2 * m))
    g <- c(g, rep(paste("critical", u), 60L))
  }
  cl <- .pcols(length(unique(g)), NULL, pal)
  op <- .ppar(mar = c(4.2, 4.6, 3,
                     if (length(unique(g)) > 1L) min(16, 4 + 0.42 *
                       max(nchar(unique(g)))) else 1))
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(xs), .prange(ys, x$rate),
        .pmain(main, "Crash rate and critical rate"), "Exposure", "Rate", ...)
  for (j in seq_along(unique(g))) {
    w <- g == unique(g)[j]
    graphics::lines(xs[w], ys[w], col = cl[j], lwd = 2, lty = j)
  }
  graphics::points(x$expo, x$rate, pch = ifelse(x$flag, 19, 1))
  if (length(unique(g)) > 1L) {
    .pkey("topleft", unique(g), cl, lty = seq_along(unique(g)),
          inset = c(1.02, 0), xpd = TRUE)
  }
  invisible(list(curve = data.frame(x = xs, series = g, y = ys,
                                    stringsAsFactors = FALSE),
                 sites = data.frame(expo = x$expo, rate = x$rate,
                                    flag = x$flag)))
}

#' @rdname opsplot
#' @export
plot.ebsafe <- function(x, ..., main = NULL, pal = NULL) {
  .pck(x, "ebsafe", "tab")
  t <- x$tab
  i <- seq_len(nrow(t))
  if (!is.null(x$theta)) {
    .opslines(c(i, i), c(t$lam, t$xa),
          rep(c("expected without treatment", "observed"), each = nrow(t)),
          .pmain(main, "Expected and observed collisions after"), "Site",
          "Collisions", pal = pal, ...)
  } else {
    .opslines(c(i, i, i), c(t$eb, t$obs, t$pred),
          rep(c("EB estimate", "observed", "predicted"), each = nrow(t)),
          .pmain(main, "Empirical Bayes estimates"), "Site", "Collisions",
          pal = pal, ...)
  }
}


#' Several series drawn as .pgrp() draws them, with the key outside the
#' frame on the right (a wider right margin), so no line runs under it;
#' one series is .pgrp() itself. Returns the drawn data.
#' @noRd
.opslines <- function(x, y, g, main, xlab, ylab, pal = NULL, type = "o",
                      ref = NULL, lo = NULL, hi = NULL, ...) {
  g <- factor(g, levels = unique(g))
  k <- nlevels(g)
  if (k < 2L) {
    return(.pgrp(x, y, as.character(g), main, xlab, ylab, pal = pal,
                 type = type, ref = ref, lo = lo, hi = hi, ...))
  }
  cl <- .pcols(k, NULL, pal)
  op <- .ppar(mar = c(4.2, 4.6, 3, min(16, 4 + 0.42 * max(nchar(levels(g))))))
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(x), .prange(y, lo, hi, ref), main, xlab, ylab, ...)
  if (!is.null(ref)) graphics::abline(h = ref, lty = 2, col = "#636363")
  for (i in seq_len(k)) {
    s <- which(g == levels(g)[i])
    if (!is.null(lo)) {
      w <- s[is.finite(lo[s]) & is.finite(hi[s])]
      if (length(w)) {
        graphics::polygon(c(x[w], rev(x[w])), c(lo[w], rev(hi[w])),
                          col = grDevices::adjustcolor(cl[i], 0.2),
                          border = NA)
      }
    }
    graphics::lines(x[s], y[s], type = type, col = cl[i], lty = i,
                    pch = if (type == "o") .ppch(i) else NA, lwd = 2)
  }
  .pkey("topleft", levels(g), cl, lty = seq_len(k),
        pch = if (type == "o") .ppch(seq_len(k)) else NA,
        inset = c(1.02, 0), xpd = TRUE)
  d <- data.frame(x = x, series = as.character(g), y = y,
                  stringsAsFactors = FALSE)
  if (!is.null(lo)) {
    d$lo <- lo
    d$hi <- hi
  }
  invisible(d)
}
