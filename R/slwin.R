# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Sliding-window and peak-searching screening along a route
#'
#' Moves a window along one contiguous route (a road from one mile or
#' kilometre point to another), computes a screening measure in each
#' window from the positions of the collisions, and reports the window
#' that represents the route: the highest one (sliding window), or the
#' highest one whose measure is precise enough, with windows that grow
#' until one is (peak searching), the two methods of Highway Safety Manual
#' section 4.2.2.
#'
#' @section Windows:
#' Route \eqn{[a, b]}, window length \eqn{L}, increment \eqn{s}. Windows
#' start at \eqn{a, a + s, a + 2s, \dots}{a, a + s, a + 2s, ...} while their
#' end is before
#' \eqn{b}; the last window is \eqn{[b - L, b]} (the HSM shortens the last
#' increment so that the last window ends at the end of the route). A
#' route no longer than \eqn{L} is one window. A collision at position
#' \eqn{x} is in window \eqn{[l, h]} when \eqn{l \le x \le h}{l <= x <= h}, so
#' one on a
#' boundary counts in both windows. Peak searching (`meth = "peak"`) uses
#' windows of length \eqn{L, 2L, 3L, \dots}{L, 2L, 3L, ...} placed with
#' increment
#' \eqn{L} (the HSM's 0.1-mile windows, then 0.2-mile windows stepping
#' 0.1, ...), the last length being the route's; the first length at
#' which some window's coefficient of variation is at most `cv` decides,
#' and the window chosen is the one with the largest measure among those.
#'
#' @section Measures:
#' In each window: \eqn{n} collisions, \eqn{S = \sum w_j}{S = sum w_j} of their
#' weights (`w`, e.g. relative severity index costs, HSM table 4-17),
#' \eqn{\bar w = S/n}{wbar = S/n} (HSM eq. 4-47, the average RSI cost). With a
#' safety
#' performance function giving `spf` collisions per unit length over the
#' study period and overdispersion `k`, the predicted \eqn{P = }
#' `spf`\eqn{\times \ell}{ x len} for a window of length \eqn{\ell}{l}, the
#' empirical Bayes expected count and its variance
#' \deqn{v = \frac{1}{1 + kP},\quad E = vP + (1 - v)n,\quad
#'   \mathrm{Var}(E) = (1 - v)E,}{v = 1 / (1 + k P), E = v P + (1 - v) n,
#'   Var(E) = (1 - v) E,}
#' (HSM eq. 4-26, C-8, C-9), the excess \eqn{E - P} and its coefficient of
#' variation \eqn{\mathrm{CV} = \sqrt{\mathrm{Var}(E)}/(E - P)}{CV =
#' sqrt(Var(E))/(E - P)} (eq. 4-1;
#' `NA` when the excess is not positive; the variance of \eqn{P} is
#' ignored, as in the HSM's measure). When \eqn{k} of the SPF is per unit
#' length (\eqn{k = k_0/\ell}{k = k_0/l}, as in HSM eq. 10-7), give `kper =
#' TRUE`.
#' `stat` names the measure that ranks the windows.
#'
#' @section Assumptions and limits:
#' One route of one site type; the SPF rate is the same along the route
#' (a route with changing traffic should be split); collisions are
#' located without error. Only positions in \eqn{[a, b]} are allowed.
#' Windows on several routes, and windows bridging routes of different
#' types, are not formed: call once per route.
#'
#' Reproduces the windows of Highway Safety Manual (2010) Table 4-18
#' (mile points 1.2 to 2.0, 0.3-mile windows, 0.1-mile increments), the
#' window positions of the peak-searching example of section 4.2.2 (0.47
#' miles: last windows 0.37-0.47 and 0.27-0.47), and the RSI arithmetic of
#' window 1d of section 4.4.2 (1,635,700 / 11 = 148,700).
#'
#' @param pos Positions of the collisions on the route.
#' @param from,to The start and end of the route.
#' @param win The window length (the base length of peak searching).
#'   Default 0.1.
#' @param step The increment of the sliding window (default `win`).
#' @param w `NULL` (the default) for a weight of 1 per collision, or a
#'   weight per collision (a cost).
#' @param meth `"slide"` or `"peak"` (default `"slide"`).
#' @param spf `NULL` (the default) for no predicted count (then `pred`,
#'   `eb`, `excess` and `cv` are `NA`, and `"peak"` is refused), or
#'   the SPF's collisions per unit length over the study period.
#' @param k The overdispersion of the SPF: a number from 0, needed with
#'   `spf` (default `NULL`).
#' @param kper `TRUE` when `k` is per unit length (default `FALSE`).
#' @param cv The limiting coefficient of variation of peak searching
#'   (default 0.5).
#' @param stat The ranking measure: `"n"`, `"sum"`, `"mean"` or
#'   `"excess"`; by default `"excess"` with `spf`, else `"mean"` with `w`,
#'   else `"n"`.
#' @return A list of class `slwin`: `tab`, one row per window (`len`,
#'   `lo`, `hi`, `n`, `sum`, `mean`, `pred`, `eb`, `excess`, `cv`, `ok`,
#'   the last `TRUE` for windows eligible to represent the route); `best`,
#'   the row of the window chosen (`NA` when no window qualifies); `value`,
#'   its measure; `meth`, `stat`, `from`, `to`.
#' @references
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, volume 1, chapter 4,
#'   section 4.2.2 (sliding window and peak searching, pp. 4-15 to 4-18,
#'   equation 4-1) and section 4.4.2 sample problems (pp. 4-80 to 4-83,
#'   equations 4-47 and 4-48). AASHTO, Washington, DC.
#'   ISBN 978-1-56051-477-0.
#' @seealso [crtrt()], [ebsafe()], [pexcs()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- c(runif(20, 1.2, 2), runif(8, 1.45, 1.55))
#' slwin(x, 1.2, 2, win = 0.3, step = 0.1)
#' slwin(x, 1.2, 2, win = 0.1, meth = "peak", spf = 12, k = 0.2, cv = 0.5)
#' @export
slwin <- function(pos, from, to, win = 0.1, step = win, w = NULL,
                  meth = c("slide", "peak"), spf = NULL, k = NULL,
                  kper = FALSE, cv = 0.5, stat = NULL) {
  fn <- "slwin"
  meth <- match.arg(meth)
  .cknum(from, "from", fn)
  .cknum(to, "to", fn)
  if (to <= from) .ckstop(fn, "`to` must be after `from`")
  .cknum(win, "win", fn, positive = TRUE)
  .cknum(step, "step", fn, positive = TRUE)
  x <- if (length(pos)) as.vector(.cknum(pos, "pos", fn, scalar = FALSE)) else
    numeric()
  if (any(x < from | x > to)) {
    .ckstop(fn, "`pos` must lie between `from` and `to`")
  }
  if (!is.null(w)) {
    w <- as.vector(.cknum(w, "w", fn, scalar = FALSE, min = 0))
    if (length(w) != length(x)) {
      .ckstop(fn, "`w` must have one value per collision, %d", length(x))
    }
  }
  if (!is.null(spf)) {
    .cknum(spf, "spf", fn, positive = TRUE)
    if (is.null(k)) .ckstop(fn, "`k` is needed with `spf`")
    .cknum(k, "k", fn, min = 0)
  }
  .cknum(cv, "cv", fn, positive = TRUE)
  if (meth == "peak" && is.null(spf)) {
    .ckstop(fn, "peak searching needs `spf` and `k` (it tests the CV)")
  }
  if (is.null(stat)) {
    stat <- if (!is.null(spf)) "excess" else if (!is.null(w)) "mean" else "n"
  }
  stat <- match.arg(stat, c("n", "sum", "mean", "excess"))
  .slwin2(from, to, win, step, w, meth, spf, k, kper, cv, stat, fn, x)
}

#' @export
print.slwin <- function(x, ...) {
  cat("slwin:", if (x$meth == "slide") "sliding window" else
    "peak searching", "from", x$from, "to", x$to, "\n")
  print(format(x$tab, digits = 4), row.names = FALSE)
  if (is.na(x$best)) {
    cat("no window qualifies\n")
  } else {
    cat("route represented by window ", format(x$tab$lo[x$best]), "-",
        format(x$tab$hi[x$best]), ": ", x$stat, " = ",
        format(x$value, digits = 4), "\n", sep = "")
  }
  invisible(x)
}

#' @export
plot.slwin <- function(x, ...) {
  .pck(x, "slwin", "tab")
  t <- x$tab
  y <- t[[x$stat]]
  graphics::plot(NA, xlim = c(x$from, x$to), ylim = range(c(0, y),
                 na.rm = TRUE), xlab = "position", ylab = x$stat, ...)
  graphics::segments(t$lo, y, t$hi, y, col = ifelse(t$ok, "grey20",
                                                    "grey70"), lwd = 2)
  if (!is.na(x$best)) {
    graphics::segments(t$lo[x$best], y[x$best], t$hi[x$best], y[x$best],
                       col = "red", lwd = 4)
  }
  invisible(x)
}

#' slwin() from here on, split off to keep it short.
#' @noRd
.slwin2 <- function(from, to, win, step, w, meth, spf, k, kper, cv, stat, fn,
                    x) {
  if (stat == "excess" && is.null(spf)) .ckstop(fn, "`stat` excess needs `spf`")
  if (stat %in% c("sum", "mean") && is.null(w)) {
    .ckstop(fn, "`stat` %s needs `w`", stat)
  }
  if (is.null(w)) w <- rep(1, length(x))
  if (meth == "slide") {
    tab <- .slw(x, w, from, to, win, step, spf, k, kper)
    tab$ok <- !is.na(tab[[stat]])
  } else {
    tab <- NULL
    rl <- to - from
    j <- 1
    repeat {
      l <- min(j * win, rl)
      t <- .slw(x, w, from, to, l, win, spf, k, kper)
      t$ok <- !is.na(t$cv) & t$cv <= cv
      tab <- rbind(tab, t)
      if (any(t$ok) || l >= rl) break
      j <- j + 1
    }
  }
  v <- ifelse(tab$ok, tab[[stat]], -Inf)
  b <- if (any(tab$ok)) which.max(v) else NA_integer_
  structure(list(tab = tab, best = b, value = if (is.na(b)) NA_real_ else
    tab[[stat]][b], meth = meth, stat = stat, from = from, to = to),
    class = "slwin")
}

#' Windows of one length and their measures.
#' @noRd
.slw <- function(x, w, a, b, l, s, spf, k, kper) {
  e <- 1e-9 * (b - a)
  if (l >= b - a - e) {
    lo <- a
  } else {
    lo <- a + s * (0:floor((b - a) / s))
    lo <- c(lo[lo + l < b - e], b - l)
  }
  hi <- pmin(lo + l, b)
  len <- hi - lo
  n <- vapply(seq_along(lo), function(i) sum(x >= lo[i] & x <= hi[i]), 1)
  sm <- vapply(seq_along(lo), function(i) sum(w[x >= lo[i] & x <= hi[i]]), 1)
  mn <- ifelse(n > 0, sm / n, NA_real_)
  if (is.null(spf)) {
    p <- eb <- ex <- cvv <- rep(NA_real_, length(lo))
  } else {
    kk <- if (kper) k / len else k
    p <- spf * len
    v <- 1 / (1 + kk * p)
    eb <- v * p + (1 - v) * n
    ex <- eb - p
    cvv <- ifelse(ex > 0, sqrt((1 - v) * eb) / ex, NA_real_)
  }
  data.frame(len = len, lo = lo, hi = hi, n = n, sum = sm, mean = mn,
             pred = p, eb = eb, excess = ex, cv = cvv)
}
