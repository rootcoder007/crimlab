#' Lorenz and funnel plots
#'
#' `plotlrnz()` draws the Lorenz curve of a total spread over units: the
#' cumulative share of the total held by the cumulative share of units,
#' smallest first, against the line of equality, with the Gini coefficient
#' (from [cconc()]) in the title. `plotfnl()` draws a funnel plot
#' (Spiegelhalter 2005): each area's ratio of observed to expected counts
#' against its expected count, with exact Poisson control limits around
#' `target`; areas outside the outer limits are drawn in a second colour
#' and a second shape, and labelled when `area` is given.
#'
#' @details With the \eqn{n} values sorted, \eqn{x_{(1)} \le \dots \le
#'   x_{(n)}}{x_(1) <= ... <= x_(n)}, the Lorenz curve joins the origin to
#'   the points \deqn{\Big(\frac{i}{n}, \; \frac{\sum_{j \le i}
#'   x_{(j)}}{\sum_j x_{(j)}}\Big), \quad i = 1, \dots, n;}{(i / n, sum_(j
#'   <= i) x_(j) / sum_j x_(j)), i = 1, ..., n;} it lies on the diagonal
#'   when every unit holds the same and bows below it as the total
#'   concentrates in fewer units (Lorenz 1905). A curve that hugs the
#'   lower right means a few units (places, people) account for most of
#'   the total.
#'
#'   The funnel limits at expected count \eqn{E} and level \eqn{p} are
#'   the Poisson quantiles \eqn{q_{(1-p)/2}} and \eqn{q_{(1+p)/2}} of a count
#'   with mean `target` \eqn{E}, divided by \eqn{E}; they are drawn through
#'   the areas' own expected counts. An area with either count missing is
#'   dropped whole. An area outside the limits is one to look at, not one
#'   shown to perform worse: expected counts rest on a model, and with many
#'   areas some fall outside by chance (one in twenty outside 95 per cent
#'   limits).
#'
#'   Notation: \eqn{O_a} and \eqn{E_a} the observed and expected counts
#'   of area \eqn{a}, \eqn{\theta}{theta} = `target`, \eqn{q_u(\mu)}{q_u(mu)}
#'   the smallest \eqn{k} with \eqn{P(\mathrm{Poisson}(\mu) \le k) \ge
#'   u}{P(Poisson(mu) <= k) >= u} (`qpois()`). Area \eqn{a} is `outside`
#'   when \eqn{O_a / E_a < q_{(1-p)/2}(\theta E_a) / E_a}{O_a / E_a <
#'   q_((1-p)/2)(theta E_a) / E_a} or \eqn{O_a / E_a > q_{(1+p)/2}(\theta
#'   E_a) / E_a}{O_a / E_a > q_((1+p)/2)(theta E_a) / E_a}, \eqn{p} the
#'   largest of `lvls` (strict inequalities: an area on a limit is
#'   inside). Algorithm: one sort; the limits are step functions of
#'   \eqn{E}, evaluated at the distinct expected counts only, with no
#'   interpolation or continuity correction. Assumptions: counts Poisson
#'   with the expected counts known; with overdispersion more areas fall
#'   outside than the levels say, and no adjustment for it is made.
#'
#' @param x For `plotlrnz()`, non-negative values, one per unit, or a data
#'   frame with columns `pop` and `share` (a Lorenz curve already computed,
#'   such as `lorenz` of [cconc()]).
#' @param obs,expd Observed and expected counts, one per area; `expd` positive.
#' @param area `NULL` or a label per area.
#' @param lvls The levels of the control limits: probabilities strictly
#'   between 0 and 1. Default `c(0.95, 0.998)`.
#' @param target The ratio expected under no excess: one positive number,
#'   1 by default.
#' @inheritParams itsreg
#' @param main `NULL` (a default title) or one string.
#' @param col `NULL` (the palette) or colours.
#' @param pal `NULL` (the session palette, see [plotopt()]) or a palette
#'   name for [blpal()].
#' @return Invisibly, the data drawn: for `plotlrnz()` the curve (`pop`,
#'   `share`) from the origin, with the Gini as attribute `gini` (`NA` for
#'   a curve given as a frame); for `plotfnl()` a data frame with `area`,
#'   `observed`, `expected`, `ratio` and `outside` (beyond the outer limits).
#' @references
#'   Lorenz, M. O. (1905). Methods of measuring the concentration of
#'   wealth. *Publications of the American Statistical Association*,
#'   9(70), 209-219. \doi{10.1080/15225437.1905.10503443}
#'
#'   Spiegelhalter, D. J. (2005). Funnel plots for comparing
#'   institutional performance. *Statistics in Medicine*, 24(8), 1185-1202.
#'   \doi{10.1002/sim.1970}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' plotlrnz(c(0, 0, 1, 1, 2, 3, 8, 25))
#' plotfnl(obs = c(4, 20, 50, 2), expd = c(5, 22, 40, 20),
#'         area = c("a", "b", "c", "d"))
#' @export
plotlrnz <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  if (is.data.frame(x)) {
    d <- .plz(x)
    g <- NA_real_
  } else {
    r <- .pcc(x, "plotlrnz")
    d <- r[["lorenz"]]
    g <- r[["stat"]][["gini"]]
  }
  cl <- .pcols(1L, col, pal, "plotlrnz")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(c(0, 1), c(0, 1), .pmain(main, if (is.na(g)) "Lorenz curve" else
    sprintf("Lorenz curve (Gini %.3f)", g), "plotlrnz"),
    "Cumulative share of units, smallest first",
    "Cumulative share of the total", ...)
  graphics::abline(0, 1, col = "#636363", lty = 2)
  graphics::lines(d[["pop"]], d[["share"]], col = cl, lwd = 2.2)
  attr(d, "gini") <- g
  invisible(d)
}

#' @rdname plotlrnz
#' @export
plotfnl <- function(obs, expd, area = NULL, lvls = c(0.95, 0.998),
                    target = 1, ..., main = NULL, col = NULL, pal = NULL) {
  k <- .pfchk(obs, expd, area, lvls, target)
  obs <- k$obs
  expd <- k$expd
  keep <- k$keep
  lv <- k$lv
  # the limits are drawn through the areas' own expected counts
  e <- sort(unique(expd))
  lim <- function(p, at) {
    a <- (1 - p) / 2
    cbind(stats::qpois(a, target * at) / at,
          stats::qpois(1 - a, target * at) / at)
  }
  ratio <- obs / expd
  ob <- lim(max(lv), expd)
  out <- ratio < ob[, 1L] | ratio > ob[, 2L]
  cl <- .pcols(2L, col, if (is.null(pal) && is.null(col)) "diverging" else
    pal, "plotfnl")
  cl <- c(cl[1L], cl[length(cl)])
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  bands <- lapply(lv, lim, at = e)
  .pfrm(.prange(e), .prange(ratio, unlist(bands), target),
          .pmain(main, "Funnel plot", "plotfnl"), "Expected count",
          "Observed / expected", ...)
  graphics::abline(h = target, col = "#636363")
  for (i in seq_along(lv)) {
    graphics::matlines(e, bands[[i]], col = "#636363",
                       lty = if (i == length(lv)) 1 else 2)
  }
  graphics::points(expd, ratio, pch = ifelse(out, 17, 19),
                   col = cl[out + 1L], cex = 1.3)
  if (!is.null(area) && any(out)) {
    graphics::text(expd[out], ratio[out], as.character(area[keep])[out],
                   pos = 3, cex = 0.75)
  }
  invisible(data.frame(
    area = if (is.null(area)) NA_character_ else as.character(area[keep]),
    observed = obs, expected = expd, ratio = ratio, outside = out,
    stringsAsFactors = FALSE
  ))
}

#' Distributions by group: ridgelines, distribution functions, violins,
#' hexagonal bins and concentration curves
#'
#' Plots of many values, split by a group. `plotrdg()` stacks a kernel
#' density per group (a ridgeline plot); `plotcdfs()` overlays the
#' empirical distribution functions; `plotvln()` draws a violin per group
#' with its median and quartiles; `plothex()` counts two variables in
#' hexagonal bins, shaded by count; `plotgain()` overlays the
#' concentration (Lorenz) curves of the groups with their Gini coefficients.
#'
#' The ridgelines and violins draw the kernel density estimate of
#' [stats::density()] with its default Gaussian kernel, \deqn{\hat f(x) =
#' \frac{1}{n h} \sum_{i=1}^n K\Big(\frac{x - x_i}{h}\Big),}{f(x) = sum_i
#' K((x - x_i) / h) / (n h),} with \eqn{h} the bandwidth `bw` and \eqn{K}
#' the standard normal density (Silverman 1986); a smaller `bw` shows more
#' bumps, some of them noise. The distribution functions are the
#' empirical \eqn{\hat F(x) = \#\{i : x_i \le x\} / n}{F(x) = #{i : x_i <=
#' x} / n}: the share of values at or below \eqn{x}. Hexagonal binning
#' (Carr et al. 1987) counts the points in each cell of a hexagonal grid,
#' which shows where points pile up when a scatter plot would be a solid blot.
#'
#' Notation: values \eqn{x_i} in groups \eqn{g} (in order of first
#' appearance; values that are not finite left out). Algorithm: the
#' densities are those of [stats::density()] on its grid of 512 points
#' (closed form, no iteration; a rule such as `"sj"` solves its own
#' equation), each group with its own bandwidth when `bw` is a rule; the
#' ridgelines are stacked at a step of 0.7 times the tallest density.
#' Assumptions: the kernel density is a smoothed description; its bumps
#' and tails depend on `bw`, and it spills beyond the range of the data.
#'
#' @param x Numbers (non-negative for `plotgain()`).
#' @param y For `plothex()`, numbers, one per value of `x`.
#' @param grp `NULL` (one group) or a group per value of `x`.
#' @param bw The kernel bandwidth: one positive number or a rule known to
#'   [stats::density()] (`"nrd0"`, `"nrd"`, `"ucv"`, `"bcv"`, `"sj"`,
#'   `"sj-ste"`, `"sj-dpi"`). Default `"nrd0"`.
#' @param bins The number of hexagons across: one whole number from 2 to
#'   500, 30 by default.
#' @inheritParams plotlrnz
#' @return Invisibly, a data frame of what was drawn: `grp`, `x` and `y`
#'   (the density, or the share at or below), for `plotvln()` with the
#'   quartiles as attribute `summary`; for `plothex()` the hexagon centres
#'   `x`, `y` and `count`, by row of hexagons and then column; for
#'   `plotgain()` `grp`, `pop` and `share`, with the Gini per group as
#'   attribute `gini`. Values that are not finite are left out.
#' @references
#'   Silverman, B. W. (1986). *Density Estimation for Statistics and Data
#'   Analysis*. Chapman and Hall, London. Reissued by Routledge (2018).
#'   \doi{10.1201/9781315140919}
#'
#'   Carr, D. B., Littlefield, R. J., Nicholson, W. L. and Littlefield, J.
#'   S. (1987). Scatterplot matrix techniques for large N. *Journal of the
#'   American Statistical Association*, 82(398), 424-436.
#'   \doi{10.2307/2289444}
#' @seealso [cconc()] for the Gini coefficient and its interval.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- c(rnorm(100), rnorm(100, 2))
#' g <- rep(c("a", "b"), each = 100)
#' plotrdg(x, g)
#' plotcdfs(x, g)
#' plotvln(x, g)
#' plothex(x, x + rnorm(200), bins = 10)
#' plotgain(rexp(200), g)
#' @export
plotrdg <- function(x, grp = NULL, bw = "nrd0", ..., main = NULL,
                    col = NULL, pal = NULL) {
  d <- .pxg(x, grp, "plotrdg")
  .pbw(bw, "plotrdg")
  lv <- levels(d$grp)
  out <- do.call(rbind, lapply(lv, function(g) {
    v <- d$x[d$grp == g]
    if (length(v) < 2L) {
      return(NULL)
    }
    k <- .pdens(v, bw)
    data.frame(grp = g, x = k$x, y = k$y, stringsAsFactors = FALSE)
  }))
  if (is.null(out)) {
    stop("plotrdg: no group has two values.", call. = FALSE)
  }
  cl <- .pcols(length(lv), col, pal, "plotrdg")
  op <- .ppar(mar = c(4.2, .plmar(lv), 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  top <- max(out$y)
  step <- 0.7 * top
  .pfrm(range(out$x), c(0, step * (length(lv) - 1L) + top),
          .pmain(main, "Distribution by group", "plotrdg"), "Value",
          yaxt = "n", ...)
  for (i in rev(seq_along(lv))) {
    s <- out[out$grp == lv[i], ]
    b <- step * (i - 1L)
    graphics::polygon(c(s$x, rev(s$x)), c(b + s$y, rep(b, nrow(s))),
                      col = grDevices::adjustcolor(cl[i], 0.5),
                      border = "white")
    graphics::lines(s$x, b + s$y, col = cl[i], lwd = 1.8, lty = i)
  }
  graphics::axis(2, at = step * (seq_along(lv) - 1L), labels = lv,
                 tick = FALSE)
  invisible(out)
}

#' @rdname plotrdg
#' @export
plotcdfs <- function(x, grp = NULL, ..., main = NULL, col = NULL,
                     pal = NULL) {
  d <- .pxg(x, grp, "plotcdfs")
  lv <- levels(d$grp)
  cl <- .pcols(length(lv), col, pal, "plotcdfs")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(range(d$x), c(0, 1),
          .pmain(main, "Empirical distribution functions", "plotcdfs"),
          "Value", "Share at or below", ...)
  out <- do.call(rbind, lapply(seq_along(lv), function(i) {
    v <- sort(d$x[d$grp == lv[i]])
    p <- seq_along(v) / length(v)
    graphics::lines(c(v[1L], v), c(0, p), type = "s", col = cl[i], lty = i,
                    lwd = 2)
    data.frame(grp = lv[i], x = v, y = p, stringsAsFactors = FALSE)
  }))
  if (length(lv) > 1L) .pkey("bottomright", lv, cl, lty = seq_along(lv))
  invisible(out)
}

#' @rdname plotrdg
#' @export
plotvln <- function(x, grp = NULL, bw = "nrd0", ..., main = NULL,
                    col = NULL, pal = NULL) {
  d <- .pxg(x, grp, "plotvln")
  .pbw(bw, "plotvln")
  lv <- levels(d$grp)
  cl <- .pcols(length(lv), col, pal, "plotvln")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(c(0.5, length(lv) + 0.5), range(d$x),
          .pmain(main, "Violins: density, median and quartiles", "plotvln"),
          "", "Value", xaxt = "n", ...)
  out <- NULL
  sm <- NULL
  for (i in seq_along(lv)) {
    v <- d$x[d$grp == lv[i]]
    q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE)
    sm <- rbind(sm, data.frame(grp = lv[i], median = q[2L], q1 = q[1L],
                               q3 = q[3L], stringsAsFactors = FALSE))
    if (length(v) >= 2L) {
      k <- .pdens(v, bw)
      w <- 0.42 * k$y / max(k$y)
      graphics::polygon(c(i - w, rev(i + w)), c(k$x, rev(k$x)),
                        col = grDevices::adjustcolor(cl[i], 0.5),
                        border = cl[i])
      out <- rbind(out, data.frame(grp = lv[i], x = k$x, y = k$y,
                                   stringsAsFactors = FALSE))
    }
    graphics::segments(i, q[1L], i, q[3L], lwd = 5, col = "#252525")
    graphics::points(i, q[2L], pch = 21, bg = "white", col = "#252525",
                     cex = 1.3)
  }
  graphics::axis(1, at = seq_along(lv), labels = lv, tick = FALSE)
  attr(out, "summary") <- sm
  invisible(out)
}

#' @rdname plotrdg
#' @export
plothex <- function(x, y, bins = 30L, ..., main = NULL, col = NULL,
                    pal = NULL) {
  .pxg(x, NULL, "plothex")
  if (!is.numeric(y) || length(y) != length(x)) {
    stop("plothex: `y` must be numbers, one per value of `x`.",
         call. = FALSE)
  }
  ok <- is.finite(x) & is.finite(y)
  x <- as.numeric(x[ok])
  y <- as.numeric(y[ok])
  if (length(x) < 2L) {
    stop("plothex: needs at least two points with both values.",
         call. = FALSE)
  }
  if (!.pnum1(bins, 2, 500, TRUE)) {
    stop("plothex: `bins` must be one whole number from 2 to 500.",
         call. = FALSE)
  }
  rx <- .prange(x)
  ry <- .prange(y)
  out <- .phex(x, y, bins, rx, ry)
  sh <- if (is.null(col)) {
    blpal(.palnm(if (is.null(pal)) "sequential" else pal, "plothex"), 9L)
  } else {
    .pcols(9L, col, NULL, "plothex")
  }
  lvl <- pmin(9L, 1L + floor(8 * (out$count - 1) /
                               max(1, max(out$count) - 1)))
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(rx, ry, .pmain(main, sprintf("Counts in hexagons (most: %d)",
                                       max(out$count)), "plothex"),
          "x", "y", ...)
  a <- seq(pi / 6, 2 * pi, by = pi / 3)
  hx <- cos(a) / sqrt(3) / bins * diff(rx)
  hy <- sin(a) / sqrt(3) / bins * diff(ry)
  for (i in seq_len(nrow(out))) {
    graphics::polygon(out$x[i] + hx, out$y[i] + hy, col = sh[lvl[i]],
                      border = NA)
  }
  invisible(out)
}

#' @rdname plotrdg
#' @export
plotgain <- function(x, grp = NULL, ..., main = NULL, col = NULL,
                     pal = NULL) {
  d <- .pxg(x, grp, "plotgain")
  if (any(d$x < 0)) {
    stop("plotgain: `x` must not be negative (a share of a total).",
         call. = FALSE)
  }
  lv <- levels(d$grp)
  cs <- lapply(lv, function(g) .pcc(d$x[d$grp == g], "plotgain"))
  gini <- stats::setNames(vapply(cs, function(r) r$stat[["gini"]], 1), lv)
  cl <- .pcols(length(lv), col, pal, "plotgain")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(c(0, 1), c(0, 1), .pmain(main, "Concentration curves",
                                   "plotgain"),
          "Cumulative share of units, smallest first",
          "Cumulative share of the total", ...)
  graphics::abline(0, 1, col = "#636363", lty = 2)
  out <- do.call(rbind, lapply(seq_along(lv), function(i) {
    l <- cs[[i]]$lorenz
    graphics::lines(l$pop, l$share, col = cl[i], lty = i, lwd = 2.2)
    data.frame(grp = lv[i], pop = l$pop, share = l$share,
               stringsAsFactors = FALSE)
  }))
  .pkey("topleft", sprintf("%s (Gini %.3f)", lv, gini), cl,
        lty = seq_along(lv))
  attr(out, "gini") <- gini
  invisible(out)
}

#' Many series over time: calendar, horizon, small-multiple and bump charts
#'
#' `plotcal()` draws daily values as a calendar: one row of weeks per year,
#' each day a cell shaded by its value. `plothrz()` draws a horizon chart:
#' each series' distance from its own median, folded into `bands` bands of
#' darkening shade, blue above and red below, one row per series.
#' `plotmult()` draws each series in its own panel on a shared scale (small
#' multiples). `plotbump()` draws the rank of each series in each period
#' (a bump chart).
#'
#' The horizon chart (Heer, Kong and Agrawala 2009) plots \eqn{d_t = y_t -
#' \mathrm{median}(y)}{d_t = y_t - median(y)} of each series; with \eqn{D}
#' the largest \eqn{|d_t|} over all series, each band covers \eqn{D /}
#' `bands` and `band` is \eqn{\lceil |d_t| \, \mathrm{bands} / D
#' \rceil}{ceiling(|d_t| bands / D)}, so the darkest shade marks the
#' largest distances. The calendar shades each day by its value in nine
#' equal steps between the least value \eqn{m} and the greatest \eqn{M}:
#' shade \eqn{1 + \min(8, \lfloor 9 (y - m) / (M - m) \rfloor)}{1 +
#' min(8, floor(9 (y - m) / (M - m)))}, the greatest value in the ninth
#' step with the others of the top ninth.
#' The week of a date is \eqn{\lfloor (\delta + u_1 - 1) / 7
#' \rfloor}{floor((delta + u_1 - 1) / 7)}, \eqn{\delta}{delta} the days
#' since 1 January and \eqn{u_1} the ISO weekday (1 for Monday) of 1
#' January: weeks start on Monday and week 0 holds 1 January.
#' `plotbump()` ranks within each period with ties given the smallest
#' rank (`rank(ties.method = "min")`); `plothrz()` takes the median of
#' each series over its finite values. Nothing is estimated or iterated.
#'
#' @param x For `plotcal()`, dates (or text `as.Date()` reads), one per
#'   value of `y`.
#' @param y Numbers.
#' @param prd The period of each value: numbers, dates, a factor or text
#'   (in order of first appearance).
#' @param grp `NULL` (one series) or the series of each value; required by
#'   `plotbump()`.
#' @param bands The number of bands: one whole number from 1 to 6, 3 by default.
#' @param desc `TRUE` (the default) to rank the largest value first.
#' @inheritParams plotlrnz
#' @return Invisibly, a data frame of what was drawn: for `plotcal()` the
#'   `date`, `year`, `week`, `wday` (1 for Monday) and `y`; for the others
#'   `grp`, `prd` and `y`, with `band` (`plothrz()`) or `rank` (`plotbump()`).
#' @references Heer, J., Kong, N. and Agrawala, M. (2009). Sizing the
#'   horizon: the effects of chart size and layering on the graphical
#'   perception of time series visualizations. *Proceedings of the SIGCHI
#'   Conference on Human Factors in Computing Systems*, 1303-1312.
#'   \doi{10.1145/1518701.1518897}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' days <- seq(as.Date("2024-01-01"), as.Date("2024-03-31"), by = "day")
#' plotcal(days, seq_along(days) %% 7)
#' d <- expand.grid(year = 2015:2020, area = c("n", "s", "e"))
#' d$v <- c(1:6, 6:1, rep(3, 6))
#' plothrz(d$v, d$year, d$area, bands = 2)
#' plotmult(d$v, d$year, d$area)
#' plotbump(d$v, d$year, d$area)
#' @export
plotcal <- function(x, y, ..., main = NULL, col = NULL, pal = NULL) {
  dt <- .pcdate(x, y)
  ok <- !is.na(dt)
  d <- data.frame(date = dt[ok], y = as.numeric(y[ok]))
  d$year <- as.integer(format(d$date, "%Y"))
  d$wday <- as.integer(format(d$date, "%u"))
  j1 <- as.Date(paste0(d$year, "-01-01"))
  d$week <- as.integer((as.numeric(d$date - j1) +
                          as.integer(format(j1, "%u")) - 1) %/% 7)
  yrs <- sort(unique(d$year))
  sh <- if (is.null(col)) {
    blpal(.palnm(if (is.null(pal)) "sequential" else pal, "plotcal"), 9L)
  } else {
    .pcols(9L, col, NULL, "plotcal")
  }
  r <- .prange(d$y)
  lvl <- .calsh(d$y)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(c(0, 54), c(0, 8 * length(yrs)), type = "n", axes = FALSE,
                 xlab = "", ylab = "", main = "", ...)
  for (i in seq_along(yrs)) {
    s <- d$year == yrs[i]
    top <- 8 * (length(yrs) - i + 1L)
    graphics::rect(d$week[s], top - d$wday[s], d$week[s] + 0.92,
                   top - d$wday[s] + 0.92,
                   col = ifelse(is.na(lvl[s]), "#E0E0E0", sh[lvl[s]]),
                   border = NA)
    graphics::text(-0.5, top - 4, yrs[i], adj = 1, xpd = NA, cex = 0.85)
  }
  graphics::axis(1, at = seq(0, 52, by = 13),
                 labels = c("Jan", "Apr", "Jul", "Oct", "Dec"), tick = FALSE)
  graphics::title(main = .pmain(main, sprintf(
    "Daily values, %s to %s (darker is higher)", format(r[1L]),
    format(r[2L])
  ), "plotcal"), font.main = 2, cex.main = 1.05)
  invisible(d[, c("date", "year", "week", "wday", "y")])
}

#' @rdname plotcal
#' @export
plothrz <- function(y, prd, grp = NULL, bands = 3L, ..., main = NULL,
                    col = NULL, pal = NULL) {
  d <- .pser(y, prd, grp, "plothrz")
  if (!.pnum1(bands, 1, 6, TRUE)) {
    stop("plothrz: `bands` must be one whole number from 1 to 6.",
         call. = FALSE)
  }
  lv <- levels(d$grp)
  d$dev <- d$y - stats::ave(d$y, d$grp, FUN = function(v) {
    stats::median(v, na.rm = TRUE)
  })
  # deviations or periods whose spread overflows a double cannot be drawn
  # (the bands' arithmetic would meet Inf - Inf)
  if (any(is.infinite(d$dev)) ||
        !is.finite(diff(range(d$pos, na.rm = TRUE)))) {
    stop("plothrz: the values or the periods are too far apart: their ",
         "spread overflows.", call. = FALSE)
  }
  top <- max(abs(d$dev[is.finite(d$dev)]), 0)
  if (top == 0) top <- 1
  bw <- top / bands
  up <- blpal("sequential", bands + 1L)[-1L]
  dn <- grDevices::colorRampPalette(c("#FBD5CC", "#B2182B"))(bands)
  op <- .ppar(mar = c(4.2, .plmar(lv), 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(range(d$pos), c(0, length(lv)), type = "n", yaxt = "n",
                 xlab = "Period", ylab = "", main = "", ...)
  for (i in seq_along(lv)) {
    s <- d[d$grp == lv[i] & is.finite(d$dev), ]
    b0 <- length(lv) - i
    for (b in seq_len(bands)) {
      v <- pmin(pmax(abs(s$dev) - (b - 1) * bw, 0), bw) / bw * 0.9
      graphics::polygon(c(s$pos, rev(s$pos)),
                        b0 + c(ifelse(s$dev > 0, v, 0), rep(0, nrow(s))),
                        border = NA, col = up[b])
      graphics::polygon(c(s$pos, rev(s$pos)),
                        b0 + c(ifelse(s$dev < 0, v, 0), rep(0, nrow(s))),
                        border = NA, col = dn[b], density = 40)
    }
  }
  graphics::axis(2, at = length(lv) - seq_along(lv) + 0.45, labels = lv,
                 tick = FALSE)
  graphics::title(main = .pmain(main, sprintf(paste0(
    "Distance from each series' median, %d bands (above solid, below ",
    "hatched)"), bands), "plothrz"), font.main = 2, cex.main = 1)
  d$band <- pmin(bands, ceiling(abs(d$dev) / bw))
  invisible(d[, c("grp", "prd", "y", "band")])
}

#' @rdname plotcal
#' @export
plotmult <- function(y, prd, grp = NULL, ..., main = NULL, col = NULL,
                     pal = NULL) {
  d <- .pser(y, prd, grp, "plotmult")
  lv <- levels(d$grp)
  cl <- .pcols(length(lv), col, pal, "plotmult")
  main <- .pmain(main, "", "plotmult")
  op <- .ppanels(length(lv))
  on.exit(graphics::par(op), add = TRUE)
  yl <- .prange(d$y)
  for (i in seq_along(lv)) {
    s <- d[d$grp == lv[i], ]
    .pfrm(range(d$pos), yl, lv[i], ...)
    graphics::lines(s$pos, s$y, col = cl[i], lwd = 2, type = "o", pch = 19)
  }
  if (nzchar(main)) graphics::mtext(main, side = 3, line = -1.2, outer = TRUE)
  invisible(d[, c("grp", "prd", "y")])
}

#' @rdname plotcal
#' @export
plotbump <- function(y, prd, grp, desc = TRUE, ..., main = NULL, col = NULL,
                     pal = NULL) {
  d <- .pser(y, prd, grp, "plotbump")
  if (!isTRUE(desc) && !isFALSE(desc)) {
    stop("plotbump: `desc` must be TRUE or FALSE.", call. = FALSE)
  }
  d$rank <- stats::ave(if (desc) -d$y else d$y, d$pos, FUN = function(v) {
    rank(v, ties.method = "min")
  })
  lv <- levels(d$grp)
  cl <- .pcols(length(lv), col, pal, "plotbump")
  op <- .ppar(mar = c(4.2, 4.6, 3, 6))
  on.exit(graphics::par(op), add = TRUE)
  nr <- max(d$rank, na.rm = TRUE)
  .pfrm(range(d$pos), c(nr + 0.5, 0.5),
          .pmain(main, "Ranks over time", "plotbump"), "Period", "Rank",
          yaxt = "n", ...)
  graphics::axis(2, at = seq_len(nr), tick = FALSE)
  for (i in seq_along(lv)) {
    s <- d[d$grp == lv[i], ]
    graphics::lines(s$pos, s$rank, col = cl[i], lwd = 3, lty = i)
    graphics::points(s$pos, s$rank, pch = 20 + (i - 1L) %% 5L, bg = cl[i],
                     col = "white", cex = 1.4)
    graphics::text(s$pos[nrow(s)], s$rank[nrow(s)], lv[i], pos = 4,
                   xpd = NA, cex = 0.8, col = cl[i])
  }
  invisible(d[, c("grp", "prd", "y", "rank")])
}

#' Event studies for several outcomes in one grid
#'
#' Draws the event-study path of each result in a named list, one panel
#' each, as `plot()` draws one: estimates by time since adoption with their
#' intervals, before adoption in open circles and after in filled ones.
#' In each panel the horizontal axis is the event time `t` (periods
#' relative to adoption) and the vertical axis the estimate `est` with its
#' interval `lo` to `hi`, all taken from that result's event-study table.
#'
#' @param x A named list of results of [evtst()] or [stgdid()].
#' @param ... Passed to the base-graphics call that draws each panel;
#'   `style = "stata"` draws hollow points joined by a line with dashed
#'   intervals, in place of open points before adoption and filled ones after.
#' @param main `NULL` or one string, an overall title.
#' @param col,pal As for [plotlrnz()].
#' @return Invisibly, a data frame of the points drawn: `panel`, `t`, `est`,
#'   `lo` and `hi`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
#' i <- match(d$town, LETTERS)
#' first <- rep(c(2019, 2021, NA), each = 4)
#' d$first <- first[i]
#' d$rate <- 30 + i + 0.5 * (d$year - 2015) -
#'   4 * (!is.na(d$first) & d$year >= d$first) + sin(seq_len(120))
#' d$cases <- d$rate / 2 + cos(seq_len(120))
#' plotevgrid(list(
#'   Rate = evtst(d$rate, d$town, d$year, d$first, leads = 3, lags = 3),
#'   Cases = evtst(d$cases, d$town, d$year, d$first, leads = 3, lags = 3)
#' ))
#' @export
plotevgrid <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  if (!.pevok(x)) {
    stop("plotevgrid: `x` must be a named list of evtst or stgdid results.",
         call. = FALSE)
  }
  main <- .pmain(main, "", "plotevgrid")
  .pcols(2L, col, pal, "plotevgrid")
  op <- .ppanels(length(x))
  on.exit(graphics::par(op), add = TRUE)
  out <- do.call(rbind, lapply(names(x), function(k) {
    e <- .pev(x[[k]])
    r <- .ppath(e$evtm, e$est, e$lo, e$hi, k, "Periods since adoption",
                "Effect", col, pal, ...)
    cbind(panel = k, r, stringsAsFactors = FALSE)
  }))
  if (nzchar(main)) graphics::mtext(main, side = 3, line = -1.2, outer = TRUE)
  invisible(out)
}

#' Outcome by adoption cohort
#'
#' The mean outcome of each adoption cohort by time since its adoption,
#' smoothed by a moving average and scaled to 1 in the period before
#' adoption: a look, before any model, at whether the cohorts moved together
#' before the policy. The period before adoption is shaded.
#'
#' A cohort is the units first treated in the same period. Its mean in a
#' period is over its units observed then; the moving average is over that
#' period and the `ma - 1` periods before it in which the cohort is
#' observed, so the first `ma - 1` periods of a cohort have no value. With
#' \eqn{g} the cohort's first period and \eqn{\bar y_{g,t}}{ybar_g,t} the
#' smoothed mean, the point drawn at \eqn{e = t - g} periods since
#' adoption is \deqn{v_{g,e} = \bar y_{g,t} / \bar y_{g,g-1}}{v_g,e = ybar_g,t
#' / ybar_g,g-1} with `norm`, and \eqn{\bar y_{g,t}}{ybar_g,t} without it.
#' With `norm`, a cohort whose period before adoption is not in the
#' window, or is 0, has no values. Paths that already part before
#' adoption warn that a difference-in-differences comparison of these
#' cohorts rests on a weak parallel-trends assumption; paths that move
#' together do not prove it.
#'
#' Notation and algorithm: units \eqn{i} observed at periods \eqn{t} with
#' outcome \eqn{y_{it}}{y_it} and first treated period \eqn{g_i}; cohort
#' \eqn{g} is \eqn{\{i : g_i = g\}}{{i : g_i = g}}, its raw mean at
#' \eqn{t} is over its units observed at \eqn{t}, the smoothed mean the
#' plain average of the raw means of that period and the `ma - 1`
#' periods before it in which the cohort is observed, and only \eqn{e =
#' t - g} inside `win` is kept. Rows with a missing or non-finite value
#' are dropped; never-treated units are not drawn. The assumption a
#' difference-in-differences on these cohorts needs is parallel trends:
#' the plot shows the observed paths, not the untreated counterfactual
#' after adoption.
#'
#' @param y The outcome: numbers, one per row, for `plotcoh()`.
#' @param unit,time The unit and the period of each row; `time` numbers.
#' @param first The period the unit of each row is first treated, `NA` for
#'   a unit never treated (those are not drawn).
#' @param win The periods before and after adoption to show: two whole
#'   numbers, the first -1 or below and the second 0 or above. Default
#'   `c(-12, 12)`.
#' @param ma The periods in the moving average: a whole number from 1 (no
#'   smoothing) to 100, 3 by default.
#' @param norm `TRUE` (the default) to divide each cohort by its value in
#'   the period before adoption.
#' @inheritParams plotlrnz
#' @inheritParams qntreg
#' @return Invisibly, a data frame of the points drawn: `cohort`, `evtm`
#'   (periods since adoption) and `value`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- expand.grid(year = 2012:2024, town = LETTERS[1:12])
#' i <- match(d$town, LETTERS)
#' d$first <- rep(c(2018, 2021, NA), each = 4)[i]
#' d$rate <- 30 + i + 0.5 * (d$year - 2012) + sin(seq_len(156)) -
#'   4 * (!is.na(d$first) & d$year >= d$first)
#' plotcoh(d$rate, d$town, d$year, d$first, win = c(-4, 3), ma = 1)
#' @export
plotcoh <- function(y, unit, time, first, win = c(-12, 12), ma = 3,
                    norm = TRUE, ..., main = NULL, col = NULL, pal = NULL) {
  .pcohck(y, unit, time, first, win, ma, norm)
  ok <- is.finite(y) & !is.na(unit) & is.finite(time) & is.finite(first)
  co <- sort(unique(first[ok]))
  if (!length(co)) {
    stop("plotcoh: no unit is ever treated (`first` has no period).",
         call. = FALSE)
  }
  d <- do.call(rbind, lapply(co, function(g) {
    k <- ok & first == g
    .pcohrow(y[k], time[k], g, win, ma, norm)
  }))
  if (!any(is.finite(d$value))) {
    stop("plotcoh: no cohort has a value in the window (with `norm`, the ",
         "period before adoption must be in it and not 0).", call. = FALSE)
  }
  main <- .pmain(main, "Outcome by adoption cohort", "plotcoh")
  cl <- .pcols(length(co), col, pal, "plotcoh")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(.prange(d$evtm), .prange(d$value), main, "Periods since adoption",
        if (norm) "Mean outcome (1 = period before adoption)" else
          "Mean outcome", ...)
  u <- graphics::par("usr")
  graphics::rect(-1.5, u[3L], -0.5, u[4L], border = NA,
                 col = grDevices::adjustcolor("#9A9A9A", 0.25))
  for (i in seq_along(co)) {
    s <- d[d$cohort == co[i], , drop = FALSE]
    graphics::lines(s$evtm, s$value, col = cl[i], lty = i, lwd = 2)
  }
  .pkey("bottomleft", paste("Adopted at", co), cl, lty = seq_along(co))
  graphics::box()
  invisible(d)
}

# ---- checks and computations for the helpers --------------------------------

#' `x` and `grp` checked for the plots of a variable by group.
#' @noRd
.pxg <- function(x, grp, fn) {
  if (!is.numeric(x) || is.object(x)) {
    stop(fn, ": `x` must be a numeric vector.", call. = FALSE)
  }
  if (is.null(grp)) grp <- rep("all", length(x))
  if (length(grp) != length(x)) {
    stop(fn, ": `grp` must have one entry per value of `x`.", call. = FALSE)
  }
  d <- data.frame(x = as.numeric(x), grp = as.character(grp),
                  stringsAsFactors = FALSE)
  d <- d[is.finite(d$x) & !is.na(d$grp), , drop = FALSE]
  if (nrow(d) < 2L) {
    stop(fn, ": `x` needs at least two finite values.", call. = FALSE)
  }
  # past 1e300 the axis and the densities' ranges overflow
  if (any(abs(d$x) > 1e300)) {
    stop(fn, ": `x` must be numbers at most 1e300 in size.", call. = FALSE)
  }
  d$grp <- factor(d$grp, levels = unique(d$grp))
  d
}

#' The bandwidth `bw` checked: the name of a rule or one positive number.
#' @noRd
.pbw <- function(bw, fn) {
  rules <- c("nrd0", "nrd", "ucv", "bcv", "sj", "sj-ste", "sj-dpi")
  ok <- if (is.character(bw)) {
    length(bw) == 1L && !is.na(bw) && bw %in% rules
  } else {
    is.numeric(bw) && length(bw) == 1L && is.finite(bw) && bw > 0
  }
  if (!ok) {
    stop(fn, ": `bw` must be one positive number or one of ",
         toString(rules), ".", call. = FALSE)
  }
  invisible(bw)
}

#' stats::density(x, bw, adjust, kernel, weights, n, from, to, cut) by the
#' compiled kernel of the command line's plotrdg() and plotvln(): a list of
#' the points x, the densities y, the bandwidth bw, the points n of the FFT
#' grid and warn, TRUE when a ucv or bcv minimum is at one end of its range.
#' from and to NA: not given. An unknown rule or kernel is an error.
#' @noRd
.dens <- function(x, bw = "nrd0", adjust = 1, kernel = "gaussian",
                  weights = NULL, n = 512L, from = NA, to = NA, cut = 3) {
  rs <- c("nrd0", "nrd", "ucv", "bcv", "sj-ste", "sj-dpi", "sj")
  ks <- c("gaussian", "epanechnikov", "rectangular", "triangular",
          "biweight", "cosine", "optcosine")
  rule <- if (is.character(bw)) c(1:6, 5L)[match(tolower(bw), rs)] else 0L
  if (!is.null(weights)) weights <- as.double(weights)
  .Call(C_clab_r_dens, as.double(x), weights,
        as.integer(c(rule, match(kernel, ks) - 1L, n)),
        as.double(c(if (is.character(bw)) 0 else bw, adjust, cut, from, to)))
}

#' the density of one group for plotrdg() and plotvln(): the compiled kernel,
#' so R, the command line and the other languages draw the same curve on
#' every version of R, with the warning bw.ucv() and bw.bcv() give and a
#' refusal in the words of stats::density(), under no other name
#' @noRd
.pdens <- function(v, bw) {
  s <- diff(range(v))
  # a spread of subnormal size, or one that overflows, has no bandwidth
  if (!is.finite(s) || (s > 0 && s < 1e-290)) {
    fn <- .clwho()
    .ckstop(if (is.null(fn)) "crimlab" else fn,
            "the values' spread is out of the range a density is found on")
  }
  k <- tryCatch(.dens(v, bw = bw), error = function(e) {
    stop(sub("^dens: ", "", conditionMessage(e)), call. = FALSE)
  })
  if (k$warn) {
    warning("minimum occurred at one end of the range", call. = FALSE)
  }
  k
}

#' the Lorenz curve and Gini of non-negative values, from the compiled core
#' @noRd
.pcc <- function(x, fn) {
  ok <- is.numeric(x) && !is.object(x)
  # the total too must be a number: values near 1e308 add up to Inf
  if (!ok || !length(x) || !all(is.finite(x) & x >= 0) ||
        !(sum(x) > 0 && is.finite(sum(x)))) {
    stop(fn, ": `x` must be finite values from 0 with a positive, finite ",
         "total.", call. = FALSE)
  }
  cconc(as.numeric(x), nsim = 0)
}

#' The columns pop and share of a frame for plotlrnz(), checked and ordered.
#' @noRd
.plz <- function(d) {
  if (!all(c("pop", "share") %in% names(d))) {
    stop("plotlrnz: a frame `x` needs the columns pop and share.",
         call. = FALSE)
  }
  d <- d[order(d$pop, d$share), c("pop", "share"), drop = FALSE]
  v <- c(d$pop, d$share)
  if (!nrow(d) || anyNA(v) || any(v < 0 | v > 1) || any(diff(d$share) < 0)) {
    stop("plotlrnz: `x` must be a Lorenz curve: shares in [0, 1], ",
         "non-decreasing.", call. = FALSE)
  }
  if (d$pop[1L] != 0 || d$share[1L] != 0) {
    d <- rbind(data.frame(pop = 0, share = 0), d)
  }
  rownames(d) <- NULL
  d
}

#' The hexagonal bin of each point.
#' @noRd
.phex <- function(x, y, bins, rx, ry) {
  as.data.frame(.Call(C_clab_r_svk, "phex",
                      list(x = x, y = y, bins = bins, rx = rx, ry = ry)))
}

.pser <- function(y, prd, grp, fn) {
  if (!is.numeric(y) || is.object(y)) {
    stop(fn, ": `y` must be a numeric vector.", call. = FALSE)
  }
  if (is.null(grp)) grp <- rep("series", length(y))
  if (length(prd) != length(y) || length(grp) != length(y)) {
    stop(fn, ": `prd` and `grp` must have one entry per value of `y`.",
         call. = FALSE)
  }
  d <- data.frame(grp = as.character(grp), prd = prd, y = as.numeric(y),
                  stringsAsFactors = FALSE)
  d <- d[!is.na(d$grp) & !is.na(d$prd), , drop = FALSE]
  if (!nrow(d)) {
    stop(fn, ": no value has both a period and a series.", call. = FALSE)
  }
  d$grp <- factor(d$grp, levels = unique(d$grp))
  d$pos <- if (is.numeric(d$prd) || inherits(d$prd, "Date")) {
    as.numeric(d$prd)
  } else if (is.factor(d$prd)) {
    as.integer(d$prd)
  } else {
    match(d$prd, unique(d$prd))
  }
  # an infinite period has no place on the axis (and a hatched polygon
  # out to it is never finished drawing)
  if (!all(is.finite(d$pos))) {
    stop(fn, ": `prd` must be finite periods.", call. = FALSE)
  }
  d[order(d$grp, d$pos), , drop = FALSE]
}

#' the checked inputs of plotfnl(): areas missing either count dropped
#' plotfnl(): NULL, or a label per area
#' @noRd
.pfarea <- function(area, n) {
  if (!is.null(area) && !(is.atomic(area) && length(area) == n)) {
    stop("plotfnl: `area` must have one label per area.", call. = FALSE)
  }
}

#' The arguments of plotfnl() checked.
#' @noRd
.pfchk <- function(obs, expd, area, lvls, target) {
  for (a in list(list(obs, "obs"), list(expd, "expd"), list(lvls, "lvls"))) {
    if (!is.numeric(a[[1L]])) {
      stop("plotfnl: `", a[[2L]], "` must be numbers.", call. = FALSE)
    }
  }
  n <- length(obs)
  if (n != length(expd) || !n) {
    stop("plotfnl: `obs` and `expd` must be the same length, from 1.",
         call. = FALSE)
  }
  .pfarea(area, n)
  keep <- !is.na(obs) & !is.na(expd)
  obs <- as.numeric(obs[keep])
  expd <- as.numeric(expd[keep])
  if (any(c(!length(obs), !is.finite(c(obs, expd)), obs < 0, expd <= 0))) {
    stop("plotfnl: the counts must be finite, `obs` from 0 and `expd` ",
         "positive.", call. = FALSE)
  }
  if (any(c(!length(lvls), is.na(lvls), lvls <= 0, lvls >= 1))) {
    stop("plotfnl: `lvls` must be probabilities strictly between 0 and 1.",
         call. = FALSE)
  }
  if (!.pnum1(target, .Machine$double.xmin)) {
    stop("plotfnl: `target` must be one positive number.", call. = FALSE)
  }
  list(obs = obs, expd = expd, keep = keep, lv = sort(as.numeric(lvls)))
}

#' a named list of event studies
#' @noRd
.pevok <- function(x) {
  ok <- c(is.list(x), !is.object(x), length(x) > 0L, !is.null(names(x)))
  all(ok) && all(nzchar(names(x)), vapply(x, inherits, NA,
                                          c("evtst", "stgdid")))
}

#' The arguments of plotcoh() checked.
#' @noRd
.pcohck <- function(y, unit, time, first, win, ma, norm) {
  n <- length(y)
  if (!is.numeric(y) || is.object(y) || !n) {
    stop("plotcoh: `y` must be a numeric vector.", call. = FALSE)
  }
  if (length(unit) != n || length(time) != n || length(first) != n) {
    stop("plotcoh: `unit`, `time` and `first` must have one entry per ",
         "value of `y`.", call. = FALSE)
  }
  if (!is.numeric(time) || !is.numeric(first)) {
    stop("plotcoh: `time` and `first` must be numbers.", call. = FALSE)
  }
  .pcohopt(win, ma, norm)
}

#' the window, the moving average and the scaling
#' @noRd
.pcohopt <- function(win, ma, norm) {
  if (!is.numeric(win) || length(win) != 2L || anyNA(win) ||
        any(win != round(win)) || win[1L] > -1 || win[2L] < 0) {
    stop("plotcoh: `win` must be two whole numbers, the first -1 or below ",
         "and the second 0 or above.", call. = FALSE)
  }
  if (!.pnum1(ma, 1, 100, TRUE)) {
    stop("plotcoh: `ma` must be one whole number from 1 to 100.",
         call. = FALSE)
  }
  if (!isTRUE(norm) && !isFALSE(norm)) {
    stop("plotcoh: `norm` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(NULL)
}

#' one cohort: its mean by period, smoothed, by periods since adoption
#' @noRd
.pcohrow <- function(y, time, g, win, ma, norm) {
  f <- factor(time)
  r <- .Call(C_clab_r_svk, "pcohrow",
             list(y = as.double(y), f = as.integer(f),
                  lev = as.numeric(levels(f)), g = g, win = win, ma = ma,
                  norm = norm))
  data.frame(cohort = rep(g, length(r$evtm)), evtm = r$evtm,
             value = r$value)
}

.calsh <- function(y) {
  .Call(C_clab_r_svk, "calsh", list(y = as.double(y)))
}

#' plotcal()'s x as dates, one per value of the numbers y, from the year 1
#' to 9999 (the ones format() and as.Date() read back).
#' @noRd
.pcdate <- function(x, y) {
  # before R 4.3 a number needs the origin given; text and dates ignore it
  dt <- tryCatch(as.Date(x, origin = "1970-01-01"), error = function(e) NULL)
  if (is.null(dt) || !is.numeric(y) || length(dt) != length(y) ||
        anyNA(dt[!is.na(x)])) {
    stop("plotcal: `x` must be dates, one per value of the numbers `y`.",
         call. = FALSE)
  }
  if (any(as.numeric(dt) < -719162 | as.numeric(dt) > 2932896, na.rm = TRUE)) {
    stop("plotcal: `x` must be dates from the year 1 to 9999.", call. = FALSE)
  }
  dt
}
