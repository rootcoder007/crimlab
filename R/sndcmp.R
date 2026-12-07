#' Seasonal decomposition: classical and STL
#'
#' Splits a monthly, quarterly, weekly or daily series into a trend, a
#' seasonal part and a remainder, and returns the seasonal figure, the
#' seasonally adjusted series and the strength of the trend and of the
#' seasonality. `mthd = "classical"` is the decomposition by moving
#' averages, as [stats::decompose()]; `mthd = "stl"` is the seasonal-trend
#' decomposition by loess of Cleveland, Cleveland, McRae and Terpenning
#' (1990), as [stats::stl()], with its robust version for series with outliers.
#'
#' **Notation.** Values \eqn{y_t}, \eqn{t = 1, \dots, n}{t = 1, ..., n},
#' trend \eqn{T_t}, seasonal part \eqn{S_t}, remainder \eqn{R_t}.
#' **Assumptions.** The seasonal pattern repeats with a known period
#' (fixed, for the classical method and `ns = "periodic"`), the parts
#' combine additively (or multiplicatively), and the trend is smooth on
#' the scale of the spans; the decomposition is descriptive, with no
#' standard errors.
#'
#' **Classical.** With period \eqn{p} = `per`, the trend \eqn{T_t} is the
#' centred moving average of length \eqn{p} (for even \eqn{p}, of
#' \eqn{p + 1} terms with weights \eqn{1 / (2p)} at the two ends and
#' \eqn{1 / p} inside), missing for the first and the last
#' \eqn{\lfloor p / 2 \rfloor}{floor(p / 2)} values. The seasonal figure
#' is the mean of the detrended values \eqn{y_t - T_t} of each season,
#' less the mean of the \eqn{p} means (for `type = "mult"`, of \eqn{y_t /
#' T_t}, over their mean), and
#' \deqn{y_t = T_t + S_t + R_t \quad \textrm{or} \quad y_t = T_t S_t
#'   R_t.}{y_t = T_t + S_t + R_t or y_t = T_t S_t R_t.}
#'
#' **STL.** With the parameters named as in the paper (\eqn{n_p}{n_p} =
#' `per`, \eqn{n_s}{n_s} = `ns`, \eqn{n_t}{n_t} = `nt`, \eqn{n_l}{n_l} =
#' `nl`, \eqn{n_i}{n_i} = `ni`, \eqn{n_o}{n_o} = `no`), each pass of the
#' inner loop (their section 2.2) (1) detrends, \eqn{y - T}; (2) smooths
#' each cycle-subseries (the values of one season) by loess with span
#' \eqn{n_s} and degree `sdeg`, extended one period at each end; (3)
#' passes the result through moving averages of lengths \eqn{n_p},
#' \eqn{n_p} and 3 and a loess of span \eqn{n_l} and degree `ldeg`; (4)
#' takes the seasonal part as (2) less (3); (5) deseasonalises, \eqn{y -
#' S}; and (6) smooths that by loess with span \eqn{n_t} and degree `tdeg`
#' for the trend. Loess at \eqn{x} over the \eqn{q} nearest points
#' \eqn{x_j} fits a polynomial of degree 0 or 1 with the tricube weights
#' \deqn{w_j = \rho_j \Big(1 - \Big(\frac{|x_j - x|}{h}\Big)^3\Big)^3,}{w_j
#'   = rho_j (1 - (|x_j - x| / h)^3)^3,}
#' \eqn{h} the distance to the furthest of the \eqn{q} points, increased
#' by \eqn{\lfloor (q - n) / 2 \rfloor}{floor((q - n) / 2)} when the span
#' \eqn{q} exceeds the \eqn{n} points. Each pass of the outer loop sets
#' the robustness weights from the remainder \eqn{R = y - T - S},
#' \deqn{\rho_t = B\Big(\frac{|R_t|}{6\, \mathrm{median}|R|}\Big), \qquad
#'   B(u) = (1 - u^2)^2 \ (u < 1),}{rho_t = B(|R_t| / (6 median|R|)), B(u)
#'   = (1 - u^2)^2 for u < 1 and 0 otherwise,}
#' and runs the inner loop again with them. The fit is that of the
#' authors' program as [stats::stl()] runs it (the thresholds 0.001 and
#' 0.999 of the weights, the fits at every `jump`-th point joined by
#' straight lines, the running sums of the moving averages). As there,
#' the defaults are \eqn{n_l} the least odd number from \eqn{n_p},
#' \eqn{n_t} the least odd number from \eqn{1.5 n_p / (1 - 1.5 / n_s)},
#' \eqn{n_i = 2} and \eqn{n_o = 0}, or \eqn{n_i = 1} and \eqn{n_o = 15}
#' with `robust`, jumps of a tenth of each span, and spans raised to 3
#' and to the next odd number.
#' `ns = "periodic"` makes the seasonal part the same in every
#' cycle: the cycle-subseries are smoothed with a span of \eqn{10 n + 1}
#' and degree 0 and the seasonal values of each season replaced by their
#' mean. With `type = "mult"` the logarithm of the series is decomposed
#' and the parts are returned as factors.
#'
#' **Strength** (Wang, Smith and Hyndman 2006): with the variances taken
#' over the periods that have every part,
#' \deqn{F_T = \max\Big(0, 1 - \frac{\mathrm{Var}(R)}{\mathrm{Var}(T +
#'   R)}\Big), \qquad F_S = \max\Big(0, 1 -
#'   \frac{\mathrm{Var}(R)}{\mathrm{Var}(S + R)}\Big),}{F_T = max(0, 1 -
#'   Var(R) / Var(T + R)), F_S = max(0, 1 - Var(R) / Var(S + R)),}
#' on the logarithms of the parts for `type = "mult"`; `NA` when a
#' denominator is 0 (a constant series).
#'
#' Missing values: the classical method keeps them: the trend is missing
#' wherever its window holds one, and the seasonal figure averages the
#' detrended values that are left (a season with nothing left is an
#' error). With missing values at the ends only this is what
#' [stats::decompose()] gives; it refuses missing values inside the
#' series. STL refuses them (fill gaps first, for example with [kalfl()]).
#'
#' Errors: `y` not numbers; `per` not a whole number from 2; fewer than
#' two periods of values (classical) or not more than two (STL); `y` not
#' positive with `type = "mult"`; a span, a jump or a number of passes
#' that is not a whole number in its range; a degree other than 0 or 1;
#' `start` not a season from 1 to `per`.
#'
#' @param y The series, in period order: numbers, or a `ts` object, whose
#'   frequency and start then give `per` and `start`.
#' @param per The period \eqn{n_p}: the number of values in a cycle (12
#'   for months, 4 for quarters, 7 for days of the week), a whole number
#'   from 2; `NULL` (the default) takes the frequency of a `ts` `y` and is
#'   refused otherwise.
#' @param mthd `"classical"` (the default) or `"stl"`.
#' @param type `"add"` (the default) or `"mult"`.
#' @param ns The span \eqn{n_s} of the seasonal loess: `"periodic"` (the
#'   default) or a whole number, odd and at least 7 by the authors' advice.
#' @param nt,nl `NULL` (the defaults above), or the spans \eqn{n_t} of
#'   the trend and \eqn{n_l} of the low-pass loess: whole numbers from 1.
#' @param ni,no `NULL` (the defaults above), or the passes of the inner
#'   loop (from 1) and of the outer, robustness loop (from 0).
#' @param robust `TRUE` for the robust fit: sets the defaults of `ni` and
#'   `no`.
#' @param sdeg,tdeg,ldeg The degrees of the three loess fits: 0 or 1
#'   (`ldeg` defaults to `tdeg`).
#' @param sjump,tjump,ljump `NULL` (a tenth of the span, rounded up), or
#'   the three loess fits are computed at every that many points and
#'   joined by straight lines: whole numbers from 1 (1 fits every point).
#' @param start The season of the first value, from 1 to `per`; `NULL`:
#'   that of a `ts` `y`, else 1.
#' @return A list of class `sndcmp`: `comp`, a data frame with a row per
#'   period (`t`, `season`, `y`, `trend`, `seasonal`, `remainder` and
#'   `adjusted`, the series less, or over, its seasonal part); `figure`, a
#'   data frame of `season` and `effect` (the seasonal figure; for STL
#'   with a seasonal part that changes, its mean for each season);
#'   `strength`, a named vector (`trend`, `seasonal`); `rw`, the
#'   robustness weights of STL (`NULL` for the classical method); `par`,
#'   the named vector of the STL parameters used (`np`, `ns`, `nt`, `nl`,
#'   `ni`, `no`, `sdeg`, `tdeg`, `ldeg`, `sjump`, `tjump`, `ljump`; `NULL`
#'   for the classical method); `mthd`, `type` and `per`.
#' @references
#'   Cleveland, R. B., Cleveland, W. S., McRae, J. E. and Terpenning, I.
#'   (1990). STL: a seasonal-trend decomposition procedure based on loess.
#'   *Journal of Official Statistics*, 6(1), 3-73.
#'
#'   Kendall, M., Stuart, A. and Ord, J. K. (1983). *The Advanced Theory
#'   of Statistics*, vol. 3, 4th ed., chapter 46. Griffin, London.
#'
#'   Wang, X., Smith, K. and Hyndman, R. (2006). Characteristic-based
#'   clustering for time series data. *Data Mining and Knowledge
#'   Discovery*, 13(3), 335-364. \doi{10.1007/s10618-005-0039-x}
#' @seealso [trndrr()] for a test of seasonality and trend, [sarfc()] for
#'   a seasonal forecast, [kalfl()] to fill gaps before STL.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
#' d <- sndcmp(x, per = 4)
#' d$figure
#' d$strength
#' # STL of a monthly series, robust to its outliers
#' s <- sndcmp(log(AirPassengers), mthd = "stl", ns = 13, robust = TRUE)
#' head(s$comp)
#' op <- par(no.readonly = TRUE)
#' plot(s)
#' par(op)
#' @export
sndcmp <- function(y, per = NULL, mthd = c("classical", "stl"),
                   type = c("add", "mult"), ns = "periodic", nt = NULL,
                   nl = NULL, ni = NULL, no = NULL, robust = FALSE,
                   sdeg = 0, tdeg = 1, ldeg = tdeg, sjump = NULL,
                   tjump = NULL, ljump = NULL, start = NULL) {
  fn <- "sndcmp"
  mthd <- .ckmarg("mthd", fn)
  type <- .ckmarg("type", fn)
  if (stats::is.ts(y)) {
    if (is.null(per)) per <- stats::frequency(y)
    if (is.null(start)) start <- stats::cycle(y)[[1L]]
    y <- as.vector(y)
  }
  if (is.null(start)) start <- 1
  y <- .sdy(y, mthd, type, fn)
  per <- .cknum(per, "per", fn, min = 2, whole = TRUE)
  start <- .cknum(start, "start", fn, min = 1, max = per, whole = TRUE)
  n <- length(y)
  z <- if (type == "mult" && mthd == "stl") log(y) else y
  if (mthd == "classical") {
    if (sum(!is.na(y)) < 2 * per) {
      .ckstop(fn, "`y` must hold at least two periods of values, %d",
              2 * per)
    }
    r <- .sdcls(z, per, type == "mult", fn)
    pr <- NULL
  } else {
    if (n <= 2 * per) {
      .ckstop(fn, "`y` must hold more than two periods of values, %d",
              2 * per)
    }
    pr <- .sdpar(n, per, ns, nt, nl, ni, no, robust,
                 c(sdeg, tdeg, ldeg), list(sjump, tjump, ljump), fn)
    r <- .sdstl(z, pr, identical(ns, "periodic"))
    if (type == "mult") r[1:2] <- lapply(r[1:2], exp)
  }
  .sdout(y, r, per, start, type, mthd, pr)
}

#' @export
print.sndcmp <- function(x, ...) {
  cat("sndcmp: ", nrow(x[["comp"]]), " periods, period ", x[["per"]], ", ",
      if (x[["mthd"]] == "stl") "STL" else "classical",
      if (x[["type"]] == "mult") ", multiplicative" else ", additive",
      "\nstrength: trend ", format(signif(x[["strength"]][["trend"]], 4)),
      ", seasonal ", format(signif(x[["strength"]][["seasonal"]], 4)),
      "\nseasonal figure:\n", sep = "")
  f <- x[["figure"]]
  print(stats::setNames(signif(f[["effect"]], 5), f[["season"]]))
  invisible(x)
}

#' @rdname sndcmp
#' @param x A `sndcmp` result.
#' @param ... Passed to the base-graphics call that draws each panel.
#' @inheritParams plotlrnz
#' @details The plot draws four panels, the series, the trend, the
#'   seasonal part and the remainder, and returns the components drawn.
#' @export
plot.sndcmp <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "sndcmp", "comp")
  d <- x[["comp"]]
  cl <- .pcols(1L, col, pal)
  main <- .pmain(main, if (x[["mthd"]] == "stl") {
    "Seasonal decomposition (STL)"
  } else {
    "Seasonal decomposition"
  })
  op <- graphics::par(c("mfrow", "bg", "las", "cex", "mar", "mgp"))
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mfrow = c(4L, 1L))
  .ppar(mar = c(2.2, 4.6, 1.6, 1))
  nm <- c("y", "trend", "seasonal", "remainder")
  lb <- c("Series", "Trend", "Seasonal", "Remainder")
  for (k in 1:4) {
    v <- d[[nm[k]]]
    .pfrm(range(d[["t"]]), .prange(v), if (k == 1L) main else "", "",
          lb[k], ...)
    if (k == 4L) {
      graphics::abline(h = if (x[["type"]] == "mult") 1 else 0, lty = 2,
                       col = "#636363")
    }
    graphics::lines(d[["t"]], v, col = cl, lwd = 1.5,
                    type = if (k == 4L) "h" else "l")
  }
  invisible(d[c("t", nm)])
}

#' The series: numbers, missing values allowed for the classical method
#' only, positive for a multiplicative decomposition.
#' @noRd
.sdy <- function(y, mthd, type, fn) {
  if (mthd == "stl" || !is.numeric(y) || !anyNA(y)) {
    y <- .cknum(y, "y", fn, scalar = FALSE)
  } else if (any(is.infinite(y))) {
    .ckstop(fn, "`y` must be finite or missing")
  }
  y <- as.numeric(y)
  if (type == "mult" && any(y <= 0, na.rm = TRUE)) {
    .ckstop(fn, "`y` must be positive for type \"mult\"")
  }
  y
}

#' The result: the components, the figure and the strength.
#' @noRd
.sdout <- function(y, r, per, start, type, mthd, pr) {
  n <- length(y)
  mult <- type == "mult"
  tr <- r[["trend"]]
  se <- r[["seasonal"]]
  sn <- (seq_len(n) + start - 2) %% per + 1
  rem <- if (mult) y / se / tr else y - se - tr
  comp <- data.frame(
    t = seq_len(n), season = sn, y = y, trend = tr, seasonal = se,
    remainder = rem, adjusted = if (mult) y / se else y - se
  )
  fig <- vapply(seq_len(per), function(k) mean(se[sn == k]), 0)
  l <- if (mult) log else identity
  ok <- !is.na(rem) & !is.na(tr)
  st <- function(a) {
    v <- stats::var(l(a[ok]) + l(rem[ok]))
    if (sum(ok) < 2L || v <= 0) return(NA_real_)
    max(0, 1 - stats::var(l(rem[ok])) / v)
  }
  structure(
    list(comp = comp,
         figure = data.frame(season = seq_len(per), effect = fig),
         strength = c(trend = st(tr), seasonal = st(se)), rw = r[["rw"]],
         par = pr, mthd = mthd, type = type, per = per),
    class = "sndcmp"
  )
}

#' The classical decomposition, as stats::decompose() computes it: the
#' filter's terms are added in its order, the figure of season k is the
#' mean of the detrended values at k, k + p, ... (k the place in the
#' series, not the season's label).
#' @noRd
.sdcls <- function(y, p, mult, fn) {
  n <- length(y)
  f <- if (p %% 2 == 0) c(0.5, rep(1, p - 1), 0.5) / p else rep(1, p) / p
  o <- length(f) %/% 2
  tr <- rep(NA_real_, n)
  i <- seq_len(n - 2 * o) + o
  if (length(i)) {
    z <- numeric(length(i))
    for (j in seq_along(f)) z <- z + f[j] * y[i + o - j + 1L]
    tr[i] <- z
  }
  d <- if (mult) y / tr else y - tr
  pos <- (seq_len(n) - 1) %% p + 1
  fig <- vapply(seq_len(p), function(k) mean(d[pos == k], na.rm = TRUE), 0)
  if (anyNA(fig)) {
    .ckstop(fn, "a season has no value with a trend: too many are missing")
  }
  fig <- if (mult) fig / mean(fig) else fig - mean(fig)
  list(trend = tr, seasonal = fig[pos], rw = NULL)
}

#' One whole number of the STL parameters, from `lo`.
#' @noRd
.sdint <- function(v, what, lo, fn) {
  .cknum(v, what, fn, min = lo, max = .Machine$integer.max, whole = TRUE)
}

#' The STL parameters with the defaults of stats::stl(): every span at
#' least 3 and odd, and the jumps a tenth of the spans so adjusted.
#' @noRd
.sdpar <- function(n, np, ns, nt, nl, ni, no, robust, deg, jump, fn) {
  robust <- .ckflag(robust, "robust", fn)
  odd <- function(v) {
    v <- round(v)
    if (v %% 2 == 0) v + 1 else v
  }
  if (identical(ns, "periodic")) {
    ns <- 10 * n + 1
    deg[1L] <- 0
  } else if (is.character(ns)) {
    .ckstop(fn, "`ns` must be \"periodic\" or a whole number from 1")
  } else {
    ns <- .sdint(ns, "ns", 1, fn)
  }
  nm <- c("sdeg", "tdeg", "ldeg")
  for (k in 1:3) deg[k] <- .cknum(deg[k], nm[k], fn, min = 0, max = 1,
                                  whole = TRUE)
  nt <- if (is.null(nt)) {
    odd(ceiling(1.5 * np / (1 - 1.5 / ns)))
  } else {
    .sdint(nt, "nt", 1, fn)
  }
  nl <- if (is.null(nl)) odd(np) else .sdint(nl, "nl", 1, fn)
  ni <- if (is.null(ni)) 2 - robust else .sdint(ni, "ni", 1, fn)
  no <- if (is.null(no)) 15 * robust else .sdint(no, "no", 0, fn)
  w <- pmax(3, vapply(c(ns, nt, nl), odd, 0))
  jn <- c("sjump", "tjump", "ljump")
  jp <- vapply(1:3, function(k) {
    if (is.null(jump[[k]])) {
      max(1, ceiling(w[k] / 10))
    } else {
      .sdint(jump[[k]], jn[k], 1, fn)
    }
  }, 0)
  c(np = np, ns = w[1L], nt = w[2L], nl = w[3L], ni = ni, no = no,
    sdeg = deg[1L], tdeg = deg[2L], ldeg = deg[3L], sjump = jp[1L],
    tjump = jp[2L], ljump = jp[3L])
}

#' STL by stats::stl(), which runs the authors' program, with the
#' parameters of .sdpar(): the trend, the seasonal part and the
#' robustness weights (all 1 without the outer loop).
#' @noRd
.sdstl <- function(y, p, periodic) {
  z <- stats::stl(stats::ts(y, frequency = p[["np"]]),
                  if (periodic) "periodic" else p[["ns"]],
                  s.degree = p[["sdeg"]], t.window = p[["nt"]],
                  t.degree = p[["tdeg"]], l.window = p[["nl"]],
                  l.degree = p[["ldeg"]], s.jump = p[["sjump"]],
                  t.jump = p[["tjump"]], l.jump = p[["ljump"]],
                  inner = p[["ni"]], outer = p[["no"]])
  s <- z$time.series
  list(trend = as.numeric(s[, "trend"]),
       seasonal = as.numeric(s[, "seasonal"]), rw = z$weights)
}
