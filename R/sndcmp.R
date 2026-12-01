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
#' and runs the inner loop again with them. The arithmetic follows the
#' authors' program step by step (the thresholds 0.001 and 0.999 of the
#' weights, the fits at every `jump`-th point joined by straight lines,
#' the running sums of the moving averages), so the components equal
#' those of [stats::stl()] to rounding error. As there, the defaults are
#' \eqn{n_l} the least odd number from \eqn{n_p}, \eqn{n_t} the least odd
#' number from \eqn{1.5 n_p / (1 - 1.5 / n_s)}, \eqn{n_i = 2} and \eqn{n_o
#' = 0}, or \eqn{n_i = 1} and \eqn{n_o = 15} with `robust`, jumps of a
#' tenth of each span, and spans raised to 3 and to the next odd number.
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

#' The sum of each row of a matrix, its columns added one at a time in
#' their order: the order in which the authors' program adds the terms,
#' which rowSums() does not keep.
#' @noRd
.sdsum <- function(m) {
  a <- numeric(nrow(m))
  for (k in seq_len(ncol(m))) a <- a + m[, k]
  a
}

#' Loess at the points xs of the series y (positions 1..n) over the
#' windows nl..nr (one width), span len, degree deg, robustness weights
#' rw or NULL: the authors' routine "est". NA where every weight is 0.
#' @noRd
.sdest <- function(y, len, deg, xs, nl, nr, rw) {
  n <- length(y)
  j <- outer(nl, 0:(nr[1L] - nl[1L]), `+`)
  h <- pmax(xs - nl, nr - xs)
  if (len > n) h <- h + (len - n) %/% 2
  r <- abs(j - xs)
  u <- r / h
  u <- u * u * u
  w <- 1 - u
  w <- w * w * w
  w[r <= h * 0.001] <- 1
  w[r > h * 0.999] <- 0
  if (!is.null(rw)) w <- rw[j] * w
  a <- .sdsum(w)
  ok <- a > 0
  w <- w / a
  if (deg > 0) {
    m <- .sdsum(w * j)
    b <- xs - m
    d <- j - m
    cc <- .sdsum(w * (d * d))
    k <- which(ok & h > 0 & sqrt(cc) > (n - 1) * 0.001)
    if (length(k)) {
      w[k, ] <- w[k, , drop = FALSE] *
        ((b[k] / cc[k]) * d[k, , drop = FALSE] + 1)
    }
  }
  ys <- .sdsum(w * y[j])
  ys[!ok] <- NA_real_
  ys
}

#' Loess smoothing of a series at every `jump`-th point, the rest by
#' straight lines between them: the authors' routine "ess".
#' @noRd
.sdess <- function(y, len, deg, jump, rw) {
  n <- length(y)
  if (n < 2L) return(y)
  nj <- min(jump, n - 1)
  at <- seq(1, n, by = nj)
  if (len >= n) {
    nl <- rep(1, length(at))
  } else {
    nl <- pmin(pmax(at - (len + 1) %/% 2 + 1, 1), n - len + 1)
  }
  nr <- if (len >= n) rep(n, length(at)) else nl + len - 1
  ys <- numeric(n)
  e <- .sdest(y, len, deg, at, nl, nr, rw)
  ys[at] <- ifelse(is.na(e), y[at], e)
  if (nj == 1) return(ys)
  k <- at[length(at)]
  if (length(at) > 1L) {
    a <- at[-length(at)]
    d <- (ys[a + nj] - ys[a]) / nj
    for (s in seq_len(nj - 1)) ys[a + s] <- ys[a] + d * s
  }
  if (k != n) {
    # the last point, over the window of the last fitted one
    m <- length(at)
    e <- .sdest(y, len, deg, n, nl[m], nr[m], rw)
    ys[n] <- if (is.na(e)) y[n] else e
    if (k != n - 1) {
      s <- seq_len(n - k - 1)
      ys[k + s] <- ys[k] + (ys[n] - ys[k]) / (n - k) * s
    }
  }
  ys
}

#' The smoothed cycle-subseries, each extended by one period at both
#' ends (n + 2 np values): the authors' routine "ss".
#' @noRd
.sdss <- function(y, np, ns, deg, jump, rw) {
  n <- length(y)
  out <- numeric(n + 2 * np)
  for (j in seq_len(np)) {
    i <- seq(j, n, by = np)
    k <- length(i)
    w3 <- if (!is.null(rw)) rw[i]
    mid <- .sdess(y[i], ns, deg, jump, w3)
    lo <- .sdest(y[i], ns, deg, 0, 1, min(ns, k), w3)
    hi <- .sdest(y[i], ns, deg, k + 1, max(1, k - ns + 1), k, w3)
    if (is.na(lo)) lo <- mid[1L]
    if (is.na(hi)) hi <- mid[k]
    out[seq(j, by = np, length.out = k + 2L)] <- c(lo, mid, hi)
  }
  out
}

#' The moving average of length len by a running sum, as the authors'
#' routine "ma" adds and drops one term at a time.
#' @noRd
.sdma <- function(x, len) {
  m <- length(x) - len + 1
  out <- numeric(m)
  v <- 0
  for (i in seq_len(len)) v <- v + x[i]
  out[1L] <- v / len
  for (j in seq_len(m - 1)) {
    v <- v + (x[len + j] - x[j])
    out[j + 1L] <- v / len
  }
  out
}

#' The authors' partial sort (Singleton's quicksort, stopped where the
#' order statistics at `ind` are settled), step for step as their
#' program runs it: the values of `a` rearranged. The program passes the
#' two middle positions in decreasing order for an even n, for which the
#' routine was not written, and the value it then leaves at the lower
#' one is not always that order statistic; the same steps here give the
#' same robustness weights as stats::stl().
#' @noRd
.sdpsort <- function(a, ind) {
  n <- length(a)
  if (n < 2L) return(a)
  sk <- list(il = integer(32L), iu = integer(32L), indl = integer(32L),
             indu = integer(32L))
  jl <- 1L
  ju <- length(ind)
  i <- 1L
  j <- n
  m <- 1L
  sk$indl[1L] <- 1L
  sk$indu[1L] <- ju
  st <- if (i < j) 2L else 1L
  repeat {
    if (st == 1L) {
      # the next stretch on the stack
      m <- m - 1L
      if (m < 1L) return(a)
      i <- sk$il[m]
      j <- sk$iu[m]
      jl <- sk$indl[m]
      ju <- sk$indu[m]
      if (jl <= ju) st <- if (j - i > 10L) 2L else 3L
    } else if (st == 2L) {
      # split the stretch i..j about the median of three
      a <- .sdmed3(a, i, j)
      q <- .sdpart(a, i, j, a[(i + j) %/% 2L])
      a <- q$a
      q <- .sdpush(sk, m, i, j, q$k, q$l, jl, ju, ind)
      sk <- q$sk
      i <- q$i
      j <- q$j
      jl <- q$jl
      ju <- q$ju
      m <- m + 1L
      st <- if (jl > ju) 1L else if (j - i > 10L) 2L else 3L
    } else if (i == 1L) {
      st <- if (i < j) 2L else 1L
    } else {
      # a short stretch: insertion sort
      a <- .sdins(a, i, j)
      st <- 1L
    }
  }
}

#' The median of three of .sdpsort(): a\[i\], a\[(i + j) %/% 2\] and a\[j\]
#' ordered in place, the median in the middle.
#' @keywords internal
#' @noRd
.sdmed3 <- function(a, i, j) {
  ij <- (i + j) %/% 2L
  t <- a[ij]
  if (a[i] > t) {
    a[ij] <- a[i]
    a[i] <- t
    t <- a[ij]
  }
  if (a[j] < t) {
    a[ij] <- a[j]
    a[j] <- t
    t <- a[ij]
    if (a[i] > t) {
      a[ij] <- a[i]
      a[i] <- t
    }
  }
  a
}

#' The split of .sdpsort() of the stretch i..j about `t`: the values
#' exchanged in place, and where the two scans met (`k`, `l`).
#' @keywords internal
#' @noRd
.sdpart <- function(a, i, j, t) {
  k <- i
  l <- j
  repeat {
    l <- l - 1L
    if (a[l] <= t) {
      tt <- a[l]
      repeat {
        k <- k + 1L
        if (a[k] >= t) break
      }
      if (k > l) break
      a[l] <- a[k]
      a[k] <- tt
    }
  }
  list(a = a, k = k, l = l)
}

#' The stack step of .sdpsort() after a split at `k`, `l`: the larger side
#' of i..j pushed at `m` with its share jl..ju of the wanted order
#' statistics `ind`, the smaller side kept as the stretch.
#' @keywords internal
#' @noRd
.sdpush <- function(sk, m, i, j, k, l, jl, ju, ind) {
  sk$indl[m] <- jl
  sk$indu[m] <- ju
  if (l - i <= j - k) {
    sk$il[m] <- k
    sk$iu[m] <- j
    j <- l
    while (jl <= ju && ind[ju] > j) ju <- ju - 1L
    if (jl <= ju) sk$indl[m] <- ju + 1L
  } else {
    sk$il[m] <- i
    sk$iu[m] <- l
    i <- k
    while (jl <= ju && ind[jl] < i) jl <- jl + 1L
    if (jl <= ju) sk$indu[m] <- jl - 1L
  }
  list(sk = sk, i = i, j = j, jl = jl, ju = ju)
}

#' The insertion sort of .sdpsort() of a short stretch from `i` to `j`.
#' @keywords internal
#' @noRd
.sdins <- function(a, i, j) {
  while (i < j) {
    t <- a[i + 1L]
    if (a[i] > t) {
      k <- i
      repeat {
        a[k + 1L] <- a[k]
        k <- k - 1L
        if (t >= a[k]) break
      }
      a[k + 1L] <- t
    }
    i <- i + 1L
  }
  a
}

#' The robustness weights from the fit: bisquare of the residual over six
#' times the median absolute residual (the mean of the two middle values
#' as .sdpsort() leaves them).
#' @noRd
.sdrw <- function(y, fit) {
  n <- length(y)
  r <- abs(y - fit)
  m <- n %/% 2L + 1L
  s <- .sdpsort(r, c(m, n - m + 1L))
  cm <- (s[m] + s[n - m + 1L]) * 3
  u <- r / cm
  w <- 1 - u * u
  w <- w * w
  w[r <= cm * 0.001] <- 1
  w[r > cm * 0.999] <- 0
  w
}

#' STL: the inner loop ni times within the outer loop no + 1 times.
#' @noRd
.sdstl <- function(y, p, periodic) {
  n <- length(y)
  np <- p[["np"]]
  tr <- numeric(n)
  se <- numeric(n)
  rw <- NULL
  for (k in 0:p[["no"]]) {
    for (it in seq_len(p[["ni"]])) {
      cs <- .sdss(y - tr, np, p[["ns"]], p[["sdeg"]], p[["sjump"]], rw)
      lp <- .sdma(.sdma(.sdma(cs, np), np), 3)
      lp <- .sdess(lp, p[["nl"]], p[["ldeg"]], p[["ljump"]], NULL)
      se <- cs[np + seq_len(n)] - lp
      tr <- .sdess(y - se, p[["nt"]], p[["tdeg"]], p[["tjump"]], rw)
    }
    if (k < p[["no"]]) rw <- .sdrw(y, tr + se)
  }
  if (is.null(rw)) rw <- rep(1, n)
  if (periodic) {
    pos <- (seq_len(n) - 1) %% np + 1
    se <- vapply(seq_len(np), function(k) mean(se[pos == k]), 0)[pos]
  }
  list(trend = tr, seasonal = se, rw = rw)
}
