# Ratio and regression estimators of a total and a mean with a known (or
# phase-one) auxiliary total (Lohr 2010, ch. 4, 11, 12). The command line
# and the other languages compute the same in C++ (cli/jw6b.inc).

#' Ratio and regression estimators, one- and two-phase
#'
#' Estimates the total and the mean of a survey variable `y` with the help
#' of an auxiliary variable `x` whose population total `tx` is known (the
#' recorded offences of every division, the calls of every beat, last
#' year's census count): the ratio estimator, which scales the estimated
#' ratio \eqn{\hat B = \hat t_y / \hat t_x}{B = ty / tx} by `tx`, and the
#' regression estimator, which corrects the estimated total along the
#' fitted line. With `x1`, the auxiliary total is itself estimated from a
#' larger first-phase simple random sample (two-phase, or double,
#' sampling). Standard errors are by linearisation in the design of
#' [svymx()]: strata, first-stage units, weights and finite population
#' corrections.
#'
#' @section Notation:
#' Respondents \eqn{i = 1, \dots, n}{i = 1..n} with weights \eqn{w_i} (1
#' without `w`), values \eqn{y_i} and \eqn{x_i}; \eqn{\hat t_y = \sum_i w_i
#' y_i}{ty = sum w y}, \eqn{\hat t_x = \sum_i w_i x_i}{tx^ = sum w x},
#' \eqn{\hat N = \sum_i w_i}{N^ = sum w}; \eqn{t_x} (`tx`) the known
#' population total of \eqn{x} and \eqn{N} (`N`) the population size when
#' given. Estimands: the population total \eqn{t_y = \sum_{U} y}{t_y = sum
#' over the population of y}, the mean \eqn{t_y / N}, and the ratio
#' \eqn{B = t_y / t_x} or the population least-squares slope.
#'
#' @section Ratio estimator:
#' \deqn{\hat B = \frac{\hat t_y}{\hat t_x}, \qquad \hat t_{yr} = \hat B
#'   t_x, \qquad \hat{\bar y}_r = \hat t_{yr} / N,}{B = ty / tx^, t_yr = B
#'   tx, ybar_r = t_yr / N,}
#' with residuals \eqn{e_i = y_i - \hat B x_i}{e_i = y_i - B x_i}. The
#' variance is the design variance (below) of the total of the influence
#' values \eqn{u_i = w_i e_i t_x / \hat t_x}{u_i = w_i e_i tx / tx^} for
#' \eqn{\hat t_{yr}}{t_yr} and \eqn{u_i = w_i e_i / \hat t_x}{u_i = w_i e_i /
#' tx^} for \eqn{\hat B}{B}. In a simple random sample this is Lohr's
#' (2010) eq. 4.11, \eqn{\widehat V(\hat t_{yr}) = (1 - n/N) (t_x / \bar
#' x)^2 s_e^2 / n}{V(t_yr) = (1 - n/N) (tx / xbar)^2 se^2 / n}, the factor
#' \eqn{t_x / \hat t_x}{tx / tx^} included (eq. 4.9).
#'
#' @section Regression estimator:
#' With \eqn{\bar x_w = \hat t_x / \hat N}{xw = tx^ / N^}, \eqn{\bar y_w =
#' \hat t_y / \hat N}{yw = ty / N^},
#' \deqn{\hat B_1 = \frac{\sum_i w_i (x_i - \bar x_w)(y_i - \bar
#'   y_w)}{\sum_i w_i (x_i - \bar x_w)^2}, \quad \hat B_0 = \bar y_w - \hat
#'   B_1 \bar x_w, \quad \hat t_{y,reg} = \hat t_y + \hat B_0 (N - \hat N) +
#'   \hat B_1 (t_x - \hat t_x),}{B1 = sum w (x - xw)(y - yw) / sum w (x -
#'   xw)^2, B0 = yw - B1 xw, t_reg = ty + B0 (N - N^) + B1 (tx - tx^),}
#' \eqn{N} replaced by \eqn{\hat N}{N^} when not given (then the middle
#' term is 0). The residuals are \eqn{e_i = y_i - \hat B_0 - \hat B_1
#' x_i}{e_i = y_i - B0 - B1 x_i} and the influence values \eqn{u_i = w_i
#' e_i}{u_i = w_i e_i} for the total and \eqn{u_i = w_i (x_i - \bar x_w)
#' e_i / \sum_j w_j (x_j - \bar x_w)^2}{u_i = w_i (x_i - xw) e_i / sum w (x
#' - xw)^2} for the slope. In a simple random sample this is Lohr's eq.
#' 4.15 and 4.19 times \eqn{N}: \eqn{\hat{\bar y}_{reg} = \bar y + \hat B_1
#' (\bar x_U - \bar x)}{ybar_reg = ybar + B1 (xbar_U - xbar)}, with \eqn{(1 -
#' n/N) s_e^2 / n}, \eqn{s_e^2 = \sum e_i^2 / (n - 1)}{se^2 = sum e^2 / (n -
#' 1)} (the g-weights of the calibration form are not applied: this is the
#' residual form of eq. 4.19, which `survey::svyglm()` with `predict()`
#' does not give exactly).
#'
#' @section Design variance:
#' As in [svymx()]: \eqn{U_{hj}}{U_hj} the sum of the \eqn{u_i} of
#' first-stage unit \eqn{j} of stratum \eqn{h}, \eqn{n_h} the first-stage
#' units sampled there and \eqn{f_h = n_h / N_h}{f_h = n_h / N_h}
#' (\eqn{N_h} from `fpc`; 0 without it),
#' \deqn{\widehat V = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_j (U_{hj} -
#'   \bar U_h)^2,}{V = sum_h (1 - f_h) n_h / (n_h - 1) sum_j (U_hj -
#'   Ubar_h)^2,}
#' a stratum of one first-stage unit handled by `lonely` as in
#' [svymx()]; \eqn{d} = first-stage units less strata degrees of freedom.
#' Without `psu` every respondent is its own first-stage unit.
#'
#' @section Two-phase ratio estimator:
#' With `x1`, the \eqn{x} values of a first-phase simple random sample of
#' \eqn{n^{(1)}}{n1} units from \eqn{N}, and `y`, `x` those of a
#' simple random subsample of \eqn{n^{(2)}}{n2} of them (Lohr 2010,
#' section 12.3.1, eq. 12.9 and 12.11):
#' \deqn{\hat t^{(2)}_{yr} = \hat t^{(1)}_x \frac{\bar y^{(2)}}{\bar
#'   x^{(2)}}, \quad \widehat V = N^2 \left(1 - \frac{n^{(1)}}{N}\right)
#'   \frac{s_y^2}{n^{(1)}} + N^2 \left(1 - \frac{n^{(2)}}{n^{(1)}}\right)
#'   \frac{s_e^2}{n^{(2)}},}{t_yr = tx1 ybar2 / xbar2, V = N^2 (1 - n1/N)
#'   sy^2 / n1 + N^2 (1 - n2/n1) se^2 / n2,}
#' \eqn{\hat t^{(1)}_x = N \bar x^{(1)}}{tx1 = N xbar1}, \eqn{s_y^2} and
#' \eqn{s_e^2} on \eqn{n^{(2)} - 1}{n2 - 1} from the subsample, \eqn{e_i
#' = y_i - \hat B x_i}{e_i = y_i - B x_i}; \eqn{d = n^{(2)} - 1}{d = n2 -
#' 1}. Only simple random sampling at both phases is done, and only the
#' ratio form: the standard error of \eqn{\hat B}{B} itself is not given
#' (`NA`).
#'
#' Intervals are \eqn{\hat\theta \pm t_{1 - \alpha/2, d} \sqrt{\widehat
#' V}}{theta +/- t(1 - alpha/2, d) sqrt(V)}. Lohr (2010) uses 1.96; with
#' many degrees of freedom the two agree.
#'
#' @section Assumptions:
#' Both estimators are consistent but biased in small samples (the bias of
#' the ratio estimator is of order \eqn{1/n}, Lohr eq. 4.6); the
#' linearisation variance needs a sample large enough that \eqn{\hat
#' t_x}{t_hat_x}
#' is close to \eqn{t_x} (Lohr suggests \eqn{CV(\bar x) \le 0.1}{CV(xbar)
#' <= 0.1}). Neither needs a model to be true for consistency, but they
#' gain precision only when \eqn{y} is nearly proportional to \eqn{x}
#' (ratio) or linear in it (regression). Separate ratio estimators by
#' stratum are not computed (the combined one is).
#'
#' Reproduces Lohr (2010) Example 4.9 (photo and field counts of dead
#' trees, N = 100, mean photo count 11.3: regression estimate 11.99 with
#' SE 0.408, total 1199 with SE 40.8).
#'
#' Errors: `y` or `x` not finite numbers of one length, at least two;
#' missing values without `narm`; `w` not positive; `tx` missing (one
#' phase) or not one finite number; `N` not one number at least the
#' sample; `x` summing to 0 (ratio) or constant (regression); `x1` with
#' `w`, `strata`, `psu`, `fpc`, `tx` or `type = "reg"`, without `N`, or
#' shorter than `y`; the design errors of [svymx()].
#'
#' @param y The survey variable: finite numbers, one per respondent.
#' @param x The auxiliary variable, one per respondent.
#' @param tx The population total of `x`: needed with one phase, refused
#'   with `x1` (default `NULL`).
#' @param type `"ratio"` (the default) or `"reg"`.
#' @param N `NULL` (the default: the mean is `NA` and \eqn{\hat N}{N^}
#'   takes the place of \eqn{N} in the regression estimator), or the
#'   population size: for the mean, for the regression estimator's
#'   intercept term, and needed with `x1`.
#' @param x1 `NULL` (the default: one phase), or the `x` values of the
#'   whole first-phase sample (two-phase ratio estimation).
#' @param narm `TRUE` to drop respondents with a missing value
#'   (default `FALSE`).
#' @inheritParams svymx
#' @return An object of class `svyrat`, a list: `est`, a data frame with
#'   rows `"ratio"` or `"slope"`, `"total"` and `"mean"` (the mean `NA`
#'   without `N`) and columns `par`, `est`, `se`, `lo`, `hi`; `coef`, the
#'   line drawn (`b0`, `b1`: 0 and the ratio, or the regression
#'   coefficients); `xbar`, `ybar` (weighted sample means), `xu` (the
#'   population or first-phase mean of `x`, `NA` without `N`), `df`, `n`,
#'   `type`, `phase` (1 or 2), `level`, and `data` (`x`, `y`).
#' @references
#'   Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed.
#'   Brooks/Cole, Boston. Chapter 4 (sections 4.1, 4.3, pp. 118-142) and
#'   chapter 12 (section 12.3, pp. 477-481).
#'
#'   Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley, New
#'   York. Chapters 6 and 7, section 12.6. ISBN 978-0-471-16240-7.
#'
#'   Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC,
#'   Boca Raton. Chapter 10 (model-assisted estimation) and 11 (two-phase
#'   sampling).
#' @seealso [svymx()] for the ratio of two estimated totals without a
#'   known total; [ppssmp()] and [strsmp()] for drawing the sample.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Lohr Example 4.9: photo (x) and field (y) counts on 25 of 100 plots
#' x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
#'        9, 6, 11, 7, 9, 11, 10, 10)
#' y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
#'        9, 12, 13, 11, 10, 9, 8)
#' r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
#'             type = "reg", N = 100)
#' r$est
#' svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)$est
#' # two-phase: x on 60 plots, y on 25 of them
#' set.seed(1)
#' x1 <- c(x, rpois(35, 11))
#' svyrat(y, x, x1 = x1, N = 100)$est
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' @export
svyrat <- function(y, x, tx = NULL, w = NULL, strata = NULL, psu = NULL,
                   fpc = NULL, type = c("ratio", "reg"), N = NULL,
                   x1 = NULL, level = 0.95,
                   lonely = c("fail", "certainty", "adjust"), narm = FALSE) {
  fn <- "svyrat"
  type <- .ckmarg("type", fn)
  lonely <- .ckmarg("lonely", fn)
  narm <- .ckflag(narm, "narm", fn)
  level <- .cknum(level, "level", fn, min = 0, max = 1)
  if (level == 0 || level == 1) .ckstop(fn, "`level` must be between 0 and 1")
  d <- .sratd(y, x, w, strata, psu, fpc, narm, fn)
  n <- length(d$y)
  if (!is.null(N)) {
    N <- .cknum(N, "N", fn)
    if (N < n) .ckstop(fn, "`N` must be at least %d, the sample", n)
  }
  if (!is.null(x1)) {
    return(.sr2ph(d, x1, tx, w, strata, psu, fpc, type, N, level, fn))
  }
  if (is.null(tx)) .ckstop(fn, "`tx`, the population total of `x`, is needed")
  tx <- .cknum(tx, "tx", fn)
  .svyrat2(y, x, tx, w, type, N, level, lonely, fn, d, n)
}

#' Print and plot a ratio or regression estimate
#'
#' `print()` writes the kind of estimator, the respondents and the degrees
#' of freedom, then the table of estimates of a [svyrat()] result.
#' `plot()` draws the sample (`y` against the auxiliary `x`), the fitted
#' line (through the origin for the ratio estimator, the least-squares
#' line for the regression estimator), the sample means (a plus sign) and,
#' when the population mean of `x` is known, a dashed line at it and the
#' estimate on the line (a cross).
#'
#' @param x A result of [svyrat()].
#' @param ... Not used by `print()`; passed to the plot frame by `plot()`.
#' @param main `NULL` (a title naming the estimator) or one string.
#' @param col `NULL` (the palette) or two colours: the points and the line.
#' @inheritParams plotlrnz
#' @return `print()`: `x`, invisibly. `plot()`: the data drawn (a data
#'   frame of `x` and `y`), invisibly.
#' @seealso [svyrat()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
#'        9, 6, 11, 7, 9, 11, 10, 10)
#' y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
#'        9, 12, 13, 11, 10, 9, 8)
#' r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
#'             type = "reg", N = 100)
#' print(r)
#' plot(r)
#' @name svyratmth
#' @export
print.svyrat <- function(x, ...) {
  cat("svyrat: ", if (x$type == "ratio") "ratio" else "regression",
      " estimator, ", if (x$phase == 2) "two-phase, " else "", x$n,
      " respondents, ", x$df, " df\n", sep = "")
  print(x$est, row.names = FALSE)
  invisible(x)
}

#' @rdname svyratmth
#' @export
plot.svyrat <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "svyrat", c("data", "coef"))
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  d <- x$data
  xr <- range(d$x, x$xu, na.rm = TRUE)
  yr <- range(d$y, x$coef[["b0"]] + x$coef[["b1"]] * xr)
  .pfrm(xr, yr, "", "x (auxiliary)", "y", ...)
  graphics::title(main = .pmain(main, if (x$type == "ratio") {
    "Ratio estimator: line through the origin"
  } else {
    "Regression estimator: least-squares line"
  }), font.main = 2, cex.main = 1.05)
  graphics::points(d$x, d$y, pch = 19, col = cl[1L])
  graphics::abline(a = x$coef[["b0"]], b = x$coef[["b1"]], col = cl[2L],
                   lwd = 2)
  graphics::points(x$xbar, x$ybar, pch = 3, cex = 2, lwd = 2)
  if (is.finite(x$xu)) {
    graphics::abline(v = x$xu, lty = 2, col = "#636363")
    graphics::points(x$xu, x$coef[["b0"]] + x$coef[["b1"]] * x$xu, pch = 4,
                     cex = 1.6, lwd = 2)
  }
  invisible(d)
}

#' the result object
#' @noRd
.srout <- function(est, se, df, level, type, phase, cf, xb, yb, xu, n, d) {
  q <- stats::qt(1 - (1 - level) / 2, df)
  e <- data.frame(par = c(if (type == "ratio") "ratio" else "slope",
                          "total", "mean"),
                  est = est, se = se, lo = est - q * se, hi = est + q * se,
                  stringsAsFactors = FALSE)
  structure(list(est = e, coef = cf, xbar = xb, ybar = yb, xu = xu, df = df,
                 n = n, type = type, phase = phase, level = level,
                 data = data.frame(x = d$x, y = d$y)), class = "svyrat")
}

#' two-phase ratio estimation (simple random samples at both phases)
#' @noRd
.sr2ph <- function(d, x1, tx, w, strata, psu, fpc, type, N, level, fn) {
  if (!is.null(tx) || !is.null(w) || !is.null(strata) || !is.null(psu) ||
        !is.null(fpc) || type != "ratio") {
    .ckstop(fn, paste("`x1` (two phases) is for simple random samples and",
                      "the ratio form: no `tx`, `w`, `strata`, `psu`,",
                      "`fpc` or `type = \"reg\"`"))
  }
  if (is.null(N)) .ckstop(fn, "`N` is needed with `x1`")
  x1 <- .cknum(x1, "x1", fn, scalar = FALSE)
  n1 <- length(x1)
  n2 <- length(d$y)
  if (n1 < n2) {
    .ckstop(fn, "`x1` must hold the whole first phase, at least %d values",
            n2)
  }
  if (N < n1) .ckstop(fn, "`N` must be at least %d, the first phase", n1)
  xb <- mean(d$x)
  if (xb == 0) .ckstop(fn, "`x` sums to 0: no ratio")
  b <- mean(d$y) / xb
  e <- d$y - b * d$x
  tot <- N * mean(x1) * b
  v <- N^2 * (1 - n1 / N) * stats::var(d$y) / n1 +
    N^2 * (1 - n2 / n1) * (sum(e^2) / (n2 - 1)) / n2
  .srout(c(b, tot, tot / N), c(NA, sqrt(v), sqrt(v) / N), n2 - 1, level,
         "ratio", 2, c(b0 = 0, b1 = b), xb, mean(d$y), mean(x1), n2, d)
}

#' the data checked: y, x, w, strata and psu codes, fpc
#' @noRd
.sratd <- function(y, x, w, strata, psu, fpc, narm, fn) {
  num <- function(v, nm) {
    if (!is.numeric(v) || !is.null(dim(v)) || !length(v)) {
      .ckstop(fn, "`%s` must be numbers", nm)
    }
    as.numeric(v)
  }
  y <- num(y, "y")
  x <- num(x, "x")
  n <- length(y)
  if (length(x) != n) .ckstop(fn, "`x` must have one value per `y`, %d", n)
  w <- if (is.null(w)) rep(1, n) else num(w, "w")
  ln <- function(v, nm) {
    if (!is.null(v) && length(v) != n) {
      .ckstop(fn, "`%s` must have one value per `y`, %d", nm, n)
    }
  }
  ln(w, "w")
  ln(strata, "strata")
  ln(psu, "psu")
  ln(fpc, "fpc")
  na <- is.na(y) | is.na(x) | is.na(w)
  if (!is.null(strata)) na <- na | is.na(strata)
  if (!is.null(psu)) na <- na | is.na(psu)
  if (!is.null(fpc)) na <- na | is.na(fpc)
  if (any(na)) {
    if (!narm) {
      .ckstop(fn, "missing values in the data: give `narm = TRUE` to drop them")
    }
    k <- !na
    y <- y[k]
    x <- x[k]
    w <- w[k]
    if (!is.null(strata)) strata <- strata[k]
    if (!is.null(psu)) psu <- psu[k]
    if (!is.null(fpc)) fpc <- fpc[k]
  }
  n <- length(y)
  if (n < 2L) .ckstop(fn, "`y` must have at least two values")
  if (!all(is.finite(c(y, x)))) .ckstop(fn, "`y` and `x` must be finite")
  if (!all(is.finite(w)) || any(w <= 0)) .ckstop(fn, "`w` must be positive")
  h <- if (is.null(strata)) rep(1L, n) else .eblab(strata, "strata", fn)$code
  j <- if (is.null(psu)) seq_len(n) else .eblab(psu, "psu", fn)$code
  if (!is.null(fpc)) {
    fpc <- num(fpc, "fpc")
    if (!all(is.finite(fpc))) .ckstop(fn, "`fpc` must be finite")
  }
  list(y = y, x = x, w = w, h = h, j = j, fpc = fpc)
}

#' the design variance of the total of u, and its degrees of freedom
#' @noRd
.sratv <- function(u, d, lonely, fn) {
  k <- .clkey(d$h, d$j)
  ut <- tapply(u, k, sum)
  hh <- tapply(d$h, k, function(v) v[1L])
  fh <- if (is.null(d$fpc)) NULL else tapply(d$fpc, d$h, unique)
  if (!is.null(fh)) {
    if (any(lengths(fh) != 1L)) {
      .ckstop(fn, "`fpc` must be constant within a stratum")
    }
    fh <- unlist(fh)
  }
  ubar <- mean(ut)
  v <- 0
  for (s in sort(unique(hh))) {
    us <- ut[hh == s]
    nh <- length(us)
    f <- 0
    if (!is.null(fh)) {
      bigN <- fh[[as.character(s)]]
      if (bigN < nh) {
        .ckstop(fn, paste("`fpc` must be at least the first-stage units",
                          "sampled in each stratum"))
      }
      f <- nh / bigN
    }
    if (nh == 1L) {
      if (lonely == "fail") {
        .ckstop(fn, paste("a stratum has one first-stage unit: give",
                          "`lonely = \"certainty\"` or `\"adjust\"`"))
      }
      if (lonely == "adjust") v <- v + (1 - f) * (us - ubar)^2
    } else {
      v <- v + (1 - f) * nh / (nh - 1) * sum((us - mean(us))^2)
    }
  }
  list(v = v, df = length(ut) - length(unique(hh)))
}

#' svyrat() from here on, split off to keep it short.
#' @noRd
.svyrat2 <- function(y, x, tx, w, type, N, level, lonely, fn, d, n) {
  wy <- sum(d$w * d$y)
  wx <- sum(d$w * d$x)
  nh <- sum(d$w)
  nk <- if (is.null(N)) nh else N
  if (type == "ratio") {
    if (wx == 0) .ckstop(fn, "`x` sums to 0: no ratio")
    b <- wy / wx
    e <- d$y - b * d$x
    tot <- b * tx
    u1 <- d$w * e / wx
    u2 <- d$w * e * tx / wx
    cf <- c(b0 = 0, b1 = b)
  } else {
    xw <- wx / nh
    yw <- wy / nh
    sxx <- sum(d$w * (d$x - xw)^2)
    if (sxx == 0) .ckstop(fn, "`x` is constant: no regression")
    b1 <- sum(d$w * (d$x - xw) * (d$y - yw)) / sxx
    b0 <- yw - b1 * xw
    tot <- wy + b0 * (nk - nh) + b1 * (tx - wx)
    e <- d$y - b0 - b1 * d$x
    u1 <- d$w * (d$x - xw) * e / sxx
    u2 <- d$w * e
    cf <- c(b0 = b0, b1 = b1)
  }
  v1 <- .sratv(u1, d, lonely, fn)
  v2 <- .sratv(u2, d, lonely, fn)
  df <- v2$df
  est <- c(cf[["b1"]], tot, if (is.null(N)) NA else tot / N)
  se <- sqrt(c(v1$v, v2$v, if (is.null(N)) NA else v2$v / N^2))
  .srout(est, se, df, level, type, 1, cf, wx / nh, wy / nh,
         if (is.null(N)) NA_real_ else tx / N, n, d)
}
