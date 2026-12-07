#' Veil of darkness from stop records
#'
#' Prepares stop records for the veil-of-darkness test of Grogger and
#' Ridgeway (2006) and runs it: computes sunrise, sunset and civil
#' twilight for the date and place of each stop, finds the inter-twilight
#' window (the clock times that are light on some dates and dark on
#' others), classes each stop in it as daylight or dark, leaving out the
#' ambiguous twilight, and compares the groups' shares of stops in
#' daylight and in darkness: the raw odds ratio, which is what
#' [vodtst()] gives for the counts, and the ratio adjusted for clock
#' time by a logistic regression with a natural cubic spline. It does
#' not guess time zones or daylight saving: `tz` states them.
#'
#' @details
#' \strong{Notation.} Stops \eqn{i} with date, clock time, group \eqn{g}
#' and place (latitude, longitude); \eqn{D_g}, \eqn{N_g} the stops of
#' group \eqn{g} in daylight and darkness within the window; the other
#' symbols as above.
#'
#' @section Solar times:
#' For a date with Julian day \eqn{J} at 0 h UTC and an instant \eqn{m}
#' minutes after it, \eqn{T = (J + m / 1440 - 2451545) / 36525} Julian
#' centuries from J2000.0, the position of the sun is that of the NOAA
#' solar calculator, after Meeus (1998, chapters 25 and 28), angles in degrees:
#' \deqn{\begin{aligned}
#'   L_0 &= 280.46646 + T (36000.76983 + 0.0003032 T) \pmod{360},\\
#'   M &= 357.52911 + T (35999.05029 - 0.0001537 T),\\
#'   e &= 0.016708634 - T (0.000042037 + 0.0000001267 T),\\
#'   C &= (1.914602 - T (0.004817 + 0.000014 T)) \sin M +
#'     (0.019993 - 0.000101 T) \sin 2M + 0.000289 \sin 3M,\\
#'   \Omega &= 125.04 - 1934.136 T,\\
#'   \lambda &= L_0 + C - 0.00569 - 0.00478 \sin \Omega,\\
#'   \varepsilon &= 23 + \{26 + (21.448 - T (46.815 + T (0.00059 -
#'     0.001813 T))) / 60\} / 60 + 0.00256 \cos \Omega,\\
#'   \delta &= \arcsin(\sin \varepsilon \sin \lambda), \qquad
#'     y = \tan^2(\varepsilon / 2),\\
#'   E &= 4\, \frac{180}{\pi} \{y \sin 2L_0 - 2 e \sin M + 4 e y \sin M
#'     \cos 2L_0 - \tfrac12 y^2 \sin 4L_0 - \tfrac54 e^2 \sin 2M\},
#'   \end{aligned}}{L0 = 280.46646 + T (36000.76983 + 0.0003032 T) mod
#'   360; M = 357.52911 + T (35999.05029 - 0.0001537 T); e = 0.016708634
#'   - T (0.000042037 + 0.0000001267 T); C = (1.914602 - T (0.004817 +
#'   0.000014 T)) sin(M) + (0.019993 - 0.000101 T) sin(2M) + 0.000289
#'   sin(3M); Omega = 125.04 - 1934.136 T; lambda = L0 + C - 0.00569 -
#'   0.00478 sin(Omega); eps = 23 + (26 + (21.448 - T (46.815 + T
#'   (0.00059 - 0.001813 T))) / 60) / 60 + 0.00256 cos(Omega); delta =
#'   asin(sin(eps) sin(lambda)); y = tan(eps / 2)^2; E = 4 (180 / pi) (y
#'   sin(2 L0) - 2 e sin(M) + 4 e y sin(M) cos(2 L0) - y^2 sin(4 L0) / 2
#'   - 5 e^2 sin(2M) / 4),}
#' \eqn{\delta}{delta} the declination and \eqn{E} the equation of time
#' in minutes. At latitude \eqn{\varphi}{phi} and longitude \eqn{\ell}{l}
#' (east positive) the sun is at zenith distance \eqn{z} at the hour
#' angle
#' \deqn{H = \arccos\Big(\frac{\cos z}{\cos\varphi \cos\delta} -
#'   \tan\varphi \tan\delta\Big),}{H = acos(cos(z) / (cos(phi)
#'   cos(delta)) - tan(phi) tan(delta)),}
#' and the morning and evening events are at \eqn{m = 720 - 4 (\ell \pm
#' H) - E}{m = 720 - 4 (l +- H) - E} minutes UTC (\eqn{+} in the
#' morning). Sunrise and sunset use \eqn{z = 90.833} degrees (the upper
#' limb on the horizon with 34 minutes of arc of refraction), the start
#' and end of twilight \eqn{z} = `zen` (96 for civil twilight, the sun 6
#' degrees below the horizon). Each event is computed three times, from
#' \eqn{T} at solar noon and then at the event found, and the local clock
#' time is \eqn{m / 60 +} `tz`. The times are within a minute of
#' published tables for latitudes up to about 72 degrees and dates from
#' 1800 to 2100 (the accuracy NOAA states for these equations); observed
#' times vary with the atmosphere by more than that. When the argument of
#' the arc cosine is below \eqn{-1} the sun stays above that altitude all
#' day, and above 1 below it: the event does not exist and is `NA`.
#'
#' @section Window and classification:
#' For `win = "evening"`, with \eqn{d_i} the end of twilight (dusk) and
#' \eqn{s_i} the sunset on the date and at the place of stop \eqn{i}, in
#' local clock hours, and \eqn{c_i} the clock time of the stop, the
#' window is \eqn{[\min_i d_i, \max_i d_i]}{[min d, max d]} over the stops
#' with a date (Grogger and Ridgeway 2006, section 4: the inter-twilight
#' period), cut at 24. A stop in the window is dark when \eqn{c_i \ge
#' d_i}{c_i >= d_i}, in daylight when \eqn{c_i \le s_i}{c_i <= s_i}, and
#' in twilight between the two: left out with `drop = TRUE`, counted as
#' daylight otherwise. For `"morning"` the window is that of the dawns,
#' and a stop is dark when \eqn{c_i} is at or before dawn and in
#' daylight at or after sunrise. On a date when the sun does not go as
#' low as `zen` (high latitudes in summer) there is no dusk: the date
#' sets no bound of the window and none of its stops is dark, those after
#' sunset being twilight; when the sun stays below `zen` every stop of
#' the date is dark, and when it does not set every stop is in daylight.
#' The clock times of a shift to or from daylight saving time widen the
#' window by an hour, which is the variation Ridgeway (2009) studies on
#' its own; that separate comparison of the weeks around the shift is
#' not made here.
#'
#' @section Test:
#' With \eqn{D_g} and \eqn{N_g} the stops of group \eqn{g} in daylight
#' and in darkness within the window and \eqn{r} the reference group,
#' \deqn{\mathrm{raw}_g = \frac{D_g / D_r}{N_g / N_r}, \qquad
#'   se(\log \mathrm{raw}_g) = \sqrt{\frac{1}{D_g} + \frac{1}{D_r} +
#'   \frac{1}{N_g} + \frac{1}{N_r}},}{raw_g = (D_g / D_r) / (N_g / N_r),
#'   se(log raw_g) = sqrt(1 / D_g + 1 / D_r + 1 / N_g + 1 / N_r),}
#' with Woolf's (1955) interval \eqn{\mathrm{raw}_g \exp(\pm z\,
#' se)}{raw_g exp(+- z se)} (`NA` with an empty cell); `raw` is the
#' `ratio` of `vodtst(tab)`. The adjusted test is, for each group \eqn{g}
#' other than \eqn{r}, the logistic regression on the stops of \eqn{g}
#' and \eqn{r} in the window,
#' \deqn{\mathrm{logit}\, P(G_i = g \mid G_i \in \{g, r\}) = \alpha +
#'   \beta\, \mathrm{dark}_i + \sum_{j=1}^{k-1} \theta_j B_j(c_i) + x_i'
#'   \gamma,}{logit P(G_i = g | G_i in {g, r}) = a + b dark_i + sum_j
#'   theta_j B_j(c_i) + x_i' gamma,}
#' \eqn{B_1(c) = c} and \eqn{B_2, \dots, B_{k-1}}{B_2, ..., B_(k-1)} the
#' restricted cubic spline terms of [splfit()] (Harrell 2015, section
#' 2.4.5) with `k` knots \eqn{t_1 < \dots < t_k}{t_1 < ... < t_k} at
#' the quantiles 0.1, 0.5, 0.9 (\eqn{k = 3}), 0.05, 0.35, 0.65, 0.95
#' (4), 0.05, 0.275, 0.5, 0.725, 0.95 (5), 0.05, 0.23, 0.41, 0.59, 0.77,
#' 0.95 (6) or 0.025, 0.1833, 0.3417, 0.5, 0.6583, 0.8167, 0.975 (7)
#' (type 7 of [stats::quantile()]) of the clock times of all stops kept,
#' \deqn{B_{j+1}(c) = \frac{(c - t_j)_+^3 - (c - t_{k-1})_+^3
#'   \frac{t_k - t_j}{t_k - t_{k-1}} + (c - t_k)_+^3 \frac{t_{k-1} -
#'   t_j}{t_k - t_{k-1}}}{(t_k - t_1)^2}, \quad j = 1, \dots, k -
#'   2,}{B_(j+1)(c) = ((c - t_j)_+^3 - (c - t_(k-1))_+^3 (t_k - t_j) /
#'   (t_k - t_(k-1)) + (c - t_k)_+^3 (t_(k-1) - t_j) / (t_k - t_(k-1))) /
#'   (t_k - t_1)^2, j = 1, ..., k - 2,}
#' \eqn{u_+ = \max(u, 0)}{u_+ = max(u, 0)}: a basis of the natural cubic
#' splines with these knots (cubic between them, linear beyond the outer
#' two), the same space as `splines::ns(c, knots = t[2:(k - 1)],
#' Boundary.knots = t[c(1, k)])`, so that \eqn{\hat\beta}{b} equals that
#' of `glm()` with that term. When the knots are not distinct (few
#' distinct clock times) no adjusted ratio is given, with a warning.
#' \eqn{x_i} holds the
#' optional terms: indicators of the day of the week (`dow`), of the
#' strata `by` and the columns of `x`, each less its first level. Under
#' the assumption below \eqn{\beta}{b} is the log of the factor by
#' which darkness changes the odds that a stopped driver is of group
#' \eqn{g}; `b` and `se` report it, and `adj` \eqn{= \exp(-\hat\beta)}{=
#' exp(-b)} is the daylight-over-darkness odds ratio on the scale of
#' `raw` and of [vodtst()], above 1 when the group is stopped more when
#' it can be seen, with the interval \eqn{\exp(-\hat\beta \pm z\,
#' se)}{exp(-b +- z se)} and the two-sided Wald p-value from \eqn{z =
#' \hat\beta / se}{z = b / se} against the standard normal (asymptotic).
#' Pierson et al. (2020) report \eqn{\hat\beta}{b} itself.
#'
#' The fit is maximum likelihood by iteratively reweighted least squares
#' (a QR decomposition at each step) from coefficients of 0, until the
#' deviance changes by less than \eqn{10^{-10}}{1e-10} relative to
#' itself plus 0.1, at most 50 iterations; a fit that does not converge
#' or ends with fitted odds beyond \eqn{e^{15}}{exp(15)} (separation, as
#' when a group is seen only in darkness) gives `NA` for the group and a
#' warning. The variance is the inverse
#' information \eqn{(X'WX)^{-1}}{(X'WX)^-1}, \eqn{W = \mathrm{diag}(p_i
#' (1 - p_i))}{W = diag(p_i (1 - p_i))}, or with `clus` the cluster-robust
#' \deqn{\frac{Q}{Q - 1} (X'WX)^{-1} \Big(\sum_{q=1}^Q u_q u_q'\Big)
#'   (X'WX)^{-1}, \qquad u_q = \sum_{i \in q} x_i (y_i - p_i),}{Q / (Q -
#'   1) (X'WX)^-1 (sum_q u_q u_q') (X'WX)^-1, u_q = sum_(i in q) x_i (y_i
#'   - p_i),}
#' over the \eqn{Q} clusters (dates or officers, say; Liang and Zeger
#' 1986), `sandwich::vcovCL(type = "HC0")`.
#'
#' @section Assumptions:
#' The ratio measures the effect of visibility only if, at a given clock
#' time, the mix of drivers at risk of being stopped is the same in
#' daylight as in darkness, and darkness changes whether the driver's
#' group can be seen and nothing else that bears on stops: the spline in
#' clock time, the day of the week and the strata are there to make that
#' more credible, across seasons it remains an assumption, and street
#' lighting or groups told apart by their cars weaken the contrast. A
#' ratio above 1 is a screen of a pattern of stops, not a finding about
#' any officer or stop.
#'
#' @section Edge cases:
#' A stop with a missing date, time or group is left out and counted in
#' `miss`; `midn` is the share of the times given that are exactly
#' 0:00, a frequent placeholder. A wrong `tz` moves every stop across
#' the boundary, so check the window printed against a local table. The
#' groups are in sorted order and the reference is the first unless
#' `ref` names another. An evening event after local midnight is taken at
#' 24:00 (a morning one before midnight at 0:00).
#'
#' @param date The date of each stop: a `Date`, or text that
#'   [as.Date()] reads (`"2018-06-21"`).
#' @param time The local clock time of each stop: hours from 0 to below
#'   24, or text as `"HH:MM"` or `"HH:MM:SS"`.
#' @param grp The group of each driver: labels.
#' @param lat,lon The latitude (north positive, -90 to 90) and longitude
#'   (east positive, -180 to 180) in degrees: one place, or one per stop.
#' @param tz The time zone of the clock times: the offset from UTC in
#'   hours (-6 for Central Standard Time, -5 during daylight saving),
#'   one or one per stop; or, in R, one Olson name such as
#'   `"America/Chicago"`, from which the offset of each stop is taken
#'   with its daylight saving (the command line and Python take offsets
#'   only). Default 0.
#' @param ref `NULL` (the first group in sorted order) or the label of
#'   the reference group.
#' @param win `"evening"` (the default) or `"morning"`.
#' @param zen The zenith distance of the sun that ends twilight, in
#'   degrees: above 90.833 and at most 108; 96 is civil twilight (default 96).
#' @param drop `TRUE` (the default) leaves out the stops in twilight;
#'   `FALSE` counts them as daylight.
#' @param k The knots of the spline in clock time: 3 to 7 (default 5).
#' @param dow `TRUE` adds the day of the week to the regression
#'   (default `FALSE`).
#' @param by `NULL` (default; no strata), or a stratum of each stop (a
#'   precinct): labels.
#' @param x `NULL` (default; none), or further covariates: a numeric vector,
#'   matrix or data frame with a row per stop and no missing value.
#' @param clus `NULL` (the model's standard errors), or the cluster of
#'   each stop for cluster-robust ones: labels.
#' @inheritParams ppmlfe
#' @return A list of class `vodprp`: `win`, a named vector (`lo` and
#'   `hi`, the window in clock hours; `n` the stops; `kept` those
#'   classed; `light`, `dark`; `twil`, in twilight; `outside` the window;
#'   `miss`; `nodusk`, the stops on a date without the twilight event;
#'   `midn`); `tab`, a data frame of `day` and `night` counts with the
#'   groups as row names, the input [vodtst()] takes; `or`, a data frame
#'   with a row per group (`group`, `ref`, `raw`, `rlo`, `rhi`, `adj`,
#'   `lo`, `hi`, `b`, `se`, `p` and `n`, the stops in the fit); `stops`,
#'   a data frame with a row per stop (`rise`, `set`, `dawn`, `dusk` in
#'   local clock hours and `light`: `"day"`, `"night"`, `"twilight"`,
#'   `"outside"` or `NA`); `knots`; `level`. Without a stop in daylight
#'   or darkness in the window `tab`, `or` and `knots` are `NULL`: the
#'   solar times of `stops` are still given.
#' @references
#'   Grogger, J. and Ridgeway, G. (2006). Testing for racial profiling in
#'   traffic stops from behind a veil of darkness. *Journal of the
#'   American Statistical Association*, 101(475), 878-887.
#'   \doi{10.1198/016214506000000168}
#'
#'   Ridgeway, G. (2009). *Cincinnati Police Department Traffic Stops:
#'   Applying RAND's Framework to Analyze Racial Disparities*. RAND
#'   Corporation, Santa Monica, CA. \doi{10.7249/mg914}
#'
#'   Pierson, E., Simoiu, C., Overgoor, J., Corbett-Davies, S., Jenson,
#'   D., Shoemaker, A., Ramachandran, V., Barghouty, P., Phillips, C.,
#'   Shroff, R. and Goel, S. (2020). A large-scale analysis of racial
#'   disparities in police stops across the United States. *Nature Human
#'   Behaviour*, 4(7), 736-745. \doi{10.1038/s41562-020-0858-1}
#'
#'   Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed. Willmann-Bell,
#'   Richmond, VA.
#'
#'   Woolf, B. (1955). On estimating the relation between blood group
#'   and disease. *Annals of Human Genetics*, 19(4), 251-253.
#'   \doi{10.1111/j.1469-1809.1955.tb01348.x}
#'
#'   Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed.
#'   Springer, New York. \doi{10.1007/978-3-319-19425-7}
#'
#'   Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis
#'   using generalized linear models. *Biometrika*, 73(1), 13-22.
#'   \doi{10.1093/biomet/73.1.13}
#' @seealso [vodtst()] for the test on counts, [thrtst()] and
#'   [outtst()] for tests on searches, [splfit()] for the spline.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # stops in Nashville over a year, between 4 and 10 pm
#' set.seed(1)
#' n <- 3000
#' d <- as.Date("2018-01-01") + sample(0:364, n, TRUE)
#' h <- runif(n, 16, 22)
#' g <- sample(c("white", "black"), n, TRUE, c(0.6, 0.4))
#' cdt <- d >= as.Date("2018-03-11") & d < as.Date("2018-11-04")
#' v <- vodprp(d, h, g, lat = 36.1627, lon = -86.7816,
#'             tz = ifelse(cdt, -5, -6), ref = "white")
#' v
#' vodtst(v$tab, ref = "white")
#' # sunrise and sunset alone: the solar times of a date
#' vodprp("2018-06-21", 12, "a", 36.1627, -86.7816, tz = -5)$stops
#' @export
vodprp <- function(date, time, grp, lat, lon, tz = 0, ref = NULL,
                   win = c("evening", "morning"), zen = 96, drop = TRUE,
                   k = 5, dow = FALSE, by = NULL, x = NULL, clus = NULL,
                   level = 0.95) {
  fn <- "vodprp"
  win <- .ckmarg("win", fn)
  .eblev(level, fn)
  drop <- .ckflag(drop, "drop", fn)
  dow <- .ckflag(dow, "dow", fn)
  zen <- .cknum(zen, "zen", fn, min = 90.834, max = 108)
  k <- .cknum(k, "k", fn, min = 3, max = 7, whole = TRUE)
  d <- .vdin(date, time, grp, lat, lon, tz, fn)
  n <- length(d[["jd"]])
  s <- .vdsun(d[["jd"]], d[["lat"]], d[["lon"]], zen)
  ev <- lapply(s[c("rise", "set", "dawn", "dusk")],
               function(m) m / 60 + d[["tz"]])
  cl <- .vdcls(d[["time"]], ev, s, win == "morning", drop)
  ok <- !is.na(d[["jd"]]) & !is.na(d[["time"]]) & !is.na(d[["grp"]])
  lt <- cl[["light"]]
  lt[!ok] <- NA_character_
  use <- which(lt %in% c("day", "night"))
  dark <- lt[use] == "night"
  tab <- NULL
  or <- NULL
  z <- NULL
  if (length(use)) {
    g <- .vdgrp(d[["grp"]], use, ref, fn)
    tab <- data.frame(
      day = tabulate(g[["code"]][!dark], length(g[["lev"]])),
      night = tabulate(g[["code"]][dark], length(g[["lev"]])),
      row.names = g[["lev"]]
    )
    z <- .vdx(d, use, k, dow, by, x, clus, n, fn)
    or <- .vdor(tab, g, dark, z, level, fn)
  }
  structure(
    list(
      win = .vdwin(cl, n, use, dark, lt, ok, d[["time"]]),
      tab = tab, or = or,
      stops = data.frame(rise = ev[["rise"]], set = ev[["set"]],
                         dawn = ev[["dawn"]], dusk = ev[["dusk"]],
                         light = lt, stringsAsFactors = FALSE),
      knots = z[["knots"]], level = level
    ),
    class = "vodprp"
  )
}

#' @export
print.vodprp <- function(x, ...) {
  w <- x[["win"]]
  hm <- function(h) {
    if (is.na(h)) return("NA")
    m <- round(h * 60)
    sprintf("%02d:%02d", m %/% 60, m %% 60)
  }
  cat("vodprp: window ", hm(w[["lo"]]), " to ", hm(w[["hi"]]),
      " local time; ", w[["kept"]], " of ", w[["n"]], " stops kept (",
      w[["light"]], " daylight, ", w[["dark"]], " dark), ", w[["twil"]],
      " in twilight, ", w[["outside"]], " outside, ", w[["miss"]],
      " missing\n", sep = "")
  if (isTRUE(w[["midn"]] > 0.01)) {
    cat(format(signif(100 * w[["midn"]], 3)),
        "% of the times are exactly 0:00\n", sep = "")
  }
  o <- x[["or"]]
  if (is.null(o)) {
    cat("no stop in the window in daylight or darkness: check `tz`,",
        "`lat` and `lon`\n")
    return(invisible(x))
  }
  o[-(1:2)] <- lapply(o[-(1:2)], signif, 4)
  cat("daylight over darkness odds ratio against the reference (adj: by",
      "clock time):\n")
  print(o[c("group", "ref", "raw", "rlo", "rhi", "adj", "lo", "hi", "p")],
        row.names = FALSE)
  invisible(x)
}

#' The stops: Julian day at 0 h UTC of the date, clock hours, group,
#' place and offset from UTC, one of each per stop (missing date, time
#' and group kept as NA).
#' @noRd
.vdin <- function(date, time, grp, lat, lon, tz, fn) {
  if (is.character(date) || is.factor(date)) {
    date <- tryCatch(as.Date(as.character(date)), error = function(e) {
      .ckstop(fn, "`date` must be dates, as \"2018-06-21\"")
    })
  }
  if (!inherits(date, "Date")) {
    .ckstop(fn, "`date` must be dates, as \"2018-06-21\"")
  }
  n <- length(date)
  if (!n) .ckstop(fn, "`date` must have at least one value")
  time <- .vdtime(time, n, fn)
  if (length(grp) != n || !is.null(dim(grp)) ||
        !(is.character(grp) || is.numeric(grp) || is.factor(grp) ||
            is.logical(grp))) {
    .ckstop(fn, "`grp` must be labels, one per stop, %d", n)
  }
  one <- function(v, what, lo, hi) {
    v <- .cknum(v, what, fn, scalar = FALSE, min = lo, max = hi)
    if (!length(v) %in% c(1L, n)) {
      .ckstop(fn, "`%s` must be one number, or one per stop, %d", what, n)
    }
    rep_len(as.vector(v), n)
  }
  lat <- one(lat, "lat", -90, 90)
  lon <- one(lon, "lon", -180, 180)
  if (is.character(tz)) {
    tz <- .vdolson(date, time, tz, fn)
  } else {
    tz <- one(tz, "tz", -14, 14)
  }
  list(jd = as.numeric(date) + 2440587.5, date = date, time = time,
       grp = as.character(grp), lat = lat, lon = lon, tz = tz)
}

#' Clock times as hours: numbers from 0 to below 24, or "HH:MM(:SS)".
#' @noRd
.vdtime <- function(time, n, fn) {
  if (is.factor(time)) time <- as.character(time)
  if (is.character(time)) {
    re <- "^\\s*(\\d{1,2}):(\\d{2})(:(\\d{2}(\\.\\d*)?))?\\s*$"
    p <- regmatches(time, regexec(re, time))
    h <- vapply(p, function(v) {
      if (length(v) < 3L) return(NA_real_)
      as.numeric(v[2L]) + as.numeric(v[3L]) / 60 +
        if (nzchar(v[5L])) as.numeric(v[5L]) / 3600 else 0
    }, 0)
    bad <- is.na(h) & !is.na(time) & nzchar(trimws(time))
    if (any(bad)) {
      .ckstop(fn, "`time` must be hours or text as \"HH:MM\", not \"%s\"",
              time[bad][1L])
    }
    time <- h
  }
  if (!is.numeric(time) && !all(is.na(time))) {
    .ckstop(fn, "`time` must be hours or text as \"HH:MM\"")
  }
  time <- as.numeric(time)
  if (length(time) != n) {
    .ckstop(fn, "`time` must have one value per stop, %d", n)
  }
  if (any(time < 0 | time >= 24, na.rm = TRUE)) {
    .ckstop(fn, "`time` must be from 0 to below 24 hours")
  }
  time
}

#' The offset from UTC, in hours, of each local date and time in the
#' Olson time zone `tz` (noon for a missing time).
#' @noRd
.vdolson <- function(date, time, tz, fn) {
  if (length(tz) != 1L || is.na(tz) || !tz %in% OlsonNames()) {
    .ckstop(fn, paste("`tz` must be offsets from UTC in hours, or one",
                      "time zone name of OlsonNames()"))
  }
  h <- ifelse(is.na(time), 12, time)
  s <- sprintf("%s %02d:%02d:00", format(date), as.integer(floor(h)),
               as.integer(floor((h - floor(h)) * 60)))
  s[is.na(date)] <- NA_character_
  u <- as.numeric(as.POSIXct(s, tz = "UTC")) -
    as.numeric(as.POSIXct(s, tz = tz))
  u <- u / 3600
  u[is.na(u)] <- 0
  u
}

#' The sun at Julian day jd: declination (radians) and equation of time
#' (minutes), by the equations of the NOAA calculator.
#' @noRd
.vdpos <- function(jd) {
  rad <- pi / 180
  tc <- (jd - 2451545) / 36525
  l0 <- (280.46646 + tc * (36000.76983 + 0.0003032 * tc)) %% 360
  m <- 357.52911 + tc * (35999.05029 - 0.0001537 * tc)
  e <- 0.016708634 - tc * (0.000042037 + 0.0000001267 * tc)
  c0 <- (1.914602 - tc * (0.004817 + 0.000014 * tc)) * sin(rad * m) +
    (0.019993 - 0.000101 * tc) * sin(2 * rad * m) +
    0.000289 * sin(3 * rad * m)
  om <- 125.04 - 1934.136 * tc
  lam <- l0 + c0 - 0.00569 - 0.00478 * sin(rad * om)
  eps <- 23 + (26 + (21.448 - tc * (46.815 + tc * (0.00059 - tc *
                                                     0.001813))) / 60) / 60 +
    0.00256 * cos(rad * om)
  y <- tan(rad * eps / 2)
  y <- y * y
  eq <- 4 / rad * (y * sin(2 * rad * l0) - 2 * e * sin(rad * m) +
                     4 * e * y * sin(rad * m) * cos(2 * rad * l0) -
                     0.5 * y * y * sin(4 * rad * l0) -
                     1.25 * e * e * sin(2 * rad * m))
  list(dec = asin(sin(rad * eps) * sin(rad * lam)), eq = eq)
}

#' One solar event in minutes UTC from 0 h of the date: the sun at
#' zenith distance zen, in the morning (sgn 1) or the evening (-1); NA
#' when it is not reached, with `st` -1 when the sun stays above and 1
#' when it stays below.
#' @noRd
.vdev <- function(jd, lat, lon, zen, sgn) {
  rad <- pi / 180
  m <- 720 - 4 * lon
  a <- rep(NA_real_, length(jd))
  for (it in 1:3) {
    p <- .vdpos(jd + m / 1440)
    a <- cos(rad * zen) / (cos(rad * lat) * cos(p[["dec"]])) -
      tan(rad * lat) * tan(p[["dec"]])
    ha <- acos(pmin(1, pmax(-1, a))) / rad
    m <- 720 - 4 * (lon + sgn * ha) - p[["eq"]]
  }
  m[!is.na(a) & abs(a) > 1] <- NA_real_
  st <- ifelse(a < -1, -1, as.numeric(a > 1))
  list(m = m, st = ifelse(is.na(a), NA, st))
}

#' The counts of vodprp(): the window, stops kept, in daylight and dark,
#' in twilight, outside the window, missing, on days without dusk, and the
#' share of stops at midnight exactly (`tm` the times).
#' @keywords internal
#' @noRd
.vdwin <- function(cl, n, use, dark, lt, ok, tm) {
  c(lo = cl[["lo"]], hi = cl[["hi"]], n = n, kept = length(use),
    light = sum(!dark), dark = sum(dark),
    twil = sum(lt == "twilight", na.rm = TRUE),
    outside = sum(lt == "outside", na.rm = TRUE), miss = sum(!ok),
    nodusk = sum(cl[["none"]] & ok),
    midn = if (all(is.na(tm))) NA_real_ else mean(tm == 0, na.rm = TRUE))
}

#' Sunrise, sunset, dawn and dusk in minutes UTC, and whether the sun
#' stays above (-1) or below (1) the horizon (`sh`) and the twilight
#' altitude (`st`) all day.
#' @noRd
.vdsun <- function(jd, lat, lon, zen) {
  r <- .vdev(jd, lat, lon, 90.833, 1)
  s <- .vdev(jd, lat, lon, 90.833, -1)
  a <- .vdev(jd, lat, lon, zen, 1)
  b <- .vdev(jd, lat, lon, zen, -1)
  list(rise = r[["m"]], set = s[["m"]], dawn = a[["m"]], dusk = b[["m"]],
       sh = s[["st"]], st = b[["st"]])
}

#' The window and the light of each stop: "day", "night", "twilight" or
#' "outside"; `none` marks the stops on a date without the twilight event.
#' @noRd
.vdcls <- function(tm, ev, s, morn, drop) {
  tw <- if (morn) pmax(ev[["dawn"]], 0) else pmin(ev[["dusk"]], 24)
  su <- if (morn) pmax(ev[["rise"]], 0) else pmin(ev[["set"]], 24)
  lo <- suppressWarnings(min(tw, na.rm = TRUE))
  hi <- suppressWarnings(max(tw, na.rm = TRUE))
  if (!is.finite(lo)) {
    lo <- NA_real_
    hi <- NA_real_
  }
  sg <- if (morn) -1 else 1
  # dark past the twilight event, or all day when the sun stays below it
  dk <- ifelse(is.na(tw), s[["st"]] == 1, sg * (tm - tw) >= 0)
  dy <- ifelse(is.na(su), s[["sh"]] == -1, sg * (tm - su) <= 0)
  lt <- ifelse(dy, "day", if (drop) "twilight" else "day")
  lt <- ifelse(dk, "night", lt)
  lt[is.na(lo) | tm < lo | tm > hi] <- "outside"
  list(light = lt, lo = lo, hi = hi, none = is.na(tw))
}

#' The groups of the stops kept, in sorted order, and the reference.
#' @noRd
.vdgrp <- function(grp, use, ref, fn) {
  l <- .eblab(grp[use], "grp", fn)
  r <- 1L
  if (!is.null(ref)) {
    r <- match(as.character(ref), l[["lev"]])
    if (length(r) != 1L || is.na(r)) {
      .ckstop(fn, "`ref` must be one of the groups in the window: %s",
              toString(l[["lev"]]))
    }
  }
  c(l, list(ref = r))
}

#' Indicator columns of the labels of `v` but the first, named with
#' `pre`.
#' @noRd
.vdind <- function(v, pre, what, n, use, fn) {
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per stop, %d", what, n)
  }
  l <- .eblab(v[use], what, fn)
  z <- outer(l[["code"]], seq_along(l[["lev"]])[-1L], `==`) + 0
  colnames(z) <- paste0(pre, l[["lev"]][-1L])
  z
}

#' The regressors of the stops kept other than darkness: the spline of
#' clock time, the day of the week, the strata and the covariates; the
#' knots; the clusters.
#' @noRd
.vdx <- function(d, use, k, dow, by, x, clus, n, fn) {
  tm <- d[["time"]][use]
  kn <- .axknots(tm, k)
  sp <- NULL
  if (!anyDuplicated(kn)) {
    sp <- .axrcs(tm, kn)
    colnames(sp) <- paste0("time", seq_len(ncol(sp)))
  }
  z <- cbind(sp)
  if (dow) {
    wd <- (as.numeric(d[["date"]][use]) + 4) %% 7
    z <- cbind(z, .vdind(c("Sun", "Mon", "Tue", "Wed", "Thu", "Fri",
                           "Sat")[wd + 1], "dow:", "dow", length(use),
                         seq_along(use), fn))
  }
  if (!is.null(by)) z <- cbind(z, .vdind(by, "by:", "by", n, use, fn))
  if (!is.null(x)) {
    x <- as.matrix(x)
    if (!is.numeric(x) || nrow(x) != n || anyNA(x[use, ])) {
      .ckstop(fn, paste("`x` must be numeric with a row per stop and no",
                        "missing value"))
    }
    x <- x[use, , drop = FALSE]
    if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
    z <- cbind(z, x)
  }
  cl <- NULL
  if (!is.null(clus)) {
    if (length(clus) != n) {
      .ckstop(fn, "`clus` must have one value per stop, %d", n)
    }
    if (inherits(clus, "Date")) clus <- format(clus)
    cl <- .eblab(clus[use], "clus", fn)[["code"]]
  }
  list(z = z, knots = if (is.null(sp)) NULL else kn, clus = cl,
       nosp = is.null(sp))
}

#' Logistic regression of y on the columns of x by iteratively
#' reweighted least squares: coefficients, variance (cluster-robust with
#' `cl`), and whether it converged without separation.
#' @noRd
.vdlgt <- function(x, y, cl = NULL) {
  b <- numeric(ncol(x))
  dev <- Inf
  ok <- FALSE
  for (it in 1:50) {
    eta <- as.vector(x %*% b)
    if (any(abs(eta) > 30)) break
    p <- stats::plogis(eta)
    w <- p * (1 - p)
    qx <- qr(x * sqrt(w))
    b <- as.vector(qr.coef(qx, sqrt(w) * (eta + (y - p) / w)))
    p <- stats::plogis(as.vector(x %*% b))
    new <- -2 * sum(ifelse(y == 1, log(p), log1p(-p)))
    ok <- abs(new - dev) / (abs(new) + 0.1) < 1e-10
    dev <- new
    if (ok) break
  }
  if (!ok || !is.finite(dev) || any(abs(x %*% b) > 15)) return(NULL)
  w <- p * (1 - p)
  ri <- backsolve(qr.R(qr(x * sqrt(w))), diag(ncol(x)))
  v <- tcrossprod(ri)
  if (!is.null(cl)) {
    u <- rowsum(x * (y - p), cl)
    q <- nrow(u)
    v <- v %*% crossprod(u) %*% v * (q / (q - 1))
  }
  list(b = b, v = v)
}

#' The table of odds ratios: raw with Woolf's interval and adjusted by
#' the logistic regression of each group against the reference.
#' @noRd
.vdor <- function(tab, g, dark, z, level, fn) {
  zq <- stats::qnorm(1 - (1 - level) / 2)
  r <- g[["ref"]]
  ng <- nrow(tab)
  raw <- (tab[["day"]] / tab[["day"]][r]) /
    (tab[["night"]] / tab[["night"]][r])
  rs <- sqrt(1 / tab[["day"]] + 1 / tab[["day"]][r] + 1 / tab[["night"]] +
               1 / tab[["night"]][r])
  bad <- !is.finite(rs) | !is.finite(raw) | raw == 0
  raw[!is.finite(raw)] <- NA_real_
  rs[bad] <- NA_real_
  out <- data.frame(group = g[["lev"]], ref = seq_len(ng) == r, raw = raw,
                    rlo = raw * exp(-zq * rs), rhi = raw * exp(zq * rs),
                    adj = NA_real_, lo = NA_real_, hi = NA_real_,
                    b = NA_real_, se = NA_real_, p = NA_real_,
                    n = NA_real_, stringsAsFactors = FALSE)
  out[r, c("rlo", "rhi")] <- NA_real_
  if (z[["nosp"]]) {
    warning(fn, ": the clock times in the window are too few for the ",
            "knots: no adjusted ratio.", call. = FALSE)
    return(out)
  }
  for (j in setdiff(seq_len(ng), r)) {
    s <- which(g[["code"]] %in% c(j, r))
    x <- cbind(`(const)` = 1, dark = dark[s] + 0, z[["z"]][s, , drop = FALSE])
    # a term that is constant or aliased in these stops is left out
    qx <- qr(x)
    x <- x[, qx[["pivot"]][seq_len(qx[["rank"]])], drop = FALSE]
    x <- x[, order(match(colnames(x), c("(const)", "dark"))), drop = FALSE]
    out[["n"]][j] <- length(s)
    f <- if ("dark" %in% colnames(x)) {
      .vdlgt(x, (g[["code"]][s] == j) + 0, z[["clus"]][s])
    }
    if (is.null(f)) {
      warning(fn, ": no adjusted ratio for group ", g[["lev"]][j],
              " (separation, or darkness does not vary).", call. = FALSE)
      next
    }
    i <- match("dark", colnames(x))
    se <- sqrt(f[["v"]][i, i])
    b <- f[["b"]][i]
    out[j, c("adj", "lo", "hi", "b", "se", "p")] <-
      c(exp(-b), exp(-b - zq * se), exp(-b + zq * se), b, se,
        2 * stats::pnorm(-abs(b / se)))
  }
  out
}
