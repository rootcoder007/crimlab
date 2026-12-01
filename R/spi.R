#' Inverse-distance-weighted interpolation, and zonal means
#'
#' Carries the values of monitors to target points as the mean of the
#' nearest monitors weighted by their distance to the power `-p`, and
#' averages the targets of each zone. Exposure papers assign monitor
#' readings to places this way: Rahman et al. (2023, sec. 2.3) take
#' "inverse distance squared weighting of observations from up to four
#' nearby (<50 km) monitoring locations" for census tract centroids (`p =
#' 2`, `k = 4`, `rad = 50`, `lonlat = TRUE`); Wongchanapai et al. (2025)
#' interpolate a surface of annual PM2.5 "using the inverse distance weight
#' method" and take "zonal statistics" per municipality (targets on a grid
#' over the state, `zone` the municipality of each grid point; they used
#' ArcGIS Pro and state neither the power nor the neighbours, so give
#' both); Wesselbaum (2022) matches each crime "to the measures of the
#' nearest weather, pollution station" (`k = 1`).
#'
#' A target at a monitor's location takes that monitor's value (the mean
#' of the monitors there); else the `k` nearest monitors within `rad`
#' (`k = 0`: all within `rad`), ties in distance broken by the order of the
#' monitors, weigh \eqn{d^{-p}}{d^-p} each; `p = 0` gives their plain
#' mean. With \eqn{N_t} those monitors of target \eqn{t},
#' \eqn{d_{tm}}{d_tm} their distances (planar, or great-circle on a
#' sphere of radius 6371.0088 km) and \eqn{v_m} their values,
#' \deqn{\hat v_t = \frac{\sum_{m \in N_t} d_{tm}^{-p}\, v_m}{\sum_{m \in
#'   N_t} d_{tm}^{-p}}.}{v_t = sum_N d_tm^-p v_m / sum_N d_tm^-p.} Monitors
#' with a missing value are left out. A target with no monitor within
#' `rad` is `NA`. With `zone`, the zonal mean is the mean of the zone's
#' targets that have a value: with targets on a regular grid, the mean of
#' the interpolated surface over the zone.
#'
#' @details
#' \strong{Notation.} Monitors \eqn{m = 1, \dots, M}{m = 1, ..., M} at
#' \eqn{(x_m, y_m)} with values \eqn{v_m}; targets \eqn{t} at \eqn{(x_t,
#' y_t)}; with `lonlat = TRUE`, \eqn{d_{tm}}{d_tm} is the haversine
#' distance \eqn{2 R \arcsin \sqrt{\sin^2(\Delta\varphi / 2) +
#' \cos\varphi_t \cos\varphi_m \sin^2(\Delta\lambda / 2)}}{2 R asin(sqrt(
#' sin^2(dphi / 2) + cos(phi_t) cos(phi_m) sin^2(dlambda / 2)))} in km,
#' \eqn{R = 6371.0088}, latitude \eqn{\varphi}{phi} and longitude
#' \eqn{\lambda}{lambda} in radians.
#'
#' \strong{Algorithm.} For each target, one scan of the monitors with a
#' value: those at distance 0 decide alone; else those with \eqn{d_{tm}
#' \le}{d_tm <=} `rad` are partially sorted by (distance, monitor
#' index) and the first `k` (all when `k = 0`) are weighted. `used` is
#' the number of monitors averaged. Zonal means are plain means of the
#' zone's targets with a value; `n` counts them.
#'
#' \strong{Assumptions.} IDW is a deterministic interpolator: it gives
#' no standard error, its value lies between the smallest and largest
#' monitor used, and it assumes that nearer monitors resemble the target
#' more, with no account of the monitors' clustering or of anisotropy.
#'
#' @param mx,my The coordinates of the monitors.
#' @param mv The value of each monitor (`NA` allowed).
#' @param tx,ty The coordinates of the targets.
#' @param p The power of the distance, from 0 (default 2).
#' @param k The number of nearest monitors used, a whole number from 0
#'   (0: all within `rad`). Default 0.
#' @param rad The radius: a positive number or `Inf` (default `Inf`).
#' @param lonlat `TRUE` for longitude and latitude in degrees (distances
#'   in kilometres on the sphere); else planar (default `FALSE`).
#' @param zone `NULL` (the default: no zonal means) or the zone of each
#'   target (labels).
#' @return Without `zone`, a data frame, one row per target: `val` and
#'   `used`, the monitors used. With `zone`, one row per zone (sorted):
#'   `zone`, `val` (the zonal mean) and `n`, the targets with a value.
#' @references
#'   Rahman, M. M., Lorenzo, M., Ban-Weiss, G., Hasan, Z., Azzouz, M.,
#'   Eckel, S. P., Conti, D. V., Lurmann, F., Schlaerth, H., Johnston, J.,
#'   Ko, J., Palinkas, L., Hurlburt, M., Silva, S., Gauderman, W. J.,
#'   McConnell, R. and Garcia, E. (2023). Ambient temperature and air
#'   pollution associations with suicide and homicide mortality in
#'   California: a statewide case-crossover study. *Science of the Total
#'   Environment*, 874, 162462. \doi{10.1016/j.scitotenv.2023.162462}
#'
#'   Wongchanapai, P., Green, R., Ku, C. S., Peltier, M. R. and Ranjan, S.
#'   (2025). Air pollution and intimate partner violence in New Jersey:
#'   examining the evidence. *Psychology of Violence*, 15(6), 682-688.
#'   \doi{10.1037/vio0000653}
#'
#'   Wesselbaum, D. (2022). Violent crimes and homicide in New York City:
#'   the role of weather and pollution. *Journal of Forensic and Legal
#'   Medicine*, 91, 102430. \doi{10.1016/j.jflm.2022.102430}
#' @seealso [kerexp()], [bufexp()], [ccross()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' m <- data.frame(x = c(0, 10, 0), y = c(0, 0, 10), pm = c(8, 12, 10))
#' idwint(m$x, m$y, m$pm, c(5, 0), c(0, 0))
#' # the nearest monitor only
#' idwint(m$x, m$y, m$pm, c(9, 1), c(0, 1), k = 1)
#' # a grid over two zones, and the zonal means
#' g <- expand.grid(x = 0:10, y = 0:10)
#' idwint(m$x, m$y, m$pm, g$x, g$y, zone = ifelse(g$x < 5, "west", "east"))
#' @export
idwint <- function(mx, my, mv, tx, ty, p = 2, k = 0, rad = Inf,
                   lonlat = FALSE, zone = NULL) {
  f <- "idwint"
  a <- .idwchk(mx, my, mv, tx, ty, p, k, rad, lonlat, f)
  p <- a$p
  k <- a$k
  lonlat <- a$lonlat
  g <- .idwzn(zone, tx, f)
  r <- .Call(C_clab_r_idwint, as.numeric(mx), as.numeric(my), as.numeric(mv),
             as.numeric(tx), as.numeric(ty), p, as.integer(k), as.numeric(rad),
             lonlat, if (is.null(g)) NULL else match(zone, g) - 1L, length(g))
  for (j in seq_along(r)) r[[j]][is.na(r[[j]])] <- NA_real_
  if (is.null(g)) return(data.frame(val = r[[1L]], used = r[[2L]]))
  data.frame(zone = g, val = r[[3L]], n = r[[4L]])
}

#' Geographically and temporally weighted regression
#'
#' The regression of Kuo and Putra (2021, eqs 4-9), after Huang, Wu and
#' Barry (2010): at each observation `i` the least-squares fit of all
#' observations weighted by a Gaussian kernel of their space-time distance,
#' so that the coefficients vary over places and periods. They relate
#' robbery, domestic violence and fraud in the local government areas of
#' New South Wales to the air quality index month by month.
#'
#' With the spatial distance \eqn{d_s}{ds} (planar, or kilometres on the
#' sphere with `lonlat`) and the time distance \eqn{d_t}{dt} between
#' observations \eqn{i} and \eqn{j},
#' \deqn{d_{ij}^2 = d_s^2 + \tau d_t^2, \qquad w_{ij} = \exp(-d_{ij}^2 /
#'   h^2), \qquad \hat\beta_i = (X^\top W_i X)^{-1} X^\top W_i
#'   y}{d_ij^2 = ds^2 + tau dt^2, w_ij = exp(-d_ij^2 / h^2), beta_i = (X'W_i
#'   X)^-1 X'W_i y}
#' (eqs 5, 7 and 8, the spatial scale set to 1), with \eqn{W_i =
#' \mathrm{diag}(w_{i1}, \dots, w_{in})}{W_i = diag(w_i1, ..., w_in)}.
#' Without `t` (or with `tau = 0`) it is geographically weighted
#' regression. With \eqn{S} the hat matrix (row \eqn{i} is \eqn{x_i^\top
#' (X^\top W_i X)^{-1} X^\top W_i}{x_i'(X'W_i X)^-1 X'W_i}) and \eqn{e_i}
#' the residuals, the scores are
#' \deqn{\mathrm{CV} = \sum_i \Big(\frac{e_i}{1 - S_{ii}}\Big)^2, \qquad
#'   \mathrm{AICc} = n \log\frac{\mathrm{RSS}}{n} + n \log(2\pi) + n
#'   \frac{n + \mathrm{tr} S}{n - 2 - \mathrm{tr} S}}{CV = sum (e_i / (1 -
#'   S_ii))^2, AICc = n log(RSS / n) + n log(2 pi) + n (n + tr S) / (n - 2 -
#'   tr S)}
#' (the CV score is eq 9, the leave-one-out residual from the fit at
#' \eqn{i} without observation \eqn{i}). Kuo and Putra choose `tau` and
#' the bandwidth `h` by cross-validation or by "the corrected Akaike
#' information criterion" without giving it; the `aicc` here is the one
#' of the GWR literature. Give several values of `h` and `tau` and the pair
#' with the smallest `crit` is fitted; all are in `grid`. The local
#' standard errors are the roots of the diagonal of
#' \deqn{\hat\sigma^2 (X^\top W_i X)^{-1} X^\top W_i^2 X (X^\top W_i
#'   X)^{-1}, \qquad \hat\sigma^2 = \frac{\mathrm{RSS}}{n - 2\,
#'   \mathrm{tr} S + \mathrm{tr}(S^\top S)}.}{sigma^2 (X'W_iX)^-1 X'W_i^2 X
#'   (X'W_iX)^-1, sigma^2 = RSS / (n - 2 tr S + tr S'S).}
#' They ignore the choice of the bandwidth, so local tests from them are
#' too optimistic; maps of local coefficients describe the data and are
#' not separate findings for each place.
#'
#' @details
#' \strong{Notation.} Observations \eqn{i, j = 1, \dots, n}{i, j = 1, ...,
#' n} at \eqn{(u_i, v_i)} and time \eqn{t_i}; \eqn{d_s} the Euclidean
#' distance of \eqn{(u, v)} (the haversine in km with `lonlat`),
#' \eqn{d_t = |t_i - t_j|}{dt = |t_i - t_j|}; \eqn{x_i} the row of the
#' regressors, an intercept first when `cons = TRUE`; \eqn{p} its length.
#'
#' \strong{Algorithm.} For each pair \eqn{(h, \tau)}{(h, tau)} of the
#' grid (all of `h` crossed with all of `tau`), every local fit is made:
#' \eqn{A_i = X^\top W_i X}{A_i = X'W_i X} inverted by Cholesky (a
#' singular \eqn{A_i} is refused), \eqn{S_{ii} = x_i^\top A_i^{-1}
#' x_i}{S_ii = x_i' A_i^-1 x_i} (\eqn{w_{ii} = 1}), the loo residual
#' \eqn{e_i / (1 - S_{ii})}{e_i / (1 - S_ii)} (exactly the residual of
#' the weighted fit at \eqn{i} without observation \eqn{i}), `trs`
#' \eqn{= \mathrm{tr} S}{= tr S}, `trss` \eqn{= \mathrm{tr}(S^\top
#' S)}{= tr(S'S)}, `edf` \eqn{= n - 2\,\mathrm{tr} S +
#' \mathrm{tr}(S^\top S)}{= n - 2 tr S + tr(S'S)} and `sigma2` \eqn{=
#' \mathrm{RSS} / \mathrm{edf}}{= RSS / edf}; `aicc` is `NaN` when
#' \eqn{n - 2 - \mathrm{tr} S \le 0}{n - 2 - tr S <= 0}. The pair with
#' the smallest `crit` (the first on ties) is refitted and returned;
#' `r2` \eqn{= 1 - \mathrm{RSS} / \sum_i (y_i - \bar y)^2}{= 1 - RSS /
#' sum (y_i - ybar)^2}. Cost \eqn{O(n^2 p^2)}{O(n^2 p^2)} per pair.
#'
#' \strong{Assumptions.} Independent errors with a common variance; the
#' coefficients vary smoothly over space and time at the scale of
#' \eqn{h}; the standard errors treat \eqn{h} and \eqn{\tau}{tau} as
#' fixed and the local fits as unbiased. No test of nonstationarity is made.
#'
#' @param y The outcome: finite numbers.
#' @param x The regressors: a numeric matrix or data frame, one row per
#'   value of `y` (columns named), or `NULL` for the constant alone.
#' @param u,v The coordinates of each observation.
#' @param t `NULL` (the default: geographically weighted regression, no
#'   time distance) or the time of each observation (numbers).
#' @param h The bandwidths tried: positive numbers.
#' @param tau The ratios of the time to the space scale tried: numbers
#'   from 0 (default 0).
#' @param crit `"cv"` or `"aicc"`: how `h` and `tau` are chosen
#'   (default `"cv"`).
#' @param lonlat `TRUE` for longitude and latitude in degrees (default `FALSE`).
#' @param cons `TRUE` for a local constant (default `TRUE`).
#' @return An object of class `gtwreg`, a list: `coef` and `se`, matrices
#'   of the local coefficients and their standard errors (one row per
#'   observation); `fit`, `resid`, `hat` and `loo` (the leave-one-out
#'   residuals); `stat`, a named vector (`h`, `tau`, `rss`, `trs`, `trss`,
#'   `sigma2`, `cv`, `aicc`, `edf`, `r2`); and `grid`, the criteria of every
#'   pair tried.
#' @references
#'   Kuo, P.-F. and Putra, I. G. B. (2021). Analyzing the relationship
#'   between air pollution and various types of crime. *PLoS ONE*, 16(8),
#'   e0255653. \doi{10.1371/journal.pone.0255653}
#'
#'   Huang, B., Wu, B. and Barry, M. (2010). Geographically and temporally
#'   weighted regression for modeling spatio-temporal variation in house
#'   prices. *International Journal of Geographical Information Science*,
#'   24(3), 383-401. \doi{10.1080/13658810802672469}
#' @seealso [sarml()], [gmoran()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' d <- expand.grid(u = 1:6, v = 1:6, t = 1:4)
#' d$aqi <- rnorm(nrow(d))
#' d$y <- 1 + (0.2 + 0.1 * d$u) * d$aqi + rnorm(nrow(d), 0, 0.3)
#' r <- gtwreg(d$y, d["aqi"], d$u, d$v, d$t, h = c(1.5, 3, 6),
#'             tau = c(0, 1))
#' r
#' r$grid
#' @export
gtwreg <- function(y, x, u, v, t = NULL, h, tau = 0, crit = "cv",
                   lonlat = FALSE, cons = TRUE) {
  f <- "gtwreg"
  a <- .gtchk(y, x, u, v, t, cons, f)
  h <- .cknum(h, "h", f, scalar = FALSE, positive = TRUE)
  tau <- .cknum(tau, "tau", f, scalar = FALSE, min = 0)
  crit <- .ckarg(crit, c("cv", "aicc"), "crit", f)
  lonlat <- .ckflag(lonlat, "lonlat", f)
  g <- expand.grid(h = h, tau = tau)
  run <- function(hh, tt) {
    .Call(C_clab_r_gtwreg, a$x, a$y, a$u, a$v, a$t, hh, tt, lonlat)
  }
  g$cv <- NA_real_
  g$aicc <- NA_real_
  for (i in seq_len(nrow(g))) {
    s <- run(g$h[i], g$tau[i])$stat
    g$cv[i] <- s[["cv"]]
    g$aicc[i] <- s[["aicc"]]
  }
  b <- which.min(g[[crit]])
  if (!length(b)) .ckstop(f, "no bandwidth gives a finite `%s`", crit)
  r <- run(g$h[b], g$tau[b])
  .gtout(r, a, g, g$h[b], g$tau[b])
}

#' @export
print.gtwreg <- function(x, ...) {
  s <- x[["stat"]]
  cat("gtwreg: geographically and temporally weighted regression, h = ",
      format(s[["h"]], digits = 4), ", tau = ", format(s[["tau"]], digits = 4),
      "\nCV ", format(s[["cv"]], digits = 5), ", AICc ",
      format(s[["aicc"]], digits = 5), ", R2 ", format(s[["r2"]], digits = 3),
      ", effective parameters ", format(s[["trs"]], digits = 4),
      "\nlocal coefficients (quartiles):\n", sep = "")
  print(t(apply(x[["coef"]], 2, stats::quantile, c(0, 0.25, 0.5, 0.75, 1))))
  invisible(x)
}

#' Association rules between two categorical variables
#'
#' The rules the Apriori algorithm (Agrawal et al. 1996) finds when each
#' observation holds one level of each of two variables: `{} => {b}` and
#' `{a} => {b}` with `a` a level of one variable and `b` of the other, each
#' with its support, confidence, coverage and lift. Wongchanapai et al.
#' (2025) cut the rate of intimate partner violence and the annual PM2.5 of
#' New Jersey's municipalities into five groups each with [cut()] and kept
#' rules of "at least 10% support ... and at least 20% confidence"
#' (`minsup = 0.1`, `minconf = 0.2`, the defaults here) in R's arules
#' package; with two variables these are all its rules, the empty
#' left-hand side included as arules includes it by default (`empty`).
#'
#' Support is the share of observations holding both sides; confidence,
#' the support over that of the left-hand side (its coverage); lift, the
#' confidence over the support of the right-hand side, 1 for a side that
#' tells nothing of the other. With \eqn{N} observations,
#' \deqn{\mathrm{supp}(a \Rightarrow b) = \frac{N_{ab}}{N}, \quad
#'   \mathrm{conf} = \frac{N_{ab}}{N_a}, \quad \mathrm{cov} =
#'   \frac{N_a}{N}, \quad \mathrm{lift} = \frac{N_{ab} N}{N_a N_b},}{supp =
#'   N_ab / N, conf = N_ab / N_a, cov = N_a / N, lift = N_ab N / (N_a N_b),}
#' with \eqn{N_{ab}}{N_ab} the observations holding both levels and
#' \eqn{N_a}, \eqn{N_b} each (for \eqn{\{\} \Rightarrow b}{{} => b},
#' \eqn{N_a = N}). A rule is an association in these data, not a cause. Two
#' levels of one variable never occur together, so no rule joins them, and a
#' pair of levels never observed together is no rule.
#'
#' @details
#' \strong{Notation.} Observations \eqn{i = 1, \dots, N}{i = 1, ..., N}
#' with one level \eqn{a} of `x` and one level \eqn{b} of `y`; the items
#' are the levels of either variable, named `name=level`.
#'
#' \strong{Algorithm.} One cross-tabulation gives \eqn{N_a}, \eqn{N_b}
#' and \eqn{N_{ab}}{N_ab}. The candidate rules are \eqn{\{\} \Rightarrow
#' b}{{} => b} for every level of either variable (with `empty`), and
#' \eqn{a \Rightarrow b}{a => b} for every pair of levels of the two
#' variables in either direction; a rule is kept when its support is at
#' least `minsup` and its confidence at least `minconf` (the same
#' thresholds as Apriori, which with two variables finds exactly these rules).
#'
#' \strong{Assumptions.} None beyond the counts: the measures are
#' descriptive shares of these data, with no sampling error or test, and
#' a rule found among many candidates can be chance.
#'
#' @param x,y The two variables: factors (their levels, in order) or
#'   vectors (their sorted values), one value per observation, no `NA`.
#' @param minsup,minconf The least support and confidence, from 0 to 1
#'   (defaults 0.1 and 0.2).
#' @param empty `TRUE` to keep the rules with an empty left-hand side
#'   (default `TRUE`).
#' @param nm The names of the two variables in the items
#'   (default `c("x", "y")`).
#' @return A data frame, one row per rule: `lhs`, `rhs` (items `"name=level"`,
#'   `""` for the empty set), `support`, `confidence`, `coverage`, `lift`
#'   and `count`.
#' @references
#'   Agrawal, R., Mannila, H., Srikant, R., Toivonen, H. and Verkamo, A. I.
#'   (1996). Fast discovery of association rules. In *Advances in Knowledge
#'   Discovery and Data Mining*, 307-328. AAAI Press.
#'
#'   Wongchanapai, P., Green, R., Ku, C. S., Peltier, M. R. and Ranjan, S.
#'   (2025). Air pollution and intimate partner violence in New Jersey:
#'   examining the evidence. *Psychology of Violence*, 15(6), 682-688.
#'   \doi{10.1037/vio0000653}
#' @seealso [ctabx()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' pm <- cut(rnorm(200), 5, labels = c("vl", "l", "m", "mh", "vh"))
#' ipv <- cut(rnorm(200), 5, labels = c("vl", "l", "m", "mh", "vh"))
#' asrule(pm, ipv, nm = c("pm25", "ipv"))
#' @export
asrule <- function(x, y, minsup = 0.1, minconf = 0.2, empty = TRUE,
                   nm = c("x", "y")) {
  f <- "asrule"
  a <- .archk(x, y, minsup, minconf, empty, nm, f)
  lx <- .arlev(x)
  ly <- .arlev(y)
  r <- .Call(C_clab_r_asrule, match(as.character(x), as.character(lx)) - 1L,
             length(lx), match(as.character(y), as.character(ly)) - 1L,
             length(ly), a$minsup, a$minconf, a$empty)
  it <- c(paste0(nm[1L], "=", lx), paste0(nm[2L], "=", ly))
  # the empty left-hand side is -1: index 0 would drop out of the labels
  lh <- it[pmax(r$lhs, 0L) + 1L]
  lh[r$lhs < 0L] <- ""
  data.frame(lhs = lh, rhs = it[r$rhs + 1L], support = r$out[, 1L],
             confidence = r$out[, 2L], coverage = r$out[, 3L],
             lift = r$out[, 4L], count = r$out[, 5L])
}

#' The checks of idwint() in its order: the monitors, the targets, p, k,
#' rad and lonlat; list(p, k, lonlat) as checked.
#' @noRd
.idwchk <- function(mx, my, mv, tx, ty, p, k, rad, lonlat, f) {
  .cknum(mx, "mx", f, scalar = FALSE)
  .cknum(my, "my", f, scalar = FALSE)
  if (!is.numeric(mv) || length(my) != length(mx) ||
        length(mv) != length(mx)) {
    .ckstop(f, "`mx`, `my` and `mv` must be numeric vectors of one length")
  }
  .cknum(tx, "tx", f, scalar = FALSE)
  .cknum(ty, "ty", f, scalar = FALSE)
  if (length(ty) != length(tx)) .ckstop(f, "`tx` and `ty` must have one length")
  p <- .cknum(p, "p", f, min = 0)
  k <- .cknum(k, "k", f, min = 0, max = 2147483647, whole = TRUE)
  if (!is.numeric(rad) || length(rad) != 1L || is.na(rad) || rad <= 0) {
    .ckstop(f, "`rad` must be a positive number or Inf")
  }
  list(p = p, k = k, lonlat = .ckflag(lonlat, "lonlat", f))
}

#' The zones of idwint()'s targets, sorted (NULL without zone).
#' @noRd
.idwzn <- function(zone, tx, f) {
  if (is.null(zone)) return(NULL)
  if (!is.atomic(zone) || length(zone) != length(tx) || anyNA(zone)) {
    .ckstop(f, "`zone` must give the zone of each target, with no NA")
  }
  sort(unique(zone))
}

#' The checks of asrule() in its order; list(minsup, minconf, empty).
#' @noRd
.archk <- function(x, y, minsup, minconf, empty, nm, f) {
  if (!is.atomic(x) || !is.atomic(y) || length(x) != length(y) ||
        !length(x) || anyNA(x) || anyNA(y)) {
    .ckstop(f, "`x` and `y` must be vectors of one length and no NA")
  }
  minsup <- .cknum(minsup, "minsup", f, min = 0, max = 1)
  minconf <- .cknum(minconf, "minconf", f, min = 0, max = 1)
  empty <- .ckflag(empty, "empty", f)
  if (!is.character(nm) || length(nm) != 2L || anyNA(nm)) {
    .ckstop(f, "`nm` must be two names")
  }
  list(minsup = minsup, minconf = minconf, empty = empty)
}

#' The items of one column of asrule(): a factor's levels, else the sorted
#' values.
#' @noRd
.arlev <- function(x) if (is.factor(x)) levels(x) else sort(unique(x))

#' The checks of gtwreg() in its order: the outcome, the regressors (with
#' the constant first), the coordinates and the times, as doubles.
#' @noRd
.gtchk <- function(y, x, u, v, t, cons, f) {
  .cknum(y, "y", f, scalar = FALSE)
  n <- length(y)
  cons <- .ckflag(cons, "cons", f)
  if (!is.null(x) && !is.numeric(x) && !is.data.frame(x)) {
    .ckstop(f, "`x` must be finite numbers, one row per value of `y`")
  }
  xm <- if (is.null(x)) matrix(0, n, 0) else as.matrix(x)
  if (!is.numeric(xm) || nrow(xm) != n || anyNA(xm) || !all(is.finite(xm))) {
    .ckstop(f, "`x` must be finite numbers, one row per value of `y`")
  }
  if (is.null(colnames(xm)) && ncol(xm)) {
    colnames(xm) <- paste0("x", seq_len(ncol(xm)))
  }
  if (cons) xm <- cbind("(const)" = 1, xm)
  # an integer (or logical) matrix is numbers too; the core reads doubles
  storage.mode(xm) <- "double"
  if (!ncol(xm)) .ckstop(f, "the model needs `x` or `cons = TRUE`")
  .cknum(u, "u", f, scalar = FALSE)
  .cknum(v, "v", f, scalar = FALSE)
  if (length(u) != n || length(v) != n) {
    .ckstop(f, "`u` and `v` must have one value per value of `y`")
  }
  if (!is.null(t)) {
    .cknum(t, "t", f, scalar = FALSE)
    if (length(t) != n) .ckstop(f, "`t` must have one value per value of `y`")
  }
  if (n <= ncol(xm) + 1L) {
    .ckstop(f, "the model needs more observations than coefficients plus one")
  }
  list(y = as.numeric(y), x = xm, u = as.numeric(u), v = as.numeric(v),
       t = if (is.null(t)) NULL else as.numeric(t))
}

#' The result of gtwreg() from the kernel's r at the chosen h and tau.
#' @noRd
.gtout <- function(r, a, g, h, tau) {
  cn <- colnames(a$x)
  dimnames(r$coef) <- dimnames(r$se) <- list(NULL, cn)
  r$loo[is.na(r$loo)] <- NA_real_
  s <- r$stat
  s <- c(h = h, tau = tau, s,
         r2 = 1 - s[["rss"]] / sum((a$y - mean(a$y))^2))
  structure(list(coef = r$coef, se = r$se, fit = r$fit, resid = a$y - r$fit,
                 hat = r$hat, loo = r$loo, stat = s, grid = g),
            class = "gtwreg")
}
