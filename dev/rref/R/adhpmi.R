#' Insect age for a minimum post-mortem interval: degree hours and growth curves
#'
#' Estimates how long before collection immature insects started
#' developing, from a temperature series at the scene: by accumulated
#' degree hours (ADH) against the user's required ADH for the observed
#' stage (`method = "adh"`), or by reconstructing the expected larval
#' length under the varying temperatures from the user's constant-temperature
#' growth curves and choosing the hatching time whose expected length best
#' fits the measured larvae (`method = "curve"`, Pigoli, Hall and Aston
#' 2020, sec. 19.3 and 19.6).
#'
#' Errors: missing or non-finite temperatures; `udt` not above `ldt`;
#' `curv` not `length(tg)` by `length(tc)`; `tc` or `tg` not increasing; a
#' temperature outside `tc`.
#'
#' @section Setting and notation:
#' The temperature series \eqn{T_1, \dots, T_n}{T_1, ..., T_n} (`temp`), oldest
#' first, each the temperature over a step of \eqn{\Delta}{dt} hours (`dt`),
#' the last step ending at collection. "Hours before collection" of the
#' start of step \eqn{i}{i} is \eqn{(n - i + 1) \Delta}{(n - i + 1) dt}. The
#' temperature is taken as constant within a step.
#'
#' @section Accumulated degree hours (method = "adh"):
#' With lower and upper developmental thresholds \eqn{L}{ldt} (`ldt`) and
#' \eqn{U}{udt} (`udt`), step \eqn{i}{i} contributes \eqn{g_i \Delta}{g_i
#' dt}, \eqn{g_i = \max(0, \min(T_i, U) - L)}{g_i = max(0, min(T_i, udt) -
#' ldt)} (the "horizontal cut-off" at the upper threshold), and
#' \deqn{A_j = \Delta \sum_{i = n - j + 1}^{n} g_i, \quad j = 1, \dots,
#' n,}{A_j = dt sum over i = n - j + 1, ..., n of g_i, j = 1, ..., n,}
#' is the ADH accumulated over the last \eqn{j}{j} steps. For a required
#' amount \eqn{R}{R} (`req`, from the species' reference data for the stage
#' observed) the start is the time \eqn{h}{h} before collection at which the
#' backward accumulation reaches \eqn{R}{R}: with \eqn{j}{j} the first step
#' with \eqn{A_j \ge R}{A_j >= R},
#' \deqn{h = (j - 1) \Delta + (R - A_{j - 1}) / g_{n - j + 1}, \quad A_0 =
#' 0,}{h = (j - 1) dt + (R - A_(j - 1)) / g_(n - j + 1), A_0 = 0,}
#' exact under constant temperature within the step; `NA` when the series
#' never accumulates \eqn{R}{R}. Several values of `req` (a range for the
#' stage) give several starts. ADH divided by 24 are degree days (ADD).
#'
#' @section Growth-curve reconstruction (method = "curve"):
#' The user gives constant-temperature mean growth curves
#' \eqn{\mathcal{L}_{T^*_k}(u)}{L_Tk(u)}, larval length at time \eqn{u}{u}
#' after hatching, on a common grid \eqn{u_1 < \dots < u_G}{u_1 < ... < u_G}
#' (`tg`) for temperatures \eqn{T^*_1 < \dots < T^*_K}{T*_1 < ... < T*_K}
#' (`tc`): `curv[g, k]`. For a temperature \eqn{T}{T} between
#' \eqn{T^*_k}{T*_k} and \eqn{T^*_{k+1}}{T*_(k+1)} the curve is interpolated
#' linearly in temperature at each grid time,
#' \deqn{\mathcal{L}_T(u_g) = \frac{T^*_{k+1} - T}{T^*_{k+1} - T^*_k}
#' \mathcal{L}_{T^*_k}(u_g) + \frac{T - T^*_k}{T^*_{k+1} - T^*_k}
#' \mathcal{L}_{T^*_{k+1}}(u_g),}{L_T(u_g) = ((T*_(k+1) - T) L_Tk(u_g) + (T
#' - T*_k) L_T(k+1)(u_g)) / (T*_(k+1) - T*_k),}
#' and linearly in \eqn{u}{u} between grid times. This differs from the
#' handbook's interpolation: Pigoli et al. first register the curves
#' (landmark warping of hatching, peak and pupation times) and interpolate
#' the shapes and the warping functions separately; without registration,
#' interpolating curves whose peaks fall at different times blurs the
#' peak. Give curves at temperatures close enough, or already registered,
#' for the interpolation to be adequate. Smoothing the experimental data
#' into curves is also left to the user.
#'
#' The expected length under the series started at step \eqn{s}{s} follows
#' eq. 19.1 by Euler steps of \eqn{\Delta}{dt}:
#' \deqn{\ell_s = \mathcal{L}_{T_s}(u_1), \quad \ell_{i+1} = \ell_i +
#' \Delta \, \mathcal{L}'_{T_i}\big(\mathcal{L}_{T_i}^{-1}(\ell_i)\big), \quad
#' i = s, \dots, n,}{l_s = L_T_s(u_1), l_(i+1) = l_i + dt L'_T_i(inverse of
#' L_T_i at l_i), i = s, ..., n,}
#' the growth rate of the constant-temperature curve at the point where it
#' has the current length. The inverse is taken on the rising part of the
#' curve (up to its maximum) while the larva feeds and on the falling part
#' (post-feeding shrinkage) once the length has reached the maximum of the
#' current curve; the derivative is the slope of the grid segment that
#' holds the length; a length beyond the end of the falling part, or a
#' curve with no fall after a reached maximum, grows at rate 0. The
#' handbook states the recursion; the phase rule is this function's.
#'
#' With measured lengths \eqn{Y_1, \dots, Y_m}{Y_1, ..., Y_m} (`y`) at
#' collection, the criterion for a start at step \eqn{s}{s} is (eq. 19.3)
#' \deqn{Q(s) = \sum_{i=1}^{m} (\ell_{n+1}(s) - Y_i)^2,}{Q(s) = sum_i
#' (l_(n+1)(s) - Y_i)^2,}
#' and the estimate is the admissible \eqn{s}{s} minimising it, reported as
#' hours before collection; ties go to the latest start. `post = TRUE`
#' admits only starts whose reconstructed larva is in the falling phase at
#' collection, `post = FALSE` only those still feeding, `NA` all.
#' Candidates are the starts of the last `nmax` steps (all by default).
#' Cost: \eqn{O(n^2 G)}{O(n^2 G)} for \eqn{n}{n} candidate starts.
#'
#' @section Algorithm:
#' `"adh"`: the rates \eqn{g_i}{g_i} are reversed so that the first is the
#' step ending at collection, their cumulative sum times \eqn{\Delta}{dt}
#' gives \eqn{A_1, \dots, A_n}{A_1, ..., A_n}, and for each value of `req`
#' the first \eqn{j}{j} with \eqn{A_j \ge R}{A_j >= R} is found by a linear
#' scan and the start interpolated within that step as above (that step
#' has \eqn{g > 0}{g > 0}, since \eqn{A_{j-1} < R \le A_j}{A_(j-1) < R <=
#' A_j}); \eqn{O(n)}{O(n)} per value. No iteration.
#'
#' `"curve"`: (1) for every step \eqn{i}{i} the curve at \eqn{T_i}{T_i} is
#' formed on the grid by the interpolation in temperature (a temperature
#' equal to the last of `tc` takes that column); (2) for each candidate
#' start \eqn{s = n, n - 1, \dots}{s = n, n - 1, ...} (latest first) the
#' Euler recursion runs from \eqn{s}{s} to \eqn{n}{n} with the phase rule,
#' a length within \eqn{10^{-9} \max(|\mathcal{L}|_\infty, 1)}{1e-9
#' max(max |L|, 1)} of the curve's maximum counting as having reached it;
#' (3) \eqn{Q(s)}{Q(s)} is computed for each, and the admissible minimum
#' taken (the first, so the latest start, among equal values). The
#' recursion is a fixed number of steps; nothing is iterated to convergence.
#'
#' @section Assumptions and what is not done:
#' The scene temperatures are those the insects experienced; development
#' is linear in temperature between the thresholds (ADH) or follows the
#' local dynamics of eq. 19.1 (curves). No interval is given: the
#' asymptotic interval of Pigoli et al. (2017) is not printed in the
#' handbook and is not implemented (the criterion profile `prof` shows how
#' flat it is). Nonlinear development models (Sharpe-DeMichele, logistic,
#' GAM) and spectral ageing are not provided. Missing temperatures are refused.
#'
#' @param temp Temperatures (degrees Celsius), oldest first, one per step,
#'   the last step ending at collection: finite numbers.
#' @param dt Step length in hours: positive. Default `1`.
#' @param ldt,udt Lower and upper developmental thresholds (`"adh"`):
#'   numbers, `ldt` below `udt` (`udt` may be `Inf`). Default `udt = Inf`.
#' @param req Required ADH for the stage observed (`"adh"`): positive numbers.
#' @param method `"adh"` (the default) or `"curve"`.
#' @param curv Growth curves (`"curve"`): a numeric matrix, one row per
#'   grid time of `tg`, one column per temperature of `tc`.
#' @param tc Temperatures of the columns of `curv`: increasing, covering
#'   every value of `temp`.
#' @param tg Times after hatching (hours) of the rows of `curv`:
#'   increasing, at least two.
#' @param y Larval lengths measured at collection (`"curve"`), in the units
#'   of `curv`.
#' @param post `TRUE`, `FALSE` or `NA`: whether the larvae were seen to be
#'   post-feeding (see the growth-curve section). Default `NA`.
#' @param nmax `NULL` (every step a candidate start), or the number of most
#'   recent steps to consider.
#' @return A list of class `adhpmi` (plot method [plot.adhpmi()]). For
#'   `"adh"`: `adh`, a data frame of `before` (hours
#'   before collection, \eqn{j \Delta}{j dt}) and `adh` (\eqn{A_j}{A_j});
#'   `start`, the hours before collection at which each `req` is reached
#'   (`NA` where never). For `"curve"`, a list: `start`, the estimated
#'   hatching time in hours before collection (`NA` when no start is
#'   admissible); `len`, its reconstructed length at collection; `prof`, a
#'   data frame of `before`, `len`, `post` (falling phase at collection),
#'   `crit` (\eqn{Q}{Q}) and `ok` (admissible), one row per candidate.
#' @references
#'   Pigoli, D., Hall, M. J. R. and Aston, J. A. D. (2020). Estimation of
#'   insect age for assessing minimum post-mortem interval in forensic
#'   entomology casework. In Banks, D., Kafadar, K., Kaye, D. H. and
#'   Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 19.
#'   Chapman and Hall/CRC, Boca Raton. Sections 19.3 and 19.6.
#'   \doi{10.1201/9780367527709-19}
#'
#'   Pigoli, D., Aston, J. A. D., Ferraty, F., Mazumder, A., Richards, C.
#'   and Hall, M. J. R. (2017). Estimation of temperature-dependent growth
#'   profiles for the assessment of time of hatching in forensic
#'   entomology. arXiv:1709.00623. \doi{10.48550/arXiv.1709.00623}
#' @seealso [pmrrat()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' adhpmi(rep(16, 240), ldt = 1, req = c(1800, 3600))$start
#' tg <- seq(0, 200, by = 10)
#' cv <- cbind(pmin(tg / 10, 15), pmin(tg / 5, 15))
#' set.seed(1)
#' r <- adhpmi(rep(c(12, 18), each = 40), method = "curve", curv = cv,
#'             tc = c(10, 20), tg = tg, y = rnorm(10, 9, 0.5))
#' r$start
#' @export
adhpmi <- function(temp, dt = 1, ldt = NULL, udt = Inf, req = NULL,
                   method = c("adh", "curve"), curv = NULL, tc = NULL,
                   tg = NULL, y = NULL, post = NA, nmax = NULL) {
  fn <- "adhpmi"
  method <- .ckmarg("method", fn)
  temp <- .cknum(temp, "temp", fn, scalar = FALSE)
  dt <- .cknum(dt, "dt", fn, positive = TRUE)
  if (method == "adh") {
    return(structure(.adh(temp, dt, ldt, udt, req, fn), class = "adhpmi"))
  }
  if (!is.logical(post) || length(post) != 1L) {
    .ckstop(fn, "`post` must be TRUE, FALSE or NA")
  }
  n <- length(temp)
  if (!is.null(nmax)) {
    n <- min(n, .cknum(nmax, "nmax", fn, min = 1, whole = TRUE))
  }
  g <- .adcck(curv, tc, tg, temp, fn)
  y <- .cknum(y, "y", fn, scalar = FALSE)
  structure(.adcurve(temp, dt, g, y, post, n), class = "adhpmi")
}

#' Accumulated degree hours backwards from collection and the times at
#' which the required amounts are reached.
#' @noRd
.adh <- function(temp, dt, ldt, udt, req, fn) {
  if (is.null(ldt)) .ckstop(fn, "`ldt` must be given for method = \"adh\"")
  ldt <- .cknum(ldt, "ldt", fn)
  if (!is.numeric(udt) || length(udt) != 1L || is.na(udt) || udt <= ldt) {
    .ckstop(fn, "`udt` must be one number above `ldt`")
  }
  gi <- pmax(0, pmin(temp, udt) - ldt)
  n <- length(temp)
  gb <- rev(gi)
  a <- cumsum(gb) * dt
  st <- NULL
  if (!is.null(req)) {
    req <- .cknum(req, "req", fn, scalar = FALSE, positive = TRUE)
    st <- vapply(req, function(r) {
      j <- which(a >= r)[1L]
      if (is.na(j)) {
        return(NA_real_)
      }
      a0 <- if (j > 1L) a[j - 1L] else 0
      (j - 1) * dt + (r - a0) / gb[j]
    }, 0)
  }
  list(adh = data.frame(before = seq_len(n) * dt, adh = a), start = st)
}

#' The checked growth curves of adhpmi(): the curve of every temperature of
#' the series on the grid (one row per step), interpolated in temperature.
#' @noRd
.adcck <- function(curv, tc, tg, temp, fn) {
  if (is.null(curv) || is.null(tc) || is.null(tg)) {
    .ckstop(fn, "`curv`, `tc` and `tg` must be given for method = \"curve\"")
  }
  tc <- .cknum(tc, "tc", fn, scalar = FALSE)
  tg <- .cknum(tg, "tg", fn, scalar = FALSE)
  if (length(tg) < 2L || any(diff(tg) <= 0)) {
    .ckstop(fn, "`tg` must be at least two increasing times")
  }
  if (any(diff(tc) <= 0)) .ckstop(fn, "`tc` must be increasing")
  if (!is.matrix(curv) || !is.numeric(curv) || anyNA(curv) ||
        nrow(curv) != length(tg) || ncol(curv) != length(tc)) {
    .ckstop(fn, "`curv` must be a %d by %d numeric matrix (`tg` by `tc`)",
            length(tg), length(tc))
  }
  if (any(temp < tc[1L] | temp > tc[length(tc)])) {
    .ckstop(fn, "every temperature must lie within `tc` (%s to %s)",
            format(tc[1L]), format(tc[length(tc)]))
  }
  # curve of each step: weights of the two neighbouring columns
  k <- if (length(tc) == 1L) {
    rep(1L, length(temp))
  } else {
    pmin(findInterval(temp, tc), length(tc) - 1L)
  }
  w <- if (length(tc) == 1L) {
    rep(0, length(temp))
  } else {
    (temp - tc[k]) / (tc[k + 1L] - tc[k])
  }
  k2 <- pmin(k + 1L, length(tc))
  cs <- t(curv[, k, drop = FALSE]) * (1 - w) + t(curv[, k2, drop = FALSE]) * w
  list(cs = unname(cs), tg = tg)
}

#' Growth rate on curve c (grid tg) at length l in phase f (FALSE rising,
#' TRUE falling): the slope and the new phase.
#' @noRd
.adrate <- function(c, tg, l, f) {
  ng <- length(c)
  ip <- which.max(c)
  sl <- diff(c) / diff(tg)
  # note: a length within rounding of the maximum has reached it
  tl <- 1e-9 * max(abs(c), 1)
  if (!f && l < c[ip] - tl) {
    i <- which(c[-ng] <= l & c[-1L] > l & seq_len(ng - 1L) < ip)[1L]
    if (is.na(i)) i <- 1L
    return(list(r = sl[i], f = FALSE))
  }
  fall <- ip < ng && c[ip + 1L] < c[ip]
  if (!f && !fall) {
    return(list(r = 0, f = FALSE))
  }
  if (!fall) {
    return(list(r = 0, f = TRUE))
  }
  idx <- seq.int(ip, ng - 1L)
  if (l >= c[ip] - tl) {
    return(list(r = sl[ip], f = TRUE))
  }
  i <- idx[c[idx] >= l - tl & c[idx + 1L] < l - tl][1L]
  list(r = if (is.na(i)) 0 else sl[i], f = TRUE)
}

#' The reconstructed length at collection for each candidate start and the
#' least-squares start.
#' @noRd
.adcurve <- function(temp, dt, g, y, post, nmax) {
  nt <- length(temp)
  js <- seq_len(nmax)
  len <- numeric(nmax)
  fl <- logical(nmax)
  for (j in js) {
    s <- nt - j + 1L
    l <- g$cs[s, 1L]
    f <- FALSE
    for (i in s:nt) {
      q <- .adrate(g$cs[i, ], g$tg, l, f)
      l <- l + dt * q$r
      f <- q$f
    }
    len[j] <- l
    fl[j] <- f
  }
  crit <- vapply(len, function(l) sum((l - y)^2), 0)
  ok <- if (is.na(post)) rep(TRUE, nmax) else fl == post
  b <- js * dt
  st <- NA_real_
  ln <- NA_real_
  if (any(ok)) {
    i <- which(ok)[which.min(crit[ok])]
    st <- b[i]
    ln <- len[i]
  }
  list(start = st, len = ln,
       prof = data.frame(before = b, len = len, post = fl, crit = crit,
                         ok = ok))
}
