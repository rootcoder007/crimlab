# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# Thin R wrappers of kernels of the C++ port that only the tests call:
# the package itself calls the kernels directly, so these live here, out
# of the package's R code. Each is the wrapper the R file held.

# from R/adhpmi.R
# Growth rate on curve c (grid tg) at length l in phase f: list(r, f).
# @noRd
.adrate <- function(c, tg, l, f) {
  .Call(C_clab_r_adrate, as.double(c), as.double(tg), as.double(l),
        as.logical(f))
}

# from R/cmcnt.R
# b rotated by t degrees about its centre, bilinear, NA outside.
# @noRd
.cmrot <- function(b, t) {
  storage.mode(b) <- "double"
  .Call(C_clab_r_cmrot, b, as.double(t))
}

# from R/ediv.R
# The best split over all segments: c(tau, Q), or NA when none fits
# (C++, src/edk.h). Segments are the pairs (sg\[1\], sg\[2\]),
# (sg\[3\], sg\[4\]), ...
# @noRd
.edbest <- function(d, sg, ms) {
  storage.mode(d) <- "double"
  .Call(C_clab_r_edbest, d, as.double(sg), as.double(ms))
}

# from R/ediv.R
# A permutation within each segment from uniforms u (order of u; C++,
# src/edk.h).
# @noRd
.edperm <- function(sg, u) .Call(C_clab_r_edperm, as.double(sg), as.double(u))

# from R/esta.R
# The tipping points: the roots nearest 0 of (e - m + c delta)^2 =
# z^2 (v + q delta^2), below and above.
# @noRd
.estip <- function(k, z, null) {
  r <- .Call(C_clab_r_svk, "estpk",
             list(e = k[["e"]], c = k[["c"]], q = k[["q"]], v = k[["v"]],
                  z = z, null = null))$tip
  c(down = r[[1L]], up = r[[2L]])
}

# from R/esta.R
# The NB2 log-likelihood at t = log(alpha).
# @noRd
.esnbll <- function(t, y, mu) {
  .Call(C_clab_r_svk, "esnbl", list(t = t, y = y, mu = mu))$ll
}

# from R/esta.R
# The first and second derivatives of the NB2 log-likelihood in t.
# @noRd
.esnbg <- function(t, y, mu) {
  .Call(C_clab_r_svk, "esnbd", list(t = t, y = y, mu = mu))$gh
}

# from R/esta.R
# One Newton step on t, halved until the likelihood does not fall. A
# fall within the rounding of the sum (1e-10 of it) is none: near the
# maximum the gain of a step is below the last digits of the likelihood,
# and halving there would stop the search short of the maximum.
# @noRd
.esnbt <- function(t, y, mu) {
  .Call(C_clab_r_svk, "esnbn", list(t = t, y = y, mu = mu))$t
}

# from R/esta.R
# The means of the coefficients b, or the refusal when not finite.
# @noRd
.esnbm <- function(x, b, off, fn) {
  mu <- exp(.eslin(x[, -1L, drop = FALSE], b, off))
  if (!all(is.finite(mu)) || any(mu <= 0)) {
    .ckstop(fn, "no fit: the estimates leave the finite range")
  }
  mu
}

# from R/ewacc.R
# One end of the likelihood-ratio interval of ewacc(): `e` (0 or 1) when
# the deviance `dv` stays below the cut-off up to it, else the root of
# `dv` between the maximum `th` and `e`.
# @keywords internal
# @noRd
.ewend <- function(e, th, dv) {
  if (e == th || !is.finite(dv(e)) || dv(e) > 0) {
    if (e == th) {
      return(e)
    }
    return(stats::uniroot(function(t) {
      d <- dv(t)
      if (is.finite(d)) d else 1e300
    }, sort(c(th, e)), tol = 1e-12)$root)
  }
  e
}

# from R/itsreg.R
# The automatic lag of the Newey-West variance, for its test: the
# computation is in src/its.h.
# @noRd
.itlag <- function(h) {
  .Call(C_clab_r_svk, "itlag", list(h = as.numeric(h)))[["l"]]
}

# from R/jdg2.R
# The smallest x at which the piecewise linear function through (xs,
# ys), monotone, first reaches the value v: ys falling to v (down) or
# rising to v; NA when it never does.
# @noRd
.j2inv <- function(xs, ys, v, down = TRUE) {
  .j2k("inv", xs = as.double(xs), ys = as.double(ys), v = as.double(v),
       down = down)[["v"]]
}

# from R/jdgbal.R
# One-sample Kolmogorov-Smirnov statistic of p against the uniform and
# its asymptotic p-value.
# @noRd
.j2ks <- function(p) {
  k <- .j2k("ks", p = as.double(p))$v
  k[is.na(k)] <- NaN
  stats::setNames(k, c("d", "p", "m"))
}

# from R/jdgbal.R
# P(K > t) for Kolmogorov's distribution.
# @noRd
.j2pk <- function(t) .j2k("pk", t = as.double(t))$v

# from R/lckbox.R
# Sizes by largest remainder: floor(p r), the rest one each to the
# largest fractional parts (ties to the earlier).
# @noRd
.j2size <- function(p, r) .j2k("size", p = as.double(p), r = as.double(r))$v

# from R/lrperf.R
# AUC by Mann-Whitney and its DeLong interval.
# @noRd
.lpauc <- function(s, d, z) {
  .Call(C_clab_r_svk, "lpauk", list(s = as.double(s), d = as.double(d), z = z))
}

# from R/lrperf.R
# The equal error rate of the lower convex hull of the DET points.
# @noRd
.lpeer <- function(det) {
  .Call(C_clab_r_svk, "lpeek", list(fpr = as.double(det[["fpr"]]),
                                    fnr = as.double(det[["fnr"]])))
}

# from R/mlvlgt.R
# The Newton step for the negative Hessian A and gradient g, A's
# diagonal inflated until it is positive definite.
# @noRd
.mlvstp <- function(A, g) {
  .Call(C_clab_r_svk, "mlvstp", list(a = A, g = g))$s
}

# from R/mnlogt.R
# The weighted log-likelihood at B.
# @noRd
.mnlll <- function(X, B, yc, w) {
  sum(w * .mnlp(X, B)$lp[cbind(seq_along(yc), yc + 1L)])
}

# from R/mnlogt.R
# The step s from B, halved while it lowers the log-likelihood.
# @noRd
.mnlhalf <- function(X, B, s, yc, w, ll) {
  .Call(C_clab_r_svk, "mnlhalf",
        list(x = X, b = B, s = s, yc = yc, w = w, ll = ll))
}

# from R/rskhul.R
# The ROC points of a group's path p (vertex j flags the j highest
# distinct scores): cut, fp, tp (counts) and the indices of the upper
# and lower hull, left to right, by the monotone chain on the counts.
# @noRd
.rkroc <- function(p) {
  m <- length(p$u)
  h <- .Call(C_clab_r_svk, "rkroc",
             list(fp = as.double(p$fp), tp = as.double(p$tp)))
  list(cut = c(p$u, -Inf)[seq_len(m + 1L)], fp = p$fp, tp = p$tp,
       up = h$up, lo = h$lo, nn = p$nn, np = p$np)
}

# from R/rskhul.R
# The least false positive count on a group's upper hull at true
# positive count t: the rules and weights.
# @noRd
.rkhinv <- function(r, t) {
  .Call(C_clab_r_svk, "rkhinv",
        list(fp = as.double(r$fp), tp = as.double(r$tp),
             up = as.double(r$up), t = as.double(t)))
}

# from R/rskslm.R
# The continuous relaxation: least mean weighted logistic loss over the
# box |b| <= imax, |lam_j| <= cmax, by cyclic coordinate descent with
# projected Newton steps halved until the loss does not rise by more than
# its rounding (64 eps max(1, |f|): near the optimum a Newton step lowers
# the loss by less than that, and a strict test would stop the descent
# where the rounding of the sum says so, at a gradient of 1e-8 or so); at
# most 500 sweeps, stopping when no coordinate moves by more than 1e-12.
# Returns the point, its loss and the lower bound
# f(beta) + sum_j min over the box of g_j (u_j - beta_j), valid for any
# beta since the loss is convex.
# @noRd
.rkrlx <- function(x, m, w, a) {
  storage.mode(x) <- "double"
  .Call(C_clab_r_svk, "rkrlx",
        list(x = x, m = as.double(m), w = as.double(w),
             imax = as.double(a$imax), cmax = as.double(a$cmax)))
}

# from R/rskslm.R
# Expected calibration error: the mean over cases of |p_i - the observed
# rate among the cases with the same score|.
# @noRd
.rkece <- function(z, y, p) {
  .Call(C_clab_r_svk, "rkece",
        list(z = as.double(z), y = as.double(y), p = as.double(p)))$v
}

# from R/rskval.R
# The paired comparison of the scores a and s2 of the rows (outcomes
# y, weights w), labelled g; all NA unless both outcomes are present.
# @noRd
.rvpair <- function(a, s2, y, w, g, both) {
  if (!both) {
    return(data.frame(grp = g, auc1 = NA_real_, auc2 = NA_real_,
                      dif = NA_real_, se = NA_real_, z = NA_real_,
                      p = NA_real_))
  }
  o <- .rvk(a, y, w, rep(1L, length(y)), character(), s2, NULL, FALSE, 2,
            NULL, NULL, 1, 1, 0.95)[["pair"]]
  o[["grp"]] <- g
  .rvzp(o)
}

# from R/vodprp.R
# The sun at Julian day jd: declination (radians) and equation of time
# (minutes), by the equations of the NOAA calculator: the kernel vdpk
# (src/sk4.h).
# @noRd
.vdpos <- function(jd) {
  .Call(C_clab_r_svk, "vdpk", list(jd = as.double(jd)))
}

# from R/vodprp.R
# Sunrise, sunset, dawn and dusk in minutes UTC, and whether the sun
# stays above (-1) or below (1) the horizon (`sh`) and the twilight
# altitude (`st`) all day: the kernel vdsn (src/sk4.h).
# @noRd
.vdsun <- function(jd, lat, lon, zen) {
  .Call(C_clab_r_svk, "vdsn", list(jd = as.double(jd), lat = lat, lon = lon,
                                   zen = zen))
}

# from R/vodprp.R
# Logistic regression of y on the columns of x by iteratively
# reweighted least squares: coefficients and variance (cluster-robust
# with `cl`); NULL without convergence or with separation. The kernel
# vdlk (src/sk4.h).
# @noRd
.vdlgt <- function(x, y, cl = NULL) {
  f <- .Call(C_clab_r_svk, "vdlk", list(
    x = x, y = as.double(y),
    cl = if (!is.null(cl)) as.double(match(cl, unique(cl)))
  ))
  if (f[["ok"]]) f[c("b", "v")]
}

# from R/hwex.R
# The log of Levene's probability of a table of genotype codes, less its
# constant: H log 2 - sum log n_uv! (src/rk.cpp).
.hwlp <- function(x, y) {
  .Call(C_clab_r_svk, "hwlp", list(x = as.numeric(x), y = as.numeric(y)))$lp
}
