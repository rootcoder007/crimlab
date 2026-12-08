# SPDX-License-Identifier: GPL-3.0-or-later
# R helpers the package itself no longer calls (their work moved into
# the C++ core) that the tests still use: .etsrun reaches the ETS
# kernel; .nmin, .j2at and .j2last are the R references the tests
# compare with.

# one ETS recursion (the svk kernel), for the tests
.etsrun <- function(y, m, e, t, s, p, l0, b0, s0) {
  r <- .Call(C_clab_r_svk, "etsrk",
             list(y = y, m = m, e = e, t = t, s = s, p = as.numeric(p),
                  l0 = l0, b0 = b0, s0 = as.numeric(s0)))
  if (!r$ok) {
    return(list(m2l = Inf))
  }
  r[-1L]
}

#' Nelder-Mead minimisation of f from z0 (unit steps), deterministic.
#' @noRd
.nmin <- function(f, z0, tol = 1e-10, maxf = 2000) {
  k <- length(z0)
  sx <- matrix(z0, k + 1L, k, byrow = TRUE)
  for (i in seq_len(k)) sx[i + 1L, i] <- sx[i + 1L, i] + 1
  fv <- apply(sx, 1, f)
  ne <- k + 1
  repeat {
    o <- order(fv)
    sx <- sx[o, , drop = FALSE]
    fv <- fv[o]
    if (abs(fv[k + 1L] - fv[1L]) <= tol * (abs(fv[1L]) + tol)) {
      return(list(par = sx[1L, ], val = fv[1L], conv = TRUE))
    }
    if (ne >= maxf) return(list(par = sx[1L, ], val = fv[1L], conv = FALSE))
    cen <- colMeans(sx[seq_len(k), , drop = FALSE])
    xr <- cen + (cen - sx[k + 1L, ])
    fr <- f(xr)
    ne <- ne + 1
    if (fr < fv[1L]) {
      xe <- cen + 2 * (cen - sx[k + 1L, ])
      fe <- f(xe)
      ne <- ne + 1
      if (fe < fr) {
        sx[k + 1L, ] <- xe
        fv[k + 1L] <- fe
      } else {
        sx[k + 1L, ] <- xr
        fv[k + 1L] <- fr
      }
    } else if (fr < fv[k]) {
      sx[k + 1L, ] <- xr
      fv[k + 1L] <- fr
    } else {
      xc <- if (fr < fv[k + 1L]) cen + 0.5 * (xr - cen) else
        cen + 0.5 * (sx[k + 1L, ] - cen)
      fc <- f(xc)
      ne <- ne + 1
      if (fc < min(fr, fv[k + 1L])) {
        sx[k + 1L, ] <- xc
        fv[k + 1L] <- fc
      } else {
        for (i in 2:(k + 1L)) {
          sx[i, ] <- sx[1L, ] + 0.5 * (sx[i, ] - sx[1L, ])
          fv[i] <- f(sx[i, ])
        }
        ne <- ne + k
      }
    }
  }
}

#' The value at x of the piecewise linear function through (xs, ys), xs
#' increasing; NA outside its range (within 1e-12 of an end: the end).
#' @noRd
.j2at <- function(xs, ys, x) {
  .j2k("at", xs = as.double(xs), ys = as.double(ys), x = as.double(x))[["v"]]
}

#' The largest x at which the non-decreasing piecewise linear function
#' through (xs, ys) is at most v: the last knot at or below v, then the
#' crossing to the next knot; NA when ys starts above v.
#' @noRd
.j2last <- function(xs, ys, v) {
  .j2k("last", xs = as.double(xs), ys = as.double(ys), v = as.double(v))[["v"]]
}
