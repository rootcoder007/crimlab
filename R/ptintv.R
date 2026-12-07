# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Patrol interval: how often a patrol passes, and the officers it takes
#'
#' The patrol interval of the Police Allocation Manual (Stenzel 1993): the
#' average time before a patrol unit on uncommitted (free) patrol passes a
#' given point of the road network (a stranded motorist, a resident's
#' street), from the road length, the units on patrol, their speed and the
#' share of their time on free patrol; or the other way round, the units
#' and on-duty officers per day a target interval needs.
#'
#' @section Formulas:
#' With road length \eqn{M} (miles or km), \eqn{N} units on duty, patrol
#' speed \eqn{S} (miles or km per hour), and the share \eqn{f_u} of each
#' unit's time on uncommitted patrol (minutes per hour \eqn{m_u/60}),
#' \deqn{\mathrm{PI} = \frac{M}{N S f_u}}{PI = M / (N S f_u)}
#' hours (Appendix D.2, formula D.2.1: the time all units together take to
#' drive every road once). For a target \eqn{\mathrm{PI}}{PI} with cover of
#' \eqn{W} hours a week (168 for round the clock), the units needed are
#' \eqn{N = M W / (S f_u \mathrm{PI}\, 168)}{N = M W / (S f_u PI 168)}
#' (D.2.10 and D.2.12) and the on-duty officers per day with shifts of
#' \eqn{L} hours \eqn{N_{pp} = N\cdot 24/L}{Npp = N 24 / L} (D.2.13), which
#' with \eqn{f_u = 1} is the Manual's \eqn{M W/(7 S L\, \mathrm{PI})}{M W /
#' (7 S L PI)} (D.2.14). Multiply by a relief factor ([srfac()]) for the
#' officers to assign. Arithmetic only.
#'
#' @section Assumptions:
#' The Manual's: free patrol spread at random and evenly over all roads of
#' one type, and only free patrol counted (a unit on a call that passes
#' the motorist is not). Give each road type its own call (the Manual's
#' field test used intervals from about 2 hours on primary roads to a week
#' on residential streets). Units are one-officer units.
#'
#' Errors: `miles` or `speed` not positive; `fu` not in (0, 1]; neither or
#' both of `units` and `pi`; `units` or `pi` not positive; `wc` not in
#' (0, 168]; `slen` not in (0, 24]; lengths that do not recycle.
#'
#' @param miles The road length: positive numbers (miles or km).
#' @param units `NULL`, or the units on uncommitted patrol: positive
#'   numbers (gives the interval).
#' @param speed The patrol speed per hour, in the unit of `miles`.
#' @param fu The share of time on uncommitted patrol: numbers in (0, 1].
#'   Default 1.
#' @param pi `NULL`, or the target interval in hours (gives the units).
#' @param wc The hours of cover a week: numbers in (0, 168]. Default 168.
#' @param slen The shift length in hours: numbers in (0, 24]. Default 8.
#' @return A data frame with a row per case: `miles`, `speed`, `fu`, and
#'   `units` and `pi` (one of them computed), and with `pi` given also
#'   `npp`, the on-duty officers per day.
#' @references
#'   Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
#'   Guide. Determination of the Number and Allocation of Personnel for
#'   Patrol and Traffic Services for Municipal Law Enforcement Agencies*,
#'   version M3.0, appendix D.2. National Highway Traffic Safety
#'   Administration, U.S. Department of Transportation. NCJ 154019.
#' @seealso [ptstaf()] for officers from calls for service, [srfac()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 120 miles of arterials, 3 units at 20 mph on free patrol 40% of time
#' ptintv(120, units = 3, speed = 20, fu = 0.4)
#' # units and officers per day for a 2-hour interval, 24/7
#' ptintv(120, speed = 20, fu = 0.4, pi = 2)
#' @export
ptintv <- function(miles, units = NULL, speed, fu = 1, pi = NULL, wc = 168,
                   slen = 8) {
  fn <- "ptintv"
  mi <- .cknum(miles, "miles", fn, scalar = FALSE, positive = TRUE)
  sp <- .cknum(speed, "speed", fn, scalar = FALSE, positive = TRUE)
  fu <- .cknum(fu, "fu", fn, scalar = FALSE, min = 0, max = 1)
  if (any(fu == 0)) .ckstop(fn, "`fu` must be positive")
  if (is.null(units) == is.null(pi)) {
    .ckstop(fn, "give `units` (for the interval) or `pi` (for the units)")
  }
  wc <- .cknum(wc, "wc", fn, scalar = FALSE, min = 0, max = 168)
  sl <- .cknum(slen, "slen", fn, scalar = FALSE, min = 0, max = 24)
  if (any(wc == 0)) .ckstop(fn, "`wc` must be positive")
  if (any(sl == 0)) .ckstop(fn, "`slen` must be positive")
  v <- if (is.null(pi)) .cknum(units, "units", fn, scalar = FALSE,
                               positive = TRUE) else
    .cknum(pi, "pi", fn, scalar = FALSE, positive = TRUE)
  l <- list(mi, sp, fu, v, wc, sl)
  k <- lengths(l)
  n <- max(k)
  if (any(n %% k != 0)) {
    .ckstop(fn, paste("the arguments must have lengths that recycle to a",
                      "common length (%s)"), toString(k))
  }
  l <- lapply(l, function(x) rep_len(as.vector(x), n))
  r <- .Call(C_clab_r_svk, "ptintv",
             list(mi = l[[1]], sp = l[[2]], fu = l[[3]], v = l[[4]],
                  wc = l[[5]], sl = l[[6]], un = is.null(pi)))
  if (is.null(pi)) {
    return(data.frame(miles = l[[1]], speed = l[[2]], fu = l[[3]],
                      units = l[[4]], pi = r$x))
  }
  data.frame(miles = l[[1]], speed = l[[2]], fu = l[[3]], pi = l[[4]],
             units = r$x, npp = r$y)
}
