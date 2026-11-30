# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Shift-relief factor: officers to assign for each one on duty
#'
#' How many officers a post needs on the roster so that one is working it
#' every day, once days off, leave, training, court and sickness are taken
#' out: the shift-relief factor of Wilson and Weiss (2014) from the hours
#' off per officer, or that of the Police Allocation Manual (Stenzel 1993)
#' from the paid week less benefit and temporary-assignment hours; with
#' the officers a post needs to be covered around the clock and, given a
#' wage, what a shortfall of hours costs at overtime and at straight time.
#'
#' @section Setting and formulas:
#' For a scheme with shifts of \eqn{L} hours on \eqn{D} days a year (365),
#' the hours one post (one officer on duty on one shift every day) needs
#' in a year are \eqn{H = D L}{H = D L}. The hours an officer is available
#' for it are, as Wilson and Weiss (2014, ch. 3) count them,
#' \eqn{A = D L - T}{A = D L - T} with \eqn{T} the total hours off per
#' officer per year (regular days off, vacation, holidays, sick leave,
#' training, court and the like, summed in `off`), or, as the Police
#' Allocation Manual counts them (worksheet 8.2), \eqn{A = D\,W/7 -
#' T}{A = D W / 7 - T} with \eqn{W} the paid hours of the average week
#' (`aww`) and \eqn{T} the benefit hours off plus the on-duty hours of
#' temporary assignments away from patrol. The relief factor is
#' \deqn{\mathrm{SRF} = \frac{H}{A} = \frac{D L}{A},}{SRF = H / A = D L /
#'   A,}
#' the officers to assign per officer on duty. A post covered \eqn{h}
#' hours a day (24 for round-the-clock cover) takes \eqn{h/L} shifts a day
#' and so \eqn{N = \mathrm{SRF}\, h / L}{N = SRF h / L} officers, and `posts`
#' such posts take `posts` times as many. With a wage \eqn{w} per hour, a
#' shortfall of \eqn{S} hours a year costs \eqn{S w m}{S w m} at overtime
#' with premium \eqn{m} (`otx`, 1.5 for time and a half) and \eqn{S w} at
#' straight time, which is \eqn{S/A} officers' worth of available hours
#' (`fte`); the comparison leaves out benefits and the other costs of an
#' officer, which the analyst adds.
#'
#' Worked cases of the sources: eight-hour shifts with 1,222.5 hours off,
#' \eqn{2920/1697.5 = 1.72}; ten-hour, 1,950.5 off, \eqn{3650/1699.5 =
#' 2.15}; twelve-hour, 2,704 off, \eqn{4380/1676 = 2.61} (Wilson and Weiss
#' 2014, tables 3.5 to 3.7); a 40-hour week with 275.2 benefit and 138.7
#' temporary-assignment hours, \eqn{2920/1671.81 = 1.747} (Stenzel 1993,
#' worksheet 8.2); the Manual's state version (1991, p. 21): 1,770 on-duty
#' hours, 8-hour shifts, an SRF of 1.65; Fritsch, Liederbach and Taylor
#' (2009, pp. 51-52): 1,550 net hours of 2,086 contracted, "almost six"
#' officers for one position around the clock (\eqn{8760/1550 = 5.65}).
#' The tests reproduce each.
#'
#' @section Assumptions:
#' Averages over officers and over the year: the factor says nothing of
#' which days are short (holidays, summer leave), and an agency's own
#' leave records give a truer \eqn{T} than entitlements (Wilson and Weiss
#' assume all leave is used, which errs toward more officers). The two
#' sources differ in what \eqn{T} holds: in Wilson and Weiss it includes
#' the regular days off of the shift pattern, in the Manual these are
#' already out of the paid week. Arithmetic only: no variance is computed.
#'
#' @section Defaults and presets:
#' The defaults are plain choices, not standards: 8-hour shifts, 365
#' days, cover around the clock (24), overtime at time and a half (1.5).
#' The hours off are the agency's own; `pre` names a sourced example
#' (`ww8`, `ww10`, `ww12`, `pam93`: see [opspre()]) or a user's own.
#'
#' Errors: an argument not numeric or not finite; `len` not in (0, 24];
#' `off` below 0; `aww` not positive; `days` not in \[1, 366\]; `cover` not in
#' (0, 24]; `posts`, `wage`, `otx` or `short` below 0; lengths that do not
#' recycle; available hours \eqn{A \le 0}{A <= 0} for a scheme (named).
#'
#' @param len The shift length in hours: numbers in (0, 24], one per scheme.
#' @param off The hours off per officer per year (summed over their
#'   kinds): numbers from 0, one per scheme.
#' @param aww `NULL` (Wilson and Weiss: \eqn{A = D L - T}), or the paid
#'   hours of the average week (Police Allocation Manual: \eqn{A = D W/7 -
#'   T}): positive numbers.
#' @param days The days in the year: one number in \[1, 366\].
#' @param cover The hours a day a post is covered: numbers in (0, 24].
#' @param posts The posts: numbers from 0.
#' @param wage `NULL`, or the hourly wage: numbers from 0.
#' @param otx The overtime premium: numbers from 0 (1.5).
#' @param pre `NULL`, the name of a preset (see [opspre()]) or a named
#'   list of values: the values are used for the arguments the call does
#'   not give.
#' @param pfile `NULL`, or a user's file of presets (see [opspre()]).
#' @param presets `NULL`, or presets for this call only: a named list of
#'   named lists of values (see [opsreg()]).
#' @param short The hours a year to be covered beyond the roster: numbers
#'   from 0 (with `wage`).
#' @return A list of class `srfac`: `tab`, a data frame with a row per
#'   scheme: `len`, `off`, `need` (\eqn{H}, hours a post needs a year),
#'   `avail` (\eqn{A}), `srf`, `nper` (officers per post at `cover` hours a
#'   day), `nall` (for all `posts`) and, with `wage`, `ot` and `st` (the
#'   cost of `short` hours at overtime and at straight time) and `fte`;
#'   `form` (`"ww"` or `"pam"`), `days`.
#' @references
#'   Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
#'   Police Staffing and Allocation*. Office of Community Oriented Policing
#'   Services, U.S. Department of Justice, Washington, DC. ISBN
#'   978-1-932582-60-4.
#'
#'   Fritsch, E. J., Liederbach, J. and Taylor, R. W. (2009). *Police Patrol
#'   Allocation and Deployment*. Pearson Prentice Hall, Upper Saddle River,
#'   NJ. ISBN 978-0-13-513183-1 (net annual work hours and the relief
#'   factor, pp. 51-52).
#'
#'   Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
#'   Guide. Determination of the Number and Allocation of Personnel for
#'   Patrol and Traffic Services for Municipal Police Departments*,
#'   version M3.0. National Highway Traffic Safety Administration, U.S.
#'   Department of Transportation (prepared by the Traffic Institute,
#'   Northwestern University). NCJ 154019.
#' @seealso [ptstaf()] for officers from workload, [erlstf()] for staff
#'   from a queue target.
#' @examples
#' # the three schemes of Wilson and Weiss (2014), tables 3.5 to 3.7
#' srfac(c(8, 10, 12), c(1222.5, 1950.5, 2704))
#' # the Police Allocation Manual's worksheet 8.2, and the cost of
#' # 2,000 hours of shortfall at $50 an hour
#' srfac(8, 275.2 + 138.7, aww = 40, wage = 50, short = 2000)$tab
#' @export
srfac <- function(len = 8, off, aww = NULL, days = 365, cover = 24,
                  posts = 1, wage = NULL, otx = 1.5, short = 0, pre = NULL,
                  pfile = NULL, presets = NULL) {
  fn <- "srfac"
  .opsset(pre, pfile, fn, names(as.list(match.call()))[-1L],
          environment(), presets)
  if (missing(off)) {
    .ckstop(fn, "`off` must be given (or a preset that sets it)")
  }
  len <- .cknum(len, "len", fn, scalar = FALSE, min = 0, max = 24)
  if (any(len == 0)) .ckstop(fn, "`len` must be positive")
  off <- .cknum(off, "off", fn, scalar = FALSE, min = 0)
  if (!is.null(aww)) aww <- .cknum(aww, "aww", fn, scalar = FALSE,
                                   positive = TRUE)
  days <- .cknum(days, "days", fn, min = 1, max = 366)
  cover <- .cknum(cover, "cover", fn, scalar = FALSE, min = 0, max = 24)
  if (any(cover == 0)) .ckstop(fn, "`cover` must be positive")
  posts <- .cknum(posts, "posts", fn, scalar = FALSE, min = 0)
  if (!is.null(wage)) wage <- .cknum(wage, "wage", fn, scalar = FALSE,
                                     min = 0)
  otx <- .cknum(otx, "otx", fn, scalar = FALSE, min = 0)
  short <- .cknum(short, "short", fn, scalar = FALSE, min = 0)
  .srfac2(len, off, aww, days, cover, posts, wage, otx, short, fn)
}

#' srfac() from here on, split off to keep it short.
#' @noRd
.srfac2 <- function(len, off, aww, days, cover, posts, wage, otx, short, fn) {
  l <- list(len = len, off = off, aww = aww, cover = cover, posts = posts,
            wage = wage, otx = otx, short = short)
  l <- l[!vapply(l, is.null, NA)]
  k <- lengths(l)
  n <- max(k)
  if (any(n %% k != 0)) {
    .ckstop(fn, paste("the arguments must have lengths that recycle to a",
                      "common length (%s)"), paste(k, collapse = ", "))
  }
  l <- lapply(l, rep_len, n)
  need <- days * l$len
  avail <- if (is.null(aww)) need - l$off else days * l$aww / 7 - l$off
  i <- which(avail <= 0)
  if (length(i)) {
    .ckstop(fn, paste("scheme %d leaves %s available hours a year: `off`",
                      "is too large"), i[1L], format(avail[i[1L]], digits = 15))
  }
  srf <- need / avail
  nper <- srf * l$cover / l$len
  tab <- data.frame(len = l$len, off = l$off, need = need, avail = avail,
                    srf = srf, nper = nper, nall = nper * l$posts)
  if (!is.null(wage)) {
    tab$ot <- l$short * l$wage * l$otx
    tab$st <- l$short * l$wage
    tab$fte <- l$short / avail
  }
  structure(list(tab = tab, form = if (is.null(aww)) "ww" else "pam",
                 days = days), class = "srfac")
}

#' @export
print.srfac <- function(x, ...) {
  cat("srfac: shift-relief factor (",
      if (x[["form"]] == "ww") "Wilson and Weiss" else
        "Police Allocation Manual", "), ", format(x[["days"]]),
      " days a year\n", sep = "")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  invisible(x)
}
