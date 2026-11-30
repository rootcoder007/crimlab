# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Cover produced by a shift rotation
#'
#' The officers on duty in every hour when squads work a rotation of days
#' on and off, given as the runs of days on and off (`runs = c(2, 2, 3,
#' 2, 2, 3)`) or one 0/1 value per day of the cycle: the cover by hour of day
#' and of week over a
#' whole number of cycles, the hours each officer works a week on average,
#' the squads a pattern needs for round-the-clock cover, and against a
#' required number on duty, the staff-hours short and in surplus.
#'
#' @section Setting and formulas:
#' A pattern is a 0/1 vector \eqn{p_0, \dots, p_{C-1}}{p_0..p_{C-1}} over
#' a cycle of \eqn{C} days (1 = a day on). Squad \eqn{k} has \eqn{m_k}
#' officers (`size`), starts its shift at hour \eqn{s_k} (`start`), works
#' \eqn{L} hours (`len`) and is \eqn{o_k} days into the pattern on day 0
#' (`off`): it is on duty in the hours \eqn{[24 t + s_k, 24 t + s_k + L)}{
#' [24 t + s_k, 24 t + s_k + L)} of every day \eqn{t} with \eqn{p_{(t +
#' o_k) \bmod C} = 1}{p_((t + o_k) mod C) = 1}. The cover is computed over
#' \eqn{H = \mathrm{lcm}(C, 7)}{H = lcm(C, 7)} days, after which both the
#' pattern and the week repeat, with hours past the end wrapped to the
#' start. An officer's average week is
#' \deqn{\bar w = L \cdot \frac{\sum_d p_d}{C} \cdot 7}{w = L (sum p / C)
#'   7}
#' hours (42 for 12-hour shifts on any pattern with half its days on), and
#' one officer on duty around the clock takes \eqn{n = (C / \sum_d p_d)
#' (24 / L)}{n = (C / sum p)(24 / L)} squads of one. With `need` (one
#' number, 24 by hour of day or 168 by hour of week from Monday 00:00 when
#' day 0 is a Monday), `short` is \eqn{\sum_h \max(r_h - c_h, 0)}{sum
#' max(r_h - c_h, 0)} and `surp` \eqn{\sum_h \max(c_h - r_h, 0)}{sum
#' max(c_h - r_h, 0)} over the \eqn{24H} hours, divided by \eqn{H/7} to
#' give staff-hours per week.
#'
#' @section Patterns and assumptions:
#' `runs` gives the cycle as alternating runs of days on and off, starting
#' with a run on: \eqn{r_1} on, \eqn{r_2} off, \eqn{r_3} on, ..., an even
#' count of whole positive numbers so that the cycle closes after an off
#' run; `pat` gives it day by day. Patterns often called by names, which
#' agencies use for different schedules (check the roster): five on, two
#' off, `runs = c(5, 2)` (7 days); four on, four off, `c(4, 4)` (8); five
#' on, three off, `c(5, 3)` (8); the 14-day rotation often called 2-2-3 or
#' Pitman, `c(2, 2, 3, 2, 2, 3)`. These names have no defining source at
#' hand and are not shipped. Shipped presets (`pre`), each a schedule a
#' published report describes, as Amendola et al. (2011) report them:
#' `amd5x8`, `runs = c(5, 2)`, `len = 8` (7-day cycle, 40 hours a week:
#' "five consecutive, 8-hour shifts, followed by two days off", p. iv);
#' `jax10`, `c(5, 4, 5, 4, 6, 4)`, `len = 10` (28 days, 40 hours a week:
#' the 10-hour schedule of Jacksonville, Florida, p. 2); `pd7x8`, `c(7, 2,
#' 7, 2, 7, 3)`, `len = 8` (28 days, 42 hours a week) and `pd4x12`, `c(4,
#' 4)`, `len = 12` (8 days, 42 hours a week), the 8- and 12-hour schedules
#' of Pierce and Dunham (1992) as described on p. 29. Agencies vary: check
#' the roster. A schedule of 10.75-hour shifts (four on, four off, p. 30)
#' needs shifts in whole hours here and is not shipped. See [opspre()] for
#' a user's own named rotations. The
#' defaults `len = 12` and `start = 7` are plain choices. Arithmetic only:
#' legal limits on hours, rest between shifts and overtime rules are not
#' checked.
#'
#' Errors: neither or both of `pat` and `runs`; `pat` not a 0/1 vector
#' with a day on; `runs` not an even count of whole positive numbers; `len` not
#' a
#' whole number from 1 to 24; `start` not whole hours from 0 to 23; `off`
#' not whole numbers from 0; `size` below 0; lengths of `start`, `off`
#' and `size` that do not recycle; `need` not of length 1, 24 or 168 or
#' below 0.
#'
#' @param pat `NULL`, or the cycle day by day: 0 (off) and 1 (on).
#' @param runs `NULL`, or the cycle as runs of days on and off, starting
#'   with days on: whole positive numbers, an even count.
#' @param len The shift length: one whole number of hours from 1 to 24.
#' @param start The start hour of each squad's shift: whole numbers from 0
#'   to 23.
#' @param off The day of the pattern each squad is on at day 0: whole
#'   numbers from 0.
#' @param size The officers in each squad: numbers from 0.
#' @param need `NULL`, or the officers required on duty: one number, 24
#'   (by hour of day) or 168 (by hour of week).
#' @param pre `NULL`, the name of a user's preset (see [opspre()]) or a
#'   named list of values: the values are used for the arguments the call
#'   does not give.
#' @param pfile `NULL`, or a user's file of presets (see [opspre()]).
#' @param presets `NULL`, or presets for this call only: a named list of
#'   named lists of values (see [opsreg()]).
#' @return A list of class `rotcov`: `cov`, the officers on duty in each
#'   of the \eqn{24H} hours; `hod`, a data frame by hour of day (`hour`,
#'   `min`, `mean`, `max`); `how`, the mean cover by hour of week (168
#'   values); `pat`; `days` (\eqn{H}); `wkh` (\eqn{\bar w}{wbar}); `nsq`
#'   (\eqn{n}); with `need`, `short` and `surp` (staff-hours a week).
#' @references
#'   Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka,
#'   M. (2011). *The Impact of Shift Length in Policing on Performance,
#'   Health, Quality of Life, Sleep, Fatigue, and Extra-Duty Employment*.
#'   Final report, National Institute of Justice award 2005-FS-BX-0057.
#'   Police Foundation, Washington, DC. NCJ 237330.
#' @seealso [shmin()] for the fewest shifts covering a curve, [srfac()].
#' @examples
#' # the 14-day 2-2-3 rotation, 12-hour shifts: two day and two night squads
#' r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
#'             off = c(0, 7, 0, 7))
#' range(r$cov)
#' r$wkh
#' # five on, two off, 8-hour shifts, five squads staggered by a day
#' rotcov(runs = c(5, 2), len = 8, start = 8, off = 0:4, size = 2,
#'        need = 8)$hod
#' @export
rotcov <- function(pat = NULL, len = 12, start = 7, off = 0, size = 1,
                   need = NULL, runs = NULL, pre = NULL, pfile = NULL,
                   presets = NULL) {
  fn <- "rotcov"
  .opsset(pre, pfile, fn, names(as.list(match.call()))[-1L],
          environment(), presets)
  p <- .rotpat(pat, runs, fn)
  len <- .cknum(len, "len", fn, min = 1, max = 24, whole = TRUE)
  start <- .cknum(start, "start", fn, scalar = FALSE, min = 0, max = 23,
                  whole = TRUE)
  off <- .cknum(off, "off", fn, scalar = FALSE, min = 0, whole = TRUE)
  size <- .cknum(size, "size", fn, scalar = FALSE, min = 0)
  l <- list(start = as.vector(start), off = as.vector(off),
            size = as.vector(size))
  k <- lengths(l)
  n <- max(k)
  if (any(n %% k != 0)) {
    .ckstop(fn, paste("`start`, `off` and `size` must have lengths that",
                      "recycle to a common length (%s)"),
            paste(k, collapse = ", "))
  }
  l <- lapply(l, rep_len, n)
  cl <- length(p)
  hd <- cl * 7 / .rotgcd(cl, 7)
  nh <- 24 * hd
  cov <- numeric(nh)
  for (q in seq_len(n)) {
    on <- which(p[(0:(hd - 1) + l$off[q]) %% cl + 1L] == 1) - 1
    for (t in on) {
      h <- (24 * t + l$start[q] + 0:(len - 1)) %% nh + 1
      cov[h] <- cov[h] + l$size[q]
    }
  }
  m <- matrix(cov, 24)
  hod <- data.frame(hour = 0:23, min = apply(m, 1, min),
                    mean = rowMeans(m), max = apply(m, 1, max))
  how <- rowMeans(matrix(cov, 168))
  r <- list(cov = cov, hod = hod, how = how, pat = p, days = hd,
            wkh = len * sum(p) / cl * 7, nsq = cl / sum(p) * 24 / len)
  .rotcov2(need, fn, hd, nh, cov, r)
}

#' rotcov() from here on, split off to keep it short.
#' @noRd
.rotcov2 <- function(need, fn, hd, nh, cov, r) {
  if (!is.null(need)) {
    nd <- .cknum(need, "need", fn, scalar = FALSE, min = 0)
    if (!length(nd) %in% c(1L, 24L, 168L)) {
      .ckstop(fn, "`need` must have 1, 24 or 168 values, not %d",
              length(nd))
    }
    rq <- rep_len(as.vector(nd), nh)
    r$short <- sum(pmax(rq - cov, 0)) / (hd / 7)
    r$surp <- sum(pmax(cov - rq, 0)) / (hd / 7)
  }
  structure(r, class = "rotcov")
}

#' @export
print.rotcov <- function(x, ...) {
  cat("rotcov: pattern ", paste(x[["pat"]], collapse = ""), " over ",
      x[["days"]], " days; ", format(x[["wkh"]], digits = 4),
      " hours a week per officer; ", format(x[["nsq"]], digits = 4),
      " squads of one for 24-hour cover\n", sep = "")
  cat("cover by hour of day, min to max:",
      paste0(x$hod$min, "-", x$hod$max, collapse = " "), "\n")
  if (!is.null(x[["short"]])) {
    cat("staff-hours a week short:", format(x[["short"]]), "; surplus:",
        format(x[["surp"]]), "\n")
  }
  invisible(x)
}

#' A rotation pattern from a 0/1 vector or from runs of days on and off.
#' @noRd
.rotpat <- function(pat, runs, fn) {
  if (is.null(pat) == is.null(runs)) {
    .ckstop(fn, "give the rotation as `pat` or as `runs`, one of them")
  }
  if (!is.null(runs)) {
    r <- .cknum(runs, "runs", fn, scalar = FALSE, positive = TRUE,
                whole = TRUE)
    if (length(r) %% 2L != 0L) {
      .ckstop(fn, paste("`runs` must be an even count of runs (on and off,",
                        "so that the cycle closes)"))
    }
    return(rep(rep(c(1, 0), length(r) / 2L), as.vector(r)))
  }
  p <- .cknum(pat, "pat", fn, scalar = FALSE, min = 0, max = 1, whole = TRUE)
  if (!any(p == 1)) .ckstop(fn, "`pat` must have at least one day on")
  as.vector(p)
}

#' Greatest common divisor of two whole numbers.
#' @noRd
.rotgcd <- function(a, b) if (b == 0) a else .rotgcd(b, a %% b)
