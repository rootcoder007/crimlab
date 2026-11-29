# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Cover produced by a shift rotation
#'
#' The officers on duty in every hour when squads work a rotation of days
#' on and off (five on two off, four on four off, the Pitman 2-2-3 and
#' others, or any pattern): the cover by hour of day and of week over a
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
#' @section Presets:
#' `"5-2"`: 1111100 (7 days); `"4-4"`: 11110000 (8); `"5-3"`: 11111000
#' (8); `"pitman"`: 11001110011000 (14, the 2-2-3). These are the patterns
#' as written here, named by convention; give the 0/1 vector for any
#' other. Arithmetic only: legal limits on hours, rest between shifts and
#' overtime rules are not checked.
#'
#' Errors: `pat` not a preset or a 0/1 vector with a day on; `len` not a
#' whole number from 1 to 24; `start` not whole hours from 0 to 23; `off`
#' not whole numbers from 0; `size` below 0; lengths of `start`, `off`
#' and `size` that do not recycle; `need` not of length 1, 24 or 168 or
#' below 0.
#'
#' @param pat A preset (`"5-2"`, `"4-4"`, `"5-3"`, `"pitman"`) or a vector
#'   of 0 and 1, one per day of the cycle.
#' @param len The shift length: one whole number of hours from 1 to 24.
#' @param start The start hour of each squad's shift: whole numbers from 0
#'   to 23.
#' @param off The day of the pattern each squad is on at day 0: whole
#'   numbers from 0.
#' @param size The officers in each squad: numbers from 0.
#' @param need `NULL`, or the officers required on duty: one number, 24
#'   (by hour of day) or 168 (by hour of week).
#' @return A list of class `rotcov`: `cov`, the officers on duty in each
#'   of the \eqn{24H} hours; `hod`, a data frame by hour of day (`hour`,
#'   `min`, `mean`, `max`); `how`, the mean cover by hour of week (168
#'   values); `pat`; `days` (\eqn{H}); `wkh` (\eqn{\bar w}); `nsq`
#'   (\eqn{n}); with `need`, `short` and `surp` (staff-hours a week).
#' @seealso [shmin()] for the fewest shifts covering a curve, [srfac()].
#' @examples
#' # Pitman 2-2-3, 12-hour shifts: two day and two night squads
#' r <- rotcov("pitman", 12, start = c(7, 7, 19, 19), off = c(0, 7, 0, 7))
#' range(r$cov)
#' r$wkh
#' # five on, two off, 8-hour shifts, five squads staggered by a day
#' rotcov("5-2", 8, start = 8, off = 0:4, size = 2, need = 8)$hod
#' @export
rotcov <- function(pat = "pitman", len = 12, start = 7, off = 0, size = 1,
                   need = NULL) {
  fn <- "rotcov"
  p <- .rotpat(pat, fn)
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

#' A rotation pattern: a preset name or a 0/1 vector.
#' @noRd
.rotpat <- function(pat, fn) {
  pre <- list(`5-2` = c(1, 1, 1, 1, 1, 0, 0), `4-4` = rep(1:0, each = 4),
              `5-3` = c(rep(1, 5), rep(0, 3)),
              pitman = c(1, 1, 0, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0))
  if (is.character(pat)) {
    i <- if (length(pat) == 1L && !is.na(pat)) match(pat, names(pre)) else NA
    if (is.na(i)) {
      .ckstop(fn, "`pat` must be one of %s, or a 0/1 vector",
              toString(dQuote(names(pre), FALSE)))
    }
    return(pre[[i]])
  }
  p <- .cknum(pat, "pat", fn, scalar = FALSE, min = 0, max = 1, whole = TRUE)
  if (!any(p == 1)) .ckstop(fn, "`pat` must have at least one day on")
  as.vector(p)
}

#' Greatest common divisor of two whole numbers.
#' @noRd
.rotgcd <- function(a, b) if (b == 0) a else .rotgcd(b, a %% b)
