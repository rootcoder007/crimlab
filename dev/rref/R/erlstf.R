# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Staff each period needs: period-by-period Erlang staffing
#'
#' The fewest call-takers (or units) in each period for the queue to meet
#' a target: a share of calls answered within `t` (`by = "sl"`, the form
#' of the 9-1-1 answering standard), a probability of waiting, a mean
#' wait, or with `pat` a share of callers who hang up. Each period is
#' staffed as if its load lasted (the stationary independent
#' period-by-period method, SIPP), beside the square-root staffing rule.
#'
#' @section Setting and notation:
#' As [erlq()]: in period \eqn{i} Poisson arrivals at rate
#' \eqn{\lambda_i}{lam_i}, exponential service at rate \eqn{\mu_i}{mu_i},
#' load \eqn{a_i = \lambda_i/\mu_i}{a_i = lam_i/mu_i}, and with `pat`
#' exponential patience. The measure \eqn{m(c)} named by `by` is the one
#' [erlq()] computes with \eqn{c} servers.
#'
#' @section Staffing:
#' For each period the result is
#' \deqn{c_i^* = \min\{c \ge c_0 : m(c) \text{ meets the target}\},}{c* =
#'   min { c >= c0 : m(c) meets the target },}
#' with "meets" \eqn{SL(t) \ge}{SL(t) >=} `tgt` for `"sl"` and \eqn{m(c)
#' \le}{m(c) <=} `tgt` for `"pw"`, `"wq"` and `"pab"`; \eqn{c_0 =
#' \lfloor a \rfloor + 1}{c0 = floor(a) + 1} for Erlang C (the least stable
#' number) and 1 for Erlang A. Every measure is monotone in \eqn{c}, so the
#' search goes up from \eqn{c_0} one server at a time and stops at the
#' first \eqn{c} that meets the target, or refuses the call when none up to
#' `cmax` does. The Halfin-Whitt square-root rule \eqn{c = \lceil a +
#' \beta\sqrt{a}\rceil}{c = ceiling(a + beta sqrt(a))} for a probability of
#' waiting \eqn{\alpha}{alpha} takes \eqn{\beta}{beta} solving
#' \deqn{\alpha = \Big[1 + \frac{\beta\,\Phi(\beta)}{\phi(\beta)}\Big]^{-1}}{
#'   alpha = 1 / (1 + beta Phi(beta) / phi(beta)),}
#' the limit of Erlang C as \eqn{a \to \infty}{a -> infinity} with
#' \eqn{(c - a)/\sqrt{a} \to \beta}{(c - a)/sqrt(a) -> beta} (Halfin and
#' Whitt 1981; Shortle et al. 2018, section 3.4, theorem 3.1 and
#' equation 3.46); it is solved by bisection on \eqn{[0, 40]} to
#' \eqn{10^{-12}} and given as `csr` when `by = "pw"` (else `NA`). For
#' every period `beta` is \eqn{(c^* - a)/\sqrt{a}}{(c* - a)/sqrt(a)}, the
#' safety staffing of the chosen number in units of \eqn{\sqrt{a}}{sqrt(a)}
#' (`NA` in a period without load).
#'
#' @section Assumptions and limits:
#' Those of [erlq()], period by period. SIPP treats each period as if it
#' were in steady state at its own load; when the load changes within a
#' period, or periods are short compared with the handling time, the queue
#' lags the arrivals and SIPP understaffs the periods after a rise (Green,
#' Kolesar and Soares 2001; Green, Kolesar and Whitt 2007). Choose periods
#' long against the handling time (hours for calls of minutes), and check
#' the busiest periods by simulation when the load moves fast. The result
#' counts staff on position: absences are added with [srfac()].
#'
#' @section Defaults and presets:
#' The default target, 80 per cent answered (with `t = 0`, answered at
#' once), is a plain default, not a standard. `pre = "nena15"` and
#' `"nena20"` set the targets of NENA-STA-020.2-2026 (90 per cent of
#' 9-1-1 calls within 15 seconds, 95 per cent within 20) with `t` in hours,
#' so `lam` and `mu` must be per hour; see [opspre()] for a user's own.
#'
#' @section Lagged SIPP:
#' With `lag`, the periods are taken as one cycle of equal periods of
#' length \eqn{L} (`plen`, in the unit of time of the rates) with the rate
#' constant within each and repeating, and one service rate \eqn{\mu}{mu}.
#' `"mean"` staffs period \eqn{i} at the arrival rate shifted later by one
#' mean service time, averaged over the period,
#' \deqn{\tilde\lambda_i = \frac{1}{L}\int_{s_i}^{s_i + L} \lambda(u -
#'   1/\mu)\, du,}{lam~_i = (1 / L) integral over the period of lam(u - 1 /
#'   mu) du,}
#' the lagged SIPP of Green, Kolesar and Soares (2001) as Green, Kolesar
#' and Whitt (2007, section 4.1) describe it ("shift the arrival rate to
#' the right by the mean service time before applying those simple
#' stationary-model methods"), the "Lag Avg" of Green, Kolesar and
#' Soares (2001, section 3.3), whose lag is \eqn{L \approx 1/\mu}{L = 1 /
#' mu} (their approximation to the infinite-server lag). `"max"` (their
#' "Lag Max") takes the largest rate in the lagged interval and `"mix"`
#' ("Lag Mix") its average where the rate rises strictly through the
#' lagged interval and its largest value otherwise (their SIPP Mix rule,
#' section 3.2, on the lagged interval). `"inf"` staffs at the mean of the
#' infinite-server offered load of the cycle, \eqn{m(t) = \int_{-\infty}^t
#' e^{-\mu(t - u)} \lambda(u)\, du}{m(t) = integral of exp(-mu (t - u))
#' lam(u) du} (their equation 4.1 for exponential service), averaged over
#' the period, \eqn{\tilde\lambda_i = \mu \bar m_i}{lam~_i = mu mbar_i}:
#' with \eqn{m} entering period \eqn{i} at \eqn{m_0} and rate
#' \eqn{\lambda_i}{lambda_i}, \eqn{m(\tau) = \lambda_i/\mu + (m_0 -
#' \lambda_i/\mu)e^{-\mu\tau}}{m = lam_i / mu + (m0 - lam_i / mu)
#' exp(-mu tau)}, so \eqn{\bar m_i = \lambda_i/\mu + (m_0 -
#' \lambda_i/\mu)(1 - e^{-\mu L})/(\mu L)}{mbar_i = lam_i / mu + (m0 -
#' lam_i / mu)(1 - exp(-mu L)) / (mu L)}, and the periodic \eqn{m_0} of the
#' first period is \eqn{A/(1 - e^{-\mu n L})}{A / (1 - exp(-mu n L))} with
#' \eqn{A} the value after one cycle started from 0. The search of each
#' period then runs at \eqn{\tilde\lambda_i}{lam~_i} (column `leff`).
#' With rates constant within periods, "SIPP Max" (the largest rate in the
#' period) is plain SIPP and is not a separate option. The tests solve the
#' time-varying \eqn{M_t/M/c_t} queue's Kolmogorov equations on a cyclic
#' example and show the lagged staffing meets the target in periods where
#' plain SIPP does not.
#'
#' @section Time-varying evaluation:
#' With `tv = TRUE` the staffing found is evaluated on the queue whose
#' arrival rate changes from period to period (\eqn{M_t/M/c_t}{Mt/M/ct}),
#' as Green, Kolesar and Soares (2001) evaluate SIPP: the probabilities
#' \eqn{p_k(t)} of \eqn{k} in the system follow the Kolmogorov forward
#' equations \eqn{p_k' = \lambda p_{k-1} + \mu_{k+1} p_{k+1} - (\lambda +
#' \mu_k) p_k}{p_k' = lam p_{k-1} + mu_{k+1} p_{k+1} - (lam + mu_k) p_k},
#' \eqn{\mu_k = \min(k, c(t))\mu}{mu_k = min(k, c(t)) mu}, on states 0 to
#' \eqn{N = \lceil \max c + \max\lambda/\mu + 10\sqrt{\max\lambda/\mu +
#' 1} + 20\rceil}{N = ceiling(max c + max lam / mu + 10 sqrt(max lam / mu +
#' 1) + 20)} (no arrival at \eqn{N}), solved by the classical fourth-order
#' Runge-Kutta method (`nstep` recorded steps a period, each split into
#' \eqn{\lceil 2(\max\lambda + \max c\,\mu) L /
#' \mathrm{nstep}\rceil}{ceiling(2 (max lam + max c mu) L / nstep)} equal
#' sub-steps so that the
#' step times twice the largest rate is at most 1), cycle after cycle from
#' an empty system until the state at the start of a cycle moves by less
#' than \eqn{10^{-10}} (at most 200 cycles); one more cycle is recorded.
#' The probability of delay is \eqn{p_D(t) = \sum_{k \ge c(t)}
#' p_k(t)}{pD(t) = sum_{k >= c(t)} p_k(t)} (arrivals see time averages);
#' `pdmax` and `pdavg` are its largest and mean value at the starts of the
#' `nstep` steps of each period (the first at the period's start, just
#' after the staffing changes), the paper's measures. [erlcmp()]
#' compares the rules so.
#'
#' Errors: those of [erlq()]; `by` not one of the four; `tgt` outside (0,
#' 1) for `"sl"`, `"pw"`, `"pab"` or not positive for `"wq"`; `by = "pab"`
#' without `pat`; `cmax` below 1; no number of servers up to `cmax` meeting
#' the target in a period (named); `lag` other than `"none"`, or `tv`, with
#' more than one service rate; `plen` not positive; `nstep` not a whole
#' number from 4 to 1e4.
#'
#' @param lam The arrival rate of each period: numbers from 0.
#' @param mu The service rate: positive numbers. Default `1`.
#' @param tgt The target: one number (a share for `"sl"`, `"pw"`, `"pab"`,
#'   a time for `"wq"`). Default `0.8`.
#' @param t The answer-time target of `"sl"`: one number from 0. Default `0`.
#' @param by `"sl"` (share answered within `t`, the default), `"pw"`
#'   (probability of waiting), `"wq"` (mean wait) or `"pab"` (share
#'   abandoning, with `pat`).
#' @param pat `NULL` (Erlang C) or the mean patience (Erlang A).
#' @param lag `"none"` (plain SIPP), `"mean"`, `"max"` or `"mix"` (the
#'   rate lagged by a mean service time: average, largest, or the mixed
#'   rule) or `"inf"` (infinite-server offered load): see the section.
#'   Default `"none"`.
#' @param plen The length of each period in the unit of time of `lam`
#'   (with `lag`): one positive number. Default `1`.
#' @param tv `TRUE` to evaluate the staffing on the time-varying queue
#'   (see the section; needs one `mu`). Default `FALSE`.
#' @param nstep The Runge-Kutta steps per period of that evaluation: one
#'   whole number from 4 to 1e4. Default `60`.
#' @param pre `NULL`, the name of a preset (see [opspre()]) or a named
#'   list of values: the values are used for the arguments the call does
#'   not give.
#' @param pfile `NULL`, or a user's file of presets (see [opspre()]).
#' @param presets `NULL`, or presets for this call only: a named list of
#'   named lists of values (see [opsreg()]).
#' @param cmax `NULL` (\eqn{\lceil a \rceil + 10\lceil\sqrt{a}\rceil +
#'   50}{ceiling(a) + 10 ceiling(sqrt(a)) + 50} in the busiest period) or
#'   the most servers to try: one whole number from 1.
#' @return A list of class `erlstf`: `tab`, the [erlq()] table at the
#'   chosen numbers (`c` is \eqn{c^*}) with `leff` (the arrival rate
#'   staffed for, `lam` itself without `lag`), `beta` and `csr` (and with
#'   `tv`, `pdmax` and `pdavg`); with `tv` also `tv`, the curve (`t`,
#'   `pd`) and `plen`; `tgt`, `by`, `lag`,
#'   `t`, `pat`, `model` and `need`, the sum of \eqn{c^*} over the periods
#'   (staff-periods).
#' @references
#'   Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#'   *Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
#'   \doi{10.1002/9781119453765}
#'
#'   Halfin, S. and Whitt, W. (1981). Heavy-traffic limits for queues with
#'   many exponential servers. *Operations Research*, 29(3), 567-588.
#'   \doi{10.1287/opre.29.3.567}
#'
#'   Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#'   approach for staffing service systems that have cyclic demands.
#'   *Operations Research*, 49(4), 549-564.
#'   \doi{10.1287/opre.49.4.549.11228} (sections 3.1 to 3.3: SIPP Max,
#'   SIPP Mix and the lagged variants).
#'
#'   Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#'   time-varying demand when setting staffing requirements for a service
#'   system. *Production and Operations Management*, 16(1), 13-39.
#'   \doi{10.1111/j.1937-5956.2007.tb00164.x}
#' @seealso [erlq()] for the measures at given numbers, [shmin()] for the
#'   shifts that cover the numbers, [srfac()] for absences.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
#'          85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
#' # 90 per cent of calls answered within 15 seconds, 4-minute calls
#' s <- erlstf(lam, mu = 15, tgt = 0.9, t = 15 / 3600)
#' s$tab$c
#' erlstf(80, mu = 15, tgt = 0.2, by = "pw")$tab[, c("c", "pw", "csr")]
#' @export
erlstf <- function(lam, mu = 1, tgt = 0.8, t = 0,
                   by = c("sl", "pw", "wq", "pab"), pat = NULL,
                   cmax = NULL,
                   lag = c("none", "mean", "max", "mix", "inf"), plen = 1,
                   tv = FALSE, nstep = 60, pre = NULL, pfile = NULL,
                   presets = NULL) {
  fn <- "erlstf"
  .opsset(pre, pfile, fn, names(as.list(match.call()))[-1L],
          environment(), presets)
  a <- .erlin(lam, mu, NULL, t, pat, fn)
  by <- .ckmarg("by", fn)
  tgt <- .erltgt(tgt, by, pat, fn)
  lag <- .ckmarg("lag", fn)
  lam0 <- a$lam
  if (lag != "none") a$lam <- .erllag(a, lag, plen, fn)
  ld <- a$lam / a$mu
  cmax <- if (is.null(cmax)) {
    ceiling(max(ld)) + 10 * ceiling(sqrt(max(ld))) + 50
  } else {
    .cknum(cmax, "cmax", fn, min = 1, whole = TRUE)
  }
  n <- length(a$lam)
  cs <- numeric(n)
  r <- matrix(NA_real_, n, 7L)
  for (i in seq_len(n)) {
    v <- .erlsrch(a, i, pat, by, tgt, cmax, fn)
    cs[i] <- v[[1L]]
    r[i, ] <- v[[2L]]
  }
  b <- if (by == "pw") .erlhw(tgt) else NA_real_
  tab <- data.frame(per = a$per, lam = lam0, leff = a$lam, mu = a$mu,
                    c = cs, load = ld,
                    occ = ld / cs, pb = r[, 1L], pw = r[, 2L], wq = r[, 3L],
                    lq = r[, 4L], sl = r[, 5L], pab = r[, 6L],
                    beta = ifelse(ld > 0, (cs - ld) / sqrt(ld), NA_real_),
                    csr = ceiling(ld + b * sqrt(ld)),
                    stringsAsFactors = FALSE)
  out <- list(tab = tab, tgt = tgt, by = by, lag = lag, t = a$t, pat = pat,
              model = if (is.null(pat)) "C" else "A", need = sum(cs))
  if (!is.logical(tv) || length(tv) != 1L || is.na(tv)) {
    .ckstop(fn, "`tv` must be TRUE or FALSE")
  }
  if (tv) {
    v <- .erltv(lam0, a$mu, cs, plen, nstep, fn)
    out$tab$pdmax <- v$pmax
    out$tab$pdavg <- v$pavg
    out$tv <- v$curve
    out$plen <- plen
  }
  structure(out, class = "erlstf")
}

#' @export
print.erlstf <- function(x, ...) {
  d <- x[["tab"]]
  cat("erlstf: Erlang ", x[["model"]], ", target ", x[["by"]],
      if (x[["by"]] == "sl") " >= " else " <= ", format(x[["tgt"]]),
      if (x[["by"]] == "sl") paste0(" within t = ", format(x[["t"]])),
      "; ", format(x[["need"]]), " staff-periods\n", sep = "")
  print(format(d[, c("per", "lam", "load", "c", "pw", "wq", "sl", "pab")],
               digits = 4), row.names = FALSE)
  invisible(x)
}

#' The effective arrival rates of lagged SIPP for one cycle of periods.
#' @noRd
.erllag <- function(a, lag, plen, fn) {
  if (length(unique(a$mu)) != 1L) {
    .ckstop(fn, "`lag` needs one service rate `mu` for all periods")
  }
  plen <- .cknum(plen, "plen", fn, positive = TRUE)
  mu <- a$mu[1L]
  l <- a$lam
  n <- length(l)
  f <- .erlcumf(l, plen)
  s <- (seq_len(n) - 1) * plen - 1 / mu
  if (lag == "mean") {
    return((f(s + plen) - f(s)) / plen)
  }
  if (lag %in% c("max", "mix")) {
    return(vapply(seq_len(n), function(i) {
      j <- floor(s[i] / plen):(ceiling((s[i] + plen) / plen) - 1)
      v <- l[j %% n + 1]
      up <- length(v) > 1L && all(diff(v) > 0)
      if (lag == "mix" && up) (f(s[i] + plen) - f(s[i])) / plen else max(v)
    }, 0))
  }
  .erlexpl(l, mu, plen)
}

#' The transient M_t/M/c_t queue, the R form of cyq::fwd (src/cyq.h), the
#' one engine of erlcyc() and, with steps, of erlstf(tv = TRUE),
#' erlcmp() and erltr(): the Kolmogorov forward equations of the number
#' in system (states 0..top, no arrivals at top) by fourth-order
#' Runge-Kutta, nstep points a period, each split in sub steps so that h
#' times twice the largest rate of the chain is at most 1 (inside the
#' stability region of the method). From p0 (NULL: an empty system) the
#' day is repeated `cycles` times, or with cycles NULL until the state at
#' the start of a day changes by less than 1e-10 (at most 200 days, then
#' one more recorded). Returns, for the recorded day, P(N >= c) and Lq at
#' the nstep points of each period (`pd`, `lq`: nstep x periods), at the
#' end of each period (`pde`, `lqe`), and the largest P(N = top) seen.
#' @noRd
.erlrk <- function(lam, mu, cs, plen, nstep, top, p0 = NULL, cycles = NULL) {
  sub <- max(1, ceiling(2 * (max(lam) + max(cs) * mu) * plen / nstep))
  e <- list(lam = lam, mu = mu, cs = cs, k = 0:top, top = top, nstep = nstep,
            sub = sub, h = plen / nstep / sub)
  big <- 0
  p <- if (is.null(p0)) c(1, rep(0, top)) else p0
  if (is.null(cycles)) {
    for (cy in seq_len(200)) {
      q <- .erlrun(p, FALSE, e)
      big <- max(big, q$big)
      p1 <- q$p
      done <- max(abs(p1 - p)) < 1e-10
      p <- p1
      if (done) break
    }
  } else {
    for (cy in seq_len(cycles - 1)) {
      q <- .erlrun(p, FALSE, e)
      big <- max(big, q$big)
      p <- q$p
    }
  }
  r <- .erlrun(p, TRUE, e)
  r$big <- max(big, r$big)
  r
}

#' The probability of delay over one cycle of the M_t/M/c_t queue in its
#' periodic regime (.erlrk() from an empty system until the day repeats).
#' Returns the curve and each period's maximum and mean.
#' @noRd
.erltv <- function(lam, mu, cs, plen, nstep, fn) {
  if (length(unique(mu)) != 1L) {
    .ckstop(fn, "`tv` needs one service rate `mu` for all periods")
  }
  plen <- .cknum(plen, "plen", fn, positive = TRUE)
  nstep <- .cknum(nstep, "nstep", fn, min = 4, max = 1e4, whole = TRUE)
  mu <- mu[1L]
  n <- length(lam)
  top <- ceiling(max(cs) + max(lam) / mu + 10 * sqrt(max(lam) / mu + 1) + 20)
  r <- .erlrk(lam, mu, cs, plen, nstep, top)
  tt <- rep((seq_len(n) - 1) * plen, each = nstep) +
    rep(seq_len(nstep) - 1, n) * plen / nstep
  list(curve = data.frame(t = tt, pd = as.vector(r$pd)),
       pmax = apply(r$pd, 2, max), pavg = colMeans(r$pd))
}

#' The target checked for its measure.
#' @noRd
.erltgt <- function(tgt, by, pat, fn) {
  tgt <- .cknum(tgt, "tgt", fn)
  if (by == "wq" && tgt <= 0) .ckstop(fn, "`tgt` must be positive")
  if (by != "wq" && (tgt <= 0 || tgt >= 1)) {
    .ckstop(fn, "`tgt` must be a share in (0, 1)")
  }
  if (by == "pab" && is.null(pat)) {
    .ckstop(fn, "`by = \"pab\"` needs `pat`, the mean patience")
  }
  tgt
}

#' The least servers of period i meeting the target, and the measures.
#' @noRd
.erlsrch <- function(a, i, pat, by, tgt, cmax, fn) {
  k <- match(by, c("sl", "pw", "wq", "pab"))
  col <- c(5L, 2L, 3L, 6L)[k]
  th <- if (is.null(pat)) 0 else 1 / a$pat[i]
  cc <- if (th == 0) floor(a$lam[i] / a$mu[i]) + 1 else 1
  repeat {
    if (cc > cmax) {
      .ckstop(fn, paste("no number of servers up to `cmax` = %s meets",
                        "the target in period %d"),
              format(cmax, digits = 15), i)
    }
    v <- .erl1(a$lam[i], a$mu[i], cc, a$t, th)
    if (if (k == 1L) v[col] >= tgt else v[col] <= tgt) break
    cc <- cc + 1
  }
  list(cc, v)
}

#' The Halfin-Whitt beta of a probability of waiting a: bisection of
#' 1 / (1 + b pnorm(b) / dnorm(b)) = a on \[0, 40\].
#' @noRd
.erlhw <- function(a) {
  lo <- 0
  hi <- 40
  while (hi - lo > 1e-12) {
    m <- (lo + hi) / 2
    f <- 1 / (1 + m * stats::pnorm(m) / stats::dnorm(m))
    if (f > a) lo <- m else hi <- m
  }
  (lo + hi) / 2
}

#' The integral from 0 to x of the cyclic step function of the rates l
#' over periods of length plen (.erllag()).
#' @noRd
.erlcumf <- function(l, plen) {
  n <- length(l)
  cum <- c(0, cumsum(l * plen))
  tl <- n * plen
  function(x) {
    k <- floor(x / tl)
    r <- x - k * tl
    j <- pmin(floor(r / plen), n - 1)
    k * cum[n + 1L] + cum[j + 1L] + (r - j * plen) * l[j + 1L]
  }
}

#' The exponential lag of .erllag(): the mean of the infinite-server load
#' over each period, from the periodic steady state.
#' @noRd
.erlexpl <- function(l, mu, plen) {
  n <- length(l)
  e <- exp(-mu * plen)
  m <- 0
  for (i in seq_len(n)) m <- l[i] / mu + (m - l[i] / mu) * e
  m <- m / (1 - exp(-mu * n * plen))
  out <- numeric(n)
  for (i in seq_len(n)) {
    out[i] <- mu * (l[i] / mu + (m - l[i] / mu) * (1 - e) / (mu * plen))
    m <- l[i] / mu + (m - l[i] / mu) * e
  }
  out
}

#' The right-hand side of the forward equations of .erlrk(): births at
#' rate l, deaths at min(k, c) mu, truncated at top.
#' @noRd
.erlrhs <- function(p, l, c, e) {
  k <- e$k
  top <- e$top
  d <- pmin(k, c) * e$mu * p
  b <- l * p
  b[top + 1L] <- 0
  q <- -b - d
  q[-1L] <- q[-1L] + b[-(top + 1L)]
  q[-(top + 1L)] <- q[-(top + 1L)] + d[-1L]
  q
}

#' One cycle of .erlrk() from p by fourth-order Runge-Kutta steps; with rec
#' the probability of delay and queue length at each step and period end.
#' @noRd
.erlrun <- function(p, rec, e) {
  n <- length(e$lam)
  k <- e$k
  h <- e$h
  bg <- 0
  pd <- lq <- matrix(NA_real_, e$nstep, n)
  pde <- lqe <- numeric(n)
  for (i in seq_len(n)) {
    l <- e$lam[i]
    c <- e$cs[i]
    for (j in seq_len(e$nstep)) {
      if (rec) {
        pd[j, i] <- sum(p[k >= c])
        lq[j, i] <- sum(pmax(k - c, 0) * p)
      }
      for (u in seq_len(e$sub)) {
        k1 <- .erlrhs(p, l, c, e)
        k2 <- .erlrhs(p + h / 2 * k1, l, c, e)
        k3 <- .erlrhs(p + h / 2 * k2, l, c, e)
        k4 <- .erlrhs(p + h * k3, l, c, e)
        p <- p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        bg <- max(bg, p[e$top + 1L])
      }
    }
    if (rec) {
      pde[i] <- sum(p[k >= c])
      lqe[i] <- sum(pmax(k - c, 0) * p)
    }
  }
  list(p = p, pd = pd, lq = lq, pde = pde, lqe = lqe, big = bg)
}
