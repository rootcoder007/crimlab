# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Simulation of a time-varying many-server queue
#'
#' A discrete-event simulation of the \eqn{G_t/GI/s_t + GI}{Gt/GI/st + GI}
#' queue in its periodic regime: calls arriving as a non-homogeneous
#' Poisson process with a rate repeating every cycle, service and patience
#' times of general laws, a staffing that changes on equal cells of the
#' cycle, first come first served, a finite or unlimited waiting room.
#' Independent replications give each measure per planning period and
#' over the cycle with a confidence interval, and the delay probability
#' over the cycle as a curve with its band. With exponential service and
#' patience the exact curve of the Markov model ([erlcyc()]) is given
#' beside the simulated one.
#'
#' @section Setting and notation:
#' Time \eqn{t \ge 0}{t >= 0}; the cycle \eqn{[0, T)}{[0, T)} (`cyc`) cut
#' into \eqn{I}{I} planning periods of length `plen` and into
#' \eqn{J}{J} record points \eqn{t_j = jT/J}{t_j = j T / J} (`nrec`).
#' Arrivals: a Poisson process of rate \eqn{\lambda(t) = \lambda(t +
#' T)}{lam(t) = lam(t + T)} given as in [erlcyc()]: the sinusoid
#' \eqn{\bar\lambda(1 + R_A \sin(2\pi(t - \phi)/T))}{lbar (1 + ra sin(2 pi
#' (t - ph) / T))} or the values `lam` on equal cells, constant on each
#' (`interp = "step"`) or joined linearly. Service times \eqn{S}{S},
#' independent with law \eqn{F_S}{F_S}, mean \eqn{E S = 1/\mu}{E S = 1 /
#' mu} and squared coefficient of variation \eqn{c_S^2 = \mathrm{Var}(S) /
#' (E S)^2}{cS2 = Var(S) / (E S)^2}; patience times \eqn{G}{G} (how long
#' a caller waits before hanging up) independent with law \eqn{F_G}{F_G}
#' of mean `pat`, or none (no one abandons). The staffing \eqn{s(t)}{s(t)}
#' is `s[k]` on the k-th of `length(s)` equal cells of the cycle. The
#' waiting room holds \eqn{K}{K} calls (`room`; unlimited by default); a
#' call finding every server busy and the room full is blocked (lost).
#' \eqn{N(t)}{N(t)} is the number of calls in system, \eqn{B(t)}{B(t)} the
#' busy servers. The wait of a call is the time from its arrival to the
#' start of its service or to its abandonment.
#'
#' @section Laws:
#' `svc` and `patd` take `NULL` (exponential), a name (`"exp"`,
#' `"det"`), a list `list(d = <name>, cv2 = <c^2>, m = <mean>)` or a
#' numeric vector of observed durations (the empirical law: a draw is one
#' of them chosen uniformly, as `sample(x, 1)`). The mean is
#' \eqn{1/\mu}{1 / mu} for service and `pat` for patience unless `m` is
#' given; for the empirical law it is the mean of the data. With mean
#' \eqn{m}{m} and \eqn{c^2}{c2}:
#' \itemize{
#'   \item `"exp"`: rate \eqn{1/m}{1 / m}, \eqn{c^2 = 1}{c2 = 1}.
#'   \item `"erlang"`: \eqn{k = 1/c^2}{k = 1 / c2} phases (a whole
#'     number), gamma with shape \eqn{k}{k} and scale \eqn{m/k}{m / k}.
#'   \item `"h2"`: with probability \eqn{p}{p} exponential of mean
#'     \eqn{m/(2p)}{m / (2 p)}, else of mean \eqn{m/(2(1-p))}{m / (2 (1 -
#'     p))}, \eqn{p = (1 + \sqrt{(c^2-1)/(c^2+1)})/2}{p = (1 + sqrt((c2 -
#'     1) / (c2 + 1))) / 2} (balanced means: each phase carries half of
#'     the mean), \eqn{c^2 \ge 1}{c2 >= 1}.
#'   \item `"lnorm"`: \eqn{\log S \sim N(\log m - \sigma^2/2,
#'     \sigma^2)}{log S ~ N(log m - s2 / 2, s2)}, \eqn{\sigma^2 = \log(1 +
#'     c^2)}{s2 = log(1 + c2)}.
#'   \item `"gamma"`: shape \eqn{1/c^2}{1 / c2}, scale \eqn{m c^2}{m c2}.
#'   \item `"weibull"`: shape \eqn{k}{k} solving \eqn{\Gamma(1 + 2/k) /
#'     \Gamma(1 + 1/k)^2 = 1 + c^2}{G(1 + 2/k) / G(1 + 1/k)^2 = 1 + c2}
#'     (bisection on \eqn{\log k}{log k} over \eqn{[\log 0.05, \log
#'     10^4]}{[log 0.05, log 1e4]}, 200 halvings), scale \eqn{m / \Gamma(1
#'     + 1/k)}{m / G(1 + 1/k)}.
#'   \item `"det"`: every duration equals \eqn{m}{m}, \eqn{c^2 = 0}{c2 =
#'     0}.
#' }
#' Random numbers come from the core generator, the Mersenne twister of
#' R seeded as `set.seed(seed)` seeds it, with the transformations of
#' `rexp`, `rgamma`, `rlnorm`, `rweibull`, `runif` and `sample`; R's own
#' stream is not used or changed. The one generator serves every binding,
#' so R, the command line and Python give the same result for a seed.
#'
#' @section Algorithm:
#' Each replication starts empty at time 0 and runs `ncyc` cycles; the
#' first `nwarm` are discarded (the start-up), the rest are measured, so
#' the estimates are of the periodic regime when `nwarm` cycles suffice to
#' forget the empty start. Arrivals are made by thinning (Lewis and
#' Shedler 1979): candidates of a Poisson process of rate
#' \eqn{\lambda^* = \max_t \lambda(t)}{lam* = max lam(t)}, a candidate at
#' \eqn{t}{t} kept when \eqn{U \lambda^* \le \lambda(t)}{U lam* <= lam(t)}
#' with \eqn{U}{U} uniform; this is exact for every rate kind. A call
#' draws its service time, then its patience. Pending departures and
#' abandonments are kept in a binary heap ordered by time (ties by call
#' number), so each event costs \eqn{O(\log n)}{O(log n)} in the number
#' pending; the next arrival and the next record point are compared with
#' its top. At a record point \eqn{t_j}{t_j} the staffing of the cell
#' starting there takes effect, then \eqn{N(t_j)}{N(t_j)} is recorded;
#' simultaneous events run in the order record point, departure or
#' abandonment, arrival.
#'
#' When the staffing falls below the busy servers, `rel = "exh"`
#' (exhaustive, the usual call-centre rule) lets each removed server finish
#' the call in hand: no new call starts until \eqn{B(t) < s(t)}{B(t) <
#' s(t)}. `rel = "pre"` (pre-emptive) releases at once the calls begun
#' last; each returns to the head of the queue with its remaining service
#' time and a newly drawn patience. With exponential service and patience
#' the pre-emptive rule is the Markov chain of [erlcyc()] (departure rate
#' \eqn{\mu\min(N, s)}{mu min(N, s)}, abandonment rate \eqn{\theta(N -
#' s)^+}{theta (N - s)+}), so the exact curve is that of the pre-emptive
#' rule; the two rules differ only in the minutes after a drop in staffing
#' (in the example of the tests by less than the simulation error).
#'
#' The `nrep` replications use consecutive stretches of one stream
#' seeded by `seed`, so they are independent. The work is about
#' \eqn{\bar\lambda T \cdot}{lbar T} `ncyc` `nrep` events times
#' \eqn{\log}{log} of the calls pending.
#'
#' @section Estimators and their variance:
#' In replication \eqn{r = 1, \dots, R}{r = 1..R} and period \eqn{i}{i}
#' (or the whole cycle), over the measured cycles: \eqn{A}{A} arrivals,
#' \eqn{D}{D} of them finding \eqn{B \ge s}{B >= s} (delayed; blocked calls
#' included), \eqn{L}{L} blocked, \eqn{Q}{Q} abandoned, \eqn{V}{V} ended
#' waits (served or abandoned) of total \eqn{\Sigma W}{sum W}, \eqn{H}{H}
#' served within \eqn{\tau}{tau} (`tau`). A call belongs to the period of
#' its arrival. The measures of the replication:
#' \deqn{\hat p_D = D/A,\quad \hat W = \Sigma W / V,\quad \widehat{SL} =
#'   H/A,\quad \hat p_{ab} = Q/A,\quad \hat p_{bl} = L/A,}{pd = D / A, wq =
#'   sum W / V, sl = H / A, pab = Q / A, pbl = L / A,}
#' \deqn{\widehat{occ} = \frac{\int B(t)\,dt}{\int s(t)\,dt},\quad
#'   \hat E N = \frac{1}{|P|}\int_P N(t)\,dt,}{occ = int B dt / int s dt,
#'   en = (1 / |P|) int over P of N(t) dt,}
#' integrals over the measured part \eqn{P}{P} of the period; and at each
#' record point \eqn{\hat p(t_j) = \frac{1}{C}\sum_c 1\{N(t_j + cT) \ge
#' s(t_j)\}}{p(t_j) = mean over the C measured cycles of 1(N(t_j + c T)
#' >= s(t_j))} and the mean of \eqn{N(t_j + cT)}{N(t_j + c T)}. Under
#' unlimited room, Poisson arrivals see time averages, so \eqn{\hat
#' p_D}{pd} estimates the time average of \eqn{P(N \ge s)}{P(N >= s)} over
#' the period weighted by \eqn{\lambda(t)}{lam(t)}; \eqn{\hat
#' p(t_j)}{p(t_j)} estimates \eqn{P(N(t_j) \ge s(t_j))}{P(N(t_j) >=
#' s(t_j))}, the quantity of [erlcyc()] and [erlisa()]. `sl` counts a
#' blocked or abandoning call as not served in time; with `tau = 0`
#' it is the share answered at once.
#'
#' Each measure \eqn{x_r}{x_r} is one number per replication; the result
#' is \eqn{\bar x = R^{-1}\sum_r x_r}{xbar = mean of x_r} with the
#' interval \eqn{\bar x \pm t_{R-1, (1+\gamma)/2}\, s_x/\sqrt{R}}{xbar +-
#' t(R - 1, (1 + level) / 2) s_x / sqrt(R)}, \eqn{s_x}{s_x} the sample
#' standard deviation over the replications and \eqn{\gamma}{level}
#' `level`. The replications are independent and identically distributed,
#' so the interval has its level asymptotically in \eqn{R}{R} (exactly
#' when the \eqn{x_r}{x_r} are normal). A ratio is formed within each
#' replication and so carries an \eqn{O(1/A)}{O(1 / A)} bias the interval
#' does not cover; it is negligible when each replication has many
#' arrivals in the period. A replication with no arrival (or no ended
#' wait) in a period gives no value there and is left out of that mean;
#' an interval needs two values or more (else `NaN`).
#'
#' @section Exact values for checking:
#' With exponential service and patience (or none) and unlimited room the
#' result's `curve` also holds `px` and `ex`, \eqn{P(N(t_j) \ge
#' s(t_j))}{P(N(t_j) >= s(t_j))} and \eqn{E N(t_j)}{E N(t_j)} in the
#' periodic regime of the \eqn{M_t/M/s_t(+M)}{Mt/M/st(+M)} chain, from
#' the Kolmogorov forward equations of [erlcyc()] (exact for
#' `rel = "pre"`; left out when the evaluation would pass
#' \eqn{10^7}{1e7} Runge-Kutta steps of one cycle times states, as for a
#' large staff). Stationary checks used in the tests (Shortle et al.
#' 2018): Erlang C for \eqn{M/M/s}{M/M/s}, \eqn{P(W > 0) = C(s, a)}{P(W >
#' 0) = C(s, a)}, \eqn{E W = C(s, a)/(s\mu - \lambda)}{E W = C(s, a) / (s
#' mu - lam)} (section 3.3); the birth-death law of
#' \eqn{M/M/s+M}{M/M/s+M} (section 3.10); Pollaczek-Khinchine for one
#' server, \deqn{E W = \frac{\lambda E[S^2]}{2(1 - \rho)} = \frac{1 +
#'   c_S^2}{2}\,\frac{\rho}{\mu - \lambda},\quad \rho = \lambda/\mu < 1}{E W
#'   = lam E[S^2] / (2 (1 - rho)) = (1 + cS2) / 2 rho / (mu - lam), rho =
#'   lam / mu < 1} (section 6.1); and for infinitely many servers
#' \eqn{N}{N} Poisson of mean \eqn{\lambda E S}{lam E S} whatever the
#' service law (eq. 3.59 and the remark after it).
#'
#' @section Assumptions and limits:
#' Poisson arrivals given by their rate (no renewal arrivals other than
#' Poisson: no cited source in the package library defines the
#' time-varying renewal input, so none is offered); independent service
#' and patience times, independent of the arrivals; one class of calls;
#' first come first served; no retrials (a blocked or abandoning call is
#' gone); servers identical. The periodic regime is reached only if
#' `nwarm` cycles forget the empty start: check by raising `nwarm`. A
#' period whose arrival rate exceeds the departure rate of its staff with
#' no abandonment builds a queue the next periods inherit. Not done:
#' priorities, skills routing, call-backs, breaks inside a cell.
#'
#' Errors: no rate or both kinds; `s` not whole numbers from 0 to
#' \eqn{10^7}{1e7} or of a length not dividing `nrec`; an unknown law, a
#' family needing `cv2` without it, `"erlang"` with \eqn{1/c^2}{1 / c2}
#' not whole, `"h2"` with \eqn{c^2 < 1}{c2 < 1}; `nrep` below 2; `nwarm`
#' not below `ncyc`; more than \eqn{5\times 10^8}{5e8} expected arrivals;
#' with `trace`, more than \eqn{10^6}{1e6} calls in a replication.
#'
#' @inheritParams erlcyc
#' @param mu The service rate: one number above 0; the service mean is
#'   \eqn{1/\mu}{1 / mu} unless `svc` gives another.
#' @param s The staffing: whole numbers from 0 on `length(s)` equal cells
#'   of the cycle (one number: constant); `length(s)` divides `nrec`.
#' @param svc `NULL` (exponential) or the service law: a name, a list
#'   `list(d = , cv2 = , m = )` or observed durations (see Laws).
#' @param pat `NULL` (no abandonment) or the mean patience: one number
#'   above 0.
#' @param patd `NULL` (exponential patience of mean `pat`) or the patience
#'   law, as `svc`.
#' @param rel `"exh"` (exhaustive, the default) or `"pre"` (pre-emptive):
#'   a server removed while busy finishes or releases its call.
#' @param room `NULL` (unlimited) or the waiting places: one whole number
#'   from 0.
#' @param tau The service-level threshold: one number from 0 (0).
#' @param plen The planning period of the summaries: one number dividing
#'   `cyc`. Default 1.
#' @param nrec The record points of the cycle: one whole number, a
#'   multiple of the periods (288).
#' @param nrep The replications: one whole number from 2 (20).
#' @param ncyc The cycles of each replication: one whole number from 1 (3).
#' @param nwarm The first cycles discarded: one whole number below `ncyc` (1).
#' @param level The level of the intervals: one number in (0, 1) (0.95).
#' @param seed The seed: one whole number (42).
#' @param trace `TRUE` to return the calls of the first replication.
#' @return A list of class `qdes`: `per` (a row per period: `per`, `t0`,
#'   and for each measure `pd`, `wq`, `sl`, `pab`, `pbl`, `occ`, `en` its
#'   mean and the limits `<name>lo`, `<name>hi`); `tot` (the same over the
#'   cycle, one row); `curve` (a row per record point: `t`, `lam`, `s`,
#'   `pd`, `pdlo`, `pdhi` for \eqn{P(N(t_j) \ge s(t_j))}{P(N(t_j) >=
#'   s(t_j))}, `en`, `enlo`, `enhi` for \eqn{E N(t_j)}{E N(t_j)}, and
#'   `px`, `ex` when exact values exist); `pdavg` (the mean of `curve$pd`
#'   over the record points, then the limits of its t interval over the
#'   replications, each replication giving its own mean: three numbers);
#'   `trace` with `trace = TRUE` (a
#'   row per call: `a` arrival, `svc`, `pat` the durations drawn, `st`
#'   first service start, `end` departure or abandonment, `out` 2 served,
#'   3 abandoned, 4 blocked, 0 or 1 still waiting or in service at the
#'   end); `svc`, `pat` (the laws: `d`, `m`, `cv2`), `rel`, `room`, `tau`,
#'   `nrep`, `ncyc`, `nwarm`, `level`, `seed`, `narr` (measured
#'   arrivals), `markov` (exact values given), `cyc`, `plen`, `nrec`.
#' @references
#'   Lewis, P. A. W. and Shedler, G. S. (1979). Simulation of
#'   nonhomogeneous Poisson processes by thinning. *Naval Research
#'   Logistics Quarterly*, 26(3), 403-413. \doi{10.1002/nav.3800260304}
#'
#'   Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#'   *Fundamentals of Queueing Theory*, 5th ed. Wiley. ISBN
#'   9781118943526. Sections 3.3, 3.7 (eq. 3.59), 3.10 and 6.1.
#'
#'   Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#'   time-varying demand when setting staffing requirements for a service
#'   system. *Production and Operations Management*, 16(1), 13-39.
#'   \doi{10.1111/j.1937-5956.2007.tb00164.x} (section 4.4).
#' @seealso [qdesv()] for the effect of service variability, [erlcyc()]
#'   and [erlisa()] with `eval = "sim"`, [qdesp] for the plots, [qsamp()]
#'   for the bookkeeping of an observed log.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 20 calls an hour on average, 30-minute calls, lognormal with cv2 2
#' q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
#'           svc = list(d = "lnorm", cv2 = 2), nrep = 5, nrec = 96)
#' q
#' head(q$per[, c("per", "pd", "pdlo", "pdhi", "wq")])
#' @export
qdes <- function(lam = NULL, interp = "step", lbar = NULL, ra = NULL,
                 mu, s, svc = NULL, pat = NULL, patd = NULL, rel = "exh",
                 room = NULL, tau = 0, cyc = 24, ph = 0, plen = 1,
                 nrec = 288, nrep = 20, ncyc = 3, nwarm = 1, level = 0.95,
                 seed = 42, trace = FALSE) {
  r <- .sv("qdes", list(lam = lam, interp = interp, lbar = lbar, ra = ra,
                        mu = mu, s = s, svc = svc, pat = pat, patd = patd,
                        rel = rel, room = room, tau = tau, cyc = cyc,
                        ph = ph, plen = plen, nrec = nrec, nrep = nrep,
                        ncyc = ncyc, nwarm = nwarm, level = level,
                        seed = seed, trace = trace))
  for (k in intersect(c("per", "tot", "curve", "trace"), names(r))) {
    r[[k]] <- as.data.frame(r[[k]])
  }
  class(r) <- "qdes"
  r
}

#' @export
print.qdes <- function(x, ...) {
  cat("qdes: service ", .qdlaw(x$svc), ", patience ", .qdlaw(x$pat),
      "; ", x$nrep, " replications of ", x$ncyc, " cycles (", x$nwarm,
      " discarded), rule ", x$rel, "\n", sep = "")
  t <- x$tot
  f <- function(k) {
    sprintf("%.4f [%.4f, %.4f]", t[[k]], t[[paste0(k, "lo")]],
            t[[paste0(k, "hi")]])
  }
  lb <- c(pd = "P(delay)", wq = "mean wait", sl = "service level",
          pab = "abandoned", pbl = "blocked", occ = "occupancy",
          en = "mean in system")
  for (k in names(lb)) cat(sprintf("  %-15s %s\n", lb[[k]], f(k)))
  cat("  (", format(100 * x$level), "% t intervals over replications)\n",
      sep = "")
  invisible(x)
}

#' Why service-time variability matters: one queue, several cv2
#'
#' The queue of [qdes()] simulated once for each squared coefficient of
#' variation \eqn{c_S^2}{cS2} in `cv2`, the service mean held at
#' \eqn{1/\mu}{1 / mu}: the measures over the cycle with their intervals,
#' and for one server with a constant rate and no abandonment the exact
#' Pollaczek-Khinchine mean wait beside them.
#'
#' @section Model and estimators:
#' Those of [qdes()], with the service law of the family `law` of mean
#' \eqn{1/\mu}{1 / mu} and squared coefficient of variation each value of
#' `cv2` in turn (`0`: deterministic whatever `law`). Every value is run
#' with the same `seed`. With \eqn{s = 1}{s = 1}, a constant rate
#' \eqn{\lambda}{lam}, \eqn{\rho = \lambda/\mu < 1}{rho = lam / mu < 1}, no
#' patience and unlimited room, `pk` is (Shortle et al. 2018, section 6.1)
#' \deqn{E W_q = \frac{\lambda (1 + c_S^2)}{2\mu^2(1 - \rho)},}{E Wq = lam
#'   (1 + cS2) / (2 mu^2 (1 - rho)),}
#' linear in \eqn{c_S^2}{cS2}: at equal mean, the deterministic service
#' halves the wait of the exponential one and \eqn{c_S^2 = 4}{cS2 = 4}
#' multiplies it by 2.5. With several servers there is no exact formula
#' and the table is the evidence; Erlang C fixes \eqn{c_S^2 = 1}{cS2 = 1},
#' and the simulated rows show how far other values move the measures.
#' `pk` is `NaN` outside the one-server case.
#'
#' @section Assumptions and limits:
#' Those of [qdes()]; only the second moment of the service law is varied
#' (the family fixes the higher ones).
#'
#' @inheritParams qdes
#' @param cv2 The squared coefficients of variation: 1 to 50 numbers from
#'   0 (`c(0, 0.5, 1, 2, 4)`).
#' @param law The family: `"gamma"` (the default), `"lnorm"`,
#'   `"weibull"`, `"h2"` (cv2 from 1) or `"erlang"` (1 / cv2 whole).
#' @return A list of class `qdesv`: `tab` (a row per `cv2`: `cv2`, the
#'   measures over the cycle with their limits as `qdes()$tot`, and `pk`),
#'   `law`, `mu`, `lbar`, `s`, and the settings as in [qdes()].
#' @references
#'   Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#'   *Fundamentals of Queueing Theory*, 5th ed. Wiley. ISBN
#'   9781118943526. Section 6.1.
#' @seealso [qdes()], [mgq()] for the moment formulas, [qdesp].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cyc = 500, nrec = 50,
#'            plen = 500, nrep = 5, cv2 = c(0, 1, 4))
#' v$tab[, c("cv2", "wq", "wqlo", "wqhi", "pk")]
#' @export
qdesv <- function(lam = NULL, interp = "step", lbar = NULL, ra = NULL,
                  mu, s, cv2 = c(0, 0.5, 1, 2, 4), law = "gamma",
                  pat = NULL, patd = NULL, rel = "exh", room = NULL,
                  tau = 0, cyc = 24, ph = 0, plen = 1, nrec = 288,
                  nrep = 20, ncyc = 3, nwarm = 1, level = 0.95,
                  seed = 42) {
  r <- .sv("qdesv", list(lam = lam, interp = interp, lbar = lbar, ra = ra,
                         mu = mu, s = s, cv2 = cv2, law = law, pat = pat,
                         patd = patd, rel = rel, room = room, tau = tau,
                         cyc = cyc, ph = ph, plen = plen, nrec = nrec,
                         nrep = nrep, ncyc = ncyc, nwarm = nwarm,
                         level = level, seed = seed))
  r$tab <- as.data.frame(r$tab)
  class(r) <- "qdesv"
  r
}

#' @export
print.qdesv <- function(x, ...) {
  cat("qdesv: ", x$law, " service of mean ", format(signif(1 / x$mu, 4)),
      ", ", x$nrep, " replications; ", format(100 * x$level),
      "% t intervals\n", sep = "")
  t <- x$tab
  d <- data.frame(cv2 = t$cv2,
                  pd = sprintf("%.4f [%.4f, %.4f]", t$pd, t$pdlo, t$pdhi),
                  wq = sprintf("%.4f [%.4f, %.4f]", t$wq, t$wqlo, t$wqhi),
                  pk = ifelse(is.na(t$pk), "", sprintf("%.4f", t$pk)))
  print(d, row.names = FALSE)
  invisible(x)
}

#' the law as printed: name, mean and cv2
#' @noRd
.qdlaw <- function(l) {
  if (identical(l$d, "none")) return("none")
  paste0(l$d, " (mean ", format(signif(l$m, 4)), ", cv2 ",
         format(signif(l$cv2, 3)), ")")
}
