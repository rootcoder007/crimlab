# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Staffing for cyclic demand: SIPP and its variants, evaluated exactly
#'
#' Staffs each planning period of a daily (or any) cycle by the stationary
#' independent period-by-period rules of Green, Kolesar and Soares (2001),
#' SIPP Avg, SIPP Max and SIPP Mix and their lagged forms, and by the
#' simple peak hour (SPHA) and modified offered load (MOL) rules of Green,
#' Kolesar and Whitt (2007), for an arrival rate that changes within the
#' periods (a sinusoid, or steps on a grid finer than the periods), and
#' computes what each staffing achieves on the time-varying queue: the
#' probability of delay over the cycle, the paper's reliability measures
#' and the staff-hours.
#'
#' @section Setting and notation:
#' Cycle of length \eqn{T}{T} (`cyc`, 24 hours by default), Poisson
#' arrivals at the periodic rate \eqn{\lambda(t)}{lam(t)}, exponential
#' service at rate \eqn{\mu}{mu}, and with `pat` exponential patience of
#' mean `pat` (abandonment rate \eqn{\theta = 1/}{theta = 1 /}`pat`, the
#' \eqn{M_t/M/s_t+M}{Mt/M/st+M} model). The rate is either the sinusoid
#' of Green, Kolesar and Soares (2001, equation 1), written with the
#' relative amplitude \eqn{R_A = A/\bar\lambda}{RA = A / lbar} and a shift
#' \eqn{\phi}{ph},
#' \deqn{\lambda(t) = \bar\lambda\,\big(1 + R_A \sin(\omega(t -
#'   \phi))\big), \qquad \omega = 2\pi/T,}{lam(t) = lbar (1 + RA sin(w (t -
#'   ph))), w = 2 pi / T,}
#' (`lbar`, `ra`, `ph`; their \eqn{A}{A} is `ra * lbar`, their phase is
#' \eqn{\phi = 0}{ph = 0}), or a step function `lam` with
#' \eqn{n_g}{ng} equal cells over the cycle, \eqn{\lambda(t) =
#' \lambda_j}{lam(t) = lam_j} on \eqn{[jT/n_g, (j+1)T/n_g)}{[j T / ng,
#' (j + 1) T / ng)}, so that rates given per planning period are the
#' special case \eqn{n_g = T/\ell}{ng = T / plen}; with `interp =
#' "linear"` the values are taken at the cell starts and joined by straight
#' lines, \eqn{\lambda(t_j + u) = \lambda_j + (\lambda_{j+1} -
#' \lambda_j)u/\Delta}{lam(t_j + u) = lam_j + (lam_{j+1} - lam_j) u / D}
#' (\eqn{\lambda_{n_g} = \lambda_0}{lam_ng = lam_0}), a smooth reading of
#' counts by half-hour. The cycle is cut into
#' \eqn{J = T/\ell}{J = T / plen} planning periods \eqn{I_i = [(i-1)\ell,
#' i\ell)}{I_i = [(i - 1) plen, i plen)} (`plen` must divide `cyc`), each
#' staffed with \eqn{s_i}{s_i} servers. The paper's \eqn{\tau}{tau}, the
#' target probability of delay, is `tgt`; their \eqn{PP}{PP} is `plen`;
#' their \eqn{\rho = \bar\lambda/\mu}{rho = lbar / mu}.
#'
#' @section Rules:
#' Each rule turns the rate over a window into an effective rate
#' \eqn{\tilde\lambda_i}{lam~_i}, and \eqn{s_i}{s_i} is the least number
#' with \eqn{C(s, \tilde\lambda_i/\mu) \le \tau}{C(s, lam~_i / mu) <= tau},
#' \eqn{C}{C} the Erlang C probability of delay (with `pat`, the Erlang A
#' probability that all servers are busy), searched upwards from
#' \eqn{\lfloor\tilde\lambda_i/\mu\rfloor + 1}{floor(lam~_i / mu) + 1}
#' (from 1 with `pat`) as the paper's "iterative version of the Erlang
#' delay equation" (with `pat`, a number \eqn{s}{s} with \eqn{s\mu <
#' \lambda}{s mu < lam} whose queue would need more than \eqn{10^6}{1e6}
#' states to settle is taken as always busy). With \eqn{W_i = I_i}{W_i =
#' I_i} (no lag) or
#' \eqn{W_i = I_i - L}{W_i = I_i - L} (lagged):
#' \describe{
#'   \item{`"savg"`, `"lavg"`}{SIPP Avg and Lag Avg: \eqn{\tilde\lambda_i
#'     = \ell^{-1}\int_{W_i}\lambda(u)\,du}{lam~_i = (1 / plen) integral
#'     over W_i of lam(u) du} (exact: closed form for the sinusoid).}
#'   \item{`"smax"`, `"lmax"`}{SIPP Max and Lag Max: the largest rate in
#'     \eqn{W_i}{W_i}. With `mx = "grid"` (the default) the largest of the
#'     rates at the record points \eqn{a, a + T/n, \dots}{a, a + T / n,
#'     ...} before the window's end (\eqn{n}{n} = `nrec`, the paper's
#'     5-minute points); `mx = "exact"` the supremum.}
#'   \item{`"smix"`, `"lmix"`}{SIPP Mix and Lag Mix: the average when the
#'     rate is strictly increasing over \eqn{W_i}{W_i}, the maximum
#'     otherwise (paper, section 3.2; for steps: more than one cell met and
#'     their values strictly increasing).}
#'   \item{`"spha"`, `"lspha"`}{The simple peak hour approximation and its
#'     lagged form for long staffing intervals (Green, Kolesar and Whitt
#'     2007, sections 3.2 and 4.1): staff to the peak rate in the
#'     interval, the same computation as `"smax"` and `"lmax"`.}
#'   \item{`"mavg"`, `"mmax"`}{The modified offered load (2007, section
#'     4.3, equation 4.14): the average and the largest over \eqn{I_i}{I_i}
#'     of \eqn{\lambda_{MOL}(t) = \mu\, m_\infty(t)}{lamMOL(t) = mu m(t)},
#'     \eqn{m_\infty}{m} the infinite-server mean of [erlinf()].}
#' }
#' The lag (paper, equation 4, from Eick, Massey and Whitt 1993) is
#' \deqn{L = \frac{\cot^{-1}(\mu/\omega)}{\omega} = \frac{\arctan(\omega/
#'   \mu)}{\omega}}{L = acot(mu / w) / w = atan(w / mu) / w}
#' (`lag = "emw"`), or their approximation \eqn{L = 1/\mu}{L = 1 / mu}
#' (`lag = "mu"`, Green and Kolesar 1998), or a number.
#'
#' @section Evaluation:
#' With \eqn{p_n(t)}{p_n(t)} the probability of \eqn{n}{n} in the system
#' and \eqn{s(t) = s_i}{s(t) = s_i} on \eqn{I_i}{I_i}, the Kolmogorov
#' forward equations (paper, equation 2, here with abandonment)
#' \deqn{p_n' = \lambda(t)\,p_{n-1} + d_{n+1}\,p_{n+1} - (\lambda(t) +
#'   d_n)\,p_n, \qquad d_n = \min(n, s(t))\,\mu + (n - s(t))^+\,\theta,}{
#'   p_n' = lam(t) p_{n-1} + d_{n+1} p_{n+1} - (lam(t) + d_n) p_n, d_n =
#'   min(n, s(t)) mu + (n - s(t))+ theta,}
#' on the states \eqn{0, \dots, N}{0, ..., N}, \eqn{N = \lceil \max_i s_i +
#' a^* + 10\sqrt{a^* + 1} + 20\rceil}{N = ceiling(max s_i + a* + 10 sqrt(a*
#' + 1) + 20)}, \eqn{a^* = \max_t\lambda(t)/\mu}{a* = max lam(t) / mu}, no
#' arrival admitted at \eqn{N}{N} (the largest \eqn{p_N(t)}{p_N(t)} seen is
#' `ptop` in `tab`), are integrated by the classical fourth-order
#' Runge-Kutta method with \eqn{\lambda(t)}{lam(t)} evaluated at the stage
#' times, between breakpoints (period starts, record points and the cells
#' of a step rate), each gap cut into equal steps \eqn{h}{h} with
#' \eqn{2h(\max\lambda + \max_i s_i\mu + N\theta) \le 1}{2 h (max lam +
#' max s mu + N theta) <= 1} (inside the method's region of stability). From
#' an empty system the cycle is repeated until the state at the start of a
#' cycle changes by less than \eqn{10^{-10}}{1e-10} in every probability
#' (at most 200 cycles), the periodic steady state the paper studies; one
#' more cycle is then run and recorded. This is the one engine of the
#' package's time-varying queues: [erlstf()] with `tv = TRUE`, [erlcmp()]
#' and [erltr()] run it with the rate constant in each period, so where
#' the rates are steps their numbers are the same.
#' The probability of delay is (paper, equation 3)
#' \deqn{p_D(t) = 1 - \sum_{n=0}^{s(t)-1} p_n(t),}{pD(t) = 1 - sum_{n <
#'   s(t)} p_n(t),}
#' recorded at \eqn{t_j = jT/n}{t_j = j T / n}, \eqn{j = 0, \dots, n-1}{j =
#' 0, ..., n - 1}, \eqn{n}{n} = `nrec` (288: every 5 minutes of a day), at
#' a period start with the new staffing.
#'
#' @section Measures:
#' As the paper's section 1, step (iv), for each rule (`tab`): `avg` the
#' mean of the \eqn{n}{n} values \eqn{p_D(t_j)}{pD(t_j)}; `wavg` their
#' mean weighted by \eqn{\lambda(t_j)}{lam(t_j)}, the share of arrivals
#' delayed (the paper's "24-hour average" is not defined more closely:
#' both are given); `pmax` the largest \eqn{p_D(t_j)}{pD(t_j)}; with the
#' cycle cut into `nint` intervals (48 half-hours) and
#' \eqn{\bar p_k}{pbar_k} the mean of the \eqn{n/}{n /}`nint` values in
#' interval \eqn{k}{k}: `pimax` \eqn{\max_k \bar p_k}{max pbar_k}, `nab`
#' the number of \eqn{k}{k} with \eqn{\bar p_k > \tau}{pbar_k > tau},
#' `n110` the number with \eqn{\bar p_k > 1.1\tau}{pbar_k > 1.1 tau};
#' `rel` is `n110 == 0`, the paper's reliability; `shrs` the staff-hours
#' \eqn{\ell\sum_i s_i}{plen sum s_i}; `pab` (with `pat`) the share of
#' arrivals abandoning, \eqn{\sum_j \theta E[(N(t_j) - s(t_j))^+] / \sum_j
#' \lambda(t_j)}{sum theta E(N - s)+ / sum lam}. `win` is the code of the
#' paper's Table 9 when the six rules `savg` to `lmix` are all asked for:
#' among the rules with `n110 == 0` the one with the fewest staff-hours,
#' ties broken in the order SIPP Avg, SIPP Max, Lag Avg, Lag Max, SIPP
#' Mix, Lag Mix; 4 SIPP Avg, 5 SIPP Max, 6 SIPP Mix, 7 Lag Avg, 8 Lag Max,
#' 9 Lag Mix, 0 when none is reliable, -1 when the six are not all asked for.
#'
#' @section Assumptions and limits:
#' Poisson arrivals, exponential service (and patience), first come first
#' served, staffing changed only at period starts, servers that finish
#' service when the staffing drops (the death rate is
#' \eqn{\min(n, s(t))\mu}{min(n, s(t)) mu}, as in the paper's equation 2),
#' the periodic regime of a system that runs without end (not a day that
#' starts empty). For a step `lam` the nearest sinusoid (`rate$fit`, and
#' `ra`, `ph`: mean \eqn{\bar\lambda}{lbar}, amplitude and shift from the
#' first Fourier coefficients, \eqn{R_A}{RA} capped at 1) is returned for
#' the comparison of the paper's figure 4. Not done: general service or
#' patience distributions, the paper's quarter-hour and hourly variants of
#' the error count (use `nint`), schedules of shifts ([shmin()]).
#' The paper's numerical solver is not described beyond its reference
#' (Green, Kolesar and Svoronos 1991): its printed values are reproduced
#' to the rounding in some cases and differ by a few hundredths in others
#' (see the vignette `queues-and-staffing`).
#'
#' Errors: no rate, or both `lam` and `lbar`; `ra` outside \[0, 1\]; a
#' negative rate; `plen` that does not divide `cyc`; `nrec` not a multiple
#' of the periods and of `nint`, or above \eqn{10^5}{1e5}; a rule not among
#' those above; no number of
#' servers up to \eqn{10^6}{1e6} meeting the target; more than
#' \eqn{2\times 10^5}{2e5} states.
#'
#' @param lam `NULL` or the arrival rate on equal cells of the cycle: rates
#'   from 0 (a step function, or with `interp = "linear"` the rates at the
#'   cell starts). `NULL`, the default, takes the sinusoid of `lbar` and
#'   `ra`.
#' @param interp `"step"` (the default: `lam` constant on each cell) or
#'   `"linear"` (`lam` joined by straight lines, periodic).
#' @param lbar,ra With `lam` `NULL`: the mean rate (above 0) and the
#'   relative amplitude (from 0 to 1) of the sinusoid.
#' @param mu The service rate: one number above 0 (per unit of `cyc`).
#' @param tgt The target probability that a call waits: one number in (0, 1).
#'   Default `0.2`.
#' @param plen The planning period: one number dividing `cyc`. Default `1`.
#' @param rules `NULL` (the paper's six: `"savg"`, `"smax"`, `"smix"`,
#'   `"lavg"`, `"lmax"`, `"lmix"`) or names among those and `"spha"`,
#'   `"lspha"`, `"mavg"`, `"mmax"`.
#' @param lag `"emw"` (the default), `"mu"` or the lag: one number from 0
#'   to `cyc`.
#' @param mx `"grid"` (the default) or `"exact"`: the largest rate of a
#'   window over the record points or exactly.
#' @param pat `NULL` or the mean patience (Erlang A): one number above 0.
#'   `NULL`, the default, means no abandonment (Erlang C).
#' @param cyc The cycle length: one number above 0. Default `24`.
#' @param ph The shift of the sinusoid: one number. Default `0`.
#' @param nrec The record points of the cycle: one whole number from 2 to
#'   \eqn{10^5}{1e5}. Default `288`.
#' @param nint The intervals of the error count: one whole number.
#'   Default `48`.
#' @param eval `"exact"` (the default: the Markov evaluation above) or
#'   `"sim"`: also simulate the staffing of each rule with [qdes()].
#' @param svc,patd,rel,room,tau,nrep,ncyc,nwarm,level,seed With
#'   `eval = "sim"`: the simulation settings of [qdes()] (service law of
#'   mean \eqn{1/\mu}{1 / mu}, patience law of mean `pat`, removal rule,
#'   waiting room, service-level threshold, replications, cycles, cycles
#'   discarded, interval level, seed); ignored with `eval = "exact"`.
#'   Defaults `rel = "exh"`, `tau = 0`, `nrep = 20`, `ncyc = 3`, `nwarm = 1`,
#'   `level = 0.95`, `seed = 42`; `svc` and `patd` `NULL` (exponential),
#'   `room` `NULL` (unlimited).
#' @section Evaluation by simulation:
#' The rules choose staffing by Erlang C or A, that is for exponential
#' service and patience. With `eval = "sim"` the staffing of each rule is
#' also run through the simulation of [qdes()] with the service law `svc`
#' and the patience law `patd`, so a rule can be judged when calls are
#' not exponential. Added components: `sim` (a row per rule: the measures
#' of [qdes()] over the cycle, each with its `lo` and `hi` limits), `simper`
#' (a row per rule and period), `simcurve` (a row per rule and record
#' point: `pd`, `pdlo`, `pdhi` estimating \eqn{P(N(t_j) \ge s(t_j))}{P(N(t_j)
#' >= s(t_j))}, `en`, `enlo`, `enhi`, and `px`, `ex` when the model is
#' Markov) and `simcfg` (the settings). `tab` and `curve` stay the Markov
#' evaluation; with exponential laws and `rel = "pre"` the two agree up
#' to the simulation error, which the tests check.
#' @return A list of class `erlcyc`: `tab` (a row per rule: `rule`, `lab`,
#'   `avg`, `wavg`, `pmax`, `pimax`, `nab`, `n110`, `rel`, `shrs`, `pab`,
#'   `cycles`, `ptop`); `stf` (a row per rule and period: `rule`, `per`,
#'   `t0`, `leff` the effective rate, `s`); `curve` (a row per rule and
#'   record point: `rule`, `t`, `pd`, `lq` the mean queue
#'   \eqn{E[(N - s)^+]}{E(N - s)+}, `en` the mean number in system);
#'   `rate` (`t`, `lam`, `fit` the sinusoid nearest it); `win`; `kind`
#'   (`"sin"` or `"grid"`); `interp` (`"step"` or `"linear"`); `ncell` (the
#'   cells of `lam`, 0 for the
#'   sinusoid); `lbar`, `ra`, `ph`, `cyc`, `mu`, `th`, `tgt`,
#'   `plen`, `lag` (the lag used), `lagby`, `mx`, `nrec`, `nint`.
#' @references
#'   Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#'   approach for staffing service systems that have cyclic demands.
#'   *Operations Research*, 49(4), 549-564.
#'   \doi{10.1287/opre.49.4.549.11228} (equations 1 to 4, sections 1 to 4,
#'   figures 1 to 6, tables 1 to 9).
#'
#'   Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#'   time-varying demand when setting staffing requirements for a service
#'   system. *Production and Operations Management*, 16(1), 13-39.
#'   \doi{10.1111/j.1937-5956.2007.tb00164.x} (sections 3.2, 4.1, 4.3,
#'   4.4).
#'
#'   Eick, S. G., Massey, W. A. and Whitt, W. (1993). \eqn{M_t/G/\infty}{
#'   Mt/G/infinity} queues with sinusoidal arrival rates. *Management
#'   Science*, 39(2), 241-252. \doi{10.1287/mnsc.39.2.241}
#'
#'   Green, L. V. and Kolesar, P. J. (1998). A note on approximating peak
#'   congestion in \eqn{M_t/G/\infty}{Mt/G/infinity} queues with
#'   sinusoidal arrivals. *Management Science*, 44(11, part 2), S137-S144.
#'   \doi{10.1287/mnsc.44.11.s137} (the lag \eqn{1/\mu}{1 / mu}).
#'
#'   Green, L., Kolesar, P. and Svoronos, A. (1991). Some effects of
#'   nonstationarity on multiserver Markovian queueing systems.
#'   *Operations Research*, 39(3), 502-511. \doi{10.1287/opre.39.3.502}
#' @seealso [erlinf()] for the infinite-server load, [erlrel()] for the
#'   paper's grids of scenarios, [erlisa()] for iterative staffing,
#'   [erlstf()] for rates constant within periods.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the paper's example: 4-minute calls, 256 an hour on average
#' e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2,
#'             rules = c("savg", "smax"))
#' e
#' op <- par(no.readonly = TRUE)
#' plot(e, type = "rate")
#' plot(e, rule = "savg")
#' par(op)
#' @export
erlcyc <- function(lam = NULL, interp = "step", lbar = NULL,
                   ra = NULL, mu, tgt = 0.2,
                   plen = 1, rules = NULL, lag = "emw", mx = "grid",
                   pat = NULL, cyc = 24, ph = 0, nrec = 288, nint = 48,
                   eval = "exact", svc = NULL, patd = NULL, rel = "exh",
                   room = NULL, tau = 0, nrep = 20, ncyc = 3, nwarm = 1,
                   level = 0.95, seed = 42) {
  r <- .sv("erlcyc", list(lam = lam, interp = interp,
                          lbar = lbar, ra = ra, mu = mu,
                          tgt = tgt, plen = plen, rules = rules, lag = lag,
                          mx = mx, pat = pat, cyc = cyc, ph = ph,
                          nrec = nrec, nint = nint,
                          eval = eval, svc = svc, patd = patd, rel = rel,
                          room = room, tau = tau, nrep = nrep, ncyc = ncyc,
                          nwarm = nwarm, level = level, seed = seed))
  for (k in intersect(c("tab", "stf", "curve", "rate", "sim", "simper",
                        "simcurve"), names(r))) {
    r[[k]] <- as.data.frame(r[[k]], stringsAsFactors = FALSE)
  }
  class(r) <- "erlcyc"
  r
}

#' @export
print.erlcyc <- function(x, ...) {
  d <- x$tab
  cat("erlcyc: ", if (x$kind == "sin") {
    sprintf("sinusoidal rate, mean %s, RA = %s", format(x$lbar),
            format(x$ra))
  } else {
    sprintf("step rate, mean %s", format(x$lbar, digits = 6))
  }, sprintf(", Mu = %s, Target = %s, PP = %s", format(x$mu),
             format(x$tgt), format(x$plen)),
  if (x$th > 0) sprintf(", patience %s", format(1 / x$th)), "\n", sep = "")
  m <- rbind(sprintf("%.3f", d$avg), sprintf("%.3f", d$wavg),
             sprintf("%.3f", d$pmax), sprintf("%.3f", d$pimax),
             d$nab, d$n110, format(d$shrs))
  hh <- format(x$cyc / x$nint)
  dimnames(m) <- list(c("Avg pD (time)", "Avg pD (arrivals)",
                        "Max pD (record points)",
                        paste0("Max pD (", hh, " intervals)"),
                        "Intervals above target",
                        "Intervals above 110% of target", "Staff-hours"),
                      d$lab)
  if (x$th > 0) m <- rbind(m, "Share abandoning" = sprintf("%.4f", d$pab))
  print(noquote(m), right = TRUE)
  if (x$win >= 0) {
    cat("Winning method (Table 9 code ", x$win, "): ",
        if (x$win == 0) "none reliable" else
          c("SIPP Avg", "SIPP Max", "SIPP Mix", "Lag Avg", "Lag Max",
            "Lag Mix")[x$win - 3L], "\n", sep = "")
  }
  invisible(x)
}

#' The infinite-server offered load of a periodic arrival rate
#'
#' The mean number \eqn{m_\infty(t)}{m(t)} of busy servers of the
#' \eqn{M_t/M/\infty}{Mt/M/infinity} queue in its periodic regime, exactly:
#' for the sinusoid in closed form, with its lag and damping, and for a
#' step rate cell by cell; beside the pointwise stationary load
#' \eqn{\lambda(t)/\mu}{lam(t) / mu} and the lagged one \eqn{\lambda(t -
#' 1/\mu)/\mu}{lam(t - 1 / mu) / mu} (Green, Kolesar and Whitt 2007,
#' figures 4 and 5).
#'
#' @section Setting and notation:
#' As [erlcyc()]: rate \eqn{\lambda(t)}{lam(t)} of period \eqn{T}{T},
#' exponential service at rate \eqn{\mu}{mu}. The mean solves (Eick,
#' Massey and Whitt 1993, corollary 4; Green, Kolesar and Whitt 2007,
#' equation 4.12)
#' \deqn{m'(t) = \lambda(t) - \mu\, m(t).}{m'(t) = lam(t) - mu m(t).}
#'
#' @section Closed forms:
#' For \eqn{\lambda(t) = \bar\lambda(1 + R_A\sin(\omega(t - \phi)))}{lam(t)
#' = lbar (1 + RA sin(w (t - ph)))} the periodic solution is (2007,
#' equation 4.5, with \eqn{\gamma = \omega/\mu}{gamma = w / mu})
#' \deqn{m(t) = \frac{\bar\lambda}{\mu}\Big(1 + \frac{R_A}{1 + \gamma^2}
#'   \big[\sin\omega(t - \phi) - \gamma\cos\omega(t - \phi)\big]\Big) =
#'   \frac{\bar\lambda}{\mu}\big(1 + R_A\, \delta\, \sin\omega(t - \phi -
#'   L)\big),}{m(t) = (lbar / mu)(1 + RA / (1 + gamma^2) (sin w(t - ph) -
#'   gamma cos w(t - ph))) = (lbar / mu)(1 + RA d sin w(t - ph - L)),}
#' damping \eqn{\delta = \mu/\sqrt{\mu^2 + \omega^2}}{d = mu / sqrt(mu^2 +
#' w^2)} (`damp`) and lag \eqn{L = \arctan(\omega/\mu)/\omega}{L = atan(w /
#' mu) / w} (`lag`, Green, Kolesar and Soares 2001, equation 4). For steps
#' \eqn{\lambda_j}{lam_j} on cells of length \eqn{\Delta}{D}, within cell
#' \eqn{j}{j} \eqn{m(t_j + u) = \lambda_j/\mu + (m_j -
#' \lambda_j/\mu)e^{-\mu u}}{m(t_j + u) = lam_j / mu + (m_j - lam_j / mu)
#' exp(-mu u)} (for linear cells of slope \eqn{b_j}{b_j}: \eqn{m(t_j + u)
#' = A_j + B_j u + (m_j - A_j)e^{-\mu u}}{m = A + B u + (m_j - A) exp(-mu
#' u)}, \eqn{B_j = b_j/\mu}{B = b / mu}, \eqn{A_j = (\lambda_j -
#' B_j)/\mu}{A = (lam_j - B) / mu}), and the periodic \eqn{m_0 = M/(1 -
#' e^{-\mu T})}{m_0 = M /
#' (1 - exp(-mu T))}, \eqn{M}{M} the value after one cycle from 0. `tpk`
#' and `mpk` are the time and value of the peak of \eqn{m}{m} (exact for
#' the sinusoid, on the `n` points for steps). Not done: general service
#' times (the 2007 equation 4.1 with a service distribution \eqn{G}{G}).
#'
#' @inheritParams erlcyc
#' @param n The points of the cycle: one whole number from 2 to
#'   \eqn{10^6}{1e6}. Default `288`.
#' @return A list of class `erlinf`: `curve` (`t`, `lam`, `m`, `psa`,
#'   `lpsa`), `kind`, `lag` and `damp` (`NA` for steps), `mbar` (the mean
#'   load \eqn{\bar\lambda/\mu}{lbar / mu}), `tpk`, `mpk`, `mu`, `cyc`.
#' @references
#'   Eick, S. G., Massey, W. A. and Whitt, W. (1993). \eqn{M_t/G/\infty}{
#'   Mt/G/infinity} queues with sinusoidal arrival rates. *Management
#'   Science*, 39(2), 241-252. \doi{10.1287/mnsc.39.2.241}
#'
#'   Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#'   time-varying demand when setting staffing requirements for a service
#'   system. *Production and Operations Management*, 16(1), 13-39.
#'   \doi{10.1111/j.1937-5956.2007.tb00164.x} (section 4.1).
#' @seealso [erlcyc()] (the MOL rules use this load).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # the 2007 paper's figure 5: mean service 30 minutes, a half cycle a day
#' i <- erlinf(lbar = 10 / 3 * 60, ra = 0.5, mu = 2, cyc = 48)
#' c(lag = i$lag, damp = i$damp)
#' plot(i)
#' @export
erlinf <- function(lam = NULL, interp = "step", lbar = NULL,
                   ra = NULL, mu, cyc = 24,
                   ph = 0, n = 288) {
  r <- .sv("erlinf", list(lam = lam, interp = interp,
                          lbar = lbar, ra = ra, mu = mu,
                          cyc = cyc, ph = ph, n = n))
  r$curve <- as.data.frame(r$curve)
  class(r) <- "erlinf"
  r
}

#' @export
print.erlinf <- function(x, ...) {
  cat("erlinf: mean load ", format(x$mbar), ", peak ", format(x$mpk),
      " at ", format(x$tpk),
      if (x$kind == "sin") paste0(", lag ", format(x$lag), ", damping ",
                                  format(x$damp)), "\n", sep = "")
  invisible(x)
}

#' Reliability of the staffing rules over a grid of cyclic scenarios
#'
#' The experiment of Green, Kolesar and Soares (2001): every scenario of a
#' grid of relative amplitudes, planning periods, targets, sizes
#' \eqn{\rho}{rho} and service rates (the sinusoid of [erlcyc()] with
#' \eqn{\bar\lambda = \rho\mu}{lbar = rho mu}) staffed by each rule and
#' evaluated exactly; printed in the layouts of the paper's tables.
#'
#' @section Tables:
#' `print(x, what = "n110")` gives, for one rule, the number of intervals
#' above 110 per cent of the target (the paper's Tables 2, 6 and 7: rows
#' \eqn{R_A}{RA}, \eqn{PP}{PP}, \eqn{\tau}{tau}; columns \eqn{\rho}{rho},
#' then \eqn{\mu}{mu}); `what = "win"` the codes of the winning rule (Table
#' 9, see [erlcyc()]); `what = "meas"` the four measures of the paper's
#' Table 5 (24-hour average, largest at the record points, largest
#' interval mean, intervals above 110 per cent; rows \eqn{\mu}{mu}, columns
#' \eqn{\rho}{rho}) for the first \eqn{R_A}{RA}, \eqn{PP}{PP} and
#' \eqn{\tau}{tau}. `summary()` gives the counts of unreliable scenarios
#' (`n110 > 0`) by each parameter (Table 3: `main`, with the total and the
#' per cent) and by pairs (Table 4: `two`). Table 1 is the grid itself.
#'
#' @section Cost:
#' One [erlcyc()] evaluation per scenario and rule; the paper's 1,296
#' scenarios times six rules take hours, the work growing with
#' \eqn{\rho}{rho} (states) times \eqn{\rho\mu}{rho mu} (steps). The call
#' refuses more than \eqn{10^5}{1e5} scenario-rules and can be
#' interrupted.
#'
#' @inheritParams erlcyc
#' @param mu,rho The service rates and the sizes \eqn{\rho =
#'   \bar\lambda/\mu}{rho = lbar / mu}: numbers above 0.
#' @param ra,plen,tgt The relative amplitudes (in (0, 1\]), planning
#'   periods and targets (in (0, 1)) of the grid.
#'   Defaults `ra = 1`, `plen = 1`, `tgt = 0.2`.
#' @return A list of class `erlrel`: `tab` (a row per scenario and rule:
#'   `ra`, `plen`, `tgt`, `rho`, `mu`, `rule`, `n110`, `nab`, `avg`,
#'   `wavg`, `pmax`, `pimax`, `shrs`), `win` (a row per scenario, `win`
#'   the code or -1 without the six rules), `main` (`rule`, `par`, `val`,
#'   `n`, `nun`), `two` (`rule`, `p1`, `v1`, `p2`, `v2`, `n`, `nun`),
#'   `cyc`.
#' @references
#'   Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#'   approach for staffing service systems that have cyclic demands.
#'   *Operations Research*, 49(4), 549-564.
#'   \doi{10.1287/opre.49.4.549.11228} (tables 1 to 7 and 9).
#' @seealso [erlcyc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' r <- erlrel(mu = c(2, 4), rho = 2, ra = c(0.5, 1), plen = 2,
#'             tgt = 0.2, rules = "savg")
#' print(r, what = "n110")
#' summary(r)$main
#' @export
erlrel <- function(mu, rho, ra = 1, plen = 1, tgt = 0.2, rules = NULL,
                   lag = "emw", mx = "grid", cyc = 24, nrec = 288,
                   nint = 48) {
  r <- .sv("erlrel", list(mu = mu, rho = rho, ra = ra, plen = plen,
                          tgt = tgt, rules = rules, lag = lag, mx = mx,
                          cyc = cyc, nrec = nrec, nint = nint))
  for (k in c("tab", "win", "main", "two")) {
    r[[k]] <- as.data.frame(r[[k]], stringsAsFactors = FALSE)
  }
  class(r) <- "erlrel"
  r
}

#' @param x A result of [erlrel()].
#' @param what `"n110"` (the default), `"win"` or `"meas"`.
#' @param rule The rule shown by `"n110"` and `"meas"`: `NULL` (the first)
#'   or its name.
#' @inheritParams adlas
#' @rdname erlrel
#' @export
print.erlrel <- function(x, what = c("n110", "win", "meas"), rule = NULL,
                         ...) {
  what <- .ckmarg("what", "print")
  rl <- if (is.null(rule)) x$tab$rule[1L] else rule
  if (!rl %in% x$tab$rule) stop("print: `rule` is not in the result.",
                                call. = FALSE)
  d <- x$tab[x$tab$rule == rl, , drop = FALSE]
  if (what == "n110") {
    cat("Intervals above 110% of target,", rl, "\n")
    print(.erlrly(d, d$n110))
  } else if (what == "win") {
    if (all(x$win$win < 0)) {
      stop("print: `what = \"win\"` needs the six rules savg to lmix.",
           call. = FALSE)
    }
    cat("Winning rule: 0 none, 4 SIPP Avg, 5 SIPP Max, 6 SIPP Mix,",
        "7 Lag Avg, 8 Lag Max, 9 Lag Mix\n")
    print(.erlrly(x$win, x$win$win))
  } else {
    d <- d[d$ra == d$ra[1L] & d$plen == d$plen[1L] & d$tgt == d$tgt[1L], ]
    lab <- c("Avg pD (arrivals)", "Max pD (record points)",
             "Max pD (interval means)", "Intervals above 110% of target")
    ur <- sort(unique(d$rho))
    um <- sort(unique(d$mu))
    m <- matrix("", 4L * length(um), length(ur),
                dimnames = list(paste("Mu", rep(um, each = 4L), rep(lab,
                  length(um))), paste("Rho", ur)))
    for (i in seq_len(nrow(d))) {
      r <- (match(d$mu[i], um) - 1L) * 4L + 1:4
      m[r, match(d$rho[i], ur)] <- c(sprintf("%.2f", c(d$wavg[i],
        d$pmax[i], d$pimax[i])), d$n110[i])
    }
    cat(sprintf("%s, RA %s, PP %s, target %s\n", rl, d$ra[1L], d$plen[1L],
                d$tgt[1L]))
    print(noquote(m))
  }
  invisible(x)
}

#' @param object A result of [erlrel()].
#' @rdname erlrel
#' @export
summary.erlrel <- function(object, ...) {
  m <- object$main
  m$pct <- 100 * m$nun / m$n
  list(main = m, two = object$two)
}

#' Iterative staffing for a time-varying queue, evaluated exactly
#'
#' The iterative staffing algorithm (ISA) of Feldman, Mandelbaum, Massey
#' and Whitt (2008) as Green, Kolesar and Whitt (2007, section 4.4) state
#' it, for the \eqn{M_t/M/s_t+M}{Mt/M/st+M} queue (without `pat`,
#' \eqn{M_t/M/s_t}{Mt/M/st}), with the exact distribution of the number in
#' system from the Kolmogorov equations of [erlcyc()] in place of the
#' simulation the algorithm was proposed with (the papers allow any
#' evaluation of the distribution; for this Markov model the exact one
#' removes the estimation error).
#'
#' @section Algorithm:
#' The cycle is cut into the `nrec` cells of the record points
#' \eqn{t_j}{t_j}; the staffing is constant on each. Start: \eqn{s_0 =
#' N}{s_0 = N}, the truncation level (\eqn{N = \lceil a^* + 10\sqrt{a^* +
#' 1} + 20\rceil}{N = ceiling(a* + 10 sqrt(a* + 1) + 20)}, \eqn{a^* =
#' \max\lambda/\mu}{a* = max lam / mu}): no one waits, the
#' infinite-server system of iteration 0. Given \eqn{s_n}{s_n}, the
#' periodic regime of the queue gives the law of \eqn{Q_n(t_j)}{Q_n(t_j)},
#' and (2007, equation 4.15)
#' \deqn{s_{n+1}(t_j) = \min\{s \ge 1 : P(Q_n(t_j) \ge s) \le
#'   \alpha\}.}{s_{n+1}(t_j) = min { s >= 1 : P(Q_n(t_j) >= s) <= alpha }.}
#' Stop when \eqn{\max_j |s_{n+1}(t_j) - s_n(t_j)| \le}{max |s_{n+1} -
#' s_n| <=} `tol` (0: no change, the default; the 2007 text suggests "at
#' most a single agent") or after `maxit` iterations (`conv` `FALSE`).
#' The result's `pd` is \eqn{P(Q(t_j) \ge s(t_j))}{P(Q(t_j) >= s(t_j))}
#' under the final staffing: the check the papers call self-validating.
#' `per$cp` gives the largest \eqn{s(t_j)}{s(t_j)} in each planning period
#' `plen` (a convenience: ISA ignores staffing intervals). Measures `avg`,
#' `pmax`, `pimax`, `n110` and `shrs` as [erlcyc()].
#'
#' @section Assumptions and limits:
#' Those of [erlcyc()]. Feldman et al. prove convergence for the
#' \eqn{M_t/M/s_t+M}{Mt/M/st+M} model; without abandonment the iteration
#' may stop at `maxit`. Feldman et al. simulate a day from a given start;
#' here the periodic regime of an endless cycle is used, as Green,
#' Kolesar and Soares (2001) do. Non-exponential service or patience:
#' `eval = "sim"` (section Simulation).
#'
#' @inheritParams erlcyc
#' @param tgt The target \eqn{\alpha}{alpha}: one number in (0, 1).
#'   Default `0.2`.
#' @param plen The planning period of `per`: one number dividing `cyc`.
#'   Default `1`.
#' @param maxit The most iterations: one whole number from 1. Default `50`.
#' @param tol The largest change that stops: one whole number from 0
#'   (`NULL`: 0 with `eval = "exact"`, 1 with `eval = "sim"`).
#' @param eval `"exact"` (the default) or `"sim"`: the law of
#'   \eqn{Q_n(t_j)}{Q_n(t_j)} from the Kolmogorov equations or estimated
#'   by the simulation of [qdes()] (see Simulation).
#' @param svc,patd,rel,room,tau,nrep,ncyc,nwarm,level,seed With
#'   `eval = "sim"`: the simulation settings of [qdes()]; ignored with
#'   `eval = "exact"`.
#'   Defaults `rel = "exh"`, `tau = 0`, `nrep = 20`, `ncyc = 3`, `nwarm = 1`,
#'   `level = 0.95`, `seed = 42`; `svc` and `patd` `NULL` (exponential),
#'   `room` `NULL` (unlimited).
#' @section Simulation:
#' With `eval = "sim"` the algorithm runs as Feldman et al. propose it:
#' given \eqn{s_n}{s_n} (on the `nrec` cells), `nrep` replications of
#' `ncyc` cycles (the first `nwarm` discarded) of the
#' \eqn{M_t/GI/s_t+GI}{Mt/GI/st+GI} queue of [qdes()] with the service law
#' `svc` and the patience law `patd` give the empirical law of
#' \eqn{Q_n(t_j)}{Q_n(t_j)} over the replications and measured cycles, and
#' \eqn{s_{n+1}(t_j)}{s_{n+1}(t_j)} is the least \eqn{s \ge 1}{s >= 1}
#' with estimated \eqn{P(Q_n(t_j) \ge s) \le \alpha}{P(Q_n(t_j) >= s) <=
#' alpha}. Each iteration replays the same `seed` (common random numbers,
#' so a change of staffing and not new noise moves the estimate). The
#' stopping rule is the one of Green, Kolesar and Whitt (2007, section
#' 4.4): a change of at most one server (`tol = 1`, the default with
#' `eval = "sim"`). The final staffing is simulated once more: `curve$pd`
#' (with `pdlo`, `pdhi`) estimates \eqn{P(Q(t_j) \ge s(t_j))}{P(Q(t_j) >=
#' s(t_j))}, `avg` its mean over the record points with the t interval
#' `avglo`, `avghi` over the replications; with exponential laws `avgx`
#' and `curve$px` are the exact values of the Markov chain under that
#' staffing (`NaN` otherwise). `simper`, `simtot` and `simcfg` are the
#' tables and settings of [qdes()]; `lq` is not given (`en`, the mean
#' number in system, is). In the exponential case the exact and the
#' simulated algorithm agree within the simulation interval: the tests
#' check it.
#' @return A list of class `erlisa`: `curve` (`t`, `lam`, `s`, `pd`, `lq`),
#'   `per` (`t0`, `cp`), `it`, `conv`, `shrs`, `avg`, `pmax`, `pimax`,
#'   `n110`, `tgt`, `mu`, `th`, `cyc`, `plen`, `ptop`.
#' @references
#'   Feldman, Z., Mandelbaum, A., Massey, W. A. and Whitt, W. (2008).
#'   Staffing of time-varying queues to achieve time-stable performance.
#'   *Management Science*, 54(2), 324-338. \doi{10.1287/mnsc.1070.0821}
#'
#'   Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
#'   time-varying demand when setting staffing requirements for a service
#'   system. *Production and Operations Management*, 16(1), 13-39.
#'   \doi{10.1111/j.1937-5956.2007.tb00164.x} (section 4.4).
#' @seealso [erlcyc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 0.5,
#'             nrec = 96, nint = 48)
#' c(it = s$it, staffhours = s$shrs, worst = s$pmax)
#' plot(s)
#' @export
erlisa <- function(lam = NULL, interp = "step", lbar = NULL,
                   ra = NULL, mu, tgt = 0.2,
                   plen = 1, pat = NULL, cyc = 24, ph = 0, nrec = 288,
                   nint = 48, maxit = 50, tol = NULL,
                   eval = "exact", svc = NULL, patd = NULL, rel = "exh",
                   room = NULL, tau = 0, nrep = 20, ncyc = 3, nwarm = 1,
                   level = 0.95, seed = 42) {
  r <- .sv("erlisa", list(lam = lam, interp = interp,
                          lbar = lbar, ra = ra, mu = mu,
                          tgt = tgt, plen = plen, pat = pat, cyc = cyc,
                          ph = ph, nrec = nrec, nint = nint, maxit = maxit,
                          tol = tol,
                          eval = eval, svc = svc, patd = patd, rel = rel,
                          room = room, tau = tau, nrep = nrep, ncyc = ncyc,
                          nwarm = nwarm, level = level, seed = seed))
  r$curve <- as.data.frame(r$curve)
  r$per <- as.data.frame(r$per)
  for (k in intersect(c("simper", "simtot"), names(r))) {
    r[[k]] <- as.data.frame(r[[k]])
  }
  class(r) <- "erlisa"
  r
}

#' @export
print.erlisa <- function(x, ...) {
  cat("erlisa: ", x$it, " iterations", if (!x$conv) " (no convergence)",
      "; ", format(x$shrs), " staff-hours; P(delay) mean ",
      sprintf("%.3f", x$avg), ", largest ", sprintf("%.3f", x$pmax),
      "; target ", format(x$tgt), "\n", sep = "")
  invisible(x)
}

#' A value of the grid laid out as the paper's tables: rows RA, PP,
#' target; columns rho then mu.
#' @noRd
.erlrly <- function(d, v) {
  rk <- paste(d$ra, d$plen, d$tgt)
  ck <- paste(d$rho, d$mu)
  ur <- unique(rk)
  uc <- unique(ck[order(d$rho, d$mu)])
  m <- matrix("", length(ur), length(uc))
  m[cbind(match(rk, ur), match(ck, uc))] <- as.character(v)
  s <- strsplit(uc, " ", fixed = TRUE)
  dimnames(m) <- list(
    paste0("RA ", d$ra, ", PP ", d$plen, ", T ", d$tgt)[match(ur, rk)],
    vapply(s, function(z) paste0("rho ", z[1L], " mu ", z[2L]), ""))
  noquote(m)
}
