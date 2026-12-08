#' Stock and flow of a population held over time
#'
#' Person-days divided by the length of a period give the average daily
#' population (a stock: how many are held at once); divided by the people
#' admitted or released, the average length of stay (how long each
#' stays). With \eqn{P} the people of a period, \eqn{D} its person-days,
#' \eqn{t} its length in days, \eqn{A} the average daily population and
#' \eqn{L} the average length of stay, the two share a numerator:
#' \deqn{D = A\, t = P\, L,}{D = A t = P L,}
#' Little's law in the words of corrections planning (Little 1961; Lakner
#' 1976). Any two of \eqn{P}, \eqn{D}, \eqn{A} and \eqn{L} give the rest,
#' except \eqn{D} with \eqn{A}, which carry the same information. The
#' identity holds for a population in a steady state; over a short period
#' with stays that start before it or run past it, `alos` is the
#' person-days per person of the period, not the mean of completed stays.
#'
#' The percent changes are \eqn{100 (v_i / v_b - 1)}{100 (v_i / v_b - 1)}
#' with \eqn{b} the first period (`base = "first"`) or the one before
#' (`"previous"`). When the length of stay moves, the stock and the flow
#' can move in opposite directions. Since \eqn{D_i / D_b = (P_i / P_b)(L_i
#' / L_b)}{D_i / D_b = (P_i / P_b) (L_i / L_b)}, the share of the change in
#' days (on the log scale) that the change in people accounts for is
#' \deqn{\mathrm{pshare} = \frac{\log(P_i / P_b)}{\log(D_i / D_b)},}{pshare
#'   = log(P_i / P_b) / log(D_i / D_b),}
#' the rest coming from the length of stay (`NA` when days did not
#' change). With `expo`, the rates are \eqn{\mathrm{per} \cdot P / E}{per
#' P / E} (`flowrate`) and \eqn{\mathrm{per} \cdot A / E}{per A / E}
#' (`stkrate`), \eqn{E} the population at risk. See `proof("stkflw")`.
#'
#' Given the releases \eqn{R} of each period and a number of days \eqn{e}
#' by which every release is brought forward, `cut` is the stock that
#' removes in a steady state, \eqn{R e / t}{R e / t} (releasing everyone
#' six months early removes six months of releases at once), and `cutpct`
#' that share of the average daily population, \eqn{100\, R e / (t
#' A)}{100 R e / (t A)}.
#'
#' \strong{Notation.} Periods \eqn{i = 1, \dots, I}{i = 1, ..., I} with
#' \eqn{P_i}, \eqn{D_i}, \eqn{A_i}, \eqn{L_i}, \eqn{t_i} as above; \eqn{b}
#' the base period of a change; \eqn{E_i} the population at risk;
#' \eqn{R_i} the releases and \eqn{e} the days brought forward.
#'
#' \strong{Algorithm.} Closed form: from the two quantities given the
#' others follow by \eqn{D = A t = P L}{D = A t = P L}, then the changes,
#' shares and rates.
#'
#' \strong{Assumptions.} Little's law in the form \eqn{A = (P / t) L}{A =
#' (P / t) L} needs a steady state over the period (admissions and
#' releases balanced, stays short against the period); `cut` assumes the
#' early release changes no other flow. No sampling error is attached:
#' the quantities are counts of a whole population.
#'
#' Errors: not exactly two of `people`, `days`, `adp` and `alos`, or
#' `days` with `adp`; values outside the ranges below; `t`, `expo` or
#' `prd` of the wrong length; `rel` without `early` or the reverse.
#'
#' @param people,days,adp,alos Two of: the people admitted or released in
#'   each period (positive), the person-days (from 0), the average daily
#'   population (from 0; or a list with the periodic headcounts of each
#'   period, whose means are taken), and the average length of stay
#'   (positive). A `clpre` list from [clprep()] is taken too (as `people`):
#'   its elements fill the arguments by name.
#' @param t The length of each period in days: one positive number or one
#'   per period (default 365).
#' @param prd `NULL` (1, 2, ...) or the label of each period.
#' @param from,to `NULL` (the default: `t` as given), or the first and
#'   last day of each period (dates
#'   (dates or date strings); then `t` is the days from one to the other,
#'   counting both.
#' @param expo `NULL` (the default: no rates), or the population at risk:
#'   one positive number or one per period, for rates per `per`.
#' @inheritParams crsev
#' @param base Changes against the `"first"` period or the `"previous"`
#'   one (default `"first"`).
#' @param rel,early `NULL` (the default: no `cut`), or the releases of
#'   each period and the days by which every release is brought forward.
#' @return An object of class `stkflw`, a list: `flow`, a data frame with
#'   one row per period (`period`, `t`, `people`, `days`, `adp`, `alos`,
#'   their percent changes `peochg`, `aloschg`, `dayschg`, `adpchg`,
#'   `pshare`, with `expo` `flowrate`, `stkrate`, `frchg`, `srchg`, and
#'   with `rel` `cut`, `cutpct`); `mean`, the means over the periods of
#'   `people`, `days`, `adp` and `alos`; `base` and `per`.
#' @references
#'   Lakner, E. (1976). *A Manual of Statistical Sampling Methods for
#'   Corrections Planners*. University of Illinois at Urbana-Champaign.
#'
#'   Little, J. D. C. (1961). A proof for the queuing formula: L = lambda
#'   W. *Operations Research*, 9(3), 383-387. \doi{10.1287/opre.9.3.383}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' stkflw(people = c(5200, 4800, 4300), days = c(310000, 318000, 330000),
#'        prd = 2021:2023)
#' # admissions implied by a population and a length of stay
#' stkflw(adp = 900, alos = 61)$flow$people
#' @export
stkflw <- function(
  people = NULL,
  days = NULL,
  adp = NULL,
  alos = NULL,
  t = 365,
  prd = NULL,
  from = NULL,
  to = NULL,
  expo = NULL,
  per = 1e5,
  base = "first",
  rel = NULL,
  early = NULL
) {
  if (inherits(people, "clpre")) {
    return(.prep(stkflw, people, match.call(), parent.frame()))
  }
  if (!is.null(from) || !is.null(to)) {
    t <- .perdays(from, to)
  }
  r <- .Call(
    C_clab_r_stkflw,
    people,
    days,
    adp,
    alos,
    t,
    prd,
    expo,
    per,
    base,
    rel,
    early
  )
  structure(r, class = "stkflw")
}

#' Lengths of stay: their distribution and its fit
#'
#' The lengths of stay of a set of placements (or of people): the mean
#' with its t interval, the median and quartiles, the longest; the share
#' of stays in each band and at or below each threshold (15 days, the
#' Mandela Rules' limit, say), with the share of each band carrying a flag
#' (no review on record); and the fit of lognormal, exponential and Pareto
#' laws by maximum likelihood, compared by AIC: a heavy tail (Pareto or
#' lognormal beating the exponential) separates a few long stays from many
#' short ones. A stay still open is a lower bound on its length; see
#' [losbnd()] for the mean it bounds.
#'
#' With stays \eqn{x_i} counted \eqn{w_i} times (1 without `w`) and
#' \eqn{N = \sum_i w_i}{N = sum w_i}, the mean is \eqn{\bar x = \sum_i w_i
#' x_i / N}{xbar = sum w_i x_i / N}, the standard deviation \eqn{s} is on
#' \eqn{N - 1}, and the interval is \eqn{\bar x \pm t_{1 - \alpha/2, N - 1}\,
#' s / \sqrt N}{xbar +/- t(1 - alpha/2, N - 1) s / sqrt(N)}, with \eqn{1 -
#' \alpha}{1 - alpha} the `level`; it is a rough guide when the stays are
#' skewed. The median and quartiles are the type-7 quantiles of
#' [stats::quantile()] of the stays repeated by their counts. A band is
#' \eqn{(lo, hi]}{(lo, hi]}; `atmost` is the share of stays
#' \eqn{x_i \le}{x_i <=} `thr`.
#'
#' The fits use the \eqn{m} stays above 0 (weighted). With \eqn{\hat\mu}{mu}
#' and \eqn{\hat\sigma^2}{sigma^2} the mean and variance (on \eqn{m}) of
#' \eqn{\log x}{log x}, \eqn{\hat\lambda = m / \sum x}{lambda = m / sum x}
#' and \eqn{x_{\min}}{xmin} the smallest positive stay,
#' \deqn{\begin{aligned} \ell_{LN} &= -\sum \log x - \frac{m}{2} \log(2 \pi
#'   \hat\sigma^2) - \frac{m}{2}, \\ \ell_{E} &= m \log\hat\lambda - \hat\lambda
#'   \sum x, \\ \ell_{P} &= m \log\hat\alpha + m \hat\alpha \log x_{\min} -
#'   (\hat\alpha + 1) \sum \log x, \end{aligned}}{l_LN = -sum log x - m/2 log(2
#'   pi
#'   sigma^2) - m/2, l_E = m log(lambda) - lambda sum x, l_P = m log(alpha)
#'   + m alpha log(xmin) - (alpha + 1) sum log x,}
#' with the Pareto exponent \eqn{\hat\alpha = m / \sum \log(x /
#' x_{\min})}{alpha = m / sum log(x / xmin)} (Clauset, Shalizi and Newman
#' 2009, with \eqn{x_{\min}}{xmin} fixed at the smallest stay rather than
#' chosen), and \eqn{\mathrm{AIC} = 2k - 2\ell}{AIC = 2 k - 2 l} with
#' \eqn{k} = 2, 1 and 2 parameters; `best` marks the least AIC. AIC ranks
#' the three laws; it does not test that any of them fits.
#'
#' \strong{Notation.} Stays \eqn{x_i}, \eqn{i = 1, \dots, n}{i = 1, ...,
#' n}, frequency weights \eqn{w_i}; the sums in the log-likelihoods are
#' weighted, \eqn{\sum \log x = \sum_i w_i \log x_i}{sum log x = sum_i w_i
#' log x_i}, over the stays above 0.
#'
#' \strong{Algorithm.} Every fit is closed form (the maximum likelihood
#' estimates above); there is no iteration.
#'
#' \strong{Assumptions.} The stays are independent draws from one law; the
#' t interval assumes an approximately normal mean (poor for heavy
#' tails); the Pareto fit takes \eqn{x_{\min}}{xmin} as known; open stays
#' are treated as complete, which biases every summary downwards.
#'
#' Errors: stays not finite numbers from 0; `w` not whole numbers from 0
#' or with a total of 0; `breaks` not increasing; `thr` below 0; `flag`
#' not one logical per stay; `level` outside 0 to 1.
#'
#' @param days The stays: numbers from 0 to 2^53.
#' @param w `NULL` (the default: each value one stay), or how many stays
#'   each value stands for: whole numbers from 0 with a positive total.
#' @param breaks `NULL` (the default: no bands), or band edges,
#'   increasing; a band is `(lo, hi]`.
#' @param thr `NULL` (the default: no thresholds), or thresholds: numbers
#'   from 0.
#' @param flag `NULL` (the default: no flag), or `TRUE`/`FALSE` for each stay.
#' @param level The level of the interval of the mean: one number between
#'   0 and 1 (default 0.95).
#' @return An object of class `lostay`, a list: `stay`, a named vector
#'   (`n`, `days`, `mean`, `sd`, `median`, `q1`, `q3`, `max`, `se`, `lo`,
#'   `hi`); `bands` (with `breaks`: `lo`, `hi`, `n`, `share` of all stays,
#'   with `flag` `flagged` the share of the band's stays); `thr` (`thr`,
#'   `atmost`, `above`); `fit` (`model`, `aic`, `best`; the fits use the
#'   stays above 0); and `par` (`meanlog`, `sdlog`, `alpha`).
#' @references Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009).
#'   Power-law distributions in empirical data. *SIAM Review*, 51(4),
#'   661-703. \doi{10.1137/070710111}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' s <- round(rlnorm(400, 2.3, 1.1)) + 1
#' r <- lostay(s, breaks = c(0, 5, 15, 31, 61, Inf), thr = 15)
#' r$bands
#' r$fit
#' @export
lostay <- function(
  days,
  w = NULL,
  breaks = NULL,
  thr = NULL,
  flag = NULL,
  level = 0.95
) {
  r <- .Call(C_clab_r_lostay, days, w, breaks, thr, flag, level)
  structure(r, class = "lostay")
}

#' Little's law on a court docket
#'
#' From the arrival and disposition times of cases (a disposition missing
#' or after the horizon: still pending), the time-average backlog equals
#' the filing rate times the mean time to disposition when every case has
#' been disposed (Little 1961).
#'
#' With \eqn{n} cases arriving at \eqn{a_i} in the window from 0 to the
#' horizon \eqn{h}, \eqn{d_i} the disposition, and \eqn{e_i = \min(d_i,
#' h)}{e_i = min(d_i, h)} (\eqn{h} for a pending case),
#' \deqn{\lambda = \frac{n}{h}, \qquad W = \frac{1}{n_d} \sum_{i\
#'   \mathrm{disposed}} (d_i - a_i), \qquad L = \frac{1}{h} \sum_i (e_i -
#'   a_i), \qquad \mathrm{resid} = L - \lambda W,}{rate = n / h, wait =
#'   sum_disposed (d_i - a_i) / n_d, backlog = sum_i (e_i - a_i) / h, resid
#'   = backlog - rate wait,}
#' with \eqn{n_d} the disposed cases; `occup` is \eqn{\sum_i (e_i -
#' a_i)}{sum (e_i - a_i)}, the case-time. `resid` is 0 up to rounding when
#' no case is pending and `NA` otherwise. The backlog counts each pending
#' case to the horizon; the mean time is over the disposed cases, which
#' understates the truth when cases are pending (see [losbnd()]). Given a
#' target backlog \eqn{L^*}{L*}, `need` is \eqn{L^* / \lambda}{L* / rate},
#' the mean time to disposition that holds it at the present filing rate.
#' See `proof("bklog")`.
#'
#' \strong{Notation.} Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} with
#' \eqn{a_i}, \eqn{d_i}, \eqn{e_i} and the horizon \eqn{h} as above;
#' \eqn{L} the time-average backlog \eqn{h^{-1} \sum_i (e_i - a_i)}{sum
#' (e_i - a_i) / h}.
#'
#' \strong{Algorithm.} Closed form, one pass over the cases.
#'
#' \strong{Assumptions.} \eqn{L = \lambda W}{L = lambda W} is an identity
#' over a window that starts and ends empty; with cases pending at the
#' horizon (or pending before 0, which the data cannot show) it holds
#' only approximately, and `resid` is then not reported.
#'
#' Errors: an arrival below 0 or after the horizon; a disposition before
#' its arrival or infinite; `horizon` not positive; `target` below 0.
#'
#' @param arrive The arrival time of each case: numbers from 0.
#' @param dispose The disposition time of each case: numbers, `NA` for one
#'   pending.
#' @param horizon `NULL` (the latest arrival or disposition) or the end of
#'   the window: one positive number.
#' @param target `NULL` (the default: no `need`), or a target backlog: one
#'   number from 0.
#' @return An object of class `bklog`, a list: `est`, a named vector
#'   (`cases`, `pending`, `rate` the filing rate, `wait` the mean time to
#'   disposition, `backlog`, `occup` the case-time, `resid`); `horizon`;
#'   and `need` (with `target`).
#' @references Little, J. D. C. (1961). A proof for the queuing formula: L
#'   = lambda W. *Operations Research*, 9(3), 383-387.
#'   \doi{10.1287/opre.9.3.383}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' bklog(arrive = c(0, 2, 3, 7, 9), dispose = c(5, 4, 12, NA, 15),
#'       horizon = 20, target = 2)
#' @export
bklog <- function(arrive, dispose, horizon = NULL, target = NULL) {
  structure(
    .Call(C_clab_r_bklog, arrive, dispose, horizon, target),
    class = "bklog"
  )
}

#' Case flow through a court
#'
#' Cases received and disposed by period: the clearance rate (disposed
#' over received, above 1 when the caseload shrinks) with its exact
#' interval, the net, the clearance over a rolling window, and with the
#' pending caseload its change and the periods it would take to clear at
#' the recent pace. With the length of each period (`span`) the filing
#' rate gives, by Little's law, the mean time to disposition the pending
#' caseload implies, to set beside a published mean (`mtime`): their
#' `ratio` far from 1 means the published mean leaves out the long-pending
#' cases. Published duration bands (`shares` of cases in bands starting
#' at `floors`) bound the mean from below.
#'
#' With \eqn{r_t}, \eqn{d_t} and \eqn{p_t} the cases received, disposed
#' and pending in period \eqn{t}, \eqn{w} the window and \eqn{s_t} the days
#' of the period:
#' \deqn{\mathrm{clear}_t = \frac{d_t}{r_t}, \quad \mathrm{net}_t = r_t -
#'   d_t, \quad \mathrm{rclear}_t = \frac{\sum_{u = t - w + 1}^{t}
#'   d_u}{\sum_{u = t - w + 1}^{t} r_u}, \quad \mathrm{toclear}_t =
#'   \frac{p_t}{\bar d_t},}{clear = d / r, net = r - d, rclear = sum of d
#'   over the window / sum of r over it, toclear = p / dbar,}
#' with \eqn{\bar d_t}{dbar} the mean disposals over the window ending at
#' \eqn{t} (shorter at the start; `rclear` is `NA` until the window is
#' full). The interval of a clearance rate treats \eqn{d} and \eqn{r} as
#' Poisson counts: with \eqn{(\pi_L, \pi_U)}{(pL, pU)} the Clopper-Pearson
#' interval of \eqn{d} successes in \eqn{d + r} trials, it is
#' \eqn{(\pi_L / (1 - \pi_L), \pi_U / (1 - \pi_U))}{(pL / (1 - pL), pU / (1
#' - pU))}. Without `pend`, `cumnet` is the running sum of `net`. With
#' `span`, the filing rate is \eqn{f_t = r_t / s_t}{frate = r / s}, the
#' implied mean time \eqn{p_t / f_t}{impl = p / frate}, and with `mtime`
#' \eqn{m_t}, `ratio` is \eqn{(p_t / f_t) / m_t}{impl / m} and `ltlbk` the
#' backlog the published mean implies, \eqn{f_t m_t}{frate m}. With
#' `shares`, `floorbd` is \eqn{\sum_j \mathrm{share}_j\, \mathrm{floor}_j /
#' \sum_j \mathrm{share}_j}{sum share_j floor_j / sum share_j}, the mean if
#' every case took the least time of its band.
#'
#' With `mix`, the counts of each outcome (conviction, withdrawal,
#' acquittal) by period: each period's shares with Goodman's simultaneous
#' intervals, the chi-square test that the mix is the same in every
#' period with Cramer's V, and the Cochran-Armitage trend in each share
#' over the periods (as [stats::prop.trend.test()]) with Holm's
#' adjustment. With \eqn{n_{tj}}{n_tj} the count of outcome \eqn{j} of
#' \eqn{k} in period \eqn{t}, \eqn{N_t} the period's total and \eqn{A} the
#' upper \eqn{\alpha / k}{alpha / k} quantile of \eqn{\chi^2_1}{chi^2(1)},
#' Goodman's (1965) interval is
#' \deqn{\frac{A + 2 n_{tj} \pm \sqrt{A\{A + 4 n_{tj} (N_t - n_{tj}) /
#'   N_t\}}}{2 (N_t + A)}.}{(A + 2 n_tj +/- sqrt(A (A + 4 n_tj (N_t - n_tj)
#'   / N_t))) / (2 (N_t + A)).}
#' The homogeneity test is Pearson's \eqn{X^2} on the periods by the
#' outcomes that occur (\eqn{k'} of them), on \eqn{(T - 1)(k' - 1)}{(T -
#' 1)(k' - 1)} degrees of freedom, and \eqn{V = \sqrt{X^2 / (N \min(T - 1, k'
#' - 1))}}{V = sqrt(X^2 / (N min(T - 1, k' - 1)))}. The trend statistic of
#' outcome \eqn{j}, with scores \eqn{c_t} and \eqn{\hat p}{p} its overall
#' share, is
#' \deqn{Z^2 = \frac{\{\sum_t n_{tj} c_t - \hat p \sum_t N_t c_t\}^2}{\hat
#'   p (1 - \hat p) \{\sum_t N_t c_t^2 - N \bar c^2\}}}{Z^2 = (sum n_tj c_t
#'   - p sum N_t c_t)^2 / (p (1 - p) (sum N_t c_t^2 - N cbar^2))}
#' on 1 degree of freedom (\eqn{\bar c}{cbar} weighted by \eqn{N_t}; `NA`
#' with fewer than three periods), and `change` is the last share less the
#' first. The tests treat the cases as independent; a significant trend is
#' a change in the mix, not its cause.
#'
#' \strong{Notation.} Periods \eqn{t = 1, \dots, T}{t = 1, ..., T}; the
#' other symbols as above.
#'
#' \strong{Algorithm.} Closed form; the Clopper-Pearson ends are beta
#' quantiles, \eqn{\pi_L = B^{-1}(\alpha/2; d, r + 1)}{pL = qbeta(alpha /
#' 2, d, r + 1)} and \eqn{\pi_U = B^{-1}(1 - \alpha/2; d + 1, r)}{pU =
#' qbeta(1 - alpha / 2, d + 1, r)}; the trend p-values are adjusted by
#' Holm's step-down rule over the outcomes.
#'
#' \strong{Assumptions.} The clearance interval treats \eqn{d} and \eqn{r}
#' as independent Poisson counts, so it is conditional on \eqn{d + r}
#' (exact for the ratio of the two means); the implied mean time is
#' Little's law and needs a steady state; the mix tests treat cases as
#' independent.
#'
#' Errors: neither `recv` with `disp` nor `mix`; counts below 0 or above
#' 2^53; `span` without `pend`, `mtime` without `span`; `span`, `shares`
#' or `prd` of the wrong length; `floors` not increasing; a row of
#' `shares` not summing to 1 (within 0.01); `mix` not a numeric matrix, or
#' with a period of no case.
#'
#' @param recv,disp `NULL` (the default: no `flow`, `mix` alone), or the
#'   cases received and disposed in each period: numbers from 0 to 2^53.
#' @param pend `NULL` (the default: `cumnet` in its place), or the cases
#'   pending at the end of each period (at most 2^53).
#' @inheritParams stkflw
#' @param win The rolling window in periods: a whole number from 1 (default 12).
#' @param level The level of the intervals: one number between 0 and 1
#'   (default 0.95).
#' @param span `NULL` (the default: no filing rate), or the days in each
#'   period (one number or one per period); needs `pend`.
#' @param mtime `NULL` (the default: no `ratio`), or the published mean
#'   days to disposition of each period; needs `span`.
#' @param shares,floors `NULL` (the default: no `floorbd`), or the share of
#'   cases in each duration band (a matrix, one row per period) and each
#'   band's lower edge.
#' @param mix `NULL` (the default: no `mix`), or the outcome counts: a
#'   numeric matrix of periods by outcomes (named by its dimnames).
#' @param scores `NULL` (1, 2, ...) or the period scores of the trend test.
#' @return An object of class `dktflw`, a list: `flow` (with `recv`:
#'   `period`, `recv`, `disp`, `clear`, `lo`, `hi`, `net`, `rclear`,
#'   `rlo`, `rhi`, then `pend`, `pchg`, `toclear`, or `cumnet`, and with
#'   `span` `frate`, `impl`, with `mtime` `ratio`, `ltlbk`, with `shares`
#'   `floorbd`); `mix` (a list of `shares`, `homog` and `trend`); and
#'   `level`.
#' @references Goodman, L. A. (1965). On simultaneous confidence intervals
#'   for multinomial proportions. *Technometrics*, 7(2), 247-254.
#'   \doi{10.1080/00401706.1965.10490252}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' dktflw(recv = c(120, 130, 125, 140), disp = c(110, 135, 120, 150),
#'        pend = c(400, 395, 400, 390), win = 2, span = 91)
#' m <- matrix(c(50, 55, 60, 30, 28, 25, 20, 17, 15), 3,
#'             dimnames = list(2021:2023, c("guilty", "withdrawn", "other")))
#' dktflw(mix = m)$mix$trend
#' @export
dktflw <- function(
  recv = NULL,
  disp = NULL,
  pend = NULL,
  prd = NULL,
  win = 12,
  level = 0.95,
  span = NULL,
  mtime = NULL,
  shares = NULL,
  floors = NULL,
  mix = NULL,
  scores = NULL
) {
  r <- .Call(
    C_clab_r_dktflw,
    recv,
    disp,
    pend,
    prd,
    win,
    level,
    span,
    mtime,
    shares,
    floors,
    mix,
    scores
  )
  structure(r, class = "dktflw")
}

#' Actuarial life table of grouped times
#'
#' How long cases take, from the counts of cases ending (and censored) in
#' each band of time: the conditional probability of ending in each band
#' with the censored counted as half a case at risk, the survival (the
#' share still open at the end of each band) with Greenwood's standard
#' error and a plain, log or log-log interval, the hazard, and the median,
#' linear within its band.
#'
#' With \eqn{n_j} the cases entering band \eqn{j}, from \eqn{l_j} to
#' \eqn{u_j}, of width \eqn{h_j}, \eqn{d_j} ending and \eqn{c_j} censored
#' in it
#' (Cutler and Ederer 1958):
#' \deqn{\begin{aligned} n'_j &= n_j - \frac{c_j}{2}, \\ q_j &=
#'   \frac{d_j}{n'_j}, \\ S_j &= \prod_{i \le j} (1 - q_i), \\ \widehat{V}(S_j)
#'   &= S_j^2 \sum_{i \le j} \frac{d_i}{n'_i (n'_i - d_i)}, \\ \lambda_j &=
#'   \frac{d_j}{h_j (n'_j - d_j / 2)}, \end{aligned}}{n'_j = n_j - c_j / 2, q_j
#'   =
#'   d_j /
#'   n'_j, S_j = prod_(i <= j) (1 - q_i), V(S_j) = S_j^2 sum_(i <= j) d_i /
#'   (n'_i (n'_i - d_i)), hazard_j = d_j / (h_j (n'_j - d_j / 2)),}
#' with \eqn{q_j} capped at 1 and the hazard `NA` in an open last band.
#' With \eqn{g_j = \sqrt{\widehat V(S_j)} / S_j}{g_j = se_j / S_j} and
#' \eqn{z} the normal quantile of the `level`, the intervals are
#' \eqn{S_j \pm z\, \mathrm{se}_j}{S_j +/- z se_j} (`"plain"`, clipped to
#' 0 and 1), \eqn{S_j e^{\pm z g_j}}{S_j exp(+/- z g_j)} (`"log"`, capped
#' at 1) and \eqn{S_j^{\exp(\pm z g_j / \log S_j)}}{S_j^exp(+/- z g_j /
#' log S_j)} (`"log-log"`, inside 0 and 1); `NA` when \eqn{S_j} is 0 or 1.
#' The median is \eqn{l_j + h_j (S_{j-1} - 1/2) / (S_{j-1} - S_j)}{l_j +
#' h_j (S_(j-1) - 1/2) / (S_(j-1) - S_j)} in the first band where
#' \eqn{S_j \le 1/2}{S_j <= 1/2}. The half-case rule assumes the censored
#' leave evenly over their band.
#'
#' From published conditional probabilities: `q` in place of `events`
#' gives the \eqn{q_j} directly (a table that reports the share of the
#' cases entering each band that end in it, not the counts). Then
#' \eqn{S_j = \prod_{i \le j} (1 - q_i)}{S_j = prod_(i <= j) (1 - q_i)},
#' the hazard is \eqn{q_j / (h_j (1 - q_j / 2))}, the value of the formula
#' above, and the median is as above; with no counts there is no standard
#' error, so `entering`, `atrisk`, `events`, `cens`, `se`, `lo` and `hi`
#' are `NA`. `level` and `ci` are still checked.
#'
#' Band labels become edges in one of two ways, tried in this order. With
#' shared ends (`"0 to 3"`, `"3 to 6"`, `"Over 6"`), each band starts where
#' the last ends: the band is \eqn{[l_j, u_j)}, an open bottom band
#' (`"under 1"`, `"<1"`) starts at 0 and an open top band ends at
#' \eqn{\infty}{Inf}. As whole units (`"1 day"`, `"2-7 days"`, `"8+
#' days"`), the ends are whole numbers and each band starts one after the
#' last ends: band \eqn{[a_j, b_j]} of whole numbers stands for
#' \eqn{[a_j, b_j + 1)}, the completed-units convention of life tables (a
#' stay recorded as 1 day lies in \eqn{[1, 2)}); here `"under 1 year"`
#' and `"<1"` are \eqn{[0, 1)}, `"over 5"` starts at 6 and `"6+"` at 6.
#' So `c("1 day", "2-7 days", "8+ days")` gives the edges 1, 2, 8 and
#' \eqn{\infty}{Inf}. Labels that join in neither way (`"0-3"`, `"3-6"`,
#' `"7-9"`), or with a band open in the middle, are refused, naming the
#' bands: give the edges as numbers then (`c(0, 1, 2, 5, Inf)` for the
#' other convention, a stay of 1 day in \eqn{(0, 1]}). The edges used are
#' the `lower` and `upper` columns of `tab`.
#'
#' \strong{Notation.} Bands \eqn{j = 1, \dots, J}{j = 1, ..., J} as above;
#' \eqn{n_1} all cases, \eqn{n_{j+1} = n_j - d_j - c_j}{n_(j+1) = n_j -
#' d_j - c_j}.
#'
#' \strong{Algorithm.} One pass down the bands, closed form; the
#' variance is Greenwood's formula with the effective numbers at risk.
#'
#' \strong{Assumptions.} Cases independent, censoring unrelated to the
#' time to ending, censored cases leaving evenly over their band, and the
#' hazard constant within a band (for the median's linear
#' interpolation). The intervals are pointwise and asymptotic.
#'
#' Errors: bands not contiguous, not increasing, open other than the last,
#' or with no case; band labels that cannot be read or that join in
#' neither way above; neither or both of `events` and `q`; `events` or
#' `cens` below 0 or of the wrong length; `q` not probabilities from 0 to
#' 1, one per band; `cens` other than 0 with `q`; `level` outside 0 to 1;
#' an unknown `ci`.
#'
#' @param breaks The band edges, increasing (the last may be `Inf`), or
#'   band labels as [bandx()] reads them (`"0-3"`, `"Over 12"`, `"1 day"`,
#'   `"2-7 days"`, `"8+ days"`, `"under 1 year"`), in order.
#' @param events The cases ending in each band: numbers from 0; or `NULL`
#'   with `q`.
#' @param cens The cases censored in each band: one number or one per band
#'   (default 0).
#' @inheritParams dktflw
#' @param ci `"log-log"`, `"log"` or `"plain"` (default `"log-log"`).
#' @param q `NULL`, or in place of `events` the conditional probability of
#'   ending in each band for a case entering it: numbers from 0 to 1.
#' @return An object of class `lftab`, a list: `tab` (`lower`, `upper`,
#'   `entering`, `atrisk`, `events`, `cens`, `q`, `surv`, `se`, `lo`, `hi`,
#'   `hazard`), `median` (`Inf` when survival stays above one half or
#'   crosses it in an open band) and `ci`.
#' @references
#'   Cutler, S. J. and Ederer, F. (1958). Maximum utilization of the life
#'   table method in analyzing survival. *Journal of Chronic Diseases*,
#'   8(6), 699-712. \doi{10.1016/0021-9681(58)90126-7}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lftab(c(0, 3, 6, 12, 24, Inf), events = c(40, 30, 20, 10, 5),
#'       cens = c(2, 2, 3, 3, 4))
#' # from published conditional probabilities
#' lftab(c("0 to 3", "3 to 6", "6 to 12", "Over 12"),
#'       q = c(0.4, 0.3, 0.25, 1))$median
#' @export
lftab <- function(breaks, events = NULL, cens = 0, level = 0.95,
                  ci = "log-log", q = NULL) {
  if (is.null(q) == is.null(events)) {
    .ckstop("lftab", "give `events` or `q`, one of the two")
  }
  e <- .lfbrk(breaks)
  lo <- e$lo
  hi <- e$hi
  if (!is.null(q)) {
    return(.lfq(lo, hi, q, cens, level, ci))
  }
  r <- .Call(C_clab_r_lftab, lo, hi, events, cens, level, ci)
  structure(r, class = "lftab")
}

#' Transition matrix between states
#'
#' The moves of people between states (regions, institutions, security
#' levels) from their sequence of records: the counts and probabilities of
#' each move between consecutive records of the same person, the
#' stationary distribution of the chain (where the population would settle
#' if the probabilities held), the share of moves that stay in their
#' state, and the Theil index of the moves between states.
#'
#' With \eqn{n_{ab}}{n_ab} the moves from state \eqn{a} to \eqn{b}, the
#' probabilities are \eqn{p_{ab} = n_{ab} / \sum_c n_{ac}}{p_ab = n_ab /
#' sum_c n_ac}, and the stationary distribution solves \eqn{\pi P = \pi}{pi
#' P = pi} with \eqn{\sum_a \pi_a = 1}{sum pi_a = 1} (Kemeny and Snell
#' 1960). `stay` is \eqn{\sum_a n_{aa} / \sum_{ab} n_{ab}}{sum n_aa / sum
#' n_ab}; `theil` is the index given below. The chain assumes the next
#' state depends on the present one only.
#'
#' \strong{Notation.} States \eqn{a, b = 1, \dots, k}{a, b = 1, ..., k}
#' (the sorted distinct labels); a move is a pair of consecutive records
#' of one `id`, in the order of `time` (of the rows when `time` is
#' `NULL`).
#'
#' \strong{Algorithm.} One pass counts the moves; \eqn{\pi}{pi} solves
#' \eqn{\pi (P - I) = 0}{pi (P - I) = 0} with \eqn{\sum_a \pi_a = 1}{sum
#' pi_a = 1} by Gaussian elimination with partial pivoting on \eqn{(P -
#' I)^\top}{t(P - I)} with its last equation replaced by the sum; it is
#' `NA` when a state has no move out or the solution is not unique
#' (several closed classes).
#'
#' \strong{Assumptions.} A first-order, time-homogeneous Markov chain,
#' the same for every person; a stationary distribution describes the
#' long run only if the chain is irreducible and the probabilities do not
#' change.
#'
#' Errors: `state`, `id` or `time` of different lengths or missing; more
#' than 5000 states.
#'
#' With \eqn{s_{ab}}{s_ab} the share of the moves between states that go
#' from \eqn{a} to \eqn{b \ne a}{b != a} and \eqn{k} the number of states,
#' \deqn{\mathrm{theil} = \sum_{a \ne b} s_{ab} \log\left(k (k - 1)
#'   s_{ab}\right),}{theil = sum over a != b of s_ab log(k (k - 1) s_ab),}
#' over all \eqn{k (k - 1)} pairs, with \eqn{0 \log 0 = 0}{0 log 0 = 0} (Theil
#' 1967): 0 when every pair carries the same share, \eqn{\log(k (k - 1))}{log(k
#' (k - 1))} when one pair carries them all.
#'
#' @param state The state of each record: labels.
#' @param id The person (or sequence) of each record: labels. Give
#'   `paste(id, year)` to keep the moves within a year.
#' @param time `NULL` (the order of the rows) or the time of each record:
#'   numbers; ties keep the order of the rows.
#' @return An object of class `trnmat`, a list: `count` and `prob`, the
#'   matrices of moves from (rows) and to (columns); `pi`, the stationary
#'   distribution (`NA` when a state is never left or it is not unique);
#'   and `summ` (`moves`, `stay`, `theil`).
#' @references
#'   Kemeny, J. G. and Snell, J. L. (1960). *Finite Markov Chains*. Van
#'   Nostrand.
#'
#'   Theil, H. (1967). *Economics and Information Theory*. North-Holland.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' r <- trnmat(c("N", "N", "E", "N", "W", "W", "E", "E"),
#'             c(1, 1, 1, 2, 2, 2, 3, 3), time = c(1, 2, 3, 1, 2, 3, 1, 2))
#' r$prob
#' r$pi
#' @export
trnmat <- function(state, id, time = NULL) {
  structure(.Call(C_clab_r_trnmat, state, id, time), class = "trnmat")
}

#' @export
print.stkflw <- function(x, ...) {
  cat("stkflw: stock and flow, changes against the", x[["base"]], "period\n")
  print(x[["flow"]], row.names = FALSE)
  invisible(x)
}

#' @export
print.lostay <- function(x, ...) {
  s <- x[["stay"]]
  cat(sprintf(
    "lostay: %s stays, mean %.4g (%.4g to %.4g), median %.4g\n",
    format(s[["n"]]),
    s[["mean"]],
    s[["lo"]],
    s[["hi"]],
    s[["median"]]
  ))
  if (!is.null(x[["bands"]])) {
    print(x[["bands"]], row.names = FALSE)
  }
  print(x[["fit"]], row.names = FALSE)
  invisible(x)
}

#' @export
print.bklog <- function(x, ...) {
  cat("bklog: Little's law over a horizon of", format(x[["horizon"]]), "\n")
  print(x[["est"]])
  invisible(x)
}

#' @export
print.dktflw <- function(x, ...) {
  cat("dktflw: case flow\n")
  if (!is.null(x[["flow"]])) {
    print(x[["flow"]], row.names = FALSE)
  }
  if (!is.null(x[["mix"]])) {
    print(x[["mix"]][["trend"]], row.names = FALSE)
  }
  invisible(x)
}

#' @export
print.lftab <- function(x, ...) {
  cat(
    "lftab: life table,",
    x[["ci"]],
    "intervals, median",
    format(x[["median"]]),
    "\n"
  )
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' @export
print.trnmat <- function(x, ...) {
  s <- x[["summ"]]
  cat(sprintf(
    "trnmat: %s moves, %.3g stay in their state\n",
    format(s[["moves"]]),
    s[["stay"]]
  ))
  print(x[["prob"]])
  invisible(x)
}

#' lftab() from the conditional probabilities q: the bands, level and ci
#' checked by the compiled table of one case ending in each band; the
#' survival, hazard and median by the kernel lfq (src/tsd.cpp).
#' @noRd
.lfq <- function(lo, hi, q, cens, level, ci) {
  k <- length(lo)
  ok <- is.numeric(q) && length(q) == k && !anyNA(q) && all(q >= 0) &&
    all(q <= 1)
  if (!ok) {
    .ckstop("lftab", "`q` must be probabilities from 0 to 1, one per band, %d",
            k)
  }
  if (!is.numeric(cens) || any(cens != 0)) {
    .ckstop("lftab", "`cens` is not read with `q`: leave it 0")
  }
  r <- .Call(C_clab_r_lftab, lo, hi, rep(1, k), 0, level, ci)
  q <- as.double(q)
  k <- .Call(C_clab_r_svk, "lfq", list(lo = as.double(lo), hi = as.double(hi),
                                       q = q))
  na <- rep(NA_real_, length(q))
  t <- r[["tab"]]
  for (v in c("entering", "atrisk", "events", "cens", "se", "lo", "hi")) {
    t[[v]] <- na
  }
  t[["q"]] <- q
  t[["surv"]] <- k$surv
  t[["hazard"]] <- k$hazard
  r[["median"]] <- k$median
  r[["tab"]] <- t
  structure(r, class = "lftab")
}

#' Days from `from` to `to`, counting both: one per period.
#' @noRd
.perdays <- function(from, to) {
  rd <- function(v, nm) {
    if (
      is.null(v) ||
        is.numeric(v) ||
        !(inherits(v, c("Date", "POSIXt")) ||
          is.character(v))
    ) {
      stop(
        "stkflw: `from` and `to` must both be dates or date strings.",
        call. = FALSE
      )
    }
    d <- tryCatch(as.Date(v), error = function(e) NA)
    if (anyNA(d)) {
      stop(
        "stkflw: `",
        nm,
        "` holds something that is not a date.",
        call. = FALSE
      )
    }
    d
  }
  a <- rd(from, "from")
  b <- rd(to, "to")
  if (length(a) != length(b) || any(b < a)) {
    stop("stkflw: `to` must not precede `from`, one per period.", call. = FALSE)
  }
  as.numeric(b - a) + 1
}

#' The lower and upper edges of the bands of lftab(): band labels turned
#' into edges by clab_bedge() (shared ends, else whole units), or the
#' numeric edges.
#' @keywords internal
#' @noRd
.lfbrk <- function(breaks) {
  if (is.character(breaks) || is.factor(breaks)) {
    lab <- .clas("lftab", .bands(breaks, TRUE, FALSE))$label
    e <- .Call(C_clab_r_bedge, enc2utf8(lab))
    if (any(e$bad == 1L)) {
      stop("lftab: these bands cannot be read: ",
           toString(lab[e$bad == 1L]), ".", call. = FALSE)
    }
    if (any(e$bad == 2L)) {
      stop(
        "lftab: these bands follow the band before them neither with ",
        "shared ends (\"0-3\", \"3-6\") nor as whole units (\"1-3\", ",
        "\"4-6\"), or are open in the middle: ",
        toString(lab[e$bad == 2L]),
        ". Give the edges as numbers.",
        call. = FALSE
      )
    }
    lo <- e$lo
    hi <- e$hi
  } else {
    if (!is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks)) {
      stop("lftab: `breaks` must be at least two band edges.", call. = FALSE)
    }
    lo <- as.numeric(breaks[-length(breaks)])
    hi <- as.numeric(breaks[-1L])
  }
  list(lo = lo, hi = hi)
}
