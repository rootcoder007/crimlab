# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Police operations and traffic through clab_jrun() (cli/jops.inc): queues
of call-taking and dispatch, staffing, shift arithmetic, demand profiles and
forecasts, and the exposure and safety measures of road sections; the
functions of R of the same names, as in ``_j``. Each docstring carries the
formulas of the R help page in short; the R page has them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall

# Presets registered in this Python session by opsreg(): name -> (generic,
# values, note, source). Passed on to the bridge as `presets` (the call's
# own `presets` win), so a registered name works as `pre=name`.
_REG: dict = {}

_ARGS = {
    "srfac": ("len", "off", "aww", "days", "cover", "posts", "wage", "otx", "short"),
    "ptstaf": ("tpc", "bkup", "plen", "days", "share", "srf"),
    "erlstf": ("mu", "tgt", "t", "by", "pat", "cmax"),
    "rotcov": ("pat", "runs", "len", "start", "off", "size", "need"),
}


def _presets(fn: str, presets: Any) -> Any:
    if presets is not None and not isinstance(presets, dict):
        return presets  # refused by the bridge in R's words
    reg = {k: v[1] for k, v in _REG.items() if v[0] == fn}
    if presets is not None:
        reg.update(presets)
    return reg or None


def erlq(lam: Any, mu: Any = 1, c: Any = None, t: Any = 0, pat: Any = None) -> Any:
    r"""Queue measures of call-taking and dispatch: Erlang B, C and A.

    The arguments and the result are those of R's ``erlq()``: every argument
    one value per period (recycled); ``lam`` arrivals and ``mu`` services per
    unit of time, ``c`` servers, ``t`` the answer-time target, ``pat`` the
    mean patience (Erlang A) or None (Erlang C).


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each period: numbers from 0 (calls per unit of time).
    mu
        The service rate: positive numbers (1 over the mean handling time, in the unit
        of ``lam``). Default ``1``.
    c
        The servers of each period: whole numbers from 1.
    t
        The answer-time target of the service level: one number from 0, in the unit of
        time of ``lam``. Default ``0``.
    pat
        ``NULL`` (no abandonment: Erlang C), or the mean patience of a waiting caller:
        positive numbers (Erlang A).

    Returns
    -------
    A list of class ``erlq``: ``tab``, a data frame with a row per period: ``per`` (the
    names of ``lam``, or the period numbers), ``lam``, ``mu``, ``c``, ``load``
    (:math:`a`), ``occ`` (:math:`\rho`), ``pb`` (Erlang B), ``pw`` (probability of
    waiting), ``wq`` (mean wait in queue), ``lq`` (mean queue length), ``sl`` (share
    answered within ``t``) and ``pab`` (share abandoning, 0 without ``pat``); ``t``,
    ``pat`` and ``model`` (``"C"`` or ``"A"``).

    .. rdoc end

    Notes
    -----
    Load :math:`a = \lambda/\mu`, occupancy :math:`a/c`. Erlang B by the
    recursion :math:`B(0)=1`, :math:`B(k) = aB(k-1)/(k + aB(k-1))`; Erlang C
    :math:`C = cB/(c - a(1-B))` for :math:`a < c` (a period with
    :math:`a \ge c` is refused), :math:`W_q = C/(c\mu-\lambda)`,
    :math:`L_q = \lambda W_q`, :math:`SL(t) = 1 - C e^{-(c\mu-\lambda)t}`.
    Erlang A: birth-death chain with death rates
    :math:`\min(k,c)\mu + \max(k-c,0)\theta`, :math:`\theta = 1/`\ ``pat``,
    stationary law in logarithms truncated 40 log units below its peak;
    :math:`P(\text{wait}) = \sum_{k\ge c}\pi_k`, :math:`W_q = L_q/\lambda`,
    :math:`P(\text{ab}) = \theta L_q/\lambda`; :math:`SL(t)` the share of
    arrivals answered within :math:`t`, from
    :math:`P(T\le t, T<\tau) = \prod_{i\le j} r_i/(r_i+\theta)\,
    P(\sum_{i\le j} E_i \le t)`, :math:`r_i = c\mu + i\theta`,
    :math:`E_i \sim \mathrm{Exp}(r_i+\theta)`, by uniformisation.
    Assumes Poisson arrivals, exponential times, one FCFS queue and a
    steady state in each period (Garnett, Mandelbaum and Reiman 2002,
    doi:10.1287/msom.4.3.208.7753).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    In period :math:`i` calls arrive as a Poisson process of rate :math:`\lambda_i`
    (calls per unit of time), service times are exponential with mean :math:`1/\mu_i`
    in the same unit, :math:`c_i` servers work in parallel, callers wait in one queue
    served first come, first served. The offered load is :math:`a = \lambda/\mu`
    (Erlangs, the mean number of busy servers without a limit) and the occupancy
    :math:`\rho = a/c`. With ``pat`` a waiting caller abandons after an exponential time
    of mean :math:`1/\theta`, independent of everything else; served callers do not
    abandon. Units: with ``lam`` in calls per hour and a mean handling time of 4
    minutes, ``mu = 15``; ``t`` and ``pat`` are then in hours (20 seconds = 20/3600).

    **Erlang B and C**

    The blocking probability of a loss system with :math:`c` servers,

    .. math::

       B(c, a) = \frac{a^c / c!}{\sum_{k=0}^{c} a^k / k!},

    is computed by the recursion :math:`B(0, a) = 1`,
    :math:`B(k, a) = a B(k-1, a) / (k + a B(k-1, a))`, whose terms stay in :math:`[0, 1]` so no
    factorial or power overflows for any :math:`c`. For :math:`a < c` the probability
    that an arrival waits (Erlang C) is

    .. math::

       C(c, a) = \frac{c B(c, a)}{c - a (1 - B(c, a))},

    the mean wait in queue :math:`W_q = C / (c\mu - \lambda)`, the mean queue length
    :math:`L_q = \lambda W_q`, the tail of the wait :math:`P(W > t) = C e^{-(c\mu - \lambda) t}`
    and the service level :math:`SL(t) = 1 - P(W > t)`, the share of calls answered within
    :math:`t`.

    **Erlang A**

    The number in system is a birth-death process with birth rate :math:`\lambda` and
    death rate :math:`\mu_k = \min(k, c)\mu + \max(k - c, 0)\theta`; its stationary law is
    :math:`\pi_k \propto \prod_{j=1}^{k} \lambda / \mu_j`, which exists for every load
    (:math:`\theta > 0`). The terms are summed in logarithms from :math:`k = 0` up to the
    first :math:`k > c` with :math:`\mu_k > \lambda` whose log term lies 40 below the
    largest (a relative tail below :math:`10^{-17}`). Then
    :math:`P(\mathrm{wait}) = \sum_{k \ge c} \pi_k`, :math:`L_q = \sum_{k > c} (k - c)\pi_k`,
    :math:`W_q = L_q / \lambda` (all arrivals, by Little's law) and
    :math:`P(\mathrm{ab}) = \theta L_q / \lambda` (the abandonment rate over the arrival
    rate). An arrival that finds :math:`k = c + j` in the system (PASTA) moves to the head
    of the queue and into service after :math:`j + 1` steps whose rates are
    :math:`r_i = c\mu + i\theta`, :math:`i = j, \dots, 0`, while its own patience
    :math:`\tau \sim \mathrm{Exp}(\theta)` runs; with :math:`T` the sum of those steps,
    :math:`P(T \le t, T < \tau) = E[e^{-\theta T} 1\{T \le t\}]`, and from the Laplace transform
    of :math:`T`,

    .. math::

       P(T \le t, T < \tau) = \prod_{i=0}^{j} \frac{r_i}{r_i + \theta} \; P\Big(\sum_{i=0}^{j} E_i \le t\Big), \quad E_i \sim \mathrm{Exp}(r_i + \theta),

    independent. The service level
    :math:`SL(t) = \sum_{k < c} \pi_k + \sum_{j \ge 0} \pi_{c+j} P(T_j \le t, T_j < \tau)` is the share
    of all arrivals answered within :math:`t`; callers who abandon count as not
    answered. The distribution functions of the sums, for every :math:`j` at once, come
    from one uniformisation of the pure-birth chain with rates :math:`r_i + \theta`: with
    :math:`\Lambda` the largest rate,
    :math:`P(\cdot) = \sum_n \mathrm{Pois}(n; \Lambda t) P_n(\cdot)`, the Poisson weights in
    logarithms, summed until their total exceeds :math:`1 - 10^{-15}`. The work is of
    order :math:`(\Lambda t + 40\sqrt{\Lambda t}) J` per period.

    **Assumptions**

    Poisson arrivals, exponential service (and patience) times, one queue served in
    order of arrival, servers that are all alike, and a steady state within each
    period. Real dispatch breaks the last two: calls that need two units, travel times
    that depend on distance, and loads that change faster than calls are served;
    ``erlstf()`` states what the period-by-period method then misses. Erlang C
    overstates waiting when callers do hang up (it lets no one leave), and B is the
    loss share only of a system that turns calls away. A period with :math:`a \ge c` has
    no steady state for Erlang C and is refused (give ``pat``).

    **Relation to other software**

    The Erlang C measures are those of the M/M/c model of the ``queueing`` package
    (``QueueingModel(NewInput.MMC(lambda, mu, c))``: ``Wq``, ``Lq`` and its waiting-time
    distribution); with :math:`\theta = \mu` the Erlang A chain is that of the
    infinite-server queue, :math:`\pi_k` the Poisson law of mean :math:`a`, which the
    tests use. The Police Allocation Manual's "probability of saturation" (Stenzel
    1991, appendix D.3, equations D.3.2 and D.3.3) is this Erlang C probability of
    waiting with the busy officers :math:`N_b = \lambda/\mu` as the load and the officers
    on duty as :math:`c`; its immediate-response objective :math:`P_{avail} = 1 - P_{sat}`
    is ``erlstf()`` with ``by = "pw"`` and ``tgt`` = 1 minus the objective. The targets
    of call answering in North America are of this form: NENA-STA-020.2-2026 takes over
    NFPA 1225's 90 per cent of 9-1-1 calls answered within 15 seconds and 95 per cent
    within 20 seconds, measured monthly.

    Errors: an argument not numeric or not finite, ``lam`` below 0, ``mu`` or ``pat``
    not positive, ``c`` not a whole number from 1, ``t`` not one number from 0, lengths
    that do not recycle to a common length, and (without ``pat``) a period whose load
    is not below its servers, named by its number.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
    `https://doi.org/10.1002/9781119453765 <https://doi.org/10.1002/9781119453765>`__
    (section 3.3, equation 3.40, Erlang C, p. 93; section 3.6, equations 3.55 and 3.56,
    Erlang B and its recursion, pp. 105-106; section 3.10, queues with impatience, pp.
    119-121).

    Garnett, O., Mandelbaum, A. and Reiman, M. (2002). Designing a call center with
    impatient customers. *Manufacturing & Service Operations Management*, 4(3),
    208-227. `https://doi.org/10.1287/msom.4.3.208.7753
    <https://doi.org/10.1287/msom.4.3.208.7753>`__

    Stenzel, W. W. (1991). *Police Personnel Allocation Manual: User's Guide*, version
    4.0 (state agencies). National Highway Traffic Safety Administration, U.S.
    Department of Transportation; the Traffic Institute, Northwestern University.

    National Emergency Number Association (2026). *NENA Standard for 9-1-1 Call
    Processing*, NENA-STA-020.2-2026.

    .. rdoc end

    Examples
    --------
    >>> r = erlq([20, 40, 80], mu=15, c=[3, 5, 8], t=15 / 3600)
    >>> [round(v, 6) for v in r["tab"]["pw"]]
    [0.180791, 0.161635, 0.220858]
    """
    return jcall("erlq", lam=lam, mu=mu, c=c, t=t, pat=pat)


def erlstf(lam: Any, mu: Any = None, tgt: Any = None, t: Any = None, by: Any = None, pat: Any = None,
           cmax: Any = None, lag: Any = None, plen: Any = None, tv: Any = None, nstep: Any = None,
           pre: Any = None, pfile: Any = None, presets: Any = None) -> Any:
    r"""Staff each period needs: period-by-period Erlang staffing.

    The arguments and the result are those of R's ``erlstf()``.


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each period: numbers from 0.
    mu
        The service rate: positive numbers. Default ``1``.
    tgt
        The target: one number (a share for ``"sl"``, ``"pw"``, ``"pab"``, a time for
        ``"wq"``). Default ``0.8``.
    t
        The answer-time target of ``"sl"``: one number from 0. Default ``0``.
    by
        ``"sl"`` (share answered within ``t``, the default), ``"pw"`` (probability of
        waiting), ``"wq"`` (mean wait) or ``"pab"`` (share abandoning, with ``pat``).
    pat
        ``NULL`` (Erlang C) or the mean patience (Erlang A).
    cmax
        ``NULL`` (:math:`\lceil a \rceil + 10\lceil\sqrt{a}\rceil + 50` in the busiest
        period) or the most servers to try: one whole number from 1.
    lag
        ``"none"`` (plain SIPP), ``"mean"``, ``"max"`` or ``"mix"`` (the rate lagged by
        a mean service time: average, largest, or the mixed rule) or ``"inf"``
        (infinite-server offered load): see the section. Default ``"none"``.
    plen
        The length of each period in the unit of time of ``lam`` (with ``lag``): one
        positive number. Default ``1``.
    tv
        ``TRUE`` to evaluate the staffing on the time-varying queue (see the section;
        needs one ``mu``). Default ``FALSE``.
    nstep
        The Runge-Kutta steps per period of that evaluation: one whole number from 4 to
        1e4. Default ``60``.
    pre
        ``NULL``, the name of a preset (see ``opspre()``) or a named list of values:
        the values are used for the arguments the call does not give.
    pfile
        ``NULL``, or a user's file of presets (see ``opspre()``).
    presets
        ``NULL``, or presets for this call only: a named list of named lists of values
        (see ``opsreg()``).

    Returns
    -------
    A list of class ``erlstf``: ``tab``, the ``erlq()`` table at the chosen numbers
    (``c`` is :math:`c^*`) with ``leff`` (the arrival rate staffed for, ``lam`` itself
    without ``lag``), ``beta`` and ``csr`` (and with ``tv``, ``pdmax`` and ``pdavg``);
    with ``tv`` also ``tv``, the curve (``t``, ``pd``) and ``plen``; ``tgt``, ``by``,
    ``lag``, ``t``, ``pat``, ``model`` and ``need``, the sum of :math:`c^*` over the
    periods (staff-periods).

    .. rdoc end

    Notes
    -----
    For each period the least :math:`c \ge c_0` whose measure of ``erlq``
    meets the target: :math:`SL(t) \ge` ``tgt`` (``by="sl"``), or
    :math:`P(\text{wait})`, :math:`W_q`, :math:`P(\text{ab}) \le` ``tgt``;
    :math:`c_0 = \lfloor a \rfloor + 1` (Erlang C) or 1 (Erlang A); a
    one-server-at-a-time search up to ``cmax``. Square-root rule
    :math:`\lceil a + \beta\sqrt a\rceil`, :math:`\beta` solving
    :math:`\alpha = [1 + \beta\Phi(\beta)/\phi(\beta)]^{-1}` (Halfin and
    Whitt 1981), for ``by="pw"``. Each period is treated as in steady state
    (SIPP: Green, Kolesar and Soares 2001), which understaffs periods after
    a fast rise in load (Green, Kolesar and Whitt 2007). ``lag="mean"``
    staffs each period at the rate lagged by one mean service time,
    averaged over the period (``plen`` long); ``lag="inf"`` at the mean
    infinite-server offered load :math:`m(t)=\int e^{-\mu(t-u)}\lambda(u)du`
    of the cycle (Green, Kolesar and Whitt 2007, sec. 4); ``"max"`` and
    ``"mix"`` are Lag Max and Lag Mix (Green, Kolesar and Soares 2001).
    ``tv=True`` evaluates the staffing on the time-varying queue: the
    Kolmogorov forward equations by fourth-order Runge-Kutta (``nstep``
    steps a period), periodic regime; ``pdmax``, ``pdavg`` per period and
    the curve ``tv``.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    As ``erlq()``: in period :math:`i` Poisson arrivals at rate :math:`\lambda_i`,
    exponential service at rate :math:`\mu_i`, load :math:`a_i = \lambda_i/\mu_i`, and
    with ``pat`` exponential patience. The measure :math:`m(c)` named by ``by`` is the
    one ``erlq()`` computes with :math:`c` servers.

    **Staffing**

    For each period the result is

    .. math::

       c_i^* = \min\{c \ge c_0 : m(c) \text{ meets the target}\},

    with "meets" :math:`SL(t) \ge` ``tgt`` for ``"sl"`` and :math:`m(c) \le` ``tgt`` for
    ``"pw"``, ``"wq"`` and ``"pab"``; :math:`c_0 = \lfloor a \rfloor + 1` for Erlang C (the
    least stable number) and 1 for Erlang A. Every measure is monotone in :math:`c`, so
    the search goes up from :math:`c_0` one server at a time and stops at the first
    :math:`c` that meets the target, or refuses the call when none up to ``cmax`` does.
    The Halfin-Whitt square-root rule :math:`c = \lceil a + \beta\sqrt{a}\rceil` for a
    probability of waiting :math:`\alpha` takes :math:`\beta` solving

    .. math::

       \alpha = \Big[1 + \frac{\beta\,\Phi(\beta)}{\phi(\beta)}\Big]^{-1}

    the limit of Erlang C as :math:`a \to \infty` with :math:`(c - a)/\sqrt{a} \to \beta`
    (Halfin and Whitt 1981; Shortle et al. 2018, section 3.4, theorem 3.1 and equation
    3.46); it is solved by bisection on :math:`[0, 40]` to :math:`10^{-12}` and given as
    ``csr`` when ``by = "pw"`` (else ``NA``). For every period ``beta`` is
    :math:`(c^* - a)/\sqrt{a}`, the safety staffing of the chosen number in units of
    :math:`\sqrt{a}` (``NA`` in a period without load).

    **Assumptions and limits**

    Those of ``erlq()``, period by period. SIPP treats each period as if it were in
    steady state at its own load; when the load changes within a period, or periods are
    short compared with the handling time, the queue lags the arrivals and SIPP
    understaffs the periods after a rise (Green, Kolesar and Soares 2001; Green,
    Kolesar and Whitt 2007). Choose periods long against the handling time (hours for
    calls of minutes), and check the busiest periods by simulation when the load moves
    fast. The result counts staff on position: absences are added with ``srfac()``.

    **Defaults and presets**

    The default target, 80 per cent answered (with ``t = 0``, answered at once), is a
    plain default, not a standard. ``pre = "nena15"`` and ``"nena20"`` set the targets of
    NENA-STA-020.2-2026 (90 per cent of 9-1-1 calls within 15 seconds, 95 per cent
    within 20) with ``t`` in hours, so ``lam`` and ``mu`` must be per hour; see
    ``opspre()`` for a user's own.

    **Lagged SIPP**

    With ``lag``, the periods are taken as one cycle of equal periods of length
    :math:`L` (``plen``, in the unit of time of the rates) with the rate constant
    within each and repeating, and one service rate :math:`\mu`. ``"mean"`` staffs
    period :math:`i` at the arrival rate shifted later by one mean service time,
    averaged over the period,

    .. math::

       \tilde\lambda_i = \frac{1}{L}\int_{s_i}^{s_i + L} \lambda(u - 1/\mu)\, du,

    the lagged SIPP of Green, Kolesar and Soares (2001) as Green, Kolesar and Whitt
    (2007, section 4.1) describe it ("shift the arrival rate to the right by the mean
    service time before applying those simple stationary-model methods"), the "Lag Avg"
    of Green, Kolesar and Soares (2001, section 3.3), whose lag is
    :math:`L \approx 1/\mu` (their approximation to the infinite-server lag). ``"max"``
    (their "Lag Max") takes the largest rate in the lagged interval and ``"mix"`` ("Lag
    Mix") its average where the rate rises strictly through the lagged interval and its
    largest value otherwise (their SIPP Mix rule, section 3.2, on the lagged interval).
    ``"inf"`` staffs at the mean of the infinite-server offered load of the cycle,
    :math:`m(t) = \int_{-\infty}^t e^{-\mu(t - u)} \lambda(u)\, du` (their equation 4.1 for
    exponential service), averaged over the period, :math:`\tilde\lambda_i = \mu \bar m_i`:
    with :math:`m` entering period :math:`i` at :math:`m_0` and rate :math:`\lambda_i`,
    :math:`m(\tau) = \lambda_i/\mu + (m_0 - \lambda_i/\mu)e^{-\mu\tau}`, so
    :math:`\bar m_i = \lambda_i/\mu + (m_0 - \lambda_i/\mu)(1 - e^{-\mu L})/(\mu L)`, and the
    periodic :math:`m_0` of the first period is :math:`A/(1 - e^{-\mu n L})` with :math:`A`
    the value after one cycle started from 0. The search of each period then runs at
    :math:`\tilde\lambda_i` (column ``leff``). With rates constant within periods,
    "SIPP Max" (the largest rate in the period) is plain SIPP and is not a separate
    option. The tests solve the time-varying :math:`M_t/M/c_t` queue's Kolmogorov
    equations on a cyclic example and show the lagged staffing meets the target in
    periods where plain SIPP does not.

    **Time-varying evaluation**

    With ``tv = TRUE`` the staffing found is evaluated on the queue whose arrival rate
    changes from period to period (:math:`M_t/M/c_t`), as Green, Kolesar and Soares
    (2001) evaluate SIPP: the probabilities :math:`p_k(t)` of :math:`k` in the system
    follow the Kolmogorov forward equations
    :math:`p_k' = \lambda p_{k-1} + \mu_{k+1} p_{k+1} - (\lambda + \mu_k) p_k`,
    :math:`\mu_k = \min(k, c(t))\mu`, on states 0 to
    :math:`N = \lceil \max c + \max\lambda/\mu + 10\sqrt{\max\lambda/\mu + 1} + 20\rceil` (no
    arrival at :math:`N`), solved by the classical fourth-order Runge-Kutta method
    (``nstep`` recorded steps a period, each split into
    :math:`\lceil 2(\max\lambda + \max c\,\mu) L / \mathrm{nstep}\rceil` equal sub-steps so
    that the step times twice the largest rate is at most 1), cycle after cycle from an
    empty system until the state at the start of a cycle moves by less than
    :math:`10^{-10}` (at most 200 cycles); one more cycle is recorded. The probability
    of delay is :math:`p_D(t) = \sum_{k \ge c(t)} p_k(t)` (arrivals see time averages);
    ``pdmax`` and ``pdavg`` are its largest and mean value at the starts of the
    ``nstep`` steps of each period (the first at the period's start, just after the
    staffing changes), the paper's measures. ``erlcmp()`` compares the rules so.

    Errors: those of ``erlq()``; ``by`` not one of the four; ``tgt`` outside (0,

    - for ``"sl"``, ``"pw"``, ``"pab"`` or not positive for ``"wq"``; ``by = "pab"`` without ``pat``; ``cmax`` below 1; no number of servers up to ``cmax`` meeting the target in a period (named); ``lag`` other than ``"none"``, or ``tv``, with more than one service rate; ``plen`` not positive; ``nstep`` not a whole number from 4 to 1e4.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
    `https://doi.org/10.1002/9781119453765 <https://doi.org/10.1002/9781119453765>`__

    Halfin, S. and Whitt, W. (1981). Heavy-traffic limits for queues with many
    exponential servers. *Operations Research*, 29(3), 567-588.
    `https://doi.org/10.1287/opre.29.3.567 <https://doi.org/10.1287/opre.29.3.567>`__

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research*, 49(4),
    549-564. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__ (sections 3.1 to 3.3: SIPP Max,
    SIPP Mix and the lagged variants).

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management*, 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__

    .. rdoc end

    Examples
    --------
    >>> r = erlstf([100, 400], mu=1, tgt=0.2, by="pw")
    >>> r["tab"]["c"], r["tab"]["csr"]
    ([111.0, 422.0], [111.0, 422.0])
    """
    return jcall("erlstf", lam=lam, mu=mu, tgt=tgt, t=t, by=by, pat=pat, cmax=cmax, lag=lag, plen=plen, tv=tv, nstep=nstep, pre=pre,
                 pfile=pfile, presets=_presets("erlstf", presets))


def srfac(len: Any = None, off: Any = None, aww: Any = None, days: Any = None, cover: Any = None,
          posts: Any = None, wage: Any = None, otx: Any = None, short: Any = None, pre: Any = None,
          pfile: Any = None, presets: Any = None) -> Any:
    r"""Shift-relief factor: officers to assign for each one on duty.

    The arguments and the result are those of R's ``srfac()``.


    .. rdoc begin

    Parameters
    ----------
    len
        The shift length in hours: numbers in (0, 24], one per scheme (default 8).
    off
        The hours off per officer per year (summed over their kinds): numbers from 0,
        one per scheme. No default: ``NULL`` is refused unless a preset sets it.
    aww
        ``NULL`` (Wilson and Weiss: :math:`A = D L - T`), or the paid hours of the average
        week (Police Allocation Manual: :math:`A = D W/7 - T`): positive numbers.
    days
        The days in the year: one number in [1, 366] (default 365).
    cover
        The hours a day a post is covered: numbers in (0, 24] (default 24).
    posts
        The posts: numbers from 0 (default 1).
    wage
        ``NULL`` (the default: no costs), or the hourly wage: numbers from 0.
    otx
        The overtime premium: numbers from 0 (default 1.5).
    short
        The hours a year to be covered beyond the roster: numbers from 0 (with
        ``wage``). Default 0.
    pre
        ``NULL``, the name of a preset (see ``opspre()``) or a named list of values:
        the values are used for the arguments the call does not give.
    pfile
        ``NULL``, or a user's file of presets (see ``opspre()``).
    presets
        ``NULL``, or presets for this call only: a named list of named lists of values
        (see ``opsreg()``).

    Returns
    -------
    A list of class ``srfac``: ``tab``, a data frame with a row per scheme: ``len``,
    ``off``, ``need`` (:math:`H`, hours a post needs a year), ``avail`` (:math:`A`),
    ``srf``, ``nper`` (officers per post at ``cover`` hours a day), ``nall`` (for all
    ``posts``) and, with ``wage``, ``ot`` and ``st`` (the cost of ``short`` hours at
    overtime and at straight time) and ``fte``; ``form`` (``"ww"`` or ``"pam"``),
    ``days``.

    .. rdoc end

    Notes
    -----
    Hours a post needs :math:`H = DL` (days times shift length); available
    hours :math:`A = DL - T` (Wilson and Weiss 2014, :math:`T` all hours off
    incl. regular days off) or :math:`A = DW/7 - T` with ``aww`` :math:`W`
    (Police Allocation Manual, Stenzel 1993, :math:`T` benefit and
    temporary-assignment hours); :math:`\mathrm{SRF} = H/A`; officers per
    post covered :math:`h` hours a day :math:`N = \mathrm{SRF}\,h/L`; with
    ``wage`` :math:`w`, a shortfall :math:`S` costs :math:`Swm` at overtime
    (``otx`` :math:`m`) and :math:`Sw` at straight time, :math:`S/A` officers.


    .. rdoc begin

    From the R help page:

    **Setting and formulas**

    For a scheme with shifts of :math:`L` hours on :math:`D` days a year (365), the
    hours one post (one officer on duty on one shift every day) needs in a year are
    :math:`H = D L`. The hours an officer is available for it are, as Wilson and Weiss
    (2014, ch. 3) count them, :math:`A = D L - T` with :math:`T` the total hours off per
    officer per year (regular days off, vacation, holidays, sick leave, training, court
    and the like, summed in ``off``), or, as the Police Allocation Manual counts them
    (worksheet 8.2), :math:`A = D\,W/7 - T` with :math:`W` the paid hours of the average
    week (``aww``) and :math:`T` the benefit hours off plus the on-duty hours of
    temporary assignments away from patrol. The relief factor is

    .. math::

       \mathrm{SRF} = \frac{H}{A} = \frac{D L}{A},

    the officers to assign per officer on duty. A post covered :math:`h` hours a day
    (24 for round-the-clock cover) takes :math:`h/L` shifts a day and so
    :math:`N = \mathrm{SRF}\, h / L` officers, and ``posts`` such posts take ``posts`` times
    as many. With a wage :math:`w` per hour, a shortfall of :math:`S` hours a year
    costs :math:`S w m` at overtime with premium :math:`m` (``otx``, 1.5 for time and a
    half) and :math:`S w` at straight time, which is :math:`S/A` officers' worth of
    available hours (``fte``); the comparison leaves out benefits and the other costs
    of an officer, which the analyst adds.

    Worked cases of the sources: eight-hour shifts with 1,222.5 hours off,
    :math:`2920/1697.5 = 1.72`; ten-hour, 1,950.5 off, :math:`3650/1699.5 = 2.15`;
    twelve-hour, 2,704 off, :math:`4380/1676 = 2.61` (Wilson and Weiss 2014, tables 3.5
    to 3.7); a 40-hour week with 275.2 benefit and 138.7 temporary-assignment hours,
    :math:`2920/1671.81 = 1.747` (Stenzel 1993, worksheet 8.2); the Manual's state
    version (1991, p. 21): 1,770 on-duty hours, 8-hour shifts, an SRF of 1.65; Fritsch,
    Liederbach and Taylor (2009, pp. 51-52): 1,550 net hours of 2,086 contracted,
    "almost six" officers for one position around the clock (:math:`8760/1550 = 5.65`).
    The tests reproduce each.

    **Assumptions**

    Averages over officers and over the year: the factor says nothing of which days are
    short (holidays, summer leave), and an agency's own leave records give a truer
    :math:`T` than entitlements (Wilson and Weiss assume all leave is used, which errs
    toward more officers). The two sources differ in what :math:`T` holds: in Wilson
    and Weiss it includes the regular days off of the shift pattern, in the Manual
    these are already out of the paid week. Arithmetic only: no variance is computed.

    **Defaults and presets**

    The defaults are plain choices, not standards: 8-hour shifts, 365 days, cover
    around the clock (24), overtime at time and a half (1.5). The hours off are the
    agency's own; ``pre`` names a sourced example (``ww8``, ``ww10``, ``ww12``,
    ``pam93``: see ``opspre()``) or a user's own.

    Errors: an argument not numeric or not finite; ``len`` not in (0, 24]; ``off``
    below 0; ``aww`` not positive; ``days`` not in [1, 366]; ``cover`` not in (0, 24];
    ``posts``, ``wage``, ``otx`` or ``short`` below 0; lengths that do not recycle;
    available hours :math:`A \le 0` for a scheme (named).

    **References**

    Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to Police
    Staffing and Allocation*. Office of Community Oriented Policing Services, U.S.
    Department of Justice, Washington, DC. ISBN 978-1-932582-60-4.

    Fritsch, E. J., Liederbach, J. and Taylor, R. W. (2009). *Police Patrol Allocation
    and Deployment*. Pearson Prentice Hall, Upper Saddle River, NJ. ISBN
    978-0-13-513183-1 (net annual work hours and the relief factor, pp. 51-52).

    Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's Guide.
    Determination of the Number and Allocation of Personnel for Patrol and Traffic
    Services for Municipal Law Enforcement Agencies*, version M3.0. National Highway
    Traffic Safety Administration, U.S. Department of Transportation (prepared by the
    Traffic Institute, Northwestern University). NCJ 154019.

    .. rdoc end

    Examples
    --------
    >>> r = srfac([8, 10, 12], [1222.5, 1950.5, 2704])
    >>> [round(v, 4) for v in r["tab"]["srf"]]
    [1.7202, 2.1477, 2.6134]
    """
    return jcall("srfac", len=len, off=off, aww=aww, days=days, cover=cover, posts=posts,
                 wage=wage, otx=otx, short=short, pre=pre, pfile=pfile,
                 presets=_presets("srfac", presets))


def ptstaf(cfs: Any, tpc: Any = None, bkup: Any = None, plen: Any = None, days: Any = None,
           share: Any = None, srf: Any = None, on: Any = None, pre: Any = None, pfile: Any = None,
           presets: Any = None) -> Any:
    r"""Patrol officers from workload: the performance-based staffing model.

    The arguments and the result are those of R's ``ptstaf()``.


    .. rdoc begin

    Parameters
    ----------
    cfs
        The calls for service of each period over the span of the data: numbers from 0
        (or the obligated hours, with ``tpc = 1``).
    tpc
        The mean time per call, in hours: numbers from 0.
    bkup
        The share of calls with a back-up unit: numbers from 0 (0.25 in Wilson and
        Weiss's examples). Default 0.
    plen
        The hours of the period in a day: numbers in (0, 24] (8 for a shift, 1 for an
        hour). Default 8.
    days
        The days the counts cover: positive numbers (365 for a year, 1 for a day's or
        an hour's average). Default 365.
    share
        The share of on-duty time to be spent on calls: numbers in (0, 1]. Default
        ``1/3``.
    srf
        The shift-relief factor: positive numbers (1, the default, for officers on duty
        only).
    on
        ``NULL``, or the officers on duty now in each period: positive numbers (for the
        saturation index).
    pre
        ``NULL``, the name of a preset (see ``opspre()``) or a named list of values:
        the values are used for the arguments the call does not give.
    pfile
        ``NULL``, or a user's file of presets (see ``opspre()``).
    presets
        ``NULL``, or presets for this call only: a named list of named lists of values
        (see ``opsreg()``).

    Returns
    -------
    A list of class ``ptstaf``: ``tab``, a data frame with a row per period: ``per``
    (the names of ``cfs``, or the period numbers), ``work`` (:math:`W`), ``busy``
    (:math:`B`), ``duty`` (:math:`N`), ``asgn`` (:math:`N \cdot \mathrm{SRF}`), ``nint``
    (it rounded up) and with ``on`` also ``on`` and ``si``; ``tot``, the sum of
    ``nint``.

    .. rdoc end

    Notes
    -----
    Workload :math:`W = n(1+b)s` officer-hours (calls, back-up share, hours
    per call); officers busy :math:`B = W/(hd)` (hours of the period a day
    times days covered); on duty :math:`N = B/q` for a share :math:`q` of
    time on calls; to assign :math:`N\,\mathrm{SRF}`, rounded up; saturation
    index :math:`B/O` with ``on`` :math:`O` (Wilson and Weiss 2014; McCabe,
    ICMA; Stenzel 1993).


    .. rdoc begin

    From the R help page:

    **Setting and formulas**

    For period :math:`p` with :math:`n_p` calls for service over the span of the data
    (a year of calls by shift, say), mean time per call :math:`s_p` in hours (dispatch
    to the last unit clearing), and a share :math:`b` of calls handled by an extra
    back-up unit, the obligated workload is

    .. math::

       W_p = n_p (1 + b) s_p

    officer-hours. An officer working the period every day of the span gives :math:`h d`
    hours (``plen`` times ``days``: 8 x 365 = 2,920 for a year of an 8-hour shift), so
    the officers busy on calls on average are :math:`B_p = W_p / (h d)`. With the share
    :math:`q` of time to be spent on calls (``share``: 1/3 in the early IACP model,
    0.25 in Wilson and Weiss's Delaware, Ohio, example, 0.6 the ceiling of the ICMA
    Rule of 60), the officers on duty needed are :math:`N_p = B_p / q`, and those to assign
    are :math:`N_p\,\mathrm{SRF}` with the shift-relief factor of ``srfac()``
    (``srf``), rounded up to whole officers in ``nint``. With the officers now on duty
    :math:`O_p` (``on``) the saturation index is :math:`SI_p = B_p / O_p`, the share of
    available officer time taken by the workload.

    Worked cases: Delaware, Ohio (Wilson and Weiss 2014, tables 3.10 to 3.12): 3,673
    hours on shift one over a year, :math:`3673/2920 = 1.26` officers, times 4 for a 25
    per cent share, 5.03, times an SRF of 1.8, 9.06, so 10 officers; the ICMA example
    (McCabe): 7.52 officer-hours of workload in an hour, :math:`7.52/0.60 = 12.5`
    officers on duty, and with a quarter of those assigned away on a typical shift
    :math:`12.5/0.75`, 17 assigned (``srf = 1/0.75``); the Manual's
    :math:`N_r = \mathrm{ADOT} / S` is :math:`B_p` with ``days = 1`` and the daily obligated
    hours. The tests reproduce each.

    **Assumptions**

    Workload is the time recorded by dispatch; back-up officers' time and reports
    written later are often missing from it (the back-up share :math:`b` stands in for
    the first). The model staffs average workload: it does not ask whether a unit is
    free when a call comes (use ``erlstf()`` for that), and the share :math:`q` is a
    policy choice, not an estimate (Wilson and Weiss 2014 discuss how agencies set it;
    officers per 1,000 residents, which they criticise, measures no workload).
    Arithmetic only: no variance is computed.

    **Defaults and presets**

    The default share, 1/3, is the IACP model's as Wilson and Weiss (2014, p. 35)
    report it (``pre = "iacp"``); ``delaware`` (0.25 with a relief factor of 1.8, their
    worked case) and ``icma60`` (0.6 with 1/0.75, McCabe's) are the other shipped
    presets (``opspre()``); the share is a policy choice and an agency's own value,
    given as ``share`` or in a user's file, is what the model is meant for. The other
    defaults (8-hour periods, 365 days, no back-up share, no relief factor) are plain
    choices.

    Errors: an argument not numeric or not finite; ``cfs`` or ``tpc`` below 0; ``bkup``
    below 0; ``plen`` not in (0, 24]; ``days`` not positive; ``share`` not in (0, 1];
    ``srf`` not positive; ``on`` not positive; lengths that do not recycle.

    **References**

    Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to Police
    Staffing and Allocation*. Office of Community Oriented Policing Services, U.S.
    Department of Justice, Washington, DC. ISBN 978-1-932582-60-4.

    McCabe, J. (undated; the ICMA file is dated November 2013). *An Analysis of Police
    Department Staffing: How Many Officers Do You Really Need?* ICMA Center for Public
    Safety Management white paper, International City/County Management Association,
    Washington, DC.

    Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's Guide*, version
    M3.0. National Highway Traffic Safety Administration, U.S. Department of
    Transportation. NCJ 154019.

    .. rdoc end

    Examples
    --------
    >>> r = ptstaf([3673, 5280, 2124], tpc=1, days=365, share=0.25, srf=1.8)
    >>> r["tab"]["nint"], r["tot"]
    ([10.0, 14.0, 6.0], 30.0)
    """
    return jcall("ptstaf", cfs=cfs, tpc=tpc, bkup=bkup, plen=plen, days=days, share=share,
                 srf=srf, on=on, pre=pre, pfile=pfile, presets=_presets("ptstaf", presets))


def shmin(dem: Any, len: Any = 8, start: Any = None, srf: Any = None) -> Any:
    r"""Fewest shifts that cover an hourly staffing curve.

    The arguments and the result are those of R's ``shmin()``.


    .. rdoc begin

    Parameters
    ----------
    dem
        The staff needed in each hour of the cycle, starting at hour 0: numbers from 0
        (24 for a day, 168 for a week).
    len
        The shift length in hours: one whole number from 1 to the length of ``dem``
        (default 8).
    start
        ``NULL`` (the default: a shift may start at any hour), or the hours at which
        shifts may start (whole numbers from 0), or a logical vector, one value per
        hour.
    srf
        ``NULL`` (the default: no ``ros``), or a shift-relief factor: the officers to
        assign are then the total times ``srf``.

    Returns
    -------
    A list of class ``shmin``: ``x``, the shifts starting at each hour (named by hour
    from 0); ``cov`` and ``dem``, the cover and the demand (as rounded up) of each
    hour; ``surp``, the cover above demand; ``tot`` (:math:`S`); ``lb``, the lower
    bound :math:`\max(\max d, \lceil \sum d / L \rceil)`; ``len``; with ``srf`` also ``ros``,
    :math:`S` times ``srf``.

    .. rdoc end

    Notes
    -----
    :math:`\min \sum_j x_j` subject to :math:`\sum_{k<L} x_{(h-k) \bmod T}
    \ge d_h` for every hour :math:`h` of a cyclic horizon of :math:`T`
    hours, :math:`x_j \ge 0` whole, :math:`x_j = 0` at starts not allowed.
    With partial sums :math:`y_t = \sum_{j\le t} x_j` and the total
    :math:`S` fixed the constraints are difference constraints, decided
    exactly by Bellman-Ford (no negative cycle); the least :math:`S` by
    bisection between :math:`\max(\max d, \lceil \sum d / L\rceil)` and
    :math:`\sum d` (Bartholdi, Orlin and Ratliff 1980). One shift length;
    days off and rostering are not solved.


    .. rdoc begin

    From the R help page:

    **Setting and problem**

    Hours :math:`h = 0, \dots, T-1` of a cycle (:math:`T = 24` for a day, 168 for a week, the
    length of ``dem``), demand :math:`d_h` (fractional demands are rounded up), shifts
    of :math:`L` whole hours that may start at the hours of a set :math:`J` (``start``;
    all hours by default), :math:`x_j` shifts starting at hour :math:`j`:

    .. math::

       \min \sum_{j} x_j \quad \text{s.t.} \quad \sum_{k=0}^{L-1} x_{(h-k) \bmod T} \ge d_h \;\; \forall h, \qquad x_j \in \{0, 1, \dots\}, \; x_j = 0 \text{ for } j \notin J.

    **Algorithm**

    With partial sums :math:`y_t = \sum_{j \le t} x_j` (:math:`y_{-1} = 0`, :math:`y_{T-1} = S`
    the total) the cover of hour :math:`h` is :math:`y_h - y_{h-L}` for :math:`h \ge L - 1`
    and :math:`y_h + S - y_{h-L+T}` for :math:`h < L - 1`, so for a fixed :math:`S` the
    constraints, with :math:`y_t - y_{t-1} \ge 0`, :math:`y_j - y_{j-1} \le 0` for
    :math:`j \notin J` and :math:`y_{T-1} - y_{-1} = S`, are all of the form
    :math:`y_a - y_b \ge w`: a system of difference constraints, feasible exactly when its
    constraint graph has no negative cycle, and then the shortest-path distances from a
    source joined to every node by 0 are a solution, whole numbers because the bounds
    are (Bellman-Ford, at most :math:`T + 1` rounds of relaxation; the distances are
    unique, so the solution returned does not depend on the order of relaxation).
    Feasibility is monotone in :math:`S` (one more shift at an allowed start keeps
    every hour covered), so the least :math:`S` is found by bisection between
    :math:`\max(\max_h d_h, \lceil \sum_h d_h / L \rceil)` and :math:`\sum_h d_h`, which is
    always feasible when every hour with demand can be covered. This is the
    circular-ones structure that Bartholdi, Orlin and Ratliff (1980) solve by a
    sequence of such problems. Work: :math:`O(T^2 \log \sum d)`.

    **Assumptions and scope**

    One shift length at a time and shifts that are worked every day of the cycle. Days
    off, several lengths at once, breaks and the officers who rotate through the shifts
    (the two-dimensional rostering problem) are not solved here: ``rotcov()`` gives the
    cover a rotation produces, and ``srfac()`` the officers to assign per shift on duty
    (``srf`` multiplies the result). Among several optimal start patterns one is
    returned.

    Errors: ``dem`` not numeric, not finite or below 0, or empty; ``len`` not a whole
    number from 1 to the cycle; ``start`` not hours of the cycle (whole numbers from 0
    to :math:`T - 1`) or a logical vector of length :math:`T`; an hour with demand that
    no allowed start covers (named); ``srf`` not positive.

    **References**

    Bartholdi, J. J., Orlin, J. B. and Ratliff, H. D. (1980). Cyclic scheduling via
    integer programs with circular ones. *Operations Research*, 28(5), 1074-1085.
    `https://doi.org/10.1287/opre.28.5.1074 <https://doi.org/10.1287/opre.28.5.1074>`__

    .. rdoc end

    Examples
    --------
    >>> d = [6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10, 11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7]
    >>> r = shmin(d, len=8)
    >>> r["tot"], r["lb"]
    (27.0, 26.0)
    """
    return jcall("shmin", dem=dem, len=len, start=start, srf=srf)


def rotcov(pat: Any = None, len: Any = None, start: Any = None, off: Any = None, size: Any = None,
           need: Any = None, runs: Any = None, pre: Any = None, pfile: Any = None,
           presets: Any = None) -> Any:
    r"""Cover produced by a shift rotation.

    The arguments and the result are those of R's ``rotcov()``.


    .. rdoc begin

    Parameters
    ----------
    pat
        ``NULL``, or the cycle day by day: 0 (off) and 1 (on).
    len
        The shift length: one whole number of hours from 1 to 24. Default 12.
    start
        The start hour of each squad's shift: whole numbers from 0 to 23. Default 7.
    off
        The day of the pattern each squad is on at day 0: whole numbers from 0. Default
        0.
    size
        The officers in each squad: numbers from 0. Default 1.
    need
        ``NULL``, or the officers required on duty: one number, 24 (by hour of day) or
        168 (by hour of week).
    runs
        ``NULL``, or the cycle as runs of days on and off, starting with days on: whole
        positive numbers, an even count.
    pre
        ``NULL``, the name of a user's preset (see ``opspre()``) or a named list of
        values: the values are used for the arguments the call does not give.
    pfile
        ``NULL``, or a user's file of presets (see ``opspre()``).
    presets
        ``NULL``, or presets for this call only: a named list of named lists of values
        (see ``opsreg()``).

    Returns
    -------
    A list of class ``rotcov``: ``cov``, the officers on duty in each of the
    :math:`24H` hours; ``hod``, a data frame by hour of day (``hour``, ``min``,
    ``mean``, ``max``); ``how``, the mean cover by hour of week (168 values); ``pat``;
    ``days`` (:math:`H`); ``wkh`` (:math:`\bar w`); ``nsq`` (:math:`n`); with ``need``,
    ``short`` and ``surp`` (staff-hours a week).

    .. rdoc end

    Notes
    -----
    Squad :math:`k` works hours :math:`[24t + s_k, 24t + s_k + L)` of each
    day :math:`t` with :math:`p_{(t + o_k) \bmod C} = 1`, over
    :math:`H = \mathrm{lcm}(C, 7)` days; average week
    :math:`L (\sum p / C) 7` hours; squads of one for 24-hour cover
    :math:`(C/\sum p)(24/L)`; with ``need``, staff-hours a week short
    :math:`\sum \max(r - c, 0)/(H/7)` and in surplus. The cycle is given
    as ``runs`` (alternating runs of days on and off, starting on, an even
    count) or ``pat`` (0/1 per day); no named rotation is shipped.


    .. rdoc begin

    From the R help page:

    **Setting and formulas**

    A pattern is a 0/1 vector :math:`p_0, \dots, p_{C-1}` over a cycle of :math:`C` days
    (1 = a day on). Squad :math:`k` has :math:`m_k` officers (``size``), starts its
    shift at hour :math:`s_k` (``start``), works :math:`L` hours (``len``) and is
    :math:`o_k` days into the pattern on day 0 (``off``): it is on duty in the hours
    :math:`[24 t + s_k, 24 t + s_k + L)` of every day :math:`t` with
    :math:`p_{(t + o_k) \bmod C} = 1`. The cover is computed over :math:`H = \mathrm{lcm}(C, 7)`
    days, after which both the pattern and the week repeat, with hours past the end
    wrapped to the start. An officer's average week is

    .. math::

       \bar w = L \cdot \frac{\sum_d p_d}{C} \cdot 7

    hours (42 for 12-hour shifts on any pattern with half its days on), and one officer
    on duty around the clock takes :math:`n = (C / \sum_d p_d) (24 / L)` squads of one. With
    ``need`` (one number, 24 by hour of day or 168 by hour of week from Monday 00:00
    when day 0 is a Monday), ``short`` is :math:`\sum_h \max(r_h - c_h, 0)` and ``surp``
    :math:`\sum_h \max(c_h - r_h, 0)` over the :math:`24H` hours, divided by :math:`H/7` to
    give staff-hours per week.

    **Patterns and assumptions**

    ``runs`` gives the cycle as alternating runs of days on and off, starting with a
    run on: :math:`r_1` on, :math:`r_2` off, :math:`r_3` on, ..., an even count of
    whole positive numbers so that the cycle closes after an off run; ``pat`` gives it
    day by day. Patterns often called by names, which agencies use for different
    schedules (check the roster): five on, two off, ``runs = c(5, 2)`` (7 days); four on,
    four off, ``c(4, 4)`` (8); five on, three off, ``c(5, 3)`` (8); the 14-day rotation
    often called 2-2-3 or Pitman, ``c(2, 2, 3, 2, 2, 3)``. These names have no defining
    source at hand and are not shipped. Shipped presets (``pre``), each a schedule a
    published report describes, as Amendola et al. (2011) report them: ``amd5x8``,
    ``runs = c(5, 2)``, ``len = 8`` (7-day cycle, 40 hours a week: "five consecutive, 8-hour
    shifts, followed by two days off", p. iv); ``jax10``, ``c(5, 4, 5, 4, 6, 4)``,
    ``len = 10`` (28 days, 40 hours a week: the 10-hour schedule of Jacksonville,
    Florida, p. 2); ``pd7x8``, ``c(7, 2, 7, 2, 7, 3)``, ``len = 8`` (28 days, 42 hours a week)
    and ``pd4x12``, ``c(4, 4)``, ``len = 12`` (8 days, 42 hours a week), the 8- and
    12-hour schedules of Pierce and Dunham (1992) as described on p. 29. Agencies vary:
    check the roster. A schedule of 10.75-hour shifts (four on, four off, p. 30) needs
    shifts in whole hours here and is not shipped. See ``opspre()`` for a user's own
    named rotations. The defaults ``len = 12`` and ``start = 7`` are plain choices.
    Arithmetic only: legal limits on hours, rest between shifts and overtime rules are
    not checked.

    Errors: neither or both of ``pat`` and ``runs``; ``pat`` not a 0/1 vector with a
    day on; ``runs`` not an even count of whole positive numbers; ``len`` not a whole
    number from 1 to 24; ``start`` not whole hours from 0 to 23; ``off`` not whole
    numbers from 0; ``size`` below 0; lengths of ``start``, ``off`` and ``size`` that
    do not recycle; ``need`` not of length 1, 24 or 168 or below 0.

    **References**

    Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka, M. (2011).
    *The Impact of Shift Length in Policing on Performance, Health, Quality of Life,
    Sleep, Fatigue, and Extra-Duty Employment*. Final report, National Institute of
    Justice award 2005-FS-BX-0057. Police Foundation, Washington, DC. NCJ 237330.

    .. rdoc end

    Examples
    --------
    >>> r = rotcov(runs=[2, 2, 3, 2, 2, 3], len=12, start=[7, 7, 19, 19], off=[0, 7, 0, 7])
    >>> r["wkh"], r["nsq"], min(r["cov"]), max(r["cov"])
    (42.0, 4.0, 1.0, 1.0)
    """
    return jcall("rotcov", pat=pat, len=len, start=start, off=off, size=size, need=need,
                 runs=runs, pre=pre, pfile=pfile, presets=_presets("rotcov", presets))


def howprf(time: Any, w: Any = None, tz: Any = 0, from_: Any = None, to: Any = None,
           level: Any = 0.95, narm: Any = False) -> Any:
    r"""Demand by hour of the week.

    The arguments and the result are those of R's ``howprf()``; times are
    seconds since 1970-01-01 00:00 UTC (``from_`` is R's ``from``).


    .. rdoc begin

    Parameters
    ----------
    time
        The times of the events: date-times (``POSIXct``) or seconds since 1970-01-01
        00:00 UTC.
    w
        ``NULL``, or the count of each time: numbers from 0.
    tz
        The offset of local time from UTC in hours: one number (-5 for Eastern Standard
        Time). Default ``0`` (UTC).
    from_
        ``NULL``, or the start and end of the window: date-times or seconds (the end
        excluded).
    to
        ``NULL``, or the start and end of the window: date-times or seconds (the end
        excluded).
    level
        The level of the intervals. Default ``0.95``.
    narm
        ``TRUE`` to drop events with a missing time (counted in ``miss``); ``FALSE``
        (the default) refuses them.

    Returns
    -------
    A list of class ``howprf``: ``tab``, a data frame of 168 rows, Monday 00:00 first:
    ``how`` (0 to 167), ``day`` (``"Mon"`` to ``"Sun"``), ``hour``, ``n``
    (:math:`x_h`), ``expo`` (:math:`e_h`, hours observed), ``mean``, ``lo``, ``hi``,
    ``share`` and ``ratio``; ``tot`` (events), ``weeks`` (:math:`\sum e_h / 168`),
    ``from``, ``to`` (seconds), ``miss``, ``level``.

    .. rdoc end

    Notes
    -----
    Hour of week :math:`h = 24((\lfloor k/24\rfloor + 3) \bmod 7) + k \bmod 24`,
    :math:`k = \lfloor (t + 3600z)/3600 \rfloor`, Monday 00:00 = 0. Mean
    :math:`x_h/e_h` with :math:`e_h` the clock hours of the window that are
    hour :math:`h`; Garwood interval :math:`[\chi^2_{2x,\alpha/2}/2,
    \chi^2_{2x+2,1-\alpha/2}/2]/e_h`; share :math:`x_h/\sum x`; ratio to the
    mean hour. Default window: Monday 00:00 before the first event to
    Monday 00:00 after the last.


    .. rdoc begin

    From the R help page:

    **Setting and estimator**

    Events at times :math:`t_i` (seconds since 1970-01-01 00:00 UTC, as a date-time
    carries them) with counts :math:`w_i` (1 each by default) are observed over a
    window :math:`[F, E)`. Local time is :math:`t_i + 3600\,z` for a fixed offset of
    :math:`z` hours (``tz``); hour :math:`k = \lfloor (t + 3600 z)/3600 \rfloor` of the epoch
    falls on day :math:`\lfloor k/24 \rfloor`, whose weekday from Monday is
    :math:`(\lfloor k/24\rfloor + 3) \bmod 7` (1 January 1970 was a Thursday), and its hour
    of week is :math:`h = 24 \cdot \text{weekday} + k \bmod 24`. With :math:`x_h` the events in
    hour of week :math:`h` and :math:`e_h` the number of clock hours of the window that
    are hour :math:`h` (its exposure: the weeks observed, which may differ by one
    between hours when the window is not whole weeks),

    .. math::

       \hat m_h = x_h / e_h, \qquad \hat s_h = x_h / \sum_g x_g, \qquad \hat r_h = \hat m_h \Big/ \frac{\sum_g x_g}{\sum_g e_g}.

    The interval of :math:`\hat m_h` is Garwood's exact Poisson interval,
    :math:`[\tfrac{1}{2}\chi^2_{2x,\alpha/2}, \tfrac{1}{2}\chi^2_{2x+2, 1-\alpha/2}] / e_h`
    (lower limit 0 when :math:`x = 0`), computed as gamma quantiles; with weights that
    are not whole numbers it is the interval of counts and only approximate.

    **Assumptions**

    The interval takes the count of each hour of week to be Poisson given its exposure,
    the same rate in every week of the window: a trend, a holiday or a season inside
    the window widens the real uncertainty beyond it (look at ``sndcmp()`` or fit
    ``nbreg()`` with week and holiday terms when the window is long). The window should
    hold whole weeks; by default it runs from the Monday 00:00 (local) before the first
    event to the Monday 00:00 after the last, so the first and last weeks count as
    observed in full. Daylight-saving changes are not followed (one fixed offset).

    Errors: ``time`` not date-times or numbers; a missing time without ``narm``; ``w``
    not one count from 0 per time; ``tz`` not one number in [-24, 24]; ``from`` not
    before ``to``, or events outside the window; ``level`` outside (0, 1).

    **References**

    Garwood, F. (1936). Fiducial limits for the Poisson distribution. *Biometrika*,
    28(3-4), 437-442. `https://doi.org/10.1093/biomet/28.3-4.437
    <https://doi.org/10.1093/biomet/28.3-4.437>`__

    .. rdoc end

    Examples
    --------
    >>> r = howprf([1767571260, 1767571320, 1768176030, 1768172405])
    >>> r["weeks"], r["tab"]["n"][0], r["tab"]["mean"][0]
    (2.0, 3.0, 1.5)
    """
    return jcall("howprf", time=time, w=w, tz=tz, from_=from_, to=to, level=level, narm=narm)


def opspre(generic: Any = None, pfile: Any = None) -> Any:
    r"""Named settings of the operations functions: shipped, the user's file
    and this session's (``opsreg``).

    The arguments and the result are those of R's ``opspre()``: rows
    ``preset``, ``generic``, ``arg``, ``value``, ``note``, ``source``,
    ``from``. The file layout and the checks are described on R's page.

    .. rdoc begin

    Parameters
    ----------
    generic
        ``NULL`` (all), or the function whose settings to list.
    pfile
        ``NULL``, or a user's file of settings (see the section); left ``NULL``, the
        option ``crimlab.opsfile`` or the environment variable ``CRIMLAB_OPSFILE``
        names it when set.

    Returns
    -------
    A data frame with a row per preset and argument: ``preset``, ``generic``, ``arg``,
    ``value`` (as text), ``note``, ``source``, ``from`` (``"shipped"`` or ``"user"``).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **The files**

    The shipped settings are the rows of ``ops.tsv`` in the installed package's
    ``presets`` folder; a user's own are rows of a file of the same layout, named by
    the argument ``pfile`` of each function, or else by the option ``crimlab.opsfile``
    (R) or the environment variable ``CRIMLAB_OPSFILE`` (R and every other language).
    The layout is tab-separated text with the header ``preset``, ``generic``, ``arg``,
    ``value``, ``note``, ``source`` and one row per preset and argument; lines starting
    with ``#`` are comments. A ``value`` is a number, numbers separated by commas (a
    vector: the on and off run lengths of a rotation, say), or a word (``by`` of
    ``erlstf()``). Checked on loading, each refused in words naming the file and line:
    the header; a ``generic`` that is not one of the four; an ``arg`` that the generic
    does not take; a value that is not numbers where the argument takes numbers; for
    ``runs`` of ``rotcov()``, numbers that are not whole and positive or are not an
    even count (on and off runs alternate, so the cycle closes after an off run); the
    same preset and argument twice in one file. A user's preset with the name of a
    shipped one replaces it (all its rows), with a message.

    **What is shipped, and why**

    Only settings that a source defines. ``srfac()``: ``ww8``, ``ww10``, ``ww12``
    (shift length and hours off of Wilson and Weiss 2014, tables 3.5 to 3.7, notional
    data the report gives for illustration) and ``pam93`` (the Police Allocation
    Manual's worksheet 8.2 example). ``ptstaf()``: ``iacp`` (one third of time on
    calls, the IACP model as Wilson and Weiss 2014, p. 35 report it), ``delaware`` (25
    per cent and a relief factor of 1.8, their Delaware, Ohio example), ``icma60`` (the
    60 per cent saturation index and the 25 per cent of officers unavailable of
    McCabe's ICMA paper). ``erlstf()``: ``nena15`` and ``nena20`` (90 per cent of 9-1-1
    calls answered within 15 seconds, 95 per cent within 20, of NENA-STA-020.2-2026,
    with ``t`` in hours: rates per hour). ``rotcov()``: ``amd5x8``, ``jax10``,
    ``pd7x8``, ``pd4x12``, schedules described in Amendola et al. (2011) (patterns and
    pages on the ``rotcov()`` page). Names such as "Pitman", "2-2-3", "DuPont" or
    "Panama" are used for different patterns by different agencies and no source at
    hand defines them: they are not shipped, and ``rotcov()``'s help shows them as
    explicit patterns.

    Errors: ``generic`` not one of the four; the refusals of loading above.

    **References**

    Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to Police
    Staffing and Allocation*. Office of Community Oriented Policing Services, U.S.
    Department of Justice. ISBN 978-1-932582-60-4.

    Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's Guide*, version
    M3.0. National Highway Traffic Safety Administration. NCJ 154019.

    McCabe, J. (undated; the ICMA file is dated November 2013). *An Analysis of Police
    Department Staffing: How Many Officers Do You Really Need?* ICMA Center for Public
    Safety Management white paper.

    Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka, M. (2011).
    *The Impact of Shift Length in Policing on Performance, Health, Quality of Life,
    Sleep, Fatigue, and Extra-Duty Employment*. Final report, NIJ award
    2005-FS-BX-0057. Police Foundation. NCJ 237330.

    National Emergency Number Association (2026). *NENA Standard for 9-1-1 Call
    Processing*, NENA-STA-020.2-2026.

    .. rdoc end

    """
    r = jcall("opspre", generic=generic, pfile=pfile)
    for name, (g, vals, note, src) in _REG.items():
        if generic is not None and g != generic:
            continue
        keep = [i for i, p in enumerate(r["preset"]) if p != name]
        r = {k: [v[i] for i in keep] for k, v in r.items()}
        for a, v in vals.items():
            v = v if isinstance(v, (list, tuple)) else [v]
            row = [name, g, a, ",".join(repr(float(x)) if not isinstance(x, str) else x for x in v),
                   note, src, "session"]
            for k, x in zip(("preset", "generic", "arg", "value", "note", "source", "from"), row):
                r[k].append(x)
    return r


def opsreg(name: str, generic: str, note: str = "", source: str = "", **vals: Any) -> dict:
    r"""Register a named preset for this Python session (R's ``opsreg()``).

    The values are checked as a file's rows are: ``generic`` one of srfac,
    ptstaf, erlstf, rotcov; each value an argument the generic takes,
    numbers (a word for ``by``); ``runs`` an even count of whole positive
    numbers. Overriding a shipped or file preset of the name is allowed.


    .. rdoc begin

    Parameters
    ----------
    name
        The name of the preset: one word.
    generic
        The function it is for: ``"srfac"``, ``"ptstaf"``, ``"erlstf"`` or
        ``"rotcov"``.
    note
        Free text kept with the preset (one line each).
    source
        Free text kept with the preset (one line each).

    Returns
    -------
    ``opsreg()`` and ``opsdel()``: the session's presets as ``opspre()`` lists them,
    invisibly; ``opswr()``: the file, invisibly.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The same preset can be given four ways with the same result: by its values in the
    call (the arguments themselves, or ``pre =`` a named list of them); for one call by
    ``presets =`` (a named list of such lists) and ``pre =`` its name; registered by
    ``opsreg()``; or in a file. In the command line and the other languages, ``pre``
    takes the name or the object of values, ``presets`` an object of named objects and
    ``pfile`` a file (Python keeps a registry of its own, ``crimlab.opsreg()``, passed
    on as ``presets``).

    Errors: ``name`` not one word; ``generic`` not one of the four; no values, or a
    value the generic does not take or that is not numbers (or a word where the
    argument takes text); ``runs`` not an even count of whole positive numbers; for
    ``opsdel()``, a name that is not registered; for ``opswr()``, nothing registered.

    .. rdoc end

    Examples
    --------
    >>> _ = opsreg("our223", "rotcov", runs=[2, 2, 3, 2, 2, 3], len=12)
    >>> rotcov(pre="our223", start=7)["wkh"]
    42.0
    >>> opsdel("our223")
    """
    import re
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9._-]+", name):
        raise ValueError("opsreg: `name` must be one word (letters, digits, . _ -).")
    if generic not in _ARGS:
        raise ValueError("opsreg: `generic` must be one of " + ", ".join(_ARGS) + ".")
    if not vals:
        raise ValueError(f"opsreg: preset {name} must be a named list of values.")
    for a, v in vals.items():
        if a not in _ARGS[generic]:
            raise ValueError(f"opsreg: preset {name}: {generic} takes no argument `{a}` from a preset.")
        xs = v if isinstance(v, (list, tuple)) else [v]
        if a == "by":
            continue
        if not xs or not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in xs):
            raise ValueError(f"opsreg: preset {name}: the value of `{a}` must be numbers.")
        if a == "runs" and (len(xs) % 2 or any(x <= 0 or x != int(x) for x in xs)):
            raise ValueError(f"opsreg: preset {name}: `runs` must be an even number of whole positive "
                             "numbers (on and off runs that close the cycle).")
    _REG[name] = (generic, dict(vals), note, source)
    return dict(_REG)


def opsdel(name: str) -> None:
    """Remove a preset registered by ``opsreg`` (R's ``opsdel()``).


    .. rdoc begin

    Parameters
    ----------
    name
        The name of the preset: one word.

    Returns
    -------
    ``opsreg()`` and ``opsdel()``: the session's presets as ``opspre()`` lists them,
    invisibly; ``opswr()``: the file, invisibly.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The same preset can be given four ways with the same result: by its values in the
    call (the arguments themselves, or ``pre =`` a named list of them); for one call by
    ``presets =`` (a named list of such lists) and ``pre =`` its name; registered by
    ``opsreg()``; or in a file. In the command line and the other languages, ``pre``
    takes the name or the object of values, ``presets`` an object of named objects and
    ``pfile`` a file (Python keeps a registry of its own, ``crimlab.opsreg()``, passed
    on as ``presets``).

    Errors: ``name`` not one word; ``generic`` not one of the four; no values, or a
    value the generic does not take or that is not numbers (or a word where the
    argument takes text); ``runs`` not an even count of whole positive numbers; for
    ``opsdel()``, a name that is not registered; for ``opswr()``, nothing registered.

    .. rdoc end

    """
    if name not in _REG:
        raise ValueError(f"opsdel: no preset {name} is registered in this session.")
    del _REG[name]


def opswr(file: str) -> str:
    """Write this session's presets to a file of the layout ``opspre`` reads

    .. rdoc begin

    Parameters
    ----------
    file
        The file to write.

    Returns
    -------
    ``opsreg()`` and ``opsdel()``: the session's presets as ``opspre()`` lists them,
    invisibly; ``opswr()``: the file, invisibly.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The same preset can be given four ways with the same result: by its values in the
    call (the arguments themselves, or ``pre =`` a named list of them); for one call by
    ``presets =`` (a named list of such lists) and ``pre =`` its name; registered by
    ``opsreg()``; or in a file. In the command line and the other languages, ``pre``
    takes the name or the object of values, ``presets`` an object of named objects and
    ``pfile`` a file (Python keeps a registry of its own, ``crimlab.opsreg()``, passed
    on as ``presets``).

    Errors: ``name`` not one word; ``generic`` not one of the four; no values, or a
    value the generic does not take or that is not numbers (or a word where the
    argument takes text); ``runs`` not an even count of whole positive numbers; for
    ``opsdel()``, a name that is not registered; for ``opswr()``, nothing registered.

    .. rdoc end

    (R's ``opswr()``)."""
    if not _REG:
        raise ValueError("opswr: no preset is registered.")
    lines = ["preset\tgeneric\targ\tvalue\tnote\tsource"]
    for name, (g, vals, note, src) in _REG.items():
        for a, v in vals.items():
            xs = v if isinstance(v, (list, tuple)) else [v]
            val = ",".join(x if isinstance(x, str) else repr(float(x)) for x in xs)
            lines.append("\t".join([name, g, a, val, note, src]))
    with open(file, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return file


def rtpct(x: Any, p: Any = None, tgt: Any = None, grp: Any = None, type: Any = 7,
          level: Any = 0.95, narm: Any = False) -> Any:
    r"""Response-time percentiles and the share within a target.

    The arguments and the result are those of R's ``rtpct()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The times: numbers from 0.
    p
        The probabilities of the percentiles: numbers in (0, 1). Default
        ``c(0.5, 0.9)``.
    tgt
        ``NULL`` (the default: no share is computed), or the target time: one number
        from 0.
    grp
        ``NULL`` (one group), or the group of each time: labels.
    type
        The quantile type of ``stats::quantile()``: 7 or 1 (default 7).
    level
        The level of the intervals: one number in (0, 1) (default 0.95).
    narm
        ``TRUE`` to drop missing times (and their groups' labels). Default ``FALSE``.

    Returns
    -------
    A list of class ``rtpct``: ``tab``, a data frame with a row per group and
    percentile (``grp``, ``p``, ``n``, ``q``, ``lo``, ``hi``, ``l`` and ``u`` the ranks
    of the limits, ``cover``); with ``tgt``, ``tgt``, a data frame with a row per group
    (``grp``, ``n``, ``k``, ``share``, ``lo``, ``hi``); ``type``, ``level``, ``miss``
    (times dropped).

    .. rdoc end

    Notes
    -----
    Percentile of ``quantile`` type 7 or 1; distribution-free interval
    :math:`[x_{(l)}, x_{(u)}]`, :math:`l = Q_B(\alpha/2)`,
    :math:`u = Q_B(1-\alpha/2) + 1`, :math:`B \sim \mathrm{Bin}(n, p)`, exact
    coverage :math:`F_B(u-1) - F_B(l-1)` (one-sided when :math:`l = 0` or
    :math:`u > n`); share within ``tgt`` with the Clopper-Pearson interval.


    .. rdoc begin

    From the R help page:

    **Setting and estimators**

    In a group, :math:`n` times :math:`x_1, \dots, x_n`, taken as a sample from a
    distribution :math:`F`, with order statistics :math:`x_{(1)} \le \dots \le x_{(n)}`.
    The estimate of the :math:`p` quantile :math:`\xi_p` is R's ``quantile()`` of
    ``type`` 7 (the default: :math:`(1 - g) x_{(j)} + g\, x_{(j+1)}` with
    :math:`j + g = 1 + (n - 1)p`) or 1 (the nearest rank :math:`x_{(\lceil np \rceil)}`, the
    usual "90th percentile" of a dispatch report).

    **Interval**

    For a continuous :math:`F`, the number :math:`B` of observations below
    :math:`\xi_p` is binomial :math:`(n, p)`, so
    :math:`P(x_{(l)} \le \xi_p \le x_{(u)}) = P(l \le B \le u - 1)`. With :math:`l = Q_B(\alpha/2)`
    and :math:`u = Q_B(1 - \alpha/2) + 1` (binomial quantiles),

    .. math::

       \mathrm{cover} = F_B(u - 1) - F_B(l - 1) \ge 1 - \alpha,

    the exact coverage, reported in ``cover``. When :math:`l = 0` there is no lower order
    statistic (``lo`` is ``NA``, the interval is one-sided), and when :math:`u > n` no
    upper one (``hi`` is ``NA``): a sample too small for a two-sided interval at that
    level. With ties the coverage is at least ``cover`` (Hahn and Meeker 1991 give the
    construction).

    The share within the target :math:`\tau` is :math:`\hat\pi = k/n`,
    :math:`k = \#\{x_i \le \tau\}`, with the Clopper-Pearson interval
    :math:`[B(\alpha/2; k, n - k + 1), B(1 - \alpha/2; k + 1, n - k)]` (0 and 1 at :math:`k = 0` and
    :math:`k = n`).

    **Assumptions**

    The times are independent draws from one distribution in each group: a sample of
    the period, not a census that would need no interval. A mixture of priorities,
    shifts or districts is a different distribution from each of its parts: give them
    as groups. Times recorded in whole minutes are ties (the interval stays valid,
    conservatively).

    Errors: ``x`` not numeric or below 0; a missing time without ``narm``; ``grp`` not
    one label per time; ``p`` not in (0, 1); ``tgt`` not one number from 0; ``type``
    not 1 or 7; ``level`` outside (0, 1); a group without times.

    **References**

    Hahn, G. J. and Meeker, W. Q. (1991). *Statistical Intervals: A Guide for
    Practitioners*. Wiley, New York.

    Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits
    illustrated in the case of the binomial. *Biometrika*, 26(4), 404-413.
    `https://doi.org/10.1093/biomet/26.4.404
    <https://doi.org/10.1093/biomet/26.4.404>`__

    .. rdoc end

    Examples
    --------
    >>> r = rtpct([3, 5, 6, 7, 7.5, 8, 9, 12, 4, 6.5], p=[0.5], tgt=7)
    >>> r["tgt"]["k"]
    [6.0]
    """
    return jcall("rtpct", x=x, p=p, tgt=tgt, grp=grp, type=type, level=level, narm=narm)


def hwfc(y: Any, per: Any, type: Any = "additive", h: Any = None, alpha: Any = None,
         beta: Any = None, gamma: Any = None, trend: Any = True, level: Any = 0.95,
         nsim: Any = 2000, seed: Any = 42) -> Any:
    r"""Holt-Winters forecasts of calls and incidents, with intervals.

    The arguments and the result are those of R's ``hwfc()``.


    .. rdoc begin

    Parameters
    ----------
    y
        The series: numbers, oldest first.
    per
        The period of the season (24 for hours in a day, 168 for hours in a week, 52
        for weeks in a year): one whole number from 2.
    type
        ``"additive"`` (the default) or ``"multiplicative"``.
    h
        The steps to forecast: one whole number from 1, for ``hwfc()``. Default
        ``per``.
    alpha
        ``NULL`` (estimated) or the smoothing parameter of the level, trend and season:
        one number in [0, 1] (``alpha`` above 0).
    beta
        ``NULL`` (estimated) or the smoothing parameter of the level, trend and season:
        one number in [0, 1] (``alpha`` above 0).
    gamma
        ``NULL`` (estimated) or the smoothing parameter of the level, trend and season:
        one number in [0, 1] (``alpha`` above 0).
    trend
        ``TRUE`` (the default) for a trend term, ``FALSE`` without.
    level
        The level of the prediction intervals. Default ``0.95``.
    nsim
        The simulated paths of the multiplicative intervals: one whole number from 10
        to 1e6. Default ``2000``.
    seed
        The seed of those paths: one whole number (R's generator; the caller's random
        stream is left as it was). Default ``42``.

    Returns
    -------
    A list of class ``hwfc``: ``fc``, a data frame (``h``, ``fit``, ``lo``, ``hi``);
    ``y``, the series; ``fit`` and ``res``, the one-step forecasts and errors for
    :math:`t = m + 1, \dots, n`; ``coef`` (``a``, ``b``, then the seasonal values ``s1`` to
    ``sm``); ``par`` (``alpha``, ``beta``, ``gamma``); ``sse``; ``sigma2``; ``conv``;
    ``type``, ``per``, ``level``.

    .. rdoc end

    Notes
    -----
    Additive recursion :math:`\hat y_t = \ell_{t-1} + b_{t-1} + s_{t-m}`,
    :math:`\ell_t = \alpha(y_t - s_{t-m}) + (1-\alpha)(\ell_{t-1}+b_{t-1})`,
    :math:`b_t = \beta(\ell_t-\ell_{t-1}) + (1-\beta)b_{t-1}`,
    :math:`s_t = \gamma(y_t-\ell_t) + (1-\gamma)s_{t-m}` (multiplicative with
    ratios), start values as ``stats::HoltWinters``; free parameters by
    Nelder-Mead on the logit scale minimising the one-step SSE; additive
    interval :math:`\pm z\hat\sigma\sqrt{1+\sum_{j<h}\psi_j^2}`,
    :math:`\psi_j = \alpha(1+j\beta)+\gamma(1-\alpha)1\{j \bmod m = 0\}`;
    multiplicative intervals: quantiles of ``nsim`` paths simulated from the
    fitted recursion with normal one-step errors, R's generator from
    ``seed`` (the same draws as R).


    .. rdoc begin

    From the R help page:

    **Model and recursion**

    Series :math:`y_1, \dots, y_n` with period :math:`m` (``per``). Additive form, for
    :math:`t > m`:

    .. math::

       \begin{aligned} \hat y_t &= \ell_{t-1} + b_{t-1} + s_{t-m},\\ \ell_t &= \alpha (y_t - s_{t-m}) + (1 - \alpha)(\ell_{t-1} + b_{t-1}),\\ b_t &= \beta(\ell_t - \ell_{t-1}) + (1 - \beta) b_{t-1},\\ s_t &= \gamma (y_t - \ell_t) + (1 - \gamma) s_{t-m}; \end{aligned}

    multiplicative form: :math:`\hat y_t = (\ell_{t-1} + b_{t-1}) s_{t-m}`, with
    :math:`y_t / s_{t-m}` and :math:`y_t / \ell_t` in place of the differences. Without a
    trend (``trend = FALSE``) :math:`b \equiv 0`. Start values as ``stats::HoltWinters()``
    takes them: the classical decomposition (``stats::decompose()``) of the first two
    periods gives the seasonal figure :math:`s_1, \dots, s_m` and a centred
    moving-average trend, whose least-squares line on :math:`1, 2, \dots` gives
    :math:`\ell_m` (intercept) and :math:`b_m` (slope); the recursion runs from
    :math:`t = m + 1`. The criterion is :math:`\mathrm{SSE} = \sum_{t>m} (y_t - \hat y_t)^2`.

    **Estimation**

    Parameters given as numbers in [0, 1] are fixed; those left ``NULL`` are found by
    minimising the SSE over :math:`(0, 1)` on the logit scale with the Nelder-Mead
    simplex (reflection 1, expansion 2, contraction 1/2, shrink 1/2; start at
    :math:`(0.3, 0.1, 0.1)`, initial steps of 1 on the logit scale; stop when the SSE
    values of the simplex differ by less than :math:`10^{-10}` relative, or after 2,000
    evaluations, ``conv`` then ``FALSE``). The SSE surface can have several minima;
    ``stats::HoltWinters()`` uses L-BFGS-B from the same start and may stop at a
    different one.

    **Forecasts and intervals**

    From the last level :math:`a`, trend :math:`b` and seasonal values the forecast
    :math:`h` steps ahead is :math:`a + h b + s_{n-m+1+(h-1) \bmod m}` (times the seasonal
    value in the multiplicative form). With :math:`\hat\sigma^2` the variance
    (denominator :math:`n - m - 1`) of the one-step errors and
    :math:`\psi_j = \alpha(1 + j\beta) + \gamma(1 - \alpha) 1\{j \bmod m = 0\}`, the additive
    interval is

    .. math::

       \hat y_{n+h} \pm z_{(1+\mathrm{level})/2}\, \hat\sigma \sqrt{1 + \sum_{j=1}^{h-1} \psi_j^2},

    as ``predict.HoltWinters()`` computes it (the variance of the additive model in its
    error-correction form). The multiplicative form has no such closed form (Hyndman
    and Athanasopoulos: "for a few ETS models, there are no known formulas for
    prediction intervals", and their software "uses simulated future sample paths and
    computes prediction intervals from the percentiles of these simulated future
    paths"): its limits are the :math:`(1 \mp \mathrm{level})/2` quantiles (type 7) of
    ``nsim`` paths simulated from the fitted recursion itself, each step's value
    :math:`y_{n+k} = (\ell + b) s + \hat\sigma z_k` with :math:`z_k` independent standard
    normal (drawn with R's generator from ``seed``, path by path), the states then
    updated by the recursion as for data. ``predict.HoltWinters()`` gives an
    approximation there whose seasonal index is off by one place (it divides by the
    trend coefficient where the season wraps), which is not reproduced. Both intervals
    ignore the uncertainty of the estimated parameters and start values and treat the
    errors as normal: for small counts, prefer ``nbreg()`` or ``sarfc()``.

    **Assumptions**

    The smoothing recursion is taken as the model: one-step errors independent, normal,
    with constant variance (additive form) and the season of fixed length ``per``.
    Counts of a few events an hour are not normal; the intervals then misstate their
    level. Estimated parameters and start values are treated as known.

    Errors: ``nsim`` not a whole number from 10 to 1e6; ``seed`` not a whole number;
    ``y`` not finite numbers, or (multiplicative) with a 0; ``per`` not a whole number
    from 2; fewer than :math:`2m + 2` values; ``h`` not a whole number from 1; ``alpha``
    not in (0, 1], ``beta``, ``gamma`` not in [0, 1]; ``level`` outside (0, 1).

    **References**

    Winters, P. R. (1960). Forecasting sales by exponentially weighted moving averages.
    *Management Science*, 6(3), 324-342. `https://doi.org/10.1287/mnsc.6.3.324
    <https://doi.org/10.1287/mnsc.6.3.324>`__

    Hyndman, R. J. and Athanasopoulos, G. *Forecasting: Principles and Practice*, 3rd
    edition. OTexts. `https://otexts.com/fpp3/ <https://otexts.com/fpp3/>`__, section
    "Forecasting with ETS models".

    Holt, C. C. (2004). Forecasting seasonals and trends by exponentially weighted
    moving averages. *International Journal of Forecasting*, 20(1), 5-10.
    `https://doi.org/10.1016/j.ijforecast.2003.09.015
    <https://doi.org/10.1016/j.ijforecast.2003.09.015>`__

    .. rdoc end

    Examples
    --------
    >>> r = hwfc([10, 20, 30, 12, 22, 31, 11, 21, 33, 13, 23, 32], per=3, h=2, alpha=0.5, beta=0.1, gamma=0.2)
    >>> [round(v, 4) for v in r["fc"]["fit"]]
    [13.9798, 23.9937]
    """
    return jcall("hwfc", y=y, per=per, type=type, h=h, alpha=alpha, beta=beta, gamma=gamma,
                 trend=trend, level=level, nsim=nsim, seed=seed)


def fcacc(y: Any, f: Any, ins: Any = None, per: Any = 1, lo: Any = None, hi: Any = None,
          level: Any = 0.95, q: Any = None, tau: Any = None) -> Any:
    r"""Accuracy of forecasts: errors, scaled errors, intervals and quantiles.

    The arguments and the result are those of R's ``fcacc()``.


    .. rdoc begin

    Parameters
    ----------
    y
        The actual values: numbers.
    f
        The point forecasts: numbers, one per value of ``y``.
    ins
        ``NULL``, or the training series of the forecast, for MASE.
    per
        The seasonal period of the naive scale: one whole number from 1. Default ``1``.
    lo
        ``NULL``, or the limits of prediction intervals.
    hi
        ``NULL``, or the limits of prediction intervals.
    level
        The nominal level of the intervals. Default ``0.95``.
    q
        ``NULL``, or quantile forecasts: a matrix with a row per value of ``y`` and a
        column per ``tau`` (a vector for one ``tau``).
    tau
        The probabilities of the columns of ``q``: numbers in (0, 1), required with
        ``q``. ``NULL``, the default, is read only without ``q``.

    Returns
    -------
    A list of class ``fcacc``: ``acc``, a one-row data frame (``n``, ``me``, ``mae``,
    ``rmse``, ``mape``, ``nzero``, ``mase``, ``NA`` without ``ins``); with intervals
    ``int`` (``level``, ``cover``, ``width``, ``score``); with quantiles ``pin``
    (``tau``, ``loss``); ``scale``, the MASE denominator (``NA`` without ``ins``).

    .. rdoc end

    Notes
    -----
    ME, MAE, RMSE, MAPE (over :math:`y \ne 0`); MASE = MAE over the mean
    absolute lag-``per`` difference of ``ins`` (Hyndman and Koehler 2006);
    interval coverage and score
    :math:`(u-l) + \tfrac{2}{\alpha}(l-y)1\{y<l\} + \tfrac{2}{\alpha}(y-u)1\{y>u\}`
    (Gneiting and Raftery 2007); pinball loss
    :math:`(y-q)(\tau - 1\{y<q\})` (Koenker and Bassett 1978).


    .. rdoc begin

    From the R help page:

    **Measures**

    Actual values :math:`y_1, \dots, y_n`, point forecasts :math:`f_t`, errors
    :math:`e_t = y_t - f_t`:

    .. math::

       \mathrm{ME} = \bar e, \quad \mathrm{MAE} = \overline{|e|}, \quad \mathrm{RMSE} = \sqrt{\overline{e^2}}, \quad \mathrm{MAPE} = 100\, \overline{|e_t / y_t|}_{y_t \ne 0},

    (MAPE leaves out the actual values of 0 and says how many, ``nzero``). With a
    training series :math:`x_1, \dots, x_N` (``ins``) and period :math:`m` (``per``; 1
    for the naive forecast),

    .. math::

       \mathrm{MASE} = \mathrm{MAE} \Big/ \frac{1}{N - m} \sum_{t=m+1}^{N} |x_t - x_{t-m}|,

    below 1 when the forecast beats the in-sample seasonal naive forecast (Hyndman and
    Koehler 2006). For intervals :math:`[l_t, u_t]` of nominal level :math:`1 - \alpha`
    (``level``), the coverage is the share with :math:`l_t \le y_t \le u_t` and the
    interval score is the mean of

    .. math::

       S_\alpha = (u - l) + \frac{2}{\alpha}(l - y) 1\{y < l\} + \frac{2}{\alpha}(y - u) 1\{y > u\},

    a proper scoring rule (Gneiting and Raftery 2007), lower being better. For quantile
    forecasts :math:`q_{t,\tau}` the pinball (check) loss is the mean of
    :math:`(y_t - q_{t,\tau})(\tau - 1\{y_t < q_{t,\tau}\})`, the loss whose expectation the
    :math:`\tau` quantile minimises (Koenker and Bassett 1978).

    **Assumptions and use**

    Scores of one forecast origin are noisy; ``fcroll()`` collects them over many
    origins and horizons. Compare methods on the same actual values. No test of a
    difference between methods is made here.

    Errors: ``y`` or ``f`` not finite numbers or of different lengths; ``ins`` not
    finite numbers longer than ``per``, or a constant series at lag ``per`` (a scale of
    0); ``per`` not a whole number from 1; ``lo`` and ``hi`` not both given, of the
    length of ``y``, with ``lo`` above ``hi``; ``q`` not a matrix (or vector) of one
    row per value of ``y`` and one column per ``tau``; ``tau`` not in (0, 1); ``level``
    outside (0, 1).

    **References**

    Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of forecast
    accuracy. *International Journal of Forecasting*, 22(4), 679-688.
    `https://doi.org/10.1016/j.ijforecast.2006.03.001
    <https://doi.org/10.1016/j.ijforecast.2006.03.001>`__

    Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules, prediction,
    and estimation. *Journal of the American Statistical Association*, 102(477),
    359-378. `https://doi.org/10.1198/016214506000001437
    <https://doi.org/10.1198/016214506000001437>`__

    Koenker, R. and Bassett, G. (1978). Regression quantiles. *Econometrica*, 46(1),
    33-50. `https://doi.org/10.2307/1913643 <https://doi.org/10.2307/1913643>`__

    .. rdoc end

    Examples
    --------
    >>> r = fcacc([10, 12, 0, 8], [11, 10, 1, 8], ins=[5, 7, 6, 9, 8], per=2)
    >>> r["acc"]["mase"]
    [0.6]
    """
    return jcall("fcacc", y=y, f=f, ins=ins, per=per, lo=lo, hi=hi, level=level, q=q, tau=tau)


def fcroll(y: Any, per: Any, h: Any = None, mthd: Any = None, n0: Any = None,
           step: Any = 1) -> Any:
    r"""Rolling-origin backtest of demand forecasts.

    The arguments and the result are those of R's ``fcroll()``.


    .. rdoc begin

    Parameters
    ----------
    y
        The series: numbers, oldest first.
    per
        The seasonal period: one whole number from 1.
    h
        The largest horizon: one whole number from 1. Default ``per``.
    mthd
        The methods: any of ``"naive"``, ``"snaive"``, ``"smean"``, ``"drift"``,
        ``"hw"``. Default all five.
    n0
        ``NULL`` (:math:`2m + 2`, or :math:`m + 1` without ``"hw"``) or the first origin:
        one whole number.
    step
        The step between origins: one whole number from 1. Default ``1``.

    Returns
    -------
    A list of class ``fcroll``: ``tab``, a data frame with a row per method and horizon
    (``mthd``, ``h``, ``n`` origins scored, ``me``, ``mae``, ``rmse``, ``mase``);
    ``all``, one row per method over all horizons; ``orig``, the origins; ``per``.

    .. rdoc end

    Notes
    -----
    Origins :math:`T = n_0, n_0+s, \dots < n`; from each, forecasts
    :math:`k = 1..\min(h, n-T)` by naive (:math:`y_T`), seasonal naive
    (:math:`y_{T+k-m\lceil k/m\rceil}`), seasonal mean, drift
    (:math:`y_T + k(y_T-y_1)/(T-1)`) and additive Holt-Winters (``hwfc``),
    scored by ME, MAE, RMSE and :math:`\overline{|e|/d_T}` with :math:`d_T`
    the mean absolute seasonal difference up to :math:`T` (Tashman 2000).


    .. rdoc begin

    From the R help page:

    **Design**

    Series :math:`y_1, \dots, y_n`, period :math:`m` (``per``). Origins
    :math:`T = n_0, n_0 + s, n_0 + 2s, \dots < n` (``n0``, ``step``); from origin :math:`T`,
    forecasts :math:`\hat y_{T+k \mid T}` for :math:`k = 1, \dots, \min(h, n - T)`, each from
    :math:`y_1, \dots, y_T` only (Tashman 2000). The methods:

    - *``naive``*: :math:`y_T`.
    - *``snaive``*: :math:`y_{T + k - m\lceil k/m \rceil}`, the value one season back.
    - *``smean``*: the mean of :math:`y_t`, :math:`t \le T`, at the same position :math:`t \equiv T + k \pmod m` of the season.
    - *``drift``*: :math:`y_T + k (y_T - y_1)/(T - 1)`.
    - *``hw``*: ``hwfc()``, additive, parameters estimated afresh at each origin (needs :math:`T \ge 2m + 2`).

    For method :math:`M` and horizon :math:`k`, over the origins with an actual value
    at :math:`T + k`, the scores are the mean error, MAE, RMSE and the mean scaled
    absolute error :math:`\overline{|e| / d_T}` with :math:`d_T` the mean absolute
    seasonal difference of the series up to :math:`T` (the MASE scale of ``fcacc()`` at
    each origin; :math:`d_T = 0` leaves that origin out of ``mase``). ``all`` gives the
    same over all horizons.

    **Assumptions**

    The scores describe this series over this period; they are averages over
    overlapping windows (errors from neighbouring origins are correlated), so no
    standard errors are given. The Holt-Winters method takes one parameter search per
    origin: use ``step`` to keep the number of origins modest on long hourly series.

    Errors: ``y`` not finite numbers; ``per``, ``h``, ``step`` not whole numbers from 1
    (``per`` from 2 with ``"hw"``); ``n0`` not a whole number from 2 (from :math:`2m + 2`
    with ``"hw"``) below :math:`n`; ``mthd`` not among the methods.

    **References**

    Tashman, L. J. (2000). Out-of-sample tests of forecasting accuracy: an analysis and
    review. *International Journal of Forecasting*, 16(4), 437-450.
    `https://doi.org/10.1016/S0169-2070(00)00065-0
    <https://doi.org/10.1016/S0169-2070(00)00065-0>`__

    Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of forecast
    accuracy. *International Journal of Forecasting*, 22(4), 679-688.
    `https://doi.org/10.1016/j.ijforecast.2006.03.001
    <https://doi.org/10.1016/j.ijforecast.2006.03.001>`__

    .. rdoc end

    Examples
    --------
    >>> r = fcroll([3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8], per=3, h=2, mthd=["naive"], n0=6, step=2)
    >>> r["orig"]
    [6.0, 8.0, 10.0]
    """
    return jcall("fcroll", y=y, per=per, h=h, mthd=mthd, n0=n0, step=step)


def trfx(aadt: Any = None, len: Any = None, year: Any = None, days: Any = 365, dhv: Any = None,
         dsplit: Any = None, trk: Any = None, sadt: Any = None, sawdt: Any = None, wadt: Any = None,
         n: Any = None, yrs: Any = 1, tev: Any = None) -> Any:
    r"""Traffic exposure, design volumes and collision rates of road sections.

    The arguments and the result are those of R's ``trfx()``.


    .. rdoc begin

    Parameters
    ----------
    aadt
        Average annual daily traffic: numbers from 0 (or ``NA``). Default ``NULL``:
        needed with ``len`` unless ``tev`` is given.
    len
        Section length in km: numbers from 0 (default ``NULL``, as ``aadt``).
    year
        ``NULL`` (default; ``days`` days in every year), or the year of each row (leap
        years have 366 days).
    days
        The days of a year without ``year``: one number (default 365).
    dhv
        ``NULL`` (default; their columns are left out), or the DHV percentage, the
        design-hour directional split percentage and the truck percentage of each row.
    dsplit
        ``NULL`` (default; their columns are left out), or the DHV percentage, the
        design-hour directional split percentage and the truck percentage of each row.
    trk
        ``NULL`` (default; their columns are left out), or the DHV percentage, the
        design-hour directional split percentage and the truck percentage of each row.
    sadt
        ``NULL`` (default; their ratios are left out), or the seasonal volumes of each
        row.
    sawdt
        ``NULL`` (default; their ratios are left out), or the seasonal volumes of each
        row.
    wadt
        ``NULL`` (default; their ratios are left out), or the seasonal volumes of each
        row.
    n
        ``NULL`` (default; no rate), or the collisions of each row over ``yrs`` years.
    yrs
        The years the collisions cover: one positive number (default 1).
    tev
        ``NULL`` (default; road sections), or the total entering vehicles per day of
        each intersection (in place of ``aadt`` and ``len``).

    Returns
    -------
    A data frame with a row per section: for sections ``vkt``, ``mvkm``, and with the
    optional inputs ``dhvv``, ``ddhv``, ``aadtt``, ``rsadt``, ``rsawdt``, ``rwadt``,
    ``rate``; for intersections ``mev`` and ``rate``.

    .. rdoc end

    Notes
    -----
    :math:`\mathrm{VKT} = A L D` (AADT, km, days: 366 in leap years given
    ``year``), MVKM = VKT/1e6 (MTO metadata); DHV :math:`= K A`,
    DDHV :math:`= K D A` with the percentages over 100; AADTT
    :math:`= A T/100`; seasonal ratios; rate :math:`n/(y\,\mathrm{MVKM})`;
    intersections: MEV :math:`= \mathrm{TEV}\,y\,365/10^6`, rate
    :math:`n/\mathrm{MEV}` (HSM eq. 4-2, 4-3).

    .. rdoc begin

    From the R help page:

    **Definitions**

    For section :math:`i` with average annual daily traffic :math:`A_i` (two-way, 1
    January to 31 December), length :math:`L_i` km and :math:`D_i` days in the year
    (366 in a leap year when ``year`` is given, else ``days``):

    .. math::

       \mathrm{VKT}_i = A_i L_i D_i, \qquad \mathrm{MVKM}_i = \mathrm{VKT}_i / 10^6,

    as the MTO metadata defines the exposure of its collision rate (collisions per
    MVKM). The design hour volume is :math:`\mathrm{DHV} = K A` with :math:`K` the DHV
    percentage over 100 (the 30th highest hourly volume of the year as a share of
    AADT), the directional design hour volume :math:`\mathrm{DDHV} = K D A` with :math:`D`
    the design-hour directional split over 100 (the peak direction's share of the
    design hour; MTO: "must not be applied to AADT"), the truck volume
    :math:`\mathrm{AADTT} = A\,T/100` with :math:`T` the truck percentage, and the
    seasonal ratios SADT/AADT, SAWDT/AADT and WADT/AADT. With :math:`n_i` collisions
    over :math:`y` years (``yrs``), the rate is :math:`n_i / (y\,\mathrm{MVKM}_i)`. For
    an intersection with total entering vehicles per day :math:`\mathrm{TEV}_i`
    (``tev``, in place of ``aadt`` and ``len``),
    :math:`\mathrm{MEV}_i = \mathrm{TEV}_i\, y\, 365 / 10^6` and the rate is
    :math:`n_i / \mathrm{MEV}_i` (Highway Safety Manual, chapter 4, equations 4-2 and
    4-3, where the 365 days are fixed).

    **Assumptions**

    AADT is an estimate: MTO counts about a third of its sections each year and trends
    the others (``count`` of ``mtord()``), so exposures of trended years carry that
    error, which no interval here includes. The rate assumes collisions proportional to
    exposure; they are not (rates fall with volume on many roads), so compare rates of
    sections of similar volume and type, or use ``ebsafe()`` with a safety performance
    function. Intervals for rates come from ``grprr()`` with ``n`` the collisions and
    the exposure ``mvkm`` (times ``yrs``).

    Errors: an argument not numeric or below 0 (missing values are allowed and
    propagate, as ``N/A`` in the MTO file does); neither ``aadt`` with ``len`` nor
    ``tev``, or both; lengths that differ; ``days`` not in [1, 366]; ``yrs`` not
    positive; ``year`` not whole numbers.

    **References**

    Ontario Ministry of Transportation (2022). *Average Annual Daily Traffic (AADT):
    Metadata for the Provincial Volumes Report*, version 2.0.

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, chapter 4 (network screening). AASHTO, Washington, DC.
    Equations 4-2 and 4-3 (and 4-8, 4-9).

    .. rdoc end

    """
    return jcall("trfx", aadt=aadt, len=len, year=year, days=days, dhv=dhv, dsplit=dsplit,
                 trk=trk, sadt=sadt, sawdt=sawdt, wadt=wadt, n=n, yrs=yrs, tev=tev)


def crtrt(n: Any, expo: Any, grp: Any = None, level: Any = 0.95, p: Any = None) -> Any:
    r"""Critical crash rate (HSM network screening).

    :math:`R_a = \sum n/\sum M` per population, :math:`R_c = R_a +
    P\sqrt{R_a/M} + 1/(2M)`, :math:`P` = ``qnorm(level)`` or ``p``; flag
    :math:`n/M > R_c`. The arguments and result are those of R's ``crtrt()``.

    .. rdoc begin

    Parameters
    ----------
    n
        The collisions of each site: numbers from 0.
    expo
        The exposure of each site (MEV or MVKM): positive numbers.
    grp
        ``NULL`` (one population), or the reference population of each site: labels.
    level
        The one-sided confidence level of :math:`P`. Default ``0.95``.
    p
        ``NULL``, or :math:`P` itself: one positive number (then ``level`` is not
        used).

    Returns
    -------
    A data frame of class ``crtrt`` with a row per site: ``grp``, ``n``, ``expo``,
    ``rate``, ``ra``, ``rc``, ``flag``, ``ratio`` (``rate / rc``) and ``rel``
    (``rate / ra``: the crash rate method of Lord, Qin and Geedipally (2021, section
    8.2.2) flags sites above twice the reference rate, ``rel > 2``).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Method**

    Sites :math:`i` in a reference population (sites of one type: signalised
    intersections, two-lane rural segments), collisions :math:`n_i` and exposure
    :math:`M_i` (million entering vehicles, or million vehicle-kilometres, from
    ``trfx()``). The observed rate is :math:`R_i = n_i / M_i`, the population's average
    rate

    .. math::

       R_a = \frac{\sum_i M_i R_i}{\sum_i M_i} = \frac{\sum_i n_i}{\sum_i M_i}

    (the HSM weights by entering vehicles per day, which is the same when all sites
    cover the same years), and the critical rate

    .. math::

       R_{c,i} = R_a + P \sqrt{R_a / M_i} + \frac{1}{2 M_i},

    with :math:`P` the one-sided standard normal quantile of the confidence level
    (``level``: :math:`P` = 1.036, 1.282, 1.645, 2.326 and 2.576 at 85, 90, 95, 99 and
    99.5 per cent, the values of HSM exhibit 4-46 from the PIARC Road Safety Manual,
    2003, are ``qnorm(level)`` rounded); a site with :math:`R_i > R_{c,i}` is flagged.
    The term :math:`P\sqrt{R_a/M_i}` is the normal approximation to a Poisson count of
    mean :math:`R_a M_i`, and :math:`1/(2M_i)` its continuity correction. Worked case of
    the HSM: :math:`R_a = 1.03`, MEV = 24.1 at 95 per cent, for which the HSM prints
    :math:`R_c = 1.40` (p. 4-39); the formula gives 1.391, the printed value carrying the
    rounding of its intermediate steps. The default level, 0.95, is the one the HSM's
    worked case uses; ``p`` gives :math:`P` directly.

    **Assumptions**

    Collisions at each site are Poisson with mean proportional to exposure at the
    population's rate; the flag is a screening rule, not a test with a stated error
    rate over many sites (no multiplicity correction), and regression to the mean makes
    sites flagged on a high year look better afterwards whatever is done: confirm with
    ``ebsafe()``.

    The critical rate is an upper control limit: :math:`R_{c,i} > R_a` needs
    :math:`P \ge 0`, so ``level`` must be above 0.5 (usual values 0.90, 0.95 and 0.99,
    with :math:`P` = 1.282, 1.645 and 2.326).

    Errors: ``n`` or ``expo`` not numbers from 0 (``expo`` positive), of different
    lengths; ``grp`` not one label per site; ``level`` outside (0.5, 1); ``p`` not
    positive; a population without exposure.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Cambridge, MA. ISBN 978-0-12-816818-9 (sections 8.2.2 and
    8.2.3, equations 8.1 to 8.3, exercise 8.3).

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, chapter 4 (network screening), section 4.4.2.5.
    AASHTO, Washington, DC. Chapter 4, equations 4-10 and 4-11 and exhibit 4-46, sample
    problem pp. 4-36 to 4-39.

    .. rdoc end

    """
    return jcall("crtrt", n=n, expo=expo, grp=grp, level=level, p=p)


def ebsafe(obs: Any, pred: Any, k: Any, site: Any = None, year: Any = None, after: Any = None,
           level: Any = 0.95) -> Any:
    r"""Empirical Bayes safety: expected collisions and before-after effects.

    :math:`w = 1/(1+kP)`, :math:`N = wP + (1-w)X`, :math:`\mathrm{Var} =
    (1-w)N`; HSM yearly form :math:`N_Y = (wP_1 + (1-w)X/\sum C)C_Y`;
    before-after :math:`\lambda = \sum r_i N_{iB}`, :math:`V = \sum
    \lambda_i r_i(1-w_i)`, :math:`\theta = (\pi/\lambda)/(1+V/\lambda^2)`,
    :math:`\mathrm{SD} = \sqrt{\theta^2(1/\pi+V/\lambda^2)}/(1+V/\lambda^2)`
    (Hauer et al. 2002). The arguments and result are those of R's
    ``ebsafe()``.

    .. rdoc begin

    Parameters
    ----------
    obs
        The observed collisions of each row (a site and year).
    pred
        The collisions the SPF predicts for each row.
    k
        The overdispersion parameter of the SPF: one number from 0, or one per row
        (constant within a site).
    site
        ``NULL`` (each row a site), or the site of each row: labels.
    year
        ``NULL`` (rows in time order within a site), or the year of each row.
    after
        ``NULL``, or ``TRUE`` for the rows of the after period. With ``NULL``, the
        default, every row is in one period and no before-after evaluation is made.
    level
        The level of the interval of :math:`\theta`. Default ``0.95``.

    Returns
    -------
    A list of class ``ebsafe``: ``tab``, a data frame with a row per site (``site``,
    ``pred``, ``obs``, ``w``, ``eb``, ``var``, ``last``, ``vlast``, ``excess``, of the
    before period when ``after`` is given, and then ``pa``, ``xa``, ``lam``, ``vlam``);
    with ``after`` also ``theta``, ``sd``, ``lo``, ``hi``, ``chg``, ``lam``, ``vlam``,
    ``pi``; ``level``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Expected collisions**

    Site :math:`i`, years :math:`t = 1, \dots, Y`, observed :math:`X_{it}`, predicted
    :math:`P_{it}` (from a safety performance function, SPF, with overdispersion
    parameter :math:`k` of its negative binomial model:
    :math:`\mathrm{Var} = \mu + k\mu^2`). With :math:`P_i = \sum_t P_{it}` and
    :math:`X_i = \sum_t X_{it}`,

    .. math::

       w_i = \frac{1}{1 + k P_i}, \qquad N_i = w_i P_i + (1 - w_i) X_i, \qquad \mathrm{Var}(N_i) = (1 - w_i) N_i,

    the mean and variance of the gamma posterior of the site's mean over the period
    (HSM equations C-8, C-9 and 4-26; Lord, Qin and Geedipally 2021, section 7.4.1,
    equations 7.20 to 7.22). The final-year estimate follows the HSM's yearly form
    (equations 4-25 to 4-32): :math:`C_t = P_{it}/P_{i1}`,
    :math:`N_{i1} = w_i P_{i1} + (1 - w_i) X_i / \sum_t C_t`, :math:`N_{iY} = N_{i1} C_Y`, with
    :math:`\mathrm{Var}(N_{iY}) = N_{iY} (1 - w_i) C_Y / \sum_t C_t`; note
    :math:`N_{i1}\sum_t C_t = N_i`. The excess :math:`N_i - P_i` ranks sites by how far they
    are above sites like them.

    **Before-after evaluation**

    Rows marked ``after`` belong to the after period. For each treated site the EB
    estimate of the before period :math:`N_{iB}` is carried to the after period by the
    ratio of predictions :math:`r_i = P_{iA} / P_{iB}`: :math:`\lambda_i = r_i N_{iB}`,
    :math:`\mathrm{Var}( \lambda_i) = r_i^2 (1 - w_i) N_{iB} = \lambda_i r_i (1 - w_i)`, the
    collisions expected after had nothing been done; :math:`\pi = \sum_i X_{iA}` is what
    was observed. With :math:`\lambda = \sum_i \lambda_i` and
    :math:`V = \sum_i \mathrm{Var}(\lambda_i)`,

    .. math::

       \hat\theta = \frac{\pi / \lambda}{1 + V/\lambda^2}, \qquad \mathrm{Var}(\hat\theta) = \frac{(\pi/\lambda)^2 (1/\pi + V/\lambda^2)}{(1 + V/\lambda^2)^2},

    the index of effectiveness (an odds ratio; below 1: fewer collisions than expected)
    and its variance with :math:`\mathrm{Var}(\pi)` estimated by :math:`\pi` (Poisson),
    as the Highway Safety Manual's EB before/after procedure computes them (chapter 9
    and appendix 9A: equations 9A.1-1 to 9A.1-13; the variance carries the unadjusted
    ratio :math:`\pi/\lambda`, its :math:`OR'`). ``sd`` is its square root, the
    interval :math:`\hat\theta \pm z\,\mathrm{SD}` (normal approximation), and ``chg`` is
    :math:`100(1 - \hat\theta)` per cent fewer collisions (the manual's "safety
    effectiveness"). The manual's sample problem (section 9.10, 13 passing-lane sites:
    :math:`\hat\theta = 0.695`, SE 0.138, 30.5 per cent) is reproduced in the tests.

    **Algorithm**

    For each site, over its before rows sorted by year: the sums :math:`P_i` and
    :math:`X_i`, the weight :math:`w_i`, the estimate :math:`N_i` and its variance, and
    the final-year estimate; with ``after``, the after sums, :math:`r_i`,
    :math:`\lambda_i` and its variance. Then the sums over the sites,
    :math:`\hat\theta` and its variance. Closed forms.

    **Assumptions**

    The SPF is calibrated to sites like these (same type, region, years) and its
    :math:`k` is right; the predictions carry the effect of traffic changes between
    periods; the treated sites were not chosen for a reason the SPF does not see beyond
    their counts (which EB handles); collisions are independent across sites. No
    comparison group is used (a trend in reporting would be credited to the treatment).

    Errors: ``obs`` or ``pred`` not numbers from 0 (``pred`` positive) of one length;
    ``k`` not numbers from 0, one or one per row and constant within a site; ``site``
    not one label per row; ``year`` not numbers, or repeated within a site and period;
    ``after`` not logical; a treated site without before or after rows; no after
    collisions observed (:math:`\pi = 0`); ``level`` outside (0, 1).

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Cambridge, MA. ISBN 978-0-12-816818-9 (chapter 7, section
    7.4.1).

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, chapter 4 (network screening), section 4.4.2.11, and
    chapter 9 (safety effectiveness evaluation). AASHTO, Washington, DC. Chapter 4,
    equations 4-25 to 4-32; Part C introduction, equations C-8 and C-9; Part C
    appendix, equations A-4 and A-5; chapter 9, section 9.10 and appendix 9A (equations
    9A.1-1 to 9A.1-13).

    .. rdoc end

    """
    return jcall("ebsafe", obs=obs, pred=pred, k=k, site=site, year=year, after=after, level=level)


def trfgr(aadt: Any, year: Any, grp: Any = None, h: Any = None, level: Any = 0.95) -> Any:
    r"""Traffic growth per station, and forecasts of its volume.

    Least squares of :math:`\log A` on year per station: growth
    :math:`e^b - 1` with its :math:`t` interval, compound growth between the
    first and last years, forecast :math:`e^{a+bh}` (median) with the
    log-scale prediction interval. The arguments and result are those of R's
    ``trfgr()``.

    .. rdoc begin

    Parameters
    ----------
    aadt
        The volumes: numbers from 0 or ``NA``.
    year
        The year of each volume: whole numbers.
    grp
        ``NULL`` (default; one station), or the station of each row: labels (the
        ``key`` of ``mtord()``).
    h
        ``NULL`` (default; no forecasts), or the years to forecast: numbers.
    level
        The level of the intervals. Default ``0.95``.

    Returns
    -------
    A list of class ``trfgr``: ``tab``, a data frame with a row per station (``grp``,
    ``n``, ``y0``, ``y1``, ``b``, ``se``, ``gr``, ``lo``, ``hi``, ``cagr``, ``miss``);
    ``dat``, the data used (``grp``, ``year``, ``aadt``); with ``h``, ``fc`` (``grp``,
    ``year``, ``fit``, ``lo``, ``hi``); ``level``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Model**

    For station :math:`g` with volumes :math:`A_{gt} > 0` in years :math:`t` (missing and
    zero volumes left out, and counted),

    .. math::

       \log A_{gt} = a_g + b_g t + \varepsilon_{gt}, \quad \varepsilon_{gt} \sim N(0, \sigma_g^2),

    fitted by least squares (:math:`n_g` years, :math:`\bar t`,
    :math:`S_{tt} = \sum (t - \bar t)^2`, :math:`s^2` the residual variance on :math:`n_g - 2`
    degrees of freedom). The yearly growth is :math:`e^{b_g} - 1`, with the interval
    :math:`e^{b_g \pm t_{n-2} s/\sqrt{S_{tt}}} - 1`; the compound growth between the first
    and last years :math:`t_0`, :math:`t_1` is
    :math:`(A_{t_1}/A_{t_0})^{1/(t_1 - t_0)} - 1`. The forecast for a year :math:`h` is
    :math:`e^{a_g + b_g h}`, the median of the log-normal model (its mean is larger by
    :math:`e^{\sigma^2/2}`), with the prediction interval
    :math:`\exp(a + b h \pm t_{n-2}\, s \sqrt{1 + 1/n + (h - \bar t)^2/S_{tt}})`.

    **Assumptions**

    Growth constant in percentage terms over the years used, independent normal errors
    on the log scale (years trended from neighbours by the publisher are not
    independent observations: in the MTO file, keep the counted years, ``count`` of
    ``mtord()``). With fewer than 3 years there is no interval (``NA``); with fewer
    than 2, no fit.

    Errors: ``aadt`` not numbers from 0 (or ``NA``); ``year`` not whole numbers of the
    same length; ``grp`` not one label per row; ``h`` not numbers; ``level`` outside
    (0, 1); a year twice for one station.

    .. rdoc end

    """
    return jcall("trfgr", aadt=aadt, year=year, grp=grp, h=h, level=level)


def ptintv(miles: Any, units: Any = None, speed: Any = None, fu: Any = 1, pi: Any = None,
           wc: Any = 168, slen: Any = 8) -> Any:
    r"""Patrol interval of the Police Allocation Manual.

    :math:`\mathrm{PI} = M/(N S f_u)`; for a target, :math:`N = M W/(S f_u
    \mathrm{PI}\,168)`, officers per day :math:`N\cdot 24/L` (Stenzel 1993,
    D.2). The arguments and result are those of R's ``ptintv()``.

    .. rdoc begin

    Parameters
    ----------
    miles
        The road length: positive numbers (miles or km).
    units
        ``NULL``, or the units on uncommitted patrol: positive numbers (gives the
        interval).
    speed
        The patrol speed per hour, in the unit of ``miles``.
    fu
        The share of time on uncommitted patrol: numbers in (0, 1]. Default 1.
    pi
        ``NULL``, or the target interval in hours (gives the units).
    wc
        The hours of cover a week: numbers in (0, 168]. Default 168.
    slen
        The shift length in hours: numbers in (0, 24]. Default 8.

    Returns
    -------
    A data frame with a row per case: ``miles``, ``speed``, ``fu``, and ``units`` and
    ``pi`` (one of them computed), and with ``pi`` given also ``npp``, the on-duty
    officers per day.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Formulas**

    With road length :math:`M` (miles or km), :math:`N` units on duty, patrol speed
    :math:`S` (miles or km per hour), and the share :math:`f_u` of each unit's time on
    uncommitted patrol (minutes per hour :math:`m_u/60`),

    .. math::

       \mathrm{PI} = \frac{M}{N S f_u}

    hours (Appendix D.2, formula D.2.1: the time all units together take to drive every
    road once). For a target :math:`\mathrm{PI}` with cover of :math:`W` hours a week
    (168 for round the clock), the units needed are :math:`N = M W / (S f_u \mathrm{PI}\, 168)`
    (D.2.10 and D.2.12) and the on-duty officers per day with shifts of :math:`L` hours
    :math:`N_{pp} = N\cdot 24/L` (D.2.13), which with :math:`f_u = 1` is the Manual's
    :math:`M W/(7 S L\, \mathrm{PI})` (D.2.14). Multiply by a relief factor (``srfac()``)
    for the officers to assign. Arithmetic only.

    **Assumptions**

    The Manual's: free patrol spread at random and evenly over all roads of one type,
    and only free patrol counted (a unit on a call that passes the motorist is not).
    Give each road type its own call (the Manual's field test used intervals from about
    2 hours on primary roads to a week on residential streets). Units are one-officer
    units.

    Errors: ``miles`` or ``speed`` not positive; ``fu`` not in (0, 1]; neither or both
    of ``units`` and ``pi``; ``units`` or ``pi`` not positive; ``wc`` not in (0, 168];
    ``slen`` not in (0, 24]; lengths that do not recycle.

    **References**

    Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's Guide.
    Determination of the Number and Allocation of Personnel for Patrol and Traffic
    Services for Municipal Law Enforcement Agencies*, version M3.0, appendix D.2.
    National Highway Traffic Safety Administration, U.S. Department of Transportation.
    NCJ 154019.

    .. rdoc end

    """
    return jcall("ptintv", miles=miles, units=units, speed=speed, fu=fu, pi=pi, wc=wc, slen=slen)


def erlpri(lam: Any, mu: Any, c: Any) -> Any:
    r"""Waiting by priority class in an M/M/c queue (non-preemptive).

    :math:`W_k = C/(c\mu(1-\sigma_{k-1})(1-\sigma_k))`, :math:`\sigma_k =
    \sum_{j\le k}\lambda_j/(c\mu)` (Cobham 1954). The arguments and result
    are those of R's ``erlpri()``.

    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each class, highest priority first.
    mu
        The service rate, the same for all classes.
    c
        The servers.

    Returns
    -------
    A list of class ``erlpri``: ``tab``, a data frame with a row per class (``cls``,
    the names of ``lam`` or the class numbers; ``lam``; ``sig``, :math:`\sigma_k`;
    ``wq``); ``pw``, the Erlang C probability of waiting; ``wfcfs``, the first-come
    first-served mean wait.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Formulas**

    Classes :math:`k = 1, \dots, K` in order of priority (1 first), Poisson arrivals
    :math:`\lambda_k`, one exponential service rate :math:`\mu` for all, :math:`c`
    servers, :math:`\sigma_k = \sum_{j \le k} \lambda_j / (c\mu)` (:math:`\sigma_0 = 0`), and
    :math:`C` the Erlang C probability of waiting at the total load
    :math:`a = \sum_k \lambda_k/\mu` (``erlq()``):

    .. math::

       W_k = \frac{C}{c\mu\,(1 - \sigma_{k-1})(1 - \sigma_k)},

    the mean wait in queue of class :math:`k`, finite while :math:`\sigma_K < 1`. The
    arrival-weighted mean of the :math:`W_k` is the first-come first-served mean wait
    :math:`C/(c\mu - \lambda)` (the conservation of work, which the tests check).

    **Algorithm**

    Erlang C at the total load, the cumulative loads :math:`\sigma_k`, then :math:`W_k`
    for each class. Closed form.

    **Assumptions**

    Those of Erlang C, with one service rate for every class; with different service
    times by class there is no such closed form for :math:`c > 1` and the function does
    not approximate one. Preemption (a unit leaving a routine call for an emergency) is
    not modelled.

    Errors: ``lam`` not numbers from 0 with a positive total; ``mu`` not one positive
    number; ``c`` not one whole number from 1; a total load not below ``c``.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
    `https://doi.org/10.1002/9781119453765 <https://doi.org/10.1002/9781119453765>`__
    (section 4.4.2.3, multiple servers, pp. 186-187).

    Cobham, A. (1954). Priority assignment in waiting line problems. *Journal of the
    Operations Research Society of America*, 2(1), 70-76.
    `https://doi.org/10.1287/opre.2.1.70 <https://doi.org/10.1287/opre.2.1.70>`__

    .. rdoc end

    """
    return jcall("erlpri", lam=lam, mu=mu, c=c)


def enfal(w: Any, total: Any, min: Any = 0) -> Any:
    r"""Enforcement hours allocated in proportion to risk or exposure.

    Exact :math:`f_i + (H-\sum f)w_i/\sum w`; whole units by largest
    remainders. The arguments and result are those of R's ``enfal()``.

    .. rdoc begin

    Parameters
    ----------
    w
        The weight of each site: numbers from 0 (named or not).
    total
        The hours (or units) to share: one whole number from 0.
    min
        The floor of each site: whole numbers from 0. Default ``0``.

    Returns
    -------
    A data frame with a row per site: ``site`` (the names of ``w``, or numbers), ``w``,
    ``share``, ``exact``, ``int``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Method**

    Weights :math:`w_i \ge 0`, total :math:`H`, floors :math:`f_i` (``min``). The exact
    allocation is :math:`q_i = f_i + (H - \sum f)\, w_i / \sum w`. Whole units: each site gets
    :math:`f_i + \lfloor (H - \sum f) w_i / \sum w \rfloor` and the units left are given one each
    to the sites with the largest remainders, ties to the earlier site (Hamilton's
    method of largest remainders). :math:`H` and the floors must be whole for ``int``.

    **Algorithm**

    The quotas :math:`(H - \sum f)\, w_i / \sum w`, their whole parts, then the units left
    given in order of decreasing remainder (ties by position). Closed form, one sort.

    **Assumptions**

    choosing weights: The weights are a policy choice, not an estimate. Raw collision
    counts carry regression to the mean (a site with a bad year gets hours it will not
    need), so expected counts or excesses from ``ebsafe()`` are the better weights
    (Hauer et al. 2002); weights by exposure spread presence evenly over traffic.
    Negative excesses are set to 0 by the caller, not here. The defaults (no floor) are
    plain choices.

    Errors: ``w`` not numbers from 0 with a positive total; ``total`` not one number
    from 0; ``min`` not one number or one per site from 0, summing to more than
    ``total``; ``total`` or ``min`` not whole.

    **References**

    Hauer, E., Harwood, D. W., Council, F. M. and Griffith, M. S. (2002). Estimating
    safety by the empirical Bayes method: a tutorial. *Transportation Research Record*,
    1784(1), 126-131. `https://doi.org/10.3141/1784-16
    <https://doi.org/10.3141/1784-16>`__

    .. rdoc end

    """
    return jcall("enfal", w=w, total=total, min=min)


def mtord(file: Any = None, keep9999: Any = False, text: Any = None) -> Any:
    r"""Read the Ontario Ministry of Transportation's provincial traffic
    volumes (CSV): commas in numbers, ``N/A`` missing, year 9999 rows left
    out, key LHRS+Offset. The arguments and result are those of R's
    ``mtord()``.

    .. rdoc begin

    Parameters
    ----------
    file
        The path of the CSV file.
    keep9999
        ``TRUE`` to keep the rows of year 9999.
    text
        In place of ``file``: the file's contents, as one string, its lines (a
        character vector) or its bytes (a raw vector).

    Returns
    -------
    A list of class ``mtord``: ``tab``, a data frame with a row per section and year:
    ``key`` (LHRS and offset, ``"10000+0.000"``), ``lhrs``, ``offset``, ``year``,
    ``hwy``, ``sfx``, ``htype``, ``desc``, ``stn``, ``region``, ``len``, ``cllen``,
    ``desc2``, ``pdcs``, ``ptype``, ``dhv``, ``dsplit``, ``ddir``, ``aadt``, ``sadt``,
    ``sawdt``, ``wadt``, ``trk``, ``aadtt``, ``alpha``, ``count``, ``counted``;
    ``nread`` (rows in the file), ``n9999`` (rows of year 9999 left out), ``ndup``
    (rows whose LHRS key and year repeat), ``nna`` (rows with no AADT, kept as ``NA``),
    ``gaps`` (years inside the range of the file with no row at all).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Layout and meaning (Ministry metadata, version 2.0, 2022)**

    The columns read, by their names in the file: ``LHRS`` (Linear Highway Referencing
    System section), ``Offset`` (km from the LHRS node), ``Year``, ``Hwy No``,
    ``Hwy No Suffix``, ``Hwy. Type`` (FWY, KING, SEC, TERT), ``Description``,
    ``Station #``, ``Region``, ``Length`` (km), ``Conn. Link Length``,
    ``Secondary Description``, ``PDCS #``, ``Pattern Type`` (one of 14 seasonal patterns,
    UNCL or NEW), ``DHV %`` (design hour volume, the 30th highest hour, as a share of
    AADT), ``Design Hr. Dir Split %`` (the peak direction's share of the design hour),
    ``Design Hr. Dir Split Higher Volume Direction``, ``AADT`` (1 January to 31 December,
    two-way), ``SADT`` (July and August), ``SAWDT`` (July and August weekdays),
    ``WADT`` (January to March and December), ``Truck %`` (vehicles over 12.49 m, from
    short counts, carried forward when not counted), ``Truck AADTT``, ``Alpha Code``
    (source and status of the AADT) and ``Count Code`` (0 new section, 1 to 3 and 6
    trended, 4, 5, 8, 9 from counts or other data, 7 non-counted sub-section).
    ``counted`` is ``TRUE`` for count codes 4, 5, 8 and 9. Columns missing from a file
    are refused; others are ignored.

    **Rows the reader treats deliberately**

    Year 9999 rows are, by the metadata, connecting links, highway transfers, overlaps
    and non-assumed sections no longer under the Ministry's jurisdiction, with no
    volumes: they are left out (and counted) unless ``keep9999 = TRUE``. A year with no
    rows (2020 in the Ministry's 1988-2024 file) is reported in ``gaps`` and not
    filled: no interpolation is made. Volumes ``N/A`` stay missing (``nna``);
    ``trfx()`` propagates them and ``trfgr()`` leaves them out. When one LHRS key (LHRS
    and offset) holds more than one section, its rows repeat a year: then every row of
    such a key gets the station number appended (``"17320+0.000/443"``), and if that
    still repeats a year, ``#1``, ``#2`` in file order; a warning says how many keys
    and rows (the 1988-2024 file has one such key, 72 rows, two sections of different
    length and station).

    **Source and licence**

    The file is the "Traffic Volumes 1988-2024 (CSV)" of the Ministry's library portal
    (`https://www.library.mto.gov.on.ca <https://www.library.mto.gov.on.ca>`__,
    Technical Publications, page "MTO Traffic Volume Data" at
    ``/SydneyPLUS/TechPubs/Portal/tp/tvSplash.aspx``), with the "Traffic Volume
    Metadata Information" PDF beside it. When the page was read (29 November 2026) it
    showed no terms of use, licence or copyright statement and linked to none; it notes
    that Highway 407 ETR is not contained in the data. The user obtains the file from
    that portal under its terms; the package bundles none of it. (The Ontario Data
    Catalogue's older "Traffic volume" dataset, 1998-2010, states the Open Government
    Licence - Ontario; that statement is not assumed for the portal's file.)
    ``mtosamp.csv`` in the package's ``extdata`` folder is a synthetic file of 12 rows
    in the same layout, for the examples; its numbers are invented.

    ``text`` reads the same file from its contents instead of a path, for a build with
    no file system (the WebAssembly build of the JavaScript binding): its text, its
    lines (joined by newlines) or its bytes (a raw vector; in JavaScript a
    ``Uint8Array``). ``mtord(text = readLines(f))`` returns what ``mtord(f)`` does.

    Errors: neither or both of ``file`` and ``text``; ``file`` not one readable path;
    ``text`` not text or bytes; a needed column missing (named); a value that is not a
    number, ``N/A`` or empty in a numeric column (its column and line).

    **References**

    Ontario Ministry of Transportation (2022). *Average Annual Daily Traffic (AADT):
    Metadata for the Provincial Volumes Report*, version 2.0 (file "Traffic Volume
    Metadata Information - Jul 2021").

    .. rdoc end

    """
    return jcall("mtord", file=file, keep9999=keep9999, text=text)


def erlcmp(lam: Any, mu: Any, tgt: Any = 0.2, rules: Any = None, plen: Any = 1, nstep: Any = 60) -> Any:
    r"""Staffing rules for cyclic demand compared on the time-varying queue.

    The arguments and the result are those of R's ``erlcmp()``: for each
    rule (``"none"``, ``"mean"``, ``"max"``, ``"mix"``, ``"inf"``) the
    staffing of ``erlstf(by="pw", lag=rule)`` evaluated on the
    :math:`M_t/M/c_t` queue; ``shrs`` the staff-hours, ``nover`` the periods
    whose :math:`\max p_D > 1.1\,` ``tgt``, ``pdmax`` and ``pdavg`` over
    the cycle (Green, Kolesar and Soares 2001). ``plotsvg("erlcmp", ...)``
    draws it.

    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each period of the cycle: numbers from 0.
    mu
        The service rate: one positive number.
    tgt
        The target probability of delay: one number in (0, 1). Default ``0.2``.
    rules
        The rules compared: any of ``"none"``, ``"mean"``, ``"max"``, ``"mix"``,
        ``"inf"`` (see ``erlstf()``). Default all five.
    plen
        The length of a period in the unit of time of the rates. Default ``1``.
    nstep
        The Runge-Kutta steps per period. Default ``60``.

    Returns
    -------
    A list of class ``erlcmp``: ``tab``, a data frame with a row per rule (``rule``,
    ``shrs``, ``nover``, ``pdmax``, ``pdavg``); ``stf``, the staffing of each rule
    (``rule``, ``per``, ``c``); ``curve``, :math:`p_D(t)` of each rule (``rule``,
    ``t``, ``pd``); ``lam``, ``tgt``, ``plen``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Method**

    For each rule :math:`R` in ``rules``, :math:`c_i^R` is the staffing of ``erlstf()``
    with ``by = "pw"``, ``tgt`` and ``lag = R``, and :math:`p_D^R(t)` the probability of
    delay of the :math:`M_t/M/c_t` queue under it over one cycle in its periodic regime
    (the Kolmogorov forward equations solved as the section "Time-varying evaluation"
    of ``erlstf()`` states). Reported: ``shrs`` :math:`= L \sum_i c_i^R`, the staff-hours
    of the cycle; ``nover``, the number of periods with
    :math:`\max_{t \in i} p_D^R(t) > 1.1\,\mathrm{tgt}` (the paper's count of planning
    periods whose delay probability exceeds 110 per cent of the target); ``pdmax`` and
    ``pdavg``, the largest and mean :math:`p_D^R(t)` over the cycle.

    **Algorithm**

    For each rule, in the order ``"none"``, ``"mean"``, ``"max"``, ``"mix"``, ``"inf"``
    whatever the order of ``rules``: ``erlstf()`` with ``tv = TRUE`` (staffing and the
    Runge-Kutta evaluation, ``nstep`` steps a period), then the four measures from its
    tables.

    **Assumptions**

    Those of ``erlstf()``'s time-varying evaluation: Poisson arrivals at a rate
    constant within each period and repeating every cycle, exponential service of one
    rate, servers that change at the period boundaries, no abandonment. The paper's
    arrival rates are sinusoidal within the period; here they are the steps given.

    Errors: those of ``erlstf()``; ``rules`` not among its ``lag`` values.

    **References**

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research*, 49(4),
    549-564. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__

    .. rdoc end

    """
    return jcall("erlcmp", lam=lam, mu=mu, tgt=tgt, rules=rules, plen=plen, nstep=nstep)
