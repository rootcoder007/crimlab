# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Staffing for cyclic demand through the core kernels erlcyc, erlinf,
erlrel and erlisa (src/erlcyc.cpp): the rules of Green, Kolesar and Soares
(2001) and Green, Kolesar and Whitt (2007) on an arrival rate that varies
within the planning periods, evaluated on the M_t/M/s_t (+M) queue by its
Kolmogorov forward equations. The R help pages ``erlcyc``, ``erlinf``,
``erlrel``, ``erlisa`` and ``erlcycp`` give every formula at length;
``plotsvg("erlcyc", args, type="rate"|"pd", what=rule)`` draws the
paper's figures."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def erlcyc(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, tgt: Any = 0.2,
           plen: Any = 1, rules: Any = None, lag: Any = "emw", mx: Any = "grid", pat: Any = None,
           cyc: Any = 24, ph: Any = 0, nrec: Any = 288, nint: Any = 48, **sim: Any) -> Any:
    r"""Staffing for cyclic demand: SIPP and its variants, evaluated exactly.

    The arguments and the result are those of R's ``erlcyc()``.
    ``**sim``: ``eval="sim"`` and the simulation settings ``svc``, ``patd``,
    ``rel``, ``room``, ``tau``, ``nrep``, ``ncyc``, ``nwarm``, ``level``,
    ``seed`` as in R (see ``qdes``).


    .. rdoc begin

    Parameters
    ----------
    lam
        ``NULL`` or the arrival rate on equal cells of the cycle: rates from 0 (a step
        function, or with ``interp = "linear"`` the rates at the cell starts). ``NULL``,
        the default, takes the sinusoid of ``lbar`` and ``ra``.
    interp
        ``"step"`` (the default: ``lam`` constant on each cell) or ``"linear"``
        (``lam`` joined by straight lines, periodic).
    lbar
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    ra
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    mu
        The service rate: one number above 0 (per unit of ``cyc``).
    tgt
        The target probability that a call waits: one number in (0, 1). Default
        ``0.2``.
    plen
        The planning period: one number dividing ``cyc``. Default ``1``.
    rules
        ``NULL`` (the paper's six: ``"savg"``, ``"smax"``, ``"smix"``, ``"lavg"``,
        ``"lmax"``, ``"lmix"``) or names among those and ``"spha"``, ``"lspha"``,
        ``"mavg"``, ``"mmax"``.
    lag
        ``"emw"`` (the default), ``"mu"`` or the lag: one number from 0 to ``cyc``.
    mx
        ``"grid"`` (the default) or ``"exact"``: the largest rate of a window over the
        record points or exactly.
    pat
        ``NULL`` or the mean patience (Erlang A): one number above 0. ``NULL``, the
        default, means no abandonment (Erlang C).
    cyc
        The cycle length: one number above 0. Default ``24``.
    ph
        The shift of the sinusoid: one number. Default ``0``.
    nrec
        The record points of the cycle: one whole number from 2 to :math:`10^5`.
        Default ``288``.
    nint
        The intervals of the error count: one whole number. Default ``48``.

    Returns
    -------
    A list of class ``erlcyc``: ``tab`` (a row per rule: ``rule``, ``lab``, ``avg``,
    ``wavg``, ``pmax``, ``pimax``, ``nab``, ``n110``, ``rel``, ``shrs``, ``pab``,
    ``cycles``, ``ptop``); ``stf`` (a row per rule and period: ``rule``, ``per``,
    ``t0``, ``leff`` the effective rate, ``s``); ``curve`` (a row per rule and record
    point: ``rule``, ``t``, ``pd``, ``lq`` the mean queue :math:`E[(N - s)^+]`, ``en``
    the mean number in system); ``rate`` (``t``, ``lam``, ``fit`` the sinusoid nearest
    it); ``win``; ``kind`` (``"sin"`` or ``"grid"``); ``interp`` (``"step"`` or
    ``"linear"``); ``ncell`` (the cells of ``lam``, 0 for the sinusoid); ``lbar``,
    ``ra``, ``ph``, ``cyc``, ``mu``, ``th``, ``tgt``, ``plen``, ``lag`` (the lag used),
    ``lagby``, ``mx``, ``nrec``, ``nint``.

    .. rdoc end

    Notes
    -----
    Rate :math:`\lambda(t) = \bar\lambda(1 + R_A\sin(\omega(t - \phi)))`,
    :math:`\omega = 2\pi/T` (``lbar``, ``ra``, ``ph``, ``cyc``), or steps
    ``lam`` on equal cells. Period :math:`i` gets the least :math:`s` with
    Erlang C :math:`C(s, \tilde\lambda_i/\mu) \le \tau` (Erlang A with
    ``pat``), :math:`\tilde\lambda_i` the mean (Avg), largest (Max) or mixed
    (Mix: mean when the rate rises strictly) rate over the period, or over
    the period moved earlier by :math:`L = \arctan(\omega/\mu)/\omega`
    (Lag; ``lag="mu"``: :math:`1/\mu`). SPHA = the largest rate; MOL uses
    :math:`\mu m_\infty(t)`. Evaluation: fourth-order Runge-Kutta on
    :math:`p_n' = \lambda p_{n-1} + d_{n+1}p_{n+1} - (\lambda + d_n)p_n`,
    :math:`d_n = \min(n,s)\mu + (n-s)^+\theta`, periodic regime to
    :math:`10^{-10}`; :math:`p_D(t) = \sum_{n \ge s(t)} p_n(t)` at ``nrec``
    points; measures: mean, arrival-weighted mean, largest, largest interval
    mean, intervals above :math:`\tau` and :math:`1.1\tau`, staff-hours,
    Table 9 winner code.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cycle of length :math:`T` (``cyc``, 24 hours by default), Poisson arrivals at the
    periodic rate :math:`\lambda(t)`, exponential service at rate :math:`\mu`, and with
    ``pat`` exponential patience of mean ``pat`` (abandonment rate
    :math:`\theta = 1/```pat``, the :math:`M_t/M/s_t+M` model). The rate is either the
    sinusoid of Green, Kolesar and Soares (2001, equation 1), written with the relative
    amplitude :math:`R_A = A/\bar\lambda` and a shift :math:`\phi`,

    .. math::

       \lambda(t) = \bar\lambda\,\big(1 + R_A \sin(\omega(t - \phi))\big), \qquad \omega = 2\pi/T,

    (``lbar``, ``ra``, ``ph``; their :math:`A` is ``ra * lbar``, their phase is
    :math:`\phi = 0`), or a step function ``lam`` with :math:`n_g` equal cells over the
    cycle, :math:`\lambda(t) = \lambda_j` on :math:`[jT/n_g, (j+1)T/n_g)`, so that rates
    given per planning period are the special case :math:`n_g = T/\ell`; with
    ``interp = "linear"`` the values are taken at the cell starts and joined by straight
    lines, :math:`\lambda(t_j + u) = \lambda_j + (\lambda_{j+1} - \lambda_j)u/\Delta`
    (:math:`\lambda_{n_g} = \lambda_0`), a smooth reading of counts by half-hour. The
    cycle is cut into :math:`J = T/\ell` planning periods :math:`I_i = [(i-1)\ell, i\ell)`
    (``plen`` must divide ``cyc``), each staffed with :math:`s_i` servers. The paper's
    :math:`\tau`, the target probability of delay, is ``tgt``; their :math:`PP` is
    ``plen``; their :math:`\rho = \bar\lambda/\mu`.

    **Rules**

    Each rule turns the rate over a window into an effective rate
    :math:`\tilde\lambda_i`, and :math:`s_i` is the least number with
    :math:`C(s, \tilde\lambda_i/\mu) \le \tau`, :math:`C` the Erlang C probability of
    delay (with ``pat``, the Erlang A probability that all servers are busy), searched
    upwards from :math:`\lfloor\tilde\lambda_i/\mu\rfloor + 1` (from 1 with ``pat``) as
    the paper's "iterative version of the Erlang delay equation" (with ``pat``, a
    number :math:`s` with :math:`s\mu < \lambda` whose queue would need more than
    :math:`10^6` states to settle is taken as always busy). With :math:`W_i = I_i` (no
    lag) or :math:`W_i = I_i - L` (lagged):

    - *``"savg"``, ``"lavg"``*: SIPP Avg and Lag Avg: :math:`\tilde\lambda_i = \ell^{-1}\int_{W_i}\lambda(u)\,du` (exact: closed form for the sinusoid).
    - *``"smax"``, ``"lmax"``*: SIPP Max and Lag Max: the largest rate in :math:`W_i`. With ``mx = "grid"`` (the default) the largest of the rates at the record points :math:`a, a + T/n, \dots` before the window's end (:math:`n` = ``nrec``, the paper's 5-minute points); ``mx = "exact"`` the supremum.
    - *``"smix"``, ``"lmix"``*: SIPP Mix and Lag Mix: the average when the rate is strictly increasing over :math:`W_i`, the maximum otherwise (paper, section 3.2; for steps: more than one cell met and their values strictly increasing).
    - *``"spha"``, ``"lspha"``*: The simple peak hour approximation and its lagged form for long staffing intervals (Green, Kolesar and Whitt 2007, sections 3.2 and 4.1): staff to the peak rate in the interval, the same computation as ``"smax"`` and ``"lmax"``.
    - *``"mavg"``, ``"mmax"``*: The modified offered load (2007, section 4.3, equation 4.14): the average and the largest over :math:`I_i` of :math:`\lambda_{MOL}(t) = \mu\, m_\infty(t)`, :math:`m_\infty` the infinite-server mean of ``erlinf()``.

    The lag (paper, equation 4, from Eick, Massey and Whitt 1993) is

    .. math::

       L = \frac{\cot^{-1}(\mu/\omega)}{\omega} = \frac{\arctan(\omega/ \mu)}{\omega}

    (``lag = "emw"``), or their approximation :math:`L = 1/\mu` (``lag = "mu"``, Green and
    Kolesar 1998), or a number.

    **Evaluation**

    With :math:`p_n(t)` the probability of :math:`n` in the system and :math:`s(t) = s_i`
    on :math:`I_i`, the Kolmogorov forward equations (paper, equation 2, here with
    abandonment)

    .. math::

       p_n' = \lambda(t)\,p_{n-1} + d_{n+1}\,p_{n+1} - (\lambda(t) + d_n)\,p_n, \qquad d_n = \min(n, s(t))\,\mu + (n - s(t))^+\,\theta,

    on the states :math:`0, \dots, N`,
    :math:`N = \lceil \max_i s_i + a^* + 10\sqrt{a^* + 1} + 20\rceil`,
    :math:`a^* = \max_t\lambda(t)/\mu`, no arrival admitted at :math:`N` (the largest
    :math:`p_N(t)` seen is ``ptop`` in ``tab``), are integrated by the classical
    fourth-order Runge-Kutta method with :math:`\lambda(t)` evaluated at the stage
    times, between breakpoints (period starts, record points and the cells of a step
    rate), each gap cut into equal steps :math:`h` with
    :math:`2h(\max\lambda + \max_i s_i\mu + N\theta) \le 1` (inside the method's region of
    stability). From an empty system the cycle is repeated until the state at the start
    of a cycle changes by less than :math:`10^{-10}` in every probability (at most 200
    cycles), the periodic steady state the paper studies; one more cycle is then run
    and recorded. This is the one engine of the package's time-varying queues:
    ``erlstf()`` with ``tv = TRUE``, ``erlcmp()`` and ``erltr()`` run it with the rate
    constant in each period, so where the rates are steps their numbers are the same.
    The probability of delay is (paper, equation 3)

    .. math::

       p_D(t) = 1 - \sum_{n=0}^{s(t)-1} p_n(t),

    recorded at :math:`t_j = jT/n`, :math:`j = 0, \dots, n-1`, :math:`n` = ``nrec`` (288:
    every 5 minutes of a day), at a period start with the new staffing.

    **Measures**

    As the paper's section 1, step (iv), for each rule (``tab``): ``avg`` the mean of
    the :math:`n` values :math:`p_D(t_j)`; ``wavg`` their mean weighted by
    :math:`\lambda(t_j)`, the share of arrivals delayed (the paper's "24-hour average"
    is not defined more closely: both are given); ``pmax`` the largest
    :math:`p_D(t_j)`; with the cycle cut into ``nint`` intervals (48 half-hours) and
    :math:`\bar p_k` the mean of the :math:`n/```nint`` values in interval :math:`k`:
    ``pimax`` :math:`\max_k \bar p_k`, ``nab`` the number of :math:`k` with
    :math:`\bar p_k > \tau`, ``n110`` the number with :math:`\bar p_k > 1.1\tau`; ``rel`` is
    ``n110 == 0``, the paper's reliability; ``shrs`` the staff-hours
    :math:`\ell\sum_i s_i`; ``pab`` (with ``pat``) the share of arrivals abandoning,
    :math:`\sum_j \theta E[(N(t_j) - s(t_j))^+] / \sum_j \lambda(t_j)`. ``win`` is the code of
    the paper's Table 9 when the six rules ``savg`` to ``lmix`` are all asked for:
    among the rules with ``n110 == 0`` the one with the fewest staff-hours, ties broken
    in the order SIPP Avg, SIPP Max, Lag Avg, Lag Max, SIPP Mix, Lag Mix; 4 SIPP Avg, 5
    SIPP Max, 6 SIPP Mix, 7 Lag Avg, 8 Lag Max, 9 Lag Mix, 0 when none is reliable, -1
    when the six are not all asked for.

    **Assumptions and limits**

    Poisson arrivals, exponential service (and patience), first come first served,
    staffing changed only at period starts, servers that finish service when the
    staffing drops (the death rate is :math:`\min(n, s(t))\mu`, as in the paper's
    equation 2), the periodic regime of a system that runs without end (not a day that
    starts empty). For a step ``lam`` the nearest sinusoid (``rate$fit``, and ``ra``,
    ``ph``: mean :math:`\bar\lambda`, amplitude and shift from the first Fourier
    coefficients, :math:`R_A` capped at 1) is returned for the comparison of the
    paper's figure 4. Not done: general service or patience distributions, the paper's
    quarter-hour and hourly variants of the error count (use ``nint``), schedules of
    shifts (``shmin()``). The paper's numerical solver is not described beyond its
    reference (Green, Kolesar and Svoronos 1991): its printed values are reproduced to
    the rounding in some cases and differ by a few hundredths in others (see the
    vignette ``queues-and-staffing``).

    Errors: no rate, or both ``lam`` and ``lbar``; ``ra`` outside [0, 1]; a negative
    rate; ``plen`` that does not divide ``cyc``; ``nrec`` not a multiple of the periods
    and of ``nint``, or above :math:`10^5`; a rule not among those above; no number of
    servers up to :math:`10^6` meeting the target; more than :math:`2\times 10^5`
    states.

    **Evaluation by simulation**

    The rules choose staffing by Erlang C or A, that is for exponential service and
    patience. With ``eval = "sim"`` the staffing of each rule is also run through the
    simulation of ``qdes()`` with the service law ``svc`` and the patience law
    ``patd``, so a rule can be judged when calls are not exponential. Added components:
    ``sim`` (a row per rule: the measures of ``qdes()`` over the cycle, each with its
    ``lo`` and ``hi`` limits), ``simper`` (a row per rule and period), ``simcurve`` (a
    row per rule and record point: ``pd``, ``pdlo``, ``pdhi`` estimating
    :math:`P(N(t_j) \ge s(t_j))`, ``en``, ``enlo``, ``enhi``, and ``px``, ``ex`` when the
    model is Markov) and ``simcfg`` (the settings). ``tab`` and ``curve`` stay the
    Markov evaluation; with exponential laws and ``rel = "pre"`` the two agree up to the
    simulation error, which the tests check.

    **References**

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research*, 49(4),
    549-564. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__ (equations 1 to 4, sections 1 to
    4, figures 1 to 6, tables 1 to 9).

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management*, 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__ (sections 3.2, 4.1, 4.3,
    4.4).

    Eick, S. G., Massey, W. A. and Whitt, W. (1993). :math:`M_t/G/\infty` queues with
    sinusoidal arrival rates. *Management Science*, 39(2), 241-252.
    `https://doi.org/10.1287/mnsc.39.2.241 <https://doi.org/10.1287/mnsc.39.2.241>`__

    Green, L. V. and Kolesar, P. J. (1998). A note on approximating peak congestion in
    :math:`M_t/G/\infty` queues with sinusoidal arrivals. *Management Science*, 44(11,
    part 2), S137-S144. `https://doi.org/10.1287/mnsc.44.11.s137
    <https://doi.org/10.1287/mnsc.44.11.s137>`__ (the lag :math:`1/\mu`).

    Green, L., Kolesar, P. and Svoronos, A. (1991). Some effects of nonstationarity on
    multiserver Markovian queueing systems. *Operations Research*, 39(3), 502-511.
    `https://doi.org/10.1287/opre.39.3.502 <https://doi.org/10.1287/opre.39.3.502>`__

    .. rdoc end

    References
    ----------
    Green, Kolesar and Soares (2001), Operations Research 49(4), 549-564,
    doi:10.1287/opre.49.4.549.11228.

    Examples
    --------
    >>> e = erlcyc(lbar=256, ra=1, mu=16, tgt=0.2, rules=["savg", "smax"])
    >>> e["tab"]["shrs"]
    [496.0, 532.0]
    """
    return jcall("erlcyc", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, tgt=tgt, plen=plen, rules=rules, lag=lag,
                 mx=mx, pat=pat, cyc=cyc, ph=ph, nrec=nrec, nint=nint, **sim)


def erlinf(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, cyc: Any = 24, ph: Any = 0,
           n: Any = 288) -> Any:
    r"""The infinite-server offered load of a periodic arrival rate.

    The arguments and the result are those of R's ``erlinf()``.


    .. rdoc begin

    Parameters
    ----------
    lam
        ``NULL`` or the arrival rate on equal cells of the cycle: rates from 0 (a step
        function, or with ``interp = "linear"`` the rates at the cell starts). ``NULL``,
        the default, takes the sinusoid of ``lbar`` and ``ra``.
    interp
        ``"step"`` (the default: ``lam`` constant on each cell) or ``"linear"``
        (``lam`` joined by straight lines, periodic).
    lbar
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    ra
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    mu
        The service rate: one number above 0 (per unit of ``cyc``).
    cyc
        The cycle length: one number above 0. Default ``24``.
    ph
        The shift of the sinusoid: one number. Default ``0``.
    n
        The points of the cycle: one whole number from 2 to :math:`10^6`. Default
        ``288``.

    Returns
    -------
    A list of class ``erlinf``: ``curve`` (``t``, ``lam``, ``m``, ``psa``, ``lpsa``),
    ``kind``, ``lag`` and ``damp`` (``NA`` for steps), ``mbar`` (the mean load
    :math:`\bar\lambda/\mu`), ``tpk``, ``mpk``, ``mu``, ``cyc``.

    .. rdoc end

    Notes
    -----
    :math:`m' = \lambda(t) - \mu m`; for the sinusoid
    :math:`m(t) = (\bar\lambda/\mu)(1 + R_A\delta\sin\omega(t - \phi - L))`,
    :math:`\delta = \mu/\sqrt{\mu^2+\omega^2}`,
    :math:`L = \arctan(\omega/\mu)/\omega` (Eick, Massey and Whitt 1993;
    Green, Kolesar and Whitt 2007, eq. 4.5); for steps exponential within
    cells, periodic start :math:`M/(1 - e^{-\mu T})`.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    As ``erlcyc()``: rate :math:`\lambda(t)` of period :math:`T`, exponential service
    at rate :math:`\mu`. The mean solves (Eick, Massey and Whitt 1993, corollary 4;
    Green, Kolesar and Whitt 2007, equation 4.12)

    .. math::

       m'(t) = \lambda(t) - \mu\, m(t).

    **Closed forms**

    For :math:`\lambda(t) = \bar\lambda(1 + R_A\sin(\omega(t - \phi)))` the periodic solution
    is (2007, equation 4.5, with :math:`\gamma = \omega/\mu`)

    .. math::

       m(t) = \frac{\bar\lambda}{\mu}\Big(1 + \frac{R_A}{1 + \gamma^2} \big[\sin\omega(t - \phi) - \gamma\cos\omega(t - \phi)\big]\Big) = \frac{\bar\lambda}{\mu}\big(1 + R_A\, \delta\, \sin\omega(t - \phi - L)\big),

    damping :math:`\delta = \mu/\sqrt{\mu^2 + \omega^2}` (``damp``) and lag
    :math:`L = \arctan(\omega/\mu)/\omega` (``lag``, Green, Kolesar and Soares 2001,
    equation 4). For steps :math:`\lambda_j` on cells of length :math:`\Delta`, within
    cell :math:`j` :math:`m(t_j + u) = \lambda_j/\mu + (m_j - \lambda_j/\mu)e^{-\mu u}` (for
    linear cells of slope :math:`b_j`: :math:`m(t_j + u) = A_j + B_j u + (m_j - A_j)e^{-\mu u}`,
    :math:`B_j = b_j/\mu`, :math:`A_j = (\lambda_j - B_j)/\mu`), and the periodic
    :math:`m_0 = M/(1 - e^{-\mu T})`, :math:`M` the value after one cycle from 0. ``tpk``
    and ``mpk`` are the time and value of the peak of :math:`m` (exact for the
    sinusoid, on the ``n`` points for steps). Not done: general service times (the 2007
    equation 4.1 with a service distribution :math:`G`).

    **References**

    Eick, S. G., Massey, W. A. and Whitt, W. (1993). :math:`M_t/G/\infty` queues with
    sinusoidal arrival rates. *Management Science*, 39(2), 241-252.
    `https://doi.org/10.1287/mnsc.39.2.241 <https://doi.org/10.1287/mnsc.39.2.241>`__

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management*, 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__ (section 4.1).

    .. rdoc end

    Examples
    --------
    >>> i = erlinf(lbar=200, ra=0.5, mu=2, cyc=48)
    >>> round(i["lag"], 4)
    0.4993
    """
    return jcall("erlinf", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, cyc=cyc, ph=ph, n=n)


def erlrel(mu: Any, rho: Any, ra: Any = 1, plen: Any = 1, tgt: Any = 0.2, rules: Any = None,
           lag: Any = "emw", mx: Any = "grid", cyc: Any = 24, nrec: Any = 288, nint: Any = 48) -> Any:
    r"""Reliability of the staffing rules over a grid of cyclic scenarios.

    The arguments and the result are those of R's ``erlrel()``: every
    scenario :math:`\bar\lambda = \rho\mu` of the grid staffed by each rule
    and evaluated as ``erlcyc``; ``main`` and ``two`` count the unreliable
    scenarios (an interval above :math:`1.1\tau`) by one and two parameters
    (Green, Kolesar and Soares 2001, Tables 2 to 7 and 9).

    .. rdoc begin

    Parameters
    ----------
    mu
        The service rates and the sizes :math:`\rho = \bar\lambda/\mu`: numbers above 0.
    rho
        The service rates and the sizes :math:`\rho = \bar\lambda/\mu`: numbers above 0.
    ra
        The relative amplitudes (in (0, 1]), planning periods and targets (in (0, 1))
        of the grid. Defaults ``ra = 1``, ``plen = 1``, ``tgt = 0.2``.
    plen
        The relative amplitudes (in (0, 1]), planning periods and targets (in (0, 1))
        of the grid. Defaults ``ra = 1``, ``plen = 1``, ``tgt = 0.2``.
    tgt
        The relative amplitudes (in (0, 1]), planning periods and targets (in (0, 1))
        of the grid. Defaults ``ra = 1``, ``plen = 1``, ``tgt = 0.2``.
    rules
        ``NULL`` (the paper's six: ``"savg"``, ``"smax"``, ``"smix"``, ``"lavg"``,
        ``"lmax"``, ``"lmix"``) or names among those and ``"spha"``, ``"lspha"``,
        ``"mavg"``, ``"mmax"``.
    lag
        ``"emw"`` (the default), ``"mu"`` or the lag: one number from 0 to ``cyc``.
    mx
        ``"grid"`` (the default) or ``"exact"``: the largest rate of a window over the
        record points or exactly.
    cyc
        The cycle length: one number above 0. Default ``24``.
    nrec
        The record points of the cycle: one whole number from 2 to :math:`10^5`.
        Default ``288``.
    nint
        The intervals of the error count: one whole number. Default ``48``.

    Returns
    -------
    A list of class ``erlrel``: ``tab`` (a row per scenario and rule: ``ra``, ``plen``,
    ``tgt``, ``rho``, ``mu``, ``rule``, ``n110``, ``nab``, ``avg``, ``wavg``, ``pmax``,
    ``pimax``, ``shrs``), ``win`` (a row per scenario, ``win`` the code or -1 without
    the six rules), ``main`` (``rule``, ``par``, ``val``, ``n``, ``nun``), ``two``
    (``rule``, ``p1``, ``v1``, ``p2``, ``v2``, ``n``, ``nun``), ``cyc``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Tables**

    ``print(x, what = "n110")`` gives, for one rule, the number of intervals above 110 per
    cent of the target (the paper's Tables 2, 6 and 7: rows :math:`R_A`, :math:`PP`,
    :math:`\tau`; columns :math:`\rho`, then :math:`\mu`); ``what = "win"`` the codes of
    the winning rule (Table 9, see ``erlcyc()``); ``what = "meas"`` the four measures of
    the paper's Table 5 (24-hour average, largest at the record points, largest
    interval mean, intervals above 110 per cent; rows :math:`\mu`, columns
    :math:`\rho`) for the first :math:`R_A`, :math:`PP` and :math:`\tau`. ``summary()``
    gives the counts of unreliable scenarios (``n110 > 0``) by each parameter (Table 3:
    ``main``, with the total and the per cent) and by pairs (Table 4: ``two``). Table 1
    is the grid itself.

    **Cost**

    One ``erlcyc()`` evaluation per scenario and rule; the paper's 1,296 scenarios
    times six rules take hours, the work growing with :math:`\rho` (states) times
    :math:`\rho\mu` (steps). The call refuses more than :math:`10^5` scenario-rules and
    can be interrupted.

    **References**

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research*, 49(4),
    549-564. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__ (tables 1 to 7 and 9).

    .. rdoc end

    """
    return jcall("erlrel", mu=mu, rho=rho, ra=ra, plen=plen, tgt=tgt, rules=rules, lag=lag, mx=mx, cyc=cyc,
                 nrec=nrec, nint=nint)


def erlisa(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, tgt: Any = 0.2, plen: Any = 1,
           pat: Any = None, cyc: Any = 24, ph: Any = 0, nrec: Any = 288, nint: Any = 48, maxit: Any = 50,
           tol: Any = None, **sim: Any) -> Any:
    r"""Iterative staffing for a time-varying queue, evaluated exactly.

    The arguments and the result are those of R's ``erlisa()``.
    ``**sim``: ``eval="sim"`` and the simulation settings ``svc``, ``patd``,
    ``rel``, ``room``, ``tau``, ``nrep``, ``ncyc``, ``nwarm``, ``level``,
    ``seed`` as in R (see ``qdes``).


    .. rdoc begin

    Parameters
    ----------
    lam
        ``NULL`` or the arrival rate on equal cells of the cycle: rates from 0 (a step
        function, or with ``interp = "linear"`` the rates at the cell starts). ``NULL``,
        the default, takes the sinusoid of ``lbar`` and ``ra``.
    interp
        ``"step"`` (the default: ``lam`` constant on each cell) or ``"linear"``
        (``lam`` joined by straight lines, periodic).
    lbar
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    ra
        With ``lam`` ``NULL``: the mean rate (above 0) and the relative amplitude (from
        0 to 1) of the sinusoid.
    mu
        The service rate: one number above 0 (per unit of ``cyc``).
    tgt
        The target :math:`\alpha`: one number in (0, 1). Default ``0.2``.
    plen
        The planning period of ``per``: one number dividing ``cyc``. Default ``1``.
    pat
        ``NULL`` or the mean patience (Erlang A): one number above 0. ``NULL``, the
        default, means no abandonment (Erlang C).
    cyc
        The cycle length: one number above 0. Default ``24``.
    ph
        The shift of the sinusoid: one number. Default ``0``.
    nrec
        The record points of the cycle: one whole number from 2 to :math:`10^5`.
        Default ``288``.
    nint
        The intervals of the error count: one whole number. Default ``48``.
    maxit
        The most iterations: one whole number from 1. Default ``50``.
    tol
        The largest change that stops: one whole number from 0 (``NULL``: 0 with
        ``eval = "exact"``, 1 with ``eval = "sim"``).

    Returns
    -------
    A list of class ``erlisa``: ``curve`` (``t``, ``lam``, ``s``, ``pd``, ``lq``),
    ``per`` (``t0``, ``cp``), ``it``, ``conv``, ``shrs``, ``avg``, ``pmax``, ``pimax``,
    ``n110``, ``tgt``, ``mu``, ``th``, ``cyc``, ``plen``, ``ptop``.

    .. rdoc end

    Notes
    -----
    :math:`s_0 = N`; :math:`s_{n+1}(t_j) = \min\{s \ge 1 : P(Q_n(t_j) \ge s)
    \le \alpha\}` with the exact periodic law of :math:`Q_n` under
    :math:`s_n` (Green, Kolesar and Whitt 2007, eq. 4.15; Feldman et al.
    2008, with the exact evaluator in place of simulation); stop when the
    largest change is at most ``tol``.

    .. rdoc begin

    From the R help page:

    **Algorithm**

    The cycle is cut into the ``nrec`` cells of the record points :math:`t_j`; the
    staffing is constant on each. Start: :math:`s_0 = N`, the truncation level
    (:math:`N = \lceil a^* + 10\sqrt{a^* + 1} + 20\rceil`, :math:`a^* = \max\lambda/\mu`): no one
    waits, the infinite-server system of iteration 0. Given :math:`s_n`, the periodic
    regime of the queue gives the law of :math:`Q_n(t_j)`, and (2007, equation 4.15)

    .. math::

       s_{n+1}(t_j) = \min\{s \ge 1 : P(Q_n(t_j) \ge s) \le \alpha\}.

    Stop when :math:`\max_j |s_{n+1}(t_j) - s_n(t_j)| \le` ``tol`` (0: no change, the
    default; the 2007 text suggests "at most a single agent") or after ``maxit``
    iterations (``conv`` ``FALSE``). The result's ``pd`` is :math:`P(Q(t_j) \ge s(t_j))`
    under the final staffing: the check the papers call self-validating. ``per$cp``
    gives the largest :math:`s(t_j)` in each planning period ``plen`` (a convenience:
    ISA ignores staffing intervals). Measures ``avg``, ``pmax``, ``pimax``, ``n110``
    and ``shrs`` as ``erlcyc()``.

    **Assumptions and limits**

    Those of ``erlcyc()``. Feldman et al. prove convergence for the :math:`M_t/M/s_t+M`
    model; without abandonment the iteration may stop at ``maxit``. Feldman et al.
    simulate a day from a given start; here the periodic regime of an endless cycle is
    used, as Green, Kolesar and Soares (2001) do. Non-exponential service or patience:
    ``eval = "sim"`` (section Simulation).

    **Simulation**

    With ``eval = "sim"`` the algorithm runs as Feldman et al. propose it: given
    :math:`s_n` (on the ``nrec`` cells), ``nrep`` replications of ``ncyc`` cycles (the
    first ``nwarm`` discarded) of the :math:`M_t/GI/s_t+GI` queue of ``qdes()`` with
    the service law ``svc`` and the patience law ``patd`` give the empirical law of
    :math:`Q_n(t_j)` over the replications and measured cycles, and
    :math:`s_{n+1}(t_j)` is the least :math:`s \ge 1` with estimated
    :math:`P(Q_n(t_j) \ge s) \le \alpha`. Each iteration replays the same ``seed`` (common
    random numbers, so a change of staffing and not new noise moves the estimate). The
    stopping rule is the one of Green, Kolesar and Whitt (2007, section 4.4): a change
    of at most one server (``tol = 1``, the default with ``eval = "sim"``). The final
    staffing is simulated once more: ``curve$pd`` (with ``pdlo``, ``pdhi``) estimates
    :math:`P(Q(t_j) \ge s(t_j))`, ``avg`` its mean over the record points with the t
    interval ``avglo``, ``avghi`` over the replications; with exponential laws ``avgx``
    and ``curve$px`` are the exact values of the Markov chain under that staffing
    (``NaN`` otherwise). ``simper``, ``simtot`` and ``simcfg`` are the tables and
    settings of ``qdes()``; ``lq`` is not given (``en``, the mean number in system,
    is). In the exponential case the exact and the simulated algorithm agree within the
    simulation interval: the tests check it.

    **References**

    Feldman, Z., Mandelbaum, A., Massey, W. A. and Whitt, W. (2008). Staffing of
    time-varying queues to achieve time-stable performance. *Management Science*,
    54(2), 324-338. `https://doi.org/10.1287/mnsc.1070.0821
    <https://doi.org/10.1287/mnsc.1070.0821>`__

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management*, 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__ (section 4.4).

    .. rdoc end

    """
    return jcall("erlisa", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, tgt=tgt, plen=plen, pat=pat, cyc=cyc, ph=ph,
                 nrec=nrec, nint=nint, maxit=maxit, tol=tol, **sim)
