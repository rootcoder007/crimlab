# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Simulation of the time-varying many-server queue G_t/GI/s_t + GI through
the core kernels qdes and qdesv (src/qdes.h, src/erlsim.h). The R help
pages ``qdes``, ``qdesv`` and ``qdesp`` give every formula at length;
``plotsvg("qdes", args)`` and ``plotsvg("qdesv", args)`` draw the
figures. The generator is the core one, so a seed gives the same numbers
here, in R and on the command line."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def qdes(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, s: Any = None,
         svc: Any = None, pat: Any = None, patd: Any = None, rel: Any = "exh", room: Any = None, tau: Any = 0,
         cyc: Any = 24, ph: Any = 0, plen: Any = 1, nrec: Any = 288, nrep: Any = 20, ncyc: Any = 3,
         nwarm: Any = 1, level: Any = 0.95, seed: Any = 42, trace: Any = False) -> Any:
    r"""Discrete-event simulation of a time-varying many-server queue.

    The arguments and the result are those of R's ``qdes()``.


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
        The service rate: one number above 0; the service mean is :math:`1/\mu` unless
        ``svc`` gives another.
    s
        The staffing: whole numbers from 0 on ``length(s)`` equal cells of the cycle
        (one number: constant); ``length(s)`` divides ``nrec``.
    svc
        ``NULL`` (exponential) or the service law: a name, a list ``list(d = , cv2 = , m = )``
        or observed durations (see Laws).
    pat
        ``NULL`` (no abandonment) or the mean patience: one number above 0.
    patd
        ``NULL`` (exponential patience of mean ``pat``) or the patience law, as
        ``svc``.
    rel
        ``"exh"`` (exhaustive, the default) or ``"pre"`` (pre-emptive): a server
        removed while busy finishes or releases its call.
    room
        ``NULL`` (unlimited) or the waiting places: one whole number from 0.
    tau
        The service-level threshold: one number from 0 (0).
    cyc
        The cycle length: one number above 0. Default ``24``.
    ph
        The shift of the sinusoid: one number. Default ``0``.
    plen
        The planning period of the summaries: one number dividing ``cyc``. Default 1.
    nrec
        The record points of the cycle: one whole number, a multiple of the periods
        (288).
    nrep
        The replications: one whole number from 2 (20).
    ncyc
        The cycles of each replication: one whole number from 1 (3).
    nwarm
        The first cycles discarded: one whole number below ``ncyc`` (1).
    level
        The level of the intervals: one number in (0, 1) (0.95).
    seed
        The seed: one whole number (42).
    trace
        ``TRUE`` to return the calls of the first replication.

    Returns
    -------
    A list of class ``qdes``: ``per`` (a row per period: ``per``, ``t0``, and for each
    measure ``pd``, ``wq``, ``sl``, ``pab``, ``pbl``, ``occ``, ``en`` its mean and the
    limits ``<name>lo``, ``<name>hi``); ``tot`` (the same over the cycle, one row);
    ``curve`` (a row per record point: ``t``, ``lam``, ``s``, ``pd``, ``pdlo``,
    ``pdhi`` for :math:`P(N(t_j) \ge s(t_j))`, ``en``, ``enlo``, ``enhi`` for
    :math:`E N(t_j)`, and ``px``, ``ex`` when exact values exist); ``pdavg`` (the mean
    of ``curve$pd`` over the record points, then the limits of its t interval over the
    replications, each replication giving its own mean: three numbers); ``trace`` with
    ``trace = TRUE`` (a row per call: ``a`` arrival, ``svc``, ``pat`` the durations
    drawn, ``st`` first service start, ``end`` departure or abandonment, ``out`` 2
    served, 3 abandoned, 4 blocked, 0 or 1 still waiting or in service at the end);
    ``svc``, ``pat`` (the laws: ``d``, ``m``, ``cv2``), ``rel``, ``room``, ``tau``,
    ``nrep``, ``ncyc``, ``nwarm``, ``level``, ``seed``, ``narr`` (measured arrivals),
    ``markov`` (exact values given), ``cyc``, ``plen``, ``nrec``.

    .. rdoc end

    Notes
    -----
    Arrivals: Poisson of periodic rate :math:`\lambda(t)` (sinusoid
    ``lbar``, ``ra``, ``ph`` or steps ``lam``), made by thinning (Lewis and
    Shedler 1979). Service law ``svc`` of mean :math:`1/\mu`, patience law
    ``patd`` of mean ``pat`` (laws: ``exp``, ``erlang`` with :math:`1/c^2`
    phases, ``h2`` with balanced means, ``lnorm``, ``gamma``, ``weibull``,
    ``det``, or observed durations), staffing ``s`` on equal cells of the
    cycle, a removed busy server finishes (``rel="exh"``) or releases
    (``"pre"``) its call, FCFS, waiting room ``room``. Events in a binary
    heap, :math:`O(\log n)` each. ``nrep`` replications of ``ncyc``
    cycles, the first ``nwarm`` discarded; each measure is the mean over
    replications :math:`\bar x \pm t_{R-1,(1+\gamma)/2}\,s_x/\sqrt{R}`.
    Measures: ``pd`` (arrivals finding all servers busy), ``wq`` (mean
    wait to service or abandonment), ``sl`` (served within ``tau``),
    ``pab``, ``pbl``, ``occ``, ``en``; per period (``per``), over the cycle
    (``tot``), and :math:`P(N(t_j) \ge s(t_j))` on the record points
    (``curve``, with the exact Markov values ``px`` when service and
    patience are exponential and the room unlimited).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Time :math:`t \ge 0`; the cycle :math:`[0, T)` (``cyc``) cut into :math:`I` planning
    periods of length ``plen`` and into :math:`J` record points :math:`t_j = jT/J`
    (``nrec``). Arrivals: a Poisson process of rate :math:`\lambda(t) = \lambda(t + T)`
    given as in ``erlcyc()``: the sinusoid
    :math:`\bar\lambda(1 + R_A \sin(2\pi(t - \phi)/T))` or the values ``lam`` on equal
    cells, constant on each (``interp = "step"``) or joined linearly. Service times
    :math:`S`, independent with law :math:`F_S`, mean :math:`E S = 1/\mu` and squared
    coefficient of variation :math:`c_S^2 = \mathrm{Var}(S) / (E S)^2`; patience times
    :math:`G` (how long a caller waits before hanging up) independent with law
    :math:`F_G` of mean ``pat``, or none (no one abandons). The staffing :math:`s(t)`
    is ``s[k]`` on the k-th of ``length(s)`` equal cells of the cycle. The waiting room
    holds :math:`K` calls (``room``; unlimited by default); a call finding every server
    busy and the room full is blocked (lost). :math:`N(t)` is the number of calls in
    system, :math:`B(t)` the busy servers. The wait of a call is the time from its
    arrival to the start of its service or to its abandonment.

    **Laws**

    ``svc`` and ``patd`` take ``NULL`` (exponential), a name (``"exp"``, ``"det"``), a
    list ``list(d = <name>, cv2 = <c^2>, m = <mean>)`` or a numeric vector of observed
    durations (the empirical law: a draw is one of them chosen uniformly, as
    ``sample(x, 1)``). The mean is :math:`1/\mu` for service and ``pat`` for patience
    unless ``m`` is given; for the empirical law it is the mean of the data. With mean
    :math:`m` and :math:`c^2`:

    - ``"exp"``: rate :math:`1/m`, :math:`c^2 = 1`.
    - ``"erlang"``: :math:`k = 1/c^2` phases (a whole number), gamma with shape :math:`k` and scale :math:`m/k`.
    - ``"h2"``: with probability :math:`p` exponential of mean :math:`m/(2p)`, else of mean :math:`m/(2(1-p))`, :math:`p = (1 + \sqrt{(c^2-1)/(c^2+1)})/2` (balanced means: each phase carries half of the mean), :math:`c^2 \ge 1`.
    - ``"lnorm"``: :math:`\log S \sim N(\log m - \sigma^2/2, \sigma^2)`, :math:`\sigma^2 = \log(1 + c^2)`.
    - ``"gamma"``: shape :math:`1/c^2`, scale :math:`m c^2`.
    - ``"weibull"``: shape :math:`k` solving :math:`\Gamma(1 + 2/k) / \Gamma(1 + 1/k)^2 = 1 + c^2` (bisection on :math:`\log k` over :math:`[\log 0.05, \log 10^4]`, 200 halvings), scale :math:`m / \Gamma(1 + 1/k)`.
    - ``"det"``: every duration equals :math:`m`, :math:`c^2 = 0`.

    Random numbers come from the core generator, the Mersenne twister of R seeded as
    ``set.seed(seed)`` seeds it, with the transformations of ``rexp``, ``rgamma``,
    ``rlnorm``, ``rweibull``, ``runif`` and ``sample``; R's own stream is not used or
    changed. The one generator serves every binding, so R, the command line and Python
    give the same result for a seed.

    **Algorithm**

    Each replication starts empty at time 0 and runs ``ncyc`` cycles; the first
    ``nwarm`` are discarded (the start-up), the rest are measured, so the estimates are
    of the periodic regime when ``nwarm`` cycles suffice to forget the empty start.
    Arrivals are made by thinning (Lewis and Shedler 1979): candidates of a Poisson
    process of rate :math:`\lambda^* = \max_t \lambda(t)`, a candidate at :math:`t` kept
    when :math:`U \lambda^* \le \lambda(t)` with :math:`U` uniform; this is exact for
    every rate kind. A call draws its service time, then its patience. Pending
    departures and abandonments are kept in a binary heap ordered by time (ties by call
    number), so each event costs :math:`O(\log n)` in the number pending; the next
    arrival and the next record point are compared with its top. At a record point
    :math:`t_j` the staffing of the cell starting there takes effect, then
    :math:`N(t_j)` is recorded; simultaneous events run in the order record point,
    departure or abandonment, arrival.

    When the staffing falls below the busy servers, ``rel = "exh"`` (exhaustive, the
    usual call-centre rule) lets each removed server finish the call in hand: no new
    call starts until :math:`B(t) < s(t)`. ``rel = "pre"`` (pre-emptive) releases at once
    the calls begun last; each returns to the head of the queue with its remaining
    service time and a newly drawn patience. With exponential service and patience the
    pre-emptive rule is the Markov chain of ``erlcyc()`` (departure rate
    :math:`\mu\min(N, s)`, abandonment rate :math:`\theta(N - s)^+`), so the exact curve
    is that of the pre-emptive rule; the two rules differ only in the minutes after a
    drop in staffing (in the example of the tests by less than the simulation error).

    The ``nrep`` replications use consecutive stretches of one stream seeded by
    ``seed``, so they are independent. The work is about :math:`\bar\lambda T \cdot`
    ``ncyc`` ``nrep`` events times :math:`\log` of the calls pending.

    **Estimators and their variance**

    In replication :math:`r = 1, \dots, R` and period :math:`i` (or the whole cycle), over
    the measured cycles: :math:`A` arrivals, :math:`D` of them finding :math:`B \ge s`
    (delayed; blocked calls included), :math:`L` blocked, :math:`Q` abandoned,
    :math:`V` ended waits (served or abandoned) of total :math:`\Sigma W`, :math:`H`
    served within :math:`\tau` (``tau``). A call belongs to the period of its arrival.
    The measures of the replication:

    .. math::

       \hat p_D = D/A,\quad \hat W = \Sigma W / V,\quad \widehat{SL} = H/A,\quad \hat p_{ab} = Q/A,\quad \hat p_{bl} = L/A,

    .. math::

       \widehat{occ} = \frac{\int B(t)\,dt}{\int s(t)\,dt},\quad \hat E N = \frac{1}{|P|}\int_P N(t)\,dt,

    integrals over the measured part :math:`P` of the period; and at each record point
    :math:`\hat p(t_j) = \frac{1}{C}\sum_c 1\{N(t_j + cT) \ge s(t_j)\}` and the mean of
    :math:`N(t_j + cT)`. Under unlimited room, Poisson arrivals see time averages, so
    :math:`\hat p_D` estimates the time average of :math:`P(N \ge s)` over the period
    weighted by :math:`\lambda(t)`; :math:`\hat p(t_j)` estimates
    :math:`P(N(t_j) \ge s(t_j))`, the quantity of ``erlcyc()`` and ``erlisa()``. ``sl``
    counts a blocked or abandoning call as not served in time; with ``tau = 0`` it is the
    share answered at once.

    Each measure :math:`x_r` is one number per replication; the result is
    :math:`\bar x = R^{-1}\sum_r x_r` with the interval
    :math:`\bar x \pm t_{R-1, (1+\gamma)/2}\, s_x/\sqrt{R}`, :math:`s_x` the sample standard
    deviation over the replications and :math:`\gamma` ``level``. The replications are
    independent and identically distributed, so the interval has its level
    asymptotically in :math:`R` (exactly when the :math:`x_r` are normal). A ratio is
    formed within each replication and so carries an :math:`O(1/A)` bias the interval
    does not cover; it is negligible when each replication has many arrivals in the
    period. A replication with no arrival (or no ended wait) in a period gives no value
    there and is left out of that mean; an interval needs two values or more (else
    ``NaN``).

    **Exact values for checking**

    With exponential service and patience (or none) and unlimited room the result's
    ``curve`` also holds ``px`` and ``ex``, :math:`P(N(t_j) \ge s(t_j))` and
    :math:`E N(t_j)` in the periodic regime of the :math:`M_t/M/s_t(+M)` chain, from the
    Kolmogorov forward equations of ``erlcyc()`` (exact for ``rel = "pre"``; left out
    when the evaluation would pass :math:`10^7` Runge-Kutta steps of one cycle times
    states, as for a large staff). Stationary checks used in the tests (Shortle et al.
    2018): Erlang C for :math:`M/M/s`, :math:`P(W > 0) = C(s, a)`,
    :math:`E W = C(s, a)/(s\mu - \lambda)` (section 3.3); the birth-death law of
    :math:`M/M/s+M` (section 3.10); Pollaczek-Khinchine for one server,

    .. math::

       E W = \frac{\lambda E[S^2]}{2(1 - \rho)} = \frac{1 + c_S^2}{2}\,\frac{\rho}{\mu - \lambda},\quad \rho = \lambda/\mu < 1

    (section 6.1); and for infinitely many servers :math:`N` Poisson of mean
    :math:`\lambda E S` whatever the service law (eq. 3.59 and the remark after it).

    **Assumptions and limits**

    Poisson arrivals given by their rate (no renewal arrivals other than Poisson: no
    cited source in the package library defines the time-varying renewal input, so none
    is offered); independent service and patience times, independent of the arrivals;
    one class of calls; first come first served; no retrials (a blocked or abandoning
    call is gone); servers identical. The periodic regime is reached only if ``nwarm``
    cycles forget the empty start: check by raising ``nwarm``. A period whose arrival
    rate exceeds the departure rate of its staff with no abandonment builds a queue the
    next periods inherit. Not done: priorities, skills routing, call-backs, breaks
    inside a cell.

    Errors: no rate or both kinds; ``s`` not whole numbers from 0 to :math:`10^7` or of
    a length not dividing ``nrec``; an unknown law, a family needing ``cv2`` without
    it, ``"erlang"`` with :math:`1/c^2` not whole, ``"h2"`` with :math:`c^2 < 1`;
    ``nrep`` below 2; ``nwarm`` not below ``ncyc``; more than :math:`5\times 10^8`
    expected arrivals; with ``trace``, more than :math:`10^6` calls in a replication.

    **References**

    Lewis, P. A. W. and Shedler, G. S. (1979). Simulation of nonhomogeneous Poisson
    processes by thinning. *Naval Research Logistics Quarterly*, 26(3), 403-413.
    `https://doi.org/10.1002/nav.3800260304 <https://doi.org/10.1002/nav.3800260304>`__

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley. ISBN 9781118943526. Sections 3.3, 3.7 (eq.
    3.59), 3.10 and 6.1.

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management*, 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__ (section 4.4).

    .. rdoc end

    Examples
    --------
    >>> q = qdes(lbar=1.5, ra=0, mu=1, s=2, cyc=200, plen=200, nrec=20, nrep=5)
    >>> 0 < q["tot"]["pd"][0] < 1
    True
    """
    return jcall("qdes", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, s=s, svc=svc, pat=pat, patd=patd,
                 rel=rel, room=room, tau=tau, cyc=cyc, ph=ph, plen=plen, nrec=nrec, nrep=nrep, ncyc=ncyc,
                 nwarm=nwarm, level=level, seed=seed, trace=trace)


def qdesv(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, s: Any = None,
          cv2: Any = (0, 0.5, 1, 2, 4), law: Any = "gamma", pat: Any = None, patd: Any = None, rel: Any = "exh",
          room: Any = None, tau: Any = 0, cyc: Any = 24, ph: Any = 0, plen: Any = 1, nrec: Any = 288,
          nrep: Any = 20, ncyc: Any = 3, nwarm: Any = 1, level: Any = 0.95, seed: Any = 42) -> Any:
    r"""The queue of ``qdes`` under service laws of one mean, several cv2.

    The arguments and the result are those of R's ``qdesv()``.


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
        The service rate: one number above 0; the service mean is :math:`1/\mu` unless
        ``svc`` gives another.
    s
        The staffing: whole numbers from 0 on ``length(s)`` equal cells of the cycle
        (one number: constant); ``length(s)`` divides ``nrec``.
    cv2
        The squared coefficients of variation: 1 to 50 numbers from 0
        (``c(0, 0.5, 1, 2, 4)``).
    law
        The family: ``"gamma"`` (the default), ``"lnorm"``, ``"weibull"``, ``"h2"``
        (cv2 from 1) or ``"erlang"`` (1 / cv2 whole).
    pat
        ``NULL`` (no abandonment) or the mean patience: one number above 0.
    patd
        ``NULL`` (exponential patience of mean ``pat``) or the patience law, as
        ``svc``.
    rel
        ``"exh"`` (exhaustive, the default) or ``"pre"`` (pre-emptive): a server
        removed while busy finishes or releases its call.
    room
        ``NULL`` (unlimited) or the waiting places: one whole number from 0.
    tau
        The service-level threshold: one number from 0 (0).
    cyc
        The cycle length: one number above 0. Default ``24``.
    ph
        The shift of the sinusoid: one number. Default ``0``.
    plen
        The planning period of the summaries: one number dividing ``cyc``. Default 1.
    nrec
        The record points of the cycle: one whole number, a multiple of the periods
        (288).
    nrep
        The replications: one whole number from 2 (20).
    ncyc
        The cycles of each replication: one whole number from 1 (3).
    nwarm
        The first cycles discarded: one whole number below ``ncyc`` (1).
    level
        The level of the intervals: one number in (0, 1) (0.95).
    seed
        The seed: one whole number (42).

    Returns
    -------
    A list of class ``qdesv``: ``tab`` (a row per ``cv2``: ``cv2``, the measures over
    the cycle with their limits as ``qdes()$tot``, and ``pk``), ``law``, ``mu``,
    ``lbar``, ``s``, and the settings as in ``qdes()``.

    .. rdoc end

    Notes
    -----
    One run of ``qdes`` per value of ``cv2`` (family ``law``; 0 is
    deterministic), the service mean held at :math:`1/\mu`. With one
    server, a constant rate, no patience and unlimited room, ``pk`` is the
    Pollaczek-Khinchine mean wait
    :math:`E W_q = \lambda(1 + c_S^2)/(2\mu^2(1 - \rho))` (Shortle et al.
    2018, section 6.1); ``NaN`` otherwise.

    .. rdoc begin

    From the R help page:

    **Model and estimators**

    Those of ``qdes()``, with the service law of the family ``law`` of mean
    :math:`1/\mu` and squared coefficient of variation each value of ``cv2`` in turn
    (``0``: deterministic whatever ``law``). Every value is run with the same ``seed``.
    With :math:`s = 1`, a constant rate :math:`\lambda`, :math:`\rho = \lambda/\mu < 1`, no
    patience and unlimited room, ``pk`` is (Shortle et al. 2018, section 6.1)

    .. math::

       E W_q = \frac{\lambda (1 + c_S^2)}{2\mu^2(1 - \rho)},

    linear in :math:`c_S^2`: at equal mean, the deterministic service halves the wait
    of the exponential one and :math:`c_S^2 = 4` multiplies it by 2.5. With several
    servers there is no exact formula and the table is the evidence; Erlang C fixes
    :math:`c_S^2 = 1`, and the simulated rows show how far other values move the
    measures. ``pk`` is ``NaN`` outside the one-server case.

    **Assumptions and limits**

    Those of ``qdes()``; only the second moment of the service law is varied (the
    family fixes the higher ones).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley. ISBN 9781118943526. Section 6.1.

    .. rdoc end

    """
    return jcall("qdesv", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, s=s, cv2=list(cv2), law=law, pat=pat,
                 patd=patd, rel=rel, room=room, tau=tau, cyc=cyc, ph=ph, plen=plen, nrec=nrec, nrep=nrep,
                 ncyc=ncyc, nwarm=nwarm, level=level, seed=seed)
