# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Queues and forecasts from the operations books through clab_jrun()
(cli/jw6a.inc): the functions of R of the same names, as in ``_j``. Each
docstring carries the formulas of the R help page in short; the R page has
them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def mgq(lam: float, mu: float, cs2: float = 1, c: int = 1, ca2: float = 1) -> Any:
    r"""Waits with general service: M/G/1 exactly, G/G/c approximately.

    The arguments and the result are those of R's ``mgq()``: ``lam`` the
    arrival rate, ``mu`` the service rate, ``cs2`` and ``ca2`` the squared
    coefficients of variation of service and interarrival times, ``c`` the
    servers. The result has ``rho``, ``pw``, ``wq``, ``w``, ``lq``, ``l``
    and ``method`` (``"PK"`` exact, ``"AC"`` approximate).


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate: one number above 0.
    mu
        The service rate (1 over the mean service time): one number above 0, in the
        time unit of ``lam``.
    cs2
        The squared coefficient of variation of the service time (variance times
        ``mu^2``): one number from 0; 1 (the default) is exponential service.
    c
        The servers: one whole number from 1. Default ``1``.
    ca2
        The squared coefficient of variation of the interarrival time: one number from
        0; 1 (the default) is Poisson arrivals.

    Returns
    -------
    A list of class ``mgq``: ``lam``, ``mu``, ``c``, ``cs2``, ``ca2``; ``rho`` the
    utilisation; ``pw`` the Erlang C probability of waiting of the M/M/c queue of the
    same means; ``wq``, ``w``, ``lq``, ``l`` the mean wait in queue, time in system,
    number waiting and number present; ``method`` ``"PK"`` (exact) or ``"AC"``
    (approximation).

    .. rdoc end

    Notes
    -----
    With :math:`r=\lambda/\mu`, :math:`\rho=r/c<1` and :math:`C(c,r)` the
    Erlang C probability of waiting,
    :math:`W_q = \frac{C_A^2+C_B^2}{2}\frac{C(c,r)}{c(1-\rho)}\frac{1}{\mu}`
    (Allen-Cunneen; Shortle et al. 2018, eq. 8.21), which for :math:`c=1`,
    :math:`C_A^2=1` is the exact Pollaczek-Khinchine formula
    :math:`W_q=\lambda E[S^2]/(2(1-\rho))`. :math:`W=W_q+1/\mu`,
    :math:`L_q=\lambda W_q`, :math:`L=\lambda W`.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Arrivals at rate :math:`\lambda` with squared coefficient of variation of the
    interarrival time :math:`C_A^2` (1 for Poisson); :math:`c` identical servers,
    service time :math:`S` with mean :math:`1/\mu` and squared coefficient of variation
    :math:`C_B^2 = \mu^2 \mathrm{Var}(S)` (1 exponential, 0 constant). Offered load
    :math:`r = \lambda/\mu`, utilisation :math:`\rho = r/c`, which must be below 1.

    **Estimator**

    One server, Poisson arrivals (:math:`c = 1`, :math:`C_A^2 = 1`): the
    Pollaczek-Khinchine formula, exact,

    .. math::

       W_q = \frac{\rho}{1-\rho}\,\frac{1 + C_B^2}{2}\,\frac{1}{\mu} = \frac{\lambda E[S^2]}{2(1-\rho)}.

    Otherwise the Allen-Cunneen approximation (Shortle et al. 2018, equation 8.21)

    .. math::

       \hat W_q = \frac{C_A^2 + C_B^2}{2}\, \frac{C(c, r)}{c(1-\rho)}\,\frac{1}{\mu},

    with :math:`C(c, r)` the Erlang C probability that an arrival waits in the M/M/c
    queue of the same means; for :math:`c = 1`, :math:`C(1, r) = \rho` and this is Kingman's
    (Marchal's) G/G/1 form. Then :math:`W = W_q + 1/\mu`, :math:`L_q = \lambda W_q` and
    :math:`L = \lambda W` (Little's law). No variance is returned: the formulas give means
    only.

    **Algorithm**

    :math:`C(c, r)` from the Erlang B recursion :math:`B_0 = 1`,
    :math:`B_k = r B_{k-1}/(k + r B_{k-1})`, then :math:`C = B_c/(1 - \rho(1 - B_c))`: no
    factorials, no overflow; :math:`O(c)`.

    **Assumptions**

    Stationarity (:math:`\rho < 1`, refused otherwise), first-come first-served,
    independent interarrival and service times. The M/G/1 result is exact; the G/G/c
    result is an approximation, good in heavy traffic and exact for M/M/c
    (:math:`C_A^2 = C_B^2 = 1`); with :math:`C_A^2 \ne 1` it can be poor in light traffic.

    **Relation to other software**

    For :math:`C_A^2 = C_B^2 = 1` the waits equal those of the Erlang C model of
    ``erlq()``. Reproduces Shortle et al. (2018) Example 6.2 (Table 6.2).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 6.1.1 (the
    Pollaczek-Khinchine formula, Example 6.2) and Section 8.2.1 (equation 8.21, the
    Allen-Cunneen approximation).

    Allen, A. O. (1990). *Probability, Statistics, and Queueing Theory with Computer
    Science Applications*, 2nd ed. Academic Press, New York.

    Kingman, J. F. C. (1962). On queues in heavy traffic. *Journal of the Royal
    Statistical Society B* 24(2), 383-392.
    `https://doi.org/10.1111/j.2517-6161.1962.tb00465.x
    <https://doi.org/10.1111/j.2517-6161.1962.tb00465.x>`__

    .. rdoc end

    """
    return jcall("mgq", lam=lam, mu=mu, cs2=cs2, c=c, ca2=ca2)


def bdq(lam: float, mu: float, c: int = 1, k: float = float("inf"), src: float = float("inf"),
        mu0: Any = None, ks: int = 0) -> Any:
    r"""Markovian queues with a waiting-room limit, a finite source or
    state-dependent service (M/M/c/K, M/M/c//M).

    The arguments and the result are those of R's ``bdq()``: ``k`` the most
    people the station holds, ``src`` the calling population (``inf``: no
    limit), ``mu0`` the service rate while fewer than ``ks`` are present
    (default ``mu``). The result has ``p``, ``ptail``, ``l``, ``lq``, ``w``,
    ``wq``, ``leff``, ``pk``, ``lost``, ``idle`` and ``rho``.


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate (for a finite source: the rate at which one working unit calls
        for service): one number above 0.
    mu
        The service rate of one server: one number above 0.
    c
        The servers: one whole number from 1. Default ``1``.
    k
        The most people the station holds (in service and waiting): one whole number
        from ``c``, or ``Inf`` (no limit). Default ``Inf``.
    src
        The size of the calling population: one whole number from 1, or ``Inf``
        (Poisson arrivals). Default ``Inf``.
    mu0
        The service rate of one server while fewer than ``ks`` people are present: one
        number above 0 (default ``mu``).
    ks
        The number present from which servers work at ``mu``: one whole number from 0
        (default 0: always ``mu``).

    Returns
    -------
    A list of class ``bdq``: ``p`` the state probabilities from 0 (to the top state, or
    to :math:`\max(c, k_s)` with no limit); ``ptail`` the probability of the states
    beyond ``p``; ``l``, ``lq``, ``w``, ``wq``; ``leff`` the effective arrival rate;
    ``pk`` the probability the station is full (0 with no limit); ``lost`` the arrivals
    lost per unit time; ``idle`` the idle share of each server; ``rho``
    :math:`\lambda/(c\mu)`; and the arguments.

    .. rdoc end

    Notes
    -----
    Birth-death chain on :math:`0..N`, :math:`N=\min(K,M)`, with
    :math:`\lambda_n=\lambda` (or :math:`(M-n)\lambda`) and
    :math:`\mu_n=\min(n,c)\mu^{(n)}`:
    :math:`p_n=p_0\prod_{i=1}^n\lambda_{i-1}/\mu_i`; :math:`L=\sum np_n`,
    :math:`L_q=\sum(n-c)^+p_n`, :math:`\lambda_e=\sum\lambda_np_n`,
    :math:`W=L/\lambda_e`. With no limit the geometric tail beyond
    :math:`\max(c,k_s)` (ratio :math:`\rho=\lambda/(c\mu)<1`) is summed in
    closed form (Shortle et al. 2018, sections 3.5, 3.7, 3.8).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    State :math:`n` = people present (in service and waiting), :math:`c` servers,
    capacity :math:`K` (``k``), source size :math:`M` (``src``); the top state is
    :math:`N = \min(K, M)` (possibly infinite). Birth rates :math:`\lambda_n = \lambda` for
    an infinite source and :math:`\lambda_n = (M - n)\lambda` for a finite one,
    :math:`n < N`; death rates :math:`\mu_n = \min(n, c)\,\mu^{(n)}` with
    :math:`\mu^{(n)} = \mu_0` for :math:`n < k_s` and :math:`\mu` otherwise.

    **Estimator**

    .. math::

       p_n = p_0 \prod_{i=1}^{n} \frac{\lambda_{i-1}}{\mu_i},\qquad \sum_n p_n = 1;

    :math:`L = \sum n p_n`, :math:`L_q = \sum (n - c)^+ p_n`, the effective arrival rate
    :math:`\lambda_e = \sum \lambda_n p_n`, :math:`W = L/\lambda_e`,
    :math:`W_q = L_q/\lambda_e` (Little's law), the idle share of a server
    :math:`1 - \sum \min(n, c) p_n / c`, and for an infinite source the blocking probability
    :math:`p_K` (an arrival finding the station full is lost: :math:`\lambda p_K` per
    unit time). Shortle et al. (2018) equations 3.47-3.50 (M/M/c/K), 3.59-3.63 (finite
    source) and 3.70-3.71 (state-dependent service) are the special cases.

    **Algorithm**

    Logarithms of the products summed term by term and normalised by the largest (no
    overflow for large ``c``, ``k`` or ``src``). With no limit (:math:`N = \infty`),
    above :math:`N_0 = \max(c, k_s)` the law is geometric with ratio
    :math:`\rho = \lambda/(c\mu)`, so the sums are finished in closed form:
    :math:`\sum_{j \ge 1}\rho^j = \rho/(1-\rho)`,
    :math:`\sum_{j \ge 1} j\rho^j = \rho/(1-\rho)^2`; ``p`` then holds states 0 to
    :math:`N_0` and ``ptail`` the rest. :math:`O(N)` or :math:`O(N_0)`.

    **Assumptions**

    Poisson arrivals (each working unit fails at rate ``lam`` for a finite source),
    exponential service, first-come first-served, blocked arrivals lost. With no limit
    the queue is stable only when :math:`\rho < 1` (refused otherwise); with a limit
    every rate is allowed.

    **Relation to other software**

    With ``k``, ``src`` infinite and ``mu0 = mu`` the results equal the Erlang C model of
    ``erlq()``; with ``k = c`` the blocking is Erlang B. Reproduces Shortle et al. (2018)
    Examples 3.6, 3.9 and 3.10.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Sections 3.5
    (M/M/c/K, Example 3.6), 3.7 (finite source, Example 3.9) and 3.8 (state-dependent
    service, Example 3.10).

    .. rdoc end

    """
    inf = float("inf")
    return jcall("bdq", lam=lam, mu=mu, c=c, k=None if k == inf else k,
                 src=None if src == inf else src, mu0=mu0, ks=ks)


def jacknw(gam: Any, rt: Any, mu: Any, c: Any = 1) -> Any:
    r"""Open Jackson network of M/M/c service stages.

    The arguments and the result are those of R's ``jacknw()``: ``gam``
    the external arrival rates, ``rt`` the routing matrix (rows sum to at
    most 1), ``mu`` and ``c`` the service rate and servers of each node.
    The result has ``tab`` (a row per node), ``l`` and ``w``.


    .. rdoc begin

    Parameters
    ----------
    gam
        The external arrival rate of each node: numbers from 0, not all 0.
    rt
        The routing matrix: ``length(gam)`` square, entries from 0, rows summing to at
        most 1.
    mu
        The service rate of one server at each node: numbers above 0.
    c
        The servers of each node: whole numbers from 1 (default 1).

    Returns
    -------
    A list of class ``jacknw``: ``tab``, a data frame with a row per node (``node``,
    ``gam``, ``lam``, ``c``, ``mu``, ``r``, ``rho``, ``pw``, ``lq``, ``l``, ``wq``,
    ``w``); ``l`` the mean number in the network; ``w`` the mean time a customer spends
    in it; ``rt`` the routing matrix.

    .. rdoc end

    Notes
    -----
    :math:`\lambda=\gamma(I-R)^{-1}`; node :math:`i` is M/M/:math:`c_i`
    with :math:`r_i=\lambda_i/\mu_i`, :math:`\rho_i=r_i/c_i<1`,
    :math:`L_{q,i}=C(c_i,r_i)\rho_i/(1-\rho_i)`, :math:`L_i=L_{q,i}+r_i`;
    :math:`W=\sum L_i/\sum\gamma_i` (Shortle et al. 2018, section 5.2).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`k` nodes; node :math:`i` has :math:`c_i` servers of rate :math:`\mu_i` and
    receives external Poisson arrivals at rate :math:`\gamma_i`; a customer leaving
    node :math:`i` goes to node :math:`j` with probability :math:`r_{ij}` and leaves
    with :math:`1 - \sum_j r_{ij}`.

    **Estimator**

    The total arrival rates solve the traffic equations

    .. math::

       \lambda_j = \gamma_j + \sum_i \lambda_i r_{ij},\qquad \lambda = \gamma (I - R)^{-1}.

    With :math:`r_i = \lambda_i/\mu_i` and :math:`\rho_i = r_i/c_i < 1`, node :math:`i` is an
    M/M/:math:`c_i` queue: :math:`L_{q,i} = C(c_i, r_i)\rho_i/(1-\rho_i)`,
    :math:`L_i = L_{q,i} + r_i`, :math:`W_i = L_i/\lambda_i`; the network holds
    :math:`L = \sum L_i` and a customer spends :math:`W = L / \sum_i \gamma_i` in it (Little's
    law).

    **Algorithm**

    One linear solve of :math:`(I - R)^\top \lambda = \gamma` (LU, ``solve()``), then the
    Erlang C probability :math:`C(c, r)` of each node from the Erlang B recursion.
    :math:`O(k^3 + \sum c_i)`.

    **Assumptions**

    Poisson external arrivals, exponential service, first-come first-served, unlimited
    waiting room, routing independent of the past; every customer eventually leaves
    (:math:`I - R` invertible, refused otherwise) and every node is stable (refused
    otherwise, naming the node). Only means are returned; the nodes are independent in
    stationarity, so the variance of the number present is the sum of the node
    variances, which is not computed.

    **Relation to other software**

    Each node agrees with ``bdq(lam_i, mu_i, c_i)``. Reproduces Shortle et al. (2018)
    Example 5.2.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 5.2 (open
    Jackson networks, equation 5.10b, Example 5.2).

    Jackson, J. R. (195(4)7). Networks of waiting lines. *Operations Research* 5,
    518-521. `https://doi.org/10.1287/opre.5.4.518
    <https://doi.org/10.1287/opre.5.4.518>`__

    .. rdoc end

    """
    return jcall("jacknw", gam=gam, rt=rt, mu=mu, c=c)


def fluidq(tb: Any, lam: Any, mu: Any) -> Any:
    r"""Deterministic fluid queue: cumulative arrival and departure curves.

    The arguments and the result are those of R's ``fluidq()``: ``tb``
    the breakpoints, ``lam`` and ``mu`` the arrival rate and capacity on
    each interval. The result has ``path`` (``t``, ``a``, ``d``, ``q``),
    ``tot``, ``mean``, ``qmax``, ``tmax``, ``clear``, ``qend`` and ``n``.


    .. rdoc begin

    Parameters
    ----------
    tb
        The breakpoints: increasing finite numbers, at least two.
    lam
        The arrival rate on each interval: ``length(tb) - 1`` numbers from 0 (recycled).
    mu
        The service capacity on each interval: numbers from 0 (recycled).

    Returns
    -------
    A list of class ``fluidq``: ``path``, a data frame of the vertices of the curves
    (``t``, ``a`` = A, ``d`` = D, ``q`` = Q); ``tot`` the total delay; ``mean`` the
    mean delay per arrival; ``qmax`` and ``tmax`` the longest queue and when it is
    first reached; ``clear`` the clearance time; ``qend`` the queue at the last
    breakpoint; ``n`` the arrivals.

    .. rdoc end

    Notes
    -----
    :math:`dD/dt=\mu(t)` while :math:`A(t)>D(t)`, else
    :math:`\min(\lambda(t),\mu(t))` (Shortle et al. 2018, eqs. 8.31-8.32);
    total delay :math:`\int (A-D)\,dt`, exact over the piecewise-linear
    queue; mean delay = total / :math:`A(t_m)`.

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the cumulative arrival curve :math:`A(t)` and departure curve
    :math:`D(t)` against time with the queue between them shaded (the area is the total
    delay), as in Shortle et al. (2018) Figures 8.8 and 8.9; it returns the path it
    drew.

    **Setting and notation**

    Breakpoints :math:`t_0 < t_1 < \dots < t_m` (``tb``); on :math:`(t_{j-1}, t_j]` the
    arrival rate is :math:`\lambda_j` and the service capacity :math:`\mu_j`; the queue
    is empty at :math:`t_0`. :math:`A(t) = \int_{t_0}^t \lambda`, :math:`Q(t) = A(t) - D(t)`.

    **Estimator**

    The departure curve solves (Shortle et al. 2018, equations 8.31-8.32)

    .. math::

       \frac{dD}{dt} = \mu(t) \textrm{ if } A(t) > D(t), \qquad \min(\lambda(t), \mu(t)) \textrm{ if } A(t) = D(t).

    The total delay is the area between the curves, :math:`T = \int Q(t)\,dt`; the mean
    delay per arrival :math:`T / A(t_m)`; the longest queue :math:`\max_t Q(t)`; the
    clearance time the last time :math:`Q` returns to 0 (``NA`` when it never forms or
    has not cleared by :math:`t_m`). Deterministic: no variance.

    **Algorithm**

    :math:`Q` is piecewise linear: on each interval it moves at slope
    :math:`\lambda_j - \mu_j` while positive (or while :math:`\lambda_j > \mu_j`) and stays
    0 otherwise; the time it reaches 0 inside an interval is
    :math:`Q/(\mu_j - \lambda_j)`. The area is summed by trapezoids over these vertices,
    so the result is exact; :math:`O(m)`.

    **Assumptions**

    A deterministic fluid: random fluctuations are ignored, so the delay is a
    first-order approximation that is good when the queue is long (heavy congestion)
    and understates delay near capacity; first-in first-out, no one leaves the queue.

    **Relation to other software**

    Reproduces Shortle et al. (2018) Examples 8.5 (time-varying arrivals) and 8.6 (a
    signal: capacity 0 on red).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 8.3
    (deterministic fluid queues, Examples 8.5 and 8.6).

    Daganzo, C. F. (1997). *Fundamentals of Transportation and Traffic Operations*.
    Pergamon, Oxford. `https://doi.org/10.1108/9780585475301
    <https://doi.org/10.1108/9780585475301>`__

    .. rdoc end

    """
    return jcall("fluidq", tb=tb, lam=lam, mu=mu)


def qsamp(at: Any, st: Any, c: int = 1) -> Any:
    r"""Queue bookkeeping from observed arrival and service times.

    The arguments and the result are those of R's ``qsamp()``: ``at`` the
    arrival times in order, ``st`` the service times, ``c`` the servers.
    The result has ``tab`` (a row per customer), ``path`` (:math:`N(t)`),
    ``wq``, ``w``, ``lq``, ``l``, ``lam``, ``util``, ``pwait``, ``wqmax``,
    ``h`` and ``c``.


    .. rdoc begin

    Parameters
    ----------
    at
        The arrival times, in order: finite numbers, not decreasing.
    st
        The service times: finite numbers from 0, one per arrival.
    c
        The servers: one whole number from 1. Default ``1``.

    Returns
    -------
    A list of class ``qsamp``: ``tab``, a data frame with a row per customer (``n``,
    ``a``, ``s``, ``t`` (NA for the last), ``u``, ``d``, ``wq``, ``w``, ``srv`` the
    server); ``path``, a data frame (``t``, ``n``) of the sample path :math:`N(t)`;
    ``wq``, ``w`` the mean waits; ``lq``, ``l`` the time averages; ``lam``, ``util``,
    ``pwait`` (share who waited), ``wqmax``, ``h`` the horizon and ``c``.

    .. rdoc end

    Notes
    -----
    One server: Lindley's equation
    :math:`W_q^{(n+1)}=\max\{W_q^{(n)}+S^{(n)}-T^{(n)},0\}`; :math:`c`
    servers: :math:`U^{(n)}=\max\{A^{(n)},\min_kF_k\}`. Over the horizon
    :math:`H=\max D-A^{(1)}`: :math:`\bar L=\sum W^{(n)}/H`,
    :math:`\bar L_q=\sum W_q^{(n)}/H` (Shortle et al. 2018, section 1.6).

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the sample path :math:`N(t)` as a step function with its time
    average :math:`\bar L` as a dashed line, as in Shortle et al. (2018) Figure 1.13; it
    returns the path.

    **Setting and notation**

    Customers :math:`n = 1, \dots, m` in arrival order, arrival times :math:`A^{(n)}`,
    service times :math:`S^{(n)}`, interarrival times
    :math:`T^{(n)} = A^{(n+1)} - A^{(n)}`; start of service :math:`U^{(n)}`, departure
    :math:`D^{(n)} = U^{(n)} + S^{(n)}`, wait in queue :math:`W_q^{(n)} = U^{(n)} - A^{(n)}`,
    time in system :math:`W^{(n)} = W_q^{(n)} + S^{(n)}`.

    **Estimator**

    One server: :math:`U^{(n+1)} = \max\{D^{(n)}, A^{(n+1)}\}`, equivalently Lindley's
    equation

    .. math::

       W_q^{(n+1)} = \max\{W_q^{(n)} + S^{(n)} - T^{(n)}, 0\}.

    :math:`c` servers: :math:`U^{(n)} = \max\{A^{(n)}, \min_k F_k\}` with :math:`F_k` the
    time server :math:`k` next falls free; the customer takes the server that frees
    first (lowest number on ties). Over the horizon :math:`[A^{(1)}, \max_n D^{(n)}]` of
    length :math:`H`, :math:`N(t)` = arrivals minus departures in :math:`[A^{(1)}, t]`,
    and

    .. math::

       \bar L = \frac{1}{H}\int N(t)\,dt = \frac{\sum_n W^{(n)}}{H}, \qquad \bar L_q = \frac{\sum_n W_q^{(n)}}{H},

    :math:`\hat\lambda = m/H`, utilisation :math:`\sum S^{(n)}/(c H)`: Little's law holds
    exactly on this horizon because the system starts and ends empty. Sample measures
    of one path: no variance is returned (the waits of successive customers are
    dependent, so a naive standard error would be too small).

    **Algorithm**

    One pass in arrival order; :math:`O(mc)`. The path lists every arrival and
    departure time with :math:`N` just after it (departures before arrivals at equal
    times).

    **Assumptions**

    First-come first-served, no abandonment, servers identical; arrival times in the
    order given must not decrease (refused otherwise: sort the log first). No
    probability law is assumed: the results describe the log.

    **Relation to other software**

    Reproduces Shortle et al. (2018) Table 1.6 and the sample measures that follow it
    (:math:`W_q = 29/12`, :math:`W = 56/12`, :math:`L_q = 1`, :math:`L = 56/29`).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 1.6
    (Tables 1.4-1.6, equation 1.7, Figures 1.12-1.13).

    Lindley, D. V. (1952). The theory of queues with a single server. *Mathematical
    Proceedings of the Cambridge Philosophical Society* 48(2), 277-289.
    `https://doi.org/10.1017/S0305004100027638
    <https://doi.org/10.1017/S0305004100027638>`__

    Kiefer, J. and Wolfowitz, J. (1955). On the theory of queues with many servers.
    *Transactions of the American Mathematical Society* 78(1), 1-18.
    `https://doi.org/10.1090/s0002-9947-1955-0066587-3
    <https://doi.org/10.1090/s0002-9947-1955-0066587-3>`__

    .. rdoc end

    """
    return jcall("qsamp", at=at, st=st, c=c)


def erlcost(lam: float, mu: float, cs: float, cw: float, on: str = "l", cmax: Any = None) -> Any:
    r"""Cost-optimal number of servers of an M/M/c queue.

    The arguments and the result are those of R's ``erlcost()``: ``cs``
    the cost of a server and ``cw`` of a customer per unit time, ``on``
    ``"l"`` (present) or ``"lq"`` (waiting). The result has ``tab``,
    ``cstar`` and ``cost``.


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate: one number above 0.
    mu
        The service rate of one server: one number above 0.
    cs
        The cost of one server per unit time: one number from 0.
    cw
        The cost of one customer per unit time: one number from 0.
    on
        ``"l"`` (default: customers present) or ``"lq"`` (waiting).
    cmax
        The largest number of servers tried: ``NULL`` (the default: 20 above the
        smallest stable number) or one whole number from the smallest stable number.

    Returns
    -------
    A list of class ``erlcost``: ``tab`` (``c``, ``l``, ``lq``, ``cost``), ``cstar``
    the optimal servers, ``cost`` its expected cost rate, and the arguments.

    .. rdoc end

    Notes
    -----
    :math:`E[C](c)=cC_S+C_WL(c)`, :math:`L(c)=r+C(c,r)\rho/(1-\rho)`,
    minimised over :math:`c=\lfloor r\rfloor+1,\dots,c_{max}` (Shortle et
    al. 2018, section 7.6.1).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Poisson arrivals at rate :math:`\lambda`, exponential service at rate :math:`\mu`
    per server, :math:`r = \lambda/\mu`; :math:`C_S` the cost of a server per unit time,
    :math:`C_W` the cost of a customer present per unit time.

    **Estimator**

    .. math::

       E[C](c) = c\,C_S + C_W L(c),\qquad c^* = \arg\min_{c > r} E[C](c),

    with :math:`L(c) = r + C(c, r)\,\rho/(1-\rho)`, :math:`\rho = r/c`, :math:`C(c, r)` Erlang
    C (Shortle et al. 2018, section 7.6.1, the cost :math:`cC_S + C_W L` of Hillier and
    Lieberman). With ``on = "lq"`` the waiting cost is charged on :math:`L_q` only
    (customers in service not charged).

    **Algorithm**

    :math:`E[C]` is evaluated at every :math:`c` from the smallest stable
    :math:`\lfloor r \rfloor + 1` to ``cmax``; :math:`L(c)` is convex and decreasing in
    :math:`c`, so :math:`E[C]` is convex and the first minimum on the grid is the
    global one when the grid reaches past it (a warning is given when the minimum is at
    ``cmax``).

    **Assumptions**

    Those of M/M/c in steady state; linear costs; one facility (the book notes travel
    time to the facility is not modelled).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 7.6.1
    (queueing design problems).

    Hillier, F. S. and Lieberman, G. J. (1967). *Introduction to Operations Research*.
    Holden-Day, San Francisco.

    .. rdoc end

    """
    return jcall("erlcost", lam=lam, mu=mu, cs=cs, cw=cw, on=on, cmax=cmax)


def qmlfit(na: int, nc: int, t: float, tb: float, level: float = 0.95) -> Any:
    r"""Maximum-likelihood rates of an observed M/M/1 queue.

    The arguments and the result are those of R's ``qmlfit()``: ``na``
    arrivals and ``nc`` completions in time ``t``, server busy ``tb``.
    The result has ``tab`` (rows ``lam``, ``mu``, ``rho``: ``est``,
    ``lo``, ``hi``).


    .. rdoc begin

    Parameters
    ----------
    na
        The arrivals seen: one whole number from 1.
    nc
        The service completions seen: one whole number from 1.
    t
        The length of the observation: one number above 0.
    tb
        The time the server was busy: a number above 0, not above ``t``.
    level
        The confidence level: one number in (0, 1). Default 0.95.

    Returns
    -------
    A list of class ``qmlfit``: ``tab``, a data frame with rows ``lam``, ``mu``,
    ``rho`` and columns ``par``, ``est``, ``lo``, ``hi``; and the arguments.

    .. rdoc end

    Notes
    -----
    :math:`\hat\lambda=n_a/t`, :math:`\hat\mu=n_c/t_b` (Shortle et al.
    2018, eq. 7.33); :math:`2\lambda t\sim\chi^2_{2n_a}`,
    :math:`2\mu t_b\sim\chi^2_{2n_c}`;
    :math:`\rho_u=n_c\hat\rho/(n_aF_{2n_c,2n_a}(\alpha/2))`,
    :math:`\rho_l=n_c\hat\rho/(n_aF_{2n_c,2n_a}(1-\alpha/2))`.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A queue watched for a time :math:`t`: :math:`n_a` arrivals, :math:`n_c` service
    completions, and :math:`t_b` the total time the server was busy.

    **Estimator**

    The likelihood :math:`\lambda^{n_a} e^{-\lambda t} \mu^{n_c} e^{-\mu t_b}` (initial
    state ignored) gives (Shortle et al. 2018, equation 7.33)

    .. math::

       \hat\lambda = n_a/t,\quad \hat\mu = n_c/t_b,\quad \hat\rho = \hat\lambda/\hat\mu.

    **Intervals**

    :math:`2\lambda t \sim \chi^2_{2n_a}` and :math:`2\mu t_b \sim \chi^2_{2n_c}`, so
    :math:`\lambda \in [\chi^2_{2n_a, \alpha/2}, \chi^2_{2n_a, 1-\alpha/2}] / (2t)`, and
    likewise for :math:`\mu`; and :math:`(n_c/n_a)\hat\rho/\rho \sim F_{2n_c, 2n_a}`, so

    .. math::

       \rho_u = \frac{n_c\hat\rho}{n_a F_{2n_c,2n_a}(\alpha/2)},\qquad \rho_l = \frac{n_c\hat\rho}{n_a F_{2n_c,2n_a}(1-\alpha/2)},

    with :math:`F(p)` the lower :math:`p` quantile and :math:`\alpha = 1 -` ``level`` (Cox
    1965; Lilliefors 1966).

    **Assumptions**

    Poisson arrivals and exponential service; the intervals are exact when the stopping
    rule makes :math:`n_a` and :math:`n_c` fixed and independent (for example, stop
    after given counts) and approximate otherwise. The interval for :math:`\rho` may
    pass 1: the data do not then rule out an unstable queue.

    **Relation to other software**

    Reproduces Shortle et al. (2018) Example 7.7 (:math:`\hat\rho = 3/4`, interval (0.52,
    1.07)).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 7.7
    (statistical inference in queueing, equation 7.33, Example 7.7).

    Clarke, A. B. (1957). Maximum likelihood estimates in a simple queue. *Annals of
    Mathematical Statistics* 28(4), 1036-1040. `https://doi.org/10.1214/aoms/1177706808
    <https://doi.org/10.1214/aoms/1177706808>`__

    Cox, D. R. (1965). Some problems of statistical analysis connected with congestion.
    In W. L. Smith and W. E. Wilkinson (eds.), *Proceedings of the Symposium on
    Congestion Theory*. University of North Carolina Press, Chapel Hill.

    Lilliefors, H. W. (1966). Some confidence intervals for queues. *Operations
    Research*, 14(4), 723-727. `https://doi.org/10.1287/opre.14.4.723
    <https://doi.org/10.1287/opre.14.4.723>`__

    .. rdoc end

    """
    return jcall("qmlfit", na=na, nc=nc, t=t, tb=tb, level=level)


def crstn(y: Any, a: float = 0.1, b: Any = None, type: str = "croston", h: int = 1) -> Any:
    r"""Intermittent-demand forecasts: Croston, SBA and TSB.

    The arguments and the result are those of R's ``crstn()``: ``y`` the
    counts, ``a`` and ``b`` the smoothing constants (``b`` defaults to
    ``a``), ``type`` ``"croston"``, ``"sba"`` or ``"tsb"``, ``h`` the
    periods ahead. The result has ``fc``, ``fit``, ``z``, ``p`` or ``d``,
    ``mse``.


    .. rdoc begin

    Parameters
    ----------
    y
        The counts in time order: numbers from 0, at least one above.
    a
        The smoothing constant of sizes and intervals: one number in (0, 1] (default
        0.1).
    b
        The smoothing constant of the TSB probability: one number in (0, 1] (default
        ``a``).
    type
        ``"croston"`` (default), ``"sba"`` or ``"tsb"``.
    h
        The periods ahead to forecast: one whole number from 1. Default ``1``.

    Returns
    -------
    A list of class ``crstn``: ``fc`` the forecast of the next ``h`` periods (flat);
    ``fit`` the in-sample one-step forecasts; ``z`` the last smoothed size, ``p`` the
    last smoothed interval (Croston, SBA) or ``d`` the last smoothed chance of demand
    (TSB); ``mse`` (``NA`` when no period has a forecast); ``type``, ``a``, ``b``.

    .. rdoc end

    Notes
    -----
    At a positive count after :math:`q` periods,
    :math:`z\leftarrow z+\alpha(y_t-z)`, :math:`p\leftarrow p+\alpha(q-p)`;
    forecast :math:`z/p` (Croston 1972), :math:`(1-\alpha/2)z/p` (SBA,
    Syntetos-Boylan 2005); TSB: :math:`d\leftarrow d+\beta(1[y_t>0]-d)`
    every period, forecast :math:`dz` (Teunter-Syntetos-Babai 2011).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Counts :math:`y_1, \dots, y_n` from 0, at least one positive; smoothing constants
    :math:`\alpha` (sizes, intervals) and :math:`\beta` (TSB probability) in (0, 1].

    **Estimator**

    Croston: at a period with :math:`y_t > 0` and :math:`q` periods since the previous
    positive one,

    .. math::

       z \leftarrow z + \alpha(y_t - z),\quad p \leftarrow p + \alpha(q - p);

    nothing changes at a zero. The forecast of every later period is :math:`\hat y = z/p`;
    SBA multiplies it by :math:`1 - \alpha/2`, which removes most of the bias of
    :math:`z/p` as an estimate of :math:`E[y]`. TSB updates at every period

    .. math::

       d \leftarrow d + \beta(\mathbf{1}[y_t > 0] - d),

    :math:`z` as Croston at positive periods, and forecasts :math:`\hat y = d z`. Starting
    values: :math:`z` the first positive count, :math:`p` its period number (the
    interval from the start), :math:`d = 1/p`; the recursions then run from the next
    period. The in-sample forecast of period :math:`t` uses :math:`y_1, \dots, y_{t-1}`
    (``NA`` up to the first positive count); ``mse`` is the mean squared one-step error
    over the periods that have a forecast. Point forecasts only: no interval.

    **Algorithm**

    One pass, :math:`O(n)`.

    **Assumptions**

    Demand sizes and intervals stationary (Croston, SBA) or with a slowly changing
    chance of demand (TSB). Croston's forecast is biased upwards; SBA is the usual
    correction. A series with no positive count is refused (the forecast would be 0
    without information).

    **Relation to other software**

    ``type = "croston"`` and ``"sba"`` run the recursions of ``tsintermittent::crost()``
    and ``type = "tsb"`` those of ``tsintermittent::tsb()``; their default starting
    values and their optimised smoothing constants differ from the fixed ones here.

    **References**

    Croston, J. D. (1972). Forecasting and stock control for intermittent demands.
    *Operational Research Quarterly* 23(3), 289-303.
    `https://doi.org/10.1057/jors.1972.50 <https://doi.org/10.1057/jors.1972.50>`__

    Syntetos, A. A. and Boylan, J. E. (2005). The accuracy of intermittent demand
    estimates. *International Journal of Forecasting* 21(2), 303-314.
    `https://doi.org/10.1016/j.ijforecast.2004.10.001
    <https://doi.org/10.1016/j.ijforecast.2004.10.001>`__

    Teunter, R. H., Syntetos, A. A. and Babai, M. Z. (2011). Intermittent demand:
    linking forecasting to inventory obsolescence. *European Journal of Operational
    Research* 214(3), 606-615. `https://doi.org/10.1016/j.ejor.2011.05.018
    <https://doi.org/10.1016/j.ejor.2011.05.018>`__

    .. rdoc end

    """
    return jcall("crstn", y=y, a=a, b=b, type=type, h=h)


def cpelt(y: Any, pen: Any = None, s2: Any = None, minseg: int = 1) -> Any:
    r"""Multiple changes in mean by PELT.

    The arguments and the result are those of R's ``cpelt()``: ``pen`` the
    penalty per change (default :math:`2\log n`), ``s2`` the noise
    variance (default :math:`(\mathrm{MAD}(\Delta y)/\sqrt2)^2`),
    ``minseg`` the shortest segment. The result has ``cpts``, ``seg``,
    ``cost``, ``pen``, ``s2``.


    .. rdoc begin

    Parameters
    ----------
    y
        The series in time order: finite numbers, at least two.
    pen
        The penalty per change: one number from 0. ``NULL`` (the default) is
        ``2 * log(length(y))``.
    s2
        The noise variance: one number above 0. ``NULL`` (the default) takes the robust
        estimate above, or the variance of ``y`` when that is 0, or 1 when both are 0.
    minseg
        The shortest segment: one whole number from 1. Default ``1``.

    Returns
    -------
    A list of class ``cpelt``: ``cpts`` the last period of every segment but the final
    one; ``seg``, a data frame (``start``, ``end``, ``n``, ``mean``); ``cost`` the
    penalised cost; ``pen``, ``s2``, ``minseg``; ``y``.

    .. rdoc end

    Notes
    -----
    Minimises :math:`\sum_i\sum_{t\in i}(y_t-\bar y_i)^2/\sigma^2+m\beta`
    exactly by optimal partitioning with the PELT pruning (Killick,
    Fearnhead and Eckley 2012).

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the series with the mean of each segment as a horizontal line and
    the changes as dotted vertical lines (the usual change-point display); it returns
    the segments.

    **Setting and notation**

    Values :math:`y_1, \dots, y_n` in time order; a segmentation
    :math:`0 = \tau_0 < \tau_1 < \dots < \tau_m < \tau_{m+1} = n` into :math:`m + 1` segments; noise
    variance :math:`\sigma^2`; penalty :math:`\beta` per change.

    **Estimator**

    .. math::

       \min_{m, \tau} \sum_{i=0}^{m} \frac{1}{\sigma^2} \sum_{t=\tau_i+1}^{\tau_{i+1}} (y_t - \bar y_{(\tau_i, \tau_{i+1}]})^2 + m\beta,

    twice the negative normal log-likelihood of a piecewise-constant mean with known
    variance plus the penalty. The default :math:`\beta = 2\log n` is the BIC charge for
    the two parameters a change adds (its place and the new mean); the default
    :math:`\sigma^2` is the robust estimate :math:`(\mathrm{MAD}(\Delta y)/\sqrt 2)^2`,
    which a change in mean hardly moves.

    **Algorithm**

    Optimal partitioning :math:`F(t) = \min_{s < t} [F(s) + C(y_{s+1:t}) + \beta]`,
    :math:`F(0) = -\beta`, with segment costs from cumulative sums of the centred series,
    and the PELT pruning: :math:`s` is dropped for good once
    :math:`F(s) + C(y_{s+1:t}) > F(t)` (valid because adding a change never raises this
    cost). Exact; :math:`O(n)` expected when changes are spread through the series,
    :math:`O(n^2)` at worst. Segments are at least ``minseg`` long.

    **Assumptions**

    Independent errors of constant variance around the segment means. Autocorrelated or
    overdispersed counts produce too many changes: raise ``pen`` or give ``s2`` from a
    model of the noise. The penalty sets the number of changes; no test or interval for
    the change places is given.

    **Relation to other software**

    With ``s2 = 1`` and ``pen = p``, the changes are those of
    ``changepoint::cpt.mean(y, method = "PELT", penalty = "Manual", pen.value = p)``.

    **References**

    Killick, R., Fearnhead, P. and Eckley, I. A. (2012). Optimal detection of
    changepoints with a linear computational cost. *Journal of the American Statistical
    Association* 107(500), 1590-1598. `https://doi.org/10.1080/01621459.2012.737745
    <https://doi.org/10.1080/01621459.2012.737745>`__

    Jackson, B., Scargle, J. D. et al. (2005). An algorithm for optimal partitioning of
    data on an interval. *IEEE Signal Processing Letters* 12(2), 105-108.
    `https://doi.org/10.1109/lsp.2001.838216
    <https://doi.org/10.1109/lsp.2001.838216>`__

    .. rdoc end

    """
    return jcall("cpelt", y=y, pen=pen, s2=s2, minseg=minseg)


def prepri(lam: Any, mu: Any, cs2: Any = 1) -> Any:
    r"""Preemptive-resume priority queue with one server.

    The arguments and the result are those of R's ``prepri()``: ``lam``
    and ``mu`` per class (highest priority first), ``cs2`` the squared
    coefficients of variation of service (``1/k`` for Erlang-k). The
    result has ``tab`` (a row per class), ``l`` and ``w``.


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each class, highest priority first: numbers from 0, at
        least one above 0.
    mu
        The service rate of each class: numbers above 0 (recycled).
    cs2
        The squared coefficient of variation of service of each class: numbers from 0
        (recycled; 1, the default, exponential; ``1/k`` Erlang-k).

    Returns
    -------
    A list of class ``prepri``: ``tab``, a data frame with a row per class (``cls``,
    ``lam``, ``mu``, ``cs2``, ``rho``, ``sig``, ``l``, ``w``, ``wq``); ``l`` the total
    number present; ``w`` the mean time in system over all arrivals.

    .. rdoc end

    Notes
    -----
    :math:`L^{(i)}=\frac{\rho_i}{1-\sigma_{i-1}}+\frac{\lambda_i\sum_{j\le i}
    \lambda_jE[S_j^2]}{2(1-\sigma_{i-1})(1-\sigma_i)}`,
    :math:`E[S^2]=(1+C^2)/\mu^2`, :math:`W^{(i)}=L^{(i)}/\lambda_i`
    (Shortle et al. 2018, section 4.4.3).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Classes :math:`i = 1, \dots, r` in order of priority (1 highest), Poisson arrivals
    :math:`\lambda_i`, service times :math:`S_i` with mean :math:`1/\mu_i` and squared
    coefficient of variation :math:`C_i^2`, so :math:`E[S_i^2] = (1 + C_i^2)/\mu_i^2`
    (Erlang-:math:`k`: :math:`C^2 = 1/k`); :math:`\rho_i = \lambda_i/\mu_i`,
    :math:`\sigma_i = \sum_{j \le i}\rho_j`, :math:`\sigma_0 = 0`.

    **Estimator**

    (Shortle et al. 2018, section 4.4.3; Avi-Itzhak and Naor 1963)

    .. math::

       L^{(i)} = \frac{\rho_i}{1-\sigma_{i-1}} + \frac{\lambda_i \sum_{j \le i}\lambda_j E[S_j^2]}{2(1-\sigma_{i-1})(1-\sigma_i)},

    :math:`W^{(i)} = L^{(i)}/\lambda_i`, and the delay beyond the class's own service
    :math:`W^{(i)} - 1/\mu_i` (``wq``: time waiting or interrupted). Class 1 is an M/G/1
    queue on its own. For two exponential classes this is the White and Christie (1958)
    result
    :math:`L^{(2)} = [\rho_2 - \rho_1\rho_2 + \rho_1\rho_2\mu_2/\mu_1]/[(1-\rho_1)(1-\rho_1-\rho_2)]`.

    **Algorithm**

    Closed form, :math:`O(r)`.

    **Assumptions**

    Poisson arrivals, independent service times, preemptive resume (with exponential
    service, resume and repeat are the same), one server, stability :math:`\sigma_r < 1`
    (refused otherwise). Means only.

    **Relation to other software**

    ``erlpri()`` gives the non-preemptive discipline. The book prints no worked numbers
    for this case; the tests check the White-Christie form and the M/G/1 limit.

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 4.4.3
    (preemptive priorities).

    Avi-Itzhak, B. and Naor, P. (1963). Some queuing problems with the service station
    subject to breakdown. *Operations Research* 11(3), 303-320.
    `https://doi.org/10.1287/opre.11.3.303 <https://doi.org/10.1287/opre.11.3.303>`__

    White, H. and Christie, L. S. (1958). Queuing with preemptive priorities or with
    breakdown. *Operations Research* 6(1), 79-95. `https://doi.org/10.1287/opre.6.1.79
    <https://doi.org/10.1287/opre.6.1.79>`__

    .. rdoc end

    """
    return jcall("prepri", lam=lam, mu=mu, cs2=cs2)


def jackcl(rt: Any, mu: Any, c: Any = 1, n: int = 1) -> Any:
    r"""Closed Jackson network by Buzen's convolution algorithm.

    The arguments and the result are those of R's ``jackcl()``: ``rt``
    the routing matrix (rows sum to 1), ``mu`` and ``c`` per node, ``n``
    the customers. The result has ``tab`` (a row per node), ``marg`` (the
    law of each node) and ``n``.


    .. rdoc begin

    Parameters
    ----------
    rt
        The routing matrix: square, entries from 0, rows summing to 1.
    mu
        The service rate of one server at each node: numbers above 0.
    c
        The servers of each node: whole numbers from 1 (default 1).
    n
        The customers in the network: one whole number from 1.

    Returns
    -------
    A list of class ``jackcl``: ``tab``, a data frame with a row per node (``node``,
    ``v``, ``c``, ``mu``, ``x``, ``l``, ``w``, ``util``); ``marg``, a matrix of the law
    of each node (rows nodes, columns 0 to ``n``); ``n``; ``rt``.

    .. rdoc end

    Notes
    -----
    :math:`v=vR`, :math:`v_1=1`, :math:`\rho_i=v_i/\mu_i`,
    :math:`f_i(n)=\rho_i^n/a_i(n)`; :math:`p(n)=\prod f_i(n_i)/G(N)`;
    :math:`p_i(n)=f_i(n)G_{-i}(N-n)/G(N)`; :math:`X_i=\mu_i\sum
    \min(n,c_i)p_i(n)` (Shortle et al. 2018, section 5.3; Buzen 1973).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`k` nodes, :math:`N` customers that never leave; node :math:`i` has
    :math:`c_i` servers of rate :math:`\mu_i`; a customer leaving node :math:`i` goes
    to :math:`j` with probability :math:`r_{ij}`, :math:`\sum_j r_{ij} = 1`. A node whose
    servers are the units at work (a node of operating machines) has :math:`c_i` = the
    units wanted at work and :math:`\mu_i` = their failure rate.

    **Estimator**

    Visit ratios :math:`v = vR`, :math:`v_1 = 1`; :math:`\rho_i = v_i/\mu_i`;
    :math:`f_i(n) = \rho_i^n / a_i(n)`, :math:`a_i(n) = n!` for :math:`n < c_i`,
    :math:`c_i^{n-c_i} c_i!` otherwise; then (Shortle et al. 2018, equations 5.17-5.20)

    .. math::

       p(n_1, \dots, n_k) = \frac{1}{G(N)} \prod_i f_i(n_i),\qquad G(N) = \sum_{n_1 + \dots + n_k = N} \prod_i f_i(n_i).

    The law of node :math:`i` is :math:`p_i(n) = f_i(n)\, G_{-i}(N - n) / G(N)` with
    :math:`G_{-i}` the constant of the network without node :math:`i`; its throughput
    :math:`X_i = \mu_i \sum_n \min(n, c_i) p_i(n)`, :math:`L_i = \sum_n n p_i(n)`,
    :math:`W_i = L_i/X_i`.

    **Algorithm**

    Buzen's recursion :math:`g_m(n) = \sum_{j=0}^{n} f_m(j)\, g_{m-1}(n - j)`, once over all
    nodes and once leaving out each node in turn; the :math:`\rho_i` are scaled by
    their largest (which leaves every probability unchanged) and the :math:`f_i`
    computed in logarithms, so large :math:`N` does not overflow. :math:`O(k^2 N^2)`.

    **Assumptions**

    Exponential service, routing independent of the past, every node reachable from
    every other (:math:`R` irreducible: refused otherwise).

    **Relation to other software**

    Reproduces Shortle et al. (2018) Example 5.4 (:math:`G(2) = 2.3086`) and the
    availabilities of Table 7.2 (Example 7.6).

    **References**

    Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018). *Fundamentals
    of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN 9781118943526. Section 5.3
    (closed Jackson networks, Buzen's algorithm, Example 5.4) and Section 7.6.1
    (Example 7.6, Table 7.2).

    Buzen, J. P. (1973). Computational algorithms for closed queueing networks with
    exponential servers. *Communications of the ACM* 16(9), 527-531.
    `https://doi.org/10.1145/362342.362345 <https://doi.org/10.1145/362342.362345>`__

    Gordon, W. J. and Newell, G. F. (1967). Closed queuing systems with exponential
    servers. *Operations Research* 15(2), 254-265.
    `https://doi.org/10.1287/opre.15.2.254 <https://doi.org/10.1287/opre.15.2.254>`__

    .. rdoc end

    """
    return jcall("jackcl", rt=rt, mu=mu, c=c, n=n)


def erltr(lam: Any, mu: float, c: Any, plen: float = 1, tgt: Any = None, days: int = 2,
          nmax: Any = None) -> Any:
    r"""Transient M(t)/M/s(t) queue: the delay a staffing plan achieves.

    The arguments and the result are those of R's ``erltr()``: ``lam``
    and ``c`` per period, ``plen`` the period length, ``tgt`` the target
    probability of delay. The result has ``tab`` (``pd``, ``lq``, ``pst``,
    ``ok`` per period), ``rel``, ``pdmax``, ``pdavg`` and ``path``.


    .. rdoc begin

    Parameters
    ----------
    lam
        The arrival rate of each period: numbers from 0.
    mu
        The service rate: one number above 0.
    c
        The servers of each period: whole numbers from 1 (recycled).
    plen
        The length of a period in the time unit of ``lam``: one number above 0. Default
        ``1``.
    tgt
        ``NULL`` (no target: ``rel`` and ``ok`` are ``NA``), or the target probability
        of delay: one number in (0, 1).
    days
        The repeats of the day computed: one whole number from 1. Default ``2``.
    nmax
        ``NULL`` (the default above) or the truncation of the state.

    Returns
    -------
    A list of class ``erltr``: ``tab``, a data frame with a row per period (``per``,
    ``lam``, ``c``, ``pd`` the probability of delay, ``lq``, ``pst`` the stationary
    Erlang C probability of the period, 1 when its load is not below its servers,
    ``ok``); ``rel`` the reliability (``NA`` without ``tgt``); ``pdmax``, ``pdavg``;
    ``path``, a data frame (``t``, ``pd``, ``lq``) on the step grid of the last day;
    ``tgt``.

    .. rdoc end

    Notes
    -----
    Forward equations :math:`p_n'=\lambda_jp_{n-1}-(\lambda_j+\min(n,s_j)\mu)
    p_n+\min(n+1,s_j)\mu p_{n+1}` by fourth-order Runge-Kutta over
    ``days`` repeats; :math:`\bar P_j` the period mean of
    :math:`P(N(t)\ge s_j)` (PASTA); reliability the share of periods with
    :math:`\bar P_j\le\alpha` (Green, Kolesar and Soares 2001).

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the probability of delay through the day, the stationary value of
    each period as steps beside it and the target as a dashed line (the comparison of
    Green, Kolesar and Soares 2001); it returns the path.

    **Setting and notation**

    Periods :math:`j = 1, \dots, J` of length :math:`\ell`, arrival rate :math:`\lambda_j`,
    servers :math:`s_j`, service rate :math:`\mu`; :math:`p_n(t) = P(N(t) = n)`.

    **Estimator**

    The forward equations of the birth-death chain, in period :math:`j`,

    .. math::

       p_n' = \lambda_j p_{n-1} - (\lambda_j + \min(n, s_j)\mu) p_n + \min(n + 1, s_j)\mu\, p_{n+1},

    run over ``days`` repeats of the day from the stationary law of period 1 (truncated
    at :math:`N`); the last day (close to the periodic steady state) is reported. In
    period :math:`j` the probability an arrival waits is, by PASTA, the time average
    :math:`\bar P_j = \ell^{-1}\int_j P(N(t) \ge s_j)\,dt`; likewise the mean queue
    :math:`\bar L_{q,j}`. With a target :math:`\alpha`, period :math:`j` meets it when
    :math:`\bar P_j \le \alpha`; the reliability is the share of periods that meet it;
    ``pdmax`` is :math:`\max_j \bar P_j` and ``pdavg`` the arrival-weighted mean
    :math:`\sum \lambda_j \bar P_j / \sum \lambda_j`.

    **Algorithm**

    Classical fourth-order Runge-Kutta with a fixed step
    :math:`h \le 1/(4(\max_j\lambda_j + \max_j s_j \mu))` that divides every period (well
    inside the stability region), the state space truncated at :math:`N` (the most
    present: default :math:`\max_j s_j + \lceil 10\sqrt{\max_j \lambda_j/\mu}\rceil + 60`)
    with no arrivals at :math:`N`; time averages by the trapezoid rule on the step
    grid. A warning is given if :math:`P(N = N_{max}) > 10^{-8}` at any step.
    :math:`O(J \ell N / h)`.

    **Assumptions**

    Poisson arrivals at a rate constant within each period, exponential service, no
    abandonment, and when :math:`s` drops the service rate falls at once to
    :math:`\min(n, s_j)\mu` (calls beyond the new servers wait again: the convention of
    the Markovian tests), a day that repeats.

    **Relation to other software**

    With constant :math:`\lambda` and :math:`s` the result converges to the Erlang C
    probability of ``erlq()``. See ``erlmap()`` for reliability over a grid of
    sinusoidal arrival patterns.

    **References**

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research* 49,
    549-564. Sections 3-5. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management* 16(1), 13-39. Section 4.
    `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__

    .. rdoc end

    """
    return jcall("erltr", lam=lam, mu=mu, c=c, plen=plen, tgt=tgt, days=days, nmax=nmax)


def erlmap(lbar: float, ra: Any, mu: Any, tgt: float, np: int = 24, plen: float = 1,
           days: int = 2) -> Any:
    r"""Reliability of stationary (SIPP) staffing over a grid of
    sinusoidal demands.

    The arguments and the result are those of R's ``erlmap()``. The
    result has ``tab`` (``ra``, ``mu``, ``rel``, ``pdmax``, ``pdavg``,
    ``need``).


    .. rdoc begin

    Parameters
    ----------
    lbar
        The daily mean arrival rate: one number above 0.
    ra
        The relative amplitudes: numbers in [0, 1].
    mu
        The service rates: numbers above 0.
    tgt
        The target probability of delay: one number in (0, 1).
    np
        The periods of the day: one whole number from 2. Default ``24``.
    plen
        The period length: one number above 0. Default ``1``.
    days
        The repeats of the day: one whole number from 1. Default ``2``.

    Returns
    -------
    A list of class ``erlmap``: ``tab``, a data frame with a row per grid point
    (``ra``, ``mu``, ``rel``, ``pdmax``, ``pdavg``, ``need`` the server-periods of the
    staffing); ``tgt``; ``lbar``.

    .. rdoc end

    Notes
    -----
    :math:`\lambda_j=\bar\lambda(1+R_A\frac{J}{2\pi}[\cos\frac{2\pi(j-1)}{J}-
    \cos\frac{2\pi j}{J}])`; :math:`s_j` the least :math:`s` with Erlang C
    :math:`\le\alpha`; then ``erltr``.

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the reliability against the relative amplitude, one line per
    service rate (the layout of the reliability figures of Green, Kolesar and Soares
    2001); it returns the table.

    **Setting and notation**

    Daily mean rate :math:`\bar\lambda`, relative amplitude :math:`R_A`, :math:`J`
    periods of length :math:`\ell`, cycle :math:`T = J\ell`:
    :math:`\lambda(t) = \bar\lambda(1 + R_A\sin(2\pi t/T))`; each period takes its exact
    mean

    .. math::

       \lambda_j = \bar\lambda\Big(1 + R_A\frac{T}{2\pi\ell}\big[\cos \tfrac{2\pi(j-1)}{J} - \cos\tfrac{2\pi j}{J}\big]\Big).

    **Estimator**

    SIPP staffing: :math:`s_j = \min\{s > \lambda_j/\mu : C(s, \lambda_j/\mu) \le \alpha\}`;
    then ``erltr()`` gives the achieved :math:`\bar P_j` and the reliability, the share
    of periods with :math:`\bar P_j \le \alpha`.

    **Algorithm**

    One ``erltr()`` run per grid point (Runge-Kutta, see there); the cost grows with
    :math:`\bar\lambda/\mu` and the grid size.

    **Assumptions**

    Those of ``erltr()``; the stationary staffing ignores the lag of the load behind
    the arrivals, which is what the map exposes (low reliability for slow service and
    large amplitude).

    **References**

    Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP approach for
    staffing service systems that have cyclic demands. *Operations Research* 49(4),
    549-564. `https://doi.org/10.1287/opre.49.4.549.11228
    <https://doi.org/10.1287/opre.49.4.549.11228>`__

    Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with time-varying demand
    when setting staffing requirements for a service system. *Production and Operations
    Management* 16(1), 13-39. `https://doi.org/10.1111/j.1937-5956.2007.tb00164.x
    <https://doi.org/10.1111/j.1937-5956.2007.tb00164.x>`__

    .. rdoc end

    """
    return jcall("erlmap", lbar=lbar, ra=ra, mu=mu, tgt=tgt, np=np, plen=plen, days=days)


def ediv(x: Any, sig: float = 0.05, nperm: int = 199, minseg: int = 30, alpha: float = 1,
         seed: Any = None) -> Any:
    r"""Multiple change points in distribution by energy statistics
    (e-divisive).

    The arguments and the result are those of R's ``ediv()``; outside R
    ``seed`` is needed. The result has ``cpts``, ``seg``, ``found``
    (``cpt``, ``q``, ``p``) and ``seed``.


    .. rdoc begin

    Parameters
    ----------
    x
        The series: finite numbers in time order, or a matrix with a row per time. For
        ``plot()``, an ``ediv`` result.
    sig
        The significance level of each split: one number in (0, 1]. Default ``0.05``.
    nperm
        The permutations of each test: one whole number from 1. Default ``199``.
    minseg
        The shortest segment: one whole number from 2. Default ``30``.
    alpha
        The distance index: one number in (0, 2]. Default ``1``.
    seed
        ``NULL`` (the default: drawn from R's generator, so ``set.seed()`` fixes it) or
        the seed of the permutations: a whole number from 0 to 2147483647.

    Returns
    -------
    A list of class ``ediv``: ``cpts`` the last time of every segment but the final
    one, in time order; ``seg``, a data frame (``start``, ``end``, ``n``); ``found``, a
    data frame of the splits in the order found (``cpt``, ``q``, ``p``), with the first
    split not kept as its last row (``cpt`` ``NA`` when no segment can be split);
    ``x``; ``seed`` and the arguments.

    .. rdoc end

    Notes
    -----
    :math:`\hat E=\frac{2}{nm}\sum|X_i-Y_j|^\alpha-\binom n2^{-1}\sum_{i<k}
    |X_i-X_k|^\alpha-\binom m2^{-1}\sum_{j<k}|Y_j-Y_k|^\alpha`,
    :math:`\hat Q=\frac{nm}{n+m}\hat E`, maximised over
    :math:`\tau,\kappa`; splits kept while the within-segment permutation
    p-value :math:`(1+\#\{\hat Q^{(r)}\ge\hat Q\})/(R+1)\le` ``sig``
    (Matteson and James 2014).

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the series (the first column of a matrix) coloured by segment with
    the changes as dotted lines; it returns the segments.

    **Setting and notation**

    Observations :math:`Z_1, \dots, Z_T` in time order (numbers, or rows of a matrix),
    :math:`|\cdot|` the Euclidean distance, an index :math:`\alpha \in (0, 2)`. For
    samples :math:`X` of size :math:`n` and :math:`Y` of size :math:`m`

    .. math::

       \hat E(X, Y; \alpha) = \frac{2}{nm}\sum_{i,j}|X_i - Y_j|^\alpha - \binom{n}{2}^{-1}\sum_{i<k}|X_i - X_k|^\alpha - \binom{m}{2}^{-1} \sum_{j<k}|Y_j - Y_k|^\alpha,

    an estimate of the energy distance, which is 0 exactly when the two laws agree (for
    :math:`\alpha < 2`), and :math:`\hat Q = \frac{nm}{n+m} \hat E`.

    **Estimator**

    In a segment :math:`a..b` the best split maximises :math:`\hat Q` of
    :math:`X = Z_{a..\tau}` and :math:`Y = Z_{\tau+1..\kappa}` over :math:`\tau` and
    :math:`\kappa \le b`, both segments at least ``minseg`` long. Among the current
    segments the one with the largest :math:`\hat Q` is split at its :math:`\hat\tau`,
    provided the permutation p-value
    :math:`\hat p = (1 + \#\{r : \hat Q^{(r)} \ge \hat Q\})/(R + 1)` is at most ``sig``, where
    :math:`\hat Q^{(r)}` is the same maximum (over all segments) after the observations
    are permuted within each current segment. The search stops at the first split that
    is not significant.

    **Algorithm**

    The distance matrix once (:math:`O(T^2)` memory), its column cumulative sums for
    each permutation, and for each :math:`\tau` the sums over :math:`\kappa` as
    cumulative sums, so one best split costs :math:`O(T^2)`; :math:`O(kRT^2)` in all
    for :math:`k` changes. Permutations come from the package generator (``cunif()``,
    from ``seed``): the same seed gives the same result in every language.

    **Assumptions**

    Independent observations within segments (serial dependence inflates the statistic
    and the number of changes); finite :math:`\alpha`-th moments. Change places are
    point estimates; the p-values are those of the sequential tests.

    **Relation to other software**

    The method of ``ecp::e.divisive()`` (defaults ``sig.lvl = 0.05``, ``R = 199``,
    ``min.size = 30``, ``alpha = 1`` there and here); results can differ through the random
    permutations.

    **References**

    Matteson, D. S. and James, N. A. (2014). A nonparametric approach for multiple
    change point analysis of multivariate data. *Journal of the American Statistical
    Association* 109(505), 334-345. `https://doi.org/10.1080/01621459.2013.849605
    <https://doi.org/10.1080/01621459.2013.849605>`__

    Szekely, G. J. and Rizzo, M. L. (2005). Hierarchical clustering via joint
    between-within distances: extending Ward's minimum variance method. *Journal of
    Classification* 22(2), 151-183. `https://doi.org/10.1007/s00357-005-0012-9
    <https://doi.org/10.1007/s00357-005-0012-9>`__

    .. rdoc end

    """
    return jcall("ediv", x=x, sig=sig, nperm=nperm, minseg=minseg, alpha=alpha, seed=seed)


def etsfit(y: Any, per: int = 1, model: str = "ZZZ", damped: Any = None, ic: str = "aicc",
           h: int = 10, level: float = 0.95, nsim: int = 1000, seed: Any = None) -> Any:
    r"""Exponential smoothing state-space models (ETS) with automatic
    selection by information criterion.

    The arguments and the result are those of R's ``etsfit()``; outside R
    ``seed`` is needed. The result has ``model``, ``par``, ``init``,
    ``fit``, ``res``, ``sigma2``, ``loglik``, ``aic``, ``aicc``, ``bic``,
    ``k``, ``tab`` (every candidate) and ``fc`` (``h``, ``mean``, ``lo``,
    ``hi``).


    .. rdoc begin

    Parameters
    ----------
    y
        The series, oldest first: finite numbers, at least 4.
    per
        The season length: one whole number from 1 (1: no season). Default ``1``.
    model
        ``"ZZZ"`` (default: choose every letter) or three letters, each of error
        ``A``/``M``/``Z``, trend ``N``/``A``/``Z`` and season ``N``/``A``/``M``/``Z``
        (``Z`` chooses).
    damped
        ``NULL`` (both), ``TRUE`` or ``FALSE``: whether the trend is damped (only with
        a trend).
    ic
        ``"aicc"`` (default), ``"aic"`` or ``"bic"``.
    h
        The steps to forecast: one whole number from 1. Default ``10``.
    level
        The level of the prediction intervals: one number in (0, 1). Default ``0.95``.
    nsim
        The simulated paths for the intervals: one whole number from 10. Default
        ``1000``.
    seed
        ``NULL`` (drawn) or the seed of the simulated paths.

    Returns
    -------
    A list of class ``etsfit``: ``model`` the chosen name (as ``"ETS(A,Ad,N)"``);
    ``par`` (``alpha``, ``beta``, ``gamma``, ``phi``, ``NA`` where absent); ``init``
    (``l``, ``b``, then the seasonal starts); ``fit``, ``res`` the one-step forecasts
    and innovations; ``sigma2``; ``loglik``, ``aic``, ``aicc``, ``bic``, ``k``; ``tab``
    the criteria of every candidate fitted; ``fc``, a data frame (``h``, ``mean``,
    ``lo``, ``hi``); ``y``, ``per``, ``level``, ``seed``, ``ic``.

    .. rdoc end

    Notes
    -----
    Innovations form (Hyndman et al. 2008, Table 2.3): :math:`\mu_t` from
    :math:`B=\ell_{t-1}+\phi b_{t-1}` and :math:`S=s_{t-m}`;
    :math:`\varepsilon_t=y_t-\mu_t` or :math:`(y_t-\mu_t)/\mu_t`;
    :math:`-2\ell=n\log(2\pi\hat\sigma^2)+n+2\sum\log|r_t|`; AICc
    selection as Hyndman and Khandakar (2008); intervals from simulated
    paths.

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the series with the one-step fit and the forecasts with their
    interval shaded; it returns the forecasts.

    **Setting and notation**

    Series :math:`y_1, \dots, y_n`, season length :math:`m`; states level :math:`\ell_t`,
    trend :math:`b_t`, seasonal :math:`s_t`; smoothing parameters
    :math:`\alpha, \beta, \gamma`, damping :math:`\phi` (1 without damping). Write
    :math:`B = \ell_{t-1} + \phi b_{t-1}` (:math:`\ell_{t-1}` without trend),
    :math:`S = s_{t-m}`.

    **Estimator**

    One-step forecast :math:`\mu_t = B`, :math:`B + S` or :math:`BS` (no, additive,
    multiplicative season). Additive error: :math:`\varepsilon_t = y_t - \mu_t`;
    multiplicative: :math:`\varepsilon_t = (y_t - \mu_t)/\mu_t`. With :math:`r_t = 1`
    (additive error) or :math:`\mu_t` (multiplicative error) and, for the level,
    :math:`q_t = 1`, :math:`1` or :math:`1/S` (season none, additive, multiplicative)
    under an additive error and :math:`B`, :math:`B + S`, :math:`B` under a
    multiplicative one, the updates are (Hyndman et al. 2008, Table 2.3)

    .. math::

       \ell_t = B + \alpha q_t \varepsilon_t,\quad b_t = \phi b_{t-1} + \beta q_t \varepsilon_t,

    and :math:`s_t = S + \gamma\varepsilon_t` (A, additive season),
    :math:`S + \gamma\varepsilon_t/B` (A, multiplicative season),
    :math:`S + \gamma(B + S)\varepsilon_t` (M, additive season),
    :math:`S(1 + \gamma\varepsilon_t)` (M, multiplicative season). The Gaussian
    log-likelihood with :math:`\hat\sigma^2 = \sum \varepsilon_t^2/n` profiled out is

    .. math::

       -2\ell = n\log(2\pi\hat\sigma^2) + n + 2\sum_t \log|r_t|,

    maximised over the smoothing parameters, :math:`\phi` and the starting level and
    trend; with :math:`k` the number of those, plus :math:`m - 1` for the seasonal starts
    and one for :math:`\sigma^2`, :math:`AIC = -2\ell + 2k`,
    :math:`AICc = AIC + 2k(k+1)/(n-k-1)`, :math:`BIC = -2\ell + k\log n`.

    **Algorithm**

    Starting states: with a season, the classical decomposition of the first two
    seasons that ``hwfc()`` uses (the seasonal starts are kept fixed, normalised to sum
    0 or average 1); without, the level and trend of a least-squares line through the
    first :math:`\min(10, n)` values (the level their mean without a trend). The
    smoothing parameters are mapped to the usual region :math:`0 < \alpha < 1`,
    :math:`0 < \beta < \alpha`, :math:`0 < \gamma < 1 - \alpha`, :math:`0.8 \le \phi \le 0.98` by
    logistic transforms and, with the starting level and trend, optimised by the
    Nelder-Mead search of ``hwfc()`` (deterministic, tolerance :math:`10^{-10}`, at
    most 2000 evaluations). A model whose recursion gives a non-positive :math:`\mu_t`
    or level under a multiplicative component scores :math:`+\infty`. Candidates: every
    combination of error A/M, trend N/A/Ad and season N/A/M (season only when
    :math:`m > 1` and :math:`n \ge 2m`), less the additive-error multiplicative-season
    models (numerically unstable, as Hyndman and Khandakar exclude them) and, for
    series with a value :math:`\le 0`, every multiplicative one. Forecasts: the mean
    path with :math:`\varepsilon = 0` (the exact mean for additive models, the usual
    point forecast otherwise) and intervals from ``nsim`` simulated paths with normal
    innovations of variance :math:`\hat\sigma^2` drawn from the package generator
    (``cunif()``, from ``seed``).

    **Assumptions**

    Independent Gaussian innovations of constant variance (relative to the level for
    multiplicative errors); a stable season of known length. The information criteria
    compare models fitted to the same data; the choice is a point estimate and its
    uncertainty is not in the intervals.

    **Relation to other software**

    The model family, recursions, likelihood and selection of ``forecast::ets()``;
    ``forecast::ets()`` also optimises the seasonal starts and uses its own starting
    heuristics, so its estimates and sometimes its choice can differ. The Holt-Winters
    model fitted by least squares is ``hwfc()``.

    **References**

    Hyndman, R. J. and Khandakar, Y. (2008). Automatic time series forecasting: the
    forecast package for R. *Journal of Statistical Software* 27(3), 1-22.
    `https://doi.org/10.18637/jss.v027.i03 <https://doi.org/10.18637/jss.v027.i03>`__

    Hyndman, R. J., Koehler, A. B., Ord, J. K. and Snyder, R. D. (2008). *Forecasting
    with Exponential Smoothing: The State Space Approach*. Springer, Berlin. Chapter 2
    (Table 2.3) and Chapter 5. `https://doi.org/10.1007/978-3-540-71918-2
    <https://doi.org/10.1007/978-3-540-71918-2>`__

    Hyndman, R. J., Koehler, A. B., Snyder, R. D. and Grose, S. (2002). A state space
    framework for automatic forecasting using exponential smoothing methods.
    *International Journal of Forecasting* 18(3), 439-454.
    `https://doi.org/10.1016/S0169-2070(01)00110-8
    <https://doi.org/10.1016/S0169-2070(01)00110-8>`__

    .. rdoc end

    """
    return jcall("etsfit", y=y, per=per, model=model, damped=damped, ic=ic, h=h, level=level,
                 nsim=nsim, seed=seed)


def tfarim(y: Any, x: Any = None, tf: Any = None, order: Any = (0, 0, 0), mean: Any = None,
           xnew: Any = None, level: float = 0.95) -> Any:
    r"""Transfer-function and intervention ARIMA models (Box-Jenkins).

    The arguments and the result are those of R's ``tfarim()``: ``x`` the
    inputs (a row per time), ``tf`` a row ``(r, s, b)`` per input,
    ``order`` the ARIMA orders of the noise, ``xnew`` future inputs. The
    result has ``coef`` (``term``, ``est``, ``se``, ``z``, ``p``),
    ``vcov``, ``sigma2``, ``sse``, ``res``, ``fit``, ``eff`` and ``fc``.


    .. rdoc begin

    Parameters
    ----------
    y
        The series, oldest first: finite numbers.
    x
        ``NULL`` (default; no inputs: an ARIMA model of ``y``), or the inputs: a
        numeric vector, matrix or data frame with a row per time (a step:
        ``as.numeric(seq_along(y) >= t0)``). For ``plot()``, a result of ``tfarim()``.
    tf
        The orders of each input: ``NULL`` (all (0, 0, 0)), or a matrix (or one vector)
        with a row ``c(r, s, b)`` per input, whole numbers from 0.
    order
        The ARIMA orders ``c(p, d, q)`` of the noise (default ``c(0, 0, 0)``).
    mean
        ``TRUE`` to fit :math:`\mu` (default when ``d`` is 0).
    xnew
        ``NULL`` (default; no forecasts), or the inputs of the periods to forecast (a
        row per period; with no inputs, ``matrix(0, h, 0)`` for ``h`` periods).
    level
        The level of the forecast intervals: one number in (0, 1). Default 0.95.

    Returns
    -------
    A list of class ``tfarim``: ``coef``, a data frame (``term``, ``est``, ``se``,
    ``z``, ``p``); ``vcov``; ``sigma2``; ``sse``; ``n`` the residuals used; ``res``;
    ``fit`` (:math:`y_t - a_t`, ``NA`` before the residuals start); ``eff``, a matrix of
    the effect path :math:`u_{k,t}` of each input; ``fc`` (``h``, ``mean``, ``se``,
    ``lo``, ``hi``) when ``xnew`` is given; ``conv``; ``y``, ``tf``, ``order``.

    .. rdoc end

    Notes
    -----
    :math:`y_t=\mu+\sum_k\frac{\omega_k(B)}{\delta_k(B)}B^{b_k}x_{k,t}+N_t`,
    :math:`\phi(B)\nabla^dN_t=\theta(B)a_t`, fitted by conditional least
    squares; covariance from the numerical Hessian of
    :math:`\frac{n_a}{2}\log(S/n_a)`; forecast errors
    :math:`\hat\sigma(\sum_{j<h}\psi_j^2)^{1/2}`.

    .. rdoc begin

    From the R help page:

    ``plot()`` draws the series with the fitted values and, below, the estimated effect
    path of each input (the dynamic response to an intervention); it returns the effect
    matrix invisibly.

    **Setting and notation**

    Series :math:`y_t`, :math:`t = 1, \dots, n`; inputs :math:`x_{k,t}`,
    :math:`k = 1, \dots, K` (0 before :math:`t = 1`); :math:`B` the backshift operator,
    :math:`\nabla = 1 - B`. Input :math:`k` has orders :math:`(r_k, s_k, b_k)`: denominator,
    numerator, delay.

    **Estimator**

    .. math::

       y_t = \mu + \sum_k \frac{\omega_k(B)}{\delta_k(B)} B^{b_k} x_{k,t} + N_t,\qquad \phi(B)\nabla^d N_t = \theta(B) a_t,

    with :math:`\omega(B) = \omega_0 - \omega_1 B - \dots - \omega_s B^s`,
    :math:`\delta(B) = 1 - \delta_1 B - \dots - \delta_r B^r` (Box, Jenkins and Reinsel 2008,
    Chapters 11-13), :math:`\phi(B) = 1 - \phi_1 B - \dots`,
    :math:`\theta(B) = 1 + \theta_1 B + \dots` (the sign of ``stats::arima()``), :math:`a_t`
    white noise of variance :math:`\sigma^2`, and :math:`\mu` present only when
    :math:`d = 0`. The effect of input :math:`k`,
    :math:`u_{k,t} = \sum_i \delta_{k,i} u_{k,t-i} + \omega_{k,0} x_{k,t-b} - \sum_j \omega_{k,j} x_{k,t-b-j}`,
    starts from 0. With :math:`w_t = \nabla^d(y_t - \sum_k u_{k,t})`, the residuals
    :math:`a_t = w_t - \mu - \sum_i \phi_i(w_{t-i} - \mu) - \sum_j \theta_j a_{t-j}` for :math:`t > p`
    (earlier :math:`a` = 0), and the parameters minimise :math:`S = \sum a_t^2`
    (conditional sum of squares). :math:`\hat\sigma^2 = S/(n_a - k)` over the :math:`n_a`
    residuals and :math:`k` parameters.

    **Variance**

    The covariance of the estimates is the inverse of the numerical Hessian of
    :math:`\tfrac{n_a}{2}\log(S/n_a)` (central second differences, steps
    :math:`10^{-4}\max(1, |z_j|)`; all ``NA`` when it is singular), the large-sample
    result for conditional least squares; ``z`` and ``p`` are the Wald statistics
    against 0 (normal). Forecasts given future inputs ``xnew`` continue the effect
    recursion and the ARIMA noise with future :math:`a` = 0; their standard errors are
    :math:`\hat\sigma(\sum_{j<h}\psi_j^2)^{1/2}` with :math:`\psi` the weights of
    :math:`\theta(B)/(\phi(B) \nabla^d)` (input coefficients taken as known).

    **Algorithm**

    Starting values: :math:`\omega_{k,0}` and :math:`\mu` from least squares of
    :math:`\nabla^d y_t` on the differenced delayed inputs (the normal equations; all 0
    when they are singular), every other parameter 0. The Nelder-Mead search of
    ``hwfc()`` (tolerance :math:`10^{-10}`, at most 5000 evaluations) minimises
    :math:`\tfrac{n_a}{2}\log(S/n_a)` over the raw parameters; stationarity and
    invertibility are not imposed (check the estimates). :math:`O(n k)` per evaluation.
    The fit is compiled in the C++ core: R and the command line run the same code.

    **Assumptions**

    Inputs fixed (exogenous) and known for the whole period; the noise independent of
    the inputs; Gaussian or at least homoscedastic white innovations; correct orders
    (identify them from the cross-correlation of prewhitened series, or from the shape
    the intervention is expected to have: a step through :math:`\omega_0/(1 - \delta_1 B)`
    rises gradually to :math:`\omega_0/(1 - \delta_1)`). Conditional least squares
    ignores the first :math:`d + p` values in the fit.

    **Relation to other software**

    With every input of orders (0, 0, 0) the model is regression with ARIMA errors, the
    model of ``stats::arima(y, order, xreg = x, method = "CSS")``, whose estimates it
    reproduces up to the optimiser's tolerance; ``TSA::arimax()`` fits the same
    transfer functions by maximum likelihood. ``itsreg()`` gives segmented regression
    for an interrupted series; ``sarfc()`` seasonal ARIMA without inputs.

    **References**

    Box, G. E. P., Jenkins, G. M. and Reinsel, G. C. (2008). *Time Series Analysis:
    Forecasting and Control*, 4th ed. Wiley, Hoboken. Chapters 11-13 (transfer function
    models, their fitting, intervention analysis). ISBN 978-0-470-27284-8.
    `https://doi.org/10.1002/9781118619193 <https://doi.org/10.1002/9781118619193>`__

    Box, G. E. P. and Tiao, G. C. (1975). Intervention analysis with applications to
    economic and environmental problems. *Journal of the American Statistical
    Association* 70(349), 70-79. `https://doi.org/10.1080/01621459.1975.10480264
    <https://doi.org/10.1080/01621459.1975.10480264>`__

    .. rdoc end

    """
    return jcall("tfarim", y=y, x=x, tf=tf, order=list(order), mean=mean, xnew=xnew, level=level)
