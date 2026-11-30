# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
           cyc: Any = 24, ph: Any = 0, nrec: Any = 288, nint: Any = 48) -> Any:
    r"""Staffing for cyclic demand: SIPP and its variants, evaluated exactly.

    The arguments and the result are those of R's ``erlcyc()``.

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
                 mx=mx, pat=pat, cyc=cyc, ph=ph, nrec=nrec, nint=nint)


def erlinf(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, cyc: Any = 24, ph: Any = 0,
           n: Any = 288) -> Any:
    r"""The infinite-server offered load of a periodic arrival rate.

    The arguments and the result are those of R's ``erlinf()``.

    Notes
    -----
    :math:`m' = \lambda(t) - \mu m`; for the sinusoid
    :math:`m(t) = (\bar\lambda/\mu)(1 + R_A\delta\sin\omega(t - \phi - L))`,
    :math:`\delta = \mu/\sqrt{\mu^2+\omega^2}`,
    :math:`L = \arctan(\omega/\mu)/\omega` (Eick, Massey and Whitt 1993;
    Green, Kolesar and Whitt 2007, eq. 4.5); for steps exponential within
    cells, periodic start :math:`M/(1 - e^{-\mu T})`.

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
    """
    return jcall("erlrel", mu=mu, rho=rho, ra=ra, plen=plen, tgt=tgt, rules=rules, lag=lag, mx=mx, cyc=cyc,
                 nrec=nrec, nint=nint)


def erlisa(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, tgt: Any = 0.2, plen: Any = 1,
           pat: Any = None, cyc: Any = 24, ph: Any = 0, nrec: Any = 288, nint: Any = 48, maxit: Any = 50,
           tol: Any = 0) -> Any:
    r"""Iterative staffing for a time-varying queue, evaluated exactly.

    The arguments and the result are those of R's ``erlisa()``.

    Notes
    -----
    :math:`s_0 = N`; :math:`s_{n+1}(t_j) = \min\{s \ge 1 : P(Q_n(t_j) \ge s)
    \le \alpha\}` with the exact periodic law of :math:`Q_n` under
    :math:`s_n` (Green, Kolesar and Whitt 2007, eq. 4.15; Feldman et al.
    2008, with the exact evaluator in place of simulation); stop when the
    largest change is at most ``tol``.
    """
    return jcall("erlisa", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, tgt=tgt, plen=plen, pat=pat, cyc=cyc, ph=ph,
                 nrec=nrec, nint=nint, maxit=maxit, tol=tol)
