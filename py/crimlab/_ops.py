# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Police operations and traffic through clab_jrun() (cli/jops.inc): queues
of call-taking and dispatch, staffing, shift arithmetic, demand profiles and
forecasts, and the exposure and safety measures of road sections; the
functions of R of the same names, as in ``_j``. Each docstring carries the
formulas of the R help page in short; the R page has them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def erlq(lam: Any, mu: Any = 1, c: Any = None, t: Any = 0, pat: Any = None) -> Any:
    r"""Queue measures of call-taking and dispatch: Erlang B, C and A.

    The arguments and the result are those of R's ``erlq()``: every argument
    one value per period (recycled); ``lam`` arrivals and ``mu`` services per
    unit of time, ``c`` servers, ``t`` the answer-time target, ``pat`` the
    mean patience (Erlang A) or None (Erlang C).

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

    Examples
    --------
    >>> r = erlq([20, 40, 80], mu=15, c=[3, 5, 8], t=15 / 3600)
    >>> [round(v, 6) for v in r["tab"]["pw"]]
    [0.180791, 0.161635, 0.220858]
    """
    return jcall("erlq", lam=lam, mu=mu, c=c, t=t, pat=pat)


def erlstf(lam: Any, mu: Any = 1, tgt: Any = 0.8, t: Any = 0, by: Any = "sl", pat: Any = None,
           cmax: Any = None) -> Any:
    r"""Staff each period needs: period-by-period Erlang staffing.

    The arguments and the result are those of R's ``erlstf()``.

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
    a fast rise in load (Green, Kolesar and Whitt 2007).

    Examples
    --------
    >>> r = erlstf([100, 400], mu=1, tgt=0.2, by="pw")
    >>> r["tab"]["c"], r["tab"]["csr"]
    ([111, 422], [111, 422])
    """
    return jcall("erlstf", lam=lam, mu=mu, tgt=tgt, t=t, by=by, pat=pat, cmax=cmax)


def srfac(len: Any = 8, off: Any = None, aww: Any = None, days: Any = 365, cover: Any = 24,
          posts: Any = 1, wage: Any = None, otx: Any = 1.5, short: Any = 0) -> Any:
    r"""Shift-relief factor: officers to assign for each one on duty.

    The arguments and the result are those of R's ``srfac()``.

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

    Examples
    --------
    >>> r = srfac([8, 10, 12], [1222.5, 1950.5, 2704])
    >>> [round(v, 4) for v in r["tab"]["srf"]]
    [1.7202, 2.1477, 2.6134]
    """
    return jcall("srfac", len=len, off=off, aww=aww, days=days, cover=cover, posts=posts,
                 wage=wage, otx=otx, short=short)


def ptstaf(cfs: Any, tpc: Any, bkup: Any = 0, plen: Any = 8, days: Any = 365,
           share: Any = 1 / 3, srf: Any = 1, on: Any = None) -> Any:
    r"""Patrol officers from workload: the performance-based staffing model.

    The arguments and the result are those of R's ``ptstaf()``.

    Notes
    -----
    Workload :math:`W = n(1+b)s` officer-hours (calls, back-up share, hours
    per call); officers busy :math:`B = W/(hd)` (hours of the period a day
    times days covered); on duty :math:`N = B/q` for a share :math:`q` of
    time on calls; to assign :math:`N\,\mathrm{SRF}`, rounded up; saturation
    index :math:`B/O` with ``on`` :math:`O` (Wilson and Weiss 2014; McCabe,
    ICMA; Stenzel 1993).

    Examples
    --------
    >>> r = ptstaf([3673, 5280, 2124], tpc=1, days=365, share=0.25, srf=1.8)
    >>> r["tab"]["nint"], r["tot"]
    ([10, 14, 6], 30)
    """
    return jcall("ptstaf", cfs=cfs, tpc=tpc, bkup=bkup, plen=plen, days=days, share=share,
                 srf=srf, on=on)


def shmin(dem: Any, len: Any = 8, start: Any = None, srf: Any = None) -> Any:
    r"""Fewest shifts that cover an hourly staffing curve.

    The arguments and the result are those of R's ``shmin()``.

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

    Examples
    --------
    >>> d = [6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10, 11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7]
    >>> r = shmin(d, len=8)
    >>> r["tot"], r["lb"]
    (27, 26)
    """
    return jcall("shmin", dem=dem, len=len, start=start, srf=srf)


def rotcov(pat: Any = "pitman", len: Any = 12, start: Any = 7, off: Any = 0, size: Any = 1,
           need: Any = None) -> Any:
    r"""Cover produced by a shift rotation.

    The arguments and the result are those of R's ``rotcov()``.

    Notes
    -----
    Squad :math:`k` works hours :math:`[24t + s_k, 24t + s_k + L)` of each
    day :math:`t` with :math:`p_{(t + o_k) \bmod C} = 1`, over
    :math:`H = \mathrm{lcm}(C, 7)` days; average week
    :math:`L (\sum p / C) 7` hours; squads of one for 24-hour cover
    :math:`(C/\sum p)(24/L)`; with ``need``, staff-hours a week short
    :math:`\sum \max(r - c, 0)/(H/7)` and in surplus. Presets "5-2",
    "4-4", "5-3", "pitman" (2-2-3).

    Examples
    --------
    >>> r = rotcov("pitman", 12, start=[7, 7, 19, 19], off=[0, 7, 0, 7])
    >>> r["wkh"], r["nsq"], min(r["cov"]), max(r["cov"])
    (42, 4, 1, 1)
    """
    return jcall("rotcov", pat=pat, len=len, start=start, off=off, size=size, need=need)


def howprf(time: Any, w: Any = None, tz: Any = 0, from_: Any = None, to: Any = None,
           level: Any = 0.95, narm: Any = False) -> Any:
    r"""Demand by hour of the week.

    The arguments and the result are those of R's ``howprf()``; times are
    seconds since 1970-01-01 00:00 UTC (``from_`` is R's ``from``).

    Notes
    -----
    Hour of week :math:`h = 24((\lfloor k/24\rfloor + 3) \bmod 7) + k \bmod 24`,
    :math:`k = \lfloor (t + 3600z)/3600 \rfloor`, Monday 00:00 = 0. Mean
    :math:`x_h/e_h` with :math:`e_h` the clock hours of the window that are
    hour :math:`h`; Garwood interval :math:`[\chi^2_{2x,\alpha/2}/2,
    \chi^2_{2x+2,1-\alpha/2}/2]/e_h`; share :math:`x_h/\sum x`; ratio to the
    mean hour. Default window: Monday 00:00 before the first event to
    Monday 00:00 after the last.

    Examples
    --------
    >>> r = howprf([1767571260, 1767571320, 1768176030, 1768172405])
    >>> r["weeks"], r["tab"]["n"][0], r["tab"]["mean"][0]
    (2, 3, 1.5)
    """
    return jcall("howprf", time=time, w=w, tz=tz, from_=from_, to=to, level=level, narm=narm)
