# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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


def erlstf(lam: Any, mu: Any = None, tgt: Any = None, t: Any = None, by: Any = None, pat: Any = None,
           cmax: Any = None, lag: Any = None, plen: Any = None, tv: Any = None, nstep: Any = None,
           pre: Any = None, pfile: Any = None, presets: Any = None) -> Any:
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
                 wage=wage, otx=otx, short=short, pre=pre, pfile=pfile,
                 presets=_presets("srfac", presets))


def ptstaf(cfs: Any, tpc: Any = None, bkup: Any = None, plen: Any = None, days: Any = None,
           share: Any = None, srf: Any = None, on: Any = None, pre: Any = None, pfile: Any = None,
           presets: Any = None) -> Any:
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
    ([10.0, 14.0, 6.0], 30.0)
    """
    return jcall("ptstaf", cfs=cfs, tpc=tpc, bkup=bkup, plen=plen, days=days, share=share,
                 srf=srf, on=on, pre=pre, pfile=pfile, presets=_presets("ptstaf", presets))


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
    (27.0, 26.0)
    """
    return jcall("shmin", dem=dem, len=len, start=start, srf=srf)


def rotcov(pat: Any = None, len: Any = None, start: Any = None, off: Any = None, size: Any = None,
           need: Any = None, runs: Any = None, pre: Any = None, pfile: Any = None,
           presets: Any = None) -> Any:
    r"""Cover produced by a shift rotation.

    The arguments and the result are those of R's ``rotcov()``.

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
    (2.0, 3.0, 1.5)
    """
    return jcall("howprf", time=time, w=w, tz=tz, from_=from_, to=to, level=level, narm=narm)


def opspre(generic: Any = None, pfile: Any = None) -> Any:
    r"""Named settings of the operations functions: shipped, the user's file
    and this session's (``opsreg``).

    The arguments and the result are those of R's ``opspre()``: rows
    ``preset``, ``generic``, ``arg``, ``value``, ``note``, ``source``,
    ``from``. The file layout and the checks are described on R's page.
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
    """Remove a preset registered by ``opsreg`` (R's ``opsdel()``)."""
    if name not in _REG:
        raise ValueError(f"opsdel: no preset {name} is registered in this session.")
    del _REG[name]


def opswr(file: str) -> str:
    """Write this session's presets to a file of the layout ``opspre`` reads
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

    Notes
    -----
    Percentile of ``quantile`` type 7 or 1; distribution-free interval
    :math:`[x_{(l)}, x_{(u)}]`, :math:`l = Q_B(\alpha/2)`,
    :math:`u = Q_B(1-\alpha/2) + 1`, :math:`B \sim \mathrm{Bin}(n, p)`, exact
    coverage :math:`F_B(u-1) - F_B(l-1)` (one-sided when :math:`l = 0` or
    :math:`u > n`); share within ``tgt`` with the Clopper-Pearson interval.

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

    Notes
    -----
    ME, MAE, RMSE, MAPE (over :math:`y \ne 0`); MASE = MAE over the mean
    absolute lag-``per`` difference of ``ins`` (Hyndman and Koehler 2006);
    interval coverage and score
    :math:`(u-l) + \tfrac{2}{\alpha}(l-y)1\{y<l\} + \tfrac{2}{\alpha}(y-u)1\{y>u\}`
    (Gneiting and Raftery 2007); pinball loss
    :math:`(y-q)(\tau - 1\{y<q\})` (Koenker and Bassett 1978).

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

    Notes
    -----
    Origins :math:`T = n_0, n_0+s, \dots < n`; from each, forecasts
    :math:`k = 1..\min(h, n-T)` by naive (:math:`y_T`), seasonal naive
    (:math:`y_{T+k-m\lceil k/m\rceil}`), seasonal mean, drift
    (:math:`y_T + k(y_T-y_1)/(T-1)`) and additive Holt-Winters (``hwfc``),
    scored by ME, MAE, RMSE and :math:`\overline{|e|/d_T}` with :math:`d_T`
    the mean absolute seasonal difference up to :math:`T` (Tashman 2000).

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

    Notes
    -----
    :math:`\mathrm{VKT} = A L D` (AADT, km, days: 366 in leap years given
    ``year``), MVKM = VKT/1e6 (MTO metadata); DHV :math:`= K A`,
    DDHV :math:`= K D A` with the percentages over 100; AADTT
    :math:`= A T/100`; seasonal ratios; rate :math:`n/(y\,\mathrm{MVKM})`;
    intersections: MEV :math:`= \mathrm{TEV}\,y\,365/10^6`, rate
    :math:`n/\mathrm{MEV}` (HSM eq. 4-2, 4-3).
    """
    return jcall("trfx", aadt=aadt, len=len, year=year, days=days, dhv=dhv, dsplit=dsplit,
                 trk=trk, sadt=sadt, sawdt=sawdt, wadt=wadt, n=n, yrs=yrs, tev=tev)


def crtrt(n: Any, expo: Any, grp: Any = None, level: Any = 0.95, p: Any = None) -> Any:
    r"""Critical crash rate (HSM network screening).

    :math:`R_a = \sum n/\sum M` per population, :math:`R_c = R_a +
    P\sqrt{R_a/M} + 1/(2M)`, :math:`P` = ``qnorm(level)`` or ``p``; flag
    :math:`n/M > R_c`. The arguments and result are those of R's ``crtrt()``.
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
    """
    return jcall("ebsafe", obs=obs, pred=pred, k=k, site=site, year=year, after=after, level=level)


def trfgr(aadt: Any, year: Any, grp: Any = None, h: Any = None, level: Any = 0.95) -> Any:
    r"""Traffic growth per station, and forecasts of its volume.

    Least squares of :math:`\log A` on year per station: growth
    :math:`e^b - 1` with its :math:`t` interval, compound growth between the
    first and last years, forecast :math:`e^{a+bh}` (median) with the
    log-scale prediction interval. The arguments and result are those of R's
    ``trfgr()``.
    """
    return jcall("trfgr", aadt=aadt, year=year, grp=grp, h=h, level=level)


def ptintv(miles: Any, units: Any = None, speed: Any = None, fu: Any = 1, pi: Any = None,
           wc: Any = 168, slen: Any = 8) -> Any:
    r"""Patrol interval of the Police Allocation Manual.

    :math:`\mathrm{PI} = M/(N S f_u)`; for a target, :math:`N = M W/(S f_u
    \mathrm{PI}\,168)`, officers per day :math:`N\cdot 24/L` (Stenzel 1993,
    D.2). The arguments and result are those of R's ``ptintv()``.
    """
    return jcall("ptintv", miles=miles, units=units, speed=speed, fu=fu, pi=pi, wc=wc, slen=slen)


def erlpri(lam: Any, mu: Any, c: Any) -> Any:
    r"""Waiting by priority class in an M/M/c queue (non-preemptive).

    :math:`W_k = C/(c\mu(1-\sigma_{k-1})(1-\sigma_k))`, :math:`\sigma_k =
    \sum_{j\le k}\lambda_j/(c\mu)` (Cobham 1954). The arguments and result
    are those of R's ``erlpri()``.
    """
    return jcall("erlpri", lam=lam, mu=mu, c=c)


def enfal(w: Any, total: Any, min: Any = 0) -> Any:
    r"""Enforcement hours allocated in proportion to risk or exposure.

    Exact :math:`f_i + (H-\sum f)w_i/\sum w`; whole units by largest
    remainders. The arguments and result are those of R's ``enfal()``.
    """
    return jcall("enfal", w=w, total=total, min=min)


def mtord(file: Any, keep9999: Any = False) -> Any:
    r"""Read the Ontario Ministry of Transportation's provincial traffic
    volumes (CSV): commas in numbers, ``N/A`` missing, year 9999 rows left
    out, key LHRS+Offset. The arguments and result are those of R's
    ``mtord()``.
    """
    return jcall("mtord", file=file, keep9999=keep9999)


def erlcmp(lam: Any, mu: Any, tgt: Any = 0.2, rules: Any = None, plen: Any = 1, nstep: Any = 60) -> Any:
    r"""Staffing rules for cyclic demand compared on the time-varying queue.

    The arguments and the result are those of R's ``erlcmp()``: for each
    rule (``"none"``, ``"mean"``, ``"max"``, ``"mix"``, ``"inf"``) the
    staffing of ``erlstf(by="pw", lag=rule)`` evaluated on the
    :math:`M_t/M/c_t` queue; ``shrs`` the staff-hours, ``nover`` the periods
    whose :math:`\max p_D > 1.1\,` ``tgt``, ``pdmax`` and ``pdavg`` over
    the cycle (Green, Kolesar and Soares 2001). ``plotsvg("erlcmp", ...)``
    draws it.
    """
    return jcall("erlcmp", lam=lam, mu=mu, tgt=tgt, rules=rules, plen=plen, nstep=nstep)
