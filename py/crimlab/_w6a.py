# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Notes
    -----
    With :math:`r=\lambda/\mu`, :math:`\rho=r/c<1` and :math:`C(c,r)` the
    Erlang C probability of waiting,
    :math:`W_q = \frac{C_A^2+C_B^2}{2}\frac{C(c,r)}{c(1-\rho)}\frac{1}{\mu}`
    (Allen-Cunneen; Shortle et al. 2018, eq. 8.21), which for :math:`c=1`,
    :math:`C_A^2=1` is the exact Pollaczek-Khinchine formula
    :math:`W_q=\lambda E[S^2]/(2(1-\rho))`. :math:`W=W_q+1/\mu`,
    :math:`L_q=\lambda W_q`, :math:`L=\lambda W`.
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

    Notes
    -----
    :math:`\lambda=\gamma(I-R)^{-1}`; node :math:`i` is M/M/:math:`c_i`
    with :math:`r_i=\lambda_i/\mu_i`, :math:`\rho_i=r_i/c_i<1`,
    :math:`L_{q,i}=C(c_i,r_i)\rho_i/(1-\rho_i)`, :math:`L_i=L_{q,i}+r_i`;
    :math:`W=\sum L_i/\sum\gamma_i` (Shortle et al. 2018, section 5.2).
    """
    return jcall("jacknw", gam=gam, rt=rt, mu=mu, c=c)


def fluidq(tb: Any, lam: Any, mu: Any) -> Any:
    r"""Deterministic fluid queue: cumulative arrival and departure curves.

    The arguments and the result are those of R's ``fluidq()``: ``tb``
    the breakpoints, ``lam`` and ``mu`` the arrival rate and capacity on
    each interval. The result has ``path`` (``t``, ``a``, ``d``, ``q``),
    ``tot``, ``mean``, ``qmax``, ``tmax``, ``clear``, ``qend`` and ``n``.

    Notes
    -----
    :math:`dD/dt=\mu(t)` while :math:`A(t)>D(t)`, else
    :math:`\min(\lambda(t),\mu(t))` (Shortle et al. 2018, eqs. 8.31-8.32);
    total delay :math:`\int (A-D)\,dt`, exact over the piecewise-linear
    queue; mean delay = total / :math:`A(t_m)`.
    """
    return jcall("fluidq", tb=tb, lam=lam, mu=mu)


def qsamp(at: Any, st: Any, c: int = 1) -> Any:
    r"""Queue bookkeeping from observed arrival and service times.

    The arguments and the result are those of R's ``qsamp()``: ``at`` the
    arrival times in order, ``st`` the service times, ``c`` the servers.
    The result has ``tab`` (a row per customer), ``path`` (:math:`N(t)`),
    ``wq``, ``w``, ``lq``, ``l``, ``lam``, ``util``, ``pwait``, ``wqmax``,
    ``h`` and ``c``.

    Notes
    -----
    One server: Lindley's equation
    :math:`W_q^{(n+1)}=\max\{W_q^{(n)}+S^{(n)}-T^{(n)},0\}`; :math:`c`
    servers: :math:`U^{(n)}=\max\{A^{(n)},\min_kF_k\}`. Over the horizon
    :math:`H=\max D-A^{(1)}`: :math:`\bar L=\sum W^{(n)}/H`,
    :math:`\bar L_q=\sum W_q^{(n)}/H` (Shortle et al. 2018, section 1.6).
    """
    return jcall("qsamp", at=at, st=st, c=c)


def erlcost(lam: float, mu: float, cs: float, cw: float, on: str = "l", cmax: Any = None) -> Any:
    r"""Cost-optimal number of servers of an M/M/c queue.

    The arguments and the result are those of R's ``erlcost()``: ``cs``
    the cost of a server and ``cw`` of a customer per unit time, ``on``
    ``"l"`` (present) or ``"lq"`` (waiting). The result has ``tab``,
    ``cstar`` and ``cost``.

    Notes
    -----
    :math:`E[C](c)=cC_S+C_WL(c)`, :math:`L(c)=r+C(c,r)\rho/(1-\rho)`,
    minimised over :math:`c=\lfloor r\rfloor+1,\dots,c_{max}` (Shortle et
    al. 2018, section 7.6.1).
    """
    return jcall("erlcost", lam=lam, mu=mu, cs=cs, cw=cw, on=on, cmax=cmax)


def qmle(na: int, nc: int, t: float, tb: float, level: float = 0.95) -> Any:
    r"""Maximum-likelihood rates of an observed M/M/1 queue.

    The arguments and the result are those of R's ``qmle()``: ``na``
    arrivals and ``nc`` completions in time ``t``, server busy ``tb``.
    The result has ``tab`` (rows ``lam``, ``mu``, ``rho``: ``est``,
    ``lo``, ``hi``).

    Notes
    -----
    :math:`\hat\lambda=n_a/t`, :math:`\hat\mu=n_c/t_b` (Shortle et al.
    2018, eq. 7.33); :math:`2\lambda t\sim\chi^2_{2n_a}`,
    :math:`2\mu t_b\sim\chi^2_{2n_c}`;
    :math:`\rho_u=n_c\hat\rho/(n_aF_{2n_c,2n_a}(\alpha/2))`,
    :math:`\rho_l=n_c\hat\rho/(n_aF_{2n_c,2n_a}(1-\alpha/2))`.
    """
    return jcall("qmle", na=na, nc=nc, t=t, tb=tb, level=level)


def crstn(y: Any, a: float = 0.1, b: Any = None, type: str = "croston", h: int = 1) -> Any:
    r"""Intermittent-demand forecasts: Croston, SBA and TSB.

    The arguments and the result are those of R's ``crstn()``: ``y`` the
    counts, ``a`` and ``b`` the smoothing constants (``b`` defaults to
    ``a``), ``type`` ``"croston"``, ``"sba"`` or ``"tsb"``, ``h`` the
    periods ahead. The result has ``fc``, ``fit``, ``z``, ``p`` or ``d``,
    ``mse``.

    Notes
    -----
    At a positive count after :math:`q` periods,
    :math:`z\leftarrow z+\alpha(y_t-z)`, :math:`p\leftarrow p+\alpha(q-p)`;
    forecast :math:`z/p` (Croston 1972), :math:`(1-\alpha/2)z/p` (SBA,
    Syntetos-Boylan 2005); TSB: :math:`d\leftarrow d+\beta(1[y_t>0]-d)`
    every period, forecast :math:`dz` (Teunter-Syntetos-Babai 2011).
    """
    return jcall("crstn", y=y, a=a, b=b, type=type, h=h)


def pelt(y: Any, pen: Any = None, s2: Any = None, minseg: int = 1) -> Any:
    r"""Multiple changes in mean by PELT.

    The arguments and the result are those of R's ``pelt()``: ``pen`` the
    penalty per change (default :math:`2\log n`), ``s2`` the noise
    variance (default :math:`(\mathrm{MAD}(\Delta y)/\sqrt2)^2`),
    ``minseg`` the shortest segment. The result has ``cpts``, ``seg``,
    ``cost``, ``pen``, ``s2``.

    Notes
    -----
    Minimises :math:`\sum_i\sum_{t\in i}(y_t-\bar y_i)^2/\sigma^2+m\beta`
    exactly by optimal partitioning with the PELT pruning (Killick,
    Fearnhead and Eckley 2012).
    """
    return jcall("pelt", y=y, pen=pen, s2=s2, minseg=minseg)


def prepri(lam: Any, mu: Any, cs2: Any = 1) -> Any:
    r"""Preemptive-resume priority queue with one server.

    The arguments and the result are those of R's ``prepri()``: ``lam``
    and ``mu`` per class (highest priority first), ``cs2`` the squared
    coefficients of variation of service (``1/k`` for Erlang-k). The
    result has ``tab`` (a row per class), ``l`` and ``w``.

    Notes
    -----
    :math:`L^{(i)}=\frac{\rho_i}{1-\sigma_{i-1}}+\frac{\lambda_i\sum_{j\le i}
    \lambda_jE[S_j^2]}{2(1-\sigma_{i-1})(1-\sigma_i)}`,
    :math:`E[S^2]=(1+C^2)/\mu^2`, :math:`W^{(i)}=L^{(i)}/\lambda_i`
    (Shortle et al. 2018, section 4.4.3).
    """
    return jcall("prepri", lam=lam, mu=mu, cs2=cs2)


def jackcl(rt: Any, mu: Any, c: Any = 1, n: int = 1) -> Any:
    r"""Closed Jackson network by Buzen's convolution algorithm.

    The arguments and the result are those of R's ``jackcl()``: ``rt``
    the routing matrix (rows sum to 1), ``mu`` and ``c`` per node, ``n``
    the customers. The result has ``tab`` (a row per node), ``marg`` (the
    law of each node) and ``n``.

    Notes
    -----
    :math:`v=vR`, :math:`v_1=1`, :math:`\rho_i=v_i/\mu_i`,
    :math:`f_i(n)=\rho_i^n/a_i(n)`; :math:`p(n)=\prod f_i(n_i)/G(N)`;
    :math:`p_i(n)=f_i(n)G_{-i}(N-n)/G(N)`; :math:`X_i=\mu_i\sum
    \min(n,c_i)p_i(n)` (Shortle et al. 2018, section 5.3; Buzen 1973).
    """
    return jcall("jackcl", rt=rt, mu=mu, c=c, n=n)


def erltr(lam: Any, mu: float, c: Any, plen: float = 1, tgt: Any = None, days: int = 2,
          nmax: Any = None) -> Any:
    r"""Transient M(t)/M/s(t) queue: the delay a staffing plan achieves.

    The arguments and the result are those of R's ``erltr()``: ``lam``
    and ``c`` per period, ``plen`` the period length, ``tgt`` the target
    probability of delay. The result has ``tab`` (``pd``, ``lq``, ``pst``,
    ``ok`` per period), ``rel``, ``pdmax``, ``pdavg`` and ``path``.

    Notes
    -----
    Forward equations :math:`p_n'=\lambda_jp_{n-1}-(\lambda_j+\min(n,s_j)\mu)
    p_n+\min(n+1,s_j)\mu p_{n+1}` by fourth-order Runge-Kutta over
    ``days`` repeats; :math:`\bar P_j` the period mean of
    :math:`P(N(t)\ge s_j)` (PASTA); reliability the share of periods with
    :math:`\bar P_j\le\alpha` (Green, Kolesar and Soares 2001).
    """
    return jcall("erltr", lam=lam, mu=mu, c=c, plen=plen, tgt=tgt, days=days, nmax=nmax)


def erlmap(lbar: float, ra: Any, mu: Any, tgt: float, np: int = 24, plen: float = 1,
           days: int = 2) -> Any:
    r"""Reliability of stationary (SIPP) staffing over a grid of
    sinusoidal demands.

    The arguments and the result are those of R's ``erlmap()``. The
    result has ``tab`` (``ra``, ``mu``, ``rel``, ``pdmax``, ``pdavg``,
    ``need``).

    Notes
    -----
    :math:`\lambda_j=\bar\lambda(1+R_A\frac{J}{2\pi}[\cos\frac{2\pi(j-1)}{J}-
    \cos\frac{2\pi j}{J}])`; :math:`s_j` the least :math:`s` with Erlang C
    :math:`\le\alpha`; then ``erltr``.
    """
    return jcall("erlmap", lbar=lbar, ra=ra, mu=mu, tgt=tgt, np=np, plen=plen, days=days)


def ediv(x: Any, sig: float = 0.05, nperm: int = 199, minseg: int = 30, alpha: float = 1,
         seed: Any = None) -> Any:
    r"""Multiple change points in distribution by energy statistics
    (e-divisive).

    The arguments and the result are those of R's ``ediv()``; outside R
    ``seed`` is needed. The result has ``cpts``, ``seg``, ``found``
    (``cpt``, ``q``, ``p``) and ``seed``.

    Notes
    -----
    :math:`\hat E=\frac{2}{nm}\sum|X_i-Y_j|^\alpha-\binom n2^{-1}\sum_{i<k}
    |X_i-X_k|^\alpha-\binom m2^{-1}\sum_{j<k}|Y_j-Y_k|^\alpha`,
    :math:`\hat Q=\frac{nm}{n+m}\hat E`, maximised over
    :math:`\tau,\kappa`; splits kept while the within-segment permutation
    p-value :math:`(1+\#\{\hat Q^{(r)}\ge\hat Q\})/(R+1)\le` ``sig``
    (Matteson and James 2014).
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

    Notes
    -----
    Innovations form (Hyndman et al. 2008, Table 2.3): :math:`\mu_t` from
    :math:`B=\ell_{t-1}+\phi b_{t-1}` and :math:`S=s_{t-m}`;
    :math:`\varepsilon_t=y_t-\mu_t` or :math:`(y_t-\mu_t)/\mu_t`;
    :math:`-2\ell=n\log(2\pi\hat\sigma^2)+n+2\sum\log|r_t|`; AICc
    selection as Hyndman and Khandakar (2008); intervals from simulated
    paths.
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

    Notes
    -----
    :math:`y_t=\mu+\sum_k\frac{\omega_k(B)}{\delta_k(B)}B^{b_k}x_{k,t}+N_t`,
    :math:`\phi(B)\nabla^dN_t=\theta(B)a_t`, fitted by conditional least
    squares; covariance from the numerical Hessian of
    :math:`\frac{n_a}{2}\log(S/n_a)`; forecast errors
    :math:`\hat\sigma(\sum_{j<h}\psi_j^2)^{1/2}`.
    """
    return jcall("tfarim", y=y, x=x, tf=tf, order=list(order), mean=mean, xnew=xnew, level=level)
