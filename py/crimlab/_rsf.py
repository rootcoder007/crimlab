# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Road safety through clab_jrun() (cli/jrsf.inc): screening by proportions
and along routes, before-after evaluation, the predictive method, economic
appraisal, cumulative residuals, surrogate measures and extreme values; the
functions of R of the same names, as in ``_j``. Each docstring carries the
formulas of the R help page in short; the R page has them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def pexcs(x: Any, n: Any, grp: Any = None, pstar: Any = None, lim: Any = 0.9, site: Any = None) -> Any:
    r"""Probability that a crash type is over-represented, and its excess.

    Notes
    -----
    Sites with :math:`x_i \ge 2` target crashes of :math:`n_i`;
    :math:`p^* = \sum x / \sum n` per population (HSM eq. 4-19),
    :math:`s^2 = [\sum (x^2-x)/(n^2-n) - (\sum p)^2/m]/(m-1)`,
    :math:`\alpha = (\bar p^2 - \bar p^3 - s^2\bar p)/s^2`,
    :math:`\beta = \alpha/\bar p - \alpha` (eq. 4-20 to 4-23);
    probability :math:`1 - I_{p^*}(\alpha + x, \beta + n - x)` (eq. 4-24);
    excess :math:`p - p^*` where the probability is at least ``lim``
    (eq. 4-25). Highway Safety Manual (2010), sections 4.4.2.9-4.4.2.10.
    The arguments and result are those of R's ``pexcs()``.
    """
    return jcall("pexcs", x=x, n=n, grp=grp, pstar=pstar, lim=lim, site=site)


def slwin(pos: Any, from_: Any, to: Any, win: Any = 0.1, step: Any = None, w: Any = None, meth: Any = None,
          spf: Any = None, k: Any = None, kper: Any = False, cv: Any = 0.5, stat: Any = None) -> Any:
    r"""Sliding-window and peak-searching screening along a route.

    Notes
    -----
    Windows of length :math:`L` start at :math:`a, a+s, \dots` while they
    end before :math:`b`, the last is :math:`[b-L, b]`; per window the
    count, the sum and mean of ``w``, and with an SPF rate ``spf`` and
    overdispersion :math:`k`: :math:`P = \mathrm{spf}\,\ell`,
    :math:`v = 1/(1+kP)`, :math:`E = vP + (1-v)n`, excess :math:`E-P`,
    :math:`\mathrm{CV} = \sqrt{(1-v)E}/(E-P)` (HSM eq. 4-1). Peak searching
    grows windows :math:`L, 2L, \dots` until some CV is at most ``cv``.
    Highway Safety Manual (2010), section 4.2.2. The arguments and result
    are those of R's ``slwin()`` (``from`` is ``from_``).
    """
    return jcall("slwin", pos=pos, **{"from": from_}, to=to, win=win, step=step, w=w, meth=meth, spf=spf, k=k,
                 kper=kper, cv=cv, stat=stat)


def cgba(trt: Any, cmp: Any, yrs: Any, level: Any = 0.95) -> Any:
    r"""Before-after evaluation with a comparison group.

    Notes
    -----
    Per treated site :math:`i`: :math:`C_{iB} = \sum_j X_{jB} (P_{iB}/P_{jB})
    (Y_{BT}/Y_{BC})`, :math:`C_{iA}` alike, :math:`\hat X_{iA} = X_{iB}
    C_{iA}/C_{iB}`, :math:`\mathrm{OR}_i = X_{iA}/\hat X_{iA}`,
    :math:`w_i = 1/(1/X_{iB} + 1/X_{iA} + 1/C_{iB} + 1/C_{iA})`; pooled
    :math:`R = \sum w_i \ln \mathrm{OR}_i / \sum w_i`, :math:`\mathrm{OR} =
    e^R`, effectiveness :math:`100(1-\mathrm{OR})`, SE :math:`100\,
    \mathrm{OR}/\sqrt{\sum w_i}`. Highway Safety Manual (2010), appendix
    9A.2. ``trt`` and ``cmp`` are tables (dicts of columns) with ``xb, xa,
    pb, pa``. The arguments and result are those of R's ``cgba()``.
    """
    return jcall("cgba", trt=trt, cmp=cmp, yrs=yrs, level=level)


def shfpr(xb: Any, nb: Any, xa: Any, na: Any, level: Any = 0.9) -> Any:
    r"""Shift of proportions of a target collision type after a treatment.

    Notes
    -----
    :math:`d_i = x_{iA}/N_{iA} - x_{iB}/N_{iB}`, average :math:`\bar d`;
    :math:`T^+` = sum of the (average) ranks of :math:`|d_i|` over the
    positive :math:`d_i \ne 0`; exact two-sided p-value from the
    conditional law of :math:`T^+` given the ranks (signs + or - with
    probability 1/2). Highway Safety Manual (2010), appendix 9A.3. The
    arguments and result are those of R's ``shfpr()``.
    """
    return jcall("shfpr", xb=xb, nb=nb, xa=xa, na=na, level=level)


def safbc(ben: Any, cost: Any, i: Any = None, y: Any = None, red: Any = None, proj: Any = None) -> Any:
    r"""Economic appraisal and priority of safety projects.

    Notes
    -----
    :math:`\mathrm{PV} = B((1+i)^y-1)/(i(1+i)^y)` for an annual benefit
    (HSM eq. 7-2), :math:`\mathrm{NPV} = \mathrm{PV} - K`,
    :math:`\mathrm{BCR} = \mathrm{PV}/K`, cost-effectiveness
    :math:`K/\Delta N`; incremental ranking of projects with BCR above 1 by
    :math:`(\mathrm{PV}_h - \mathrm{PV}_c)/(K_h - K_c) > 1` (eq. 8-3).
    Highway Safety Manual (2010), chapters 7-8. The arguments and result
    are those of R's ``safbc()``.
    """
    return jcall("safbc", ben=ben, cost=cost, i=i, y=y, red=red, proj=proj)


def spfprd(nspf: Any, cmf: Any = None, cal: Any = 1, obs: Any = None, k: Any = None, proj: Any = False) -> Any:
    r"""Predictive method: SPF times CMFs and calibration, with EB.

    Notes
    -----
    :math:`N_{pred} = N_{spf} \prod_l \mathrm{CMF}_l \, C` (HSM eq. C-1);
    with observed :math:`X` and overdispersion :math:`k`:
    :math:`w = 1/(1 + k N_{pred})`, :math:`N_{exp} = w N_{pred} + (1-w)X`,
    variance :math:`(1-w)N_{exp}` (eq. A-4, A-5); calibration factor
    :math:`\hat C = \sum X / \sum N_{spf}\prod \mathrm{CMF}` (eq. A-1).
    ``proj=True``: the project-level EB method of HSM Part C A.2.5
    (eq. A-8 to A-14), ``obs`` the project total.
    The arguments and result are those of R's ``spfprd()``.
    """
    return jcall("spfprd", nspf=nspf, cmf=cmf, cal=cal, obs=obs, k=k, proj=proj)


def curepl(y: Any, mu: Any, x: Any = None, z: Any = 2, adj: Any = False) -> Any:
    r"""Cumulative residual (CURE) table of a count model.

    Notes
    -----
    Sorted by ``x``: :math:`S_j = \sum_{l\le j} r_l`, :math:`r = y - \mu`,
    :math:`\sigma^2_j = \sum_{l\le j} r_l^2`, limits :math:`\pm z
    \sqrt{\sigma^2_j(1 - \sigma^2_j/\sigma^2_n)}` (Lord, Qin and
    Geedipally 2021, eq. 2.25-2.26). The arguments and result are those of
    R's ``curepl()``.
    """
    return jcall("curepl", y=y, mu=mu, x=x, z=z, adj=adj)


def ttcpet(gap: Any = None, vf: Any = None, vl: Any = None, dt: Any = 0.1, thr: Any = 1.5, tout: Any = None,
           tin: Any = None) -> Any:
    r"""Time to collision and post-encroachment time.

    Notes
    -----
    :math:`\mathrm{TTC}_t = D_t/(V_t - V^l_t)` when the follower is faster
    (else infinite); :math:`\mathrm{TET} = \tau\sum_t \delta_t`,
    :math:`\mathrm{TIT} = \tau\sum_t \delta_t (T^* - \mathrm{TTC}_t)`,
    :math:`\delta_t = 1\{\mathrm{TTC}_t \le T^*\}`;
    :math:`\mathrm{PET} = t_{in} - t_{out}` (Lord, Qin and Geedipally 2021,
    eq. 11.1-11.3). The arguments and result are those of R's ``ttcpet()``.
    """
    return jcall("ttcpet", gap=gap, vf=vf, vl=vl, dt=dt, thr=thr, tout=tout, tin=tin)


def gpdfit(x: Any, u: Any = None, type: Any = None, rp: Any = None, level: Any = 0.95) -> Any:  # noqa: A002
    r"""Generalised Pareto (peaks over threshold) and GEV (block maxima) fits.

    Notes
    -----
    GPD: :math:`\ell = -k\log\sigma - (1+1/\xi)\sum\log(1+\xi y_i/\sigma)`;
    GEV: :math:`\ell = -m\log\sigma - (1+1/\xi)\sum\log(1+\xi z_i) -
    \sum(1+\xi z_i)^{-1/\xi}` (Coles 2001, eq. 4.10, 3.7); maximised by
    Nelder-Mead on log scale; SEs from a central-difference observed
    information; return levels (eq. 3.10, 4.13, 4.14) with delta-method
    SEs :math:`\nabla z^\top V \nabla z` (eq. 3.11, 4.15; the GPD adds
    :math:`\mathrm{Var}(\hat\zeta_u) = \hat\zeta_u(1-\hat\zeta_u)/n`).
    Regular asymptotics need :math:`\xi > -0.5` (Smith 1985, as reported by
    Coles 2001, sec. 3.3.1). Coles, S. (2001), *An Introduction to
    Statistical Modeling of Extreme Values*, Springer, ISBN
    978-1-84996-874-4, sections 3.3 and 4.3.
    The arguments and result are those of R's ``gpdfit()``.
    """
    return jcall("gpdfit", x=x, u=u, type=type, rp=rp, level=level)


def zicnt(y: Any, x: Any = None, z: Any = None, expo: Any = None, dist: Any = None, type: Any = None,  # noqa: A002
          level: Any = 0.95, maxit: Any = 500) -> Any:
    r"""Zero-inflated and hurdle Poisson / negative binomial regression.

    Notes
    -----
    Count part :math:`\log\mu_i = \log E_i + x_i^\top\beta`, Poisson or NB2
    :math:`f(y;\mu)` (variance :math:`\mu + \mu^2/\theta`); zero part
    :math:`\pi_i = \mathrm{logit}^{-1}(z_i^\top\gamma)`. Zero-inflated
    (Lambert 1992): :math:`P(0) = \pi + (1-\pi) f(0)`,
    :math:`P(y) = (1-\pi) f(y)`; hurdle (Mullahy 1986):
    :math:`P(0) = 1-\pi`, :math:`P(y) = \pi f(y)/(1 - f(0))`. Maximum
    likelihood by BFGS with the analytic score; covariance the inverse of a
    central-difference Hessian of the score; Wald intervals. Lord, Qin and
    Geedipally (2021), *Highway Safety Analytics and Modeling*, ISBN
    978-0-12-816818-9, sections 3.5.2, 3.7.1, 3.11 (which caution against
    zero states for crash data). The arguments and result are those of R's
    ``zicnt()``.
    """
    return jcall("zicnt", y=y, x=x, z=z, expo=expo, dist=dist, type=type, level=level, maxit=maxit)


def cmpreg(y: Any, x: Any = None, z: Any = None, expo: Any = None, level: Any = 0.95, maxit: Any = 500) -> Any:
    r"""Conway-Maxwell-Poisson regression (Guikema-Coffelt parameterisation).

    Notes
    -----
    :math:`P(y) = (\mu^y/y!)^\nu / Z(\mu,\nu)`,
    :math:`Z = \sum_m (\mu^m/m!)^\nu`, :math:`\log\mu_i = \log E_i +
    x_i^\top\beta`, :math:`\log\nu_i = z_i^\top\gamma`; :math:`\nu = 1`
    Poisson, :math:`\nu < 1` over-, :math:`\nu > 1` under-dispersion.
    Score :math:`\nu(y - E Y)` in :math:`\log\mu` and
    :math:`\nu(T - E T)` in :math:`\log\nu` with
    :math:`T = y\log\mu - \log y!`; BFGS; covariance from a
    central-difference Hessian of the score; Wald intervals. :math:`Z`
    summed in the log domain to a tail below :math:`e^{-40}` of the largest
    term. Lord, Qin and Geedipally (2021), ISBN 978-0-12-816818-9,
    section 3.6.1, eq. 3.9; Shmueli et al. (2005); Guikema and Coffelt
    (2008). The arguments and result are those of R's ``cmpreg()``.
    """
    return jcall("cmpreg", y=y, x=x, z=z, expo=expo, level=level, maxit=maxit)


def nbmix(y: Any, x: Any = None, k: Any = 2, expo: Any = None, nstart: Any = 10, seed: Any = 1,
          level: Any = 0.95, maxit: Any = 1000) -> Any:
    r"""Finite mixture of negative binomial (NB2) regressions (FMNB-K).

    Notes
    -----
    :math:`P(y_i) = \sum_k w_k \mathrm{NB}(y_i; \mu_{ki}, \theta_k)`,
    :math:`\mu_{ki} = E_i \exp(x_i^\top\beta_k)`; :math:`E(y) = \sum_k w_k
    \mu_k`, :math:`\mathrm{Var}(y) = E + \sum_k w_k\mu_k^2(1 + 1/\theta_k)
    - E^2` (Lord, Qin and Geedipally 2021, ISBN 978-0-12-816818-9,
    sec. 3.7.1, eq. 3.10-3.12; Park and Lord 2009). Weights by softmax;
    BFGS with the analytic score from ``nstart`` starts (a quantile start
    and random ones after ``set.seed(seed)``), best kept, ``starts`` the
    log-likelihood of each; covariance from a central-difference Hessian of the score;
    components ordered by intercept. The arguments and result are those of
    R's ``nbmix()``.
    """
    return jcall("nbmix", y=y, x=x, k=k, expo=expo, nstart=nstart, seed=seed, level=level, maxit=maxit)


def nstlgt(y: Any, x: Any = None, nest: Any = None, ref: Any = None, common: Any = False, level: Any = 0.95,
           maxit: Any = 1000) -> Any:
    r"""Nested logit (full-information maximum likelihood) for an unordered outcome.

    Notes
    -----
    :math:`P_{ij} = P_i(B_m) P_i(j \mid B_m)`,
    :math:`P_i(j \mid B_m) = e^{V_{ij}/\lambda_m} / S_{im}`,
    :math:`P_i(B_m) = e^{\lambda_m I_{im}} / \sum_h e^{\lambda_h I_{ih}}`,
    :math:`I_{im} = \log S_{im} = \log\sum_{l\in B_m} e^{V_{il}/\lambda_m}`,
    :math:`V_{ij} = x_i^\top\beta_j` (Lord, Qin and Geedipally 2021, ISBN
    978-0-12-816818-9, sec. 4.4.2, eq. 4.8a-4.8c, in the equivalent form
    with :math:`\beta_{j|m} = \beta_j/\lambda_m`). BFGS with the analytic
    score from the multinomial-logit fit; covariance from a
    central-difference Hessian of the score; :math:`t = (\lambda - 1)/se`
    one-sided; LR test against the multinomial logit; ``rum`` flags
    :math:`\lambda > 1`. ``nest``: a dict or list of category lists. The
    arguments and result are those of R's ``nstlgt()``.
    """
    return jcall("nstlgt", y=y, x=x, nest=nest, ref=ref, common=common, level=level, maxit=maxit)


def mxlgt(y: Any, x: Any, rand: Any, dist: Any = "n", ref: Any = None, ndraw: Any = 100, level: Any = 0.95,
          maxit: Any = 1000) -> Any:
    r"""Mixed (random-parameters) logit by maximum simulated likelihood with Halton draws.

    Notes
    -----
    :math:`P_{ij} = \int e^{x_i^\top\beta_j} / \sum_l e^{x_i^\top\beta_l}
    f(\beta\mid\phi)\,d\beta` (Lord, Qin and Geedipally 2021, ISBN
    978-0-12-816818-9, sec. 4.4.3, eq. 4.9), simulated with ``ndraw``
    Halton draws per unit (prime bases, first 10 elements dropped,
    :math:`z = \Phi^{-1}(u)`); random coefficients normal
    :math:`\mu + \sigma z` or lognormal :math:`e^{\mu + \sigma z}`. BFGS
    with the exact score of the simulated log-likelihood from the
    multinomial-logit fit and :math:`\sigma = 0.1`; covariance from a
    central-difference Hessian of the score, conditional on the draws.
    The arguments and result are those of R's ``mxlgt()``.
    """
    return jcall("mxlgt", y=y, x=x, rand=rand, dist=dist, ref=ref, ndraw=ndraw, level=level, maxit=maxit)
