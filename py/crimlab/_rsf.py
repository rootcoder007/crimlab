# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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


    .. rdoc begin

    Parameters
    ----------
    x
        Target crashes of each site: whole numbers from 0.
    n
        All crashes of each site: whole numbers, at least ``x``.
    grp
        ``NULL`` (one population), or the reference population of each site: labels.
    pstar
        ``NULL`` (the threshold proportion of each population, eq. 4-19), or one number
        in (0, 1), or one per population named by its label.
    lim
        The limiting probability of the excess proportion. Default 0.9.
    site
        ``NULL``, or the names of the sites.

    Returns
    -------
    A list of class ``pexcs``: ``tab``, a data frame with one row per site (``site``,
    ``grp``, ``x``, ``n``, ``p``, ``pstar``, ``alpha``, ``beta``, ``prob``, ``excess``,
    ``rank``); ``pop``, one row per population (``grp``, ``pstar``, ``m``, ``s2``,
    ``pbar``, ``alpha``, ``beta``); ``lim``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Sites :math:`i` of one reference population, target crashes :math:`x_i` out of
    :math:`n_i` crashes, observed proportion :math:`p_i = x_i / n_i` (HSM equation 4-18).
    Only sites with :math:`x_i \ge 2` enter the estimates below and receive a probability
    (the HSM's rule, eq. 4-20, 4-21; such a site also has :math:`n_i \ge 2`); ``m`` is
    their number. The threshold proportion (eq. 4-19) is, unless given in ``pstar``,

    .. math::

       p^* = \sum_i x_i \big/ \sum_i n_i

    over all sites of the population. With the sites :math:`x_i \ge 2`,

    .. math::

       s^2 = \frac{1}{m-1}\left[\sum_i \frac{x_i^2 - x_i}{n_i^2 - n_i} - \frac{1}{m}\Big(\sum_i p_i\Big)^2\right], \qquad \bar p = \frac{1}{m}\sum_i p_i,

    (eq. 4-20, 4-21; :math:`(x^2-x)/(n^2-n)` is the unbiased estimate of
    :math:`\pi_i^2` under binomial sampling, so :math:`s^2` estimates the between-site
    variance of the true proportions :math:`\pi_i`), and the beta prior by moments (eq.
    4-22, 4-23)

    .. math::

       \alpha = \frac{\bar p^2 - \bar p^3 - s^2 \bar p}{s^2}, \qquad \beta = \frac{\alpha}{\bar p} - \alpha.

    The posterior of :math:`\pi_i` is :math:`\mathrm{Beta}(\alpha + x_i, \beta + n_i - x_i)`
    and the reported probability (eq. 4-24) is

    .. math::

       P(\pi_i > p^* \mid x_i, n_i) = 1 - I_{p^*}(\alpha + x_i, \beta + n_i - x_i),

    :math:`I` the regularised incomplete beta function. The excess proportion (eq.
    4-25) is :math:`p_i - p^*` for sites whose probability is at least ``lim``, ``NA``
    for the others. Sites are ranked by ``prob`` and, among those passing ``lim``, by
    ``excess``.

    **Algorithm, assumptions and failure**

    Closed form; the beta distribution function is that of R (``stats::pbeta``, the C++
    of the other languages uses the same algorithm, TOMS 708). Assumptions: within a
    population the true proportions are exchangeable draws from one beta law, and given
    :math:`\pi_i` the target crashes are binomial; volume is not used. A population
    whose estimated between-site variance is not positive, or whose :math:`\alpha` or
    :math:`\beta` is not positive (sites more alike than binomial sampling allows), is
    refused in words: no beta prior exists. Fewer than two sites with :math:`x_i \ge 2`
    are refused. A site with fewer than two target crashes gets ``NA`` (as in the HSM).

    Reproduces Highway Safety Manual (2010) section 4.4.2.9 sample problem (angle
    crashes at the 20 intersections of Table 4-5: :math:`p^*` 0.22 and 0.34,
    :math:`s^2` = 0.037 for the two-way stop-controlled sites, probability 0.13 at
    intersection 7, and the ranking table) and the excess proportions of section
    4.4.2.10 (0.38, 0.27, 0.12, 0.10 at a limit of 0.6). The manual's table of step 4
    prints :math:`s^2` 0.034, :math:`\alpha` 0.91, :math:`\beta` 3.2, its worked line
    0.037, 0.80, 2.84: the latter agree with equation 4-20 and are what is computed.
    The manual's probabilities of the two-way stop-controlled sites are reproduced;
    those of its signalised sites (0.99, 0.81, 0.71, ... at intersections 11, 9, 12)
    are not obtained from equations 4-20 to 4-24 with the data of Table 4-5 under any
    reading tried (sample or population variance, :math:`\bar p` or :math:`p^*` in eq.
    4-22): this function gives 0.96, 0.72, 0.62 there, with the same ranking of the top
    four sites. The manual's excess proportions subtract proportions already rounded to
    two decimals (0.61 - 0.34 = 0.27 for 0.262).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 1, chapter 4, sections 4.4.2.9 and 4.4.2.10,
    pp. 4-52 to 4-58, equations 4-18 to 4-25. AASHTO, Washington, DC. ISBN
    978-1-56051-477-0.

    Srinivasan, R., Gross, F., Lan, B. and Bahar, G. (2016). *Reliability of Safety
    Management Methods: Network Screening*. FHWA-SA-16-037. Federal Highway
    Administration, Office of Safety, Washington, DC. Table 1, p. 5 (both measures are
    not affected by regression to the mean when based on a long period).

    Federal Highway Administration (n.d.). *Screening Your Network to Improve Roadway
    Safety Performance - Getting Started*. FHWA-SA-17-008. Federal Highway
    Administration, Washington, DC. (A worked example of the method with HSM equations
    4-18 to 4-23; its alpha uses the threshold proportion where equation 4-21 uses the
    mean proportion.)

    Midwest Research Institute (2002). *White Paper for Module 1: Network Screening*.
    Federal Highway Administration, U.S. Department of Transportation, Washington, DC.
    As cited in the Highway Safety Manual (2010), chapter 4, reference 6, p. 4-84 (not
    read here).

    .. rdoc end

    """
    return jcall("pexcs", x=x, n=n, grp=grp, pstar=pstar, lim=lim, site=site)


def slwin(pos: Any, from_: Any, to: Any, win: Any = 0.1, step: Any = None, w: Any = None, meth: Any = None,
          spf: Any = None, k: Any = None, kper: Any = False, cv: Any = 0.5, stat: Any = None) -> Any:
    r"""Sliding-window and peak-searching screening along a route.


    .. rdoc begin

    Parameters
    ----------
    pos
        Positions of the collisions on the route.
    from_
        The start and end of the route.
    to
        The start and end of the route.
    win
        The window length (the base length of peak searching). Default 0.1.
    step
        The increment of the sliding window (default ``win``).
    w
        ``NULL`` (the default) for a weight of 1 per collision, or a weight per
        collision (a cost).
    meth
        ``"slide"`` or ``"peak"`` (default ``"slide"``).
    spf
        ``NULL`` (the default) for no predicted count (then ``pred``, ``eb``,
        ``excess`` and ``cv`` are ``NA``, and ``"peak"`` is refused), or the SPF's
        collisions per unit length over the study period.
    k
        The overdispersion of the SPF: a number from 0, needed with ``spf`` (default
        ``NULL``).
    kper
        ``TRUE`` when ``k`` is per unit length (default ``FALSE``).
    cv
        The limiting coefficient of variation of peak searching (default 0.5).
    stat
        The ranking measure: ``"n"``, ``"sum"``, ``"mean"`` or ``"excess"``; by default
        ``"excess"`` with ``spf``, else ``"mean"`` with ``w``, else ``"n"``.

    Returns
    -------
    A list of class ``slwin``: ``tab``, one row per window (``len``, ``lo``, ``hi``,
    ``n``, ``sum``, ``mean``, ``pred``, ``eb``, ``excess``, ``cv``, ``ok``, the last
    ``TRUE`` for windows eligible to represent the route); ``best``, the row of the
    window chosen (``NA`` when no window qualifies); ``value``, its measure; ``meth``,
    ``stat``, ``from``, ``to``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Windows**

    Route :math:`[a, b]`, window length :math:`L`, increment :math:`s`. Windows start at
    :math:`a, a + s, a + 2s, \dots` while their end is before :math:`b`; the last window is
    :math:`[b - L, b]` (the HSM shortens the last increment so that the last window ends
    at the end of the route). A route no longer than :math:`L` is one window. A
    collision at position :math:`x` is in window :math:`[l, h]` when :math:`l \le x \le h`,
    so one on a boundary counts in both windows. Peak searching (``meth = "peak"``) uses
    windows of length :math:`L, 2L, 3L, \dots` placed with increment :math:`L` (the HSM's
    0.1-mile windows, then 0.2-mile windows stepping 0.1, ...), the last length being
    the route's; the first length at which some window's coefficient of variation is at
    most ``cv`` decides, and the window chosen is the one with the largest measure
    among those.

    **Measures**

    In each window: :math:`n` collisions, :math:`S = \sum w_j` of their weights (``w``,
    e.g. relative severity index costs, HSM table 4-17), :math:`\bar w = S/n` (HSM eq.
    4-47, the average RSI cost). With a safety performance function giving ``spf``
    collisions per unit length over the study period and overdispersion ``k``, the
    predicted :math:`P =` ``spf``:math:`\times \ell` for a window of length :math:`\ell`,
    the empirical Bayes expected count and its variance

    .. math::

       v = \frac{1}{1 + kP},\quad E = vP + (1 - v)n,\quad \mathrm{Var}(E) = (1 - v)E,

    (HSM eq. 4-26, C-8, C-9), the excess :math:`E - P` and its coefficient of variation
    :math:`\mathrm{CV} = \sqrt{\mathrm{Var}(E)}/(E - P)` (eq. 4-1; ``NA`` when the excess
    is not positive; the variance of :math:`P` is ignored, as in the HSM's measure).
    When :math:`k` of the SPF is per unit length (:math:`k = k_0/\ell`, as in HSM eq.
    10-7), give ``kper = TRUE``. ``stat`` names the measure that ranks the windows.

    **Assumptions and limits**

    One route of one site type; the SPF rate is the same along the route (a route with
    changing traffic should be split); collisions are located without error. Only
    positions in :math:`[a, b]` are allowed. Windows on several routes, and windows
    bridging routes of different types, are not formed: call once per route.

    Reproduces the windows of Highway Safety Manual (2010) Table 4-18 (mile points 1.2
    to 2.0, 0.3-mile windows, 0.1-mile increments), the window positions of the
    peak-searching example of section 4.2.2 (0.47 miles: last windows 0.37-0.47 and
    0.27-0.47), and the RSI arithmetic of window 1d of section 4.4.2 (1,635,700 / 11 =
    148,700).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 1, chapter 4, section 4.2.2 (sliding window and
    peak searching, pp. 4-15 to 4-18, equation 4-1) and section 4.4.2 sample problems
    (pp. 4-80 to 4-83, equations 4-47 and 4-48). AASHTO, Washington, DC. ISBN
    978-1-56051-477-0.

    .. rdoc end

    """
    return jcall("slwin", pos=pos, **{"from": from_}, to=to, win=win, step=step, w=w, meth=meth, spf=spf, k=k,
                 kper=kper, cv=cv, stat=stat)


def cgba(trt: Any, cmp: Any, yrs: Any, level: Any = 0.95) -> Any:
    r"""Before-after evaluation with a comparison group.


    .. rdoc begin

    Parameters
    ----------
    trt
        The treated sites: a data frame with columns ``xb``, ``xa`` (observed before
        and after) and ``pb``, ``pa`` (predicted before and after, summed over each
        period).
    cmp
        The comparison sites: a data frame with the same columns.
    yrs
        The lengths of the periods in years: ``c(tb, ta, cb, ca)``, treated before and
        after, comparison before and after.
    level
        The level of the interval of OR. Default ``0.95``.

    Returns
    -------
    A list of class ``cgba``: ``tab``, one row per treated site (``xb``, ``xa``,
    ``cb``, ``ca``, ``r``, ``exa``, ``or``, ``lor``, ``s2``, ``w``); ``or``, ``lor``,
    ``eff``, ``se``, ``z``, ``lo``, ``hi`` (interval of OR), ``sw`` (sum of weights),
    ``used`` (sites pooled), ``level``.

    ``plot()``: each pooled site's log odds ratio with its interval
    :math:`R_i \pm z_{1-\alpha/2} s_i` at the fit's ``level``, the pooled :math:`R`
    dashed; invisibly, the data drawn (``site``, ``lor``, ``lo``, ``hi``).

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Treated sites :math:`i = 1..n` with observed :math:`X_{iB}, X_{iA}` and SPF-predicted
    :math:`P_{iB}, P_{iA}` collisions summed over the before and after periods;
    comparison sites :math:`j = 1..m` with :math:`X_{jB}, X_{jA}, P_{jB}, P_{jA}`; period
    lengths in years :math:`Y_{BT}, Y_{AT}, Y_{BC}, Y_{AC}` (``yrs``). For each pair (HSM
    eq. 9A.2-1 to 9A.2-8)

    .. math::

       a_{ijB} = \frac{P_{iB}}{P_{jB}}\frac{Y_{BT}}{Y_{BC}},\quad a_{ijA} = \frac{P_{iA}}{P_{jA}}\frac{Y_{AT}}{Y_{AC}},\quad C_{iB} = \sum_j X_{jB} a_{ijB},\quad C_{iA} = \sum_j X_{jA} a_{ijA},

    the comparison ratio :math:`r_i = C_{iA}/C_{iB}`, the expected after collisions
    without treatment :math:`\hat X_{iA} = X_{iB} r_i`, and (eq. 9A.2-9 to 9A.2-17)

    .. math::

       \mathrm{OR}_i = X_{iA}/\hat X_{iA},\quad R_i = \ln \mathrm{OR}_i, \quad s_i^2 = \frac{1}{X_{iB}} + \frac{1}{X_{iA}} + \frac{1}{C_{iB}} + \frac{1}{C_{iA}},\quad w_i = 1/s_i^2,

    .. math::

       R = \frac{\sum_i w_i R_i}{\sum_i w_i},\quad \mathrm{OR} = e^R,\quad \mathrm{SE} = 100\,\frac{\mathrm{OR}}{\sqrt{\sum_i w_i}},

    and the safety effectiveness :math:`100(1 - \mathrm{OR})` per cent (the manual's eq.
    9A.2-16 prints :math:`1 - R`; its sample problem computes :math:`1 - \mathrm{OR}`, as
    here). SE is the delta-method standard error of :math:`100\,e^R`. ``z`` is
    effectiveness / SE; the manual calls :math:`|z| \ge 1.7` significant at about 90 per
    cent and :math:`\ge 2` at about 95 per cent. The interval of OR is
    :math:`\exp(R \pm z_{1-\alpha/2} / \sqrt{\sum w_i})` (normal on the log scale; not in
    the manual).

    **Algorithm**

    Closed forms: for each treated site the sums over the comparison sites, then the
    pooling; of the order of :math:`n m` operations.

    **Assumptions and failure**

    The comparison sites share the treated sites' trends in traffic, weather and
    reporting (the comparison ratio carries them), and the treated sites were not
    chosen for high before counts (no correction for regression to the mean: use
    ``ebsafe()`` for that). Collisions are Poisson (the variance terms are
    :math:`1/X`). A treated site with no collisions in one of the periods has no log
    odds ratio: it is left out of the pooling with a warning and ``NA`` in its row (the
    manual's sample problem drops three such sites); every comparison sum
    :math:`C_{iB}, C_{iA}` must be positive.

    Reproduces Highway Safety Manual (2010) section 9.11 (13 passing-lane sites, 15
    comparison sites: OR = 1.391, safety effectiveness -39.1 per cent, sum of weights
    17.78, not significant).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 1, chapter 9, section 9.4.2 and sample problem
    9.11 (pp. 9-23 to 9-31), appendix 9A.2 (equations 9A.2-1 to 9A.2-17, pp. 9-38 to
    9-41). AASHTO, Washington, DC. ISBN 978-1-56051-477-0.

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Chapter 7 (before-after
    studies).

    .. rdoc end

    """
    return jcall("cgba", trt=trt, cmp=cmp, yrs=yrs, level=level)


def shfpr(xb: Any, nb: Any, xa: Any, na: Any, level: Any = 0.9) -> Any:
    r"""Shift of proportions of a target collision type after a treatment.


    .. rdoc begin

    Parameters
    ----------
    xb
        Target and all collisions of each site before.
    nb
        Target and all collisions of each site before.
    xa
        Target and all collisions of each site after.
    na
        Target and all collisions of each site after.
    level
        The confidence level of the decision (default 0.9).

    Returns
    -------
    A list of class ``shfpr``: ``tab`` (``pb``, ``pa``, ``d``, ``rank``, the rank
    ``NA`` at a zero difference), ``dbar``, ``tplus``, ``nstar``, ``p``, ``sig``,
    ``level``.

    .. rdoc end

    Notes
    -----
    :math:`d_i = x_{iA}/N_{iA} - x_{iB}/N_{iB}`, average :math:`\bar d`;
    :math:`T^+` = sum of the (average) ranks of :math:`|d_i|` over the
    positive :math:`d_i \ne 0`; exact two-sided p-value from the
    conditional law of :math:`T^+` given the ranks (signs + or - with
    probability 1/2). Highway Safety Manual (2010), appendix 9A.3. The
    arguments and result are those of R's ``shfpr()``.

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Treated sites :math:`i = 1..n`: target collisions :math:`x_{iB}` of :math:`N_{iB}`
    before and :math:`x_{iA}` of :math:`N_{iA}` after. With
    :math:`p_{iB} = x_{iB}/N_{iB}`, :math:`p_{iA} = x_{iA}/N_{iA}` and
    :math:`d_i = p_{iA} - p_{iB}` (HSM eq. 9A.3-1 to 9A.3-3) the average shift is

    .. math::

       \bar d = \frac{1}{n}\sum_i d_i.

    (eq. 9A.3-4). The test (eq. 9A.3-5 to 9A.3-7) ranks :math:`|d_i|` of the
    :math:`n^*` sites with :math:`d_i \ne 0`, ties at their average rank, and sums the
    ranks of the positive differences,

    .. math::

       T^+ = \sum_{d_i > 0} \mathrm{rank}(|d_i|).

    Under the null hypothesis that the differences are symmetric about 0, each sign is + or - with probability 1/2 independently given the ranks; the exact law of
    :math:`T^+` given the (tied) ranks is computed by convolution over the doubled
    ranks (whole numbers), and the two-sided p-value is
    :math:`\min\{1, 2\min[P(T^+ \ge t), P(T^+ \le t)]\}`. This is exact with or without ties
    (conditional on the ranks), and equals ``stats::wilcox.test(d, exact = TRUE)`` when
    there are no ties or zeros. The manual's rule, significant when :math:`T^+` is
    outside its two tabled critical values, is replaced by :math:`p \le 1 -```level``.

    **Assumptions and failure**

    Sites independent; the change in proportion is measured against no comparison
    group, so anything else that changed the share of the type (reporting thresholds,
    injury coding) is credited to the treatment. Proportions are unweighted: a site
    with two collisions counts as much as one with forty. A site with no collisions in
    a period has no proportion and is refused in words; all differences zero is refused
    (no test). The convolution has :math:`O(n^{*3})` cost; :math:`n^*` up to a few
    thousand is fast.

    Reproduces Highway Safety Manual (2010) section 9.12 (13 passing-lane sites,
    fatal-and-injury share: average shift 0.10, :math:`T^+ = 54`, not significant at 90
    per cent).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 1, chapter 9, sample problem 9.12 (pp. 9-31 to
    9-33) and appendix 9A.3 (equations 9A.3-1 to 9A.3-7, pp. 9-41 to 9-43). AASHTO,
    Washington, DC. ISBN 978-1-56051-477-0.

    Hollander, M. and Wolfe, D. A. (1973). *Nonparametric Statistical Methods*. Wiley,
    New York (the edition the HSM cites; the signed-rank law is computed here, not read
    from it).

    .. rdoc end

    """
    return jcall("shfpr", xb=xb, nb=nb, xa=xa, na=na, level=level)


def safbc(ben: Any, cost: Any, i: Any = None, y: Any = None, red: Any = None, proj: Any = None) -> Any:
    r"""Economic appraisal and priority of safety projects.


    .. rdoc begin

    Parameters
    ----------
    ben
        Benefit of each project: annual (with ``i``) or present value.
    cost
        Present cost of each project: positive numbers.
    i
        ``NULL`` (the default: ``ben`` is already a present value), or the discount
        rate (0.04 for 4 per cent).
    y
        The service life in years: one positive number, needed with ``i`` and not read
        without it (default ``NULL``).
    red
        ``NULL`` (the default; ``ceff`` is then ``NA``), or the collisions each project
        avoids: positive numbers.
    proj
        ``NULL`` (the default: the projects are numbered ``"1"``, ``"2"``, ...), or
        project names.

    Returns
    -------
    A data frame of class ``safbc`` with one row per project: ``proj``, ``pvb``,
    ``cost``, ``npv``, ``bcr``, ``ceff`` (``NA`` without ``red``), ``rnpv`` (rank by
    NPV), ``rinc`` (incremental benefit-cost rank).

    .. rdoc end

    Notes
    -----
    :math:`\mathrm{PV} = B((1+i)^y-1)/(i(1+i)^y)` for an annual benefit
    (HSM eq. 7-2), :math:`\mathrm{NPV} = \mathrm{PV} - K`,
    :math:`\mathrm{BCR} = \mathrm{PV}/K`, cost-effectiveness
    :math:`K/\Delta N`; incremental ranking of projects with BCR above 1 by
    :math:`(\mathrm{PV}_h - \mathrm{PV}_c)/(K_h - K_c) > 1` (eq. 8-3).
    Highway Safety Manual (2010), chapters 7-8. The arguments and result
    are those of R's ``safbc()``.

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Projects :math:`j`, benefit :math:`B_j` and present cost :math:`K_j`. With a
    discount rate :math:`i` and service life :math:`y` years, ``ben`` is a uniform
    annual benefit converted by (HSM eq. 7-1, 7-2)

    .. math::

       \mathrm{PV}_j = B_j \frac{(1+i)^y - 1}{i(1+i)^y}

    (:math:`y B_j` when :math:`i = 0`); without ``i``, ``ben`` is already a present value.
    Then :math:`\mathrm{NPV}_j = \mathrm{PV}_j - K_j` (eq. 7-3, 8-2),
    :math:`\mathrm{BCR}_j = \mathrm{PV}_j / K_j` (eq. 7-4) and, with the collisions avoided
    :math:`\Delta N_j` (``red``), the cost-effectiveness :math:`K_j / \Delta N_j` (eq.
    8-1).

    **Incremental benefit-cost ranking**

    The projects with :math:`\mathrm{BCR} > 1` are ordered by cost (ties by their order
    in the input). Starting from the cheapest, the current choice :math:`c` is compared
    with each next project :math:`h` in turn by
    :math:`(\mathrm{PV}_h - \mathrm{PV}_c)/(K_h - K_c)` (eq. 8-3): above 1 the dearer
    project becomes the choice; at equal cost the one with the larger benefit does (HSM
    section 8.4.3). The last choice gets the highest priority; the procedure is
    repeated without it until every project is ranked (HSM chapter 8). Projects with
    :math:`\mathrm{BCR} \le 1` are not ranked (``NA``). No budget constraint is imposed;
    for one, choose by integer programming (not done here).

    **Assumptions**

    Benefits are the monetised collisions avoided (expected collisions times a cost per
    collision by severity, e.g. from ``ebsafe()`` and a crash modification factor);
    constant annual benefits over the service life when ``i`` is given; costs already
    in present value.

    Reproduces Highway Safety Manual (2010) section 8.4 sample problem (tables 8-8 to
    8-11: net present values and the incremental ranking of nine projects, Intersection
    2 first and Intersection 7 last).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 1, chapter 7 (economic appraisal, equations 7-1
    to 7-4) and chapter 8 (prioritize projects, equations 8-1 to 8-3, sample problem
    tables 8-8 to 8-11). AASHTO, Washington, DC. ISBN 978-1-56051-477-0.

    .. rdoc end

    """
    return jcall("safbc", ben=ben, cost=cost, i=i, y=y, red=red, proj=proj)


def spfprd(nspf: Any, cmf: Any = None, cal: Any = 1, obs: Any = None, k: Any = None, proj: Any = False) -> Any:
    r"""Predictive method: SPF times CMFs and calibration, with EB.


    .. rdoc begin

    Parameters
    ----------
    nspf
        The SPF prediction of each site: positive numbers.
    cmf
        ``NULL`` (all 1), the combined CMF of each site, or a matrix of CMFs with a row
        per site (with one site: a vector of its CMFs).
    cal
        The calibration factor: positive (default 1).
    obs
        ``NULL`` (the default: no EB estimate and no ``chat``), or the observed
        collisions of each site.
    k
        ``NULL`` (the default: no EB estimate), or the overdispersion (one, or one per
        site) for the EB estimate.
    proj
        ``TRUE`` for the project-level EB method: ``obs`` is then the project's
        observed total (one number) and ``k`` is needed (default ``FALSE``).

    Returns
    -------
    A list of class ``spfprd``: ``tab`` with one row per site (``nspf``, ``cmf``,
    ``npred``, and with ``obs``: ``obs``, and with ``k``: ``w``, ``nexp``, ``var``;
    with ``proj``: ``k``, ``nw0``, ``nw1``); ``cal``; ``chat`` (with ``obs``); with
    ``proj``, ``proj``: one row of ``npred``, ``obs``, ``nw0``, ``nw1``, ``w0``,
    ``n0``, ``w1``, ``n1``, ``nexp``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Sites :math:`i`: :math:`N_{\mathrm{spf},i}` (``nspf``, base-condition prediction
    for the period), CMFs :math:`\mathrm{CMF}_{1i}, \dots, \mathrm{CMF}_{yi}` (``cmf``:
    one value per site, a vector of factors common to all sites when there is one site,
    or a matrix with a row per site), calibration factor :math:`C` (``cal``). HSM eq.
    C-1 / 10-1:

    .. math::

       N_{\mathrm{pred},i} = N_{\mathrm{spf},i} \Big(\prod_{l} \mathrm{CMF}_{li}\Big) C.

    With observed collisions :math:`X_i` of the same period and the SPF's
    overdispersion :math:`k_i` (eq. A-4, A-5):

    .. math::

       w_i = \frac{1}{1 + k_i N_{\mathrm{pred},i}},\quad N_{\mathrm{exp},i} = w_i N_{\mathrm{pred},i} + (1 - w_i) X_i,\quad \mathrm{Var} = (1 - w_i) N_{\mathrm{exp},i},

    the variance being that of the gamma posterior (HSM eq. C-9 form, as in
    ``ebsafe()``). The calibration factor of the sites as a calibration sample is (eq.
    A-1, computed with :math:`C = 1`)

    .. math::

       \hat C = \sum_i X_i \Big/ \sum_i N_{\mathrm{spf},i}\prod_l \mathrm{CMF}_{li}.

    **Assumptions and limits**

    The SPF, its :math:`k` and the CMFs fit the site type; CMFs act multiplicatively
    and independently (the HSM's assumption); the observed and predicted counts cover
    the same years. The SPF itself is not evaluated here (its coefficients are data of
    the manual: compute ``nspf`` from them, or fit one with ``nbreg()``); :math:`k` per
    unit length must be divided by the length before the call. No variance is given for
    the project-level estimate (the HSM gives none).

    **Project-level EB**

    With ``proj = TRUE``, ``obs`` is the observed total of the project (its sites'
    crashes not assigned to sites) and the HSM Part C appendix A.2.5 combination is
    computed (eq. A-8 to A-14), with :math:`N_p = \sum_i N_{\mathrm{pred},i}`:

    .. math::

       N_{w0} = \sum_i k_iN_{\mathrm{pred},i}^2,\quad N_{w1} = \sum_i \sqrt{k_iN_{\mathrm{pred},i}},\quad w_0 = \frac{1}{1 + N_{w0}/N_p}, \quad w_1 = \frac{1}{1 + N_{w1}/N_p},

    .. math::

       N_0 = w_0N_p + (1 - w_0)X,\quad N_1 = w_1N_p + (1 - w_1)X,\quad N_{\mathrm{exp}} = (N_0 + N_1)/2,

    :math:`w_0` treating the sites' crash frequencies as independent, :math:`w_1` as
    perfectly correlated, and the estimate the mean of the two. A severity share of
    :math:`N_{\mathrm{exp}}` is :math:`N_{\mathrm{exp}}` times that severity's share of
    :math:`N_p` (worksheet SP6B): multiply ``proj$nexp`` by it.

    Reproduces Highway Safety Manual (2010) section 10.12.1 sample problem 1 (rural
    two-lane tangent, 1.5 mi, 10,000 veh/day: :math:`N_{\mathrm{spf}}` 4.008, CMFs
    1.17, 1.09, 1.01, 1.07, :math:`C = 1.10`: 6.1 crashes a year). Reproduces sample
    problem 6 of chapter 10 (project-level EB, worksheet SP6A, pp. 10-63 to 10-65:
    :math:`N_p` 9.466, 15 observed, :math:`w_0` 0.463, :math:`N_0` 12.438, :math:`w_1`
    0.739, :math:`N_1` 10.910, 11.674).

    **References**

    American Association of State Highway and Transportation Officials (2010). *Highway
    Safety Manual*, 1st edition, volume 2, Part C introduction (equation C-1), chapter
    10 (equation 10-1, sample problem 10.12.1, pp. 10-35 to 10-38; sample problem 6,
    pp. 10-63 to 10-65) and Part C appendix A (equations A-1, A-4, A-5, A-8 to A-14).
    AASHTO, Washington, DC. ISBN 978-1-56051-477-0.

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.

    .. rdoc end

    """
    return jcall("spfprd", nspf=nspf, cmf=cmf, cal=cal, obs=obs, k=k, proj=proj)


def curepl(y: Any, mu: Any, x: Any = None, z: Any = 2, adj: Any = False) -> Any:
    r"""Cumulative residual (CURE) table of a count model.


    .. rdoc begin

    Parameters
    ----------
    y
        Observed counts.
    mu
        Fitted means, one per count.
    x
        ``NULL`` (the fitted values), or the variable to order by.
    z
        The multiplier of the limits. Default ``2``.
    adj
        ``TRUE`` for the curve adjusted to start and end at 0. Default ``FALSE``.

    Returns
    -------
    A data frame of class ``curepl``, sorted by ``x``: ``x``, ``res``, ``cum``, ``s2``
    (cumulative squared residuals), ``sd`` (:math:`\sigma^*`), ``lo``, ``hi``, ``out``
    (``cum`` outside the limits).

    .. rdoc end

    Notes
    -----
    Sorted by ``x``: :math:`S_j = \sum_{l\le j} r_l`, :math:`r = y - \mu`,
    :math:`\sigma^2_j = \sum_{l\le j} r_l^2`, limits :math:`\pm z
    \sqrt{\sigma^2_j(1 - \sigma^2_j/\sigma^2_n)}` (Lord, Qin and
    Geedipally 2021, eq. 2.25-2.26). The arguments and result are those of
    R's ``curepl()``.

    .. rdoc begin

    From the R help page:

    **Notation and estimator**

    Observations :math:`i`, observed :math:`y_i`, fitted :math:`\hat\mu_i`, and the
    variable :math:`x_i` (``x``; by default the fitted values). Sort by :math:`x` (ties
    kept in input order) and let :math:`r_{(j)} = y_{(j)} - \hat\mu_{(j)}`. Then

    .. math::

       S_j = \sum_{l \le j} r_{(l)},\quad \sigma^2_j = \sum_{l \le j} r_{(l)}^2,\quad \sigma^{*2}_j = \sigma^2_j\big(1 - \sigma^2_j / \sigma^2_n\big),

    and the limits are :math:`\pm z\,\sigma^*_j` with :math:`z = 2` by default (Lord et
    al. 2021, eq. 2.25-2.26, after Hauer and Bamfo 1997): :math:`\sigma^{*2}_j` is the
    variance of the cumulative residual at :math:`j` given its value at :math:`n` (a
    random walk conditioned to end at :math:`S_n`), estimated with each residual's
    square as its variance. With ``adj = TRUE`` the curve is the cumulative residual less
    the straight line from :math:`(x_{(1)}, S_1)` to :math:`(x_{(n)}, S_n)` in :math:`x`,
    so that it starts and ends at 0 (the adjustment Lord et al. describe for comparing
    models).

    **Algorithm**

    Order the rows by :math:`x` (a stable sort), then the cumulative sums of the
    residuals and of their squares, :math:`\sigma^*_j` and the limits; with ``adj``,
    the straight line taken off (when all :math:`x` are equal, :math:`S_1` alone). One
    pass after the sort. A set of residuals that are all 0 is refused: there is no
    band.

    **Assumptions and use**

    Residuals independent; the band is pointwise and approximate (about 95 per cent at
    :math:`z = 2` for a Gaussian walk). A curve outside the band over a range of
    :math:`x`, or long runs up or down, show bias of the fitted values there. The model
    is not refitted here: pass the fitted values of ``nbreg()``, ``cntreg()`` or
    ``spfprd()``.

    Reproduces Lord, Qin and Geedipally (2021) Table 2.9 (the limits at ranks 1 and 2:
    24.7 and 64.9 from cumulative squared residuals 152.6 and 1,054.7 of a total
    1,660,753.9).

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 2.7.2.8, pp. 50-53,
    equations 2.25 and 2.26, table 2.9.

    Hauer, E. and Bamfo, J. (1997). Two tools for finding what function links the
    dependent variable to the explanatory variables. In *Proceedings of the ICTCT 1997
    Conference*, Lund, Sweden (cited from Lord et al.; not read here).

    .. rdoc end

    """
    return jcall("curepl", y=y, mu=mu, x=x, z=z, adj=adj)


def ttcpet(gap: Any = None, vf: Any = None, vl: Any = None, dt: Any = 0.1, thr: Any = 1.5, tout: Any = None,
           tin: Any = None) -> Any:
    r"""Time to collision and post-encroachment time.


    .. rdoc begin

    Parameters
    ----------
    gap
        The gap :math:`D_t` at each time step; ``NULL`` (default) with only PET.
    vf
        The speeds of the follower and the leader (default ``NULL``; needed with
        ``gap``).
    vl
        The speeds of the follower and the leader (default ``NULL``; needed with
        ``gap``).
    dt
        The time step :math:`\tau` (default 0.1).
    thr
        The TTC threshold :math:`T^*` (default 1.5).
    tout
        ``NULL`` (default; no PET), or for each event the time the first road user left
        the conflict area and the time the second entered it.
    tin
        ``NULL`` (default; no PET), or for each event the time the first road user left
        the conflict area and the time the second entered it.

    Returns
    -------
    A list of class ``ttcpet``: ``ttc`` (per step), ``min``, ``tet``, ``tit``, ``thr``,
    ``dt`` (with ``gap``), and ``pet`` (with ``tout``, ``tin``).

    .. rdoc end

    Notes
    -----
    :math:`\mathrm{TTC}_t = D_t/(V_t - V^l_t)` when the follower is faster
    (else infinite); :math:`\mathrm{TET} = \tau\sum_t \delta_t`,
    :math:`\mathrm{TIT} = \tau\sum_t \delta_t (T^* - \mathrm{TTC}_t)`,
    :math:`\delta_t = 1\{\mathrm{TTC}_t \le T^*\}`;
    :math:`\mathrm{PET} = t_{in} - t_{out}` (Lord, Qin and Geedipally 2021,
    eq. 11.1-11.3). The arguments and result are those of R's ``ttcpet()``.

    .. rdoc begin

    From the R help page:

    **Definitions**

    At time steps :math:`t = 1..T` of length :math:`\tau` (``dt``), the gap :math:`D_t`
    between the front of the follower and the rear of the leader and their speeds
    :math:`V_t` (follower) and :math:`V_{t}^{l}` (leader):

    .. math::

       \mathrm{TTC}_t = \frac{D_t}{V_t - V_t^{l}}\quad (V_t > V_t^{l}),

    and ``Inf`` when the follower is not faster (no collision course; Lord et al. 2021,
    eq. 11.1, after Hayward 1971). With threshold :math:`T^*` (``thr``) and
    :math:`\delta_t = 1\{0 \le \mathrm{TTC}_t \le T^*\}` (eq. 11.2, 11.3, sums for the
    integral):

    .. math::

       \mathrm{TET} = \sum_t \delta_t \tau,\qquad \mathrm{TIT} = \sum_t \delta_t (T^* - \mathrm{TTC}_t)\tau.

    Post-encroachment time of an event:
    :math:`\mathrm{PET} = t_{\mathrm{in}} - t_{\mathrm{out}}`, the time the second road
    user enters the conflict area less the time the first left it (Lord et al. 2021,
    section 11.5.2); negative values (both inside together) are refused.

    **Assumptions**

    Constant speeds over the prediction (TTC ignores acceleration and evasive action;
    the modified TTC of eq. 11.4 is not computed), one leader-follower pair on one
    path, distances and speeds in consistent units (metres and metres per second give
    seconds). Missing values are refused. Threshold values in the literature range from
    1 to 3 s (Lord et al. 2021, p. 377). Peaks over a threshold of these measures can
    be modelled with ``gpdmle()``.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Chapter 11, section 11.5.2,
    pp. 376-377, equations 11.1 to 11.3.

    Hayward, J. C. (1971). Near misses as a measure of safety at urban intersection.
    Master's thesis, The Pennsylvania State University (cited from Lord et al.; not
    read here).

    Jiao, Y., Calvert, S. C., van Cranenburgh, S. and van Lint, H. (2026). Learning
    collision risk proactively from naturalistic driving data at scale. *Nature Machine
    Intelligence*, 8(3), 337-350. `https://doi.org/10.1038/s42256-026-01189-w
    <https://doi.org/10.1038/s42256-026-01189-w>`__. arXiv:2505.13556. A recent source
    on two-dimensional surrogate safety measures (its Table 4).

    .. rdoc end

    """
    return jcall("ttcpet", gap=gap, vf=vf, vl=vl, dt=dt, thr=thr, tout=tout, tin=tin)


def gpdmle(x: Any, u: Any = None, type: Any = None, rp: Any = None, level: Any = 0.95) -> Any:  # noqa: A002
    r"""Generalised Pareto (peaks over threshold) and GEV (block maxima) fits.


    .. rdoc begin

    Returns
    -------
    A list of class ``gpdmle``: ``par`` (a data frame of ``est``, ``se``, ``lo``,
    ``hi`` by parameter), ``cov``, ``loglik``, ``rl`` (a data frame of ``rp``, ``est``,
    ``se``, ``lo``, ``hi``), ``n``, ``k`` (excesses), ``zeta``, ``u``, ``type``,
    ``conv``, ``iter``, ``y`` (the excesses or maxima), ``level``.

    .. rdoc end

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
    The arguments and result are those of R's ``gpdmle()``.

    .. rdoc begin

    From the R help page:

    **Models**

    GPD (Coles 2001, section 4.3, eq. 4.10): :math:`k` excesses :math:`y_i = x_i - u` of
    the :math:`x_i > u`, scale :math:`\sigma > 0`, shape :math:`\xi`,

    .. math::

       \ell(\sigma,\xi) = -k\log\sigma - (1 + 1/\xi)\sum_i \log(1 + \xi y_i/\sigma),

    with :math:`1 + \xi y_i/\sigma > 0`; at :math:`\xi = 0` the exponential
    :math:`-k\log\sigma - \sum y_i/\sigma`. GEV (Coles 2001, section 3.3.2, eq. 3.7, 3.9):
    :math:`m` maxima, :math:`z_i = (x_i - \mu)/\sigma`,

    .. math::

       \ell = -m\log\sigma - (1 + 1/\xi)\sum_i\log(1 + \xi z_i) - \sum_i (1 + \xi z_i)^{-1/\xi},

    and at :math:`\xi = 0` the Gumbel :math:`-m\log\sigma - \sum z_i - \sum e^{-z_i}`. The code
    uses the :math:`\xi = 0` forms when :math:`|\xi| < 10^{-6}`.

    **Return levels and variances**

    GEV: the level exceeded with probability :math:`p = 1/T` per block,
    :math:`z_p = \mu - \frac{\sigma}{\xi}[1 - y_p^{-\xi}]`, :math:`y_p = -\log(1 - p)`
    (:math:`\mu - \sigma\log y_p` at :math:`\xi = 0`; eq. 3.10). GPD: the level exceeded
    once in :math:`T` observations, :math:`x_T = u + \frac{\sigma}{\xi}[(T\zeta_u)^\xi - 1]`
    with :math:`\zeta_u = k/n` (eq. 4.13; :math:`u + \sigma\log(T\zeta_u)` at
    :math:`\xi = 0`, eq. 4.14), with
    :math:`\mathrm{Var}(\hat\zeta_u) = \hat\zeta_u(1 - \hat\zeta_u)/n` added as an
    independent component (section 4.3.3). Variances: the inverse of the observed
    information, a central-difference Hessian of :math:`-\ell` at the estimate (steps
    :math:`10^{-4}\max(1, |\theta_j|)`), on the scale :math:`(\mu, \sigma, \xi)`;
    return-level standard errors by the delta method
    :math:`\mathrm{Var}(\hat z) \approx \nabla z^\top V \nabla z` (eq. 3.11 and 4.15) with the
    analytic gradient printed there; at :math:`\xi = 0` its :math:`\xi` component is the
    limit :math:`\sigma(\log y_p)^2/2` (GEV) or :math:`\sigma\log^2(T\zeta_u)/2` (GPD),
    not zero, so :math:`\mathrm{Var}(\hat\xi)` still enters. Intervals are estimate
    :math:`\pm z_{1-\alpha/2}` SE (normal; profile-likelihood intervals, better for
    return levels, are not computed).

    **Algorithm**

    Nelder-Mead on :math:`(\log\sigma, \xi)` or :math:`(\mu, \log\sigma, \xi)`
    (coefficients 1, 2, 0.5, 0.5; initial steps 0.1), from :math:`\sigma_0 = \bar y`,
    :math:`\xi_0 = 0.1` (GPD) or the Gumbel moment estimates and :math:`\xi_0 = 0.1` (GEV),
    stopping when the simplex's function values agree to :math:`10^{-12}(1 + |\ell|)` or
    after 4000 iterations (``conv`` is then ``FALSE``); infeasible points have
    :math:`-\ell = \infty`. The fit is compiled in the C++ core: R and the command line
    run the same code.

    **Assumptions**

    Independent, identically distributed exceedances (decluster dependent peaks first)
    or block maxima of long enough blocks; the threshold high enough that the GPD holds
    (check the stability of :math:`\xi` over thresholds). Coles (2001, section 3.3.1)
    reports from Smith (1985): for :math:`\xi > -0.5` the maximum likelihood estimators
    are regular (the usual asymptotic normality); for :math:`-1 < \xi < -0.5` they are
    obtainable but not asymptotically standard; for :math:`\xi < -1` they are unlikely to
    be obtainable. The statement is made for the GEV; the GPD has the same kind of
    finite upper end point :math:`u - \sigma/\xi` when :math:`\xi < 0`. The standard errors
    and intervals returned are not valid when :math:`\hat\xi \le -0.5`; such fits are not
    refused. Fewer than 5 excesses or maxima are refused, as are return periods not
    above the mean spacing of the excesses :math:`n/k` (GPD) or not above 1 block
    (GEV), and a fit whose information matrix is not positive definite.

    **References**

    Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme Values*.
    Springer, London. ISBN 978-1-84996-874-4 (eBook ISBN 978-1-4471-3675-0),
    doi:10.1007/978-1-4471-3675-0. Chapter 3, sections 3.3.1 to 3.3.3 (equations 3.7 to
    3.11), pp. 54-56; chapter 4, sections 4.3.2 and 4.3.3 (equations 4.10 to 4.15), pp.
    80-82.

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 11.6 (extreme value
    theory of traffic conflicts).

    Smith, R. L. (1985). Maximum likelihood estimation in a class of nonregular cases.
    *Biometrika*, 72(1), 67-90. `https://doi.org/10.1093/biomet/72.1.67
    <https://doi.org/10.1093/biomet/72.1.67>`__. (The regularity conditions on
    :math:`\xi`, as reported by Coles 2001, section 3.3.1.)

    .. rdoc end

    """
    return jcall("gpdmle", x=x, u=u, type=type, rp=rp, level=level)


def zicnt(y: Any, x: Any = None, z: Any = None, expo: Any = None, dist: Any = None, type: Any = None,  # noqa: A002
          level: Any = 0.95, maxit: Any = 500) -> Any:
    r"""Zero-inflated and hurdle Poisson / negative binomial regression.


    .. rdoc begin

    Parameters
    ----------
    y
        The counts: whole numbers from 0, with zeros and positive counts both present.
    x
        ``NULL`` (an intercept only) or the covariates of the count part: a numeric
        vector, matrix or data frame, one row per count; an intercept is always added.
    z
        ``NULL`` (an intercept only) or the covariates of the zero part, as ``x``.
    expo
        ``NULL`` (default; exposure 1, no offset) or the exposure of each count
        (vehicle-kilometres, years): positive numbers; its logarithm is the offset of
        the count part.
    dist
        ``"poisson"`` or ``"negbin"`` (NB2). Default ``"poisson"``.
    type
        ``"zi"`` (zero-inflated) or ``"hurdle"`` (default ``"zi"``).
    maxit
        The most BFGS steps: a whole number from 1. Default ``500``.

    Returns
    -------
    A list of class ``zicnt``: ``coef``, a data frame with a row per coefficient
    (``part`` ``"count"`` or ``"zero"``, ``term``, ``est``, ``se``, ``z``, ``p``,
    ``lo``, ``hi``); ``theta``, ``setheta``, ``thlo``, ``thhi`` (NB2; ``NA`` for
    Poisson) and ``alpha`` :math:`= 1/\theta`; ``cov``, the covariance of
    :math:`(\beta, \gamma, \log\theta)`; ``loglik``, ``aic``, ``npar``; ``p0`` and
    ``mu``, fitted zero probabilities and means per unit; ``zeros``, observed and
    expected numbers of zeros; ``n``, ``dist``, ``type``, ``conv``, ``iter``,
    ``level``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and models**

    Units :math:`i = 1, \dots, n`, counts :math:`y_i`, count covariates :math:`x_i` (``x``,
    an intercept added), zero covariates :math:`z_i` (``z``, an intercept added;
    intercept only by default), exposure :math:`E_i` (``expo``, 1 by default). Count
    part: :math:`\log\mu_i = \log E_i + x_i^\top\beta`, with :math:`f(y; \mu)` the Poisson
    :math:`e^{-\mu}\mu^y/y!` or the NB2
    :math:`\frac{\Gamma(y + \theta)}{ \Gamma(\theta) y!}\big(\frac{\theta}{\theta + \mu}\big)^\theta \big(\frac{\mu}{\theta + \mu}\big)^y`
    (Lord et al. 2021, eq. 3.6, with :math:`\theta = 1/\alpha`, variance
    :math:`\mu + \mu^2/\theta`), :math:`f_0 = f(0; \mu)`. Zero part:
    :math:`\pi_i = \mathrm{logit}^{-1}(z_i^\top\gamma)`.

    Zero-inflated (``type = "zi"``; Lambert 1992): :math:`\pi_i` is the probability of
    the zero state,

    .. math::

       P(y_i = 0) = \pi_i + (1 - \pi_i) f_0,\quad P(y_i = y) = (1 - \pi_i) f(y; \mu_i),\ y > 0;

    mean :math:`(1 - \pi_i)\mu_i`. Hurdle (``type = "hurdle"``; Mullahy 1986):
    :math:`\pi_i` is the probability of a positive count,

    .. math::

       P(y_i = 0) = 1 - \pi_i,\quad P(y_i = y) = \pi_i \frac{f(y; \mu_i)}{1 - f_0},\ y > 0;

    mean :math:`\pi_i\mu_i/(1 - f_0)`. These are the parameterisations of
    ``pscl::zeroinfl()`` and ``pscl::hurdle()`` (binomial logit zero part), so the
    coefficients compare directly.

    **Estimator and variance**

    :math:`\hat\vartheta = (\hat\beta, \hat\gamma, \log\hat\theta)` maximises
    :math:`\ell = \sum_i \log P(y_i)`. The score is analytic: with
    :math:`\eta_i = \log\mu_i`, :math:`\partial\log f(y) /\partial\eta = y - \mu` (Poisson) or
    :math:`\theta(y - \mu)/(\theta + \mu)` (NB2),
    :math:`\partial\log f(y)/\partial\log\theta = \theta[\psi(y + \theta) - \psi(\theta) + \log\frac{\theta}{\theta + \mu} + \frac{\mu - y}{\theta + \mu}]`,
    and the chain rule through the two formulas above. The covariance is the inverse of
    the observed information, a Hessian by central differences of the analytic score
    (steps :math:`10^{-5}\max(1, |\vartheta_j|)`, symmetrised); intervals are Wald,
    estimate :math:`\pm z_{1-\alpha/2}` SE; :math:`\theta`'s on the log scale,
    transformed. ``p0`` is the fitted :math:`P(y_i = 0)`, ``mu`` the fitted mean;
    ``zeros`` compares :math:`\sum_i P(y_i = 0)` with the zeros observed. AIC
    :math:`= -2 \ell + 2q` with :math:`q` parameters.

    **Algorithm**

    The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian with a
    backtracking line search; R and the command line run the same compiled fit, so they
    agree to rounding), until the largest score element is below
    :math:`10^{-8}(1 + |\ell|)` or ``maxit`` steps, from
    :math:`\beta = (\log\bar y, 0, \dots)` (less the mean log exposure), :math:`\gamma = 0`,
    :math:`\log\theta = 0`. ``conv`` is ``FALSE`` when the steps ran out; ``iter`` counts
    the steps. Cost :math:`O(n q)` per evaluation. Points with
    :math:`|\log \theta| \ge 230` are outside the domain. For
    :math:`\theta > 10^3 \max(y_i, 1)` the differences
    :math:`\log\Gamma(y + \theta) - \log\Gamma(\theta)` and
    :math:`\psi(y + \theta) - \psi(\theta)` are taken from :math:`\sum_{j<y}\log(\theta + j)`
    and :math:`\sum_{j<y} 1/(\theta + j)` expanded in :math:`j/\theta` to
    :math:`\theta^{-3}` (error below :math:`y(y/\theta)^4`), as the direct differences
    lose their digits there.

    **Assumptions and cautions**

    Independent units given the covariates; the count model right for the units not in
    the zero state. Lord et al. (2021, section 3.11) warn that a zero state, a
    long-term mean of exactly 0 at a road site with traffic, is not credible for crash
    data, and that a better fit of a ZI or hurdle model is not by itself a reason to
    use it; excess zeros from short periods or low exposure are better handled by the
    exposure and an overdispersed model (``nbreg()``). No Vuong test is computed (its
    use for choosing these models has been criticised; Wilson 2015). A zero part whose
    fitted :math:`\pi` runs to 0 or 1 (perfect separation) gives huge standard errors:
    read ``conv`` and the ``se``.

    Errors: ``y`` not whole numbers from 0 or with no zeros and no positive counts;
    ``x``, ``z`` not finite numeric columns, one row per count; ``expo`` not positive;
    ``level`` outside (0, 1); an information matrix that is not positive definite at
    the fit.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Sections 3.5.2 (eq. 3.6),
    3.7.1 and 3.11, pp. 65-66, 75-76, 94-95.

    Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
    defects in manufacturing. *Technometrics*, 34(1), 1-14. doi:10.2307/1269547.

    Mullahy, J. (1986). Specification and testing of some modified count data models.
    *Journal of Econometrics*, 33(3), 341-365. doi:10.1016/0304-4076(86)90002-3.

    Wilson, P. (2015). The misuse of the Vuong test for non-nested models to test for
    zero-inflation. *Economics Letters*, 127, 51-53. doi:10.1016/j.econlet.2014.12.029.

    .. rdoc end

    """
    return jcall("zicnt", y=y, x=x, z=z, expo=expo, dist=dist, type=type, level=level, maxit=maxit)


def cmpreg(y: Any, x: Any = None, z: Any = None, expo: Any = None, level: Any = 0.95, maxit: Any = 500) -> Any:
    r"""Conway-Maxwell-Poisson regression (Guikema-Coffelt parameterisation).


    .. rdoc begin

    Parameters
    ----------
    y
        The counts: whole numbers from 0, not all 0.
    x
        ``NULL`` (an intercept only) or the covariates of :math:`\mu`: a numeric
        vector, matrix or data frame, one row per count.
    z
        ``NULL`` (an intercept only, one shape) or the covariates of :math:`\nu`, as
        ``x``.
    expo
        ``NULL`` (every exposure 1) or positive exposures; their logarithm is the
        offset of :math:`\log\mu`.
    level
        The level of the intervals. Default ``0.95``.
    maxit
        The most BFGS steps: a whole number from 1. Default ``500``.

    Returns
    -------
    A list of class ``cmpreg``: ``coef`` (``part`` ``"mu"`` or ``"nu"``, ``term``,
    ``est``, ``se``, ``z``, ``p``, ``lo``, ``hi``), ``nu`` (the fitted :math:`\nu_i`),
    ``mean`` and ``var`` (exact fitted moments per unit), ``cov``, ``loglik``, ``aic``,
    ``npar``, ``n``, ``conv``, ``iter``, ``level``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and model**

    Units :math:`i = 1, \dots, n`, counts :math:`y_i`, covariates :math:`x_i` (``x``) and
    :math:`z_i` (``z``), each with an intercept added, exposure :math:`E_i`. Lord et
    al. (2021, eq. 3.9a-3.9d):

    .. math::

       P(y_i = y) = \frac{1}{Z(\mu_i, \nu_i)}\Big(\frac{\mu_i^y}{y!} \Big)^{\nu_i},\quad Z(\mu, \nu) = \sum_{m=0}^\infty \Big( \frac{\mu^m}{m!}\Big)^{\nu},

    :math:`\log\mu_i = \log E_i + x_i^\top\beta`, :math:`\log\nu_i = z_i^\top\gamma`.
    :math:`\nu = 1` is the Poisson; :math:`\nu < 1` over-dispersion, :math:`\nu > 1`
    under-dispersion. In the original form (eq. 3.7a) :math:`\lambda = \mu^\nu` and
    :math:`Z = \sum_m \lambda^m/(m!)^\nu`: the printed eq. 3.7b (with :math:`\lambda^\nu`
    in the numerator) and the sentence that :math:`\nu < 0` gives over-dispersion do not
    match Shmueli et al. (2005), whose form (:math:`\nu \ge 0`, over-dispersion for
    :math:`\nu < 1`) is used here. :math:`\mu` is a centring parameter, close to the
    mean, not the mean (eq. 3.8a: :math:`E(y) \approx \mu + 1/(2\nu) - 1/2`); ``mean`` and
    ``var`` give the exact moments of the fitted distribution.

    **Estimator and variance**

    :math:`(\hat\beta, \hat\gamma)` maximise
    :math:`\ell = \sum_i [\nu_i(y_i \log\mu_i - \log y_i!) - \log Z(\mu_i, \nu_i)]`. With
    :math:`T_i = y_i \log\mu_i - \log y_i!` and expectations under the fitted distribution of
    unit :math:`i`, the score is

    .. math::

       \frac{\partial\ell_i}{\partial\log\mu_i} = \nu_i(y_i - E[Y_i]),\quad \frac{\partial\ell_i}{\partial\log\nu_i} = \nu_i(T_i - E[T(Y_i)]).

    The covariance is the inverse of a central-difference Hessian of this score (steps
    :math:`10^{-5}\max(1, |\vartheta_j|)`, symmetrised); Wald intervals, estimate
    :math:`\pm z_{1-\alpha/2}` SE. AIC :math:`= -2\ell + 2q`.

    **Algorithm**

    :math:`\log Z` is summed in the log domain over :math:`m = 0, \dots, K-1` for every
    unit, :math:`K = 64 \cdot 2^j` the smallest such that every unit has :math:`K - 1 > \mu_i`
    and its last term below :math:`e^{-40}` of its largest; the terms then decrease
    with ratios below :math:`r = (\mu_i/K)^{\nu_i}`, so the omitted tail is below
    :math:`e^{-40}/(1 - r)` of the largest term. More than 131072 terms is refused. The
    quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian with a
    backtracking line search; R and the command line run the same compiled fit, so they
    agree to rounding), until the largest score element is below
    :math:`10^{-8}(1 + |\ell|)` or ``maxit`` steps, from
    :math:`\beta = (\log\bar y - \overline{\log E}, 0, \dots)`, :math:`\gamma = 0` (the Poisson).
    ``conv`` is ``FALSE`` when the steps ran out; ``iter`` counts the steps.

    **Assumptions**

    Independent counts given the covariates. A very small :math:`\nu` with a large
    :math:`\mu` needs many terms of :math:`Z`: such fits are refused rather than
    truncated. Lord et al. (2021) note the model's use for under-dispersed crash data
    (their exercise 3.3, data not printed).

    Errors: ``y`` not whole numbers from 0 or all 0; ``x``, ``z`` not finite numeric
    columns, one row per count, or a column of either that is constant or a combination
    of the others; ``expo`` not positive; ``level`` outside (0, 1); a normalising sum
    needing more than 131072 terms; an information matrix that is not positive definite
    at the fit.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 3.6.1, eq. 3.7-3.9,
    pp. 72-73.

    Shmueli, G., Minka, T. P., Kadane, J. B., Borle, S. and Boatwright, P. (2005). A
    useful distribution for fitting discrete data: revival of the
    Conway-Maxwell-Poisson distribution. *Journal of the Royal Statistical Society C*,
    54(1), 127-142. doi:10.1111/j.1467-9876.2005.00474.x.

    Guikema, S. D. and Coffelt, J. P. (2008). A flexible count data regression model
    for risk analysis. *Risk Analysis*, 28(1), 213-223.
    doi:10.1111/j.1539-6924.2008.01014.x.

    Lord, D., Guikema, S. D. and Geedipally, S. R. (2008). Application of the
    Conway-Maxwell-Poisson generalized linear model for analyzing motor vehicle
    crashes. *Accident Analysis and Prevention*, 40(3), 1123-1134.
    doi:10.1016/j.aap.2007.12.003.

    .. rdoc end

    """
    return jcall("cmpreg", y=y, x=x, z=z, expo=expo, level=level, maxit=maxit)


def nbmix(y: Any, x: Any = None, k: Any = 2, expo: Any = None, nstart: Any = 10, seed: Any = 1,
          level: Any = 0.95, maxit: Any = 1000) -> Any:
    r"""Finite mixture of negative binomial (NB2) regressions (FMNB-K).


    .. rdoc begin

    Parameters
    ----------
    y
        The counts: whole numbers from 0, not all 0.
    x
        ``NULL`` (intercepts only) or the covariates: a numeric vector, matrix or data
        frame, one row per count; an intercept is added.
    k
        The number of components :math:`K`: a whole number from 2. Default 2.
    expo
        ``NULL`` or positive exposures (offset :math:`\log E_i`).
    nstart
        The number of starts: a whole number from 1 (the quantile start alone) to 1000.
        Default 10.
    seed
        The seed of the random starts: a whole number from 0 to :math:`2^{31} - 1`; the
        caller's random-number state is left as it was. Default 1.
    level
        The level of the intervals. Default ``0.95``.
    maxit
        The most BFGS steps: a whole number from 1. Default ``500``.

    Returns
    -------
    A list of class ``nbmix``: ``coef`` (``comp``, ``term``, ``est``, ``se``, ``z``,
    ``p``, ``lo``, ``hi``), ``w`` (``comp``, ``est``, ``se``, ``lo``, ``hi``),
    ``theta`` (``comp``, ``est``, ``se``, ``lo``, ``hi``), ``post`` (an n by K matrix
    of :math:`\tau_{ik}`), ``mean`` and ``var`` (eq. 3.11-3.12 per unit), ``cov`` (of
    :math:`\vartheta`), ``loglik``, ``aic``, ``bic``, ``npar``, ``n``, ``k``, ``conv``,
    ``iter``, ``level``; ``starts``, the maximised log-likelihood of each start (``NA``
    for a start where the likelihood is not finite).

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and model**

    Units :math:`i`, counts :math:`y_i`, covariates :math:`x_i` (intercept added),
    exposure :math:`E_i`; components :math:`k = 1, \dots, K` with
    :math:`\mu_{ki} = E_i\exp(x_i^\top\beta_k)`, inverse dispersion :math:`\theta_k`
    (:math:`\alpha_k = 1/\theta_k`) and weights :math:`w_k > 0`, :math:`\sum_k w_k = 1`. Lord
    et al. (2021, eq. 3.10-3.12):

    .. math::

       P(y_i) = \sum_{k=1}^K w_k\,\frac{\Gamma(y_i + \theta_k)}{ \Gamma(y_i + 1)\Gamma(\theta_k)}\Big(\frac{\mu_{ki}}{\mu_{ki} + \theta_k}\Big)^{y_i}\Big(\frac{\theta_k}{\mu_{ki} + \theta_k}\Big)^{\theta_k},

    .. math::

       E(y_i) = \sum_k w_k\mu_{ki},\quad \mathrm{Var}(y_i) = E(y_i) + \sum_k w_k\mu_{ki}^2(1 + 1/\theta_k) - E(y_i)^2.

    The weights are :math:`w_k = e^{a_k}/\sum_l e^{a_l}`, :math:`a_1 = 0`. Components are
    returned in increasing order of their intercepts (labels are otherwise arbitrary).

    **Estimator and variance**

    :math:`\vartheta = (\beta_1, \dots, \beta_K, \log\theta_1, \dots, \log\theta_K, a_2, \dots, a_K)`
    maximises :math:`\ell = \sum_i \log P(y_i)`. With posterior probabilities
    :math:`\tau_{ik} = w_k f_k(y_i)/P(y_i)`, the score is
    :math:`\sum_i\tau_{ik}x_i\theta_k(y_i - \mu_{ki})/(\theta_k + \mu_{ki})` for
    :math:`\beta_k`, :math:`\sum_i \tau_{ik}\,\partial\log f_k/\partial\log\theta_k` for
    :math:`\log\theta_k` (the NB2 derivative given in ``zicnt()``) and
    :math:`\sum_i(\tau_{ik} - w_k)` for :math:`a_k`. Covariance: the inverse of a
    central-difference Hessian of the score (steps
    :math:`10^{-5}\max(1, |\vartheta_j|)`); standard errors of :math:`w_k` by the delta
    method through the softmax, of :math:`\theta_k` as
    :math:`\theta_k\, \mathrm{se}(\log\theta_k)`; Wald intervals, for :math:`\theta_k`
    on the log scale and for :math:`w_k` on the logit scale
    (:math:`\mathrm{se} = \mathrm{se}(w_k)/(w_k(1 - w_k))`), transformed back. AIC
    :math:`= -2\ell + 2q`, BIC :math:`= -2\ell + q\log n`.

    **Algorithm**

    The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian with a
    backtracking line search; R and the command line run the same compiled fit, so they
    agree to rounding), until the largest score element is below
    :math:`10^{-8}(1 + |\ell|)` or ``maxit`` steps, from ``nstart`` starts, the best
    log-likelihood kept. Start 1: units ranked by :math:`y_i/E_i` (ties in input order)
    and cut into :math:`K` groups of equal size; :math:`\beta_k`'s intercept the log of
    group :math:`k`'s rate :math:`\sum y/\sum E` (floored at 0.1), slopes 0,
    :math:`\theta_k = 1`, equal weights. Starts 2 to ``nstart``: the same intercepts plus
    standard normal draws and weight logits :math:`a_k` of half a standard normal draw,
    the numbers R draws after ``set.seed(seed)`` (drawn by the core's copy of R's
    generator; the random-number state of the R session is not touched). The mixture
    likelihood has local maxima: ``starts`` shows the log-likelihood each start
    reached, and the print method how many came within 0.01 of the best; few such
    starts mean an unstable fit (raise ``nstart``, reconsider :math:`K`). The component
    labels are resolved by ordering the components by intercept. Lord et al. (2021)
    give the model, not an estimation algorithm (Park and Lord 2009 fit it by Gibbs
    sampling); EM would reach the same maxima. ``conv`` is ``FALSE`` when the steps of
    the best start ran out; :math:`\theta_k < 10^{-100}` is outside the domain; large
    :math:`\theta_k` are computed as in ``zicnt()``.

    **Assumptions**

    Independent units; a fixed, known :math:`K` (choose it by BIC); each component
    identified (enough units in each). Components whose weight runs to 0 give huge
    standard errors or a refused information matrix; a fit where
    :math:`\mu_{ki} / \theta_k < 10^{-4}` for every unit (the Poisson boundary, no
    overdispersion left in that component) is refused. Lord et al. (2021) note that a
    zero-inflated model is the special case with a component of mean 0.

    Errors: ``y`` not whole numbers from 0 or all 0; ``x`` not finite numeric columns,
    one row per count; ``k`` not a whole number from 2 to n / 5; ``expo`` not positive;
    ``level`` outside (0, 1); an information matrix that is not positive definite at
    the fit.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 3.7.1, eq.
    3.10-3.12, pp. 75-76.

    Park, B.-J. and Lord, D. (2009). Application of finite mixture models for vehicle
    crash data analysis. *Accident Analysis and Prevention*, 41(4), 683-691.
    doi:10.1016/j.aap.2009.03.007.

    .. rdoc end

    """
    return jcall("nbmix", y=y, x=x, k=k, expo=expo, nstart=nstart, seed=seed, level=level, maxit=maxit)


def nstlgt(y: Any, x: Any = None, nest: Any = None, ref: Any = None, common: Any = False, level: Any = 0.95,
           maxit: Any = 1000) -> Any:
    r"""Nested logit (full-information maximum likelihood) for an unordered outcome.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: a factor, or text or numbers taken as categories (sorted), no
        missing values, 3 categories or more.
    x
        ``NULL`` (intercepts only) or the unit covariates: a numeric vector, matrix or
        data frame, one row per unit; an intercept is added.
    nest
        The nests: a list of category labels (names are the nest names), e.g.
        ``list(noinj = c("PDO", "C"), inj = c("B", "A", "K"))``.
    ref
        The reference category: a label or a position; the first level by default.
    common
        ``TRUE`` for one :math:`\lambda` shared by all nests of two or more categories.
    level
        The level of the intervals. Default ``0.95``.
    maxit
        The most BFGS steps of each fit: a whole number from 1. Default 1000.

    Returns
    -------
    A list of class ``nstlgt``: ``coef`` (``cat``, ``term``, ``est``, ``se``, ``z``,
    ``p``, ``lo``, ``hi``), ``lambda`` (``nest``, ``est``, ``se``, ``lo``, ``hi``,
    ``t``, ``p``, ``rum``), ``lr``, ``df``, ``plr``, ``llmnl``, ``loglik``, ``aic``,
    ``npar``, ``prob`` (an n by J matrix of :math:`P_{ij}`, columns the categories),
    ``nests`` (the nest of each category), ``cov``, ``n``, ``conv``, ``iter``,
    ``level``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and model**

    Units :math:`i = 1, \dots, n`, outcome :math:`y_i` among categories :math:`1, \dots, J`
    (the levels of ``y``; the reference ``ref`` has :math:`\beta_{ref} = 0`), covariates
    :math:`x_i` with an intercept, :math:`V_{ij} = x_i^\top\beta_j`, nests
    :math:`B_1, \dots, B_M` partitioning the categories (``nest``; a category named in no
    nest is a nest of its own, with :math:`\lambda = 1`, where :math:`\lambda` is not
    identified), nest parameters :math:`\lambda_m > 0`. With
    :math:`S_{im} = \sum_{l \in B_m} e^{V_{il}/\lambda_m}` and the inclusive value (logsum)
    :math:`I_{im} = \log S_{im}`,

    .. math::

       P_{ij} = P_i(B_m)\,P_i(j \mid B_m),\quad P_i(j \mid B_m) = \frac{e^{V_{ij}/\lambda_m}}{S_{im}},\quad P_i(B_m) = \frac{e^{\lambda_m I_{im}}}{\sum_{h=1}^M e^{\lambda_h I_{ih}}},\ j \in B_m.

    This is Lord et al. (2021, eq. 4.8a-4.8c) with the lower-level coefficients written
    as :math:`\beta_{j \mid m} = \beta_j/\lambda_m` and the nest terms absorbed in the
    :math:`\beta_j` (the same model and likelihood; it is the form
    ``mlogit::mlogit(nests =)`` fits, which Lord et al. use in their exercise 4.2). All
    :math:`\lambda_m = 1` is the multinomial logit; :math:`\lambda_m < 1` means correlated
    unobserved factors within nest :math:`m`. Consistency with utility maximisation
    needs :math:`0 < \lambda_m \le 1` (Lord et al. 2021, section 4.4.2, after McFadden
    1981): the estimate is not constrained, and ``lambda$rum`` is ``FALSE`` for an
    estimate above 1. With ``common = TRUE`` one :math:`\lambda` is shared by every nest
    of two or more categories.

    **Estimator and variance**

    :math:`\vartheta = (\beta_j\ (j \ne ref), \log\lambda_m)` maximises
    :math:`\ell = \sum_i\log P_{iy_i}` (full information; the sequential estimator
    understates the standard errors, Lord et al. 2021). For :math:`y_i = k \in B_m` and
    :math:`j \in B_l`, with :math:`\bar V_{ih} = \sum_{l \in B_h} P_i(l \mid B_h)V_{il}`,

    .. math::

       \frac{\partial\log P_{ik}}{\partial V_{ij}} = \frac{1(j = k)}{\lambda_m} + 1(l = m)\frac{\lambda_m - 1}{\lambda_m}P_i(j \mid B_m) - P_{ij},

    .. math::

       \frac{\partial\log P_{ik}}{\partial\lambda_h} = 1(h = m)\Big[I_{im} - \frac{V_{ik} + (\lambda_m - 1)\bar V_{im}}{ \lambda_m^2}\Big] - P_i(B_h)\Big(I_{ih} - \frac{\bar V_{ih}}{ \lambda_h}\Big)

    (derived from the formulas above), and
    :math:`\partial/\partial\log \lambda = \lambda\,\partial/\partial\lambda`. The
    covariance is the inverse of a central-difference Hessian of this score (steps
    :math:`10^{-5}\max(1, |\vartheta_j|)`);
    :math:`\mathrm{se}(\hat\lambda) = \hat\lambda\,\mathrm{se}(\log\hat\lambda)`; Wald
    intervals (for :math:`\lambda` on the log scale). ``lambda$t``
    :math:`= (\hat\lambda - 1)/\mathrm{se}(\hat\lambda)` and ``lambda$p``
    :math:`= \Phi(t)`, the one-sided test of :math:`\lambda = 1` against :math:`\lambda < 1`
    (Lord et al. 2021, section 4.4.2). ``lr`` :math:`= 2(\ell_{NL} - \ell_{MNL})` with the
    multinomial logit fitted by the same code (every :math:`\lambda = 1`), referred to
    :math:`\chi^2` on ``df`` = the number of :math:`\lambda`\ s.

    **Algorithm**

    The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian with a
    backtracking line search; R and the command line run the same compiled fit, so they
    agree to rounding), until the largest score element is below
    :math:`10^{-8}(1 + |\ell|)` or ``maxit`` steps: the multinomial logit from
    :math:`\beta = 0`, then the nested model from its estimate and :math:`\lambda = 1`.
    Inclusive values and :math:`\log\sum_h e^{\lambda_h I_{ih}}` as log-sum-exp. ``conv``
    is ``FALSE`` when the steps ran out; ``iter`` counts the steps of the second fit
    (of the first when there is no free :math:`\lambda`).

    **Assumptions**

    Independent units; the nesting structure fixed in advance (it is not searched); the
    independence of irrelevant alternatives still holds within each nest. A nest of all
    categories does not identify its :math:`\lambda` and is refused; with only
    one-category nests the fit is the multinomial logit (``lr`` is then ``NA``). A
    :math:`\lambda` running to 0 or a category with no units makes the information
    singular: refused.

    Errors: ``y`` with missing values, fewer than 3 categories or a category with no
    units; ``nest`` not a list of category labels, each named at most once; ``ref`` not
    a category; ``x`` not finite numeric columns, one row per unit; ``level`` outside
    (0, 1); an information matrix that is not positive definite at the fit.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 4.4.2, eq.
    4.8a-4.8c, pp. 111-114.

    McFadden, D. (1981). Econometric models of probabilistic choice. In Manski, C. and
    McFadden, D. (eds.), *Structural Analysis of Discrete Data with Econometric
    Applications*. MIT Press, Cambridge, MA, pp. 198-272.

    Train, K. E. (2003). *Discrete Choice Methods with Simulation*. Cambridge
    University Press, Cambridge. ISBN 0-521-81696-3. Section 4.2 (nested logit), pp.
    81-90.

    .. rdoc end

    """
    return jcall("nstlgt", y=y, x=x, nest=nest, ref=ref, common=common, level=level, maxit=maxit)


def mxlgt(y: Any, x: Any, rand: Any, dist: Any = "n", ref: Any = None, ndraw: Any = 100, level: Any = 0.95,
          maxit: Any = 1000) -> Any:
    r"""Mixed (random-parameters) logit by maximum simulated likelihood with Halton draws.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: a factor, or text or numbers taken as categories (sorted), no
        missing values, 3 categories or more.
    x
        The unit covariates: a numeric vector, matrix or data frame, one row per unit;
        an intercept is added.
    rand
        The terms with random coefficients (in every category but the reference): names
        of columns of ``x`` (``"x1"``, ... when unnamed) or ``"(Intercept)"``.
    dist
        The distribution of each ``rand`` term: ``"n"`` (normal) or ``"ln"``
        (lognormal), recycled. Default ``"n"``.
    ref
        The reference category: a label or a position; ``NULL`` (the default) for the
        first level.
    ndraw
        The Halton draws per unit :math:`R`: a whole number from 10 to 10000. Default
        100.
    level
        The level of the intervals. Default ``0.95``.
    maxit
        The most BFGS steps of each fit: a whole number from 1. Default 1000.

    Returns
    -------
    A list of class ``mxlgt``: ``coef`` (``cat``, ``term``, ``type`` ``"fixed"``,
    ``"mean"`` or ``"sd"``, ``dist``, ``est``, ``se``, ``z``, ``p``, ``lo``, ``hi``;
    for lognormal terms ``mean`` and ``sd`` are :math:`\mu, \sigma` of
    :math:`\log\beta`), ``dstat`` (``cat``, ``term``, ``dist``, ``mean``, ``sd``,
    ``pos``), ``loglik`` (simulated), ``llmnl``, ``aic``, ``npar``, ``prob`` (an n by J
    matrix of simulated :math:`\check P_{ij}`), ``cov``, ``ndraw``, ``n``, ``conv``,
    ``iter``, ``level``.

    .. rdoc end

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

    .. rdoc begin

    From the R help page:

    **Notation and model**

    Units :math:`i = 1, \dots, n`, outcome :math:`y_i` among categories :math:`1, \dots, J`
    (the levels of ``y``; ``ref`` has all coefficients 0), covariates :math:`x_i`
    (intercept first). For category :math:`j \ne ref` and term :math:`c`: a fixed
    coefficient :math:`\beta_{jc}`, or, for a term in ``rand``, a random one,
    independent across units, terms and categories: normal
    :math:`\beta_{ijc} = \mu_{jc} + \sigma_{jc}z_{ijc}` or lognormal
    :math:`\beta_{ijc} = \exp(\mu_{jc} + \sigma_{jc}z_{ijc})` (positive; give the covariate
    the sign the effect should have), with :math:`z \sim N(0, 1)`. Lord et al. (2021, eq.
    4.9):

    .. math::

       P_{ij} = \int \frac{e^{x_i^\top\beta_j}}{\sum_{l=1}^J e^{x_i^\top\beta_l}} f(\beta \mid \phi)\,d\beta,

    simulated as :math:`\check P_{ij} = R^{-1}\sum_{r=1}^R L_{ijr}`, :math:`L_{ijr}` the
    logit probability at the draw :math:`\beta^{(r)}_i`.

    **Estimator and variance**

    :math:`\vartheta` (the fixed coefficients and the :math:`\mu_{jc}`, category by
    category, then the :math:`\sigma_{jc}`) maximises the simulated log-likelihood
    :math:`\check\ell = \sum_i\log\check P_{iy_i}` (McFadden and Train 2000). Its score is
    exact for :math:`\check\ell`:

    .. math::

       \frac{\partial\check\ell}{\partial\vartheta} = \sum_i \frac{1}{R\check P_{iy_i}}\sum_r L_{iy_ir}\sum_{j}(1(j = y_i) - L_{ijr})\frac{\partial V_{ijr}}{\partial\vartheta},

    :math:`V_{ijr} = x_i^\top\beta^{(r)}_{ij}`, with
    :math:`\partial V/\partial \mu_{jc} = x_{ic}`,
    :math:`\partial V/\partial\sigma_{jc} = x_{ic}z` (normal) and both multiplied by
    :math:`\beta_{ijc}` (lognormal). The covariance is the inverse of a
    central-difference Hessian of this score (steps
    :math:`10^{-5}\max(1, |\vartheta_j|)`), conditional on the draws (the simulation
    noise is not included); Wald intervals. :math:`\sigma` and :math:`-\sigma` give the
    same model (not quite the same simulated likelihood, the draws not being
    symmetric): ``sd`` rows report :math:`\hat\sigma` as estimated, ``dstat`` uses
    :math:`|\hat\sigma|`. ``dstat`` gives the mean and standard deviation of each
    random coefficient: :math:`\mu, |\sigma|` (normal) and :math:`e^{\mu + \sigma^2/2}`,
    :math:`e^{\mu + \sigma^2/2}\sqrt{e^{\sigma^2} - 1}` (lognormal), and the share of units
    with a positive coefficient (normal: :math:`\Phi(\mu/|\sigma|)`).

    **Algorithm**

    Halton draws (Bhat 2001): dimension :math:`d` (the random coefficients in the order
    of :math:`\vartheta`) uses the radical-inverse sequence in the :math:`d`-th prime
    base, its first 10 elements discarded, unit :math:`i` taking the elements
    :math:`(i - 1)R + 1, \dots, iR` of what remains; :math:`z = \Phi^{-1}(u)`. The draws are
    fixed for the whole fit. The quasi-Newton minimiser of the C++ core (BFGS on the
    inverse Hessian with a backtracking line search; R and the command line run the
    same compiled fit, so they agree to rounding), until the largest score element is
    below :math:`10^{-8}(1 + |\ell|)` or ``maxit`` steps: the multinomial logit first
    (``llmnl``), then the mixed model from its estimate with every :math:`\sigma = 0.1`
    (at :math:`\sigma = 0` the score in :math:`\sigma` vanishes by symmetry). Cost
    :math:`O(nRJp)` per evaluation. ``conv`` is ``FALSE`` when the steps of the mixed
    fit ran out; ``iter`` counts them.

    **Assumptions**

    Independent units; the distributions and which coefficients are random chosen in
    advance; random coefficients independent of each other and of the covariates. The
    estimator is consistent as :math:`R` grows faster than :math:`\sqrt n`; with few
    draws it is biased: compare fits with larger ``ndraw``. A :math:`\sigma` near 0
    makes the likelihood flat in its sign and the information near singular (refused
    when not positive definite); a likelihood-ratio test of :math:`\sigma = 0` lies on
    the boundary and is not computed.

    Errors: ``y`` with missing values or fewer than 3 categories; ``rand`` not names of
    columns of ``x`` (or ``"(Intercept)"``); ``dist`` not ``"n"`` or ``"ln"`` for each;
    ``ref`` not a category; ``x`` not finite numeric columns; ``ndraw`` not a whole
    number from 10 to 10000; ``level`` outside (0, 1); an information matrix that is
    not positive definite at the fit.

    **References**

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9. Section 4.4.3, eq. 4.9, pp.
    116-117.

    McFadden, D. and Train, K. (2000). Mixed MNL models for discrete response. *Journal
    of Applied Econometrics*, 15(5), 447-470.
    doi:10.1002/1099-1255(200009/10)15:5<447::AID-JAE570>3.0.CO;2-1.

    Bhat, C. R. (2001). Quasi-random maximum simulated likelihood estimation of the
    mixed multinomial logit model. *Transportation Research Part B*, 35(7), 677-693.
    doi:10.1016/S0191-2615(00)00014-X.

    Milton, J. C., Shankar, V. N. and Mannering, F. L. (2008). Highway accident
    severities and the mixed logit model: an exploratory empirical analysis. *Accident
    Analysis and Prevention*, 40(1), 260-266. doi:10.1016/j.aap.2007.06.006.

    Train, K. E. (2003). *Discrete Choice Methods with Simulation*. Cambridge
    University Press, Cambridge. ISBN 0-521-81696-3. Chapter 6 (mixed logit), pp.
    138-154; sections 9.3.3-9.3.5 (Halton draws), pp. 224-238.

    .. rdoc end

    """
    return jcall("mxlgt", y=y, x=x, rand=rand, dist=dist, ref=ref, ndraw=ndraw, level=level, maxit=maxit)
