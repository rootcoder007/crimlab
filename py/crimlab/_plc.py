# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Places and periods through clab_jrun() (cli/jplc.inc): the
veil-of-darkness preparation, segmented regression of an interrupted
series, seasonal decomposition, the location quotient and points snapped
to lines; the functions of R of the same names, as in ``_j``.

What R takes that JSON cannot carry: an Olson time-zone name for ``tz`` in
``vodprp`` (give offsets in hours), a ``ts`` object in ``sndcmp`` (give
``per`` and ``start``), and a data frame of counts in ``locqt`` (give a list
of rows). Dates are text ``"YYYY-MM-DD"`` or day counts from 1970-01-01."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def vodprp(date: Any, time: Any, grp: Any, lat: Any, lon: Any, tz: Any = 0, ref: Any = None,
           win: Any = "evening", zen: Any = 96, drop: Any = True, k: Any = 5, dow: Any = False,
           by: Any = None, x: Any = None, clus: Any = None, level: Any = 0.95) -> Any:
    r"""Veil of darkness from stop records.

    The arguments and the result are those of R's ``vodprp()``: see its help
    page, which carries the same content at length.


    .. rdoc begin

    Parameters
    ----------
    date
        The date of each stop: a ``Date``, or text that ``as.Date()`` reads
        (``"2018-06-21"``).
    time
        The local clock time of each stop: hours from 0 to below 24, or text as
        ``"HH:MM"`` or ``"HH:MM:SS"``.
    grp
        The group of each driver: labels.
    lat
        The latitude (north positive, -90 to 90) and longitude (east positive, -180 to
        180) in degrees: one place, or one per stop.
    lon
        The latitude (north positive, -90 to 90) and longitude (east positive, -180 to
        180) in degrees: one place, or one per stop.
    tz
        The time zone of the clock times: the offset from UTC in hours (-6 for Central
        Standard Time, -5 during daylight saving), one or one per stop; or, in R, one
        Olson name such as ``"America/Chicago"``, from which the offset of each stop is
        taken with its daylight saving (the command line and Python take offsets only).
        Default 0.
    ref
        ``NULL`` (the first group in sorted order) or the label of the reference group.
    win
        ``"evening"`` (the default) or ``"morning"``.
    zen
        The zenith distance of the sun that ends twilight, in degrees: above 90.833 and
        at most 108; 96 is civil twilight (default 96).
    drop
        ``TRUE`` (the default) leaves out the stops in twilight; ``FALSE`` counts them
        as daylight.
    k
        The knots of the spline in clock time: 3 to 7 (default 5).
    dow
        ``TRUE`` adds the day of the week to the regression (default ``FALSE``).
    by
        ``NULL`` (default; no strata), or a stratum of each stop (a precinct): labels.
    x
        ``NULL`` (default; none), or further covariates: a numeric vector, matrix or
        data frame with a row per stop and no missing value.
    clus
        ``NULL`` (the model's standard errors), or the cluster of each stop for
        cluster-robust ones: labels.
    level
        The confidence level of the intervals. Default ``0.95``.

    Returns
    -------
    A list of class ``vodprp``: ``win``, a named vector (``lo`` and ``hi``, the window
    in clock hours; ``n`` the stops; ``kept`` those classed; ``light``, ``dark``;
    ``twil``, in twilight; ``outside`` the window; ``miss``; ``nodusk``, the stops on a
    date without the twilight event; ``midn``); ``tab``, a data frame of ``day`` and
    ``night`` counts with the groups as row names, the input ``vodtst()`` takes;
    ``or``, a data frame with a row per group (``group``, ``ref``, ``raw``, ``rlo``,
    ``rhi``, ``adj``, ``lo``, ``hi``, ``b``, ``se``, ``p`` and ``n``, the stops in the
    fit); ``stops``, a data frame with a row per stop (``rise``, ``set``, ``dawn``,
    ``dusk`` in local clock hours and ``light``: ``"day"``, ``"night"``,
    ``"twilight"``, ``"outside"`` or ``NA``); ``knots``; ``level``. Without a stop in
    daylight or darkness in the window ``tab``, ``or`` and ``knots`` are ``NULL``: the
    solar times of ``stops`` are still given.

    .. rdoc end

    Notes
    -----
    Solar times. For a date with Julian day :math:`J` at 0 h UTC and an
    instant :math:`m` minutes later, :math:`T = (J + m/1440 - 2451545) /
    36525`; the declination :math:`\delta` and the equation of time
    :math:`E` (minutes) are those of the NOAA calculator after Meeus (1998,
    ch. 25 and 28). At latitude :math:`\varphi` and longitude :math:`\ell`
    (east positive) the sun is at zenith distance :math:`z` at hour angle
    :math:`H = \arccos(\cos z / (\cos\varphi \cos\delta) - \tan\varphi
    \tan\delta)`; the events are at :math:`m = 720 - 4(\ell \pm H) - E`
    minutes UTC (+ in the morning), iterated three times from solar noon;
    :math:`z = 90.833` for sunrise and sunset, :math:`z` = ``zen`` (96: civil
    twilight) for dawn and dusk; local clock time :math:`m/60 +` ``tz``. No
    event (polar day or night): ``None``.

    Window (evening). With :math:`d_i` the dusk, :math:`s_i` the sunset and
    :math:`c_i` the clock time of stop :math:`i`, the window is
    :math:`[\min_i d_i, \max_i d_i]` (Grogger and Ridgeway 2006); a stop in it
    is dark when :math:`c_i \ge d_i`, light when :math:`c_i \le s_i`,
    twilight between (left out with ``drop=True``). Morning: the dawns,
    dark at or before dawn, light from sunrise.

    Test. :math:`D_g, N_g` the light and dark stops of group :math:`g`,
    :math:`r` the reference: ``raw`` :math:`= (D_g/D_r)/(N_g/N_r)` (the
    ratio of ``vodtst``) with Woolf's interval :math:`\mathrm{raw}\,
    \exp(\pm z \sqrt{1/D_g + 1/D_r + 1/N_g + 1/N_r})`. Adjusted: the
    logistic regression on the stops of :math:`g` and :math:`r`,
    :math:`\operatorname{logit} P(G = g) = \alpha + \beta\,\mathrm{dark} +
    \sum_j \theta_j B_j(c) + x'\gamma`, :math:`B` the restricted cubic
    (natural) spline with ``k`` knots at fixed quantiles of the clock times
    (Harrell 2015), :math:`x` the day of the week, the strata ``by`` and
    ``x``. ``b`` :math:`= \hat\beta` by IRLS (tolerance 1e-10 on the
    deviance, 50 iterations; separation gives ``None`` and a warning);
    ``adj`` :math:`= e^{-\hat\beta}`; variance :math:`(X'WX)^{-1}` or, with
    ``clus``, :math:`\frac{Q}{Q-1}(X'WX)^{-1}(\sum_q u_q u_q')(X'WX)^{-1}`;
    Wald interval and two-sided p-value on the normal (asymptotic).

    Assumptions. At a given clock time the mix of drivers at risk is the
    same in light and dark, and darkness changes only whether the group is
    seen. The ratio is a screen, not a finding about any stop or officer.


    .. rdoc begin

    From the R help page:

    **Notation.** Stops :math:`i` with date, clock time, group :math:`g` and place
    (latitude, longitude); :math:`D_g`, :math:`N_g` the stops of group :math:`g` in
    daylight and darkness within the window; the other symbols as above.

    **Solar times**

    For a date with Julian day :math:`J` at 0 h UTC and an instant :math:`m` minutes
    after it, :math:`T = (J + m / 1440 - 2451545) / 36525` Julian centuries from J2000.0, the
    position of the sun is that of the NOAA solar calculator, after Meeus (1998,
    chapters 25 and 28), angles in degrees:

    .. math::

       \begin{aligned} L_0 &= 280.46646 + T (36000.76983 + 0.0003032 T) \pmod{360},\\ M &= 357.52911 + T (35999.05029 - 0.0001537 T),\\ e &= 0.016708634 - T (0.000042037 + 0.0000001267 T),\\ C &= (1.914602 - T (0.004817 + 0.000014 T)) \sin M + (0.019993 - 0.000101 T) \sin 2M + 0.000289 \sin 3M,\\ \Omega &= 125.04 - 1934.136 T,\\ \lambda &= L_0 + C - 0.00569 - 0.00478 \sin \Omega,\\ \varepsilon &= 23 + \{26 + (21.448 - T (46.815 + T (0.00059 - 0.001813 T))) / 60\} / 60 + 0.00256 \cos \Omega,\\ \delta &= \arcsin(\sin \varepsilon \sin \lambda), \qquad y = \tan^2(\varepsilon / 2),\\ E &= 4\, \frac{180}{\pi} \{y \sin 2L_0 - 2 e \sin M + 4 e y \sin M \cos 2L_0 - \tfrac12 y^2 \sin 4L_0 - \tfrac54 e^2 \sin 2M\}, \end{aligned}

    :math:`\delta` the declination and :math:`E` the equation of time in minutes. At
    latitude :math:`\varphi` and longitude :math:`\ell` (east positive) the sun is at
    zenith distance :math:`z` at the hour angle

    .. math::

       H = \arccos\Big(\frac{\cos z}{\cos\varphi \cos\delta} - \tan\varphi \tan\delta\Big),

    and the morning and evening events are at :math:`m = 720 - 4 (\ell \pm H) - E` minutes UTC
    (:math:`+` in the morning). Sunrise and sunset use :math:`z = 90.833` degrees (the
    upper limb on the horizon with 34 minutes of arc of refraction), the start and end
    of twilight :math:`z` = ``zen`` (96 for civil twilight, the sun 6 degrees below the
    horizon). Each event is computed three times, from :math:`T` at solar noon and then
    at the event found, and the local clock time is :math:`m / 60 +` ``tz``. The times are
    within a minute of published tables for latitudes up to about 72 degrees and dates
    from 1800 to 2100 (the accuracy NOAA states for these equations); observed times
    vary with the atmosphere by more than that. When the argument of the arc cosine is
    below :math:`-1` the sun stays above that altitude all day, and above 1 below it:
    the event does not exist and is ``NA``.

    **Window and classification**

    For ``win = "evening"``, with :math:`d_i` the end of twilight (dusk) and :math:`s_i`
    the sunset on the date and at the place of stop :math:`i`, in local clock hours,
    and :math:`c_i` the clock time of the stop, the window is
    :math:`[\min_i d_i, \max_i d_i]` over the stops with a date (Grogger and Ridgeway
    2006, section 4: the inter-twilight period), cut at 24. A stop in the window is
    dark when :math:`c_i \ge d_i`, in daylight when :math:`c_i \le s_i`, and in twilight
    between the two: left out with ``drop = TRUE``, counted as daylight otherwise. For
    ``"morning"`` the window is that of the dawns, and a stop is dark when :math:`c_i`
    is at or before dawn and in daylight at or after sunrise. On a date when the sun
    does not go as low as ``zen`` (high latitudes in summer) there is no dusk: the date
    sets no bound of the window and none of its stops is dark, those after sunset being
    twilight; when the sun stays below ``zen`` every stop of the date is dark, and when
    it does not set every stop is in daylight. The clock times of a shift to or from
    daylight saving time widen the window by an hour, which is the variation Ridgeway
    (2009) studies on its own; that separate comparison of the weeks around the shift
    is not made here.

    **Test**

    With :math:`D_g` and :math:`N_g` the stops of group :math:`g` in daylight and in
    darkness within the window and :math:`r` the reference group,

    .. math::

       \mathrm{raw}_g = \frac{D_g / D_r}{N_g / N_r}, \qquad se(\log \mathrm{raw}_g) = \sqrt{\frac{1}{D_g} + \frac{1}{D_r} + \frac{1}{N_g} + \frac{1}{N_r}},

    with Woolf's (1955) interval :math:`\mathrm{raw}_g \exp(\pm z\, se)` (``NA`` with an
    empty cell); ``raw`` is the ``ratio`` of ``vodtst(tab)``. The adjusted test is, for
    each group :math:`g` other than :math:`r`, the logistic regression on the stops of
    :math:`g` and :math:`r` in the window,

    .. math::

       \mathrm{logit}\, P(G_i = g \mid G_i \in \{g, r\}) = \alpha + \beta\, \mathrm{dark}_i + \sum_{j=1}^{k-1} \theta_j B_j(c_i) + x_i' \gamma,

    :math:`B_1(c) = c` and :math:`B_2, \dots, B_{k-1}` the restricted cubic spline terms of
    ``splfit()`` (Harrell 2015, section 2.4.5) with ``k`` knots :math:`t_1 < \dots < t_k`
    at the quantiles 0.1, 0.5, 0.9 (:math:`k = 3`), 0.05, 0.35, 0.65, 0.95 (4), 0.05,
    0.275, 0.5, 0.725, 0.95 (5), 0.05, 0.23, 0.41, 0.59, 0.77, 0.95 (6) or 0.025,
    0.1833, 0.3417, 0.5, 0.6583, 0.8167, 0.975 (7) (type 7 of ``stats::quantile()``) of
    the clock times of all stops kept,

    .. math::

       B_{j+1}(c) = \frac{(c - t_j)_+^3 - (c - t_{k-1})_+^3 \frac{t_k - t_j}{t_k - t_{k-1}} + (c - t_k)_+^3 \frac{t_{k-1} - t_j}{t_k - t_{k-1}}}{(t_k - t_1)^2}, \quad j = 1, \dots, k - 2,

    :math:`u_+ = \max(u, 0)`: a basis of the natural cubic splines with these knots (cubic
    between them, linear beyond the outer two), the same space as
    ``splines::ns(c, knots = t[2:(k - 1)], Boundary.knots = t[c(1, k)])``, so that
    :math:`\hat\beta` equals that of ``glm()`` with that term. When the knots are not
    distinct (few distinct clock times) no adjusted ratio is given, with a warning.
    :math:`x_i` holds the optional terms: indicators of the day of the week (``dow``),
    of the strata ``by`` and the columns of ``x``, each less its first level. Under the
    assumption below :math:`\beta` is the log of the factor by which darkness changes
    the odds that a stopped driver is of group :math:`g`; ``b`` and ``se`` report it,
    and ``adj`` :math:`= \exp(-\hat\beta)` is the daylight-over-darkness odds ratio on
    the scale of ``raw`` and of ``vodtst()``, above 1 when the group is stopped more
    when it can be seen, with the interval :math:`\exp(-\hat\beta \pm z\, se)` and the
    two-sided Wald p-value from :math:`z = \hat\beta / se` against the standard normal
    (asymptotic). Pierson et al. (2020) report :math:`\hat\beta` itself.

    The fit is maximum likelihood by iteratively reweighted least squares (a QR
    decomposition at each step) from coefficients of 0, until the deviance changes by
    less than :math:`10^{-10}` relative to itself plus 0.1, at most 50 iterations; a
    fit that does not converge or ends with fitted odds beyond :math:`e^{15}`
    (separation, as when a group is seen only in darkness) gives ``NA`` for the group
    and a warning. The variance is the inverse information :math:`(X'WX)^{-1}`,
    :math:`W = \mathrm{diag}(p_i (1 - p_i))`, or with ``clus`` the cluster-robust

    .. math::

       \frac{Q}{Q - 1} (X'WX)^{-1} \Big(\sum_{q=1}^Q u_q u_q'\Big) (X'WX)^{-1}, \qquad u_q = \sum_{i \in q} x_i (y_i - p_i),

    over the :math:`Q` clusters (dates or officers, say; Liang and Zeger 1986),
    ``sandwich::vcovCL(type = "HC0")``.

    **Assumptions**

    The ratio measures the effect of visibility only if, at a given clock time, the mix
    of drivers at risk of being stopped is the same in daylight as in darkness, and
    darkness changes whether the driver's group can be seen and nothing else that bears
    on stops: the spline in clock time, the day of the week and the strata are there to
    make that more credible, across seasons it remains an assumption, and street
    lighting or groups told apart by their cars weaken the contrast. A ratio above 1 is
    a screen of a pattern of stops, not a finding about any officer or stop.

    **Edge cases**

    A stop with a missing date, time or group is left out and counted in ``miss``;
    ``midn`` is the share of the times given that are exactly 0:00, a frequent
    placeholder. A wrong ``tz`` moves every stop across the boundary, so check the
    window printed against a local table. The groups are in sorted order and the
    reference is the first unless ``ref`` names another. An evening event after local
    midnight is taken at 24:00 (a morning one before midnight at 0:00).

    **References**

    Grogger, J. and Ridgeway, G. (2006). Testing for racial profiling in traffic stops
    from behind a veil of darkness. *Journal of the American Statistical Association*,
    101(475), 878-887. `https://doi.org/10.1198/016214506000000168
    <https://doi.org/10.1198/016214506000000168>`__

    Ridgeway, G. (2009). *Cincinnati Police Department Traffic Stops: Applying RAND's
    Framework to Analyze Racial Disparities*. RAND Corporation, Santa Monica, CA.
    `https://doi.org/10.7249/mg914 <https://doi.org/10.7249/mg914>`__

    Pierson, E., Simoiu, C., Overgoor, J., Corbett-Davies, S., Jenson, D., Shoemaker,
    A., Ramachandran, V., Barghouty, P., Phillips, C., Shroff, R. and Goel, S. (2020).
    A large-scale analysis of racial disparities in police stops across the United
    States. *Nature Human Behaviour*, 4(7), 736-745.
    `https://doi.org/10.1038/s41562-020-0858-1
    <https://doi.org/10.1038/s41562-020-0858-1>`__

    Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed. Willmann-Bell, Richmond, VA.

    Woolf, B. (1955). On estimating the relation between blood group and disease.
    *Annals of Human Genetics*, 19(4), 251-253.
    `https://doi.org/10.1111/j.1469-1809.1955.tb01348.x
    <https://doi.org/10.1111/j.1469-1809.1955.tb01348.x>`__

    Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed. Springer, New
    York. `https://doi.org/10.1007/978-3-319-19425-7
    <https://doi.org/10.1007/978-3-319-19425-7>`__

    Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using generalized
    linear models. *Biometrika*, 73(1), 13-22. `https://doi.org/10.1093/biomet/73.1.13
    <https://doi.org/10.1093/biomet/73.1.13>`__

    .. rdoc end

    Examples
    --------
    >>> r = vodprp(date="2018-06-21", time=12, grp="a", lat=36.1627, lon=-86.7816, tz=-5)
    >>> round(r["stops"]["set"][0], 4)
    20.1279
    """
    return jcall("vodprp", date=date, time=time, grp=grp, lat=lat, lon=lon, tz=tz, ref=ref,
                 win=win, zen=zen, drop=drop, k=k, dow=dow, by=by, x=x, clus=clus, level=level)


def itsreg(y: Any, t: Any = None, at: Any = None, expo: Any = None, seas: Any = None,
           harm: Any = 0, per: Any = None, ctl: Any = None, cexpo: Any = None,
           mthd: Any = "ols", lag: Any = None, k: Any = None, level: Any = 0.95) -> Any:
    r"""Interrupted time series: segmented regression.

    The arguments and the result are those of R's ``itsreg()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    y
        The series, in period order: finite numbers; counts from 0 for ``"poisson"``
        and ``"quasi"``.
    t
        ``NULL`` for the periods 1, 2, ..., or the periods: strictly increasing
        numbers.
    at
        The interruptions: one or more values on the scale of ``t``, each the last
        period before a change (a value between two periods does as well). ``NULL``,
        the default, is refused.
    expo
        ``NULL``, or the exposure of each period for the count models (population,
        days): positive numbers.
    seas
        ``NULL``, or the season of each period (month, quarter): labels.
    harm
        The number of pairs of sine and cosine terms: a whole number from 0; needs
        ``per``. Default ``0``.
    per
        ``NULL``, or the length of the seasonal cycle on the scale of ``t``: one
        positive number.
    ctl
        ``NULL``, or a control series, one value per period.
    cexpo
        ``NULL``, or the exposure of the control series.
    mthd
        ``"ols"`` (the default), ``"pw"``, ``"poisson"`` or ``"quasi"``.
    lag
        ``NULL`` (the automatic lag), or the Newey-West lag of ``"ols"`` and
        ``"poisson"``: a whole number from 0, below the number of periods.
    k
        ``NULL`` (1 and the periods from each interruption to the end), or the horizons
        of ``eff``: numbers from 0, in units of ``t``.
    level
        The confidence level of the intervals. Default ``0.95``.

    Returns
    -------
    A list of class ``itsreg``: ``coef``, a data frame of the coefficients (``term``,
    ``est``, ``se``, ``stat``, ``p``, ``lo``, ``hi``), named ``(const)``, ``trend``,
    ``level`` and ``slope`` (numbered with several interruptions), ``seas:<label>``,
    ``sin<h>``, ``cos<h>``, and with ``ctl`` ``grp`` and ``grp:<term>``; ``eff``, a
    data frame of the effects (``at``, ``k``, ``est``, ``se``, ``lo``, ``hi``, ``p``;
    rate ratios for counts); ``fit``, a data frame with a row per period (``t``, ``y``,
    ``fit``, ``lo``, ``hi``, ``cf``, ``cflo``, ``cfhi``); ``vcov``, the variance matrix
    of the coefficients; ``chk``, a named vector (``dw``, ``lb``, ``df``, ``p``);
    ``acf``, the residual autocorrelations at lags 1 to ``df``; ``lag`` (``NA`` when
    not used); ``rho`` (``NA`` but for ``"pw"``); ``disp``, the dispersion
    :math:`\hat\phi` of the count models, the residual variance otherwise; ``conv``;
    ``n``, ``df`` (the residual degrees of freedom), ``at``, ``mthd`` and ``level``.

    .. rdoc end

    Notes
    -----
    Model. :math:`\eta_i = \beta_0 + \beta_1 t_i + \sum_j \{\delta_j D_{ij} +
    \gamma_j (t_i - a_j) D_{ij}\} + s_i'\theta`, :math:`D_{ij} = 1(t_i >
    a_j)`, :math:`a_j` = ``at``; :math:`s_i` season indicators (``seas``,
    first label left out) and ``harm`` sine/cosine pairs of period ``per``.
    ``"ols"``/``"pw"``: :math:`E y_i = \eta_i`; ``"poisson"``/``"quasi"``:
    :math:`\log E y_i = \log e_i + \eta_i`. Effect at :math:`k` periods
    after :math:`a_j`: :math:`\delta_j + k\gamma_j` (a rate ratio
    :math:`\exp(\cdot)` for counts); counterfactual: :math:`\eta_i` with
    every :math:`D_{ij} = 0`. With ``ctl`` the series are stacked and the
    terms interacted with the series indicator.

    Variance. ``"ols"``: Newey and West (1987),
    :math:`\frac{n}{n-k}(X'X)^{-1}[\sum_i g_i g_i' + \sum_{l=1}^L (1 -
    \frac{l}{L+1}) \sum_{i>l} (g_i g_{i-l}' + g_{i-l} g_i')](X'X)^{-1}`,
    :math:`g_i = x_i \hat u_i`; ``lag=None``: Newey and West (1994) Bartlett
    rule without prewhitening (``sandwich::NeweyWest(prewhite=FALSE,
    adjust=TRUE)``); with ``ctl`` the two series' scores are summed per
    period. ``"pw"``: iterated Prais-Winsten for AR(1) errors,
    :math:`\hat\sigma^2 (X^{*\prime}X^*)^{-1}`. ``"poisson"``: IRLS, the
    same sandwich with :math:`(X'\hat W X)^{-1}` and :math:`g_i = x_i(y_i -
    \hat\mu_i)`; ``"quasi"``: :math:`\hat\phi (X'\hat WX)^{-1}`, Pearson
    :math:`\hat\phi`. Intervals :math:`\hat\beta \pm q\,se`, :math:`q` from
    Student's :math:`t_{n-k}` (normal for ``"poisson"``). ``chk``:
    Durbin-Watson and Ljung-Box on :math:`\min(10, \lfloor n/5\rfloor)` lags.

    Assumptions. Without the interruption the series would have continued
    its earlier course; nothing else changed at the date; the date was fixed
    in advance.


    .. rdoc begin

    From the R help page:

    The plot draws the series, the fitted values and, after the first interruption, the
    counterfactual with its interval, with a vertical line at each interruption, and
    returns what it drew.

    **Setting, notation and model**

    For periods :math:`t_1 < \dots < t_n` with outcomes :math:`y_i`, and interruptions
    :math:`a_1 < \dots < a_m` (``at``, each the last period before a change), let
    :math:`D_{ij} = 1(t_i > a_j)`. The linear predictor is

    .. math::

       \eta_i = \beta_0 + \beta_1 t_i + \sum_{j=1}^m \{\delta_j D_{ij} + \gamma_j (t_i - a_j) D_{ij}\} + s_i' \theta,

    with :math:`\delta_j` the change in level at :math:`a_j` (``level``),
    :math:`\gamma_j` the change in slope (``slope``), and :math:`s_i` the seasonal
    terms: an indicator for each label of ``seas`` but the first in sorted order, and
    for ``harm`` :math:`= H` the pairs :math:`\sin(2 \pi h t_i / P)`,
    :math:`\cos(2 \pi h t_i / P)`, :math:`h = 1, \dots, H`, :math:`P` = ``per``. For ``"ols"``
    and ``"pw"``, :math:`E(y_i) = \eta_i`; for ``"poisson"`` and ``"quasi"``,
    :math:`\log E(y_i) = \log e_i + \eta_i` with :math:`e_i` = ``expo`` (1 without), so that
    :math:`\exp(\delta_j)` is a rate ratio. The estimand is the difference between the
    series after :math:`a_j` and the continuation of its earlier trend,
    :math:`\delta_j + \gamma_j k` at :math:`k` periods after :math:`a_j` (``eff``; on the
    log scale for counts, where ``eff`` reports the rate ratio
    :math:`\exp(\delta_j + \gamma_j k)`). The counterfactual ``cf`` is :math:`\eta_i` with
    every :math:`D_{ij}` set to 0.

    With a control series :math:`c_i` (``ctl``) the two series are stacked, :math:`G = 1`
    for the series of interest and 0 for the control, and

    .. math::

       \eta_{iG} = x_i' \beta + G\, x_i' \beta^G + s_i' \theta,

    :math:`x_i = (1, t_i, D_{i1}, (t_i - a_1) D_{i1}, \dots)`: the terms ``grp:level`` and
    ``grp:slope`` are the changes of the series beyond those of the control, ``eff``
    reports them, and the counterfactual of the series sets its own :math:`G D` terms to
    0, keeping the changes it shares with the control.

    **Estimation**

    ``"ols"``: :math:`\hat\beta = (X'X)^{-1} X'y`, by a QR decomposition of the design
    :math:`X` (rows :math:`x_i'`). The variance is the heteroskedasticity and
    autocorrelation consistent estimator of Newey and West (1987) with Bartlett weights
    and the degrees-of-freedom factor: with residuals :math:`\hat u_i`, scores
    :math:`g_i = x_i \hat u_i` and lag :math:`L`,

    .. math::

       \hat V = \frac{n}{n - k} (X'X)^{-1} \Big[\sum_{i=1}^n g_i g_i' + \sum_{l=1}^L \Big(1 - \frac{l}{L + 1}\Big) \sum_{i=l+1}^n (g_i g_{i-l}' + g_{i-l} g_i')\Big] (X'X)^{-1},

    :math:`k` the number of coefficients; ``lag = 0`` gives White's estimator. Lags count
    rows, so the periods should be equally spaced. With ``lag = NULL`` the lag is the
    automatic one of Newey and West (1994, their equations 2.2 and 3.8 to 3.10 for the
    Bartlett kernel, without prewhitening): with :math:`h_i` the sum of the elements of
    :math:`g_i` other than the constant's, :math:`\sigma_j = n^{-1} \sum_{i>j} h_i h_{i-j}`,
    :math:`q = \lfloor 4 (n / 100)^{2/9} \rfloor`, :math:`s_0 = \sigma_0 + 2 \sum_{j=1}^q \sigma_j`
    and :math:`s_1 = 2 \sum_{j=1}^q j \sigma_j`,

    .. math::

       L = \lfloor 1.1447\, \{(s_1 / s_0)^2\}^{1/3}\, n^{1/3} \rfloor.

    This is ``sandwich::NeweyWest(lm(...), prewhite = FALSE, adjust = TRUE)``. With ``ctl``
    the scores of the two series at one period are added before the sums (Driscoll and
    Kraay 1998), so the variance also allows the two series to be correlated at each
    period; :math:`n` is then the number of rows, twice the periods, in the factor and
    the number of periods in the lag rule.

    ``"pw"``: Prais and Winsten's (1954) feasible generalised least squares for
    :math:`u_i = \rho u_{i-1} + \epsilon_i`: the rows are transformed to
    :math:`\sqrt{1 - \rho^2}\,(y_1, x_1)` and :math:`(y_i - \rho y_{i-1}, x_i - \rho x_{i-1})`,
    least squares on them gives :math:`\hat\beta`, and
    :math:`\hat\rho = \sum_{i \ge 2} \hat u_i \hat u_{i-1} / \sum_{i \ge 2} \hat u_{i-1}^2` from the
    residuals :math:`\hat u = y - X \hat\beta`; the two steps are repeated from the least
    squares residuals until :math:`\rho` changes by less than :math:`10^{-10}` (at most
    200 times; ``conv`` says whether it did). The variance is
    :math:`\hat\sigma^2 (X^{*\prime} X^*)^{-1}` of the transformed rows,
    :math:`\hat\sigma^2` their residual sum of squares over :math:`n - k`. The periods
    must be equally spaced; not available with ``ctl``.

    ``"poisson"`` and ``"quasi"``: the Poisson maximum likelihood estimate by
    iteratively reweighted least squares from :math:`\mu_i = y_i + 0.1`, until the deviance
    changes by less than :math:`10^{-10}` relative to itself plus 0.1 (at most 100
    iterations; ``conv``). ``"poisson"`` reports the Newey-West variance above with
    :math:`g_i = x_i (y_i - \hat\mu_i)` and :math:`(X' \hat W X)^{-1}`,
    :math:`\hat W = \mathrm{diag} (\hat\mu_i)`, in place of :math:`(X'X)^{-1}`, which is
    robust to overdispersion and to autocorrelation up to the lag. ``"quasi"`` reports
    the model variance scaled by the dispersion, :math:`\hat\phi (X' \hat W X)^{-1}`,
    :math:`\hat\phi = (n - k)^{-1} \sum_i (y_i - \hat\mu_i)^2 / \hat\mu_i`, as
    ``glm(family = quasipoisson)``, which allows overdispersion but not autocorrelation.

    **Intervals and tests**

    Each coefficient has ``stat`` :math:`= \hat\beta / se`, tested against 0 two-sided,
    and the interval :math:`\hat\beta \pm q\, se`: Student's t on :math:`n - k` degrees of
    freedom for ``"ols"``, ``"pw"`` and ``"quasi"``, the standard normal for
    ``"poisson"``. The same holds for a linear combination :math:`c'\hat\beta` with
    standard error :math:`\sqrt{c' \hat V c}`: the effects of ``eff`` (:math:`c` picks
    :math:`\delta_j + k \gamma_j`), the fitted values and the counterfactual of ``fit``
    (:math:`c = x_i`); for counts the estimate and the limits are exponentiated (and
    multiplied by the exposure in ``fit``), ``se`` staying on the log scale. The
    reference distributions are asymptotic, and poor for short series.

    ``chk`` describes the residuals :math:`r_i` (response residuals for ``"ols"``, the
    transformed rows' residuals for ``"pw"``, Pearson residuals
    :math:`(y_i - \hat\mu_i) / \sqrt{\hat\mu_i}` for counts; of the series of interest with
    ``ctl``): the Durbin-Watson statistic
    :math:`\sum_{i \ge 2} (r_i - r_{i-1})^2 / \sum_i r_i^2` (near 2 without first-order
    autocorrelation; no p-value is given), and the Ljung-Box statistic
    :math:`Q = n (n + 2) \sum_{l=1}^h \hat\rho_l^2 / (n - l)`, with
    :math:`\hat\rho_l = \sum_{i>l} (r_i - \bar r)(r_{i-l} - \bar r) / \sum_i (r_i - \bar r)^2`
    (``acf``), referred to chi-square on :math:`h = \min(10, \lfloor n / 5 \rfloor)` degrees
    of freedom (at least 1), which is approximate for residuals.

    **Assumptions**

    The changes are causal only if, without the interruption, the series would have
    continued its earlier (linear, seasonal) course, nothing else changed at the same
    date, and the date was fixed in advance and not chosen from the data. A control
    series relaxes the first to: the two series would have changed alike. Standard
    errors need the error process to be stationary; few periods before or after an
    interruption make every estimate fragile, whatever its interval says.

    **Edge cases**

    Missing values are refused (a gap would shift the lags): fill or drop them first.
    Fewer than three periods before the first interruption, between two, or after the
    last is an error, as is an interruption outside the periods and a term that is a
    linear combination of the others (the error names it). A warning says when the
    seasons observed before and after an interruption differ, the seasonal terms then
    resting on one side only. A constant series is fitted exactly, with standard errors
    of 0 and no tests.

    **References**

    Wagner, A. K., Soumerai, S. B., Zhang, F. and Ross-Degnan, D. (2002). Segmented
    regression analysis of interrupted time series studies in medication use research.
    *Journal of Clinical Pharmacy and Therapeutics*, 27(4), 299-309.
    `https://doi.org/10.1046/j.1365-2710.2002.00430.x
    <https://doi.org/10.1046/j.1365-2710.2002.00430.x>`__

    Bernal, J. L., Cummins, S. and Gasparrini, A. (2017). Interrupted time series
    regression for the evaluation of public health interventions: a tutorial.
    *International Journal of Epidemiology*, 46(1), 348-355.
    `https://doi.org/10.1093/ije/dyw098 <https://doi.org/10.1093/ije/dyw098>`__

    Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite,
    heteroskedasticity and autocorrelation consistent covariance matrix.
    *Econometrica*, 55(3), 703-708. `https://doi.org/10.2307/1913610
    <https://doi.org/10.2307/1913610>`__

    Newey, W. K. and West, K. D. (1994). Automatic lag selection in covariance matrix
    estimation. *The Review of Economic Studies*, 61(4), 631-653.
    `https://doi.org/10.2307/2297912 <https://doi.org/10.2307/2297912>`__

    Driscoll, J. C. and Kraay, A. C. (1998). Consistent covariance matrix estimation
    with spatially dependent panel data. *The Review of Economics and Statistics*,
    80(4), 549-560. `https://doi.org/10.1162/003465398557825
    <https://doi.org/10.1162/003465398557825>`__

    Prais, S. J. and Winsten, C. B. (1954). Trend estimators and serial correlation.
    Cowles Commission Discussion Paper 383, Chicago.

    Ljung, G. M. and Box, G. E. P. (1978). On a measure of lack of fit in time series
    models. *Biometrika*, 65(2), 297-303. `https://doi.org/10.1093/biomet/65.2.297
    <https://doi.org/10.1093/biomet/65.2.297>`__

    Durbin, J. and Watson, G. S. (1950). Testing for serial correlation in least
    squares regression: I. *Biometrika*, 37(3-4), 409-428.
    `https://doi.org/10.1093/biomet/37.3-4.409
    <https://doi.org/10.1093/biomet/37.3-4.409>`__

    .. rdoc end

    Examples
    --------
    >>> y = [52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
    ...      48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42]
    >>> r = itsreg(y, at=12)
    >>> [round(v, 4) for v in r["coef"]["se"]]
    [0.9324, 0.1058, 1.0301, 0.1211]
    """
    return jcall("itsreg", y=y, t=t, at=at, expo=expo, seas=seas, harm=harm, per=per, ctl=ctl,
                 cexpo=cexpo, mthd=mthd, lag=lag, k=k, level=level)


def sndcmp(y: Any, per: Any = None, mthd: Any = "classical", type: Any = "add",
           ns: Any = "periodic", nt: Any = None, nl: Any = None, ni: Any = None, no: Any = None,
           robust: Any = False, sdeg: Any = 0, tdeg: Any = 1, ldeg: Any = None, sjump: Any = None,
           tjump: Any = None, ljump: Any = None, start: Any = 1) -> Any:
    r"""Seasonal decomposition: classical and STL.

    The arguments and the result are those of R's ``sndcmp()``: see its help
    page. ``ldeg=None`` takes the value of ``tdeg``.


    .. rdoc begin

    Parameters
    ----------
    y
        The series, in period order: numbers, or a ``ts`` object, whose frequency and
        start then give ``per`` and ``start``.
    per
        The period :math:`n_p`: the number of values in a cycle (12 for months, 4 for
        quarters, 7 for days of the week), a whole number from 2; ``NULL`` (the
        default) takes the frequency of a ``ts`` ``y`` and is refused otherwise.
    mthd
        ``"classical"`` (the default) or ``"stl"``.
    type
        ``"add"`` (the default) or ``"mult"``.
    ns
        The span :math:`n_s` of the seasonal loess: ``"periodic"`` (the default) or a
        whole number, odd and at least 7 by the authors' advice.
    nt
        ``NULL`` (the defaults above), or the spans :math:`n_t` of the trend and
        :math:`n_l` of the low-pass loess: whole numbers from 1.
    nl
        ``NULL`` (the defaults above), or the spans :math:`n_t` of the trend and
        :math:`n_l` of the low-pass loess: whole numbers from 1.
    ni
        ``NULL`` (the defaults above), or the passes of the inner loop (from 1) and of
        the outer, robustness loop (from 0).
    no
        ``NULL`` (the defaults above), or the passes of the inner loop (from 1) and of
        the outer, robustness loop (from 0).
    robust
        ``TRUE`` for the robust fit: sets the defaults of ``ni`` and ``no``.
    sdeg
        The degrees of the three loess fits: 0 or 1 (``ldeg`` defaults to ``tdeg``).
    tdeg
        The degrees of the three loess fits: 0 or 1 (``ldeg`` defaults to ``tdeg``).
    ldeg
        The degrees of the three loess fits: 0 or 1 (``ldeg`` defaults to ``tdeg``).
    sjump
        ``NULL`` (a tenth of the span, rounded up), or the three loess fits are
        computed at every that many points and joined by straight lines: whole numbers
        from 1 (1 fits every point).
    tjump
        ``NULL`` (a tenth of the span, rounded up), or the three loess fits are
        computed at every that many points and joined by straight lines: whole numbers
        from 1 (1 fits every point).
    ljump
        ``NULL`` (a tenth of the span, rounded up), or the three loess fits are
        computed at every that many points and joined by straight lines: whole numbers
        from 1 (1 fits every point).
    start
        The season of the first value, from 1 to ``per``; ``NULL``: that of a ``ts``
        ``y``, else 1.

    Returns
    -------
    A list of class ``sndcmp``: ``comp``, a data frame with a row per period (``t``,
    ``season``, ``y``, ``trend``, ``seasonal``, ``remainder`` and ``adjusted``, the
    series less, or over, its seasonal part); ``figure``, a data frame of ``season``
    and ``effect`` (the seasonal figure; for STL with a seasonal part that changes, its
    mean for each season); ``strength``, a named vector (``trend``, ``seasonal``);
    ``rw``, the robustness weights of STL (``NULL`` for the classical method); ``par``,
    the named vector of the STL parameters used (``np``, ``ns``, ``nt``, ``nl``,
    ``ni``, ``no``, ``sdeg``, ``tdeg``, ``ldeg``, ``sjump``, ``tjump``, ``ljump``;
    ``NULL`` for the classical method); ``mthd``, ``type`` and ``per``.

    .. rdoc end

    Notes
    -----
    Classical (``stats::decompose``): trend the centred moving average of
    length :math:`p` (weights :math:`1/(2p)` at the ends for even :math:`p`);
    the seasonal figure the mean of :math:`y_t - T_t` (or :math:`y_t/T_t`)
    per season, centred to sum 0 (mean 1); :math:`y = T + S + R` or
    :math:`TSR`. Missing values inside the series are kept (the trend is
    missing where its window holds one).

    STL (Cleveland, Cleveland, McRae and Terpenning 1990; ``stats::stl``):
    the inner loop detrends, smooths each cycle-subseries by loess (span
    ``ns``, degree ``sdeg``), removes its low-pass (moving averages of
    :math:`p, p, 3` and loess of span ``nl``), deseasonalises and smooths by
    loess of span ``nt`` for the trend; loess weights tricube
    :math:`(1 - (|x_j - x|/h)^3)^3`; the outer loop sets robustness weights
    :math:`B(|R_t| / (6\,\mathrm{median}|R|))`, :math:`B(u) = (1 - u^2)^2`.
    The arithmetic follows the authors' program, so the parts equal R's.
    ``type="mult"``: the logarithm is decomposed.

    Strength (Wang, Smith and Hyndman 2006): :math:`\max(0, 1 -
    \mathrm{Var}(R) / \mathrm{Var}(T + R))` and the same with :math:`S`.


    .. rdoc begin

    From the R help page:

    **Notation.** Values :math:`y_t`, :math:`t = 1, \dots, n`, trend :math:`T_t`, seasonal
    part :math:`S_t`, remainder :math:`R_t`. **Assumptions.** The seasonal pattern
    repeats with a known period (fixed, for the classical method and
    ``ns = "periodic"``), the parts combine additively (or multiplicatively), and the
    trend is smooth on the scale of the spans; the decomposition is descriptive, with
    no standard errors.

    **Classical.** With period :math:`p` = ``per``, the trend :math:`T_t` is the
    centred moving average of length :math:`p` (for even :math:`p`, of :math:`p + 1`
    terms with weights :math:`1 / (2p)` at the two ends and :math:`1 / p` inside), missing
    for the first and the last :math:`\lfloor p / 2 \rfloor` values. The seasonal figure is
    the mean of the detrended values :math:`y_t - T_t` of each season, less the mean of
    the :math:`p` means (for ``type = "mult"``, of :math:`y_t / T_t`, over their mean), and

    .. math::

       y_t = T_t + S_t + R_t \quad \textrm{or} \quad y_t = T_t S_t R_t.

    **STL.** With the parameters named as in the paper (:math:`n_p` = ``per``,
    :math:`n_s` = ``ns``, :math:`n_t` = ``nt``, :math:`n_l` = ``nl``, :math:`n_i` =
    ``ni``, :math:`n_o` = ``no``), each pass of the inner loop (their section 2.2) (1)
    detrends, :math:`y - T`; (2) smooths each cycle-subseries (the values of one season)
    by loess with span :math:`n_s` and degree ``sdeg``, extended one period at each
    end; (3) passes the result through moving averages of lengths :math:`n_p`,
    :math:`n_p` and 3 and a loess of span :math:`n_l` and degree ``ldeg``; (4) takes
    the seasonal part as (2) less (3); (5) deseasonalises, :math:`y - S`; and (6) smooths
    that by loess with span :math:`n_t` and degree ``tdeg`` for the trend. Loess at
    :math:`x` over the :math:`q` nearest points :math:`x_j` fits a polynomial of degree
    0 or 1 with the tricube weights

    .. math::

       w_j = \rho_j \Big(1 - \Big(\frac{|x_j - x|}{h}\Big)^3\Big)^3,

    :math:`h` the distance to the furthest of the :math:`q` points, increased by
    :math:`\lfloor (q - n) / 2 \rfloor` when the span :math:`q` exceeds the :math:`n` points.
    Each pass of the outer loop sets the robustness weights from the remainder
    :math:`R = y - T - S`,

    .. math::

       \rho_t = B\Big(\frac{|R_t|}{6\, \mathrm{median}|R|}\Big), \qquad B(u) = (1 - u^2)^2 \ (u < 1),

    and runs the inner loop again with them. The arithmetic follows the authors'
    program step by step (the thresholds 0.001 and 0.999 of the weights, the fits at
    every ``jump``-th point joined by straight lines, the running sums of the moving
    averages), so the components equal those of ``stats::stl()`` to rounding error. As
    there, the defaults are :math:`n_l` the least odd number from :math:`n_p`,
    :math:`n_t` the least odd number from :math:`1.5 n_p / (1 - 1.5 / n_s)`, :math:`n_i = 2` and
    :math:`n_o = 0`, or :math:`n_i = 1` and :math:`n_o = 15` with ``robust``, jumps of a
    tenth of each span, and spans raised to 3 and to the next odd number.
    ``ns = "periodic"`` makes the seasonal part the same in every cycle: the
    cycle-subseries are smoothed with a span of :math:`10 n + 1` and degree 0 and the
    seasonal values of each season replaced by their mean. With ``type = "mult"`` the
    logarithm of the series is decomposed and the parts are returned as factors.

    **Strength** (Wang, Smith and Hyndman 2006): with the variances taken over the
    periods that have every part,

    .. math::

       F_T = \max\Big(0, 1 - \frac{\mathrm{Var}(R)}{\mathrm{Var}(T + R)}\Big), \qquad F_S = \max\Big(0, 1 - \frac{\mathrm{Var}(R)}{\mathrm{Var}(S + R)}\Big),

    on the logarithms of the parts for ``type = "mult"``; ``NA`` when a denominator is 0
    (a constant series).

    Missing values: the classical method keeps them: the trend is missing wherever its
    window holds one, and the seasonal figure averages the detrended values that are
    left (a season with nothing left is an error). With missing values at the ends only
    this is what ``stats::decompose()`` gives; it refuses missing values inside the
    series. STL refuses them (fill gaps first, for example with ``kalfl()``).

    Errors: ``y`` not numbers; ``per`` not a whole number from 2; fewer than two
    periods of values (classical) or not more than two (STL); ``y`` not positive with
    ``type = "mult"``; a span, a jump or a number of passes that is not a whole number in
    its range; a degree other than 0 or 1; ``start`` not a season from 1 to ``per``.

    The plot draws four panels, the series, the trend, the seasonal part and the
    remainder, and returns the components drawn.

    **References**

    Cleveland, R. B., Cleveland, W. S., McRae, J. E. and Terpenning, I. (1990). STL: a
    seasonal-trend decomposition procedure based on loess. *Journal of Official
    Statistics*, 6(1), 3-73.

    Kendall, M., Stuart, A. and Ord, J. K. (1983). *The Advanced Theory of Statistics*,
    vol. 3, 4th ed., chapter 46. Griffin, London.

    Wang, X., Smith, K. and Hyndman, R. (2006). Characteristic-based clustering for
    time series data. *Data Mining and Knowledge Discovery*, 13(3), 335-364.
    `https://doi.org/10.1007/s10618-005-0039-x
    <https://doi.org/10.1007/s10618-005-0039-x>`__

    .. rdoc end

    Examples
    --------
    >>> r = sndcmp([10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16], per=4)
    >>> [round(v, 6) for v in r["figure"]["effect"]]
    [-0.53125, 3.46875, -3.447917, 0.510417]
    """
    return jcall("sndcmp", y=y, per=per, mthd=mthd, type=type, ns=ns, nt=nt, nl=nl, ni=ni,
                 no=no, robust=robust, sdeg=sdeg, tdeg=tdeg, ldeg=ldeg, sjump=sjump,
                 tjump=tjump, ljump=ljump, start=start)


def locqt(area: Any, type: Any = None, w: Any = None, ref: Any = None, pop: Any = None,
          ci: Any = "delta", level: Any = 0.95) -> Any:
    r"""Location quotient.

    The arguments and the result are those of R's ``locqt()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    area
        The area of each event (numbers, text or a factor), or, with ``type`` left out,
        the table of areas (rows) by types (columns): a numeric matrix, a 2-d table or
        a data frame of numeric columns, with counts from 0.
    type
        ``NULL`` (the default) when ``area`` is a table, or the type of each event:
        labels, one per value of ``area``.
    w
        ``NULL`` (each row one event), or the count of each row of ``area`` and
        ``type``: numbers from 0.
    ref
        ``NULL``, or the reference of each type: positive counts of an independent
        reference population (their sampling error enters the delta interval), or
        shares that sum to 1 (taken as known). Named values are matched to the types by
        name, others are in the order of the types (sorted labels, or the columns of
        the table).
    pop
        ``NULL``, or the denominator of each area (its population): positive numbers,
        matched to the areas as ``ref`` is to the types.
    ci
        ``"delta"`` (the default) or ``"exact"``.
    level
        The confidence level of the intervals. Default ``0.95``.

    Returns
    -------
    A list of class ``locqt``: ``tab``, a data frame with a row for each area and type,
    areas first (``area``, ``type``, ``n``, ``expd`` the expected count, ``lq``, ``se``
    the standard error of the log quotient, ``lo``, ``hi`` and ``small``); ``lq`` and
    ``n``, the matrices of quotients and counts, areas by types; ``miss``, the events
    left out for a missing label; ``base`` (``"table"``, ``"ref"`` or ``"pop"``);
    ``ci`` and ``level``.

    .. rdoc end

    Notes
    -----
    :math:`LQ_{ij} = (n_{ij}/n_{i\cdot}) / (n_{\cdot j}/n) = n_{ij}/E_{ij}`
    (Brantingham and Brantingham 1998); with ``ref`` the reference shares
    :math:`r_j/\sum r`; with ``pop`` the ratio of the area's rate to the
    overall rate, :math:`E_{ij} = n_{\cdot j} p_i / \sum p`. Delta interval
    :math:`LQ \exp(\pm z s)` with, for one multinomial table,
    :math:`s^2 = 1/n_{ij} - 1/n_{i\cdot} - 1/n_{\cdot j} - 1/n + 2n_{ij} /
    (n_{i\cdot} n_{\cdot j})`; :math:`1/n_{ij} - 1/n_{i\cdot} + 1/r_j -
    1/\sum r` with reference counts; :math:`1/n_{ij} - 1/n_{i\cdot}` with
    known shares; :math:`1/n_{ij} - 1/n_{\cdot j}` with ``pop``. A zero cell
    has upper limit :math:`-\log(\alpha/2)/E_{ij}`. ``ci="exact"``:
    Clopper-Pearson limits of the binomial share over the reference share.


    .. rdoc begin

    From the R help page:

    With :math:`n_{ij}` the events of type :math:`j` in area :math:`i`,
    :math:`n_{i\cdot}` and :math:`n_{\cdot j}` the totals of the area and of the type
    and :math:`n` their total,

    .. math::

       LQ_{ij} = \frac{n_{ij} / n_{i\cdot}}{n_{\cdot j} / n} = \frac{n_{ij}}{E_{ij}}, \qquad E_{ij} = \frac{n_{i\cdot} n_{\cdot j}}{n}.

    With ``ref`` the reference share of type :math:`j` is :math:`r_j / \sum_k r_k` instead
    of :math:`n_{\cdot j} / n` (the province's mix of offences, say):
    :math:`E_{ij} = n_{i\cdot} r_j / \sum_k r_k`. With ``pop`` the quotient compares the
    area's share of a type with its share of a denominator :math:`p_i` (residents, or
    an ambient population as in Andresen 2007), which is the ratio of the area's rate
    to the rate of all areas:

    .. math::

       LQ_{ij} = \frac{n_{ij} / n_{\cdot j}}{p_i / \sum_k p_k} = \frac{n_{ij} / p_i}{n_{\cdot j} / \sum_k p_k}, \qquad E_{ij} = n_{\cdot j} \frac{p_i}{\sum_k p_k}.

    The interval of ``ci = "delta"`` is :math:`LQ \exp(\pm z s)` with :math:`s^2` the
    variance of :math:`\log LQ` by the delta method. For a table of counts drawn as one
    multinomial sample, the area's row being part of both totals,

    .. math::

       s_{ij}^2 = \frac{1}{n_{ij}} - \frac{1}{n_{i\cdot}} - \frac{1}{n_{\cdot j}} - \frac{1}{n} + \frac{2 n_{ij}}{n_{i\cdot} n_{\cdot j}},

    which is 0 for an area that is the whole table, whose quotient is 1 whatever the
    counts. (The form :math:`1/n_{ij} - 1/n_{i\cdot} + 1/n_{\cdot j} - 1/n` sometimes given is
    that of two independent samples; it is the one used with ``ref`` given as counts,
    :math:`1/n_{ij} - 1/n_{i\cdot} + 1/r_j - 1/\sum_k r_k`, and with ``ref`` given as shares,
    taken as known, :math:`s^2 = 1/n_{ij} - 1/n_{i\cdot}`.) With ``pop``, the counts of a
    type being independent Poisson counts and the denominators known,
    :math:`s^2 = 1/n_{ij} - 1/n_{\cdot j}`. A cell of 0 has quotient 0, lower limit 0 and
    the upper limit :math:`-\log(\alpha / 2) / E_{ij}`, the exact Poisson limit for a count
    of 0 (3.69 over the expected count at 95 per cent).

    ``ci = "exact"`` gives the Clopper-Pearson interval of the binomial share behind the
    quotient, divided by the reference share taken as known: the share
    :math:`n_{ij} / n_{i\cdot}` of the area's events, or with ``pop`` the share
    :math:`n_{ij} / n_{\cdot j}` of the type's events (exact for Poisson counts given the
    type's total). It holds its level for small counts where the delta interval does
    not, and without ``pop`` or ``ref`` it ignores the sampling error of the reference
    share, which matters only for an area that is a large part of the whole. ``small``
    marks the cells with an expected count below 5, where the delta interval should not
    be trusted.

    Missing values: an event whose ``area`` or ``type`` is missing is left out and
    counted in ``miss``; a table or a weight with a missing value is refused. An area
    or a type without events has no quotient (``NA``). Weights that are not whole
    numbers are allowed, but the intervals are those of counts.

    Errors: ``area`` not labels or a numeric table of two dimensions; ``type`` or ``w``
    of another length; a count below 0 or not finite; no events; ``ref`` or ``pop`` not
    one positive number per type or area, or both given; ``ci`` not one of the two;
    ``level`` outside (0, 1).

    The plot is a heat map of the base-2 log quotients (areas down, types across), each
    cell labelled with its quotient, and returns what it drew.

    **Setting and notation**

    Areas :math:`i`, types :math:`j`, counts :math:`n_{ij}` (rows weighted by ``w``),
    margins :math:`n_{i\cdot}`, :math:`n_{\cdot j}`, total :math:`n`, reference
    :math:`r_j`, denominators :math:`p_i`, expected :math:`E_{ij}`,
    :math:`z = z_{(1 + \mathrm{level})/2}`.

    **Algorithm**

    The table of counts, then closed forms for every cell.

    **Assumptions**

    The delta interval assumes one multinomial sample of events (or independent samples
    with ``ref`` as counts) and is large-sample; events recorded, not events that
    happened.

    **References**

    Brantingham, P. L. and Brantingham, P. J. (1997). Mapping crime for analytic
    purposes: location quotients, counts and rates. In D. Weisburd and T. McEwen (eds),
    *Crime Mapping and Crime Prevention*, Crime Prevention Studies 8, 263-288. Criminal
    Justice Press, Monsey, NY.

    Andresen, M. A. (2007). Location quotients, ambient populations, and the spatial
    analysis of crime in Vancouver, Canada. *Environment and Planning A*, 39(10),
    2423-2444. `https://doi.org/10.1068/a38187 <https://doi.org/10.1068/a38187>`__

    Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits
    illustrated in the case of the binomial. *Biometrika*, 26(4), 404-413.
    `https://doi.org/10.1093/biomet/26.4.404
    <https://doi.org/10.1093/biomet/26.4.404>`__

    .. rdoc end

    Examples
    --------
    >>> r = locqt([[30, 10, 5], [20, 40, 15], [10, 10, 60]])
    >>> [round(v, 6) for v in r["lq"][0]]
    [2.222222, 0.740741, 0.277778]
    """
    return jcall("locqt", area=area, type=type, w=w, ref=ref, pop=pop, ci=ci, level=level)


def snapln(x: Any, y: Any = None, seg: Any = None, maxd: Any = None,
           lonlat: Any = False) -> Any:
    r"""Snap points to street segments and count them per segment.

    The arguments and the result are those of R's ``snapln()``: see its help
    page. ``seg`` is a dict of columns ``id``, ``x``, ``y`` (vertices in
    order), or a dict (or list) of vertex matrices given as lists of rows.


    .. rdoc begin

    Parameters
    ----------
    x
        The points: ``x`` and ``y`` numeric vectors, or ``x`` a matrix or data frame
        with columns named ``x`` and ``y`` (or ``lon`` and ``lat``; an unnamed
        two-column matrix is read in that order) and ``y`` ``NULL``.
    y
        The points: ``x`` and ``y`` numeric vectors, or ``x`` a matrix or data frame
        with columns named ``x`` and ``y`` (or ``lon`` and ``lat``; an unnamed
        two-column matrix is read in that order) and ``y`` ``NULL``.
    seg
        The lines, in one of two forms: a data frame with a row per vertex, in order
        along each line, and columns ``x``, ``y`` (or ``lon``, ``lat``) and ``id`` (the
        line's label; the lines are then in the sorted order of their labels), the form
        ``pinpl()`` takes for polygons; or a list with one two-column matrix of
        vertices per line, named by the lines' labels (numbered when unnamed; the lines
        are then in the order of the list). Required: the default ``NULL`` is refused.
    maxd
        The greatest distance at which a point is assigned: one number from 0, ``Inf``
        (the default) for no limit.
    lonlat
        ``FALSE`` (planar coordinates) or ``TRUE`` (longitude and latitude in degrees).
        Default ``FALSE``.

    Returns
    -------
    A list of class ``snapln``: ``pts``, a data frame with a row per point in input
    order (``seg`` the label of its line, ``NA`` beyond ``maxd``; ``dist``; ``pos``;
    ``ties``; ``fx`` and ``fy``, the foot on the line, in the planar coordinates);
    ``cnt``, a data frame with a row per line (``id``, ``len`` its length, ``n`` its
    points and ``rate``, the points per unit of length, ``NA`` for a line of no
    length); ``conc``, a named vector (``segs``, ``n`` the points assigned, ``half``,
    ``quarter``, ``zero``); ``ties``, the points with more than one nearest line;
    ``out``, the points beyond ``maxd``; and ``miss``.

    .. rdoc end

    Notes
    -----
    For point :math:`p` and piece :math:`(a, b)`: :math:`u = \min(1, \max(0,
    (p - a)\cdot(b - a)/|b - a|^2))`, foot :math:`q = a + u(b - a)`,
    :math:`d = |p - q|`; the point goes to the line of least :math:`d`, ties
    (within a relative 1e-9) to the first line, and ``ties`` counts the
    lines tied. A uniform grid of square cells is searched in growing rings
    until nothing unseen can be nearer: the result equals the brute-force
    search. ``lonlat=True`` projects by ``eqproj`` about the lines' centre.


    .. rdoc begin

    From the R help page:

    A line is a polyline of two or more vertices; its pieces are the straight stretches
    between consecutive vertices. For a point :math:`p` and a piece from :math:`a` to
    :math:`b`,

    .. math::

       u = \min\Big(1, \max\Big(0, \frac{(p - a) \cdot (b - a)}{|b - a|^2}\Big)\Big), \qquad q = a + u (b - a), \qquad d = |p - q|,

    (:math:`u = 0` for a piece of no length), and the point goes to the line holding the
    piece of least :math:`d`; ``pos`` is the length of the line up to the foot
    :math:`q` over the length of the line. Ties: distances within :math:`10^{-9}` of
    the least, relative to it, count as equal, and the point goes to the first of the
    tied lines in the order of ``cnt`` (and to its first tied piece); ``ties`` holds
    the number of lines tied for each point, more than 1 for a point at an intersection
    or geocoded to one, whose segment is then arbitrary.

    The pieces are indexed on a uniform grid of about as many cells as there are
    pieces, and each point looks through the cells around it in growing squares until
    nothing unseen can be nearer than what it has found, which is exact. For points and
    lines spread over the same extent the work grows in proportion to the points plus
    the pieces (50,000 points on 50,000 segments take seconds); the worst case, every
    point far from every line or every piece spanning the whole extent, is the product
    of the two. A point more than 32 cells from its nearest line is compared with every
    piece.

    Coordinates are planar, in one unit (metres, say), and ``dist``, ``len`` and
    ``maxd`` are in that unit. With ``lonlat = TRUE`` the coordinates are longitude and
    latitude in degrees and are projected by ``eqproj()`` about the centre of the
    lines' vertices, so that lengths are in metres (right to 3.1e-5 relative within 100
    km of the centre); columns named ``lon`` and ``lat`` without ``lonlat = TRUE`` are
    refused, as degrees are not a distance.

    ``conc`` reports the concentration of the snapped points: ``half`` (and
    ``quarter``) is the smallest share of the lines that holds at least half (a
    quarter) of them, the measure of Weisburd (2015), and ``zero`` the share of lines
    without a point. ``cconc(r$cnt$n)`` gives the Gini coefficient, the Lorenz curve
    and the comparison with chance, which matters when there are fewer points than
    lines (Bernasco and Steenbeek 2017).

    Notation: points :math:`p_i`, lines :math:`\ell` with pieces :math:`(a, b)`,
    :math:`|\cdot|` the Euclidean norm; ``rate`` :math:`= n_\ell / \mathrm{len}_\ell`.
    Assumptions: a point belongs to the street segment nearest to its recorded location
    (geocoding to the segment, not to a building set back from it), and the centreline
    file covers the area; counts per unit length assume events spread along a line.

    Missing values: a point with a missing coordinate gets ``NA`` in every column and
    is counted in ``miss``; a missing coordinate or label in ``seg`` is refused.

    Errors: ``x`` and ``y`` not coordinates of one length; ``seg`` not a data frame of
    ``x``, ``y`` and ``id`` or a list of two-column matrices; a line with fewer than
    two vertices; a coordinate of ``seg`` missing or not finite; ``maxd`` not a number
    from 0; ``lonlat`` not ``TRUE`` or ``FALSE``.

    **References**

    Weisburd, D. (2015). The law of crime concentration and the criminology of place.
    *Criminology*, 53(2), 133-157. `https://doi.org/10.1111/1745-9125.12070
    <https://doi.org/10.1111/1745-9125.12070>`__

    Weisburd, D., Bushway, S., Lum, C. and Yang, S.-M. (2004). Trajectories of crime at
    places: a longitudinal study of street segments in the city of Seattle.
    *Criminology*, 42(2), 283-322. `https://doi.org/10.1111/j.1745-9125.2004.tb00521.x
    <https://doi.org/10.1111/j.1745-9125.2004.tb00521.x>`__

    Bernasco, W. and Steenbeek, W. (2017). More places than crimes: implications for
    evaluating the law of crime concentration at place. *Journal of Quantitative
    Criminology*, 33(3), 451-467. `https://doi.org/10.1007/s10940-016-9324-7
    <https://doi.org/10.1007/s10940-016-9324-7>`__

    .. rdoc end

    Examples
    --------
    >>> r = snapln([3, 9, 12, 5], [2, 1, 4, -1],
    ...            seg={"id": ["s1", "s1", "s2", "s2"], "x": [0, 10, 10, 10], "y": [0, 0, 0, 8]})
    >>> r["pts"]["seg"]
    ['s1', 's1', 's2', 's1']
    """
    return jcall("snapln", x=x, y=y, seg=seg, maxd=maxd, lonlat=lonlat)
