# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Notes
    -----
    For point :math:`p` and piece :math:`(a, b)`: :math:`u = \min(1, \max(0,
    (p - a)\cdot(b - a)/|b - a|^2))`, foot :math:`q = a + u(b - a)`,
    :math:`d = |p - q|`; the point goes to the line of least :math:`d`, ties
    (within a relative 1e-9) to the first line, and ``ties`` counts the
    lines tied. A uniform grid of square cells is searched in growing rings
    until nothing unseen can be nearer: the result equals the brute-force
    search. ``lonlat=True`` projects by ``eqproj`` about the lines' centre.

    Examples
    --------
    >>> r = snapln([3, 9, 12, 5], [2, 1, 4, -1],
    ...            seg={"id": ["s1", "s1", "s2", "s2"], "x": [0, 10, 10, 10], "y": [0, 0, 0, 8]})
    >>> r["pts"]["seg"]
    ['s1', 's1', 's2', 's1']
    """
    return jcall("snapln", x=x, y=y, seg=seg, maxd=maxd, lonlat=lonlat)
