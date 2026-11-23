# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Risk assessment: the functions of R/rsk*.R, reached through clab_jrun()
(cli/jrsk.inc).

Each takes the arguments of the R function of its name with the same
defaults (None stands for an argument left out) and returns what R
returns. Draws come from the library's own splitmix64 stream: a function
that draws needs ``seed``, and its intervals agree with R's in
distribution, not draw by draw."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cnftab(y: Any, pred: Any, grp: Any = None, loss: Any = None, base: Any = 1,
           level: Any = 0.95, nboot: Any = 0, seed: Any = None) -> Any:
    r"""Confusion table read by row and by column, for K classes.

    Cross-tabulates the actual class of each case against the class
    forecast for it and reads the table both ways (Berk 2019, sec. 5.4):
    by row the classification accuracy of each actual class, by column the
    forecasting accuracy of each forecast class; with base and use rates,
    the ratio of the two kinds of error for each pair of classes, skill,
    mean loss, intervals, and the same by group.

    Parameters
    ----------
    y : sequence
        The actual class of each case: numbers, text or booleans, none
        missing.
    pred : sequence
        The class forecast for each case, in the labels of ``y``.
    grp : sequence, optional
        The group of each case.
    loss : list of rows, optional
        A K x K matrix, entry ``[a][b]`` the loss of forecasting class
        ``b`` for a case of class ``a``; non-negative, 0 on the diagonal.
        The 0-1 loss when left out.
    base : label or position from 1
        The group the differences are taken against.
    level : float
        The confidence level, strictly between 0 and 1.
    nboot : int
        0 for Wilson and Newcombe intervals, or the number of bootstrap
        replicates for percentile intervals.
    seed : int, optional
        The seed of the bootstrap draws; needed when ``nboot > 0``.

    Returns
    -------
    Record
        ``tab`` (the counts, rows the actual class; a Record of tables by
        group with ``grp``), ``cls`` (by group and class: ``n``, ``nf``,
        ``base``, ``use``, ``cacc``, ``facc`` each with ``..lo`` and
        ``..hi``, ``cerr``, ``ferr``, ``fpt``, ``skill``), ``pair`` (by
        group and pair of classes: ``nab``, ``nba``, ``ratio``, ``lo``,
        ``hi``), ``sum`` (by group: ``n``, ``acc``, ``err``, ``loss``,
        ``lossk``, ``skill`` with limits), ``dif`` (differences from the
        base group, or None with one group), ``lev``, ``base``, ``ci``,
        ``level``, ``nboot``.

    Notes
    -----
    Cases are independent draws of (actual class :math:`Y`, forecast
    :math:`\hat Y`); the table is :math:`n_{ab} = \#\{i: Y_i = a, \hat Y_i
    = b\}` with margins :math:`n_{a\cdot}`, :math:`n_{\cdot b}`. Estimands
    and estimators:

    .. math::

        \mathrm{base}_a = \Pr(Y = a),\ \hat{} = n_{a\cdot}/n; \quad
        \mathrm{use}_a = \Pr(\hat Y = a),\ \hat{} = n_{\cdot a}/n;

        \mathrm{cacc}_a = \Pr(\hat Y = a \mid Y = a),\ \hat{} =
        n_{aa}/n_{a\cdot}; \quad
        \mathrm{facc}_a = \Pr(Y = a \mid \hat Y = a),\ \hat{} =
        n_{aa}/n_{\cdot a}.

    ``cerr`` and ``ferr`` are the complements. For classes :math:`a` before
    :math:`b` the error ratio is :math:`r_{ab} = n_{ab}/n_{ba}` (false
    positives over false negatives for classes 0 and 1): the cost of a
    false negative relative to a false positive that the table implies.
    ``fpt`` is the number of wrong forecasts of a class per right one,
    :math:`(n_{\cdot a} - n_{aa})/n_{aa}`, with :math:`\mathrm{facc}_a =
    1/(1 + \mathrm{fpt}_a)` (Berk and Hyatt 2015). With loss matrix
    :math:`L`,

    .. math::

        \mathrm{loss} = \frac{1}{n}\sum_{a,b} n_{ab} L_{ab}, \quad
        \mathrm{lossk} = \min_b \frac{1}{n}\sum_a n_{a\cdot} L_{ab}, \quad
        \mathrm{skill} = 1 - \mathrm{loss}/\mathrm{lossk},

    and by class :math:`\mathrm{skill}_a = 1 - (1 - \mathrm{facc}_a)/(1 -
    \mathrm{base}_a)`.

    Intervals with ``nboot = 0``: for each proportion :math:`x/m` the
    Wilson (1927) score interval at :math:`z = \Phi^{-1}((1 +
    \mathrm{level})/2)`,

    .. math::

        \frac{x + z^2/2}{m + z^2} \pm \frac{z}{m + z^2}
        \sqrt{\frac{x(m - x)}{m} + \frac{z^2}{4}};

    for :math:`r_{ab}` the odds of the Wilson limits of :math:`\pi =
    n_{ab}/(n_{ab} + n_{ba})`; for a difference between groups Newcombe's
    (1998) hybrid score interval :math:`(p_1 - p_2 - \sqrt{(p_1 - l_1)^2 +
    (u_2 - p_2)^2},\ p_1 - p_2 + \sqrt{(u_1 - p_1)^2 + (p_2 - l_2)^2})`.
    With ``nboot > 0`` all limits are percentile bootstrap limits (quantile
    type 7 of the finite replicates), cases resampled within group as
    multinomial draws of the cell counts.

    Missing values are refused. Classes and groups are sorted as text,
    byte by byte. The function does not choose a cut-off, measure
    discrimination or calibration, or test differences; the bootstrap
    takes the forecasts as given.

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
    inform sentencing decisions. Federal Sentencing Reporter, 27(4),
    222-228. doi:10.1525/fsr.2015.27.4.222

    Wilson, E. B. (1927). Probable inference, the law of succession, and
    statistical inference. Journal of the American Statistical
    Association, 22(158), 209-212. doi:10.1080/01621459.1927.10502953

    Newcombe, R. G. (1998). Interval estimation for the difference between
    independent proportions: comparison of eleven methods. Statistics in
    Medicine, 17(8), 873-890.

    Examples
    --------
    >>> r = cnftab(y=[0, 0, 0, 1, 1, 0], pred=[0, 1, 0, 1, 0, 0])
    >>> list(r)
    ['tab', 'cls', 'pair', 'sum', 'dif', 'lev', 'base', 'ci', 'level', 'nboot']
    """
    return jcall("cnftab", y=y, pred=pred, grp=grp, loss=loss, base=base, level=level,
                 nboot=nboot, seed=seed)
