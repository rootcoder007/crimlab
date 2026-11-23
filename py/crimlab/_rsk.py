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


def cstcut(score: Any, y: Any, ratio: Any = None, cap: Any = None, grp: Any = None,
           mthd: Any = "ratio", level: Any = 0.95, nboot: Any = 0, seed: Any = None) -> Any:
    r"""Cut-off for a target cost ratio or a cap on the share flagged.

    Finds the cut on a risk score (a case is flagged when its score
    exceeds the cut) that delivers a target ratio of the cost of a false
    negative to that of a false positive, a cap on the share flagged, or
    both, and reports the table at the cut for all cases and by group.

    Parameters
    ----------
    score : sequence of float
        Risk scores, higher meaning riskier; probabilities in [0, 1] for
        ``mthd="bayes"``.
    y : sequence
        Outcomes, 0 or 1, both present.
    ratio : float, optional
        Target cost ratio :math:`r = R_{fn}/R_{fp}`, positive.
    cap : float, optional
        Largest share of cases that may be flagged, from 0 to 1.
    grp : sequence, optional
        Group of each case, for the table by group.
    mthd : {"ratio", "cost", "bayes"}
        The rule used with ``ratio``.
    level : float
        Confidence level, strictly between 0 and 1.
    nboot : int
        0 for no intervals, or the number of bootstrap replicates.
    seed : int, optional
        Seed of the bootstrap; needed when ``nboot > 0``.

    Returns
    -------
    Record
        ``cut``, ``cutlo``, ``cuthi``, ``capped``, ``bayes``
        (:math:`1/(1 + r)`), ``tab`` (a row for all cases and one per
        group: ``n``, ``tp``, ``fp``, ``tn``, ``fn``, ``use``, ``tpr``,
        ``fpr``, ``ppv``, ``npv``, ``fpfn``, ``fpt``, ``loss``), ``lo``
        and ``hi`` (limits, None when ``nboot`` is 0), ``path`` (every
        candidate cut), ``mthd``, ``ratio``, ``cap``, ``level``,
        ``nboot``.

    Notes
    -----
    The rule with cut :math:`c` flags :math:`\hat Y_c = 1\{S > c\}`, with
    counts :math:`TP(c), FP(c), TN(c), FN(c)` and use rate :math:`u(c) =
    (TP + FP)/n`. Candidates are :math:`-\infty` and each distinct score.

    ``"ratio"`` (Berk 2019, sec. 7.1):

    .. math:: \hat c = \arg\min_c |\log\{FP(c)/FN(c)\} - \log r|

    over candidates with both kinds of error. ``"cost"``:

    .. math:: \hat c = \arg\min_c \{FP(c) + r\,FN(c)\}.

    ``"bayes"``, for a calibrated probability, flags when

    .. math:: S > c_B = \frac{R_{fp}}{R_{fp} + R_{fn}} = \frac{1}{1 + r}.

    Without ``ratio``: :math:`\hat c = \min\{c: u(c) \le \mathrm{cap}\}`.
    With both, the choice is among candidates with :math:`u(c) \le
    \mathrm{cap}`; ``capped`` says the cap changed it. Ties go to the
    highest cut. In the table, ``fpfn`` is :math:`FP/FN`, ``fpt`` is
    :math:`FP/TP` (so :math:`ppv = 1/(1 + fpt)`), and ``loss`` is
    :math:`(FP + r\,FN)/n` (:math:`r = 1` without ``ratio``).

    With ``nboot > 0`` the cases are resampled, the cut chosen again in
    each resample and its table recomputed; limits are percentile limits
    (quantile type 7; order statistics, type 1, for the cut; ``fpfn`` and
    ``fpt`` through the shares :math:`FP/(FP + FN)`, :math:`FP/(FP +
    TP)`). The score is taken as given; the function does not fit,
    recalibrate or choose the cost ratio.

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
    inform sentencing decisions. Federal Sentencing Reporter, 27(4),
    222-228. doi:10.1525/fsr.2015.27.4.222

    Elkan, C. (2001). The foundations of cost-sensitive learning.
    Proceedings of IJCAI-01, 973-978.

    Examples
    --------
    >>> r = cstcut(score=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95],
    ...            y=[0, 0, 0, 1, 0, 0, 1, 0, 1, 1], ratio=3)
    >>> r["cut"]
    0.4
    """
    return jcall("cstcut", score=score, y=y, ratio=ratio, cap=cap, grp=grp, mthd=mthd,
                 level=level, nboot=nboot, seed=seed)


def eqbase(y: Any, grp: Any, target: Any = None, ref: Any = None, w: Any = None,
           pred: Any = None, pred2: Any = None) -> Any:
    r"""Case weights that give every group the same base rate.

    A remedy applied before fitting (Berk 2019, secs. 6.4 and 7.3): weights
    under which each group has the same share of positive outcomes. With
    the pooled base rate as target these are the reweighing weights of
    Kamiran and Calders (2012).

    Parameters
    ----------
    y : sequence
        Outcomes, 0 or 1.
    grp : sequence
        Group of each case.
    target : float, optional
        The base rate every group is given, strictly between 0 and 1.
    ref : label, optional
        The group whose base rate is the target. With neither, the pooled
        base rate.
    w : sequence of float, optional
        Prior case weights, positive.
    pred, pred2 : sequence, optional
        0/1 forecasts of the model fitted without the weights and of the
        model refitted with them.

    Returns
    -------
    Record
        ``w`` (the weights), ``fac`` (by group: ``n``, ``base``, ``fpos``,
        ``fneg``, ``basew``, ``ess``, ``essr``), ``target``, ``tab`` and
        ``tab2`` (by group for ``pred`` and ``pred2``: ``n``, ``base``,
        ``use``, ``tpr``, ``fpr``, ``fnr``, ``ppv``, ``npv``, ``fpfn``;
        None when not given).

    Notes
    -----
    With prior weights :math:`w_i`, the base rate of group :math:`g` is
    :math:`p_g = \sum_{i \in g} w_i y_i / \sum_{i \in g} w_i` and the
    target :math:`p^*` the pooled rate, the rate of ``ref`` or ``target``.
    The weights are

    .. math::

        w_i^* = w_i \times \begin{cases} p^*/p_{g_i} & y_i = 1 \\
        (1 - p^*)/(1 - p_{g_i}) & y_i = 0, \end{cases}

    which leave each group's total weight unchanged and give it the base
    rate :math:`p^*`. With the pooled target the factor is
    :math:`\Pr(G = g)\Pr(Y = y)/\Pr(G = g, Y = y)` in sample shares.
    ``ess`` is Kish's effective sample size :math:`(\sum w_i^*)^2 / \sum
    w_i^{*2}` by group and ``essr`` its ratio to the same under the prior
    weights. The tables are computed on the cases as observed
    (unweighted). A group with base rate 0 or 1 is refused. No interval is
    given; the function does not fit a model or choose the target.

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Kamiran, F. and Calders, T. (2012). Data preprocessing techniques for
    classification without discrimination. Knowledge and Information
    Systems, 33(1), 1-33. doi:10.1007/s10115-011-0463-8

    Examples
    --------
    >>> r = eqbase(y=[1, 1, 0, 0, 0, 1, 0, 0], grp=["a"] * 4 + ["b"] * 4)
    >>> list(r)
    ['w', 'fac', 'target', 'tab', 'tab2']
    """
    return jcall("eqbase", y=y, grp=grp, target=target, ref=ref, w=w, pred=pred, pred2=pred2)


def eqthr(score: Any, y: Any = None, grp: Any = None, crit: Any = "fpr", target: Any = None,
          cut: Any = 0.5, ratio: Any = 1) -> Any:
    r"""Cut-offs by group for a common error rate or stated detention rates.

    A remedy applied after fitting: for each group the rule that flags the
    cases whose score exceeds a group cut, and those at the cut with a
    stated probability, so that the group's false positive rate
    (``crit="fpr"``), true positive rate (``"tpr"``, equality of
    opportunity, Hardt, Price and Srebro 2016) or share flagged (``"use"``,
    a quota such as the judges' detention rate for the group, Kleinberg et
    al. 2018) equals a target; or the randomised rules of least expected
    cost under equal opportunity (``"opp"``) or equalised odds
    (``"odds"``) over the convex hulls of the groups' ROC curves (Hardt,
    Price and Srebro 2016).

    Parameters
    ----------
    score : sequence of float
        The score of each case, higher meaning higher risk.
    y : sequence, optional
        Outcomes, 0 or 1; may be left out with ``crit="use"``.
    grp : sequence
        Group of each case.
    crit : {"fpr", "tpr", "use", "opp", "odds"}
        The rate made equal to the target, or equal opportunity /
        equalised odds at least cost (``target`` not used).
    target : float, sequence or mapping, optional
        One rate in [0, 1] for all groups, one per group (in the order of
        the sorted group labels), or a mapping from group label to rate.
        Left out: the pooled rate of the common rule ``score > cut``.
    cut : float
        The common cut of the default target and of ``tab0``.
    ratio : float
        Cost of a false negative relative to a false positive.

    Returns
    -------
    Record
        ``rule`` (by group: ``target``, ``cut``, ``q``; None for opp/odds),
        ``mix`` (opp/odds: by group and cut used, ``cut``, ``w``, ``fpr``,
        ``tpr``), ``p`` (each case's probability of being flagged), ``tab``
        and ``tab0`` (by group, for the rule and for the common cut:
        ``n``, ``base``, ``use``, ``tpr``, ``fpr``, ``fnr``, ``ppv``,
        ``npv``, ``fpfn``, ``fnn``, ``acc``, in expected counts), ``roc``
        (``group``, ``cut``, ``fpr``, ``tpr``, ``up``, ``low``), ``cost``
        (per case: ``con``, ``unc``, ``price``), ``crit``, ``cut``,
        ``ratio``.

    Notes
    -----
    In group :math:`g` the rule :math:`(t_g, q_g)` flags case :math:`i`
    with probability :math:`\pi_i = 1\{s_i > t_g\} + q_g 1\{s_i = t_g\}`,
    :math:`0 \le q_g < 1`. Along the path of such rules from "flag nobody"
    to "flag everybody" (distinct scores in decreasing order, linear in
    :math:`q` between them) the reference count :math:`R_g` (false
    positives, true positives or both) is non-decreasing; the rule chosen
    has :math:`R_g = \rho_g M_g` with :math:`M_g` the number of negatives,
    positives or cases of the group. Where several points qualify, the
    last is taken for ``"fpr"`` (most true positives at that rate) and the
    first for ``"tpr"`` (fewest false positives). Rates are expectations
    over the randomisation, computed exactly; no draw is made.

    With ``"odds"``, each group's achievable rates are the convex hull
    :math:`H_g` of its ROC points; the cost of a common point is
    :math:`N f + \lambda P (1 - t)`, the best :math:`t` is
    :math:`U(f) = \min_g U_g(f)` (upper hulls), and :math:`N f - \lambda P
    U(f)` is convex piecewise linear with breaks at hull vertices and
    crossings of two groups' hulls, all evaluated: the exact optimum of
    the linear programme of Hardt, Price and Srebro on the empirical
    hulls. With ``"opp"`` each group takes the least :math:`f_g` on its
    upper hull at a common :math:`t`, minimised over the hull vertices'
    ordinates. ``cost`` compares with each group's own least-cost cut.
    The score is not refitted; the rates are those of the cases given.

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
    supervised learning. Advances in Neural Information Processing Systems,
    29, 3315-3323.

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and
    Mullainathan, S. (2018). Human decisions and machine predictions. The
    Quarterly Journal of Economics, 133(1), 237-293. doi:10.1093/qje/qjx032

    Examples
    --------
    >>> r = eqthr([0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2], grp=["a"] * 4 + ["b"] * 4,
    ...           crit="use", target=[0.25, 0.5])
    >>> len(r["p"])
    8
    """
    return jcall("eqthr", score=score, y=y, grp=grp, crit=crit, target=target, cut=cut,
                 ratio=ratio)


def fairfr(score: Any, y: Any = None, grp: Any = None, crit: Any = "fpr", ratio: Any = 1,
           grid: Any = None) -> Any:
    r"""The accuracy and fairness trade-off of cut-offs by group, and five policies compared.

    For each tolerated gap :math:`\delta` between groups in a chosen rate
    (false positive rate, true positive rate or share flagged), the least
    expected cost per case, and the accuracy, that rules with one cut per
    group and a probability at the cut reach on the cases given, with the
    rules (Berk 2019, secs. 6.4 and 7.3).

    Parameters
    ----------
    score : sequence of float
        The score of each case, higher meaning higher risk.
    y : sequence
        Outcomes, 0 or 1.
    grp : sequence
        Group of each case.
    crit : {"fpr", "tpr", "use"}
        The rate whose gap between groups is constrained.
    ratio : float
        Cost of a false negative relative to a false positive, positive.
    grid : sequence of float, optional
        Tolerated gaps in [0, 1]; by default 11 equally spaced from 0 to
        the gap of the unconstrained rules, which is always added.

    Returns
    -------
    Record
        ``front`` (by gap: ``delta``, ``gap``, ``loss``, ``acc``, ``unc``),
        ``rule`` (by gap and group: ``delta``, ``group``, ``cut``, ``q``,
        ``rate``, ``use``, ``tpr``, ``fpr``, ``ppv``), ``pol`` (by policy
        and group: ``use``, ``tpr``, ``fpr``, ``ppv``), ``tot`` (by policy:
        ``loss``, ``diff`` against ``maxutil``), ``crit``, ``ratio``. The
        policies (Barocas, Hardt and Narayanan 2023, ch. 3): ``maxutil``
        (each group's least-cost cut), ``single`` (one cut), ``parity``
        (equal shares flagged, one cut per group with a probability at the
        cut), ``opp`` and ``odds`` (as :func:`eqthr`); None when a group
        lacks an outcome.

    Notes
    -----
    A rule flags case :math:`i` of group :math:`g` with probability
    :math:`\pi_i = 1\{s_i > t_g\} + q_g 1\{s_i = t_g\}` (as in
    :func:`eqthr`). For each :math:`\delta`

    .. math::

        L(\delta) = \min_{(t_g, q_g)} \frac{FP + \lambda FN}{n}
        \quad \text{s.t.} \quad \max_g r_g - \min_g r_g \le \delta,

    with :math:`\lambda` = ``ratio`` and expected counts
    :math:`FP = \sum_i \pi_i (1 - y_i)`, :math:`FN = \sum_i (1 - \pi_i)
    y_i`. The constraint holds when every rate lies in a window
    :math:`[a, a + \delta]`; for fixed :math:`a` the problem separates by
    group, each group's least cost over a window is at a vertex of its
    path of rules or at the window's ends, and as a function of :math:`a`
    the total is piecewise concave, so searching the values of :math:`a`
    where a vertex rate equals :math:`a` or :math:`a + \delta` gives the
    exact minimum over this class of rules, in :math:`O(V^2)` per
    :math:`\delta` for :math:`V` distinct scores. Ties: smallest
    :math:`a`, then the rule flagging fewest. Mixtures of two cuts per
    group (the convex hull of the ROC curve) and constraints on two rates
    at once (equalised odds) are not searched. The costs are those of the
    cases given: optimistic on the cases used to choose the rules.

    References
    ----------
    Berk, R. (2019). Machine Learning Risk Assessments in Criminal Justice
    Settings. Springer. doi:10.1007/978-3-030-02272-3

    Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
    supervised learning. Advances in Neural Information Processing Systems,
    29, 3315-3323.

    Examples
    --------
    >>> r = fairfr([4, 3, 2, 1, 4, 3, 2, 1], [1, 1, 0, 0, 1, 0, 0, 0],
    ...            ["a"] * 4 + ["b"] * 4, crit="use")
    >>> list(r)
    ['front', 'rule', 'pol', 'tot', 'crit', 'ratio']
    """
    return jcall("fairfr", score=score, y=y, grp=grp, crit=crit, ratio=ratio, grid=grid)


def rskslm(x: Any, y: Any, size: Any = 5, cmax: Any = 5, imax: Any = 10, c0: Any = 1e-6,
           loss: Any = "logistic", wpos: Any = 1, exact: Any = None, maxenum: Any = 2e5,
           fold: Any = None) -> Any:
    r"""Integer risk scores (the RiskSLIM and SLIM objectives).

    Small integer points for each predictor and an integer intercept, at
    most ``size`` non-zero, minimising the mean logistic loss (risks are
    the logistic function of the total; Ustun and Rudin 2019) or SLIM's
    weighted 0-1 loss (Zeng, Ustun and Rudin 2017) plus ``c0`` per non-zero
    point. Exact by enumeration when the lattice has at most ``maxenum``
    candidates; otherwise a heuristic with a certified lower bound and gap.

    Parameters
    ----------
    x : list of rows, or mapping of columns
        The predictors; a mapping keeps its column names, rows are named
        x1, x2, ...
    y : sequence
        Outcomes, 0 or 1, both present.
    size, cmax, imax : int
        The most non-zero points, the largest absolute point and the
        largest absolute intercept.
    c0 : float
        Charge per non-zero point, at least 0.
    loss : {"logistic", "01"}
    wpos : float
        Weight of a case with y = 1 (1 for y = 0).
    exact : bool, optional
        True to enumerate, False for the heuristic; by default enumerate
        when there are at most ``maxenum`` candidates.
    maxenum : float
    fold : sequence of int, optional
        Fold of each case (1 to K, each used, K >= 2) for held-out scores.

    Returns
    -------
    Record
        ``points``, ``tab`` (``score``, ``n``, ``events``, ``obs``,
        ``risk``), ``loss``, ``obj``, ``nnz``, ``lower``, ``gap``, ``mthd``
        ("enum" or "heuristic"), ``ncand``, ``auc``, ``ece``, ``cv``
        (``auc``, ``ece``, ``z``; None without ``fold``).

    Notes
    -----
    With :math:`m_i = 2y_i - 1`, :math:`z_i = b + x_i^\top\lambda`,
    :math:`b \in \{-B..B\}`, :math:`\lambda_j \in \{-C..C\}`,
    :math:`\lVert\lambda\rVert_0 \le k`, the problem is

    .. math::

        \min \frac{1}{n}\sum_i w_i \ell(m_i z_i) + c_0 \lVert\lambda\rVert_0,

    :math:`\ell(v) = \log(1 + e^{-v})` or :math:`1\{v \le 0\}` (a score of
    0 is an error, as in SLIM). The enumeration covers
    :math:`N = (2B+1)\sum_{s \le k}\binom{d}{s}(2C)^s` candidates (ties
    within 1e-12 relative to the least sum of absolute values, then the
    first). The heuristic: the box-constrained continuous relaxation by
    coordinate descent with halved Newton steps, the k largest rounded to
    the nearest integer, then discrete coordinate descent; for the
    logistic loss its lower bound is the linearisation
    :math:`f(\tilde\beta) + \sum_j \min_{|u_j| \le h_j} \nabla_j
    f(\tilde\beta)(u_j - \tilde\beta_j)`, valid by convexity, and ``gap``
    is :math:`(\mathrm{obj} - L)/\mathrm{obj}`. It is not the lattice
    cutting-plane algorithm nor an integer program; heuristic results are
    not certified optimal. ``auc`` (ties one half) and ``ece``
    (:math:`n^{-1}\sum_i |p_i - \bar y_{z_i}|`) are unweighted.

    References
    ----------
    Ustun, B. and Rudin, C. (2019). Learning optimized risk scores. Journal
    of Machine Learning Research, 20(150), 1-75.

    Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
    models for recidivism prediction. Journal of the Royal Statistical
    Society, Series A, 180(3), 689-722. doi:10.1111/rssa.12227

    Examples
    --------
    >>> x = [[1, 1], [1, 1], [1, 0], [1, 0], [0, 1], [0, 1], [0, 0], [0, 0],
    ...      [1, 1], [0, 0], [1, 0], [0, 1]]
    >>> r = rskslm(x, [1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1], size=2, cmax=2, imax=3, c0=0.01)
    >>> r["mthd"]
    'enum'
    """
    return jcall("rskslm", x=x, y=y, size=size, cmax=cmax, imax=imax, c0=c0, loss=loss, wpos=wpos,
                 exact=exact, maxenum=maxenum, fold=fold)


def optbs(fit: Any, perf: Any, data: Any, nboot: int = 200, seed: Any = None) -> Any:
    r"""Bootstrap internal validation: optimism-corrected performance.

    Runs in Python (the fitting procedure is a Python function), not
    through the library: the resample draws come from :mod:`random`
    seeded with ``seed`` and differ from R's.

    Parameters
    ----------
    fit : callable
        ``fit(data)`` returns a model.
    perf : callable
        ``perf(model, data)`` returns a number or a mapping of measure name
        to number, the same measures every time.
    data : sequence of rows, or an object with ``iloc`` (a pandas data
        frame) or ``take`` (a NumPy array)
        The cases, one per row.
    nboot : int
        Number of resamples, at least 1.
    seed : int, optional
        Seed of the resample draws.

    Returns
    -------
    dict
        ``perf`` (a list of dicts: ``measure``, ``app``, ``opt``, ``corr``,
        ``se``), ``rep`` (the optimism of each resample, None for one that
        failed), ``nok``, ``nboot``.

    Notes
    -----
    With apparent performance :math:`A = P(M(D), D)` and, for resamples
    :math:`D_b^*` of the n cases drawn with replacement and
    :math:`M_b = M(D_b^*)`,

    .. math::

        O_b = P(M_b, D_b^*) - P(M_b, D), \quad \hat O = \frac{1}{B'}
        \sum_b O_b, \quad \hat\theta = A - \hat O

    over the :math:`B'` resamples in which ``fit`` and ``perf`` succeeded
    with finite values (Efron 1983; Harrell, Lee and Mark 1996). ``se`` is
    the Monte Carlo standard error :math:`s_O/\sqrt{B'}`, not a standard
    error of :math:`\hat\theta`. Every data-driven step must be inside
    ``fit``. Not given: .632/.632+ estimators, intervals.

    References
    ----------
    Efron, B. (1983). Estimating the error rate of a prediction rule:
    improvement on cross-validation. Journal of the American Statistical
    Association, 78(382), 316-331. doi:10.1080/01621459.1983.10477973

    Harrell, F. E., Lee, K. L. and Mark, D. B. (1996). Multivariable
    prognostic models: issues in developing models, evaluating assumptions
    and adequacy, and measuring and reducing errors. Statistics in
    Medicine, 15(4), 361-387.

    Examples
    --------
    >>> ys = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3]
    >>> r = optbs(lambda d: sum(d) / len(d),
    ...           lambda m, d: sum((v - m) ** 2 for v in d) / len(d), ys, nboot=20, seed=1)
    >>> r["nok"]
    20
    """
    import math
    import random

    if not callable(fit):
        raise ValueError("optbs: `fit` must be a function of a data set.")
    if not callable(perf):
        raise ValueError("optbs: `perf` must be a function of a model and a data set.")
    if isinstance(nboot, bool) or not isinstance(nboot, (int, float)) or nboot != int(nboot) or nboot < 1:
        raise ValueError("optbs: `nboot` must be a whole number, at least 1.")
    n = len(data)
    if n == 0:
        raise ValueError("optbs: `data` must hold at least one case.")

    def take(ix: list) -> Any:
        if hasattr(data, "iloc"):
            return data.iloc[ix]
        if hasattr(data, "take"):
            return data.take(ix, axis=0)
        return [data[i] for i in ix]

    def val(v: Any, names: Any) -> dict:
        d = dict(v) if isinstance(v, dict) else {"perf": v}
        ok = all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)
                 for x in d.values())
        if not d or not ok or (names is not None and list(d) != names):
            raise ValueError("optbs: `perf` must return finite numbers, the same number each time.")
        return {k: float(x) for k, x in d.items()}

    app = val(perf(fit(data), data), None)
    names = list(app)
    rng = random.Random(seed)
    rep = []
    for _ in range(int(nboot)):
        ix = [rng.randrange(n) for _ in range(n)]
        db = take(ix)
        try:
            m = fit(db)
            a, b = val(perf(m, db), names), val(perf(m, data), names)
            rep.append([a[k] - b[k] for k in names])
        except Exception:  # note: a failed resample is dropped and counted, as in R
            rep.append(None)
    ok = [r for r in rep if r is not None]
    if not ok:
        raise ValueError("optbs: `fit` or `perf` failed in every resample.")
    out = []
    for j, k in enumerate(names):
        v = [r[j] for r in ok]
        o = sum(v) / len(v)
        sd = math.sqrt(sum((x - o) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else float("nan")
        out.append({"measure": k, "app": app[k], "opt": o, "corr": app[k] - o,
                    "se": sd / math.sqrt(len(v))})
    return {"perf": out, "rep": rep, "nok": len(ok), "nboot": int(nboot)}


def tripod(ans: Any = None, type: Any = "D") -> Any:
    r"""The TRIPOD checklist for a risk tool.

    Lists the 37 items of the TRIPOD statement (Collins et al. 2015) that
    apply to a development study (``"D"``), a validation study (``"V"``) or
    both (``"DV"``), records where each is reported, and lists those not
    reported. It does not judge whether an item is reported adequately.

    Parameters
    ----------
    ans : mapping, optional
        Item identifier ("1" to "22", some as "3a", "3b"; case ignored) to
        where it is reported (text; True for "yes"; None, "" or False for
        not reported).
    type : {"D", "V", "DV"}

    Returns
    -------
    Record
        ``tab`` (``item``, ``section``, ``topic``, ``study``, ``need``,
        ``where``, ``done``), ``miss`` (items needed and not reported),
        ``type``.

    Notes
    -----
    Items 10a, 10b, 14a, 14b, 15a, 15b are for development only, 10c,
    10e, 12, 13c, 17, 19a for validation only; the rest for both, so 31
    items are needed for D or V and 37 for DV. Topics are paraphrased; the
    statement's wording governs. Extensions of the statement (clustered
    data, machine learning, the 2024 update) are not covered.

    References
    ----------
    Collins, G. S., Reitsma, J. B., Altman, D. G. and Moons, K. G. M.
    (2015). Transparent reporting of a multivariable prediction model for
    individual prognosis or diagnosis (TRIPOD): the TRIPOD statement.
    Annals of Internal Medicine, 162(1), 55-63. doi:10.7326/M14-0697

    Examples
    --------
    >>> r = tripod({"1": "title", "16": "Table 2"})
    >>> r["type"]
    'D'
    """
    return jcall("tripod", ans=ans, type=type)
