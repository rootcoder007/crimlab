# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Learners and risk tools of crimlab 0.1.0 (work package 2)."""

from typing import Any

from ._j import jcall


def cnfprd(pcal: Any, ycal: Any, pnew: Any, level: Any = 0.9, grp: Any = None, newgrp: Any = None,
           fold: Any = None, bycls: Any = False, ynew: Any = None, lev: Any = None) -> Any:
    r"""Conformal prediction intervals and sets for risk forecasts.

    The arguments and the result are those of R's ``cnfprd()`` (see its
    help page), except that class probabilities are a matrix (a list of
    rows) whose class labels are given in ``lev``, one per column.


    .. rdoc begin

    Parameters
    ----------
    pcal
        The forecasts at the calibration rows: a numeric vector (numeric outcome), or a
        numeric matrix of class probabilities with one column per class named by its
        class (categorical outcome). With ``fold``, the out-of-fold forecasts (each
        row's forecast by the model fitted without its fold).
    ycal
        The outcomes at the calibration rows: numbers, or classes (factor, text or
        numbers) among the column names of ``pcal``.
    pnew
        The forecasts at the new rows: a numeric vector, or a matrix with the columns
        of ``pcal``. With ``fold``, a matrix with one column per fold, column ``k`` the
        forecasts of the model fitted without fold ``k``.
    level
        The coverage asked for, :math:`1 - \alpha`: one number strictly between 0 and 1.
        Default ``0.9``.
    grp
        ``NULL`` (one group, ``all``), or the group of each calibration row (Mondrian
        conformal): a vector without missing values.
    newgrp
        The group of each new row, among those of ``grp``; needed with ``grp``.
    fold
        ``NULL`` for split conformal, or the fold of each calibration row, whole
        numbers 1 to K (CV+, numeric outcome only).
    bycls
        For a categorical outcome, ``TRUE`` to calibrate each class on its own rows
        (class-conditional coverage); ``FALSE``, one threshold. Default ``FALSE``.
    ynew
        ``NULL``, or the outcomes of the new rows, to report the coverage achieved
        (overall and by group).

    Returns
    -------
    An object of class ``cnfprd``, a list: ``type`` (``"split"`` or ``"cvplus"``);
    ``task`` (``"numeric"`` or ``"class"``); for a numeric outcome ``lo``, ``hi`` and
    ``fit`` (the interval and the forecast at each new row); for classes ``set``, a
    logical matrix (new rows by classes), and ``size``, the number of classes in each
    set; ``q``, the score threshold :math:`R_{(k)}` by group (split; by group and class
    with ``bycls``, a matrix); ``ncal``, the calibration rows by group; ``grp``, the
    group of each new row; ``level``; and with ``ynew``, ``cover``, a data frame of the
    share of new rows covered, overall and by group (``group``, ``n``, ``cover``), and
    ``hit``, whether each new row was covered, and for a numeric outcome ``ynew``.
    ``print()`` and ``plot()`` return the object invisibly; ``plot()`` draws the
    intervals of the new rows ordered by forecast (the true values marked when ``ynew``
    is given), or the bar chart of set sizes.

    .. rdoc end

    Notes
    -----
    Scores :math:`R_i = |Y_i - \hat\mu(X_i)|` (numeric outcome) or
    :math:`R_i = 1 - \hat\pi_{Y_i}(X_i)` (classes) on the calibration rows;
    with :math:`k = \lceil (n + 1)(1 - \alpha) \rceil` (guard
    :math:`10^{-9}`) the split interval is
    :math:`\hat\mu(x) \pm R_{(k)}` and the set
    :math:`\{c : 1 - \hat\pi_c(x) \le R_{(k)}\}`, with
    :math:`R_{(k)} = \infty` when :math:`k > n`. Under exchangeability
    :math:`P(Y \in C(X)) \ge 1 - \alpha` (Lei et al. 2018). CV+ (``fold``,
    ``pnew`` one column per fold) takes the
    :math:`\lfloor \alpha (n + 1) \rfloor`-th smallest of
    :math:`\hat\mu_{-k(i)}(x) - R_i` and the
    :math:`\lceil (1 - \alpha)(n + 1) \rceil`-th smallest of
    :math:`\hat\mu_{-k(i)}(x) + R_i` (Barber et al. 2021). With ``grp``
    and ``newgrp`` (Mondrian) all of this is within the group of the new
    row; ``bycls`` calibrates each class on its own rows.


    .. rdoc begin

    From the R help page:

    **Notation**

    Calibration rows :math:`i = 1, \dots, n` with outcome :math:`Y_i` and forecast
    :math:`\hat\mu(X_i)` (numeric) or class probabilities :math:`\hat\pi_c(X_i)`; new
    rows :math:`j`. The nonconformity score is

    .. math::

       R_i = |Y_i - \hat\mu(X_i)|

    for a numeric outcome and

    .. math::

       R_i = 1 - \hat\pi_{Y_i}(X_i)

    for classes (the least-ambiguous set-valued score of Sadinle, Lei and Wasserman
    2019). With groups, every quantity below is computed within the group :math:`g` of
    the new row from the :math:`n_g` calibration rows of that group (with
    ``bycls = TRUE``, within each candidate class).

    **Split conformal**

    With :math:`k = \lceil (n + 1)(1 - \alpha) \rceil` and :math:`R_{(k)}` the :math:`k`-th
    smallest score (:math:`+\infty` when :math:`k > n`),

    .. math::

       C(x) = [\hat\mu(x) - R_{(k)}, \hat\mu(x) + R_{(k)}]

    for a numeric outcome and

    .. math::

       C(x) = \{c : 1 - \hat\pi_c(x) \le R_{(k)}\}

    for classes. If the scores of the calibration rows and of the new row are
    exchangeable, :math:`P(Y \in C(X)) \ge 1 - \alpha`, and, without ties among the scores,
    below :math:`1 - \alpha + 1/(n + 1)` (Vovk, Gammerman and Shafer 2005; Lei et al. 2018,
    Theorem 2.2). The ceiling is taken of :math:`(n + 1)(1 - \alpha) - 10^{-9}`, so that a
    product such as :math:`10 \times 0.7`, which floating point makes slightly larger
    than 7, is not rounded up to 8. The guarantee as computed is therefore
    :math:`k/(n + 1) \ge 1 - \alpha - 10^{-9}/(n + 1)`: it equals :math:`1 - \alpha` unless
    :math:`(n + 1)(1 - \alpha)` lies within :math:`10^{-9}` above a whole number.

    **CV+**

    With folds :math:`k(i)`, :math:`\hat\mu_{-k}` the model fitted without fold
    :math:`k` and :math:`R_i = |Y_i - \hat\mu_{-k(i)}(X_i)|`, the interval at :math:`x` is

    .. math::

       \left[ q^-\{\hat\mu_{-k(i)}(x) - R_i\},\; q^+\{\hat\mu_{-k(i)}(x) + R_i\} \right]

    where :math:`q^-` is the :math:`\lfloor \alpha (n + 1) \rfloor`-th smallest of the
    :math:`n` values (:math:`-\infty` when that is 0) and :math:`q^+` the
    :math:`\lceil (1 - \alpha)(n + 1) \rceil`-th smallest (:math:`+\infty` past :math:`n`),
    with the same guard of :math:`10^{-9}`. Its coverage is at least
    :math:`1 - 2\alpha - \sqrt{2/n}` for any learner (Barber et al. 2021, Theorem 4); in
    practice it is close to :math:`1 - \alpha`. ``fit`` is the mean of the fold forecasts
    at each new row.

    **Algorithm**

    A sort of the scores of each group, :math:`O(n \log n)`; for CV+, two sorts of
    :math:`n_g` values per new row, :math:`O(m n \log n)`. Nothing is refitted here: the
    learner is fitted by the caller (see the examples).

    **Assumptions and failure cases**

    Exchangeability of calibration and new rows (within each group for Mondrian
    conformal). The guarantee is marginal over the draw of the data: it says nothing
    about coverage at one given :math:`x`, and it fails when the new rows come from a
    different population or period (drift) than the calibration rows. A group with
    fewer than :math:`1/\alpha - 1` calibration rows gets an infinite interval (every
    class, for sets). A group of ``newgrp`` absent from ``grp`` is refused. Ties among
    scores keep the lower bound. An empty set of classes can occur (no class probable
    enough) and is returned as such. Adaptive (APS/RAPS) scores, conformalised quantile
    regression and CV+ for classes are not done.

    **Relation to other software**

    For the same forecasts and scores, the split and CV+ intervals are those of MAPIE
    (``method = "base"`` and ``"plus"``) and the split ones those of
    ``conformalInference::conformal.pred.split()``.

    **References**

    Vovk, V., Gammerman, A. and Shafer, G. (2005). *Algorithmic Learning in a Random
    World*. Springer, New York.

    Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J. and Wasserman, L. (2018).
    Distribution-free predictive inference for regression. *Journal of the American
    Statistical Association*, 113(523), 1094-1111.
    `https://doi.org/10.1080/01621459.2017.1307116
    <https://doi.org/10.1080/01621459.2017.1307116>`__

    Barber, R. F., Candes, E. J., Ramdas, A. and Tibshirani, R. J. (2021). Predictive
    inference with the jackknife+. *The Annals of Statistics*, 49(1), 486-507.
    `https://doi.org/10.1214/20-AOS1965 <https://doi.org/10.1214/20-AOS1965>`__

    Sadinle, M., Lei, J. and Wasserman, L. (2019). Least ambiguous set-valued
    classifiers with bounded error levels. *Journal of the American Statistical
    Association*, 114(525), 223-234. `https://doi.org/10.1080/01621459.2017.1395341
    <https://doi.org/10.1080/01621459.2017.1395341>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 1 and 9. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    Examples
    --------
    >>> cnfprd(pcal=[0] * 9, ycal=list(range(1, 10)), pnew=[0, 5], level=0.8)["hi"]
    [8.0, 13.0]
    """
    return jcall("cnfprd", pcal=pcal, ycal=ycal, pnew=pnew, level=level, grp=grp, newgrp=newgrp, fold=fold,
                 bycls=bycls, ynew=ynew, lev=lev)


def rcalib(score: Any, y: Any, newscore: Any = None, method: Any = "platt", link: Any = "logit", w: Any = None,
           ynew: Any = None) -> Any:
    r"""Recalibrate a risk score: logistic (Platt), isotonic or beta.

    The arguments and the result are those of R's ``rcalib()`` (see its
    help page).


    .. rdoc begin

    Parameters
    ----------
    score
        The scores of the calibration rows: finite numbers; probabilities strictly
        between 0 and 1 for ``method = "beta"`` and for ``link = "logit"``.
    y
        The outcomes of the calibration rows: 0 or 1 (or ``FALSE`` and ``TRUE``), both
        present.
    newscore
        ``NULL``, or scores of new rows to recalibrate.
    method
        ``"platt"``, ``"isotonic"`` or ``"beta"``.
    link
        For ``"platt"``: ``"logit"`` to regress on the logit of the score (a
        probability), ``"identity"`` on the score itself (any numbers, such as a points
        total).
    w
        ``NULL``, or case weights of the calibration rows, none negative.
    ynew
        ``NULL``, or the outcomes of the new rows, for the calibration before and after
        on them.

    Returns
    -------
    An object of class ``rcalib``, a list: ``method``, ``link``; ``coef`` (``a``, ``b``
    for Platt; ``c``, ``a``, ``b`` for beta; for isotonic ``NULL``); ``knots``, for
    isotonic a data frame of the blocks (``lo``, the smallest score of the block,
    ``prob``, its value, ``n``, its rows); ``prob``, the recalibrated probabilities of
    the calibration rows; ``pnew``, those of ``newscore``; ``fit``, a data frame of the
    measures (``rows``, ``when``, ``brier``, ``logloss``, ``cint``, ``cslope``) before
    and after, on the calibration rows and with ``ynew`` on the new rows; ``score``,
    ``y`` and ``w`` of the calibration rows. ``predict()`` returns the recalibrated
    probabilities of new scores; ``print()`` and ``plot()`` (the reliability diagram
    before and after, observed rate against mean forecast in equal-count bins, with the
    diagonal) return the object invisibly.

    .. rdoc end

    Notes
    -----
    Platt: :math:`\hat g(s) = 1 / (1 + \exp\{-(a + b\,h(s))\})` with
    :math:`h` the logit or the identity; beta:
    :math:`\hat g(s) = 1 / (1 + \exp\{-(c + a \log s - b \log(1 - s))\})`
    with a term of negative coefficient dropped and the model refitted
    (Kull et al. 2017); both by weighted maximum likelihood. Isotonic: pool
    adjacent violators over the distinct scores, a step function at new
    scores. Brier score, log loss and the calibration intercept and slope
    (logistic regression of :math:`y` on :math:`\operatorname{logit} p`)
    before and after.


    .. rdoc begin

    From the R help page:

    **Notation**

    Calibration rows :math:`i = 1, \dots, n` with score :math:`s_i`, outcome
    :math:`y_i \in \{0, 1\}` and weight :math:`w_i` (1 by default). The map :math:`\hat g`
    gives the recalibrated probability :math:`\hat g(s)`; it estimates
    :math:`g(s) = P(Y = 1 \mid S = s)`.

    **Logistic (Platt) scaling**

    .. math::

       \hat g(s) = \frac{1}{1 + \exp\{-(a + b\, h(s))\}}

    with :math:`h(s) = \log\{s/(1 - s)\}` (``link = "logit"``) or :math:`h(s) = s`, and
    :math:`(a, b)` the weighted maximum likelihood estimates of the logistic regression
    of :math:`y` on :math:`h(s)` (Platt 2000). Platt's adjustment of the 0/1 targets is
    not applied.

    **Beta calibration**

    .. math::

       \hat g(s) = \frac{1}{1 + \exp\{-(c + a \log s - b \log(1 - s))\}}

    fitted by weighted maximum likelihood (Kull, Silva Filho and Flach 2017). The map
    is monotone when :math:`a, b \ge 0`: as in their software, when the fit gives
    :math:`a < 0`, the model is refitted without :math:`\log s` (:math:`a = 0`); then, when
    :math:`b < 0`, without :math:`\log(1 - s)` (:math:`b = 0`). With :math:`a = b` it is
    logistic scaling on the logit.

    **Isotonic regression**

    :math:`\hat g` is the non-decreasing step function minimising
    :math:`\sum_i w_i \{y_i - g(s_i)\}^2` (Zadrozny and Elkan 2002), computed by pool
    adjacent violators over the distinct scores in increasing order (rows with equal
    scores form one block, of their weighted mean): adjacent blocks whose means do not
    increase are merged into one of their weighted mean until every block's mean is
    above the one before (Ayer et al. 1955). A new score takes the value of the block
    of the largest calibration score at or below it, and that of the first block below
    the smallest (a step function, not an interpolation; scikit-learn interpolates
    linearly between blocks).

    **Measures of calibration**

    With forecast :math:`p_i`: Brier score :math:`\sum_i w_i (y_i - p_i)^2 / \sum_i w_i`; log
    loss :math:`-\sum_i w_i \{y_i \log p_i + (1 - y_i) \log(1 - p_i)\} / \sum_i w_i`, with
    :math:`p_i` clipped to :math:`[10^{-15}, 1 - 10^{-15}]`; calibration intercept and
    slope, the coefficients of the weighted logistic regression of :math:`y` on
    :math:`\mathrm{logit}(p_i)` (Cox 1958; slope 1 and intercept 0 for a calibrated
    forecast). These are computed for the score itself only when it lies from 0 to 1
    (else ``NA``), with the same clipping for the logit. On the calibration rows the
    values after recalibration are optimistic (the map was fitted to them); those on
    new rows (``ynew``) are not.

    **Algorithm**

    Logistic and beta: iteratively reweighted least squares (``stats::glm.fit()``,
    tolerance :math:`10^{-10}`, at most 100 steps); a fit that does not converge, or
    separated outcomes (for Platt: every 0 at or below every 1 in h(s), or above; for
    beta: a linear predictor beyond 30 in absolute value), is refused. Isotonic: one
    pass with a stack of blocks, :math:`O(n \log n)` for the sort.

    **Assumptions and failure cases**

    The calibration rows come from the population where the probabilities will be used;
    a map fitted in one period or place need not hold in another. Logistic scaling
    assumes the logit of the true probability is linear in :math:`h(s)`; beta
    calibration that it is linear in :math:`\log s` and :math:`\log(1 - s)`; isotonic
    regression only that it is non-decreasing in the score, but it needs more rows and
    gives ties (steps). Recalibration does not change how well the score ranks cases
    (the AUC) except through ties made by isotonic steps. It is not done by group: fit
    one map per group to calibrate within groups.

    **References**

    Platt, J. C. (2000). Probabilistic outputs for support vector machines and
    comparisons to regularized likelihood methods. In Smola, A. J., Bartlett, P.,
    Schoelkopf, B. and Schuurmans, D. (eds.), *Advances in Large Margin Classifiers*,
    61-74. MIT Press, Cambridge, MA.

    Zadrozny, B. and Elkan, C. (2002). Transforming classifier scores into accurate
    multiclass probability estimates. *Proceedings of the Eighth ACM SIGKDD
    International Conference on Knowledge Discovery and Data Mining*, 694-699.
    `https://doi.org/10.1145/775047.775151 <https://doi.org/10.1145/775047.775151>`__

    Kull, M., Silva Filho, T. and Flach, P. (2017). Beta calibration: a well-founded
    and easily implemented improvement on logistic calibration for binary classifiers.
    *Proceedings of the 20th International Conference on Artificial Intelligence and
    Statistics*, PMLR 54, 623-631.

    Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E. (1955). An
    empirical distribution function for sampling with incomplete information. *The
    Annals of Mathematical Statistics*, 26(4), 641-647.
    `https://doi.org/10.1214/aoms/1177728423
    <https://doi.org/10.1214/aoms/1177728423>`__

    Cox, D. R. (1958). Two further applications of a model for binary regression.
    *Biometrika*, 45(3/4), 562-565. `https://doi.org/10.2307/2333203
    <https://doi.org/10.2307/2333203>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 9, pp. 325-332. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    Examples
    --------
    >>> rcalib(score=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6], y=[0, 1, 0, 0, 1, 1], method="isotonic")["knots"]["n"]
    [1.0, 3.0, 2.0]
    """
    return jcall("rcalib", score=score, y=y, newscore=newscore, method=method, link=link, w=w, ynew=ynew)
