# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Survey estimation from replicate weights, regression and standardised
rates under a design, and panel attrition, through clab_jrun()
(cli/jsvyr.inc): the functions of R of the same names, as in ``_j``."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def svyrep(y: Any, w: Any, rep: Any = None, stat: Any = "mean", den: Any = None,
           by: Any = None, ref: Any = None, type: Any = "boot", mean: Any = 1, fay: Any = 0,
           scale: Any = None, rscales: Any = None, strata: Any = None, psu: Any = None,
           id: Any = None, key: Any = None, ctr: Any = "est", q: Any = 0.5, ci: Any = "t",
           df: Any = None, level: Any = 0.95, narm: Any = False, cvlo: Any = 16.6,
           cvhi: Any = 33.3, nmin: Any = 10, dmin: Any = 50) -> Any:
    r"""Survey estimates and variances from replicate weights.

    The arguments and the result are those of R's ``svyrep()``: see its help
    page. ``rep`` is a list of rows (one per respondent) or a dict of columns
    (one per replicate; with ``id``, one of them the identifiers).


    .. rdoc begin

    Parameters
    ----------
    y
        The analysis variable: numbers, one per respondent (0 or 1 for ``"prop"``).
    w
        The sampling weights: finite numbers from 0.
    rep
        ``NULL`` (the default: the jackknife built from ``strata`` and ``psu``) or the
        replicate weights: a numeric matrix or data frame, one row per respondent and
        one column per replicate, holding whole weights (not factors of ``w``).
    stat
        ``"mean"``, ``"total"``, ``"prop"``, ``"ratio"`` or ``"quantile"`` (default
        ``"mean"``).
    den
        For ``"ratio"``, the denominator variable.
    by
        ``NULL`` (the default: one domain, the whole sample) or the domain of each
        respondent: labels.
    ref
        The reference domain of the comparisons: a label or a position; the first by
        default.
    type
        How ``rep`` was made: ``"boot"`` (bootstrap or mean bootstrap), ``"brr"``,
        ``"fay"``, ``"jk1"``, ``"jkn"`` or ``"other"`` (default ``"boot"``).
    mean
        For ``"boot"``, the number of bootstrap samples averaged into each replicate
        weight: one number from 1 (default 1).
    fay
        For ``"fay"``, Fay's coefficient: one number from 0, below 1 (default 0).
    scale
        For ``"other"``, the factor :math:`c`: one positive number.
    rscales
        For ``"jkn"`` and ``"other"``, the factor :math:`s_r` of each replicate:
        numbers from 0, one per column of ``rep``.
    strata
        Without ``rep``: the stratum and the first-stage unit of each respondent
        (labels; ``NULL`` for one stratum, or each respondent a unit), from which the
        stratified jackknife is built.
    psu
        Without ``rep``: the stratum and the first-stage unit of each respondent
        (labels; ``NULL`` for one stratum, or each respondent a unit), from which the
        stratified jackknife is built.
    id
        ``NULL`` (the default: the rows of ``rep`` are in the order of ``y``) or the
        identifier of each respondent (labels, none missing or repeated), by which the
        rows of the data frame ``rep`` are matched.
    key
        With ``id``: the name of the identifier column of ``rep``; its first column by
        default.
    ctr
        The centre of the squares: ``"est"``, the estimate, or ``"mean"``, the mean of
        the replicate estimates (default ``"est"``).
    q
        For ``"quantile"``, the share: one number strictly between 0 and 1 (default
        0.5).
    ci
        The interval: ``"t"``, or ``"logit"`` (for ``"prop"`` only). Default ``"t"``.
    df
        ``NULL`` (the default: the degrees of freedom of the design, as stated above)
        or the degrees of freedom: one number from 1.
    level
        The confidence level of the intervals: one number strictly between 0 and 1
        (default 0.95).
    narm
        ``TRUE`` to drop the rows with a missing ``y``, ``den`` or ``by`` (default
        ``FALSE``).
    cvlo
        The thresholds of ``qual``, as in ``svyqual()``: the coefficients of variation
        (percent) up to which an estimate is acceptable and marginal, and the fewest
        unweighted observations in ``n`` and in ``d`` (defaults 16.6, 33.3, 10 and 50).
    cvhi
        The thresholds of ``qual``, as in ``svyqual()``: the coefficients of variation
        (percent) up to which an estimate is acceptable and marginal, and the fewest
        unweighted observations in ``n`` and in ``d`` (defaults 16.6, 33.3, 10 and 50).
    nmin
        The thresholds of ``qual``, as in ``svyqual()``: the coefficients of variation
        (percent) up to which an estimate is acceptable and marginal, and the fewest
        unweighted observations in ``n`` and in ``d`` (defaults 16.6, 33.3, 10 and 50).
    dmin
        The thresholds of ``qual``, as in ``svyqual()``: the coefficients of variation
        (percent) up to which an estimate is acceptable and marginal, and the fewest
        unweighted observations in ``n`` and in ``d`` (defaults 16.6, 33.3, 10 and 50).

    Returns
    -------
    An object of class ``svyrep``, a list: ``est``, one row per domain (``dom``,
    ``est``, ``se``, ``lo``, ``hi``, ``cv`` the coefficient of variation in percent,
    ``n`` and ``d`` the unweighted counts behind the numerator and the denominator,
    ``df``, ``nrep`` the replicates used, ``qual`` the grade of ``svyqual()``);
    ``cmp``, each domain against the reference (``dom``, ``diff``, ``se``, ``stat``,
    ``p``, and ``ratio``, ``rlo``, ``rhi``; ``NULL`` without ``by``); ``des``, one row
    (``type``, ``nrep`` the replicates given or built, ``ctr``, ``mean``, ``fay``,
    ``scale`` the factor :math:`c` at all replicates); ``stat``; ``level``; ``nna``,
    the rows dropped as missing; and ``note``, text on the factor used (empty unless
    ``type = "boot"`` with ``mean = 1``).

    .. rdoc end

    Notes
    -----
    Setting. A sample :math:`s` of :math:`n` respondents from a finite
    population :math:`U`; :math:`y_i`, :math:`x_i` (``den``) fixed, the sample
    random; :math:`w_i` the full-sample weight and :math:`w_i^{(r)}`,
    :math:`r = 1, \dots, R`, the replicate weights (whole weights). For a
    domain :math:`D` (a level of ``by``) the estimands are the population
    total :math:`T = \sum_{U \cap D} y_i`, mean :math:`T / N_D`, ratio
    :math:`\sum_{U \cap D} y_i / \sum_{U \cap D} x_i` and quantile, the
    smallest :math:`t` with :math:`F_D(t) \ge q`.

    Estimator. With a weight vector :math:`v`,
    :math:`\hat T(v) = \sum_{s_D} v_i y_i`,
    :math:`\hat\mu(v) = \sum_{s_D} v_i y_i / \sum_{s_D} v_i`,
    :math:`\hat R(v) = \sum_{s_D} v_i y_i / \sum_{s_D} v_i x_i`, and
    :math:`\hat Q_q(v)` the smallest :math:`y_i` (:math:`v_i > 0`) with
    :math:`\sum_{s_D} v_k 1(y_k \le y_i) / \sum_{s_D} v_k \ge q` (no
    interpolation). :math:`\hat\theta = \hat\theta(w)` and
    :math:`\hat\theta_r = \hat\theta(w^{(r)})`, denominators included. Without
    ``rep``, ``strata``/``psu`` give the stratified delete-one jackknife:
    replicate :math:`(h, j)` has weight 0 in unit :math:`j` of stratum
    :math:`h`, :math:`w_i n_h / (n_h - 1)` in the stratum's other units and
    :math:`w_i` elsewhere, with :math:`s_{(hj)} = (n_h - 1) / n_h`.

    Variance. :math:`\hat V = c \sum_r s_r (\hat\theta_r - \bar\theta)^2`,
    :math:`\bar\theta = \hat\theta` (``ctr="est"``) or the mean of the
    :math:`\hat\theta_r`; :math:`(c, s_r)` is :math:`(C / R, 1)` for
    ``"boot"`` (:math:`C` = ``mean``, the bootstrap samples averaged into each
    replicate weight: 1 for an ordinary bootstrap), :math:`(1 / R, 1)` for
    ``"brr"``, :math:`(1 / (R (1 - k)^2), 1)` for ``"fay"`` (:math:`k` =
    ``fay``), :math:`((R - 1) / R, 1)` for ``"jk1"``, (1, ``rscales``) for
    ``"jkn"`` and (``scale``, ``rscales``) for ``"other"``. A replicate in which
    the domain has no weight is left out and :math:`R` is then the replicates
    used. A mean bootstrap read with ``mean=1`` understates the standard
    error by :math:`\sqrt{C}`: ``des`` and ``note`` report the factor used.

    Intervals and tests. :math:`\hat\theta \pm t_{1 - \alpha / 2, d}
    \sqrt{\hat V}`, :math:`d` = ``df`` (default: replicates used less 1; units
    less strata for the jackknife built here); ``ci="logit"`` for a proportion:
    :math:`\operatorname{expit}(\operatorname{logit} \hat p \pm t \sqrt{\hat
    V} / (\hat p (1 - \hat p)))`. ``cv`` :math:`= 100 \sqrt{\hat V} /
    |\hat\theta|`. A difference or a ratio of two domains takes the same
    variance from its own replicate values; ``stat`` is the difference over
    its standard error, two-sided on Student's :math:`t_d` (an approximation)
    for the hypothesis of equal domains; the ratio's interval is
    :math:`\exp(\log \hat\rho \pm t\, \mathrm{se}(\hat\rho) / \hat\rho)`.
    ``qual`` is ``svyqual`` at ``cvlo``, ``cvhi``, ``nmin``, ``dmin`` on ``cv``
    and the unweighted counts ``n`` and ``d``.

    Algorithm. Closed form, :math:`O(n R G)` for :math:`G` domains; a quantile
    sorts each domain once per replicate. ``rep`` is held once as doubles (8
    bytes per respondent and replicate).

    Assumptions. The variance is the design's only if ``rep``, ``type``,
    ``mean``, ``fay`` and the scales are those of the file's guide. Replication
    is consistent for smooth functions of totals; the delete-one jackknife is
    not consistent for a quantile. Missing values are refused, or dropped as
    a domain is with ``narm=True``.

    Other software: R ``survey::svrepdesign(combined.weights=TRUE, mse=TRUE)``
    with ``type="BRR"``, ``"Fay"`` (``rho``), ``"JK1"``, ``"JKn"``
    (``rscales``) or ``"bootstrap"`` with ``scale = C / R``.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A sample :math:`s` of :math:`n` respondents :math:`i` is drawn from a finite
    population :math:`U` by a design that the file describes only through its weights.
    :math:`y_i` (``y``) and :math:`x_i` (``den``) are fixed values; the sample is
    random. :math:`w_i` (``w``) is the full-sample weight and :math:`w_i^{(r)}`,
    :math:`r = 1, \dots, R`, the replicate weights (the columns of ``rep``): whole weights,
    each made by the agency by redoing the weighting on a resample of the first-stage
    units. :math:`D` is a domain (a level of ``by``; the whole population without it),
    :math:`s_D = s \cap D`. The estimands are the population quantities

    .. math::

       T = \sum_{i \in U \cap D} y_i, \quad \mu = \frac{T}{N_D}, \quad R = \frac{\sum_{U \cap D} y_i}{\sum_{U \cap D} x_i},

    :math:`N_D` the size of the domain, and the quantile :math:`Q_q`, the smallest
    :math:`t` with :math:`F_D(t) \ge q`, :math:`F_D` the distribution function of
    :math:`y` in the domain; a proportion is the mean of a variable of 0 and 1.

    **Estimator**

    With a weight vector :math:`v` (the full-sample weights, or one replicate),

    .. math::

       \hat T(v) = \sum_{i \in s_D} v_i y_i, \quad \hat\mu(v) = \frac{\sum_{s_D} v_i y_i}{\sum_{s_D} v_i}, \quad \hat R(v) = \frac{\sum_{s_D} v_i y_i}{\sum_{s_D} v_i x_i},

    and :math:`\hat Q_q(v)` is the smallest :math:`y_i`, :math:`i \in s_D` with
    :math:`v_i > 0`, such that :math:`\hat F(y_i; v) \ge q`, where

    .. math::

       \hat F(t; v) = \frac{\sum_{i \in s_D} v_i 1(y_i \le t)}{\sum_{i \in s_D} v_i}

    (the inverse of the weighted distribution function, without interpolation; the
    comparison with :math:`q` allows a relative :math:`10^{-12}` so that an exact tie
    does not turn on rounding). The estimate is :math:`\hat\theta = \hat\theta(w)` and
    the replicate estimates are :math:`\hat\theta_r = \hat\theta(w^{(r)})`: the same
    statistic, its denominator included, with each replicate. For a domain the rows
    outside it are left out in every replicate, so its size varies over the replicates,
    as it should; an adjustment for item non-response made within each replicate weight
    is carried into the variance in the same way.

    Without ``rep``, ``strata`` and ``psu`` (either, or both) give the stratified
    delete-one jackknife: with :math:`n_h` first-stage units in stratum :math:`h`,
    replicate :math:`(h, j)` has the weights :math:`w_i^{(hj)} = 0` for :math:`i` in unit
    :math:`j` of stratum :math:`h`, :math:`w_i^{(hj)} = w_i\, n_h / (n_h - 1)` for :math:`i`
    in another unit of stratum :math:`h`, and :math:`w_i^{(hj)} = w_i` otherwise, with
    the factor :math:`s_{(hj)} = (n_h - 1) / n_h` (Wolter 2007, ch. 4). A first-stage unit
    label is read within its stratum.

    **Variance and intervals**

    With :math:`R` replicates,

    .. math::

       \widehat V(\hat\theta) = c \sum_{r = 1}^{R} s_r (\hat\theta_r - \bar\theta)^2,

    :math:`\bar\theta = \hat\theta` (``ctr = "est"``) or the mean of the
    :math:`\hat\theta_r` (``ctr = "mean"``), and by ``type``:

    ``type`` | :math:`c` | :math:`s_r` ``"boot"`` | :math:`C / R` | 1 ``"brr"`` |
    :math:`1 / R` | 1 ``"fay"`` | :math:`1 / (R (1 - k)^2)` | 1 ``"jk1"`` | :math:`(R - 1) / R` |
    1 ``"jkn"`` | 1 | ``rscales`` ``"other"`` | ``scale`` | ``rscales`` (1 without)

    :math:`C` is ``mean``, the number of bootstrap samples averaged into each replicate
    weight: 1 for an ordinary bootstrap (Rao and Wu 1988; Rao, Wu and Yue 1992) and the
    number the survey's guide gives for a mean bootstrap (Yeo, Mantel and Liu 1999),
    whose replicates vary :math:`C` times less. :math:`k` is ``fay``, Fay's coefficient
    (Judkins 1990); a mean bootstrap of :math:`C` samples has the factor of Fay's
    method at :math:`k = 1 - 1 / \sqrt{C}`. A mean bootstrap read as an ordinary one
    (``mean`` left at 1) gives a standard error too small by :math:`\sqrt{C}`: ``des``
    reports the factors used, and ``note`` says so whenever ``type = "boot"`` ran with
    ``mean = 1``. For the jackknife built here from strata and units,

    .. math::

       \widehat V = \sum_h \frac{n_h - 1}{n_h} \sum_{j = 1}^{n_h} (\hat\theta_{(hj)} - \hat\theta)^2,

    which for a total is the linearisation variance of ``svymx()`` exactly.

    A replicate in which a domain has no weight (or a ratio no denominator) has no
    :math:`\hat\theta_r`: it is left out of the sum, and :math:`R` in :math:`c` is then
    the number :math:`R'` of replicates used for that domain (``nrep``).

    The interval is :math:`\hat\theta \pm t_{1 - \alpha / 2, d} \sqrt{\widehat V}`,
    :math:`1 - \alpha` the ``level`` and :math:`t_{p, d}` Student's quantile on :math:`d`
    = ``df`` degrees of freedom: by default :math:`R' - 1`, or first-stage units less
    strata for the jackknife built here. A set of jackknife or balanced replicates
    carries fewer degrees of freedom than :math:`R - 1` when strata are collapsed into
    it: give ``df`` from the survey's guide. For a proportion ``ci = "logit"`` gives

    .. math::

       \operatorname{expit}\!\Big(\operatorname{logit} \hat p \pm t_{1 - \alpha / 2, d} \frac{\sqrt{\widehat V}}{\hat p (1 - \hat p)}\Big),

    the ``"logit"`` interval of ``svypci()``, which stays inside 0 to 1 (``NA`` at an
    estimate of 0 or 1 with a positive standard error). ``cv`` is
    :math:`100 \sqrt{\widehat V} / |\hat\theta|` (``NA`` at an estimate of 0).

    **Comparisons of domains**

    For a domain :math:`g` and the reference :math:`a`,
    :math:`\hat\delta = \hat\theta_g - \hat\theta_a` and
    :math:`\hat\rho = \hat\theta_g / \hat\theta_a` have the variance above with
    :math:`\hat\theta_{gr} - \hat\theta_{ar}` and :math:`\hat\theta_{gr} / \hat\theta_{ar}`
    as their replicate values (over the replicates in which both exist), so the
    covariance of the two domains counts. ``stat`` is
    :math:`\hat\delta / \mathrm{se}(\hat\delta)` and ``p`` its two-sided probability
    under Student's :math:`t` on :math:`d`, for the null hypothesis
    :math:`\theta_g = \theta_a`: an approximation. The interval of the ratio is made on
    the log scale,
    :math:`\exp(\log \hat\rho \pm t_{1 - \alpha / 2, d}\, \mathrm{se}(\hat\rho) / \hat\rho)`
    (``NA`` unless :math:`\hat\rho > 0`).

    **Release grade**

    ``qual`` is the grade of ``svyqual()`` at the thresholds ``cvlo``, ``cvhi``,
    ``nmin`` and ``dmin``, from ``cv`` and the unweighted counts ``n`` and ``d``: for a
    proportion the respondents with the characteristic and those in the domain; for a
    ratio those with a numerator and with a denominator other than 0; for a mean, a
    total or a quantile the respondents of the domain (``d`` is ``NA`` and ``dmin`` is
    not applied). ``"unacceptable"``: :math:`n <` ``nmin``, :math:`d <` ``dmin``, or
    ``cv`` above ``cvhi``; ``"marginal"``: ``cv`` above ``cvlo``; ``"acceptable"``
    otherwise. Agencies' release rules are set on these counts (a denominator under 30,
    say: ``dmin = 30``).

    **Algorithm and memory**

    Closed form. The replicate estimates of every domain come from two matrix products
    of ``rep`` with the :math:`n \times G` matrices of :math:`y_i 1(i \in D_g)` and
    :math:`x_i 1(i \in D_g)` (:math:`G` domains): :math:`O(n R G)` operations, without a
    copy of ``rep`` per domain or per replicate. ``rep`` is held once as a matrix of
    doubles, 8 bytes per respondent and replicate (290 MB for 36,180 respondents and
    1,000 replicates); a data frame, or a table matched by ``id``, is copied into that
    matrix once. ``"quantile"`` sorts each domain once per replicate,
    :math:`O(R\, n \log n)`. The jackknife built here holds one column per first-stage
    unit.

    The replicate weights may sit in their own table: with ``id``, the identifier of
    each respondent, ``rep`` is a data frame holding a column of identifiers (``key``;
    its first column by default) and is put in the order of ``id``; its other rows are
    not used.

    **Assumptions**

    The variance is that of the design only if ``rep`` was made for it and ``type``,
    ``mean``, ``fay`` and the scales are those of the file's guide: nothing in the data
    can check them. Replication variances are consistent for smooth functions of totals
    (means, ratios). A quantile is not smooth: the delete-one jackknife (``"jk1"``,
    ``"jkn"``) is not consistent for it; it is computed as asked, and should not be
    relied on. The :math:`t` interval treats :math:`\hat\theta` as normal and
    :math:`d\, \widehat V / V` as chi-square on :math:`d`, an approximation. The estimates
    describe the population the weights represent, not any respondent.

    **Edge cases**

    Replicate weights may be negative (some bootstraps make them), except with
    ``"quantile"``; ``w`` need not be their mean; rows of weight 0 count in ``n`` and
    ``d`` and change nothing else. Domains are sorted by their labels as text, byte by
    byte; a factor is read by its labels. Missing values: ``w``, ``rep``, ``strata``
    and ``psu`` must be complete; with ``narm = TRUE`` the rows with a missing ``y``,
    ``den`` or ``by`` are dropped (in every replicate, as a domain is) and counted in
    ``nna``; otherwise they are refused. Codes that stand for no answer (-8, 98, 99,
    say) are numbers here: set them to ``NA`` first.

    Errors: ``y`` not numeric, or with no complete row; ``w`` not finite numbers from
    0, or of another length; ``rep`` not a numeric matrix or data frame with one row
    per value and two columns at least, or with a replicate that is 0 throughout;
    neither ``rep`` nor ``strata`` or ``psu``; a stratum with one first-stage unit;
    ``stat = "prop"`` with ``y`` other than 0 and 1; ``"ratio"`` without ``den``, or
    ``den`` with another ``stat``; ``"jkn"`` without ``rscales``, ``"other"`` without
    ``scale``, or either with another ``type``; ``rscales`` not one number from 0 per
    replicate; ``mean`` below 1; ``fay`` outside 0 to 1; ``q`` outside 0 to 1; negative
    weights with ``"quantile"``; a domain with no weight; ``ref`` not a domain; ``df``
    below 1; ``level`` outside 0 to 1; ``id`` missing, repeated or without a row in
    ``rep``, identifiers of ``rep`` missing or repeated, ``key`` not a column of
    ``rep`` or given without ``id``; the thresholds as ``svyqual()`` refuses them.

    **Relation to other software**

    The 'survey' package's ``svrepdesign(repweights =, weights =, combined.weights = TRUE)``
    gives the same standard errors with: ``mse = TRUE`` for ``ctr = "est"`` and
    ``mse = FALSE`` for ``ctr = "mean"``; ``type = "BRR"`` for ``"brr"``; ``"Fay"`` with
    ``rho`` = ``fay``; ``"JK1"`` with ``scale = (R - 1) / R``; ``"JKn"`` with ``scale = 1`` and
    ``rscales``; ``type = "bootstrap"`` with ``scale = C / R`` for ``"boot"`` (its own
    default for a bootstrap is the centred sum over :math:`R - 1`: here ``type = "other"``,
    ``scale = 1 / (R - 1)``, ``ctr = "mean"``); its ``as.svrepdesign(type = "JKn")`` is the
    jackknife built here. ``"quantile"`` is its
    ``svyquantile(interval.type = "quantile")`` with the default ``qrule``.

    **References**

    Rao, J. N. K. and Wu, C. F. J. (1988). Resampling inference with complex survey
    data. *Journal of the American Statistical Association*, 83(401), 231-241.
    `https://doi.org/10.1080/01621459.1988.10478591
    <https://doi.org/10.1080/01621459.1988.10478591>`__

    Rao, J. N. K., Wu, C. F. J. and Yue, K. (1992). Some recent work on resampling
    methods for complex surveys. *Survey Methodology*, 18(2), 209-217.

    Yeo, D., Mantel, H. and Liu, T.-P. (1999). Bootstrap variance estimation for the
    National Population Health Survey. *Proceedings of the Survey Research Methods
    Section*, American Statistical Association, 778-783.

    Judkins, D. R. (1990). Fay's method for variance estimation. *Journal of Official
    Statistics*, 6(3), 223-239.

    Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed. Springer.
    `https://doi.org/10.1007/978-0-387-35099-8
    <https://doi.org/10.1007/978-0-387-35099-8>`__

    .. rdoc end

    References
    ----------
    Rao, J. N. K. and Wu, C. F. J. (1988). Resampling inference with complex
    survey data. Journal of the American Statistical Association, 83(401),
    231-241. doi:10.1080/01621459.1988.10478591

    Rao, J. N. K., Wu, C. F. J. and Yue, K. (1992). Some recent work on
    resampling methods for complex surveys. Survey Methodology, 18(2), 209-217.

    Yeo, D., Mantel, H. and Liu, T.-P. (1999). Bootstrap variance estimation
    for the National Population Health Survey. Proceedings of the Survey
    Research Methods Section, American Statistical Association, 778-783.

    Judkins, D. R. (1990). Fay's method for variance estimation. Journal of
    Official Statistics, 6(3), 223-239.

    Wolter, K. M. (2007). Introduction to Variance Estimation, 2nd ed.
    Springer. doi:10.1007/978-0-387-35099-8

    Examples
    --------
    >>> rep = [[12, 0, 11, 13], [0, 14, 13, 12], [9, 10, 0, 9], [20, 16, 0, 17],
    ...        [13, 0, 12, 12], [0, 11, 10, 10], [15, 17, 16, 0], [14, 15, 0, 16]]
    >>> r = svyrep(y=[1, 0, 1, 1, 0, 1, 0, 0], w=[10, 12, 8, 15, 11, 9, 14, 13], rep=rep)
    >>> round(r['est']['est'][0], 4), round(r['est']['se'][0], 4)
    (0.4565, 0.0778)
    >>> r = svyrep(y=[1, 0, 1, 1, 0, 1, 0, 0], w=[10, 12, 8, 15, 11, 9, 14, 13], rep=rep,
    ...            mean=12)
    >>> round(r['est']['se'][0], 4)
    0.2697
    """
    return jcall("svyrep", y=y, w=w, rep=rep, stat=stat, den=den, by=by, ref=ref, type=type,
                 mean=mean, fay=fay, scale=scale, rscales=rscales, strata=strata, psu=psu,
                 id=id, key=key, ctr=ctr, q=q, ci=ci, df=df, level=level, narm=narm,
                 cvlo=cvlo, cvhi=cvhi, nmin=nmin, dmin=dmin)


def svyglr(y: Any, x: Any = None, w: Any = None, strata: Any = None, psu: Any = None,
           fpc: Any = None, rep: Any = None, fam: Any = "gaussian", lonely: Any = "fail",
           expo: Any = None, df: Any = None, level: Any = 0.95, tol: Any = 1e-10,
           maxit: Any = 50, narm: Any = False, type: Any = None, mean: Any = None,
           fay: Any = None, scale: Any = None, rscales: Any = None, ctr: Any = None,
           id: Any = None, key: Any = None) -> Any:
    r"""Regression with design-based standard errors.

    The arguments and the result are those of R's ``svyglr()``: see its help
    page. ``x`` is a dict of columns; the replicate options R passes through
    ``...`` (``type``, ``mean``, ``fay``, ``scale``, ``rscales``, ``ctr``,
    ``id``, ``key``) are arguments here. Text and logical columns enter as
    indicators of each level but the first, in sorted order.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: numbers, one per respondent (0 or 1 for ``"binomial"``, from 0 for
        ``"poisson"``).
    x
        ``NULL`` (an intercept alone) or the predictors: a data frame or a numeric
        matrix, one row per respondent. Factor, text and logical columns enter as
        indicators of each level but the first.
    w
        ``NULL`` (default; every weight 1) or the sampling weights: finite numbers from
        0.
    strata
        ``NULL`` (the default: one stratum) or the stratum of each respondent: labels.
    psu
        ``NULL`` (each respondent its own) or the first-stage unit of each respondent:
        labels.
    fpc
        ``NULL`` (the default: first-stage units drawn with replacement, :math:`f_h = 0`)
        or the number of first-stage units in the population of each respondent's
        stratum (constant within strata).
    rep
        ``NULL`` (default; linearisation, or the jackknife built here with
        ``type = "jkn"``) or the replicate weights, as in ``svyrep()``.
    fam
        ``"gaussian"`` (linear), ``"binomial"`` (logistic) or ``"poisson"``
        (log-linear). Default ``"gaussian"``.
    lonely
        What a stratum with one first-stage unit does to the variance by linearisation:
        ``"fail"``, ``"certainty"`` or ``"adjust"`` (default ``"fail"``).
    expo
        For ``"poisson"``: ``NULL`` (the default: offset 0) or the exposure of each
        respondent, positive numbers; its logarithm is the offset.
    df
        ``NULL`` (the default: :math:`d` as stated above) or the degrees of freedom of
        the tests and intervals: one number from 1.
    level
        The confidence level of the intervals: one number strictly between 0 and 1
        (default 0.95).
    tol
        The convergence tolerance on the coefficients: one positive number (default
        1e-10).
    maxit
        The most iterations: one whole number from 1 (default 50).
    narm
        ``TRUE`` to leave out the rows with a missing ``y``, ``x`` or ``expo`` (default
        ``FALSE``).

    Returns
    -------
    An object of class ``svyglr``, a list: ``coef``, one row per coefficient (``term``,
    ``est``, ``se``, ``t``, ``p``, ``lo``, ``hi``, and ``or``, the odds ratio, for
    ``"binomial"`` or ``irr``, the rate ratio, for ``"poisson"``); ``vcov``, the
    variance matrix of the coefficients; ``wald``, one row per column of ``x``
    (``term``, ``q`` its coefficients, ``chi2`` Wald's :math:`W`, ``f``, ``df2``,
    ``p``; ``NULL`` without ``x``); ``n``, the respondents in the fit; ``df``;
    ``conv``, whether the fit converged; ``iter``, its iterations; ``fam``; ``var``,
    ``"taylor"`` or the replicate ``type``; ``rdrop``, the replicates left out (0 by
    linearisation); ``nna``, the rows left out as missing; and ``level``.

    .. rdoc end

    Notes
    -----
    Setting. Respondents :math:`i` with weights :math:`w_i`, in first-stage
    units :math:`j = 1, \dots, n_h` of strata :math:`h`; :math:`x_i` the row of
    the design matrix (intercept first, :math:`p` columns),
    :math:`\mu_i(\beta) = g^{-1}(x_i^\top \beta + o_i)` with :math:`g` the
    identity, logit or log and :math:`o_i = \log` ``expo``. The estimand is the
    census parameter :math:`B` solving :math:`\sum_{i \in U} x_i (y_i -
    \mu_i(B)) = 0` (Binder 1983); ``or`` and ``irr`` are
    :math:`\exp(\hat\beta_k)`.

    Estimator. :math:`\hat\beta` solves :math:`\sum_{i \in s} w_i x_i (y_i -
    \mu_i(\beta)) = 0`.

    Variance by linearisation. :math:`\hat V = A^{-1} B A^{-1}`,
    :math:`A = \sum_i w_i v_i x_i x_i^\top` with :math:`v_i = 1`,
    :math:`\hat\mu_i (1 - \hat\mu_i)` or :math:`\hat\mu_i`, and
    :math:`B = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_j (U_{hj} - \bar
    U_h)(U_{hj} - \bar U_h)^\top`, :math:`U_{hj}` the sum over unit
    :math:`(h, j)` of :math:`u_i = w_i x_i (y_i - \hat\mu_i)`,
    :math:`f_h = n_h / N_h` (``fpc``; 0 without). A stratum of one unit:
    ``lonely="fail"`` refuses, ``"certainty"`` adds nothing, ``"adjust"`` adds
    :math:`(1 - f_h)(U_{h1} - \bar U)(U_{h1} - \bar U)^\top` with
    :math:`\bar U` the mean of all unit totals.

    Variance from replicates (``rep``, or ``type="jkn"``): the model is fitted
    with each replicate and :math:`\hat V = c \sum_r s_r (\hat\beta_r -
    \bar\beta)(\hat\beta_r - \bar\beta)^\top`, :math:`c`, :math:`s_r` as in
    ``svyrep``; failed replicate fits are left out (``rdrop``).

    Intervals and tests. :math:`t_k = \hat\beta_k / \mathrm{se}_k` on
    Student's :math:`t_d`, two-sided, for :math:`B_k = 0`; :math:`d` = units
    less strata (replicates used less 1), or ``df``; interval
    :math:`\hat\beta_k \pm t_{1 - \alpha / 2, d}\, \mathrm{se}_k`. A term of
    :math:`q` coefficients: :math:`W = \hat\beta_T^\top \hat V_T^{-1}
    \hat\beta_T`, :math:`F = \frac{d - q + 1}{d q} W \sim F_{q, d - q + 1}`
    (Korn and Graubard 1990). All reference distributions are approximations.

    Algorithm. Newton's method (Fisher scoring) from :math:`\beta = 0` (Poisson
    intercept :math:`\log(\sum w_i y_i / \sum w_i e_i)`), step
    :math:`\delta = A^{-1} \sum_i w_i x_i (y_i - \mu_i)` halved until the
    weighted log-likelihood does not fall by more than :math:`10^{-10}
    (|\ell| + 1)`; converged when :math:`\max_k |\Delta\beta_k| \le`
    ``tol`` :math:`(1 + \max_k |\beta_k|)`. :math:`A` is inverted by Cholesky
    (singular when a pivot is at most :math:`10^{-10}` of its diagonal).
    :math:`O(n p^2 + p^3)` per iteration. Separation in the logit is refused;
    any other non-convergence returns the last iterate with ``conv`` false and
    a warning.

    Assumptions. Consistent for :math:`B` under the design as the first-stage
    units grow, whether or not the mean model holds; first-stage units
    independent within strata; later stages, post-stratification and
    calibration are not accounted for. No dispersion parameter, likelihood
    test or prediction is given.

    Other software: R ``survey::svyglm`` (``quasibinomial``, ``quasipoisson``)
    gives the same coefficients and standard errors; it refers :math:`t_k` to
    :math:`d - p + 1` degrees of freedom.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A sample :math:`s` of :math:`n` respondents :math:`i` from a finite population
    :math:`U`, with weights :math:`w_i` (``w``; 1 without), in first-stage units
    :math:`j = 1, \dots, n_h` (``psu``; each respondent its own without) of strata
    :math:`h` (``strata``; one without). :math:`y_i` is the outcome and :math:`x_i` the
    row of respondent :math:`i` in the design matrix, of :math:`p` columns: an
    intercept, each numeric column of ``x``, and for a factor, text or logical column
    an indicator of each level but the first (the reference; text levels in sorted
    order). The mean function is

    .. math::

       \mu_i(\beta) = g^{-1}(x_i^\top \beta + o_i),

    with :math:`g` the identity (``"gaussian"``), the logit :math:`\log(\mu / (1 - \mu))`
    (``"binomial"``) or the logarithm (``"poisson"``), and the offset
    :math:`o_i = \log e_i` for an exposure :math:`e_i` (``expo``; 0 without). The estimand
    is the census parameter :math:`B`, the solution of

    .. math::

       \sum_{i \in U} x_i (y_i - \mu_i(B)) = 0,

    the coefficients the same fit would give on the whole population (Binder 1983): it
    is defined whether or not the model holds. ``or`` and ``irr`` are
    :math:`\exp(\hat\beta_k)`, the odds ratio and the rate ratio for one unit of the
    column.

    **Estimator**

    :math:`\hat\beta` solves the weighted estimating equations

    .. math::

       \sum_{i \in s} w_i x_i (y_i - \mu_i(\beta)) = 0,

    the score equations of the weighted log-likelihood kernels

    .. math::

       \ell(\beta) = -\tfrac12 \sum_i w_i (y_i - \eta_i)^2, \quad \sum_i w_i \big(y_i \eta_i - \log(1 + e^{\eta_i})\big), \quad \sum_i w_i (y_i \eta_i - e^{\eta_i})

    for the three families, :math:`\eta_i = x_i^\top \beta + o_i`. For ``"gaussian"`` this
    is weighted least squares,
    :math:`\hat\beta = (\sum_i w_i x_i x_i^\top)^{-1} \sum_i w_i x_i y_i`.

    **Variance by linearisation**

    The variance is the sandwich

    .. math::

       \widehat V(\hat\beta) = A^{-1} B A^{-1}, \qquad A = \sum_{i \in s} w_i v_i x_i x_i^\top,

    with :math:`v_i = 1`, :math:`\hat\mu_i (1 - \hat\mu_i)` or :math:`\hat\mu_i`, and
    :math:`B` the design variance of the total of the scores
    :math:`u_i = w_i x_i (y_i - \hat\mu_i)`:

    .. math::

       B = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_{j = 1}^{n_h} (U_{hj} - \bar U_h)(U_{hj} - \bar U_h)^\top, \qquad U_{hj} = \sum_{i \in (h, j)} u_i,

    :math:`\bar U_h` the mean of the :math:`n_h` unit totals of stratum :math:`h` and
    :math:`f_h = n_h / N_h` with :math:`N_h` from ``fpc`` (0 without: first-stage units
    drawn with replacement). This is the estimator of Binder (1983) with the
    first-stage variance of ``svymx()``, as in ``survey::svyglm()`` (Lumley 2004). No
    dispersion parameter enters: the standard errors do not assume the variance
    function. Without ``strata`` and ``psu`` it is the heteroskedasticity-robust
    variance with the factor :math:`n / (n - 1)`.

    A stratum with one first-stage unit has no variance of its own: ``lonely = "fail"``
    refuses it; ``"certainty"`` gives it none (the unit taken as sampled with
    certainty); ``"adjust"`` gives it

    .. math::

       (1 - f_h)(U_{h1} - \bar U)(U_{h1} - \bar U)^\top, \qquad \bar U = \frac{1}{\sum_h n_h} \sum_h \sum_j U_{hj},

    its total centred at the mean of all the units' totals, a conservative choice.
    These are the 'survey' package's ``survey.lonely.psu`` options of the same names.
    Such strata arise when the file is a subset of the sample (victims only, say); with
    the whole file at hand, give the other rows a weight of 0 instead, which keeps
    every unit.

    **Variance from replicate weights**

    With ``rep``, the replicate weights of ``svyrep()``, or ``type = "jkn"`` and no
    ``rep`` (the stratified jackknife built from ``strata`` and ``psu``), the model is
    fitted again with each replicate, :math:`\hat\beta_r`, and

    .. math::

       \widehat V(\hat\beta) = c \sum_r s_r (\hat\beta_r - \bar\beta) (\hat\beta_r - \bar\beta)^\top,

    :math:`c`, :math:`s_r` and the centre :math:`\bar\beta` as in ``svyrep()``, whose
    arguments ``type``, ``mean`` (12 for mean bootstrap weights of 12 samples each),
    ``fay``, ``scale``, ``rscales``, ``ctr``, ``id`` and ``key`` pass through ``...``.
    A replicate whose fit fails (no convergence, or a singular :math:`A`) is left out
    of the sum and of :math:`R`, and counted in ``rdrop``.

    **Intervals and tests**

    Each coefficient has :math:`t_k = \hat\beta_k / \mathrm{se}_k`,
    :math:`\mathrm{se}_k^2 = \widehat V_{kk}`, referred to Student's :math:`t` on
    :math:`d` degrees of freedom for the null hypothesis :math:`B_k = 0`, two-sided; the
    interval is :math:`\hat\beta_k \pm t_{1 - \alpha / 2, d}\, \mathrm{se}_k`. :math:`d` is the
    first-stage units less the strata, :math:`\sum_h n_h - H`; with replicates the
    replicates used less 1 (units less strata for the jackknife built here); or ``df``.
    The reference distribution is an approximation (the unit totals taken as normal).
    The test of a term with :math:`q` coefficients :math:`\hat\beta_T` and null
    hypothesis :math:`B_T = 0` is Wald's, with the adjustment for the degrees of freedom
    of the design (Korn and Graubard 1990):

    .. math::

       W = \hat\beta_T^\top \widehat V_T^{-1} \hat\beta_T, \qquad F = \frac{d - q + 1}{d\, q} W \sim F_{q,\, d - q + 1},

    upper tail; ``p`` is ``NA`` when :math:`d < q`. For :math:`q = 1`, :math:`F = t_k^2` and
    the two tests agree.

    **Algorithm**

    Newton's method on :math:`\ell` (Fisher scoring: the links are canonical): from
    :math:`\beta^{(0)} = 0` (for ``"poisson"`` the intercept starts at
    :math:`\log(\sum_i w_i y_i / \sum_i w_i e_i)`), the step is

    .. math::

       \delta = A(\beta)^{-1} \sum_i w_i x_i (y_i - \mu_i(\beta)),

    halved until :math:`\ell(\beta + \delta) \ge \ell(\beta) - 10^{-10} (|\ell(\beta)| + 1)` (or
    until :math:`\max_k |\delta_k| < 10^{-14}`). The fit has converged when

    .. math::

       \max_k |\beta_k^{\mathrm{new}} - \beta_k^{\mathrm{old}}| \le \mathtt{tol}\, (1 + \max_k |\beta_k^{\mathrm{new}}|).

    :math:`A` is inverted by its Cholesky factor and taken as singular when a pivot is
    at most :math:`10^{-10}` of its diagonal entry. One iteration costs
    :math:`O(n p^2 + p^3)`; a replicate fit starts from :math:`\hat\beta`. A logistic fit
    whose fitted probabilities reach :math:`10^{-6}` of 0 or 1 without converging
    (separation: a predictor splits the outcomes) is refused with its iteration count;
    any other fit that has not converged after ``maxit`` iterations is returned as it
    stands, with a warning and ``conv = FALSE``.

    **Assumptions**

    :math:`\hat\beta` is consistent for :math:`B` under the design as the number of
    first-stage units grows, whether or not the mean model is right; to read :math:`B`
    as the parameter of a model for the population, that model's mean function must
    hold. The linearisation variance takes the first-stage units as drawn independently
    within strata (with replacement, or with ``fpc`` without replacement at the first
    stage only); later stages, post-stratification and calibration of the weights are
    not accounted for. With few first-stage units :math:`d` is small and the intervals
    are wide for that reason.

    **Edge cases**

    A weight of 0 leaves a respondent out of the fit and keeps its first-stage unit in
    the variance and in :math:`d`; so does ``narm = TRUE`` for a row with a missing
    ``y``, ``x`` or ``expo`` (counted in ``nna``), which is the estimate for the domain
    of complete rows. Without it missing values are refused. ``w``, ``strata``,
    ``psu``, ``fpc`` and ``rep`` must be complete. A column of ``x`` that is 0 in every
    fitted row is dropped; a level of a factor absent from the fitted rows has no
    coefficient. A first-stage unit label is read within its stratum.

    Errors: ``y`` not numeric, not 0 and 1 for ``"binomial"``, or negative for
    ``"poisson"``; ``x`` not a data frame or numeric matrix with one row per value;
    ``w`` not finite numbers from 0, or all 0; ``expo`` not positive, or given with
    another family than ``"poisson"``; columns of ``x`` that are linearly dependent;
    fewer complete rows than coefficients; a stratum with one first-stage unit under
    ``lonely = "fail"``; ``lonely`` or ``fpc`` with replicates; ``fpc`` not constant
    within a stratum or below the units sampled; ``rep`` or its options as ``svyrep()``
    refuses them; separation; ``df`` below 1; ``level`` outside 0 to 1.

    **Relation to other software**

    The coefficients and the linearisation standard errors are those of
    ``survey::svyglm()`` on ``svydesign(ids = ~psu, strata = ~strata, weights = ~w, fpc = ~fpc)``
    with ``family = gaussian()``, ``quasibinomial()`` or ``quasipoisson()`` (and
    ``offset(log(expo))``); with ``rep``, those of ``svyglm()`` on the
    ``svrepdesign()`` that ``svyrep()`` names. 'survey' refers :math:`t_k` to
    :math:`d - p + 1` degrees of freedom where this function uses :math:`d`, and its
    ``regTermTest(method = "Wald")`` reports :math:`W / q` on :math:`(q, d - p + 1)` where this
    function reports the adjusted :math:`F`: ``chi2`` is the same :math:`W`.

    **References**

    Binder, D. A. (1983). On the variances of asymptotically normal estimators from
    complex surveys. *International Statistical Review*, 51(3), 279-292.
    `https://doi.org/10.2307/1402588 <https://doi.org/10.2307/1402588>`__

    Lumley, T. (2004). Analysis of complex survey samples. *Journal of Statistical
    Software*, 9(8), 1-19. `https://doi.org/10.18637/jss.v009.i08
    <https://doi.org/10.18637/jss.v009.i08>`__

    Korn, E. L. and Graubard, B. I. (1990). Simultaneous testing of regression
    coefficients with complex survey data: use of Bonferroni t statistics. *The
    American Statistician*, 44(4), 270-276.
    `https://doi.org/10.1080/00031305.1990.10475737
    <https://doi.org/10.1080/00031305.1990.10475737>`__

    .. rdoc end

    References
    ----------
    Binder, D. A. (1983). On the variances of asymptotically normal estimators
    from complex surveys. International Statistical Review, 51(3), 279-292.
    doi:10.2307/1402588

    Lumley, T. (2004). Analysis of complex survey samples. Journal of
    Statistical Software, 9(8), 1-19. doi:10.18637/jss.v009.i08

    Korn, E. L. and Graubard, B. I. (1990). Simultaneous testing of regression
    coefficients with complex survey data: use of Bonferroni t statistics. The
    American Statistician, 44(4), 270-276. doi:10.1080/00031305.1990.10475737

    Examples
    --------
    >>> r = svyglr(y=[2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6],
    ...            x={"x": [1, 2, 3, 4, 5, 6] * 2}, w=[2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6],
    ...            strata=[1] * 6 + [2] * 6, psu=[1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6])
    >>> [round(v, 4) for v in r['coef']['est']], [round(v, 4) for v in r['coef']['se']]
    ([1.1197, 0.9722], [0.1088, 0.0491])
    """
    return jcall("svyglr", y=y, x=x, w=w, strata=strata, psu=psu, fpc=fpc, rep=rep, fam=fam,
                 lonely=lonely, expo=expo, df=df, level=level, tol=tol, maxit=maxit, narm=narm,
                 type=type, mean=mean, fay=fay, scale=scale, rscales=rscales, ctr=ctr, id=id,
                 key=key)


def svystd(y: Any, w: Any = None, strat: Any = None, grp: Any = None, std: Any = None,
           strata: Any = None, psu: Any = None, fpc: Any = None, rep: Any = None,
           den: Any = None, per: Any = 1, ref: Any = None, empty: Any = "stop",
           lonely: Any = "fail", df: Any = None, level: Any = 0.95, narm: Any = False,
           type: Any = None, mean: Any = None, fay: Any = None, scale: Any = None,
           rscales: Any = None, ctr: Any = None, id: Any = None, key: Any = None) -> Any:
    r"""Directly standardised rates from a survey.

    The arguments and the result are those of R's ``svystd()``: see its help
    page. ``std`` is a dict from the levels of ``strat`` to their shares; the
    replicate options R passes through ``...`` are arguments here.


    .. rdoc begin

    Parameters
    ----------
    y
        The analysis variable: numbers, one per respondent (0 and 1 for a proportion; a
        count of events with ``den``).
    w
        ``NULL`` (default; every weight 1) or the sampling weights: finite numbers from
        0.
    strat
        The standardising variable (age band) of each respondent: labels. It must be
        given: the default ``NULL`` is refused.
    grp
        ``NULL`` (one group, ``"all"``) or the group of each respondent: labels.
    std
        ``NULL`` (the shares of the weighted sample) or the standard population:
        positive numbers named by the levels of ``strat``, shares or counts.
    strata
        ``NULL`` (default; one stratum) or the design stratum of each respondent:
        labels.
    psu
        ``NULL`` (each respondent its own) or the first-stage unit of each respondent:
        labels.
    fpc
        ``NULL`` (default; no finite population correction, :math:`f_h = 0`) or the
        number of first-stage units in the population of each respondent's stratum.
    rep
        ``NULL`` (default; linearisation, or the jackknife built here with
        ``type = "jkn"``) or the replicate weights, as in ``svyrep()``.
    den
        ``NULL`` (default; 1 for every respondent: a mean or a proportion) or the
        denominator variable of the rates (exposure, persons).
    per
        The multiplier of the rates (1000 for rates per 1,000): one positive number
        (default 1).
    ref
        The reference group of the comparisons: a label or a position; the first by
        default.
    empty
        ``"stop"`` to refuse a group with an empty cell, ``"renorm"`` to rescale its
        shares over the cells it has (default ``"stop"``).
    lonely
        What a design stratum with one first-stage unit does to the variance by
        linearisation: ``"fail"``, ``"certainty"`` (no variance from it) or
        ``"adjust"`` (its total centred at the mean of all units' totals), as in
        ``svyglr()`` (default ``"fail"``).
    df
        ``NULL`` (default; the degrees of freedom stated under Intervals and tests) or
        the degrees of freedom: one number from 1.
    level
        The confidence level of the intervals: one number strictly between 0 and 1
        (default 0.95).
    narm
        ``TRUE`` to leave out the rows with a missing ``y``, ``den``, ``strat`` or
        ``grp`` (default ``FALSE``).

    Returns
    -------
    An object of class ``svystd``, a list: ``est``, one row per group (``grp``, ``est``
    the standardised rate times ``per``, ``se``, ``lo``, ``hi``, ``cv`` in percent,
    ``n`` the respondents, ``df``); ``cmp``, each group against the reference (``grp``,
    ``diff``, ``se``, ``lo``, ``hi``, ``stat``, ``p``, and ``ratio``, ``rlo``, ``rhi``;
    ``NULL`` with one group); ``cell``, one row per group and level of ``strat``
    (``grp``, ``strat``, ``share``, ``rate`` times ``per``, ``n``); ``std``, the
    shares; ``renorm``, the groups whose shares were rescaled; ``var``, ``"taylor"`` or
    the replicate ``type``; ``nna``; and ``level``.

    .. rdoc end

    Notes
    -----
    Setting. Respondents :math:`i` with weights :math:`w_i`, level
    :math:`a(i)` of ``strat`` and group :math:`g(i)`; :math:`x_i` = ``den`` (1
    without); standard shares :math:`s_a \ge 0`, :math:`\sum_a s_a = 1`
    (``std`` over its total; without it the shares of the weighted sample,
    taken as fixed). Estimand: :math:`R_g = \sum_a s_a R_{ag}`, :math:`R_{ag}`
    the population rate of cell :math:`(a, g)`; reported times ``per``.

    Estimator. :math:`\hat R_{ag} = \sum_{ag} w_i y_i / \sum_{ag} w_i x_i`,
    :math:`\hat R_g = \sum_a s_a \hat R_{ag}`; against the reference
    :math:`r`, :math:`\hat\delta_g = \hat R_g - \hat R_r` and
    :math:`\hat\rho_g = \hat R_g / \hat R_r`.

    Variance by linearisation. Influence values :math:`z_{gi} = s_{a(i)} w_i
    (y_i - \hat R_{a(i) g} x_i) / \sum_{k \in a(i) g} w_k x_k` in group
    :math:`g`, 0 elsewhere; :math:`\hat V = \sum_h (1 - f_h) \frac{n_h}{n_h -
    1} \sum_j (Z_{hj} - \bar Z_h)^2` with :math:`Z_{hj}` their totals over
    first-stage unit :math:`(h, j)`. The difference uses :math:`z_{gi} -
    z_{ri}` and the ratio :math:`(z_{gi} - \hat\rho_g z_{ri}) / \hat R_r`.
    ``lonely`` as in ``svyglr``. With replicates each quantity is recomputed
    per replicate and its variance is that of ``svyrep``.

    Intervals and tests. :math:`\hat R_g \pm t_{1 - \alpha / 2, d} \sqrt{\hat
    V}` (:math:`d`: units less strata, or replicates used less 1, or ``df``);
    the ratio on the log scale, :math:`\exp(\log \hat\rho_g \pm t\,
    \mathrm{se}(\hat\rho_g) / \hat\rho_g)`; ``stat`` :math:`= \hat\delta_g /
    \mathrm{se}`, two-sided on :math:`t_d` for :math:`R_g = R_r`
    (approximate).

    Algorithm. Closed form, one pass over the rows (one per replicate).

    Assumptions. Shares known; first-order linearisation, good with enough
    respondents per cell and many first-stage units. A group with an empty
    cell of positive share is refused, or with ``empty="renorm"`` its shares
    are rescaled over the cells it has. No indirect standardisation and no
    gamma intervals.

    Other software: R ``survey::svystandardize(by=, over=, population=)``
    followed by ``svyby(..., svymean)`` gives the same rates and standard
    errors.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A sample :math:`s` of respondents :math:`i` from a finite population :math:`U`,
    with weights :math:`w_i` (``w``; 1 without), in first-stage units :math:`j` of
    design strata :math:`h` (``psu``, ``strata``). :math:`a(i)` is the level of the
    standardising variable ``strat`` and :math:`g(i)` the group ``grp`` of respondent
    :math:`i`; :math:`y_i` the analysis variable and :math:`x_i` the denominator
    ``den`` (1 without: a mean or a proportion). :math:`s_a \ge 0`, :math:`\sum_a s_a = 1`,
    are the standard shares (``std``, divided by its total): fixed numbers. The
    estimand for group :math:`g` is the rate the group would have with the standard
    distribution of ``strat``,

    .. math::

       R_g = \sum_a s_a R_{ag}, \qquad R_{ag} = \frac{\sum_{i \in U: a(i) = a,\, g(i) = g} y_i}{\sum_{i \in U: a(i) = a,\, g(i) = g} x_i},

    reported times ``per``.

    **Estimator**

    .. math::

       \hat R_{ag} = \frac{\sum_{i \in ag} w_i y_i}{\sum_{i \in ag} w_i x_i}, \qquad \hat R_g = \sum_a s_a \hat R_{ag},

    the sums over the respondents of cell :math:`(a, g)`. Against the reference group
    :math:`r` (``ref``): the difference :math:`\hat\delta_g = \hat R_g - \hat R_r` and the
    ratio :math:`\hat\rho_g = \hat R_g / \hat R_r`.

    Without ``std`` the shares are those of the whole weighted sample,
    :math:`s_a = \sum_{i: a(i) = a} w_i / \sum_i w_i`, taken as fixed: the rates are then
    comparable between the groups, not with rates standardised elsewhere, and the
    variance leaves out the sampling error of the shares.

    **Variance by linearisation**

    :math:`\hat R_g` is a smooth function of weighted totals; its influence values are

    .. math::

       z_{gi} = s_{a(i)} \frac{w_i (y_i - \hat R_{a(i) g} x_i)}{\sum_{k \in a(i) g} w_k x_k}

    for a respondent of group :math:`g` and 0 for any other, and its variance is the
    design variance of their total, as in ``svymx()``:

    .. math::

       \widehat V(\hat R_g) = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_{j = 1}^{n_h} (Z_{hj} - \bar Z_h)^2, \qquad Z_{hj} = \sum_{i \in (h, j)} z_{gi},

    :math:`n_h` the first-stage units of stratum :math:`h`, :math:`\bar Z_h` the mean of
    their totals and :math:`f_h = n_h / N_h` with :math:`N_h` from ``fpc`` (0 without). The
    cells are not taken as independent: cells and groups that share first-stage units
    covary, and the sums over units carry that. This is the delta method on the cell
    rates with their design covariance matrix (Korn and Graubard 1999; Lumley 2010).
    The difference and the ratio have the influence values

    .. math::

       z_{gi} - z_{ri} \qquad \textrm{and} \qquad \frac{z_{gi} - \hat\rho_g z_{ri}}{\hat R_r},

    and the same variance formula. A design stratum with one first-stage unit is
    treated by ``lonely`` as in ``svyglr()``.

    **Variance from replicate weights**

    With ``rep``, the replicate weights of ``svyrep()`` (whose arguments ``type``,
    ``mean``, ``fay``, ``scale``, ``rscales``, ``ctr``, ``id`` and ``key`` pass through
    ``...``: ``mean = 12`` for mean bootstrap weights of 12 samples), or ``type = "jkn"``
    without ``rep``, every :math:`\hat R_g`, :math:`\hat\delta_g` and :math:`\hat\rho_g`
    is computed again with each replicate (the shares unchanged) and its variance is
    :math:`c \sum_r s_r (\hat\theta_r - \bar\theta)^2` as in ``svyrep()``; a replicate in
    which a cell of positive share has no denominator is left out (under
    ``empty = "renorm"`` the shares are rescaled in that replicate instead).

    **Intervals and tests**

    :math:`\hat R_g \pm t_{1 - \alpha / 2, d} \sqrt{\widehat V}` and the same for the difference,
    with :math:`t_{p, d}` Student's quantile on :math:`d` degrees of freedom:
    first-stage units less strata; with replicates the replicates used less 1 (units
    less strata for the jackknife built here); or ``df``. The interval of the ratio is
    made on the log scale,

    .. math::

       \exp\!\Big(\log \hat\rho_g \pm t_{1 - \alpha / 2, d} \frac{\mathrm{se}(\hat\rho_g)}{\hat\rho_g}\Big)

    (``NA`` unless :math:`\hat\rho_g > 0`). ``stat`` is
    :math:`\hat\delta_g / \mathrm{se}(\hat\delta_g)` and ``p`` its two-sided probability
    under Student's :math:`t` on :math:`d`, for the null hypothesis :math:`R_g = R_r`: an
    approximation. ``cv`` is :math:`100\, \mathrm{se} / |\hat R_g|`.

    **Algorithm**

    Closed form: one pass over the rows for the cell totals and the influence values,
    and the unit totals of ``svymx()``; with replicates, one pass per replicate.

    **Assumptions**

    The standard shares are known constants. The linearisation is a first-order
    approximation, good when every cell has enough respondents and the design has many
    first-stage units; a cell with few respondents makes :math:`\hat R_{ag}`, and with a
    large share the whole rate, unstable. The first-stage units are taken as drawn
    independently within design strata. A standardised rate is a summary for
    comparison, not the rate observed in any group; it hides differences between the
    groups that change sign over the levels of ``strat``.

    **Edge cases**

    A group with no respondents (or no denominator) in a cell of positive share has no
    standardised rate: it is refused, naming the cell, or with ``empty = "renorm"`` its
    shares are rescaled over the cells it has,
    :math:`s_a / \sum_{a' \textrm{ present}} s_{a'}`, and ``renorm`` names the groups so
    treated (their rates are then standardised to another distribution than the
    others'). A share of 0 needs no respondents. Groups and levels are sorted by their
    labels as text. Missing values: with ``narm = TRUE`` a row with a missing ``y``,
    ``den``, ``strat`` or ``grp`` is left out of the rates and keeps its first-stage
    unit in the variance (counted in ``nna``); otherwise it is refused. ``w``,
    ``strata``, ``psu``, ``fpc`` and ``rep`` must be complete.

    Errors: ``y`` not numeric; ``w`` not finite numbers from 0; ``strat`` or ``grp``
    not labels; ``std`` not positive numbers named by the levels of ``strat`` (the
    names missing or unknown are listed); an empty cell; a stratum with one first-stage
    unit under ``lonely = "fail"``; ``fpc`` as ``svymx()`` refuses it; ``lonely`` or
    ``fpc`` with replicates; ``rep`` and its options as ``svyrep()`` refuses them;
    ``per`` not positive; ``ref`` not a group; ``df`` below 1; ``level`` outside 0 to 1.

    **Relation to other software**

    The rates and their linearisation standard errors are those of the 'survey'
    package's
    ``svyby(~y, ~grp, svystandardize(design, by = ~strat, over = ~grp, population = std), svymean)``,
    and the difference its ``svycontrast()``. With replicate weights 'survey' takes the
    ratio's variance by the delta method on the replicate covariance of the two rates;
    here it is the replicate variance of the ratio itself. ``dastd()`` standardises
    counts with a Poisson variance and no design.

    **References**

    Korn, E. L. and Graubard, B. I. (1999). *Analysis of Health Surveys*. Wiley, New
    York. `https://doi.org/10.1002/9781118032619
    <https://doi.org/10.1002/9781118032619>`__

    Lumley, T. (2010). *Complex Surveys: A Guide to Analysis Using R*. Wiley, Hoboken.
    `https://doi.org/10.1002/9780470580066 <https://doi.org/10.1002/9780470580066>`__

    .. rdoc end

    References
    ----------
    Korn, E. L. and Graubard, B. I. (1999). Analysis of Health Surveys. Wiley.
    doi:10.1002/9781118032619

    Lumley, T. (2010). Complex Surveys: A Guide to Analysis Using R. Wiley.
    doi:10.1002/9780470580066

    Examples
    --------
    >>> r = svystd(y=[0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0],
    ...            w=[2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6], strat=["y", "o"] * 6,
    ...            std={"o": 0.4, "y": 0.6}, strata=[1] * 6 + [2] * 6,
    ...            psu=[1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6])
    >>> round(r['est']['est'][0], 4), round(r['est']['se'][0], 4)
    (0.4375, 0.1119)
    """
    return jcall("svystd", y=y, w=w, strat=strat, grp=grp, std=std, strata=strata, psu=psu,
                 fpc=fpc, rep=rep, den=den, per=per, ref=ref, empty=empty, lonely=lonely, df=df,
                 level=level, narm=narm, type=type, mean=mean, fay=fay, scale=scale,
                 rscales=rscales, ctr=ctr, id=id, key=key)


def panatt(d: Any, id: Any, time: Any, resp: Any = None, x: Any = None, y: Any = None,
           base: Any = None, meth: Any = "logit", mono: Any = True, trim: Any = None,
           stab: Any = True, rng: Any = None, level: Any = 0.95) -> Any:
    r"""Panel attrition: response model, weights and worst-case bounds.

    The arguments and the result are those of R's ``panatt()``: see its help
    page. ``d`` is a dict of columns; ``trim`` left out is R's default (0.01,
    0.99), and ``trim=[0, 1]`` is no cut (R's ``NULL``).


    .. rdoc begin

    Parameters
    ----------
    d
        The panel in person-period form (as ``wdlng()`` makes it): a data frame, one
        row per person and period.
    id
        The names of the columns of ``d`` holding the person and the period (numbers in
        their order, or labels in sorted order).
    time
        The names of the columns of ``d`` holding the person and the period (numbers in
        their order, or labels in sorted order).
    resp
        ``NULL`` (a person responds where ``y`` is not missing) or the name of the
        column holding response: 0 and 1, or ``TRUE`` and ``FALSE``.
    x
        ``NULL`` (no covariates: one response rate per period) or the names of the
        baseline covariates. Factor, text and logical columns enter as indicators of
        each level but the first.
    y
        ``NULL`` or the name of a numeric outcome column.
    base
        ``NULL`` or the name of the column holding the baseline weight: positive
        numbers.
    meth
        ``"logit"`` (the default), the logistic response model, or ``"class"``,
        weighting classes.
    mono
        ``TRUE`` (the default) for monotone attrition (cumulative weights), ``FALSE``
        for a model of each period on its own.
    trim
        The two quantiles at which the factors are cut: two increasing numbers from 0
        to 1; ``NULL`` or ``c(0, 1)`` for no cut. Default ``c(0.01, 0.99)``.
    stab
        ``TRUE`` (the default) for stabilised weights.
    rng
        ``NULL`` or the two limits between which ``y`` must lie, for the bounds: two
        increasing numbers.
    level
        The confidence level of ``blo`` and ``bhi``: one number strictly between 0 and
        1. Default 0.95.

    Returns
    -------
    An object of class ``panatt``, a list: ``per``, one row per period (``time``,
    ``elig``, ``resp``, ``rate``, ``cum``, ``effn``, ``deff``, ``cv``, and with ``y``:
    ``ny`` the outcomes observed, ``raw``, ``est``, ``lo``, ``hi``, ``blo``, ``bhi``);
    ``w``, one row per respondent and period (``id``, ``time``, ``p`` the fitted
    probability, ``a`` the attrition factor, ``w`` the weight); ``coef``, the response
    models (``time``, ``term``, ``est``, ``se`` robust to the weights, ``or``; ``NULL``
    for ``"class"``); ``bal`` (``time``, ``term``, ``base``, ``raw``, ``adj``,
    ``smd0``, ``smd1``; ``NULL`` without ``x``); ``rr`` (``time``, ``var``, ``lev``,
    ``elig``, ``rate``; ``NULL`` without ``x``); ``n``, the baseline persons;
    ``ndrop``, the persons left out for not responding in the first period; ``meth``,
    ``mono`` and ``level``.

    .. rdoc end

    Notes
    -----
    Setting. Persons :math:`i = 1, \dots, n` respond in the first of the
    periods :math:`t = 1, \dots, T`; :math:`b_i` the baseline weight,
    :math:`x_i` the baseline covariates (design matrix), :math:`r_{it}`
    response, :math:`y_{it}` the outcome. Monotone (``mono``):
    :math:`R_{it} = \prod_{s \le t} r_{is}` and those eligible at :math:`t`,
    :math:`E_t`, have :math:`R_{i, t-1} = 1`; otherwise :math:`R_{it} =
    r_{it}` and everyone is eligible. Estimand: :math:`\mu_t = E(b_i y_{it}) /
    E(b_i)`.

    Weights. ``"logit"``: :math:`p_{it} = \operatorname{expit}(x_i^\top
    \hat\gamma_t)`, :math:`\hat\gamma_t` solving :math:`\sum_{E_t} b_i x_i
    (R_{it} - \operatorname{expit}(x_i^\top \gamma)) = 0` (Newton's method of
    ``svyglr``, tolerance :math:`10^{-10}`, at most 50 iterations).
    ``"class"``: :math:`p_{it}` the :math:`b`-weighted response rate of the
    person's cell of ``x``. :math:`A_{it} = \prod_{s = 2}^{t} \bar r_s /
    p_{is}` (monotone) or :math:`\bar r_t / p_{it}`, :math:`\bar r_s =
    \sum_{E_s} b_i R_{is} / \sum_{E_s} b_i` (``stab``) or 1; :math:`w_{it} =
    b_i A_{it}`; ``trim`` cuts the factors of a period's respondents at their
    type-7 quantiles. ``est`` :math:`= \sum w_{it} y_{it} / \sum w_{it}` over
    the respondents with the outcome seen; ``raw`` the same with :math:`b_i`.
    No standard error is given for ``est``.

    Diagnostics. :math:`\mathrm{deff} = n_t \sum w^2 / (\sum w)^2`,
    :math:`n_{\mathrm{eff}} = n_t / \mathrm{deff}`, :math:`\mathrm{cv} = 100
    \sqrt{\mathrm{deff} - 1}`; standardised differences :math:`(m - m_0) /
    \mathrm{sd}_0` of each covariate between respondents (weights :math:`b`,
    then :math:`w`) and the baseline sample, :math:`\mathrm{sd}_0^2 = \sum b
    (x - m_0)^2 / \sum b`.

    Bounds. For an outcome in :math:`[y_0, y_1]` (``rng``): :math:`L_t = c_t
    \bar y_t + (1 - c_t) y_0`, :math:`U_t = c_t \bar y_t + (1 - c_t) y_1`,
    :math:`c_t` the weighted share of the baseline sample with the outcome
    seen and :math:`\bar y_t` their weighted mean (Manski 2003; Horowitz and
    Manski 2000). ``blo``, ``bhi``: :math:`L_t - z\, \mathrm{se}(L_t)` and
    :math:`U_t + z\, \mathrm{se}(U_t)` cut at the range, :math:`\mathrm{se}^2
    = \frac{n}{n - 1} \sum b_i^2 (v_i - \bar v)^2 / (\sum b_i)^2` for the
    bound as a weighted mean of :math:`v_i` (the outcome with :math:`y_0` or
    :math:`y_1` for a value not seen).

    Assumptions. ``est`` represents the baseline sample if attrition is
    ignorable given ``x``, every :math:`p_{it} > 0`, and the response model is
    right; none can be checked from the data. The bounds need only the range.
    Baseline covariates only; no bounds under partial assumptions.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Persons :math:`i = 1, \dots, n` are the baseline sample: those who respond in the first
    of the periods :math:`t = 1, \dots, T` (the sorted values of ``time``). :math:`b_i > 0`
    is the baseline weight (``base``; 1 without) and :math:`x_i` the row of the design
    matrix of the baseline covariates ``x`` (an intercept, numeric columns, and
    indicators of each level but the first of a factor, text or logical column), both
    read on the first period's rows. :math:`r_{it}`, 0 or 1, is response at :math:`t`
    (``resp``, or ``y`` not missing; a person without a row at :math:`t` did not
    respond) and :math:`y_{it}` the outcome, seen when :math:`r_{it} = 1`. With
    ``mono = TRUE`` response is made monotone, :math:`R_{it} = \prod_{s \le t} r_{is}` (a
    later return is not used), and the set :math:`E_t` of persons eligible at :math:`t`
    is those with :math:`R_{i, t - 1} = 1`; with ``mono = FALSE``, :math:`R_{it} = r_{it}` and
    :math:`E_t` is the whole baseline sample. The estimand is the mean of the outcome
    at :math:`t` over the population the baseline sample represents,
    :math:`\mu_t = E(b_i y_{it}) / E(b_i)`.

    **Response model and weights**

    For :math:`t \ge 2` and :math:`i \in E_t`, :math:`p_{it}` is the fitted probability of
    response. ``meth = "logit"``:
    :math:`p_{it} = \operatorname{expit}(x_i^\top \hat\gamma_t)` with :math:`\hat\gamma_t`
    the solution of

    .. math::

       \sum_{i \in E_t} b_i x_i \big(R_{it} - \operatorname{expit}(x_i^\top \gamma)\big) = 0

    (the weighted logistic regression of ``svyglr()``, by its algorithm, with tolerance
    :math:`10^{-10}` and at most 50 iterations; columns that are 0 among those eligible
    are dropped; when everyone or no one responds, :math:`p_{it}` is that rate and the
    coefficients are ``NA``). ``meth = "class"``: with :math:`c(i)` the cell of ``x``
    crossed,

    .. math::

       p_{it} = \frac{\sum_{k \in E_t,\, c(k) = c(i)} b_k R_{kt}}{\sum_{k \in E_t,\, c(k) = c(i)} b_k}.

    The attrition factor of a respondent (:math:`R_{it} = 1`) and its weight are

    .. math::

       A_{it} = \prod_{s = 2}^{t} \frac{\bar r_s}{p_{is}} \quad \textrm{(monotone)}, \qquad A_{it} = \frac{\bar r_t}{p_{it}} \quad \textrm{(otherwise)}, \qquad w_{it} = b_i A_{it},

    :math:`A_{i1} = 1`, with :math:`\bar r_s = \sum_{E_s} b_i R_{is} / \sum_{E_s} b_i`, the
    weighted response rate among those eligible (``stab = TRUE``, stabilised weights) or
    :math:`\bar r_s = 1` (Robins, Rotnitzky and Zhao 1995; Fitzgerald, Gottschalk and
    Moffitt 1998). With ``trim`` = :math:`(q_1, q_2)` the factors reported and used at
    :math:`t` are :math:`\min(\max(A_{it}, Q_{q_1}), Q_{q_2})`, :math:`Q_q` the quantile
    (type 7 of ``stats::quantile()``) of the factors of the respondents of :math:`t`;
    the products run on the factors before the cut. The weighted mean is

    .. math::

       \hat\mu_t = \frac{\sum_{i: R_{it} = 1,\, y_{it} \textrm{ seen}} w_{it}\, y_{it}}{\sum_{i: R_{it} = 1,\, y_{it} \textrm{ seen}} w_{it}}

    (``est``); ``raw`` is the same with :math:`b_i` for :math:`w_{it}`.

    ``coef`` reports :math:`\hat\gamma_t` with the standard errors of the sandwich
    :math:`A^{-1} B A^{-1}`, :math:`A = \sum_{E_t} b_i p_{it} (1 - p_{it}) x_i x_i^\top` and
    :math:`B = \frac{m}{m - 1} \sum_{E_t} (u_i - \bar u)(u_i - \bar u)^\top`,
    :math:`u_i = b_i x_i (R_{it} - p_{it})`, :math:`m` the persons eligible (each person a
    first-stage unit: the baseline design is not used).

    **Diagnostics**

    ``per`` reports for each period the persons eligible and responding, the weighted
    response rate ``rate`` :math:`= \bar r_t`, the weighted share ``cum``
    :math:`= \sum_i b_i R_{it} / \sum_i b_i` of the baseline sample that responds, and of the
    weights :math:`w_{it}` of its :math:`n_t` respondents Kish's (1965) design effect,
    effective size and coefficient of variation:

    .. math::

       \mathrm{deff} = \frac{n_t \sum_i w_{it}^2}{(\sum_i w_{it})^2}, \qquad n_{\mathrm{eff}} = \frac{n_t}{\mathrm{deff}}, \qquad \mathrm{cv} = 100 \sqrt{\mathrm{deff} - 1}

    (``cv`` is 0 when :math:`\mathrm{deff} - 1 < 10^{-12}`: equal weights). ``bal`` gives
    for each period and column :math:`k` of the design matrix the baseline mean
    :math:`m_{0k} = \sum_i b_i x_{ik} / \sum_i b_i` (``base``), the respondents' means with
    the weights :math:`b_i` (``raw``) and :math:`w_{it}` (``adj``), and both as
    standardised differences

    .. math::

       \mathrm{smd} = \frac{m - m_{0k}}{\mathrm{sd}_{0k}}, \qquad \mathrm{sd}_{0k}^2 = \frac{\sum_i b_i (x_{ik} - m_{0k})^2}{\sum_i b_i}

    (``smd0``, ``smd1``; a value within :math:`10^{-12}` of 0 is given as 0; ``NA`` for
    a constant column): ``smd1`` near 0 says the weights restore the baseline
    distribution of that covariate, not that attrition is ignorable. ``rr`` gives
    :math:`\sum b_i R_{it} / \sum b_i` among those eligible by each level of a text, factor
    or logical covariate and, for a numeric one, at or below (``"low"``) and above
    (``"high"``) its baseline median.

    **Worst-case bounds**

    Without any assumption on the persons lost, an outcome known to lie between
    :math:`y_0` and :math:`y_1` (``rng``; 0 and 1 for an outcome of 0 and 1) has
    :math:`\mu_t` between

    .. math::

       L_t = c_t \bar y_t + (1 - c_t) y_0 \quad \textrm{and} \quad U_t = c_t \bar y_t + (1 - c_t) y_1,

    :math:`c_t` the weighted share of the baseline sample whose outcome is observed at
    :math:`t` and :math:`\bar y_t` their weighted mean (``raw``), weights :math:`b_i`:
    the worst-case bounds of Manski (2003, ch. 1; Horowitz and Manski 2000), of width
    :math:`(1 - c_t)(y_1 - y_0)`. Each bound is the weighted mean over the baseline sample
    of :math:`v_i`, the outcome with :math:`y_0` (or :math:`y_1`) in place of a value
    not observed, and ``blo`` and ``bhi`` are

    .. math::

       \max(L_t - z\, \mathrm{se}(L_t),\, y_0), \quad \min(U_t + z\, \mathrm{se}(U_t),\, y_1), \qquad \mathrm{se}^2 = \frac{n}{n - 1} \frac{\sum_i b_i^2 (v_i - \bar v)^2}{(\sum_i b_i)^2},

    :math:`\bar v` the bound and :math:`z` the normal quantile at
    :math:`(1 + \mathtt{level}) / 2`: the standard error of a weighted mean of independent
    persons (the baseline design is not used), and an interval that covers the whole
    identified range with at least that confidence in large samples.

    **Assumptions**

    The weighted respondents represent the baseline sample if attrition is ignorable
    given ``x`` (at each period, response is independent of the outcomes given the
    baseline covariates, among those eligible), if every :math:`p_{it} > 0`, and if the
    response model is right (``"logit"``) or response is unrelated to the outcome
    within classes (``"class"``). None of this can be checked from the data: ``est``
    moves towards :math:`\mu_t` only as far as ``x`` explains both response and
    outcome. The bounds need only the range of the outcome. All quantities are
    conditional on the baseline sample: non-response at the first period is outside
    this function.

    **Edge cases**

    Persons who do not respond in the first period are left out and counted in
    ``ndrop``. Missing values: ``id`` and ``time`` must be complete; a missing ``resp``
    is no response; a missing ``y`` is an outcome not observed; the baseline rows of
    ``x`` and ``base`` must be complete. Numeric periods are in their order, other
    periods sorted as text.

    Errors: ``d`` not a data frame, or with no rows; a column name that is not one
    piece of text, or names no column; a person with two rows in one period; fewer than
    two periods; ``resp`` other than 0, 1, ``TRUE``, ``FALSE`` or missing; neither
    ``resp`` nor ``y``; no respondent in the first period; baseline covariates or
    weights missing, weights not positive; a response model that does not converge (a
    covariate that separates the respondents: use fewer covariates or
    ``meth = "class"``); ``trim`` not two increasing numbers from 0 to 1; ``rng`` not two
    increasing numbers, or not holding every ``y``; ``level`` outside 0 to 1.

    **Relation to other software**

    The fitted probabilities are those of ``stats::glm(R ~ x, binomial, weights = b)`` among
    those eligible, period by period, and the weights their inverse products. For
    weights from a propensity already estimated see ``cipw()``.

    **References**

    Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1995). Analysis of semiparametric
    regression models for repeated outcomes in the presence of missing data. *Journal
    of the American Statistical Association*, 90(429), 106-121.
    `https://doi.org/10.1080/01621459.1995.10476493
    <https://doi.org/10.1080/01621459.1995.10476493>`__

    Fitzgerald, J., Gottschalk, P. and Moffitt, R. (1998). An analysis of sample
    attrition in panel data: the Michigan Panel Study of Income Dynamics. *Journal of
    Human Resources*, 33(2), 251-299. `https://doi.org/10.2307/146433
    <https://doi.org/10.2307/146433>`__

    Horowitz, J. L. and Manski, C. F. (2000). Nonparametric analysis of randomized
    experiments with missing covariate and outcome data. *Journal of the American
    Statistical Association*, 95(449), 77-84.
    `https://doi.org/10.1080/01621459.2000.10473902
    <https://doi.org/10.1080/01621459.2000.10473902>`__

    Manski, C. F. (2003). *Partial Identification of Probability Distributions*.
    Springer, New York. `https://doi.org/10.1007/b97478
    <https://doi.org/10.1007/b97478>`__

    Kish, L. (1965). *Survey Sampling*. Wiley, New York. ISBN 978-0-471-48900-9.

    .. rdoc end

    References
    ----------
    Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1995). Analysis of
    semiparametric regression models for repeated outcomes in the presence of
    missing data. Journal of the American Statistical Association, 90(429),
    106-121. doi:10.1080/01621459.1995.10476493

    Fitzgerald, J., Gottschalk, P. and Moffitt, R. (1998). An analysis of
    sample attrition in panel data: the Michigan Panel Study of Income
    Dynamics. Journal of Human Resources, 33(2), 251-299. doi:10.2307/146433

    Horowitz, J. L. and Manski, C. F. (2000). Nonparametric analysis of
    randomized experiments with missing covariate and outcome data. Journal of
    the American Statistical Association, 95(449), 77-84.
    doi:10.1080/01621459.2000.10473902

    Manski, C. F. (2003). Partial Identification of Probability Distributions.
    Springer. doi:10.1007/b97478

    Kish, L. (1965). Survey Sampling. Wiley, New York.

    Examples
    --------
    >>> d = {"id": [1, 2, 3, 4] * 3, "t": [1] * 4 + [2] * 4 + [3] * 4,
    ...      "y": [1, 0, 1, 0, None, 0, 1, 1, 1, 0, None, 1]}
    >>> r = panatt(d=d, id="id", time="t", y="y")
    >>> [round(v) for v in r['per']['resp']], [round(v, 4) for v in r['per']['hi']]
    ([4, 3, 2], [0.5, 0.75, 0.75])
    """
    return jcall("panatt", d=d, id=id, time=time, resp=resp, x=x, y=y, base=base, meth=meth,
                 mono=mono, trim=trim, stab=stab, rng=rng, level=level)
