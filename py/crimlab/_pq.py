# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Policy evaluation and heterogeneous treatment effects: ``polval()``,
``blproj()``, ``cateq()``, ``catcal()``, ``ratetc()``, ``poltr()``,
``cstcrv()``, ``cfrst()``, ``ctrhon()`` and ``mcnnm()``, through
clab_jrun() (cli/jpq.inc).

Each takes the arguments of the R function of its name, with the same
defaults (None stands for an argument left out, R's default), checks them
in the order and words of R, and returns the same result. Every function
but ``mcnnm()`` takes either the outcome ``y``, the 0/1 treatment ``d``
and the nuisances (``m1``, ``m0``, ``ps``), from which it forms the
doubly robust (AIPW) scores

.. math::

   \\Gamma_{i1} = \\hat m_1(X_i) + \\frac{D_i (Y_i - \\hat m_1(X_i))}{\\hat e(X_i)},
   \\quad
   \\Gamma_{i0} = \\hat m_0(X_i) + \\frac{(1 - D_i)(Y_i - \\hat m_0(X_i))}{1 - \\hat e(X_i)},

or a precomputed ``score``: an n x 2 matrix (untreated, treated; a list of
rows) or, where effect scores suffice, a vector of
:math:`\\Gamma_i = \\Gamma_{i1} - \\Gamma_{i0}`. The nuisances must be
predicted for each row by learners fitted without that row (cross-fitting).
Random draws (bootstrap, step-down null, random splits, folds) are R's
after ``set.seed(seed)``: results equal R's for seeds up to 2147483647.
The R help pages carry the full derivations and references."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def polval(y: Any = None, d: Any = None, pol: Any = None, pol2: Any = None, m1: Any = None,
           m0: Any = None, ps: Any = None, score: Any = None, cost: Any = 0,
           level: Any = 0.95) -> Any:
    r"""Value of a treatment policy, and the difference between two.

    Parameters
    ----------
    y, d : outcome and 0/1 treatment (not needed with ``score``).
    pol : probability of treatment of each row (0/1 or booleans for a
        rule); with more than two score columns the action of each row from
        1, or a matrix of action probabilities.
    pol2 : optional second policy; ``pol`` minus ``pol2`` is reported.
    m1, m0, ps : nuisances (``ps`` above 0 and below 1).
    score : doubly robust scores, one column per action.
    cost : cost of treatment in units of the outcome.
    level : level of the normal intervals.

    Returns
    -------
    Record with ``est`` (rows value, value2, diff: est, se, lo, hi, z, p),
    ``mthd`` ("means" or "scores"), ``n``, ``level`` and, for sample means,
    ``cells``.

    Notes
    -----
    The estimand is :math:`V(\pi) = E[\pi_i\{Y_i(1) - c_i\} + (1 - \pi_i) Y_i(0)]`.
    Without nuisances or scores (a randomised trial), with cells :math:`g`
    of equal policy values, share :math:`P_g` and arm means
    :math:`\bar Y_{dg}`, variances :math:`s^2_{dg}`,

    .. math::

       \hat V = \sum_g P_g\{\pi_g \bar Y_{1g} + (1 - \pi_g)\bar Y_{0g}\}
       - \frac1n\sum_i \pi_i c_i,\quad
       \widehat{se}^2 = \sum_g P_g^2\Big\{\pi_g^2\frac{s^2_{1g}}{n_{1g}}
       + (1 - \pi_g)^2\frac{s^2_{0g}}{n_{0g}}\Big\}.

    With scores, :math:`v_i = \sum_a \pi_{ia}(\Gamma_{ia} - c_{ia})`,
    :math:`\hat V = \bar v` and :math:`\widehat{se} = sd(v)/\sqrt n`; the
    difference uses :math:`v_i - v'_i`, with a two-sided normal test.
    Athey and Wager (2021), Econometrica 89(1), 133-161.


    .. rdoc begin

    From the R help page:

    It does not learn a policy (``poltr()`` does) and does not fit the outcome
    regressions or the propensity: pass them as ``m1``, ``m0`` and ``ps``, predicted
    for each row by learners fitted without that row's fold (the ``pred`` of
    ``dmlx()``), or pass the scores. A policy chosen on the rows it is evaluated on has
    an optimistic value: evaluate on held-out rows.

    **Setting, notation and estimand**

    Row :math:`i = 1, \dots, n` has covariates :math:`X_i`, a treatment
    :math:`D_i \in \{0, 1\}`, potential outcomes :math:`Y_i(0), Y_i(1)` and the outcome
    :math:`Y_i = Y_i(D_i)` (no interference between rows and one version of each
    treatment: SUTVA). A policy is :math:`\pi_i \in [0, 1]`, the probability that row
    :math:`i` is treated, fixed given :math:`X_i`. Its value net of the cost
    :math:`c_i` of treating row :math:`i` is

    .. math::

       V(\pi) = E[\pi_i \{Y_i(1) - c_i\} + (1 - \pi_i) Y_i(0)].

    With :math:`A` actions, potential outcomes :math:`Y_i(a)` and a policy matrix
    :math:`\pi_{ia}` with rows summing to 1,
    :math:`V(\pi) = E[\sum_a \pi_{ia} \{Y_i(a) - c_{ia}\}]`.

    **Sample means in a trial**

    Used when ``m1``, ``m0``, ``ps`` and ``score`` are all ``NULL``. The rows are
    grouped into cells :math:`g` of equal :math:`(\pi_i, \pi'_i)` (the second policy
    when given), cell :math:`g` holding the share :math:`P_g = n_g / n` of the rows,
    :math:`n_{dg}` rows of arm :math:`d` with mean :math:`\bar Y_{dg}` and variance
    :math:`s^2_{dg}` (divisor :math:`n_{dg} - 1`):

    .. math::

       \hat V(\pi) = \sum_g P_g \{\pi_g \bar Y_{1g} + (1 - \pi_g) \bar Y_{0g}\} - n^{-1} \sum_i \pi_i c_i,

    .. math::

       \widehat{se}^2 = \sum_g P_g^2 \left\{\pi_g^2 \frac{s^2_{1g}}{n_{1g}} + (1 - \pi_g)^2 \frac{s^2_{0g}}{n_{0g}} \right\},

    .. math::

       \begin{aligned} \hat V(\pi) - \hat V(\pi') &= \sum_g P_g (\pi_g - \pi'_g) (\bar Y_{1g} - \bar Y_{0g}) - n^{-1} \sum_i (\pi_i - \pi'_i) c_i, \\ \widehat{se}^2 &= \sum_g P_g^2 (\pi_g - \pi'_g)^2 \left( \frac{s^2_{1g}}{n_{1g}} + \frac{s^2_{0g}}{n_{0g}}\right). \end{aligned}

    A term with weight 0 is left out, so a rule needs treated rows only where it
    treats. The shares :math:`P_g` and the costs are taken as fixed: the standard
    errors are conditional on the covariates. For a 0/1 rule this is the estimator of
    the tutorial of the Golub Capital Social Impact Lab (2023, ch. 5). It is unbiased
    when the treatment was assigned at random with one probability for every row; with
    a probability that varies with :math:`X_i`, or observational data, use the scores.

    **Doubly robust scores**

    With :math:`\hat m_d(x)` estimating :math:`E[Y_i \mid X_i = x, D_i = d]` and
    :math:`\hat e(x)` estimating :math:`P(D_i = 1 \mid X_i = x)`,

    .. math::

       \begin{aligned} \Gamma_{i1} &= \hat m_1(X_i) + \frac{D_i \{Y_i - \hat m_1(X_i)\}}{ \hat e(X_i)}, \\ \Gamma_{i0} &= \hat m_0(X_i) + \frac{(1 - D_i) \{Y_i - \hat m_0(X_i)\}}{1 - \hat e(X_i)}, \end{aligned}

    or the columns of ``score`` (one per action). With
    :math:`v_i = \sum_a \pi_{ia} (\Gamma_{ia} - c_{ia})`,

    .. math::

       \begin{aligned} \hat V(\pi) &= \frac{1}{n} \sum_i v_i, \\ \widehat{se} &= \left\{\frac{1}{n (n - 1)} \sum_i (v_i - \hat V)^2\right\}^{1/2}, \end{aligned}

    and the difference of two policies is the same with :math:`v_i - v'_i`. The estimate
    is consistent and asymptotically normal when the treatment is unconfounded given
    :math:`X_i` (:math:`\{Y_i(0), Y_i(1)\}` independent of :math:`D_i` given
    :math:`X_i`), the propensity is bounded away from 0 and 1 (overlap), the nuisances
    are cross-fitted and the product of their errors is of smaller order than
    :math:`n^{-1/2}`, and the policy was not chosen on these rows (Athey and Wager
    2021). The propensities are used as given: none is trimmed.

    **Assumptions**

    SUTVA throughout; the sample-mean estimator assumes randomisation with one
    probability of treatment for every row; the score estimator assumes
    unconfoundedness, overlap, cross-fitted nuisances whose errors multiply to
    :math:`o_p(n^{-1/2})`, and a policy fixed before these rows were seen. When the
    policy was learned on the same rows the value is biased upward and the interval too
    narrow.

    **Intervals and test**

    Each interval is :math:`\hat V \pm z_{1 - (1 - level)/2}\, \widehat{se}`. For the
    difference, ``z`` is the estimate over its standard error and ``p`` the two-sided
    normal p-value of the hypothesis of equal values; both are asymptotic.

    **References**

    Athey, S. and Wager, S. (2021). Policy learning with observational data.
    *Econometrica*, 89(1), 133-161. `https://doi.org/10.3982/ECTA15732
    <https://doi.org/10.3982/ECTA15732>`__

    Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal Inference
    Tutorial* (version of 11 May 2023).
    `https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/
    <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>`__

    .. rdoc end

    Examples
    --------
    >>> r = polval(y=[1, 0, 2, 1, 0, 1], d=[1, 0, 1, 0, 1, 0], pol=[1, 1, 1, 0, 0, 0],
    ...            m1=1, m0=0.5, ps=0.5)
    >>> list(r)
    ['est', 'mthd', 'n', 'level']
    """
    return jcall("polval", y=y, d=d, pol=pol, pol2=pol2, m1=m1, m0=m0, ps=ps, score=score,
                 cost=cost, level=level)


def blproj(x: Any = None, y: Any = None, d: Any = None, m1: Any = None, m0: Any = None,
           ps: Any = None, score: Any = None, level: Any = 0.95) -> Any:
    r"""Best linear projection of the conditional effect on covariates.

    Least squares of the effect scores :math:`\Gamma_i` on an intercept
    and the columns of ``x``: :math:`\hat\beta = (A^\top A)^{-1}A^\top\Gamma`,
    with the HC3 covariance
    :math:`(A^\top A)^{-1}\sum_i a_i a_i^\top \hat u_i^2/(1 - h_i)^2 (A^\top A)^{-1}`,
    t tests on :math:`n - p` degrees of freedom. The estimand is the
    projection of :math:`\tau(X)` on the span of the columns (Semenova and
    Chernozhukov 2021, Econometrics Journal 24, 264-289).


    .. rdoc begin

    Parameters
    ----------
    x
        The chosen covariates: a numeric matrix or a data frame of numeric columns, one
        row per observation; column names label the coefficients. ``NULL`` for the
        constant alone (the average effect).
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    m1
        The predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1.
    score
        ``NULL`` (the scores are formed from ``y``, ``d``, ``m1``, ``m0`` and ``ps``),
        or the doubly robust scores: a matrix of two columns (untreated, treated), the
        vector of their differences, or the result of ``dmlx()`` with ``arm = TRUE`` (its
        ``score``).
    level
        The level of the intervals: above 0, below 1. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``coef`` (term, est, se, t, p, lo, hi), ``vcov``, ``n``,
    ``df``, ``level``.


    .. rdoc begin

    Notes
    -----

    The coefficients describe the best linear approximation to the effect function, not
    the effect function itself, and are not partial causal effects of the covariates: a
    covariate's coefficient changes with the other covariates chosen. The function does
    not fit the nuisances (pass cross-fitted ``m1``, ``m0``, ``ps``, as from
    ``dmlx()``, or the scores) and does not select covariates.

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` are independent draws with covariates :math:`X_i`,
    treatment :math:`D_i \in \{0, 1\}`, potential outcomes :math:`Y_i(0), Y_i(1)` and
    :math:`Y_i = Y_i(D_i)` (SUTVA). The conditional average treatment effect is
    :math:`\tau(x) = E[Y_i(1) - Y_i(0) \mid X_i = x]`. With
    :math:`A_i = (1, a_{i1}, \dots, a_{ik})^\top` the constant and the chosen covariates
    ``x`` (functions of :math:`X_i`), the estimand is

    .. math::

       \beta^* = \operatorname{arg\,min}_\beta E[\{\tau(X_i) - A_i^\top \beta\}^2] = E[A_i A_i^\top]^{-1} E[A_i \tau(X_i)].

    **Estimator**

    The effect score is :math:`\hat\Gamma_i = \Gamma_{i1} - \Gamma_{i0}`, the AIPW scores
    of ``polval()``:

    .. math::

       \hat\Gamma_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{D_i \{Y_i - \hat m_1(X_i)\}}{\hat e(X_i)} - \frac{(1 - D_i) \{Y_i - \hat m_0(X_i)\}}{1 - \hat e(X_i)},

    whose expectation given :math:`X_i` is :math:`\tau(X_i)` when the treatment is
    unconfounded given :math:`X_i`, the propensity is strictly between 0 and 1
    (overlap) and either nuisance is correct. With :math:`A` the :math:`n \times (k + 1)`
    matrix of rows :math:`A_i^\top`,

    .. math::

       \hat\beta = (A^\top A)^{-1} A^\top \hat\Gamma,

    computed by a QR decomposition.

    **Variance, intervals and tests**

    With residuals :math:`u_i = \hat\Gamma_i - A_i^\top \hat\beta` and leverages
    :math:`h_i = A_i^\top (A^\top A)^{-1} A_i`, the HC3 covariance (MacKinnon and White 1985) is

    .. math::

       \hat V = (A^\top A)^{-1} \left\{\sum_i \frac{u_i^2}{(1 - h_i)^2} A_i A_i^\top\right\} (A^\top A)^{-1}.

    Standard errors are the roots of its diagonal; ``t`` is the estimate over its
    standard error, ``p`` its two-sided p-value against Student's t with :math:`n - k - 1`
    degrees of freedom for the hypothesis that the coefficient is 0, and the interval
    is :math:`\hat\beta_j \pm t_{n - k - 1, 1 - (1 - level)/2}\, \widehat{se}_j`: the reference
    distribution 'grf' uses; it is asymptotic, and the errors in the nuisances are
    ignored (valid when they are cross-fitted and converge fast enough: Semenova and
    Chernozhukov 2021).

    **Assumptions**

    Unconfoundedness, :math:`\{Y_i(0), Y_i(1)\} \perp D_i \mid X_i`; overlap,
    :math:`0 < e(X_i) < 1` (scores with :math:`\hat e` near 0 or 1 have large variance and
    dominate the fit); independent rows; nuisances cross-fitted, with the product of
    their errors of order :math:`o(n^{-1/2})`. Under these :math:`\hat\beta` is
    consistent for :math:`\beta^*` and asymptotically normal; when they fail, the
    coefficients describe the scores, not the effect. The projection is linear in the
    chosen covariates whatever the true shape of :math:`\tau`.

    **Relation to 'grf'**

    On the scores of a causal forest (``grf::get_scores()``) the estimates, standard
    errors and p-values equal those of ``grf::best_linear_projection()`` with its
    default HC3 (without clusters, sample weights or a target sample, which this
    function does not take).

    **Edge cases**

    Missing values are refused. A constant or collinear column is refused by name, as
    is a row with leverage 1 (HC3 divides by :math:`1 - h_i`). At least :math:`k + 2` rows
    are needed.

    **References**

    Semenova, V. and Chernozhukov, V. (2021). Debiased machine learning of conditional
    average treatment effects and other causal functions. *The Econometrics Journal*,
    24(2), 264-289. `https://doi.org/10.1093/ectj/utaa027
    <https://doi.org/10.1093/ectj/utaa027>`__

    MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity- consistent
    covariance matrix estimators with improved finite sample properties. *Journal of
    Econometrics*, 29(3), 305-325. `https://doi.org/10.1016/0304-4076(85)90158-7
    <https://doi.org/10.1016/0304-4076(85)90158-7>`__

    .. rdoc end

    Examples
    --------
    >>> r = blproj(x=[[1], [2], [3], [4], [5]], score=[0.5, 1.2, 1.4, 2.2, 2.4])
    >>> list(r)
    ['coef', 'vcov', 'n', 'df', 'level']
    """
    return jcall("blproj", x=x, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, level=level)


def cateq(tau: Any, fold: Any = None, y: Any = None, d: Any = None, m1: Any = None,
          m0: Any = None, ps: Any = None, score: Any = None, q: Any = 5, nrep: Any = 10000,
          seed: Any = 1, level: Any = 0.95) -> Any:
    r"""Average effects in groups ranked by a predicted effect.

    Within each fold the rows are ranked by ``tau`` (average ranks for
    ties) and cut into ``q`` groups, group :math:`k` holding the rows with
    :math:`\lceil q\, r_i/n_f - 10^{-9}\rceil = k`. Group effect: the mean
    score, standard error :math:`s_k/\sqrt{n_k}`; differences from group 1
    with normal tests and Romano-Wolf step-down adjusted p-values from
    ``nrep`` draws of the joint normal null.


    .. rdoc begin

    Parameters
    ----------
    tau
        The predicted effect of each row, from a model fitted without the row's fold.
    fold
        ``NULL`` for one ranking of all the rows, or the fold of each row (numbers,
        text or a factor): rows are ranked within folds.
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    m1
        The predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1.
    score
        ``NULL`` (the scores are formed from ``y``, ``d``, ``m1``, ``m0`` and ``ps``),
        or the doubly robust scores: a matrix of two columns (untreated, treated), the
        vector of their differences, or the result of ``dmlx()`` with ``arm = TRUE`` (its
        ``score``).
    q
        The number of groups: a whole number, at least 2. Default ``5``.
    nrep
        The draws for the adjusted p-values: a whole number, 0 for none. Default
        ``10000``.
    seed
        The seed of the draws; the random number state is restored afterwards. Default
        ``1``.
    level
        The level of the intervals: above 0, below 1. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``grp``, ``dif``, ``group``, ``q``, ``nrep``, ``level``.


    .. rdoc begin

    Notes
    -----

    The predicted effect ``tau`` of a row must come from a model fitted without that
    row's fold (as ``cfrst()`` returns): then no row's outcome is used both to rank it
    and to estimate its group's effect. The function cannot check this. A ``tau``
    fitted on the same rows (the ``tau`` of ``ulcate()``) ranks rows by their own noise
    and exaggerates the spread of the group effects. The function does not fit ``tau``
    or the nuisances.

    **Setting and notation**

    Row :math:`i` has covariates :math:`X_i`, treatment :math:`D_i`, potential outcomes
    :math:`Y_i(0), Y_i(1)` (SUTVA), fold :math:`k(i)` and a predicted effect
    :math:`\hat\tau_i = \hat\tau_{-k(i)}(X_i)` from a model fitted without fold
    :math:`k(i)`. With :math:`n_k` rows in fold :math:`k` and :math:`r_i` the rank of
    :math:`\hat\tau_i` among them (tied rows share the mean of their ranks), the group
    of row :math:`i` is

    .. math::

       G_i = \min\{q, \lceil q\, r_i / n_k \rceil\},

    group 1 holding the smallest predicted effects. Given the fitted ranking, the
    estimand of group :math:`g` is :math:`\theta_g = E[Y_i(1) - Y_i(0) \mid G_i = g]`.

    **Estimator, variance and intervals**

    With the effect score :math:`\hat\Gamma_i` of ``blproj()`` and :math:`n_g` rows in
    group :math:`g`,

    .. math::

       \hat\theta_g = \frac{1}{n_g} \sum_{i: G_i = g} \hat\Gamma_i, \quad \widehat{se}_g^2 = \frac{1}{n_g (n_g - 1)} \sum_{i: G_i = g} (\hat\Gamma_i - \hat\theta_g)^2,

    which is the regression of the scores on the group indicators with the HC2
    covariance, as the tutorial computes it. The interval is
    :math:`\hat\theta_g \pm z_{1 - (1 - level)/2}\, \widehat{se}_g`. Consistency needs
    unconfoundedness given :math:`X_i`, overlap and cross-fitted nuisances, as in
    ``polval()``.

    **Tests of differences**

    For :math:`g = 2, \dots, q`, :math:`\hat\delta_g = \hat\theta_g - \hat\theta_1` with
    :math:`\widehat{se}^2 = \widehat{se}_g^2 + \widehat{se}_1^2` (the groups share no row),
    :math:`z_g = \hat\delta_g / \widehat{se}` and the two-sided normal p-value ``p`` of
    :math:`H_0: \theta_g = \theta_1` (asymptotic). The adjusted p-values ``padj`` control
    the family-wise error rate over the :math:`q - 1` differences by the stepdown of
    Romano and Wolf (2005) as ``wystep()`` computes it: ``nrep`` draws :math:`\delta^*`
    from the estimated joint null distribution of the differences,

    .. math::

       \delta^* \sim N(0, \Sigma), \quad \Sigma_{gg} = \widehat{se}_g^2 + \widehat{se}_1^2, \quad \Sigma_{gh} = \widehat{se}_1^2 \; (g \ne h),

    each divided by its standard error, are passed as the null statistics with the
    :math:`z_g` as the observed ones. With ``nrep = 0`` no draws are made and ``padj`` is
    ``NA``.

    **Algorithm**

    (1) The scores :math:`\hat\Gamma_i` (or ``score`` as given). (2) In each fold the
    mid-ranks of :math:`\hat\tau` and the groups :math:`G_i`. (3) The group means and
    standard errors, the differences and their :math:`z`. (4) With ``nrep`` above 0,
    the normal draws from R's generator seeded with ``seed`` (the caller's stream
    restored) and the stepdown of ``wystep()``. Closed forms besides the draws;
    :math:`O(n \log n + \mathrm{nrep}\, q^2)`.

    **Assumptions**

    Unconfoundedness given :math:`X_i`, overlap, independent rows, and rankings and
    nuisances fitted without the row's fold. The groups are defined by the fitted
    ranking, so :math:`\theta_g` is an effect of that ranking, not of a population
    subgroup fixed in advance; the normal intervals ignore the randomness of the
    ranking itself.

    **Edge cases**

    Missing values are refused. Rows with equal ``tau`` in a fold fall in one group, so
    groups can differ in size; a group with fewer than two rows is refused. The groups
    do not depend on the order of the rows.

    **References**

    Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I. (2025).
    Fisher-Schultz lecture: generic machine learning inference on heterogeneous
    treatment effects in randomized experiments, with an application to immunization in
    India. *Econometrica*, 93(4), 1121-1164. `https://doi.org/10.3982/ECTA19303
    <https://doi.org/10.3982/ECTA19303>`__

    Romano, J. P. and Wolf, M. (2005). Stepwise multiple testing as formalized data
    snooping. *Econometrica*, 73(4), 1237-1282.
    `https://doi.org/10.1111/j.1468-0262.2005.00615.x
    <https://doi.org/10.1111/j.1468-0262.2005.00615.x>`__

    Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal Inference
    Tutorial* (version of 11 May 2023).
    `https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/
    <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>`__

    .. rdoc end

    Examples
    --------
    >>> r = cateq(tau=[1, 2, 3, 4, 5, 6], score=[0, 1, 1, 2, 3, 3], q=2, nrep=0)
    >>> list(r)
    ['grp', 'dif', 'group', 'q', 'nrep', 'level']
    """
    return jcall("cateq", tau=tau, fold=fold, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, q=q,
                 nrep=nrep, seed=seed, level=level)


def catcal(y: Any = None, d: Any = None, tau: Any = None, m: Any = None, ps: Any = None,
           m1: Any = None, m0: Any = None, score: Any = None, level: Any = 0.95) -> Any:
    r"""Calibration test of predicted treatment effects.

    Least squares without intercept of :math:`Y_i - \hat m_i` on
    :math:`\bar\tau(D_i - \hat e_i)` and
    :math:`(\hat\tau_i - \bar\tau)(D_i - \hat e_i)` (as
    ``grf::test_calibration()``), or with ``score`` of :math:`\Gamma_i` on
    :math:`\bar\tau` and :math:`\hat\tau_i - \bar\tau`; HC3 errors,
    one-sided p-values for :math:`H_0:` coefficient :math:`\le 0`.
    Chernozhukov, Demirer, Duflo and Fernandez-Val (2025), Econometrica.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    tau
        The predicted effect of each row, out of fold.
    m
        ``NULL`` (formed from ``m1``, ``m0`` and ``ps``), or the predicted outcome of
        each row given its covariates alone, out of fold.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1. Not needed with ``score``.
    m1
        With ``m0``, in place of ``m``: the predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    score
        ``NULL`` (the residual form), or doubly robust scores: an n x 2 matrix
        (untreated, treated), a vector of effect scores, or the result of ``dmlx()``
        with ``arm = TRUE`` (its ``score``); ``y``, ``d``, ``m``, ``ps``, ``m1`` and
        ``m0`` are then not used.
    level
        The level of the intervals: above 0, below 1. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``coef`` (rows mean, dif), ``vcov``, ``n``, ``df``,
    ``tbar``, ``level``.


    .. rdoc begin

    Notes
    -----

    The predicted effects ``tau`` and the nuisances must be out of fold (as ``cfrst()``
    returns them) or out of bag: with in-sample predictions the test is invalid. The
    test is a heuristic for small samples in the words of 'grf': its asymptotic claim
    holds for predictions from an independent sample. A coefficient not distinguishable
    from 0 does not show the effect is constant. The function does not fit anything but
    the regression.

    **Setting and notation**

    Row :math:`i` has outcome :math:`Y_i`, treatment :math:`D_i \in \{0, 1\}`, covariates
    :math:`X_i`, the outcome regression :math:`m(x) = E[Y_i \mid X_i = x]`, the propensity
    :math:`e(x) = P(D_i = 1 \mid X_i = x)` and the effect :math:`\tau(x)` of ``blproj()``.
    Under unconfoundedness, :math:`E[Y_i - m(X_i) \mid X_i, D_i] = \tau(X_i) \{D_i - e(X_i)\}`.
    Given predictions :math:`\hat\tau_i` with mean
    :math:`\bar\tau = n^{-1} \sum_i \hat\tau_i`, the estimands are the coefficients
    :math:`(\alpha, \beta)` of the population least-squares fit

    .. math::

       Y_i - m(X_i) = \alpha\, \bar\tau \{D_i - e(X_i)\} + \beta\, (\hat\tau_i - \bar\tau) \{D_i - e(X_i)\} + \varepsilon_i,

    which are :math:`\alpha = \beta = 1` when :math:`\hat\tau_i = \tau(X_i)`, and
    :math:`\beta = 0` when the predictions are unrelated to the effects.

    **Estimator, variance and tests**

    With :math:`a_i = \bar\tau (D_i - \hat e_i)`,
    :math:`b_i = (\hat\tau_i - \bar\tau)(D_i - \hat e_i)`, :math:`Z` the :math:`n \times 2`
    matrix of rows :math:`(a_i, b_i)` and :math:`r_i = Y_i - \hat m_i`,

    .. math::

       (\hat\alpha, \hat\beta)^\top = (Z^\top Z)^{-1} Z^\top r

    (no intercept), with the HC3 covariance of ``blproj()``. ``t`` is the estimate over
    its standard error and ``p`` the one-sided p-value :math:`P(T_{n - 2} > t)` against
    Student's t with :math:`n - 2` degrees of freedom, for :math:`H_0: \alpha \le 0` and
    :math:`H_0: \beta \le 0`: the test of 'grf'. The interval is two-sided,
    :math:`\pm t_{n - 2, 1 - (1 - level)/2}\, \widehat{se}`. When ``m1`` and ``m0`` are given
    instead of ``m``, :math:`\hat m_i = \hat e_i \hat m_{1i} + (1 - \hat e_i) \hat m_{0i}`.

    **From doubly robust scores**

    Given ``score`` (:math:`\Gamma_i = \Gamma_{i1} - \Gamma_{i0}`, the effect scores of
    ``polval()``, with :math:`E[\Gamma_i \mid X_i] = \tau(X_i)`), the regression is instead

    .. math::

       \Gamma_i = \alpha\, \bar\tau + \beta\, (\hat\tau_i - \bar\tau) + \varepsilon_i

    (no intercept; :math:`Z` has rows :math:`(\bar\tau, \hat\tau_i - \bar\tau)` and
    :math:`r_i = \Gamma_i`), the doubly robust form of the best linear predictor of
    Chernozhukov et al. (2025) and of the projection of ``blproj()`` on the prediction.
    The estimands, the HC3 covariance, the tests and the intervals are as above;
    :math:`\alpha = \beta = 1` when :math:`\hat\tau_i = \tau(X_i)`. It does not reproduce
    ``grf::test_calibration()``, which uses the residual form.

    **Algorithm**

    The two columns of :math:`Z` are formed, the no-intercept least squares solved by a
    QR decomposition (a column of zeros, as when every :math:`\hat\tau_i` is equal, is
    refused by name), the leverages and the HC3 covariance computed, then the one-sided
    tests and the intervals. Closed form; :math:`O(n)`.

    **Assumptions**

    Unconfoundedness and overlap (as in ``blproj()``), independent rows, and
    predictions and nuisances that do not use the row's own outcome (cross-fitted or
    out of bag). The test of :math:`\beta` has power only against heterogeneity that
    the predictions track; a weak prediction gives :math:`\hat\beta` near 0 even when
    effects vary.

    **Relation to 'grf'**

    With a causal forest's ``Y.hat``, ``W.hat`` and out-of-bag predictions the
    coefficients, standard errors and p-values equal those of
    ``grf::test_calibration()`` (without clusters or sample weights, which this
    function does not take).

    **Edge cases**

    Missing values are refused. Predictions that are all equal, or all 0, leave a
    column of zeros and are refused by name (``dif``, ``mean``).

    **References**

    Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I. (2025).
    Fisher-Schultz lecture: generic machine learning inference on heterogeneous
    treatment effects in randomized experiments, with an application to immunization in
    India. *Econometrica*, 93(4), 1121-1164. `https://doi.org/10.3982/ECTA19303
    <https://doi.org/10.3982/ECTA19303>`__

    Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
    Annals of Statistics*, 47(2), 1148-1178. `https://doi.org/10.1214/18-AOS1709
    <https://doi.org/10.1214/18-AOS1709>`__

    .. rdoc end

    Examples
    --------
    >>> r = catcal(tau=[1, 1, 3, 3], score=[1, 2, 3, 6])
    >>> list(r)
    ['coef', 'vcov', 'n', 'df', 'tbar', 'level']
    """
    return jcall("catcal", y=y, d=d, tau=tau, m=m, ps=ps, m1=m1, m0=m0, score=score,
                 level=level)


def ratetc(pri: Any, y: Any = None, d: Any = None, m1: Any = None, m0: Any = None,
           ps: Any = None, score: Any = None, q: Any = None, nboot: Any = 200, seed: Any = 1,
           level: Any = 0.95) -> Any:
    r"""Rank-weighted average treatment effects: TOC, AUTOC and Qini.

    Rows sorted by decreasing priority (tied priorities share the mean of
    their scores), :math:`TOC(i/n) = i^{-1}\sum_{j\le i}\Gamma_{(j)} - \bar\Gamma`,
    :math:`AUTOC = n^{-1}\sum_i TOC(i/n)`,
    :math:`Qini = n^{-1}\sum_i (i/n) TOC(i/n)`; standard errors from
    ``nboot`` half-samples (Yadlowsky et al. 2025, JASA). ``q`` defaults to
    0.1, 0.2, ..., 1. Evaluate a priority on rows it was not fitted on.


    .. rdoc begin

    Parameters
    ----------
    pri
        The priority of each row: larger is treated first.
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    m1
        The predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1.
    score
        ``NULL`` (the scores are formed from ``y``, ``d``, ``m1``, ``m0`` and ``ps``),
        or the doubly robust scores: a matrix of two columns (untreated, treated), the
        vector of their differences, or the result of ``dmlx()`` with ``arm = TRUE`` (its
        ``score``).
    q
        The shares at which the TOC is reported: above 0, at most 1. Default
        ``seq(0.1, 1, 0.1)``.
    nboot
        The half-sample replicates: a whole number, 0 or 1 for no standard errors.
        Default ``200``.
    seed
        The seed of the replicates; the random number state is restored afterwards.
        Default ``1``.
    level
        The level of the intervals: above 0, below 1. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``est``, ``toc``, ``ate``, ``n``, ``nboot``, ``level``.


    .. rdoc begin

    Notes
    -----

    The priorities must come from rows other than those the scores are on (a rule
    fitted on a training half and applied to the held-out half, or a fixed covariate):
    the function cannot check this, and a rule evaluated on the rows it was fitted on
    has an optimistic RATE. It does not fit the rule or the nuisances.

    **Setting, notation and estimand**

    Row :math:`i` has covariates :math:`X_i`, potential outcomes :math:`Y_i(0), Y_i(1)`
    (SUTVA) and a priority :math:`S_i = S(X_i)`, larger for rows to treat first, with
    distribution function :math:`F_S`. For a share :math:`u \in (0, 1]`,

    .. math::

       TOC(u) = E[Y_i(1) - Y_i(0) \mid F_S(S_i) \ge 1 - u] - E[Y_i(1) - Y_i(0)],

    .. math::

       AUTOC = \int_0^1 TOC(u)\, du, \quad QINI = \int_0^1 u\, TOC(u)\, du.

    AUTOC weights the rows of highest priority most; the Qini coefficient weights the
    shares evenly and is the area between the Qini curve :math:`u\, TOC(u)` and 0.

    **Estimator**

    With effect scores :math:`\hat\Gamma_i` (see ``blproj()``) sorted by decreasing
    priority, :math:`\hat\Gamma_{(1)}, \dots, \hat\Gamma_{(n)}`, rows of equal priority
    each given the mean score of their tie, and :math:`\bar\Gamma` the mean of all,

    .. math::

       \widehat{TOC}(j / n) = \frac{1}{j} \sum_{i \le j} \hat\Gamma_{(i)} - \bar\Gamma, \quad \widehat{AUTOC} = \frac{1}{n} \sum_{j = 1}^n \widehat{TOC}(j / n), \quad \widehat{QINI} = \frac{1}{n} \sum_{j = 1}^n \frac{j}{n}\, \widehat{TOC}(j / n).

    At a share :math:`u` of ``q`` with :math:`k = \lfloor n u \rfloor`, the curve
    interpolates within the next row:

    .. math::

       \widehat{TOC}(u) = \frac{1}{n u} \left\{\sum_{i \le k} \hat\Gamma_{(i)} + (n u - k)\, \hat\Gamma_{(k + 1)}\right\} - \bar\Gamma.

    These are the estimates of ``grf::rank_average_treatment_effect.fit()`` without
    sample weights or clusters, which this function does not take.

    **Standard errors, intervals and test**

    Each of ``nboot`` replicates draws :math:`\lfloor n / 2 \rfloor` rows without
    replacement and recomputes every estimate on them; the standard error is the
    standard deviation (divisor ``nboot`` - 1) of the replicates, the half-sample
    bootstrap of 'grf' (the spread of estimates on half the rows around the full-sample
    estimate approximates the sampling spread of the full-sample estimate). Intervals
    are the estimate :math:`\pm z_{1 - (1 - level)/2}\, \widehat{se}`; ``z`` is the estimate
    over its standard error and ``p`` the two-sided normal p-value of
    :math:`H_0: RATE = 0`, asymptotic (Yadlowsky et al. 2025, for priorities fixed in
    advance or fitted on other rows, with cross-fitted nuisances, unconfoundedness and
    overlap). With ``nboot = 0`` no standard errors are given. The bootstrap does not
    account for the fitting of the rule.

    **Assumptions**

    The scores estimate :math:`E[Y_i(1) - Y_i(0) \mid X_i]` without bias only under SUTVA,
    unconfoundedness given :math:`X_i`, overlap and cross-fitted nuisances; the
    priorities are fixed given the rows evaluated (fitted elsewhere). The half-sample
    bootstrap treats the rows as independent draws; clustered rows need a cluster
    bootstrap, which is not done.

    **Edge cases**

    Missing values are refused. Constant priorities give a TOC of 0 everywhere (every
    row is one tie). The estimates do not depend on the order of the rows. At least
    four rows are needed for the bootstrap.

    **Note**

    The tutorial of the Golub Capital Social Impact Lab (2023, sec. 4.3.5) prints a
    RATE of 0.1296 with standard error 0.1262 for its welfare example (priorities from
    a causal forest on a random half, evaluated with a second forest on the other half,
    default AUTOC). On the same file and design, this function and
    ``grf::rank_average_treatment_effect.fit()`` both give about 0.065 with a standard
    error of 0.006, twenty times smaller than printed: the printed line does not come
    from that design at the file's size with a current 'grf'; its cause could not be
    established.

    **References**

    Yadlowsky, S., Fleming, S., Shah, N., Brunskill, E. and Wager, S. (2025).
    Evaluating treatment prioritization rules via rank-weighted average treatment
    effects. *Journal of the American Statistical Association*, 120(549), 38-51.
    `https://doi.org/10.1080/01621459.2024.2393466
    <https://doi.org/10.1080/01621459.2024.2393466>`__

    Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal Inference
    Tutorial* (version of 11 May 2023).
    `https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/
    <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>`__

    .. rdoc end

    Examples
    --------
    >>> r = ratetc(pri=[6, 5, 4, 3, 2, 1], score=[4, 3, -1, 2, -2, 0], nboot=0)
    >>> [round(v, 6) for v in r["est"]["est"]]
    [1.283333, 0.444444]
    """
    return jcall("ratetc", pri=pri, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, q=q,
                 nboot=nboot, seed=seed, level=level)


def poltr(x: Any, y: Any = None, d: Any = None, m1: Any = None, m0: Any = None,
          ps: Any = None, score: Any = None, cost: Any = 0, depth: Any = 2, minnode: Any = 1,
          bins: Any = 256) -> Any:
    r"""Exhaustive policy tree of depth 1 or 2 on doubly robust scores.

    Over axis-aligned trees of the given depth (cuts at the distinct values
    of each column, or at ``bins`` type-1 quantiles), the tree and the
    leaf actions maximising :math:`\sum_i \Gamma_{i, a(\ell(X_i))} - c`
    (Athey and Wager 2021; Zhou, Athey and Wager 2023). The in-sample value
    is optimistic: value the rule on other rows with ``polval()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The covariates: a numeric matrix or a data frame of numeric columns, one row
        per observation. For ``print()``, a result of ``poltr()``.
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    m1
        The predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1.
    score
        ``NULL``, or the matrix of doubly robust scores, one row per observation and
        one column per action (untreated then treated for two), or the result of
        ``dmlx()`` with ``arm = TRUE`` (its ``score``).
    cost
        The cost of treatment in units of the outcome: one number or one per row; with
        more than two actions one per action or a matrix as ``score``. Default 0.
    depth
        The depth of the tree: 1 or 2 (the default).
    minnode
        The fewest rows in a leaf: a whole number, at least 1. Default 1.
    bins
        The most cut points tried per covariate: a whole number, at least 2; ``Inf``
        for every distinct value. Default 256.

    .. rdoc end

    Returns
    -------
    Record with ``tree``, ``pred``, ``total``, ``value``, ``base``,
    ``depth``, ``exact``, ``names``.


    .. rdoc begin

    Notes
    -----

    The value reported is that of the tree on the rows it was found on and is
    optimistic: learn on one part of the data and evaluate ``predict()`` of the other
    part with ``polval()``. The function does not fit the nuisances, grows no tree
    deeper than 2, and does not prune by cross-validation.

    **Setting, notation and objective**

    Row :math:`i = 1, \dots, n` has covariates :math:`X_i \in R^p` and scores
    :math:`\Gamma_{ia}`, :math:`a = 1, \dots, A`, whose expectation given :math:`X_i` is
    the mean potential outcome :math:`E[Y_i(a) \mid X_i]` (for two actions the AIPW
    scores :math:`\Gamma_{i0}, \Gamma_{i1}` of ``polval()``, action 1 untreated and
    action 2 treated; valid under SUTVA, unconfoundedness and overlap with cross-fitted
    nuisances). With costs :math:`c_{ia}` and :math:`\Pi_L` the trees of depth at most
    :math:`L` whose nodes split on one covariate, :math:`x_j \le c` to the left, and
    whose leaves each name one action,

    .. math::

       \hat\pi = \operatorname{arg\,max}_{\pi \in \Pi_L} \sum_{i = 1}^n \{\Gamma_{i \pi(X_i)} - c_{i \pi(X_i)}\}.

    The population counterpart is the policy of the class with the largest value
    :math:`V(\pi)` of ``polval()``; the regret of :math:`\hat\pi` against it falls at
    the rate :math:`n^{-1/2}` (Athey and Wager 2021; Zhou et al. 2023).

    **Algorithm**

    Each covariate is cut between neighbouring distinct values; a covariate with more
    than ``bins`` distinct values is cut at ``bins`` quantiles (type 1, so every cut is
    a data value) and the tree is then the best over those cuts only (``exact`` is
    ``FALSE``). A leaf takes the action of largest score sum (the first of equals).
    Depth 1: for each covariate, the score sums by bin and their running sums give the
    value of every cut,
    :math:`\max_a \sum_{x_{ij} \le c} \Gamma_{ia} + \max_a \sum_{x_{ij} > c} \Gamma_{ia}`, in
    :math:`O(n + A B)` with :math:`B` bins. Depth 2: for each pair of covariates
    :math:`(j, h)` the :math:`B \times B` table of score sums by bin of both gives, by
    running sums over the bins of :math:`j`, the best split on :math:`h` of each side
    of every cut of :math:`j`; the root cut maximises the sum of its two sides' best
    values, each side being a leaf when no split of it does better. Cost
    :math:`O(p^2 (n + A B^2))`; the search is exhaustive and the optimum global over the
    cuts considered. A split is made only where it strictly improves the sum; among
    equal splits the first covariate and smallest cut win; a split whose two leaves
    take the same action is removed. Each leaf holds at least ``minnode`` rows.

    **Assumptions**

    The tree maximises the scores it is given; it estimates the best policy of the
    class only when the scores are unbiased for :math:`E[Y_i(a) \mid X_i]`, which for the
    AIPW scores assumes SUTVA, unconfoundedness given :math:`X_i`, overlap
    (:math:`\hat e` away from 0 and 1) and cross-fitted nuisances (Athey and Wager
    2021). No standard error is attached to ``value``; it is an in-sample, optimistic
    value.

    **Edge cases**

    Missing values are refused. A constant covariate offers no split. With no improving
    split the tree is one leaf: the best single action. The tree does not depend on the
    order of the rows, and depends on each covariate only through the order of its
    values (the reported cuts are data values).

    **References**

    Athey, S. and Wager, S. (2021). Policy learning with observational data.
    *Econometrica*, 89(1), 133-161. `https://doi.org/10.3982/ECTA15732
    <https://doi.org/10.3982/ECTA15732>`__

    Zhou, Z., Athey, S. and Wager, S. (2023). Offline multi-action policy learning:
    generalization and optimization. *Operations Research*, 71(1), 148-183.
    `https://doi.org/10.1287/opre.2022.2271 <https://doi.org/10.1287/opre.2022.2271>`__

    .. rdoc end

    Examples
    --------
    >>> r = poltr(x=[1, 2, 3, 4, 5, 6, 7, 8],
    ...           score=[[0, -1], [0, -2], [0, -1], [0, 3], [0, 2], [0, -1], [0, 4], [0, 1]],
    ...           depth=1)
    >>> r["tree"]["cut"][0], r["total"]
    (3.0, 9.0)
    """
    return jcall("poltr", x=x, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, cost=cost,
                 depth=depth, minnode=minnode, bins=bins)


def cstcrv(pri: Any, y: Any = None, d: Any = None, m1: Any = None, m0: Any = None,
           ps: Any = None, score: Any = None, cost: Any = 1, q: Any = None, nboot: Any = 200,
           seed: Any = 1, level: Any = 0.95) -> Any:
    r"""Gain against cost of treating rows in order of priority.

    Cumulative effect scores and costs per row at the shares ``q``, and the
    area between the normalised gain-cost curve and the diagonal, with
    half-sample standard errors (Sun, Du and Wager 2021, arXiv 2103.11066v1).


    .. rdoc begin

    Parameters
    ----------
    pri
        The priority of each row: larger is treated first (for a budget, the predicted
        effect over the predicted cost).
    y
        The outcome: one finite number per row. Not needed with ``score``.
    d
        The treatment received: 0 or 1 per row. Not needed with ``score``.
    m1
        The predicted outcome of each row if treated.
    m0
        The predicted outcome of each row if untreated.
    ps
        The probability of treatment of each row (one number for a trial), above 0 and
        below 1.
    score
        ``NULL`` (the scores are formed from ``y``, ``d``, ``m1``, ``m0`` and ``ps``),
        or the doubly robust scores: a matrix of two columns (untreated, treated), the
        vector of their differences, or the result of ``dmlx()`` with ``arm = TRUE`` (its
        ``score``).
    cost
        The cost of treating each row, or a score of it: one number for every row or
        one per row, none negative. Default ``1``.
    q
        The shares treated at which the curve is reported: above 0, at most 1. Default
        ``seq(0.1, 1, 0.1)``.
    nboot
        The half-sample replicates: a whole number, 0 or 1 for no standard errors.
        Default ``200``.
    seed
        The seed of the replicates; the random number state is restored afterwards.
        Default ``1``.
    level
        The level of the intervals: above 0, below 1. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``curve``, ``est``, ``tot``, ``n``, ``nboot``, ``level``.


    .. rdoc begin

    Notes
    -----

    The priority must be fitted on rows other than those evaluated (the function cannot
    check this). The function does not fit the rule, the effects or the costs, and does
    not choose the budget. With one cost for every row the cost curve is the Qini curve
    of ``ratetc()``.

    **Setting and notation**

    Row :math:`i` has covariates :math:`X_i`, potential outcomes :math:`Y_i(0), Y_i(1)`
    (SUTVA), a cost of treatment :math:`C_i \ge 0` and a priority :math:`S_i = S(X_i)` with
    distribution function :math:`F_S`. Treating the share :math:`u` of highest priority
    gains and costs, per row of the population,

    .. math::

       G(u) = E[\{Y_i(1) - Y_i(0)\}\, 1\{F_S(S_i) \ge 1 - u\}], \quad K(u) = E[C_i\, 1\{F_S(S_i) \ge 1 - u\}].

    The cost curve is the path :math:`(K(u), G(u))`; a rule is better the higher its
    curve at a given spend. Under a budget :math:`B` the rule treats up to the share
    :math:`u_B` with :math:`K(u_B) = B`; Sun, Du and Wager (2021) show that the ranking
    :math:`S(x) = \tau(x) / \gamma(x)`, effect over expected cost
    :math:`\gamma(x) = E[C_i \mid X_i = x]`, maximises the gain for every budget. The area

    .. math::

       A = \int_0^1 \left\{\frac{G(u)}{G(1)} - \frac{K(u)}{K(1)} \right\} d\,\frac{K(u)}{K(1)}

    between the normalised curve and the diagonal (the curve of a rule that ignores the
    covariates) summarises it: above 0 when the rule buys gain faster than at random.

    **Estimator**

    With effect scores :math:`\hat\Gamma_i` (see ``blproj()``) and costs :math:`c_i`
    sorted by decreasing priority (rows of equal priority each given the means of their
    tie),

    .. math::

       \hat G(j / n) = \frac{1}{n} \sum_{i \le j} \hat\Gamma_{(i)}, \quad \hat K(j / n) = \frac{1}{n} \sum_{i \le j} c_{(i)},

    interpolated within the next row at a share :math:`u` of ``q`` that is not a
    multiple of :math:`1 / n`, as the TOC of ``ratetc()``. The area is the trapezoid rule
    over the points :math:`(x_j, y_j) = (\hat K(j / n) / \hat K(1), \hat G(j / n) / \hat G(1))`,
    :math:`j = 0, \dots, n`:

    .. math::

       \hat A = \sum_{j = 1}^n (x_j - x_{j - 1})\, \frac{y_j + y_{j - 1}}{2} - \frac{1}{2}.

    With equal costs and no ties :math:`\hat A` is the Qini coefficient of ``ratetc()``
    over the mean score. The normalisation by :math:`\hat G(1)`, the mean score, makes
    the area unstable when the average effect is near 0; the curve itself is not
    normalised.

    ``cost`` is the cost of treating each row when it is known for every row. When the
    cost is seen only for treated rows (it depends on their take-up), pass a score
    whose expectation given :math:`X_i` is :math:`\gamma(X_i)`, such as the
    inverse-probability weighted :math:`D_i C_i / e(X_i)` the tutorial uses.

    **Standard errors, intervals and test**

    As in ``ratetc()``: ``nboot`` half-samples of :math:`\lfloor n / 2 \rfloor` rows
    without replacement, the standard error the standard deviation of the replicates,
    normal intervals; for the area, ``z`` and the two-sided normal ``p`` of
    :math:`H_0: A = 0`. The bands are pointwise, for the gain at a fixed share. Validity
    needs unconfoundedness, overlap, cross-fitted nuisances and a priority fitted on
    other rows.

    **Algorithm**

    (1) The scores (or ``score``) and costs; (2) the rows ordered by decreasing
    priority with ties averaged; (3) the cumulative sums, the curves at ``q`` by
    interpolation and the trapezoid area; (4) the same on ``nboot`` half-samples drawn
    at ``seed``. :math:`O(n \log n)` per replicate.

    **Assumptions**

    Unconfoundedness, overlap, independent rows, nuisances cross-fitted and a priority
    fitted on other rows; costs known (or estimated without bias) for every row. The
    half-sample standard error is for a sample of size :math:`n` by the scaling of the
    half-sample bootstrap; it ignores the error of the fitted priority.

    **Edge cases**

    Missing values are refused, as are negative costs and a total cost of 0, and fewer
    than four rows. A mean score of exactly 0 gives an area that is not a number.
    Constant priorities give the diagonal (area 0).

    **References**

    Sun, H., Du, S. and Wager, S. (2021). Treatment allocation under uncertain costs.
    arXiv:2103.11066v1. `https://doi.org/10.48550/arXiv.2103.11066
    <https://doi.org/10.48550/arXiv.2103.11066>`__

    Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal Inference
    Tutorial* (version of 11 May 2023).
    `https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/
    <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>`__

    .. rdoc end

    Examples
    --------
    >>> r = cstcrv(pri=[6, 5, 4, 3, 2, 1], score=[4, 3, -1, 2, -2, 0], nboot=0)
    >>> list(r)
    ['curve', 'est', 'tot', 'n', 'nboot', 'level']
    """
    return jcall("cstcrv", pri=pri, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, cost=cost, q=q,
                 nboot=nboot, seed=seed, level=level)


def cfrst(y: Any = None, d: Any = None, x: Any = None, fold: Any = None, m: Any = None,
          ps: Any = None, score: Any = None, newx: Any = None, ntree: Any = 500,
          mtry: Any = None, minnode: Any = 5, frac: Any = 0.5, hon: Any = True, imb: Any = 0.05,
          trim: Any = 0.01, seed: Any = 1, level: Any = 0.95) -> Any:
    r"""Causal forest with cross-fitted (out-of-fold) effects.

    For each fold, honest trees grown on the other folds' residuals
    :math:`\tilde Y = Y - \hat m(X)`, :math:`\tilde D = D - \hat e(X)` split
    by the gradient criterion of generalized random forests; the effect at
    :math:`x` is

    .. math::

       \hat\tau(x) = \frac{\sum_i\alpha_i(x)(\tilde D_i - \bar D_\alpha)
       (\tilde Y_i - \bar Y_\alpha)}{\sum_i\alpha_i(x)(\tilde D_i - \bar D_\alpha)^2},

    :math:`\alpha_i(x)` the forest weights over the estimation half of each
    tree; the variance by the bootstrap of little bags with the debiasing of
    'grf'. With ``score`` the honest regression forest of :math:`\Gamma_i`
    (a doubly robust learner). Without ``m`` and ``ps`` the nuisances are
    random forests fitted on the training folds. Athey, Tibshirani and
    Wager (2019), Annals of Statistics 47(2), 1148-1178.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome, one finite number per row. Not needed with ``score``.
    d
        The treatment, 0 or 1 per row, both present. Not needed with ``score``.
    x
        The covariates: a numeric matrix or data frame of numeric columns, one row per
        observation. For ``print()``, a result of ``cfrst()``.
    fold
        The fold of each row (numbers, or labels), at least two folds.
    m
        ``NULL`` (random forests estimate both nuisances), or the predicted outcome
        :math:`\hat m(X_i)` of each row (out of fold); with ``ps``.
    ps
        ``NULL`` (estimated with ``m``), or the propensity of each row, above 0 and
        below 1; with ``m``.
    score
        ``NULL`` (the R-learner forest on ``y`` and ``d``), or doubly robust scores: an
        n x 2 matrix (untreated, treated), a vector of effect scores, or the result of
        ``dmlx()`` with ``arm = TRUE`` (its ``score``); ``y``, ``d``, ``m`` and ``ps``
        are then not used.
    newx
        ``NULL`` (no ``new`` in the result), or a matrix with the columns of ``x``:
        effects there from the mean of the fold forests.
    ntree
        Trees per forest, at least 2 (rounded up to even). Default ``500``.
    mtry
        Columns tried at each split; ``NULL`` is ``min(ceiling(sqrt(p) + 20), p)``.
    minnode
        The smallest number of rows of a child (and of rows on each side of the mean
        treatment residual in it). Default ``5``.
    frac
        The share :math:`f` of the training rows in each tree, above 0 and at most 0.5.
        Default ``0.5``.
    hon
        ``TRUE`` for honest trees. Default ``TRUE``.
    imb
        The smallest share of a node each child must hold, at least 0 and below 0.5.
        Default ``0.05``.
    trim
        The clipping of the forest propensities, at least 0 and below 0.5 (not applied
        to ``ps``). Default ``0.01``.
    seed
        A whole number: the seeds of the nuisance forests are ``seed + k`` and of the
        causal forests ``seed + 1000 + k``. The forests draw from their own generator: R's
        random state is not used. Default ``1``.
    level
        The confidence level of each interval. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``tau``, ``var``, ``lo``, ``hi``, ``ate``, ``score``,
    ``pred``, ``imp``, ``fold``, ``mthd``, ``level`` and with ``newx``
    ``new``.

    .. rdoc begin

    Notes
    -----

    It is a compact implementation of the method, not a port of 'grf': the effects
    agree with ``grf::causal_forest()`` in distribution, not digit for digit (cut
    points at no more than 256 quantiles per column, its own random numbers, no local
    linear correction, no tuning, no clusters or sample weights, and an empty honest
    leaf is replaced by its deepest ancestor holding estimation rows). It does not
    choose a policy (``poltr()`` does) and does not test calibration (``catcal()``
    does).

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` are independent draws of :math:`(X_i, D_i, Y_i)`,
    :math:`X_i \in \mathbb{R}^p`, :math:`D_i \in \{0, 1\}`, :math:`Y_i = Y_i(D_i)` (SUTVA).
    The estimand is

    .. math::

       \tau(x) = E[Y_i(1) - Y_i(0) \mid X_i = x].

    With :math:`m(x) = E[Y_i \mid X_i = x]` and :math:`e(x) = P(D_i = 1 \mid X_i = x)`,
    unconfoundedness gives Robinson's form
    :math:`Y_i - m(X_i) = \tau(X_i)\{D_i - e(X_i)\} + \varepsilon_i`,
    :math:`E[\varepsilon_i \mid X_i, D_i] = 0`.

    **Cross-fitting and nuisances**

    The rows are split by ``fold`` into :math:`K \ge 2` folds. For fold :math:`k` every
    forest is grown on the rows outside fold :math:`k` (the training rows :math:`T_k`)
    and predicts at the rows of fold :math:`k`; the effect of row :math:`i` therefore
    depends on no outcome of its own fold. Unless ``m`` and ``ps`` are given,
    :math:`\hat m` and :math:`\hat e` are random forests (``rfor()``, ``ntree`` trees,
    ``mtry`` columns, seed ``seed + k``) of :math:`Y` and of :math:`D` on :math:`X` over
    :math:`T_k`: out-of-bag predictions at the training rows, ordinary predictions at
    fold :math:`k`; :math:`\hat e` is clipped to :math:`[t, 1 - t]` with :math:`t` =
    ``trim``. Given ``m`` and ``ps``, they are used as they are at every row. The
    residuals are :math:`\tilde Y_i = Y_i - \hat m(X_i)` and
    :math:`\tilde D_i = D_i - \hat e(X_i)`.

    **Trees**

    Each forest has :math:`B` trees (``ntree``, rounded up to an even number) in
    :math:`B/2` little bags. A little bag is a draw without replacement of
    :math:`\lfloor N/2 \rfloor` of the :math:`N` training rows; each of its two trees
    takes :math:`s = \max(2, \min(\lfloor N/2 \rfloor, \lfloor f N \rfloor))` of its rows
    (:math:`f` = ``frac``). With ``hon = TRUE`` the first :math:`\lceil s/2 \rceil` of them
    place the splits and only the other :math:`\lfloor s/2 \rfloor` (the estimation rows)
    enter the leaves: no row both chooses a split and estimates an effect in the same
    tree. With ``hon = FALSE`` all :math:`s` rows do both. Candidate cuts of a column are
    its distinct values among the :math:`N` rows, or, when there are more than 256, its
    type-1 sample quantiles at :math:`b/256`, :math:`b = 1, \dots, 256`; a row goes left
    when :math:`x_{ij} \le c`. At a node :math:`P` with :math:`n_P` splitting rows, means
    :math:`\bar D_P, \bar Y_P` of the residuals and
    :math:`\hat\beta_P = \sum_P (\tilde D_i - \bar D_P)(\tilde Y_i - \bar Y_P) / \sum_P (\tilde D_i - \bar D_P)^2`,
    the pseudo-outcomes are

    .. math::

       \rho_i = (\tilde D_i - \bar D_P)\{\tilde Y_i - \bar Y_P - (\tilde D_i - \bar D_P)\hat\beta_P\}

    (the influence of row :math:`i` on :math:`\hat\beta_P` up to a factor common to the
    node), and among ``mtry`` columns drawn at random the cut maximising

    .. math::

       \Delta(L, R) = \frac{(\sum_{i \in L} \rho_i)^2}{n_L} + \frac{(\sum_{i \in R} \rho_i)^2}{n_R}

    is taken (the gradient criterion of Athey, Tibshirani and Wager 2019, sect. 2.3),
    subject to each child holding at least :math:`\lceil a\, n_P \rceil` rows (:math:`a` =
    ``imb``, at least 1), at least ``minnode`` rows, and at least ``minnode`` rows with
    :math:`\tilde D_i > \bar D_P` and ``minnode`` with :math:`\tilde D_i \le \bar D_P`. A node
    with fewer than ``2 * minnode`` splitting rows, no variation in :math:`\tilde D`, or
    no admissible cut with :math:`\Delta > 0` is a leaf. With a score matrix the forest
    is grown on :math:`\Gamma_i = \Gamma_{i1} - \Gamma_{i0}` alone:
    :math:`\rho_i = \Gamma_i - \bar\Gamma_P`, and only the counts constrain a cut.

    **Estimate**

    Let :math:`L_b(x)` be the leaf of tree :math:`b` that :math:`x` falls in (or its
    deepest ancestor holding estimation rows, when it holds none) and
    :math:`\bar u_b(x)` the mean over its estimation rows of
    :math:`u \in \{\tilde D, \tilde Y, \tilde D^2, \tilde D \tilde Y\}`; with
    :math:`\bar u(x) = B^{-1} \sum_b \bar u_b(x)` (the forest weights
    :math:`\alpha_i(x) = B^{-1} \sum_b 1\{i \in L_b(x)\} / |L_b(x)|`),

    .. math::

       \hat\tau(x) = \frac{\overline{\tilde D \tilde Y}(x) - \bar{\tilde D}(x)\, \bar{\tilde Y}(x)}{\overline{\tilde D^2}(x) - \bar{\tilde D}(x)^2} = \frac{\sum_i \alpha_i(x) (\tilde D_i - \bar D_\alpha) (\tilde Y_i - \bar Y_\alpha)}{\sum_i \alpha_i(x) (\tilde D_i - \bar D_\alpha)^2},

    ``NA`` when the denominator is below :math:`10^{-12}`. With scores,
    :math:`\hat\tau(x) = \sum_i \alpha_i(x) \Gamma_i`. A row of fold :math:`k` takes its
    effect from the forest of fold :math:`k`; a row of ``newx`` takes the mean of the
    effects and of the variances of the :math:`K` fold forests.

    **Variance and interval**

    The bootstrap of little bags (Athey, Tibshirani and Wager 2019, sect. 4; Sexton and
    Laake 2009). For tree :math:`b` let
    :math:`\psi_b = \{\bar r_b - \bar{\tilde D}(x)\, \bar q_b\} / \{\overline{\tilde D^2}(x) - \bar{\tilde D}(x)^2\}`
    with :math:`\bar r_b, \bar q_b` the leaf means of
    :math:`\tilde D_i(\tilde Y_i - \tilde D_i \hat\tau - \hat\mu)` and
    :math:`\tilde Y_i - \tilde D_i \hat\tau - \hat\mu`,
    :math:`\hat\mu = \bar{\tilde Y}(x) - \bar{\tilde D}(x) \hat\tau` (with scores
    :math:`\psi_b = \bar\Gamma_b - \hat\tau`). Over the :math:`G` little bags :math:`g`
    whose two trees both reach :math:`x`, :math:`\bar\psi_g` the mean of their two
    :math:`\psi_b`,

    .. math::

       V_B = G^{-1} \sum_g \bar\psi_g^2, \quad V_W = (2G)^{-1} \sum_b \psi_b^2 - V_B, \quad \hat V = V_B - V_W,

    and the reported variance is the posterior mean of :math:`\hat V` under a flat prior
    on :math:`[0, \infty)` with a normal error of standard deviation
    :math:`s = \max(V_B, V_W) \sqrt{2/G}`: :math:`\hat V + s\, \phi(\hat V / s) / \Phi(\hat V / s)`
    (the debiasing of 'grf'). It is ``NA`` with fewer than two little bags. The
    nuisances are treated as known. The interval is
    :math:`\hat\tau \pm z_{1 - (1 - level)/2} \sqrt{\widehat{var}}`; its coverage is
    asymptotic and in practice below nominal where :math:`\tau` varies sharply (the
    forest's bias is not in the variance).

    **Average effect and scores**

    With nuisances, :math:`\hat m_0 = \hat m - \hat e \hat\tau`,
    :math:`\hat m_1 = \hat m + (1 - \hat e) \hat\tau` (all out of fold) and the AIPW scores
    :math:`\Gamma_{i1} = \hat m_1 + D_i (Y_i - \hat m_1)/\hat e`,
    :math:`\Gamma_{i0} = \hat m_0 + (1 - D_i)(Y_i - \hat m_0)/(1 - \hat e)`; the average effect is
    :math:`n^{-1} \sum_i (\Gamma_{i1} - \Gamma_{i0})` with standard error
    :math:`sd(\Gamma_{i1} - \Gamma_{i0}) / \sqrt{n}` and a normal interval. With ``score``
    the same is computed from the scores given.

    **Algorithm**

    For each fold :math:`k`: (1) the nuisance forests on :math:`T_k` (seed ``seed + k``)
    and the residuals; (2) the causal forest of the section Trees on :math:`T_k` (seed
    ``seed + 1000 + k``), each tree grown greedily by the gradient criterion until no node
    can be split; (3) the estimate and its variance at the rows of fold :math:`k`, as
    above. Then the AIPW scores and the average effect over all rows. No iterative
    fitting: each tree is a fixed number of greedy splits. Cost about
    :math:`O(K B\, \mathrm{mtry}\, N \log N)`.

    **Assumptions**

    Unconfoundedness (:math:`\{Y_i(0), Y_i(1)\}` independent of :math:`D_i` given
    :math:`X_i`), overlap (:math:`e(x)` bounded away from 0 and 1), and for the
    forest's consistency and normality the conditions of Athey, Tibshirani and Wager
    (2019): honesty, subsamples of size :math:`s \to \infty` with :math:`s/N \to 0`, splits
    that keep a share of the rows on each side (``imb``) and randomised columns. A
    forest grown with ``hon = FALSE`` has no such guarantee and its variances are too
    small.

    **Variable importance**

    The split counts of every fold's forest at depths :math:`k = 1, \dots, 4`, as shares
    :math:`f_{kj}` of the splits at depth :math:`k`, weighted by :math:`k^{-2}`:
    :math:`\sum_k k^{-2} f_{kj} / \sum_k k^{-2}` (as ``grf::variable_importance()`` with its
    defaults). It describes the forest, not the importance of a column for the effect.

    **References**

    Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
    Annals of Statistics*, 47(2), 1148-1178. `https://doi.org/10.1214/18-AOS1709
    <https://doi.org/10.1214/18-AOS1709>`__

    Nie, X. and Wager, S. (2021). Quasi-oracle estimation of heterogeneous treatment
    effects. *Biometrika*, 108(2), 299-319. `https://doi.org/10.1093/biomet/asaa076
    <https://doi.org/10.1093/biomet/asaa076>`__

    Kennedy, E. H. (2023). Towards optimal doubly robust estimation of heterogeneous
    causal effects. *Electronic Journal of Statistics*, 17(2), 3008-3049.
    `https://doi.org/10.1214/23-EJS2157 <https://doi.org/10.1214/23-EJS2157>`__

    Wager, S. and Athey, S. (2018). Estimation and inference of heterogeneous treatment
    effects using random forests. *Journal of the American Statistical Association*,
    113(523), 1228-1242. `https://doi.org/10.1080/01621459.2017.1319839
    <https://doi.org/10.1080/01621459.2017.1319839>`__

    Sexton, J. and Laake, P. (2009). Standard errors for bagged and random forest
    estimators. *Computational Statistics and Data Analysis*, 53(3), 801-811.
    `https://doi.org/10.1016/j.csda.2008.08.007
    <https://doi.org/10.1016/j.csda.2008.08.007>`__

    .. rdoc end

    """
    return jcall("cfrst", y=y, d=d, x=x, fold=fold, m=m, ps=ps, score=score, newx=newx,
                 ntree=ntree, mtry=mtry, minnode=minnode, frac=frac, hon=hon, imb=imb,
                 trim=trim, seed=seed, level=level)


def ctrhon(x: Any, y: Any = None, d: Any = None, m1: Any = None, m0: Any = None,
           ps: Any = None, score: Any = None, split: Any = None, frac: Any = 0.5,
           depth: Any = 3, minnode: Any = 10, seed: Any = 1, level: Any = 0.95) -> Any:
    r"""Honest causal tree on effect scores.

    Greedy splits on the training rows maximising the honest criterion of
    Athey and Imbens (2016, PNAS 113(27), 7353-7360) for a regression of
    the scores,

    .. math::

       Q(\Pi) = \frac{1}{N^{tr}}\sum_\ell n_\ell\bar\Gamma_\ell^2
       - \Big(\frac{1}{N^{tr}} + \frac{1}{N^{est}}\Big)\sum_\ell S^2_\ell,

    then leaf effects from the estimation rows only: mean score,
    :math:`s_\ell/\sqrt{m_\ell}`, normal interval. No row both places a split
    and estimates a leaf. Not pruned by cross-validation.


    .. rdoc begin

    Parameters
    ----------
    x
        The covariates: a numeric matrix or data frame of numeric columns, one row per
        observation. For ``print()``, a result of ``ctrhon()``.
    y
        The outcome; not needed with ``score``.
    d
        The treatment, 0 or 1; not needed with ``score``.
    m1
        ``NULL`` (only with ``score``), or the predicted outcome of each row if
        treated.
    m0
        ``NULL`` (only with ``score``), or the predicted outcome of each row if
        untreated.
    ps
        ``NULL`` (only with ``score``), or the probability of treatment of each row
        (one number for a trial), above 0 and below 1.
    score
        ``NULL`` (scores from ``y``, ``d``, ``m1``, ``m0`` and ``ps``), or the doubly
        robust scores: an n x 2 matrix (untreated, treated), a vector of effect scores,
        or the result of ``dmlx()`` with ``arm = TRUE`` (its ``score``).
    split
        ``NULL`` (a random share ``frac``), or ``TRUE`` for each training row and
        ``FALSE`` for each estimation row.
    frac
        Without ``split``, the share of rows drawn at random for training, above 0 and
        below 1. Default ``0.5``.
    depth
        The largest depth, a whole number from 0 (one leaf). Default ``3``.
    minnode
        The fewest training rows of a leaf, at least 2. Default ``10``.
    seed
        The seed of the draw of the training rows; R's random state is restored
        afterwards. Default ``1``.
    level
        The confidence level of each interval. Default 0.95.

    .. rdoc end

    Returns
    -------
    Record with ``tree``, ``tau``, ``leaf``, ``split``, ``crit``,
    ``names``, ``level``.

    .. rdoc begin

    Notes
    -----

    The scores come from the nuisances (``m1``, ``m0``, ``ps``), cross-fitted elsewhere
    (the ``pred`` of ``dmlx()`` or ``cfrst()``), or are given. In a trial with known
    probability :math:`p` of treatment, ``m1 = 0``, ``m0 = 0``, ``ps = p`` gives the
    transformed outcome :math:`Y_i (D_i - p) / \{p (1 - p)\}` of Athey and Imbens (2016, sect.
    3.4). The tree is not pruned by cross-validation as in Athey and Imbens (2016):
    only ``depth``, ``minnode`` and the variance term of the criterion limit it, and on
    data without heterogeneity the greedy search still splits (the largest of many cut
    gains exceeds the variance charge); the honest estimates stay valid, the leaves
    then showing similar effects. The splits are greedy, one at a time; it is one tree,
    so its splits are unstable across samples (``cfrst()`` averages many). It does not
    use the within-leaf treated and control variances of the "CT" criterion of
    'causalTree': the criterion is that of an honest regression tree on the scores.

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` carry covariates :math:`X_i \in \mathbb{R}^p` and an effect
    score :math:`\Gamma_i = \Gamma_{i1} - \Gamma_{i0}` with
    :math:`E[\Gamma_i \mid X_i] = \tau(X_i)`, the conditional average treatment effect,
    when the nuisances are right (the scores of ``polval()``: unconfoundedness and
    overlap). A tree :math:`\Pi` is a partition of the covariate space into leaves
    :math:`\ell`; its estimand in leaf :math:`\ell` is
    :math:`\tau_\ell = E[\Gamma_i \mid X_i \in \ell]`, the average effect there. The rows are
    split into training rows :math:`S^{tr}` (:math:`N^{tr}` of them; ``split``, or a
    random share ``frac``) and estimation rows :math:`S^{est}` (:math:`N^{est}`).

    **Criterion and algorithm**

    For a partition :math:`\Pi` with, over the training rows of leaf :math:`\ell`,
    :math:`n_\ell` rows, mean :math:`\bar\Gamma_\ell` and variance :math:`S^2_\ell`
    (divisor :math:`n_\ell - 1`), the honest criterion of Athey and Imbens (2016) is

    .. math::

       Q(\Pi) = -\widehat{\mathrm{EMSE}}(\Pi) = \frac{1}{N^{tr}} \sum_\ell n_\ell \bar\Gamma_\ell^2 - \left(\frac{1}{N^{tr}} + \frac{1}{N^{est}}\right) \sum_\ell S^2_\ell,

    an estimate, unbiased up to a term that does not depend on :math:`\Pi`, of minus
    the expected squared error of the honest leaf means as estimates of
    :math:`\tau(X_i)`: the first term rewards leaves whose means differ, the second
    charges the variance of estimating each leaf on the estimation rows. Starting from
    one leaf, each leaf at depth below ``depth`` is split at the cut
    :math:`x_{\cdot j} \le c` (:math:`c` a value of column :math:`j` among the leaf's
    training rows, below its largest) that most increases :math:`Q`, among cuts leaving
    at least ``minnode`` training rows on each side; it is split only when the increase
    is positive. Ties go to the first column and the smallest cut. The estimation rows
    play no part. The cost is :math:`O(p\, n \log n)` per level.

    **Estimates, variance and intervals**

    In leaf :math:`\ell` with :math:`m_\ell` estimation rows,

    .. math::

       \hat\tau_\ell = \frac{1}{m_\ell} \sum_{i \in S^{est}, X_i \in \ell} \Gamma_i, \quad \widehat{se}_\ell = \frac{s_\ell}{ \sqrt{m_\ell}},

    :math:`s_\ell` their standard deviation (divisor :math:`m_\ell - 1`), and the
    interval :math:`\hat\tau_\ell \pm z_{1 - (1 - level)/2} \widehat{se}_\ell`. Conditional on
    the training rows the tree is fixed, so with independent rows the estimate is
    unbiased for the leaf mean of the scores and the interval is asymptotically valid;
    the scores' nuisances are treated as known (cross-fitted, they add a term of
    smaller order). A leaf with no estimation row has ``NA``, with one an ``NA``
    standard error. The intervals are not adjusted for the number of leaves.

    **Assumptions**

    The scores have conditional mean :math:`\tau(X_i)` (unconfoundedness, overlap,
    nuisances fitted without the rows' outcomes), the rows are independent, and the
    split between training and estimation rows is random. The leaf estimands are
    defined by the fitted tree: they are averages over leaves chosen by the data, not
    effects of the covariates that define them.

    **References**

    Athey, S. and Imbens, G. (2016). Recursive partitioning for heterogeneous causal
    effects. *Proceedings of the National Academy of Sciences*, 113(27), 7353-7360.
    `https://doi.org/10.1073/pnas.1510489113
    <https://doi.org/10.1073/pnas.1510489113>`__

    Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal Inference
    Tutorial* (version of 11 May 2023).
    `https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/
    <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>`__

    .. rdoc end

    """
    return jcall("ctrhon", x=x, y=y, d=d, m1=m1, m0=m0, ps=ps, score=score, split=split,
                 frac=frac, depth=depth, minnode=minnode, seed=seed, level=level)


def mcnnm(y: Any, unit: Any, time: Any, trt: Any, lam: Any = None, nlam: Any = 10,
          nfold: Any = 5, tol: Any = 1e-6, maxit: Any = 5000, seed: Any = 1) -> Any:
    r"""Matrix completion with a nuclear-norm penalty for panel data.

    Untreated outcomes :math:`Y_{it}(0) = L_{it} + \Gamma_i + \Delta_t + \varepsilon_{it}`
    fitted on the untreated cells :math:`\mathcal O` by

    .. math::

       \min_{L,\Gamma,\Delta}\frac{1}{|\mathcal O|}\sum_{\mathcal O}
       (Y_{it} - L_{it} - \Gamma_i - \Delta_t)^2 + \lambda\lVert L\rVert_*

    (block descent: means for the effects, a soft-impute step with
    threshold :math:`\lambda|\mathcal O|/2` for :math:`L`); the effect is the
    mean of :math:`Y_{it} - \hat Y_{it}(0)` over treated cells. ``lam`` by
    cross-validation over held-out untreated cells unless given. No
    standard error. Athey, Bayati, Doudchenko, Imbens and Khosravi (2021),
    JASA 116(536), 1716-1730. Doubly robust scores do not apply here.


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome of each row (one row per unit and time), numbers.
    unit
        The unit of each row: labels.
    time
        The period of each row: numbers or labels, sorted by value; each unit at most
        once per period.
    trt
        The treatment of each row: 0 or 1 (or ``FALSE`` or ``TRUE``). Every unit and
        every period needs an untreated row.
    lam
        ``NULL`` (cross-validation) or the penalty :math:`\lambda`, a positive number.
    nlam
        The number of penalties tried, at least 2. Default 10.
    nfold
        The folds of the cross-validation, at least 2. Default 5.
    tol
        The relative change of the fit that stops the iterations. Default ``1e-6``.
    maxit
        The most iterations of one fit. Default 5000.
    seed
        The seed of the folds; R's random state is restored. Default 1.

    .. rdoc end

    Returns
    -------
    Record with ``att``, ``eff``, ``y0``, ``l``, ``unit``, ``time``,
    ``lam``, ``cv``, ``rank``, ``iter``, ``conv``, ``nobs``.

    .. rdoc begin

    Notes
    -----

    It gives no standard error or interval (the paper gives none for the effect; a
    placebo or bootstrap analysis is left to the user), uses no covariates, and does
    not weight cells. It does not take doubly robust scores: the method works on the
    outcome matrix, not on rows with a propensity. The fitted cells of treated units
    after treatment rest on the untreated cells only: the effect is the mean over the
    treated cells, not a population quantity.

    **Setting, notation and estimand**

    Units :math:`i = 1, \dots, N` (the sorted distinct ``unit``) and times
    :math:`t = 1, \dots, T` (the sorted distinct ``time``; text is sorted byte by byte, as
    in the C locale) form an :math:`N \times T` matrix with outcome :math:`Y_{it}` and
    treatment :math:`W_{it} \in \{0, 1\}`; a cell absent from the data is unobserved.
    :math:`\mathcal{O} = \{(i, t): W_{it} = 0\}` is the set of untreated cells present and
    :math:`\mathcal{M}` that of treated cells. The model of the untreated potential
    outcomes is

    .. math::

       Y_{it}(0) = L_{it} + \Gamma_i + \Delta_t + \varepsilon_{it}, \quad E[\varepsilon_{it}] = 0,

    with :math:`L` of low rank, and the estimand the average effect on the treated
    cells
    :math:`\tau = |\mathcal{M}|^{-1} \sum_{(i, t) \in \mathcal{M}} \{Y_{it}(1) - Y_{it}(0)\}`.

    **Estimator**

    For a penalty :math:`\lambda > 0`,

    .. math::

       (\hat L, \hat\Gamma, \hat\Delta) = \arg\min_{L, \Gamma, \Delta} \frac{1}{|\mathcal{O}|} \sum_{(i, t) \in \mathcal{O}} (Y_{it} - L_{it} - \Gamma_i - \Delta_t)^2 + \lambda \lVert L \rVert_*,

    :math:`\lVert L \rVert_*` the sum of the singular values of :math:`L`; the unit and
    time effects are not penalised (the paper's estimator without covariates). Then
    :math:`\hat Y_{it}(0) = \hat L_{it} + \hat\Gamma_i + \hat\Delta_t` for every cell,
    :math:`\hat\tau_{it} = Y_{it} - \hat Y_{it}(0)` for the treated cells, and
    :math:`\hat\tau` their mean. The effects are reported with
    :math:`\sum_t \hat\Delta_t = 0`.

    **Algorithm**

    Block coordinate descent from :math:`L = 0`, :math:`\Gamma = \Delta = 0`. Each iteration
    (i) updates the effects by one sweep of means over :math:`\mathcal{O}`,
    :math:`\Gamma_i = \mathrm{mean}_{t: (i, t) \in \mathcal{O}} (Y_{it} - L_{it} - \Delta_t)`,
    then :math:`\Delta_t` likewise with the new :math:`\Gamma`; (ii) updates :math:`L`
    by one soft-impute step (Mazumder, Hastie and Tibshirani 2010):

    .. math::

       L \leftarrow \mathcal{S}_{\lambda |\mathcal{O}| / 2}\{P_{\mathcal O}(Y - \Gamma 1^\top - 1 \Delta^\top) + P_{\mathcal{O}}^\perp(L)\},

    :math:`P_{\mathcal{O}}` keeping the cells of :math:`\mathcal{O}` and zeroing the
    others, and :math:`\mathcal{S}_s(A) = U \max(\Sigma - s, 0) V^\top` for the singular value
    decomposition :math:`A = U \Sigma V^\top` (the threshold :math:`\lambda |\mathcal{O}| / 2`
    because the loss is divided by :math:`|\mathcal{O}|`). Each step does not increase
    the objective. It stops when the fitted matrix
    :math:`F = \hat L + \hat\Gamma 1^\top + 1 \hat\Delta^\top` changes by less than ``tol``
    relative, :math:`\lVert F_{new} - F_{old} \rVert_F / \max(1, \lVert F_{new} \rVert_F) <`
    ``tol``, or after ``maxit`` iterations (``conv`` is then ``FALSE``). Each iteration
    costs one SVD, :math:`O(N T \min(N, T))`.

    **Choice of the penalty**

    Without ``lam``:
    :math:`\lambda_{max} = 2 \sigma_1\{P_{\mathcal{O}}(Y - \hat\Gamma^0 1^\top - 1 \hat\Delta^{0\top})\} / |\mathcal{O}|`,
    :math:`\sigma_1` the largest singular value and :math:`\hat\Gamma^0, \hat\Delta^0`
    the effects fitted with :math:`L = 0`, the smallest penalty at which :math:`L = 0`
    solves the problem for those effects; the grid is ``nlam`` values from
    :math:`\lambda_{max}` to :math:`\lambda_{max}/100`, equally spaced on the log scale
    (a smaller penalty is reached by giving ``lam``; the iterations slow down as it
    falls). The cells of :math:`\mathcal{O}`, taken time by time and unit by unit
    within a time (sorted), are dealt at random (seed ``seed``) into ``nfold`` folds;
    for each fold the estimator is fitted on the other cells along the grid (each fit
    starting from the previous one) and the mean squared error of
    :math:`Y_{it} - \hat Y_{it}(0)` on the fold's cells recorded; the penalty with the
    least root mean of these errors over the folds is refitted on all of
    :math:`\mathcal{O}`. A unit or time with no cell left in a fold's training cells
    takes the mean effect of the others in that fit.

    **Assumptions**

    The imputation is unbiased when the untreated outcomes follow the model and the
    pattern of treatment is unrelated to :math:`\varepsilon` given
    :math:`L, \Gamma, \Delta` (the treatment may depend on the latent factors in
    :math:`L`); the paper bounds the error of :math:`\hat L` when the untreated cells
    are numerous enough and not too concentrated. With few untreated cells in the rows
    and columns of the treated cells the imputation extrapolates.

    **References**

    Athey, S., Bayati, M., Doudchenko, N., Imbens, G. and Khosravi, K. (2021). Matrix
    completion methods for causal panel data models. *Journal of the American
    Statistical Association*, 116(536), 1716-1730.
    `https://doi.org/10.1080/01621459.2021.1891924
    <https://doi.org/10.1080/01621459.2021.1891924>`__

    Mazumder, R., Hastie, T. and Tibshirani, R. (2010). Spectral regularization
    algorithms for learning large incomplete matrices. *Journal of Machine Learning
    Research*, 11, 2287-2322.

    .. rdoc end

    """
    return jcall("mcnnm", y=y, unit=unit, time=time, trt=trt, lam=lam, nlam=nlam, nfold=nfold,
                 tol=tol, maxit=maxit, seed=seed)
