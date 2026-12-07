# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Cox regression, competing risks, the validation of a risk score and the
dynamic random-effects probit through clab_jrun() (cli/jevt.inc): the
functions of R of the same names, as in ``_j``."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def coxphr(time: Any, event: Any, x: Any, strata: Any = None, clus: Any = None,
           ties: Any = "efron", start: Any = None, w: Any = None, at: Any = None,
           newx: Any = None, coef: Any = None, base: Any = None, level: Any = 0.95,
           maxit: Any = 30, tol: Any = 1e-12) -> Any:
    r"""Cox proportional-hazards regression.

    The arguments and the result are those of R's ``coxphr()``: see its help
    page. ``x`` is a dict of columns (text and logical columns enter as
    indicators of each level but the first, levels sorted byte by byte), a
    list of rows (columns ``x1``, ``x2``, ...) or one list of numbers.
    ``coef`` is a dict from term to number; ``base`` a dict of columns
    ``time``, ``haz`` (and ``strata``).


    .. rdoc begin

    Parameters
    ----------
    time
        The time to the event or to the end of observation: finite numbers from 0, none
        missing.
    event
        1 (or ``TRUE``) where the time is an event and 0 (or ``FALSE``) where it is
        censored; at least one event.
    x
        The covariates: a data frame or list of columns, a numeric matrix, or one
        vector, one row per time. Factor, text and logical columns enter as indicators
        of each level but the first (a factor's levels in their order, text sorted in
        the C locale).
    strata
        ``NULL`` (one stratum) or the stratum of each row: labels. Each stratum has its
        own baseline hazard.
    clus
        ``NULL`` (no clusters: ``var`` is ``nvar``) or the cluster of each row: labels,
        at least two clusters.
    ties
        ``"efron"`` (the default) or ``"breslow"``.
    start
        ``NULL`` (every row at risk from minus infinity), or the time at which each row
        comes under observation: numbers below ``time``. The row is at risk on
        ``(start, time]``.
    w
        ``NULL`` (weight 1) or the weight of each row: positive numbers, frequencies
        without ``clus`` and sampling weights with it.
    at
        ``NULL`` (no absolute risks: ``risk`` is ``NULL``) or the times by which
        ``risk`` gives the absolute risk: finite numbers from 0.
    newx
        ``NULL`` (the rows of the data) or the covariates of the rows ``risk`` is for,
        in the form of ``x`` with the same column names; a text column needs only the
        levels it holds.
    coef
        ``NULL`` (estimate), or coefficients to apply as given: finite numbers named by
        term, as ``coef$term`` of a fit names them.
    base
        With ``coef``, ``NULL`` (Breslow's estimator at ``coef`` in these data) or the
        baseline cumulative hazard at covariates 0 to use for ``risk``: a data frame
        with the columns ``time`` and ``haz`` (and ``strata``), as ``base`` of a fit.
    level
        The confidence level of the intervals: one number strictly between 0 and 1.
        Default ``0.95``.
    maxit
        The most Newton-Raphson iterations: a whole number from - Default ``30``.
    tol
        The relative change of the log-likelihood that ends the iterations: one
        positive number. Default ``1e-12``.

    Returns
    -------
    An object of class ``coxphr``, a list: ``coef``, one row per coefficient (``term``,
    ``est``, ``se``, ``z``, ``p``, ``hr``, ``lo``, ``hi``, the last three the hazard
    ratio and its interval); ``loglik``, a named vector (``null``, ``fit``); ``test``,
    the tests that every coefficient is 0 (``test``: ``"lr"``, ``"score"``, ``"wald"``;
    ``stat``, ``df``, ``p``); ``conc``, a named vector (``c``, ``se``, and the weighted
    numbers of pairs ``con``, ``dis``, ``tie``); ``zph``, the test of proportional
    hazards (``term``, ``chisq``, ``df``, ``p``; the last row ``GLOBAL``); ``base``,
    one row per stratum and event time (``strata``, ``time``, ``nrisk``, the rows at
    risk, ``nevent``, ``haz``, the cumulative hazard at covariates 0, and ``surv``);
    ``sch``, one row per event in order of stratum and time (``strata``, ``time``, then
    a column per coefficient); ``var`` and ``nvar``, the variance matrices (the same
    without ``clus``); ``lp``, :math:`(x_i - \bar x)^\top \hat\beta` for each row;
    ``means``, the column means :math:`\bar x`; ``risk``, ``NULL`` without ``at``,
    otherwise one row per stratum, row and time (``strata``, ``row``, ``time``, ``lp``,
    here :math:`x^\top \hat\beta`, and ``risk``); ``n``, ``nevent``, ``ncl`` (0 without
    ``clus``), ``iter``, ``conv`` (1 when converged, ``NA`` with ``coef``), ``frozen``
    (``TRUE`` with ``coef``), ``ties`` and ``level``.

    .. rdoc end

    Notes
    -----
    Setting. Row :math:`i` is at risk on :math:`(s_i, t_i]` (``start``,
    :math:`-\infty` when not given; ``time``), has an event when
    :math:`\delta_i = 1`, covariates :math:`x_i \in \mathbb{R}^p`, weight
    :math:`w_i > 0`, stratum :math:`h_i`, cluster :math:`c_i`. Model:
    :math:`\lambda(t \mid x_i) = \lambda_{0h}(t) \exp(x_i^\top \beta)`; the
    estimand is :math:`\beta`, :math:`\exp(\beta_k)` a hazard ratio.

    Estimator. Within a stratum, at the distinct event times :math:`t_{(j)}`
    with :math:`d_j` events :math:`D_j`, risk set
    :math:`R_j = \{i : s_i < t_{(j)} \le t_i\}`, :math:`r_i = \exp(x_i^\top
    \beta)`, :math:`S^{(q)}_j = \sum_{R_j} w_i r_i x_i^{\otimes q}`,
    :math:`T^{(q)}_j = \sum_{D_j} w_i r_i x_i^{\otimes q}`,
    :math:`\bar w_j = \sum_{D_j} w_i / d_j`. Efron: steps
    :math:`k = 0, \dots, d_j - 1`, :math:`f_{jk} = k / d_j`,
    :math:`\omega_j = \bar w_j`; Breslow: one step, :math:`f = 0`,
    :math:`\omega_j = d_j \bar w_j`. With :math:`\phi_{jk} = S^{(0)}_j -
    f_{jk} T^{(0)}_j`, :math:`\hat\beta` maximises

    .. math:: \ell(\beta) = \sum_j \Big[\sum_{D_j} w_i x_i^\top \beta -
              \omega_j \sum_k \log \phi_{jk}\Big].

    Variance. ``nvar`` :math:`= I(\hat\beta)^{-1}`, the inverse observed
    information :math:`I = \sum_j \omega_j \sum_k V_{jk}`. With ``clus``,
    ``var`` :math:`= \sum_c D_c^\top D_c`, :math:`D_c = (\sum_{c_i = c} w_i
    L_i^\top) I^{-1}`, :math:`L_i` the score residuals (Lin and Wei 1989), no
    small-sample factor. Wald :math:`z`, two-sided normal :math:`p`, interval
    :math:`\exp(\hat\beta_k \pm z_{(1+\mathrm{level})/2}\, \mathrm{se}_k)`.

    Tests. Likelihood ratio :math:`2(\ell(\hat\beta) - \ell(0))`, score
    :math:`U(0)^\top I(0)^{-1} U(0)`, Wald :math:`\hat\beta^\top
    \mathrm{var}^{-1} \hat\beta`, each on :math:`\chi^2_p` (asymptotic).
    ``zph``: the score test of adding :math:`x\, g(t)` with :math:`g(t) = 1 -
    S_{KM}(t-)` centred over the events (Grambsch and Therneau 1994), per
    term on 1 df and ``GLOBAL`` on :math:`p`.

    Baseline and risk. :math:`H_{0h}(t) = \sum_{t_{(j)} \le t} \sum_k
    \omega_j / \phi_{jk}(\hat\beta)` at covariates 0;
    :math:`\pi(t \mid x) = 1 - \exp(-H_{0h}(t) \exp(x^\top \hat\beta))` for
    the times ``at``. ``coef`` (and ``base``) apply a published model as given:
    no iteration, no errors, no tests.

    Concordance. Harrell's :math:`C = (\mathrm{con} + \mathrm{tie}/2) / N`
    over comparable pairs (an event and a row of its stratum still at risk
    later, or at the same time without an event), weighted :math:`w_i w_j`,
    with the infinitesimal-jackknife standard error of Somers' :math:`d` / 2.
    Here every event is compared with every row (order events times rows);
    R uses a binary indexed tree (order :math:`n \log n`): same result.

    Algorithm. Newton-Raphson from 0 on centred covariates, steps halved up
    to 30 times while the likelihood is not finite or falls; stop when
    :math:`|\ell_{new} - \ell_{old}| \le` ``tol`` :math:`\max(|\ell_{new}|,
    1)`. A monotone likelihood (a coefficient running to infinity) is reported
    in ``warnings`` with ``conv`` 0.

    Assumptions. Proportional hazards, a log-linear hazard in the columns
    given, censoring and late entry unrelated to the event given covariates
    and stratum. The exact partial likelihood for ties is not offered.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Row :math:`i = 1, \dots, n` is under observation on the interval :math:`(s_i, t_i]`
    (``start``, minus infinity when not given, and ``time``), ends in an event when
    :math:`\delta_i = 1` (``event``) and is censored otherwise, has the covariate vector
    :math:`x_i \in R^p` (the columns of the design made from ``x``), the weight
    :math:`w_i > 0` (``w``, 1 when not given), the stratum :math:`h_i` and the cluster
    :math:`c_i`. The times, covariates, strata and weights are taken as fixed; the
    events are random. The model is the hazard

    .. math::

       \lambda(t \mid x_i) = \lambda_{0 h_i}(t) \exp(x_i^\top \beta),

    with an unspecified baseline hazard :math:`\lambda_{0h}` in each stratum; the
    estimand is :math:`\beta`, and :math:`\exp(\beta_k)` is the ratio of the hazards of
    two rows of one stratum that differ by one unit in covariate :math:`k` alone. A
    factor, text or logical column of ``x`` enters as indicators of each level but the
    first (reference) level, named by the column followed by the level.

    Within a stratum let :math:`t_{(1)} < t_{(2)} < \dots` be the distinct event times,
    :math:`D_j` the :math:`d_j` rows with an event at :math:`t_{(j)}`,
    :math:`R_j = \{i : s_i < t_{(j)} \le t_i\}` the risk set, :math:`r_i = \exp(x_i^\top \beta)`,
    :math:`\bar w_j = \sum_{i \in D_j} w_i / d_j`, and for :math:`q = 0, 1, 2`

    .. math::

       S^{(q)}_j = \sum_{i \in R_j} w_i r_i x_i^{\otimes q}, \qquad T^{(q)}_j = \sum_{i \in D_j} w_i r_i x_i^{\otimes q},

    where :math:`x^{\otimes 0} = 1`, :math:`x^{\otimes 1} = x` and
    :math:`x^{\otimes 2} = x x^\top`. A tied time is taken in steps
    :math:`k = 0, \dots, K_j - 1`: with Efron's ties :math:`K_j = d_j`, :math:`f_{jk} = k / d_j`
    and step weight :math:`\omega_j = \bar w_j`; with Breslow's one step, :math:`K_j = 1`,
    :math:`f_{j0} = 0` and :math:`\omega_j = d_j \bar w_j`. For each step

    .. math::

       \phi_{jk} = S^{(0)}_j - f_{jk} T^{(0)}_j, \quad m_{jk} = \frac{S^{(1)}_j - f_{jk} T^{(1)}_j}{\phi_{jk}}, \quad V_{jk} = \frac{S^{(2)}_j - f_{jk} T^{(2)}_j}{\phi_{jk}} - m_{jk} m_{jk}^\top.

    **Estimator**

    :math:`\hat\beta` maximises the log partial likelihood, summed over the strata and
    their event times,

    .. math::

       \ell(\beta) = \sum_j \Big[\sum_{i \in D_j} w_i x_i^\top \beta - \omega_j \sum_{k=0}^{K_j - 1} \log \phi_{jk}\Big]

    (Efron 1977; Breslow 1974, for whose ties the bracket is
    :math:`\sum_{i \in D_j} w_i x_i^\top \beta - d_j \bar w_j \log S^{(0)}_j`). The two agree when
    no two events of a stratum share a time. The exact (discrete) partial likelihood
    for ties is not offered. The score and the observed information are

    .. math::

       U(\beta) = \sum_j \Big[\sum_{i \in D_j} w_i x_i - \omega_j \sum_k m_{jk}\Big], \qquad I(\beta) = \sum_j \omega_j \sum_k V_{jk}.

    **Variance and intervals**

    ``nvar`` is :math:`I(\hat\beta)^{-1}`, the model-based variance. With ``clus``,
    ``var`` is the grouped sandwich of Lin and Wei (1989): with the score residual of
    row :math:`i`

    .. math::

       L_i = \delta_i (x_i - \bar m_{j(i)}) - r_i \sum_{j : s_i < t_{(j)} \le t_i} \sum_k a_{ijk} \frac{\omega_j}{\phi_{jk}} (x_i - m_{jk}),

    where :math:`j(i)` is the event time of row :math:`i`, :math:`\bar m_j` the mean of
    the :math:`m_{jk}` over :math:`k`, and :math:`a_{ijk} = 1 - f_{jk}` for :math:`i \in D_j`
    and 1 otherwise (so that :math:`\sum_i w_i L_i = U`),

    .. math::

       \widehat{\mathrm{var}}(\hat\beta) = \sum_c D_c^\top D_c, \qquad D_c = \Big(\sum_{i : c_i = c} w_i L_i^\top\Big) I(\hat\beta)^{-1},

    with no small-sample factor. Without ``clus``, ``var`` is ``nvar``. The standard
    errors are the square roots of the diagonal of ``var``, ``z`` is
    :math:`\hat\beta_k / \mathrm{se}_k` with a two-sided normal p-value, and the interval
    of the hazard ratio is :math:`\exp(\hat\beta_k \pm z_{(1 + level)/2}\, \mathrm{se}_k)`.

    Weights. ``w`` multiplies each row's contribution, as ``survival::coxph(weights = )``
    does. Alone, the weights are taken as frequencies: a row of weight 3 stands for
    three identical records (a count of placements), and ``nvar`` is the variance the
    repeated rows would give (exactly so with Breslow's ties; with Efron's, the ties
    among the copies of one row are not multiplied). For sampling weights give ``clus``
    as well (the sampled unit, or ``seq_along(time)``): the sandwich then treats the
    weights as sampling weights, as ``coxph(robust = TRUE)`` does. Give the person as
    ``clus`` when one person has several rows.

    **Tests**

    That every coefficient is 0: the likelihood-ratio statistic
    :math:`2\{\ell(\hat\beta) - \ell(0)\}`, the score statistic
    :math:`U(0)^\top I(0)^{-1} U(0)` and the Wald statistic
    :math:`\hat\beta^\top \widehat{\mathrm{var}}^{-1} \hat\beta`, each referred to the
    chi-square distribution on :math:`p` degrees of freedom (asymptotic). Only the Wald
    test uses ``var``; the other two do not allow for clustering or sampling weights.

    Proportional hazards: with :math:`\hat S_{KM}` the Kaplan-Meier estimate from all
    rows (unweighted, strata ignored, risk sets by ``(start, time]``),
    :math:`g(t) = 1 - \hat S_{KM}(t-)` less its mean over the events, the Schoenfeld
    residual of an event :math:`s_i = x_i - \bar m_{j(i)}`, and

    .. math::

       u = \sum_{i : \delta_i = 1} w_i\, g(t_i)\, s_i, \qquad M = \begin{pmatrix} \sum g^0 V & \sum g^1 V \\ \sum g^1 V & \sum g^2 V \end{pmatrix}, \quad \sum g^q V = \sum_j g(t_{(j)})^q\, \omega_j \sum_k V_{jk},

    the statistic of coefficient :math:`k` is :math:`u_k^2` times the last diagonal
    element of the inverse of :math:`M` restricted to the :math:`p` coefficients and
    row :math:`p + k`, on 1 degree of freedom, and the ``GLOBAL`` statistic is
    :math:`u^\top (M^{-1})_{22}\, u` on :math:`p`, :math:`(M^{-1})_{22}` the lower right
    block: the score test of adding :math:`x\, g(t)` to the model (Grambsch and Therneau
    1994), asymptotically chi-square. A small p-value says the coefficient changes with
    time; the residuals in ``sch``, smoothed against time, show how.

    **Baseline hazard and absolute risk**

    The baseline cumulative hazard of a stratum, at covariates 0, is Breslow's
    estimator with the denominators of the likelihood,

    .. math::

       \hat H_{0h}(t) = \sum_{t_{(j)} \le t} \sum_k \frac{\omega_j}{\phi_{jk}(\hat\beta)},

    which with Breslow's ties is :math:`\sum_{t_{(j)} \le t} \sum_{i \in D_j} w_i / S^{(0)}_j`.
    ``base`` gives it at each event time with ``surv``, :math:`\exp(-\hat H_{0h})`. With
    ``at``, ``risk`` gives the probability of an event by each time of ``at`` for
    covariates :math:`x`,

    .. math::

       \hat\pi(t \mid x) = 1 - \exp\{-\hat H_{0h}(t) \exp(x^\top \hat\beta)\},

    for the rows of ``newx`` in every stratum, or without ``newx`` for the rows of the
    data in their own strata (:math:`\hat H_{0h}(t)` is 0 before the first event time
    and constant after the last). No standard error is given for the curve or the
    risks. The baseline at covariates 0 can be far from the data (an age of 0); it is
    the form in which published tools state it.

    With ``coef``, :math:`\beta` is taken as given: no iteration, no standard errors,
    no tests (``test`` and ``zph`` are ``NULL``); ``loglik``, ``conc``, ``sch`` and
    ``lp`` are computed at it, and ``base`` is Breslow's estimator at it in these data
    (a recalibrated baseline) unless ``base`` is given too, in which case the risks use
    the baseline given. ``rskval(risk, time = , event = , at = )`` then measures the calibration
    and discrimination of the published tool at the horizon.

    **Concordance**

    A pair is comparable when one row has an event at :math:`t` and the other is in the
    same stratum, under observation at :math:`t`, and has a later time or the same time
    without an event. It is concordant when the row with the event has the higher
    :math:`x^\top \hat\beta`, discordant when lower, tied when equal; a pair counts
    :math:`w_i w_j`. With the totals ``con``, ``dis`` and ``tie``, :math:`N` their sum
    and :math:`c_i, d_i, e_i` the weights of the rows that row :math:`i` is concordant,
    discordant and tied with,

    .. math::

       C = \frac{\mathrm{con} + \mathrm{tie} / 2}{N}, \qquad \mathrm{se}(C) = \frac12 \Big(\sum_i U_i^2\Big)^{1/2}, \quad U_i = \frac{w_i}{N} \Big\{(c_i - d_i) - \frac{\mathrm{con} - \mathrm{dis}}{N} (c_i + d_i + e_i)\Big\},

    the infinitesimal jackknife of Somers' d (the :math:`U_i` are summed within
    clusters first when ``clus`` is given), in which each row or cluster is one unit
    whatever its weight (Harrell et al. 1982 for :math:`C`).

    **Algorithm**

    Newton-Raphson from :math:`\beta = 0` on covariates centred at their means (the
    likelihood does not depend on the centring):
    :math:`\beta \leftarrow \beta + I(\beta)^{-1} U(\beta)`, the step halved, up to 30
    times, while the likelihood is not finite or falls. The iterations end when
    :math:`|\ell_{new} - \ell_{old}| \le tol \cdot \max(|\ell_{new}|, 1)` (``conv`` 1), after
    ``maxit`` steps, or when :math:`I` stops being positive definite (``conv`` 0, with
    a warning). Risk-set sums come from cumulative sums over the rows sorted by time,
    so one iteration costs of the order of :math:`(n + E) p^2` operations after a sort,
    :math:`E` the number of tie steps (the events with Efron's ties, the event times
    with Breslow's). The concordance takes of the order of :math:`n \log n` operations by
    a binary indexed tree over the ranks of the linear predictor, and of the order of
    the events times the rows when ``start`` is given.

    When a covariate orders the events perfectly the likelihood has no maximum: a
    coefficient runs to plus or minus infinity while the likelihood converges (monotone
    likelihood). This is reported, with the terms and ``conv`` 0, when after
    convergence the next Newton step of a coefficient still exceeds both ``tol`` and
    :math:`\sqrt{tol}` times its size, or when the iterations run out with a
    coefficient beyond 10 standard deviations of its covariate. The coefficient
    reported is where the iterations stopped; its Wald test and interval mean nothing,
    the likelihood-ratio test still does.

    **Assumptions**

    The estimates are consistent for :math:`\beta` when the hazards are proportional as
    modelled (the test above), the log hazard is linear in the columns given, and
    censoring and late entry are unrelated to the event given the covariates and
    stratum. When hazards are not proportional :math:`\exp(\hat\beta)` is an average
    ratio that depends on the censoring pattern. A hazard ratio describes an
    association in these data given the covariates in the model; recorded events
    (arrests, convictions) are events of recording. With competing events, censoring
    the other causes gives cause-specific hazards, and one minus ``surv`` is then not a
    probability of the event: see ``cmprk()``.

    **Edge cases**

    Missing values are refused in every argument. ``time`` 0 is allowed. No event, a
    constant column, or a column that is a linear combination of earlier ones (within
    strata) is refused, naming the column. One event, or separation, gives the
    monotone-likelihood warning. A stratum without events adds nothing. Text levels are
    sorted in the C locale; a factor keeps the order of its levels.

    **Relation to other software**

    The fit is that of
    ``survival::coxph(Surv(start, time, event) ~ x + strata(), weights, ties, cluster)``:
    coefficients, ``nvar`` (``naive.var``), ``var``, the log-likelihoods and the score
    test. ``zph`` is ``survival::cox.zph(fit, transform = "km", terms = FALSE)``, ``conc`` is
    ``survival::concordance(fit)``, ``sch`` is ``residuals(fit, "schoenfeld")``, and
    ``base`` is ``survival::basehaz(fit, centered = FALSE)``. ``coxph`` stops at a
    relative change of 1e-9, ``coxphr()`` at ``tol`` = 1e-12, so the last digits
    differ.

    **References**

    Cox, D. R. (1972). Regression models and life-tables. *Journal of the Royal
    Statistical Society, Series B*, 34(2), 187-202.
    `https://doi.org/10.1111/j.2517-6161.1972.tb00899.x
    <https://doi.org/10.1111/j.2517-6161.1972.tb00899.x>`__

    Breslow, N. (1974). Covariance analysis of censored survival data. *Biometrics*,
    30(1), 89-99. `https://doi.org/10.2307/2529620 <https://doi.org/10.2307/2529620>`__

    Efron, B. (1977). The efficiency of Cox's likelihood function for censored data.
    *Journal of the American Statistical Association*, 72(359), 557-565.
    `https://doi.org/10.1080/01621459.1977.10480613
    <https://doi.org/10.1080/01621459.1977.10480613>`__

    Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati, R. A. (1982).
    Evaluating the yield of medical tests. *JAMA*, 247(18), 2543-2546.
    `https://doi.org/10.1001/jama.1982.03320430047030
    <https://doi.org/10.1001/jama.1982.03320430047030>`__

    Lin, D. Y. and Wei, L. J. (1989). The robust inference for the Cox proportional
    hazards model. *Journal of the American Statistical Association*, 84(408),
    1074-1078. `https://doi.org/10.1080/01621459.1989.10478874
    <https://doi.org/10.1080/01621459.1989.10478874>`__

    Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests and
    diagnostics based on weighted residuals. *Biometrika*, 81(3), 515-526.
    `https://doi.org/10.1093/biomet/81.3.515
    <https://doi.org/10.1093/biomet/81.3.515>`__

    Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data: Extending the
    Cox Model*. Springer, New York. `https://doi.org/10.1007/978-1-4757-3294-8
    <https://doi.org/10.1007/978-1-4757-3294-8>`__

    Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P., Larsson, H.
    and Mallett, S. (2016). Prediction of violent reoffending on release from prison:
    derivation and external validation of a scalable tool. *The Lancet Psychiatry*,
    3(6), 535-543. `https://doi.org/10.1016/S2215-0366(16)00103-6
    <https://doi.org/10.1016/S2215-0366(16)00103-6>`__

    .. rdoc end

    References
    ----------
    Cox, D. R. (1972). Regression models and life-tables. Journal of the Royal
    Statistical Society, Series B, 34(2), 187-202.

    Breslow, N. (1974). Covariance analysis of censored survival data.
    Biometrics, 30(1), 89-99. doi:10.2307/2529620

    Efron, B. (1977). The efficiency of Cox's likelihood function for
    censored data. Journal of the American Statistical Association, 72(359),
    557-565. doi:10.1080/01621459.1977.10480613

    Lin, D. Y. and Wei, L. J. (1989). The robust inference for the Cox
    proportional hazards model. Journal of the American Statistical
    Association, 84(408), 1074-1078. doi:10.1080/01621459.1989.10478874

    Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests and
    diagnostics based on weighted residuals. Biometrika, 81(3), 515-526.
    doi:10.1093/biomet/81.3.515

    Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati, R. A.
    (1982). Evaluating the yield of medical tests. JAMA, 247(18), 2543-2546.
    doi:10.1001/jama.1982.03320430047030

    Examples
    --------
    >>> r = coxphr(time=[2, 3, 3, 5, 6, 7, 8, 8, 9, 12],
    ...            event=[1, 1, 0, 1, 1, 0, 1, 1, 0, 1],
    ...            x={"x": [1, 0, 1, 1, 0, 0, 1, 0, 0, 1],
    ...               "a": [30, 25, 41, 22, 35, 50, 28, 33, 45, 38]})
    >>> [round(b, 6) for b in r['coef']['est']]
    [-1.139312, -0.231943]
    >>> round(r['loglik']['fit'], 6)
    -6.770857
    """
    return jcall("coxphr", time=time, event=event, x=x, strata=strata, clus=clus, ties=ties,
                 start=start, w=w, at=at, newx=newx, coef=coef, base=base, level=level,
                 maxit=maxit, tol=tol)


def cmprk(time: Any, cause: Any, grp: Any = None, cens: Any = 0, w: Any = None,
          level: Any = 0.95) -> Any:
    r"""Competing risks: cumulative incidence and Gray's test.

    The arguments and the result are those of R's ``cmprk()``: see its help
    page. Causes and groups are ordered by their labels sorted byte by byte.


    .. rdoc begin

    Parameters
    ----------
    time
        The time to the ending or to the end of observation: finite numbers from 0,
        none missing.
    cause
        How each time ended: labels (numbers, text or a factor), ``cens`` where
        observation stopped before any ending; at least one ending.
    grp
        ``NULL`` (one group, ``all``, and no test), or the group of each time: labels.
    cens
        The label of a censored time in ``cause`` (``"Pending"``, ``"open"``): one
        value. Default ``0``.
    w
        ``NULL`` (each row one record) or the number of records each row stands for:
        positive numbers.
    level
        The confidence level: one number strictly between 0 and - Default ``0.95``.

    Returns
    -------
    An object of class ``cmprk``, a list: ``cif``, one row per group, cause and
    distinct time of the group (``grp``, ``cause``, ``time``, ``nrisk``, ``nevent``,
    ``cif``, ``se``, ``lo``, ``hi``); ``tot``, one row per group and cause (``grp``,
    ``cause``, ``n``, ``events``, ``cif``, the incidence at the group's last time);
    ``test``, ``NULL`` for one group, otherwise one row per cause (``cause``, ``stat``,
    ``df``, ``p``); ``n``, the records; and ``level``. ``plot()`` of the result draws
    the curve of each cause, one line type per group; with ``stack = TRUE`` the causes
    are stacked in one panel per group.

    .. rdoc end

    Notes
    -----
    Setting. Record :math:`i` has the time :math:`t_i`, the cause
    :math:`k_i` (the label ``cens`` when censored), a count :math:`w_i`. The
    estimand is :math:`F_k(t) = P(T \le t, K = k)` in each group. At the
    distinct times :math:`t_{(j)}` of a group, :math:`n_j = \sum_i w_i
    1(t_i \ge t_{(j)})`, :math:`d_{kj}` the endings of cause :math:`k`,
    :math:`d_j = \sum_k d_{kj}`.

    Estimator (Aalen and Johansen 1978).
    :math:`S(t_{(j)}) = \prod_{l \le j} (1 - d_l / n_l)`,
    :math:`F_k(t) = \sum_{t_{(j)} \le t} S(t_{(j-1)})\, d_{kj} / n_j`.

    Variance (Greenwood type, delta method).

    .. math:: \widehat{\mathrm{var}}\, F_k(t) = \sum_{t_{(j)} \le t}
              \Big[(F_k(t) - F_k(t_{(j)}))^2 \frac{d_j}{n_j (n_j - d_j)}
              + S(t_{(j-1)})^2 \frac{d_{kj} (n_j - d_{kj})}{n_j^3}
              - 2 (F_k(t) - F_k(t_{(j)})) \frac{S(t_{(j-1)}) d_{kj}}{n_j^2}
              \Big],

    the first term 0 where :math:`n_j = d_j`; interval
    :math:`F^{\exp(\pm z\, \mathrm{se} / (F \log F))}` (log-log scale),
    ``None`` at 0 or 1.

    Gray's test (Gray 1988, :math:`\rho = 0`). Per cause, the score
    :math:`z_g = \sum_t (d_{kg} - R_g D / \sum_l R_l)` with :math:`h_g =
    n_g / S_g(t-)`, :math:`R_g = h_g (1 - F_{kg}(t-))`, :math:`D = \sum_g
    d_{kg}`, and the covariance of Gray's martingale representation with the
    finite-sample forms of ``cmprsk::cuminc()`` (see the R help for every
    term); :math:`z^\top V^{-1} z` over the first :math:`G - 1` groups on
    :math:`\chi^2_{G-1}` (asymptotic).

    Algorithm. Closed form by cumulative sums: order the distinct times per
    group; Gray's test order :math:`M G^2` per cause.

    Assumptions. Censoring unrelated to time and cause within a group;
    independent records; ``w`` are counts. Fine-Gray regression is not
    offered.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Record :math:`i` has the time :math:`t_i` (``time``), the way it ended :math:`k_i`
    (``cause``; the label ``cens`` when observation stopped first), a count
    :math:`w_i > 0` (``w``, 1 when not given: the number of identical records the row
    stands for) and a group. With :math:`T` the time of the ending and :math:`K` its
    cause, the estimand is the cumulative incidence function of cause :math:`k` in a
    group,

    .. math::

       F_k(t) = P(T \le t,\ K = k),

    so that :math:`\sum_k F_k(t) = 1 - S(t)` with :math:`S(t) = P(T > t)`. Within a group let
    :math:`t_{(1)} < t_{(2)} < \dots` be the distinct times,
    :math:`n_j = \sum_i w_i 1\{t_i \ge t_{(j)}\}` the number at risk just before
    :math:`t_{(j)}`, :math:`d_{kj}` the (weighted) number of endings of cause :math:`k`
    at it and :math:`d_j = \sum_k d_{kj}`.

    **Estimator**

    The Aalen-Johansen estimator (Aalen and Johansen 1978) of the competing-risks model
    is

    .. math::

       \begin{aligned} \hat S(t_{(j)}) &= \prod_{l \le j} \Big(1 - \frac{d_l}{n_l}\Big), \\ \hat F_k(t) &= \sum_{t_{(j)} \le t} \hat S(t_{(j-1)})\, \frac{d_{kj}}{n_j}, \end{aligned}

    with :math:`\hat S(t_{(0)}) = 1`: the all-cause Kaplan-Meier estimate just before each
    time, times the share ending by cause :math:`k` there. ``cif`` has one row per
    distinct time of the group (times at which only censoring happened too) and cause.

    **Variance and interval**

    Taking the endings at each time as multinomial given the number at risk and
    applying the delta method to :math:`\hat F_k(t)` as a function of the shares
    :math:`d_{kj} / n_j` gives the Greenwood-type estimate

    .. math::

       \begin{aligned} \widehat{\mathrm{var}}\,\hat F_k(t) = \sum_{t_{(j)} \le t} \Big[ &\{\hat F_k(t) - \hat F_k(t_{(j)})\}^2 \frac{d_j}{n_j (n_j - d_j)} + \hat S(t_{(j-1)})^2 \frac{d_{kj} (n_j - d_{kj})}{n_j^3} \\ &- 2 \{\hat F_k(t) - \hat F_k(t_{(j)})\}\, \hat S(t_{(j-1)}) \frac{d_{kj}}{n_j^2} \Big], \end{aligned}

    the first term taken as 0 where :math:`n_j = d_j`. ``se`` is its square root. It is
    the variance ``survival::survfit()`` reports for its multi-state estimate on
    unweighted data; ``cmprsk::cuminc()`` gives the same estimate with another variance
    estimator (Aalen's), which differs a little in small samples. With one cause it is
    Greenwood's variance of the Kaplan-Meier estimate. The interval is symmetric on the
    scale :math:`\log(-\log F)`,

    .. math::

       \hat F^{\exp(\pm z_{(1 + level)/2}\, \mathrm{se} / (\hat F \log \hat F))},

    and is ``NA`` where the estimate is 0 or 1.

    **Gray's test**

    For cause :math:`k` and groups :math:`g = 1, \dots, G`, the null hypothesis is that
    :math:`F_{kg}` is the same function in every group, tested through the hazard of
    the subdistribution :math:`dF_k / (1 - F_k)` (Gray 1988, with weight 1: his
    :math:`\rho = 0`). At each distinct time :math:`t` of all groups, with :math:`n_g`,
    :math:`d_{kg}`, the endings of other causes :math:`o_g`, :math:`\hat S_g` and
    :math:`\hat F_{kg}` of group :math:`g` as above,

    .. math::

       \begin{aligned} h_g &= \frac{n_g}{\hat S_g(t-)}, \\ R_g &= h_g \{1 - \hat F_{kg}(t-)\}, \\ D &= \sum_g d_{kg}, \\ d\hat F^0 &= \frac{D}{\sum_g h_g}, \\ d\hat\Gamma &= \frac{d\hat F^0}{1 - \hat F^0(t-)}, \end{aligned}

    :math:`\hat F^0` the running sum of :math:`d\hat F^0`, the pooled estimate under the
    null hypothesis (:math:`h_g = 0` once a group has nobody at risk). The score of group
    :math:`g` is the endings of cause :math:`k` observed less those expected were the
    subdistribution hazard common,

    .. math::

       z_g = \sum_t \Big\{d_{kg}(t) - R_g(t) \frac{D(t)}{\sum_l R_l(t)}\Big\}.

    Its covariance follows Gray's representation of the scores as integrals against the
    martingales of the two kinds of ending in each group :math:`l`; with

    .. math::

       \begin{aligned} e_{gl}(t) &= h_g \Big(1\{g = l\} - \frac{h_l}{\sum_m h_m}\Big), \\ c_{gl}(t) &= \sum_{u > t} e_{gl}(u)\, d\hat\Gamma(u), \\ b_l(t) &= 1 - \frac{1 - \hat F^0(t)}{\hat S_l(t)}, \end{aligned}

    (:math:`b_l = 0` where :math:`\hat S_l(t) = 0`) and the variances of the increments

    .. math::

       \begin{aligned} v_{1l}(t) &= \frac{d\hat F^0}{h_l}\, \tau_l, \\ v_{2l}(t) &= \frac{\{1 - \hat F^0(t)\}^2\, o_l}{(n_l - d_l)^2} \cdot \frac{n_l - o_l}{\max(n_l - 1, 1)}, \end{aligned}

    where :math:`d_l = d_{kl} + o_l`, :math:`v_{2l} = 0` when :math:`n_l = d_l`, and the
    correction for tied endings of cause :math:`k` is :math:`\tau_l = 1` when
    :math:`D \le 1` and otherwise :math:`\tau_l = \max(m_l - D, 0) / (m_l - 1)` with
    :math:`m_l = \hat S_l(t-) \sum_g h_g` (0 when :math:`m_l \le 1`), the covariance is

    .. math::

       V_{gg'} = \sum_l \sum_t \big[(e_{gl} + c_{gl} b_l)(e_{g'l} + c_{g'l} b_l)\, v_{1l} + c_{gl}\, c_{g'l}\, v_{2l}\big].

    The statistic is :math:`z^\top V^{-1} z` over the first :math:`G - 1` groups (it does
    not depend on which group is left out), referred to the chi-square distribution on
    :math:`G - 1` degrees of freedom (asymptotic); ``stat`` is ``NA`` when :math:`V` is
    not positive definite. The second term is how the endings from other causes enter:
    they change who is still counted at risk in the subdistribution. The finite-sample
    forms of :math:`b_l`, :math:`v_{1l}`, :math:`v_{2l}` and :math:`\tau_l` are those
    of ``cmprsk::cuminc()``, whose statistic this reproduces with and without tied
    times; Gray (1988) gives the asymptotic form. Without competing endings or
    censoring the score is that of the log-rank test. A stratified test and other
    weights :math:`\rho` are not offered.

    **Algorithm**

    Closed form: one sort of the times per group, then cumulative sums; the variance of
    the incidence uses the expansion of the squares into running sums, of the order of
    the number of distinct times per cause. Gray's test takes of the order of
    :math:`M G^2` operations per cause for :math:`M` distinct times.

    **Assumptions**

    Censoring is unrelated to the time and the cause of the ending within a group; the
    records are independent. ``w`` are counts, not sampling weights. The cumulative
    incidence describes what happened, the cause-specific hazard how fast: a group may
    have a lower incidence of one ending only because another ending removes its
    members sooner. For cause-specific hazards fit ``coxphr()`` with the other causes
    as censored. Regression on the subdistribution hazard (Fine and Gray 1999) is not
    offered.

    **Edge cases**

    Missing values are refused. Causes and groups are ordered by their labels sorted in
    the C locale. Tied times are handled by the formulas above (endings before
    censorings at a time). A cause with no ending in a group has incidence 0 with
    standard error 0 there. Every time censored is refused.

    **Relation to other software**

    ``cif`` and ``se`` are ``survival::survfit(Surv(time, factor(cause)) ~ grp)``
    (``pstate``, ``std.err``); the estimate is also ``cmprsk::cuminc()``'s, and
    ``test`` is its ``Tests``.

    **References**

    Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix for
    non-homogeneous Markov chains based on censored observations. *Scandinavian Journal
    of Statistics*, 5(3), 141-150.

    Gray, R. J. (1988). A class of K-sample tests for comparing the cumulative
    incidence of a competing risk. *The Annals of Statistics*, 16(3), 1141-1154.
    `https://doi.org/10.1214/aos/1176350951 <https://doi.org/10.1214/aos/1176350951>`__

    Kalbfleisch, J. D. and Prentice, R. L. (2002). *The Statistical Analysis of Failure
    Time Data*, 2nd ed. Wiley, Hoboken, NJ. `https://doi.org/10.1002/9781118032985
    <https://doi.org/10.1002/9781118032985>`__

    Fine, J. P. and Gray, R. J. (1999). A proportional hazards model for the
    subdistribution of a competing risk. *Journal of the American Statistical
    Association*, 94(446), 496-509. `https://doi.org/10.1080/01621459.1999.10474144
    <https://doi.org/10.1080/01621459.1999.10474144>`__

    .. rdoc end

    References
    ----------
    Aalen, O. O. and Johansen, S. (1978). An empirical transition matrix for
    non-homogeneous Markov chains based on censored observations.
    Scandinavian Journal of Statistics, 5(3), 141-150.

    Gray, R. J. (1988). A class of K-sample tests for comparing the cumulative
    incidence of a competing risk. The Annals of Statistics, 16(3),
    1141-1154. doi:10.1214/aos/1176350951

    Kalbfleisch, J. D. and Prentice, R. L. (2002). The Statistical Analysis of
    Failure Time Data, 2nd ed. Wiley. doi:10.1002/9781118032985

    Examples
    --------
    >>> r = cmprk(time=[1, 2, 2, 3, 4, 5, 5, 6, 7, 8],
    ...           cause=["A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B"],
    ...           cens="cens")
    >>> round(r['cif']['cif'][2], 6), round(r['cif']['se'][2], 6)
    (0.214286, 0.135041)
    """
    return jcall("cmprk", time=time, cause=cause, grp=grp, cens=cens, w=w, level=level)


def rskval(score: Any, y: Any = None, grp: Any = None, w: Any = None, score2: Any = None,
           bins: Any = 10, cut: Any = None, cuts: Any = None, cost: Any = 1,
           time: Any = None, event: Any = None, at: Any = None, cens: Any = "ipcw",
           prob: Any = None, alt: Any = None, level: Any = 0.95) -> Any:
    r"""Validation of a risk score: discrimination, Brier score, calibration.

    The arguments and the result are those of R's ``rskval()``: see its help
    page.


    .. rdoc begin

    Parameters
    ----------
    score
        The score of each case: finite numbers, none missing; higher means more risk.
    y
        The outcome of each case: 0 or 1 (or ``FALSE`` or ``TRUE``), both present;
        ``NULL`` when ``time``, ``event`` and ``at`` give it.
    grp
        ``NULL`` or the group of each case: labels.
    w
        ``NULL`` or the number of cases each row stands for: positive numbers.
    score2
        ``NULL`` or a second score of the same cases, compared with ``score`` by the
        paired test.
    bins
        The number of bins: one whole number from 2 (default 10).
    cut
        ``NULL`` or the cuts at which to classify: finite numbers.
    cuts
        ``NULL`` or the limits between risk bands: increasing finite numbers.
    cost
        The cost of a missed outcome relative to a false alarm: one positive number
        (default 1).
    time
        ``NULL``, or the time of each case (finite numbers from 0), whether it ended in
        the event (1 or ``TRUE``) or was censored (0 or ``FALSE``), and the horizon
        (one positive number): the outcome is the event by ``at``.
    event
        ``NULL``, or the time of each case (finite numbers from 0), whether it ended in
        the event (1 or ``TRUE``) or was censored (0 or ``FALSE``), and the horizon
        (one positive number): the outcome is the event by ``at``.
    at
        ``NULL``, or the time of each case (finite numbers from 0), whether it ended in
        the event (1 or ``TRUE``) or was censored (0 or ``FALSE``), and the horizon
        (one positive number): the outcome is the event by ``at``.
    cens
        With a horizon, ``"ipcw"`` (the default) to weight for the cases censored
        before it, or ``"drop"`` to leave them out.
    prob
        ``NULL`` (the score is taken as a probability when every value lies in 0 to 1),
        or ``TRUE`` or ``FALSE`` to say whether it is one. The Brier score and the
        calibration measures are computed for probabilities only.
    alt
        ``NULL`` or another measure of the same cases (a count or any number, such as
        later contacts, days in custody, a need): finite numbers, one per case. Its
        mean is given by bin of the score and group (``alt``, ``altdif``): the
        label-choice audit below.
    level
        The confidence level of the intervals: one number strictly between 0 and 1.
        Default ``0.95``.

    Returns
    -------
    An object of class ``rskval``, a list of data frames with the group in ``grp``
    (``"all"`` for all cases, then one row per group): ``auc`` (``grp``, ``n``, ``n1``,
    ``n0``, the cases with and without the outcome, ``auc``, ``se``, ``lo``, ``hi``);
    ``dif``, ``NULL`` without ``grp``, otherwise one row per pair of groups (``g1``,
    ``g2``, ``dif``, the first area less the second, ``se``, ``z``, ``p``); ``pair``,
    ``NULL`` without ``score2``, otherwise (``grp``, ``auc1``, ``auc2``, ``dif``,
    ``se``, ``z``, ``p``); ``brier`` (``grp``, ``brier``, ``rel``, ``res``, ``unc``,
    ``zero``, ``scaled``) and ``cal`` (``grp``, ``int``, ``intlo``, ``inthi``,
    ``slope``, ``slopelo``, ``slopehi``, ``citl``, ``citllo``, ``citlhi``, ``oe``,
    ``ece``, ``mce``, ``hl``, ``hldf``, ``hlp``), both ``NULL`` when the score is not a
    probability; ``tab``, one row per group and bin (``grp``, ``bin``, ``n``,
    ``events``, ``pred``, the mean score, ``obs``, the outcome rate, ``lo``, ``hi``);
    ``thr``, ``NULL`` without ``cut``, otherwise one row per group and cut (``grp``,
    ``cut``, ``tp``, ``fp``, ``tn``, ``fn``, then ``sens``, ``spec``, ``ppv`` and
    ``npv`` each followed by its interval, as ``senslo``, ``senshi``, and ``cerr``);
    ``band``, ``NULL`` without ``cuts``, otherwise one row per group and band (``grp``,
    ``band``, ``n``, ``events``, ``pred``, ``obs``, ``lo``, ``hi``); ``alt``, ``NULL``
    without ``alt``, otherwise one row per group and bin of ``tab`` for all cases
    (``grp``, ``bin``, ``n``, ``mean``, ``se``, ``lo``, ``hi``); ``altdif``, ``NULL``
    without ``alt`` or ``grp``, otherwise one row per pair of groups and bin (``bin``,
    ``g1``, ``g2``, ``dif``, the first mean less the second, ``se``, ``z``, ``p``); and
    ``n``, ``prob``, ``bins``, ``cost``, ``at``, ``cens`` (both ``NULL`` without a
    horizon) and ``level``. A measure that cannot be computed in a group is ``NA``.

    .. rdoc end

    Notes
    -----
    Setting. Case :math:`i` has the score :math:`s_i`, the outcome
    :math:`y_i \in \{0, 1\}` and a count :math:`w_i`; :math:`m = \sum w_i
    y_i`, :math:`n = \sum w_i (1 - y_i)`, :math:`N = m + n`. Everything is
    given for all cases and within each group.

    Discrimination. :math:`\hat A = (mn)^{-1} \sum_{y_i = 1} \sum_{y_j = 0}
    w_i w_j \psi(s_i, s_j)`, :math:`\psi = 1, 1/2, 0` for :math:`>, =, <`.
    DeLong: :math:`V_{10,i} = n^{-1} \sum_{y_j=0} w_j \psi(s_i, s_j)`,
    :math:`V_{01,j} = m^{-1} \sum_{y_i=1} w_i \psi(s_i, s_j)`,
    :math:`\widehat{\mathrm{var}} = S_{10}/m + S_{01}/n` with
    :math:`S_{10} = \sum_{y_i=1} w_i (V_{10,i} - \hat A)^2 / (m - 1)` and
    likewise :math:`S_{01}`; interval on the logit scale. ``dif``: independent
    groups, variances added; ``pair``: the paired contrast of two scores.

    Brier. :math:`\mathrm{BS} = N^{-1} \sum w_i (p_i - y_i)^2` with Murphy's
    ``rel``, ``res``, ``unc`` on the bins; ``zero`` :math:`= \bar o`;
    ``scaled`` :math:`= 1 - \mathrm{BS}/\mathrm{unc}`.

    Calibration. :math:`\mathrm{logit}\, P(y=1) = a + b\, \mathrm{logit}\,
    p` by Newton-Raphson from 0 (to steps below 1e-10, at most 100;
    separation, a coefficient past 30 or a singular information, gives
    ``None``), Wald intervals; ``citl`` the intercept with :math:`b = 1`;
    ``oe`` :math:`= \sum w y / \sum w p`; ``ece`` :math:`= N^{-1} \sum_b n_b
    |\bar o_b - \bar p_b|`, ``mce`` the largest gap, Hosmer-Lemeshow
    :math:`\sum_b (O_b - E_b)^2 / (E_b (1 - E_b/n_b))` on bins less 2 df.

    Bins, bands, cuts. Each distinct score a bin when at most ``bins``;
    otherwise :math:`\lceil \mathrm{bins}\, c_i / N - 10^{-9} \rceil`.
    Clopper-Pearson intervals of rates. At a cut, positive when
    :math:`s > k`: sensitivity, specificity, predictive values and
    :math:`\mathrm{cerr} = (c\, FN + FP) / (c (TP + FN) + FP + TN)`.

    Horizon. With ``time``, ``event``, ``at`` the outcome is an event by
    ``at``; censored before it: dropped (``cens="drop"``) or every case
    weighted by :math:`1/\hat G(t_i-)` or :math:`1/\hat G(\tau-)`, the
    Kaplan-Meier estimate of staying uncensored (``"ipcw"``); then the
    standard errors, intervals and tests are ``None``.

    Label choice. ``alt``, another measure (a count or any number), by the
    score bins of all cases and group: :math:`\bar a_{gb} = \sum w_i a_i /
    n_{gb}`, :math:`\mathrm{se}_{gb} = (\sum w_i (a_i - \bar a_{gb})^2 /
    ((n_{gb} - 1) n_{gb}))^{1/2}`, normal intervals; ``altdif`` the
    differences between groups in each bin with a two-sided normal test
    (Obermeyer et al. 2019). Validating one score against two candidate
    labels by group is two calls with the two ``y``.

    Assumptions. Independent cases; ``w`` are counts, not sampling weights;
    DeLong's variance is asymptotic.


    .. rdoc begin

    From the R help page:

    ``print()`` gives the areas under the curve, their differences, the risk bands, the
    Brier score and the calibration. ``plot()`` draws the observed rate in each bin of
    the score against its mean prediction, with its interval, one line per group (the
    groups only when there are several), the diagonal for probabilities; it returns the
    rows drawn invisibly.

    **Setting and notation**

    Case :math:`i = 1, \dots, N` has the score :math:`s_i` (higher means more risk), the
    outcome :math:`y_i \in \{0, 1\}`, a count :math:`w_i > 0` (``w``, 1 when not given: the
    number of identical cases the row stands for) and a group. Sums over cases are
    weighted by :math:`w_i` throughout, so every result is that of the rows repeated
    :math:`w_i` times; :math:`m = \sum_i w_i y_i` cases have the outcome,
    :math:`n = \sum_i w_i (1 - y_i)` do not, :math:`N = m + n`. When every score lies in 0 to 1
    (or ``prob = TRUE``) it is read as a probability :math:`p_i = s_i` of the outcome.
    Everything is computed for all cases (``grp`` ``"all"``) and again within each
    group. The scores are taken as fixed, the outcomes as independent draws.

    **Discrimination**

    The estimand is :math:`A = P(s_i > s_j) + \frac12 P(s_i = s_j)` for a random case :math:`i`
    with the outcome and :math:`j` without. Its estimate is the Mann-Whitney statistic
    (Hanley and McNeil 1982)

    .. math::

       \hat A = \frac{1}{m n} \sum_{i : y_i = 1} \sum_{j : y_j = 0} w_i w_j\, \psi(s_i, s_j), \qquad \psi(a, b) = \begin{cases} 1 & a > b \\ \tfrac12 & a = b \\ 0 & a < b. \end{cases}

    With the components

    .. math::

       V_{10,i} = \frac1n \sum_{j : y_j = 0} w_j\, \psi(s_i, s_j), \qquad V_{01,j} = \frac1m \sum_{i : y_i = 1} w_i\, \psi(s_i, s_j),

    DeLong, DeLong and Clarke-Pearson (1988) estimate

    .. math::

       \widehat{\mathrm{var}}(\hat A) = \frac{S_{10}}{m} + \frac{S_{01}}{n}, \quad S_{10} = \frac{\sum_{i : y_i = 1} w_i (V_{10,i} - \hat A)^2}{m - 1}, \quad S_{01} = \frac{\sum_{j : y_j = 0} w_j (V_{01,j} - \hat A)^2}{n - 1}

    (``NA`` unless :math:`m > 1` and :math:`n > 1`). The interval is on the logit scale,

    .. math::

       \mathrm{expit}\Big(\mathrm{logit}\,\hat A \pm z_{(1 + level)/2}\, \frac{\mathrm{se}}{\hat A (1 - \hat A)}\Big),

    ``NA`` when :math:`\hat A` is 0 or 1. Two groups :math:`g, h` are independent
    samples: ``dif`` gives :math:`\hat A_g - \hat A_h` with standard error
    :math:`(\widehat{\mathrm{var}}_g + \widehat{\mathrm{var}}_h)^{1/2}` and a two-sided
    normal test of equal areas. For a second score on the same cases (``score2``),
    ``pair`` gives :math:`\hat A_1 - \hat A_2` with the variance above computed from the
    differences :math:`V^{(1)}_{10,i} - V^{(2)}_{10,i}` and
    :math:`V^{(1)}_{01,j} - V^{(2)}_{01,j}` centred at the difference of the areas, which
    is DeLong's :math:`L S L^\top` for the contrast :math:`L = (1, -1)`, and the normal
    test. The sums are taken over the sorted distinct scores with cumulative counts, in
    order :math:`N \log N` (the midrank identity of Sun and Xu 2014); no matrix of pairs
    is formed. The area does not depend on the base rate, and it is not a measure of
    fairness by itself: groups can have equal areas and unequal error rates at any cut.

    **Brier score**

    For probabilities, :math:`\mathrm{BS} = \frac1N \sum_i w_i (p_i - y_i)^2` (Brier 1950).
    With the cases in bins :math:`b` of :math:`n_b` cases, mean score :math:`\bar p_b`
    and outcome rate :math:`\bar o_b`, and :math:`\bar o = m / N`, Murphy (1973) splits it
    into

    .. math::

       \mathrm{rel} = \frac1N \sum_b n_b (\bar p_b - \bar o_b)^2, \quad \mathrm{res} = \frac1N \sum_b n_b (\bar o_b - \bar o)^2, \quad \mathrm{unc} = \bar o (1 - \bar o),

    and :math:`\mathrm{BS} = \mathrm{rel} - \mathrm{res} + \mathrm{unc}` exactly when every
    bin holds one value of the score (at most ``bins`` distinct values); with more
    values the bins pool neighbouring scores and the identity holds for the binned
    score only. Two reference forecasts stand beside it: ``unc`` is the Brier score of
    the cohort rate :math:`\bar o` given to everyone, and ``zero``, equal to
    :math:`\bar o`, that of the forecast 0 for everyone. ``scaled`` is
    :math:`1 - \mathrm{BS} / \mathrm{unc}`, the share of the uncertainty the score removes
    (0 for the cohort rate, negative for a worse forecast).

    **Calibration**

    The model :math:`\mathrm{logit}\, P(y_i = 1) = a + b\, \mathrm{logit}\, p_i` (Cox 1958) has
    :math:`a = 0`, :math:`b = 1` for a calibrated score; :math:`b < 1` says the scores are
    too extreme. ``int`` and ``slope`` are the maximum-likelihood estimates
    (Newton-Raphson from 0 until every coefficient moves by less than 1e-10, at most
    100 steps), with Wald intervals :math:`\hat a \pm z\, \mathrm{se}` from the inverse
    information :math:`(X^\top W X)^{-1}`,
    :math:`W = \mathrm{diag}\{w_i \hat\pi_i (1 - \hat\pi_i)\}`. ``citl``, calibration in the
    large, is :math:`\hat a` with :math:`b` fixed at 1 (an offset). ``oe`` is
    :math:`\sum_i w_i y_i / \sum_i w_i p_i`, observed over expected. The three regressions
    are ``NA`` when a score is exactly 0 or 1 or the likelihood has no finite maximum
    (separation: taken as a coefficient past 30 in absolute value, or an information
    matrix that is not positive definite). On the bins,

    .. math::

       \mathrm{ece} = \frac1N \sum_b n_b |\bar o_b - \bar p_b|, \qquad \mathrm{mce} = \max_b |\bar o_b - \bar p_b|, \qquad \mathrm{hl} = \sum_b \frac{(O_b - E_b)^2}{E_b (1 - E_b / n_b)},

    with :math:`O_b = n_b \bar o_b` and :math:`E_b = n_b \bar p_b`; with at most ``bins``
    distinct scores ``ece`` is the mean over cases of the gap between a score and the
    outcome rate of the cases that share it. The Hosmer-Lemeshow statistic ``hl`` is
    referred to the chi-square distribution on the number of bins less 2 degrees of
    freedom (``hldf``; ``hlp`` is ``NA`` below 1); a bin predicted exactly 0 or 1 adds
    0 when it is right and infinity when not. That reference distribution was derived
    for a model fitted to the same cases by deciles of risk; the statistic depends on
    the bins, has little power in small samples and rejects trivial miscalibration in
    large ones: read it with the slope and the table, not alone.

    **Bins, bands and cuts**

    With at most ``bins`` distinct scores every distinct score is a bin (the levels of
    a tool). Otherwise a case goes to bin
    :math:`\lceil \mathrm{bins} \cdot c_i / N - 10^{-9} \rceil`, :math:`c_i` the number of
    cases with a score at or below its own, so that the bins hold about equal numbers
    and equal scores stay together; empty bins are dropped. ``tab`` gives per bin the
    cases, the outcomes, the mean score and the outcome rate. With ``cuts``
    :math:`k_1 < \dots < k_K`, ``band`` gives the same for the risk bands :math:`s \le k_1`,
    :math:`k_1 < s \le k_2`, ..., :math:`s > k_K` (low, medium, high). The interval of a rate
    of :math:`x` outcomes in :math:`n` cases is the exact one of Clopper and Pearson
    (1934),

    .. math::

       \mathrm{lo} = B^{-1}(\alpha / 2;\ x,\ n - x + 1), \qquad \mathrm{hi} = B^{-1}(1 - \alpha / 2;\ x + 1,\ n - x),

    :math:`B^{-1}` the quantile of the beta distribution and :math:`\alpha = 1 - level` (0
    at :math:`x = 0`, 1 at :math:`x = n`).

    With ``cut``, a case is predicted to have the outcome when :math:`s_i > k` (as in
    ``fair()``). ``thr`` gives per group and cut the counts :math:`TP, FP, TN, FN`, the
    sensitivity :math:`TP / (TP + FN)`, the specificity :math:`TN / (TN + FP)`, the positive
    and negative predictive values :math:`TP / (TP + FP)` and :math:`TN / (TN + FN)`, each with
    its exact interval, and the cost-weighted error

    .. math::

       \mathrm{cerr} = \frac{c\, FN + FP}{c\, (TP + FN) + FP + TN},

    the share of cases misclassified when a missed outcome weighs :math:`c` = ``cost``
    times a false alarm (Berk 2019); with ``cost = 1`` it is the error rate. The
    predictive values depend on the base rate of these cases. The table read both ways
    for any number of classes, and the choice of a cut for a cost ratio, are the
    business of ``cnftab()`` and ``cstcut()``; ``fair()`` compares the rates between
    groups.

    **Outcome by a time horizon**

    With ``time`` :math:`t_i`, ``event`` :math:`\delta_i` and one horizon ``at``
    :math:`= \tau` in place of ``y``, the outcome is :math:`y_i = 1` for an event by the
    horizon (:math:`\delta_i = 1`, :math:`t_i \le \tau`) and :math:`y_i = 0` for a case still
    followed at the horizon without one (:math:`t_i > \tau`, or :math:`t_i = \tau` and
    censored). A case censored before the horizon has no known outcome.

    ``cens = "drop"`` leaves those cases out and proceeds as above, as Fazel et al.
    (2016) did. The cases kept are not a random sample: every early event is kept while
    early censored cases, most of whom would have had no event, are not, so the outcome
    rate is too high and the calibration measures are biased towards "predicts too
    little"; the area is affected less. The variances are those of the cases kept.

    ``cens = "ipcw"`` (the default) weights each case with a known outcome by the inverse
    of its probability of not being censored first (Graf et al. 1999; Uno et al. 2007):
    with the Kaplan-Meier estimate of remaining uncensored just before :math:`u`,

    .. math::

       \hat G(u-) = \prod_{c < u} \Big(1 - \frac{q_c}{r_c}\Big), \qquad r_c = \sum_i w_i 1\{t_i > c\} + \sum_i w_i 1\{t_i = c,\ \delta_i = 0\},

    over the distinct censoring times :math:`c`, :math:`q_c` the (weighted) number
    censored at :math:`c` (events at a time come before censorings at it), the count of
    case :math:`i` becomes

    .. math::

       w_i^* = \frac{w_i}{\hat G(t_i-)} \ (y_i = 1), \qquad w_i^* = \frac{w_i}{\hat G(\tau-)} \ (y_i = 0),

    and every estimate above is computed with :math:`w^*` (the area is then the
    cumulative/dynamic area at :math:`\tau`; the Brier score is that of Graf et al.).
    :math:`\hat G` is estimated from all cases together, whatever their group or score.
    The estimates are consistent when censoring is unrelated to the event time, the
    score and the group. The formulas for standard errors, intervals and tests above do
    not hold for estimated weights, so they are returned as ``NA`` whenever a weight
    differs from 1 (no case censored before an event or the horizon: then the two
    methods agree and the variances stand); use ``cens = "drop"`` or resampling for them.
    ``n``, ``n1``, ``n0`` and the counts of the tables are then sums of :math:`w^*`.

    **By group**

    With ``grp`` every table is computed within each group as well. One use is the
    check of Kleinberg et al. (2018) on whether strict and lenient decision-makers
    select on things a score does not see: fit a model on the cases released by the
    most lenient group of decision-makers, predict for held-out released cases, and
    give ``rskval()`` those predictions, their outcomes and the leniency group as
    ``grp``. If stricter groups screened out risk the score misses, their released
    cases fail less often than predicted, ``oe`` below 1 and ``citl`` below 0, the more
    so the stricter the group; equal calibration across the groups says they did not.
    The comparison is of calibration within released cases only and takes the cases as
    allotted to decision-makers as good as at random.

    **Label choice**

    A score is validated against the outcome it was built to predict, and that outcome
    is a choice of label: a recorded rearrest stands for offending, a cost of care for
    a need. Where the label is recorded more often for one group than the target is
    (more patrols, more contact), a score can be calibrated for the label in every
    group and not for the target (Obermeyer et al. 2019; Barocas, Hardt and Narayanan
    2023, ch. 2). Two checks follow. (1) Validate the same score against each candidate
    label in turn, ``rskval(p, y = rearrest, grp = g)`` and
    ``rskval(p, y = reconviction, grp = g)``, and compare ``cal`` (``oe``, ``citl``) and
    ``tab`` by group: calibration that holds by group for one label and not for the
    other says the groups differ in how the two labels relate. (2) Give a measure that
    is not 0/1 as ``alt``. With the bins :math:`b` of the score for all cases (those of
    ``tab`` for group ``"all"``) and :math:`a_i` the measure, ``alt`` gives for all
    cases and for each group :math:`g` in each bin the count
    :math:`n_{gb} = \sum_{i \in g, b} w_i`, the mean and its standard error

    .. math::

       \bar a_{gb} = \frac{1}{n_{gb}} \sum_{i \in g, b} w_i a_i, \qquad \mathrm{se}_{gb} = \Big(\frac{\sum_{i \in g, b} w_i (a_i - \bar a_{gb})^2}{(n_{gb} - 1)\, n_{gb}}\Big)^{1/2}

    (the mean ``NA`` in an empty cell, the standard error ``NA`` unless
    :math:`n_{gb} > 1`) and the normal interval :math:`\bar a_{gb} \pm z\, \mathrm{se}_{gb}`.
    ``altdif`` gives :math:`\bar a_{gb} - \bar a_{hb}` for each pair of groups in each bin,
    with standard error :math:`(\mathrm{se}_{gb}^2 + \mathrm{se}_{hb}^2)^{1/2}` and a
    two-sided normal test (independent groups; one test per bin, no correction for
    their number). A higher mean of the other measure in one group at the same score is
    the pattern Obermeyer et al. found: at equal risk scores one group was sicker. The
    comparison holds the score fixed, not the cases: it does not say why the measures
    differ, and a measure recorded with the same bias as the label repeats it. With
    weights from a horizon (``cens = "ipcw"``) the standard errors are ``NA`` as above.

    **Assumptions and limits**

    The cases are independent; ``w`` are counts, not sampling weights, and no survey
    design enters any variance. DeLong's variance is asymptotic. Calibration of a score
    on the cases it was fitted to is optimistic. The measures describe the score on
    these cases; they say nothing about any one person scored. Not offered:
    time-dependent areas over a range of horizons, decision curves, smoothed
    calibration curves.

    **Edge cases**

    Missing values are refused. ``y`` must hold both outcomes overall; a group with one
    outcome only gets ``NA`` for the measures that need both. Equal scores count one
    half in the area; all scores equal gives 0.5. Groups are ordered by their labels
    sorted in the C locale. A score that is not a probability (a level 1 to K) gets the
    area, ``tab``, ``band`` and ``thr``; ``brier`` and ``cal`` are ``NULL``.

    **Relation to other software**

    ``auc``, its variance and the tests are those of ``pROC::auc()``,
    ``pROC::var(method = "delong")`` and ``pROC::roc.test(method = "delong")``, paired and
    unpaired (pROC's default interval is symmetric, not on the logit scale). ``int``,
    ``slope`` and ``citl`` are ``stats::glm(y ~ qlogis(p), binomial)`` and
    ``glm(y ~ offset(qlogis(p)), binomial)``. The intervals of rates are
    ``stats::binom.test()``'s.

    **References**

    Hanley, J. A. and McNeil, B. J. (1982). The meaning and use of the area under a
    receiver operating characteristic (ROC) curve. *Radiology*, 143(1), 29-36.
    `https://doi.org/10.1148/radiology.143.1.7063747
    <https://doi.org/10.1148/radiology.143.1.7063747>`__

    DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing the areas
    under two or more correlated receiver operating characteristic curves: a
    nonparametric approach. *Biometrics*, 44(3), 837-845.
    `https://doi.org/10.2307/2531595 <https://doi.org/10.2307/2531595>`__

    Sun, X. and Xu, W. (2014). Fast implementation of DeLong's algorithm for comparing
    the areas under correlated receiver operating characteristic curves. *IEEE Signal
    Processing Letters*, 21(11), 1389-1393. `https://doi.org/10.1109/LSP.2014.2337313
    <https://doi.org/10.1109/LSP.2014.2337313>`__

    Brier, G. W. (1950). Verification of forecasts expressed in terms of probability.
    *Monthly Weather Review*, 78(1), 1-3.
    `https://doi.org/10.1175/1520-0493(1950)078%3C0001:VOFEIT%3E2.0.CO;2
    <https://doi.org/10.1175/1520-0493(1950)078%3C0001:VOFEIT%3E2.0.CO;2>`__

    Murphy, A. H. (1973). A new vector partition of the probability score. *Journal of
    Applied Meteorology*, 12(4), 595-600.
    `https://doi.org/10.1175/1520-0450(1973)012%3C0595:ANVPOT%3E2.0.CO;2
    <https://doi.org/10.1175/1520-0450(1973)012%3C0595:ANVPOT%3E2.0.CO;2>`__

    Cox, D. R. (1958). Two further applications of a model for binary regression.
    *Biometrika*, 45(3-4), 562-565. `https://doi.org/10.1093/biomet/45.3-4.562
    <https://doi.org/10.1093/biomet/45.3-4.562>`__

    Hosmer, D. W. and Lemeshow, S. (1980). Goodness of fit tests for the multiple
    logistic regression model. *Communications in Statistics - Theory and Methods*,
    9(10), 1043-1069. `https://doi.org/10.1080/03610928008827941
    <https://doi.org/10.1080/03610928008827941>`__

    Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits
    illustrated in the case of the binomial. *Biometrika*, 26(4), 404-413.
    `https://doi.org/10.1093/biomet/26.4.404
    <https://doi.org/10.1093/biomet/26.4.404>`__

    Graf, E., Schmoor, C., Sauerbrei, W. and Schumacher, M. (1999). Assessment and
    comparison of prognostic classification schemes for survival data. *Statistics in
    Medicine*, 18(17-18), 2529-2545.
    `https://doi.org/10.1002/(sici)1097-0258(19990915/30)18:17/18%3C2529::aid-sim274%3E3.0.co;2-5
    <https://doi.org/10.1002/(sici)1097-0258(19990915/30)18:17/18%3C2529::aid-sim274%3E3.0.co;2-5>`__

    Obermeyer, Z., Powers, B., Vogeli, C. and Mullainathan, S. (2019). Dissecting
    racial bias in an algorithm used to manage the health of populations. *Science*,
    366(6464), 447-453. `https://doi.org/10.1126/science.aax2342
    <https://doi.org/10.1126/science.aax2342>`__

    Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine Learning:
    Limitations and Opportunities*. MIT Press, Cambridge, MA.

    Uno, H., Cai, T., Tian, L. and Wei, L. J. (2007). Evaluating prediction rules for
    t-year survivors with censored regression models. *Journal of the American
    Statistical Association*, 102(478), 527-537.
    `https://doi.org/10.1198/016214507000000149
    <https://doi.org/10.1198/016214507000000149>`__

    Steyerberg, E. W., Vickers, A. J., Cook, N. R., Gerds, T., Gonen, M., Obuchowski,
    N., Pencina, M. J. and Kattan, M. W. (2010). Assessing the performance of
    prediction models: a framework for traditional and novel measures. *Epidemiology*,
    21(1), 128-138. `https://doi.org/10.1097/EDE.0b013e3181c30fb2
    <https://doi.org/10.1097/EDE.0b013e3181c30fb2>`__

    Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P., Larsson, H.
    and Mallett, S. (2016). Prediction of violent reoffending on release from prison:
    derivation and external validation of a scalable tool. *The Lancet Psychiatry*,
    3(6), 535-543. `https://doi.org/10.1016/S2215-0366(16)00103-6
    <https://doi.org/10.1016/S2215-0366(16)00103-6>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    .. rdoc end

    References
    ----------
    Hanley, J. A. and McNeil, B. J. (1982). The meaning and use of the area
    under a receiver operating characteristic (ROC) curve. Radiology, 143(1),
    29-36. doi:10.1148/radiology.143.1.7063747

    DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing
    the areas under two or more correlated receiver operating characteristic
    curves: a nonparametric approach. Biometrics, 44(3), 837-845.
    doi:10.2307/2531595

    Brier, G. W. (1950). Verification of forecasts expressed in terms of
    probability. Monthly Weather Review, 78(1), 1-3. doi:10.1175/1520-0493(1950)078<0001:vofeit>2.0.co;2

    Cox, D. R. (1958). Two further applications of a model for binary
    regression. Biometrika, 45(3-4), 562-565. doi:10.1093/biomet/45.3-4.562

    Hosmer, D. W. and Lemeshow, S. (1980). Goodness of fit tests for the
    multiple logistic regression model. Communications in Statistics -
    Theory and Methods, 9(10), 1043-1069. doi:10.1080/03610928008827941

    Obermeyer, Z., Powers, B., Vogeli, C. and Mullainathan, S. (2019).
    Dissecting racial bias in an algorithm used to manage the health of
    populations. Science, 366(6464), 447-453. doi:10.1126/science.aax2342

    Examples
    --------
    >>> r = rskval(score=[0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9],
    ...            y=[0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1])
    >>> round(r['auc']['auc'][0], 7), round(r['auc']['se'][0], 7)
    (0.7777778, 0.1448712)
    >>> round(r['brier']['brier'][0], 7)
    0.1947917
    """
    return jcall("rskval", score=score, y=y, grp=grp, w=w, score2=score2, bins=bins, cut=cut,
                 cuts=cuts, cost=cost, time=time, event=event, at=at, cens=cens, prob=prob,
                 alt=alt, level=level)


def dynprb(d: Any, id: Any, y: Any, time: Any = "time", x: Any = None, nq: Any = 12,
           level: Any = 0.95, maxit: Any = 100, tol: Any = 1e-8) -> Any:
    r"""Dynamic random-effects probit: state dependence against heterogeneity.

    The arguments and the result are those of R's ``dynprb()``: see its help
    page. ``d`` is a dict of columns, one row per person and period.


    .. rdoc begin

    Parameters
    ----------
    d
        A data frame in long form, one row per person and period.
    id
        The name of the column that identifies the person.
    y
        The name of the 0/1 outcome column (``NA`` where not observed).
    time
        The name of the period column: numbers, equally spaced. Default ``"time"``.
    x
        ``NULL`` or the names of the covariate columns: numbers (``NA`` where not
        observed). ``NULL``, the default, fits the model with the lagged outcome,
        ``y0`` and the intercept only.
    nq
        The number of quadrature points: a whole number from 2 to 200. Default ``12``.
    level
        The confidence level of the intervals: one number strictly between 0 and 1.
        Default ``0.95``.
    maxit
        The most Newton-Raphson iterations: a whole number from - Default ``100``.
    tol
        The largest change of a parameter in a step that ends the iterations: one
        positive number. Default ``1e-8``.

    Returns
    -------
    An object of class ``dynprb``, a list: ``coef``, one row per parameter (``term``:
    ``lag``, the covariates, ``(Intercept)``, ``y0``, ``m.<covariate>`` for the means
    and ``sigma``; ``est``, ``se``, ``rse``, ``z``, ``p``, ``lo``, ``hi``; ``z`` and
    ``p`` are ``NA`` for ``sigma``); ``ape``, a named vector for the lagged outcome
    (``est``, ``se``, ``rse``, ``lo``, ``hi``, and ``pool``, the same effect in the
    pooled probit); ``pool``, the pooled probit (``term``, ``est``, ``se``); ``stat``,
    a named vector (``loglik``, ``loglik0`` of the pooled probit, ``lr``, ``plr``,
    ``sigma``, ``rho``, ``nq``, ``qchk``, ``iter``, ``conv`` 1 when converged, ``n``
    persons, ``nobs`` rows that enter, ``ndrop``); ``var`` and ``rvar``, the variance
    matrices; ``notes``, text; and ``level``.

    .. rdoc end

    Notes
    -----
    Model. :math:`y_{it} = 1(\gamma y_{i,t-1} + x_{it}^\top \beta + c_i +
    e_{it} > 0)`, :math:`e_{it} \sim N(0, 1)`, with Wooldridge's (2005)
    :math:`c_i = a_0 + a_1 y_{i0} + \bar x_i^\top a_2 + \sigma u_i`,
    :math:`u_i \sim N(0, 1)`, :math:`y_{i0}` the first observed outcome and
    :math:`\bar x_i` the means over the periods that enter. With
    :math:`z_{it} = (y_{i,t-1}, x_{it}, 1, y_{i0}, \bar x_i)`, the parameters
    are :math:`\theta` (rows ``lag``, covariates, ``(Intercept)``, ``y0``,
    ``m.<covariate>``) and :math:`\sigma \ge 0`.

    Estimator. :math:`\ell = \sum_i \log \int \prod_t \Phi(q_{it}(z_{it}^\top
    \theta + \sigma u)) \phi(u)\, du`, :math:`q = 2y - 1`, by adaptive
    Gauss-Hermite quadrature with ``nq`` points at each person's mode
    :math:`\hat u_i` and scale :math:`\hat s_i`: :math:`L_i \approx \sqrt2
    \hat s_i \sum_k \omega_k e^{a_k^2} f_i(\hat u_i + \sqrt2 \hat s_i a_k)`.
    The rule comes here from Newton's method on the Hermite recurrence (R
    finds it as eigenvalues); both are exact to rounding.

    Variance. ``var`` :math:`= (-H)^{-1}`, ``rvar`` :math:`= (-H)^{-1}
    (\sum_i g_i g_i^\top) (-H)^{-1}` (persons as clusters), analytic
    derivatives with the nodes fixed; Wald intervals; none for ``sigma``'s
    :math:`z` and :math:`p`.

    Average partial effect. :math:`\mathrm{APE} = \overline{\Phi((\gamma +
    m_{it}) / \sqrt{1 + \sigma^2}) - \Phi(m_{it} / \sqrt{1 + \sigma^2})}`,
    delta-method errors; ``rho`` :math:`= \sigma^2 / (1 + \sigma^2)`.

    Test of no heterogeneity. ``lr`` :math:`= 2(\ell - \ell_0)` against the
    pooled probit; ``plr`` :math:`= P(\chi^2_1 > \mathrm{lr}) / 2`, the
    boundary mixture (Self and Liang 1987).

    Algorithm. Newton-Raphson from the pooled probit times
    :math:`\sqrt{1.25}` and :math:`\sigma = 0.5`; steps halved up to 20 times
    unless below 0.001; the outer product of the scores where :math:`-H` is
    not positive definite; stop at a step below ``tol``. ``qchk``: one step
    with :math:`2\,nq` points in standard errors (a warning above 0.01).

    Assumptions. Normal person effect given :math:`y_{i0}`,
    :math:`\bar x_i`; strictly exogenous covariates; first-order dynamics;
    equally spaced periods; gaps unrelated to the outcome.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Person :math:`i = 1, \dots, n` is seen in periods :math:`t`; :math:`y_{it} \in \{0, 1\}`
    is the outcome, :math:`x_{it}` the covariates (``x``), :math:`y_{i0}` the person's
    first observed outcome and :math:`T_i` the set of the person's periods that enter
    (below), :math:`N = \sum_i |T_i|`. The model is

    .. math::

       y_{it} = 1\{\gamma y_{i,t-1} + x_{it}^\top \beta + c_i + e_{it} > 0\}, \qquad e_{it} \sim N(0, 1) \ \mbox{independent},

    with a person effect :math:`c_i`. Because the first outcome of a person seen
    part-way through a career depends on :math:`c_i` too, the effect is modelled given
    it (Wooldridge 2005):

    .. math::

       c_i = a_0 + a_1 y_{i0} + \bar x_i^\top a_2 + \sigma u_i, \qquad u_i \sim N(0, 1),

    :math:`\bar x_i` the person's means of the covariates over :math:`T_i` (the periods
    after the first, as Rabe-Hesketh and Skrondal 2013 advise: means that include the
    first period bias the estimates in short panels). Writing
    :math:`z_{it} = (y_{i,t-1}, x_{it}, 1, y_{i0}, \bar x_i)` and
    :math:`\theta = (\gamma, \beta, a_0, a_1, a_2)`, the parameters are :math:`\theta` (rows
    ``lag``, the covariates, ``(Intercept)``, ``y0``, ``m.<covariate>`` of ``coef``)
    and :math:`\sigma \ge 0` (row ``sigma``), the standard deviation of the person effect
    on the scale on which the error has variance 1. The coefficients are on the scale
    of the latent index given the person effect; dividing by :math:`\sqrt{1 + \sigma^2}`
    gives the population-averaged scale of a pooled probit.

    **Estimator**

    :math:`(\hat\theta, \hat\sigma)` maximise the log-likelihood
    :math:`\ell = \sum_i \log L_i`,

    .. math::

       L_i(\theta, \sigma) = \int_{-\infty}^{\infty} \prod_{t \in T_i} \Phi\{q_{it} (z_{it}^\top \theta + \sigma u)\}\, \phi(u)\, du, \qquad q_{it} = 2 y_{it} - 1,

    :math:`\Phi` and :math:`\phi` the standard normal distribution and density. The
    integral is computed by adaptive Gauss-Hermite quadrature (Liu and Pierce 1994):
    with :math:`\hat u_i` the mode in :math:`u` of the logarithm of the integrand
    :math:`f_i(u)`, :math:`\hat s_i = \{-\partial^2 \log f_i(\hat u_i) / \partial u^2\}^{-1/2}`,
    and :math:`(a_k, \omega_k)`, :math:`k = 1, \dots, nq`, the nodes and weights of the
    Gauss-Hermite rule for the weight :math:`e^{-a^2}`,

    .. math::

       L_i \approx \sqrt2\, \hat s_i \sum_{k=1}^{nq} \omega_k\, e^{a_k^2}\, f_i(\hat u_i + \sqrt2\, \hat s_i a_k).

    ``loglik`` is this approximation at the estimates. ``pool`` is the probit of
    :math:`y_{it}` on the same :math:`z_{it}` with :math:`\sigma = 0` (its log-likelihood
    is ``loglik0``).

    **Variance and intervals**

    With :math:`g_i` the score of person :math:`i` and :math:`H` the Hessian of
    :math:`\ell` in :math:`(\theta, \sigma)`, computed analytically at the quadrature
    nodes (the nodes held fixed),

    .. math::

       \mathrm{var} = (-H)^{-1}, \qquad \mathrm{rvar} = (-H)^{-1} \Big(\sum_i g_i g_i^\top\Big) (-H)^{-1},

    the inverse observed information and the sandwich with the persons as clusters (no
    small-sample factor). ``se`` and ``rse`` are the square roots of their diagonals;
    ``z``, ``p`` (two-sided normal) and the interval
    :math:`\hat\theta_k \pm z_{(1 + level)/2}\, \mathrm{se}_k` use ``se``. For ``sigma`` no
    ``z`` or ``p`` is given (the value 0 is on the boundary; see the test below), and
    its interval is the Wald interval on the natural scale, not truncated at 0.

    **Average partial effect and the share of heterogeneity**

    With :math:`m_{it} = z_{it}^\top \hat\theta - \hat\gamma y_{i,t-1}`, the index without
    the lag, the effect of the lagged outcome on the probability of the outcome,
    averaged over the person effect and over the rows, is

    .. math::

       \widehat{\mathrm{APE}} = \frac1N \sum_i \sum_{t \in T_i} \Big[\Phi\Big(\frac{\hat\gamma + m_{it}}{\sqrt{1 + \hat\sigma^2}}\Big) - \Phi\Big(\frac{m_{it}}{\sqrt{1 + \hat\sigma^2}}\Big)\Big],

    with standard errors :math:`(\nabla^\top V \nabla)^{1/2}` by the delta method,
    :math:`\nabla` the gradient of the expression in :math:`(\theta, \sigma)` with the
    covariates taken as fixed and :math:`V` ``var`` (``se``) or ``rvar`` (``rse``); the
    interval is :math:`\pm z\,\mathrm{se}`. ``pool`` of ``ape`` is the same expression
    at the pooled probit (:math:`\sigma = 0`). ``rho`` is
    :math:`\hat\sigma^2 / (1 + \hat\sigma^2)`, the share of the variance of
    :math:`\sigma u_i + e_{it}` that is the person's, equal to the correlation of that
    composite error between two periods.

    **Test of no heterogeneity**

    :math:`H_0: \sigma = 0` against :math:`\sigma > 0` by the likelihood-ratio statistic
    ``lr`` :math:`= 2 (\ell - \ell_0)`, :math:`\ell_0` the pooled probit's, taken as 0 when
    at most :math:`10^{-10} \max(1, |\ell_0|)` (negative, or a difference at the rounding
    of the two log-likelihoods). The null value is on the boundary of the parameter
    space, so the asymptotic reference distribution is the equal mixture of a point
    mass at 0 and a chi-square on 1 degree of freedom (Self and Liang 1987): ``plr`` is
    :math:`\frac12 P(\chi^2_1 > lr)`, and 1 when ``lr`` is 0. A lag coefficient that falls
    from the pooled probit (``pool``) to this fit is the part of the apparent state
    dependence that heterogeneity explains.

    **Algorithm**

    The pooled probit is fitted by Newton-Raphson from 0. The random-effects likelihood
    is maximised by Newton-Raphson from the pooled coefficients times
    :math:`\sqrt{1.25}` and :math:`\sigma = 0.5`, in :math:`\sigma` itself (the
    likelihood is even in it; the absolute value is reported). At each evaluation the
    modes :math:`\hat u_i` are found by Newton's method (at most 50 steps, to 1e-10) and
    the score and Hessian are computed analytically with the nodes held fixed. A step
    is halved, up to 20 times, while it lowers the likelihood, unless its largest
    element is below 0.001, when it is taken whole; where :math:`-H` is not positive
    definite the outer product of the scores replaces it. The iterations end when the
    largest element of a step is below ``tol`` (``conv`` 1), after ``maxit`` steps, or
    when no step raises the likelihood (``conv`` 0, with a warning). One evaluation
    costs of the order of :math:`N \cdot nq \cdot p^2` operations for :math:`p` parameters.
    After the fit one Newton step is computed with :math:`2\, nq` points: ``qchk`` is
    the largest change of an estimate in units of its standard error, and a warning is
    given when it passes 0.01 (raise ``nq``).

    **Which rows enter**

    The periods must be equally spaced: the smallest gap between two distinct values of
    ``time`` is the period, and every time must be a whole number of periods from the
    first. A row enters (is in :math:`T_i`) when its outcome and covariates are
    observed and the same person's outcome one period earlier is observed.
    :math:`y_{i0}` is the person's first observed outcome, whenever that is, so panels
    may be unbalanced at either end. After a gap (a missing period, or an outcome that
    is ``NA``) the next row has no lagged outcome and is left out; the rows after it
    enter again, with the same :math:`y_{i0}` and person effect: the gap is taken as
    unrelated to the outcome. A person with no row that enters is dropped (``ndrop``).
    A mean :math:`\bar x` (or :math:`y_{i0}`) that is constant or a linear combination
    of the other columns (the mean of a covariate that does not change over time, of a
    period indicator in a balanced panel) is left out and named in ``notes``.

    **Assumptions**

    Given :math:`y_{i0}` and :math:`\bar x_i` the person effect is normal with constant
    variance and independent of the covariates in every period (strict exogeneity: no
    feedback from past outcomes to later covariates); the errors are independent
    standard normal; the dynamics are of first order with a coefficient common to all
    persons. State dependence is identified from these assumptions and the functional
    form: a wrong distribution of the person effect, or serially correlated errors,
    shows up as state dependence. A positive :math:`\gamma` for recorded events
    (arrests) may be the recording (surveillance of known people) rather than
    behaviour. Heckman's (1981) own estimator, a separate equation for the first
    period, is not offered (Stewart 2007 applies both).

    **Edge cases**

    Missing outcomes and covariates mark rows as not observed; missing ``id`` or
    ``time``, two rows of a person in one period, and unequal spacing are refused. A
    lagged outcome that is the same in every row, a constant covariate, or a covariate
    that is a linear combination of earlier ones is refused, naming it; so is a pooled
    probit without a finite maximum (an outcome predicted perfectly). When
    :math:`\hat \sigma` is 0 or close to it the fit is the pooled probit and the
    standard error of ``sigma`` means little.

    **Relation to other software**

    The estimates are those of a random-intercept probit of the outcome on
    :math:`z_{it}`:
    ``lme4::glmer(y ~ lag + x + y0 + mx + (1 | id), family = binomial("probit"), nAGQ = nq)`` gives them
    to the tolerance of its optimiser. It is the model that Stata's ``xtprobit, re``
    fits to the same columns (not compared here).

    **References**

    Heckman, J. J. (1981). The incidental parameters problem and the problem of initial
    conditions in estimating a discrete time-discrete data stochastic process. In C. F.
    Manski and D. McFadden (eds), *Structural Analysis of Discrete Data with
    Econometric Applications*, 179-195. MIT Press, Cambridge, MA.

    Wooldridge, J. M. (2005). Simple solutions to the initial conditions problem in
    dynamic, nonlinear panel data models with unobserved heterogeneity. *Journal of
    Applied Econometrics*, 20(1), 39-54. `https://doi.org/10.1002/jae.770
    <https://doi.org/10.1002/jae.770>`__

    Stewart, M. B. (2007). The interrelated dynamics of unemployment and low-wage
    employment. *Journal of Applied Econometrics*, 22(3), 511-531.
    `https://doi.org/10.1002/jae.922 <https://doi.org/10.1002/jae.922>`__

    Rabe-Hesketh, S. and Skrondal, A. (2013). Avoiding biased versions of Wooldridge's
    simple solution to the initial conditions problem. *Economics Letters*, 120(2),
    346-349. `https://doi.org/10.1016/j.econlet.2013.05.009
    <https://doi.org/10.1016/j.econlet.2013.05.009>`__

    Liu, Q. and Pierce, D. A. (1994). A note on Gauss-Hermite quadrature. *Biometrika*,
    81(3), 624-629. `https://doi.org/10.1093/biomet/81.3.624
    <https://doi.org/10.1093/biomet/81.3.624>`__

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood
    estimators and likelihood ratio tests under nonstandard conditions. *Journal of the
    American Statistical Association*, 82(398), 605-610.
    `https://doi.org/10.1080/01621459.1987.10478472
    <https://doi.org/10.1080/01621459.1987.10478472>`__

    Nagin, D. and Paternoster, R. (2000). Population heterogeneity and state
    dependence: state of the evidence and directions for future research. *Journal of
    Quantitative Criminology*, 16(2), 117-144. `https://doi.org/10.1023/A:1007502804941
    <https://doi.org/10.1023/A:1007502804941>`__

    .. rdoc end

    References
    ----------
    Heckman, J. J. (1981). The incidental parameters problem and the problem
    of initial conditions in estimating a discrete time-discrete data
    stochastic process. In C. F. Manski and D. McFadden (eds), Structural
    Analysis of Discrete Data with Econometric Applications, 179-195. MIT
    Press.

    Wooldridge, J. M. (2005). Simple solutions to the initial conditions
    problem in dynamic, nonlinear panel data models with unobserved
    heterogeneity. Journal of Applied Econometrics, 20(1), 39-54.
    doi:10.1002/jae.770

    Rabe-Hesketh, S. and Skrondal, A. (2013). Avoiding biased versions of
    Wooldridge's simple solution to the initial conditions problem.
    Economics Letters, 120(2), 346-349. doi:10.1016/j.econlet.2013.05.009

    Liu, Q. and Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
    Biometrika, 81(3), 624-629. doi:10.1093/biomet/81.3.624

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
    likelihood estimators and likelihood ratio tests under nonstandard
    conditions. Journal of the American Statistical Association, 82(398),
    605-610. doi:10.1080/01621459.1987.10478472

    Examples
    --------
    >>> ids = [i for i in range(60) for k in range(5)]
    >>> per = [k for i in range(60) for k in range(5)]
    >>> yy = [int((i * 37 + k * 11) % 13 < 2 + 7 * (i % 3 == 0))
    ...       for i in range(60) for k in range(5)]
    >>> r = dynprb({"id": ids, "t": per, "y": yy}, id="id", y="y", time="t", nq=8)
    >>> round(r['coef']['est'][0], 4), round(r['stat']['sigma'], 4)
    (0.7167, 0.1919)
    >>> round(r['ape']['est'], 4)
    0.257
    """
    return jcall("dynprb", d=d, id=id, y=y, time=time, x=x, nq=nq, level=level, maxit=maxit,
                 tol=tol)
