# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    References
    ----------
    Rao, J. N. K. and Wu, C. F. J. (1988). Resampling inference with complex
    survey data. Journal of the American Statistical Association, 83(401),
    231-241. doi:10.1080/01621459.1988.10478591

    Rao, J. N. K., Wu, C. F. J. and Yue, K. (1992). Some recent work on
    resampling methods for complex surveys. Survey Methodology, 18(2), 209-217.

    Yeo, D., Mantel, H. and Liu, T.-P. (1999). Bootstrap variance estimation
    for the National Population Health Survey. Proceedings of the Survey
    Research Methods Section, American Statistical Association.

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
