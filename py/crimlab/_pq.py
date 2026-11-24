# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Returns
    -------
    Record with ``coef`` (term, est, se, t, p, lo, hi), ``vcov``, ``n``,
    ``df``, ``level``.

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

    Returns
    -------
    Record with ``grp``, ``dif``, ``group``, ``q``, ``nrep``, ``level``.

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

    Returns
    -------
    Record with ``coef`` (rows mean, dif), ``vcov``, ``n``, ``df``,
    ``tbar``, ``level``.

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

    Returns
    -------
    Record with ``est``, ``toc``, ``ate``, ``n``, ``nboot``, ``level``.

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

    Returns
    -------
    Record with ``tree``, ``pred``, ``total``, ``value``, ``base``,
    ``depth``, ``exact``, ``names``.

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

    Returns
    -------
    Record with ``curve``, ``est``, ``tot``, ``n``, ``nboot``, ``level``.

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

    Returns
    -------
    Record with ``tau``, ``var``, ``lo``, ``hi``, ``ate``, ``score``,
    ``pred``, ``imp``, ``fold``, ``mthd``, ``level`` and with ``newx``
    ``new``.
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

    Returns
    -------
    Record with ``tree``, ``tau``, ``leaf``, ``split``, ``crit``,
    ``names``, ``level``.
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

    Returns
    -------
    Record with ``att``, ``eff``, ``y0``, ``l``, ``unit``, ``time``,
    ``lam``, ``cv``, ``rank``, ``iter``, ``conv``, ``nobs``.
    """
    return jcall("mcnnm", y=y, unit=unit, time=time, trt=trt, lam=lam, nlam=nlam, nfold=nfold,
                 tol=tol, maxit=maxit, seed=seed)
