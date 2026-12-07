# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Regression models for unordered outcomes, grouped decisions and quantiles:
``mnlogt()``, ``mlvlgt()`` and ``qntreg()``, through clab_jrun() (cli/jmdl.inc).

Each takes the arguments of the R function of its name, with the same
defaults (None stands for an argument left out), checks them in the order
and words of R, and returns the same result. A factor has no counterpart
here: a text column's levels are in the order of their bytes, the first
being the reference; pass ``ref`` to ``mnlogt()`` to choose another."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def mnlogt(data: Any, y: Any, x: Any, ref: Any = None, clus: Any = None, w: Any = None,
           at: Any = None, level: Any = 0.95, maxit: Any = 100) -> Any:
    r"""Multinomial logit.

    The baseline-category logit of an unordered outcome by maximum
    likelihood: coefficients with relative-risk ratios, tests of each
    covariate, average marginal effects and predicted probabilities. It
    does not fit covariates that vary by category, does not test the
    independence of irrelevant alternatives, and does not penalise the
    likelihood.

    Parameters
    ----------
    data : mapping of columns
        One row per decision.
    y : str
        The outcome column; each distinct value is a category.
    x : str or list of str
        The covariate columns: numbers or booleans (one column each) or
        text (an indicator of each level but the first).
    ref : optional
        The reference category; the first (sorted) by default.
    clus : str, optional
        The column of clusters, for the cluster-robust covariance.
    w : str, optional
        The column of case weights, from 0.
    at : mapping of columns, optional
        Covariate profiles, one per row, for predicted probabilities.
    level : float
        The level of the intervals.
    maxit : int
        The most Newton steps.

    Returns
    -------
    Record
        ``coef`` (``out``, ``term``, ``est``, ``se``, ``z``, ``p``, ``rrr``,
        ``lo``, ``hi``), ``test`` (``term``, ``lr``, ``df``, ``p``, ``wald``,
        ``pw``), ``lr`` (``stat``, ``df``, ``p``), ``fit`` (``loglik``,
        ``null``, ``r2``, ``aic``, ``bic``, ``iter``, ``conv``), ``ame``
        (``term``, ``lev``, ``est``, ``se``, ``z``, ``p``, ``lo``, ``hi``),
        ``prob`` (None, or ``prof``, ``lev``, ``p``, ``se``, ``lo``, ``hi``),
        ``vcov``, ``lev``, ``ref``, ``n``, ``ncl``, ``level``, ``notes``; and
        ``warnings`` when R would warn (no convergence, separation).

    Notes
    -----
    *Setting.* Rows :math:`i = 1, \dots, n`, outcome
    :math:`y_i \in \{1, \dots, K\}` (1 the reference), design row
    :math:`x_i \in \mathbb{R}^p` (a 1, then the covariates), fixed case
    weight :math:`w_i \ge 0`, :math:`W = \sum_i w_i`, cluster
    :math:`g(i) \in \{1, \dots, G\}`. The model is

    .. math:: \pi_{ik} = P(y_i = k \mid x_i) =
        \frac{\exp(x_i^\top\beta_k)}{\sum_{l=1}^{K} \exp(x_i^\top\beta_l)},
        \qquad \beta_1 = 0,

    with :math:`\theta = (\beta_2, \dots, \beta_K)` of length
    :math:`q = (K - 1)p`. ``rrr`` is :math:`\exp(\beta_{kj})`, the factor on
    the odds of category :math:`k` against the reference per unit of
    covariate :math:`j`.

    *Estimator.* :math:`\hat\theta` maximises the concave
    :math:`\ell(\theta) = \sum_i w_i \log \pi_{i y_i}`, with score and
    information blocks

    .. math:: U_k = \sum_i w_i \{1(y_i = k) - \pi_{ik}\} x_i, \qquad
        A_{kl} = \sum_i w_i \pi_{ik} \{1(k = l) - \pi_{il}\} x_i x_i^\top .

    *Variance.* :math:`\hat V = A^{-1}`, or with ``clus`` the sandwich
    :math:`\frac{G}{G-1} A^{-1} (\sum_g s_g s_g^\top) A^{-1}`,
    :math:`s_g` the sum over the rows of cluster :math:`g` of
    :math:`w_i \{1(y_i = k) - \pi_{ik}\}_{k \ge 2} \otimes x_i`. ``z``
    :math:`= \hat\beta / se`, ``p`` :math:`= 2\Phi(-|z|)`; the interval of
    ``rrr`` is :math:`\exp(\hat\beta \pm z_{(1+c)/2}\, se)`.

    *Tests.* For covariate :math:`j` with columns :math:`C_j`,
    :math:`LR_j = 2\{\ell(\hat\theta) - \ell(\hat\theta_{-j})\}` (a fit
    without it) and :math:`W_j = \hat\theta_j^\top \hat V_{jj}^{-1}
    \hat\theta_j`, both referred to :math:`\chi^2` on
    :math:`(K - 1)|C_j|` degrees of freedom (asymptotic). ``lr`` is
    :math:`2(\ell - \ell_0)` on :math:`q - (K - 1)`, with
    :math:`\ell_0 = \sum_k W_k \log(W_k / W)`. McFadden's
    :math:`R^2 = 1 - \ell/\ell_0`, :math:`AIC = -2\ell + 2q`,
    :math:`BIC = -2\ell + q \log W`. With ``clus`` read the Wald columns.

    *Marginal effects.* For a column that is not 0/1,
    :math:`AME_{jk} = W^{-1} \sum_i w_i \pi_{ik} (\beta_{kj} -
    \sum_l \pi_{il} \beta_{lj})`; for a 0/1 column or a level of a text
    column, :math:`W^{-1} \sum_i w_i \{\pi_k(x_i^{(1)}) - \pi_k(x_i^{(0)})\}`
    (the column at 1 and at 0, the other levels at 0). Standard errors of
    ``ame`` and ``prob`` are :math:`\sqrt{g^\top \hat V g}` with
    :math:`\partial \pi_k / \partial \beta_l = \pi_k \{1(k = l) - \pi_l\} x`
    (delta method, covariates fixed); intervals estimate
    :math:`\pm z\, se`, for ``prob`` cut at 0 and 1.

    *Algorithm.* Newton-Raphson on the full :math:`q \times q` system from
    0, the step halved (at most 30 times) while it lowers :math:`\ell`,
    until no coefficient moves by more than
    :math:`10^{-10}(1 + |\theta_j|)`. Under separation (the log-likelihood
    rises by at most :math:`10^{-10}(1 + |\ell|)` twice running while a
    coefficient still moves by more than :math:`10^{-3}(1 + |\theta_j|)`, a
    heuristic sign) the steps stop, ``conv`` is 0 and the coefficients
    still moving are named.

    *Assumptions.* Independent rows (or clusters), log odds linear in
    :math:`x`, frequency weights; the model implies the independence of
    irrelevant alternatives, which is not tested. Missing values are
    refused; rows of weight 0 are left out.

    *Other software.* ``nnet::multinom`` and Stata's ``mlogit`` (``rrr``,
    ``vce(cluster)``; ``margins, dydx(*)`` for ``ame``) give the same.


    .. rdoc begin

    From the R help page:

    It does not fit covariates that vary by category (the conditional logit), does not
    test the independence of irrelevant alternatives, and does not penalise the
    likelihood: under separation it reports that there is no finite estimate.

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` with outcome :math:`y_i \in \{1, \dots, K\}` (category 1 the
    reference ``ref``), the row :math:`x_i \in \mathbb{R}^p` of the design (a 1, then the
    covariates; a factor or text column contributes an indicator of each of its levels
    but the first), a fixed case weight :math:`w_i \ge 0` (1 without ``w``) and, with
    ``clus``, a cluster :math:`g(i) \in \{1, \dots, G\}`. :math:`W = \sum_i w_i`. The outcomes
    are random, the covariates and weights fixed. The model is

    .. math::

       \pi_{ik} = P(y_i = k \mid x_i) = \frac{\exp(x_i^\top\beta_k)}{ \sum_{l = 1}^{K} \exp(x_i^\top\beta_l)}, \qquad \beta_1 = 0,

    with parameter :math:`\theta = (\beta_2^\top, \dots, \beta_K^\top)^\top` of length
    :math:`q = (K - 1)p`, category by category: the order of ``coef`` and ``vcov``. Then
    :math:`\log(\pi_{ik} / \pi_{i1}) = x_i^\top\beta_k`, and :math:`\exp(\beta_{kj})`
    (``rrr``, the relative-risk ratio) multiplies the odds of category :math:`k`
    against the reference per unit of covariate :math:`j`. With another reference
    :math:`r` the coefficients are :math:`\beta_k - \beta_r`. A positive
    :math:`\beta_{kj}` does not by itself say that :math:`\pi_{ik}` rises with the
    covariate: that depends on the other categories' slopes, and is what ``ame``
    reports.

    **Estimator**

    :math:`\hat\theta` maximises the weighted log-likelihood

    .. math::

       \ell(\theta) = \sum_{i = 1}^{n} w_i \log \pi_{i y_i},

    which is concave. Its score and information (minus its Hessian, which does not
    depend on :math:`y`) are, in blocks for categories :math:`k, l \ge 2`,

    .. math::

       U_k = \sum_i w_i \{1(y_i = k) - \pi_{ik}\}\, x_i, \qquad A_{kl} = \sum_i w_i\, \pi_{ik}\{1(k = l) - \pi_{il}\}\, x_i x_i^\top.

    **Variance and intervals**

    Without ``clus``, :math:`\hat V = A(\hat\theta)^{-1}`, the inverse of the observed
    (here also expected) information. With ``clus``, the cluster sandwich

    .. math::

       \hat V = \frac{G}{G - 1}\, A^{-1} \Big(\sum_{g = 1}^{G} s_g s_g^\top\Big) A^{-1}, \qquad s_g = \sum_{i:\, g(i) = g} w_i\, \{1(y_i = k) - \pi_{ik}\}_{k = 2}^{K} \otimes x_i,

    at :math:`\hat\theta`, with no further correction for the number of parameters.
    ``se`` is the square root of the diagonal; ``z`` :math:`= \hat\beta / se` and ``p``
    :math:`= 2\Phi(-|z|)` test :math:`\beta_{kj} = 0` (two-sided, asymptotic normal); the
    interval of ``rrr`` is :math:`\exp(\hat\beta \pm z_{(1 + c)/2}\, se)` at ``level``
    :math:`c`.

    **Tests and fit statistics**

    For covariate :math:`j` with columns :math:`C_j` of the design (one, or a factor's
    indicators) and :math:`d_j = (K - 1)|C_j|`, ``test`` gives, for the hypothesis that all
    its coefficients are 0, the likelihood-ratio statistic and the Wald statistic,

    .. math::

       LR_j = 2\{\ell(\hat\theta) - \ell(\hat\theta_{-j})\}, \qquad W_j = \hat\theta_j^\top \hat V_{jj}^{-1} \hat\theta_j,

    :math:`\hat\theta_{-j}` the maximum without the columns :math:`C_j` (a second fit)
    and :math:`\hat\theta_j`, :math:`\hat V_{jj}` the coefficients of :math:`C_j` and
    their block of :math:`\hat V`; both are referred to :math:`\chi^2_{d_j}`
    (asymptotic; ``p`` and ``pw``). ``lr`` is the test of all slopes,
    :math:`2(\ell - \ell_0)` on :math:`q - (K - 1)` degrees of freedom, with the
    log-likelihood of the model with intercepts only in closed form,

    .. math::

       \ell_0 = \sum_{k = 1}^{K} W_k \log(W_k / W), \qquad W_k = \sum_{i:\, y_i = k} w_i.

    The likelihood-ratio tests take the rows as independent: with ``clus`` read the
    Wald columns, which use the sandwich. In ``fit``, McFadden's
    :math:`R^2 = 1 - \ell / \ell_0`, :math:`AIC = -2\ell + 2q` and :math:`BIC = -2\ell + q \log W`
    (:math:`W = n` without weights).

    **Marginal effects and predicted probabilities**

    ``ame`` is the average effect of each column :math:`j` of the design on each
    :math:`\pi_k`, every other covariate as observed. For a column that is not 0/1 it
    is the average derivative,

    .. math::

       AME_{jk} = \frac{1}{W}\sum_i w_i\, \pi_{ik}\Big(\beta_{kj} - \sum_{l = 1}^{K} \pi_{il} \beta_{lj}\Big);

    for a 0/1 column, or the indicator of a factor's level, the average discrete change

    .. math::

       AME_{jk} = \frac{1}{W}\sum_i w_i\, \{\pi_k(x_i^{(1)}) - \pi_k(x_i^{(0)})\},

    :math:`x_i^{(1)}` and :math:`x_i^{(0)}` the row with the column at 1 and at 0 (the
    factor's other indicators at 0 in both: the level against the first level). The
    effects of a column sum to 0 over :math:`k`. With ``at``, ``prob`` holds
    :math:`\pi_k(x)` at each profile. Standard errors are by the delta method,
    :math:`\sqrt{g^\top \hat V g}`, with the analytic gradient :math:`g` in :math:`\theta`
    built from

    .. math::

       \frac{\partial \pi_k(x)}{\partial \beta_l} = \pi_k(x)\{1(k = l) - \pi_l(x)\}\, x,

    the covariates held fixed (their sampling is not accounted for). Intervals are
    estimate :math:`\pm z\, se`, for ``prob`` cut at 0 and 1; ``z`` and ``p`` of ``ame``
    are as for the coefficients.

    **Algorithm**

    Newton-Raphson on the full :math:`q \times q` block system,
    :math:`\theta \leftarrow \theta + t A^{-1} U` (by the Cholesky factor of :math:`A`), from
    :math:`\theta = 0`, with :math:`t = 1` halved (at most 30 times) while the step lowers
    :math:`\ell`. It stops, converged (``conv`` 1), when no coefficient moves by more
    than :math:`10^{-10}(1 + |\theta_j|)`; at ``maxit`` steps, with a warning (``conv``
    0); or on separation (below). The probabilities are computed by the log-sum-exp, so
    large linear predictors do not overflow. A step costs :math:`O(n p^2 K^2 + q^3)`; the
    tests of the covariates add one fit each.

    **Assumptions**

    The rows are independent given the covariates (or, with ``clus``, independent
    between clusters, any dependence within; the sandwich needs many clusters), the log
    odds of each category against the reference are linear in :math:`x`, and the
    weights are frequencies (a row of weight 2 counts as two rows, in the estimates and
    the model covariance alike; for sampling weights use the sandwich with ``clus``).
    The model implies that the odds between two categories do not depend on which other
    categories exist (independence of irrelevant alternatives); this is not tested.
    Tests and intervals are asymptotic. With a misspecified mean the coefficients
    describe the closest model in Kullback-Leibler divergence and only the sandwich
    covariance remains valid.

    **Edge cases**

    Missing values are refused, not dropped. Rows of weight 0 are left out (``n``
    counts the rows used). A category with no row is dropped with a note; with two
    categories the fit is the logistic regression. The categories are the levels of a
    factor in their order, else the sorted distinct values (text in the order of its
    bytes, as ``sort(method = "radix")``, the same in every locale); a factor covariate's
    first level is its reference, a text covariate's its first value in that order. A
    column of the design that is constant or a combination of the others is refused by
    name. When a covariate separates a category from the reference (completely, or but
    for ties) the likelihood has no maximum and the coefficients concerned run off: the
    steps stop when, twice running, :math:`\ell` rose by no more than
    :math:`10^{-10}(1 + |\ell|)` while a coefficient still moved by more than
    :math:`10^{-3}(1 + |\theta_j|)` (a heuristic sign of separation, not a proof), or
    when :math:`A` is no longer positive definite; ``conv`` is 0 and a warning and
    ``notes`` name the coefficients still moving, whose estimates and standard errors
    are not to be used.

    **Other software**

    The estimates are those of ``nnet::multinom()`` (which stops earlier by default:
    tighten its ``reltol``) and of Stata's ``mlogit`` with ``baseoutcome()`` set to
    ``ref`` (Stata's default base is the most frequent category; here the first),
    ``rrr`` its ``rrr`` option, ``clus`` its ``vce(cluster)`` with the same
    :math:`G / (G - 1)` factor, and ``ame`` and ``prob`` what ``margins, dydx(*)`` and
    ``margins, at()`` report after it for each outcome.

    Errors: ``data`` not a data frame with rows; ``y``, ``x``, ``clus`` or ``w`` not
    columns of it, or with missing values; fewer than two categories with rows; ``ref``
    not a category; a column of the design that is constant or a combination of the
    others (named); weights that are negative or all 0; fewer than two clusters; ``at``
    without a column for a covariate or with a level the fit has not seen; ``level``
    outside (0, 1); ``maxit`` not a whole number from 1 to 10000.

    **References**

    McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. In
    P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142. Academic Press. (The model
    and its likelihood.)

    Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.), chapter 8. Wiley. (The
    baseline-category logit, its score and information.)

    .. rdoc end

    References
    ----------
    McFadden, D. (1974). Conditional logit analysis of qualitative choice
    behavior. In P. Zarembka (ed.), Frontiers in Econometrics, 105-142.
    Academic Press.

    Agresti, A. (2013). Categorical Data Analysis (3rd ed.), chapter 8.
    Wiley.

    Examples
    --------
    >>> p = {"y": ["a", "a", "a", "b", "b", "c", "a", "b", "b", "c", "c", "c", "a", "b", "c",
    ... "c", "a", "b"], "x": [1, 2, 1, 3, 2, 4, 1, 3, 4, 5, 4, 6, 2, 2, 5, 3, 3, 5],
    ... "z": [0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1]}
    >>> r = mnlogt(data=p, y="y", x=["x", "z"])
    >>> round(r["coef"]["est"][1], 5), round(r["fit"]["loglik"], 5)
    (2.02305, -10.93618)
    """
    return jcall("mnlogt", data=data, y=y, x=x, ref=ref, clus=clus, w=w, at=at, level=level,
                 maxit=maxit)


def mlvlgt(y: Any, x: Any, grp: Any, w: Any = None, nq: Any = 12, at: Any = None,
           level: Any = 0.95) -> Any:
    r"""Logistic regression with a random intercept per group.

    A 0/1 outcome nested in groups (decisions in decision makers) by
    maximum likelihood with adaptive Gauss-Hermite quadrature: odds ratios
    within a group, the spread between groups (sigma, the latent
    intraclass correlation, the median odds ratio), the boundary test of
    no spread, empirical-Bayes group effects and population-averaged
    probabilities. It does not fit random slopes, more than two levels or
    crossed groups, and gives no sandwich covariance.

    Parameters
    ----------
    y : sequence of 0 and 1
    x : mapping of columns, or list of rows
        The covariates (numbers, booleans, or text as indicators); an
        intercept is added.
    grp : sequence
        The group of each row: at least two groups, one with two rows.
    w : sequence, optional
        Case weights, from 0.
    nq : int
        Quadrature nodes, 1 (Laplace) to 100.
    at : mapping of columns, optional
        Covariate profiles for predicted probabilities.
    level : float

    Returns
    -------
    Record
        ``coef`` (``term``, ``est``, ``se``, ``z``, ``p``, ``or``, ``lo``,
        ``hi``), ``sigma`` (``est``, ``se``, ``lo``, ``hi``), ``icc`` and
        ``mor`` (``est``, ``lo``, ``hi``), ``lr`` (``stat``, ``df``, ``p``),
        ``re`` (``grp``, ``n``, ``mode``, ``mean``, ``sd``, ``lo``, ``hi``),
        ``fit`` (``loglik``, ``ll0``, ``aic``, ``bic``, ``iter``, ``conv``),
        ``stab`` (``nq``, ``loglik``, ``dll``, ``dmax``), ``prob`` (None, or
        ``prof``, ``cond``, ``p``, ``se``, ``lo``, ``hi``), ``vcov`` of the
        coefficients and log sigma, ``n``, ``ngrp``, ``nq``, ``level``,
        ``notes``.

    Notes
    -----
    *Setting.* Groups :math:`j = 1, \dots, J`, rows :math:`i` in group
    :math:`j`, :math:`y_{ij} \in \{0, 1\}`, design row :math:`x_{ij}`,
    weight :math:`w_{ij}`, :math:`F(t) = 1/(1 + e^{-t})`:

    .. math:: P(y_{ij} = 1 \mid u_j) = F(x_{ij}^\top\beta + u_j), \qquad
        u_j \sim N(0, \sigma^2) .

    The parameters are :math:`\theta = (\beta, \tau)`,
    :math:`\tau = \log\sigma`; ``sigma`` is the standard deviation (Stata's
    ``melogit`` reports :math:`\sigma^2`).

    *Estimator.* With :math:`v = u/\sigma`,

    .. math:: L_j = \int e^{h_j(v)}\, dv, \quad h_j(v) = \sum_i w_{ij}
        [y_{ij}\eta_{ij} - \log(1 + e^{\eta_{ij}})] - \frac{v^2}{2} -
        \frac{1}{2}\log(2\pi), \quad \eta_{ij} = x_{ij}^\top\beta + \sigma v,

    approximated with the ``nq`` Gauss-Hermite nodes :math:`z_k` and weights
    :math:`\omega_k` (Pinheiro and Bates 1995):

    .. math:: \tilde L_j = \sqrt{2}\, \hat s_j \sum_k \omega_k e^{z_k^2}
        \exp\{h_j(\hat v_j + \sqrt{2}\, \hat s_j z_k)\}, \quad
        \hat v_j = \arg\max h_j, \quad \hat s_j = \{-h_j''(\hat v_j)\}^{-1/2} .

    ``nq = 1`` is the Laplace approximation. :math:`\hat\theta` maximises
    :math:`\tilde\ell = \sum_j \log \tilde L_j` (``loglik``).

    *Variance.* :math:`\hat V = \{-\nabla^2\tilde\ell(\hat\theta)\}^{-1}`
    (observed information). The interval of ``or`` is
    :math:`\exp(\hat\beta \pm z\, se)`; that of sigma
    :math:`\hat\sigma \exp(\pm z\, se_\tau)`, and

    .. math:: \rho = \frac{\sigma^2}{\sigma^2 + \pi^2/3}, \qquad
        MOR = \exp\{\sqrt{2\sigma^2}\, \Phi^{-1}(0.75)\}

    (Larsen and Merlo 2005) take their intervals from its ends.

    *Test.* :math:`H_0: \sigma = 0` by
    :math:`LR = 2(\tilde\ell - \ell_0)` against the logistic regression;
    0 is on the boundary, so :math:`p = \frac{1}{2} P(\chi^2_1 > LR)` for
    :math:`LR > 0` and 1 otherwise (Self and Liang 1987).

    *Group effects and probabilities.* ``re`` gives the posterior mode
    :math:`\hat\sigma\hat v_j` and the posterior mean and deviation of
    :math:`u_j` by the same quadrature, at :math:`\hat\theta` taken as
    known. ``prob`` gives ``cond`` :math:`= F(x^\top\hat\beta)` and
    :math:`p(x) = \int F(x^\top\hat\beta + \hat\sigma v)\phi(v)\, dv` (the
    trapezoid rule on 2001 points of :math:`[-9, 9]`) with a delta-method
    error.

    *Algorithm.* Nodes from the Jacobi matrix (Golub and Welsch 1969);
    each mode by Newton's method; Newton's method on
    :math:`(\beta, \tau)` from the logistic regression and
    :math:`\sigma = 1`, with the exact gradient of :math:`\tilde\ell` and
    its Hessian by central differences, steps halved while they lower
    :math:`\tilde\ell`, until no parameter moves by more than
    :math:`10^{-9}(1 + |\theta_k|)`. ``stab`` refits with twice the nodes:
    ``dll`` the change of the log-likelihood, ``dmax`` the largest change
    of an estimate in standard errors (a note above 0.01). Sigma below
    0.001: the logistic regression is reported with sigma 0.

    *Assumptions.* Normal intercepts independent of the covariates,
    independence within a group given its intercept, logit linear in
    :math:`x`, frequency weights; asymptotic in the number of groups.

    *Other software.* ``lme4::glmer(nAGQ = nq)`` maximises the same
    approximation; Stata's ``melogit, intpoints(nq)`` agrees closely.


    .. rdoc begin

    From the R help page:

    It does not fit random slopes, more than two levels, or crossed groups, and gives
    no robust (sandwich) covariance.

    ``plot()`` returns, invisibly, the rows drawn: the groups in order of their
    posterior mean, with ``label``, ``est``, ``lo`` and ``hi``.

    **Setting and notation**

    Groups :math:`j = 1, \dots, J` with rows :math:`i = 1, \dots, n_j`, :math:`n = \sum_j n_j`;
    outcome :math:`y_{ij} \in \{0, 1\}`, the row :math:`x_{ij} \in \mathbb{R}^p` of the
    design (a 1, then the covariates; a factor contributes an indicator of each level
    but the first), a fixed case weight :math:`w_{ij} \ge 0` (1 without ``w``),
    :math:`W = \sum w_{ij}`. With :math:`F(t) = 1 / (1 + e^{-t})`,

    .. math::

       \begin{aligned} P(y_{ij} = 1 \mid u_j) &= F(x_{ij}^\top\beta + u_j), \\ & u_j \sim N(0, \sigma^2) \ \mathrm{independent}, \end{aligned}

    the :math:`y_{ij}` independent given :math:`u_j`. The parameters are
    :math:`\theta = (\beta, \tau)` with :math:`\tau = \log \sigma`: the scale on which the
    fit and ``vcov`` work. ``sigma`` is the standard deviation :math:`\sigma` (as
    'lme4' prints it); Stata's ``melogit`` reports the variance :math:`\sigma^2`.
    :math:`\exp(\beta_k)` (``or``) is an odds ratio within a group (at :math:`u_j`
    fixed), larger in absolute value than the population-averaged one.

    **Estimator**

    With :math:`v = u / \sigma`, the likelihood of group :math:`j` is

    .. math::

       \begin{aligned} L_j(\theta) &= \int_{-\infty}^{\infty} \exp\{h_j(v)\}\, dv, \\ h_j(v) &= \sum_{i} w_{ij} \big[y_{ij} \eta_{ij} - \log(1 + e^{\eta_{ij}})\big] - \frac{v^2}{2} - \frac{1}{2}\log(2\pi), \end{aligned}

    :math:`\eta_{ij} = x_{ij}^\top\beta + \sigma v`. It is approximated by adaptive
    Gauss-Hermite quadrature (Pinheiro and Bates 1995) with the ``nq`` nodes
    :math:`z_k` and weights :math:`\omega_k` of the rule for
    :math:`\int e^{-z^2} f(z)\, dz`, centred and scaled at the mode of :math:`h_j`:

    .. math::

       \begin{aligned} \tilde L_j &= \sqrt{2}\, \hat s_j \sum_{k = 1}^{nq} \omega_k\, e^{z_k^2} \exp\{h_j(\hat v_j + \sqrt{2}\, \hat s_j z_k)\}, \\ \hat v_j &= \arg\max_v h_j(v), \\ \hat s_j &= \{-h_j''(\hat v_j)\}^{-1/2}, \end{aligned}

    where :math:`h_j'(v) = \sigma \sum_i w_{ij}(y_{ij} - \pi_{ij}) - v` and
    :math:`h_j''(v) = -\sigma^2 \sum_i w_{ij} \pi_{ij}(1 - \pi_{ij}) - 1`,
    :math:`\pi_{ij} = F(\eta_{ij})`. ``nq = 1`` (:math:`z_1 = 0`, :math:`\omega_1 = \sqrt\pi`)
    is the Laplace approximation
    :math:`\tilde L_j = \sqrt{2\pi}\, \hat s_j \exp\{h_j(\hat v_j)\}` that ``cntmix()`` uses
    (Breslow and Clayton 1993). :math:`\hat\theta` maximises
    :math:`\tilde\ell(\theta) = \sum_j \log \tilde L_j`, reported as ``loglik``; it is a
    full log-likelihood, comparable with that of the logistic regression (``ll0``).

    **Variance and intervals**

    :math:`\hat V = \{-\nabla^2 \tilde\ell(\hat\theta)\}^{-1}`, the inverse observed
    information of :math:`(\beta, \tau)` (``vcov``). For the coefficients, ``z``
    :math:`= \hat\beta / se`, ``p`` :math:`= 2\Phi(-|z|)`, and the interval of ``or`` is
    :math:`\exp(\hat\beta \pm z_{(1 + c)/2}\, se)` at ``level`` :math:`c`. For the spread,
    the interval is formed on the log scale and transformed: with :math:`se_\tau` the
    standard error of :math:`\hat\tau`,

    .. math::

       \begin{aligned} & \sigma: \ \hat\sigma \exp(\pm z\, se_\tau), \\ se(\hat\sigma) &= \hat\sigma\, se_\tau, \end{aligned}

    and the two measures below, increasing in :math:`\sigma`, take their interval from
    its ends. The intraclass correlation on the latent scale (the share of the variance
    of the latent propensity :math:`x^\top\beta + u + \varepsilon`, :math:`\varepsilon`
    standard logistic with variance :math:`\pi^2 / 3`, that lies between groups) and the
    median odds ratio of Larsen and Merlo (2005) are

    .. math::

       \begin{aligned} \rho &= \frac{\sigma^2}{\sigma^2 + \pi^2 / 3}, \\ MOR &= \exp\{\sqrt{2\sigma^2}\, \Phi^{-1}(0.75)\}: \end{aligned}

    the MOR is the median, over pairs of groups drawn at random, of the odds ratio
    between the same person in the group of higher and of lower propensity (the
    difference of two intercepts is :math:`N(0, 2\sigma^2)`; the median of its absolute
    value is :math:`\sqrt{2\sigma^2}\, \Phi^{-1}(0.75)`).

    **Test of no group differences**

    ``lr`` tests :math:`H_0: \sigma = 0` against :math:`\sigma > 0` with
    :math:`LR = 2\{\tilde\ell(\hat\theta) - \ell_0\}`, :math:`\ell_0` the maximised
    log-likelihood of the logistic regression without random intercepts. As 0 is on the
    boundary of the parameter space, the asymptotic null distribution is the mixture
    :math:`\frac{1}{2}\chi^2_0 + \frac{1}{2}\chi^2_1` (Self and Liang 1987), so

    .. math::

       \begin{aligned} p &= \frac{1}{2} P(\chi^2_1 > LR) \ \ (LR > 0), \\ p &= 1 \ \ (LR = 0). \end{aligned}

    **Group effects and predicted probabilities**

    ``re`` holds, for each group, summaries of the posterior of :math:`u_j = \sigma v`
    given its data at :math:`\hat\theta`, whose density in :math:`v` is
    :math:`\exp\{h_j(v)\} / L_j`: the mode :math:`\hat\sigma \hat v_j` (the conditional
    mode 'lme4' reports), and the mean and standard deviation by the same quadrature,

    .. math::

       \begin{aligned} E(v \mid y_j) &\approx \sum_k q_{jk} v_{jk}, \\ Var(v \mid y_j) &\approx \sum_k q_{jk} v_{jk}^2 - \Big(\sum_k q_{jk} v_{jk}\Big)^2, \\ q_{jk} &\propto \omega_k e^{z_k^2} \exp\{h_j( v_{jk})\}, \end{aligned}

    :math:`v_{jk} = \hat v_j + \sqrt{2}\, \hat s_j z_k`, :math:`\sum_k q_{jk} = 1`, times
    :math:`\hat\sigma` (for ``nq = 1``: the mode and :math:`\hat\sigma \hat s_j`), with the
    interval mean :math:`\pm z` sd. They take :math:`\hat\theta` as known (no allowance
    for its error) and are shrunk towards 0, the more so the smaller the group.
    ``plot()`` draws them in order with their intervals.

    With ``at``, ``prob`` gives for each profile :math:`x` the probability in the
    median group, ``cond`` :math:`= F(x^\top\hat\beta)`, and the population-averaged
    probability

    .. math::

       p(x) = \int F(x^\top\hat\beta + \hat\sigma v)\, \phi(v)\, dv,

    by the trapezoid rule on the 2001 points :math:`v = -9, -8.991, \dots, 9` (the integrand
    is analytic, so the rule converges geometrically: exact to rounding for
    :math:`\sigma` below 50). Its standard error is by the delta method,
    :math:`\sqrt{g^\top \hat V g}`, with

    .. math::

       \begin{aligned} \frac{\partial p}{\partial \beta} &= x \int F'(\cdot)\, \phi(v)\, dv, \\ \frac{\partial p}{\partial \tau} &= \sigma \int v\, F'(\cdot)\, \phi(v)\, dv, \\ F' &= F(1 - F), \end{aligned}

    and the interval :math:`p \pm z\, se` cut at 0 and 1. ``p`` is nearer 1/2 than
    ``cond``.

    **Algorithm**

    The nodes :math:`z_k` are the eigenvalues of the symmetric tridiagonal Jacobi
    matrix with off-diagonal :math:`\sqrt{k / 2}` (Golub and Welsch 1969), made
    symmetric, and :math:`\omega_k e^{z_k^2} = 1 / \sum_{m = 0}^{nq - 1} \psi_m(z_k)^2` from the
    orthonormal Hermite functions :math:`\psi_m` by their three-term recurrence, which
    keeps the small weights accurate. Each :math:`\hat v_j` is found by Newton's method
    from 0 (:math:`h_j` is strictly concave; steps capped at 2, to :math:`10^{-13}`).
    :math:`\tilde\ell` is maximised by Newton's method on :math:`(\beta, \tau)` from the
    logistic regression without random intercepts and :math:`\tau = 0`
    (:math:`\sigma = 1`), with the exact gradient of :math:`\tilde\ell` (the derivative
    of the formula above, including
    :math:`\partial \hat v_j / \partial\theta = -h_{j, v\theta} / h_j''` and
    :math:`\partial \hat s_j / \partial\theta = \frac{1}{2} \hat s_j^3\, d h_j''(\hat v_j) / d\theta`)
    and its Hessian by central differences of that gradient (steps
    :math:`10^{-5}(1 + |\theta_k|)`); the diagonal of the system is inflated when it is
    not positive definite, and a step is halved (at most 30 times) while it lowers
    :math:`\tilde\ell`. It stops, converged, when no parameter moves by more than
    :math:`10^{-9}(1 + |\theta_k|)`, or after 200 steps (``conv`` 0, with a note). The
    Hessian for :math:`\hat V` is by Richardson extrapolation of the differences at
    steps :math:`10^{-3}` and :math:`5 \times 10^{-4}` times :math:`(1 + |\theta_k|)`. One
    evaluation costs :math:`O(nq \cdot n p)`.

    ``stab`` reports the stability of the quadrature: the model is fitted again with
    :math:`2\, nq` nodes from :math:`\hat\theta`; ``dll`` is the change of the
    log-likelihood and ``dmax`` the largest change of an estimate (:math:`\beta` and
    :math:`\tau`) in units of its standard error. A note is added when ``dmax`` exceeds
    0.01: raise ``nq``. Large groups and large :math:`\sigma` need more nodes; Laplace
    is biased towards 0 for small groups.

    **Assumptions**

    The random intercepts are normal, independent between groups and independent of the
    covariates (a covariate correlated with the group effects biases its coefficient:
    add its group mean, or use group indicators); the outcomes are independent within a
    group given its intercept; the logit is linear in :math:`x`; the weights are
    frequencies of rows. Inference is asymptotic in the number of groups :math:`J`:
    with few groups :math:`\hat\sigma` is biased downwards and its interval, though
    formed on the log scale, is rough.

    **Edge cases**

    Missing values are refused. Rows of weight 0 are left out. Groups of one row and
    groups whose outcomes are all 0 or all 1 are used as they are (their effects are
    finite and shrunk towards 0), but one group must have two rows and there must be
    two groups. When the steps take :math:`\sigma` below 0.001 the maximum is taken to
    be at :math:`\sigma = 0`: the logistic regression is reported, with ``sigma`` 0 and
    no interval, ``lr`` 0 with ``p`` 1, group effects 0, and a note. A covariate that
    separates the outcome in the logistic regression is refused by name, as is a column
    of the design that is constant or a combination of the others. Groups are reported
    in the sorted order of their labels (text, and the labels of a factor, in the order
    of their bytes, as ``sort(method = "radix")``); the levels of a text covariate are in
    that order too, the first its reference.

    **Other software**

    ``lme4::glmer(y ~ x + (1 | grp), family = binomial, nAGQ = nq)`` maximises the same
    approximation (estimates, log-likelihood and conditional modes agree to its
    optimiser's tolerance). Stata's ``melogit, intpoints(nq)`` centres and scales the
    nodes at the posterior mean and variance instead of the mode and curvature (its
    default), so it agrees closely but not exactly, and reports :math:`\sigma^2`;
    ``estat icc`` is :math:`\rho`.

    Errors: ``y`` not 0 and 1, or all 0 or all 1; ``x`` not a data frame or numeric
    matrix of as many rows, or with a column that is constant or a combination of the
    others (named); ``grp`` with a missing label, fewer than two groups, or no group of
    two rows; weights negative or all 0; ``nq`` not a whole number from 1 to 100; a
    covariate that separates the outcome (named); ``at`` without a column for a
    covariate; ``level`` outside (0, 1).

    **References**

    Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the log-likelihood
    function in the nonlinear mixed-effects model. *Journal of Computational and
    Graphical Statistics*, 4(1), 12-35. `https://doi.org/10.1080/10618600.1995.10474663
    <https://doi.org/10.1080/10618600.1995.10474663>`__ (Adaptive Gauss-Hermite
    quadrature.)

    Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in generalized
    linear mixed models. *Journal of the American Statistical Association*, 88(421),
    9-25. `https://doi.org/10.1080/01621459.1993.10594284
    <https://doi.org/10.1080/01621459.1993.10594284>`__

    Golub, G. H. and Welsch, J. H. (1969). Calculation of Gauss quadrature rules.
    *Mathematics of Computation*, 23(106), 221-230.
    `https://doi.org/10.1090/S0025-5718-69-99647-1
    <https://doi.org/10.1090/S0025-5718-69-99647-1>`__

    Larsen, K. and Merlo, J. (2005). Appropriate assessment of neighborhood effects on
    individual health: integrating random and fixed effects in multilevel logistic
    regression. *American Journal of Epidemiology*, 161(1), 81-88.
    `https://doi.org/10.1093/aje/kwi017 <https://doi.org/10.1093/aje/kwi017>`__ (The
    median odds ratio.)

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood
    estimators and likelihood ratio tests under nonstandard conditions. *Journal of the
    American Statistical Association*, 82(398), 605-610.
    `https://doi.org/10.1080/01621459.1987.10478472
    <https://doi.org/10.1080/01621459.1987.10478472>`__ (The boundary test.)

    .. rdoc end

    References
    ----------
    Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
    log-likelihood function in the nonlinear mixed-effects model. Journal
    of Computational and Graphical Statistics, 4(1), 12-35. doi:10.1080/10618600.1995.10474663

    Larsen, K. and Merlo, J. (2005). Appropriate assessment of neighborhood
    effects on individual health. American Journal of Epidemiology, 161(1),
    81-88. doi:10.1093/aje/kwi017

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
    likelihood estimators and likelihood ratio tests under nonstandard
    conditions. Journal of the American Statistical Association, 82(398),
    605-610. doi:10.1080/01621459.1987.10478472

    Examples
    --------
    >>> y = [1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 1,
    ... 1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0]
    >>> x = [0.4, -0.5, 0.9, 0, -0.9, 0.5, -0.4, 1, 0.1, -0.8, 0.6, -0.3, 1.1, 0.2, -0.7, 0.7,
    ... -0.2, 1.2, 0.3, -0.6, 0.8, -0.1, -1, 0.4, -0.5, 0.9, 0, -0.9, 0.5, -0.4, 1, 0.1, -0.8,
    ... 0.6, -0.3, 1.1, 0.2, -0.7, 0.7, -0.2, 1.2, 0.3, -0.6, 0.8, -0.1, -1, 0.4, -0.5]
    >>> g = [i // 6 for i in range(48)]
    >>> r = mlvlgt(y=y, x={"x": x}, grp=g, nq=7)
    >>> round(r["coef"]["est"][1], 5), round(r["sigma"]["est"], 5)
    (0.92744, 0.99752)
    """
    return jcall("mlvlgt", y=y, x=x, grp=grp, w=w, nq=nq, at=at, level=level)


def qntreg(y: Any, x: Any, tau: Any = None, se: Any = None, nboot: Any = 200, clus: Any = None,
           w: Any = None, seed: Any = None, level: Any = 0.95) -> Any:
    r"""Quantile regression.

    Linear conditional quantiles (Koenker and Bassett 1978) at one or
    several ``tau``, solved exactly as a linear programme, with bootstrap,
    iid or sandwich standard errors, Wald tests of equal slopes across
    ``tau`` and the goodness of fit :math:`R^1`. It does not handle
    censored outcomes, gives no rank-inversion intervals and does not
    prevent quantile crossing.

    Parameters
    ----------
    y : sequence of numbers
    x : mapping of columns, or list of rows
        The covariates; an intercept is added.
    tau : float or sequence, optional
        Distinct quantiles in (0, 1); 0.25, 0.5, 0.75 by default.
    se : {"boot", "iid", "nid"}, optional
    nboot : int
        Bootstrap samples (``se="boot"``).
    clus : sequence, optional
        Clusters, for the cluster bootstrap.
    w : sequence, optional
        Case weights, from 0.
    seed : int
        Needed for ``se="boot"`` outside R: a whole number from 0.
    level : float

    Returns
    -------
    Record
        ``coef`` (``tau``, ``term``, ``est``, ``se``, ``z``, ``p``, ``lo``,
        ``hi``), ``fit`` (``tau``, ``obj``, ``obj0``, ``r1``, ``iter``,
        ``uniq``), ``eq`` (None for one ``tau``, else ``term``, ``stat``,
        ``df``, ``p``), ``ols``, ``vcov``, ``n``, ``se``, ``nboot``,
        ``seed``, ``ncl``, ``level``, ``notes``.

    Notes
    -----
    *Setting.* Rows :math:`i = 1, \dots, n`, design row :math:`x_i \in
    \mathbb{R}^p`, weight :math:`w_i \ge 0`. The estimand is
    :math:`\beta(\tau)` in :math:`Q_\tau(y \mid x) = x^\top\beta(\tau)`.

    *Estimator.*

    .. math:: \hat\beta(\tau) \in \arg\min_b \sum_i w_i \rho_\tau(y_i -
        x_i^\top b), \qquad \rho_\tau(e) = e\{\tau - 1(e < 0)\},

    the unweighted problem on the rows times their weights. A vertex
    :math:`b = X_h^{-1} y_h` with residuals :math:`r` is a minimum if and
    only if, with :math:`a_i = 1(r_i > 0)` off :math:`h` (either value where
    :math:`r_i = 0`),

    .. math:: a_h = X_h^{-\top}\{(1 - \tau) X^\top 1 - \sum_{i \notin h}
        a_i x_i\} \in [0, 1]^p ,

    and the fit returned satisfies this certificate. ``uniq`` is false
    when a component of :math:`a_h` is at 0 or 1: the minimiser may then
    not be unique, and the vertex reported depends on the order of the rows.

    *Algorithm.* A simplex method from the first :math:`p` independent
    rows: the row of :math:`h` whose :math:`a_l` is furthest outside
    :math:`[0, 1]` leaves, the fit moves along that edge past every
    residual that changes sign while the objective falls (the
    weighted-median step of Barrodale and Roberts 1973), and the row where
    it stops enters; lowest row first after a step of length 0.

    *Variance.* ``"boot"``: rows (or with ``clus`` whole clusters) drawn
    with replacement by ``cunif()`` from ``seed``, every ``tau`` refitted,
    the covariance of the replicates. ``"iid"``:
    :math:`\tau(1 - \tau)\hat s(\tau)^2 (X^\top X)^{-1}` with
    :math:`\hat s = \{\hat Q(\tau + h) - \hat Q(\tau - h)\}/(2h)` from the
    type-7 quantiles of the residuals that are not 0. ``"nid"``:
    :math:`\tau(1 - \tau) H^{-1} X^\top X H^{-1}`,
    :math:`H = \sum_i \hat f_i x_i x_i^\top`,
    :math:`\hat f_i = \max[0, 2h / (x_i^\top\{\hat\beta(\tau + h) -
    \hat\beta(\tau - h)\} - \sqrt\epsilon)]` (Hendricks and Koenker 1992).
    The bandwidth is Hall and Sheather's (1988),

    .. math:: h = n^{-1/3} z_{0.975}^{2/3} \left[\frac{1.5\,
        \phi(\Phi^{-1}(\tau))^2}{2\Phi^{-1}(\tau)^2 + 1}\right]^{1/3},

    halved until :math:`\tau \pm h` is inside (0, 1). Between two
    quantiles the covariance is :math:`\{\min(\tau_1, \tau_2) -
    \tau_1\tau_2\} H_1^{-1} X^\top X H_2^{-1}`. Intervals are
    :math:`\hat\beta \pm z\, se`.

    *Tests and fit.* ``eq``: :math:`W = (R\hat\beta)^\top (R\hat V
    R^\top)^{-1} (R\hat\beta)`, :math:`R` the differences between
    successive ``tau`` of one column, or in ``(all)`` of every column but
    the intercept, referred to :math:`\chi^2` on the rows of :math:`R`.
    :math:`R^1(\tau) = 1 - obj/obj0` (Koenker and Machado 1999), ``obj0``
    the minimum with an intercept only.

    *Assumptions.* A linear conditional quantile, independent rows (or
    clusters, with the cluster bootstrap), a positive density at the
    quantile; ``"iid"`` also that the covariates shift the location only.

    *Other software.* The coefficients are those of ``quantreg::rq`` when
    the minimum is unique; ``se="nid"`` reproduces its summary;
    ``se="iid"`` uses another sparsity estimate than 'quantreg'.


    .. rdoc begin

    From the R help page:

    It does not handle censored outcomes (a sentence capped at a maximum), gives no
    rank-inversion intervals, and does not prevent the fitted quantiles of different
    ``tau`` from crossing.

    ``plot()`` returns, invisibly, the rows drawn: ``tau``, ``est``, ``lo``, ``hi`` and
    ``ols``.

    **Setting and notation**

    Rows :math:`i = 1, \dots, n` with outcome :math:`y_i`, the row
    :math:`x_i \in \mathbb{R}^p` of the design :math:`X` (a 1, then the covariates; a
    factor contributes an indicator of each level but the first) and a fixed case
    weight :math:`w_i \ge 0` (1 without ``w``). For :math:`0 < \tau < 1` the estimand is the
    coefficient vector of the conditional quantile, assumed linear,

    .. math::

       Q_\tau(y \mid x) = \inf\{q : P(y \le q \mid x) \ge \tau\} = x^\top\beta(\tau).

    :math:`\beta_j(\tau)` is the change of the :math:`\tau`-quantile of :math:`y` per
    unit of covariate :math:`j`, the others fixed; under a pure location shift it is
    the same at every :math:`\tau`.

    **Estimator**

    .. math::

       \begin{aligned} & \hat\beta(\tau) \in \arg\min_{b} \sum_{i = 1}^{n} w_i\, \rho_\tau(y_i - x_i^\top b), \\ \rho_\tau(e) &= e\,\{\tau - 1(e < 0)\} \end{aligned}

    (``obj`` is the minimum). As :math:`w \rho_\tau(e) = \rho_\tau(w e)`, this is the
    unweighted problem on the rows :math:`\tilde y_i = w_i y_i`, :math:`\tilde x_i = w_i x_i`,
    written :math:`y`, :math:`X` below. It is a linear programme whose dual is
    :math:`\max_a y^\top a` subject to :math:`X^\top a = (1 - \tau) X^\top 1`,
    :math:`a \in [0, 1]^n`. A minimum is attained at a vertex :math:`b = X_h^{-1} y_h`, the
    fit through a set :math:`h` of :math:`p` rows, and a vertex with residuals
    :math:`r = y - Xb` is a minimum if and only if, with :math:`a_i = 1` where :math:`r_i > 0`
    and :math:`a_i = 0` where :math:`r_i < 0` (for a row off :math:`h` with :math:`r_i = 0`,
    some choice of 0 or 1),

    .. math::

       a_h = X_h^{-\top}\Big\{(1 - \tau) X^\top 1 - \sum_{i \notin h} a_i x_i\Big\} \in [0, 1]^p.

    The fit returned satisfies this certificate (to :math:`10^{-10}`), so it is an
    exact minimum and does not rest on a tolerance of convergence. On data in general
    position the minimum is unique and is the one any exact method gives. It may not be
    unique when a component of :math:`a_h` is at 0 or 1 (as for the median of an even
    number of rows): ``uniq`` is then ``FALSE``, ``obj`` is still the minimum, the
    vertex reported is the one the algorithm below reaches, and another order of the
    rows may give another minimiser.

    **Algorithm**

    A simplex method on the vertices, started from the first :math:`p` linearly
    independent rows in the order of the pivoted QR decomposition of :math:`X^\top`
    (for the second and later ``tau``, from the vertex of the ``tau`` before). At a
    vertex that fails the certificate, the row :math:`l` of :math:`h` whose :math:`a_l`
    lies furthest outside :math:`[0, 1]` leaves; :math:`b` moves along the edge on which
    the other rows of :math:`h` still fit, in the direction that lowers the objective
    (its slope there is :math:`1 - a_l` when :math:`a_l > 1` and :math:`a_l` when
    :math:`a_l < 0`), past every row whose residual changes sign while the slope, which
    rises by :math:`|x_i^\top d|` at each such row (:math:`d` the direction), is still
    negative; the row where it turns non-negative enters :math:`h`. This is the
    weighted-median line search of Barrodale and Roberts (1973), here in the form of a
    dual simplex step with bound flipping. A residual within
    :math:`10^{-10} \max(1, \max_i |y_i|)` of 0 is taken as 0; after a step of length 0
    (possible only with ties) the lowest-numbered row outside :math:`[0, 1]` leaves and
    ties between entering rows go to the lowest row, against cycling. A step costs
    :math:`O(np + n \log n + p^3)`; the number of steps (``iter``) grows slowly with
    :math:`n`, so tens of thousands of rows are practical. Should the steps not end
    within :math:`50n + 1000` (not seen), an error is raised: no uncertified fit is
    returned.

    **Variance and intervals**

    ``se`` chooses the covariance :math:`\hat V` of the stacked coefficients
    :math:`(\hat\beta(\tau_1), \dots, \hat\beta(\tau_m))` (``vcov``); ``z``
    :math:`= \hat\beta / se`, ``p`` :math:`= 2\Phi(-|z|)` and the interval
    :math:`\hat\beta \pm z_{(1 + c)/2}\, se` at ``level`` :math:`c` are asymptotic normal.

    ``"boot"``: the pairs bootstrap. For :math:`r = 1, \dots, B` (``nboot``), :math:`n`
    rows :math:`(y_i, x_i, w_i)` are drawn with replacement, row
    :math:`\lfloor n u \rfloor + 1` for the uniforms :math:`u` of ``cunif()`` from ``seed``
    in order, and every ``tau`` is refitted; :math:`\hat V` is the sample covariance
    (divisor :math:`B - 1`) of the :math:`B` stacked replicates. With ``clus``, the
    :math:`G` clusters are drawn instead, :math:`G` of them with replacement, each with
    all its rows (the cluster bootstrap), which keeps the dependence within a judge or
    a court. A sample whose design is not of full rank (a rare level absent) is left
    out and counted in ``notes``.

    ``"iid"``: errors :math:`y_i - x_i^\top\beta(\tau)` with one distribution whatever
    :math:`x` (Koenker and Bassett 1978),

    .. math::

       \begin{aligned} \hat V(\tau) &= \tau(1 - \tau)\, \hat s(\tau)^2\, (X^\top X)^{-1}, \\ \hat s(\tau) &= \frac{\hat Q(\tau + h) - \hat Q(\tau - h)}{2h}, \end{aligned}

    :math:`\hat s` the difference-quotient estimate (Siddiqui 1960) of the sparsity
    :math:`s(\tau) = 1 / f(F^{-1}(\tau))`, with :math:`\hat Q` the sample quantile (type 7
    of ``stats::quantile()``) of the residuals :math:`|r_i| \ge \sqrt{\epsilon}`
    (:math:`\epsilon` the machine precision: the :math:`p` or more residuals that are 0
    at the fit are set aside).

    ``"nid"``: errors whose density at the quantile varies with :math:`x`, the sandwich
    (Hendricks and Koenker 1992; Koenker 2005)

    .. math::

       \begin{aligned} \hat V(\tau) &= \tau(1 - \tau)\, H^{-1} X^\top X H^{-1}, \\ H &= \sum_i \hat f_i\, x_i x_i^\top, \\ \hat f_i &= \max\Big[0, \frac{2h}{x_i^\top\{\hat\beta(\tau + h) - \hat\beta(\tau - h)\} - \sqrt{\epsilon}}\Big], \end{aligned}

    from two further fits at :math:`\tau \pm h`.

    In both, :math:`h` is the bandwidth of Hall and Sheather (1988) at
    :math:`\alpha = 0.05`,

    .. math::

       h = n^{-1/3}\, z_{0.975}^{2/3} \left[\frac{1.5\, \phi(\Phi^{-1}(\tau))^2}{2\, \Phi^{-1}(\tau)^2 + 1}\right]^{1/3},

    halved until :math:`0 < \tau - h` and :math:`\tau + h < 1`; with weights the formulas are
    applied to the rows multiplied by their weights (:math:`y`, :math:`X`, :math:`r` as
    redefined above). The covariance between two quantiles is

    .. math::

       \widehat{Cov}\{\hat\beta(\tau_1), \hat\beta(\tau_2)\} = \{\min(\tau_1, \tau_2) - \tau_1\tau_2\}\, H_1^{-1} X^\top X H_2^{-1},

    with :math:`H^{-1} = \hat s(\tau) (X^\top X)^{-1}` for ``"iid"`` (Koenker and Bassett
    1978 for iid errors; Koenker 2005 for the general form). When :math:`\hat s` or
    :math:`H` cannot be formed (an exact fit; :math:`H` not positive definite) the
    standard errors at that ``tau`` are ``NA``, with a note.

    **Tests and fit statistics**

    With several ``tau``, ``eq`` tests for each column :math:`j \ge 2` of the design
    :math:`H_0: \beta_j(\tau_1) = \dots = \beta_j(\tau_m)` (the covariate shifts the
    location only), and in the row ``(all)`` the same for every :math:`j \ge 2` jointly,
    by the Wald statistic

    .. math::

       W = (R\hat\beta)^\top (R \hat V R^\top)^{-1} (R\hat\beta),

    :math:`R` taking the differences between successive ``tau``, referred to
    :math:`\chi^2` on the rows of :math:`R` (:math:`m - 1`, or :math:`(m - 1)(p - 1)`;
    asymptotic). ``fit`` has, for each ``tau``, ``obj``, the minimum ``obj0`` with an
    intercept only, and the goodness of fit of Koenker and Machado (1999),

    .. math::

       R^1(\tau) = 1 - \frac{\min_b \sum_i w_i \rho_\tau(y_i - x_i^\top b)}{\min_q \sum_i w_i \rho_\tau(y_i - q)}:

    the share of the weighted check loss at ``tau`` that the covariates remove, a local
    measure not comparable with least squares' :math:`R^2` (``NA`` when ``obj0`` is 0).
    ``ols`` holds the (weighted) least-squares coefficients, which ``plot()`` draws as
    a dashed line beside the coefficient of one term against ``tau`` with its
    intervals.

    **Assumptions**

    The conditional quantile is linear in :math:`x` at each ``tau``; the rows are
    independent (``"iid"``, ``"nid"``, the pairs bootstrap) or independent between
    clusters (the cluster bootstrap); the outcome has a positive density at the
    quantile (a heavily tied outcome, such as sentences in whole years, strains the
    ``"iid"`` and ``"nid"`` formulas: prefer the bootstrap). ``"iid"`` further assumes
    that the covariates shift the location only, and is not valid otherwise. The
    weights are frequencies of rows. No distribution is assumed for the errors. If the
    quantile is not linear, the fit is the best linear approximation in a weighted
    mean-square sense (Angrist, Chernozhukov and Fernandez-Val 2006) and the bootstrap
    remains valid for it.

    **Edge cases**

    Missing values are refused. Rows of weight 0 are left out. ``tau`` is reported in
    increasing order. The levels of a text covariate are in the order of their bytes
    (``sort(method = "radix")``), the first its reference. A column of the design that is
    constant or a combination of the others is refused by name; there must be more rows
    than columns. Ties and repeated rows are handled exactly (the objective is the
    minimum), with ``uniq`` ``FALSE`` and a note where the minimiser may not be unique.
    An outcome fitted exactly has ``obj`` 0, :math:`R^1 = 1` and no ``"iid"`` or
    ``"nid"`` standard errors.

    **Other software**

    The coefficients are those of ``quantreg::rq(method = "br")`` whenever the minimum is
    unique, and ``se = "nid"`` reproduces ``summary(rq(...), se = "nid")``, weights
    included. ``se = "iid"`` uses the sparsity estimate above, not the one 'quantreg'
    uses (the slope of a median regression through the ordered residuals nearest 0), so
    its standard errors are close to but not equal to ``summary(..., se = "iid")``.
    ``se = "boot"`` is the scheme of ``bsmethod = "xy"`` with another generator. ``eq`` is
    the Wald statistic of ``anova(rq1, rq2, ..., se = "nid")`` (its ``Tn`` times the
    numerator degrees of freedom), which 'quantreg' refers to an F distribution and
    this function to chi-square.

    Errors: ``y`` not finite numbers; ``x`` not a data frame or numeric matrix of as
    many rows, or with a column that is constant or a combination of the others
    (named); no more rows than columns; ``tau`` not distinct numbers strictly between 0
    and 1; ``se`` not one of the three; ``nboot`` not a whole number from 2 to 100000;
    ``clus`` with ``se`` other than ``"boot"``, with a missing label or fewer than two
    clusters; weights negative or all 0; ``seed`` not a whole number from 0 below
    :math:`2^{53}`; ``level`` outside (0, 1); fewer than two bootstrap samples of full
    rank.

    **References**

    Koenker, R. and Bassett, G. (1978). Regression quantiles. *Econometrica*, 46(1),
    33-50. `https://doi.org/10.2307/1913643 <https://doi.org/10.2307/1913643>`__ (The
    estimator; the iid covariance, within and between quantiles.)

    Koenker, R. (2005). *Quantile Regression*. Cambridge University Press.
    `https://doi.org/10.1017/CBO9780511754098
    <https://doi.org/10.1017/CBO9780511754098>`__ (The linear programme and its dual;
    the sandwich covariance.)

    Barrodale, I. and Roberts, F. D. K. (1973). An improved algorithm for discrete
    :math:`l_1` linear approximation. *SIAM Journal on Numerical Analysis*, 10(5),
    839-848. `https://doi.org/10.1137/0710069 <https://doi.org/10.1137/0710069>`__

    Hall, P. and Sheather, S. J. (1988). On the distribution of a studentized quantile.
    *Journal of the Royal Statistical Society Series B*, 50(3), 381-391. (The
    bandwidth.) `https://doi.org/10.1111/j.2517-6161.1988.tb01735.x
    <https://doi.org/10.1111/j.2517-6161.1988.tb01735.x>`__

    Hendricks, W. and Koenker, R. (1992). Hierarchical spline models for conditional
    quantiles and the demand for electricity. *Journal of the American Statistical
    Association*, 87(417), 58-68. (The densities of ``"nid"``.)
    `https://doi.org/10.1080/01621459.1992.10475175
    <https://doi.org/10.1080/01621459.1992.10475175>`__

    Siddiqui, M. M. (1960). Distribution of quantiles in samples from a bivariate
    population. *Journal of Research of the National Bureau of Standards*, 64B(3),
    145-150. (The sparsity estimate.) `https://doi.org/10.6028/jres.064b.017
    <https://doi.org/10.6028/jres.064b.017>`__

    Koenker, R. and Machado, J. A. F. (1999). Goodness of fit and related inference
    processes for quantile regression. *Journal of the American Statistical
    Association*, 94(448), 1296-1310. `https://doi.org/10.1080/01621459.1999.10473882
    <https://doi.org/10.1080/01621459.1999.10473882>`__

    Angrist, J., Chernozhukov, V. and Fernandez-Val, I. (2006). Quantile regression
    under misspecification, with an application to the U.S. wage structure.
    *Econometrica*, 74(2), 539-563. `https://doi.org/10.1111/j.1468-0262.2006.00671.x
    <https://doi.org/10.1111/j.1468-0262.2006.00671.x>`__

    Britt, C. L. (2009). Modeling the distribution of sentence length decisions under a
    guidelines system: an application of quantile regression models. *Journal of
    Quantitative Criminology*, 25(4), 341-370.
    `https://doi.org/10.1007/s10940-009-9066-x
    <https://doi.org/10.1007/s10940-009-9066-x>`__

    .. rdoc end

    References
    ----------
    Koenker, R. and Bassett, G. (1978). Regression quantiles. Econometrica,
    46(1), 33-50. doi:10.2307/1913643

    Koenker, R. (2005). Quantile Regression. Cambridge University Press.

    Barrodale, I. and Roberts, F. D. K. (1973). An improved algorithm for
    discrete l1 linear approximation. SIAM Journal on Numerical Analysis,
    10(5), 839-848. doi:10.1137/0710069

    Examples
    --------
    >>> y = [12, 24, 18, 36, 60, 30, 48, 120, 6, 72, 24, 96]
    >>> x = {"x": [1, 2, 1, 3, 4, 2, 3, 5, 1, 4, 2, 5], "g": [0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1]}
    >>> r = qntreg(y=y, x=x, tau=[0.25, 0.75], se="iid")
    >>> [round(v, 6) for v in r["coef"]["est"][:2]], [round(v, 6) for v in r["fit"]["obj"]]
    ([-12.0, 18.0], [30.0, 35.0])
    """
    return jcall("qntreg", y=y, x=x, tau=tau, se=se, nboot=nboot, clus=clus, w=w, seed=seed,
                 level=level)
