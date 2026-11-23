# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    References
    ----------
    Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
    log-likelihood function in the nonlinear mixed-effects model. Journal
    of Computational and Graphical Statistics, 4(1), 12-35.

    Larsen, K. and Merlo, J. (2005). Appropriate assessment of neighborhood
    effects on individual health. American Journal of Epidemiology, 161(1),
    81-88.

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
    likelihood estimators and likelihood ratio tests under nonstandard
    conditions. Journal of the American Statistical Association, 82(398),
    605-610.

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

    References
    ----------
    Koenker, R. and Bassett, G. (1978). Regression quantiles. Econometrica,
    46(1), 33-50.

    Koenker, R. (2005). Quantile Regression. Cambridge University Press.

    Barrodale, I. and Roberts, F. D. K. (1973). An improved algorithm for
    discrete l1 linear approximation. SIAM Journal on Numerical Analysis,
    10(5), 839-848.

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
