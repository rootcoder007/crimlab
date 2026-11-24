# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    References
    ----------
    Cox, D. R. (1972). Regression models and life-tables. Journal of the Royal
    Statistical Society, Series B, 34(2), 187-220.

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
    probability. Monthly Weather Review, 78(1), 1-3.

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
