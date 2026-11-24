# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Fairness and causal audits of decisions: Gelbach decomposition, natural
and controlled direct and indirect effects, counterfactual fairness, the
search for a less discriminatory alternative, the predictive-policing
feedback loop, recourse, Roemer's equality of opportunity, Feldman's
repair and the Ladder leaderboard, through clab_jrun() (cli/jfml.inc):
the functions of R of the same names, as in ``_j``.

Outside R: labels are sorted numerically when all are numbers and byte by
byte otherwise; a list of label vectors (intersections) is not taken;
``nboot`` above 0 is refused (the bootstraps draw from R's generator);
``fbloop`` draws from the package's own xorshift64* stream and needs
``seed``; ``cfair`` takes the score as coefficients only."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def gelbd(y: Any, grp: Any, x: Any, keep: Any = None, blocks: Any = None, base: Any = None,
          w: Any = None, clus: Any = None, level: Any = 0.95, nboot: Any = 0, seed: Any = None,
          narm: Any = False) -> Any:
    r"""Gelbach decomposition of a group coefficient.

    The arguments and the result are those of R's ``gelbd()``: see its help
    page.

    Notes
    -----
    Setting. Cases :math:`i = 1, \dots, n`, outcome :math:`y_i`, weights
    :math:`w_i`; :math:`D` the indicators of the non-base groups,
    :math:`X_1` the constant and ``keep``, :math:`X_2` the columns of ``x``
    (text columns as indicators), each in one block :math:`k`.

    Estimator. Weighted least squares of :math:`y` on :math:`[D, X_1]`
    (:math:`\hat\beta^b`) and on :math:`[D, X_1, X_2]` (:math:`\hat\beta^f`,
    :math:`\hat\gamma`), and of each column :math:`X_{2j}` on :math:`[D, X_1]`
    (:math:`\hat\Gamma_{\cdot j}`). Exactly,
    :math:`\hat\beta^b - \hat\beta^f = \sum_k \hat\delta_k`,
    :math:`\hat\delta_k = \sum_{j \in k} \hat\Gamma_{\cdot j}\hat\gamma_j`.

    Variance. Delta method on the stacked influence rows
    :math:`\psi_i = (X'WX)^{-1} x_i w_i e_i` of the full fit and
    :math:`[(Z'WZ)^{-1} z_i w_i]_D u_{ij}` of the auxiliary fits:
    :math:`\psi^{\delta_k}_i = \sum_{j \in k}(\psi^{\Gamma_j}_i\hat\gamma_j +
    \hat\Gamma_{\cdot j}\psi^{\gamma_j}_i)`, variance :math:`c\sum_i\psi_i^2`
    with :math:`c = n/(n-q)` (HC1) or, summed within clusters,
    :math:`G/(G-1)\,(n-1)/(n-q)`. Normal intervals and two-sided p-values.

    Assumptions. The identity is algebra; a part is the contribution of a
    block to the omitted-variable bias, not a causal effect. Linear outcome
    model only (the identity fails for logit). Collinear columns are refused
    by name.

    References. Gelbach, J. B. (2016), Journal of Labor Economics 34(2),
    509-543. Barocas, Hardt and Narayanan (2023), Fairness and Machine
    Learning, MIT Press.

    Examples
    --------
    >>> r = gelbd(y=[1, 0, 1, 1, 0, 1, 1, 1, 0, 1], grp=[0, 0, 0, 0, 0, 1, 1, 1, 1, 1],
    ... x={"x1": [0, 0, 1, 1, 0, 1, 2, 2, 1, 2], "x2": [1, 0, 0, 1, 0, 0, 1, 1, 0, 1]})
    >>> list(r)
    ['gap', 'parts', 'aux', 'coef', 'n', 'ndrop', 'base', 'vce', 'nboot', 'nfail']
    """
    return jcall("gelbd", y=y, grp=grp, x=x, keep=keep, blocks=blocks, base=base, w=w,
                 clus=clus, level=level, nboot=nboot, seed=seed, narm=narm)


def medpth(y: Any, a: Any, m: Any, x: Any = None, n: Any = None, ref: Any = None,
           mval: Any = None, est: Any = "plug", w: Any = None, level: Any = 0.95, nboot: Any = 0,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Controlled and natural direct and indirect effects of a group.

    The arguments and the result are those of R's ``medpth()``: see its help
    page.

    Notes
    -----
    Setting. :math:`\Psi(a, a^*) = E[Y(a, M(a^*))]`; for a group :math:`a_1`
    against the reference :math:`a_0`: ``te`` :math:`=\Psi(a_1,a_1)-\Psi(a_0,a_0)`,
    ``nde0`` :math:`=\Psi(a_1,a_0)-\Psi(a_0,a_0)`, ``nie1``
    :math:`=\Psi(a_1,a_1)-\Psi(a_1,a_0)`, ``nde1``
    :math:`=\Psi(a_1,a_1)-\Psi(a_0,a_1)`, ``nie0``
    :math:`=\Psi(a_0,a_1)-\Psi(a_0,a_0)`, ``int`` = ``nde1`` - ``nde0``,
    ``cde`` :math:`(m) = E[Y(a_1,m)-Y(a_0,m)]`. ``nde0`` and ``nie0`` are the
    natural direct and indirect effects of Barocas, Hardt and Narayanan
    (2023, ch. 5): 0.0759 and -0.1337 on their Berkeley table.

    Estimator. ``"plug"``: the mediation formula
    :math:`\hat\Psi(a,a^*)=\sum_c\hat P(c)\sum_m\hat\mu(a,m,c)\hat p(m\mid a^*,c)`
    on weighted cells (``n``: ``y`` counts of 1s among ``n``). ``"reg"``:
    :math:`E[Y\mid a,m,c]=\theta_0+\theta_1'd+\theta_2m+\theta_3'dm+\theta_4'c`,
    :math:`E[M\mid a,c]=\beta_0+\beta_1'd+\beta_2'c`;
    ``nde0`` :math:`=\theta_{1g}+\theta_{3g}b`, ``nie1``
    :math:`=\beta_{1g}(\theta_2+\theta_{3g})`, ``nie0`` :math:`=\beta_{1g}\theta_2`,
    :math:`b=\beta_0+\beta_2'\bar c` (VanderWeele 2015).

    Variance. Delta method: the efficient influence function of the
    mediation functional (Tchetgen Tchetgen and Shpitser 2012) with
    :math:`\widehat{\mathrm{Var}} = \sum_i w_i\hat\phi_i^2/N^2`, or the stacked
    HC0 influence rows of the two fits and of :math:`\bar c`. Normal
    intervals, two-sided p-values.

    Assumptions. No unmeasured confounding of group-outcome, mediator-outcome
    and group-mediator given ``x``; no mediator-outcome confounder affected by
    the group (natural effects); positivity. Empty cells give NA with a
    warning. ``clrsmp`` gives Kitagawa's split, which is neither natural
    split.

    Examples
    --------
    >>> r = medpth(y=[1, 0, 1, 1, 0, 1, 1, 0], a=[0, 0, 0, 0, 1, 1, 1, 1],
    ... m=["u", "v", "u", "v", "u", "v", "u", "v"])
    >>> list(r)[:2]
    ['eff', 'assum']
    """
    return jcall("medpth", y=y, a=a, m=m, x=x, n=n, ref=ref, mval=mval, est=est, w=w,
                 level=level, nboot=nboot, seed=seed, narm=narm)


def cfair(data: Any, dag: Any, a: Any, f: Any, to: Any = None, paths: Any = None,
          link: Any = "identity", tol: Any = 0.01, nboot: Any = 0, seed: Any = None,
          level: Any = 0.95, narm: Any = False) -> Any:
    r"""Counterfactual fairness of a score under a linear causal model.

    The arguments and the result are those of R's ``cfair()``: see its help
    page; ``f`` is a dict of coefficients (``"(const)"`` the constant).

    Notes
    -----
    Model. :math:`V_j = \alpha_j + \sum_{k\in\mathrm{pa}(j)}\beta_{jk}\mathrm{pa}_k + U_j`,
    acyclic, the group :math:`A` a root entering through indicators,
    additive noise, coefficients by least squares.

    Estimand. Abduction, action, prediction:
    :math:`V_{ij}(a') = V_{ij} + \sum_k\hat\beta_{jk}(\mathrm{pa}_{ik}(a')-\mathrm{pa}_{ik})`
    in topological order; :math:`\Delta_i = f(V_i,a_i) - f(V_i(a'),a')` with
    :math:`f = c_0 + \sum c_v v` or its logistic transform. With ``paths``,
    variables outside it keep their factual values (path-specific
    counterfactual, Chiappa 2019). Summaries: mean, mean absolute, largest
    absolute difference and the share above ``tol``.

    Assumptions. Graph, linearity and additive noise are assumed, not
    tested; two-valued modelled variables are refused.

    References. Kusner, Loftus, Russell and Silva (2017), NeurIPS 30,
    4069-4079. Chiappa (2019), AAAI 33, 7801-7808.

    Examples
    --------
    >>> r = cfair(data={"g": [0, 0, 0, 1, 1, 1], "x": [0.5, 1, 1.5, 2.5, 3, 3.5]},
    ... dag={"x": ["g"]}, a="g", f={"(const)": -2, "x": 1}, link="logit")
    >>> list(r)
    ['rows', 'sum', 'coef', 'cfdata', 'order', 'ndrop']
    """
    return jcall("cfair", data=data, dag=dag, a=a, f=f, to=to, paths=paths, link=link,
                 tol=tol, nboot=nboot, seed=seed, level=level, narm=narm)


def ldasrc(pred: Any, y: Any, grp: Any, eps: Any = 0.01, loss: Any = "brier",
           disp: Any = "dfpr", cut: Any = 0.5, base: Any = None, cost: Any = None,
           nboot: Any = 0, seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Search for a less discriminatory alternative among candidate models.

    The arguments and the result are those of R's ``ldasrc()``: see its help
    page.

    Notes
    -----
    Losses: Brier :math:`n^{-1}\sum(p_{ij}-y_i)^2`, error rate, or cost
    :math:`n^{-1}\sum(c_{fp}\delta_{ij}(1-y_i)+c_{fn}(1-\delta_{ij})y_i)`,
    :math:`\delta_{ij}=1\{p_{ij}\ge t\}`. Disparity: the gap (or ratio, for
    ``"di"``) of the share flagged, true or false positive rate against the
    base group; the largest in size over groups. Near-optimal set
    :math:`S_\varepsilon=\{j: L_j\le\min_k L_k+\varepsilon\}`; the alternative
    minimises the disparity's size within it (ties: smaller loss, then
    first). Predictions are taken as given (out of sample); nothing is
    refitted.

    Reference. Black, Raghavan and Barocas (2022), FAccT '22, 850-863.

    Examples
    --------
    >>> r = ldasrc(pred={"m1": [1, 1, 1, 0, 1, 1, 1, 0], "m2": [1, 1, 0, 0, 1, 1, 0, 0]},
    ... y=[1, 1, 0, 0, 1, 0, 1, 0], grp=["a"] * 4 + ["b"] * 4, eps=0, loss="err")
    >>> r["alt"]
    'm1'
    """
    return jcall("ldasrc", pred=pred, y=y, grp=grp, eps=eps, loss=loss, disp=disp, cut=cut,
                 base=base, cost=cost, nboot=nboot, seed=seed, level=level, narm=narm)


def fbloop(lambda_: Any, days: Any = 365, prior: Any = 1, fix: Any = False, nrep: Any = 100,
           seed: Any = None, level: Any = 0.9) -> Any:
    r"""Runaway feedback in predictive policing: the urn model.

    The arguments and the result are those of R's ``fbloop()`` (``lambda_``
    is R's ``lambda``); ``seed`` is needed, and the draws are the package's
    own, not R's.

    Notes
    -----
    Each day one patrol goes to region :math:`r` with probability
    :math:`p_r = n_r/\sum_k n_k`, discovers an incident with probability
    :math:`\lambda_r`, and a discovery adds 1 (urn) or :math:`1/p_r`
    (``fix``) to :math:`n_r`. With the fix the shares tend to
    :math:`\lambda_r/\sum_k\lambda_k`; without it they run away to the
    highest rate (Ensign et al. 2018, PMLR 81, 160-171). Bands are
    percentiles over runs.

    Examples
    --------
    >>> r = fbloop([0.1, 0.1], days=10, nrep=5, seed=1)
    >>> list(r)
    ['share', 'tab', 'final', 'fix', 'days', 'nrep']
    """
    return jcall("fbloop", lambda_=lambda_, days=days, prior=prior, fix=fix, nrep=nrep,
                 seed=seed, level=level)


def rcours(x: Any, w: Any, b: Any = 0, t: Any = 0, act: Any = None, lo: Any = None,
           hi: Any = None, step: Any = None, cost: Any = None, grp: Any = None,
           maxcomb: Any = 1e6) -> Any:
    r"""Recourse for a linear or points score.

    The arguments and the result are those of R's ``rcours()``: see its help
    page.

    Notes
    -----
    For a person flagged (:math:`b + w'x > t`):
    :math:`\min\sum_{j\in A}c_j|\Delta_j|` subject to :math:`b+w'(x+\Delta)\le t`,
    bounds, whole multiples of ``step`` and :math:`\Delta_j=0` off ``act``.
    Solved exactly: a fractional knapsack in the order of :math:`c_j/|w_j|`
    for continuous features, every count of steps enumerated for stepped
    ones (Ustun, Spangher and Liu 2019, FAT* 10-19). Features are treated
    as independent.

    Examples
    --------
    >>> r = rcours(x={"prior": 4, "prog": 0}, w={"prior": 0.3, "prog": -0.8}, b=-1, act="prog")
    >>> list(r)
    ['tab', 'delta', 'sum']
    """
    return jcall("rcours", x=x, w=w, b=b, t=t, act=act, lo=lo, hi=hi, step=step, cost=cost,
                 grp=grp, maxcomb=maxcomb)


def roemer(y: Any, type: Any, effort: Any = None, probs: Any = None, w: Any = None,
           nboot: Any = 0, seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Roemer's equality of opportunity.

    The arguments and the result are those of R's ``roemer()``: see its help
    page (``probs`` None is R's ``seq(0.1, 0.9, 0.1)``).

    Notes
    -----
    :math:`q_\tau(\pi)` the weighted type-1 :math:`\pi`-quantile of the
    outcome within type :math:`\tau` (or, with ``effort``, the mean outcome
    at the type's :math:`\pi`-quantile of effort); ``range``
    :math:`=\max_\tau q_\tau(\pi)-\min_\tau q_\tau(\pi)`, ``iop`` its mean
    over ``probs``, ``value`` the mean of :math:`\min_\tau q_\tau(\pi)`
    (Roemer 1998, Equality of Opportunity, Harvard University Press).

    Examples
    --------
    >>> r = roemer(y=[10, 12, 15, 20, 5, 8, 9, 14], type=["t1"] * 4 + ["t2"] * 4,
    ... probs=[0.25, 0.5, 0.75, 1])
    >>> list(r)
    ['q', 'sum', 'n', 'ndrop']
    """
    return jcall("roemer", y=y, type=type, effort=effort, probs=probs, w=w, nboot=nboot,
                 seed=seed, level=level, narm=narm)


def fdrep(x: Any, grp: Any, lambda_: Any = 1, narm: Any = False) -> Any:
    r"""Repair of features so that groups share one distribution.

    The arguments and the result are those of R's ``fdrep()`` (``lambda_``
    is R's ``lambda``).

    Notes
    -----
    :math:`u_i=\mathrm{rank}_g(x_i)/n_g` (average ranks),
    :math:`\tilde x_i=\mathrm{median}_g Q_g(u_i)` with :math:`Q_g` the type-1
    quantile function, :math:`x_i^{(\lambda)}=(1-\lambda)x_i+\lambda\tilde x_i`
    (Feldman et al. 2015, KDD, 259-268). Features are repaired one at a
    time.

    Examples
    --------
    >>> list(fdrep([1, 2, 3, 4, 3, 4, 5, 6], ["a"] * 4 + ["b"] * 4))
    ['x', 'cols', 'lambda']
    """
    return jcall("fdrep", x=x, grp=grp, lambda_=lambda_, narm=narm)


def ladrbd(loss: Any, eta: Any = 0.01) -> Any:
    r"""The Ladder leaderboard.

    The arguments and the result are those of R's ``ladrbd()``.

    Notes
    -----
    :math:`R_0=\infty`; :math:`R_t=\eta\,\mathrm{round}(L_t/\eta)` when
    :math:`L_t<R_{t-1}-\eta`, else :math:`R_{t-1}` (Blum and Hardt 2015,
    ICML, PMLR 37, 1006-1014).

    Examples
    --------
    >>> ladrbd([0.30, 0.29, 0.295, 0.25, 0.249, 0.20])["best"]
    0.2
    """
    return jcall("ladrbd", loss=loss, eta=eta)
