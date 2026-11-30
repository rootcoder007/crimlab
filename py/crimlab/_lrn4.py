# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""The learners and smoothers added from Berk (2016) beside the first set:
each reaches its kernel through clab_jrun() (cli/jrun.cpp) and the common
kernel table of src/svk.h, as R reaches it through ``C_clab_r_svk``.

Each takes the arguments of the R function of its name with the same
defaults (None: left out); numbers only (R codes factors and strata
before the call); the result is the kernel's, before R adds its classes
and labels."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def tvtspl(n: Any, frac: Any = (0.5, 0.25, 0.25), strata: Any = None, seed: Any = 1) -> Any:
    r"""Training, evaluation and test sets (Berk 2016, sec. 1.6.2).

    Returns ``set`` (1 training, 2 evaluation, 3 test, one per row) and
    ``count``.

    Notes
    -----
    In each stratum :math:`h` of :math:`m_h` rows (strata: numeric codes,
    taken in increasing order) the rows are permuted as R's
    ``sample.int(m_h)`` after ``set.seed(seed)``; with
    :math:`r(v) = \lfloor v + 1/2 \rfloor`, :math:`c_1 = r(f_1 m_h)` and
    :math:`c_2 = r((f_1 + f_2) m_h)` (shares scaled to sum 1), the first
    :math:`c_1` go to training, the next :math:`c_2 - c_1` to evaluation,
    the rest to test.

    References
    ----------
    Berk, R. A. (2016). Statistical Learning from a Regression Perspective,
    2nd ed. Springer, sec. 1.6.2. doi:10.1007/978-3-319-44048-4
    """
    return jcall("tvtspl", n=n, frac=None if frac is None else list(frac), strata=strata, seed=seed)


def knnsm(x: Any, y: Any, k: Any = None, span: Any = 0.25, newx: Any = None) -> Any:
    r"""Nearest-neighbour smoother (Berk 2016, sec. 2.5.1).

    Returns ``fit``, ``nn``, ``pred``, ``k``, ``df``, ``rss`` and ``gcv``.

    Notes
    -----
    With :math:`d_i(z) = \lVert x_i - z \rVert` and :math:`d_{(k)}(z)` the
    :math:`k`-th smallest, :math:`N_k(z) = \{i : d_i(z) \le d_{(k)}(z)\}`
    (ties kept) and :math:`\hat f(z) = |N_k(z)|^{-1} \sum_{i \in N_k(z)} y_i`;
    :math:`k = \max(1, \lfloor span\, n + 1/2 \rfloor)` without ``k``.
    :math:`df = \operatorname{tr} S = \sum_i 1/|N_k(x_i)|`,
    :math:`GCV = n\,RSS/(n - df)^2`.

    References
    ----------
    Berk (2016), sec. 2.5.1; Craven and Wahba (1978), Numer. Math. 31(4),
    377-403, doi:10.1007/BF01404567.
    """
    return jcall("knnsm", x=x, y=y, k=k, span=span, newx=newx)


def splss(x: Any, y: Any, w: Any = None, lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""The exact cubic smoothing spline, the kernel of R's ``splfit(type = "ss")``.

    Returns ``fit`` and ``lev`` (each row's fitted value and leverage),
    ``pred`` (at ``newx``), ``knots``, ``f`` and ``f2`` (values and second
    derivatives at the knots), ``lambda``, ``df``, ``rss``, ``gcv`` and
    ``grid`` (the GCV grid when neither ``lambda_`` nor ``df`` is given).

    Notes
    -----
    Minimises :math:`\sum_i w_i (y_i - f(x_i))^2 + \lambda \int f''^2`:
    :math:`(R + \lambda Q^\top W^{-1} Q)\gamma = Q^\top \bar y`,
    :math:`f = \bar y - \lambda W^{-1} Q \gamma` (Reinsch 1967; Green and
    Silverman 1994), :math:`df = \operatorname{tr} H` by Hutchinson and
    de Hoog (1985), :math:`GCV = n\,RSS/(n - df)^2` on
    :math:`\lambda = \bar w \bar h^3 10^t`, :math:`t = -6, -5.75, \dots, 6`,
    refined by golden section.

    References
    ----------
    Berk (2016), sec. 2.4, doi:10.1007/978-3-319-44048-4.
    """
    return jcall("splss", x=x, y=y, w=w, lambda_=lambda_, df=df, newx=newx)


def rspfit(x: Any, y: Any, deg: Any = 1, k: Any = 3, knots: Any = None, newx: Any = None,
           level: Any = 0.95) -> Any:
    r"""Regression splines of several predictors (Berk 2016, secs. 2.2.1-2.2.2).

    Returns ``coef``, ``se``, ``fit``, ``sefit``, ``pred``, ``sepred``,
    ``sigma``, ``df``, ``rss``, ``knots``, ``shift`` and ``scale`` (R adds
    the intervals).

    Notes
    -----
    :math:`E[y_i] = \beta_0 + \sum_j (\sum_{d \le D} \beta_{jd} z_{ij}^d +
    \sum_l \theta_{jl} ((x_{ij} - \kappa_{jl})/s_j)_+^D)`,
    :math:`z_{ij} = (x_{ij} - a_j)/s_j`, :math:`D \in \{1, 3\}`, knots at
    the quantiles :math:`q/(k+1)` unless given; least squares, covariance
    :math:`\hat\sigma^2 (X^\top X)^{-1}`, :math:`\hat\sigma^2 = RSS/(n-q)`.

    References
    ----------
    Berk (2016), secs. 2.2.1-2.2.2, doi:10.1007/978-3-319-44048-4.
    """
    return jcall("rspfit", x=x, y=y, deg=deg, k=k, knots=knots, newx=newx, level=level)


def tpsreg(x: Any, y: Any, lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""Thin-plate spline regression surface of two predictors (Berk 2016, sec. 2.6.1).

    Returns ``fit``, ``pred``, ``delta``, ``a``, ``lambda``, ``df``,
    ``rss``, ``gcv`` and ``grid``.

    Notes
    -----
    Minimises :math:`\sum_i (y_i - f(t_i))^2 + \lambda \iint f_{11}^2 +
    2 f_{12}^2 + f_{22}^2`: :math:`f(t) = a_0 + a_1 t_1 + a_2 t_2 + \sum_i
    \delta_i \eta(\lVert t - t_i \rVert)`, :math:`\eta(r) = r^2 \log r /
    (8\pi)`, :math:`(E + \lambda I)\delta + T a = y`, :math:`T^\top\delta =
    0`; :math:`df = n - \lambda\,\operatorname{tr}(Q_2^\top E Q_2 + \lambda
    I)^{-1}`; :math:`\lambda` given, by ``df`` or by GCV.

    References
    ----------
    Berk (2016), sec. 2.6.1; Wahba (1990), Spline Models for Observational
    Data, SIAM, doi:10.1137/1.9781611970128.
    """
    return jcall("tpsreg", x=x, y=y, lambda_=lambda_, df=df, newx=newx)


def krrfit(x: Any, y: Any, kern: Any = "radial", sigma: Any = None, degree: Any = 1,
           lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""Kernelised (kernel ridge) regression (Berk 2016, sec. 2.9).

    Returns ``fit``, ``pred``, ``alpha``, ``b``, ``lambda``, ``df``,
    ``rss``, ``gcv`` and ``grid``. ``sigma`` None: :math:`1/p`, as R.

    Notes
    -----
    :math:`\hat f(x) = b + \sum_i \alpha_i k(x, x_i)` minimising
    :math:`\lVert y - K\alpha - b1 \rVert^2 + \lambda \alpha^\top K\alpha`;
    radial :math:`e^{-\sigma \lVert u-v \rVert^2}`, ANOVA
    :math:`(\sum_j e^{-\sigma (u_j - v_j)^2})^D`, linear :math:`u^\top v`;
    :math:`(K + \lambda I)\alpha + b1 = y`, :math:`1^\top\alpha = 0`.

    References
    ----------
    Berk (2016), sec. 2.9; Karatzoglou et al. (2004), J. Stat. Softw.
    11(9), doi:10.18637/jss.v011.i09.
    """
    if sigma is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        sigma = 1.0 / p
    return jcall("krrfit", x=x, y=y, kern=kern, sigma=sigma, degree=degree, lambda_=lambda_, df=df,
                 newx=newx)


def ssinf(x: Any, y: Any, frac: Any = 0.5, crit: Any = "aic", maxp: Any = None, level: Any = 0.95,
          seed: Any = 1) -> Any:
    r"""Inference after model selection by sample splitting (Berk 2016, sec. 2.8).

    Returns ``sel`` (columns from 1, in order of entry), ``crit``,
    ``split`` and ``naive`` (each ``est``, ``se``, ``t``, ``p``, ``lo``,
    ``hi``, ``df``) and ``rowsa``.

    Notes
    -----
    Rows split as R's ``sample.int(n)`` after ``set.seed(seed)``: the first
    :math:`n_A = \lfloor frac\,n + 1/2 \rfloor` select by forward
    least squares, adding while :math:`n_A \log(RSS_A/n_A) + k|M|` falls
    (:math:`k = 2` or :math:`\log n_A`); the rest refit the chosen model
    with t intervals on :math:`n_B - q` degrees of freedom.

    References
    ----------
    Berk (2016), sec. 2.8; Berk, Brown, Buja, Zhang and Zhao (2013), Ann.
    Statist. 41(2), 802-837, doi:10.1214/12-AOS1077.
    """
    return jcall("ssinf", x=x, y=y, frac=frac, crit=crit, maxp=maxp, level=level, seed=seed)


def adlas(x: Any, y: Any, gamma: Any = 1, init: Any = None, pf: Any = None, lambda_: Any = None,
          nlam: Any = 100, lmr: Any = 1e-3, fold: Any = 10, seed: Any = 1, tol: Any = 1e-10,
          maxit: Any = 1e5) -> Any:
    r"""Adaptive lasso and lasso with penalty factors (Zou 2006).

    Returns ``lambda``, ``a0``, ``beta`` (p by path), ``df``, ``cvm``,
    ``cvse``, ``best`` (from 1), ``w``, ``init`` and ``conv``.

    Notes
    -----
    Minimises :math:`(2n)^{-1}\sum_i (y_i - a_0 - x_i^\top b)^2 + \lambda
    \sum_j w_j |b_j|` on the columns as given, :math:`w_j` = ``pf`` or
    :math:`|\tilde b_j|^{-\gamma}` (``init``, least squares by default), by
    cyclical coordinate descent; folds from R's ``sample.int(n)`` after
    ``set.seed(seed)``, position :math:`q` to fold :math:`q \bmod K`.
    ``glmnet(penalty.factor = w, standardize = FALSE)`` at
    :math:`\lambda \sum_j w_j / p` gives the same fit.

    References
    ----------
    Zou (2006), J. Amer. Statist. Assoc. 101(476), 1418-1429,
    doi:10.1198/016214506000000735.
    """
    return jcall("adlas", x=x, y=y, gamma=gamma, init=init, pf=pf, lambda_=lambda_, nlam=nlam, lmr=lmr,
                 fold=fold, seed=seed, tol=tol, maxit=maxit)


def svrfit(x: Any, y: Any, kern: Any = "radial", cost: Any = 1, epsilon: Any = 0.1, gamma: Any = None,
           coef0: Any = 0, degree: Any = 3, eps: Any = 0.001, maxit: Any = 1e6, newx: Any = None) -> Any:
    r"""Epsilon support vector regression (Berk 2016, sec. 7.2.4).

    Returns ``fit``, ``pred``, ``coef``, ``sv`` (from 1), ``b``, ``obj``,
    ``iter`` and ``conv``. ``gamma`` None: :math:`1/p`, as R.

    Notes
    -----
    Dual: :math:`\min \tfrac12 (\alpha-\alpha^*)^\top K (\alpha-\alpha^*) +
    \epsilon \sum (\alpha_i + \alpha_i^*) - \sum y_i (\alpha_i -
    \alpha_i^*)`, :math:`0 \le \alpha, \alpha^* \le C`,
    :math:`\sum(\alpha_i - \alpha_i^*) = 0`; SMO with second-order working
    sets (Fan, Chen and Lin 2005) as LIBSVM;
    :math:`\hat f(x) = \sum_i (\alpha_i - \alpha_i^*) K(x_i, x) + b`.

    References
    ----------
    Smola and Schoelkopf (2004), Stat. Comput. 14(3), 199-222,
    doi:10.1023/B:STCO.0000035301.49549.88.
    """
    if gamma is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        gamma = 1.0 / p
    return jcall("svrfit", x=x, y=y, kern=kern, cost=cost, epsilon=epsilon, gamma=gamma, coef0=coef0,
                 degree=degree, eps=eps, maxit=maxit, newx=newx)


def adbm1(x: Any, y: Any, w: Any = None, ntree: Any = 100, depth: Any = 1, minnode: Any = 10,
          newx: Any = None) -> Any:
    r"""Discrete AdaBoost.M1, the kernel of R's ``sgbst(fam = "adam1")``.

    ``y``: class codes 0, 1, ... Returns ``alpha``, ``err``, ``votes`` and
    ``pvotes`` (rows by classes) and the trees (``off``, ``var``, ``cut``,
    ``lft``, ``rgt``, ``cls``, indices from 0).

    Notes
    -----
    :math:`err_m = \sum_i v_i I(y_i \ne G_m(x_i))`,
    :math:`\alpha_m = \log((1 - err_m)/err_m)`,
    :math:`v_i \leftarrow v_i e^{\alpha_m I(y_i \ne G_m(x_i))}` renormalised;
    forecast :math:`\arg\max_k \sum_m \alpha_m I(G_m(x) = k)`; stop at
    :math:`err_m \ge 1/2` (tree dropped) or :math:`err_m = 0`.

    References
    ----------
    Freund and Schapire (1997), J. Comput. System Sci. 55(1), 119-139,
    doi:10.1006/jcss.1997.1504; Berk (2016), sec. 6.2.
    """
    return jcall("adbm1", x=x, y=y, w=w, ntree=ntree, depth=depth, minnode=minnode, newx=newx)


def rfijv(x: Any, y: Any, newx: Any, ntree: Any = 500, mtry: Any = None, minnode: Any = 5, frac: Any = 1,
          repl: Any = True, hon: Any = False, imb: Any = 0, seed: Any = 1) -> Any:
    r"""Infinitesimal-jackknife variance of a regression forest's predictions, the kernel of R's
    ``rfor(ijv = TRUE)``.

    Returns ``pred``, ``var``, ``se``, ``trees`` (newx rows by trees) and
    ``inbag`` (the in-bag counts, rows within trees).

    Notes
    -----
    :math:`C_i = B^{-1} \sum_b (N_{bi} - \bar N_i)(t_b - \bar t)`; with
    replacement :math:`V = \sum_i C_i^2 - n B^{-2} \sum_b (t_b - \bar t)^2`
    (Wager, Hastie and Efron 2014, eq. 7); without,
    :math:`V = \frac{n-1}{n} (\frac{n}{n-s})^2 \sum_i C_i^2` (Wager and
    Athey 2018, eq. 8).

    References
    ----------
    Wager, Hastie and Efron (2014), J. Mach. Learn. Res. 15, 1625-1651;
    Berk (2016), sec. 5.12.
    """
    return jcall("rfijv", x=x, y=y, newx=newx, ntree=ntree, mtry=mtry, minnode=minnode, frac=frac,
                 repl=repl, hon=hon, imb=imb, seed=seed)


def marsfit(x: Any, y: Any, degree: Any = 1, nk: Any = None, nknot: Any = 50, thresh: Any = 0.001,
            penalty: Any = None, newx: Any = None) -> Any:
    r"""Multivariate adaptive regression splines (Friedman 1991; Berk 2016, sec. 3.14).

    Returns ``coef``, the hinges of the kept terms (``tid``, ``var`` from
    1, ``knot``, ``sign``), ``fit``, ``pred``, ``rss``, ``gcv``, ``rsq``,
    ``nfwd`` and ``path``. ``nk`` None: :math:`\min(200, \max(20, 2p)) + 1`.

    Notes
    -----
    Forward: add the hinge pair :math:`B_m(x)\max(0, \pm(x_v - t))` of
    largest fall in RSS (scored exactly by projection); backward: drop the
    term of least RSS rise; keep the subset of least
    :math:`GCV = (RSS/n)/(1 - C/n)^2`, :math:`C = |S| + d(|S| - 1)/2`.

    References
    ----------
    Friedman (1991), Ann. Statist. 19(1), 1-67, doi:10.1214/aos/1176347963.
    """
    if nk is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        nk = min(200, max(20, 2 * p)) + 1
    return jcall("marsfit", x=x, y=y, degree=degree, nk=nk, nknot=nknot, thresh=thresh, penalty=penalty,
                 newx=newx)


def gastep(nv: Any, pop: Any = None, fit: Any = None, gen: Any = 0, seed: Any = 1, type: Any = "binary",
           lo: Any = None, hi: Any = None, popsize: Any = 50, pc: Any = 0.8, pm: Any = None, elite: Any = 2,
           tour: Any = 3, xover: Any = "uniform", sigma: Any = 0.1) -> Any:
    r"""One generation of the genetic algorithm of R's ``gaopt()`` (Berk 2016, sec. 8.3).

    Without ``pop``: the first population from ``seed``. With ``pop`` and
    its ``fit`` (larger better): the next population, drawn from
    ``seed + 1 + gen``. A Python loop that computes ``fit`` between calls,
    with ``gen`` = 0, 1, ..., runs the search R's ``gaopt()`` runs.

    Notes
    -----
    Elitism (``elite`` kept), tournament selection of size ``tour``,
    uniform or one-point crossover with probability ``pc``, mutation per
    gene with probability ``pm`` (default :math:`1/q`): a flip, or
    :math:`c_j + \sigma (hi_j - lo_j) Z` clipped.
    """
    return jcall("gastep", nv=nv, pop=pop, fit=fit, gen=gen, seed=seed, type=type, lo=lo, hi=hi,
                 popsize=popsize, pc=pc, pm=pm, elite=elite, tour=tour, xover=xover, sigma=sigma)


def gasel(x: Any, y: Any, lrn: Any = "ols", fold: Any = 5, popsize: Any = 50, maxgen: Any = 100,
          stall: Any = 20, pc: Any = 0.8, pm: Any = None, elite: Any = 2, tour: Any = 3,
          xover: Any = "uniform", seed: Any = 1) -> Any:
    r"""Predictor selection by the genetic algorithm and cross-validated loss (Berk 2016, sec. 8.3).

    Returns ``sel`` (columns from 1), ``loss``, ``hist``, ``ngen``,
    ``nfit``, ``pop`` and ``fold``.

    Notes
    -----
    Fitness: minus the K-fold cross-validated loss (squared error for
    ``"ols"``, deviance for ``"logit"``) pooled over held-out rows and
    divided by :math:`n`; folds from R's ``sample.int(n)`` after
    ``set.seed(seed)``.
    """
    return jcall("gasel", x=x, y=y, lrn=lrn, fold=fold, popsize=popsize, maxgen=maxgen, stall=stall, pc=pc,
                 pm=pm, elite=elite, tour=tour, xover=xover, sigma=0.1, type="binary", seed=seed)
