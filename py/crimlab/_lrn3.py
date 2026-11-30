# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Learners of crimlab 0.1.0 (work package 2) run by the compiled core:
random survival forests, second-order boosting, dense networks and support
vector machines with four kernels. Each result keeps its model in
``port``, which ``lrprd()`` forecasts from (as R's ``lrprd()`` does)."""

from typing import Any

from ._j import jcall


def svmkr(x: Any, y: Any, kernel: Any = "radial", cost: Any = 1, gamma: Any = None, coef0: Any = 0,
          degree: Any = 3, eps: Any = 0.001, maxit: Any = 100000, lev: Any = None, nm: Any = None,
          newx: Any = None) -> Any:
    r"""Support vector machines with four kernels, several classes one-vs-one.

    The arguments and the result are those of R's ``svmkr()`` (see its help
    page), with the classes of ``y`` in the order of ``lev`` (default: the
    sorted distinct labels) and the support vectors as rows of ``x``
    (``svrow``, from 1) with their :math:`\alpha_i y_i` (``ay``), ``nsv``
    per pair of classes in the order (1, 2), (1, 3), ..., (2, 3), ....

    Notes
    -----
    For a pair of classes (:math:`y_i = +1` the later class) the dual
    :math:`\min_\alpha \frac12 \sum_{ij} \alpha_i \alpha_j y_i y_j K(x_i,
    x_j) - \sum_i \alpha_i`, :math:`0 \le \alpha_i \le C`,
    :math:`\sum_i y_i \alpha_i = 0`, by sequential minimal optimisation
    (Fan, Chen and Lin 2005); :math:`f(x) = \sum_i \alpha_i y_i K(x_i, x)
    - \rho`; each row's class wins most pairs (the first of equals).

    Examples
    --------
    >>> r = svmkr(x=[[-1], [1]], y=["a", "b"], kernel="linear", cost=100)
    >>> [round(v, 6) for v in r["ay"]]
    [-0.5, 0.5]
    """
    return jcall("svmkr", x=x, y=y, kernel=kernel, cost=cost, gamma=gamma, coef0=coef0, degree=degree, eps=eps,
                 maxit=maxit, lev=lev, nm=nm, newx=newx)


def xgbst(x: Any, y: Any, fam: Any = "gaussian", ntree: Any = 100, eta: Any = 0.3, depth: Any = 6,
          lambda_: Any = 1, alpha: Any = 0, gamma: Any = 0, minchild: Any = 1, subsample: Any = 1,
          colsample: Any = 1, lev: Any = None, nm: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Second-order (XGBoost-style) gradient boosting with penalties.

    The arguments and the result are those of R's ``xgbst()`` (see its help
    page; ``lambda_`` is R's ``lambda``); for ``fam="multinom"`` the classes
    of ``y`` are in the order of ``lev`` (default: the sorted labels).

    Notes
    -----
    At a node with gradient and hessian sums :math:`G, H` the leaf is
    :math:`-T_\alpha(G) / (H + \lambda)` and a cut gains
    :math:`\frac12 [S(G_L, H_L) + S(G_R, H_R) - S(G, H)] - \gamma`,
    :math:`S(G, H) = T_\alpha(G)^2 / (H + \lambda)`, :math:`T_\alpha` the
    soft threshold (Chen and Guestrin 2016). Subsamples are drawn as R's
    ``sample.int()`` after ``set.seed(seed)``.

    Examples
    --------
    >>> r = xgbst(x=[[1], [2], [3], [4]], y=[0, 0, 2, 2], ntree=1, depth=1, eta=1, lambda_=0)
    >>> r["fit"]
    [0, 0, 2, 2]
    """
    return jcall("xgbst", x=x, y=y, fam=fam, ntree=ntree, eta=eta, depth=depth, lambda_=lambda_, alpha=alpha,
                 gamma=gamma, minchild=minchild, subsample=subsample, colsample=colsample, lev=lev, nm=nm,
                 newx=newx, seed=seed)


def dnnfit(x: Any, y: Any, size: Any = (5, 5), fam: Any = "gaussian", act: Any = "logistic", decay: Any = 0,
           w: Any = None, wts: Any = None, rang: Any = 0.7, maxit: Any = 200, reltol: Any = 1e-8, lev: Any = None,
           nm: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Dense neural networks with several hidden layers.

    The arguments and the result are those of R's ``dnnfit()`` (see its
    help page), except that ``wts`` (given and returned) is one flat list,
    layer by layer, each layer's :math:`(d_l + 1) \times d_{l+1}` matrix by
    columns with the bias first, and ``dims`` gives the layer sizes.

    Notes
    -----
    The objective :math:`\sum_i w_i \ell(y_i, \eta_i) + \lambda \lVert\theta
    \rVert^2` (squared error, binary or multinomial entropy) is minimised
    by the BFGS of R's ``optim()``; ``grad`` is its gradient at ``wts``.

    Examples
    --------
    >>> r = dnnfit(x=[[0], [1]], y=[0, 1], size=1, wts=[0, 0, 0, 0], maxit=0)
    >>> r["value"], r["grad"]
    (1, [0, 0, -2, -1])
    """
    return jcall("dnnfit", x=x, y=y, size=list(size) if isinstance(size, tuple) else size, fam=fam, act=act,
                 decay=decay, w=w, wts=wts, rang=rang, maxit=maxit, reltol=reltol, lev=lev, nm=nm, newx=newx,
                 seed=seed)


def rsfor(time: Any, event: Any, x: Any, ntree: Any = 200, mtry: Any = None, minnode: Any = 15, nsplit: Any = 10,
          imp: Any = False, nm: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Random survival forests with log-rank splits.

    The arguments and the result are those of R's ``rsfor()`` (see its help
    page): the out-of-bag cumulative hazard ``chf`` and survival ``surv``
    of the rows (rows by the event times ``times``), ``mort``, ``cindex``,
    ``err``, ``imp`` with ``imp=True``, and with ``newx`` ``pchf``,
    ``psurv``, ``pmort``; ``port`` is the kept forest for ``lrprd()``.

    Notes
    -----
    A split maximises the absolute log-rank statistic
    :math:`\sum_s (d_{Ls} - Y_{Ls} d_s / Y_s) / \sqrt{\sum_s v_s}`; a leaf
    holds the Nelson-Aalen hazard :math:`\hat H(t) = \sum_{s \le t} d_s /
    Y_s` (Ishwaran et al. 2008). The bootstrap samples, columns and cuts
    are drawn as R's ``sample.int()`` after ``set.seed(seed)``.

    Examples
    --------
    >>> r = rsfor(time=[1, 2, 3, 4, 5, 6], event=[1, 1, 0, 1, 1, 0], x=[[1], [2], [3], [4], [5], [6]], ntree=3)
    >>> r["times"]
    [1, 2, 4, 5]
    """
    return jcall("rsfor", time=time, event=event, x=x, ntree=ntree, mtry=mtry, minnode=minnode, nsplit=nsplit,
                 imp=imp, nm=nm, newx=newx, seed=seed)
