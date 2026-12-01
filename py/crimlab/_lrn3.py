# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or data frame of numeric columns), no missing
        values.
    y
        The classes: a factor, text, logical or numeric values.
    kernel
        ``"radial"``, ``"linear"``, ``"polynomial"`` or ``"sigmoid"`` (default
        ``"radial"``).
    cost
        The bound :math:`C`: one positive number. Default ``1``.
    gamma
        The kernel's parameters: ``gamma`` ``NULL`` for :math:`1/p`, ``coef0`` a
        number, ``degree`` a whole number from 1 (default 3).
    coef0
        The kernel's parameters: ``gamma`` ``NULL`` for :math:`1/p`, ``coef0`` a
        number, ``degree`` a whole number from 1 (default 3).
    degree
        The kernel's parameters: ``gamma`` ``NULL`` for :math:`1/p`, ``coef0`` a
        number, ``degree`` a whole number from 1 (default 3).
    eps
        The tolerance of the optimality conditions (default 0.001).
    maxit
        The most iterations of each machine (default 1e5).
    newx
        ``NULL`` (the default: no ``pred``), or rows to forecast.

    Returns
    -------
    An object of class ``svmkr``, a list: ``class`` (forecasts at the rows of ``x``),
    ``conf``, ``pairs`` (a data frame of the pairs of classes and, for each, ``nsv``,
    ``rho``, ``iter`` and ``conv``), ``mdl`` (per pair the support vectors and their
    :math:`\alpha_i y_i`), ``kernel``, ``cost``, ``gamma``, ``coef0``, ``degree``,
    ``lev``, ``nsv``, ``svrow``, ``ay``, ``rho``, ``iter``, ``conv`` (per pair the
    support vectors' count and rows, their :math:`\alpha_i y_i`, as the command line
    gives them), ``port`` (the kept model, "crimlab model" kind ``"svmkr"``, for
    ``lrmdl()`` and ``lrprd()``); with ``newx``, ``pred``. ``predict()`` returns the
    classes or decision values at ``newx``; ``print()`` returns the object invisibly.

    .. rdoc end

    Notes
    -----
    For a pair of classes (:math:`y_i = +1` the later class) the dual
    :math:`\min_\alpha \frac12 \sum_{ij} \alpha_i \alpha_j y_i y_j K(x_i,
    x_j) - \sum_i \alpha_i`, :math:`0 \le \alpha_i \le C`,
    :math:`\sum_i y_i \alpha_i = 0`, by sequential minimal optimisation
    (Fan, Chen and Lin 2005); :math:`f(x) = \sum_i \alpha_i y_i K(x_i, x)
    - \rho`; each row's class wins most pairs (the first of equals).


    .. rdoc begin

    From the R help page:

    **Kernels and estimator**

    :math:`K(u, v)` is :math:`u^\top v` (linear), :math:`(\gamma u^\top v + c_0)^d`
    (polynomial), :math:`\exp(-\gamma \lVert u - v \rVert^2)` (radial) or
    :math:`\tanh(\gamma u^\top v + c_0)` (sigmoid, not positive semi-definite for every
    parameter). For a pair of classes, coded :math:`y_i = +1` (the later class) and
    :math:`-1`, the coefficients solve

    .. math::

       \min_\alpha \tfrac12 \sum_{i,j} \alpha_i \alpha_j y_i y_j K(x_i, x_j) - \sum_i \alpha_i, \quad 0 \le \alpha_i \le C, \ \sum_i y_i \alpha_i = 0

    and the decision value is :math:`f(x) = \sum_i \alpha_i y_i K(x_i, x) - \rho`: positive for
    the later class. Each row's class is that of most pairwise wins, the first in level
    order among ties (LIBSVM's rule).

    **Algorithm, assumptions and what is not done**

    Sequential minimal optimisation with the second-order working-set selection of Fan,
    Chen and Lin (2005): the pair :math:`(i, j)` of largest violation and largest
    second-order decrease is updated in closed form, a non-positive curvature replaced
    by :math:`10^{-12}`, until the maximal violation is below ``eps``; :math:`\rho` is
    the mean of :math:`y_i \nabla_i` over the free coefficients (the midpoint of the
    bounds when none is free). The machines are fitted in the compiled core (the solver
    of ``svmfit()``, kernel columns computed when needed: :math:`O(np)` work per
    iteration, no kernel matrix held), so R, the command line and Python give the same
    machines. No probabilities (Platt scaling: use ``rcalib()`` on the decision
    values), no class weights, no regression (SVR), no scaling of ``x``: standardise it
    first. With ``kernel = "radial"`` and two classes it solves the problem ``svmfit()``
    solves.

    **References**

    Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine Learning*,
    20(3), 273-297. `https://doi.org/10.1007/BF00994018
    <https://doi.org/10.1007/BF00994018>`__

    Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection using second
    order information for training support vector machines. *Journal of Machine
    Learning Research*, 6, 1889-1918.

    Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector machines.
    *ACM Transactions on Intelligent Systems and Technology*, 2(3), 27.
    `https://doi.org/10.1145/1961189.1961199
    <https://doi.org/10.1145/1961189.1961199>`__

    James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An Introduction to
    Statistical Learning with Applications in R*, 2nd ed. Springer, New York, ch. 9.
    `https://doi.org/10.1007/978-1-0716-1418-1
    <https://doi.org/10.1007/978-1-0716-1418-1>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or data frame of numeric columns), no missing
        values.
    y
        The outcome: numbers (``"gaussian"``), 0/1 (``"binomial"``), counts
        (``"poisson"``) or classes (``"multinom"``: a factor, text or values).
    fam
        The loss: ``"gaussian"``, ``"binomial"``, ``"poisson"`` or ``"multinom"``
        (default ``"gaussian"``).
    ntree
        The rounds of boosting (default 100).
    eta
        The shrinkage of each tree: in (0, 1] (default 0.3).
    depth
        The largest depth of a tree: from 1 to 20 (default 6).
    lambda_
        The L2 and L1 penalties on the leaf values: from 0 (defaults 1 and 0).
    alpha
        The L2 and L1 penalties on the leaf values: from 0 (defaults 1 and 0).
    gamma
        The least gain of a split (the cost of a leaf): from 0 (default 0).
    minchild
        The least sum of hessians in a child: from 0 (default 1).
    subsample
        The shares of rows (drawn without replacement for each tree) and of columns
        (for each tree): in (0, 1] (default 1 each).
    colsample
        The shares of rows (drawn without replacement for each tree) and of columns
        (for each tree): in (0, 1] (default 1 each).
    newx
        ``NULL`` (default for ``xgbst()``; no ``pred``), or rows to forecast, with the
        columns of ``x``.
    seed
        The seed of the subsamples: the core's generator draws them as R's
        ``sample.int()`` draws after ``set.seed(seed)``, so R, the command line and
        Python give the same trees (R's own stream is not touched). Default 1.

    Returns
    -------
    An object of class ``xgbst``, a list: ``fit`` (fitted response: a vector, or for
    classes a matrix of probabilities), ``class`` for classes, ``loss`` (training loss
    per round, starting at round 0), ``f0``, ``ntree``, ``fam``, ``lev``, ``eta``,
    ``nm``, ``port`` (the kept model, "crimlab model" kind ``"xgbst"``, for ``lrmdl()``
    and ``lrprd()``: the trees, their leaf values times ``eta``), and with ``newx``,
    ``pred``. ``predict()`` returns forecasts at ``newx``; ``print()`` and ``plot()``
    (the training loss by round) return the object invisibly.

    .. rdoc end

    Notes
    -----
    At a node with gradient and hessian sums :math:`G, H` the leaf is
    :math:`-T_\alpha(G) / (H + \lambda)` and a cut gains
    :math:`\frac12 [S(G_L, H_L) + S(G_R, H_R) - S(G, H)] - \gamma`,
    :math:`S(G, H) = T_\alpha(G)^2 / (H + \lambda)`, :math:`T_\alpha` the
    soft threshold (Chen and Guestrin 2016). Subsamples are drawn as R's
    ``sample.int()`` after ``set.seed(seed)``.


    .. rdoc begin

    From the R help page:

    **Estimator**

    The score :math:`F(x)` (one per class for ``"multinom"``) starts at the constant
    minimising the loss (the mean, the logit of the share, the log of the mean, the log
    class shares) and after round :math:`m` is :math:`F_m = F_{m-1} + \eta f_m`. With
    gradients :math:`g_i` and hessians :math:`h_i` of the loss at :math:`F_{m-1}(x_i)`:
    squared error :math:`g = F - y`, :math:`h = 1`; logistic :math:`g = p - y`, :math:`h = p(1 - p)`;
    Poisson (log link) :math:`g = e^F - y`, :math:`h = e^F`; softmax, for class :math:`k`,
    :math:`g = p_k - 1\{y = k\}`, :math:`h = p_k (1 - p_k)` (XGBoost doubles this hessian; here it
    is the diagonal of the true one). With :math:`G, H` the sums over the rows of a node
    and :math:`T_\alpha(G) = \mathrm{sign}(G) \max(|G| - \alpha, 0)`, a leaf's value is
    :math:`w = -T_\alpha(G) / (H + \lambda)`, and the gain of a split into :math:`L` and
    :math:`R` is

    .. math::

       \frac12 \left[\frac{T_\alpha(G_L)^2}{H_L + \lambda} + \frac{T_\alpha(G_R)^2}{H_R + \lambda} - \frac{T_\alpha(G)^2}{H + \lambda}\right] - \gamma

    (Chen and Guestrin 2016, eq. 7). A node is split at the cut of largest positive
    gain whose children both have :math:`H \ge` ``minchild``, trying every midpoint
    between distinct values of the sampled columns (the exact greedy algorithm); rows
    with :math:`x_j \le c` go left.

    **Algorithm, assumptions and what is not done**

    In the compiled core; a tree costs :math:`O(\mathrm{depth} \cdot p\, n \log n)`. The
    training loss of each round is kept (``loss``), there is no early stopping on
    held-out rows: choose ``ntree`` by cross-validation or a test set. Not done:
    missing values (XGBoost's default directions), histogram or approximate splits,
    monotone constraints, case weights, ``max_delta_step``. With the same settings,
    ``xgboost(tree_method = "exact")`` grows the same kind of trees; its doubled softmax
    hessian, its default ``base_score`` and its handling of ``colsample`` differ, so
    forecasts agree closely, not exactly.

    **References**

    Chen, T. and Guestrin, C. (2016). XGBoost: a scalable tree boosting system.
    *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery
    and Data Mining*, 785-794. `https://doi.org/10.1145/2939672.2939785
    <https://doi.org/10.1145/2939672.2939785>`__

    Friedman, J. H. (2001). Greedy function approximation: a gradient boosting machine.
    *The Annals of Statistics*, 29(5), 1189-1232.
    `https://doi.org/10.1214/aos/1013203451 <https://doi.org/10.1214/aos/1013203451>`__

    Boehmke, B. and Greenwell, B. M. (2019). *Hands-On Machine Learning with R*.
    Chapman and Hall/CRC (Taylor and Francis), Boca Raton, ch. 12.
    `https://doi.org/10.1201/9780367816377 <https://doi.org/10.1201/9780367816377>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 6, pp. 259-289. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    Examples
    --------
    >>> r = xgbst(x=[[1], [2], [3], [4]], y=[0, 0, 2, 2], ntree=1, depth=1, eta=1, lambda_=0)
    >>> r["fit"]
    [0.0, 0.0, 2.0, 2.0]
    """
    return jcall("xgbst", x=x, y=y, fam=fam, ntree=ntree, eta=eta, depth=depth, lambda_=lambda_, alpha=alpha,
                 gamma=gamma, minchild=minchild, subsample=subsample, colsample=colsample, lev=lev, nm=nm,
                 newx=newx, seed=seed)


def dnnfit(x: Any, y: Any, size: Any = (5, 5), fam: Any = "gaussian", act: Any = "logistic", decay: Any = 0,
           w: Any = None, wts: Any = None, rang: Any = 0.7, maxit: Any = 200, reltol: Any = 1e-8, lev: Any = None,
           nm: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Dense neural networks with several hidden layers.

    The arguments and the result are those of R's ``dnnfit()`` (see its
    help page), except that ``wts`` is given as one flat list, layer by
    layer, each layer's :math:`(d_l + 1) \times d_{l+1}` matrix by columns
    with the bias first (returned as those matrices, one per layer, as R
    returns them), and ``dims`` gives the layer sizes.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or data frame of numeric columns), no missing
        values. Standardise them first: the network is not scale-invariant. For the
        methods, a ``dnnfit`` object.
    y
        The outcome: numbers (``"gaussian"``), two classes (``"binomial"``) or classes
        (``"multinom"``).
    size
        The units of each hidden layer: whole numbers from 1 to 1000. Default
        ``c(5, 5)``, two layers of five.
    fam
        ``"gaussian"`` (the default), ``"binomial"`` or ``"multinom"``.
    act
        The hidden activation: ``"logistic"`` (the default) or ``"relu"``.
    decay
        The weight decay :math:`\lambda`: from 0. Default ``0``.
    w
        ``NULL`` (the default: every case weight 1), or case weights, none negative.
    wts
        ``NULL`` for starting weights drawn uniformly on :math:`[-rang, rang]` by the
        core's generator from ``seed`` (R's ``runif()`` after ``set.seed(seed)``), or
        the starting weights (layer by layer, each a matrix with the bias in the first
        row, by columns).
    rang
        The range and seed of the starting weights. Defaults ``rang = 0.7``, ``seed = 1``.
    maxit
        The iterations and relative tolerance of the BFGS of ``stats::optim()`` (the
        core's copy of it). Defaults ``maxit = 200``, ``reltol = 1e-8``.
    reltol
        The iterations and relative tolerance of the BFGS of ``stats::optim()`` (the
        core's copy of it). Defaults ``maxit = 200``, ``reltol = 1e-8``.
    newx
        ``NULL`` (the default: no ``pred``), or rows to forecast, for ``dnnfit()``.
    seed
        The range and seed of the starting weights. Defaults ``rang = 0.7``, ``seed = 1``.

    Returns
    -------
    An object of class ``dnnfit``, a list: ``fit`` (forecasts at the rows of ``x``: a
    vector, or for ``"multinom"`` a matrix of probabilities), ``class`` for classes,
    ``wts`` (a list of weight matrices), ``value``, ``iter``, ``conv``, ``size``,
    ``fam``, ``act``, ``decay``, ``lev``, ``dims``, ``grad`` (the gradient at ``wts``),
    ``port`` (the kept model, "crimlab model" kind ``"dnnfit"``, for ``lrmdl()`` and
    ``lrprd()``), and with ``newx``, ``pred``. ``predict()`` returns the forecasts at
    ``newx``; ``print()`` returns the object invisibly.

    .. rdoc end

    Notes
    -----
    The objective :math:`\sum_i w_i \ell(y_i, \eta_i) + \lambda \lVert\theta
    \rVert^2` (squared error, binary or multinomial entropy) is minimised
    by the BFGS of R's ``optim()``; ``grad`` is its gradient at ``wts``.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    With :math:`a^{(0)} = x`, hidden layers :math:`a^{(l)} = \sigma(W_l^\top [1, a^{(l-1)}])`
    for :math:`l = 1, \dots, L` (:math:`\sigma` the logistic function or
    :math:`\max(0, u)`), and the output :math:`\eta = W_{L+1}^\top [1, a^{(L)}]`: the
    forecast is :math:`\eta` (``"gaussian"``), :math:`1/(1 + e^{-\eta})`
    (``"binomial"``), or the softmax of the :math:`K` outputs (``"multinom"``). The
    weights :math:`\theta` minimise

    .. math::

       E(\theta) = \sum_i w_i \ell(y_i, \hat f(x_i)) + \lambda \lVert\theta\rVert^2

    with :math:`\ell` the squared error, the binary or the multinomial cross-entropy,
    and the decay on every weight, biases included (as ``nnet::nnet()``). The gradient
    is computed by back-propagation (Rumelhart, Hinton and Williams 1986) and the
    minimum searched by the BFGS of ``optim(method = "BFGS")`` (vmmin, in the compiled
    core, shared with ``mlpfit()``) from the starting weights; ``conv`` is ``FALSE``
    when it stops at ``maxit``.

    **Assumptions and what is not done**

    The objective has many local minima: the result depends on ``wts`` (``seed``); fit
    several seeds and compare. No dropout, no stochastic gradient or minibatches, no
    early stopping, no convolutional or recurrent layers: a small dense network for
    tabular risk data. With one hidden layer and logistic activation the model is that
    of ``mlpfit()``; the weights are laid out by layers here.

    **References**

    Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
    representations by back-propagating errors. *Nature*, 323(6088), 533-536.
    `https://doi.org/10.1038/323533a0 <https://doi.org/10.1038/323533a0>`__

    Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*. Cambridge
    University Press, Cambridge. `https://doi.org/10.1017/CBO9780511812651
    <https://doi.org/10.1017/CBO9780511812651>`__

    James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An Introduction to
    Statistical Learning with Applications in R*, 2nd ed. Springer, New York, ch. 10.
    `https://doi.org/10.1007/978-1-0716-1418-1
    <https://doi.org/10.1007/978-1-0716-1418-1>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 8, pp. 311-323. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    Examples
    --------
    >>> r = dnnfit(x=[[0], [1]], y=[0, 1], size=1, wts=[0, 0, 0, 0], maxit=0)
    >>> r["value"], r["grad"]
    (1.0, [0.0, 0.0, -2.0, -1.0])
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


    .. rdoc begin

    Parameters
    ----------
    time
        The follow-up times: positive numbers.
    event
        1 (or ``TRUE``) for an event at ``time``, 0 for censoring.
    x
        The predictors: a numeric matrix (or data frame of numeric columns), one row
        per time, no missing values.
    ntree
        The trees. Default 200.
    mtry
        The columns tried at each split; ``NULL`` for :math:`\lceil \sqrt p \rceil`.
    minnode
        The fewest rows of a node that may be split is ``2 * minnode``, and each child
        keeps at least ``minnode`` rows. Default 15.
    nsplit
        The cut points tried per column at a node, drawn at random among its distinct
        values (0: every distinct value). Default 10.
    imp
        ``TRUE`` for the permutation importance of each column.
    newx
        ``NULL``, or rows to forecast, with the columns of ``x``.
    seed
        The seed of the bootstrap samples, the columns and the cuts: the core's
        generator draws them as R's ``sample.int()`` draws after ``set.seed(seed)``, so
        R, the command line and Python grow the same forest (R's own stream is not
        touched). Default 1.

    Returns
    -------
    An object of class ``rsfor``, a list: ``times``, the event-time grid; ``chf`` and
    ``surv``, the out-of-bag cumulative hazard and survival of the rows of ``x`` (rows
    by times; ``NA`` for a row in every bag); ``mort``, their out-of-bag mortality;
    ``cindex`` and ``err``; with ``imp = TRUE``, ``imp``; with ``newx``, ``pchf``,
    ``psurv`` and ``pmort``; ``ntree``, ``nm`` and ``port`` (the kept model, "crimlab
    model" kind ``"rsfor"``: trees, leaf hazards, times) for ``predict()``, ``lrmdl()``
    and ``lrprd()``. ``predict()`` returns a list of ``chf``, ``surv`` and ``mort`` at
    ``newx``. ``print()`` and ``plot()`` (survival curves of chosen rows) return the
    object invisibly.

    .. rdoc end

    Notes
    -----
    A split maximises the absolute log-rank statistic
    :math:`\sum_s (d_{Ls} - Y_{Ls} d_s / Y_s) / \sqrt{\sum_s v_s}`; a leaf
    holds the Nelson-Aalen hazard :math:`\hat H(t) = \sum_{s \le t} d_s /
    Y_s` (Ishwaran et al. 2008). The bootstrap samples, columns and cuts
    are drawn as R's ``sample.int()`` after ``set.seed(seed)``.


    .. rdoc begin

    From the R help page:

    **Splits and leaves**

    At a node, for a column :math:`j` and cut :math:`c`, the rows with :math:`x_j \le c`
    go left. With distinct event times :math:`t` of the node, :math:`Y_t`, :math:`d_t`
    the rows at risk and the events, and :math:`Y_{Lt}, d_{Lt}` those of the left child,
    the log-rank statistic is

    .. math::

       L = \frac{\sum_t (d_{Lt} - Y_{Lt} d_t / Y_t)}{\sqrt{\sum_t \frac{Y_{Lt}}{Y_t} (1 - \frac{Y_{Lt}}{Y_t}) \frac{Y_t - d_t}{Y_t - 1} d_t}}

    (terms with :math:`Y_t = 1` contribute 0 to the variance), and the split of largest
    :math:`|L|` is taken (Segal 1988; LeBlanc and Crowley 1993). A node is a leaf when
    it has fewer than ``2 * minnode`` rows, no event, or no split with two children of
    ``minnode`` rows. Leaf :math:`h` holds the Nelson-Aalen estimate
    :math:`\hat H_h(t) = \sum_{s \le t} d_{hs} / Y_{hs}` of its bootstrap rows, on the grid of
    all distinct event times of the data.

    **Ensemble, out-of-bag error and importance**

    The forest's cumulative hazard at :math:`x` is
    :math:`\hat H(t \mid x) = B^{-1} \sum_b \hat H_{h_b(x)}(t)`, its survival
    :math:`\exp\{-\hat H(t \mid x)\}`, and the mortality
    :math:`M(x) = \sum_{t} \hat H(t \mid x)` over the event-time grid (Ishwaran et al. 2008,
    sec. 4.1). For a row of ``x`` the out-of-bag values average only the trees whose
    bootstrap sample left it out. Harrell's concordance is the share, among usable
    pairs (the shorter time is an event), of pairs in which the row with the shorter
    time has the larger mortality, ties in mortality counting one half; the out-of-bag
    error is one minus it. The importance of column :math:`j` is the out-of-bag
    concordance less that with column :math:`j` permuted among the out-of-bag rows of
    each tree (Breiman 2001; Ishwaran et al. 2008, sec. 6).

    **Algorithm, assumptions and what is not done**

    In the compiled core: bootstrap samples of :math:`n` rows with replacement, at each
    node ``mtry`` columns and ``nsplit`` cuts per column, each log-rank statistic in
    :math:`O(m \log m)` for a node of :math:`m` rows. Censoring must be independent of
    the time given the predictors (non-informative). Survival from the ensemble hazard
    (:math:`e^{-H}`) is used, not the ensemble of Kaplan-Meier curves; it is a little
    higher than the latter. Not done: competing risks, other split rules, case weights,
    missing values, categorical predictors. Forests from ``randomForestSRC::rfsrc()``
    and ``ranger()`` differ in their random draws and so agree only in distribution.

    **References**

    Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008). Random
    survival forests. *The Annals of Applied Statistics*, 2(3), 841-860.
    `https://doi.org/10.1214/08-AOAS169 <https://doi.org/10.1214/08-AOAS169>`__

    Segal, M. R. (1988). Regression trees for censored data. *Biometrics*, 44(1),
    35-47. `https://doi.org/10.2307/2531894 <https://doi.org/10.2307/2531894>`__

    LeBlanc, M. and Crowley, J. (1993). Survival trees by goodness of split. *Journal
    of the American Statistical Association*, 88(422), 457-467.
    `https://doi.org/10.1080/01621459.1993.10476296
    <https://doi.org/10.1080/01621459.1993.10476296>`__

    Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati, R. A. (1982).
    Evaluating the yield of medical tests. *JAMA*, 247(18), 2543-2546.
    `https://doi.org/10.1001/jama.1982.03320430047030
    <https://doi.org/10.1001/jama.1982.03320430047030>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 5, pp. 205-258. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    Examples
    --------
    >>> r = rsfor(time=[1, 2, 3, 4, 5, 6], event=[1, 1, 0, 1, 1, 0], x=[[1], [2], [3], [4], [5], [6]], ntree=3)
    >>> r["times"]
    [1.0, 2.0, 4.0, 5.0]
    """
    return jcall("rsfor", time=time, event=event, x=x, ntree=ntree, mtry=mtry, minnode=minnode, nsplit=nsplit,
                 imp=imp, nm=nm, newx=newx, seed=seed)
