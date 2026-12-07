# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The learners through clab_jrun() (cli/jlrn.inc): cartr(), rfcls(), sgbst(),
svmfit(), mlpfit() and bartfx().

Each takes the arguments of the R function of its name, with the same
defaults (None stands for an argument left out, R's default), and checks
them in the order and words of R. Predictors are a numeric matrix (a list
of rows); categorical columns, and the stored models that R's
``predict()`` reads, are for the R functions only."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cartr(x: Any, y: Any, w: Any = None, prior: Any = None, loss: Any = None,
          crit: Any = "gini", minsplit: Any = 20, minbkt: Any = None, maxdepth: Any = 30,
          cp: Any = 0.01, maxcat: Any = 10, fold: Any = None, rule: Any = "min",
          newx: Any = None, seed: Any = 1, sur: Any = 0) -> Any:
    r"""Classification and regression tree.

    The arguments and the result are those of R's ``cartr()`` (see its
    help page), without the columns ``left``, ``cmpl`` and ``gain`` of
    ``tree`` and without the stored model. Text ``y`` gives classes,
    numbers a regression tree.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors, at least two rows, no missing values: a numeric matrix, or a
        data frame whose numeric columns are numbers (an ordered factor counts as the
        ranks of its levels) and whose factor, text and logical columns are categories,
        never read as numbers. Columns without a name are called ``x1``, ``x2``, ...
    y
        The outcome, one value per row of ``x``, no missing values: a factor, text or
        logical vector for classes (a factor keeps the order of its levels, other
        values are sorted), or numbers for a regression tree.
    w
        Case weights: ``NULL`` for 1, or one number per row, none negative. Rows of
        weight 0 are left out. Weights count in every sum above; ``minsplit`` and
        ``minbkt`` count rows.
    prior
        The prior probability of each class, positive and summing to 1, in the order of
        the classes or named by them; ``NULL`` for the weighted shares of the classes.
        Classes only.
    loss
        The loss matrix, ``K`` by ``K``: ``loss[k, j]`` is the loss of forecasting class
        ``j`` for a row of class ``k``, 0 on the diagonal and positive elsewhere, in
        the order of the classes or with both dimnames set to them; ``NULL`` for 1 off
        the diagonal. A ratio of ``loss[2, 1]`` to ``loss[1, 2]`` of 5 makes a missed
        class 2 five times as costly as a false one (Berk 2019, sec. 5.3). Classes
        only.
    crit
        The impurity of the splits for classes: ``"gini"`` or ``"entropy"``. Default
        ``"gini"``.
    minsplit
        A node with fewer rows is not split: one whole number, at least 1. Default
        ``20``.
    minbkt
        The fewest rows of a child: one whole number, at least 1. Default
        ``round(minsplit/3)``.
    maxdepth
        The most splits between the root and a leaf: one whole number from 0 to 30.
        Default ``30``.
    cp
        The complexity below which a split is not kept, as a share of the risk of the
        root: one number, at least 0. Default ``0.01``.
    maxcat
        With more than two classes, the most levels of a categorical column for which
        every division into two sets is tried: one whole number from 2 to 15. Default
        ``10``.
    fold
        ``NULL`` for no cross-validation; one whole number, at least 2, to deal the
        rows of positive weight into that many folds from ``seed`` (as ``suplrn()``
        deals its folds); or the fold of each row, whole numbers from 1.
    rule
        With ``fold``, the subtree kept: ``"min"`` or ``"1se"``. Default ``"min"``.
    newx
        The rows to forecast in ``pred``: ``NULL`` for the rows of ``x``, or a numeric
        matrix with the columns of ``x`` (a data frame when some of them are
        categories).
    seed
        The seed of the folds: one whole number from 0 to 4294967295. The same seed and
        data give the same folds on every platform. Default ``1``.
    sur
        The most surrogate splits kept per split: one whole number from 0 to 100 (0,
        the default, for none), or ``TRUE`` for 5 and ``FALSE`` for 0. With ``sur > 0``,
        ``x`` may have missing values (``NA``), and rows with a missing ``y`` are
        dropped with a message. The split of a node on a column is then searched on the
        rows that column observes, and its decrease of impurity is that of those rows
        in units of weight, not scaled by the share of the node they hold (as rpart's
        code computes its improvement; Therneau and Atkinson, "An Introduction to
        Recursive Partitioning Using the RPART Routines", sec. 5); ``minbkt`` counts
        the rows observed. Each split keeps, among the other columns, the splits that
        best mimic it (CART's surrogate splits): a cut of a numeric column, or the best
        two-way partition of a categorical column's levels, each level going to the
        side to which the split sends most of its weight. They are computed on the rows
        observed on both columns, kept when they agree more than the majority rule on
        those rows, and ranked by the agreeing weight over the weight observed on the
        primary column. A row missing the chosen column goes down by the first
        surrogate whose column it has, else the majority way (rpart's
        ``usesurrogate = 2``), and counts in the children. ``predict()``, ``newx`` and
        ``lrprd()`` accept rows with missing values by the same rule.

    Returns
    -------
    An object of class ``cartr``, a list: ``tree``, a data frame of the nodes of the
    subtree kept, in depth-first order (``node``, numbered 1 for the root and ``2 m``,
    ``2 m + 1`` for the children of node ``m``; ``var``, the column split on or
    ``"<leaf>"``; ``cut``, the cut point :math:`s`; ``left``, for a categorical split
    the levels that go left; ``n``, its rows; ``wt``, their weight; ``risk``,
    :math:`R(t)`; ``cmpl``, :math:`g(t) / R(root)`; ``gain``, :math:`\Delta`; ``yval``,
    the forecast; and for classes one column of shares :math:`p(k \mid t)` per class);
    ``cptab``, the table of nested subtrees (``cp``, ``nsplit``, ``relerr``, ``xerr``,
    ``xstd``; the last two ``NA`` without ``fold``); ``cp``, the complexity of the
    subtree kept; ``pred``, the forecasts at ``newx`` (classes: a factor); ``type``,
    ``"class"`` or ``"reg"``; and ``mdl``, the whole tree grown at ``cp``, which
    ``predict()`` reads, in the portable form of ``lrprd()`` (which forecasts from it
    here and outside R; the form keeps the ``cp`` chosen). ``predict()`` returns the
    forecasts at the rows of ``newx`` from the subtree kept at its ``cp`` (default: the
    one chosen); ``print()`` and ``plot()`` show the subtree kept and return the object
    invisibly.

    .. rdoc end

    Notes
    -----
    Rows :math:`i` have weights :math:`w_i`, classes :math:`c_i` or numbers
    :math:`y_i`. With priors :math:`\pi_k`, losses :math:`L(k, j)` and
    :math:`f_k = \pi_k W / N_k`, a node :math:`t` has risk
    :math:`R(t) = \min_j \sum_k L(k, j) f_k N_k(t)` (classes) or
    :math:`\sum_{i \in t} w_i (y_i - \bar y(t))^2`. A split maximises
    :math:`\Delta = I(t) - I(t_L) - I(t_R)` with :math:`I` the Gini mass
    :math:`V - \sum_k V_k^2 / V`, the entropy mass
    :math:`-\sum_k V_k \log(V_k / V)` (altered priors
    :math:`\tilde\pi_k \propto \pi_k \sum_j L(k, j)`) or :math:`R(t)`.
    Cost-complexity pruning :math:`R_\alpha(T) = \sum_{leaves} R(t) +
    \alpha |T|` with node complexities computed as 'rpart' does; with
    ``fold`` the subtree of least cross-validated error (``rule = "min"``)
    or the smallest within one standard error (``"1se"``; Breiman et al.
    1984, sec. 3.4.3). References: Breiman, Friedman, Olshen and Stone
    (1984), Classification and Regression Trees, Wadsworth.


    .. rdoc begin

    From the R help page:

    **Notation**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i`, a case weight :math:`w_i \ge 0`
    (rows of weight 0 are left out) and either a class :math:`c_i \in \{1, \dots, K\}` or a
    number :math:`y_i`. A node :math:`t` is a set of rows;
    :math:`N_k(t) = \sum_{i \in t, c_i = k} w_i`, :math:`N_k` is that sum over all rows and
    :math:`W = \sum_i w_i`. The priors are :math:`\pi_k` (default :math:`N_k / W`) and the
    loss of forecasting class :math:`j` for a row of class :math:`k` is :math:`L(k, j)`
    (default 1 for :math:`j \ne k`, 0 for :math:`j = k`). Every row of class :math:`k`
    carries the factor :math:`f_k = \pi_k W / N_k`, which is 1 under the default priors.

    The class shares of a node, its risk and its forecast are

    .. math::

       \begin{aligned} p(k \mid t) &= \frac{f_k N_k(t)}{\sum_l f_l N_l(t)}, \\ R(t) &= \min_j \sum_k L(k, j) f_k N_k(t), \\ \hat c(t) &= \arg\min_j \sum_k L(k, j) f_k N_k(t) \end{aligned}

    (the lowest class on ties); with the defaults :math:`R(t)` is the weight of the
    rows of :math:`t` outside its largest class. For a numeric outcome

    .. math::

       \bar y(t) = \frac{\sum_{i \in t} w_i y_i}{\sum_{i \in t} w_i}, \qquad R(t) = \sum_{i \in t} w_i \{y_i - \bar y(t)\}^2.

    **Splits**

    A node is split on one column at the midpoint :math:`s` of two neighbouring
    distinct values of that column among its rows; rows with :math:`x_{ij} \le s` go to
    the left child :math:`t_L`, the rest to the right child :math:`t_R`, and each child
    must hold at least ``minbkt`` rows. Splits are judged with altered priors (Breiman
    et al. 1984, sec. 4.4): with :math:`L_k = \sum_j L(k, j)` and
    :math:`\tilde\pi_k = \pi_k L_k / \sum_l \pi_l L_l`, a row of class :math:`k` weighs
    :math:`v_i = w_i \tilde\pi_k W / N_k`, :math:`V_k(t)` is the sum of :math:`v_i` over the
    rows of :math:`t` in class :math:`k` and :math:`V(t) = \sum_k V_k(t)`. The impurity of
    a node is

    .. math::

       \begin{aligned} I(t) &= V(t) - \frac{\sum_k V_k(t)^2}{V(t)} && \text{(Gini)}, \\ I(t) &= -\sum_k V_k(t) \log \frac{V_k(t)}{V(t)} && \text{(entropy)}, \\ I(t) &= R(t) && \text{(numeric)}, \end{aligned}

    that is, :math:`V(t)` times the Gini index :math:`\sum_k q_k (1 - q_k)` or the entropy
    :math:`-\sum_k q_k \log q_k` of the shares :math:`q_k = V_k(t) / V(t)`. The split chosen
    has the largest gain

    .. math::

       \Delta = I(t) - I(t_L) - I(t_R),

    reported as ``gain``, and must have :math:`\Delta > 10^{-10} I(t)`; of splits whose
    gains differ by less than that, the first column and the lowest cut are kept. With
    two classes the altered priors carry the loss matrix exactly; with more, only its
    row sums enter the splits, while the whole matrix enters :math:`R(t)` and the
    forecast.

    A categorical column is split into two sets of its levels. For a numeric outcome
    the levels held by the node are ordered by their mean :math:`\bar y` and each cut of
    that order is tried, which finds the best of all divisions (Fisher 1958); for two
    classes they are ordered by the share :math:`V_2 / V` and cut likewise, again the
    best of all divisions (Breiman et al. 1984). For more than two classes every one of
    the :math:`2^{m-1} - 1` divisions of the :math:`m` levels held by the node is tried
    when :math:`m \le maxcat`; with more levels a heuristic is used, which can miss the
    best division: the levels are ordered by the share of each class in turn and every
    cut of each order is tried. A level the node does not hold when it is split, and a
    level of ``newx`` that ``x`` did not have, goes to the child that received more
    rows (the left one on ties).

    A node is left unsplit when it has fewer than ``minsplit`` rows, lies ``maxdepth``
    splits below the root, has :math:`R(t) \le cp \cdot R(root)`, or has no split as above.

    **Pruning**

    For a penalty :math:`\alpha \ge 0` the cost-complexity of a tree :math:`T` is
    :math:`R_\alpha(T) = \sum_{t \in leaves(T)} R(t) + \alpha |T|`, :math:`|T|` its number of
    splits. Each split node gets a complexity :math:`g(t)`, computed from the leaves
    upwards as 'rpart' does: with :math:`s_L, s_R` the splits and :math:`r_L, r_R` the
    summed leaf risks of its two branches,

    .. math::

       g(t) = \frac{R(t) - r_L - r_R}{s_L + s_R + 1},

    where a branch whose own complexity is below :math:`g(t)` counts as a leaf
    (:math:`s = 0`, :math:`r` its node's risk; the branch of lower complexity is tried
    first and :math:`g(t)` recomputed). A node of :math:`g(t) \le \alpha`,
    :math:`\alpha = cp \cdot R(root)`, becomes a leaf; afterwards no node keeps a
    complexity above its parent's. The subtree kept at a penalty :math:`\alpha`
    consists of the nodes all of whose ancestors have :math:`g > \alpha`; the subtrees
    are nested. ``cptab`` lists them: ``cp``, the distinct values :math:`g / R(root)` in
    decreasing order and ``cp`` itself last; ``nsplit``, the splits of the subtree kept
    at that value; ``relerr``, its :math:`\sum R(t) / R(root)`. In the weakest-link
    pruning of Breiman et al. (1984, ch. 3) the threshold of a node is
    :math:`\{R(t) - R(T_t)\} / (|leaves(T_t)| - 1)` over the branch :math:`T_t` still
    standing, recomputed after every pruning. The recursion above gives the same value
    except when a branch holds a sub-branch weaker than its parent and stronger than
    the node itself: the sub-branch is then left out of :math:`g(t)`, which comes out
    lower than the exact threshold. The tests show a tree with the same nested subtrees
    as exact weakest-link pruning and two of thirteen thresholds lower. This is the
    table 'rpart' prints, kept so that results can be compared with it.

    **Cross-validation**

    With ``fold``, row :math:`r` of ``cptab`` is judged at the penalty
    :math:`\beta_r = \sqrt{cp_{r-1} cp_r}` (:math:`\beta_1 = 10\, cp_1`), the geometric mean
    of the range over which its subtree is the best. For each fold a tree is grown on
    the other rows, of weight :math:`W_f`, with the factors :math:`f_k` of the whole
    sample and every penalty multiplied by :math:`W_f / W`; each row :math:`i` of the
    fold runs down that tree's subtree at :math:`\beta_r` to a forecast and an error
    :math:`e_{ir} = f_{c_i} L(c_i, \hat c)` or :math:`(y_i - \bar y)^2`. Then

    .. math::

       xerr_r = \frac{\sum_i w_i e_{ir}}{R(root)}, \qquad xstd_r = \frac{1}{R(root)} \sqrt{\sum_i w_i e_{ir}^2 - \frac{(\sum_i w_i e_{ir})^2}{W}}.

    ``rule = "min"`` keeps the subtree of least ``xerr`` (the first on ties); ``"1se"``
    keeps the smallest subtree whose ``xerr`` is within one ``xstd`` of that minimum
    (Breiman et al. 1984, sec. 3.4.3). ``xerr`` estimates the risk on new rows from the
    same population relative to no split; it is itself noisy (different folds give
    different choices), and ``xstd`` treats the rows as independent.

    **What is not done**

    With ``sur = 0`` (the default) missing values are refused: rows with a missing
    predictor must be dropped, imputed (see ``mipmm()``) or given an indicator column
    before the call, or ``sur`` set above 0. No splits on linear combinations of
    columns, no Poisson or survival trees.

    **Relation to rpart**

    With ``maxsurrogate = 0``, ``rpart::rpart()`` with ``method = "class"``
    (``parms = list(prior, loss, split)``) or ``"anova"``, the same ``weights``,
    ``minsplit``, ``minbucket``, ``maxdepth``, ``cp`` and ``xval`` equal to the fold of
    each row gives the same partitions, cut points, ``cptable``, ``xerror`` and
    ``xstd``, with factors too (tested). The differences: here the rows with
    :math:`x \le s` always go left, while 'rpart' puts the child of lower mean first, so
    its node numbers can be mirrored; of splits with equal gain 'rpart' may keep
    another; with the entropy and weights that are not whole numbers 'rpart' can pass
    over a split in which a class is used up on one side; and with a loss matrix that
    is not symmetric the ``xerror`` of 'rpart' 4.1 differs from the
    :math:`L(c_i, \hat c)` above (it agrees with the transposed matrix).

    The work is of order :math:`p\, n \log n` for each level of the tree and the memory of
    order :math:`n p`; with ``fold``, once more for each fold.

    **Algorithm**

    Greedy recursive partitioning: at each node every column and every split point
    between distinct values is tried, the best by the criterion kept, until the
    stopping rules; then the cost-complexity sequence of subtrees of Breiman et al.
    (1984) and the subtree of the chosen penalty (with ``fold``, the cross-validated
    one).

    **Assumptions**

    None for the tree as a fitted rule. Its error estimates assume new rows like the
    training rows; the splits are unstable and are not effects.

    **References**

    Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
    *Classification and Regression Trees*. Wadsworth, Belmont, CA.

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of the American
    Statistical Association*, 53(284), 789-798.
    `https://doi.org/10.1080/01621459.1958.10501479
    <https://doi.org/10.1080/01621459.1958.10501479>`__

    Therneau, T. M. and Atkinson, E. J. (2023). An introduction to recursive
    partitioning using the RPART routines. Vignette of the R package 'rpart'.

    .. rdoc end

    Examples
    --------
    >>> r = cartr(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4], [1.3, 0.6],
    ... [-0.2, 0.1], [0.7, -0.9]], y=["a", "b", "a", "b", "a", "b", "a", "b"], minsplit=2)
    >>> list(r)
    ['tree', 'cptab', 'cp', 'pred', 'type', 'mdl']
    """
    return jcall("cartr", x=x, y=y, w=w, prior=prior, loss=loss, crit=crit, minsplit=minsplit,
                 minbkt=minbkt, maxdepth=maxdepth, cp=cp, maxcat=maxcat, fold=fold, rule=rule,
                 newx=newx, seed=seed, sur=sur)


def rfcls(x: Any, y: Any, w: Any = None, nbag: Any = None, repl: Any = True, ntree: Any = 500,
          mtry: Any = None, minnode: Any = 1, maxcat: Any = 10, imp: Any = False,
          keep: Any = False, newx: Any = None, seed: Any = 1) -> Any:
    r"""Classification forest with bags stratified by class.

    The arguments and the result are those of R's ``rfcls()`` (see its
    help page). With ``keep=True`` the result also holds ``mdl``, the
    forest in the portable form that :func:`rfprd` forecasts from.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors, at least two rows, no missing values: a numeric matrix, or a
        data frame whose numeric columns are numbers (an ordered factor counts as the
        ranks of its levels) and whose factor, text and logical columns are categories.
    y
        The class of each row, no missing values: a factor (its levels in their order),
        or text, logical or numeric values (sorted).
    w
        ``NULL`` for equal chances, or one number per row, none negative: the chance of
        a row to be drawn into a bag, relative to the other rows of its stratum. A row
        of weight 0 is never in a bag, so every tree votes on it.
    nbag
        ``NULL`` for bags of as many rows as ``x`` has (of positive weight), drawn from
        all rows; or the rows to draw from each class, whole numbers in the order of
        the classes or named by them.
    repl
        ``TRUE`` to draw with replacement, ``FALSE`` without (a stratum then needs as
        many rows as are drawn from it). Default ``TRUE``.
    ntree
        The number of trees: one whole number, at least 1. Default ``500``.
    mtry
        The columns tried at each split: ``NULL`` for the whole part of
        :math:`\sqrt{p}`, :math:`p` the number of columns, or one whole number from 1
        to :math:`p`.
    minnode
        A node with at most this many bagged rows is not split: one whole number, at
        least 1. Default ``1``.
    maxcat
        With more than two classes, the most levels of a categorical column for which
        every division into two sets is tried (see ``cartr()``): one whole number from
        2 to 15. Default ``10``.
    imp
        ``TRUE`` to compute the importance of each column. Default ``FALSE``.
    keep
        ``TRUE`` to keep the forest in the result, for ``predict()``. Default
        ``FALSE``.
    newx
        ``NULL`` (the default) for no forecasts, or rows to forecast now: a numeric
        matrix with the columns of ``x`` (a data frame when some are categories).
    seed
        The seed of the draws: one whole number from 0 to 4294967295. The same seed and
        data give the same forest on every platform. Default ``1``.

    Returns
    -------
    An object of class ``rfcls``, a list: ``vote``, the out-of-bag vote shares (one row
    per row of ``x``, one column per class); ``class``, the out-of-bag forecasts (a
    factor); ``margin``, the margins; ``noob``, the number of trees that left each row
    out; ``conf``, the confusion table of ``class`` (true class in rows); ``err``, a
    data frame (``class``, ``cerr``, ``ferr``); ``imp``, with ``imp = TRUE`` a matrix of
    importances (one row per column of ``x``, one column per class and ``all``);
    ``pred`` and ``pvote``, with ``newx`` its forecasts (a factor) and vote shares;
    ``lev``, the classes; ``nbag``, ``ntree``, ``mtry`` as used; ``xi``, the names and
    levels of the columns; and ``mdl``, with ``keep = TRUE`` the forest in the portable
    form of ``rfprd()`` (which also forecasts from it outside R; ``frmdl()`` writes it
    as JSON); with ``prox = TRUE``, ``prox``, the :math:`n \times n` proximities; with
    ``gini = TRUE``, ``gini``, the Gini importance of each column (named); with either,
    ``inb``, the bag counts (rows by trees). ``predict()`` returns the forecasts of a
    kept forest at ``newx``; ``print()`` shows the out-of-bag table and ``plot()`` the
    histogram of the margins, both returning the object invisibly.

    .. rdoc end

    Notes
    -----
    Each of :math:`B` trees is grown to purity (or ``minnode`` rows) on a
    bag of :math:`m_k` rows drawn from class :math:`k` (``nbag``), on the
    best Gini split of ``mtry`` columns drawn at each node; a leaf votes
    for its largest class. Out-of-bag vote shares
    :math:`v_{ik} = \#\{b \in O_i : T_b(x_i) = k\} / \# O_i`, the forecast
    :math:`\arg\max_k v_{ik}` (lowest class on ties) and the margin
    :math:`v_{i c_i} - \max_{k \ne c_i} v_{ik}` (Breiman 2001). The bags
    imply the cost ratio :math:`C_1 / C_2 = (m_1 / n_1) / (m_2 / n_2)` for
    two classes (Breiman et al. 1984, sec. 4.4; Berk 2019, sec. 5.5, 7.1).
    Importance: the mean over trees of the fall in the share of out-of-bag
    rows of each class voted right when a column is shuffled among them.
    References: Breiman (2001), Machine Learning 45(1), 5-32,
    doi:10.1023/A:1010933404324.


    .. rdoc begin

    From the R help page:

    **Notation and algorithm**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i` and a class
    :math:`c_i \in \{1, \dots, K\}`; :math:`n_k` rows are of class :math:`k`. For each tree
    :math:`b = 1, \dots, B` (``ntree``):

    - A bag is drawn. With ``nbag = NULL``, :math:`n` rows from all rows (the bootstrap sample of Breiman 2001). With ``nbag``, :math:`m_k` rows from the rows of class :math:`k`, for each class. Draws are with replacement, each row of its stratum equally likely or, with ``w``, with chance :math:`w_i / \sum w` over the stratum; or without replacement (``repl = FALSE``; with ``w`` by the keys :math:`\log(u_i) / w_i`, :math:`u_i` uniform, the largest keys drawn: Efraimidis and Spirakis 2006).
    - A tree is grown on the bag, a row drawn :math:`r` times counting :math:`r` times. A node :math:`t` with class counts :math:`N_k(t)`, :math:`N(t) = \sum_k N_k(t)`, is a leaf when :math:`N(t) \le minnode` or all its rows are of one class. Otherwise ``mtry`` columns are drawn without replacement and the node is split on the column and cut that give the largest decrease of the Gini mass .. math:: \begin{aligned} \Delta &= I(t) - I(t_L) - I(t_R), \\ I(t) &= N(t) - \frac{\sum_k N_k(t)^2}{N(t)} = N(t) \sum_k q_k (1 - q_k), \\ q_k &= \frac{N_k(t)}{N(t)}, \end{aligned} over the cuts between neighbouring values of a numeric column held by the node (rows with :math:`x \le s` go left) and the divisions of the levels of a categorical column into two sets, as in ``cartr()``. A node none of whose drawn columns has a split with :math:`\Delta > 10^{-10} I(t)` is a leaf. Trees are not pruned.
    - A leaf votes for its largest class :math:`\arg\max_k N_k(t)` (the lowest class on ties).

    A numeric column with more than 256 distinct values is cut at 255 of its order
    statistics only, as in ``rfor()``; with at most 256 every cut is tried, and a
    forest of one tree on all rows without replacement and ``mtry`` equal to the number
    of columns is the unpruned tree of ``cartr()`` (tested).

    **Votes, margins and the confusion table**

    Let :math:`O_i` be the trees whose bag does not hold row :math:`i` (``noob`` is
    their number) and :math:`T_b(x)` the class tree :math:`b` votes for at :math:`x`.
    The out-of-bag vote share, the forecast and the margin (Breiman 2001) of row
    :math:`i` are

    .. math::

       \begin{aligned} v_{ik} &= \frac{\#\{b \in O_i : T_b(x_i) = k\}}{\# O_i}, \\ \hat c_i &= \arg\max_k v_{ik}, \\ m_i &= v_{i c_i} - \max_{k \ne c_i} v_{ik} \end{aligned}

    (the lowest class on ties; ``NA`` for a row in every bag). A row is forecast
    correctly exactly when :math:`m_i > 0` or it ties in favour of its class; with two
    classes :math:`m_i = 2 v_{i c_i} - 1`. For a new row the shares are taken over all
    :math:`B` trees. ``conf`` crosses the true class (rows) with :math:`\hat c_i`
    (columns), :math:`n_{kj}` rows of class :math:`k` forecast as :math:`j`; ``err``
    gives for each class the classification error :math:`1 - n_{kk} / \sum_j n_{kj}`
    (``cerr``, read along a row: how often a true :math:`k` is missed) and the
    forecasting error :math:`1 - n_{kk} / \sum_j n_{jk}` (``ferr``, read down a column: how
    often a forecast of :math:`k` is wrong), as Berk (2019, sec. 5.4) reads the table.
    Because no tree votes on a row it was grown on, the table estimates the errors on
    new rows from the same population; it carries no interval (see ``fair()`` for
    intervals on a two-class table).

    A vote share is not a probability of the class (Berk 2019, sec. 5.5): it measures
    how far the trees agree, and with stratified bags it is shifted by design. Use the
    shares and the margins as a measure of the reliability of a forecast (the histogram
    ``plot()`` draws), not as risk.

    **Costs through the bags**

    In a bag with :math:`m_k` rows of class :math:`k` the classes have the shares
    :math:`m_k / \sum_l m_l` in place of :math:`n_k / n`. Growing trees under a prior
    :math:`\pi'` with equal costs is, for two classes, growing them under the prior
    :math:`\pi` with costs :math:`C_k` of missing class :math:`k` such that
    :math:`C_1 \pi_1 : C_2 \pi_2 = \pi'_1 : \pi'_2` (Breiman et al. 1984, sec. 4.4), so the
    bags imply the relative cost

    .. math::

       \frac{C_1}{C_2} = \frac{m_1 / n_1}{m_2 / n_2}.

    This is a starting value only. What the forest delivers is read from ``conf``: the
    ratio of false negatives to false positives there should be near the ratio of their
    costs agreed for the decision, and ``nbag`` is changed until it is (Berk 2019, sec.
    7.1). Raising the share of a class in the bags lowers its classification error and
    raises that of the others (tested).

    **Importance**

    With ``imp``, for tree :math:`b` let :math:`A_{bk}` be the rows of class :math:`k`
    out of its bag, :math:`r_{bk}` the number of them the tree votes right and
    :math:`r_{bk}^{(j)}` that number after the values of column :math:`j` are shuffled
    among all the rows out of the bag. The importance of column :math:`j` for class
    :math:`k` is the mean fall in the share voted right,

    .. math::

       imp_{jk} = \frac{1}{B} \sum_{b=1}^{B} \frac{r_{bk} - r_{bk}^{(j)}}{\# A_{bk}},

    a tree with no such row adding 0; column ``all`` is the same over the rows of all
    classes. These are differences of proportions, not divided by their standard
    deviation over trees (Berk 2019, sec. 5.5.2, argues for this form; it is
    ``importance(scale = FALSE)`` of 'randomForest'). A column no tree splits on has
    importance exactly 0. The measure says how much the forecasts of this forest lean
    on a column given the others; correlated columns share their importance, and it is
    not a causal effect.

    **Proximities and Gini importance**

    With :math:`\ell_b(i)` the leaf of tree :math:`b` that row :math:`i` of ``x``
    reaches and :math:`c_{bi}` the times row :math:`i` is in tree :math:`b`'s bag, the
    proximity of rows :math:`i \ne j` is

    .. math::

       P_{ij} = \frac{\sum_b 1\{c_{bi} = c_{bj} = 0\}\, 1\{\ell_b(i) = \ell_b(j)\}}{\sum_b 1\{c_{bi} = c_{bj} = 0\}}

    over the trees that left both rows out of their bag (Breiman 2001; Berk 2016, ch.
    5; ``randomForest``'s ``oob.prox``), 0 for a pair never out together, and
    :math:`P_{ii} = 1`. Gini importance: for a split node :math:`t` with children
    :math:`t_L, t_R`, :math:`W_t` the number of bag draws that reach it (each row
    counted :math:`c_{bi}` times, as the tree was grown on them) and
    :math:`G_t = 1 - \sum_c p_{tc}^2` the Gini index of their class shares,

    .. math::

       I_j = \frac{1}{B\,W} \sum_b \sum_{t \text{ splits on } j} (W_t G_t - W_{t_L} G_{t_L} - W_{t_R} G_{t_R})

    with :math:`W` the draws of the first tree's bag. The bag counts are returned as
    ``inb`` (rows by trees). ``randomForest``'s ``MeanDecreaseGini`` is not scaled by
    :math:`W`; the ranking of columns is usually the same. Gini importance favours
    columns with many distinct values (Strobl et al. 2007); the permutation importance
    (``imp = TRUE``) does not. Proximities take :math:`O(n^2 B)` time and :math:`n^2`
    numbers of memory.

    **What is not done**

    Missing values are refused (see ``rfimp()``). No regression forest (see
    ``rfor()``), no class weights inside the Gini index: costs enter through ``nbag``,
    or through ``w``. The result depends on the order of the rows (the draws go by
    position) unless every row is in every bag. One thread; the work is of order
    ``ntree`` times ``mtry`` times :math:`m \log m` for bags of :math:`m` rows grown to
    purity, and a kept forest holds about two nodes per distinct bagged row and tree.

    **Assumptions**

    None for the forest as an algorithm. The out-of-bag error estimates the error on
    new rows drawn like the training rows; stratified bags change the implied costs and
    hence the forecasts, by design.

    **References**

    Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
    `https://doi.org/10.1023/A:1010933404324
    <https://doi.org/10.1023/A:1010933404324>`__

    Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
    *Classification and Regression Trees*. Wadsworth, Belmont, CA.

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Strobl, C., Boulesteix, A.-L., Zeileis, A. and Hothorn, T. (2007). Bias in random
    forest variable importance measures: illustrations, sources and a solution. *BMC
    Bioinformatics*, 8, 25. `https://doi.org/10.1186/1471-2105-8-25
    <https://doi.org/10.1186/1471-2105-8-25>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 5, pp. 205-258. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Efraimidis, P. S. and Spirakis, P. G. (2006). Weighted random sampling with a
    reservoir. *Information Processing Letters*, 97(5), 181-185.
    `https://doi.org/10.1016/j.ipl.2005.11.003
    <https://doi.org/10.1016/j.ipl.2005.11.003>`__

    .. rdoc end

    Examples
    --------
    >>> r = rfcls(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4], [1.3, 0.6],
    ... [-0.2, 0.1], [0.7, -0.9]], y=["a", "b", "a", "b", "a", "b", "a", "b"], ntree=10)
    >>> list(r)
    ['vote', 'class', 'margin', 'noob', 'conf', 'err', 'imp', 'pred', 'pvote', 'lev', 'nbag']
    """
    return jcall("rfcls", x=x, y=y, w=w, nbag=nbag, repl=repl, ntree=ntree, mtry=mtry,
                 minnode=minnode, maxcat=maxcat, imp=imp, keep=keep, newx=newx, seed=seed)


def sgbst(x: Any, y: Any, fam: Any = "binomial", alpha: Any = 0.5, w: Any = None,
          ntree: Any = 100, shr: Any = 0.1, nsplit: Any = 1, bag: Any = 0.5, minnode: Any = 10,
          fold: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Stochastic gradient boosting of regression trees.

    The arguments and the result are those of R's ``sgbst()`` (see its
    help page), without ``cvpath``, ``alpha`` and the stored trees.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors, at least two rows, no missing values: a numeric matrix, or a
        data frame whose numeric columns are numbers (an ordered factor counts as the
        ranks of its levels) and whose factor, text and logical columns are categories.
    y
        The outcome, one value per row, no missing values: two classes for
        ``"binomial"`` and ``"adaboost"`` (a factor, its second level the class 1; or
        text, logical or numeric values, the larger sorted value the class 1); counts
        for ``"poisson"``; numbers otherwise.
    fam
        The loss: ``"binomial"``, ``"gaussian"``, ``"poisson"``, ``"laplace"``,
        ``"quantile"``, ``"adaboost"`` or ``"multinom"`` (:math:`K \ge 2` classes:
        Friedman 2001, algorithm 6; each round grows one tree per class on
        :math:`y_{ik} - p_k(x_i)`, the softmax :math:`p_k = e^{F_k} / \sum_l e^{F_l}`, each
        leaf :math:`\frac{K - 1}{K} \sum w r / \sum w |r| (1 - |r|)` times ``shr``, the start
        :math:`F_k = \log \hat\pi_k`, the loss :math:`-\log p_{y}`; ``fit`` and the
        ``"link"`` forecasts are then matrices of the :math:`F_k`, ``"response"`` of
        the probabilities, ``"class"`` the largest; its kept model holds the :math:`K`
        tree sequences one after another, for ``lrprd()``); or ``"adam1"``, discrete
        AdaBoost.M1 (see its section). Default ``"binomial"``.
    alpha
        For ``"quantile"``, the quantile: one number strictly between 0 and 1. Default
        ``0.5``.
    w
        Case weights: ``NULL`` for 1, or one number per row, none negative, at least
        two positive.
    ntree
        The number of trees :math:`M`, or with ``fold`` the most: one whole number, at
        least 1. Default ``100``.
    shr
        The shrinkage :math:`\nu`: one positive number, or with ``fold`` several to
        choose from. Default ``0.1``.
    nsplit
        The splits of each tree (``interaction.depth`` of 'gbm'; 1 for stumps): one
        whole number from 1 to 30, or with ``fold`` several to choose from. Default
        ``1``.
    bag
        The share of the rows of positive weight drawn for each tree: one number in (0,
        1]. Default ``0.5``.
    minnode
        The fewest rows of the bag in a child: one whole number, at least 1. Default
        ``10``.
    fold
        ``NULL`` (the default) for no cross-validation: one ``shr`` and one ``nsplit``,
        ``ntree`` trees; one whole number :math:`K \ge 2` to deal the rows of positive
        weight into :math:`K` folds from ``seed``; or the fold of each row (whole
        numbers from 1).
    newx
        The rows to forecast in ``pred``: ``NULL`` for the rows of ``x``, or a matrix
        or data frame with the columns of ``x``.
    seed
        The seed of the bags and folds: one whole number from 0 to 4294967295. Default
        ``1``.

    Returns
    -------
    An object of class ``sgbst``, a list: ``f0``, :math:`F_0`; ``fit``,
    :math:`F_M(x_i)` at the rows of ``x``; ``pred``, the forecasts (``"response"``) at
    ``newx``; ``dev``, the mean training loss after each tree; ``cvtab``, with ``fold``
    a data frame (``nsplit``, ``shr``, ``ntree``, ``err``) and ``cvpath``, the matrix
    of :math:`CV(m)` (one column per setting), both ``NULL`` without; ``ntree``,
    ``shr``, ``nsplit``, as used; ``fam``, ``alpha``; ``lev``, the two classes
    (``NULL`` otherwise); ``infl``, the relative influence of each column; ``xi``, the
    names and levels of the columns; ``mdl``, the trees in the portable form of
    ``lrprd()`` (which forecasts from it here and outside R). ``predict()`` returns the
    forecasts of the first ``ntree`` trees (default: all) at ``newx``; ``print()`` and
    ``plot()`` (the loss against the number of trees) return the object invisibly.

    .. rdoc end

    Notes
    -----
    :math:`F_M(x) = F_0 + \nu \sum_{m=1}^M T_m(x)`, :math:`F_0` the
    constant of least weighted loss. Each :math:`T_m` is a weighted
    least-squares tree of the negative gradient
    :math:`r_i = -\partial \ell(y_i, F) / \partial F` on a bag of
    :math:`\lfloor bag \cdot N \rfloor` rows drawn without replacement,
    grown best first to ``nsplit`` splits by
    :math:`\Delta = W_L W_R (\bar r_L - \bar r_R)^2 / (W_L + W_R)`, each
    leaf taking one Newton step (gaussian, binomial, adaboost) or the exact
    minimiser (poisson, with -19 for a leaf without counts and
    :math:`F` kept in :math:`[-19, 19]`; the weighted median for laplace;
    the weighted :math:`\alpha`-quantile for quantile). Losses:
    :math:`(y - F)^2`, :math:`-2\{yF - \log(1 + e^F)\}`,
    :math:`-2(yF - e^F)`, :math:`|y - F|`, the check loss at
    :math:`\alpha`, :math:`e^{-(2y - 1)F}`. With ``fold`` the pair of
    ``shr`` and ``nsplit`` and the number of trees of least
    cross-validated mean loss are refitted on all rows. References:
    Friedman (2001), Annals of Statistics 29(5), 1189-1232,
    doi:10.1214/aos/1013203451; Friedman (2002), Computational Statistics
    and Data Analysis 38(4), 367-378, doi:10.1016/S0167-9473(01)00065-2.


    .. rdoc begin

    From the R help page:

    **Notation and model**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i`, an outcome :math:`y_i` and a
    case weight :math:`w_i \ge 0` (rows of weight 0 are left out of the fit and still get
    fitted values). The model is

    .. math::

       F_M(x) = F_0 + \nu \sum_{m=1}^{M} T_m(x),

    :math:`\nu` the shrinkage ``shr``, :math:`M` the number of trees ``ntree`` and
    :math:`T_m` a regression tree with at most ``nsplit`` splits. With the loss
    :math:`\ell(y, F)` of ``fam``, :math:`F` estimates the minimiser over functions of
    :math:`E\{\ell(Y, F(X))\}`:

    ``fam`` | :math:`\ell(y, F)` | :math:`F` estimates ``"gaussian"`` | :math:`(y - F)^2`
    | :math:`E(Y \mid x)` ``"binomial"`` | :math:`-2\{yF - \log(1 + e^F)\}` |
    :math:`\mathrm{logit}\, P(Y = 1 \mid x)` ``"poisson"`` | :math:`-2(yF - e^F)` |
    :math:`\log E(Y \mid x)` ``"laplace"`` | :math:`|y - F|` | the median of :math:`Y` given
    :math:`x` ``"quantile"`` | :math:`\alpha (y - F)` if :math:`y > F`, else
    :math:`(1 - \alpha)(F - y)` | the :math:`\alpha`-quantile of :math:`Y` given :math:`x`
    ``"adaboost"`` | :math:`\exp\{-(2y - 1) F\}` |
    :math:`\frac12 \mathrm{logit}\, P(Y = 1 \mid x)`

    For ``"binomial"`` and ``"adaboost"`` the second class of ``y`` is :math:`y = 1`. The
    forecast (``type = "response"``) is :math:`F` for ``"gaussian"``, ``"laplace"`` and
    ``"quantile"``, :math:`1 / (1 + e^{-F})` for ``"binomial"``, :math:`e^F` for
    ``"poisson"`` and :math:`1 / (1 + e^{-2F})` for ``"adaboost"``.

    **Algorithm**

    - :math:`F_0 = \arg\min_c \sum_i w_i \ell(y_i, c)`: the weighted mean of :math:`y` (``"gaussian"``); :math:`\log(\sum w_i y_i / \sum w_i (1 - y_i))` (``"binomial"``; half of it for ``"adaboost"``); :math:`\log(\sum w_i y_i / \sum w_i)` (``"poisson"``); the weighted median or :math:`\alpha`-quantile of :math:`y` (below).
    - For :math:`m = 1, \dots, M`: draw the bag :math:`S_m`, :math:`\lfloor bag \cdot N \rfloor` of the :math:`N` rows of positive weight without replacement, each set of that size equally likely (all rows when ``bag = 1``); compute the negative gradient .. math:: r_i = -\frac{\partial \ell(y_i, F)}{\partial F}\Big|_{F = F_{m-1}(x_i)}, taken as :math:`y_i - F`, :math:`y_i - 1 / (1 + e^{-F})`, :math:`y_i - e^F`, :math:`\mathrm{sign}(y_i - F)` (:math:`-1` at 0), :math:`\alpha` if :math:`y_i > F` else :math:`-(1 - \alpha)`, and :math:`(2y_i - 1) e^{-(2y_i - 1)F}` (the first three up to a constant factor, which changes no split).
    - Grow :math:`T_m` on :math:`S_m` by weighted least squares of :math:`r` best first: starting from the root, the leaf whose best split gives the largest decrease of :math:`\sum w_i (r_i - \bar r)^2`, .. math:: \Delta = \frac{W_L W_R}{W_L + W_R} (\bar r_L - \bar r_R)^2, :math:`W` the weight and :math:`\bar r` the weighted mean of :math:`r` in each child, is split, until the tree has ``nsplit`` splits or no leaf can be split. A split must leave at least ``minnode`` rows of the bag in each child and have :math:`\Delta > 10^{-10}` times the node's sum of squares. Numeric columns are cut at the midpoints of neighbouring distinct values when a column has at most 256 of them and at 255 of its order statistics otherwise (rows with :math:`x \le s` go left); a categorical column is split into two sets of levels ordered by their mean of :math:`r`, which finds the best of all divisions (Fisher 1958). Of equal gains the first leaf, the first column and the lowest cut are kept.
    - Each leaf :math:`R_{jm}` gets the value :math:`\gamma_{jm}` of one Newton step from :math:`F_{m-1}` over its rows in the bag: :math:`\sum w_i r_i / \sum w_i` (``"gaussian"``), :math:`\sum w_i r_i / \sum w_i p_i (1 - p_i)` (``"binomial"``, :math:`p_i = 1 / (1 + e^{-F_{m-1}(x_i)})`), :math:`\sum w_i r_i / \sum w_i e^{-(2y_i - 1)F_{m-1}(x_i)}` (``"adaboost"``); and the exact minimiser :math:`\log(\sum w_i y_i / \sum w_i e^{F_{m-1}(x_i)})` (``"poisson"``; :math:`-19` when the leaf has no count, and in any case cut back so that :math:`F_{m-1}(x_i) + \gamma` stays within :math:`[-19, 19]` at the leaf's rows), the weighted median (``"laplace"``) or :math:`\alpha`-quantile (``"quantile"``) of :math:`y_i - F_{m-1}(x_i)`. A Newton step with a zero denominator gives 0.
    - :math:`F_m(x) = F_{m-1}(x) + \nu \sum_j \gamma_{jm} 1\{x \in R_{jm}\}`.

    The weighted :math:`a`-quantile of values :math:`v` with weights :math:`w` is, for
    ``"quantile"``, the least :math:`v` whose values :math:`\le v` carry more than
    :math:`a \sum w`; for ``"laplace"`` (:math:`a = 1/2`) the least :math:`v` whose values
    carry at least half the weight, averaged with the next value when they carry
    exactly half (the median of R for equal weights). ``dev[m]`` is the weighted mean
    loss :math:`\sum_i w_i \ell(y_i, F_m(x_i)) / \sum_i w_i` over all rows of positive
    weight, in the bag or not; it falls on the rows used and says nothing of new rows.
    The work is of order :math:`M\, p\, N \log N`; the bags come from the package's own
    generator, seeded from ``seed`` and the number of the tree, so the same ``seed``
    gives the same model on every platform. One thread.

    **Choice by cross-validation**

    With ``fold``, for every pair of ``shr`` and ``nsplit`` given (all pairs), a model
    of ``ntree`` trees is grown on the rows outside each fold :math:`k` (its bags from
    another stream of the generator) and

    .. math::

       CV(m) = \frac{\sum_k \sum_{i \in k} w_i \ell(y_i, F_m^{(-k)}(x_i))}{\sum_i w_i}

    is recorded for :math:`m = 1, \dots, M`; ``cvtab`` gives for each pair the :math:`m` of
    least :math:`CV(m)` (the first on ties) and that value, and the pair and :math:`m`
    of least value overall (the first in ``cvtab`` on ties) are refitted on all rows.
    The chosen :math:`CV` is biased down as an estimate of the loss on new rows, since
    it is the least of many; judge the final model on rows not used here. Folds of
    whole numbers are dealt from ``seed`` as in ``suplrn()``.

    **Costs and classes**

    For two classes the loss counts both errors alike. Unequal costs (Berk 2019, sec.
    5.3 and 5.6) enter through ``w``: weights :math:`C_1` for the rows of class 1 and
    :math:`C_0` for those of class 0 make a missed 1 :math:`C_1 / C_0` times as costly in
    the fit, and the fitted probabilities are then those of a population with the
    classes reweighted, not of the data. Read the resulting ratio of false negatives to
    false positives off a table of ``predict(fit, x, "class")`` on rows not used for the
    fit and change the weights until it is the ratio wanted. ``type = "class"`` forecasts
    class 1 when :math:`F > 0`.

    **Discrete AdaBoost.M1 (fam = "adam1")**

    The reweighting algorithm itself (Freund and Schapire 1997; Berk 2016, ch. 6;
    Hastie, Tibshirani and Friedman 2009, ch. 10), not its exponential-loss gradient
    form above. With :math:`K \ge 2` classes, weights :math:`v_i = w_i / \sum w`; for
    :math:`m = 1, \dots, M` (``ntree``): grow a classification tree :math:`G_m` on the
    weights :math:`v` (weighted Gini, depth at most ``nsplit``, at least ``minnode``
    rows in a leaf, the leaf forecasting its class of largest weight),
    :math:`err_m = \sum_i v_i I(y_i \ne G_m(x_i))`, :math:`\alpha_m = \log((1 - err_m)/err_m)`,
    then :math:`v_i \leftarrow v_i e^{\alpha_m I(y_i \ne G_m(x_i))}`, renormalised. The
    forecast is :math:`\arg\max_k \sum_m \alpha_m I(G_m(x) = k)` (ties: the first class).
    Boosting stops early when :math:`err_m \ge 1/2` (that tree is dropped; for
    :math:`K > 2` M1 needs each tree better than one half) or :math:`err_m = 0` (that tree
    is kept with :math:`err = 10^{-10}`). No shrinkage, bagging, folds or ``alpha``;
    numeric columns only. The result has class ``adbm1``: ``alpha``, ``err``, ``votes``
    (the sum of :math:`\alpha` for each class at each row), ``class``, ``conf`` (on the
    rows fitted: optimistic), ``pred``, ``ntree``, ``depth``, ``lev``, ``xi``,
    ``trees``; ``predict()`` gives the classes or (``type = "votes"``) the votes at
    ``newx``. A test reproduces the algorithm with stumps written independently in R.

    **Relation to gbm**

    ``gbm::gbm()`` with ``distribution`` ``"gaussian"``, ``"bernoulli"``,
    ``"poisson"``, ``"laplace"``, ``list(name = "quantile", alpha =)`` or ``"adaboost"``,
    ``interaction.depth = nsplit``, ``n.minobsinnode = minnode``, ``shrinkage = shr``,
    ``bag.fraction = 1`` and the same ``weights`` gives the same :math:`F_0`, trees and
    fitted values to rounding (tested), as long as no two splits tie and each column
    has at most 256 distinct values; with ``bag < 1`` the bags differ, since 'gbm' draws
    them with R's generator. 'gbm' scales the weights to a mean of 1, so for
    ``"laplace"`` and ``"quantile"`` with weights that are not all equal its test for
    exactly half of the weight is subject to rounding and its medians can differ from
    those above. For ``"poisson"``, 'gbm' 2.3.1 gives a leaf without counts the value
    :math:`-1`, not :math:`-19`, and the fits part from that tree on. The
    ``train.error`` of 'gbm' is computed on the bag; ``dev`` here on all rows.

    **What is not done**

    Missing values are refused (no surrogate or missing-value branch). More than two
    classes need ``fam = "multinom"`` (or ``"adam1"``). No offset, no monotone
    constraints, no early stop on rows held out other than through ``fold``. The
    relative influence ``infl`` (Friedman 2001, sec. 8.1) sums the gains :math:`\Delta`
    of the splits on each column, in per cent of their total; it describes this fit,
    falls on columns with many cut points, and is not a test or a causal effect.

    **Assumptions**

    None for the fit, an algorithm defined for any data. Its forecasts assume new rows
    drawn like the training rows; the cross-validation error estimates that, with folds
    assumed independent. The trees' variable importances and partial effects are not
    causal effects.

    **References**

    Freund, Y. and Schapire, R. E. (1997). A decision-theoretic generalization of
    on-line learning and an application to boosting. *Journal of Computer and System
    Sciences*, 55(1), 119-139. `https://doi.org/10.1006/jcss.1997.1504
    <https://doi.org/10.1006/jcss.1997.1504>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 6, pp. 259-289. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Friedman, J. H. (2001). Greedy function approximation: a gradient boosting machine.
    *The Annals of Statistics*, 29(5), 1189-1232.
    `https://doi.org/10.1214/aos/1013203451 <https://doi.org/10.1214/aos/1013203451>`__

    Friedman, J. H. (2002). Stochastic gradient boosting. *Computational Statistics and
    Data Analysis*, 38(4), 367-378. `https://doi.org/10.1016/S0167-9473(01)00065-2
    <https://doi.org/10.1016/S0167-9473(01)00065-2>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan, S. (2018).
    Human decisions and machine predictions. *The Quarterly Journal of Economics*,
    133(1), 237-293. `https://doi.org/10.1093/qje/qjx032
    <https://doi.org/10.1093/qje/qjx032>`__

    Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of the American
    Statistical Association*, 53(284), 789-798.
    `https://doi.org/10.1080/01621459.1958.10501479
    <https://doi.org/10.1080/01621459.1958.10501479>`__

    Ridgeway, G. (2007). Generalized boosted models: a guide to the gbm package.
    Vignette of the R package 'gbm'.

    .. rdoc end

    Examples
    --------
    >>> r = sgbst(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4], [1.3, 0.6],
    ... [-0.2, 0.1], [0.7, -0.9]], y=[0, 1, 0, 1, 0, 1, 0, 1], ntree=5, minnode=1)
    >>> list(r)
    ['f0', 'fit', 'pred', 'dev', 'cvtab', 'cvpath', 'ntree', 'shr', 'nsplit', 'fam', 'lev',
     'infl', 'mdl']
    """
    return jcall("sgbst", x=x, y=y, fam=fam, alpha=alpha, w=w, ntree=ntree, shr=shr,
                 nsplit=nsplit, bag=bag, minnode=minnode, fold=fold, newx=newx, seed=seed)


def svmfit(x: Any, y: Any, cost: Any = 1, gamma: Any = None, cw: Any = None, w: Any = None,
           eps: Any = 0.001, maxit: Any = 1e6, newx: Any = None) -> Any:
    r"""Support vector machine with the radial kernel.

    The arguments and the result are those of R's ``svmfit()`` (see its
    help page): ``dec``, ``class``, ``pred``, ``sv``, ``coef``, ``rho``,
    ``obj``, ``iter``, ``conv`` and ``conf``, without the stored model.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or a data frame of numeric columns), at least
        two rows, no missing values. For ``print()``, an ``svmfit`` object.
    y
        The class of each row, two classes: a factor (its levels in order), or text,
        logical or numeric values (sorted).
    cost
        The bound :math:`C`: one positive number. Default ``1``.
    gamma
        The kernel's :math:`\gamma`: ``NULL`` for :math:`1/p`, or one positive number.
    cw
        ``NULL`` for 1, or one positive weight per class (named by the classes or in
        their order), multiplying the bound of its rows.
    w
        ``NULL``, or one weight per row, none negative, multiplying the bound of the
        row; rows of weight 0 are left out.
    eps
        The stopping tolerance: one positive number. Default ``0.001``.
    maxit
        The most iterations: one whole number. Default ``1e6``.
    newx
        The rows to forecast in ``pred``: ``NULL`` for the rows of ``x``, or a matrix
        with the columns of ``x``.

    Returns
    -------
    An object of class ``svmfit``, a list: ``dec``, :math:`f(x_i)`; ``class``, the
    forecasts at ``x``; ``conf``, their table against ``y`` (on the rows fitted:
    optimistic); ``pred``, the forecasts at ``newx``; ``sv``, the rows of ``x`` that
    are support vectors; ``coef``, :math:`y_i \alpha_i` at them; ``rho``; ``obj``;
    ``iter``; ``conv``; ``cost``, ``gamma``, ``cw``, ``lev``; ``xi`` and ``mdl``, what
    ``predict()`` reads: the support vectors in the portable form of ``lrprd()`` (which
    forecasts from it here and outside R). ``predict()`` returns the forecasts or
    decision values at ``newx``; ``print()`` returns the object invisibly.

    .. rdoc end

    Notes
    -----
    With :math:`y_i \in \{-1, 1\}` (1 the second class),
    :math:`K(u, v) = \exp(-\gamma \lVert u - v \rVert^2)` and bounds
    :math:`C_i = cost \cdot cw_{c(i)} w_i`, the coefficients solve
    :math:`\min_\alpha \tfrac12 \sum_{ij} \alpha_i \alpha_j y_i y_j K(x_i, x_j)
    - \sum_i \alpha_i` subject to :math:`0 \le \alpha_i \le C_i`,
    :math:`\sum_i y_i \alpha_i = 0`, by sequential minimal optimisation
    with second-order working-set selection (Fan, Chen and Lin 2005,
    JMLR 6:1889-1918), stopping when the maximal violation is below
    ``eps``. Decision value :math:`f(x) = \sum_i y_i \alpha_i K(x_i, x) - \rho`;
    the second class when :math:`f > 0`. Reference: Cortes and Vapnik
    (1995), Machine Learning 20(3), 273-297, doi:10.1007/BF00994018.


    .. rdoc begin

    From the R help page:

    **Notation, model and estimator**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i \in R^p` and a class coded
    :math:`y_i = +1` (the second class of ``y``) or :math:`-1` (the first). With the
    kernel :math:`K(u, v) = \exp(-\gamma \lVert u - v \rVert^2)` and the bounds
    :math:`C_i = cost \cdot cw_{c(i)} \cdot w_i`, the coefficients solve the dual problem

    .. math::

       \min_\alpha \frac12 \sum_{i,j} \alpha_i \alpha_j y_i y_j K(x_i, x_j) - \sum_i \alpha_i \quad \text{subject to} \quad 0 \le \alpha_i \le C_i, \quad \sum_i y_i \alpha_i = 0,

    the dual of minimising
    :math:`\frac12 \lVert f \rVert^2_K + \sum_i C_i \max(0, 1 - y_i f(x_i))` (the hinge loss). The
    decision value is

    .. math::

       f(x) = \sum_i y_i \alpha_i K(x_i, x) - \rho,

    and the forecast is the second class when :math:`f(x) > 0`. With
    :math:`G_i = y_i \sum_j y_j \alpha_j K(x_i, x_j) - 1`, :math:`\rho` is the mean of
    :math:`y_i G_i` over the rows with :math:`0 < \alpha_i < C_i`, or, when there is none,
    the middle of the interval the other rows allow. ``obj`` is the dual objective at
    the solution.

    **Algorithm**

    Sequential minimal optimisation: from :math:`\alpha = 0`, each iteration picks
    :math:`i`, the row of largest :math:`-y_i G_i` among those whose :math:`\alpha_i`
    may move up in :math:`y_i \alpha_i`, and :math:`j`, among those that may move down
    with :math:`b_{ij} = -y_i G_i + y_j G_j > 0`, the row minimising
    :math:`-b_{ij}^2 / (2 - 2K(x_i, x_j))` (the second-order choice of Fan, Chen and Lin
    2005); the two coefficients are moved to the optimum of the problem in them alone,
    clipped to the box. It stops when :math:`\max_{up} -y_i G_i + \max_{low} y_j G_j < eps`,
    the criterion of LIBSVM, or after ``maxit`` iterations (with a warning). Kernel
    values are recomputed when needed: each iteration costs :math:`O(n p)`. One thread;
    nothing random.

    **Costs, assumptions and what is not done**

    A larger bound for a class makes its errors dearer in the hinge loss:
    ``cw = c(none = 1, fail = 5)`` is the usual way to make a missed failure five times as
    costly. The decision value is not a probability (no Platt scaling here) and its
    size is not a measure of risk. The columns are not scaled: put them on comparable
    scales first when they are not (the kernel uses squared distances). Two classes
    only; numeric columns only; no regression or one-class machines, no other kernels,
    no kernel cache (memory O(n p), time grows with :math:`n^2` and more).

    **Relation to e1071**

    ``e1071::svm(x, y, scale = FALSE, kernel = "radial", gamma =, cost =, class.weights = cw, tolerance = eps)``
    solves the same problem (LIBSVM); the decision values, ``rho`` and the support
    vectors agree to about the tolerance (tested at ``eps = 1e-8``: :math:`10^{-6}`).
    'e1071' scales the columns by default; here they are used as given.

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

    Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification models for
    recidivism prediction. *Journal of the Royal Statistical Society: Series A*,
    180(3), 689-722. `https://doi.org/10.1111/rssa.12227
    <https://doi.org/10.1111/rssa.12227>`__

    .. rdoc end

    Examples
    --------
    >>> r = svmfit(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4],
    ... [1.3, 0.6], [-0.2, 0.1], [0.7, -0.9]], y=["a", "b", "a", "b", "a", "b", "a", "b"])
    >>> list(r)
    ['dec', 'class', 'pred', 'sv', 'coef', 'rho', 'obj', 'iter', 'conv', 'conf', 'mdl']
    """
    return jcall("svmfit", x=x, y=y, cost=cost, gamma=gamma, cw=cw, w=w, eps=eps, maxit=maxit,
                 newx=newx)


def mlpfit(x: Any, y: Any, size: Any = 2, fam: Any = "gaussian", decay: Any = 0, w: Any = None,
           wts: Any = None, rang: Any = 0.7, maxit: Any = 100, abstol: Any = 1e-4,
           reltol: Any = 1e-8, newx: Any = None, seed: Any = 1, finish: Any = "bfgs") -> Any:
    r"""Perceptron of one hidden layer.

    The arguments and the result are those of R's ``mlpfit()`` (see its
    help page): ``fit``, ``pred``, ``wts``, ``value``, ``iter`` and
    ``conv``.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or a data frame of numeric columns), no
        missing values.
    y
        The outcome: numbers for ``"gaussian"``; two classes for ``"binomial"`` (a
        factor, its second level the class 1; or values, sorted).
    size
        The hidden units :math:`h`: one whole number from 1 to 1000. Default ``2``.
    fam
        ``"gaussian"`` or ``"binomial"``. Default ``"gaussian"``.
    decay
        The decay :math:`\lambda \ge 0`. Default ``0``.
    w
        ``NULL`` for 1, or one weight per row, none negative.
    wts
        ``NULL`` (the default) for uniform starting weights drawn with ``rang`` and
        ``seed``, or the :math:`h(p + 2) + 1` starting weights.
    rang
        The half-width of the uniform starting weights. Default ``0.7``.
    maxit
        The most iterations of BFGS: one whole number (0: none). Default ``100``.
    abstol
        The stopping tolerances, as in ``optim()``. Defaults ``abstol = 1e-04``,
        ``reltol = 1e-08``.
    reltol
        The stopping tolerances, as in ``optim()``. Defaults ``abstol = 1e-04``,
        ``reltol = 1e-08``.
    newx
        The rows to forecast in ``pred``: ``NULL`` for the rows of ``x``, or a matrix
        with the columns of ``x``.
    seed
        The seed of the starting weights: one whole number from 0 to 4294967295.
        Default ``1``.
    finish
        ``"bfgs"`` (the default): the weights where BFGS stops, as 'nnet' gives them;
        or ``"newton"``: Newton steps after BFGS to the minimum, the same on every
        platform to rounding (see The finish).

    Returns
    -------
    An object of class ``mlpfit``, a list: ``fit``, :math:`\hat f(x_i)`; ``pred``,
    :math:`\hat f` at ``newx``; ``wts``, the weights; ``value``, :math:`E(\hat\theta)`;
    ``iter`` (of BFGS); ``conv``; ``finish``, the finish of the weights returned
    (``"bfgs"`` when the Newton finish was asked and not applied); ``notes``, why it
    was not (``character(0)`` otherwise); ``size``, ``fam``, ``decay``, ``lev`` (the
    two classes or ``NULL``), ``xi`` and ``mdl``, the network in the portable form of
    ``lrprd()`` (which forecasts from it here and outside R). ``predict()`` returns the
    forecasts at ``newx``; ``print()`` returns the object invisibly.

    .. rdoc end

    Notes
    -----
    :math:`\eta(x) = c_0 + \sum_u c_u \sigma(b_u + a_u^\top x)`, output
    :math:`\eta` (gaussian) or :math:`\sigma(\eta)` (binomial),
    :math:`\sigma` the logistic function; the weights minimise
    :math:`\sum_i w_i (y_i - \hat f_i)^2 + \lambda \lVert\theta\rVert^2` or
    :math:`-\sum_i w_i \{y_i \log \hat f_i + (1 - y_i) \log(1 - \hat f_i)\}
    + \lambda \lVert\theta\rVert^2` by the BFGS method of R's ``optim()``
    (``vmmin``, Nash 1990) from the starting weights (``wts``, or uniform
    on :math:`[-rang, rang]` from ``seed``). A local minimum; the same as
    ``nnet::nnet`` from the same start.


    .. rdoc begin

    From the R help page:

    **Notation and model**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i \in R^p`, an outcome :math:`y_i`
    (0/1 for two classes: 1 the second class) and a weight :math:`w_i \ge 0`. With
    :math:`h` hidden units (``size``) and :math:`\sigma(a) = 1 / (1 + e^{-a})`,

    .. math::

       z_u(x) = \sigma\Big(b_u + \sum_{j=1}^p a_{uj} x_j\Big), \qquad \eta(x) = c_0 + \sum_{u=1}^h c_u z_u(x),

    and the output is :math:`\hat f(x) = \eta(x)` (``"gaussian"``) or
    :math:`\sigma(\eta(x))` (``"binomial"``, an estimate of :math:`P(y = 1 \mid x)`). The
    weights :math:`\theta`, :math:`h(p + 2) + 1` of them, are stored as 'nnet' stores them:
    :math:`b_1, a_{11}, \dots, a_{1p}, b_2, \dots, a_{hp}, c_0, c_1, \dots, c_h`.

    **Estimator and algorithm**

    :math:`\hat\theta` is a local minimum, reached from the starting weights, of

    .. math::

       \begin{aligned} E(\theta) &= \sum_i w_i \{y_i - \hat f(x_i)\}^2 + \lambda \lVert \theta \rVert^2 \quad \text{or} \\ E(\theta) &= -\sum_i w_i \{y_i \log \hat f(x_i) + (1 - y_i) \log(1 - \hat f(x_i))\} + \lambda \lVert \theta \rVert^2, \end{aligned}

    :math:`\lambda` the ``decay`` (every weight, biases included). The gradient is
    computed exactly by back-propagation and :math:`E` minimised by the variable-metric
    method of ``optim(method = "BFGS")`` (Nash 1990, the ``vmmin`` routine, ported line
    by line): line searches by step halving to a fifth with acceptance at
    :math:`10^{-4}` of the predicted decrease, the inverse Hessian reset to the
    identity when an update fails. It stops when :math:`E \le` ``abstol``, when the
    change of :math:`E` is at most ``reltol`` :math:`(|E| +```reltol``:math:`)`, or
    after ``maxit`` iterations (``conv = FALSE``, with a warning). The starting weights
    are ``wts``, or uniform on :math:`[-rang, rang]` from the package's generator seeded
    by ``seed``.

    **The finish**

    BFGS stops where :math:`E` stops falling by ``reltol``, not at the minimum: the
    weights it returns are those of its path, and the path turns on the last digits of
    :math:`\exp` and :math:`\log`, which differ between C libraries (FreeBSD's moved a
    fitted value of the test case by :math:`1.5 \times 10^{-4}` relative).
    ``finish = "bfgs"`` (the default) returns them as they are, which reproduces 'nnet'.
    ``finish = "newton"`` then takes Newton steps to the stationary point
    :math:`\nabla E(\theta) = 0` nearest the BFGS weights:

    - at :math:`\theta`, the gradient :math:`g = \nabla E(\theta)` by back-propagation and the Hessian :math:`H` from central differences of it, :math:`H_{\cdot j} = \{g(\theta + \delta_j e_j) - g(\theta - \delta_j e_j)\} / (2 \delta_j)`, :math:`\delta_j = \epsilon^{1/3} \max(|\theta_j|, 1)`, :math:`\epsilon` the machine epsilon, made symmetric;
    - the Cholesky factor of :math:`H`; if there is none (:math:`H` not positive definite: :math:`E` has no minimum there), the BFGS weights are kept;
    - the step :math:`d = -H^{-1} g`, taken unless :math:`E(\theta + d) > E(\theta)(1 + 8\epsilon)`;
    - stop when no weight moved by more than :math:`4\epsilon |\theta_j|`, when the step is at least half as long (largest :math:`|d_j|`) as the one before (what is left is rounding), or after 50 steps.

    The result is kept when its :math:`E` is at most that of BFGS or, where BFGS
    stopped within rounding of the minimum, equal to it within :math:`8\epsilon |E|`
    with a smaller largest :math:`|g_j|`; otherwise, or when BFGS did not converge, or
    above 2000 weights, the BFGS weights are returned with the reason in ``notes``.
    Since the end point solves :math:`\nabla E = 0` and does not depend on the path, the
    weights agree across platforms to rounding (to :math:`10^{-13}` relative, fitted
    values to :math:`10^{-12}`, over the builds measured for the tests) and differ from
    those of 'nnet' by what BFGS left (:math:`3 \times 10^{-4}` in the weights of the
    test case). Each step costs :math:`2 h(p + 2) + 3` gradients.

    **Assumptions and what is not done**

    :math:`E` has many local minima: different starts give different networks, and the
    result is the minimum reached, not the global one; try several seeds and compare
    ``value``. The columns are not scaled: put them on comparable scales first. No
    standard errors (the weights are not identified: hidden units can be permuted), no
    softmax for more than two classes, no skip-layer connections, no multiple layers.

    **Relation to nnet**

    ``nnet::nnet(x, y, size, Wts = wts, decay, linout = TRUE)`` (or ``entropy = TRUE`` for 0/1
    ``y``), ``weights = w``, ``maxit``, ``abstol``, ``reltol`` gives the same weights and
    objective to about :math:`10^{-11}` (tested): the same objective, gradient and
    minimiser. The default starts differ ('nnet' draws them with R's generator and
    ``rang = 0.7``).

    **References**

    Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*. Cambridge
    University Press, Cambridge. `https://doi.org/10.1017/cbo9780511812651
    <https://doi.org/10.1017/cbo9780511812651>`__

    Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics with S*, 4th
    ed. Springer, New York. `https://doi.org/10.1007/978-0-387-21706-2
    <https://doi.org/10.1007/978-0-387-21706-2>`__

    Nash, J. C. (1990). *Compact Numerical Methods for Computers*, 2nd ed. Adam Hilger,
    Bristol.

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    .. rdoc end

    Examples
    --------
    >>> r = mlpfit(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4],
    ... [1.3, 0.6], [-0.2, 0.1], [0.7, -0.9]], y=[1.1, 0.2, -0.4, 0.9, -1.0, 1.5, 0.0,
    ... 0.3], decay=0.1)
    >>> list(r)
    ['fit', 'pred', 'wts', 'value', 'iter', 'conv', 'finish', 'notes', 'mdl']
    """
    return jcall("mlpfit", x=x, y=y, size=size, fam=fam, decay=decay, w=w, wts=wts, rang=rang,
                 maxit=maxit, abstol=abstol, reltol=reltol, newx=newx, seed=seed, finish=finish)


def bartfx(x: Any, y: Any, fam: Any = "gaussian", w: Any = None, ntree: Any = 200,
           ndpost: Any = 1000, nskip: Any = 100, base: Any = 0.95, power: Any = 2, k: Any = 2,
           nu: Any = 3, q: Any = 0.9, sigest: Any = None, numcut: Any = 100, level: Any = 0.95,
           newx: Any = None, seed: Any = 1, moves: Any = "bd") -> Any:
    r"""Bayesian additive regression trees.

    The arguments and the result are those of R's ``bartfx()`` (see its
    help page): ``fit``, ``pred``, ``sigma``, ``acc`` and ``off``, without
    the draws.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or a data frame of numeric columns), at least
        two rows, no missing values, for ``bartfx()``.
    y
        The outcome: numbers (``"gaussian"``), two classes (``"binomial"``: a factor,
        its second level the class 1; or values, sorted) or two or more classes
        (``"multinom"``, levels in the order of a factor's levels, else sorted).
    fam
        ``"gaussian"`` or ``"binomial"``. Default ``"gaussian"``.
    w
        ``NULL`` for 1, or one weight per row, none negative.
    ntree
        The trees :math:`m`. Default ``200``.
    ndpost
        The iterations kept and dropped first. Defaults ``ndpost = 1000``, ``nskip = 100``.
    nskip
        The iterations kept and dropped first. Defaults ``ndpost = 1000``, ``nskip = 100``.
    base
        The split probability :math:`base (1 + d)^{-power}`: ``base`` strictly between 0
        and 1, ``power`` at least 0. Defaults ``base = 0.95``, ``power = 2``.
    power
        The split probability :math:`base (1 + d)^{-power}`: ``base`` strictly between 0
        and 1, ``power`` at least 0. Defaults ``base = 0.95``, ``power = 2``.
    k
        The prior scale of the leaf values: one positive number. Default ``2``.
    nu
        The prior of :math:`\sigma^2`: degrees of freedom and the quantile at
        ``sigest`` (numeric outcome only). Defaults ``nu = 3``, ``q = 0.9``.
    q
        The prior of :math:`\sigma^2`: degrees of freedom and the quantile at
        ``sigest`` (numeric outcome only). Defaults ``nu = 3``, ``q = 0.9``.
    sigest
        :math:`\hat\sigma`: ``NULL`` (the default) for the standard deviation of ``y``,
        or one positive number (numeric outcome only; ignored for classes).
    numcut
        The most cut points of a column. Default ``100``.
    level
        The probability of the intervals. Default ``0.95``.
    newx
        ``NULL`` (the default) for no forecasts, or rows to forecast: a matrix with the
        columns of ``x``, for ``bartfx()``.
    seed
        The seed of the chain: one whole number from 0 to 4294967295. Default ``1``.
    moves
        ``"bd"`` (birth and death proposals only) or ``"all"``: also change
        (probability 0.4) and swap (0.1) proposals, birth or death otherwise (Chipman,
        George and McCulloch 1998). Default ``"bd"``.

    Returns
    -------
    An object of class ``bartfx``, a list: ``fit`` and (with ``newx``) ``pred``, data
    frames (``est``, ``sd``, ``lo``, ``hi``) for the rows of ``x`` and ``newx``;
    ``dtr``, ``dte``, the kept draws (one row per draw); ``sigma``, the draws of
    :math:`\sigma` (numeric outcome); ``acc``, the share of accepted proposals;
    ``off``, :math:`c`; ``fam``, ``lev``, ``ntree``, ``ndpost``, ``level``, ``moves``;
    ``varcount``, the splits on each column in each kept draw, and ``vip``, the
    variable inclusion proportions (each column's share of the splits, averaged over
    the draws; Bleich, Kapelner, George and Jensen 2014); with ``keep = TRUE``, ``keep``,
    the data and settings. With ``fam = "multinom"``: ``fit``, ``pred``, ``dtr`` and
    ``dte`` are lists by class (of the class probabilities); ``prob``, the posterior
    mean probabilities of the rows of ``x``; ``class``, the class of the largest;
    ``off`` and ``acc`` of the :math:`K - 1` binary fits (``acc`` their mean); with
    ``keep = TRUE``, ``sub``, those fits. ``predict()`` returns the summaries (a data
    frame, or a list by class) or the draws at ``newx``. ``print()`` returns the object
    invisibly.

    .. rdoc end

    Notes
    -----
    :math:`f(x) = c + \sum_{t=1}^m g(x; T_t, M_t)`; numeric
    :math:`y = f(x) + \epsilon`, :math:`\epsilon \sim N(0, \sigma^2 / w)`
    (on :math:`y` scaled to :math:`[-1/2, 1/2]`), or
    :math:`P(y = 1) = \Phi(f(x))`. Prior: split probability
    :math:`base (1 + d)^{-power}`, leaf values :math:`N(0, \tau^2)`,
    :math:`\tau = 0.5 / (k \sqrt m)` (numeric) or :math:`3 / (k \sqrt m)`,
    :math:`\sigma^2 \sim \nu\lambda / \chi^2_\nu` with
    :math:`P(\sigma < sigest) = q`. Bayesian backfitting with birth and
    death proposals (leaf values integrated out), then the leaf values,
    :math:`\sigma^2` or the probit latent values; ``fit`` and ``pred``
    give the mean, sd and type-7 quantile interval of the kept draws.
    Reference: Chipman, George and McCulloch (2010), Annals of Applied
    Statistics 4(1), 266-298, doi:10.1214/09-AOAS285.


    .. rdoc begin

    From the R help page:

    **Several classes**

    With ``fam = "multinom"`` and classes :math:`1, \dots, K` (in the order of ``y``'s
    levels) the model is the continuation-ratio probit model
    :math:`P(y = k \mid y \ge k, x) = \Phi(f_k(x))`, :math:`k < K`, with independent BART priors
    on :math:`f_1, \dots, f_{K-1}`. Its likelihood is the product of :math:`K - 1` binary
    likelihoods, the :math:`k`-th over the rows with :math:`y \ge k`, so the posterior is
    that of :math:`K - 1` independent binary BART fits (as ``BART::mbart()`` does), run
    with seeds ``seed``, ``seed + 1``, .... Draw :math:`d` of the class probabilities is

    .. math::

       p_k = q_k \prod_{j < k} (1 - q_j), \quad p_K = \prod_{j < K} (1 - q_j)

    with :math:`q_j` draw :math:`d` of :math:`\Phi(f_j(x))`; the summaries are those of
    these draws, and ``class`` the class of largest posterior mean probability. The
    order of the classes matters (it is part of the model); a different order is a
    different prior.

    **Setting, notation, model and prior**

    Rows :math:`i = 1, \dots, n` have predictors :math:`x_i`, an outcome :math:`y_i` and a
    weight :math:`w_i > 0`. Numeric outcome: :math:`y_i = f(x_i) + \epsilon_i`,
    :math:`\epsilon_i \sim N(0, \sigma^2 / w_i)`; classes: :math:`P(y_i = 1) = \Phi(f(x_i))`,
    through latent :math:`z_i \sim N(f(x_i), 1 / w_i)` with :math:`y_i = 1\{z_i > 0\}` (Albert
    and Chib 1993). Here :math:`f(x) = c + \sum_{t=1}^m g(x; T_t, M_t)`, :math:`m` = ``ntree``
    trees :math:`T_t` with leaf values :math:`M_t`. Numeric outcomes are first mapped
    to :math:`[-1/2, 1/2]` by :math:`y^* = (y - y_{min}) / (y_{max} - y_{min}) - 1/2` and
    :math:`c = 0`; for classes :math:`c = \Phi^{-1}(\bar y)`, :math:`\bar y` the weighted
    share of class 1. Prior: a node at depth :math:`d` splits with probability
    :math:`base (1 + d)^{-power}` when some cut is open to it (else none); the column is
    uniform among those with an open cut and the cut uniform among its open cuts (a cut
    is open when it lies inside the range the ancestors leave); leaf values
    :math:`\mu \sim N(0, \tau^2)` with :math:`\tau = 0.5 / (k \sqrt m)` (numeric, scaled) or
    :math:`3 / (k \sqrt m)` (classes); :math:`\sigma^2 \sim \nu \lambda / \chi^2_\nu` with
    :math:`\lambda` such that :math:`P(\sigma < \hat\sigma) = q`, :math:`\hat\sigma` =
    ``sigest`` (default: the standard deviation of :math:`y`). The cuts of a column are
    the midpoints of its distinct values when there are at most ``numcut`` + 1 of them,
    else ``numcut`` points evenly spaced over its range; rows with :math:`x \le` cut go
    left.

    **Algorithm**

    Each iteration visits the trees in turn: with :math:`r_i` the residual of
    :math:`y^*_i` (or :math:`z_i - c`) on the other trees, a birth (probability 1 for a
    tree of one leaf, else 1/2, when some leaf can split) or a death at a node whose
    children are both leaves is proposed and accepted by Metropolis-Hastings with the
    leaf values integrated out: a leaf with :math:`W = \sum w_i` and :math:`S = \sum w_i r_i`
    contributes

    .. math::

       \frac12 \log \frac{\sigma^2}{\sigma^2 + \tau^2 W} + \frac{\tau^2 S^2}{2 \sigma^2 (\sigma^2 + \tau^2 W)}

    to the log likelihood (a birth whose child would hold no row is rejected); then
    every leaf value is drawn from
    :math:`N(\frac{S / \sigma^2}{W / \sigma^2 + 1 / \tau^2}, \frac{1}{W / \sigma^2 + 1 / \tau^2})`.
    Then :math:`\sigma^2` is drawn from its inverse gamma full conditional, shape
    :math:`(\nu + n) / 2`, rate :math:`(\nu \lambda + \sum w_i (y^*_i - f_i)^2) / 2` (numeric), or
    the :math:`z_i` from their truncated normal full conditionals (classes; by
    rejection, Robert 1995). The first ``nskip`` iterations are dropped and the next
    ``ndpost`` kept; draws come from the package's generator, so the same ``seed``
    gives the same chain everywhere. Work: of order :math:`n\, m` per iteration times
    the depth of the trees; memory for the kept draws, ``ndpost`` by :math:`n` and by
    the rows of ``newx``.

    **Summaries, assumptions and what is not done**

    ``est``, ``sd``, ``lo`` and ``hi`` are the mean, standard deviation and the
    equal-tailed quantiles (type 7) at ``level`` of the kept draws of :math:`f(x)`
    (numeric, original scale) or :math:`\Phi(f(x))` (classes). They are Monte Carlo
    estimates of posterior quantities: run longer chains, or several seeds, to judge
    their error; no convergence diagnostic is computed. The intervals are credible
    intervals under the prior above; with few trees, or ``power`` small, the prior
    matters. Prediction at new rows after the fit: with ``keep = TRUE`` the data and
    settings are kept, and ``predict()`` runs the same chain again (same seed) with the
    new rows; the chain does not depend on ``newx`` (cut points come from ``x``, and
    forecasting draws nothing), so the draws at the new rows are exactly those that
    stored trees would give, at the cost of a second run. Tested: with one tree that
    cannot split the chain reproduces the exact posterior mean of the conjugate model
    (numeric and probit); with no information in the data the trees follow the prior.
    With ``moves = "all"`` a change proposal draws an internal node uniformly and a new
    rule from the columns and cuts open to it; a swap exchanges the rules of an
    internal node and an internal child; each is accepted by Metropolis-Hastings with
    the integrated likelihood of the leaves and the prior of the rules below the node
    (a rule out of its range, or an empty leaf, rejects), so the chain keeps the same
    posterior and mixes better among the split variables. Not done: no stored trees
    (``predict()`` reruns the chain), no variable selection prior, no missing values,
    numeric columns only. The defaults are those of Chipman et al. (2010) except
    ``sigest``, whose default in 'BART' and 'dbarts' is the residual standard deviation
    of a linear regression; the results have not been compared with those packages.

    **References**

    Chipman, H. A., George, E. I. and McCulloch, R. E. (1998). Bayesian CART model
    search. *Journal of the American Statistical Association*, 93(443), 935-948.
    `https://doi.org/10.1080/01621459.1998.10473750
    <https://doi.org/10.1080/01621459.1998.10473750>`__

    Bleich, J., Kapelner, A., George, E. I. and Jensen, S. T. (2014). Variable
    selection for BART: an application to gene regulation. *The Annals of Applied
    Statistics*, 8(3), 1750-1781. `https://doi.org/10.1214/14-AOAS755
    <https://doi.org/10.1214/14-AOAS755>`__

    Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART: Bayesian additive
    regression trees. *The Annals of Applied Statistics*, 4(1), 266-298.
    `https://doi.org/10.1214/09-AOAS285 <https://doi.org/10.1214/09-AOAS285>`__

    Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and polychotomous
    response data. *Journal of the American Statistical Association*, 88(422), 669-679.
    `https://doi.org/10.1080/01621459.1993.10476321
    <https://doi.org/10.1080/01621459.1993.10476321>`__

    Robert, C. P. (1995). Simulation of truncated normal variables. *Statistics and
    Computing*, 5(2), 121-125. `https://doi.org/10.1007/BF00143942
    <https://doi.org/10.1007/BF00143942>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer, Cham. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    .. rdoc end

    Examples
    --------
    >>> r = bartfx(x=[[0.1, 1.2], [0.4, -0.3], [-1.1, 0.8], [0.9, 0.2], [-0.5, -1.4],
    ... [1.3, 0.6], [-0.2, 0.1], [0.7, -0.9]], y=[1.1, 0.2, -0.4, 0.9, -1.0, 1.5, 0.0,
    ... 0.3], ntree=5, ndpost=20, nskip=10)
    >>> list(r)
    ['fit', 'pred', 'sigma', 'acc', 'off', 'moves', 'varcount', 'vip']
    """
    return jcall("bartfx", x=x, y=y, fam=fam, w=w, ntree=ntree, ndpost=ndpost, nskip=nskip,
                 base=base, power=power, k=k, nu=nu, q=q, sigest=sigest, numcut=numcut,
                 level=level, newx=newx, seed=seed, moves=moves)
