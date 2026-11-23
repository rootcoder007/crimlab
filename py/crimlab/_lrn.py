# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""The tree learners through clab_jrun() (cli/jlrn.inc): cartr(), rfcls()
and sgbst().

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
          newx: Any = None, seed: Any = 1) -> Any:
    r"""Classification and regression tree.

    The arguments and the result are those of R's ``cartr()`` (see its
    help page), without the columns ``left``, ``cmpl`` and ``gain`` of
    ``tree`` and without the stored model. Text ``y`` gives classes,
    numbers a regression tree.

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
    """
    return jcall("cartr", x=x, y=y, w=w, prior=prior, loss=loss, crit=crit, minsplit=minsplit,
                 minbkt=minbkt, maxdepth=maxdepth, cp=cp, maxcat=maxcat, fold=fold, rule=rule,
                 newx=newx, seed=seed)


def rfcls(x: Any, y: Any, w: Any = None, nbag: Any = None, repl: Any = True, ntree: Any = 500,
          mtry: Any = None, minnode: Any = 1, maxcat: Any = 10, imp: Any = False,
          keep: Any = False, newx: Any = None, seed: Any = 1) -> Any:
    r"""Classification forest with bags stratified by class.

    The arguments and the result are those of R's ``rfcls()`` (see its
    help page), without the stored forest (``keep`` is accepted and has no
    effect here).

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
    """
    return jcall("rfcls", x=x, y=y, w=w, nbag=nbag, repl=repl, ntree=ntree, mtry=mtry,
                 minnode=minnode, maxcat=maxcat, imp=imp, keep=keep, newx=newx, seed=seed)


def sgbst(x: Any, y: Any, fam: Any = "binomial", alpha: Any = 0.5, w: Any = None,
          ntree: Any = 100, shr: Any = 0.1, nsplit: Any = 1, bag: Any = 0.5, minnode: Any = 10,
          fold: Any = None, newx: Any = None, seed: Any = 1) -> Any:
    r"""Stochastic gradient boosting of regression trees.

    The arguments and the result are those of R's ``sgbst()`` (see its
    help page), without ``cvpath``, ``alpha`` and the stored trees.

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
    """
    return jcall("sgbst", x=x, y=y, fam=fam, alpha=alpha, w=w, ntree=ntree, shr=shr,
                 nsplit=nsplit, bag=bag, minnode=minnode, fold=fold, newx=newx, seed=seed)
