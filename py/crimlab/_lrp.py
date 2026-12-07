# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Forecasts from a kept learner: lrprd()."""

from typing import Any

from ._j import jcall


def lrprd(mdl: Any, newx: Any, type: Any = None) -> Any:  # noqa: A002
    r"""Forecasts from the model of ``cartr``, ``sgbst``, ``svmfit``, ``mlpfit``, ``poltr`` or ``ctrhon``.

    The arguments and the result are those of R's ``lrprd()`` (see its help
    page). ``mdl`` is the ``mdl`` of the learner's result (a dict), or the
    same model written by R's ``lrmdl()`` and read with :func:`json.loads`:
    the portable form "crimlab model", version 1. ``json.dumps`` and
    ``json.loads`` keep its numbers exactly, so a model saved and read back
    forecasts the same to the last bit, in every language. A kept forest
    ("crimlab forest") is passed to :func:`rfprd`. ``type`` is ``None``
    (the learner's default) or the ``type`` of its ``predict()``: cartr
    ``"class"``, ``"prob"``, ``"node"``; sgbst ``"response"``, ``"link"``,
    ``"class"``; svmfit ``"class"``, ``"dec"``; mlpfit ``"response"``,
    ``"class"``; none for poltr and ctrhon.


    .. rdoc begin

    Returns
    -------
    ``lrprd()``: a list with ``pred``, the forecasts (one value per row, or for
    ``type = "prob"`` a matrix with one column per class), and for a model with classes
    ``lev``, the classes; for a forest, the result of ``rfprd()``. ``lrmdl()`` writing:
    the JSON text (invisibly the file, with ``file``); reading: for ``cartr()``,
    ``sgbst()``, ``svmfit()``, ``mlpfit()``, ``poltr()`` and ``ctrhon()`` a result of
    the learner's class holding ``mdl`` and what its ``predict()`` method reads; for a
    forest of ``rfor()`` or ``rfcls()`` the forest, as ``frmdl()`` reads it; for the
    other kinds (``rsfor()``, ``xgbst()``, ``dnnfit()``, ``svmkr()``, ``ldafit()``,
    ``knnfit()``, ``nbfit()``, ``qrfor()``, ``gamfit()``) the model itself, a list with
    ``fmt`` (``"crimlab model"``), ``kind`` and the fitted values that ``lrprd()``
    reads.

    .. rdoc end

    Notes
    -----
    Trees (cartr, poltr, ctrhon, and each tree of sgbst) send a row left at
    a split on column :math:`j` with cut point :math:`c` when
    :math:`x_j \le c` (a split of cartr or sgbst on categories by the set
    of levels it sends left); cartr stops at a node of complexity at most
    the ``cp`` kept and gives its mean, class, class shares or number. The
    boosting forecast is :math:`F_M(x) = F_0 + \sum_m v_{\ell_m(x)}` (the
    shrinkage in the leaf values), on the response scale
    :math:`1/(1+e^{-F})` (binomial), :math:`e^F` (poisson) or
    :math:`1/(1+e^{-2F})` (adaboost). The support vector machine gives
    :math:`f(x) = \sum_s \beta_s \exp(-\gamma \lVert x_s - x \rVert^2) -
    \rho` and the second class where :math:`f(x) > 0`; the perceptron
    :math:`c_0 + \sum_u c_u \sigma(b_u + a_u^\top x)` (gaussian) or its
    logistic transform (binomial). Every field of the model is checked
    before it is used, in the words of R; a malformed model is refused.
    Nothing is refitted.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    The model of a learner fitted to :math:`n` rows of :math:`p` predictors
    :math:`x = (x_1, \dots, x_p)` is a function :math:`\hat f` of a new row alone; nothing
    of the training rows other than what :math:`\hat f` needs is kept. The six forms,
    with the quantities of the learners' help pages:

    - ``cartr()``: a binary tree, node :math:`k` (from 0, depth-first, the left child of a split at :math:`k + 1`) a split on column :math:`j_k` (:math:`j_k = -1`: a leaf) with cut point :math:`c_k`, or for a column of :math:`L` categories the set of levels sent left (the entry ``cs[cat_k + l + 1]`` is 1 for level :math:`l` from 0, and :math:`l = -1` for a level the tree did not see). A row stops at the first node :math:`t` on its path that is a leaf or whose complexity is :math:`g(t) / R(\mathrm{root}) \le \mathrm{cp}` (``cmpl``), so the subtree pruned at the ``cp`` chosen by the fit is walked. The forecast is :math:`\bar y_t` (``yval``), for classes the class of largest loss-weighted share; ``type = "prob"`` gives :math:`p(k \mid t)` (``prob``), ``type = "node"`` the node number (``id``).
    - ``sgbst()``: :math:`F_M(x) = F_0 + \sum_{m = 1}^{M} \nu\, h_m(x)`, the shrinkage :math:`\nu` already in the leaf values ``val`` of the :math:`M` = ``ntree`` trees (laid out as in ``rfprd()``, ``lft`` and ``rgt`` explicit); the response is :math:`F`, :math:`\mathrm{logit}^{-1}(F)` (binomial), :math:`e^F` (poisson) or :math:`\mathrm{logit}^{-1}(2F)` (adaboost); ``type = "link"`` gives :math:`F`, ``type = "class"`` the second class where :math:`F > 0`.
    - ``svmfit()``: :math:`f(x) = \sum_{s} \beta_s K(x_s, x) - \rho` with :math:`K(u, v) = \exp(-\gamma \lVert u - v \rVert^2)`, over the support vectors :math:`x_s` (rows of ``x``) and :math:`\beta_s = y_s \alpha_s` (``coef``); the class is the second where :math:`f(x) > 0`; ``type = "dec"`` gives :math:`f(x)`.
    - ``mlpfit()``: one hidden layer of :math:`H` = ``size`` logistic units, the weights ``wts`` in the order of ``mlpfit()``'s help (:math:`H (p + 2) + 1` values); the output is linear (gaussian) or logistic (binomial, the second class where it exceeds 0.5 with ``type = "class"``).
    - ``poltr()``, ``ctrhon()``: a tree, node :math:`k` (from 0) sending a row left when :math:`x_{j_k} \le c_k`, its children ``lft`` and ``rgt`` (-1 at a leaf); the forecast is the action of the leaf (``act``, from 1) or its estimated effect (``est``, ``NA`` for a leaf without estimation rows).

    The kept models of ``ldafit()``, ``knnfit()``, ``nbfit()``, ``qrfor()`` and
    ``gamfit()`` (their ``mdl``, the fit itself, or JSON of either from ``lrmdl()``)
    are forecast by their own kernels: classes and probabilities (``pred``, ``prob``,
    ``lev``), quantiles (``pred``, ``mean``), or responses (``pred``); their fields are
    listed on their help pages. The forecasts are computed by the kernels ``predict()``
    calls, on the same numbers, so they agree to the last bit with ``predict()`` on the
    fitted object, in R and in every other language.

    **The portable form (format "crimlab model", version 1)**

    One JSON object (in R a list, the ``mdl`` of the result), with the fields in this
    order: ``fmt``, the text "crimlab model"; ``ver``, 1; ``kind``, the learner; ``p``,
    the number of columns; ``nm``, their names; then by kind

    - *cartr*: ``ncat`` (the categories of each column, 0 for a numeric one), ``xlev`` (their labels), ``lev`` (the classes; empty for a regression tree), ``cp``, and per node ``id``, ``var`` (:math:`j_k`), ``cut``, ``cat`` (-1 or the start of the node's block in ``cs``), ``cs``, ``rgt`` (the right child, -1 at a leaf), ``cmpl``, ``yval`` (the class from 0, or the mean), ``n``, ``wt``, ``risk``, ``gain`` and, for classes, ``prob`` (a matrix, a row per node and a column per class).
    - *sgbst*: ``ncat``, ``xlev``, ``fam``, ``lev`` (the two classes of "binomial" and "adaboost", else empty), ``f0``, ``ntree``, then ``off`` (:math:`M + 1` offsets), ``var``, ``cut``, ``cat``, ``cs``, ``lft``, ``rgt``, ``val``.
    - *svmfit*: ``lev``, ``gamma``, ``rho``, ``coef``, ``x`` (the support vectors, a matrix of one row each).
    - *mlpfit*: ``fam``, ``size``, ``lev`` (two classes for "binomial", else empty), ``wts``.
    - *poltr, ctrhon*: per node ``var``, ``cut`` (0 at a leaf), ``lft``, ``rgt``, and ``act`` (0 at a split) or ``est`` (0 at a split).

    A matrix is an array of its rows; a one-value vector may be written as that value;
    ``NA`` is ``null``. Doubles are written with the shortest digits that read back the
    same, in R as on the command line, and read as the nearest double, without the C
    library, so a model reads back exactly on every system. Every field is checked when
    a model is read, in the same words in R and on the command line: types, lengths and
    ranges; each child lies after its node and inside the tree (so a walk ends); a
    category block lies inside ``cs``; every leaf has a class, an action or a value as
    its kind needs. A model that fails a check is refused, not walked; a later version
    of the form is refused with its number.

    **What it does not do**

    Nothing is refitted and nothing about the training rows is kept beyond what the
    forecasts need: ``sgbst()``'s cross-validation table, the support vector machine's
    dual objective, the honest tree's standard errors and the policy tree's score
    totals are not in the model. A ``cartr()`` model forecasts from the subtree at its
    ``cp`` only (refit or use ``predict()`` with ``cp =`` for another), an ``sgbst()``
    model from all its trees. The command line fits ``cartr()`` and ``sgbst()`` on
    numeric columns only, but forecasts from a model with categories that R wrote
    (``newx`` as an object of columns, text in the columns of categories).

    **References**

    Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
    *Classification and Regression Trees*. Wadsworth, Belmont, CA.

    Friedman, J. H. (2001). Greedy function approximation: a gradient boosting machine.
    *The Annals of Statistics*, 29(5), 1189-1232.
    `https://doi.org/10.1214/aos/1013203451 <https://doi.org/10.1214/aos/1013203451>`__

    .. rdoc end

    Examples
    --------
    >>> import crimlab
    >>> x = [[1, 2], [2, 1], [3, 5], [4, 3], [5, 2], [6, 7], [7, 1], [8, 4]]
    >>> f = crimlab.svmfit(x, ["a", "a", "b", "a", "b", "b", "a", "b"])
    >>> crimlab.lrprd(f["mdl"], x)["pred"] == f["pred"]
    True
    """
    return jcall("lrprd", mdl=mdl, newx=newx, type=type)
