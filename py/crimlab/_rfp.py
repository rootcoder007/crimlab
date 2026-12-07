# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Forecasts from a kept forest: rfprd()."""

from typing import Any

from ._j import jcall


def rfprd(mdl: Any, newx: Any, type: Any = "class") -> Any:  # noqa: A002
    r"""Forecasts from a forest kept by ``rfor(keep=True)`` or ``rfcls(keep=True)``.

    The arguments and the result are those of R's ``rfprd()`` (see its help
    page). ``mdl`` is the ``mdl`` of the result (a dict), or the same model
    written by R's ``frmdl()`` and read with :func:`json.loads`: the
    portable form "crimlab forest", version 1. ``json.dumps`` and
    ``json.loads`` keep its numbers exactly, so a model saved and read back
    forecasts the same to the last bit, in every language.


    .. rdoc begin

    Returns
    -------
    ``rfprd()``: a list with ``pred``, the forecasts (one number per row; for
    ``rfcls()`` the classes, or a matrix of one row per row and one column per class),
    and for ``rfcls()`` ``lev``, the classes. ``frmdl()`` writing: the JSON text
    (invisibly the file, with ``file``); reading: a result of class ``rfor`` or
    ``rfcls`` holding ``mdl`` (and for ``rfcls`` the classes and columns) for
    ``predict()``.

    .. rdoc end

    Notes
    -----
    For a regression forest of :math:`B` trees the forecast is
    :math:`\hat f(x) = B^{-1} \sum_{b=1}^{B} v_{\ell_b(x)}`, :math:`v` the
    value of the leaf :math:`\ell_b(x)` that :math:`x` reaches in tree
    :math:`b` (a split on column :math:`j` with cut point :math:`c` sends
    :math:`x_j \le c` left). For a classification forest the vote share of
    class :math:`c` is :math:`s_c(x) = B^{-1} \#\{b : \kappa_{\ell_b(x)} =
    c\}`; ``type="class"`` gives the class of the largest share (the first
    of tied ones), ``"vote"`` the shares, ``"clogit"`` the centred log
    shares :math:`\log \max(s_c, \epsilon) - K^{-1} \sum_{c'} \log
    \max(s_{c'}, \epsilon)`. Every index of the model is checked before a
    walk; a malformed model is refused. Nothing is refitted.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A kept forest is :math:`B` trees over :math:`p` columns. Node :math:`k` (from 0,
    over the whole forest) is a split on column :math:`j_k \ge 0` or a leaf
    (:math:`j_k = -1`). A numeric split sends a row :math:`x` to its left child when
    :math:`x_{j_k} \le c_k`; a split of ``rfcls()`` on a column of :math:`L` categories
    sends category :math:`l` (from 0; :math:`-1` for one the forest did not see) left
    when ``cs[cat_k + l + 1]`` is 1. For ``rfor()`` the forecast is the mean of the leaf
    values reached,

    .. math::

       \hat f(x) = \frac{1}{B} \sum_{b = 1}^{B} v_{\ell_b(x)},

    (summed in tree order and then divided by :math:`B`, as ``predict()`` does). For
    ``rfcls()`` the vote share of class :math:`c` is

    .. math::

       s_c(x) = \frac{1}{B} \sum_{b = 1}^{B} 1\{\kappa_{\ell_b(x)} = c\},

    :math:`\kappa` the class of a leaf; ``type = "class"`` gives the class of the largest
    share (the first of tied ones), ``type = "clogit"`` the centred log shares
    :math:`\log \max(s_c, \epsilon) - K^{-1} \sum_{c'} \log \max(s_{c'}, \epsilon)`,
    :math:`\epsilon` the machine epsilon and the mean computed as ``rowMeans()``
    computes it.

    **The portable form (format "crimlab forest", version 1)**

    One JSON object (in R a list) with the fields, in this order: ``fmt``, the text
    "crimlab forest"; ``ver``, 1; ``kind``, "rfor" or "rfcls"; ``p``, the number of
    columns; for "rfcls" also ``lev`` (the class labels, in the order of ``vote``),
    ``nm`` (the column names), ``ncat`` (the categories of each column, 0 for a numeric
    one) and ``xlev`` (the labels of those categories, an empty array for a numeric
    column); then the trees: ``off`` (:math:`B + 1` whole numbers, tree :math:`b` at
    nodes ``off[b]`` to ``off[b + 1] - 1``), ``var`` (:math:`j_k`), ``cut`` (:math:`c_k`, 0
    at a leaf) and, for "rfor", ``lft`` and ``rgt`` (the children, -1 at a leaf) and
    ``val`` (the leaf values); for "rfcls", ``cat`` (-1 for a numeric split, else the
    start of the split's block in ``cs``), ``cs`` (0 or 1), ``rgt`` (the right child;
    the left one is the next node) and ``lc`` (the class of a leaf, from 0). A
    one-value vector may be written as that value. Doubles are written with the
    shortest digits that read back the same, in R as on the command line, and read as
    the nearest double, without the C library, so the model reads back exactly on every
    system. Every index is checked when a model is read: each child lies after its node
    and inside its tree, so a walk ends; a model that fails a check is refused, not
    walked. A later version of the form is refused with its number.

    **What it does not do**

    Nothing is refitted: the forest forecasts only from its trees; the training rows,
    out-of-bag quantities and importances are not in the model. The command line fits
    ``rfcls()`` on numeric columns only, but forecasts from a model with categories
    that R wrote (``newx`` as an object of columns, text in the columns of categories).

    **References**

    Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
    `https://doi.org/10.1023/A:1010933404324
    <https://doi.org/10.1023/A:1010933404324>`__

    .. rdoc end

    Examples
    --------
    >>> import crimlab
    >>> x = [[1, 2], [2, 1], [3, 5], [4, 3], [5, 2], [6, 7]]
    >>> f = crimlab.rfor(x, [1, 2, 3, 2, 5, 6], ntree=3, minnode=1, keep=True, seed=2)
    >>> crimlab.rfprd(f["mdl"], x)["pred"] == f["pred"]
    True
    """
    return jcall("rfprd", mdl=mdl, newx=newx, type=type)
