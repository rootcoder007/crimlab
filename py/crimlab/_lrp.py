# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Examples
    --------
    >>> import crimlab
    >>> x = [[1, 2], [2, 1], [3, 5], [4, 3], [5, 2], [6, 7], [7, 1], [8, 4]]
    >>> f = crimlab.svmfit(x, ["a", "a", "b", "a", "b", "b", "a", "b"])
    >>> crimlab.lrprd(f["mdl"], x)["pred"] == f["pred"]
    True
    """
    return jcall("lrprd", mdl=mdl, newx=newx, type=type)
