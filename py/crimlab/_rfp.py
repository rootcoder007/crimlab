# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Examples
    --------
    >>> import crimlab
    >>> x = [[1, 2], [2, 1], [3, 5], [4, 3], [5, 2], [6, 7]]
    >>> f = crimlab.rfor(x, [1, 2, 3, 2, 5, 6], ntree=3, minnode=1, keep=True, seed=2)
    >>> crimlab.rfprd(f["mdl"], x)["pred"] == f["pred"]
    True
    """
    return jcall("rfprd", mdl=mdl, newx=newx, type=type)
