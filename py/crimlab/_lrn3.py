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
