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
    Berk (2016), sec. 2.5.1; Craven and Wahba (1979), Numer. Math. 31,
    377-403, doi:10.1007/BF01404567.
    """
    return jcall("knnsm", x=x, y=y, k=k, span=span, newx=newx)
