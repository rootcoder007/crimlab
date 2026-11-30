# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Road safety through clab_jrun() (cli/jrsf.inc): screening by proportions
and along routes, before-after evaluation, the predictive method, economic
appraisal, cumulative residuals, surrogate measures and extreme values; the
functions of R of the same names, as in ``_j``. Each docstring carries the
formulas of the R help page in short; the R page has them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def pexcs(x: Any, n: Any, grp: Any = None, pstar: Any = None, lim: Any = 0.9, site: Any = None) -> Any:
    r"""Probability that a crash type is over-represented, and its excess.

    Notes
    -----
    Sites with :math:`x_i \ge 2` target crashes of :math:`n_i`;
    :math:`p^* = \sum x / \sum n` per population (HSM eq. 4-19),
    :math:`s^2 = [\sum (x^2-x)/(n^2-n) - (\sum p)^2/m]/(m-1)`,
    :math:`\alpha = (\bar p^2 - \bar p^3 - s^2\bar p)/s^2`,
    :math:`\beta = \alpha/\bar p - \alpha` (eq. 4-20 to 4-23);
    probability :math:`1 - I_{p^*}(\alpha + x, \beta + n - x)` (eq. 4-24);
    excess :math:`p - p^*` where the probability is at least ``lim``
    (eq. 4-25). Highway Safety Manual (2010), sections 4.4.2.9-4.4.2.10.
    The arguments and result are those of R's ``pexcs()``.
    """
    return jcall("pexcs", x=x, n=n, grp=grp, pstar=pstar, lim=lim, site=site)
