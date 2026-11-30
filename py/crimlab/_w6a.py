# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Queues and forecasts from the operations books through clab_jrun()
(cli/jw6a.inc): the functions of R of the same names, as in ``_j``. Each
docstring carries the formulas of the R help page in short; the R page has
them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def mgq(lam: float, mu: float, cs2: float = 1, c: int = 1, ca2: float = 1) -> Any:
    r"""Waits with general service: M/G/1 exactly, G/G/c approximately.

    The arguments and the result are those of R's ``mgq()``: ``lam`` the
    arrival rate, ``mu`` the service rate, ``cs2`` and ``ca2`` the squared
    coefficients of variation of service and interarrival times, ``c`` the
    servers. The result has ``rho``, ``pw``, ``wq``, ``w``, ``lq``, ``l``
    and ``method`` (``"PK"`` exact, ``"AC"`` approximate).

    Notes
    -----
    With :math:`r=\lambda/\mu`, :math:`\rho=r/c<1` and :math:`C(c,r)` the
    Erlang C probability of waiting,
    :math:`W_q = \frac{C_A^2+C_B^2}{2}\frac{C(c,r)}{c(1-\rho)}\frac{1}{\mu}`
    (Allen-Cunneen; Shortle et al. 2018, eq. 8.21), which for :math:`c=1`,
    :math:`C_A^2=1` is the exact Pollaczek-Khinchine formula
    :math:`W_q=\lambda E[S^2]/(2(1-\rho))`. :math:`W=W_q+1/\mu`,
    :math:`L_q=\lambda W_q`, :math:`L=\lambda W`.
    """
    return jcall("mgq", lam=lam, mu=mu, cs2=cs2, c=c, ca2=ca2)
