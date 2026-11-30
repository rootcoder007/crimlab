# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Tests of randomness, sampling and survey estimators, causal g-methods,
balancing weights and evidence factors through clab_jrun() (cli/jw6b.inc):
the functions of R of the same names, as in ``_j``. Each docstring carries
the formulas of the R help page in short; the R page has them at length."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def runtst(x: Any, thr: Any = None, type: str = "ab", alt: str = "two", narm: bool = False) -> Any:
    r"""Runs test of randomness: runs above and below, or up and down.

    The arguments and the result are those of R's ``runtst()``: ``x`` the
    sequence in time order (numbers, or labels of two kinds), ``thr`` the
    split of numbers (default the median), ``type`` ``"ab"`` or ``"ud"``,
    ``alt`` ``"two"``, ``"less"`` (too few runs) or ``"greater"``.

    Notes
    -----
    Exact law of the runs :math:`R` of :math:`n_1` and :math:`n_2` symbols:
    :math:`P(R=2k) = 2\binom{n_1-1}{k-1}\binom{n_2-1}{k-1}/\binom{n}{n_1}`,
    :math:`P(R=2k+1) = [\binom{n_1-1}{k}\binom{n_2-1}{k-1} +
    \binom{n_1-1}{k-1}\binom{n_2-1}{k}]/\binom{n}{n_1}`, from log-gamma.
    Runs up and down of :math:`m` values: :math:`P_2(1)=1`,
    :math:`P_m(r) = [rP_{m-1}(r) + 2P_{m-1}(r-1) + (m-r)P_{m-1}(r-2)]/m`.
    Normal approximation with the exact moments (:math:`ER = 1 +
    2n_1n_2/n`, :math:`\mathrm{Var}R = 2n_1n_2(2n_1n_2-n)/(n^2(n-1))`;
    :math:`(2m-1)/3`, :math:`(16m-29)/90` up and down) and a continuity
    correction of 0.5 toward the alternative. Two-sided exact p is
    :math:`\min(1, 2\min(P(R\le r), P(R\ge r)))`. Values equal to ``thr``
    and zero differences are dropped (Gibbons and Chakraborti 2011, ch. 3).

    Examples
    --------
    >>> r = runtst(["A", "A", "B", "A", "B", "B", "A", "A", "A", "B"], alt="greater")
    >>> r["stat"] == 6, round(r["p"], 4)
    (True, 0.5952)
    """
    return jcall("runtst", x=x, thr=thr, type=type, alt=alt, narm=narm)


def evfac(p: Any = None, y: Any = None, trunc: float = 1, alpha: float = 0.05, alt: str = "less",
          narm: bool = False) -> Any:
    r"""Evidence factors: independent tests of one null combined.

    The arguments and the result are those of R's ``evfac()``: ``p`` one
    P-value per factor, or a list of one vector of sensitivity bounds per
    factor (named by the biases); or ``y``, blocks (rows) by groups from the
    most exposed to the control, for Renyi's partial-rank factors.

    Notes
    -----
    Truncated product (Zaykin et al. 2002): :math:`W = \prod_{p_k\le\tau}
    p_k`, :math:`P(W\le w) = \sum_{k=1}^K \binom{K}{k}(1-\tau)^{K-k}
    [w\sum_{s<k}(k\log\tau-\log w)^s/s!` if :math:`w\le\tau^k`, else
    :math:`\tau^k]`; Fisher's method at :math:`\tau=1`. Closed testing:
    reject when the combination is at most ``alpha``, corroborated by each
    factor at most ``alpha``. Partial ranks: in each block the rank of group
    :math:`j` among groups :math:`1..j`, summed; mean and variance the
    within-block randomisation moments; normal p-value. Rosenbaum (2020),
    *Design of Observational Studies*, ch. 20.

    Examples
    --------
    >>> round(evfac([0.0505, 0.0601])["grid"]["comb"][0], 4)
    0.0206
    """
    return jcall("evfac", p=p, y=y, trunc=trunc, alpha=alpha, alt=alt, narm=narm)
