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


def svyrat(y: Any, x: Any, tx: Any = None, w: Any = None, strata: Any = None, psu: Any = None, fpc: Any = None,
           type: str = "ratio", N: Any = None, x1: Any = None, level: float = 0.95, lonely: str = "fail",
           narm: bool = False) -> Any:
    r"""Ratio and regression estimators of a total and mean, one- or two-phase.

    The arguments and the result are those of R's ``svyrat()``: ``y`` and
    ``x`` per respondent, ``tx`` the known population total of ``x``, the
    design as in ``svymx()``; ``x1`` the first-phase ``x`` values of a
    two-phase simple random sample (with ``N``).

    Notes
    -----
    Ratio: :math:`\hat B = \hat t_y/\hat t_x`, :math:`\hat t_{yr} = \hat B
    t_x`, influence :math:`u_i = w_i e_i t_x/\hat t_x`, :math:`e_i = y_i -
    \hat Bx_i`. Regression: weighted least squares :math:`\hat B_0, \hat
    B_1`, :math:`\hat t = \hat t_y + \hat B_0(N-\hat N) + \hat B_1(t_x -
    \hat t_x)`, :math:`u_i = w_ie_i`. Design variance :math:`\sum_h
    (1-f_h)\frac{n_h}{n_h-1}\sum_j(U_{hj}-\bar U_h)^2` of the first-stage
    totals of :math:`u`; t interval on first-stage units less strata.
    Two-phase (Lohr 2010, eq. 12.11): :math:`\hat t = N\bar x^{(1)}\bar
    y/\bar x`, :math:`\hat V = N^2(1-n_1/N)s_y^2/n_1 +
    N^2(1-n_2/n_1)s_e^2/n_2`.

    Examples
    --------
    >>> x = [10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10, 9, 6, 11, 7, 9, 11, 10, 10]
    >>> y = [15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12, 9, 12, 13, 11, 10, 9, 8]
    >>> r = svyrat(y, x, tx=1130, w=[4] * 25, fpc=[100] * 25, type="reg", N=100)
    >>> round(r["est"]["est"][2], 2), round(r["est"]["se"][2], 3)
    (11.99, 0.408)
    """
    return jcall("svyrat", y=y, x=x, tx=tx, w=w, strata=strata, psu=psu, fpc=fpc, type=type, N=N, x1=x1,
                 level=level, lonely=lonely, narm=narm)


def ppssmp(size: Any, n: Any, method: str = "sys", x: Any = None, seed: Any = None) -> Any:
    r"""Probability-proportional-to-size, balanced and spread samples.

    The arguments and the result are those of R's ``ppssmp()``: ``size``
    the measure of size per unit, ``n`` the sample size, ``method``
    ``"sys"``, ``"pivot"``, ``"lpm"`` (coordinates ``x``) or ``"cube"``
    (balancing variables ``x``), ``seed`` (needed outside R).

    Notes
    -----
    :math:`\pi_k = na_k/\sum a`, certainties capped at 1 and the rest
    recomputed. Uniforms: ``cunif(2N + 1, seed)`` in order. Systematic:
    unit :math:`k` when :math:`\lceil C_k-u_1\rceil-\lceil C_{k-1}-u_1\rceil
    = 1`. Pivotal duel of :math:`a, b`, :math:`s=\pi_a+\pi_b`: :math:`s<1`:
    :math:`(s,0)` if :math:`u<\pi_a/s` else :math:`(0,s)`; else :math:`(1,
    s-1)` if :math:`u<(1-\pi_b)/(2-s)` else :math:`(s-1,1)`; ordered
    (frame order) or local (a random undecided unit and its nearest
    undecided neighbour in ``x``). Cube (Deville and Tillé 2004): moves in
    the null space of :math:`z_k=(1, x_k/\pi_k)` on :math:`q+1` undecided
    units, :math:`+\lambda_1v` with probability
    :math:`\lambda_2/(\lambda_1+\lambda_2)`; landing drops the last
    constraints. Brus (2022), *Spatial Sampling with R*, ch. 8-9.

    Examples
    --------
    >>> s = ppssmp([4, 7, 1, 9, 3, 6, 2, 8], 3, seed=1)
    >>> len(s["draw"]["row"])
    3
    """
    return jcall("ppssmp", size=size, n=n, method=method, x=x, seed=seed)


def gform(y: Any, d: Any, x: Any, est: str = "gform", fam: str = "gauss", int: bool = False, reps: int = 199,
          seed: Any = None, level: float = 0.95) -> Any:
    r"""Parametric g-formula and g-estimation for a point treatment.

    The arguments and the result are those of R's ``gform()``: outcome
    ``y``, 0/1 treatment ``d``, covariates ``x``; ``est`` ``"gform"`` or
    ``"gest"``; ``fam`` ``"gauss"`` or ``"binom"``; ``int`` products of the
    treatment with ``x``; ``reps`` bootstrap samples from ``seed``.

    Notes
    -----
    G-formula: :math:`\hat\mu_a = n^{-1}\sum_i g^{-1}(\hat\beta^\top h(a,
    L_i))`, :math:`h = (1, A, L[, AL])`, least squares or logistic
    (Newton-Raphson). G-estimation of :math:`E[Y^a-Y^0|A=a,L] = a\psi^\top
    q(L)`: :math:`\hat\psi = (\sum A(A-\hat\pi)qq^\top)^{-1}\sum
    Y(A-\hat\pi)q` with the logistic propensity :math:`\hat\pi`
    (Hernan and Robins 2020, Technical Point 14.2). Standard errors: the
    standard deviation over bootstrap samples (indices
    :math:`\lfloor un\rfloor+1` from ``cunif``); normal intervals.
    Assumes exchangeability given :math:`L`, positivity, consistency and a
    correct model.

    Examples
    --------
    >>> l = [0] * 8 + [1] * 12
    >>> a = [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0] + [1] * 9
    >>> y = [0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0]
    >>> r = gform(y, a, l, fam="binom", int=True, reps=0, seed=1)
    >>> [round(v, 6) for v in r["res"]["est"]]
    [0.5, 0.5, 0.0, 1.0]
    """
    return jcall("gform", y=y, d=d, x=x, est=est, fam=fam, int=int, reps=reps, seed=seed, level=level)


def ebwt(d: Any, x: Any, mom: int = 1, q: Any = None, y: Any = None, tol: float = 1e-8, maxit: int = 200) -> Any:
    r"""Entropy balancing weights for the controls.

    The arguments and the result are those of R's ``ebwt()``: 0/1
    treatment ``d``, covariates ``x``, ``mom`` 1 to 3 moments balanced,
    base weights ``q``, outcome ``y`` for the effect on the treated.

    Notes
    -----
    :math:`\min_w \sum_C w_i\log(w_i/q_i)` subject to :math:`\sum_C
    w_ic(x_i) = m` (the treated moments) and :math:`\sum_C w_i = 1`;
    :math:`w_i \propto q_i\exp(\lambda^\top(c(x_i)-m))`, :math:`\lambda`
    minimising :math:`\log\sum_C q_i\exp(\lambda^\top(c_i-m))` by Newton
    with backtracking on standardised moments, stopped at imbalance below
    ``tol`` standard deviations (Hainmueller 2012). Control weights are
    returned summing to :math:`n_1`; :math:`\widehat{ATT} = \bar y_T -
    \sum_C w_iy_i`.

    Examples
    --------
    >>> e = ebwt([1, 1, 1, 1, 0, 0, 0, 0, 0, 0], [1, 1, 1, 0, 1, 0, 0, 0, 0, 1])
    >>> round(e["w"][4], 6)
    1.5
    """
    return jcall("ebwt", d=d, x=x, mom=mom, q=q, y=y, tol=tol, maxit=maxit)
