# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Decisions against rules (R/flgcmp.R, R/lckbox.R, R/jdgbal.R, R/cntrct.R,
R/rerank.R, R/jdgdm.R, R/prxaud.R), through clab_jrun().

Each function takes the arguments of the R function of its name, with the
same defaults (None stands for an argument left out, R's default), checks
them in R's words and returns R's result. Outside R a function that draws
needs ``seed``. Labels are sorted byte by byte (JSON has no factor levels).
The R help pages give every formula; the Notes below repeat the
definitions."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def flgcmp(a: Any, b: Any, y: Any, top: Any = None, obs: Any = None, w: Any = None,
           more: Any = None, grp: Any = None, strata: Any = None, nperm: Any = 0,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Do two (or K) scores flag the same cases?

    For each top share ``q``, the sets each score flags, their overlap and
    the observed outcome rate among those flagged by both, by one only and
    by each (Kleinberg et al. 2018, Table II); with ``more``, the share
    flagged by all K systems against independence, by group, with a
    permutation test (algorithmic monoculture).

    Notes
    -----
    With weights :math:`w_i` and :math:`W = \sum_i w_i`, the cut of score
    :math:`a` is :math:`t_a(q) = \max\{t : \sum_{a_i \ge t} w_i \ge qW\}`
    and :math:`A_q = \{i : a_i \ge t_a(q)\}` (ties at the cut all flagged).
    ``ovl`` is :math:`W(A_q \cap B_q)/W(A_q)`; a rate over a set :math:`S`
    is :math:`\sum_S o_i w_i y_i / \sum_S o_i w_i` with :math:`o_i` whether
    the outcome is known. ``sys``: :math:`\mathrm{all} = W(\cap_k F_k \cap
    g)/W_g`, :math:`\mathrm{indep} = \prod_k W(F_k \cap g)/W_g`; the
    permutation p-value :math:`(1 + \#\{b: \mathrm{all}^{(b)} \ge
    \mathrm{all}\})/(1 + \mathrm{nperm})`, each system's flags permuted
    within strata. References: Kleinberg, Lakkaraju, Leskovec, Ludwig and
    Mullainathan (2018), QJE 133(1), 237-293; Kleinberg and Raghavan
    (2021), PNAS 118(22), e2018340118.

    Examples
    --------
    >>> r = flgcmp(a=[10, 9, 8, 1, 0.5, 0.4, 0.3, 0.2, 0.1, 0],
    ...            b=[1, 9, 8, 10, 0.5, 0.4, 0.3, 0.2, 0.1, 0],
    ...            y=[1, 1, 0, 1, 0, 0, 0, 0, 0, 0], top=0.3)
    >>> round(r["tab"]["ovl"][0], 4), r["tab"]["both"][0]
    (0.6667, 0.5)
    """
    return jcall("flgcmp", a=a, b=b, y=y, top=top, obs=obs, w=w, more=more, grp=grp,
                 strata=strata, nperm=nperm, seed=seed, narm=narm)


def lckbox(n: Any = None, clus: Any = None, time: Any = None, after: Any = None,
           hold: Any = None, parts: Any = None, seed: Any = 1) -> Any:
    r"""A lock-box hold-out by decision-maker and time, and a random split.

    Notes
    -----
    With :math:`[z] = \lfloor z + 1/2 \rfloor`: :math:`[h_c G]` clusters
    drawn at random go wholly to the lock-box, then every case with time
    after ``after``, then :math:`[h_k m]` of the :math:`m` cases left; the
    rest are dealt in random order into ``parts`` by largest remainder
    (each part within one case of its share). One draw ``cunif(G + 2n,
    seed)`` gives every random choice. Reference: Kleinberg et al. (2018),
    II.B.

    Examples
    --------
    >>> r = lckbox(clus=["j%d" % (k // 4) for k in range(40)],
    ...            hold={"clus": 0.2, "case": 0}, seed=3)
    >>> r["tab"]["n"]
    [8.0, 13.0, 13.0, 6.0]
    """
    return jcall("lckbox", n=n, clus=clus, time=time, after=after, hold=hold, parts=parts,
                 seed=seed)


def jdgbal(idx: Any, len: Any = None, strata: Any = None, dm: Any = None,  # noqa: A002
           rel: Any = None, q: Any = 5, minj: Any = None, nperm: Any = 1000,
           seed: Any = None, narm: Any = False) -> Any:
    r"""Balance of cases across leniency groups within cells.

    Notes
    -----
    In each cell, the one-way ANOVA statistic of the index on the groups,
    :math:`F_c = [\sum_g n_{cg}(\bar x_{cg} - \bar x_c)^2/(G_c - 1)] /
    [\sum_g \sum_{i \in g}(x_i - \bar x_{cg})^2/(n_c - G_c)]`, referred to
    the permutation distribution of the labels in the cell: exact over the
    :math:`n_c!/\prod_g n_{cg}!` arrangements when there are at most
    ``nperm`` of them, else :math:`(1 + \#\{F^{(b)} \ge F\})/(1 +
    \mathrm{nperm})`. ``ks``: the one-sample Kolmogorov-Smirnov statistic
    of the p-values against the uniform and its asymptotic p-value.
    Reference: Kleinberg et al. (2018), IV.B, Figure III.

    Examples
    --------
    >>> r = jdgbal(idx=[1, 2, 3, 4], len=["a", "a", "b", "b"], seed=1)
    >>> r["cells"]["f"], round(r["cells"]["p"][0], 6)
    ([8.0], 0.333333)
    """
    return jcall("jdgbal", idx=idx, len=len, strata=strata, dm=dm, rel=rel, q=q, minj=minj,
                 nperm=nperm, seed=seed, narm=narm)


def cntrct(y: Any, rel: Any, pri: Any, len: Any = None, dm: Any = None,  # noqa: A002
           strata: Any = None, q: Any = 5, minj: Any = None, ref: Any = None,
           grp: Any = None, bins: Any = 20, w: Any = None, nboot: Any = 0,
           seed: Any = None, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Contraction of a lenient decision-maker's released set.

    Notes
    -----
    With :math:`N_L` the cases of the reference (most lenient) group,
    :math:`R_L` its release rate and :math:`C_L` its outcome rate per case
    heard, detaining its released cases in descending ``pri`` (ties in
    equal proportion) gives :math:`x` (extra detention) and
    :math:`C(x)`. For a stricter group :math:`h`, :math:`\Delta_h = R_L -
    R_h`: ``cjail`` :math:`= C(\Delta_h)`, ``xcrime`` :math:`= \min\{x :
    C(x) \le C_h\}`, ``jratio`` :math:`= \mathrm{xcrime}/\Delta_h`,
    ``cratio`` :math:`= (C_L - C(\Delta_h))/(C_L - C_h)`, ``random``
    :math:`= C_L(1 - \Delta_h/R_L)`. Intervals (``nboot``) resample
    decision-makers within cells; they are not in the paper. Reference:
    Kleinberg et al. (2018), IV.B, Tables III and VI, Figure VI.

    Examples
    --------
    >>> r = cntrct(y=[1, 1, 0, 1, 0, 0, 0, 0, None, None, 1, 1, 0, 0, 0, 0, None,
    ...               None, None, None],
    ...            rel=[True] * 8 + [False] * 2 + [True] * 6 + [False] * 4,
    ...            pri=[0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7, 0.9, 0.2,
    ...                 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4],
    ...            len=["a"] * 10 + ["b"] * 10)
    >>> round(r["cmp"]["cjail"][0], 6), round(r["cmp"]["xcrime"][0], 6)
    (0.1, 0.1)
    """
    return jcall("cntrct", y=y, rel=rel, pri=pri, len=len, dm=dm, strata=strata, q=q,
                 minj=minj, ref=ref, grp=grp, bins=bins, w=w, nboot=nboot, seed=seed,
                 level=level, narm=narm)


def rerank(y: Any, rel: Any, risk: Any, imp: Any = None, rule: Any = None,
           alpha: Any = None, rmax: Any = None, bins: Any = 100, len: Any = None,  # noqa: A002
           dm: Any = None, strata: Any = None, q: Any = 5, minj: Any = None,
           by: Any = None, w: Any = None, nboot: Any = 0, seed: Any = None,
           level: Any = 0.95, narm: Any = False) -> Any:
    r"""A release rule that reranks everyone, with imputation and a bound.

    Notes
    -----
    A detained case the rule releases contributes :math:`t_i v_i + (w_i -
    t_i)\min(1, \alpha v_i)`, :math:`t_i` the part of its weight within
    its bin's budget :math:`\max(0, \rho_b N_b - Q_b)` (the most lenient
    release rate in the bin of imputed risk), taken in ascending order of
    (risk, imp); a released case contributes :math:`w_i y_i`; the outcome
    rate is per case heard. ``crel`` is the rate at the decision-makers'
    release rate, ``rcrime`` the largest release rate at their outcome
    rate. :math:`\alpha = \infty` gives sellab's upper bound per case
    heard. Reference: Kleinberg et al. (2018), IV.C, Table IV.

    Examples
    --------
    >>> r = rerank(y=[1, 0, 0, 0, 0, 1, 0, None, None, None], rel=[True] * 7 + [False] * 3,
    ...            risk=[0.1, 0.11, 0.12, 0.13, 0.14, 0.8, 0.9, 0.3, 0.5, 0.95],
    ...            alpha=[1, 2, "Inf"])
    >>> [round(v, 6) for v in r["tab"]["crel"]]
    [0.18, 0.26, 0.3]
    """
    return jcall("rerank", y=y, rel=rel, risk=risk, imp=imp, rule=rule, alpha=alpha,
                 rmax=rmax, bins=bins, len=len, dm=dm, strata=strata, q=q, minj=minj, by=by,
                 w=w, nboot=nboot, seed=seed, level=level, narm=narm)


def jdgdm(y: Any, rel: Any, risk: Any, jhat: Any, imp: Any = None, cells: Any = 100,
          alpha: Any = 1, rmax: Any = None, bins: Any = 100, len: Any = None,  # noqa: A002
          dm: Any = None, strata: Any = None, q: Any = 5, minj: Any = None, nq: Any = 5,
          w: Any = None, narm: Any = False) -> Any:
    r"""The predicted decision-maker and a decomposition of the gap.

    Notes
    -----
    Four outcome rates at the decision-makers' release rate, each scored as
    by ``rerank``: :math:`C_j` (the decision-makers), :math:`C_J` (release
    the highest predicted release probability), :math:`C_G` (cells of it
    ordered by mean risk), :math:`C_d` (release by risk). Shares:
    :math:`(C_j - C_J)/(C_j - C_d)`, :math:`(C_J - C_G)/(C_j - C_d)`,
    :math:`(C_G - C_d)/(C_j - C_d)`. Reference: Kleinberg et al. (2018),
    VI.C.

    Examples
    --------
    >>> r = jdgdm(y=[1, 0, 0, None, None, None], rel=[True] * 3 + [False] * 3,
    ...           risk=[0.6, 0.1, 0.2, 0.3, 0.4, 0.5], jhat=[0.8, 0.3, 0.6, 0.5, 0.4, 0.7],
    ...           cells=2, bins=1)
    >>> [round(v, 6) for v in r["share"].values()]
    [-0.714286, 1.142857, 0.571429]
    """
    return jcall("jdgdm", y=y, rel=rel, risk=risk, jhat=jhat, imp=imp, cells=cells,
                 alpha=alpha, rmax=rmax, bins=bins, len=len, dm=dm, strata=strata, q=q,
                 minj=minj, nq=nq, w=w, narm=narm)


def prxaud(x: Any, y: Any, grp: Any, drop: Any = None, lrn: Any = "forest", nfold: Any = 5,
           cut: Any = None, ntree: Any = 500, seed: Any = 1, nperm: Any = 0,
           strata: Any = None, narm: Any = False) -> Any:
    r"""Proxy audit: how far the predictors stand in for a protected attribute.

    Notes
    -----
    Cross-fitted on folds dealt from ``cunif(n, seed)``: (a) the AUC of the
    model of ``grp`` on ``x``, with a permutation p-value (``nperm``;
    labels permuted within strata, the model refitted: Ojala and Garriga
    2010, test 1); (b) for the full model and each set of columns dropped,
    the Brier score :math:`n^{-1}\sum(\hat p_i - y_i)^2`, the AUC and the
    gaps between groups in the flagged share, false positive and false
    negative rates at ``cut``, with their changes. A matrix ``x`` has
    columns named x1, x2, ... outside R; give a mapping of columns to
    name them.
    """
    return jcall("prxaud", x=x, y=y, grp=grp, drop=drop, lrn=lrn, nfold=nfold, cut=cut,
                 ntree=ntree, seed=seed, nperm=nperm, strata=strata, narm=narm)
