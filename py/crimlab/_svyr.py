# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Survey estimation from replicate weights, regression and standardised
rates under a design, and panel attrition, through clab_jrun()
(cli/jsvyr.inc): the functions of R of the same names, as in ``_j``."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def svyrep(y: Any, w: Any, rep: Any = None, stat: Any = "mean", den: Any = None,
           by: Any = None, ref: Any = None, type: Any = "boot", mean: Any = 1, fay: Any = 0,
           scale: Any = None, rscales: Any = None, strata: Any = None, psu: Any = None,
           id: Any = None, key: Any = None, ctr: Any = "est", q: Any = 0.5, ci: Any = "t",
           df: Any = None, level: Any = 0.95, narm: Any = False, cvlo: Any = 16.6,
           cvhi: Any = 33.3, nmin: Any = 10, dmin: Any = 50) -> Any:
    """Survey estimates and variances from replicate weights.

    The arguments and the result are those of R's ``svyrep()``: see its help
    page. ``rep`` is a list of rows (one per respondent) or a dict of columns
    (one per replicate; with ``id``, one of them the identifiers).

    Examples
    --------
    >>> rep = [[12, 0, 11, 13], [0, 14, 13, 12], [9, 10, 0, 9], [20, 16, 0, 17],
    ...        [13, 0, 12, 12], [0, 11, 10, 10], [15, 17, 16, 0], [14, 15, 0, 16]]
    >>> r = svyrep(y=[1, 0, 1, 1, 0, 1, 0, 0], w=[10, 12, 8, 15, 11, 9, 14, 13], rep=rep)
    >>> round(r['est']['est'][0], 4), round(r['est']['se'][0], 4)
    (0.4565, 0.0778)
    >>> r = svyrep(y=[1, 0, 1, 1, 0, 1, 0, 0], w=[10, 12, 8, 15, 11, 9, 14, 13], rep=rep,
    ...            mean=12)
    >>> round(r['est']['se'][0], 4)
    0.2697
    """
    return jcall("svyrep", y=y, w=w, rep=rep, stat=stat, den=den, by=by, ref=ref, type=type,
                 mean=mean, fay=fay, scale=scale, rscales=rscales, strata=strata, psu=psu,
                 id=id, key=key, ctr=ctr, q=q, ci=ci, df=df, level=level, narm=narm,
                 cvlo=cvlo, cvhi=cvhi, nmin=nmin, dmin=dmin)


def svyreg(y: Any, x: Any = None, w: Any = None, strata: Any = None, psu: Any = None,
           fpc: Any = None, rep: Any = None, fam: Any = "gaussian", lonely: Any = "fail",
           expo: Any = None, df: Any = None, level: Any = 0.95, tol: Any = 1e-10,
           maxit: Any = 50, narm: Any = False, type: Any = None, mean: Any = None,
           fay: Any = None, scale: Any = None, rscales: Any = None, ctr: Any = None,
           id: Any = None, key: Any = None) -> Any:
    """Regression with design-based standard errors.

    The arguments and the result are those of R's ``svyreg()``: see its help
    page. ``x`` is a dict of columns; the replicate options R passes through
    ``...`` (``type``, ``mean``, ``fay``, ``scale``, ``rscales``, ``ctr``,
    ``id``, ``key``) are arguments here.

    Examples
    --------
    >>> r = svyreg(y=[2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6],
    ...            x={"x": [1, 2, 3, 4, 5, 6] * 2}, w=[2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6],
    ...            strata=[1] * 6 + [2] * 6, psu=[1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6])
    >>> [round(v, 4) for v in r['coef']['est']], [round(v, 4) for v in r['coef']['se']]
    ([1.1197, 0.9722], [0.1088, 0.0491])
    """
    return jcall("svyreg", y=y, x=x, w=w, strata=strata, psu=psu, fpc=fpc, rep=rep, fam=fam,
                 lonely=lonely, expo=expo, df=df, level=level, tol=tol, maxit=maxit, narm=narm,
                 type=type, mean=mean, fay=fay, scale=scale, rscales=rscales, ctr=ctr, id=id,
                 key=key)


def svystd(y: Any, w: Any = None, strat: Any = None, grp: Any = None, std: Any = None,
           strata: Any = None, psu: Any = None, fpc: Any = None, rep: Any = None,
           den: Any = None, per: Any = 1, ref: Any = None, empty: Any = "stop",
           lonely: Any = "fail", df: Any = None, level: Any = 0.95, narm: Any = False,
           type: Any = None, mean: Any = None, fay: Any = None, scale: Any = None,
           rscales: Any = None, ctr: Any = None, id: Any = None, key: Any = None) -> Any:
    """Directly standardised rates from a survey.

    The arguments and the result are those of R's ``svystd()``: see its help
    page. ``std`` is a dict from the levels of ``strat`` to their shares; the
    replicate options R passes through ``...`` are arguments here.

    Examples
    --------
    >>> r = svystd(y=[0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0],
    ...            w=[2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6], strat=["y", "o"] * 6,
    ...            std={"o": 0.4, "y": 0.6}, strata=[1] * 6 + [2] * 6,
    ...            psu=[1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6])
    >>> round(r['est']['est'][0], 4), round(r['est']['se'][0], 4)
    (0.4375, 0.1119)
    """
    return jcall("svystd", y=y, w=w, strat=strat, grp=grp, std=std, strata=strata, psu=psu,
                 fpc=fpc, rep=rep, den=den, per=per, ref=ref, empty=empty, lonely=lonely, df=df,
                 level=level, narm=narm, type=type, mean=mean, fay=fay, scale=scale,
                 rscales=rscales, ctr=ctr, id=id, key=key)


def panatt(d: Any, id: Any, time: Any, resp: Any = None, x: Any = None, y: Any = None,
           base: Any = None, meth: Any = "logit", mono: Any = True, trim: Any = None,
           stab: Any = True, rng: Any = None, level: Any = 0.95) -> Any:
    """Panel attrition: response model, weights and worst-case bounds.

    The arguments and the result are those of R's ``panatt()``: see its help
    page. ``d`` is a dict of columns; ``trim`` left out is R's default (0.01,
    0.99), and ``trim=[0, 1]`` is no cut (R's ``NULL``).

    Examples
    --------
    >>> d = {"id": [1, 2, 3, 4] * 3, "t": [1] * 4 + [2] * 4 + [3] * 4,
    ...      "y": [1, 0, 1, 0, None, 0, 1, 1, 1, 0, None, 1]}
    >>> r = panatt(d=d, id="id", time="t", y="y")
    >>> [round(v) for v in r['per']['resp']], [round(v, 4) for v in r['per']['hi']]
    ([4, 3, 2], [0.5, 0.75, 0.75])
    """
    return jcall("panatt", d=d, id=id, time=time, resp=resp, x=x, y=y, base=base, meth=meth,
                 mono=mono, trim=trim, stab=stab, rng=rng, level=level)
