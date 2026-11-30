# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Learners and risk tools of crimlab 0.1.0 (work package 2)."""

from typing import Any

from ._j import jcall


def cnfprd(pcal: Any, ycal: Any, pnew: Any, level: Any = 0.9, grp: Any = None, newgrp: Any = None,
           fold: Any = None, bycls: Any = False, ynew: Any = None, lev: Any = None) -> Any:
    r"""Conformal prediction intervals and sets for risk forecasts.

    The arguments and the result are those of R's ``cnfprd()`` (see its
    help page), except that class probabilities are a matrix (a list of
    rows) whose class labels are given in ``lev``, one per column.

    Notes
    -----
    Scores :math:`R_i = |Y_i - \hat\mu(X_i)|` (numeric outcome) or
    :math:`R_i = 1 - \hat\pi_{Y_i}(X_i)` (classes) on the calibration rows;
    with :math:`k = \lceil (n + 1)(1 - \alpha) \rceil` (guard
    :math:`10^{-9}`) the split interval is
    :math:`\hat\mu(x) \pm R_{(k)}` and the set
    :math:`\{c : 1 - \hat\pi_c(x) \le R_{(k)}\}`, with
    :math:`R_{(k)} = \infty` when :math:`k > n`. Under exchangeability
    :math:`P(Y \in C(X)) \ge 1 - \alpha` (Lei et al. 2018). CV+ (``fold``,
    ``pnew`` one column per fold) takes the
    :math:`\lfloor \alpha (n + 1) \rfloor`-th smallest of
    :math:`\hat\mu_{-k(i)}(x) - R_i` and the
    :math:`\lceil (1 - \alpha)(n + 1) \rceil`-th smallest of
    :math:`\hat\mu_{-k(i)}(x) + R_i` (Barber et al. 2021). With ``grp``
    and ``newgrp`` (Mondrian) all of this is within the group of the new
    row; ``bycls`` calibrates each class on its own rows.

    Examples
    --------
    >>> cnfprd(pcal=[0] * 9, ycal=list(range(1, 10)), pnew=[0, 5], level=0.8)["hi"]
    [8, 13]
    """
    return jcall("cnfprd", pcal=pcal, ycal=ycal, pnew=pnew, level=level, grp=grp, newgrp=newgrp, fold=fold,
                 bycls=bycls, ynew=ynew, lev=lev)


def rcalib(score: Any, y: Any, newscore: Any = None, method: Any = "platt", link: Any = "logit", w: Any = None,
           ynew: Any = None) -> Any:
    r"""Recalibrate a risk score: logistic (Platt), isotonic or beta.

    The arguments and the result are those of R's ``rcalib()`` (see its
    help page).

    Notes
    -----
    Platt: :math:`\hat g(s) = 1 / (1 + \exp\{-(a + b\,h(s))\})` with
    :math:`h` the logit or the identity; beta:
    :math:`\hat g(s) = 1 / (1 + \exp\{-(c + a \log s - b \log(1 - s))\})`
    with a term of negative coefficient dropped and the model refitted
    (Kull et al. 2017); both by weighted maximum likelihood. Isotonic: pool
    adjacent violators over the distinct scores, a step function at new
    scores. Brier score, log loss and the calibration intercept and slope
    (logistic regression of :math:`y` on :math:`\operatorname{logit} p`)
    before and after.

    Examples
    --------
    >>> rcalib(score=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6], y=[0, 1, 0, 0, 1, 1], method="isotonic")["knots"]["n"]
    [1, 3, 2]
    """
    return jcall("rcalib", score=score, y=y, newscore=newscore, method=method, link=link, w=w, ynew=ynew)
