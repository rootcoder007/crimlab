# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Person-year tables of the OTIS data, counts with a cluster intercept,
Bayesian networks and the joins of NIBRS and NCVS files, through
clab_jrun() (cli/jotp.inc, cli/jcnt.inc, cli/jbnet.inc, cli/jjoin.inc):
the functions of R of the same names, as in ``_j``, and ``lrncmp()``. A data frame is a
dict of columns. ``otpyr()``, ``cxyoy()``, ``cxvol()`` and ``cxdml()``
take the table itself (R also downloads it by its key). The attribute
``unmatched`` of R's ``nibjn()`` and ``ncvjn()`` is not returned."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def plcvol(ra: Any, rb: Any, id: Any, ord: Any = "region") -> Any:  # noqa: A002
    r"""Placement volatility per person (or person-year).

    Arguments and result as R's ``plcvol()``.

    Notes
    -----
    For the records :math:`r = 1, \dots, n_k` of key :math:`k` (records with
    a missing region or label dropped), sorted by the region at placement
    :math:`a_r` (``ord="region"``, text by its bytes) or kept in their order
    (``"given"``): ``within`` :math:`= \sum_r 1[a_r \ne b_r]` (:math:`b_r`
    the most recent region), ``across`` :math:`= \sum_{r \ge 2} 1[a_r \ne
    a_{r-1}]`, ``vm`` their sum, ``n`` :math:`= n_k`. Keys in order of first
    appearance.
    """
    return jcall("plcvol", ra=ra, rb=rb, id=id, ord=ord)


def alrtcx(flags: Any, id: Any, keep: Any = None) -> Any:  # noqa: A002
    r"""Alert configurations per person (or person-year).

    Arguments and result as R's ``alrtcx()``.

    Notes
    -----
    Each record's flags (0/1, TRUE/FALSE, or yes/no text) form a code of
    digits; ``ac`` is the number of distinct codes of a key among ``keep``
    (all codes when None), ``cx`` :math:`= 1[ac \ge 2]`, ``anyal`` whether a
    record of the key has any flag 1. Records with a missing flag or label
    are dropped.
    """
    return jcall("alrtcx", flags=flags, id=id, keep=keep)


def otpyr(x: Any, cols: Any = None, years: Any = None, ord: Any = "region",
          keep: Any = None) -> Any:
    r"""The person-year table of an OTIS extract.

    Arguments and result as R's ``otpyr()``; ``x`` a dict of columns. With
    ``keep`` None the six codes of R's default are counted (R's ``keep =
    NULL``, every code, has no spelling here: pass the codes). Rows with a
    missing value in any of the ten columns, or outside ``years``, are
    dropped; then ``plcvol()`` and ``alrtcx()`` per person and year,
    ``np`` the sum of the placements, ``rc`` the regions met, sorted, joined
    by " + ".
    """
    return jcall("otpyr", x=x, cols=cols, years=years, ord=ord, keep=keep)


def cxyoy(x: Any, level: Any = 0.95, **kw: Any) -> Any:
    r"""Volatility counts and rates per fiscal year.

    Arguments and result as R's ``cxyoy()``; ``kw`` go to ``otpyr()`` when
    ``x`` is not a person-year table.

    Notes
    -----
    Per year :math:`t`: :math:`V_t = \sum vm`, :math:`P_t = \sum np`,
    :math:`N_t` person-years; rates :math:`1000 V_t / P_t` and :math:`1000
    V_t / N_t`, their limits from the exact Poisson interval
    :math:`[G^{-1}(\alpha/2; V_t), G^{-1}(1-\alpha/2; V_t + 1)]`
    (:math:`G` the gamma distribution function of scale 1, lower limit 0 at
    :math:`V_t = 0`, :math:`\alpha = 1 -` ``level``) over the same
    denominators; ``share`` :math:`V_t / \sum V`; ``dvm``, ``drnp``,
    ``drpy`` the percent changes from the year before.
    """
    return jcall("cxyoy", x=x, level=level, **kw)


def bnet(cpt: Any, ev: Any = None) -> Any:
    r"""Posterior marginals of a discrete Bayesian network.

    Arguments and result as R's ``bnet()``. A table with parents is
    ``{"dim": {node: states, parent: states, ...}, "p": [...]}``, the
    probabilities in R's order (the first dimension fastest); a table
    without parents may be ``{state: probability}``.

    Notes
    -----
    The joint :math:`P(x) = \prod_v P(x_v \mid x_{\mathrm{pa}(v)})` is
    enumerated over every cell (at most :math:`10^6`); with evidence
    :math:`e`, ``pev`` :math:`= P(e) = \sum_{x \sim e} P(x)` and ``marg``
    :math:`P(x_v = s \mid e) = \sum_{x \sim e,\, x_v = s} P(x) / P(e)`.
    Each table must sum to 1 over its node's states (to 1e-9); a directed
    cycle is refused.
    """
    return jcall("bnet", cpt=cpt, ev=ev)


def nibjn(tabs: Any, unit: Any = "offense") -> Any:
    r"""NIBRS tables joined at the incident, offense or victim.

    Arguments and result as R's ``nibjn()``: ``tabs`` a dict of tables
    (each a dict of columns), named as the NIBRS files are. Keys are
    matched as R's ``match()`` matches them; counts ``noff``, ``nvic``,
    ``nofr``, ``narr``, ``nprop`` are the rows of each segment per incident
    (or offense).
    """
    return jcall("nibjn", tabs=tabs, unit=unit)


def ncvjn(inc: Any, per: Any = None, hh: Any = None, unit: Any = "incident",
          cap: Any = 10) -> Any:
    r"""NCVS incident, person and household files joined.

    Arguments and result as R's ``ncvjn()``.

    Notes
    -----
    Per incident: ``nser`` :math:`= 1` when it is not a series (V4017 in 1,
    8, V4018 in 2, 8 or V4019 in 1, 8), otherwise the number of incidents
    V4016 capped at ``cap`` (6 when unknown: 997, 998, missing); ``wser``
    :math:`=` ``wvic`` :math:`\times` ``nser``. Unit person or household:
    ``nvic`` :math:`= \sum` ``nser`` and ``vwt`` :math:`= \sum` ``wser`` over
    the incidents of the row (by ID and YEARQ); ``year`` :math:`= \lfloor`
    YEARQ :math:`\rfloor`.
    """
    return jcall("ncvjn", inc=inc, per=per, hh=hh, unit=unit, cap=cap)


def cntmix(y: Any, x: Any, grp: Any, fam: Any = "nb", w: Any = None, level: Any = 0.95,
           expo: Any = None) -> Any:
    r"""Counts with a random intercept per cluster (Laplace approximation).

    Arguments and result as R's ``cntmix()``.

    Notes
    -----
    :math:`y_{ij} \mid u_j \sim` Poisson or NB2 with mean :math:`\mu_{ij} =
    E_{ij} \exp(x_{ij}^\top\beta + u_j)` (NB2 variance :math:`\mu +
    \mu^2/\theta`), :math:`u_j \sim N(0, \sigma^2)`. The marginal
    log-likelihood is approximated by Laplace's method at the mode
    :math:`\hat u_j` of :math:`\sum_i w_{ij}\ell_{ij} - u_j^2/(2\sigma^2)`
    (Newton steps clipped to 1, gradient below 1e-10):
    :math:`\ell_L = \sum w\ell - \sum_j [\hat u_j^2/(2\sigma^2) + \tfrac12
    \log\sigma^2 + \tfrac12\log(-h_j)]`, :math:`h_j` the second derivative.
    It is maximised in :math:`(\beta, \log\sigma, \log\theta)` by BFGS
    (R's optim, reltol 1e-12, from the Poisson GLM); standard errors from
    the inverse of the numerical Hessian; Wald intervals on the log scale,
    exponentiated (``irr``, ``lo``, ``hi``). Results agree with R to the
    stopping rule of the optimiser.
    """
    return jcall("cntmix", y=y, x=x, grp=grp, fam=fam, w=w, level=level, expo=expo)


def cxvol(x: Any, by: Any = "pool", yterm: Any = True, fam: Any = "nb", **kw: Any) -> Any:
    r"""Alert complexity and placement volatility: matched count model.

    Arguments and result as R's ``cxvol()``: per sample, propensity-score
    matching of person-years with ``cx = 1`` (R's ``cbatt(est="psm",
    tgt="att")``), ``cntmix()`` of ``vm`` on ``cx`` and the covariates in
    the matched rows, and the bounds of ``mtrbnd()`` without and with the
    monotone assumptions.
    """
    return jcall("cxvol", x=x, by=by, yterm=yterm, fam=fam, **kw)


def cxdml(x: Any, by: Any = "pool", yterm: Any = True, lrn: Any = "forest", ntree: Any = 500,
          nfold: Any = 3, trim: Any = 0.01, seed: Any = 1, **kw: Any) -> Any:
    r"""Alert complexity and placement volatility: double machine learning.

    Arguments and result as R's ``cxdml()``: the interactive model of
    ``dmlx()`` (ATE and ATTE, folds drawn as R's ``sample()`` after
    ``set.seed(seed)``), with 95% Wald intervals.
    """
    return jcall("cxdml", x=x, by=by, yterm=yterm, lrn=lrn, ntree=ntree, nfold=nfold, trim=trim,
                 seed=seed, **kw)


def lrncmp(x: Any, y: Any, lrns: Any = None, test: Any = None, nfold: Any = 5, cw: Any = 1,
           fold: Any = None, cut: Any = 0.5, seed: Any = 1) -> Any:
    r"""Learners compared on held-out cases, tuned inside the training cases.

    Arguments and result as R's ``lrncmp()``; ``lrns`` names built-in
    learners (``"glm"``, ``"lasso"``, ``"forest"``; None: all three),
    ``test`` a share (None: 1/3) or one bool per case.

    Notes
    -----
    The test cases are ``sort(sample.int(n, round(test * n)))`` and the
    folds of the training cases a permutation of ``rep_len(1:nfold, m)``,
    drawn as R draws them after ``set.seed(seed)``. Each learner is fitted
    with case weights :math:`w_i = c` for :math:`y_i = 1` and 1 otherwise
    (``cw`` gives :math:`c`): ``glm`` the logistic regression of
    ``glm.fit()`` (quasibinomial, IRLS), ``lasso`` ``enpath(alpha=1)`` at the
    :math:`\lambda` of least cross-validated deviance on folds
    ``rep_len(1:5, m)``, ``forest`` ``rfor(seed=1)``. For the training,
    cross-validated and test predictions :math:`\hat p`: ``tpr``
    :math:`= P(\hat p > \mathrm{cut} \mid y = 1)`, ``fpr`` the same for
    :math:`y = 0`, ``auc`` the Mann-Whitney statistic (average ranks for
    ties), ``err`` the share misclassified; ``size`` the nonzero slopes.
    Learners given as functions are R only.
    """
    return jcall("lrncmp", x=x, y=y, lrns=lrns, test=test, nfold=nfold, cw=cw, fold=fold, cut=cut,
                 seed=seed)
