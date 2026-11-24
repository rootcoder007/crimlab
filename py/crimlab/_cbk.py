# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""``cxsim()``, ``abcbf()``, ``rul()`` and ``ncvplt()`` through the
library's C++ core (cli/jcbk.inc, cli/jval.inc, cli/jncvp.inc), with the
arguments, checks and results of the R functions of the same names. A
Python function given where R takes a function (``abcbf()``'s ``sim0``,
``sim1`` and ``dist``, ``rul()``'s ``expr``, ``optbs()``'s ``fit`` and
``perf`` in ``_rsk``) is called back by the core (clab_jrunf()) with
plain Python values (numbers, lists, dicts of columns); an exception it
raises is the error of the call, chained to it (``abcbf()``), a dropped
resample (``optbs()``) or a rule that could not be evaluated
(``valrules()``); a KeyboardInterrupt stops the call. The random draws
of the core are those of R's generator, so a seed gives R's draws."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cxsim(reps: Any = 200, n: Any = 2000, beta: Any = 0.26236426446749106, ncl: Any = 24,
          sdcl: Any = 1, theta: Any = 2, b0: Any = -2.5, conf: Any = 0, seed: Any = 1) -> Any:
    r"""Simulation of the alert complexity estimators.

    Arguments and result as R's ``cxsim()`` (``beta`` defaults to
    :math:`\log 1.3`).

    Notes
    -----
    Each of ``reps`` tables has :math:`n` person-years; person-year
    :math:`i` falls in cluster :math:`c(i)` drawn uniformly from ``ncl``,
    with intercept :math:`u_c \sim N(0, \sigma^2)` (:math:`\sigma` =
    ``sdcl``), age group 18 to 24, 25 to 49 or 50+ with probabilities
    0.15, 0.74, 0.11 (:math:`a_i`, :math:`o_i` the indicators of the first
    and last), male with probability 0.9 (:math:`m_i`) and an unobserved
    :math:`z_i \sim N(0, 1)`; with :math:`\gamma` = ``conf``,

    .. math::

        \operatorname{logit} P(x_i = 1) = -2 + 0.3 a_i + 0.2 m_i +
        0.5 u_{c(i)} + \gamma z_i, \qquad
        \log \mu_i = b_0 + \beta x_i + 0.2 o_i - 0.1 m_i + u_{c(i)} + \gamma z_i,

    and the count is negative binomial with mean :math:`\mu_i` and
    variance :math:`\mu_i + \mu_i^2/\theta`. The draws are R's
    (``set.seed(seed)``; ``sample.int``, ``rnorm``, ``sample(prob=)``,
    ``rbinom``, ``rnbinom(mu=)`` in that order) made by the core. The
    estimators of :math:`\beta`: ``crude`` (Poisson log rate ratio of
    :math:`x` alone), ``mixed`` (``cntmix()`` with the covariates and the
    cluster, negative binomial, Wald interval), ``matched``
    (``cxvol(yterm=False, fam="nb")``). Over the :math:`R` fitted
    replicates, ``bias`` :math:`= \bar{\hat\beta} - \beta`, ``sd`` the
    standard deviation of the :math:`\hat\beta_r` (divisor :math:`R-1`),
    ``rmse`` :math:`= \sqrt{R^{-1}\sum_r(\hat\beta_r-\beta)^2}`, ``cover``
    the share of 95% intervals holding :math:`\beta`. The fits are those
    of the core's ``cntmix()``, which agree with R's to the stopping rule
    of BFGS (about 1e-5), not to the last digit.

    References
    ----------
    Ruhela, V. S. (2026). Alert complexity and placement volatility in
    Ontario restrictive confinement data. Major research paper, Centre for
    Criminology and Sociolegal Studies, University of Toronto.

    Examples
    --------
    >>> r = cxsim(reps=1, n=100, ncl=5, b0=0, seed=1)
    >>> list(r["res"]["est"])
    ['crude', 'mixed', 'matched']
    """
    return jcall("cxsim", reps=reps, n=n, beta=beta, ncl=ncl, sdcl=sdcl, theta=theta, b0=b0,
                 conf=conf, seed=seed)


def abcbf(obs: Any, sim0: Any, sim1: Any, n: Any = 1e4, q: Any = 0.01, tol: Any = None,
          prior: Any = (0.5, 0.5), dist: Any = None, seed: Any = None) -> Any:
    r"""Bayes factor by approximate Bayesian computation.

    Arguments and result as R's ``abcbf()``. ``sim0`` and ``sim1`` are
    Python functions of ``n`` (an int) returning ``n`` summaries (a
    sequence of ``n`` numbers when ``obs`` is one number, else ``n`` rows
    of ``len(obs)`` numbers), or a built-in simulator of the core:
    ``{"norm": {"mean": m, "sd": s}}``, ``{"pois": {"mean": m}}`` or
    ``{"binom": {"size": k, "prob": p}}`` (independent coordinates,
    drawn on the core's stream; one coordinate draws what R's
    ``function(n) rnorm(n, m, s)`` draws). ``dist`` is None (Euclidean),
    a function of the observed summary and the list of simulated rows
    returning one distance per row, or ``"manhattan"`` / ``"max"``.
    ``seed`` None draws a seed from the operating system.

    Notes
    -----
    :math:`N_0 \sim \mathrm{Bin}(N, \pi_0)` iterations draw :math:`H_0` and
    :math:`N_1 = N - N_0` draw :math:`H_1`; with :math:`d_i` the distance
    of simulated summary :math:`i` from the observed one and
    :math:`A_h(t) = \#\{i: H^{(i)} = H_h, d_i \le t\}`,

    .. math::

        \widehat{\mathrm{BF}}(t) = \frac{A_0(t)}{A_1(t)}\frac{\pi_1}{\pi_0},
        \qquad \widehat{\mathrm{rr}}(t) = \frac{A_0(t)/N_0}{A_1(t)/N_1},

    at ``tol`` or the type-1 quantile ``q`` of the :math:`N` distances
    (Neumann, Hendricks and Ausdemore 2021, sec. 13.4.3, eq. 13.13). As
    :math:`N\to\infty` then :math:`t\to 0` it tends to the Bayes factor
    of the summaries, which is that of the data only for a summary
    sufficient across both propositions. No standard error is given.

    References
    ----------
    Neumann, C., Hendricks, J. and Ausdemore, M. (2021). Statistical
    support for conclusions in fingerprint examinations. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), Handbook of Forensic
    Statistics, 277-324. Chapman and Hall/CRC.

    Examples
    --------
    >>> r = abcbf(0.8, {"norm": {"mean": 1}}, {"norm": {"mean": 0}}, n=2000, q=0.05, seed=1)
    >>> sorted(r["n"])
    ['h0', 'h1']
    """
    # a tuple becomes a JSON array; anything else goes to the core's check
    pr = list(prior) if isinstance(prior, tuple) else prior
    return jcall("abcbf", obs=obs, sim0=sim0, sim1=sim1, n=n, q=q, tol=tol, prior=pr,
                 dist=dist, seed=seed)


def rul(name: Any, expr: Any, col: Any = None, sev: Any = ("warning", "fatal"), msg: Any = None) -> Any:
    r"""Declare a rule a table must satisfy, for ``valrules()``.

    Arguments and result as R's ``rul()``. ``expr`` is a Python function
    of the column (a list, None for a missing value) or, with ``col``
    None, of the table (a dict of columns), returning True/False for the
    table or one per row (None or a missing answer fails the row); or the
    core's built-in comparison ``{"cmp": op, "val": v, "napass": True}``
    (op one of ``==``, ``!=``, ``<``, ``<=``, ``>``, ``>=``) of a column
    with ``v``, which needs ``col``. The rule returned holds ``expr``
    itself.

    Notes
    -----
    ``valrules()`` calls ``expr`` once per table. A function that raises
    gives the failure "... (the rule could not be evaluated: ...)"; one
    that returns something not logical gives "... (the rule returned
    numeric, not TRUE or FALSE)" with R's class name. A rule for a column
    the table lacks is skipped (van der Loo and de Jonge 2021).

    References
    ----------
    van der Loo, M. P. J. and de Jonge, E. (2021). Data validation
    infrastructure for R. Journal of Statistical Software, 97(10), 1-31.
    doi:10.18637/jss.v097.i10

    Examples
    --------
    >>> from crimlab import valrules
    >>> r = rul("age_ok", lambda v: [x is None or x >= 0 for x in v], col="age")
    >>> list(valrules({"age": [34, -1, None]}, [r]))
    ['age_ok']
    """
    r = jcall("rul", name=name, expr=expr, col=col, sev=list(sev) if isinstance(sev, tuple) else sev,
              msg=msg)
    if callable(expr):
        r["expr"] = expr
    return r


def ncvplt(x: Any, y: Any = None, type: Any = ("trend", "cmp")) -> Any:  # noqa: A002
    r"""The rows of the NCVS trend or comparison plot.

    Arguments and result as R's ``ncvplt()``: what R's plot draws (and
    returns invisibly). ``plotsvg("ncvplt", {...})`` draws it as SVG.

    Notes
    -----
    ``"trend"``: the estimate of each year or pool of a result of
    ``ncvrt()``, ``ncvpc()`` or ``ncvst()`` (its ``est``) with ``lo``,
    ``hi``, its group (``series``) and ``flag`` (BJS's "interpret with
    care"). ``"cmp"``: the percent relative standard errors ``cv`` (or the
    p-values ``p`` when both results have them) of ``x`` and of ``y`` row
    by row, drawn against the line of equality (Williams et al. 2015,
    exhibits 2.3A-2.6A).

    References
    ----------
    Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
    Smiley-McDonald, H. and Krebs, C. (2015). Evaluation of Direct Variance
    Estimation, Estimate Reliability, and Confidence Intervals for the
    National Crime Victimization Survey. NCJ 249242. Bureau of Justice
    Statistics.

    Examples
    --------
    >>> r = ncvplt({"year": [2019, 2020], "rate": [20.1, 18.4], "lo": [18, 16], "hi": [22, 21]})
    >>> list(r)
    ['x', 'series', 'y', 'lo', 'hi', 'flag']
    """
    return jcall("ncvplt", x=x, y=y, type=list(type) if isinstance(type, tuple) else type)
