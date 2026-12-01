# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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


    .. rdoc begin

    Parameters
    ----------
    reps
        The replicates: a whole number from 1 to 10000000. Default ``200``.
    n
        The person-years of each table: a whole number from 50 to 10000000. Default
        ``2000``.
    beta
        The log rate ratio of ``cx``, from -20 to 20. Default ``log(1.3)``.
    ncl
        The clusters (a whole number from 2 to ``n / 10``) and the standard deviation of
        their intercepts (from 0 to 10). Defaults ``ncl = 24``, ``sdcl = 1``.
    sdcl
        The clusters (a whole number from 2 to ``n / 10``) and the standard deviation of
        their intercepts (from 0 to 10). Defaults ``ncl = 24``, ``sdcl = 1``.
    theta
        The negative binomial dispersion (the size): above 0; a larger value is closer
        to Poisson. Default ``2``.
    b0
        The intercept of the log mean, from -20 to 20. Default ``-2.5``.
    conf
        0, or the effect of the unobserved trait, from -20 to 20. Default ``0``.
    seed
        The seed of the whole run, set once before the first table is drawn: one whole
        number. The session's own random stream is left as it was. Default ``1``.

    Returns
    -------
    An object of class ``cxsim``, a list: ``res``, one row per estimator (``est``,
    ``bias``, ``sd``, ``rmse``, ``cover``, ``ok`` the replicates fitted); ``draws``,
    every replicate's estimates (``est`` the estimator, ``b`` the log rate ratio,
    ``lo`` and ``hi`` its 95% interval); and the settings ``beta``, ``n``, ``reps`` and
    ``conf``.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Person-year :math:`i` falls in cluster :math:`c(i)`, drawn uniformly from the
    ``ncl``, with intercept :math:`u_c \sim N(0, \sigma^2)`, :math:`\sigma` = ``sdcl``;
    its age group is 18 to 24, 25 to 49 or 50+ with chances 0.15, 0.74 and 0.11, it is
    male with chance 0.9, and :math:`z_i \sim N(0, 1)` is the unobserved trait. With
    :math:`\gamma` = ``conf``,

    .. math::

       \mathrm{logit}\, P(x_i = 1) = -2 + 0.3\, a_i + 0.2\, m_i + 0.5\, u_{c(i)} + \gamma z_i,

    .. math::

       \log \mu_i = b_0 + \beta x_i + 0.2\, o_i - 0.1\, m_i + u_{c(i)} + \gamma z_i,

    with :math:`x_i` the treatment ``cx``, :math:`a_i` and :math:`o_i` 1 for the groups
    18 to 24 and 50+, :math:`m_i` 1 for male; the count is negative binomial with mean
    :math:`\mu_i` and variance :math:`\mu_i + \mu_i^2 / \theta`, :math:`\theta` =
    ``theta``.

    The estimators: ``crude``, the Poisson log rate ratio of ``cx`` alone; ``mixed``,
    ``cntmix()`` on the full table with the covariates (log rate ratio, Wald interval);
    ``matched``, ``cntmix()`` on the frame matched as in ``cxvol()``. The target is
    ``beta``, the log rate ratio given the covariates and the cluster, which the model
    holds constant (``proof()`` names the log-link identity). Results are ``bias``
    (mean estimate less ``beta``), ``sd``, ``rmse``, and ``cover``, the share of 95%
    intervals holding ``beta`` (``NA`` for ``crude``, which reports no interval). Each
    replicate is a fresh table from ``seed``; a fit that fails is left out and counted.
    Over the :math:`R` fitted replicates with estimates :math:`\hat\beta_r`:
    :math:`\mathrm{bias} = \bar{\hat\beta} - \beta`, ``sd`` the standard deviation of the
    :math:`\hat\beta_r` (divisor :math:`R - 1`) and
    :math:`\mathrm{rmse} = \sqrt{R^{-1} \sum_r (\hat\beta_r - \beta)^2}`.

    **Algorithm**

    For :math:`r = 1, \dots, R` (``reps``): draw a table as above (the draws of the section
    Random draws), fit the three estimators, record :math:`\hat\beta_r` and whether the
    interval holds :math:`\beta`; a replicate whose fit fails is skipped and counted.
    Then the summaries above over the fitted replicates. Cost :math:`R` times three
    fits of ``cntmix()`` (the matched one on the smaller frame). The Monte Carlo
    standard error of ``bias`` is about ``sd / sqrt(R)`` and of ``cover`` about
    ``sqrt(cover (1 - cover) / R)``.

    **Assumptions**

    The results hold for this model only. They show how the estimators behave when the
    model is true (or, with ``conf``, wrong in one known way); they do not show that
    the model fits a real table.

    Errors: ``reps``, ``n`` or ``ncl`` not whole numbers in their ranges; ``beta``,
    ``b0``, ``conf`` or ``sdcl`` out of their ranges; ``theta`` not above 0; ``seed``
    not one whole number.

    **Random draws**

    The tables are drawn by the package's C++ core on its copy of R's generator: the
    Mersenne-Twister seeded as ``set.seed(seed)`` seeds it (past 2147483647 as the
    package's other functions set it), uniforms as ``runif()``, normals by inversion
    (Wichura's AS241 with R's coefficients), ``sample.int()`` by rejection sampling,
    ``sample(prob = )`` by inversion over the probabilities sorted into decreasing order,
    ``rbinom()`` by inversion of the distribution function (BTPE of Kachitvichyanukul
    and Schmeiser 1988 from :math:`n \min(p, 1 - p) = 30`), and ``rnbinom(mu = )`` as a Poisson
    draw (Ahrens and Dieter 1982) at a gamma mean (Ahrens and Dieter 1982) of shape
    :math:`\theta` and scale :math:`\mu_i / \theta`, in the order R's own functions drew
    them: the tables, and so every result, are those of R's functions after
    ``set.seed(seed)`` (the package's tests compare them draw for draw). The command
    line and the Python, Go, Rust, Java and JavaScript packages draw the same tables
    from the same seed and fit them with the C++ ``cntmix()`` and ``cxvol()``, whose
    estimates agree with R's to the stopping rule of BFGS (about :math:`10^{-5}`), not
    to the last digit.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    Kachitvichyanukul, V. and Schmeiser, B. W. (1988). Binomial random variate
    generation. *Communications of the ACM*, 31(2), 216-222.
    `https://doi.org/10.1145/42372.42381 <https://doi.org/10.1145/42372.42381>`__

    Ahrens, J. H. and Dieter, U. (1982). Computer generation of Poisson deviates from
    modified normal distributions. *ACM Transactions on Mathematical Software*, 8(2),
    163-179. `https://doi.org/10.1145/355993.355997
    <https://doi.org/10.1145/355993.355997>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    obs
        The observed summary :math:`\eta(e_u)`: a numeric vector.
    sim0
        Simulators under :math:`H_0` and :math:`H_1`: functions of one argument ``n``
        returning ``n`` simulated summaries, as the rows of a numeric matrix with
        ``length(obs)`` columns (or a vector of ``n`` numbers when ``obs`` is one
        number). Each draws its parameters from their prior and then the data.
    sim1
        Simulators under :math:`H_0` and :math:`H_1`: functions of one argument ``n``
        returning ``n`` simulated summaries, as the rows of a numeric matrix with
        ``length(obs)`` columns (or a vector of ``n`` numbers when ``obs`` is one
        number). Each draws its parameters from their prior and then the data.
    n
        :math:`N`, the number of iterations: a whole number at least 2. Default
        ``10000``.
    q
        The share of all draws accepted: one number strictly between 0 and 1 (not read
        when ``tol`` is given). Default ``0.01``.
    tol
        ``NULL`` (the ``q`` quantile of the distances), or the tolerance :math:`t`: one
        number at least 0.
    prior
        :math:`(\pi_0, \pi_1)`: two positive numbers, scaled to sum to 1. Default
        ``c(0.5, 0.5)``.
    dist
        ``NULL`` for the Euclidean distance, or a function of the observed summary and
        the matrix of simulated summaries returning one distance per row.
    seed
        ``NULL`` (the session's stream, which is then left where the draws end), or a
        seed for R's generator (the caller's stream is restored).

    Returns
    -------
    A list: ``bf`` and ``rr`` at the tolerance, ``tol``, ``acc`` (named ``h0``, ``h1``:
    :math:`A_0, A_1`), ``n`` (named ``h0``, ``h1``: :math:`N_0, N_1`) and ``prof``, a
    data frame of ``q``, ``tol``, ``a0``, ``a1``, ``bf`` and ``rr``.

    .. rdoc end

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
    (Neumann, Hendricks and Ausdemore 2020, sec. 13.4.3, eq. 13.13). As
    :math:`N\to\infty` then :math:`t\to 0` it tends to the Bayes factor
    of the summaries, which is that of the data only for a summary
    sufficient across both propositions. No standard error is given.


    .. rdoc begin

    From the R help page:

    Errors: simulators that are not functions or return the wrong shape or non-finite
    values; ``prior`` not two positive numbers; distances that are not finite numbers
    at least 0.

    The user's functions run apart from the calling code: a restart or a calling
    handler established outside the call cannot be reached from inside them; an error
    or an interrupt in them is passed on unchanged once the core has stopped.

    **Setting and notation**

    Two propositions :math:`H_0` and :math:`H_1` (for fingerprints, the same-source
    proposition and the different-source one) with prior probabilities
    :math:`\pi_0, \pi_1` (``prior``). Under :math:`H_h` the data arise from
    :math:`f(e \mid \theta)` with :math:`\theta \sim \pi(\theta \mid H_h)`; the user's
    simulator ``sim0`` or ``sim1`` does both draws and returns the summary
    :math:`\eta(e^*)` of each pseudo-observation. :math:`\eta(e_u)` (``obs``) is the
    summary of the observed trace and :math:`\kappa` a distance between summaries
    (``dist``; Euclidean by default).

    **Estimator**

    :math:`N` iterations; :math:`N_0 \sim \mathrm{Bin}(N, \pi_0)` of them draw :math:`H_0`
    and :math:`N_1 = N - N_0` draw :math:`H_1` (the same as drawing the proposition at each
    iteration). With :math:`d_i = \kappa(\eta(e_u), \eta(e^{*(i)}))` and the accepted
    counts :math:`A_h(t) = \#\{i : H^{(i)} = H_h, d_i \le t\}`,

    .. math::

       \widehat{\mathrm{BF}}_{abc}(t) = \frac{A_0(t)}{A_1(t)} \cdot \frac{\pi_1}{\pi_0}

    (eq. 13.13 at finite :math:`N` and tolerance :math:`t`), and the ratio of
    acceptance rates

    .. math::

       \widehat{\mathrm{rr}}(t) = \frac{A_0(t) / N_0}{A_1(t) / N_1},

    which is :math:`\mathrm{ROC}(p) / p` at the false-positive rate :math:`p = A_1(t) / N_1`
    of eq. 13.14 (Hendricks et al. 2019); the two differ only through :math:`N_0 / N_1`
    versus :math:`\pi_0 / \pi_1`. The tolerance is ``tol`` when given, otherwise the
    ``q`` quantile (type 1, an observed distance) of all :math:`N` distances. When
    :math:`A_1(t) = 0` the estimates are ``Inf`` (``NaN`` when :math:`A_0(t)` is 0 too).
    ``prof`` gives both at a range of tolerances (the quantiles 0.001, 0.002, 0.005,
    0.01, 0.02, 0.05, 0.1, 0.2 of the distances) to show whether they have settled as
    :math:`t` decreases.

    **Algorithm**

    :math:`N_0` is drawn by the package's C++ core as R's ``rbinom(1, N, pi0)`` draws it
    (inversion of the distribution function below :math:`N \min(\pi_0, 1 - \pi_0) = 30`, BTPE
    of Kachitvichyanukul and Schmeiser (1988) from 30, the corrected Stirling term of R
    4.7), from the session's stream (set from ``seed`` when it is given), which then
    passes on to ``sim0(N0)`` and ``sim1(N - N0)``: the draws of R's own ``rbinom()``
    followed by the simulators. (With ``RNGkind()`` not the default, the core draws
    :math:`N_0` from its own copy of the default generator, seeded from the session's
    stream.) The distances, the quantile and the counts are computed in the core;
    ``sim0``, ``sim1`` and ``dist`` are called back from it, and an error in them is
    that error. Then :math:`O(N k)` work for :math:`k` = ``length(obs)`` beyond the
    simulations, and :math:`O(N \log N)` for the sort.

    Outside R (the command line, Python, Go, Rust, Java, JavaScript) the same core
    runs: ``sim0``, ``sim1`` and ``dist`` are functions of that language, or the
    built-in simulators ``{"norm": {"mean": m, "sd": s}}``, ``{"pois": {"mean": m}}`` and
    ``{"binom": {"size": k, "prob": p}}`` (independent coordinates, drawn on the core's
    stream after :math:`N_0`, row by row: one coordinate draws what
    ``function(n) rnorm(n, m, s)``, ``rpois(n, m)`` or ``rbinom(n, k, p)`` draws in R) and
    the distances ``"manhattan"`` and ``"max"``; a seed left out there is drawn from
    the operating system.

    **Properties and assumptions**

    As :math:`N \to \infty` and then :math:`t \to 0` the estimate tends to the Bayes factor
    of the summaries, :math:`f(\eta(e_u) \mid H_0) / f(\eta(e_u) \mid H_1)`; that equals the
    Bayes factor of the data only when :math:`\eta` is sufficient across both
    propositions (Didelot et al. 2011; Robert et al. 2011). At a fixed :math:`t > 0` it
    is the ratio of the probabilities of a ball of radius :math:`t`, biased towards 1
    as :math:`t` grows; with few acceptances it is noisy. No standard error is given;
    rerun with other seeds or look at ``prof``. The cost is :math:`N` simulations and
    distances.

    **References**

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 277-324. Chapman and
    Hall/CRC, Boca Raton. Section 13.4.3. `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    Kachitvichyanukul, V. and Schmeiser, B. W. (1988). Binomial random variate
    generation. *Communications of the ACM*, 31(2), 216-222.
    `https://doi.org/10.1145/42372.42381 <https://doi.org/10.1145/42372.42381>`__

    Didelot, X., Everitt, R. G., Johansen, A. M. and Lawson, D. J. (2011).
    Likelihood-free estimation of model evidence. *Bayesian Analysis*, 6(1), 49-76.
    `https://doi.org/10.1214/11-BA602 <https://doi.org/10.1214/11-BA602>`__

    Robert, C. P., Cornuet, J.-M., Marin, J.-M. and Pillai, N. S. (2011). Lack of
    confidence in approximate Bayesian computation model choice. *Proceedings of the
    National Academy of Sciences*, 108(37), 15112-15117.
    `https://doi.org/10.1073/pnas.1102900108
    <https://doi.org/10.1073/pnas.1102900108>`__

    Hendricks, J. H., Neumann, C. and Saunders, C. P. (2019). A ROC-based approximate
    Bayesian computation algorithm for model selection: application to fingerprint
    comparisons in forensic science. Technical report, arXiv:1803.10121.
    `https://doi.org/10.48550/arXiv.1803.10121
    <https://doi.org/10.48550/arXiv.1803.10121>`__

    .. rdoc end

    References
    ----------
    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
    support for conclusions in fingerprint examinations. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), Handbook of Forensic
    Statistics, 277-324. Chapman and Hall/CRC. doi:10.1201/9780367527709-13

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


    .. rdoc begin

    Parameters
    ----------
    name
        The rule's name: one non-empty string. It names the rule in the result.
    expr
        A function of one argument that returns ``TRUE``/``FALSE`` for the table or one
        logical value per row.
    col
        The column the rule reads, or ``NULL`` (the default) for a rule on the whole
        data frame.
    sev
        ``"warning"`` (the default) or ``"fatal"``: how serious a failure is.
        ``valrules()`` records it; the caller decides what follows.
    msg
        The message of a failure, or ``NULL`` for ``"Rule '<name>' failed"``.

    Returns
    -------
    ``rul()`` an object of class ``clrule``, a list: ``rule`` (``"fn"``), ``name``,
    ``col`` (when given), ``sev``, ``msg`` and ``expr``. ``valrules()`` an object of
    class ``valrules``: a list with one element per failed rule, named by the rule,
    each a list of ``severity`` and ``message`` (one string each) and, for a row-wise
    rule, ``nfail`` (integer, the number of failing rows) and ``rows`` (integer row
    numbers, the first ten of them), with the attribute ``nrule`` (integer, the rules
    run). A table that passes every rule gives an empty list.

    .. rdoc end

    Notes
    -----
    ``valrules()`` calls ``expr`` once per table. A function that raises
    gives the failure "... (the rule could not be evaluated: ...)"; one
    that returns something not logical gives "... (the rule returned
    numeric, not TRUE or FALSE)" with R's class name. A rule for a column
    the table lacks is skipped (van der Loo and de Jonge 2021).


    .. rdoc begin

    From the R help page:

    The function ``expr`` receives the column ``col`` as a vector, or the whole data
    frame when ``col`` is ``NULL``. It returns either one ``TRUE`` or ``FALSE`` for the
    table, or one value per row; in the row-wise form a missing answer counts as a
    failure, since a rule that cannot decide has not been met. A rule for a column the
    table does not have is skipped. A rule whose function stops with an error, or
    returns something that is not logical, is reported as a failure that says so: a
    broken rule never passes silently. Two rules of one name leave one entry, the later
    one.

    A ready-made rule holds no function: it is a list of its kind (``rule``) and what
    it was given, and ``valrules()`` also takes it written by hand, as
    ``list(rule = "btw", col = "year", lo = 2000, hi = 2026)``. That form is the one the other
    languages of the package use, where ``valrules()`` and the ready-made rules exist
    too. There ``rul()`` takes a function of that language (Python, Go, Rust, Java,
    JavaScript), which the C++ core calls with the column (or the table) and which
    answers as here; the command line, which cannot pass a function, takes the
    comparison ``{"cmp": "<op>", "val": v, "napass": true}`` of the column with ``v`` (op
    one of ``==``, ``!=``, ``<``, ``<=``, ``>``, ``>=``; ``v`` one number, or one
    string for ``==`` and ``!=``; a missing value passing when ``napass``), the form of
    ``function(v) is.na(v) | v >= 0`` and the like. A rule of ``rul()`` written by hand in R
    (not made by ``rul()``) is refused.

    Errors: a ``name`` or ``col`` that is not one non-empty string; ``expr`` not a
    function; ``sev`` not ``"warning"`` or ``"fatal"``; ``data`` not a data frame;
    ``rules`` not a rule or a list of rules.

    **References**

    van der Loo, M. P. J. and de Jonge, E. (2021). Data validation infrastructure for
    R. *Journal of Statistical Software*, 97(10), 1-31.
    `https://doi.org/10.18637/jss.v097.i10 <https://doi.org/10.18637/jss.v097.i10>`__

    de Jonge, E. and van der Loo, M. (2018). *Statistical Data Cleaning with
    Applications in R*. Wiley. `https://doi.org/10.1002/9781118897126
    <https://doi.org/10.1002/9781118897126>`__

    .. rdoc end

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


    .. rdoc begin

    Returns
    -------
    Invisibly, a data frame of the data drawn: for ``"trend"``, ``x`` (the year or
    pool), ``series`` (the group), ``y`` (the estimate, in the unit above), ``lo``,
    ``hi`` and ``flag`` (logical); for ``"cmp"``, ``x`` and ``y`` (numeric, the two
    methods' values row by row).

    .. rdoc end

    Notes
    -----
    ``"trend"``: the estimate of each year or pool of a result of
    ``ncvrt()``, ``ncvpc()`` or ``ncvst()`` (its ``est``) with ``lo``,
    ``hi``, its group (``series``) and ``flag`` (BJS's "interpret with
    care"). ``"cmp"``: the percent relative standard errors ``cv`` (or the
    p-values ``p`` when both results have them) of ``x`` and of ``y`` row
    by row, drawn against the line of equality (Williams et al. 2015,
    exhibits 2.3A-2.6A).


    .. rdoc begin

    From the R help page:

    ``type = "trend"`` draws the estimate of each year (or pool) of ``x``, a result of
    ``ncvrt()`` or ``ncvpc()``, with its interval, one line per group; an estimate
    whose ``flag`` is set carries a "!", the mark of BJS's tables ("Interpret data with
    caution", Tapp and Coen 2025), explained in the key. A result of ``ncvst()`` draws
    its ``est``: each area over the periods, flagged by the criteria of the state-level
    guide.

    ``type = "cmp"`` puts the percent relative standard errors (``cv``) of ``y`` against
    those of ``x``, row by row, with the 45-degree line of equality: estimates on the
    line have the same precision by both methods (Williams et al. 2015, exhibits 2.3A,
    2.3B and 2.4A, Taylor against GVF or replication). When both results have p-values
    (``p``, from ``ncvdf()`` or ``ncvgvf()`` with ``test = TRUE``), the p-values are
    compared instead (exhibits 2.5A and 2.6A). The two results must hold the same
    estimates in the same order.

    Outside R (the command line, Python, Go, Rust, Java, JavaScript) ``ncvplt()``
    returns the rows drawn, and ``plotsvg("ncvplt", args)`` draws them as an SVG
    document with the package's style, the intervals as bands.

    What is drawn. ``"trend"``: horizontal axis the year (or the pool of years,
    labelled "Years"); vertical axis the estimate in the unit of the first of the
    columns ``rate`` (per 1,000), ``total`` (victimizations), ``pc`` (percent of
    victimizations), ``prev`` (percent victimized) or ``incident`` (incidents) that
    ``x`` has; one line with points per group (``series``), the groups offset sideways
    by 0.06 of a year so their intervals do not overlap; each interval a vertical
    segment from ``lo`` to ``hi``, drawn only where both are finite; the key at the top
    right when there are groups or flags. ``"cmp"``: one point per row, ``x``'s value
    horizontally and ``y``'s vertically, both percent relative standard errors (from 0
    to the largest) or both p-values (from 0 to 1), with the dashed line :math:`y = x`;
    no key.

    The plot draws with the package's style (``plotopt()``, ``blpal()``): groups differ
    in colour, line type and point shape; the graphics parameters are restored on exit.

    Errors: ``x`` (or ``y``) not a result of these functions with the columns the plot
    needs; ``y`` missing for ``type = "cmp"``, or with other rows than ``x``; those of
    the style options.

    **References**

    Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
    Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
    Estimation, Estimate Reliability, and Confidence Intervals for the National Crime
    Victimization Survey*. NCJ 249242. Bureau of Justice Statistics, Washington, DC.

    Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ 310547.
    Bureau of Justice Statistics, Washington, DC.

    .. rdoc end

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
