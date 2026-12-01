# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Forensic statistics of 0.1.0 through clab_jrun() (cli/jfra.inc): the
functions of R of the same names, as in ``_j``. Each takes the arguments of
the R function with the same defaults (None for an argument left out); the
result is that of R. A function that draws needs ``seed`` outside R."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def lrfpp(m: Any, f: Any, fn: Any = 0) -> Any:
    r"""Likelihood ratio of a reported match with a laboratory error rate.

    The arguments and the result are those of R's ``lrfpp()``.


    .. rdoc begin

    Parameters
    ----------
    m
        The match probability: numbers above 0, at most 1.
    f
        The false positive probability: numbers from 0, below 1.
    fn
        The false negative probability: numbers from 0, below 1. Default ``0``.

    Returns
    -------
    A data frame, one row per case: ``m``, ``f``, ``fn``, ``lr`` and ``log10lr``.

    Errors: an input that is not numbers in its range, or of a length other than 1 and
    the longest.

    .. rdoc end

    Notes
    -----
    :math:`H_p`: the person of interest is the source; :math:`H_d`: an
    unrelated person is. With match probability :math:`m`, false positive
    probability :math:`f` and false negative probability :math:`f_n`, all
    given,

    .. math:: \mathrm{LR} = \frac{1 - f_n}{m (1 - f_n) + f (1 - m)},

    Thompson, Taroni and Aitken (2003) when :math:`f_n = 0`; the ratio never
    exceeds :math:`(1 - f_n) / (f (1 - m))`. No interval: pass the ends of an
    interval for :math:`f` as further values. Aitken and Taroni (2020),
    Handbook of Forensic Statistics, sec. 1.8.3.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`H_p`: the person of interest is the source of the trace; :math:`H_d`: an
    unknown, unrelated person is. :math:`R` is the event that the laboratory reports a
    match. :math:`m` is the match probability (the chance that the true source's
    profile is the same as the person of interest's under :math:`H_d`, as ``gtmp()``
    gives it), :math:`f = P(R \mid \text{profiles differ})` the false positive probability
    and :math:`f_n = 1 - P(R \mid \text{profiles agree})` the false negative probability. All
    three are fixed numbers given by the user.

    **Estimator**

    Under :math:`H_p` the profiles agree, so :math:`P(R \mid H_p) = 1 - f_n`. Under
    :math:`H_d` the profiles agree with chance :math:`m` and the match is then reported
    with chance :math:`1 - f_n`, or they differ and a match is reported falsely with
    chance :math:`f`:

    .. math::

       \mathrm{LR} = \frac{P(R \mid H_p)}{P(R \mid H_d)} = \frac{1 - f_n}{m (1 - f_n) + f (1 - m)}.

    With :math:`f_n = 0` this is :math:`1 / (m + f(1 - m))` of Thompson, Taroni and Aitken
    (2003); the ratio never exceeds :math:`(1 - f_n) / (f (1 - m))` and, as :math:`m \to 0`,
    tends to :math:`(1 - f_n)/f`.

    **Variance and intervals**

    None: the inputs are taken as known. To carry the uncertainty of an error rate
    estimated from a proficiency or black-box study, pass the ends of its interval
    (from ``bbxerr()`` or ``smlci()``) as further values of ``f``: the ratio decreases
    in :math:`f`, so the upper end of :math:`f` gives the lower end of the ratio.

    **Assumptions**

    The false positive probability applies to this case (proficiency results need not)
    and is the same for every case of the laboratory; its value is an input (from
    proficiency tests, say), and its uncertainty is not carried. A false positive is
    equally likely whatever the true source's profile; the reported match and the
    coincidental match are the only routes to :math:`R`; relatives of the person of
    interest are not among the alternatives.

    **Edge cases**

    Inputs are recycled to the longest; each must have length 1 or that length.
    :math:`m` must be above 0 (a match probability of 0 is no probability), :math:`f`
    and :math:`f_n` below 1, so the denominator is positive. With :math:`f = 0` the
    result is :math:`1/m`.

    **Relation to other functions**

    ``gtmp()`` gives :math:`m` and its reciprocal, the ratio with :math:`f = 0`;
    ``lrpost()`` turns the ratio into a posterior probability.

    **Algorithm**

    The closed form above, element by element (arguments recycled).

    **References**

    Thompson, W. C., Taroni, F. and Aitken, C. G. G. (2003). How the probability of a
    false positive affects the value of DNA evidence. *Journal of Forensic Sciences*,
    48(1), 47-54. `https://doi.org/10.1520/JFS2001171
    <https://doi.org/10.1520/JFS2001171>`__

    Aitken, C. and Taroni, F. (2020). The history of forensic inference and statistics:
    a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 1, section 1.8.3. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-1
    <https://doi.org/10.1201/9780367527709-1>`__

    .. rdoc end

    Examples
    --------
    >>> round(lrfpp(m=1e-9, f=1e-3)['lr'][0], 3)
    999.999
    """
    return jcall("lrfpp", m=m, f=f, fn=fn)


def hapmp(x: Any, n: Any, theta: Any = 0, mthd: Any = "aug", level: Any = 0.95) -> Any:
    r"""Match probability of a Y-STR or mitochondrial haplotype.

    The arguments and the result are those of R's ``hapmp()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The number of copies of the haplotype in the database: whole numbers from 0.
    n
        The size of the database: whole numbers from 1, not below ``x``.
    theta
        The coancestry coefficient: one number from 0, below 1. Default ``0``.
    mthd
        ``"aug"``, ``"count"`` or ``"cp"``, as in Details. Default ``"aug"``.
    level
        The one-sided confidence level of ``"cp"``: one number in (0, 1). Default
        ``0.95``.

    Returns
    -------
    A data frame, one row per case: ``x``, ``n``, ``pi`` (the estimate of
    :math:`\pi_A`), ``mp`` (the match probability), ``lr`` (its reciprocal) and
    ``log10lr``.

    Errors: counts that are not whole numbers in range; ``x`` of 0 with ``"count"``;
    ``theta`` or ``level`` out of range.

    .. rdoc end

    Notes
    -----
    Equation 11.4 of Weir (2020): :math:`P(A \mid A) = \theta + (1 - \theta)
    \hat\pi_A`, with :math:`x` copies in a database of :math:`n`;
    :math:`\hat\pi_A = (x + 1)/(n + 1)` (``"aug"``), :math:`x / n`
    (``"count"``) or the one-sided Clopper-Pearson bound
    :math:`B^{-1}(\mathrm{level}; x + 1, n - x)` (``"cp"``, 1 when
    :math:`x = n`). The ratio is the reciprocal. Close relatives in the
    lineage are not covered.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A database of :math:`n` haplotypes holds :math:`x` copies of haplotype :math:`A`,
    the type of the person of interest (the person's own entry not counted).
    :math:`\pi_A` is the population proportion of :math:`A` and :math:`\theta` the
    chance that two haplotypes drawn from the population are identical by descent (for
    20 Y-STR loci of order :math:`10^{-5}`, Weir 2020).

    **Estimator**

    The match probability is equation 11.4 of Weir (2020),

    .. math::

       P(A \mid A) = \theta + (1 - \theta)\,\hat\pi_A,

    and the ratio is its reciprocal. ``mthd`` chooses :math:`\hat\pi_A`: ``"aug"``, the
    count with the person of interest's haplotype added, :math:`(x + 1)/(n + 1)`;
    ``"count"``, :math:`x / n` (needs :math:`x > 0`); ``"cp"``, the one-sided upper
    Clopper-Pearson bound at ``level``,

    .. math::

       \hat\pi_A = B^{-1}(\mathrm{level};\ x + 1,\ n - x),

    the quantile of the beta distribution (:math:`1 - (1 - \mathrm{level})^{1/n}` when
    :math:`x = 0`; 1 when :math:`x = n`). The bound is the largest proportion not rejected
    by the exact binomial test of one side, so the ratio it gives is a lower bound for
    the ratio at the population proportion with confidence ``level``.

    **Variance and intervals**

    None beyond ``"cp"``, which is itself the interval end.

    **Assumptions**

    The database is a random sample of the relevant population, and :math:`\theta`
    describes the relationship of the person of interest's lineage to that population.
    Close paternal (Y) or maternal (mtDNA) relatives share the haplotype by descent and
    are not covered.

    **Edge cases**

    Inputs are recycled to the longest length. :math:`x` may be 0 (an unseen haplotype)
    except with ``"count"``. For a haplotype never seen the match probability tends to
    :math:`\theta` as the database grows.

    **Relation to other functions**

    ``gtmp()`` is the autosomal counterpart, multiplied over loci; ``smlci()`` gives
    two-sided intervals for :math:`x / n`.

    **Algorithm**

    Closed forms case by case; the Clopper-Pearson bound by the beta quantile function
    (``qbeta``).

    **References**

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11,
    section 11.3.4, equation 11.4. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits
    illustrated in the case of the binomial. *Biometrika*, 26(4), 404-413.
    `https://doi.org/10.1093/biomet/26.4.404
    <https://doi.org/10.1093/biomet/26.4.404>`__

    .. rdoc end

    Examples
    --------
    >>> round(hapmp(x=0, n=200000, mthd="cp")['pi'][0] * 1e5, 3)
    1.498
    """
    return jcall("hapmp", x=x, n=n, theta=theta, mthd=mthd, level=level)


def lrverb(lr: Any, scale: Any = "enfsi") -> Any:
    r"""Verbal equivalents of likelihood ratios (ENFSI, Nordgaard, Jeffreys).

    The arguments and the result are those of R's ``lrverb()``.


    .. rdoc begin

    Parameters
    ----------
    lr
        Likelihood ratios: numbers from 0 (``Inf`` allowed, ``NA`` kept).
    scale
        ``"enfsi"`` (the default), ``"nordgaard"`` or ``"jeffreys"``.

    Returns
    -------
    A data frame, one row per ratio: ``lr``, ``log10lr``, ``grade`` (the band, signed
    by direction where the scale is), ``words`` (the verbal expression) and ``favours``
    (``"first"``, ``"second"`` or ``"neither"``).

    Errors: ``lr`` not numbers from 0; an unknown ``scale``.

    .. rdoc end

    Notes
    -----
    With :math:`a = |\log_{10}\mathrm{LR}|`: ENFSI bands 0 (:math:`a = 0`),
    (0, 1], (1, 2], (2, 3], (3, 4], (4, 6], above 6, signed by direction.
    Nordgaard et al. (2012), Table 1.2 of Aitken and Taroni (2020): +4 for
    :math:`\mathrm{LR} \ge 10^6`, +3 from 6000, +2 from 100, +1 from 6, 0 from
    1/6, -1 above 1/100, -2 above 1/6000 up to 1/100, -3 above
    :math:`10^{-6}`, -4 at or below; 1/100, in two bands of the printed
    table, is -2. Jeffreys (Table 1.1): grade 0 for :math:`\mathrm{LR} \le
    1`, grade :math:`g` for :math:`10^{(g-1)/2} < \mathrm{LR} \le 10^{g/2}`,
    5 above 100. A band cannot be read back as a number.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`\mathrm{LR} = P(E \mid H_1) / P(E \mid H_2)`, the ratio of the probabilities of the
    findings under the first and the second proposition;
    :math:`a = |\log_{10}\mathrm{LR}|`. A ratio above 1 supports the first proposition,
    below 1 the second.

    **Scales**

    ``"enfsi"`` (as given by Aitken and Taroni 2020, section 1.11, and as ``preslr()``
    bands it): no support at :math:`a = 0`; weak for :math:`0 < a \le 1`; moderate for
    :math:`1 < a \le 2`; moderately strong to 3; strong to 4; very strong to 6; extremely
    strong above 6. ``grade`` is 0 to 6, negative when the second proposition is
    supported.

    ``"nordgaard"`` (Table 1.2 of Aitken and Taroni 2020): +4 for
    :math:`\mathrm{LR} \ge 10^6`, +3 for :math:`6000 \le \mathrm{LR} < 10^6`, +2 for
    :math:`100 \le \mathrm{LR} < 6000`, +1 for :math:`6 \le \mathrm{LR} < 100`, 0 for
    :math:`1/6 \le \mathrm{LR} < 6`, :math:`-1` for :math:`1/100 < \mathrm{LR} < 1/6`,
    :math:`-2` for :math:`1/6000 < \mathrm{LR} \le 1/100`, :math:`-3` for
    :math:`10^{-6} < \mathrm{LR} \le 1/6000` and :math:`-4` for
    :math:`\mathrm{LR} \le 10^{-6}`. The printed table puts :math:`\mathrm{LR} = 1/100` in
    both :math:`-1` and :math:`-2`; it is given :math:`-2` here, the reciprocal of the
    band of 100.

    ``"jeffreys"`` (Table 1.1 of Aitken and Taroni 2020, from Jeffreys 1983), with
    Jeffreys's :math:`K` the ratio for the second proposition, :math:`K = 1/\mathrm{LR}`:
    grade 0 (second proposition supported) for :math:`\mathrm{LR} \le 1`; grade
    :math:`g = 1, \dots, 4` for :math:`10^{(g - 1)/2} < \mathrm{LR} \le 10^{g/2}` (not worth more
    than a bare mention, substantial, strong, very strong); grade 5 (decisive) above 100. The printed table uses strict inequalities and leaves the bounds unassigned;
    each bound goes to the lower grade here. The scale grades support for the first
    proposition only.

    **Edge cases**

    A ratio of 0 or ``Inf`` takes the extreme band; ``NA`` gives ``NA``.

    **Algorithm**

    :math:`a` computed for each ratio and its band looked up in the scale's table
    (closed intervals as stated above).

    **Assumptions**

    None: the words are a convention attached to the number.

    **References**

    Aitken, C. and Taroni, F. (2020). The history of forensic inference and statistics:
    a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 1, section 1.11, Tables 1.1 and
    1.2. Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-1
    <https://doi.org/10.1201/9780367527709-1>`__

    ENFSI (2015). *ENFSI Guideline for Evaluative Reporting in Forensic Science*.
    European Network of Forensic Science Institutes.

    Nordgaard, A., Ansell, R., Drotz, W. and Jaeger, L. (2012). Scale of conclusions
    for the value of evidence. *Law, Probability and Risk*, 11(1), 1-24.
    `https://doi.org/10.1093/lpr/mgr020 <https://doi.org/10.1093/lpr/mgr020>`__

    Jeffreys, H. (1983). *Theory of Probability* (3rd ed.). Clarendon Press, Oxford.

    .. rdoc end

    Examples
    --------
    >>> lrverb(lr=[0.002, 50])['grade']
    [-3.0, 2.0]
    """
    return jcall("lrverb", lr=lr, scale=scale)


def lrdec(lr: Any, prior: Any, rl: Any = None, alpha: Any = 0.001, astar: Any = 0.01) -> Any:
    r"""Identification, inconclusive or exclusion by expected utility.

    The arguments and the result are those of R's ``lrdec()``.


    .. rdoc begin

    Parameters
    ----------
    lr
        Likelihood ratios: numbers from 0 (``Inf`` allowed).
    prior
        The prior probability of the first proposition, strictly between 0 and 1: one
        value or one per ratio.
    rl
        ``NULL`` (the default) for no two-action rule, or the loss ratio :math:`r` of
        the two-action rule: one positive number.
    alpha
        The indifference probabilities: ``alpha`` that of a false identification
        against an inconclusive, ``astar`` that of a false exclusion,
        :math:`0 < \alpha < \alpha^* < 1`. Defaults ``alpha = 0.001``, ``astar = 0.01``.
    astar
        The indifference probabilities: ``alpha`` that of a false identification
        against an inconclusive, ``astar`` that of a false exclusion,
        :math:`0 < \alpha < \alpha^* < 1`. Defaults ``alpha = 0.001``, ``astar = 0.01``.

    Returns
    -------
    A list of class ``lrdec`` (plot method: expected utilities against the posterior,
    ``plot.lrdec()``): ``tab``, a data frame with one row per ratio: ``lr``, ``prior``,
    ``post``, ``eu1``, ``eu2``, ``eu3`` (expected utilities of identification,
    inconclusive, exclusion) and ``dec`` (``"id"``, ``"inc"``, ``"excl"``), and, with
    ``rl``, ``lrmin`` and ``act`` (``TRUE`` where identification is the better of the
    two actions); and ``cut``, the transition points in the posterior: ``lo``, ``hi``
    and ``mid`` (``NA`` where they do not apply).

    Errors: values out of range; ``alpha`` not below ``astar``.

    .. rdoc end

    Notes
    -----
    Posterior :math:`p = \pi\mathrm{LR}/(\pi\mathrm{LR} + 1 - \pi)`. With the
    utilities of Table 5.3 of Taroni, Bozza and Biedermann (2020),
    :math:`\mathrm{EU}(d_1) = p`, :math:`\mathrm{EU}(d_2) = 1 - \alpha`,
    :math:`\mathrm{EU}(d_3) = (1 - \alpha^*) p + 1 - p`, the largest chosen
    (ties: inconclusive, then exclusion). Transitions at
    :math:`\alpha/\alpha^*` and :math:`1 - \alpha` (or a single one at
    :math:`1/(1 + \alpha^*)` when inconclusive is never best). With a loss
    ratio :math:`r`, identification iff :math:`\frac{\pi}{1-\pi}\mathrm{LR}
    > r`, i.e. :math:`\mathrm{LR} > r(1 - \pi)/\pi` (eq. 5.9-5.13).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`\theta_1`: the person of interest is the source; :math:`\theta_2`: an
    unknown person is. :math:`\pi = P(\theta_1)` is the prior, :math:`\mathrm{LR}` the
    likelihood ratio of the findings :math:`E`, and the posterior is

    .. math::

       p = P(\theta_1 \mid E) = \frac{\pi\,\mathrm{LR}}{\pi\,\mathrm{LR} + 1 - \pi}

    (1 when :math:`\mathrm{LR} = \infty`).

    **Three decisions**

    Decisions :math:`d_1` identification, :math:`d_2` inconclusive, :math:`d_3`
    exclusion, with the utilities of Table 5.3 of Taroni, Bozza and Biedermann (2020)
    on a (0, 1) scale: :math:`U(d_1, \theta_1) = U(d_3, \theta_2) = 1`,
    :math:`U(d_1, \theta_2) = 0`, :math:`U(d_2, \cdot) = 1 - \alpha`,
    :math:`U(d_3, \theta_1) = 1 - \alpha^*`, where :math:`\alpha` (``alpha``) is the chance
    of a false identification at which the decision maker is indifferent between that
    gamble and an inconclusive, and :math:`\alpha^*` (``astar``) the same for a false
    exclusion; coherence needs :math:`0 < \alpha < \alpha^* < 1`. The expected utilities are

    .. math::

       \mathrm{EU}(d_1) = p, \quad \mathrm{EU}(d_2) = 1 - \alpha, \quad \mathrm{EU}(d_3) = (1 - \alpha^*) p + 1 - p,

    and the decision is the one with the largest. The transition points in :math:`p`
    are :math:`\alpha / \alpha^*` (exclusion to inconclusive) and :math:`1 - \alpha`
    (inconclusive to identification) when :math:`\alpha/\alpha^* \le 1 - \alpha`; otherwise
    inconclusive is never best and the single transition, exclusion to identification,
    is at :math:`1/(1 + \alpha^*)`. At a tie the decision is inconclusive, then
    exclusion: the handbook's :math:`0.25 \le p \le 0.95` for inconclusive at
    :math:`\alpha = 0.05`, :math:`\alpha^* = 0.2`.

    **Two decisions and a loss ratio**

    With a 0-:math:`l` loss (no loss for a correct decision), identification minimises
    expected loss iff the posterior odds exceed the loss ratio
    :math:`r = L(d_1, \theta_2) / L(d_2, \theta_1)` (equations 5.9 to 5.13 there):

    .. math::

       \frac{\pi}{1 - \pi}\,\mathrm{LR} > r \iff \mathrm{LR} > \mathrm{LR}_{\min} = r\,\frac{1 - \pi}{\pi}.

    **Assumptions and limits**

    Two exhaustive, exclusive propositions; utilities that do not depend on anything
    but the decision and the truth. No uncertainty in the ratio is carried: pass
    several values to see how the decision moves.

    **Algorithm**

    Closed forms, ratio by ratio: the posterior, the expected utility of each action
    and the largest; the threshold ratio from the loss ratio and the prior odds.

    **References**

    Taroni, F., Bozza, S. and Biedermann, A. (2020). Decision theory. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    chapter 5, sections 5.2.5-5.2.6 and 5.3.2.1, Tables 5.3 and 5.4. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-5
    <https://doi.org/10.1201/9780367527709-5>`__

    Biedermann, A., Bozza, S. and Taroni, F. (2008). Decision theoretic properties of
    forensic identification: underlying logic and argumentative implications. *Forensic
    Science International*, 177(2-3), 120-132.
    `https://doi.org/10.1016/j.forsciint.2007.11.008
    <https://doi.org/10.1016/j.forsciint.2007.11.008>`__

    .. rdoc end

    Examples
    --------
    >>> lrdec(lr=0.9989 / 0.0011, prior=0.5)['tab']['dec']
    ['inc']
    """
    return jcall("lrdec", lr=lr, prior=prior, rl=rl, alpha=alpha, astar=astar)


def sslr(eu: Any, es: Any, mu: Any, cb: Any, cu: Any, cs: Any = None) -> Any:
    r"""Specific-source normal likelihood ratio from control measurements.

    The arguments and the result are those of R's ``sslr()``; ``cs`` left
    out is ``cu``.


    .. rdoc begin

    Parameters
    ----------
    eu
        The trace measurement: :math:`p` finite numbers.
    es
        The control measurements: a numeric vector (:math:`p = 1`) or a matrix with one
        row per control and :math:`p` columns.
    mu
        The population mean: :math:`p` numbers.
    cb
        The between-source covariance :math:`C`: a positive number (:math:`p = 1`) or a
        :math:`p \times p` positive definite matrix.
    cu
        The covariance :math:`U` of a trace measurement, same form.
    cs
        The covariance :math:`S` of a control measurement, same form; by default
        ``cu``.

    Returns
    -------
    A list: ``lr``, ``log10lr``; ``ln0`` and ``ln1``, the natural log densities of the
    trace under the two propositions; ``m``, the number of controls.

    Errors: non-finite measurements; dimensions that disagree; a covariance that is not
    symmetric positive definite.

    .. rdoc end

    Notes
    -----
    Model of eq. 13.2 of Neumann, Hendricks and Ausdemore (2020): trace
    :math:`e_u = \mu_d + u` under :math:`H_0`, :math:`e_u = \mu + d + u` under
    :math:`H_1`; controls :math:`e_{sj} = \mu_d + s_j`; :math:`d \sim N(0,
    C)`, :math:`u \sim N(0, U)`, :math:`s_j \sim N(0, S)`. A flat prior on
    :math:`\mu_d` gives

    .. math:: \mathrm{LR} = \phi_p(e_u; \bar e_s, U + S/m) / \phi_p(e_u; \mu, C + U).

    Background parameters are taken as known (no interval). Log densities by
    Cholesky factors.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A trace measurement :math:`e_u`, a vector of :math:`p` features, and :math:`m`
    control measurements :math:`e_{s1}, \dots, e_{sm}` of the known source, with mean
    :math:`\bar e_s`. The model is that of equation 13.2 of Neumann, Hendricks and
    Ausdemore (2020): under :math:`H_0` (the known source left the trace)
    :math:`e_u = \mu_d + u` and :math:`e_{sj} = \mu_d + s_j`; under :math:`H_1` (another source
    did) :math:`e_u = \mu + d + u`, with :math:`d \sim N(0, C)` the between-source variation,
    :math:`u \sim N(0, U)` the variation of a trace, :math:`s_j \sim N(0, S)` that of a
    control measurement, all independent; :math:`\mu`, :math:`C`, :math:`U` and
    :math:`S` are known (estimated from background data, by ``tlvc()`` for example) and
    :math:`\mu_d`, the known source's mean, is not.

    **Estimator**

    Equation 13.4 there, :math:`\mathrm{LR} = f(e_u \mid H_0) / f(e_u \mid H_1)` (the controls
    have the same density under both and cancel). With a flat prior on :math:`\mu_d`,
    its posterior given the controls is :math:`N(\bar e_s, S/m)`, so the predictive
    density of the trace under :math:`H_0` is normal and

    .. math::

       \mathrm{LR} = \frac{\phi_p(e_u;\ \bar e_s,\ U + S/m)}{\phi_p(e_u;\ \mu,\ C + U)},

    with
    :math:`\phi_p(x; a, V) = (2\pi)^{-p/2} |V|^{-1/2} \exp\{-\tfrac12 (x - a)^\top V^{-1} (x - a)\}`.
    As :math:`m \to \infty` the numerator tends to the density at a known :math:`\mu_d`.
    The integration over :math:`\mu_d` is the derivation of this function, not a
    formula printed in the handbook.

    **Variance and intervals**

    None: :math:`\mu`, :math:`C`, :math:`U`, :math:`S` are taken as known; their
    estimation error is not carried.

    **Algorithm**

    Log densities by the Cholesky factor of each covariance (refused when not positive
    definite); :math:`O(p^3)`.

    **Assumptions**

    Normal measurements; the background parameters describe the relevant population and
    the conditions of the trace; the control measurements are independent replicates of
    the known source.

    **References**

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 13, section 13.3,
    equations 13.2 and 13.4. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    .. rdoc end

    Examples
    --------
    >>> round(sslr(eu=9.5, es=[9.2, 8.8, 9.1], mu=10, cb=10, cu=2, cs=1)['lr'], 4)
    2.1871
    """
    return jcall("sslr", eu=eu, es=es, mu=mu, cb=cb, cu=cu, cs=cs)


def scrlr(x: Any, same: Any, diff: Any, mthd: Any = "logit", bw: Any = None,
          level: Any = 0.95) -> Any:
    r"""Likelihood ratios from comparison scores.

    The arguments and the result are those of R's ``scrlr()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The case scores: finite numbers, for ``scrlr()``.
    same
        Calibration scores of same-source and different-source pairs: finite numbers,
        at least two each.
    diff
        Calibration scores of same-source and different-source pairs: finite numbers,
        at least two each.
    mthd
        ``"logit"``, ``"gauss"`` or ``"kde"`` (default ``"logit"``).
    bw
        For ``"kde"``: ``NULL`` (the default) for ``stats::bw.nrd0()`` of each class,
        or one or two positive bandwidths (same, different).
    level
        The confidence level of the interval. Default 0.95.

    Returns
    -------
    A list: ``tab``, a data frame with one row per case score: ``x``, ``llr`` (natural
    log ratio), ``log10lr``, ``lr``, ``lo``, ``hi`` and ``extrap``; ``par``, the named
    parameters (``a``, ``b``, or ``bws``, ``bwd``); ``mthd``.

    .. rdoc end

    Notes
    -----
    ``"gauss"`` (Morrison et al. 2020, eq. 20.19-20.22): :math:`\log\mathrm{LR}
    = a + bx`, :math:`b = (\hat\mu_s - \hat\mu_d)/\hat\sigma^2`, :math:`a =
    -b(\hat\mu_s + \hat\mu_d)/2`, :math:`\hat\sigma^2` pooled with divisor
    :math:`N - 2`; delta-method variance :math:`(x-\hat\mu_s)^2/(\hat\sigma^2
    N_s) + (x-\hat\mu_d)^2/(\hat\sigma^2 N_d) + 2(a+bx)^2/(N-2)`.
    ``"logit"``: logistic regression with weights :math:`N/(2N_s)`,
    :math:`N/(2N_d)` (equal priors) by Newton-Raphson (tolerance
    :math:`10^{-10}`, 100 steps), sandwich covariance :math:`A^{-1}BA^{-1}`;
    separated classes are refused. ``"kde"``: ratio of Gaussian kernel
    densities, bandwidths ``bw`` or ``bw.nrd0``; no interval. Intervals are
    normal on the log scale.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Calibration scores :math:`s_1, \dots, s_{N_s}` of same-source pairs and
    :math:`d_1, \dots, d_{N_d}` of different-source pairs, :math:`N = N_s + N_d`; a case
    score :math:`x`. The ratio is :math:`\mathrm{LR}(x) = f_s(x) / f_d(x)`, the densities
    of the score among same-source and different-source pairs; ``llr`` is its natural
    logarithm.

    **Estimators**

    ``"gauss"`` (equations 20.19 to 20.22 of Morrison et al. 2020): the class means
    :math:`\hat\mu_s, \hat\mu_d` and the pooled variance
    :math:`\hat\sigma^2 = \{\sum_i (s_i - \hat\mu_s)^2 + \sum_j (d_j - \hat\mu_d)^2\} / (N - 2)` give

    .. math::

       \log \mathrm{LR}(x) = a + b x, \quad b = \frac{\hat\mu_s - \hat\mu_d}{\hat\sigma^2}, \quad a = -b\,\frac{\hat\mu_s + \hat\mu_d}{2}.

    ``"logit"`` (section 20.7 there): :math:`(a, b)` maximise the weighted
    log-likelihood of a logistic regression of the class (1 same, 0 different) on the
    score,

    .. math::

       \ell(a, b) = \sum_k w_k \{y_k \eta_k - \log(1 + e^{\eta_k})\}, \quad \eta_k = a + b z_k,

    with weights :math:`w = N / (2 N_s)` for same-source and :math:`N / (2 N_d)` for
    different-source pairs, so that the two classes weigh equally (prior odds 1) and
    the fitted log odds :math:`a + b x` is the log ratio.

    ``"kde"`` (section 16.6 of VanderPlas et al. 2020):
    :math:`\hat f_s(x) = N_s^{-1} \sum_i h_s^{-1} \phi((x - s_i)/h_s)`, likewise
    :math:`\hat f_d`, with :math:`\phi` the standard normal density and bandwidths
    ``bw`` (by default ``stats::bw.nrd0()`` of each class), and
    :math:`\mathrm{LR} = \hat f_s / \hat f_d`. It need not be monotone in the score and is
    unstable in the tails, where one density is estimated from few points.

    **Variance and intervals**

    The interval is
    :math:`\exp(\widehat{\log\mathrm{LR}} \pm z_{(1 + \mathrm{level})/2} \widehat{\mathrm{se}})`,
    normal on the log scale. For ``"gauss"`` the delta method with
    :math:`\mathrm{Var}(\hat\mu_s) = \sigma^2/N_s`,
    :math:`\mathrm{Var}(\hat\mu_d) = \sigma^2/N_d` and
    :math:`\mathrm{Var}(\hat\sigma^2) = 2\sigma^4/(N - 2)`, independent, gives

    .. math::

       \widehat{\mathrm{se}}^2 = \frac{(x - \hat\mu_s)^2}{\hat\sigma^2 N_s} + \frac{(x - \hat\mu_d)^2}{\hat\sigma^2 N_d} + \frac{2 (a + b x)^2}{N - 2}.

    For ``"logit"``, :math:`\widehat{\mathrm{se}}^2 = (1, x) V (1, x)^\top` with the sandwich
    covariance :math:`V = A^{-1} B A^{-1}`, :math:`A = \sum_k w_k p_k (1 - p_k) z_k z_k^\top`,
    :math:`B = \sum_k w_k^2 (y_k - p_k)^2 z_k z_k^\top`, :math:`z_k = (1, s_k)^\top` (the weights
    are not frequencies, so the model-based covariance does not apply). ``"kde"`` gives
    no interval (``lo``, ``hi`` are ``NA``).

    **Algorithm**

    ``"logit"``: Newton-Raphson from :math:`(0, 0)`, stopped when the largest change of
    a coefficient is below :math:`10^{-10}` (1 + its size), at most 100 steps (a
    warning if not reached). Complete or quasi-complete separation (every same-source
    score above every different-source score, or the reverse, ties allowed) leaves no
    finite maximum and is refused.

    **Assumptions**

    The calibration pairs are independent and represent the conditions and population
    of the case; ``"gauss"`` assumes normal scores with one variance. Pairs sharing
    items are not independent and the intervals then understate the uncertainty.
    ``extrap`` flags case scores outside the range of the calibration scores, where
    every method extrapolates.

    **Common-source and specific-source scores**

    The function estimates the score densities from whatever calibration pairs it is
    given, so the propositions it addresses are set by how ``same`` and ``diff`` were
    sampled (Neumann et al. 2020, sec. 13.4.2). Common source: ``same`` from one trace
    and one control of each of many random individuals, ``diff`` from traces and
    controls of random pairs of individuals; the result is
    :math:`f(\delta \mid H_0^{CS}) / f(\delta \mid H_1^{CS})` (their equation 13.6). It does
    not depend on the donor of the control and takes no account of the rarity of the
    trace's features. Specific source (suspect-centred, conditioned on the control
    :math:`e_s`, equation 13.7): ``same`` from repeated traces of the suspect compared
    with the suspect's control, ``diff`` from traces of individuals of the relevant
    population compared with that same control. The second is not coherent when two
    suspects are compared in turn (equation 13.10). Neither is the likelihood ratio of
    the features themselves. There is no option for the scenario: the estimator is the
    same, and an option would only label the data.

    Errors: non-finite scores; fewer than two scores in a class; scores that do not
    vary; separated classes with ``"logit"``.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter
    20, section 20.7. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H. (2020). An
    introduction to firearms examination for researchers in statistics. In the same
    handbook, chapter 16, section 16.6. `https://doi.org/10.1201/9780367527709-16
    <https://doi.org/10.1201/9780367527709-16>`__

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In the same handbook, chapter 13, section
    13.4.2. `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    .. rdoc end

    Examples
    --------
    >>> r = scrlr(x=0.5, same=[-0.5, 0.5, 1.5], diff=[-2.5, -1.5, -0.5], mthd="gauss")
    >>> round(r['tab']['lr'][0], 2)
    7.39
    """
    return jcall("scrlr", x=x, same=same, diff=diff, mthd=mthd, bw=bw, level=level)


def lrperf(same: Any, diff: Any, p0: Any = 0.5, k: Any = None, level: Any = 0.95) -> Any:
    r"""Validation metrics of a set of likelihood ratios.

    The arguments and the result are those of R's ``lrperf()``; ``k`` left
    out is [10, 100, 1000].


    .. rdoc begin

    Parameters
    ----------
    same
        Likelihood ratios from same-source and different-source comparisons: positive
        finite numbers.
    diff
        Likelihood ratios from same-source and different-source comparisons: positive
        finite numbers.
    p0
        The prior of the same-source proposition for ``brier``, in (0, 1). Default
        ``0.5``.
    k
        The thresholds of ``bound``: numbers from 1. Default ``c(10, 100, 1000)``.
    level
        The confidence level of the intervals. Default ``0.95``.

    Returns
    -------
    A list: ``stat``, a named vector (``cllr``, ``min``, ``cal``, ``brier``, ``auc``,
    ``auclo``, ``auchi``, ``eer``); ``rme``, a data frame (``kind``, ``n``, ``x``,
    ``rate``, ``lo``, ``hi``); ``det``, a data frame (``log10lr``, the threshold;
    ``fpr``; ``fnr``); ``bound``, a data frame (``k``, ``diff``, ``same``, ``bound``);
    ``cal``, a data frame (``src``, ``lr``, ``cal``).

    Errors: either set empty or not positive finite numbers; ``p0``, ``k`` or ``level``
    out of range.

    .. rdoc end

    Notes
    -----
    Cllr and its PAV split (as ``cllrmin``); Brier score :math:`\pi_0
    N_s^{-1}\sum(1-P_i)^2 + (1-\pi_0)N_d^{-1}\sum P_j^2` (eq. 7.2 of Ramos et
    al. 2020); rates of misleading evidence with Clopper-Pearson intervals;
    AUC by Mann-Whitney with the DeLong variance :math:`s_V^2/N_s +
    s_W^2/N_d`; the equal error rate of the lower convex hull of the DET
    points (:math:`\max_\pi \min_t \{\pi M_t + (1-\pi)F_t\}`); observed
    :math:`P(\mathrm{LR}\ge k\mid H_d)` beside :math:`1/k`. Intervals assume
    independent comparisons.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`N_s` same-source ratios :math:`\mathrm{LR}_i` and :math:`N_d`
    different-source ratios :math:`\mathrm{LR}_j`; a prior :math:`\pi_0` for the
    same-source proposition and the posterior
    :math:`P = \pi_0 \mathrm{LR} / (\pi_0 \mathrm{LR} + 1 - \pi_0)`.

    **Metrics**

    ``cllr``, ``min``, ``cal``: as ``cllrmin()`` (bits). ``brier``: the quadratic rule
    of equation 7.2 of Ramos et al. (2020), averaged within each class and weighted by
    the prior,

    .. math::

       B = \frac{\pi_0}{N_s} \sum_i (1 - P_i)^2 + \frac{1 - \pi_0}{N_d} \sum_j P_j^2.

    Rates of misleading evidence (``rme``): :math:`\#\{\mathrm{LR}_i < 1\} / N_s` and
    :math:`\#\{\mathrm{LR}_j > 1\} / N_d`, with two-sided Clopper-Pearson intervals at
    ``level``. ``auc``:
    :math:`\hat A = (N_s N_d)^{-1} \sum_{i,j} \psi(\mathrm{LR}_i, \mathrm{LR}_j)`,
    :math:`\psi` 1 when the first is larger, 1/2 when equal, 0 otherwise. ``eer``: on
    the DET points
    :math:`(F_t, M_t) = (\#\{\mathrm{LR}_j \ge t\}/N_d, \#\{\mathrm{LR}_i < t\}/N_s)` for every
    threshold :math:`t`, with :math:`(1, 0)` and :math:`(0, 1)`, the lower convex hull is
    taken and ``eer`` is the false-alarm rate where the hull meets :math:`F = M`; it
    equals :math:`\max_\pi \min_t \{\pi M_t + (1 - \pi) F_t\}` (the ROCCH-EER of Brummer and du
    Preez 2006). ``bound``: for each :math:`k`, the observed
    :math:`\#\{\mathrm{LR}_j \ge k\}/N_d` and :math:`\#\{\mathrm{LR}_i \le 1/k\}/N_s`
    beside :math:`1/k`, which bounds both for ratios that are calibrated (Royall's
    bound, as Kaye 2020 gives it). ``cal``: each ratio and its value after ``lrcal()``.

    **Variance and intervals**

    The DeLong variance of :math:`\hat A`: with
    :math:`V_i = N_d^{-1} \sum_j \psi(\mathrm{LR}_i, \mathrm{LR}_j)` and
    :math:`W_j = N_s^{-1} \sum_i \psi(\mathrm{LR}_i, \mathrm{LR}_j)`,

    .. math::

       \widehat{\mathrm{Var}}(\hat A) = \frac{s_V^2}{N_s} + \frac{s_W^2}{N_d},

    :math:`s^2` the sample variances (divisor :math:`n - 1`; a term is 0 when its set
    holds one ratio); the interval is :math:`\hat A \pm z \widehat{\mathrm{se}}`, cut to
    :math:`[0, 1]`. The other metrics have no interval here.

    **Assumptions**

    Independent comparisons whose ground truth is known. Comparisons sharing items (the
    usual design of a validation set) are dependent and the intervals understate the
    uncertainty. The intervals are for the validation set's sampling, not for its
    relevance to a case. ``min`` and ``cal`` use calibration fitted to the same data,
    so ``min`` flatters the system.

    **Algorithm**

    Closed forms for the costs and rates; the calibration by the
    pool-adjacent-violators fit of ``lrcal()``; the AUC over all pairs of ratios (the
    Mann-Whitney statistic) with DeLong's variance; the ROC convex hull of the sorted
    ratios for the equal error rate; exact (Clopper-Pearson) intervals by the beta
    quantiles.

    **References**

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K., Kaye, D. H.
    and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 7, section 7.3.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same handbook,
    chapter 10, section 10.3.3. `https://doi.org/10.1201/9780367527709-10
    <https://doi.org/10.1201/9780367527709-10>`__

    Brummer, N. and du Preez, J. (2006). Application-independent evaluation of speaker
    detection. *Computer Speech and Language*, 20(2-3), 230-275.
    `https://doi.org/10.1016/j.csl.2005.08.001
    <https://doi.org/10.1016/j.csl.2005.08.001>`__

    DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing the areas
    under two or more correlated receiver operating characteristic curves: a
    nonparametric approach. *Biometrics*, 44(3), 837-845.
    `https://doi.org/10.2307/2531595 <https://doi.org/10.2307/2531595>`__

    .. rdoc end

    Examples
    --------
    >>> round(lrperf(same=[50, 200, 8], diff=[0.01, 0.2, 1.5])['stat']['brier'], 5)
    0.06677
    """
    return jcall("lrperf", same=same, diff=diff, p0=p0, k=k, level=level)


def bbxerr(truth: Any, call: Any, examiner: Any = None, pos: Any = "id", neg: Any = "excl",
           inc: Any = "exclude", level: Any = 0.95, nboot: Any = 0, seed: Any = None,
           narm: Any = False) -> Any:
    r"""Error rates of a black-box study, with inconclusives.

    The arguments and the result are those of R's ``bbxerr()``.


    .. rdoc begin

    Parameters
    ----------
    truth
        Whether each pair is mated: ``TRUE``/``FALSE`` or 1/0.
    call
        The conclusion of each response: labels.
    examiner
        ``NULL`` (no resampling of examiners), or the examiner of each response:
        labels.
    pos
        The labels of an identification and of an exclusion. Defaults ``pos = "id"``,
        ``neg = "excl"``.
    neg
        The labels of an identification and of an exclusion. Defaults ``pos = "id"``,
        ``neg = "excl"``.
    inc
        How inconclusives count: ``"exclude"`` (the default), ``"include"`` or
        ``"error"``.
    level
        The confidence level. Default ``0.95``.
    nboot
        The number of examiner resamples, 0 for none. Default ``0``.
    seed
        ``NULL`` (one is drawn from R's generator) or a whole number from 0 to
        2147483647.
    narm
        ``TRUE`` to drop responses with a missing value. Default ``FALSE``.

    Returns
    -------
    A list: ``rate``, a data frame (``kind`` ``"fpr"``/``"fnr"``, ``x``, ``n``,
    ``est``, ``lo``, ``hi``, ``up``, and ``blo``, ``bhi`` with resampling); ``lr``, a
    data frame (``kind`` ``"lr+"``/``"lr-"``, ``est``, ``lo``, ``hi``, ``meth``);
    ``cat``, a data frame (``call``, in byte order, ``mated``, ``nonmated``, ``lr``,
    ``lo``, ``hi``); ``inc``; ``seed``, the seed of the resampling (drawn when ``seed``
    is ``NULL``; ``NULL`` without resampling).

    .. rdoc end

    Notes
    -----
    FPR and FNR with inconclusives excluded, included as non-errors, or
    counted as errors; two-sided Clopper-Pearson intervals and the one-sided
    bound :math:`B^{-1}(\mathrm{level}; x+1, n-x)`. :math:`\mathrm{LR}^+ =
    (1-\mathrm{FNR})/\mathrm{FPR}` and :math:`\mathrm{LR}^- = \mathrm{FNR}/(1
    -\mathrm{FPR})` (Kaye 2020, eq. 10.1) with the log interval of Simel et
    al. (1991), :math:`\mathrm{se} = \sqrt{1/a - 1/n_1 + 1/b - 1/n_0}`;
    without false positives the lower end is :math:`(1-\mathrm{FNR})/` the
    upper FPR bound. Every category's ratio. With ``examiner`` and
    ``nboot``, percentile limits from resampling examiners (draws of
    ``cunif`` at ``seed``).


    .. rdoc begin

    From the R help page:

    Errors: lengths that differ; a truth that is not logical or 0/1; no mated or no
    non-mated response; missing values without ``narm``; ``nboot`` above 0 without
    ``examiner``.

    **Setting and notation**

    Each response has a truth (mated: same source, or non-mated) and a conclusion:
    ``pos`` (identification), ``neg`` (exclusion) or anything else (inconclusive).
    Among :math:`n_m` mated responses :math:`t_p` are ``pos``, :math:`f_n` ``neg`` and
    :math:`i_m` inconclusive; among :math:`n_n` non-mated, :math:`f_p` ``pos``,
    :math:`t_n` ``neg`` and :math:`i_n` inconclusive.

    **Estimators**

    ``inc = "exclude"`` (conclusive responses only, Kaye 2020, Table 2.2):
    :math:`\mathrm{FPR} = f_p / (f_p + t_n)`, :math:`\mathrm{FNR} = f_n / (f_n + t_p)`;
    ``"include"`` (inconclusives as correct non-errors): :math:`f_p / n_n`,
    :math:`f_n / n_m`; ``"error"`` (inconclusives as errors): :math:`(f_p + i_n)/n_n`,
    :math:`(f_n + i_m)/n_m`. Each is :math:`x / n` with :math:`x` and :math:`n` as listed
    in ``rate``. The likelihood ratios of a positive and of a negative conclusion are

    .. math::

       \mathrm{LR}^+ = \frac{1 - \mathrm{FNR}}{\mathrm{FPR}}, \qquad \mathrm{LR}^- = \frac{\mathrm{FNR}}{1 - \mathrm{FPR}}

    (equation 10.1 of Kaye 2020), and, for every category :math:`c` of conclusion
    (``cat``), :math:`\mathrm{LR}_c = (x_{mc}/n_m)/(x_{nc}/n_n)`, the chance of that
    conclusion for mated over non-mated pairs, all responses counted.

    **Intervals**

    Rates: two-sided Clopper-Pearson,
    :math:`[B^{-1}(\alpha/2; x, n - x + 1), B^{-1}(1 - \alpha/2; x + 1, n - x)]`,
    :math:`\alpha = 1 - \mathrm{level}`; ``up`` is the one-sided bound
    :math:`B^{-1}(\mathrm{level}; x + 1, n - x)`. Ratios :math:`(a/n_1)/(b/n_0)`: Simel et
    al. (1991), normal on the log scale with

    .. math::

       \widehat{\mathrm{se}}(\log \mathrm{LR}) = \sqrt{1/a - 1/n_1 + 1/b - 1/n_0},

    (for :math:`\mathrm{LR}^+`, :math:`a = n_1 - x_{\mathrm{FNR}}`,
    :math:`b = x_{\mathrm{FPR}}`; for :math:`\mathrm{LR}^-`, :math:`a = x_{\mathrm{FNR}}`,
    :math:`b = n_0 - x_{\mathrm{FPR}}`). When :math:`b = 0` (no false positive)
    :math:`\mathrm{LR}^+ = \infty`: ``lo`` is then :math:`(1 - \mathrm{FNR})/\mathrm{up}`
    with ``up`` the one-sided bound of the FPR, ``hi`` is ``Inf`` and ``meth`` says
    ``"bound"``; other zero cells give ``NA`` limits. With ``examiner`` and ``nboot``
    above 0, ``blo`` and ``bhi`` are percentile limits (quantiles of type 7) of the
    rates over ``nboot`` resamples of whole examiners with replacement (draws from
    ``cunif()`` at ``seed``, so the command line gives the same numbers), which respect
    the dependence of one examiner's responses that the binomial intervals ignore.

    **Algorithm**

    Counts by truth and conclusion, then the closed forms above (beta quantiles by
    ``qbeta()``). The resampling: the :math:`K` examiners sorted (byte order),
    :math:`u` = ``cunif(nboot * K, seed)``, and in draw :math:`b` examiner
    :math:`\lfloor u_{(b-1)K + k} K \rfloor + 1` taken for :math:`k = 1, \dots, K`, all of that
    examiner's responses included; the rates of each draw (``NaN`` when a denominator
    is 0, left out of the quantiles), and the type-7 quantiles at :math:`\alpha/2` and
    :math:`1 - \alpha/2`. :math:`O(n\,\mathrm{nboot})`.

    **Assumptions**

    Responses independent for the binomial intervals; the study's pairs and examiners
    represent casework. No choice of denominator is neutral: one call reports one
    ``inc``, so run the three side by side to see what the choice does. A beta-binomial
    model of examiner heterogeneity is not fitted.

    **References**

    Kaye, D. H. (2020). Frequentist methods for statistical inference. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    chapter 2, section 2.4, Tables 2.2 and 2.3. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-2
    <https://doi.org/10.1201/9780367527709-2>`__

    Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same handbook,
    chapter 10, section 10.3.3, equation 10.1.
    `https://doi.org/10.1201/9780367527709-10
    <https://doi.org/10.1201/9780367527709-10>`__

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In the same handbook, chapter 13, section
    13.5. `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    Simel, D. L., Samsa, G. P. and Matchar, D. B. (1991). Likelihood ratios with
    confidence: sample size estimation for diagnostic test studies. *Journal of
    Clinical Epidemiology*, 44(8), 763-770.
    `https://doi.org/10.1016/0895-4356(91)90128-v
    <https://doi.org/10.1016/0895-4356(91)90128-v>`__

    .. rdoc end

    Examples
    --------
    >>> r = bbxerr(truth=[1, 1, 1, 0, 0, 0], call=["id", "id", "excl", "excl", "excl", "id"])
    >>> round(r['rate']['est'][0], 4)
    0.3333
    """
    return jcall("bbxerr", truth=truth, call=call, examiner=examiner, pos=pos, neg=neg,
                 inc=inc, level=level, nboot=nboot, seed=seed, narm=narm)


def hwex(geno: Any, nsim: Any = 10000, seed: Any = None, narm: Any = False) -> Any:
    r"""Exact and permutation tests of Hardy-Weinberg proportions.

    The arguments and the result are those of R's ``hwex()``.


    .. rdoc begin

    Parameters
    ----------
    geno
        The genotypes: a data frame with columns ``locus``, ``a1`` and ``a2``, one row
        per person and marker.
    nsim
        The number of permutations for markers of more than two alleles: a whole number
        from 1 to 1e7. Default ``10000``.
    seed
        ``NULL`` (one is drawn from R's generator) or a whole number from 0 to
        2147483647.
    narm
        ``TRUE`` to drop rows with a missing allele.

    Returns
    -------
    A list: ``tab``, a data frame with one row per marker: ``locus``, ``n``, ``nall``
    (alleles seen), ``het``, ``ehet``, ``p``, ``se`` (0 when exact) and ``mthd``
    (``"exact"``, ``"perm"`` or ``"mono"``); and ``seed``, the seed used.

    Errors: ``geno`` not such a data frame; missing alleles without ``narm``.

    .. rdoc end

    Notes
    -----
    Given allele counts, :math:`P(\{n_{uv}\}) = n!\prod n_u!\,2^H /
    ((2n)!\prod n_{uv}!)` (Levene 1949); the p-value sums the tables no more
    probable than the observed (relative tolerance :math:`10^{-7}`), exactly
    for two alleles, by ``nsim`` permutations of the alleles for more (Guo
    and Thompson 1992), each permutation the order of uniforms of ``cunif``
    at a seed drawn from ``seed + j - 1`` for marker :math:`j`; ``se`` is the
    binomial standard error.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    At a marker, :math:`n` people, allele counts :math:`n_1, \dots, n_k`
    (:math:`\sum n_u = 2n`), genotype counts :math:`n_{uv}` (:math:`u \le v`) and
    :math:`H = \sum_{u < v} n_{uv}` heterozygotes. Null hypothesis: the :math:`2n` alleles
    are paired at random.

    **Test**

    Given the allele counts, under the null every pairing of the :math:`2n` alleles is
    equally likely, so the genotype counts have the conditional probability (Levene 1949)

    .. math::

       P(\{n_{uv}\} \mid \{n_u\}) = \frac{n!\, \prod_u n_u!\, 2^H}{(2n)!\, \prod_{u \le v} n_{uv}!}.

    The p-value is the total probability of the tables no more probable than the
    observed one (a relative tolerance of :math:`10^{-7}` counts ties as equal), the
    test of Wigginton, Cutler and Abecasis (2005). For two alleles every table is
    enumerated (by :math:`H`, of the parity of the minor count) and the p-value is
    exact. For more alleles the alleles are permuted ``nsim`` times (Guo and Thompson
    1992), each permutation the order of :math:`2n` uniforms from ``cunif()`` at a seed
    of its own, :math:`\lfloor 2^{52} u_s \rfloor` with :math:`u_s` the :math:`s`-th of
    ``cunif(nsim, seed + j - 1)`` for the :math:`j`-th marker (the alleles listed as all
    first alleles, then all second alleles), paired as (1, 2), (3, 4), ..., and the
    p-value is the share of permutations whose table is no more probable than the
    observed; ``se`` is its binomial standard error
    :math:`\sqrt{p(1 - p)/\mathrm{nsim}}`. The command line draws the same permutations
    and gives the same p-values.

    **Edge cases**

    A marker with one allele has p-value 1. Rows with a missing allele are dropped with
    ``narm = TRUE``. ``ehet`` is :math:`n(1 - \sum_u \hat p_u^2)`, the heterozygotes expected
    at the sample's allele proportions.

    **Assumptions**

    Unrelated people sampled at random; one test per marker, so with many markers some
    small p-values are expected by chance (see ``p.adjust()``).

    **Algorithm**

    Two alleles: the probabilities of every table with the observed allele counts, by
    :math:`H`, summed where they do not exceed the observed one. More alleles: ``nsim``
    permutations as above, :math:`O(\mathrm{nsim}\, n)` per marker; no stopping rule.

    **References**

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11,
    section 11.3.1. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Levene, H. (1949). On a matching problem arising in genetics. *The Annals of
    Mathematical Statistics*, 20(1), 91-94. `https://doi.org/10.1214/aoms/1177730093
    <https://doi.org/10.1214/aoms/1177730093>`__

    Guo, S. W. and Thompson, E. A. (1992). Performing the exact test of Hardy-Weinberg
    proportion for multiple alleles. *Biometrics*, 48(2), 361-372.
    `https://doi.org/10.2307/2532296 <https://doi.org/10.2307/2532296>`__

    Wigginton, J. E., Cutler, D. J. and Abecasis, G. R. (2005). A note on exact tests
    of Hardy-Weinberg equilibrium. *American Journal of Human Genetics*, 76(5),
    887-893. `https://doi.org/10.1086/429864 <https://doi.org/10.1086/429864>`__

    .. rdoc end

    Examples
    --------
    >>> g = {"locus": ["A"] * 10, "a1": ["a"] * 9 + ["b"], "a2": ["a"] + ["b"] * 9}
    >>> round(hwex(geno=g, seed=1)['tab']['p'][0], 4)
    0.1998
    """
    return jcall("hwex", geno=geno, nsim=nsim, seed=seed, narm=narm)


def betaw(cnt: Any = None, dose: Any = None, narm: Any = False) -> Any:
    r"""Allele-matching estimates of theta (populations) and kinship (pairs).

    The arguments and the result are those of R's ``betaw()``.


    .. rdoc begin

    Parameters
    ----------
    cnt
        Allele counts of populations: a data frame with columns ``pop``, ``locus``,
        ``allele`` and ``n`` (whole numbers from 0), or ``NULL``.
    dose
        SNP dosages: a numeric matrix with one row per individual (row names name them)
        and one column per SNP, values 0, 1 or 2, or ``NULL``. Give exactly one of
        ``cnt`` and ``dose``.
    narm
        With ``dose``: ``TRUE`` to drop SNPs with a missing dosage. Default ``FALSE``.

    Returns
    -------
    With ``cnt``, a list: ``pop``, a data frame (``pop``, ``beta``); ``betaw``;
    ``locus``, a data frame (``locus``, ``mb``). With ``dose``, a list: ``beta``, the
    symmetric matrix of :math:`\hat\beta_{jj'}`; ``mb``, the :math:`\tilde M_{Bl}` by
    SNP; ``nsnp``.

    .. rdoc end

    Notes
    -----
    :math:`\tilde M_{il} = \sum_u n_{ilu}(n_{ilu}-1)/(n_{il}(n_{il}-1))`,
    :math:`\tilde M_{Bl}` the mean over pairs of distinct populations of
    :math:`\sum_u \tilde p_{ilu}\tilde p_{i'lu}`, :math:`\hat\beta_i =
    \sum_l(\tilde M_{il}-\tilde M_{Bl})/\sum_l(1-\tilde M_{Bl})`,
    :math:`\hat\beta_W` their mean (Weir 2020, sec. 12.2.1; Goudet, Kay and
    Weir 2018). From dosages: :math:`\tilde M_{jj'l} = [1 +
    (X_{jl}-1)(X_{j'l}-1)]/2` and :math:`\hat\beta_{jj'}` likewise (sec.
    12.2.3; Weir and Goudet 2017); diagonal missing. No standard errors.


    .. rdoc begin

    From the R help page:

    Errors: both or neither input; counts not whole numbers from 0; fewer than two
    populations, or two individuals; a population with fewer than two alleles at a
    locus; dosages not 0, 1 or 2.

    **Setting and notation**

    Loci (or SNPs) :math:`l`, populations :math:`i = 1, \dots, r` (:math:`r` those present
    at the locus), allele types :math:`u`, individuals :math:`j`; :math:`\tilde M` a
    matching proportion (within a population or pair, and :math:`\tilde M_B` between),
    :math:`\hat\beta` the estimate. The estimand is
    :math:`\beta_i = (\theta_i - \theta_B) / (1 - \theta_B)`, the probability of identity by
    descent within population :math:`i` relative to that between populations (Weir and
    Goudet 2017).

    **Populations**

    At locus :math:`l`, population :math:`i` has :math:`n_{il}` alleles of which
    :math:`n_{ilu}` are of type :math:`u`, sample proportions :math:`\tilde p_{ilu}`.
    The matching proportion of two distinct alleles drawn from population :math:`i`
    (without regard to who carries them) and the average over pairs of distinct
    populations of the matching proportion of one allele from each are

    .. math::

       \tilde M_{il} = \frac{\sum_u n_{ilu}(n_{ilu} - 1)}{n_{il}(n_{il} - 1)}, \qquad \tilde M_{Bl} = \frac{1}{r(r - 1)} \sum_{i \ne i'} \sum_u \tilde p_{ilu} \tilde p_{i'lu},

    with :math:`r` the number of populations, and, over loci (numerator and denominator
    summed separately, as section 12.2.3 combines SNPs),

    .. math::

       \hat\beta_i = \frac{\sum_l (\tilde M_{il} - \tilde M_{Bl})}{\sum_l (1 - \tilde M_{Bl})}, \qquad \hat\beta_W = \frac1r \sum_i \hat\beta_i.

    A population missing at a locus is left out of that locus's sums.

    **Individuals**

    With dosages :math:`X_{jl} \in \{0, 1, 2\}` (copies of one allele of SNP :math:`l`),
    the matching proportion of individuals :math:`j \ne j'` is
    :math:`\tilde M_{jj'l} = [1 + (X_{jl} - 1)(X_{j'l} - 1)]/2`, :math:`\tilde M_{Bl}` its
    average over all pairs :math:`j \ne j'`, and

    .. math::

       \hat\beta_{jj'} = \frac{\sum_l (\tilde M_{jj'l} - \tilde M_{Bl})}{\sum_l (1 - \tilde M_{Bl})}.

    The diagonal is ``NA`` (the inbreeding of an individual is not estimated here).
    SNPs with a missing dosage are dropped with ``narm = TRUE``.

    **Algorithm**

    Populations: per locus, the table of counts by population and allele,
    :math:`\tilde M_{il}` for each population with a count, :math:`\tilde M_{Bl}` from
    the products of the proportions of distinct populations (the square of the summed
    proportions less the sum of the squares, over :math:`r(r - 1)`), then the ratio of
    sums over loci (for each population, the loci where it is present). Individuals:
    with :math:`Y = X - 1`, :math:`\sum_l \tilde M_{jj'l} = (L + (Y Y^\top)_{jj'}) / 2` for all
    pairs at once, and :math:`\tilde M_{Bl}` from the column sums by the same
    sum-of-squares identity. Closed forms, :math:`O(n^2 L)` for :math:`n` individuals
    and :math:`L` SNPs.

    **Assumptions**

    Random samples of the populations (or individuals of the reference set); no
    standard errors are given (Goudet et al. 2018 use resampling of loci). The value
    describes the samples relative to their own average, so it changes with the
    reference set.

    **References**

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 12, sections 12.2.1 and 12.2.3.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    Weir, B. S. and Goudet, J. (2017). A unified characterization of population
    structure and relatedness. *Genetics*, 206(4), 2085-2103.
    `https://doi.org/10.1534/genetics.116.198424
    <https://doi.org/10.1534/genetics.116.198424>`__

    Goudet, J., Kay, T. and Weir, B. S. (2018). How to estimate kinship. *Molecular
    Ecology*, 27(20), 4121-4135. `https://doi.org/10.1111/mec.14833
    <https://doi.org/10.1111/mec.14833>`__

    .. rdoc end

    Examples
    --------
    >>> c = {"pop": ["P1", "P1", "P2", "P2"], "locus": ["L"] * 4,
    ...      "allele": ["a", "b", "a", "b"], "n": [50, 50, 90, 10]}
    >>> round(betaw(cnt=c)['betaw'], 4)
    0.3131
    """
    return jcall("betaw", cnt=cnt, dose=dose, narm=narm)


def ncpost(mix: Any, freq: Any, ref: Any = None, known: Any = None, xmax: Any = 4,
           prior: Any = None) -> Any:
    r"""Posterior on the number of contributors to a DNA mixture.

    The arguments and the result are those of R's ``ncpost()``.


    .. rdoc begin

    Parameters
    ----------
    mix
        The alleles seen: a data frame with columns ``locus`` and ``allele``, one row
        per allele per marker. Only these markers are used.
    freq
        The allele frequencies: a data frame with columns ``locus``, ``allele`` and
        ``freq``; every allele of ``mix`` must be listed.
    ref
        ``NULL``, or reference profiles: a data frame with columns ``id``, ``locus``,
        ``a1`` and ``a2``.
    known
        The ids of ``ref`` taken as contributors (``NULL``: none).
    xmax
        The largest number of unknown contributors: a whole number from 1 to 10.
        Default 4.
    prior
        ``NULL`` (uniform) or the prior of :math:`x_0, \dots, x_{\max}`: non-negative
        numbers with a positive sum.

    Returns
    -------
    A data frame: ``x`` (unknowns), ``nc`` (all contributors), ``log10lik``
    (:math:`\log_{10} L(x)`) and ``post``.

    Errors: an allele of ``mix`` not in ``freq``; a known profile without a genotype at
    a marker; more than 20 alleles to explain; every likelihood 0 (the alleles cannot
    be explained).

    .. rdoc end

    Notes
    -----
    :math:`L(x) = \prod_l P_x(U_l)` with :math:`P_x(U) = \sum_{T\subseteq U}
    (-1)^{|T|}(P - \sum_T p_a)^{2x}` (Weir et al. 1997), :math:`U_l` the
    alleles the known contributors do not explain; :math:`P(x\mid E) \propto
    \pi(x)L(x)` over :math:`x = x_0..x_{\max}`. No drop-out, drop-in or
    coancestry (Dawid and Mortera 2020, sec. 8.6.1).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    At marker :math:`l` the set :math:`E_l` of alleles seen, with summed frequency
    :math:`P_l = \sum_{a \in E_l} p_a`; known contributors :math:`K` with the alleles
    :math:`A_l(K)`; :math:`U_l = E_l \setminus A_l(K)`, the alleles left to explain;
    :math:`x` unknown contributors, :math:`x = x_0, \dots, x_{\max}`, :math:`x_0 = 0` with
    known contributors and 1 without; a prior :math:`\pi(x)`, uniform by default.

    **Estimator**

    The probability that :math:`x` unrelated people carry only alleles of :math:`E_l`
    and between them all of :math:`U_l` is, by inclusion and exclusion (Weir et al.
    1997),

    .. math::

       P_x(U_l) = \sum_{T \subseteq U_l} (-1)^{|T|} \Big(P_l - \sum_{a \in T} p_a\Big)^{2x},

    0 when :math:`A_l(K) \not\subseteq E_l`. The likelihood is
    :math:`L(x) = \prod_l P_x(U_l)` and the posterior

    .. math::

       P(x \mid E) = \frac{\pi(x) L(x)}{\sum_{x'} \pi(x') L(x')}.

    Computed on the log scale.

    **Algorithm**

    For each marker and each :math:`x`, the sum runs over all :math:`2^{|U_l|}` subsets
    :math:`T` (at most 20 alleles to explain, else refused), and :math:`P_x(U_l) = 0` at
    once when :math:`|U_l| > 2x`; a sum that rounding leaves below 0 is set to 0. The
    :math:`\log_{10}` likelihoods are added over markers (:math:`-\infty` for a marker
    whose known alleles are not all seen), the log prior added, the largest subtracted
    before exponentiating, and the weights normalised. Nothing is iterated.
    :math:`O(\sum_l 2^{|U_l|} |U_l| \cdot x_{\max})` operations.

    **Assumptions and limits**

    No drop-out, drop-in or peak heights (see ``semilr()`` and ``gmixlr()`` for those):
    a mixture with masked or dropped alleles makes too few contributors look likely. No
    coancestry. The posterior depends on the prior and on ``xmax``.

    **References**

    Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science. In
    Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, chapter 8, section 8.6.1. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-8
    <https://doi.org/10.1201/9780367527709-8>`__

    Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I., Walsh, K. A. J. and
    Buckleton, J. (1997). Interpreting DNA mixtures. *Journal of Forensic Sciences*,
    42(2), 213-222. `https://doi.org/10.1520/JFS14100J
    <https://doi.org/10.1520/JFS14100J>`__

    .. rdoc end

    Examples
    --------
    >>> m = {"locus": ["L", "L"], "allele": ["a", "b"]}
    >>> f = {"locus": ["L"] * 3, "allele": ["a", "b", "c"], "freq": [0.1, 0.2, 0.7]}
    >>> round(ncpost(mix=m, freq=f, xmax=2)['post'][0], 4)
    0.8621
    """
    return jcall("ncpost", mix=mix, freq=freq, ref=ref, known=known, xmax=xmax, prior=prior)


def ncntst(mix: Any, freq: Any, ref: Any, poi: Any, known: Any = None, xp: Any = 0, xd: Any = 1,
           nsim: Any = 10000, seed: Any = None, level: Any = 0.95, emax: Any = 1000000) -> Any:
    r"""Non-contributor test of a mixture likelihood ratio.

    The arguments and the result are those of R's ``ncntst()``.


    .. rdoc begin

    Parameters
    ----------
    mix
        The alleles seen: a data frame with columns ``locus`` and ``allele``.
    freq
        The allele frequencies: a data frame with columns ``locus``, ``allele`` and
        ``freq``.
    ref
        Reference profiles: a data frame with columns ``id``, ``locus``, ``a1`` and
        ``a2``.
    poi
        The id of the person of interest in ``ref``.
    known
        The ids of undisputed contributors in ``ref`` (``NULL``: none).
    xp
        The numbers of unknown contributors under :math:`H_p` and :math:`H_d`: whole
        numbers from 0 to 10; 0 and 1 by default.
    xd
        The numbers of unknown contributors under :math:`H_p` and :math:`H_d`: whole
        numbers from 0 to 10; 0 and 1 by default.
    nsim
        The number of draws when the exact distribution is too large. Default 10000.
    seed
        ``NULL`` (one is drawn from R's generator) or a whole number from 0 to
        2147483647.
    level
        The confidence level of the interval of a simulated :math:`p`. Default 0.95.
    emax
        The largest number of combinations enumerated exactly. Default ``1e6``.

    Returns
    -------
    A list: ``lr`` and ``log10lr`` (the person of interest's), ``p``, ``lo``, ``hi``,
    ``bound`` (:math:`\min(1, 1/\mathrm{LR})`), ``mean``, ``mthd``, ``nsim`` (0 when
    exact), ``seed`` (``NULL`` when exact) and ``locus``, a data frame (``locus``,
    ``lr``, ``mean``).

    Errors: as ``ncpost()``; a person of interest or known contributor not in ``ref``;
    a mixture that the alleles of :math:`H_d` cannot explain.

    .. rdoc end

    Notes
    -----
    :math:`p = P\{\mathrm{LR}(g) \ge \mathrm{LR}_{\mathrm{POI}}\}` for an
    unrelated genotype :math:`g` in Hardy-Weinberg proportions, under the
    ``mixlr`` model (Gill and Haned 2013; Weir 2020, sec. 11.2). Exact
    enumeration when at most ``emax`` combinations, else ``nsim`` draws (of
    ``cunif`` at ``seed``) with a Clopper-Pearson interval. ``mean`` is
    :math:`E[\mathrm{LR}(g)]`, exactly 1 when ``xd == xp + 1``, whence
    :math:`p \le 1/\mathrm{LR}`.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    At marker :math:`l`: alleles seen :math:`E_l`, summed frequency :math:`P_l`;
    undisputed known contributors :math:`K` with alleles :math:`A_l(K)`; the person of
    interest :math:`G`. :math:`H_p`: :math:`K`, :math:`G` and :math:`x_p` unknowns;
    :math:`H_d`: :math:`K` and :math:`x_d` unknowns. With :math:`P_x(U)` as in
    ``mixlr()`` and ``ncpost()``,

    .. math::

       \mathrm{LR}_l(g) = \frac{P_{x_p}(E_l \setminus (A_l(K) \cup g))}{P_{x_d}(E_l \setminus A_l(K))}\, 1\{A_l(K) \cup g \subseteq E_l\},

    and :math:`\mathrm{LR}(g) = \prod_l \mathrm{LR}_l(g_l)`. The test statistic is
    :math:`\mathrm{LR}_{\mathrm{POI}} = \mathrm{LR}(G)`, and its reference distribution
    that of :math:`\mathrm{LR}(g)` for a random unrelated genotype :math:`g`, drawn in
    Hardy-Weinberg proportions independently across markers.

    **Test**

    .. math::

       p = P\{\mathrm{LR}(g) \ge \mathrm{LR}_{\mathrm{POI}}\},

    one-sided, ties counted (a relative tolerance of :math:`10^{-9}`). The bound
    :math:`p \le 1/\mathrm{LR}_{\mathrm{POI}}` holds whenever
    :math:`E[\mathrm{LR}(g)] \le 1` (Markov's inequality), in particular when
    :math:`x_d = x_p + 1`, where :math:`E[\mathrm{LR}(g)] = 1` exactly; ``mean`` reports
    :math:`E[\mathrm{LR}(g)] = \prod_l E[\mathrm{LR}_l]`, exact. Method ``"exact"``: when
    the product over markers of the numbers of genotypes with a positive ratio is at
    most ``emax``, every combination is enumerated and :math:`p` is exact
    (``lo = hi = p``). Method ``"sim"``: ``nsim`` genotypes are drawn, marker by marker by
    the inverse of the distribution function over the genotypes of positive ratio
    (alleles in order of first appearance in ``mix``, genotypes :math:`(i, j)`,
    :math:`i \le j`, by :math:`i` then :math:`j`) and then all others, from the uniforms
    of ``cunif()`` at ``seed`` (draw :math:`s`, marker :math:`l` uses the
    :math:`((s - 1)L + l)`-th), and :math:`\hat p` is the share reaching the observed ratio
    with a two-sided Clopper-Pearson interval at ``level``.

    **Algorithm**

    At each marker the genotypes :math:`g = (i, j)`, :math:`i \le j`, over the alleles of
    :math:`E_l` are listed with their Hardy-Weinberg probabilities :math:`p_i^2` or
    :math:`2 p_i p_j` (the frequencies of ``freq``, not renormalised) and their ratios
    :math:`\mathrm{LR}_l(g)`; only those with a positive ratio are kept, so a genotype
    carrying an allele outside :math:`E_l` (ratio 0) enters as the remaining
    probability :math:`1 - \sum`. When :math:`\mathrm{LR}_{\mathrm{POI}} = 0`, :math:`p = 1`
    with no computation. Otherwise, when the product of the numbers of kept genotypes
    is at most ``emax``, the outer products of the ratios and of the probabilities over
    markers are formed and

    .. math::

       p = \sum_{g:\ \mathrm{LR}(g) \ge (1 - 10^{-9}) \mathrm{LR}_{\mathrm{POI}}} \prod_l P(g_l)

    is summed (memory and time proportional to that product). Else the simulated share
    :math:`\hat p = k / B` with :math:`B` = ``nsim`` and :math:`k` the draws reaching
    :math:`(1 - 10^{-9}) \mathrm{LR}_{\mathrm{POI}}`, and the interval
    :math:`[B_{\alpha/2}(k, B - k + 1), B_{1-\alpha/2}(k + 1, B - k)]`, 0 at :math:`k = 0` and 1 at
    :math:`k = B`, :math:`B_q(a, b)` the :math:`q` quantile of the beta distribution and
    :math:`\alpha = 1 - \mathrm{level}`.

    **Assumptions**

    The ``mixlr()`` model: no drop-out or drop-in, no peak heights, no coancestry; the
    alternative contributor is unrelated to the person of interest. The test describes
    the ratio's behaviour for non-contributors; it is not the probability that the
    person of interest did not contribute.

    **References**

    Gill, P. and Haned, H. (2013). A new methodological framework to interpret complex
    DNA profiles using likelihood ratios. *Forensic Science International: Genetics*,
    7(2), 251-263. `https://doi.org/10.1016/j.fsigen.2012.11.002
    <https://doi.org/10.1016/j.fsigen.2012.11.002>`__

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11,
    section 11.2. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same handbook,
    chapter 10, section 10.3.3. `https://doi.org/10.1201/9780367527709-10
    <https://doi.org/10.1201/9780367527709-10>`__

    .. rdoc end

    Examples
    --------
    >>> m = {"locus": ["L"] * 4, "allele": ["a", "b", "c", "d"]}
    >>> f = {"locus": ["L"] * 4, "allele": ["a", "b", "c", "d"], "freq": [0.1, 0.2, 0.05, 0.15]}
    >>> r = {"id": ["V", "S"], "locus": ["L", "L"], "a1": ["a", "c"], "a2": ["b", "d"]}
    >>> round(ncntst(mix=m, freq=f, ref=r, poi="S", known="V")['p'], 4)
    0.015
    """
    return jcall("ncntst", mix=mix, freq=freq, ref=ref, poi=poi, known=known, xp=xp, xd=xd,
                 nsim=nsim, seed=seed, level=level, emax=emax)


def semilr(alle: Any, freq: Any, ref: Any = None, hp: Any = None, nc: Any = None, hd: Any = None,
         d: Any = 0.1, pc: Any = 0.05, theta: Any = 0) -> Any:
    r"""Semi-continuous mixture likelihood ratio with drop-out and drop-in.

    The arguments and the result are those of R's ``semilr()``.


    .. rdoc begin

    Parameters
    ----------
    alle
        The alleles seen: a data frame with columns ``locus`` and ``allele``. A marker
        of ``freq`` with no allele seen counts (everything dropped out).
    freq
        The allele frequencies: a data frame with columns ``locus``, ``allele`` and
        ``freq``; every allele seen must be listed.
    ref
        ``NULL`` (the default) for none, or reference profiles: a data frame with
        columns ``id``, ``locus``, ``a1`` and ``a2``. Every profile typed at a marker
        conditions the unknowns' genotypes when ``theta`` is above 0.
    hp
        The ids of the profiles of ``ref`` that contribute under each account
        (``NULL``: none).
    nc
        The number of contributors: one whole number from 1 to 5.
    hd
        The ids of the profiles of ``ref`` that contribute under each account
        (``NULL``: none).
    d
        The drop-out chance per allele copy: from 0, below 1 (default 0.1).
    pc
        The drop-in chance per marker: from 0, below 1 (default 0.05).
    theta
        The coancestry coefficient: from 0, below 1 (default 0).

    Returns
    -------
    A list: ``lr``, ``log10lr`` and ``locus``, a data frame (``locus``, ``lp``, ``ld``,
    the likelihoods under each account, and ``log10lr``).

    .. rdoc end

    Notes
    -----
    :math:`P(E\mid g) = \Delta(g)\prod_{a\in E, m_a>0}(1-D^{m_a})\prod_{a\notin
    E, m_a>0} D^{m_a}`, :math:`\Delta = 1 - C` when every allele seen is
    carried, else :math:`\prod C p_a` over the alleles seen and not carried
    (LRmix convention); unknowns' genotypes by the sampling formula given
    every reference profile; unseen alleles merged into one; exact
    enumeration (at most 2 million terms a marker). Weir (2020), sec. 11.4.1;
    Gill et al. (2006). :math:`D` and :math:`C` given, not integrated.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    At marker :math:`l`: :math:`E` the set of alleles seen; contributors
    :math:`k = 1, \dots, n_c`, those of the account's list (``hp`` or ``hd``) with their
    reference genotypes, the rest unknown people whose genotypes :math:`g` are summed
    over; :math:`m_a(g)` the number of copies of allele :math:`a` among all
    contributors. :math:`D` (``d``) is the chance that one copy of an allele drops out,
    independently of the others (a homozygote drops out with :math:`D^2`); :math:`C`
    (``pc``) the drop-in chance, :math:`p_a` the frequencies. Alleles not seen are
    taken together as one allele :math:`Q` of frequency :math:`1 - \sum_{a \in E} p_a`,
    which is exact: all their copies must drop out whichever they are.

    **Estimator**

    .. math::

       P(E \mid g) = \Delta(g) \prod_{a \in E,\, m_a > 0} (1 - D^{m_a}) \prod_{a \notin E,\, m_a > 0} D^{m_a},

    with the drop-in factor :math:`\Delta(g) = 1 - C` when every allele seen is carried by
    a contributor and :math:`\Delta(g) = \prod_{a \in E,\, m_a = 0} C p_a` otherwise: the LRmix
    convention (Haned 2011): an allele seen that a contributor carries is that
    contributor's, each allele seen that no contributor carries is a drop-in. The
    marker's likelihood is :math:`L = \sum_g P(g) P(E \mid g)` with :math:`P(g)` the product,
    over the unknowns' alleles drawn in turn, of the sampling formula

    .. math::

       \frac{x_a \theta + (1 - \theta) p_a}{1 + (n - 1)\theta},

    :math:`x_a` the copies of :math:`a` among the :math:`n` alleles of every profile in
    ``ref`` typed at the marker and of the unknowns drawn before, times 2 for each
    heterozygous unknown. Markers are independent:

    .. math::

       \mathrm{LR} = \prod_l \frac{L_l(H_p)}{L_l(H_d)}.

    **Algorithm, assumptions and limits**

    Exact enumeration of the unknowns' genotypes over the alleles seen and :math:`Q`:
    :math:`(K(K + 1)/2)^u` terms for :math:`K` such alleles and :math:`u` unknowns,
    refused above 2 million at a marker. :math:`D` and :math:`C` are given, not
    estimated, the same for every contributor and marker; integration over :math:`D` is
    not done. No relatives among the contributors, no stutter, no degradation. The
    ratio weighs the two accounts only. Assumptions: independent drop-out of copies,
    independent markers, Hardy-Weinberg (or the coancestry formula) for the unknowns,
    and the number of contributors known.

    Errors: an allele seen that is not in ``freq``; a contributor without a genotype at
    a marker; more listed contributors than ``nc``; too many genotype combinations.

    **References**

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11,
    section 11.4.1. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Gill, P., Brenner, C. H., Buckleton, J. S., Carracedo, A., Krawczak, M., Mayr, W.
    R., Morling, N., Prinz, M., Schneider, P. M. and Weir, B. S. (2006). DNA commission
    of the International Society of Forensic Genetics: recommendations on the
    interpretation of mixtures. *Forensic Science International*, 160(2-3), 90-101.
    `https://doi.org/10.1016/j.forsciint.2006.04.009
    <https://doi.org/10.1016/j.forsciint.2006.04.009>`__

    Gill, P. and Haned, H. (2013). A new methodological framework to interpret complex
    DNA profiles using likelihood ratios. *Forensic Science International: Genetics*,
    7(2), 251-263. `https://doi.org/10.1016/j.fsigen.2012.11.002
    <https://doi.org/10.1016/j.fsigen.2012.11.002>`__

    .. rdoc end

    Examples
    --------
    >>> a = {"locus": ["L"], "allele": ["a"]}
    >>> f = {"locus": ["L", "L"], "allele": ["a", "b"], "freq": [0.1, 0.2]}
    >>> r = {"id": ["S"], "locus": ["L"], "a1": ["a"], "a2": ["b"]}
    >>> round(semilr(alle=a, freq=f, ref=r, hp="S", nc=1, d=0.3, pc=0.05)['lr'], 4)
    4.4413
    """
    return jcall("semilr", alle=alle, freq=freq, ref=ref, hp=hp, nc=nc, hd=hd, d=d, pc=pc,
                 theta=theta)


def alfreq(prof: Any, cnt: Any, theta: Any = 0, a: Any = 0.5, q: Any = 0.99, nsim: Any = 10000,
           seed: Any = None) -> Any:
    r"""Dirichlet uncertainty of a profile match probability.

    The arguments and the result are those of R's ``alfreq()``.


    .. rdoc begin

    Parameters
    ----------
    prof
        The profile: a data frame with columns ``locus``, ``a1``, ``a2``.
    cnt
        The database counts: a data frame with columns ``locus``, ``allele`` and ``n``
        (whole numbers from 0); every marker of ``prof`` must appear.
    theta
        The coancestry coefficient: from 0, below 1. Default ``0``.
    a
        The Dirichlet prior parameter: one positive number. Default ``0.5``.
    q
        The quantile of the match probability reported: in (0, 1). Default ``0.99``.
    nsim
        The number of posterior draws: 100 to 1e6. Default ``10000``.
    seed
        ``NULL`` (one is drawn from R's generator) or a whole number from 0 to
        2147483647.

    Returns
    -------
    A list: ``mp``, ``mean``, ``up``, ``log10lr``, ``log10lo``; ``locus``, a data frame
    (``locus``, ``a1``, ``a2``, ``mp``, ``mean``, ``up``, the marker's own figures);
    ``nsim``; ``seed``, the seed used (drawn when ``seed`` is ``NULL``).

    .. rdoc end

    Notes
    -----
    Posterior :math:`\mathrm{Dirichlet}(n_{lu} + a)` of each marker's allele
    proportions, the alleles other than the profile's merged (exact);
    ``mp`` at the sample proportions, ``mean`` and ``up`` (the ``q``
    quantile, type 7) of the Balding-Nichols match probability over
    ``nsim`` draws (gamma variates by inversion of ``cunif`` uniforms at
    ``seed``). ``log10lo`` is :math:`-\log_{10}` of ``up``. Weir (2020), sec.
    11.2; Dawid and Mortera (2020), sec. 8.7.1.


    .. rdoc begin

    From the R help page:

    Errors: ``prof`` with a marker twice or missing from ``cnt``; counts not whole
    numbers from 0; a marker with no count.

    **Setting and notation**

    At marker :math:`l` the database holds :math:`n_{lu}` copies of allele :math:`u`
    among :math:`N_l = \sum_u n_{lu}`; :math:`K_l` alleles are listed (a profile allele
    not listed is added with count 0). With a symmetric Dirichlet prior of parameter
    :math:`a` on the :math:`K_l` proportions, the posterior is
    :math:`\mathrm{Dirichlet}(n_{lu} + a)`. Only the profile's alleles matter, so the
    other alleles are merged into one category of parameter :math:`\sum (n_{lu} + a)` over
    them, which is exact for a Dirichlet. The profile's match probability is
    :math:`\mathrm{MP} = \prod_l m_l(\pi_l)`, :math:`m_l` the Balding-Nichols formula of
    ``gtmp()`` at :math:`\theta`.

    **Estimators**

    ``mp``: the match probability at the sample proportions :math:`n_{lu} / N_l` (0, and
    the ratio infinite, for an allele unseen). ``mean`` and ``up``: the mean and the
    ``q`` quantile (type 7) of :math:`\mathrm{MP}` over ``nsim`` posterior draws;
    ``log10lr`` is :math:`-\log_{10} \mathrm{mp}` and ``log10lo``
    :math:`-\log_{10} \mathrm{up}`, the ratio not exceeded with posterior probability
    ``q``. For :math:`\theta = 0` the posterior mean is known exactly:
    :math:`\alpha_u(\alpha_u + 1) / (\alpha_0(\alpha_0 + 1))` for a homozygote and
    :math:`2\alpha_u\alpha_v / (\alpha_0(\alpha_0 + 1))` for a heterozygote,
    :math:`\alpha_u = n_u + a`, :math:`\alpha_0 = N + K a`; the Monte Carlo mean estimates it.

    **Algorithm**

    Draw :math:`s` takes, for every marker in order and every category in order (first
    allele, second allele if different, the rest), the next uniform :math:`u` of
    ``cunif()`` at ``seed`` and the gamma variate :math:`G^{-1}(u; \alpha)`; the
    proportions are the variates over their sum. The command line draws the same
    numbers.

    **Assumptions**

    The database is a random sample of the relevant population; markers are
    independent; the prior parameter :math:`a` matters for rare alleles (0.5, the
    default, is Jeffreys's; 1 is uniform).

    **References**

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11,
    section 11.2. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science. In the
    same handbook, chapter 8, section 8.7.1. `https://doi.org/10.1201/9780367527709-8
    <https://doi.org/10.1201/9780367527709-8>`__

    .. rdoc end

    Examples
    --------
    >>> p = {"locus": ["L"], "a1": ["a"], "a2": ["b"]}
    >>> c = {"locus": ["L"] * 3, "allele": ["a", "b", "c"], "n": [20, 40, 140]}
    >>> round(alfreq(prof=p, cnt=c, nsim=200, seed=7)['mp'], 4)
    0.04
    """
    return jcall("alfreq", prof=prof, cnt=cnt, theta=theta, a=a, q=q, nsim=nsim, seed=seed)


def dviscr(rem: Any, refs: Any, freq: Any, rel: Any) -> Any:
    r"""Kinship screen of remains against relatives' reference profiles.

    The arguments and the result are those of R's ``dviscr()``.


    .. rdoc begin

    Parameters
    ----------
    rem
        The profiles to identify: a data frame with columns ``id``, ``locus``, ``a1``
        and ``a2``.
    refs
        The reference profiles, same form.
    freq
        The allele frequencies: a data frame with columns ``locus``, ``allele`` and
        ``freq``; every allele of ``rem`` must be listed.
    rel
        The relationship of each reference to the person sought: ``"self"``,
        ``"parent"``, ``"sibling"``, ``"half"`` or ``"cousin"``, as a character vector
        named by the ids of ``refs``, or one value for all.

    Returns
    -------
    A data frame, one row per pair, by decreasing index (ties by ``rem``, then ``ref``,
    in byte order): ``rem``, ``ref``, ``rel``, ``nloc``, ``log10lr``, ``lr`` and
    ``nfp``.

    Errors: profiles not in that form; an unknown relationship or a reference without
    one; an allele of ``rem`` not in ``freq``.

    .. rdoc end

    Notes
    -----
    For every pair, :math:`\mathrm{KI} = k_0 + k_1 \tfrac12\sum_{x\in G_1}
    q_x(G_2)/P(G_2) + k_2 1\{G_2 = G_1\}/P(G_2)` per marker typed in both,
    multiplied over markers (as ``kinidx``), with :math:`(k_0,k_1,k_2)` of
    self, parent, sibling, half or cousin; ranked by decreasing index.
    ``nfp`` is :math:`\min(N, N/\mathrm{KI})`, Markov's bound on the
    expected unrelated pairs reaching the index. Weir (2020), sec. 12.2.2.3
    and 12.3; Brenner and Weir (2003).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    For remains profile :math:`G_2` and reference :math:`G_1` whose relationship to the
    person sought has identity-by-descent probabilities :math:`(k_0, k_1, k_2)`: (0, 0, 1) for ``"self"``, (0, 1, 0) ``"parent"`` (or child), (1/4, 1/2, 1/4)
    ``"sibling"``, (1/2, 1/2, 0) ``"half"`` (half sibling, grandparent, uncle) and
    (3/4, 1/4, 0) ``"cousin"``.

    **Estimator**

    At a marker, with :math:`P(G_2)` the product-rule probability of :math:`G_2`,

    .. math::

       \mathrm{KI} = k_0 + k_1 \frac{\tfrac12 \sum_{x \in G_1} q_x(G_2)}{P(G_2)} + k_2 \frac{1\{G_2 = G_1\}}{P(G_2)},

    the sum over the two alleles of :math:`G_1`, with :math:`q_x(G_2)` the chance that
    a person given :math:`x` by descent and another allele at random has :math:`G_2`:
    :math:`p_x` if :math:`G_2 = xx`, :math:`p_y` if :math:`G_2 = xy`, 0 if :math:`G_2`
    lacks :math:`x`. The pair's index is the product over the markers typed in both;
    ``nloc`` counts them.

    **Error rates**

    For any relationship the index is a likelihood ratio, so its mean over unrelated
    pairs is 1 and, by Markov's inequality, an unrelated pair reaches an index
    :math:`t` with chance at most :math:`\min(1, 1/t)` (a chance is at most 1): among
    :math:`N` unrelated pairs at most :math:`\min(N, N/t)` are expected at or above
    :math:`t`. ``nfp`` gives that bound for each pair's index (:math:`N` the number of
    pairs screened, an upper bound on the unrelated ones), so an index below 1 gives
    :math:`N`.

    **Algorithm**

    For every pair of a remains profile and a reference: the markers typed in both, the
    marker index above from ``freq`` (an allele absent from ``freq`` is refused), their
    product, and ``nfp`` :math:`= \min(N, N / KI)`; the pairs sorted by index, largest
    first (ties by ``rem``, then ``ref``). :math:`O(n_{rem}\, n_{ref}\, L)` for :math:`L`
    markers.

    **Assumptions and limits**

    Unrelated founders, Hardy-Weinberg and independent markers, no mutation (one
    inconsistent marker gives an index of 0 for parent and self), no coancestry, and
    frequencies from the relevant population. A pair is compared at the markers both
    profiles have, so pairs with fewer markers carry less weight. A high index is a
    lead, not an identification.

    **References**

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 12, sections 12.2.2.3 and 12.3.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    Brenner, C. H. and Weir, B. S. (2003). Issues and strategies in the DNA
    identification of World Trade Center victims. *Theoretical Population Biology*,
    63(3), 173-178. `https://doi.org/10.1016/S0040-5809(03)00008-X
    <https://doi.org/10.1016/S0040-5809(03)00008-X>`__

    .. rdoc end

    Examples
    --------
    >>> f = {"locus": ["L"] * 3, "allele": ["u", "v", "w"], "freq": [0.1, 0.2, 0.7]}
    >>> p = {"id": ["R"], "locus": ["L"], "a1": ["u"], "a2": ["v"]}
    >>> q = {"id": ["F"], "locus": ["L"], "a1": ["u"], "a2": ["v"]}
    >>> round(dviscr(rem=p, refs=q, freq=f, rel="sibling")['lr'][0], 3)
    8.375
    """
    return jcall("dviscr", rem=rem, refs=refs, freq=freq, rel=rel)
