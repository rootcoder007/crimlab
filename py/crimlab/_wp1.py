# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Forensic statistics of the Handbook of Forensic Statistics (R/frstat.R,
R/detcrv.R, R/cjpost.R, R/pwr2s.R, R/pmeta.R, R/bbxbay.R, R/snpkin.R,
R/cmcnt.R), through the command-line bridge."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def frstat(x: Any, same: Any, diff: Any, mthd: Any = "emp", dir: Any = "high") -> Any:
    r"""FRStat: the ratio of the two error rates at an observed score.

    The arguments and the result are those of R's ``frstat()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The case scores: finite numbers.
    same
        Calibration scores of mated and non-mated pairs: finite numbers, at least two
        each.
    diff
        Calibration scores of mated and non-mated pairs: finite numbers, at least two
        each.
    mthd
        ``"emp"`` (empirical tails) or ``"gauss"`` (normal tails). Default ``"emp"``.
    dir
        ``"high"`` (larger scores more similar) or ``"low"`` (a distance). Default
        ``"high"``.

    Returns
    -------
    A data frame, one row per case score: ``x``, ``pex`` (the rate of erroneous
    exclusion), ``pid`` (the rate of erroneous identification), ``ratio`` and
    ``log10ratio``.

    Errors: non-finite scores; fewer than two scores in a class; with ``"gauss"``, a
    class whose scores do not vary.

    .. rdoc end

    Notes
    -----
    :math:`\mathrm{FRStat}(x) = \hat P(S \le x \mid \text{mated}) /
    \hat P(S \ge x \mid \text{non-mated})` (``dir = "high"``), empirical
    shares (``"emp"``) or normal tails with the class means and standard
    deviations (``"gauss"``); with ``dir = "low"`` the inequalities are
    reversed. A ratio of tail probabilities, not a likelihood ratio
    (Neumann et al. 2020, sec. 13.6; Swofford et al. 2018).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Calibration scores :math:`s_1, \dots, s_{N_s}` of mated and :math:`d_1, \dots, d_{N_d}`
    of non-mated pairs, from a design that samples one random pair per comparison (the
    common-source sampling of sec. 13.4.2.1); a case score :math:`x`. With
    ``dir = "high"`` a larger score means more similar.

    **Estimators**

    .. math::

       \mathrm{FRStat}(x) = \frac{\hat P(S \le x \mid \text{mated})}{\hat P(S \ge x \mid \text{non-mated})} = \frac{\mathrm{pex}(x)}{\mathrm{pid}(x)}.

    ``mthd = "emp"``: the empirical shares,
    :math:`\mathrm{pex} = N_s^{-1} \sum_i 1(s_i \le x)`,
    :math:`\mathrm{pid} = N_d^{-1} \sum_j 1(d_j \ge x)`; a ratio with :math:`\mathrm{pid} = 0`
    is ``Inf`` (0/0 is ``NaN``). ``mthd = "gauss"``: normal tails with the class means
    and standard deviations (divisor :math:`N - 1`),
    :math:`\mathrm{pex} = \Phi((x - \hat\mu_s)/\hat\sigma_s)`,
    :math:`\mathrm{pid} = 1 - \Phi((x - \hat\mu_d)/\hat\sigma_d)`, computed with the upper
    tail directly so that small rates keep their digits. Swofford et al. fit other
    parametric families chosen by a Kolmogorov-Smirnov test; Neumann et al. note that
    such a test does not check the tails that the ratio depends on. With ``dir = "low"``
    (a distance) the inequalities are reversed:
    :math:`\hat P(S \ge x \mid \text{mated}) / \hat P(S \le x \mid \text{non-mated})`.

    **Assumptions and what is not done**

    The calibration pairs represent the case's conditions; the statistic addresses
    common-source propositions only and takes no account of the rarity of the features
    of the trace (Neumann et al. 2020, limitations 1 to 3). No interval is computed.
    Ties at :math:`x` count in both tails.

    **References**

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 13, section 13.6.
    Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    Swofford, H. J., Koertner, A. J., Zemp, F., Ausdemore, M., Liu, A. and Salyards, M.
    J. (2018). A method for the statistical interpretation of friction ridge skin
    impression evidence: method development and validation. *Forensic Science
    International*, 287, 113-126. `https://doi.org/10.1016/j.forsciint.2018.03.043
    <https://doi.org/10.1016/j.forsciint.2018.03.043>`__

    .. rdoc end

    Examples
    --------
    >>> r = frstat(x=6, same=[5, 6, 7, 8, 9], diff=[1, 2, 3, 4, 6, 7])
    >>> round(r['ratio'][0], 6)
    1.2
    """
    return jcall("frstat", x=x, same=same, diff=diff, mthd=mthd, dir=dir)


def detcrv(same: Any, diff: Any) -> Any:
    r"""DET curve, ROC convex-hull equal error rate, precision and recall.

    The arguments and the result are those of R's ``detcrv()``.


    .. rdoc begin

    Parameters
    ----------
    same
        Scores (or log likelihood ratios) of same-source and different-source
        comparisons: finite numbers, at least one each.
    diff
        Scores (or log likelihood ratios) of same-source and different-source
        comparisons: finite numbers, at least one each.

    Returns
    -------
    A list of class ``detcrv``: ``tab``, a data frame with one row per threshold:
    ``thr``, ``pfa``, ``pmiss``, ``prec``, ``rec``; ``eer``; ``hull``, a data frame
    ``pfa``, ``pmiss`` of the hull vertices; ``same``, ``diff``.

    Errors: non-finite scores; an empty class.

    .. rdoc end

    Notes
    -----
    :math:`P_\mathrm{miss}(t) = N_s^{-1}\sum_i 1(s_i \le t)`,
    :math:`P_\mathrm{fa}(t) = N_d^{-1}\sum_j 1(d_j > t)` for
    :math:`t = -\infty` and every distinct score;
    :math:`\mathrm{EER} = \max_w \min_t \{w P_\mathrm{fa} + (1 - w)
    P_\mathrm{miss}\}`, where the lower convex hull crosses
    :math:`P_\mathrm{fa} = P_\mathrm{miss}` (Brummer and du Preez 2006).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Scores :math:`s_1, \dots, s_{N_s}` of same-source (target) and
    :math:`d_1, \dots, d_{N_d}` of different-source (non-target) comparisons; a larger
    score supports the same source. At threshold :math:`t` the system decides "same
    source" when the score exceeds :math:`t`.

    **Estimators**

    .. math::

       P_\mathrm{miss}(t) = \frac{1}{N_s} \sum_i 1(s_i \le t), \qquad P_\mathrm{fa}(t) = \frac{1}{N_d} \sum_j 1(d_j > t),

    for :math:`t = -\infty` and every distinct score, so the points run from
    :math:`(P_\mathrm{fa}, P_\mathrm{miss}) = (1, 0)` to :math:`(0, 1)`. Recall is
    :math:`1 - P_\mathrm{miss}` and precision
    :math:`\mathrm{TP} / (\mathrm{TP} + \mathrm{FP})` with
    :math:`\mathrm{TP} = N_s (1 - P_\mathrm{miss})`, :math:`\mathrm{FP} = N_d P_\mathrm{fa}`
    (``NA`` where nothing is called same source); precision depends on the ratio
    :math:`N_s / N_d` of the set, so it describes casework only where that ratio is the
    casework one.

    The equal error rate is that of the ROC convex hull (ROCCH-EER; Brummer and du
    Preez 2006):

    .. math::

       \mathrm{EER} = \max_{w \in [0, 1]} \min_t \{w\,P_\mathrm{fa}(t) + (1 - w)\,P_\mathrm{miss}(t)\},

    the point where the lower convex hull of the points crosses
    :math:`P_\mathrm{fa} = P_\mathrm{miss}`. It is the largest error a threshold set for
    the worst prior can be held to, and is defined for ties and for few scores, unlike
    the crossing of the step curves (Martin et al. 1997). The hull holds the two
    trivial decisions (always or never same source), so the EER is at most 1/2.

    **Algorithm**

    Sort the pooled scores once, :math:`O((N_s + N_d)\log(N_s + N_d))`; the lower hull by
    Andrew's monotone chain over the points in increasing :math:`P_\mathrm{fa}`; the
    EER by linear interpolation on the hull edge where
    :math:`P_\mathrm{miss} - P_\mathrm{fa}` changes sign.

    **Assumptions**

    Comparisons independent and representative of casework; the curve measures
    discrimination only: a set of likelihood ratios with a good DET curve can be badly
    calibrated (Ramos et al. 2020, sec. 7.4). No interval is computed.

    **References**

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K., Kaye, D. H.
    and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 7, section 7.4,
    Figure 7.3. Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H. (2020). An
    introduction to firearms examination for researchers in statistics. In the same
    handbook, chapter 16, section 16.4, Figure 16.8.
    `https://doi.org/10.1201/9780367527709-16
    <https://doi.org/10.1201/9780367527709-16>`__

    Martin, A., Doddington, G., Kamm, T., Ordowski, M. and Przybocki, M. (1997). The
    DET curve in assessment of detection task performance. *Proceedings of Eurospeech
    1997*, 1895-1898. `https://doi.org/10.21437/eurospeech.1997-504
    <https://doi.org/10.21437/eurospeech.1997-504>`__

    Brummer, N. and du Preez, J. (2006). Application-independent evaluation of speaker
    detection. *Computer Speech and Language*, 20(2-3), 230-275.
    `https://doi.org/10.1016/j.csl.2005.08.001
    <https://doi.org/10.1016/j.csl.2005.08.001>`__

    .. rdoc end

    Examples
    --------
    >>> round(detcrv(same=[2, 4, 5], diff=[1, 3, 4])['eer'], 6)
    0.333333
    """
    return jcall("detcrv", same=same, diff=diff)


def cjpost(x: Any, n: Any, fam: Any = "binom", a: Any = 1, b: Any = 1, level: Any = 0.95,
           thr: Any = None) -> Any:
    r"""Conjugate posterior of a proportion (beta) or a rate (gamma).

    The arguments and the result are those of R's ``cjpost()``.


    .. rdoc begin

    Parameters
    ----------
    x
        The count: a whole number from 0 (at most ``n`` for ``"binom"``); for the
        methods, a ``cjpost`` result.
    n
        The trials (``"binom"``, a whole number from 0) or the exposure (``"pois"``, a
        number from 0).
    fam
        ``"binom"`` (beta prior, the default) or ``"pois"`` (gamma prior).
    a
        The prior parameters :math:`\alpha, \beta`: positive numbers (for ``"pois"``
        ``b`` is the rate). Defaults ``a = 1``, ``b = 1``.
    b
        The prior parameters :math:`\alpha, \beta`: positive numbers (for ``"pois"``
        ``b`` is the rate). Defaults ``a = 1``, ``b = 1``.
    level
        The level of the credible interval. Default ``0.95``.
    thr
        ``NULL`` (no ``thr`` table), or thresholds :math:`\theta_0` for ``pthr``.

    Returns
    -------
    A list of class ``cjpost``: ``fam``; ``prior`` and ``post``, named parameters
    ``a``, ``b``; ``tab``, a data frame of one row: ``mean``, ``var``, ``sd``,
    ``median``, ``lo``, ``hi``, ``wt``, ``ptail``; ``thr``, a data frame ``thr``,
    ``pthr`` (``NULL`` without ``thr``); ``level``. Its plot method draws the prior and
    posterior densities with the interval's ends marked (the figure type of Handbook
    Figures 3.1 and 3.2).

    Errors: counts that are not whole numbers from 0, ``x`` above ``n``, non-positive
    prior parameters, ``level`` outside (0, 1).

    .. rdoc end

    Notes
    -----
    :math:`\theta \mid x \sim \mathrm{Beta}(\alpha + x, \beta + n - x)` or
    :math:`\mathrm{Gamma}(\alpha + x, \beta + n)` (rate :math:`\beta`);
    equal-tailed interval; ``wt`` the prior weight in the posterior mean;
    ``ptail`` the prior predictive :math:`P(X \ge x)` (beta-binomial or
    negative binomial). Banks and Tackett (2020), sec. 3.2.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    ``fam = "binom"``: :math:`x` successes in :math:`n` independent trials with
    probability :math:`\theta`, prior :math:`\theta \sim \mathrm{Beta}(\alpha, \beta)`
    (``a``, ``b``), density
    :math:`\pi(\theta) = \theta^{\alpha-1}(1-\theta)^{\beta-1} / B(\alpha, \beta)`.
    ``fam = "pois"``: a total count :math:`x` over an exposure :math:`n` (periods,
    person-years), :math:`x \sim \mathrm{Poisson}(n \theta)`, prior
    :math:`\theta \sim \mathrm{Gamma}(\alpha, \beta)` with rate :math:`\beta`: density
    :math:`\beta^\alpha \theta^{\alpha-1} e^{-\beta\theta} / \Gamma(\alpha)` (mean
    :math:`\alpha/\beta`; a scale parameterisation uses :math:`1/\beta`).

    **Posterior**

    .. math::

       \theta \mid x \sim \mathrm{Beta}(\alpha + x, \beta + n - x) \quad\text{or}\quad \mathrm{Gamma}(\alpha + x, \beta + n).

    With :math:`(\alpha^*, \beta^*)` the posterior parameters, the mean is
    :math:`\alpha^*/(\alpha^* + \beta^*)` (beta) or :math:`\alpha^*/\beta^*` (gamma), the
    variance :math:`\alpha^*\beta^* / \{(\alpha^*+\beta^*)^2 (\alpha^* + \beta^* + 1)\}` or
    :math:`\alpha^*/\beta^{*2}`. The posterior mean is :math:`c\,m_0 + (1 - c)\,x/n`,
    :math:`m_0` the prior mean, with prior weight ``wt``
    :math:`c = (\alpha + \beta)/(\alpha + \beta + n)` (beta) or :math:`\beta/(\beta + n)`
    (gamma). The interval is equal-tailed: the :math:`(1 \mp \mathrm{level})/2` quantiles
    of the posterior. ``pthr`` is :math:`P(\theta > \theta_0 \mid x)`.

    **Prior predictive tail**

    ``ptail`` is :math:`P(X \ge x)` for :math:`X` drawn from the prior predictive
    distribution: beta-binomial,
    :math:`P(X = k) = \binom{n}{k} B(k + \alpha, n - k + \beta) / B(\alpha, \beta)`, summed over
    :math:`k \ge x`; or negative binomial,

    .. math::

       P(X = k) = \frac{\Gamma(\alpha + k)}{k!\,\Gamma(\alpha)} \left(\frac{\beta}{\beta + n}\right)^\alpha \left(\frac{n}{\beta + n}\right)^k

    (equation of sec. 3.2.2 at :math:`n = 1`), computed as one minus the distribution
    function at :math:`x - 1`. It asks how surprising the count is for a unit whose rate
    is drawn from the prior; it is not a posterior quantity (Banks and Tackett 2020
    call it a hybrid).

    **Algorithm and assumptions**

    Closed forms; quantiles by ``stats::qbeta()`` and ``stats::qgamma()``, sums on the
    log scale. Independent trials with one probability, or a Poisson count with one
    rate per unit of exposure; the prior is the analyst's, and the posterior means
    nothing without it. No highest-density interval is given.

    **References**

    Banks, D. and Tackett, M. (2020). Bayesian methods and forensic inference. In
    Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, chapter 3, sections 3.2.1 and 3.2.2, Figures 3.1 and 3.2. Chapman and
    Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-3
    <https://doi.org/10.1201/9780367527709-3>`__

    Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. and Rubin, D.
    B. (2013). *Bayesian Data Analysis*, 3rd ed., chapter 2. Chapman and Hall/CRC, Boca
    Raton.

    .. rdoc end

    Examples
    --------
    >>> cjpost(x=9, n=1, fam="pois", a=16, b=4)['tab']['mean'][0] == 5
    True
    """
    return jcall("cjpost", x=x, n=n, fam=fam, a=a, b=b, level=level, thr=thr)


def pwr2s(delta: Any, sd: Any, n1: Any = None, n2: Any = None, alpha: Any = 0.05,
          power: Any = None, ratio: Any = 1, alt: Any = "two.sided", test: Any = "z") -> Any:
    r"""Power and sample size of a two-sample z or t comparison of means.

    The arguments and the result are those of R's ``pwr2s()``; ``n2`` left
    out is ``n1``.


    .. rdoc begin

    Parameters
    ----------
    delta
        The true differences to compute the power at: finite numbers (one row each).
    sd
        The standard deviation of one observation: one positive number.
    n1
        The sample sizes: whole numbers from 1 (with ``n1 + n2`` above 2 for ``"t"``);
        ``n2`` defaults to ``n1``. ``NULL`` for ``n1`` with ``power`` given.
    n2
        The sample sizes: whole numbers from 1 (with ``n1 + n2`` above 2 for ``"t"``);
        ``n2`` defaults to ``n1``. ``NULL`` for ``n1`` with ``power`` given.
    alpha
        The sizes of the test: numbers strictly between 0 and 1 (one row each). Default
        0.05.
    power
        ``NULL``, or the power wanted: one number above ``alpha`` and below 1; the
        sample sizes are then solved for.
    ratio
        With ``power``: :math:`n_2 / n_1`, one positive number. Default 1.
    alt
        ``"two.sided"`` (the default), ``"greater"`` (the second mean higher) or
        ``"less"``.
    test
        ``"z"`` (known ``sd``, the default) or ``"t"``.

    Returns
    -------
    A data frame of class ``pwr2s``, one row per ``delta`` and ``alpha`` (``delta``
    varying fastest): ``delta``, ``sd``, ``n1``, ``n2``, ``alpha``, ``se``
    (:math:`\sigma_d`), ``crit``, ``dcrit``, ``power``, ``beta``; with attributes
    ``alt`` and ``test``. Its plot method draws the power against the true difference,
    one curve per ``alpha``, the rows' differences marked by dotted lines.

    Errors: values out of range; ``power`` with ``n1``, or neither; ``delta`` of 0 with
    ``power`` (no size reaches it); no size up to 1e7 reaching it.

    .. rdoc end

    Notes
    -----
    :math:`\sigma_d = \sigma\sqrt{1/n_1 + 1/n_2}`, :math:`\Delta =
    \delta/\sigma_d`; z test: power :math:`\Phi(\Delta - z_{1-\alpha/2}) +
    \Phi(-\Delta - z_{1-\alpha/2})` (two-sided); t test: the noncentral t
    with :math:`n_1 + n_2 - 2` degrees of freedom and noncentrality
    :math:`\Delta` (algorithm AS 243). With ``power``, the smallest
    :math:`n_1` (:math:`n_2 = \lceil r n_1 \rceil`) reaching it. Kaye
    (2020), Table 2.7.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Two independent samples of sizes :math:`n_1` and :math:`n_2` from normal
    distributions with means :math:`\theta_1, \theta_2` and one standard deviation
    :math:`\sigma` (``sd``); the statistic is the difference of the sample means
    :math:`D`, with standard error :math:`\sigma_d = \sigma \sqrt{1/n_1 + 1/n_2}`.
    :math:`H_0: \delta = \theta_2 - \theta_1 = 0`; the power is computed at the alternative
    :math:`\delta` = ``delta``, :math:`\Delta = \delta / \sigma_d` standard errors from 0.

    **Power**

    ``test = "z"``, with :math:`\Phi` the standard normal distribution function and
    :math:`z_q = \Phi^{-1}(q)`:

    .. math::

       \mathrm{power} = \begin{cases} \Phi(\Delta - z_{1-\alpha/2}) + \Phi(-\Delta - z_{1-\alpha/2}) & \text{two-sided} \\ \Phi(\Delta - z_{1-\alpha}) & \text{greater} \\ \Phi(-\Delta - z_{1-\alpha}) & \text{less} \end{cases}

    and :math:`\beta = 1 - \mathrm{power}`; the rejection region is
    :math:`|D| \ge c\,\sigma_d`, ``crit`` = :math:`c` and ``dcrit`` =
    :math:`c\,\sigma_d`. ``test = "t"``: the statistic :math:`D / (s_p \sqrt{1/n_1 + 1/n_2})`
    has the noncentral t distribution with :math:`\nu = n_1 + n_2 - 2` degrees of freedom and
    noncentrality :math:`\Delta`; with :math:`F_{\nu,\Delta}` its distribution function
    and :math:`c = t_{\nu, 1-\alpha/2}` (two-sided) or :math:`t_{\nu, 1-\alpha}`,

    .. math::

       \mathrm{power} = 1 - F_{\nu,\Delta}(c) + F_{\nu,\Delta}(-c)

    (two-sided; one tail for the one-sided tests). ``dcrit`` is then
    :math:`c\,\sigma_d` with ``sd`` in place of :math:`s_p`.

    **Sample size**

    With ``power``, :math:`n_2 = \lceil r\, n_1 \rceil`, :math:`r` = ``ratio``, and
    :math:`n_1` is the smallest whole number from 2 whose power reaches ``power`` (the
    power rises with :math:`n_1`): found by doubling and then bisection over whole
    numbers, at most :math:`10^7`.

    **Algorithm and assumptions**

    The noncentral t distribution is ``stats::pt()`` with ``ncp`` (algorithm AS 243 of
    Lenth 1989; the command line has the same algorithm). Independent normal
    observations with one known (``"z"``) or common (``"t"``) standard deviation; power
    is a prospective quantity, and the power at the observed difference ("post hoc
    power") is not a measure of the evidence (Kaye 2020, sec. 2.6.1.2).

    Reproduces Kaye (2020) Table 2.7: power 0.17, 0.058 and 0.011 and :math:`\beta`
    0.83, 0.94 and 0.99 at :math:`\alpha` 0.05, 0.01 and 0.001 for
    :math:`\delta = \sigma_d` (:math:`\sigma = 4 \times 10^{-5}`, 10 known and 5 questioned
    fragments).

    **References**

    Kaye, D. H. (2020). Frequentist methods for statistical inference. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    chapter 2, sections 2.5.1 and 2.6.1, Table 2.7, Figure 2.6. Chapman and Hall/CRC,
    Boca Raton. ISBN 978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-2
    <https://doi.org/10.1201/9780367527709-2>`__

    Lenth, R. V. (1989). Algorithm AS 243: cumulative distribution function of the
    non-central t distribution. *Journal of the Royal Statistical Society, Series C*,
    38(1), 185-189. `https://doi.org/10.2307/2347693
    <https://doi.org/10.2307/2347693>`__

    .. rdoc end

    Examples
    --------
    >>> sd = 4e-5
    >>> r = pwr2s(delta=sd * 0.3 ** 0.5, sd=sd, n1=10, n2=5, alpha=[0.05, 0.01, 0.001])
    >>> [round(p, 3) for p in r['power']]
    [0.17, 0.058, 0.011]
    """
    return jcall("pwr2s", delta=delta, sd=sd, n1=n1, n2=n2, alpha=alpha, power=power, ratio=ratio,
                 alt=alt, test=test)


def pmeta(y: Any, se: Any = None, w: Any = None, mod: Any = None, ord: Any = 1,
          method: Any = "fixed", level: Any = 0.95, lab: Any = None) -> Any:
    r"""Inverse-variance meta-analysis, meta-regression and weighted ANOVA.

    The arguments and the result are those of R's ``pmeta()``; ``mod`` is a
    mapping of columns (text columns are factors, levels in sort order).


    .. rdoc begin

    Parameters
    ----------
    y
        The study estimates: finite numbers, at least two.
    se
        ``NULL``, or the standard errors of ``y``: positive numbers.
    w
        ``NULL``, or relative weights (give ``se`` or ``w``, not both): positive
        numbers.
    mod
        ``NULL``, or a data frame of moderators, one row per study: factors, character
        or numeric columns.
    ord
        With ``mod``: 1 (main effects, the default) or 2 (and two-way interactions).
    method
        ``"fixed"`` (the default) or ``"dl"`` (random effects; needs ``se``).
    level
        The level of the intervals. Default ``0.95``.
    lab
        ``NULL``, or a label per study for the plot.

    Returns
    -------
    A list of class ``pmeta``: ``pool``, a data frame of one row: ``est``, ``se``,
    ``lo``, ``hi``, ``stat``, ``p`` (the pooled mean without moderators); ``het``, a
    data frame: ``q``, ``df``, ``p``, ``i2``, ``tau2`` (``NA`` with ``w``); ``coef``, a
    data frame ``term``, ``est``, ``se``, ``lo``, ``hi``; ``anova``, a data frame
    ``term``, ``df``, ``ss``, ``ms``, ``stat``, ``p`` (``NULL`` without ``mod``), with
    a residual row for ``test = "F"``; ``test``; ``method``; ``y``, ``se``, ``w`` (the
    weights used), ``lab``, ``level``.

    Errors: fewer than two studies; both or neither of ``se`` and ``w``; ``"dl"`` with
    ``w``; ``mod`` not one row per study; a design with no residual degree of freedom
    for ``test = "F"``.

    .. rdoc end

    Notes
    -----
    Weights :math:`1/(s_i^2 + \hat\tau^2)` (``"fixed"``: :math:`\hat\tau^2 =
    0`; ``"dl"``: DerSimonian-Laird) or the relative weights ``w`` (scale
    estimated, F tests); :math:`Q`, :math:`I^2`; sequential (type I) sums of
    squares of the moderator terms. Liu et al. (2020), Table 21.5.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Study estimates :math:`y_1, \dots, y_k`. With ``se``, :math:`y_i \sim N(\mu_i, s_i^2)`
    with known :math:`s_i`; the random-effects model adds
    :math:`\mu_i \sim N(x_i^\top \beta, \tau^2)`. With ``w`` (relative weights, as the
    reciprocal interval lengths of Table 21.4) the variances are :math:`\sigma^2 / w_i`
    with :math:`\sigma^2` unknown and estimated from the residuals: a weighted linear
    model. :math:`X` is the design of ``mod``: an intercept, the columns of ``mod``
    (factors coded by treatment contrasts, first level the reference) and, with
    ``ord = 2``, every two-way interaction, in the order main effects in column order,
    then pairs (1, 2), (1, 3), ..., (2, 3), ....

    **Estimators**

    Weights :math:`w_i = 1/(s_i^2 + \hat\tau^2)` (:math:`\hat\tau^2 = 0` for ``"fixed"``) or
    the given ``w``; :math:`\hat\beta = (X^\top W X)^{-1} X^\top W y`; without ``mod``,
    :math:`\hat\mu = \sum w_i y_i / \sum w_i`. Heterogeneity, with the fixed-effect weights
    :math:`v_i = 1/s_i^2`: :math:`Q = \sum v_i (y_i - \hat y_i)^2` on :math:`k - p` degrees of
    freedom, :math:`I^2 = \max\{0, (Q - (k - p))/Q\}`, and the method-of-moments (DerSimonian
    and Laird 1986; Raudenbush 2009 with moderators)

    .. math::

       \hat\tau^2 = \max\left\{0, \frac{Q - (k - p)}{\mathrm{tr}(V) - \mathrm{tr}\{(X^\top V X)^{-1} X^\top V^2 X\}}\right\},

    :math:`V = \mathrm{diag}(v_i)`, :math:`p` the rank of :math:`X`.

    **Variances, intervals and tests**

    With ``se``: :math:`\mathrm{Var}(\hat\beta) = (X^\top W X)^{-1}`, normal intervals, and
    for each term the sequential (type I) sum of squares :math:`SS_j = R_{j-1} - R_j`,
    :math:`R_j = \sum w_i (y_i - \hat y_i^{(j)})^2` of the model with the first :math:`j`
    terms, referred to :math:`\chi^2_{\mathrm{df}_j}` (``test = "chisq"``). With ``w``:
    :math:`\hat\sigma^2 = R / (k - p)` from the full model,
    :math:`\mathrm{Var}(\hat\beta) = \hat\sigma^2 (X^\top W X)^{-1}`, t intervals on
    :math:`k - p` degrees of freedom, and :math:`F_j = (SS_j/\mathrm{df}_j)/\hat\sigma^2`
    referred to :math:`F_{\mathrm{df}_j, k - p}` (``test = "F"``): the weighted analysis of
    variance of ``stats::anova()`` on ``stats::lm()`` with ``weights``. Sequential sums
    of squares depend on the order of the terms.

    Reproduces Liu et al. (2020) Table 21.5 from Table 21.4 (sums of squares 8.03,
    2.94, 14.74, 0.60, 10.42, 34.81, residual 7.12 against the printed 8.04, 2.94,
    14.72, 0.59, 10.41, 34.80, 7.12, and the same p-values to rounding: the printed
    inputs are rounded).

    **Algorithm and assumptions**

    Weighted least squares by the QR decomposition (``stats::lm.wfit()``), once per
    term for the sequential sums of squares. Independent studies; known within-study
    variances with ``se`` (their estimation error is ignored, as in all
    inverse-variance methods); normal random effects for ``"dl"``. No restricted
    maximum likelihood, no Knapp-Hartung adjustment, no small-sample correction of
    :math:`\tau^2`.

    **References**

    Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing new
    statistical approaches to eyewitness evidence. In Banks, D., Kafadar, K., Kaye, D.
    H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 21, section
    21.8, Tables 21.4 and 21.5. Chapman and Hall/CRC, Boca Raton. ISBN
    978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-21
    <https://doi.org/10.1201/9780367527709-21>`__

    DerSimonian, R. and Laird, N. (1986). Meta-analysis in clinical trials. *Controlled
    Clinical Trials*, 7(3), 177-188. `https://doi.org/10.1016/0197-2456(86)90046-2
    <https://doi.org/10.1016/0197-2456(86)90046-2>`__

    Raudenbush, S. W. (2009). Analyzing effect sizes: random-effects models. In Cooper,
    H., Hedges, L. V. and Valentine, J. C. (eds.), *The Handbook of Research Synthesis
    and Meta-Analysis*, 2nd ed., chapter 16. Russell Sage Foundation, New York.

    .. rdoc end

    Examples
    --------
    >>> r = pmeta(y=[0.2, 0.5, 0.1, 0.4, 0.9], se=[0.1, 0.2, 0.15, 0.1, 0.3])
    >>> r['test']
    'chisq'
    """
    return jcall("pmeta", y=y, se=se, w=w, mod=mod, ord=ord, method=method, level=level, lab=lab)


def bbxbay(truth: Any, call: Any, examiner: Any, level: Any = 0.95, ngrid: Any = 100,
           narm: Any = False) -> Any:
    r"""Bayesian population rates of black-box conclusions with examiner effects.

    The arguments and the result are those of R's ``bbxbay()``.


    .. rdoc begin

    Parameters
    ----------
    truth
        Whether each pair is mated: ``TRUE``/``FALSE`` or 1/0.
    call
        The conclusion of each response: labels.
    examiner
        The examiner of each response: labels (required; the ``NULL`` default is
        refused).
    level
        The confidence level. Default ``0.95``.
    ngrid
        The grid points per parameter: a whole number from 20 to 2000. Default ``100``.
    narm
        ``TRUE`` to drop responses with a missing value. Default ``FALSE``.

    Returns
    -------
    A list: ``tab``, a data frame with one row per truth class and conclusion
    (``truth`` ``"mated"``/``"nonmated"``, ``call`` in byte order, ``x``, ``n``,
    ``nexam`` (examiners with responses in the class), ``raw``, ``est``, ``mean``,
    ``lo``, ``hi``); ``level``; ``ngrid``.

    .. rdoc end

    Notes
    -----
    :math:`y_j \sim \mathrm{Bin}(n_j, \pi_j)`, :math:`\pi_j \sim
    \mathrm{Beta}(\mu\kappa, (1 - \mu)\kappa)`, priors :math:`\mu \sim U(0,
    1)`, :math:`p(\kappa) = (1 + \kappa)^{-2}`; the posterior median, mean
    and HPD interval of :math:`\mu` on a grid in :math:`\mathrm{logit}\,\mu`
    and :math:`\log\kappa`. Neumann et al. (2020), sec. 13.5.3.


    .. rdoc begin

    From the R help page:

    Errors: those of ``bbxerr()``; no ``examiner``; ``ngrid`` out of range.

    **Setting and notation**

    Within one truth class (mated or non-mated) and one conclusion :math:`c`, examiner
    :math:`j = 1, \dots, J` gave :math:`y_j` conclusions :math:`c` among :math:`n_j`
    responses. Model: :math:`y_j \mid \pi_j \sim \mathrm{Bin}(n_j, \pi_j)`,
    :math:`\pi_j \sim \mathrm{Beta}(\mu\kappa, (1 - \mu)\kappa)`, independent; :math:`\mu`
    is the population mean rate (the estimand), :math:`\kappa` the concentration
    (large: examiners alike). Priors: :math:`\mu \sim U(0, 1)` and
    :math:`p(\kappa) = (1 + \kappa)^{-2}` (:math:`\kappa/(1 + \kappa)` uniform), independent.

    **Estimator**

    The marginal likelihood of examiner :math:`j` is beta-binomial, so

    .. math::

       p(\mu, \kappa \mid y) \propto p(\kappa) \prod_{j=1}^J \frac{B(y_j + \mu\kappa, n_j - y_j + (1 - \mu)\kappa)}{B(\mu\kappa, (1 - \mu)\kappa)},

    and ``est`` is the median, ``mean`` the mean and ``lo``, ``hi`` the
    highest-posterior-density interval at ``level`` of the marginal of :math:`\mu`.
    Medians of the categories need not sum to 1 (the note of Table 13.4). ``raw`` is
    the pooled share :math:`\sum y_j / \sum n_j`.

    **Algorithm**

    A product grid of ``ngrid`` midpoints in :math:`\mathrm{logit}\,\mu` over
    :math:`[\mathrm{logit}\,10^{-7}, \mathrm{logit}(1 - 10^{-7})]` and ``ngrid`` in
    :math:`\log \kappa` over :math:`[\log 10^{-3}, \log 10^{6}]`, the priors times the
    Jacobians :math:`\mu(1 - \mu)` and :math:`\kappa/(1 + \kappa)^2`; log-likelihoods by
    ``lbeta()``, summed over the distinct :math:`(y_j, n_j)` pairs with their
    multiplicity, normalised after subtracting the maximum. The median is interpolated
    within its cell (mass uniform in the logit); the HPD interval is the span of the
    highest cells holding ``level``, which assumes a unimodal marginal, with a
    resolution of one cell (:math:`32.2 / \mathrm{ngrid}` on the logit scale). Mass
    outside the grid is ignored. :math:`O(\mathrm{ngrid}^2 \times \text{pairs})` per
    category.

    **Assumptions**

    Exchangeable examiners and, given an examiner's rate, independent responses; items
    that several examiners saw add a dependence the model does not have, so the
    interval is still too narrow when some items are harder than others. The priors are
    weak but not neutral for rates near 0, where few events carry little information.

    **References**

    Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support for
    conclusions in fingerprint examinations. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 13, section 13.5.3,
    Table 13.4. Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-13
    <https://doi.org/10.1201/9780367527709-13>`__

    Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. and Rubin, D.
    B. (2013). *Bayesian Data Analysis*, 3rd ed., section 5.3 (the hierarchical
    beta-binomial model). Chapman and Hall/CRC, Boca Raton.

    .. rdoc end

    Examples
    --------
    >>> cl = ["id", "id", "inc", "id", "inc", "id", "excl", "excl"]
    >>> ex = ["a", "a", "a", "b", "b", "b", "a", "b"]
    >>> r = bbxbay(truth=[True] * 6 + [False] * 2, call=cl, examiner=ex, ngrid=40)
    >>> r['tab']['call']
    ['excl', 'id', 'inc', 'excl', 'id', 'inc']
    """
    return jcall("bbxbay", truth=truth, call=call, examiner=examiner, level=level, ngrid=ngrid,
                 narm=narm)


def snpkin(g: Any, method: Any = "wg") -> Any:
    r"""Kinship of every pair of individuals from SNP genotypes.

    The arguments and the result are those of R's ``snpkin()``; ``g`` is a
    list of rows (one per individual), doses 0, 1, 2 or ``None``.


    .. rdoc begin

    Parameters
    ----------
    g
        The genotypes: a numeric matrix (or data frame) with one row per individual and
        one column per SNP, values 0, 1, 2 or ``NA``; at least two rows.
    method
        ``"wg"`` (Weir-Goudet allele matching) or ``"king"`` (KING-robust). Default
        ``"wg"``.

    Returns
    -------
    A list: ``kin``, the :math:`n \times n` matrix of estimates (row names of ``g`` as
    dimnames); ``pairs``, a data frame with one row per pair :math:`j < j'`: ``id1``,
    ``id2``, ``kin``, ``nsnp`` (SNPs typed in both); ``method``.

    Errors: values other than 0, 1, 2 or ``NA``; fewer than two individuals; with
    ``"wg"``, no SNP where the sample varies.

    .. rdoc end

    Notes
    -----
    ``"wg"``: :math:`\hat\beta_{jj'} = \sum_l (\tilde M_{jj'l} - \tilde
    M_{Bl}) / \sum_l (1 - \tilde M_{Bl})`, :math:`\tilde M_{jj'l} = \{1 +
    (X_{jl} - 1)(X_{j'l} - 1)\}/2` (Weir 2020, sec. 12.2.3). ``"king"``: the
    KING-robust estimator of Manichaikul et al. (2010).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`X_{jl} \in \{0, 1, 2\}` is the dose of one allele of individual
    :math:`j = 1, \dots, n` at SNP :math:`l = 1, \dots, L`; :math:`Z = X - 1`. The kinship
    coefficient :math:`\theta_{jj'}` is the probability that an allele drawn from
    :math:`j` and one from :math:`j'` at a locus are identical by descent (1/4 for
    parent and child or full sibs, 1/8 for half sibs, 1/2 for an individual with itself
    or its identical twin, without inbreeding).

    **Estimators**

    ``method = "wg"``: the matching proportion
    :math:`\tilde M_{jj'l} = \{1 + Z_{jl} Z_{j'l}\}/2` (0, 1/2 or 1), its average over all
    ordered pairs :math:`j \ne j'` typed at SNP :math:`l`, :math:`\tilde M_{Bl}`, and

    .. math::

       \hat\beta_{jj'} = \frac{\sum_l (\tilde M_{jj'l} - \tilde M_{Bl})}{\sum_l (1 - \tilde M_{Bl})},

    sums over the SNPs typed in both, numerator and denominator summed separately (Weir
    2020). :math:`\hat\beta` is the kinship relative to the average pair of the sample:
    negative for pairs less related than that, and it changes with the sample chosen as
    reference. The diagonal is the same formula with :math:`j = j'`.

    ``method = "king"``, over the SNPs typed in both: :math:`N_{Aa,Aa}` SNPs where both
    are heterozygous, :math:`N_{AA,aa}` where they are opposite homozygotes,
    :math:`N^{(j)}_{Aa}` the heterozygous SNPs of :math:`j`; with :math:`j` the one
    with fewer heterozygous SNPs,

    .. math::

       \hat\phi_{jj'} = \frac{N_{Aa,Aa} - 2 N_{AA,aa}}{2 N^{(j)}_{Aa}} + \frac{1}{2} - \frac{N^{(j)}_{Aa} + N^{(j')}_{Aa}}{4 N^{(j)}_{Aa}}

    (Manichaikul et al. 2010, the between-family estimator); ``NaN`` when the smaller
    count is 0. Its diagonal is 1/2.

    **Algorithm and assumptions**

    Matrix products of the indicator matrices of typed, heterozygous and homozygous
    genotypes, :math:`O(n^2 L)`; missing genotypes drop the SNP for the pairs involving
    them only. Unlinked SNPs (linked ones add no bias but correlate the terms);
    ``"wg"`` needs a reference sample of the population the pair is to be compared
    with; ``"king"`` assumes Hardy-Weinberg proportions within each individual's
    ancestry. Neither classifies relationships beyond the second degree reliably (Weir
    2020, sec. 12.2.4); no standard error is given.

    **References**

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 12, section 12.2.3. Chapman and
    Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    Weir, B. S. and Goudet, J. (2017). A unified characterization of population
    structure and relatedness. *Genetics*, 206(4), 2085-2103.
    `https://doi.org/10.1534/genetics.116.198424
    <https://doi.org/10.1534/genetics.116.198424>`__

    Manichaikul, A., Mychaleckyj, J. C., Rich, S. S., Daly, K., Sale, M. and Chen,
    W.-M. (2010). Robust relationship inference in genome-wide association studies.
    *Bioinformatics*, 26(22), 2867-2873. `https://doi.org/10.1093/bioinformatics/btq559
    <https://doi.org/10.1093/bioinformatics/btq559>`__

    .. rdoc end

    Examples
    --------
    >>> snpkin(g=[[1, 1], [1, 1]], method="king")['kin'][0][1]
    0.5
    """
    return jcall("snpkin", g=g, method=method)


def cmcnt(a: Any, b: Any, cell: Any, ang: Any = None, maxs: Any = 10, tccf: Any = 0.5,
          tang: Any = 6, ttr: Any = 5, minv: Any = 0.5) -> Any:
    r"""Congruent matching cells of two cartridge-case surfaces.

    The arguments and the result are those of R's ``cmcnt()``; ``ang`` left
    out is R's ``seq(-30, 30, by = 3)``.


    .. rdoc begin

    Parameters
    ----------
    a
        The reference and compared surfaces: numeric matrices of one grid, with ``NA``
        for missing pixels.
    b
        The reference and compared surfaces: numeric matrices of one grid, with ``NA``
        for missing pixels.
    cell
        The cell side in pixels: a whole number from 3.
    ang
        The rotation angles of ``b`` to try, in degrees. Default ``seq(-30, 30, by = 3)``.
    maxs
        The largest shift in pixels: a whole number from 0. Default ``10``.
    tccf
        The thresholds :math:`T_\rho, T_\theta, T_x`: correlation, degrees, pixels.
        Defaults ``tccf = 0.5``, ``tang = 6``, ``ttr = 5``.
    tang
        The thresholds :math:`T_\rho, T_\theta, T_x`: correlation, degrees, pixels.
        Defaults ``tccf = 0.5``, ``tang = 6``, ``ttr = 5``.
    ttr
        The thresholds :math:`T_\rho, T_\theta, T_x`: correlation, degrees, pixels.
        Defaults ``tccf = 0.5``, ``tang = 6``, ``ttr = 5``.
    minv
        The smallest share of valid pixels of a cell: in (0, 1]. Default ``0.5``.

    Returns
    -------
    A list of class ``cmcnt``: ``cells``, a data frame with one row per cell: ``row``,
    ``col`` (the cell's position in the tiling), ``ccf``, ``ang``, ``dx``, ``dy``,
    ``cmc``; ``n``, the number of CMCs; ``ncell``, the cells with a result; ``reg``,
    the consensus ``ang``, ``dx``, ``dy``; ``cell``; ``a`` (for the plot). Its plot
    method draws ``a`` with the cells outlined, the CMCs filled (the figure type of
    Figure 16.6).

    Errors: ``a`` and ``b`` not numeric matrices of one size; a cell larger than the
    surface; thresholds out of range.

    .. rdoc end

    Notes
    -----
    Each cell of ``a`` is registered on ``b`` by the angle and shift that
    maximise the correlation :math:`\rho_k`; it is congruent when
    :math:`\hat\rho_k \ge T_\rho` and its registration is within
    :math:`T_\theta, T_x` of the median registration (Song 2013;
    VanderPlas et al. 2020, sec. 16.4).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Surfaces :math:`A` and :math:`B`, matrices of heights on one grid (rows :math:`y`,
    columns :math:`x`), pre-processed (form removed, filtered) by the user; ``NA``
    marks pixels outside the breech face. Cells :math:`C_k` of :math:`c \times c` pixels
    tile :math:`A`. For an angle :math:`\theta` and shifts :math:`(\Delta x, \Delta y)`,
    :math:`B_\theta` is :math:`B` rotated by :math:`\theta` about its centre (bilinear
    interpolation, ``NA`` outside) and

    .. math::

       \rho_k(\theta, \Delta x, \Delta y) = \mathrm{cor}\bigl(A[C_k], B_\theta[C_k + (\Delta y, \Delta x)]\bigr),

    the Pearson correlation over the pixels valid in both (the normalised
    cross-correlation of the cell).

    **Estimator**

    For each cell, :math:`(\hat\theta_k, \widehat{\Delta x}_k, \widehat{\Delta y}_k)`
    maximise :math:`\rho_k` over the grid of ``ang`` and the integer shifts with
    :math:`|\Delta x|, |\Delta y| \le` ``maxs``, and :math:`\hat\rho_k` is the maximum. The
    consensus registration is the median of each parameter over the cells with
    :math:`\hat\rho_k \ge T_\rho`, and cell :math:`k` is a CMC when

    .. math::

       \hat\rho_k \ge T_\rho,\ |\hat\theta_k - \tilde\theta| \le T_\theta,\ |\widehat{\Delta x}_k - \widetilde{\Delta x}| \le T_x,\ |\widehat{\Delta y}_k - \widetilde{\Delta y}| \le T_x

    (``tccf``, ``tang``, ``ttr``); the score is the number of CMCs. Song (2013) states
    the congruence by thresholds on these differences; Song et al. (2018) model the
    count among non-matching pairs as binomial to give error rates, which is not done
    here.

    **Algorithm**

    A full grid search: for each angle, :math:`B` is rotated once; each cell is
    correlated at every shift. The cost is
    :math:`O(\text{cells} \times \text{angles} \times (2\,\mathrm{maxs} + 1)^2 \times c^2)`:
    meant for modest images and search ranges (an FFT search is the tool for large
    ones). A cell with less than ``minv`` of its pixels valid in :math:`A`, or a
    position with less than ``minv`` of the cell valid in both, is skipped, as is a
    shift that moves the cell off the grid or a position where either cell is constant;
    a cell with no admissible position has ``NA`` results and is not a CMC. Ties keep
    the first maximum in the order angle, then :math:`\Delta y`, then :math:`\Delta x`.

    **Assumptions**

    The two surfaces share the pixel size and orientation convention; the thresholds
    depend on the instrument and the pre-processing and must be set from validation
    data; a large count supports a common source only as far as the score distributions
    of known pairs show (Figure 16.7).

    **References**

    VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H. (2020). An
    introduction to firearms examination for researchers in statistics. In Banks, D.,
    Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*,
    chapter 16, section 16.4, Figures 16.6-16.8. Chapman and Hall/CRC, Boca Raton. ISBN
    978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-16
    <https://doi.org/10.1201/9780367527709-16>`__

    Song, J. (2013). Proposed NIST ballistics identification system (NBIS) based on 3D
    topography measurements on correlation cells. *AFTE Journal*, 45(2), 184-194.

    Song, J., Vorburger, T. V., Chu, W., Yen, J., Soons, J. A., Ott, D. B. and Zhang,
    N. F. (2018). Estimating error rates for firearm evidence identifications in
    forensic science. *Forensic Science International*, 284, 15-32.
    `https://doi.org/10.1016/j.forsciint.2017.12.013
    <https://doi.org/10.1016/j.forsciint.2017.12.013>`__

    .. rdoc end

    Examples
    --------
    >>> m = [[float((i * 7 + j * 3) % 5) for j in range(6)] for i in range(6)]
    >>> cmcnt(a=m, b=m, cell=3, ang=0, maxs=0)['n']
    4.0
    """
    return jcall("cmcnt", a=a, b=b, cell=cell, ang=ang, maxs=maxs, tccf=tccf, tang=tang, ttr=ttr,
                 minv=minv)
