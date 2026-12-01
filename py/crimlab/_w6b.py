# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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


    .. rdoc begin

    Parameters
    ----------
    x
        The sequence in time order: numbers, or labels of two kinds (text, a factor,
        TRUE and FALSE).
    thr
        ``NULL``, or for numbers the value that splits them into below and above
        (``"ab"`` only); ``NULL`` (the default) takes the median, or the two values
        themselves when ``x`` has only two.
    type
        ``"ab"`` (runs above and below, the default) or ``"ud"`` (runs up and down;
        numbers only).
    alt
        ``"two"`` (the default), ``"less"`` (too few runs) or ``"greater"`` (too many).
    narm
        ``TRUE`` to drop missing values; ``FALSE`` (the default) refuses them.

    Returns
    -------
    An object of class ``runtst``, a list: ``stat`` the runs :math:`r`; ``n1``, ``n2``
    (``NA`` for ``"ud"``) and ``n`` (:math:`m` for ``"ud"``); ``lab``, the two kinds
    (``"below"``, ``"above"`` for numbers split at ``thr``, ``"down"``, ``"up"`` for
    ``"ud"``); ``thr``; ``mean`` and ``sd``, the null moments of :math:`R`; ``z`` and
    ``pz``, the corrected normal deviate and its p-value; ``p``, the exact p-value;
    ``dist``, a data frame of the exact null distribution (``r``, ``prob``); ``type``
    and ``alt``.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Notation**

    A sequence of :math:`n` values in the order given. For ``"ab"`` each value is of
    type 1 or type 2: the first or the second of the two sorted values (levels, for a
    factor) of a two-valued ``x``, or for numbers with more than two values,
    :math:`x_i < thr` (type 1) and :math:`x_i > thr` (type 2); values equal to ``thr`` are
    dropped, and :math:`n_1`, :math:`n_2` and :math:`n = n_1 + n_2` count what is left. A
    run is a maximal block of consecutive values of one type; :math:`R` is the number
    of runs. For ``"ud"``, :math:`D_i = x_{i + 1} - x_i`; zero differences are dropped,
    :math:`m` is the number of non-zero differences plus one, and :math:`R` the number
    of runs of equal signs among them. :math:`H_0`: every arrangement of the values is
    equally likely (for ``"ab"``: every arrangement of the :math:`n_1` and :math:`n_2`
    symbols; for ``"ud"``: every ordering of :math:`m` distinct values).

    **Exact null distribution**

    Runs above and below (Gibbons and Chakraborti 2011, eq. 3.2.3; Wald and Wolfowitz
    1940, eqs. 7 and 8, p. 150), for :math:`k \ge 1`:

    .. math::

       P(R = 2k) = \frac{2 \binom{n_1 - 1}{k - 1} \binom{n_2 - 1}{k - 1}}{\binom{n}{n_1}}, \qquad P(R = 2k + 1) = \frac{\binom{n_1 - 1}{k} \binom{n_2 - 1}{k - 1} + \binom{n_1 - 1}{k - 1} \binom{n_2 - 1}{k}}{\binom{n}{n_1}},

    with :math:`\binom{a}{b} = 0` for :math:`b < 0` or :math:`b > a`; each term is formed as
    the exponential of a sum of logarithms of binomial coefficients,
    :math:`\log \binom{a}{b} = \log\Gamma(a + 1) - \log\Gamma(b + 1) - \log\Gamma(a - b + 1)`, so that
    no factorial overflows. Runs up and down: with :math:`P_m(r)` the probability of
    :math:`r` runs among the :math:`m - 1` signs of a random ordering of :math:`m`
    distinct values, :math:`P_2(1) = 1` and

    .. math::

       P_m(r) = \frac{r P_{m-1}(r) + 2 P_{m-1}(r - 1) + (m - r) P_{m-1}(r - 2)}{m}, \quad r = 1, \dots, m - 1,

    terms outside :math:`1, \dots, m - 2` being 0 (the recursion of the counts of
    permutations by their runs up and down, André 1884, divided by :math:`m!`); it
    takes :math:`O(m^2)` operations.

    **Tests**

    ``alt = "less"`` (too few runs: clustering, trend) has the exact :math:`p = P(R \le r)`,
    ``"greater"`` (too many runs: alternation) :math:`p = P(R \ge r)`, and ``"two"`` (the
    default) :math:`p = \min\{1, 2 \min(P(R \le r), P(R \ge r))\}`, :math:`r` the observed runs.
    The normal approximation uses the exact moments,

    .. math::

       E R = 1 + \frac{2 n_1 n_2}{n}, \qquad \mathrm{Var}\, R = \frac{2 n_1 n_2 (2 n_1 n_2 - n)}{n^2 (n - 1)}

    for ``"ab"`` (Gibbons and Chakraborti 2011, eq. 3.2.6, 3.2.8; Wald and Wolfowitz
    1940, eqs. 12 and 13, p. 151) and :math:`E R = (2m - 1)/3`,
    :math:`\mathrm{Var}\, R = (16 m - 29) / 90` for ``"ud"`` (Levene and Wolfowitz 1944; exact
    for :math:`m \ge 4`, and 2/9 is used at :math:`m = 3`), with the continuity correction
    of eq. 3.2.11: :math:`z_l = (r + 0.5 - E R) / \mathrm{sd}` and :math:`p_z = \Phi(z_l)` for
    ``"less"``, :math:`z_g = (r - 0.5 - E R) / \mathrm{sd}` and :math:`p_z = 1 - \Phi(z_g)` for
    ``"greater"``, and :math:`p_z = \min\{1, 2 \min(\Phi(z_l), 1 - \Phi(z_g))\}` for ``"two"``
    (``z`` is then :math:`z_l` when :math:`r < E R` and :math:`z_g` otherwise). The exact
    ``p`` is the one to report; ``pz`` is for comparison with software that gives only
    the approximation (``tseries::runs.test()`` gives ``"ab"`` at the mean of a
    two-valued factor without the continuity correction, so its p differs).

    **Assumptions and edge cases**

    The test needs only the order of the values. It has power against many departures
    (trend, clustering, cycles) and is the best against none of them; for a monotone
    trend a rank test of trend has more power. Values equal to ``thr`` and zero
    differences carry no type and are dropped (the convention of the book), which
    conditions on their positions. Missing values are refused unless ``narm = TRUE``,
    which drops them and joins the values on each side. Type 1 and type 2 can be
    swapped without changing :math:`R` or its distribution.

    Reproduces Gibbons and Chakraborti (2011) Example 3.2.1 (R = 6, n1 = 4, n2 = 6:
    exact P(R >= 6) = 0.5952, P(R = 6) = 0.2857, mean 5.8, sd 1.424, normal 0.5835) and
    Example 3.4.1, p. 94 (13 annual counts, R = 2 runs up and down; the book's
    left-tail critical value at the 0.01 level is R = 4, exact level P(R <= 4) =
    0.0026, so R = 2 rejects).

    Errors: ``x`` not numbers, text, a factor or TRUE and FALSE; missing values without
    ``narm``; ``thr`` not one finite number, or given for ``"ud"`` or for labels;
    labels of other than two kinds; one kind only after dropping the values equal to
    ``thr``; fewer than three values with non-zero differences for ``"ud"``.

    **References**

    Gibbons, J. D. and Chakraborti, S. (2011). *Nonparametric Statistical Inference*,
    5th ed. Chapman and Hall/CRC, Boca Raton. Chapter 3, sections 3.2 and 3.4, pp.
    76-95.

    Wald, A. and Wolfowitz, J. (1940). On a test whether two samples are from the same
    population. *The Annals of Mathematical Statistics*, 11(2), 147-162.
    `https://doi.org/10.1214/aoms/1177731909
    <https://doi.org/10.1214/aoms/1177731909>`__

    Levene, H. and Wolfowitz, J. (1944). The covariance matrix of runs up and down.
    *The Annals of Mathematical Statistics*, 15(1), 58-69.
    `https://doi.org/10.1214/aoms/1177731314
    <https://doi.org/10.1214/aoms/1177731314>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    p
        ``NULL``, or the P-values: a vector of one value per factor, or a list of one
        vector per factor, its values the bounds at the biases named by its names (in
        the order given).
    y
        ``NULL``, or a numeric matrix (or data frame) of blocks (rows) by groups
        (columns), from the most exposed group to the control.
    trunc
        The truncation point :math:`\tau`: a number above 0 up to 1; 1 (the default) is
        Fisher's method.
    alpha
        The level of the closed test. Default ``0.05``.
    alt
        For ``y``: ``"less"`` (each later group lower, the default) or ``"greater"``.
    narm
        ``TRUE`` to drop blocks of ``y`` with a missing value. Default ``FALSE``.

    Returns
    -------
    An object of class ``evfac``, a list: ``fac``, a data frame of the partial-rank
    factors (``fac``, ``stat``, ``mean``, ``var``, ``z``, ``p``; ``NULL`` when ``p`` is
    given); ``grid``, a data frame with one row per combination of the biases (the
    first factor varying fastest): ``g1``, ..., the bias labels, ``p1``, ..., the
    factors' P-values, ``comb``, the combined P-value, ``rej`` (``comb <= alpha``) and
    ``corr``, the corroborating factors (their numbers, comma separated; ``""`` for
    none); ``tab``, for two factors, the matrix of ``comb`` (rows the first factor's
    biases, columns the second's), else ``NULL``; ``trunc`` and ``alpha``.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Notation**

    :math:`K \ge 2` factors with P-values (or bounds) :math:`p_1, \dots, p_K`; for a
    sensitivity analysis, factor :math:`k` has a bound :math:`p_k(\Gamma_k)` at each
    bias :math:`\Gamma_k` listed (the names of the vector of ``p`` for that factor).
    The null hypothesis :math:`H_0` is the same for every factor; under :math:`H_0` the
    factors' P-values are independent (exactly for partial ranks in a randomised block
    design, Rosenbaum 2020, sec. 20.2.4; the bounds of a sensitivity analysis combine
    as if independent, Prop. 20.2).

    **Combination**

    With :math:`\tau` = ``trunc``, :math:`W = \prod_{k: p_k \le \tau} p_k` (:math:`W = 1` when
    none is), the truncated product P-value is the exact :math:`P(W \le w)` for :math:`K`
    independent uniforms (Zaykin et al. 2002, eq. 1):

    .. math::

       P(W \le w) = \sum_{k = 1}^{K} \binom{K}{k} (1 - \tau)^{K - k} \begin{cases} w \sum_{s = 0}^{k - 1} \frac{(k \log\tau - \log w)^s}{s!} & w \le \tau^k \\ \tau^k & w > \tau^k \end{cases}

    and 1 when no :math:`p_k \le \tau`. At :math:`\tau = 1` only :math:`k = K` remains:
    Fisher's :math:`w \sum_{s < K} (-\log w)^s / s!`, the tail of :math:`-2 \log W` on
    :math:`\chi^2_{2K}`. Each term is formed as :math:`\exp(\log w + s \log q - \log s!)`, so a
    tiny :math:`w` does not underflow; a :math:`p_k = 0` gives 0. Truncation
    (:math:`\tau` 0.1 or 0.2) gives more power in sensitivity analyses, where a bound
    near 1 would dilute Fisher's product (Hsu et al. 2013). Closed testing (Karmakar et
    al. 2019): at a combination of biases, :math:`H_0` is rejected at level
    :math:`\alpha` when the combined P-value is at most :math:`\alpha`, and the
    rejection is corroborated by each factor whose own P-value is at most
    :math:`\alpha`. For :math:`K = 2` this controls the family-wise error of the three
    statements; for :math:`K > 2` the corroboration given here is that of the marginal
    tests and does not run the full closed procedure over subsets.

    **Partial-rank factors from ``y``**

    ``y`` has one row per block :math:`b = 1, \dots, B` and one column per group, ordered
    from the most exposed (column 1) to the control (column :math:`J`). Factor
    :math:`j = J, J - 1, \dots, 2` compares group :math:`j` with groups :math:`1, \dots, j`: in
    each block, :math:`a_{b1}, \dots, a_{bj}` are the ranks of
    :math:`y_{b1}, \dots, y_{bj}` (mid-ranks on ties) and the statistic is
    :math:`T_j = \sum_b a_{bj}`, the stratified Wilcoxon rank sum of group :math:`j` among
    the first :math:`j`. Under random assignment within blocks,

    .. math::

       E T_j = \sum_b \bar a_b, \qquad \mathrm{Var}\, T_j = \sum_b \frac{1}{j} \sum_{i = 1}^{j} (a_{bi} - \bar a_b)^2,

    :math:`\bar a_b = (j + 1)/2` without ties, and
    :math:`p_j = \Phi((T_j - E T_j)/\sqrt{\mathrm{Var}\, T_j})` for ``alt = "less"`` (the later
    group lower; :math:`1 - \Phi` for ``"greater"``), the normal approximation Rosenbaum
    uses. The :math:`J - 1` statistics are independent under :math:`H_0` in a randomised
    block design (Renyi's partial ranks). These are randomisation tests
    (:math:`\Gamma = 1`); the sensitivity bounds at :math:`\Gamma > 1` of each factor come
    from a sensitivity analysis of that test (see ``rswp()`` for paired data) and are
    given back through ``p``. Exact null distributions are not computed.

    **Assumptions**

    The combination is valid when the factors are independent (or, for bounds, satisfy
    Proposition 20.2) under the same :math:`H_0`; factors chosen after seeing several
    tests, or tests sharing a bias, are not evidence factors and the combined P-value
    then means nothing. A small combined P-value says that biases of the sizes given in
    every factor together do not explain the association; it does not measure the
    effect.

    Reproduces Rosenbaum (2020) section 20.2.4 (Fisher's method on 1.134e-8 and 0.00174
    gives 5.07e-10; the tannery moments 60, 20 and 45, 7.5), section 20.2.6 (0.0505 and
    0.0601: 0.0206 by Fisher, 0.012 truncated at 0.1) and Table 20.4 (the truncated
    products at 0.1 of the U-statistic and crosscut bounds).

    Errors: neither or both of ``p`` and ``y``; ``p`` not one P-value per factor or a
    list of two or more vectors of numbers from 0 to 1; ``y`` not a numeric matrix of
    three or more columns and one or more rows, or with missing values without
    ``narm``; ``trunc`` not above 0 up to 1; ``alpha`` not between 0 and 1; ``alt`` not
    one of the two.

    **References**

    Rosenbaum, P. R. (2020). *Design of Observational Studies*, 2nd ed. Springer, Cham.
    Chapter 20, pp. 415-445. `https://doi.org/10.1007/978-3-030-46405-9
    <https://doi.org/10.1007/978-3-030-46405-9>`__

    Rosenbaum, P. R. (2010). Evidence factors in observational studies. *Biometrika*,
    97(2), 333-345. `https://doi.org/10.1093/biomet/asq019
    <https://doi.org/10.1093/biomet/asq019>`__

    Zaykin, D. V., Zhivotovsky, L. A., Westfall, P. H. and Weir, B. S. (2002).
    Truncated product method for combining P-values. *Genetic Epidemiology*, 22(2),
    170-185. `https://doi.org/10.1002/gepi.0042 <https://doi.org/10.1002/gepi.0042>`__

    Hsu, J. Y., Small, D. S. and Rosenbaum, P. R. (2013). Effect modification and
    design sensitivity in observational studies. *Journal of the American Statistical
    Association*, 108(501), 135-148. `https://doi.org/10.1080/01621459.2012.742018
    <https://doi.org/10.1080/01621459.2012.742018>`__

    Karmakar, B., French, B. and Small, D. S. (2019). Integrating the evidence from
    evidence factors in observational studies. *Biometrika*, 106(2), 353-367.
    `https://doi.org/10.1093/biomet/asz003 <https://doi.org/10.1093/biomet/asz003>`__

    Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R. (eds.) (2023).
    *Handbook of Matching and Weighting Adjustments for Causal Inference*. Chapman and
    Hall/CRC. Chapter 26, Evidence factors, pp. 583 ff. ISBN 978-0-367-60952-8.

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    y
        The survey variable: finite numbers, one per respondent.
    x
        The auxiliary variable, one per respondent.
    tx
        The population total of ``x``: needed with one phase, refused with ``x1``
        (default ``NULL``).
    w
        ``NULL`` (the default: weight 1 each) or the sampling weights: positive
        numbers.
    strata
        ``NULL`` (the default: one stratum) or the stratum of each respondent: labels.
    psu
        ``NULL`` (each respondent its own) or the first-stage unit of each respondent:
        labels.
    fpc
        ``NULL`` (the default: first-stage units drawn with replacement, :math:`f_h = 0`)
        or the number of first-stage units in the population of each respondent's
        stratum (constant within strata).
    type
        ``"ratio"`` (the default) or ``"reg"``.
    N
        ``NULL`` (the default: the mean is ``NA`` and :math:`\hat N` takes the place of
        :math:`N` in the regression estimator), or the population size: for the mean,
        for the regression estimator's intercept term, and needed with ``x1``.
    x1
        ``NULL`` (the default: one phase), or the ``x`` values of the whole first-phase
        sample (two-phase ratio estimation).
    level
        The confidence level of the intervals. Default ``0.95``.
    lonely
        What a stratum with one first-stage unit does to the variance: ``"fail"``
        (refused), ``"certainty"`` or ``"adjust"`` (default ``"fail"``).
    narm
        ``TRUE`` to drop respondents with a missing value (default ``FALSE``).

    Returns
    -------
    An object of class ``svyrat``, a list: ``est``, a data frame with rows ``"ratio"``
    or ``"slope"``, ``"total"`` and ``"mean"`` (the mean ``NA`` without ``N``) and
    columns ``par``, ``est``, ``se``, ``lo``, ``hi``; ``coef``, the line drawn (``b0``,
    ``b1``: 0 and the ratio, or the regression coefficients); ``xbar``, ``ybar``
    (weighted sample means), ``xu`` (the population or first-phase mean of ``x``,
    ``NA`` without ``N``), ``df``, ``n``, ``type``, ``phase`` (1 or 2), ``level``, and
    ``data`` (``x``, ``y``).

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Notation**

    Respondents :math:`i = 1, \dots, n` with weights :math:`w_i` (1 without ``w``), values
    :math:`y_i` and :math:`x_i`; :math:`\hat t_y = \sum_i w_i y_i`,
    :math:`\hat t_x = \sum_i w_i x_i`, :math:`\hat N = \sum_i w_i`; :math:`t_x` (``tx``) the
    known population total of :math:`x` and :math:`N` (``N``) the population size when
    given. Estimands: the population total :math:`t_y = \sum_{U} y`, the mean
    :math:`t_y / N`, and the ratio :math:`B = t_y / t_x` or the population least-squares
    slope.

    **Ratio estimator**

    .. math::

       \hat B = \frac{\hat t_y}{\hat t_x}, \qquad \hat t_{yr} = \hat B t_x, \qquad \hat{\bar y}_r = \hat t_{yr} / N,

    with residuals :math:`e_i = y_i - \hat B x_i`. The variance is the design variance
    (below) of the total of the influence values :math:`u_i = w_i e_i t_x / \hat t_x` for
    :math:`\hat t_{yr}` and :math:`u_i = w_i e_i / \hat t_x` for :math:`\hat B`. In a simple
    random sample this is Lohr's (2010) eq. 4.11,
    :math:`\widehat V(\hat t_{yr}) = (1 - n/N) (t_x / \bar x)^2 s_e^2 / n`, the factor
    :math:`t_x / \hat t_x` included (eq. 4.9).

    **Regression estimator**

    With :math:`\bar x_w = \hat t_x / \hat N`, :math:`\bar y_w = \hat t_y / \hat N`,

    .. math::

       \hat B_1 = \frac{\sum_i w_i (x_i - \bar x_w)(y_i - \bar y_w)}{\sum_i w_i (x_i - \bar x_w)^2}, \quad \hat B_0 = \bar y_w - \hat B_1 \bar x_w, \quad \hat t_{y,reg} = \hat t_y + \hat B_0 (N - \hat N) + \hat B_1 (t_x - \hat t_x),

    :math:`N` replaced by :math:`\hat N` when not given (then the middle term is 0). The
    residuals are :math:`e_i = y_i - \hat B_0 - \hat B_1 x_i` and the influence values
    :math:`u_i = w_i e_i` for the total and
    :math:`u_i = w_i (x_i - \bar x_w) e_i / \sum_j w_j (x_j - \bar x_w)^2` for the slope. In a simple
    random sample this is Lohr's eq. 4.15 and 4.19 times :math:`N`:
    :math:`\hat{\bar y}_{reg} = \bar y + \hat B_1 (\bar x_U - \bar x)`, with
    :math:`(1 - n/N) s_e^2 / n`, :math:`s_e^2 = \sum e_i^2 / (n - 1)` (the g-weights of the
    calibration form are not applied: this is the residual form of eq. 4.19, which
    ``survey::svyglm()`` with ``predict()`` does not give exactly).

    **Design variance**

    As in ``svymx()``: :math:`U_{hj}` the sum of the :math:`u_i` of first-stage unit
    :math:`j` of stratum :math:`h`, :math:`n_h` the first-stage units sampled there and
    :math:`f_h = n_h / N_h` (:math:`N_h` from ``fpc``; 0 without it),

    .. math::

       \widehat V = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_j (U_{hj} - \bar U_h)^2,

    a stratum of one first-stage unit handled by ``lonely`` as in ``svymx()``;
    :math:`d` = first-stage units less strata degrees of freedom. Without ``psu`` every
    respondent is its own first-stage unit.

    **Two-phase ratio estimator**

    With ``x1``, the :math:`x` values of a first-phase simple random sample of
    :math:`n^{(1)}` units from :math:`N`, and ``y``, ``x`` those of a simple random
    subsample of :math:`n^{(2)}` of them (Lohr 2010, section 12.3.1, eq. 12.9 and
    12.11):

    .. math::

       \hat t^{(2)}_{yr} = \hat t^{(1)}_x \frac{\bar y^{(2)}}{\bar x^{(2)}}, \quad \widehat V = N^2 \left(1 - \frac{n^{(1)}}{N}\right) \frac{s_y^2}{n^{(1)}} + N^2 \left(1 - \frac{n^{(2)}}{n^{(1)}}\right) \frac{s_e^2}{n^{(2)}},

    :math:`\hat t^{(1)}_x = N \bar x^{(1)}`, :math:`s_y^2` and :math:`s_e^2` on
    :math:`n^{(2)} - 1` from the subsample, :math:`e_i = y_i - \hat B x_i`;
    :math:`d = n^{(2)} - 1`. Only simple random sampling at both phases is done, and only
    the ratio form: the standard error of :math:`\hat B` itself is not given (``NA``).

    Intervals are :math:`\hat\theta \pm t_{1 - \alpha/2, d} \sqrt{\widehat V}`. Lohr (2010)
    uses 1.96; with many degrees of freedom the two agree.

    **Assumptions**

    Both estimators are consistent but biased in small samples (the bias of the ratio
    estimator is of order :math:`1/n`, Lohr eq. 4.6); the linearisation variance needs
    a sample large enough that :math:`\hat t_x` is close to :math:`t_x` (Lohr suggests
    :math:`CV(\bar x) \le 0.1`). Neither needs a model to be true for consistency, but
    they gain precision only when :math:`y` is nearly proportional to :math:`x` (ratio)
    or linear in it (regression). Separate ratio estimators by stratum are not computed
    (the combined one is).

    Reproduces Lohr (2010) Example 4.9 (photo and field counts of dead trees, N = 100,
    mean photo count 11.3: regression estimate 11.99 with SE 0.408, total 1199 with SE
    40.8).

    Errors: ``y`` or ``x`` not finite numbers of one length, at least two; missing
    values without ``narm``; ``w`` not positive; ``tx`` missing (one phase) or not one
    finite number; ``N`` not one number at least the sample; ``x`` summing to 0 (ratio)
    or constant (regression); ``x1`` with ``w``, ``strata``, ``psu``, ``fpc``, ``tx``
    or ``type = "reg"``, without ``N``, or shorter than ``y``; the design errors of
    ``svymx()``.

    **References**

    Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed. Brooks/Cole, Boston.
    Chapter 4 (sections 4.1, 4.3, pp. 118-142) and chapter 12 (section 12.3, pp.
    477-481).

    Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley, New York. Chapters 6
    and 7, section 12.6. ISBN 978-0-471-16240-7.

    Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC, Boca Raton.
    Chapter 10 (model-assisted estimation) and 11 (two-phase sampling).

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    size
        The measure of size of each unit of the frame: numbers from 0 (all equal for
        equal probabilities).
    n
        The sample size: one whole number from 1.
    method
        ``"sys"`` (the default), ``"pivot"``, ``"lpm"`` or ``"cube"``.
    x
        ``NULL``, or for ``"lpm"`` the coordinates and for ``"cube"`` the balancing
        variables: a numeric matrix (or data frame, or vector) with one row per unit.
    seed
        ``NULL`` (drawn from R's generator, so ``set.seed()`` fixes it) or a whole
        number from 0 to 2147483647.

    Returns
    -------
    An object of class ``ppssmp``, a list: ``pik``, a data frame with a row per unit of
    the frame (``row``, ``size``, ``pik``); ``draw``, a data frame with a row per drawn
    unit in frame order (``row``, ``pik``, ``w`` = 1 / ``pik``); ``bal``, for ``"lpm"``
    and ``"cube"``, a data frame (``var``, ``tot`` the population total, ``ht`` its
    Horvitz-Thompson estimate from the sample, ``rel`` = ``ht / tot - 1``) whose first row
    is the sample size (``pik`` itself), else ``NULL``; ``x``, as given (a matrix, or
    ``NULL``); ``n``, ``method`` and ``seed``.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Inclusion probabilities**

    With sizes :math:`a_k \ge 0`, :math:`\pi_k = n a_k / \sum_j a_j`; a unit with
    :math:`\pi_k \ge 1` is taken with certainty (:math:`\pi_k = 1`) and the rest recomputed
    as :math:`\pi_k = (n - n_c) a_k / \sum_{j \notin C} a_j`, until no :math:`\pi_k` exceeds 1
    (as ``sampling::inclusionprobabilities()``); :math:`\sum_k \pi_k = n`. Units of size 0
    are never drawn.

    **Designs**

    Uniforms :math:`u_1, u_2, \dots` come from the package's generator (``cunif()``, from
    ``seed``), :math:`2N + 1` of them, used in order.

    - *``"sys"``*: :math:`C_k = \sum_{j \le k} \pi_j`; unit :math:`k` is drawn when an integer :math:`i` has :math:`C_{k-1} \le u_1 + i < C_k`, i.e. :math:`\lceil C_k - u_1 \rceil - \lceil C_{k-1} - u_1 \rceil = 1` (Madow 1949). Its joint inclusion probabilities depend on the frame order; many are 0, so no unbiased variance estimator exists.
    - *``"pivot"``*: the ordered pivotal method (Deville and Tillé 1998; Chauvet 2012): units with :math:`0 < \pi < 1` in frame order; the current unit :math:`a` meets the next :math:`b` in a duel, with :math:`s = \pi_a + \pi_b` and the next uniform :math:`u`: if :math:`s < 1`, :math:`(\pi_a, \pi_b) \to (s, 0)` when :math:`u < \pi_a / s`, else :math:`(0, s)`; if :math:`s \ge 1`, :math:`(1, s - 1)` when :math:`u < (1 - \pi_b)/(2 - s)`, else :math:`(s - 1, 1)`. The unit left fractional meets the next. Each duel keeps :math:`E[\pi]` and the sum, so the inclusion probabilities are kept and the size is :math:`n`.
    - *``"lpm"``*: the local pivotal method 2 (Grafström, Lundström and Schelin 2012): while two or more units are undecided, :math:`a` is the undecided unit at position :math:`\lfloor u m \rfloor + 1` among the :math:`m` undecided in frame order, :math:`b` its nearest undecided neighbour in squared Euclidean distance on the rows of ``x`` (the first in frame order on a tie), and they duel as above with the next uniform. Neighbours compete for inclusion, so the sample is spread over ``x``. ``x`` is used as given: put coordinates on one scale first. :math:`O(N^2)` distance evaluations in all.
    - *``"cube"``*: the cube method (Deville and Tillé 2004), flight and landing by suppression of variables. With :math:`z_k = (\pi_k, x_k) / \pi_k^{(0)}` (:math:`p` constraints, the first the sample size), each step takes the first :math:`q + 1` undecided units :math:`S` in frame order (:math:`q = p`, or the number undecided less one when that is smaller, the last columns of ``x`` dropped first), a vector :math:`v \ne 0` with :math:`\sum_{k \in S} v_k z_{kl} = 0` for the :math:`q` constraints kept (the null space by Gaussian elimination with partial pivoting; the first free column set to 1), :math:`\lambda_1 = \max\{\lambda: 0 \le \pi + \lambda v \le 1\}` and :math:`\lambda_2` the same for :math:`-v`, and moves :math:`\pi \to \pi + \lambda_1 v` with probability :math:`\lambda_2 / (\lambda_1 + \lambda_2)` (when :math:`u <` that), else :math:`\pi - \lambda_2 v`: a martingale, so :math:`E[I_k] = \pi_k`; every step makes at least one unit 0 or 1. The Horvitz-Thompson estimates of the totals of ``x`` equal the true totals exactly while all constraints are kept and nearly after landing (``bal``).

    Values within :math:`10^{-9}` of 0 or 1 are set to 0 or 1 after each move; a unit
    still fractional at the end (from rounding) is drawn when the next uniform is below
    its value.

    **Assumptions**

    Each design is a probability sample with the :math:`\pi_k` above, so the
    Horvitz-Thompson estimator :math:`\sum_{k \in s} y_k / \pi_k` is unbiased for the total
    of any variable. Variance estimation for these designs needs joint inclusion
    probabilities, which are not given here; ``svymx()`` with the weights and no
    ``psu`` treats the sample as drawn with replacement (conservative for these
    designs; Brus 2022, sections 8.2 and 9.1, discusses local-mean estimators for
    spread samples, which are not computed).

    Errors: ``size`` not finite numbers from 0 with at least ``n`` positive; ``n`` not
    a whole number from 1; ``method`` not one of the four; ``x`` missing for ``"lpm"``
    or ``"cube"``, given for ``"sys"`` or ``"pivot"``, or not a finite numeric matrix
    with one row per unit; ``seed`` not a whole number from 0 to 2147483647.

    **References**

    Brus, D. J. (2022). *Spatial Sampling with R*. Chapman and Hall/CRC, Boca Raton.
    Chapter 8, Sampling with probabilities proportional to size; chapter 9, Balanced
    and well-spread sampling.

    Madow, W. G. (1949). On the theory of systematic sampling, II. *The Annals of
    Mathematical Statistics*, 20(3), 333-354. `https://doi.org/10.1214/aoms/1177729988
    <https://doi.org/10.1214/aoms/1177729988>`__

    Deville, J.-C. and Tillé, Y. (1998). Unequal probability sampling without
    replacement through a splitting method. *Biometrika*, 85(1), 89-101.
    `https://doi.org/10.1093/biomet/85.1.89 <https://doi.org/10.1093/biomet/85.1.89>`__

    Deville, J.-C. and Tillé, Y. (2004). Efficient balanced sampling: the cube method.
    *Biometrika*, 91(4), 893-912. `https://doi.org/10.1093/biomet/91.4.893
    <https://doi.org/10.1093/biomet/91.4.893>`__

    Grafström, A., Lundström, N. L. P. and Schelin, L. (2012). Spatially balanced
    sampling through the pivotal method. *Biometrics*, 68(2), 514-520.
    `https://doi.org/10.1111/j.1541-0420.2011.01699.x
    <https://doi.org/10.1111/j.1541-0420.2011.01699.x>`__

    Chauvet, G. (2012). On a characterization of ordered pivotal sampling. *Bernoulli*,
    18(4), 1320-1340. `https://doi.org/10.3150/11-BEJ380
    <https://doi.org/10.3150/11-BEJ380>`__

    Lohr, S. L. (2010). *Sampling: Design and Analysis*, 2nd ed. Brooks/Cole, Boston.
    Chapter 6.

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    y
        The outcome: numbers (0 and 1 for ``"binom"``).
    d
        The treatment: 0 and 1 (or ``FALSE`` and ``TRUE``), for ``gform()``.
    x
        The covariates: a numeric matrix, data frame or vector, one row per unit, for
        ``gform()``.
    est
        ``"gform"`` (the default) or ``"gest"``.
    fam
        The outcome model of ``"gform"``: ``"gauss"`` (linear, the default) or
        ``"binom"`` (logistic).
    int
        ``TRUE`` for products of the treatment with every column of ``x`` (in the
        outcome model, or as effect modifiers of ``"gest"``). Default ``FALSE``.
    reps
        The bootstrap samples: a whole number from 0. Default ``199``.
    seed
        The seed of the bootstrap: ``NULL`` to draw it from R's generator, or a whole
        number from 0.
    level
        The confidence level of the normal interval. Default ``0.95``.

    Returns
    -------
    An object of class ``gform``, a list: ``res``, a data frame (``par``, ``est``,
    ``se``, ``lo``, ``hi``) with rows ``mu1``, ``mu0``, ``diff`` (and ``ratio`` for
    ``"binom"``) for ``"gform"``, or ``psi``, ``psi:<column>`` (with ``int``) and
    ``ate`` for ``"gest"``; ``coef``, the coefficients of the outcome model
    (``"gform"``) or of the treatment model (``"gest"``), named by column; ``fail``,
    the bootstrap samples refused; ``est``, ``fam``, ``int``, ``reps``, ``seed`` and
    ``level``.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Notation**

    Units :math:`i = 1, \dots, n`, treatment :math:`A_i \in \{0, 1\}` (``d``), outcome
    :math:`Y_i`, covariates :math:`L_i` (the rows of ``x``, :math:`p` columns),
    counterfactual outcomes :math:`Y^a`. Estimands: :math:`\mu_a = E[Y^a]`, the average
    causal effect :math:`\mu_1 - \mu_0` and, for a 0/1 outcome, the causal risk ratio
    :math:`\mu_1 / \mu_0`.

    **Parametric g-formula**

    The outcome model :math:`E[Y \mid A, L] = g^{-1}(\beta^\top h(A, L))` with
    :math:`h(A, L) = (1, A, L)` and, with ``int = TRUE``, the products :math:`A L_j` as well;
    :math:`g` the identity (``fam = "gauss"``, least squares) or the logit (``"binom"``,
    maximum likelihood). The g-formula for a point treatment (Hernan and Robins 2020,
    section 13.3, Technical Point 2.3),

    .. math::

       \hat\mu_a = \frac{1}{n} \sum_{i = 1}^{n} g^{-1}(\hat\beta^\top h(a, L_i)),

    standardises the fitted mean to the distribution of :math:`L` in the sample. With
    every product term the model is saturated in :math:`A` within the covariate
    patterns of a discrete :math:`L` and :math:`\hat\mu_a` is the nonparametric
    standardised mean.

    **G-estimation**

    The structural nested mean model :math:`E[Y^a - Y^{a = 0} \mid A = a, L] = a\, \psi^\top q(L)`,
    :math:`q(L) = 1` or, with ``int = TRUE``, :math:`q(L) = (1, L)`. With the propensity
    :math:`\hat\pi_i = \widehat{P}(A = 1 \mid L_i)` from the logistic regression of :math:`A`
    on :math:`(1, L)`, the g-estimate solves
    :math:`\sum_i (Y_i - A_i \psi^\top q_i)(A_i - \hat\pi_i) q_i = 0`, in closed form (Technical
    Point 14.2)

    .. math::

       \hat\psi = \Big(\sum_i A_i (A_i - \hat\pi_i) q_i q_i^\top \Big)^{-1} \sum_i Y_i (A_i - \hat\pi_i) q_i,

    and the average effect is :math:`\frac{1}{n}\sum_i \hat\psi^\top q_i` (section 14.6).
    The outcome is modelled only through the effect, so ``fam`` is not used: a 0/1
    outcome gives an additive (risk difference) model.

    **Fitting, variance and intervals**

    Least squares by the Cholesky factor of :math:`H^\top H`; logistic regression by
    Newton-Raphson (iteratively reweighted least squares) from :math:`\beta = 0`, stopped
    when the change in deviance is below :math:`10^{-10} (|D| + 0.1)`, at most 50 steps. A
    Cholesky pivot below :math:`10^{-10}` times the largest diagonal of the
    cross-product refuses the data, naming the column that is collinear with those
    before it; a logistic fit that does not converge or ends with a linear predictor
    beyond :math:`\pm 30` is refused as perfect separation. The standard error is the
    standard deviation over ``reps`` bootstrap samples of the units (indices
    :math:`\lfloor u n \rfloor + 1` from the uniforms of ``cunif()``, :math:`n` per sample
    in order), every model refitted; samples where a fit is refused are left out and
    counted (``fail``). Intervals are normal:
    :math:`\hat\theta \pm z_{1 - \alpha/2}\, \mathrm{se}`. With ``reps = 0`` no standard error
    is computed. The fits and the bootstrap are compiled in the C++ core: R and the
    command line run the same code.

    **Assumptions**

    Both methods identify the causal effect under conditional exchangeability (no
    unmeasured confounding given :math:`L`), positivity (:math:`0 < P(A = 1 \mid L) < 1`) and
    consistency. The g-formula also needs a correct outcome model, g-estimation a
    correct treatment model and a correct structural model (no effect modification
    beyond :math:`q(L)`); when the models are wrong the estimates are biased in
    different ways, so a large gap between the two is a warning. Time-varying
    treatments (the general g-formula by Monte Carlo simulation) are not done.

    Reproduces Hernan and Robins (2020) Table 2.2 and section 2.3: the standardised
    risks :math:`\Pr[Y^{a=1} = 1] = \Pr[Y^{a=0} = 1] = 0.5` and a null effect, by both methods.

    Errors: ``y`` or ``d`` not numbers of one length, ``d`` other than 0 and 1 or with
    one arm empty; ``y`` other than 0 and 1 for ``"binom"``; ``x`` not a finite numeric
    matrix with one row per unit; missing values; collinear columns or perfect
    separation; ``reps`` not a whole number from 0; ``level`` not between 0 and 1;
    ``seed`` not a whole number from 0 to 2147483647.

    **References**

    Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*. Chapman and
    Hall/CRC, Boca Raton. Chapter 2 (Table 2.2, section 2.3), chapter 13 (section 13.3)
    and chapter 14 (sections 14.4-14.6, Technical Point 14.2).

    Robins, J. M. (1986). A new approach to causal inference in mortality studies with
    a sustained exposure period: application to control of the healthy worker survivor
    effect. *Mathematical Modelling*, 7(9-12), 1393-1512.
    `https://doi.org/10.1016/0270-0255(86)90088-6
    <https://doi.org/10.1016/0270-0255(86)90088-6>`__

    Robins, J. M., Mark, S. D. and Newey, W. K. (1992). Estimating exposure effects by
    modelling the expectation of exposure conditional on confounders. *Biometrics*,
    48(2), 479-495. `https://doi.org/10.2307/2532304
    <https://doi.org/10.2307/2532304>`__

    .. rdoc end

    Examples
    --------
    >>> l = [0] * 8 + [1] * 12
    >>> a = [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0] + [1] * 9
    >>> y = [0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0]
    >>> r = gform(y, a, l, fam="binom", int=True, reps=0, seed=1)
    >>> [round(v, 6) + 0.0 for v in r["res"]["est"]]  # -0.0 printed as 0.0
    [0.5, 0.5, 0.0, 1.0]
    """
    return jcall("gform", y=y, d=d, x=x, est=est, fam=fam, int=int, reps=reps, seed=seed, level=level)


def ebwt(d: Any, x: Any, mom: int = 1, q: Any = None, y: Any = None, tol: float = 1e-8, maxit: int = 200) -> Any:
    r"""Entropy balancing weights for the controls.

    The arguments and the result are those of R's ``ebwt()``: 0/1
    treatment ``d``, covariates ``x``, ``mom`` 1 to 3 moments balanced,
    base weights ``q``, outcome ``y`` for the effect on the treated.


    .. rdoc begin

    Parameters
    ----------
    d
        The treatment: 0 and 1 (or ``FALSE`` and ``TRUE``).
    x
        The covariates: a numeric matrix, data frame or vector, one row per unit.
    mom
        The moments balanced: 1 (means, the default), 2 (and the squares) or 3 (and the
        cubes).
    q
        ``NULL`` (uniform), or base weights: positive numbers, one per unit (those of
        the treated are not used).
    y
        ``NULL``, or the outcome, one per unit, for the effect on the treated. With
        ``NULL``, the default, ``att`` is ``NA``.
    tol
        The largest imbalance allowed, in standard deviations. Default ``1e-8``.
    maxit
        The most Newton steps, for ``ebwt()``. Default ``200``.

    Returns
    -------
    An object of class ``ebwt``, a list: ``w`` (one per unit); ``lam``, the multipliers
    named by balance function; ``bal``, a data frame (``var``, ``m1`` the treated mean,
    ``m0`` the control mean, ``m0w`` the weighted control mean); ``att`` (``NA``
    without ``y``); ``iter``, the steps taken; ``maxg``, the final largest imbalance
    (standardised).

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Notation and problem**

    Treated units :math:`T` (:math:`n_1` of them, ``d = 1``) and controls :math:`C`
    (``d = 0``); :math:`c(x_i) \in R^K` the balance functions: the columns of ``x``, with
    their squares for ``mom = 2`` and also their cubes for ``mom = 3``;
    :math:`m = n_1^{-1} \sum_{i \in T} c(x_i)` the treated moments; :math:`q_i > 0` the base
    weights of the controls, normalised to sum to 1. The weights solve

    .. math::

       \min_{w} \sum_{i \in C} w_i \log\frac{w_i}{q_i} \quad \text{subject to} \quad \sum_{i \in C} w_i c(x_i) = m, \quad \sum_{i \in C} w_i = 1, \quad w_i \ge 0,

    whose solution is
    :math:`w_i = q_i \exp(\lambda^\top (c(x_i) - m)) / \sum_{j \in C} q_j \exp(\lambda^\top (c(x_j) - m))`
    with :math:`\lambda` minimising the convex dual
    :math:`L(\lambda) = \log \sum_{i \in C} q_i \exp(\lambda^\top (c(x_i) - m))` (Hainmueller
    2012, eq. 3-5).

    **Algorithm**

    Each balance function is centred at :math:`m_k` and divided by its standard
    deviation :math:`s_k` over all units (a constant column is refused). Newton's
    method from :math:`\lambda = 0`: the gradient :math:`g = \sum_C w_i G_i` is the imbalance
    of the standardised moments, the Hessian :math:`H = \sum_C w_i G_i G_i^\top - g g^\top`,
    the step :math:`\Delta = -H^{-1} g` (Cholesky; a singular :math:`H` names the balance
    function collinear with those before it), halved until
    :math:`L(\lambda + t\Delta) \le L(\lambda) + 10^{-4} t g^\top \Delta` (at most 60 halvings),
    the log-sum-exp formed about its largest term. It stops when :math:`\max_k |g_k| <`
    ``tol`` (the imbalance in standard deviations); after ``maxit`` steps without that,
    the treated moments lie outside (or on the edge of) what weights on the controls
    can reach, and the data are refused. Each step costs :math:`O(n_0 K^2)`. ``lam`` is
    reported on the scale of the original balance functions, :math:`\lambda_k / s_k`. The
    iteration is compiled in the C++ core: R and the command line run the same code.

    **Effect on the treated**

    With ``y``, :math:`\widehat{ATT} = n_1^{-1} \sum_T y_i - \sum_C w_i y_i`. It is consistent
    for the ATT under unconfoundedness and overlap when the control outcome is linear
    in the balance functions or the propensity is logistic in them (Zhao and Percival
    2017, double robustness). No standard error is given here: use ``cbatt()`` for a
    bootstrap one, or the weights in a weighted regression.

    **Output weights**

    ``w`` has one value per unit: 1 for each treated unit and :math:`n_1 w_i` for each
    control, so that the control weights sum to :math:`n_1` (the convention of the
    'ebal' package). Missing values are refused.

    Errors: ``d`` not 0 and 1 with both arms; ``x`` not a finite numeric matrix with
    one row per unit; a constant or collinear balance function; ``mom`` not 1, 2 or 3;
    ``q`` not positive, one per unit; ``y`` not finite numbers one per unit; ``tol``
    not positive; ``maxit`` not a whole number from 1; the treated moments out of
    reach.

    **References**

    Hainmueller, J. (2012). Entropy balancing for causal effects: a multivariate
    reweighting method to produce balanced samples in observational studies. *Political
    Analysis*, 20(1), 25-46. `https://doi.org/10.1093/pan/mpr025
    <https://doi.org/10.1093/pan/mpr025>`__

    Zhao, Q. and Percival, D. (2017). Entropy balancing is doubly robust. *Journal of
    Causal Inference*, 5(1), 20160010. `https://doi.org/10.1515/jci-2016-0010
    <https://doi.org/10.1515/jci-2016-0010>`__

    Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R. (eds.) (2023).
    *Handbook of Matching and Weighting Adjustments for Causal Inference*. Chapman and
    Hall/CRC. Chapter 16, Balancing weights for causal inference, pp. 293 ff. ISBN
    978-0-367-60952-8.

    .. rdoc end

    Examples
    --------
    >>> e = ebwt([1, 1, 1, 1, 0, 0, 0, 0, 0, 0], [1, 1, 1, 0, 1, 0, 0, 0, 0, 1])
    >>> round(e["w"][4], 6)
    1.5
    """
    return jcall("ebwt", d=d, x=x, mom=mom, q=q, y=y, tol=tol, maxit=maxit)
