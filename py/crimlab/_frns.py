# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Forensic statistics (R/frns.R, R/frns2.R)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from . import _clab
from ._out import Ece, Record, Table, Tip, Vector, rec, vec
from ._util import Vec, align, flat, isseq, named, nrows, rows, table

#: The prior log10 odds eceplt() draws at by default: R's
#: seq(-2.5, 2.5, by = 0.05).
LO = [min(-2.5 + i * 0.05, 2.5) for i in range(101)]


def gtmp(p: Vec, q: Vec | None = None, hom: Any = False, theta: float = 0, rel: Any = None,
         f: float = 0, w: Any = None) -> Record:
    """Genotype match probability.

    The chance that an unrelated person from the same population shares a
    DNA profile, locus by locus and overall. With ``theta = 0`` this is the
    product rule (``p^2`` for a homozygote, ``2pq`` for a heterozygote); a
    positive ``theta`` applies the Balding-Nichols correction for shared
    ancestry. See ``proof("gtmp")``.

    Notes
    -----
    With ``rel`` (as in :func:`kinidx`) the alternative source is a
    relative with IBD probabilities :math:`k_0, k_1, k_2`, and by the
    sampling formula :math:`\\Pr(u \\mid n_u \\text{ of } n) = [n_u\\theta +
    (1-\\theta)p_u]/[1+(n-1)\\theta]` (Weir 2020, eq. 12.3)

    .. math::

        P(uu \\mid uu) = k_0 M_{uu} + k_1 \\frac{2\\theta + (1-\\theta)p}{1+\\theta} + k_2,
        \\quad
        P(uv \\mid uv) = k_0 M_{uv} + k_1 \\frac{2\\theta + (1-\\theta)(p+q)}{2(1+\\theta)} + k_2,

    with :math:`M` the unrelated match probabilities (Weir 2020, sec.
    12.2.2.1). With ``f > 0`` (only with ``theta = 0`` and no ``rel``) the
    genotype probabilities with inbreeding, :math:`P_{uu} = p^2 + fp(1-p)`,
    :math:`P_{uv} = 2pq(1-f)` (Weir 2020, eq. 12.1). With ``w`` the reference
    population is a mixture of subpopulations: ``p`` and ``q`` are matrices
    (a list of rows, one column per subpopulation) and the profile
    probability is :math:`\\sum_s w_s \\prod_l P_l(s)`, one subpopulation
    for all loci (Dawid and Mortera 2020, sec. 8.7.2); ``sub`` gives each
    subpopulation's log10 probability and posterior. The help page of R's
    ``gtmp()`` states every formula and convention.


    .. rdoc begin

    From the R help page:

    With :math:`p` and :math:`q` the allele frequencies and :math:`\\theta` the
    coancestry coefficient, the match probability at a locus is

    .. math::

       \\frac{[2\\theta + (1 - \\theta) p]\\,[3\\theta + (1 - \\theta) p]}{(1 + \\theta)(1 + 2\\theta)}

    for a homozygote and

    .. math::

       \\frac{2\\,[\\theta + (1 - \\theta) p]\\,[\\theta + (1 - \\theta) q]}{(1 + \\theta)(1 + 2\\theta)}

    for a heterozygote (Balding and Nichols 1994; National Research Council 1996,
    equations 4.10). The profile's match probability is the product over loci, which
    assumes the loci independent. Values of :math:`\\theta` from 0.01 to 0.03 are usual
    for large populations, higher for small or isolated ones.

    The match probability is the chance of the profile in an unrelated person; it is
    not the chance that the person who matches is innocent, nor that someone else left
    the trace (see ``lrpost()``).

    The two match probabilities are equations 11.3 of Weir (2020, ch. 11, sec. 11.3.3),
    from the allelic sampling formula given there and as equation 12.3 of Weir (2020,
    ch. 12).

    **A relative as the alternative source**

    With ``rel``, the alternative source is a relative of the person whose profile
    matches, the relationship given by the probabilities :math:`k_0, k_1, k_2` that the
    two share 0, 1 or 2 alleles identical by descent (the names of ``kinidx()``:
    parent, sibling, half, cousin). The four alleles of the two people reduce to the
    sets that are not identical by descent, and the sampling formula
    :math:`\\Pr(u \\mid n_u \\text{ of } n) = [n_u \\theta + (1 - \\theta) p_u] / [1 + (n - 1) \\theta]` (Weir
    2020, eq. 12.3) gives each set's chance, so that

    .. math::

       P(uu \\mid uu) = k_0 M_{uu} + k_1 \\frac{2\\theta + (1 - \\theta) p}{1 + \\theta} + k_2,

    .. math::

       P(uv \\mid uv) = k_0 M_{uv} + k_1 \\frac{2\\theta + (1 - \\theta) (p + q)}{2 (1 + \\theta)} + k_2,

    with :math:`M_{uu}` and :math:`M_{uv}` the unrelated match probabilities above
    (Weir 2020, sec. 12.2.2.1; checked by derivation from the sampling formula). ``mp``
    is then the chance that the relative has the profile, and ``log10lr`` the weight of
    the evidence for the person against the relative as the source. With
    :math:`\\theta = 0` and full siblings a homozygote gives :math:`(1 + p)^2 / 4`, the ratio
    :math:`4 / (1 + p)^2` of Weir (2020, sec. 12.2.2). ``rel = c(1, 0, 0)`` gives the unrelated
    values. The loci are still multiplied, which assumes that the relationship acts
    independently at each locus.

    **Inbreeding**

    With ``f`` above 0 (and :math:`\\theta = 0`, no ``rel``), ``mp`` is the genotype
    probability within a population with inbreeding coefficient :math:`f` (also written
    :math:`F_{IS}`), Weir (2020, eq. 12.1):

    .. math::

       P_{uu} = p^2 + f p (1 - p), \\quad P_{uv} = 2 p q (1 - f).

    It is the chance of the genotype in a person of that population, not a match
    probability conditional on the matching person's genotype; the combination of ``f``
    with :math:`\\theta` or ``rel`` is not provided.

    **A reference population of subpopulations**

    With ``w``, the reference population is a mixture of :math:`S` subpopulations in
    proportions :math:`w_s`, and ``p`` and ``q`` are matrices with a row per locus and
    a column per subpopulation. As in the Bayesian networks of Dawid and Mortera (2020,
    sec. 8.7.2), the alternative source belongs to one subpopulation for all loci, and
    given it the loci are independent, so

    .. math::

       P = \\sum_s w_s \\prod_l P_{l}(s),

    with :math:`P_l(s)` the product-rule probability (or that with ``f``) at locus
    :math:`l` with the frequencies of subpopulation :math:`s`; this is not the product
    rule on averaged frequencies. ``log10mp`` is :math:`\\log_{10} P`, computed as
    :math:`m + \\log_{10} \\sum_s w_s 10^{L_s - m}` with :math:`L_s` the subpopulation's log10
    probability and :math:`m` their largest; ``locus$mp`` is the mixed probability of
    each locus alone, :math:`\\sum_s w_s P_l(s)`, whose product is not :math:`P`; ``sub``
    gives :math:`L_s` and the posterior :math:`w_s 10^{L_s} / \\sum_t w_t 10^{L_t}` of each
    subpopulation given the profile. ``w`` is not combined with :math:`\\theta` or
    ``rel`` here.

    **Setting and notation**

    Loci :math:`l = 1, \\dots, L`; at each the profile's alleles of frequencies :math:`p`
    (and :math:`q` for a heterozygote) in the reference population; :math:`\\theta` the
    coancestry coefficient (:math:`F_{ST}`), :math:`f` the inbreeding coefficient,
    :math:`k_0, k_1, k_2` the identity-by-descent probabilities of ``rel``, :math:`w_s`
    the weights of the subpopulations. ``mp`` is the match probability at a locus,
    ``log10mp`` the base-10 logarithm of their product and ``log10lr`` its negative.

    **Algorithm**

    Closed forms locus by locus; the product as a sum of base-10 logarithms (and, with
    ``w``, the log-sum-exp above), so that a profile of many loci does not underflow.

    **Assumptions**

    Hardy-Weinberg proportions within the (sub)population, independent loci,
    frequencies known without error (their sampling error is not in the result), and an
    alternative source drawn from the population given by the frequencies (or the
    stated relative). The Balding-Nichols formula assumes one :math:`\\theta` for the
    population.

    **References**

    Balding, D. J. and Nichols, R. A. (1994). DNA profile match probability
    calculation: how to allow for population stratification, relatedness, database
    selection and single bands. *Forensic Science International*, 64(2-3), 125-140.
    `https://doi.org/10.1016/0379-0738(94)90222-4
    <https://doi.org/10.1016/0379-0738(94)90222-4>`__

    National Research Council (1996). *The Evaluation of Forensic DNA Evidence*.
    National Academy Press, Washington, DC. Chapter 4. `https://doi.org/10.17226/5141
    <https://doi.org/10.17226/5141>`__

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman and Hall/CRC, Boca
    Raton. ISBN 978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science. In
    Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, ch. 8. Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
    `https://doi.org/10.1201/9780367527709-8
    <https://doi.org/10.1201/9780367527709-8>`__

    .. rdoc end

    Parameters
    ----------
    p : frequency of the first allele at each locus, above 0 and at most 1,
        optionally named by locus.
    q : frequency of the second allele at each locus; not read where
        ``hom`` is true (None there is fine).
    hom : True where the genotype is homozygous: one bool, or one per locus.
    theta : the coancestry coefficient, from 0 up to, not including, 1.
    rel : None (an unrelated alternative source) or the relationship of the
        alternative source, as in :func:`kinidx`.
    f : the inbreeding coefficient, from 0 to 1.
    w : None, or the proportions of the subpopulations (positive, summing
        to 1, optionally a mapping by name); ``p`` and ``q`` then matrices.

    Returns
    -------
    ``locus``, a data frame with ``locus``, ``hom`` and ``mp``;
    ``log10mp``, the base-10 logarithm of the profile match probability;
    and ``log10lr``, the same with the sign changed; with ``w`` also
    ``sub`` (``sub``, ``w``, ``log10mp``, ``post``).

    Examples
    --------
    >>> r = gtmp(p={"D3": 0.1, "vWA": 0.2}, q=[0.3, None], hom=[False, True],
    ...          theta=0.03)
    >>> r["locus"]["locus"], round(r["log10lr"], 4)
    (['D3', 'vWA'], 2.3068)
    """
    if rel is not None or f != 0 or w is not None:
        from ._util import jcall

        return jcall("gtmp", p=p, q=q, hom=hom, theta=theta, rel=rel, f=f, w=w)
    (pv, qv, hv), g = named("gtmp", [("p", p), ("q", q), ("hom", hom)])
    return rec(_clab.gtmp(pv, qv, hv, theta, g))


def cllr(same: Vec, diff: Vec) -> float:
    """Log-likelihood-ratio cost.

    Scores a set of likelihood ratios against the truth: 1 for a system
    that always answers 1, above 0 for any set of ratios, tending to 0 for
    a system that separates the two kinds perfectly. See ``proof("cllr")``
    and :func:`cllrmin`.

    Parameters
    ----------
    same : likelihood ratios from same-source comparisons, positive.
    diff : likelihood ratios from different-source comparisons, positive.

    Returns
    -------
    The cost in bits.


    .. rdoc begin

    Notes
    -----

    With :math:`N_s` same-source ratios :math:`\\mathrm{LR}_i` and :math:`N_d`
    different-source ratios :math:`\\mathrm{LR}_j`,

    .. math::

       C_{\\mathrm{llr}} = \\frac{1}{2} \\Big(\\frac{1}{N_s} \\sum_i \\log_2(1 + 1/\\mathrm{LR}_i) + \\frac{1}{N_d} \\sum_j \\log_2(1 + \\mathrm{LR}_j)\\Big).

    A same-source ratio below 1 or a different-source ratio above 1 adds more than 1
    bit; a value above 1 overall means the ratios do worse than reporting 1.
    ``cllrmin()`` splits the cost into discrimination and calibration.

    Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.1 to 7.3.3) set out
    :math:`C_{llr}` as the empirical cross-entropy at even prior odds, its split by the
    pool-adjacent-violators algorithm into discrimination and calibration, and its
    place in validation.

    **Setting and notation**

    :math:`\\mathrm{LR}_i`, :math:`i = 1, \\dots, N_s`, the ratios of comparisons known to be
    of the same source (``same``) and :math:`\\mathrm{LR}_j`, :math:`j = 1, \\dots, N_d`, of
    different sources (``diff``).

    **Algorithm**

    A closed form: two means of :math:`\\log_2(1 + x)` (computed as ``log1p`` over
    :math:`\\log 2`).

    **Assumptions**

    The comparisons are a fair sample of the casework conditions the system will meet,
    and the truth of each is known; the cost weighs the two kinds equally (prior odds
    1).

    **References**

    Brummer, N. and du Preez, J. (2006). Application-independent evaluation of speaker
    detection. *Computer Speech and Language*, 20(2-3), 230-275.
    `https://doi.org/10.1016/j.csl.2005.08.001
    <https://doi.org/10.1016/j.csl.2005.08.001>`__

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K., Kaye, D. H.
    and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 7. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    .. rdoc end

    Examples
    --------
    >>> round(cllr([50, 200, 8], [0.01, 0.2, 1.5]), 6)
    0.300835
    """
    return _clab.cllr(same, diff)


def lrpost(lr: Vec, prior: Vec) -> list[float]:
    """Posterior probability from a likelihood ratio.

    A large ratio with a small prior can still leave the probability of the
    first hypothesis low; reading the ratio as that probability is the
    prosecutor's fallacy. See ``proof("lrpost")``.

    Parameters
    ----------
    lr : likelihood ratios, positive.
    prior : the prior probability of the first hypothesis, strictly between
        0 and 1: one value, or one per ratio, matched to ``lr`` by name when
        both are named with unique names.

    Returns
    -------
    The posterior probabilities, one per ratio.


    .. rdoc begin

    Notes
    -----

    By Bayes' rule in odds form, posterior odds are prior odds times the ratio, so with
    :math:`\\pi` the prior and :math:`\\mathrm{LR}` the ratio,

    .. math::

       P = \\frac{\\pi\\,\\mathrm{LR}}{\\pi\\,\\mathrm{LR} + 1 - \\pi} = \\frac{1}{1 + (1 - \\pi) / (\\pi\\,\\mathrm{LR})}.

    The prior is not a matter for the DNA: it comes from the other evidence, and a
    court may not let an expert state one.

    The odds form is that of Kaye (2020, ch. 10, sec. 10.3.4). Banks and Tackett (2020,
    ch. 3, sec. 3.2) work the ELISA example, whose 0.1848
    ``lrpost(0.997 / 0.015, 0.0034)`` reproduces; Sjerps (2020, ch. 14, sec. 14.5.3)
    discusses reporting a table of prior against posterior probabilities.

    **Setting and notation**

    :math:`\\mathrm{LR}` the likelihood ratio of the first hypothesis against the
    second, :math:`\\pi` the prior probability of the first, :math:`P` its posterior
    probability.

    **Algorithm**

    The closed form above, element by element (ratios and priors recycled).

    **Assumptions**

    The two hypotheses are exhaustive and exclusive, and the prior and the ratio are
    about the same two; the result is only as good as the prior.

    **References**

    Thompson, W. C. and Schumann, E. L. (1987). Interpretation of statistical evidence
    in criminal trials: the prosecutor's fallacy and the defense attorney's fallacy.
    *Law and Human Behavior*, 11(3), 167-187. `https://doi.org/10.1007/BF01044641
    <https://doi.org/10.1007/BF01044641>`__

    Kaye, D. H. (2020). Forensic statistics in the courtroom. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 10. Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-10
    <https://doi.org/10.1201/9780367527709-10>`__

    Banks, D. and Tackett, M. (2020). Bayesian methods and forensic inference. In the
    same handbook, chapter 3. `https://doi.org/10.1201/9780367527709-3
    <https://doi.org/10.1201/9780367527709-3>`__

    Sjerps, M. J. (2020). Probabilistic considerations when interpreting database
    search and selection effects. In the same handbook, chapter 14.
    `https://doi.org/10.1201/9780367527709-14
    <https://doi.org/10.1201/9780367527709-14>`__

    .. rdoc end

    Examples
    --------
    >>> [round(x, 6) for x in lrpost(1e6, 1 / 5e6)]
    [0.166667]
    """
    (lv, pv), _ = named("lrpost", [("lr", lr), ("prior", prior)], strict=False)
    return _clab.lrpost(lv, pv)


def _names(x: Any) -> Any:
    """Allele names: one text is one name; any other collection a list."""
    if isinstance(x, str):
        return [x]
    x = flat(x)
    if isseq(x) or isinstance(x, (set, frozenset)):
        return list(x)
    return x


def mixlr(p: Mapping[Any, float] | Any, np: str | Sequence[Any], xp: int,
          nd: str | Sequence[Any], xd: int) -> Vector:
    """Mixture likelihood ratio.

    The weight of a DNA mixture at one locus for one account of who
    contributed against another. Each account names the alleles of the
    mixture its known contributors do not explain and the number of
    unknown contributors who must explain them. Peak heights, drop-out and
    coancestry are not modelled. See ``proof("mixlr")``.

    Parameters
    ----------
    p : the population frequencies of the alleles in the mixture, named
        (a mapping, or a sequence of (name, value) tuples), above 0 with a sum of at most 1.
    np, nd : the alleles left unexplained under the first and the second
        account: names of ``p`` (one name, or a list, possibly empty), at
        most 20.
    xp, xd : the number of unknown contributors under each account.

    Returns
    -------
    ``num``, ``den`` and ``lr``.


    .. rdoc begin

    Notes
    -----

    With no alleles to explain and one unknown, the denominator is the chance a random
    person is not excluded from the mixture.

    With :math:`P = \\sum_i p_i` the summed frequency of the alleles in the mixture,
    :math:`U` the alleles left unexplained and :math:`x` the number of unknown
    contributors, the chance that :math:`x` unrelated people carry only alleles of the
    mixture and between them every allele of :math:`U` is, by inclusion and exclusion,

    .. math::

       P_x(U) = \\sum_{T \\subseteq U} (-1)^{|T|} \\Big(P - \\sum_{j \\in T} p_j\\Big)^{2x},

    (0 when :math:`U` has more than :math:`2x` alleles), and
    :math:`\\mathrm{LR} = P_{x_p}(U_p) / P_{x_d}(U_d)` (Weir et al. 1997). Combine loci by
    multiplying their ratios. A mixture read without peak heights can be explained in
    more ways than the two accounts compared; the ratio weighs only those two.

    Weir (2020, ch. 11, sec. 11.2) discusses the probability of a random man not
    excluded, which is ``den`` with no alleles to explain and one unknown.

    **Setting and notation**

    At one locus, :math:`p_i` the frequencies of the alleles of the mixture (``p``),
    :math:`P` their sum; for the prosecution (``np``, ``xp``) and the defence (``nd``,
    ``xd``) accounts, :math:`x` the unknown contributors and :math:`U` the alleles they
    must explain (names of ``p``).

    **Algorithm**

    The inclusion-exclusion sum over the :math:`2^{|U|}` subsets of :math:`U` (a closed
    form).

    **Assumptions**

    Unknown contributors unrelated to everyone and to each other, in Hardy-Weinberg
    proportions, with no drop-out and no drop-in: every allele of every contributor is
    in the mixture and every allele of the mixture comes from a contributor.

    **References**

    Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I., Walsh, K. A. J. and
    Buckleton, J. (1997). Interpreting DNA mixtures. *Journal of Forensic Sciences*,
    42(2), 213-222. `https://doi.org/10.1520/JFS14100J
    <https://doi.org/10.1520/JFS14100J>`__

    Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D., Kafadar, K.,
    Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 11.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-11
    <https://doi.org/10.1201/9780367527709-11>`__

    .. rdoc end

    Examples
    --------
    >>> p = {"a": 0.1, "b": 0.2, "c": 0.05, "d": 0.15}
    >>> {k: round(v, 4) for k, v in mixlr(p, [], 0, ["c", "d"], 1).items()}
    {'num': 1.0, 'den': 0.015, 'lr': 66.6667}
    """
    (pv,), g = named("mixlr", [("p", p)])
    return vec(_clab.mixlr(pv, g, _names(np), xp, _names(nd), xd))


def dbsrch(mp: float, n: float, pop: float | None = None, prior: float | None = None,
           delta: float | None = None) -> Vector:
    """Database search.

    What a match found by trawling a database is worth: ``np``, the match
    probability times the number of profiles searched (the second National
    Research Council report); ``any``, the exact chance of at least one
    chance match, never above ``np``; and ``post``, the matching person's
    probability of being the source among ``pop`` possible sources with
    equal prior (Balding and Donnelly). See ``proof("dbsrch")``.

    Parameters
    ----------
    mp : the profile match probability, above 0 and at most 1.
    n : the number of profiles searched, the match included.
    pop : None, or the number of possible sources, at least ``n``.
    prior, delta : None, or (both, not with ``pop``) the prior probability
        that the matching person is the donor and that the donor is in the
        database, :math:`0 < \\pi \\le \\delta < 1`.

    Returns
    -------
    ``np``, ``any``; with ``pop`` or ``prior`` and ``delta``, ``post``,
    ``lrs`` (:math:`(1-\\pi)/((1-\\delta)m)`, Smith is the donor against
    not), ``lrd`` (:math:`\\pi/(\\delta m)`, the donor is in the database
    against not) and ``fac`` (Dawid's factor, ``lrd / lrs``); and ``pair``,
    the chance of a matching pair within the database,
    :math:`1 - \\prod_{k<n}(1 - km)` (Sjerps 2020, secs. 14.2-14.4). The
    help page of R's ``dbsrch()`` states every formula.


    .. rdoc begin

    Notes
    -----

    With :math:`m` the match probability, :math:`n` the profiles searched and :math:`N`
    the possible sources,

    .. math::

       \\mathrm{np} = \\min(1, n m), \\quad \\mathrm{any} = 1 - (1 - m)^n, \\quad \\mathrm{post} = \\frac{1}{1 + (N - n) m}.

    ``post`` assumes every one of the :math:`N` possible sources was equally likely
    beforehand and that the others are unrelated to the matching person; relatives, or
    other evidence, change it. None of the three is the chance that the matching person
    is innocent of the offence.

    Sjerps (2020, ch. 14, secs. 14.2 and 14.4) derives ``post``, whose odds are
    :math:`1 / ((N - n) m)` under equal priors, and the expected count :math:`n m` and the
    chance :math:`1 - (1 - m)^n` of at least one adventitious match.

    **Prior, two pairs of hypotheses, and Dawid's factor**

    Following Sjerps (2020, sec. 14.2-14.3, after Dawid 2001), the evidence :math:`E`
    is that one person, Smith, of the :math:`n` in the database matches and the others
    do not; :math:`\\pi` = ``prior`` is the prior probability that Smith is the donor
    and :math:`\\delta` = ``delta`` that the donor is in the database
    (:math:`\\pi \\le \\delta`). For :math:`H_1`: Smith is the donor, against :math:`H_2`:
    he is not, and for :math:`H_1'`: the donor is in the database, against
    :math:`H_2'`: he is not,

    .. math::

       \\mathrm{lrs} = \\frac{1 - \\pi}{(1 - \\delta) m}, \\quad \\mathrm{lrd} = \\frac{\\pi}{\\delta m}, \\quad \\mathrm{fac} = \\frac{\\pi / (1 - \\pi)}{\\delta / (1 - \\delta)},

    and both pairs give the posterior odds :math:`\\pi / ((1 - \\delta) m)`, so ``post``
    :math:`= 1 / (1 + (1 - \\delta) m / \\pi)`. ``fac``, at most 1, is the factor moved from the
    prior odds to the likelihood ratio when the second pair replaces the first:
    ``lrd = fac * lrs``. With ``pop`` the priors are uniform, :math:`\\pi = 1/N` and
    :math:`\\delta = n/N`, which gives :math:`\\mathrm{lrs} = (N - 1)/((N - n) m)`,
    :math:`\\mathrm{lrd} = 1/(n m)` and the ``post`` above. With :math:`n = N` (``delta`` of
    1), ``lrs`` is infinite and ``post``

    - The match probability is treated as known and the same for everyone; relatives and its estimation error are not allowed for.

    **Matching pairs within the database**

    ``pair`` is the chance that a database of :math:`n` unrelated profiles, each of
    profile probability :math:`m`, holds at least one pair of matching profiles (the
    birthday problem; Sjerps 2020, sec. 14.4):

    .. math::

       \\mathrm{pair} = 1 - \\prod_{k=1}^{n-1} (1 - k m) \\approx 1 - e^{-n(n-1)m/2}.

    The product is computed exactly, as the sum of :math:`\\log(1 - k m)`, for :math:`n` up
    to :math:`10^7`; above that from the first three terms of its series,
    :math:`-\\sum_j m^j S_j / j` with :math:`S_j = \\sum_{k<n} k^j`, whose omitted terms are
    below double precision wherever ``pair`` is not already 1. ``pair`` is 1 when
    :math:`(n - 1) m \\ge 1`, 0 for :math:`n = 1`, and ``NA`` when :math:`n` is not a whole
    number.

    **Setting and notation**

    :math:`m` the profile's match probability, :math:`n` the database size, :math:`N`
    the possible sources (``pop``), :math:`\\pi` and :math:`\\delta` the priors of the
    section above.

    **Algorithm**

    Closed forms; ``pair`` by the sum of logarithms or the series above.

    **References**

    National Research Council (1996). *The Evaluation of Forensic DNA Evidence*.
    National Academy Press, Washington, DC. Chapter 5. `https://doi.org/10.17226/5141
    <https://doi.org/10.17226/5141>`__

    Balding, D. J. and Donnelly, P. (1996). Evaluating DNA profile evidence when the
    suspect is identified through a database search. *Journal of Forensic Sciences*,
    41(4), 603-607. `https://doi.org/10.1520/JFS13961J
    <https://doi.org/10.1520/JFS13961J>`__

    Dawid, A. P. (2001). Comment on Stockmarr's "Likelihood ratios for evaluating DNA
    evidence when the suspect is found through a database search". *Biometrics*, 57(3),
    976-978. `https://doi.org/10.1111/j.0006-341X.2001.975_3_3.x
    <https://doi.org/10.1111/j.0006-341X.2001.975_3_3.x>`__

    Sjerps, M. J. (2020). Probabilistic considerations when interpreting database
    search and selection effects. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett,
    M. (eds.), *Handbook of Forensic Statistics*, ch. 14. Chapman and Hall/CRC, Boca
    Raton. ISBN 978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-14
    <https://doi.org/10.1201/9780367527709-14>`__

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 6) for k, v in dbsrch(1e-9, 5e6, pop=3e7).items()}
    {'np': 0.005, 'any': 0.004988, 'post': 0.97561, 'lrs': 1199999960.0, 'lrd': 200.0, 'fac': 0.0, 'pair': 1.0}
    """
    from ._util import jcall

    return jcall("dbsrch", mp=mp, n=n, pop=pop, prior=prior, delta=delta)


def cllrmin(same: Vec, diff: Vec) -> Vector:
    """Log-likelihood-ratio cost after recalibration.

    Splits the cost of a set of likelihood ratios into ``min``, their cost
    after recalibration by the pool-adjacent-violators algorithm, and
    ``cal``, the rest (``cllr - min``). See ``proof("cllrmin")`` and
    ``proof("lrcal")``.

    Parameters
    ----------
    same, diff : as for :func:`cllr`.

    Returns
    -------
    ``cllr``, ``min`` and ``cal``, with ``cllr = min + cal``.


    .. rdoc begin

    Notes
    -----

    With :math:`N_s` same-source and :math:`N_d` different-source ratios,

    .. math::

       C_{\\mathrm{llr}} = \\frac{1}{2 \\log 2} \\Big(\\frac{1}{N_s} \\sum_{i} \\log(1 + 1/\\mathrm{LR}_i) + \\frac{1}{N_d} \\sum_{j} \\log(1 + \\mathrm{LR}_j)\\Big),

    the first sum over the same-source and the second over the different-source ratios,
    and ``min`` is the same cost of the ratios of ``lrcal()``. The values are in bits:
    0 is perfect, 1 is a system that always reports 1.

    Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.2 and 7.3.3) set out
    this split into discrimination and calibration and its place in validation.

    **Setting and notation**

    :math:`\\mathrm{LR}_i` (:math:`N_s` same-source) and :math:`\\mathrm{LR}_j`
    (:math:`N_d` different-source) as in ``cllr()``; ``min`` the cost of the calibrated
    ratios of ``lrcal()``.

    **Algorithm**

    The pool-adjacent-violators fit of ``lrcal()`` (one pass over the sorted ratios,
    :math:`O(N \\log N)` for the sort), then the cost of both sets of ratios in closed
    form.

    **Assumptions**

    As for ``cllr()``; in addition the calibration is fitted to the same data, so
    ``min`` is optimistic for new data.

    **References**

    Brummer, N. and du Preez, J. (2006). Application-independent evaluation of speaker
    detection. *Computer Speech and Language*, 20(2-3), 230-275.
    `https://doi.org/10.1016/j.csl.2005.08.001
    <https://doi.org/10.1016/j.csl.2005.08.001>`__

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K., Kaye, D. H.
    and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 7. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    .. rdoc end

    Examples
    --------
    >>> {k: round(v, 6) for k, v in cllrmin([50, 200, 8], [0.01, 0.2, 1.5]).items()}
    {'cllr': 0.300835, 'min': 0.0, 'cal': 0.300835}
    """
    return vec(_clab.cllrmin(same, diff))


def lrcal(same: Vec, diff: Vec) -> Record:
    """Calibrated likelihood ratios.

    Recalibrates a set of likelihood ratios against the truth with the
    pool-adjacent-violators algorithm, keeping their order. The result can
    hold 0 and infinity: the data never contradicted those ratios. See
    ``proof("lrcal")``.

    Parameters
    ----------
    same, diff : as for :func:`cllr`.

    Returns
    -------
    ``same`` and ``diff``, the calibrated ratios in the order given.


    .. rdoc begin

    Notes
    -----

    All the ratios are sorted together (ties kept as one block) and each is given the
    share :math:`\\hat q` of same-source comparisons in its block, the blocks pooled
    until those shares never fall as the ratio grows (Ayer et al. 1955). The calibrated
    ratio is that share turned back into a ratio, with the prior odds of the set
    removed:

    .. math::

       \\mathrm{LR}^{\\mathrm{cal}} = \\frac{\\hat q}{1 - \\hat q} \\frac{N_d}{N_s},

    with :math:`N_s` and :math:`N_d` the numbers of same-source and different-source
    ratios. The calibration is fitted to these data: on the same data it flatters a
    system, so judge it on a separate set.

    Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, sec. 7.3.2) give the
    pool-adjacent-violators algorithm as the means of separating discrimination from
    calibration.

    **Setting and notation**

    :math:`N_s`, :math:`N_d` as in ``cllr()``; :math:`\\hat q` the share of same-source
    comparisons in a pooled block of the sorted ratios.

    **Algorithm**

    Sort all :math:`N_s + N_d` ratios, form a block per distinct value, then merge
    adjacent blocks while a share falls (pool adjacent violators); each ratio takes its
    block's share, mapped as above.

    **Assumptions**

    The truth of every comparison is known and the set represents casework; only the
    order of the ratios is used.

    **References**

    Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E. (1955). An
    empirical distribution function for sampling with incomplete information. *The
    Annals of Mathematical Statistics*, 26(4), 641-647.
    `https://doi.org/10.1214/aoms/1177728423
    <https://doi.org/10.1214/aoms/1177728423>`__

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In Banks, D., Kafadar, K., Kaye, D. H.
    and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 7. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    .. rdoc end

    Examples
    --------
    >>> lrcal([3, 0.7, 20, 5], [0.2, 1, 4, 0.05])
    $same
    [1.0, 1.0, inf, inf]
    <BLANKLINE>
    $diff
    [0.0, 1.0, 1.0, 0.0]
    """
    return Record(_clab.lrcal(same, diff))


def tipplt(same: Vec, diff: Vec) -> Tip:
    """Tippett plot: the data it draws.

    For each value on the axis, the share of same-source and of
    different-source likelihood ratios at or above it. ``proof()`` records
    no theorem for this plot. The package draws nothing: with any plotting
    library, draw ``share`` against ``log10lr`` as a step line (each step
    taken after the point) for ``same`` and for ``diff``, with a vertical
    line at 0; where each curve crosses 0 shows the rate of misleading
    evidence.

    Parameters
    ----------
    same, diff : as for :func:`cllr`.

    Returns
    -------
    ``same`` and ``diff``, each a data frame with ``log10lr`` and ``share``
    (the share of ratios at or above it).


    .. rdoc begin

    Notes
    -----

    The curves are drawn against :math:`\\log_{10}` of the ratio: a point at :math:`t`
    has height :math:`\\frac{1}{N}\\#\\{i : \\log_{10}\\mathrm{LR}_i \\ge t\\}` over the :math:`N`
    ratios of that kind. The height of the different-source curve at 0 is the rate of
    misleading evidence in favour of the same source; one minus the height of the
    same-source curve just above 0 is the rate in favour of different sources.

    Aitken and Taroni (2020, ch. 1, sec. 1.12) describe Tippett plots and the rates of
    misleading evidence read off them; they count the values greater than a point, the
    curves here those at or above it, which differs only at ties.

    **Setting and notation**

    :math:`\\mathrm{LR}_i` of each kind as in ``cllr()``, :math:`t` a point on the
    :math:`\\log_{10}` axis, :math:`N` the ratios of the kind.

    **Algorithm**

    Each kind sorted; the share at or above each of its distinct values (a step
    function), in closed form.

    **Assumptions**

    The curves describe the given comparisons; read as rates of misleading evidence
    they assume the comparisons represent casework.

    **References**

    Meuwly, D., Ramos, D. and Haraksim, R. (2017). A guideline for the validation of
    likelihood ratio methods used for forensic evidence evaluation. *Forensic Science
    International*, 276, 142-153. `https://doi.org/10.1016/j.forsciint.2016.03.048
    <https://doi.org/10.1016/j.forsciint.2016.03.048>`__

    Aitken, C. and Taroni, F. (2020). The history of forensic inference and statistics:
    a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 1. Chapman and Hall/CRC, Boca
    Raton. `https://doi.org/10.1201/9780367527709-1
    <https://doi.org/10.1201/9780367527709-1>`__

    .. rdoc end

    Examples
    --------
    >>> r = tipplt([50, 200, 8, 0.5], [0.01, 0.2, 1.5, 0.001])
    >>> r["same"]["share"]
    [1.0, 0.75, 0.5, 0.25]
    """
    return Tip(rec(_clab.tipplt(same, diff)))


def eceplt(same: Vec, diff: Vec, lo: Vec = LO) -> Table:
    """Empirical cross-entropy plot: the data it draws.

    The information a set of likelihood ratios still leaves missing, across
    prior odds: for the ratios as reported, after calibration, and for a
    system that always reports 1. At even prior odds the first two curves
    pass through the values of :func:`cllrmin`. ``proof()`` records no
    theorem for this plot. The package draws nothing: with any plotting
    library, draw ``ece``, ``min`` and ``ref`` against ``lo`` as three
    lines from 0 up; reported ratios above the ``ref`` line do harm at
    that prior.

    Parameters
    ----------
    same, diff : as for :func:`cllr`.
    lo : the prior log10 odds to compute at; by default -2.5 to 2.5 by 0.05.

    Returns
    -------
    A data frame: ``lo``, ``ece``, ``min`` and ``ref``.


    .. rdoc begin

    Notes
    -----

    With prior log10 odds :math:`o`, prior odds :math:`O = 10^o` and prior probability
    :math:`\\pi = O / (1 + O)`, the empirical cross-entropy is

    .. math::

       \\mathrm{ECE}(o) = \\frac{\\pi}{N_s} \\sum_i \\log_2\\Big(1 + \\frac{1}{\\mathrm{LR}_i O}\\Big) + \\frac{1 - \\pi}{N_d} \\sum_j \\log_2(1 + \\mathrm{LR}_j O),

    the first sum over the same-source and the second over the different-source ratios.
    ``ece`` uses the ratios as given, ``min`` those of ``lrcal()``, and ``ref`` a ratio
    of 1 for every comparison. At :math:`o = 0` ``ece`` and ``min`` equal ``cllr`` and
    ``min`` of ``cllrmin()``.

    The empirical cross-entropy is the formula of Aitken and Taroni (2020, ch. 1, sec.
    1.12) and of Ramos et al. (2020, ch. 7, sec. 7.3.1).

    **Setting and notation**

    :math:`o` the prior log10 odds (``lo``), :math:`O = 10^o`, :math:`\\pi` the prior
    probability, :math:`N_s`, :math:`N_d` as in ``cllr()``.

    **Algorithm**

    The calibrated ratios once (``lrcal()``), then the closed form at each :math:`o`:
    :math:`O(N)` per point.

    **Assumptions**

    As for ``cllr()``: the comparisons represent casework; ``min`` is fitted to the
    same data.

    **References**

    Ramos, D. and Gonzalez-Rodriguez, J. (2013). Reliable support: measuring
    calibration of likelihood ratios. *Forensic Science International*, 230(1-3),
    156-169. `https://doi.org/10.1016/j.forsciint.2013.04.014
    <https://doi.org/10.1016/j.forsciint.2013.04.014>`__

    Aitken, C. and Taroni, F. (2020). The history of forensic inference and statistics:
    a thematic perspective. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, chapter 1. Chapman and Hall/CRC, Boca
    Raton. `https://doi.org/10.1201/9780367527709-1
    <https://doi.org/10.1201/9780367527709-1>`__

    Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020). Validation of
    forensic automatic likelihood ratio methods. In the same handbook, chapter 7.
    `https://doi.org/10.1201/9780367527709-7
    <https://doi.org/10.1201/9780367527709-7>`__

    .. rdoc end

    Examples
    --------
    >>> r = eceplt([50, 200, 8, 0.5], [0.01, 0.2, 1.5, 0.001], lo=[0])
    >>> [round(r[k][0], 6) for k in ("ece", "min", "ref")]
    [0.423926, 0.25, 1.0]
    """
    return Ece(_clab.eceplt(same, diff, lo))


def _freq(f: Any) -> tuple[list[Any] | None, list[Any] | None]:
    """freq as rows of two, and its row names; rows None when it is not a
    table of pairs."""
    r, fl, _ = rows(f)
    if r is None or any(len(e) != 2 for e in r):
        return None, fl
    return r, fl


def _codes(*tabs: list[str]) -> list[list[int]]:
    """The alleles of the tables as codes, one per distinct label."""
    u: dict[str, int] = {}
    return [[u.setdefault(a, len(u) + 1) for a in t] for t in tabs]


def _pairs(v: list[Any]) -> list[list[Any]]:
    return [v[i:i + 2] for i in range(0, len(v), 2)]


def _loci(fn: str, tabs: list[tuple[str, list[str], list[Any] | None]], freq: Any,
          gn: str) -> tuple[list[list[str]], list[Any] | None, list[Any] | None]:
    """The tables (allele labels, two per row) and freq matched by locus
    under R's rule (align()): the tables, freq row by row (None when it is
    no table of pairs) and the loci, named by the first table (freq
    included) that names them."""
    fr, fl = _freq(freq)
    args = [(nm, _pairs(t), loc) for nm, t, loc in tabs] + [("freq", fr, fl)]
    vs, loci = align(fn, args, True)
    out = [[a for e in v for a in e] for v in vs[:-1]]
    f = None if vs[-1] is None else [a for e in vs[-1] for a in e]
    return out, f, loci


def kinidx(g1: Any, g2: Any, freq: Any, rel: Any = "parent", theta: float = 0) -> Record:
    """Kinship index.

    The weight of two DNA profiles for a stated relationship against no
    relationship, locus by locus and overall. Loci are taken as
    independent; there is no allowance for mutation; coancestry enters
    through ``theta``. See ``proof("kinidx")``.

    Notes
    -----
    With ``theta`` above 0 the alleles not identical by descent follow the
    sampling formula :math:`\\Pr(y \\mid n_y \\text{ of } n) = [n_y\\theta +
    (1-\\theta)p_y]/[1+(n-1)\\theta]` (Weir 2020, eq. 12.3): for
    :math:`G_1 = ab`, :math:`G_2 = cd`,
    :math:`P_0 = m\\Pr(c \\mid ab)\\Pr(d \\mid abc)`,
    :math:`P_1 = \\sum_{(x,y)} \\tfrac{n_x(ab)}{2}\\Pr(y \\mid ab)` over the
    orderings of :math:`G_2`, and
    :math:`\\mathrm{KI} = k_0 + k_1 P_1/P_0 + k_2 1(G_2 = G_1)/P_0`
    (:math:`m = 2` for a heterozygous :math:`G_2`). The help page of R's
    ``kinidx()`` states every formula.


    .. rdoc begin

    From the R help page:

    With :math:`k_0, k_1, k_2` the probabilities that the two people share 0, 1 and 2
    alleles identical by descent under the stated relationship, the index at a locus is

    .. math::

       \\mathrm{KI} = k_0 + k_1 \\frac{P(G_2 \\mid G_1, 1)}{P(G_2)} + k_2 \\frac{P(G_2 \\mid G_1, 2)}{P(G_2)},

    with :math:`P(G_2)` the product-rule chance of the second genotype and
    :math:`P(G_2 \\mid G_1, j)` its chance given the first when :math:`j` alleles are
    shared by descent. For :math:`G_1 = ab` with frequencies :math:`p_a, p_b`, the second
    ratio is :math:`1/(2 p_a p_b)` when :math:`G_2 = G_1` is heterozygous, :math:`1/p_a^2`
    when it is the homozygote :math:`aa`, and 0 otherwise; the first adds, for each
    allele of :math:`G_1` that :math:`G_2` carries, :math:`1/(4 p)` (or :math:`1/(2 p)`
    when :math:`G_2` is homozygous), with :math:`p` that allele's frequency. The named
    relationships use :math:`(k_0, k_1, k_2)` = (0, 1, 0) for parent and child, (1/4,
    1/2, 1/4) for full siblings, (1/2, 1/2, 0) for half siblings, grandparent or uncle,
    and (3/4, 1/4, 0) for first cousins. The combined index is the product over loci,
    :math:`\\mathrm{KI} = \\prod_l \\mathrm{KI}_l`, and ``post`` is
    :math:`\\mathrm{KI} / (1 + \\mathrm{KI})`, the probability of the relationship when it
    and no relationship were equally likely beforehand.

    **Coancestry**

    With :math:`\\theta` = ``theta`` above 0, the alleles of the two people that are not
    identical by descent are drawn by the sampling formula

    .. math::

       \\Pr(y \\mid n_y \\text{ of } n) = \\frac{n_y \\theta + (1 - \\theta) p_y}{1 + (n - 1) \\theta}

    (Weir 2020, eq. 12.3), as Weir (2020, sec. 12.2.2.1) does for related people in a
    structured population. For :math:`G_1 = ab` and :math:`G_2 = cd`, with
    :math:`\\Pr(\\cdot \\mid S)` the formula after the alleles :math:`S`,

    .. math::

       \\begin{aligned} P_0 &= m \\Pr(c \\mid ab) \\Pr(d \\mid abc), \\\\ P_1 &= \\sum_{(x, y)} \\frac{n_x(ab)}{2} \\Pr(y \\mid ab), \\\\ \\mathrm{KI} &= k_0 + k_1 \\frac{P_1}{P_0} + k_2 \\frac{1(G_2 = G_1)}{P_0}, \\end{aligned}

    where :math:`m` is 2 for a heterozygous :math:`G_2` and 1 otherwise, the sum runs
    over the orderings :math:`(x, y)` of :math:`G_2` (one for a homozygote: :math:`x`
    the allele shared by descent, :math:`y` the other), and :math:`n_x(ab)` counts
    :math:`x` in :math:`G_1`. With :math:`\\theta = 0` this is the index above. For
    example :math:`G_1 = uv`, :math:`G_2 = uw` gives
    :math:`k_0 + k_1 (1 + 2\\theta) / (4 [\\theta + (1 - \\theta) p_u])`. The frequency of an allele of
    :math:`G_2` that :math:`G_1` lacks cancels, so ``freq`` still holds only those of
    ``g1``.

    The index weighs the DNA for one relationship against one alternative; it is not
    the probability that the people are related, and ``post`` depends on prior odds of
    1 that a court or analyst may not accept. Frequencies must come from a database for
    the relevant population; a locus with a mutation between true relatives can give an
    index of 0.

    The k-coefficients and the ratios of a relationship against unrelated are Tables
    12.1 to 12.3 of Weir (2020, ch. 12); sec. 12.2.2.1 there adds population structure
    (:math:`\\theta`).

    **Setting and notation**

    Two people with genotypes :math:`G_1` (``g1``) and :math:`G_2` (``g2``) at loci
    :math:`l`; :math:`p_a, p_b` the frequencies of the alleles of :math:`G_1`
    (``freq``); :math:`(k_0, k_1, k_2)` of ``rel``; :math:`\\theta` the coancestry
    coefficient. :math:`\\mathrm{KI}_l` the index of locus :math:`l`,
    :math:`\\mathrm{KI}` their product.

    **Algorithm**

    Closed forms locus by locus, the product as a sum of base-10 logarithms; no
    iteration.

    **Assumptions**

    Independent loci, Hardy-Weinberg proportions, no mutation, no relatives other than
    the stated one, frequencies known without error.

    **References**

    Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence: Statistical
    Genetics for Forensic Scientists*. Sinauer Associates, Sunderland, MA. Chapter 7.

    Weir, B. S., Anderson, A. D. and Hepler, A. B. (2006). Genetic relatedness
    analysis: modern data and new challenges. *Nature Reviews Genetics*, 7(10),
    771-780. `https://doi.org/10.1038/nrg1960 <https://doi.org/10.1038/nrg1960>`__

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman and Hall/CRC, Boca
    Raton. ISBN 978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    .. rdoc end

    Parameters
    ----------
    g1, g2 : the two genotypes: tables of allele labels with two columns,
        one row per locus (a sequence of pairs, a 2-D array,
        or a mapping from locus to pair), or two alleles for one locus.
        When both name their loci, ``g2`` is matched to ``g1`` by name.
    freq : the population frequencies of the alleles of ``g1``, same shape.
    rel : ``"parent"``, ``"sibling"``, ``"half"`` (half siblings,
        grandparent or uncle) or ``"cousin"``, or the three probabilities of
        sharing 0, 1 and 2 alleles by descent.
    theta : the coancestry coefficient, from 0 up to, not including, 1.

    Returns
    -------
    ``locus``, a data frame with ``locus`` and ``idx``; ``log10idx``, the
    base-10 logarithm of the combined index; and ``post``, the probability
    of the relationship at even prior odds.

    Examples
    --------
    >>> r = kinidx([12, 14], [12, 14], [0.1, 0.2], rel="sibling")
    >>> [round(x, 4) for x in r["locus"]["idx"]]
    [8.375]
    """
    if theta != 0:
        from ._util import jcall

        return jcall("kinidx", g1=g1, g2=g2, freq=freq, rel=rel, theta=theta)
    a, l1 = table("kinidx", "g1", g1)
    b, l2 = table("kinidx", "g2", g2)
    nrows("kinidx", "g2", b, len(a) // 2)
    (a, b), f, loci = _loci("kinidx", [("g1", a, l1), ("g2", b, l2)], freq, "g1")
    c = _codes(a, b)
    return rec(_clab.kinidx(c[0], c[1], f, flat(rel), loci))


def patidx(child: Any, father: Any, freq: Any, mother: Any = None, theta: float = 0,
           mu: Any = None, mum: Any = 0, steps: Any = 0.9) -> Record:
    """Paternity index.

    The weight of the DNA evidence that an alleged father is the father of
    a child, against an unrelated man, locus by locus and overall. With the
    mother's genotype the index uses the allele the child must have
    received from the father; without it the index is the parent-child
    :func:`kinidx`. One inconsistent locus gives an index of 0 (no
    allowance for mutation). See ``proof("patidx")``.

    Parameters
    ----------
    child, father : genotypes, as for :func:`kinidx`.
    freq : the population frequencies of the child's alleles, same shape.
    mother : None, or the mother's genotype in the same form.
    theta : the coancestry coefficient, from 0 up to, not including, 1: the
        paternal allele of an unrelated man drawn by the sampling formula
        after the four alleles of the mother and the alleged father (Weir
        2020, Table 12.4); without the mother it goes to :func:`kinidx`.

    Returns
    -------
    ``locus``, a data frame with ``locus`` and ``idx`` (NaN where the
    mother's genotype rules her out as mother); ``log10idx``; and ``post``,
    the probability of paternity at even prior odds.


    .. rdoc begin

    Notes
    -----

    With the mother typed, the index at a locus is

    .. math::

       \\mathrm{PI} = \\frac{X}{Y}, \\quad X = \\tfrac{1}{4} \\sum_{g \\in M} \\sum_{h \\in F} 1(\\{g, h\\} = C), \\quad Y = \\tfrac{1}{2} \\sum_{g \\in M} p_{C \\setminus g},

    with :math:`M` and :math:`F` the two alleles of the mother and of the alleged
    father, :math:`C` the child's genotype, and :math:`p_{C \\setminus g}` the frequency
    of the child's other allele when the mother passes :math:`g` (0 when :math:`g` is
    not in :math:`C`). :math:`X` is the chance of the child's genotype given the mother
    and the alleged father, :math:`Y` its chance given the mother and an unrelated man.
    The combined index is the product over loci and ``post`` is
    :math:`\\mathrm{PI} / (1 + \\mathrm{PI})`, as for ``kinidx()``. A probability of
    paternity at prior odds of 1 is a convention, not a finding: other priors give
    other values.

    With :math:`\\theta` = ``theta`` above 0 (Weir 2020, sec. 12.2.2.2, Table 12.4),
    :math:`X` is unchanged and the paternal allele of an unrelated father is drawn
    after the four alleles of the mother and the alleged father, by the sampling
    formula of ``kinidx()``:

    .. math::

       Y = \\tfrac{1}{2} \\sum_{g \\in M} 1(g \\in C) \\frac{n_y \\theta + (1 - \\theta) p_y}{1 + 3\\theta}, \\quad y = C \\setminus g,

    with :math:`n_y` the copies of :math:`y` among those four alleles. Every row of
    Table 12.4 follows; the row with mother :math:`uv`, child :math:`uu` and alleged
    father :math:`uv` prints :math:`\\pi_v` where the derivation, and its value
    :math:`1/(2 p_u)` at :math:`\\theta = 0`, give :math:`\\pi_u`. Without the mother,
    ``theta`` goes to ``kinidx()``.

    **Mutation.** With ``mu`` (and the mother typed), at a locus where the trio is
    inconsistent (:math:`X = 0`) the numerator counts every way with exactly one
    mutation, either the alleged father's allele :math:`h` becoming the child's
    paternal allele :math:`y` or the mother's :math:`g` becoming the child's maternal
    one, while the denominator keeps its no-mutation value (Buckleton, Bright and
    Taylor 2016, ch. 11, "Mutation", pp. 386-390):

    .. math::

       X = \\tfrac14 \\sum_{g \\in M} \\sum_{h \\in F} \\big[1(g = c_1) \\mu^P_{h \\to c_2} + 1(h = c_1) \\mu^M_{g \\to c_2}\\big] + (c_1 \\leftrightarrow c_2),

    each term only when the allele changes (the swap is not repeated for a homozygous
    child). Double mutations and the :math:`(1 - \\mu)` factors are left out, as the book
    does ("a lot to complexity" for "very little to accuracy", p. 387); at consistent
    loci the index is the one without mutation. The transition probabilities follow the
    book's advice when allele-specific rates are unavailable (p. 390): the locus rate
    times the share of mutations of that step size, half of it each way,

    .. math::

       \\mu_{x \\to y} = \\mu \\, s_k / 2, \\quad k = |x - y|,

    with :math:`s_k` = ``steps[k]`` (:math:`k` a whole number of repeats up to
    ``length(steps)``; 0 otherwise, so a microvariant change has no mutation route),
    :math:`\\mu` = ``mu`` for the father and ``mum`` for the mother. For mother
    :math:`A_M A_M`, alleged father :math:`A_1 A_2` and child :math:`A_M A_P` this is the
    book's

    .. math::

       \\mathrm{PI} \\approx \\frac{\\mu^P_{A_1 \\to A_P} + \\mu^P_{A_2 \\to A_P}}{2 p_{A_P}}

    (p. 388), and for mother :math:`ab`, child :math:`ac`, alleged father :math:`aa`
    its :math:`(\\mu^M_{a \\to c} + \\mu^M_{b \\to c} + \\mu^P_{a \\to c}) / p_c` (p. 388, after Dawid et
    al.). The book's description of the uniform, proportional, decreasing and
    stepwise-stationary models of Dawid et al. gives no formulas, so they are not
    offered. Alleles must be repeat numbers when ``mu`` is given; ``mu`` with ``theta``
    above 0 is refused (the book's formulas have no coancestry), and so is ``mu``
    without the mother. The first edition of the book (2005) was not available to
    check; the citation is to the second.

    Dawid and Mortera (2020, ch. 8, sec. 8.5.2) work a disputed paternity case at
    marker D7S820 (likelihood ratio 3.01, which this function reproduces); Weir (2020,
    ch. 12, Table 12.4) gives the paternity index for structured populations, with
    :math:`\\theta`.

    **Setting and notation**

    At each locus :math:`C`, :math:`M`, :math:`F` the genotypes of the child, the
    mother (``mother``) and the alleged father (``father``), :math:`p_y` the frequency
    of allele :math:`y` (``freq``, of the child's alleles), :math:`\\theta`; :math:`X`,
    :math:`Y` and :math:`\\mathrm{PI} = X / Y` as above.

    **Algorithm**

    A closed form at each locus (the sums run over the two alleles of each parent); the
    product as a sum of base-10 logarithms.

    **Assumptions**

    The mother is the child's mother; the alternative father is unrelated to the
    alleged one; Mendelian transmission without mutation; independent loci and
    frequencies known without error.

    **References**

    Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence: Statistical
    Genetics for Forensic Scientists*. Sinauer Associates, Sunderland, MA. Chapter 7.

    Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science. In
    Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, chapter 8. Chapman and Hall/CRC, Boca Raton.
    `https://doi.org/10.1201/9780367527709-8
    <https://doi.org/10.1201/9780367527709-8>`__

    Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
    (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman and Hall/CRC, Boca
    Raton. ISBN 978-1-138-29540-7. `https://doi.org/10.1201/9780367527709-12
    <https://doi.org/10.1201/9780367527709-12>`__

    Buckleton, J. S., Bright, J.-A. and Taylor, D. (eds.) (2016). *Forensic DNA
    Evidence Interpretation*, 2nd ed. CRC Press, Boca Raton. Chapter 11, Parentage
    testing: "Mutation", pp. 386-390. ISBN 978-1-4822-5892-9 (eBook).

    .. rdoc end

    Examples
    --------
    >>> r = patidx([12, 14], [14, 15], [0.1, 0.2], mother=[12, 12])
    >>> [round(x, 4) for x in r["locus"]["idx"]]
    [2.5]
    """
    if theta != 0 or mu is not None or mum != 0 or steps != 0.9:
        from ._util import jcall

        return jcall("patidx", child=child, father=father, freq=freq, mother=mother, theta=theta,
                     mu=mu, mum=mum, steps=steps)
    if mother is None:
        # kinidx(child, father, freq, "parent"): its messages name g1, g2
        a, l1 = table("patidx", "g1", child)
        b, l2 = table("patidx", "g2", father)
        nrows("patidx", "g2", b, len(a) // 2)
        (a, b), f, loci = _loci("patidx", [("g1", a, l1), ("g2", b, l2)], freq, "g1")
        c = _codes(a, b)
        return rec(_clab.patidx(c[0], c[1], None, f, loci))
    a, l1 = table("patidx", "child", child)
    b, l2 = table("patidx", "father", father)
    nrows("patidx", "father", b, len(a) // 2)
    m, l3 = table("patidx", "mother", mother)
    nrows("patidx", "mother", m, len(a) // 2)
    (a, b, m), f, loci = _loci("patidx", [("child", a, l1), ("father", b, l2),
                                          ("mother", m, l3)], freq, "child")
    c = _codes(a, b, m)
    return rec(_clab.patidx(c[0], c[1], c[2], f, loci))
