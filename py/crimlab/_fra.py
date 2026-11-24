# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

    Notes
    -----
    :math:`H_p`: the person of interest is the source; :math:`H_d`: an
    unrelated person is. With match probability :math:`m`, false positive
    probability :math:`f` and false negative probability :math:`f_n`, all
    given,

    .. math:: \mathrm{LR} = \frac{1 - f_n}{m (1 - f_n) + f (1 - m)},

    Thompson, Taroni and Aitken (2003) when :math:`f_n = 0`; the ratio never
    exceeds :math:`(1 - f_n) / (f (1 - m))`. No interval: pass the ends of an
    interval for :math:`f` as further values. Aitken and Taroni (2021),
    Handbook of Forensic Statistics, sec. 1.8.3.

    Examples
    --------
    >>> round(lrfpp(m=1e-9, f=1e-3)['lr'][0], 3)
    999.999
    """
    return jcall("lrfpp", m=m, f=f, fn=fn)


def hapmp(x: Any, n: Any, theta: Any = 0, mthd: Any = "aug", level: Any = 0.95) -> Any:
    r"""Match probability of a Y-STR or mitochondrial haplotype.

    The arguments and the result are those of R's ``hapmp()``.

    Notes
    -----
    Equation 11.4 of Weir (2021): :math:`P(A \mid A) = \theta + (1 - \theta)
    \hat\pi_A`, with :math:`x` copies in a database of :math:`n`;
    :math:`\hat\pi_A = (x + 1)/(n + 1)` (``"aug"``), :math:`x / n`
    (``"count"``) or the one-sided Clopper-Pearson bound
    :math:`B^{-1}(\mathrm{level}; x + 1, n - x)` (``"cp"``, 1 when
    :math:`x = n`). The ratio is the reciprocal. Close relatives in the
    lineage are not covered.

    Examples
    --------
    >>> round(hapmp(x=0, n=200000, mthd="cp")['pi'][0] * 1e5, 3)
    1.498
    """
    return jcall("hapmp", x=x, n=n, theta=theta, mthd=mthd, level=level)


def lrverb(lr: Any, scale: Any = "enfsi") -> Any:
    r"""Verbal equivalents of likelihood ratios (ENFSI, Nordgaard, Jeffreys).

    The arguments and the result are those of R's ``lrverb()``.

    Notes
    -----
    With :math:`a = |\log_{10}\mathrm{LR}|`: ENFSI bands 0 (:math:`a = 0`),
    (0, 1], (1, 2], (2, 3], (3, 4], (4, 6], above 6, signed by direction.
    Nordgaard et al. (2012), Table 1.2 of Aitken and Taroni (2021): +4 for
    :math:`\mathrm{LR} \ge 10^6`, +3 from 6000, +2 from 100, +1 from 6, 0 from
    1/6, -1 above 1/100, -2 above 1/6000 up to 1/100, -3 above
    :math:`10^{-6}`, -4 at or below; 1/100, in two bands of the printed
    table, is -2. Jeffreys (Table 1.1): grade 0 for :math:`\mathrm{LR} \le
    1`, grade :math:`g` for :math:`10^{(g-1)/2} < \mathrm{LR} \le 10^{g/2}`,
    5 above 100. A band cannot be read back as a number.

    Examples
    --------
    >>> lrverb(lr=[0.002, 50])['grade']
    [-3.0, 2.0]
    """
    return jcall("lrverb", lr=lr, scale=scale)


def lrdec(lr: Any, prior: Any, rl: Any = None, alpha: Any = 0.001, astar: Any = 0.01) -> Any:
    r"""Identification, inconclusive or exclusion by expected utility.

    The arguments and the result are those of R's ``lrdec()``.

    Notes
    -----
    Posterior :math:`p = \pi\mathrm{LR}/(\pi\mathrm{LR} + 1 - \pi)`. With the
    utilities of Table 5.3 of Taroni, Bozza and Biedermann (2021),
    :math:`\mathrm{EU}(d_1) = p`, :math:`\mathrm{EU}(d_2) = 1 - \alpha`,
    :math:`\mathrm{EU}(d_3) = (1 - \alpha^*) p + 1 - p`, the largest chosen
    (ties: inconclusive, then exclusion). Transitions at
    :math:`\alpha/\alpha^*` and :math:`1 - \alpha` (or a single one at
    :math:`1/(1 + \alpha^*)` when inconclusive is never best). With a loss
    ratio :math:`r`, identification iff :math:`\frac{\pi}{1-\pi}\mathrm{LR}
    > r`, i.e. :math:`\mathrm{LR} > r(1 - \pi)/\pi` (eq. 5.9-5.13).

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

    Notes
    -----
    Model of eq. 13.2 of Neumann, Hendricks and Ausdemore (2021): trace
    :math:`e_u = \mu_d + u` under :math:`H_0`, :math:`e_u = \mu + d + u` under
    :math:`H_1`; controls :math:`e_{sj} = \mu_d + s_j`; :math:`d \sim N(0,
    C)`, :math:`u \sim N(0, U)`, :math:`s_j \sim N(0, S)`. A flat prior on
    :math:`\mu_d` gives

    .. math:: \mathrm{LR} = \phi_p(e_u; \bar e_s, U + S/m) / \phi_p(e_u; \mu, C + U).

    Background parameters are taken as known (no interval). Log densities by
    Cholesky factors.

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

    Notes
    -----
    ``"gauss"`` (Morrison et al. 2021, eq. 20.19-20.22): :math:`\log\mathrm{LR}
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

    Notes
    -----
    Cllr and its PAV split (as ``cllrmin``); Brier score :math:`\pi_0
    N_s^{-1}\sum(1-P_i)^2 + (1-\pi_0)N_d^{-1}\sum P_j^2` (eq. 7.2 of Ramos et
    al. 2021); rates of misleading evidence with Clopper-Pearson intervals;
    AUC by Mann-Whitney with the DeLong variance :math:`s_V^2/N_s +
    s_W^2/N_d`; the equal error rate of the lower convex hull of the DET
    points (:math:`\max_\pi \min_t \{\pi M_t + (1-\pi)F_t\}`); observed
    :math:`P(\mathrm{LR}\ge k\mid H_d)` beside :math:`1/k`. Intervals assume
    independent comparisons.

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

    Notes
    -----
    FPR and FNR with inconclusives excluded, included as non-errors, or
    counted as errors; two-sided Clopper-Pearson intervals and the one-sided
    bound :math:`B^{-1}(\mathrm{level}; x+1, n-x)`. :math:`\mathrm{LR}^+ =
    (1-\mathrm{FNR})/\mathrm{FPR}` and :math:`\mathrm{LR}^- = \mathrm{FNR}/(1
    -\mathrm{FPR})` (Kaye 2021, eq. 10.1) with the log interval of Simel et
    al. (1991), :math:`\mathrm{se} = \sqrt{1/a - 1/n_1 + 1/b - 1/n_0}`;
    without false positives the lower end is :math:`(1-\mathrm{FNR})/` the
    upper FPR bound. Every category's ratio. With ``examiner`` and
    ``nboot``, percentile limits from resampling examiners (draws of
    ``cunif`` at ``seed``).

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

    Notes
    -----
    Given allele counts, :math:`P(\{n_{uv}\}) = n!\prod n_u!\,2^H /
    ((2n)!\prod n_{uv}!)` (Levene 1949); the p-value sums the tables no more
    probable than the observed (relative tolerance :math:`10^{-7}`), exactly
    for two alleles, by ``nsim`` permutations of the alleles for more (Guo
    and Thompson 1992), each permutation the order of uniforms of ``cunif``
    at a seed drawn from ``seed + j - 1`` for marker :math:`j`; ``se`` is the
    binomial standard error.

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

    Notes
    -----
    :math:`\tilde M_{il} = \sum_u n_{ilu}(n_{ilu}-1)/(n_{il}(n_{il}-1))`,
    :math:`\tilde M_{Bl}` the mean over pairs of distinct populations of
    :math:`\sum_u \tilde p_{ilu}\tilde p_{i'lu}`, :math:`\hat\beta_i =
    \sum_l(\tilde M_{il}-\tilde M_{Bl})/\sum_l(1-\tilde M_{Bl})`,
    :math:`\hat\beta_W` their mean (Weir 2021, sec. 12.2.1; Goudet, Kay and
    Weir 2018). From dosages: :math:`\tilde M_{jj'l} = [1 +
    (X_{jl}-1)(X_{j'l}-1)]/2` and :math:`\hat\beta_{jj'}` likewise (sec.
    12.2.3; Weir and Goudet 2017); diagonal missing. No standard errors.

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

    Notes
    -----
    :math:`L(x) = \prod_l P_x(U_l)` with :math:`P_x(U) = \sum_{T\subseteq U}
    (-1)^{|T|}(P - \sum_T p_a)^{2x}` (Weir et al. 1997), :math:`U_l` the
    alleles the known contributors do not explain; :math:`P(x\mid E) \propto
    \pi(x)L(x)` over :math:`x = x_0..x_{\max}`. No drop-out, drop-in or
    coancestry (Dawid and Mortera 2021, sec. 8.6.1).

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

    Notes
    -----
    :math:`p = P\{\mathrm{LR}(g) \ge \mathrm{LR}_{\mathrm{POI}}\}` for an
    unrelated genotype :math:`g` in Hardy-Weinberg proportions, under the
    ``mixlr`` model (Gill and Haned 2013; Weir 2021, sec. 11.2). Exact
    enumeration when at most ``emax`` combinations, else ``nsim`` draws (of
    ``cunif`` at ``seed``) with a Clopper-Pearson interval. ``mean`` is
    :math:`E[\mathrm{LR}(g)]`, exactly 1 when ``xd == xp + 1``, whence
    :math:`p \le 1/\mathrm{LR}`.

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

    Notes
    -----
    :math:`P(E\mid g) = \Delta(g)\prod_{a\in E, m_a>0}(1-D^{m_a})\prod_{a\notin
    E, m_a>0} D^{m_a}`, :math:`\Delta = 1 - C` when every allele seen is
    carried, else :math:`\prod C p_a` over the alleles seen and not carried
    (LRmix convention); unknowns' genotypes by the sampling formula given
    every reference profile; unseen alleles merged into one; exact
    enumeration (at most 2 million terms a marker). Weir (2021), sec. 11.4.1;
    Gill et al. (2006). :math:`D` and :math:`C` given, not integrated.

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

    Notes
    -----
    Posterior :math:`\mathrm{Dirichlet}(n_{lu} + a)` of each marker's allele
    proportions, the alleles other than the profile's merged (exact);
    ``mp`` at the sample proportions, ``mean`` and ``up`` (the ``q``
    quantile, type 7) of the Balding-Nichols match probability over
    ``nsim`` draws (gamma variates by inversion of ``cunif`` uniforms at
    ``seed``). ``log10lo`` is :math:`-\log_{10}` of ``up``. Weir (2021), sec.
    11.2; Dawid and Mortera (2021), sec. 8.7.1.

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

    Notes
    -----
    For every pair, :math:`\mathrm{KI} = k_0 + k_1 \tfrac12\sum_{x\in G_1}
    q_x(G_2)/P(G_2) + k_2 1\{G_2 = G_1\}/P(G_2)` per marker typed in both,
    multiplied over markers (as ``kinidx``), with :math:`(k_0,k_1,k_2)` of
    self, parent, sibling, half or cousin; ranked by decreasing index.
    ``nfp`` is :math:`\min(N, N/\mathrm{KI})`, Markov's bound on the
    expected unrelated pairs reaching the index. Weir (2021), sec. 12.2.2.3
    and 12.3; Brenner and Weir (2003).

    Examples
    --------
    >>> f = {"locus": ["L"] * 3, "allele": ["u", "v", "w"], "freq": [0.1, 0.2, 0.7]}
    >>> p = {"id": ["R"], "locus": ["L"], "a1": ["u"], "a2": ["v"]}
    >>> q = {"id": ["F"], "locus": ["L"], "a1": ["u"], "a2": ["v"]}
    >>> round(dviscr(rem=p, refs=q, freq=f, rel="sibling")['lr'][0], 3)
    8.375
    """
    return jcall("dviscr", rem=rem, refs=refs, freq=freq, rel=rel)
