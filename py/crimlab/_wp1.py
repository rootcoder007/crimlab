# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Forensic statistics of the Handbook of Forensic Statistics (R/frstat.R,
R/detcrv.R, R/cjpost.R, R/pwr2s.R, R/pmeta.R, R/bbxbay.R, R/snpkin.R,
R/cmcnt.R), through the command-line bridge."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def frstat(x: Any, same: Any, diff: Any, mthd: Any = "emp", dir: Any = "high") -> Any:
    r"""FRStat: the ratio of the two error rates at an observed score.

    The arguments and the result are those of R's ``frstat()``.

    Notes
    -----
    :math:`\mathrm{FRStat}(x) = \hat P(S \le x \mid \text{mated}) /
    \hat P(S \ge x \mid \text{non-mated})` (``dir = "high"``), empirical
    shares (``"emp"``) or normal tails with the class means and standard
    deviations (``"gauss"``); with ``dir = "low"`` the inequalities are
    reversed. A ratio of tail probabilities, not a likelihood ratio
    (Neumann et al. 2021, sec. 13.6; Swofford et al. 2018).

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

    Notes
    -----
    :math:`P_\mathrm{miss}(t) = N_s^{-1}\sum_i 1(s_i \le t)`,
    :math:`P_\mathrm{fa}(t) = N_d^{-1}\sum_j 1(d_j > t)` for
    :math:`t = -\infty` and every distinct score;
    :math:`\mathrm{EER} = \max_w \min_t \{w P_\mathrm{fa} + (1 - w)
    P_\mathrm{miss}\}`, where the lower convex hull crosses
    :math:`P_\mathrm{fa} = P_\mathrm{miss}` (Brummer and du Preez 2006).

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

    Notes
    -----
    :math:`\theta \mid x \sim \mathrm{Beta}(\alpha + x, \beta + n - x)` or
    :math:`\mathrm{Gamma}(\alpha + x, \beta + n)` (rate :math:`\beta`);
    equal-tailed interval; ``wt`` the prior weight in the posterior mean;
    ``ptail`` the prior predictive :math:`P(X \ge x)` (beta-binomial or
    negative binomial). Banks and Tackett (2021), sec. 3.2.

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

    Notes
    -----
    :math:`\sigma_d = \sigma\sqrt{1/n_1 + 1/n_2}`, :math:`\Delta =
    \delta/\sigma_d`; z test: power :math:`\Phi(\Delta - z_{1-\alpha/2}) +
    \Phi(-\Delta - z_{1-\alpha/2})` (two-sided); t test: the noncentral t
    with :math:`n_1 + n_2 - 2` degrees of freedom and noncentrality
    :math:`\Delta` (algorithm AS 243). With ``power``, the smallest
    :math:`n_1` (:math:`n_2 = \lceil r n_1 \rceil`) reaching it. Kaye
    (2021), Table 2.7.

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

    Notes
    -----
    Weights :math:`1/(s_i^2 + \hat\tau^2)` (``"fixed"``: :math:`\hat\tau^2 =
    0`; ``"dl"``: DerSimonian-Laird) or the relative weights ``w`` (scale
    estimated, F tests); :math:`Q`, :math:`I^2`; sequential (type I) sums of
    squares of the moderator terms. Liu et al. (2021), Table 21.5.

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

    Notes
    -----
    :math:`y_j \sim \mathrm{Bin}(n_j, \pi_j)`, :math:`\pi_j \sim
    \mathrm{Beta}(\mu\kappa, (1 - \mu)\kappa)`, priors :math:`\mu \sim U(0,
    1)`, :math:`p(\kappa) = (1 + \kappa)^{-2}`; the posterior median, mean
    and HPD interval of :math:`\mu` on a grid in :math:`\mathrm{logit}\,\mu`
    and :math:`\log\kappa`. Neumann et al. (2021), sec. 13.5.3.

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

    Notes
    -----
    ``"wg"``: :math:`\hat\beta_{jj'} = \sum_l (\tilde M_{jj'l} - \tilde
    M_{Bl}) / \sum_l (1 - \tilde M_{Bl})`, :math:`\tilde M_{jj'l} = \{1 +
    (X_{jl} - 1)(X_{j'l} - 1)\}/2` (Weir 2021, sec. 12.2.3). ``"king"``: the
    KING-robust estimator of Manichaikul et al. (2010).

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

    Notes
    -----
    Each cell of ``a`` is registered on ``b`` by the angle and shift that
    maximise the correlation :math:`\rho_k`; it is congruent when
    :math:`\hat\rho_k \ge T_\rho` and its registration is within
    :math:`T_\theta, T_x` of the median registration (Song 2013;
    VanderPlas et al. 2021, sec. 16.4).

    Examples
    --------
    >>> m = [[float((i * 7 + j * 3) % 5) for j in range(6)] for i in range(6)]
    >>> cmcnt(a=m, b=m, cell=3, ang=0, maxs=0)['n']
    4
    """
    return jcall("cmcnt", a=a, b=b, cell=cell, ang=ang, maxs=maxs, tccf=tccf, tang=tang, ttr=ttr,
                 minv=minv)
