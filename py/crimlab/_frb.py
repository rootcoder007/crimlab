# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Forensic statistics from the Handbook of Forensic Statistics (Banks,
Kafadar, Kaye and Tackett, eds., 2021) through clab_jrun() (cli/jfrb.inc):
the functions of R of the same names, as in ``_j``. R alone computes
``glsmch(sim=)``, ``gmmubm()`` started from k-means (give ``init``) and
``dtamet(method="ml")``; ``bnet()`` and ``abcbf()`` are R only."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def cnsamp(z: Any, n: Any, thr: Any = 0.95, a: Any = 1, b: Any = 1, loss: Any = None,
           nc: Any = None, prob: Any = 0.95) -> Any:
    r"""Bayesian inspection of a consignment.

    The arguments and the result are those of R's ``cnsamp()``: see its help
    page. ``loss`` left out is ``[1, 1]``.

    Notes
    -----
    :math:`\theta` the proportion of positive units, :math:`H_1:\theta \le
    \theta^*`, :math:`H_2:\theta > \theta^*` (``thr``); :math:`z` positives
    among :math:`n` inspected. Large consignment: :math:`\theta \mid z \sim
    \mathrm{Beta}(a + z, b + n - z)` and :math:`P(H_2 \mid z) = 1 -
    I_{\theta^*}(a + z, b + n - z)`. Consignment of :math:`N` units: the
    positives :math:`Y` among the :math:`N - n` not inspected are
    beta-binomial, :math:`P(Y = y \mid z) = \binom{N-n}{y} B(a + z + y, b +
    n - z + N - n - y) / B(a + z, b + n - z)`, and :math:`P(H_2 \mid z) =
    P(z + Y > \theta^* N)`. Expected losses :math:`EL(d_1) = P(H_2) l_1`,
    :math:`EL(d_2) = P(H_1) l_2`; the smaller is taken (ties: ``"d1"``).
    ``evpi`` :math:`= \min_i EL(d_i)`, ``vsi`` :math:`= \min EL_0 - \min
    EL`. ``nreq``: the least :math:`m` with :math:`P(H_2)` after :math:`m`
    all-positive units at least ``prob`` (doubling, then bisection).
    Taroni, Bozza and Biedermann (2021), sec. 5.3.2.3.
    """
    return jcall("cnsamp", z=z, n=n, thr=thr, a=a, b=b, loss=loss, nc=nc, prob=prob)


def ewacc(x: Any, p1: Any, p2: Any, a1: Any, level: Any = 0.95, narm: Any = False) -> Any:
    r"""Probability that an eyewitness identification is accurate.

    Arguments and result as R's ``ewacc()``.

    Notes
    -----
    :math:`P(x_i = 1) = a_i + b_i\theta`, :math:`a_i = 1 - a_{1i}`,
    :math:`b_i = p_{1i} + p_{2i} + a_{1i} - 1`; :math:`\hat\theta` maximises
    the concave :math:`\ell(\theta) = \sum x_i \log(a_i + b_i\theta) + (1 -
    x_i)\log(1 - a_i - b_i\theta)` on :math:`[0, 1]` (bisection on the score
    to :math:`10^{-14}`), :math:`P(\mathrm{Acc}_i) = p_{1i}\hat\theta +
    a_{1i}(1 - \hat\theta)`. ``se`` from the observed information (None at 0
    or 1); ``ci`` the likelihood-ratio interval :math:`2(\ell(\hat\theta) -
    \ell(\theta)) \le \chi^2_{1,\mathrm{level}}`. Liu, Kafadar, Garrett and
    Yaffe (2021), sec. 21.7, eq. 21.29-21.36.
    """
    return jcall("ewacc", x=x, p1=p1, p2=p2, a1=a1, level=level, narm=narm)


def glsmch(k: Any, r: Any, nsd: Any = 4, rsd: Any = 0.03, mthd: Any = "astm",
           level: Any = 0.95, log: Any = False) -> Any:
    r"""Glass elemental comparison: ASTM match interval, t intervals, T2.

    Arguments and result as R's ``glsmch()`` (``sim`` is R only).

    Notes
    -----
    ASTM: :math:`s^*_j = \max(c\bar x_j, s_j)` (:math:`\max(c, s_j)` on logs),
    interval :math:`\bar x_j \pm k s^*_j`; match when every recovered mean
    lies inside. ``"t"``: pooled two-sample intervals :math:`\bar x_j - \bar
    y_j \pm t_{m+n-2,(1+\gamma)/2} s_{pj}\sqrt{1/m + 1/n}`. ``"t2"``:
    :math:`T^2 = \frac{mn}{m+n} d^\top S_p^{-1} d`, :math:`F = \frac{m + n -
    p - 1}{(m + n - 2)p} T^2 \sim F_{p, m+n-p-1}`; match when the p-value
    exceeds :math:`1 - \gamma`. Pan, Chen and Kafadar (2021), Table 18.1,
    sec. 18.3-18.4.
    """
    return jcall("glsmch", k=k, r=r, nsd=nsd, rsd=rsd, mthd=mthd, level=level, log=log)


def adhpmi(temp: Any, dt: Any = 1, ldt: Any = None, udt: Any = None, req: Any = None,
           method: Any = "adh", curv: Any = None, tc: Any = None, tg: Any = None,
           y: Any = None, post: Any = None, nmax: Any = None) -> Any:
    r"""Insect age for a minimum post-mortem interval.

    Arguments and result as R's ``adhpmi()`` (``udt`` None: no upper
    threshold; ``post`` None: NA).

    Notes
    -----
    ADH: :math:`g_i = \max(0, \min(T_i, U) - L)`, :math:`A_j = \Delta
    \sum_{i=n-j+1}^n g_i`; the start for :math:`R` is :math:`(j - 1)\Delta +
    (R - A_{j-1})/g_{n-j+1}` at the first :math:`A_j \ge R`. Curves: the
    user's curves interpolated linearly in temperature (no registration);
    Euler steps of eq. 19.1, :math:`\ell_{i+1} = \ell_i + \Delta
    \mathcal{L}'_{T_i}(\mathcal{L}_{T_i}^{-1}(\ell_i))`; the start minimises
    :math:`\sum (\ell - Y_i)^2` (eq. 19.3). No interval. Pigoli, Hall and
    Aston (2021), sec. 19.3, 19.6.
    """
    return jcall("adhpmi", temp=temp, dt=dt, ldt=ldt, udt=udt, req=req, method=method,
                 curv=curv, tc=tc, tg=tg, y=y, post=post, nmax=nmax)


def blfeat(a: Any = None, b: Any = None, scr: Any = None, maxlag: Any = None) -> Any:
    r"""Bullet signatures: cross-correlation, distance, sequence average maximum.

    Arguments and result as R's ``blfeat()``.

    Notes
    -----
    At shift :math:`\ell` the pairs :math:`(a_i, b_{i-\ell})` both present;
    ``ccf`` the largest Pearson correlation over :math:`|\ell| \le L` (at
    least 3 pairs), ``d`` :math:`= (m_\ell^{-1}\sum (a_i - b_{i-\ell})^2)^{1/2}`
    there. :math:`\mathrm{SA}(A, k) = p^{-1}\sum_i a_{i,((i-1+k) \bmod p)+1}`,
    ``sam`` its maximum. VanderPlas et al. (2021), sec. 16.5.1.
    """
    return jcall("blfeat", a=a, b=b, scr=scr, maxlag=maxlag)


def gmmubm(bg: Any, kn: Any, q: Any, g: Any = 8, tau: Any = 16, init: Any = None,
           maxit: Any = 200, tol: Any = 1e-8, vfl: Any = 1e-3) -> Any:
    r"""GMM-UBM score for forensic voice comparison.

    Arguments and result as R's ``gmmubm()``; ``init`` (a g by d matrix of
    starting means) is needed when ``g > 1``.

    Notes
    -----
    EM for a diagonal mixture (eq. 20.1-20.5, variances floored at ``vfl``
    times each dimension's variance), stopping when the mean log-likelihood
    changes by less than ``tol``; MAP means :math:`\mu^k_g = \alpha_g
    \bar z_g + (1 - \alpha_g)\mu_g`, :math:`\alpha_g = n_g/(n_g + \tau)`
    (eq. 20.6); score :math:`S = Q^{-1}\sum_i \log(p_k(y_i)/p_{UBM}(y_i))`
    (eq. 20.7-20.8), not a calibrated likelihood ratio. Morrison et al.
    (2021), sec. 20.4; Reynolds, Quatieri and Dunn (2000).
    """
    return jcall("gmmubm", bg=bg, kn=kn, q=q, g=g, tau=tau, init=init, maxit=maxit, tol=tol,
                 vfl=vfl)


def dtamet(tp: Any, fn: Any, tn: Any, fp: Any, method: Any = "np", level: Any = 0.95) -> Any:
    r"""Nonparametric meta-analysis of sensitivity and specificity.

    Arguments and result as R's ``dtamet(method="np")``; the bivariate
    random-effects fit (``"ml"``) is R only, so the default here is ``"np"``.

    Notes
    -----
    :math:`\widehat{Se} = TP/n_1`, :math:`\widehat{Sp} = TN/n_0` (totals);
    :math:`\hat V = \frac{m^2}{m-1}\sum_i (Y_i - S_i)(Y_i - S_i)^\top`,
    :math:`Y_i = (TP_i/n_1, TN_i/n_0)`, :math:`S_i = (n_{1i}TP/n_1^2,
    n_{0i}TN/n_0^2)`; standard errors :math:`\sqrt{\hat V_{jj}/m}`, Wald
    intervals cut to [0, 1]. Zapf et al. (2015); Liu et al. (2021), eq.
    21.12-21.15.
    """
    return jcall("dtamet", tp=tp, fn=fn, tn=tn, fp=fp, method=method, level=level)
