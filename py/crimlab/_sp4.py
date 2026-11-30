"""Spatial crime analysis: correlograms, dual kernel density, location
choice, travel demand, network nearest neighbours, Poisson-lognormal CAR,
multiscale GWR and conditional simulation of Gaussian fields.

Each function calls the compiled kernel through the JSON bridge; the
arguments and results are those of the R function of the same name, whose
help page gives the full mathematics. ``x`` and ``y`` are separate
coordinate vectors here (R also takes a two-column matrix).
"""

from __future__ import annotations

from typing import Any

from ._util import jcall


def spcorr(x: Any, y: Any, v: Any, breaks: Any = None, nb: Any = 10, stat: Any = "moran",
           wt: Any = "binary", dmin: Any = 0, cum: Any = False, nsim: Any = 99, seed: Any = 42,
           level: Any = 0.95) -> Any:
    r"""Moran, Geary and Getis-Ord correlograms by distance band.

    The arguments and the result are those of R's ``spcorr()``: see its help
    page.

    Notes
    -----
    Band :math:`k` holds the pairs with :math:`b_{k-1} < d_{ij} \le b_k`
    (all pairs up to :math:`b_k` when ``cum``); weights are 1 or
    :math:`1/\max(d_{ij}, d_{\min})`. With :math:`z_i = v_i - \bar v`,

    .. math::

       I_k = \frac{n}{S_0} \frac{\sum_{i \ne j} w_{ij} z_i z_j}{\sum z_i^2},\quad
       C_k = \frac{(n-1)\sum_{i \ne j} w_{ij}(v_i - v_j)^2}{2 S_0 \sum z_i^2},\quad
       G_k = \frac{\sum_{i \ne j} w_{ij} v_i v_j}{\sum_{i \ne j} v_i v_j}.

    ``z`` is standardised under randomisation (Cliff and Ord 1981); the
    envelope holds the type-7 quantiles of ``nsim`` permutations of ``v``
    and ``pperm`` = (1 + min(#{S* >= S}, #{S* <= S})) / (nsim + 1).
    Reference: Levine (2015), CrimeStat IV, ch. 5, pp. 5.26-5.39.

    Examples
    --------
    >>> r = spcorr(x=[0, 1, 0, 1, 2, 2], y=[0, 0, 1, 1, 0, 1], v=[1, 2, 2, 3, 5, 6], nb=2, nsim=0)
    >>> list(r)
    ['tab', 'stat', 'n', 'nsim', 'level']
    """
    return jcall("spcorr", x=x, y=y, v=v, breaks=breaks, nb=nb, stat=stat, wt=wt, dmin=dmin,
                 cum=cum, nsim=nsim, seed=seed, level=level)


def kdsurf2(x: Any, y: Any, x2: Any, y2: Any, w: Any = None, w2: Any = None, h: Any = None,
            win: Any = None, nx: Any = 100, ny: Any = None, op: Any = "ratio", rel: Any = False,
            edge: Any = "none") -> Any:
    r"""Dual kernel density: ratio, log ratio, difference or sum of two surfaces.

    The arguments and the result are those of R's ``kdsurf2()``: see its help
    page (``ny=None`` means ``ny = nx``).

    Notes
    -----
    Both surfaces use the product normal kernel of ``kdsurf()`` with one
    bandwidth on one grid,
    :math:`\hat\lambda_1(u) = \sum_j w_j \phi_{h_x}(u_x - p_{jx})\phi_{h_y}(u_y - p_{jy})`
    and likewise :math:`\hat\lambda_2`; with ``rel`` each is divided by its
    total weight. ``z`` is :math:`a/b`, :math:`\log(a/b)`, :math:`a-b` or
    :math:`a+b` (NaN where a ratio's denominator is 0). Reference: Levine
    (2015), CrimeStat IV, ch. 10, pp. 10.22-10.33; Kelsall and Diggle (1995).

    Examples
    --------
    >>> r = kdsurf2(x=[0, 1, 0.5], y=[0, 1, 0.2], x2=[0.2, 0.8, 0.4, 0.6], y2=[0.1, 0.9, 0.5, 0.3],
    ...             h=0.5, nx=3)
    >>> list(r)
    ['x', 'y', 'z', 'z1', 'z2', 'h', 'op', 'rel']
    """
    return jcall("kdsurf2", x=x, y=y, x2=x2, y2=y2, w=w, w2=w2, h=h, win=win, nx=nx, ny=ny, op=op,
                 rel=rel, edge=edge)


def lnnidx(x: Any, y: Any, sx: Any = None, sy: Any = None, sid: Any = None, len: Any = None,
           dist: Any = "network") -> Any:
    r"""Linear nearest-neighbour index along a street network.

    The arguments and the result are those of R's ``lnnidx()``: see its help
    page. The lines come as flat vertex vectors ``sx``, ``sy`` with a line
    label ``sid`` per vertex (consecutive vertices of one label are a
    segment); R also takes them as a data frame or a list of matrices.

    Notes
    -----
    With :math:`d_i` the nearest-neighbour distance along the network (or
    Manhattan), :math:`\bar d` their mean and :math:`L` the network length,
    :math:`E = 0.5 L/(N-1)`, index :math:`\bar d / E`, and
    :math:`t = (\bar d - E)/(s/\sqrt N)` on :math:`N-1` degrees of freedom
    (Levine 2015, CrimeStat IV, eq. 6.11-6.15; Hammond and McCullagh 1978).

    Examples
    --------
    >>> r = lnnidx(x=[1, 2, 4, 7], y=[0, 0, 0, 0], sx=[0, 10], sy=[0, 0], sid=[1, 1])
    >>> list(r)
    ['stat', 'nnd', 'nn', 'snap', 'dist']
    """
    return jcall("lnnidx", x=x, y=y, sx=sx, sy=sy, sid=sid, len=len, dist=dist)


def grvty(o: Any, d: Any, cost: Any = None, par: Any = None, fun: Any = "negexp", imp: Any = None,
          cons: Any = "both", lam: Any = 1, tau: Any = 1, tol: Any = 1e-10, maxit: Any = 1000) -> Any:
    r"""Gravity model of crime trip distribution.

    The arguments and the result are those of R's ``grvty()``: see its help
    page (R also warns when the balancing does not converge; here read
    ``conv``).

    Notes
    -----
    :math:`T_{ij} = a_i O_i^{\lambda} b_j D_j^{\tau} f_{ij}` with
    :math:`f_{ij} = e^{-\beta c_{ij}}` or :math:`c_{ij}^{-\beta}`;
    singly constrained in closed form, doubly constrained by the Furness
    iteration :math:`a_i = 1/\sum_j b_j D^*_j f_{ij}`,
    :math:`b_j = 1/\sum_i a_i O_i f_{ij}` with :math:`D^*` scaled to the
    total productions. Reference: Levine (2015), CrimeStat IV, ch. 28;
    Wilson (1970).

    Examples
    --------
    >>> r = grvty(o=[10, 20], d=[15, 15], cost=[[1, 2], [2, 1]], par=0.5)
    >>> r["conv"]
    True
    """
    return jcall("grvty", o=o, d=d, cost=cost, par=par, fun=fun, imp=imp, cons=cons, lam=lam,
                 tau=tau, tol=tol, maxit=maxit)


def clgt(y: Any, x: Any, case: Any, level: Any = 0.95, tol: Any = 1e-10, maxit: Any = 100,
         xn: Any = None) -> Any:
    r"""Conditional logit of crime location choice.

    The arguments are those of R's ``clgt()`` in long form: ``y`` (1 for the
    chosen alternative), ``x`` (rows of attributes, one per case and
    alternative), ``case`` (numeric case codes) and optional names ``xn``.

    Notes
    -----
    :math:`P(y_{nj}=1) = \exp(x_{nj}^\top\beta)/\sum_{k\in C_n}\exp(x_{nk}^\top\beta)`,
    fitted by Newton-Raphson with step halving; model-based standard errors
    from :math:`\mathcal I = \sum_n\sum_k P_{nk}(x_{nk}-\bar x_n)(x_{nk}-\bar x_n)^\top`.
    Reference: McFadden (1974); Train (2009) ch. 3; Levine (2015),
    CrimeStat IV, ch. 21-22.

    Examples
    --------
    >>> r = clgt(y=[1, 0, 0, 1, 1, 0], x=[[1], [2], [2], [1], [3], [2]], case=[1, 1, 2, 2, 3, 3])
    >>> r["conv"]
    True
    """
    return jcall("clgt", y=y, x=x, case=case, level=level, tol=tol, maxit=maxit, xn=xn)


def grfsim(x: Any, y: Any, v: Any, ax: Any, ay: Any, model: Any, nugget: Any, psill: Any, range: Any,
           krig: Any = "ordinary", mean: Any = None, nsim: Any = 1, seed: Any = 42) -> Any:
    r"""Conditional simulation of a Gaussian random field.

    The arguments are those of R's ``grfsim()``, with the targets as ``ax``,
    ``ay`` and the variogram spelled out (``model``, ``nugget``, ``psill``,
    ``range``).

    Notes
    -----
    Unconditional draw :math:`S = R^\top e` from the Cholesky factor of the
    joint covariance, conditioned by kriging:
    :math:`Z_c(s_0) = p(s_0; Z) + S(s_0) - p(s_0; S_n)` with simple or
    ordinary kriging (Schabenberger and Gotway 2005, sec. 7.2.2, eq. 7.1).
    Normal draws as R's ``rnorm()`` after ``set.seed(seed)``.

    Examples
    --------
    >>> r = grfsim(x=[0, 1, 0, 1], y=[0, 0, 1, 1], v=[1, 2, 2, 3], ax=[0.5], ay=[0.5],
    ...            model="exponential", nugget=0.1, psill=1, range=1, nsim=2)
    >>> list(r)
    ['sim', 'pred', 'var', 'krig', 'nsim']
    """
    return jcall("grfsim", x=x, y=y, v=v, ax=ax, ay=ay, model=model, nugget=nugget, psill=psill,
                 range=range, krig=krig, mean=mean, nsim=nsim, seed=seed)


def mgwreg(y: Any, x: Any, u: Any, v: Any, bw: Any = None, nmin: Any = 10, tol: Any = 1e-5,
           maxit: Any = 200) -> Any:
    r"""Multiscale geographically weighted regression.

    The arguments and the result are those of R's ``mgwreg()``, except that
    ``x`` is passed as given (add the column of ones yourself: R's
    ``cons=TRUE``).

    Notes
    -----
    Backfitting with one adaptive bisquare bandwidth per covariate, chosen by
    golden-section search on the AICc of the univariate fit
    :math:`\hat\beta_j(i) = \sum_k w_{ik}x_{kj}r_k / \sum_k w_{ik}x_{kj}^2`;
    then the operators :math:`C_j \leftarrow A_j(I - S + R_j)` give
    :math:`\mathrm{tr}(S)`, :math:`\mathrm{ENP}_j` and
    :math:`\mathrm{se} = \hat\sigma\sqrt{\sum_k C_j[i,k]^2}`.
    References: Fotheringham, Yang and Kang (2017); Yu et al. (2020).

    Examples
    --------
    >>> r = mgwreg(y=[1, 2, 3, 2, 4, 3, 5, 4], x=[[1, 0], [1, 1], [1, 2], [1, 1], [1, 3], [1, 2],
    ...            [1, 4], [1, 3]], u=[0, 1, 2, 3, 4, 5, 6, 7], v=[0, 1, 0, 1, 0, 1, 0, 1], bw=[8, 8])
    >>> sorted(r)[:3]
    ['aicc', 'bw', 'coef']
    """
    return jcall("mgwreg", y=y, x=x, u=u, v=v, bw=bw, nmin=nmin, tol=tol, maxit=maxit)


def plncar(y: Any, x: Any, w: Any, e: Any = None, nsamp: Any = 2000, burn: Any = 1000, thin: Any = 1,
           seed: Any = 42, a0: Any = 1, b0: Any = 0.01, level: Any = 0.95) -> Any:
    r"""Poisson-lognormal regression with an intrinsic CAR area effect by MCMC.

    The arguments are those of R's ``plncar()``, except that ``x`` must
    include the intercept column (all 1) first and ``w`` is the symmetric
    binary neighbour matrix.

    Notes
    -----
    :math:`y_i \sim \mathrm{Poisson}(E_i\mu_i)`,
    :math:`\log\mu_i = x_i^\top\beta + \phi_i + \varepsilon_i`,
    :math:`\varepsilon_i \sim N(0, 1/\tau_\varepsilon)`, :math:`\phi` intrinsic
    CAR with precision :math:`\tau_\phi`; Metropolis steps for
    :math:`\beta, \varepsilon, \phi`, conjugate gamma draws for the
    precisions. References: Besag, York and Mollie (1991); Levine (2015),
    CrimeStat IV, ch. 17-19.

    Examples
    --------
    >>> r = plncar(y=[3, 5, 4, 8], x=[[1], [1], [1], [1]],
    ...            w=[[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], nsamp=20, burn=20)
    >>> sorted(r)[:3]
    ['acc', 'coef', 'dic']
    """
    return jcall("plncar", y=y, x=x, w=w, e=e, nsamp=nsamp, burn=burn, thin=thin, seed=seed, a0=a0,
                 b0=b0, level=level)
