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


    .. rdoc begin

    Parameters
    ----------
    x
        Coordinates: ``x`` and ``y`` vectors, or a two-column matrix or data frame in
        ``x`` with ``y = NULL``; planar, finite.
    y
        Coordinates: ``x`` and ``y`` vectors, or a two-column matrix or data frame in
        ``x`` with ``y = NULL``; planar, finite.
    v
        The values: finite numbers, one per point.
    breaks
        ``NULL`` (the default: ``nb`` equal bands) or increasing band limits from 0 (at
        least two).
    nb
        The number of equal bands up to the largest distance when ``breaks`` is
        ``NULL`` (default 10).
    stat
        ``"moran"``, ``"geary"`` or ``"getis"`` (default ``"moran"``).
    wt
        ``"binary"`` or ``"inverse"`` (distance) weights within a band (default
        ``"binary"``).
    dmin
        Distances below ``dmin`` count as ``dmin`` in inverse weights (default 0).
    cum
        ``TRUE`` for cumulative bands (all pairs up to each limit). Default ``FALSE``.
    nsim
        The number of permutations for the envelope (0 for none). Default 99.
    seed
        The seed of the permutations (default 42).
    level
        The coverage of the pointwise envelope (default 0.95).

    Returns
    -------
    A list of class ``spcorr``: ``tab``, a data frame with one row per band: ``lo``,
    ``hi`` (its limits), ``npair`` (unordered pairs in it), ``stat``, ``e`` (its
    expectation), ``z``, ``envlo``, ``envhi``, ``min``, ``max``, ``pperm`` (``NA``
    without permutations); and ``stat``, ``n``, ``nsim``, ``level``.

    ``plot()``: the drawn data, invisibly.

    .. rdoc end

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


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Points :math:`i = 1, \dots, n` at coordinates :math:`(x_i, y_i)` carry values
    :math:`v_i` (a count or rate per zone centroid, an intensity); :math:`d_{ij}` is
    the Euclidean distance. The bands are given by breaks
    :math:`0 \le b_0 < b_1 < \dots < b_K`; band :math:`k` holds the pairs with
    :math:`b_{k-1} < d_{ij} \le b_k` (the first band closed at :math:`b_0`), or with
    :math:`b_0 \le d_{ij} \le b_k` when ``cum = TRUE`` (the concentric circles of CrimeStat).
    Without ``breaks``, :math:`b_k = k\, d_{\max} / K` with :math:`K` = ``nb`` (the
    CrimeStat default is 10 intervals of the largest distance). The band weights are
    :math:`w^{(k)}_{ij} = 1` (``wt = "binary"``) or :math:`1 / \max(d_{ij}, d_{\min})`
    (``wt = "inverse"``; ``dmin = 1`` in the map unit is the CrimeStat small-distance
    adjustment, which caps each weight at 1) for pairs in the band and 0 otherwise,
    :math:`S_0^{(k)} = \sum_{i \ne j} w^{(k)}_{ij}`. With :math:`\bar v` the mean and
    :math:`z_i = v_i - \bar v`:

    .. math::

       I_k = \frac{n}{S_0^{(k)}} \frac{\sum_{i \ne j} w^{(k)}_{ij} z_i z_j}{\sum_i z_i^2}, \qquad C_k = \frac{(n - 1) \sum_{i \ne j} w^{(k)}_{ij} (v_i - v_j)^2}{2 S_0^{(k)} \sum_i z_i^2}, \qquad G_k = \frac{\sum_{i \ne j} w^{(k)}_{ij} v_i v_j}{\sum_{i \ne j} v_i v_j}.

    Under random assignment of the values to the points, :math:`E(I_k) = -1/(n-1)`,
    :math:`E(C_k) = 1` and :math:`E(G_k) = S_0^{(k)} / (n(n-1))`.

    **Inference**

    ``z`` is the statistic standardised by its mean and variance under randomisation
    (Cliff and Ord 1981), taken from ``gmoran()`` (``zr``), ``gearc()`` (``zr``, which
    is :math:`(1 - C_k)/\mathrm{sd}`, positive for positive autocorrelation) and
    ``gorg()`` (``z``) run on the band weights; it is asymptotically standard normal,
    and a poor guide for bands with few pairs. The envelope comes from ``nsim`` random
    permutations of the values over the points (the same permutation for every band,
    drawn from ``seed`` as R draws ``sample.int(n)`` after ``set.seed(seed)``):
    ``envlo`` and ``envhi`` are the :math:`(1 - \ell)/2` and :math:`(1 + \ell)/2` quantiles
    of the permuted statistics (``stats::quantile()`` type 7; ``level = 0.95`` gives the
    2.5th and 97.5th percentiles that CrimeStat prints), ``min`` and ``max`` their
    range, and

    .. math::

       p_k = \frac{1 + \min(\#\{S^*_k \ge S_k\}, \#\{S^*_k \le S_k\})}{n_{sim} + 1}

    the permutation p-value of the more extreme tail (double it for a two-sided test).
    The bands are tested one by one: nothing corrects for the number of bands, and the
    envelope is pointwise, not simultaneous.

    **Algorithm**

    All :math:`n(n-1)/2` distances are computed once and each pair is given its band;
    each statistic is a band sum over pairs, so a permutation costs :math:`O(n^2)` for
    all bands together, and the whole call :math:`O(n^2 (n_{sim} + K))`. The number of
    pairs is capped at 2^26.

    **Assumptions and failure cases**

    The permutation envelope assumes the values are exchangeable over the points under
    the null; it is not valid for regression residuals. A band with no pair has ``NA``
    statistics. Constant ``v`` is refused for Moran and Geary; Getis-Ord needs ``v``
    from 0 with two positive values. Coincident points with inverse weights need
    ``dmin > 0``. Missing values are refused (drop them first). Distances are planar:
    project longitude and latitude first.

    **Relation to other software**

    With binary weights and ``cum = FALSE``, the band Moran's I equals ``spdep::moran()``
    with style ``"B"`` weights of the ``spdep::dnearneigh()`` band
    (``spdep::sp.correlogram()`` uses lag orders of a neighbour graph, not distance
    bands; ``pgirmess::correlog()`` uses distance classes like these). The adjusted
    Geary of CrimeStat is :math:`1 - C`.

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 5, pp. 5.26-5.39.
    Ned Levine & Associates, Houston, and the National Institute of Justice,
    Washington, DC.

    Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and Applications*.
    Pion, London.

    Getis, A. and Ord, J. K. (1992). The analysis of spatial association by use of
    distance statistics. *Geographical Analysis*, 24(3), 189-206.
    `https://doi.org/10.1111/j.1538-4632.1992.tb00261.x
    <https://doi.org/10.1111/j.1538-4632.1992.tb00261.x>`__

    Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied Spatial Data
    Analysis with R*, 2nd ed., sec. 9.3. Springer.
    `https://doi.org/10.1007/978-1-4614-7618-4
    <https://doi.org/10.1007/978-1-4614-7618-4>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The first points: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; planar.
    y
        The first points: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; planar.
    x2
        The second points, in the same form.
    y2
        The second points, in the same form.
    w
        ``NULL``, or one weight from 0 per point of each set.
    w2
        ``NULL``, or one weight from 0 per point of each set.
    h
        ``NULL``, or one or two positive standard deviations of the kernel, used for
        both sets.
    win
        ``NULL``, or the study rectangle ``c(xmin, xmax, ymin, ymax)``.
    nx
        The grid's number of columns and rows: whole numbers from 2. Defaults
        ``nx = 100``, ``ny = nx``.
    ny
        The grid's number of columns and rows: whole numbers from 2. Defaults
        ``nx = 100``, ``ny = nx``.
    op
        ``"ratio"``, ``"logratio"``, ``"diff"`` or ``"sum"``. Default ``"ratio"``.
    rel
        ``TRUE`` to divide each surface by its total weight first. Default ``FALSE``.
    edge
        ``"none"``, ``"uniform"`` or ``"diggle"``, as in ``kdsurf()``. Default
        ``"none"``.

    Returns
    -------
    A list of class ``kdsurf2``: ``x``, ``y`` (the grid), ``z`` (the combined surface,
    one row per ``x`` and one column per ``y``), ``z1``, ``z2`` (the two surfaces,
    relative when ``rel``), ``h``, ``op``, ``rel``.

    ``plot()``: what the surface plot returns, invisibly.

    .. rdoc end

    Notes
    -----
    Both surfaces use the product normal kernel of ``kdsurf()`` with one
    bandwidth on one grid,
    :math:`\hat\lambda_1(u) = \sum_j w_j \phi_{h_x}(u_x - p_{jx})\phi_{h_y}(u_y - p_{jy})`
    and likewise :math:`\hat\lambda_2`; with ``rel`` each is divided by its
    total weight. ``z`` is :math:`a/b`, :math:`\log(a/b)`, :math:`a-b` or
    :math:`a+b` (NaN where a ratio's denominator is 0). Reference: Levine
    (2015), CrimeStat IV, ch. 10, pp. 10.22-10.33; Kelsall and Diggle (1995).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Points :math:`p_j`, :math:`j = 1, \dots, n_1`, with weights :math:`w_j`, and points
    :math:`q_l`, :math:`l = 1, \dots, n_2`, with weights :math:`w'_l` (1 without ``w``,
    ``w2``); :math:`\phi_h` is the normal density of standard deviation :math:`h`. At
    each grid node :math:`u`,

    .. math::

       \hat\lambda_1(u) = \sum_j w_j \phi_{h_x}(u_x - p_{jx}) \phi_{h_y}(u_y - p_{jy}), \qquad \hat\lambda_2(u) = \sum_l w'_l \phi_{h_x}(u_x - q_{lx}) \phi_{h_y}(u_y - q_{ly}),

    the surfaces of ``kdsurf()`` with one bandwidth for both (with ``win`` and an edge
    correction, each divided as in ``kdsurf()``). With ``rel = TRUE`` each is divided by
    its total weight, :math:`\hat f_1 = \hat\lambda_1 / \sum_j w_j`, a probability density
    (the relative densities of CrimeStat, per unit area of the coordinates). The result
    is, with :math:`a, b` the two (relative) surfaces,

    .. math::

       \frac{a(u)}{b(u)}, \qquad \log\frac{a(u)}{b(u)}, \qquad a(u) - b(u), \qquad a(u) + b(u)

    for ``op`` = ``"ratio"``, ``"logratio"``, ``"diff"``, ``"sum"``. With ``rel = TRUE``
    the log ratio is the log relative risk surface of Kelsall and Diggle (1995), which
    is 0 where incidents follow the second set.

    **Algorithm**

    Without ``win`` the grid spans both sets of points plus three bandwidths on each
    side, ``nx`` by ``ny`` equally spaced nodes; with ``win`` it spans ``win``. The
    bandwidth ``h`` (one or two standard deviations) is used for both surfaces;
    ``NULL`` takes the normal reference bandwidth of ``kdsurf()`` computed on the first
    set, :math:`1.06 \min(s, IQR/1.34) n_1^{-1/5}` on each axis. Each surface costs
    :math:`O((n_x + n_y) n + n_x n_y n)`.

    **Assumptions and failure cases**

    The ratio is a risk only if the second set measures the population at risk where it
    lives; it is unstable where the denominator surface is small (a small bandwidth
    makes spikes at sparse edges: CrimeStat warns of the same). Ratios and log ratios
    are ``NA`` where the denominator is 0, and log ratios also where the numerator is 0. No variance or tolerance contour is computed (no Monte Carlo test of the risk
    surface); no adaptive bandwidth and no kernel but the normal.

    **Relation to other software**

    With ``rel = TRUE``, ``op = "ratio"`` and a common bandwidth it is the ratio of
    densities of ``spatstat.explore::relrisk()`` (which also offers bandwidth selection
    and edge correction by its own rules).

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 10, pp.
    10.22-10.33. Ned Levine & Associates, Houston, and the National Institute of
    Justice, Washington, DC.

    Kelsall, J. E. and Diggle, P. J. (1995). Non-parametric estimation of spatial
    variation in relative risk. *Statistics in Medicine*, 14(21-22), 2335-2342.
    `https://doi.org/10.1002/sim.4780142106 <https://doi.org/10.1002/sim.4780142106>`__

    Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied Spatial Data
    Analysis with R*, 2nd ed., ch. 7. Springer.
    `https://doi.org/10.1007/978-1-4614-7618-4
    <https://doi.org/10.1007/978-1-4614-7618-4>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The incidents: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; at least 3.
    y
        The incidents: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; at least 3.
    len
        ``NULL`` (the default) for the length of ``seg``, or the network length
        :math:`L` (it overrides the length of ``seg``).
    dist
        ``"network"`` or ``"manhattan"``. Default ``"network"``.

    Returns
    -------
    A list of class ``lnnidx``: ``stat``, a named vector (``n``, ``mean``, ``min``,
    ``max``, ``exp``, ``index``, ``sd``, ``se``, ``t``, ``df``, ``pclu``, ``ptwo``,
    ``len``); ``nnd`` and ``nn`` (each incident's nearest-neighbour distance and
    neighbour, 1-based); ``snap`` (0 for Manhattan); ``dist``; and ``x``, ``y`` and
    ``seg`` (the lines as a data frame of vertices ``x``, ``y`` and line ``id``; absent
    without lines), for the plot.

    ``plot()``: what ``ptmap()`` returns, invisibly.

    .. rdoc end

    Notes
    -----
    With :math:`d_i` the nearest-neighbour distance along the network (or
    Manhattan), :math:`\bar d` their mean and :math:`L` the network length,
    :math:`E = 0.5 L/(N-1)`, index :math:`\bar d / E`, and
    :math:`t = (\bar d - E)/(s/\sqrt N)` on :math:`N-1` degrees of freedom
    (Levine 2015, CrimeStat IV, eq. 6.11-6.15; Hammond and McCullagh 1978).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Incidents :math:`i = 1, \dots, N`; :math:`L` the total length of the street network
    (the sum of the segment lengths of ``seg``, or ``len``);
    :math:`d_i = \min_{j \ne i} d(i, j)` the distance from incident :math:`i` to its nearest
    neighbour, along the network (``dist = "network"``) or as :math:`|x_i - x_j| + |y_i - y_j|`
    (``dist = "manhattan"``). Then

    .. math::

       \bar d = \frac{1}{N}\sum_i d_i, \qquad E_{ran} = 0.5 \frac{L}{N - 1}, \qquad LNNI = \frac{\bar d}{E_{ran}}

    (Levine 2013, eq. 6.11-6.12, after Hammond and McCullagh 1978). An index below 1
    means incidents closer together than at random along the network; above 1, more
    spread out.

    **Inference**

    CrimeStat's approximate test: with the sample standard deviation
    :math:`s = \sqrt{\sum_i (d_i - \bar d)^2 / (N - 1)}` and :math:`SE = s / \sqrt N`,

    .. math::

       t = \frac{\bar d - E_{ran}}{SE},

    referred to Student's t with :math:`N - 1` degrees of freedom: ``pclu`` is the lower
    tail :math:`P(T \le t)` (clustering) and ``ptwo`` twice the smaller tail. It is
    approximate: the nearest-neighbour distances are not independent, and
    :math:`E_{ran}` is the expectation for points uniform along one line of length
    :math:`L`, not along a branching network; a Monte Carlo test (points placed
    uniformly along the lines) is not done here.

    **Algorithm**

    Each incident is snapped to the nearest point of the nearest segment (perpendicular
    projection, clamped to the segment; of equally near segments, the first); ``snap``
    is that distance. Lines join where vertices have equal coordinates. The network is
    the graph of vertices and snapped incidents with the segment pieces as edges, and
    :math:`d_i` is found by Dijkstra's algorithm from each incident, stopping at the
    first other incident reached: :math:`O(N (V + E) \log V)`. Manhattan distances are
    :math:`O(N^2)`.

    **Assumptions and failure cases**

    Planar coordinates (project longitude and latitude first). Incidents far from every
    line are still snapped: check ``snap``. An incident that reaches no other incident
    along the lines is refused. Incidents at the same place have distance 0. Lines
    crossing without a shared vertex do not join (as at a bridge).

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 6, pp. 6.13-6.21.
    Ned Levine & Associates, Houston, and the National Institute of Justice,
    Washington, DC.

    Hammond, R. and McCullagh, P. S. (1978). *Quantitative Techniques in Geography: An
    Introduction*, 2nd ed., p. 279. Clarendon Press, Oxford.

    Dijkstra, E. W. (1(1)959). A note on two problems in connexion with graphs.
    *Numerische Mathematik*, 1, 269-271. `https://doi.org/10.1007/BF01386390
    <https://doi.org/10.1007/BF01386390>`__

    .. rdoc end

    Examples
    --------
    >>> r = lnnidx(x=[1, 2, 4, 7], y=[0, 0, 0, 0], sx=[0, 10], sy=[0, 0], sid=[1, 1])
    >>> list(r)
    ['stat', 'nnd', 'nn', 'snap', 'dist', 'x', 'y', 'seg']
    """
    return jcall("lnnidx", x=x, y=y, sx=sx, sy=sy, sid=sid, len=len, dist=dist)


def grvty(o: Any, d: Any, cost: Any = None, par: Any = None, fun: Any = "negexp", imp: Any = None,
          cons: Any = "both", lam: Any = 1, tau: Any = 1, tol: Any = 1e-10, maxit: Any = 1000) -> Any:
    r"""Gravity model of crime trip distribution.

    The arguments and the result are those of R's ``grvty()``: see its help
    page (R also warns when the balancing does not converge; here read
    ``conv``).


    .. rdoc begin

    Parameters
    ----------
    o
        The productions: one number from 0 per origin zone.
    d
        The attractions: one number from 0 per destination zone.
    cost
        ``NULL`` or the ``length(o)`` by ``length(d)`` matrix of costs (needed unless
        ``imp`` is given; also used for ``mcost``).
    par
        The decay parameter :math:`\beta`: one number from 0. ``NULL`` (the default) is
        accepted only with ``imp``, which makes it unused; without ``imp`` it must be
        given.
    fun
        ``"negexp"`` or ``"power"``. Default ``"negexp"``.
    imp
        ``NULL``, or the impedance matrix itself (from 0); then ``fun`` and ``par`` are
        ignored.
    cons
        ``"both"``, ``"origin"`` or ``"dest"``. Default ``"both"``.
    lam
        The exponents of the productions and attractions in the singly constrained
        models. Defaults ``lam = 1``, ``tau = 1``.
    tau
        The exponents of the productions and attractions in the singly constrained
        models. Defaults ``lam = 1``, ``tau = 1``.
    tol
        The tolerance and the most rounds of the balancing. Defaults ``tol = 1e-10``,
        ``maxit = 1000``.
    maxit
        The tolerance and the most rounds of the balancing. Defaults ``tol = 1e-10``,
        ``maxit = 1000``.

    Returns
    -------
    A list of class ``grvty``: ``trips`` (the origin by destination matrix), ``a``,
    ``b`` (the balancing factors; 1 where unused), ``orig``, ``dest`` (the row and
    column totals of ``trips``), ``scale`` (the factor applied to ``d``, 1 unless
    ``cons = "both"``), ``mcost`` (the mean cost of a trip, ``NA`` without ``cost``),
    ``iter``, ``conv``, ``cons``.

    ``plot()``: the drawn cells, invisibly.

    .. rdoc end

    Notes
    -----
    :math:`T_{ij} = a_i O_i^{\lambda} b_j D_j^{\tau} f_{ij}` with
    :math:`f_{ij} = e^{-\beta c_{ij}}` or :math:`c_{ij}^{-\beta}`;
    singly constrained in closed form, doubly constrained by the Furness
    iteration :math:`a_i = 1/\sum_j b_j D^*_j f_{ij}`,
    :math:`b_j = 1/\sum_i a_i O_i f_{ij}` with :math:`D^*` scaled to the
    total productions. Reference: Levine (2015), CrimeStat IV, ch. 28;
    Wilson (1970).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Origins :math:`i = 1, \dots, I` with productions :math:`O_i \ge 0`; destinations
    :math:`j = 1, \dots, J` with attractions :math:`D_j \ge 0`; costs :math:`c_{ij}`
    (distance, time); impedance :math:`f_{ij} = e^{-\beta c_{ij}}` (``fun = "negexp"``),
    :math:`c_{ij}^{-\beta}` (``"power"``), with :math:`\beta` = ``par``, or a given
    matrix ``imp``. The model (Levine 2013, eq. 28.12, 28.14-28.16; Wilson 1970) is
    :math:`T_{ij} = a_i O_i^{\lambda} b_j D_j^{\tau} f_{ij}` with

    .. math::

       \text{origin: } a_i = \frac{1}{\sum_j D_j^{\tau} f_{ij}},\ T_{ij} = O_i a_i D_j^{\tau} f_{ij};\qquad \text{dest: } b_j = \frac{1}{\sum_i O_i^{\lambda} f_{ij}},\ T_{ij} = D_j b_j O_i^{\lambda} f_{ij};

    and, doubly constrained (``cons = "both"``), :math:`T_{ij} = a_i O_i b_j D^*_j f_{ij}` with
    :math:`D^*_j = D_j \sum_i O_i / \sum_j D_j` (attractions scaled to the total productions,
    as CrimeStat balances them) and

    .. math::

       a_i = \frac{1}{\sum_j b_j D^*_j f_{ij}}, \qquad b_j = \frac{1}{\sum_i a_i O_i f_{ij}},

    so that :math:`\sum_j T_{ij} = O_i` and :math:`\sum_i T_{ij} = D^*_j`. In the doubly
    constrained model the exponents :math:`\lambda, \tau` are absorbed by the balancing
    factors and have no effect. It is the maximum-entropy distribution given the totals
    and the total travel cost (Wilson 1970).

    **Algorithm**

    The single constraints are closed forms. The double constraint is the Furness
    (iterative proportional fitting) iteration from :math:`b = 1`: :math:`a`, then
    :math:`b`, until :math:`\max_i |\sum_j T_{ij} - O_i| \le` ``tol`` :math:`\sum_i O_i` (the
    column totals are exact after each step), at most ``maxit`` rounds; ``conv`` says
    whether it converged (with a warning in R when it did not). It converges whenever a
    table with these totals and the zero pattern of :math:`O_i D_j f_{ij}` exists. Each
    round is :math:`O(IJ)`.

    **Assumptions and failure cases**

    The impedance and its parameter are taken as given: they are not calibrated here
    (fit :math:`\beta` to observed trip lengths, for example with ``jtcal()``, or try
    values and compare ``mcost`` with the observed mean cost). Trip generation (the
    productions and attractions, modelled by regression on zone attributes, e.g.
    ``nbreg()``) and the mode split (``mnlogt()``) are separate steps not done here. An
    origin with trips but no reachable attraction (all :math:`f_{ij} D_j = 0`), or a
    destination never reached, is refused. Costs must be positive for the power
    function.

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 28 (and ch. 25-29
    for the whole crime travel demand model). Ned Levine & Associates, Houston, and the
    National Institute of Justice, Washington, DC.

    Wilson, A. G. (1970). *Entropy in Urban and Regional Modelling*. Pion, London.

    Ortuzar, J. de D. and Willumsen, L. G. (2011). *Modelling Transport*, 4th ed., ch. 5. Wiley, Chichester. `https://doi.org/10.1002/9781119993308
    <https://doi.org/10.1002/9781119993308>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    y
        The name of the column that is 1 for the chosen alternative, 0 otherwise.
    x
        The names of the numeric attribute columns.
    case
        The name of the column identifying the case.
    level
        The confidence level of the intervals. Default ``0.95``.
    tol
        The convergence tolerance and the most Newton steps. Defaults ``tol = 1e-10``,
        ``maxit = 100``.
    maxit
        The convergence tolerance and the most Newton steps. Defaults ``tol = 1e-10``,
        ``maxit = 100``.

    Returns
    -------
    A list of class ``clgt``: ``coef`` (a data frame: ``term``, ``est``, ``se``, ``z``,
    ``p``, ``or``, ``lo``, ``hi``), ``vcov``, ``ll``, ``ll0``, ``rho2``, ``aic``,
    ``ncase``, ``nobs`` (rows), ``iter``, ``conv``, ``level``.

    .. rdoc end

    Notes
    -----
    :math:`P(y_{nj}=1) = \exp(x_{nj}^\top\beta)/\sum_{k\in C_n}\exp(x_{nk}^\top\beta)`,
    fitted by Newton-Raphson with step halving; model-based standard errors
    from :math:`\mathcal I = \sum_n\sum_k P_{nk}(x_{nk}-\bar x_n)(x_{nk}-\bar x_n)^\top`.
    Reference: McFadden (1974); Train (2009) ch. 3; Levine (2015),
    CrimeStat IV, ch. 21-22.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`n = 1, \dots, N`, each with a set :math:`C_n` of at least two
    alternatives; :math:`x_{nj}` the :math:`p` attributes of alternative :math:`j` for
    case :math:`n` (they may depend on the case, as distance from the offender's home
    does); :math:`y_{nj} = 1` for the chosen alternative. With utilities
    :math:`U_{nj} = x_{nj}^\top\beta + \varepsilon_{nj}` and independent type I extreme
    value errors,

    .. math::

       P(y_{nj} = 1) = \frac{\exp(x_{nj}^\top\beta)}{\sum_{k \in C_n} \exp(x_{nk}^\top\beta)}

    (Train 2009, ch. 3). There is no intercept: a term constant over the alternatives
    of every case cancels and is refused. ``or`` is :math:`e^{\beta_j}`, the factor by
    which the odds of choosing an alternative change when its attribute is one unit
    higher, the others fixed.

    **Estimator and variance**

    :math:`\hat\beta` maximises
    :math:`\ell(\beta) = \sum_n [x_{nc_n}^\top \beta - \log \sum_{k \in C_n} \exp(x_{nk}^\top\beta)]`,
    :math:`c_n` the chosen alternative. The gradient is
    :math:`\sum_n (x_{nc_n} - \bar x_n)` with :math:`\bar x_n = \sum_k P_{nk} x_{nk}`, and the
    information

    .. math::

       \mathcal I(\beta) = \sum_n \sum_{k \in C_n} P_{nk} (x_{nk} - \bar x_n)(x_{nk} - \bar x_n)^\top.

    ``se`` are the square roots of the diagonal of :math:`\mathcal I(\hat\beta)^{-1}`
    (model based); ``z`` the Wald statistics with two-sided normal ``p``; ``lo``,
    ``hi`` the Wald interval of level ``level`` for :math:`\beta`, exponentiated.
    ``ll0`` :math:`= -\sum_n \log |C_n|` is the log likelihood at :math:`\beta = 0` (equal
    shares), ``rho2`` :math:`= 1 - \ell(\hat\beta)/\ell_0` McFadden's pseudo R-squared,
    ``aic`` :math:`= -2\ell + 2p`.

    **Algorithm**

    Newton-Raphson from :math:`\beta = 0` with the step halved (up to 40 times) until the
    log likelihood does not fall; stops when the change in the log likelihood is at
    most ``tol`` times its size, or after ``maxit`` steps (``conv`` FALSE, with a
    warning in R). The log-sum-exp is computed with the largest term factored out. Each
    step is :math:`O(\mathrm{rows} \cdot p^2 + p^3)`.

    **Assumptions and failure cases**

    Independence of irrelevant alternatives: the odds between two alternatives do not
    depend on the others; with a random sample of non-chosen alternatives per case the
    estimates stay consistent (McFadden 1978), which is how large choice sets of areas
    are made small. Cases are independent (an offender with several offences gives
    correlated cases: the model-based standard errors are then too small; no
    cluster-robust variance is computed here). Refused: a case with no or several
    chosen alternatives or a single alternative; an attribute constant within every
    case (named); collinear attributes; perfect prediction (separation). Missing values
    are refused: drop the rows first. No nested or mixed logit.

    **Relation to other software**

    Agrees with ``survival::clogit(y ~ x + strata(case))`` (exact likelihood, which is this
    one when each stratum has one event) and with ``mlogit::mlogit()`` on
    alternative-specific variables without alternative constants.

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 21-22. Ned Levine
    & Associates, Houston, and the National Institute of Justice, Washington, DC.

    McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. In
    P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142. Academic Press, New York.

    McFadden, D. (1978). Modelling the choice of residential location. In A. Karlqvist
    et al. (eds.), *Spatial Interaction Theory and Planning Models*, 75-96.
    North-Holland, Amsterdam.

    Bernasco, W. and Nieuwbeerta, P. (2005). How do residential burglars select target
    areas? *British Journal of Criminology*, 45(3), 296-315.
    `https://doi.org/10.1093/bjc/azh070 <https://doi.org/10.1093/bjc/azh070>`__

    Train, K. E. (2009). *Discrete Choice Methods with Simulation*, 2nd ed., ch. 3.
    Cambridge University Press. `https://doi.org/10.1017/CBO9780511805271
    <https://doi.org/10.1017/CBO9780511805271>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        Data locations: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; planar.
    y
        Data locations: ``x`` and ``y`` vectors, or a two-column matrix in ``x`` with
        ``y = NULL``; planar.
    v
        The observed values, one per data location.
    krig
        ``"ordinary"`` or ``"simple"``. Default ``"ordinary"``.
    mean
        The known mean for simple kriging. ``NULL`` (the default) is accepted with
        ``krig = "ordinary"``, which does not read it; with ``krig = "simple"`` it must be
        one number.
    nsim
        The number of draws, from 1. Default ``1``.
    seed
        The seed of the normal draws. Default ``42``.

    Returns
    -------
    A list of class ``grfsim``: ``sim`` (a matrix, one row per target and one column
    per draw), ``pred``, ``var`` (the kriging predictor and variance), ``krig``,
    ``nsim``, and ``at``.

    .. rdoc end

    Notes
    -----
    Unconditional draw :math:`S = R^\top e` from the Cholesky factor of the
    joint covariance, conditioned by kriging:
    :math:`Z_c(s_0) = p(s_0; Z) + S(s_0) - p(s_0; S_n)` with simple or
    ordinary kriging (Schabenberger and Gotway 2005, sec. 7.2.2, eq. 7.1).
    Normal draws as R's ``rnorm()`` after ``set.seed(seed)``.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Data :math:`Z(s_1), \dots, Z(s_n)` at locations :math:`s_i`; targets
    :math:`s_{n+1}, \dots, s_{n+m}`. The field is second-order stationary and isotropic
    with covariance :math:`C(h) = c_1 \rho(h/a) + c_0 1\{h = 0\}` from the variogram ``vgm`` of
    ``vgfit()`` (nugget :math:`c_0`, partial sill :math:`c_1`, range :math:`a`):
    :math:`\rho(r) = e^{-r}` (exponential), :math:`1 - 1.5 r + 0.5 r^3` for :math:`r < 1` and 0
    beyond (spherical), :math:`e^{-r^2}` (Gaussian). The nugget is put on the diagonal
    only (a measurement error or micro-scale term attached to each listed point).

    **Estimator**

    Let :math:`K` be the covariance of all :math:`N = n + m` points and :math:`K = R^\top R`
    its Cholesky factorisation. An unconditional draw is :math:`S = R^\top e`,
    :math:`e \sim N(0, I_N)` (sec. 7.1). With :math:`p(s_0; W)` the kriging predictor of
    :math:`W(s_0)` from :math:`W(s_1), \dots, W(s_n)`, the conditional draw is (eq. 7.1)

    .. math::

       Z_c(s_0) = p(s_0; Z) + S(s_0) - p(s_0; S_n).

    Simple kriging (``krig = "simple"``, known mean :math:`\mu`):
    :math:`p(s_0; Z) = \mu + \lambda^\top (Z - \mu 1)` with :math:`C_n \lambda = c_0` (and
    :math:`p(s_0; S_n) = \lambda^\top S_n` for the zero-mean draw); then the draws have
    exactly the conditional distribution of the field given the data, mean
    :math:`p(s_0; Z)` and variance :math:`\sigma^2 - \lambda^\top c`,
    :math:`\sigma^2 = c_0 + c_1`. Ordinary kriging (``krig = "ordinary"``, unknown constant
    mean): :math:`[C_n\ 1; 1^\top\ 0][\lambda; \mu_L] = [c; 1]`, :math:`p = \lambda^\top Z`,
    kriging variance :math:`\sigma^2 - \lambda^\top c - \mu_L`; the draws then also carry
    the uncertainty of the mean. ``pred`` and ``var`` are the kriging predictor and
    variance at the targets; the mean and variance of the draws approach them as
    ``nsim`` grows.

    **Algorithm**

    One Cholesky factorisation (:math:`O(N^3)`, :math:`N \le 4000`), one LU solve of the
    kriging system for all targets, then per draw :math:`N` normal deviates drawn as
    R's ``rnorm()`` draws them after ``set.seed(seed)``, and :math:`O(N^2 + nm)`. The
    draws are reproducible across languages for a given seed.

    **Assumptions and failure cases**

    Gaussianity, stationarity and a known covariance: the variogram is taken as true,
    so its estimation uncertainty is not in the draws (a Bayesian treatment would add
    it). A target at a data location, or two coincident data, with ``nugget = 0`` make
    the joint covariance :math:`K` singular, and the call is refused ("coincident
    points make the covariance matrix singular: they need a nugget"); with a nugget the
    draw at a data location does not reproduce the datum. Sequential Gaussian
    simulation, simulated annealing and non-Gaussian (e.g. indicator) simulation are
    not done.

    **Relation to other software**

    Same conditioning as ``gstat::krige(..., nsim =)`` with a fixed variogram (which uses
    sequential simulation, so draws differ but their distribution agrees).

    **References**

    Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for Spatial Data
    Analysis*, sec. 7.1-7.2, pp. 405-409. Chapman & Hall/CRC, Boca Raton. ISBN
    978-1-58488-322-7.

    Journel, A. G. and Huijbregts, C. J. (1978). *Mining Geostatistics*. Academic
    Press, London.

    .. rdoc end

    Examples
    --------
    >>> r = grfsim(x=[0, 1, 0, 1], y=[0, 0, 1, 1], v=[1, 2, 2, 3], ax=[0.5], ay=[0.5],
    ...            model="exponential", nugget=0.1, psill=1, range=1, nsim=2)
    >>> list(r)
    ['sim', 'pred', 'var', 'krig', 'nsim', 'at']
    """
    return jcall("grfsim", x=x, y=y, v=v, ax=ax, ay=ay, model=model, nugget=nugget, psill=psill,
                 range=range, krig=krig, mean=mean, nsim=nsim, seed=seed)


def mgwreg(y: Any, x: Any, u: Any, v: Any, bw: Any = None, nmin: Any = 10, tol: Any = 1e-5,
           maxit: Any = 200, nm: Any = None) -> Any:
    r"""Multiscale geographically weighted regression.

    The arguments and the result are those of R's ``mgwreg()``, except that
    ``x`` is passed as given (add the column of ones yourself: R's
    ``cons=TRUE``) and ``nm`` names its columns (``x1``, ``x2``, ... when
    not given) in ``bw`` and ``enp``.


    .. rdoc begin

    Parameters
    ----------
    y
        The response: finite numbers.
    x
        The covariates: a numeric matrix or data frame, one row per value of ``y``.
    u
        The planar coordinates of the observations.
    v
        The planar coordinates of the observations.
    bw
        ``NULL`` to search, or one whole number of neighbours per column (intercept
        first).
    nmin
        The smallest number of neighbours searched. Default 10.
    tol
        The convergence tolerance and the most rounds of each backfitting run: ``1e-5``
        and 200 by default.
    maxit
        The convergence tolerance and the most rounds of each backfitting run: ``1e-5``
        and 200 by default.

    Returns
    -------
    A list of class ``mgwreg``: ``coef``, ``se`` (matrices, one row per observation and
    one column per covariate), ``bw``, ``enp`` (named by covariate), ``fitted``,
    ``resid``, ``trs``, ``sigma2``, ``rss``, ``r2``, ``aicc``, ``iter`` (rounds of the
    two runs), ``conv``, and ``u``, ``v`` (the coordinates, for the map).

    ``plot()``: what ``ptmap()`` returns, invisibly.

    .. rdoc end

    Notes
    -----
    Backfitting with one adaptive bisquare bandwidth per covariate, chosen by
    golden-section search on the AICc of the univariate fit
    :math:`\hat\beta_j(i) = \sum_k w_{ik}x_{kj}r_k / \sum_k w_{ik}x_{kj}^2`;
    then the operators :math:`C_j \leftarrow A_j(I - S + R_j)` give
    :math:`\mathrm{tr}(S)`, :math:`\mathrm{ENP}_j` and
    :math:`\mathrm{se} = \hat\sigma\sqrt{\sum_k C_j[i,k]^2}`.
    References: Fotheringham, Yang and Kang (2017); Yu et al. (2020).


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Observations :math:`i = 1, \dots, n` at planar locations :math:`(u_i, v_i)` with
    response :math:`y_i` and covariates :math:`x_{ij}`, :math:`j = 1, \dots, p` (the first
    a column of ones with ``cons = TRUE``). The model is

    .. math::

       y_i = \sum_{j=1}^p \beta_{j}(u_i, v_i)\, x_{ij} + \varepsilon_i, \qquad \varepsilon_i \sim (0, \sigma^2)\ \text{independent},

    each surface :math:`\beta_j` smooth at its own scale. The kernel is the adaptive
    bisquare with :math:`b_j` nearest neighbours (the point itself included): with
    :math:`d_{i(b)}` the distance from :math:`i` to its :math:`b`-th nearest point,
    :math:`w_{ik} = (1 - (d_{ik}/d_{i(b)})^2)^2` for :math:`d_{ik} < d_{i(b)}` and 0
    otherwise.

    **Estimator**

    Backfitting (Fotheringham, Yang and Kang 2017): from the least-squares fit, for
    each :math:`j` in turn the partial residual :math:`r^{(j)} = y - \sum_{k \ne j} f_k`
    (:math:`f_k = x_k \circ \hat\beta_k`) is smoothed by the univariate GWR

    .. math::

       \hat\beta_j(i) = \frac{\sum_k w_{ik} x_{kj} r^{(j)}_k}{\sum_k w_{ik} x_{kj}^2},

    with :math:`b_j` chosen (unless ``bw`` is given) by a golden-section search over
    whole numbers in :math:`[n_{\min}, n]` minimising the AICc of that univariate fit,
    until the score of change
    :math:`\sqrt{\sum_j \lVert f_j^{new} - f_j^{old} \rVert^2 / \lVert \sum_j f_j^{new} \rVert^2}`
    is below ``tol``. With these bandwidths fixed the backfitting is run again from the
    least-squares fit tracking the operators :math:`C_j` with :math:`\hat\beta_j = C_j y`:
    :math:`C_j \leftarrow A_j (I - S + R_j)`, :math:`R_j = \mathrm{diag}(x_j) C_j`,
    :math:`S = \sum_j R_j`, :math:`A_j` the univariate smoother (Yu et al. 2020); ``coef``
    is :math:`C_j y` from this second run.

    **Variance and criteria**

    :math:`\mathrm{tr}(S)` is the effective number of parameters,
    :math:`\mathrm{ENP}_j = \mathrm{tr}(R_j)` that of covariate :math:`j`;
    :math:`\hat\sigma^2 = RSS / (n - \mathrm{tr}(S))`;
    :math:`\mathrm{se}(\hat\beta_j(i)) = \hat\sigma \sqrt{\sum_k C_j[i,k]^2}` (the
    bandwidths taken as fixed);

    .. math::

       AICc = n \log(RSS/n) + n \log(2\pi) + n \frac{n + \mathrm{tr}(S)}{n - 2 - \mathrm{tr}(S)}.

    The local t values ``coef / se`` are many correlated tests: Yu et al. (2020) suggest
    the level :math:`\alpha p / \mathrm{ENP}_j` for covariate :math:`j` (not applied
    here).

    **Algorithm**

    Distances are sorted once per point (:math:`O(n^2 \log n)`); a univariate fit costs
    :math:`O(n b)`, a search about 20 fits; the tracking run :math:`O(p n^2 b)` per round
    and :math:`p n^2` doubles of memory, so :math:`n` is capped near a few thousand.
    ``conv`` is ``FALSE`` when either run stops at ``maxit``.

    **Assumptions and failure cases**

    The bandwidths are estimated, but the standard errors treat them as known. The
    search finds a local minimum of the AICc. Rescaling a covariate rescales its
    coefficients and leaves the fit and its bandwidth unchanged. Collinear columns, and
    a covariate that is 0 in a whole neighbourhood, are refused. Missing values are
    refused. No Gaussian or fixed-distance kernel; planar coordinates only.

    **Relation to other software**

    Same model, kernel and criterion as ``mgwr`` (Python, Oshan et al. 2019) with
    ``fixed = False``, ``kernel = "bisquare"``, ``criterion = "AICc"``, ``init`` the
    least-squares fit and unstandardised variables (mgwr's examples standardise them
    first), and as ``GWmodel::gwr.multiscale()`` with adaptive bisquare kernels.

    **References**

    Fotheringham, A. S., Yang, W. and Kang, W. (2017). Multiscale geographically
    weighted regression (MGWR). *Annals of the American Association of Geographers*,
    107(6), 1247-1265. `https://doi.org/10.1080/24694452.2017.1352480
    <https://doi.org/10.1080/24694452.2017.1352480>`__

    Yu, H., Fotheringham, A. S., Li, Z., Oshan, T., Kang, W. and Wolf, L. J. (2020).
    Inference in multiscale geographically weighted regression. *Geographical
    Analysis*, 52(1), 87-106. `https://doi.org/10.1111/gean.12189
    <https://doi.org/10.1111/gean.12189>`__

    Oshan, T. M., Li, Z., Kang, W., Wolf, L. J. and Fotheringham, A. S. (2019). mgwr: a
    Python implementation of multiscale geographically weighted regression. *ISPRS
    International Journal of Geo-Information*, 8(6), 269.
    `https://doi.org/10.3390/ijgi8060269 <https://doi.org/10.3390/ijgi8060269>`__

    .. rdoc end

    Examples
    --------
    >>> r = mgwreg(y=[1, 2, 3, 2, 4, 3, 5, 4], x=[[1, 0], [1, 1], [1, 2], [1, 1], [1, 3], [1, 2],
    ...            [1, 4], [1, 3]], u=[0, 1, 2, 3, 4, 5, 6, 7], v=[0, 1, 0, 1, 0, 1, 0, 1], bw=[8, 8])
    >>> sorted(r)[:3]
    ['aicc', 'bw', 'coef']
    """
    return jcall("mgwreg", y=y, x=x, u=u, v=v, bw=bw, nmin=nmin, tol=tol, maxit=maxit, nm=nm)


def plncar(y: Any, x: Any, w: Any, e: Any = None, nsamp: Any = 2000, burn: Any = 1000, thin: Any = 1,
           seed: Any = 42, a0: Any = 1, b0: Any = 0.01, level: Any = 0.95, nm: Any = None) -> Any:
    r"""Poisson-lognormal regression with an intrinsic CAR area effect by MCMC.

    The arguments are those of R's ``plncar()``, except that ``x`` must
    include the intercept column (all 1) first, ``w`` is the symmetric
    binary neighbour matrix and ``nm`` names the columns of ``x`` (the
    ``term`` of ``coef``; ``x1``, ``x2``, ... when not given).


    .. rdoc begin

    Parameters
    ----------
    y
        The counts: whole numbers from 0, one per area.
    x
        ``NULL`` or the covariates: a numeric matrix or data frame, one row per area.
    w
        The neighbours: a symmetric ``n x n`` matrix (nonzero for neighbours), an
        ``spwt()`` list or an spdep ``listw`` object.
    e
        ``NULL`` or the exposures: positive numbers, one per area.
    nsamp
        Draws kept, sweeps discarded first, and the thinning: 2000, 1000 and 1 by
        default.
    burn
        Draws kept, sweeps discarded first, and the thinning: 2000, 1000 and 1 by
        default.
    thin
        Draws kept, sweeps discarded first, and the thinning: 2000, 1000 and 1 by
        default.
    seed
        The seed of the chain. Default 42.
    a0
        The shape and rate of the gamma priors of the precisions: 1 and 0.01 by
        default.
    b0
        The shape and rate of the gamma priors of the precisions: 1 and 0.01 by
        default.
    level
        The level of the posterior intervals. Default 0.95.

    Returns
    -------
    A list of class ``plncar``: ``coef`` (a data frame: ``term``, ``mean``, ``sd``,
    ``lo``, ``hi``, and ``rr = exp(mean)``), ``rr`` (the area relative risks: ``mean``,
    ``sd``, ``lo``, ``hi``), ``tau`` (the two precisions), ``draws`` (the kept draws of
    the coefficients), ``dic`` (``dic``, ``pd``, ``dbar``), ``acc`` (acceptance rates
    of the coefficients, the lognormal and the CAR effects), ``nsamp``.

    .. rdoc end

    Notes
    -----
    :math:`y_i \sim \mathrm{Poisson}(E_i\mu_i)`,
    :math:`\log\mu_i = x_i^\top\beta + \phi_i + \varepsilon_i`,
    :math:`\varepsilon_i \sim N(0, 1/\tau_\varepsilon)`, :math:`\phi` intrinsic
    CAR with precision :math:`\tau_\phi`; Metropolis steps for
    :math:`\beta, \varepsilon, \phi`, conjugate gamma draws for the
    precisions. References: Besag, York and Mollie (1991); Levine (2015),
    CrimeStat IV, ch. 17-19.


    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Areas :math:`i = 1, \dots, n` with counts :math:`y_i`, exposures :math:`E_i > 0`
    (population, traffic; 1 without ``e``), covariates :math:`x_i` (first an intercept)
    and neighbours :math:`\partial i`, :math:`m_i = |\partial i|`, from the symmetric
    binary weights ``w``. The model is

    .. math::

       y_i \mid \mu_i \sim \mathrm{Poisson}(E_i \mu_i), \quad \log\mu_i = x_i^\top\beta + \phi_i + \varepsilon_i, \quad \varepsilon_i \sim N(0, \tau_\varepsilon^{-1}),

    .. math::

       \phi_i \mid \phi_{-i} \sim N\Big(\frac{1}{m_i}\sum_{k \in \partial i}\phi_k,\ \frac{1}{\tau_\phi m_i}\Big)

    (the intrinsic CAR of Besag, York and Mollie 1991, identified by
    :math:`\sum_i \phi_i = 0`), flat priors on :math:`\beta` and
    :math:`\tau_\varepsilon, \tau_\phi \sim \mathrm{Gamma}(a_0, b_0)`. ``rr`` summarises
    the area relative risk :math:`e^{\phi_i + \varepsilon_i}` and ``coef`` :math:`\beta`;
    :math:`e^{\beta_j}` is the rate ratio of a unit of covariate :math:`j`.

    **Algorithm**

    Each sweep: a random-walk Metropolis step for each :math:`\beta_j`; for each area a
    random-walk Metropolis step for :math:`\varepsilon_i` and one for :math:`\phi_i`
    given its neighbours; :math:`\phi` centred (its mean moved into the intercept,
    leaving every :math:`\mu_i` unchanged); then the conjugate draws
    :math:`\tau_\varepsilon \sim \mathrm{Gamma}(a_0 + n/2, b_0 + \sum \varepsilon_i^2/2)` and
    :math:`\tau_\phi \sim \mathrm{Gamma}(a_0 + (n-1)/2, b_0 + \sum_{i \sim k} (\phi_i - \phi_k)^2/2)`.
    Starting values: :math:`\beta_0 = \log((\sum y + 0.5)/\sum E)`, all else 0, precisions 1.
    During the burn-in the proposal scales are multiplied by 1.2 or 0.83 every 50
    sweeps towards an acceptance of 0.44; after it they are fixed. ``nsamp`` draws are
    kept, one every ``thin`` sweeps; summaries are the posterior mean, standard
    deviation and the equal-tailed interval of level ``level`` (quantiles of type 7).
    ``dic`` holds DIC :math:`= \bar D + p_D`, :math:`p_D = \bar D - D(\bar\eta)` and
    :math:`\bar D`, with :math:`D = -2 \log p(y \mid \eta)` (Spiegelhalter et al. 2002).
    Random numbers are R's for ``seed``, so a run is reproducible across languages.
    :math:`O(n p + \sum_i m_i)` per sweep.

    **Assumptions and failure cases**

    The chain is not checked for convergence here: inspect ``draws`` (trace, several
    seeds) and the acceptance rates ``acc``. The intrinsic CAR needs a connected
    neighbour graph with no isolated area (refused otherwise); the result depends on
    the priors of the precisions when areas are few. The full-Bayes before-after
    evaluation of Lord et al. (ch. 9) is not done: fit the model to the before period
    and compare the predicted with the observed after counts. No proper CAR, no Leroux
    or BYM2 parameterisation (see ``bym2sc()`` for the BYM2 scaling).

    **Relation to other software**

    The model of ``CARBayes::S.CARbym()`` (which uses the same ICAR, with inverse-gamma
    priors on the variances and other proposal schemes): the posteriors agree up to
    Monte Carlo error.

    **References**

    Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the Analysis of
    Crime Incident Locations*, NCJ 242960 (program version 4.02), ch. 17 and 19. Ned
    Levine & Associates, Houston, and the National Institute of Justice, Washington,
    DC.

    Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety Analytics and
    Modeling*, ch. 7 and 9. Elsevier, Amsterdam.

    Besag, J., York, J. and Mollie, A. (1991). Bayesian image restoration, with two
    applications in spatial statistics. *Annals of the Institute of Statistical
    Mathematics*, 43(1), 1-20. `https://doi.org/10.1007/BF00116466
    <https://doi.org/10.1007/BF00116466>`__

    Spiegelhalter, D. J., Best, N. G., Carlin, B. P. and van der Linde, A. (2002).
    Bayesian measures of model complexity and fit. *Journal of the Royal Statistical
    Society, Series B*, 64(4), 583-639. `https://doi.org/10.1111/1467-9868.00353
    <https://doi.org/10.1111/1467-9868.00353>`__

    .. rdoc end

    Examples
    --------
    >>> r = plncar(y=[3, 5, 4, 8], x=[[1], [1], [1], [1]],
    ...            w=[[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], nsamp=20, burn=20)
    >>> sorted(r)[:3]
    ['acc', 'coef', 'dic']
    """
    return jcall("plncar", y=y, x=x, w=w, e=e, nsamp=nsamp, burn=burn, thin=thin, seed=seed, a0=a0,
                 b0=b0, level=level, nm=nm)
