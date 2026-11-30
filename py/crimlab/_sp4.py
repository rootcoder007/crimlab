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
