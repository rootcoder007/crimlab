# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The random-intercept model, the crime-scheme lookup and two small map
helpers through clab_jrun(): ``hlmfit()`` (cli/jhlm.inc), ``crimesch()``
(cli/jcrimesch.inc), ``ptwkt()`` (cli/jptwkt.inc) and ``svgmap()``
(cli/jsvgmap.inc), with the arguments of the command line's table."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def hlmfit(y: Any, x: Any, grp: Any, reml: Any = True, xn: Any = None) -> Any:
    r"""Linear mixed model with a random intercept.

    R's ``hlmfit()`` takes a formula; here the model is given as the
    command line takes it: ``y`` the response, ``x`` the fixed-effect
    design as a list of rows (one number per column, a column of ones for
    the intercept), ``grp`` the group of each row and ``xn`` the names of
    the columns of ``x``. The fit, its checks and its messages are those
    of the R package (src/hlm.cpp).

    .. rdoc begin

    Returns
    -------
    A list of class ``hlmfit`` with ``coefficients``, ``se``, ``sigma_b``, ``sigma_e``,
    ``logLik``, ``n``, ``ngroups`` and ``REML``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The variance components are profiled: for each value of the ratio
    ``sigma_b^2 / sigma_e^2`` the fixed effects are generalised least squares and the
    residual variance has a closed form, so the likelihood is a function of one
    variable and is maximised directly.

    .. rdoc end

    """
    return jcall("hlmfit", y=y, x=x, grp=grp, reml=reml, xn=xn)


def crimesch(d: Any) -> Any:
    r"""The crime-scheme lookup of R's ``crimesch()``: ``d`` a data frame
    (a dict of columns).

    .. rdoc begin

    Parameters
    ----------
    d
        A data frame with the eleven columns above. Further columns are allowed and are
        carried through unchanged.

    Returns
    -------
    A data frame with one row per offence and these columns, in this order:

    - ``uid``, character: the source's identifier of the offence.
    - ``date``, ``Date``: ``date_single``, or the date ``year``, ``month`` and ``day`` name, or ``NA``.
    - ``year``, ``month``, ``day``, integer.
    - ``offence_against``, ``offence_group``, ``offence_code``, ``location_type``, character.
    - ``longitude``, ``latitude``, numeric, ``NA`` where the source has none.
    - ``geometry``, character: WKT ``POINT`` from ``ptwkt()``, ``NA`` where a coordinate is missing.

    The columns of ``d`` not named above follow these, unchanged.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    The eleven columns are ``uid``, ``year``, ``month``, ``day``, ``date_single``,
    ``offence_against``, ``offence_group``, ``offence_code``, ``location_type``,
    ``longitude`` and ``latitude``, in that order. They are Matt Ashby's, from the
    ``crimedata`` package (MIT licensed); crimlab takes the names and gives him the
    credit, and nothing else: it neither imports nor suggests that package, and no code
    here calls it.

    A column of the eleven that is absent is an error naming it, and every absent
    column is named at once, before anything is converted: a table of eight, or of
    eleven other columns under familiar names, is refused rather than filled in with a
    guess. So is a column that does not hold what its name says, such as a longitude of
    ``"north"``.

    The date is ``date_single`` wherever that column gives one, and otherwise the date
    the ``year``, ``month`` and ``day`` columns name together; a row with neither gives
    ``NA``, not a guess at the year's first of January. Both forms are in the source
    because a table merged from several publishers has both: one agency records a
    single date, another only the three parts.

    .. rdoc end

    """
    return jcall("crimesch", d=d)


def ptwkt(lon: Any, lat: Any) -> Any:
    r"""Points as well-known text, as R's ``ptwkt()``.

    .. rdoc begin

    Parameters
    ----------
    lon
        Longitude, numeric.
    lat
        Latitude, numeric, the same length as ``lon``.

    Returns
    -------
    A character vector of WKT ``POINT`` strings, ``NA`` where a coordinate is missing.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    ``d$geometry <- ptwkt(d$longitude, d$latitude) ``

    A row with a missing coordinate gives ``NA`` rather than a point at an origin that
    does not exist. The numbers are written in plain decimal, never in exponent form,
    at the shortest precision that reads back as the same number, and each coordinate
    is written on its own, so a latitude of 40.8 stays 40.8 beside a 40.81 rather than
    being padded to a common width.

    .. rdoc end

    """
    return jcall("ptwkt", lon=lon, lat=lat)


def svgmap(lon: Any, lat: Any, title: Any = None, radius: Any = None) -> Any:
    r"""A map of points as SVG, as R's ``svgmap()``.

    .. rdoc begin

    Parameters
    ----------
    title
        The page title.
    radius
        Radius of each point in pixels.

    Returns
    -------
    The path written, invisibly, or the HTML when ``file`` is ``NULL``.

    .. rdoc end

    """
    return jcall("svgmap", lon=lon, lat=lat, title=title, radius=radius)
