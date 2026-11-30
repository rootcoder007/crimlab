# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""``plotpng()``, ``svgpng()``: the plots of :func:`plotsvg`, and SVG text
such as ``Tip.svg()`` and ``Ece.svg()`` give, as PNG images, drawn by the
library's own rasteriser (src/svgr.cpp, src/rast.cpp), stroke font and PNG
writer through clab_jrun() (cli/jpng.inc)."""

from __future__ import annotations

import base64
from typing import Any

from ._util import jcall


def plotpng(plot: Any, args: Any, main: Any = None, xlab: Any = None,
            ylab: Any = None, palette: Any = None, grid: Any = None,
            width: Any = None, height: Any = None, type: Any = None,
            what: Any = None, units: Any = None, terms: Any = None,
            stack: Any = None, by: Any = None, term: Any = None,
            scale: Any = None, dpi: Any = None, file: Any = None) -> Any:
    r"""A plot of the package drawn as a PNG image.

    The arguments of :func:`plotsvg` (``plot``, ``args`` and the drawing
    options; ``width`` and ``height`` are the SVG size in pixels), and
    ``scale``, image pixels per SVG pixel (0.25 to 16, 2 by default),
    ``dpi`` (1 to 100000, :math:`96 s` by default for the scale :math:`s`:
    the image prints at the nominal size of the SVG) and ``file``, a path
    to write the PNG to.

    Returns a dict: ``png``, the PNG file as ``bytes`` (without ``file``)
    or the path written; ``width`` and ``height`` in pixels,
    :math:`\mathrm{round}(s W)` by :math:`\mathrm{round}(s H)`; ``dpi``;
    ``bytes`` (the file's length); ``sha256`` (its digest, hex) and
    ``data``, the rows drawn, as :func:`plotsvg` returns them.

    Notes
    -----
    The SVG document of :func:`plotsvg` is drawn element by element: a
    filled shape :math:`P` covers pixel :math:`(i, j)` with

    .. math::

        c_{ij} = \frac{1}{16} \sum_{k=0}^{15}
        \left| \{x \in [i, i + 1) : (x, j + (k + 1/2)/16) \in P\} \right|,

    (non-zero or even-odd winding rule), vertices rounded to 1/256 pixel
    first so the image is the same on every platform; paint of opacity
    :math:`o` is put over the pixel with alpha :math:`a_s = o\,c_{ij}`,
    :math:`a = a_s + a_d (1 - a_s)`,
    :math:`C = (C_s a_s + C_d a_d (1 - a_s)) / a` (Porter and Duff 1984).
    Strokes are filled outlines (segment rectangles, joins, caps, dashes);
    text is a stroke font of the library's own (ASCII, Latin-1, Latin
    Extended-A, Greek, common punctuation and mathematical signs; other
    characters and ill-formed UTF-8 an open box), so the type differs
    from a browser's while places, anchors, sizes and rotation are the
    same. The PNG is RGB (RGBA when a
    pixel is not opaque), rows filtered by the least sum of absolute
    differences among None, Sub, Up and Paeth, compressed by fixed-Huffman
    DEFLATE with LZ77 matches (RFC 1950, 1951), with pHYs.

    Examples
    --------
    >>> r = plotpng("plotlrnz", {"x": [5, 1, 3, 0, 8]}, width=360, height=240)
    >>> r["png"][:8] == b"\x89PNG\r\n\x1a\n", r["width"], r["height"]
    (True, 720, 480)
    """
    r = jcall("plotpng", plot=plot, args=args, main=main, xlab=xlab,
              ylab=ylab, palette=palette, grid=grid, width=width,
              height=height, type=type, what=what, units=units,
              terms=terms, stack=stack, by=by, term=term, scale=scale,
              dpi=dpi, file=file)
    if file is None:
        r["png"] = base64.b64decode(r["png"])
    for k in ("width", "height", "bytes"):
        r[k] = int(r[k])
    return r


def svgpng(svg: Any, scale: Any = None, dpi: Any = None,
           file: Any = None) -> Any:
    r"""SVG text drawn as a PNG image.

    ``svg`` is the text of an SVG document of the subset the library reads
    (the plots of :func:`plotsvg`, the line charts of ``Tip.svg()`` and
    ``Ece.svg()``, with their ``<style>`` classes); ``scale``, ``dpi`` and
    ``file`` as for :func:`plotpng`. Returns the dict of :func:`plotpng`
    without ``data``. The drawing is that of :func:`plotpng` (see its
    Notes); a document without an ``<svg>`` root of positive size is
    refused.

    Examples
    --------
    >>> s = ('<svg xmlns="http://www.w3.org/2000/svg" width="20" '
    ...      'height="10"><style>.a{fill:#000}</style>'
    ...      '<rect class="a" width="5" height="5"/></svg>')
    >>> r = svgpng(s, scale=1)
    >>> r["png"][:8] == b"\x89PNG\r\n\x1a\n", r["width"], r["height"]
    (True, 20, 10)
    """
    r = jcall("svgpng", svg=svg, scale=scale, dpi=dpi, file=file)
    if file is None:
        r["png"] = base64.b64decode(r["png"])
    for k in ("width", "height", "bytes"):
        r[k] = int(r[k])
    return r
