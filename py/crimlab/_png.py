# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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
            theta: Any = None, phi: Any = None, shade: Any = None,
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
              terms=terms, stack=stack, by=by, term=term, theta=theta, phi=phi,
              shade=shade, scale=scale, dpi=dpi, file=file)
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


    .. rdoc begin

    Parameters
    ----------
    svg
        An SVG document: one string holding it, or the path of an ``.svg`` file.
    scale
        Image pixels per SVG pixel: one number from 0.25 to 16 (2 by default, so that
        text and thin lines are sharp).
    dpi
        ``NULL`` (:math:`96 s`) or the dots per inch the image states: one number from 1
        to 100000.
    file
        ``NULL`` (the default: the image is returned) or the path of the PNG file to
        write.

    Returns
    -------
    Without ``file``, the PNG file as a raw vector with the attribute ``size``, its
    width and height in pixels; with ``file``, the path, invisibly, after the file is
    written.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    **Setting and notation**

    The document has width :math:`W` and height :math:`H` in SVG pixels (its ``width``
    and ``height``, else its ``viewBox``). The image has :math:`w = \mathrm{round}(sW)`
    by :math:`h = \mathrm{round}(sH)` pixels for the scale :math:`s`; its pHYs chunk
    states :math:`d` dots per inch (:math:`d = 96 s` by default, so that the image prints
    at the nominal size of the SVG, an SVG pixel being 1/96 inch), stored as
    :math:`\mathrm{round}(d / 0.0254)` pixels per metre. Pixel :math:`(i, j)` is the unit
    square :math:`[i, i + 1) \times [j, j + 1)` of the device, rows counted from the top.

    **Coverage and compositing**

    A filled shape :math:`P` covers pixel :math:`(i, j)` with

    .. math::

       c_{ij} = \frac{1}{16} \sum_{k=0}^{15} \left| \{x \in [i, i + 1) : (x, j + (k + 1/2)/16) \in P\} \right|,

    the area of :math:`P` in the pixel, measured exactly along 16 horizontal lines. A
    point is in :math:`P` when its winding number is not 0 (``fill-rule`` nonzero, the
    default) or is odd (evenodd). Vertices are first rounded to 1/256 pixel and the
    sums are integers, so the image is the same on every platform. With the paint's
    opacity :math:`o`, the source alpha :math:`a_s = o\,c_{ij}` is put over the pixel
    (the "over" operator of Porter and Duff, straight alpha):

    .. math::

       a = a_s + a_d (1 - a_s), \qquad C = \frac{C_s a_s + C_d a_d (1 - a_s)}{a},

    for each colour channel :math:`C`, in 8 bits, rounded. A stroke of width
    :math:`\omega` is the fill (non-zero rule) of its outline: a rectangle of width
    :math:`\omega` about each segment, a piece at each join (a disc of radius
    :math:`\omega/2` for round joins; the miter wedge while the miter length is at most
    ``stroke-miterlimit`` times :math:`\omega`, else the bevel) and at each end (butt,
    round or square caps), after a dash pattern has cut the line. Text is drawn in a
    stroke font of the package's own: centre lines of ASCII 32 to 126, Latin-1 (U+00A0
    to U+00FF), Latin Extended-A (U+0100 to U+017F), the Greek alphabet (U+0391 to
    U+03C9), spaces, dashes, typographic quotes, bullet, ellipsis, per mille, euro,
    arrows, superscript and subscript digits and the common mathematical signs, stroked
    with round ends at width :math:`0.08\,f` for the font size :math:`f`
    (:math:`0.13\,f` bold, each glyph then :math:`0.05\,f` wider), cap height
    :math:`10 f / 14`. An accented letter is its base letter with a mark, at the base's
    width ("e" with an acute accent sets as wide as "e"); any other character, and each
    ill-formed UTF-8 sequence (Unicode's maximal subparts: overlong forms, surrogates,
    values over U+10FFFF, truncated tails), is an open box.

    **Algorithm**

    The document is read as XML (comments, processing instructions and entities
    handled) and drawn element by element in document order: the fill, then the stroke.
    The PNG has 8-bit RGB pixels when every pixel is opaque, RGBA otherwise; each row
    takes the filter (None, Sub, Up, Paeth) of least :math:`\sum |b|` over its filtered
    bytes read as signed; the zlib stream is one DEFLATE block of fixed Huffman codes
    with greedy LZ77 matches (3 to 258 bytes, up to 32768 back, hash chains searched 64
    deep), closed by its Adler-32; every chunk has its CRC-32. Cost :math:`O(16\,h\,e)`
    for a shape of :math:`e` edges over :math:`h` rows, plus :math:`O(64\,wh)` to
    compress.

    **What is read, and what is not**

    Elements ``svg``, ``g``, ``a``, ``clipPath`` (of ``rect``\ s: their bounding box),
    ``rect``, ``circle``, ``ellipse``, ``line``, ``polyline``, ``polygon``, ``path``
    (commands M, L, H, V, Z and their relative forms) and ``text`` (with ``tspan``
    content), with the attributes ``fill``, ``stroke``, ``fill-opacity``,
    ``stroke-opacity``, ``opacity``, ``fill-rule``, ``stroke-width``,
    ``stroke-dasharray``, ``stroke-dashoffset``, ``stroke-linecap``,
    ``stroke-linejoin``, ``stroke-miterlimit``, ``font-size``, ``font-weight``,
    ``text-anchor``, ``transform``, ``clip-path``, also inside ``style``; colours
    ``#rgb``, ``#rrggbb``, ``none``, ``black``, ``white``, ``grey``; ``<style>`` sheets
    of rules whose selectors are ``*``, an element name or ``.class`` (and lists of
    them), applied to the elements after the sheet by CSS specificity (attributes,
    ``*``, names, classes, then ``style``). Not read: curves (C, Q, S, T, A: the path
    ends there), gradients, patterns, masks, filters, images, other CSS selectors and
    @-rules (a dark-scheme ``@media`` block: the light scheme is drawn), fonts (every
    font family is the stroke font), group opacity as a layer (it multiplies the
    opacity of each element), kerning. The result is therefore close to, not identical
    with, what a browser draws with its fonts: lines, areas, points and colours match;
    text has the same place, anchor, size and rotation in another typeface. An
    unreadable attribute is left at its default, as SVG asks.

    **References**

    Porter, T. and Duff, T. (1984). Compositing digital images. *Computer Graphics*
    18(3), 253-259. `https://doi.org/10.1145/964965.808606
    <https://doi.org/10.1145/964965.808606>`__

    Deutsch, P. and Gailly, J.-L. (1996). *ZLIB Compressed Data Format Specification
    version 3.3*. RFC 1950. `https://doi.org/10.17487/RFC1950
    <https://doi.org/10.17487/RFC1950>`__

    Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification version 1.3*. RFC 1951. `https://doi.org/10.17487/RFC1951 <https://doi.org/10.17487/RFC1951>`__

    Boutell, T. et al. (1997). *PNG (Portable Network Graphics) Specification, Version
    1.0*. RFC 2083. `https://doi.org/10.17487/RFC2083
    <https://doi.org/10.17487/RFC2083>`__

    .. rdoc end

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
