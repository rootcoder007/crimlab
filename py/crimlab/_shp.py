# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Shoeprint image processing (Wiesner, Kaplan-Damary, Eltzner and Huckemann
2020, Handbook of Forensic Statistics ch. 17) through clab_jrun()
(cli/jshp.inc): the functions of R of the same names, as in ``_j``.
Images are matrices (lists of rows), row 0 at the top. Files are read on
this machine; nothing is sent anywhere."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def pnmrd(file: Any) -> Any:
    r"""Read a PGM or PPM image as a grey matrix in [0, 1].

    The arguments and the result are those of R's ``pnmrd()``: ``img``,
    ``maxval``, ``chan``.


    .. rdoc begin

    Parameters
    ----------
    file
        Path of the image file on this machine.

    Returns
    -------
    An object of class ``"pnmrd"``: ``img`` (the :math:`h \times w` grey matrix),
    ``maxval``, ``chan`` (1 grey, 3 colour).

    .. rdoc end

    Notes
    -----
    Grey :math:`I = v/M`; colour :math:`I = (0.299R + 0.587G + 0.114B)/M`
    (ITU-R BT.601), :math:`M` the maxval. P2, P3, P5, P6 only; PNG and
    other formats must be converted first. Wiesner et al. (2020), sec.
    17.7.1.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A file of width :math:`w`, height :math:`h` and maximum value :math:`M`
    (``maxval``) holds codes :math:`v` (grey) or :math:`(R, G, B)` (colour) for each
    pixel, row by row from the top. The grey value is

    .. math::

       I = v/M \quad \text{or} \quad I = (0.299 R + 0.587 G + 0.114 B)/M,

    the luma weights of ITU-R Recommendation BT.601. Row :math:`i` of the result is
    image row :math:`i` from the top, column :math:`j` image column :math:`j` from the
    left.

    **Algorithm**

    The header (magic number, width, height, maxval, with comments) is parsed; binary
    data start after the single white-space byte that follows maxval, two bytes
    big-endian per value when :math:`M > 255`. Cost :math:`O(wh)`. Gamma is not undone:
    the values are the stored codes scaled.

    **Assumptions and limits**

    The scale of the image (pixels per millimetre) is not in the file; keep it with the
    image when distances matter. Refused, in words: other formats, PBM bitmaps and PAM
    files, a bad header, a truncated file, a value above maxval. Real shoeprint images
    are case material: keep them on the examiner's machine.

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Section 17.7.1. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    .. rdoc end

    """
    return jcall("pnmrd", file=file)


def shprep(x: Any, inv: Any = None, mthd: Any = "local", blk: Any = 32, dmin: Any = 0.1,
           L: Any = None, sig: Any = 0, lap: Any = 0, ord: Any = "gl") -> Any:
    r"""Shoeprint preprocessing: inversion, contrast maps, filters.

    The arguments and the result are those of R's ``shprep()``; ``inv``
    None decides by the median against the mid-range.


    .. rdoc begin

    Parameters
    ----------
    x
        A grey image: a numeric matrix with values in :math:`[0, 1]`, or a ``pnmrd()``
        result. For ``print()`` and ``plot()``, a ``shprep`` result.
    inv
        ``NA`` (decide as above), ``TRUE`` or ``FALSE``.
    mthd
        ``"local"``, ``"global"`` or ``"none"`` (no contrast step). Default
        ``"local"``.
    blk
        Block size in pixels (local contrast). Default 32.
    dmin
        Minimal contrast :math:`d_{min}`, in :math:`(0, 1]` (default 0.1).
    L
        Interpolation length in pixels; ``NULL`` (the default) takes ``blk``.
    sig
        Standard deviation of the Gaussian filter in pixels (0: none). Default 0.
    lap
        Laplacian magnitude :math:`\lambda` (0: none). Default 0.
    ord
        ``"gl"`` (Gaussian first) or ``"lg"`` (default ``"gl"``).

    Returns
    -------
    An object of class ``"shprep"``: ``img`` (the processed image), ``orig``, ``lo``
    and ``hi`` (the maps :math:`I_-, I_+`; 0 and 1 for ``"none"``), ``inv`` (whether
    inverted), and the settings.

    .. rdoc end

    Notes
    -----
    Per block: :math:`B_+ = \min(B_{max}, 2B_{mean} - B_{min})`,
    :math:`B_- = B_{min}`, widened to :math:`d_{min}` when narrower;
    local maps :math:`I_\pm(a,b)` the Gaussian (length :math:`L`)
    weighted means of the block values; :math:`\tilde I = (I - I_-)/(I_+
    - I_-)`; Gaussian smoothing and :math:`I - \lambda\nabla^2 I`; clipped
    to [0, 1]. Wiesner et al. (2020), sec. 17.7.1.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A grey image :math:`I(x, y) \in [0, 1]`, rows :math:`x`, columns :math:`y`. Inversion:
    :math:`I \leftarrow 1 - I` (with ``inv = NA`` when the median pixel is brighter than the
    mid-range :math:`(\min I + \max I)/2`, that is when the bright pixels are the majority
    and so taken for background: a heuristic; set ``inv`` when it errs). Contrast (the
    chapter's formulas): the image is cut into square blocks of ``blk`` pixels (the
    last row and column of blocks may be smaller); for block centre :math:`(x, y)` with
    minimum, maximum and mean brightness :math:`B_{min}, B_{max}, B_{mean}`,

    .. math::

       B_+ = \min(B_{max}, 2B_{mean} - B_{min}), \quad B_- = B_{min};

    when :math:`B_+ - B_{min} < d_{min}`,

    .. math::

       B_+ \leftarrow (B_+ + B_{min} + d_{min})/2, \quad B_- \leftarrow (B_+ + B_{min} - d_{min})/2,

    shifted to :math:`[1 - d_{min}, 1]` or :math:`[0, d_{min}]` when they leave
    :math:`[0, 1]`. Local maps (Gaussian interpolation over the block centres
    :math:`(x, y)`):

    .. math::

       I_\pm(a, b) = \frac{\sum_{(x, y)} e^{-|(a, b) - (x, y)|^2/(2L^2)} B_\pm(x, y)}{\sum_{(x, y)} e^{-|(a, b) - (x, y)|^2/(2L^2)}};

    global: one block, the whole image. Then :math:`\tilde I = (I - I_-)/(I_+ - I_-)`.
    Filters: Gaussian smoothing with standard deviation ``sig`` pixels, and Laplacian
    sharpening :math:`I - \lambda \nabla^2 I` with
    :math:`\nabla^2 I(a, b) = I(a{\pm}1, b) + I(a, b{\pm}1) - 4I(a, b)` (:math:`\lambda` =
    ``lap``). The result is clipped to :math:`[0, 1]`.

    **Algorithm**

    Block statistics in one pass; interpolation over all block centres for every pixel,
    :math:`O(hw \cdot hw/\mathrm{blk}^2)`; the Gaussian filter separable with radius
    :math:`\lceil 3\sigma \rceil` and weights summing to 1; edges replicated for both
    filters. The chapter gives the Gaussian and Laplacian filters only as "generic"
    with adjustable variance and magnitude: the sharpening form above is this
    function's reading, and the "global" contrast is the chapter's block rule with one
    block.

    **Assumptions and limits**

    The chapter notes that local adjustment suits a homogeneous background with an
    unevenly bright print, and global adjustment a background of varying brightness
    (local adjustment then amplifies the background). Preprocessing changes what the
    later steps see: report the settings with any result, and expect spurious
    accidentals from noise.

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Section 17.7.1. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    Eltzner, B., Wollnik, C., Gottschlich, C., Huckemann, S. and Rehfeldt, F. (2015).
    The filament sensor for near real-time detection of cytoskeletal fiber structures.
    *PLoS ONE*, 10(5), e0126346. `https://doi.org/10.1371/journal.pone.0126346
    <https://doi.org/10.1371/journal.pone.0126346>`__

    .. rdoc end

    """
    return jcall("shprep", x=x, inv=inv, mthd=mthd, blk=blk, dmin=dmin, L=L, sig=sig, lap=lap,
                 ord=ord)


def thrbin(x: Any, mthd: Any = "li") -> Any:
    r"""Binarisation by the minimum cross entropy (Li-Lee) or Otsu threshold.

    The arguments and the result are those of R's ``thrbin()``.


    .. rdoc begin

    Parameters
    ----------
    x
        A grey image: a numeric matrix in :math:`[0, 1]`, or a ``pnmrd()`` or
        ``shprep()`` result. For ``print()`` and ``plot()``, a ``thrbin`` result.
    mthd
        ``"li"`` (minimum cross entropy, the chapter's choice) or ``"otsu"`` (default
        ``"li"``).

    Returns
    -------
    An object of class ``"thrbin"``: ``img`` (logical matrix, ``TRUE`` white), ``thr``,
    ``crit`` (the criterion for :math:`t = 2, \dots, 256`, ``NaN`` where a class is empty),
    ``mthd``.

    .. rdoc end

    Notes
    -----
    Levels :math:`i = \lfloor 255 I\rfloor + 1`; Li-Lee minimises
    :math:`-\sum_{i<t} i h_i\log\mu_1(t) - \sum_{i\ge t} i h_i\log\mu_2(t)`;
    Otsu maximises :math:`\omega_1\omega_2(\mu_1 - \mu_2)^2`; white when
    the level is at least :math:`t^*`. Wiesner et al. (2020), sec.
    17.7.1; Li and Lee (1993); Otsu (1979).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Grey values :math:`I \in [0, 1]` are put on the levels
    :math:`i = \lfloor 255 I \rfloor + 1 \in \{1, \dots, 256\}` with counts :math:`h_i`. For a
    threshold :math:`t \in \{2, \dots, 256\}` the classes are :math:`i < t` (background) and
    :math:`i \ge t` (pattern), with sizes :math:`n_1, n_2`, shares :math:`\omega_k = n_k/N`
    and mean levels :math:`\mu_1(t), \mu_2(t)`. Minimum cross entropy (the cross entropy
    between the image and its two-level version, its constant term dropped; levels
    start at 1 so the logarithms exist):

    .. math::

       \eta(t) = -\sum_{i<t} i h_i \log\mu_1(t) - \sum_{i \ge t} i h_i \log\mu_2(t), \qquad t^* = \arg\min_t \eta(t);

    Otsu: :math:`t^* = \arg\max_t \omega_1\omega_2(\mu_1 - \mu_2)^2`. Only thresholds with
    both classes non-empty; the smallest on ties. A pixel is white when its level is at
    least :math:`t^*`, that is when :math:`I \ge (t^* - 1)/255` (``thr``).

    **Algorithm**

    The 256-bin histogram and its cumulative sums, every threshold in turn:
    :math:`O(N + 256)`. Exhaustive search, not the iterative scheme of later papers, so
    the global optimum on the levels is found.

    **Assumptions and limits**

    One threshold for the whole image assumes the pattern and background have separable
    grey levels after preprocessing (``shprep()``); uneven lighting left in the image
    becomes false pattern or false background, and so false candidate accidentals.
    Quantisation to 256 levels is applied to 16-bit images too.

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Section 17.7.1. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    Li, C. H. and Lee, C. K. (1993). Minimum cross entropy thresholding. *Pattern
    Recognition*, 26(4), 617-625. `https://doi.org/10.1016/0031-3203(93)90115-D
    <https://doi.org/10.1016/0031-3203(93)90115-D>`__

    Otsu, N. (1979). A threshold selection method from gray-level histograms. *IEEE
    Transactions on Systems, Man, and Cybernetics*, 9(1), 62-66.
    `https://doi.org/10.1109/TSMC.1979.4310076
    <https://doi.org/10.1109/TSMC.1979.4310076>`__

    .. rdoc end

    """
    return jcall("thrbin", x=x, mthd=mthd)


def cclab(x: Any, conn: Any = 8) -> Any:
    r"""Connected regions of a binary image with size, centroid, hull, solidity.

    The arguments and the result are those of R's ``cclab()`` (``reg`` a
    dict of columns).


    .. rdoc begin

    Parameters
    ----------
    x
        A binary image: a logical or 0/1 matrix, or a ``thrbin()`` result.
    conn
        4 or 8 (default), the adjacency.

    Returns
    -------
    An object of class ``"cclab"``: ``lab`` (integer matrix, 0 black, region numbers
    otherwise), ``reg`` (a data frame of ``id``, ``area``, ``row``, ``col`` (centroid,
    1-based), ``rmin``, ``rmax``, ``cmin``, ``cmax``, ``hull``, ``solid``), ``conn``.

    .. rdoc end

    Notes
    -----
    Regions are maximal sets of white pixels joined through 4- or
    8-neighbours, numbered by their first pixel in column-major order;
    solidity :math:`|R|/A_H`, :math:`A_H` the area of the convex hull of
    the region's unit squares. Wiesner et al. (2020), sec. 17.7.2.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Pixels :math:`(r, c)`, rows from the top, columns from the left. Two white pixels
    are adjacent when they share a side (``conn = 4``) or a side or a corner
    (``conn = 8``); a region is a maximal set of white pixels joined by chains of
    adjacent white pixels. For region :math:`R` of :math:`|R|` pixels: centroid
    :math:`(\bar r, \bar c) = |R|^{-1} \sum_{(r, c) \in R} (r, c)`; the convex hull :math:`H` of
    the union of its unit pixel squares, of area :math:`A_H`; solidity
    :math:`|R|/A_H \in (0, 1]`, 1 for a filled rectangle, small for an irregular or ragged
    region (the chapter's candidates for wear are "irregularly shaped" regions).

    **Algorithm**

    Depth-first flood fill from each unlabelled white pixel in column-major order (so
    regions are numbered by their first pixel in that order), :math:`O(hw)`; the hull
    by Andrew's monotone chain over the corners of the leftmost and rightmost square of
    each row of the region, which have the same hull as all the squares.

    **Assumptions and limits**

    Regions are only as good as the binary image: noise makes small regions, touching
    elements merge. Element shapes (polygons, ellipses, lines: BoofCV and the Line
    Sensor in the chapter) are not fitted here; ``shacc()`` compares each region with
    its hull or moment ellipse.

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Section 17.7.2. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    .. rdoc end

    """
    return jcall("cclab", x=x, conn=conn)


def rgsl(x: Any, h: Any = None) -> Any:
    r"""Single-linkage clusters of the regions of a binary image.

    The arguments and the result are those of R's ``rgsl()`` for a binary
    image ``x`` (8-adjacency); ``mst`` a matrix (from, to, dist) and
    ``clus`` without ``nreg``.


    .. rdoc begin

    Parameters
    ----------
    x
        A ``cclab()`` result, or a binary image (then labelled with 8-adjacency).
    h
        ``NULL`` for the largest-gap cut, or a cut height in pixels.

    Returns
    -------
    An object of class ``"rgsl"``: ``memb`` (cluster of each region), ``mst`` (data
    frame ``from``, ``to``, ``dist``), ``h`` (the cut used), ``clus`` (data frame per
    cluster: ``id``, ``nreg``, and the ``cclab()`` statistics of the union of its
    regions, ``hull`` its convex hull area), ``lab``.

    .. rdoc end

    Notes
    -----
    Region distance: the least distance between pixel centres; minimum
    spanning tree by Prim; cut :math:`h^*` at the middle of the largest
    gap between sorted tree edge lengths unless ``h`` is given. Wiesner et
    al. (2020), sec. 17.7.2; Gower and Ross (1969).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Regions :math:`R_1, \dots, R_K` (``cclab()``); their distance
    :math:`d(R_a, R_b) = \min_{p \in R_a, q \in R_b} \lVert p - q\rVert` over pixel centres. Single
    linkage merges at the lengths :math:`e_{(1)} \le \dots \le e_{(K-1)}` of the edges of a
    minimum spanning tree. With the cut :math:`h^*`, two regions share a cluster when a
    chain of tree edges shorter than :math:`h^*` joins them. By default

    .. math::

       h^* = \frac{e_{(j)} + e_{(j+1)}}{2}, \quad j = \arg\max_j (e_{(j+1)} - e_{(j)}),

    the middle of the largest gap (the first on ties); with fewer than three regions
    there is no gap and every region stays alone unless ``h`` is given.

    **Algorithm**

    Boundary pixels of each region (those with a 4-neighbour outside it), all pairwise
    distances between boundaries, Prim's algorithm on the :math:`K \times K` distances,
    union-find for the clusters: :math:`O(B^2 + K^2)` for :math:`B` boundary pixels in
    all. The cost is quadratic in the boundary pixels; for large images with many
    regions crop to the area of interest first.

    **Assumptions and limits**

    "Largest gap" is a heuristic: the chapter proposes truncating where the tree has a
    gap "with none or very few nodes"; a sole with several spacings of elements has
    several gaps, and the largest may separate sole areas rather than patterns. Set
    ``h`` from the known spacing when there is one. Clusters are candidates for an
    examiner to accept.

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Section 17.7.2. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    Gower, J. C. and Ross, G. J. S. (1969). Minimum spanning trees and single linkage
    cluster analysis. *Journal of the Royal Statistical Society, Series C*, 18(1),
    54-64. `https://doi.org/10.2307/2346439 <https://doi.org/10.2307/2346439>`__

    .. rdoc end

    """
    return jcall("rgsl", x=x, h=h)


def shacc(x: Any, shape: Any = "hull", minpx: Any = 4, swear: Any = 0.8, minwear: Any = 50,
          conn: Any = 8) -> Any:
    r"""Candidates for accidentals and wear on a binary shoeprint image.

    The arguments and the result are those of R's ``shacc()`` for a binary
    image ``x`` (``wear`` gives ``id``, ``area``, ``solid``; no ``lab``).


    .. rdoc begin

    Parameters
    ----------
    x
        A ``cclab()`` result, or a binary image (labelled with ``conn``). For
        ``print()`` and ``plot()``, a ``shacc`` result.
    shape
        ``"hull"`` or ``"ellipse"``, the element fitted to a region (default
        ``"hull"``).
    minpx
        Least pixels of a candidate (default 4).
    swear
        Solidity below which a region is a wear candidate (default 0.8).
    minwear
        Least area (pixels) of a wear candidate (default 50).
    conn
        Adjacency used to label a binary image (default 8).

    Returns
    -------
    An object of class ``"shacc"``: ``acc`` (data frame ``id``, ``region``, ``type``
    (``"missing"``, ``"excess"``), ``area``, ``row``, ``col`` (1-based), ``orient``,
    ``elong``), ``wear`` (the ``cclab()`` rows of the wear candidates), ``cand``
    (integer image of candidate ids), ``lab``, ``shape``.

    .. rdoc end

    Notes
    -----
    Element of a region: the convex hull of its pixel squares, or the
    ellipse :math:`(p - m)^\top S^{-1}(p - m) \le 4` of its moments.
    Black pixels inside the element are "missing", region pixels outside
    "excess"; 8-connected groups of at least ``minpx`` pixels are
    candidates with orientation :math:`\tfrac12\mathrm{atan2}(2s_{xy},
    s_{xx} - s_{yy})`. Candidates only, for an examiner to confirm; no
    rarity or likelihood ratio is computed. Wiesner et al. (2020), sec.
    17.7.3.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Regions :math:`R_1, \dots, R_K` (``cclab()``). The element :math:`E_l` of region
    :math:`R_l` is (``shape = "hull"``) the convex hull of its unit pixel squares, or
    (``"ellipse"``) the ellipse

    .. math::

       E_l = \{p : (p - m_l)^\top S_l^{-1} (p - m_l) \le 4\},

    :math:`m_l` the centroid and :math:`S_l` the second moments of the pixel squares
    (covariance of the centres plus :math:`I/12`): the ellipse of uniform density with
    the region's moments. Pixel centres :math:`p` are tested. Missing pixels
    :math:`\{p \in E_l : p \text{ black}\}` and excess pixels :math:`R_l \setminus E_l`; each
    8-connected group of either kind with at least ``minpx`` pixels is a candidate,
    described by its region, type, area, centroid, orientation

    .. math::

       \theta = \tfrac{1}{2} \operatorname{atan2}(2 s_{xy}, s_{xx} - s_{yy})

    (degrees, counter-clockwise from the rows, :math:`x` to the right and :math:`y`
    upwards) and elongation :math:`\sqrt{\lambda_1/\lambda_2}` of its second moments
    (pixel squares). Location, type and orientation are the features of accidentals the
    chapter's references record (Stone 2006; Yekutieli et al. 2016). Wear candidates:
    regions of solidity (area over hull area, ``cclab()``) below ``swear`` and area at
    least ``minwear``.

    **Algorithm**

    Per region, the box of its extent (and of the ellipse) is scanned once and its
    candidate groups found by flood fill: :math:`O(\sum_l |\mathrm{box}_l| \cdot |H_l|)`.
    A black pixel inside the elements of two regions goes to the first.

    **Assumptions and limits**

    This is the coarse first step the chapter describes, which "tends to produce too
    many tentative accidentals": designed holes, textures and noise are proposed with
    real damage, and with ``"hull"`` every concave element (an L, a chevron) yields
    missing candidates by design. The chapter's element fitting (BoofCV polygon and
    ellipse fits, the Line Sensor, a library of shape templates) is not reproduced; the
    hull and moment ellipse are stated simplifications. Nothing here estimates how rare
    an accidental is or how strongly a match supports a common source: the chapter
    reports that no validated model or population data exist for that, and that
    independence assumptions between accidentals and their features are not justified
    (Kaplan Damary et al. 2018).

    **References**

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. Sections 17.5-17.7. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    Kaplan Damary, N., Mandel, M., Wiesner, S., Yekutieli, Y., Shor, Y. and Spiegelman,
    C. (2018). Dependence among randomly acquired characteristics on shoeprints and
    their features. *Forensic Science International*, 283, 173-179.
    `https://doi.org/10.1016/j.forsciint.2017.11.038
    <https://doi.org/10.1016/j.forsciint.2017.11.038>`__

    Stone, R. S. (2006). Footwear examinations: mathematical probabilities of
    theoretical individual characteristics. *Journal of Forensic Identification*,
    56(4), 577-599.

    .. rdoc end

    """
    return jcall("shacc", x=x, shape=shape, minpx=minpx, swear=swear, minwear=minwear, conn=conn)


def phcorr(a: Any, b: Any, mthd: Any = "poc") -> Any:
    r"""Phase-only or normalised cross-correlation of two images.

    The arguments and the result are those of R's ``phcorr()``.


    .. rdoc begin

    Parameters
    ----------
    a
        Two grey images of the same size: numeric matrices, or ``pnmrd()``,
        ``shprep()`` or ``thrbin()`` results.
    b
        Two grey images of the same size: numeric matrices, or ``pnmrd()``,
        ``shprep()`` or ``thrbin()`` results.
    mthd
        ``"poc"`` (phase-only, the default) or ``"ncc"``.

    Returns
    -------
    An object of class ``"phcorr"``: ``peak`` (the score), ``shift`` (rows, columns),
    ``surf`` (the surface, shifts :math:`0, 1, \dots` along each side), ``mthd``, ``dim``
    (the padded size).

    .. rdoc end

    Notes
    -----
    NCC :math:`\rho(s) = \sum_x (a(x) - \bar a)(b(x - s) - \bar b)/(HW
    \sigma_a\sigma_b)`; POC :math:`q(s) = (HW)^{-1}\sum_k A\bar B/|A\bar
    B|\, e^{2\pi i\langle k, s\rangle}`; circular shifts, sides padded to
    powers of 2 with each image's mean; the peak and its signed shift.
    Not in Wiesner et al. (2020); a score for score-based likelihood
    ratios after calibration. Kuglin and Hines (1975).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Images :math:`a, b` of :math:`H \times W` pixels (padded to powers of 2, see below),
    :math:`x = (r, c)` taken modulo the size, :math:`A, B` their discrete Fourier
    transforms. Normalised cross-correlation (the Pearson correlation of :math:`a` with
    :math:`b` shifted circularly by :math:`s`):

    .. math::

       \rho(s) = \frac{\sum_x (a(x) - \bar a)(b(x - s) - \bar b)}{HW \sigma_a \sigma_b},

    :math:`\sigma` with divisor :math:`HW`. Phase-only correlation:

    .. math::

       q(s) = \frac{1}{HW} \sum_k \frac{A(k)\overline{B(k)}}{|A(k) \overline{B(k)}|} e^{2\pi \mathrm{i} \langle k, s\rangle},

    terms with :math:`|A\bar B|` below :math:`10^{-12}` of its maximum set to 0. If
    :math:`b` is :math:`a` shifted circularly by :math:`-d`, both peak at :math:`s = d`,
    with value 1. ``shift`` reports the peak as signed offsets in :math:`(-H/2, H/2]`
    rows and :math:`(-W/2, W/2]` columns: moving :math:`b` by ``shift`` aligns it with
    :math:`a`.

    **Algorithm**

    Images whose sides are not powers of 2 are padded at the bottom and right to the
    next powers of 2 with each image's mean (so the padding adds nothing to the centred
    products of the NCC). Two forward 2-D FFTs (radix-2 along columns, then rows), the
    cross-power spectrum, one inverse: :math:`O(HW \log(HW))`. The peak is the first
    maximum in column-major order.

    **Assumptions and limits**

    Circular shifts: content leaving one side re-enters on the other, so with large
    shifts and padding the peak value falls below what a linear overlap would give.
    Rotation and scale are not searched (no Fourier-Mellin or log-polar step): align
    the images first. A high peak says the two images are similar; it says nothing by
    itself about how many other shoes would give as high a peak. For a likelihood
    ratio, compute the score for many known same-source and different-source pairs from
    a relevant population and calibrate (``scrlr()``, ``cllr()``, ``tipplt()``).

    **References**

    Kuglin, C. D. and Hines, D. C. (1975). The phase correlation image alignment
    method. In *Proceedings of the IEEE International Conference on Cybernetics and
    Society*, New York, 163-165. Equations (1) and (2), p. 163.

    Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020). Shoeprints:
    the path from practice to science. In Banks, D., Kafadar, K., Kaye, D. H. and
    Tackett, M. (eds.), *Handbook of Forensic Statistics*, 391-410. Chapman and
    Hall/CRC, Boca Raton. `https://doi.org/10.1201/9780367527709-17
    <https://doi.org/10.1201/9780367527709-17>`__

    .. rdoc end

    """
    return jcall("phcorr", a=a, b=b, mthd=mthd)


def fmreg(a: Any, b: Any, na: Any = 256, nr: Any = 128) -> Any:
    r"""Rotation- and scale-invariant registration by Fourier-Mellin.

    The arguments and the result are those of R's ``fmreg()`` (without the
    padded ``a`` and ``b``).


    .. rdoc begin

    Parameters
    ----------
    a
        Two grey images (numeric matrices, or ``pnmrd()``, ``shprep()`` or ``thrbin()``
        results) of the same size.
    b
        Two grey images (numeric matrices, or ``pnmrd()``, ``shprep()`` or ``thrbin()``
        results) of the same size.
    na
        Numbers of angles and radii of the log-polar grid (powers of 2). Defaults
        ``na = 256``, ``nr = 128``.
    nr
        Numbers of angles and radii of the log-polar grid (powers of 2). Defaults
        ``na = 256``, ``nr = 128``.

    Returns
    -------
    An object of class ``"fmreg"``: ``angle`` (degrees, in :math:`(-180, 180]`),
    ``scale``, ``shift`` (rows, columns: :math:`\hat t`), ``qual`` (:math:`q`),
    ``lpeak`` (of the log-polar correlation), ``res`` (the angle step and the scale
    factor step), ``aligned`` (``b`` warped back, on the padded grid), ``a`` and ``b``
    (padded).

    .. rdoc end

    Notes
    -----
    Log-polar resampling of :math:`\log(1 + |F|)` of the Hann-windowed
    images; phase-only correlation gives :math:`\hat\theta = -180u/n_a`
    and :math:`\hat s = \exp(v\log(n/2 - 1)/n_r)` (parabolic peak
    refinement). Both :math:`\hat\theta` and :math:`\hat\theta + 180`
    are tried: ``b`` is warped back and correlated with ``a`` on their
    common support under one Hann window; the higher normalised peak
    ``qual`` decides and gives the shift :math:`\hat t = -T\hat e` of
    ``b``. Do not trust ``qual`` below 0.85. Reddy and Chatterji (1996).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Images on an :math:`n \times n` grid (padded, below), centre :math:`c = (n/2, n/2)`,
    points :math:`p = (x, y)` with :math:`x` the column and :math:`y` the row. The model

    .. math::

       b(p) = a\big(T^{-1}(p - t - c) + c\big), \quad T = s \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix},

    (:math:`a` rotated by :math:`\theta` and scaled by :math:`s` about :math:`c`, then
    moved by :math:`t`), so :math:`|B(k)| = s^2 |A(s R(-\theta) k)|`: on log-polar
    coordinates :math:`(\varphi, \log \lVert k\rVert)` of the magnitude spectra, :math:`b`
    is :math:`a` shifted by :math:`(\theta, -\log s)` up to sign. Estimates: with the
    phase-only peak at :math:`(u, v)` (signed, refined by a parabola through the peak
    and its two neighbours in each direction),

    .. math::

       \hat\theta = -\frac{180\,u}{n_a}, \quad \hat s = \exp\Big(\frac{v \log(n/2 - 1)}{n_r}\Big).

    The magnitude spectrum is symmetric (:math:`|A(-k)| = |A(k)|`), so angles are only
    found modulo 180 degrees: both :math:`\hat\theta` and :math:`\hat\theta + 180` are
    tried. For each, :math:`b` is warped back, :math:`b'(p) = b(T(p - c) + c)` (so that
    :math:`b'(p) = a(p - T^{-1}t)`), on the support :math:`S` where its source lies in the
    frame; both images are centred by their weighted means and multiplied by the same
    weight :math:`m = 1_S w`, :math:`w` the separable Hann window (one common
    apodisation), and cross-correlated circularly:

    .. math::

       \rho(e) = \frac{\sum_x \tilde a(x) \tilde b'(x - e)}{\lVert \tilde a\rVert \lVert \tilde b'\rVert}.

    The angle with the higher :math:`q = \max_e \rho(e)` is kept; its peak :math:`\hat e`
    is refined by a parabola in each direction around that peak, and ``shift`` is
    :math:`\hat t = -T\hat e`, in pixels of :math:`b` (rows down, columns right). ``qual``
    is :math:`q`, a correlation in :math:`[-1, 1]`.

    **Algorithm**

    Images padded to an :math:`n \times n` power of 2 with their means; centred,
    multiplied by a separable Hann window, 2-D FFT, :math:`\log(1 + |F|)`, centred;
    resampled by bilinear interpolation on :math:`n_a` angles in :math:`[0, \pi)` and
    :math:`n_r` radii :math:`\rho_j = (n/2 - 1)^{j/n_r}`; phase-only correlation; two
    bilinear warps and two more correlations: :math:`O(n^2 \log n + n_a n_r \log(n_a n_r))`.

    **Assumptions and limits**

    Resolution: one log-polar step is :math:`180/n_a` degrees and a factor
    :math:`(n/2 - 1)^{1/n_r}` of scale (0.70 degrees and 3.3% with the defaults at
    :math:`n = 128`); the parabolic refinement usually does better, but errors of half a
    step remain possible, more for small or low-texture images. Scales far from 1
    (beyond about 2) and large translations lose common content and fail. The
    180-degree choice fails when the pattern itself is symmetric under a half turn
    (both peaks then agree). Do not trust a registration with ``qual`` below 0.85: on
    the synthetic treads of the tests (aperiodic blobs on bars, 128 pixels) correct
    registrations gave 0.91 to 0.97, and registrations against ten unrelated images
    carrying the same bars 0.54 to 0.73; 0.85 lies between. A strongly periodic pattern
    can align at a wrong period with a high ``qual``, which no threshold detects:
    compare ``aligned`` with ``a``. The images must show the same surface: partial,
    smeared or noisy crime-scene marks lower the peaks. A registration is a step before
    a comparison, not evidence of a common source.

    **References**

    Reddy, B. S. and Chatterji, B. N. (1996). An FFT-based technique for translation,
    rotation, and scale-invariant image registration. *IEEE Transactions on Image
    Processing*, 5(8), 1266-1271. `https://doi.org/10.1109/83.506761
    <https://doi.org/10.1109/83.506761>`__

    .. rdoc end

    """
    return jcall("fmreg", a=a, b=b, na=na, nr=nr)


def pngrd(file: Any) -> Any:
    r"""Read a PNG image as a grey matrix in [0, 1], with the core's decoder.

    The arguments and the result are those of R's ``pngrd()``: ``img``,
    ``bits``, ``ctype``.


    .. rdoc begin

    Parameters
    ----------
    file
        Path of the PNG file on this machine.

    Returns
    -------
    An object of class ``"pngrd"``: ``img`` (the :math:`h \times w` grey matrix),
    ``bits``, ``ctype`` (the PNG colour type: 0 grey, 2 RGB, 3 palette, 4 grey+alpha, 6
    RGBA).

    .. rdoc end

    Notes
    -----
    CRC-32 checked chunks, zlib/DEFLATE inflated by the core (stored,
    fixed and dynamic Huffman blocks, Adler-32 checked), the five
    scanline filters undone; grey :math:`v/(2^b - 1)`, colour and palette
    by BT.601 luma :math:`0.299R + 0.587G + 0.114B`, alpha ignored.
    Non-interlaced only; at most :math:`2^{25}` pixels. RFC 2083, RFC 1951.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A PNG of width :math:`w`, height :math:`h` and bit depth :math:`b` holds samples
    :math:`v \in \{0, \dots, 2^b - 1\}`. Grey images give :math:`I = v/(2^b - 1)`; colour and
    palette images the BT.601 luma

    .. math::

       I = \frac{0.299 R + 0.587 G + 0.114 B}{2^b - 1}

    (palette entries are 8-bit). The alpha channel of grey+alpha and RGBA images is
    ignored: transparent pixels keep their stored colour, which may not be what a
    viewer shows. Row 1 of the result is the top row.

    **Algorithm**

    Chunks are read in order with their CRC-32 checked; IHDR (first), PLTE, the IDAT
    data concatenated, IEND; unknown ancillary chunks are skipped, unknown critical
    chunks refused. The zlib stream is inflated by the package's own DEFLATE decoder
    (RFC 1950-1951: stored, fixed and dynamic Huffman blocks, canonical codes decoded
    bit by bit) to exactly the size the header implies, its Adler-32 checked; each
    scanline's filter (none, sub, up, average, Paeth) is undone. Cost :math:`O(wh)`
    plus the compressed size.

    **Assumptions and limits**

    Supported: colour types grey (1, 2, 4, 8, 16 bits), RGB (8, 16), palette (1, 2, 4,
    8), grey+alpha and RGBA (8, 16), not interlaced. Refused, each in words:
    Adam7-interlaced files (save without interlacing), more than :math:`2^{25}` pixels
    (about 33.5 million: the limit keeps memory below about 300 MB for the result), any
    damaged chunk, CRC, Huffman code, stream length, Adler-32, filter type or palette
    index. Gamma, colour profiles and the tRNS chunk are not applied. The decoder is
    meant for untrusted files: every length is checked before it is used.

    **References**

    Boutell, T. et al. (1997). *PNG (Portable Network Graphics) Specification, Version
    1.0*. RFC 2083. `https://doi.org/10.17487/RFC2083
    <https://doi.org/10.17487/RFC2083>`__

    Deutsch, P. (1996). *DEFLATE Compressed Data Format Specification version 1.3*. RFC 1951. `https://doi.org/10.17487/RFC1951 <https://doi.org/10.17487/RFC1951>`__

    .. rdoc end

    """
    return jcall("pngrd", file=file)
