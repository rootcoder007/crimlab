# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Shoeprint image processing (Wiesner, Kaplan-Damary, Eltzner and Huckemann
2021, Handbook of Forensic Statistics ch. 17) through clab_jrun()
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

    Notes
    -----
    Grey :math:`I = v/M`; colour :math:`I = (0.299R + 0.587G + 0.114B)/M`
    (ITU-R BT.601), :math:`M` the maxval. P2, P3, P5, P6 only; PNG and
    other formats must be converted first. Wiesner et al. (2021), sec.
    17.7.1.
    """
    return jcall("pnmrd", file=file)


def shprep(x: Any, inv: Any = None, mthd: Any = "local", blk: Any = 32, dmin: Any = 0.1,
           L: Any = None, sig: Any = 0, lap: Any = 0, ord: Any = "gl") -> Any:
    r"""Shoeprint preprocessing: inversion, contrast maps, filters.

    The arguments and the result are those of R's ``shprep()``; ``inv``
    None decides by the median against the mid-range.

    Notes
    -----
    Per block: :math:`B_+ = \min(B_{max}, 2B_{mean} - B_{min})`,
    :math:`B_- = B_{min}`, widened to :math:`d_{min}` when narrower;
    local maps :math:`I_\pm(a,b)` the Gaussian (length :math:`L`)
    weighted means of the block values; :math:`\tilde I = (I - I_-)/(I_+
    - I_-)`; Gaussian smoothing and :math:`I - \lambda\nabla^2 I`; clipped
    to [0, 1]. Wiesner et al. (2021), sec. 17.7.1.
    """
    return jcall("shprep", x=x, inv=inv, mthd=mthd, blk=blk, dmin=dmin, L=L, sig=sig, lap=lap,
                 ord=ord)


def thrbin(x: Any, mthd: Any = "li") -> Any:
    r"""Binarisation by the minimum cross entropy (Li-Lee) or Otsu threshold.

    The arguments and the result are those of R's ``thrbin()``.

    Notes
    -----
    Levels :math:`i = \lfloor 255 I\rfloor + 1`; Li-Lee minimises
    :math:`-\sum_{i<t} i h_i\log\mu_1(t) - \sum_{i\ge t} i h_i\log\mu_2(t)`;
    Otsu maximises :math:`\omega_1\omega_2(\mu_1 - \mu_2)^2`; white when
    the level is at least :math:`t^*`. Wiesner et al. (2021), sec.
    17.7.1; Li and Lee (1993); Otsu (1979).
    """
    return jcall("thrbin", x=x, mthd=mthd)


def cclab(x: Any, conn: Any = 8) -> Any:
    r"""Connected regions of a binary image with size, centroid, hull, solidity.

    The arguments and the result are those of R's ``cclab()`` (``reg`` a
    dict of columns).

    Notes
    -----
    Regions are maximal sets of white pixels joined through 4- or
    8-neighbours, numbered by their first pixel in column-major order;
    solidity :math:`|R|/A_H`, :math:`A_H` the area of the convex hull of
    the region's unit squares. Wiesner et al. (2021), sec. 17.7.2.
    """
    return jcall("cclab", x=x, conn=conn)


def rgsl(x: Any, h: Any = None) -> Any:
    r"""Single-linkage clusters of the regions of a binary image.

    The arguments and the result are those of R's ``rgsl()`` for a binary
    image ``x`` (8-adjacency); ``mst`` a matrix (from, to, dist) and
    ``clus`` without ``nreg``.

    Notes
    -----
    Region distance: the least distance between pixel centres; minimum
    spanning tree by Prim; cut :math:`h^*` at the middle of the largest
    gap between sorted tree edge lengths unless ``h`` is given. Wiesner et
    al. (2021), sec. 17.7.2; Gower and Ross (1969).
    """
    return jcall("rgsl", x=x, h=h)


def shacc(x: Any, shape: Any = "hull", minpx: Any = 4, swear: Any = 0.8, minwear: Any = 50,
          conn: Any = 8) -> Any:
    r"""Candidates for accidentals and wear on a binary shoeprint image.

    The arguments and the result are those of R's ``shacc()`` for a binary
    image ``x`` (``wear`` gives ``id``, ``area``, ``solid``; no ``lab``).

    Notes
    -----
    Element of a region: the convex hull of its pixel squares, or the
    ellipse :math:`(p - m)^\top S^{-1}(p - m) \le 4` of its moments.
    Black pixels inside the element are "missing", region pixels outside
    "excess"; 8-connected groups of at least ``minpx`` pixels are
    candidates with orientation :math:`\tfrac12\mathrm{atan2}(2s_{xy},
    s_{xx} - s_{yy})`. Candidates only, for an examiner to confirm; no
    rarity or likelihood ratio is computed. Wiesner et al. (2021), sec.
    17.7.3.
    """
    return jcall("shacc", x=x, shape=shape, minpx=minpx, swear=swear, minwear=minwear, conn=conn)


def phcorr(a: Any, b: Any, mthd: Any = "poc") -> Any:
    r"""Phase-only or normalised cross-correlation of two images.

    The arguments and the result are those of R's ``phcorr()``.

    Notes
    -----
    NCC :math:`\rho(s) = \sum_x (a(x) - \bar a)(b(x - s) - \bar b)/(HW
    \sigma_a\sigma_b)`; POC :math:`q(s) = (HW)^{-1}\sum_k A\bar B/|A\bar
    B|\, e^{2\pi i\langle k, s\rangle}`; circular shifts, sides padded to
    powers of 2 with each image's mean; the peak and its signed shift.
    Not in Wiesner et al. (2021); a score for score-based likelihood
    ratios after calibration. Kuglin and Hines (1975).
    """
    return jcall("phcorr", a=a, b=b, mthd=mthd)


def fmreg(a: Any, b: Any, na: Any = 256, nr: Any = 128) -> Any:
    r"""Rotation- and scale-invariant registration by Fourier-Mellin.

    The arguments and the result are those of R's ``fmreg()`` (without the
    padded ``a`` and ``b``).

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
    """
    return jcall("fmreg", a=a, b=b, na=na, nr=nr)


def pngrd(file: Any) -> Any:
    r"""Read a PNG image as a grey matrix in [0, 1], with the core's decoder.

    The arguments and the result are those of R's ``pngrd()``: ``img``,
    ``bits``, ``ctype``.

    Notes
    -----
    CRC-32 checked chunks, zlib/DEFLATE inflated by the core (stored,
    fixed and dynamic Huffman blocks, Adler-32 checked), the five
    scanline filters undone; grey :math:`v/(2^b - 1)`, colour and palette
    by BT.601 luma :math:`0.299R + 0.587G + 0.114B`, alpha ignored.
    Non-interlaced only; at most :math:`2^{25}` pixels. RFC 2083, RFC 1951.
    """
    return jcall("pngrd", file=file)
