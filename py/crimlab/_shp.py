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
