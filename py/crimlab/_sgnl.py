# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Forensic voice comparison signal processing (Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez 2021, Handbook of Forensic Statistics
ch. 20) through clab_jrun() (cli/jsgnl.inc): the functions of R of the
same names, as in ``_j``. Files are read on this machine; nothing is
sent anywhere."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def wavrd(file: Any) -> Any:
    r"""Read a PCM WAV recording as one mono signal.

    The arguments and the result are those of R's ``wavrd()``: ``x``,
    ``rate``, ``chan``, ``bits``, ``enc``.

    Notes
    -----
    Codes :math:`v_{tc}` of :math:`b` bits are scaled to :math:`[-1, 1)`:
    :math:`(v - 128)/128` for 8 bits (unsigned), :math:`v / 2^{b-1}` for
    16, 24 and 32 bits, floats as stored; the signal is the channel mean
    :math:`x_t = C^{-1} \sum_c u_{tc}`. Integer PCM (8/16/24/32 bits) and
    IEEE float (32/64 bits) only; compressed encodings are refused.
    Morrison et al. (2021), sec. 20.2.
    """
    return jcall("wavrd", file=file)
