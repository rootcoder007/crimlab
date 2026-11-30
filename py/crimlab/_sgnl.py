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


def spgrm(x: Any, rate: Any = None, wlen: Any = 0.02, step: Any = 0.01, pre: Any = 0,
          nfft: Any = None) -> Any:
    r"""Framed power spectra (spectrogram) of a signal.

    The arguments and the result are those of R's ``spgrm()``; ``x`` is a
    numeric vector (for a ``wavrd()`` result pass its ``x`` and ``rate``).

    Notes
    -----
    Pre-emphasis :math:`y_t = x_t - a x_{t-1}`; frames of
    :math:`L = \mathrm{round}(wlen \cdot f_s)` samples advanced by
    :math:`H`; Hamming window :math:`w_i = 0.54 - 0.46\cos(2\pi i/(L-1))`;
    zero padding to :math:`K` (a power of 2) and
    :math:`P_{fk} = |\sum_i w_i y_{fH+i} e^{-2\pi \mathrm{i} k i/K}|^2`,
    :math:`k = 0, \dots, K/2`, by a radix-2 FFT. Morrison et al. (2021),
    sec. 20.2.1; Harris (1978).
    """
    return jcall("spgrm", x=x, rate=rate, wlen=wlen, step=step, pre=pre, nfft=nfft)
