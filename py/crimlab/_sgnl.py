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


def mfccx(x: Any, rate: Any = None, nfilt: Any = 26, band: Any = None, ncep: Any = 14,
          ord: Any = 2, k: Any = 2, wlen: Any = 0.02, step: Any = 0.01, pre: Any = 0,
          nfft: Any = None) -> Any:
    r"""Mel-frequency cepstral coefficients with deltas and double deltas.

    The arguments and the result are those of R's ``mfccx()`` for a
    numeric signal ``x`` (framing as ``spgrm()``).

    Notes
    -----
    Mel scale :math:`m(f) = 2595\log_{10}(1 + f/700)`; ``nfilt``
    triangular filters :math:`H_j` with edges equally spaced in mel over
    ``band``; :math:`E_{tj} = \log\max(\sum_k H_j(\varphi_k) P_{tk},
    10^{-300})`; :math:`c_{tr} = \sqrt{2/J}\sum_j E_{tj}\cos(\pi r (j -
    1/2)/J)`, :math:`r = 1..R` (:math:`c_0` dropped); deltas
    :math:`\sum_{i=1}^k i(c_{t+i} - c_{t-i}) / (2\sum_i i^2)` with the end
    frames repeated. Morrison et al. (2021), sec. 20.2.1-20.2.2; Davis and
    Mermelstein (1980); Furui (1986).
    """
    return jcall("mfccx", x=x, rate=rate, nfilt=nfilt, band=band, ncep=ncep, ord=ord, k=k,
                 wlen=wlen, step=step, pre=pre, nfft=nfft)


def vadrm(x: Any, rate: Any = None, thr: Any = -30, wlen: Any = 0.02, step: Any = 0.01) -> Any:
    r"""Voice activity detection by RMS amplitude.

    The arguments and the result are those of R's ``vadrm()``.

    Notes
    -----
    :math:`r_t = (L^{-1}\sum_i x_{tH+i}^2)^{1/2}`, :math:`D_t =
    20\log_{10}(r_t/\max_s r_s)`, frame kept when :math:`D_t \ge \theta`
    (``thr``, dB). Loudness is not speech: noise above the threshold is
    kept. Morrison et al. (2021), sec. 20.2.3.
    """
    return jcall("vadrm", x=x, rate=rate, thr=thr, wlen=wlen, step=step)


def cepnm(x: Any, mthd: Any = "cms", win: Any = None) -> Any:
    r"""Cepstral mean (and variance) normalisation and feature warping.

    The arguments and the result are those of R's ``cepnm()``; ``x`` a
    matrix of frames by dimensions.

    Notes
    -----
    Per dimension over a centred window :math:`W_t` (truncated at the
    ends; ``win = 0`` the whole recording): CMS :math:`x - \bar x`, CMVN
    :math:`(x - \bar x)/s` (divisor :math:`N_t`), warping
    :math:`\Phi^{-1}((r - 1/2)/N_t)` with :math:`r` the mid-rank of the
    value in its window. Morrison et al. (2021), sec. 20.3; Furui (1981);
    Viikki and Laurila (1998); Pelecanos and Sridharan (2001).
    """
    return jcall("cepnm", x=x, mthd=mthd, win=win)


def ivtrn(ubm: Any, trn: Any, r: Any = 10, maxit: Any = 10, md: Any = True, new: Any = None,
          seed: Any = 1) -> Any:
    r"""i-vectors: total variability matrix by EM and extraction.

    The arguments and the result are those of R's ``ivtrn()``: ``ubm`` a
    dict of ``w``, ``mu``, ``var`` (as ``gmmubm()["ubm"]``), ``trn`` and
    ``new`` lists of matrices (frames by dimensions).

    Notes
    -----
    Baum-Welch statistics :math:`n_{g,j}`, :math:`f_{g,j}`;
    :math:`L_j = I + \sum_g n_{g,j} T_g^\top\Sigma_g^{-1}T_g`,
    :math:`\langle\phi_j\rangle = L_j^{-1}\sum_g T_g^\top\Sigma_g^{-1}
    f_{g,j}`; :math:`T_g \leftarrow (\sum_j f_{g,j}\langle\phi_j\rangle^\top)
    (\sum_j n_{g,j}\langle\phi_j\phi_j^\top\rangle)^{-1}`; minimum
    divergence :math:`T_g \leftarrow T_g Q`, :math:`QQ^\top =
    J^{-1}\sum_j\langle\phi_j\phi_j^\top\rangle`. Start: standard normal
    draws of R's generator set by ``seed``. Morrison et al. (2021), app.
    20A; Dehak et al. (2011).
    """
    return jcall("ivtrn", ubm=ubm, trn=trn, r=r, maxit=maxit, md=md, new=new, seed=seed)


def cldfr(x: Any, spk: Any, k: Any = None, new: Any = None) -> Any:
    r"""Canonical linear discriminant functions ("LDA") for i-vectors.

    The arguments and the result are those of R's ``cldfr()`` (without
    ``spk`` in the result).

    Notes
    -----
    :math:`S_w = (n - S)^{-1}\sum_i (x_i - \bar x_{s(i)})(x_i - \bar
    x_{s(i)})^\top`, :math:`S_b = (S - 1)^{-1}\sum_s n_s(\bar x_s - \bar
    x)(\bar x_s - \bar x)^\top`; :math:`S_b v = \lambda S_w v` with
    :math:`v^\top S_w v = 1`; projections :math:`W^\top(x - \bar x)`.
    Morrison et al. (2021), sec. 20.5.2; Fisher (1936).
    """
    return jcall("cldfr", x=x, spk=spk, k=k, new=new)


def pldalr(vq: Any, vk: Any, x: Any = None, spk: Any = None, par: Any = None) -> Any:
    r"""Two-covariance PLDA likelihood ratio for pairs of vectors.

    The arguments and the result are those of R's ``pldalr()`` (without
    ``vq`` and ``vk`` in the result).

    Notes
    -----
    :math:`\hat\mu_b` the mean of the speaker means, :math:`\hat\Sigma_w`
    pooled within-speaker (divisor :math:`n - S`), :math:`\hat\Sigma_b`
    the covariance of the speaker means (divisor :math:`S - 1`);
    :math:`\log\Lambda = \log N([v_q; v_k]; [\mu_b; \mu_b], [[\Sigma_w +
    \Sigma_b, \Sigma_b], [\Sigma_b, \Sigma_w + \Sigma_b]]) - \log N(v_q;
    \mu_b, \Sigma_w + \Sigma_b) - \log N(v_k; \mu_b, \Sigma_w +
    \Sigma_b)` (eq. 20.17). A score, to be calibrated. Morrison et al.
    (2021), sec. 20.5.3; Prince and Elder (2007).
    """
    return jcall("pldalr", vq=vq, vk=vk, x=x, spk=spk, par=par)
