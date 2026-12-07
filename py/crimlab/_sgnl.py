# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Forensic voice comparison signal processing (Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez 2020, Handbook of Forensic Statistics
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


    .. rdoc begin

    Parameters
    ----------
    file
        Path of the WAV file on this machine.

    Returns
    -------
    An object of class ``"wavrd"``: a list with ``x`` (the mono signal, :math:`N`
    values), ``rate`` (sampling rate, Hz), ``chan`` (channels in the file), ``bits``
    and ``enc`` (``"pcm"`` or ``"float"``).

    .. rdoc end

    Notes
    -----
    Codes :math:`v_{tc}` of :math:`b` bits are scaled to :math:`[-1, 1)`:
    :math:`(v - 128)/128` for 8 bits (unsigned), :math:`v / 2^{b-1}` for
    16, 24 and 32 bits, floats as stored; the signal is the channel mean
    :math:`x_t = C^{-1} \sum_c u_{tc}`. Integer PCM (8/16/24/32 bits) and
    IEEE float (32/64 bits) only; compressed encodings are refused.
    Morrison et al. (2020), sec. 20.2.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A file of :math:`C` channels and :math:`N` frames holds integer codes
    :math:`v_{tc}`, :math:`t = 1, \dots, N`, :math:`c = 1, \dots, C`, of :math:`b` bits (or
    floats). Each code is scaled to :math:`[-1, 1)`:

    .. math::

       u_{tc} = \begin{cases} (v_{tc} - 128)/128 & b = 8 \text{ (unsigned)} \\ v_{tc}/2^{b-1} & b = 16, 24, 32 \text{ (signed)} \\ v_{tc} & \text{floats,} \end{cases}

    and the mono signal is the channel mean

    .. math::

       x_t = \frac{1}{C} \sum_{c=1}^{C} u_{tc}.

    **Algorithm**

    The RIFF chunks are walked from byte 12 (each chunk padded to an even length); the
    ``fmt `` chunk gives the encoding, channels, rate and bits (for
    WAVE_FORMAT_EXTENSIBLE the encoding is read from the sub-format); the first
    ``data`` chunk holds the frames, little-endian, channels interleaved. A partial
    last frame is dropped; a block alignment that disagrees with bits times channels is
    recomputed from them. Chunks after ``data`` are not read. Cost :math:`O(NC)`.

    **Assumptions and limits**

    Averaging the channels is right for a recording of one talker made with several
    microphones; when channels carry different talkers (a telephone call recorded on
    two channels), split them before this function (read the file in other software) or
    the talkers are mixed. No resampling, no level normalisation, no removal of a
    direct-current offset: the values are those of the file. Refused, each in words: a
    file that is not RIFF/WAVE, compressed encodings (A-law, mu-law, ADPCM, MP3 inside
    WAV: convert to PCM WAV first), other bit depths, a missing ``fmt `` or ``data``
    chunk, a truncated file.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.2.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    .. rdoc end

    """
    return jcall("wavrd", file=file)


def spgrm(x: Any, rate: Any = None, wlen: Any = 0.02, step: Any = 0.01, pre: Any = 0,
          nfft: Any = None) -> Any:
    r"""Framed power spectra (spectrogram) of a signal.

    The arguments and the result are those of R's ``spgrm()``; ``x`` is a
    numeric vector (for a ``wavrd()`` result pass its ``x`` and ``rate``).


    .. rdoc begin

    Parameters
    ----------
    x
        The signal: a numeric vector, or a ``wavrd()`` result (its rate is then used).
    rate
        Sampling rate in Hz (ignored for a ``wavrd()`` result).
    wlen
        Frame length in seconds (0.02 in the chapter). Default 0.02.
    step
        Frame advance in seconds (0.01: 50% overlap). Default 0.01.
    pre
        Pre-emphasis coefficient :math:`a`, from 0 to below 1 (default 0).
    nfft
        ``NULL`` for the smallest power of 2 at least the frame length, or a power of 2
        at least that.

    Returns
    -------
    An object of class ``"spgrm"``: ``P`` (frames by ``nfft / 2 + 1`` power values),
    ``freq`` (Hz), ``time`` (s, frame centres), ``win`` (the window), ``rate``, ``len``
    (:math:`L`), ``hop`` (:math:`H`), ``nfft``, ``pre``.

    .. rdoc end

    Notes
    -----
    Pre-emphasis :math:`y_t = x_t - a x_{t-1}`; frames of
    :math:`L = \mathrm{round}(wlen \cdot f_s)` samples advanced by
    :math:`H`; Hamming window :math:`w_i = 0.54 - 0.46\cos(2\pi i/(L-1))`;
    zero padding to :math:`K` (a power of 2) and
    :math:`P_{fk} = |\sum_i w_i y_{fH+i} e^{-2\pi \mathrm{i} k i/K}|^2`,
    :math:`k = 0, \dots, K/2`, by a radix-2 FFT. Morrison et al. (2020),
    sec. 20.2.1; Harris (1978).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A signal :math:`x_0, \dots, x_{n-1}` sampled at :math:`f_s` Hz. Optional pre-emphasis
    with coefficient :math:`a` (``pre``): :math:`y_0 = x_0`, :math:`y_t = x_t - a x_{t-1}`.
    Frame length :math:`L` = ``round(wlen * rate)`` samples, advance :math:`H` =
    ``round(step * rate)``, number of frames :math:`F = 1 + \lfloor (n - L)/H \rfloor`; samples
    after the last whole frame are not used. The Hamming window (Harris 1978)

    .. math::

       w_i = 0.54 - 0.46 \cos\left(\frac{2\pi i}{L - 1}\right), \quad i = 0, \dots, L - 1.

    Frame :math:`f` padded with zeros to :math:`K` = ``nfft`` points (a power of 2 at
    least :math:`L`) has the discrete Fourier transform and power spectrum

    .. math::

       X_{fk} = \sum_{i=0}^{L-1} w_i y_{fH+i} e^{-2\pi \mathrm{i} k i/K}, \quad P_{fk} = |X_{fk}|^2, \quad k = 0, \dots, K/2,

    at frequencies :math:`k f_s / K` Hz. No scaling by :math:`K` or by the window energy:
    :math:`P` is what R's ``Mod(fft(c(w * y, zeros)))^2`` gives, rows of frames, columns
    of frequencies. Phase is discarded, as in the chapter.

    **Algorithm**

    An in-place radix-2 decimation-in-time FFT of its own (twiddle factors from the
    cosine and sine of each angle), :math:`O(F K \log K)`; it agrees with R's ``fft()`` to
    rounding. Times reported are frame centres, :math:`(fH + (L-1)/2)/f_s` seconds.

    **Assumptions and limits**

    The spectrum of a frame describes the frame only; speech is treated as stationary
    within about 20 ms, the usual premise of short-time analysis. The chapter does not
    use pre-emphasis; ``pre = 0.97`` is the common choice of speech toolkits and is
    offered, not the default. The spectrogram is a description of the recording: it is
    not evidence of who is speaking by itself.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.2.1.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Harris, F. J. (1978). On the use of windows for harmonic analysis with the discrete
    Fourier transform. *Proceedings of the IEEE*, 66(1), 51-83.
    `https://doi.org/10.1109/PROC.1978.10837
    <https://doi.org/10.1109/PROC.1978.10837>`__

    .. rdoc end

    """
    return jcall("spgrm", x=x, rate=rate, wlen=wlen, step=step, pre=pre, nfft=nfft)


def mfccx(x: Any, rate: Any = None, nfilt: Any = 26, band: Any = None, ncep: Any = 14,
          ord: Any = 2, k: Any = 2, wlen: Any = 0.02, step: Any = 0.01, pre: Any = 0,
          nfft: Any = None) -> Any:
    r"""Mel-frequency cepstral coefficients with deltas and double deltas.

    The arguments and the result are those of R's ``mfccx()`` for a
    numeric signal ``x`` (framing as ``spgrm()``).


    .. rdoc begin

    Parameters
    ----------
    x
        A numeric signal, a ``wavrd()`` result or a ``spgrm()`` result.
    rate
        Sampling rate (Hz) of a numeric signal.
    nfilt
        Number of mel filters :math:`J`: 26 by default, as in the chapter.
    band
        ``NULL`` (0 to the Nyquist frequency) or two frequencies in Hz, e.g.
        ``c(300, 3400)`` for landline telephone speech.
    ncep
        Number of coefficients :math:`R` kept, below ``nfilt``. Default 14.
    ord
        0 (coefficients only), 1 (with deltas) or 2 (with deltas and double deltas, the
        default).
    k
        Half-width of the delta regression window (2 or 3 in the chapter). Default 2.

    Returns
    -------
    An object of class ``"mfccx"``: ``c`` (frames by :math:`R(1 + ord)`, columns
    ``c1``.., ``d1``.., ``dd1``..), ``time`` (s), ``fb`` (the filter weights, ``nfilt``
    by bins), ``lE`` (the log energies, frames by ``nfilt``), ``freq`` (bin
    frequencies), ``band``, ``ord``, ``k``.

    .. rdoc end

    Notes
    -----
    Mel scale :math:`m(f) = 2595\log_{10}(1 + f/700)`; ``nfilt``
    triangular filters :math:`H_j` with edges equally spaced in mel over
    ``band``; :math:`E_{tj} = \log\max(\sum_k H_j(\varphi_k) P_{tk},
    10^{-300})`; :math:`c_{tr} = \sqrt{2/J}\sum_j E_{tj}\cos(\pi r (j -
    1/2)/J)`, :math:`r = 1..R` (:math:`c_0` dropped); deltas
    :math:`\sum_{i=1}^k i(c_{t+i} - c_{t-i}) / (2\sum_i i^2)` with the end
    frames repeated. Morrison et al. (2020), sec. 20.2.1-20.2.2; Davis and
    Mermelstein (1980); Furui (1986).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    :math:`P_{tk}`, the power of frame :math:`t = 1, \dots, T` at frequency
    :math:`\varphi_k = k f_s/K` (``spgrm()``). The mel scale
    :math:`m(f) = 2595 \log_{10}(1 + f/700)` (the usual formula; the chapter cites Stevens,
    Volkmann and Newman 1937 for the scale). :math:`J` = ``nfilt`` filters with edges
    :math:`e_0 < \dots < e_{J+1}` equally spaced in mel from :math:`f_{lo}` to
    :math:`f_{hi}` (``band``), so each filter overlaps half of each neighbour:

    .. math::

       H_j(\varphi) = \begin{cases} \frac{\varphi - e_{j-1}}{e_j - e_{j-1}} & e_{j-1} \le \varphi \le e_j \\ \frac{e_{j+1} - \varphi}{e_{j+1} - e_j} & e_j < \varphi \le e_{j+1} \\ 0 & \text{otherwise.} \end{cases}

    Log filter-bank energies and the orthonormal discrete cosine transform (DCT-II),
    coefficient 0 (the mean level) dropped:

    .. math::

       \begin{aligned} E_{tj} &= \log \max\Big(\sum_k H_j(\varphi_k) P_{tk}, 10^{-300}\Big), \\ c_{tr} &= \sqrt{\frac{2}{J}} \sum_{j=1}^{J} E_{tj} \cos\Big(\frac{\pi r (j - 1/2)}{J}\Big), \\ r &= 1, \dots, R. \end{aligned}

    Deltas are the least-squares slopes over :math:`\pm k` frames, the end frames
    repeated beyond the ends; double deltas the same applied to the deltas:

    .. math::

       \Delta c_{tr} = \frac{\sum_{i=1}^{k} i\,(c_{t+i,r} - c_{t-i,r})}{2 \sum_{i=1}^{k} i^2}.

    **Algorithm**

    Filter weights on the FFT bins (not rounded to bins), a weighted sum per frame and
    filter, the DCT by direct summation: :math:`O(T J (K + R))`. Natural logarithms.
    Energies below :math:`10^{-300}` (digital silence) are floored there, so such
    frames give large negative values rather than :math:`-\infty`; remove them first
    (``vadrm()``). A filter that covers no FFT bin (a band too narrow for the frequency
    resolution) has zero energy: a warning is given.

    **Assumptions and limits**

    MFCCs summarise the spectral envelope of each frame; they carry information about
    the speaker, but also about the channel, the language, the speaking style and the
    noise. The chapter notes there is no principled reason for mel scaling in speaker
    recognition; it is the common choice. Apply mismatch compensation (``cepnm()``)
    after this function (deltas are computed on the raw coefficients, as the chapter
    says) and model the vectors with ``gmmubm()`` or ``ivtrn()``; a likelihood ratio
    needs calibration (``scrlr()``) and validation (``cllr()``, ``tipplt()``). Choices
    of other toolkits that differ: HTK's liftering, its :math:`c_0` or energy term,
    filters with unit area.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Sections 20.2.1-20.2.2.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Davis, S. and Mermelstein, P. (1980). Comparison of parametric representations for
    monosyllabic word recognition in continuously spoken sentences. *IEEE Transactions
    on Acoustics, Speech, and Signal Processing*, 28(4), 357-366.
    `https://doi.org/10.1109/TASSP.1980.1163420
    <https://doi.org/10.1109/TASSP.1980.1163420>`__

    Furui, S. (1986). Speaker-independent isolated word recognition using dynamic
    features of speech spectrum. *IEEE Transactions on Acoustics, Speech, and Signal
    Processing*, 34(1), 52-59. `https://doi.org/10.1109/TASSP.1986.1164788
    <https://doi.org/10.1109/TASSP.1986.1164788>`__

    .. rdoc end

    """
    return jcall("mfccx", x=x, rate=rate, nfilt=nfilt, band=band, ncep=ncep, ord=ord, k=k,
                 wlen=wlen, step=step, pre=pre, nfft=nfft)


def vadrm(x: Any, rate: Any = None, thr: Any = -30, wlen: Any = 0.02, step: Any = 0.01) -> Any:
    r"""Voice activity detection by RMS amplitude.

    The arguments and the result are those of R's ``vadrm()``.


    .. rdoc begin

    Parameters
    ----------
    x
        A numeric signal or a ``wavrd()`` result. For ``print()`` and ``plot()``, a
        ``vadrm`` result.
    rate
        Sampling rate (Hz) of a numeric signal; ``NULL`` (default) when ``x`` is a
        ``wavrd()`` result, which carries its rate.
    thr
        Threshold :math:`\theta` in dB below the loudest frame (at most 0). Default
        -30.
    wlen
        Frame length and advance in seconds, as ``spgrm()``.
    step
        Frame length and advance in seconds, as ``spgrm()``.

    Returns
    -------
    An object of class ``"vadrm"``: ``db`` (:math:`D_t`), ``keep`` (logical
    :math:`a_t`), ``time`` (frame centres, s), ``thr``, ``rate``, ``len``, ``hop``.

    .. rdoc end

    Notes
    -----
    :math:`r_t = (L^{-1}\sum_i x_{tH+i}^2)^{1/2}`, :math:`D_t =
    20\log_{10}(r_t/\max_s r_s)`, frame kept when :math:`D_t \ge \theta`
    (``thr``, dB). Loudness is not speech: noise above the threshold is
    kept. Morrison et al. (2020), sec. 20.2.3.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Frames of :math:`L` samples advanced by :math:`H` as in ``spgrm()`` (no window, no
    pre-emphasis). For frame :math:`t`

    .. math::

       r_t = \Big(\frac{1}{L} \sum_{i=0}^{L-1} x_{tH+i}^2\Big)^{1/2}, \quad D_t = 20 \log_{10} \frac{r_t}{\max_s r_s}, \quad a_t = 1\{D_t \ge \theta\},

    :math:`\theta \le 0` = ``thr`` (dB); a frame of zeros has :math:`D_t = -\infty`.

    **Algorithm**

    One pass for :math:`r_t` and its maximum, one for :math:`D_t`: :math:`O(n L / H)`. No
    smoothing of the decisions and no hangover.

    **Assumptions and limits**

    Loudness is not speech: background noise, music, other talkers and transients
    louder than ``thr`` below the peak are kept, and quiet speech is dropped. The
    chapter warns that such detectors may perform poorly with the background noise
    common in forensic recordings (Mandasari, McLaren and van Leeuwen 2012); check the
    marked frames by listening and correct them by hand. Separating the speaker of
    interest from other speakers (diarization) is not done.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.2.3.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Mandasari, M. I., McLaren, M. and van Leeuwen, D. A. (2012). The effect of noise on
    modern automatic speaker recognition systems. In *Proceedings of the 2012 IEEE
    International Conference on Acoustics, Speech and Signal Processing (ICASSP)*,
    4249-4252. `https://doi.org/10.1109/ICASSP.2012.6288857
    <https://doi.org/10.1109/ICASSP.2012.6288857>`__

    .. rdoc end

    """
    return jcall("vadrm", x=x, rate=rate, thr=thr, wlen=wlen, step=step)


def cepnm(x: Any, mthd: Any = "cms", win: Any = None) -> Any:
    r"""Cepstral mean (and variance) normalisation and feature warping.

    The arguments and the result are those of R's ``cepnm()``; ``x`` a
    matrix of frames by dimensions.


    .. rdoc begin

    Parameters
    ----------
    x
        A numeric matrix of frames by dimensions, or an ``mfccx()`` result (its ``c``).
        For ``print()`` and ``plot()``, a ``cepnm`` result.
    mthd
        ``"cms"`` (the default), ``"cmvn"`` or ``"warp"``.
    win
        ``NULL`` (the whole recording for CMS and CMVN, 301 frames for warping, as in
        the chapter), 0 (the whole recording) or an odd number of frames.

    Returns
    -------
    An object of class ``"cepnm"``: ``x`` (the normalised matrix, the input's dimension
    names), ``raw`` (the input), ``mthd``, ``win``.

    .. rdoc end

    Notes
    -----
    Per dimension over a centred window :math:`W_t` (truncated at the
    ends; ``win = 0`` the whole recording): CMS :math:`x - \bar x`, CMVN
    :math:`(x - \bar x)/s` (divisor :math:`N_t`), warping
    :math:`\Phi^{-1}((r - 1/2)/N_t)` with :math:`r` the mid-rank of the
    value in its window. Morrison et al. (2020), sec. 20.3; Furui (1981);
    Viikki and Laurila (1998); Pelecanos and Sridharan (2001).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Feature values :math:`x_{tj}`, frames :math:`t = 1, \dots, n`, dimensions :math:`j`.
    The window of frame :math:`t` is :math:`W_t = \{s : |s - t| \le h, 1 \le s \le n\}` with
    :math:`h = (w - 1)/2` (``win`` = :math:`w`, odd; truncated at the ends) or all frames
    (``win = 0``), :math:`N_t = |W_t|`, :math:`\bar x_{tj}` and
    :math:`s^2_{tj} = N_t^{-1} \sum_{s \in W_t} (x_{sj} - \bar x_{tj})^2` its mean and variance
    (divisor :math:`N_t`). Then

    .. math::

       \text{CMS: } x_{tj} - \bar x_{tj}, \qquad \text{CMVN: } \frac{x_{tj} - \bar x_{tj}}{s_{tj}}, \qquad \text{warping: } \Phi^{-1}\Big(\frac{r_{tj} - 1/2}{N_t}\Big),

    :math:`r_{tj} = \#\{s \in W_t : x_{sj} < x_{tj}\} + (\#\{s \in W_t : x_{sj} = x_{tj}\} + 1)/2` the
    mid-rank of the value in its window: the empirical distribution function mapped to
    the target normal one (steps 1-5 of sec. 20.3.2).

    **Algorithm**

    Direct sums over each window, :math:`O(n w d)` (:math:`O(n^2 d)` for global warping).
    The rank offset :math:`1/2` keeps the probability inside :math:`(0, 1)`; with
    :math:`N` distinct values the warped values are the normal quantiles at
    :math:`(i - 1/2)/N`. Pelecanos and Sridharan state the rank mapping in an equivalent
    form; their exact offset convention may differ by this half rank.

    **Assumptions and limits**

    CMS assumes a channel that is linear and time invariant, additive in the log
    spectral (cepstral) domain; it also removes the speaker's own mean, and can lower
    performance when there is no channel mismatch (sec. 20.3.1). Warping assumes the
    channel and noise change slowly compared with the window (about 3 s). None of these
    removes differences of speaking style, language or noise that vary quickly. Compute
    deltas (``mfccx()``) before normalising, as the chapter says.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.3.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Furui, S. (1981). Cepstral analysis technique for automatic speaker verification.
    *IEEE Transactions on Acoustics, Speech, and Signal Processing*, 29(2), 254-272.
    `https://doi.org/10.1109/TASSP.1981.1163530
    <https://doi.org/10.1109/TASSP.1981.1163530>`__

    Viikki, O. and Laurila, K. (1998). Cepstral domain segmental feature vector
    normalization for noise robust speech recognition. *Speech Communication*, 25(1-3),
    133-147. `https://doi.org/10.1016/S0167-6393(98)00033-8
    <https://doi.org/10.1016/S0167-6393(98)00033-8>`__

    Pelecanos, J. and Sridharan, S. (2001). Feature warping for robust speaker
    verification. In *Proceedings of Odyssey 2001: The Speaker Recognition Workshop*,
    213-218. International Speech Communication Association.

    .. rdoc end

    """
    return jcall("cepnm", x=x, mthd=mthd, win=win)


def ivtrn(ubm: Any, trn: Any, r: Any = 10, maxit: Any = 10, md: Any = True, new: Any = None,
          seed: Any = 1) -> Any:
    r"""i-vectors: total variability matrix by EM and extraction.

    The arguments and the result are those of R's ``ivtrn()``: ``ubm`` a
    dict of ``w``, ``mu``, ``var`` (as ``gmmubm()["ubm"]``), ``trn`` and
    ``new`` lists of matrices (frames by dimensions).


    .. rdoc begin

    Parameters
    ----------
    ubm
        The UBM: a list of ``w`` (G weights), ``mu`` and ``var`` (G by M matrices), as
        ``gmmubm(...)$ubm``.
    trn
        Training recordings: a list of numeric matrices (frames by M), at least two.
    r
        Number of i-vector dimensions :math:`R`. Default ``10``.
    maxit
        Number of EM iterations. Default ``10``.
    md
        ``TRUE`` for the minimum-divergence step after each iteration. Default
        ``TRUE``.
    new
        ``NULL`` or a list of further recordings to extract i-vectors from with the
        trained :math:`T`.
    seed
        Seed of the standard normal start of :math:`T`. Default ``1``.

    Returns
    -------
    An object of class ``"ivtrn"``: ``T`` (:math:`GM \times R`, rows component by
    component), ``iv`` (:math:`J \times R` training i-vectors), ``new`` (i-vectors of
    ``new``, or ``NULL``), ``ubm``, ``r``, ``maxit``, ``md``.

    .. rdoc end

    Notes
    -----
    Baum-Welch statistics :math:`n_{g,j}`, :math:`f_{g,j}`;
    :math:`L_j = I + \sum_g n_{g,j} T_g^\top\Sigma_g^{-1}T_g`,
    :math:`\langle\phi_j\rangle = L_j^{-1}\sum_g T_g^\top\Sigma_g^{-1}
    f_{g,j}`; :math:`T_g \leftarrow (\sum_j f_{g,j}\langle\phi_j\rangle^\top)
    (\sum_j n_{g,j}\langle\phi_j\phi_j^\top\rangle)^{-1}`; minimum
    divergence :math:`T_g \leftarrow T_g Q`, :math:`QQ^\top =
    J^{-1}\sum_j\langle\phi_j\phi_j^\top\rangle`. Start: standard normal
    draws of R's generator set by ``seed``. Morrison et al. (2020), app.
    20A; Dehak et al. (2011).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    A UBM of :math:`G` diagonal Gaussians, weights :math:`w_g`, means :math:`\mu_g` and
    covariances :math:`\Sigma_g` in :math:`\mathbb{R}^M`. Recording :math:`j = 1, \dots, J`
    has frames :math:`x_{j1}, \dots, x_{jN_j}`. Model (eq. 20.9): the recording's
    supervector is :math:`s = m + T\phi`, :math:`\phi \sim N(0, I_R)`; :math:`T` is
    :math:`GM \times R`, blocks :math:`T_g` of :math:`M` rows. Baum-Welch statistics (eq.
    20A.1-20A.3), :math:`\gamma_{g,i}` the UBM responsibilities:

    .. math::

       n_{g,j} = \sum_i \gamma_{g,i}, \qquad f_{g,j} = \sum_i \gamma_{g,i} (x_{ji} - \mu_g).

    Posterior of :math:`\phi_j` (eq. 20A.4-20A.6):

    .. math::

       L_j = I + \sum_g n_{g,j} T_g^\top \Sigma_g^{-1} T_g, \quad \langle\phi_j\rangle = L_j^{-1} \sum_g T_g^\top \Sigma_g^{-1} f_{g,j}, \quad \langle\phi_j\phi_j^\top\rangle = L_j^{-1} + \langle\phi_j\rangle\langle\phi_j\rangle^\top.

    Maximisation (eq. 20A.7) and minimum divergence (eq. 20A.8-20A.10):

    .. math::

       T_g \leftarrow \Big(\sum_j f_{g,j}\langle\phi_j\rangle^\top\Big) \Big(\sum_j n_{g,j}\langle\phi_j\phi_j^\top\rangle\Big)^{-1}, \quad P^{-1} = \frac{1}{J}\sum_j \langle\phi_j\phi_j^\top\rangle = QQ^\top, \quad T_g \leftarrow T_g Q.

    (The book prints the two factors of eq. 20A.7 in the other order; with :math:`T_g`
    of :math:`M` rows the product is the one above.) The i-vector of a recording is
    :math:`\langle\phi_j\rangle` with the final :math:`T` (step 4 of the appendix).

    **Algorithm**

    :math:`T` starts from standard normal draws (R's generator set by ``seed``, filled
    column by column, so ``set.seed(seed); matrix(rnorm(G * M * r), G * M)`` is the start);
    ``maxit`` EM iterations, each with the minimum-divergence step when ``md`` is
    ``TRUE``; Q is the lower Cholesky factor. No convergence test: the chapter gives
    none, and the likelihood is not monitored. Responsibilities on the log scale. Cost
    per iteration :math:`O(J (G M R^2 + R^3) + G R^3)`; statistics once, :math:`O(N G M)`.

    **Assumptions and limits**

    The UBM is held fixed; :math:`\Sigma_g` are its covariances (not re-estimated). The
    i-vector summarises a whole recording in :math:`R` numbers: speaker, channel and
    session together ("total variability"); compensate with ``cldfr()`` and compare
    with ``pldalr()``, then calibrate (``scrlr()``). A useful :math:`T` needs many
    recordings of many speakers (the chapter's systems use hundreds of dimensions and
    thousands of recordings); with few, the i-vectors fit noise. The EM result depends
    on the start (``seed``). Whitening and length normalisation (Garcia-Romero and
    Espy-Wilson 2011) are offered in ``pldalr()``.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.5.1 and appendix 20A.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Dehak, N., Kenny, P. J., Dehak, R., Dumouchel, P. and Ouellet, P. (2011). Front-end
    factor analysis for speaker verification. *IEEE Transactions on Audio, Speech, and
    Language Processing*, 19(4), 788-798. `https://doi.org/10.1109/TASL.2010.2064307
    <https://doi.org/10.1109/TASL.2010.2064307>`__

    Kenny, P., Boulianne, G. and Dumouchel, P. (2005). Eigenvoice modeling with sparse
    training data. *IEEE Transactions on Speech and Audio Processing*, 13(3), 345-354.
    `https://doi.org/10.1109/TSA.2004.840940
    <https://doi.org/10.1109/TSA.2004.840940>`__

    .. rdoc end

    """
    return jcall("ivtrn", ubm=ubm, trn=trn, r=r, maxit=maxit, md=md, new=new, seed=seed)


def cldfr(x: Any, spk: Any, k: Any = None, new: Any = None) -> Any:
    r"""Canonical linear discriminant functions ("LDA") for i-vectors.

    The arguments and the result are those of R's ``cldfr()`` (without
    ``spk`` in the result).


    .. rdoc begin

    Parameters
    ----------
    x
        Training vectors: a numeric matrix, one row per recording. For ``print()`` and
        ``plot()``, a ``cldfr`` result.
    spk
        Speaker of each row (any atomic vector; at least two speakers).
    k
        Number of functions kept (default :math:`\min(p, S - 1)`).
    new
        ``NULL`` (``new`` of the result is ``NULL``) or a matrix of further vectors to
        project.

    Returns
    -------
    An object of class ``"cldfr"``: ``W`` (:math:`p \times k`), ``ev`` (the
    :math:`\lambda_r`), ``ctr`` (:math:`\bar x`), ``z`` (projected training vectors),
    ``new`` (projected ``new`` or ``NULL``), ``spk``.

    .. rdoc end

    Notes
    -----
    :math:`S_w = (n - S)^{-1}\sum_i (x_i - \bar x_{s(i)})(x_i - \bar
    x_{s(i)})^\top`, :math:`S_b = (S - 1)^{-1}\sum_s n_s(\bar x_s - \bar
    x)(\bar x_s - \bar x)^\top`; :math:`S_b v = \lambda S_w v` with
    :math:`v^\top S_w v = 1`; projections :math:`W^\top(x - \bar x)`.
    Morrison et al. (2020), sec. 20.5.2; Fisher (1936).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Vectors :math:`x_i \in \mathbb{R}^p`, :math:`i = 1, \dots, n`, of :math:`S` speakers;
    speaker :math:`s` has :math:`n_s` vectors with mean :math:`\bar x_s`; :math:`\bar x`
    the overall mean. Within- and between-speaker covariances

    .. math::

       S_w = \frac{1}{n - S} \sum_i (x_i - \bar x_{s(i)})(x_i - \bar x_{s(i)})^\top, \quad S_b = \frac{1}{S - 1} \sum_s n_s (\bar x_s - \bar x)(\bar x_s - \bar x)^\top.

    The functions :math:`v_1, \dots, v_k` solve :math:`S_b v = \lambda S_w v`,
    :math:`\lambda_1 \ge \lambda_2 \ge \dots`, scaled so :math:`v^\top S_w v = 1`:
    :math:`\lambda_r` is the ratio of between- to within-speaker variance along
    :math:`v_r`. Projections :math:`z = W^\top (x - \bar x)`, :math:`W = (v_1, \dots, v_k)`,
    :math:`k \le \min(p, S - 1)`.

    **Algorithm**

    :math:`S_w = U^\top U` (Cholesky); the symmetric problem
    :math:`U^{-\top} S_b U^{-1} u = \lambda u` by cyclic Jacobi; :math:`v = U^{-1} u`. The sign
    of each function is arbitrary (fixed by the largest component of :math:`u` being
    positive). The directions and the scaling are those of ``MASS::lda()$scaling`` (up
    to sign). Cost :math:`O(n p^2 + p^3)`.

    **Assumptions and limits**

    Needs several recordings per speaker, in the conditions to be compensated, and
    :math:`n - S \ge p` for :math:`S_w` to be invertible (refused otherwise). Compensation
    reduces, it does not remove, condition effects; directions trained on one
    population of speakers and conditions need not suit another.

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.5.2.
    `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Fisher, R. A. (1936). The use of multiple measurements in taxonomic problems.
    *Annals of Eugenics*, 7(2), 179-188.
    `https://doi.org/10.1111/j.1469-1809.1936.tb02137.x
    <https://doi.org/10.1111/j.1469-1809.1936.tb02137.x>`__

    Klecka, W. R. (1980). *Discriminant Analysis*. Sage, Beverly Hills.
    `https://doi.org/10.4135/9781412983938 <https://doi.org/10.4135/9781412983938>`__

    .. rdoc end

    """
    return jcall("cldfr", x=x, spk=spk, k=k, new=new)


def pldalr(vq: Any, vk: Any, x: Any = None, spk: Any = None, par: Any = None) -> Any:
    r"""Two-covariance PLDA likelihood ratio for pairs of vectors.

    The arguments and the result are those of R's ``pldalr()`` (without
    ``vq`` and ``vk`` in the result).


    .. rdoc begin

    Parameters
    ----------
    vq
        Questioned- and known-speaker vectors: numeric vectors of length :math:`p` (one
        pair) or matrices of one pair per row.
    vk
        Questioned- and known-speaker vectors: numeric vectors of length :math:`p` (one
        pair) or matrices of one pair per row.
    x
        Training vectors (a matrix, one row per recording), or ``NULL`` with ``par``.
    spk
        Speaker of each row of ``x``.
    par
        ``NULL``, or a list of ``mu`` (length :math:`p`), ``sw`` and ``sb``
        (:math:`p \times p`, or numbers when :math:`p = 1`) to use instead of estimates.

    Returns
    -------
    An object of class ``"pldalr"``: ``llr`` (natural log likelihood ratios), ``lr``,
    ``mu``, ``sw``, ``sb``, ``vq``, ``vk``.

    .. rdoc end

    Notes
    -----
    :math:`\hat\mu_b` the mean of the speaker means, :math:`\hat\Sigma_w`
    pooled within-speaker (divisor :math:`n - S`), :math:`\hat\Sigma_b`
    the covariance of the speaker means (divisor :math:`S - 1`);
    :math:`\log\Lambda = \log N([v_q; v_k]; [\mu_b; \mu_b], [[\Sigma_w +
    \Sigma_b, \Sigma_b], [\Sigma_b, \Sigma_w + \Sigma_b]]) - \log N(v_q;
    \mu_b, \Sigma_w + \Sigma_b) - \log N(v_k; \mu_b, \Sigma_w +
    \Sigma_b)` (eq. 20.17). A score, to be calibrated. Morrison et al.
    (2020), sec. 20.5.3; Prince and Elder (2007).

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Training vectors :math:`x_i \in \mathbb{R}^p` of :math:`S` speakers (rows of ``x``,
    speakers ``spk``); speaker means :math:`\hat \mu_s`;
    :math:`\hat\mu_b = S^{-1} \sum_s \hat\mu_s`; :math:`\hat\Sigma_w` the pooled
    within-speaker covariance (divisor :math:`n - S`); :math:`\hat\Sigma_b` the
    covariance of the speaker means (divisor :math:`S - 1`). For a pair :math:`(v_q, v_k)`
    (eq. 20.17):

    .. math::

       \Lambda_{q,k} = \frac{f\left(\begin{bmatrix} v_q \\ v_k \end{bmatrix} \,\middle|\, \begin{bmatrix} \hat\mu_b \\ \hat\mu_b \end{bmatrix}, \begin{bmatrix} \hat\Sigma_w + \hat\Sigma_b & \hat\Sigma_b \\ \hat\Sigma_b & \hat\Sigma_w + \hat\Sigma_b \end{bmatrix}\right)}{f(v_q \mid \hat\mu_b, \hat\Sigma_w + \hat\Sigma_b)\, f(v_k \mid \hat\mu_b, \hat\Sigma_w + \hat\Sigma_b)},

    :math:`f` the normal density; ``llr`` is :math:`\log \Lambda_{q,k}` (natural
    logarithm). It is the integral over a normal speaker mean of the two within-speaker
    densities (eq. 20.15) in closed form.

    **Algorithm**

    Means and cross-products in one pass; the three log densities from Cholesky factors
    of the :math:`p \times p` and :math:`2p \times 2p` covariances;
    :math:`O(n p^2 + p^3 + m p^2)` for :math:`m` pairs. Reproduces the chapter's univariate
    example (:math:`\hat\mu_b = 0`, :math:`\hat\sigma_w^2 = 0.25`,
    :math:`\hat\sigma_b^2 = 1`, :math:`v_k = -1.5`, :math:`v_q = -1`: :math:`\Lambda = 2.4`).

    **Assumptions and limits**

    Normal within- and between-speaker distributions, one within-speaker covariance for
    all speakers (including the questioned and known ones), training speakers a sample
    of the relevant population, and the training recordings in the conditions of the
    case. Estimating :math:`\Sigma_b` by the covariance of the sample speaker means (as
    the chapter does) includes within-speaker noise of those means, which overstates
    between-speaker variance when speakers have few recordings. The standard and
    simplified PLDA variants (Sizov et al. 2014), length normalisation and whitening
    are not provided. The value is a score; a likelihood ratio for a court needs
    calibration and validation (``scrlr()``, ``cllr()``, ``tipplt()``).

    **References**

    Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and Lozano-Diez,
    A. (2020). Statistical models in forensic voice comparison. In Banks, D., Kafadar,
    K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, 451-497.
    Chapman and Hall/CRC, Boca Raton. Section 20.5.3. Reproduces the example of eq.
    20.16. `https://doi.org/10.1201/9780367527709-20
    <https://doi.org/10.1201/9780367527709-20>`__

    Prince, S. J. D. and Elder, J. H. (2007). Probabilistic linear discriminant
    analysis for inferences about identity. In *Proceedings of the IEEE 11th
    International Conference on Computer Vision*, 1-8.
    `https://doi.org/10.1109/ICCV.2007.4409052
    <https://doi.org/10.1109/ICCV.2007.4409052>`__

    .. rdoc end

    """
    return jcall("pldalr", vq=vq, vk=vk, x=x, spk=spk, par=par)
