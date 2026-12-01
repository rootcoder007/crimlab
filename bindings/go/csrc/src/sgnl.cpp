// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, the signal processing of forensic voice comparison
// (Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez 2020,
// Handbook of Forensic Statistics ch. 20): the FFT (clab_fft), PCM WAV
// files held in memory (clab_wavrd), framed power spectra (clab_spgrm),
// mel-frequency cepstral coefficients with deltas (clab_mfccx), RMS voice
// activity (clab_vadrm) and cepstral normalisation and feature warping
// (clab_cepnm). No file is opened here: the callers read the bytes.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "sgnl.h"
#include "svk.h"

namespace {

const double kPi2 = 6.283185307179586476925286766559;

bool pow2(long long n) { return n >= 1 && (n & (n - 1)) == 0; }

// note: the same radix-2 transform as dens.cpp's (private there); twiddles
// from cos/sin of each angle, not by recurrence, so rounding does not
// accumulate along a stage.
void fft(double *re, double *im, long long n, bool inv) {
  for (long long i = 1, j = 0; i < n; ++i) {
    long long bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      std::swap(re[i], re[j]);
      std::swap(im[i], im[j]);
    }
  }
  for (long long len = 2; len <= n; len <<= 1) {
    const double ang = kPi2 / static_cast<double>(len) * (inv ? 1 : -1);
    const long long h = len / 2;
    for (long long k = 0; k < h; ++k) {
      const double wr = std::cos(ang * static_cast<double>(k));
      const double wi = std::sin(ang * static_cast<double>(k));
      for (long long i = k; i < n; i += len) {
        const double vr = re[i + h] * wr - im[i + h] * wi;
        const double vi = re[i + h] * wi + im[i + h] * wr;
        re[i + h] = re[i] - vr;
        im[i + h] = im[i] - vi;
        re[i] += vr;
        im[i] += vi;
      }
    }
  }
}

// Little-endian readers.
std::uint32_t u32(const unsigned char *p) {
  return static_cast<std::uint32_t>(p[0]) | static_cast<std::uint32_t>(p[1]) << 8 |
         static_cast<std::uint32_t>(p[2]) << 16 | static_cast<std::uint32_t>(p[3]) << 24;
}
std::uint16_t u16(const unsigned char *p) {
  return static_cast<std::uint16_t>(p[0] | p[1] << 8);
}

}  // namespace

int clab_fft(double *re, double *im, int n, int inv) CLAB_TRY {
  if (!pow2(n)) return CLAB_EARG;
  fft(re, im, n, inv != 0);
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_wavrd(const unsigned char *b, long long n, double *x, double *info, int *why) CLAB_TRY {
  *why = 0;
  if (n < 12 || std::memcmp(b, "RIFF", 4) != 0 || std::memcmp(b + 8, "WAVE", 4) != 0) {
    *why = 1;
    return CLAB_EDOM;
  }
  long long p = 12, dat = -1, dlen = 0;
  int fmt = -1, ch = 0, bits = 0, blk = 0;
  double rate = 0;
  while (p + 8 <= n) {
    const long long sz = u32(b + p + 4);
    const unsigned char *c = b + p + 8;
    if (std::memcmp(b + p, "fmt ", 4) == 0) {
      if (sz < 16 || p + 8 + sz > n) {
        *why = 6;
        return CLAB_EDOM;
      }
      fmt = u16(c);
      ch = u16(c + 2);
      rate = u32(c + 4);
      blk = u16(c + 12);
      bits = u16(c + 14);
      // WAVE_FORMAT_EXTENSIBLE: the encoding is the first two bytes of
      // the sub-format GUID
      if (fmt == 0xFFFE) fmt = sz >= 26 ? u16(c + 24) : 0;
    } else if (std::memcmp(b + p, "data", 4) == 0) {
      dat = p + 8;
      dlen = sz;
      break;
    }
    p += 8 + sz + (sz & 1);
  }
  if (fmt < 0) {
    *why = 2;
    return CLAB_EDOM;
  }
  if (fmt != 1 && fmt != 3) {
    *why = 3;
    return CLAB_EDOM;
  }
  const bool okb = fmt == 1 ? (bits == 8 || bits == 16 || bits == 24 || bits == 32) : (bits == 32 || bits == 64);
  if (!okb) {
    *why = 4;
    return CLAB_EDOM;
  }
  if (ch < 1 || !(rate > 0)) {
    *why = 7;
    return CLAB_EDOM;
  }
  if (dat < 0) {
    *why = 5;
    return CLAB_EDOM;
  }
  if (dat + dlen > n) {
    *why = 6;
    return CLAB_EDOM;
  }
  const int by = bits / 8;
  if (blk != by * ch) blk = by * ch;  // note: a wrong block align is recomputed from bits and channels
  const long long nf = dlen / blk;  // a partial last frame is dropped
  info[0] = rate;
  info[1] = ch;
  info[2] = bits;
  info[3] = fmt;
  info[4] = static_cast<double>(nf);
  if (!x) return CLAB_OK;
  for (long long f = 0; f < nf; ++f) {
    double s = 0;
    for (int k = 0; k < ch; ++k) {
      const unsigned char *q = b + dat + f * blk + static_cast<long long>(k) * by;
      double v = 0;
      if (fmt == 3 && bits == 32) {
        const std::uint32_t u = u32(q);
        float fv;
        std::memcpy(&fv, &u, 4);
        v = fv;
      } else if (fmt == 3) {
        const std::uint64_t u = static_cast<std::uint64_t>(u32(q)) | static_cast<std::uint64_t>(u32(q + 4)) << 32;
        std::memcpy(&v, &u, 8);
      } else if (bits == 8) {
        v = (static_cast<double>(q[0]) - 128.0) / 128.0;
      } else if (bits == 16) {
        v = static_cast<std::int16_t>(u16(q)) / 32768.0;
      } else if (bits == 24) {
        std::int32_t w = static_cast<std::int32_t>(q[0] | q[1] << 8 | q[2] << 16);
        if (w & 0x800000) w -= 0x1000000;
        v = w / 8388608.0;
      } else {
        v = static_cast<std::int32_t>(u32(q)) / 2147483648.0;
      }
      s += v;
    }
    x[f] = s / ch;
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_spgrm(const double *x, long long n, int len, int hop, int nfft, double pre, double *P,
               double *win) CLAB_TRY {
  if (len < 2 || hop < 1 || n < len || !pow2(nfft) || nfft < len || !std::isfinite(pre)) return CLAB_EARG;
  for (long long t = 0; t < n; ++t) {
    if (!std::isfinite(x[t])) return CLAB_EDOM;
  }
  const long long nf = 1 + (n - len) / hop;
  const int nb = nfft / 2 + 1;
  for (int i = 0; i < len; ++i) win[i] = 0.54 - 0.46 * std::cos(kPi2 * i / (len - 1));
  std::vector<double> re(static_cast<std::size_t>(nfft)), im(static_cast<std::size_t>(nfft));
  for (long long f = 0; f < nf; ++f) {
    const long long s = f * hop;
    for (int i = 0; i < nfft; ++i) {
      re[i] = 0;
      im[i] = 0;
    }
    for (int i = 0; i < len; ++i) {
      const long long t = s + i;
      const double y = t == 0 ? x[0] : x[t] - pre * x[t - 1];
      re[i] = y * win[i];
    }
    fft(re.data(), im.data(), nfft, false);
    for (int k = 0; k < nb; ++k) P[f + nf * k] = re[k] * re[k] + im[k] * im[k];
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

// Regression slope over +-k frames of column j of a (nf rows), into column
// jo of o; frames past the ends repeat the end frames.
void delta(const double *a, int nf, int k, double *o) {
  double den = 0;
  for (int i = 1; i <= k; ++i) den += 2.0 * i * i;
  for (int t = 0; t < nf; ++t) {
    double s = 0;
    for (int i = 1; i <= k; ++i) {
      const int up = t + i < nf ? t + i : nf - 1, dn = t - i >= 0 ? t - i : 0;
      s += i * (a[up] - a[dn]);
    }
    o[t] = s / den;
  }
}

double mel(double f) { return 2595.0 * std::log10(1.0 + f / 700.0); }
double imel(double m) { return 700.0 * (std::pow(10.0, m / 2595.0) - 1.0); }

}  // namespace

int clab_mfccx(const double *P, int nf, int nb, double rate, int nfilt, double flo, double fhi, int ncep, int k,
               int ord, double *out, double *fb, double *lE) CLAB_TRY {
  if (nf < 1 || nb < 2 || nfilt < 2 || ncep < 1 || ncep >= nfilt || k < 1 || ord < 0 || ord > 2) return CLAB_EARG;
  if (!(rate > 0) || !(flo >= 0) || !(fhi > flo) || fhi > rate / 2) return CLAB_EARG;
  const long long np = static_cast<long long>(nf) * nb;
  for (long long i = 0; i < np; ++i) {
    if (!std::isfinite(P[i]) || P[i] < 0) return CLAB_EDOM;
  }
  const int nfft = 2 * (nb - 1);
  std::vector<double> e(static_cast<std::size_t>(nfilt) + 2);
  const double m0 = mel(flo), m1 = mel(fhi);
  for (int j = 0; j < nfilt + 2; ++j) e[j] = imel(m0 + j * (m1 - m0) / (nfilt + 1));
  for (int j = 0; j < nfilt; ++j) {
    const double a = e[j], b = e[j + 1], c = e[j + 2];
    for (int q = 0; q < nb; ++q) {
      const double f = q * rate / nfft;
      double w = 0;
      if (f >= a && f <= b) {
        w = (f - a) / (b - a);
      } else if (f > b && f <= c) {
        w = (c - f) / (c - b);
      }
      fb[j + static_cast<long long>(nfilt) * q] = w;
    }
  }
  for (int t = 0; t < nf; ++t) {
    for (int j = 0; j < nfilt; ++j) {
      double s = 0;
      for (int q = 0; q < nb; ++q) s += fb[j + static_cast<long long>(nfilt) * q] * P[t + static_cast<long long>(nf) * q];
      lE[t + static_cast<long long>(nf) * j] = std::log(s > 1e-300 ? s : 1e-300);
    }
  }
  const double sc = std::sqrt(2.0 / nfilt), pi = kPi2 / 2;
  for (int t = 0; t < nf; ++t) {
    for (int r = 1; r <= ncep; ++r) {
      double s = 0;
      for (int j = 0; j < nfilt; ++j) s += lE[t + static_cast<long long>(nf) * j] * std::cos(pi * r * (j + 0.5) / nfilt);
      out[t + static_cast<long long>(nf) * (r - 1)] = sc * s;
    }
  }
  for (int o = 1; o <= ord; ++o) {
    for (int r = 0; r < ncep; ++r) {
      delta(out + static_cast<long long>(nf) * (r + (o - 1) * ncep), nf, k,
            out + static_cast<long long>(nf) * (r + o * ncep));
    }
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_vadrm(const double *x, long long n, int len, int hop, double thr, double *db, int *keep) CLAB_TRY {
  if (len < 1 || hop < 1 || n < len || !(thr <= 0)) return CLAB_EARG;
  const long long nf = 1 + (n - len) / hop;
  double mx = 0;
  for (long long f = 0; f < nf; ++f) {
    double s = 0;
    for (int i = 0; i < len; ++i) {
      const double v = x[f * hop + i];
      if (!std::isfinite(v)) return CLAB_EDOM;
      s += v * v;
    }
    db[f] = std::sqrt(s / len);
    if (db[f] > mx) mx = db[f];
  }
  if (!(mx > 0)) return CLAB_EDOM;
  for (long long f = 0; f < nf; ++f) {
    db[f] = db[f] > 0 ? 20 * std::log10(db[f] / mx) : -HUGE_VAL;
    keep[f] = db[f] >= thr;
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_cepnm(const double *x, int n, int d, int mthd, int win, double *out) CLAB_TRY {
  if (n < 1 || d < 1 || mthd < 0 || mthd > 2 || win < 0 || (win > 0 && win % 2 == 0)) return CLAB_EARG;
  const long long nd = static_cast<long long>(n) * d;
  for (long long i = 0; i < nd; ++i) {
    if (!std::isfinite(x[i])) return CLAB_EDOM;
  }
  const int h = win > 0 ? win / 2 : n;
  for (int j = 0; j < d; ++j) {
    const double *a = x + static_cast<long long>(n) * j;
    double *o = out + static_cast<long long>(n) * j;
    for (int t = 0; t < n; ++t) {
      const int lo = t - h > 0 ? t - h : 0, hi = t + h < n - 1 ? t + h : n - 1;
      const int N = hi - lo + 1;
      if (mthd == 2) {
        int below = 0, eq = 0;
        for (int s = lo; s <= hi; ++s) {
          below += a[s] < a[t];
          eq += a[s] == a[t];
        }
        const double r = below + (eq + 1) / 2.0;
        o[t] = svk::qnorm((r - 0.5) / N);
        continue;
      }
      double m = 0;
      for (int s = lo; s <= hi; ++s) m += a[s];
      m /= N;
      if (mthd == 0) {
        o[t] = a[t] - m;
        continue;
      }
      double v = 0;
      for (int s = lo; s <= hi; ++s) v += (a[s] - m) * (a[s] - m);
      v /= N;
      if (!(v > 0)) return CLAB_EDOM;
      o[t] = (a[t] - m) / std::sqrt(v);
    }
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
