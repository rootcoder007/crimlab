// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, shoeprint images (Wiesner, Kaplan-Damary, Eltzner and
// Huckemann 2021, Handbook of Forensic Statistics ch. 17): PGM/PPM files
// held in memory (clab_pnmrd), preprocessing with global or local
// contrast and Gaussian and Laplacian filters (clab_shprep), thresholds by
// minimum cross entropy and Otsu (clab_thrbin), connected regions
// (clab_cclab), single-linkage clusters of regions (clab_rgsl) and
// candidates for accidentals and wear (clab_shacc). Images are h by w,
// column major (R's matrices: row 0 at the top). No file is opened here.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "sgnl.h"
#include "svk.h"

namespace {

bool ws(unsigned char ch) { return ch == ' ' || ch == '\t' || ch == '\n' || ch == '\r' || ch == '\v' || ch == '\f'; }

// Skip white space and comments; read one decimal number (at most 9
// digits). false at the end or on another character.
bool pnum(const unsigned char *b, long long n, long long &p, long long &v) {
  for (;;) {
    while (p < n && ws(b[p])) ++p;
    if (p < n && b[p] == '#') {
      while (p < n && b[p] != '\n' && b[p] != '\r') ++p;
      continue;
    }
    break;
  }
  if (p >= n || b[p] < '0' || b[p] > '9') return false;
  v = 0;
  int k = 0;
  while (p < n && b[p] >= '0' && b[p] <= '9') {
    if (++k > 9) return false;
    v = v * 10 + (b[p++] - '0');
  }
  return true;
}

}  // namespace

int clab_pnmrd(const unsigned char *b, long long n, double *img, double *info, int *why) CLAB_TRY {
  *why = 0;
  if (n < 3 || b[0] != 'P' || b[1] < '1' || b[1] > '7') {
    *why = 1;
    return CLAB_EDOM;
  }
  const int t = b[1] - '0';
  if (t != 2 && t != 3 && t != 5 && t != 6) {
    *why = 2;
    return CLAB_EDOM;
  }
  long long p = 2, w = 0, h = 0, mx = 0;
  if (!pnum(b, n, p, w) || !pnum(b, n, p, h) || !pnum(b, n, p, mx)) {
    *why = 3;
    return CLAB_EDOM;
  }
  if (w < 1 || h < 1 || mx < 1 || mx > 65535 || w * h > 4503599627370496LL / 3) {
    *why = 3;
    return CLAB_EDOM;
  }
  const int ch = (t == 3 || t == 6) ? 3 : 1;
  info[0] = static_cast<double>(w);
  info[1] = static_cast<double>(h);
  info[2] = static_cast<double>(mx);
  info[3] = ch;
  const long long np = w * h;
  const int by = mx > 255 ? 2 : 1;
  if (t >= 5) {
    if (p >= n || !ws(b[p])) {
      *why = 3;
      return CLAB_EDOM;
    }
    ++p;  // the single white space after maxval
    if (n - p < np * ch * by) {
      *why = 4;
      return CLAB_EDOM;
    }
  }
  if (!img) return CLAB_OK;
  static const double lw[3] = {0.299, 0.587, 0.114};  // ITU-R BT.601 luma
  for (long long k = 0; k < np; ++k) {  // k runs along rows of the file
    double g = 0;
    for (int c = 0; c < ch; ++c) {
      long long v = 0;
      if (t >= 5) {
        v = by == 2 ? (static_cast<long long>(b[p]) << 8 | b[p + 1]) : b[p];
        p += by;
      } else if (!pnum(b, n, p, v)) {
        *why = 4;
        return CLAB_EDOM;
      }
      if (v > mx) {
        *why = 5;
        return CLAB_EDOM;
      }
      g += (ch == 3 ? lw[c] : 1.0) * static_cast<double>(v);
    }
    const long long r = k / w, cl = k % w;
    img[r + h * cl] = g / static_cast<double>(mx);
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

double at(const std::vector<double> &a, int h, int w, int r, int c) {
  r = r < 0 ? 0 : (r >= h ? h - 1 : r);
  c = c < 0 ? 0 : (c >= w ? w - 1 : c);
  return a[r + static_cast<std::size_t>(h) * c];
}

// Separable Gaussian smoothing (radius ceil(3 sig), weights summing to 1,
// edges replicated).
void gsm(std::vector<double> &a, int h, int w, double sig) {
  const int R = static_cast<int>(std::ceil(3 * sig));
  std::vector<double> k(2 * R + 1);
  double s = 0;
  for (int i = -R; i <= R; ++i) s += k[i + R] = std::exp(-0.5 * i * i / (sig * sig));
  for (double &e : k) e /= s;
  std::vector<double> t(a.size());
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      double v = 0;
      for (int i = -R; i <= R; ++i) v += k[i + R] * at(a, h, w, r + i, c);
      t[r + static_cast<std::size_t>(h) * c] = v;
    }
  }
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      double v = 0;
      for (int i = -R; i <= R; ++i) v += k[i + R] * at(t, h, w, r, c + i);
      a[r + static_cast<std::size_t>(h) * c] = v;
    }
  }
}

// Laplacian sharpening a - m * (4-neighbour Laplacian), edges replicated.
void lsh(std::vector<double> &a, int h, int w, double m) {
  std::vector<double> t(a);
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      const double v = t[r + static_cast<std::size_t>(h) * c];
      const double l = at(t, h, w, r - 1, c) + at(t, h, w, r + 1, c) + at(t, h, w, r, c - 1) + at(t, h, w, r, c + 1) - 4 * v;
      a[r + static_cast<std::size_t>(h) * c] = v - m * l;
    }
  }
}

// The brightness limits of one block (the d_min rule and the range [0, 1]).
void blim(double mn, double mx, double me, double dmin, double &lo, double &hi) {
  hi = std::min(mx, 2 * me - mn);
  lo = mn;
  if (hi - lo >= dmin) return;
  const double p = (hi + mn + dmin) / 2, q = (hi + mn - dmin) / 2;
  hi = p;
  lo = q;
  if (hi > 1) {
    hi = 1;
    lo = 1 - dmin;
  } else if (lo < 0) {
    lo = 0;
    hi = dmin;
  }
}

}  // namespace

int clab_shprep(const double *I, int h, int w, int inv, int mthd, int blk, double dmin, double L, double sig,
                double lap, int ord, double *out, double *lo, double *hi, int *invd) CLAB_TRY {
  if (h < 1 || w < 1 || inv < -1 || inv > 1 || mthd < 0 || mthd > 2 || blk < 1 || !(dmin > 0) || dmin > 1 ||
      !(L > 0) || !(sig >= 0) || !(lap >= 0) || ord < 0 || ord > 1) {
    return CLAB_EARG;
  }
  const std::size_t N = static_cast<std::size_t>(h) * w;
  std::vector<double> a(I, I + N);
  for (double e : a) {
    if (!(e >= 0 && e <= 1)) return CLAB_EDOM;
  }
  if (inv < 0) {  // background = the majority: invert when the median is above mid-range
    std::vector<double> s(a);
    std::nth_element(s.begin(), s.begin() + N / 2, s.end());
    const double md = s[N / 2];
    const auto mm = std::minmax_element(a.begin(), a.end());
    inv = md > (*mm.first + *mm.second) / 2;
  }
  *invd = inv;
  if (inv) {
    for (double &e : a) e = 1 - e;
  }
  for (std::size_t k = 0; k < N; ++k) {
    lo[k] = 0;
    hi[k] = 1;
  }
  if (mthd > 0) {
    const int bs = mthd == 1 ? std::max(h, w) : blk;
    const int nr = (h + bs - 1) / bs, nc = (w + bs - 1) / bs;
    std::vector<double> bl, bh, br, bc;
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nc; ++j) {
        const int r0 = i * bs, r1 = std::min(h, r0 + bs) - 1, c0 = j * bs, c1 = std::min(w, c0 + bs) - 1;
        double mn = HUGE_VAL, mx = -HUGE_VAL, sm = 0;
        for (int c = c0; c <= c1; ++c) {
          for (int r = r0; r <= r1; ++r) {
            const double v = a[r + static_cast<std::size_t>(h) * c];
            mn = std::min(mn, v);
            mx = std::max(mx, v);
            sm += v;
          }
        }
        double l, u;
        blim(mn, mx, sm / ((r1 - r0 + 1.0) * (c1 - c0 + 1.0)), dmin, l, u);
        bl.push_back(l);
        bh.push_back(u);
        br.push_back((r0 + r1) / 2.0);
        bc.push_back((c0 + c1) / 2.0);
      }
    }
    for (int c = 0; c < w; ++c) {
      for (int r = 0; r < h; ++r) {
        const std::size_t k = r + static_cast<std::size_t>(h) * c;
        if (bl.size() == 1) {
          lo[k] = bl[0];
          hi[k] = bh[0];
          continue;
        }
        double sw = 0, sl = 0, su = 0;
        for (std::size_t b = 0; b < bl.size(); ++b) {
          const double d2 = (r - br[b]) * (r - br[b]) + (c - bc[b]) * (c - bc[b]);
          const double e = std::exp(-d2 / (2 * L * L));
          sw += e;
          sl += e * bl[b];
          su += e * bh[b];
        }
        if (!(sw > 0)) return CLAB_EDOM;  // L far too small for the block size
        lo[k] = sl / sw;
        hi[k] = su / sw;
      }
    }
    for (std::size_t k = 0; k < N; ++k) a[k] = (a[k] - lo[k]) / (hi[k] - lo[k]);
  }
  for (int s = 0; s < 2; ++s) {
    if ((s == 0) == (ord == 0)) {
      if (sig > 0) gsm(a, h, w, sig);
    } else if (lap > 0) {
      lsh(a, h, w, lap);
    }
  }
  for (std::size_t k = 0; k < N; ++k) out[k] = std::min(1.0, std::max(0.0, a[k]));
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_thrbin(const double *I, long long N, int mthd, int *bin, double *crit, double *thr) CLAB_TRY {
  if (N < 1 || mthd < 0 || mthd > 1) return CLAB_EARG;
  std::vector<double> hs(257, 0.0);
  for (long long k = 0; k < N; ++k) {
    if (!(I[k] >= 0 && I[k] <= 1)) return CLAB_EDOM;
    hs[static_cast<int>(std::floor(I[k] * 255)) + 1] += 1;
  }
  // prefix sums of h_i and i h_i
  std::vector<double> c0(258, 0.0), c1(258, 0.0);
  for (int i = 1; i <= 256; ++i) {
    c0[i + 1] = c0[i] + hs[i];
    c1[i + 1] = c1[i] + i * hs[i];
  }
  int best = 0;
  double bv = 0;
  for (int t = 2; t <= 256; ++t) {
    const double n1 = c0[t], n2 = c0[257] - c0[t], s1 = c1[t], s2 = c1[257] - c1[t];
    double v = NAN;
    if (n1 > 0 && n2 > 0) {
      const double m1 = s1 / n1, m2 = s2 / n2;
      if (mthd == 0) {
        v = -s1 * std::log(m1) - s2 * std::log(m2);
      } else {
        const double w1 = n1 / N, w2 = n2 / N;
        v = w1 * w2 * (m1 - m2) * (m1 - m2);
      }
      if (best == 0 || (mthd == 0 ? v < bv : v > bv)) {
        best = t;
        bv = v;
      }
    }
    crit[t - 2] = v;
  }
  if (best == 0) return CLAB_EDOM;
  for (long long k = 0; k < N; ++k) bin[k] = static_cast<int>(std::floor(I[k] * 255)) + 1 >= best;
  *thr = (best - 1) / 255.0;
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
