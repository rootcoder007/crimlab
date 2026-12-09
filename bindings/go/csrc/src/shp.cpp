// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, shoeprint images (Wiesner, Kaplan-Damary, Eltzner and
// Huckemann 2020, Handbook of Forensic Statistics ch. 17): PGM/PPM files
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

int clab_cclab(const int *bin, int h, int w, int conn, int *lab, int *K) CLAB_TRY {
  if (h < 1 || w < 1 || (conn != 4 && conn != 8)) return CLAB_EARG;
  const long long N = static_cast<long long>(h) * w;
  for (long long k = 0; k < N; ++k) lab[k] = 0;
  int nk = 0;
  std::vector<long long> st;
  for (long long k = 0; k < N; ++k) {
    if (!bin[k] || lab[k]) continue;
    lab[k] = ++nk;
    st.assign(1, k);
    while (!st.empty()) {
      const long long q = st.back();
      st.pop_back();
      const int r = static_cast<int>(q % h), c = static_cast<int>(q / h);
      for (int dc = -1; dc <= 1; ++dc) {
        for (int dr = -1; dr <= 1; ++dr) {
          if ((dr == 0 && dc == 0) || (conn == 4 && dr != 0 && dc != 0)) continue;
          const int rr = r + dr, cc = c + dc;
          if (rr < 0 || rr >= h || cc < 0 || cc >= w) continue;
          const long long p = rr + static_cast<long long>(h) * cc;
          if (bin[p] && !lab[p]) {
            lab[p] = nk;
            st.push_back(p);
          }
        }
      }
    }
  }
  *K = nk;
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

// Area of the convex hull of points (x, y) by the monotone chain.
double hullarea(std::vector<std::pair<double, double>> &p) {
  std::sort(p.begin(), p.end());
  p.erase(std::unique(p.begin(), p.end()), p.end());
  const std::size_t n = p.size();
  if (n < 3) return 0;
  auto cr = [](const std::pair<double, double> &o, const std::pair<double, double> &a,
               const std::pair<double, double> &b) {
    return (a.first - o.first) * (b.second - o.second) - (a.second - o.second) * (b.first - o.first);
  };
  std::vector<std::pair<double, double>> hl(2 * n);
  std::size_t k = 0;
  for (std::size_t i = 0; i < n; ++i) {
    while (k >= 2 && cr(hl[k - 2], hl[k - 1], p[i]) <= 0) --k;
    hl[k++] = p[i];
  }
  for (std::size_t i = n - 1, t = k + 1; i-- > 0;) {
    while (k >= t && cr(hl[k - 2], hl[k - 1], p[i]) <= 0) --k;
    hl[k++] = p[i];
  }
  double a = 0;
  for (std::size_t i = 0; i + 1 < k; ++i) a += hl[i].first * hl[i + 1].second - hl[i + 1].first * hl[i].second;
  return std::fabs(a) / 2;
}

}  // namespace

int clab_ccstat(const int *lab, int h, int w, int K, double *st) CLAB_TRY {
  if (h < 1 || w < 1 || K < 0) return CLAB_EARG;
  const std::size_t KK = static_cast<std::size_t>(K);
  std::vector<double> n(KK, 0.0), sr(KK, 0.0), sc(KK, 0.0);
  std::vector<int> r0(KK, h), r1(KK, -1), c0(KK, w), c1(KK, -1);
  // per region and row: the leftmost and rightmost columns (enough for the hull)
  std::vector<std::vector<std::pair<double, double>>> pts(KK);
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      const int l = lab[r + static_cast<long long>(h) * c];
      if (l < 0 || l > K) return CLAB_EARG;
      if (!l) continue;
      const std::size_t i = static_cast<std::size_t>(l - 1);
      n[i] += 1;
      sr[i] += r;
      sc[i] += c;
      r0[i] = std::min(r0[i], r);
      r1[i] = std::max(r1[i], r);
      c0[i] = std::min(c0[i], c);
      c1[i] = std::max(c1[i], c);
    }
  }
  for (int r = 0; r < h; ++r) {
    std::vector<int> first(KK, -1), last(KK, -1);
    for (int c = 0; c < w; ++c) {
      const int l = lab[r + static_cast<long long>(h) * c];
      if (!l) continue;
      if (first[l - 1] < 0) first[l - 1] = c;
      last[l - 1] = c;
    }
    for (std::size_t i = 0; i < KK; ++i) {
      if (first[i] < 0) continue;
      for (double dr : {-0.5, 0.5}) {
        pts[i].push_back({r + dr, first[i] - 0.5});
        pts[i].push_back({r + dr, last[i] + 0.5});
      }
    }
  }
  for (std::size_t i = 0; i < KK; ++i) {
    const double ha = hullarea(pts[i]);
    const double v[9] = {n[i], sr[i] / n[i], sc[i] / n[i], double(r0[i]), double(r1[i]), double(c0[i]), double(c1[i]),
                         ha, n[i] / ha};
    for (int j = 0; j < 9; ++j) st[i + KK * j] = v[j];
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_rgsl(const int *lab, int h, int w, int K, double *hc, int *memb, double *mst) CLAB_TRY {
  if (h < 1 || w < 1 || K < 1) return CLAB_EARG;
  // boundary pixels of each region (a 4-neighbour outside the region or
  // the image): the least distance between two regions is attained there
  std::vector<std::vector<std::pair<int, int>>> bd(static_cast<std::size_t>(K));
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      const int l = lab[r + static_cast<long long>(h) * c];
      if (l < 0 || l > K) return CLAB_EARG;
      if (!l) continue;
      bool e = r == 0 || c == 0 || r == h - 1 || c == w - 1;
      if (!e) {
        e = lab[r - 1 + static_cast<long long>(h) * c] != l || lab[r + 1 + static_cast<long long>(h) * c] != l ||
            lab[r + static_cast<long long>(h) * (c - 1)] != l || lab[r + static_cast<long long>(h) * (c + 1)] != l;
      }
      if (e) bd[l - 1].push_back({r, c});
    }
  }
  for (const auto &v : bd) {
    if (v.empty()) return CLAB_EARG;
  }
  const std::size_t KK = static_cast<std::size_t>(K);
  std::vector<double> D(KK * KK, 0.0);
  for (std::size_t i = 0; i < KK; ++i) {
    kutil::intr(static_cast<double>(KK - i));
    for (std::size_t j = i + 1; j < KK; ++j) {
      double m = HUGE_VAL;
      for (const auto &a : bd[i]) {
        for (const auto &b : bd[j]) {
          const double dr = a.first - b.first, dc = a.second - b.second;
          m = std::min(m, dr * dr + dc * dc);
        }
      }
      D[i + KK * j] = D[j + KK * i] = std::sqrt(m);
    }
  }
  // Prim from region 1
  std::vector<double> best(KK, HUGE_VAL);
  std::vector<int> from(KK, -1);
  std::vector<char> in(KK, 0);
  std::vector<double> el;
  std::vector<int> ea, eb;
  int cur = 0;
  in[0] = 1;
  for (std::size_t s = 1; s < KK; ++s) {
    for (std::size_t j = 0; j < KK; ++j) {
      if (!in[j] && D[cur + KK * j] < best[j]) {
        best[j] = D[cur + KK * j];
        from[j] = cur;
      }
    }
    int nx = -1;
    for (std::size_t j = 0; j < KK; ++j) {
      if (!in[j] && (nx < 0 || best[j] < best[nx])) nx = static_cast<int>(j);
    }
    in[nx] = 1;
    ea.push_back(from[nx]);
    eb.push_back(nx);
    el.push_back(best[nx]);
    cur = nx;
  }
  const std::size_t ne = el.size();
  for (std::size_t e = 0; e < ne; ++e) {
    mst[e] = ea[e] + 1;
    mst[e + ne] = eb[e] + 1;
    mst[e + 2 * ne] = el[e];
  }
  double cut = *hc;
  if (!(cut > 0) || !std::isfinite(cut)) {
    cut = 0;
    if (ne >= 2) {
      std::vector<double> s(el);
      std::sort(s.begin(), s.end());
      double g = -1;
      for (std::size_t e = 0; e + 1 < ne; ++e) {
        if (s[e + 1] - s[e] > g) {
          g = s[e + 1] - s[e];
          cut = (s[e] + s[e + 1]) / 2;
        }
      }
    }
  }
  *hc = cut;
  // components by union-find over the edges below the cut
  std::vector<int> par(KK);
  for (std::size_t i = 0; i < KK; ++i) par[i] = static_cast<int>(i);
  auto root = [&](int x) {
    while (par[x] != x) x = par[x] = par[par[x]];
    return x;
  };
  for (std::size_t e = 0; e < ne; ++e) {
    if (el[e] < cut) {
      const int a = root(ea[e]), b = root(eb[e]);
      if (a != b) par[std::max(a, b)] = std::min(a, b);
    }
  }
  std::vector<int> id(KK, 0);
  int nc = 0;
  for (std::size_t i = 0; i < KK; ++i) {
    const int r = root(static_cast<int>(i));
    if (!id[r]) id[r] = ++nc;
    memb[i] = id[r];
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

using Pt = std::pair<double, double>;

// The convex hull of p, counter-clockwise, first point not repeated.
std::vector<Pt> hullpts(std::vector<Pt> p) {
  std::sort(p.begin(), p.end());
  p.erase(std::unique(p.begin(), p.end()), p.end());
  const std::size_t n = p.size();
  if (n < 3) return p;
  auto cr = [](const Pt &o, const Pt &a, const Pt &b) {
    return (a.first - o.first) * (b.second - o.second) - (a.second - o.second) * (b.first - o.first);
  };
  std::vector<Pt> hl(2 * n);
  std::size_t k = 0;
  for (std::size_t i = 0; i < n; ++i) {
    while (k >= 2 && cr(hl[k - 2], hl[k - 1], p[i]) <= 0) --k;
    hl[k++] = p[i];
  }
  for (std::size_t i = n - 1, t = k + 1; i-- > 0;) {
    while (k >= t && cr(hl[k - 2], hl[k - 1], p[i]) <= 0) --k;
    hl[k++] = p[i];
  }
  hl.resize(k - 1);
  return hl;
}

bool inhull(const std::vector<Pt> &H, double r, double c) {
  const std::size_t n = H.size();
  for (std::size_t i = 0; i < n; ++i) {
    const Pt &a = H[i], &b = H[(i + 1) % n];
    if ((b.first - a.first) * (c - a.second) - (b.second - a.second) * (r - a.first) < -1e-9) return false;
  }
  return true;
}

}  // namespace

int clab_shacc(const int *lab, int h, int w, int K, int shape, int minpx, int *cand, int *typ, int *own,
               int *nc) CLAB_TRY {
  if (h < 1 || w < 1 || K < 0 || shape < 0 || shape > 1 || minpx < 1) return CLAB_EARG;
  const long long N = static_cast<long long>(h) * w;
  std::vector<std::vector<long long>> px(static_cast<std::size_t>(K));
  for (long long k = 0; k < N; ++k) {
    cand[k] = 0;
    typ[k] = 0;
    own[k] = 0;
    if (lab[k] < 0 || lab[k] > K) return CLAB_EARG;
    if (lab[k]) px[lab[k] - 1].push_back(k);
  }
  int nk = 0;
  std::vector<long long> stk;
  for (int l = 1; l <= K; ++l) {
    const auto &P = px[l - 1];
    if (P.empty()) continue;
    double mr = 0, mc = 0;
    int r0 = h, r1 = -1, c0 = w, c1 = -1;
    for (long long k : P) {
      const int r = static_cast<int>(k % h), c = static_cast<int>(k / h);
      mr += r;
      mc += c;
      r0 = std::min(r0, r);
      r1 = std::max(r1, r);
      c0 = std::min(c0, c);
      c1 = std::max(c1, c);
    }
    const double n = static_cast<double>(P.size());
    mr /= n;
    mc /= n;
    std::vector<Pt> H;
    double srr = 1.0 / 12, scc = 1.0 / 12, src = 0;
    if (shape == 0) {
      std::vector<Pt> q;
      for (long long k : P) {
        const double r = static_cast<double>(k % h), c = static_cast<double>(k / h);
        for (double dr : {-0.5, 0.5}) {
          for (double dc : {-0.5, 0.5}) q.push_back({r + dr, c + dc});
        }
      }
      H = hullpts(q);
    } else {
      for (long long k : P) {
        const double dr = static_cast<double>(k % h) - mr, dc = static_cast<double>(k / h) - mc;
        srr += dr * dr / n;
        scc += dc * dc / n;
        src += dr * dc / n;
      }
      // the box: the region's and the ellipse's extents together
      r0 = std::min(r0, std::max(0, static_cast<int>(std::floor(mr - 2 * std::sqrt(srr)))));
      r1 = std::max(r1, std::min(h - 1, static_cast<int>(std::ceil(mr + 2 * std::sqrt(srr)))));
      c0 = std::min(c0, std::max(0, static_cast<int>(std::floor(mc - 2 * std::sqrt(scc)))));
      c1 = std::max(c1, std::min(w - 1, static_cast<int>(std::ceil(mc + 2 * std::sqrt(scc)))));
    }
    const double det = srr * scc - src * src;
    // mark the box: 1 missing, 2 excess
    const int bh = r1 - r0 + 1, bw = c1 - c0 + 1;
    std::vector<char> m(static_cast<std::size_t>(bh) * bw, 0);
    for (int c = c0; c <= c1; ++c) {
      for (int r = r0; r <= r1; ++r) {
        bool in;
        if (shape == 0) {
          in = inhull(H, r, c);
        } else {
          const double dr = r - mr, dc = c - mc;
          in = (scc * dr * dr - 2 * src * dr * dc + srr * dc * dc) / det <= 4;
        }
        const long long k = r + static_cast<long long>(h) * c;
        char v = 0;
        if (in && lab[k] == 0 && own[k] == 0) v = 1;
        if (!in && lab[k] == l) v = 2;
        m[(r - r0) + static_cast<std::size_t>(bh) * (c - c0)] = v;
      }
    }
    // 8-connected groups of each type in the box
    std::vector<long long> grp;
    for (std::size_t s = 0; s < m.size(); ++s) {
      const char t = m[s];
      if (t != 1 && t != 2) continue;
      grp.clear();
      stk.assign(1, static_cast<long long>(s));
      m[s] = static_cast<char>(t + 2);  // visited
      while (!stk.empty()) {
        const long long q = stk.back();
        stk.pop_back();
        grp.push_back(q);
        const int r = static_cast<int>(q % bh), c = static_cast<int>(q / bh);
        for (int dc = -1; dc <= 1; ++dc) {
          for (int dr = -1; dr <= 1; ++dr) {
            const int rr = r + dr, cc = c + dc;
            if (rr < 0 || rr >= bh || cc < 0 || cc >= bw) continue;
            const std::size_t u = rr + static_cast<std::size_t>(bh) * cc;
            if (m[u] == t) {
              m[u] = static_cast<char>(t + 2);
              stk.push_back(static_cast<long long>(u));
            }
          }
        }
      }
      if (static_cast<int>(grp.size()) < minpx) continue;
      ++nk;
      for (long long q : grp) {
        const long long k = (r0 + q % bh) + static_cast<long long>(h) * (c0 + q / bh);
        cand[k] = nk;
        typ[k] = t;
        own[k] = l;
      }
    }
  }
  *nc = nk;
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_shaccst(const int *cand, const int *typ, const int *own, int h, int w, int nc, double *st) CLAB_TRY {
  if (h < 1 || w < 1 || nc < 0) return CLAB_EARG;
  const std::size_t K = static_cast<std::size_t>(nc);
  std::vector<double> n(K, 0.0), sr(K, 0.0), sc(K, 0.0), srr(K, 0.0), scc(K, 0.0), src(K, 0.0), rg(K, 0.0),
      ty(K, 0.0);
  for (int c = 0; c < w; ++c) {
    for (int r = 0; r < h; ++r) {
      const long long k = r + static_cast<long long>(h) * c;
      const int l = cand[k];
      if (l < 0 || l > nc) return CLAB_EARG;
      if (!l) continue;
      const std::size_t i = static_cast<std::size_t>(l - 1);
      n[i] += 1;
      sr[i] += r;
      sc[i] += c;
      srr[i] += static_cast<double>(r) * r;
      scc[i] += static_cast<double>(c) * c;
      src[i] += static_cast<double>(r) * c;
      rg[i] = own[k];
      ty[i] = typ[k];
    }
  }
  for (std::size_t i = 0; i < K; ++i) {
    const double mr = sr[i] / n[i], mc = sc[i] / n[i];
    const double vr = srr[i] / n[i] - mr * mr + 1.0 / 12, vc = scc[i] / n[i] - mc * mc + 1.0 / 12;
    const double cv = src[i] / n[i] - mr * mc;
    // image y axis upwards: y = -row, so cov(x, y) = -cov(col, row)
    double th = 0.5 * std::atan2(-2 * cv, vc - vr) * 180 / 3.14159265358979323846;
    if (th <= -90) th += 180;
    const double tr = vr + vc, dd = std::sqrt((vr - vc) * (vr - vc) + 4 * cv * cv);
    const double v[7] = {rg[i], ty[i], n[i], mr, mc, th, std::sqrt((tr + dd) / (tr - dd))};
    for (int j = 0; j < 7; ++j) st[i + K * j] = v[j];
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

// In-place 2-D DFT of an h by w complex image (column major) by the 1-D
// FFT along columns, then rows.
void fft2(std::vector<double> &re, std::vector<double> &im, int h, int w, int inv) {
  std::vector<double> tr(static_cast<std::size_t>(w)), ti(static_cast<std::size_t>(w));
  for (int c = 0; c < w; ++c) clab_fft(re.data() + static_cast<std::size_t>(h) * c, im.data() + static_cast<std::size_t>(h) * c, h, inv);
  for (int r = 0; r < h; ++r) {
    for (int c = 0; c < w; ++c) {
      tr[c] = re[r + static_cast<std::size_t>(h) * c];
      ti[c] = im[r + static_cast<std::size_t>(h) * c];
    }
    clab_fft(tr.data(), ti.data(), w, inv);
    for (int c = 0; c < w; ++c) {
      re[r + static_cast<std::size_t>(h) * c] = tr[c];
      im[r + static_cast<std::size_t>(h) * c] = ti[c];
    }
  }
}

}  // namespace

int clab_phcorr(const double *a, const double *b, int h, int w, int mthd, double *s, double *pk) CLAB_TRY {
  if (h < 1 || w < 1 || (h & (h - 1)) || (w & (w - 1)) || mthd < 0 || mthd > 1) return CLAB_EARG;
  const std::size_t N = static_cast<std::size_t>(h) * w;
  double ma = 0, mb = 0;
  for (std::size_t k = 0; k < N; ++k) {
    if (!std::isfinite(a[k]) || !std::isfinite(b[k])) return CLAB_EDOM;
    ma += a[k];
    mb += b[k];
  }
  ma /= N;
  mb /= N;
  std::vector<double> ar(N), ai(N, 0.0), br(N), bi(N, 0.0);
  double va = 0, vb = 0;
  for (std::size_t k = 0; k < N; ++k) {
    ar[k] = a[k] - ma;
    br[k] = b[k] - mb;
    va += ar[k] * ar[k];
    vb += br[k] * br[k];
  }
  if (mthd == 0 && (!(va > 0) || !(vb > 0))) return CLAB_EDOM;
  if (mthd == 1) {  // the phase does not depend on the means except at frequency 0
    for (std::size_t k = 0; k < N; ++k) {
      ar[k] = a[k];
      br[k] = b[k];
    }
  }
  fft2(ar, ai, h, w, 0);
  fft2(br, bi, h, w, 0);
  double mx = 0;
  for (std::size_t k = 0; k < N; ++k) {  // A conj(B)
    const double r = ar[k] * br[k] + ai[k] * bi[k], i = ai[k] * br[k] - ar[k] * bi[k];
    ar[k] = r;
    ai[k] = i;
    mx = std::max(mx, std::hypot(r, i));
  }
  if (mthd == 1) {
    for (std::size_t k = 0; k < N; ++k) {
      const double m = std::hypot(ar[k], ai[k]);
      if (m < 1e-12 * mx || !(m > 0)) {
        ar[k] = 0;
        ai[k] = 0;
      } else {
        ar[k] /= m;
        ai[k] /= m;
      }
    }
  }
  fft2(ar, ai, h, w, 1);
  // the inverse is unnormalised: N times the circular correlation
  const double dn = static_cast<double>(N);
  const double sc = mthd == 0 ? dn * dn * std::sqrt(va / dn) * std::sqrt(vb / dn) : dn;
  std::size_t bk = 0;
  for (std::size_t k = 0; k < N; ++k) {
    s[k] = ar[k] / sc;
    if (s[k] > s[bk]) bk = k;
  }
  pk[0] = s[bk];
  pk[1] = static_cast<double>(bk % h);
  pk[2] = static_cast<double>(bk / h);
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

// Bilinear value of m (n by n, column major) at (r, c); 0 outside, or
// `out` when given.
double bil(const std::vector<double> &m, int n, double r, double c, double out) {
  const double r0 = std::floor(r), c0 = std::floor(c);
  if (r0 < -1 || c0 < -1 || r0 > n - 1 || c0 > n - 1) return out;
  const double fr = r - r0, fc = c - c0;
  auto g = [&](double i, double j) {
    if (i < 0 || j < 0 || i > n - 1 || j > n - 1) return out;
    return m[static_cast<std::size_t>(i) + static_cast<std::size_t>(n) * static_cast<std::size_t>(j)];
  };
  return (1 - fr) * (1 - fc) * g(r0, c0) + fr * (1 - fc) * g(r0 + 1, c0) + (1 - fr) * fc * g(r0, c0 + 1) +
         fr * fc * g(r0 + 1, c0 + 1);
}

double hann(int i, int n) { return 0.5 - 0.5 * std::cos(6.283185307179586 * i / n); }

// The Hann-windowed centred copy of x (n by n).
std::vector<double> wnd(const double *x, int n) {
  const std::size_t N = static_cast<std::size_t>(n) * n;
  double m = 0;
  for (std::size_t k = 0; k < N; ++k) m += x[k];
  m /= static_cast<double>(N);
  std::vector<double> o(N);
  for (int c = 0; c < n; ++c) {
    kutil::intr(static_cast<double>(n));
    for (int r = 0; r < n; ++r) o[r + static_cast<std::size_t>(n) * c] = (x[r + static_cast<std::size_t>(n) * c] - m) * hann(r, n) * hann(c, n);
  }
  return o;
}

// log(1 + |DFT|) of the windowed image, centred (fftshift), resampled on
// the log-polar grid (na angles by nr radii).
std::vector<double> lpol(const double *x, int n, int na, int nr) {
  std::vector<double> re = wnd(x, n), im(re.size(), 0.0);
  fft2(re, im, n, n, 0);
  std::vector<double> M(re.size());
  const int h = n / 2;
  for (int c = 0; c < n; ++c) {
    kutil::intr(static_cast<double>(n));
    for (int r = 0; r < n; ++r) {
      const std::size_t k = r + static_cast<std::size_t>(n) * c;
      M[(r + h) % n + static_cast<std::size_t>(n) * ((c + h) % n)] = std::log1p(std::hypot(re[k], im[k]));
    }
  }
  std::vector<double> L(static_cast<std::size_t>(na) * nr);
  const double lr = std::log(h - 1.0), pi = 3.14159265358979323846;
  for (int j = 0; j < nr; ++j) {
    const double rho = std::exp(j * lr / nr);
    for (int i = 0; i < na; ++i) {
      const double t = pi * i / na;
      L[i + static_cast<std::size_t>(na) * j] = bil(M, n, h + rho * std::sin(t), h + rho * std::cos(t), 0);
    }
  }
  return L;
}

// Parabolic refinement of a peak at index i of three values (circular).
double parab(double lo, double mid, double hi) {
  const double d = lo - 2 * mid + hi;
  return d < 0 ? 0.5 * (lo - hi) / d : 0;
}

}  // namespace

int clab_fmreg(const double *a, const double *b, int n, int na, int nr, double *est, double *bw) CLAB_TRY {
  auto p2 = [](int v) { return v >= 4 && (v & (v - 1)) == 0; };
  if (!p2(n) || !p2(na) || !p2(nr)) return CLAB_EARG;
  const std::size_t N = static_cast<std::size_t>(n) * n;
  for (std::size_t k = 0; k < N; ++k) {
    if (!std::isfinite(a[k]) || !std::isfinite(b[k])) return CLAB_EDOM;
  }
  const auto ra = std::minmax_element(a, a + N), rb = std::minmax_element(b, b + N);
  if (!(*ra.second > *ra.first) || !(*rb.second > *rb.first)) return CLAB_EDOM;  // a constant image
  const std::vector<double> la = lpol(a, n, na, nr), lb = lpol(b, n, na, nr);
  std::vector<double> s(la.size());
  double pk[3];
  if (clab_phcorr(la.data(), lb.data(), na, nr, 1, s.data(), pk) != CLAB_OK) return CLAB_EDOM;
  const int i = static_cast<int>(pk[1]), j = static_cast<int>(pk[2]);
  auto S = [&](int r, int c) { return s[((r % na + na) % na) + static_cast<std::size_t>(na) * ((c % nr + nr) % nr)]; };
  double u = i + parab(S(i - 1, j), S(i, j), S(i + 1, j));
  double v = j + parab(S(i, j - 1), S(i, j), S(i, j + 1));
  if (u > na / 2.0) u -= na;
  if (v > nr / 2.0) v -= nr;
  const double th = -u * 180.0 / na, sc = std::exp(v * std::log(n / 2 - 1.0) / nr);
  // Translation: b warped back (bilinear, only where its source lies in
  // b's frame), both images centred and multiplied by the same window on
  // their common support, cross-correlated; the angle (theta or theta +
  // 180) with the higher normalised peak is kept.
  const std::vector<double> bv(b, b + N);
  const double h = n / 2.0, pi = 3.14159265358979323846;
  double best = -HUGE_VAL;
  std::vector<double> wb(N), M(N), ar(N), ai(N), br(N), bi(N);
  for (int f = 0; f < 2; ++f) {
    const double t = (th + 180.0 * f) * pi / 180;
    const double ct = sc * std::cos(t), st = sc * std::sin(t);
    double sw = 0, sa = 0, sb = 0;
    for (int c = 0; c < n; ++c) {
      kutil::intr(static_cast<double>(n));
      for (int r = 0; r < n; ++r) {  // x = column, y = row; (x', y') = T (x, y)
        const double x = c - h, y = r - h, rr = st * x + ct * y + h, cc = ct * x - st * y + h;
        const std::size_t k = r + static_cast<std::size_t>(n) * c;
        const bool in = rr >= 0 && rr <= n - 1 && cc >= 0 && cc <= n - 1;
        wb[k] = in ? bil(bv, n, rr, cc, 0) : 0;
        M[k] = in ? hann(r, n) * hann(c, n) : 0;
        sw += M[k];
        sa += M[k] * a[k];
        sb += M[k] * wb[k];
      }
    }
    if (!(sw > 0)) continue;
    double qa = 0, qb = 0;
    for (std::size_t k = 0; k < N; ++k) {
      ar[k] = (a[k] - sa / sw) * M[k];
      br[k] = (wb[k] - sb / sw) * M[k];
      ai[k] = bi[k] = 0;
      qa += ar[k] * ar[k];
      qb += br[k] * br[k];
    }
    if (!(qa > 0) || !(qb > 0)) continue;
    fft2(ar, ai, n, n, 0);
    fft2(br, bi, n, n, 0);
    for (std::size_t k = 0; k < N; ++k) {  // A conj(B)
      const double re = ar[k] * br[k] + ai[k] * bi[k], im = ai[k] * br[k] - ar[k] * bi[k];
      ar[k] = re;
      ai[k] = im;
    }
    fft2(ar, ai, n, n, 1);
    std::size_t bk = 0;
    for (std::size_t k = 1; k < N; ++k) {
      if (ar[k] > ar[bk]) bk = k;
    }
    const double q = ar[bk] / static_cast<double>(N) / std::sqrt(qa * qb);
    if (q > best) {
      best = q;
      const int pr = static_cast<int>(bk % n), pc = static_cast<int>(bk / n);
      auto at = [&](int r, int c) { return ar[((r % n + n) % n) + static_cast<std::size_t>(n) * ((c % n + n) % n)]; };
      double ey = pr + parab(at(pr - 1, pc), at(pr, pc), at(pr + 1, pc));
      double ex = pc + parab(at(pr, pc - 1), at(pr, pc), at(pr, pc + 1));
      if (ey > h) ey -= n;
      if (ex > h) ex -= n;
      double ang = th + 180.0 * f;
      while (ang > 180) ang -= 360;
      while (ang <= -180) ang += 360;
      est[0] = ang;
      est[2] = -(st * ex + ct * ey);  // t = -T e: the shift of b in its own frame
      est[3] = -(ct * ex - st * ey);
      est[4] = q;
      for (std::size_t k = 0; k < N; ++k) bw[k] = wb[k];
    }
  }
  if (best == -HUGE_VAL) return CLAB_EDOM;
  est[1] = sc;
  est[5] = pk[0];
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
