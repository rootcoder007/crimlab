// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab: the raster canvas of rast.h. Filling: every pixel row is cut
// into S = 16 sub-scanlines at heights y + (k + 1/2) / 16; on each, the
// crossings of the path's edges are sorted by x and the spans where the
// winding number w(x) is inside (w != 0 for the non-zero rule, w odd for
// even-odd) are added to the row exactly in x. The coverage of a pixel is
//   c = (1 / S) sum_k |span_k cut with [x, x + 1)|  in [0, 1],
// the area inside the path estimated by S slices across and integrated
// exactly along: an edge is placed to 1/256 pixel across and 1/16 down.
// Points are snapped to 1/256 pixel first, so coverage is integer
// arithmetic and the same on every platform. Compositing is "source over"
// (Porter and Duff 1984, Computer Graphics 18(3), 253-259) with straight alpha,
// source alpha a_s = opacity * c:
//   a_o = a_s + a_d (1 - a_s),  C_o = (C_s a_s + C_d a_d (1 - a_s)) / a_o.
#include "rast.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace rast {

namespace {

constexpr int kSub = 16;           // sub-scanlines a pixel row
constexpr std::int64_t kFx = 256;  // fixed point: 1/256 pixel
constexpr double kBig = 1e6;       // points are clamped to +-1e6 pixels

struct Edge {
  std::int64_t x0, y0, x1, y1;  // y0 < y1
  int dir;                      // +1 down, -1 up
};

std::int64_t fx(double v) {
  if (!(v > -kBig)) v = -kBig;  // NaN too
  if (v > kBig) v = kBig;       // so products of two stay in 64 bits
  return static_cast<std::int64_t>(std::llround(v * kFx));
}

// The sub-scanline centre k of row r, in fixed point.
std::int64_t ysub(std::int64_t r, int k) {
  return r * kFx + (k * kFx + kFx / 2) / kSub;
}

std::uint8_t mix(int sc, int dc, int sa, int da, int oa) {
  // (C_s a_s 255 + C_d a_d (255 - a_s)) / (a_o 255), rounded
  const std::int64_t n = static_cast<std::int64_t>(sc) * sa * 255 +
                         static_cast<std::int64_t>(dc) * da * (255 - sa);
  const std::int64_t d = static_cast<std::int64_t>(oa) * 255;
  return static_cast<std::uint8_t>((n + d / 2) / d);
}

}  // namespace

Canvas::Canvas(int w_, int h_)
    : w(w_), h(h_), px(static_cast<std::size_t>(w_) * h_ * 4, 0) {
  noclip();
}

void Canvas::noclip() {
  cx0 = 0;
  cy0 = 0;
  cx1 = w;
  cy1 = h;
}

void Canvas::fill(const Path &p, bool evenodd, std::uint32_t rgb, double a) {
  std::vector<Edge> es;
  for (const Sub &s : p) {
    const std::size_t n = s.p.size();
    for (std::size_t i = 0; n > 1 && i < n; ++i) {
      const Pt &u = s.p[i], &v = s.p[(i + 1) % n];
      Edge e{fx(u.x), fx(u.y), fx(v.x), fx(v.y), 1};
      if (e.y0 == e.y1) continue;
      if (e.y0 > e.y1) {
        std::swap(e.x0, e.x1);
        std::swap(e.y0, e.y1);
        e.dir = -1;
      }
      es.push_back(e);
    }
  }
  const int A =
      static_cast<int>(std::lround(std::min(1.0, std::max(0.0, a)) * 255));
  const std::int64_t X0 = fx(std::max(cx0, 0.0)),
                     X1 = fx(std::min(cx1, 1.0 * w));
  const std::int64_t Y0 = fx(std::max(cy0, 0.0)),
                     Y1 = fx(std::min(cy1, 1.0 * h));
  if (es.empty() || A == 0 || X0 >= X1 || Y0 >= Y1) return;
  std::sort(es.begin(), es.end(),
            [](const Edge &l, const Edge &r) { return l.y0 < r.y0; });
  std::int64_t lo = es[0].y0, hi = es[0].y1;
  for (const Edge &e : es) hi = std::max(hi, e.y1);
  lo = std::max(lo, Y0);
  hi = std::min(hi, Y1);
  if (lo >= hi) return;
  const std::int64_t r0 = lo / kFx, r1 = (hi + kFx - 1) / kFx;
  std::vector<std::int32_t> cov(static_cast<std::size_t>(w) + 1, 0), dif(cov);
  std::vector<std::size_t> act;
  std::vector<std::pair<std::int64_t, int>> xs;
  std::size_t nxt = 0;
  for (std::int64_t r = r0; r < r1; ++r) {
    std::int64_t mn = X1, mx = X0;
    for (int k = 0; k < kSub; ++k) {
      const std::int64_t y = ysub(r, k);
      if (y < Y0 || y >= Y1) continue;
      while (nxt < es.size() && es[nxt].y0 <= y) act.push_back(nxt++);
      xs.clear();
      std::size_t m = 0;
      for (std::size_t i : act) {
        const Edge &e = es[i];
        if (e.y1 <= y) continue;  // finished: dropped
        act[m++] = i;
        xs.emplace_back(e.x0 + (y - e.y0) * (e.x1 - e.x0) / (e.y1 - e.y0),
                        e.dir);
      }
      act.resize(m);
      std::sort(xs.begin(), xs.end());
      int wn = 0;
      std::int64_t st = 0;
      for (const auto &c : xs) {
        const bool in0 = evenodd ? (wn & 1) != 0 : wn != 0;
        wn += c.second;
        const bool in1 = evenodd ? (wn & 1) != 0 : wn != 0;
        if (!in0 && in1) st = c.first;
        if (!in0 || in1) continue;
        const std::int64_t u = std::max(st, X0), v = std::min(c.first, X1);
        if (u >= v) continue;
        mn = std::min(mn, u);
        mx = std::max(mx, v);
        const std::int64_t pa = u / kFx, pb = v / kFx;
        if (pa == pb) {
          cov[pa] += static_cast<std::int32_t>(v - u);
          continue;
        }
        cov[pa] += static_cast<std::int32_t>(kFx - u % kFx);
        dif[pa + 1] += kFx;
        dif[pb] -= kFx;
        if (pb < w) cov[pb] += static_cast<std::int32_t>(v % kFx);
      }
    }
    if (mn >= mx) continue;
    const std::int64_t xa = mn / kFx,
                       xb = std::min<std::int64_t>((mx + kFx - 1) / kFx, w);
    std::int32_t run = 0;
    for (std::int64_t x = xa; x < xb; ++x) {
      run += dif[x];
      const int t = cov[x] + run;
      cov[x] = 0;
      dif[x] = 0;
      const int sa = static_cast<int>((static_cast<std::int64_t>(A) * t + kSub * kFx / 2) / (kSub * kFx));
      if (sa <= 0) continue;
      unsigned char *q = &px[(static_cast<std::size_t>(r) * w + x) * 4];
      const int da = q[3], oa = sa + (da * (255 - sa) + 127) / 255;
      for (int ch = 0; ch < 3; ++ch) {
        const int sc = static_cast<int>(rgb >> (16 - 8 * ch) & 0xFF);
        q[ch] = mix(sc, q[ch], sa, da, oa);
      }
      q[3] = static_cast<unsigned char>(oa);
    }
    dif[xb] = 0;
  }
}

// Stroking: the outline of a stroke of width w is the union of a
// rectangle about each segment, a piece at each join (a disc of radius
// w / 2 for round joins, the miter wedge while its length is at most the
// miter limit times w, else the bevel triangle) and a piece at each end
// of an open subpath (a disc for round caps, a half square for square
// caps, nothing for butt caps). Every piece is turned to one orientation,
// so the union is the set of winding number >= 1 under the non-zero rule.
// A dash pattern d_1, ..., d_m (repeated twice when m is odd, as SVG does)
// cuts each subpath, from the dash offset on, into the dashes "on" before
// the stroke; a pattern whose sum is under 0.01 pixel, or that would cut
// more than 2^20 dashes, is drawn solid.
namespace {

void orient(Sub &s) {
  double a = 0;
  const std::size_t n = s.p.size();
  for (std::size_t i = 0; i < n; ++i) {
    const Pt &u = s.p[i], &v = s.p[(i + 1) % n];
    a += u.x * v.y - v.x * u.y;
  }
  if (a < 0) std::reverse(s.p.begin(), s.p.end());
  s.closed = true;
}

void piece(Path &o, std::vector<Pt> q) {
  Sub s;
  s.p = std::move(q);
  orient(s);
  o.push_back(std::move(s));
}

// The dashes of the open polyline q (closed: back to its first point).
void dashes(const Sub &q, const Pen &e, std::vector<Sub> &out) {
  std::vector<double> d = e.dash;
  if (d.size() % 2) d.insert(d.end(), e.dash.begin(), e.dash.end());
  double sum = 0, len = 0;
  for (double v : d) sum += v;
  std::vector<Pt> p = q.p;
  if (q.closed && !p.empty()) p.push_back(p[0]);
  for (std::size_t i = 1; i < p.size(); ++i) {
    len += std::hypot(p[i].x - p[i - 1].x, p[i].y - p[i - 1].y);
  }
  if (!(sum >= 0.01) || len / sum * d.size() > 1048576.0) {
    out.push_back(q);
    return;
  }
  double ph = std::fmod(e.off, sum);
  if (ph < 0) ph += sum;
  std::size_t k = 0;
  while (ph >= d[k]) {
    ph -= d[k];
    k = (k + 1) % d.size();
  }
  double left = d[k] - ph;  // of dash k still to go
  Sub cur;
  if (k % 2 == 0) cur.p.push_back(p[0]);
  for (std::size_t i = 1; i < p.size(); ++i) {
    Pt a = p[i - 1];
    const Pt b = p[i];
    double sl = std::hypot(b.x - a.x, b.y - a.y);
    while (sl > left) {
      const double t = left / sl;
      a = {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t};
      sl -= left;
      if (k % 2 == 0) {
        cur.p.push_back(a);
        out.push_back(cur);
        cur.p.clear();
      } else {
        cur.p.push_back(a);
      }
      k = (k + 1) % d.size();
      left = d[k];
    }
    left -= sl;
    if (k % 2 == 0) cur.p.push_back(b);
  }
  if (k % 2 == 0 && cur.p.size() > 1) out.push_back(cur);
}

}  // namespace

Sub circle(double x, double y, double r) {
  Sub s;
  const double c = 2 * kPi * std::fabs(r);
  const int n =
      static_cast<int>(std::min(256.0, std::max(12.0, std::ceil(c / 1.5))));
  for (int i = 0; i < n; ++i) {
    const double t = 2 * kPi * i / n;
    s.p.push_back({x + r * std::cos(t), y + r * std::sin(t)});
  }
  s.closed = true;
  return s;
}

namespace {

// The join at b between segments a-b and b-c, of half width r.
void join(Path &o, const Pt &a, const Pt &b, const Pt &c, double r,
          const Pen &e) {
  const double ux = b.x - a.x, uy = b.y - a.y, vx = c.x - b.x, vy = c.y - b.y;
  const double lu = std::hypot(ux, uy), lv = std::hypot(vx, vy);
  const double cr = ux * vy - uy * vx;
  if (lu == 0 || lv == 0 || cr == 0) return;  // straight on: no gap
  if (e.join == 1) {
    o.push_back(circle(b.x, b.y, r));
    orient(o.back());
    return;
  }
  // the outer side: the normals that turn away from the bend
  const double s = cr > 0 ? -1 : 1;
  const Pt p{b.x - s * uy / lu * r, b.y + s * ux / lu * r};
  const Pt q{b.x - s * vy / lv * r, b.y + s * vx / lv * r};
  const double cs = (ux * vx + uy * vy) / (lu * lv);         // cos of the turn
  const double ml = std::sqrt(2 / std::max(1e-12, 1 + cs));  // miter / w
  if (e.join == 0 && ml <= e.miter) {
    const double mx = (p.x + q.x) / 2 - b.x, my = (p.y + q.y) / 2 - b.y;
    const double mm = std::hypot(mx, my);
    if (mm > 0) {
      const double k = ml * r / mm;
      piece(o, {b, p, {b.x + mx * k, b.y + my * k}, q});
      return;
    }
  }
  piece(o, {b, p, q});
}

void ends(Path &o, const Pt &a, const Pt &b, double r, const Pen &e) {
  // the cap at b of a segment from a
  if (e.cap == 1) {
    o.push_back(circle(b.x, b.y, r));
    orient(o.back());
  } else if (e.cap == 2) {
    double ux = b.x - a.x, uy = b.y - a.y;
    const double l = std::hypot(ux, uy);
    if (l == 0) {
      ux = 1;
      uy = 0;
    } else {
      ux /= l;
      uy /= l;
    }
    const Pt n{-uy * r, ux * r};
    piece(o, {{b.x + n.x, b.y + n.y},
              {b.x + n.x + ux * r, b.y + n.y + uy * r},
              {b.x - n.x + ux * r, b.y - n.y + uy * r},
              {b.x - n.x, b.y - n.y}});
  }
}

}  // namespace

Path stroke(const Path &p, const Pen &e) {
  Path o;
  const double r = e.w / 2;
  if (!(r > 0)) return o;
  for (const Sub &s0 : p) {
    Sub s;
    for (const Pt &q : s0.p) {
      if (s.p.empty() || q.x != s.p.back().x || q.y != s.p.back().y)
        s.p.push_back(q);
    }
    s.closed = s0.closed;
    if (s.closed && s.p.size() > 1 && s.p[0].x == s.p.back().x &&
        s.p[0].y == s.p.back().y) {
      s.p.pop_back();
    }
    if (s.p.empty()) continue;
    std::vector<Sub> ds;
    if (e.dash.empty())
      ds.push_back(s);
    else
      dashes(s, e, ds);
    for (Sub &d : ds) {
      std::vector<Pt> &q = d.p;
      const std::size_t n = q.size();
      if (n == 1 || (n == 2 && q[0].x == q[1].x && q[0].y == q[1].y)) {
        // a dash or subpath of length 0: only round and square caps draw;
        // a square cap is the 2r by 2r square centred on the point (SVG),
        // the caps of both directions along x
        ends(o, Pt{q[0].x - 1, q[0].y}, q[0], r, e);
        if (e.cap == 2) ends(o, Pt{q[0].x + 1, q[0].y}, q[0], r, e);
        continue;
      }
      const bool cl = d.closed && n > 2;
      const std::size_t ns = cl ? n : n - 1;
      for (std::size_t i = 0; i < ns; ++i) {
        const Pt &a = q[i], &b = q[(i + 1) % n];
        const double l = std::hypot(b.x - a.x, b.y - a.y);
        if (l == 0) continue;
        const double nx = -(b.y - a.y) / l * r, ny = (b.x - a.x) / l * r;
        piece(o, {{a.x + nx, a.y + ny},
                  {b.x + nx, b.y + ny},
                  {b.x - nx, b.y - ny},
                  {a.x - nx, a.y - ny}});
      }
      for (std::size_t i = cl ? 0 : 1; i < (cl ? n : n - 1); ++i) {
        join(o, q[(i + n - 1) % n], q[i], q[(i + 1) % n], r, e);
      }
      if (!cl) {
        ends(o, q[1], q[0], r, e);
        ends(o, q[n - 2], q[n - 1], r, e);
      }
    }
  }
  return o;
}

}  // namespace rast
