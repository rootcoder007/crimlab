// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// More kernels of R functions for .Call(C_clab_r_svk), read into rk.cpp
// after rkb.h: the R front ends check the arguments and keep R's words;
// the arithmetic is R's, in R's order. NA comes in and goes out as NaN.
#ifndef CLAB_RKC_H
#define CLAB_RKC_H

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "crimlab.h"
#include "gbt.h"
#include "svk.h"

namespace svk {

// plcvol(): per group k (1..G) the records n, the moves within (a != b)
// and the moves across (consecutive records of a group in different
// regions a, the records in the given order, or sorted by region when rg:
// then the distinct regions less one).
bool k_pvcnt(const Node &a, Node &out, std::string &) {
  const std::vector<double> &k = a.at("k")->d;
  const std::vector<std::string> &ra = a.at("a")->s, &rb = a.at("b")->s;
  const bool rg = a.at("rg")->d[0] != 0;
  std::size_t g = 0;
  for (double v : k) g = std::max(g, static_cast<std::size_t>(v));
  std::vector<double> n(g, 0), w(g, 0), x(g, 0);
  std::vector<std::set<std::string>> seen(g);
  std::vector<const std::string *> last(g, nullptr);
  for (std::size_t i = 0; i < k.size(); ++i) {
    const std::size_t j = static_cast<std::size_t>(k[i]) - 1;
    n[j] += 1;
    w[j] += ra[i] != rb[i];
    if (rg) {
      seen[j].insert(ra[i]);
    } else {
      if (last[j] && *last[j] != ra[i]) x[j] += 1;
      last[j] = &ra[i];
    }
  }
  if (rg) {
    for (std::size_t j = 0; j < g; ++j) x[j] = seen[j].empty() ? 0 : static_cast<double>(seen[j].size() - 1);
  }
  out.add("n", ivec(n));
  out.add("within", ivec(w));
  out.add("across", ivec(x));
  return true;
}

// alrtcx(): per group k the records n, the distinct configurations ac
// (rows of the 0/1 flags f, only the codes in keep when given) and anyal
// (some record has a flag 1).
bool k_acnt(const Node &a, Node &out, std::string &) {
  const Node *fn = a.at("f");
  const std::vector<double> &f = fn->d, &k = a.at("k")->d;
  const Node *kp = a.at("keep");
  const std::size_t r = k.size(), c = r ? f.size() / r : 0;
  std::set<std::string> keep;
  if (kp) keep.insert(kp->s.begin(), kp->s.end());
  std::size_t g = 0;
  for (double v : k) g = std::max(g, static_cast<std::size_t>(v));
  std::vector<double> n(g, 0), ac(g, 0), any(g, 0);
  std::vector<std::set<std::string>> seen(g);
  for (std::size_t i = 0; i < r; ++i) {
    const std::size_t j = static_cast<std::size_t>(k[i]) - 1;
    std::string code;
    double s = 0;
    for (std::size_t l = 0; l < c; ++l) {
      code += f[l * r + i] != 0 ? '1' : '0';
      s += f[l * r + i];
    }
    n[j] += 1;
    if (s > 0) any[j] = 1;
    if (!kp || keep.count(code)) seen[j].insert(code);
  }
  for (std::size_t j = 0; j < g; ++j) ac[j] = static_cast<double>(seen[j].size());
  out.add("n", ivec(n));
  out.add("ac", ivec(ac));
  out.add("anyal", ivec(any));
  return true;
}

// .psmhd() of R/plotm.R: the density of z in each arm on the breaks br,
// cut(include.lowest = TRUE) bins (R's .bincode()), each bin's weight sum
// over (the arm's weight sum times the bin's width), the treated arm (tr
// TRUE) first; the sums in long double as R's sum().
bool k_smhd(const Node &a, Node &out, std::string &) {
  const std::vector<double> &z = a.at("z")->d, &w = a.at("wj")->d, &tr = a.at("tr")->d, &br = a.at("br")->d;
  const std::size_t nb = br.size() - 1;
  std::vector<double> o;
  for (int arm = 1; arm >= 0; --arm) {
    std::vector<long double> m(nb, 0);
    std::vector<bool> hit(nb, false);
    long double tot = 0;
    for (std::size_t i = 0; i < z.size(); ++i) {
      if ((tr[i] != 0) != (arm == 1)) continue;
      tot += w[i];
      const double x = z[i];
      std::size_t lo = 0, hi = nb;
      if (std::isnan(x) || x < br[lo] || br[hi] < x) continue;
      while (hi - lo >= 2) {
        const std::size_t nw = (hi + lo) / 2;
        if (x > br[nw]) lo = nw;
        else hi = nw;
      }
      m[lo] += w[i];
      hit[lo] = true;
    }
    for (std::size_t k = 0; k < nb; ++k) {
      const double mk = hit[k] ? static_cast<double>(m[k]) : 0.0;
      o.push_back(mk / (static_cast<double>(tot) * (br[k + 1] - br[k])));
    }
  }
  out = vec(o);
  return true;
}

// x^y as R's ^: y == 2 is x * x, 1 for x == 1 or y == 0, else pow().
inline double rkpow(double x, double y) {
  if (y == 2.0) return x * x;
  if (x == 1.0 || y == 0.0) return 1.0;
  return std::pow(x, y);
}

// seq(from, to, length.out = n) as seq.default() makes it.
inline std::vector<double> rkseq(double from, double to, int n) {
  std::vector<double> o;
  if (n == 1) return {from};
  const double by = (to - from) / (n - 1);
  o.push_back(from);
  for (int i = 1; i <= n - 2; ++i) o.push_back(from + i * by);
  if (n > 1) o.push_back(to);
  return o;
}

// plot.shpfit(): the fitted l_p ball (.shball() of R/plotshp.R), k points
// of the unit circle scaled to norm radius, moved to x, divided by w and
// turned by T; a k x 2 matrix.
bool k_shball(const Node &a, Node &out, std::string &) {
  const double p = a.at("p")->d[0], rad = a.at("radius")->d[0];
  const std::vector<double> &x = a.at("x")->d, &w = a.at("w")->d, &T = a.at("T")->d;
  const int k = static_cast<int>(a.at("k")->d[0]);
  const std::vector<double> ag = rkseq(0, 2 * M_PI, k);
  Mat B(k, 2);
  for (int i = 0; i < k; ++i) {
    const double u[2] = {std::cos(ag[i]), std::sin(ag[i])};
    double nr;
    if (std::isinf(p)) {
      nr = std::fmax(std::fabs(u[0]), std::fabs(u[1]));
    } else {
      long double s = 0;
      for (double e : u) s += rkpow(std::fabs(e), p);
      nr = rkpow(static_cast<double>(s), 1 / p);
    }
    double v[2];
    for (int j = 0; j < 2; ++j) v[j] = (rad * u[j] / nr + x[j]) / w[j % w.size()];
    for (int r = 0; r < 2; ++r) B(i, r) = T[r] * v[0] + T[2 + r] * v[1];
  }
  out = mnode(B);
  return true;
}

// round() of R for digits 0 (half to even) and x %% y of R (myfmod()).
inline double rkrnd(double x) { return std::nearbyint(x); }
inline double rkmod(double x, double y) {
  const double t = x - std::floor(x / y) * y;
  return t - std::floor(t / y) * y;
}

// plothex(): the hexagon of each point (.phex() of R/plotx.R), the
// hexagons by row, then column, with their centres and counts.
bool k_phex(const Node &a, Node &out, std::string &) {
  const std::vector<double> &x = a.at("x")->d, &y = a.at("y")->d, &rx = a.at("rx")->d, &ry = a.at("ry")->d;
  const double bins = a.at("bins")->d[0], h = std::sqrt(3.0) / 2, dx = rx[1] - rx[0], dy = ry[1] - ry[0];
  std::vector<std::pair<double, double>> key(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double sx = (x[i] - rx[0]) / dx * bins, sy = (y[i] - ry[0]) / dy * bins;
    const double r1 = rkrnd(sy / h), c1 = rkrnd(sx - rkmod(r1, 2) / 2);
    double r2 = std::floor(sy / h);
    if (r2 == r1) r2 = r2 + 1;
    const double c2 = rkrnd(sx - rkmod(r2, 2) / 2);
    const double e1 = sx - c1 - rkmod(r1, 2) / 2, f1 = sy - r1 * h, e2 = sx - c2 - rkmod(r2, 2) / 2,
                 f2 = sy - r2 * h;
    const double d1 = e1 * e1 + f1 * f1, d2 = e2 * e2 + f2 * f2;
    key[i] = d1 <= d2 ? std::make_pair(r1, c1) : std::make_pair(r2, c2);
  }
  std::vector<std::pair<double, double>> u(key);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> ox, oy, cnt(u.size(), 0);
  for (const auto &e : key) cnt[std::lower_bound(u.begin(), u.end(), e) - u.begin()] += 1;
  for (const auto &e : u) {
    ox.push_back(rx[0] + (e.second + rkmod(e.first, 2) / 2) / bins * dx);
    oy.push_back(ry[0] + e.first * h / bins * dy);
  }
  out.add("x", vec(ox));
  out.add("y", vec(oy));
  out.add("count", ivec(cnt));
  return true;
}

// plotcoh(): one cohort's rows (.pcohrow() of R/plotx.R): the mean of y
// at each period f (1..L, the factor codes; lev their values), as R's
// mean() (long double sum, one correction pass), a trailing moving
// average of ma (stats::filter(sides = 1)), the event times lev - g in
// win, divided by the value at -1 when norm.
bool k_pcohrow(const Node &a, Node &out, std::string &) {
  const std::vector<double> &y = a.at("y")->d, &f = a.at("f")->d, &lev = a.at("lev")->d, &win = a.at("win")->d;
  const double g = a.at("g")->d[0];
  const int ma = static_cast<int>(a.at("ma")->d[0]);
  const bool norm = a.at("norm")->d[0] != 0;
  const std::size_t L = lev.size();
  std::vector<std::vector<double>> by(L);
  for (std::size_t i = 0; i < y.size(); ++i) {
    if (!std::isnan(f[i])) by[static_cast<std::size_t>(f[i]) - 1].push_back(y[i]);
  }
  std::vector<double> v(L);
  for (std::size_t l = 0; l < L; ++l) {
    const std::vector<double> &z = by[l];
    long double s = 0;
    for (double e : z) s += e;
    s /= z.size();
    if (std::isfinite(static_cast<double>(s))) {
      long double t = 0;
      for (double e : z) t += e - s;
      s += t / z.size();
    }
    v[l] = static_cast<double>(s);
  }
  if (ma > 1) {
    std::vector<double> w(L, NAN);
    const double fl = 1.0 / ma;
    for (std::size_t i = 0; i < L; ++i) {
      if (static_cast<long>(i) - (ma - 1) < 0) continue;
      double z = 0;
      bool na = false;
      for (int j = 0; j < ma; ++j) {
        const double t = v[i - j];
        if (std::isnan(t)) {
          na = true;
          break;
        }
        z += fl * t;
      }
      if (!na) w[i] = z;
    }
    v = w;
  }
  std::vector<double> e, val;
  for (std::size_t l = 0; l < L; ++l) {
    const double el = lev[l] - g;
    if (el >= win[0] && el <= win[1]) {
      e.push_back(el);
      val.push_back(v[l]);
    }
  }
  if (norm) {
    std::vector<double> b;
    for (std::size_t i = 0; i < e.size(); ++i) {
      if (e[i] == -1) b.push_back(val[i]);
    }
    const bool ok = b.size() == 1 && std::isfinite(b[0]) && b[0] != 0;
    for (double &t : val) t = ok ? t / b[0] : NAN;
  }
  out.add("evtm", vec(e));
  out.add("value", vec(val));
  return true;
}

// plotcal(): the shade 1..9 of each y on its finite range (.calsh() of
// R/plotx.R, the range as .prange() gives it).
bool k_calsh(const Node &a, Node &out, std::string &) {
  const std::vector<double> &y = a.at("y")->d;
  double lo = INFINITY, hi = -INFINITY;
  for (double t : y) {
    if (std::isfinite(t)) {
      lo = std::fmin(lo, t);
      hi = std::fmax(hi, t);
    }
  }
  if (!(std::isfinite(lo) && std::isfinite(hi))) {
    lo = 0;
    hi = 1;
  }
  if (hi - lo == 0) {
    lo -= 0.5;
    hi += 0.5;
  }
  std::vector<double> o;
  for (double t : y) {
    const double s = std::floor(9 * (t - lo) / (hi - lo));
    o.push_back(std::isnan(s) ? NAN : 1 + std::fmin(8.0, s));
  }
  out = vec(o);
  return true;
}

// crcar(): the 13 measures of each of np persons (gbt::crc1()), the rows
// t, y by person p (from 1), then time; a 13 x np matrix.
bool k_crcper(const Node &a, Node &out, std::string &) {
  const std::vector<double> &t = a.at("t")->d, &y = a.at("y")->d, &p = a.at("p")->d;
  const int np = static_cast<int>(a.at("np")->d[0]);
  const double k = a.at("k")->d[0], chr = a.at("chr")->d[0];
  std::vector<std::vector<double>> tt(static_cast<std::size_t>(np)), yy(static_cast<std::size_t>(np));
  for (std::size_t i = 0; i < p.size(); ++i) {
    const std::size_t j = static_cast<std::size_t>(p[i]) - 1;
    tt[j].push_back(t[i]);
    yy[j].push_back(y[i]);
  }
  Mat m(13, np);
  for (int j = 0; j < np; ++j) gbt::crc1(tt[static_cast<std::size_t>(j)], yy[static_cast<std::size_t>(j)], k, chr, &m(0, j));
  out = mnode(m);
  return true;
}

// crcar(): one row per period (gbt::crcpop()).
bool k_crcpop(const Node &a, Node &out, std::string &) {
  const gbt::Cpop c = gbt::crcpop(a.at("p")->d, a.at("t")->d, a.at("y")->d);
  out.add("time", vec(c.tm));
  out.add("n", ivec(c.n));
  out.add("off", ivec(c.off));
  out.add("prev", vec(c.prev));
  out.add("cum", vec(c.cum));
  out.add("lambda", vec(c.lam));
  out.add("rate", vec(c.rate));
  return true;
}

// gbtrj(): the powers 0 to deg of x (.gbx()), a matrix.
bool k_gbx(const Node &a, Node &out, std::string &) {
  const std::vector<double> &x = a.at("x")->d;
  const std::vector<std::vector<double>> X = gbt::gbx(x, static_cast<int>(a.at("deg")->d[0]));
  Mat m(static_cast<int>(x.size()), static_cast<int>(X.size()));
  for (std::size_t p = 0; p < X.size(); ++p) std::copy(X[p].begin(), X[p].end(), m.v.begin() + p * x.size());
  out = mnode(m);
  return true;
}

// gbtrj(): the classification, the shares' standard errors and the
// fitted curves of the best fit (.gbout(), .gbsese(), .gbfit();
// gbt::gbsum() and gbt::gbfitc()).
bool k_gbout(const Node &a, Node &out, std::string &) {
  static const char *const md[] = {"poisson", "zip", "logit", "cnorm"};
  const Node *tn = a.at("tau"), *bn = a.at("b"), *vn = a.at("vc"), *gn = a.at("g");
  const std::vector<double> &sh = a.at("sh")->d;
  const std::size_t k = sh.size(), n = k ? tn->d.size() / k : 0, np = static_cast<std::size_t>(a.at("np")->d[0]);
  std::vector<std::vector<double>> tau(k), b(k), vc;
  for (std::size_t j = 0; j < k; ++j) tau[j].assign(tn->d.begin() + j * n, tn->d.begin() + (j + 1) * n);
  const std::size_t q = k ? bn->d.size() / k : 0;
  for (std::size_t j = 0; j < k; ++j) b[j].assign(bn->d.begin() + j * q, bn->d.begin() + (j + 1) * q);
  if (vn) {
    vc.assign(np, std::vector<double>(np));
    for (std::size_t i = 0; i < np; ++i) {
      for (std::size_t l = 0; l < np; ++l) vc[i][l] = vn->d[l * np + i];
    }
  }
  const gbt::Gsum s = gbt::gbsum(tau, sh, vn ? &vc : nullptr, np);
  gbt::Gb m;
  for (int i = 0; i < 4; ++i) {
    if (a.at("model")->s[0] == md[i]) m.model = i;
  }
  m.tm = a.at("tm")->d;
  m.ce = a.at("center")->d[0];
  m.sc = a.at("scale")->d[0];
  m.q = static_cast<int>(q);
  m.y = a.at("y")->d;
  m.t = a.at("t")->d;
  for (double e : a.at("pi")->d) m.pi.push_back(static_cast<int>(e) - 1);
  std::vector<double> g = gn ? gn->d : std::vector<double>(), ft, fg, fv, fo;
  gbt::gbfitc(m, b, g, s.g, ft, fg, fv, fo);
  out.add("g", ivec(std::vector<double>(s.g.begin(), s.g.end())));
  out.add("cnt", ivec(s.cnt));
  out.add("pp", vec(s.pp));
  out.add("occ", vec(s.occ));
  out.add("ent", num(s.ent));
  out.add("sse", vec(s.sse));
  out.add("fit", vec(fv));
  out.add("obs", vec(fo));
  return true;
}

}  // namespace svk

#endif
