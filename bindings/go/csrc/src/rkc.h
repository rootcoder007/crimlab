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
#include <limits>
#include <set>
#include <string>
#include <vector>

#include "crimlab.h"
#include "dstd.h"
#include "gbt.h"
#include "mnlv.h"
#include "svk.h"
#include "kutil.h"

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
  const std::vector<double> ag = rkseq(0, 2 * 3.14159265358979323846, k);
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
      kutil::intr(static_cast<double>(np));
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

// poltr() (R/poltr.R): the policy tree. The arithmetic of R's: colSums(),
// rowSums() and cumsum() in long double, rowsum() and the running sums of
// .pqrcs() in double, max.col(ties.method = "first") and which.max() the
// first largest.
struct Pqb {
  std::vector<int> b;  // the bin of each row, from 1
  std::vector<double> cut;
  bool exact = true;
};
struct Pqn {
  double v = 0;
  bool leaf = true;
  int a = 0, j = 0, k = 0, n = 0;
  double cut = 0;
  std::vector<Pqn> ch;  // lo, hi
};
struct Pq {
  const Mat *g;
  std::vector<Pqb> bn;
  int mn = 1;
};

// .pqbin(): every distinct value, or the type 1 quantiles at 1/bins, ...,
// 1 (findInterval(left.open = TRUE) + 1 the bin).
inline Pqb pqbin(const double *x, int n, double bins) {
  Pqb r;
  std::vector<double> s(x, x + n);
  std::sort(s.begin(), s.end());
  std::vector<double> u(s);
  u.erase(std::unique(u.begin(), u.end()), u.end());
  r.exact = static_cast<double>(u.size()) <= bins;
  if (!r.exact) {
    const int nb = static_cast<int>(bins);
    const double fz = 4 * 2.220446049250313e-16;
    std::vector<double> q;
    auto at = [&](double j) { return j <= 0 ? s[0] : j >= n + 1 ? s[static_cast<std::size_t>(n) - 1] : s[static_cast<std::size_t>(j) - 1]; };
    for (int i = 1; i <= nb; ++i) {
      const double nppm = n * (static_cast<double>(i) / nb), j = std::floor(nppm * (1 + fz));
      const double v = nppm > j ? at(j + 1) : at(j);
      if (q.empty() || q.back() != v) q.push_back(v);
    }
    u = q;
  }
  r.cut = u;
  for (int i = 0; i < n; ++i) {
    r.b.push_back(static_cast<int>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin()) + 1);
  }
  return r;
}

// .pqspl() on K rows: tb (one K x B matrix per action, column-major), cn
// the counts; v and k (from 1) of each row.
inline void pqspl(const std::vector<std::vector<double>> &tb, const std::vector<double> &cn, int K, int B, int mn,
                  std::vector<double> &v, std::vector<int> &k) {
  auto rcs = [&](std::vector<double> m) {
    for (int c = 1; c < B; ++c) {
      for (int r = 0; r < K; ++r) m[c * K + r] = m[(c - 1) * K + r] + m[c * K + r];
    }
    return m;
  };
  const std::vector<double> cc = rcs(cn);
  std::vector<double> l(static_cast<std::size_t>(K) * B, -INFINITY), rr(l);
  for (const std::vector<double> &m : tb) {
    const std::vector<double> ca = rcs(m);
    for (int c = 0; c < B; ++c) {
      for (int r = 0; r < K; ++r) {
        const std::size_t e = static_cast<std::size_t>(c) * K + r;
        l[e] = std::fmax(l[e], ca[e]);
        rr[e] = std::fmax(rr[e], ca[static_cast<std::size_t>(B - 1) * K + r] - ca[e]);
      }
    }
  }
  v.assign(K, 0);
  k.assign(K, 1);
  for (int r = 0; r < K; ++r) {
    double best = 0;
    for (int c = 0; c < B; ++c) {
      const std::size_t e = static_cast<std::size_t>(c) * K + r;
      double z = l[e] + rr[e];
      if (cc[e] < mn || cc[static_cast<std::size_t>(B - 1) * K + r] - cc[e] < mn || c == B - 1) z = -INFINITY;
      if (c == 0 || best < z) {
        best = z;
        k[r] = c + 1;
      }
    }
    v[r] = best;
  }
}

// .pqtab(): the nj x nh tables of score sums (one per action) and counts
// of the rows i of gi (rows in the order of i), bins bj and bh.
inline void pqtab(const Pq &q, const std::vector<int> &i, const std::vector<int> &bj, const std::vector<int> &bh, int nj,
                  int nh, std::vector<std::vector<double>> &tb, std::vector<double> &cn) {
  const int A = q.g->c;
  const std::size_t sz = static_cast<std::size_t>(nj) * nh;
  tb.assign(A, std::vector<double>(sz, 0.0));
  cn.assign(sz, 0.0);
  for (std::size_t r = 0; r < i.size(); ++r) {
    const std::size_t key = static_cast<std::size_t>(bj[r] - 1 + nj * (bh[r] - 1));
    cn[key] += 1;
    for (int a = 0; a < A; ++a) tb[a][key] += (*q.g)(i[r], a);
  }
}

// cm() of .pqside(): column cumsums (long double), from the top (or the
// rest below, up), rows 1..nj-1.
inline std::vector<double> pqcm(const std::vector<double> &m, int nj, int nh, bool up) {
  std::vector<double> a(m.size()), o;
  for (int c = 0; c < nh; ++c) {
    long double s = 0;
    for (int r = 0; r < nj; ++r) {
      s += m[static_cast<std::size_t>(c) * nj + r];
      a[static_cast<std::size_t>(c) * nj + r] = static_cast<double>(s);
    }
  }
  for (int c = 0; c < nh; ++c) {
    for (int r = 0; r < nj - 1; ++r) {
      const std::size_t e = static_cast<std::size_t>(c) * nj + r;
      o.push_back(up ? a[static_cast<std::size_t>(c) * nj + nj - 1] - a[e] : a[e]);
    }
  }
  return o;
}

struct Pqs {
  std::vector<double> v, n, leaf;
};
inline Pqs pqside(const Pq &q, bool up, const std::vector<int> &bj, const std::vector<int> &i,
                  const std::vector<int> &nb, int j) {
  const int K = nb[j] - 1;
  Pqs bs;
  bs.v.assign(K, -INFINITY);
  for (std::size_t h = 0; h < q.bn.size(); ++h) {
    std::vector<int> bh;
    for (int r : i) bh.push_back(q.bn[h].b[r]);
    std::vector<std::vector<double>> tb;
    std::vector<double> cn;
    pqtab(q, i, bj, bh, nb[j], nb[h], tb, cn);
    const std::vector<double> c2 = pqcm(cn, nb[j], nb[h], up);
    for (std::vector<double> &m : tb) m = pqcm(m, nb[j], nb[h], up);
    auto rsum = [&](const std::vector<double> &m) {
      std::vector<double> o(K);
      for (int r = 0; r < K; ++r) {
        long double s = 0;
        for (int c = 0; c < nb[h]; ++c) s += m[static_cast<std::size_t>(c) * K + r];
        o[r] = static_cast<double>(s);
      }
      return o;
    };
    if (h == 0) {
      bs.n = rsum(c2);
      for (std::size_t a = 0; a < tb.size(); ++a) {
        const std::vector<double> s = rsum(tb[a]);
        if (a == 0) bs.leaf = s;
        else
          for (int r = 0; r < K; ++r) bs.leaf[r] = std::fmax(bs.leaf[r], s[r]);
      }
    }
    std::vector<double> v;
    std::vector<int> k;
    pqspl(tb, c2, K, nb[h], q.mn, v, k);
    for (int r = 0; r < K; ++r) {
      if (v[r] > bs.v[r]) bs.v[r] = v[r];
    }
  }
  return bs;
}

// .pqgrow(): the best tree of depth dep on the rows i (from 0).
inline Pqn pqgrow(const Pq &q, const std::vector<int> &i, int dep) {
  const Mat &g = *q.g;
  Pqn best;
  best.n = static_cast<int>(i.size());
  for (int a = 0; a < g.c; ++a) {
    long double s = 0;
    for (int r : i) s += g(r, a);
    const double t = static_cast<double>(s);
    if (a == 0 || t > best.v) {
      best.v = t;
      best.a = a + 1;
    }
  }
  if (dep < 1 || static_cast<int>(i.size()) < 2 * q.mn) return best;
  const int p = static_cast<int>(q.bn.size());
  std::vector<int> nb;
  for (const Pqb &z : q.bn) nb.push_back(static_cast<int>(z.cut.size()));
  double tv = -INFINITY;
  int tj = 0, tk = 0;
  for (int j = 0; j < p; ++j) {
    std::vector<int> bj;
    for (int r : i) bj.push_back(q.bn[j].b[r]);
    if (dep == 1) {
      std::vector<std::vector<double>> tb;
      std::vector<double> cn, v;
      std::vector<int> k;
      pqtab(q, i, std::vector<int>(i.size(), 1), bj, 1, nb[j], tb, cn);
      pqspl(tb, cn, 1, nb[j], q.mn, v, k);
      if (v[0] > tv) {
        tv = v[0];
        tj = j;
        tk = k[0];
      }
      continue;
    }
    if (nb[j] < 2) continue;
    const Pqs lo = pqside(q, false, bj, i, nb, j), hi = pqside(q, true, bj, i, nb, j);
    std::size_t k = 0;
    double bv = 0;
    for (std::size_t r = 0; r < lo.v.size(); ++r) {
      double z = std::fmax(lo.v[r], lo.leaf[r]) + std::fmax(hi.v[r], hi.leaf[r]);
      if (lo.n[r] < q.mn || hi.n[r] < q.mn) z = -INFINITY;
      if (r == 0 || z > bv) {
        bv = z;
        k = r;
      }
    }
    if (bv > tv) {
      tv = bv;
      tj = j;
      tk = static_cast<int>(k) + 1;
    }
  }
  if (!std::isfinite(tv) || tv <= best.v) return best;
  std::vector<int> il, ih;
  for (int r : i) (q.bn[tj].b[r] <= tk ? il : ih).push_back(r);
  Pqn a = pqgrow(q, il, dep - 1), b = pqgrow(q, ih, dep - 1);
  if (a.leaf && b.leaf && a.a == b.a) return best;
  Pqn o;
  o.v = a.v + b.v;
  o.leaf = false;
  o.j = tj + 1;
  o.k = tk;
  o.cut = q.bn[tj].cut[static_cast<std::size_t>(tk) - 1];
  o.n = static_cast<int>(i.size());
  o.ch.push_back(a);
  o.ch.push_back(b);
  return o;
}

// .pqflat(): the nodes, children after their parent.
inline int pqflat(const Pqn &t, std::vector<std::vector<double>> &c) {
  const int id = static_cast<int>(c[0].size()) + 1;
  const double na = NAN;
  const double row[8] = {static_cast<double>(id), t.leaf ? na : t.j, t.leaf ? na : t.cut, na, na,
                         t.leaf ? static_cast<double>(t.a) : na, static_cast<double>(t.n), t.v};
  for (int e = 0; e < 8; ++e) c[e].push_back(row[e]);
  if (!t.leaf) {
    const std::size_t at = static_cast<std::size_t>(id) - 1;
    c[3][at] = pqflat(t.ch[0], c);
    c[4][at] = pqflat(t.ch[1], c);
  }
  return id;
}

// poltr(): g (n x A, the scores less the costs), x (n x p), bins, depth,
// minnode: the node table, the total, base (the best single action's
// total) and whether every column was cut at every value.
bool k_pqfit(const Node &a, Node &out, std::string &err) {
  Mat g, x;
  if (!getm(a, "g", g, err) || !getm(a, "x", x, err)) return false;
  const double bins = a.at("bins")->d[0];
  Pq q;
  q.g = &g;
  q.mn = static_cast<int>(a.at("mn")->d[0]);
  bool ex = true;
  for (int j = 0; j < x.c; ++j) {
    q.bn.push_back(pqbin(&x.v[static_cast<std::size_t>(j) * x.r], x.r, bins));
    ex = ex && q.bn.back().exact;
  }
  std::vector<int> i(static_cast<std::size_t>(g.r));
  for (int r = 0; r < g.r; ++r) i[static_cast<std::size_t>(r)] = r;
  const Pqn t = pqgrow(q, i, static_cast<int>(a.at("depth")->d[0]));
  std::vector<std::vector<double>> c(8);
  pqflat(t, c);
  static const char *const nm[] = {"node", "col", "cut", "left", "right", "action", "n", "total"};
  Node tr = list();
  for (int e = 0; e < 8; ++e) tr.add(nm[e], e == 2 || e == 7 ? vec(c[e]) : ivec(c[e]));
  out.add("tree", tr);
  out.add("total", num(t.v));
  double base = 0;
  for (int b = 0; b < g.c; ++b) {
    long double s = 0;
    for (int r = 0; r < g.r; ++r) s += g(r, b);
    base = b == 0 ? static_cast<double>(s) : std::fmax(base, static_cast<double>(s));
  }
  out.add("base", num(base));
  out.add("exact", lgl(ex));
  return true;
}

// predict.poltr(): the action of each row of x, down the node table.
bool k_pqpred(const Node &a, Node &out, std::string &err) {
  Mat x;
  if (!getm(a, "x", x, err)) return false;
  const std::vector<double> &col = a.at("col")->d, &cut = a.at("cut")->d, &lf = a.at("left")->d,
                            &rt = a.at("right")->d, &act = a.at("action")->d;
  std::vector<double> o;
  for (int r = 0; r < x.r; ++r) {
    std::size_t nd = 0;
    while (!std::isnan(col[nd])) {
      const double v = x(r, static_cast<int>(col[nd]) - 1);
      nd = static_cast<std::size_t>(v <= cut[nd] ? lf[nd] : rt[nd]) - 1;
    }
    o.push_back(act[nd]);
  }
  out = ivec(o);
  return true;
}

// mean() and var() of R: a long double sum over n with one correction
// pass; var() the long double sum of the double products of the
// deviations over n - 1 (NaN below two values).
inline double rkmean(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  long double m = s / x.size();
  if (std::isfinite(static_cast<double>(m))) {
    long double t = 0;
    for (double e : x) t += e - m;
    m += t / x.size();
  }
  return static_cast<double>(m);
}
inline double rkvar(const std::vector<double> &x) {
  if (x.size() < 2) return NAN;
  const double m = rkmean(x);
  long double s = 0;
  for (double e : x) s += static_cast<long double>(e - m) * (e - m);
  return static_cast<double>(s / (x.size() - 1));
}

// polval(): the AIPW scores g0, g1 (.pqsc()), an n x 2 matrix.
bool k_pqaipw(const Node &a, Node &out, std::string &) {
  const std::vector<double> &y = a.at("y")->d, &d = a.at("d")->d, &m1 = a.at("m1")->d, &m0 = a.at("m0")->d,
                            &ps = a.at("ps")->d;
  const int n = static_cast<int>(y.size());
  Mat g(n, 2);
  for (int i = 0; i < n; ++i) {
    g(i, 0) = m0[i] + (1 - d[i]) * (y[i] - m0[i]) / (1 - ps[i]);
    g(i, 1) = m1[i] + d[i] * (y[i] - m1[i]) / ps[i];
  }
  out = mnode(g);
  return true;
}

// polval(): the score estimator (.pqsv()): of each policy p1 (and p2,
// and their difference) the mean of rowSums(p * g) and its standard
// error; a 2 x m matrix.
bool k_pqsv(const Node &a, Node &out, std::string &err) {
  Mat g, p1, p2;
  if (!getm(a, "g", g, err) || !getm(a, "p1", p1, err)) return false;
  const bool two = has(a, "p2");
  if (two && !getm(a, "p2", p2, err)) return false;
  auto rv = [&](const Mat &p) {
    std::vector<double> u(static_cast<std::size_t>(g.r));
    for (int i = 0; i < g.r; ++i) {
      long double s = 0;
      for (int j = 0; j < g.c; ++j) s += static_cast<long double>(p(i, j)) * g(i, j);
      u[static_cast<std::size_t>(i)] = static_cast<double>(s);
    }
    return u;
  };
  std::vector<std::vector<double>> v{rv(p1)};
  if (two) {
    v.push_back(rv(p2));
    std::vector<double> d(v[0].size());
    for (std::size_t i = 0; i < d.size(); ++i) d[i] = v[0][i] - v[1][i];
    v.push_back(d);
  }
  Mat r(2, static_cast<int>(v.size()));
  for (std::size_t k = 0; k < v.size(); ++k) {
    r(0, static_cast<int>(k)) = rkmean(v[k]);
    r(1, static_cast<int>(k)) = std::sqrt(rkvar(v[k])) / std::sqrt(static_cast<double>(g.r));
  }
  out = mnode(r);
  return true;
}

// polval(): the sample-mean estimator (.pqmn()) over the cells cl (from
// 1, the rows of one value of the policies pv1 and pv2): r (2 x m), the
// cells' share, n1, n0, mean1, mean0 and policies, and bad when a cell
// lacks the two rows of an arm it needs.
bool k_pqmn(const Node &a, Node &out, std::string &) {
  const std::vector<double> &y = a.at("y")->d, &d = a.at("d")->d, &cl = a.at("cl")->d, &cs = a.at("cs")->d;
  std::vector<const std::vector<double> *> pv{&a.at("pv1")->d};
  if (a.at("pv2")) pv.push_back(&a.at("pv2")->d);
  const std::size_t n = y.size();
  std::size_t nc = 0;
  for (double c : cl) nc = std::max(nc, static_cast<std::size_t>(c));
  std::vector<std::vector<double>> v1(nc), v0(nc);
  std::vector<double> sh(nc, 0), n1(nc), n0(nc), mu1(nc), mu0(nc), va1(nc), va0(nc);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t c = static_cast<std::size_t>(cl[i]) - 1;
    (d[i] == 1 ? v1 : v0)[c].push_back(y[i]);
    sh[c] += 1;
  }
  for (std::size_t c = 0; c < nc; ++c) {
    sh[c] = sh[c] / static_cast<double>(n);
    n1[c] = static_cast<double>(v1[c].size());
    n0[c] = static_cast<double>(v0[c].size());
    mu1[c] = v1[c].empty() ? NAN : rkmean(v1[c]);
    mu0[c] = v0[c].empty() ? NAN : rkmean(v0[c]);
    va1[c] = rkvar(v1[c]) / n1[c];
    va0[c] = rkvar(v0[c]) / n0[c];
  }
  std::vector<std::vector<double>> pc;
  for (const std::vector<double> *p : pv) {
    std::vector<double> q(nc);
    std::vector<bool> got(nc, false);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t c = static_cast<std::size_t>(cl[i]) - 1;
      if (!got[c]) {
        got[c] = true;
        q[c] = (*p)[i];
      }
    }
    pc.push_back(q);
  }
  bool bad = false;
  auto lin = [&](const std::vector<double> &c1, const std::vector<double> &c0, double &e, double &s) {
    long double se = 0, sv = 0;
    for (std::size_t c = 0; c < nc; ++c) {
      if ((c1[c] != 0 && n1[c] < 2) || (c0[c] != 0 && n0[c] < 2)) bad = true;
      const double t1 = c1[c] == 0 ? 0 : c1[c] * mu1[c], t0 = c0[c] == 0 ? 0 : c0[c] * mu0[c];
      const double w1 = c1[c] == 0 ? 0 : c1[c] * c1[c] * va1[c], w0 = c0[c] == 0 ? 0 : c0[c] * c0[c] * va0[c];
      se += static_cast<long double>(sh[c]) * (t1 + t0);
      sv += static_cast<long double>(sh[c]) * sh[c] * (w1 + w0);
    }
    e = static_cast<double>(se);
    s = std::sqrt(static_cast<double>(sv));
  };
  auto mcs = [&](const std::vector<double> &p) {
    std::vector<double> u(n);
    for (std::size_t i = 0; i < n; ++i) u[i] = p[i] * cs[i];
    return rkmean(u);
  };
  const std::size_t m = pv.size() == 2 ? 3 : 1;
  Mat r(2, static_cast<int>(m));
  for (std::size_t k = 0; k < pv.size(); ++k) {
    std::vector<double> c0(nc);
    for (std::size_t c = 0; c < nc; ++c) c0[c] = 1 - pc[k][c];
    lin(pc[k], c0, r(0, static_cast<int>(k)), r(1, static_cast<int>(k)));
  }
  for (std::size_t k = 0; k < pv.size(); ++k) r(0, static_cast<int>(k)) = r(0, static_cast<int>(k)) - mcs(*pv[k]);
  if (pv.size() == 2) {
    std::vector<double> dp(nc), dm(nc), dv(n);
    for (std::size_t c = 0; c < nc; ++c) {
      dp[c] = pc[0][c] - pc[1][c];
      dm[c] = -dp[c];
    }
    lin(dp, dm, r(0, 2), r(1, 2));
    for (std::size_t i = 0; i < n; ++i) dv[i] = (*pv[0])[i] - (*pv[1])[i];
    r(0, 2) = r(0, 2) - mcs(dv);
  }
  out.add("r", mnode(r));
  out.add("share", vec(sh));
  out.add("n1", ivec(n1));
  out.add("n0", ivec(n0));
  out.add("mean1", vec(mu1));
  out.add("mean0", vec(mu0));
  out.add("pc1", vec(pc[0]));
  if (pc.size() == 2) out.add("pc2", vec(pc[1]));
  out.add("bad", lgl(bad));
  return true;
}

// ppssmp() (R/ppssmp.R): the inclusion probabilities proportional to a
// (n units, any above 1 taken with certainty, .pppik()).
bool k_pppik(const Node &a, Node &out, std::string &) {
  const std::vector<double> &s = a.at("size")->d;
  const double n = a.at("n")->d[0];
  const std::size_t N = s.size();
  std::vector<bool> ct(N, false), r(N);
  std::vector<double> p;
  for (;;) {
    double nc = 0;
    long double S = 0;
    for (std::size_t i = 0; i < N; ++i) {
      nc += ct[i];
      r[i] = !ct[i] && s[i] > 0;
      if (r[i]) S += s[i];
    }
    p.clear();
    bool any = false;
    for (std::size_t i = 0; i < N; ++i) {
      if (!r[i]) continue;
      p.push_back((n - nc) * s[i] / static_cast<double>(S));
      any = any || p.back() >= 1;
    }
    if (!any) break;
    std::size_t q = 0;
    for (std::size_t i = 0; i < N; ++i) {
      if (r[i] && p[q++] >= 1) ct[i] = true;
    }
  }
  std::vector<double> pik(N, 0.0);
  std::size_t q = 0;
  for (std::size_t i = 0; i < N; ++i) {
    if (ct[i]) pik[i] = 1;
    if (r[i]) pik[i] = p[q++];
  }
  out = vec(pik);
  return true;
}

inline void ppsnap(double &x) {
  if (x < 1e-9) x = 0;
  if (x > 1 - 1e-9) x = 1;
}

// .ppduel(): the pair (a, b) after one duel with the uniform u.
inline void ppduel(double &a, double &b, double u) {
  const double s = a + b;
  double x, y;
  if (s < 1) {
    if (u < a / s) {
      x = s;
      y = 0;
    } else {
      x = 0;
      y = s;
    }
  } else if (u < (1 - b) / (2 - s)) {
    x = 1;
    y = s - 1;
  } else {
    x = s - 1;
    y = 1;
  }
  ppsnap(x);
  ppsnap(y);
  a = x;
  b = y;
}

// .ppnull(): a vector of the null space of b (q x m, q < m), by
// Gauss-Jordan elimination with partial pivoting.
inline std::vector<double> ppnull(Mat b) {
  const int q = b.r, m = b.c;
  std::vector<double> v(static_cast<std::size_t>(m), 0.0);
  if (q == 0) {
    v[0] = 1;
    return v;
  }
  double mx = 0;
  for (double e : b.v) mx = std::fmax(mx, std::fabs(e));
  const double tol = 1e-12 * std::fmax(1, mx);
  std::vector<int> piv;
  int r = 0;
  for (int j = 0; j < m; ++j) {
    if (r >= q) break;
    int i = r;
    for (int l = r + 1; l < q; ++l) {
      if (std::fabs(b(l, j)) > std::fabs(b(i, j))) i = l;
    }
    if (std::fabs(b(i, j)) <= tol) continue;
    if (i != r) {
      for (int c = 0; c < m; ++c) std::swap(b(i, c), b(r, c));
    }
    const double pv = b(r, j);
    for (int c = 0; c < m; ++c) b(r, c) = b(r, c) / pv;
    for (int l = 0; l < q; ++l) {
      const double f = b(l, j);
      if (l != r && f != 0) {
        for (int c = 0; c < m; ++c) b(l, c) = b(l, c) - f * b(r, c);
      }
    }
    piv.push_back(j);
    ++r;
  }
  int fr = 0;
  while (std::find(piv.begin(), piv.end(), fr) != piv.end()) ++fr;
  v[static_cast<std::size_t>(fr)] = 1;
  for (std::size_t t = 0; t < piv.size(); ++t) v[static_cast<std::size_t>(piv[t])] = -b(static_cast<int>(t), fr);
  return v;
}

// ppssmp(): the sample (TRUE drawn) by method sys, pivot, lpm or cube
// from pik, the uniforms u and the balancing x (.ppsys(), .pppiv(),
// .pplpm(), .ppcube(), .ppend()).
bool k_ppdraw(const Node &a, Node &out, std::string &err) {
  std::vector<double> p = a.at("pik")->d;
  const std::vector<double> &u = a.at("u")->d, pik = p;
  const std::string mt = a.at("method")->s[0];
  const std::size_t N = p.size();
  Mat x;
  if (has(a, "x") && !getm(a, "x", x, err)) return false;
  std::size_t k = 0;
  auto open = [&](std::size_t i) { return p[i] > 0 && p[i] < 1; };
  std::vector<double> s(N, 0.0);
  if (mt == "sys") {
    long double c = 0;
    double prev = std::ceil(0 - u[0]);
    for (std::size_t i = 0; i < N; ++i) {
      c += p[i];
      const double cur = std::ceil(static_cast<double>(c) - u[0]);
      s[i] = cur - prev == 1;
      prev = cur;
    }
    out = lgl(false);
    out.k = Node::LGL;
    out.d = s;
    return true;
  }
  if (mt == "pivot") {
    std::size_t aa = 0;
    bool have = false;
    std::vector<std::size_t> f;
    for (std::size_t i = 0; i < N; ++i) {
      if (open(i)) f.push_back(i);
    }
    for (std::size_t b : f) {
      if (!have) {
        aa = b;
        have = true;
        continue;
      }
      ppduel(p[aa], p[b], u[k++]);
      if (open(aa)) continue;
      if (open(b)) aa = b;
      else have = false;
    }
  } else if (mt == "lpm") {
    for (;;) {
      std::vector<std::size_t> d;
      for (std::size_t i = 0; i < N; ++i) {
        if (open(i)) d.push_back(i);
      }
      const std::size_t m = d.size();
      if (m < 2) break;
      const std::size_t aa = d[static_cast<std::size_t>(std::floor(u[k++] * m))];
      std::size_t b = N;
      double bd = 0;
      for (std::size_t o : d) {
        if (o == aa) continue;
        long double z = 0;
        for (int c = 0; c < x.c; ++c) {
          const double e = x(static_cast<int>(o), c) - x(static_cast<int>(aa), c);
          z += static_cast<long double>(e) * e;
        }
        const double dz = static_cast<double>(z);
        if (b == N || dz < bd) {
          b = o;
          bd = dz;
        }
      }
      ppduel(p[aa], p[b], u[k++]);
    }
  } else {
    const int nc = x.c + 1;
    Mat z(static_cast<int>(N), nc);
    for (std::size_t i = 0; i < N; ++i) {
      const int r = static_cast<int>(i);
      if (pik[i] == 0) continue;
      z(r, 0) = 1;
      for (int c = 0; c < x.c; ++c) z(r, c + 1) = x(r, c) / pik[i];
    }
    for (;;) {
      std::vector<std::size_t> d;
      for (std::size_t i = 0; i < N; ++i) {
        if (open(i)) d.push_back(i);
      }
      if (d.empty()) break;
      const int q = std::min(nc, static_cast<int>(d.size()) - 1);
      Mat b(q, q + 1);
      for (int r = 0; r < q; ++r) {
        for (int c = 0; c <= q; ++c) b(r, c) = z(static_cast<int>(d[static_cast<std::size_t>(c)]), r);
      }
      const std::vector<double> v = ppnull(b);
      double l1 = INFINITY, l2 = INFINITY;
      for (int c = 0; c <= q; ++c) {
        const double ps = p[d[static_cast<std::size_t>(c)]], vc = v[static_cast<std::size_t>(c)];
        if (vc > 0) {
          l1 = std::fmin(l1, (1 - ps) / vc);
          l2 = std::fmin(l2, ps / vc);
        } else if (vc < 0) {
          l1 = std::fmin(l1, ps / -vc);
          l2 = std::fmin(l2, (1 - ps) / -vc);
        }
      }
      const bool up = u[k++] < l2 / (l1 + l2);
      for (int c = 0; c <= q; ++c) {
        double &e = p[d[static_cast<std::size_t>(c)]];
        e = up ? e + l1 * v[static_cast<std::size_t>(c)] : e - l2 * v[static_cast<std::size_t>(c)];
        ppsnap(e);
      }
    }
  }
  // .ppend(): the units left open, each by its own uniform
  for (std::size_t i = 0; i < N; ++i) {
    if (open(i)) p[i] = u[k++] < p[i] ? 1 : 0;
  }
  for (std::size_t i = 0; i < N; ++i) s[i] = p[i] == 1;
  out = lgl(false);
  out.d = s;
  return true;
}

// prepri(): the M/G/1 queue with r preemptive-resume priority classes
// (rates lam, service rates mu, squared coefficients of variation cs2):
// rho, sig (cumsum(), long double), l, w and wq of each class, and the
// totals L (sum()) and W.
bool k_prepri(const Node &a, Node &out, std::string &) {
  const std::vector<double> &lam = a.at("lam")->d, &mu = a.at("mu")->d, &cs2 = a.at("cs2")->d;
  const std::size_t r = lam.size();
  std::vector<double> rho(r), sig(r), l(r), w(r), wq(r);
  long double c = 0, c2 = 0, sl = 0, sm = 0;
  for (std::size_t i = 0; i < r; ++i) {
    rho[i] = lam[i] / mu[i];
    c += rho[i];
    sig[i] = static_cast<double>(c);
  }
  for (std::size_t i = 0; i < r; ++i) {
    const double s0 = i ? sig[i - 1] : 0, es2 = (1 + cs2[i]) / (mu[i] * mu[i]);
    c2 += static_cast<long double>(lam[i]) * es2;
    l[i] = rho[i] / (1 - s0) + lam[i] * static_cast<double>(c2) / (2 * (1 - s0) * (1 - sig[i]));
    w[i] = lam[i] > 0 ? l[i] / lam[i] : NAN;
    wq[i] = w[i] - 1 / mu[i];
    sl += l[i];
    sm += lam[i];
  }
  out.add("rho", vec(rho));
  out.add("sig", vec(sig));
  out.add("l", vec(l));
  out.add("w", vec(w));
  out.add("wq", vec(wq));
  out.add("L", num(static_cast<double>(sl)));
  out.add("W", num(static_cast<double>(sl) / static_cast<double>(sm)));
  return true;
}

// ptintv(): the patrol interval pi of each beat (units given), or the
// units u and the units per shift npp (pi given); the arguments recycled
// to one length.
bool k_ptintv(const Node &a, Node &out, std::string &) {
  const std::vector<double> &mi = a.at("mi")->d, &sp = a.at("sp")->d, &fu = a.at("fu")->d, &v = a.at("v")->d,
                            &wc = a.at("wc")->d, &sl = a.at("sl")->d;
  const bool un = a.at("un")->d[0] != 0;
  const std::size_t n = mi.size();
  std::vector<double> x(n), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (un) {
      x[i] = mi[i] / (v[i] * sp[i] * fu[i]);
    } else {
      x[i] = mi[i] * wc[i] / (sp[i] * fu[i] * v[i] * 168);
      y[i] = x[i] * 24 / sl[i];
    }
  }
  out.add("x", vec(x));
  if (!un) out.add("y", vec(y));
  return true;
}

// ptstaf(): the patrol staffing from workload, per period: work, busy,
// duty, the officers to assign asgn and nint (whole, a product within
// 1e-9 of a whole number not lifted), si per officer on duty (on given)
// and the total of nint (sum()).
bool k_ptstaf(const Node &a, Node &out, std::string &) {
  const std::vector<double> &cfs = a.at("cfs")->d, &tpc = a.at("tpc")->d, &bk = a.at("bkup")->d,
                            &pl = a.at("plen")->d, &dy = a.at("days")->d, &sh = a.at("share")->d,
                            &srf = a.at("srf")->d;
  const Node *on = a.at("on");
  const std::size_t n = cfs.size();
  std::vector<double> w(n), b(n), d(n), as(n), ni(n), si;
  long double tot = 0;
  for (std::size_t i = 0; i < n; ++i) {
    w[i] = cfs[i] * (1 + bk[i]) * tpc[i];
    b[i] = w[i] / (pl[i] * dy[i]);
    d[i] = b[i] / sh[i];
    as[i] = d[i] * srf[i];
    ni[i] = std::ceil(as[i] - 1e-9 * std::fmax(1, as[i]));
    tot += ni[i];
    if (on) si.push_back(b[i] / on->d[i]);
  }
  out.add("work", vec(w));
  out.add("busy", vec(b));
  out.add("duty", vec(d));
  out.add("asgn", vec(as));
  out.add("nint", vec(ni));
  if (on) out.add("si", vec(si));
  out.add("tot", num(static_cast<double>(tot)));
  return true;
}

// mnlogt(): the numbers of a matrix argument and its extents.
static const std::vector<double> &mnm(const Node &a, const char *nm, std::size_t &r, std::size_t &c) {
  const Node *x = a.at(nm);
  r = x->dim.size() == 2 ? static_cast<std::size_t>(x->dim[0]) : x->d.size();
  c = x->dim.size() == 2 ? static_cast<std::size_t>(x->dim[1]) : 1;
  return x->d;
}
static Node mnmat(const std::vector<double> &v, std::size_t r, std::size_t c) {
  Mat m(static_cast<int>(r), static_cast<int>(c));
  m.v = v;
  return mnode(m);
}
static std::vector<int> mnint(const std::vector<double> &v) {
  std::vector<int> o(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) o[i] = static_cast<int>(v[i]);
  return o;
}

// .mnlp(): the probabilities and their logs at the coefficients b (p x J).
bool k_mnlp(const Node &a, Node &out, std::string &) {
  std::size_t n, p, pb, J;
  const std::vector<double> &X = mnm(a, "x", n, p), &b = mnm(a, "b", pb, J);
  const mnv::Pr r = mnv::mprob(X, n, p, b, J);
  out.add("p", mnmat(r.p, n, J + 1));
  out.add("lp", mnmat(r.lp, n, J + 1));
  return true;
}

// .mnlcov(): the inverse of the information at the probabilities p
// (n x K), on the scale of x (mnv::mcov()); NA throughout when the
// information is not positive definite.
bool k_mnlcov(const Node &a, Node &out, std::string &) {
  std::size_t n, p, np, K;
  const std::vector<double> &X = mnm(a, "x", n, p), &P = mnm(a, "p", np, K);
  const std::size_t q = p * (K - 1);
  std::vector<double> v;
  if (!mnv::mcov(X, n, p, P, K - 1, a.at("w")->d, v)) v.assign(q * q, std::numeric_limits<double>::quiet_NaN());
  out = mnmat(v, q, q);
  return true;
}

// .mnlfit(): Newton-Raphson; sep 1-based.
bool k_mnlfit(const Node &a, Node &out, std::string &) {
  std::size_t n, p;
  const std::vector<double> &X = mnm(a, "x", n, p);
  const mnv::Mf k = mnv::mfit(X, n, p, mnint(a.at("yc")->d), a.at("w")->d,
                              static_cast<std::size_t>(a.at("k")->d[0]), static_cast<int>(a.at("maxit")->d[0]));
  std::vector<double> sep;
  for (std::size_t u : k.sep) sep.push_back(static_cast<double>(u + 1));
  out.add("b", vec(k.b));
  out.add("ll", num(k.ll));
  out.add("iter", ival(k.iter));
  out.add("conv", num(k.conv));
  out.add("sep", ivec(sep));
  out.add("sing", lgl(k.sing));
  return true;
}

// .mdlrk(): the columns of x (n x p) that are constant or a combination
// of the columns before them, 1-based (dstd::alias(), which the command
// line's md::indep() calls too); ext: the model has an intercept outside x.
bool k_dsrank(const Node &a, Node &out, std::string &err) {
  std::size_t n, p;
  const std::vector<double> &X = mnm(a, "x", n, p);
  bool ext = false;
  if (!getb(a, "ext", ext, err)) return false;
  std::vector<double> bad;
  for (std::size_t j : dstd::alias(X.data(), n, p, ext)) bad.push_back(static_cast<double>(j + 1));
  out.add("bad", ivec(bad));
  return true;
}

// .mnlhalf(): the step s from b, halved while it lowers the
// log-likelihood ll.
bool k_mnlhalf(const Node &a, Node &out, std::string &) {
  std::size_t n, p, pb, J;
  const std::vector<double> &X = mnm(a, "x", n, p);
  std::vector<double> b = mnm(a, "b", pb, J);
  double ll = a.at("ll")->d[0];
  mnv::mhalf(X, n, p, J, mnint(a.at("yc")->d), a.at("w")->d, a.at("s")->d, b, ll);
  out.add("B", mnmat(b, pb, J));
  out.add("ll", num(ll));
  return true;
}

// .mnlame(): the average effects of the columns but the first on each
// category and their delta-method errors (column-major by column).
bool k_mnlame(const Node &a, Node &out, std::string &) {
  std::size_t n, p, pb, J, nv, cv;
  const std::vector<double> &X = mnm(a, "x", n, p), &b = mnm(a, "b", pb, J), &v = mnm(a, "v", nv, cv);
  const std::vector<double> &fd = a.at("fac")->d;
  std::vector<char> fac(fd.size());
  for (std::size_t m = 0; m < fd.size(); ++m) fac[m] = fd[m] != 0;
  const std::vector<int> asg = mnint(a.at("asg")->d);
  const std::size_t K = J + 1, q = p * J;
  std::vector<double> est, se, e, gv(q);
  std::vector<std::vector<double>> g;
  for (std::size_t j = 1; j < p; ++j) {
    mnv::mame1(j, X, n, p, fac, asg, b, J, a.at("wn")->d, e, g);
    for (std::size_t k = 0; k < K; ++k) {
      // rowSums((g %*% v) * g)
      std::fill(gv.begin(), gv.end(), 0.0);
      for (std::size_t c = 0; c < q; ++c) {
        kutil::intr(static_cast<double>(q));
        for (std::size_t r = 0; r < q; ++r) gv[c] += v[c * q + r] * g[k][r];
      }
      long double s = 0;
      for (std::size_t c = 0; c < q; ++c) s += static_cast<long double>(gv[c]) * g[k][c];
      est.push_back(e[k]);
      se.push_back(std::sqrt(mnv::max0(static_cast<double>(s))));
    }
  }
  out.add("est", vec(est));
  out.add("se", vec(se));
  return true;
}

// .mnlprb(): the probabilities at the profiles xa and their
// delta-method errors (np x K each).
bool k_mnlprb(const Node &a, Node &out, std::string &) {
  std::size_t np, p, pb, J, nv, cv;
  const std::vector<double> &xa = mnm(a, "xa", np, p), &b = mnm(a, "b", pb, J), &v = mnm(a, "v", nv, cv);
  const std::size_t K = J + 1, q = p * J;
  const mnv::Pr P = mnv::mprob(xa, np, p, b, J);
  std::vector<double> se(np * K), xi(p), pi(K), vg(q);
  const std::vector<double> one(1, 1.0);
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t m = 0; m < p; ++m) xi[m] = xa[m * np + i];
    for (std::size_t k = 0; k < K; ++k) pi[k] = P.p[k * np + i];
    for (std::size_t k = 0; k < K; ++k) {
      const std::vector<double> g = mnv::mgr(xi, 1, p, pi, J, k, one);
      // sum(g * (v %*% g))
      std::fill(vg.begin(), vg.end(), 0.0);
      for (std::size_t c = 0; c < q; ++c) {
        kutil::intr(static_cast<double>(q));
        for (std::size_t r = 0; r < q; ++r) vg[r] += g[c] * v[c * q + r];
      }
      long double s = 0;
      for (std::size_t r = 0; r < q; ++r) s += static_cast<long double>(g[r]) * vg[r];
      se[k * np + i] = std::sqrt(mnv::max0(static_cast<double>(s)));
    }
  }
  out.add("p", mnmat(P.p, np, K));
  out.add("se", mnmat(se, np, K));
  return true;
}

// .mlvfit(): Newton's method on (beta, log sigma) from par, with the
// Hessian (none when bnd) and the modes, scales, nodes and posterior
// node weights of the groups (g 1-based, ng groups; z and lw the rule).
bool k_mlvfit(const Node &a, Node &out, std::string &) {
  mnv::Lvd d;
  std::size_t n, p;
  d.X = mnm(a, "x", n, p);
  d.n = n;
  d.p = p;
  d.y = a.at("y")->d;
  d.w = a.at("w")->d;
  d.G = static_cast<std::size_t>(a.at("ng")->d[0]);
  for (double v : a.at("g")->d) d.g.push_back(static_cast<std::size_t>(v) - 1);
  mnv::Gh q;
  q.z = a.at("z")->d;
  q.lw = a.at("lw")->d;
  const mnv::Lf k = mnv::lvfit(a.at("par")->d, d, q);
  const std::size_t m = k.par.size();
  out.add("par", vec(k.par));
  out.add("ll", num(k.ll));
  out.add("iter", ival(k.iter));
  out.add("conv", num(k.conv));
  out.add("bnd", lgl(k.bnd));
  if (!k.bnd) {
    out.add("H", mnmat(k.H, m, m));
    std::vector<double> V = k.V;
    if (V.size() != m * m) V.assign(m * m, std::numeric_limits<double>::quiet_NaN());
    out.add("V", mnmat(V, m, m));
  }
  out.add("v", vec(k.post.v));
  out.add("sh", vec(k.post.sh));
  out.add("vk", mnmat(k.post.vk, d.G, q.z.size()));
  out.add("om", mnmat(k.post.om, d.G, q.z.size()));
  return true;
}

// .mlvstp(): the Newton step for the negative Hessian a and gradient g.
bool k_mlvstp(const Node &a, Node &out, std::string &err) {
  std::vector<double> s;
  if (!mnv::lvstp(a.at("a")->d, a.at("g")->d, s)) {
    err = "the matrix is not positive definite for any inflation of its diagonal";
    return false;
  }
  out.add("s", vec(s));
  return true;
}

}  // namespace svk

#endif
