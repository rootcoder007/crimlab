// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// rndtst(), ltnsq(), fct2k(), blndix() and rctanc() (R/trl.R), pkconc()
// and psydose() (R/pkc.R) for clab_jrun(). The same numbers in the same
// order of operations as the R code; R's sum() and colSums() add in long
// double, which nsum() matches. The uniforms are clab_unif(), the kernel
// of cunif(); the logistic fit is clab_lgtreg(), the kernel of lgtreg().

namespace vr {

// .xpopen(): one number strictly between 0 and 1, def when left out.
inline bool trlopen(Ctx& c, const char* nm, double def, double& v) {
  Nv d;
  CK(cknumd(c, nm, def, d));
  v = d[0];
  if (!(v > 0 && v < 1)) return ckstop(c, "`%s` must be one number strictly between 0 and 1", nm);
  return true;
}

// .xpseed(): R draws a seed left out; here it must be given.
inline bool trlseed(Ctx& c, double& s) {
  if (!c.has("seed")) return c.fail("`seed` is needed outside R: one whole number from 0.");
  Nv d;
  CK(cknum(c, c["seed"], "seed", d, true, 0, 2147483647.0, false, true));
  s = d[0];
  return true;
}

// The values of an argument as an array (one value is an array of one).
inline const std::vector<Val>& trlarr(const Val& o, std::vector<Val>& tmp) {
  if (o.t == Val::ARR || o.t == Val::OBJ) return o.a;
  tmp.assign(1, o);
  return tmp;
}

// .trl01(): 0 or 1 (or false, true), n of them.
inline bool trl01(Ctx& c, std::size_t n, std::vector<double>& tr) {
  const Val& o = c["tr"];
  tr.clear();
  std::vector<Val> tmp;
  bool ok = o.t != Val::NUL && vlen(o) == n;
  for (const Val& e : trlarr(o, tmp)) {
    if (!ok) break;
    if (e.t == Val::BOOL)
      tr.push_back(e.b ? 1 : 0);
    else if (e.t == Val::NUM && (e.n == 0 || e.n == 1))
      tr.push_back(e.n);
    else
      ok = false;
  }
  if (!ok) return ckstop(c, "`tr` must be 0 or 1 (or FALSE, TRUE), one per value of `y`");
  return true;
}

// .trllab(): n labels, none missing, as codes from 1 by the sorted
// distinct labels (bytes).
inline bool trllab(Ctx& c, const Val& o, const char* nm, std::size_t n, std::vector<int>& cd,
                   std::vector<std::string>& lev) {
  std::vector<std::string> s;
  bool ok = o.t != Val::NUL && vlen(o) == n && alabs(o, s);
  if (ok && (o.t == Val::ARR || o.t == Val::OBJ)) {
    for (const Val& e : o.a) ok = ok && e.t != Val::ARR && e.t != Val::OBJ;
  }
  if (!ok) return ckstop(c, "`%s` must be labels, one per value of `y`, none missing", nm);
  lev = s;
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  cd.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    cd[i] = sat<int>(std::lower_bound(lev.begin(), lev.end(), s[i]) - lev.begin()) + 1;
  }
  return true;
}

// The midranks of x.
inline std::vector<double> trlrank(const std::vector<double>& x) {
  std::vector<double> r(x.size());
  clab_midrk(x.data(), sat<int>(x.size()), r.data());
  return r;
}

// sum(), in the precision of R's.
inline double trlsum(const std::vector<double>& x) { return nsum(x.data(), x.size()); }

// rndtst()

struct Trlb {
  std::vector<int> c;         // codes from 1
  std::vector<double> m, n1;  // sizes and treated per block
  std::vector<double> a, w0;  // the weights of T()
  std::size_t nb = 0;
};

// T() of the assignment z (column j of an n-row 0/1 matrix) for v.
inline double trlT(const std::vector<char>& z, std::size_t j, const std::vector<double>& v, const Trlb& b) {
  const std::size_t n = v.size();
  std::vector<double> s(n), t(n);
  for (std::size_t i = 0; i < n; ++i) {
    s[i] = (z[j * n + i] ? 1.0 : 0.0) * (b.a[i] * v[i]);
    t[i] = b.w0[i] * v[i];
  }
  return trlsum(s) - trlsum(t);
}
inline std::vector<double> trlTs(const std::vector<char>& z, std::size_t m, const std::vector<double>& v,
                                 const Trlb& b) {
  std::vector<double> o(m);
  for (std::size_t j = 0; j < m; ++j) o[j] = trlT(z, j, v, b);
  return o;
}

// The aligned ranks of v.
inline std::vector<double> trlrk(const std::vector<double>& v, const Trlb& b) {
  if (b.nb == 1) return trlrank(v);
  std::vector<double> mu(b.nb), e(v.size());
  for (std::size_t k = 0; k < b.nb; ++k) {
    std::vector<double> s;
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (b.c[i] == sat<int>(k) + 1) s.push_back(v[i]);
    }
    mu[k] = trlsum(s) / b.m[k];
  }
  for (std::size_t i = 0; i < v.size(); ++i) e[i] = v[i] - mu[sat<std::size_t>(b.c[i] - 1)];
  return trlrank(e);
}

// .trlp(): the one-sided p-values (greater, less).
inline void trlp(const std::vector<double>& a, double t0, double vmax, double cc, double& pg, double& pl) {
  const double tol = 1e-9 * (std::fabs(t0) + vmax);
  const double m = static_cast<double>(a.size()) + cc;
  double kg = 0, kl = 0;
  for (double x : a) {
    kg += x >= t0 - tol;
    kl += x <= t0 + tol;
  }
  pg = (cc + kg) / m;
  pl = (cc + kl) / m;
}
inline double trlmaxabs(const std::vector<double>& v) {
  double m = 0;
  for (double x : v) m = std::max(m, std::fabs(x));
  return m;
}

// choose(n, k) of whole numbers.
inline double trlchoose(double n, double k) {
  double r = 1;
  for (double i = 1; i <= k; ++i) r = r * (n - k + i) / i;
  return std::round(r);
}

// .trlenum(): every assignment, block 1's choice fastest, each block's
// choices in the order of combn().
inline std::vector<char> trlenum(const Trlb& b, std::size_t& mt) {
  const std::size_t n = b.c.size();
  std::vector<std::vector<std::size_t>> ix(b.nb);
  for (std::size_t i = 0; i < n; ++i) ix[sat<std::size_t>(b.c[i] - 1)].push_back(i);
  std::vector<std::vector<std::vector<std::size_t>>> cm(b.nb);
  for (std::size_t k = 0; k < b.nb; ++k) {
    const std::size_t mk = ix[k].size(), r = sat<std::size_t>(b.n1[k]);
    std::vector<std::size_t> s(r);
    for (std::size_t q = 0; q < r; ++q) s[q] = q;
    for (;;) {
      cm[k].push_back(s);
      std::size_t q = r;
      while (q > 0 && s[q - 1] == mk - r + q - 1) --q;
      if (q == 0) break;
      ++s[q - 1];
      for (std::size_t u = q; u < r; ++u) s[u] = s[u - 1] + 1;
    }
  }
  mt = 1;
  for (const auto& x : cm) mt *= x.size();
  std::vector<char> z(n * mt, 0);
  std::vector<std::size_t> at(b.nb, 0);
  for (std::size_t j = 0; j < mt; ++j) {
    for (std::size_t k = 0; k < b.nb; ++k) {
      for (std::size_t q : cm[k][at[k]]) z[j * n + ix[k][q]] = 1;
    }
    for (std::size_t k = 0; k < b.nb; ++k) {
      if (++at[k] < cm[k].size()) break;
      at[k] = 0;
    }
  }
  return z;
}

// .trlmc(): in draw j, in each block, the units with the n1 smallest of
// the uniforms j n to (j + 1) n - 1 (ties by position).
inline std::vector<char> trlmc(const Trlb& b, std::size_t np, double seed) {
  const std::size_t n = b.c.size();
  std::vector<double> u(n * np);
  clab_unif(seed, sat<int>(n * np), u.data());
  std::vector<char> z(n * np, 0);
  std::vector<std::vector<std::size_t>> ix(b.nb);
  for (std::size_t i = 0; i < n; ++i) ix[sat<std::size_t>(b.c[i] - 1)].push_back(i);
  for (std::size_t j = 0; j < np; ++j) {
    for (std::size_t k = 0; k < b.nb; ++k) {
      std::vector<std::size_t> o = ix[k];
      std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return u[j * n + x] < u[j * n + y]; });
      for (std::size_t q = 0; q < sat<std::size_t>(b.n1[k]); ++q) z[j * n + o[q]] = 1;
    }
  }
  return z;
}

inline double trlal(int alt, double level) { return alt == 0 ? (1 - level) / 2 : 1 - level; }

// .trlcid(): the ends are order statistics of (a - t0) / (b - 1).
inline void trlcid(const std::vector<double>& a, const std::vector<double>& bb, const std::vector<char>& same,
                   double t0, int alt, double level, double cc, double& lo, double& hi) {
  const double al = trlal(alt, level);
  std::vector<double> d;
  double ns = 0;
  for (std::size_t j = 0; j < a.size(); ++j) {
    if (same[j])
      ns += 1;
    else
      d.push_back((a[j] - t0) / (bb[j] - 1));
  }
  std::sort(d.begin(), d.end());
  const double jj = std::floor(al * (static_cast<double>(a.size()) + cc) - cc - ns) + 1;
  lo = jj <= 0 ? -Inf : d[sat<std::size_t>(jj) - 1];
  hi = jj <= 0 ? Inf : d[d.size() - sat<std::size_t>(jj)];
  if (alt == 2) lo = -Inf;
  if (alt == 1) hi = Inf;
}

// .trlbis(): where ok() turns from false to true, by 60 bisections.
template <class F>
inline double trlbis(F ok, double a, double b, double out) {
  if (ok(a) || !ok(b)) return out;
  for (int i = 0; i < 60; ++i) {
    const double m = (a + b) / 2;
    if (ok(m))
      b = m;
    else
      a = m;
  }
  return (a + b) / 2;
}

// rndtst(stat = "ratio"): matched pairs with a 0/1 outcome, the exact
// McNemar test and the Clopper-Pearson interval for the ratio of discordant
// pairs, as .trlrat() of R/trl.R.
bool rndrat(Ctx& c, const std::vector<double>& y, const std::vector<double>& tr, const Trlb& b, bool blk,
            int alt, double level, Val& out) {
  for (double v : y) {
    if (v != 0 && v != 1) return ckstop(c, "with `stat = \"ratio\"`, `y` must be 0 or 1 (a callback or not)");
  }
  bool pr = blk;
  for (double mk : b.m) pr = pr && mk == 2;
  if (!pr) return ckstop(c, "with `stat = \"ratio\"`, `block` must make pairs: two units each, one treated");
  std::vector<double> t1(b.nb), t0(b.nb);
  double s1 = 0, s0 = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    const std::size_t k = sat<std::size_t>(b.c[i] - 1);
    (tr[i] == 1 ? t1 : t0)[k] = y[i];
    (tr[i] == 1 ? s1 : s0) += y[i];
  }
  double n10 = 0, n01 = 0;
  for (std::size_t k = 0; k < b.nb; ++k) {
    n10 += t1[k] == 1 && t0[k] == 0;
    n01 += t1[k] == 0 && t0[k] == 1;
  }
  const double nd = n10 + n01;
  const double pg = clab_pbinom(n10 - 1, nd, 0.5, 0), pl = clab_pbinom(n10, nd, 0.5, 1);
  const double p = alt == 1 ? pg : (alt == 2 ? pl : std::min(1.0, 2 * std::min(pg, pl)));
  const double a = alt == 0 ? (1 - level) / 2 : 1 - level;
  const double lo = alt == 2 || n10 == 0 ? 0 : clab_qbeta(a, n10, n01 + 1, 1);
  const double hi = alt == 1 || n01 == 0 ? 1 : clab_qbeta(1 - a, n10 + 1, n01, 1);
  const double est = s1 / s0, ps = n10 / n01, l2 = lo / (1 - lo), h2 = hi / (1 - hi);
  Frame f;
  f.num("est", &est, 1);
  f.num("stat", &ps, 1);
  f.num("p", &p, 1);
  f.num("lo", &l2, 1);
  f.num("hi", &h2, 1);
  static const char *const an[] = {"two.sided", "greater", "less"};
  std::vector<double> d;
  for (double k = 0; k <= nd; ++k) d.push_back(clab_dbinom(k, nd, 0.5));
  out = vobj();
  put(out, "tab", f.o);
  put(out, "design", vstr("paired"));
  put(out, "stat", vstr("ratio"));
  put(out, "alt", vstr(an[alt]));
  put(out, "level", vnum(level));
  put(out, "exact", vbool(true));
  put(out, "nassign", vnum(std::pow(2.0, static_cast<double>(b.nb))));
  put(out, "seed", vnum(NA));
  put(out, "dist", unbox(vnums(d)));
  return true;
}

bool rndtst(Ctx& c, Val& out) {
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n = yv.n();
  std::vector<double> tr;
  CK(trl01(c, n, tr));
  Trlb b;
  std::vector<std::string> lev;
  const bool blk = c.has("block");
  if (blk)
    CK(trllab(c, c["block"], "block", n, b.c, lev));
  else
    b.c.assign(n, 1);
  b.nb = blk ? lev.size() : 1;
  b.m.assign(b.nb, 0);
  b.n1.assign(b.nb, 0);
  for (std::size_t i = 0; i < n; ++i) {
    b.m[sat<std::size_t>(b.c[i] - 1)] += 1;
    b.n1[sat<std::size_t>(b.c[i] - 1)] += tr[i];
  }
  for (std::size_t k = 0; k < b.nb; ++k) {
    if (b.n1[k] == 0 || b.n1[k] == b.m[k]) {
      return ckstop(
          c, blk ? "every block must hold treated and control units" : "`tr` must hold treated and control units");
    }
  }
  int st = 0, alt = 0;
  CK(ckarg(c, "stat", {"diff", "rank", "ratio"}, st));
  CK(ckarg(c, "alt", {"two.sided", "greater", "less", "abs"}, alt));
  double level = 0;
  CK(trlopen(c, "level", 0.95, level));
  Nv np;
  CK(cknumd(c, "nperm", 2000, np, 1, 1e6, false, true));
  if (static_cast<double>(n) * np[0] > 1e7)
    return ckstop(c, "`nperm` times the number of units must be at most 10000000");
  if (st == 2 && alt == 3) return ckstop(c, "`alt = \"abs\"` is for `stat = \"diff\"` or `\"rank\"`");
  if (st == 2) return rndrat(c, yv.v, tr, b, blk, alt, level, out);
  double tot = 1;
  for (std::size_t k = 0; k < b.nb; ++k) tot *= trlchoose(b.m[k], b.n1[k]);
  const bool exact = tot <= np[0];
  double seed = NA;
  std::size_t mt = 0;
  std::vector<char> z;
  if (exact) {
    z = trlenum(b, mt);
  } else {
    CK(trlseed(c, seed));
    mt = sat<std::size_t>(np[0]);
    z = trlmc(b, mt, seed);
  }
  const double dn = static_cast<double>(n);
  b.a.resize(n);
  b.w0.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = sat<std::size_t>(b.c[i] - 1);
    b.w0[i] = b.m[k] / (dn * (b.m[k] - b.n1[k]));
    b.a[i] = b.m[k] / (dn * b.n1[k]) + b.w0[i];
  }
  std::vector<char> obs(n);
  for (std::size_t i = 0; i < n; ++i) obs[i] = tr[i] == 1;
  const std::vector<double> v = st == 0 ? yv.v : trlrk(yv.v, b);
  const std::vector<double> a = trlTs(z, mt, v, b);
  const double t0 = trlT(obs, 0, v, b), cc = exact ? 0 : 1;
  double pg = 0, pl = 0;
  trlp(a, t0, trlmaxabs(v), cc, pg, pl);
  bool ab = false;
  double p = alt == 1 ? pg : (alt == 2 ? pl : std::min(1.0, 2 * std::min(pg, pl)));
  if (alt == 3) {
    const double tol = 1e-9 * (std::fabs(t0) + trlmaxabs(v));
    double k = 0;
    for (double x : a) k += std::fabs(x) >= std::fabs(t0) - tol;
    p = (cc + k) / (static_cast<double>(a.size()) + cc);
    ab = true;
    alt = 0;  // the interval of "abs" is the two-sided one
  }
  double lo = 0, hi = 0;
  if (st == 0) {
    std::vector<char> same(mt);
    for (std::size_t j = 0; j < mt; ++j) {
      bool s = true;
      for (std::size_t i = 0; i < n; ++i) s = s && (z[j * n + i] != 0) == (obs[i] != 0);
      same[j] = s;
    }
    trlcid(a, trlTs(z, mt, tr, b), same, t0, alt, level, cc, lo, hi);
  } else {
    const double al = trlal(alt, level);
    const double r = *std::max_element(yv.v.begin(), yv.v.end()) - *std::min_element(yv.v.begin(), yv.v.end());
    const double h = 2 * (r > 0 ? r : 1);
    auto pk = [&](double d, int k) {
      std::vector<double> w(n);
      for (std::size_t i = 0; i < n; ++i) w[i] = yv.v[i] - d * tr[i];
      const std::vector<double> vv = trlrk(w, b);
      double g = 0, l = 0;
      trlp(trlTs(z, mt, vv, b), trlT(obs, 0, vv, b), trlmaxabs(vv), cc, g, l);
      return k == 1 ? g : l;
    };
    lo = alt == 2 ? -Inf : trlbis([&](double d) { return pk(d, 1) > al; }, -h, h, -Inf);
    hi = alt == 1 ? Inf : trlbis([&](double d) { return pk(d, 2) <= al; }, -h, h, Inf);
  }
  bool pair = true;
  for (double mk : b.m) pair = pair && mk == 2;
  Frame f;
  const double est = trlT(obs, 0, yv.v, b);
  f.num("est", &est, 1);
  f.num("stat", &t0, 1);
  f.num("p", &p, 1);
  f.num("lo", &lo, 1);
  f.num("hi", &hi, 1);
  static const char *const sn[] = {"diff", "rank"}, *const an[] = {"two.sided", "greater", "less"};
  out = vobj();
  put(out, "tab", f.o);
  put(out, "design", vstr(b.nb == 1 ? "complete" : (pair ? "paired" : "blocked")));
  put(out, "stat", vstr(sn[st]));
  put(out, "alt", vstr(ab ? "abs" : an[alt]));
  put(out, "level", vnum(level));
  put(out, "exact", vbool(exact));
  put(out, "nassign", vnum(static_cast<double>(mt)));
  put(out, "seed", vnum(seed));
  put(out, "dist", vnums(a));
  return true;
}

// ltnsq()

// A k x k matrix of text (column-major) as an array of its rows.
inline Val trlsmat(const std::vector<std::string>& x, int k) {
  Val v = varr();
  for (int i = 0; i < k; ++i) {
    Val r = varr();
    for (int j = 0; j < k; ++j) r.a.push_back(vstr(x[sat<std::size_t>(i + k * j)]));
    v.a.push_back(r);
  }
  return v;
}

// order() of u: positions from 1, ties by position.
inline std::vector<int> trlorder(const double* u, int k) {
  std::vector<int> o(sat<std::size_t>(k));
  for (int i = 0; i < k; ++i) o[sat<std::size_t>(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return u[a] < u[b]; });
  for (int& x : o) ++x;
  return o;
}

// .trlgf2(): alpha v in GF(q).
inline int trlgf2(int v, int q) {
  int w = 2 * v;
  if (q > 2 && w >= q) w ^= q == 4 ? 7 : (q == 8 ? 11 : 19);
  return w;
}

// Gauss-Legendre nodes and weights of 16 points (.trlgl()).
inline void trlgl(double* x, double* w) {
  const int n = 16;
  for (int i = 1; i <= n / 2; ++i) {
    double z = std::cos(3.14159265358979323846 * (i - 0.25) / (n + 0.5)), pp = 0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1, p2 = 0, p3 = 0;
      for (int j = 1; j <= n; ++j) {
        p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1) * z * p2 - (j - 1.0) * p3) / j;
      }
      pp = n * (z * p1 - p2) / (z * z - 1);
      const double z1 = z;
      z = z1 - p1 / pp;
      if (std::fabs(z - z1) < 1e-15) break;
    }
    x[i - 1] = -z;
    x[n - i] = z;
    w[i - 1] = w[n - i] = 2 / ((1 - z * z) * pp * pp);
  }
}

// .trlptk(): the distribution function of the studentised range.
inline double trlptk(double q, double k, double nu) {
  double gx[16], gw[16];
  trlgl(gx, gw);
  std::vector<double> z(256), wz(256), s(512), ws(512);
  for (int pn = 0; pn < 16; ++pn) {
    for (int i = 0; i < 16; ++i) {
      const std::size_t j = sat<std::size_t>(pn * 16 + i);
      z[j] = (-8.0 + pn) + 0.5 * (gx[i] + 1);
      wz[j] = 0.5 * gw[i] * std::exp(-0.5 * z[j] * z[j]) / std::sqrt(2 * 3.14159265358979323846);
    }
  }
  const double lo = std::max(0.0, 1 - 8 / std::sqrt(nu));
  const double h = (1 + 8 / std::sqrt(nu) - lo) / 32;
  for (int pn = 0; pn < 32; ++pn) {
    for (int i = 0; i < 16; ++i) {
      const std::size_t j = sat<std::size_t>(pn * 16 + i);
      s[j] = (lo + h * pn) + 0.5 * h * (gx[i] + 1);
      const double ld = (nu / 2) * std::log(nu) - std::lgamma(nu / 2) - (nu / 2 - 1) * std::log(2.0) +
                        (nu - 1) * std::log(s[j]) - nu * s[j] * s[j] / 2;
      ws[j] = 0.5 * h * gw[i] * std::exp(ld);
    }
  }
  std::vector<double> col(256), tot(512);
  for (std::size_t j = 0; j < 512; ++j) {
    for (std::size_t i = 0; i < 256; ++i) {
      const double r = clab_pnorm(z[i]) - clab_pnorm(z[i] - q * s[j]);
      col[i] = wz[i] * std::pow(r, k - 1);
    }
    tot[j] = ws[j] * k * trlsum(col);
  }
  return trlsum(tot);
}

inline double trlqtk(double level, double k, double nu) {
  double a = 0, b = 1000;
  for (int i = 0; i < 60; ++i) {
    const double m = (a + b) / 2;
    if (trlptk(m, k, nu) < level)
      a = m;
    else
      b = m;
  }
  return (a + b) / 2;
}

struct Trlf {
  std::vector<int> c;
  std::vector<std::string> lev;
};

inline bool trlanv(Ctx& c, Val& out) {
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n = yv.n();
  const bool gr = c.has("greek");
  const double kk = std::round(std::sqrt(static_cast<double>(n)));
  if (kk * kk != static_cast<double>(n) || kk < 3 + gr) {
    return ckstop(c, "`y` must hold k^2 values of a square of order k, k from %d", 3 + gr);
  }
  const int k = sat<int>(kk);
  std::vector<const char*> nm = {"row", "col", "trt"};
  if (gr) nm.push_back("greek");
  std::vector<Trlf> fc(nm.size());
  for (std::size_t q = 0; q < nm.size(); ++q) {
    CK(trllab(c, c[nm[q]], nm[q], n, fc[q].c, fc[q].lev));
    if (sat<int>(fc[q].lev.size()) != k) return ckstop(c, "`%s` must hold %d distinct labels", nm[q], k);
  }
  bool ok = true;
  for (std::size_t a = 0; a < fc.size(); ++a) {
    for (std::size_t b = a + 1; b < fc.size(); ++b) {
      std::vector<int> t(sat<std::size_t>(k * k), 0);
      for (std::size_t i = 0; i < n; ++i) ++t[sat<std::size_t>((fc[a].c[i] - 1) * k + fc[b].c[i] - 1)];
      for (int x : t) ok = ok && x == 1;
    }
  }
  if (!ok) {
    return ckstop(c, gr ? "the data are not a Graeco-Latin square: each cell once, each treatment and Greek symbol "
                          "once in every row and every column, and each pair of them once"
                        : "the data are not a Latin square: each cell once, each treatment once in every row and "
                          "every column");
  }
  double level = 0;
  CK(trlopen(c, "level", 0.95, level));
  const double gm = trlsum(yv.v) / static_cast<double>(n);
  std::vector<std::vector<double>> mu(fc.size(), std::vector<double>(sat<std::size_t>(k)));
  std::vector<double> ss;
  for (std::size_t q = 0; q < fc.size(); ++q) {
    std::vector<double> dv(sat<std::size_t>(k));
    for (int j = 0; j < k; ++j) {
      std::vector<double> g;
      for (std::size_t i = 0; i < n; ++i) {
        if (fc[q].c[i] == j + 1) g.push_back(yv.v[i]);
      }
      mu[q][sat<std::size_t>(j)] = trlsum(g) / kk;
      dv[sat<std::size_t>(j)] = (mu[q][sat<std::size_t>(j)] - gm) * (mu[q][sat<std::size_t>(j)] - gm);
    }
    ss.push_back(kk * trlsum(dv));
  }
  std::vector<double> dt(n);
  for (std::size_t i = 0; i < n; ++i) dt[i] = (yv.v[i] - gm) * (yv.v[i] - gm);
  ss.push_back(std::max(trlsum(dt) - trlsum(ss), 0.0));
  const std::size_t nr = ss.size();
  const double dfe = (kk - 1) * (kk - 2 - gr);
  std::vector<double> df(nr, kk - 1), ms(nr), fv(nr, NA), pv(nr, NA);
  df[nr - 1] = dfe;
  for (std::size_t q = 0; q < nr; ++q) ms[q] = ss[q] / df[q];
  for (std::size_t q = 0; q + 1 < nr; ++q) {
    fv[q] = ms[q] / ms[nr - 1];
    pv[q] = clab_pf(fv[q], kk - 1, dfe, 0);
  }
  std::vector<std::string> src(nm.begin(), nm.end());
  src.push_back("resid");
  Frame tab;
  tab.str("source", src);
  tab.num("df", df);
  tab.num("ss", ss);
  tab.num("ms", ms);
  tab.num("f", fv);
  tab.num("p", pv);
  Frame mf;
  mf.str("trt", fc[2].lev);
  mf.num("mean", mu[2]);
  const double sd = std::sqrt(ms[nr - 1] / kk), hw = trlqtk(level, kk, dfe) * sd;
  std::vector<std::string> pr;
  std::vector<double> d, lo, hi, p;
  for (int i = 0; i < k; ++i) {
    for (int j = i + 1; j < k; ++j) {
      const double x = mu[2][sat<std::size_t>(j)] - mu[2][sat<std::size_t>(i)];
      pr.push_back(fc[2].lev[sat<std::size_t>(j)] + "-" + fc[2].lev[sat<std::size_t>(i)]);
      d.push_back(x);
      lo.push_back(x - hw);
      hi.push_back(x + hw);
      const double pp = 1 - trlptk(std::fabs(x) / sd, kk, dfe);
      p.push_back(std::min(std::max(pp, 0.0), 1.0));
    }
  }
  Frame hf;
  hf.str("pair", pr);
  hf.num("diff", d);
  hf.num("lo", lo);
  hf.num("hi", hi);
  hf.num("p", p);
  out = vobj();
  put(out, "tab", tab.o);
  put(out, "means", mf.o);
  put(out, "hsd", hf.o);
  put(out, "k", vnum(kk));
  put(out, "level", vnum(level));
  return true;
}

bool ltnsq(Ctx& c, Val& out) {
  if (c.has("y")) return trlanv(c, out);
  if (!c.has("k")) return ckstop(c, "give `k` to build a square, or `y` to analyse one");
  Nv kv;
  CK(cknum(c, c["k"], "k", kv, true, 2, 26, false, true));
  const int k = sat<int>(kv[0]);
  bool gr = false;
  CK(flagj(c, "graeco", false, gr));
  if (gr && (k == 2 || k == 6)) return ckstop(c, "no Graeco-Latin square of order %d exists", k);
  if (gr && k % 4 == 2) {
    return ckstop(c,
                  "Graeco-Latin squares of order %d exist (Bose, Shrikhande and Parker 1960) but are not built here: "
                  "give an order that is odd or a multiple of 4",
                  k);
  }
  double seed = 0;
  CK(trlseed(c, seed));
  std::vector<double> u(sat<std::size_t>(4 * k));
  clab_unif(seed, 4 * k, u.data());
  std::vector<std::vector<int>> p;
  for (int j = 0; j < 4; ++j) p.push_back(trlorder(u.data() + j * k, k));
  int q = 1;
  while (gr && k % (2 * q) == 0) q *= 2;
  const int o = k / q;
  std::vector<int> l1(sat<std::size_t>(k * k)), l2(sat<std::size_t>(k * k));
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < k; ++i) {
      const int i1 = i / o, i2 = i % o, j1 = j / o, j2 = j % o;
      l1[sat<std::size_t>(j * k + i)] = (i1 ^ j1) * o + (i2 + j2) % o;
      l2[sat<std::size_t>(j * k + i)] = (trlgf2(i1, q) ^ j1) * o + (2 * i2 + j2) % o;
    }
  }
  std::vector<std::string> sq(sat<std::size_t>(k * k)), gk(gr ? sq.size() : 0);
  std::vector<double> rw, cl;
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < k; ++i) {
      const std::size_t at = sat<std::size_t>(j * k + i);
      const std::size_t cell = sat<std::size_t>((p[1][sat<std::size_t>(j)] - 1) * k + p[0][sat<std::size_t>(i)] - 1);
      sq[at] = std::string(1, static_cast<char>('A' + p[2][sat<std::size_t>(l1[cell])] - 1));
      if (gr) gk[at] = std::string(1, static_cast<char>('a' + p[3][sat<std::size_t>(l2[cell])] - 1));
      rw.push_back(i + 1);
      cl.push_back(j + 1);
    }
  }
  Frame d;
  d.num("row", rw);
  d.num("col", cl);
  d.str("trt", sq);
  if (gr) d.str("greek", gk);
  out = vobj();
  put(out, "sq", trlsmat(sq, k));
  put(out, "gk", gr ? trlsmat(gk, k) : Val());
  put(out, "design", d.o);
  put(out, "seed", vnum(seed));
  return true;
}

// fct2k()

inline std::string trlwd(int m) {
  std::string s;
  for (int j = 0; j < 15; ++j) {
    if (m & (1 << j)) s += static_cast<char>('A' + j);
  }
  return s;
}

// .trlword(): one generator for the added factor lhs.
inline bool trlword(Ctx& c, std::string s, char lhs, int kb, int& w, double& sg, std::string& txt) {
  s.erase(std::remove(s.begin(), s.end(), ' '), s.end());
  const std::size_t eq = s.find('=');
  if (eq != std::string::npos) {
    const std::string l = s.substr(0, eq), r = s.substr(eq + 1);
    // strsplit() drops a last empty piece and splits at every "="
    if (r.empty() || r.find('=') != std::string::npos || l != std::string(1, lhs)) {
      return ckstop(c, "the word of `gen` for factor %c must read \"%c = ...\"", lhs, lhs);
    }
    s = r;
  }
  sg = !s.empty() && s[0] == '-' ? -1 : 1;
  if (!s.empty() && (s[0] == '-' || s[0] == '+')) s.erase(0, 1);
  w = 0;
  bool ok = !s.empty();
  for (char ch : s) {
    const int j = ch - 'A';
    if (j < 0 || j >= kb || (w & (1 << j)))
      ok = false;
    else
      w |= 1 << j;
  }
  if (!ok) {
    std::string al;
    for (int j = 0; j < kb; ++j) al += static_cast<char>('A' + j);
    return ckstop(c, "the word of `gen` for factor %c must hold distinct letters of %s", lhs, al.c_str());
  }
  txt = std::string(1, lhs) + " = " + (sg < 0 ? "-" : "") + trlwd(w);
  return true;
}

inline double trlmed(std::vector<double> a) {
  std::sort(a.begin(), a.end());
  const std::size_t m = a.size();
  return m % 2 ? a[m / 2] : (a[m / 2 - 1] + a[m / 2]) / 2;
}

bool fct2k(Ctx& c, Val& out) {
  Nv kv;
  CK(cknum(c, c["k"], "k", kv, true, 2, 15, false, true));
  const int k = sat<int>(kv[0]);
  std::vector<std::string> gs;
  if (c.has("gen")) {
    const Val& g = c["gen"];
    std::vector<Val> tmp;
    bool ok = true;
    for (const Val& e : trlarr(g, tmp)) {
      if (e.t != Val::STR)
        ok = false;
      else
        gs.push_back(e.s);
    }
    if (!ok || gs.empty() || sat<int>(gs.size()) > k - 2) {
      return ckstop(c, "`gen` must hold one word per added factor, from 1 to k - 2 of them");
    }
  }
  const int p = sat<int>(gs.size()), kb = k - p, nr = 1 << kb;
  std::vector<int> gm(sat<std::size_t>(p));
  std::vector<double> gsg(sat<std::size_t>(p));
  std::vector<std::string> gt(sat<std::size_t>(p));
  for (int i = 0; i < p; ++i) {
    int w = 0;
    CK(trlword(c, gs[sat<std::size_t>(i)], static_cast<char>('A' + kb + i), kb, w, gsg[sat<std::size_t>(i)],
               gt[sat<std::size_t>(i)]));
    gm[sat<std::size_t>(i)] = w | (1 << (kb + i));
  }
  // the runs
  auto col = [&](int w, int r) {
    double x = 1;
    for (int j = 0; j < kb; ++j) {
      if (w & (1 << j)) x = x * ((r & (1 << j)) ? 1.0 : -1.0);
    }
    return x;
  };
  Frame d;
  for (int j = 0; j < k; ++j) {
    std::vector<double> v(sat<std::size_t>(nr));
    for (int r = 0; r < nr; ++r) {
      v[sat<std::size_t>(r)] =
          j < kb ? col(1 << j, r)
                 : gsg[sat<std::size_t>(j - kb)] * col(gm[sat<std::size_t>(j - kb)] & ((1 << kb) - 1), r);
    }
    d.num(std::string(1, static_cast<char>('A' + j)).c_str(), v);
  }
  // the defining relation
  std::vector<int> dm;
  std::vector<double> ds;
  std::vector<std::string> dt;
  for (int u = 1; u < (1 << p); ++u) {
    int m = 0;
    double s = 1;
    for (int i = 0; i < p; ++i) {
      if (u & (1 << i)) {
        m ^= gm[sat<std::size_t>(i)];
        s *= gsg[sat<std::size_t>(i)];
      }
    }
    dm.push_back(m);
    ds.push_back(s);
    dt.push_back((s < 0 ? "-" : "") + trlwd(m));
  }
  std::string defrel;
  double res = NA;
  if (p > 0) {
    defrel = "I =";
    for (const std::string& x : dt) defrel += (defrel.size() > 3 ? " = " : " ") + x;
    int mn = 99;
    for (int m : dm) {
      int b = 0;
      for (int j = 0; j < 15; ++j) b += (m >> j) & 1;
      mn = std::min(mn, b);
    }
    res = mn;
  }
  std::vector<std::string> ef, al;
  for (int e = 1; e < nr; ++e) {
    ef.push_back(trlwd(e));
    std::string a;
    for (std::size_t q = 0; q < dm.size(); ++q)
      a += (q ? " = " : "") + std::string(ds[q] < 0 ? "-" : "") + trlwd(e ^ dm[q]);
    al.push_back(a);
  }
  Frame af;
  af.str("effect", ef);
  af.str("alias", al);
  out = vobj();
  put(out, "design", d.o);
  put(out, "gen", vstrs(gt));
  put(out, "defrel", vstr(defrel));
  put(out, "res", vnum(res));
  put(out, "alias", af.o);
  if (!c.has("y")) return true;
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n = yv.n();
  if (n % sat<std::size_t>(nr) != 0) {
    return ckstop(c, "`y` must hold one response per run (%d), or one per run of each replicate", nr);
  }
  double level = 0;
  CK(trlopen(c, "level", 0.95, level));
  const double dn = static_cast<double>(n);
  // .trlwht(): the run totals, then the fast Walsh-Hadamard transform
  const std::size_t nrs = sat<std::size_t>(nr), nrep = n / nrs;
  std::vector<double> s(nrs), t(nrep);
  for (std::size_t r = 0; r < nrs; ++r) {
    for (std::size_t j = 0; j < nrep; ++j) t[j] = yv.v[j * nrs + r];
    s[r] = trlsum(t);
  }
  for (std::size_t h = 1; h < nrs; h = 2 * h) {
    for (std::size_t i = 0; i < nrs; ++i) {
      if (i & h) continue;
      const double a = s[i];
      s[i] = a + s[i + h];
      s[i + h] = a - s[i + h];
    }
  }
  std::vector<double> est(nrs - 1);
  for (std::size_t e = 1; e < nrs; ++e) {
    std::size_t b = 0;
    for (std::size_t x = e; x; x >>= 1) b += x & 1;
    est[e - 1] = 2 * (b % 2 ? -1.0 : 1.0) * s[e] / dn;
  }
  const std::size_t m = est.size();
  std::vector<double> se(m), tv(m), pv(m, NA);
  double df = 0, me = 0, sme = NA;
  const char* meth = "lenth";
  if (n > sat<std::size_t>(nr)) {
    meth = "replicates";
    const double r = dn / nr;
    std::vector<double> mu(sat<std::size_t>(nr)), dv(n);
    for (int j = 0; j < nr; ++j) {
      std::vector<double> g;
      for (std::size_t i = sat<std::size_t>(j); i < n; i += sat<std::size_t>(nr)) g.push_back(yv.v[i]);
      mu[sat<std::size_t>(j)] = trlsum(g) / r;
    }
    for (std::size_t i = 0; i < n; ++i) {
      const double x = yv.v[i] - mu[i % sat<std::size_t>(nr)];
      dv[i] = x * x;
    }
    df = dn - nr;
    const double sev = 2 * std::sqrt(trlsum(dv) / df) / std::sqrt(dn);
    for (std::size_t j = 0; j < m; ++j) {
      se[j] = sev;
      pv[j] = 2 * clab_pt(-std::fabs(est[j] / sev), df, 1);
    }
    me = clab_qt(1 - (1 - level) / 2, df, 1) * sev;
  } else {
    std::vector<double> a(m), b;
    for (std::size_t j = 0; j < m; ++j) a[j] = std::fabs(est[j]);
    const double s0 = 1.5 * trlmed(a);
    for (double x : a) {
      if (x < 2.5 * s0) b.push_back(x);
    }
    const double pse = b.empty() ? NA : 1.5 * trlmed(b);
    df = static_cast<double>(m) / 3;
    std::fill(se.begin(), se.end(), pse);
    me = clab_qt(1 - (1 - level) / 2, df, 1) * pse;
    sme = clab_qt((1 + std::pow(level, 1 / static_cast<double>(m))) / 2, df, 1) * pse;
  }
  for (std::size_t j = 0; j < m; ++j) tv[j] = est[j] / se[j];
  Frame f;
  f.str("effect", ef);
  f.num("est", est);
  f.num("se", se);
  f.num("t", tv);
  f.num("p", pv);
  put(out, "eff", f.o);
  put(out, "mean", vnum(trlsum(yv.v) / dn));
  put(out, "df", vnum(df));
  put(out, "method", vstr(meth));
  put(out, "me", vnum(me));
  put(out, "sme", vnum(sme));
  return true;
}

// blndix()

bool blndix(Ctx& c, Val& out) {
  const Val& o = c["x"];
  int dim[2] = {-1, -1};
  std::vector<double> x;
  bool ok = o.t == Val::ARR && shape(o, 2, dim, 0) && dim[0] == 2 && dim[1] == 3;
  if (ok) {
    x.assign(6, 0.0);
    bool bad = false;
    fill(o, 2, dim, 0, 0, 1, x, bad, false);
    double tot = 0;
    for (double v : x) {
      ok = ok && std::isfinite(v) && v >= 0 && v == std::round(v);
      tot += v;
    }
    ok = ok && !bad && tot > 0;
  }
  if (!ok) {
    return ckstop(c,
                  "`x` must be a 2 x 3 table of counts: arms (treatment, control) by guesses (treatment, control, "
                  "don't know)");
  }
  double level = 0;
  CK(trlopen(c, "level", 0.95, level));
  // x column-major: x[a + 2 g], arm a, guess g
  auto X = [&](int a, int g) { return x[sat<std::size_t>(a + 2 * g)]; };
  const double n = trlsum(x), z = clab_qnorm(1 - (1 - level) / 2);
  double je = 1, js = 0;
  if (!(X(0, 0) == 0 && X(1, 0) == 0 && X(0, 1) == 0 && X(1, 1) == 0)) {
    // p[g][j]: guess g, arm j
    double p[2][2], pg[2], q[2], w[2][2] = {{0, 0.5}, {0.5, 0}};
    for (int g = 0; g < 2; ++g) {
      for (int j = 0; j < 2; ++j) p[g][j] = X(j, g) / n;
    }
    const double pdk = trlsum({X(0, 2), X(1, 2)}) / n;
    for (int g = 0; g < 2; ++g) pg[g] = trlsum({p[g][0], p[g][1]});
    for (int j = 0; j < 2; ++j) q[j] = trlsum({p[0][j], p[1][j]});
    std::vector<double> te, to, tv;
    for (int j = 0; j < 2; ++j) {
      for (int g = 0; g < 2; ++g) {
        te.push_back(w[g][j] * (pg[g] * q[j]));
        to.push_back(w[g][j] * p[g][j]);
      }
    }
    const double e = trlsum(te), po = trlsum(to) / (1 - pdk), pe = e / ((1 - pdk) * (1 - pdk));
    const double kd = (po - pe) / pe;
    double A[2], B[2];
    for (int j = 0; j < 2; ++j) A[j] = trlsum({w[0][j] * pg[0], w[1][j] * pg[1]});
    for (int g = 0; g < 2; ++g) B[g] = trlsum({w[g][0] * q[0], w[g][1] * q[1]});
    for (int j = 0; j < 2; ++j) {
      for (int g = 0; g < 2; ++g) {
        const double u = (1 - pdk) * w[g][j] - (1 + kd) * (A[j] + B[g]);
        tv.push_back(p[g][j] * ((1 - pdk) * (1 - pdk)) * (u * u));
      }
    }
    const double v1 = trlsum(tv) / (4 * (e * e));
    const double v2 = pdk * (1 - pdk) - (1 - pdk) * (1 + kd) * (pdk + (1 - pdk) * (1 + kd) / 4);
    je = (1 + pdk + (1 - pdk) * kd) / 2;
    js = std::sqrt((v1 + v2) / n);
  }
  std::vector<double> est = {je}, se = {js}, lo, hi, nn = {n};
  for (int a = 0; a < 2; ++a) {
    const double m = trlsum({X(a, 0), X(a, 1), X(a, 2)});
    const double pc = X(a, a) / m, pw = X(a, 1 - a) / m;
    est.push_back(pc - pw);
    se.push_back(std::sqrt((pc * (1 - pc) + pw * (1 - pw) + 2 * pc * pw) / m));
    nn.push_back(m);
  }
  for (std::size_t i = 0; i < 3; ++i) {
    if (std::isnan(est[i])) est[i] = NA;
    if (std::isnan(se[i])) se[i] = NA;
    lo.push_back(std::isnan(est[i]) || std::isnan(se[i]) ? NA : est[i] - z * se[i]);
    hi.push_back(std::isnan(est[i]) || std::isnan(se[i]) ? NA : est[i] + z * se[i]);
  }
  Frame f;
  f.str("index", {"james", "bang", "bang"});
  f.str("arm", {"all", "treatment", "control"});
  f.num("est", est);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  f.num("n", nn);
  out = f.o;
  return true;
}

// rctanc()

// .trlx(): covariates as an n x p column-major matrix: null (none), an
// array of numbers (one column), an array of rows, or an object of
// columns.
inline bool trlx(Ctx& c, std::size_t n, std::vector<double>& x, std::size_t& p) {
  x.clear();
  p = 0;
  const Val& o = c["x"];
  if (o.t == Val::NUL) return true;
  bool ok = true;
  auto numv = [&](const Val& e, std::vector<double>& v) {
    std::vector<Val> tmp;
    for (const Val& u : trlarr(e, tmp)) {
      if (u.t == Val::NUM)
        v.push_back(u.n);
      else
        ok = false;
    }
  };
  if (o.t == Val::OBJ) {
    for (const Val& cl : o.a) {
      std::vector<double> v;
      numv(cl, v);
      ok = ok && v.size() == n;
      x.insert(x.end(), v.begin(), v.end());
      ++p;
    }
  } else if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    int dim[2] = {-1, -1};
    ok = shape(o, 2, dim, 0) && sat<std::size_t>(dim[0]) == n && dim[1] > 0;
    if (ok) {
      x.assign(n * sat<std::size_t>(dim[1]), 0.0);
      bool bad = false;
      fill(o, 2, dim, 0, 0, 1, x, bad, false);
      ok = !bad;
      p = sat<std::size_t>(dim[1]);
    }
  } else {
    numv(o, x);
    ok = ok && x.size() == n;
    p = 1;
  }
  for (double v : x) ok = ok && std::isfinite(v);
  if (!ok || p == 0) {
    return ckstop(c,
                  "`x` must be NULL or finite numeric covariates (a vector, matrix or data frame), one row per "
                  "value of `y`");
  }
  return true;
}

// .trlchi(): the inverse of the symmetric q x q matrix a by Cholesky's
// factor.
inline bool trlchi(Ctx& c, const std::vector<double>& a, std::size_t q, std::vector<double>& g) {
  std::vector<double> l(q * q, 0.0), li(q * q, 0.0);
  for (std::size_t j = 0; j < q; ++j) {
    double s = 0;
    for (std::size_t h = 0; h < j; ++h) s += l[j + q * h] * l[j + q * h];
    s = a[j + q * j] - s;
    if (!(s > 1e-10 * a[j + q * j])) return ckstop(c, "the covariates are collinear, over both arms or within one");
    l[j + q * j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = 0;
      for (std::size_t h = 0; h < j; ++h) t += l[i + q * h] * l[j + q * h];
      l[i + q * j] = (a[i + q * j] - t) / l[j + q * j];
    }
  }
  // li = l^-1 (lower), g = li' li
  for (std::size_t j = 0; j < q; ++j) {
    li[j + q * j] = 1 / l[j + q * j];
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = 0;
      for (std::size_t h = j; h < i; ++h) t += l[i + q * h] * li[h + q * j];
      li[i + q * j] = -t / l[i + q * i];
    }
  }
  g.assign(q * q, 0.0);
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j < q; ++j) {
      double t = 0;
      for (std::size_t h = std::max(i, j); h < q; ++h) t += li[h + q * i] * li[h + q * j];
      g[i + q * j] = t;
    }
  }
  return true;
}

bool rctanc(Ctx& c, Val& out) {
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n = yv.n();
  std::vector<double> tr, x;
  CK(trl01(c, n, tr));
  std::size_t p = 0;
  CK(trlx(c, n, x, p));
  int fam = 0;
  CK(ckarg(c, "fam", {"gaussian", "binomial"}, fam));
  double level = 0;
  CK(trlopen(c, "level", 0.95, level));
  const double n1 = trlsum(tr), dn = static_cast<double>(n);
  if (std::min(n1, dn - n1) < static_cast<double>(p) + 2) {
    return ckstop(c, "each arm needs at least %d participants (the covariates plus two)", sat<int>(p) + 2);
  }
  if (fam == 1) {
    bool b = true, h0 = false, h1 = false;
    for (double v : yv.v) {
      b = b && (v == 0 || v == 1);
      h0 = h0 || v == 0;
      h1 = h1 || v == 1;
    }
    if (!(b && h0 && h1)) return ckstop(c, "with `fam = \"binomial\"`, `y` must be 0 or 1, both present");
  }
  // Lin
  const std::size_t q = 2 + 2 * p;
  std::vector<double> z(n * q);
  for (std::size_t i = 0; i < n; ++i) {
    z[i] = 1;
    z[i + n] = tr[i];
  }
  for (std::size_t j = 0; j < p; ++j) {
    const double mj = nsum(x.data() + j * n, n) / dn;
    for (std::size_t i = 0; i < n; ++i) {
      const double xc = x[i + n * j] - mj;
      z[i + n * (2 + j)] = xc;
      z[i + n * (2 + p + j)] = tr[i] * xc;
    }
  }
  std::vector<double> zz(q * q), zy(q, 0.0), g, b(q, 0.0);
  for (std::size_t a = 0; a < q; ++a) {
    for (std::size_t d = 0; d < q; ++d) {
      double t = 0;
      for (std::size_t i = 0; i < n; ++i) t += z[i + n * a] * z[i + n * d];
      zz[a + q * d] = t;
    }
    for (std::size_t i = 0; i < n; ++i) zy[a] += z[i + n * a] * yv.v[i];
  }
  CK(trlchi(c, zz, q, g));
  for (std::size_t a = 0; a < q; ++a) {
    for (std::size_t d = 0; d < q; ++d) b[a] += g[a + q * d] * zy[d];
  }
  std::vector<double> terms(n);
  bool lev1 = false;
  for (std::size_t i = 0; i < n; ++i) {
    double f = 0, h = 0, a2 = 0;
    for (std::size_t d = 0; d < q; ++d) f += z[i + n * d] * b[d];
    for (std::size_t a = 0; a < q; ++a) {
      double t = 0;
      for (std::size_t d = 0; d < q; ++d) t += z[i + n * d] * g[d + q * a];
      h += t * z[i + n * a];
      if (a == 1) a2 = t;
    }
    const double e = yv.v[i] - f;
    lev1 = lev1 || h > 1 - 1e-10;
    terms[i] = a2 * a2 * (e * e) / (1 - h);
  }
  std::vector<double> est = {b[1]}, se = {lev1 ? NA : std::sqrt(trlsum(terms))};
  // Neyman
  std::vector<double> ya, yb;
  for (std::size_t i = 0; i < n; ++i) (tr[i] == 1 ? ya : yb).push_back(yv.v[i]);
  auto var = [](const std::vector<double>& v) {
    const double m = nmean(v.data(), v.size());
    std::vector<double> d(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) d[i] = (v[i] - m) * (v[i] - m);
    return trlsum(d) / (static_cast<double>(v.size()) - 1);
  };
  const double na = static_cast<double>(ya.size()), nb = static_cast<double>(yb.size());
  est.push_back(trlsum(ya) / na - trlsum(yb) / nb);
  se.push_back(std::sqrt(var(ya) / na + var(yb) / nb));
  std::vector<std::string> meth = {"lin", "unadj"};
  if (fam == 1) {
    const int pp = sat<int>(p) + 1;
    std::vector<double> xx(n * (p + 1));
    std::copy(tr.begin(), tr.end(), xx.begin());
    std::copy(x.begin(), x.end(), xx.begin() + sat<std::ptrdiff_t>(n));
    const std::size_t qq = p + 2;
    std::vector<double> cf(qq), sv(qq), wk(2 * qq * qq + 4 * qq);
    std::vector<int> iw(n);
    double dev = 0;
    if (clab_lgtreg(xx.data(), sat<int>(n), pp, yv.p(), 1e-10, 50, cf.data(), sv.data(), &dev, wk.data(), iw.data()) !=
        CLAB_OK) {
      return ckstop(c, "the logistic model cannot be fitted: collinear covariates, or outcomes they separate");
    }
    std::vector<double> m0(n), m1(n), phi(n);
    for (std::size_t i = 0; i < n; ++i) {
      double s = 0;
      for (std::size_t j = 0; j < p; ++j) s += x[i + n * j] * cf[j + 2];
      const double e0 = cf[0] + s;
      m0[i] = 1 / (1 + std::exp(-e0));
      m1[i] = 1 / (1 + std::exp(-(e0 + cf[1])));
    }
    const double d = trlsum(m1) / dn - trlsum(m0) / dn, p1 = n1 / dn;
    for (std::size_t i = 0; i < n; ++i) {
      const double f = tr[i] / p1 * (yv.v[i] - m1[i]) + m1[i] - (1 - tr[i]) / (1 - p1) * (yv.v[i] - m0[i]) - m0[i] - d;
      phi[i] = f * f;
    }
    est.push_back(d);
    se.push_back(std::sqrt(trlsum(phi)) / dn);
    meth.push_back("gcomp");
  }
  const double zq = clab_qnorm(1 - (1 - level) / 2);
  std::vector<double> lo, hi, pv;
  for (std::size_t r = 0; r < est.size(); ++r) {
    lo.push_back(est[r] - zq * se[r]);
    hi.push_back(est[r] + zq * se[r]);
    pv.push_back(2 * clab_pnorm(-std::fabs(est[r] / se[r])));
  }
  Frame f;
  f.str("method", meth);
  f.num("est", est);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  f.num("p", pv);
  static const char* const fm[] = {"gaussian", "binomial"};
  out = vobj();
  put(out, "tab", f.o);
  put(out, "n1", vnum(n1));
  put(out, "n0", vnum(dn - n1));
  put(out, "fam", vstr(fm[fam]));
  put(out, "level", vnum(level));
  return true;
}

// pkconc() and psydose()

// The published parameters (NaN: not given): f, vd (L/kg), vtot (L),
// tabs and thalf (h), as .pktab() in R/pkc.R.
struct Pkrow {
  const char* sub;
  double f, vd, vtot, tabs, thalf;
};
inline const Pkrow* pktab() {
  static const Pkrow t[4] = {{"psilocin", NaN, NaN, NaN, NaN, 1.8},
                             {"lsd", 1, NaN, 46, std::log(2.0) / 1.4, 2.6},
                             {"mdma", 1, 5.5, NaN, NaN, 6.9},
                             {"ketamine", 0.17, NaN, NaN, NaN, 186.0 / 60}};
  return t;
}

struct Pkp {
  bool iv = false;
  double f = 1, vol = 0, tabs = NaN, thalf = 0, ka = NaN, ke = 0;
  std::vector<double> td, amt;
};

inline bool pkwt(Ctx& c, int unit, double& w) {
  Nv d;
  CK(cknum(c, c["weight"], "weight", d, true, -HUGE_VAL, HUGE_VAL, true));
  w = unit == 1 ? d[0] * 0.45359237 : d[0];
  return true;
}

inline double pkc1(double t, const Pkp& p, bool der) {
  double out = 0;
  for (std::size_t j = 0; j < p.td.size(); ++j) {
    const double s = t - p.td[j];
    if (!(s >= 0)) continue;
    const double c0 = p.f * p.amt[j] / p.vol;
    double v = 0;
    if (p.iv)
      v = c0 * std::exp(-p.ke * s) * (der ? -p.ke : 1);
    else {
      // -exp(-ke s) h, h = expm1(-(ka - ke) s) / (ka - ke), as in R
      const double dk = p.ka - p.ke, h = dk == 0 ? -s : std::expm1(-dk * s) / dk;
      v = c0 * p.ka * std::exp(-p.ke * s) * (der ? p.ka * h + 1 : -h);
    }
    out += v;
  }
  return out;
}
inline double pktm1(const Pkp& p) {
  if (p.iv) return 0;
  if (p.ka == p.ke) return 1 / p.ke;
  return std::log1p((p.ka - p.ke) / p.ke) / (p.ka - p.ke);
}

bool pkconc(Ctx& c, Val& out) {
  Nv t, dose, td;
  CK(cknum(c, c["t"], "t", t, false, 0));
  CK(cknum(c, c["dose"], "dose", dose, false, -HUGE_VAL, HUGE_VAL, true));
  if (c.has("tdose"))
    CK(cknum(c, c["tdose"], "tdose", td, false, 0));
  else
    td.v.assign(1, 0.0);
  if (dose.n() != 1 && dose.n() != td.n()) return ckstop(c, "`dose` must hold one value, or one per time of `tdose`");
  int route = 0, unit = 0;
  CK(ckarg(c, "route", {"oral", "iv"}, route));
  CK(ckarg(c, "unit", {"kg", "lb"}, unit));
  const Pkrow* r = nullptr;
  if (c.has("sub")) {
    int s = 0;
    CK(ckarg(c, "sub", {"psilocin", "lsd", "mdma", "ketamine"}, s));
    r = pktab() + s;
  }
  Pkp p;
  p.iv = route == 1;
  auto miss = [&](const char* nm) {
    if (r == nullptr) return ckstop(c, "`%s` is needed", nm);
    return ckstop(c, "`%s` is not in the table for \"%s\": give it", nm, r->sub);
  };
  auto get = [&](const char* nm, double tv, double& v) {
    if (c.has(nm)) {
      Nv d;
      CK(cknum(c, c[nm], nm, d, true, 0, std::strcmp(nm, "f") == 0 ? 1 : HUGE_VAL, true));
      v = d[0];
      return true;
    }
    v = r == nullptr ? NaN : tv;
    if (std::isnan(v) && std::strcmp(nm, "vd") != 0) return miss(nm);
    return true;
  };
  if (!p.iv) CK(get("f", r ? r->f : NaN, p.f));
  if (!p.iv) CK(get("tabs", r ? r->tabs : NaN, p.tabs));
  CK(get("thalf", r ? r->thalf : NaN, p.thalf));
  double vd = NaN;
  CK(get("vd", r ? r->vd : NaN, vd));
  if (std::isnan(vd) && r != nullptr && !std::isnan(r->vtot)) {
    p.vol = r->vtot;
  } else {
    if (std::isnan(vd)) return miss("vd");
    if (!c.has("weight")) return ckstop(c, "`weight` is needed with `vd`");
    double w = 0;
    CK(pkwt(c, unit, w));
    p.vol = vd * w;
  }
  p.ka = std::log(2.0) / p.tabs;
  p.ke = std::log(2.0) / p.thalf;
  double thr = NA;
  const bool hthr = c.has("thr");
  if (hthr) {
    Nv d;
    CK(cknum(c, c["thr"], "thr", d, true, -HUGE_VAL, HUGE_VAL, true));
    thr = d[0];
  }
  std::vector<std::size_t> o(td.n());
  for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return td[a] < td[b]; });
  for (std::size_t i : o) {
    p.td.push_back(td[i]);
    p.amt.push_back(dose.n() == 1 ? dose[0] : dose[i]);
  }
  // the peak
  const double m1 = pktm1(p);
  const std::size_t nd = p.td.size();
  double tmax = NaN, cmax = -HUGE_VAL;
  for (std::size_t j = 0; j < nd; ++j) {
    double a = p.td[j], b = j + 1 < nd ? std::min(a + m1, p.td[j + 1]) : a + m1;
    std::vector<double> cand;
    if (!(b > a && pkc1(a, p, true) > 0 && pkc1(b, p, true) < 0)) {
      cand = {a, b};
    } else {
      for (int i = 0; i < 100; ++i) {
        const double m = (a + b) / 2;
        if (pkc1(m, p, true) > 0)
          a = m;
        else
          b = m;
      }
      cand = {(a + b) / 2};
    }
    for (double x : cand) {
      const double v = pkc1(x, p, false);
      if (v > cmax) {
        cmax = v;
        tmax = x;
      }
    }
  }
  double below = NA;
  if (hthr) {
    double a = p.td[nd - 1] + m1;
    if (pkc1(a, p, false) >= thr) {
      double h = p.thalf;
      while (pkc1(a + h, p, false) >= thr) h = 2 * h;
      double b = a + h;
      for (int i = 0; i < 100; ++i) {
        const double m = (a + b) / 2;
        if (pkc1(m, p, false) >= thr)
          a = m;
        else
          b = m;
      }
      below = (a + b) / 2;
    }
  }
  std::vector<double> cv(t.n()), fa(nd);
  for (std::size_t i = 0; i < t.n(); ++i) cv[i] = pkc1(t[i], p, false);
  for (std::size_t j = 0; j < nd; ++j) fa[j] = p.f * p.amt[j];
  Frame cf;
  cf.num("t", t.v);
  cf.num("conc", cv);
  static const char* const rn[] = {"oral", "iv"};
  Val par = vobj();
  put(par, "sub", r ? vstrs({r->sub}) : vnums({NA}));
  put(par, "route", vstrs({rn[route]}));
  put(par, "f", vnums({p.f}));
  put(par, "vol", vnums({p.vol}));
  put(par, "tabs", vnums({p.iv ? NA : p.tabs}));
  put(par, "thalf", vnums({p.thalf}));
  out = vobj();
  put(out, "conc", cf.o);
  put(out, "tmax", vnum(tmax));
  put(out, "cmax", vnum(cmax));
  put(out, "auc", vnum(trlsum(fa) / (p.vol * p.ke)));
  put(out, "tbelow", vnum(below));
  put(out, "par", par);
  return true;
}

bool psydose(Ctx& c, Val& out) {
  int unit = 0;
  CK(ckarg(c, "unit", {"kg", "lb"}, unit));
  // the studies' doses, as .pkdose() in R/pkc.R
  static const char *const bb = "Brown et al. 2017", *const gg = "Garcia-Romeu et al. 2021",
                           *const hh = "Holze et al. 2023";
  static const struct {
    const char* sub;
    double dose;
    const char *unit, *basis, *src;
  } t[16] = {{"psilocybin", 0.3, "mg", "per kg", bb},
             {"psilocybin", 0.45, "mg", "per kg", bb},
             {"psilocybin", 0.6, "mg", "per kg", bb},
             {"psilocybin", 25, "mg", "fixed", bb},
             {"psilocybin", 20, "mg", "per 70 kg", gg},
             {"psilocybin", 30, "mg", "per 70 kg", gg},
             {"psilocybin", 25, "mg", "fixed", gg},
             {"psilocybin", 15, "mg", "fixed", hh},
             {"psilocybin", 25, "mg", "fixed", hh},
             {"psilocybin", 30, "mg", "fixed", hh},
             {"lsd", 25, "ug", "fixed", "Holze et al. 2021"},
             {"lsd", 50, "ug", "fixed", "Holze et al. 2021"},
             {"lsd", 100, "ug", "fixed", "Holze et al. 2021"},
             {"lsd", 200, "ug", "fixed", "Holze et al. 2021"},
             {"lsd", 100, "ug", "fixed", "Dolder et al. 2017"},
             {"lsd", 200, "ug", "fixed", "Dolder et al. 2017"}};
  std::vector<std::string> sb, un, bs, sr;
  std::vector<double> ds, at, pk;
  const bool hw = c.has("weight");
  double w = 0;
  if (hw) CK(pkwt(c, unit, w));
  for (const auto& e : t) {
    sb.push_back(e.sub);
    ds.push_back(e.dose);
    un.push_back(e.unit);
    bs.push_back(e.basis);
    sr.push_back(e.src);
    if (hw) {
      const double m = std::strcmp(e.basis, "fixed") == 0 ? 1 : (std::strcmp(e.basis, "per kg") == 0 ? w : w / 70);
      at.push_back(e.dose * m);
      pk.push_back(at.back() / w);
    }
  }
  Frame f;
  f.str("sub", sb);
  f.num("dose", ds);
  f.str("unit", un);
  f.str("basis", bs);
  f.str("source", sr);
  if (hw) {
    f.num("atwt", at);
    f.num("perkg", pk);
  }
  out = vobj();
  put(out, "tab", f.o);
  Val conv, ms;
  if (c.has("dose")) {
    Nv d;
    CK(cknum(c, c["dose"], "dose", d, false, -HUGE_VAL, HUGE_VAL, true));
    if (!hw) return ckstop(c, "`weight` is needed to convert `dose`");
    std::vector<double> q(d.n());
    for (std::size_t i = 0; i < d.n(); ++i) q[i] = d[i] / w;
    Frame g;
    g.num("dose", d.v);
    g.num("perkg", q);
    conv = g.o;
  }
  if (c.has("mush")) {
    Nv d;
    CK(cknum(c, c["mush"], "mush", d, false, -HUGE_VAL, HUGE_VAL, true));
    std::vector<double> lo(d.n()), hi(d.n());
    for (std::size_t i = 0; i < d.n(); ++i) {
      lo[i] = d[i] * 1000 * 0.001;
      hi[i] = d[i] * 1000 * 0.02;
    }
    Frame g;
    g.num("g", d.v);
    g.num("lo", lo);
    g.num("hi", hi);
    ms = g.o;
  }
  put(out, "conv", conv);
  put(out, "mush", ms);
  return true;
}

}  // namespace vr
