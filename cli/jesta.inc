// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// smlci(), mnarsn(), hjkipw(), aipwx(), psmtch() and nbreg() (R/esta.R)
// for clab_jrun(): the same numbers in the same order of operations. The Wilson and Clopper-Pearson limits
// are those of svypci() (jval.inc) at the sample size; the worst-case
// bounds of mnarsn() come from clab_mtrbnd, the kernel of mtrbnd().

namespace vr {

// A 0/1 treatment, n of them (n 0: any number from 1) (.esd()).
inline bool esd(Ctx &c, std::size_t n, std::vector<double> &d) {
  const Val &o = c["d"];
  const char *msg = "`d` must be 0 or 1 (or FALSE or TRUE), one per unit";
  d.clear();
  const std::size_t k = vlen(o);
  if (k == 0 || (n != 0 && k != n)) return ckstop(c, msg);
  for (std::size_t i = 0; i < k; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    if (e.t == Val::BOOL) d.push_back(e.b ? 1 : 0);
    else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) d.push_back(e.n);
    else return ckstop(c, msg);
  }
  return true;
}

// One end of the mid-p interval of x of n by bisection (low: the lower).
inline double esbis(double x, double n, double a, bool low) {
  if ((low && x == 0) || (!low && x == n)) return low ? 0 : 1;
  double l = 0, h = 1;
  for (int k = 0; k < 200; ++k) {
    const double m = (l + h) / 2;
    if (m <= l || m >= h) break;
    const double f = low ? 0.5 * clab_dbinom(x, n, m) + clab_pbinom(x, n, m, 0)
                         : clab_pbinom(x - 1, n, m, 1) + 0.5 * clab_dbinom(x, n, m);
    if (low == (f < a / 2)) l = m;
    else h = m;
  }
  return (l + h) / 2;
}

// The level, checked (.eslev()); false with the refusal.
inline bool eslev(Ctx &c, double &level) {
  level = c.has("level") ? adone(c["level"]) : 0.95;
  if (!(level > 0 && level < 1)) return ckstop(c, "`level` must be one number in (0, 1)");
  return true;
}

// Numbers or NA (.esnv()); null, as R's NA, is one missing number.
inline bool esnv(Ctx &c, const char *nm, std::vector<double> &v) {
  if (c[nm].t == Val::NUL) {
    v.assign(1, NA);
    return true;
  }
  if (c[nm].t == Val::ARR && c[nm].a.empty()) return ckstop(c, "`%s` must have at least one value", nm);
  CK(adnum(c, nm, v));
  for (double x : v) {
    if (std::isinf(x)) return ckstop(c, "`%s` must be finite numbers or NA", nm);
  }
  return true;
}

// The limits of x of n by method m (0 wilson, 1 cp, 2 ac, 3 jeffreys,
// 4 midp, 5 garwood, 6 byar; n unused for a count).
inline void esci(int m, double x, double n, double a, double z, double &lo, double &hi) {
  if (m == 0 || m == 1) {
    const double p = x / n, e = n, xx = p * e;
    if (m == 1) {
      lo = xx > 0 ? clab_qbeta(a / 2, xx, e - xx + 1, 1) : 0;
      hi = xx < e ? clab_qbeta(1 - a / 2, xx + 1, e - xx, 1) : 1;
      return;
    }
    const double zz = clab_qnorm(1 - a / 2);
    const double mid = p + zz * zz / (2 * e), half = zz * std::sqrt(p * (1 - p) / e + zz * zz / (4 * (e * e)));
    // the limits the formula gives at 0 and n, up to rounding
    lo = x == 0 ? 0 : (mid - half) / (1 + zz * zz / e);
    hi = x == n ? 1 : (mid + half) / (1 + zz * zz / e);
  } else if (m == 2) {
    const double nt = n + z * z, pt = (x + z * z / 2) / nt, h = z * std::sqrt(pt * (1 - pt) / nt);
    lo = std::fmax(0, pt - h);
    hi = std::fmin(1, pt + h);
  } else if (m == 3) {
    lo = x > 0 ? clab_qbeta(a / 2, x + 0.5, n - x + 0.5, 1) : 0;
    hi = x < n ? clab_qbeta(1 - a / 2, x + 0.5, n - x + 0.5, 1) : 1;
  } else if (m == 4) {
    lo = esbis(x, n, a, true);
    hi = esbis(x, n, a, false);
  } else if (m == 5) {
    lo = x > 0 ? clab_qgamma(a / 2, x, 1) : 0;
    hi = clab_qgamma(1 - a / 2, x + 1, 1);
  } else {
    const double x1 = x + 1, l = x * std::pow(1 - 1 / (9 * x) - z / (3 * std::sqrt(x)), 3);
    lo = x > 0 ? std::fmax(0, l) : 0;
    hi = x1 * std::pow(1 - 1 / (9 * x1) + z / (3 * std::sqrt(x1)), 3);
  }
}

bool smlci(Ctx &c, Val &out) {
  static const char *const ms[] = {"wilson", "cp", "ac", "jeffreys", "midp", "garwood", "byar"};
  const bool hn = c.has("n"), he = c.has("expo");
  int m = 0;
  CK(ckarg(c, "method", std::vector<std::string>(ms, ms + 7), m));
  if (!c.has("method")) m = hn ? 0 : 5;
  const bool bin = m < 5;
  if (bin && !hn) return ckstop(c, "method \"%s\" is for a proportion: give `n`", ms[m]);
  if (!bin && hn) return ckstop(c, "method \"%s\" is for a count: leave `n` out", ms[m]);
  double level = 0;
  CK(eslev(c, level));
  const double per = c.has("per") ? adone(c["per"]) : 1;
  if (!(per > 0)) return ckstop(c, "`per` must be one positive number");
  // x given as null is NA; left out, it is missing
  bool kx = false;
  for (const std::string &k : c.in->k) kx = kx || k == "x";
  if (!kx) return ckstop(c, "`x` is missing");
  std::vector<double> x, n, e;
  CK(esnv(c, "x", x));
  for (double v : x) {
    if (!std::isnan(v) && (v < 0 || v != std::floor(v))) return ckstop(c, "`x` must be whole numbers from 0");
  }
  if (hn) {
    CK(esnv(c, "n", n));
    for (double v : n) {
      if (!std::isnan(v) && (v < 1 || v != std::floor(v))) return ckstop(c, "`n` must be whole numbers from 1");
    }
  }
  if (he) {
    if (hn) return ckstop(c, "give `n` (a proportion) or `expo` (a rate), not both");
    CK(esnv(c, "expo", e));
    for (double v : e) {
      if (v <= 0) return ckstop(c, "`expo` must be positive numbers");
    }
  }
  std::size_t k = x.size();
  for (std::size_t q : {n.size(), e.size()}) k = std::max(k, q);
  for (std::size_t q : {x.size(), n.size(), e.size()}) {
    if (q != 0 && q != 1 && q != k) return ckstop(c, "the arguments must have one length, or length 1");
  }
  if (hn) {
    for (std::size_t i = 0; i < k; ++i) {
      if (adat(x, i) > adat(n, i)) return ckstop(c, "`x` must not be above `n`");
    }
  }
  const double a = 1 - level, z = clab_qnorm(1 - a / 2);
  std::vector<double> xs(k, NA), es(k, NA), lo(k, NA), hi(k, NA);
  for (std::size_t i = 0; i < k; ++i) {
    const double xi = adat(x, i), ni = hn ? adat(n, i) : 0, ei = he ? adat(e, i) : 1;
    xs[i] = std::isnan(xi) ? NA : xi;
    if (std::isnan(xi) || std::isnan(ni) || std::isnan(ei)) continue;
    double l = 0, h = 0;
    esci(m, xi, ni, a, z, l, h);
    const double sc = bin ? per : (he ? per / ei : 1);
    es[i] = (bin ? xi / ni : xi) * sc;
    lo[i] = l * sc;
    hi[i] = h * sc;
  }
  Frame f;
  f.num("x", xs);
  f.num("est", es);
  f.num("lo", lo);
  f.num("hi", hi);
  out = f.o;
  return true;
}

// The statistics of one arm of mnarsn() (.esco()): the observed mean, its
// variance s^2 / r, pi (1 - pi) / n and 1 - pi.
struct Esarm {
  double m = 0, v = 0, q = 0, cc = 0, p = 0;
};
inline Esarm esst(const std::vector<double> &y) {
  Esarm s;
  double o = 0, sm = 0;
  for (double v : y) {
    if (std::isnan(v)) continue;
    o += 1;
    sm += v;
  }
  s.m = sm / o;
  double ss = 0;
  for (double v : y) {
    if (!std::isnan(v)) ss += (v - s.m) * (v - s.m);
  }
  const double nn = static_cast<double>(y.size());
  s.p = o / nn;
  s.v = ss / (o - 1) / o;
  s.q = s.p * (1 - s.p) / nn;
  s.cc = 1 - s.p;
  return s;
}

// The worst-case bounds of one arm (.esbnd()) by clab_mtrbnd: the
// missing (0) and the observed (1) as two groups, no assumption.
inline void esbnd1(const std::vector<double> &y, double ylo, double yhi, double mean, double *b) {
  std::vector<double> yv;
  std::vector<int> zv;
  bool mis = false;
  for (double v : y) {
    mis = mis || std::isnan(v);
    yv.push_back(std::isnan(v) ? ylo : v);
    zv.push_back(std::isnan(v) ? 0 : 1);
  }
  if (!mis) {
    b[0] = b[1] = mean;
    return;
  }
  double o[12];
  clab_mtrbnd(yv.data(), zv.data(), nullptr, sat<int>(yv.size()), 2, ylo, yhi, 0, o);
  b[0] = o[5];
  b[1] = o[7];
}

bool mnarsn(Ctx &c, Val &out) {
  int arm = 0;
  CK(ckarg(c, "arm", {"treated", "control", "both"}, arm));
  std::vector<double> y;
  CK(adnum(c, "y", y));
  for (double v : y) {
    if (std::isinf(v)) return ckstop(c, "`y` must be finite where observed");
  }
  std::vector<std::vector<double>> g;
  const bool two = c.has("d");
  if (!two) {
    int o = 0;
    for (double v : y) o += !std::isnan(v);
    if (o < 2) return ckstop(c, "`y` needs two observed values at least");
    g.push_back(y);
  } else {
    std::vector<double> dv;
    CK(esd(c, y.size(), dv));
    g.assign(2, {});
    for (std::size_t i = 0; i < y.size(); ++i) g[dv[i] == 1 ? 0 : 1].push_back(y[i]);
    for (const auto &v : g) {
      int o = 0;
      for (double x : v) o += !std::isnan(x);
      if (o < 2) return ckstop(c, "each arm needs two observed values at least");
    }
  }
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  const double nul0 = c.has("null") ? adone(c["null"]) : 0;
  if (std::isnan(nul0)) return ckstop(c, "`null` must be one number");
  std::vector<double> delta;
  if (c.has("delta")) {
    const Val &dv = c["delta"];
    bool ok = dv.t == Val::NUM || (dv.t == Val::ARR && !dv.a.empty());
    for (std::size_t i = 0; ok && i < vlen(dv); ++i) {
      const Val &e = dv.t == Val::ARR ? dv.a[i] : dv;
      ok = e.t == Val::NUM && std::isfinite(e.n);
      if (ok) delta.push_back(e.n);
    }
    if (!ok) return ckstop(c, "`delta` must be finite numbers");
  } else {
    double o = 0, sm = 0, ss = 0;
    for (double v : y) {
      if (std::isnan(v)) continue;
      o += 1;
      sm += v;
    }
    const double mu = sm / o;
    for (double v : y) {
      if (!std::isnan(v)) ss += (v - mu) * (v - mu);
    }
    const double s = std::sqrt(ss / (o - 1));
    for (int k = 0; k <= 8; ++k) delta.push_back(s * (-1 + k * 0.25));
  }
  const bool hl = c.has("lim");
  double lim[2] = {0, 0};
  if (hl) {
    std::vector<double> l;
    const char *msg = "`lim` must be two numbers, the lower below the upper";
    if (!adnum(c, "lim", l)) return ckstop(c, msg);
    if (l.size() != 2 || !std::isfinite(l[0]) || !std::isfinite(l[1]) || l[0] >= l[1]) return ckstop(c, msg);
    lim[0] = l[0];
    lim[1] = l[1];
    for (double v : y) {
      if (v < lim[0] || v > lim[1]) return ckstop(c, "`y` must lie within `lim`");
    }
  }
  // the estimate e + cc delta and the variance v + q delta^2
  double e = 0, v = 0, q = 0, cc = 0;
  std::vector<Esarm> st;
  for (const auto &a : g) st.push_back(esst(a));
  if (!two) {
    e = st[0].m;
    v = st[0].v;
    q = st[0].q;
    cc = st[0].cc;
  } else {
    const double w1 = arm == 1 ? 0 : 1, w0 = arm == 0 ? 0 : 1;
    e = st[0].m - st[1].m;
    v = st[0].v + st[1].v;
    q = w1 * st[0].q + w0 * st[1].q;
    cc = w1 * st[0].cc - w0 * st[1].cc;
  }
  const std::size_t k = delta.size();
  std::vector<double> es(k), se(k), lo(k), hi(k);
  for (std::size_t i = 0; i < k; ++i) {
    se[i] = std::sqrt(v + q * (delta[i] * delta[i]));
    es[i] = e + cc * delta[i];
    lo[i] = es[i] - z * se[i];
    hi[i] = es[i] + z * se[i];
  }
  // the tipping points (.estip())
  const double u = e - nul0, qa = cc * cc - z * z * q, qb = 2 * cc * u, qc = u * u - z * z * v;
  std::vector<double> r;
  if (qa == 0) {
    if (qb != 0) r.push_back(-qc / qb);
  } else {
    const double dis = qb * qb - 4 * qa * qc;
    if (dis >= 0) {
      r.push_back((-qb - std::sqrt(dis)) / (2 * qa));
      r.push_back((-qb + std::sqrt(dis)) / (2 * qa));
    }
  }
  double tip[2] = {NA, NA};
  for (double t : r) {
    if (t < 0 && (std::isnan(tip[0]) || t > tip[0])) tip[0] = t;
    if (t > 0 && (std::isnan(tip[1]) || t < tip[1])) tip[1] = t;
  }
  double bd[2] = {NA, NA};
  if (hl) {
    double b1[2], b0[2];
    esbnd1(g[0], lim[0], lim[1], st[0].m, b1);
    if (!two) {
      bd[0] = b1[0];
      bd[1] = b1[1];
    } else {
      esbnd1(g[1], lim[0], lim[1], st[1].m, b0);
      bd[0] = b1[0] - b0[1];
      bd[1] = b1[1] - b0[0];
    }
  }
  Frame f;
  f.num("delta", delta);
  f.num("est", es);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  out = vobj();
  put(out, "tab", f.o);
  put(out, "tip", nvec({"down", "up"}, tip));
  put(out, "bounds", nvec({"lower", "upper"}, bd));
  std::vector<double> po;
  for (const Esarm &s : st) po.push_back(s.p);
  if (two) put(out, "pobs", nvec({"treated", "control"}, po.data()));
  else put(out, "pobs", nvec({"all"}, po.data()));
  return true;
}

// Finite numbers, n of them (n 0: any number from 1); prob: from 0 to 1
// (open: strictly between) (.esvec()).
inline bool esvec(Ctx &c, const char *nm, std::size_t n, std::vector<double> &v, bool prob = false,
                  bool open = false) {
  const Val &o = c[nm];
  v.clear();
  const std::size_t k = vlen(o);
  bool ok = (o.t == Val::NUM || o.t == Val::ARR) && k > 0 && (n == 0 || k == n);
  for (std::size_t i = 0; ok && i < k; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    ok = e.t == Val::NUM && std::isfinite(e.n);
    if (ok) v.push_back(e.n);
  }
  if (!ok) return ckstop(c, "`%s` must be finite numbers, one per unit", nm);
  for (double x : v) {
    if (prob && open && (x <= 0 || x >= 1)) return ckstop(c, "`%s` must be propensities strictly between 0 and 1", nm);
  }
  for (double x : v) {
    if (prob && (x < 0 || x > 1)) return ckstop(c, "`%s` must be propensities from 0 to 1", nm);
  }
  return true;
}

// The outcome and the treatment, two units in each arm at least (.esyd()).
inline bool esyd(Ctx &c, std::vector<double> &y, std::vector<double> &d) {
  CK(esvec(c, "y", 0, y));
  CK(esd(c, y.size(), d));
  double n1 = 0;
  for (double v : d) n1 += v;
  if (n1 < 2 || static_cast<double>(d.size()) - n1 < 2) return ckstop(c, "each arm needs two units at least");
  return true;
}

// One trim in (0, 0.5) (.estrim()).
inline bool estrim(Ctx &c, double def, double &t) {
  t = c.has("trim") ? adone(c["trim"]) : def;
  if (!(t > 0 && t < 0.5)) return ckstop(c, "`trim` must be one number in (0, 0.5)");
  return true;
}

// The covariates (.esxm()): n rows, column-major into x, p columns, the
// names of a data frame's columns into nm (empty otherwise).
inline bool esxm(Ctx &c, const char *what, std::size_t n, std::vector<double> &x, int &p,
                 std::vector<std::string> &nm) {
  const Val &o = c["x"];
  if (o.t == Val::NUL) return ckstop(c, "`x` is needed to fit `%s`", what);
  const char *msg = "`x` must be numeric columns of finite values, one row per unit";
  x.clear();
  nm.clear();
  auto num1 = [&x](const Val &e) {
    if (e.t != Val::NUM || !std::isfinite(e.n)) return false;
    x.push_back(e.n);
    return true;
  };
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      const Val &col = o.a[j];
      if (vlen(col) != n) return ckstop(c, msg);
      for (std::size_t i = 0; i < n; ++i) {
        if (!num1(col.t == Val::ARR ? col.a[i] : col)) return ckstop(c, msg);
      }
      nm.push_back(o.k[j]);
    }
    p = sat<int>(o.a.size());
    return true;
  }
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    int dim[2] = {-1, -1};
    if (!shape(o, 2, dim, 0) || sat<std::size_t>(dim[0]) != n) return ckstop(c, msg);
    x.assign(n * sat<std::size_t>(dim[1]), 0.0);
    bool bad = false;
    fill(o, 2, dim, 0, 0, 1, x, bad, true);
    for (double v : x) {
      if (!std::isfinite(v)) return ckstop(c, msg);
    }
    p = dim[1];
    return true;
  }
  if (vlen(o) != n) return ckstop(c, msg);
  for (std::size_t i = 0; i < n; ++i) {
    if (!num1(o.t == Val::ARR ? o.a[i] : o)) return ckstop(c, msg);
  }
  p = 1;
  return true;
}

// The lower Cholesky factor of the p x p a (column-major), false when a
// pivot is not above 1e-10 of its diagonal element (.eschol()).
inline bool eschol(const std::vector<double> &a, int p, std::vector<double> &l) {
  const std::size_t q = sat<std::size_t>(p);
  l.assign(q * q, 0.0);
  for (std::size_t j = 0; j < q; ++j) {
    double t = 0;
    for (std::size_t h = 0; h < j; ++h) t += l[j + q * h] * l[j + q * h];
    const double s = a[j + q * j] - t;
    if (!(s > 1e-10 * a[j + q * j])) return false;
    l[j + q * j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < q; ++i) {
      double u = 0;
      for (std::size_t h = 0; h < j; ++h) u += l[i + q * h] * l[j + q * h];
      l[i + q * j] = (a[i + q * j] - u) / l[j + q * j];
    }
  }
  return true;
}

// The solution of (l l') x = b (.essol()).
inline std::vector<double> essol(const std::vector<double> &l, const std::vector<double> &b) {
  const std::size_t q = b.size();
  std::vector<double> z(q), x(q);
  for (std::size_t i = 0; i < q; ++i) {
    double s = b[i];
    for (std::size_t h = 0; h < i; ++h) s -= l[i + q * h] * z[h];
    z[i] = s / l[i + q * i];
  }
  for (std::size_t i = q; i-- > 0;) {
    double s = z[i];
    for (std::size_t h = i + 1; h < q; ++h) s -= l[h + q * i] * x[h];
    x[i] = s / l[i + q * i];
  }
  return x;
}

// X'WX and X'W z of the n x p design x (column-major) with weights wt
// (NULL: 1) (crossprod()).
inline void escross(const std::vector<double> &x, std::size_t n, int p, const double *wt, const double *z,
                    std::vector<double> &a, std::vector<double> &b) {
  const std::size_t q = sat<std::size_t>(p);
  a.assign(q * q, 0.0);
  b.assign(q, 0.0);
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j < q; ++j) {
      double s = 0;
      for (std::size_t k = 0; k < n; ++k) s += x[k + n * i] * (wt ? wt[k] : 1.0) * x[k + n * j];
      a[i + q * j] = s;
    }
    double s = 0;
    for (std::size_t k = 0; k < n; ++k) s += x[k + n * i] * ((wt ? wt[k] : 1.0) * z[k]);
    b[i] = s;
  }
}

// b[0] + x b[1..] + off, column by column (.eslin()); x n x p without
// the intercept.
inline std::vector<double> eslin(const std::vector<double> &x, std::size_t n, int p, const std::vector<double> &b,
                                 const double *off) {
  std::vector<double> e(n);
  for (std::size_t i = 0; i < n; ++i) e[i] = (off ? off[i] : 0.0) + b[0];
  for (int j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < n; ++i) e[i] = e[i] + x[i + n * sat<std::size_t>(j)] * b[sat<std::size_t>(j) + 1];
  }
  return e;
}

// lgtreg() of y on the rows rows of x (lgtreg() in jlearn.inc, with its
// words): the coefficients, intercept first.
inline bool eslgt(Ctx &c, const std::vector<double> &x, std::size_t n, int p, const std::vector<std::size_t> &rows,
                  const std::vector<double> &y, std::vector<double> &cf) {
  const int m = sat<int>(rows.size());
  std::vector<double> xs(rows.size() * sat<std::size_t>(p));
  Dv yv;
  for (std::size_t r = 0; r < rows.size(); ++r) {
    yv.v.push_back(y[rows[r]]);
    for (int j = 0; j < p; ++j) xs[r + rows.size() * sat<std::size_t>(j)] = x[rows[r] + n * sat<std::size_t>(j)];
  }
  if (m <= p + 1) return c.fail("`x` needs more rows than columns plus one.");
  CK(ychk(c, yv, true, "y"));
  const std::size_t q = sat<std::size_t>(p) + 1;
  std::vector<double> w(2 * q * q + 4 * q), se(q);
  cf.assign(q, 0.0);
  std::vector<int> iw(rows.size());
  double dev = 0.0;
  const int rc = clab_lgtreg(xs.data(), m, p, yv.p(), 1e-10, 50, cf.data(), se.data(), &dev, w.data(), iw.data());
  if (rc == CLAB_EDOM) {
    return c.fail("no fit: collinear columns, or separated outcomes (no convergence within `maxit` steps).");
  }
  return kchk(c, rc);
}

// One weighted mean of hjkipw() and its influence function (.eshj()).
inline double eshj(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &y, double pd,
                   double den, bool hj, std::vector<double> &phi) {
  const std::size_t n = y.size();
  double s = 0, sa = 0;
  for (std::size_t i = 0; i < n; ++i) {
    s += a[i] * y[i];
    sa += a[i];
  }
  const double mu = hj ? s / sa : s / den;
  phi.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) phi[i] = hj ? a[i] * (y[i] - mu) / pd : (a[i] * y[i] - b[i] * mu) / pd;
  return mu;
}

bool hjkipw(Ctx &c, Val &out) {
  static const char *const tg[] = {"ate", "att"};
  int t = 0;
  CK(ckarg(c, "tgt", {"ate", "att"}, t));
  std::vector<double> y, d;
  CK(esyd(c, y, d));
  const std::size_t n = y.size();
  double tr = 0;
  CK(estrim(c, 0.01, tr));
  if (c.has("ps") == c.has("w")) return ckstop(c, "give `ps` or `w`, one of the two");
  std::vector<double> w(n);
  if (c.has("w")) {
    CK(esvec(c, "w", n, w));
    for (double v : w) {
      if (v < 1) return ckstop(c, "`w` must be inverse probability weights, from 1");
    }
  } else {
    std::vector<double> ps;
    CK(esvec(c, "ps", n, ps, true));
    // clamped to trim, scores of only 0 and 1 would answer with weights
    // that rest on no overlap at all
    if (std::all_of(ps.begin(), ps.end(), [](double e) { return e == 0 || e == 1; })) {
      return ckstop(c, "`ps` must have a score strictly between 0 and 1: all are 0 or 1");
    }
    clab_ipw(d.data(), ps.data(), sat<int>(n), tr, 1 - tr, w.data());
  }
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  const bool att = t == 1;
  double n1 = 0;
  for (double v : d) n1 += v;
  std::vector<double> a1(n), a0(n), b(n);
  for (std::size_t i = 0; i < n; ++i) {
    a1[i] = att ? d[i] : d[i] * w[i];
    a0[i] = att ? (1 - d[i]) * (w[i] - 1) : (1 - d[i]) * w[i];
    b[i] = att ? d[i] : 1;
  }
  const double pd = att ? n1 / static_cast<double>(n) : 1, den = att ? n1 : static_cast<double>(n);
  std::vector<double> es, se;
  for (int hj = 0; hj < 2; ++hj) {
    std::vector<double> p1, p0;
    const double m1 = eshj(a1, b, y, pd, den, hj == 1, p1), m0 = eshj(a0, b, y, pd, den, hj == 1, p0);
    const double ms[3] = {m1, m0, m1 - m0};
    for (int k = 0; k < 3; ++k) {
      double s = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const double f = k == 0 ? p1[i] : (k == 1 ? p0[i] : p1[i] - p0[i]);
        s += f * f;
      }
      es.push_back(ms[k]);
      se.push_back(std::sqrt(s) / static_cast<double>(n));
    }
  }
  std::vector<double> lo, hi;
  for (std::size_t i = 0; i < 6; ++i) {
    lo.push_back(es[i] - z * se[i]);
    hi.push_back(es[i] + z * se[i]);
  }
  Frame f;
  f.str("method", {"ht", "ht", "ht", "hajek", "hajek", "hajek"});
  f.str("term", {"mu1", "mu0", tg[t], "mu1", "mu0", tg[t]});
  f.num("est", es);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  out = f.o;
  return true;
}

// An outcome model of aipwx() on the rows of arm g (.esfit()).
inline bool esfit(Ctx &c, const std::vector<double> &x, std::size_t n, int p, const std::vector<double> &y,
                  const std::vector<double> &d, double g, bool bin, std::vector<double> &m) {
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < n; ++i) {
    if (d[i] == g) rows.push_back(i);
  }
  std::vector<double> cf;
  if (bin) {
    CK(eslgt(c, x, n, p, rows, y, cf));
    m = eslin(x, n, p, cf, nullptr);
    for (double &v : m) v = 1 / (1 + std::exp(-v));
    return true;
  }
  const std::size_t r = rows.size(), q = sat<std::size_t>(p) + 1;
  std::vector<double> xx(r * q), ya(r), a, b, l;
  for (std::size_t i = 0; i < r; ++i) {
    xx[i] = 1;
    ya[i] = y[rows[i]];
    for (std::size_t j = 1; j < q; ++j) xx[i + r * j] = x[rows[i] + n * (j - 1)];
  }
  escross(xx, r, sat<int>(q), nullptr, ya.data(), a, b);
  if (!eschol(a, sat<int>(q), l)) return ckstop(c, "`x` has columns that the others explain (collinear)");
  m = eslin(x, n, p, essol(l, b), nullptr);
  return true;
}

bool aipwx(Ctx &c, Val &out) {
  int fam = 0;
  CK(ckarg(c, "fam", {"gaussian", "binomial"}, fam));
  std::vector<double> y, d;
  CK(esyd(c, y, d));
  const std::size_t n = y.size();
  if (fam == 1) {
    for (double v : y) {
      if (v != 0 && v != 1) return ckstop(c, "`y` must be 0 or 1 for fam \"binomial\"");
    }
  }
  double tr = 0;
  CK(estrim(c, 0.025, tr));
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  static const char *const nn[] = {"ps", "m1", "m0"};
  std::vector<double> x;
  int p = 0;
  std::vector<std::string> xn;
  for (const char *k : nn) {
    if (!c.has(k)) {
      CK(esxm(c, k, n, x, p, xn));
      break;
    }
  }
  std::vector<double> ps, m1, m0;
  if (c.has("ps")) {
    CK(esvec(c, "ps", n, ps, true));
  } else {
    std::vector<std::size_t> all(n);
    for (std::size_t i = 0; i < n; ++i) all[i] = i;
    std::vector<double> cf;
    CK(eslgt(c, x, n, p, all, d, cf));
    ps = eslin(x, n, p, cf, nullptr);
    for (double &v : ps) v = 1 / (1 + std::exp(-v));
  }
  if (c.has("m1")) CK(esvec(c, "m1", n, m1));
  else CK(esfit(c, x, n, p, y, d, 1, fam == 1, m1));
  if (c.has("m0")) CK(esvec(c, "m0", n, m0));
  else CK(esfit(c, x, n, p, y, d, 0, fam == 1, m0));
  std::vector<double> w(n);
  clab_ipw(d.data(), ps.data(), sat<int>(n), tr, 1 - tr, w.data());
  std::vector<double> es, se, lo, hi;
  for (int k = 0; k < 3; ++k) {
    std::vector<double> s(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double p1 = m1[i] + d[i] * w[i] * (y[i] - m1[i]), p0 = m0[i] + (1 - d[i]) * w[i] * (y[i] - m0[i]);
      s[i] = k == 0 ? p1 : (k == 1 ? p0 : p1 - p0);
    }
    double sm = 0;
    for (double v : s) sm += v;
    const double mu = sm / static_cast<double>(n);
    double ss = 0;
    for (double v : s) ss += (v - mu) * (v - mu);
    es.push_back(mu);
    se.push_back(std::sqrt(ss / static_cast<double>(n - 1)) / std::sqrt(static_cast<double>(n)));
    lo.push_back(es.back() - z * se.back());
    hi.push_back(es.back() + z * se.back());
  }
  Frame f;
  f.str("term", {"mu1", "mu0", "ate"});
  f.num("est", es);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  out = vobj();
  put(out, "tab", f.o);
  put(out, "ps", vnums(ps));
  put(out, "m1", vnums(m1));
  put(out, "m0", vnums(m0));
  return true;
}

bool psmtch(Ctx &c, Val &out) {
  std::vector<double> d;
  CK(esd(c, 0, d));
  const std::size_t n = d.size();
  double n1 = 0;
  for (double v : d) n1 += v;
  const double n0 = static_cast<double>(n) - n1;
  if (n1 < 1 || n0 < 2) return ckstop(c, "`d` needs one treated unit and two controls at least");
  std::vector<double> ps, y;
  CK(esvec(c, "ps", n, ps, true, true));
  const bool hy = c.has("y");
  if (hy) CK(esvec(c, "y", n, y));
  const double k = c.has("k") ? adone(c["k"]) : 1;
  if (!(k >= 1 && k == std::floor(k) && k <= n0)) {
    return ckstop(c, "`k` must be one whole number from 1 to the controls, %d", sat<int>(n0));
  }
  double cal = NA;
  if (c.has("calip")) {
    cal = adone(c["calip"]);
    if (!(cal > 0)) return ckstop(c, "`calip` must be one positive number");
  }
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  std::vector<double> l(n);
  double sm = 0;
  for (std::size_t i = 0; i < n; ++i) {
    l[i] = std::log(ps[i] / (1 - ps[i]));
    sm += l[i];
  }
  double wd = NA;
  if (!std::isnan(cal)) {
    const double mu = sm / static_cast<double>(n);
    double ss = 0;
    for (double v : l) ss += (v - mu) * (v - mu);
    wd = cal * std::sqrt(ss / static_cast<double>(n - 1));
  }
  std::vector<std::size_t> co;
  for (std::size_t i = 0; i < n; ++i) {
    if (d[i] == 0) co.push_back(i);
  }
  // the matches (.espair())
  std::vector<int> pt, pc;
  std::vector<double> pd;
  for (std::size_t i = 0; i < n; ++i) {
    if (d[i] != 1) continue;
    std::vector<double> dd(co.size());
    std::vector<std::size_t> o(co.size());
    for (std::size_t j = 0; j < co.size(); ++j) {
      dd[j] = std::fabs(l[co[j]] - l[i]);
      o[j] = j;
    }
    std::stable_sort(o.begin(), o.end(), [&dd](std::size_t a, std::size_t b) { return dd[a] < dd[b]; });
    int got = 0;
    for (std::size_t j : o) {
      if (got >= k) break;
      if (!std::isnan(wd) && !(dd[j] <= wd)) continue;
      pt.push_back(sat<int>(i));
      pc.push_back(sat<int>(co[j]));
      pd.push_back(dd[j]);
      ++got;
    }
  }
  if (pt.empty()) return ckstop(c, "no treated unit has a control within the caliper");
  std::vector<double> cnt(n, 0.0), kw(n, 0.0), k2(n, 0.0);
  for (int i : pt) cnt[sat<std::size_t>(i)] += 1;
  for (std::size_t q = 0; q < pt.size(); ++q) {
    const double kq = cnt[sat<std::size_t>(pt[q])];
    const std::size_t j = sat<std::size_t>(pc[q]);
    kw[j] = kw[j] + 1 / kq;
    k2[j] = k2[j] + 1 / (kq * kq);
  }
  std::vector<double> w(n);
  std::vector<int> keep(n);
  double m1 = 0, m0 = 0;
  for (std::size_t i = 0; i < n; ++i) {
    w[i] = (cnt[i] > 0 ? 1.0 : 0.0) + kw[i];
    keep[i] = w[i] > 0;
    if (d[i] == 1 && w[i] > 0) m1 += 1;
    if (d[i] == 0 && w[i] > 0) m0 += 1;
  }
  double est = NA, se = NA;
  if (hy) {
    // the effect and its Abadie-Imbens standard error (.esai())
    std::vector<double> dif;
    std::size_t q = 0;
    while (q < pt.size()) {
      const int i = pt[q];
      double s = 0, m = 0;
      for (; q < pt.size() && pt[q] == i; ++q) {
        s += y[sat<std::size_t>(pc[q])];
        m += 1;
      }
      dif.push_back(y[sat<std::size_t>(i)] - s / m);
    }
    double ts = 0;
    for (double v : dif) ts += v;
    const double tau = ts / static_cast<double>(dif.size());
    double v = 0;
    for (double x : dif) v += (x - tau) * (x - tau);
    for (std::size_t j : co) {
      const double kq = kw[j] * kw[j] - k2[j];
      if (!(kq > 0)) continue;
      std::size_t best = 0;
      double bd = Inf;
      for (std::size_t h : co) {
        const double e = h == j ? Inf : std::fabs(l[h] - l[j]);
        if (e < bd) {
          bd = e;
          best = h;
        }
      }
      v = v + kq * ((y[j] - y[best]) * (y[j] - y[best])) / 2;
    }
    est = tau;
    se = std::sqrt(v) / static_cast<double>(dif.size());
  }
  Frame r;
  for (const auto &e : std::vector<std::pair<const char *, double>>{{"est", est},
                                                                   {"se", se},
                                                                   {"lo", est - z * se},
                                                                   {"hi", est + z * se},
                                                                   {"n1", m1},
                                                                   {"n0", m0},
                                                                   {"nun", n1 - m1}}) {
    r.num(e.first, std::vector<double>(1, std::isnan(e.second) ? NA : e.second));
  }
  Frame pf;
  std::vector<double> a, b;
  for (std::size_t q = 0; q < pt.size(); ++q) {
    a.push_back(pt[q] + 1);
    b.push_back(pc[q] + 1);
  }
  pf.num("treated", a);
  pf.num("control", b);
  pf.num("dist", pd);
  out = vobj();
  put(out, "res", r.o);
  put(out, "pairs", pf.o);
  put(out, "w", vnums(w));
  put(out, "keep", vlgls(keep.data(), keep.size()));
  put(out, "width", vnum(wd));
  return true;
}

// digamma and trigamma for x > 0. To merge with digam() and trigam() of
// src/cnt.cpp once crimlab.h exports them: the recurrence up to x >= 20,
// then the asymptotic series (error below 1e-16 there).
inline double esdig(double x) {
  double s = 0.0;
  while (x < 20.0) {
    s -= 1.0 / x;
    x += 1.0;
  }
  const double r = 1.0 / (x * x);
  return s + std::log(x) - 0.5 / x -
         r * (1.0 / 12 - r * (1.0 / 120 - r * (1.0 / 252 - r * (1.0 / 240 - r * (1.0 / 132)))));
}
inline double estri(double x) {
  double s = 0.0;
  while (x < 20.0) {
    s += 1.0 / (x * x);
    x += 1.0;
  }
  const double r = 1.0 / (x * x);
  return s + 1.0 / x + r / 2 + r / x * (1.0 / 6 - r * (1.0 / 30 - r * (1.0 / 42 - r * (1.0 / 30 - r * (5.0 / 66)))));
}

// The NB2 log-likelihood at t = log(alpha) (.esnbll()).
inline double esnbll(double t, const std::vector<double> &y, const std::vector<double> &mu) {
  const double th = std::exp(-t);
  double s = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    s += std::lgamma(y[i] + th) - std::lgamma(th) - std::lgamma(y[i] + 1) + th * std::log(th / (th + mu[i])) +
         y[i] * std::log(mu[i] / (th + mu[i]));
  }
  return s;
}

// Its first and second derivatives in t (.esnbg()).
inline void esnbg(double t, const std::vector<double> &y, const std::vector<double> &mu, double *gh) {
  const double th = std::exp(-t);
  double g = 0, h = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    const double u = th + mu[i];
    g += esdig(y[i] + th) - esdig(th) + std::log(th) + 1 - std::log(u) - (y[i] + th) / u;
    h += estri(y[i] + th) - estri(th) + 1 / th - 2 / u + (y[i] + th) / (u * u);
  }
  gh[0] = -th * g;
  gh[1] = th * th * h + th * g;
}

// One Newton step on t, halved until the likelihood does not fall beyond
// the rounding of the sum (.esnbt()).
inline double esnbt(double t, const std::vector<double> &y, const std::vector<double> &mu) {
  double gh[2];
  esnbg(t, y, mu, gh);
  double st = gh[1] < 0 ? -gh[0] / gh[1] : (gh[0] > 0 ? 1.0 : (gh[0] < 0 ? -1.0 : 0.0));
  const double l1 = esnbll(t, y, mu), l0 = l1 - 1e-10 * (1 + std::fabs(l1));
  for (int j = 0; j < 31; ++j) {
    if (esnbll(t + st, y, mu) >= l0) break;
    st = st / 2;
  }
  return t + st;
}

// The steps of .esnbi(): reweighted least squares at alpha exp(t) (none
// without t), t by esnbt() between them when ht.
struct Esnb {
  std::vector<double> b, mu;
  double t = 0;
  int it = 0;
  bool cv = false;
};
inline bool esnbi(Ctx &c, const std::vector<double> &x, std::size_t n, int p, const std::vector<double> &y,
                  const std::vector<double> &off, std::vector<double> mu, bool ht, double t, double tol, int maxit,
                  Esnb &f) {
  const std::size_t q = sat<std::size_t>(p) + 1;
  std::vector<double> xx(n * q, 1.0);
  for (std::size_t j = 1; j < q; ++j) {
    for (std::size_t i = 0; i < n; ++i) xx[i + n * j] = x[i + n * (j - 1)];
  }
  std::vector<double> b(q, NA), wt(n), zz(n), a, rhs, l;
  bool cv = false;
  int it = 0;
  while (!cv && it < maxit) {
    ++it;
    const double al = ht ? std::exp(t) : 0;
    for (std::size_t i = 0; i < n; ++i) {
      wt[i] = mu[i] / (1 + al * mu[i]);
      zz[i] = std::log(mu[i]) - off[i] + (y[i] - mu[i]) / mu[i];
    }
    escross(xx, n, sat<int>(q), wt.data(), zz.data(), a, rhs);
    // after the first step: weights gone to 0 where the means diverge
    if (!eschol(a, sat<int>(q), l)) {
      return ckstop(c, "%s",
                    it == 1 && !ht ? "`x` has columns that the others explain (collinear)"
                                   : "no finite fit (a covariate separates the zero counts)");
    }
    const std::vector<double> bn = essol(l, rhs);
    const std::vector<double> eta = eslin(x, n, p, bn, off.data());
    for (std::size_t i = 0; i < n; ++i) {
      mu[i] = std::exp(eta[i]);
      if (!std::isfinite(mu[i]) || mu[i] <= 0) return ckstop(c, "no fit: the estimates leave the finite range");
    }
    const double tn = ht ? esnbt(t, y, mu) : t;
    cv = true;
    for (std::size_t j = 0; j < q; ++j) cv = cv && std::fabs(bn[j] - b[j]) <= tol * (1 + std::fabs(b[j]));
    cv = cv && (!ht || std::fabs(tn - t) <= tol);
    b = bn;
    t = tn;
  }
  f.b = b;
  f.mu = mu;
  f.t = t;
  f.it = it;
  f.cv = cv;
  return true;
}

bool nbreg(Ctx &c, Val &out) {
  std::vector<double> y;
  CK(esvec(c, "y", 0, y));
  bool any = false;
  for (double v : y) {
    if (v < 0 || v != std::floor(v)) return ckstop(c, "`y` must be whole numbers from 0");
    any = any || v > 0;
  }
  if (!any) return ckstop(c, "`y` has no events: every count is 0");
  const std::size_t n = y.size();
  std::vector<double> x;
  int p = 0;
  std::vector<std::string> xn;
  if (c.has("x")) CK(esxm(c, "x", n, x, p, xn));
  std::vector<double> off(n, 0.0);
  if (c.has("expo")) {
    std::vector<double> e;
    CK(esvec(c, "expo", n, e));
    for (double v : e) {
      if (v <= 0) return ckstop(c, "`expo` must be positive numbers");
    }
    for (std::size_t i = 0; i < n; ++i) off[i] = std::log(e[i]);
  }
  const double tol = c.has("tol") ? adone(c["tol"]) : 1e-10;
  if (!(tol > 0)) return ckstop(c, "`tol` must be one positive number");
  const double mx = c.has("maxit") ? adone(c["maxit"]) : 100;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  std::vector<double> mu0(n);
  for (std::size_t i = 0; i < n; ++i) mu0[i] = y[i] + 0.1;
  Esnb f;
  CK(esnbi(c, x, n, p, y, off, mu0, false, 0, tol, sat<int>(mx), f));
  double llp = 0, s0 = 0, smu = 0;
  for (std::size_t i = 0; i < n; ++i) {
    llp += y[i] * std::log(f.mu[i]) - f.mu[i] - std::lgamma(y[i] + 1);
    s0 += (y[i] - f.mu[i]) * (y[i] - f.mu[i]) - y[i];
    smu += f.mu[i] * f.mu[i];
  }
  bool cv = f.cv;
  int it = f.it;
  if (s0 > 0) {
    Esnb g;
    CK(esnbi(c, x, n, p, y, off, f.mu, true, std::log(s0 / smu), tol, sat<int>(mx), g));
    f = g;
    cv = cv && g.cv;
    it += g.it;
  }
  const double a = s0 > 0 ? std::exp(f.t) : 0;
  const std::size_t q = sat<std::size_t>(p) + 1;
  std::vector<double> xx(n * q, 1.0), wt(n), zz(n, 0.0), am, rhs, l;
  for (std::size_t j = 1; j < q; ++j) {
    for (std::size_t i = 0; i < n; ++i) xx[i + n * j] = x[i + n * (j - 1)];
  }
  for (std::size_t i = 0; i < n; ++i) wt[i] = f.mu[i] / (1 + a * f.mu[i]);
  escross(xx, n, sat<int>(q), wt.data(), zz.data(), am, rhs);
  eschol(am, sat<int>(q), l);
  std::vector<double> se(q);
  for (std::size_t j = 0; j < q; ++j) {
    std::vector<double> e(q, 0.0);
    e[j] = 1;
    se[j] = std::sqrt(essol(l, e)[j]);
  }
  double st = NA;
  if (s0 > 0) {
    double gh[2];
    esnbg(f.t, y, f.mu, gh);
    if (gh[1] < 0) st = 1 / std::sqrt(-gh[1]);
  }
  const double ll = s0 > 0 ? esnbll(f.t, y, f.mu) : llp, lr = std::fmax(0, 2 * (ll - llp));
  std::vector<std::string> nm = {"(Intercept)"};
  for (int j = 0; j < p; ++j) nm.push_back(xn.empty() ? "x" + std::to_string(j + 1) : xn[sat<std::size_t>(j)]);
  std::vector<double> zs(q), pv(q), ir(q), lo(q), hi(q);
  for (std::size_t j = 0; j < q; ++j) {
    zs[j] = f.b[j] / se[j];
    pv[j] = 2 * clab_pnorm(-std::fabs(zs[j]));
    ir[j] = std::exp(f.b[j]);
    lo[j] = std::exp(f.b[j] - z * se[j]);
    hi[j] = std::exp(f.b[j] + z * se[j]);
  }
  Frame cf;
  cf.str("term", nm);
  cf.num("est", f.b);
  cf.num("se", se);
  cf.num("z", zs);
  cf.num("p", pv);
  cf.num("irr", ir);
  cf.num("lo", lo);
  cf.num("hi", hi);
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "alpha", vnum(a));
  put(out, "sealpha", vnum(std::isnan(st) ? NA : a * st));
  put(out, "theta", vnum(1 / a));
  put(out, "setheta", vnum(std::isnan(st) ? NA : st / a));
  put(out, "loglik", vnum(ll));
  put(out, "llpois", vnum(llp));
  put(out, "lr", vnum(lr));
  put(out, "plr", vnum(lr > 0 ? 0.5 * clab_pchisq(lr, 1, 0) : 1));
  put(out, "iter", vnum(it));
  put(out, "conv", vbool(cv));
  put(out, "n", vnum(static_cast<double>(n)));
  return true;
}

}  // namespace vr
