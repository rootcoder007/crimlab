// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// smlci() and mnarsn() (R/esta.R) for clab_jrun(): the same numbers in
// the same order of operations. The Wilson and Clopper-Pearson limits
// are those of svypci() (jval.inc) at the sample size; the worst-case
// bounds of mnarsn() come from clab_mtrbnd, the kernel of mtrbnd().

namespace vr {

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

// Numbers or NA (.esnv()).
inline bool esnv(Ctx &c, const char *nm, std::vector<double> &v) {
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
    lo = (mid - half) / (1 + zz * zz / e);
    hi = (mid + half) / (1 + zz * zz / e);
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
  CK(pickd(c, "method", ms, 7, hn ? 0 : 5, m));
  const bool bin = m < 5;
  if (bin && !hn) return ckstop(c, "method \"%s\" is for a proportion: give `n`", ms[m]);
  if (!bin && hn) return ckstop(c, "method \"%s\" is for a count: leave `n` out", ms[m]);
  double level = 0;
  CK(eslev(c, level));
  const double per = c.has("per") ? adone(c["per"]) : 1;
  if (!(per > 0)) return ckstop(c, "`per` must be one positive number");
  std::vector<double> x, n, e;
  CK(esnv(c, "x", x));
  for (double v : x) {
    if (v < 0 || v != std::floor(v)) return ckstop(c, "`x` must be whole numbers from 0");
  }
  if (hn) {
    CK(esnv(c, "n", n));
    for (double v : n) {
      if (v < 1 || v != std::floor(v)) return ckstop(c, "`n` must be whole numbers from 1");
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
  static const char *const as[] = {"treated", "control", "both"};
  int arm = 0;
  CK(pickd(c, "arm", as, 3, 0, arm));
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
    const Val &d = c["d"];
    const char *msg = "`d` must be 0 or 1 (or FALSE or TRUE), one per value of `y`";
    if (vlen(d) != y.size()) return ckstop(c, msg);
    g.assign(2, {});
    for (std::size_t i = 0; i < y.size(); ++i) {
      const Val &e = d.t == Val::ARR ? d.a[i] : d;
      int b = -1;
      if (e.t == Val::BOOL) b = e.b ? 1 : 0;
      else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) b = e.n == 1 ? 1 : 0;
      if (b < 0) return ckstop(c, msg);
      g[b == 1 ? 0 : 1].push_back(y[i]);
    }
    for (const auto &v : g) {
      int o = 0;
      for (double x : v) o += !std::isnan(x);
      if (o < 2) return ckstop(c, "each arm needs two observed values at least");
    }
  }
  double level = 0;
  CK(eslev(c, level));
  const double z = clab_qnorm(1 - (1 - level) / 2);
  const double nul = c.has("null") ? adone(c["null"]) : 0;
  if (std::isnan(nul)) return ckstop(c, "`null` must be one number");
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
  const double u = e - nul, qa = cc * cc - z * z * q, qb = 2 * cc * u, qc = u * u - z * z * v;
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

}  // namespace vr
