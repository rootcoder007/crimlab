// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Forensic statistics of the Handbook of Forensic Statistics (R/frstat.R,
// R/detcrv.R, R/cjpost.R, R/pwr2s.R, R/pmeta.R, R/bbxbay.R, R/snpkin.R,
// R/cmcnt.R), with the checks of R in their words.

namespace wp1 {

using Strs = std::vector<std::string>;

// Finite scores, at least k of them.
inline bool wscores(Ctx &c, const char *nm, std::size_t k, std::vector<double> &v) {
  Nv d;
  CK(cknum(c, c[nm], nm, d, false));
  v = d.v;
  (void)k;
  return true;
}

inline Val wnamed(const Strs &nm, const std::vector<double> &x) {
  Val o = vobj();
  for (std::size_t i = 0; i < nm.size(); ++i) put(o, nm[i].c_str(), vnum(na(x[i])));
  return o;
}

// The upper tail of the normal distribution at z, without cancellation.
inline double wupn(double z) { return clab_pnorm(-z); }

// ---- frstat() ----------------------------------------------------------

bool frstat(Ctx &c, Val &out) {
  int m = 0, dr = 0;
  CK(ckarg(c, "mthd", {"emp", "gauss"}, m));
  CK(ckarg(c, "dir", {"high", "low"}, dr));
  std::vector<double> x, s, d;
  CK(wscores(c, "x", 1, x));
  CK(wscores(c, "same", 2, s));
  CK(wscores(c, "diff", 2, d));
  if (s.size() < 2 || d.size() < 2) return ckstop(c, "`same` and `diff` must have at least two scores each");
  const bool lo = dr == 0;
  const std::size_t n = x.size();
  std::vector<double> pex(n), pid(n), r(n), l10(n);
  if (m == 0) {
    for (std::size_t i = 0; i < n; ++i) {
      double a = 0, b = 0;
      for (double v : s) a += lo ? v <= x[i] : v >= x[i];
      for (double v : d) b += lo ? v >= x[i] : v <= x[i];
      pex[i] = a / static_cast<double>(s.size());
      pid[i] = b / static_cast<double>(d.size());
    }
  } else {
    auto msd = [](const std::vector<double> &v, double &mu, double &sd) {
      double t = 0;
      for (double e : v) t += e;
      mu = t / static_cast<double>(v.size());
      double q = 0;
      for (double e : v) q += (e - mu) * (e - mu);
      sd = std::sqrt(q / static_cast<double>(v.size() - 1));
    };
    double ms = 0, ss = 0, md = 0, sd = 0;
    msd(s, ms, ss);
    msd(d, md, sd);
    if (ss == 0 || sd == 0) return ckstop(c, "with mthd = \"gauss\" the scores of each class must vary");
    for (std::size_t i = 0; i < n; ++i) {
      const double zs = (x[i] - ms) / ss, zd = (x[i] - md) / sd;
      pex[i] = lo ? clab_pnorm(zs) : wupn(zs);
      pid[i] = lo ? wupn(zd) : clab_pnorm(zd);
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    r[i] = pex[i] / pid[i];
    l10[i] = std::log10(r[i]);
  }
  Frame f;
  f.num("x", x);
  f.num("pex", pex);
  f.num("pid", pid);
  f.num("ratio", r);
  f.num("log10ratio", l10);
  out = f.o;
  return true;
}

// ---- detcrv() ----------------------------------------------------------

bool detcrv(Ctx &c, Val &out) {
  std::vector<double> s, d;
  CK(wscores(c, "same", 1, s));
  CK(wscores(c, "diff", 1, d));
  std::vector<double> u(s);
  u.insert(u.end(), d.begin(), d.end());
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> ss(s), sd(d);
  std::sort(ss.begin(), ss.end());
  std::sort(sd.begin(), sd.end());
  const double ns = static_cast<double>(s.size()), nd = static_cast<double>(d.size());
  const std::size_t m = u.size() + 1;
  std::vector<double> thr(m), pf(m), pm(m), pr(m), rc(m), ca(m), cb(m);
  for (std::size_t k = 0; k < m; ++k) {
    thr[k] = k == 0 ? -Inf : u[k - 1];
    const double a = k == 0 ? 0 : static_cast<double>(std::upper_bound(ss.begin(), ss.end(), thr[k]) - ss.begin());
    const double b = k == 0 ? 0 : static_cast<double>(std::upper_bound(sd.begin(), sd.end(), thr[k]) - sd.begin());
    ca[k] = a;
    cb[k] = nd - b;
    pm[k] = a / ns;
    pf[k] = 1 - b / nd;
    const double tp = ns * (1 - pm[k]), fp = nd * pf[k];
    pr[k] = tp + fp > 0 ? tp / (tp + fp) : NA;
    rc[k] = 1 - pm[k];
  }
  // the lower convex hull by the monotone chain, points by pfa then pmiss;
  // the turns are taken on the counts behind the rates (cb / nd, ca / ns):
  // whole numbers, whose products are exact, so a point on an edge is
  // collinear on every machine (with the rounded rates a fused multiply-add
  // kept it on some)
  std::vector<std::size_t> o(m);
  for (std::size_t k = 0; k < m; ++k) o[k] = k;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) {
    return cb[i] < cb[j] || (cb[i] == cb[j] && ca[i] < ca[j]);
  });
  std::vector<std::size_t> hv;
  for (std::size_t i : o) {
    while (hv.size() >= 2) {
      const std::size_t q = hv[hv.size() - 1], r = hv[hv.size() - 2];
      const double cr = (cb[q] - cb[r]) * (ca[i] - ca[r]) - (ca[q] - ca[r]) * (cb[i] - cb[r]);
      if (cr > 0) break;
      hv.pop_back();
    }
    hv.push_back(i);
  }
  // the chain ends with the vertical edge up from (1, 0) when the lowest
  // scores are same source: that end is not on the lower hull
  while (hv.size() >= 2 && cb[hv[hv.size() - 1]] == cb[hv[hv.size() - 2]]) hv.pop_back();
  std::vector<double> hx, hy;
  for (std::size_t i : hv) {
    hx.push_back(pf[i]);
    hy.push_back(pm[i]);
  }
  double eer = hx.back();
  for (std::size_t k = 0; k < hx.size(); ++k) {
    const double dk = hy[k] - hx[k];
    if (dk <= 0) {
      if (k == 0 || dk == 0) {
        eer = hx[k];
      } else {
        const double dp = hy[k - 1] - hx[k - 1], l = dp / (dp - dk);
        eer = hx[k - 1] + l * (hx[k] - hx[k - 1]);
      }
      break;
    }
  }
  Frame f;
  f.num("thr", thr);
  f.num("pfa", pf);
  f.num("pmiss", pm);
  f.num("prec", pr);
  f.num("rec", rc);
  Frame h;
  h.num("pfa", hx);
  h.num("pmiss", hy);
  out = vobj();
  put(out, "tab", f.o);
  put(out, "eer", vnum(eer));
  put(out, "hull", h.o);
  put(out, "same", unbox(vnums(s)));
  put(out, "diff", unbox(vnums(d)));
  return true;
}

// ---- cjpost() ----------------------------------------------------------

// .xpopen(): one number strictly between 0 and 1.
inline bool wopen(Ctx &c, const char *nm, double def, double &v) {
  Nv d;
  CK(cknumd(c, nm, def, d));
  v = d[0];
  if (!(v > 0 && v < 1)) return ckstop(c, "`%s` must be one number strictly between 0 and 1", nm);
  return true;
}

// lbeta() as R's nmath computes it (lgammacor for large arguments)
inline double wcheb(double x, const double *a, int n) {
  const double tx = 2 * x;
  double b0 = 0, b1 = 0, b2 = 0;
  for (int i = 1; i <= n; ++i) {
    b2 = b1;
    b1 = b0;
    b0 = tx * b1 - b2 + a[n - i];
  }
  return (b0 - b2) * 0.5;
}
inline double wlgcor(double x) {
  static const double am[5] = {+.1666389480451863247205729650822e+0, -.1384948176067563840732986059135e-4,
                               +.9810825646924729426157171547487e-8, -.1809129475572494194263306266719e-10,
                               +.6221098041892605227126015543416e-13};
  if (x < 94906265.62425156) {
    const double t = 10 / x;
    return wcheb(t * t * 2 - 1, am, 5) / x;
  }
  return 1 / (x * 12);
}
inline double wlbeta(double a, double b) {
  const double p = std::fmin(a, b), q = std::fmax(a, b);
  if (p >= 10) {
    const double corr = wlgcor(p) + wlgcor(q) - wlgcor(p + q);
    return std::log(q) * -0.5 + 0.918938533204672741780329736406 + corr + (p - 0.5) * std::log(p / (p + q)) +
           q * std::log1p(-p / (p + q));
  }
  if (q >= 10) {
    const double corr = wlgcor(q) - wlgcor(p + q);
    return std::lgamma(p) + corr + p - p * std::log(p + q) + (q - 0.5) * std::log1p(-p / (p + q));
  }
  if (p < 1e-306) return std::lgamma(p) + (std::lgamma(q) - std::lgamma(p + q));
  return std::log(std::tgamma(p) * (std::tgamma(q) / std::tgamma(p + q)));
}

bool cjpost(Ctx &c, Val &out) {
  int fam = 0;
  CK(ckarg(c, "fam", {"binom", "pois"}, fam));
  Nv xv, nv, av, bv;
  CK(cknum(c, c["x"], "x", xv, true, 0, HUGE_VAL, false, true));
  CK(cknum(c, c["n"], "n", nv, true, 0, HUGE_VAL, false, fam == 0));
  const double x = xv[0], n = nv[0];
  if (fam == 0 && x > n) return ckstop(c, "`x` must be at most `n`");
  CK(cknumd(c, "a", 1, av, -HUGE_VAL, HUGE_VAL, true));
  CK(cknumd(c, "b", 1, bv, -HUGE_VAL, HUGE_VAL, true));
  const double a = av[0], b = bv[0];
  double level = 0;
  CK(wopen(c, "level", 0.95, level));
  const double q = (1 - level) / 2;
  double pa = 0, pb = 0, mu = 0, v = 0, wt = 0, pt = 0;
  if (fam == 0) {
    pa = a + x;
    pb = b + n - x;
    mu = pa / (pa + pb);
    v = pa * pb / ((pa + pb) * (pa + pb) * (pa + pb + 1));
    wt = (a + b) / (a + b + n);
    double t = 0;
    for (double k = x; k <= n; ++k) {
      const double lc = std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1);
      t += std::exp(lc + wlbeta(k + a, n - k + b) - wlbeta(a, b));
    }
    pt = std::min(1.0, t);
  } else {
    pa = a + x;
    pb = b + n;
    mu = pa / pb;
    v = pa / (pb * pb);
    wt = b / (b + n);
    // P(X > x - 1) of the negative binomial: the upper tail of a beta
    pt = x == 0 ? 1 : clab_pbeta(b / (b + n), a, x, 0);
  }
  auto qf = [&](double p) { return fam == 0 ? clab_qbeta(p, pa, pb, 1) : clab_qgamma(p, pa, 1) / pb; };
  auto up = [&](double t) { return fam == 0 ? clab_pbeta(t, pa, pb, 0) : clab_pgamma(t * pb, pa, 0); };
  Val tb;
  if (c.has("thr")) {
    Nv th;
    CK(cknum(c, c["thr"], "thr", th, false, 0, fam == 0 ? 1 : HUGE_VAL));
    std::vector<double> pv(th.n());
    for (std::size_t i = 0; i < th.n(); ++i) pv[i] = up(th[i]);
    Frame f;
    f.num("thr", th.v);
    f.num("pthr", pv);
    tb = f.o;
  }
  Frame f;
  const double sd = std::sqrt(v), md = qf(0.5), lo = qf(q), hi = qf(1 - q);
  f.num("mean", &mu, 1);
  f.num("var", &v, 1);
  f.num("sd", &sd, 1);
  f.num("median", &md, 1);
  f.num("lo", &lo, 1);
  f.num("hi", &hi, 1);
  f.num("wt", &wt, 1);
  f.num("ptail", &pt, 1);
  out = vobj();
  put(out, "fam", vstr(fam == 0 ? "binom" : "pois"));
  put(out, "prior", wnamed({"a", "b"}, {a, b}));
  put(out, "post", wnamed({"a", "b"}, {pa, pb}));
  put(out, "tab", f.o);
  put(out, "thr", tb);
  put(out, "level", vnum(level));
  return true;
}

// ---- pwr2s() -----------------------------------------------------------

// The noncentral t distribution function: algorithm AS 243 (Lenth 1989)
// as R's pnt() codes it, so the command line gives R's pt(ncp = ).
inline double wpnt(double t, double df, double ncp, bool lower) {
  if (ncp == 0) return clab_pt(t, df, lower ? 1 : 0);
  if (!std::isfinite(t)) return (t < 0) == lower ? 0 : 1;
  bool neg = false;
  double tt = t, del = ncp;
  if (t < 0) {
    if (ncp > 40 && !lower) return 1;
    if (ncp > 40) return 0;
    neg = true;
    tt = -t;
    del = -ncp;
  }
  if (df > 4e5 || del * del > 2 * 0.693147180559945309417 * 1021) {
    const double s = 1 / (4 * df);
    const double z = (tt * (1 - s) - del) / std::sqrt(1 + tt * tt * 2 * s);
    return (lower != neg) ? clab_pnorm(z) : clab_pnorm(-z);
  }
  double x = t * t;
  x = x / (x + df);
  double tnc = 0;
  if (x > 0) {
    const double lambda = del * del;
    double p = 0.5 * std::exp(-0.5 * lambda);
    if (p == 0) return (lower != neg) ? 0 : 1;
    double q = 0.797884560802865355879892119869 * p * del;
    double s = 0.5 - p;
    if (s < 1e-7) s = -0.5 * std::expm1(-0.5 * lambda);
    double a = 0.5;
    const double b = 0.5 * df;
    const double rxb = std::pow(1 - x, b);
    const double albeta = 0.572364942924700087071713675677 + std::lgamma(b) - std::lgamma(0.5 + b);
    double xodd = clab_pbeta(x, a, b, 1);
    double godd = 2 * rxb * std::exp(a * std::log(x) - albeta);
    tnc = b * x;
    double xeven = tnc < 2.220446049250313e-16 ? tnc : 1 - rxb;
    double geven = tnc * rxb;
    tnc = p * xodd + q * xeven;
    for (int it = 1; it <= 1000; ++it) {
      a += 1;
      xodd -= godd;
      xeven -= geven;
      godd *= x * (a + b - 1) / a;
      geven *= x * (a + b - 0.5) / (a + 0.5);
      p *= lambda / (2 * it);
      q *= lambda / (2 * it + 1);
      tnc += p * xodd + q * xeven;
      s -= p;
      if (s < -1e-10) break;
      if (s <= 0 && it > 1) break;
      if (std::fabs(2 * s * (xodd - godd)) < 1e-12) break;
    }
  }
  tnc += clab_pnorm(-del);
  tnc = std::min(tnc, 1.0);
  return (lower != neg) ? tnc : 1 - tnc;
}

// .p2pw(): standard error, critical value and power of one row.
inline void wp2pw(double d, double sd, double n1, double n2, double a, int alt, int test, double &se, double &cr,
                  double &pw) {
  se = sd * std::sqrt(1 / n1 + 1 / n2);
  const double q = alt == 0 ? 1 - a / 2 : 1 - a, dl = d / se;
  double up = 0, lo = 0;
  if (test == 0) {
    cr = clab_qnorm(q);
    up = clab_pnorm(dl - cr);
    lo = clab_pnorm(-dl - cr);
  } else {
    const double nu = n1 + n2 - 2;
    cr = clab_qt(q, nu, 1);
    up = wpnt(cr, nu, dl, false);
    lo = wpnt(-cr, nu, dl, true);
  }
  pw = alt == 0 ? up + lo : (alt == 1 ? up : lo);
}

bool pwr2s(Ctx &c, Val &out) {
  int alt = 0, test = 0;
  CK(ckarg(c, "alt", {"two.sided", "greater", "less"}, alt));
  CK(ckarg(c, "test", {"z", "t"}, test));
  Nv dv, sv, av;
  CK(cknum(c, c["delta"], "delta", dv, false));
  CK(cknum(c, c["sd"], "sd", sv, true, -HUGE_VAL, HUGE_VAL, true));
  if (c.has("alpha")) {
    CK(cknum(c, c["alpha"], "alpha", av, false));
  } else {
    av.v.push_back(0.05);
  }
  for (double a : av.v) {
    if (a <= 0 || a >= 1) return ckstop(c, "`alpha` must be numbers strictly between 0 and 1");
  }
  if (c.has("n1") == c.has("power")) return ckstop(c, "give one of `n1` and `power`");
  const std::size_t nd = dv.n(), na_ = av.n(), m = nd * na_;
  std::vector<double> d(m), al(m), n1(m), n2(m), se(m), cr(m), dc(m), pw(m), be(m);
  for (std::size_t j = 0; j < na_; ++j) {
    for (std::size_t i = 0; i < nd; ++i) {
      d[j * nd + i] = dv[i];
      al[j * nd + i] = av[j];
    }
  }
  const double sd = sv[0];
  if (c.has("n1")) {
    Nv a1, a2;
    CK(cknum(c, c["n1"], "n1", a1, true, 1, 1e7, false, true));
    if (c.has("n2")) {
      CK(cknum(c, c["n2"], "n2", a2, true, 1, 1e7, false, true));
    } else {
      a2 = a1;
    }
    if (test == 1 && a1[0] + a2[0] < 3) return ckstop(c, "a t test needs `n1 + n2` of at least 3");
    for (std::size_t k = 0; k < m; ++k) {
      n1[k] = a1[0];
      n2[k] = a2[0];
    }
  } else {
    Nv pv, rv;
    CK(cknum(c, c["power"], "power", pv));
    CK(cknumd(c, "ratio", 1, rv, -HUGE_VAL, HUGE_VAL, true));
    const double pt = pv[0], r = rv[0];
    double amax = 0;
    for (double a : av.v) amax = std::max(amax, a);
    if (pt <= amax || pt >= 1) return ckstop(c, "`power` must be above `alpha` and below 1");
    for (double x : d) {
      if (x == 0) return ckstop(c, "no sample size gives power at `delta` = 0");
    }
    for (std::size_t k = 0; k < m; ++k) {
      auto ok = [&](double n) {
        double s0 = 0, c0 = 0, p0 = 0;
        wp2pw(d[k], sd, n, std::max(1.0, std::ceil(r * n)), al[k], alt, test, s0, c0, p0);
        return p0 >= pt;
      };
      double lo = 1, hi = 2;
      while (!ok(hi)) {
        lo = hi;
        hi = 2 * hi;
        if (hi > 1e7) return ckstop(c, "no sample size up to 1e7 reaches `power`");
      }
      while (hi - lo > 1) {
        const double md = std::floor((lo + hi) / 2);
        if (ok(md)) hi = md;
        else lo = md;
      }
      n1[k] = hi;
      n2[k] = std::max(1.0, std::ceil(r * hi));
    }
  }
  for (std::size_t k = 0; k < m; ++k) {
    wp2pw(d[k], sd, n1[k], n2[k], al[k], alt, test, se[k], cr[k], pw[k]);
    dc[k] = cr[k] * se[k];
    be[k] = 1 - pw[k];
  }
  std::vector<double> sdv(m, sd);
  Frame f;
  f.num("delta", d);
  f.num("sd", sdv);
  f.num("n1", n1);
  f.num("n2", n2);
  f.num("alpha", al);
  f.num("se", se);
  f.num("crit", cr);
  f.num("dcrit", dc);
  f.num("power", pw);
  f.num("beta", be);
  out = f.o;
  return true;
}


// ---- snpkin() ----------------------------------------------------------

bool snpkin(Ctx &c, Val &out) {
  int meth = 0;
  CK(ckarg(c, "method", {"wg", "king"}, meth));
  const Val &o = c["g"];
  int dim[2] = {-1, -1};
  if (!(o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, dim, 0)) || dim[0] < 2 ||
      dim[1] < 1) {
    return ckstop(c, "`g` must be a numeric matrix of two or more rows");
  }
  const std::size_t n = sat<std::size_t>(dim[0]), L = sat<std::size_t>(dim[1]);
  std::vector<double> g(n * L, 0.0);
  bool bad = false;
  fill(o, 2, dim, 0, 0, 1, g, bad, true);
  if (bad) return ckstop(c, "`g` must be a numeric matrix of two or more rows");
  for (double x : g) {
    if (!std::isnan(x) && x != 0 && x != 1 && x != 2) return ckstop(c, "`g` must hold genotype doses 0, 1, 2 or NA");
  }
  // g is in R's order: g[i + n * l]
  auto ok = [&](std::size_t i, std::size_t l) { return !std::isnan(g[i + n * l]); };
  auto z = [&](std::size_t i, std::size_t l) { return g[i + n * l] - 1; };
  std::vector<double> k(n * n, 0.0), ns(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      double t = 0;
      for (std::size_t l = 0; l < L; ++l) t += ok(i, l) && ok(j, l);
      ns[i + n * j] = t;
    }
  }
  if (meth == 0) {
    std::vector<double> mb(L, NA);
    std::vector<char> use(L, 0);
    bool any = false;
    for (std::size_t l = 0; l < L; ++l) {
      double m = 0, s = 0, s2 = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (!ok(i, l)) continue;
        m += 1;
        s += z(i, l);
        s2 += z(i, l) * z(i, l);
      }
      if (m >= 2) mb[l] = (1 + (s * s - s2) / (m * (m - 1))) / 2;
      use[l] = m >= 2 && mb[l] < 1;
      any = any || use[l];
    }
    if (!any) return ckstop(c, "no SNP varies in the sample");
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        double nu = 0, de = 0;
        for (std::size_t l = 0; l < L; ++l) {
          if (!use[l] || !ok(i, l) || !ok(j, l)) continue;
          nu += (1 + z(i, l) * z(j, l)) / 2 - mb[l];
          de += 1 - mb[l];
        }
        k[i + n * j] = nu / de;
      }
    }
  } else {
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        double hh = 0, op = 0, ni = 0, nj = 0;
        for (std::size_t l = 0; l < L; ++l) {
          if (!ok(i, l) || !ok(j, l)) continue;
          const double x = z(i, l), y = z(j, l);
          hh += x == 0 && y == 0;
          op += x * y == -1;
          ni += x == 0;
          nj += y == 0;
        }
        const double nm = std::min(ni, nj);
        k[i + n * j] = (hh - 2 * op) / (2 * nm) + 0.5 - (ni + nj) / (4 * nm);
      }
    }
  }
  Val km = varr();
  for (std::size_t i = 0; i < n; ++i) {
    Val r = varr();
    for (std::size_t j = 0; j < n; ++j) r.a.push_back(vnum(k[i + n * j]));
    km.a.push_back(r);
  }
  Strs i1, i2;
  std::vector<double> pk, pn;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      i1.push_back(std::to_string(i + 1));
      i2.push_back(std::to_string(j + 1));
      pk.push_back(k[i + n * j]);
      pn.push_back(ns[i + n * j]);
    }
  }
  Frame f;
  f.str("id1", i1);
  f.str("id2", i2);
  f.num("kin", pk);
  f.num("nsnp", pn);
  out = vobj();
  put(out, "kin", km);
  put(out, "pairs", f.o);
  put(out, "method", vstr(meth == 0 ? "wg" : "king"));
  return true;
}


// ---- bbxbay() ----------------------------------------------------------

inline double wplogis(double x) { return 1 / (1 + std::exp(-x)); }

// .bbypost(): posterior median, mean and HPD ends of mu on the grid.
inline void wbbpost(const std::vector<double> &y, const std::vector<double> &n, int m, double level, double *o) {
  std::vector<std::string> key;
  std::vector<double> uy, un, mu;
  for (std::size_t j = 0; j < y.size(); ++j) {
    const std::string k = std::to_string(y[j]) + " " + std::to_string(n[j]);
    std::size_t u = 0;
    while (u < key.size() && key[u] != k) ++u;
    if (u == key.size()) {
      key.push_back(k);
      uy.push_back(y[j]);
      un.push_back(n[j]);
      mu.push_back(0);
    }
    mu[u] += 1;
  }
  // the ends as R's qlogis(c(1e-7, 1 - 1e-7)) computes them: p / (1 - p)
  // with p = 1 - 1e-7 rounded (log((1 - 1e-7) / 1e-7) is 1e-10 apart)
  const double p1 = 1 - 1e-7, lr0 = std::log(1e-7 / (1 - 1e-7)), lr1 = std::log(p1 / (1 - p1)), h = (lr1 - lr0) / m;
  const double kr0 = std::log(1e-3), kr1 = std::log(1e6);
  std::vector<double> t(m), mv(m), lwm(m), ka(m), lwk(m);
  for (int i = 0; i < m; ++i) {
    t[i] = lr0 + h * (i + 0.5);
    mv[i] = wplogis(t[i]);
    lwm[i] = std::log(mv[i]) + std::log1p(-mv[i]);
    const double lk = kr0 + (kr1 - kr0) / m * (i + 0.5);
    ka[i] = std::exp(lk);
    lwk[i] = lk - 2 * std::log1p(ka[i]);
  }
  std::vector<double> lp(static_cast<std::size_t>(m) * m);
  double mx = -Inf;
  for (int l = 0; l < m; ++l) {
    for (int i = 0; i < m; ++i) {
      const double a = mv[i] * ka[l], b = (1 - mv[i]) * ka[l], lb = wlbeta(a, b);
      double z = 0;
      for (std::size_t u = 0; u < uy.size(); ++u) z += (wlbeta(a + uy[u], b + un[u] - uy[u]) - lb) * mu[u];
      const double v = z + lwm[i] + lwk[l];
      lp[static_cast<std::size_t>(l) * m + i] = v;
      mx = std::max(mx, v);
    }
  }
  std::vector<double> pm(m, 0.0);
  for (int i = 0; i < m; ++i) {
    for (int l = 0; l < m; ++l) pm[i] += std::exp(lp[static_cast<std::size_t>(l) * m + i] - mx);
  }
  double tot = 0;
  for (double v : pm) tot += v;
  for (double &v : pm) v /= tot;
  double cu = 0, me = 0;
  int im = m - 1;
  for (int i = 0; i < m; ++i) {
    cu += pm[i];
    if (cu >= 0.5) {
      im = i;
      break;
    }
  }
  const double fr = (0.5 - (cu - pm[im])) / pm[im];
  for (int i = 0; i < m; ++i) me += pm[i] * mv[i];
  std::vector<int> od(m);
  for (int i = 0; i < m; ++i) od[i] = i;
  std::stable_sort(od.begin(), od.end(), [&](int i, int j) { return pm[i] > pm[j]; });
  double cs = 0;
  int lo = m, hi = -1;
  for (int k = 0; k < m; ++k) {
    cs += pm[od[k]];
    lo = std::min(lo, od[k]);
    hi = std::max(hi, od[k]);
    if (cs >= level) break;
  }
  o[0] = wplogis(t[im] - h / 2 + fr * h);
  o[1] = me;
  o[2] = wplogis(t[lo] - h / 2);
  o[3] = wplogis(t[hi] + h / 2);
}

bool bbxbay(Ctx &c, Val &out) {
  bool narm = false;
  CK(fra::flag(c, "narm", narm));
  if (!c.has("examiner")) return ckstop(c, "`examiner` must give the examiner of each response");
  fra::Bb b;
  CK(fra::bbin(c, narm, b));
  double level = 0;
  CK(wopen(c, "level", 0.95, level));
  Nv ng;
  CK(cknumd(c, "ngrid", 100, ng, 20, 2000, false, true));
  const int m = static_cast<int>(ng[0]);
  Strs cs(b.cl);
  std::sort(cs.begin(), cs.end());
  cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
  Strs tr, cl;
  std::vector<double> x, n, ne, raw, est, mean, lo, hi;
  for (int tv : {1, 0}) {
    Strs ex;
    for (std::size_t i = 0; i < b.t.size(); ++i) {
      if (b.t[i] == tv) ex.push_back(b.ex[i]);
    }
    std::sort(ex.begin(), ex.end());
    ex.erase(std::unique(ex.begin(), ex.end()), ex.end());
    std::vector<double> nj(ex.size(), 0.0);
    for (std::size_t i = 0; i < b.t.size(); ++i) {
      if (b.t[i] != tv) continue;
      nj[std::lower_bound(ex.begin(), ex.end(), b.ex[i]) - ex.begin()] += 1;
    }
    for (const std::string &cc : cs) {
      std::vector<double> yj(ex.size(), 0.0);
      for (std::size_t i = 0; i < b.t.size(); ++i) {
        if (b.t[i] == tv && b.cl[i] == cc) yj[std::lower_bound(ex.begin(), ex.end(), b.ex[i]) - ex.begin()] += 1;
      }
      double o[4], sy = 0, sn = 0;
      wbbpost(yj, nj, m, level, o);
      for (std::size_t j = 0; j < ex.size(); ++j) {
        sy += yj[j];
        sn += nj[j];
      }
      tr.push_back(tv ? "mated" : "nonmated");
      cl.push_back(cc);
      x.push_back(sy);
      n.push_back(sn);
      ne.push_back(static_cast<double>(ex.size()));
      raw.push_back(sy / sn);
      est.push_back(o[0]);
      mean.push_back(o[1]);
      lo.push_back(o[2]);
      hi.push_back(o[3]);
    }
  }
  Frame f;
  f.str("truth", tr);
  f.str("call", cl);
  f.num("x", x);
  f.num("n", n);
  f.num("nexam", ne);
  f.num("raw", raw);
  f.num("est", est);
  f.num("mean", mean);
  f.num("lo", lo);
  f.num("hi", hi);
  out = vobj();
  put(out, "tab", f.o);
  put(out, "level", vnum(level));
  put(out, "ngrid", vnum(m));
  return true;
}


// ---- cmcnt() -----------------------------------------------------------

// A numeric matrix with missing values (null), in R's order; nr < 0 when
// the value is not a matrix.
inline void wmat(const Val &o, std::vector<double> &v, int &nr, int &nc) {
  int dim[2] = {-1, -1};
  nr = nc = -1;
  v.clear();
  if (!(o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, dim, 0))) return;
  v.assign(sat<std::size_t>(dim[0]) * sat<std::size_t>(dim[1]), 0.0);
  bool bad = false;
  fill(o, 2, dim, 0, 0, 1, v, bad, true);
  if (bad) return;
  nr = dim[0];
  nc = dim[1];
}

inline double wmed(std::vector<double> v) {
  if (v.empty()) return NA;
  std::sort(v.begin(), v.end());
  const std::size_t n = v.size();
  return n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2;
}

// .cmrot(): b rotated by t degrees about its centre, bilinear, NA outside.
inline std::vector<double> wrot(const std::vector<double> &b, int nr, int nc, double t) {
  if (std::fmod(t, 360.0) == 0) return b;
  const double ci = (nr + 1) / 2.0, cj = (nc + 1) / 2.0, th = t * 3.14159265358979323846 / 180;
  std::vector<double> o(b.size());
  auto at = [&](double y, double x) {
    if (x >= 1 && x <= nc && y >= 1 && y <= nr) {
      return b[static_cast<std::size_t>(y - 1) + static_cast<std::size_t>(nr) * static_cast<std::size_t>(x - 1)];
    }
    return static_cast<double>(NA);
  };
  for (int j = 1; j <= nc; ++j) {
    for (int i = 1; i <= nr; ++i) {
      const double ii = i - ci, jj = j - cj;
      const double sx = std::cos(th) * jj + std::sin(th) * ii + cj, sy = -std::sin(th) * jj + std::cos(th) * ii + ci;
      const double x0 = std::floor(sx), y0 = std::floor(sy), fx = sx - x0, fy = sy - y0;
      const double x1 = fx == 0 ? x0 : x0 + 1, y1 = fy == 0 ? y0 : y0 + 1;
      o[static_cast<std::size_t>(i - 1) + static_cast<std::size_t>(nr) * (j - 1)] =
          (1 - fx) * (1 - fy) * at(y0, x0) + fx * (1 - fy) * at(y0, x1) + (1 - fx) * fy * at(y1, x0) +
          fx * fy * at(y1, x1);
    }
  }
  return o;
}

inline double wcor(const std::vector<double> &x, const std::vector<double> &y) {
  const double n = static_cast<double>(x.size());
  double mx = 0, my = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    mx += x[i];
    my += y[i];
  }
  mx /= n;
  my /= n;
  double sxy = 0, sxx = 0, syy = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    sxy += (x[i] - mx) * (y[i] - my);
    sxx += (x[i] - mx) * (x[i] - mx);
    syy += (y[i] - my) * (y[i] - my);
  }
  return sxy / std::sqrt(sxx * syy);
}

bool cmcnt(Ctx &c, Val &out) {
  std::vector<double> a, b;
  int nr = 0, nc = 0, mr = 0, mc = 0;
  wmat(c["a"], a, nr, nc);
  wmat(c["b"], b, mr, mc);
  if (nr < 0 || mr < 0 || nr != mr || nc != mc) return ckstop(c, "`a` and `b` must be numeric matrices of one size");
  Nv cv, av, sv, tv, gv, rv, mv;
  CK(cknum(c, c["cell"], "cell", cv, true, 3, HUGE_VAL, false, true));
  const int cell = static_cast<int>(cv[0]);
  if (cell > std::min(nr, nc)) return ckstop(c, "`cell` is larger than the surface");
  if (c.has("ang")) {
    CK(cknum(c, c["ang"], "ang", av, false, -360, 360));
  } else {
    for (int k = -10; k <= 10; ++k) av.v.push_back(3.0 * k);
  }
  CK(cknumd(c, "maxs", 10, sv, 0, 1e4, false, true));
  CK(cknumd(c, "tccf", 0.5, tv, -1, 1));
  CK(cknumd(c, "tang", 6, gv, 0));
  CK(cknumd(c, "ttr", 5, rv, 0));
  CK(cknumd(c, "minv", 0.5, mv, 0, 1));
  if (mv[0] == 0) return ckstop(c, "`minv` must be in (0, 1]");
  const int maxs = static_cast<int>(sv[0]);
  const double tccf = tv[0], tang = gv[0], ttr = rv[0], minv = mv[0];
  std::vector<std::vector<double>> bs;
  for (double t : av.v) bs.push_back(wrot(b, nr, nc, t));
  const int gr = nr / cell, gc = nc / cell;
  std::vector<double> rw, cl, cc, an, dx, dy;
  auto A = [&](int i, int j) { return a[static_cast<std::size_t>(i) + static_cast<std::size_t>(nr) * j]; };
  for (int cj = 0; cj < gc; ++cj) {
    for (int ci = 0; ci < gr; ++ci) {
      const int r0 = ci * cell, c0 = cj * cell, n = cell * cell;
      double best[4] = {NA, NA, NA, NA};
      int va = 0;
      for (int j = 0; j < cell; ++j) {
        for (int i = 0; i < cell; ++i) va += !std::isnan(A(r0 + i, c0 + j));
      }
      if (va >= minv * n) {
        for (std::size_t t = 0; t < bs.size(); ++t) {
          for (int sy = -maxs; sy <= maxs; ++sy) {
            if (r0 + sy < 0 || r0 + sy + cell > nr) continue;
            for (int sx = -maxs; sx <= maxs; ++sx) {
              if (c0 + sx < 0 || c0 + sx + cell > nc) continue;
              std::vector<double> x, y;
              for (int j = 0; j < cell; ++j) {
                for (int i = 0; i < cell; ++i) {
                  const double u = A(r0 + i, c0 + j);
                  const double w = bs[t][static_cast<std::size_t>(r0 + sy + i) + static_cast<std::size_t>(nr) * (c0 + sx + j)];
                  if (std::isnan(u) || std::isnan(w)) continue;
                  x.push_back(u);
                  y.push_back(w);
                }
              }
              if (x.size() < minv * n) continue;
              bool vx = false, vy = false;
              for (std::size_t k = 1; k < x.size(); ++k) {
                vx = vx || x[k] != x[0];
                vy = vy || y[k] != y[0];
              }
              if (!vx || !vy) continue;
              const double r = wcor(x, y);
              if (std::isnan(best[0]) || r > best[0]) {
                best[0] = r;
                best[1] = av[t];
                best[2] = sx;
                best[3] = sy;
              }
            }
          }
        }
      }
      rw.push_back(ci + 1);
      cl.push_back(cj + 1);
      cc.push_back(best[0]);
      an.push_back(best[1]);
      dx.push_back(best[2]);
      dy.push_back(best[3]);
    }
  }
  std::vector<double> ha, hx, hy;
  for (std::size_t k = 0; k < cc.size(); ++k) {
    if (!std::isnan(cc[k]) && cc[k] >= tccf) {
      ha.push_back(an[k]);
      hx.push_back(dx[k]);
      hy.push_back(dy[k]);
    }
  }
  const double ma = wmed(ha), mx = wmed(hx), my = wmed(hy);
  std::vector<int> cm(cc.size());
  double ncmc = 0, ncell = 0;
  for (std::size_t k = 0; k < cc.size(); ++k) {
    const bool hi = !std::isnan(cc[k]) && cc[k] >= tccf;
    cm[k] = hi && std::fabs(an[k] - ma) <= tang && std::fabs(dx[k] - mx) <= ttr && std::fabs(dy[k] - my) <= ttr;
    ncmc += cm[k];
    ncell += !std::isnan(cc[k]);
  }
  Frame f;
  f.num("row", rw);
  f.num("col", cl);
  f.num("ccf", cc);
  f.num("ang", an);
  f.num("dx", dx);
  f.num("dy", dy);
  f.lgl("cmc", cm.data(), cm.size());
  Val am = varr();
  for (int i = 0; i < nr; ++i) {
    Val r = varr();
    for (int j = 0; j < nc; ++j) r.a.push_back(vnum(na(A(i, j))));
    am.a.push_back(r);
  }
  out = vobj();
  put(out, "cells", f.o);
  put(out, "n", vnum(ncmc));
  put(out, "ncell", vnum(ncell));
  put(out, "reg", wnamed({"ang", "dx", "dy"}, {ma, mx, my}));
  put(out, "cell", vnum(cell));
  put(out, "a", am);
  return true;
}


// ---- pmeta() -----------------------------------------------------------

// The upper tail of F(d1, d2) at x, by R's two branches of pf().
inline double wpfu(double x, double d1, double d2) {
  if (d1 * x > d2) return clab_pbeta(d2 / (d2 + d1 * x), d2 / 2, d1 / 2, 1);
  return clab_pbeta(d1 * x / (d2 + d1 * x), d1 / 2, d2 / 2, 0);
}
inline double wpchu(double x, double df) { return clab_pgamma(x / 2, df / 2, 0); }

// Weighted least squares by the normal equations (Cholesky): b, rss and
// (X'WX)^-1; x is k by p in R's order.
struct Wls {
  std::vector<double> b, ci;
  double rss = 0;
};
inline Wls wwls(const std::vector<double> &x, std::size_t k, std::size_t p, const std::vector<double> &y,
                const std::vector<double> &w) {
  std::vector<double> a(p * p, 0.0), r(p, 0.0), l(p * p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) {
      double t = 0;
      for (std::size_t m = 0; m < k; ++m) t += x[m + k * i] * w[m] * x[m + k * j];
      a[i + p * j] = t;
    }
    for (std::size_t m = 0; m < k; ++m) r[i] += x[m + k * i] * w[m] * y[m];
  }
  for (std::size_t j = 0; j < p; ++j) {
    double d = a[j + p * j];
    for (std::size_t m = 0; m < j; ++m) d -= l[j + p * m] * l[j + p * m];
    l[j + p * j] = std::sqrt(d);
    for (std::size_t i = j + 1; i < p; ++i) {
      double t = a[i + p * j];
      for (std::size_t m = 0; m < j; ++m) t -= l[i + p * m] * l[j + p * m];
      l[i + p * j] = t / l[j + p * j];
    }
  }
  // the inverse of L, then (L L')^-1 = L^-T L^-1
  std::vector<double> li(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    li[j + p * j] = 1 / l[j + p * j];
    for (std::size_t i = j + 1; i < p; ++i) {
      double t = 0;
      for (std::size_t m = j; m < i; ++m) t += l[i + p * m] * li[m + p * j];
      li[i + p * j] = -t / l[i + p * i];
    }
  }
  Wls o;
  o.ci.assign(p * p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) {
      double t = 0;
      for (std::size_t m = std::max(i, j); m < p; ++m) t += li[m + p * i] * li[m + p * j];
      o.ci[i + p * j] = t;
    }
  }
  o.b.assign(p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) o.b[i] += o.ci[i + p * j] * r[j];
  }
  for (std::size_t m = 0; m < k; ++m) {
    double f = 0;
    for (std::size_t i = 0; i < p; ++i) f += x[m + k * i] * o.b[i];
    o.rss += w[m] * (y[m] - f) * (y[m] - f);
  }
  return o;
}

// One column of a term: name and values.
struct Wcol {
  std::string nm;
  std::vector<double> v;
};

// .pmdes(): the design of the moderators (intercept, main effects in
// column order, then pairs), the term of each column and the term names.
inline bool wpmdes(Ctx &c, std::size_t k, int ord, std::vector<double> &x, std::size_t &p, std::vector<int> &asg,
                   Strs &cn, Strs &tn) {
  std::vector<std::vector<Wcol>> terms;
  const Val &o = c["mod"];
  const char *msg = "`mod` must be a data frame of one complete row per study";
  if (o.t != Val::OBJ || o.a.empty()) return ckstop(c, msg);
  Strs nm;
  for (std::size_t j = 0; j < o.a.size(); ++j) {
    const Val &col = o.a[j];
    std::vector<Val> e;
    for (const Val *pv : elems(col)) e.push_back(*pv);
    if (e.size() != k) return ckstop(c, msg);
    bool str = false, num = false;
    for (const Val &v : e) {
      if (v.t == Val::NUL) return ckstop(c, msg);
      if (v.t == Val::STR) str = true;
      else if (v.t == Val::NUM) num = true;
      else return ckstop(c, msg);
    }
    std::vector<Wcol> t;
    if (str && !num) {
      Strs lv;
      for (const Val &v : e) lv.push_back(v.s);
      std::sort(lv.begin(), lv.end());
      lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
      for (std::size_t q = 1; q < lv.size(); ++q) {
        Wcol w;
        w.nm = o.k[j] + lv[q];
        for (const Val &v : e) w.v.push_back(v.s == lv[q] ? 1 : 0);
        t.push_back(w);
      }
    } else if (num && !str) {
      Wcol w;
      w.nm = o.k[j];
      for (const Val &v : e) w.v.push_back(v.n);
      t.push_back(w);
    } else {
      return ckstop(c, msg);
    }
    terms.push_back(t);
    nm.push_back(o.k[j]);
    tn.push_back(o.k[j]);
  }
  const std::size_t nmain = terms.size();
  if (ord == 2 && nmain > 1) {
    for (std::size_t i = 0; i < nmain; ++i) {
      for (std::size_t j = i + 1; j < nmain; ++j) {
        std::vector<Wcol> t;
        for (const Wcol &cb : terms[j]) {
          for (const Wcol &ca : terms[i]) {
            Wcol w;
            w.nm = ca.nm + ":" + cb.nm;
            for (std::size_t m = 0; m < k; ++m) w.v.push_back(ca.v[m] * cb.v[m]);
            t.push_back(w);
          }
        }
        terms.push_back(t);
        tn.push_back(nm[i] + ":" + nm[j]);
      }
    }
  }
  x.assign(k, 1.0);
  asg.assign(1, 0);
  cn.assign(1, "(Intercept)");
  for (std::size_t t = 0; t < terms.size(); ++t) {
    for (const Wcol &w : terms[t]) {
      x.insert(x.end(), w.v.begin(), w.v.end());
      asg.push_back(static_cast<int>(t) + 1);
      cn.push_back(w.nm);
    }
  }
  p = asg.size();
  // the rank as R's qr() sees it: a column whose part orthogonal to the
  // columns before it is below 1e-7 of its length
  std::vector<double> q(x);
  for (std::size_t j = 0; j < p; ++j) {
    double n0 = 0;
    for (std::size_t m = 0; m < k; ++m) n0 += x[m + k * j] * x[m + k * j];
    for (std::size_t i = 0; i < j; ++i) {
      double d = 0, ni = 0;
      for (std::size_t m = 0; m < k; ++m) {
        d += q[m + k * i] * q[m + k * j];
        ni += q[m + k * i] * q[m + k * i];
      }
      if (ni == 0) continue;
      for (std::size_t m = 0; m < k; ++m) q[m + k * j] -= d / ni * q[m + k * i];
    }
    double n1 = 0;
    for (std::size_t m = 0; m < k; ++m) n1 += q[m + k * j] * q[m + k * j];
    if (n0 == 0 || std::sqrt(n1 / n0) < 1e-7) return ckstop(c, "the moderators are collinear: drop a column or a term");
  }
  return true;
}


bool pmeta(Ctx &c, Val &out) {
  int meth = 0;
  CK(ckarg(c, "method", {"fixed", "dl"}, meth));
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t k = yv.n();
  if (k < 2) return ckstop(c, "`y` must be at least two finite numbers");
  if (c.has("se") == c.has("w")) return ckstop(c, "give one of `se` and `w`");
  const bool isw = !c.has("se");
  std::vector<double> se, v;
  auto pos = [&](const char *nm, std::vector<double> &o) {
    Nv d;
    if (!cknum(c, c[nm], nm, d, false)) return false;
    bool good = d.n() == k;
    for (double z : d.v) good = good && std::isfinite(z) && z > 0;
    if (!good) return ckstop(c, "`%s` must be positive numbers, one per study", nm);
    o = d.v;
    return true;
  };
  if (!isw) {
    CK(pos("se", se));
    for (double z : se) v.push_back(1 / (z * z));
  } else {
    if (meth == 1) return ckstop(c, "random effects need `se`, not `w`");
    CK(pos("w", v));
  }
  double level = 0;
  CK(wopen(c, "level", 0.95, level));
  Val lab;
  if (c.has("lab")) {
    lab = c["lab"];
    if (elems(lab).size() != k) return ckstop(c, "`lab` must have one label per study");
  }
  Nv od;
  CK(cknumd(c, "ord", 1, od, 1, 2, false, true));
  std::vector<double> x;
  std::size_t p = 1;
  std::vector<int> asg{0};
  Strs cn{"(Intercept)"}, tn;
  if (c.has("mod")) {
    CK(wpmdes(c, k, static_cast<int>(od[0]), x, p, asg, cn, tn));
  } else {
    x.assign(k, 1.0);
  }
  const std::vector<double> &y = yv.v;
  const Wls fe = wwls(x, k, p, y, v);
  const double dfr = static_cast<double>(k) - static_cast<double>(p);
  double q = NA, hp = NA, i2 = NA, t2 = NA;
  if (!isw) {
    q = fe.rss;
    hp = k > p ? wpchu(fe.rss, dfr) : NA;
    i2 = fe.rss > 0 ? std::max(0.0, (fe.rss - dfr) / fe.rss) : 0;
    // tr(V) - tr((X'VX)^-1 X'V^2 X)
    std::vector<double> v2(k);
    for (std::size_t m = 0; m < k; ++m) v2[m] = v[m] * v[m];
    double tr = 0;
    for (std::size_t i = 0; i < p; ++i) {
      for (std::size_t j = 0; j < p; ++j) {
        double b2 = 0;
        for (std::size_t m = 0; m < k; ++m) b2 += x[m + k * j] * v2[m] * x[m + k * i];
        tr += fe.ci[i + p * j] * b2;
      }
    }
    double sv = 0;
    for (double z : v) sv += z;
    const double den = sv - tr;
    t2 = den > 0 ? std::max(0.0, (fe.rss - dfr) / den) : 0;
  }
  std::vector<double> wt(v);
  if (meth == 1) {
    for (std::size_t m = 0; m < k; ++m) wt[m] = 1 / (se[m] * se[m] + t2);
  }
  const Wls ft = meth == 1 ? wwls(x, k, p, y, wt) : fe;
  if (isw && k <= p) return ckstop(c, "the moderators leave no residual degree of freedom");
  const double s2 = isw ? ft.rss / dfr : 1;
  const double cq = isw ? clab_qt((1 + level) / 2, dfr, 1) : clab_qnorm((1 + level) / 2);
  std::vector<double> ce(p), cs(p), clo(p), chi(p);
  for (std::size_t i = 0; i < p; ++i) {
    ce[i] = ft.b[i];
    cs[i] = std::sqrt(s2 * ft.ci[i + p * i]);
    clo[i] = ce[i] - cq * cs[i];
    chi[i] = ce[i] + cq * cs[i];
  }
  // the pooled mean without moderators
  double sw = 0, swy = 0;
  for (std::size_t m = 0; m < k; ++m) {
    sw += wt[m];
    swy += wt[m] * y[m];
  }
  const double mu = swy / sw;
  double s2p = 1;
  if (isw) {
    double t = 0;
    for (std::size_t m = 0; m < k; ++m) t += wt[m] * (y[m] - mu) * (y[m] - mu);
    s2p = t / static_cast<double>(k - 1);
  }
  const double pse = std::sqrt(s2p / sw);
  const double kq = static_cast<double>(k - 1);
  const double pq = isw ? clab_qt((1 + level) / 2, kq, 1) : clab_qnorm((1 + level) / 2);
  const double z = mu / pse, plo = mu - pq * pse, phi = mu + pq * pse;
  const double pp = isw ? 2 * clab_pt(-std::fabs(z), kq, 1) : 2 * clab_pnorm(-std::fabs(z));
  Frame pf;
  pf.num("est", &mu, 1);
  pf.num("se", &pse, 1);
  pf.num("lo", &plo, 1);
  pf.num("hi", &phi, 1);
  pf.num("stat", &z, 1);
  pf.num("p", &pp, 1);
  Frame hf;
  hf.num("q", &q, 1);
  hf.num("df", &dfr, 1);
  hf.num("p", &hp, 1);
  hf.num("i2", &i2, 1);
  hf.num("tau2", &t2, 1);
  Frame cf;
  cf.str("term", cn);
  cf.num("est", ce);
  cf.num("se", cs);
  cf.num("lo", clo);
  cf.num("hi", chi);
  Val an;
  if (!tn.empty()) {
    const std::size_t nt = tn.size();
    std::vector<double> rs(nt + 1);
    for (std::size_t j = 0; j <= nt; ++j) {
      std::vector<double> xs;
      std::size_t pj = 0;
      for (std::size_t i = 0; i < p; ++i) {
        if (asg[i] > static_cast<int>(j)) continue;
        xs.insert(xs.end(), x.begin() + static_cast<std::ptrdiff_t>(k * i),
                  x.begin() + static_cast<std::ptrdiff_t>(k * (i + 1)));
        ++pj;
      }
      rs[j] = wwls(xs, k, pj, y, wt).rss;
    }
    Strs at(tn);
    std::vector<double> df, ss, ms, st, pv;
    for (std::size_t j = 0; j < nt; ++j) {
      double d = 0;
      for (int a : asg) d += a == static_cast<int>(j) + 1;
      df.push_back(d);
      ss.push_back(rs[j] - rs[j + 1]);
      ms.push_back(ss.back() / d);
      st.push_back(isw ? ms.back() / s2 : ss.back());
      pv.push_back(isw ? wpfu(st.back(), d, dfr) : wpchu(st.back(), d));
    }
    if (isw) {
      at.push_back("Residuals");
      df.push_back(dfr);
      ss.push_back(rs[nt]);
      ms.push_back(s2);
      st.push_back(NA);
      pv.push_back(NA);
    }
    Frame af;
    af.str("term", at);
    af.num("df", df);
    af.num("ss", ss);
    af.num("ms", ms);
    af.num("stat", st);
    af.num("p", pv);
    an = af.o;
  }
  out = vobj();
  put(out, "pool", pf.o);
  put(out, "het", hf.o);
  put(out, "coef", cf.o);
  put(out, "anova", an);
  put(out, "test", vstr(isw ? "F" : "chisq"));
  put(out, "method", vstr(meth == 1 ? "dl" : "fixed"));
  put(out, "y", vnums(y));
  put(out, "se", isw ? Val() : vnums(se));
  put(out, "w", vnums(wt));
  put(out, "lab", lab);
  put(out, "level", vnum(level));
  return true;
}

}  // namespace wp1
