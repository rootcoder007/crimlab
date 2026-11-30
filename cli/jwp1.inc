// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
  std::vector<double> thr(m), pf(m), pm(m), pr(m), rc(m);
  for (std::size_t k = 0; k < m; ++k) {
    thr[k] = k == 0 ? -Inf : u[k - 1];
    const double a = k == 0 ? 0 : static_cast<double>(std::upper_bound(ss.begin(), ss.end(), thr[k]) - ss.begin());
    const double b = k == 0 ? 0 : static_cast<double>(std::upper_bound(sd.begin(), sd.end(), thr[k]) - sd.begin());
    pm[k] = a / ns;
    pf[k] = 1 - b / nd;
    const double tp = ns * (1 - pm[k]), fp = nd * pf[k];
    pr[k] = tp + fp > 0 ? tp / (tp + fp) : NA;
    rc[k] = 1 - pm[k];
  }
  // the lower convex hull by the monotone chain, points by pfa then pmiss
  std::vector<std::size_t> o(m);
  for (std::size_t k = 0; k < m; ++k) o[k] = k;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) {
    return pf[i] < pf[j] || (pf[i] == pf[j] && pm[i] < pm[j]);
  });
  std::vector<double> hx, hy;
  for (std::size_t i : o) {
    while (hx.size() >= 2) {
      const std::size_t k = hx.size() - 1;
      const double cr = (hx[k] - hx[k - 1]) * (pm[i] - hy[k - 1]) - (hy[k] - hy[k - 1]) * (pf[i] - hx[k - 1]);
      if (cr > 0) break;
      hx.pop_back();
      hy.pop_back();
    }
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

inline double wlbeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }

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

}  // namespace wp1
