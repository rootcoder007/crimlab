// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// strsmp(), clssmp(), kalfl(), splfit() and jdgdsp() (R/estb.R) for
// clab_jrun(), with the checks of R/estb.R and R/ckx.R in their order and
// words and the arithmetic in the order R does it: a sum() of R adds in
// long double, as lsum() does here; the draws come from clab_unif(), the
// generator of cunif(). In R a seed left out is drawn from R's generator;
// outside R there is none, so a function that draws needs `seed`.

namespace vr {

// sum() of R: the doubles added in long double.
inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// .eslab(): labels as codes from 0 by their sorted distinct values; n:
// the length they must have (0: any, at least one).
inline bool eslab(Ctx &c, const char *nm, std::size_t n, Lab &L) {
  const Val &o = c[nm];
  const std::size_t k = n ? n : vlen(o);
  if (k == 0) return ckstop(c, "`%s` must be labels (numbers, text or a factor) with no missing values", nm);
  return codes(c, o, nm, k, L);
}

// deparse() of a value refused by .ckarg(), for its message.
inline std::string esdep(const Val &o) {
  auto one1 = [](const Val &e) -> std::string {
    if (e.t == Val::STR) return "\"" + e.s + "\"";
    if (e.t == Val::NUM) return rfmt(e.n);
    if (e.t == Val::BOOL) return e.b ? "TRUE" : "FALSE";
    return "NA";
  };
  if (o.t != Val::ARR) return one1(o);
  if (o.a.size() == 1) return one1(o.a[0]);
  std::string s = "c(";
  for (std::size_t i = 0; i < o.a.size(); ++i) s += (i ? ", " : "") + one1(o.a[i]);
  return s + ")";
}

// .ckarg(): one of the n choices, matched exactly or by a unique prefix;
// left out, the first.
inline bool espick(Ctx &c, const char *nm, const char *const *opt, int n, int &k) {
  k = 0;
  if (!c.has(nm)) return true;
  const Val &o = one(c[nm]);
  if (o.t == Val::STR && !o.s.empty()) {
    int hit = -1, nh = 0;
    for (int j = 0; j < n; ++j) {
      if (o.s == opt[j]) {
        k = j;
        return true;
      }
      if (std::strncmp(opt[j], o.s.c_str(), o.s.size()) == 0) {
        hit = j;
        ++nh;
      }
    }
    if (nh == 1) {
      k = hit;
      return true;
    }
  }
  std::string all;
  for (int j = 0; j < n; ++j) all += std::string(j ? ", \"" : "\"") + opt[j] + "\"";
  return ckstop(c, "`%s` must be one of %s, not %s", nm, all.c_str(), esdep(c[nm]).c_str());
}

// .esper(): numbers per label of lev; pos: above 0.
inline bool esper(Ctx &c, const char *nm, const std::vector<std::string> &lev, bool pos, std::vector<double> &v) {
  CK(perlev(c, c[nm], nm, lev, v));
  for (double x : v) {
    if (pos && x <= 0) return ckstop(c, "`%s` must be positive", nm);
  }
  return true;
}

// The units of each of g groups.
inline std::vector<double> estab(const std::vector<int> &code, std::size_t g) {
  std::vector<double> n(g, 0.0);
  for (int k : code) n[sat<std::size_t>(k)] += 1;
  return n;
}

// .esdraw(): in each group, the k[g] units with the smallest uniform u,
// as rows from 0 in frame order.
inline std::vector<std::size_t> esdraw(const std::vector<int> &code, const std::vector<double> &k, const double *u) {
  const std::size_t n = code.size();
  std::vector<std::size_t> o(n), out;
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) {
    return code[a] < code[b] || (code[a] == code[b] && u[a] < u[b]);
  });
  double pos = 0;
  for (std::size_t q = 0; q < n; ++q) {
    pos = q > 0 && code[o[q]] == code[o[q - 1]] ? pos + 1 : 1;
    if (pos <= k[sat<std::size_t>(code[o[q]])]) out.push_back(o[q]);
  }
  std::sort(out.begin(), out.end());
  return out;
}

// .esalc(): the real allocation of n in proportion to a, between lb and big.
inline std::vector<double> esalc(const std::vector<double> &a, const std::vector<double> &big,
                                 const std::vector<double> &lb, double n) {
  const std::size_t g = a.size();
  std::vector<double> x(g, 0.0);
  std::vector<char> fix(g, 0);
  for (;;) {
    std::vector<double> wf, xf;
    for (std::size_t h = 0; h < g; ++h) {
      if (fix[h]) xf.push_back(x[h]);
      else wf.push_back(a[h]);
    }
    bool bg = !(lsum(wf) > 0);
    if (bg) {
      wf.clear();
      for (std::size_t h = 0; h < g; ++h) {
        if (!fix[h]) wf.push_back(big[h]);
      }
    }
    const double rem = n - lsum(xf), sw = lsum(wf);
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h]) x[h] = rem * (bg ? big[h] : a[h]) / sw;
    }
    bool any = false;
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h] && x[h] > big[h]) {
        x[h] = big[h];
        fix[h] = 1;
        any = true;
      }
    }
    if (any) continue;
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h] && x[h] < lb[h]) {
        x[h] = lb[h];
        fix[h] = 1;
        any = true;
      }
    }
    if (!any) return x;
  }
}

// .esrnd(): the integer parts, the rest to the largest fractional parts.
inline std::vector<double> esrnd(const std::vector<double> &x, const std::vector<double> &big, double n) {
  const std::size_t g = x.size();
  std::vector<double> k(g), fr(g);
  for (std::size_t h = 0; h < g; ++h) k[h] = std::floor(x[h]);
  const double r = n - lsum(k);
  if (r > 0) {
    std::vector<std::size_t> o(g);
    for (std::size_t h = 0; h < g; ++h) {
      fr[h] = k[h] >= big[h] ? -1 : x[h] - k[h];
      o[h] = h;
    }
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return -fr[a] < -fr[b]; });
    for (std::size_t q = 0; q < g && static_cast<double>(q) < r; ++q) k[o[q]] = k[o[q]] + 1;
  }
  return k;
}

bool strsmp(Ctx &c, Val &out) {
  static const char *const al[] = {"prop", "neyman", "optimal", "equal"};
  int alloc = 0;
  CK(espick(c, "alloc", al, 4, alloc));
  Lab s;
  CK(eslab(c, "strata", 0, s));
  Nv q;
  CK(cknum(c, c["n"], "n", q, true, 1, HUGE_VAL, false, true));
  const double n = q[0];
  CK(cknumd(c, "nmin", 2, q, 1, HUGE_VAL, false, true));
  const double nmin = q[0];
  const std::size_t g = s.lev.size(), tot = s.code.size();
  const std::vector<double> big = estab(s.code, g);
  if (n > static_cast<double>(tot)) {
    return ckstop(c, "`n` must be at most %d, the units of the frame", sat<int>(tot));
  }
  std::vector<double> lb(g);
  for (std::size_t h = 0; h < g; ++h) lb[h] = std::fmin(nmin, big[h]);
  if (n < lsum(lb)) return ckstop(c, "`n` must be at least %d: `nmin` in every stratum", sat<int>(lsum(lb)));
  std::vector<double> a(big), sd, cost;
  if (alloc == 3) a.assign(g, 1.0);
  if (alloc == 1 || alloc == 2) {
    if (!c.has("sd")) return ckstop(c, "`sd` is needed for alloc \"%s\"", al[alloc]);
    CK(esper(c, "sd", s.lev, false, sd));
    const bool hc = alloc == 2 && c.has("cost");
    if (hc) CK(esper(c, "cost", s.lev, true, cost));
    for (std::size_t h = 0; h < g; ++h) a[h] = hc ? big[h] * sd[h] / std::sqrt(cost[h]) : big[h] * sd[h];
  }
  unsigned int seed = 0;
  CK(ax::xseed(c, seed));
  const std::vector<double> x = esalc(a, big, lb, n), k = esrnd(x, big, n);
  std::vector<double> u(tot);
  clab_unif(static_cast<double>(seed), sat<int>(tot), u.data());
  const std::vector<std::size_t> row = esdraw(s.code, k, u.data());
  std::vector<double> f(g), w(g), rr, rw, rf;
  std::vector<std::string> rs;
  for (std::size_t h = 0; h < g; ++h) {
    f[h] = k[h] / big[h];
    w[h] = big[h] / k[h];
  }
  for (std::size_t i : row) {
    const std::size_t h = sat<std::size_t>(s.code[i]);
    rr.push_back(static_cast<double>(i) + 1);
    rs.push_back(s.lev[h]);
    rw.push_back(big[h] / k[h]);
    rf.push_back(big[h]);
  }
  Frame fa, fd;
  fa.str("stratum", s.lev);
  fa.num("N", big);
  fa.num("x", x);
  fa.num("n", k);
  fa.num("f", f);
  fa.num("w", w);
  fd.num("row", rr);
  fd.str("stratum", rs);
  fd.num("w", rw);
  fd.num("fpc", rf);
  out = vobj();
  put(out, "alloc", fa.o);
  put(out, "draw", fd.o);
  put(out, "seed", vnum(seed));
  return true;
}

// .esst2(): the second stage, 0 all units, 1 m, 2 frac, into kind and v.
inline bool esst2(Ctx &c, int &kind, double &v) {
  kind = 0;
  if (c.has("m") && c.has("frac")) return ckstop(c, "give `m` or `frac`, not both");
  Nv q;
  if (c.has("m")) {
    CK(cknum(c, c["m"], "m", q, true, 1, HUGE_VAL, false, true));
    kind = 1;
    v = q[0];
  } else if (c.has("frac")) {
    CK(cknum(c, c["frac"], "frac", q, true, 0, 1, true, false));
    kind = 2;
    v = q[0];
  }
  return true;
}

bool clssmp(Ctx &c, Val &out) {
  Lab s;
  CK(eslab(c, "cluster", 0, s));
  const std::size_t ng = s.lev.size(), tot = s.code.size();
  const std::vector<double> big = estab(s.code, ng);
  Nv q;
  CK(cknum(c, c["nclus"], "nclus", q, true, 1, HUGE_VAL, false, true));
  const double nc = q[0];
  if (nc > static_cast<double>(ng)) {
    return ckstop(c, "`nclus` must be at most %d, the clusters of the frame", sat<int>(ng));
  }
  int kind = 0;
  double sv = 0;
  CK(esst2(c, kind, sv));
  static const char *const sz[] = {"equal", "pps"};
  int size = 0;
  CK(espick(c, "size", sz, 2, size));
  std::vector<double> ms(big);
  if (size == 0 && c.has("msize")) return ckstop(c, "`msize` is only for size \"pps\"");
  if (size == 1) {
    if (c.has("msize")) CK(esper(c, "msize", s.lev, true, ms));
    const double t = lsum(ms);
    for (double e : ms) {
      if (nc * e > t) {
        return ckstop(c, "a cluster is larger than the sampling interval: take it with certainty, as a stratum of its own");
      }
    }
  }
  const bool hr = c.has("rho");
  double rho = NA;
  if (hr) {
    CK(cknum(c, c["rho"], "rho", q, true, 0, 1, false, false));
    rho = q[0];
  }
  unsigned int seed = 0;
  CK(ax::xseed(c, seed));
  std::vector<double> u(ng + tot);
  clab_unif(static_cast<double>(seed), sat<int>(ng + tot), u.data());
  const std::size_t m = sat<std::size_t>(nc);
  std::vector<std::size_t> sel;
  std::vector<double> p1;
  if (size == 0) {
    std::vector<std::size_t> o(ng);
    for (std::size_t i = 0; i < ng; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return u[a] < u[b]; });
    sel.assign(o.begin(), o.begin() + sat<std::ptrdiff_t>(m));
    std::sort(sel.begin(), sel.end());
    p1.assign(m, nc / static_cast<double>(ng));
  } else {
    const double t = lsum(ms), k = t / nc, r = u[0] * k;
    std::vector<double> cs(ng);
    long double acc = 0;
    for (std::size_t i = 0; i < ng; ++i) {
      acc += ms[i];
      cs[i] = static_cast<double>(acc);
    }
    for (std::size_t j = 0; j < m; ++j) {
      const double pt = r + static_cast<double>(j) * k;
      // a point rounded up to the total would fall past the last cluster
      const std::size_t i =
          std::min(sat<std::size_t>(std::upper_bound(cs.begin(), cs.end(), pt) - cs.begin()), ng - 1);
      sel.push_back(i);
      p1.push_back(nc * ms[i] / t);
    }
  }
  std::vector<double> kk(ng, 0.0), pi1(ng, 0.0), mi;
  for (std::size_t j = 0; j < m; ++j) {
    const double b = big[sel[j]];
    const double v = kind == 1 ? std::fmin(sv, b) : (kind == 2 ? std::ceil(sv * b) : b);
    mi.push_back(v);
    kk[sel[j]] = v;
    pi1[sel[j]] = p1[j];
  }
  const std::vector<std::size_t> row = esdraw(s.code, kk, u.data() + ng);
  std::vector<std::string> cp, rp;
  std::vector<double> cm, c2, rr, r1, r2, rw, rf;
  for (std::size_t j = 0; j < m; ++j) {
    cp.push_back(s.lev[sel[j]]);
    cm.push_back(big[sel[j]]);
    c2.push_back(mi[j] / big[sel[j]]);
  }
  for (std::size_t i : row) {
    const std::size_t h = sat<std::size_t>(s.code[i]);
    const double a = pi1[h], b = kk[h] / big[h];
    rr.push_back(static_cast<double>(i) + 1);
    rp.push_back(s.lev[h]);
    r1.push_back(a);
    r2.push_back(b);
    rw.push_back(1 / (a * b));
    rf.push_back(size == 0 ? static_cast<double>(ng) : NA);
  }
  Frame fc, fd, fe;
  fc.str("psu", cp);
  fc.num("M", cm);
  fc.num("pi1", p1);
  fc.num("m", mi);
  fc.num("pi2", c2);
  fd.num("row", rr);
  fd.str("psu", rp);
  fd.num("pi1", r1);
  fd.num("pi2", r2);
  fd.num("w", rw);
  fd.num("fpc", rf);
  const double n = lsum(mi), mbar = n / nc, deff = hr ? 1 + (mbar - 1) * rho : NA;
  fe.num("clusters", {nc});
  fe.num("n", {n});
  fe.num("mbar", {mbar});
  fe.num("rho", {rho});
  fe.num("deff", {deff});
  fe.num("neff", {hr ? n / deff : NA});
  fe.num("df", {nc - 1});
  out = vobj();
  put(out, "clus", fc.o);
  put(out, "draw", fd.o);
  put(out, "des", fe.o);
  put(out, "seed", vnum(seed));
  return true;
}

// The filter of kalfl(): a, the predicted states (a1, a2, p11, p12, p22)
// of times 1 to n + 1; fl, per time (v, f, f1, f2, q11, q12, q22); the
// log-likelihood and the concentrated one; w, the diffuse elements of the
// AIC. p0 NA: the exact diffuse filter, esxf().
struct Esk {
  std::vector<double> a, fl;
  double ll = 0, s2 = 0, llc = 0;
  int w = 0;
};

constexpr double estpi = 2 * 3.141592653589793;

inline Esk esxf(const std::vector<double> &y, const double *v, bool tr);

inline Esk eskf(const std::vector<double> &y, const double *v, double y1, double p0, bool tr) {
  if (std::isnan(p0)) return esxf(y, v, tr);
  const std::size_t n = y.size();
  Esk k;
  k.a.assign((n + 1) * 5, 0.0);
  k.fl.assign(n * 7, 0.0);
  k.a[0] = y1;
  k.a[2] = p0;
  k.a[4] = tr ? p0 : 0;
  const int d = tr ? 2 : 1;
  int seen = 0, m = 0;
  double ll = 0, sv = 0, sf = 0;
  for (std::size_t t = 0; t < n; ++t) {
    const double *s = &k.a[t * 5];
    const double a1 = s[0], a2 = s[1], p11 = s[2], p12 = s[3], p22 = s[4];
    const double f = p11 + v[0];
    double e = NA, q[5] = {a1, a2, p11, p12, p22};
    if (!std::isnan(y[t])) {
      e = y[t] - a1;
      const double k1 = p11 / f, k2 = p12 / f, g = v[0] / f;
      q[0] = a1 + k1 * e;
      q[1] = a2 + k2 * e;
      q[2] = p11 * g;
      q[3] = p12 * g;
      q[4] = p22 - k2 * p12;
    }
    double *r = &k.fl[t * 7];
    r[0] = e;
    r[1] = f;
    for (int j = 0; j < 5; ++j) r[2 + j] = q[j];
    double *nx = &k.a[(t + 1) * 5];
    nx[0] = q[0] + q[1];
    nx[1] = q[1];
    nx[2] = q[2] + q[3] + q[3] + q[4] + v[1];
    nx[3] = q[3] + q[4];
    nx[4] = q[4] + v[2];
    if (std::isnan(y[t])) continue;
    if (++seen <= d) continue;
    ++m;
    ll = ll + (std::log(estpi) + std::log(f) + e * e / f);
    sv = sv + e * e / f;
    sf = sf + std::log(f);
  }
  k.ll = -0.5 * ll;
  k.s2 = sv / m;
  k.llc = -0.5 * (m * (std::log(estpi) + 1 + std::log(k.s2)) + sf);
  return k;
}

// .esllc(): the concentrated log-likelihood at log10 ratios x, and s2.
inline double esllc(const double *x, const std::vector<double> &y, bool tr, double y1, double p0, double &s2) {
  const double v[3] = {1, std::pow(10.0, x[0]), tr ? std::pow(10.0, x[1]) : 0};
  const Esk k = eskf(y, v, y1, p0, tr);
  s2 = k.s2;
  return k.llc;
}

// .esml(): the grid, then the compass search.
inline void esml(const std::vector<double> &y, bool tr, double y1, double p0, double *v) {
  const int np = tr ? 2 : 1;
  double x[2] = {-6, -6}, fb = -HUGE_VAL, s2 = 0;
  for (int i = 0; i < (tr ? 361 : 19); ++i) {
    const double pt[2] = {-6 + (tr ? i / 19 : i) * 0.5, -6 + (i % 19) * 0.5};
    const double fc = esllc(pt, y, tr, y1, p0, s2);
    if (fc > fb) {
      x[0] = pt[0];
      x[1] = pt[1];
      fb = fc;
    }
  }
  double step = 0.25;
  while (step >= 1e-7) {
    bool moved = false;
    for (int j = 0; j < np; ++j) {
      for (double sg : {1.0, -1.0}) {
        double c1[2] = {x[0], x[1]};
        c1[j] = std::fmin(3, std::fmax(-6, x[j] + sg * step));
        if (c1[j] == x[j]) continue;
        const double fc = esllc(c1, y, tr, y1, p0, s2);
        if (fc > fb) {
          x[0] = c1[0];
          x[1] = c1[1];
          fb = fc;
          moved = true;
        }
      }
    }
    if (!moved) step = step / 2;
  }
  esllc(x, y, tr, y1, p0, s2);
  v[0] = s2;
  v[1] = s2 * std::pow(10.0, x[0]);
  v[2] = tr ? s2 * std::pow(10.0, x[1]) : 0;
}

// .ebmm(), .ebtt(), .ebmv() and .ebq3(): 2 x 2 matrices as (m11, m21,
// m12, m22).
using Es2 = std::array<double, 4>;
using Esv = std::array<double, 2>;
inline Es2 esmm(const Es2 &a, const Es2 &b) {
  return {a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1], a[0] * b[2] + a[2] * b[3],
          a[1] * b[2] + a[3] * b[3]};
}
inline Es2 estt(const Es2 &a) { return {a[0], a[2], a[1], a[3]}; }
inline Esv esmv(const Es2 &a, const Esv &x) { return {a[0] * x[0] + a[2] * x[1], a[1] * x[0] + a[3] * x[1]}; }
inline Es2 esq3(const Es2 &a, const Es2 &b, const Es2 &c) { return esmm(estt(a), esmm(b, c)); }
inline Es2 esadd(const Es2 &a, const Es2 &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]}; }
inline Es2 essub(const Es2 &a, const Es2 &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]}; }
inline Esv esadd(const Esv &a, const Esv &b) { return {a[0] + b[0], a[1] + b[1]}; }

// .ebdf(): one time of the exact diffuse filter.
struct Esd {
  Esv a;
  Es2 ps, pd, l0, l1;
  double e = 0, w = 0, f1 = 0, f2 = 0;
};

inline std::vector<Esd> esdf(const std::vector<double> &y, const double *v, bool tr) {
  const Es2 tm = {1, 0, 1, 1}, q = {v[1], 0, 0, v[2]}, z4 = {0, 0, 0, 0};
  Esv a = {0, 0};
  Es2 pd = {1, 0, 0, tr ? 1.0 : 0.0}, ps = z4;
  const int d = tr ? 2 : 1;
  int seen = 0;
  std::vector<Esd> out(y.size());
  for (std::size_t t = 0; t < y.size(); ++t) {
    Esd &s = out[t];
    s.a = a;
    s.ps = ps;
    s.pd = pd;
    s.l0 = tm;
    s.l1 = z4;
    Esv k0 = {0, 0};
    if (!std::isnan(y[t])) {
      s.e = y[t] - a[0];
      if (seen < d) {
        s.f1 = 1 / pd[0];
        s.f2 = -(ps[0] + v[0]) * s.f1 * s.f1;
        k0 = {(pd[0] + pd[1]) * s.f1, pd[1] * s.f1};
        const Esv u = {ps[0] * s.f1 + pd[0] * s.f2, ps[1] * s.f1 + pd[1] * s.f2};
        s.l1 = {-(u[0] + u[1]), -u[1], 0, 0};
        ++seen;
      } else {
        s.w = 1 / (ps[0] + v[0]);
        k0 = {(ps[0] + ps[1]) * s.w, ps[1] * s.w};
      }
      s.l0 = {1 - k0[0], -k0[1], 1, 1};
    }
    a = {a[0] + a[1] + k0[0] * s.e, a[1] + k0[1] * s.e};
    const Es2 tp = esmm(tm, pd);
    ps = esadd(esadd(esmm(tp, estt(s.l1)), esmm(esmm(tm, ps), estt(s.l0))), q);
    pd = seen >= d ? z4 : esmm(tp, estt(s.l0));
  }
  return out;
}

// .ebxf1(): one time of the exact diffuse filter, the row of eskf() with
// NA where it is not defined.
inline void esxf1(const Esd &s, double yt, const double *v, bool dif, bool done, double *r) {
  const Esv &a = s.a;
  const Es2 &ps = s.ps;
  double q[5] = {a[0], a[1], ps[0], ps[1], ps[3]};
  if (!std::isnan(yt)) {
    // P_* + c2 M M' - g M_*' - M_* g' (see .ebxf1())
    const Esv ms = {ps[0], ps[1]};
    Esv mi = ms, g;
    double c2;
    if (dif) {
      mi = {s.pd[0], s.pd[1]};
      g = {mi[0] * s.f1, mi[1] * s.f1};
      c2 = -s.f2;
    } else {
      g = {ms[0] * s.w, ms[1] * s.w};
      c2 = s.w;
    }
    q[0] = a[0] + g[0] * s.e;
    q[1] = a[1] + g[1] * s.e;
    q[2] = ps[0] + c2 * mi[0] * mi[0] - 2 * g[0] * ms[0];
    q[3] = ps[1] + c2 * mi[0] * mi[1] - g[0] * ms[1] - g[1] * ms[0];
    q[4] = ps[3] + c2 * mi[1] * mi[1] - 2 * g[1] * ms[1];
  }
  r[0] = dif || std::isnan(yt) ? NA : s.e;
  r[1] = dif ? NA : ps[0] + v[0];
  // the level is fixed at an observed time; the slope only after d
  if (!done && std::isnan(yt)) q[0] = q[2] = NA;
  if (!done) q[1] = q[4] = NA;
  for (int j = 0; j < 5; ++j) r[2 + j] = q[j];
}

// .ebxf(): the filter of eskf() from the exact diffuse start, with the
// diffuse log-likelihood.
inline Esk esxf(const std::vector<double> &y, const double *v, bool tr) {
  const std::vector<Esd> st = esdf(y, v, tr);
  const std::size_t n = y.size();
  Esk k;
  k.a.assign((n + 1) * 5, NA);
  k.fl.assign(n * 7, NA);
  const int d = tr ? 2 : 1;
  int seen = 0, m = 0;
  double ld = 0, ll = 0, sv = 0, sf = 0;
  for (std::size_t t = 0; t < n; ++t) {
    const Esd &s = st[t];
    const bool dif = seen < d, ob = !std::isnan(y[t]);
    seen += ob;
    double *r = &k.fl[t * 7];
    esxf1(s, y[t], v, dif, seen >= d, r);
    if (!dif) {
      double *at = &k.a[t * 5];
      at[0] = s.a[0];
      at[1] = s.a[1];
      at[2] = s.ps[0];
      at[3] = s.ps[1];
      at[4] = s.ps[3];
    }
    if (!ob) continue;
    if (dif) {
      ld = ld + (std::log(estpi) + std::log(s.pd[0]));
      continue;
    }
    ++m;
    const double e2 = r[0] * r[0] / r[1];
    ll = ll + (std::log(estpi) + std::log(r[1]) + e2);
    sv = sv + e2;
    sf = sf + std::log(r[1]);
  }
  const double *q = &k.fl[(n - 1) * 7 + 2];
  double *nx = &k.a[n * 5];
  nx[0] = q[0] + q[1];
  nx[1] = q[1];
  nx[2] = q[2] + q[3] + q[3] + q[4] + v[1];
  nx[3] = q[3] + q[4];
  nx[4] = q[4] + v[2];
  k.s2 = sv / m;
  k.ll = -0.5 * (ld + ll);
  k.llc = -0.5 * (ld + m * (std::log(estpi) + 1 + std::log(k.s2)) + sf);
  k.w = d;
  return k;
}

// .ebkfs(): the smoothed states and variances, per time (level, its
// variance, slope, its variance).
inline std::vector<double> eskfs(const std::vector<double> &y, const double *v, bool tr) {
  const std::vector<Esd> st = esdf(y, v, tr);
  const std::size_t n = y.size();
  Esv r0 = {0, 0}, r1 = {0, 0};
  Es2 n0 = {0, 0, 0, 0}, n1 = n0, n2 = n0;
  std::vector<double> sm(n * 4);
  for (std::size_t t = n; t-- > 0;) {
    const Esd &s = st[t];
    const Es2 &l0 = s.l0, &l1 = s.l1;
    r1 = esadd(esadd(Esv{s.e * s.f1, 0}, esmv(estt(l0), r1)), esmv(estt(l1), r0));
    r0 = esadd(Esv{s.e * s.w, 0}, esmv(estt(l0), r0));
    n2 = esadd(esadd(esadd(esadd(Es2{s.f2, 0, 0, 0}, esq3(l0, n2, l0)), esq3(l0, n1, l1)), esq3(l1, estt(n1), l0)),
               esq3(l1, n0, l1));
    n1 = esadd(esadd(Es2{s.f1, 0, 0, 0}, esq3(l0, n1, l0)), esq3(l1, n0, l0));
    n0 = esadd(Es2{s.w, 0, 0, 0}, esq3(l0, n0, l0));
    const Esv m = esadd(esadd(s.a, esmv(s.ps, r0)), esmv(s.pd, r1));
    const Es2 c1 = esmm(s.pd, esmm(n1, s.ps));
    const Es2 vv = essub(essub(essub(essub(s.ps, esmm(s.ps, esmm(n0, s.ps))), estt(c1)), c1), esmm(s.pd, esmm(n2, s.pd)));
    sm[t * 4] = m[0];
    sm[t * 4 + 1] = vv[0];
    sm[t * 4 + 2] = m[1];
    sm[t * 4 + 3] = vv[3];
  }
  return sm;
}

bool kalfl(Ctx &c, Val &out) {
  static const char *const md[] = {"level", "trend"}, *const ini[] = {"exact", "approx"};
  int mo = 0, in = 0;
  CK(espick(c, "model", md, 2, mo));
  CK(espick(c, "init", ini, 2, in));
  const bool tr = mo == 1;
  std::vector<double> y;
  CK(adnum(c, "y", y));
  for (double &e : y) {
    if (std::isinf(e)) return ckstop(c, "`y` must have no infinite value");
    if (std::isnan(e)) e = NA;
  }
  if (y.size() < 3) return ckstop(c, "`y` must have at least 3 values");
  std::vector<double> ok;
  for (double e : y) {
    if (!std::isnan(e)) ok.push_back(e);
  }
  const int need = tr ? 4 : 3;
  if (ok.size() < sat<std::size_t>(need)) {
    return ckstop(c, "`y` must have at least %d values that are not missing", need);
  }
  // squares of the series and its variances under- or overflow beyond this
  double mx = 0;
  for (double e : ok) mx = std::max(mx, std::fabs(e));
  if (mx > 0 && (mx < 1e-60 || mx > 1e60)) {
    return ckstop(c, "`y` must have its largest absolute value between 1e-60 and 1e60: rescale it");
  }
  double v[3] = {0, 0, 0};
  const bool ml = !c.has("var");
  if (!ml) {
    Dv d;
    const std::size_t k = tr ? 3 : 2;
    bool good = readd(c["var"], d) == NUM && d.n() == k;
    for (std::size_t i = 0; good && i < k; ++i) good = std::isfinite(d[i]) && d[i] >= 0;
    if (!good || !(d[0] > 0)) return ckstop(c, "`var` must be %d numbers from 0, the first above 0", sat<int>(k));
    for (std::size_t i = 0; i < k; ++i) v[i] = d[i];
  }
  Nv q;
  CK(cknumd(c, "h", 12, q, 0, 1e5, false, true));
  const std::size_t h = sat<std::size_t>(q[0]);
  const double level = c.has("level") ? val1(c["level"]) : 0.95;
  if (!(level > 0 && level < 1)) return ckstop(c, "`level` must be one number in (0, 1)");
  // all innovations 0: the likelihood grows without bound as eps goes to 0
  if (ml && std::all_of(ok.begin(), ok.end(), [&](double e) { return e == ok[0]; })) {
    return ckstop(c, "`y` must not be constant when `var` is estimated");
  }
  // .ebline(): the values that are not missing exactly on a line
  if (ml && tr) {
    std::vector<double> ix;
    for (std::size_t t = 0; t < y.size(); ++t) {
      if (!std::isnan(y[t])) ix.push_back(static_cast<double>(t) + 1);
    }
    bool line = true;
    for (std::size_t j = 0; line && j < ok.size(); ++j) {
      line = (ok[j] - ok[0]) * (ix[1] - ix[0]) == (ok[1] - ok[0]) * (ix[j] - ix[0]);
    }
    if (line) return ckstop(c, "`y` must not lie on a straight line when `var` is estimated for the trend model");
  }
  const double mu = lsum(ok) / static_cast<double>(ok.size());
  std::vector<double> dv;
  for (double e : ok) dv.push_back((e - mu) * (e - mu));
  const double s2 = lsum(dv) / (static_cast<double>(ok.size()) - 1), p0 = in == 1 ? 1e6 * (s2 > 0 ? s2 : 1) : NA;
  if (ml) esml(y, tr, ok[0], p0, v);
  const Esk k = eskf(y, v, ok[0], p0, tr);
  const std::size_t n = y.size();
  const std::vector<double> sm = eskfs(y, v, tr);
  auto rt = [](double x) { return std::isnan(x) ? NA : std::sqrt(std::fmax(x, 0.0)); };
  std::vector<double> tt, pr, ps, rs, fi, fs, so, ss, sl, sls, ssl, ssls;
  for (std::size_t t = 0; t < n; ++t) {
    const double *fl = &k.fl[t * 7];
    tt.push_back(static_cast<double>(t) + 1);
    pr.push_back(k.a[t * 5]);
    ps.push_back(std::isnan(fl[1]) ? NA : std::sqrt(fl[1]));
    rs.push_back(std::isnan(fl[0]) ? NA : fl[0] / std::sqrt(fl[1]));
    fi.push_back(fl[2]);
    fs.push_back(rt(fl[4]));
    so.push_back(sm[t * 4]);
    ss.push_back(rt(sm[t * 4 + 1]));
    sl.push_back(fl[3]);
    sls.push_back(rt(fl[6]));
    ssl.push_back(sm[t * 4 + 2]);
    ssls.push_back(rt(sm[t * 4 + 3]));
  }
  Frame fst;
  fst.num("t", tt);
  fst.num("y", y);
  fst.num("pred", pr);
  fst.num("predse", ps);
  fst.num("resid", rs);
  fst.num("filt", fi);
  fst.num("fse", fs);
  fst.num("smo", so);
  fst.num("sse", ss);
  if (tr) {
    fst.num("slope", sl);
    fst.num("slse", sls);
    fst.num("sslope", ssl);
    fst.num("ssse", ssls);
  }
  // the forecasts
  const double z = clab_qnorm(1 - (1 - level) / 2);
  double st[5];
  for (int j = 0; j < 5; ++j) st[j] = k.a[n * 5 + j];
  std::vector<double> hh, fv, se, lo, hi;
  for (std::size_t j = 0; j < h; ++j) {
    const double m = st[0], s = std::sqrt(st[2] + v[0]);
    hh.push_back(static_cast<double>(j) + 1);
    fv.push_back(m);
    se.push_back(s);
    lo.push_back(m - z * s);
    hi.push_back(m + z * s);
    const double a1 = st[0] + st[1], p11 = st[2] + st[3] + st[3] + st[4] + v[1], p12 = st[3] + st[4];
    st[0] = a1;
    st[2] = p11;
    st[3] = p12;
    st[4] = st[4] + v[2];
  }
  Frame ff;
  ff.num("h", hh);
  ff.num("fc", fv);
  ff.num("se", se);
  ff.num("lo", lo);
  ff.num("hi", hi);
  const std::vector<std::string> pn = tr ? std::vector<std::string>{"eps", "eta", "zeta"}
                                         : std::vector<std::string>{"eps", "eta"};
  out = vobj();
  put(out, "states", fst.o);
  put(out, "fc", ff.o);
  put(out, "par", nvec(pn, v));
  put(out, "loglik", vnum(k.ll));
  put(out, "aic", vnum(-2 * k.ll + 2 * static_cast<double>(pn.size() + sat<std::size_t>(k.w))));
  put(out, "ml", vbool(ml));
  put(out, "model", vstr(md[mo]));
  return true;
}

// The splines. A matrix is column-major, nr x nc.
struct Esm {
  std::vector<double> v;
  std::size_t nr = 0, nc = 0;
  double &at(std::size_t i, std::size_t j) { return v[j * nr + i]; }
  double at(std::size_t i, std::size_t j) const { return v[j * nr + i]; }
};
inline Esm esmat(std::size_t nr, std::size_t nc) {
  Esm m;
  m.nr = nr;
  m.nc = nc;
  m.v.assign(nr * nc, 0.0);
  return m;
}

// .esbsp(): the cubic B-splines on nseg equal segments of [lo, hi] at x.
inline Esm esbsp(const std::vector<double> &x, double lo, double hi, int nseg) {
  const double dx = (hi - lo) / nseg;
  const std::size_t nk = sat<std::size_t>(nseg) + 7, nb = nk - 1, n = x.size();
  std::vector<double> tk(nk);
  for (std::size_t j = 0; j < nk; ++j) tk[j] = lo + (static_cast<double>(j) + 1 - 4) * dx;
  Esm b = esmat(n, nb);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t iv = sat<std::size_t>(std::upper_bound(tk.begin(), tk.end(), x[i]) - tk.begin());
    if (iv >= 1 && iv <= nb) b.at(i, iv - 1) = 1;
  }
  for (std::size_t d = 1; d <= 3; ++d) {
    for (std::size_t j = 0; j + d < nb; ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        b.at(i, j) = (x[i] - tk[j]) / (tk[j + d] - tk[j]) * b.at(i, j) +
                     (tk[j + d + 1] - x[i]) / (tk[j + d + 1] - tk[j + 1]) * b.at(i, j + 1);
      }
    }
  }
  b.nc = sat<std::size_t>(nseg) + 3;
  b.v.resize(n * b.nc);
  return b;
}

// .esbas(): the design matrix, the penalty (empty for "ns") and the knots.
struct Esb {
  Esm x, pen;
  std::vector<double> knots;
  double lo = 0, hi = 0;
  int nseg = 0;
  bool ps = false;
};
inline Esm esns(const std::vector<double> &x, const std::vector<double> &t) {
  int nc = 0;
  const std::vector<double> r = ax::rcs(x, t, nc);
  Esm m = esmat(x.size(), sat<std::size_t>(nc) + 1);
  for (std::size_t i = 0; i < x.size(); ++i) m.v[i] = 1;
  std::copy(r.begin(), r.end(), m.v.begin() + sat<std::ptrdiff_t>(x.size()));
  return m;
}
inline bool esbas(Ctx &c, const std::vector<double> &x, bool ps, Esb &b) {
  const std::size_t n = x.size();
  Nv q;
  b.ps = ps;
  if (!ps) {
    CK(cknumd(c, "k", 5, q, 3, 7, false, true));
    const int k = sat<int>(q[0]);
    if (static_cast<double>(n) <= k) return ckstop(c, "there must be more than %d points for this basis", k);
    static const double pr[5][7] = {{0.1, 0.5, 0.9},
                                    {0.05, 0.35, 0.65, 0.95},
                                    {0.05, 0.275, 0.5, 0.725, 0.95},
                                    {0.05, 0.23, 0.41, 0.59, 0.77, 0.95},
                                    {0.025, 0.1833, 0.3417, 0.5, 0.6583, 0.8167, 0.975}};
    b.knots = ax::aqnt(x, std::vector<double>(pr[k - 3], pr[k - 3] + k));
    for (int j = 1; j < k; ++j) {
      if (b.knots[sat<std::size_t>(j)] == b.knots[sat<std::size_t>(j - 1)]) {
        return ckstop(c, "`x` has too few distinct values for %d knots", k);
      }
    }
    b.x = esns(x, b.knots);
    return true;
  }
  CK(cknumd(c, "nseg", 20, q, 1, 100, false, true));
  b.nseg = sat<int>(q[0]);
  if (static_cast<double>(n) <= b.nseg + 3) {
    return ckstop(c, "there must be more than %d points for this basis", b.nseg + 3);
  }
  b.lo = *std::min_element(x.begin(), x.end());
  b.hi = *std::max_element(x.begin(), x.end());
  if (b.lo == b.hi) return ckstop(c, "`x` must not be constant");
  b.x = esbsp(x, b.lo, b.hi, b.nseg);
  const std::size_t p = sat<std::size_t>(b.nseg) + 3;
  b.pen = esmat(p, p);
  for (std::size_t r = 0; r + 2 < p; ++r) {
    const double dr[3] = {1, -2, 1};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) b.pen.at(r + sat<std::size_t>(i), r + sat<std::size_t>(j)) += dr[i] * dr[j];
    }
  }
  const double dx = (b.hi - b.lo) / b.nseg;
  for (int j = 0; j <= b.nseg; ++j) b.knots.push_back(b.lo + j * dx);
  return true;
}

// .eschol(): the Cholesky factor, passing over a pivot at or below tol
// times the largest diagonal element.
inline Esm eschol(const Esm &a, double tol, std::vector<char> &keep) {
  const std::size_t p = a.nc;
  Esm l = esmat(p, p);
  keep.assign(p, 0);
  double top = -HUGE_VAL;
  for (std::size_t j = 0; j < p; ++j) top = std::fmax(top, a.at(j, j));
  for (std::size_t j = 0; j < p; ++j) {
    long double s0 = 0;
    for (std::size_t k = 0; k < j; ++k) s0 += l.at(j, k) * l.at(j, k);
    const double s = a.at(j, j) - static_cast<double>(s0);
    if (!(s > tol * top)) continue;
    keep[j] = 1;
    l.at(j, j) = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      long double t = 0;
      for (std::size_t k = 0; k < j; ++k) t += l.at(i, k) * l.at(j, k);
      l.at(i, j) = (a.at(i, j) - static_cast<double>(t)) / l.at(j, j);
    }
  }
  return l;
}

// .esfwd(): z with L z = b, the rows not kept 0.
inline std::vector<double> esfwd(const Esm &l, const std::vector<char> &keep, const std::vector<double> &b) {
  std::vector<double> z(b.size(), 0.0);
  for (std::size_t i = 0; i < b.size(); ++i) {
    if (!keep[i]) continue;
    long double s = 0;
    for (std::size_t k = 0; k < i; ++k) s += l.at(i, k) * z[k];
    z[i] = (b[i] - static_cast<double>(s)) / l.at(i, i);
  }
  return z;
}

// .esxb(): x %*% b by columns.
inline std::vector<double> esxb(const Esm &x, const double *b) {
  std::vector<double> o(x.nr, 0.0);
  for (std::size_t j = 0; j < x.nc; ++j) {
    for (std::size_t i = 0; i < x.nr; ++i) o[i] = o[i] + x.at(i, j) * b[j];
  }
  return o;
}

struct Esf {
  std::vector<double> beta;
  Esm ai;
  double edf = 0, rss = 0, s2 = 0;
};

// .esls(): the penalised least-squares fit at lambda.
inline bool esls(Ctx &c, const Esb &b, const std::vector<double> &y, double lambda, Esf &f) {
  const Esm &x = b.x;
  const std::size_t p = x.nc, n = x.nr;
  Esm xtx = esmat(p, p);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t k = 0; k <= j; ++k) {
      long double s = 0;
      for (std::size_t i = 0; i < n; ++i) s += x.at(i, j) * x.at(i, k);
      xtx.at(j, k) = static_cast<double>(s);
      xtx.at(k, j) = xtx.at(j, k);
    }
  }
  Esm a = xtx;
  if (b.ps) {
    for (std::size_t i = 0; i < p * p; ++i) a.v[i] = xtx.v[i] + lambda * b.pen.v[i];
  }
  std::vector<char> keep;
  const Esm l = eschol(a, 0, keep);
  for (char e : keep) {
    if (!e) {
      return ckstop(c, "the basis is singular at these `x`: use fewer knots or segments, or a `lambda` above 0");
    }
  }
  f.ai = esmat(p, p);
  for (std::size_t col = 0; col < p; ++col) {
    std::vector<double> e(p, 0.0), w(p, 0.0);
    e[col] = 1;
    const std::vector<double> z = esfwd(l, keep, e);
    for (std::size_t i = p; i-- > 0;) {
      long double s = 0;
      for (std::size_t k = i + 1; k < p; ++k) s += l.at(k, i) * w[k];
      w[i] = (z[i] - static_cast<double>(s)) / l.at(i, i);
    }
    for (std::size_t i = 0; i < p; ++i) f.ai.at(i, col) = w[i];
  }
  std::vector<double> xty(p);
  for (std::size_t j = 0; j < p; ++j) {
    long double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += x.at(i, j) * y[i];
    xty[j] = static_cast<double>(s);
  }
  f.beta = esxb(f.ai, xty.data());
  const std::vector<double> fit = esxb(x, f.beta.data());
  long double rs = 0, ed = 0;
  for (std::size_t i = 0; i < n; ++i) rs += (y[i] - fit[i]) * (y[i] - fit[i]);
  for (std::size_t i = 0; i < p * p; ++i) ed += f.ai.v[i] * xtx.v[i];
  f.rss = static_cast<double>(rs);
  f.edf = static_cast<double>(ed);
  f.s2 = f.rss / (static_cast<double>(n) - f.edf);
  return true;
}

// .esci(): the fit, its standard error and interval at the rows of x.
inline Val esci(const Esm &x, const Esf &f, double tq, const std::vector<double> *xs, const std::vector<double> *ys) {
  const std::vector<double> fit = esxb(x, f.beta.data());
  std::vector<double> h(x.nr, 0.0), se(x.nr), lo(x.nr), hi(x.nr);
  for (std::size_t col = 0; col < x.nc; ++col) {
    const std::vector<double> xa = esxb(x, &f.ai.v[col * f.ai.nr]);
    for (std::size_t i = 0; i < x.nr; ++i) h[i] = h[i] + xa[i] * x.at(i, col);
  }
  for (std::size_t i = 0; i < x.nr; ++i) {
    se[i] = std::sqrt(f.s2 * std::fmax(h[i], 0.0));
    lo[i] = fit[i] - tq * se[i];
    hi[i] = fit[i] + tq * se[i];
  }
  Frame fr;
  fr.num("x", *xs);
  if (ys != nullptr) fr.num("y", *ys);
  fr.num("fit", fit);
  fr.num("se", se);
  fr.num("lo", lo);
  fr.num("hi", hi);
  return fr.o;
}

bool splfit(Ctx &c, Val &out) {
  Nv yv, xv, q;
  CK(cknum(c, c["y"], "y", yv, false));
  CK(cknum(c, c["x"], "x", xv, false));
  if (xv.n() != yv.n()) return ckstop(c, "`y` and `x` must have one length");
  static const char *const ty[] = {"ns", "ps"};
  int type = 0;
  CK(espick(c, "type", ty, 2, type));
  Esb b;
  CK(esbas(c, xv.v, type == 1, b));
  double lambda = 0;
  const bool hl = c.has("lambda");
  if (hl) {
    CK(cknum(c, c["lambda"], "lambda", q, true, 0, HUGE_VAL, false, false));
    lambda = q[0];
  }
  const bool hn = c.has("newx");
  Nv nx;
  if (hn) {
    CK(cknum(c, c["newx"], "newx", nx, false));
    for (double e : nx.v) {
      if (type == 1 && (e < b.lo || e > b.hi)) {
        return ckstop(c, "`newx` must lie within the range of `x` for type \"ps\"");
      }
    }
  }
  const double level = c.has("level") ? val1(c["level"]) : 0.95;
  if (!(level > 0 && level < 1)) return ckstop(c, "`level` must be one number in (0, 1)");
  const double n = static_cast<double>(yv.n());
  Val gcv;
  if (type == 0) {
    lambda = 0;
  } else if (!hl) {
    std::vector<double> lam, ed, gv;
    std::size_t best = 0;
    for (int i = 0; i < 49; ++i) {
      lam.push_back(std::pow(10.0, -4 + i * 0.25));
      Esf f;
      CK(esls(c, b, yv.v, lam.back(), f));
      ed.push_back(f.edf);
      gv.push_back(n * f.rss / ((n - f.edf) * (n - f.edf)));
      if (gv.back() < gv[best]) best = sat<std::size_t>(i);
    }
    lambda = lam[best];
    Frame fg;
    fg.num("lambda", lam);
    fg.num("edf", ed);
    fg.num("gcv", gv);
    gcv = fg.o;
  }
  Esf f;
  CK(esls(c, b, yv.v, lambda, f));
  const double tq = clab_qt(1 - (1 - level) / 2, n - f.edf, 1);
  out = vobj();
  put(out, "fit", esci(b.x, f, tq, &xv.v, &yv.v));
  if (hn) {
    const Esm nb = b.ps ? esbsp(nx.v, b.lo, b.hi, b.nseg) : esns(nx.v, b.knots);
    put(out, "pred", esci(nb, f, tq, &nx.v, nullptr));
  } else {
    put(out, "pred", Val());
  }
  put(out, "coef", vnums(f.beta));
  put(out, "edf", vnum(f.edf));
  put(out, "sigma", vnum(std::sqrt(f.s2)));
  put(out, "lambda", vnum(type == 0 ? NA : lambda));
  put(out, "gcv", gcv);
  put(out, "knots", vnums(b.knots));
  put(out, "type", vstr(ty[type]));
  return true;
}

// the warning of a jdgdsp() test with 0 degrees of freedom
const char *const jdg0 =
    "the test has 0 degrees of freedom: no stratum holds two decision makers who made both decisions "
    "(decision makers nested in strata, or a decision constant within each stratum), so q, df and p are not computed.";

// jdgdsp(): the generalised Cochran-Mantel-Haenszel statistic u' V^- u.
inline double esqf(const Esm &l, const std::vector<char> &keep, const std::vector<double> &u) {
  const std::vector<double> z = esfwd(l, keep, u);
  long double s = 0;
  for (double e : z) s += e * e;
  return static_cast<double>(s);
}

// .eshet(): Cochran's heterogeneity statistic of the gaps g of variances vv.
inline Val eshet(const std::vector<double> &g, const std::vector<double> &vv) {
  Frame f;
  const std::size_t k = g.size();
  if (k < 1) {
    for (const char *nm : {"q", "df", "p", "tau2", "pooled"}) f.num(nm, {std::strcmp(nm, "df") ? NA : 0.0});
    return f.o;
  }
  std::vector<double> w, wg, ww;
  for (std::size_t i = 0; i < k; ++i) {
    w.push_back(1 / vv[i]);
    wg.push_back(w[i] * g[i]);
    ww.push_back(w[i] * w[i]);
  }
  const double sw = lsum(w), gb = lsum(wg) / sw;
  std::vector<double> qd;
  for (std::size_t i = 0; i < k; ++i) qd.push_back(w[i] * (g[i] - gb) * (g[i] - gb));
  const double q = lsum(qd), df = static_cast<double>(k) - 1;
  const bool ok = df > 0;
  f.num("q", {ok ? q : NA});
  f.num("df", {df});
  f.num("p", {ok ? clab_pchisq(q, df, 0) : NA});
  f.num("tau2", {ok ? std::fmax(0.0, (q - df) / (sw - lsum(ww) / sw)) : NA});
  f.num("pooled", {gb});
  return f.o;
}

}  // namespace vr
namespace jd2 {
inline void len(const std::vector<int> &dm, const std::vector<double> &rel, const std::vector<int> &cell,
                const std::vector<double> &w, int q, int minj, std::vector<int> &g, int &nbad);
}  // namespace jd2
namespace vr {

bool jdgdsp(Ctx &c, Val &out) {
  Lab j, s, g;
  CK(eslab(c, "judge", 0, j));
  const std::size_t n = j.code.size(), nj = j.lev.size();
  std::vector<int> d;
  CK(bin01(c, c["d"], "d", n, d));
  if (c.has("strata")) {
    CK(eslab(c, "strata", n, s));
  } else {
    s.code.assign(n, 0);
    s.lev = {"all"};
  }
  const bool hg = c.has("grp");
  if (hg) {
    CK(eslab(c, "grp", n, g));
    if (g.lev.size() != 2) return ckstop(c, "`grp` must hold exactly two groups");
  }
  Nv q;
  CK(cknumd(c, "nperm", 0, q, 0, 1e6, false, true));
  const int nperm = sat<int>(q[0]);
  unsigned int seed = 0;
  if (nperm > 0) CK(ax::xseed(c, seed));
  const double level = c.has("level") ? val1(c["level"]) : 0.95;
  if (!(level > 0 && level < 1)) return ckstop(c, "`level` must be one number in (0, 1)");
  const std::size_t ns = s.lev.size();
  Esm nn = esmat(nj, ns), dd = esmat(nj, ns);
  for (std::size_t i = 0; i < n; ++i) {
    nn.at(sat<std::size_t>(j.code[i]), sat<std::size_t>(s.code[i])) += 1;
    if (d[i] == 1) dd.at(sat<std::size_t>(j.code[i]), sat<std::size_t>(s.code[i])) += 1;
  }
  std::vector<double> tn(ns, 0.0), td(ns, 0.0), ps(ns), nr(nj, 0.0), o(nj, 0.0), e(nj), vs(nj);
  for (std::size_t t = 0; t < ns; ++t) {
    for (std::size_t i = 0; i < nj; ++i) {
      tn[t] += nn.at(i, t);
      td[t] += dd.at(i, t);
      nr[i] += nn.at(i, t);
      o[i] += dd.at(i, t);
    }
    ps[t] = td[t] / tn[t];
  }
  for (std::size_t i = 0; i < nj; ++i) {
    long double a = 0, b = 0;
    for (std::size_t t = 0; t < ns; ++t) {
      a += nn.at(i, t) * ps[t];
      b += nn.at(i, t) * ps[t] * (1 - ps[t]);
    }
    e[i] = static_cast<double>(a);
    vs[i] = static_cast<double>(b);
  }
  // the statistic
  Esm v = esmat(nj, nj);
  for (std::size_t t = 0; t < ns; ++t) {
    if (tn[t] < 2 || td[t] == 0 || td[t] == tn[t]) continue;
    const double cs = td[t] * (tn[t] - td[t]) / (tn[t] * tn[t] * (tn[t] - 1));
    for (std::size_t kk = 0; kk < nj; ++kk) {
      for (std::size_t i = 0; i < nj; ++i) {
        const double xi = nn.at(i, t), xk = nn.at(kk, t);
        v.at(i, kk) = v.at(i, kk) + cs * ((i == kk ? tn[t] * xi : 0.0) - xi * xk);
      }
    }
  }
  std::vector<char> keep;
  const Esm l = eschol(v, 1e-10, keep);
  double df = 0;
  for (char k : keep) df += k;
  std::vector<double> u(nj);
  for (std::size_t i = 0; i < nj; ++i) u[i] = o[i] - e[i];
  const double qs = df > 0 ? esqf(l, keep, u) : NA;
  if (df == 0) c.warn.push_back(std::string(c.fn) + ": " + jdg0);
  const double p = df > 0 ? clab_pchisq(qs, df, 0) : NA;
  double pp = NA;
  if (nperm > 0 && df > 0) {
    std::vector<double> each(sat<std::size_t>(nperm)), uu(n);
    clab_unif(static_cast<double>(seed), nperm, each.data());
    std::vector<std::size_t> o0(n), oo(n);
    for (std::size_t i = 0; i < n; ++i) o0[i] = i;
    std::stable_sort(o0.begin(), o0.end(), [&](std::size_t a, std::size_t b) { return s.code[a] < s.code[b]; });
    double hit = 0;
    std::vector<int> dp(n);
    for (int r = 0; r < nperm; ++r) {
      clab_unif(std::floor(each[sat<std::size_t>(r)] * 4503599627370496.0), sat<int>(n), uu.data());
      for (std::size_t i = 0; i < n; ++i) oo[i] = i;
      std::stable_sort(oo.begin(), oo.end(), [&](std::size_t a, std::size_t b) {
        return s.code[a] < s.code[b] || (s.code[a] == s.code[b] && uu[a] < uu[b]);
      });
      for (std::size_t i = 0; i < n; ++i) dp[oo[i]] = d[o0[i]];
      std::vector<double> up(nj, 0.0);
      for (std::size_t i = 0; i < n; ++i) up[sat<std::size_t>(j.code[i])] += dp[i];
      for (std::size_t i = 0; i < nj; ++i) up[i] = up[i] - e[i];
      if (esqf(l, keep, up) >= qs - 1e-9 * (1 + qs)) hit += 1;
    }
    pp = (1 + hit) / (1 + nperm);
  }
  // the judges and the spread
  const double z = clab_qnorm(1 - (1 - level) / 2);
  std::vector<double> rate(nj), lo(nj), hi(nj), ex(nj), eff(nj), vj(nj), se(nj), bb(nj, 1.0), shr(nj), sh(nj), e2(nj);
  for (std::size_t i = 0; i < nj; ++i) {
    const double m = nr[i], r = o[i] / m;
    const double mid = r + z * z / (2 * m), half = z * std::sqrt(r * (1 - r) / m + z * z / (4 * m * m));
    rate[i] = r;
    lo[i] = (mid - half) / (1 + z * z / m);
    hi[i] = (mid + half) / (1 + z * z / m);
    ex[i] = e[i] / m;
    eff[i] = (o[i] - e[i]) / m;
    vj[i] = vs[i] / (m * m);
    se[i] = std::sqrt(vj[i]);
    e2[i] = eff[i] * eff[i];
  }
  const double dn = static_cast<double>(nj), tau2 = std::fmax(0.0, lsum(e2) / dn - lsum(vj) / dn);
  for (std::size_t i = 0; i < nj; ++i) {
    if (vj[i] + tau2 > 0) bb[i] = vj[i] / (vj[i] + tau2);
    sh[i] = (1 - bb[i]) * eff[i];
    shr[i] = e[i] / nr[i] + sh[i];
  }
  Frame fj, ft, fs;
  fj.str("judge", j.lev);
  fj.num("n", nr);
  fj.num("d", o);
  fj.num("rate", rate);
  fj.num("lo", lo);
  fj.num("hi", hi);
  fj.num("exp", ex);
  fj.num("eff", eff);
  fj.num("se", se);
  fj.num("b", bb);
  fj.num("shr", shr);
  ft.num("q", {qs});
  ft.num("df", {df});
  ft.num("p", {p});
  ft.num("pperm", {pp});
  ft.num("nperm", {static_cast<double>(nperm)});
  fs.num("tau2", {tau2});
  fs.num("sdnet", {std::sqrt(tau2)});
  fs.num("sdraw", {std::sqrt(lsum(e2) / dn)});
  fs.num("range", {*std::max_element(eff.begin(), eff.end()) - *std::min_element(eff.begin(), eff.end())});
  fs.num("rangeshr", {*std::max_element(sh.begin(), sh.end()) - *std::min_element(sh.begin(), sh.end())});
  out = vobj();
  put(out, "judges", fj.o);
  put(out, "test", ft.o);
  put(out, "spread", fs.o);
  if (hg) {
    std::vector<double> n1(nj, 0.0), n2(nj, 0.0), x1(nj, 0.0), x2(nj, 0.0), r1(nj), r2(nj), gap(nj), sg(nj), gk, vk;
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t k = sat<std::size_t>(j.code[i]);
      if (g.code[i] == 0) {
        n1[k] += 1;
        x1[k] += d[i];
      } else {
        n2[k] += 1;
        x2[k] += d[i];
      }
    }
    for (std::size_t i = 0; i < nj; ++i) {
      r1[i] = n1[i] == 0 ? NA : x1[i] / n1[i];
      r2[i] = n2[i] == 0 ? NA : x2[i] / n2[i];
      const double vv = std::isnan(r1[i]) || std::isnan(r2[i]) ? NA : r1[i] * (1 - r1[i]) / n1[i] + r2[i] * (1 - r2[i]) / n2[i];
      gap[i] = std::isnan(r1[i]) || std::isnan(r2[i]) ? NA : r2[i] - r1[i];
      sg[i] = std::isnan(vv) ? NA : std::sqrt(vv);
      if (!std::isnan(vv) && vv > 0) {
        gk.push_back(gap[i]);
        vk.push_back(vv);
      }
    }
    Frame fg;
    fg.str("judge", j.lev);
    fg.num("n1", n1);
    fg.num("n2", n2);
    fg.num("r1", r1);
    fg.num("r2", r2);
    fg.num("gap", gap);
    fg.num("se", sg);
    put(out, "gap", fg.o);
    put(out, "gaptest", eshet(gk, vk));
  } else {
    put(out, "gap", Val());
    put(out, "gaptest", Val());
  }
  put(out, "seed", nperm > 0 ? vnum(seed) : Val());
  if (c.has("q")) {
    // .ebleni(): leniency groups by the rule of cntrct() (jd2::len()) with
    // one weight per case and cells of q decision makers at least
    Nv qv;
    CK(cknumd(c, "q", 5, qv, 2, 1e6, false, true));
    const int qq = sat<int>(qv[0]);
    std::vector<int> dm(n), cl(n), gl;
    std::vector<double> rel(n), w1(n, 1.0);
    for (std::size_t i = 0; i < n; ++i) {
      dm[i] = j.code[i] + 1;
      cl[i] = s.code[i] + 1;
      rel[i] = d[i];
    }
    int nbad = 0;
    jd2::len(dm, rel, cl, w1, qq, qq, gl, nbad);
    // one row per stratum and judge, in that order
    std::vector<long long> k(n);
    for (std::size_t i = 0; i < n; ++i) k[i] = static_cast<long long>(s.code[i]) * static_cast<long long>(nj) + j.code[i];
    std::vector<long long> ku(k);
    std::sort(ku.begin(), ku.end());
    ku.erase(std::unique(ku.begin(), ku.end()), ku.end());
    std::vector<double> un(ku.size(), 0.0), ur(ku.size(), 0.0), ug(ku.size(), NA);
    std::vector<std::size_t> m(n);
    for (std::size_t i = 0; i < n; ++i) {
      m[i] = sat<std::size_t>(std::lower_bound(ku.begin(), ku.end(), k[i]) - ku.begin());
      un[m[i]] += 1;
      ur[m[i]] += d[i];
      ug[m[i]] = gl[i] > 0 ? gl[i] : NA;
    }
    std::vector<std::string> us, uj;
    std::vector<double> rt;
    for (std::size_t a = 0; a < ku.size(); ++a) {
      us.push_back(s.lev[sat<std::size_t>(ku[a] / static_cast<long long>(nj))]);
      uj.push_back(j.lev[sat<std::size_t>(ku[a] % static_cast<long long>(nj))]);
      rt.push_back(ur[a] / un[a]);
    }
    Frame fl;
    fl.str("strata", us);
    fl.str("judge", uj);
    fl.num("n", un);
    fl.num("rate", rt);
    fl.num("len", ug);
    put(out, "lgrp", fl.o);
    std::vector<double> lc(n), lgo(n);
    for (std::size_t i = 0; i < n; ++i) {
      lc[i] = gl[i] > 0 ? gl[i] : NA;
      lgo[i] = un[m[i]] > 1 ? (ur[m[i]] - d[i]) / (un[m[i]] - 1) : NA;
    }
    put(out, "len", vnums(lc));
    put(out, "loo", vnums(lgo));
  }
  return true;
}

}  // namespace vr
