// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// coxphr() (R/coxphr.R), cmprk() (R/cmprk.R), rskval() (R/rskval.R) and
// dynprb() (R/dynprb.R) for clab_jrun(): the R code in C++, with its
// checks in its words. A data frame is an object of columns; JSON has no
// factors, so labels are always sorted byte by byte (R sorts the levels
// of a text column with method "radix", which is the same order) and a
// matrix given for `x` has no column names (its columns are x1, x2, ...).
// A warning R gives is the result's "warnings".
// Included after jpnl.inc (Ptab, pnldf, pnltxt, pnlcol, pkey), jsar.inc
// (ckstop, cknum, ckarg) and jx.inc (Frame, vlen, alabs).

namespace ev {

// Ptab, pnldf(), pnltxt(), pnlcol(), pnlty() and pkey() of jpnl.inc
using namespace vr;

using Vd = std::vector<double>;

// any NaN as R's NA
inline double nav(double v) { return std::isnan(v) ? NA : v; }
inline double qn(double p) { return clab_qnorm(p); }
inline double pn(double x) { return clab_pnorm(x); }
inline double pchi(double x, double df) { return std::isnan(x) ? x : clab_pchisq(x, df, 0); }
inline double plg(double x) { return 1 / (1 + std::exp(-x)); }
inline double qlg(double p) { return std::log(p / (1 - p)); }
// log Phi(z), accurate in both tails
inline double lpn(double z) { return z > 0 ? std::log1p(-pn(-z)) : std::log(pn(z)); }
inline double ldn(double z) { return -z * z / 2 - 0.91893853320467274178; }

// the two-sided normal p-value of z; NA and NaN pass through as R gives them
inline double p2(double z) { return std::isnan(z) ? z : 2 * pn(-std::fabs(z)); }

inline double sum(const Vd &x) { return nsum(x.data(), x.size()); }

// .evinv(): the inverse of a symmetric positive definite p by p matrix
// (columns), false when it is not finite or not positive definite.
inline bool spdinv(const Vd &a, int p, Vd &r) {
  for (double v : a) {
    if (!std::isfinite(v)) return false;
  }
  const std::size_t q = sat<std::size_t>(p);
  Vd L(q * q, 0.0), Li(q * q, 0.0);
  for (std::size_t j = 0; j < q; ++j) {
    double s = a[j + j * q];
    for (std::size_t k = 0; k < j; ++k) s -= L[j + k * q] * L[j + k * q];
    if (!(s > 0)) return false;
    const double d = std::sqrt(s);
    L[j + j * q] = d;
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = a[i + j * q];
      for (std::size_t k = 0; k < j; ++k) t -= L[i + k * q] * L[j + k * q];
      L[i + j * q] = t / d;
    }
  }
  for (std::size_t j = 0; j < q; ++j) {
    Li[j + j * q] = 1 / L[j + j * q];
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = 0;
      for (std::size_t k = j; k < i; ++k) t -= L[i + k * q] * Li[k + j * q];
      Li[i + j * q] = t / L[i + i * q];
    }
  }
  r.assign(q * q, 0.0);
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      double t = 0;
      for (std::size_t k = i; k < q; ++k) t += Li[k + i * q] * Li[k + j * q];
      r[i + j * q] = r[j + i * q] = t;
    }
  }
  return true;
}

// v' M v for M p by p.
inline double quad(const Vd &v, const Vd &M) {
  const std::size_t p = v.size();
  double s = 0;
  for (std::size_t i = 0; i < p; ++i) {
    double t = 0;
    for (std::size_t j = 0; j < p; ++j) t += M[i + j * p] * v[j];
    s += v[i] * t;
  }
  return s;
}

// A square matrix (columns) as R's JSON writes it: an array of rows.
inline Val vsq(const Vd &m, std::size_t p) {
  Val o = varr();
  for (std::size_t i = 0; i < p; ++i) {
    Val r = varr();
    for (std::size_t j = 0; j < p; ++j) r.a.push_back(vnum(m[i + j * p]));
    o.a.push_back(r);
  }
  return o;
}

// An unnamed vector: one value is that value.
inline Val vvec(const Vd &x) { return unbox(vnums(x)); }

// A named vector.
inline Val vnmd(const std::vector<std::string> &nm, const Vd &x) {
  Val o = varr();
  for (std::size_t i = 0; i < nm.size(); ++i) put(o, nm[i].c_str(), vnum(x[i]));
  return o;
}

// .evtab(): the sums of w at the positions j (from 0) of J.
inline Vd tab(const std::vector<int> &j, const Vd &w, std::size_t J) {
  Vd r(J, 0.0);
  for (std::size_t i = 0; i < j.size(); ++i) r[sat<std::size_t>(j[i])] += w[i];
  return r;
}

// The sorted distinct values and the position of each value among them.
inline Vd uniq(const Vd &x, std::vector<int> &j) {
  Vd u = x;
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  j.resize(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) j[i] = sat<int>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin());
  return u;
}

// findInterval(x, v): the number of v at most x; left open: below x.
inline int fint(double x, const Vd &v, bool lopen = false) {
  return sat<int>(lopen ? std::lower_bound(v.begin(), v.end(), x) - v.begin()
                        : std::upper_bound(v.begin(), v.end(), x) - v.begin());
}

// .evlev()
inline bool evlev(Ctx &c, double &lv) {
  lv = 0.95;
  if (!c.has("level")) return true;
  lv = val1(c["level"]);
  if (!(std::isfinite(lv) && lv > 0 && lv < 1)) {
    return ckstop(c, "`level` must be one number strictly between 0 and 1");
  }
  return true;
}

// .evnum(): numbers, one per row.
inline bool evnum(Ctx &c, const char *nm, std::size_t n, bool pos, Vd &v, double mn = -HUGE_VAL) {
  Nv d;
  CK(cknum(c, c[nm], nm, d, false, mn, HUGE_VAL, pos));
  if (d.n() != n) return ckstop(c, "`%s` must have one value per row, %d", nm, sat<int>(n));
  v = d.v;
  return true;
}

// .ev01(): 0 and 1, one per row.
inline bool ev01(Ctx &c, const Val &o, const char *nm, std::size_t n, Vd &v) {
  v.clear();
  auto one = [&v](const Val &e) {
    if (e.t == Val::BOOL) v.push_back(e.b ? 1 : 0);
    else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) v.push_back(e.n);
    else return false;
    return true;
  };
  bool ok = o.t != Val::NUL;
  if (o.t == Val::ARR || o.t == Val::OBJ) {
    for (const Val &e : o.a) ok = ok && one(e);
  } else if (ok) {
    ok = one(o);
  }
  if (!ok) return ckstop(c, "`%s` must be 0 or 1 (or FALSE or TRUE), none missing", nm);
  if (v.size() != n) return ckstop(c, "`%s` must have one value per row, %d", nm, sat<int>(n));
  return true;
}

// .eblab(): labels to codes from 0 by their sorted distinct values.
struct Lb {
  std::vector<int> code;
  std::vector<std::string> lev;
};
inline bool eblab(Ctx &c, const Val &o, const char *nm, std::size_t n, Lb &L) {
  if (vlen(o) != n) return ckstop(c, "`%s` must have one label per value, %d", nm, sat<int>(n));
  std::vector<std::string> s;
  if (!alabs(o, s) || s.empty()) {
    return ckstop(c, "`%s` must be labels (numbers, text or a factor) with no missing values", nm);
  }
  L.lev = s;
  std::sort(L.lev.begin(), L.lev.end());
  L.lev.erase(std::unique(L.lev.begin(), L.lev.end()), L.lev.end());
  L.code.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    L.code[i] = sat<int>(std::lower_bound(L.lev.begin(), L.lev.end(), s[i]) - L.lev.begin());
  }
  return true;
}

// ---- cmprk -------------------------------------------------------------

// .crone(): one group.
struct Cr1 {
  Vd tm, nr, dk, F, V;  // dk, F, V: J by nc, columns
  std::size_t J = 0;
};
inline Cr1 crone(const Vd &t, const std::vector<int> &k, std::size_t nc, const Vd &w) {
  Cr1 a;
  std::vector<int> j;
  a.tm = uniq(t, j);
  const std::size_t J = a.tm.size();
  a.J = J;
  const Vd all = tab(j, w, J);
  const double W = sum(w);
  a.nr.assign(J, 0.0);
  double cs = 0;
  for (std::size_t m = 0; m < J; ++m) {
    a.nr[m] = W - cs;
    cs += all[m];
  }
  a.dk.assign(J * nc, 0.0);
  for (std::size_t i = 0; i < t.size(); ++i) {
    if (k[i] > 0) a.dk[sat<std::size_t>(j[i]) + (sat<std::size_t>(k[i]) - 1) * J] += w[i];
  }
  Vd dj(J, 0.0), Sm(J, 1.0), av(J, 0.0);
  for (std::size_t m = 0; m < J; ++m) {
    for (std::size_t q = 0; q < nc; ++q) dj[m] += a.dk[m + q * J];
  }
  double S = 1;
  for (std::size_t m = 0; m < J; ++m) {
    Sm[m] = S;
    S *= 1 - dj[m] / a.nr[m];
    av[m] = a.nr[m] > dj[m] ? dj[m] / (a.nr[m] * (a.nr[m] - dj[m])) : 0;
  }
  a.F.assign(J * nc, 0.0);
  a.V.assign(J * nc, 0.0);
  for (std::size_t q = 0; q < nc; ++q) {
    double f = 0, ca = 0, cfa = 0, cf2a = 0, cb = 0, cfb = 0, cc = 0;
    for (std::size_t m = 0; m < J; ++m) {
      const double d = a.dk[m + q * J], n = a.nr[m];
      f += Sm[m] * d / n;
      a.F[m + q * J] = f;
      const double b = Sm[m] * d / (n * n);
      ca += av[m];
      cfa += f * av[m];
      cf2a += f * f * av[m];
      cb += b;
      cfb += f * b;
      cc += Sm[m] * Sm[m] * d * (n - d) / (n * n * n);
      const double v = f * f * ca - 2 * f * cfa + cf2a - 2 * f * cb + 2 * cfb + cc;
      a.V[m + q * J] = std::max(v, 0.0);
    }
  }
  return a;
}

struct Crd {
  Vd t, w;
  std::vector<int> k, g;  // k: cause from 1, 0 censored; g: group from 0
  std::vector<std::string> clev, glev;
};

// .crgray(): Gray's test of cause k (from 1) between the groups.
inline void crgray(const Crd &d, int k, double &st, double &p) {
  std::vector<int> jj;
  const Vd tm = uniq(d.t, jj);
  const std::size_t M = tm.size(), K = d.glev.size();
  Vd Y(M * K), d1(M * K, 0.0), d2(M * K, 0.0), Sm(M * K), Sp(M * K), Fm(M * K);
  for (std::size_t g = 0; g < K; ++g) {
    Vd all(M, 0.0);
    double W = 0;
    for (std::size_t i = 0; i < d.t.size(); ++i) {
      if (sat<std::size_t>(d.g[i]) != g) continue;
      const std::size_t m = sat<std::size_t>(jj[i]);
      all[m] += d.w[i];
      W += d.w[i];
      if (d.k[i] == k) d1[m + g * M] += d.w[i];
      else if (d.k[i] > 0) d2[m + g * M] += d.w[i];
    }
    double cs = 0, S = 1, f = 0;
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t x = m + g * M;
      Y[x] = W - cs;
      cs += all[m];
      const double q = Y[x] > 0 ? (d1[x] + d2[x]) / Y[x] : 0;
      Sm[x] = S;
      S *= 1 - q;
      Sp[x] = S;
      Fm[x] = f;
      f += Sm[x] * (Y[x] > 0 ? d1[x] / Y[x] : 0);
    }
  }
  Vd h(M * K), R(M * K), tr(M, 0.0), tq(M, 0.0), D1(M, 0.0), dF(M), F0(M), dG(M);
  std::vector<char> ok(M * K);
  for (std::size_t x = 0; x < M * K; ++x) {
    ok[x] = Y[x] > 0 && Sm[x] > 0;
    h[x] = ok[x] ? Y[x] / Sm[x] : 0;
    R[x] = h[x] * (1 - Fm[x]);
  }
  for (std::size_t m = 0; m < M; ++m) {
    for (std::size_t g = 0; g < K; ++g) {
      tr[m] += h[m + g * M];
      tq[m] += R[m + g * M];
      D1[m] += d1[m + g * M];
    }
  }
  double cf = 0;
  for (std::size_t m = 0; m < M; ++m) {
    dF[m] = tr[m] > 0 ? D1[m] / tr[m] : 0;
    dG[m] = dF[m] / (1 - cf);
    cf += dF[m];
    F0[m] = cf;
  }
  Vd z(K, 0.0);
  for (std::size_t g = 0; g < K; ++g) {
    for (std::size_t m = 0; m < M; ++m) z[g] += d1[m + g * M] - R[m + g * M] * (tq[m] > 0 ? D1[m] / tq[m] : 0);
  }
  Vd V(K * K, 0.0), dl(M * K), cl(M * K), c1(M * K), b1(M), w1(M), w2(M);
  for (std::size_t l = 0; l < K; ++l) {
    for (std::size_t g = 0; g < K; ++g) {
      for (std::size_t m = 0; m < M; ++m) {
        dl[m + g * M] = -h[m + g * M] * h[m + l * M] / (tr[m] > 0 ? tr[m] : 1);
        if (g == l) dl[m + g * M] += h[m + l * M];
      }
      // rev(cumsum(rev(v))) - v
      double s = 0;
      for (std::size_t m = M; m-- > 0;) {
        const double v = dl[m + g * M] * dG[m];
        s += v;
        cl[m + g * M] = s - v;
      }
    }
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t x = m + l * M;
      const double sp = Sp[x], y = Y[x], dd = d1[x] + d2[x], mm = tr[m] * Sm[x];
      const double tie = D1[m] > 1 ? (mm > 1 ? std::max(mm - D1[m], 0.0) / (mm - 1) : 0) : 1;
      b1[m] = sp > 0 ? 1 - (1 - F0[m]) / sp : 0;
      w1[m] = (ok[x] ? dF[m] / h[x] : 0) * tie;
      const double e = std::max(y - dd, 1.0);
      w2[m] = (ok[x] && y > dd ? (1 - F0[m]) * (1 - F0[m]) * d2[x] / (e * e) : 0) * (y - d2[x]) / std::max(y - 1, 1.0);
    }
    for (std::size_t x = 0; x < M * K; ++x) c1[x] = dl[x] + cl[x] * b1[x % M];
    for (std::size_t a = 0; a < K; ++a) {
      for (std::size_t b = 0; b < K; ++b) {
        double s = 0, s2 = 0;
        for (std::size_t m = 0; m < M; ++m) {
          s += c1[m + a * M] * w1[m] * c1[m + b * M];
          s2 += cl[m + a * M] * w2[m] * cl[m + b * M];
        }
        V[a + b * K] += s + s2;
      }
    }
  }
  const std::size_t q = K - 1;
  Vd Vi(q * q), vi, zi(z.begin(), z.begin() + sat<std::ptrdiff_t>(q));
  for (std::size_t a = 0; a < q; ++a) {
    for (std::size_t b = 0; b < q; ++b) Vi[a + b * q] = V[a + b * K];
  }
  st = spdinv(Vi, sat<int>(q), vi) ? quad(zi, vi) : NA;
  p = pchi(st, double(q));
}

bool cmprk(Ctx &c, Val &out) {
  Nv tv;
  CK(cknum(c, c["time"], "time", tv, false, 0.0));
  const std::size_t n = tv.n();
  Crd d;
  d.t = tv.v;
  d.w.assign(n, 1.0);
  if (c.has("w")) CK(evnum(c, "w", n, true, d.w));
  Lb cs;
  CK(eblab(c, c["cause"], "cause", n, cs));
  std::string cen = "0";
  if (c.has("cens")) {
    const Val &o = c["cens"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (!(e->t == Val::STR || e->t == Val::NUM || e->t == Val::BOOL) || !lab(*e, cen)) {
      return ckstop(c, "`cens` must be one label");
    }
  }
  for (const std::string &s : cs.lev) {
    if (s != cen) d.clev.push_back(s);
  }
  if (d.clev.empty()) return ckstop(c, "`cause` has no endings: every time is censored (%s)", cen.c_str());
  d.g.assign(n, 0);
  d.glev = {"all"};
  if (c.has("grp")) {
    Lb gr;
    CK(eblab(c, c["grp"], "grp", n, gr));
    d.g = gr.code;
    d.glev = gr.lev;
  }
  d.k.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::string &s = cs.lev[sat<std::size_t>(cs.code[i])];
    const auto it = std::find(d.clev.begin(), d.clev.end(), s);
    d.k[i] = it == d.clev.end() ? 0 : sat<int>(it - d.clev.begin()) + 1;
  }
  double lv = 0;
  CK(evlev(c, lv));
  const double z = qn(1 - (1 - lv) / 2);
  const std::size_t nc = d.clev.size();
  std::vector<std::string> fg, fc, tg, tc;
  Vd ft, fnr, fne, fci, fse, flo, fhi, tn, tev, tci;
  for (std::size_t g = 0; g < d.glev.size(); ++g) {
    Vd t, w;
    std::vector<int> k;
    for (std::size_t i = 0; i < n; ++i) {
      if (sat<std::size_t>(d.g[i]) != g) continue;
      t.push_back(d.t[i]);
      k.push_back(d.k[i]);
      w.push_back(d.w[i]);
    }
    const Cr1 a = crone(t, k, nc, w);
    const std::size_t J = a.J;
    for (std::size_t q = 0; q < nc; ++q) {
      double ev = 0;
      for (std::size_t m = 0; m < J; ++m) {
        const std::size_t x = m + q * J;
        const double f = a.F[x], se = std::sqrt(a.V[x]);
        fg.push_back(d.glev[g]);
        fc.push_back(d.clev[q]);
        ft.push_back(a.tm[m]);
        fnr.push_back(a.nr[m]);
        fne.push_back(a.dk[x]);
        fci.push_back(f);
        fse.push_back(se);
        if (f > 0 && f < 1) {
          const double th = std::log(-std::log(f)), wd = z * se / (f * std::fabs(std::log(f)));
          flo.push_back(std::exp(-std::exp(th + wd)));
          fhi.push_back(std::exp(-std::exp(th - wd)));
        } else {
          flo.push_back(NA);
          fhi.push_back(NA);
        }
        ev += a.dk[x];
      }
      tg.push_back(d.glev[g]);
      tc.push_back(d.clev[q]);
      tn.push_back(sum(w));
      tev.push_back(ev);
      tci.push_back(a.F[J - 1 + q * J]);
    }
  }
  Frame cf;
  cf.str("grp", fg);
  cf.str("cause", fc);
  cf.num("time", ft);
  cf.num("nrisk", fnr);
  cf.num("nevent", fne);
  cf.num("cif", fci);
  cf.num("se", fse);
  cf.num("lo", flo);
  cf.num("hi", fhi);
  Frame tf;
  tf.str("grp", tg);
  tf.str("cause", tc);
  tf.num("n", tn);
  tf.num("events", tev);
  tf.num("cif", tci);
  out = vobj();
  put(out, "cif", cf.o);
  put(out, "tot", tf.o);
  if (d.glev.size() > 1) {
    Vd st(nc), df(nc, double(d.glev.size() - 1)), p(nc);
    for (std::size_t q = 0; q < nc; ++q) crgray(d, sat<int>(q) + 1, st[q], p[q]);
    Frame te;
    te.str("cause", d.clev);
    te.num("stat", st);
    te.num("df", df);
    te.num("p", p);
    put(out, "test", te.o);
  } else {
    put(out, "test", Val());
  }
  put(out, "n", vnum(sum(d.w)));
  put(out, "level", vnum(lv));
  return true;
}

// ---- rskval ------------------------------------------------------------

struct Rvd {
  Vd s, y, w, s2, alt;
  std::vector<int> g;  // from 0
  std::vector<std::string> glev;
  bool prob = false, noci = false, has2 = false, hasa = false;
  Vd cut, cuts;
  double cost = 1;
};

// .rvhor(): the outcome by the horizon; false on a refusal. has: a
// horizon was given.
struct Rvh {
  bool has = false, noci = false;
  Vd y, hw;
  std::vector<char> keep;
};
inline bool rvhor(Ctx &c, int cens, Rvh &h) {
  const bool ht = c.has("time"), he = c.has("event"), ha = c.has("at");
  if (!ht && !he && !ha) return true;
  if (c.has("y") || !ht || !he || !ha) return ckstop(c, "give `y`, or `time`, `event` and `at` without `y`");
  h.has = true;
  Nv tv;
  CK(cknum(c, c["time"], "time", tv, false, 0.0));
  const Vd &t = tv.v;
  const std::size_t n = t.size();
  Vd e;
  CK(ev01(c, c["event"], "event", n, e));
  Nv av;
  CK(cknum(c, c["at"], "at", av, true, -HUGE_VAL, HUGE_VAL, true));
  const double at = av[0];
  Vd wt(n, 1.0);
  if (c.has("w")) CK(evnum(c, "w", n, true, wt));
  h.y.assign(n, 0.0);
  h.hw.assign(n, 1.0);
  h.keep.assign(n, 0);
  std::vector<char> y1(n);
  for (std::size_t i = 0; i < n; ++i) {
    y1[i] = e[i] == 1 && t[i] <= at;
    h.keep[i] = y1[i] || t[i] > at || (t[i] == at && e[i] == 0);
    h.y[i] = y1[i];
  }
  if (cens == 0) {
    Vd tc;
    for (std::size_t i = 0; i < n; ++i) {
      if (e[i] == 0) tc.push_back(t[i]);
    }
    std::vector<int> jj;
    const Vd cs = uniq(tc, jj);
    const std::size_t C = cs.size();
    Vd m(C, 0.0), ie(C, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const auto it = std::lower_bound(cs.begin(), cs.end(), t[i]);
      if (it == cs.end() || *it != t[i]) continue;
      (e[i] == 0 ? m : ie)[sat<std::size_t>(it - cs.begin())] += wt[i];
    }
    std::vector<std::size_t> o(n);
    for (std::size_t i = 0; i < n; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&t](std::size_t a, std::size_t b) { return t[a] < t[b]; });
    Vd ts(n), cw(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      ts[i] = t[o[i]];
      cw[i + 1] = cw[i] + wt[o[i]];
    }
    const double W = sum(wt);
    Vd g(C + 1, 1.0);
    for (std::size_t q = 0; q < C; ++q) {
      const double lt = cw[sat<std::size_t>(fint(cs[q], ts, true))];
      const double nr = W - lt - ie[q];
      g[q + 1] = g[q] * (1 - m[q] / nr);
    }
    auto gm = [&](double u) { return g[sat<std::size_t>(fint(u, cs, true))]; };
    for (std::size_t i = 0; i < n; ++i) h.hw[i] = y1[i] ? 1 / gm(t[i]) : 1 / gm(at);
  }
  for (std::size_t i = 0; i < n; ++i) h.noci = h.noci || (h.keep[i] && h.hw[i] != 1);
  return true;
}

// .rvin()
inline bool rvin(Ctx &c, const Rvh &h, Rvd &d) {
  Nv sv;
  CK(cknum(c, c["score"], "score", sv, false));
  const std::size_t n = sv.n();
  Vd y, hw(n, 1.0);
  std::vector<char> keep(n, 1);
  if (!h.has) {
    CK(ev01(c, c["y"], "y", n, y));
  } else {
    if (h.y.size() != n) return ckstop(c, "`time` must have one value per row, %d", sat<int>(n));
    y = h.y;
    hw = h.hw;
    keep = h.keep;
  }
  Vd wt(n, 1.0), s2;
  if (c.has("w")) CK(evnum(c, "w", n, true, wt));
  d.has2 = c.has("score2");
  if (d.has2) CK(evnum(c, "score2", n, false, s2));
  Vd al;
  d.hasa = c.has("alt");
  if (d.hasa) CK(evnum(c, "alt", n, false, al));
  std::vector<int> gc(n, 0);
  if (c.has("grp")) {
    Lb gr;
    CK(eblab(c, c["grp"], "grp", n, gr));
    gc = gr.code;
    d.glev = gr.lev;
  }
  bool in01 = true;
  for (double x : sv.v) in01 = in01 && x >= 0 && x <= 1;
  d.prob = in01;
  if (c.has("prob")) {
    const Val &o = c["prob"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::BOOL) return ckstop(c, "`prob` must be TRUE or FALSE");
    d.prob = e->b;
    if (d.prob && !in01) return ckstop(c, "`score` must lie in 0 to 1 to be a probability (`prob`)");
  }
  bool a1 = true, a0 = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (!keep[i]) continue;
    a1 = a1 && y[i] == 1;
    a0 = a0 && y[i] == 0;
    d.s.push_back(sv[i]);
    d.y.push_back(y[i]);
    d.w.push_back(wt[i] * hw[i]);
    if (d.has2) d.s2.push_back(s2[i]);
    if (d.hasa) d.alt.push_back(al[i]);
    d.g.push_back(gc[i]);
  }
  if (a1 || a0) return ckstop(c, "`y` must hold both outcomes, 0 and 1");
  d.noci = h.noci;
  return true;
}

// .rvpsi()
struct Psi {
  Vd v;
  double auc = 0, m = 0, n = 0;
};
inline Psi rvpsi(const Vd &s, const Vd &y, const Vd &w) {
  std::vector<int> j;
  const Vd u = uniq(s, j);
  const std::size_t U = u.size();
  Vd a(U, 0.0), b(U, 0.0);
  for (std::size_t i = 0; i < s.size(); ++i) {
    a[sat<std::size_t>(j[i])] += w[i] * y[i];
    b[sat<std::size_t>(j[i])] += w[i] * (1 - y[i]);
  }
  Psi r;
  r.m = sum(a);
  r.n = sum(b);
  Vd v10(U), v01(U);
  double ca = 0, cb = 0;
  for (std::size_t k = 0; k < U; ++k) {
    ca += a[k];
    cb += b[k];
    v10[k] = (cb - b[k] / 2) / r.n;
    v01[k] = (r.m - ca + a[k] / 2) / r.m;
  }
  Vd av(U);
  for (std::size_t k = 0; k < U; ++k) av[k] = a[k] * v10[k];
  r.auc = sum(av) / r.m;
  r.v.resize(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    r.v[i] = y[i] == 1 ? v10[sat<std::size_t>(j[i])] : v01[sat<std::size_t>(j[i])];
  }
  return r;
}

// .rvvar()
inline double rvvar(const Vd &v, double est, const Vd &y, const Vd &w, double m, double n) {
  if (!(m > 1) || !(n > 1)) return NA;
  double s1 = 0, s0 = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double e = w[i] * (v[i] - est) * (v[i] - est);
    (y[i] == 1 ? s1 : s0) += e;
  }
  return s1 / (m - 1) / m + s0 / (n - 1) / n;
}

// .rvlogit()
inline void rvlogit(double a, double se, double z, double &lo, double &hi) {
  lo = hi = NA;
  if (std::isnan(a) || std::isnan(se) || a <= 0 || a >= 1) return;
  const double h = z * se / (a * (1 - a));
  lo = plg(qlg(a) - h);
  hi = plg(qlg(a) + h);
}

// .rvcp(): the exact interval of x in n.
inline void rvcp(double x, double n, double lv, double &lo, double &hi) {
  const double a = 1 - lv;
  if (!(n > 0)) {
    lo = hi = NA;
    return;
  }
  lo = x > 0 ? clab_qbeta(a / 2, x, n - x + 1, 1) : 0;
  hi = x < n ? clab_qbeta(1 - a / 2, x + 1, n - x, 1) : 1;
}

// .rvbin()
inline std::vector<int> rvbin(const Vd &s, const Vd &w, int bins) {
  std::vector<int> j;
  const Vd u = uniq(s, j);
  if (u.size() <= sat<std::size_t>(bins)) return j;
  const Vd wu = tab(j, w, u.size());
  Vd cw(u.size());
  double t = 0;
  for (std::size_t k = 0; k < u.size(); ++k) cw[k] = t += wu[k];
  std::vector<int> b(u.size()), m(u.size());
  for (std::size_t k = 0; k < u.size(); ++k) {
    const double v = std::ceil(bins * cw[k] / cw[u.size() - 1] - 1e-9);
    b[k] = sat<int>(std::min(std::max(v, 1.0), double(bins)));
  }
  int nb = -1, last = INT_MIN;
  for (std::size_t k = 0; k < u.size(); ++k) {
    // b rises with k, so its distinct values come in order
    if (b[k] != last) ++nb;
    last = b[k];
    m[k] = nb;
  }
  std::vector<int> r(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) r[i] = m[sat<std::size_t>(j[i])];
  return r;
}

// .rvtab(): bins b from 0, nb of them.
struct Rvt {
  Vd n, ev, pred, obs, lo, hi;
};
inline Rvt rvtab(const std::vector<int> &b, const Vd &s, const Vd &y, const Vd &w, double lv, std::size_t nb) {
  Rvt t;
  Vd wy(w.size()), ws(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) {
    wy[i] = w[i] * y[i];
    ws[i] = w[i] * s[i];
  }
  t.n = tab(b, w, nb);
  t.ev = tab(b, wy, nb);
  const Vd sp = tab(b, ws, nb);
  t.pred.resize(nb);
  t.obs.resize(nb);
  t.lo.resize(nb);
  t.hi.resize(nb);
  for (std::size_t k = 0; k < nb; ++k) {
    t.pred[k] = sp[k] / t.n[k];
    t.obs[k] = t.ev[k] / t.n[k];
    rvcp(t.ev[k], t.n[k], lv, t.lo[k], t.hi[k]);
  }
  return t;
}

// format(x, trim = TRUE) of a numeric vector: one number of decimals for
// all, enough for 7 significant digits of each.
// note: fixed notation only; R turns to scientific notation for very
// large or small cuts, which risk bands do not have
inline std::vector<std::string> rfmtv(const Vd &x) {
  int rgt = 0;
  for (double v : x) {
    if (v == 0 || !std::isfinite(v)) continue;
    char b[64];
    std::snprintf(b, sizeof b, "%.6e", v);
    const double r7 = std::strtod(b, nullptr);
    int d = 1;
    for (; d < 7; ++d) {
      std::snprintf(b, sizeof b, "%.*e", d - 1, v);
      if (std::strtod(b, nullptr) == r7) break;
    }
    std::snprintf(b, sizeof b, "%.*e", d - 1, v);
    const int e = std::atoi(std::strchr(b, 'e') + 1);
    rgt = std::max(rgt, std::max(0, d - e - 1));
  }
  std::vector<std::string> r;
  for (double v : x) {
    char b[64];
    std::snprintf(b, sizeof b, "%.*f", rgt, v);
    r.push_back(b);
  }
  return r;
}

// .rvlgt(): logistic regression of y on the columns of X (n by p) with
// offset off and counts w; false without a finite maximum.
inline bool rvlgt(const Vd &X, std::size_t p, const Vd &y, const Vd &w, const Vd &off, Vd &b, Vd &v) {
  const std::size_t n = y.size();
  b.assign(p, 0.0);
  for (int it = 0; it < 100; ++it) {
    Vd I(p * p, 0.0), g(p, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      double eta = off[i];
      for (std::size_t j = 0; j < p; ++j) eta += X[i + j * n] * b[j];
      const double pr = plg(eta), wi = w[i] * pr * (1 - pr);
      for (std::size_t j = 0; j < p; ++j) {
        g[j] += X[i + j * n] * (w[i] * (y[i] - pr));
        for (std::size_t k = 0; k < p; ++k) I[j + k * p] += X[i + j * n] * wi * X[i + k * n];
      }
    }
    if (!spdinv(I, sat<int>(p), v)) return false;
    double mx = 0;
    bool fin = true;
    for (std::size_t j = 0; j < p; ++j) {
      double st = 0;
      for (std::size_t k = 0; k < p; ++k) st += v[j + k * p] * g[k];
      b[j] += st;
      mx = std::max(mx, std::fabs(st));
    }
    for (double x : b) fin = fin && std::isfinite(x) && std::fabs(x) <= 30;
    if (!fin) return false;
    if (mx < 1e-10) return true;
  }
  return false;
}

// The rows of one group's tables, appended.
struct Rvo {
  std::vector<std::string> ag;
  Vd an, an1, an0, auc, ase, alo, ahi, avar;
  std::vector<std::string> pg;
  Vd p1, p2, pd, pse, pz, pp;
  std::vector<std::string> tg;
  Vd tb, tn, tev, tpred, tobs, tlo, thi;
  std::vector<std::string> hg;
  Vd hcut, htp, hfp, htn, hfn, hse, hsel, hseh, hsp, hspl, hsph, hpp, hppl, hpph, hnp, hnpl, hnph, hce;
  std::vector<std::string> bg, bb;
  Vd bn, bev, bpred, bobs, blo, bhi;
  std::vector<std::string> rg;
  Vd rbs, rrel, rres, runc, rzero, rsc;
  std::vector<std::string> cg;
  Vd ci, cil, cih, cs, csl, csh, cc, ccl, cch, coe, cece, cmce, chl, chldf, chlp;
};

inline void rvone(const Rvd &d, int grp, const std::string &g, int bins, double z, double lv, Rvo &o) {
  Vd s, y, w, s2;
  for (std::size_t i = 0; i < d.s.size(); ++i) {
    if (grp >= 0 && d.g[i] != grp) continue;
    s.push_back(d.s[i]);
    y.push_back(d.y[i]);
    w.push_back(d.w[i]);
    if (d.has2) s2.push_back(d.s2[i]);
  }
  Vd wy(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) wy[i] = w[i] * y[i];
  const double n1 = sum(wy), N = sum(w), n0 = N - n1;
  const bool both = n1 > 0 && n0 > 0;
  Psi a;
  double est = NA, v = NA;
  if (both) {
    a = rvpsi(s, y, w);
    est = a.auc;
    v = rvvar(a.v, est, y, w, n1, n0);
  }
  double lo, hi;
  rvlogit(est, std::sqrt(v), z, lo, hi);
  o.ag.push_back(g);
  o.an.push_back(N);
  o.an1.push_back(n1);
  o.an0.push_back(n0);
  o.auc.push_back(est);
  o.ase.push_back(nap(std::sqrt(v), v));
  o.alo.push_back(lo);
  o.ahi.push_back(hi);
  o.avar.push_back(v);
  if (d.has2) {
    double r[6] = {NA, NA, NA, NA, NA, NA};
    if (both) {
      const Psi b = rvpsi(s2, y, w);
      const double df = a.auc - b.auc;
      Vd dv(a.v.size());
      for (std::size_t i = 0; i < dv.size(); ++i) dv[i] = a.v[i] - b.v[i];
      const double se = std::sqrt(rvvar(dv, df, y, w, a.m, a.n));
      r[0] = a.auc;
      r[1] = b.auc;
      r[2] = df;
      r[3] = se;
      r[4] = df / se;
      r[5] = 2 * pn(-std::fabs(df / se));
    }
    o.pg.push_back(g);
    o.p1.push_back(r[0]);
    o.p2.push_back(r[1]);
    o.pd.push_back(r[2]);
    o.pse.push_back(r[3]);
    o.pz.push_back(r[4]);
    o.pp.push_back(r[5]);
  }
  const std::vector<int> bn = rvbin(s, w, bins);
  std::size_t nb = 0;
  for (int k : bn) nb = std::max(nb, sat<std::size_t>(k) + 1);
  const Rvt t = rvtab(bn, s, y, w, lv, nb);
  for (std::size_t k = 0; k < nb; ++k) {
    o.tg.push_back(g);
    o.tb.push_back(double(k + 1));
    o.tn.push_back(t.n[k]);
    o.tev.push_back(t.ev[k]);
    o.tpred.push_back(t.pred[k]);
    o.tobs.push_back(t.obs[k]);
    o.tlo.push_back(t.lo[k]);
    o.thi.push_back(t.hi[k]);
  }
  for (double k : d.cut) {
    double tp = 0, fp = 0, tn = 0, fn = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
      const bool pos = s[i] > k;
      if (pos && y[i] == 1) tp += w[i];
      if (pos && y[i] == 0) fp += w[i];
      if (!pos && y[i] == 0) tn += w[i];
      if (!pos && y[i] == 1) fn += w[i];
    }
    double l1, h1, l2, h2, l3, h3, l4, h4;
    rvcp(tp, tp + fn, lv, l1, h1);
    rvcp(tn, tn + fp, lv, l2, h2);
    rvcp(tp, tp + fp, lv, l3, h3);
    rvcp(tn, tn + fn, lv, l4, h4);
    o.hg.push_back(g);
    o.hcut.push_back(k);
    o.htp.push_back(tp);
    o.hfp.push_back(fp);
    o.htn.push_back(tn);
    o.hfn.push_back(fn);
    o.hse.push_back(tp / (tp + fn));
    o.hsel.push_back(l1);
    o.hseh.push_back(h1);
    o.hsp.push_back(tn / (tn + fp));
    o.hspl.push_back(l2);
    o.hsph.push_back(h2);
    o.hpp.push_back(tp / (tp + fp));
    o.hppl.push_back(l3);
    o.hpph.push_back(h3);
    o.hnp.push_back(tn / (tn + fn));
    o.hnpl.push_back(l4);
    o.hnph.push_back(h4);
    o.hce.push_back((d.cost * fn + fp) / (d.cost * (tp + fn) + fp + tn));
  }
  if (!d.cuts.empty()) {
    std::vector<int> b(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) b[i] = fint(s[i], d.cuts, true);
    const std::size_t K = d.cuts.size() + 1;
    const Rvt u = rvtab(b, s, y, w, lv, K);
    const std::vector<std::string> f = rfmtv(d.cuts);
    for (std::size_t k = 0; k < K; ++k) {
      o.bg.push_back(g);
      if (k == 0) o.bb.push_back("<= " + f[0]);
      else if (k == K - 1) o.bb.push_back("> " + f[K - 2]);
      else o.bb.push_back("(" + f[k - 1] + ", " + f[k] + "]");
      o.bn.push_back(u.n[k]);
      o.bev.push_back(u.ev[k]);
      o.bpred.push_back(u.pred[k]);
      o.bobs.push_back(u.obs[k]);
      o.blo.push_back(u.lo[k]);
      o.bhi.push_back(u.hi[k]);
    }
  }
  if (!d.prob) return;
  // .rvbrier()
  const double ob = n1 / N;
  Vd e2(s.size()), r1(nb), r2(nb), r3(nb);
  for (std::size_t i = 0; i < s.size(); ++i) e2[i] = w[i] * (s[i] - y[i]) * (s[i] - y[i]);
  for (std::size_t k = 0; k < nb; ++k) {
    r1[k] = t.n[k] * (t.pred[k] - t.obs[k]) * (t.pred[k] - t.obs[k]);
    r2[k] = t.n[k] * (t.obs[k] - ob) * (t.obs[k] - ob);
  }
  const double bs = sum(e2) / N, unc = ob * (1 - ob);
  o.rg.push_back(g);
  o.rbs.push_back(bs);
  o.rrel.push_back(sum(r1) / N);
  o.rres.push_back(sum(r2) / N);
  o.runc.push_back(unc);
  o.rzero.push_back(ob);
  o.rsc.push_back(unc > 0 ? 1 - bs / unc : NA);
  // .rvcal()
  Vd ws(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) ws[i] = w[i] * s[i];
  double cv[9] = {NA, NA, NA, NA, NA, NA, NA, NA, NA};
  bool in = true;
  for (double x : s) in = in && x > 0 && x < 1;
  if (in) {
    const std::size_t n = s.size();
    Vd X(2 * n), lp(n), zero(n, 0.0), one(n, 1.0), b, vb;
    for (std::size_t i = 0; i < n; ++i) {
      lp[i] = qlg(s[i]);
      X[i] = 1;
      X[i + n] = lp[i];
    }
    if (rvlgt(X, 2, y, w, zero, b, vb)) {
      const double s0 = std::sqrt(vb[0]), s1 = std::sqrt(vb[3]);
      const double r[6] = {b[0], b[0] - z * s0, b[0] + z * s0, b[1], b[1] - z * s1, b[1] + z * s1};
      std::copy(r, r + 6, cv);
    }
    if (rvlgt(one, 1, y, w, lp, b, vb)) {
      const double se = std::sqrt(vb[0]);
      cv[6] = b[0];
      cv[7] = b[0] - z * se;
      cv[8] = b[0] + z * se;
    }
  }
  Vd gp(nb), ng(nb);
  double hl = 0, mce = -HUGE_VAL;
  for (std::size_t k = 0; k < nb; ++k) {
    gp[k] = std::fabs(t.obs[k] - t.pred[k]);
    ng[k] = t.n[k] * gp[k];
    mce = std::max(mce, gp[k]);
    const double E = t.n[k] * t.pred[k];
    const bool ok = E > 0 && t.pred[k] < 1;
    hl += ok ? (t.ev[k] - E) * (t.ev[k] - E) / (E * (1 - t.pred[k])) : (t.ev[k] == E ? 0 : HUGE_VAL);
  }
  const double df = double(nb) - 2;
  o.cg.push_back(g);
  o.ci.push_back(cv[0]);
  o.cil.push_back(cv[1]);
  o.cih.push_back(cv[2]);
  o.cs.push_back(cv[3]);
  o.csl.push_back(cv[4]);
  o.csh.push_back(cv[5]);
  o.cc.push_back(cv[6]);
  o.ccl.push_back(cv[7]);
  o.cch.push_back(cv[8]);
  o.coe.push_back(n1 / sum(ws));
  o.cece.push_back(sum(ng) / N);
  o.cmce.push_back(mce);
  o.chl.push_back(hl);
  o.chldf.push_back(df);
  o.chlp.push_back(df >= 1 ? pchi(hl, df) : NA);
}

// .rvam(): count, mean and standard error of alt for group k (-1: all)
// in bin j of b.
inline void rvam(const Rvd &d, const std::vector<int> &b, int k, int j, double &n, double &m, double &se) {
  Vd w, a;
  for (std::size_t i = 0; i < d.s.size(); ++i) {
    if (b[i] != j || (k >= 0 && d.g[i] != k)) continue;
    w.push_back(d.w[i]);
    a.push_back(d.alt[i]);
  }
  n = sum(w);
  Vd wa(w.size()), e(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) wa[i] = w[i] * a[i];
  m = n > 0 ? sum(wa) / n : NA;
  for (std::size_t i = 0; i < w.size(); ++i) e[i] = w[i] * (a[i] - m) * (a[i] - m);
  se = n > 1 ? std::sqrt(sum(e) / (n - 1) / n) : NA;
}

bool rskval(Ctx &c, Val &out) {
  int cens = 0;
  CK(ckarg(c, "cens", {"ipcw", "drop"}, cens));
  Rvh h;
  CK(rvhor(c, cens, h));
  Rvd d;
  CK(rvin(c, h, d));
  Nv bv;
  CK(cknumd(c, "bins", 10, bv, 2, HUGE_VAL, false, true));
  const int bins = sat<int>(bv[0]);
  if (c.has("cut")) {
    Nv v;
    CK(cknum(c, c["cut"], "cut", v, false));
    d.cut = v.v;
  }
  if (c.has("cuts")) {
    Nv v;
    CK(cknum(c, c["cuts"], "cuts", v, false));
    for (std::size_t k = 1; k < v.n(); ++k) {
      if (!(v[k] > v[k - 1])) return ckstop(c, "`cuts` must be increasing");
    }
    d.cuts = v.v;
  }
  Nv cv;
  CK(cknumd(c, "cost", 1, cv, -HUGE_VAL, HUGE_VAL, true));
  d.cost = cv[0];
  double lv = 0;
  CK(evlev(c, lv));
  const double z = qn(1 - (1 - lv) / 2);
  Rvo o;
  rvone(d, -1, "all", bins, z, lv, o);
  for (std::size_t k = 0; k < d.glev.size(); ++k) rvone(d, sat<int>(k), d.glev[k], bins, z, lv, o);
  const bool nc = d.noci;
  auto blank = [nc](const Vd &x) { return nc ? Vd(x.size(), NA) : x; };
  out = vobj();
  Frame a;
  a.str("grp", o.ag);
  a.num("n", o.an);
  a.num("n1", o.an1);
  a.num("n0", o.an0);
  a.num("auc", o.auc);
  a.num("se", blank(o.ase));
  a.num("lo", blank(o.alo));
  a.num("hi", blank(o.ahi));
  put(out, "auc", a.o);
  const std::size_t K = d.glev.size();
  if (K > 1) {
    std::vector<std::string> g1, g2;
    Vd df, se, zz, pp;
    for (std::size_t i = 1; i <= K; ++i) {
      for (std::size_t j = i + 1; j <= K; ++j) {
        g1.push_back(o.ag[i]);
        g2.push_back(o.ag[j]);
        const double f = nap(o.auc[i] - o.auc[j], o.auc[i], o.auc[j]);
        const double s = nap(std::sqrt(o.avar[i] + o.avar[j]), o.avar[i], o.avar[j]);
        df.push_back(f);
        se.push_back(s);
        zz.push_back(nap(f / s, f, s));
        pp.push_back(nap(2 * pn(-std::fabs(f / s)), f, s));
      }
    }
    Frame f;
    f.str("g1", g1);
    f.str("g2", g2);
    f.num("dif", df);
    f.num("se", blank(se));
    f.num("z", blank(zz));
    f.num("p", blank(pp));
    put(out, "dif", f.o);
  } else {
    put(out, "dif", Val());
  }
  if (d.has2) {
    Frame f;
    f.str("grp", o.pg);
    f.num("auc1", o.p1);
    f.num("auc2", o.p2);
    f.num("dif", o.pd);
    f.num("se", blank(o.pse));
    f.num("z", blank(o.pz));
    f.num("p", blank(o.pp));
    put(out, "pair", f.o);
  } else {
    put(out, "pair", Val());
  }
  if (d.prob) {
    Frame f;
    f.str("grp", o.rg);
    f.num("brier", o.rbs);
    f.num("rel", o.rrel);
    f.num("res", o.rres);
    f.num("unc", o.runc);
    f.num("zero", o.rzero);
    f.num("scaled", o.rsc);
    put(out, "brier", f.o);
    Frame k;
    k.str("grp", o.cg);
    k.num("int", o.ci);
    k.num("intlo", blank(o.cil));
    k.num("inthi", blank(o.cih));
    k.num("slope", o.cs);
    k.num("slopelo", blank(o.csl));
    k.num("slopehi", blank(o.csh));
    k.num("citl", o.cc);
    k.num("citllo", blank(o.ccl));
    k.num("citlhi", blank(o.cch));
    k.num("oe", o.coe);
    k.num("ece", o.cece);
    k.num("mce", o.cmce);
    k.num("hl", blank(o.chl));
    k.num("hldf", blank(o.chldf));
    k.num("hlp", blank(o.chlp));
    put(out, "cal", k.o);
  } else {
    put(out, "brier", Val());
    put(out, "cal", Val());
  }
  Frame t;
  t.str("grp", o.tg);
  t.num("bin", o.tb);
  t.num("n", o.tn);
  t.num("events", o.tev);
  t.num("pred", o.tpred);
  t.num("obs", o.tobs);
  t.num("lo", blank(o.tlo));
  t.num("hi", blank(o.thi));
  put(out, "tab", t.o);
  if (!d.cut.empty()) {
    Frame f;
    f.str("grp", o.hg);
    f.num("cut", o.hcut);
    f.num("tp", o.htp);
    f.num("fp", o.hfp);
    f.num("tn", o.htn);
    f.num("fn", o.hfn);
    f.num("sens", o.hse);
    f.num("senslo", blank(o.hsel));
    f.num("senshi", blank(o.hseh));
    f.num("spec", o.hsp);
    f.num("speclo", blank(o.hspl));
    f.num("spechi", blank(o.hsph));
    f.num("ppv", o.hpp);
    f.num("ppvlo", blank(o.hppl));
    f.num("ppvhi", blank(o.hpph));
    f.num("npv", o.hnp);
    f.num("npvlo", blank(o.hnpl));
    f.num("npvhi", blank(o.hnph));
    f.num("cerr", o.hce);
    put(out, "thr", f.o);
  } else {
    put(out, "thr", Val());
  }
  if (!d.cuts.empty()) {
    Frame f;
    f.str("grp", o.bg);
    f.str("band", o.bb);
    f.num("n", o.bn);
    f.num("events", o.bev);
    f.num("pred", o.bpred);
    f.num("obs", o.bobs);
    f.num("lo", blank(o.blo));
    f.num("hi", blank(o.bhi));
    put(out, "band", f.o);
  } else {
    put(out, "band", Val());
  }
  if (d.hasa) {
    const std::vector<int> b = rvbin(d.s, d.w, bins);
    int nb = 0;
    for (int k : b) nb = std::max(nb, k + 1);
    const std::size_t G = d.glev.size();
    std::vector<Vd> N(G + 1, Vd(nb)), Mn(G + 1, Vd(nb)), Se(G + 1, Vd(nb));
    std::vector<std::string> ag;
    Vd ab, an, am, as, al, ah;
    for (std::size_t k = 0; k <= G; ++k) {
      for (int j = 0; j < nb; ++j) {
        rvam(d, b, sat<int>(k) - 1, j, N[k][sat<std::size_t>(j)], Mn[k][sat<std::size_t>(j)], Se[k][sat<std::size_t>(j)]);
        const double m = Mn[k][sat<std::size_t>(j)], se = Se[k][sat<std::size_t>(j)];
        ag.push_back(k == 0 ? std::string("all") : d.glev[k - 1]);
        ab.push_back(j + 1);
        an.push_back(N[k][sat<std::size_t>(j)]);
        am.push_back(m);
        as.push_back(se);
        al.push_back(m - z * se);
        ah.push_back(m + z * se);
      }
    }
    Frame f;
    f.str("grp", ag);
    f.num("bin", ab);
    f.num("n", an);
    f.num("mean", am);
    f.num("se", blank(as));
    f.num("lo", blank(al));
    f.num("hi", blank(ah));
    put(out, "alt", f.o);
    if (G > 1) {
      std::vector<std::string> g1, g2;
      Vd db, df, se, zz, pp;
      for (std::size_t i = 1; i <= G; ++i) {
        for (std::size_t k = i + 1; k <= G; ++k) {
          for (int j = 0; j < nb; ++j) {
            const std::size_t q = sat<std::size_t>(j);
            const double f1 = Mn[i][q] - Mn[k][q], s1 = std::sqrt(Se[i][q] * Se[i][q] + Se[k][q] * Se[k][q]);
            db.push_back(j + 1);
            g1.push_back(d.glev[i - 1]);
            g2.push_back(d.glev[k - 1]);
            df.push_back(f1);
            se.push_back(s1);
            zz.push_back(f1 / s1);
            pp.push_back(p2(f1 / s1));
          }
        }
      }
      Frame e;
      e.num("bin", db);
      e.str("g1", g1);
      e.str("g2", g2);
      e.num("dif", df);
      e.num("se", blank(se));
      e.num("z", blank(zz));
      e.num("p", blank(pp));
      put(out, "altdif", e.o);
    } else {
      put(out, "altdif", Val());
    }
  } else {
    put(out, "alt", Val());
    put(out, "altdif", Val());
  }
  put(out, "n", vnum(sum(d.w)));
  put(out, "prob", vbool(d.prob));
  put(out, "bins", vnum(bins));
  put(out, "cost", vnum(d.cost));
  put(out, "at", h.has ? unbox(c["at"]) : Val());
  put(out, "cens", h.has ? vstr(cens == 0 ? "ipcw" : "drop") : Val());
  put(out, "level", vnum(lv));
  return true;
}

// ---- coxphr ------------------------------------------------------------

// A column of covariates as R reads it: its values and its type (0
// logical, 1 numbers, 2 text).
struct Xcol {
  std::string nm;
  std::vector<Val> v;
  int ty = 1;
};

// .evxdf(): x as columns of one length.
inline bool evxdf(Ctx &c, const Val &o, const char *what, std::vector<Xcol> &x) {
  x.clear();
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    // a matrix: rows; numbers or logical
    const std::size_t nc = o.a[0].a.size();
    bool ok = nc > 0;
    for (const Val &r : o.a) ok = ok && r.t == Val::ARR && r.a.size() == nc;
    for (std::size_t j = 0; ok && j < nc; ++j) {
      Xcol k;
      k.nm = "x" + std::to_string(j + 1);
      for (const Val &r : o.a) k.v.push_back(r.a[j]);
      k.ty = pnlty(k.v);
      ok = k.ty != 2;
      x.push_back(k);
    }
    if (!ok) return ckstop(c, "`%s` must be a data frame, a numeric matrix or a vector", what);
    return true;
  }
  if (o.t == Val::OBJ) {
    std::size_t n = 0;
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      Xcol k;
      k.nm = o.k[j];
      const Val &e = o.a[j];
      if (e.t == Val::OBJ) return ckstop(c, "`%s` must be columns of one length", what);
      if (e.t == Val::ARR) {
        for (const Val &q : e.a) {
          if (q.t == Val::ARR || q.t == Val::OBJ) return ckstop(c, "`%s` must be columns of one length", what);
          k.v.push_back(q);
        }
      } else {
        k.v.push_back(e);
      }
      if (j == 0) n = k.v.size();
      if (k.v.size() != n) return ckstop(c, "`%s` must be columns of one length", what);
      k.ty = pnlty(k.v);
      x.push_back(k);
    }
    if (x.empty()) return ckstop(c, "`%s` must be columns of one length", what);
    return true;
  }
  if (o.t == Val::NUL) return ckstop(c, "`%s` must be a data frame, a numeric matrix or a vector", what);
  Xcol k;
  k.nm = "x";
  if (o.t == Val::ARR) k.v = o.a;
  else k.v.push_back(o);
  k.ty = pnlty(k.v);
  x.push_back(k);
  return true;
}

inline bool xna(const Val &e) {
  double v = 0;
  return e.t == Val::NUL || (snum(e, v) && std::isnan(v));
}
inline double xnum(const Val &e) {
  double v = NaN;
  if (e.t == Val::NUM) return e.n;
  snum(e, v);
  return v;
}

// .evx(): the design matrix (columns), its column names.
inline bool evx(Ctx &c, const Val &o, std::size_t n, Vd &X, std::vector<std::string> &nm) {
  std::vector<Xcol> x;
  CK(evxdf(c, o, "x", x));
  if (x.empty() || x[0].v.size() != n) return ckstop(c, "`x` must hold covariates, one row per time (%d)", sat<int>(n));
  for (std::size_t j = 0; j < x.size(); ++j) {
    if (x[j].nm.empty()) x[j].nm = "x" + std::to_string(j + 1);
  }
  for (std::size_t j = 1; j < x.size(); ++j) {
    for (std::size_t i = 0; i < j; ++i) {
      if (x[i].nm == x[j].nm) return ckstop(c, "`x` has two columns named %s", x[j].nm.c_str());
    }
  }
  X.clear();
  nm.clear();
  for (const Xcol &k : x) {
    for (const Val &e : k.v) {
      if (xna(e)) return ckstop(c, "column `%s` of `x` has missing values", k.nm.c_str());
    }
    if (k.ty == 1) {
      for (const Val &e : k.v) {
        if (!std::isfinite(xnum(e))) return ckstop(c, "column `%s` of `x` must be finite", k.nm.c_str());
      }
      for (const Val &e : k.v) X.push_back(xnum(e));
      nm.push_back(k.nm);
      continue;
    }
    std::vector<std::string> s, lev;
    Val kv = varr();
    kv.a = k.v;
    alabs(kv, s);
    lev = s;
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
    for (std::size_t l = 1; l < lev.size(); ++l) {
      for (const std::string &q : s) X.push_back(q == lev[l] ? 1.0 : 0.0);
      nm.push_back(k.nm + lev[l]);
    }
  }
  if (nm.empty()) return ckstop(c, "`x` has no column that varies");
  return true;
}

// .cxnew(): the design of x for the terms given; n < 0: any rows.
inline bool cxnew(Ctx &c, const Val &o, const std::vector<std::string> &terms, long n, const char *what, Vd &X,
                  std::size_t &nr) {
  std::vector<Xcol> x;
  CK(evxdf(c, o, what, x));
  nr = x[0].v.size();
  if (n >= 0 && nr != sat<std::size_t>(n)) {
    return ckstop(c, "`%s` must hold covariates, one row per time (%d)", what, sat<int>(n));
  }
  X.assign(nr * terms.size(), 0.0);
  for (std::size_t q = 0; q < terms.size(); ++q) {
    const std::string &t = terms[q];
    int k = -1;
    for (std::size_t j = 0; k < 0 && j < x.size(); ++j) {
      if (x[j].nm == t && x[j].ty == 1) k = sat<int>(j);
    }
    for (std::size_t j = 0; k < 0 && j < x.size(); ++j) {
      if (x[j].ty != 1 && x[j].nm.size() < t.size() && t.compare(0, x[j].nm.size(), x[j].nm) == 0) k = sat<int>(j);
    }
    if (k < 0) return ckstop(c, "`%s` has no column for the term %s", what, t.c_str());
    const Xcol &col = x[sat<std::size_t>(k)];
    for (const Val &e : col.v) {
      if (xna(e) || (col.ty == 1 && !std::isfinite(xnum(e)))) {
        return ckstop(c, "column `%s` of `%s` must be finite, none missing", col.nm.c_str(), what);
      }
    }
    const std::string lv = t.substr(col.nm.size());
    for (std::size_t i = 0; i < nr; ++i) {
      std::string s;
      if (col.ty == 1) X[i + q * nr] = xnum(col.v[i]);
      else X[i + q * nr] = lab(col.v[i], s) && s == lv ? 1.0 : 0.0;
    }
  }
  return true;
}

// .evdep(): the first column (from 1) constant or dependent on those
// before it within the groups g (ng of them), 0 when none.
inline int evdep(const Vd &X, std::size_t n, std::size_t p, const std::vector<int> &g, std::size_t ng) {
  Vd q(X);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t h = 0; h < ng; ++h) {
      Vd v;
      for (std::size_t i = 0; i < n; ++i) {
        if (sat<std::size_t>(g[i]) == h) v.push_back(X[i + j * n]);
      }
      if (v.empty()) continue;
      const double m = nmean(v.data(), v.size());
      for (std::size_t i = 0; i < n; ++i) {
        if (sat<std::size_t>(g[i]) == h) q[i + j * n] = X[i + j * n] - m;
      }
    }
  }
  for (std::size_t j = 0; j < p; ++j) {
    Vd v(q.begin() + sat<std::ptrdiff_t>(j * n), q.begin() + sat<std::ptrdiff_t>((j + 1) * n));
    double tot = 0;
    for (double e : v) tot += e * e;
    for (std::size_t k = 0; k < j; ++k) {
      double s = 0;
      for (std::size_t i = 0; i < n; ++i) s += v[i] * q[i + k * n];
      for (std::size_t i = 0; i < n; ++i) v[i] -= s * q[i + k * n];
    }
    double s = 0;
    for (double e : v) s += e * e;
    if (!(s > 1e-12 * tot)) return sat<int>(j) + 1;
    for (std::size_t i = 0; i < n; ++i) q[i + j * n] = v[i] / std::sqrt(s);
  }
  return 0;
}

struct Cxd {
  Vd t1, t0, ev, w, X, mu, coef;
  std::vector<int> st, cl;
  std::vector<std::string> slev, nm;
  std::size_t n = 0, p = 0, ncl = 0;
  bool trunc = false, hascl = false, frozen = false;
};

// .cxset(): what does not change with the coefficients.
struct Cxs {
  std::vector<std::size_t> o1, o0, off, p1, p0, evr, jj;
  std::vector<int> es, ej;
  Vd et, dj, wd, fr, hw, nrisk;
  std::vector<std::size_t> pa, pb;
  std::size_t J = 0;
};
inline Cxs cxset(const Cxd &d, bool efron) {
  Cxs s;
  const std::size_t n = d.n;
  s.o1.resize(n);
  s.o0.resize(n);
  for (std::size_t i = 0; i < n; ++i) s.o1[i] = s.o0[i] = i;
  std::stable_sort(s.o1.begin(), s.o1.end(), [&d](std::size_t a, std::size_t b) {
    return d.st[a] != d.st[b] ? d.st[a] < d.st[b] : d.t1[a] > d.t1[b];
  });
  std::stable_sort(s.o0.begin(), s.o0.end(), [&d](std::size_t a, std::size_t b) {
    return d.st[a] != d.st[b] ? d.st[a] < d.st[b] : d.t0[a] > d.t0[b];
  });
  std::vector<std::pair<int, double>> key;
  for (std::size_t i = 0; i < n; ++i) {
    if (d.ev[i] != 1) continue;
    s.evr.push_back(i);
    key.emplace_back(d.st[i], d.t1[i]);
  }
  std::sort(key.begin(), key.end());
  key.erase(std::unique(key.begin(), key.end()), key.end());
  s.J = key.size();
  const std::size_t ns = d.slev.size();
  std::vector<std::size_t> cnt(ns, 0), base(ns + 1, 0);
  for (int g : d.st) ++cnt[sat<std::size_t>(g)];
  for (std::size_t g = 0; g < ns; ++g) base[g + 1] = base[g] + cnt[g];
  std::vector<Vd> t1s(ns), t0s(ns);
  for (std::size_t i = 0; i < n; ++i) {
    t1s[sat<std::size_t>(d.st[i])].push_back(d.t1[i]);
    t0s[sat<std::size_t>(d.st[i])].push_back(d.t0[i]);
  }
  for (std::size_t g = 0; g < ns; ++g) {
    std::sort(t1s[g].begin(), t1s[g].end());
    std::sort(t0s[g].begin(), t0s[g].end());
  }
  for (const auto &k : key) {
    const std::size_t g = sat<std::size_t>(k.first);
    s.es.push_back(k.first);
    s.et.push_back(k.second);
    const std::size_t c1 = cnt[g] - sat<std::size_t>(fint(k.second, t1s[g], true));
    const std::size_t c0 = cnt[g] - sat<std::size_t>(fint(k.second, t0s[g], true));
    s.off.push_back(base[g]);
    s.p1.push_back(base[g] + c1);
    s.p0.push_back(base[g] + c0);
    s.nrisk.push_back(double(c1) - double(c0));
  }
  s.ej.assign(n, -1);
  s.dj.assign(s.J, 0.0);
  s.wd.assign(s.J, 0.0);
  for (std::size_t i : s.evr) {
    const auto it = std::lower_bound(key.begin(), key.end(), std::make_pair(d.st[i], d.t1[i]));
    const int j = sat<int>(it - key.begin());
    s.ej[i] = j;
    s.dj[sat<std::size_t>(j)] += 1;
    s.wd[sat<std::size_t>(j)] += d.w[i];
  }
  for (std::size_t j = 0; j < s.J; ++j) {
    const std::size_t m = efron ? sat<std::size_t>(s.dj[j]) : 1;
    for (std::size_t q = 0; q < m; ++q) {
      s.jj.push_back(j);
      s.fr.push_back(efron ? double(q) / s.dj[j] : 0.0);
      s.hw.push_back(efron ? s.wd[j] / s.dj[j] : s.wd[j]);
    }
  }
  for (std::size_t b = 0; b < d.p; ++b) {
    for (std::size_t a = 0; a <= b; ++a) {
      s.pa.push_back(a);
      s.pb.push_back(b);
    }
  }
  return s;
}

// .cxev(): the log partial likelihood at b, its score and information,
// and per step of a tied time phi, the means m and the information iv.
struct Cxf {
  Vd b, U, I, eta, phi, m, iv;  // m: steps by p; iv: steps by pairs
  double ll = 0;
};
inline Cxf cxev(const Cxd &d, const Cxs &s, const Vd &b) {
  const std::size_t n = d.n, p = d.p, np = s.pa.size(), nv = 1 + p + np, K = s.jj.size(), J = s.J;
  Cxf f;
  f.b = b;
  f.eta.assign(n, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < n; ++i) f.eta[i] += d.X[i + j * n] * b[j];
  }
  Vd v(n * nv);
  for (std::size_t i = 0; i < n; ++i) {
    const double r = d.w[i] * std::exp(f.eta[i]);
    v[i] = r;
    for (std::size_t j = 0; j < p; ++j) v[i + (1 + j) * n] = r * d.X[i + j * n];
    for (std::size_t q = 0; q < np; ++q) v[i + (1 + p + q) * n] = r * d.X[i + s.pa[q] * n] * d.X[i + s.pb[q] * n];
  }
  // .cxsum(): sums over each risk set by differences of cumulative sums
  Vd S(J * nv, 0.0), cs(n + 1);
  for (std::size_t c = 0; c < nv; ++c) {
    cs[0] = 0;
    for (std::size_t i = 0; i < n; ++i) cs[i + 1] = cs[i] + v[s.o1[i] + c * n];
    for (std::size_t j = 0; j < J; ++j) S[j + c * J] = cs[s.p1[j]] - cs[s.off[j]];
    if (!d.trunc) continue;
    for (std::size_t i = 0; i < n; ++i) cs[i + 1] = cs[i] + v[s.o0[i] + c * n];
    for (std::size_t j = 0; j < J; ++j) S[j + c * J] = S[j + c * J] - (cs[s.p0[j]] - cs[s.off[j]]);
  }
  Vd D(J * nv, 0.0);
  for (std::size_t i : s.evr) {
    for (std::size_t c = 0; c < nv; ++c) D[sat<std::size_t>(s.ej[i]) + c * J] += v[i + c * n];
  }
  f.phi.resize(K);
  f.m.resize(K * p);
  f.iv.resize(K * np);
  f.I.assign(p * p, 0.0);
  f.U.assign(p, 0.0);
  Vd lg(K);
  for (std::size_t k = 0; k < K; ++k) {
    const std::size_t j = s.jj[k];
    auto A = [&](std::size_t c) { return S[j + c * J] - s.fr[k] * D[j + c * J]; };
    f.phi[k] = A(0);
    for (std::size_t q = 0; q < p; ++q) f.m[k + q * K] = A(1 + q) / f.phi[k];
    for (std::size_t q = 0; q < np; ++q) {
      f.iv[k + q * K] = s.hw[k] * (A(1 + p + q) / f.phi[k] - f.m[k + s.pa[q] * K] * f.m[k + s.pb[q] * K]);
    }
    lg[k] = s.hw[k] * std::log(f.phi[k]);
  }
  for (std::size_t q = 0; q < np; ++q) {
    double t = 0;
    for (std::size_t k = 0; k < K; ++k) t += f.iv[k + q * K];
    f.I[s.pa[q] + s.pb[q] * p] = f.I[s.pb[q] + s.pa[q] * p] = t;
  }
  Vd le;
  for (std::size_t i : s.evr) le.push_back(d.w[i] * f.eta[i]);
  f.ll = sum(le) - sum(lg);
  for (std::size_t q = 0; q < p; ++q) {
    double a = 0, b2 = 0;
    for (std::size_t i : s.evr) a += d.w[i] * d.X[i + q * n];
    for (std::size_t k = 0; k < K; ++k) b2 += s.hw[k] * f.m[k + q * K];
    f.U[q] = a - b2;
  }
  return f;
}

struct Cxn {
  Cxf f, f0;
  Vd v;
  bool hasv = false, sing = false;
  int iter = 0, conv = 0;
  std::vector<std::size_t> inf;
};
inline Vd mv(const Vd &M, const Vd &x) {
  const std::size_t p = x.size();
  Vd r(p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) r[i] += M[i + j * p] * x[j];
  }
  return r;
}

// .cxnr(): Newton-Raphson from 0 with step halving.
inline Cxn cxnr(const Cxd &d, const Cxs &s, int maxit, double tol) {
  Cxn r;
  const std::size_t p = d.p;
  r.f = r.f0 = cxev(d, s, Vd(p, 0.0));
  Vd v;
  while (r.iter < maxit && r.conv == 0) {
    if (!spdinv(r.f.I, sat<int>(p), v)) {
      r.sing = true;
      break;
    }
    ++r.iter;
    Vd st = mv(v, r.f.U);
    bool got = false;
    for (int h = 0; h <= 30 && !got; ++h) {
      Vd b(p);
      for (std::size_t j = 0; j < p; ++j) b[j] = r.f.b[j] + st[j];
      const Cxf g = cxev(d, s, b);
      if (std::isfinite(g.ll)) {
        if (std::fabs(g.ll - r.f.ll) <= tol * std::max(std::fabs(g.ll), 1.0)) {
          r.f = g;
          r.conv = 1;
          got = true;
        } else if (g.ll > r.f.ll) {
          r.f = g;
          got = true;
        }
      }
      if (!got) {
        for (double &e : st) e /= 2;
      }
    }
    if (!got) break;
  }
  r.hasv = spdinv(r.f.I, sat<int>(p), r.v);
  if (!r.hasv) {
    r.sing = true;
    r.conv = 0;
    for (std::size_t j = 0; j < p; ++j) {
      if (!(r.f.I[j + j * p] > 1e-8 * r.f0.I[j + j * p])) r.inf.push_back(j);
    }
  } else if (r.conv == 1) {
    const Vd st = mv(r.v, r.f.U);
    for (std::size_t j = 0; j < p; ++j) {
      const double a = std::fabs(st[j]);
      if (a > tol && a > std::sqrt(tol) * std::fabs(r.f.b[j])) r.inf.push_back(j);
    }
    if (!r.inf.empty()) r.conv = 0;
  } else {
    for (std::size_t j = 0; j < p; ++j) {
      double m2 = 0;
      for (std::size_t i = 0; i < d.n; ++i) m2 += d.X[i + j * d.n] * d.X[i + j * d.n];
      if (std::fabs(r.f.b[j]) * std::sqrt(m2 / double(d.n)) > 10) r.inf.push_back(j);
    }
  }
  return r;
}

// .cxres(): score residuals L (n by p, unweighted), Schoenfeld residuals
// (events by p, in the order of evr), H per event time.
struct Cxr {
  Vd L, sch, H;
};
inline Cxr cxres(const Cxd &d, const Cxs &s, const Cxf &f) {
  const std::size_t n = d.n, p = d.p, J = s.J, K = s.jj.size(), ne = s.evr.size();
  Cxr r;
  r.H.assign(J, 0.0);
  Vd M(J * p, 0.0), Hd(J, 0.0), Md(J * p, 0.0), mb(J * p, 0.0), nk(J, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    const std::size_t j = s.jj[k];
    const double h = s.hw[k] / f.phi[k];
    r.H[j] += h;
    Hd[j] += (1 - s.fr[k]) * h;
    nk[j] += 1;
    for (std::size_t q = 0; q < p; ++q) {
      const double hm = h * f.m[k + q * K];
      M[j + q * J] += hm;
      Md[j + q * J] += (1 - s.fr[k]) * hm;
      mb[j + q * J] += f.m[k + q * K];
    }
  }
  for (std::size_t j = 0; j < J; ++j) {
    for (std::size_t q = 0; q < p; ++q) mb[j + q * J] /= nk[j];
  }
  Vd cH(J + 1, 0.0), cM((J + 1) * p, 0.0);
  for (std::size_t j = 0; j < J; ++j) {
    cH[j + 1] = cH[j] + r.H[j];
    for (std::size_t q = 0; q < p; ++q) cM[j + 1 + q * (J + 1)] = cM[j + q * (J + 1)] + M[j + q * J];
  }
  // .cxrng()
  std::vector<std::size_t> lo(n, 0), hi(n, 0);
  std::size_t base = 0;
  for (std::size_t j0 = 0; j0 < J;) {
    std::size_t j1 = j0;
    while (j1 < J && s.es[j1] == s.es[j0]) ++j1;
    const Vd tg(s.et.begin() + sat<std::ptrdiff_t>(j0), s.et.begin() + sat<std::ptrdiff_t>(j1));
    for (std::size_t i = 0; i < n; ++i) {
      if (d.st[i] != s.es[j0]) continue;
      hi[i] = base + sat<std::size_t>(fint(d.t1[i], tg));
      lo[i] = base + sat<std::size_t>(fint(d.t0[i], tg));
    }
    base += j1 - j0;
    j0 = j1;
  }
  r.L.assign(n * p, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    double ah = cH[hi[i]] - cH[lo[i]];
    Vd am(p);
    for (std::size_t q = 0; q < p; ++q) am[q] = cM[hi[i] + q * (J + 1)] - cM[lo[i] + q * (J + 1)];
    if (s.ej[i] >= 0) {
      const std::size_t j = sat<std::size_t>(s.ej[i]);
      ah = ah - r.H[j] + Hd[j];
      for (std::size_t q = 0; q < p; ++q) am[q] = am[q] - M[j + q * J] + Md[j + q * J];
    }
    const double ee = std::exp(f.eta[i]);
    for (std::size_t q = 0; q < p; ++q) r.L[i + q * n] = -ee * (d.X[i + q * n] * ah - am[q]);
  }
  r.sch.assign(ne * p, 0.0);
  for (std::size_t e = 0; e < ne; ++e) {
    const std::size_t i = s.evr[e], j = sat<std::size_t>(s.ej[i]);
    for (std::size_t q = 0; q < p; ++q) {
      r.sch[e + q * ne] = d.X[i + q * n] - mb[j + q * J];
      r.L[i + q * n] += r.sch[e + q * ne];
    }
  }
  return r;
}

// .cxzph(): the test of proportional hazards.
inline Val cxzph(const Cxd &d, const Cxs &s, const Cxf &f, const Cxr &rs) {
  const std::size_t n = d.n, p = d.p, J = s.J, K = s.jj.size(), ne = s.evr.size(), np = s.pa.size();
  // .cxkm()
  Vd te;
  for (std::size_t i : s.evr) te.push_back(d.t1[i]);
  std::vector<int> jt;
  const Vd tm = uniq(te, jt);
  Vd dn(tm.size(), 0.0), t1s(d.t1), t0s(d.t0);
  for (int j : jt) dn[sat<std::size_t>(j)] += 1;
  std::sort(t1s.begin(), t1s.end());
  std::sort(t0s.begin(), t0s.end());
  Vd km1(tm.size() + 1, 1.0);
  for (std::size_t k = 0; k < tm.size(); ++k) {
    const double nr = double(n) - fint(tm[k], t1s, true) - (double(n) - fint(tm[k], t0s, true));
    km1[k + 1] = km1[k] * (1 - dn[k] / nr);
  }
  Vd g(J);
  double gs = 0, ds = 0;
  for (std::size_t j = 0; j < J; ++j) {
    const std::size_t k = sat<std::size_t>(std::lower_bound(tm.begin(), tm.end(), s.et[j]) - tm.begin());
    g[j] = 1 - km1[k];
    gs += g[j] * s.dj[j];
    ds += s.dj[j];
  }
  for (double &e : g) e -= gs / ds;
  const std::size_t P = 2 * p;
  Vd im(P * P, 0.0);
  for (std::size_t q = 0; q < np; ++q) {
    double a0 = 0, a1 = 0, a2 = 0;
    for (std::size_t k = 0; k < K; ++k) {
      const double ge = g[s.jj[k]], v = f.iv[k + q * K];
      a0 += v;
      a1 += ge * v;
      a2 += ge * ge * v;
    }
    const std::size_t a = s.pa[q], b = s.pb[q];
    im[a + b * P] = im[b + a * P] = a0;
    im[a + (b + p) * P] = im[b + (a + p) * P] = im[(a + p) + b * P] = im[(b + p) + a * P] = a1;
    im[(a + p) + (b + p) * P] = im[(b + p) + (a + p) * P] = a2;
  }
  Vd u(p, 0.0);
  for (std::size_t e = 0; e < ne; ++e) {
    const std::size_t i = s.evr[e];
    for (std::size_t q = 0; q < p; ++q) u[q] += d.w[i] * g[sat<std::size_t>(s.ej[i])] * rs.sch[e + q * ne];
  }
  auto one = [&](const std::vector<std::size_t> &ks) {
    std::vector<std::size_t> kk;
    for (std::size_t q = 0; q < p; ++q) kk.push_back(q);
    for (std::size_t k : ks) kk.push_back(p + k);
    const std::size_t m = kk.size();
    Vd sub(m * m), v;
    for (std::size_t a = 0; a < m; ++a) {
      for (std::size_t b = 0; b < m; ++b) sub[a + b * m] = im[kk[a] + kk[b] * P];
    }
    if (!spdinv(sub, sat<int>(m), v)) return double(NA);
    const std::size_t r = ks.size();
    Vd vv(r * r), uu(r);
    for (std::size_t a = 0; a < r; ++a) {
      uu[a] = u[ks[a]];
      for (std::size_t b = 0; b < r; ++b) vv[a + b * r] = v[(p + a) + (p + b) * m];
    }
    return quad(uu, vv);
  };
  std::vector<std::string> tn = d.nm;
  tn.push_back("GLOBAL");
  Vd ch, df, pv;
  std::vector<std::size_t> all;
  for (std::size_t q = 0; q < p; ++q) {
    ch.push_back(one({q}));
    df.push_back(1);
    all.push_back(q);
  }
  ch.push_back(one(all));
  df.push_back(double(p));
  for (std::size_t k = 0; k < ch.size(); ++k) pv.push_back(pchi(ch[k], df[k]));
  Frame z;
  z.str("term", tn);
  z.num("chisq", ch);
  z.num("df", df);
  z.num("p", pv);
  return z.o;
}

// .cxconc(): Harrell's concordance with its infinitesimal-jackknife
// standard error.
// note: every event against every row, O(events x rows); R's tree over
// the ranks of eta is O(n log n) and would serve files of 10^5 rows
inline Vd cxconc(const Cxd &d, const Cxs &s, const Vd &eta) {
  const std::size_t n = d.n;
  Vd m(n * 3, 0.0);
  for (std::size_t i : s.evr) {
    const double ti = d.t1[i];
    for (std::size_t j = 0; j < n; ++j) {
      const bool ok = d.st[j] == d.st[i] && d.t0[j] < ti && (d.t1[j] > ti || (d.t1[j] == ti && d.ev[j] == 0));
      if (!ok) continue;
      const int c = eta[j] < eta[i] ? 0 : (eta[j] > eta[i] ? 1 : 2);
      m[i + sat<std::size_t>(c) * n] += d.w[j];
      m[j + sat<std::size_t>(c) * n] += d.w[i];
    }
  }
  Vd a(n), b(n), t(n);
  for (std::size_t i = 0; i < n; ++i) {
    a[i] = d.w[i] * m[i];
    b[i] = d.w[i] * m[i + n];
    t[i] = d.w[i] * m[i + 2 * n];
  }
  const double con = sum(a) / 2, dis = sum(b) / 2, tie = sum(t) / 2, np = con + dis + tie;
  if (!(np > 0)) return {NA, NA, 0, 0, 0};
  const double sd = (con - dis) / np;
  Vd u(n);
  for (std::size_t i = 0; i < n; ++i) {
    u[i] = d.w[i] * ((m[i] - m[i + n]) - sd * (m[i] + m[i + n] + m[i + 2 * n])) / np;
  }
  if (d.hascl) {
    Vd uc(d.ncl, 0.0);
    for (std::size_t i = 0; i < n; ++i) uc[sat<std::size_t>(d.cl[i])] += u[i];
    u = uc;
  }
  Vd u2(u.size());
  for (std::size_t i = 0; i < u.size(); ++i) u2[i] = u[i] * u[i];
  return {(sd + 1) / 2, std::sqrt(sum(u2)) / 2, con, dis, tie};
}

// The baseline: strata, times, counts and the cumulative hazard.
struct Cxb {
  std::vector<std::string> st;
  Vd time, nrisk, nevent, haz;
  bool given = false;
};

// .cxbase(): a baseline given with the coefficients.
inline bool cxbase(Ctx &c, const Cxd &d, Cxb &b) {
  const Val &o = c["base"];
  if (!c.has("coef")) return ckstop(c, "`base` is read with `coef` only");
  const char *msg = "`base` must be a data frame with the columns `time` and `haz`: finite numbers, `haz` from 0";
  Ptab t;
  if (o.t != Val::OBJ || !pnldf(c, o, "base", t)) {
    c.err.clear();
    return ckstop(c, msg);
  }
  if (t.n == 0 || t.at("time") < 0 || t.at("haz") < 0) return ckstop(c, msg);
  Vd tm, hz;
  for (std::size_t i = 0; i < t.n; ++i) {
    const Val &a = t["time"][i], &h = t["haz"][i];
    if (a.t != Val::NUM || h.t != Val::NUM || !std::isfinite(a.n) || !std::isfinite(h.n) || h.n < 0) {
      return ckstop(c, msg);
    }
    tm.push_back(a.n);
    hz.push_back(h.n);
  }
  std::vector<std::string> st(t.n, "all");
  const bool hs = t.at("strata") >= 0;
  if (hs) {
    for (std::size_t i = 0; i < t.n; ++i) {
      if (!lab(t["strata"][i], st[i])) return ckstop(c, "`base` has no rows for a stratum of the data");
    }
    for (const std::string &g : d.slev) {
      if (std::find(st.begin(), st.end(), g) == st.end()) {
        return ckstop(c, "`base` has no rows for a stratum of the data");
      }
    }
  }
  std::vector<std::size_t> o2(t.n);
  for (std::size_t i = 0; i < t.n; ++i) o2[i] = i;
  std::stable_sort(o2.begin(), o2.end(), [&](std::size_t a, std::size_t b2) {
    return st[a] != st[b2] ? st[a] < st[b2] : tm[a] < tm[b2];
  });
  b = Cxb();
  b.given = true;
  for (std::size_t i : o2) {
    b.st.push_back(st[i]);
    b.time.push_back(tm[i]);
    b.haz.push_back(hz[i]);
    b.nrisk.push_back(NA);
    b.nevent.push_back(NA);
  }
  for (std::size_t i = 1; i < t.n; ++i) {
    const bool same = b.st[i] == b.st[i - 1];
    if (same && (b.haz[i] < b.haz[i - 1] || b.time[i] == b.time[i - 1])) {
      return ckstop(c, "`base` must have distinct times and `haz` not falling");
    }
  }
  return true;
}

inline Val cxbval(const Cxb &b) {
  Frame f;
  f.str("strata", b.st);
  f.num("time", b.time);
  f.num("nrisk", b.nrisk);
  f.num("nevent", b.nevent);
  f.num("haz", b.haz);
  Vd sv;
  for (double h : b.haz) sv.push_back(std::exp(-h));
  f.num("surv", sv);
  return f.o;
}

// .cxrisk(): absolute risk by the times at.
inline Val cxrisk(const Cxd &d, const Vd &b, const Cxb &bs, const Vd &at, const Vd *nx, std::size_t nnx) {
  const bool own = nx == nullptr;
  const std::size_t m = own ? d.n : nnx, p = d.p;
  Vd lp(m, 0.0);
  for (std::size_t i = 0; i < m; ++i) {
    for (std::size_t q = 0; q < p; ++q) {
      const double x = own ? d.X[i + q * m] + d.mu[q] : (*nx)[i + q * m];
      lp[i] += x * b[q];
    }
  }
  std::vector<std::string> lev;
  if (own) {
    lev = d.slev;
  } else {
    for (const std::string &g : bs.st) {
      if (std::find(lev.begin(), lev.end(), g) == lev.end()) lev.push_back(g);
    }
  }
  struct Row {
    std::string g;
    double row, time, lp, risk;
  };
  std::vector<Row> rows;
  for (std::size_t gi = 0; gi < lev.size(); ++gi) {
    const std::string &g = lev[gi];
    Vd bt, bh;
    for (std::size_t k = 0; k < bs.st.size(); ++k) {
      if (bs.st[k] == g) {
        bt.push_back(bs.time[k]);
        bh.push_back(bs.haz[k]);
      }
    }
    if (bt.empty()) {
      for (std::size_t k = 0; k < bs.st.size(); ++k) {
        if (bs.st[k] == "all") {
          bt.push_back(bs.time[k]);
          bh.push_back(bs.haz[k]);
        }
      }
    }
    for (std::size_t i = 0; i < m; ++i) {
      if (own && sat<std::size_t>(d.st[i]) != gi) continue;
      for (double a : at) {
        const int k = fint(a, bt);
        const double h = k == 0 ? 0 : bh[sat<std::size_t>(k) - 1];
        rows.push_back({g, double(i + 1), a, lp[i], 1 - std::exp(-h * std::exp(lp[i]))});
      }
    }
  }
  if (own) std::stable_sort(rows.begin(), rows.end(), [](const Row &a, const Row &b2) { return a.row < b2.row; });
  Frame f;
  std::vector<std::string> sg;
  Vd r1, r2, r3, r4;
  for (const Row &r : rows) {
    sg.push_back(r.g);
    r1.push_back(r.row);
    r2.push_back(r.time);
    r3.push_back(r.lp);
    r4.push_back(r.risk);
  }
  f.str("strata", sg);
  f.num("row", r1);
  f.num("time", r2);
  f.num("lp", r3);
  f.num("risk", r4);
  return f.o;
}

// .cxin()
inline bool cxin(Ctx &c, Cxd &d) {
  Nv tv;
  CK(cknum(c, c["time"], "time", tv, false, 0.0));
  d.t1 = tv.v;
  const std::size_t n = d.n = d.t1.size();
  CK(ev01(c, c["event"], "event", n, d.ev));
  bool any = false;
  for (double e : d.ev) any = any || e == 1;
  if (!any) return ckstop(c, "`event` has no events: every time is censored");
  d.frozen = c.has("coef");
  if (d.frozen) {
    const Val &o = c["coef"];
    bool ok = o.t == Val::OBJ && !o.a.empty();
    for (std::size_t j = 0; ok && j < o.a.size(); ++j) {
      ok = o.a[j].t == Val::NUM && std::isfinite(o.a[j].n) && !o.k[j].empty();
      for (std::size_t i = 0; ok && i < j; ++i) ok = o.k[i] != o.k[j];
    }
    if (!ok) return ckstop(c, "`coef` must be finite numbers named by distinct terms");
    d.nm = o.k;
    for (const Val &e : o.a) d.coef.push_back(e.n);
    std::size_t nr = 0;
    CK(cxnew(c, c["x"], d.nm, sat<long>(n), "x", d.X, nr));
  } else {
    CK(evx(c, c["x"], n, d.X, d.nm));
  }
  d.p = d.nm.size();
  d.t0.assign(n, -HUGE_VAL);
  d.trunc = c.has("start");
  if (d.trunc) {
    CK(evnum(c, "start", n, false, d.t0));
    for (std::size_t i = 0; i < n; ++i) {
      if (d.t0[i] >= d.t1[i]) return ckstop(c, "`start` must be below `time` in every row");
    }
  }
  d.w.assign(n, 1.0);
  if (c.has("w")) CK(evnum(c, "w", n, true, d.w));
  d.st.assign(n, 0);
  d.slev = {"all"};
  if (c.has("strata")) {
    Lb s;
    CK(eblab(c, c["strata"], "strata", n, s));
    d.st = s.code;
    d.slev = s.lev;
  }
  d.hascl = c.has("clus");
  if (d.hascl) {
    Lb s;
    CK(eblab(c, c["clus"], "clus", n, s));
    if (s.lev.size() < 2) return ckstop(c, "`clus` must have at least two clusters");
    d.cl = s.code;
    d.ncl = s.lev.size();
  }
  if (!d.frozen) {
    const int j = evdep(d.X, n, d.p, d.st, d.slev.size());
    if (j > 0) {
      return ckstop(c, "column `%s` of `x` is constant%s or a linear combination of the columns before it",
                    d.nm[sat<std::size_t>(j) - 1].c_str(), c.has("strata") ? " within strata" : "");
    }
  }
  d.mu.assign(d.p, 0.0);
  for (std::size_t q = 0; q < d.p; ++q) {
    d.mu[q] = nmean(d.X.data() + q * n, n);
    for (std::size_t i = 0; i < n; ++i) d.X[i + q * n] -= d.mu[q];
  }
  return true;
}


bool coxphr(Ctx &c, Val &out) {
  int ties = 0;
  CK(ckarg(c, "ties", {"efron", "breslow"}, ties));
  Cxd d;
  CK(cxin(c, d));
  double lv = 0;
  CK(evlev(c, lv));
  Nv mi, tl;
  CK(cknumd(c, "maxit", 30, mi, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "tol", 1e-12, tl, -HUGE_VAL, HUGE_VAL, true));
  const bool hat = c.has("at");
  Vd at;
  if (hat) {
    Nv a;
    CK(cknum(c, c["at"], "at", a, false, 0.0));
    at = a.v;
  }
  Vd nx;
  std::size_t nnx = 0;
  const bool hnx = c.has("newx");
  if (hnx) CK(cxnew(c, c["newx"], d.nm, -1, "newx", nx, nnx));
  Cxb gb;
  if (c.has("base")) CK(cxbase(c, d, gb));
  const Cxs s = cxset(d, ties == 0);
  const std::size_t n = d.n, p = d.p;
  {
    // .cxbig(): the log partial likelihood at 0 and its information are
    // proportional to the weights
    const Cxf z = cxev(d, s, Vd(p, 0.0));
    bool fin = std::isfinite(z.ll);
    for (double v : z.I) fin = fin && std::isfinite(v);
    if (!fin) return ckstop(c, "`w` is too large: the log partial likelihood overflows; divide `w` by a constant (the coefficients stay the same)");
  }
  Cxn f;
  if (!d.frozen) {
    f = cxnr(d, s, sat<int>(mi[0]), tl[0]);
    if (f.conv != 1) {
      std::string w = "coxphr: ";
      if (!f.inf.empty()) {
        std::string t;
        for (std::size_t k = 0; k < f.inf.size(); ++k) t += (k ? ", " : "") + d.nm[f.inf[k]];
        w += "the likelihood has no maximum in " + t +
             ": the coefficient runs to infinity (monotone likelihood); its estimate, standard error and Wald test "
             "mean nothing (`conv` is 0).";
      } else if (f.sing) {
        w += "the information matrix is not positive definite; the fit is not a maximum (`conv` is 0).";
      } else {
        w += "no convergence in " + std::to_string(f.iter) + " iterations (`conv` is 0).";
      }
      c.warn.push_back(w);
    }
  } else {
    f.f = cxev(d, s, d.coef);
    f.f0 = cxev(d, s, Vd(p, 0.0));
  }
  const Cxf &ft = f.f;
  const Cxr rs = cxres(d, s, ft);
  Vd nv = f.hasv ? f.v : Vd(p * p, NA), rv = nv;
  if (d.hascl) {
    Vd D(d.ncl * p, 0.0), E(d.ncl * p, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t q = 0; q < p; ++q) D[sat<std::size_t>(d.cl[i]) + q * d.ncl] += d.w[i] * rs.L[i + q * n];
    }
    for (std::size_t g = 0; g < d.ncl; ++g) {
      for (std::size_t q = 0; q < p; ++q) {
        for (std::size_t k = 0; k < p; ++k) E[g + q * d.ncl] += D[g + k * d.ncl] * nv[k + q * p];
      }
    }
    for (std::size_t a = 0; a < p; ++a) {
      for (std::size_t b = 0; b < p; ++b) {
        double t = 0;
        for (std::size_t g = 0; g < d.ncl; ++g) t += E[g + a * d.ncl] * E[g + b * d.ncl];
        rv[a + b * p] = t;
      }
    }
  }
  const double z = qn(1 - (1 - lv) / 2);
  Vd se(p), zz(p), pv(p), hr(p), lo(p), hi(p);
  for (std::size_t q = 0; q < p; ++q) {
    const double b = ft.b[q];
    se[q] = nav(std::sqrt(rv[q + q * p]));
    zz[q] = nav(b / se[q]);
    pv[q] = p2(zz[q]);
    hr[q] = std::exp(b);
    lo[q] = nav(std::exp(b - z * se[q]));
    hi[q] = nav(std::exp(b + z * se[q]));
  }
  out = vobj();
  Frame co;
  co.str("term", d.nm);
  co.num("est", ft.b);
  co.num("se", se);
  co.num("z", zz);
  co.num("p", pv);
  co.num("hr", hr);
  co.num("lo", lo);
  co.num("hi", hi);
  put(out, "coef", co.o);
  put(out, "loglik", vnmd({"null", "fit"}, {f.f0.ll, ft.ll}));
  if (!d.frozen) {
    Vd v0, vi;
    const double st[3] = {2 * (ft.ll - f.f0.ll), spdinv(f.f0.I, sat<int>(p), v0) ? quad(f.f0.U, v0) : NA,
                          spdinv(rv, sat<int>(p), vi) ? quad(ft.b, vi) : NA};
    Frame te;
    te.str("test", {"lr", "score", "wald"});
    te.num("stat", st, 3);
    te.num("df", Vd(3, double(p)));
    const Vd tp = {pchi(st[0], double(p)), pchi(st[1], double(p)), pchi(st[2], double(p))};
    te.num("p", tp);
    put(out, "test", te.o);
  } else {
    put(out, "test", Val());
  }
  put(out, "conc", vnmd({"c", "se", "con", "dis", "tie"}, cxconc(d, s, ft.eta)));
  put(out, "zph", d.frozen ? Val() : cxzph(d, s, ft, rs));
  Cxb fb;
  double mb = 0;
  for (std::size_t q = 0; q < p; ++q) mb += d.mu[q] * ft.b[q];
  const double sc = std::exp(-mb);
  double cum = 0;
  for (std::size_t j = 0; j < s.J; ++j) {
    if (j == 0 || s.es[j] != s.es[j - 1]) cum = 0;
    cum += rs.H[j];
    fb.st.push_back(d.slev[sat<std::size_t>(s.es[j])]);
    fb.time.push_back(s.et[j]);
    fb.nrisk.push_back(s.nrisk[j]);
    fb.nevent.push_back(s.dj[j]);
    fb.haz.push_back(cum * sc);
  }
  const Cxb &bs = gb.given ? gb : fb;
  put(out, "base", cxbval(bs));
  {
    const std::size_t ne = s.evr.size();
    std::vector<std::size_t> o(ne);
    for (std::size_t e = 0; e < ne; ++e) o[e] = e;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) {
      const std::size_t i = s.evr[a], j = s.evr[b];
      return d.st[i] != d.st[j] ? d.st[i] < d.st[j] : d.t1[i] < d.t1[j];
    });
    Frame sh;
    std::vector<std::string> sg;
    Vd stm;
    for (std::size_t e : o) {
      sg.push_back(d.slev[sat<std::size_t>(d.st[s.evr[e]])]);
      stm.push_back(d.t1[s.evr[e]]);
    }
    sh.str("strata", sg);
    sh.num("time", stm);
    for (std::size_t q = 0; q < p; ++q) {
      Vd v;
      for (std::size_t e : o) v.push_back(rs.sch[e + q * ne]);
      sh.num(d.nm[q].c_str(), v);
    }
    put(out, "sch", sh.o);
  }
  put(out, "var", vsq(rv, p));
  put(out, "nvar", vsq(nv, p));
  put(out, "lp", vvec(ft.eta));
  put(out, "means", vnmd(d.nm, d.mu));
  put(out, "risk", hat ? cxrisk(d, ft.b, bs, at, hnx ? &nx : nullptr, nnx) : Val());
  put(out, "n", vnum(double(n)));
  put(out, "nevent", vnum(double(s.evr.size())));
  put(out, "ncl", vnum(double(d.ncl)));
  put(out, "iter", vnum(d.frozen ? 0 : f.iter));
  put(out, "conv", d.frozen ? Val() : vnum(f.conv));
  put(out, "frozen", vbool(d.frozen));
  put(out, "ties", vstr(ties == 0 ? "efron" : "breslow"));
  put(out, "level", vnum(lv));
  return true;
}

// ---- dynprb ------------------------------------------------------------

struct Dpa {
  Vd y, Z;  // Z: rows by nz, columns
  std::vector<std::string> zn, notes;
  std::vector<int> p;  // person of each row, from 0
  std::size_t n = 0, nz = 0, ndrop = 0;
};

// .dpmills(): log Phi(z) and phi(z) / Phi(z), z cut at -35, and the
// curvature lam (lam + z) in (0, 1) at the same cut z.
inline void mills(double z, double &lp, double &lam, double &cc) {
  z = std::max(z, -35.0);
  lp = lpn(z);
  lam = std::exp(ldn(z) - lp);
  cc = lam * (lam + z);
}

// .dpin() with .dpper() and .dprows()
inline bool dpin(Ctx &c, Dpa &a) {
  Ptab t;
  CK(pnldf(c, c["d"], "d", t));
  std::string id, y, tm;
  CK(pnltxt(c, "id", nullptr, id));
  CK(pnltxt(c, "y", nullptr, y));
  CK(pnltxt(c, "time", "time", tm));
  std::vector<std::string> xn;
  if (c.has("x")) {
    const Val &o = c["x"];
    bool ok = true;
    if (o.t == Val::ARR) {
      for (const Val &e : o.a) {
        ok = ok && e.t == Val::STR;
        if (ok) xn.push_back(e.s);
      }
      ok = ok && !xn.empty();
    } else {
      ok = o.t == Val::STR;
      if (ok) xn.push_back(o.s);
    }
    for (std::size_t j = 0; ok && j < xn.size(); ++j) {
      for (std::size_t i = 0; i < j; ++i) ok = ok && xn[i] != xn[j];
    }
    if (!ok) return ckstop(c, "`x` must be distinct column names");
    for (const std::string &k : xn) {
      if (k == id || k == tm || k == y) return ckstop(c, "`x` must not name the `id`, `time` or `y` column");
    }
  }
  std::vector<std::string> all = {id, tm, y};
  all.insert(all.end(), xn.begin(), xn.end());
  CK(pnlcol(c, t, all));
  const std::size_t N = t.n;
  if (N == 0) return ckstop(c, "`d` has no rows");
  Vd tv(N), yv(N);
  for (std::size_t i = 0; i < N; ++i) {
    const Val &e = t[tm][i];
    if (t.type(tm) != 1 || e.t != Val::NUM || !std::isfinite(e.n)) {
      return ckstop(c, "`time` must name a column of numbers, none missing");
    }
    tv[i] = e.n;
  }
  for (std::size_t i = 0; i < N; ++i) {
    const Val &e = t[y][i];
    if (t.type(y) == 2 || e.t == Val::STR) return ckstop(c, "`y` must name a column of 0 and 1 (or NA)");
    if (e.t == Val::NUL) yv[i] = NA;
    else if (e.t == Val::BOOL) yv[i] = e.b;
    else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) yv[i] = e.n;
    else return ckstop(c, "`y` must name a column of 0 and 1 (or NA)");
  }
  std::vector<std::string> key(N);
  for (std::size_t i = 0; i < N; ++i) {
    if (t[id][i].t == Val::NUL) return ckstop(c, "`id` must have no missing values");
    key[i] = pkey(t[id][i]);
  }
  std::map<std::pair<std::string, double>, int> seen;
  std::map<std::string, int> pc;
  std::vector<int> per(N);
  for (std::size_t i = 0; i < N; ++i) {
    if (!seen.emplace(std::make_pair(key[i], tv[i]), 1).second) {
      return ckstop(c, "a person has two rows for one period");
    }
    per[i] = pc.emplace(key[i], sat<int>(pc.size())).first->second;
  }
  // the covariates
  const std::size_t nx = xn.size();
  Vd X(N * nx);
  for (std::size_t j = 0; j < nx; ++j) {
    if (t.type(xn[j]) != 1) return ckstop(c, "column `%s` of `x` must be finite numbers (or NA)", xn[j].c_str());
    for (std::size_t i = 0; i < N; ++i) {
      const Val &e = t[xn[j]][i];
      const double v = e.t == Val::NUL ? NA : xnum(e);
      if (std::isinf(v)) return ckstop(c, "column `%s` of `x` must be finite numbers (or NA)", xn[j].c_str());
      X[i + j * N] = v;
    }
  }
  // .dpper()
  std::vector<int> jj;
  const Vd u = uniq(tv, jj);
  if (u.size() < 2) return ckstop(c, "`time` must hold at least two periods");
  double st = HUGE_VAL;
  for (std::size_t k = 1; k < u.size(); ++k) st = std::min(st, u[k] - u[k - 1]);
  Vd kp(N);
  double worst = -1;
  std::size_t wi = 0;
  for (std::size_t i = 0; i < N; ++i) {
    const double k = (tv[i] - u[0]) / st, e = std::fabs(k - std::nearbyint(k));
    if (e > worst) {
      worst = e;
      wi = i;
    }
    kp[i] = std::nearbyint(k);
  }
  if (worst > 1e-8) {
    return ckstop(c,
                  "`time` must be equally spaced periods: the smallest gap is %s and %s is not a multiple of it "
                  "from %s",
                  rfmtv({st})[0].c_str(), rfmtv({tv[wi]})[0].c_str(), rfmtv({u[0]})[0].c_str());
  }
  // .dprows()
  std::vector<std::size_t> o(N);
  for (std::size_t i = 0; i < N; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a2, std::size_t b2) {
    return per[a2] != per[b2] ? per[a2] < per[b2] : kp[a2] < kp[b2];
  });
  const std::size_t np = pc.size();
  Vd y0(np, NA), lag(N, NA);
  std::vector<char> got(np, 0);
  for (std::size_t q = 0; q < N; ++q) {
    const std::size_t i = o[q];
    if (q > 0) {
      const std::size_t h = o[q - 1];
      if (per[h] == per[i] && kp[i] == kp[h] + 1) lag[q] = yv[h];
    }
    if (!std::isnan(yv[i]) && !got[sat<std::size_t>(per[i])]) {
      got[sat<std::size_t>(per[i])] = 1;
      y0[sat<std::size_t>(per[i])] = yv[i];
    }
  }
  std::vector<std::size_t> use;
  for (std::size_t q = 0; q < N; ++q) {
    const std::size_t i = o[q];
    bool ok = !std::isnan(yv[i]) && !std::isnan(lag[q]);
    for (std::size_t j = 0; ok && j < nx; ++j) ok = !std::isnan(X[i + j * N]);
    if (ok) use.push_back(q);
  }
  if (use.empty()) {
    return ckstop(c, "no row has its outcome, its covariates and the outcome of the period before observed");
  }
  const std::size_t m = use.size(), nc = 2 + 2 * nx;
  std::vector<int> pu(m);
  for (std::size_t r = 0; r < m; ++r) pu[r] = per[o[use[r]]];
  Vd Z0(m * nc);
  std::vector<std::string> nm0 = {"lag"};
  for (const std::string &k : xn) nm0.push_back(k);
  nm0.push_back("y0");
  for (const std::string &k : xn) nm0.push_back("m." + k);
  for (std::size_t r = 0; r < m; ++r) {
    const std::size_t i = o[use[r]];
    Z0[r] = lag[use[r]];
    for (std::size_t j = 0; j < nx; ++j) Z0[r + (1 + j) * m] = X[i + j * N];
    Z0[r + (1 + nx) * m] = y0[sat<std::size_t>(pu[r])];
  }
  for (std::size_t j = 0; j < nx; ++j) {
    std::map<int, Vd> g;
    for (std::size_t r = 0; r < m; ++r) g[pu[r]].push_back(Z0[r + (1 + j) * m]);
    std::map<int, double> mn;
    for (auto &e : g) mn[e.first] = nmean(e.second.data(), e.second.size());
    for (std::size_t r = 0; r < m; ++r) Z0[r + (2 + nx + j) * m] = mn[pu[r]];
  }
  // .dpdrop()
  std::vector<std::size_t> keep;
  for (std::size_t j = 0; j < nc; ++j) keep.push_back(j);
  const std::vector<int> one(m, 0);
  for (;;) {
    Vd S;
    for (std::size_t j : keep) S.insert(S.end(), Z0.begin() + sat<std::ptrdiff_t>(j * m), Z0.begin() + sat<std::ptrdiff_t>((j + 1) * m));
    const int j = evdep(S, m, keep.size(), one, 1);
    if (j == 0) break;
    const std::size_t kj = keep[sat<std::size_t>(j) - 1];
    if (kj == 0) return ckstop(c, "the lagged outcome is the same in every row that enters: nothing to estimate");
    if (kj <= nx) {
      return ckstop(c, "column `%s` of `x` is constant or a linear combination of the columns before it",
                    nm0[kj].c_str());
    }
    a.notes.push_back(nm0[kj] + " is constant or a combination of the other columns: left out");
    keep.erase(keep.begin() + j - 1);
  }
  // lag, the covariates, the intercept, then y0 and the means kept
  std::vector<int> cols;
  for (std::size_t j = 0; j <= nx; ++j) cols.push_back(sat<int>(j));
  cols.push_back(-1);
  for (std::size_t j : keep) {
    if (j > nx) cols.push_back(sat<int>(j));
  }
  a.nz = cols.size();
  a.Z.assign(m * a.nz, 1.0);
  for (std::size_t q = 0; q < a.nz; ++q) {
    if (cols[q] < 0) {
      a.zn.push_back("(Intercept)");
      continue;
    }
    a.zn.push_back(nm0[sat<std::size_t>(cols[q])]);
    for (std::size_t r = 0; r < m; ++r) a.Z[r + q * m] = Z0[r + sat<std::size_t>(cols[q]) * m];
  }
  a.y.resize(m);
  a.p.resize(m);
  std::map<int, int> pm;
  for (std::size_t r = 0; r < m; ++r) {
    a.y[r] = yv[o[use[r]]];
    a.p[r] = pm.emplace(pu[r], sat<int>(pm.size())).first->second;
  }
  a.n = pm.size();
  a.ndrop = np - a.n;
  return true;
}

inline double zrow(const Dpa &a, std::size_t r, const Vd &b) {
  const std::size_t m = a.y.size();
  double e = 0;
  for (std::size_t q = 0; q < a.nz; ++q) e += a.Z[r + q * m] * b[q];
  return e;
}

// .dppool(): the pooled probit; false without a finite maximum.
inline bool dppool(const Dpa &a, Vd &b, Vd &v, double &ll) {
  const std::size_t m = a.y.size(), nz = a.nz;
  b.assign(nz, 0.0);
  for (int it = 0; it < 100; ++it) {
    Vd I(nz * nz, 0.0), g(nz, 0.0), lps(m);
    for (std::size_t r = 0; r < m; ++r) {
      const double q = 2 * a.y[r] - 1, eta = zrow(a, r, b);
      double lp, lam, wt;
      mills(q * eta, lp, lam, wt);
      lam *= q;
      lps[r] = lp;
      for (std::size_t j = 0; j < nz; ++j) {
        g[j] += a.Z[r + j * m] * lam;
        for (std::size_t k = 0; k < nz; ++k) I[j + k * nz] += a.Z[r + j * m] * wt * a.Z[r + k * m];
      }
    }
    if (!spdinv(I, sat<int>(nz), v)) return false;
    const Vd st = mv(v, g);
    ll = sum(lps);
    double mx = 0;
    for (double e : st) mx = std::max(mx, std::fabs(e));
    if (mx < 1e-10) return true;
    double mb = 0;
    for (std::size_t j = 0; j < nz; ++j) {
      b[j] += st[j];
      mb = std::max(mb, std::fabs(b[j]));
    }
    if (mb > 30) return false;
  }
  return false;
}

// The Gauss-Hermite rule of n points for the weight exp(-x^2), nodes
// rising (Newton's method on the orthonormal recurrence).
// note: R finds the rule as eigenvalues (Golub-Welsch); both are exact to
// rounding, and the smallest weights, which differ in their last digits,
// carry nothing to the likelihood
inline void dpgh(int n, Vd &x, Vd &w) {
  const double pim4 = 0.7511255444649425;
  x.assign(sat<std::size_t>(n), 0.0);
  w.assign(sat<std::size_t>(n), 0.0);
  const int m = (n + 1) / 2;
  double z = 0;
  for (int i = 0; i < m; ++i) {
    if (i == 0) z = std::sqrt(double(2 * n + 1)) - 1.85575 * std::pow(double(2 * n + 1), -0.16667);
    else if (i == 1) z -= 1.14 * std::pow(double(n), 0.426) / z;
    else if (i == 2) z = 1.86 * z - 0.86 * x[0];
    else if (i == 3) z = 1.91 * z - 0.91 * x[1];
    else z = 2.0 * z - x[sat<std::size_t>(i - 2)];
    double pp = 0;
    for (int it = 0; it < 100; ++it) {
      double p1 = pim4, p2 = 0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = z * std::sqrt(2.0 / j) * p2 - std::sqrt(double(j - 1) / j) * p3;
      }
      pp = std::sqrt(2.0 * n) * p2;
      const double z1 = z;
      z = z1 - p1 / pp;
      if (std::fabs(z - z1) <= 1e-15 * std::max(1.0, std::fabs(z))) break;
    }
    x[sat<std::size_t>(i)] = z;
    x[sat<std::size_t>(n - 1 - i)] = -z;
    w[sat<std::size_t>(i)] = w[sat<std::size_t>(n - 1 - i)] = 2.0 / (pp * pp);
  }
  // x holds the nodes falling: turn them rising
  std::reverse(x.begin(), x.end());
  std::reverse(w.begin(), w.end());
}

struct Dpl {
  double ll = 0;
  Vd G, H;  // G: persons by k; H: k by k
};

// .dpll(): the likelihood by adaptive quadrature, scores and Hessian.
inline Dpl dpll(const Dpa &a, const Vd &par, const Vd &gx, const Vd &gw) {
  const std::size_t m = a.y.size(), n = a.n, nz = a.nz, k1 = nz + 1, K = gx.size();
  const double sg = par[nz];
  Vd mr(m), q(m);
  for (std::size_t r = 0; r < m; ++r) {
    mr[r] = zrow(a, r, par);
    q[r] = 2 * a.y[r] - 1;
  }
  // .dpmode()
  Vd u(n, 0.0), h(n, 1.0);
  for (int it = 0; it < 50; ++it) {
    Vd g1(n, 0.0), g2(n, 0.0);
    for (std::size_t r = 0; r < m; ++r) {
      const std::size_t i = sat<std::size_t>(a.p[r]);
      const double eta = mr[r] + sg * u[i];
      double lp, lam, cv;
      mills(q[r] * eta, lp, lam, cv);
      lam *= q[r];
      g1[i] += lam;
      g2[i] += cv;
    }
    double mx = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const double g = sg * g1[i] - u[i];
      h[i] = sg * sg * g2[i] + 1;
      const double st = g / h[i];
      u[i] += st;
      mx = std::max(mx, std::fabs(st));
    }
    if (mx < 1e-10) break;
  }
  Vd s(n), U(n * K);
  for (std::size_t i = 0; i < n; ++i) {
    s[i] = 1 / std::sqrt(h[i]);
    for (std::size_t k = 0; k < K; ++k) U[i + k * n] = u[i] + std::sqrt(2.0) * s[i] * gx[k];
  }
  Vd lam(m * K), cc(m * K), lw(n * K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    for (std::size_t r = 0; r < m; ++r) {
      const std::size_t i = sat<std::size_t>(a.p[r]);
      const double eta = mr[r] + sg * U[i + k * n];
      double lp, l, cv;
      mills(q[r] * eta, lp, l, cv);
      l *= q[r];
      lam[r + k * m] = l;
      cc[r + k * m] = cv;
      lw[i + k * n] += lp;
    }
  }
  Dpl f;
  Vd pk(n * K), li(n);
  for (std::size_t i = 0; i < n; ++i) {
    double mx = -HUGE_VAL;
    for (std::size_t k = 0; k < K; ++k) {
      const double x = U[i + k * n];
      lw[i + k * n] = lw[i + k * n] - x * x / 2 +
                      ((std::log(std::sqrt(2.0) * s[i]) - 1.8378770664093454836 / 2) + (std::log(gw[k]) + gx[k] * gx[k]));
      mx = std::max(mx, lw[i + k * n]);
    }
    double t = 0;
    for (std::size_t k = 0; k < K; ++k) t += std::exp(lw[i + k * n] - mx);
    li[i] = mx + std::log(t);
    for (std::size_t k = 0; k < K; ++k) pk[i + k * n] = std::exp(lw[i + k * n] - li[i]);
  }
  f.ll = sum(li);
  // S: persons by nodes by k1
  Vd S(n * K * k1, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    for (std::size_t r = 0; r < m; ++r) {
      const std::size_t i = sat<std::size_t>(a.p[r]);
      const double l = lam[r + k * m];
      for (std::size_t j = 0; j < nz; ++j) S[i + k * n + j * n * K] += l * a.Z[r + j * m];
      S[i + k * n + nz * n * K] += l;
    }
    for (std::size_t i = 0; i < n; ++i) S[i + k * n + nz * n * K] *= U[i + k * n];
  }
  f.G.assign(n * k1, 0.0);
  for (std::size_t j = 0; j < k1; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      double t = 0;
      for (std::size_t k = 0; k < K; ++k) t += pk[i + k * n] * S[i + k * n + j * n * K];
      f.G[i + j * n] = t;
    }
  }
  f.H.assign(k1 * k1, 0.0);
  Vd rc(m, 0.0), ru(m, 0.0), ru2(m, 0.0);
  for (std::size_t r = 0; r < m; ++r) {
    const std::size_t i = sat<std::size_t>(a.p[r]);
    for (std::size_t k = 0; k < K; ++k) {
      const double v = pk[i + k * n] * cc[r + k * m], x = U[i + k * n];
      rc[r] += v;
      ru[r] += v * x;
      ru2[r] += v * x * x;
    }
  }
  for (std::size_t j = 0; j < nz; ++j) {
    for (std::size_t l = 0; l < nz; ++l) {
      double t = 0;
      for (std::size_t r = 0; r < m; ++r) t += a.Z[r + j * m] * rc[r] * a.Z[r + l * m];
      f.H[j + l * k1] = -t;
    }
    double t = 0;
    for (std::size_t r = 0; r < m; ++r) t += a.Z[r + j * m] * ru[r];
    f.H[j + nz * k1] = f.H[nz + j * k1] = -t;
  }
  f.H[nz + nz * k1] = -sum(ru2);
  for (std::size_t j = 0; j < k1; ++j) {
    for (std::size_t l = 0; l <= j; ++l) {
      double t1 = 0, t2 = 0;
      for (std::size_t k = 0; k < K; ++k) {
        for (std::size_t i = 0; i < n; ++i) t1 += pk[i + k * n] * S[i + k * n + j * n * K] * S[i + k * n + l * n * K];
      }
      for (std::size_t i = 0; i < n; ++i) t2 += f.G[i + j * n] * f.G[i + l * n];
      const double v = t1 - t2;
      f.H[j + l * k1] += v;
      if (l < j) f.H[l + j * k1] += v;
    }
  }
  return f;
}

inline Vd colsum(const Vd &G, std::size_t n, std::size_t k) {
  Vd r(k, 0.0);
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t i = 0; i < n; ++i) r[j] += G[i + j * n];
  }
  return r;
}
inline Vd negm(const Vd &H) {
  Vd r(H);
  for (double &e : r) e = -e;
  return r;
}
inline Vd gtg(const Vd &G, std::size_t n, std::size_t k) {
  Vd r(k * k, 0.0);
  for (std::size_t a = 0; a < k; ++a) {
    for (std::size_t b = 0; b < k; ++b) {
      double t = 0;
      for (std::size_t i = 0; i < n; ++i) t += G[i + a * n] * G[i + b * n];
      r[a + b * k] = t;
    }
  }
  return r;
}

// .dpape(): the average partial effect of the lagged outcome, gradient.
inline double dpape(const Dpa &a, const Vd &b, double sg, Vd *grad) {
  const std::size_t m = a.y.size(), nz = a.nz;
  const double sc = 1 / std::sqrt(1 + sg * sg);
  Vd e(m), gb(nz, 0.0), gs(m), f1s(m);
  for (std::size_t r = 0; r < m; ++r) {
    const double m0 = zrow(a, r, b) - b[0] * a.Z[r], m1 = m0 + b[0];
    const double f1 = std::exp(ldn(m1 * sc)), f0 = std::exp(ldn(m0 * sc));
    e[r] = pn(m1 * sc) - pn(m0 * sc);
    for (std::size_t j = 0; j < nz; ++j) gb[j] += (f1 - f0) * sc * a.Z[r + j * m];
    f1s[r] = f1 * sc;
    gs[r] = f1 * m1 - f0 * m0;
  }
  if (grad != nullptr) {
    grad->assign(nz + 1, 0.0);
    for (std::size_t j = 0; j < nz; ++j) (*grad)[j] = gb[j] / double(m);
    (*grad)[0] = nmean(f1s.data(), m);
    (*grad)[nz] = nmean(gs.data(), m) * (-sg * sc * sc * sc);
  }
  return nmean(e.data(), m);
}

bool dynprb(Ctx &c, Val &out) {
  Dpa a;
  CK(dpin(c, a));
  Nv nqv, mi, tl;
  CK(cknumd(c, "nq", 12, nqv, 2, 200, false, true));
  const int nq = sat<int>(nqv[0]);
  double lv = 0;
  CK(evlev(c, lv));
  CK(cknumd(c, "maxit", 100, mi, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "tol", 1e-8, tl, -HUGE_VAL, HUGE_VAL, true));
  Vd b0, v0;
  double ll0 = 0;
  if (!dppool(a, b0, v0, ll0)) {
    return ckstop(c, "the pooled probit has no finite maximum: the outcome is predicted perfectly by the columns");
  }
  const std::size_t nz = a.nz, k1 = nz + 1, n = a.n;
  // .dpfit()
  Vd gx, gw;
  dpgh(nq, gx, gw);
  Vd par(k1);
  for (std::size_t j = 0; j < nz; ++j) par[j] = b0[j] * std::sqrt(1.25);
  par[nz] = 0.5;
  Dpl f = dpll(a, par, gx, gw);
  int iter = 0, conv = 0;
  const int maxit = sat<int>(mi[0]);
  while (iter < maxit && conv == 0) {
    ++iter;
    Vd v;
    if (!spdinv(negm(f.H), sat<int>(k1), v) && !spdinv(gtg(f.G, n, k1), sat<int>(k1), v)) break;
    Vd st = mv(v, colsum(f.G, n, k1));
    double mx = 0;
    for (double e : st) mx = std::max(mx, std::fabs(e));
    if (mx < tl[0]) conv = 1;
    const bool small = mx < 1e-3;
    bool got = false;
    for (int h = 0; h <= 20 && !got; ++h) {
      Vd np(k1);
      for (std::size_t j = 0; j < k1; ++j) np[j] = par[j] + st[j];
      Dpl g = dpll(a, np, gx, gw);
      if (std::isfinite(g.ll) && (small || g.ll > f.ll)) {
        par = np;
        f = g;
        got = true;
      } else {
        for (double &e : st) e /= 2;
      }
    }
    if (!got) break;
  }
  if (par[nz] < 0) {
    par[nz] = -par[nz];
    for (std::size_t i = 0; i < n; ++i) f.G[i + nz * n] = -f.G[i + nz * n];
    for (std::size_t j = 0; j < nz; ++j) {
      f.H[nz + j * k1] = -f.H[nz + j * k1];
      f.H[j + nz * k1] = -f.H[j + nz * k1];
    }
  }
  Vd g2x, g2w;
  dpgh(2 * nq, g2x, g2w);
  const Dpl f2 = dpll(a, par, g2x, g2w);
  Vd v, v2;
  const bool hv = spdinv(negm(f.H), sat<int>(k1), v);
  double qchk = NA;
  if (hv && spdinv(negm(f2.H), sat<int>(k1), v2)) {
    const Vd st = mv(v2, colsum(f2.G, n, k1));
    qchk = 0;
    for (std::size_t j = 0; j < k1; ++j) qchk = std::max(qchk, std::fabs(st[j]) / std::sqrt(v[j + j * k1]));
  }
  // .dpwarn()
  if (!std::isnan(qchk) && qchk > 0.01) {
    char b[64];
    std::snprintf(b, sizeof b, "%.2g", qchk);
    c.warn.push_back("dynprb: with " + std::to_string(2 * nq) + " quadrature points an estimate moves by " +
                     rfmt(std::strtod(b, nullptr)) + " standard errors; raise `nq`" +
                     (conv != 1 ? " (`conv` is 0)" : "") + ".");
  } else if (conv != 1 || !hv) {
    c.warn.push_back(std::string("dynprb: the likelihood was not maximised (`conv` is 0): ") +
                     (!hv ? "the information matrix is not positive definite."
                          : "no step raised it, or the iterations ran out."));
  }
  // .dpout()
  if (!hv) v.assign(k1 * k1, NA);
  const Vd B = gtg(f.G, n, k1);
  Vd rv(k1 * k1, 0.0), vb(k1 * k1, 0.0);
  for (std::size_t i = 0; i < k1; ++i) {
    for (std::size_t j = 0; j < k1; ++j) {
      for (std::size_t k = 0; k < k1; ++k) vb[i + j * k1] += v[i + k * k1] * B[k + j * k1];
    }
  }
  for (std::size_t i = 0; i < k1; ++i) {
    for (std::size_t j = 0; j < k1; ++j) {
      for (std::size_t k = 0; k < k1; ++k) rv[i + j * k1] += vb[i + k * k1] * v[k + j * k1];
    }
  }
  std::vector<std::string> nm = a.zn;
  nm.push_back("sigma");
  const double z = qn(1 - (1 - lv) / 2);
  Vd se(k1), rse(k1), zs(k1), pv(k1), lo(k1), hi(k1);
  for (std::size_t j = 0; j < k1; ++j) {
    se[j] = nav(std::sqrt(v[j + j * k1]));
    rse[j] = nav(std::sqrt(rv[j + j * k1]));
    zs[j] = j == nz ? NA : nav(par[j] / se[j]);
    pv[j] = p2(zs[j]);
    lo[j] = nav(par[j] - z * se[j]);
    hi[j] = nav(par[j] + z * se[j]);
  }
  out = vobj();
  Frame co;
  co.str("term", nm);
  co.num("est", par);
  co.num("se", se);
  co.num("rse", rse);
  co.num("z", zs);
  co.num("p", pv);
  co.num("lo", lo);
  co.num("hi", hi);
  put(out, "coef", co.o);
  Vd gr;
  const Vd bb(par.begin(), par.begin() + sat<std::ptrdiff_t>(nz));
  const double ae = dpape(a, bb, par[nz], &gr);
  const double ase = nav(std::sqrt(quad(gr, v))), arse = nav(std::sqrt(quad(gr, rv)));
  put(out, "ape", vnmd({"est", "se", "rse", "lo", "hi", "pool"},
                       {ae, ase, arse, nav(ae - z * ase), nav(ae + z * ase), dpape(a, b0, 0, nullptr)}));
  Frame po;
  po.str("term", a.zn);
  po.num("est", b0);
  Vd ps;
  for (std::size_t j = 0; j < nz; ++j) ps.push_back(std::sqrt(v0[j + j * nz]));
  po.num("se", ps);
  put(out, "pool", po.o);
  // a difference at the rounding of the log-likelihoods is no difference
  double lr = 2 * (f.ll - ll0);
  if (lr <= 1e-10 * std::max(1.0, std::fabs(ll0))) lr = 0;
  const double sg = par[nz];
  put(out, "stat", vnmd({"loglik", "loglik0", "lr", "plr", "sigma", "rho", "nq", "qchk", "iter", "conv", "n",
                         "nobs", "ndrop"},
                        {f.ll, ll0, lr, lr > 0 ? pchi(lr, 1) / 2 : 1, sg, sg * sg / (1 + sg * sg), double(nq), qchk,
                         double(iter), double(conv), double(n), double(a.y.size()), double(a.ndrop)}));
  put(out, "var", vsq(v, k1));
  put(out, "rvar", vsq(rv, k1));
  put(out, "notes", a.notes.size() == 1 ? vstr(a.notes[0]) : vstrs(a.notes));
  put(out, "level", vnum(lv));
  return true;
}

}  // namespace ev
