// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Risk assessment (R/rsk*.R): the confusion table read both ways, the cut
// for a cost ratio or a cap, reweighting to equal base rates, group
// cut-offs, the accuracy-fairness frontier, integer risk scores and the
// TRIPOD checklist. Each entry mirrors the R function of its name: the
// same checks in the same order with the same words, the same formulas.
// Random draws come from the splitmix64 stream below, not from R's
// generator, so a bootstrap interval agrees with R's in distribution, not
// draw by draw.

namespace rk {

const double NaN = std::numeric_limits<double>::quiet_NaN();

// splitmix64 (Steele, Lea and Flood 2014): uniforms on [0, 1).
struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  double u() {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z ^= z >> 31;
    return static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0);
  }
};

// .rklab(): labels, none missing, n of them (any number when n is 0).
bool labv(Ctx &c, const Val &o, const char *nm, std::size_t n, std::vector<std::string> &s) {
  s.clear();
  if (o.t == Val::NUL || o.t == Val::OBJ) return c.fail("`%s` must be a vector of labels, one per case.", nm);
  if (o.t == Val::ARR) {
    for (const Val &e : o.a) {
      if (e.t == Val::ARR || e.t == Val::OBJ) {
        return c.fail("`%s` must be a vector of labels, one per case.", nm);
      }
    }
    if (o.a.empty()) return c.fail("`%s` must hold at least one case.", nm);
  }
  if (!alabs(o, s)) return c.fail("`%s` must have no missing values.", nm);
  if (n > 0 && s.size() != n) {
    return c.fail("`%s` must have one value per case (%d), not %d.", nm, sat<int>(n), sat<int>(s.size()));
  }
  return true;
}

// .rkord(): the distinct labels sorted byte by byte.
std::vector<std::string> ord(std::vector<std::string> s) {
  std::sort(s.begin(), s.end(),
            [](const std::string &a, const std::string &b) { return std::strcmp(a.c_str(), b.c_str()) < 0; });
  s.erase(std::unique(s.begin(), s.end()), s.end());
  return s;
}

// The codes from 0 of labels among sorted levels.
std::vector<int> code(const std::vector<std::string> &s, const std::vector<std::string> &lev) {
  std::vector<int> k(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    k[i] = sat<int>(std::find(lev.begin(), lev.end(), s[i]) - lev.begin());
  }
  return k;
}

// .rkgrp(): the group of each case and the group labels; one group,
// "all", when the argument is left out.
bool grpv(Ctx &c, std::size_t n, std::vector<int> &g, std::vector<std::string> &lev) {
  if (!c.has("grp")) {
    g.assign(n, 0);
    lev = {"all"};
    return true;
  }
  std::vector<std::string> s;
  CK(labv(c, c["grp"], "grp", n, s));
  lev = ord(s);
  g = code(s, lev);
  return true;
}

// .rklvl(): the level as a normal quantile.
bool klvl(Ctx &c, double &level, double &z) {
  level = 0.95;
  if (c.has("level")) {
    const Val &o = c["level"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::NUM || !std::isfinite(e->n)) return c.fail("`level` must be a single number.");
    level = e->n;
  }
  if (level <= 0 || level >= 1) return c.fail("`level` must be strictly between 0 and 1.");
  z = qnorm(0.5 + 0.5 * level);
  return true;
}

// One finite number with a default; lo <= value <= hi.
bool numd(Ctx &c, const char *nm, double def, double lo, double hi, double &v) {
  v = def;
  if (c.has(nm)) {
    const Val &o = c[nm];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::NUM || !std::isfinite(e->n)) return c.fail("`%s` must be a single number.", nm);
    v = e->n;
  }
  if (v < lo || v > hi) {
    if (std::isfinite(hi)) {
      return c.fail("`%s` must be between %s and %s.", nm, rfmt(lo).c_str(), rfmt(hi).c_str());
    }
    return c.fail("`%s` must be at least %s.", nm, rfmt(lo).c_str());
  }
  return true;
}

// A whole number with a default.
bool intd(Ctx &c, const char *nm, double def, double lo, double hi, int &r) {
  double v = 0.0;
  CK(numd(c, nm, def, lo, hi, v));
  if (v != std::floor(v)) return c.fail("`%s` must be a whole number.", nm);
  r = sat<int>(v);
  return true;
}

// .rkbase(): the base group as a position from 0.
bool basev(Ctx &c, const std::vector<std::string> &lev, int &b) {
  b = 0;
  if (!c.has("base")) return true;
  const Val &o = c["base"];
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  std::string s;
  if (!lab(*e, s)) return c.fail("`base` must be one group's label or position.");
  const auto it = std::find(lev.begin(), lev.end(), s);
  if (it != lev.end()) {
    b = sat<int>(it - lev.begin());
    return true;
  }
  if (e->t == Val::NUM && e->n == std::floor(e->n) && e->n >= 1 && e->n <= static_cast<double>(lev.size())) {
    b = sat<int>(e->n) - 1;
    return true;
  }
  return c.fail("`base` must be one group's label or position, not %s.", s.c_str());
}

// The seed of a function that draws: needed outside R.
bool seedv(Ctx &c, std::uint64_t &s) {
  unsigned int u = 0;
  CK(seed(c, u));
  s = u;
  return true;
}

// Wilson score limits of x / m; NaN when m is 0.
void wil(double x, double m, double z, double &lo, double &hi) {
  if (m == 0) {
    lo = hi = NaN;
    return;
  }
  const double ctr = (x + z * z / 2) / (m + z * z);
  const double h = z / (m + z * z) * std::sqrt(x * (m - x) / m + z * z / 4);
  lo = std::max(0.0, ctr - h);
  hi = std::min(1.0, ctr + h);
}

// Newcombe's hybrid score limits of x1 / m1 - x2 / m2.
void nwc(double x1, double m1, double x2, double m2, double z, double &lo, double &hi) {
  double l1, u1, l2, u2;
  wil(x1, m1, z, l1, u1);
  wil(x2, m2, z, l2, u2);
  const double p1 = x1 / m1, p2 = x2 / m2, d = p1 - p2;
  lo = d - std::sqrt((p1 - l1) * (p1 - l1) + (u2 - p2) * (u2 - p2));
  hi = d + std::sqrt((u1 - p1) * (u1 - p1) + (p2 - l2) * (p2 - l2));
}

// Quantile type 7 of sorted v at p.
double q7(const std::vector<double> &v, double p) {
  const double h = (static_cast<double>(v.size()) - 1) * p;
  const std::size_t i = sat<std::size_t>(std::floor(h));
  if (i + 1 >= v.size()) return v.back();
  return v[i] + (h - static_cast<double>(i)) * (v[i + 1] - v[i]);
}

// .rkpct(): percentile limits of the finite values of v.
void pct(std::vector<double> v, double z, double &lo, double &hi) {
  v.erase(std::remove_if(v.begin(), v.end(), [](double x) { return !std::isfinite(x); }), v.end());
  if (v.empty()) {
    lo = hi = NaN;
    return;
  }
  std::sort(v.begin(), v.end());
  const double a = clab_pnorm(-z);
  lo = q7(v, a);
  hi = q7(v, 1 - a);
}

// .rkstat(): the statistics of a K x K table n (column-major, rows the
// outcome) under loss l: base, use, cacc, facc, skill by class, the
// share n_ab / (n_ab + n_ba) of each pair a < b, acc, loss, lossk, skill.
std::vector<double> stat(const std::vector<double> &n, const std::vector<double> &l, int k) {
  const std::size_t K = sat<std::size_t>(k);
  std::vector<double> rs(K, 0.0), cs(K, 0.0), s;
  double tot = 0.0, dg = 0.0, ls = 0.0;
  for (std::size_t a = 0; a < K; ++a) {
    for (std::size_t b = 0; b < K; ++b) {
      const double v = n[a + K * b];
      rs[a] += v;
      cs[b] += v;
      tot += v;
      ls += v * l[a + K * b];
    }
    dg += n[a + K * a];
  }
  for (std::size_t a = 0; a < K; ++a) s.push_back(rs[a] / tot);
  for (std::size_t a = 0; a < K; ++a) s.push_back(cs[a] / tot);
  for (std::size_t a = 0; a < K; ++a) s.push_back(n[a + K * a] / rs[a]);
  for (std::size_t a = 0; a < K; ++a) s.push_back(n[a + K * a] / cs[a]);
  for (std::size_t a = 0; a < K; ++a) s.push_back(1 - (1 - n[a + K * a] / cs[a]) / (1 - rs[a] / tot));
  for (std::size_t a = 0; a < K; ++a) {
    for (std::size_t b = a + 1; b < K; ++b) s.push_back(n[a + K * b] / (n[a + K * b] + n[b + K * a]));
  }
  double lk = HUGE_VAL;
  for (std::size_t b = 0; b < K; ++b) {
    double t = 0.0;
    for (std::size_t a = 0; a < K; ++a) t += rs[a] * l[a + K * b];
    lk = std::min(lk, t);
  }
  ls /= tot;
  lk /= tot;
  s.push_back(dg / tot);
  s.push_back(ls);
  s.push_back(lk);
  s.push_back(1 - ls / lk);
  return s;
}

// .rkbt(): nb multinomial resamples of the table, the statistics of each
// (one vector per replicate).
std::vector<std::vector<double>> boot(const std::vector<double> &n, const std::vector<double> &l, int k, int nb,
                                      Rng &r) {
  double tot = 0.0;
  for (double v : n) tot += v;
  std::vector<double> cum(n.size());
  double acc = 0.0;
  for (std::size_t j = 0; j < n.size(); ++j) cum[j] = (acc += n[j]) / tot;
  cum.back() = 1.0;
  const std::size_t m = sat<std::size_t>(tot);
  std::vector<std::vector<double>> out;
  for (int b = 0; b < nb; ++b) {
    kutil::intr(16384.0);  // a replicate: the host may ask to stop
    std::vector<double> d(n.size(), 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      const std::size_t j = sat<std::size_t>(std::upper_bound(cum.begin(), cum.end(), r.u()) - cum.begin());
      d[std::min(j, n.size() - 1)] += 1;
    }
    out.push_back(stat(d, l, k));
  }
  return out;
}

// The statistic j of every replicate.
std::vector<double> rowof(const std::vector<std::vector<double>> &bt, std::size_t j) {
  std::vector<double> v(bt.size());
  for (std::size_t b = 0; b < bt.size(); ++b) v[b] = bt[b][j];
  return v;
}

// .rkloss(): the loss matrix, the 0-1 loss when left out.
bool lossv(Ctx &c, int k, std::vector<double> &l) {
  const std::size_t K = sat<std::size_t>(k);
  if (!c.has("loss")) {
    l.assign(K * K, 1.0);
    for (std::size_t a = 0; a < K; ++a) l[a + K * a] = 0.0;
    return true;
  }
  int nr = 0, nc = 0;
  int d[2] = {-1, -1};
  if (!shape(c["loss"], 2, d, 0)) {
    return c.fail("`loss` must be a %d x %d matrix, one row and column per class.", k, k);
  }
  CK(nmat(c, c["loss"], "loss", nr, nc, l));
  for (double v : l) {
    if (v < 0) return c.fail("`loss` must be at least 0.");
  }
  if (nr != k || nc != k) return c.fail("`loss` must be a %d x %d matrix, one row and column per class.", k, k);
  bool pos = false;
  for (std::size_t a = 0; a < K; ++a) {
    if (l[a + K * a] != 0) return c.fail("`loss` must be 0 on its diagonal (a correct forecast).");
  }
  for (double v : l) pos = pos || v > 0;
  if (!pos) return c.fail("`loss` must have a positive entry.");
  return true;
}

void rep(std::vector<std::string> &v, const std::string &s, std::size_t n) { v.insert(v.end(), n, s); }

bool cnftab(Ctx &c, Val &out) {
  std::vector<std::string> ys, ps, glev;
  CK(labv(c, c["y"], "y", 0, ys));
  const std::size_t n = ys.size();
  CK(labv(c, c["pred"], "pred", n, ps));
  std::vector<int> g;
  CK(grpv(c, n, g, glev));
  double level = 0.0, z = 0.0;
  CK(klvl(c, level, z));
  int nb = 0;
  CK(intd(c, "nboot", 0, 0, 1e6, nb));
  std::vector<std::string> all(ys);
  all.insert(all.end(), ps.begin(), ps.end());
  const std::vector<std::string> lev = ord(all);
  const int k = sat<int>(lev.size());
  const std::size_t K = lev.size(), G = glev.size(), np = K * (K - 1) / 2;
  std::vector<double> l;
  CK(lossv(c, k, l));
  int b0 = 0;
  CK(basev(c, glev, b0));
  std::uint64_t sd = 0;
  if (nb > 0) CK(seedv(c, sd));
  const std::vector<int> yc = code(ys, lev), pc = code(ps, lev);
  std::vector<std::vector<double>> tab(G, std::vector<double>(K * K, 0.0));
  for (std::size_t i = 0; i < n; ++i) {
    tab[sat<std::size_t>(g[i])][sat<std::size_t>(yc[i]) + K * sat<std::size_t>(pc[i])] += 1;
  }
  Rng rng(sd);
  std::vector<std::vector<std::vector<double>>> bts(G);
  if (nb > 0) {
    for (std::size_t q = 0; q < G; ++q) bts[q] = boot(tab[q], l, k, nb, rng);
  }
  // cls, pair and sum: one block per group
  static const char *const cn[] = {"base", "use", "cacc", "facc", "skill"};
  std::vector<std::string> cg, cc, pg, pa, pb, sg;
  std::vector<double> cnn, cnf, cerr, ferr, fpt, pnab, pnba, prat, plo, phi;
  std::vector<double> cv[5], clo[5], chi[5], sv[4], slo[4], shi[4], sn;
  for (std::size_t q = 0; q < G; ++q) {
    const std::vector<double> &t = tab[q];
    const std::vector<double> s = stat(t, l, k);
    std::vector<double> rs(K, 0.0), cs(K, 0.0);
    double tot = 0.0, dg = 0.0;
    for (std::size_t a = 0; a < K; ++a) {
      for (std::size_t b = 0; b < K; ++b) {
        rs[a] += t[a + K * b];
        cs[b] += t[a + K * b];
        tot += t[a + K * b];
      }
      dg += t[a + K * a];
    }
    auto lim = [&](std::size_t j, double x, double m, bool wl, double &lo, double &hi) {
      if (nb > 0) {
        pct(rowof(bts[q], j), z, lo, hi);
      } else if (wl) {
        wil(x, m, z, lo, hi);
      } else {
        lo = hi = NaN;
      }
    };
    rep(cg, glev[q], K);
    for (std::size_t a = 0; a < K; ++a) {
      cc.push_back(lev[a]);
      cnn.push_back(rs[a]);
      cnf.push_back(cs[a]);
      const double x[5] = {rs[a], cs[a], t[a + K * a], t[a + K * a], 0.0};
      const double m[5] = {tot, tot, rs[a], cs[a], 0.0};
      for (std::size_t j = 0; j < 5; ++j) {
        double lo, hi;
        lim(j * K + a, x[j], m[j], j < 4, lo, hi);
        cv[j].push_back(s[j * K + a]);
        clo[j].push_back(lo);
        chi[j].push_back(hi);
      }
      cerr.push_back(1 - s[2 * K + a]);
      ferr.push_back(1 - s[3 * K + a]);
      fpt.push_back((cs[a] - t[a + K * a]) / t[a + K * a]);
    }
    std::size_t j = 5 * K;
    for (std::size_t a = 0; a < K; ++a) {
      for (std::size_t b = a + 1; b < K; ++b, ++j) {
        const double ab = t[a + K * b], ba = t[b + K * a];
        double lo, hi;
        lim(j, ab, ab + ba, true, lo, hi);
        pg.push_back(glev[q]);
        pa.push_back(lev[a]);
        pb.push_back(lev[b]);
        pnab.push_back(ab);
        pnba.push_back(ba);
        prat.push_back(ab / ba);
        plo.push_back(lo / (1 - lo));
        // ba = 0 < ab: the upper limit of the share is 1 and the ratio Inf
        // (computed, 1 - hi was 0 or one rounding unit by the processor)
        phi.push_back(ba == 0 && ab > 0 ? HUGE_VAL : hi / (1 - hi));
      }
    }
    const std::size_t e = 5 * K + np;
    sg.push_back(glev[q]);
    sn.push_back(tot);
    for (std::size_t w = 0; w < 4; ++w) {
      double lo, hi;
      lim(e + w, dg, tot, w == 0, lo, hi);
      sv[w].push_back(s[e + w]);
      slo[w].push_back(lo);
      shi[w].push_back(hi);
    }
  }
  out = vobj();
  if (c.has("grp")) {
    Val tl = vobj();
    for (std::size_t q = 0; q < G; ++q) put(tl, glev[q].c_str(), vmat(tab[q], k, k));
    put(out, "tab", tl);
  } else {
    put(out, "tab", vmat(tab[0], k, k));
  }
  Frame fc;
  fc.str("group", cg);
  fc.str("class", cc);
  fc.num("n", cnn);
  fc.num("nf", cnf);
  for (std::size_t j = 0; j < 4; ++j) {
    fc.num(cn[j], cv[j]);
    fc.num((std::string(cn[j]) + "lo").c_str(), clo[j]);
    fc.num((std::string(cn[j]) + "hi").c_str(), chi[j]);
  }
  fc.num("cerr", cerr);
  fc.num("ferr", ferr);
  fc.num("fpt", fpt);
  fc.num("skill", cv[4]);
  fc.num("skilllo", clo[4]);
  fc.num("skillhi", chi[4]);
  put(out, "cls", fc.o);
  Frame fp;
  fp.str("group", pg);
  fp.str("a", pa);
  fp.str("b", pb);
  fp.num("nab", pnab);
  fp.num("nba", pnba);
  fp.num("ratio", prat);
  fp.num("lo", plo);
  fp.num("hi", phi);
  put(out, "pair", fp.o);
  Frame fs;
  fs.str("group", sg);
  fs.num("n", sn);
  fs.num("acc", sv[0]);
  fs.num("acclo", slo[0]);
  fs.num("acchi", shi[0]);
  std::vector<double> er(sv[0]);
  for (double &v : er) v = 1 - v;
  fs.num("err", er);
  fs.num("loss", sv[1]);
  fs.num("losslo", slo[1]);
  fs.num("losshi", shi[1]);
  fs.num("lossk", sv[2]);
  fs.num("skill", sv[3]);
  fs.num("skilllo", slo[3]);
  fs.num("skillhi", shi[3]);
  put(out, "sum", fs.o);
  if (G > 1) {
    static const char *const st[] = {"base", "use", "cacc", "facc"};
    std::vector<std::string> dg, ds, dc;
    std::vector<double> de, dlo, dhi;
    auto cnt = [&](std::size_t q, std::size_t w, std::size_t a, double &x, double &m) {
      const std::vector<double> &t = tab[q];
      double r = 0.0, cl = 0.0, tot = 0.0;
      for (std::size_t u = 0; u < K; ++u) {
        r += t[a + K * u];
        cl += t[u + K * a];
        for (std::size_t v = 0; v < K; ++v) tot += t[u + K * v];
      }
      x = w == 0 ? r : (w == 1 ? cl : t[a + K * a]);
      m = w < 2 ? tot : (w == 2 ? r : cl);
    };
    const std::size_t B = sat<std::size_t>(b0);
    for (std::size_t q = 0; q < G; ++q) {
      if (q == B) continue;
      for (std::size_t w = 0; w < 4; ++w) {
        for (std::size_t a = 0; a < K; ++a) {
          double x1, m1, x2, m2, lo, hi;
          cnt(q, w, a, x1, m1);
          cnt(B, w, a, x2, m2);
          if (nb > 0) {
            std::vector<double> u = rowof(bts[q], w * K + a);
            const std::vector<double> v = rowof(bts[B], w * K + a);
            for (std::size_t r = 0; r < u.size(); ++r) u[r] -= v[r];
            pct(u, z, lo, hi);
          } else {
            nwc(x1, m1, x2, m2, z, lo, hi);
          }
          dg.push_back(glev[q]);
          ds.push_back(st[w]);
          dc.push_back(lev[a]);
          de.push_back(x1 / m1 - x2 / m2);
          dlo.push_back(lo);
          dhi.push_back(hi);
        }
      }
    }
    Frame fd;
    fd.str("group", dg);
    fd.str("stat", ds);
    fd.str("class", dc);
    fd.num("est", de);
    fd.num("lo", dlo);
    fd.num("hi", dhi);
    put(out, "dif", fd.o);
  } else {
    put(out, "dif", Val());
  }
  put(out, "lev", unbox(vstrs(lev)));
  put(out, "base", vstr(glev[sat<std::size_t>(b0)]));
  put(out, "ci", vstr(nb > 0 ? "bootstrap" : "wilson"));
  put(out, "level", vnum(level));
  put(out, "nboot", vnum(nb));
  return true;
}

// .rkscr(): finite numbers, one per case (n of them when n > 0), in the
// words of .cknum().
bool scrv(Ctx &c, const Val &o, const char *nm, std::size_t n, std::vector<double> &v) {
  v.clear();
  if (o.t == Val::NUL) return c.fail("`%s` must be numeric, got NULL.", nm);
  auto one1 = [&v](const Val &e) {
    if (e.t == Val::NUM) v.push_back(e.n);
    else if (e.t == Val::NUL) v.push_back(NaN);
    else return false;
    return true;
  };
  bool ok = true, mat = false;
  if (o.t == Val::ARR) {
    for (const Val &e : o.a) {
      if (e.t == Val::ARR) mat = true;
      else ok = ok && one1(e);
    }
  } else {
    ok = one1(o);
  }
  if (mat) return c.fail("`%s` must be a vector, one value per case.", nm);
  if (!ok) return c.fail("`%s` must be numeric, got character.", nm);
  if (v.empty()) return c.fail("`%s` must have at least one value.", nm);
  for (double x : v) {
    if (!std::isfinite(x)) return c.fail("`%s` must be finite, with no missing values.", nm);
  }
  if (n > 0 && v.size() != n) {
    return c.fail("`%s` must have one value per case (%d), not %d.", nm, sat<int>(n), sat<int>(v.size()));
  }
  return true;
}

// .rkbin(): 0 or 1, n of them; with both, each present.
bool binv(Ctx &c, const Val &o, const char *nm, std::size_t n, bool both, std::vector<int> &y) {
  CK(bin01(c, o, nm, n, y));
  if (both) {
    int s = 0;
    for (int v : y) s += v;
    if (s == 0 || s == sat<int>(n)) return c.fail("`%s` must hold both outcomes, 0 and 1.", nm);
  }
  return true;
}

// A positive number or left out (has false).
bool posd(Ctx &c, const char *nm, bool &has, double &v) {
  has = c.has(nm);
  if (!has) return true;
  CK(numd(c, nm, 0.0, -HUGE_VAL, HUGE_VAL, v));
  if (v <= 0) return c.fail("`%s` must be positive.", nm);
  return true;
}

// The candidate cuts of cstcut(): index 0 is -Inf, index j the j-th
// distinct score; weighted counts of the rule "score > cut".
struct Path {
  std::vector<double> tp, fp, fn, tn;
  std::vector<char> can;
};

// .rkpath(): j the index from 0 of each case's score among the m distinct
// scores, w the case weights.
Path path(const std::vector<int> &j, std::size_t m, const std::vector<int> &y, const std::vector<double> &w) {
  std::vector<double> pos(m, 0.0), neg(m, 0.0);
  for (std::size_t i = 0; i < j.size(); ++i) (y[i] ? pos : neg)[sat<std::size_t>(j[i])] += w[i];
  double P = 0.0, N = 0.0;
  for (std::size_t k = 0; k < m; ++k) {
    P += pos[k];
    N += neg[k];
  }
  Path p;
  double cp = 0.0, cn = 0.0;
  for (std::size_t k = 0; k <= m; ++k) {
    if (k > 0) {
      cp += pos[k - 1];
      cn += neg[k - 1];
    }
    p.tp.push_back(P - cp);
    p.fp.push_back(N - cn);
    p.fn.push_back(cp);
    p.tn.push_back(cn);
    p.can.push_back(k == 0 || pos[k - 1] + neg[k - 1] > 0);
  }
  return p;
}

// .rkpick(): the index of the chosen cut (-1 when none qualifies) and
// whether the cap changed it. mthd 0 ratio, 1 cost, 2 bayes, 3 cap.
int pickc(const Path &p, const std::vector<double> &u, int mthd, double ratio, bool hcap, double cap, bool &capped) {
  const std::size_t m = p.tp.size();
  const double n = p.tp[0] + p.fp[0];
  capped = false;
  // the share flagged, rounded to a double as R stores it before comparing
  // (with excess precision, x87, 3 / 10 unrounded is above the double 0.3)
  auto use = [&](std::size_t k) -> double {
    const double v = (p.tp[k] + p.fp[k]) / n;
    return v;
  };
  auto ok = [&](std::size_t k) { return p.can[k] && (!hcap || use(k) <= cap); };
  if (mthd == 3) {
    for (std::size_t k = 0; k < m; ++k) {
      if (ok(k)) return sat<int>(k);
    }
    return -1;
  }
  if (mthd == 2) {
    std::size_t k = 0;
    const double pb = 1 / (1 + ratio);
    for (double x : u) k += x <= pb;
    if (!hcap || use(k) <= cap) return sat<int>(k);
    capped = true;
    for (std::size_t q = k + 1; q < m; ++q) {
      if (ok(q)) return sat<int>(q);
    }
    return -1;
  }
  auto crit = [&](std::size_t k) {
    return mthd == 0 ? std::fabs(std::log(p.fp[k] / p.fn[k]) - std::log(ratio)) : p.fp[k] + ratio * p.fn[k];
  };
  auto last = [&](bool free) {
    int best = -1;
    double bv = HUGE_VAL;
    for (std::size_t k = 0; k < m; ++k) {
      if (!(free ? p.can[k] != 0 : ok(k))) continue;
      const double v = crit(k);
      if (!std::isfinite(v)) continue;
      if (best < 0 || v <= bv) {
        best = sat<int>(k);
        bv = v;
      }
    }
    return best;
  };
  const int i = last(false);
  capped = i >= 0 && i != last(true);
  return i;
}

// .rkrule(): use, tpr, fpr, ppv, npv, fp / (fp + fn), fp / (fp + tp), loss.
void rule(double tp, double fp, double tn, double fn, double r, double *o) {
  const double n = tp + fp + tn + fn;
  o[0] = (tp + fp) / n;
  o[1] = tp / (tp + fn);
  o[2] = fp / (fp + tn);
  o[3] = tp / (tp + fp);
  o[4] = tn / (tn + fn);
  o[5] = fp / (fp + fn);
  o[6] = fp / (fp + tp);
  o[7] = (fp + r * fn) / n;
}

// .rkcnt(): tp, fp, tn, fn of "score > cut" for all cases (row 0) and for
// each of the G groups when G > 1.
std::vector<double> cntc(const std::vector<double> &s, const std::vector<int> &y, const std::vector<int> &g,
                         std::size_t G, double cut, const std::vector<double> &w) {
  const std::size_t R = G > 1 ? G + 1 : 1;
  std::vector<double> c4(R * 4, 0.0);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const bool f = s[i] > cut;
    const std::size_t k = f ? (y[i] ? 0 : 1) : (y[i] ? 3 : 2);
    c4[k] += w[i];
    if (G > 1) c4[(sat<std::size_t>(g[i]) + 1) * 4 + k] += w[i];
  }
  return c4;
}

// Quantile type 1 (an order statistic) of sorted v at p.
double q1(const std::vector<double> &v, double p) {
  const double np = static_cast<double>(v.size()) * p;
  double j = std::floor(np + 4 * std::numeric_limits<double>::epsilon());
  if (np > j + 4 * std::numeric_limits<double>::epsilon()) j += 1;
  const std::size_t i = j < 1 ? 0 : sat<std::size_t>(j) - 1;
  return v[std::min(i, v.size() - 1)];
}

bool cstcut(Ctx &c, Val &out) {
  std::vector<double> s;
  CK(scrv(c, c["score"], "score", 0, s));
  const std::size_t n = s.size();
  std::vector<int> y;
  CK(binv(c, c["y"], "y", n, true, y));
  bool hr = false, hcap = c.has("cap");
  double r = 1.0, cap = 1.0;
  CK(posd(c, "ratio", hr, r));
  if (hcap) CK(numd(c, "cap", 1.0, 0.0, 1.0, cap));
  std::vector<int> g;
  std::vector<std::string> glev;
  CK(grpv(c, n, g, glev));
  double level = 0.0, z = 0.0;
  CK(klvl(c, level, z));
  int nb = 0;
  CK(intd(c, "nboot", 0, 0, 1e6, nb));
  if (!hr && !hcap) return c.fail("give `ratio`, `cap` or both.");
  static const char *const mn[] = {"ratio", "cost", "bayes", "cap"};
  int mthd = 3;
  if (hr) CK(pickd(c, "mthd", mn, 3, 0, mthd));
  std::vector<double> u(s);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  if (mthd == 2 && (u.front() < 0 || u.back() > 1)) {
    return c.fail("`score` must be probabilities in [0, 1] for mthd = \"bayes\".");
  }
  std::uint64_t sd = 0;
  if (nb > 0) CK(seedv(c, sd));
  const std::size_t m = u.size(), G = glev.size(), R = G > 1 ? G + 1 : 1;
  std::vector<int> j(n);
  for (std::size_t i = 0; i < n; ++i) j[i] = sat<int>(std::lower_bound(u.begin(), u.end(), s[i]) - u.begin());
  const double r1 = hr ? r : 1.0, cb = hr ? 1 / (1 + r) : NaN;
  auto val = [&](int i, bool capped) {
    if (mthd == 2 && !capped) return cb;
    return i == 0 ? -HUGE_VAL : u[sat<std::size_t>(i) - 1];
  };
  const std::vector<double> w1(n, 1.0);
  const Path p = path(j, m, y, w1);
  bool capped = false;
  const int i0 = pickc(p, u, mthd, r, hcap, cap, capped);
  if (i0 < 0) return c.fail("no cut leaves both false positives and false negatives.");
  const double cut = val(i0, capped);
  const std::vector<double> cnt = cntc(s, y, g, G, cut, w1);
  auto stats = [&](const std::vector<double> &c4) {
    std::vector<double> o(R * 8);
    for (std::size_t q = 0; q < R; ++q) {
      rule(c4[q * 4], c4[q * 4 + 1], c4[q * 4 + 2], c4[q * 4 + 3], r1, &o[q * 8]);
    }
    return o;
  };
  auto od = [](double v) { return v / (1 - v); };
  static const char *const sn[] = {"use", "tpr", "fpr", "ppv", "npv", "fpfn", "fpt", "loss"};
  std::vector<std::string> gl = {"all"};
  if (G > 1) gl.insert(gl.end(), glev.begin(), glev.end());
  auto frame = [&](const std::vector<double> &o, Frame &f) {
    for (std::size_t k = 0; k < 8; ++k) {
      std::vector<double> col(R);
      for (std::size_t q = 0; q < R; ++q) col[q] = k == 5 || k == 6 ? od(o[q * 8 + k]) : o[q * 8 + k];
      f.num(sn[k], col);
    }
  };
  double cl = NaN, ch = NaN;
  Val vlo, vhi;
  if (nb > 0) {
    Rng rng(sd);
    std::vector<double> cv;
    std::vector<std::vector<double>> bt(R * 8);
    std::vector<double> w(n);
    for (int b = 0; b < nb; ++b) {
      kutil::intr(16384.0);  // a replicate: the host may ask to stop
      std::fill(w.begin(), w.end(), 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        w[std::min(sat<std::size_t>(rng.u() * static_cast<double>(n)), n - 1)] += 1;
      }
      bool cp = false;
      const int ib = pickc(path(j, m, y, w), u, mthd, r, hcap, cap, cp);
      if (ib < 0) continue;
      const double cb1 = val(ib, cp);
      cv.push_back(cb1);
      const std::vector<double> o = stats(cntc(s, y, g, G, cb1, w));
      for (std::size_t k = 0; k < R * 8; ++k) bt[k].push_back(o[k]);
    }
    std::vector<double> lo(R * 8), hi(R * 8);
    for (std::size_t k = 0; k < R * 8; ++k) pct(bt[k], z, lo[k], hi[k]);
    Frame fl, fh;
    fl.str("group", gl);
    fh.str("group", gl);
    frame(lo, fl);
    frame(hi, fh);
    vlo = fl.o;
    vhi = fh.o;
    if (!cv.empty()) {
      std::sort(cv.begin(), cv.end());
      const double a = clab_pnorm(-z);
      cl = q1(cv, a);
      ch = q1(cv, 1 - a);
    }
  }
  out = vobj();
  put(out, "cut", vnum(cut));
  put(out, "cutlo", vnum(cl));
  put(out, "cuthi", vnum(ch));
  put(out, "capped", vbool(capped));
  put(out, "bayes", vnum(cb));
  Frame ft;
  ft.str("group", gl);
  static const char *const cn4[] = {"tp", "fp", "tn", "fn"};
  std::vector<double> col(R);
  for (std::size_t q = 0; q < R; ++q) col[q] = cnt[q * 4] + cnt[q * 4 + 1] + cnt[q * 4 + 2] + cnt[q * 4 + 3];
  ft.num("n", col);
  for (std::size_t k = 0; k < 4; ++k) {
    for (std::size_t q = 0; q < R; ++q) col[q] = cnt[q * 4 + k];
    ft.num(cn4[k], col);
  }
  frame(stats(cnt), ft);
  put(out, "tab", ft.o);
  put(out, "lo", vlo);
  put(out, "hi", vhi);
  Frame fp;
  std::vector<double> cuts(m + 1), use(m + 1), ff(m + 1), ls(m + 1);
  std::vector<int> okv(m + 1);
  for (std::size_t k = 0; k <= m; ++k) {
    cuts[k] = k == 0 ? -HUGE_VAL : u[k - 1];
    use[k] = (p.tp[k] + p.fp[k]) / static_cast<double>(n);
    ff[k] = p.fp[k] / p.fn[k];
    ls[k] = (p.fp[k] + r1 * p.fn[k]) / static_cast<double>(n);
    okv[k] = !hcap || use[k] <= cap;
  }
  fp.num("cut", cuts);
  fp.num("tp", p.tp);
  fp.num("fp", p.fp);
  fp.num("tn", p.tn);
  fp.num("fn", p.fn);
  fp.num("use", use);
  fp.num("fpfn", ff);
  fp.num("loss", ls);
  fp.lgl("ok", okv.data(), okv.size());
  put(out, "path", fp.o);
  put(out, "mthd", vstr(mn[mthd]));
  put(out, "ratio", vnum(hr ? r : NaN));
  put(out, "cap", vnum(hcap ? cap : NaN));
  put(out, "level", vnum(level));
  put(out, "nboot", vnum(nb));
  return true;
}

// .rkgtab(): the table of a 0/1 forecast by group.
Val gtab(const std::vector<int> &y, const std::vector<int> &pr, const std::vector<int> &g,
         const std::vector<std::string> &glev) {
  const std::size_t G = glev.size();
  std::vector<double> c4(G * 4, 0.0);
  for (std::size_t i = 0; i < y.size(); ++i) {
    c4[sat<std::size_t>(g[i]) * 4 + (pr[i] ? (y[i] ? 0 : 1) : (y[i] ? 3 : 2))] += 1;
  }
  static const char *const nm[] = {"n", "base", "use", "tpr", "fpr", "fnr", "ppv", "npv", "fpfn"};
  std::vector<double> col[9];
  for (std::size_t q = 0; q < G; ++q) {
    const double tp = c4[q * 4], fp = c4[q * 4 + 1], tn = c4[q * 4 + 2], fn = c4[q * 4 + 3], n = tp + fp + tn + fn;
    const double v[9] = {n,  (tp + fn) / n,  (tp + fp) / n,  tp / (tp + fn), fp / (fp + tn),
                         fn / (tp + fn), tp / (tp + fp), tn / (tn + fn), fp / fn};
    for (std::size_t k = 0; k < 9; ++k) col[k].push_back(v[k]);
  }
  Frame f;
  f.str("group", glev);
  for (std::size_t k = 0; k < 9; ++k) f.num(nm[k], col[k]);
  return f.o;
}

bool eqbase(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["y"]);
  if (n == 0) return c.fail("`y` must hold at least one case.");
  std::vector<int> y;
  CK(binv(c, c["y"], "y", n, false, y));
  if (!c.has("grp")) return c.fail("`grp` must be a vector of labels, one per case.");
  std::vector<int> g;
  std::vector<std::string> glev;
  CK(grpv(c, n, g, glev));
  std::vector<double> w(n, 1.0);
  if (c.has("w")) {
    std::vector<double> t;
    CK(scrv(c, c["w"], "w", 0, t));
    for (double v : t) {
      if (v <= 0) return c.fail("`w` must be positive.");
    }
    CK(scrv(c, c["w"], "w", n, w));
  }
  const bool ht = c.has("target"), hf = c.has("ref");
  if (ht && hf) return c.fail("give `target` or `ref`, not both.");
  const std::size_t G = glev.size();
  std::vector<double> wg(G, 0.0), wy(G, 0.0);
  double sw = 0.0, swy = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t q = sat<std::size_t>(g[i]);
    wg[q] += w[i];
    wy[q] += w[i] * y[i];
    sw += w[i];
    swy += w[i] * y[i];
  }
  std::vector<double> pg(G);
  for (std::size_t q = 0; q < G; ++q) pg[q] = wy[q] / wg[q];
  double ps = swy / sw;
  if (ht) {
    CK(numd(c, "target", 0.0, -HUGE_VAL, HUGE_VAL, ps));
  } else if (hf) {
    const Val &o = c["ref"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    std::string s;
    const auto it = lab(*e, s) ? std::find(glev.begin(), glev.end(), s) : glev.end();
    if (it == glev.end()) return c.fail("`ref` must be the label of one group.");
    ps = pg[sat<std::size_t>(it - glev.begin())];
  }
  if (ps <= 0 || ps >= 1) {
    return c.fail("the target base rate must be strictly between 0 and 1, not %s.", rfmt(ps).c_str());
  }
  for (std::size_t q = 0; q < G; ++q) {
    if (pg[q] <= 0 || pg[q] >= 1) {
      return c.fail("group %s has base rate %s: it cannot be moved to %s.", glev[q].c_str(), rfmt(pg[q]).c_str(),
                    rfmt(ps).c_str());
    }
  }
  std::vector<double> fp(G), fq(G), ws(n), ng(G, 0.0), s1(G, 0.0), s2(G, 0.0), sy(G, 0.0), t1(G, 0.0), t2(G, 0.0);
  for (std::size_t q = 0; q < G; ++q) {
    fp[q] = ps / pg[q];
    fq[q] = (1 - ps) / (1 - pg[q]);
  }
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t q = sat<std::size_t>(g[i]);
    ws[i] = w[i] * (y[i] ? fp[q] : fq[q]);
    ng[q] += 1;
    s1[q] += ws[i];
    s2[q] += ws[i] * ws[i];
    sy[q] += ws[i] * y[i];
    t1[q] += w[i];
    t2[q] += w[i] * w[i];
  }
  std::vector<double> bw(G), ess(G), essr(G);
  for (std::size_t q = 0; q < G; ++q) {
    bw[q] = sy[q] / s1[q];
    ess[q] = s1[q] * s1[q] / s2[q];
    essr[q] = ess[q] / (t1[q] * t1[q] / t2[q]);
  }
  std::vector<int> p1, p2;
  if (c.has("pred")) CK(binv(c, c["pred"], "pred", n, false, p1));
  if (c.has("pred2")) CK(binv(c, c["pred2"], "pred2", n, false, p2));
  out = vobj();
  put(out, "w", unbox(vnums(ws)));
  Frame f;
  f.str("group", glev);
  f.num("n", ng);
  f.num("base", pg);
  f.num("fpos", fp);
  f.num("fneg", fq);
  f.num("basew", bw);
  f.num("ess", ess);
  f.num("essr", essr);
  put(out, "fac", f.o);
  put(out, "target", vnum(ps));
  put(out, "tab", c.has("pred") ? gtab(y, p1, g, glev) : Val());
  put(out, "tab2", c.has("pred2") ? gtab(y, p2, g, glev) : Val());
  return true;
}

// .rkgp(): the path of the rules "flag when s > t, and with probability q
// when s == t" of one group, vertex j flagging the j highest distinct
// scores; rr the reference count of crit (0 fpr, 1 tpr, 2 use).
struct Gp {
  std::vector<double> u, tp, fp, rr;
  double mr = 0.0;
};

Gp gpath(const std::vector<double> &s, const std::vector<int> *y, int crit) {
  Gp p;
  p.u = s;
  std::sort(p.u.begin(), p.u.end(), std::greater<double>());
  p.u.erase(std::unique(p.u.begin(), p.u.end()), p.u.end());
  const std::size_t m = p.u.size();
  std::vector<double> pos(m, 0.0), neg(m, 0.0);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const std::size_t j =
        sat<std::size_t>(std::lower_bound(p.u.begin(), p.u.end(), s[i], std::greater<double>()) - p.u.begin());
    if (y == nullptr || (*y)[i]) pos[j] += 1;
    else neg[j] += 1;
  }
  p.tp.assign(1, 0.0);
  p.fp.assign(1, 0.0);
  for (std::size_t j = 0; j < m; ++j) {
    p.tp.push_back(p.tp.back() + pos[j]);
    p.fp.push_back(p.fp.back() + neg[j]);
  }
  for (std::size_t j = 0; j <= m; ++j) {
    p.rr.push_back(crit == 0 ? p.fp[j] : crit == 1 ? p.tp[j] : p.tp[j] + p.fp[j]);
  }
  p.mr = p.rr.back();
  return p;
}

// .rktau(): the first (lo) or last position along the path where the
// reference count equals k.
double gtau(const Gp &p, double k, bool lo) {
  const std::vector<double> &r = p.rr;
  const std::size_t m = r.size() - 1;
  if (lo) {
    std::size_t j = 0;
    while (j < m && r[j] < k) ++j;
    if (j == 0 || r[j] == k) return static_cast<double>(j);
    return static_cast<double>(j - 1) + (k - r[j - 1]) / (r[j] - r[j - 1]);
  }
  std::size_t j = m;
  while (j > 0 && r[j] > k) --j;
  if (j == m || r[j] == k) return static_cast<double>(j);
  return static_cast<double>(j) + (k - r[j]) / (r[j + 1] - r[j]);
}

// .rkrq(): the cut, the probability at the cut and the counts tp, fp at
// position tau.
void grq(const Gp &p, double tau, double &t, double &q, double &tp, double &fp) {
  const std::size_t m = p.u.size();
  const std::size_t j = sat<std::size_t>(std::floor(tau));
  q = tau - static_cast<double>(j);
  t = j >= m ? -HUGE_VAL : p.u[j];
  tp = q == 0 ? p.tp[j] : p.tp[j] + q * (p.tp[j + 1] - p.tp[j]);
  fp = q == 0 ? p.fp[j] : p.fp[j] + q * (p.fp[j + 1] - p.fp[j]);
}

// .rkgtw(): the table by group of a rule that flags case i with
// probability p_i, in expected counts (y empty: n and use only).
Val gtabw(const std::vector<int> &y, const std::vector<double> &p, const std::vector<int> &g,
          const std::vector<std::string> &glev) {
  const std::size_t G = glev.size();
  std::vector<double> c5(G * 5, 0.0);
  for (std::size_t i = 0; i < p.size(); ++i) {
    const std::size_t q = sat<std::size_t>(g[i]) * 5;
    c5[q] += 1;
    if (y.empty()) {
      c5[q + 1] += p[i];
      continue;
    }
    c5[q + (y[i] ? 1 : 2)] += p[i];
    c5[q + (y[i] ? 4 : 3)] += 1 - p[i];
  }
  static const char *const nm[] = {"n", "base", "use", "tpr", "fpr", "fnr", "ppv", "npv", "fpfn", "fnn", "acc"};
  std::vector<double> col[11];
  for (std::size_t q = 0; q < G; ++q) {
    const double n = c5[q * 5], tp = c5[q * 5 + 1], fp = c5[q * 5 + 2], tn = c5[q * 5 + 3], fn = c5[q * 5 + 4];
    if (y.empty()) {
      const double v[11] = {n, NaN, tp / n, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN};
      for (std::size_t k = 0; k < 11; ++k) col[k].push_back(v[k]);
      continue;
    }
    const double v[11] = {n,              (tp + fn) / n,  (tp + fp) / n, tp / (tp + fn), fp / (fp + tn), fn / (tp + fn),
                          tp / (tp + fp), tn / (tn + fn), fp / fn,       fn / n,         (tp + tn) / n};
    for (std::size_t k = 0; k < 11; ++k) col[k].push_back(v[k]);
  }
  Frame f;
  f.str("group", glev);
  for (std::size_t k = 0; k < 11; ++k) f.num(nm[k], col[k]);
  return f.o;
}

// .rkthra(): scores, outcomes (none allowed for crit "use" when ny),
// groups, and a case of the criterion's class in every group.
bool thra(Ctx &c, int crit, bool ny, std::vector<double> &s, std::vector<int> &y, std::vector<int> &g,
          std::vector<std::string> &glev) {
  static const char *const cn[] = {"fpr", "tpr", "use", "opp", "odds"};
  CK(scrv(c, c["score"], "score", 0, s));
  const std::size_t n = s.size();
  y.clear();
  if (!c.has("y") && !(ny && crit == 2)) return c.fail("`y` must be given for crit = \"%s\".", cn[crit]);
  if (c.has("y")) CK(binv(c, c["y"], "y", n, false, y));
  if (!c.has("grp")) return c.fail("`grp` must be a vector of labels, one per case.");
  CK(grpv(c, n, g, glev));
  if (!y.empty() && crit != 2) {
    for (int v = 0; v <= 1; ++v) {
      if ((v == 0 && (crit == 1 || crit == 3)) || (v == 1 && crit == 0)) continue;
      std::vector<char> hit(glev.size(), 0);
      for (std::size_t i = 0; i < n; ++i) {
        if (y[i] == v) hit[sat<std::size_t>(g[i])] = 1;
      }
      for (std::size_t q = 0; q < glev.size(); ++q) {
        if (!hit[q]) {
          return c.fail("group %s has no case with y = %d: its %s is undefined.", glev[q].c_str(), v,
                        v == 0 ? "fpr" : "tpr");
        }
      }
    }
  }
  return true;
}

// .rkthrt(): the target rate of each group.
bool thrt(Ctx &c, int crit, double cut, const std::vector<double> &s, const std::vector<int> &y,
          const std::vector<std::string> &glev, std::vector<double> &tg) {
  const std::size_t G = glev.size();
  if (!c.has("target")) {
    double a = 0.0, b = 0.0;
    for (std::size_t i = 0; i < s.size(); ++i) {
      const double f = s[i] > cut ? 1.0 : 0.0;
      if (crit == 2) {
        a += f;
        b += 1;
      } else if ((crit == 0) == (y[i] == 0)) {
        a += f;
        b += 1;
      }
    }
    tg.assign(G, a / b);
    return true;
  }
  const Val &o = c["target"];
  std::vector<double> v;
  std::vector<std::string> key;
  if (o.t == Val::OBJ) {
    Val arr = varr();
    arr.a = o.a;
    CK(scrv(c, arr, "target", 0, v));
    key = o.k;
  } else {
    CK(scrv(c, o, "target", 0, v));
  }
  for (double x : v) {
    if (x < 0 || x > 1) return c.fail("`target` must be between 0 and 1.");
  }
  if (v.size() == 1) {
    tg.assign(G, v[0]);
    return true;
  }
  if (v.size() != G) {
    return c.fail("`target` must be one rate or one per group (%d), not %d.", sat<int>(G), sat<int>(v.size()));
  }
  tg = v;
  if (!key.empty()) {
    for (std::size_t q = 0; q < G; ++q) {
      const auto it = std::find(key.begin(), key.end(), glev[q]);
      if (it == key.end()) return c.fail("`target` has no rate for group %s.", glev[q].c_str());
      tg[q] = v[sat<std::size_t>(it - key.begin())];
    }
  }
  return true;
}

// The cases of group q.
std::vector<std::size_t> grows(const std::vector<int> &g, int q) {
  std::vector<std::size_t> r;
  for (std::size_t i = 0; i < g.size(); ++i) {
    if (g[i] == q) r.push_back(i);
  }
  return r;
}


// fairfr(): the cost FP + ratio FN at position tau of a group's path.
double gcost(const Gp &p, double tau, double np, double ratio) {
  double t, q, tp, fp;
  grq(p, tau, t, q, tp, fp);
  return fp + ratio * (np - tp);
}

// .rkrk(): a count rounded to the nearest whole when within rounding
// error of it.
double rkrk(double k, double m) {
  return std::fabs(k - std::round(k)) < 1e-9 * std::max(1.0, m) ? std::round(k) : k;
}

// .rkbest(): the first least-cost position of a group whose rate lies in
// [lo, hi].
void gbest(const Gp &p, double np, double lo, double hi, double ratio, double &tau, double &cost) {
  const double ta = gtau(p, rkrk(lo * p.mr, p.mr), true), tb = gtau(p, rkrk(hi * p.mr, p.mr), false);
  tau = ta;
  cost = gcost(p, ta, np, ratio);
  for (std::size_t v = 0; v < p.rr.size(); ++v) {
    const double dv = static_cast<double>(v);
    if (dv > ta && dv < tb) {
      const double cv = p.fp[v] + ratio * (np - p.tp[v]);
      if (cv < cost) {
        cost = cv;
        tau = dv;
      }
    }
  }
  const double cb = gcost(p, tb, np, ratio);
  if (cb < cost) {
    cost = cb;
    tau = tb;
  }
}

// .rkfr1(): the least total cost with every rate in [a, a + d], over the
// candidate a; each group's position.
std::vector<double> fr1(const std::vector<Gp> &ps, const std::vector<double> &np, double d, double ratio) {
  const std::size_t G = ps.size();
  std::vector<double> tau(G);
  double c = 0.0;
  if (d >= 1) {
    for (std::size_t q = 0; q < G; ++q) gbest(ps[q], np[q], 0.0, 1.0, ratio, tau[q], c);
    return tau;
  }
  std::vector<double> a{0.0, 1 - d};
  for (const Gp &p : ps) {
    for (double r : p.rr) {
      a.push_back(r / p.mr);
      a.push_back(r / p.mr - d);
    }
  }
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
  double best = HUGE_VAL, ab = 0.0;
  for (double x : a) {
    if (x < 0 || x > 1 - d) continue;
    double f = 0.0, t = 0.0;
    for (std::size_t q = 0; q < G; ++q) {
      gbest(ps[q], np[q], x, x + d, ratio, t, c);
      f += c;
    }
    if (f < best) {
      best = f;
      ab = x;
    }
  }
  for (std::size_t q = 0; q < G; ++q) gbest(ps[q], np[q], ab, ab + d, ratio, tau[q], c);
  return tau;
}


// .rkx(): the predictors as a column-major n x d matrix with names; a
// data frame (an object of columns) keeps its names, a matrix (an array
// of rows) is named x1, x2, ...
bool slmx(Ctx &c, const Val &o, std::size_t &n, std::size_t &d, std::vector<double> &x,
          std::vector<std::string> &nm) {
  const char *bad = "`x` must be a numeric matrix or data frame, one row per case.";
  x.clear();
  nm.clear();
  auto num1 = [](const Val &e, double &v) {
    if (e.t == Val::NUM) v = e.n;
    else if (e.t == Val::BOOL) v = e.b ? 1.0 : 0.0;
    else if (e.t == Val::NUL) v = NaN;
    else return false;
    return true;
  };
  double v = 0.0;
  if (o.t == Val::OBJ) {
    d = o.a.size();
    n = d ? vlen(o.a[0]) : 0;
    for (std::size_t j = 0; j < d; ++j) {
      const Val &e = o.a[j];
      const bool arr = e.t == Val::ARR;
      if (!arr && !num1(e, v)) return c.fail("`x` column %s must be numeric.", o.k[j].c_str());
      if (arr) {
        for (const Val &u : e.a) {
          if (!num1(u, v)) return c.fail("`x` column %s must be numeric.", o.k[j].c_str());
        }
      }
      if (vlen(e) != n) return c.fail("%s", bad);
    }
    for (std::size_t j = 0; j < d; ++j) {
      const Val &e = o.a[j];
      for (std::size_t i = 0; i < n; ++i) {
        num1(e.t == Val::ARR ? e.a[i] : e, v);
        x.push_back(v);
      }
    }
    nm = o.k;
  } else {
    if (o.t != Val::ARR || o.a.empty()) return c.fail("%s", bad);
    n = o.a.size();
    d = o.a[0].t == Val::ARR ? o.a[0].a.size() : 0;
    for (const Val &r : o.a) {
      if (r.t != Val::ARR || r.a.size() != d) return c.fail("%s", bad);
      for (const Val &e : r.a) {
        if (!num1(e, v)) return c.fail("%s", bad);
      }
    }
    x.assign(n * d, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < d; ++j) num1(o.a[i].a[j], x[i + n * j]);
    }
    for (std::size_t j = 0; j < d; ++j) nm.push_back("x" + std::to_string(j + 1));
  }
  if (n == 0 || d == 0) return c.fail("%s", bad);
  for (double u : x) {
    if (!std::isfinite(u)) return c.fail("`x` must be finite, with no missing values.");
  }
  return true;
}

// The settings of a fit.
struct Slm {
  double size, cmax, imax, c0, wpos, maxenum;
  bool lgt, hex, exact;
};

// .rkls(): the mean weighted loss of scores z.
double slmls(const std::vector<double> &z, const std::vector<double> &m, const std::vector<double> &w, bool lgt) {
  double s = 0.0;
  for (std::size_t i = 0; i < z.size(); ++i) {
    const double v = m[i] * z[i];
    const double l = lgt ? (v > 0 ? std::log1p(std::exp(-v)) : -v + std::log1p(std::exp(v))) : (v <= 0 ? 1.0 : 0.0);
    s += w[i] * l;
  }
  return s / static_cast<double>(z.size());
}

// .rkncand(): the number of candidates of the lattice.
double slmnc(std::size_t d, double size, double cmax, double imax) {
  double t = 0.0, ch = 1.0;
  const std::size_t k = static_cast<double>(d) < size ? d : sat<std::size_t>(size);
  for (std::size_t s = 0; s <= k; ++s) {
    if (s > 0) ch = ch * static_cast<double>(d - s + 1) / static_cast<double>(s);
    t += ch * std::pow(2 * cmax, static_cast<double>(s));
  }
  return (2 * imax + 1) * t;
}

struct SlmFit {
  double b = 0.0, obj = HUGE_VAL, l1 = HUGE_VAL, lower = NaN, loss = 0.0;
  std::vector<double> lam, z;
  bool en = false;
};

// .rkenum(): every candidate, supports by size in combn order, the
// non-zero values (first fastest, from -cmax up), the intercept; the
// least objective, ties (relative 1e-12) to the least sum of |values|,
// then the first.
void slmenum(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
             const std::vector<double> &w, const Slm &a, SlmFit &best) {
  const int C = sat<int>(a.cmax), B = sat<int>(a.imax);
  const std::size_t K = std::min(d, sat<std::size_t>(a.size));
  best.lam.assign(d, 0.0);
  std::vector<double> z(n);
  for (std::size_t s = 0; s <= K; ++s) {
    std::vector<std::size_t> sup(s);
    for (std::size_t q = 0; q < s; ++q) sup[q] = q;
    for (;;) {
      std::vector<int> ix(s, 0);  // index into the values -C..-1, 1..C
      for (int b = -B; b <= B; ++b) {
        std::fill(ix.begin(), ix.end(), 0);
        for (;;) {
          double l1 = std::fabs(static_cast<double>(b));
          std::fill(z.begin(), z.end(), static_cast<double>(b));
          for (std::size_t q = 0; q < s; ++q) {
            const double v = ix[q] < C ? -(C - ix[q]) : ix[q] - C + 1;
            l1 += std::fabs(v);
            for (std::size_t i = 0; i < n; ++i) z[i] += v * x[i + n * sup[q]];
          }
          const double ob = slmls(z, m, w, a.lgt) + a.c0 * static_cast<double>(s);
          const double tb = 1e-12 * std::max(1.0, std::fabs(best.obj));
          if (ob < best.obj - tb || (std::fabs(ob - best.obj) <= tb && l1 < best.l1)) {
            best.obj = ob;
            best.l1 = l1;
            best.b = b;
            std::fill(best.lam.begin(), best.lam.end(), 0.0);
            for (std::size_t q = 0; q < s; ++q) best.lam[sup[q]] = ix[q] < C ? -(C - ix[q]) : ix[q] - C + 1;
          }
          std::size_t q = 0;
          while (q < s && ++ix[q] == 2 * C) ix[q++] = 0;
          if (q == s) break;
        }
      }
      // the next support in combn order
      std::size_t q = s;
      while (q > 0 && sup[q - 1] == d - s + q - 1) --q;
      if (q == 0) break;
      ++sup[q - 1];
      for (std::size_t r = q; r < s; ++r) sup[r] = sup[r - 1] + 1;
    }
  }
}

double plg(double z) { return 1.0 / (1.0 + std::exp(-z)); }

// .rkrlx(): the continuous relaxation by coordinate descent; the point,
// its loss and the linearisation lower bound.
void slmrlx(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
            const std::vector<double> &w, const Slm &a, std::vector<double> &be, double &f, double &lb) {
  const std::size_t p = d + 1;
  auto col = [&](std::size_t j, std::size_t i) { return j == 0 ? 1.0 : x[i + n * (j - 1)]; };
  std::vector<double> hi(p, a.cmax), z(n, 0.0), zn(n);
  hi[0] = a.imax;
  be.assign(p, 0.0);
  const double dn = static_cast<double>(n);
  f = slmls(z, m, w, true);
  for (int it = 0; it < 500; ++it) {
    double mv = 0.0;
    for (std::size_t j = 0; j < p; ++j) {
      double g = 0.0, h = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double pr = plg(z[i]), xv = col(j, i);
        g += w[i] * (pr - (m[i] + 1) / 2) * xv;
        h += w[i] * pr * (1 - pr) * xv * xv;
      }
      g /= dn;
      h /= dn;
      double st = g / std::max(h, 1e-12), nb = be[j], fv = HUGE_VAL;
      // a rise within the rounding of the loss is no rise (as in R)
      const double tl = 64 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::fabs(f));
      for (int k = 0; k <= 30; ++k) {
        nb = std::min(hi[j], std::max(-hi[j], be[j] - st));
        for (std::size_t i = 0; i < n; ++i) zn[i] = z[i] + (nb - be[j]) * col(j, i);
        fv = slmls(zn, m, w, true);
        if (fv <= f + tl) break;
        st /= 2;
      }
      if (fv <= f + tl) {
        mv = std::max(mv, std::fabs(nb - be[j]));
        be[j] = nb;
        z = zn;
        f = fv;
      }
    }
    if (mv < 1e-12) break;
  }
  lb = f;
  for (std::size_t j = 0; j < p; ++j) {
    double g = 0.0;
    for (std::size_t i = 0; i < n; ++i) g += w[i] * (plg(z[i]) - (m[i] + 1) / 2) * col(j, i);
    g /= dn;
    lb += g > 0 ? g * (-hi[j] - be[j]) : g * (hi[j] - be[j]);
  }
}

// .rkdcd(): discrete coordinate descent from integer coefficients be.
void slmdcd(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
            const std::vector<double> &w, const Slm &a, std::vector<double> &be) {
  auto col = [&](std::size_t j, std::size_t i) { return j == 0 ? 1.0 : x[i + n * (j - 1)]; };
  std::vector<double> z(n, 0.0), zs(n), zb(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j <= d; ++j) z[i] += be[j] * col(j, i);
  }
  auto nnz = [&]() {
    double k = 0;
    for (std::size_t j = 1; j <= d; ++j) k += be[j] != 0;
    return k;
  };
  double cur = slmls(z, m, w, a.lgt) + a.c0 * nnz();
  for (int it = 0; it < 100; ++it) {
    bool moved = false;
    for (std::size_t j = 0; j <= d; ++j) {
      const int r = sat<int>(j == 0 ? a.imax : a.cmax);
      int lo = -r, up = r;
      if (j > 0 && be[j] == 0 && nnz() >= a.size) lo = up = 0;
      const double base = nnz() - ((j > 0 && be[j] != 0) ? 1.0 : 0.0);
      double bo = HUGE_VAL, bv = 0.0;
      for (int v = lo; v <= up; ++v) {
        for (std::size_t i = 0; i < n; ++i) zs[i] = z[i] + col(j, i) * (v - be[j]);
        const double ob = slmls(zs, m, w, a.lgt) + a.c0 * (base + ((j > 0 && v != 0) ? 1.0 : 0.0));
        if (ob < bo) {
          bo = ob;
          bv = v;
          zb = zs;
        }
      }
      if (bo < cur - 1e-12 * std::max(1.0, std::fabs(cur))) {
        z = zb;
        be[j] = bv;
        cur = bo;
        moved = true;
      }
    }
    if (!moved) break;
  }
}

// .rkslm1(): one fit.
SlmFit slm1(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<int> &y, const Slm &a) {
  std::vector<double> m(n), w(n);
  for (std::size_t i = 0; i < n; ++i) {
    m[i] = 2.0 * y[i] - 1;
    w[i] = y[i] ? a.wpos : 1.0;
  }
  const double nc = slmnc(d, a.size, a.cmax, a.imax);
  SlmFit r;
  r.en = a.hex ? a.exact : nc <= a.maxenum;
  if (r.en) {
    slmenum(x, n, d, m, w, a, r);
    r.lower = r.obj;
  } else {
    std::vector<double> be;
    double f = 0.0, lb = 0.0;
    slmrlx(x, n, d, m, w, a, be, f, lb);
    std::vector<std::size_t> o(d);
    for (std::size_t j = 0; j < d; ++j) o[j] = j;
    std::stable_sort(o.begin(), o.end(),
                     [&](std::size_t p, std::size_t q) { return std::fabs(be[p + 1]) > std::fabs(be[q + 1]); });
    std::vector<double> bi(d + 1, 0.0);
    bi[0] = std::nearbyint(be[0]);
    for (std::size_t k = 0; k < std::min(d, sat<std::size_t>(a.size)); ++k) bi[o[k] + 1] = std::nearbyint(be[o[k] + 1]);
    slmdcd(x, n, d, m, w, a, bi);
    r.b = bi[0];
    r.lam.assign(bi.begin() + 1, bi.end());
    r.lower = a.lgt ? lb : NaN;
  }
  r.z.assign(n, r.b);
  double k = 0;
  for (std::size_t j = 0; j < d; ++j) {
    k += r.lam[j] != 0;
    for (std::size_t i = 0; i < n; ++i) r.z[i] += r.lam[j] * x[i + n * j];
  }
  r.loss = slmls(r.z, m, w, a.lgt);
  r.obj = r.loss + a.c0 * k;
  return r;
}

// .rkauc(): the Mann-Whitney AUC of z (average ranks).
double slmauc(const std::vector<double> &z, const std::vector<int> &y) {
  const std::size_t n = z.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::sort(o.begin(), o.end(), [&](std::size_t p, std::size_t q) { return z[p] < z[q]; });
  std::vector<double> rk(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && z[o[j + 1]] == z[o[i]]) ++j;
    for (std::size_t k = i; k <= j; ++k) rk[o[k]] = (static_cast<double>(i + j) + 2) / 2;
    i = j + 1;
  }
  double sr = 0.0, np = 0.0, nn = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (y[i]) {
      sr += rk[i];
      np += 1;
    } else {
      nn += 1;
    }
  }
  return (sr - np * (np + 1) / 2) / (np * nn);
}

// .rkece(): the mean of |p_i - observed share at the case's score|.
double slmece(const std::vector<double> &z, const std::vector<int> &y) {
  std::map<double, std::pair<double, double>> g;
  for (std::size_t i = 0; i < z.size(); ++i) {
    g[z[i]].first += y[i];
    g[z[i]].second += 1;
  }
  double s = 0.0;
  for (std::size_t i = 0; i < z.size(); ++i) {
    const auto &e = g[z[i]];
    s += std::fabs(plg(z[i]) - e.first / e.second);
  }
  return s / static_cast<double>(z.size());
}

bool rskslm(Ctx &c, Val &out) {
  std::size_t n = 0, d = 0;
  std::vector<double> x;
  std::vector<std::string> nm;
  CK(slmx(c, c["x"], n, d, x, nm));
  std::vector<int> y;
  CK(binv(c, c["y"], "y", n, true, y));
  Slm a;
  int iv = 0;
  CK(intd(c, "size", 5, 0, HUGE_VAL, iv));
  a.size = iv;
  CK(intd(c, "cmax", 5, 1, HUGE_VAL, iv));
  a.cmax = iv;
  CK(intd(c, "imax", 10, 0, HUGE_VAL, iv));
  a.imax = iv;
  CK(numd(c, "c0", 1e-6, 0, HUGE_VAL, a.c0));
  static const char *const ln[] = {"logistic", "01"};
  int li = 0;
  CK(pickd(c, "loss", ln, 2, 0, li));
  a.lgt = li == 0;
  bool hw = false;
  CK(posd(c, "wpos", hw, a.wpos));
  if (!hw) a.wpos = 1.0;
  a.hex = c.has("exact");
  a.exact = false;
  if (a.hex) CK(flag(c, c["exact"], "exact", a.exact));
  CK(numd(c, "maxenum", 2e5, 0, HUGE_VAL, a.maxenum));
  std::vector<int> fold;
  if (c.has("fold")) {
    std::vector<double> f;
    CK(scrv(c, c["fold"], "fold", 0, f));
    for (double v : f) {
      if (v < 1) return c.fail("`fold` must be at least 1.");
    }
    for (double v : f) {
      if (v != std::floor(v)) return c.fail("`fold` must be a whole number.");
    }
    CK(scrv(c, c["fold"], "fold", n, f));
    int k = 0;
    for (double v : f) k = std::max(k, sat<int>(v));
    std::vector<char> used(sat<std::size_t>(k) + 1, 0);
    for (double v : f) used[sat<std::size_t>(v)] = 1;
    bool all = true;
    for (int j = 1; j <= k; ++j) all = all && used[sat<std::size_t>(j)];
    if (k < 2 || !all) return c.fail("`fold` must use every fold from 1 to %d, and at least two.", k);
    for (double v : f) fold.push_back(sat<int>(v));
  }
  const SlmFit r = slm1(x, n, d, y, a);
  // the held-out scores by fold
  Val cv;
  if (!fold.empty()) {
    int k = 0;
    for (int v : fold) k = std::max(k, v);
    std::vector<double> zc(n, 0.0);
    for (int f = 1; f <= k; ++f) {
      std::vector<std::size_t> tr;
      double ys = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (fold[i] != f) {
          tr.push_back(i);
          ys += y[i];
        }
      }
      if (ys == 0 || ys == static_cast<double>(tr.size())) {
        return c.fail("the cases outside fold %d hold one outcome only.", f);
      }
      const std::size_t nt = tr.size();
      std::vector<double> xt(nt * d);
      std::vector<int> yt(nt);
      for (std::size_t q = 0; q < nt; ++q) {
        yt[q] = y[tr[q]];
        for (std::size_t j = 0; j < d; ++j) xt[q + nt * j] = x[tr[q] + n * j];
      }
      const SlmFit rf = slm1(xt, nt, d, yt, a);
      for (std::size_t i = 0; i < n; ++i) {
        if (fold[i] != f) continue;
        zc[i] = rf.b;
        for (std::size_t j = 0; j < d; ++j) zc[i] += rf.lam[j] * x[i + n * j];
      }
    }
    cv = vobj();
    put(cv, "auc", vnum(slmauc(zc, y)));
    put(cv, "ece", vnum(a.lgt ? slmece(zc, y) : NaN));
    put(cv, "z", unbox(vnums(zc)));
  }
  std::vector<double> u(r.z);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> tn(u.size(), 0.0), te(u.size(), 0.0), tob(u.size()), tr(u.size());
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = sat<std::size_t>(std::lower_bound(u.begin(), u.end(), r.z[i]) - u.begin());
    tn[j] += 1;
    te[j] += y[i];
  }
  for (std::size_t j = 0; j < u.size(); ++j) {
    tob[j] = te[j] / tn[j];
    tr[j] = a.lgt ? plg(u[j]) : NaN;
  }
  out = vobj();
  Val pts = vobj();
  put(pts, "(Intercept)", vnum(r.b));
  double nz = 0;
  for (std::size_t j = 0; j < d; ++j) {
    put(pts, nm[j].c_str(), vnum(r.lam[j]));
    nz += r.lam[j] != 0;
  }
  put(out, "points", pts);
  Frame f;
  f.num("score", u);
  f.num("n", tn);
  f.num("events", te);
  f.num("obs", tob);
  f.num("risk", tr);
  put(out, "tab", f.o);
  put(out, "loss", vnum(r.loss));
  put(out, "obj", vnum(r.obj));
  put(out, "nnz", vnum(nz));
  put(out, "lower", vnum(r.lower));
  put(out, "gap", vnum(r.en ? 0.0 : (r.obj - r.lower) / r.obj));
  put(out, "mthd", vstr(r.en ? "enum" : "heuristic"));
  put(out, "ncand", vnum(slmnc(d, a.size, a.cmax, a.imax)));
  put(out, "auc", vnum(slmauc(r.z, y)));
  put(out, "ece", vnum(a.lgt ? slmece(r.z, y) : NaN));
  put(out, "cv", cv);
  return true;
}

// .rkroc(): a group's ROC points (counts of the path's vertices), cuts,
// and the upper and lower hull chains (monotone chain on the counts).
struct Roc {
  std::vector<double> cut, fp, tp;
  std::vector<std::size_t> up, lo;
  double nn = 0.0, np = 0.0;
};

Roc mkroc(const Gp &p, double nn, double np) {
  Roc r;
  r.cut = p.u;
  r.cut.push_back(-HUGE_VAL);
  r.fp = p.fp;
  r.tp = p.tp;
  r.nn = nn;
  r.np = np;
  auto ch = [&](double sgn) {
    std::vector<std::size_t> h;
    for (std::size_t k = 0; k < r.fp.size(); ++k) {
      while (h.size() >= 2) {
        const std::size_t a = h[h.size() - 2], b = h.back();
        const double cr = (r.fp[b] - r.fp[a]) * (r.tp[k] - r.tp[a]) - (r.tp[b] - r.tp[a]) * (r.fp[k] - r.fp[a]);
        if (sgn * cr >= 0) h.pop_back();
        else break;
      }
      h.push_back(k);
    }
    return h;
  };
  r.up = ch(1.0);
  r.lo = ch(-1.0);
  return r;
}

// A mixture of a group's rules: point indices and weights; t or f the
// count it reaches.
struct Mx {
  std::vector<std::size_t> i;
  std::vector<double> w;
  double v = 0.0;
};

// .rkhat(): the point of chain h at false positive count f.
Mx hat(const Roc &r, const std::vector<std::size_t> &h, double f, bool up) {
  Mx m;
  std::size_t best = h.size();
  for (std::size_t k = 0; k < h.size(); ++k) {
    if (r.fp[h[k]] == f && (best == h.size() || (up ? r.tp[h[k]] > r.tp[h[best]] : r.tp[h[k]] < r.tp[h[best]]))) {
      best = k;
    }
  }
  if (best < h.size()) {
    m.i = {h[best]};
    m.w = {1.0};
    m.v = r.tp[h[best]];
    return m;
  }
  std::size_t k = 0;
  for (std::size_t j = 0; j < h.size(); ++j) {
    if (r.fp[h[j]] < f) k = j;
  }
  const double a = (f - r.fp[h[k]]) / (r.fp[h[k + 1]] - r.fp[h[k]]);
  m.i = {h[k], h[k + 1]};
  m.w = {1 - a, a};
  m.v = r.tp[h[k]] + a * (r.tp[h[k + 1]] - r.tp[h[k]]);
  return m;
}

// .rkhinv(): the least false positive count on the upper hull at true
// positive count t.
Mx hinv(const Roc &r, double t) {
  const std::vector<std::size_t> &h = r.up;
  std::size_t k = 0;
  while (k < h.size() && r.tp[h[k]] < t) ++k;
  if (k == h.size()) k = h.size() - 1;
  Mx m;
  if (r.tp[h[k]] == t || k == 0) {
    m.i = {h[k]};
    m.w = {1.0};
    m.v = r.fp[h[k]];
    return m;
  }
  const double a = (t - r.tp[h[k - 1]]) / (r.tp[h[k]] - r.tp[h[k - 1]]);
  m.i = {h[k - 1], h[k]};
  m.w = {1 - a, a};
  m.v = r.fp[h[k - 1]] + a * (r.fp[h[k]] - r.fp[h[k - 1]]);
  return m;
}

// .rkfirst(): the first index of the least value, ties within 1e-12
// relative.
std::size_t first(const std::vector<double> &v) {
  double mn = HUGE_VAL;
  for (double x : v) mn = std::min(mn, x);
  const double tl = mn + 1e-12 * std::max(1.0, std::fabs(mn));
  for (std::size_t k = 0; k < v.size(); ++k) {
    if (v[k] <= tl) return k;
  }
  return 0;
}

// .rkx2(): the abscissa where two non-vertical segments cross, inside both.
bool x2(const double *x1, const double *y1, const double *xb, const double *yb, double &x) {
  if (x1[1] == x1[0] || xb[1] == xb[0]) return false;
  const double m1 = (y1[1] - y1[0]) / (x1[1] - x1[0]), m2 = (yb[1] - yb[0]) / (xb[1] - xb[0]);
  if (m1 == m2) return false;
  x = ((yb[0] - m2 * xb[0]) - (y1[0] - m1 * x1[0])) / (m1 - m2);
  return x >= std::max(x1[0], xb[0]) && x <= std::min(x1[1], xb[1]);
}

// .rkhpp(): least-cost mixtures under equal opportunity (odds false) or
// equalised odds.
std::vector<Mx> hpp(const std::vector<Roc> &rs, bool odds, double ratio) {
  double N = 0.0, P = 0.0;
  for (const Roc &r : rs) {
    N += r.nn;
    P += r.np;
  }
  std::vector<Mx> mix;
  if (!odds) {
    std::vector<double> cand;
    for (const Roc &r : rs) {
      for (std::size_t k : r.up) cand.push_back(r.tp[k] / r.np);
    }
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
    std::vector<double> cst;
    for (double t : cand) {
      double s = 0.0;
      for (const Roc &r : rs) s += hinv(r, rkrk(t * r.np, r.np)).v;
      cst.push_back(s + ratio * P * (1 - t));
    }
    const double t = cand[first(cst)];
    for (const Roc &r : rs) mix.push_back(hinv(r, rkrk(t * r.np, r.np)));
    return mix;
  }
  std::vector<std::vector<double>> sx, sy;
  std::vector<double> cand{0.0, 1.0};
  for (const Roc &r : rs) {
    std::vector<double> a, b;
    for (std::size_t k : r.up) {
      a.push_back(r.fp[k] / r.nn);
      b.push_back(r.tp[k] / r.np);
      cand.push_back(r.fp[k] / r.nn);
    }
    sx.push_back(a);
    sy.push_back(b);
  }
  for (std::size_t a = 0; a + 1 < rs.size(); ++a) {
    for (std::size_t b = a + 1; b < rs.size(); ++b) {
      for (std::size_t i = 0; i + 1 < sx[a].size(); ++i) {
        for (std::size_t j = 0; j + 1 < sx[b].size(); ++j) {
          double x = 0.0;
          if (x2(&sx[a][i], &sy[a][i], &sx[b][j], &sy[b][j], x)) cand.push_back(x);
        }
      }
    }
  }
  std::sort(cand.begin(), cand.end());
  cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
  cand.erase(std::remove_if(cand.begin(), cand.end(), [](double x) { return x < 0 || x > 1; }), cand.end());
  auto uf = [&](double f) {
    double m = HUGE_VAL;
    for (const Roc &r : rs) m = std::min(m, hat(r, r.up, rkrk(f * r.nn, r.nn), true).v / r.np);
    return m;
  };
  std::vector<double> h;
  for (double f : cand) h.push_back(N * f - ratio * P * uf(f));
  const double f = cand[first(h)], t = uf(f);
  for (const Roc &r : rs) {
    Mx a = hat(r, r.up, rkrk(f * r.nn, r.nn), true);
    if (std::fabs(a.v - t * r.np) <= 1e-9 * std::max(1.0, r.np)) {
      mix.push_back(a);
      continue;
    }
    const Mx b = hat(r, r.lo, rkrk(f * r.nn, r.nn), false);
    const double al = (t * r.np - b.v) / (a.v - b.v);
    for (double &w : a.w) w *= al;
    for (std::size_t k = 0; k < b.i.size(); ++k) {
      a.i.push_back(b.i[k]);
      a.w.push_back((1 - al) * b.w[k]);
    }
    mix.push_back(a);
  }
  return mix;
}

// .rkmix(): the rules used by group (merged, zero weights dropped) as a
// frame, and each case's probability p.
Val gmix(const std::vector<Roc> &rs, const std::vector<Mx> &mix, const std::vector<int> &g, const std::vector<double> &s,
         const std::vector<std::string> &glev, std::vector<double> &p) {
  std::vector<std::string> gc;
  std::vector<double> cc, wc, fc, tc;
  p.assign(s.size(), 0.0);
  for (std::size_t q = 0; q < rs.size(); ++q) {
    std::map<std::size_t, double> w;
    for (std::size_t k = 0; k < mix[q].i.size(); ++k) w[mix[q].i[k]] += mix[q].w[k];
    for (const auto &e : w) {
      if (!(e.second > 0)) continue;
      gc.push_back(glev[q]);
      cc.push_back(rs[q].cut[e.first]);
      wc.push_back(e.second);
      fc.push_back(rs[q].fp[e.first] / rs[q].nn);
      tc.push_back(rs[q].tp[e.first] / rs[q].np);
      for (std::size_t i = 0; i < s.size(); ++i) {
        if (g[i] == sat<int>(q) && s[i] > rs[q].cut[e.first]) p[i] += e.second;
      }
    }
  }
  Frame f;
  f.str("group", gc);
  f.num("cut", cc);
  f.num("w", wc);
  f.num("fpr", fc);
  f.num("tpr", tc);
  return f.o;
}

// .rkrocdf(): the ROC points of every group with their hull flags.
Val rocdf(const std::vector<Roc> &rs, const std::vector<std::string> &glev) {
  std::vector<std::string> gc;
  std::vector<double> cc, fc, tc;
  std::vector<int> uc, lc;
  for (std::size_t q = 0; q < rs.size(); ++q) {
    const Roc &r = rs[q];
    for (std::size_t j = 0; j < r.fp.size(); ++j) {
      gc.push_back(glev[q]);
      cc.push_back(r.cut[j]);
      fc.push_back(r.fp[j] / r.nn);
      tc.push_back(r.tp[j] / r.np);
      uc.push_back(std::find(r.up.begin(), r.up.end(), j) != r.up.end());
      lc.push_back(std::find(r.lo.begin(), r.lo.end(), j) != r.lo.end());
    }
  }
  Frame f;
  f.str("group", gc);
  f.num("cut", cc);
  f.num("fpr", fc);
  f.num("tpr", tc);
  f.lgl("up", uc.data(), uc.size());
  f.lgl("low", lc.data(), lc.size());
  return f.o;
}

// .rkunc(): the sum of each group's least cost FP + ratio FN.
double unc(const std::vector<Roc> &rs, double ratio) {
  double s = 0.0;
  for (const Roc &r : rs) {
    double m = HUGE_VAL;
    for (std::size_t j = 0; j < r.fp.size(); ++j) m = std::min(m, r.fp[j] + ratio * (r.np - r.tp[j]));
    s += m;
  }
  return s;
}

// The expected cost per case of flag probabilities p.
double pcost(const std::vector<int> &y, const std::vector<double> &p, double ratio) {
  double c = 0.0;
  for (std::size_t i = 0; i < y.size(); ++i) c += y[i] ? ratio * (1 - p[i]) : p[i];
  return c / static_cast<double>(y.size());
}

// The ROC of every group (paths of crit "use").
std::vector<Roc> rocs(const std::vector<double> &s, const std::vector<int> &y, const std::vector<int> &g,
                      std::size_t G) {
  std::vector<Roc> rs;
  for (std::size_t q = 0; q < G; ++q) {
    std::vector<double> sg;
    std::vector<int> yg;
    double nn = 0.0, np = 0.0;
    for (std::size_t i : grows(g, sat<int>(q))) {
      sg.push_back(s[i]);
      yg.push_back(y[i]);
      (y[i] ? np : nn) += 1;
    }
    rs.push_back(mkroc(gpath(sg, &yg, 2), nn, np));
  }
  return rs;
}

bool eqthr(Ctx &c, Val &out) {
  static const char *const cn[] = {"fpr", "tpr", "use", "opp", "odds"};
  int crit = 0;
  CK(pickd(c, "crit", cn, 5, 0, crit));
  std::vector<double> s;
  std::vector<int> y, g;
  std::vector<std::string> glev;
  CK(thra(c, crit, true, s, y, g, glev));
  double cut = 0.5;
  CK(numd(c, "cut", 0.5, -HUGE_VAL, HUGE_VAL, cut));
  bool hr = false;
  double ratio = 1.0;
  CK(posd(c, "ratio", hr, ratio));
  if (!hr) ratio = 1.0;
  const std::size_t n = s.size(), G = glev.size();
  std::vector<Roc> rs;
  if (!y.empty()) rs = rocs(s, y, g, G);
  std::vector<double> p(n, 0.0), p0(n);
  Val rule, mix;
  if (crit >= 3) {
    mix = gmix(rs, hpp(rs, crit == 4, ratio), g, s, glev, p);
  } else {
    std::vector<double> tg;
    CK(thrt(c, crit, cut, s, y, glev, tg));
    std::vector<double> tc(G), tq(G);
    for (std::size_t q = 0; q < G; ++q) {
      const std::vector<std::size_t> ix = grows(g, sat<int>(q));
      std::vector<double> sg;
      std::vector<int> yg;
      for (std::size_t i : ix) {
        sg.push_back(s[i]);
        if (!y.empty()) yg.push_back(y[i]);
      }
      const Gp pt = gpath(sg, y.empty() ? nullptr : &yg, crit);
      double tp = 0.0, fp = 0.0;
      grq(pt, gtau(pt, rkrk(tg[q] * pt.mr, pt.mr), crit == 1), tc[q], tq[q], tp, fp);
      for (std::size_t i : ix) p[i] = (s[i] > tc[q] ? 1.0 : 0.0) + (s[i] == tc[q] ? tq[q] : 0.0);
    }
    Frame f;
    f.str("group", glev);
    f.num("target", tg);
    f.num("cut", tc);
    f.num("q", tq);
    rule = f.o;
  }
  for (std::size_t i = 0; i < n; ++i) p0[i] = s[i] > cut ? 1.0 : 0.0;
  out = vobj();
  put(out, "rule", rule);
  put(out, "mix", mix);
  put(out, "p", unbox(vnums(p)));
  put(out, "tab", gtabw(y, p, g, glev));
  put(out, "tab0", gtabw(y, p0, g, glev));
  Val cost;
  if (!y.empty()) {
    const double con = pcost(y, p, ratio), un = unc(rs, ratio) / static_cast<double>(n);
    Frame f;
    f.num("con", std::vector<double>{con});
    f.num("unc", std::vector<double>{un});
    f.num("price", std::vector<double>{con - un});
    cost = f.o;
  }
  put(out, "roc", y.empty() ? Val() : rocdf(rs, glev));
  put(out, "cost", cost);
  put(out, "crit", vstr(cn[crit]));
  put(out, "cut", vnum(cut));
  put(out, "ratio", vnum(ratio));
  return true;
}

// .rkpol(): the five policies by group and in total; false when a group
// lacks an outcome.
bool pol(const std::vector<double> &s, const std::vector<int> &y, const std::vector<int> &g,
         const std::vector<std::string> &glev, double ratio, Val &pv, Val &tv) {
  const std::size_t n = s.size(), G = glev.size();
  std::vector<double> np(G, 0.0), ng(G, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    ng[sat<std::size_t>(g[i])] += 1;
    np[sat<std::size_t>(g[i])] += y[i];
  }
  for (std::size_t q = 0; q < G; ++q) {
    if (np[q] == 0 || np[q] == ng[q]) return false;
  }
  const std::vector<Roc> rs = rocs(s, y, g, G);
  static const char *const pn[] = {"maxutil", "single", "parity", "opp", "odds"};
  std::vector<std::vector<double>> ps(5, std::vector<double>(n, 0.0));
  // each group's own least-cost cut
  for (std::size_t q = 0; q < G; ++q) {
    const Roc &r = rs[q];
    std::size_t b = 0;
    for (std::size_t j = 1; j < r.fp.size(); ++j) {
      if (r.fp[j] + ratio * (r.np - r.tp[j]) < r.fp[b] + ratio * (r.np - r.tp[b])) b = j;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == sat<int>(q)) ps[0][i] = s[i] > r.cut[b] ? 1.0 : 0.0;
    }
  }
  // one cut for all
  std::vector<double> u(s);
  std::sort(u.begin(), u.end(), std::greater<double>());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  u.push_back(-HUGE_VAL);
  double bc = HUGE_VAL, bu = 0.0;
  for (double t : u) {
    double cs = 0.0;
    for (std::size_t i = 0; i < n; ++i) cs += y[i] ? (s[i] <= t ? ratio : 0.0) : (s[i] > t ? 1.0 : 0.0);
    if (cs < bc) {
      bc = cs;
      bu = t;
    }
  }
  for (std::size_t i = 0; i < n; ++i) ps[1][i] = s[i] > bu ? 1.0 : 0.0;
  // demographic parity among cuts with a probability at the cut
  std::vector<Gp> pu;
  for (std::size_t q = 0; q < G; ++q) {
    std::vector<double> sg;
    std::vector<int> yg;
    for (std::size_t i : grows(g, sat<int>(q))) {
      sg.push_back(s[i]);
      yg.push_back(y[i]);
    }
    pu.push_back(gpath(sg, &yg, 2));
  }
  const std::vector<double> tau = fr1(pu, np, 0.0, ratio);
  for (std::size_t q = 0; q < G; ++q) {
    double t, qq, tp, fp;
    grq(pu[q], tau[q], t, qq, tp, fp);
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == sat<int>(q)) ps[2][i] = (s[i] > t ? 1.0 : 0.0) + (s[i] == t ? qq : 0.0);
    }
  }
  gmix(rs, hpp(rs, false, ratio), g, s, glev, ps[3]);
  gmix(rs, hpp(rs, true, ratio), g, s, glev, ps[4]);
  std::vector<std::string> pc, gc, tn;
  std::vector<double> uc, tc, fc, vc, ls, df;
  for (int k = 0; k < 5; ++k) {
    std::vector<double> a(G * 4, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t q = sat<std::size_t>(g[i]) * 4;
      a[q + (y[i] ? 0 : 1)] += ps[k][i];
      a[q + (y[i] ? 2 : 3)] += 1;
    }
    for (std::size_t q = 0; q < G; ++q) {
      const double tp = a[q * 4], fp = a[q * 4 + 1], P = a[q * 4 + 2], N = a[q * 4 + 3];
      pc.push_back(pn[k]);
      gc.push_back(glev[q]);
      uc.push_back((tp + fp) / (P + N));
      tc.push_back(tp / P);
      fc.push_back(fp / N);
      vc.push_back(tp / (tp + fp));
    }
    tn.push_back(pn[k]);
    ls.push_back(pcost(y, ps[k], ratio));
    df.push_back(ls.back() - ls[0]);
  }
  Frame f;
  f.str("policy", pc);
  f.str("group", gc);
  f.num("use", uc);
  f.num("tpr", tc);
  f.num("fpr", fc);
  f.num("ppv", vc);
  pv = f.o;
  Frame h;
  h.str("policy", tn);
  h.num("loss", ls);
  h.num("diff", df);
  tv = h.o;
  return true;
}

bool fairfr(Ctx &c, Val &out) {
  static const char *const cn[] = {"fpr", "tpr", "use"};
  int crit = 0;
  CK(pickd(c, "crit", cn, 3, 0, crit));
  std::vector<double> s;
  std::vector<int> y, g;
  std::vector<std::string> glev;
  CK(thra(c, crit, false, s, y, g, glev));
  bool hr = false;
  double ratio = 1.0;
  CK(posd(c, "ratio", hr, ratio));
  if (!hr) ratio = 1.0;
  std::vector<double> grid;
  const bool hg = c.has("grid");
  if (hg) {
    CK(scrv(c, c["grid"], "grid", 0, grid));
    for (double x : grid) {
      if (x < 0 || x > 1) return c.fail("`grid` must be between 0 and 1.");
    }
  }
  const std::size_t n = s.size(), G = glev.size();
  std::vector<Gp> ps;
  std::vector<double> np(G, 0.0), nn(G, 0.0), ng(G, 0.0);
  for (std::size_t q = 0; q < G; ++q) {
    std::vector<double> sg;
    std::vector<int> yg;
    for (std::size_t i : grows(g, sat<int>(q))) {
      sg.push_back(s[i]);
      yg.push_back(y[i]);
      ng[q] += 1;
      (y[i] ? np : nn)[q] += 1;
    }
    ps.push_back(gpath(sg, &yg, crit));
  }
  // one row: delta, gap, loss, acc, and the rule by group
  struct Row {
    double d, gap, loss, acc;
    std::vector<double> t, q, rate, use, tpr, fpr, ppv;
  };
  auto row = [&](double d) {
    Row r;
    r.d = d;
    const std::vector<double> tau = fr1(ps, np, d >= 1 ? 1.0 : d, ratio);
    double sfp = 0.0, sfn = 0.0, mx = -HUGE_VAL, mn = HUGE_VAL;
    for (std::size_t q = 0; q < G; ++q) {
      double t, qq, tp, fp;
      grq(ps[q], tau[q], t, qq, tp, fp);
      const double rt = crit == 0 ? fp / nn[q] : crit == 1 ? tp / np[q] : (tp + fp) / ng[q];
      r.t.push_back(t);
      r.q.push_back(qq);
      r.rate.push_back(rt);
      r.use.push_back((tp + fp) / ng[q]);
      r.tpr.push_back(tp / np[q]);
      r.fpr.push_back(fp / nn[q]);
      r.ppv.push_back(tp / (tp + fp));
      sfp += fp;
      sfn += np[q] - tp;
      mx = std::max(mx, rt);
      mn = std::min(mn, rt);
    }
    r.gap = mx - mn;
    r.loss = (sfp + ratio * sfn) / static_cast<double>(n);
    r.acc = 1 - (sfp + sfn) / static_cast<double>(n);
    return r;
  };
  const double d0 = row(1.0).gap;
  std::vector<double> dl;
  if (hg) {
    dl = grid;
  } else {
    for (int k = 0; k < 11; ++k) dl.push_back(k == 10 ? d0 : k * (d0 / 10.0));
  }
  dl.push_back(d0);
  std::vector<double> du;
  for (double x : dl) {
    if (std::find(du.begin(), du.end(), x) == du.end()) du.push_back(x);
  }
  std::vector<double> fd, fg, fl, fa, rd, rc, rq, rr, ru, rt, rf, rp;
  std::vector<int> fu;
  std::vector<std::string> rg;
  for (double d : du) {
    const Row r = row(d);
    fd.push_back(d);
    fg.push_back(r.gap);
    fl.push_back(r.loss);
    fa.push_back(r.acc);
    fu.push_back(d == d0);
    for (std::size_t q = 0; q < G; ++q) {
      rd.push_back(d);
      rg.push_back(glev[q]);
      rc.push_back(r.t[q]);
      rq.push_back(r.q[q]);
      rr.push_back(r.rate[q]);
      ru.push_back(r.use[q]);
      rt.push_back(r.tpr[q]);
      rf.push_back(r.fpr[q]);
      rp.push_back(r.ppv[q]);
    }
  }
  out = vobj();
  Frame f;
  f.num("delta", fd);
  f.num("gap", fg);
  f.num("loss", fl);
  f.num("acc", fa);
  f.lgl("unc", fu.data(), fu.size());
  put(out, "front", f.o);
  Frame h;
  h.num("delta", rd);
  h.str("group", rg);
  h.num("cut", rc);
  h.num("q", rq);
  h.num("rate", rr);
  h.num("use", ru);
  h.num("tpr", rt);
  h.num("fpr", rf);
  h.num("ppv", rp);
  put(out, "rule", h.o);
  Val pv, tv;
  if (!pol(s, y, g, glev, ratio, pv, tv)) pv = tv = Val();
  put(out, "pol", pv);
  put(out, "tot", tv);
  put(out, "crit", vstr(cn[crit]));
  put(out, "ratio", vnum(ratio));
  return true;
}

// tripod(): the TRIPOD checklist; .rktpdi() gives the same table.
bool tripod(Ctx &c, Val &out) {
  static const char *const it[][4] = {
      {"1", "Title", "development or validation, population, outcome", "DV"},
      {"2", "Abstract", "summary of objectives, design, results", "DV"},
      {"3a", "Introduction", "medical or other context and rationale", "DV"},
      {"3b", "Introduction", "objectives", "DV"},
      {"4a", "Methods", "design or source of the data", "DV"},
      {"4b", "Methods", "dates of accrual, follow-up", "DV"},
      {"5a", "Methods", "setting and number of centres", "DV"},
      {"5b", "Methods", "eligibility of participants", "DV"},
      {"5c", "Methods", "treatments or interventions received", "DV"},
      {"6a", "Methods", "outcome: definition and timing", "DV"},
      {"6b", "Methods", "blinding of the outcome assessment", "DV"},
      {"7a", "Methods", "predictors: definition and timing", "DV"},
      {"7b", "Methods", "blinding of the predictor assessment", "DV"},
      {"8", "Methods", "how the sample size was arrived at", "DV"},
      {"9", "Methods", "handling of missing data", "DV"},
      {"10a", "Methods", "handling of predictors in the analysis", "D"},
      {"10b", "Methods", "model type, building, internal validation", "D"},
      {"10c", "Methods", "how predictions were computed", "V"},
      {"10d", "Methods", "measures of model performance", "DV"},
      {"10e", "Methods", "model updating", "V"},
      {"11", "Methods", "risk groups", "DV"},
      {"12", "Methods", "differences from the development data", "V"},
      {"13a", "Results", "flow of participants, outcome events", "DV"},
      {"13b", "Results", "characteristics of participants, missing data", "DV"},
      {"13c", "Results", "comparison with the development data", "V"},
      {"14a", "Results", "participants and events in each analysis", "D"},
      {"14b", "Results", "unadjusted associations", "D"},
      {"15a", "Results", "the full model", "D"},
      {"15b", "Results", "how to use the model", "D"},
      {"16", "Results", "model performance with intervals", "DV"},
      {"17", "Results", "results of model updating", "V"},
      {"18", "Discussion", "limitations", "DV"},
      {"19a", "Discussion", "validation results against development", "V"},
      {"19b", "Discussion", "overall interpretation", "DV"},
      {"20", "Discussion", "implications and use", "DV"},
      {"21", "Other information", "supplementary material", "DV"},
      {"22", "Other information", "funding", "DV"}};
  const std::size_t K = sizeof(it) / sizeof(it[0]);
  static const char *const tn[] = {"D", "V", "DV"};
  int ty = 0;
  CK(pickd(c, "type", tn, 3, 0, ty));
  std::vector<int> has(K, 0);
  std::vector<std::string> wh(K);
  if (c.has("ans")) {
    const Val &o = c["ans"];
    if (o.t != Val::OBJ) return c.fail("`ans` must be named by the item identifiers.");
    std::vector<std::size_t> k(o.k.size(), K);
    for (std::size_t j = 0; j < o.k.size(); ++j) {
      std::string lo = o.k[j];
      for (char &ch : lo) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
      for (std::size_t q = 0; q < K; ++q) {
        if (lo == it[q][0]) k[j] = q;
      }
      if (k[j] == K) return c.fail("`ans` names an item TRIPOD does not have: %s.", o.k[j].c_str());
    }
    for (std::size_t j = 0; j < k.size(); ++j) {
      for (std::size_t q = 0; q < j; ++q) {
        if (k[q] == k[j]) return c.fail("`ans` names item %s twice.", it[k[j]][0]);
      }
    }
    for (const Val &e : o.a) {
      if ((e.t == Val::ARR && e.a.size() != 1) || e.t == Val::OBJ) {
        return c.fail("`ans` must give one value per item.");
      }
    }
    for (std::size_t j = 0; j < k.size(); ++j) {
      const Val &e = o.a[j].t == Val::ARR ? o.a[j].a[0] : o.a[j];
      std::string s;
      if (e.t == Val::NUL || (e.t == Val::BOOL && !e.b)) continue;
      if (e.t == Val::BOOL) s = "yes";
      else if (!lab(e, s)) continue;
      if (s.empty()) continue;
      has[k[j]] = 1;
      wh[k[j]] = s;
    }
  }
  std::vector<std::string> a0, a1, a2, a3, miss;
  std::vector<int> need(K), done(K);
  Val wv = varr();
  for (std::size_t q = 0; q < K; ++q) {
    a0.push_back(it[q][0]);
    a1.push_back(it[q][1]);
    a2.push_back(it[q][2]);
    a3.push_back(it[q][3]);
    need[q] = ty == 2 || std::strchr(it[q][3], tn[ty][0]) != nullptr;
    done[q] = has[q];
    wv.a.push_back(has[q] ? vstr(wh[q]) : Val());
    if (need[q] && !has[q]) miss.push_back(it[q][0]);
  }
  Frame f;
  f.str("item", a0);
  f.str("section", a1);
  f.str("topic", a2);
  f.str("study", a3);
  f.lgl("need", need.data(), K);
  f.add("where", wv);
  f.lgl("done", done.data(), K);
  out = vobj();
  put(out, "tab", f.o);
  put(out, "miss", unbox(vstrs(miss)));
  put(out, "type", vstr(tn[ty]));
  return true;
}

}  // namespace rk
