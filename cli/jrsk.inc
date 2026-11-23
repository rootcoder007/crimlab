// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
  if (e->t == Val::NUM && e->n == std::floor(e->n) && e->n >= 1 && e->n <= sat<double>(lev.size())) {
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
  const double h = (sat<double>(v.size()) - 1) * p;
  const std::size_t i = sat<std::size_t>(std::floor(h));
  if (i + 1 >= v.size()) return v.back();
  return v[i] + (h - sat<double>(i)) * (v[i + 1] - v[i]);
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
        phi.push_back(hi / (1 - hi));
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

}  // namespace rk
