// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The tree learners (src/lrntr.cpp, src/lrnrf.cpp, src/lrnbst.cpp):
// cartr(), rfcls() and sgbst() with the checks of R/lrn*.R in their words.
// The JSON entry takes numeric predictors only (a matrix, an array of
// rows); categorical columns are for the R function. Classes are the
// sorted distinct values of `y`: numerically when all are numbers, as
// text (byte by byte) otherwise, as R sorts them. Needs src/lrn.h, included
// at the top of jrun.cpp (outside its anonymous namespace).

namespace jlrn {

// y as classes 0..K-1 with their labels.
inline bool cls(Ctx &c, const Val &o, int n, std::vector<int> &k, std::vector<std::string> &lev) {
  Dv d;
  if (readd(o, d) == NUM && d.n() == sat<std::size_t>(n)) {
    std::vector<double> u = d.v;
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    k.assign(sat<std::size_t>(n), 0);
    for (int i = 0; i < n; ++i) k[i] = sat<int>(std::lower_bound(u.begin(), u.end(), d[i]) - u.begin());
    lev.clear();
    for (double v : u) lev.push_back(rfmt(v));
  } else {
    Lab L;
    CK(codes(c, o, "y", sat<std::size_t>(n), L));
    k = L.code;
    lev = L.lev;
  }
  if (lev.size() < 2) return c.fail("`y` is constant.");
  return true;
}

// .lrnw(): ones, or n numbers none negative, two positive.
inline bool wts(Ctx &c, int n, std::vector<double> &w) {
  w.assign(sat<std::size_t>(n), 1.0);
  if (!c.has("w")) return true;
  Dv d;
  CK(num(c, c["w"], "w", d, n, 0.0));
  int pos = 0;
  for (double e : d.v) pos += e > 0.0;
  if (pos < 2) return c.fail("`w` must be positive in at least two rows.");
  w = d.v;
  return true;
}

// .lrnfold(): K folds dealt from the seed over the rows of positive
// weight, or the fold of each row; folds from 0.
inline bool folds(Ctx &c, int n, unsigned int seed, const std::vector<double> &w, std::vector<int> &f, int &nf) {
  nf = 0;
  f.clear();
  if (!c.has("fold")) return true;
  int m = 0;
  for (double e : w) m += e > 0.0;
  Dv d;
  CK(num(c, c["fold"], "fold", d, -1, 1.0));
  if (d.n() == 1) {
    if (d[0] != std::floor(d[0]) || d[0] < 2 || d[0] > m) {
      return c.fail("`fold` must be from 2 to the %d rows of positive weight.", m);
    }
    nf = sat<int>(d[0]);
    std::vector<int> g(sat<std::size_t>(m)), iw(sat<std::size_t>(m) + 1);
    CK(kchk(c, clab_kfold(m, nf, seed, g.data(), iw.data())));
    f.assign(sat<std::size_t>(n), 0);
    int q = 0;
    for (int i = 0; i < n; ++i) {
      if (w[i] > 0.0) f[i] = g[q++];
    }
    return true;
  }
  if (d.n() != sat<std::size_t>(n)) return c.fail("`fold` must be one number or one fold per row of `x`, %d.", n);
  std::vector<int> f1;
  CK(lfolds(c, c["fold"], "fold", n, f1, nf));
  f = f1;
  return true;
}

inline bool seedd(Ctx &c, unsigned int &s) {
  Dv d;
  Val z;
  CK(num(c, arg(c, "seed", z, 1), "seed", d, 1, 0.0));
  if (d[0] != std::floor(d[0]) || d[0] > 4294967295.0) {
    return c.fail("`seed` must be one whole number from 0 to 4294967295.");
  }
  s = static_cast<unsigned int>(d[0]);
  return true;
}

inline bool newx(Ctx &c, int p, const std::vector<double> &xv, int n, std::vector<double> &tv, int &nt) {
  if (!c.has("newx")) {
    tv = xv;
    nt = n;
    return true;
  }
  int pt = 0;
  CK(lmat(c, c["newx"], "newx", nt, pt, tv));
  if (pt != p) return c.fail("`newx` must be a numeric matrix with the %d columns of `x` and at least one row.", p);
  return true;
}

// .cknum(positive = TRUE): one positive number
inline bool pos(Ctx &c, const char *nm, double def, double &v) {
  Val z;
  Dv d;
  CK(num(c, arg(c, nm, z, def), nm, d, 1));
  if (!(d[0] > 0.0)) return c.fail("`%s` must be positive.", nm);
  v = d[0];
  return true;
}

// NaN as null, the NA of R
inline Val nulls(const std::vector<double> &v) {
  Val a = varr();
  for (double e : v) a.a.push_back(std::isnan(e) ? Val() : vnum(e));
  return a;
}
// the names R gives the columns of a matrix without names
inline std::vector<std::string> xnm(int p) {
  std::vector<std::string> v;
  for (int j = 1; j <= p; ++j) v.push_back("x" + std::to_string(j));
  return v;
}

inline Val labs(const std::vector<std::string> &lev, const std::vector<int> &k) {
  Val v = varr();
  for (int e : k) v.a.push_back(e < 0 ? Val() : vstr(lev[sat<std::size_t>(e)]));
  return v;
}

// A learner's model in its portable form ("crimlab model", version 1; the
// fields are documented in R/lrprd.R), written as R writes it: a vector of
// one value as that value, of none as [].
inline Val ivs(const std::vector<int> &v) { return unbox(vints(v)); }
inline Val mhead(const char *kind, const std::vector<std::string> &nm) {
  Val m = vobj();
  put(m, "fmt", vstr("crimlab model"));
  put(m, "ver", vnum(1));
  put(m, "kind", vstr(kind));
  put(m, "p", vnum(static_cast<double>(nm.size())));
  put(m, "nm", unbox(vstrs(nm)));
  return m;
}
// the categories of p numeric columns: none
inline void nocat(Val &m, int p) {
  put(m, "ncat", ivs(std::vector<int>(sat<std::size_t>(p), 0)));
  Val x = varr();
  for (int j = 0; j < p; ++j) x.a.push_back(varr());
  put(m, "xlev", x);
}

}  // namespace jlrn

bool cartr(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  int sur = 0;
  CK(wholed(c, "sur", 0, 0, sur));
  if (sur > 100) return c.fail("`sur` must be at most 100.");
  CK(lmat(c, c["x"], "x", n, p, xv, sur > 0));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  CK(jlrn::wts(c, n, w));
  // with surrogates, a row with a missing y is dropped (weight 0), its value
  // replaced by one present; R says so in a message, the bridge in the
  // result's warnings
  Val yin = c["y"];
  if (sur > 0 && yin.t == Val::ARR && yin.a.size() == sat<std::size_t>(n)) {
    auto miss = [](const Val &e) { return e.t == Val::NUL || (e.t == Val::NUM && std::isnan(e.n)); };
    const Val *fill1 = nullptr;
    for (const Val &e : yin.a) {
      if (!miss(e) && !fill1) fill1 = &e;
    }
    const Val f1v = fill1 ? *fill1 : Val();
    int nd = 0;
    for (int i = 0; fill1 && i < n; ++i) {
      if (!miss(yin.a[sat<std::size_t>(i)])) continue;
      yin.a[sat<std::size_t>(i)] = f1v;
      w[sat<std::size_t>(i)] = 0.0;
      ++nd;
    }
    if (nd > 0) {
      char wb[96];
      std::snprintf(wb, sizeof wb, "cartr: %d row(s) with a missing `y` dropped", nd);
      c.warn.push_back(wb);
    }
  }
  Dv yd;
  const bool reg = readd(yin, yd) == NUM;
  std::vector<int> k;
  std::vector<std::string> lev;
  int K = 0;
  std::vector<double> prior, loss;
  if (reg) {
    CK(num(c, yin, "y", yd, n));
    bool diff = false;
    for (int i = 0; i < n; ++i) diff = diff || (w[i] > 0.0 && yd[i] != yd[0]);
    if (!diff) return c.fail("`y` is constant.");
    if (c.has("prior") || c.has("loss")) return c.fail("`prior` and `loss` are for classes, not for a numeric `y`.");
  } else {
    CK(jlrn::cls(c, yin, n, k, lev));
    K = sat<int>(lev.size());
    std::vector<double> nk(sat<std::size_t>(K), 0.0);
    double W = 0.0;
    for (int i = 0; i < n; ++i) {
      nk[k[i]] += w[i];
      W += w[i];
    }
    for (double e : nk) {
      if (!(e > 0.0)) return c.fail("every class of `y` needs a row of positive weight.");
    }
    prior.resize(nk.size());
    for (int j = 0; j < K; ++j) prior[j] = nk[j] / W;
    if (c.has("prior")) {
      Dv d;
      CK(num(c, c["prior"], "prior", d, K));
      double s = 0.0;
      for (double e : d.v) s += e;
      for (double e : d.v) {
        if (e <= 0.0 || std::fabs(s - 1.0) > 1e-8) return c.fail("`prior` must be positive and sum to 1.");
      }
      prior = d.v;
    }
    loss.assign(sat<std::size_t>(K) * K, 1.0);
    for (int j = 0; j < K; ++j) loss[j + K * j] = 0.0;
    if (c.has("loss")) {
      int r = 0, q = 0;
      CK(lmat(c, c["loss"], "loss", r, q, loss));
      if (r != K || q != K) return c.fail("`loss` must be a %d x %d matrix of finite numbers.", K, K);
      for (int a = 0; a < K; ++a) {
        for (int b = 0; b < K; ++b) {
          const double e = loss[a + K * b];
          if (a == b ? e != 0.0 : !(e > 0.0)) return c.fail("`loss` must be 0 on its diagonal and positive elsewhere.");
        }
      }
    }
  }
  int crit = 0, rule = 0, ms = 0, mb = 0, md = 0, mc = 0;
  static const char *const cr[] = {"gini", "entropy"}, *const ru[] = {"min", "1se"};
  CK(pickd(c, "crit", cr, 2, 0, crit));
  CK(pickd(c, "rule", ru, 2, 0, rule));
  CK(wholed(c, "minsplit", 20, 1, ms));
  CK(wholed(c, "minbkt", std::nearbyint(ms / 3.0), 1, mb));
  CK(wholed(c, "maxdepth", 30, 0, md));
  if (md > 30) return c.fail("`maxdepth` must be between 0 and 30.");
  CK(wholed(c, "maxcat", 10, 2, mc));
  if (mc > 15) return c.fail("`maxcat` must be between 2 and 15.");
  Dv cp;
  Val z;
  CK(num(c, arg(c, "cp", z, 0.01), "cp", cp, 1, 0.0));
  unsigned int sd = 0;
  CK(jlrn::seedd(c, sd));
  CK(jlrn::newx(c, p, xv, n, tv, nt));
  std::vector<int> fd;
  int nf = 0;
  CK(jlrn::folds(c, n, sd, w, fd, nf));
  // the rows of positive weight
  std::vector<int> ok;
  for (int i = 0; i < n; ++i) {
    if (w[i] > 0.0) ok.push_back(i);
  }
  const int m = sat<int>(ok.size());
  std::vector<double> x1(sat<std::size_t>(m) * p), y1, w1;
  std::vector<int> k1, f1;
  for (int q = 0; q < m; ++q) {
    const int i = ok[q];
    for (int j = 0; j < p; ++j) x1[sat<std::size_t>(j) * m + q] = xv[sat<std::size_t>(j) * n + i];
    w1.push_back(w[i]);
    if (reg) y1.push_back(yd[i]);
    else k1.push_back(k[i]);
    if (nf) f1.push_back(fd[i]);
  }
  std::vector<int> nc(sat<std::size_t>(p), 0);
  lrx::CartIn in = {x1.data(), m, p, nc.data(), reg ? 1 : 0, K, reg ? nullptr : k1.data(),
                    reg ? y1.data() : nullptr, w1.data(), reg ? nullptr : prior.data(),
                    reg ? nullptr : loss.data(), crit, ms, mb, md, mc, cp[0], nf, nf ? f1.data() : nullptr};
  in.sur = sur;
  lrx::CartOut o;
  CK(kchk(c, lrx::cart(in, o)));
  // the subtree chosen: the last row of the table, or by xerr
  const int nr = sat<int>(o.cp.size());
  int sel = nr - 1;
  if (nf) {
    sel = 0;
    for (int r = 1; r < nr; ++r) {
      if (o.xerr[r] < o.xerr[sel]) sel = r;
    }
    if (rule == 1) {
      const double lim = o.xerr[sel] + o.xstd[sel];
      for (int r = 0; r < nr; ++r) {
        if (o.xerr[r] <= lim) {
          sel = r;
          break;
        }
      }
    }
  }
  const double cps = o.cp[sel];
  const int nn = sat<int>(o.var.size()), S = reg ? 3 : K;
  // the nodes kept, in depth-first order
  std::vector<int> kept, stk = {0};
  while (!stk.empty()) {
    const int i = stk.back();
    stk.pop_back();
    kept.push_back(i);
    if (o.var[i] >= 0 && o.cmpl[i] > cps) {
      stk.push_back(o.rgt[i]);
      stk.push_back(i + 1);
    }
  }
  Val tr = vobj();
  std::vector<double> id, cut, nv, wt, rk;
  Val vr = varr(), yv = varr();
  for (int i : kept) {
    const bool lf = o.var[i] < 0 || o.cmpl[i] <= cps;
    id.push_back(o.id[i]);
    vr.a.push_back(vstr(lf ? std::string("<leaf>") : "x" + std::to_string(o.var[i] + 1)));
    cut.push_back(lf ? NaN : o.cut[i]);  // NA in R: written null below
    nv.push_back(o.n[i]);
    wt.push_back(o.wt[i]);
    rk.push_back(o.risk[i]);
    yv.a.push_back(reg ? vnum(o.yval[i]) : vstr(lev[sat<std::size_t>(o.yval[i])]));
  }
  put(tr, "node", vnums(id));
  put(tr, "var", vr);
  put(tr, "cut", jlrn::nulls(cut));
  put(tr, "n", vnums(nv));
  put(tr, "wt", vnums(wt));
  put(tr, "risk", vnums(rk));
  put(tr, "yval", yv);
  if (!reg) {
    // the class shares p(k | t) = prior_k N_k(t) / N_k(root), normalised
    for (int j = 0; j < K; ++j) {
      std::vector<double> pr;
      for (int i : kept) {
        double s = 0.0;
        for (int q = 0; q < K; ++q) s += prior[q] * o.cnt[sat<std::size_t>(i) * S + q] / o.cnt[q];
        pr.push_back(prior[j] * o.cnt[sat<std::size_t>(i) * S + j] / o.cnt[j] / s);
      }
      put(tr, lev[sat<std::size_t>(j)].c_str(), vnums(pr));
    }
  }
  Val tab = vobj();
  std::vector<double> ns(o.nsplit.begin(), o.nsplit.end());
  put(tab, "cp", vnums(o.cp));
  put(tab, "nsplit", vnums(ns));
  put(tab, "relerr", vnums(o.rel));
  put(tab, "xerr", jlrn::nulls(nf ? o.xerr : std::vector<double>(sat<std::size_t>(nr), NaN)));
  put(tab, "xstd", jlrn::nulls(nf ? o.xstd : std::vector<double>(sat<std::size_t>(nr), NaN)));
  std::vector<int> at(sat<std::size_t>(nt));
  std::vector<int> cat(sat<std::size_t>(nn), -1), cs;
  lrx::cartrun(tv.data(), nt, nc.data(), nn, o.var.data(), o.cut.data(), cat.data(), cs.data(), o.rgt.data(),
               o.cmpl.data(), cps, at.data());
  out = vobj();
  put(out, "tree", tr);
  put(out, "cptab", tab);
  put(out, "cp", vnum(cps));
  if (reg) {
    std::vector<double> pr;
    for (int a : at) pr.push_back(o.yval[a]);
    put(out, "pred", vauto(pr));
  } else {
    std::vector<int> pk;
    for (int a : at) pk.push_back(sat<int>(o.yval[a]));
    put(out, "pred", jlrn::labs(lev, pk));
  }
  put(out, "type", vstr(reg ? "reg" : "class"));
  // the model lrprd() forecasts from: the whole tree, cut point and gain 0
  // at a leaf, and for classes p(k | t) as R computes it (prior_k /
  // N_k(root) times N_k(t), over the row's sum)
  Val mo = jlrn::mhead("cartr", jlrn::xnm(p));
  jlrn::nocat(mo, p);
  put(mo, "lev", vstrs(lev));
  put(mo, "cp", vnum(cps));
  std::vector<double> cz = o.cut, gz = o.gain;
  for (int i = 0; i < nn; ++i) {
    if (o.var[i] < 0) cz[i] = gz[i] = 0.0;
  }
  put(mo, "id", vauto(o.id));
  put(mo, "var", jlrn::ivs(o.var));
  put(mo, "cut", vauto(cz));
  put(mo, "cat", jlrn::ivs(o.cat));
  put(mo, "cs", jlrn::ivs(o.cs));
  put(mo, "rgt", jlrn::ivs(o.rgt));
  put(mo, "cmpl", vauto(o.cmpl));
  put(mo, "yval", vauto(o.yval));
  put(mo, "n", jlrn::ivs(o.n));
  put(mo, "wt", vauto(o.wt));
  put(mo, "risk", vauto(o.risk));
  put(mo, "gain", vauto(gz));
  if (sur > 0) {
    // the surrogate splits (src/lrn.h, CartOut), indices from 0
    auto ivs = [](const std::vector<int> &v) { return vnums(std::vector<double>(v.begin(), v.end())); };
    put(mo, "soff", ivs(o.soff));
    put(mo, "svar", ivs(o.svar));
    put(mo, "scut", vnums(o.scut));
    put(mo, "sdir", ivs(o.sdir));
    put(mo, "sagr", vnums(o.sagr));
    put(mo, "maj", ivs(o.maj));
    put(mo, "scat", ivs(o.scat));
    put(mo, "scs", ivs(o.scs));
  }
  if (!reg) {
    std::vector<double> pm(sat<std::size_t>(nn) * K);
    for (int i = 0; i < nn; ++i) {
      long double s = 0.0L;
      for (int j = 0; j < K; ++j) {
        const double e = o.cnt[sat<std::size_t>(i) * S + j] * (prior[j] / o.cnt[j]);
        pm[i + sat<std::size_t>(nn) * j] = e;
        s += e;
      }
      for (int j = 0; j < K; ++j) pm[i + sat<std::size_t>(nn) * j] /= static_cast<double>(s);
    }
    put(mo, "prob", vmat(pm, nn, K));
  }
  put(out, "mdl", mo);
  return true;
}

bool rfcls(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  std::vector<int> k;
  std::vector<std::string> lev;
  CK(jlrn::cls(c, c["y"], n, k, lev));
  const int K = sat<int>(lev.size());
  const bool hw = c.has("w");
  CK(jlrn::wts(c, n, w));
  int rp = 1, ntr = 0, mt = 0, mn = 0, mc = 0, im = 0, kp = 0;
  CK(lflag(c, "repl", true, rp));
  std::vector<int> nb;
  std::vector<int> nk(sat<std::size_t>(K), 0);
  for (int i = 0; i < n; ++i) nk[k[i]] += w[i] > 0.0;
  if (!c.has("nbag")) {
    int m = 0;
    for (int e : nk) m += e;
    nb.push_back(m);
  } else {
    Dv d;
    CK(num(c, c["nbag"], "nbag", d));
    if (d.n() != sat<std::size_t>(K)) return c.fail("`nbag` must have one value per class of `y`, %d.", K);
    double s = 0.0;
    for (double e : d.v) {
      if (e < 0 || e != std::floor(e)) return c.fail("`nbag` must be whole numbers, none negative, not all 0.");
      s += e;
    }
    if (s < 1) return c.fail("`nbag` must be whole numbers, none negative, not all 0.");
    for (int j = 0; j < K; ++j) {
      const int b = sat<int>(d[j]);
      if (b > 0 && (nk[j] == 0 || (!rp && b > nk[j]))) {
        return c.fail("`nbag` asks for %d rows of class %s, which has %d of positive weight%s.", b, lev[j].c_str(),
                      nk[j], nk[j] > 0 ? " (draws without replacement)" : "");
      }
      nb.push_back(b);
    }
  }
  CK(wholed(c, "ntree", 500, 1, ntr));
  mt = std::max(sat<int>(std::floor(std::sqrt(p))), 1);
  if (c.has("mtry")) CK(whole(c, c["mtry"], "mtry", 1, mt));
  if (mt > p) return c.fail("`mtry` must be between 1 and %d.", p);
  CK(wholed(c, "minnode", 1, 1, mn));
  CK(wholed(c, "maxcat", 10, 2, mc));
  if (mc > 15) return c.fail("`maxcat` must be between 2 and 15.");
  CK(lflag(c, "imp", false, im));
  CK(lflag(c, "keep", false, kp));
  unsigned int sd = 0;
  CK(jlrn::seedd(c, sd));
  const bool hx = c.has("newx");
  if (hx) CK(jlrn::newx(c, p, xv, n, tv, nt));
  std::vector<int> nc(sat<std::size_t>(p), 0);
  const lrx::RfIn in = {xv.data(), n, p, nc.data(), K, k.data(), hw ? w.data() : nullptr, c.has("nbag") ? 1 : 0,
                        nb.data(), rp, ntr, mt, mn, mc, im, kp, sd, hx ? tv.data() : nullptr, hx ? nt : 0};
  lrx::RfOut o;
  CK(kchk(c, lrx::rfcls(in, o)));
  // forecasts, margins, the table and its two readings
  std::vector<int> cl(sat<std::size_t>(n), -1);
  std::vector<double> mg(sat<std::size_t>(n), NaN), conf(sat<std::size_t>(K) * K, 0.0);
  for (int i = 0; i < n; ++i) {
    if (o.noob[i] == 0) continue;
    int b = 0;
    double oth = -HUGE_VAL;
    for (int j = 1; j < K; ++j) {
      if (o.vote[sat<std::size_t>(j) * n + i] > o.vote[sat<std::size_t>(b) * n + i]) b = j;
    }
    for (int j = 0; j < K; ++j) {
      if (j != k[i]) oth = std::fmax(oth, o.vote[sat<std::size_t>(j) * n + i]);
    }
    cl[i] = b;
    mg[i] = o.vote[sat<std::size_t>(k[i]) * n + i] - oth;
    conf[k[i] + sat<std::size_t>(K) * b] += 1.0;
  }
  std::vector<double> ce(sat<std::size_t>(K)), fe(sat<std::size_t>(K));
  for (int j = 0; j < K; ++j) {
    double r = 0.0, s = 0.0;
    for (int q = 0; q < K; ++q) {
      r += conf[j + sat<std::size_t>(K) * q];
      s += conf[q + sat<std::size_t>(K) * j];
    }
    ce[j] = 1.0 - conf[j + sat<std::size_t>(K) * j] / r;
    fe[j] = 1.0 - conf[j + sat<std::size_t>(K) * j] / s;
  }
  out = vobj();
  put(out, "vote", vmat(o.vote, n, K));
  put(out, "class", jlrn::labs(lev, cl));
  put(out, "margin", vauto(mg));
  put(out, "noob", vints(o.noob));
  put(out, "conf", vmat(conf, K, K));
  Val er = vobj();
  put(er, "class", vstrs(lev));
  put(er, "cerr", vnums(ce));
  put(er, "ferr", vnums(fe));
  put(out, "err", er);
  put(out, "imp", im ? vmat(o.imp, p, K + 1) : Val());
  if (hx) {
    std::vector<int> pk(sat<std::size_t>(nt));
    for (int i = 0; i < nt; ++i) {
      int b = 0;
      for (int j = 1; j < K; ++j) {
        if (o.pvote[sat<std::size_t>(j) * nt + i] > o.pvote[sat<std::size_t>(b) * nt + i]) b = j;
      }
      pk[i] = b;
    }
    put(out, "pred", jlrn::labs(lev, pk));
    put(out, "pvote", vmat(o.pvote, nt, K));
  } else {
    put(out, "pred", Val());
    put(out, "pvote", Val());
  }
  put(out, "lev", vstrs(lev));
  std::vector<double> nbd(nb.begin(), nb.end());
  put(out, "nbag", vauto(nbd));
  if (kp) {
    // the forest as the model rfprd() reads (cli/jrfp.inc); numeric
    // columns only on the bridge, named as R names unnamed ones
    Val md = vobj(), xl = varr();
    std::vector<std::string> nm;
    for (int j = 0; j < p; ++j) {
      nm.push_back("x" + std::to_string(j + 1));
      xl.a.push_back(varr());
    }
    put(md, "fmt", vstr("crimlab forest"));
    put(md, "ver", vnum(1));
    put(md, "kind", vstr("rfcls"));
    put(md, "p", vnum(p));
    put(md, "lev", unbox(vstrs(lev)));
    put(md, "nm", unbox(vstrs(nm)));
    put(md, "ncat", unbox(vints(nc)));
    put(md, "xlev", xl);
    put(md, "off", unbox(vints(o.m.off)));
    put(md, "var", unbox(vints(o.m.var)));
    put(md, "cut", unbox(vnums(o.m.cut)));
    put(md, "cat", unbox(vints(o.m.cat)));
    put(md, "cs", unbox(vints(o.m.cs)));
    put(md, "rgt", unbox(vints(o.m.rgt)));
    put(md, "lc", unbox(vints(o.m.lc)));
    put(out, "mdl", md);
  }
  return true;
}

bool sgbst(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  static const char *const fm[] = {"binomial", "gaussian", "poisson", "laplace", "quantile", "adaboost", "multinom"};
  int f = 0;
  CK(pickd(c, "fam", fm, 7, 0, f));
  const int d = f == 0 ? 1 : (f == 1 ? 0 : f);
  CK(jlrn::wts(c, n, w));
  std::vector<double> y(sat<std::size_t>(n));
  std::vector<std::string> lev;
  int K = 0;
  if (d == 6) {
    // several classes: the codes 0..K-1, two of them with positive weight
    std::vector<int> k;
    CK(jlrn::cls(c, c["y"], n, k, lev));
    K = sat<int>(lev.size());
    std::vector<char> seen(sat<std::size_t>(K), 0);
    int ns2 = 0;
    for (int i = 0; i < n; ++i) {
      y[i] = k[i];
      if (w[i] > 0.0 && !seen[sat<std::size_t>(k[i])]) {
        seen[sat<std::size_t>(k[i])] = 1;
        ++ns2;
      }
    }
    if (ns2 < 2) return c.fail("two classes of `y` need a row of positive weight.");
  } else if (d == 1 || d == 5) {
    std::vector<int> k;
    CK(jlrn::cls(c, c["y"], n, k, lev));
    if (lev.size() != 2) return c.fail("`y` must have two classes for `fam = \"%s\"`.", fm[f]);
    bool a = false, b = false;
    for (int i = 0; i < n; ++i) {
      y[i] = k[i];
      if (w[i] > 0.0) (k[i] ? a : b) = true;
    }
    if (!(a && b)) return c.fail("both classes of `y` need a row of positive weight.");
  } else {
    Dv yd;
    if (readd(c["y"], yd) != NUM) return c.fail("`y` must be numbers for `fam = \"%s\"`.", fm[f]);
    CK(num(c, c["y"], "y", yd, n));
    y = yd.v;
    double s = 0.0;
    bool neg = false;
    for (int i = 0; i < n; ++i) {
      s += w[i] * y[i];
      neg = neg || y[i] < 0;
    }
    if (d == 2 && (neg || s <= 0)) return c.fail("`y` must be counts, none negative and not all 0.");
  }
  double al = 0.5, bag = 0.5;
  if (c.has("alpha")) CK(one(c, c["alpha"], "alpha", 0.0, 1.0, al));
  Dv sh, ns, bg;
  Val z1, z2, z3;
  CK(num(c, arg(c, "shr", z1, 0.1), "shr", sh, -1, 0.0, true));
  CK(num(c, arg(c, "nsplit", z2, 1), "nsplit", ns, -1, 1.0));
  for (double e : ns.v) {
    if (e != std::floor(e) || e > 30) return c.fail("`nsplit` must be whole numbers from 1 to 30.");
  }
  CK(num(c, arg(c, "bag", z3, 0.5), "bag", bg, 1, 0.0, true));
  bag = bg[0];
  int pos = 0;
  for (double e : w) pos += e > 0.0;
  if (bag > 1 || std::floor(bag * pos) < 1) return c.fail("`bag` must leave at least one row in each bag.");
  int ntr = 0, mn = 0;
  CK(wholed(c, "ntree", 100, 1, ntr));
  CK(wholed(c, "minnode", 10, 1, mn));
  unsigned int sd = 0;
  CK(jlrn::seedd(c, sd));
  CK(jlrn::newx(c, p, xv, n, tv, nt));
  if (!c.has("fold") && (sh.n() > 1 || ns.n() > 1)) {
    return c.fail("several `shr` or `nsplit` need `fold` to choose among them.");
  }
  std::vector<int> fd;
  int nf = 0;
  CK(jlrn::folds(c, n, sd, w, fd, nf));
  std::vector<int> nc(sat<std::size_t>(p), 0);
  double shr = sh[0];
  int nsp = sat<int>(ns[0]), mbest = ntr;
  Val cvt = vobj();
  std::vector<double> cvp;
  if (nf) {
    // the grid with nsplit varying fastest, as expand.grid(); cvp the
    // path of each setting, a column each
    std::vector<double> gn, gs, gm, ge;
    double be = HUGE_VAL;
    for (double s : sh.v) {
      for (double q : ns.v) {
        lrx::BstIn in = {xv.data(), n, p, nc.data(), d, al, y.data(), w.data(), ntr, sat<int>(q), mn, 10, s, bag, sd, nf,
                         fd.data()};
        in.K = K;
        lrx::BstOut o;
        CK(kchk(c, lrx::sgbst(in, o)));
        int m = 0;
        for (int t = 1; t < ntr; ++t) {
          if (o.cv[t] < o.cv[m]) m = t;
        }
        cvp.insert(cvp.end(), o.cv.begin(), o.cv.end());
        gn.push_back(q);
        gs.push_back(s);
        gm.push_back(m + 1);
        ge.push_back(o.cv[m]);
        if (o.cv[m] < be) {
          be = o.cv[m];
          shr = s;
          nsp = sat<int>(q);
          mbest = m + 1;
        }
      }
    }
    put(cvt, "nsplit", vnums(gn));
    put(cvt, "shr", vnums(gs));
    put(cvt, "ntree", vnums(gm));
    put(cvt, "err", vnums(ge));
  }
  lrx::BstIn in = {xv.data(), n, p, nc.data(), d, al, y.data(), w.data(), mbest, nsp, mn, 10, shr, bag, sd, 0,
                   nullptr};
  in.K = K;
  lrx::BstOut o;
  CK(kchk(c, lrx::sgbst(in, o)));
  std::vector<double> pf(sat<std::size_t>(nt) * sat<std::size_t>(d == 6 ? K : 1));
  for (int k = 0; k < (d == 6 ? K : 1); ++k) {
    // fam multinom: the trees class by class (src/lrn.h)
    lrx::bstrun(tv.data(), nt, nc.data(), d == 6 ? o.f0k[sat<std::size_t>(k)] : o.f0, mbest,
                o.m.off.data() + sat<std::size_t>(k) * sat<std::size_t>(mbest), o.m.var.data(), o.m.cut.data(),
                o.m.cat.data(), o.m.cs.data(), o.m.lft.data(), o.m.rgt.data(), o.m.val.data(),
                pf.data() + sat<std::size_t>(k) * sat<std::size_t>(nt));
  }
  for (int i = 0; d == 6 && i < nt; ++i) {
    // the softmax of the K links
    double mx = -HUGE_VAL, sm = 0.0;
    for (int k = 0; k < K; ++k) mx = std::fmax(mx, pf[sat<std::size_t>(k) * sat<std::size_t>(nt) + sat<std::size_t>(i)]);
    for (int k = 0; k < K; ++k) {
      double &e = pf[sat<std::size_t>(k) * sat<std::size_t>(nt) + sat<std::size_t>(i)];
      e = std::exp(e - mx);
      sm += e;
    }
    for (int k = 0; k < K; ++k) pf[sat<std::size_t>(k) * sat<std::size_t>(nt) + sat<std::size_t>(i)] /= sm;
  }
  for (double &e : pf) {
    if (d == 1) e = 1.0 / (1.0 + std::exp(-e));
    else if (d == 2) e = std::exp(e);
    else if (d == 5) e = 1.0 / (1.0 + std::exp(-2.0 * e));
  }
  double s = 0.0;
  for (double e : o.infl) s += e;
  if (s > 0.0) {
    for (double &e : o.infl) e = 100.0 * e / s;
  }
  out = vobj();
  put(out, "f0", d == 6 ? vauto(o.f0k) : vnum(o.f0));
  put(out, "fit", d == 6 ? vmat(o.fit, n, K) : vauto(o.fit));
  put(out, "pred", d == 6 ? vmat(pf, nt, K) : vauto(pf));
  put(out, "dev", vauto(o.dev));
  put(out, "cvtab", nf ? cvt : Val());
  put(out, "cvpath", nf ? vmat(cvp, ntr, sat<int>(cvp.size() / sat<std::size_t>(ntr))) : Val());
  put(out, "ntree", vnum(mbest));
  put(out, "shr", vnum(shr));
  put(out, "nsplit", vnum(nsp));
  put(out, "fam", vstr(fm[f]));
  put(out, "lev", lev.empty() ? Val() : vstrs(lev));
  put(out, "infl", nvec(jlrn::xnm(p), o.infl.data()));
  Val md = jlrn::mhead("sgbst", jlrn::xnm(p));
  jlrn::nocat(md, p);
  put(md, "fam", vstr(fm[f]));
  put(md, "lev", vstrs(lev));
  put(md, "f0", d == 6 ? vauto(o.f0k) : vnum(o.f0));
  put(md, "ntree", vnum(mbest));
  put(md, "off", jlrn::ivs(o.m.off));
  put(md, "var", jlrn::ivs(o.m.var));
  put(md, "cut", vauto(o.m.cut));
  put(md, "cat", jlrn::ivs(o.m.cat));
  put(md, "cs", jlrn::ivs(o.m.cs));
  put(md, "lft", jlrn::ivs(o.m.lft));
  put(md, "rgt", jlrn::ivs(o.m.rgt));
  put(md, "val", vauto(o.m.val));
  put(out, "mdl", md);
  return true;
}

bool svmfit(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  std::vector<int> k;
  std::vector<std::string> lev;
  CK(jlrn::cls(c, c["y"], n, k, lev));
  if (lev.size() != 2) return c.fail("`y` must have two classes.");
  double cost = 1.0, gamma = 1.0 / p, eps = 0.001;
  CK(jlrn::pos(c, "cost", 1.0, cost));
  if (c.has("gamma")) CK(jlrn::pos(c, "gamma", 1.0, gamma));
  std::vector<double> cw = {1.0, 1.0};
  if (c.has("cw")) {
    Dv d;
    CK(num(c, c["cw"], "cw", d, 2));
    if (!(d[0] > 0.0 && d[1] > 0.0)) return c.fail("`cw` must be positive.");
    cw = d.v;
  }
  CK(jlrn::wts(c, n, w));
  CK(jlrn::pos(c, "eps", 0.001, eps));
  int mx = 0;
  CK(wholed(c, "maxit", 1e6, 1, mx));
  CK(jlrn::newx(c, p, xv, n, tv, nt));
  std::vector<int> ok;
  bool a = false, b = false;
  for (int i = 0; i < n; ++i) {
    if (w[i] > 0.0) {
      ok.push_back(i);
      (k[i] ? a : b) = true;
    }
  }
  if (!(a && b)) return c.fail("both classes of `y` need a row of positive weight.");
  const int m = sat<int>(ok.size());
  std::vector<double> xo(sat<std::size_t>(m) * p), cb;
  std::vector<int> yo;
  for (int q = 0; q < m; ++q) {
    const int i = ok[q];
    for (int j = 0; j < p; ++j) xo[sat<std::size_t>(j) * m + q] = xv[sat<std::size_t>(j) * n + i];
    yo.push_back(2 * k[i] - 1);
    cb.push_back(cost * cw[k[i]] * w[i]);
  }
  const lrx::SvmIn in = {xo.data(), m, p, yo.data(), cb.data(), gamma, eps, mx};
  lrx::SvmOut o;
  CK(kchk(c, lrx::svmfit(in, o)));
  if (!o.conv) c.warn.push_back("svmfit: no convergence in " + std::to_string(mx) + " iterations");
  std::vector<double> dx(sat<std::size_t>(n)), dt(sat<std::size_t>(nt));
  const int ns = sat<int>(o.sv.size());
  lrx::svmrun(xo.data(), m, p, o.sv.data(), ns, o.coef.data(), o.rho, gamma, xv.data(), n, dx.data());
  lrx::svmrun(xo.data(), m, p, o.sv.data(), ns, o.coef.data(), o.rho, gamma, tv.data(), nt, dt.data());
  std::vector<int> ck, pk, sv;
  std::vector<double> conf(4, 0.0);
  for (int i = 0; i < n; ++i) {
    ck.push_back(dx[i] > 0.0);
    conf[k[i] + 2 * ck.back()] += 1.0;
  }
  for (int i = 0; i < nt; ++i) pk.push_back(dt[i] > 0.0);
  for (int s : o.sv) sv.push_back(ok[s] + 1);
  out = vobj();
  put(out, "dec", vauto(dx));
  put(out, "class", jlrn::labs(lev, ck));
  put(out, "pred", jlrn::labs(lev, pk));
  put(out, "sv", vauto(std::vector<double>(sv.begin(), sv.end())));
  put(out, "coef", vauto(o.coef));
  put(out, "rho", vnum(o.rho));
  put(out, "obj", vnum(o.obj));
  put(out, "iter", vnum(o.iter));
  put(out, "conv", vbool(o.conv != 0));
  put(out, "conf", vmat(conf, 2, 2));
  // the support vectors as rows of the model
  std::vector<double> sx(sat<std::size_t>(ns) * p);
  for (int q = 0; q < ns; ++q) {
    for (int j = 0; j < p; ++j) sx[q + sat<std::size_t>(ns) * j] = xo[sat<std::size_t>(j) * m + o.sv[q]];
  }
  Val md = jlrn::mhead("svmfit", jlrn::xnm(p));
  put(md, "lev", vstrs(lev));
  put(md, "gamma", vnum(gamma));
  put(md, "rho", vnum(o.rho));
  put(md, "coef", vauto(o.coef));
  put(md, "x", vmat(sx, ns, p));
  put(out, "mdl", md);
  return true;
}

bool mlpfit(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  static const char *const fm[] = {"gaussian", "binomial"};
  int f = 0, sz = 0, mx = 0;
  CK(pickd(c, "fam", fm, 2, 0, f));
  CK(wholed(c, "size", 2, 1, sz));
  if (sz > 1000) return c.fail("`size` must be between 1 and 1000.");
  const int nw = sz * (p + 2) + 1;
  CK(jlrn::wts(c, n, w));
  std::vector<double> y(sat<std::size_t>(n));
  std::vector<std::string> lev;
  if (f == 1) {
    std::vector<int> k;
    CK(jlrn::cls(c, c["y"], n, k, lev));
    if (lev.size() != 2) return c.fail("`y` must have two classes.");
    for (int i = 0; i < n; ++i) y[i] = k[i];
  } else {
    Dv yd;
    if (readd(c["y"], yd) != NUM) return c.fail("`y` must be numbers.");
    CK(num(c, c["y"], "y", yd, n));
    y = yd.v;
  }
  Dv dc, at, rt;
  Val z1, z2, z3;
  CK(num(c, arg(c, "decay", z1, 0), "decay", dc, 1, 0.0));
  CK(wholed(c, "maxit", 100, 0, mx));
  CK(num(c, arg(c, "abstol", z2, 1e-4), "abstol", at, 1));
  CK(num(c, arg(c, "reltol", z3, 1e-8), "reltol", rt, 1, 0.0));
  static const char *const fnm[] = {"bfgs", "newton"};
  int fi = 0;
  if (c.has("finish")) {
    const Val &fv = c["finish"];
    if (fv.t == Val::STR && fv.s == fnm[1]) fi = 1;
    else if (fv.t != Val::STR || fv.s != fnm[0])
      return c.fail("`finish` must be one of \"bfgs\", \"newton\", not \"%s\".", fv.t == Val::STR ? fv.s.c_str() : "?");
  }
  std::vector<double> w0;
  if (c.has("wts")) {
    Dv d;
    CK(num(c, c["wts"], "wts", d));
    if (d.n() != sat<std::size_t>(nw)) return c.fail("`wts` must have %d values.", nw);
    w0 = d.v;
  } else {
    Dv rg;
    Val z4;
    CK(num(c, arg(c, "rang", z4, 0.7), "rang", rg, 1, 0.0));
    unsigned int sd = 0;
    CK(jlrn::seedd(c, sd));
    kutil::rng g(static_cast<std::uint64_t>(sd) * 1000003ULL + 29ULL);
    for (int q = 0; q < nw; ++q) w0.push_back((2.0 * g.unif() - 1.0) * rg[0]);
  }
  CK(jlrn::newx(c, p, xv, n, tv, nt));
  const lrx::MlpIn in = {xv.data(), n, p, sz, f, y.data(), w.data(), w0.data(), dc[0], mx, at[0], rt[0], fi};
  lrx::MlpOut o;
  CK(kchk(c, lrx::mlpfit(in, o)));
  if (!o.conv) c.warn.push_back("mlpfit: no convergence in " + std::to_string(mx) + " iterations");
  std::vector<double> pf(sat<std::size_t>(nt));
  lrx::mlprun(p, sz, f, o.wts.data(), tv.data(), nt, pf.data());
  out = vobj();
  put(out, "fit", vauto(o.fit));
  put(out, "pred", vauto(pf));
  put(out, "wts", vauto(o.wts));
  put(out, "value", vnum(o.value));
  put(out, "iter", vnum(o.iter));
  put(out, "conv", vbool(o.conv != 0));
  put(out, "finish", vstr(fnm[o.fin]));
  // one note is a text, as R writes a character of length 1; none, []
  put(out, "notes", o.note ? vstr(o.note) : varr());
  Val md = jlrn::mhead("mlpfit", jlrn::xnm(p));
  put(md, "fam", vstr(fm[f]));
  put(md, "size", vnum(sz));
  put(md, "lev", vstrs(lev));
  put(md, "wts", vauto(o.wts));
  put(out, "mdl", md);
  return true;
}

namespace jlrn {

// mean, sd and the type-7 quantiles at level of each column of the draws
// (nd draws of each of nc values, value by value)
inline Val bsum(const std::vector<double> &d, int nd, int nc, double lev, bool prob) {
  std::vector<double> es, sd, lo, hi, v(sat<std::size_t>(nd));
  const double a = (1.0 - lev) / 2.0;
  // R's quantile(type = 7): index 1 + (n - 1) p, and (1 - h) x[lo] + h
  // x[hi] where the two differ, in that order of operations
  auto qt = [&](double pr) {
    const double ix = 1 + (nd - 1) * pr, fl = std::floor(ix), h = ix - fl;
    const int f = sat<int>(fl) - 1;
    if (f + 1 >= nd || v[f + 1] == v[f]) return v[f];
    return (1 - h) * v[f] + h * v[f + 1];
  };
  for (int i = 0; i < nc; ++i) {
    double s = 0.0, ss = 0.0;
    for (int q = 0; q < nd; ++q) {
      double e = d[sat<std::size_t>(q) * nc + i];
      if (prob) e = 0.5 * std::erfc(-e / std::sqrt(2.0));
      v[q] = e;
      s += e;
    }
    const double mu = s / nd;
    for (double e : v) ss += (e - mu) * (e - mu);
    std::sort(v.begin(), v.end());
    es.push_back(mu);
    sd.push_back(nd > 1 ? std::sqrt(ss / (nd - 1)) : NaN);
    lo.push_back(qt(a));
    hi.push_back(qt(1.0 - a));
  }
  Val o = vobj();
  put(o, "est", vnums(es));
  put(o, "sd", nulls(sd));
  put(o, "lo", vnums(lo));
  put(o, "hi", vnums(hi));
  return o;
}

}  // namespace jlrn

bool bartfx(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  static const char *const fm[] = {"gaussian", "binomial"};
  int f = 0;
  CK(pickd(c, "fam", fm, 2, 0, f));
  CK(jlrn::wts(c, n, w));
  std::vector<double> y(sat<std::size_t>(n));
  double sg = 1.0;
  if (f == 1) {
    std::vector<int> k;
    std::vector<std::string> lev;
    CK(jlrn::cls(c, c["y"], n, k, lev));
    if (lev.size() != 2) return c.fail("`y` must have two classes.");
    for (int i = 0; i < n; ++i) y[i] = k[i];
  } else {
    Dv yd;
    if (readd(c["y"], yd) != NUM) return c.fail("`y` must be numbers.");
    CK(num(c, c["y"], "y", yd, n));
    y = yd.v;
  }
  {
    double s = 0.0, ss = 0.0;
    int m = 0;
    bool diff = false;
    for (int i = 0; i < n; ++i) {
      if (!(w[i] > 0.0)) continue;
      diff = diff || y[i] != y[0];
      s += y[i];
      ++m;
    }
    for (int i = 0; i < n; ++i) {
      if (w[i] > 0.0) ss += (y[i] - s / m) * (y[i] - s / m);
    }
    if (!diff) return c.fail("`y` is constant.");
    if (f == 0) sg = std::sqrt(ss / (m - 1));
  }
  if (f == 0 && c.has("sigest")) {
    Dv d;
    CK(num(c, c["sigest"], "sigest", d, 1, 0.0, true));
    sg = d[0];
  }
  int ntr = 0, nd = 0, nsk = 0, ncut = 0;
  CK(wholed(c, "ntree", 200, 1, ntr));
  CK(wholed(c, "ndpost", 1000, 1, nd));
  CK(wholed(c, "nskip", 100, 0, nsk));
  CK(wholed(c, "numcut", 100, 1, ncut));
  Dv bs, pw, kk, nu, q, lv;
  Val z[6];
  CK(num(c, arg(c, "base", z[0], 0.95), "base", bs, 1, 0.0));
  CK(num(c, arg(c, "power", z[1], 2), "power", pw, 1, 0.0));
  CK(num(c, arg(c, "k", z[2], 2), "k", kk, 1, 0.0, true));
  CK(num(c, arg(c, "nu", z[3], 3), "nu", nu, 1, 0.0, true));
  CK(num(c, arg(c, "q", z[4], 0.9), "q", q, 1, 0.0));
  CK(num(c, arg(c, "level", z[5], 0.95), "level", lv, 1, 0.0));
  if (bs[0] >= 1.0 || bs[0] == 0.0 || q[0] >= 1.0 || q[0] == 0.0) {
    return c.fail("`base` and `q` must be strictly between 0 and 1.");
  }
  if (lv[0] > 1.0) return c.fail("`level` must be at most 1.");
  unsigned int sd = 0;
  CK(jlrn::seedd(c, sd));
  const bool hx = c.has("newx");
  if (hx) CK(jlrn::newx(c, p, xv, n, tv, nt));
  static const char *const mvs[] = {"bd", "all"};
  int mv = 0;
  CK(pickd(c, "moves", mvs, 2, 0, mv));
  lrx::BartIn in = {xv.data(), n, p, y.data(), w.data(), f, ntr, nd, nsk, ncut, bs[0], pw[0], kk[0], nu[0], q[0],
                    sg, sd, hx ? tv.data() : nullptr, hx ? nt : 0};
  if (mv == 1) {
    in.pchg = 0.4;
    in.pswp = 0.1;
  }
  lrx::BartOut o;
  CK(kchk(c, lrx::bartfx(in, o)));
  out = vobj();
  put(out, "fit", jlrn::bsum(o.ftr, nd, n, lv[0], f == 1));
  put(out, "pred", hx ? jlrn::bsum(o.fte, nd, nt, lv[0], f == 1) : Val());
  put(out, "sigma", f == 0 ? vauto(o.sig) : Val());
  put(out, "acc", vnum(static_cast<double>(o.acc) / (static_cast<double>(ntr) * (nd + nsk))));
  put(out, "off", vnum(o.off));
  put(out, "moves", vstr(mvs[mv]));
  {
    // the splits on each column per kept draw and the inclusion proportions
    // vip as R's colMeans(): the sums in long double
    std::vector<double> vc(o.vcnt.size());
    std::vector<long double> vp(sat<std::size_t>(p), 0.0L);
    for (int d = 0; d < nd; ++d) {
      double s = 0.0;
      for (int j = 0; j < p; ++j) s += o.vcnt[sat<std::size_t>(d) * p + j];
      for (int j = 0; j < p; ++j) {
        const double v = o.vcnt[sat<std::size_t>(d) * p + j];
        vc[sat<std::size_t>(j) * nd + d] = v;
        vp[j] += v / (s > 0.0 ? s : 1.0);
      }
    }
    // named by column, as R names them (x1, x2, ... in JSON)
    Val vo = vobj();
    for (int j = 0; j < p; ++j) put(vo, ("x" + std::to_string(j + 1)).c_str(), vnum(static_cast<double>(vp[j] / nd)));
    put(out, "varcount", vmat(vc, nd, p));
    put(out, "vip", vo);
  }
  return true;
}
