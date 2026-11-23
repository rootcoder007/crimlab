// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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

inline Val labs(const std::vector<std::string> &lev, const std::vector<int> &k) {
  Val v = varr();
  for (int e : k) v.a.push_back(e < 0 ? Val() : vstr(lev[sat<std::size_t>(e)]));
  return v;
}

}  // namespace jlrn

bool cartr(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  CK(jlrn::wts(c, n, w));
  Dv yd;
  const bool reg = readd(c["y"], yd) == NUM;
  std::vector<int> k;
  std::vector<std::string> lev;
  int K = 0;
  std::vector<double> prior, loss;
  if (reg) {
    CK(num(c, c["y"], "y", yd, n));
    bool diff = false;
    for (int i = 0; i < n; ++i) diff = diff || (w[i] > 0.0 && yd[i] != yd[0]);
    if (!diff) return c.fail("`y` is constant.");
    if (c.has("prior") || c.has("loss")) return c.fail("`prior` and `loss` are for classes, not for a numeric `y`.");
  } else {
    CK(jlrn::cls(c, c["y"], n, k, lev));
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
  const lrx::CartIn in = {x1.data(), m, p, nc.data(), reg ? 1 : 0, K, reg ? nullptr : k1.data(),
                          reg ? y1.data() : nullptr, w1.data(), reg ? nullptr : prior.data(),
                          reg ? nullptr : loss.data(), crit, ms, mb, md, mc, cp[0], nf, nf ? f1.data() : nullptr};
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
    cut.push_back(lf ? NaN : o.cut[i]);
    nv.push_back(o.n[i]);
    wt.push_back(o.wt[i]);
    rk.push_back(o.risk[i]);
    yv.a.push_back(reg ? vnum(o.yval[i]) : vstr(lev[sat<std::size_t>(o.yval[i])]));
  }
  put(tr, "node", vnums(id));
  put(tr, "var", vr);
  put(tr, "cut", vnums(cut));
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
  put(tab, "xerr", vnums(nf ? o.xerr : std::vector<double>(sat<std::size_t>(nr), NaN)));
  put(tab, "xstd", vnums(nf ? o.xstd : std::vector<double>(sat<std::size_t>(nr), NaN)));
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
                        nb.data(), rp, ntr, mt, mn, mc, im, 0, sd, hx ? tv.data() : nullptr, hx ? nt : 0};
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
  if (im) put(out, "imp", vmat(o.imp, p, K + 1));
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
  }
  put(out, "lev", vstrs(lev));
  std::vector<double> nbd(nb.begin(), nb.end());
  put(out, "nbag", vauto(nbd));
  return true;
}

bool sgbst(Ctx &c, Val &out) {
  int n = 0, p = 0, nt = 0;
  std::vector<double> xv, tv, w;
  CK(lmat(c, c["x"], "x", n, p, xv));
  if (n < 2) return c.fail("`x` must be a numeric matrix or a data frame with at least two rows and one column.");
  static const char *const fm[] = {"binomial", "gaussian", "poisson", "laplace", "quantile", "adaboost"};
  int f = 0;
  CK(pickd(c, "fam", fm, 6, 0, f));
  const int d = f == 0 ? 1 : (f == 1 ? 0 : f);
  CK(jlrn::wts(c, n, w));
  std::vector<double> y(sat<std::size_t>(n));
  std::vector<std::string> lev;
  if (d == 1 || d == 5) {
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
  if (nf) {
    // the grid with nsplit varying fastest, as expand.grid()
    std::vector<double> gn, gs, gm, ge;
    double be = HUGE_VAL;
    for (double s : sh.v) {
      for (double q : ns.v) {
        lrx::BstIn in = {xv.data(), n, p, nc.data(), d, al, y.data(), w.data(), ntr, sat<int>(q), mn, 10, s, bag, sd, nf,
                         fd.data()};
        lrx::BstOut o;
        CK(kchk(c, lrx::sgbst(in, o)));
        int m = 0;
        for (int t = 1; t < ntr; ++t) {
          if (o.cv[t] < o.cv[m]) m = t;
        }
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
  const lrx::BstIn in = {xv.data(), n, p, nc.data(), d, al, y.data(), w.data(), mbest, nsp, mn, 10, shr, bag, sd, 0,
                         nullptr};
  lrx::BstOut o;
  CK(kchk(c, lrx::sgbst(in, o)));
  std::vector<double> pf(sat<std::size_t>(nt));
  lrx::bstrun(tv.data(), nt, nc.data(), o.f0, mbest, o.m.off.data(), o.m.var.data(), o.m.cut.data(), o.m.cat.data(),
              o.m.cs.data(), o.m.lft.data(), o.m.rgt.data(), o.m.val.data(), pf.data());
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
  put(out, "f0", vnum(o.f0));
  put(out, "fit", vauto(o.fit));
  put(out, "pred", vauto(pf));
  put(out, "dev", vauto(o.dev));
  if (nf) put(out, "cvtab", cvt);
  put(out, "ntree", vnum(mbest));
  put(out, "shr", vnum(shr));
  put(out, "nsplit", vnum(nsp));
  put(out, "fam", vstr(fm[f]));
  if (!lev.empty()) put(out, "lev", vstrs(lev));
  put(out, "infl", vauto(o.infl));
  return true;
}
