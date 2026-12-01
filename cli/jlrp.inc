// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lrprd(): forecasts from the model a learner keeps (cartr(), sgbst(),
// svmfit(), mlpfit(), poltr(), ctrhon()), as R's lrprd() writes it
// (lrmdl()) or as these learners return it here: one JSON object, format
// "crimlab model", version 1, the fields documented in R/lrprd.R. Every
// field is checked as R/lrprd.R checks it, in its words and its order;
// the trees, support vectors and weights then go to the kernels R's
// predict() methods call (lrx::cartrun, lrx::bstrun, lrx::svmrun,
// lrx::mlprun), so the forecasts agree with R's to the last bit. A kept
// forest ("crimlab forest") is passed to rfprd().

namespace jlrp {

using jrfp::ints;

// A field of whole numbers in [lo, hi] of n values (R's .lrint()).
inline bool intn(Ctx &c, const Val &m, const char *k, long long lo, long long hi, std::size_t n, std::vector<int> &v) {
  CK(ints(c, m, k, lo, hi, v));
  if (v.size() != n) return c.fail("`mdl$%s` must have %zu values.", k, n);
  return true;
}

// A field of finite numbers (na: null allowed) of n values, any number
// when n is SIZE_MAX (R's .lrdbl()).
inline bool dbl(Ctx &c, const Val &m, const char *k, std::size_t n, std::vector<double> &v, bool na = false) {
  Dv d;
  const Val &o = col(m, k);
  bool ok = o.t != Val::NUL && readd(o, d) == NUM && (n == SIZE_MAX || d.n() == n);
  if (ok && o.t == Val::ARR) {
    // R reads text in an array as text, never as a number
    for (const Val &e : o.a) ok = ok && (e.t == Val::NUM || (na && e.t == Val::NUL));
  } else if (ok) {
    ok = o.t == Val::NUM;
  }
  for (double e : d.v) ok = ok && (std::isfinite(e) || (na && std::isnan(e)));
  if (!ok) {
    const std::string len = n == SIZE_MAX ? "" : std::to_string(n) + " ";
    return c.fail("`mdl$%s` must be %s%s.", k, len.c_str(), na ? "numbers (null for none)" : "finite numbers");
  }
  v = d.v;
  return true;
}

// Texts (R's .frtxt()): false when the field holds anything else; a
// missing field or [] is no text.
inline bool txt(const Val &o, std::vector<std::string> &s) {
  s.clear();
  if (o.t == Val::NUL) return true;
  if (o.t == Val::STR) {
    s.push_back(o.s);
    return true;
  }
  if (o.t != Val::ARR) return false;
  for (const Val &e : o.a) {
    if (e.t != Val::STR) return false;
    s.push_back(e.s);
  }
  return true;
}

// A matrix of r rows of q finite numbers, column-major into v.
inline bool mat(Ctx &c, const Val &m, const char *k, int r, int q, std::vector<double> &v) {
  const Val &o = col(m, k);
  bool ok = o.t == Val::ARR && o.a.size() == sat<std::size_t>(r);
  v.assign(sat<std::size_t>(r) * sat<std::size_t>(q), 0.0);
  for (int i = 0; ok && i < r; ++i) {
    const Val &w = o.a[sat<std::size_t>(i)];
    ok = w.t == Val::ARR && w.a.size() == sat<std::size_t>(q);
    for (int j = 0; ok && j < q; ++j) {
      const Val &e = w.a[sat<std::size_t>(j)];
      ok = e.t == Val::NUM && std::isfinite(e.n);
      if (ok) v[i + sat<std::size_t>(r) * j] = e.n;
    }
  }
  if (!ok) return c.fail("`mdl$%s` must be a matrix of %d rows of %d finite numbers.", k, r, q);
  return true;
}

// The classes: two (want 2), none (0) or none or at least two (-1).
inline bool levs(Ctx &c, const Val &m, int want, std::vector<std::string> &lev) {
  if (!txt(col(m, "lev"), lev)) return c.fail("`mdl$lev` must be texts.");
  const std::size_t K = lev.size();
  const bool ok = want == 2 ? K == 2 : want == 0 ? K == 0 : K != 1;
  if (!ok) {
    return c.fail("`mdl$lev` must name %s.", want == 2   ? "two classes"
                                             : want == 0 ? "no class"
                                                         : "no class (a regression tree) or at least two");
  }
  return true;
}

// One text of a list of choices, as its index (-1: not one of them).
inline int one(const Val &o, const char *const *ch, int n) {
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::STR) return -1;
  for (int k = 0; k < n; ++k) {
    if (e->s == ch[k]) return k;
  }
  return -1;
}

// A model read and checked.
struct Mdl {
  int kind = 0, p = 0, K = 0, fam = 0, size = 0, ntree = 0;
  std::vector<std::string> nm, lev;
  std::vector<int> ncat;
  std::vector<std::vector<std::string>> xlev;
  double cp = 0.0, f0 = 0.0, gamma = 0.0, rho = 0.0;
  std::vector<int> var, cat, cs, rgt, lft, off, n, act, soff, svar, sdir, maj, scat, scs;
  std::vector<double> scut, f0k;  // f0k: the K starting values of a multinomial sgbst()
  std::vector<double> id, cut, cmpl, yval, wt, risk, gain, prob, val, coef, x, wts, est;
};

inline bool cats(Ctx &c, const Val &m, Mdl &d) {
  CK(intn(c, m, "ncat", 0, 2147483647LL, sat<std::size_t>(d.p), d.ncat));
  const Val &xl = col(m, "xlev");
  if (xl.t != Val::ARR || xl.a.size() != sat<std::size_t>(d.p)) {
    return c.fail("`mdl$xlev` must hold the levels of each of the %d columns.", d.p);
  }
  d.xlev.assign(sat<std::size_t>(d.p), {});
  for (int j = 0; j < d.p; ++j) {
    auto &L = d.xlev[sat<std::size_t>(j)];
    const bool ok = txt(xl.a[sat<std::size_t>(j)], L);
    if (!ok || L.size() != sat<std::size_t>(d.ncat[sat<std::size_t>(j)])) {
      return c.fail("`mdl$xlev` must hold `mdl$ncat` levels for column %d.", j + 1);
    }
  }
  return true;
}

// Each split's children after it and inside its tree (trees laid out by
// off; the left child of a split at k + 1 when lft is empty), each
// category block inside cs.
inline bool nodes(Ctx &c, const Mdl &d, const std::vector<int> &off, bool hascat) {
  for (std::size_t t = 0; t + 1 < off.size(); ++t) {
    const int end = off[t + 1];
    for (int k = off[t]; k < end; ++k) {
      const std::size_t q = sat<std::size_t>(k);
      if (d.var[q] < 0) continue;
      const int l = d.lft.empty() ? k + 1 : d.lft[q];
      if (l <= k || l >= end || d.rgt[q] <= k || d.rgt[q] >= end) {
        return c.fail("`mdl`: node %d has a child outside its tree.", k);
      }
      if (hascat && d.cat[q] >= 0 &&
          static_cast<long long>(d.cat[q]) + d.ncat[sat<std::size_t>(d.var[q])] + 1 >
              static_cast<long long>(d.cs.size())) {
        return c.fail("`mdl`: node %d has a category split outside `mdl$cs`.", k);
      }
    }
  }
  return true;
}

inline bool cart(Ctx &c, const Val &m, Mdl &d) {
  CK(cats(c, m, d));
  CK(levs(c, m, -1, d.lev));
  d.K = sat<int>(d.lev.size());
  std::vector<double> cp;
  CK(dbl(c, m, "cp", 1, cp));
  d.cp = cp[0];
  if (d.cp < 0) return c.fail("`mdl$cp` must not be negative.");
  const long long im = 2147483647LL;
  CK(ints(c, m, "var", -1, d.p - 1, d.var));
  const std::size_t nn = d.var.size();
  if (nn == 0) return c.fail("`mdl$var` must have a value per node.");
  CK(dbl(c, m, "id", nn, d.id));
  CK(dbl(c, m, "cut", nn, d.cut));
  CK(intn(c, m, "cat", -1, im, nn, d.cat));
  CK(ints(c, m, "cs", 0, 1, d.cs));
  CK(intn(c, m, "rgt", -1, im, nn, d.rgt));
  CK(dbl(c, m, "cmpl", nn, d.cmpl));
  if (d.K) {
    std::vector<int> y;
    CK(intn(c, m, "yval", 0, d.K - 1, nn, y));
    d.yval.assign(y.begin(), y.end());
  } else {
    CK(dbl(c, m, "yval", nn, d.yval));
  }
  CK(intn(c, m, "n", 0, im, nn, d.n));
  CK(dbl(c, m, "wt", nn, d.wt));
  CK(dbl(c, m, "risk", nn, d.risk));
  CK(dbl(c, m, "gain", nn, d.gain));
  if (col(m, "soff").t != Val::NUL) {
    // surrogate splits (R's .lrsur())
    CK(intn(c, m, "soff", 0, im, nn + 1, d.soff));
    const std::size_t S = sat<std::size_t>(d.soff.back());
    for (std::size_t q = 0; q < nn; ++q) {
      if (d.soff[0] != 0 || d.soff[q + 1] < d.soff[q]) return c.fail("`mdl$soff` must rise from 0.");
    }
    if (S > 0) {
      CK(intn(c, m, "svar", 0, d.p - 1, S, d.svar));
      CK(dbl(c, m, "scut", S, d.scut));
      CK(intn(c, m, "sdir", 0, 1, S, d.sdir));
    }
    CK(intn(c, m, "maj", 0, 1, nn, d.maj));
    if (vlen(col(m, "scs")) > 0) CK(ints(c, m, "scs", -1, 1, d.scs));
    if (S > 0) CK(intn(c, m, "scat", -1, im, S, d.scat));
    for (std::size_t q = 0; q < S; ++q) {
      const int L = d.ncat[sat<std::size_t>(d.svar[q])], a = d.scat[q];
      if ((a >= 0) != (L > 0) || (a >= 0 && sat<std::size_t>(a) + sat<std::size_t>(L) > d.scs.size())) {
        return c.fail("`mdl$scat` must place a block of levels per categorical surrogate.");
      }
    }
  }
  if (d.K) CK(mat(c, m, "prob", sat<int>(nn), d.K, d.prob));
  return nodes(c, d, {0, sat<int>(nn)}, true);
}

const char *const fams[] = {"binomial", "gaussian", "poisson", "laplace", "quantile", "adaboost"};

inline bool bst(Ctx &c, const Val &m, Mdl &d) {
  CK(cats(c, m, d));
  d.fam = col(m, "fam").t == Val::STR && col(m, "fam").s == "multinom" ? 6 : one(col(m, "fam"), fams, 6);
  if (d.fam < 0) {
    return c.fail("`mdl$fam` must be one of \"binomial\", \"gaussian\", \"poisson\", \"laplace\", \"quantile\", "
                  "\"adaboost\", \"multinom\".");
  }
  CK(levs(c, m, d.fam == 0 || d.fam == 5 ? 2 : d.fam == 6 ? -1 : 0, d.lev));
  const int K = d.fam == 6 ? sat<int>(d.lev.size()) : 1;
  if (d.fam == 6 && K < 2) return c.fail("`mdl$lev` must name at least two classes.");
  d.K = d.fam == 6 ? K : 0;
  std::vector<double> f0;
  CK(dbl(c, m, "f0", sat<std::size_t>(K), f0));
  d.f0 = f0[0];
  if (d.fam == 6) d.f0k = f0;
  const long long im = 2147483647LL;
  CK(ints(c, m, "off", 0, im, d.off));
  const int B = sat<int>(d.off.size()) - 1;
  // several classes: K sequences of B / K trees, class by class
  if (B % K != 0) return c.fail("`mdl$off` must hold %d sequences of trees, one per class.", K);
  std::vector<int> nt;
  CK(ints(c, m, "ntree", 0, std::max(B / K, 0), nt));
  if (nt.size() != 1) return c.fail("`mdl$ntree` must be one whole number.");
  d.ntree = nt[0];
  CK(ints(c, m, "var", -1, d.p - 1, d.var));
  const std::size_t nn = d.var.size();
  if (B < 1 || d.off[0] != 0 || sat<std::size_t>(d.off.back()) != nn) {
    return c.fail("`mdl$off` must start at 0 and end at the number of nodes, %zu.", nn);
  }
  for (std::size_t t = 1; t < d.off.size(); ++t) {
    if (d.off[t] <= d.off[t - 1]) return c.fail("`mdl$off` must rise: every tree has a node.");
  }
  CK(dbl(c, m, "cut", nn, d.cut));
  CK(intn(c, m, "cat", -1, im, nn, d.cat));
  CK(ints(c, m, "cs", 0, 1, d.cs));
  CK(intn(c, m, "lft", -1, im, nn, d.lft));
  CK(intn(c, m, "rgt", -1, im, nn, d.rgt));
  CK(dbl(c, m, "val", nn, d.val));
  return nodes(c, d, d.off, true);
}

inline bool svm(Ctx &c, const Val &m, Mdl &d) {
  CK(levs(c, m, 2, d.lev));
  d.K = 2;
  std::vector<double> g, r;
  CK(dbl(c, m, "gamma", 1, g));
  d.gamma = g[0];
  if (d.gamma <= 0) return c.fail("`mdl$gamma` must be positive.");
  CK(dbl(c, m, "rho", 1, r));
  d.rho = r[0];
  CK(dbl(c, m, "coef", SIZE_MAX, d.coef));
  if (d.coef.empty()) return c.fail("`mdl$coef` must have a support vector.");
  return mat(c, m, "x", sat<int>(d.coef.size()), d.p, d.x);
}

inline bool mlp(Ctx &c, const Val &m, Mdl &d) {
  static const char *const fm[] = {"gaussian", "binomial"};
  d.fam = one(col(m, "fam"), fm, 2);
  if (d.fam < 0) return c.fail("`mdl$fam` must be \"gaussian\" or \"binomial\".");
  std::vector<int> s;
  CK(intn(c, m, "size", 1, 1000, 1, s));
  d.size = s[0];
  CK(levs(c, m, d.fam == 1 ? 2 : 0, d.lev));
  return dbl(c, m, "wts", sat<std::size_t>(d.size) * sat<std::size_t>(d.p + 2) + 1, d.wts);
}

inline bool pqt(Ctx &c, const Val &m, Mdl &d) {
  const long long im = 2147483647LL;
  CK(ints(c, m, "var", -1, d.p - 1, d.var));
  const std::size_t nn = d.var.size();
  if (nn == 0) return c.fail("`mdl$var` must have a value per node.");
  CK(dbl(c, m, "cut", nn, d.cut));
  CK(intn(c, m, "lft", -1, im, nn, d.lft));
  CK(intn(c, m, "rgt", -1, im, nn, d.rgt));
  if (d.kind == 4) {
    CK(intn(c, m, "act", 0, im, nn, d.act));
    for (std::size_t k = 0; k < nn; ++k) {
      if (d.var[k] < 0 && d.act[k] < 1) return c.fail("`mdl`: leaf %zu has no action.", k);
    }
  } else {
    CK(dbl(c, m, "est", nn, d.est, true));
  }
  return nodes(c, d, {0, sat<int>(nn)}, false);
}

const char *const kinds[] = {"cartr", "sgbst", "svmfit", "mlpfit", "poltr", "ctrhon"};

inline bool read(Ctx &c, const Val &m, Mdl &d) {
  if (m.t != Val::OBJ || col(m, "fmt").t != Val::STR || col(m, "fmt").s != "crimlab model") {
    return c.fail(
        "`mdl` must be a kept model: the `mdl` of cartr(), sgbst(), svmfit(), mlpfit(), poltr() or ctrhon().");
  }
  const Val &v = col(m, "ver");
  const double ver = val1(v);
  if (!(v.t == Val::NUM || (v.t == Val::ARR && v.a.size() == 1 && v.a[0].t == Val::NUM)) || ver != 1) {
    return c.fail("`mdl` is a model of format version %g; this crimlab reads version 1.", ver);
  }
  d.kind = col(m, "kind").t == Val::STR ? one(col(m, "kind"), kinds, 6) : -1;
  if (d.kind < 0) {
    return c.fail(
        "`mdl$kind` must be \"cartr\", \"sgbst\", \"svmfit\", \"mlpfit\", \"poltr\" or \"ctrhon\".");
  }
  std::vector<int> pv;
  CK(ints(c, m, "p", 1, 2147483647LL, pv));
  if (pv.size() != 1) return c.fail("`mdl$p` must be one whole number.");
  d.p = pv[0];
  if (!txt(col(m, "nm"), d.nm) || d.nm.size() != sat<std::size_t>(d.p)) {
    return c.fail("`mdl$nm` must name the %d columns.", d.p);
  }
  d.ncat.assign(sat<std::size_t>(d.p), 0);
  d.xlev.assign(sat<std::size_t>(d.p), {});
  switch (d.kind) {
    case 0:
      return cart(c, m, d);
    case 1:
      return bst(c, m, d);
    case 2:
      return svm(c, m, d);
    case 3:
      return mlp(c, m, d);
    default:
      return pqt(c, m, d);
  }
}

// The rows to forecast as .lrnnew() codes them: a matrix (an array of
// rows) when no column is categorical, or a data frame (an object of the
// columns `mdl$nm`, in order; text in a column of categories, a level the
// model did not see -1), column-major into xv.
inline bool rows(Ctx &c, const Mdl &d, std::vector<double> &xv, int &nt) {
  const Val &nx = c["newx"];
  bool anyc = false;
  for (int e : d.ncat) anyc = anyc || e > 0;
  const int p = d.p;
  const bool df = nx.t == Val::OBJ;
  bool ok = df ? nx.k.size() == sat<std::size_t>(p) : nx.t == Val::ARR && !nx.a.empty() && !anyc;
  nt = 0;
  if (ok && df) {
    nt = sat<int>(vlen(nx.a[0]));
    ok = nt >= 1;
  } else if (ok) {
    nt = sat<int>(nx.a.size());
    for (const Val &r : nx.a) ok = ok && r.t == Val::ARR && r.a.size() == sat<std::size_t>(p);
  }
  if (!ok) {
    return c.fail("`newx` must be a %s with the %d columns of `x` and at least one row.",
                  anyc ? "data frame" : "numeric matrix", p);
  }
  if (df) {
    bool same = true;
    for (int j = 0; j < p; ++j) same = same && nx.k[sat<std::size_t>(j)] == d.nm[sat<std::size_t>(j)];
    if (!same) {
      std::string s;
      for (int j = 0; j < p; ++j) s += (j ? ", " : "") + d.nm[sat<std::size_t>(j)];
      return c.fail("the columns of `newx` must be those of `x`, in order: %s.", s.c_str());
    }
  }
  xv.assign(sat<std::size_t>(nt) * sat<std::size_t>(p), 0.0);
  for (int j = 0; j < p; ++j) {
    const std::size_t sj = sat<std::size_t>(j);
    const bool cj = d.ncat[sj] > 0;
    for (int i = 0; i < nt; ++i) {
      const Val *e = nullptr;
      if (df) {
        const Val &v = nx.a[sj];
        if (vlen(v) != sat<std::size_t>(nt)) {
          return c.fail("`newx` must be a %s with the %d columns of `x` and at least one row.",
                        anyc ? "data frame" : "numeric matrix", p);
        }
        e = v.t == Val::ARR ? &v.a[sat<std::size_t>(i)] : &v;
      } else {
        e = &nx.a[sat<std::size_t>(i)].a[sj];
      }
      double &z = xv[sat<std::size_t>(i) + sat<std::size_t>(nt) * sj];
      double x = 0.0;
      const bool isnum = e->t == Val::NUM || snum(*e, x);
      if (df && e->t != Val::NUL && cj == isnum) {
        return c.fail("column `%s` of `newx` must be %s, as in `x`.", d.nm[sj].c_str(),
                      cj ? "categories" : "numbers");
      }
      if (!df && e->t != Val::NUL && !isnum) {
        return c.fail("`newx` must be a %s with the %d columns of `x` and at least one row.", "numeric matrix", p);
      }
      if (cj && e->t == Val::STR) {
        const auto &L = d.xlev[sj];
        const auto f = std::find(L.begin(), L.end(), e->s);
        z = f == L.end() ? -1.0 : static_cast<double>(f - L.begin());
      } else {
        z = e->t == Val::NUL ? NaN : e->t == Val::NUM ? e->n : x;
      }
      if (!std::isfinite(z) && !(std::isnan(z) && !d.soff.empty())) {
        return c.fail("`newx` must have no missing or infinite value (column `%s` has some).", d.nm[sj].c_str());
      }
    }
  }
  return true;
}

// The leaf each row reaches in a poltr() or ctrhon() tree.
inline int walk(const Mdl &d, const double *x, int nt, int i) {
  int k = 0;
  while (d.var[sat<std::size_t>(k)] >= 0) {
    const std::size_t q = sat<std::size_t>(k);
    k = x[sat<std::size_t>(i) + sat<std::size_t>(nt) * sat<std::size_t>(d.var[q])] <= d.cut[q] ? d.lft[q] : d.rgt[q];
  }
  return k;
}

}  // namespace jlrp

bool lrprd(Ctx &c, Val &out) {
  using namespace jlrp;
  const Val &m = c["mdl"];
  if (m.t == Val::OBJ && col(m, "fmt").t == Val::STR && col(m, "fmt").s == "crimlab forest") return rfprd(c, out);
  // the baseline learners forecast by their own kernels (src/svk.h)
  static const char *const k2[] = {"ldafit", "knnfit", "nbfit", "qrfor", "gamfit"};
  if (m.t == Val::OBJ && col(m, "kind").t == Val::STR && one(col(m, "kind"), k2, 5) >= 0) {
    svk::Node a = svk::list(), mn, zn, r;
    if (!tonode(m, mn) || !tonode(c["newx"], zn)) return c.fail("`mdl` and `newx` must be numbers, strings or lists.");
    a.add("mdl", std::move(mn));
    a.add("newx", std::move(zn));
    std::string err;
    if (!svk::run(col(m, "kind").s.c_str(), a, r, err)) return c.fail("%s", err.empty() ? "interrupted." : err.c_str());
    out = toval(r);
    return true;
  }
  // the kinds of the learners of src/lrn2.h: the core's lrpk reads and forecasts them
  if (m.t == Val::OBJ && col(m, "kind").t == Val::STR) {
    const std::string &kd = col(m, "kind").s;
    if (kd == "rsfor" || kd == "xgbst" || kd == "dnnfit" || kd == "svmkr") {
      svk::Node a = svk::list(), r;
      for (const char *k : {"mdl", "newx", "type"}) {
        svk::Node n;
        if (!c.has(k)) continue;
        if (!tonode(c[k], n)) return c.fail("`%s` must be numbers, strings or a list of them.", k);
        a.add(k, std::move(n));
      }
      std::string err;
      if (!svk::run("lrpk", a, r, err)) return c.fail("%s", err.empty() ? "interrupted." : err.c_str());
      out = toval(r);
      return true;
    }
  }
  Mdl d;
  CK(read(c, m, d));
  // type: the choices of the learner's predict(), its default first
  static const char *const t0[] = {"class", "prob", "node"}, *const t1[] = {"response", "link", "class"},
                           *const t2[] = {"class", "dec"}, *const t3[] = {"response", "class"};
  const char *const *ch[] = {t0, t1, t2, t3};
  const int nch[] = {3, 3, 2, 2};
  int tk = 0;
  if (d.kind >= 4) {
    if (c.has("type")) return c.fail("`type` is not used for a %s() model.", kinds[d.kind]);
  } else {
    // .ckarg(): the message names the value given
    CK(ckarg(c, "type", std::vector<std::string>(ch[d.kind], ch[d.kind] + nch[d.kind]), tk));
    if (d.kind > 0 && std::strcmp(ch[d.kind][tk], "class") == 0 && d.lev.empty()) {
      return c.fail("`type = \"class\"` is for two classes.");
    }
  }
  std::vector<double> xv;
  int nt = 0;
  CK(rows(c, d, xv, nt));
  const std::size_t N = sat<std::size_t>(nt);
  std::vector<double> f(N);
  std::vector<int> k(N);
  out = vobj();
  switch (d.kind) {
    case 0: {
      // .cartprd(): the node reached in the subtree at cp
      std::vector<int> at(N);
      if (d.soff.empty()) {
        lrx::cartrun(xv.data(), nt, d.ncat.data(), sat<int>(d.var.size()), d.var.data(), d.cut.data(), d.cat.data(),
                     d.cs.data(), d.rgt.data(), d.cmpl.data(), d.cp, at.data());
      } else {
        lrx::cartruns(xv.data(), nt, d.ncat.data(), sat<int>(d.var.size()), d.var.data(), d.cut.data(), d.cat.data(),
                      d.cs.data(), d.rgt.data(), d.cmpl.data(), d.cp, d.soff.data(), d.svar.data(), d.scut.data(),
                      d.sdir.data(), d.maj.data(), d.scat.data(), d.scs.data(), at.data());
      }
      for (std::size_t i = 0; i < N; ++i) {
        f[i] = tk == 2 ? d.id[sat<std::size_t>(at[i])] : d.yval[sat<std::size_t>(at[i])];
        k[i] = sat<int>(f[i]);
      }
      if (tk == 1 && d.K) {
        const std::size_t nn = d.var.size();
        std::vector<double> pm(N * sat<std::size_t>(d.K));
        for (std::size_t i = 0; i < N; ++i) {
          for (int j = 0; j < d.K; ++j) pm[i + N * sat<std::size_t>(j)] = d.prob[sat<std::size_t>(at[i]) + nn * j];
        }
        put(out, "pred", vmat(pm, nt, d.K));
      } else if (tk != 2 && d.K) {
        put(out, "pred", unbox(jlrn::labs(d.lev, k)));
      } else {
        put(out, "pred", vauto(f));
      }
      break;
    }
    case 1: {
      if (d.fam == 6) {
        // .bstprm(): the link of each class from its trees, then the
        // softmax, the links or the class of the largest
        const int K = d.K, T = (sat<int>(d.off.size()) - 1) / K;
        std::vector<double> F(N * sat<std::size_t>(K)), fk(N);
        for (int q = 0; q < K; ++q) {
          lrx::bstrun(xv.data(), nt, d.ncat.data(), d.f0k[sat<std::size_t>(q)], d.ntree,
                      d.off.data() + sat<std::size_t>(q) * sat<std::size_t>(T), d.var.data(), d.cut.data(),
                      d.cat.data(), d.cs.data(), d.lft.data(), d.rgt.data(), d.val.data(), fk.data());
          std::copy(fk.begin(), fk.end(), F.begin() + static_cast<std::ptrdiff_t>(sat<std::size_t>(q) * N));
        }
        for (std::size_t i = 0; i < N; ++i) {
          int b = 0;
          double mx = F[i], s = 0.0;
          for (int q = 1; q < K; ++q) {
            const double v = F[sat<std::size_t>(q) * N + i];
            if (v > mx) {
              mx = v;
              b = q;
            }
          }
          k[i] = b;
          if (tk != 0) continue;
          for (int q = 0; q < K; ++q) s += (F[sat<std::size_t>(q) * N + i] = std::exp(F[sat<std::size_t>(q) * N + i] - mx));
          for (int q = 0; q < K; ++q) F[sat<std::size_t>(q) * N + i] /= s;
        }
        if (tk == 2) put(out, "pred", unbox(jlrn::labs(d.lev, k)));
        else put(out, "pred", vmat(F, nt, K));
        break;
      }
      // .bstprd(): F of the first ntree trees, then the inverse link
      lrx::bstrun(xv.data(), nt, d.ncat.data(), d.f0, d.ntree, d.off.data(), d.var.data(), d.cut.data(), d.cat.data(),
                  d.cs.data(), d.lft.data(), d.rgt.data(), d.val.data(), f.data());
      if (tk == 2) {
        for (std::size_t i = 0; i < N; ++i) k[i] = f[i] > 0.0;
        put(out, "pred", unbox(jlrn::labs(d.lev, k)));
        break;
      }
      for (double &e : f) {
        if (tk == 1) break;
        if (d.fam == 0) e = 1.0 / (1.0 + std::exp(-e));
        else if (d.fam == 2) e = std::exp(e);
        else if (d.fam == 5) e = 1.0 / (1.0 + std::exp(-2.0 * e));
      }
      put(out, "pred", vauto(f));
      break;
    }
    case 2: {
      const int ns = sat<int>(d.coef.size());
      std::vector<int> sv(sat<std::size_t>(ns));
      for (int q = 0; q < ns; ++q) sv[sat<std::size_t>(q)] = q;
      lrx::svmrun(d.x.data(), ns, d.p, sv.data(), ns, d.coef.data(), d.rho, d.gamma, xv.data(), nt, f.data());
      if (tk == 1) {
        put(out, "pred", vauto(f));
        break;
      }
      for (std::size_t i = 0; i < N; ++i) k[i] = f[i] > 0.0;
      put(out, "pred", unbox(jlrn::labs(d.lev, k)));
      break;
    }
    case 3: {
      lrx::mlprun(d.p, d.size, d.fam, d.wts.data(), xv.data(), nt, f.data());
      if (tk == 1) {
        for (std::size_t i = 0; i < N; ++i) k[i] = f[i] > 0.5;
        put(out, "pred", unbox(jlrn::labs(d.lev, k)));
        break;
      }
      put(out, "pred", vauto(f));
      break;
    }
    default: {
      for (int i = 0; i < nt; ++i) {
        const std::size_t q = sat<std::size_t>(walk(d, xv.data(), nt, i));
        f[sat<std::size_t>(i)] = d.kind == 4 ? d.act[q] : d.est[q];
      }
      put(out, "pred", unbox(jlrn::nulls(f)));
    }
  }
  if (!d.lev.empty()) put(out, "lev", vstrs(d.lev));
  return true;
}
