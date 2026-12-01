// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lrncmp() (R/rsklrn.R) for clab_jrun(): the built-in learners "glm"
// (glm.fit() with the quasibinomial family: R's iteratively reweighted
// least squares), "lasso" (enpath(), the lambda of least cross-validated
// deviance on folds rep_len(1:5, n)) and "forest" (rfor(), seed 1),
// compared on held-out cases, with the checks of R in its words. The test
// cases and folds are R's sample.int() after set.seed(seed); seed = NULL
// (R's session generator) and learners that are R functions are refused
// here. Included after jcnt.inc (cm::qr) and jlearn.inc.

namespace lc {

// binomial()$linkinv and $mu.eta of R, thresholds 30.
inline double linv(double e) {
  const double t = e < -30 ? std::numeric_limits<double>::epsilon() : e > 30 ? 1 / std::numeric_limits<double>::epsilon() : std::exp(e);
  return t / (1 + t);
}
inline double meta(double e) {
  const double o = 1 + std::exp(e);
  return e > 30 || e < -30 ? std::numeric_limits<double>::epsilon() : std::exp(e) / (o * o);
}

// glm.fit(cbind(1, x), y, weights = w, family = quasibinomial()): its
// coefficients, an aliased column 0.
inline std::vector<double> glmq(const std::vector<double> &X, std::size_t n, std::size_t p,
                                const std::vector<double> &y, const std::vector<double> &w) {
  std::vector<double> mu(n), eta(n), b(p, 0);
  auto dev = [&]() {
    double d = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const double a = y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0,
                   c = y[i] < 1 ? (1 - y[i]) * std::log((1 - y[i]) / (1 - mu[i])) : 0;
      d += 2 * w[i] * (a + c);
    }
    return d;
  };
  for (std::size_t i = 0; i < n; ++i) {
    mu[i] = (w[i] * y[i] + 0.5) / (w[i] + 1);
    eta[i] = std::log(mu[i] / (1 - mu[i]));
  }
  double dold = dev();
  std::vector<std::size_t> keep;
  for (int it = 0; it < 25; ++it) {
    std::vector<double> Xg, zg, wg;
    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < n; ++i) {
      if (w[i] > 0 && meta(eta[i]) != 0) rows.push_back(i);
    }
    const std::size_t ng = rows.size();
    Xg.resize(ng * p);
    for (std::size_t r = 0; r < ng; ++r) {
      const std::size_t i = rows[r];
      const double me = meta(eta[i]), v = mu[i] * (1 - mu[i]);
      for (std::size_t j = 0; j < p; ++j) Xg[j * ng + r] = X[j * n + i];
      zg.push_back(eta[i] + (y[i] - mu[i]) / me);
      wg.push_back(w[i] * me * me / v);
    }
    // the columns R's dqrls keeps (tolerance 1e-11)
    std::vector<double> Xs(ng * p);
    for (std::size_t r = 0; r < ng; ++r) {
      for (std::size_t j = 0; j < p; ++j) Xs[j * ng + r] = Xg[j * ng + r] * std::sqrt(wg[r]);
    }
    keep = cm::qrkeep(Xs, ng, p, 1e-11);
    std::vector<double> Xk;
    for (std::size_t j : keep) {
      Xk.insert(Xk.end(), Xg.begin() + static_cast<std::ptrdiff_t>(j * ng),
                Xg.begin() + static_cast<std::ptrdiff_t>((j + 1) * ng));
    }
    const std::vector<double> bk = cm::wls(Xk, ng, keep.size(), zg, wg);
    std::fill(b.begin(), b.end(), 0.0);
    for (std::size_t j = 0; j < keep.size(); ++j) b[keep[j]] = bk[j];
    for (std::size_t i = 0; i < n; ++i) {
      double s = 0;
      for (std::size_t j = 0; j < p; ++j) s += X[j * n + i] * b[j];
      eta[i] = s;
      mu[i] = linv(s);
    }
    const double d = dev();
    if (std::fabs(d - dold) / (std::fabs(d) + 0.1) < 1e-8) break;
    dold = d;
  }
  return b;
}

struct Cs {
  std::vector<double> x;  // n x p, column-major
  std::size_t n = 0, p = 0;
};

inline Cs rowsel(const Cs &a, const std::vector<std::size_t> &r) {
  Cs o;
  o.n = r.size();
  o.p = a.p;
  o.x.resize(o.n * o.p);
  for (std::size_t j = 0; j < a.p; ++j) {
    for (std::size_t i = 0; i < o.n; ++i) o.x[j * o.n + i] = a.x[j * a.n + r[i]];
  }
  return o;
}

inline Val rows(const Cs &a) {
  Val m = varr();
  for (std::size_t i = 0; i < a.n; ++i) {
    Val r = varr();
    for (std::size_t j = 0; j < a.p; ++j) r.a.push_back(vnum(a.x[j * a.n + i]));
    m.a.push_back(r);
  }
  return m;
}

inline std::vector<double> nums(const Val &o) {
  std::vector<double> r;
  for (const Val *e : otp::els(o)) r.push_back(e->t == Val::NUM ? e->n : NaN);
  return r;
}

// A learner: kind 0 glm, 1 lasso, 2 forest; its model.
struct Mdl {
  int kind = 0;
  std::vector<double> b;  // glm, lasso: intercept then slopes
  Cs x;                   // forest: its training cases
  std::vector<double> y, w;
};

inline bool sub(Ctx &c, const char *fn, Val &a, Val &out, bool (*f)(Ctx &, Val &)) {
  Ctx s{c.fn, &a, std::string(), {}};
  (void)fn;
  if (!f(s, out)) {
    c.err = s.err;
    return false;
  }
  return true;
}

inline bool fit(Ctx &c, int kind, const Cs &x, const std::vector<double> &y, const std::vector<double> &w,
                Mdl &m) {
  m.kind = kind;
  if (kind == 2) {
    m.x = x;
    m.y = y;
    m.w = w;
    return true;
  }
  if (kind == 0) {
    std::vector<double> X(x.n, 1.0);
    X.insert(X.end(), x.x.begin(), x.x.end());
    m.b = glmq(X, x.n, x.p + 1, y, w);
    return true;
  }
  Val a = vobj();
  put(a, "x", rows(x));
  put(a, "y", vnums(y));
  put(a, "fam", vstr("binomial"));
  put(a, "alpha", vnum(1));
  std::vector<double> fd(x.n);
  for (std::size_t i = 0; i < x.n; ++i) fd[i] = static_cast<double>(i % 5 + 1);
  put(a, "fold", vnums(fd));
  put(a, "w", vnums(w));
  Val r;
  CK(sub(c, "enpath", a, r, enpath));
  const std::vector<double> lam = nums(cm::field(r, "lambda")), a0 = nums(cm::field(r, "a0"));
  const double lmin = val1(cm::field(r, "lmin"));
  std::size_t k = 0;
  while (k < lam.size() && lam[k] != lmin) ++k;
  m.b = {a0[k]};
  const Val &bt = cm::field(r, "beta");
  for (std::size_t j = 0; j < x.p; ++j) {
    const std::vector<double> row = nums(bt.t == Val::ARR && x.p > 1 ? bt.a[j] : bt.t == Val::ARR && !bt.a.empty() && bt.a[0].t == Val::ARR ? bt.a[0] : bt);
    m.b.push_back(row[k]);
  }
  return true;
}

inline bool pred(Ctx &c, const Mdl &m, const Cs &nx, std::vector<double> &p) {
  p.assign(nx.n, 0);
  if (m.kind != 2) {
    for (std::size_t i = 0; i < nx.n; ++i) {
      double s = m.b[0];
      for (std::size_t j = 0; j < nx.p; ++j) s += nx.x[j * nx.n + i] * m.b[j + 1];
      p[i] = 1 / (1 + std::exp(-s));
    }
    return true;
  }
  Val a = vobj();
  put(a, "x", rows(m.x));
  put(a, "y", vnums(m.y));
  put(a, "newx", rows(nx));
  put(a, "seed", vnum(1));
  put(a, "w", vnums(m.w));
  Val r;
  CK(sub(c, "rfor", a, r, rfor));
  p = nums(cm::field(r, "pred"));
  for (double &v : p) v = std::min(1.0, std::max(0.0, v));
  return true;
}

// .rkauc(): the Mann-Whitney statistic from average ranks.
inline double auc(const std::vector<double> &z, const std::vector<int> &y) {
  const std::size_t n = z.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return z[a] < z[b]; });
  std::vector<double> rk(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && z[o[j + 1]] == z[o[i]]) ++j;
    for (std::size_t k = i; k <= j; ++k) rk[o[k]] = (static_cast<double>(i + j) + 2) / 2;
    i = j + 1;
  }
  double np = 0, nn = 0, s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (y[i] == 1) {
      np += 1;
      s += rk[i];
    } else {
      nn += 1;
    }
  }
  return (s - np * (np + 1) / 2) / (np * nn);
}

inline std::array<double, 4> met(const std::vector<double> &p, const std::vector<int> &y, double cut) {
  double t1 = 0, n1 = 0, f0 = 0, n0 = 0, er = 0;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const bool f = p[i] > cut;
    if (y[i] == 1) {
      n1 += 1;
      t1 += f;
    } else {
      n0 += 1;
      f0 += f;
    }
    er += f != (y[i] == 1);
  }
  const bool both = n1 > 0 && n0 > 0;
  return {n1 > 0 ? t1 / n1 : NaN, n0 > 0 ? f0 / n0 : NaN, both ? auc(p, y) : NaN,
          er / static_cast<double>(p.size())};
}

bool lrncmp(Ctx &c, Val &out) {
  // .rkx()
  Cs x;
  const Val &xv = c["x"];
  if (xv.t == Val::OBJ) {
    for (std::size_t j = 0; j < xv.a.size(); ++j) {
      bool ok = true;
      for (const Val *e : otp::els(xv.a[j])) {
        double z = 0;
        ok = ok && (e->t == Val::NUM || e->t == Val::BOOL || e->t == Val::NUL || snum(*e, z));
      }
      if (!ok) return ckstop(c, "`x` column %s must be numeric", xv.k[j].c_str());
    }
    x.p = xv.a.size();
    x.n = x.p ? otp::els(xv.a[0]).size() : 0;
    for (const Val &cv : xv.a) {
      for (const Val *e : otp::els(cv)) {
        double z = NaN;
        if (e->t == Val::NUM) z = e->n;
        else if (e->t == Val::BOOL) z = e->b;
        else snum(*e, z);
        x.x.push_back(z);
      }
    }
  } else if (xv.t == Val::ARR && !xv.a.empty() && xv.a[0].t == Val::ARR) {
    x.n = xv.a.size();
    x.p = xv.a[0].a.size();
    x.x.assign(x.n * x.p, NaN);
    bool ok = x.p > 0;
    for (std::size_t i = 0; ok && i < x.n; ++i) {
      ok = xv.a[i].a.size() == x.p;
      for (std::size_t j = 0; ok && j < x.p; ++j) {
        const Val &e = xv.a[i].a[j];
        double z = NaN;
        ok = e.t == Val::NUM || e.t == Val::BOOL || e.t == Val::NUL || snum(e, z);
        x.x[j * x.n + i] = e.t == Val::NUM ? e.n : e.t == Val::BOOL ? e.b : z;
      }
    }
    if (!ok) return ckstop(c, "`x` must be a numeric matrix or data frame, one row per case");
  } else {
    return ckstop(c, "`x` must be a numeric matrix or data frame, one row per case");
  }
  if (x.x.empty() || x.x.size() != x.n * x.p) {
    return ckstop(c, "`x` must be a numeric matrix or data frame, one row per case");
  }
  for (double v : x.x) {
    if (!std::isfinite(v)) return ckstop(c, "`x` must be finite, with no missing values");
  }
  const std::size_t n = x.n;
  // .rkbin(y, both = TRUE)
  std::vector<int> y;
  {
    bool ok = c["y"].t != Val::OBJ;
    for (const Val *e : otp::els(c["y"])) {
      const double v = e->t == Val::NUM ? e->n : e->t == Val::BOOL ? e->b : -1;
      ok = ok && (v == 0 || v == 1);
      y.push_back(v == 1);
    }
    if (!ok || y.size() != n) return ckstop(c, "`y` must be 0 or 1 (or TRUE or FALSE), one per case");
    const auto s = std::count(y.begin(), y.end(), 1);
    if (s == 0 || s == static_cast<long>(n)) return ckstop(c, "`y` must hold both outcomes, 0 and 1");
  }
  // .rklrns()
  std::vector<std::string> ln;
  std::vector<int> lk;
  {
    const Val &l = c.has("lrns") ? c["lrns"] : nul;
    std::vector<std::string> nm;
    std::vector<const Val *> v;
    if (!c.has("lrns")) {
      nm = {"glm", "lasso", "forest"};
    } else if (l.t == Val::STR || l.t == Val::ARR) {
      for (const Val *e : otp::els(l)) {
        if (e->t != Val::STR) {
          nm.clear();
          break;
        }
        nm.push_back(e->s);
        v.push_back(e);
      }
    } else if (l.t == Val::OBJ) {
      // a named character vector: R names each learner by its value
      bool str = true;
      for (const Val &e : l.a) str = str && e.t == Val::STR;
      for (std::size_t i = 0; i < l.a.size(); ++i) {
        nm.push_back(str ? l.a[i].s : l.k[i]);
        v.push_back(&l.a[i]);
      }
    }
    bool ok = !nm.empty();
    for (std::size_t i = 0; ok && i < nm.size(); ++i) {
      ok = !nm[i].empty() && std::count(nm.begin(), nm.end(), nm[i]) == 1;
    }
    if (!ok) return ckstop(c, "`lrns` must name learners: built-in names or a named list");
    for (std::size_t i = 0; i < nm.size(); ++i) {
      const std::string s = v.empty() ? nm[i] : v[i]->t == Val::STR ? v[i]->s : std::string();
      const Val *e = v.empty() ? nullptr : v[i];
      const bool str = e == nullptr || e->t == Val::STR || (e->t == Val::ARR && !e->a.empty() && e->a[0].t == Val::STR);
      if (!str) {
        return ckstop(c, "learner %s must be a list with functions `fit` and `pred`, which only R can run",
                      nm[i].c_str());
      }
      const int k = s == "glm" ? 0 : s == "lasso" ? 1 : s == "forest" ? 2 : -1;
      if (k < 0) return ckstop(c, "learner %s is not one of \"glm\", \"lasso\", \"forest\"", nm[i].c_str());
      ln.push_back(nm[i]);
      lk.push_back(k);
    }
  }
  Nv d;
  CK(cknumd(c, "nfold", 5, d, 2, HUGE_VAL, false, true));
  const std::size_t k = static_cast<std::size_t>(d[0]);
  Nv cw;
  if (c.has("cw")) CK(cknum(c, c["cw"], "cw", cw, false, -HUGE_VAL, HUGE_VAL, true));
  else cw.v = {1};
  CK(cknumd(c, "cut", 0.5, d));
  const double cut = d[0];
  if (cut <= 0 || cut >= 1) return ckstop(c, "`cut` must be strictly between 0 and 1");
  // seed
  double seed = 1;
  bool hasseed = true;
  {
    bool given = false;
    for (std::size_t i = 0; i < c.in->k.size(); ++i) given = given || c.in->k[i] == "seed";
    if (given && !c.has("seed")) hasseed = false;
    if (c.has("seed")) {
      const Val &o = c["seed"];
      const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
      const bool ok = e->t == Val::NUM && std::isfinite(e->n) && e->n == std::nearbyint(e->n) &&
                      e->n >= -2147483647.0 && e->n < 9007199254740992.0;
      if (!ok) return ckstop(c, "`seed` must be a single whole number from -2147483647 to 2^53 - 1");
      seed = e->n;
    }
  }
  // .rklsplit()
  Rmt g(seed);
  auto sample = [&](std::size_t m, std::size_t size) {
    std::vector<std::size_t> pool(m), r;
    for (std::size_t i = 0; i < m; ++i) pool[i] = i;
    std::size_t left = m;
    for (std::size_t i = 0; i < size; ++i) {
      const std::size_t j = static_cast<std::size_t>(g.index(static_cast<double>(left)));
      r.push_back(pool[j]);
      pool[j] = pool[--left];
    }
    return r;
  };
  std::vector<std::size_t> te;
  const Val &tv = c["test"];
  bool drew = false;
  {
    bool lgl = tv.t == Val::BOOL || (tv.t == Val::ARR && !tv.a.empty());
    for (const Val *e : otp::els(tv)) lgl = lgl && (e->t == Val::BOOL || e->t == Val::NUL);
    if (c.has("test") && lgl) {
      const std::vector<const Val *> e = otp::els(tv);
      bool ok = e.size() == n;
      for (const Val *q : e) ok = ok && q->t == Val::BOOL;
      if (!ok) return ckstop(c, "`test` must be a share or TRUE/FALSE for each case");
      for (std::size_t i = 0; i < n; ++i) {
        if (e[i]->b) te.push_back(i);
      }
    } else {
      CK(cknumd(c, "test", 1.0 / 3, d));
      if (d[0] <= 0 || d[0] >= 1) return ckstop(c, "`test` must be a share strictly between 0 and 1");
      if (!hasseed) return ckstop(c, "`seed` = NULL draws from R's session generator, which only R has");
      te = sample(n, static_cast<std::size_t>(std::nearbyint(d[0] * static_cast<double>(n))));
      std::sort(te.begin(), te.end());
      drew = true;
    }
  }
  std::vector<std::size_t> tr;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::binary_search(te.begin(), te.end(), i)) tr.push_back(i);
  }
  if (tr.size() < k || te.empty()) {
    return ckstop(c, "the split leaves %d training and %d test cases: too few", sat<int>(tr.size()),
                  sat<int>(te.size()));
  }
  std::vector<double> fold(tr.size(), 0);
  if (!c.has("fold")) {
    if (!hasseed) return ckstop(c, "`seed` = NULL draws from R's session generator, which only R has");
    const std::vector<std::size_t> pm = sample(tr.size(), tr.size());
    for (std::size_t i = 0; i < pm.size(); ++i) fold[pm[i]] = static_cast<double>(i % k + 1);
  } else {
    Nv f;
    CK(cknum(c, c["fold"], "fold", f, false, 1, HUGE_VAL, false, true));
    if (f.nr >= 0) return ckstop(c, "`fold` must be a vector, one value per case");
    if (f.n() != tr.size()) {
      return ckstop(c, "`fold` must have one value per case (%d), not %d", sat<int>(tr.size()), sat<int>(f.n()));
    }
    const double mx = *std::max_element(f.v.begin(), f.v.end());
    bool all = mx >= 2;
    for (double q = 1; all && q <= mx; q += 1) all = std::find(f.v.begin(), f.v.end(), q) != f.v.end();
    if (!all) return ckstop(c, "`fold` must use every fold from 1 to %d, and at least two", sat<int>(mx));
    fold = f.v;
  }
  (void)drew;
  {
    bool b0 = false, b1 = false;
    for (std::size_t i : tr) (y[i] ? b1 : b0) = true;
    if (!b0 || !b1) return ckstop(c, "the training cases hold one outcome only");
  }
  const Cs xt = rowsel(x, tr), xe = rowsel(x, te);
  std::vector<int> yt, ye;
  for (std::size_t i : tr) yt.push_back(y[i]);
  for (std::size_t i : te) ye.push_back(y[i]);
  const double nf = *std::max_element(fold.begin(), fold.end());
  static const char *const cn[] = {"tpr", "fpr", "auc", "err"};
  std::vector<Val> cl[10];
  for (std::size_t l = 0; l < ln.size(); ++l) {
    for (double cv : cw.v) {
      std::vector<double> wt, yd;
      for (int v : yt) {
        wt.push_back(v ? cv : 1);
        yd.push_back(v);
      }
      Mdl m;
      CK(fit(c, lk[l], xt, yd, wt, m));
      std::vector<double> ptr, pte, pcv(tr.size(), 0);
      CK(pred(c, m, xt, ptr));
      CK(pred(c, m, xe, pte));
      for (double j = 1; j <= nf; j += 1) {
        std::vector<std::size_t> in, ot;
        for (std::size_t i = 0; i < tr.size(); ++i) (fold[i] == j ? ot : in).push_back(i);
        std::vector<double> yi, wi;
        for (std::size_t i : in) {
          yi.push_back(yd[i]);
          wi.push_back(wt[i]);
        }
        Mdl mj;
        CK(fit(c, lk[l], rowsel(xt, in), yi, wi, mj));
        std::vector<double> po;
        CK(pred(c, mj, rowsel(xt, ot), po));
        for (std::size_t i = 0; i < ot.size(); ++i) pcv[ot[i]] = po[i];
      }
      const std::array<double, 4> mm[3] = {met(ptr, yt, cut), met(pcv, yt, cut), met(pte, ye, cut)};
      static const char *const sn[] = {"train", "cv", "test"};
      double size = NA;
      if (m.kind != 2) {
        size = 0;
        for (std::size_t j = 1; j < m.b.size(); ++j) size += m.b[j] != 0;
      }
      for (int s = 0; s < 3; ++s) {
        cl[0].push_back(vstr(ln[l]));
        cl[1].push_back(vnum(cv));
        cl[2].push_back(vstr(sn[s]));
        for (int q = 0; q < 4; ++q) cl[3 + q].push_back(vnum(mm[s][sat<std::size_t>(q)]));
        cl[7].push_back(vnum(size));
        cl[8].push_back(vnum(1));
      }
    }
  }
  Val tab = vobj();
  static const char *const tn[] = {"lrn", "cw", "set", "tpr", "fpr", "auc", "err", "size", "par"};
  for (int q = 0; q < 9; ++q) {
    Val v = varr();
    v.a = cl[q];
    put(tab, tn[q], v);
  }
  (void)cn;
  std::vector<double> tz;
  for (std::size_t i : te) tz.push_back(static_cast<double>(i + 1));
  put(out, "tab", tab);
  put(out, "test", vauto(tz));
  put(out, "fold", vauto(fold));
  return true;
}

}  // namespace lc
