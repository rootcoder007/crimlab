// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cxsim() (R/cxsim.R), abcbf() (R/abcbf.R) and optbs() (R/rskopt.R) for
// clab_jrun() and clab_jrunf(), with the checks of R in its words. The
// draws are those of the kernels of src/cbk.h on R's generator
// (svk::rng): a seed gives the tables, the propositions and the
// resamples R gives for it. An argument that is a function in R is here
// a function of the caller, {"call": "<tag>"} (clab_jrunf()), or one of
// the built-in choices below, which the command line can give:
//   abcbf() sim0, sim1: {"norm": {"mean": m, "sd": s}}, {"pois": {"mean":
//     m}} or {"binom": {"size": k, "prob": p}}: each summary a vector of
//     length(obs) independent draws on the same stream as the
//     propositions, row by row (m, s, k, p one number or one per
//     coordinate); R's function(n) rnorm(n, m, s) and the like with one
//     coordinate draw the same numbers. dist: "euclid" (the default),
//     "manhattan" or "max".
//   optbs() fit: {"logit": {"y": "<column>", "x": ["<column>", ...]}},
//     the logistic regression of lgtreg() (R's glm(y ~ x, binomial));
//     perf: "brier", "auc" or both in an array, of that fit.
// A seed left out or null in abcbf() and optbs() (R's NULL, the session's
// stream) is drawn from std::random_device. Included after jcnt.inc and
// jlearn.inc (cm::cntmix1(), cm::cxvol(), clab_lgtregw()).

namespace cbj {

inline double mean(const std::vector<double> &x) {
  double s = 0;
  for (double v : x) s += v;
  s /= static_cast<double>(x.size());
  double t = 0;
  for (double v : x) t += v - s;
  return s + t / static_cast<double>(x.size());
}

// .ckseed(): absent or null gives def, or (nodef) a seed from the device
inline bool seed(Ctx &c, double def, bool nodef, double &s) {
  if (!c.has("seed")) {
    if (!nodef) {
      s = def;
      return true;
    }
    std::random_device rd;
    s = static_cast<double>(rd() % 2147483647u);
    return true;
  }
  const Val &o = c["seed"];
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  const bool ok = e->t == Val::NUM && std::isfinite(e->n) && e->n == std::nearbyint(e->n) &&
                  e->n >= -2147483647.0 && e->n < 9007199254740992.0;
  if (!ok) return ckstop(c, "`seed` must be a single whole number from -2147483647 to 2^53 - 1");
  s = e->n;
  return true;
}

// One built-in choice: an object of one key, its name
inline const Val *spec(const Val &o, std::string &nm) {
  if (o.t != Val::OBJ || o.k.size() != 1 || isfn(o)) return nullptr;
  nm = o.k[0];
  return &o.a[0];
}

// Numbers of a built-in choice: one, or k of them
inline bool pnum(const Val &o, const char *k, std::size_t len, double def, std::vector<double> &v, bool &ok) {
  const Val *e = nullptr;
  if (o.t == Val::OBJ) {
    for (std::size_t i = 0; i < o.k.size(); ++i) {
      if (o.k[i] == k) e = &o.a[i];
    }
  }
  v.clear();
  if (e == nullptr || e->t == Val::NUL) {
    v.assign(len, def);
    ok = std::isfinite(def);
    return ok;
  }
  if (e->t == Val::NUM) v.assign(len, e->n);
  if (e->t == Val::ARR && e->a.size() == len) {
    for (const Val &x : e->a) v.push_back(x.t == Val::NUM ? x.n : kutil::nan());
  }
  ok = v.size() == len;
  for (double x : v) ok = ok && std::isfinite(x);
  return ok;
}

// --- cxsim() --------------------------------------------------------------

bool cxsim(Ctx &c, Val &out) {
  Nv d;
  CK(cknumd(c, "reps", 200, d, 1, 1e7, false, true));
  const int reps = static_cast<int>(d[0]);
  CK(cknumd(c, "n", 2000, d, 50, 1e7, false, true));
  const int n = static_cast<int>(d[0]);
  CK(cknumd(c, "ncl", 24, d, 2, n / 10.0, false, true));
  const int ncl = static_cast<int>(d[0]);
  double v[5];
  const char *nm[] = {"beta", "sdcl", "b0", "conf"};
  const double def[] = {std::log(1.3), 1, -2.5, 0}, lo[] = {-20, 0, -20, -20}, hi[] = {20, 10, 20, 20};
  for (int i = 0; i < 4; ++i) {
    CK(cknumd(c, nm[i], def[i], d, lo[i], hi[i]));
    v[i] = d[0];
  }
  CK(cknumd(c, "theta", 2, d, -HUGE_VAL, HUGE_VAL, true));
  v[4] = d[0];
  const double beta = v[0], sdcl = v[1], b0 = v[2], conf = v[3], theta = v[4];
  double sd = 1;
  CK(seed(c, 1, false, sd));
  svk::rng g(1);
  cbk::seed(g, sd);
  static const char *const age[] = {"", "18 to 24", "25 to 49", "50+"};
  std::vector<std::string> est;
  std::vector<double> b, blo, bhi;
  for (int r = 0; r < reps; ++r) {
    kutil::intr(16384.0);  // a replicate: the host may ask to stop
    cbk::Cxt t;
    cbk::cxdraw(g, n, beta, ncl, sdcl, theta, b0, conf, t);
    const std::size_t nn = t.vm.size();
    Val ag = varr(), gd = varr(), rc = varr(), yr = varr();
    for (std::size_t i = 0; i < nn; ++i) {
      ag.a.push_back(vstr(age[t.age[i]]));
      gd.a.push_back(vstr(t.male[i] == 1 ? "Male" : "Female"));
      rc.a.push_back(vnum(t.rc[i]));
      yr.a.push_back(vnum(1));
    }
    const Val vm = vnums(t.vm), cx = vnums(t.cx);
    // crude: glm.fit(cbind(1, cx), vm, family = poisson())
    double cr = kutil::nan();
    if (std::find(t.cx.begin(), t.cx.end(), 1.0) != t.cx.end() &&
        std::find(t.cx.begin(), t.cx.end(), 0.0) != t.cx.end()) {
      std::vector<double> X(2 * nn, 1.0);
      for (std::size_t i = 0; i < nn; ++i) X[nn + i] = t.cx[i];
      cr = cm::pois(X, nn, 2, t.vm, std::vector<double>(nn, 1.0), std::vector<double>(nn, 0.0))[1];
    }
    // mixed: cntmix(vm, data.frame(cx, age, gender), rc, fam = "nb")
    double mb = kutil::nan(), ml = kutil::nan(), mh = kutil::nan();
    {
      Val xv = vobj();
      put(xv, "cx", cx);
      put(xv, "age", ag);
      put(xv, "gender", gd);
      Val none = vobj();
      Ctx s{"cntmix", &none, std::string(), {}};
      cm::Res R;
      if (cm::cntmix1(s, vm, xv, rc, nullptr, 0, 0.95, nullptr, R)) {
        for (std::size_t j = 0; j < R.terms.size(); ++j) {
          if (R.terms[j] != "cx") continue;
          mb = R.est[j];
          ml = std::log(R.lo[j]);
          mh = std::log(R.hi[j]);
        }
      }
    }
    // matched: cxvol(d, yterm = FALSE, fam = "nb")$fits[[1]]
    double tb = kutil::nan(), tl = kutil::nan(), th = kutil::nan();
    {
      Val x = vobj();
      put(x, "vm", vm);
      put(x, "cx", cx);
      put(x, "age", ag);
      put(x, "gender", gd);
      put(x, "rc", rc);
      put(x, "year", yr);
      Val a = vobj();
      put(a, "x", x);
      put(a, "yterm", vbool(false));
      put(a, "fam", vstr("nb"));
      Ctx s{"cxvol", &a, std::string(), {}};
      Val o;
      if (cm::cxvol(s, o)) {
        const Val &f = cm::field(o, "fits");
        if (f.t == Val::OBJ && !f.a.empty()) {
          const Val &cf = cm::field(f.a[0], "coef");
          const Val &tm = cm::field(cf, "term");
          for (std::size_t j = 0; j < tm.a.size(); ++j) {
            if (tm.a[j].t != Val::STR || tm.a[j].s != "cx") continue;
            tb = cm::field(cf, "est").a[j].n;
            tl = std::log(cm::field(cf, "lo").a[j].n);
            th = std::log(cm::field(cf, "hi").a[j].n);
          }
        }
      }
    }
    const double e3[3][3] = {{cr, kutil::nan(), kutil::nan()}, {mb, ml, mh}, {tb, tl, th}};
    static const char *const en[] = {"crude", "mixed", "matched"};
    for (int k = 0; k < 3; ++k) {
      est.push_back(en[k]);
      b.push_back(e3[k][0]);
      blo.push_back(e3[k][1]);
      bhi.push_back(e3[k][2]);
    }
  }
  Val res = vobj(), re = varr(), rb = varr(), rs = varr(), rr = varr(), rv = varr(), ro = varr();
  static const char *const en[] = {"crude", "mixed", "matched"};
  for (int k = 0; k < 3; ++k) {
    std::vector<double> x, l, h;
    for (std::size_t i = 0; i < est.size(); ++i) {
      if (est[i] != en[k] || !std::isfinite(b[i])) continue;
      x.push_back(b[i]);
      l.push_back(blo[i]);
      h.push_back(bhi[i]);
    }
    const std::size_t m = x.size();
    const double mu = m ? mean(x) : kutil::nan();
    double ss = 0, se2 = 0, cv = 0;
    bool cna = false;
    for (std::size_t i = 0; i < m; ++i) {
      ss += (x[i] - mu) * (x[i] - mu);
      se2 += (x[i] - beta) * (x[i] - beta);
      if (std::isnan(l[i]) || std::isnan(h[i])) cna = true;
      cv += l[i] <= beta && beta <= h[i];
    }
    re.a.push_back(vstr(en[k]));
    rb.a.push_back(vnum(mu - beta));
    rs.a.push_back(m > 1 ? vnum(std::sqrt(ss / static_cast<double>(m - 1))) : Val());
    std::vector<double> q2;
    for (double e : x) q2.push_back((e - beta) * (e - beta));
    rr.a.push_back(vnum(m ? std::sqrt(mean(q2)) : kutil::nan()));
    rv.a.push_back(k == 0 || cna ? Val() : vnum(m ? cv / static_cast<double>(m) : kutil::nan()));
    ro.a.push_back(vnum(static_cast<double>(m)));
    (void)se2;
  }
  put(res, "est", re);
  put(res, "bias", rb);
  put(res, "sd", rs);
  put(res, "rmse", rr);
  put(res, "cover", rv);
  put(res, "ok", ro);
  Val dr = vobj();
  put(dr, "est", vstrs(est));
  Val bv = varr(), lv = varr(), hv = varr();
  for (std::size_t i = 0; i < b.size(); ++i) {
    bv.a.push_back(std::isnan(b[i]) ? Val() : vnum(b[i]));
    lv.a.push_back(std::isnan(blo[i]) ? Val() : vnum(blo[i]));
    hv.a.push_back(std::isnan(bhi[i]) ? Val() : vnum(bhi[i]));
  }
  put(dr, "b", bv);
  put(dr, "lo", lv);
  put(dr, "hi", hv);
  out = vobj();
  put(out, "res", res);
  put(out, "draws", dr);
  put(out, "beta", vnum(beta));
  put(out, "n", vnum(n));
  put(out, "reps", vnum(reps));
  put(out, "conf", vnum(conf));
  return true;
}

// --- abcbf() --------------------------------------------------------------

// A built-in simulator: law 0 norm, 1 pois, 2 binom, with its numbers
struct Bsim {
  int law = -1;
  std::vector<double> a, b;
};
inline bool bsim(const Val &o, std::size_t k, Bsim &s) {
  std::string nm;
  const Val *p = spec(o, nm);
  if (p == nullptr) return false;
  bool ok = false;
  if (nm == "norm") {
    s.law = 0;
    pnum(*p, "mean", k, 0, s.a, ok);
    if (ok) pnum(*p, "sd", k, 1, s.b, ok);
    for (double v : s.b) ok = ok && v >= 0;
  } else if (nm == "pois") {
    s.law = 1;
    pnum(*p, "mean", k, kutil::nan(), s.a, ok);
    for (double v : s.a) ok = ok && v >= 0;
  } else if (nm == "binom") {
    s.law = 2;
    pnum(*p, "size", k, kutil::nan(), s.a, ok);
    if (ok) pnum(*p, "prob", k, kutil::nan(), s.b, ok);
    for (std::size_t j = 0; ok && j < k; ++j) {
      ok = s.a[j] >= 0 && s.a[j] == std::nearbyint(s.a[j]) && s.a[j] < 2147483647.0 && s.b[j] >= 0 && s.b[j] <= 1;
    }
  }
  return ok;
}

// A summary result of the caller's simulator: m numbers (one coordinate)
// or m rows of k numbers
inline bool rowsof(const Val &v, int m, std::size_t k, std::vector<double> &x) {
  x.clear();
  if (v.t != Val::ARR || v.a.size() != static_cast<std::size_t>(m)) return false;
  for (const Val &e : v.a) {
    if (e.t == Val::NUM && k == 1) {
      x.push_back(e.n);
    } else if (e.t == Val::ARR && e.a.size() == k) {
      for (const Val &z : e.a) {
        if (z.t != Val::NUM) return false;
        x.push_back(z.n);
      }
    } else {
      return false;
    }
  }
  return true;
}

inline Val rowsval(const std::vector<double> &x, int m, std::size_t k) {
  Val o = varr();
  for (int i = 0; i < m; ++i) {
    if (k == 1) {
      o.a.push_back(vnum(x[static_cast<std::size_t>(i)]));
      continue;
    }
    Val r = varr();
    for (std::size_t j = 0; j < k; ++j) r.a.push_back(vnum(x[static_cast<std::size_t>(i) * k + j]));
    o.a.push_back(r);
  }
  return o;
}

bool abcbf(Ctx &c, Val &out) {
  static const char *const fns = "`sim0` and `sim1` must be functions of `n`";
  Nv obs;
  CK(cknum(c, c["obs"], "obs", obs, false));
  const std::size_t k = obs.n();
  Bsim bs[2];
  for (int h = 0; h < 2; ++h) {
    const Val &f = c[h == 0 ? "sim0" : "sim1"];
    if (!isfn(f) && !bsim(f, k, bs[h])) {
      return ckstop(c, "%s", fns);
    }
  }
  Nv d;
  CK(cknumd(c, "n", 1e4, d, 2, 1e8, false, true));
  const int n = static_cast<int>(d[0]);
  Nv pr;
  if (c.has("prior")) {
    CK(cknum(c, c["prior"], "prior", pr, false, -HUGE_VAL, HUGE_VAL, true));
  } else {
    pr.v = {0.5, 0.5};
  }
  if (pr.n() != 2) return ckstop(c, "`prior` must be two numbers");
  const double pr0 = pr[0] / (pr[0] + pr[1]);
  double q = 0.01, tol = 0;
  const bool ht = c.has("tol");
  if (!ht) {
    CK(cknumd(c, "q", 0.01, d));
    q = d[0];
    if (q <= 0 || q >= 1) return ckstop(c, "`q` must be one number strictly between 0 and 1");
  } else {
    CK(cknum(c, c["tol"], "tol", d, true, 0));
    tol = d[0];
  }
  int dk = 0;  // 0 euclid (or the caller's), 1 manhattan, 2 max
  const Val &dv = c["dist"];
  const bool dfn = isfn(dv);
  if (c.has("dist") && !dfn) {
    const Val *s = dv.t == Val::ARR && dv.a.size() == 1 ? &dv.a[0] : &dv;
    if (s->t == Val::STR && s->s == "euclid") dk = 0;
    else if (s->t == Val::STR && s->s == "manhattan") dk = 1;
    else if (s->t == Val::STR && s->s == "max") dk = 2;
    else return ckstop(c, "`dist` must be NULL or a function");
  }
  double sd = 0;
  CK(seed(c, 0, true, sd));
  svk::rng g(1);
  cbk::seed(g, sd);
  cbk::Sim sim = [&](int h, int m, std::vector<double> &x, std::string &err) -> int {
    const Val &f = c[h == 0 ? "sim0" : "sim1"];
    if (!isfn(f)) {
      const Bsim &s = bs[h];
      x.assign(static_cast<std::size_t>(m) * k, 0);
      for (std::size_t i = 0; i < x.size(); ++i) {
        const std::size_t j = i % k;
        x[i] = s.law == 0 ? g.rnorm(s.a[j], s.b[j]) : s.law == 1 ? g.pois(s.a[j]) : g.binom(s.a[j], s.b[j]);
      }
      return 0;
    }
    Val a = varr(), r;
    a.a.push_back(vnum(m));
    const int rc = callf(c, f, a, r, err);
    if (rc != 0) {
      err = std::string("`") + (h == 0 ? "sim0" : "sim1") + "(n)` failed: " + err;
      return rc;
    }
    if (!rowsof(r, m, k, x)) x.clear();  // refused by the kernel in R's words
    return 0;
  };
  cbk::Dist dist;
  if (dfn || dk != 0) {
    dist = [&](const std::vector<double> &x, int m, std::vector<double> &dd, std::string &err) -> int {
      if (!dfn) {
        dd.assign(static_cast<std::size_t>(m), 0);
        for (int i = 0; i < m; ++i) {
          double s = 0;
          for (std::size_t j = 0; j < k; ++j) {
            const double e = std::fabs(x[static_cast<std::size_t>(i) * k + j] - obs[j]);
            s = dk == 1 ? s + e : std::max(s, e);
          }
          dd[static_cast<std::size_t>(i)] = s;
        }
        return 0;
      }
      Val a = varr(), r;
      a.a.push_back(k == 1 ? vnum(obs[0]) : vnums(obs.v));
      a.a.push_back(rowsval(x, m, k));
      const int rc = callf(c, dv, a, r, err);
      if (rc != 0) {
        err = "`dist` failed: " + err;
        return rc;
      }
      dd.clear();
      if (r.t == Val::NUM && m == 1) dd.push_back(r.n);
      for (const Val &e : r.a) dd.push_back(e.t == Val::NUM ? e.n : kutil::nan());
      if (r.t != Val::ARR && !(r.t == Val::NUM && m == 1)) dd.clear();
      return 0;
    };
  }
  cbk::Abc r;
  std::string err;
  if (!cbk::abcbf(obs.v, n, pr0, ht, q, tol, g, sim, dist, r, err)) return ckstop(c, "%s", err.c_str());
  out = vobj();
  put(out, "bf", vnum(r.bf));
  put(out, "rr", vnum(r.rr));
  put(out, "tol", vnum(r.tol));
  Val acc = vobj(), nn = vobj();
  put(acc, "h0", vnum(r.a0));
  put(acc, "h1", vnum(r.a1));
  put(nn, "h0", vnum(r.n0));
  put(nn, "h1", vnum(r.n1));
  put(out, "acc", acc);
  put(out, "n", nn);
  Val pf = vobj();
  put(pf, "q", vnums(r.q));
  put(pf, "tol", vnums(r.ptol));
  put(pf, "a0", vnums(r.pa0));
  put(pf, "a1", vnums(r.pa1));
  put(pf, "bf", vnums(r.pbf));
  put(pf, "rr", vnums(r.prr));
  put(out, "prof", pf);
  return true;
}

// --- optbs() --------------------------------------------------------------

// The rows of data (an object of columns or an array of rows) taken by
// rows (nullptr: all)
inline Val take(const Val &data, const std::vector<int> *rows) {
  if (rows == nullptr) return data;
  if (data.t == Val::ARR) {
    Val o = varr();
    for (int i : *rows) o.a.push_back(data.a[static_cast<std::size_t>(i)]);
    return o;
  }
  Val o = vobj();
  for (std::size_t j = 0; j < data.k.size(); ++j) {
    const Val &col = data.a[j];
    Val cv = varr();
    for (int i : *rows) cv.a.push_back(col.t == Val::ARR ? col.a[static_cast<std::size_t>(i)] : col);
    put(o, data.k[j].c_str(), cv);
  }
  return o;
}

inline std::size_t nrows(const Val &data) {
  if (data.t == Val::ARR) return data.a.size();
  std::size_t n = 0;
  for (const Val &v : data.a) n = std::max(n, v.t == Val::ARR ? v.a.size() : std::size_t(1));
  return n;
}

// The built-in fit and its measures: the logistic regression of y on x
struct Blg {
  std::string y;
  std::vector<std::string> x;
  std::vector<int> pm;  // the measures: 0 brier, 1 auc
  std::vector<double> coef;
};

// `want` is the number of values the caller needs: 0 adopts the column's own
// length (the first column read), any other value refuses a column that is
// shorter or longer than that. A frame whose columns disagree is the fuzzer's
// optbs: the n-by-p buffer was short of n*p and the fit read past its end.
inline bool colnum(const Val &data, const std::string &nm, const std::vector<int> *rows,
                   std::vector<double> &v, std::size_t want = 0) {
  const Val *col = otp::dfcol(data, nm.c_str());
  if (col == nullptr || col->t != Val::ARR) return false;
  v.clear();
  const std::size_t n = rows ? rows->size() : col->a.size();
  if (want != 0 && n != want) return false;
  for (std::size_t i = 0; i < n; ++i) {
    // The case index comes from the caller and is not bounded by this column:
    // the fuzzer's optbs passed one past the end and read out of bounds.
    const std::size_t j = rows ? static_cast<std::size_t>((*rows)[i]) : i;
    if (rows && (j >= col->a.size() || (*rows)[i] < 0)) return false;
    const Val &e = col->a[j];
    if (e.t == Val::NUM) v.push_back(e.n);
    else if (e.t == Val::BOOL) v.push_back(e.b ? 1 : 0);
    else return false;
  }
  return true;
}

inline int blfit(const Blg &b, const Val &data, const std::vector<int> *rows, std::vector<double> &cf,
                 std::string &err) {
  std::vector<double> y, x, col;
  if (!colnum(data, b.y, rows, y)) {
    err = "`y` must name a numeric column of `data`";
    return 1;
  }
  const int n = static_cast<int>(y.size()), p = static_cast<int>(b.x.size());
  for (const std::string &s : b.x) {
    if (!colnum(data, s, rows, col, static_cast<std::size_t>(n))) {
      err = "`x` columns must have one value per value of `y`";
      return 1;
    }
    x.insert(x.end(), col.begin(), col.end());
  }
  const std::size_t q = static_cast<std::size_t>(p) + 1;
  std::vector<double> w(2 * q * q + 4 * q), se(q);
  std::vector<int> iw(static_cast<std::size_t>(n));
  cf.assign(q, 0);
  double dev = 0;
  if (n <= p + 1 ||
      clab_lgtregw(x.data(), n, p, y.data(), nullptr, 1e-10, 50, cf.data(), se.data(), &dev, w.data(), iw.data()) !=
          CLAB_OK) {
    err = "no fit: collinear columns, or separated outcomes";
    return 1;
  }
  return 0;
}

inline int blperf(const Blg &b, const Val &data, const std::vector<int> *rows, std::vector<double> &v,
                  std::string &err) {
  std::vector<double> y, col;
  if (!colnum(data, b.y, rows, y)) {
    err = "`y` must name a numeric column of `data`";
    return 1;
  }
  const std::size_t n = y.size();
  std::vector<double> eta(n, b.coef[0]);
  for (std::size_t j = 0; j < b.x.size(); ++j) {
    if (!colnum(data, b.x[j], rows, col) || col.size() != n) {
      err = "`x` columns must have one value per value of `y`";
      return 1;
    }
    for (std::size_t i = 0; i < n; ++i) eta[i] += b.coef[j + 1] * col[i];
  }
  v.clear();
  for (int m : b.pm) {
    if (m == 0) {
      std::vector<double> e(n);
      for (std::size_t i = 0; i < n; ++i) {
        const double pr = 1 / (1 + std::exp(-eta[i]));
        e[i] = (y[i] - pr) * (y[i] - pr);
      }
      v.push_back(mean(e));
    } else {
      // the area under the ROC curve: P(score of a 1 > score of a 0), ties a half
      double s = 0, n1 = 0, n0 = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (y[i] != 1) continue;
        n1 += 1;
        for (std::size_t j = 0; j < n; ++j) {
          if (y[j] != 0) continue;
          s += eta[i] > eta[j] ? 1 : eta[i] == eta[j] ? 0.5 : 0;
        }
      }
      for (double e : y) n0 += e == 0;
      v.push_back(s / (n1 * n0));
    }
  }
  return 0;
}

bool optbs(Ctx &c, Val &out) {
  const Val &fo = c["fit"], &po = c["perf"], &data = c["data"];
  Blg bl;
  bool bfit = false, bperf = false;
  if (!isfn(fo)) {
    std::string nm;
    const Val *s = spec(fo, nm);
    bool ok = s != nullptr && nm == "logit";
    if (ok) {
      const Val &y = cm::field(*s, "y"), &x = cm::field(*s, "x");
      ok = y.t == Val::STR || (y.t == Val::ARR && y.a.size() == 1 && y.a[0].t == Val::STR);
      if (ok) bl.y = y.t == Val::STR ? y.s : y.a[0].s;
      if (x.t == Val::STR) bl.x.push_back(x.s);
      for (const Val &e : x.a) {
        ok = ok && e.t == Val::STR;
        if (e.t == Val::STR) bl.x.push_back(e.s);
      }
    }
    if (!ok) {
      return ckstop(c, "`fit` must be a function of a data set");
    }
    bfit = true;
  }
  if (!isfn(po)) {
    std::vector<const Val *> ms;
    if (po.t == Val::STR) ms.push_back(&po);
    for (const Val &e : po.a) ms.push_back(&e);
    bool ok = !ms.empty() && po.t != Val::OBJ;
    for (const Val *e : ms) {
      ok = ok && e->t == Val::STR && (e->s == "brier" || e->s == "auc");
      if (ok) bl.pm.push_back(e->s == "brier" ? 0 : 1);
    }
    if (!ok) {
      return ckstop(c, "`perf` must be a function of a model and a data set");
    }
    bperf = true;
  }
  if (bfit != bperf) return ckstop(c, "the built-in `fit` and `perf` go together");
  if (data.t != Val::OBJ && data.t != Val::ARR) {
    return ckstop(c, "`data` must be a data frame or matrix, one row per case");
  }
  const std::size_t n = nrows(data);
  if (n == 0) return ckstop(c, "`data` must hold at least one case");
  Nv d;
  CK(cknumd(c, "nboot", 200, d, 1, 1e6, false, true));
  const int nb = static_cast<int>(d[0]);
  double sd = 0;
  CK(seed(c, 0, true, sd));
  svk::rng g(1);
  cbk::seed(g, sd);
  Val model;
  std::vector<std::string> nms;
  cbk::Fit fit = [&](const std::vector<int> *rows, std::string &err) -> int {
    if (bfit) return blfit(bl, data, rows, bl.coef, err);
    Val a = varr();
    a.a.push_back(take(data, rows));
    const int rc = callf(c, fo, a, model, err);
    if (rc != 0) err = "`fit` failed: " + err;
    return rc;
  };
  bool first = true;
  cbk::Perf perf = [&](const std::vector<int> *rows, std::vector<double> &v, std::string &err) -> int {
    if (bperf) return blperf(bl, data, rows, v, err);
    Val a = varr(), r;
    a.a.push_back(model);
    a.a.push_back(take(data, rows));
    const int rc = callf(c, po, a, r, err);
    if (rc != 0) {
      err = "`perf` failed: " + err;
      return rc;
    }
    v.clear();
    if (r.t == Val::NUM) v.push_back(r.n);
    if (r.t == Val::ARR || r.t == Val::OBJ) {
      for (const Val &e : r.a) v.push_back(e.t == Val::NUM ? e.n : kutil::nan());
    }
    if (first) {
      first = false;
      if (r.t == Val::OBJ) nms = r.k;
    }
    return 0;
  };
  cbk::Obs r;
  std::string err;
  if (!cbk::optbs(static_cast<int>(n), nb, g, fit, perf, r, err)) return ckstop(c, "%s", err.c_str());
  const std::size_t k = static_cast<std::size_t>(r.k);
  if (bperf) {
    for (int m : bl.pm) nms.push_back(m == 0 ? "brier" : "auc");
  }
  if (nms.size() != k) {
    nms.clear();
    for (std::size_t j = 0; j < k; ++j) nms.push_back(k == 1 ? "perf" : "p" + std::to_string(j + 1));
  }
  Val pf = vobj();
  put(pf, "measure", vstrs(nms));
  put(pf, "app", vnums(r.app));
  put(pf, "opt", vnums(r.opt));
  put(pf, "corr", vnums(r.corr));
  Val se = varr();
  for (double v : r.se) se.a.push_back(std::isnan(v) ? Val() : vnum(v));
  put(pf, "se", se);
  Val rp = varr();
  for (int b = 0; b < nb; ++b) {
    Val row = varr();
    for (std::size_t j = 0; j < k; ++j) {
      const double v = r.rep[static_cast<std::size_t>(b) * k + j];
      row.a.push_back(std::isnan(v) ? Val() : vnum(v));
    }
    rp.a.push_back(row);
  }
  out = vobj();
  put(out, "perf", pf);
  put(out, "rep", rp);
  put(out, "nok", vnum(r.nok));
  put(out, "nboot", vnum(nb));
  return true;
}

}  // namespace cbj
