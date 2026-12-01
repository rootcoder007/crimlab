// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The explanation of a prediction function (src/xpl.cpp): R/xpl.R in C++.
// Outside R the function is the learners named by f, fitted to x and y by
// suplrn() with the settings of lctl, and called once on all the rows a
// method asks for.
// note: the rows reach suplrn() as JSON values, some 100 bytes a
// cell; a design near the 2^26 values allowed needs gigabytes, call
// clab_stack() on the doubles if that size matters.

namespace xp {

inline std::size_t sz(double v) { return sat<std::size_t>(v); }

const char *const set[] = {"fam", "nfold", "fold", "disc", "alpha", "nlam", "nfin", "ntree", "mtry", "seed"};

// .xpck(): x a numeric matrix, finite (column-major into x, its names x1,
// x2, ...); f the names of learners; lctl their settings; y given.
inline bool ck(Ctx &c, int &n, int &p, std::vector<double> &x, std::vector<std::string> &nm) {
  const Val &o = c["x"];
  int dim[2] = {-1, -1};
  if (o.t != Val::ARR || o.a.empty() || o.a[0].t != Val::ARR || !shape(o, 2, dim, 0) || dim[0] < 1 || dim[1] < 1) {
    return ckstop(c, "`x` must be a numeric matrix with at least one row and one column");
  }
  n = dim[0];
  p = dim[1];
  x.assign(sz(n) * sz(p), 0.0);
  bool bad = false;
  fill(o, 2, dim, 0, 0, 1, x, bad, false);
  if (bad) return ckstop(c, "`x` must be finite numbers with no missing values");
  nm.clear();
  for (int j = 0; j < p; ++j) nm.push_back("x" + std::to_string(j + 1));
  const Val &f = c["f"];
  bool lrn = f.t == Val::STR || (f.t == Val::ARR && !f.a.empty());
  for (std::size_t i = 0; f.t == Val::ARR && i < f.a.size(); ++i) lrn = lrn && f.a[i].t == Val::STR;
  if (!lrn) return ckstop(c, "`f` must be a function or the names of learners of suplrn()");
  {
    // the learners checked as suplrn() checks `lrns`, under the name `f`
    static const char *const sl5[] = {"glm", "lasso", "ridge", "enet", "forest"};
    const std::vector<Val> fv = f.t == Val::ARR ? f.a : std::vector<Val>{f};
    if (fv.size() > 5) return ckstop(c, "`f` must name from one to five learners");
    for (std::size_t j = 0; j < fv.size(); ++j) {
      bool in = false;
      for (const char *q : sl5) in = in || fv[j].s == q;
      if (!in) return ckstop(c, "`f` must be one of \"glm\", \"lasso\", \"ridge\", \"enet\", \"forest\"");
      for (std::size_t q = 0; q < j; ++q) {
        if (fv[q].s == fv[j].s) return ckstop(c, "`f` names \"%s\" twice", fv[j].s.c_str());
      }
    }
  }
  const Val &l = c["lctl"];
  bool ok = l.t == Val::NUL || (l.t == Val::ARR && l.a.empty()) || l.t == Val::OBJ;
  for (std::size_t i = 0; ok && l.t == Val::OBJ && i < l.k.size(); ++i) {
    bool in = false;
    for (const char *s : set) in = in || l.k[i] == s;
    for (std::size_t q = 0; q < i; ++q) in = in && l.k[q] != l.k[i];
    ok = in;
  }
  if (!ok) {
    return ckstop(c, "`lctl` must be a list named by settings of suplrn(): fam, nfold, fold, disc, alpha, nlam, "
                     "nfin, ntree, mtry, seed");
  }
  if (!c.has("y")) return ckstop(c, "`y` must be given to fit the learners named in `f`");
  return true;
}

// .xpf(): the predictions of the learners at the rows of m (nr x p).
inline bool pred(Ctx &c, const std::vector<double> &m, int nr, int p, std::vector<double> &out) {
  Val a = vobj();
  put(a, "x", c["x"]);
  put(a, "y", c["y"]);
  put(a, "lrns", c["f"]);
  put(a, "newx", vmat(m, nr, p));
  const Val &l = c["lctl"];
  for (std::size_t i = 0; l.t == Val::OBJ && i < l.k.size(); ++i) put(a, l.k[i].c_str(), l.a[i]);
  Ctx s{c.fn, &a, std::string(), {}};
  Val r;
  if (!suplrn(s, r)) {
    c.err = s.err;
    return false;
  }
  Dv d;
  readd(::col(r, "pred"), d);
  out = d.v;
  return true;
}

// The rows of a (na rows) over those of b (nb rows), p columns.
inline std::vector<double> rbind(const std::vector<double> &a, int na, const std::vector<double> &b, int nb, int p) {
  std::vector<double> m(sz(na + nb) * sz(p));
  for (int j = 0; j < p; ++j) {
    std::copy(a.begin() + sat<std::ptrdiff_t>(sz(j) * sz(na)),
              a.begin() + sat<std::ptrdiff_t>(sz(j + 1) * sz(na)),
              m.begin() + sat<std::ptrdiff_t>(sz(j) * sz(na + nb)));
    std::copy(b.begin() + sat<std::ptrdiff_t>(sz(j) * sz(nb)),
              b.begin() + sat<std::ptrdiff_t>(sz(j + 1) * sz(nb)),
              m.begin() + sat<std::ptrdiff_t>(sz(j) * sz(na + nb) + sz(na)));
  }
  return m;
}

// .xpbig()
inline bool big(Ctx &c, double rows, int p, const char *what) {
  if (rows * p > 67108864) {
    return ckstop(c, "`%s` asks for %.0f rows of %d columns to predict, more than 67108864 values", what, rows, p);
  }
  return true;
}

}  // namespace xp

bool xpimp(Ctx &c, Val &out) {
  int n = 0, p = 0;
  std::vector<double> x;
  std::vector<std::string> nm;
  CK(xp::ck(c, n, p, x, nm));
  Nv yv, rv, sd;
  CK(cknum(c, c["y"], "y", yv, false));
  if (yv.n() != xp::sz(n)) return ckstop(c, "`y` must have one value per row of `x`, %d", n);
  CK(cknumd(c, "nrep", 10, rv, 1, HUGE_VAL, false, true));
  int lo = 0;
  CK(ckarg(c, "loss", {"se", "ae", "ce"}, lo));
  if (lo == 2) {
    for (std::size_t i = 0; i < yv.n(); ++i) {
      if (yv[i] != 0 && yv[i] != 1) return ckstop(c, "`loss = \"ce\"` needs `y` of 0 and 1");
    }
  }
  bool rt = false;
  CK(flagd(c, "ratio", false, rt));
  CK(cknumd(c, "seed", 1, sd, 0));
  Lab by;
  const bool hb = c.has("by");
  if (hb && !codes(c, c["by"], "by", xp::sz(n), by)) {
    return ckstop(c, "`by` must be NULL or one label per row of `x`, %d, none missing", n);
  }
  const int k = sat<int>(rv[0]);
  const double rows = static_cast<double>(n) * p * k;
  CK(xp::big(c, rows, p, "nrep"));
  std::vector<double> dsg(xp::sz(rows) * xp::sz(p));
  std::vector<int> perm(xp::sz(rows));
  CK(kchk(c, clab_xpperm(x.data(), n, p, k, static_cast<unsigned int>(std::fmod(sd[0], 4294967296.0)), dsg.data(),
                         perm.data())));
  std::vector<double> v;
  CK(xp::pred(c, xp::rbind(x, n, dsg, sat<int>(rows), p), n + sat<int>(rows), p, v));
  // the classification error is the absolute error of 0/1 forecasts
  if (lo == 2) {
    for (double &e : v) e = e > 0.5 ? 1.0 : 0.0;
  }
  const int lc = lo == 0 ? 0 : 1;
  std::vector<double> rep(xp::sz(p) * xp::sz(k)), st(1 + 2 * xp::sz(p));
  const int rc = clab_xpimp(yv.p(), v.data(), v.data() + n, n, p, k, lc, rt ? 1 : 0, rep.data(), st.data());
  if (rc == CLAB_EDOM) return ckstop(c, "`ratio` needs a loss above 0 before permuting");
  CK(kchk(c, rc));
  // by: the same shuffled predictions scored within each group
  Val bi, bb;
  if (hb) {
    std::vector<std::string> bg, bt;
    std::vector<double> bm, bs, b0;
    for (int h = 0; h < by.g; ++h) {
      std::vector<int> ix;
      for (int i = 0; i < n; ++i) {
        if (by.code[xp::sz(i)] == h) ix.push_back(i);
      }
      const int nh = sat<int>(ix.size());
      std::vector<double> yh, v0, vh, rh(xp::sz(p) * xp::sz(k)), sh(1 + 2 * xp::sz(p));
      for (int i : ix) {
        yh.push_back(yv[xp::sz(i)]);
        v0.push_back(v[xp::sz(i)]);
      }
      for (int b = 0; b < p * k; ++b) {
        for (int i : ix) vh.push_back(v[xp::sz(n) + xp::sz(b) * xp::sz(n) + xp::sz(i)]);
      }
      const int rb = clab_xpimp(yh.data(), v0.data(), vh.data(), nh, p, k, lc, rt ? 1 : 0, rh.data(), sh.data());
      if (rb == CLAB_EDOM) return ckstop(c, "`ratio` needs a loss above 0 before permuting");
      CK(kchk(c, rb));
      for (int q = 0; q < p; ++q) {
        bg.push_back(by.lev[xp::sz(h)]);
        bt.push_back(nm[xp::sz(q)]);
        bm.push_back(sh[1 + xp::sz(q)]);
        bs.push_back(sh[1 + xp::sz(p) + xp::sz(q)]);
      }
      b0.push_back(sh[0]);
    }
    Frame bf;
    bf.str("grp", bg);
    bf.str("term", bt);
    bf.num("imp", bm);
    bf.num("sd", bs);
    bi = bf.o;
    bb = nvec(by.lev, b0.data());
  }
  std::vector<double> pm(perm.begin(), perm.end());
  for (double &e : pm) e += 1;
  const int d3[3] = {n, k, p};
  Frame f;
  f.str("term", nm);
  f.num("imp", st.data() + 1, xp::sz(p));
  f.num("sd", st.data() + 1 + p, xp::sz(p));
  out = vobj();
  put(out, "imp", f.o);
  put(out, "base", vnum(st[0]));
  put(out, "rep", vmat(rep, p, k));
  put(out, "perm", varr3(pm.data(), d3));
  put(out, "loss", vstr(lo == 0 ? "se" : lo == 1 ? "ae" : "ce"));
  put(out, "ratio", vbool(rt));
  if (hb) {
    put(out, "byimp", bi);
    put(out, "bybase", bb);
  }
  return true;
}

namespace xp {

// .xpv(): the column v of x by name or number, from 0.
inline bool vcol(Ctx &c, const std::vector<std::string> &nm, int &j) {
  const Val &o = c["v"];
  const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
  j = -1;
  if (e.t == Val::STR) {
    for (std::size_t q = 0; q < nm.size() && j < 0; ++q) {
      if (nm[q] == e.s) j = sat<int>(q);
    }
  } else if (e.t == Val::NUM && std::isfinite(e.n) && e.n == std::floor(e.n) && e.n >= 1 &&
             e.n <= static_cast<double>(nm.size())) {
    j = sat<int>(e.n) - 1;
  }
  if (j < 0) return ckstop(c, "`v` must name or number one column of `x`");
  return true;
}

// .xpg(): the grid of column j of x (n rows).
inline bool grid(Ctx &c, const std::vector<double> &x, int n, int j, std::vector<double> &g) {
  int ty = 0;
  CK(ckarg(c, "gtype", {"even", "quant"}, ty));
  Dv d;
  bool ok = true;
  if (!c.has("grid")) {
    d.v = {20};
  } else {
    ok = readd(c["grid"], d) == NUM && d.n() > 0;
    for (double e : d.v) ok = ok && std::isfinite(e);
  }
  if (ok && d.n() == 1) ok = d[0] >= 2 && d[0] == std::floor(d[0]) && d[0] <= 67108864.0;
  if (!ok) return ckstop(c, "`grid` must be a whole number of points from 2, or at least two values");
  if (d.n() > 1) {
    g = d.v;
    return true;
  }
  const int ng = sat<int>(d[0]);
  g.assign(sz(ng), 0.0);
  int m = 0;
  CK(kchk(c, clab_xpgrid(x.data() + sz(j) * sz(n), n, ng, ty, g.data(), &m)));
  g.resize(sz(m));
  return true;
}

}  // namespace xp

bool xppdp(Ctx &c, Val &out) {
  int n = 0, p = 0, j = 0;
  std::vector<double> x, g;
  std::vector<std::string> nm;
  CK(xp::ck(c, n, p, x, nm));
  CK(xp::vcol(c, nm, j));
  CK(xp::grid(c, x, n, j, g));
  int sc = 0;
  CK(ckarg(c, "scale", {"resp", "clogit"}, sc));
  const int ng = sat<int>(g.size());
  CK(xp::big(c, static_cast<double>(n) * ng, p, "grid"));
  std::vector<double> dsg(xp::sz(n) * xp::sz(ng) * xp::sz(p)), v, pd(xp::sz(ng));
  CK(kchk(c, clab_xpcpd(x.data(), n, p, j, g.data(), ng, dsg.data())));
  CK(xp::pred(c, dsg, n * ng, p, v));
  if (sc == 1) {
    // the centred logit of two classes, logit(p) / 2, p within eps of 0, 1
    const double e = std::numeric_limits<double>::epsilon();
    for (double &u : v) {
      if (u < 0 || u > 1) return ckstop(c, "`scale = \"clogit\"` needs predictions from 0 to 1");
      u = std::fmin(std::fmax(u, e), 1 - e);
      u = 0.5 * (std::log(u) - std::log1p(-u));
    }
  }
  CK(kchk(c, clab_xppd(v.data(), n, ng, pd.data())));
  Frame f;
  f.num("grid", g);
  f.num("pd", pd);
  out = vobj();
  put(out, "pd", f.o);
  put(out, "term", vstr(nm[xp::sz(j)]));
  put(out, "n", vnum(n));
  put(out, "scale", vstr(sc == 0 ? "resp" : "clogit"));
  return true;
}

namespace xp {

// .xpnew(): the rows of newx (by default the first row of x), with the p
// columns of x, finite.
inline bool newx(Ctx &c, const std::vector<double> &x, int n, int p, std::vector<double> &s, int &ns) {
  if (!c.has("newx")) {
    ns = 1;
    s.assign(sz(p), 0.0);
    for (int j = 0; j < p; ++j) s[sz(j)] = x[sz(j) * sz(n)];
    return true;
  }
  const Val &o = c["newx"];
  int dim[2] = {-1, -1};
  bool bad = false;
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, dim, 0) && dim[0] >= 1 && dim[1] == p) {
    s.assign(sz(dim[0]) * sz(p), 0.0);
    fill(o, 2, dim, 0, 0, 1, s, bad, false);
  } else {
    bad = true;
  }
  if (bad) {
    return ckstop(c, "`newx` must be a numeric matrix with the %d columns of `x`, no missing values", p);
  }
  ns = dim[0];
  return true;
}

}  // namespace xp

bool xpcp(Ctx &c, Val &out) {
  int n = 0, p = 0, j = 0, ns = 0;
  std::vector<double> x, s, g;
  std::vector<std::string> nm;
  CK(xp::ck(c, n, p, x, nm));
  CK(xp::vcol(c, nm, j));
  CK(xp::newx(c, x, n, p, s, ns));
  CK(xp::grid(c, x, n, j, g));
  const int ng = sat<int>(g.size());
  CK(xp::big(c, static_cast<double>(ns) * (ng + 1), p, "grid"));
  std::vector<double> dsg(xp::sz(ns) * xp::sz(ng) * xp::sz(p)), v;
  CK(kchk(c, clab_xpcpd(s.data(), ns, p, j, g.data(), ng, dsg.data())));
  CK(xp::pred(c, xp::rbind(dsg, ns * ng, s, ns, p), ns * (ng + 1), p, v));
  std::vector<double> pr(v.begin() + sat<std::ptrdiff_t>(ns * ng), v.end());
  out = vobj();
  put(out, "prof", vmat(v.data(), ns, ng));
  put(out, "grid", vauto(g));
  put(out, "pred", vauto(pr));
  put(out, "term", vstr(nm[xp::sz(j)]));
  return true;
}

bool xpale(Ctx &c, Val &out) {
  int n = 0, p = 0, j = 0;
  std::vector<double> x;
  std::vector<std::string> nm;
  CK(xp::ck(c, n, p, x, nm));
  CK(xp::vcol(c, nm, j));
  Nv kb;
  CK(cknumd(c, "nbin", 10, kb, 1, HUGE_VAL, false, true));
  if (kb[0] > 67108864.0) return ckstop(c, "`nbin` must be at most 67108864");
  CK(xp::big(c, 2.0 * n, p, "x"));
  const int K = sat<int>(kb[0]);
  std::vector<double> z(xp::sz(K) + 1), dsg(2 * xp::sz(n) * xp::sz(p)), v;
  std::vector<int> bin(xp::sz(n));
  int nz = 0;
  const int rc = clab_xpaled(x.data(), n, p, j, K, z.data(), &nz, bin.data(), dsg.data());
  if (rc == CLAB_EDOM) return ckstop(c, "`v` names a column with one value: it has no local effects");
  CK(kchk(c, rc));
  z.resize(xp::sz(nz));
  CK(xp::pred(c, dsg, 2 * n, p, v));
  const int nb = nz - 1;
  std::vector<double> eff(xp::sz(nb)), cnt(xp::sz(nb)), ale(xp::sz(nz));
  CK(kchk(c, clab_xpale(v.data(), n, bin.data(), nb, eff.data(), cnt.data(), ale.data())));
  Frame a, b;
  a.num("z", z);
  a.num("ale", ale);
  b.num("lo", z.data(), xp::sz(nb));
  b.num("hi", z.data() + 1, xp::sz(nb));
  b.num("n", cnt);
  b.num("eff", eff);
  out = vobj();
  put(out, "ale", a.o);
  put(out, "bins", b.o);
  put(out, "term", vstr(nm[xp::sz(j)]));
  return true;
}

bool xpshap(Ctx &c, Val &out) {
  int n = 0, p = 0, ns = 0;
  std::vector<double> x, s;
  std::vector<std::string> nm;
  CK(xp::ck(c, n, p, x, nm));
  CK(xp::newx(c, x, n, p, s, ns));
  Nv mv, sd;
  CK(cknumd(c, "nsamp", 200, mv, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "seed", 1, sd, 0));
  const double rows = 2.0 * ns * p * mv[0];
  CK(xp::big(c, rows + ns + n, p, "nsamp"));
  const int m = sat<int>(mv[0]), q = sat<int>(rows);
  std::vector<double> dsg(xp::sz(rows) * xp::sz(p)), v;
  CK(kchk(c, clab_xpshd(x.data(), n, s.data(), ns, p, m, static_cast<unsigned int>(std::fmod(sd[0], 4294967296.0)),
                        dsg.data())));
  CK(xp::pred(c, xp::rbind(xp::rbind(dsg, q, s, ns, p), q + ns, x, n, p), q + ns + n, p, v));
  std::vector<double> phi(xp::sz(ns) * xp::sz(p)), se(phi.size());
  CK(kchk(c, clab_xpsh(v.data(), ns, p, m, phi.data(), se.data())));
  double b = 0;
  CK(kchk(c, clab_xppd(v.data() + q + ns, n, 1, &b)));
  std::vector<double> pr(v.begin() + q, v.begin() + q + ns);
  out = vobj();
  put(out, "phi", vmat(phi, ns, p));
  put(out, "se", vmat(se, ns, p));
  put(out, "pred", vauto(pr));
  put(out, "base", vnum(b));
  put(out, "nsamp", vnum(m));
  return true;
}
