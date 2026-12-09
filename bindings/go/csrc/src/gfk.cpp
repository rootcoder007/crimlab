// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, causal inference: the fits of gform() and ebwt() (gfk.h)
// and their kernels in the table of svk.h. The formulas are those of the
// help pages of the R functions of these names.
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "crimlab.h"
#include "gfk.h"
#include "svk.h"
#include "kutil.h"

namespace gfk {

namespace {

// The covariates: column-major, with their names.
struct Mat {
  std::vector<double> v;
  std::size_t nr = 0, nc = 0;
  std::vector<std::string> nm;
  double operator()(std::size_t i, std::size_t j) const { return v[i + nr * j]; }
};

// Sums and means in long double, as R's sum() and the command line take
// them; the variance with n - 1.
double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}
double lmean(const std::vector<double> &x) { return lsum(x) / static_cast<double>(x.size()); }
double rvar(const std::vector<double> &x) {
  const double m = lmean(x);
  std::vector<double> d(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) d[i] = (x[i] - m) * (x[i] - m);
  return lsum(d) / static_cast<double>(x.size() - 1);
}

// A dense column-major matrix for the small fits.
struct Dm {
  std::size_t r = 0, c = 0;
  std::vector<double> v;
  Dm() = default;
  Dm(std::size_t nr, std::size_t nc) : r(nr), c(nc), v(nr * nc, 0.0) {}
  double &operator()(std::size_t i, std::size_t j) { return v[i + r * j]; }
  double operator()(std::size_t i, std::size_t j) const { return v[i + r * j]; }
};

// crossprod(m * w, m) and crossprod(m, w * z) (w empty: 1).
Dm xtwx(const Dm &m, const std::vector<double> &w) {
  Dm a(m.c, m.c);
  for (std::size_t i = 0; i < m.c; ++i) {
    kutil::intr(static_cast<double>(m.c));
    for (std::size_t j = 0; j < m.c; ++j) {
      long double s = 0;
      for (std::size_t k = 0; k < m.r; ++k) s += static_cast<long double>(m(k, i)) * (w.empty() ? 1.0 : w[k]) * m(k, j);
      a(i, j) = static_cast<double>(s);
    }
  }
  return a;
}
std::vector<double> xtz(const Dm &m, const std::vector<double> &z) {
  std::vector<double> b(m.c);
  for (std::size_t i = 0; i < m.c; ++i) {
    long double s = 0;
    for (std::size_t k = 0; k < m.r; ++k) s += static_cast<long double>(m(k, i)) * z[k];
    b[i] = static_cast<double>(s);
  }
  return b;
}
std::vector<double> mv(const Dm &m, const std::vector<double> &b) {
  std::vector<double> e(m.r);
  for (std::size_t k = 0; k < m.r; ++k) {
    long double s = 0;
    for (std::size_t j = 0; j < m.c; ++j) s += static_cast<long double>(m(k, j)) * b[j];
    e[k] = static_cast<double>(s);
  }
  return e;
}

// .gfsol(): a b = r by the Cholesky factor; c null: refused silently.
bool gfsol(std::string *err, const Dm &a, const std::vector<double> &r, const std::vector<std::string> &nm,
                  std::vector<double> &b) {
  const std::size_t k = a.r;
  Dm l(k, k);
  double mx = 0;
  for (std::size_t j = 0; j < k; ++j) mx = std::fmax(mx, std::fabs(a(j, j)));
  const double tol = 1e-10 * mx;
  for (std::size_t j = 0; j < k; ++j) {
    long double s0 = 0;
    for (std::size_t t = 0; t < j; ++t) s0 += static_cast<long double>(l(j, t)) * l(j, t);
    const double s = a(j, j) - static_cast<double>(s0);
    if (s <= tol) {
      if (err) *err = "the column `" + nm[j] + "` is collinear with those before it";
      return false;
    }
    l(j, j) = std::sqrt(s);
    for (std::size_t i = j + 1; i < k; ++i) {
      long double t2 = 0;
      for (std::size_t t = 0; t < j; ++t) t2 += static_cast<long double>(l(i, t)) * l(j, t);
      l(i, j) = (a(i, j) - static_cast<double>(t2)) / l(j, j);
    }
  }
  std::vector<double> z(k);
  for (std::size_t i = 0; i < k; ++i) {
    double s = r[i];
    for (std::size_t t = 0; t < i; ++t) s -= l(i, t) * z[t];
    z[i] = s / l(i, i);
  }
  b.assign(k, 0.0);
  for (std::size_t i = k; i-- > 0;) {
    double s = z[i];
    for (std::size_t t = i + 1; t < k; ++t) s -= l(t, i) * b[t];
    b[i] = s / l(i, i);
  }
  return true;
}

// .gflg(): logistic regression by Newton-Raphson from 0.
bool gflg(std::string *err, const Dm &m, const std::vector<double> &y, const std::vector<std::string> &nm,
                 std::vector<double> &b) {
  b.assign(m.c, 0.0);
  double dev = HUGE_VAL;
  const std::size_t n = m.r;
  for (int it = 0; it < 50; ++it) {
    std::vector<double> e = mv(m, b), w(n), z(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double p = 1 / (1 + std::exp(-e[i]));
      w[i] = p * (1 - p);
      z[i] = e[i] + (y[i] - p) / w[i];
    }
    std::vector<double> wz(n);
    for (std::size_t i = 0; i < n; ++i) wz[i] = w[i] * z[i];
    if (!gfsol(err, xtwx(m, w), xtz(m, wz), nm, b)) return false;
    e = mv(m, b);
    std::vector<double> dv(n);
    double mx = 0;
    for (std::size_t i = 0; i < n; ++i) {
      dv[i] = y[i] == 1 ? std::log1p(std::exp(-e[i])) : std::log1p(std::exp(e[i]));
      mx = std::fmax(mx, std::fabs(e[i]));
    }
    const double nd = 2 * lsum(dv);
    if (!std::isfinite(nd)) break;
    if (std::fabs(nd - dev) < 1e-10 * (std::fabs(nd) + 0.1)) {
      if (mx > 30) break;
      return true;
    }
    dev = nd;
  }
  if (err) *err = "the logistic model did not converge: perfect separation of the outcome by the columns";
  return false;
}

struct Gf {
  std::vector<double> est, coef;
  std::vector<std::string> enm, cnm;
};

// .gfone(): rows k of the data.
bool gfone(std::string *err, const std::vector<std::size_t> &k, const std::vector<double> &y0,
                  const std::vector<double> &d0, const Mat &x0, int est, int fam, bool in, Gf &f) {
  const std::size_t n = k.size(), p = x0.nc;
  std::vector<double> y(n), d(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = y0[k[i]];
    d[i] = d0[k[i]];
  }
  const std::vector<std::string> &nm = x0.nm;
  if (est == 0) {
    const std::size_t nc = 2 + p + (in ? p : 0);
    auto h = [&](double a, const std::vector<double> *dd) {
      Dm m(n, nc);
      for (std::size_t i = 0; i < n; ++i) {
        const double ai = dd ? (*dd)[i] : a;
        m(i, 0) = 1;
        m(i, 1) = ai;
        for (std::size_t j = 0; j < p; ++j) {
          m(i, 2 + j) = x0(k[i], j);
          if (in) m(i, 2 + p + j) = ai * x0(k[i], j);
        }
      }
      return m;
    };
    std::vector<std::string> cn{"(int)", "d"};
    for (const std::string &s2 : nm) cn.push_back(s2);
    if (in)
      for (const std::string &s2 : nm) cn.push_back("d:" + s2);
    const Dm m = h(0, &d);
    std::vector<double> b;
    if (fam == 0) {
      if (!gfsol(err, xtwx(m, {}), xtz(m, y), cn, b)) return false;
    } else if (!gflg(err, m, y, cn, b)) {
      return false;
    }
    auto lk = [fam](double e) { return fam == 0 ? e : 1 / (1 + std::exp(-e)); };
    std::vector<double> e1 = mv(h(1, nullptr), b), e0 = mv(h(0, nullptr), b);
    for (double &e : e1) e = lk(e);
    for (double &e : e0) e = lk(e);
    const double m1 = lmean(e1), m0 = lmean(e0);
    f.est = {m1, m0, m1 - m0};
    f.enm = {"mu1", "mu0", "diff"};
    if (fam == 1) {
      f.est.push_back(m1 / m0);
      f.enm.push_back("ratio");
    }
    f.coef = b;
    f.cnm = cn;
    return true;
  }
  Dm m(n, p + 1);
  std::vector<std::string> cn{"(int)"};
  for (const std::string &s2 : nm) cn.push_back(s2);
  for (std::size_t i = 0; i < n; ++i) {
    m(i, 0) = 1;
    for (std::size_t j = 0; j < p; ++j) m(i, j + 1) = x0(k[i], j);
  }
  std::vector<double> g;
  if (!gflg(err, m, d, cn, g)) return false;
  const std::vector<double> eta = mv(m, g);
  const std::size_t nq = in ? p + 1 : 1;
  Dm q(n, nq);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < nq; ++j) q(i, j) = m(i, j);
  std::vector<double> dr(n), yr(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double r = d[i] - 1 / (1 + std::exp(-eta[i]));
    dr[i] = d[i] * r;
    yr[i] = y[i] * r;
  }
  std::vector<std::string> qn(cn.begin(), cn.begin() + static_cast<std::ptrdiff_t>(nq));
  std::vector<double> ps;
  if (!gfsol(err, xtwx(q, dr), xtz(q, yr), qn, ps)) return false;
  f.est = ps;
  f.enm = {"psi"};
  if (in)
    for (const std::string &s2 : nm) f.enm.push_back("psi:" + s2);
  f.est.push_back(lmean(mv(q, ps)));
  f.enm.push_back("ate");
  f.coef = g;
  f.cnm = cn;
  return true;
}

struct Ed {
  double L = 0;
  std::vector<double> w, g;
};

// .ebdual()
Ed ebdual(const Dm &g, const std::vector<double> &qc, const std::vector<double> &l) {
  Ed r;
  const std::vector<double> e = mv(g, l);
  double mx = -HUGE_VAL;
  for (double v : e) mx = std::fmax(mx, v);
  std::vector<double> a(e.size());
  for (std::size_t i = 0; i < e.size(); ++i) a[i] = qc[i] * std::exp(e[i] - mx);
  const double sa = lsum(a);
  r.w.resize(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) r.w[i] = a[i] / sa;
  r.L = mx + std::log(sa);
  r.g = xtz(g, r.w);
  return r;
}


// .ebnewt(): Newton on the dual with step halving; l the multipliers, w
// the control weights at the end; r.iter and r.maxg set on success.
bool ebnewt(const Dm &g, const std::vector<double> &qc, const std::vector<std::string> &nm, double tol, int maxit,
            std::vector<double> &l, std::vector<double> &w, Ebr &r, std::string &err) {
  const std::size_t K = l.size();
  Ed cur = ebdual(g, qc, l);
  for (int it = 0; it <= maxit; ++it) {
    double mg = 0;
    for (double v : cur.g) mg = std::fmax(mg, std::fabs(v));
    if (mg < tol) {
      r.iter = it;
      r.maxg = mg;
      w = cur.w;
      return true;
    }
    if (it == maxit) break;
    Dm h = xtwx(g, cur.w);
    for (std::size_t i = 0; i < K; ++i) {
      kutil::intr(static_cast<double>(K));
      for (std::size_t j = 0; j < K; ++j) h(i, j) = h(i, j) - cur.g[i] * cur.g[j];
    }
    // at the start a singular h is collinearity; later, weights piling up
    // on few controls (the moments out of reach)
    std::vector<double> st;
    if (!gfsol(it == 0 ? &err : nullptr, h, cur.g, nm, st)) {
      if (it == 0) return false;
      break;
    }
    double sl = 0;
    for (std::size_t k = 0; k < K; ++k) sl += cur.g[k] * (st[k] = -st[k]);
    double t = 1;
    Ed nx;
    for (int k = 0; k < 61; ++k) {
      std::vector<double> lt(K);
      for (std::size_t j = 0; j < K; ++j) lt[j] = l[j] + t * st[j];
      nx = ebdual(g, qc, lt);
      if (std::isfinite(nx.L) && nx.L <= cur.L + 1e-4 * t * sl) break;
      t = t / 2;
    }
    for (std::size_t j = 0; j < K; ++j) l[j] = l[j] + t * st[j];
    cur = nx;
  }
  err = "the treated moments cannot be met by weights on the controls (no convergence in `maxit` steps)";
  return false;
}

}  // namespace

bool gffit(const std::vector<double> &y, const std::vector<double> &d, const std::vector<double> &x,
           const std::vector<std::string> &nm, int est, int fam, bool in, int reps, unsigned seed, Gfr &r,
           std::string &err) {
  const std::size_t n = y.size(), R = static_cast<std::size_t>(reps);
  Mat xm;
  xm.v = x;
  xm.nr = n;
  xm.nc = n ? x.size() / n : 0;
  xm.nm = nm;
  std::vector<std::size_t> all(n);
  for (std::size_t i = 0; i < n; ++i) all[i] = i;
  Gf f;
  if (!gfone(&err, all, y, d, xm, est, fam, in, f)) return false;
  const std::size_t ne = f.est.size();
  std::vector<std::vector<double>> bt(ne);
  r.fail = 0;
  if (R > 0) {
    std::vector<double> u(n);
    for (std::size_t b = 0; b < R; ++b) {
      kutil::unifs(static_cast<double>(seed), b * n, n, u.data());  // one replicate's draws
      std::vector<std::size_t> k(n);
      for (std::size_t i = 0; i < n; ++i) {
        k[i] = static_cast<std::size_t>(std::floor(u[i] * static_cast<double>(n)));
      }
      Gf g;
      if (!gfone(nullptr, k, y, d, xm, est, fam, in, g)) {
        r.fail += 1;
        continue;
      }
      for (std::size_t j = 0; j < ne; ++j) bt[j].push_back(g.est[j]);
    }
  }
  r.se.assign(ne, std::nan(""));
  if (R > 0 && static_cast<double>(R) - r.fail >= 2) {
    for (std::size_t j = 0; j < ne; ++j) r.se[j] = std::sqrt(rvar(bt[j]));
  }
  r.est = f.est;
  r.enm = f.enm;
  r.coef = f.coef;
  r.cnm = f.cnm;
  return true;
}

void ebcx(const std::vector<double> &x, std::size_t n, const std::vector<std::string> &nm, int mom,
          std::vector<double> &cx, std::vector<std::string> &cn) {
  const std::size_t p = nm.size(), K = p * static_cast<std::size_t>(mom);
  cx.assign(n * K, 0.0);
  cn.clear();
  for (std::size_t k = 0; k < K; ++k) {
    const std::size_t e = k / p;
    cn.push_back(e == 0 ? nm[k % p] : nm[k % p] + "^" + std::to_string(e + 1));
    for (std::size_t i = 0; i < n; ++i) {
      const double v = x[i + n * (k % p)];
      cx[i + n * k] = e == 0 ? v : e == 1 ? v * v : v * v * v;
    }
  }
}

bool ebfit(const std::vector<double> &cx, const std::vector<std::string> &nm, const std::vector<double> &d,
           const std::vector<double> &q, const std::vector<double> &y, double tol, int maxit, Ebr &r,
           std::string &err) {
  const std::size_t n = d.size(), K = nm.size();
  auto X = [&](std::size_t i, std::size_t k) { return cx[i + n * k]; };
  std::vector<std::size_t> T, C;
  for (std::size_t i = 0; i < n; ++i) (d[i] == 1 ? T : C).push_back(i);
  std::vector<double> s(K);
  r.m1.assign(K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> a, b;
    for (std::size_t i : T) a.push_back(X(i, k));
    for (std::size_t i = 0; i < n; ++i) b.push_back(X(i, k));
    r.m1[k] = lmean(a);
    s[k] = std::sqrt(rvar(b));
    if (s[k] == 0) {
      err = "the balance function `" + nm[k] + "` is constant";
      return false;
    }
  }
  Dm g(C.size(), K);
  for (std::size_t j = 0; j < C.size(); ++j) {
    for (std::size_t k = 0; k < K; ++k) g(j, k) = (X(C[j], k) - r.m1[k]) / s[k];
  }
  std::vector<double> qc;
  for (std::size_t i : C) qc.push_back(q[i]);
  const double sq = lsum(qc);
  for (double &v : qc) v /= sq;
  std::vector<double> l(K, 0.0), cw;
  if (!ebnewt(g, qc, nm, tol, maxit, l, cw, r, err)) return false;
  r.w.assign(n, 1.0);
  for (std::size_t j = 0; j < C.size(); ++j) r.w[C[j]] = static_cast<double>(T.size()) * cw[j];
  r.m0.assign(K, 0.0);
  r.m0w.assign(K, 0.0);
  r.lam.assign(K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> a, b;
    for (std::size_t j = 0; j < C.size(); ++j) {
      a.push_back(X(C[j], k));
      b.push_back(X(C[j], k) * cw[j]);
    }
    r.m0[k] = lmean(a);
    r.m0w[k] = lsum(b);
    r.lam[k] = l[k] / s[k];
  }
  r.att = std::nan("");
  if (!y.empty()) {
    std::vector<double> a, b;
    for (std::size_t i : T) a.push_back(y[i]);
    for (std::size_t j = 0; j < C.size(); ++j) b.push_back(cw[j] * y[C[j]]);
    r.att = lmean(a) - lsum(b);
  }
  return true;
}

}  // namespace gfk

namespace svk {

// gform(): y d x nm est fam int reps seed (est, fam as codes 0, 1).
bool k_rsgf(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, d;
  Mat x;
  int est = 0, fam = 0, reps = 0, seed = 0;
  bool in = false;
  if (!getv(a, "y", y, err) || !getv(a, "d", d, err) || !getm(a, "x", x, err) || !geti(a, "est", est, err, 0) ||
      !geti(a, "fam", fam, err, 0) || !getb(a, "int", in, err) || !geti(a, "reps", reps, err, 0) ||
      !geti(a, "seed", seed, err, 0)) {
    return false;
  }
  std::vector<std::string> nm;
  if (!getnms(a, "nm", x.c, nm, err)) return false;
  if (static_cast<std::size_t>(x.r) != y.size() || d.size() != y.size() || y.empty()) {
    err = "`d` and `x` must have one value or row per `y`.";
    return false;
  }
  gfk::Gfr r;
  // a refusal of the fit is a result, for the caller to word: err
  std::string why;
  if (!gfk::gffit(y, d, x.v, nm, est == 1, fam == 1, in, reps, static_cast<unsigned>(seed), r, why)) {
    out.add("err", str(why));
    return true;
  }
  Node cf = vec(r.coef);
  cf.nm = r.cnm;
  out.add("par", strs(r.enm));
  out.add("est", vec(r.est));
  out.add("se", vec(r.se));
  out.add("coef", std::move(cf));
  out.add("fail", num(r.fail));
  return true;
}

// ebwt(): x nm? mom d q y? tol maxit; nm in out: the balance functions.
bool k_rseb(const Node &a, Node &out, std::string &err) {
  std::vector<double> d, q, y;
  Mat x;
  double tol = 0;
  int mx = 0, mom = 0;
  if (!getm(a, "x", x, err) || !geti(a, "mom", mom, err, 1) || !getv(a, "d", d, err) || !getv(a, "q", q, err) ||
      !getv(a, "y", y, err, false, true) || !getd(a, "tol", tol, err, 0, 1) || !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  std::vector<std::string> xn, nm;
  if (!getnms(a, "nm", x.c, xn, err)) return false;
  const std::size_t n = d.size();
  if (mom > 3 || static_cast<std::size_t>(x.r) != n || q.size() != n || (!y.empty() && y.size() != n)) {
    err = "`x`, `q` and `y` must have one row or value per unit, `mom` 1 to 3.";
    return false;
  }
  std::vector<double> cx;
  gfk::ebcx(x.v, n, xn, mom, cx, nm);
  gfk::Ebr r;
  std::string why;
  if (!gfk::ebfit(cx, nm, d, q, y, tol, mx, r, why)) {
    out.add("err", str(why));
    return true;
  }
  Node lam = vec(r.lam);
  lam.nm = nm;
  out.add("w", vec(r.w));
  out.add("lam", std::move(lam));
  out.add("m1", vec(r.m1));
  out.add("m0", vec(r.m0));
  out.add("m0w", vec(r.m0w));
  out.add("var", strs(nm));
  out.add("att", num(r.att));
  out.add("iter", ival(r.iter));
  out.add("maxg", num(r.maxg));
  return true;
}

}  // namespace svk
