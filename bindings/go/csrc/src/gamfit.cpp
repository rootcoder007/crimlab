// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, gamfit(): generalised additive models of P-splines (Eilers
// and Marx 1996, Statistical Science 11, 89-121; Wood 2017, Generalized
// Additive Models, 2nd ed., sections 4.2, 5.3, 6.2). Each column takes the
// nseg + 3 cubic B-splines on nseg equal segments of its range (the basis
// of splfit(), .ebbsp() in R), made to sum to zero over the rows by the
// Householder reflection Z of the basis' column sums (as R's qr.Q), with
// the second-order difference penalty Z' D'D Z times lambda_j. The fit is
// penalised IRLS (Cholesky of X'WX + S); the penalties, when not given,
// minimise GCV = n D / (n - tr F)^2 over log lambda in [-15, 15] by BFGS
// on central differences (step 1e-3), from 0.
#include <cfloat>
#include <cmath>
#include <string>
#include <vector>

#include "lrn2k.h"
#include "qn.h"
#include "svk.h"
#include "kutil.h"

namespace gamk {
using svk::Mat;
using svk::Node;

// The cubic B-splines on nseg segments of [lo, hi] at v, the first
// nseg + 3 of nseg + 6 (knots lo + (k - 3) dx, k = 0..nseg + 6).
Mat bsp(const std::vector<double> &v, double lo, double hi, int nseg) {
  const double dx = (hi - lo) / nseg;
  const int nk = nseg + 7, nb = nseg + 6, m = static_cast<int>(v.size());
  std::vector<double> tk(static_cast<std::size_t>(nk));
  for (int k = 0; k < nk; ++k) tk[static_cast<std::size_t>(k)] = lo + (k + 1 - 4) * dx;
  Mat b(m, nb);
  for (int i = 0; i < m; ++i) {
    int iv = 0;  // findInterval(): the knots at or below v (1-based)
    while (iv < nk && tk[static_cast<std::size_t>(iv)] <= v[static_cast<std::size_t>(i)]) ++iv;
    if (iv >= 1 && iv <= nb) b(i, iv - 1) = 1;
  }
  for (int d = 1; d <= 3; ++d) {
    for (int j = 0; j < nb - d; ++j) {
      const double t0 = tk[static_cast<std::size_t>(j)], td = tk[static_cast<std::size_t>(j + d)],
                   t1 = tk[static_cast<std::size_t>(j + 1)], te = tk[static_cast<std::size_t>(j + d + 1)];
      for (int i = 0; i < m; ++i) {
        const double x = v[static_cast<std::size_t>(i)];
        b(i, j) = (x - t0) / (td - t0) * b(i, j) + (te - x) / (te - t1) * b(i, j + 1);
      }
    }
  }
  Mat o(m, nseg + 3);
  std::copy(b.v.begin(), b.v.begin() + static_cast<std::ptrdiff_t>(o.v.size()), o.v.begin());
  return o;
}

// Columns 2..q of the Householder reflection of s (q values), as
// qr.Q(qr(s), complete = TRUE)[, -1] (LINPACK dqrdc2: u = s / +-|s|,
// u_1 + 1, Q = I - u u' / u_1).
Mat hz(const std::vector<double> &s) {
  const int q = static_cast<int>(s.size());
  double nr = 0;
  for (double v : s) nr += v * v;
  nr = std::sqrt(nr);
  if (s[0] != 0) nr = std::copysign(nr, s[0]);
  std::vector<double> u(s);
  const double sc = 1.0 / nr;  // dscal by 1 / nrmxl
  for (double &v : u) v *= sc;
  u[0] += 1;
  Mat Z(q, q - 1);
  for (int j = 1; j < q; ++j) {
    for (int i = 0; i < q; ++i) Z(i, j - 1) = (i == j ? 1.0 : 0.0) - u[static_cast<std::size_t>(j)] * u[static_cast<std::size_t>(i)] / u[0];
  }
  return Z;
}

// The families as R's gaussian(), binomial() and poisson(): 0, 1, 2.
double linv(int f, double e) {
  if (f == 1) return e < -30 ? DBL_EPSILON : e > 30 ? 1 - DBL_EPSILON : 1 / (1 + std::exp(-e));
  return f == 2 ? std::fmax(std::exp(e), DBL_EPSILON) : e;
}
double mueta(int f, double e) {
  if (f == 1) {
    const double o = 1 + std::exp(e);
    return e > 30 || e < -30 ? DBL_EPSILON : std::exp(e) / (o * o);
  }
  return f == 2 ? std::fmax(std::exp(e), DBL_EPSILON) : 1;
}
double var(int f, double m) { return f == 1 ? m * (1 - m) : f == 2 ? m : 1; }
double ylog(double y, double m) { return y > 0 ? y * std::log(y / m) : 0; }
double dres(int f, double y, double m, double w) {
  if (f == 1) return 2 * w * (ylog(y, m) + ylog(1 - y, 1 - m));
  if (f == 2) return 2 * (y > 0 ? w * (y * std::log(y / m) - (y - m)) : m * w);
  return w * (y - m) * (y - m);
}

struct Fit {
  std::vector<double> b, eta, mu, Fd;
  Mat Ai;
  double dev = 0, tau = 0;
};

// Penalised IRLS of y on X with weights w and penalty S, as .gampirls():
// false when X'WX + S is not positive definite or the deviance is not
// finite, or after 100 steps.
bool pirls(const Mat &X, const std::vector<double> &y, const std::vector<double> &w, int f, const Mat &S, Fit &r) {
  const int n = X.r, q = X.c;
  std::vector<double> mu(y), eta(static_cast<std::size_t>(n)), ww(static_cast<std::size_t>(n)), z(ww);
  for (int i = 0; i < n; ++i) {
    double &m = mu[static_cast<std::size_t>(i)];
    m = f == 1 ? (m + 0.5) / 2 : f == 2 ? m + 0.1 : m;
    eta[static_cast<std::size_t>(i)] = f == 1 ? std::log(m / (1 - m)) : f == 2 ? std::log(m) : m;
  }
  double old = HUGE_VAL;
  for (int it = 0; it < 100; ++it) {
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      const double d = mueta(f, eta[u]);
      ww[u] = w[u] * d * d / var(f, mu[u]);
      z[u] = eta[u] + (y[u] - mu[u]) / d;
    }
    Mat H(q, q), R;
    std::vector<double> rhs(static_cast<std::size_t>(q), 0.0);
    for (int a = 0; a < q; ++a) {
      for (int i = 0; i < n; ++i) rhs[static_cast<std::size_t>(a)] += X(i, a) * ww[static_cast<std::size_t>(i)] * z[static_cast<std::size_t>(i)];
      for (int c = 0; c <= a; ++c) {
        double s = 0;
        for (int i = 0; i < n; ++i) s += X(i, a) * X(i, c) * ww[static_cast<std::size_t>(i)];
        H(a, c) = H(c, a) = s;
      }
    }
    Mat HS = H;
    for (std::size_t k = 0; k < HS.v.size(); ++k) HS.v[k] += S.v[k];
    if (!svk::chol(HS, R)) return false;
    std::vector<double> b(rhs);
    for (int j = 0; j < q; ++j) {  // R' t = rhs
      double s = b[static_cast<std::size_t>(j)];
      for (int k = 0; k < j; ++k) s -= R(k, j) * b[static_cast<std::size_t>(k)];
      b[static_cast<std::size_t>(j)] = s / R(j, j);
    }
    for (int j = q - 1; j >= 0; --j) {  // R b = t
      double s = b[static_cast<std::size_t>(j)];
      for (int k = j + 1; k < q; ++k) s -= R(j, k) * b[static_cast<std::size_t>(k)];
      b[static_cast<std::size_t>(j)] = s / R(j, j);
    }
    double dev = 0, pen = 0;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      double e = 0;
      for (int a = 0; a < q; ++a) e += X(i, a) * b[static_cast<std::size_t>(a)];
      eta[u] = e;
      mu[u] = linv(f, e);
      dev += dres(f, y[u], mu[u], w[u]);
    }
    for (int a = 0; a < q; ++a) {
      kutil::intr(static_cast<double>(q));
      for (int c = 0; c < q; ++c) pen += b[static_cast<std::size_t>(a)] * S(a, c) * b[static_cast<std::size_t>(c)];
    }
    const double pd = dev + pen;
    if (!std::isfinite(pd)) return false;
    if (f == 0 || std::fabs(pd - old) <= 1e-10 * (std::fabs(pd) + 0.1)) {
      Mat Ri(q, q);  // R^-1, upper
      for (int c = 0; c < q; ++c) {
        for (int j = c; j >= 0; --j) {
          double s = j == c ? 1.0 : 0.0;
          for (int k = j + 1; k <= c; ++k) s -= R(j, k) * Ri(k, c);
          Ri(j, c) = s / R(j, j);
        }
      }
      r.Ai = svk::mult(Ri, Ri);  // (R'R)^-1 = R^-1 R^-T
      r.Fd.assign(static_cast<std::size_t>(q), 0.0);
      r.tau = 0;
      for (int a = 0; a < q; ++a) {
        double s = 0;
        for (int c = 0; c < q; ++c) s += r.Ai(a, c) * H(c, a);
        r.Fd[static_cast<std::size_t>(a)] = s;
        r.tau += s;
      }
      r.b = b;
      r.eta = eta;
      r.mu = mu;
      r.dev = dev;
      return true;
    }
    old = pd;
  }
  return false;
}

}  // namespace gamk

namespace gamk {

struct Pr {
  const Mat *X;
  const std::vector<double> *y, *w;
  std::vector<Mat> pen;  // the penalty of each column, nseg + 2 square
  int f = 0;
};

// The penalty matrix of the penalties lam.
Mat smat(const Pr &c, const double *lam) {
  const int q = c.X->c;
  Mat S(q, q);
  int o = 1;
  for (std::size_t j = 0; j < c.pen.size(); ++j) {
    const Mat &P = c.pen[j];
    for (int a = 0; a < P.r; ++a) {
      for (int b = 0; b < P.c; ++b) S(o + a, o + b) = lam[j] * P(a, b);
    }
    o += P.r;
  }
  return S;
}

// GCV at log penalties u (clamped to [-15, 15]); NaN when the fit fails
// or uses all the rows.
double gcvat(const Pr &c, const double *u) {
  const int p = static_cast<int>(c.pen.size()), n = c.X->r;
  std::vector<double> lam(static_cast<std::size_t>(p));
  for (int j = 0; j < p; ++j) lam[static_cast<std::size_t>(j)] = std::exp(std::fmin(std::fmax(u[j], -15.0), 15.0));
  Fit r;
  if (!pirls(*c.X, *c.y, *c.w, c.f, smat(c, lam.data()), r) || r.tau >= n) return std::nan("");
  return n * r.dev / ((n - r.tau) * (n - r.tau));
}

double obj(const double *u, double *g, void *ctx) {
  const Pr &c = *static_cast<const Pr *>(ctx);
  const int p = static_cast<int>(c.pen.size());
  std::vector<double> v(u, u + p);
  for (int k = 0; k < p; ++k) {
    const std::size_t s = static_cast<std::size_t>(k);
    v[s] = u[k] + 1e-3;
    const double fp = gcvat(c, v.data());
    v[s] = u[k] - 1e-3;
    const double fm = gcvat(c, v.data());
    v[s] = u[k];
    g[k] = std::isfinite(fp) && std::isfinite(fm) ? (fp - fm) / 2e-3 : 0;
  }
  return gcvat(c, u);
}

}  // namespace gamk

namespace gamk {

// The rows of z in the basis (1, B_1 Z_1, ..., B_p Z_p); false (err) for
// a value outside a column's range.
bool design(const Mat &z, const std::vector<double> &lo, const std::vector<double> &hi, int nseg, const Mat &Zs,
            Mat &X, std::string &err) {
  const int p = z.c, w = nseg + 2;
  X = Mat(z.r, 1 + p * w, 0.0);
  for (int i = 0; i < z.r; ++i) X(i, 0) = 1;
  for (int j = 0; j < p; ++j) {
    std::vector<double> v(z.v.begin() + static_cast<std::ptrdiff_t>(j) * z.r,
                          z.v.begin() + static_cast<std::ptrdiff_t>(j + 1) * z.r);
    for (double e : v) {
      if (e < lo[static_cast<std::size_t>(j)] || e > hi[static_cast<std::size_t>(j)]) {
        err = svk::msg("column %d of `newx` lies outside the range of `x`.", j + 1);
        return false;
      }
    }
    const Mat B = bsp(v, lo[static_cast<std::size_t>(j)], hi[static_cast<std::size_t>(j)], nseg);
    for (int i = 0; i < z.r; ++i) {
      for (int c = 0; c < w; ++c) {
        double s = 0;
        for (int k = 0; k < w + 1; ++k) s += B(i, k) * Zs(k, j * w + c);
        X(i, 1 + j * w + c) = s;
      }
    }
  }
  return true;
}

// Forecasts at z: the link (eta) and the response (pred).
bool fore(const Mat &z, const std::vector<double> &lo, const std::vector<double> &hi, int nseg, const Mat &Zs,
          const std::vector<double> &b, int f, Node &out, std::string &err) {
  Mat X;
  if (!design(z, lo, hi, nseg, Zs, X, err)) return false;
  std::vector<double> e(static_cast<std::size_t>(z.r), 0.0), m(e);
  for (int i = 0; i < z.r; ++i) {
    for (int a = 0; a < X.c; ++a) e[static_cast<std::size_t>(i)] += X(i, a) * b[static_cast<std::size_t>(a)];
    m[static_cast<std::size_t>(i)] = linv(f, e[static_cast<std::size_t>(i)]);
  }
  out.add("eta", svk::vec(e));
  out.add("pred", svk::vec(m));
  return true;
}

int fam(const std::string &s) { return s == "gaussian" ? 0 : s == "binomial" ? 1 : s == "poisson" ? 2 : -1; }

}  // namespace gamk

namespace svk {

// gamfit: x (n x p), y, fam, nseg (1..100), lambda NULL (by GCV) or 1 or
// p penalties >= 0, w NULL or n positive weights, newx; or mdl and newx.
bool k_gamfit(const Node &a, Node &out, std::string &err) {
  using namespace gamk;
  Mat x, z, Zs;
  std::vector<double> lo, hi, b;
  int nseg = 20;
  if (has(a, "mdl")) {
    const Node *m = nullptr;
    int p = 0;
    const int f = has(a, "mdl") ? fam(lrn2k::gstr(*a.at("mdl"), "fam", "")) : -1;
    if (!lrn2k::mread(a, "gamfit", m, p, err) || !geti(*m, "nseg", nseg, err, 1) || !getv(*m, "lo", lo, err) ||
        !getv(*m, "hi", hi, err) || !getm(*m, "Z", Zs, err) || !getv(*m, "coef", b, err) || !lrn2k::newx(a, p, z, err))
      return false;
    bool ok = f >= 0 && nseg <= 100 && static_cast<int>(lo.size()) == p && static_cast<int>(hi.size()) == p &&
              Zs.r == nseg + 3 && Zs.c == p * (nseg + 2) && static_cast<int>(b.size()) == 1 + p * (nseg + 2);
    for (int j = 0; ok && j < p; ++j) ok = lo[static_cast<std::size_t>(j)] < hi[static_cast<std::size_t>(j)];
    if (!ok) {
      err = "`mdl`: `fam`, `nseg`, `lo`, `hi`, `Z` and `coef` do not agree.";
      return false;
    }
    if (z.r == 0) {
      err = "`newx` must be a numeric matrix.";
      return false;
    }
    return fore(z, lo, hi, nseg, Zs, b, f, out, err);
  }
  std::vector<double> y, w;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err)) return false;
  const int n = x.r, p = x.c;
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  const int f = fam(lrn2k::gstr(a, "fam", "gaussian"));
  if (f < 0) {
    err = "`fam` must be \"gaussian\", \"binomial\" or \"poisson\".";
    return false;
  }
  for (double v : y) {
    if ((f == 1 && v != 0 && v != 1) || (f == 2 && (v < 0 || v != std::floor(v)))) {
      err = f == 1 ? "`y` must be 0 or 1." : "`y` must be counts, whole numbers from 0.";
      return false;
    }
  }
  if (!getv(a, "w", w, err, false, true)) return false;
  if (w.empty()) w.assign(static_cast<std::size_t>(n), 1.0);
  bool ok = static_cast<int>(w.size()) == n;
  for (double v : w) ok = ok && v > 0;
  if (!ok) {
    err = msg("`w` must be %d positive numbers.", n);
    return false;
  }
  if (has(a, "nseg") && !geti(a, "nseg", nseg, err, 1)) return false;
  if (nseg > 100) {
    err = "`nseg` must be one whole number from 1 to 100.";
    return false;
  }
  const int w2 = nseg + 2, q = 1 + p * w2;
  Pr c;
  c.y = &y;
  c.w = &w;
  c.f = f;
  Zs = Mat(nseg + 3, p * w2);
  Mat D2(nseg + 3, nseg + 3);  // D'D, D the second differences
  for (int r = 0; r + 2 < nseg + 3; ++r) {
    const double d[3] = {1, -2, 1};
    for (int s = 0; s < 3; ++s) {
      kutil::intr(static_cast<double>(3));
      for (int t = 0; t < 3; ++t) D2(r + s, r + t) += d[s] * d[t];
    }
  }
  for (int j = 0; j < p; ++j) {
    std::vector<double> v(x.v.begin() + static_cast<std::ptrdiff_t>(j) * n, x.v.begin() + static_cast<std::ptrdiff_t>(j + 1) * n);
    std::vector<double> u(v);
    std::sort(u.begin(), u.end());
    if (std::unique(u.begin(), u.end()) - u.begin() < 4) {
      err = msg("column `x%d` has fewer than four distinct values.", j + 1);
      return false;
    }
    lo.push_back(u.front());
    hi.push_back(*std::max_element(v.begin(), v.end()));
    const Mat B = bsp(v, lo.back(), hi.back(), nseg);
    std::vector<double> cs(static_cast<std::size_t>(nseg + 3), 0.0);
    for (int k = 0; k < nseg + 3; ++k) {
      for (int i = 0; i < n; ++i) cs[static_cast<std::size_t>(k)] += B(i, k);
    }
    const Mat Z = hz(cs);
    for (int k = 0; k < nseg + 3; ++k) {
      for (int t = 0; t < w2; ++t) Zs(k, j * w2 + t) = Z(k, t);
    }
    c.pen.push_back(tmul(Z, mul(D2, Z)));
  }
  Mat X;
  if (q >= n) {
    err = msg("`x` needs more rows than basis columns, %d.", q);
    return false;
  }
  if (!design(x, lo, hi, nseg, Zs, X, err)) return false;
  c.X = &X;
  std::vector<double> lam;
  if (has(a, "lambda")) {
    if (!getv(a, "lambda", lam, err)) return false;
    ok = lam.size() == 1 || static_cast<int>(lam.size()) == p;
    for (double v : lam) ok = ok && v >= 0;
    if (!ok) {
      err = msg("`lambda` must be 1 or %d numbers of at least 0.", p);
      return false;
    }
    const double l0 = lam[0];  // by value: resize() may move the storage
    lam.resize(static_cast<std::size_t>(p), l0);
  } else {
    std::vector<double> u(static_cast<std::size_t>(p), 0.0), wk(static_cast<std::size_t>(p) * p + 5 * p);
    double fv = 0;
    int it = 0;
    qn::min(p, u.data(), obj, &c, 100, 1e-8, &fv, &it, wk.data(), 1e4);
    for (double v : u) lam.push_back(std::exp(std::fmin(std::fmax(v, -15.0), 15.0)));
  }
  Fit r;
  if (!pirls(X, y, w, f, smat(c, lam.data()), r)) {
    err = "the penalised fit did not converge (separated outcomes?).";
    return false;
  }
  const double gcv = n * r.dev / ((n - r.tau) * (n - r.tau)), phi = f == 0 ? r.dev / (n - r.tau) : 1;
  Mat V = r.Ai;
  for (double &v : V.v) v *= phi;
  Mat P(w2, p * w2);
  for (int j = 0; j < p; ++j) {
    for (int s = 0; s < w2; ++s) {
      kutil::intr(static_cast<double>(w2));
      for (int t = 0; t < w2; ++t) P(s, j * w2 + t) = c.pen[static_cast<std::size_t>(j)](s, t);
    }
  }
  out.add("coef", vec(r.b));
  out.add("fitted", vec(r.mu));
  out.add("eta", vec(r.eta));
  out.add("Fd", vec(r.Fd));
  out.add("lambda", vec(lam));
  out.add("gcv", num(gcv));
  out.add("dev", num(r.dev));
  out.add("phi", num(phi));
  out.add("V", mnode(V));
  out.add("X", mnode(X));
  out.add("Z", mnode(Zs));
  out.add("pen", mnode(P));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  if (!lrn2k::newx(a, p, z, err)) return false;
  if (z.r > 0) {
    Node o2 = list();
    if (!fore(z, lo, hi, nseg, Zs, r.b, f, o2, err)) return false;
    out.add("pred", *o2.at("pred"));
  }
  Node m = lrn2k::mhead("gamfit", p, a);
  m.add("fam", str(lrn2k::gstr(a, "fam", "gaussian")));
  m.add("nseg", ival(nseg));
  m.add("lo", vec(lo));
  m.add("hi", vec(hi));
  m.add("Z", mnode(Zs));
  m.add("coef", vec(r.b));
  out.add("mdl", m);
  return true;
}

}  // namespace svk
