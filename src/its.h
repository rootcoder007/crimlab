// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// itsreg(): segmented regression of an interrupted series, shared by the
// R package (src/rk.cpp) and the command line (cli/jplc.inc). The callers
// check the arguments and keep the messages; this is the computation.
#ifndef CLAB_ITS_H
#define CLAB_ITS_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "crimlab.h"
#include "kutil.h"

namespace its {

using Mat = std::vector<double>;  // column-major

// sum() of R: a long double sum.
inline double rsum(const std::vector<double>& x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// Least squares by Householder QR of the n x k matrix a (column-major)
// with rows scaled by sw (empty: 1). Q is n x k, ri the inverse of R
// (k x k, column-major, upper). bad: the first column whose remaining
// norm falls below 1e-7 of its own (as the rank of R's qr() is found),
// -1 when none.
struct Qr {
  int n = 0, k = 0, bad = -1;
  Mat q, ri;
  // Q'z, then R^-1 of it
  std::vector<double> coef(const std::vector<double>& z) const {
    std::vector<double> t(static_cast<std::size_t>(k), 0.0), b(static_cast<std::size_t>(k), 0.0);
    for (int j = 0; j < k; ++j) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += q[static_cast<std::size_t>(i + n * j)] * z[static_cast<std::size_t>(i)];
      t[static_cast<std::size_t>(j)] = s;
    }
    for (int i = 0; i < k; ++i) {
      double s = 0;
      for (int j = i; j < k; ++j) s += ri[static_cast<std::size_t>(i + k * j)] * t[static_cast<std::size_t>(j)];
      b[static_cast<std::size_t>(i)] = s;
    }
    return b;
  }
  // (R'R)^-1 = ri ri'
  Mat cov() const {
    Mat v(static_cast<std::size_t>(k * k), 0.0);
    for (int i = 0; i < k; ++i) {
      kutil::intr(static_cast<double>(k));
      for (int j = 0; j < k; ++j) {
        double s = 0;
        for (int l = std::max(i, j); l < k; ++l) s += ri[static_cast<std::size_t>(i + k * l)] * ri[static_cast<std::size_t>(j + k * l)];
        v[static_cast<std::size_t>(i + k * j)] = s;
      }
    }
    return v;
  }
};

inline Qr qr(const Mat& a0, int n, int k, const std::vector<double>& sw = {}) {
  Qr f;
  f.n = n;
  f.k = k;
  Mat a = a0;
  if (!sw.empty()) {
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < n; ++i) a[static_cast<std::size_t>(i + n * j)] *= sw[static_cast<std::size_t>(i)];
    }
  }
  std::vector<double> nrm0(static_cast<std::size_t>(k));
  for (int j = 0; j < k; ++j) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += a[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * j)];
    nrm0[static_cast<std::size_t>(j)] = std::sqrt(s);
  }
  Mat v(static_cast<std::size_t>(n * k), 0.0);  // the Householder vectors
  std::vector<double> beta(static_cast<std::size_t>(k), 0.0);
  Mat r(static_cast<std::size_t>(k * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) {
    double s = 0;
    for (int i = j; i < n; ++i) s += a[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * j)];
    const double nr = std::sqrt(s);
    if (f.bad < 0 && !(nr > 1e-7 * nrm0[static_cast<std::size_t>(j)])) f.bad = j;
    const double x0 = a[static_cast<std::size_t>(j + n * j)];
    const double al = x0 >= 0 ? -nr : nr;
    double vn = 0;
    for (int i = j; i < n; ++i) {
      const double e = i == j ? x0 - al : a[static_cast<std::size_t>(i + n * j)];
      v[static_cast<std::size_t>(i + n * j)] = e;
      vn += e * e;
    }
    beta[static_cast<std::size_t>(j)] = vn > 0 ? 2 / vn : 0;
    for (int l = j; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * l)];
      d *= beta[static_cast<std::size_t>(j)];
      for (int i = j; i < n; ++i) a[static_cast<std::size_t>(i + n * l)] -= d * v[static_cast<std::size_t>(i + n * j)];
    }
    for (int l = j; l < k; ++l) r[static_cast<std::size_t>(j + k * l)] = a[static_cast<std::size_t>(j + n * l)];
  }
  if (k > n && f.bad < 0) f.bad = n;
  // thin Q: the reflections applied to the first k columns of I
  f.q.assign(static_cast<std::size_t>(n * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) f.q[static_cast<std::size_t>(j + n * j)] = 1;
  for (int j = std::min(k, n) - 1; j >= 0; --j) {
    for (int l = 0; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[static_cast<std::size_t>(i + n * j)] * f.q[static_cast<std::size_t>(i + n * l)];
      d *= beta[static_cast<std::size_t>(j)];
      for (int i = j; i < n; ++i) f.q[static_cast<std::size_t>(i + n * l)] -= d * v[static_cast<std::size_t>(i + n * j)];
    }
  }
  f.ri.assign(static_cast<std::size_t>(k * k), 0.0);
  for (int c0 = 0; c0 < k; ++c0) {
    for (int i = c0; i >= 0; --i) {
      double s = i == c0 ? 1.0 : 0.0;
      for (int l = i + 1; l <= c0; ++l) s -= r[static_cast<std::size_t>(i + k * l)] * f.ri[static_cast<std::size_t>(l + k * c0)];
      f.ri[static_cast<std::size_t>(i + k * c0)] = s / r[static_cast<std::size_t>(i + k * i)];
    }
  }
  return f;
}

inline double at2(const Mat& m, int nr, int i, int j) {
  return m[static_cast<std::size_t>(i + nr * j)];
}

struct Its {
  std::vector<double> y, t, at, ctl, off;
  bool hasctl = false;
};

struct Itx {
  Mat x;
  int nr = 0, k = 0;
  std::vector<std::string> nm;
  std::vector<int> lev, slp;
};

struct Fit {
  std::vector<double> b, r;
  Mat v;
  double lag = NAN, rho = NAN, disp = NAN, df = 0;
  bool conv = true;
};

// .itlag()
inline double itlag(const std::vector<double>& h) {
  const std::size_t n = h.size();
  const int q = static_cast<int>(std::floor(4 * std::pow(static_cast<double>(n) / 100, 2.0 / 9)));
  std::vector<double> sg(static_cast<std::size_t>(q + 1));
  for (int j = 0; j <= q; ++j) {
    double s = 0;
    for (std::size_t i = 0; i + static_cast<std::size_t>(j) < n; ++i) s += h[i] * h[i + static_cast<std::size_t>(j)];
    sg[static_cast<std::size_t>(j)] = s / static_cast<double>(n);
  }
  double s0 = sg[0], s1 = 0, a = 0;
  for (int j = 1; j <= q; ++j) a += sg[static_cast<std::size_t>(j)];
  s0 = sg[0] + 2 * a;
  for (int j = 1; j <= q; ++j) s1 += j * sg[static_cast<std::size_t>(j)];
  s1 *= 2;
  const double l =
      std::floor(1.1447 * std::pow(std::pow(s1 / s0, 2), 1.0 / 3) * std::pow(static_cast<double>(n), 1.0 / 3));
  return std::isfinite(l) ? std::min(l, static_cast<double>(n) - 1) : 0;
}

// .itnw(): the Newey-West variance from the fit f, scaled residuals e and
// residuals u (for the lag rule), n periods.
inline Mat itnw(const Qr& f, const Itx& X, const std::vector<double>& e, const std::vector<double>& u, double& lag,
                std::size_t n) {
  const int k = X.k, nr = X.nr;
  Mat s(static_cast<std::size_t>(nr * k));
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < nr; ++i)
      s[static_cast<std::size_t>(i + nr * j)] = f.q[static_cast<std::size_t>(i + nr * j)] * e[static_cast<std::size_t>(i)];
  }
  std::vector<double> hx(static_cast<std::size_t>(nr), 0.0);
  for (int i = 0; i < nr; ++i) {
    double a = 0;
    for (int j = 0; j < k; ++j) {
      if (X.nm[static_cast<std::size_t>(j)] != "(const)") a += at2(X.x, nr, i, j);
    }
    hx[static_cast<std::size_t>(i)] = a * u[static_cast<std::size_t>(i)];
  }
  const int pn = static_cast<int>(n);
  if (nr > pn) {
    Mat s2(static_cast<std::size_t>(pn * k));
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < pn; ++i) {
        s2[static_cast<std::size_t>(i + pn * j)] = s[static_cast<std::size_t>(i + nr * j)] + s[static_cast<std::size_t>(i + pn + nr * j)];
      }
    }
    s = s2;
    for (int i = 0; i < pn; ++i) hx[static_cast<std::size_t>(i)] += hx[static_cast<std::size_t>(i + pn)];
    hx.resize(static_cast<std::size_t>(pn));
  }
  if (std::isnan(lag)) lag = itlag(hx);
  Mat m(static_cast<std::size_t>(k * k), 0.0);
  for (int a = 0; a < k; ++a) {
    kutil::intr(static_cast<double>(k));
    for (int b = 0; b < k; ++b) {
      double z = 0;
      for (int i = 0; i < pn; ++i) z += at2(s, pn, i, a) * at2(s, pn, i, b);
      m[static_cast<std::size_t>(a + k * b)] = z;
    }
  }
  for (int l = 1; l <= static_cast<int>(lag); ++l) {
    const double w = 1 - l / (lag + 1);
    for (int a = 0; a < k; ++a) {
      kutil::intr(static_cast<double>(k));
      for (int b = 0; b < k; ++b) {
        double g = 0, gt = 0;
        for (int i = l; i < pn; ++i) {
          g += at2(s, pn, i, a) * at2(s, pn, i - l, b);
          gt += at2(s, pn, i, b) * at2(s, pn, i - l, a);
        }
        m[static_cast<std::size_t>(a + k * b)] += w * (g + gt);
      }
    }
  }
  Mat v(static_cast<std::size_t>(k * k), 0.0);
  const double fac = static_cast<double>(nr) / static_cast<double>(nr - k);
  for (int a = 0; a < k; ++a) {
    kutil::intr(static_cast<double>(k));
    for (int b = 0; b < k; ++b) {
      double z = 0;
      for (int p = 0; p < k; ++p) {
        kutil::intr(static_cast<double>(k));
        for (int q = 0; q < k; ++q) z += at2(f.ri, k, a, p) * at2(m, k, p, q) * at2(f.ri, k, b, q);
      }
      v[static_cast<std::size_t>(a + k * b)] = z * fac;
    }
  }
  return v;
}

inline std::vector<double> xb(const Itx& X, const std::vector<double>& b) {
  std::vector<double> r(static_cast<std::size_t>(X.nr), 0.0);
  for (int j = 0; j < X.k; ++j) {
    for (int i = 0; i < X.nr; ++i) r[static_cast<std::size_t>(i)] += at2(X.x, X.nr, i, j) * b[static_cast<std::size_t>(j)];
  }
  return r;
}

inline Fit itols(const Itx& X, const Its& d, double lag) {
  Fit F;
  std::vector<double> yy = d.y;
  yy.insert(yy.end(), d.ctl.begin(), d.ctl.end());
  const Qr f = qr(X.x, X.nr, X.k);
  F.b = f.coef(yy);
  const std::vector<double> fv = xb(X, F.b);
  double ss = 0, sy = 0;
  F.r.resize(yy.size());
  for (std::size_t i = 0; i < yy.size(); ++i) {
    F.r[i] = yy[i] - fv[i];
    ss += F.r[i] * F.r[i];
    sy += yy[i] * yy[i];
  }
  // an exact fit leaves rounding error only: no variance to estimate
  if (ss <= 1e-20 * sy) {
    for (double& v : F.r) v = 0;
    ss = 0;
  }
  F.lag = lag;
  F.v = itnw(f, X, F.r, F.r, F.lag, d.t.size());
  F.df = X.nr - X.k;
  F.disp = ss / F.df;
  return F;
}

// .itpw(): false when the autocorrelation of the residuals reaches 1;
// F.conv false when the iterations did not converge.
inline bool itpw(const Itx& X, const Its& d, Fit& F) {
  const int n = X.nr, k = X.k;
  const std::vector<double>& y = d.y;
  std::vector<double> b = qr(X.x, n, k).coef(y);
  double rho = 0;
  bool conv = false;
  Mat xs(X.x.size());
  std::vector<double> ys(static_cast<std::size_t>(n));
  Qr f;
  for (int it = 0; it < 200; ++it) {
    const std::vector<double> fv = xb(X, b);
    double num = 0, den = 0, su = 0, sy = 0;
    for (int i = 0; i < n; ++i) {
      const double u = y[static_cast<std::size_t>(i)] - fv[static_cast<std::size_t>(i)];
      su += u * u;
      sy += y[static_cast<std::size_t>(i)] * y[static_cast<std::size_t>(i)];
    }
    for (int i = 1; i < n; ++i) {
      const double u1 = y[static_cast<std::size_t>(i)] - fv[static_cast<std::size_t>(i)];
      const double u0 = y[static_cast<std::size_t>(i - 1)] - fv[static_cast<std::size_t>(i - 1)];
      num += u1 * u0;
      den += u0 * u0;
    }
    // an exact fit (as in itols): rounding residuals have no
    // autocorrelation to estimate
    const double nw = den > 0 && su > 1e-20 * sy ? num / den : 0;
    if (std::fabs(nw) >= 1) {
      return false;
    }
    conv = std::fabs(nw - rho) < 1e-10;
    rho = nw;
    const double c1 = std::sqrt(1 - rho * rho);
    for (int j = 0; j < k; ++j) {
      xs[static_cast<std::size_t>(n * j)] = c1 * at2(X.x, n, 0, j);
      for (int i = 1; i < n; ++i) xs[static_cast<std::size_t>(i + n * j)] = at2(X.x, n, i, j) - rho * at2(X.x, n, i - 1, j);
    }
    ys[0] = c1 * y[0];
    for (int i = 1; i < n; ++i) ys[static_cast<std::size_t>(i)] = y[static_cast<std::size_t>(i)] - rho * y[static_cast<std::size_t>(i - 1)];
    f = qr(xs, n, k);
    b = f.coef(ys);
    if (conv) break;
  }
  F.r.assign(static_cast<std::size_t>(n), 0.0);
  double ss = 0;
  for (int i = 0; i < n; ++i) {
    double a = 0;
    for (int j = 0; j < k; ++j) a += at2(xs, n, i, j) * b[static_cast<std::size_t>(j)];
    F.r[static_cast<std::size_t>(i)] = ys[static_cast<std::size_t>(i)] - a;
    ss += F.r[static_cast<std::size_t>(i)] * F.r[static_cast<std::size_t>(i)];
  }
  F.df = n - k;
  const double s2 = ss / F.df;
  F.b = b;
  F.v = f.cov();
  for (double& v : F.v) v *= s2;
  F.lag = NAN;
  F.rho = rho;
  F.disp = s2;
  F.conv = conv;
  return true;
}

// .itpois(): F.conv false when the fit did not converge.
inline Fit itpois(const Itx& X, const Its& d, double lag, bool quasi) {
  Fit F;
  std::vector<double> y = d.y;
  y.insert(y.end(), d.ctl.begin(), d.ctl.end());
  const std::size_t n = y.size();
  std::vector<double> mu(n), z(n), sw(n);
  for (std::size_t i = 0; i < n; ++i) mu[i] = y[i] + 0.1;
  double dev = INFINITY;
  bool conv = false;
  for (int it = 0; it < 100; ++it) {
    for (std::size_t i = 0; i < n; ++i) {
      z[i] = std::log(mu[i]) - d.off[i] + (y[i] - mu[i]) / mu[i];
      sw[i] = std::sqrt(mu[i]);
    }
    std::vector<double> zw(n);
    for (std::size_t i = 0; i < n; ++i) zw[i] = z[i] * sw[i];
    const Qr f = qr(X.x, X.nr, X.k, sw);
    const std::vector<double> b = f.coef(zw);
    const std::vector<double> e = xb(X, b);
    double nw = 0;
    for (std::size_t i = 0; i < n; ++i) {
      mu[i] = std::exp(d.off[i] + e[i]);
      nw += 2 * ((y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0) - (y[i] - mu[i]));
    }
    // or a change below the rounding of a deviance summed from counts as
    // large as y: near 0 the relative rule cannot be met (.itpois())
    conv = std::fabs(nw - dev) / (std::fabs(nw) + 0.1) < 1e-10 ||
           std::fabs(nw - dev) <= 8 * std::numeric_limits<double>::epsilon() * rsum(y);
    dev = nw;
    if (conv) break;
  }
  for (std::size_t i = 0; i < n; ++i) sw[i] = std::sqrt(mu[i]);
  const Qr f = qr(X.x, X.nr, X.k, sw);
  std::vector<double> zw(n), pr(n), u(n);
  for (std::size_t i = 0; i < n; ++i) {
    zw[i] = sw[i] * (std::log(mu[i]) - d.off[i]);
    pr[i] = (y[i] - mu[i]) / sw[i];
    u[i] = y[i] - mu[i];
  }
  F.b = f.coef(zw);
  F.r = pr;
  F.df = X.nr - X.k;
  double phi = 0;
  for (double v : pr) phi += v * v;
  phi /= F.df;
  F.disp = phi;
  F.conv = conv;
  if (quasi) {
    F.v = f.cov();
    for (double& v : F.v) v *= phi;
    F.lag = NAN;
    return F;
  }
  F.lag = lag;
  F.v = itnw(f, X, pr, u, F.lag, d.t.size());
  return F;
}


// .itseas(): season dummies from the 0-based codes of the levels lev
// (none when code is empty), then harm sine and cosine pairs of period per.
inline void seas(const std::vector<double>& t, const std::vector<int>& code, const std::vector<std::string>& lev,
                 int harm, double per, std::vector<std::vector<double>>& sc, std::vector<std::string>& sn) {
  const std::size_t n = t.size();
  if (!code.empty()) {
    for (std::size_t l = 1; l < lev.size(); ++l) {
      std::vector<double> z(n);
      for (std::size_t i = 0; i < n; ++i) z[i] = code[i] == static_cast<int>(l) ? 1 : 0;
      sc.push_back(z);
      sn.push_back("seas:" + lev[l]);
    }
  }
  for (int h = 1; h <= harm; ++h) {
    std::vector<double> s1(n), c1(n);
    for (std::size_t i = 0; i < n; ++i) {
      s1[i] = std::sin(2 * 3.14159265358979323846 * h * t[i] / per);
      c1[i] = std::cos(2 * 3.14159265358979323846 * h * t[i] / per);
    }
    sc.push_back(s1);
    sc.push_back(c1);
    sn.push_back("sin" + std::to_string(h));
    sn.push_back("cos" + std::to_string(h));
  }
}

// .itx(): the design, the series terms then the seasonal columns sc
// (names sn); the first aliased column (as qr() finds the rank), -1 when
// none.
inline int itx(const Its& d, std::vector<std::vector<double>> sc, const std::vector<std::string>& sn, Itx& X) {
  const std::size_t n = d.t.size(), m = d.at.size();
  std::vector<std::vector<double>> col;
  col.emplace_back(n, 1.0);
  col.push_back(d.t);
  X.nm = {"(const)", "trend"};
  for (std::size_t j = 0; j < m; ++j) {
    std::vector<double> lv(n), sl(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double p = d.t[i] > d.at[j] ? 1 : 0;
      lv[i] = p;
      sl[i] = (d.t[i] - d.at[j]) * p;
    }
    col.push_back(lv);
    col.push_back(sl);
    const std::string sf = m > 1 ? std::to_string(j + 1) : "";
    X.nm.push_back("level" + sf);
    X.nm.push_back("slope" + sf);
  }
  const int nb = static_cast<int>(col.size());
  for (int j = 0; j < static_cast<int>(m); ++j) {
    X.lev.push_back(2 + 2 * j);
    X.slp.push_back(3 + 2 * j);
  }
  if (d.hasctl) {
    std::vector<std::vector<double>> c2;
    for (const auto& v : col) {
      std::vector<double> w = v;
      w.insert(w.end(), v.begin(), v.end());
      c2.push_back(w);
    }
    for (int j = 0; j < nb; ++j) {
      std::vector<double> w(2 * n, 0.0);
      for (std::size_t i = 0; i < n; ++i) w[i] = col[static_cast<std::size_t>(j)][i];
      c2.push_back(w);
      X.nm.push_back(j == 0 ? "grp" : "grp:" + X.nm[static_cast<std::size_t>(j)]);
    }
    col = c2;
    for (auto& v : sc) {
      const auto w = v;  // a range of v inserted into v is undefined
      v.insert(v.end(), w.begin(), w.end());
    }
    for (int& l : X.lev) l += nb;
    for (int& l : X.slp) l += nb;
  }
  for (std::size_t j = 0; j < sc.size(); ++j) {
    col.push_back(sc[j]);
    X.nm.push_back(sn[j]);
  }
  X.nr = static_cast<int>(col[0].size());
  X.k = static_cast<int>(col.size());
  X.x.clear();
  for (const auto& v : col) X.x.insert(X.x.end(), v.begin(), v.end());
  const Qr f = qr(X.x, X.nr, X.k);
  return f.bad < 0 ? -1 : std::min(f.bad, X.k - 1);
}

// The coefficients, the effects (.iteff()), the fitted and counterfactual
// series (.itfit()) and the residual checks (.itchk()) of the fit F;
// mthd 0 to 3 for "ols", "pw", "poisson" and "quasi"; kk the horizons
// (null: 1 and the time from each interruption to the last period).
struct Res {
  std::vector<double> se, st, p, lo, hi;
  std::vector<double> ef[7];  // at, k, est, se, lo, hi, p
  std::vector<double> fv[6];  // fit, lo, hi, cf, cflo, cfhi
  double ck[4];               // dw, lb, df, p
  std::vector<double> ac;
};

inline Res post(const Its& d, const Itx& X, const Fit& F, int mthd, double lv, const std::vector<double>* kk) {
  Res o;
  const std::size_t n = d.t.size();
  const bool cnt = mthd >= 2;
  const double a2 = 1 - (1 - lv) / 2;
  const double q = mthd == 2 ? clab_qnorm(a2) : clab_qt(a2, F.df, 1);
  auto pv = [&](double z) {
    if (std::isnan(z)) return static_cast<double>(NAN);
    return mthd == 2 ? 2 * clab_pnorm(-std::fabs(z)) : 2 * clab_pt(-std::fabs(z), F.df, 1);
  };
  const int k = X.k;
  for (int j = 0; j < k; ++j) {
    const std::size_t u = static_cast<std::size_t>(j);
    const double se = std::sqrt(std::max(at2(F.v, k, j, j), 0.0));
    const double st = se > 0 ? F.b[u] / se : NAN;
    o.se.push_back(se);
    o.st.push_back(st);
    o.p.push_back(pv(st));
    o.lo.push_back(F.b[u] - q * se);
    o.hi.push_back(F.b[u] + q * se);
  }
  for (std::size_t j = 0; j < d.at.size(); ++j) {
    std::vector<double> hz;
    if (kk) {
      hz = *kk;
    } else {
      hz = {1};
      if (d.t.back() - d.at[j] != 1) hz.push_back(d.t.back() - d.at[j]);
    }
    const int il = X.lev[j], is = X.slp[j];
    for (double h : hz) {
      const double est = F.b[static_cast<std::size_t>(il)] + h * F.b[static_cast<std::size_t>(is)];
      const double s =
          std::sqrt(std::max(at2(F.v, k, il, il) + 2 * h * at2(F.v, k, il, is) + h * h * at2(F.v, k, is, is), 0.0));
      o.ef[0].push_back(d.at[j]);
      o.ef[1].push_back(h);
      o.ef[2].push_back(cnt ? std::exp(est) : est);
      o.ef[3].push_back(s);
      o.ef[4].push_back(cnt ? std::exp(est - q * s) : est - q * s);
      o.ef[5].push_back(cnt ? std::exp(est + q * s) : est + q * s);
      o.ef[6].push_back(pv(s > 0 ? est / s : NAN));
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    for (int w = 0; w < 2; ++w) {
      std::vector<double> xr(static_cast<std::size_t>(k));
      for (int j = 0; j < k; ++j) xr[static_cast<std::size_t>(j)] = at2(X.x, X.nr, static_cast<int>(i), j);
      if (w == 1) {
        // without the interruptions: the series' own terms with a control
        for (int l : X.lev) xr[static_cast<std::size_t>(l)] = 0;
        for (int l : X.slp) xr[static_cast<std::size_t>(l)] = 0;
      }
      double e = 0, s = 0;
      for (int j = 0; j < k; ++j) e += xr[static_cast<std::size_t>(j)] * F.b[static_cast<std::size_t>(j)];
      for (int a = 0; a < k; ++a) {
        double r = 0;
        for (int b = 0; b < k; ++b) r += xr[static_cast<std::size_t>(b)] * at2(F.v, k, b, a);
        s += r * xr[static_cast<std::size_t>(a)];
      }
      s = std::sqrt(std::max(s, 0.0));
      double v3[3] = {e, e - q * s, e + q * s};
      for (int m = 0; m < 3; ++m) {
        if (cnt) v3[m] = std::exp(v3[m] + d.off[i]);
        o.fv[3 * w + m].push_back(v3[m]);
      }
    }
  }
  // the residual checks, on the series' own residuals
  const std::vector<double> r(F.r.begin(), F.r.begin() + static_cast<std::ptrdiff_t>(n));
  const int h = std::max(1, std::min(10, static_cast<int>(n) / 5));
  double ss = 0;
  for (double v : r) ss += v * v;
  o.ck[0] = o.ck[1] = o.ck[3] = NAN;
  o.ck[2] = h;
  o.ac.assign(static_cast<std::size_t>(h), NAN);
  if (ss > 0) {
    double mr = 0;
    for (double v : r) mr += v;
    mr /= static_cast<double>(n);
    std::vector<double> e(n);
    double se2 = 0;
    for (std::size_t i = 0; i < n; ++i) {
      e[i] = r[i] - mr;
      se2 += e[i] * e[i];
    }
    double lb = 0, dw = 0;
    for (int l = 1; l <= h; ++l) {
      double s = 0;
      for (std::size_t i = static_cast<std::size_t>(l); i < n; ++i) s += e[i] * e[i - static_cast<std::size_t>(l)];
      o.ac[static_cast<std::size_t>(l - 1)] = s / se2;
      lb += o.ac[static_cast<std::size_t>(l - 1)] * o.ac[static_cast<std::size_t>(l - 1)] / (static_cast<double>(n) - l);
    }
    lb *= static_cast<double>(n) * (static_cast<double>(n) + 2);
    for (std::size_t i = 1; i < n; ++i) dw += (r[i] - r[i - 1]) * (r[i] - r[i - 1]);
    o.ck[0] = dw / ss;
    o.ck[1] = lb;
    o.ck[3] = clab_pchisq(lb, h, 0);
  }
  return o;
}

}  // namespace its

#endif
