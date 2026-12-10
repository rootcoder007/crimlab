// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cntmix() (R/cntmix.R), counts with a random intercept per cluster by the
// Laplace approximation, and the two OTIS analyses built on it, cxvol()
// and cxdml() (R/cxvol.R), for clab_jrun(), with the checks of R in its
// words. The steps are R's: the Poisson start of glm.fit() (iteratively
// reweighted least squares), optim(method = "BFGS") (R's vmmin() with its
// central-difference gradient, ndeps 1e-3, reltol 1e-12, maxit 1000) and
// optimHess() (the same differences of that gradient). A start that
// differs from R's in its last bits takes BFGS along a path that differs
// as little, so results agree with R to the stopping rule of the
// optimiser, not to the last digit (cli/tol.tsv). Included after
// jcba.inc, jlearn.inc and jaexp.inc (cbatt(), dmlx(), Rmt).

namespace cm {

using Fn = std::function<double(const double *)>;

// optim()'s central-difference gradient (ndeps 1e-3).
inline bool numgr(std::size_t n, std::vector<double> &p, const Fn &fn, std::vector<double> &g) {
  for (std::size_t i = 0; i < n; ++i) {
    const double e = 1e-3, p0 = p[i];
    p[i] = p0 + e;
    const double v1 = fn(p.data());
    p[i] = p0 - e;
    const double v2 = fn(p.data());
    g[i] = (v1 - v2) / (2 * e);
    p[i] = p0;
    if (!std::isfinite(g[i])) return false;
  }
  return true;
}

// vmmin() of R (src/appl/optim.c), abstol -Inf. fail: 1 when maxit ran
// out (optim()'s convergence 1).
inline bool vmmin(std::size_t n, std::vector<double> &b, const Fn &fn, double reltol, int maxit, double &fmin,
                  int &fail) {
  const double stepredn = 0.2, acctol = 0.0001, reltest = 10.0;
  std::vector<double> g(n), t(n), X(n), c(n);
  std::vector<std::vector<double>> B(n, std::vector<double>(n));
  double f = fn(b.data());
  if (!std::isfinite(f)) return false;
  double Fmin = f;
  int gradcount = 1, iter = 0;
  std::size_t count = 0;
  if (!numgr(n, b, fn, g)) return false;
  ++iter;
  int ilast = gradcount;
  do {
    if (ilast == gradcount) {
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) B[i][j] = 0.0;
        B[i][i] = 1.0;
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      X[i] = b[i];
      c[i] = g[i];
    }
    double gradproj = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      double s = 0.0;
      for (std::size_t j = 0; j <= i; ++j) s -= B[i][j] * g[j];
      for (std::size_t j = i + 1; j < n; ++j) s -= B[j][i] * g[j];
      t[i] = s;
      gradproj += s * g[i];
    }
    if (gradproj < 0.0) {
      double steplength = 1.0;
      bool accpoint = false;
      do {
        count = 0;
        for (std::size_t i = 0; i < n; ++i) {
          b[i] = X[i] + steplength * t[i];
          if (reltest + X[i] == reltest + b[i]) ++count;
        }
        if (count < n) {
          f = fn(b.data());
          accpoint = std::isfinite(f) && (f <= Fmin + gradproj * steplength * acctol);
          if (!accpoint) steplength *= stepredn;
        }
      } while (!(count == n || accpoint));
      const bool enough = (f > -HUGE_VAL) && std::fabs(f - Fmin) > reltol * (std::fabs(Fmin) + reltol);
      if (!enough) {
        count = n;
        Fmin = f;
      }
      if (count < n) {
        Fmin = f;
        if (!numgr(n, b, fn, g)) return false;
        ++gradcount;
        ++iter;
        double D1 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          t[i] = steplength * t[i];
          c[i] = g[i] - c[i];
          D1 += t[i] * c[i];
        }
        if (D1 > 0) {
          double D2 = 0.0;
          for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j <= i; ++j) s += B[i][j] * c[j];
            for (std::size_t j = i + 1; j < n; ++j) s += B[j][i] * c[j];
            X[i] = s;
            D2 += s * c[i];
          }
          D2 = 1.0 + D2 / D1;
          for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j <= i; ++j) B[i][j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1;
          }
        } else {
          ilast = gradcount;
        }
      } else if (ilast < gradcount) {
        count = 0;
        ilast = gradcount;
      }
    } else {
      count = 0;
      if (ilast == gradcount) count = n;
      else ilast = gradcount;
    }
    if (iter >= maxit) break;
    if (gradcount - ilast > 2 * sat<int>(n)) ilast = gradcount;
  } while (count != n || ilast != gradcount);
  fmin = Fmin;
  fail = iter < maxit ? 0 : 1;
  return true;
}

// optimHess() without a gradient: differences of numgr(), symmetrised.
inline bool ohess(std::size_t n, std::vector<double> p, const Fn &fn, std::vector<double> &h) {
  std::vector<double> d1(n), d2(n);
  h.assign(n * n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const double eps = 1e-3;
    p[i] = p[i] + eps;
    if (!numgr(n, p, fn, d1)) return false;
    p[i] = p[i] - 2 * eps;
    if (!numgr(n, p, fn, d2)) return false;
    for (std::size_t j = 0; j < n; ++j) h[i * n + j] = (d1[j] - d2[j]) / (2 * eps);
    p[i] = p[i] + eps;
  }
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      const double s = 0.5 * (h[i * n + j] + h[j * n + i]);
      h[i * n + j] = h[j * n + i] = s;
    }
  }
  return true;
}

// solve(a): the inverse of the n x n matrix a by Gaussian elimination with
// partial pivoting; false where solve() stops (a singular matrix, or a
// reciprocal condition number in the 1-norm below the double epsilon).
inline bool inv(std::size_t n, std::vector<double> a, std::vector<double> &r) {
  double an = 0;
  for (std::size_t j = 0; j < n; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += std::fabs(a[i * n + j]);
    an = std::max(an, s);
  }
  r.assign(n * n, 0);
  for (std::size_t i = 0; i < n; ++i) r[i * n + i] = 1;
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t pv = k;
    for (std::size_t i = k + 1; i < n; ++i) {
      if (std::fabs(a[i * n + k]) > std::fabs(a[pv * n + k])) pv = i;
    }
    if (!(a[pv * n + k] != 0) || !std::isfinite(a[pv * n + k])) return false;
    if (pv != k) {
      for (std::size_t j = 0; j < n; ++j) {
        std::swap(a[k * n + j], a[pv * n + j]);
        std::swap(r[k * n + j], r[pv * n + j]);
      }
    }
    const double d = a[k * n + k];
    for (std::size_t i = 0; i < n; ++i) {
      if (i == k) continue;
      const double f = a[i * n + k] / d;
      if (f == 0) continue;
      for (std::size_t j = 0; j < n; ++j) {
        a[i * n + j] -= f * a[k * n + j];
        r[i * n + j] -= f * r[k * n + j];
      }
    }
    for (std::size_t j = 0; j < n; ++j) {
      a[k * n + j] /= d;
      r[k * n + j] /= d;
    }
  }
  double rn = 0;
  for (std::size_t j = 0; j < n; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += std::fabs(r[i * n + j]);
    rn = std::max(rn, s);
  }
  return std::isfinite(rn) && 1 / (an * rn) >= std::numeric_limits<double>::epsilon();
}

// The rank and pivot of R's qr() (LINPACK dqrdc2, tolerance 1e-7) of the
// n x p matrix x (column-major): the columns kept, in their order.
inline std::vector<std::size_t> qrkeep(std::vector<double> x, std::size_t n, std::size_t p, double tol = 1e-7) {
  auto nrm = [&](std::size_t j, std::size_t from) {
    double s = 0.0, scale = 0.0;
    for (std::size_t i = from; i < n; ++i) scale = std::max(scale, std::fabs(x[j * n + i]));
    if (scale == 0.0) return 0.0;
    for (std::size_t i = from; i < n; ++i) {
      const double t = x[j * n + i] / scale;
      s += t * t;
    }
    return scale * std::sqrt(s);
  };
  std::vector<double> qraux(p), work(p);
  std::vector<std::size_t> piv(p);
  for (std::size_t j = 0; j < p; ++j) {
    piv[j] = j;
    qraux[j] = nrm(j, 0);
    work[j] = qraux[j] == 0.0 ? 1.0 : qraux[j];
  }
  std::size_t k = p + 1;
  const std::size_t lup = std::min(n, p);
  for (std::size_t l = 0; l < lup; ++l) {
    while (l + 1 < k && qraux[l] < work[l] * tol) {
      const double qa = qraux[l], wk = work[l];
      const std::size_t pv = piv[l];
      std::vector<double> col(x.begin() + static_cast<std::ptrdiff_t>(l * n),
                              x.begin() + static_cast<std::ptrdiff_t>((l + 1) * n));
      for (std::size_t j = l; j + 1 < p; ++j) {
        std::copy(x.begin() + static_cast<std::ptrdiff_t>((j + 1) * n),
                  x.begin() + static_cast<std::ptrdiff_t>((j + 2) * n), x.begin() + static_cast<std::ptrdiff_t>(j * n));
        qraux[j] = qraux[j + 1];
        work[j] = work[j + 1];
        piv[j] = piv[j + 1];
      }
      std::copy(col.begin(), col.end(), x.begin() + static_cast<std::ptrdiff_t>((p - 1) * n));
      qraux[p - 1] = qa;
      work[p - 1] = wk;
      piv[p - 1] = pv;
      k -= 1;
    }
    if (l + 1 == n) break;
    double nx = nrm(l, l);
    if (nx == 0.0) continue;
    if (x[l * n + l] != 0.0) nx = std::copysign(nx, x[l * n + l]);
    for (std::size_t i = l; i < n; ++i) x[l * n + i] /= nx;
    x[l * n + l] += 1.0;
    for (std::size_t j = l + 1; j < p; ++j) {
      double t = 0.0;
      for (std::size_t i = l; i < n; ++i) t -= x[l * n + i] * x[j * n + i];
      t /= x[l * n + l];
      for (std::size_t i = l; i < n; ++i) x[j * n + i] += t * x[l * n + i];
      if (qraux[j] == 0.0) continue;
      double tt = 1.0 - std::pow(std::fabs(x[j * n + l]) / qraux[j], 2);
      tt = std::max(tt, 0.0);
      if (std::fabs(tt) < 1e-6) {
        // dqrdc2 keeps the original norm (work(j, 2)) for the rank test
        qraux[j] = nrm(j, l + 1);
      } else {
        qraux[j] *= std::sqrt(tt);
      }
    }
    qraux[l] = x[l * n + l];
    x[l * n + l] = -nx;
  }
  const std::size_t rank = std::min(k - 1, n);
  std::vector<std::size_t> keep(piv.begin(), piv.begin() + static_cast<std::ptrdiff_t>(rank));
  std::sort(keep.begin(), keep.end());
  return keep;
}

// Weighted least squares b = argmin sum w (z - X b)^2, X n x p full rank,
// by Householder QR.
inline std::vector<double> wls(const std::vector<double> &X, std::size_t n, std::size_t p,
                               const std::vector<double> &z, const std::vector<double> &w) {
  std::vector<double> a(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double s = std::sqrt(w[i]);
    y[i] = z[i] * s;
    for (std::size_t j = 0; j < p; ++j) a[j * n + i] = X[j * n + i] * s;
  }
  for (std::size_t k = 0; k < p && k < n; ++k) {
    double nx = 0;
    for (std::size_t i = k; i < n; ++i) nx += a[k * n + i] * a[k * n + i];
    nx = std::sqrt(nx);
    if (nx == 0) continue;
    if (a[k * n + k] > 0) nx = -nx;
    std::vector<double> v(n, 0);
    for (std::size_t i = k; i < n; ++i) v[i] = a[k * n + i];
    v[k] -= nx;
    double vv = 0;
    for (std::size_t i = k; i < n; ++i) vv += v[i] * v[i];
    if (vv == 0) continue;
    for (std::size_t j = k; j < p; ++j) {
      double s = 0;
      for (std::size_t i = k; i < n; ++i) s += v[i] * a[j * n + i];
      s = 2 * s / vv;
      for (std::size_t i = k; i < n; ++i) a[j * n + i] -= s * v[i];
    }
    double s = 0;
    for (std::size_t i = k; i < n; ++i) s += v[i] * y[i];
    s = 2 * s / vv;
    for (std::size_t i = k; i < n; ++i) y[i] -= s * v[i];
  }
  std::vector<double> b(p, 0);
  for (std::size_t k = p; k-- > 0;) {
    double s = y[k];
    for (std::size_t j = k + 1; j < p; ++j) s -= a[j * n + k] * b[j];
    b[k] = a[k * n + k] != 0 ? s / a[k * n + k] : 0;
  }
  return b;
}

// glm.fit(X, y, w, offset = off, family = poisson()): its coefficients.
inline std::vector<double> pois(const std::vector<double> &X, std::size_t n, std::size_t p,
                                const std::vector<double> &y, const std::vector<double> &w,
                                const std::vector<double> &off) {
  std::vector<double> mu(n), eta(n), b(p, 0);
  auto dev = [&]() {
    double d = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const double r = y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0;
      d += 2 * w[i] * (r - (y[i] - mu[i]));
    }
    return d;
  };
  for (std::size_t i = 0; i < n; ++i) {
    mu[i] = y[i] + 0.1;
    eta[i] = std::log(mu[i]);
  }
  double dold = dev();
  for (int it = 0; it < 25; ++it) {
    std::vector<double> Xg, zg, wg;
    std::size_t ng = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (w[i] > 0) ++ng;
    }
    Xg.resize(ng * p);
    std::size_t r = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (!(w[i] > 0)) continue;
      for (std::size_t j = 0; j < p; ++j) Xg[j * ng + r] = X[j * n + i];
      zg.push_back(eta[i] - off[i] + (y[i] - mu[i]) / mu[i]);
      wg.push_back(w[i] * mu[i]);
      ++r;
    }
    b = wls(Xg, ng, p, zg, wg);
    for (std::size_t i = 0; i < n; ++i) {
      double s = 0;
      for (std::size_t j = 0; j < p; ++j) s += X[j * n + i] * b[j];
      eta[i] = s + off[i];
      mu[i] = std::exp(eta[i]);
    }
    const double d = dev();
    if (std::fabs(d - dold) / (std::fabs(d) + 0.1) < 1e-8) break;
    dold = d;
  }
  for (double &v : b) {
    if (!std::isfinite(v)) v = 0;
  }
  return b;
}

// The design of .dsgn(): (Intercept), each number, each factor (text,
// logicals) by treatment contrasts, its levels sorted (text by its bytes).
struct Des {
  std::vector<double> X;  // n x p, column-major
  std::vector<std::string> nm;
  std::size_t n = 0, p = 0;
};

inline bool dsgn(Ctx &c, const std::vector<std::string> &nm0, const std::vector<std::vector<Val>> &cols,
                 std::size_t n, Des &d) {
  std::vector<std::string> nm = nm0;
  for (std::size_t j = 0; j < nm.size(); ++j) {
    if (nm[j].empty()) nm[j] = "x" + std::to_string(j + 1);
  }
  for (std::size_t j = 0; j < nm.size(); ++j) {
    for (std::size_t k = 0; k < j; ++k) {
      if (nm[k] == nm[j]) return ckstop(c, "`x` has two columns named %s", nm[j].c_str());
    }
  }
  d.n = n;
  d.nm = {"(Intercept)"};
  d.X.assign(n, 1.0);
  std::vector<int> kind(cols.size());  // 0 numbers, 1 text, 2 logical
  for (std::size_t j = 0; j < cols.size(); ++j) {
    bool text = false, lg = false, num = true;
    double x = 0;
    for (const Val &e : cols[j]) {
      if (e.t == Val::STR && !snum(e, x)) text = true;
      else if (e.t == Val::BOOL) lg = true;
      else if (e.t != Val::NUM) num = false;
    }
    kind[j] = text ? 1 : lg ? 2 : 0;
    if (kind[j] == 0 && !num) return ckstop(c, "`x` must hold finite numbers, text, logicals or factors");
  }
  for (std::size_t j = 0; j < cols.size(); ++j) {
    if (kind[j] == 0) {
      for (const Val &e : cols[j]) d.X.push_back(e.n);
      d.nm.push_back(nm[j]);
      continue;
    }
    std::vector<std::string> s;
    for (const Val &e : cols[j]) {
      std::string t;
      if (e.t == Val::BOOL) t = e.b ? "TRUE" : "FALSE";
      else lab(e, t);
      s.push_back(t);
    }
    std::vector<std::string> lev = s;
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
    if (lev.size() < 2) {
      d.X.insert(d.X.end(), n, 1.0);
      d.nm.push_back(nm[j]);
      continue;
    }
    for (std::size_t l = 1; l < lev.size(); ++l) {
      for (const std::string &t : s) d.X.push_back(t == lev[l] ? 1.0 : 0.0);
      d.nm.push_back(nm[j] + lev[l]);
    }
  }
  d.p = d.nm.size();
  return true;
}

// .cmx(): x a data frame or numeric matrix, one complete row per count;
// columns all 0 dropped (not the intercept).
inline bool cmx(Ctx &c, const Val &x, std::size_t n, Des &d) {
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> cols;
  bool ok = true;
  if (x.t == Val::ARR && !x.a.empty() && x.a[0].t == Val::ARR) {
    const std::size_t p = x.a[0].a.size();
    cols.assign(p, {});
    for (const Val &r : x.a) {
      ok = ok && r.t == Val::ARR && r.a.size() == p;
      for (std::size_t j = 0; ok && j < p; ++j) {
        ok = r.a[j].t == Val::NUM;
        cols[j].push_back(r.a[j]);
      }
    }
    for (std::size_t j = 0; j < p; ++j) nm.push_back("V" + std::to_string(j + 1));
  } else if (x.t == Val::OBJ) {
    nm = x.k;
    for (const Val &e : x.a) {
      cols.push_back(e.t == Val::ARR ? e.a : std::vector<Val>{e});
    }
  } else {
    ok = false;
  }
  for (const auto &v : cols) {
    ok = ok && v.size() == n;
    for (const Val &e : v) {
      double z = 0;
      ok = ok && e.t != Val::NUL && !(e.t == Val::STR && snum(e, z) && std::isnan(z));
    }
  }
  if (!ok) return ckstop(c, "`x` must be a data frame or numeric matrix, one complete row per count");
  for (const auto &v : cols) {
    for (const Val &e : v) {
      double z = 0;
      if (e.t == Val::STR && snum(e, z)) return ckstop(c, "`x` must hold finite numbers, text, logicals or factors");
    }
  }
  Des a;
  CK(dsgn(c, nm, cols, n, a));
  d.n = n;
  for (std::size_t j = 0; j < a.p; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += std::fabs(a.X[j * n + i]);
    if (s > 0 || j == 0) {
      d.X.insert(d.X.end(), a.X.begin() + static_cast<std::ptrdiff_t>(j * n),
                 a.X.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
      d.nm.push_back(a.nm[j]);
    }
  }
  d.p = d.nm.size();
  return true;
}

// The log-likelihood terms of .cmll() and their two derivatives in eta.
inline void cmll(double y, double eta, double th, bool nb, double &l, double &d1, double &d2) {
  const double mu = std::exp(eta);
  if (!nb) {
    l = y * eta - mu - std::lgamma(y + 1);
    d1 = y - mu;
    d2 = -mu;
    return;
  }
  l = std::lgamma(y + th) - std::lgamma(th) - std::lgamma(y + 1) + th * std::log(th / (th + mu)) +
      y * (eta - std::log(th + mu));
  d1 = th * (y - mu) / (th + mu);
  d2 = -th * mu * (y + th) / ((th + mu) * (th + mu));
}

struct Dat {
  std::vector<double> y, X, w, off;
  std::vector<int> g;
  std::size_t n = 0, p = 0;
  int ng = 0;
};

// .cmlap(): the Laplace approximation of the marginal log-likelihood.
inline double cmlap(const double *par, const Dat &d, bool nb) {
  const std::size_t p = d.p, n = d.n, m = sat<std::size_t>(d.ng);
  const double s2 = std::exp(2 * par[p]);
  const double th = nb ? std::exp(par[p + 1]) : NA;
  std::vector<double> eta0(n), u(m, 0), gr(m), h(m), l(n), a(n), b(n);
  for (std::size_t i = 0; i < n; ++i) {
    double s = 0;
    for (std::size_t j = 0; j < p; ++j) s += d.X[j * n + i] * par[j];
    eta0[i] = s + d.off[i];
  }
  auto step = [&]() {
    for (std::size_t i = 0; i < n; ++i) cmll(d.y[i], eta0[i] + u[sat<std::size_t>(d.g[i])], th, nb, l[i], a[i], b[i]);
    std::fill(gr.begin(), gr.end(), 0.0);
    std::fill(h.begin(), h.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      gr[sat<std::size_t>(d.g[i])] += d.w[i] * a[i];
      h[sat<std::size_t>(d.g[i])] += d.w[i] * b[i];
    }
    for (std::size_t k = 0; k < m; ++k) {
      gr[k] -= u[k] / s2;
      h[k] -= 1 / s2;
    }
  };
  for (int it = 0; it < 200; ++it) {
    step();
    double mx = 0;
    bool fin = true;
    for (std::size_t k = 0; k < m; ++k) {
      u[k] -= std::max(std::min(gr[k] / h[k], 1.0), -1.0);
      fin = fin && std::isfinite(u[k]);
      mx = std::max(mx, std::fabs(gr[k]));
    }
    if (!fin || mx < 1e-10) break;
  }
  step();
  // sum() of R accumulates in long double
  long double a1 = 0, a2 = 0;
  for (std::size_t i = 0; i < n; ++i) a1 += static_cast<long double>(d.w[i]) * l[i];
  for (std::size_t k = 0; k < m; ++k) a2 += -u[k] * u[k] / (2 * s2) - 0.5 * std::log(s2) - 0.5 * std::log(-h[k]);
  const double ll = static_cast<double>(a1) + static_cast<double>(a2);
  return std::isfinite(ll) ? ll : -1e300;
}

struct Fit {
  std::vector<double> par, hess;
  double ll = 0;
  int conv = 0;
  bool nb = false;
  std::string fam;
};

inline bool cmfit(Ctx &c, const Dat &d, bool nb, const std::vector<double> &b0, Fit &f) {
  f.par = b0;
  f.par.push_back(0);
  if (nb) f.par.push_back(0);
  const std::size_t k = f.par.size();
  Fn fn = [&](const double *p) { return -cmlap(p, d, nb); };
  double fv = 0;
  if (!vmmin(k, f.par, fn, 1e-12, 1000, fv, f.conv)) return ckstop(c, "the likelihood is not finite at the start");
  if (!ohess(k, f.par, fn, f.hess)) return ckstop(c, "the likelihood is not finite near its maximum");
  f.ll = -fv;
  f.nb = nb;
  f.fam = nb ? "nb" : "poisson";
  return true;
}

// The result of cntmix(), and the columns it estimated.
struct Res {
  Val v;
  std::vector<double> est, se, lo, hi, irr, pv;
  std::vector<std::string> notes, terms;
  int ngrp = 0;
  std::string fam;
  Dat d;
  Fit f;
};

inline bool cntmix1(Ctx &c, const Val &yv, const Val &xv, const Val &gv, const Val *wv, int fam, double level,
                    const Val *expo, Res &R) {
  Nv yn;
  CK(cknum(c, yv, "y", yn, false, 0, 9007199254740992.0, false, true));
  Dat d;
  d.y = yn.v;
  d.n = d.y.size();
  const std::size_t n = d.n;
  Des X;
  CK(cmx(c, xv, n, X));
  if (wv != nullptr) {
    Nv w;
    CK(cknum(c, *wv, "w", w, false, 0));
    d.w = w.v;
  } else {
    d.w.assign(n, 1);
  }
  {
    // .cmgrp()
    std::vector<std::string> s;
    bool ok = gv.t != Val::OBJ;
    for (const Val *e : otp::els(gv)) {
      std::string t;
      ok = ok && e->t != Val::ARR && e->t != Val::OBJ && otp::txt(*e, t);
      s.push_back(t);
    }
    ok = ok && s.size() == n;
    if (!ok) return ckstop(c, "`grp` must give a cluster for every count");
    // factor(grp): numbers by value, text by its bytes
    std::vector<std::size_t> lv;
    std::vector<const Val *> ge = otp::els(gv);
    const std::vector<std::string> L = otp::levels(ge, lv);
    d.ng = sat<int>(L.size());
    std::vector<int> tb(L.size(), 0);
    for (std::size_t i = 0; i < n; ++i) {
      d.g.push_back(sat<int>(lv[i]));
      ++tb[lv[i]];
    }
    const bool two = std::any_of(tb.begin(), tb.end(), [](int t) { return t >= 2; });
    if (L.size() < 2 || !two) return ckstop(c, "`grp` needs two clusters or more, one with two rows or more");
  }
  if (d.w.size() != n) return ckstop(c, "`w` must have one value per count");
  if (std::all_of(d.y.begin(), d.y.end(), [](double v) { return v == 0; })) {
    return ckstop(c, "`y` is 0 throughout: there is no rate to model");
  }
  d.off.assign(n, 0);
  if (expo != nullptr) {
    Nv e;
    CK(cknum(c, *expo, "expo", e, false, -HUGE_VAL, HUGE_VAL, true));
    if (e.n() != n) return ckstop(c, "`expo` must have one value per count");
    for (std::size_t i = 0; i < n; ++i) d.off[i] = std::log(e[i]);
  }
  // .cmest()
  // the rank test of the kernels (src/dstd.h), as .cmest() in R
  std::vector<std::size_t> keep;
  {
    const std::vector<std::size_t> bad = dstd::alias(X.X.data(), n, X.p, false);
    for (std::size_t j = 0; j < X.p; ++j) {
      if (std::find(bad.begin(), bad.end(), j) == bad.end()) keep.push_back(j);
    }
  }
  std::vector<std::string> na;
  std::vector<std::string> notes;
  {
    std::string s;
    for (std::size_t j = 0; j < X.p; ++j) {
      if (std::find(keep.begin(), keep.end(), j) == keep.end()) {
        na.push_back(X.nm[j]);
        s += (s.empty() ? "" : ", ") + X.nm[j];
      }
    }
    if (!s.empty()) notes.push_back(s + ": aliased with the other columns (constant, or collinear), dropped");
  }
  for (std::size_t j : keep) {
    if (X.nm[j] == "(Intercept)") continue;
    bool bin = true, cst = true, any = false, z0 = true, z1 = true;
    double v0 = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (!(d.w[i] > 0)) continue;
      const double v = X.X[j * n + i];
      if (!any) v0 = v;
      any = true;
      bin = bin && (v == 0 || v == 1);
      cst = cst && v == v0;
      if (v == 0 && d.y[i] != 0) z0 = false;
      if (v == 1 && d.y[i] != 0) z1 = false;
    }
    if (!bin || cst || !any) continue;
    if (z0 || z1) {
      na.push_back(X.nm[j]);
      if (z0) na.push_back("(Intercept)");
      notes.push_back(X.nm[j] + ": every count where it is " + (z0 ? "0" : "1") + " is 0, so its rate ratio is " +
                      (z0 ? "infinite" : "0"));
    }
  }
  d.p = keep.size();
  for (std::size_t j : keep) {
    d.X.insert(d.X.end(), X.X.begin() + static_cast<std::ptrdiff_t>(j * n),
               X.X.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
  }
  const std::vector<double> b0 = pois(d.X, n, d.p, d.y, d.w, d.off);
  Fit f;
  CK(cmfit(c, d, fam == 0, b0, f));
  if (fam == 0 && std::exp(f.par.back()) > 1e6) {
    const double th = std::exp(f.par.back());
    std::vector<double> b(f.par.begin(), f.par.begin() + static_cast<std::ptrdiff_t>(d.p));
    CK(cmfit(c, d, false, b, f));
    char buf[96];
    std::snprintf(buf, sizeof buf, "poisson (negative binomial theta %.3g: the Poisson limit)", th);
    f.fam = buf;
  }
  // .cmout()
  const std::size_t p = d.p, k = f.par.size();
  std::vector<double> v;
  if (!inv(k, f.hess, v)) v.assign(k * k, NA);
  const std::size_t P = X.p;
  std::vector<double> est(P, NA), se(P, NA);
  for (std::size_t j = 0; j < p; ++j) {
    est[keep[j]] = f.par[j];
    const double dj = v[j * k + j];
    if (std::isfinite(dj) && dj > 0) se[keep[j]] = std::sqrt(dj);
  }
  std::string hs;
  for (std::size_t j = 0; j < P; ++j) {
    if (std::find(na.begin(), na.end(), X.nm[j]) != na.end()) {
      est[j] = se[j] = NA;
    } else if (std::isnan(se[j])) {
      hs += (hs.empty() ? "" : ", ") + X.nm[j];
    }
  }
  if (!hs.empty()) notes.push_back(hs + ": the Hessian gives no positive variance, so no standard error");
  const double z = clab_qnorm(1 - (1 - level) / 2);
  std::vector<double> zz(P), pp(P), irr(P), lo(P), hi(P);
  for (std::size_t j = 0; j < P; ++j) {
    zz[j] = est[j] / se[j];
    pp[j] = 2 * clab_pnorm(-std::fabs(zz[j]));
    irr[j] = std::exp(est[j]);
    lo[j] = std::exp(est[j] - z * se[j]);
    hi[j] = std::exp(est[j] + z * se[j]);
    if (std::isnan(zz[j])) zz[j] = pp[j] = NA;
    if (std::isnan(est[j])) irr[j] = NA;
    if (std::isnan(lo[j])) lo[j] = hi[j] = NA;
  }
  Val cf = vobj();
  put(cf, "term", vstrs(X.nm));
  put(cf, "est", vnums(est));
  put(cf, "se", vnums(se));
  put(cf, "z", vnums(zz));
  put(cf, "p", vnums(pp));
  put(cf, "irr", vnums(irr));
  put(cf, "lo", vnums(lo));
  put(cf, "hi", vnums(hi));
  R.v = vobj();
  put(R.v, "coef", cf);
  // exp(par[p + 1]): R's par carries the name "" there
  Val sg = vobj(), tv = vobj();
  put(sg, "", vnum(std::exp(f.par[p])));
  put(tv, "", vnum(f.nb ? std::exp(f.par[k - 1]) : NA));
  put(R.v, "sigma", sg);
  put(R.v, "theta", f.nb ? tv : vnum(NA));
  put(R.v, "loglik", vnum(f.ll));
  put(R.v, "aic", vnum(2.0 * static_cast<double>(k) - 2 * f.ll));
  put(R.v, "fam", vstr(f.fam));
  put(R.v, "n", vnum(static_cast<double>(n)));
  put(R.v, "ngrp", vnum(d.ng));
  put(R.v, "conv", vnum(f.conv));
  put(R.v, "level", vnum(level));
  put(R.v, "notes", notes.size() == 1 ? vstr(notes[0]) : vstrs(notes));
  R.est = est;
  R.se = se;
  R.lo = lo;
  R.hi = hi;
  R.irr = irr;
  R.pv = pp;
  R.notes = notes;
  R.terms = X.nm;
  R.ngrp = d.ng;
  R.fam = f.fam;
  R.d = d;
  R.f = f;
  return true;
}

// .cmvc(): sigma and theta with standard errors by the delta method from
// the inverse Hessian on the log scale, and intervals: Wald on the log
// scale unless the parameter's boundary (sigma = 0, the model without
// random intercepts; theta = Inf, the Poisson model) lies inside the
// likelihood-ratio region at `level` or the Hessian gives it no positive
// variance; then the profile likelihood interval. The tests of the
// boundaries take the 50:50 mixture of chi-square 0 and 1.
inline bool cmvc(Ctx &c, const Dat &d, const Fit &f, double level, Val &vc, Val &lr0,
                 std::vector<std::string> &notes) {
  const std::size_t p = d.p, k = f.par.size(), n = d.n;
  std::vector<double> v;
  const bool iv = inv(k, f.hess, v);
  const double z = clab_qnorm(1 - (1 - level) / 2), q = clab_qchisq(level, 1, 1);
  // the level quantile of the 50:50 mixture of chi-square 0 and 1, for the
  // side of the boundary
  const double qb = clab_qchisq(std::max(2 * level - 1, 0.0), 1, 1);
  bool ok = true;
  auto opt = [&](std::vector<double> b, const Fn &fn) {
    double fv = 0;
    int cv = 0;
    if (!vmmin(b.size(), b, fn, 1e-12, 1000, fv, cv)) {
      ok = false;
      return NA;
    }
    return -fv;
  };
  auto drop = [&](std::size_t i) {
    std::vector<double> b = f.par;
    b.erase(b.begin() + static_cast<std::ptrdiff_t>(i));
    return b;
  };
  std::vector<double> lb;
  lb.push_back(opt(drop(p), [&](const double *b) {
    const double th = f.nb ? std::exp(b[p]) : NA;
    long double s = 0;
    for (std::size_t i = 0; i < n; ++i) {
      double e = 0, l = 0, a1 = 0, a2 = 0;
      for (std::size_t j = 0; j < p; ++j) e += d.X[j * n + i] * b[j];
      cmll(d.y[i], e + d.off[i], th, f.nb, l, a1, a2);
      s += static_cast<long double>(d.w[i]) * l;
    }
    return -static_cast<double>(s);
  }));
  if (f.nb) lb.push_back(opt(drop(k - 1), [&](const double *b) { return -cmlap(b, d, false); }));
  if (!ok) return ckstop(c, "the likelihood is not finite at a boundary of the variance parameters");
  std::vector<std::string> nm, kind;
  std::vector<double> est, se, lo, hi, st, pv;
  const std::size_t J = f.nb ? 2 : 1;
  for (std::size_t j = 0; j < J; ++j) {
    const std::size_t i = j == 0 ? p : k - 1;
    const std::string pn = j == 0 ? "sigma" : "theta";
    const double t0 = f.par[i], dv = iv ? v[i * k + i] : NA;
    const double sl = std::isfinite(dv) && dv > 0 ? std::sqrt(dv) : NA;
    const double lr = std::max(2 * (f.ll - lb[j]), 0.0);
    // 2 (loglik - profile loglik at log parameter t)
    auto dp = [&](double t) {
      return 2 * (f.ll - opt(drop(i), [&](const double *b) {
                    std::vector<double> full(b, b + (k - 1));
                    full.insert(full.begin() + static_cast<std::ptrdiff_t>(i), t);
                    return -cmlap(full.data(), d, f.nb);
                  }));
    };
    auto lim = [&](double dir, double cr) {
      auto gp = [&](double t) { return dp(t) - cr; };
      double a = t0, fa = -cr;
      for (int s = 1; s <= 50; ++s) {
        const double b = t0 + dir * s, fb = gp(b);
        if (fb > 0) {
          return dir > 0 ? std::exp(kutil::zeroin(a, b, fa, fb, gp, 1e-8))
                         : std::exp(kutil::zeroin(b, a, fb, fa, gp, 1e-8));
        }
        a = b;
        fa = fb;
      }
      return dir > 0 ? HUGE_VAL : 0.0;
    };
    const bool prof = lr <= qb || std::isnan(sl);
    double l1 = 0, h1 = 0;
    if (!prof) {
      l1 = std::exp(t0 - z * sl);
      h1 = std::exp(t0 + z * sl);
    } else if (j == 0) {
      l1 = lr <= qb ? 0.0 : lim(-1, qb);
      h1 = lim(1, q);
    } else {
      l1 = lim(-1, q);
      h1 = lr <= qb ? HUGE_VAL : lim(1, qb);
    }
    if (!ok) return ckstop(c, "the profile likelihood is not finite");
    if (std::isnan(sl)) notes.push_back(pn + ": the Hessian gives log " + pn + " no positive variance, so no standard error");
    if ((j == 0 && std::isinf(h1)) || (j == 1 && std::isinf(h1) && lr > qb)) {
      notes.push_back(pn + ": the profile likelihood stays in the region: no upper limit");
    }
    if (j == 1 && l1 == 0) notes.push_back("theta: the profile likelihood stays in the region: no lower limit");
    nm.push_back(pn);
    est.push_back(std::exp(t0));
    se.push_back(std::exp(t0) * sl);
    lo.push_back(l1);
    hi.push_back(h1);
    kind.push_back(prof ? "profile" : "wald-log");
    st.push_back(lr);
    pv.push_back(lr > 0 ? 0.5 * clab_pchisq(lr, 1, 0) : 1.0);
  }
  // each test leaves the other parameter free; when neither rejects, the
  // other may be on its own boundary too, which Case 5 does not cover
  if (J == 2 && st[0] <= qb && st[1] <= qb) {
    notes.push_back("sigma and theta: neither boundary test rejects, so both may lie on their boundaries at once, where the reference law is another mixture (Self and Liang 1987, Cases 7-8); each test still uses the 50:50 mixture");
  }
  vc = vobj();
  put(vc, "par", vstrs(nm));
  put(vc, "est", vnums(est));
  put(vc, "se", vnums(se));
  put(vc, "lo", vnums(lo));
  put(vc, "hi", vnums(hi));
  put(vc, "kind", vstrs(kind));
  lr0 = vobj();
  put(lr0, "par", vstrs(nm));
  put(lr0, "stat", vnums(st));
  put(lr0, "p", vnums(pv));
  return true;
}

inline bool level(Ctx &c, double &lv) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d));
  lv = d[0];
  if (lv <= 0 || lv >= 1) return ckstop(c, "`level` must be one number strictly between 0 and 1");
  return true;
}

bool cntmix(Ctx &c, Val &out) {
  int fam = 0;
  CK(ckarg(c, "fam", {"nb", "poisson"}, fam));
  double lv = 0;
  // the checks of R in its order: y and x first, then w and level
  Nv yn;
  CK(cknum(c, c["y"], "y", yn, false, 0, 9007199254740992.0, false, true));
  Des X;
  CK(cmx(c, c["x"], yn.n(), X));
  if (c.has("w")) {
    Nv w;
    CK(cknum(c, c["w"], "w", w, false, 0));
  }
  CK(level(c, lv));
  Res R;
  CK(cntmix1(c, c["y"], c["x"], c["grp"], c.has("w") ? &c["w"] : nullptr, fam, lv,
             c.has("expo") ? &c["expo"] : nullptr, R));
  Val vc, lr0;
  std::vector<std::string> nt = R.notes;
  CK(cmvc(c, R.d, R.f, lv, vc, lr0, nt));
  for (std::size_t i = 0; i < R.v.k.size(); ++i) {
    if (R.v.k[i] == "notes") R.v.a[i] = nt.size() == 1 ? vstr(nt[0]) : vstrs(nt);
  }
  put(R.v, "vc", vc);
  put(R.v, "lr0", lr0);
  out = R.v;
  return true;
}

// cxvol() and cxdml(): the person-year table.
struct Py {
  std::vector<std::vector<Val>> col;  // year, vm, cx, gender, age, rc
  std::vector<double> vm, cx;
  std::size_t n = 0;
};

inline bool cxpy(Ctx &c, Py &p) {
  const Val &x = c["x"];
  static const char *const need[] = {"year", "vm", "cx", "gender", "age", "rc"};
  bool has = x.t == Val::OBJ;
  for (const char *k : need) has = has && otp::dfcol(x, k) != nullptr;
  Val t;
  if (has) t = x;
  else CK(otp::otpyr1(c, t));
  bool ok = true;
  for (const char *k : need) {
    const Val *v = otp::dfcol(t, k);
    ok = ok && v != nullptr;
    if (!ok) break;
    std::vector<Val> e;
    for (const Val *q : otp::els(*v)) {
      std::string s;
      ok = ok && otp::txt(*q, s);
      e.push_back(*q);
    }
    p.col.push_back(e);
  }
  for (const auto &e : p.col) ok = ok && e.size() == p.col[0].size();
  if (!ok) return ckstop(c, "`x` must be a person-year table with year, vm, cx, gender, age, rc, none missing");
  p.n = p.col[0].size();
  for (const Val &e : p.col[2]) {
    const double v = e.t == Val::BOOL ? (e.b ? 1 : 0) : e.t == Val::NUM ? e.n : -1;
    if (v != 0 && v != 1) return ckstop(c, "`cx` must be 0 or 1 (or TRUE or FALSE) in every person-year");
    p.cx.push_back(v);
  }
  Val vv = varr();
  vv.a = p.col[1];
  Nv d;
  CK(cknum(c, vv, "vm", d, false, 0, HUGE_VAL, false, true));
  p.vm = d.v;
  return true;
}

// .cxsplit(): the samples (name, rows, year term).
struct Smp {
  std::string nm;
  std::vector<std::size_t> rows;
  bool yt = false;
};

inline bool split(Ctx &c, const Py &p, bool pool, bool yterm, std::vector<Smp> &s) {
  std::vector<const Val *> y;
  for (const Val &e : p.col[0]) y.push_back(&e);
  std::vector<std::size_t> lv;
  const std::vector<std::string> yrs = otp::levels(y, lv);
  if (pool) {
    if (yterm && yrs.size() < 2) {
      return ckstop(c, "one fiscal year (%s) cannot identify a year term: set yterm = FALSE, or by = \"year\"",
                    yrs[0].c_str());
    }
    Smp a;
    a.nm = yrs.size() > 1 ? yrs.front() + "-" + yrs.back() : yrs[0];
    for (std::size_t i = 0; i < p.n; ++i) a.rows.push_back(i);
    a.yt = yterm && yrs.size() > 1;
    s.push_back(a);
    return true;
  }
  for (std::size_t k = 0; k < yrs.size(); ++k) {
    Smp a;
    a.nm = yrs[k];
    for (std::size_t i = 0; i < p.n; ++i) {
      if (lv[i] == k) a.rows.push_back(i);
    }
    s.push_back(a);
  }
  return true;
}

// .cxdes(): the covariates as factors with two levels or more, their
// design without the intercept and without constant columns.
inline bool cxdes(Ctx &c, const Py &p, const Smp &s, const std::vector<int> &which, std::vector<std::string> &cn,
                  std::vector<std::vector<Val>> &cv, Des &X) {
  static const char *const nm[] = {"year", "vm", "cx", "gender", "age", "rc"};
  for (int j : which) {
    std::vector<Val> v;
    std::vector<std::string> u;
    for (std::size_t i : s.rows) {
      std::string t;
      otp::txt(p.col[sat<std::size_t>(j)][i], t);
      v.push_back(vstr(t));
      if (std::find(u.begin(), u.end(), t) == u.end()) u.push_back(t);
    }
    if (u.size() > 1) {
      cn.push_back(nm[j]);
      cv.push_back(v);
    }
  }
  if (cv.empty()) {
    return ckstop(c, "sample %s has one value of every covariate: nothing to adjust for", s.nm.c_str());
  }
  Des a;
  CK(dsgn(c, cn, cv, s.rows.size(), a));
  const std::size_t n = s.rows.size();
  X.n = n;
  for (std::size_t j = 1; j < a.p; ++j) {
    double m = 0, q = 0;
    for (std::size_t i = 0; i < n; ++i) m += a.X[j * n + i];
    m /= static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) q += (a.X[j * n + i] - m) * (a.X[j * n + i] - m);
    if (n > 1 && q > 0) {
      X.X.insert(X.X.end(), a.X.begin() + static_cast<std::ptrdiff_t>(j * n),
                 a.X.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
      X.nm.push_back(a.nm[j]);
    }
  }
  X.p = X.nm.size();
  return true;
}

inline Val rowsof(const Des &X) {
  Val m = varr();
  for (std::size_t i = 0; i < X.n; ++i) {
    Val r = varr();
    for (std::size_t j = 0; j < X.p; ++j) r.a.push_back(vnum(X.X[j * X.n + i]));
    m.a.push_back(r);
  }
  return m;
}

inline const Val &field(const Val &o, const char *k) {
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == k) return o.a[i];
  }
  return nul;
}

// mean() of R: a long double sum over n, then the mean residual added.
inline double mean(const std::vector<double> &v) {
  const long double n = static_cast<long double>(v.size());
  long double s = 0;
  for (double x : v) s += x;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double x : v) t += x - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

bool cxvol(Ctx &c, Val &out) {
  int by = 0, fam = 0;
  CK(ckarg(c, "by", {"pool", "year"}, by));
  CK(ckarg(c, "fam", {"nb", "poisson"}, fam));
  bool yterm = true;
  CK(fb::flg(c, "yterm", true, yterm));
  Py p;
  CK(cxpy(c, p));
  std::vector<Smp> ss;
  CK(split(c, p, by == 0, yterm, ss));
  std::vector<Val> fits;
  std::vector<std::vector<Val>> rc(24);
  static const char *const rn[] = {"sample", "n",  "n1",  "share", "vm",  "vm1", "vm0", "crude",
                                   "nm",     "vm1m", "vm0m", "irr", "lo",  "hi",  "est", "se",
                                   "p",      "ncl", "fam", "mlo",  "mhi", "bhi", "ymax", "note"};
  for (const Smp &s : ss) {
    std::vector<double> vm, cx;
    for (std::size_t i : s.rows) {
      vm.push_back(p.vm[i]);
      cx.push_back(p.cx[i]);
    }
    const bool any1 = std::find(cx.begin(), cx.end(), 1.0) != cx.end(),
               any0 = std::find(cx.begin(), cx.end(), 0.0) != cx.end();
    if (!any1 || !any0) {
      return ckstop(c, "sample %s has no person-year with cx = %d: no contrast can be estimated", s.nm.c_str(),
                    any1 ? 0 : 1);
    }
    std::vector<int> wh = {4, 3};
    if (s.yt) wh.push_back(0);
    std::vector<std::string> cn;
    std::vector<std::vector<Val>> cv;
    Des X;
    CK(cxdes(c, p, s, wh, cn, cv, X));
    // the matches of cbatt(vm, cx, X, est = "psm", tgt = "att", reps = 0)
    Val a = vobj();
    put(a, "y", vnums(vm));
    put(a, "d", vnums(cx));
    put(a, "x", rowsof(X));
    put(a, "est", vstr("psm"));
    put(a, "tgt", vstr("att"));
    put(a, "reps", vnum(0));
    Ctx sc{c.fn, &a, std::string(), {}};
    Val m;
    if (!cbatt(sc, m)) {
      c.err = sc.err;
      return false;
    }
    const Val &mt = field(m, "match");
    std::vector<std::size_t> rows;
    for (const char *k : {"focal", "match"}) {
      for (const Val *e : otp::els(field(mt, k))) rows.push_back(sat<std::size_t>(e->n) - 1);
    }
    // cntmix(md$vm, data.frame(cx = md$cx, cv[rows, ]), md$rc, fam = fam)
    Val xv = vobj(), yv = varr(), gv = varr();
    Val cxc = varr();
    std::vector<double> mvm, mcx;
    for (std::size_t r : rows) {
      mvm.push_back(vm[r]);
      mcx.push_back(cx[r]);
      cxc.a.push_back(vnum(cx[r]));
      yv.a.push_back(vnum(vm[r]));
      gv.a.push_back(p.col[5][s.rows[r]]);
    }
    put(xv, "cx", cxc);
    for (std::size_t j = 0; j < cn.size(); ++j) {
      Val cc = varr();
      for (std::size_t r : rows) cc.a.push_back(cv[j][r]);
      put(xv, cn[j].c_str(), cc);
    }
    Res R;
    CK(cntmix1(c, yv, xv, gv, nullptr, fam, 0.95, nullptr, R));
    {
      // the fit as cntmix() gives it (R's cxvol() calls cntmix()): with
      // the variance components and the test of the group variance
      Val vc, lr0;
      std::vector<std::string> nt = R.notes;
      CK(cmvc(c, R.d, R.f, 0.95, vc, lr0, nt));
      for (std::size_t i = 0; i < R.v.k.size(); ++i) {
        if (R.v.k[i] == "notes") R.v.a[i] = nt.size() == 1 ? vstr(nt[0]) : vstrs(nt);
      }
      put(R.v, "vc", vc);
      put(R.v, "lr0", lr0);
    }
    fits.push_back(R.v);
    // .cxrow()
    const double ymax = *std::max_element(mvm.begin(), mvm.end());
    std::vector<int> z;
    for (double v : mcx) z.push_back(v == 1 ? 1 : 0);
    double bo[2][12];
    for (int as = 0; as < 2; ++as) {
      if (!(0 < ymax)) return ckstop(c, "`ylo` must be below `yhi`");
      if (clab_mtrbnd(mvm.data(), z.data(), nullptr, sat<int>(mvm.size()), 2, 0, ymax, as == 0 ? 0 : 3, bo[as]) !=
          CLAB_OK) {
        return ckstop(c, "every treatment needs people with a positive weight");
      }
    }
    std::size_t tj = 0;
    while (tj < R.terms.size() && R.terms[tj] != "cx") ++tj;
    std::vector<double> v1, v0, m1, m0;
    for (std::size_t i = 0; i < vm.size(); ++i) (cx[i] == 1 ? v1 : v0).push_back(vm[i]);
    for (std::size_t i = 0; i < mvm.size(); ++i) (mcx[i] == 1 ? m1 : m0).push_back(mvm[i]);
    std::string note;
    static const std::regex re("(^|, )cx(, |: )");
    for (const std::string &t : R.notes) {
      if (std::regex_search(t, re)) note += (note.empty() ? "" : "; ") + t;
    }
    double n1 = 0;
    for (double v : cx) n1 += v;
    const double num[] = {static_cast<double>(vm.size()), n1, mean(cx), mean(vm), mean(v1), mean(v0),
                          mean(v1) / mean(v0), static_cast<double>(mvm.size()), mean(m1), mean(m0),
                          R.irr[tj], R.lo[tj], R.hi[tj], R.est[tj], R.se[tj], R.pv[tj],
                          static_cast<double>(R.ngrp)};
    rc[0].push_back(vstr(s.nm));
    for (int q = 0; q < 17; ++q) rc[sat<std::size_t>(q + 1)].push_back(vnum(num[q]));
    rc[18].push_back(vstr(R.fam));
    rc[19].push_back(vnum(bo[0][4 * 2 + 1]));
    rc[20].push_back(vnum(bo[0][5 * 2 + 1]));
    rc[21].push_back(vnum(bo[1][5 * 2 + 1]));
    rc[22].push_back(vnum(ymax));
    rc[23].push_back(vstr(note));
  }
  Val res = vobj();
  for (int q = 0; q < 24; ++q) {
    Val v = varr();
    v.a = rc[sat<std::size_t>(q)];
    put(res, rn[q], v);
  }
  Val fv = vobj();
  for (std::size_t k = 0; k < ss.size(); ++k) put(fv, ss[k].nm.c_str(), fits[k]);
  put(out, "res", res);
  put(out, "fits", fv);
  put(out, "by", vstr(by == 0 ? "pool" : "year"));
  put(out, "yterm", vbool(yterm));
  return true;
}

bool cxdml(Ctx &c, Val &out) {
  int by = 0;
  CK(ckarg(c, "by", {"pool", "year"}, by));
  bool yterm = true;
  CK(fb::flg(c, "yterm", true, yterm));
  Nv d;
  CK(cknumd(c, "nfold", 3, d, 2, 1e6, false, true));
  const double nfold = d[0];
  double seed = 1;
  if (c.has("seed")) {
    const Val &o = c["seed"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    const bool ok = e->t == Val::NUM && std::isfinite(e->n) && e->n == std::nearbyint(e->n) &&
                    e->n >= -2147483647.0 && e->n < 9007199254740992.0;
    if (!ok) return ckstop(c, "`seed` must be a single whole number from -2147483647 to 2^53 - 1");
    seed = e->n;
  }
  Py p;
  CK(cxpy(c, p));
  std::vector<Smp> ss;
  CK(split(c, p, by == 0, yterm, ss));
  std::vector<std::vector<Val>> rc(7);
  for (const Smp &s : ss) {
    std::vector<double> vm, cx;
    for (std::size_t i : s.rows) {
      vm.push_back(p.vm[i]);
      cx.push_back(p.cx[i]);
    }
    const double n1 = static_cast<double>(std::count(cx.begin(), cx.end(), 1.0)),
                 n0 = static_cast<double>(cx.size()) - n1;
    if (n1 < nfold || n0 < nfold) {
      return ckstop(c, "sample %s has too few person-years in a group for %d folds", s.nm.c_str(), sat<int>(nfold));
    }
    std::vector<int> wh = {3, 4, 5};
    if (s.yt) wh.push_back(0);
    std::vector<std::string> cn;
    std::vector<std::vector<Val>> cv;
    Des X;
    CK(cxdes(c, p, s, wh, cn, cv, X));
    // sample(rep_len(seq_len(nfold), n)) after set.seed(seed)
    const std::size_t n = vm.size();
    std::vector<double> pool(n), fold(n);
    for (std::size_t i = 0; i < n; ++i) pool[i] = static_cast<double>(i % static_cast<std::size_t>(nfold) + 1);
    Rmt g(seed);
    std::size_t left = n;
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t j = static_cast<std::size_t>(g.index(static_cast<double>(left)));
      fold[i] = pool[j];
      pool[j] = pool[--left];
    }
    auto dml = [&](const char *score, const Val *pred, Val &r) {
      Val a = vobj();
      put(a, "y", vnums(vm));
      put(a, "d", vnums(cx));
      put(a, "x", rowsof(X));
      put(a, "model", vstr("irm"));
      put(a, "fold", vnums(fold));
      put(a, "score", vstr(score));
      for (const char *k : {"trim"}) {
        if (c.has(k)) put(a, k, c[k]);
      }
      if (pred != nullptr) {
        put(a, "pred", *pred);
      } else {
        for (const char *k : {"lrn", "ntree"}) {
          if (c.has(k)) put(a, k, c[k]);
        }
        put(a, "lrnd", c.has("lrn") ? c["lrn"] : vstr("forest"));
        if (!c.has("lrn")) put(a, "lrn", vstr("forest"));
        if (!c.has("ntree")) put(a, "ntree", vnum(500));
        put(a, "seed", vnum(seed));
      }
      if (!c.has("trim")) put(a, "trim", vnum(0.01));
      Ctx sc{c.fn, &a, std::string(), {}};
      if (!dmlx(sc, r)) {
        c.err = sc.err;
        return false;
      }
      return true;
    };
    Val a, b;
    CK(dml("ate", nullptr, a));
    CK(dml("atte", &field(a, "pred"), b));
    const double z = clab_qnorm(0.975);
    const double e[2] = {val1(field(a, "coef")), val1(field(b, "coef"))},
                 se[2] = {val1(field(a, "se")), val1(field(b, "se"))};
    for (int k = 0; k < 2; ++k) {
      rc[0].push_back(vstr(s.nm));
      rc[1].push_back(vnum(static_cast<double>(n)));
      rc[2].push_back(vstr(k == 0 ? "ATE" : "ATTE"));
      rc[3].push_back(vnum(e[k]));
      rc[4].push_back(vnum(se[k]));
      rc[5].push_back(vnum(e[k] - z * se[k]));
      rc[6].push_back(vnum(e[k] + z * se[k]));
    }
  }
  static const char *const rn[] = {"sample", "n", "estimand", "est", "se", "lo", "hi"};
  for (int q = 0; q < 7; ++q) {
    Val v = varr();
    v.a = rc[sat<std::size_t>(q)];
    put(out, rn[q], v);
  }
  return true;
}

}  // namespace cm
