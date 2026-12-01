// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: the support vector machine for two classes with
// the radial kernel K(u, v) = exp(-gamma |u - v|^2) (or the linear, polynomial
// or sigmoid kernel of svmkr()), C-classification with
// a bound C_i for each row, solved by sequential minimal optimisation with
// the second-order working-set selection of Fan, Chen and Lin (2005, JMLR
// 6:1889-1918), as LIBSVM solves it. Kernel columns are computed when
// needed (no cache): O(n p) per iteration, O(n) memory beyond the data.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

namespace {

double rbf(const double *x, std::int64_t ld, int i, const double *z, std::int64_t lz, int k, int p, double g) {
  double s = 0.0;
  for (int j = 0; j < p; ++j) {
    const double d = x[j * ld + i] - z[j * lz + k];
    s += d * d;
  }
  return std::exp(-g * s);
}

// K(x_i, z_k) for kernel kern (lrn.h); the radial one as rbf()
double kv(int kern, double g, double c0, int deg, const double *x, std::int64_t ld, int i, const double *z,
          std::int64_t lz, int k, int p) {
  if (kern == 0) return rbf(x, ld, i, z, lz, k, p, g);
  double s = 0.0;
  for (int j = 0; j < p; ++j) s += x[j * ld + i] * z[j * lz + k];
  if (kern == 1) return s;
  const double u = g * s + c0;
  return kern == 2 ? (deg == 2 ? u * u : std::pow(u, deg)) : std::tanh(u);
}

}  // namespace

int svmfit(const SvmIn &in, SvmOut &o) {
  const int n = in.n, p = in.p;
  if (n < 2 || p < 1 || !(in.gamma > 0.0) || !(in.eps > 0.0) || in.maxit < 1 || in.kern < 0 || in.kern > 3 ||
      in.degree < 1 || !std::isfinite(in.coef0)) {
    return CLAB_EARG;
  }
  for (int i = 0; i < n; ++i) {
    if ((in.y[i] != 1 && in.y[i] != -1) || !(in.c[i] > 0.0)) return CLAB_EARG;
  }
  std::vector<double> a(static_cast<std::size_t>(n), 0.0), G(static_cast<std::size_t>(n), -1.0);
  std::vector<double> Ki(static_cast<std::size_t>(n)), Kj(static_cast<std::size_t>(n)), Kd(Ki);
  auto K = [&](int r, int t) { return kv(in.kern, in.gamma, in.coef0, in.degree, in.x, n, r, in.x, n, t, p); };
  for (int t = 0; t < n; ++t) Kd[t] = K(t, t);
  const double tau = 1e-12;
  auto up = [&](int t) { return (in.y[t] == 1 && a[t] < in.c[t]) || (in.y[t] == -1 && a[t] > 0.0); };
  auto low = [&](int t) { return (in.y[t] == 1 && a[t] > 0.0) || (in.y[t] == -1 && a[t] < in.c[t]); };
  int it = 0;
  for (; it < in.maxit; ++it) {
    if (kutil::stop(static_cast<double>(n) * p)) return CLAB_EINTR;
    int i = -1;
    double gm = -HUGE_VAL;
    for (int t = 0; t < n; ++t) {
      if (up(t) && -in.y[t] * G[t] >= gm) {
        if (-in.y[t] * G[t] > gm || i < 0) i = t;
        gm = -in.y[t] * G[t];
      }
    }
    double gm2 = -HUGE_VAL;
    int j = -1;
    double best = HUGE_VAL;
    if (i >= 0) {
      for (int t = 0; t < n; ++t) Ki[t] = K(i, t);
    }
    for (int t = 0; t < n && i >= 0; ++t) {
      if (!low(t)) continue;
      gm2 = std::fmax(gm2, in.y[t] * G[t]);
      const double b = gm + in.y[t] * G[t];
      if (b > 0.0) {
        double q = Kd[i] + Kd[t] - 2.0 * Ki[t];
        if (q <= 0.0) q = tau;
        if (-b * b / q < best) {
          best = -b * b / q;
          j = t;
        }
      }
    }
    if (i < 0 || j < 0 || gm + gm2 < in.eps) break;
    for (int t = 0; t < n; ++t) Kj[t] = K(j, t);
    // the two-variable step of LIBSVM (Solver::Solve), with Q_ij = y_i y_j K_ij
    const double Ci = in.c[i], Cj = in.c[j], oi = a[i], oj = a[j];
    const double yi = in.y[i], yj = in.y[j];
    if (yi != yj) {
      double q = Kd[i] + Kd[j] - 2.0 * Ki[j];
      if (q <= 0.0) q = tau;
      const double d = (-G[i] - G[j]) / q, df = a[i] - a[j];
      a[i] += d;
      a[j] += d;
      if (df > 0.0 && a[j] < 0.0) {
        a[j] = 0.0;
        a[i] = df;
      } else if (df <= 0.0 && a[i] < 0.0) {
        a[i] = 0.0;
        a[j] = -df;
      }
      if (df > Ci - Cj && a[i] > Ci) {
        a[i] = Ci;
        a[j] = Ci - df;
      } else if (df <= Ci - Cj && a[j] > Cj) {
        a[j] = Cj;
        a[i] = Cj + df;
      }
    } else {
      double q = Kd[i] + Kd[j] - 2.0 * Ki[j];
      if (q <= 0.0) q = tau;
      const double d = (G[i] - G[j]) / q, sm = a[i] + a[j];
      a[i] -= d;
      a[j] += d;
      if (sm > Ci && a[i] > Ci) {
        a[i] = Ci;
        a[j] = sm - Ci;
      } else if (sm <= Ci && a[j] < 0.0) {
        a[j] = 0.0;
        a[i] = sm;
      }
      if (sm > Cj && a[j] > Cj) {
        a[j] = Cj;
        a[i] = sm - Cj;
      } else if (sm <= Cj && a[i] < 0.0) {
        a[i] = 0.0;
        a[j] = sm;
      }
    }
    const double di = a[i] - oi, dj = a[j] - oj;
    for (int t = 0; t < n; ++t) G[t] += in.y[t] * (yi * Ki[t] * di + yj * Kj[t] * dj);
  }
  // The decomposition stops once the largest violation of the optimality
  // conditions falls below eps, anywhere within eps of the optimum, and
  // where it stops follows the last bits of exp(): on FreeBSD's libm the
  // decision values of the reference case moved by 5e-7. A converged fit
  // is therefore finished exactly: with the rows at a bound held there, the
  // free multipliers solve the optimality conditions, a linear system
  // (Q_FF a_F + y_F nu = 1 - Q_FB a_B, y_F'a_F = -y_B'a_B). The solution
  // is kept when it lies inside the box; else the decomposition's stands.
  // ponytail: up to 1000 free rows and 5000 rows (a dense solve), beyond
  // that the decomposition's answer to eps
  if (it < in.maxit && n <= 5000) {
    std::vector<int> F;
    for (int t = 0; t < n; ++t) {
      if (a[t] > 0.0 && a[t] < in.c[t]) F.push_back(t);
    }
    const int m = static_cast<int>(F.size());
    if (m > 0 && m <= 1000) {
      const int w = m + 1;
      std::vector<double> A(static_cast<std::size_t>(w) * (w + 1), 0.0);
      auto at = [&](int r, int c) -> double & { return A[static_cast<std::size_t>(r) * (w + 1) + c]; };
      double rb = 0.0;
      for (int t = 0; t < n; ++t) {
        if (a[t] >= in.c[t]) rb -= in.y[t] * a[t];
      }
      for (int r = 0; r < m; ++r) {
        const int t = F[r];
        double rhs = 1.0;
        for (int u = 0; u < n; ++u) {
          if (a[u] >= in.c[u]) rhs -= in.y[t] * in.y[u] * K(t, u) * a[u];
        }
        for (int c = 0; c < m; ++c) at(r, c) = in.y[t] * in.y[F[c]] * K(t, F[c]);
        at(r, m) = in.y[t];
        at(r, w) = rhs;
        at(m, r) = in.y[t];
      }
      at(m, w) = rb;
      double big = 0.0;
      for (double v : A) big = std::fmax(big, std::fabs(v));
      bool ok = true;
      for (int c = 0; c < w && ok; ++c) {
        int pv = c;
        for (int r = c + 1; r < w; ++r) {
          if (std::fabs(at(r, c)) > std::fabs(at(pv, c))) pv = r;
        }
        if (!(std::fabs(at(pv, c)) > 1e-12 * big)) {
          ok = false;
          break;
        }
        if (pv != c) {
          for (int k = c; k <= w; ++k) std::swap(at(c, k), at(pv, k));
        }
        for (int r = c + 1; r < w; ++r) {
          const double f = at(r, c) / at(c, c);
          if (f == 0.0) continue;
          for (int k = c; k <= w; ++k) at(r, k) -= f * at(c, k);
        }
      }
      std::vector<double> sol(static_cast<std::size_t>(w));
      for (int r = w - 1; r >= 0 && ok; --r) {
        double v = at(r, w);
        for (int k = r + 1; k < w; ++k) v -= at(r, k) * sol[k];
        sol[r] = v / at(r, r);
      }
      for (int r = 0; r < m && ok; ++r) {
        const double c = in.c[F[r]];
        // a multiplier that sits at a bound at the optimum solves to
        // within rounding of it: held at the bound
        if (sol[r] < -1e-9 * c || sol[r] > c * (1 + 1e-9)) ok = false;
        sol[r] = std::fmin(std::fmax(sol[r], 0.0), c);
      }
      if (ok) {
        for (int r = 0; r < m; ++r) a[F[r]] = sol[r];
        for (int t = 0; t < n; ++t) {
          double g = -1.0;
          for (int u = 0; u < n; ++u) {
            if (a[u] > 0.0) g += in.y[t] * in.y[u] * K(t, u) * a[u];
          }
          G[t] = g;
        }
      }
    }
  }
  // rho: the mean of y_t G_t over the free rows, else the middle of the
  // feasible interval (LIBSVM's calculate_rho)
  double ub = HUGE_VAL, lb = -HUGE_VAL, sf = 0.0;
  int nf = 0;
  for (int t = 0; t < n; ++t) {
    const double yg = in.y[t] * G[t];
    const bool atu = a[t] >= in.c[t], atl = a[t] <= 0.0;
    if (atu) {
      if (in.y[t] == -1) ub = std::fmin(ub, yg);
      else lb = std::fmax(lb, yg);
    } else if (atl) {
      if (in.y[t] == 1) ub = std::fmin(ub, yg);
      else lb = std::fmax(lb, yg);
    } else {
      ++nf;
      sf += yg;
    }
  }
  o = SvmOut();
  o.rho = nf > 0 ? sf / nf : 0.5 * (ub + lb);
  o.iter = it;
  o.conv = it < in.maxit;
  double obj = 0.0;
  for (int t = 0; t < n; ++t) {
    obj += a[t] * (G[t] - 1.0);
    if (a[t] > 0.0) {
      o.sv.push_back(t);
      o.coef.push_back(in.y[t] * a[t]);
    }
  }
  o.obj = 0.5 * obj;
  o.dec.resize(static_cast<std::size_t>(n));
  svmrunk(in.x, n, p, o.sv.data(), static_cast<int>(o.sv.size()), o.coef.data(), o.rho, in.kern, in.gamma, in.coef0,
          in.degree, in.x, n, o.dec.data());
  return CLAB_OK;
}

void svmrun(const double *x, int n, int p, const int *sv, int ns, const double *coef, double rho, double gamma,
            const double *z, int nz, double *dec) {
  svmrunk(x, n, p, sv, ns, coef, rho, 0, gamma, 0.0, 3, z, nz, dec);
}

void svmrunk(const double *x, int n, int p, const int *sv, int ns, const double *coef, double rho, int kern,
             double gamma, double coef0, int degree, const double *z, int nz, double *dec) {
  for (int k = 0; k < nz; ++k) {
    double s = -rho;
    for (int q = 0; q < ns; ++q) s += coef[q] * kv(kern, gamma, coef0, degree, x, n, sv[q], z, nz, k, p);
    dec[k] = s;
  }
}

}  // namespace lrx
