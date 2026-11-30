// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
