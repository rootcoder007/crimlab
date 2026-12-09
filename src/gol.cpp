// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, the generalised ordered logit (crimlab.h, gologt()): Peterson
// and Harrell (1990), Williams (2006). Category y in 0..M-1; for each
// threshold j < M - 1, P(y > j) = F(a_j + x b_j) with F the logistic
// distribution function, the slopes of a covariate either one per
// threshold or one for all (held parallel). Fitted by maximum likelihood
// (quasi-Newton steps with the analytic gradient), with the covariance
// from the Hessian and, for each covariate not held parallel, the Wald
// test that its slopes are equal across the thresholds. With fam 1 the
// adjacent-category logit instead, log(P(y = j + 1) / P(y = j)) = a_j +
// x b_j, whose likelihood, gradient and Hessian are clab_acatll(), the one
// place that computes them (gologt(fam = "acat") and acatlg() call it).
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "dstd.h"
#include "kutil.h"
#include "qn.h"

namespace {

using i64 = std::int64_t;

struct gm {
  const int *y;
  const double *x;
  int n, M, p;
  const int *off;  // the first parameter of each covariate's slopes
  const int *par;  // 1: one slope for all the thresholds
};

double expit(double e) { return 1.0 / (1.0 + std::exp(-e)); }

// The negative log-likelihood at u and its gradient into g (when not null);
// HUGE_VAL where a category's probability is not positive.
double nll(const double *u, double *g, void *ctx) {
  const gm &m = *static_cast<const gm *>(ctx);
  const int J = m.M - 1;
  const int np = m.off[m.p];
  if (g != nullptr) {
    for (int k = 0; k < np; ++k) g[k] = 0.0;
  }
  kutil::ksum s;
  for (int i = 0; i < m.n; ++i) {
    const int c = m.y[i];
    // eta at the thresholds c - 1 and c, those that bound category c
    double eta[2] = {0.0, 0.0};
    const int jj[2] = {c - 1, c};
    for (int h = 0; h < 2; ++h) {
      const int j = jj[h];
      if (j < 0 || j >= J) continue;
      double e = u[j];
      for (int k = 0; k < m.p; ++k) e += u[m.off[k] + (m.par[k] ? 0 : j)] * m.x[static_cast<i64>(k) * m.n + i];
      eta[h] = e;
    }
    const double Fa = c == 0 ? 1.0 : expit(eta[0]), Fb = c == J ? 0.0 : expit(eta[1]);
    const double pr = Fa - Fb;
    if (!(pr > 0.0)) return HUGE_VAL;
    s.add(std::log(pr));
    if (g == nullptr) continue;
    const double da = c == 0 ? 0.0 : Fa * (1.0 - Fa) / pr, db = c == J ? 0.0 : -Fb * (1.0 - Fb) / pr;
    for (int h = 0; h < 2; ++h) {
      const int j = jj[h];
      const double dv = h == 0 ? da : db;
      if (j < 0 || j >= J || dv == 0.0) continue;
      g[j] -= dv;
      for (int k = 0; k < m.p; ++k) g[m.off[k] + (m.par[k] ? 0 : j)] -= dv * m.x[static_cast<i64>(k) * m.n + i];
    }
  }
  const double v = -s.val();
  return std::isfinite(v) ? v : HUGE_VAL;
}

// The negative log-likelihood of the adjacent-category logit and its
// gradient (clab_acatll); HUGE_VAL where it is not finite.
double nlla(const double *u, double *g, void *ctx) {
  const gm &m = *static_cast<const gm *>(ctx);
  double ll = 0.0;
  if (clab_acatll(m.y, m.n, m.M, m.x, m.p, m.par, u, &ll, g, nullptr) != CLAB_OK || !std::isfinite(ll)) {
    return HUGE_VAL;
  }
  if (g != nullptr) {
    for (int k = 0; k < m.off[m.p]; ++k) g[k] = -g[k];
  }
  return -ll;
}

// The covariance of the adjacent-category fit: the inverse of minus the
// analytic Hessian (all NaN when it is not positive definite).
int acov(const gm &m, const double *est, double *cov) {
  const int np = m.off[m.p];
  double ll = 0.0;
  int rc = clab_acatll(m.y, m.n, m.M, m.x, m.p, m.par, est, &ll, nullptr, cov);
  if (rc != CLAB_OK) return rc;
  for (i64 q = 0; q < static_cast<i64>(np) * np; ++q) cov[q] = -cov[q];
  if (qn::spdinv(cov, np) != 0) {
    for (i64 q = 0; q < static_cast<i64>(np) * np; ++q) cov[q] = kutil::nan();
  }
  return CLAB_OK;
}

}  // namespace

int clab_acatll(const int *y, int n, int M, const double *x, int p, const int *par, const double *u, double *ll,
                double *g, double *h) CLAB_TRY {
  if (n < 1 || M < 2 || p < 0) return CLAB_EARG;
  const int J = M - 1;
  // the parameter of each covariate's slope at threshold j: off[k] + (par[k] ? 0 : j)
  std::vector<int> off(static_cast<std::size_t>(p) + 1);
  off[0] = J;
  for (int k = 0; k < p; ++k) off[static_cast<std::size_t>(k) + 1] = off[static_cast<std::size_t>(k)] + (par[k] ? 1 : J);
  const int np = off[static_cast<std::size_t>(p)];
  if (g != nullptr) {
    for (int k = 0; k < np; ++k) g[k] = 0.0;
  }
  if (h != nullptr) {
    for (i64 q = 0; q < static_cast<i64>(np) * np; ++q) h[q] = 0.0;
  }
  std::vector<double> S(static_cast<std::size_t>(M)), G(static_cast<std::size_t>(J));
  kutil::ksum s;
  for (int i = 0; i < n; ++i) {
    if (y[i] < 0 || y[i] >= M) return CLAB_EARG;
    // S_m = eta_0 + ... + eta_(m-1), the log of P(y = m) / P(y = 0)
    S[0] = 0.0;
    double mx = 0.0;
    for (int j = 0; j < J; ++j) {
      double e = u[j];
      for (int k = 0; k < p; ++k) e += u[off[static_cast<std::size_t>(k)] + (par[k] ? 0 : j)] * x[static_cast<i64>(k) * n + i];
      S[static_cast<std::size_t>(j) + 1] = S[static_cast<std::size_t>(j)] + e;
      mx = std::fmax(mx, S[static_cast<std::size_t>(j) + 1]);
    }
    double z = 0.0;
    for (int m = 0; m < M; ++m) z += std::exp(S[static_cast<std::size_t>(m)] - mx);
    const double lz = mx + std::log(z);
    s.add(S[static_cast<std::size_t>(y[i])] - lz);
    if (g == nullptr && h == nullptr) continue;
    // G_j = P(y > j), summed from the top
    double up = 0.0;
    for (int j = J - 1; j >= 0; --j) {
      up += std::exp(S[static_cast<std::size_t>(j) + 1] - lz);
      G[static_cast<std::size_t>(j)] = up;
    }
    for (int j = 0; j < J; ++j) {
      // the parameters of eta_j and their coefficients: a_j, then x_ik
      const double r = (y[i] > j ? 1.0 : 0.0) - G[static_cast<std::size_t>(j)];
      for (int a = -1; a < p; ++a) {
        const int ia = a < 0 ? j : off[static_cast<std::size_t>(a)] + (par[a] ? 0 : j);
        const double xa = a < 0 ? 1.0 : x[static_cast<i64>(a) * n + i];
        if (g != nullptr) g[ia] += r * xa;
        if (h == nullptr) continue;
        for (int l = 0; l < J; ++l) {
          const double c = -(G[static_cast<std::size_t>(j > l ? j : l)] - G[static_cast<std::size_t>(j)] *
                                                                            G[static_cast<std::size_t>(l)]);
          for (int b = -1; b < p; ++b) {
            const int ib = b < 0 ? l : off[static_cast<std::size_t>(b)] + (par[b] ? 0 : l);
            const double xb = b < 0 ? 1.0 : x[static_cast<i64>(b) * n + i];
            h[static_cast<i64>(ib) * np + ia] += c * xa * xb;
          }
        }
      }
    }
  }
  *ll = s.val();
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_gologt(const int *y, int n, int M, const double *x, int p, const int *par, int maxit, double *est,
                double *cov, double *wd, double *st) {
  return clab_golfit(0, y, n, M, x, p, par, maxit, est, cov, wd, st);
}

int clab_golfit(int fam, const int *y, int n, int M, const double *x, int p, const int *par, int maxit,
                double *est, double *cov, double *wd, double *st) CLAB_TRY {
  if (n < 2 || M < 3 || p < 0 || maxit < 1 || fam < 0 || fam > 1) return CLAB_EARG;
  const int J = M - 1;
  std::vector<int> off(static_cast<std::size_t>(p) + 1), cnt(static_cast<std::size_t>(M), 0);
  off[0] = J;
  for (int k = 0; k < p; ++k) {
    if (par[k] != 0 && par[k] != 1) return CLAB_EARG;
    off[static_cast<std::size_t>(k) + 1] = off[static_cast<std::size_t>(k)] + (par[k] ? 1 : J);
  }
  for (int i = 0; i < n; ++i) {
    if (y[i] < 0 || y[i] >= M) return CLAB_EARG;
    cnt[static_cast<std::size_t>(y[i])] += 1;
  }
  for (int c = 0; c < M; ++c) {
    if (cnt[static_cast<std::size_t>(c)] == 0) return CLAB_EDOM;
  }
  for (i64 q = 0; q < static_cast<i64>(n) * p; ++q) {
    if (!std::isfinite(x[q])) return CLAB_EDOM;
  }
  const int np = off[static_cast<std::size_t>(p)];
  // start: the intercepts at the logits of the shares above each
  // threshold (adjacent categories: the log ratios of the shares of
  // neighbouring levels, the fit without covariates), every slope 0
  for (int k = 0; k < np; ++k) est[k] = 0.0;
  double above = n;
  for (int j = 0; j < J; ++j) {
    above -= cnt[static_cast<std::size_t>(j)];
    est[j] = fam == 1 ? std::log(static_cast<double>(cnt[static_cast<std::size_t>(j) + 1]) /
                                 cnt[static_cast<std::size_t>(j)])
                      : std::log(above / (n - above));
  }
  // the fit is on the covariates centred and scaled (dstd.h) and mapped
  // back below, so that the steps, the gradient tolerance and the
  // differences of the Hessian do not depend on their origin or units
  std::vector<double> xz;
  const dstd::Std sd = dstd::make(x, static_cast<std::size_t>(n), static_cast<std::size_t>(p), true, xz);
  gm m{y, xz.data(), n, M, p, off.data(), par};
  std::vector<double> w(static_cast<std::size_t>(np) * np + 5 * static_cast<std::size_t>(np));
  double fv = 0.0;
  int it = 0;
  const int c = qn::min(np, est, fam == 1 ? nlla : nll, &m, maxit, 1e-8, &fv, &it, w.data(),
                        static_cast<double>(n) * (p + 2));
  if (kutil::stop(0.0)) return CLAB_EINTR;
  if (c < 0 || !std::isfinite(fv)) return CLAB_EDOM;
  if (fam == 1) {
    const int rc = acov(m, est, cov);
    if (rc != CLAB_OK) return rc;
  } else {
    std::vector<double> hw(3 * static_cast<std::size_t>(np));
    qn::hcov(np, est, nll, &m, cov, hw.data());
  }
  {
    dstd::Map mp(static_cast<std::size_t>(np));
    std::vector<long> pc(static_cast<std::size_t>(p));
    for (int j = 0; j < J; ++j) {
      for (int k = 0; k < p; ++k) pc[static_cast<std::size_t>(k)] = off[static_cast<std::size_t>(k)] + (par[k] ? 0 : j);
      mp.blk(sd, j, pc.data());
    }
    mp.back(est, cov);
  }
  // the Wald test that a covariate's J slopes are equal: the J - 1
  // differences from the first, D b, against D V D'
  const int q = J - 1;
  std::vector<double> a(static_cast<std::size_t>(q) * q), b(static_cast<std::size_t>(q));
  for (int k = 0; k < p; ++k) {
    double *o = wd + 3 * k;
    if (par[k]) {
      o[0] = o[1] = o[2] = kutil::nan();
      continue;
    }
    const int f = off[static_cast<std::size_t>(k)];
    auto V = [&](int r, int s) { return cov[static_cast<i64>(f + s) * np + f + r]; };
    for (int r = 0; r < q; ++r) {
      b[static_cast<std::size_t>(r)] = est[f] - est[f + r + 1];
      for (int s = 0; s < q; ++s) {
        a[static_cast<std::size_t>(s) * q + r] = V(0, 0) - V(0, s + 1) - V(r + 1, 0) + V(r + 1, s + 1);
      }
    }
    if (!std::isfinite(V(0, 0)) || qn::spdinv(a.data(), q) != 0) {
      o[0] = o[2] = kutil::nan();
      o[1] = q;
      continue;
    }
    double w2 = 0.0;
    for (int r = 0; r < q; ++r) {
      kutil::intr(static_cast<double>(q));
      for (int s = 0; s < q; ++s) w2 += b[static_cast<std::size_t>(r)] * a[static_cast<std::size_t>(s) * q + r] *
                                         b[static_cast<std::size_t>(s)];
    }
    o[0] = w2;
    o[1] = q;
    o[2] = clab_pchisq(w2, q, 0);
  }
  st[0] = -fv;
  st[1] = it;
  st[2] = c;
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
