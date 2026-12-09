// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, the i-vector domain of forensic voice comparison (Morrison,
// Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez 2020, Handbook of
// Forensic Statistics sec. 20.5 and appendix 20A): Baum-Welch statistics
// of recordings against a diagonal-covariance UBM, the total variability
// matrix T by EM with the minimum-divergence step and i-vector extraction
// (clab_ivtrn); canonical linear discriminant functions (clab_cldfr); the
// two-covariance PLDA likelihood ratio (clab_pldalr).
#include <cmath>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "sgnl.h"
#include "svk.h"

namespace {

const double kLog2Pi = 1.8378770664093454835606594728112;

// Zeroth and centred first order statistics of one recording (rows a..b-1
// of X): n (G), f (G by M, f[g + G m]).
void bwstat(const double *w, const double *mu, const double *v, int G, int M, const double *X, long long nt,
            long long a, long long b, std::vector<double> &n, std::vector<double> &f) {
  n.assign(G, 0.0);
  f.assign(static_cast<std::size_t>(G) * M, 0.0);
  std::vector<double> lp(G);
  for (long long i = a; i < b; ++i) {
    double mx = -HUGE_VAL;
    for (int g = 0; g < G; ++g) {
      double s = std::log(w[g]);
      for (int m = 0; m < M; ++m) {
        const double e = X[i + nt * m] - mu[g + G * m], vv = v[g + G * m];
        s -= 0.5 * (kLog2Pi + std::log(vv) + e * e / vv);
      }
      lp[g] = s;
      if (s > mx) mx = s;
    }
    double t = 0;
    for (int g = 0; g < G; ++g) t += std::exp(lp[g] - mx);
    for (int g = 0; g < G; ++g) {
      const double ga = std::exp(lp[g] - mx) / t;
      n[g] += ga;
      for (int m = 0; m < M; ++m) f[g + static_cast<std::size_t>(G) * m] += ga * (X[i + nt * m] - mu[g + G * m]);
    }
  }
}

// Posterior of phi for one recording: L^-1 (li) and the mean (ph).
bool post(const svk::Mat &T, const double *v, int G, int M, int R, const std::vector<double> &n,
          const std::vector<double> &f, svk::Mat &li, std::vector<double> &ph) {
  svk::Mat L = svk::eye(R);
  std::vector<double> bv(R, 0.0);
  for (int g = 0; g < G; ++g) {
    for (int m = 0; m < M; ++m) {
      const int row = g * M + m;
      const double iv = 1.0 / v[g + G * m];
      const double fm = f[g + static_cast<std::size_t>(G) * m];
      for (int r = 0; r < R; ++r) {
        const double tr = T(row, r) * iv;
        bv[r] += tr * fm;
        for (int s = 0; s < R; ++s) L(r, s) += n[g] * tr * T(row, s);
      }
    }
  }
  if (!svk::inv(L, li)) return false;
  ph.assign(R, 0.0);
  for (int r = 0; r < R; ++r) {
    kutil::intr(static_cast<double>(R));
    for (int s = 0; s < R; ++s) ph[r] += li(r, s) * bv[s];
  }
  return true;
}

}  // namespace

int clab_ivtrn(const double *w, const double *mu, const double *v, int G, int M, const double *X, long long nt,
               const long long *off, int J, int R, int maxit, int md, int seed, int init, double *T,
               double *iv) CLAB_TRY {
  if (G < 1 || M < 1 || J < 1 || R < 1 || maxit < 0 || off[0] != 0 || off[J] != nt) return CLAB_EARG;
  for (int j = 0; j < J; ++j) {
    if (off[j + 1] <= off[j]) return CLAB_EARG;
  }
  for (int g = 0; g < G; ++g) {
    if (!(w[g] > 0) || !std::isfinite(w[g])) return CLAB_EDOM;
    for (int m = 0; m < M; ++m) {
      if (!std::isfinite(mu[g + G * m]) || !(v[g + G * m] > 0) || !std::isfinite(v[g + G * m])) return CLAB_EDOM;
    }
  }
  for (long long i = 0; i < nt * M; ++i) {
    if (!std::isfinite(X[i])) return CLAB_EDOM;
  }
  const int GM = G * M;
  svk::Mat Tm(GM, R);
  if (init) {
    for (int k = 0; k < GM * R; ++k) Tm.v[k] = T[k];
  } else {
    svk::rng rg(seed);
    for (int k = 0; k < GM * R; ++k) Tm.v[k] = rg.norm();
  }
  std::vector<std::vector<double>> ns(J), fs(J);
  for (int j = 0; j < J; ++j) bwstat(w, mu, v, G, M, X, nt, off[j], off[j + 1], ns[j], fs[j]);
  svk::Mat li;
  std::vector<double> ph;
  for (int it = 0; it < maxit; ++it) {
    std::vector<svk::Mat> A(G, svk::Mat(R, R)), C(G, svk::Mat(M, R));
    svk::Mat Ps(R, R);
    for (int j = 0; j < J; ++j) {
      if (!post(Tm, v, G, M, R, ns[j], fs[j], li, ph)) return CLAB_EDOM;
      for (int r = 0; r < R; ++r) {
        kutil::intr(static_cast<double>(R));
        for (int s = 0; s < R; ++s) {
          const double e = li(r, s) + ph[r] * ph[s];
          Ps(r, s) += e;
          for (int g = 0; g < G; ++g) A[g](r, s) += ns[j][g] * e;
        }
      }
      for (int g = 0; g < G; ++g) {
        for (int m = 0; m < M; ++m) {
          for (int r = 0; r < R; ++r) C[g](m, r) += fs[j][g + static_cast<std::size_t>(G) * m] * ph[r];
        }
      }
    }
    // T_g = C_g A_g^-1 (the order of eq. 20A.7 transposed: T_g is M by R)
    for (int g = 0; g < G; ++g) {
      svk::Mat Ti;
      if (!svk::solve(A[g], svk::tr(C[g]), Ti)) return CLAB_EDOM;  // A symmetric: (C A^-1)' = A^-1 C'
      for (int m = 0; m < M; ++m) {
        for (int r = 0; r < R; ++r) Tm(g * M + m, r) = Ti(r, m);
      }
    }
    if (md) {
      for (double &e : Ps.v) e /= J;
      svk::Mat up;
      if (!svk::chol(Ps, up)) return CLAB_EDOM;
      Tm = svk::mul(Tm, svk::tr(up));  // Q = up', Q Q' = P^-1
    }
  }
  for (int j = 0; j < J; ++j) {
    if (!post(Tm, v, G, M, R, ns[j], fs[j], li, ph)) return CLAB_EDOM;
    for (int r = 0; r < R; ++r) iv[j + static_cast<long long>(J) * r] = ph[r];
  }
  for (int k = 0; k < GM * R; ++k) T[k] = Tm.v[k];
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_cldfr(const double *x, int n, int p, const int *grp, int S, int k, double *W, double *ev,
               double *ctr) CLAB_TRY {
  if (n < 1 || p < 1 || S < 2 || n <= S || k < 1 || k > p || k > S - 1) return CLAB_EARG;
  std::vector<double> ns(S, 0.0);
  svk::Mat gm(S, p);
  for (int i = 0; i < n; ++i) {
    if (grp[i] < 0 || grp[i] >= S) return CLAB_EARG;
    ns[grp[i]] += 1;
    for (int j = 0; j < p; ++j) {
      const double e = x[i + static_cast<long long>(n) * j];
      if (!std::isfinite(e)) return CLAB_EDOM;
      gm(grp[i], j) += e;
    }
  }
  for (int s = 0; s < S; ++s) {
    if (ns[s] < 1) return CLAB_EARG;
    for (int j = 0; j < p; ++j) gm(s, j) /= ns[s];
  }
  for (int j = 0; j < p; ++j) {
    double t = 0;
    for (int i = 0; i < n; ++i) t += x[i + static_cast<long long>(n) * j];
    ctr[j] = t / n;
  }
  svk::Mat Sw(p, p), Sb(p, p);
  for (int a = 0; a < p; ++a) {
    kutil::intr(static_cast<double>(p));
    for (int b = 0; b < p; ++b) {
      double t = 0, u = 0;
      for (int i = 0; i < n; ++i) {
        t += (x[i + static_cast<long long>(n) * a] - gm(grp[i], a)) * (x[i + static_cast<long long>(n) * b] - gm(grp[i], b));
      }
      for (int s = 0; s < S; ++s) u += ns[s] * (gm(s, a) - ctr[a]) * (gm(s, b) - ctr[b]);
      Sw(a, b) = t / (n - S);
      Sb(a, b) = u / (S - 1);
    }
  }
  svk::Mat U, Ui;
  if (!svk::chol(Sw, U) || !svk::inv(U, Ui)) return CLAB_EDOM;
  const svk::Mat A = svk::tmul(Ui, svk::mul(Sb, Ui));
  std::vector<double> val;
  svk::Mat vec;
  svk::eigsym(A, val, vec);
  const svk::Mat V = svk::mul(Ui, vec);
  for (int r = 0; r < k; ++r) {
    ev[r] = val[r];
    for (int j = 0; j < p; ++j) W[j + static_cast<long long>(p) * r] = V(j, r);
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

int clab_pldafit(const double *x, int n, int p, const int *grp, int S, double *mu, double *Sw, double *Sb) CLAB_TRY {
  if (n < 1 || p < 1 || S < 2 || n <= S) return CLAB_EARG;
  std::vector<double> ns(S, 0.0);
  svk::Mat gm(S, p);
  for (int i = 0; i < n; ++i) {
    if (grp[i] < 0 || grp[i] >= S) return CLAB_EARG;
    ns[grp[i]] += 1;
    for (int j = 0; j < p; ++j) {
      const double e = x[i + static_cast<long long>(n) * j];
      if (!std::isfinite(e)) return CLAB_EDOM;
      gm(grp[i], j) += e;
    }
  }
  for (int s = 0; s < S; ++s) {
    if (ns[s] < 1) return CLAB_EARG;
    for (int j = 0; j < p; ++j) gm(s, j) /= ns[s];
  }
  for (int j = 0; j < p; ++j) {
    double t = 0;
    for (int s = 0; s < S; ++s) t += gm(s, j);
    mu[j] = t / S;
  }
  for (int a = 0; a < p; ++a) {
    kutil::intr(static_cast<double>(p));
    for (int b = 0; b < p; ++b) {
      double t = 0, u = 0;
      for (int i = 0; i < n; ++i) {
        t += (x[i + static_cast<long long>(n) * a] - gm(grp[i], a)) * (x[i + static_cast<long long>(n) * b] - gm(grp[i], b));
      }
      for (int s = 0; s < S; ++s) u += (gm(s, a) - mu[a]) * (gm(s, b) - mu[b]);
      Sw[a + p * b] = t / (n - S);
      Sb[a + p * b] = u / (S - 1);
    }
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

namespace {

// log N(y; 0, C) with C = r'r (upper Cholesky r) of size d.
double ldn(const svk::Mat &r, const std::vector<double> &y) {
  const int d = r.r;
  std::vector<double> z(d);
  double q = 0, ld = 0;
  for (int i = 0; i < d; ++i) {  // solve r' z = y (r' lower)
    double s = y[i];
    for (int k = 0; k < i; ++k) s -= r(k, i) * z[k];
    z[i] = s / r(i, i);
    q += z[i] * z[i];
    ld += std::log(r(i, i));
  }
  return -0.5 * d * kLog2Pi - ld - 0.5 * q;
}

}  // namespace

int clab_pldalr(const double *mu, const double *Sw, const double *Sb, int p, const double *vq, const double *vk,
                int m, double *llr) CLAB_TRY {
  if (p < 1 || m < 1) return CLAB_EARG;
  svk::Mat T(p, p), J(2 * p, 2 * p);
  for (int a = 0; a < p; ++a) {
    if (!std::isfinite(mu[a])) return CLAB_EDOM;
    for (int b = 0; b < p; ++b) {
      const double w = Sw[a + p * b], s = Sb[a + p * b];
      if (!std::isfinite(w) || !std::isfinite(s)) return CLAB_EDOM;
      T(a, b) = w + s;
      J(a, b) = w + s;
      J(a + p, b + p) = w + s;
      J(a, b + p) = s;
      J(a + p, b) = s;
    }
  }
  svk::Mat rt, rj;
  if (!svk::chol(T, rt) || !svk::chol(J, rj)) return CLAB_EDOM;
  std::vector<double> yq(p), yk(p), yj(2 * p);
  for (int i = 0; i < m; ++i) {
    for (int a = 0; a < p; ++a) {
      yq[a] = vq[i + static_cast<long long>(m) * a] - mu[a];
      yk[a] = vk[i + static_cast<long long>(m) * a] - mu[a];
      if (!std::isfinite(yq[a]) || !std::isfinite(yk[a])) return CLAB_EDOM;
      yj[a] = yq[a];
      yj[a + p] = yk[a];
    }
    llr[i] = ldn(rj, yj) - ldn(rt, yq) - ldn(rt, yk);
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
