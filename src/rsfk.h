// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The likelihoods and fits of the road-safety models with an optimiser:
// zicnt(), cmpreg(), nbmix(), nstlgt(), mxlgt() and gpdmle() (rsfk.cpp).
// R reaches the fits through the kernel table (svk.h: rszi, rscm,
// rsnm, rsnl, rsmx, rsgp) and the command line (cli/jrsf.inc) calls
// them directly, so both start from the same point, minimise with the
// same qn::min() (gradient tolerance 1e-8) and invert the same Hessian.
// Matrices are column-major. Nothing here knows about R.
#ifndef CLAB_RSFK_H
#define CLAB_RSFK_H
#include <cstddef>
#include <vector>

namespace rsk {

// A fit: the estimate t, its covariance v (q x q), the minimum fv of the
// negative log-likelihood (f0: of the first stage, where there is one),
// the steps it and the code rc of qn::min() (1: converged); st is 0, or
// 1 when the information matrix is not positive definite, 2 when the
// normalising sum of cmpreg needs more than 131072 terms, 3 when no start
// of nbmix gives a finite likelihood, 4 when a component of nbmix reaches
// the Poisson boundary (mu / theta below 1e-4 for every unit) or the
// data of gpdmle are constant.
struct Fit {
  std::vector<double> t, v;
  double fv = 0, f0 = 0;
  int it = 0, rc = -1, st = 0;
};

// Count-part pieces at one unit (.zicp()); th <= 0 means Poisson.
struct Zcp {
  double lf, lf0, d, d0, dt, dt0, mu;
};
Zcp zicp(double y, double eta, double th);
// log(1 + exp(t)) as the log1pexp() of R computes it.
double l1pe(double t);

// zicnt and cmpreg: counts y, designs x (n x px) and z (n x pz), offset.
struct Zid {
  const std::vector<double> *y, *x, *z, *off;
  int px, pz;
  bool nb, hu;
};
double zinll(const double *t, double *g, void *vp);
// From b = (log mean y - mean offset, 0, ...), the rest 0.
void zifit(const Zid &d, int maxit, Fit &f);
bool cmz(const std::vector<double> &eta, const std::vector<double> &nu, std::vector<double> &lz,
         std::vector<double> &e1, std::vector<double> &et, std::vector<double> &vr);
void cmlin(const Zid &d, const double *t, std::vector<double> &eta, std::vector<double> &nu);
double cmnll(const double *t, double *g, void *vp);
void cmfit(const Zid &d, int maxit, Fit &f);

// nbmix: k components, p columns of x.
struct Nmd {
  const std::vector<double> *y, *x, *off;
  int p, k;
};
double nmll(const Nmd &d, const double *t, double *g, std::vector<double> &tau, std::vector<double> &mu,
            std::vector<double> &w, std::vector<double> &th);
double nmnll(const double *t, double *g, void *vp);
// nst starts (the quantile start of y / ex, then normals of svk::rng(seed)),
// the best kept, then relabelled by increasing intercept (t and v); ls:
// the log-likelihood of each start (NaN when its start is not finite).
void nmfit(const Nmd &d, const std::vector<double> &ex, int nst, int seed, int maxit, Fit &f,
           std::vector<double> &ls);

// nstlgt: categories yi (0-based), x (n x p), jj categories with reference
// r, m nests, id the nest of each category, fr the nests with more than
// one category and lid the lambda of each; nl lambdas (0: every lambda 1).
struct Nld {
  const std::vector<int> *yi;
  const std::vector<double> *x;
  int p, jj, r, m, nl;
  std::vector<int> id, fr, lid;
};
double lse(const std::vector<double> &a);
double nlll(const Nld &d, const double *t, double *g, std::vector<double> *pr);
double nlnll(const double *t, double *g, void *vp);
// The multinomial logit from 0 (f0), then with d.nl lambdas from it and
// log lambda 0.
void nlfit(const Nld &d, int maxit, Fit &f);

// mxlgt: rc the columns with a random coefficient (increasing), ln true
// for a log-normal one, rr draws per unit.
struct Mxd {
  const std::vector<int> *yi;
  const std::vector<double> *x;
  std::size_t n, p, jj, rr;
  int r;
  std::vector<std::size_t> rc;
  std::vector<bool> ln;
  std::vector<double> z;  // dimension d, unit i, draw k at (d n + i) rr + k
};
// The radical inverse of k in base b (.mxhal()).
double mxhal(double k, double b);
// d.z: dimension dd from the Halton sequence of the dd-th prime, its
// elements 11 to 10 + n rr, through the normal quantile.
void mxdraw(Mxd &d);
double mxll(const Mxd &d, const double *t, double *g, std::vector<double> *pr);
double mxnll(const double *t, double *g, void *vp);
// The multinomial logit from 0 (f0), then the mixed logit from it with
// every standard deviation 0.1.
void mxfit(const Mxd &d, int maxit, Fit &f);

// gpdmle: the negative log-likelihoods of the excesses y (scale s, shape
// xi) and of the maxima y (location mu); HUGE_VAL outside the support.
double gpnl(const std::vector<double> &y, double s, double xi);
double gvnl(const std::vector<double> &y, double mu, double s, double xi);
// Nelder-Mead of the GPD (ty 0: from log mean y, 0.1) or of the GEV (ty
// 1: from the moment start) on the log scale; t on the natural scale
// (sigma, xi) or (mu, sigma, xi), v the inverse of the Hessian by second
// differences; st 4 when the maxima are constant.
void gpfit(const std::vector<double> &y, int ty, Fit &f);

// curepl(): the residuals y - mu in the order of x (stable), their
// cumulative sums cum and cumulative squares s2 (in long double, as R's
// cumsum()), the band sd, -z sd and z sd, with the drift line removed
// from cum when adj; out flags cum outside the band.
struct Cure {
  std::vector<double> x, res, cum, s2, sd, lo, hi;
  std::vector<int> out;
};
void cure(const std::vector<double> &y, const std::vector<double> &mu, const std::vector<double> &x, double z,
          bool adj, Cure &r);

// spfprd() (R/spfprd.R): the empirical Bayes estimates of the HSM from
// the predictions np = nspf * cmf * cal, the base predictions times their
// factors nb = nspf * cmf, the observed crashes x and the overdispersion
// k (one, or one per site, recycled). Site level (pj false): the weights
// w, the expected crashes e and their variances v, and chat, sum(x) over
// sum(nb). Project level (pj true, x one number): k per site, the terms
// a = k np^2 and b = sqrt(k np), their sums s0 and s1, the sum sp of np,
// the weights w0 and w1, the estimates e0 and e1, and chat, x / sum(nb).
struct Spf {
  std::vector<double> w, e, v, k, a, b;
  double chat = 0, s0 = 0, s1 = 0, sp = 0, w0 = 0, w1 = 0, e0 = 0, e1 = 0;
};
Spf spfeb(const std::vector<double> &np, const std::vector<double> &nb, const std::vector<double> &x,
          const std::vector<double> &k, bool pj);

}  // namespace rsk

#endif
