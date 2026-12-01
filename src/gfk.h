// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The fits of gform() and ebwt() (gfk.cpp): the g-formula and
// g-estimation with their least-squares and Newton-Raphson logistic fits
// and the bootstrap, and the dual Newton iteration of entropy balancing.
// R reaches them through the kernel table (svk.h: rsgf, rseb) and the
// command line (cli/jw6b.inc) calls them directly, so the two run the
// same code. Matrices are column-major. Nothing here knows about R.
#ifndef CLAB_GFK_H
#define CLAB_GFK_H
#include <string>
#include <vector>

namespace gfk {

// gform: y, the treatment d (0, 1), x (n x p) with column names nm; est
// 0 g-formula, 1 g-estimation; fam 0 gauss, 1 binom; in: interactions.
// Out: the estimates (names enm), the fit's coefficients (names cnm), the
// bootstrap standard errors over reps resamples drawn as R's runif()
// after set.seed(seed) (NaN with fewer than two that fit) and the number
// of resamples that failed. False with the reason in err.
struct Gfr {
  std::vector<double> est, coef, se;
  std::vector<std::string> enm, cnm;
  double fail = 0;
};
bool gffit(const std::vector<double> &y, const std::vector<double> &d, const std::vector<double> &x,
           const std::vector<std::string> &nm, int est, int fam, bool in, int reps, unsigned seed, Gfr &r,
           std::string &err);

// ebwt: the balance functions cx (n x K, names nm), the treatment d, the
// base weights q, the outcome y (empty: none). Out: the unit weights w,
// lam (on the scale of cx), the treated means m1, the control means m0
// and their weighted means m0w, att (NaN without y), iter, maxg.
struct Ebr {
  std::vector<double> w, lam, m1, m0, m0w;
  double att = 0, maxg = 0;
  int iter = 0;
};
// The balance functions of ebwt: the columns of x (n x p, names nm),
// then their squares (mom >= 2) and cubes (mom 3), named x^2 and x^3.
void ebcx(const std::vector<double> &x, std::size_t n, const std::vector<std::string> &nm, int mom,
          std::vector<double> &cx, std::vector<std::string> &cn);
bool ebfit(const std::vector<double> &cx, const std::vector<std::string> &nm, const std::vector<double> &d,
           const std::vector<double> &q, const std::vector<double> &y, double tol, int maxit, Ebr &r,
           std::string &err);

}  // namespace gfk

#endif
