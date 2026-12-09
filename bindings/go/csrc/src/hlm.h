// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A random intercept by restricted or maximum likelihood (hlmfit()), shared by
// the R binding (bhlm.cpp) and clab_jrun() (cli/jhlm.inc). Nothing here knows
// about R, formulas or JSON: the caller hands in the response, the fixed-effect
// design and the group of each row.
//
// The model is y = X b + Z u + e with u ~ N(0, sigma_b^2 I). Writing lambda for
// the ratio of the variance components, V = I + lambda Z Z'. Z is an indicator
// matrix here, so Z'Z is diagonal and the Woodbury inverse costs nothing:
//
//   (I/lambda + Z'Z)^-1 is diagonal, A_j = 1 / (1/lambda + n_j)
//
// which is why a random intercept needs no matrix inversion of size n and no
// iteration over two variance parameters. Everything is profiled onto lambda,
// one dimension, and the likelihood is maximised directly.
#ifndef CLAB_HLM_H
#define CLAB_HLM_H

#include <cstddef>
#include <vector>

namespace hlm {

struct fit {
  std::vector<double> beta;   // fixed effects, in the order of the columns of X
  std::vector<double> se;     // their standard errors
  double lambda = 0.0;        // sigma_b^2 / sigma_e^2
  double sigma2 = 0.0;        // sigma_e^2
  double loglik = 0.0;
  bool ok = false;
  // why there is no fit (ok false): 1, the columns of X listed in alias
  // are constant or a combination of the others; 2, fewer than two groups,
  // or no fewer groups than rows (sigma_b and sigma_e not separately
  // identified); 3, the maximum lies above a ratio of 1e40, which is not
  // reported as an estimate; 4, no fit at any ratio; 5, a value of y or X
  // is not finite (checked first, so that an Inf is not reported as an
  // alias of the other columns)
  int why = 0;
  std::vector<std::size_t> alias;
};

// y (n), X (n x p, column major as R stores it: element (i, j) is X[i + n * j]),
// group (n, 0-based, ngroups of them). reml selects restricted maximum
// likelihood. A fit with ok == false says why (why, alias), and nothing
// else in it should be read. The columns are centred and scaled for the fit
// (dstd.h) and the estimates mapped back, so that they do not depend on the
// origin or the units of a column; the ratio is searched from 1e-10 to 1e40
// and may be 0, the boundary where the groups add no variance.
fit reml(const double *y, const double *x, std::size_t n, std::size_t p,
         const int *group, std::size_t ngroups, bool reml);

} // namespace hlm

#endif
