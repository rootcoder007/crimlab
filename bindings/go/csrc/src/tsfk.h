// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The fit of tfarim() (tsfk.cpp): the conditional sum of squares of a
// transfer-function ARIMA model, its least-squares start, the Nelder-Mead
// minimum of the concentrated likelihood and the inverse of its
// second-difference Hessian. R reaches it through the kernel table (svk.h:
// rstf) and the command line (cli/jw6a.inc) calls it directly, so the two
// run the same code. Matrices are column-major. Nothing here knows about R.
#ifndef CLAB_TSFK_H
#define CLAB_TSFK_H
#include <array>
#include <cstddef>
#include <vector>

namespace tsk {

// The model: (r, s, b) per input, ARIMA orders, a mean or not.
struct Tsp {
  std::vector<std::array<std::size_t, 3>> tf;  // r, s, b per input
  std::size_t p = 0, d = 0, q = 0;
  bool mean = false;
};

// The parameters split into omega and delta per input, mu, AR and MA.
struct Tpar {
  std::vector<std::vector<double>> w, dl;
  double mu = 0;
  std::vector<double> ar, ma;
};
Tpar tfunp(const std::vector<double> &z, const Tsp &sp);
// The effect path of one input (.tfeff1()).
std::vector<double> tfeff1(const double *x, std::size_t n, const std::vector<double> &w,
                           const std::vector<double> &dl, std::size_t b);

// Residuals a, effects u (n x K), the differenced noise w, the noise nt,
// the sum of squares and the parameters.
struct Tcss {
  std::vector<double> a, u, w, nt;  // u column-major n x K
  double sse = 0;
  Tpar pr;
};
std::vector<double> rdiff(const std::vector<double> &x, std::size_t d);
Tcss tfcss(const std::vector<double> &z, const std::vector<double> &y, const std::vector<double> &xm,
           const Tsp &sp);
std::vector<double> tfstart(const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp,
                            std::size_t np);

// The fit: estimate z (np values), covariance vc (np x np, NaN when the
// Hessian is singular), conv, and the sums of squares at z; na is the
// number of residuals.
void tffit(const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp, std::size_t np, double na,
           std::vector<double> &z, std::vector<double> &vc, bool &conv, Tcss &r);

// .tffc(): the forecasts mn and their psi-weight standard errors se for
// the h rows of future inputs xn (column-major h x K) after the fit r
// with residual variance s2; the sums over inputs and of the squared
// weights in long double as rowSums() and cumsum().
void tffc(const std::vector<double> &y, const std::vector<double> &xm, const std::vector<double> &xn, std::size_t h,
          const Tsp &sp, const Tcss &r, double s2, std::vector<double> &mn, std::vector<double> &se);

}  // namespace tsk

#endif
