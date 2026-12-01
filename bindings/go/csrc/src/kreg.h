// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: the penalised kernel regression shared by
// tpsreg() (thin-plate splines) and krrfit() (kernel ridge regression):
// with a symmetric n x n kernel matrix E, an n x m matrix T of full
// column rank (the unpenalised functions) and y,
//   min_{delta, a} |y - E delta - T a|^2 + lambda delta' E delta,
//   subject to T' delta = 0,
// solved as in Green and Silverman (1994, sec. 7.3): with T = Q [R; 0]
// (Householder) and Q = [Q1 Q2], Q2' E Q2 = U diag(d) U',
//   delta = Q2 U (D + lambda I)^-1 U' Q2' y,  yhat = y - lambda delta,
//   a = R^-1 Q1' (yhat - E delta),  tr H = m + sum_k d_k / (d_k + lambda).
// One eigendecomposition (O(n^3)); then each lambda costs O(n), so GCV
// n RSS / (n - tr H)^2 is minimised on a grid refined by golden section.
#ifndef CLAB_KREG_H
#define CLAB_KREG_H

#include <string>
#include <vector>

#include "svk.h"

namespace svk {

struct Kreg {
  std::vector<double> delta, a, fit, gl, gd, gg;  // gl, gd, gg: the GCV grid
  double lambda = 0, df = 0, rss = 0, gcv = 0;
};
// mode 0: lambda given (lam); 1: tr H = lam; 2: GCV. False with err set.
bool kreg(const Mat &E, const Mat &T, const std::vector<double> &y, int mode, double lam, Kreg &o, std::string &err);

}  // namespace svk

#endif
