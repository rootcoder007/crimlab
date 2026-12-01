// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels that draw from R's generator (svk::rng) or call a function the
// caller gives: the tables of cxsim(), the rejection ABC of abcbf() and
// the bootstrap optimism of optbs(). A function of the caller is a
// std::function: the R entry (bcbk.cpp) wraps an R closure, clab_jrunf()
// (cli/jcbk.inc) a callback of a binding (a Python, Go, Rust, Java or
// JavaScript function). It returns 0 when it worked, 1 when the caller's
// function failed (err says why) and 2 to stop the whole call (an
// interrupt). Nothing here knows about R.
#ifndef CLAB_CBK_H
#define CLAB_CBK_H

#include <functional>
#include <string>
#include <vector>

#include "svk.h"

namespace cbk {

// The generator after .clseed(seed) of R: set.seed(seed) for a seed from
// -2147483647 to 2147483647; past that, the state made from the seed's
// low 31 bits XORed with the one made from minus its high bits, shifted
// by one word.
void seed(svk::rng &g, double s);

// One person-year table of cxsim() (R's .csdraw()), drawn as R draws it:
// cluster rc (1 to ncl), age group age (1 "18 to 24", 2 "25 to 49", 3
// "50+"), male, treatment cx and count vm.
struct Cxt {
  std::vector<double> vm, cx, male;
  std::vector<int> age, rc;
};
void cxdraw(svk::rng &g, int n, double beta, int ncl, double sdcl, double theta, double b0, double conf, Cxt &t);

// abcbf(): sim(h, m, x) puts m summaries of k numbers simulated under
// proposition h (0 or 1) into x, row by row; dist(x, m, d) puts the
// distance of each of the m rows of x from the observed summary into d
// (an empty dist: the Euclidean distance).
using Sim = std::function<int(int h, int m, std::vector<double> &x, std::string &err)>;
using Dist = std::function<int(const std::vector<double> &x, int m, std::vector<double> &d, std::string &err)>;
struct Abc {
  double bf = 0, rr = 0, tol = 0, a0 = 0, a1 = 0, n0 = 0, n1 = 0;
  std::vector<double> q, ptol, pa0, pa1, pbf, prr;  // the profile
};
// n iterations, prior pr0 of H0 (scaled, in (0, 1)), the tolerance tol
// when hastol, else the q quantile of the distances. False with err:
// "`sim0(n)` must ..." and the like, or the caller's own message.
bool abcbf(const std::vector<double> &obs, int n, double pr0, bool hastol, double q, double tol, svk::rng &g,
           const Sim &sim, const Dist &dist, Abc &r, std::string &err);

// optbs(): fit(rows, err) fits the model to the rows (0-based, with
// repeats; nullptr: the data as given) and keeps it as the current
// model; perf(rows, v, err) puts the measures of the current model on
// those rows into v. 1 from either in a resample drops the resample.
using Fit = std::function<int(const std::vector<int> *rows, std::string &err)>;
using Perf = std::function<int(const std::vector<int> *rows, std::vector<double> &v, std::string &err)>;
struct Obs {
  int k = 0, nok = 0;
  std::vector<double> app, opt, corr, se, rep;  // rep: nb rows of k, row by row, NaN when dropped
};
bool optbs(int n, int nb, svk::rng &g, const Fit &fit, const Perf &perf, Obs &r, std::string &err);

}  // namespace cbk

#endif
