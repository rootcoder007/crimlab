// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Causal forest kernel of cfrst(): honest trees on residualised outcome
// and treatment, split by the gradient criterion of generalized random
// forests (Athey, Tibshirani and Wager 2019), leaf moments averaged over
// trees, variance by the bootstrap of little bags; or, with reg, the
// honest regression forest of the same construction on y alone (the
// effect scores of a doubly robust learner). No R headers: the R glue
// (bcfr.cpp) and the JSON entry (cli/jpq.inc) both call it.
#ifndef CLAB_CFR_H
#define CLAB_CFR_H

#include <cstdint>
#include <vector>

namespace cfr {

struct forest {
  int p = 0;                // columns
  int ntree = 0;            // trees, a multiple of 2 (little bags of 2)
  int reg = 0;              // 1: a regression forest of y (w unused)
  std::vector<int> off;     // first node of each tree, ntree + 1 entries
  std::vector<int> var;     // split column of a node, -1 for a leaf
  std::vector<double> thr;  // rows with x <= thr go to lc
  std::vector<int> lc, rc;  // children, node numbers within the forest
  std::vector<double> st;   // 5 per node over its estimation rows: n,
                            // sum w, sum y, sum w w, sum w y
  std::vector<double> imp;  // 4 x p split counts at depths 1 to 4
};

// Grows the forest on n rows: x column-major n x p, y and w the
// residualised outcome and treatment (w NULL with reg). Returns 0, or 1
// on bad arguments (n < 4, p < 1, ntree < 1, minnode < 1, frac outside
// (0, 0.5], imb outside [0, 0.5), w NULL without reg).
int fit(const double *x, int n, int p, const double *y, const double *w, int ntree, int mtry,
        int minnode, double frac, bool hon, double imb, std::uint64_t seed, bool reg,
        forest &f);

// The effect (with reg the mean of y) and its variance at m rows (x
// column-major m x f.p); NaN where the forest's weights leave no
// variation in the treatment.
void predict(const forest &f, const double *x, int m, double *tau, double *var);

// false when the vectors of f are not a forest (lengths, child numbers).
bool valid(const forest &f);

}  // namespace cfr

#endif
