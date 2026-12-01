// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The design-based causal estimators of cba.cpp (cbatt(), smdbal(),
// evlx()). A sample of units is a list of indices into the data, with
// repeats in a bootstrap sample.
#ifndef CLAB_PEVC_H
#define CLAB_PEVC_H

#include <vector>

namespace pev {

// Outcome y, treatment d (0 or 1, as doubles) and covariates x (n x p,
// column-major) of n units.
struct cdat {
  const double *y, *d, *x;
  int n, p;
};

// The logistic propensity of the units idx (intercept and x), into e (n;
// NaN outside idx); false when the fit fails (separation).
bool pscore(const cdat &c, const std::vector<int> &idx, std::vector<double> &e);

// Inverse probability weighting: tgt 0 ATE, 1 ATT, 2 ATC; each arm's
// weighted sum over its weights (Hajek, norm) or over the number of target
// units, n, n1 or n0 (Horvitz-Thompson).
double ipw(const cdat &c, const std::vector<int> &idx, const std::vector<double> &e, int tgt,
           bool norm = true);

// The influence-function standard error of ipw() on all n units with the
// propensities e taken as known (Lunceford and Davidian 2004): sqrt(sum
// phi_i^2) / n, phi the treated arm's less the controls', each a_i (y_i -
// mu) / pd (Hajek) or (a_i y_i - b_i mu) / pd (Horvitz-Thompson), a_i the
// arm's weight, b_i 1 for a unit its normaliser counts, pd the share of
// target units.
double ipwif(const cdat &c, const std::vector<double> &e, int tgt, bool norm);

// The standard deviation of the n values v (divisor n - 1), the scale of
// a caliper.
double calsd(const std::vector<double> &v, int n);

// g-computation: least squares of y on x in each arm, the mean difference
// of the two predictions over the target units; NaN when a fit fails.
double gcomp(const cdat &c, const std::vector<int> &idx, int tgt);

// Subclassification at the ns quantiles of the propensity among the
// target units: the subclasses' differences of means weighted by their
// target units; NaN when a subclass with target units lacks an arm.
double subcl(const cdat &c, const std::vector<int> &idx, const std::vector<double> &e, int tgt,
             int ns);

// Greedy k:1 nearest-neighbour matching without replacement on the
// propensity, the focal arm (treated for tgt 1, controls for tgt 2) in
// decreasing propensity, within cal (0: none). Out: the pairs (mt focal,
// mc match) and, per matched focal unit, the treated less the control
// (mean of its matches). Returns the matched focal units.
// With repl, matching with replacement: every focal unit takes its k
// nearest units whatever earlier units took. e is the scale of the
// distance (the propensity, or its logit).
int psm(const cdat &c, const std::vector<double> &e, int tgt, int k, double cal,
        std::vector<int> &mt, std::vector<int> &mc, std::vector<double> &dif, bool repl = false);

// The Abadie-Imbens (2006) standard error of the matching estimate of
// psm() (pairs mt, mc; dif per matched focal unit, mean tau), on the
// scale e: sqrt(sum (dif - tau)^2 + sum_j (K_j^2 - K'_j) s_j^2) / m over
// the units j of the other arm, K_j = sum of 1 / k_i over the focal units
// i it matches (k_i their matches), K'_j the sum of 1 / k_i^2, s_j^2 =
// (y_j - y_l)^2 / 2 with l the nearest other unit of j's arm. Out: w (n),
// 1 for a matched focal unit, K_j for the other arm, else 0.
double psmai(const cdat &c, const std::vector<double> &e, int tgt, const std::vector<int> &mt,
             const std::vector<int> &mc, const std::vector<double> &dif, double tau,
             std::vector<double> &w);

// Entropy balancing for the ATT (Hainmueller 2012): w (n), 1 for the
// treated and, for the controls of idx, weights summing to the number of
// treated whose weighted means equal the treated means of x. false when
// the dual's Hessian is singular or Newton does not converge.
bool ebal(const cdat &c, const std::vector<int> &idx, std::vector<double> &w);

// The ATT with the weights of ebal().
double ebatt(const cdat &c, const std::vector<int> &idx, const std::vector<double> &w);

// One covariate's balance: out (4) the treated and control means
// (weighted by w, or not when NULL), the standardised mean difference
// over the unweighted pooled standard deviation, and the variance ratio.
void smd(const double *x, int n, const double *d, const double *w, double *out);

// The E-value (VanderWeele and Ding 2017) of an estimate of type 0 (risk
// ratio), 1 (odds ratio), 2 (hazard ratio) or 3 (standardised difference,
// with sd its standard error) and its limits lo, hi (NaN for none); rare:
// the outcome is rare (an OR or HR is then a RR); tru: NaN for the null, or
// the true value (on the scale of est) the estimate is set against. out
// (3): the risk ratio, its E-value against tru, the E-value of the limit
// nearer tru (1 when the interval holds it; NaN without limits).
void evalue(double est, double lo, double hi, int type, int rare, double sd, double tru,
            double *out);

}  // namespace pev

#endif
