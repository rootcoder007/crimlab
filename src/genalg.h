// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: a generational genetic algorithm (Holland 1975;
// Goldberg 1989) as a maximiser, one generation at a time, so that the
// fitness can be computed by the core (gasel()) or by the caller between
// steps (gaopt() in R, gastep from any binding): no callback. Chromosomes
// are rows of a population matrix: binary (0/1 genes) or real-coded (genes
// in [lo_j, hi_j]). A step keeps the `elite` fittest rows, then fills the
// population with children of pairs chosen by tournaments of `tour` rows
// (drawn with replacement; the fittest wins, the first drawn on a tie),
// crossed with probability pc (one-point or uniform) and mutated gene by
// gene with probability pm (a flip; or, real-coded, a normal step of sd
// sigma (hi_j - lo_j), clipped to the bounds). Every draw is from
// svk::rng seeded with the step's seed: generation g of a run with seed s
// uses s + 1 + g, the first population s.
#ifndef CLAB_GENALG_H
#define CLAB_GENALG_H

#include <string>
#include <vector>

#include "svk.h"

namespace svk {

struct Ga {
  int real = 0;                // 0 binary, 1 real-coded
  int nv = 0, np = 0;          // genes, population size
  std::vector<double> lo, hi;  // real-coded bounds, nv each
  double pc = 0.8, pm = 0, sigma = 0.1;
  int elite = 2, tour = 3, unif = 1;  // unif 1 uniform, 0 one-point crossover
};
// Reads the settings shared by gastep and gasel from a; false with err.
bool gaget(const Node &a, int nv, Ga &g, std::string &err);
// The first population (np x nv) from seed.
Mat gainit(const Ga &g, int seed);
// The next population from pop and its fitness (larger is better; NaN
// counts as -Inf).
Mat gastep(const Ga &g, const Mat &pop, const std::vector<double> &fit, int seed);

}  // namespace svk

#endif
