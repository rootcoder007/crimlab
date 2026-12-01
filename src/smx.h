// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: the types and functions of smx.cpp (Minkowski
// SMACOF and the tunnelling step) that tnl.cpp uses; the CLI compiles
// each source alone, the R build includes both in one group.
#ifndef CLAB_SMX_H
#define CLAB_SMX_H

#include <cstddef>
#include <initializer_list>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace smx {

struct Fit {
  Mat X, C;
  double stress = 0;
  int it = 0;
  bool conv = false;
  bool stop = false;
};

// A tunnelling step: pole strength lam and width om, the number of steps
// nt, the most iterations tmax and poles np of one step, the generator and
// the optional records of the step (see smx.cpp).
struct Tun {
  double lam = 1.0 / 3, om = 0;
  int nt = 100, tmax = 1000, np = 10;
  rng *g = nullptr;
  std::vector<double> *tr = nullptr;
  Mat *y0 = nullptr, *xo = nullptr, *x1 = nullptr;
};

struct Tv {
  double s = 0, lt = 0;
  std::vector<double> P;
};

std::size_t z(int i);
bool intr(std::string &err, double w);
double mdist(const Mat &x, int i, int j, double p);
double rstress(const Mat &X, const Mat &D, const Mat &W, double p, double sm = 0);
Mat ccen(Mat x);
Mat rnormm(rng &g, int r, int c);
bool mstep(const Mat &D, const Mat &W, const Mat &Z, double p, const Mat &E, Mat &X, Mat &C, double eps,
           double sm = 0, int up = 0);
Fit fit(const Mat &D, const Mat &W, Mat X, double p, const Mat &E, int mi, double tol, double eps, double sm = 0,
        int up = 0, bool rx = false);
bool getstr(const Node &a, const char *nm, std::string &s, std::initializer_list<const char *> ok, std::string &err);
bool square(const Mat &d, const char *nm, std::string &err);
double kst1(const Mat &X, const Mat &D, double p, const Mat *W = nullptr);
Mat dmat(const Mat &X, double p);
double tscale(const Mat &D, const Mat &W, double &sw);
Tv tauv(const Mat &X, const Mat &D, const Mat &W, double p, const std::vector<Mat> &Dk, double ss, double lam,
        double om);
void tuw(const Mat &D, const Mat &W, const Mat &Y, double p, const std::vector<Mat> &Dk, const Tv &v, double ss,
         double lam, double om, Mat &W2, Mat &D2);
double mjq(const Mat &X, const Mat &Y, const Mat &D, const Mat &W, double p, double eps);
int tstep(const Mat &D, const Mat &W, const Mat &Xs, double ss, double p, double eps, const Tun &tn, Mat &Y,
          int &it, int &npo);
Mat tunnel(const Mat &D0, const Mat &W, const Mat &X0, double p, int mi, double eps0, int up, bool rx,
           const Tun &tn, bool &stop);
Mat cstart(const Mat &D, int nd);

}  // namespace smx

}  // namespace svk

#endif
