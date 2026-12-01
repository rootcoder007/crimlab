// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The learners of crimlab 0.1.0 work package 2 that run as kernels of the
// node table (svk.h): random survival forests (rsfor.cpp), second-order
// boosting (xgbst.cpp), dense networks (dnnfit.cpp), support vector
// machines with four kernels (svmkr.cpp), and lrpk (lrpk.cpp), the
// forecasts of the "crimlab model" each of them keeps. R (C_clab_r_svk),
// the command line and every binding reach them by one table, and every
// random draw is svk::rng's, so one seed gives one result everywhere.
#ifndef CLAB_LRN2_H
#define CLAB_LRN2_H

#include <string>
#include <vector>

#include "svk.h"

namespace lr2 {

using svk::Mat;
using svk::Node;

// sample.int(n, k) of R (without replacement) into out, 0-based.
void samp(svk::rng &g, int n, int k, int *out);
// The classes of y (strings, or numbers written as "%.15g"), coded
// 0..K-1 by lev (given in `lev`, else the sorted distinct labels); n rows.
bool getcls(const Node &a, int n, std::vector<int> &k, std::vector<std::string> &lev, std::string &err);
Node svec(const std::vector<std::string> &s);
// The matrix `x` (finite, at least one row and column) and, when present,
// `newx` with as many columns.
bool getx(const Node &a, Mat &x, Mat &z, std::string &err);
// A choice among the n strings of ch (default ch[0] when absent).
bool getch(const Node &a, const char *nm, const char *const *ch, int n, int &k, std::string &err);
// The head of a kept model: fmt, ver, kind, p, nm (from `nm`, else x1..xp).
Node mhead(const char *kind, int p, const Node &a);
// Reads a field of numbers of a kept model (n values, any when n < 0).
bool mnum(const Node &m, const char *f, int n, std::vector<double> &v, std::string &err);
// The same for a field of whole numbers in the range of int.
bool mint(const Node &m, const char *f, int n, std::vector<int> &v, std::string &err);

// The forecasts of a kept model at the rows of z, type the predict()
// choice (empty: its default); out gets `pred` (and `lev` for classes).
bool prsfor(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err);
bool pxgbst(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err);
bool pdnnfit(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err);
bool psvmkr(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err);

}  // namespace lr2

#endif
