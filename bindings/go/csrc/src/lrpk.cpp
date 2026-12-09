// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The helpers of the learners of lrn2.h and lrpk, the forecasts of the
// model one of them keeps ("crimlab model", version 1): R's lrprd() and
// predict() methods and the command line's lrprd call it alike.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

#include "kutil.h"
#include "lrn2.h"

namespace lr2 {

using svk::msg;

void samp(svk::rng &g, int n, int k, int *out) {
  std::vector<int> x(static_cast<std::size_t>(n));
  std::iota(x.begin(), x.end(), 0);
  for (int i = 0; i < k; ++i) {
    const int j = static_cast<int>(g.index(n));
    out[i] = x[j];
    x[j] = x[--n];
  }
}

Node svec(const std::vector<std::string> &s) {
  Node n;
  n.k = Node::STR;
  n.s = s;
  return n;
}

bool getcls(const Node &a, int n, std::vector<int> &k, std::vector<std::string> &lev, std::string &err) {
  const Node *y = a.at("y");
  std::vector<std::string> s;
  if (y && y->k == Node::STR) {
    s = y->s;
  } else if (y && (y->k == Node::NUM || y->k == Node::INT || y->k == Node::LGL)) {
    for (double v : y->d) {
      char b[32];
      std::snprintf(b, sizeof b, "%.15g", v);
      s.emplace_back(std::isnan(v) ? "" : b);
    }
  }
  if (static_cast<int>(s.size()) != n) {
    err = msg("`y` must hold one class per row of `x`, %d.", n);
    return false;
  }
  const Node *l = a.at("lev");
  if (l && l->k == Node::STR) {
    lev = l->s;
  } else {
    lev = s;
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  }
  k.assign(static_cast<std::size_t>(n), -1);
  for (int i = 0; i < n; ++i) {
    const auto it = std::find(lev.begin(), lev.end(), s[i]);
    if (s[i].empty() || it == lev.end()) {
      err = msg("`y` must hold no missing class and only the classes of `lev`.");
      return false;
    }
    k[i] = static_cast<int>(it - lev.begin());
  }
  return true;
}

bool getx(const Node &a, Mat &x, Mat &z, std::string &err) {
  if (!svk::getm(a, "x", x, err)) return false;
  if (!svk::getm(a, "newx", z, err, false, true)) return false;
  if (!z.v.empty() && z.c != x.c) {
    if (z.c == 1 && z.r == x.c) {
      z.r = 1;
      z.c = x.c;
    } else {
      err = msg("`newx` must have the %d columns of `x`.", x.c);
      return false;
    }
  }
  for (double v : x.v) {
    if (!std::isfinite(v)) {
      err = "`x` must hold finite numbers with no missing values.";
      return false;
    }
  }
  return true;
}

bool getch(const Node &a, const char *nm, const char *const *ch, int n, int &k, std::string &err) {
  const Node *v = a.at(nm);
  k = 0;
  if (!v) return true;
  for (int i = 0; v->k == Node::STR && v->s.size() == 1 && i < n; ++i) {
    if (v->s[0] == ch[i]) {
      k = i;
      return true;
    }
  }
  std::string all;
  for (int i = 0; i < n; ++i) all += std::string(i ? ", \"" : "\"") + ch[i] + "\"";
  err = msg("`%s` must be one of %s.", nm, all.c_str());
  return false;
}

Node mhead(const char *kind, int p, const Node &a) {
  Node m = svk::list();
  m.add("fmt", svk::str("crimlab model"));
  m.add("ver", svk::ival(1));
  m.add("kind", svk::str(kind));
  m.add("p", svk::ival(p));
  const Node *nm = a.at("nm");
  if (nm && nm->k == Node::STR && static_cast<int>(nm->s.size()) == p) {
    m.add("nm", *nm);
  } else {
    std::vector<std::string> s;
    for (int j = 1; j <= p; ++j) s.push_back("x" + std::to_string(j));
    m.add("nm", svec(s));
  }
  return m;
}

bool mnum(const Node &m, const char *f, int n, std::vector<double> &v, std::string &err) {
  const Node *x = m.at(f);
  const bool ok = x && (x->k == Node::NUM || x->k == Node::INT || x->k == Node::LGL) &&
                  (n < 0 || static_cast<int>(x->d.size()) == n);
  if (ok) v = x->d;
  for (std::size_t i = 0; ok && i < v.size(); ++i) {
    if (!std::isfinite(v[i])) {
      err = msg("`mdl$%s` must hold finite numbers.", f);
      return false;
    }
  }
  if (!ok) err = n < 0 ? msg("`mdl$%s` must be numbers.", f) : msg("`mdl$%s` must have %d values.", f, n);
  return ok;
}

bool mint(const Node &m, const char *f, int n, std::vector<int> &v, std::string &err) {
  std::vector<double> d;
  if (!mnum(m, f, n, d, err)) return false;
  v.resize(d.size());
  for (std::size_t i = 0; i < d.size(); ++i) {
    if (d[i] != std::floor(d[i]) || std::fabs(d[i]) > 2147483647.0) {
      err = msg("`mdl$%s` must hold whole numbers.", f);
      return false;
    }
    v[i] = static_cast<int>(d[i]);
  }
  return true;
}

}  // namespace lr2

namespace svk {

// lrpk: mdl (a kept model of rsfor, xgbst, dnnfit or svmkr), newx, type?
bool k_lrpk(const Node &a, Node &out, std::string &err) {
  const Node *m = a.at("mdl");
  const Node *f = m ? m->at("fmt") : nullptr;
  if (!m || m->k != Node::LIST || !f || f->k != Node::STR || f->s.size() != 1 || f->s[0] != "crimlab model") {
    err = "`mdl` must be a kept model: the `port` of rsfor(), xgbst(), dnnfit() or svmkr().";
    return false;
  }
  std::vector<double> v;
  if (!lr2::mnum(*m, "ver", 1, v, err) || v[0] != 1) {
    err = "`mdl` is a model of another format version; this crimlab reads version 1.";
    return false;
  }
  if (!lr2::mnum(*m, "p", 1, v, err) || !(v[0] >= 1) || v[0] != std::floor(v[0])) {
    err = "`mdl$p` must be one whole number.";
    return false;
  }
  const int p = static_cast<int>(v[0]);
  const Node *nm = m->at("nm");
  if (!nm || nm->k != Node::STR || static_cast<int>(nm->s.size()) != p) {
    err = msg("`mdl$nm` must name the %d columns.", p);
    return false;
  }
  Mat z;
  if (!getm(a, "newx", z, err)) return false;
  if (z.c != p && z.c == 1 && z.r == p) {
    z.r = 1;
    z.c = p;
  }
  if (z.c != p) {
    err = msg("`newx` must have the %d columns of the model.", p);
    return false;
  }
  for (double x : z.v) {
    if (!std::isfinite(x)) {
      err = "`newx` must hold finite numbers with no missing values.";
      return false;
    }
  }
  const Node *t = a.at("type");
  std::string ty;
  if (t) {
    if (t->k != Node::STR || t->s.size() != 1) {
      err = "`type` must be one string.";
      return false;
    }
    ty = t->s[0];
  }
  const Node *k = m->at("kind");
  const std::string kd = k && k->k == Node::STR && k->s.size() == 1 ? k->s[0] : "";
  if (kd == "rsfor") return lr2::prsfor(*m, z, ty, out, err);
  if (kd == "xgbst") return lr2::pxgbst(*m, z, ty, out, err);
  if (kd == "dnnfit") return lr2::pdnnfit(*m, z, ty, out, err);
  if (kd == "svmkr") return lr2::psvmkr(*m, z, ty, out, err);
  err = "`mdl$kind` must be \"rsfor\", \"xgbst\", \"dnnfit\" or \"svmkr\".";
  return false;
}

// --- rcalib() --------------------------------------------------------------

// The isotonic fit of rcalib(): the weighted means of y per distinct score
// of positive weight (sums as R's sum()), pooled by adjacent violators;
// the first score lo, the mean prob and the rows n of each step.
bool k_rciso(const Node &a, Node &out, std::string &err) {
  std::vector<double> s, y, w;
  if (!getv(a, "s", s, err) || !getv(a, "y", y, err) || !getv(a, "w", w, err)) return false;
  const std::size_t n = s.size();
  if (y.size() != n || w.size() != n) {
    err = "`y` and `w` must have one value per score.";
    return false;
  }
  std::vector<double> u;
  for (std::size_t i = 0; i < n; ++i) {
    if (w[i] > 0) u.push_back(s[i]);
  }
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  const std::size_t m = u.size();
  std::vector<long double> lw(m, 0), ly(m, 0);
  std::vector<double> sn(m, 0);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(w[i] > 0)) continue;
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), s[i]) - u.begin());
    lw[k] += w[i];
    ly[k] += static_cast<long double>(w[i]) * y[i];
    sn[k] += 1;
  }
  std::vector<double> lo(m), bw(m), by(m), bn(m);
  std::size_t top = 0;
  for (std::size_t j = 0; j < m; ++j) {
    lo[top] = u[j];
    bw[top] = static_cast<double>(lw[j]);
    by[top] = static_cast<double>(ly[j]);
    bn[top] = sn[j];
    ++top;
    while (top > 1 && by[top - 2] / bw[top - 2] >= by[top - 1] / bw[top - 1]) {
      bw[top - 2] = bw[top - 2] + bw[top - 1];
      by[top - 2] = by[top - 2] + by[top - 1];
      bn[top - 2] = bn[top - 2] + bn[top - 1];
      --top;
    }
  }
  lo.resize(top);
  bn.resize(top);
  std::vector<double> pr(top);
  for (std::size_t i = 0; i < top; ++i) pr[i] = by[i] / bw[i];
  out.add("lo", vec(lo));
  out.add("prob", vec(pr));
  out.add("n", vec(bn));
  return true;
}

// The calibrated chances of the scores v: the step of the isotonic fit
// (method 1, knots lo and prob), Platt's logistic map of v or of its
// logit (method 0, link 0 logit, 1 identity) or the beta map (method 2),
// with plogis() and qlogis() as R codes them.
bool k_rcmap(const Node &a, Node &out, std::string &err) {
  std::vector<double> v, cf, lo, pr;
  double meth = 0, link = 0;
  if (!getv(a, "v", v, err) || !getd(a, "method", meth, err, 0, 2) || !getd(a, "link", link, err, 0, 1) ||
      !getv(a, "coef", cf, err, false, true) || !getv(a, "lo", lo, err, false, true) ||
      !getv(a, "prob", pr, err, false, true)) {
    return false;
  }
  auto plogis = [](double x) { return 1 / (1 + std::exp(-x)); };
  auto qlogis = [](double p) { return std::log(p / (1. - p)); };
  std::vector<double> p(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double x = v[i];
    if (meth == 1) {
      std::size_t k = static_cast<std::size_t>(std::upper_bound(lo.begin(), lo.end(), x) - lo.begin());
      p[i] = std::isnan(x) || pr.empty() ? std::numeric_limits<double>::quiet_NaN() : pr[std::max<std::size_t>(k, 1) - 1];
    } else if (meth == 0) {
      p[i] = plogis(cf[0] + cf[1] * (link == 0 ? qlogis(x) : x));
    } else {
      p[i] = plogis(cf[0] + cf[1] * std::log(x) - cf[2] * std::log1p(-x));
    }
  }
  out.add("p", vec(p));
  return true;
}

// --- rcours() --------------------------------------------------------------

// The cheapest recourse of each flagged row (score b + x'w above t): every
// combination of whole steps of the stepped features (the first varying
// fastest, as expand.grid()), the rest of the gap closed greedily by the
// continuous features in order of cost per unit of score. nc: the count
// of combinations of the first row past maxcomb (0 when none).
bool k_rcours(const Node &a, Node &out, std::string &err) {
  Mat X;
  std::vector<double> w, act, lo, hi, step, cost;
  double b = 0, t = 0, mx = 0;
  // the bounds: -Inf and Inf (no bound) are R's defaults; R checked them
  auto bnd = [&](const char *nm, std::vector<double> &v) {
    const Node *e = a.at(nm);
    if (!e || !(e->k == Node::NUM || e->k == Node::INT || e->k == Node::LGL) || e->d.empty()) {
      err = msg("`%s` must be a numeric vector.", nm);
      return false;
    }
    v = e->d;
    return true;
  };
  if (!getm(a, "X", X, err) || !getv(a, "w", w, err) || !getd(a, "b", b, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "t", t, err, -HUGE_VAL, HUGE_VAL) || !getv(a, "act", act, err) || !bnd("lo", lo) ||
      !bnd("hi", hi) || !getv(a, "step", step, err) || !getv(a, "cost", cost, err) ||
      !getd(a, "maxcomb", mx, err, 1, HUGE_VAL)) {
    return false;
  }
  const int n = X.r, p = X.c;
  const std::size_t up = static_cast<std::size_t>(p);
  auto score = [&](int i, const Mat *D) {
    double s = 0;
    for (int j = 0; j < p; ++j) s += (X(i, j) + (D ? (*D)(i, j) : 0)) * w[static_cast<std::size_t>(j)];
    return b + s;
  };
  std::vector<double> s(static_cast<std::size_t>(n)), cs(static_cast<std::size_t>(n), 0), nw(s.size());
  Mat D(n, p);
  std::vector<double> rate(up), room(up), d(up);
  for (int i = 0; i < n; ++i) {
    s[static_cast<std::size_t>(i)] = score(i, nullptr);
    const double gap = s[static_cast<std::size_t>(i)] - t;
    if (!(gap > 0)) continue;
    if (kutil::stop(1e3)) {
      err.clear();
      return false;
    }
    std::vector<std::size_t> ci, si;
    for (std::size_t j = 0; j < up; ++j) {
      const double x = X(i, static_cast<int>(j));
      rate[j] = std::fabs(w[j]);
      room[j] = std::fmax(0, w[j] > 0 ? x - lo[j] : hi[j] - x);
      if (act[j] != 0 && rate[j] > 0 && room[j] > 0) (step[j] == 0 ? ci : si).push_back(j);
    }
    std::vector<double> km(si.size());
    long double nc = 1;
    for (std::size_t k = 0; k < si.size(); ++k) {
      const std::size_t j = si[k];
      km[k] = std::fmin(std::floor(room[j] / step[j] + 1e-9), std::ceil(gap / (rate[j] * step[j]) - 1e-9));
      nc *= km[k] + 1;
    }
    if (static_cast<double>(nc) > mx) {
      out.add("nc", num(static_cast<double>(nc)));
      return true;
    }
    std::stable_sort(ci.begin(), ci.end(),
                     [&](std::size_t x, std::size_t y) { return cost[x] / rate[x] < cost[y] / rate[y]; });
    double best = HUGE_VAL;
    std::vector<double> bd(up, 0), ks(si.size(), 0);
    for (;;) {
      std::fill(d.begin(), d.end(), 0.0);
      long double used = 0;
      for (std::size_t k = 0; k < si.size(); ++k) {
        d[si[k]] = ks[k] * step[si[k]];
        used += static_cast<long double>(d[si[k]]) * rate[si[k]];
      }
      double left = gap - static_cast<double>(used);
      for (std::size_t j : ci) {
        if (left <= 0) break;
        d[j] = std::fmin(room[j], left / rate[j]);
        left = left - d[j] * rate[j];
      }
      if (!(left > 1e-12 * std::fmax(1, gap))) {
        long double cc = 0;
        for (std::size_t j = 0; j < up; ++j) cc += static_cast<long double>(cost[j]) * d[j];
        if (static_cast<double>(cc) < best) {
          best = static_cast<double>(cc);
          for (std::size_t j = 0; j < up; ++j) bd[j] = -static_cast<double>((w[j] > 0) - (w[j] < 0)) * d[j];
        }
      }
      std::size_t k = 0;
      while (k < si.size() && ks[k] >= km[k]) ks[k++] = 0;
      if (k == si.size()) break;
      ks[k] += 1;
    }
    cs[static_cast<std::size_t>(i)] = best;
    for (int j = 0; j < p; ++j) D(i, j) = bd[static_cast<std::size_t>(j)];
  }
  for (int i = 0; i < n; ++i) nw[static_cast<std::size_t>(i)] = score(i, &D);
  out.add("s", vec(s));
  out.add("cost", vec(cs));
  out.add("D", mnode(D));
  out.add("new", vec(nw));
  out.add("nc", num(0));
  return true;
}

}  // namespace svk
