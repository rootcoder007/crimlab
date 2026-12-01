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

}  // namespace svk
