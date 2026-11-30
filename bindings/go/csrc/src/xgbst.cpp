// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// xgbst(): second-order gradient boosting (Chen and Guestrin 2016) of
// regression trees grown depth first to `depth` levels: at a node of rows
// R with gradient sum G and hessian sum H the leaf value is
// -T_alpha(G) / (H + lambda), T the soft threshold, and a cut is the one
// of largest gain (S(G_L, H_L) + S(G_R, H_R) - S(G, H)) / 2 - gamma,
// S(G, H) = T_alpha(G)^2 / (H + lambda), among cuts between distinct
// neighbours with at least minchild hessian on each side. Gaussian,
// binomial (logit), Poisson (log) and K-class softmax losses. Subsamples of
// rows and columns are drawn by svk::rng as R's sample.int() draws them.
#include <algorithm>
#include <cmath>
#include <numeric>

#include "kutil.h"
#include "lrn.h"
#include "lrn2.h"

namespace lr2 {

namespace {

using svk::msg;

const char *const fams[] = {"gaussian", "binomial", "poisson", "multinom"};

double thr(double G, double a) { return G > a ? G - a : G < -a ? G + a : 0.0; }

struct Tr {
  std::vector<int> var, lft, rgt;
  std::vector<double> cut, val;
};

struct Grow {
  const Mat &X;
  const double *g, *h;
  const std::vector<int> &cols;
  double lam, al, gam, mc;
  int depth;
  Tr t;
  double sc(double G, double H) const {
    const double u = thr(G, al);
    return u * u / (H + lam);
  }
  int node(const std::vector<int> &r, int dep);
};

int Grow::node(const std::vector<int> &r, int dep) {
  const int k = static_cast<int>(t.var.size()), m = static_cast<int>(r.size());
  double G = 0.0, H = 0.0;
  for (int i : r) {
    G += g[i];
    H += h[i];
  }
  t.var.push_back(-1);
  t.lft.push_back(-1);
  t.rgt.push_back(-1);
  t.cut.push_back(0.0);
  t.val.push_back(-thr(G, al) / (H + lam));
  if (dep >= depth || m < 2) return k;
  const double base = sc(G, H);
  double bg = 0.0, bc = 0.0;
  int bj = -1;
  std::vector<int> o(static_cast<std::size_t>(m));
  for (int j : cols) {
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](int u, int v) { return X(r[u], j) < X(r[v], j); });
    double GL = 0.0, HL = 0.0, best = -HUGE_VAL;
    int bi = -1;
    for (int i = 0; i + 1 < m; ++i) {
      GL += g[r[o[i]]];
      HL += h[r[o[i]]];
      const double a = X(r[o[i]], j), b = X(r[o[i + 1]], j);
      if (!(a < b) || !(HL >= mc) || !(H - HL >= mc)) continue;
      const double gn = (sc(GL, HL) + sc(G - GL, H - HL) - base) / 2.0 - gam;
      if (gn > best) {
        best = gn;
        bi = i;
      }
    }
    if (bi >= 0 && best > bg + 1e-12) {
      bg = best;
      bj = j;
      bc = (X(r[o[bi]], j) + X(r[o[bi + 1]], j)) / 2.0;
    }
  }
  if (bj < 0) return k;
  std::vector<int> L, R;
  for (int i : r) (X(i, bj) <= bc ? L : R).push_back(i);
  t.var[k] = bj;
  t.cut[k] = bc;
  const int kl = node(L, dep + 1);
  const int kr = node(R, dep + 1);
  t.lft[k] = kl;
  t.rgt[k] = kr;
  return k;
}

// the response of the link F (n x K) for family f
Mat resp(const Mat &F, int f) {
  Mat P = F;
  for (int i = 0; i < F.r; ++i) {
    if (f == 1) P(i, 0) = 1.0 / (1.0 + std::exp(-F(i, 0)));
    if (f == 2) P(i, 0) = std::exp(F(i, 0));
    if (f != 3) continue;
    double mx = F(i, 0), s = 0.0;
    for (int k = 1; k < F.c; ++k) mx = std::max(mx, F(i, k));
    for (int k = 0; k < F.c; ++k) s += (P(i, k) = std::exp(F(i, k) - mx));
    for (int k = 0; k < F.c; ++k) P(i, k) /= s;
  }
  return P;
}

double loss(const Mat &F, const Mat &Y, int f) {
  double s = 0.0;
  for (int i = 0; i < F.r; ++i) {
    const double v = F(i, 0), y = Y(i, 0);
    if (f == 0) s += (y - v) * (y - v);
    if (f == 1) s += std::max(v, 0.0) + std::log1p(std::exp(-std::fabs(v))) - y * v;
    if (f == 2) s += std::exp(v) - y * v;
    if (f != 3) continue;
    double mx = v, e = 0.0, yf = 0.0;
    for (int k = 1; k < F.c; ++k) mx = std::max(mx, F(i, k));
    for (int k = 0; k < F.c; ++k) {
      e += std::exp(F(i, k) - mx);
      yf += Y(i, k) * F(i, k);
    }
    s += mx + std::log(e) - yf;
  }
  return f == 0 ? s / F.r / 2.0 : s / F.r;
}

// the trees of a kept model as ints, each checked to stay inside its tree
bool trees(const Node &m, int p, int nt, std::vector<int> &off, std::vector<int> &var, std::vector<int> &lft,
           std::vector<int> &rgt, std::vector<double> &cut, std::vector<double> &val, std::string &err) {
  std::vector<double> o, v, l, r;
  if (!mnum(m, "off", nt, o, err) || !mnum(m, "var", -1, v, err) || !mnum(m, "lft", static_cast<int>(v.size()), l, err) ||
      !mnum(m, "rgt", static_cast<int>(v.size()), r, err) || !mnum(m, "cut", static_cast<int>(v.size()), cut, err) ||
      !mnum(m, "val", static_cast<int>(v.size()), val, err)) {
    return false;
  }
  const int nn = static_cast<int>(v.size());
  off.assign(o.begin(), o.end());
  var.assign(v.begin(), v.end());
  lft.assign(l.begin(), l.end());
  rgt.assign(r.begin(), r.end());
  for (int t = 0; t < nt; ++t) {
    const int a = off[t], b = t + 1 < nt ? off[t + 1] : nn;
    bool ok = a >= 0 && a < b && b <= nn;
    for (int q = a; ok && q < b; ++q) {
      ok = var[q] < p && (var[q] < 0 || (lft[q] > q && lft[q] < b && rgt[q] > q && rgt[q] < b));
    }
    if (!ok) {
      err = msg("`mdl` tree %d is not a tree of the %d columns.", t + 1, p);
      return false;
    }
  }
  return true;
}

}  // namespace

bool pxgbst(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err) {
  static const char *const ty[] = {"response", "link"};
  Node tn = svk::list();
  if (!type.empty()) tn.add("type", svk::str(type));
  int tk = 0, f = 0;
  std::vector<double> f0, nt;
  if (!getch(tn, "type", ty, 2, tk, err) || !getch(m, "fam", fams, 4, f, err) || !mnum(m, "f0", -1, f0, err) ||
      !mnum(m, "ntree", 1, nt, err)) {
    return false;
  }
  const int K = static_cast<int>(f0.size()), T = static_cast<int>(nt[0]);
  if (K < 1 || (f == 3) != (K > 1) || !(nt[0] >= 1) || nt[0] != T) {
    err = "`mdl$f0` must hold one value (K values for \"multinom\") and `mdl$ntree` a whole number.";
    return false;
  }
  std::vector<int> off, var, lft, rgt;
  std::vector<double> cut, val;
  if (!trees(m, z.c, K * T, off, var, lft, rgt, cut, val, err)) return false;
  const std::vector<int> cat(var.size(), -1), nc(static_cast<std::size_t>(z.c), 0);
  Mat F(z.r, K);
  std::vector<double> fk(static_cast<std::size_t>(z.r));
  for (int k = 0; k < K; ++k) {
    lrx::bstrun(z.v.data(), z.r, nc.data(), f0[k], T, off.data() + static_cast<std::ptrdiff_t>(k) * T, var.data(),
                cut.data(), cat.data(), nullptr, lft.data(), rgt.data(), val.data(), fk.data());
    for (int i = 0; i < z.r; ++i) F(i, k) = fk[i];
  }
  const Mat P = tk == 1 ? F : resp(F, f);
  out.add("pred", K == 1 ? svk::vec(P.v) : svk::mnode(P));
  if (const Node *lv = m.at("lev")) out.add("lev", *lv);
  return true;
}

}  // namespace lr2

namespace svk {

// xgbst: x y fam ntree eta depth lambda alpha gamma minchild subsample colsample lev? nm? newx? seed
bool k_xgbst(const Node &a, Node &out, std::string &err) {
  Mat X, Z;
  int f = 0, nt = 1, dep = 1, seed = 1;
  double eta = 0, lam = 0, al = 0, gam = 0, mc = 0, ss = 1, cs = 1;
  if (!lr2::getx(a, X, Z, err) || !lr2::getch(a, "fam", lr2::fams, 4, f, err) || !geti(a, "ntree", nt, err, 1) ||
      !getd(a, "eta", eta, err, 0, 1) || !geti(a, "depth", dep, err, 1) || !getd(a, "lambda", lam, err, 0, HUGE_VAL) ||
      !getd(a, "alpha", al, err, 0, HUGE_VAL) || !getd(a, "gamma", gam, err, 0, HUGE_VAL) ||
      !getd(a, "minchild", mc, err, 0, HUGE_VAL) || !getd(a, "subsample", ss, err, 0, 1) ||
      !getd(a, "colsample", cs, err, 0, 1) || !geti(a, "seed", seed, err, -2147483647)) {
    return false;
  }
  if (!(eta > 0) || !(ss > 0) || !(cs > 0) || dep > 20) {
    err = "`eta`, `subsample` and `colsample` must be in (0, 1] and `depth` at most 20.";
    return false;
  }
  const int n = X.r, p = X.c;
  std::vector<std::string> lev;
  Mat Y;
  std::vector<double> f0;
  if (f == 3) {
    std::vector<int> k;
    if (!lr2::getcls(a, n, k, lev, err)) return false;
    Y = Mat(n, static_cast<int>(lev.size()));
    for (int i = 0; i < n; ++i) Y(i, k[i]) = 1.0;
    for (int c = 0; c < Y.c; ++c) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += Y(i, c);
      f0.push_back(std::log(s / n));
    }
  } else {
    std::vector<double> y;
    if (!getv(a, "y", y, err) || static_cast<int>(y.size()) != n) {
      if (err.empty()) err = msg("`y` must have one value per row of `x`, %d.", n);
      return false;
    }
    double my = 0;
    for (double v : y) my += v;
    my /= n;
    bool ok = true;
    for (double v : y) ok = ok && (f != 1 || v == 0 || v == 1) && (f != 2 || v >= 0);
    if (f == 1 && (!ok || my == 0 || my == 1)) err = "`y` must be 0 or 1, both present.";
    if (f == 2 && (!ok || my == 0)) err = "`y` must be counts from 0, not all 0.";
    if (!err.empty()) return false;
    f0.push_back(f == 0 ? my : f == 1 ? std::log(my / (1 - my)) : std::log(my));
    Y = Mat(n, 1);
    Y.v = y;
  }
  const int K = Y.c;
  Mat F(n, K);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < K; ++k) F(i, k) = f0[k];
  }
  std::vector<double> ls{lr2::loss(F, Y, f)};
  std::vector<lr2::Tr> tr(static_cast<std::size_t>(K));
  std::vector<std::vector<int>> off(static_cast<std::size_t>(K));
  svk::rng g(seed);
  const int nr = static_cast<int>(std::max(1.0, std::nearbyint(ss * n)));
  const int nc = static_cast<int>(std::max(1.0, std::nearbyint(cs * p)));
  std::vector<int> rows(static_cast<std::size_t>(n)), cols(static_cast<std::size_t>(nc));
  Mat G(n, K), H(n, K);
  for (int m = 0; m < nt; ++m) {
    if (kutil::stop(static_cast<double>(n) * p * K)) {
      err.clear();
      return false;
    }
    if (ss < 1) {
      rows.resize(static_cast<std::size_t>(nr));
      lr2::samp(g, n, nr, rows.data());
      std::sort(rows.begin(), rows.end());
    } else {
      std::iota(rows.begin(), rows.end(), 0);
    }
    lr2::samp(g, p, nc, cols.data());
    std::sort(cols.begin(), cols.end());
    const Mat P = lr2::resp(F, f);
    for (int i = 0; i < n; ++i) {
      for (int k = 0; k < K; ++k) {
        const double u = f == 0 ? F(i, k) : P(i, k);
        G(i, k) = u - Y(i, k);
        H(i, k) = f == 0 ? 1.0 : f == 2 ? u : u * (1 - u);
      }
    }
    for (int k = 0; k < K; ++k) {
      lr2::Grow gr{X, &G.v[static_cast<std::size_t>(k) * n], &H.v[static_cast<std::size_t>(k) * n], cols, lam, al, gam,
                   mc, dep, lr2::Tr()};
      gr.node(rows, 0);
      lr2::Tr &t = tr[k];
      const int b = static_cast<int>(t.var.size());
      off[k].push_back(b);
      for (std::size_t q = 0; q < gr.t.var.size(); ++q) {
        const bool lf = gr.t.var[q] < 0;
        t.var.push_back(gr.t.var[q]);
        t.cut.push_back(gr.t.cut[q]);
        t.lft.push_back(lf ? -1 : gr.t.lft[q] + b);
        t.rgt.push_back(lf ? -1 : gr.t.rgt[q] + b);
        t.val.push_back(lf ? eta * gr.t.val[q] : 0.0);
      }
      for (int i = 0; i < n; ++i) {
        int at = 0;
        while (gr.t.var[at] >= 0) at = X(i, gr.t.var[at]) <= gr.t.cut[at] ? gr.t.lft[at] : gr.t.rgt[at];
        F(i, k) += eta * gr.t.val[at];
      }
    }
    ls.push_back(lr2::loss(F, Y, f));
  }
  Node m = lr2::mhead("xgbst", p, a);
  m.add("fam", str(lr2::fams[f]));
  m.add("ntree", ival(nt));
  m.add("f0", vec(f0));
  if (f == 3) m.add("lev", lr2::svec(lev));
  std::vector<double> o, v, l, r, c, w;
  for (int k = 0; k < K; ++k) {
    const double b = static_cast<double>(v.size());
    for (int q : off[k]) o.push_back(q + b);
    for (std::size_t q = 0; q < tr[k].var.size(); ++q) {
      v.push_back(tr[k].var[q]);
      l.push_back(tr[k].lft[q] < 0 ? -1 : tr[k].lft[q] + b);
      r.push_back(tr[k].rgt[q] < 0 ? -1 : tr[k].rgt[q] + b);
      c.push_back(tr[k].cut[q]);
      w.push_back(tr[k].val[q]);
    }
  }
  m.add("off", ivec(o));
  m.add("var", ivec(v));
  m.add("cut", vec(c));
  m.add("lft", ivec(l));
  m.add("rgt", ivec(r));
  m.add("val", vec(w));
  const Mat P = lr2::resp(F, f);
  out.add("fam", str(lr2::fams[f]));
  out.add("ntree", ival(nt));
  out.add("eta", num(eta));
  out.add("f0", vec(f0));
  if (f == 3) out.add("lev", lr2::svec(lev));
  out.add("loss", vec(ls));
  out.add("fit", K == 1 ? vec(P.v) : mnode(P));
  if (f == 3) {
    std::vector<std::string> cl(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      int b = 0;
      for (int k = 1; k < K; ++k) {
        if (P(i, k) > P(i, b)) b = k;
      }
      cl[i] = lev[b];
    }
    out.add("class", lr2::svec(cl));
  }
  if (!Z.v.empty()) {
    Node pz = list();
    if (!lr2::pxgbst(m, Z, "", pz, err)) return false;
    out.add("pred", *pz.at("pred"));
  }
  out.add("port", m);
  return true;
}

}  // namespace svk
