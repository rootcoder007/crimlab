// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// dnnfit(): dense feed-forward networks with several hidden layers of
// logistic or rectified linear units; a linear output with squared error,
// a logistic output with binary entropy, or a softmax with the entropy of
// K classes; the objective sum_i w_i l_i + decay |theta|^2 minimised by
// the BFGS of R's optim() (lrx::vmmin) from given weights or from
// uniforms on (-rang, rang) drawn by svk::rng (R's runif() after
// set.seed(seed)). Layer l maps d_l units to d_{l+1} by a (d_l + 1) x
// d_{l+1} matrix, the bias in its first row; the weights are those
// matrices one after another, column-major.
#include <algorithm>
#include <cmath>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"
#include "lrn2.h"

namespace lr2 {

namespace {

using svk::msg;

const char *const dfam[] = {"gaussian", "binomial", "multinom"};
const char *const acts[] = {"logistic", "relu"};

struct Dn {
  Mat X, Y;
  std::vector<double> w;
  std::vector<int> dims;
  int fam = 0, act = 0;
  double decay = 0.0;
  std::vector<Mat> A;  // the units of each layer, A[0] = X
  Mat eta;
  int L() const { return static_cast<int>(dims.size()) - 1; }
  // the forward pass from the weights th: A and eta
  void fwd(const double *th) {
    A.resize(static_cast<std::size_t>(L()));
    A[0] = X;
    std::size_t o = 0;
    for (int l = 0; l < L(); ++l) {
      const int a = dims[l], b = dims[l + 1], n = X.r;
      Mat Z(n, b);
      for (int c = 0; c < b; ++c) {
        const double *W = th + o + static_cast<std::size_t>(c) * (a + 1);
        for (int i = 0; i < n; ++i) {
          double s = W[0];
          for (int r = 0; r < a; ++r) s += A[l](i, r) * W[r + 1];
          Z(i, c) = l + 1 == L() ? s : act == 0 ? 1.0 / (1.0 + std::exp(-s)) : std::max(s, 0.0);
        }
      }
      o += static_cast<std::size_t>(a + 1) * b;
      if (l + 1 == L()) eta = Z;
      else A[l + 1] = Z;
    }
  }
  double fg(const double *th, double *g);
  static double cfg(const double *th, double *g, void *c) { return static_cast<Dn *>(c)->fg(th, g); }
};

// the response of eta: itself, the logistic, or the softmax by rows
Mat link(const Mat &eta, int fam) {
  Mat P = eta;
  for (int i = 0; i < eta.r && fam > 0; ++i) {
    if (fam == 1) {
      P(i, 0) = 1.0 / (1.0 + std::exp(-eta(i, 0)));
      continue;
    }
    double mx = eta(i, 0), s = 0.0;
    for (int k = 1; k < eta.c; ++k) mx = std::max(mx, eta(i, k));
    for (int k = 0; k < eta.c; ++k) s += (P(i, k) = std::exp(eta(i, k) - mx));
    for (int k = 0; k < eta.c; ++k) P(i, k) /= s;
  }
  return P;
}

double Dn::fg(const double *th, double *g) {
  fwd(th);
  const int n = X.r, K = eta.c;
  double f = 0.0;
  for (int i = 0; i < n; ++i) {
    double l = 0.0;
    if (fam == 0) {
      for (int k = 0; k < K; ++k) l += (Y(i, k) - eta(i, k)) * (Y(i, k) - eta(i, k));
    } else if (fam == 1) {
      const double e = eta(i, 0);
      l = std::max(e, 0.0) + std::log1p(std::exp(-std::fabs(e))) - Y(i, 0) * e;
    } else {
      double mx = eta(i, 0), s = 0.0, ye = 0.0;
      for (int k = 1; k < K; ++k) mx = std::max(mx, eta(i, k));
      for (int k = 0; k < K; ++k) {
        s += std::exp(eta(i, k) - mx);
        ye += Y(i, k) * eta(i, k);
      }
      l = mx + std::log(s) - ye;
    }
    f += w[i] * l;
  }
  std::size_t nw = 0;
  for (int l = 0; l < L(); ++l) nw += static_cast<std::size_t>(dims[l] + 1) * dims[l + 1];
  double ss = 0.0;
  for (std::size_t q = 0; q < nw; ++q) ss += th[q] * th[q];
  f += decay * ss;
  if (!g) return f;
  const Mat P = link(eta, fam);
  Mat D(n, K);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < K; ++k) D(i, k) = w[i] * (fam == 0 ? 2.0 * (eta(i, k) - Y(i, k)) : P(i, k) - Y(i, k));
  }
  std::size_t o = nw;
  for (int l = L() - 1; l >= 0; --l) {
    const int a = dims[l], b = dims[l + 1];
    o -= static_cast<std::size_t>(a + 1) * b;
    for (int c = 0; c < b; ++c) {
      double *G = g + o + static_cast<std::size_t>(c) * (a + 1);
      G[0] = 0.0;
      for (int i = 0; i < n; ++i) G[0] += D(i, c);
      for (int r = 0; r < a; ++r) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += A[l](i, r) * D(i, c);
        G[r + 1] = s;
      }
    }
    if (l == 0) break;
    Mat Dn2(n, a);
    for (int i = 0; i < n; ++i) {
      for (int r = 0; r < a; ++r) {
        double s = 0.0;
        for (int c = 0; c < b; ++c) s += D(i, c) * th[o + static_cast<std::size_t>(c) * (a + 1) + r + 1];
        const double u = A[l](i, r);
        Dn2(i, r) = s * (act == 0 ? u * (1.0 - u) : (u > 0 ? 1.0 : 0.0));
      }
    }
    D = Dn2;
  }
  for (std::size_t q = 0; q < nw; ++q) g[q] += 2.0 * decay * th[q];
  return f;
}

}  // namespace

// the classes of the response P (two classes: P > 0.5; more: the largest)
std::vector<std::string> dcls(const Mat &P, const std::vector<std::string> &lev) {
  std::vector<std::string> s(static_cast<std::size_t>(P.r));
  for (int i = 0; i < P.r; ++i) {
    int b = 0;
    if (P.c == 1) b = P(i, 0) > 0.5;
    for (int k = 1; k < P.c; ++k) {
      if (P(i, k) > P(i, b)) b = k;
    }
    s[i] = lev[b];
  }
  return s;
}

bool pdnnfit(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err) {
  static const char *const ty[] = {"response", "class"};
  Node tn = svk::list();
  if (!type.empty()) tn.add("type", svk::str(type));
  Dn d;
  int tk = 0;
  std::vector<double> dm, th;
  if (!getch(tn, "type", ty, 2, tk, err) || !getch(m, "fam", dfam, 3, d.fam, err) ||
      !getch(m, "act", acts, 2, d.act, err) || !mnum(m, "dims", -1, dm, err) || !mnum(m, "wts", -1, th, err)) {
    return false;
  }
  double nw = 0;
  bool ok = dm.size() >= 2 && dm[0] == z.c;
  for (std::size_t l = 0; ok && l < dm.size(); ++l) ok = dm[l] >= 1 && dm[l] <= 1e6 && dm[l] == std::floor(dm[l]);
  for (std::size_t l = 0; ok && l + 1 < dm.size(); ++l) nw += (dm[l] + 1) * dm[l + 1];
  if (!ok || nw != static_cast<double>(th.size())) {
    err = msg("`mdl$dims` must start at the %d columns and `mdl$wts` hold the weights of those layers.", z.c);
    return false;
  }
  d.dims.clear();
  for (double v : dm) d.dims.push_back(static_cast<int>(v));  // whole numbers in [1, 1e6], checked above
  const Node *lv = m.at("lev");
  const int K = d.dims.back();
  const bool cls = d.fam > 0 && lv && lv->k == Node::STR && static_cast<int>(lv->s.size()) == (d.fam == 1 ? 2 : K);
  if ((d.fam > 0 && !cls) || (d.fam == 1 && K != 1) || (d.fam == 2 && K < 2)) {
    err = "`mdl$lev` must name the classes of the output units.";
    return false;
  }
  if (tk == 1 && d.fam == 0) {
    err = "`type = \"class\"` is for classes.";
    return false;
  }
  d.X = z;
  d.fwd(th.data());
  const Mat P = link(d.eta, d.fam);
  if (cls) out.add("lev", *lv);
  if (tk == 1) out.add("pred", svec(dcls(P, lv->s)));
  else out.add("pred", K == 1 ? svk::vec(P.v) : svk::mnode(P));
  return true;
}

}  // namespace lr2

namespace svk {

// dnnfit: x y size fam act decay w? wts? rang maxit reltol lev? nm? newx? seed
bool k_dnnfit(const Node &a, Node &out, std::string &err) {
  lr2::Dn d;
  Mat Z;
  std::vector<double> sz, th;
  int mx = 0, seed = 1;
  double rang = 0.7, rt = 0;
  if (!lr2::getx(a, d.X, Z, err) || !getv(a, "size", sz, err) || !lr2::getch(a, "fam", lr2::dfam, 3, d.fam, err) ||
      !lr2::getch(a, "act", lr2::acts, 2, d.act, err) || !getd(a, "decay", d.decay, err, 0, HUGE_VAL) ||
      !geti(a, "maxit", mx, err, 0) || !getd(a, "reltol", rt, err, 0, HUGE_VAL) ||
      !getv(a, "w", d.w, err, false, true) || !getv(a, "wts", th, err, false, true)) {
    return false;
  }
  const int n = d.X.r, p = d.X.c;
  for (double s : sz) {
    if (!(s >= 1 && s <= 1000 && s == std::floor(s))) {
      err = "`size` must hold whole numbers from 1 to 1000.";
      return false;
    }
  }
  if (d.w.empty()) d.w.assign(static_cast<std::size_t>(n), 1.0);
  bool okw = static_cast<int>(d.w.size()) == n;
  for (double v : d.w) okw = okw && v >= 0;
  if (!okw) {
    err = msg("`w` must hold %d weights of at least 0.", n);
    return false;
  }
  std::vector<std::string> lev;
  if (d.fam == 0) {
    std::vector<double> y;
    if (!getv(a, "y", y, err)) return false;
    if (static_cast<int>(y.size()) != n) {
      err = msg("`y` must have one value per row of `x`, %d.", n);
      return false;
    }
    d.Y = Mat(n, 1);
    d.Y.v = y;
  } else {
    std::vector<int> k;
    if (!lr2::getcls(a, n, k, lev, err)) return false;
    const int K = static_cast<int>(lev.size());
    if (d.fam == 1 && K != 2) err = "`y` must have two classes.";
    if (K < 2) err = "`y` is constant.";
    if (!err.empty()) return false;
    d.Y = Mat(n, d.fam == 1 ? 1 : K);
    for (int i = 0; i < n; ++i) d.Y(i, d.fam == 1 ? 0 : k[i]) = d.fam == 1 ? k[i] : 1.0;
  }
  d.dims.push_back(p);
  for (double s : sz) d.dims.push_back(static_cast<int>(s));
  d.dims.push_back(d.Y.c);
  double nw = 0;
  for (std::size_t l = 0; l + 1 < d.dims.size(); ++l) nw += (d.dims[l] + 1.0) * d.dims[l + 1];
  if (!cap(nw, 1e6, "the number of weights", err)) return false;
  if (a.at("wts")) {
    if (static_cast<double>(th.size()) != nw) {
      err = msg("`wts` must have %.0f values.", nw);
      return false;
    }
  } else {
    if (!getd(a, "rang", rang, err, 0, HUGE_VAL) || !geti(a, "seed", seed, err, -2147483647)) return false;
    svk::rng g(seed);
    th.resize(static_cast<std::size_t>(nw));
    for (double &t : th) t = (2.0 * g.unif() - 1.0) * rang;
  }
  double fv = 0.0;
  int it = 0;
  const int rc = lrx::vmmin(static_cast<int>(nw), th.data(), &lr2::Dn::cfg, &d, mx, -HUGE_VAL, rt, n * nw, fv, it);
  if (rc == CLAB_EINTR) {
    err.clear();
    return false;
  }
  if (rc != CLAB_OK) {
    err = "the objective is not finite at the starting weights.";
    return false;
  }
  std::vector<double> gr(th.size());
  d.fg(th.data(), gr.data());
  Node m = lr2::mhead("dnnfit", p, a);
  m.add("fam", str(lr2::dfam[d.fam]));
  m.add("act", str(lr2::acts[d.act]));
  m.add("dims", ivec(std::vector<double>(d.dims.begin(), d.dims.end())));
  m.add("wts", vec(th));
  if (d.fam > 0) m.add("lev", lr2::svec(lev));
  Node f = list(), fc = list();
  if (!lr2::pdnnfit(m, d.X, "", f, err) || (d.fam > 0 && !lr2::pdnnfit(m, d.X, "class", fc, err))) return false;
  // the weights as R gives them: one (d_l + 1) x d_{l+1} matrix per layer
  Node wl = list();
  for (std::size_t l = 0, at = 0; l + 1 < d.dims.size(); ++l) {
    Mat w(d.dims[l] + 1, d.dims[l + 1]);
    for (double &e : w.v) e = th[at++];
    wl.l.push_back(mnode(w));
  }
  out.add("wts", std::move(wl));
  out.add("value", num(fv));
  out.add("iter", ival(it));
  out.add("conv", lgl(mx == 0 || it < mx));
  out.add("grad", vec(gr));
  out.add("dims", ivec(std::vector<double>(d.dims.begin(), d.dims.end())));
  if (d.fam > 0) out.add("lev", lr2::svec(lev));
  out.add("fit", *f.at("pred"));
  if (d.fam > 0) out.add("class", *fc.at("pred"));
  if (!Z.v.empty()) {
    Node pz = list();
    if (!lr2::pdnnfit(m, Z, "", pz, err)) return false;
    out.add("pred", *pz.at("pred"));
  }
  out.add("port", m);
  return true;
}

}  // namespace svk
