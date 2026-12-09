// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of R functions for .Call(C_clab_r_svk) whose R front ends check
// the arguments and keep R's words: the computation in R's order of
// operations (a sum(), colSums() or colMeans() of R a long double sum, a
// matrix product or factorisation in the reference BLAS and LAPACK order).
#include <cfloat>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "crimlab.h"
#include "hwf.h"
#include "its.h"
#include "jkn.h"
#include "jd2.h"
#include "lds.h"
#include "lqt.h"
#include "lrc.h"
#include "lrd.h"
#include "lpf.h"
#include "lrw.h"
#include "svk.h"
#include "kutil.h"

namespace svk {

namespace {

using V = std::vector<double>;

// A logical vector.
Node lgv(const std::vector<bool> &b) {
  Node n;
  n.k = Node::LGL;
  for (bool e : b) n.d.push_back(e ? 1.0 : 0.0);
  return n;
}
// A named numeric vector.
Node nvec(const V &v, const std::vector<std::string> &nm) {
  Node n = vec(v);
  n.nm = nm;
  return n;
}
// colMeans() of an m x p matrix, column-major.
V cmean(const V &x, int m, int p) {
  V o(static_cast<std::size_t>(p));
  for (int j = 0; j < p; ++j) {
    long double s = 0;
    for (int i = 0; i < m; ++i) s += x[static_cast<std::size_t>(j) * m + i];
    o[static_cast<std::size_t>(j)] = static_cast<double>(s / m);
  }
  return o;
}

// R's stream from st, .cbst() of R/cbk.R: c(kind, position, 624 words),
// NA for the word -2^31, or a seed when R's generator is of other kinds.
rng rsin(const V &st) {
  if (st.size() != 626) return rng(static_cast<int>(st[0]));
  rng g(0);
  g.mti = static_cast<int>(st[1]);
  for (int j = 0; j < 624; ++j) {
    const double w = st[static_cast<std::size_t>(j) + 2];
    g.mt[j] = std::isnan(w) ? 0x80000000u : static_cast<std::uint32_t>(static_cast<std::int32_t>(w));
  }
  return g;
}
// The state after the draws, for .cbrs(): NULL when st was a seed.
Node rsout(const rng &g, const V &st) {
  if (st.size() != 626) return Node();
  V o(626);
  o[0] = st[0];
  o[1] = g.mti;
  for (int j = 0; j < 624; ++j) {
    const std::int32_t w = static_cast<std::int32_t>(g.mt[j]);
    o[static_cast<std::size_t>(j) + 2] = w == INT32_MIN ? NAN : w;
  }
  return ivec(o);
}

// mean() of R: a long double sum over n, then the mean of the residuals
// added back when the first pass is finite.
double rmn(const V &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double e : x) s += e;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double e : x) t += e - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// .gulp() of gmmubm(): the log mixture density ll of each row of x and the
// log responsibilities lr (n x g), for weights w, means mu and variances v
// (g x d), in R's order (rowSums() and sum() long double).
void gulp(const Mat &x, const V &w, const Mat &mu, const Mat &v, V &ll, Mat &lr) {
  const int n = x.r, d = x.c, g = mu.r;
  lr = Mat(n, g);
  const double tp = 2 * 3.14159265358979323846;
  for (int k = 0; k < g; ++k) {
    long double sl = 0;
    for (int j = 0; j < d; ++j) sl += std::log(tp * v(k, j));
    for (int i = 0; i < n; ++i) {
      long double rs = 0;
      for (int j = 0; j < d; ++j) {
        const double e = x(i, j) - mu(k, j);
        rs += e * e / v(k, j);
      }
      lr(i, k) = std::log(w[static_cast<std::size_t>(k)]) -
                 0.5 * (static_cast<double>(rs) + static_cast<double>(sl));
    }
  }
  ll.assign(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    double mx = lr(i, 0);
    for (int k = 1; k < g; ++k) mx = std::fmax(mx, lr(i, k));
    long double s = 0;
    for (int k = 0; k < g; ++k) s += std::exp(lr(i, k) - mx);
    const double l = mx + std::log(static_cast<double>(s));
    ll[static_cast<std::size_t>(i)] = l;
    for (int k = 0; k < g; ++k) lr(i, k) -= l;
  }
}

// exp(lr), its column sums ng (long double) and crossprod(exp(lr), x) /
// pmax(ng, fl), row by row.
void gumom(const Mat &lr, const Mat &x, double fl, Mat &ga, V &ng, Mat &m1) {
  ga = lr;
  for (double &e : ga.v) e = std::exp(e);
  ng.assign(static_cast<std::size_t>(ga.c), 0.0);
  for (int k = 0; k < ga.c; ++k) {
    long double s = 0;
    for (int i = 0; i < ga.r; ++i) s += ga(i, k);
    ng[static_cast<std::size_t>(k)] = static_cast<double>(s);
  }
  m1 = tmul(ga, x);
  for (int k = 0; k < m1.r; ++k) {
    for (int j = 0; j < m1.c; ++j) m1(k, j) /= std::fmax(ng[static_cast<std::size_t>(k)], fl);
  }
}

// x %% y of R for whole numbers and y > 0.
double rmod(double x, double y) {
  const double r = std::fmod(x, y);
  return r < 0 ? r + y : r;
}
// .howidx() of howprf(): hour of week (Monday 00:00 = 0) of s seconds UTC
// at local offset off seconds.
int howidx(double s, double off) {
  const double k = std::floor((s + off) / 3600), dd = std::floor(k / 24);
  return static_cast<int>(rmod(dd + 3, 7) * 24 + rmod(k, 24));
}

// .hwlp() of hwex(): the log of Levene's probability of the genotypes
// (x[i], y[i]), less its constant: H log 2 - sum log n_uv!, the counts
// n_uv of the unordered pairs taken in sorted order.
double hwlp(const V &x, const V &y) {
  std::map<std::pair<double, double>, double> k;
  double h = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    h += x[i] != y[i];
    k[{std::fmin(x[i], y[i]), std::fmax(x[i], y[i])}] += 1;
  }
  long double s = 0;
  for (const auto &e : k) s += std::lgamma(e.second + 1);
  return h * std::log(2.0) - static_cast<double>(s);
}

// .hwex1() of hwex(): one marker, alleles coded x and y (codes in the
// alleles' sorted order): n, alleles, heterozygotes, expected, p, se and
// the method (1 one allele, 2 exact, 3 permutations from seed).
V hwex1(const V &x, const V &y, double nsim, double seed) {
  const double n = static_cast<double>(x.size());
  std::map<double, double> cm;
  double het = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    cm[x[i]] += 1;
    cm[y[i]] += 1;
    het += x[i] != y[i];
  }
  V cnt;
  long double q = 0;
  for (const auto &e : cm) {
    cnt.push_back(e.second);
    const double f = e.second / (2 * n);
    q += static_cast<long double>(f) * f;
  }
  const double eh = n * (1 - static_cast<double>(q));
  const double na = static_cast<double>(cnt.size());
  if (cnt.size() == 1) return {n, 1, 0, 0, 1, 0, 1};
  if (cnt.size() == 2) {
    const double m = std::fmin(cnt[0], cnt[1]);
    const double c = std::lgamma(n + 1) + (std::lgamma(cnt[0] + 1) + std::lgamma(cnt[1] + 1)) - std::lgamma(2 * n + 1);
    V pr;
    double po = 0;
    for (double h = rmod(m, 2); h <= m; h += 2) {
      const double lp = c + h * std::log(2.0) - std::lgamma((m - h) / 2 + 1) - std::lgamma(h + 1) -
                        std::lgamma(n - h - (m - h) / 2 + 1);
      pr.push_back(std::exp(lp));
      if (h == het) po = pr.back();
    }
    long double t = 0;
    for (double e : pr) {
      if (e <= po * (1 + 1e-7)) t += e;
    }
    return {n, 2, het, eh, std::fmin(1, static_cast<double>(t)), 0, 2};
  }
  const double ob = hwlp(x, y);
  V v(x);
  v.insert(v.end(), y.begin(), y.end());
  const int m = static_cast<int>(v.size()), ns = static_cast<int>(nsim);
  V each(static_cast<std::size_t>(ns)), u(static_cast<std::size_t>(m)), a, b;
  clab_unif(seed, ns, each.data());
  std::vector<int> o(static_cast<std::size_t>(m));
  double hit = 0;
  for (int s = 0; s < ns; ++s) {
    clab_unif(std::floor(each[static_cast<std::size_t>(s)] * 4503599627370496.0), m, u.data());
    for (int i = 0; i < m; ++i) o[static_cast<std::size_t>(i)] = i;
    std::stable_sort(o.begin(), o.end(), [&](int i, int j) { return u[static_cast<std::size_t>(i)] < u[static_cast<std::size_t>(j)]; });
    a.clear();
    b.clear();
    for (int i = 0; i + 1 < m; i += 2) {
      a.push_back(v[static_cast<std::size_t>(o[static_cast<std::size_t>(i)])]);
      b.push_back(v[static_cast<std::size_t>(o[static_cast<std::size_t>(i) + 1])]);
    }
    if (hwlp(a, b) <= ob + 1e-7) hit += 1;
  }
  const double p = hit / nsim;
  return {n, na, het, eh, p, std::sqrt(p * (1 - p) / nsim), 3};
}

}  // namespace

// glsmch(): the decision for k (m x p replicates of the known) and r
// (n x p of the questioned): mthd astm, t or t2 (.gmdec() in R/glsmch.R).
bool k_gmdec(const Node &a, Node &out, std::string &) {
  const Node *kn = a.at("k"), *rn = a.at("r");
  const int m = kn->dim[0], p = kn->dim[1], n = rn->dim[0];
  const V &k = kn->d, &r = rn->d;
  const std::string mt = a.at("mthd")->s[0];
  const double nsd = a.at("nsd")->d[0], rsd = a.at("rsd")->d[0], lvl = a.at("level")->d[0];
  const bool lg = a.at("log")->d[0] != 0;
  const std::size_t P = static_cast<std::size_t>(p);
  const V xb = cmean(k, m, p), yb = cmean(r, n, p);
  V sx(P), lo(P), hi(P);
  std::vector<bool> ot(P);
  for (std::size_t j = 0; j < P; ++j) {
    long double s = 0;
    for (int i = 0; i < m; ++i) {
      const double d = k[j * m + i] - xb[j];
      s += static_cast<long double>(d) * d;
    }
    sx[j] = std::sqrt(static_cast<double>(s) / (m - 1));
  }
  Node tab = list();
  auto put = [&](bool match) {
    tab.add("mean", vec(xb));
    tab.add("sd", vec(sx));
    tab.add("lo", vec(lo));
    tab.add("hi", vec(hi));
    tab.add("r", vec(yb));
    tab.add("out", lgv(ot));
    out.add("tab", tab);
    out.add("match", lgl(match));
  };
  bool any = false;
  if (mt == "astm") {
    for (std::size_t j = 0; j < P; ++j) {
      const double s = std::fmax(lg ? rsd : rsd * std::fabs(xb[j]), sx[j]);
      lo[j] = xb[j] - nsd * s;
      hi[j] = xb[j] + nsd * s;
      ot[j] = yb[j] < lo[j] || yb[j] > hi[j];
      any = any || ot[j];
    }
    put(!any);
    out.add("t2", Node());
    return true;
  }
  const double df = m + n - 2;
  V dl(P), sp(P * P);
  for (std::size_t j = 0; j < P; ++j) dl[j] = xb[j] - yb[j];
  // crossprod(e) / df, e the centred rows of k then of r
  auto ev = [&](int i, std::size_t j) { return i < m ? k[j * m + i] - xb[j] : r[j * n + (i - m)] - yb[j]; };
  for (std::size_t u = 0; u < P; ++u) {
    kutil::intr(static_cast<double>(P));
    for (std::size_t v = 0; v < P; ++v) {
      double s = 0;
      for (int i = 0; i < m + n; ++i) s += ev(i, u) * ev(i, v);
      sp[u + P * v] = s / df;
    }
  }
  const double tq = clab_qt((1 + lvl) / 2, df, 1);
  for (std::size_t j = 0; j < P; ++j) {
    const double h = tq * std::sqrt(sp[j + P * j] * (1.0 / m + 1.0 / n));
    lo[j] = dl[j] - h;
    hi[j] = dl[j] + h;
    ot[j] = lo[j] > 0 || hi[j] < 0;
    any = any || ot[j];
  }
  if (mt == "t") {
    put(!any);
    out.add("t2", Node());
    return true;
  }
  tab.add("mean", vec(xb));
  tab.add("sd", vec(sx));
  tab.add("lo", vec(lo));
  tab.add("hi", vec(hi));
  tab.add("r", vec(yb));
  tab.add("out", lgv(ot));
  out.add("tab", tab);
  if (df < p) {
    out.add("why", str("Hotelling's T2 needs at least " + std::to_string(p + 2) +
                       " replicates in all (elements + 2), not " + std::to_string(m + n)));
    return true;
  }
  // chol(sp), upper, as LAPACK's dpotf2
  V u(P * P, 0.0);
  bool ok = true;
  for (std::size_t j = 0; j < P && ok; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < j; ++i) s += u[i + P * j] * u[i + P * j];
    const double d = sp[j + P * j] - s;
    if (!(d > 0)) {
      ok = false;
      break;
    }
    u[j + P * j] = std::sqrt(d);
    for (std::size_t c = j + 1; c < P; ++c) {
      double t = 0;
      for (std::size_t i = 0; i < j; ++i) t += u[i + P * j] * u[i + P * c];
      u[j + P * c] = (sp[j + P * c] - t) / u[j + P * j];
    }
  }
  double mn = HUGE_VAL, mx = -HUGE_VAL;
  for (std::size_t j = 0; ok && j < P; ++j) {
    mn = std::fmin(mn, u[j + P * j]);
    mx = std::fmax(mx, sp[j + P * j]);
  }
  if (!ok || mn * mn < 1e-12 * mx) {
    out.add("why", str("the pooled covariance matrix is singular"));
    return true;
  }
  // backsolve(ch, dl, transpose = TRUE): t(U) z = dl
  V z(P);
  long double ss = 0;
  for (std::size_t i = 0; i < P; ++i) {
    double s = dl[i];
    for (std::size_t j = 0; j < i; ++j) s -= u[j + P * i] * z[j];
    z[i] = s / u[i + P * i];
    ss += static_cast<long double>(z[i]) * z[i];
  }
  const double t2 = static_cast<double>(m) * n / (m + n) * static_cast<double>(ss);
  const double d2 = m + n - p - 1, f = d2 / (df * p) * t2, pv = clab_pf(f, p, d2, 0);
  out.add("match", lgl(pv > 1 - lvl));
  out.add("t2", nvec({t2, f, static_cast<double>(p), d2, pv}, {"stat", "f", "df1", "df2", "p"}));
  return true;
}

// glsmch(): simulated match rates (.gmsim() in R/glsmch.R), drawn as R
// draws them: per delta, nsim times two covariances (v, or
// rWishart(1, wdf, v) / wdf), then nrep rows of N(0, v1) and of
// N(delta, v2), each row scaled by sqrt((tdf - 2) / rchisq(1, tdf)) when
// tdf is finite, then the decision of k_gmdec() on the log scale.
bool k_gmsim(const Node &a, Node &out, std::string &err) {
  const V &st = a.at("st")->d, &dlt = a.at("delta")->d;
  const Node *vn = a.at("v"), *wn = a.at("wdf");
  const int p = vn->dim[0], nrep = static_cast<int>(a.at("nrep")->d[0]);
  const double nsim = a.at("nsim")->d[0], tdf = a.at("tdf")->d[0];
  const double wdf = wn ? wn->d[0] : 0;
  Mat v(p, p);
  v.v = vn->d;
  rng g = rsin(st);
  // rWishart(1, wdf, v)[, , 1] / wdf: the upper factor A, then t(A U) (A U)
  auto dr = [&](Mat &w) {
    if (!wn) {
      w = v;
      return;
    }
    Mat U, A(p, p);
    chol(v, U);
    for (int j = 0; j < p; ++j) {
      A(j, j) = std::sqrt(g.chisq(wdf - j));
      for (int i = 0; i < j; ++i) A(i, j) = g.norm();
    }
    const Mat T = mul(A, U);
    w = tmul(T, T);
    for (double &e : w.v) e /= wdf;
  };
  auto one = [&](const Mat &w, double mu, Mat &z) {
    Mat U, e(nrep, p);
    if (!chol(w, U)) return false;
    for (double &x : e.v) x = g.norm();
    z = mul(e, U);
    if (std::isfinite(tdf)) {
      for (int i = 0; i < nrep; ++i) {
        const double s = std::sqrt((tdf - 2) / g.chisq(tdf));
        for (int j = 0; j < p; ++j) z(i, j) *= s;
      }
    }
    for (double &x : z.v) x += mu;
    return true;
  };
  Node d = list();
  for (const char *nm : {"mthd", "nsd", "rsd", "level"}) d.add(nm, *a.at(nm));
  d.add("log", lgl(true));
  V rt;
  for (double dl : dlt) {
    double x = 0;
    for (double i = 0; i < nsim; ++i) {
      Mat v1, v2, k, r;
      dr(v1);
      dr(v2);
      if (!one(v1, 0.0, k) || !one(v2, dl, r)) {
        err = "the leading minor of a drawn covariance is not positive";
        return false;
      }
      Node b = d, o = list();
      b.add("k", mnode(k));
      b.add("r", mnode(r));
      k_gmdec(b, o, err);
      const Node *mt = o.at("match");
      x += mt && mt->d[0] == 1;
    }
    rt.push_back(x / nsim);
  }
  out.add("rate", vec(rt));
  out.add("st", rsout(g, st));
  return true;
}

// gmmubm(): EM for a diagonal Gaussian mixture on bg from the means mu
// (.guem()), the means adapted to kn with relevance factor tau, and the
// log-likelihood ratios of q (R/gmmubm.R).
bool k_gmubm(const Node &a, Node &out, std::string &) {
  auto mat = [&](const char *nm) {
    const Node *e = a.at(nm);
    Mat m(e->dim[0], e->dim[1]);
    m.v = e->d;
    return m;
  };
  const Mat x = mat("bg"), kn = mat("kn"), q = mat("q");
  Mat mu = mat("mu");
  const V &v0 = a.at("v0")->d;
  const double maxit = a.at("maxit")->d[0], tol = a.at("tol")->d[0], vfl = a.at("vfl")->d[0],
               tau = a.at("tau")->d[0];
  const int n = x.r, d = x.c, g = mu.r;
  V w(static_cast<std::size_t>(g), 1.0 / g), fl(static_cast<std::size_t>(d)), ll, ng;
  Mat v(g, d), lr, ga, m1;
  for (int j = 0; j < d; ++j) {
    fl[static_cast<std::size_t>(j)] = vfl * v0[static_cast<std::size_t>(j)];
    for (int k = 0; k < g; ++k) v(k, j) = v0[static_cast<std::size_t>(j)];
  }
  double old = -HUGE_VAL, l = 0, it = maxit;
  bool conv = false, hit = false;
  for (double t = 1; t <= maxit; ++t) {
    gulp(x, w, mu, v, ll, lr);
    l = rmn(ll);
    if (std::fabs(l - old) < tol * std::fmax(1, std::fabs(l))) {
      it = t - 1;
      conv = hit = true;
      break;
    }
    old = l;
    gumom(lr, x, 1e-300, ga, ng, m1);
    for (int k = 0; k < g; ++k) {
      if (!(ng[static_cast<std::size_t>(k)] > 1e-10)) continue;
      for (int j = 0; j < d; ++j) {
        long double s = 0;
        for (int i = 0; i < n; ++i) {
          const double e = x(i, j) - m1(k, j);
          s += static_cast<long double>(ga(i, k)) * (static_cast<long double>(e) * e);
        }
        v(k, j) = std::fmax(static_cast<double>(s) / ng[static_cast<std::size_t>(k)], fl[static_cast<std::size_t>(j)]);
      }
      for (int j = 0; j < d; ++j) mu(k, j) = m1(k, j);
    }
    for (int k = 0; k < g; ++k) w[static_cast<std::size_t>(k)] = ng[static_cast<std::size_t>(k)] / n;
  }
  if (!conv) {
    gulp(x, w, mu, v, ll, lr);
    l = rmn(ll);
    conv = std::fabs(l - old) < tol * std::fmax(1, std::fabs(l));
  }
  // MAP adaptation of the means to kn
  gulp(kn, w, mu, v, ll, lr);
  Mat em;
  gumom(lr, kn, DBL_MIN, ga, ng, em);
  V al(static_cast<std::size_t>(g));
  Mat mk(g, d);
  for (int k = 0; k < g; ++k) {
    const double nk = ng[static_cast<std::size_t>(k)], ak = nk / (nk + tau);
    al[static_cast<std::size_t>(k)] = ak;
    for (int j = 0; j < d; ++j) mk(k, j) = ak * em(k, j) + (1 - ak) * mu(k, j);
  }
  V l1, l0;
  gulp(q, w, mk, v, l1, lr);
  gulp(q, w, mu, v, l0, lr);
  for (std::size_t i = 0; i < l1.size(); ++i) l1[i] -= l0[i];
  out.add("score", num(rmn(l1)));
  out.add("llr", vec(l1));
  Node u = list();
  u.add("w", vec(w));
  u.add("mu", mnode(mu));
  u.add("var", mnode(v));
  out.add("ubm", u);
  out.add("mu", mnode(mk));
  out.add("alpha", vec(al));
  out.add("loglik", num(l));
  out.add("iter", hit ? ival(it) : num(it));
  out.add("conv", lgl(conv));
  return true;
}

// gpdmle(): return levels at rp with delta-method standard errors and
// their intervals est -/+ z se (.gprl() in R/gpdmle.R): par (mu,) sigma,
// xi and their covariance v from the fit, zeta the share above u.
bool k_gpdrl(const Node &a, Node &out, std::string &) {
  const V &par = a.at("par")->d, &v = a.at("v")->d, &rp = a.at("rp")->d;
  const bool gev = a.at("type")->d[0] != 0;
  const double z = a.at("z")->d[0], zeta = a.at("zeta")->d[0], n = a.at("n")->d[0];
  const double s = par[gev ? 1 : 0], xi = par[gev ? 2 : 1];
  const bool sm = std::fabs(xi) < 1e-6;
  const std::size_t R = rp.size();
  V r(R), se(R), lo(R), hi(R);
  // sqrt(t(gr) %*% w %*% gr), w 3 x 3
  auto qf = [](const double *gr, const double *w) {
    double t = 0;
    for (int c = 0; c < 3; ++c) {
      double e = 0;
      for (int l = 0; l < 3; ++l) e += gr[l] * w[l + 3 * c];
      t += e * gr[c];
    }
    return std::sqrt(t);
  };
  if (gev) {
    const double mu = par[0];
    for (std::size_t j = 0; j < R; ++j) {
      const double yp = -std::log(1 - 1 / rp[j]), ly = std::log(yp);
      if (sm) {
        r[j] = mu - s * ly;
        const double gr[3] = {1, -ly, s * (ly * ly) / 2};
        se[j] = qf(gr, v.data());
      } else {
        const double pw = std::pow(yp, -xi);
        r[j] = mu - s / xi * (1 - pw);
        const double gr[3] = {1, -(1 - pw) / xi, s / (xi * xi) * (1 - pw) - s / xi * pw * ly};
        se[j] = qf(gr, v.data());
      }
    }
  } else {
    const double u = a.at("u")->d[0], vz = zeta * (1 - zeta) / n;
    const double vv[9] = {vz, 0, 0, 0, v[0], v[1], 0, v[2], v[3]};
    for (std::size_t j = 0; j < R; ++j) {
      const double m = rp[j] * zeta, lm = std::log(m);
      if (sm) {
        r[j] = u + s * lm;
        const double gr[3] = {s / zeta, lm, s * (lm * lm) / 2};
        se[j] = qf(gr, vv);
      } else {
        const double mx = std::pow(m, xi);
        r[j] = u + s / xi * (mx - 1);
        const double gr[3] = {s * std::pow(rp[j], xi) * std::pow(zeta, xi - 1), (mx - 1) / xi,
                              -s / (xi * xi) * (mx - 1) + s / xi * mx * lm};
        se[j] = qf(gr, vv);
      }
    }
  }
  for (std::size_t j = 0; j < R; ++j) {
    lo[j] = r[j] - z * se[j];
    hi[j] = r[j] + z * se[j];
  }
  out.add("rp", vec(rp));
  out.add("est", vec(r));
  out.add("se", vec(se));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.df = true;
  return true;
}

// hapmp(): the haplotype frequency of x seen in n (mthd 0 aug, 1 count,
// 2 Clopper-Pearson upper bound at level), the match probability with
// theta, its likelihood ratio and -log10 (R/hapmp.R).
bool k_hapmp(const Node &a, Node &out, std::string &) {
  const V &x = a.at("x")->d, &n = a.at("n")->d;
  const int mt = static_cast<int>(a.at("mthd")->d[0]);
  const double th = a.at("theta")->d[0], lv = a.at("level")->d[0];
  const std::size_t K = x.size();
  V p(K), mp(K), lr(K), lg(K);
  for (std::size_t i = 0; i < K; ++i) {
    p[i] = mt == 0   ? (x[i] + 1) / (n[i] + 1)
           : mt == 1 ? x[i] / n[i]
           : x[i] < n[i] ? clab_qbeta(lv, x[i] + 1, std::fmax(n[i] - x[i], 1), 1)
                         : 1;
    mp[i] = th + (1 - th) * p[i];
    lr[i] = 1 / mp[i];
    lg[i] = -std::log10(mp[i]);
  }
  out.add("x", vec(x));
  out.add("n", vec(n));
  out.add("pi", vec(p));
  out.add("mp", vec(mp));
  out.add("lr", vec(lr));
  out.add("log10lr", vec(lg));
  out.df = true;
  return true;
}

// howprf(): events w at s by hour of week, the clock hours of the window
// [f, e) by hour of week, rates with exact Poisson intervals at level,
// shares and ratios to the mean rate (R/howprf.R).
bool k_howtb(const Node &a, Node &out, std::string &) {
  const V &s = a.at("s")->d, &w = a.at("w")->d;
  const double off = a.at("off")->d[0], f = a.at("f")->d[0], e = a.at("e")->d[0], al = 1 - a.at("level")->d[0];
  std::vector<long double> xs(168, 0.0L);
  for (std::size_t i = 0; i < s.size(); ++i) xs[static_cast<std::size_t>(howidx(s[i], off))] += w[i];
  V x(168), ex(168, 0.0), m(168), lo(168), hi(168), sh(168), rt(168);
  for (int h = 0; h < 168; ++h) x[static_cast<std::size_t>(h)] = static_cast<double>(xs[static_cast<std::size_t>(h)]);
  const double k0 = std::floor((f + off) / 3600), k1 = std::ceil((e + off) / 3600) - 1;
  for (double hk = k0; hk <= k1; ++hk) ex[static_cast<std::size_t>(howidx(hk * 3600 - off, off))] += 1;
  long double ts = 0;
  double se = 0;
  for (int h = 0; h < 168; ++h) {
    ts += x[static_cast<std::size_t>(h)];
    se += ex[static_cast<std::size_t>(h)];
  }
  const double tot = static_cast<double>(ts), mr = tot / se;
  for (std::size_t h = 0; h < 168; ++h) {
    m[h] = x[h] / ex[h];
    lo[h] = x[h] > 0 ? clab_qgamma(al / 2, x[h], 1) / ex[h] : 0;
    hi[h] = clab_qgamma(1 - al / 2, x[h] + 1, 1) / ex[h];
    sh[h] = x[h] / tot;
    rt[h] = m[h] / mr;
  }
  out.add("n", vec(x));
  out.add("expo", ivec(ex));
  out.add("mean", vec(m));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.add("share", vec(sh));
  out.add("ratio", vec(rt));
  out.add("tot", num(tot));
  out.add("weeks", num(se / 168));
  return true;
}

// hwex(): exact or permutation tests of Hardy-Weinberg equilibrium per
// locus (lc, codes in order of first appearance), the j-th locus from
// seed + j - 1 (R/hwex.R); one row of hwex1() per locus, by columns.
bool k_hwex(const Node &a, Node &out, std::string &) {
  const V &lc = a.at("lc")->d, &x = a.at("x")->d, &y = a.at("y")->d;
  const double nsim = a.at("nsim")->d[0], seed = a.at("seed")->d[0];
  double nl = 0;
  for (double e : lc) nl = std::fmax(nl, e);
  std::vector<V> col(7);
  for (double j = 1; j <= nl; ++j) {
    V xi, yi;
    for (std::size_t i = 0; i < lc.size(); ++i) {
      if (lc[i] == j) {
        xi.push_back(x[i]);
        yi.push_back(y[i]);
      }
    }
    const V r = hwex1(xi, yi, nsim, seed + j - 1);
    for (std::size_t c = 0; c < 7; ++c) col[c].push_back(r[c]);
  }
  const char *nm[7] = {"n", "nall", "het", "ehet", "p", "se", "mthd"};
  for (std::size_t c = 0; c < 7; ++c) out.add(nm[c], vec(col[c]));
  return true;
}

// .hwlp() for its test.
bool k_hwlp(const Node &a, Node &out, std::string &) {
  out.add("lp", num(hwlp(a.at("x")->d, a.at("y")->d)));
  return true;
}

// hwfc(): Holt-Winters fit and forecasts (src/hwf.h); p the parameters,
// NaN where estimated; st the stream after set.seed(seed), for the
// multiplicative form's simulated limits.
bool k_hwfc(const Node &a, Node &out, std::string &) {
  const V &y = a.at("y")->d, &pv = a.at("p")->d;
  const int f = static_cast<int>(a.at("per")->d[0]), h = static_cast<int>(a.at("h")->d[0]);
  const bool mult = a.at("mult")->d[0] != 0, trend = a.at("trend")->d[0] != 0;
  const Node *sn = a.at("st");
  double p[3] = {0.3, 0.1, 0.1};
  bool fr[3];
  for (int i = 0; i < 3; ++i) {
    fr[i] = std::isnan(pv[static_cast<std::size_t>(i)]);
    if (!fr[i]) p[i] = pv[static_cast<std::size_t>(i)];
  }
  rng g = sn ? rsin(sn->d) : rng(0);
  const hwf::Fit o = hwf::run(y, f, p, fr, mult, trend, h, a.at("level")->d[0], static_cast<int>(a.at("nsim")->d[0]), g);
  Node fc = list();
  fc.add("h", ivec(o.hh));
  fc.add("fit", vec(o.fit));
  fc.add("lo", vec(o.lo));
  fc.add("hi", vec(o.hi));
  fc.df = true;
  out.add("fc", fc);
  out.add("fit", vec(o.r.fit));
  out.add("res", vec(o.r.res));
  out.add("a", num(o.r.a));
  out.add("b", num(o.r.b));
  out.add("s", vec(o.r.s));
  out.add("par", vec({o.p[0], o.p[1], o.p[2]}));
  out.add("sse", num(o.r.sse));
  out.add("sigma2", num(o.s2));
  out.add("conv", lgl(o.conv));
  return true;
}

// .hwstart() of R/hwfc.R, for etsfit().
bool k_hwst(const Node &a, Node &out, std::string &) {
  const hwf::Hws st = hwf::hwstart(a.at("y")->d, static_cast<int>(a.at("f")->d[0]), a.at("mult")->d[0] != 0);
  out.add("l", num(st.l));
  out.add("b", num(st.b));
  out.add("s", vec(st.s));
  return true;
}

// itsreg(): the design, the fit and its summaries (src/its.h); mthd 0 to
// 3, code the 0-based seasons of lev, lag and k NULL for the defaults.
// bad the first aliased column (0-based), or -1; rho1 TRUE when the
// autocorrelation of "pw" reached 1.
bool k_itsreg(const Node &a, Node &out, std::string &) {
  its::Its d;
  d.y = a.at("y")->d;
  d.t = a.at("t")->d;
  d.at = a.at("at")->d;
  if (const Node *c = a.at("ctl")) {
    d.ctl = c->d;
    d.hasctl = true;
  }
  if (const Node *o = a.at("off")) d.off = o->d;
  std::vector<int> code;
  std::vector<std::string> lev;
  if (const Node *c = a.at("code")) {
    for (double e : c->d) code.push_back(static_cast<int>(e));
    lev = a.at("lev")->s;
  }
  std::vector<std::vector<double>> sc;
  std::vector<std::string> sn;
  its::seas(d.t, code, lev, static_cast<int>(a.at("harm")->d[0]), a.at("per")->d[0], sc, sn);
  its::Itx X;
  const int bad = its::itx(d, sc, sn, X);
  out.add("nm", strs(X.nm));
  out.add("bad", num(bad));
  if (bad >= 0) return true;
  const int mthd = static_cast<int>(a.at("mthd")->d[0]);
  const Node *lg = a.at("lag"), *kn = a.at("k");
  const double lag = lg ? lg->d[0] : NAN;
  its::Fit F;
  if (mthd == 0) {
    F = its::itols(X, d, lag);
  } else if (mthd == 1) {
    if (!its::itpw(X, d, F)) {
      out.add("rho1", lgl(true));
      return true;
    }
  } else {
    F = its::itpois(X, d, lag, mthd == 3);
  }
  const its::Res r = its::post(d, X, F, mthd, a.at("level")->d[0], kn ? &kn->d : nullptr);
  out.add("b", vec(F.b));
  out.add("se", vec(r.se));
  out.add("st", vec(r.st));
  out.add("p", vec(r.p));
  out.add("lo", vec(r.lo));
  out.add("hi", vec(r.hi));
  Node v = vec(F.v);
  v.dim = {X.k, X.k};
  out.add("v", v);
  Node ef = list();
  const char *en[7] = {"at", "k", "est", "se", "lo", "hi", "p"};
  for (int m = 0; m < 7; ++m) ef.add(en[m], vec(r.ef[m]));
  ef.df = true;
  out.add("eff", ef);
  Node ft = list();
  ft.add("t", vec(d.t));
  ft.add("y", vec(d.y));
  const char *fn6[6] = {"fit", "lo", "hi", "cf", "cflo", "cfhi"};
  for (int m = 0; m < 6; ++m) ft.add(fn6[m], vec(r.fv[m]));
  ft.df = true;
  out.add("fit", ft);
  out.add("chk", nvec({r.ck[0], r.ck[1], r.ck[2], r.ck[3]}, {"dw", "lb", "df", "p"}));
  out.add("acf", vec(r.ac));
  out.add("lag", num(F.lag));
  out.add("rho", num(F.rho));
  out.add("disp", num(F.disp));
  out.add("conv", lgl(F.conv));
  out.add("df", num(F.df));
  return true;
}

// .itlag() of R/itsreg.R, for its test.
bool k_itlag(const Node &a, Node &out, std::string &) {
  out.add("l", num(its::itlag(a.at("h")->d)));
  return true;
}

// jacknw(): the open Jackson network (src/jkn.h); st -2 when I - rt is
// singular, the 0-based first unstable node, or -1.
bool k_jacknw(const Node &a, Node &out, std::string &) {
  jkn::Nw o;
  const long st = jkn::nw(a.at("gam")->d, a.at("rt")->d, a.at("mu")->d, a.at("c")->d, o);
  out.add("st", num(static_cast<double>(st)));
  out.add("rho", vec(o.rho));
  if (st != -1) return true;
  out.add("lam", vec(o.lam));
  out.add("r", vec(o.r));
  out.add("pw", vec(o.pw));
  out.add("lq", vec(o.lq));
  out.add("l", vec(o.l));
  out.add("wq", vec(o.wq));
  out.add("w", vec(o.w));
  out.add("lt", num(o.lt));
  out.add("wt", num(o.wt));
  return true;
}

// jackcl(): the closed Jackson network (src/jkn.h); ok FALSE when some
// node cannot reach every other.
bool k_jackcl(const Node &a, Node &out, std::string &) {
  jkn::Cl o;
  const bool ok = jkn::cl(a.at("rt")->d, a.at("mu")->d, a.at("c")->d, static_cast<std::size_t>(a.at("n")->d[0]), o);
  out.add("ok", lgl(ok));
  if (!ok) return true;
  out.add("v", vec(o.v));
  out.add("marg", vec(o.marg));
  out.add("x", vec(o.x));
  out.add("l", vec(o.l));
  out.add("w", vec(o.w));
  out.add("util", vec(o.ut));
  return true;
}

// The helpers of R/jdg2.R (src/jd2.h), by op: "bins", "len", "at", "inv",
// "last", "ci" (b an nr x nb matrix of draws by row), "bal" (g 0 for no
// group), "dm" (rmax, rg empty for none),
// "lck" (cc 0 for no cluster), "size", "ks", "pk" and "bw".
bool k_jdgk(const Node &a, Node &out, std::string &) {
  const std::string op = a.at("op")->s[0];
  auto ints = [&](const char *nm) {
    std::vector<int> v;
    for (double e : a.at(nm)->d) v.push_back(static_cast<int>(e));
    return v;
  };
  auto dv = [&](const char *nm) -> const V & { return a.at(nm)->d; };
  if (op == "bins") {
    const std::vector<int> b = jdg::bins(dv("x"), dv("w"), static_cast<int>(dv("nb")[0]));
    out.add("b", ivec(V(b.begin(), b.end())));
  } else if (op == "len") {
    std::vector<int> g, bad;
    jdg::len(ints("dm"), dv("rel"), ints("cell"), dv("w"), static_cast<int>(dv("q")[0]),
             static_cast<int>(dv("minj")[0]), g, bad);
    V gv(g.size());
    for (std::size_t i = 0; i < g.size(); ++i) gv[i] = g[i] > 0 ? g[i] : NAN;
    out.add("g", ivec(gv));
    out.add("bad", ivec(V(bad.begin(), bad.end())));
  } else if (op == "at") {
    out.add("v", num(jdg::at(dv("xs"), dv("ys"), dv("x")[0])));
  } else if (op == "inv") {
    out.add("v", num(jdg::inv(dv("xs"), dv("ys"), dv("v")[0], dv("down")[0] != 0)));
  } else if (op == "last") {
    out.add("v", num(jdg::last(dv("xs"), dv("ys"), dv("v")[0])));
  } else if (op == "ci") {
    const V &b = dv("b");
    const std::size_t nr = static_cast<std::size_t>(dv("nr")[0]), nc = nr ? b.size() / nr : 0;
    V lo(nr), hi(nr);
    for (std::size_t i = 0; i < nr; ++i) {
      V r(nc);
      for (std::size_t j = 0; j < nc; ++j) r[j] = b[i + j * nr];
      jdg::ci(r, dv("level")[0], lo[i], hi[i]);
    }
    out.add("lo", vec(lo));
    out.add("hi", vec(hi));
  } else if (op == "bal") {
    const jdg::Bal B = jdg::bal(dv("x"), ints("g"), ints("cell"), dv("nperm")[0], dv("seed")[0]);
    Node t = list();
    t.df = true;
    t.add("cell", ivec(V(B.cell.begin(), B.cell.end())));
    t.add("n", ivec(B.n));
    t.add("groups", ivec(B.g));
    t.add("f", vec(B.f));
    t.add("p", vec(B.p));
    Node ex = vec(V(B.ex.begin(), B.ex.end()));
    ex.k = Node::LGL;
    t.add("exact", ex);
    t.add("nperm", vec(B.np));
    out.add("cells", t);
    out.add("ks", vec(V(B.ks, B.ks + 3)));
    out.add("hist", ivec(V(B.hist, B.hist + 10)));
    out.add("nskip", ivec(V(1, B.nskip)));
  } else if (op == "dm") {
    const V &rg = dv("rg");
    std::vector<char> rgc(rg.size());
    for (std::size_t i = 0; i < rg.size(); i++) rgc[i] = static_cast<char>(rg[i]);
    const jdg::Dm D = jdg::dm(dv("w"), dv("rel"), dv("y"), dv("v"), dv("jh"), dv("m"), static_cast<int>(dv("cells")[0]),
                              dv("alpha")[0], static_cast<int>(dv("bins")[0]), dv("rmax"),
                              rgc, static_cast<int>(dv("nq")[0]));
    out.add("c", vec(V(D.c, D.c + 4)));
    out.add("share", vec(V(D.sh, D.sh + 3)));
    Node t = list();
    t.df = true;
    t.add("bin", ivec(D.bin));
    t.add("n", vec(D.n));
    t.add("risk", vec(D.risk));
    t.add("mean", vec(D.mean));
    t.add("sd", vec(D.sd));
    out.add("spread", t);
    out.add("rj", num(D.rj));
  } else if (op == "lck") {
    const V &lk = dv("lock");
    std::vector<char> lkc(lk.size());
    for (std::size_t i = 0; i < lk.size(); i++) lkc[i] = static_cast<char>(lk[i]);
    std::vector<int> part, held;
    V sz;
    jdg::lck(ints("cc"), static_cast<std::size_t>(dv("ng")[0]), lkc,
             dv("hcl")[0], dv("hca")[0], dv("ps"), dv("seed")[0], part, held, sz);
    out.add("part", ivec(V(part.begin(), part.end())));
    out.add("held", ivec(V(held.begin(), held.end())));
    out.add("sz", vec(sz));
  } else if (op == "size") {
    out.add("v", vec(jdg::psize(dv("p"), dv("r")[0])));
  } else if (op == "ks") {
    double k[3];
    jdg::ks(dv("p"), k);
    out.add("v", vec(V(k, k + 3)));
  } else if (op == "pk") {
    out.add("v", num(jdg::pkol(dv("t")[0])));
  } else {
    const std::vector<V> w = jdg::bw(ints("dm"), ints("cell"), dv("w"), dv("nboot")[0], dv("seed")[0]);
    V f;
    for (const V &e : w) f.insert(f.end(), e.begin(), e.end());
    out.add("w", vec(f));
  }
  return true;
}

// ldasrc() (src/lds.h): P the predictions (n0 x J), g and b from 0; with
// st, the bootstrap of the differences between the alternative and the
// best model, nboot rows drawn from R's stream.
bool k_ldsk(const Node &a, Node &out, std::string &) {
  const Node *pn = a.at("P"), *sn = a.at("st");
  const std::size_t n0 = static_cast<std::size_t>(pn->dim[0]);
  std::vector<int> g;
  for (double e : a.at("g")->d) g.push_back(static_cast<int>(e));
  const V &y = a.at("y")->d;
  auto d1 = [&](const char *nm) { return a.at(nm)->d[0]; };
  const int G = static_cast<int>(d1("G")), b = static_cast<int>(d1("b")), lk = static_cast<int>(d1("lk")),
            dk = static_cast<int>(d1("dk"));
  auto st = [&](const std::vector<std::size_t> &i) {
    return lds::stat(pn->d, n0, y, g, G, b, i, lk, dk, d1("cut"), d1("cfp"), d1("cfn"));
  };
  std::vector<std::size_t> all(n0);
  for (std::size_t r = 0; r < n0; ++r) all[r] = r;
  const lds::St s = st(all);
  std::vector<int> near;
  long jb = 0, ja = -1;
  lds::pick(s, d1("eps"), dk, near, jb, ja);
  out.add("loss", vec(s.loss));
  out.add("disp", vec(s.disp));
  Node gp = vec(s.gaps);
  gp.dim = {static_cast<int>(s.loss.size()), G - 1};
  out.add("gaps", gp);
  Node nr = vec(V(near.begin(), near.end()));
  nr.k = Node::LGL;
  out.add("near", nr);
  out.add("jb", ival(static_cast<double>(jb + 1)));
  out.add("ja", ival(ja < 0 ? NAN : static_cast<double>(ja + 1)));
  if (!sn || sn->k == Node::NUL || ja < 0) return true;
  rng r = rsin(sn->d);
  const std::size_t nb = static_cast<std::size_t>(d1("nboot"));
  const std::size_t A = static_cast<std::size_t>(ja), B = static_cast<std::size_t>(jb);
  V rep(2 * nb);
  std::vector<std::size_t> i(n0);
  for (std::size_t k = 0; k < nb; ++k) {
    for (std::size_t t = 0; t < n0; ++t) i[t] = static_cast<std::size_t>(r.index(static_cast<double>(n0)));
    const lds::St q = st(i);
    rep[k] = q.loss[A] - q.loss[B];
    rep[k + nb] = q.disp[A] - q.disp[B];
  }
  Node rp = vec(rep);
  rp.dim = {static_cast<int>(nb), 2};
  out.add("rep", rp);
  out.add("st", rsout(r, sn->d));
  return true;
}

// locqt() (src/lqt.h): n the counts (nr x nc), base 0 table, 1 pop, 2
// ref with pr their values; ci 0 delta, 1 exact.
bool k_lqtk(const Node &a, Node &out, std::string &) {
  const Node *nn = a.at("n");
  const int nr = nn->dim[0], nc = nn->dim[1];
  const lqt::Lq L = lqt::lq(nn->d, nr, nc, static_cast<int>(a.at("base")->d[0]), a.at("pr")->d,
                            static_cast<int>(a.at("ci")->d[0]), a.at("level")->d[0]);
  auto m = [&](const V &x) {
    Node o = vec(x);
    o.dim = {nr, nc};
    return o;
  };
  out.add("e", m(L.e));
  out.add("lq", m(L.lq));
  out.add("s", m(L.s));
  out.add("lo", m(L.lo));
  out.add("hi", m(L.hi));
  return true;
}

// lrcce() (src/lrc.h): b the units x terms estimates, xi the 0-based
// columns of the terms one set after another, xg the set sizes, yl the
// 0-based columns of the lags of y. code 1 when a unit value is not finite.
bool k_lrcek(const Node &a, Node &out, std::string &) {
  const Node *b = a.at("b");
  const std::size_t n = static_cast<std::size_t>(b->dim[0]);
  const V &xi = a.at("xi")->d, &xg = a.at("xg")->d, &yd = a.at("yl")->d;
  std::vector<lrc::Ivec> xs;
  std::size_t p = 0;
  for (double g : xg) {
    lrc::Ivec s;
    for (std::size_t q = 0; q < static_cast<std::size_t>(g); ++q) s.push_back(static_cast<std::size_t>(xi[p++]));
    xs.push_back(s);
  }
  lrc::Ivec yl;
  for (double v : yd) yl.push_back(static_cast<std::size_t>(v));
  V u, mu, se;
  if (!lrc::lr(b->d.data(), n, xs, yl, u, mu, se)) {
    out.add("code", num(1));
    return true;
  }
  Node un = vec(u);
  un.dim = {static_cast<int>(n), static_cast<int>(xs.size() + 1)};
  out.add("code", num(0));
  out.add("u", un);
  out.add("est", vec(mu));
  out.add("se", vec(se));
  return true;
}

// lrdec() (src/lrd.h): rl NaN for none. dec 1 inc, 2 excl, 3 id.
bool k_lrdk(const Node &a, Node &out, std::string &) {
  const double rl = a.at("rl")->d.empty() ? NAN : a.at("rl")->d[0];
  const lrd::Dc r = lrd::dec(a.at("lr")->d, a.at("prior")->d, a.at("alpha")->d[0], a.at("astar")->d[0], rl);
  V dc(r.dec.begin(), r.dec.end());
  for (double &x : dc) x += 1;
  out.add("post", vec(r.po));
  out.add("eu1", vec(r.e1));
  out.add("eu2", vec(r.e2));
  out.add("eu3", vec(r.e3));
  out.add("dec", ivec(dc));
  if (!std::isnan(rl)) {
    Node ac = vec(V(r.act.begin(), r.act.end()));
    ac.k = Node::LGL;
    out.add("lrmin", vec(r.lm));
    out.add("act", ac);
  }
  out.add("cut", vec(r.cut));
  return true;
}

// .bartsm() (R/lrnbart.R): d the draws by rows; per column the mean, sd
// and type-7 quantiles at (1 - level) / 2 and 1 - (1 - level) / 2.
bool k_bartsk(const Node &a, Node &out, std::string &) {
  const Node *d = a.at("d");
  const std::size_t n = static_cast<std::size_t>(d->dim[0]), m = static_cast<std::size_t>(d->dim[1]);
  const double q = (1 - a.at("level")->d[0]) / 2;
  V es(m), sd(m), lo(m), hi(m);
  for (std::size_t j = 0; j < m; ++j) {
    const V c(d->d.begin() + static_cast<std::ptrdiff_t>(j * n), d->d.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
    long double s = 0;
    for (double e : c) s += e;
    es[j] = static_cast<double>(s / static_cast<long double>(n));
    sd[j] = std::sqrt(hwf::var(c));
    lo[j] = quant(c, q);
    hi[j] = quant(c, 1 - q);
  }
  out.add("est", vec(es));
  out.add("sd", vec(sd));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.df = true;
  return true;
}

// .bartvp() (R/lrnbart.R): vc the splits, draws by rows; the mean over the
// rows of each column's share of the row sum (0 for a row of no split).
bool k_bartvk(const Node &a, Node &out, std::string &) {
  const Node *v = a.at("vc");
  const std::size_t n = static_cast<std::size_t>(v->dim[0]), m = static_cast<std::size_t>(v->dim[1]);
  V rs(n);
  for (std::size_t i = 0; i < n; ++i) {
    long double s = 0;
    for (std::size_t j = 0; j < m; ++j) s += v->d[j * n + i];
    rs[i] = static_cast<double>(s);
  }
  V vp(m);
  for (std::size_t j = 0; j < m; ++j) {
    long double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += v->d[j * n + i] / (rs[i] > 0 ? rs[i] : 1);
    vp[j] = static_cast<double>(s / static_cast<long double>(n));
  }
  out = vec(vp);
  return true;
}

// .cartsub() (R/lrncart.R): var and rgt the nodes in preorder (from 0, var
// < 0 a leaf), cmpl their complexities. par the parent (from 1, 0 for the
// root), keep the nodes under splits above cp, leaf those that end there.
bool k_cartsk(const Node &a, Node &out, std::string &) {
  const V &var = a.at("var")->d, &rgt = a.at("rgt")->d, &cm = a.at("cmpl")->d;
  const double cp = a.at("cp")->d[0];
  const std::size_t nn = var.size();
  V par(nn, 0), keep(nn, 1), leaf(nn);
  for (std::size_t i = 0; i < nn; ++i) {
    if (var[i] >= 0) {
      if (i + 1 < nn) par[i + 1] = static_cast<double>(i + 1);
      par[static_cast<std::size_t>(rgt[i])] = static_cast<double>(i + 1);
    }
    leaf[i] = var[i] < 0 || cm[i] <= cp;
  }
  for (std::size_t k = 1; k < nn; ++k) {
    const std::size_t p = static_cast<std::size_t>(par[k]) - 1;
    keep[k] = keep[p] != 0 && cm[p] > cp;
  }
  Node kp = vec(keep), lf = vec(leaf);
  kp.k = lf.k = Node::LGL;
  out.add("keep", kp);
  out.add("leaf", lf);
  out.add("par", ivec(par));
  return true;
}

// .rfmax() and .rfmrg() (R/lrnrf.R): v the vote shares, rows by classes;
// cls the column of the largest share (from 1, the first on ties, NaN for
// a row with a missing share); with k (true classes from 1) mg the share
// of the true class less the largest other.
bool k_rfvk(const Node &a, Node &out, std::string &) {
  const Node *v = a.at("v");
  const V &k = a.at("k")->d;
  const std::size_t n = static_cast<std::size_t>(v->dim[0]), K = static_cast<std::size_t>(v->dim[1]);
  auto at = [&](std::size_t i, std::size_t j) { return v->d[j * n + i]; };
  V cls(n), mg(k.size());
  for (std::size_t i = 0; i < n; ++i) {
    bool na = false;
    for (std::size_t j = 0; j < K; ++j) na = na || std::isnan(at(i, j));
    std::size_t m = 0;
    for (std::size_t j = 1; j < K; ++j) {
      if (at(i, m) < at(i, j)) m = j;
    }
    cls[i] = na ? NAN : static_cast<double>(m + 1);
  }
  for (std::size_t i = 0; i < k.size(); ++i) {
    const std::size_t t = static_cast<std::size_t>(k[i]) - 1;
    double o = -HUGE_VAL;
    for (std::size_t j = 0; j < K; ++j) {
      if (j != t) o = std::isnan(at(i, j)) || std::isnan(o) ? NAN : std::max(o, at(i, j));
    }
    mg[i] = at(i, t) - o;
  }
  out.add("cls", ivec(cls));
  out.add("mg", vec(mg));
  return true;
}

// lrperf() (src/lpf.h) but for cllrmin() and lrcal().
bool k_lpfk(const Node &a, Node &out, std::string &) {
  const lpf::Pf r = lpf::perf(a.at("same")->d, a.at("diff")->d, a.at("p0")->d[0], a.at("k")->d,
                              a.at("level")->d[0]);
  out.add("br", num(r.br));
  out.add("auc", vec(V(r.a, r.a + 3)));
  out.add("dl", vec(r.dl));
  out.add("fp", vec(r.fp));
  out.add("fn", vec(r.fn));
  out.add("eer", num(r.eer));
  out.add("bd", vec(r.bd));
  out.add("bs", vec(r.bs));
  out.add("rx", ivec(r.rx));
  out.add("rlo", vec(r.rlo));
  out.add("rhi", vec(r.rhi));
  return true;
}

// .lpauc() (src/lpf.h): auc, lo, hi.
bool k_lpauk(const Node &a, Node &out, std::string &) {
  double r[3];
  lpf::auc(a.at("s")->d, a.at("d")->d, a.at("z")->d[0], r);
  out = vec(V(r, r + 3));
  return true;
}

// .lpeer() (src/lpf.h).
bool k_lpeek(const Node &a, Node &out, std::string &) {
  out = num(lpf::eer(a.at("fpr")->d, a.at("fnr")->d));
  return true;
}

// .lrwalk() (src/lrw.h): the leaf (from 1) each row of z reaches.
bool k_lrwk(const Node &a, Node &out, std::string &) {
  const Node *z = a.at("z");
  const V &var = a.at("var")->d, &cut = a.at("cut")->d, &lft = a.at("lft")->d, &rgt = a.at("rgt")->d;
  const std::size_t nt = static_cast<std::size_t>(z->dim[0]);
  V nd(nt);
  for (std::size_t i = 0; i < nt; ++i) nd[i] = lrw::walk(var, cut, lft, rgt, z->d.data(), nt, i) + 1;
  out = ivec(nd);
  return true;
}

}  // namespace svk

#include "rkb.h"
#include "rkc.h"
