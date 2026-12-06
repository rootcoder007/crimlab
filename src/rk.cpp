// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of R functions for .Call(C_clab_r_svk) whose R front ends check
// the arguments and keep R's words: the computation in R's order of
// operations (a sum(), colSums() or colMeans() of R a long double sum, a
// matrix product or factorisation in the reference BLAS and LAPACK order).
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "crimlab.h"
#include "svk.h"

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
      s += d * d;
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
    ss += z[i] * z[i];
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

}  // namespace svk
