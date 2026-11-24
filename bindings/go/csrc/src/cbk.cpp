// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The kernels of cbk.h.
#include "cbk.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>

#include "kutil.h"

namespace cbk {

void seed(svk::rng &g, double s) {
  if (std::fabs(s) <= 2147483647.0) {
    g = svk::rng(static_cast<int>(s));
    return;
  }
  const svk::rng lo(static_cast<int>(std::fmod(s, 2147483648.0))),
      hi(-static_cast<int>(std::floor(s / 2147483648.0)));
  g = lo;
  const std::uint32_t na = 0x80000000u;
  for (int j = 0; j < 624; ++j) {
    const std::uint32_t a = lo.mt[j], b = hi.mt[(j + 1) % 624], w = a ^ b;
    g.mt[j] = a == na || b == na || w == na ? 1u : w;
  }
  g.mti = 624;
}

void cxdraw(svk::rng &g, int n, double beta, int ncl, double sdcl, double theta, double b0, double conf, Cxt &t) {
  const std::size_t nn = static_cast<std::size_t>(n);
  t.rc.assign(nn, 0);
  for (int &c : t.rc) c = static_cast<int>(g.index(ncl)) + 1;  // sample.int(ncl, n, TRUE)
  std::vector<double> uc(static_cast<std::size_t>(ncl));
  for (double &v : uc) v = g.rnorm(0, sdcl);  // rnorm(ncl, 0, sdcl)
  t.age.assign(nn, 0);
  g.psamp({0.15, 0.74, 0.11}, n, t.age.data());
  t.male.assign(nn, 0);
  for (double &v : t.male) v = g.binom(1, 0.9);
  std::vector<double> z(nn);
  for (double &v : z) v = g.rnorm(0, 1);
  t.cx.assign(nn, 0);
  for (std::size_t i = 0; i < nn; ++i) {
    const double u = uc[static_cast<std::size_t>(t.rc[i] - 1)];
    const double lp = -2 + 0.3 * (t.age[i] == 1) + 0.2 * t.male[i] + 0.5 * u + conf * z[i];
    t.cx[i] = g.binom(1, 1 / (1 + std::exp(-lp)));  // plogis(lp)
  }
  t.vm.assign(nn, 0);
  for (std::size_t i = 0; i < nn; ++i) {
    const double u = uc[static_cast<std::size_t>(t.rc[i] - 1)];
    const double mu = std::exp(b0 + beta * t.cx[i] + 0.2 * (t.age[i] == 3) - 0.1 * t.male[i] + u + conf * z[i]);
    t.vm[i] = g.nbinom(theta, mu);
  }
}

namespace cin {

// quantile(x, p, type = 1): the smallest order statistic at or past n p
// (with R's fuzz of 4 epsilon)
double q1(const std::vector<double> &s, double p) {
  const double n = static_cast<double>(s.size()), nppm = n * p;
  const double j = std::floor(nppm + 4 * 2.220446049250313e-16);
  double k = nppm > j ? j + 1 : j;
  k = std::min(std::max(k, 1.0), n);
  return s[static_cast<std::size_t>(k) - 1];
}

}  // namespace cin
using namespace cin;

bool abcbf(const std::vector<double> &obs, int n, double pr0, bool hastol, double q, double tol, svk::rng &g,
           const Sim &sim, const Dist &dist, Abc &r, std::string &err) {
  const int k = static_cast<int>(obs.size());
  const int n0 = static_cast<int>(g.binom(n, pr0));  // rbinom(1, n, prior[1])
  std::vector<double> d[2];
  for (int h = 0; h < 2; ++h) {
    const int m = h == 0 ? n0 : n - n0;
    if (m == 0) continue;
    std::vector<double> x;
    const char *w = h == 0 ? "sim0" : "sim1";
    const int rc = sim(h, m, x, err);
    if (rc != 0) return false;
    bool ok = x.size() == static_cast<std::size_t>(m) * static_cast<std::size_t>(k);
    for (std::size_t i = 0; ok && i < x.size(); ++i) ok = std::isfinite(x[i]);
    if (!ok) {
      char b[160];
      std::snprintf(b, sizeof b, "`%s(n)` must return n finite summaries, a matrix of n rows and %d columns", w, k);
      err = b;
      return false;
    }
    std::vector<double> &dd = d[h];
    if (dist) {
      if (dist(x, m, dd, err) != 0) return false;
    } else {
      dd.assign(static_cast<std::size_t>(m), 0);
      for (int i = 0; i < m; ++i) {
        double s = 0;
        for (int j = 0; j < k; ++j) {
          const double e = x[static_cast<std::size_t>(i) * k + j] - obs[static_cast<std::size_t>(j)];
          s += e * e;
        }
        dd[static_cast<std::size_t>(i)] = std::sqrt(s);
      }
    }
    ok = dd.size() == static_cast<std::size_t>(m);
    for (std::size_t i = 0; ok && i < dd.size(); ++i) ok = std::isfinite(dd[i]) && dd[i] >= 0;
    if (!ok) {
      err = "`dist` must return one finite distance, at least 0, per row";
      return false;
    }
  }
  std::vector<double> all = d[0];
  all.insert(all.end(), d[1].begin(), d[1].end());
  std::sort(all.begin(), all.end());
  r.n0 = static_cast<double>(d[0].size());
  r.n1 = static_cast<double>(d[1].size());
  const double pr1 = 1 - pr0;
  auto at = [&](double t, double &a0, double &a1, double &bf, double &rr) {
    a0 = 0;
    a1 = 0;
    for (double v : d[0]) a0 += v <= t;
    for (double v : d[1]) a1 += v <= t;
    bf = a0 / a1 * pr1 / pr0;
    rr = (a0 / r.n0) / (a1 / r.n1);
  };
  r.tol = hastol ? tol : q1(all, q);
  at(r.tol, r.a0, r.a1, r.bf, r.rr);
  r.q = {0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2};
  const std::size_t nq = r.q.size();
  r.ptol.assign(nq, 0);
  r.pa0.assign(nq, 0);
  r.pa1.assign(nq, 0);
  r.pbf.assign(nq, 0);
  r.prr.assign(nq, 0);
  for (std::size_t j = 0; j < nq; ++j) {
    r.ptol[j] = q1(all, r.q[j]);
    at(r.ptol[j], r.pa0[j], r.pa1[j], r.pbf[j], r.prr[j]);
  }
  return true;
}

namespace cin {

// mean() of R: the sum over n, then the mean of the remainders added
double rmean(const std::vector<double> &x) {
  double s = 0;
  for (double v : x) s += v;
  s /= static_cast<double>(x.size());
  double t = 0;
  for (double v : x) t += v - s;
  return s + t / static_cast<double>(x.size());
}

}  // namespace cin
using namespace cin;

bool optbs(int n, int nb, svk::rng &g, const Fit &fit, const Perf &perf, Obs &r, std::string &err) {
  static const char *const bad = "`perf` must return finite numbers, the same number each time";
  auto good = [](const std::vector<double> &v, std::size_t k) {
    bool ok = !v.empty() && (k == 0 || v.size() == k);
    for (double e : v) ok = ok && std::isfinite(e);
    return ok;
  };
  // the apparent performance: a failure here ends the call
  std::vector<double> a;
  if (fit(nullptr, err) != 0 || perf(nullptr, a, err) != 0) return false;
  if (!good(a, 0)) {
    err = bad;
    return false;
  }
  const std::size_t k = a.size();
  r.k = static_cast<int>(k);
  r.app = a;
  r.rep.assign(static_cast<std::size_t>(nb) * k, kutil::nan());
  std::vector<int> rows(static_cast<std::size_t>(n));
  std::vector<double> p1, p0;
  std::string e;
  for (int b = 0; b < nb; ++b) {
    for (int &i : rows) i = static_cast<int>(g.index(n));  // sample.int(n, n, TRUE) - 1
    int rc = fit(&rows, e);
    if (rc == 0) rc = perf(&rows, p1, e);
    if (rc == 0) rc = perf(nullptr, p0, e);
    if (rc == 2) {
      err = e;
      return false;
    }
    if (rc != 0 || !good(p1, k) || !good(p0, k)) continue;
    bool fin = true;
    for (std::size_t j = 0; j < k; ++j) fin = fin && std::isfinite(p1[j] - p0[j]);
    if (!fin) continue;
    for (std::size_t j = 0; j < k; ++j) r.rep[static_cast<std::size_t>(b) * k + j] = p1[j] - p0[j];
    ++r.nok;
  }
  if (r.nok == 0) {
    err = "`fit` or `perf` failed in every resample";
    return false;
  }
  r.opt.assign(k, 0);
  r.corr.assign(k, 0);
  r.se.assign(k, kutil::nan());
  for (std::size_t j = 0; j < k; ++j) {
    std::vector<double> o;
    for (int b = 0; b < nb; ++b) {
      const double v = r.rep[static_cast<std::size_t>(b) * k + j];
      if (!std::isnan(v)) o.push_back(v);
    }
    const double m = rmean(o);
    r.opt[j] = m;
    r.corr[j] = a[j] - m;
    if (o.size() > 1) {
      double ss = 0;
      for (double v : o) ss += (v - m) * (v - m);
      r.se[j] = std::sqrt(ss / static_cast<double>(o.size() - 1)) / std::sqrt(static_cast<double>(o.size()));
    }
  }
  return true;
}

}  // namespace cbk
