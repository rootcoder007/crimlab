// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of the forensic frequency functions of R (alfreq() in
// R/alfreq.R), shared by the R package (src/bfrx.cpp) and clab_jrun()
// (cli/jfra.inc), which check the arguments in R's words first. sum(),
// prod(), mean() and colMeans() of R work in long double, and so do these.
// Header only.
#ifndef CLAB_FRAK_H
#define CLAB_FRAK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "json.h"

namespace frak {

// R's sum() of doubles: added in long double.
inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

inline double lprod(const std::vector<double> &x) {
  long double s = 1;
  for (double e : x) s *= e;
  return static_cast<double>(s);
}

// mean() of R: long double sum, then the correction pass
inline double rmean(const std::vector<double> &x) {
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

// colMeans() of R: long double sum over n, no correction pass
inline double cmean(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  s /= static_cast<long double>(x.size());
  return static_cast<double>(s);
}

// quantile(x, p, type = 7, names = FALSE) of the values that are not NaN
inline double q7(std::vector<double> x, double p) {
  x.erase(std::remove_if(x.begin(), x.end(), [](double v) { return std::isnan(v); }), x.end());
  if (x.empty()) return clabj::NA;
  std::sort(x.begin(), x.end());
  const double ix = 1 + static_cast<double>(x.size() - 1) * p;
  const double lo = std::floor(ix), hi = std::ceil(ix);
  const double a = x[static_cast<std::size_t>(lo) - 1], b = x[static_cast<std::size_t>(hi) - 1];
  const double h = ix - lo;
  if (ix > lo && b != a) return (1 - h) * a + h * b;
  return a;
}

// .afmp(): the match probability of a genotype with allele frequencies p
// and q (p alone when homozygous) under theta.
inline double afmp(double p, double q, bool hom, double th) {
  const double d = (1 + th) * (1 + 2 * th);
  if (hom) return (2 * th + (1 - th) * p) * (3 * th + (1 - th) * p) / d;
  return 2 * (th + (1 - th) * p) * (th + (1 - th) * q) / d;
}

// alfreq(): by marker the Dirichlet parameters al of the profile's alleles
// (the rest pooled last), their frequencies p and whether it is
// homozygous.
struct Afc {
  std::vector<double> al, p;
  bool hom = false;
};
// By marker the match probability (pt), its mean (lm) and quantile q (lu)
// over the nsim draws; for the profile the product (mp) and the mean and
// quantile of the drawn products. u holds the nsim columns of uniforms of
// cunif(), one per parameter of every marker; qg(p, a) is qgamma(p, a).
struct Afr {
  std::vector<double> pt, lm, lu;
  double mp = 0, mean = 0, up = 0;
};
template <class Qg>
Afr alfreq(const std::vector<Afc> &cats, const std::vector<double> &u, std::size_t nsim, double th, double q, Qg qg) {
  std::size_t tc = 0;
  for (const Afc &z : cats) tc += z.al.size();
  const std::size_t nl = cats.size();
  std::vector<std::vector<double>> mpl(nl, std::vector<double>(nsim));
  for (std::size_t s = 0; s < nsim; ++s) {
    std::size_t off = s * tc;
    for (std::size_t j = 0; j < nl; ++j) {
      const Afc &z = cats[j];
      std::vector<double> gv(z.al.size());
      long double gs = 0;
      for (std::size_t r = 0; r < gv.size(); ++r) {
        gv[r] = qg(u[off + r], z.al[r]);
        gs += gv[r];
      }
      off += gv.size();
      const double sum = static_cast<double>(gs);
      mpl[j][s] = afmp(gv[0] / sum, z.hom ? 0 : gv[1] / sum, z.hom, th);
    }
  }
  Afr r;
  std::vector<double> tot(nsim), t(nl);
  for (std::size_t s = 0; s < nsim; ++s) {
    for (std::size_t j = 0; j < nl; ++j) t[j] = mpl[j][s];
    tot[s] = lprod(t);
  }
  r.pt.resize(nl), r.lm.resize(nl), r.lu.resize(nl);
  for (std::size_t j = 0; j < nl; ++j) {
    r.pt[j] = afmp(cats[j].p[0], cats[j].hom ? 0 : cats[j].p[1], cats[j].hom, th);
    r.lm[j] = cmean(mpl[j]);
    r.lu[j] = q7(mpl[j], q);
  }
  r.mp = lprod(r.pt);
  r.mean = rmean(tot);
  r.up = q7(tot, q);
  return r;
}

}  // namespace frak

#endif
