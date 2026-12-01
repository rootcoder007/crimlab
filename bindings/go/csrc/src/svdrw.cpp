// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The draws of R's rpois(), rbinom(), rnbinom(size, mu = ), rnorm() and
// sample(prob = , replace = TRUE) on svk::rng, R's own generator: after
// rng g(seed) they give exactly what R gives after set.seed(seed), each
// by the algorithm of R's nmath and src/main/random.c (R 4.7; rbinom()
// of the binomial kind "BTPE", which R before 4.7 had with a Stirling
// term of the wrong sign, so that a draw in the squeeze region of BTPE
// can differ there). What R keeps in static variables lives in the
// generator, so draws depend on nothing but its stream.
#include <climits>
#include <cmath>
#include <cstdlib>
#include <vector>

#include "kutil.h"
#include "svk.h"

namespace svk {

double rng::pois(double mu) { return rpo::pois(*this, ps, mu); }

namespace drw {

// R_pow_di(): x to the whole power n by repeated squaring
double powdi(double x, int n) {
  double xn = 1.0;
  if (std::isnan(x)) return x;
  if (n == 0) return xn;
  if (!std::isfinite(x)) return std::pow(x, static_cast<double>(n));
  const bool neg = n < 0;
  if (neg) n = -n;
  for (;;) {
    if (n & 1) xn *= x;
    if (n >>= 1) {
      x *= x;
    } else {
      break;
    }
  }
  return neg ? 1.0 / xn : xn;
}

// one term of the Stirling series of BTPE's final test
double stt(double v, double v2) { return (13860. - (462. - (132. - (99. - 140. / v2) / v2) / v2) / v2) / v; }

}  // namespace drw
using namespace drw;

// rbinom() (Kachitvichyanukul and Schmeiser 1988, doi:10.1145/42372.42381):
// inversion of the distribution function below n min(p, 1 - p) = 30, the
// triangle, parallelogram and exponential tails of BTPE from 30 up
double rng::binom(double nin, double pp) {
  if (!std::isfinite(nin)) return kutil::nan();
  double r = std::nearbyint(nin);
  if (r != nin || !std::isfinite(pp) || r < 0 || pp < 0. || pp > 1.) return kutil::nan();
  if (r == 0 || pp == 0.) return 0;
  if (pp == 1.) return r;
  if (r >= INT_MAX) return kutil::nan();  // R draws by qbinom() there: not here
  const int n = static_cast<int>(r);
  const double p = pp < 1. - pp ? pp : 1. - pp, q = 1. - p, np = n * p;
  r = p / q;
  const double g = r * (n + 1);
  int ix = 0;
  bool small = np < 30.0;
  if (pp != bpsave || n != bnsave) {
    bpsave = pp;
    bnsave = n;
    if (small) {
      // (1 - p)^n, by log1p() when 1 - p would round
      bqn = p > 0.25 ? powdi(q, n) : std::exp(n * std::log1p(-p));
    } else {
      const double ffm = np + p;
      bm = static_cast<int>(ffm);
      bfm = bm;
      bnpq = np * q;
      bp1 = static_cast<int>(2.195 * std::sqrt(bnpq) - 4.6 * q) + 0.5;
      bxm = bfm + 0.5;
      bxl = bxm - bp1;
      bxr = bxm + bp1;
      bc = 0.134 + 20.5 / (15.3 + bfm);
      double al = (ffm - bxl) / (ffm - bxl * p);
      bxll = al * (1.0 + 0.5 * al);
      al = (bxr - ffm) / (bxr * q);
      bxlr = al * (1.0 + 0.5 * al);
      bp2 = bp1 * (1.0 + bc + bc);
      bp3 = bp2 + bc / bxll;
      bp4 = bp3 + bc / bxlr;
    }
  }
  if (small) {
    for (;;) {
      ix = 0;
      double f = bqn, u = unif();
      bool hit = false;
      for (;;) {
        if (u < f) {
          hit = true;
          break;
        }
        if (ix > 110) break;
        u -= f;
        ix++;
        f *= (g / ix - r);
      }
      if (hit) break;
    }
  } else {
    const int m = bm;
    for (;;) {
      const double u = unif() * bp4;
      double v = unif();
      if (u <= bp1) {
        ix = static_cast<int>(bxm - bp1 * v + u);
        break;
      }
      if (u <= bp2) {
        const double x = bxl + (u - bp1) / bc;
        v = v * bc + 1.0 - std::fabs(bxm - x) / bp1;
        if (v > 1.0 || v <= 0.) continue;
        ix = static_cast<int>(x);
      } else if (u > bp3) {
        ix = static_cast<int>(bxr - std::log(v) / bxlr);
        if (ix > n) continue;
        v = v * (u - bp3) * bxlr;
      } else {
        ix = static_cast<int>(bxl + std::log(v) / bxll);
        if (ix < 0) continue;
        v = v * (u - bp2) * bxll;
      }
      const int k = std::abs(ix - m);
      if (k <= 20 || k >= bnpq / 2 - 1) {
        double f = 1.;
        if (m < ix) {
          for (int i = m + 1; i <= ix; i++) f *= (g / i - r);
        } else if (m != ix) {
          for (int i = ix + 1; i <= m; i++) f /= (g / i - r);
        }
        if (v <= f) break;
      } else {
        const double amaxp = (k / bnpq) * ((k * (k / 3. + 0.625) + 0.16666666666666666) / bnpq + 0.5),
                     ynorm = -k * k / (2.0 * bnpq), alv = std::log(v);
        if (alv < ynorm - amaxp) break;
        if (alv <= ynorm + amaxp) {
          const double x1 = ix + 1, f1 = bfm + 1., z = n + 1 - bfm, w = n - ix + 1.;
          if (alv <= bxm * std::log(f1 / x1) + (n - m + 0.5) * std::log(z / w) +
                         (ix - m) * std::log(w * p / (x1 * q)) + (stt(f1, f1 * f1) + stt(z, z * z)) / 166320. -
                         (stt(x1, x1 * x1) + stt(w, w * w)) / 166320.) {
            break;
          }
        }
      }
    }
  }
  if (bpsave > 0.5) ix = n - ix;
  return static_cast<double>(ix);
}

// rnbinom_mu(): a Poisson draw at a gamma mean (size, scale mu / size)
double rng::nbinom(double size, double mu) {
  if (!std::isfinite(mu) || std::isnan(size) || size <= 0 || mu < 0) return kutil::nan();
  if (!std::isfinite(size)) size = 1.7976931348623157e308 / 2.;
  return mu == 0 ? 0 : pois(gamma(size, mu / size));
}

// rnorm(): no draw when sd is 0 or mu is not finite
double rng::rnorm(double mu, double sd) {
  if (std::isnan(mu) || !std::isfinite(sd) || sd < 0.) return kutil::nan();
  if (sd == 0. || !std::isfinite(mu)) return mu;
  return mu + sd * norm();
}

namespace drw {

// R's revsort(): heapsort of a into decreasing order, ib alongside
void revsort(double *a, int *ib, int n) {
  if (n <= 1) return;
  a--;
  ib--;
  int l = (n >> 1) + 1, ir = n, i, j, ii;
  double ra;
  for (;;) {
    if (l > 1) {
      l = l - 1;
      ra = a[l];
      ii = ib[l];
    } else {
      ra = a[ir];
      ii = ib[ir];
      a[ir] = a[1];
      ib[ir] = ib[1];
      if (--ir == 1) {
        a[1] = ra;
        ib[1] = ii;
        return;
      }
    }
    i = l;
    j = l << 1;
    while (j <= ir) {
      if (j < ir && a[j] > a[j + 1]) ++j;
      if (ra > a[j]) {
        a[i] = a[j];
        ib[i] = ib[j];
        j += (i = j);
      } else {
        j = ir + 1;
      }
    }
    a[i] = ra;
    ib[i] = ii;
  }
}

}  // namespace drw
using namespace drw;

// sample.int(n, k, TRUE, p): p scaled to sum 1 (FixupProb()); then, with
// more than 200 values of n p_i above 0.1, Walker's alias method (Ripley
// 1987, Alg. 3.13B), else inversion over the probabilities sorted into
// decreasing order. p must be finite, at least 0, one of them positive.
void rng::psamp(std::vector<double> p, int k, int *out) {
  const int n = static_cast<int>(p.size());
  double sum = 0.0;
  for (double v : p) {
    if (v > 0.0) sum += v;
  }
  for (double &v : p) v /= sum;
  int nc = 0;
  for (int i = 0; i < n; i++) {
    if (n * p[i] > 0.1) nc++;
  }
  if (nc > 200) {
    std::vector<int> hl(static_cast<std::size_t>(n)), a(static_cast<std::size_t>(n), 0);
    std::vector<double> qq(static_cast<std::size_t>(n));
    int *H = hl.data(), *L = hl.data() + n;
    for (int i = 0; i < n; i++) {
      qq[i] = p[i] * n;
      if (qq[i] < 1.) {
        *H++ = i;
      } else {
        *--L = i;
      }
    }
    if (H > hl.data() && L < hl.data() + n) {
      for (int kk = 0; kk < n - 1; kk++) {
        const int i = hl[kk], j = *L;
        a[i] = j;
        qq[j] += qq[i] - 1.;
        if (qq[j] < 1.) L++;
        if (L >= hl.data() + n) break;
      }
    }
    for (int i = 0; i < n; i++) qq[i] += i;
    for (int i = 0; i < k; i++) {
      const int kk = static_cast<int>(index(n));
      const double ru = kk + unif();
      out[i] = (ru < qq[kk]) ? kk + 1 : a[kk] + 1;
    }
    return;
  }
  std::vector<int> perm(static_cast<std::size_t>(n));
  for (int i = 0; i < n; i++) perm[i] = i + 1;
  revsort(p.data(), perm.data(), n);
  for (int i = 1; i < n; i++) p[i] += p[i - 1];
  for (int i = 0; i < k; i++) {
    const double ru = unif();
    int j = 0;
    for (; j < n - 1; j++) {
      if (ru <= p[j]) break;
    }
    out[i] = perm[j];
  }
}

}  // namespace svk
