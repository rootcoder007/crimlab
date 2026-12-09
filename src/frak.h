// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of forensic functions of R (alfreq() in R/alfreq.R,
// bbxbay() in R/bbxbay.R,
// bbxerr() in R/bbxerr.R, blfeat() in R/blfeat.R, cnsamp() in
// R/cnsamp.R), shared by the R package (src/bfrx.cpp) and
// clab_jrun() (cli/jfra.inc, cli/jfrb.inc, cli/jwp1.inc), which check the arguments in
// R's words first. sum(),
// prod(), mean() and colMeans() of R work in long double, and so do these.
// Header only.
#ifndef CLAB_FRAK_H
#define CLAB_FRAK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#include "crimlab.h"
#include "json.h"
#include "kutil.h"
#include "sgnl.h"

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

// .bbypost() of bbxbay(): the posterior median, mean and the ends of the
// highest-density set of level of the mean mu of a beta-binomial for the
// counts y of n by examiner, on an m by m grid of logit(mu) and log(kappa)
// (.bbygrid()); lb(a, b) is lbeta(). o gets est, mean, lo and hi.
template <class Lb>
void bbpost(const std::vector<double> &y, const std::vector<double> &n, int m, double level, Lb lb, double *o) {
  // the distinct (y, n) pairs in order, and how often each comes
  std::vector<double> uy, un, mu;
  for (std::size_t j = 0; j < y.size(); ++j) {
    std::size_t u = 0;
    while (u < uy.size() && !(uy[u] == y[j] && un[u] == n[j])) ++u;
    if (u == uy.size()) uy.push_back(y[j]), un.push_back(n[j]), mu.push_back(0);
    mu[u] += 1;
  }
  const auto pl = [](double x) { return 1 / (1 + std::exp(-x)); };  // plogis()
  // qlogis(c(1e-7, 1 - 1e-7)): log(p / (1 - p))
  const double p0 = 1e-7, p1 = 1 - 1e-7, lr0 = std::log(p0 / (1 - p0)), lr1 = std::log(p1 / (1 - p1));
  const double h = (lr1 - lr0) / m, kr0 = std::log(1e-3), kr1 = std::log(1e6);
  const std::size_t M = static_cast<std::size_t>(m);
  std::vector<double> t(M), mv(M), lwm(M), ka(M), lwk(M);
  for (std::size_t i = 0; i < M; ++i) {
    const double s = static_cast<double>(i + 1) - 0.5;
    t[i] = lr0 + h * s;
    mv[i] = pl(t[i]);
    lwm[i] = std::log(mv[i]) + std::log1p(-mv[i]);
    const double lk = kr0 + (kr1 - kr0) / m * s;
    ka[i] = std::exp(lk);
    lwk[i] = lk - 2 * std::log1p(ka[i]);
  }
  std::vector<double> lp(M * M);
  double mx = -HUGE_VAL;
  for (std::size_t l = 0; l < M; ++l) {
    kutil::intr(static_cast<double>(M));
    for (std::size_t i = 0; i < M; ++i) {
      const double a = mv[i] * ka[l], b = (1 - mv[i]) * ka[l], l0 = lb(a, b);
      // %*% mult as the reference dgemv adds it
      double z = 0;
      for (std::size_t u = 0; u < uy.size(); ++u) z = z + mu[u] * (lb(a + uy[u], b + (un[u] - uy[u])) - l0);
      const double v = z + lwm[i] + lwk[l];
      lp[l * M + i] = v;
      if (v > mx) mx = v;
    }
  }
  std::vector<double> pm(M);
  for (std::size_t i = 0; i < M; ++i) {
    long double r = 0;
    for (std::size_t l = 0; l < M; ++l) r += std::exp(lp[l * M + i] - mx);
    pm[i] = static_cast<double>(r);
  }
  const double tot = lsum(pm);
  for (double &v : pm) v /= tot;
  std::vector<double> cu(M);
  long double c = 0, me = 0;
  for (std::size_t i = 0; i < M; ++i) {
    c += pm[i];
    cu[i] = static_cast<double>(c);
    me += static_cast<long double>(pm[i]) * mv[i];
  }
  std::size_t im = 0;
  while (im + 1 < M && !(cu[im] >= 0.5)) ++im;
  const double fr = (0.5 - (cu[im] - pm[im])) / pm[im];
  // order(pm, decreasing = TRUE): ties in their order
  std::vector<std::size_t> od(M);
  std::iota(od.begin(), od.end(), std::size_t{0});
  std::stable_sort(od.begin(), od.end(), [&](std::size_t i, std::size_t j) { return pm[i] > pm[j]; });
  std::size_t lo = M, hi = 0;
  long double cs = 0;
  for (std::size_t k = 0; k < M; ++k) {
    cs += pm[od[k]];
    lo = std::min(lo, od[k]);
    hi = std::max(hi, od[k]);
    if (static_cast<double>(cs) >= level) break;
  }
  o[0] = pl(t[im] - h / 2 + fr * h);
  o[1] = static_cast<double>(me);
  o[2] = pl(t[lo] - h / 2);
  o[3] = pl(t[hi] + h / 2);
}

// .bbrt() of bbxerr() on the responses rows: t is 1 when mated, cd the call
// as 1 (pos), 2 (neg) or 0 (another label); inc 0 (exclude), 1 (include)
// or 2 (error). x and n get the false positives and false negatives and
// their denominators.
inline void bbrt(const std::vector<int> &t, const std::vector<int> &cd, const std::vector<std::size_t> &rows, int inc,
                 double *x, double *n) {
  double fp = 0, tn = 0, fn = 0, tp = 0, nu = 0, nm = 0;
  for (std::size_t i : rows) {
    const bool m = t[i] == 1;
    (m ? nm : nu) += 1;
    if (cd[i] == 1) (m ? tp : fp) += 1;
    if (cd[i] == 2) (m ? fn : tn) += 1;
  }
  if (inc == 0) {
    x[0] = fp, n[0] = fp + tn, x[1] = fn, n[1] = fn + tp;
  } else if (inc == 1) {
    x[0] = fp, n[0] = nu, x[1] = fn, n[1] = nm;
  } else {
    x[0] = nu - tn, n[0] = nu, x[1] = nm - tp, n[1] = nm;
  }
}

// .bbboot() of bbxerr(): nboot resamples of whole examiners (rows holds
// the responses of each, examiners sorted) drawn with the uniforms u of
// cunif(), k per resample; o gets the quantiles al / 2 of the two rates,
// then 1 - al / 2.
inline void bbboot(const std::vector<int> &t, const std::vector<int> &cd, const std::vector<std::vector<std::size_t>> &rows,
                   const std::vector<double> &u, std::size_t nboot, double al, int inc, double *o) {
  const std::size_t k = rows.size();
  std::vector<double> r0(nboot), r1(nboot);
  std::vector<std::size_t> ix;
  for (std::size_t s = 0; s < nboot; ++s) {
    ix.clear();
    for (std::size_t j = 0; j < k; ++j) {
      const std::size_t pk = static_cast<std::size_t>(std::floor(u[s * k + j] * static_cast<double>(k)));
      ix.insert(ix.end(), rows[pk].begin(), rows[pk].end());
    }
    double x[2], n[2];
    bbrt(t, cd, ix, inc, x, n);
    r0[s] = x[0] / n[0];
    r1[s] = x[1] / n[1];
  }
  o[0] = q7(r0, al / 2), o[1] = q7(r1, al / 2), o[2] = q7(r0, 1 - al / 2), o[3] = q7(r1, 1 - al / 2);
}

// .blsig() of blfeat(): for each shift l from -L to L of signature b
// against a, the correlation of the overlapping pairs present in both
// (NA below three pairs or without variation), their number and the root
// mean squared difference (NA below three pairs).
struct Bls {
  std::vector<double> lg, r, n, d;
  bool intr = false;
};
// The direct sums, shift by shift (exact; O(n (2 L + 1)) work), polling
// the host's interrupt once per shift.
inline bool blsig0(const std::vector<double> &a, const std::vector<double> &b, long L, Bls &o) {
  const long na = static_cast<long>(a.size()), nb = static_cast<long>(b.size());
  std::vector<double> x, y, w;
  for (long l = -L; l <= L; ++l) {
    if (kutil::stop(static_cast<double>(na))) return false;
    x.clear(), y.clear();
    // only the overlap: 1 <= i <= na and 1 <= i - l <= nb
    for (long i = std::max(1L, 1 + l); i <= std::min(na, nb + l); ++i) {
      const long j = i - l;
      const double ai = a[static_cast<std::size_t>(i - 1)], bj = b[static_cast<std::size_t>(j - 1)];
      if (std::isnan(ai) || std::isnan(bj)) continue;
      x.push_back(ai), y.push_back(bj);
    }
    const std::size_t m = x.size();
    o.lg.push_back(static_cast<double>(l));
    o.n.push_back(static_cast<double>(m));
    if (m < 3) {
      o.r.push_back(clabj::NA), o.d.push_back(clabj::NA);
      continue;
    }
    const double mx = rmean(x), my = rmean(y);
    long double sxy = 0, sxx = 0, syy = 0;
    w.resize(m);
    for (std::size_t i = 0; i < m; ++i) {
      const double dx = x[i] - mx, dy = y[i] - my, e = x[i] - y[i];
      sxx += static_cast<long double>(dx) * dx, syy += static_cast<long double>(dy) * dy, sxy += static_cast<long double>(dx) * dy;
      w[i] = e * e;
    }
    const double den = std::sqrt(static_cast<double>(sxx) * static_cast<double>(syy));
    o.r.push_back(den > 0 ? static_cast<double>(sxy) / den : clabj::NA);
    o.d.push_back(std::sqrt(rmean(w)));
  }
  return true;
}

// The same statistics from six cross-correlations by the FFT
// (O(n log n) for every shift at once): the counts, sums, sums of squares
// and of products of the present pairs at each shift, from the signatures
// centred on their means (so that the per-shift sums of squares lose
// little to cancellation). Used when the direct sums would cost more than
// some 10^7 operations; agrees with them to about 1e-12.
inline bool blsigf(const std::vector<double> &a, const std::vector<double> &b, long L, Bls &o) {
  const long na = static_cast<long>(a.size()), nb = static_cast<long>(b.size());
  int nf = 1;
  while (nf < na + nb) nf *= 2;
  const std::size_t N = static_cast<std::size_t>(nf);
  auto mean = [](const std::vector<double> &v) {
    long double s = 0;
    double k = 0;
    for (double e : v) {
      if (!std::isnan(e)) s += e, k += 1;
    }
    return k > 0 ? static_cast<double>(s / k) : 0.0;
  };
  const double ma = mean(a), mb = mean(b);
  // u: a at i (0-based); v: b reversed, so that conv(u, v)[nb - 1 + l] is
  // the sum over i of u_i v_(i - l)
  std::vector<std::vector<double>> ur(3, std::vector<double>(N, 0.0)), ui(3, std::vector<double>(N, 0.0)),
      vr(3, std::vector<double>(N, 0.0)), vi(3, std::vector<double>(N, 0.0));
  for (long i = 0; i < na; ++i) {
    const double e = a[static_cast<std::size_t>(i)];
    if (std::isnan(e)) continue;
    const std::size_t k = static_cast<std::size_t>(i);
    ur[0][k] = 1, ur[1][k] = e - ma, ur[2][k] = (e - ma) * (e - ma);
  }
  for (long j = 0; j < nb; ++j) {
    const double e = b[static_cast<std::size_t>(j)];
    if (std::isnan(e)) continue;
    const std::size_t k = static_cast<std::size_t>(nb - 1 - j);
    vr[0][k] = 1, vr[1][k] = e - mb, vr[2][k] = (e - mb) * (e - mb);
  }
  for (int q = 0; q < 3; ++q) {
    if (kutil::stop(static_cast<double>(N) * 20) || clab_fft(ur[q].data(), ui[q].data(), nf, 0) != CLAB_OK ||
        clab_fft(vr[q].data(), vi[q].data(), nf, 0) != CLAB_OK) {
      return false;
    }
  }
  // the pairs (u, v) of: count, sum x, sum y, sum x^2, sum y^2, sum x y
  static const int pu[6] = {0, 1, 0, 2, 0, 1}, pv[6] = {0, 0, 1, 0, 2, 1};
  std::vector<std::vector<double>> S(6);
  for (int k = 0; k < 6; ++k) {
    if (kutil::stop(static_cast<double>(N) * 20)) return false;
    std::vector<double> re(N), im(N);
    const std::vector<double> &xr = ur[pu[k]], &xi = ui[pu[k]], &yr = vr[pv[k]], &yi = vi[pv[k]];
    for (std::size_t t = 0; t < N; ++t) {
      re[t] = xr[t] * yr[t] - xi[t] * yi[t];
      im[t] = xr[t] * yi[t] + xi[t] * yr[t];
    }
    if (clab_fft(re.data(), im.data(), nf, 1) != CLAB_OK) return false;
    for (double &e : re) e /= static_cast<double>(N);
    S[static_cast<std::size_t>(k)] = re;
  }
  for (long l = -L; l <= L; ++l) {
    const long ix = nb - 1 + l;
    const bool in = ix >= 0 && ix < na + nb - 1;
    const std::size_t z = static_cast<std::size_t>(in ? ix : 0);
    const double m = in ? std::nearbyint(S[0][z]) : 0;
    o.lg.push_back(static_cast<double>(l));
    o.n.push_back(m);
    if (m < 3) {
      o.r.push_back(clabj::NA), o.d.push_back(clabj::NA);
      continue;
    }
    const double sx = S[1][z], sy = S[2][z];
    const double sxx = S[3][z] - sx * sx / m, syy = S[4][z] - sy * sy / m, sxy = S[5][z] - sx * sy / m;
    // no variation: what is left is rounding of the sums of squares
    const double tx = 1e-11 * std::fabs(S[3][z]), ty = 1e-11 * std::fabs(S[4][z]);
    double r = clabj::NA;
    if (sxx > tx && syy > ty) r = std::fmax(-1.0, std::fmin(1.0, sxy / std::sqrt(sxx * syy)));
    o.r.push_back(r);
    // sum (x - y)^2 with x = a' + ma, y = b' + mb
    const double dm = ma - mb;
    const double dd = S[3][z] + S[4][z] - 2 * S[5][z] + 2 * dm * (sx - sy) + m * dm * dm;
    o.d.push_back(std::sqrt(std::fmax(0.0, dd / m)));
  }
  return true;
}

// .blsig(): the direct sums when they are cheap, else the FFT; L is
// capped at the longest shift with any overlap. intr: the host asked to
// stop (nothing else in o is then to be read).
inline Bls blsig(const std::vector<double> &a, const std::vector<double> &b, long L) {
  const long na = static_cast<long>(a.size()), nb = static_cast<long>(b.size());
  Bls o;
  L = std::max(0L, std::min(L, std::max(na, nb) - 1));
  const double work = static_cast<double>(std::min(na, nb)) * static_cast<double>(2 * L + 1);
  const bool ok = work <= 1e7 ? blsig0(a, b, L, o) : blsigf(a, b, L, o);
  o.intr = !ok;
  return o;
}

// .blsam() of blfeat(): for each k from 0 to p - 1 the mean of the scores
// s[i, (i + k) mod p] of the p by p matrix s (column-major).
inline std::vector<double> blsam(const std::vector<double> &s, std::size_t p) {
  std::vector<double> sa(p), v(p);
  for (std::size_t k = 0; k < p; ++k) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t i = 0; i < p; ++i) v[i] = s[i + p * ((i + k) % p)];
    sa[k] = rmean(v);
  }
  return sa;
}

// The distribution functions cnsamp() takes from its host: R's in the R
// package, clab's in clab_jrun().
struct Cnf {
  double (*pbu)(double x, double a, double b);  // pbeta(x, a, b, lower.tail = FALSE)
  double (*lch)(double n, double k);            // lchoose()
  double (*lb)(double a, double b);             // lbeta()
};

// .cnh2() of cnsamp(): P(theta > thr | z of n positive) under a beta(a, b)
// prior; nc < 0 for a large consignment, otherwise the consignment size.
inline double cnh2(double z, double n, double thr, double a, double b, double nc, const Cnf &F) {
  if (nc < 0) return F.pbu(thr, a + z, b + n - z);
  double t = thr * nc;
  if (std::fabs(t - std::nearbyint(t)) < 1e-9 * std::max(1.0, t)) t = std::nearbyint(t);
  const double m = nc - n, l0 = F.lb(a + z, b + n - z);
  long double num = 0, den = 0;
  for (double y = 0; y <= m; y += 1) {
    const double p = std::exp(F.lch(m, y) + F.lb(a + z + y, b + n - z + m - y) - l0);
    den += p;
    if (z + y > t) num += p;
  }
  return std::min(1.0, static_cast<double>(num) / static_cast<double>(den));
}

// .cnreq() of cnsamp(): the smallest all-negative sample that gives
// P(theta > thr) at least prob, by doubling then bisection; NA when none.
inline double cnreq(double thr, double a, double b, double nc, double prob, const Cnf &F) {
  auto f = [&](double m) { return cnh2(m, m, thr, a, b, nc, F) >= prob; };
  if (f(0)) return 0;
  const double top = nc < 0 ? 2147483647.0 : nc;
  double hi = 1;
  while (hi < top && !f(hi)) hi = std::min(top, 2 * hi);
  if (!f(hi)) return clabj::NA;
  double lo = std::floor(hi / 2);
  while (hi - lo > 1) {
    const double md = std::floor((lo + hi) / 2);
    if (f(md)) {
      hi = md;
    } else {
      lo = md;
    }
  }
  return hi;
}

}  // namespace frak

#endif
