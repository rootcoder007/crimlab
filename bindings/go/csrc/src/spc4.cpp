// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// spcorr(): Moran, Geary and Getis-Ord correlograms by distance band
// (Levine 2015, CrimeStat IV ch. 5, pp. 5.26-5.39; Cliff and Ord 1981),
// with a permutation envelope. For each band the statistic uses the
// weights w_ij = 1 (binary) or 1 / max(d_ij, dmin) (inverse) of the pairs
// whose distance falls in the band (or below its upper end: cumulative);
// the moments and z values come from the global kernels (clab_gmoran,
// clab_gearc, clab_gorg) on the band weights; the envelope from nsim
// shuffles of the values over the points, drawn as R draws
// sample.int(n).
#include <algorithm>
#include <cmath>
#include <limits>

#include "crimlab.h"
#include "kutil.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;
const double NaN = std::numeric_limits<double>::quiet_NaN();

// The statistic of band k from its sums: a = sum_{i != j} w z_i z_j (I),
// sum w (x_i - x_j)^2 (C) or sum w x_i x_j (G); s0 its weight total.
double stat(int st, double a, double s0, int n, double m2, double pp) {
  if (!(s0 > 0)) return NaN;
  if (st == 0) return n / s0 * a / m2;
  if (st == 1) return (n - 1) * a / (2 * s0 * m2);
  return a / pp;
}

// Band sums for values v (pair order i < j, band of each pair bd, weight pw).
void sums(int st, const std::vector<double> &v, double xb, const std::vector<int> &bd,
          const std::vector<double> &pw, int n, int nb, bool cum, std::vector<double> &s) {
  s.assign(z(nb), 0.0);
  std::size_t q = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j, ++q) {
      const int b = bd[q];
      if (b < 0) continue;
      const double vi = v[z(i)], vj = v[z(j)];
      double t;
      if (st == 0) {
        t = (vi - xb) * (vj - xb);
      } else if (st == 1) {
        t = (vi - vj) * (vi - vj);
      } else {
        t = vi * vj;
      }
      s[z(b)] += 2 * pw[q] * t;
    }
  }
  if (cum) {
    for (int k = 1; k < nb; ++k) s[z(k)] += s[z(k - 1)];
  }
}

}  // namespace

bool k_spcorr(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, y, v, br;
  if (!sp4::getxy(a, x, y, 4, err) || !getv(a, "v", v, err) || !getv(a, "breaks", br, err, false, true)) return false;
  const int n = static_cast<int>(x.size());
  if (static_cast<int>(v.size()) != n) {
    err = msg("`v` must have one value per point, %d.", n);
    return false;
  }
  std::string sn, wn;
  int nb = 0, ns = 0, sd = 0;
  double dmin = 0, lev = 0;
  bool cum = false;
  if (!sp4::getsx(a, "stat", "moran geary getis", sn, err) || !sp4::getsx(a, "wt", "binary inverse", wn, err) ||
      !getd(a, "dmin", dmin, err, 0, HUGE_VAL) || !getb(a, "cum", cum, err) || !geti(a, "nsim", ns, err, 0) ||
      !geti(a, "seed", sd, err, -2147483647) || !getd(a, "level", lev, err, 0, 1)) {
    return false;
  }
  if (!(lev > 0 && lev < 1)) {
    err = "`level` must lie strictly between 0 and 1.";
    return false;
  }
  const int st = sn == "moran" ? 0 : (sn == "geary" ? 1 : 2);
  const bool inv = wn == "inverse";
  double xb = 0, m2 = 0, sx = 0, sxx = 0;
  int npos = 0;
  for (double e : v) {
    xb += e;
    if (e < 0 && st == 2) {
      err = "`v` must be from 0 for the Getis-Ord statistic.";
      return false;
    }
    if (e > 0) ++npos;
  }
  xb /= n;
  for (double e : v) {
    m2 += (e - xb) * (e - xb);
    sx += e;
    sxx += e * e;
  }
  if (st < 2 && !(m2 > 0)) {
    err = "`v` is constant: the statistic is undefined.";
    return false;
  }
  if (st == 2 && npos < 2) {
    err = "`v` must have at least two positive values for the Getis-Ord statistic.";
    return false;
  }
  const double npr = 0.5 * n * (n - 1.0);
  if (!cap(npr, kutil::maxcell, "the number of pairs of points", err)) return false;
  if (!cap(npr * (ns + 1.0), 4e10, "pairs times (nsim + 1)", err)) return false;
  std::vector<double> dd(static_cast<std::size_t>(npr));
  double dmax = 0;
  std::size_t q = 0;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j, ++q) {
      dd[q] = std::hypot(x[z(i)] - x[z(j)], y[z(i)] - y[z(j)]);
      dmax = std::max(dmax, dd[q]);
    }
  }
  if (br.empty()) {
    if (!has(a, "nb") || !geti(a, "nb", nb, err, 1)) return false;
    if (!(dmax > 0)) {
      err = "all points coincide: no distance band can be formed.";
      return false;
    }
    for (int k = 0; k <= nb; ++k) br.push_back(dmax * k / nb);
  } else {
    nb = static_cast<int>(br.size()) - 1;
    bool ok = nb >= 1 && br[0] >= 0;
    for (int k = 1; ok && k <= nb; ++k) ok = br[z(k)] > br[z(k - 1)];
    if (!ok) {
      err = "`breaks` must be at least two increasing distances from 0.";
      return false;
    }
  }
  // band of each pair: (b_k, b_k+1], the first band closed at b_0
  std::vector<int> bd(dd.size(), -1);
  std::vector<double> pw(dd.size(), 1.0), np(z(nb), 0.0), s0(z(nb), 0.0);
  for (q = 0; q < dd.size(); ++q) {
    const double d = dd[q];
    if (d < br[0] || d > br[z(nb)]) continue;
    int k = static_cast<int>(std::upper_bound(br.begin(), br.end(), d) - br.begin()) - 1;
    if (k > 0 && d == br[z(k)]) --k;
    if (k >= nb) k = nb - 1;
    if (inv) {
      const double e = std::max(d, dmin);
      if (!(e > 0)) {
        err = "two points coincide: inverse-distance weights need `dmin` > 0.";
        return false;
      }
      pw[q] = 1.0 / e;
    }
    bd[q] = k;
    np[z(k)] += 1;
    s0[z(k)] += 2 * pw[q];
  }
  if (cum) {
    for (int k = 1; k < nb; ++k) {
      np[z(k)] += np[z(k - 1)];
      s0[z(k)] += s0[z(k - 1)];
    }
  }
  const double pp = sx * sx - sxx;
  std::vector<double> s, ob(z(nb)), zv(z(nb), NaN), ex(z(nb));
  sums(st, v, xb, bd, pw, n, nb, cum, s);
  for (int k = 0; k < nb; ++k) {
    ob[z(k)] = stat(st, s[z(k)], s0[z(k)], n, m2, pp);
    ex[z(k)] = st == 0 ? -1.0 / (n - 1) : (st == 1 ? 1.0 : s0[z(k)] / (n * (n - 1.0)));
    if (!(s0[z(k)] > 0)) ex[z(k)] = NaN;
  }
  // z under randomisation from the global kernels on the band weights
  std::vector<int> rp(z(n + 1)), ci;
  std::vector<double> wv, wk(z(n)), o(10);
  for (int k = 0; k < nb; ++k) {
    if (!(s0[z(k)] > 0)) continue;
    ci.clear();
    wv.clear();
    for (int i = 0; i < n; ++i) {
      rp[z(i)] = static_cast<int>(ci.size());
      for (int j = 0; j < n; ++j) {
        if (j == i) continue;
        const int lo = std::min(i, j), hi = std::max(i, j);
        const std::size_t r = z(lo) * z(n) - z(lo) * z(lo + 1) / 2 + z(hi - lo - 1);
        if (bd[r] < 0 || (cum ? bd[r] > k : bd[r] != k)) continue;
        ci.push_back(j);
        wv.push_back(pw[r]);
      }
    }
    rp[z(n)] = static_cast<int>(ci.size());
    int rc;
    if (st == 0) {
      rc = clab_gmoran(v.data(), n, 1, rp.data(), ci.data(), wv.data(), 0, 0u, o.data());
      if (rc == CLAB_OK) zv[z(k)] = o[5];
    } else if (st == 1) {
      rc = clab_gearc(v.data(), n, rp.data(), ci.data(), wv.data(), 0, 0u, wk.data(), o.data());
      if (rc == CLAB_OK) zv[z(k)] = o[4];
    } else {
      rc = clab_gorg(v.data(), n, rp.data(), ci.data(), wv.data(), 0, 0u, wk.data(), o.data());
      if (rc == CLAB_OK) zv[z(k)] = o[3];
    }
  }
  // the envelope: nsim shuffles of v over the points
  std::vector<std::vector<double>> sim(z(nb));
  if (ns > 0) {
    rng r(sd);
    std::vector<int> pm;
    std::vector<double> vp(z(n));
    for (int b = 0; b < ns; ++b) {
      sp4::perm(r, n, pm);
      for (int i = 0; i < n; ++i) vp[z(i)] = v[z(pm[z(i)])];
      sums(st, vp, xb, bd, pw, n, nb, cum, s);
      for (int k = 0; k < nb; ++k) sim[z(k)].push_back(stat(st, s[z(k)], s0[z(k)], n, m2, pp));
    }
  }
  std::vector<double> lo(z(nb), NaN), hi(z(nb), NaN), mn(z(nb), NaN), mx(z(nb), NaN), pv(z(nb), NaN),
      blo(z(nb)), bhi(z(nb));
  for (int k = 0; k < nb; ++k) {
    blo[z(k)] = cum ? br[0] : br[z(k)];
    bhi[z(k)] = br[z(k + 1)];
    const std::vector<double> &e = sim[z(k)];
    if (e.empty() || std::isnan(ob[z(k)])) continue;
    lo[z(k)] = quant(e, (1 - lev) / 2);
    hi[z(k)] = quant(e, (1 + lev) / 2);
    mn[z(k)] = *std::min_element(e.begin(), e.end());
    mx[z(k)] = *std::max_element(e.begin(), e.end());
    int ge = 0, le = 0;
    for (double t : e) {
      ge += t >= ob[z(k)];
      le += t <= ob[z(k)];
    }
    pv[z(k)] = (1.0 + std::min(ge, le)) / (ns + 1.0);
  }
  Node t = list();
  t.add("lo", vec(blo));
  t.add("hi", vec(bhi));
  t.add("npair", vec(np));
  t.add("stat", vec(ob));
  t.add("e", vec(ex));
  t.add("z", vec(zv));
  t.add("envlo", vec(lo));
  t.add("envhi", vec(hi));
  t.add("min", vec(mn));
  t.add("max", vec(mx));
  t.add("pperm", vec(pv));
  out.add("tab", std::move(t));
  out.add("stat", str(sn));
  out.add("n", num(n));
  out.add("nsim", num(ns));
  out.add("level", num(lev));
  return true;
}

}  // namespace svk
