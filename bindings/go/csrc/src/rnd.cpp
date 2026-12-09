// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Randomisation lists (crimlab.h, rndalc()), and below the randomisation
// test of rndtst() (svk.h): simple randomisation, or
// permuted blocks whose sizes are drawn from a list, stratum by stratum
// (Rosenberger and Lachin 2016, ch. 3). One xorshift64* stream (kutil.h)
// for the whole list: a draw of an arm or of a block size, then a
// Fisher-Yates shuffle of the block. Work: O(n).
#include <algorithm>
#include <array>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <functional>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "svk.h"

extern "C" int clab_rndalc(int ns, const int *cnt, int k, const int *ratio, const int *blk, int nb,
                           unsigned int seed, int *arm, int *bno) CLAB_TRY {
  if (ns < 1 || k < 2 || nb < 0) return CLAB_EARG;
  long sr = 0;
  for (int a = 0; a < k; ++a) {
    if (ratio[a] < 1 || ratio[a] > 1000000) return CLAB_EARG;
    sr += ratio[a];
  }
  if (sr > 1000000) return CLAB_EARG;
  for (int b = 0; b < nb; ++b) {
    if (blk[b] < 1 || blk[b] % sr != 0) return CLAB_EARG;
  }
  double tot = 0;
  for (int s = 0; s < ns; ++s) {
    if (cnt[s] < 0) return CLAB_EARG;
    tot += cnt[s];
  }
  if (tot > INT_MAX) return CLAB_EARG;
  kutil::rng r(seed);
  std::vector<int> bk;
  int at = 0;
  for (int s = 0; s < ns; ++s) {
    int left = cnt[s], no = 0;
    while (left > 0) {
      if (kutil::stop(nb ? static_cast<double>(blk[0]) : 1.0)) return CLAB_EINTR;
      if (nb == 0) {
        // arm a with chance ratio[a] / sr
        int u = r.below(static_cast<int>(sr)), a = 0;
        while (u >= ratio[a]) u -= ratio[a++];
        arm[at] = a;
        bno[at] = 0;
        ++at;
        --left;
        continue;
      }
      const int sz = blk[r.below(nb)], m = static_cast<int>(sz / sr);
      bk.clear();
      for (int a = 0; a < k; ++a) bk.insert(bk.end(), static_cast<std::size_t>(ratio[a]) * m, a);
      for (int i = sz - 1; i > 0; --i) {
        const int j = r.below(i + 1);
        const int t = bk[static_cast<std::size_t>(i)];
        bk[static_cast<std::size_t>(i)] = bk[static_cast<std::size_t>(j)];
        bk[static_cast<std::size_t>(j)] = t;
      }
      ++no;
      for (int i = 0; i < sz && left > 0; ++i) {
        arm[at] = bk[static_cast<std::size_t>(i)];
        bno[at] = no;
        ++at;
        --left;
      }
    }
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

// The randomisation test of rndtst() (R/trl.R) for stat "diff" or "rank".
// R's sum() and colSums() add in long double; kutil::ksum gives that sum
// to within one rounding on every machine.
namespace {

double tsum(const std::vector<double> &x) {
  kutil::ksum s;
  for (double e : x) s.add(e);
  return s.val();
}

// The blocks: codes c from 1, sizes m, treated n1, the weights a, w0 of
// T(): a = w1 + w0, w1 = m_b / (N n1_b), w0 = m_b / (N n0_b), so that
// T(z, v) = sum(z a v) - sum(w0 v).
struct Tblk {
  std::vector<int> c;
  std::vector<double> m, n1, a, w0;
};

// T() of column j of the n-row 0/1 matrix z for the values v.
double tstat(const std::vector<char> &z, std::size_t j, const std::vector<double> &v, const Tblk &b) {
  const std::size_t n = v.size();
  std::vector<double> s(n), t(n);
  for (std::size_t i = 0; i < n; ++i) {
    s[i] = (z[j * n + i] ? 1.0 : 0.0) * (b.a[i] * v[i]);
    t[i] = b.w0[i] * v[i];
  }
  return tsum(s) - tsum(t);
}

std::vector<double> tstats(const std::vector<char> &z, std::size_t mt, const std::vector<double> &v, const Tblk &b) {
  std::vector<double> o(mt);
  for (std::size_t j = 0; j < mt; ++j) o[j] = tstat(z, j, v, b);
  return o;
}

// The aligned ranks: the midranks of v less its block's mean (the plain
// midranks with one block).
std::vector<double> trank(const std::vector<double> &v, const Tblk &b) {
  std::vector<double> e = v, r(v.size());
  if (b.m.size() > 1) {
    std::vector<double> mu(b.m.size());
    for (std::size_t k = 0; k < b.m.size(); ++k) {
      std::vector<double> s;
      for (std::size_t i = 0; i < v.size(); ++i) {
        if (b.c[i] == static_cast<int>(k) + 1) s.push_back(v[i]);
      }
      mu[k] = tsum(s) / b.m[k];
    }
    for (std::size_t i = 0; i < v.size(); ++i) e[i] = v[i] - mu[static_cast<std::size_t>(b.c[i] - 1)];
  }
  clab_midrk(e.data(), static_cast<int>(e.size()), r.data());
  return r;
}

double maxabs(const std::vector<double> &v) {
  double m = 0;
  for (double x : v) m = std::max(m, std::fabs(x));
  return m;
}

// The one-sided p-values (greater, less) of t0 among a (cc = 1: a drawn,
// the observed counted once more).
void tpval(const std::vector<double> &a, double t0, double vmax, double cc, double &pg, double &pl) {
  const double tol = 1e-9 * (std::fabs(t0) + vmax), m = static_cast<double>(a.size()) + cc;
  double kg = 0, kl = 0;
  for (double x : a) {
    kg += x >= t0 - tol;
    kl += x <= t0 + tol;
  }
  pg = (cc + kg) / m;
  pl = (cc + kl) / m;
}

// Every assignment that keeps each block's number of treated, block 1's
// choice varying fastest, each block's choices in the order of combn().
std::vector<char> tenum(const Tblk &b, std::size_t &mt) {
  const std::size_t n = b.c.size(), nb = b.m.size();
  std::vector<std::vector<std::size_t>> ix(nb);
  for (std::size_t i = 0; i < n; ++i) ix[static_cast<std::size_t>(b.c[i] - 1)].push_back(i);
  std::vector<std::vector<std::vector<std::size_t>>> cm(nb);
  for (std::size_t k = 0; k < nb; ++k) {
    const std::size_t mk = ix[k].size(), r = static_cast<std::size_t>(b.n1[k]);
    std::vector<std::size_t> s(r);
    for (std::size_t q = 0; q < r; ++q) s[q] = q;
    for (;;) {
      cm[k].push_back(s);
      std::size_t q = r;
      while (q > 0 && s[q - 1] == mk - r + q - 1) --q;
      if (q == 0) break;
      ++s[q - 1];
      for (std::size_t u = q; u < r; ++u) s[u] = s[u - 1] + 1;
    }
  }
  mt = 1;
  for (const auto &x : cm) mt *= x.size();
  std::vector<char> z(n * mt, 0);
  std::vector<std::size_t> at(nb, 0);
  for (std::size_t j = 0; j < mt; ++j) {
    for (std::size_t k = 0; k < nb; ++k) {
      for (std::size_t q : cm[k][at[k]]) z[j * n + ix[k][q]] = 1;
    }
    for (std::size_t k = 0; k < nb; ++k) {
      if (++at[k] < cm[k].size()) break;
      at[k] = 0;
    }
  }
  return z;
}

// np assignments drawn: in draw j, in each block, the units with the n1
// smallest of the uniforms j n to (j + 1) n - 1 of clab_unif() (ties by
// position).
std::vector<char> tdraw(const Tblk &b, std::size_t np, double seed) {
  const std::size_t n = b.c.size();
  std::vector<double> u(n * np);
  clab_unif(seed, static_cast<int>(n * np), u.data());
  std::vector<char> z(n * np, 0);
  std::vector<std::vector<std::size_t>> ix(b.m.size());
  for (std::size_t i = 0; i < n; ++i) ix[static_cast<std::size_t>(b.c[i] - 1)].push_back(i);
  for (std::size_t j = 0; j < np; ++j) {
    for (std::size_t k = 0; k < ix.size(); ++k) {
      std::vector<std::size_t> o = ix[k];
      std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return u[j * n + x] < u[j * n + y]; });
      for (std::size_t q = 0; q < static_cast<std::size_t>(b.n1[k]); ++q) z[j * n + o[q]] = 1;
    }
  }
  return z;
}

// Where ok() turns from false to true between a and b, by 60 bisections;
// out when it does not.
template <class F>
double tbis(F ok, double a, double b, double out) {
  if (ok(a) || !ok(b)) return out;
  for (int i = 0; i < 60; ++i) {
    const double m = (a + b) / 2;
    if (ok(m))
      b = m;
    else
      a = m;
  }
  return (a + b) / 2;
}

}  // namespace

namespace svk {

// rndtst() with stat "diff" or "rank": y, tr (0 or 1), cd (block codes
// from 1), exact (every assignment) or nperm drawn from seed.
bool k_rndtk(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, tr, cd;
  std::string st, al;
  double level = 0, np = 0, seed = 0;
  bool exact = false;
  if (!getv(a, "y", y, err) || !getv(a, "tr", tr, err) || !getv(a, "cd", cd, err) ||
      !getch(a, "stat", {"diff", "rank"}, st, err) || !getch(a, "alt", {"two.sided", "greater", "less", "abs"}, al, err) ||
      !getd(a, "level", level, err, 0, 1) || !getd(a, "nperm", np, err, 1, 1e6) || !getb(a, "exact", exact, err) ||
      (!exact && !getd(a, "seed", seed, err, 0, 2147483647.0))) {
    return false;
  }
  const std::size_t n = y.size();
  if (tr.size() != n || cd.size() != n) {
    err = "`tr` and `cd` must have one value per value of `y`.";
    return false;
  }
  Tblk b;
  for (double x : cd) {
    const std::size_t k = static_cast<std::size_t>(x);
    if (!(x >= 1 && x == std::floor(x) && x <= static_cast<double>(n))) {
      err = "`cd` must hold block codes from 1.";
      return false;
    }
    if (b.m.size() < k) b.m.resize(k, 0), b.n1.resize(k, 0);
    b.c.push_back(static_cast<int>(k));
  }
  for (std::size_t i = 0; i < n; ++i) {
    b.m[static_cast<std::size_t>(b.c[i] - 1)] += 1;
    b.n1[static_cast<std::size_t>(b.c[i] - 1)] += tr[i];
  }
  const double dn = static_cast<double>(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = static_cast<std::size_t>(b.c[i] - 1);
    b.w0.push_back(b.m[k] / (dn * (b.m[k] - b.n1[k])));
    b.a.push_back(b.m[k] / (dn * b.n1[k]) + b.w0.back());
  }
  std::size_t mt = static_cast<std::size_t>(np);
  const std::vector<char> z = exact ? tenum(b, mt) : tdraw(b, mt, seed);
  std::vector<char> obs(n);
  for (std::size_t i = 0; i < n; ++i) obs[i] = tr[i] == 1;
  const std::vector<double> v = st == "diff" ? y : trank(y, b), d = tstats(z, mt, v, b);
  const double t0 = tstat(obs, 0, v, b), cc = exact ? 0 : 1;
  double pg = 0, pl = 0, p = 0;
  tpval(d, t0, maxabs(v), cc, pg, pl);
  if (al == "abs") {
    const double tol = 1e-9 * (std::fabs(t0) + maxabs(v));
    double k = 0;
    for (double x : d) k += std::fabs(x) >= std::fabs(t0) - tol;
    p = (cc + k) / (static_cast<double>(d.size()) + cc);
    al = "two.sided";  // the interval of "abs" is the two-sided one
  } else {
    p = al == "greater" ? pg : (al == "less" ? pl : std::min(1.0, 2 * std::min(pg, pl)));
  }
  const double an = al == "two.sided" ? (1 - level) / 2 : 1 - level, inf = HUGE_VAL;
  double lo = 0, hi = 0;
  if (st == "diff") {
    // the ends are order statistics of (a - t0) / (b - 1) over the
    // assignments other than the observed one
    const std::vector<double> bb = tstats(z, mt, tr, b);
    std::vector<double> e;
    double ns = 0;
    for (std::size_t j = 0; j < mt; ++j) {
      bool same = true;
      for (std::size_t i = 0; i < n && same; ++i) same = (z[j * n + i] != 0) == (obs[i] != 0);
      if (same)
        ns += 1;
      else
        e.push_back((d[j] - t0) / (bb[j] - 1));
    }
    std::sort(e.begin(), e.end());
    const double jj = std::floor(an * (static_cast<double>(mt) + cc) - cc - ns) + 1;
    lo = jj <= 0 ? -inf : e[static_cast<std::size_t>(jj) - 1];
    hi = jj <= 0 ? inf : e[e.size() - static_cast<std::size_t>(jj)];
  } else {
    // the aligned-rank statistic, by bisection
    const double r = *std::max_element(y.begin(), y.end()) - *std::min_element(y.begin(), y.end());
    const double h = 2 * (r > 0 ? r : 1);
    auto pk = [&](double dd, bool up) {
      std::vector<double> w(n);
      for (std::size_t i = 0; i < n; ++i) w[i] = y[i] - dd * tr[i];
      const std::vector<double> vv = trank(w, b);
      double g = 0, l = 0;
      tpval(tstats(z, mt, vv, b), tstat(obs, 0, vv, b), maxabs(vv), cc, g, l);
      return up ? g : l;
    };
    if (al != "less") lo = tbis([&](double x) { return pk(x, true) > an; }, -h, h, -inf);
    if (al != "greater") hi = tbis([&](double x) { return pk(x, false) <= an; }, -h, h, inf);
  }
  if (al == "less") lo = -inf;
  if (al == "greater") hi = inf;
  out.add("est", num(tstat(obs, 0, y, b)));
  out.add("stat", num(t0));
  out.add("p", num(p));
  out.add("lo", num(lo));
  out.add("hi", num(hi));
  out.add("nassign", ivec({static_cast<double>(mt)}));
  out.add("dist", vec(d));
  return true;
}

// ratetc(): AUTOC, Qini and the TOC at the shares q from the effect
// scores g and the priorities s, tied priorities sharing the mean of
// their scores; sums, cumulative sums and means as R takes them.
std::vector<double> pqrate(const std::vector<double> &g0, const std::vector<double> &s0,
                           const std::vector<double> &q) {
  const std::size_t n = g0.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return s0[a] > s0[b]; });
  std::vector<double> g(n), s(n);
  for (std::size_t i = 0; i < n; ++i) {
    g[i] = g0[o[i]];
    s[i] = s0[o[i]];
  }
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    double t = 0;
    while (j < n && s[j] == s[i]) t += g[j++];
    const double mg = t / static_cast<double>(j - i);
    for (std::size_t k = i; k < j; ++k) g[k] = mg;
    i = j;
  }
  std::vector<double> cs(n), toc(n);
  long double run = 0;
  for (std::size_t i = 0; i < n; ++i) {
    run += g[i];
    cs[i] = static_cast<double>(run);
  }
  const double dn = static_cast<double>(n), ate = cs[n - 1] / dn;
  for (std::size_t i = 0; i < n; ++i) toc[i] = cs[i] / static_cast<double>(i + 1) - ate;
  long double m = 0, w = 0;
  for (double v : toc) m += v;
  m /= dn;
  if (std::isfinite(static_cast<double>(m))) {
    long double t = 0;
    for (double v : toc) t += v - m;
    m += t / dn;
  }
  for (std::size_t i = 0; i < n; ++i) w += static_cast<long double>(static_cast<double>(i + 1) / dn) * toc[i];
  std::vector<double> e{static_cast<double>(m), static_cast<double>(w) / dn};
  for (double x : q) {
    const double nq = x * dn, k = std::floor(nq + 1e-9);
    const std::size_t ik = static_cast<std::size_t>(k);
    const double num = (ik == 0 ? 0 : cs[ik - 1]) + (nq - k) * g[std::min(ik + 1, n) - 1];
    e.push_back(num / nq - ate);
  }
  return e;
}

// The estimates, the standard deviations over nboot half samples drawn by
// sample.int(n, n %/% 2) from seed (NA without), and the mean of g.
bool k_pqrate(const Node &a, Node &out, std::string &err) {
  std::vector<double> g, s, q;
  double nb = 0, seed = 0;
  if (!getv(a, "g", g, err) || !getv(a, "s", s, err) || !getv(a, "q", q, err) ||
      !getd(a, "nboot", nb, err, 0, HUGE_VAL) || !getd(a, "seed", seed, err, -2147483647.0, 9007199254740991.0)) {
    return false;
  }
  const std::size_t n = g.size();
  if (n < 4 || s.size() != n) {
    err = "`g` and `pri` must have one value per row, at least four.";
    return false;
  }
  const std::vector<double> e = pqrate(g, s, q);
  const std::size_t ne = e.size();
  std::vector<double> se(ne, std::numeric_limits<double>::quiet_NaN());
  if (nb > 1) {
    const std::size_t B = static_cast<std::size_t>(nb), h = n / 2;
    std::vector<double> b(ne * B), gh(h), sh(h), x(n);
    rng r = rng::big(seed);
    for (std::size_t k = 0; k < B; ++k) {
      if (kutil::stop(static_cast<double>(n))) {
        err.clear();
        return false;
      }
      for (std::size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i);
      double left = static_cast<double>(n);
      for (std::size_t i = 0; i < h; ++i) {
        const std::size_t j = static_cast<std::size_t>(r.index(left));
        const std::size_t u = static_cast<std::size_t>(x[j]);
        gh[i] = g[u];
        sh[i] = s[u];
        left -= 1;
        x[j] = x[static_cast<std::size_t>(left)];
      }
      const std::vector<double> eb = pqrate(gh, sh, q);
      std::copy(eb.begin(), eb.end(), b.begin() + static_cast<std::ptrdiff_t>(k * ne));
    }
    // sd() of each row over the replicates: cov.c's two-pass mean and sum
    // of squares in long double
    const long double db = static_cast<long double>(B);
    for (std::size_t i = 0; i < ne; ++i) {
      long double m = 0;
      for (std::size_t k = 0; k < B; ++k) m += b[k * ne + i];
      m /= db;
      if (std::isfinite(static_cast<double>(m))) {
        long double t = 0;
        for (std::size_t k = 0; k < B; ++k) t += b[k * ne + i] - m;
        m += t / db;
      }
      const double xm = static_cast<double>(m);
      long double ss = 0;
      for (std::size_t k = 0; k < B; ++k) ss += static_cast<long double>(b[k * ne + i] - xm) * (b[k * ne + i] - xm);
      se[i] = std::sqrt(static_cast<double>(ss / (db - 1)));
    }
  }
  long double m = 0;
  for (double v : g) m += v;
  m /= static_cast<long double>(n);
  if (std::isfinite(static_cast<double>(m))) {
    long double t = 0;
    for (double v : g) t += v - m;
    m += t / static_cast<long double>(n);
  }
  out.add("est", vec(e));
  out.add("se", vec(se));
  out.add("ate", num(static_cast<double>(m)));
  return true;
}

// --- roemer() --------------------------------------------------------------

namespace rmr {

// R's NA_real_ (a NaN whose low word is 1954)
double rna() {
  const std::uint64_t b = 0x7FF00000000007A2ULL;
  double x;
  std::memcpy(&x, &b, sizeof x);
  return x;
}
bool isna(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return std::isnan(x) && (b & 0xFFFFFFFFULL) == 1954;
}

// The weighted quantiles of v at p: the first value in order whose share
// of the weight (cumsum() over sum(), as R's) reaches p - 1e-12; NA past.
std::vector<double> wq(const std::vector<double> &v, const std::vector<double> &w, const std::vector<double> &p) {
  const std::size_t n = v.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
  long double t = 0;
  for (double x : w) t += x;
  const double tw = static_cast<double>(t);
  std::vector<double> cw(n);
  long double c = 0;
  for (std::size_t i = 0; i < n; ++i) {
    c += w[o[i]];
    cw[i] = static_cast<double>(c) / tw;
  }
  std::vector<double> q(p.size(), rna());
  for (std::size_t k = 0; k < p.size(); ++k) {
    for (std::size_t i = 0; i < n; ++i) {
      if (cw[i] >= p[k] - 1e-12) {
        q[k] = v[o[i]];
        break;
      }
    }
  }
  return q;
}

// .rmq(): the quantiles of y per type (L types, codes t from 1), or the
// mean outcome at the type's quantiles of effort e; np by L.
std::vector<double> rmq(const std::vector<double> &y, const std::vector<double> &t, const std::vector<double> &e,
                        const std::vector<double> &w, const std::vector<std::size_t> &ix, int L,
                        const std::vector<double> &p) {
  const std::size_t np = p.size();
  std::vector<double> q(np * static_cast<std::size_t>(L));
  for (int l = 1; l <= L; ++l) {
    std::vector<double> yl, el, wl;
    for (std::size_t i : ix) {
      if (t[i] != l) continue;
      yl.push_back(y[i]);
      wl.push_back(w[i]);
      if (!e.empty()) el.push_back(e[i]);
    }
    std::vector<double> r;
    if (e.empty()) {
      r = wq(yl, wl, p);
    } else {
      r = wq(el, wl, p);
      for (double &z : r) {
        if (std::isnan(z)) continue;
        long double sy = 0, sw = 0;
        for (std::size_t i = 0; i < el.size(); ++i) {
          if (el[i] != z) continue;
          sy += static_cast<long double>(wl[i]) * yl[i];
          sw += wl[i];
        }
        z = static_cast<double>(sy) / static_cast<double>(sw);
      }
    }
    std::copy(r.begin(), r.end(), q.begin() + static_cast<std::ptrdiff_t>((l - 1) * np));
  }
  return q;
}

// max() and min() as R's: NA when any is NA, else NaN when any is NaN
double rext(const double *x, std::size_t n, std::size_t step, bool mx) {
  double r = mx ? -HUGE_VAL : HUGE_VAL;
  bool nan = false;
  for (std::size_t i = 0; i < n; ++i) {
    const double v = x[i * step];
    if (isna(v)) return v;
    if (std::isnan(v)) {
      nan = true;
      continue;
    }
    r = mx ? std::fmax(r, v) : std::fmin(r, v);
  }
  return nan ? std::numeric_limits<double>::quiet_NaN() : r;
}

double rmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double v : x) s += v;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double u = 0;
    for (double v : x) u += v - s;
    s += u / n;
  }
  return static_cast<double>(s);
}

// .rmsum(): the range and the least of each row of q, and their means
void rmsum(const std::vector<double> &q, std::size_t np, int L, std::vector<double> &rg, std::vector<double> &lw,
           double &iop, double &val) {
  rg.assign(np, 0);
  lw.assign(np, 0);
  for (std::size_t k = 0; k < np; ++k) {
    rg[k] = rext(&q[k], static_cast<std::size_t>(L), np, true) - rext(&q[k], static_cast<std::size_t>(L), np, false);
    lw[k] = rext(&q[k], static_cast<std::size_t>(L), np, false);
  }
  iop = rmean(rg);
  val = rmean(lw);
}

}  // namespace rmr

// roemer(): the quantiles per type, their spread and least, and with nboot
// the replicates (iop, value) of rows drawn with replacement within each
// type, from seed or from the session's state st (626 integers), the
// state reached returned as st.
bool k_roemer(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, t, e, w, p, st;
  double L = 0, nb = 0, seed = 0;
  if (!getv(a, "y", y, err) || !getv(a, "t", t, err) || !getv(a, "e", e, err, false, true) ||
      !getv(a, "w", w, err) || !getv(a, "probs", p, err) || !getd(a, "L", L, err, 1, 1e9) ||
      !getd(a, "nboot", nb, err, 0, 1e9) || !getv(a, "st", st, err, false, true) ||
      (st.empty() && has(a, "seed") && !getd(a, "seed", seed, err, -2147483647.0, 9007199254740991.0))) {
    return false;
  }
  const std::size_t n = y.size(), np = p.size();
  const int nl = static_cast<int>(L);
  std::vector<std::size_t> all(n);
  for (std::size_t i = 0; i < n; ++i) all[i] = i;
  const std::vector<double> q = rmr::rmq(y, t, e, w, all, nl, p);
  std::vector<double> rg, lw;
  double iop = 0, val = 0;
  rmr::rmsum(q, np, nl, rg, lw, iop, val);
  out.add("q", mnode([&] {
    Mat m(static_cast<int>(np), nl);
    m.v = q;
    return m;
  }()));
  out.add("range", vec(rg));
  out.add("low", vec(lw));
  out.add("iop", num(iop));
  out.add("value", num(val));
  if (nb > 0) {
    rng g = st.size() == 626 ? rng(0) : rng::big(seed);
    if (st.size() == 626) {
      g.mti = static_cast<int>(st[1]);
      for (int j = 0; j < 624; ++j) {
        g.mt[j] = static_cast<std::uint32_t>(static_cast<std::int32_t>(st[static_cast<std::size_t>(j) + 2]));
      }
    }
    std::vector<std::vector<std::size_t>> ix(static_cast<std::size_t>(nl));
    for (std::size_t i = 0; i < n; ++i) ix[static_cast<std::size_t>(t[i]) - 1].push_back(i);
    const std::size_t B = static_cast<std::size_t>(nb);
    Mat R(static_cast<int>(B), 2);
    std::vector<std::size_t> i2;
    for (std::size_t r = 0; r < B; ++r) {
      if (kutil::stop(static_cast<double>(n))) {
        err.clear();
        return false;
      }
      i2.clear();
      for (const auto &v : ix) {
        for (std::size_t k = 0; k < v.size(); ++k) {
          i2.push_back(v[static_cast<std::size_t>(g.index(static_cast<double>(v.size())))]);
        }
      }
      const std::vector<double> qb = rmr::rmq(y, t, e, w, i2, nl, p);
      double a1 = 0, a2 = 0;
      rmr::rmsum(qb, np, nl, rg, lw, a1, a2);
      R(static_cast<int>(r), 0) = a1;
      R(static_cast<int>(r), 1) = a2;
    }
    out.add("rep", mnode(R));
    if (st.size() == 626) {
      st[1] = g.mti;
      for (int j = 0; j < 624; ++j) st[static_cast<std::size_t>(j) + 2] = static_cast<std::int32_t>(g.mt[j]);
      out.add("st", ivec(st));
    }
  }
  return true;
}

namespace rkc {

// .rkwil(): the Wilson interval of x successes in m trials, NaN for m 0.
void wil(double x, double m, double z, double &lo, double &hi) {
  if (m == 0) {
    lo = hi = kutil::nan();
    return;
  }
  // kutil::wilson(): exactly 0 at x = 0 and 1 at x = m on every platform
  kutil::wilson(x, m, z, &lo, &hi);
}

// .rkpct(): the a and 1 - a quantiles (type 7) of the finite values of
// row r of the nr-row matrix m of nc columns.
void pct(const double *m, std::size_t nr, std::size_t nc, std::size_t r, double a, double &lo, double &hi) {
  std::vector<double> v;
  for (std::size_t j = 0; j < nc; ++j) {
    const double x = m[r + nr * j];
    if (std::isfinite(x)) v.push_back(x);
  }
  if (v.empty()) {
    lo = hi = kutil::nan();
    return;
  }
  lo = quant(v, a);
  hi = quant(v, 1 - a);
}

// .rkstat(): the statistics of the k x k table n (actual by forecast)
// under the loss l, pa[i] < pb[i] the pairs of classes.
std::vector<double> stat(const double *n, const std::vector<double> &l, std::size_t k, const std::vector<std::size_t> &pa,
                         const std::vector<std::size_t> &pb) {
  std::vector<double> rs(k, 0.0), cs(k, 0.0), d(k);
  double tot = 0, sd = 0;
  for (std::size_t j = 0; j < k; ++j) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t i = 0; i < k; ++i) {
      rs[i] += n[i + k * j];
      cs[j] += n[i + k * j];
      tot += n[i + k * j];
    }
    d[j] = n[j + k * j];
    sd += d[j];
  }
  long double s = 0;
  for (std::size_t q = 0; q < k * k; ++q) s += static_cast<long double>(n[q]) * l[q];
  const double ls = static_cast<double>(s) / tot;
  double lk = 0;
  for (std::size_t j = 0; j < k; ++j) {
    long double c = 0;
    for (std::size_t i = 0; i < k; ++i) c += static_cast<long double>(rs[i]) * l[i + k * j];
    lk = j == 0 ? static_cast<double>(c) : std::min(lk, static_cast<double>(c));
  }
  lk /= tot;
  std::vector<double> v;
  for (std::size_t i = 0; i < k; ++i) v.push_back(rs[i] / tot);
  for (std::size_t i = 0; i < k; ++i) v.push_back(cs[i] / tot);
  for (std::size_t i = 0; i < k; ++i) v.push_back(d[i] / rs[i]);
  for (std::size_t i = 0; i < k; ++i) v.push_back(d[i] / cs[i]);
  for (std::size_t i = 0; i < k; ++i) v.push_back(1 - (1 - d[i] / cs[i]) / (1 - rs[i] / tot));
  for (std::size_t q = 0; q < pa.size(); ++q) {
    const double ab = n[pa[q] + k * pb[q]], ba = n[pb[q] + k * pa[q]];
    v.push_back(ab / (ab + ba));
  }
  v.push_back(sd / tot);
  v.push_back(ls);
  v.push_back(lk);
  v.push_back(1 - ls / lk);
  return v;
}

// rmultinom(1, size, p) as R draws it (p already summing to 1).
void rmult(rng &g, double size, const std::vector<double> &p, std::vector<double> &out) {
  const std::size_t K = p.size();
  long double tot = 0;
  for (std::size_t q = 0; q < K; ++q) {
    tot += p[q];
    out[q] = 0;
  }
  double n = size;
  if (n == 0) return;
  for (std::size_t q = 0; q + 1 < K; ++q) {
    if (p[q] != 0) {
      const double pp = static_cast<double>(p[q] / tot);
      out[q] = pp < 1 ? static_cast<double>(static_cast<int>(g.binom(n, pp))) : n;
      n -= out[q];
    } else {
      out[q] = 0;
    }
    if (n <= 0) return;
    tot -= p[q];
  }
  out[K - 1] = n;
}

}  // namespace rkc

// cnftab(): the G tables tab (k x k each, column-major, one after
// another) of the classes lev in the groups glev under the loss l, with
// Wilson intervals (normal quantile z), or with nboot multinomial
// bootstrap draws from R's stream st (or the seed) and their percentile
// intervals; the differences from group b.
bool k_cnftab(const Node &a, Node &out, std::string &err) {
  std::vector<double> tab, l, st;
  double kd = 0, z = 0, bd = 0, nb = 0, seed = 0;
  if (!getv(a, "tab", tab, err) || !getd(a, "k", kd, err, 1, 1e6) || !getv(a, "l", l, err) ||
      !getd(a, "z", z, err, 0, std::numeric_limits<double>::infinity()) || !getd(a, "b", bd, err, 1, 1e9) || !getd(a, "nboot", nb, err, 0, 1e6) ||
      !getv(a, "st", st, err, false, true) ||
      (st.empty() && has(a, "seed") && !getd(a, "seed", seed, err, -2147483647.0, 9007199254740991.0))) {
    return false;
  }
  const Node *nlev = a.at("lev"), *ngl = a.at("glev");
  const std::size_t k = static_cast<std::size_t>(kd), kk = k * k, G = tab.size() / kk;
  if (!nlev || !ngl || nlev->k != Node::STR || ngl->k != Node::STR || nlev->s.size() != k ||
      ngl->s.size() != G || tab.size() != G * kk || l.size() != kk || bd > static_cast<double>(G)) {
    err = "the tables, the loss and the labels must agree in size.";
    return false;
  }
  const std::vector<std::string> &lev = nlev->s, &glev = ngl->s;
  const std::size_t b = static_cast<std::size_t>(bd) - 1, B = static_cast<std::size_t>(nb);
  std::vector<std::size_t> pa, pb;
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k - i));
    for (std::size_t j = i + 1; j < k; ++j) {
      pa.push_back(i);
      pb.push_back(j);
    }
  }
  const std::size_t np = pa.size(), L = 5 * k + np + 4;
  std::vector<std::vector<double>> S(G), bt(G);
  for (std::size_t g = 0; g < G; ++g) S[g] = rkc::stat(&tab[g * kk], l, k, pa, pb);
  const double na = kutil::nan(), al = pnorm(-z);
  if (B > 0) {
    rng r = st.size() == 626 ? rng(0) : rng::big(seed);
    if (st.size() == 626) {
      r.mti = static_cast<int>(st[1]);
      for (int j = 0; j < 624; ++j) {
        r.mt[j] = static_cast<std::uint32_t>(static_cast<std::int32_t>(st[static_cast<std::size_t>(j) + 2]));
      }
    }
    std::vector<double> p(kk), dr(kk);
    for (std::size_t g = 0; g < G; ++g) {
      const double *t = &tab[g * kk];
      double tot = 0;
      for (std::size_t q = 0; q < kk; ++q) tot += t[q];
      for (std::size_t q = 0; q < kk; ++q) p[q] = t[q] / tot;
      bt[g].resize(L * B);
      for (std::size_t q = 0; q < B; ++q) {
        if (kutil::stop(static_cast<double>(kk))) {
          err.clear();
          return false;
        }
        rkc::rmult(r, tot, p, dr);
        const std::vector<double> v = rkc::stat(dr.data(), l, k, pa, pb);
        std::copy(v.begin(), v.end(), bt[g].begin() + static_cast<std::ptrdiff_t>(q * L));
      }
    }
    if (st.size() == 626) {
      st[1] = r.mti;
      for (int j = 0; j < 624; ++j) st[static_cast<std::size_t>(j) + 2] = static_cast<std::int32_t>(r.mt[j]);
      out.add("st", ivec(st));
    }
  }
  // the counts of group g: rows, columns, diagonal, total
  auto cnt = [&](std::size_t g, std::vector<double> &rs, std::vector<double> &cs, std::vector<double> &d,
                 double &tot) {
    const double *t = &tab[g * kk];
    rs.assign(k, 0.0);
    cs.assign(k, 0.0);
    d.assign(k, 0.0);
    tot = 0;
    for (std::size_t j = 0; j < k; ++j) {
      kutil::intr(static_cast<double>(k));
      for (std::size_t i = 0; i < k; ++i) {
        rs[i] += t[i + k * j];
        cs[j] += t[i + k * j];
        tot += t[i + k * j];
      }
      d[j] = t[j + k * j];
    }
  };
  std::vector<std::string> cg, cc, pg, sa, sb, sg;
  const char *const cn[] = {"base", "use", "cacc", "facc", "skill"};
  std::vector<double> cv[5][3], cnn, cnf, cerr, ferr, fpt, pab, pba, prat, plo, phi, sn;
  std::vector<double> sv[12];
  std::vector<double> rs, cs, d;
  double tot = 0;
  for (std::size_t g = 0; g < G; ++g) {
    cnt(g, rs, cs, d, tot);
    const std::vector<double> &s = S[g];
    std::vector<double> lo(L, na), hi(L, na);
    if (B > 0) {
      for (std::size_t q = 0; q < L; ++q) rkc::pct(bt[g].data(), L, B, q, al, lo[q], hi[q]);
    } else {
      double sd = 0;
      for (std::size_t i = 0; i < k; ++i) {
        rkc::wil(rs[i], tot, z, lo[i], hi[i]);
        rkc::wil(cs[i], tot, z, lo[k + i], hi[k + i]);
        rkc::wil(d[i], rs[i], z, lo[2 * k + i], hi[2 * k + i]);
        rkc::wil(d[i], cs[i], z, lo[3 * k + i], hi[3 * k + i]);
        sd += d[i];
      }
      for (std::size_t q = 0; q < np; ++q) {
        const double ab = tab[g * kk + pa[q] + k * pb[q]], ba = tab[g * kk + pb[q] + k * pa[q]];
        rkc::wil(ab, ab + ba, z, lo[5 * k + q], hi[5 * k + q]);
      }
      rkc::wil(sd, tot, z, lo[5 * k + np], hi[5 * k + np]);
    }
    for (std::size_t i = 0; i < k; ++i) {
      cg.push_back(glev[g]);
      cc.push_back(lev[i]);
      cnn.push_back(rs[i]);
      cnf.push_back(cs[i]);
      for (std::size_t c = 0; c < 5; ++c) {
        cv[c][0].push_back(s[c * k + i]);
        cv[c][1].push_back(lo[c * k + i]);
        cv[c][2].push_back(hi[c * k + i]);
      }
      cerr.push_back(1 - s[2 * k + i]);
      ferr.push_back(1 - s[3 * k + i]);
      fpt.push_back((cs[i] - d[i]) / d[i]);
    }
    for (std::size_t q = 0; q < np; ++q) {
      const double ab = tab[g * kk + pa[q] + k * pb[q]], ba = tab[g * kk + pb[q] + k * pa[q]];
      const std::size_t j = 5 * k + q;
      pg.push_back(glev[g]);
      sa.push_back(lev[pa[q]]);
      sb.push_back(lev[pb[q]]);
      pab.push_back(ab);
      pba.push_back(ba);
      prat.push_back(ab / ba);
      plo.push_back(lo[j] / (1 - lo[j]));
      phi.push_back(hi[j] / (1 - hi[j]));
    }
    const std::size_t e = 5 * k + np;
    const double row[12] = {s[e], lo[e], hi[e], 1 - s[e], s[e + 1], lo[e + 1], hi[e + 1], s[e + 2],
                            s[e + 3], lo[e + 3], hi[e + 3], 0};
    sg.push_back(glev[g]);
    sn.push_back(tot);
    for (std::size_t c = 0; c < 11; ++c) sv[c].push_back(row[c]);
  }
  Node cl = list();
  cl.add("group", strs(cg));
  cl.add("class", strs(cc));
  cl.add("n", vec(cnn));
  cl.add("nf", vec(cnf));
  for (std::size_t c = 0; c < 5; ++c) {
    if (c == 4) {
      cl.add("cerr", vec(cerr));
      cl.add("ferr", vec(ferr));
      cl.add("fpt", vec(fpt));
    }
    const std::string nm = cn[c];
    cl.add(nm.c_str(), vec(cv[c][0]));
    cl.add((nm + "lo").c_str(), vec(cv[c][1]));
    cl.add((nm + "hi").c_str(), vec(cv[c][2]));
  }
  cl.df = true;
  out.add("cls", cl);
  Node pr = list();
  pr.add("group", strs(pg));
  pr.add("a", strs(sa));
  pr.add("b", strs(sb));
  pr.add("nab", ivec(pab));
  pr.add("nba", ivec(pba));
  pr.add("ratio", vec(prat));
  pr.add("lo", vec(plo));
  pr.add("hi", vec(phi));
  pr.df = true;
  out.add("pair", pr);
  Node sm = list();
  sm.add("group", strs(sg));
  sm.add("n", ivec(sn));
  const char *const sk[] = {"acc", "acclo", "acchi", "err", "loss", "losslo", "losshi", "lossk", "skill", "skilllo",
                            "skillhi"};
  for (std::size_t c = 0; c < 11; ++c) sm.add(sk[c], vec(sv[c]));
  sm.df = true;
  out.add("sum", sm);
  if (G < 2) return true;
  // .rkdif(): each group less group b in base, use, cacc and facc
  std::vector<double> rb, cb, db, tb;
  double t0 = 0;
  cnt(b, rb, cb, db, t0);
  std::vector<std::string> dg, ds, dc;
  std::vector<double> de, dlo, dhi;
  const char *const dn[] = {"base", "use", "cacc", "facc"};
  std::vector<double> x(4 * k), m(4 * k), x0(4 * k), m0(4 * k), df(B);
  for (std::size_t i = 0; i < k; ++i) {
    x0[i] = rb[i];
    x0[k + i] = cb[i];
    x0[2 * k + i] = db[i];
    x0[3 * k + i] = db[i];
    m0[i] = m0[k + i] = t0;
    m0[2 * k + i] = rb[i];
    m0[3 * k + i] = cb[i];
  }
  for (std::size_t g = 0; g < G; ++g) {
    if (g == b) continue;
    cnt(g, rs, cs, d, tot);
    for (std::size_t i = 0; i < k; ++i) {
      x[i] = rs[i];
      x[k + i] = cs[i];
      x[2 * k + i] = d[i];
      x[3 * k + i] = d[i];
      m[i] = m[k + i] = tot;
      m[2 * k + i] = rs[i];
      m[3 * k + i] = cs[i];
    }
    for (std::size_t q = 0; q < 4 * k; ++q) {
      double lo = 0, hi = 0;
      if (B > 0) {
        for (std::size_t r = 0; r < B; ++r) df[r] = bt[g][q + L * r] - bt[b][q + L * r];
        rkc::pct(df.data(), 1, B, 0, al, lo, hi);
      } else {
        double a1 = 0, h1 = 0, a2 = 0, h2 = 0;
        rkc::wil(x[q], m[q], z, a1, h1);
        rkc::wil(x0[q], m0[q], z, a2, h2);
        const double p1 = x[q] / m[q], p2 = x0[q] / m0[q], dd = p1 - p2;
        lo = dd - std::sqrt((p1 - a1) * (p1 - a1) + (h2 - p2) * (h2 - p2));
        hi = dd + std::sqrt((h1 - p1) * (h1 - p1) + (p2 - a2) * (p2 - a2));
      }
      dg.push_back(glev[g]);
      ds.push_back(dn[q / k]);
      dc.push_back(lev[q % k]);
      de.push_back(x[q] / m[q] - x0[q] / m0[q]);
      dlo.push_back(lo);
      dhi.push_back(hi);
    }
  }
  Node dif = list();
  dif.add("group", strs(dg));
  dif.add("stat", strs(ds));
  dif.add("class", strs(dc));
  dif.add("est", vec(de));
  dif.add("lo", vec(dlo));
  dif.add("hi", vec(dhi));
  dif.df = true;
  out.add("dif", dif);
  return true;
}

// .rkpct(): the percentile interval (normal quantile z) of the finite
// values of each row of the matrix m.
bool k_rkpct(const Node &a, Node &out, std::string &err) {
  double z = 0;
  const Node *nm = a.at("m");
  if (!getd(a, "z", z, err, 0, std::numeric_limits<double>::infinity())) return false;
  if (!nm || nm->k != Node::NUM || nm->dim.size() != 2) {
    err = "`m` must be a numeric matrix.";
    return false;
  }
  const std::size_t nr = static_cast<std::size_t>(nm->dim[0]), nc = static_cast<std::size_t>(nm->dim[1]);
  const double al = pnorm(-z);
  Mat r(static_cast<int>(nr), 2);
  for (std::size_t i = 0; i < nr; ++i) {
    rkc::pct(nm->d.data(), nr, nc, i, al, r(static_cast<int>(i), 0), r(static_cast<int>(i), 1));
  }
  out.add("r", mnode(r));
  return true;
}

namespace rkc {

// .rkpath(): the counts left above each cut c(-Inf, u) of the m distinct
// scores (j the 1-based place of each case's score among them) with the
// weights w (1 each when empty); can: a cut that some case sits on.
struct Path {
  std::vector<double> tp, fp, tn, fn;
  std::vector<bool> can;
};
Path path(const std::vector<std::size_t> &j, std::size_t m, const std::vector<double> &y, const std::vector<double> &w) {
  std::vector<double> pos(m, 0.0), neg(m, 0.0);
  for (std::size_t i = 0; i < j.size(); ++i) {
    const double wi = w.empty() ? 1.0 : w[i];
    (y[i] == 1 ? pos : neg)[j[i] - 1] += wi;
  }
  double sp = 0, sn = 0;
  for (std::size_t q = 0; q < m; ++q) {
    sp += pos[q];
    sn += neg[q];
  }
  Path p;
  double cp = 0, cn = 0;
  for (std::size_t q = 0; q <= m; ++q) {
    if (q > 0) {
      cp += pos[q - 1];
      cn += neg[q - 1];
    }
    p.tp.push_back(sp - cp);
    p.fp.push_back(sn - cn);
    p.fn.push_back(sp - p.tp.back());
    p.tn.push_back(sn - p.fp.back());
    p.can.push_back(q == 0 || pos[q - 1] + neg[q - 1] > 0);
  }
  return p;
}

// .rkpick(): the cut (1-based, 0 for none) by the method md (0 cap, 1
// ratio, 2 cost, 3 bayes) and whether the cap moved it.
void pick(const Path &p, const std::vector<double> &u, int md, double ratio, bool hcap, double cap, double &i,
          double &capd) {
  const std::size_t K = p.tp.size();
  const double n = p.tp[0] + p.fp[0];
  std::vector<double> use(K);
  std::vector<bool> ok(K);
  for (std::size_t q = 0; q < K; ++q) {
    use[q] = (p.tp[q] + p.fp[q]) / n;
    ok[q] = p.can[q] && (!hcap || use[q] <= cap);
  }
  i = 0;
  capd = 0;
  if (md == 0) {
    for (std::size_t q = 0; q < K; ++q) {
      if (ok[q]) {
        i = static_cast<double>(q + 1);
        break;
      }
    }
    return;
  }
  if (md == 3) {
    std::size_t k = 1;
    for (double v : u) k += v <= 1 / (1 + ratio);
    if (!hcap || use[k - 1] <= cap) {
      i = static_cast<double>(k);
      return;
    }
    capd = 1;
    for (std::size_t q = k; q < K; ++q) {
      if (ok[q]) {
        i = static_cast<double>(q + 1);
        break;
      }
    }
    return;
  }
  std::vector<double> cr(K);
  for (std::size_t q = 0; q < K; ++q) {
    cr[q] = md == 1 ? std::fabs(std::log(p.fp[q] / p.fn[q]) - std::log(ratio)) : p.fp[q] + ratio * p.fn[q];
  }
  auto last = [&](const std::vector<bool> &set) {
    double best = 0, at = 0;
    for (std::size_t q = 0; q < K; ++q) {
      if (!set[q] || !std::isfinite(cr[q])) continue;
      if (at == 0 || cr[q] <= best) {
        best = cr[q];
        at = static_cast<double>(q + 1);
      }
    }
    return at;
  };
  i = last(ok);
  capd = i != 0 && i != last(p.can) ? 1 : 0;
}

// .rkcnt(): tp, fp, tn, fn above the cut, of all cases (row 0) and of
// each of the G groups g (1-based) when G > 1, row-major by 4.
std::vector<double> cnt(const std::vector<double> &s, const std::vector<double> &y, const std::vector<double> &g,
                        std::size_t G, double cut, const std::vector<double> &w) {
  const std::size_t R = G > 1 ? G + 1 : 1;
  std::vector<long double> c(4 * R, 0.0L);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const bool f = s[i] > cut;
    const std::size_t col = f ? (y[i] == 1 ? 0 : 1) : (y[i] == 0 ? 2 : 3);
    const double wi = w.empty() ? 1.0 : w[i];
    c[col] += wi;
    if (G > 1) c[4 * static_cast<std::size_t>(g[i]) + col] += wi;
  }
  return std::vector<double>(c.begin(), c.end());
}

// .rkrule(): use, tpr, fpr, ppv, npv, fpfn, fpt and loss of one row.
void rule(const double *c, double r, double *v) {
  const double tp = c[0], fp = c[1], tn = c[2], fn = c[3], n = tp + fp + tn + fn;
  v[0] = (tp + fp) / n;
  v[1] = tp / (tp + fn);
  v[2] = fp / (fp + tn);
  v[3] = tp / (tp + fp);
  v[4] = tn / (tn + fn);
  v[5] = fp / (fp + fn);
  v[6] = fp / (fp + tp);
  v[7] = (fp + r * fn) / n;
}

const char *const rn[] = {"use", "tpr", "fpr", "ppv", "npv", "fpfn", "fpt", "loss"};

// The rows R x 8 of rules m (column-major) as a table with the groups gl,
// fpfn and fpt as odds.
Node rtab(const std::vector<std::string> &gl, const std::vector<double> &m, const std::vector<double> *cn) {
  const std::size_t R = gl.size();
  Node t = list();
  t.add("group", strs(gl));
  if (cn) {
    std::vector<double> n(R), c[4];
    for (std::size_t q = 0; q < R; ++q) {
      long double s = 0;
      for (std::size_t k = 0; k < 4; ++k) {
        c[k].push_back((*cn)[4 * q + k]);
        s += (*cn)[4 * q + k];
      }
      n[q] = static_cast<double>(s);
    }
    t.add("n", vec(n));
    const char *const cc[] = {"tp", "fp", "tn", "fn"};
    for (std::size_t k = 0; k < 4; ++k) t.add(cc[k], vec(c[k]));
  }
  for (std::size_t k = 0; k < 8; ++k) {
    std::vector<double> v(m.begin() + static_cast<std::ptrdiff_t>(k * R),
                          m.begin() + static_cast<std::ptrdiff_t>((k + 1) * R));
    if (k == 5 || k == 6) {
      for (double &x : v) x = x / (1 - x);
    }
    t.add(rn[k], vec(v));
  }
  t.df = true;
  return t;
}

}  // namespace rkc

// cstcut(): the cut of the scores s for the outcomes y (0 or 1) in the
// groups g (1..G, labels gl) by the method md (0 cap, 1 ratio, 2 cost,
// 3 bayes) under the ratio r and the cap; with nboot case-resampling
// draws from R's stream st (or the seed), percentile limits of the rules
// and type-1 quantile limits of the cut. none: no cut can be chosen.
bool k_cstcut(const Node &a, Node &out, std::string &err) {
  std::vector<double> s, y, g, st;
  double md = 0, r = 0, cap = 0, z = 0, nb = 0, seed = 0;
  const bool hr = has(a, "r"), hc = has(a, "cap");
  if (!getv(a, "s", s, err) || !getv(a, "y", y, err) || !getv(a, "g", g, err) || !getd(a, "md", md, err, 0, 3) ||
      (hr && !getd(a, "r", r, err, 0, std::numeric_limits<double>::infinity())) ||
      (hc && !getd(a, "cap", cap, err, 0, 1)) || !getd(a, "z", z, err, 0, std::numeric_limits<double>::infinity()) ||
      !getd(a, "nboot", nb, err, 0, 1e6) || !getv(a, "st", st, err, false, true) ||
      (st.empty() && has(a, "seed") && !getd(a, "seed", seed, err, -2147483647.0, 9007199254740991.0))) {
    return false;
  }
  const Node *ngl = a.at("gl");
  const std::size_t n = s.size();
  if (!ngl || ngl->k != Node::STR || ngl->s.empty() || y.size() != n || g.size() != n) {
    err = "the scores, outcomes and groups must agree in size.";
    return false;
  }
  const std::size_t G = ngl->s.size(), B = static_cast<std::size_t>(nb);
  std::vector<std::string> gl{"all"};
  if (G > 1) gl.insert(gl.end(), ngl->s.begin(), ngl->s.end());
  const std::size_t R = gl.size();
  const int m = static_cast<int>(md);
  std::vector<double> u(s);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<std::size_t> j(n);
  for (std::size_t i = 0; i < n; ++i) {
    j[i] = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), s[i]) - u.begin()) + 1;
  }
  const double r1 = hr ? r : 1, cb = hr ? 1 / (1 + r) : kutil::nan();
  auto val = [&](double i, double c) { return m == 3 && c == 0 ? cb : i == 1 ? -std::numeric_limits<double>::infinity() : u[static_cast<std::size_t>(i) - 2]; };
  const std::vector<double> none;
  const rkc::Path p = rkc::path(j, u.size(), y, none);
  double i0 = 0, c0 = 0;
  rkc::pick(p, u, m, r, hc, cap, i0, c0);
  if (i0 == 0) {
    out.add("none", lgl(true));
    return true;
  }
  const double cut = val(i0, c0);
  const std::vector<double> cn = rkc::cnt(s, y, g, G, cut, none);
  std::vector<double> mr(R * 8), v(8);
  for (std::size_t q = 0; q < R; ++q) {
    rkc::rule(&cn[4 * q], r1, v.data());
    for (std::size_t k = 0; k < 8; ++k) mr[q + R * k] = v[k];
  }
  // the cut moves over the scores (and -Inf): its limits are type-1
  // quantiles (order statistics) of the replicates
  double cl[2] = {kutil::nan(), kutil::nan()};
  if (B > 0) {
    rng rg = st.size() == 626 ? rng(0) : rng::big(seed);
    if (st.size() == 626) {
      rg.mti = static_cast<int>(st[1]);
      for (int q = 0; q < 624; ++q) {
        rg.mt[q] = static_cast<std::uint32_t>(static_cast<std::int32_t>(st[static_cast<std::size_t>(q) + 2]));
      }
    }
    const std::size_t L = 8 * R;
    std::vector<double> bt(L * B), cv, w(n);
    for (std::size_t b = 0; b < B; ++b) {
      if (kutil::stop(static_cast<double>(n))) {
        err.clear();
        return false;
      }
      std::fill(w.begin(), w.end(), 0.0);
      for (std::size_t q = 0; q < n; ++q) w[static_cast<std::size_t>(rg.index(static_cast<double>(n)))] += 1;
      double ib = 0, cbb = 0;
      rkc::pick(rkc::path(j, u.size(), y, w), u, m, r, hc, cap, ib, cbb);
      if (ib == 0) {
        std::fill(bt.begin() + static_cast<std::ptrdiff_t>(b * L), bt.begin() + static_cast<std::ptrdiff_t>((b + 1) * L),
                  kutil::nan());
        continue;
      }
      const double cb1 = val(ib, cbb);
      cv.push_back(cb1);
      const std::vector<double> c1 = rkc::cnt(s, y, g, G, cb1, w);
      for (std::size_t q = 0; q < R; ++q) {
        rkc::rule(&c1[4 * q], r1, v.data());
        for (std::size_t k = 0; k < 8; ++k) bt[b * L + q + R * k] = v[k];
      }
    }
    const double al = pnorm(-z);
    std::vector<double> lo(L), hi(L);
    for (std::size_t q = 0; q < L; ++q) rkc::pct(bt.data(), L, B, q, al, lo[q], hi[q]);
    out.add("lo", rkc::rtab(gl, lo, nullptr));
    out.add("hi", rkc::rtab(gl, hi, nullptr));
    if (!cv.empty()) {
      std::sort(cv.begin(), cv.end());
      const double fz = 4 * std::numeric_limits<double>::epsilon(), nc = static_cast<double>(cv.size());
      const double pr[2] = {al, 1 - al};
      for (int k = 0; k < 2; ++k) {
        const double np = nc * pr[k], jj = std::floor(np * (1 + fz));
        const double q = np > jj ? std::min(jj + 1, nc) : std::max(jj, 1.0);
        cl[k] = cv[static_cast<std::size_t>(q) - 1];
      }
    }
    if (st.size() == 626) {
      st[1] = rg.mti;
      for (int q = 0; q < 624; ++q) st[static_cast<std::size_t>(q) + 2] = static_cast<std::int32_t>(rg.mt[q]);
      out.add("st", ivec(st));
    }
  }
  out.add("cut", num(cut));
  out.add("cutlo", num(cl[0]));
  out.add("cuthi", num(cl[1]));
  out.add("capped", lgl(c0 == 1));
  out.add("bayes", num(cb));
  out.add("tab", rkc::rtab(gl, mr, &cn));
  // the path of all cuts
  const std::size_t K = p.tp.size();
  std::vector<double> cuts(K), use(K), fpfn(K), loss(K);
  Node okn;
  okn.k = Node::LGL;
  for (std::size_t q = 0; q < K; ++q) {
    cuts[q] = q == 0 ? -std::numeric_limits<double>::infinity() : u[q - 1];
    use[q] = (p.tp[q] + p.fp[q]) / static_cast<double>(n);
    fpfn[q] = p.fp[q] / p.fn[q];
    loss[q] = (p.fp[q] + r1 * p.fn[q]) / static_cast<double>(n);
    okn.d.push_back(hc ? (use[q] <= cap ? 1 : 0) : 1);
  }
  Node pt = list();
  pt.add("cut", vec(cuts));
  pt.add("tp", ivec(p.tp));
  pt.add("fp", ivec(p.fp));
  pt.add("tn", ivec(p.tn));
  pt.add("fn", ivec(p.fn));
  pt.add("use", vec(use));
  pt.add("fpfn", vec(fpfn));
  pt.add("loss", vec(loss));
  pt.add("ok", okn);
  pt.df = true;
  out.add("path", pt);
  return true;
}

namespace rkc {

// .rkgtab(): n, base, use, tpr, fpr, fnr, ppv, npv and fp / fn of the
// forecasts pr against y (0 or 1) in each of the groups gl (g 1-based).
Node gtab(const std::vector<double> &y, const std::vector<double> &pr, const std::vector<double> &g,
          const std::vector<std::string> &gl) {
  const std::size_t G = gl.size();
  std::vector<double> c(4 * G, 0.0);
  for (std::size_t i = 0; i < y.size(); ++i) {
    const std::size_t q = static_cast<std::size_t>(g[i]) - 1;
    c[4 * q + (pr[i] == 1 ? (y[i] == 1 ? 0 : 1) : (y[i] == 0 ? 2 : 3))] += 1;
  }
  std::vector<double> v[9];
  for (std::size_t q = 0; q < G; ++q) {
    const double tp = c[4 * q], fp = c[4 * q + 1], tn = c[4 * q + 2], fn = c[4 * q + 3], n = tp + fp + tn + fn;
    const double r[9] = {n, (tp + fn) / n, (tp + fp) / n, tp / (tp + fn), fp / (fp + tn), fn / (tp + fn),
                         tp / (tp + fp), tn / (tn + fn), fp / fn};
    for (std::size_t k = 0; k < 9; ++k) v[k].push_back(r[k]);
  }
  const char *const nm[] = {"n", "base", "use", "tpr", "fpr", "fnr", "ppv", "npv", "fpfn"};
  Node t = list();
  t.add("group", strs(gl));
  for (std::size_t k = 0; k < 9; ++k) t.add(nm[k], vec(v[k]));
  t.df = true;
  return t;
}

}  // namespace rkc

// eqbase(): the weights w of y (0 or 1) in the groups gl (g 1-based) that
// move every group's base rate to the target (given, the base rate of
// group ref, or the weighted base rate of all), their factors and Kish
// sizes, and the tables of the forecasts pred and pred2. bad: 1 the
// target outside (0, 1), 2 group at (1-based) with a base rate of 0 or 1.
bool k_eqbase(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, g, w, p1, p2;
  double tg = 0, ref = 0;
  const bool ht = has(a, "target"), hf = has(a, "ref");
  if (!getv(a, "y", y, err) || !getv(a, "g", g, err) || !getv(a, "w", w, err) ||
      !getv(a, "pred", p1, err, false, true) || !getv(a, "pred2", p2, err, false, true) ||
      (ht && !getd(a, "target", tg, err, -std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::infinity())) ||
      (hf && !getd(a, "ref", ref, err, 1, 1e9))) {
    return false;
  }
  const Node *ngl = a.at("gl");
  const std::size_t n = y.size();
  if (!ngl || ngl->k != Node::STR || g.size() != n || w.size() != n || (!p1.empty() && p1.size() != n) ||
      (!p2.empty() && p2.size() != n)) {
    err = "the outcomes, groups and weights must agree in size.";
    return false;
  }
  const std::vector<std::string> &gl = ngl->s;
  const std::size_t G = gl.size();
  std::vector<long double> sw(G, 0.0L), swy(G, 0.0L);
  long double aw = 0, awy = 0;
  std::vector<double> cn(G, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t q = static_cast<std::size_t>(g[i]) - 1;
    sw[q] += w[i];
    swy[q] += static_cast<long double>(w[i]) * y[i];
    aw += w[i];
    awy += static_cast<long double>(w[i]) * y[i];
    cn[q] += 1;
  }
  std::vector<double> pg(G);
  for (std::size_t q = 0; q < G; ++q) pg[q] = static_cast<double>(swy[q]) / static_cast<double>(sw[q]);
  const double ps = ht ? tg : hf ? pg[static_cast<std::size_t>(ref) - 1] : static_cast<double>(awy) / static_cast<double>(aw);
  out.add("target", num(ps));
  if (ps <= 0 || ps >= 1) {
    out.add("bad", num(1));
    return true;
  }
  for (std::size_t q = 0; q < G; ++q) {
    if (pg[q] <= 0 || pg[q] >= 1) {
      out.add("bad", num(2));
      out.add("at", num(static_cast<double>(q + 1)));
      out.add("pg", num(pg[q]));
      return true;
    }
  }
  std::vector<double> fp(G), fq(G), ws(n);
  for (std::size_t q = 0; q < G; ++q) {
    fp[q] = ps / pg[q];
    fq[q] = (1 - ps) / (1 - pg[q]);
  }
  std::vector<long double> s1(G, 0.0L), s2(G, 0.0L), sy(G, 0.0L), k1(G, 0.0L), k2(G, 0.0L);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t q = static_cast<std::size_t>(g[i]) - 1;
    ws[i] = w[i] * (y[i] == 1 ? fp[q] : fq[q]);
    s1[q] += ws[i];
    s2[q] += static_cast<long double>(ws[i]) * ws[i];
    sy[q] += static_cast<long double>(ws[i]) * y[i];
    k1[q] += w[i];
    k2[q] += static_cast<long double>(w[i]) * w[i];
  }
  std::vector<double> bw(G), ess(G), essr(G);
  for (std::size_t q = 0; q < G; ++q) {
    const double a1 = static_cast<double>(s1[q]), b1 = static_cast<double>(k1[q]);
    bw[q] = static_cast<double>(sy[q]) / a1;
    ess[q] = a1 * a1 / static_cast<double>(s2[q]);
    essr[q] = ess[q] / (b1 * b1 / static_cast<double>(k2[q]));
  }
  out.add("w", vec(ws));
  Node f = list();
  f.add("group", strs(gl));
  f.add("n", ivec(cn));
  f.add("base", vec(pg));
  f.add("fpos", vec(fp));
  f.add("fneg", vec(fq));
  f.add("basew", vec(bw));
  f.add("ess", vec(ess));
  f.add("essr", vec(essr));
  f.df = true;
  out.add("fac", f);
  if (!p1.empty()) out.add("tab", rkc::gtab(y, p1, g, gl));
  if (!p2.empty()) out.add("tab2", rkc::gtab(y, p2, g, gl));
  return true;
}

namespace rkc {

// .rkgp(): the path of the rules "flag when s > t, and with probability q
// when s == t" of one group, vertex j flagging the j highest distinct
// scores u; tp, fp the counts at each vertex (y empty: every case a
// positive), rr the reference count of crit (0 fpr, 1 tpr, 2 use).
struct Gp {
  std::vector<double> u, tp, fp, rr;
  double mr = 0, np = 0, nn = 0;
};

Gp gpath(const std::vector<double> &s, const std::vector<double> &y, int crit) {
  Gp p;
  p.u = s;
  std::sort(p.u.begin(), p.u.end(), std::greater<double>());
  p.u.erase(std::unique(p.u.begin(), p.u.end()), p.u.end());
  const std::size_t m = p.u.size();
  std::vector<double> pos(m, 0.0), neg(m, 0.0);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const std::size_t j =
        static_cast<std::size_t>(std::lower_bound(p.u.begin(), p.u.end(), s[i], std::greater<double>()) - p.u.begin());
    (y.empty() || y[i] == 1 ? pos : neg)[j] += 1;
  }
  p.tp.assign(1, 0.0);
  p.fp.assign(1, 0.0);
  for (std::size_t j = 0; j < m; ++j) {
    p.tp.push_back(p.tp.back() + pos[j]);
    p.fp.push_back(p.fp.back() + neg[j]);
  }
  for (std::size_t j = 0; j <= m; ++j) p.rr.push_back(crit == 0 ? p.fp[j] : crit == 1 ? p.tp[j] : p.tp[j] + p.fp[j]);
  p.mr = p.rr.back();
  p.np = p.tp.back();
  p.nn = p.fp.back();
  return p;
}

// .rkrk(): a count rounded to the nearest whole when within rounding
// error of it.
double rkrk(double k, double m) {
  return std::fabs(k - std::round(k)) < 1e-9 * std::max(1.0, m) ? std::round(k) : k;
}

// .rktau(): the first (lo) or last position along the path where the
// reference count equals k.
double gtau(const Gp &p, double k, bool lo) {
  const std::vector<double> &r = p.rr;
  const std::size_t m = r.size() - 1;
  if (lo) {
    std::size_t j = 0;
    while (j < m && r[j] < k) ++j;
    if (j == 0 || r[j] == k) return static_cast<double>(j);
    return static_cast<double>(j - 1) + (k - r[j - 1]) / (r[j] - r[j - 1]);
  }
  std::size_t j = m;
  while (j > 0 && r[j] > k) --j;
  if (j == m || r[j] == k) return static_cast<double>(j);
  return static_cast<double>(j) + (k - r[j]) / (r[j + 1] - r[j]);
}

// .rkrq(): the cut t, the probability q at the cut and the counts tp, fp
// at position tau.
void grq(const Gp &p, double tau, double &t, double &q, double &tp, double &fp) {
  const std::size_t m = p.u.size();
  const std::size_t j = static_cast<std::size_t>(std::floor(tau));
  q = tau - static_cast<double>(j);
  t = j >= m ? -std::numeric_limits<double>::infinity() : p.u[j];
  tp = q == 0 ? p.tp[j] : p.tp[j] + q * (p.tp[j + 1] - p.tp[j]);
  fp = q == 0 ? p.fp[j] : p.fp[j] + q * (p.fp[j + 1] - p.fp[j]);
}

// .rkbest(): the first least-cost FP + ratio FN position of a group
// whose rate lies in [lo, hi].
void gbest(const Gp &p, double lo, double hi, double ratio, double &tau, double &cost) {
  const double ta = gtau(p, rkrk(lo * p.mr, p.mr), true), tb = gtau(p, rkrk(hi * p.mr, p.mr), false);
  auto ce = [&](double x) {
    double t, q, tp, fp;
    grq(p, x, t, q, tp, fp);
    return fp + ratio * (p.np - tp);
  };
  tau = ta;
  cost = ce(ta);
  for (std::size_t v = 0; v < p.rr.size(); ++v) {
    const double dv = static_cast<double>(v), cv = p.fp[v] + ratio * (p.np - p.tp[v]);
    if (dv > ta && dv < tb && cv < cost) {
      cost = cv;
      tau = dv;
    }
  }
  const double cb = ce(tb);
  if (cb < cost) {
    cost = cb;
    tau = tb;
  }
}

// .rkfr1(): each group's position for the least total cost with every
// rate in [a, a + d], over the candidate a.
std::vector<double> fr1(const std::vector<Gp> &ps, double d, double ratio) {
  const std::size_t G = ps.size();
  std::vector<double> tau(G);
  double c = 0;
  if (d >= 1) {
    for (std::size_t q = 0; q < G; ++q) gbest(ps[q], 0.0, 1.0, ratio, tau[q], c);
    return tau;
  }
  std::vector<double> a{0.0, 1 - d};
  for (const Gp &p : ps) {
    for (double r : p.rr) a.push_back(r / p.mr);
  }
  const std::size_t na = a.size();
  for (std::size_t k = 2; k < na; ++k) a.push_back(a[k] - d);
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
  double best = 0, ab = 0;
  bool got = false;
  for (double x : a) {
    if (!(x >= 0 && x <= 1 - d)) continue;
    long double f = 0;
    double t = 0;
    for (std::size_t q = 0; q < G; ++q) {
      gbest(ps[q], x, x + d, ratio, t, c);
      f += c;
    }
    if (!got || static_cast<double>(f) < best) {
      best = static_cast<double>(f);
      ab = x;
      got = true;
    }
  }
  for (std::size_t q = 0; q < G; ++q) gbest(ps[q], ab, ab + d, ratio, tau[q], c);
  return tau;
}

// .rkgtw(): the table by group gl (g 1-based) of a rule that flags case
// i with probability p[i], in expected counts (y empty: n and use only).
Node gtw(const std::vector<double> &y, const std::vector<double> &p, const std::vector<double> &g,
         const std::vector<std::string> &gl) {
  const std::size_t G = gl.size();
  std::vector<long double> c(5 * G, 0.0L);
  for (std::size_t i = 0; i < p.size(); ++i) {
    const std::size_t q = 5 * (static_cast<std::size_t>(g[i]) - 1);
    c[q] += 1;
    if (y.empty()) {
      c[q + 1] += p[i];
      continue;
    }
    c[q + 1] += static_cast<long double>(p[i]) * y[i];
    c[q + 2] += static_cast<long double>(p[i]) * (1 - y[i]);
    c[q + 3] += static_cast<long double>(1 - p[i]) * (1 - y[i]);
    c[q + 4] += static_cast<long double>(1 - p[i]) * y[i];
  }
  const double na = kutil::nan();
  std::vector<double> v[11];
  for (std::size_t q = 0; q < G; ++q) {
    const double n = static_cast<double>(c[5 * q]), tp = static_cast<double>(c[5 * q + 1]),
                 fp = static_cast<double>(c[5 * q + 2]), tn = static_cast<double>(c[5 * q + 3]),
                 fn = static_cast<double>(c[5 * q + 4]);
    if (y.empty()) {
      const double r[11] = {n, na, tp / n, na, na, na, na, na, na, na, na};
      for (std::size_t k = 0; k < 11; ++k) v[k].push_back(r[k]);
      continue;
    }
    const double r[11] = {n,         (tp + fn) / n,  (tp + fp) / n,  tp / (tp + fn), fp / (fp + tn), fn / (tp + fn),
                          tp / (tp + fp), tn / (tn + fn), fp / fn, fn / n, (tp + tn) / n};
    for (std::size_t k = 0; k < 11; ++k) v[k].push_back(r[k]);
  }
  const char *const nm[] = {"n", "base", "use", "tpr", "fpr", "fnr", "ppv", "npv", "fpfn", "fnn", "acc"};
  Node t = list();
  t.add("group", strs(gl));
  for (std::size_t k = 0; k < 11; ++k) t.add(nm[k], vec(v[k]));
  t.df = true;
  return t;
}

// .rkroc(): a group's ROC points (the counts of its path of crit "use"),
// cuts, and the upper and lower hull chains (0-based, monotone chain).
struct Roc {
  std::vector<double> cut, fp, tp;
  std::vector<std::size_t> up, lo;
  double nn = 0, np = 0;
};

Roc mkroc(const Gp &p) {
  Roc r;
  r.cut = p.u;
  r.cut.push_back(-std::numeric_limits<double>::infinity());
  r.fp = p.fp;
  r.tp = p.tp;
  r.nn = p.nn;
  r.np = p.np;
  auto ch = [&](double sgn) {
    std::vector<std::size_t> h;
    for (std::size_t k = 0; k < r.fp.size(); ++k) {
      while (h.size() >= 2) {
        const std::size_t a = h[h.size() - 2], b = h.back();
        const double cr = (r.fp[b] - r.fp[a]) * (r.tp[k] - r.tp[a]) - (r.tp[b] - r.tp[a]) * (r.fp[k] - r.fp[a]);
        if (sgn * cr >= 0) {
          h.pop_back();
        } else {
          break;
        }
      }
      h.push_back(k);
    }
    return h;
  };
  r.up = ch(1.0);
  r.lo = ch(-1.0);
  return r;
}

// A mixture of a group's rules: point indices i, weights w, and the count
// v it reaches.
struct Mx {
  std::vector<std::size_t> i;
  std::vector<double> w;
  double v = 0;
};

// .rkhat(): the point of chain h at false positive count f.
Mx hat(const Roc &r, const std::vector<std::size_t> &h, double f, bool up) {
  Mx m;
  std::size_t best = h.size();
  for (std::size_t k = 0; k < h.size(); ++k) {
    if (r.fp[h[k]] == f && (best == h.size() || (up ? r.tp[h[k]] > r.tp[h[best]] : r.tp[h[k]] < r.tp[h[best]]))) {
      best = k;
    }
  }
  if (best < h.size()) {
    m.i = {h[best]};
    m.w = {1.0};
    m.v = r.tp[h[best]];
    return m;
  }
  std::size_t k = 0;
  for (std::size_t j = 0; j < h.size(); ++j) {
    if (r.fp[h[j]] < f) k = j;
  }
  const double a = (f - r.fp[h[k]]) / (r.fp[h[k + 1]] - r.fp[h[k]]);
  m.i = {h[k], h[k + 1]};
  m.w = {1 - a, a};
  m.v = r.tp[h[k]] + a * (r.tp[h[k + 1]] - r.tp[h[k]]);
  return m;
}

// .rkhinv(): the least false positive count on the upper hull at true
// positive count t.
Mx hinv(const Roc &r, double t) {
  const std::vector<std::size_t> &h = r.up;
  std::size_t k = 0;
  while (k + 1 < h.size() && r.tp[h[k]] < t) ++k;
  Mx m;
  if (r.tp[h[k]] == t || k == 0) {
    m.i = {h[k]};
    m.w = {1.0};
    m.v = r.fp[h[k]];
    return m;
  }
  const double a = (t - r.tp[h[k - 1]]) / (r.tp[h[k]] - r.tp[h[k - 1]]);
  m.i = {h[k - 1], h[k]};
  m.w = {1 - a, a};
  m.v = r.fp[h[k - 1]] + a * (r.fp[h[k]] - r.fp[h[k - 1]]);
  return m;
}

// .rkfirst(): the first index of the least value, ties within 1e-12
// relative.
std::size_t first(const std::vector<double> &v) {
  double mn = std::numeric_limits<double>::infinity();
  for (double x : v) mn = std::min(mn, x);
  const double tl = mn + 1e-12 * std::max(1.0, std::fabs(mn));
  for (std::size_t k = 0; k < v.size(); ++k) {
    if (v[k] <= tl) return k;
  }
  return 0;
}

// .rkx2(): the abscissa x where two non-vertical segments cross, inside
// both.
bool x2(const double *xa, const double *ya, const double *xb, const double *yb, double &x) {
  if (xa[1] == xa[0] || xb[1] == xb[0]) return false;
  const double m1 = (ya[1] - ya[0]) / (xa[1] - xa[0]), m2 = (yb[1] - yb[0]) / (xb[1] - xb[0]);
  if (m1 == m2) return false;
  x = ((yb[0] - m2 * xb[0]) - (ya[0] - m1 * xa[0])) / (m1 - m2);
  return x >= std::max(xa[0], xb[0]) && x <= std::min(xa[1], xb[1]);
}

// .rkhpp(): the least-cost mixtures FP + ratio FN of each group under
// equal opportunity (odds false) or equalised odds.
std::vector<Mx> hpp(const std::vector<Roc> &rs, bool odds, double ratio) {
  long double sn = 0, sp = 0;
  for (const Roc &r : rs) {
    sn += r.nn;
    sp += r.np;
  }
  const double N = static_cast<double>(sn), P = static_cast<double>(sp);
  std::vector<Mx> mix;
  if (!odds) {
    std::vector<double> cand;
    for (const Roc &r : rs) {
      for (std::size_t k : r.up) cand.push_back(r.tp[k] / r.np);
    }
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
    std::vector<double> cst;
    for (double t : cand) {
      long double s = 0;
      for (const Roc &r : rs) s += hinv(r, rkrk(t * r.np, r.np)).v;
      cst.push_back(static_cast<double>(s) + ratio * P * (1 - t));
    }
    const double t = cand[first(cst)];
    for (const Roc &r : rs) mix.push_back(hinv(r, rkrk(t * r.np, r.np)));
    return mix;
  }
  // equalised odds: U(f) = min over groups of the upper hulls; the cost
  // N f - ratio P U(f) is convex in f with breaks at the vertices and the
  // crossings of two groups' hulls
  std::vector<std::vector<double>> sx, sy;
  std::vector<double> cand{0.0, 1.0};
  for (const Roc &r : rs) {
    std::vector<double> a, b;
    for (std::size_t k : r.up) {
      a.push_back(r.fp[k] / r.nn);
      b.push_back(r.tp[k] / r.np);
    }
    sx.push_back(a);
    sy.push_back(b);
  }
  for (const std::vector<double> &a : sx) cand.insert(cand.end(), a.begin(), a.end());
  for (std::size_t a = 0; a + 1 < rs.size(); ++a) {
    for (std::size_t b = a + 1; b < rs.size(); ++b) {
      for (std::size_t i = 0; i + 1 < sx[a].size(); ++i) {
        for (std::size_t j = 0; j + 1 < sx[b].size(); ++j) {
          double x = 0;
          if (x2(&sx[a][i], &sy[a][i], &sx[b][j], &sy[b][j], x)) cand.push_back(x);
        }
      }
    }
  }
  cand.erase(std::remove_if(cand.begin(), cand.end(), [](double x) { return !(x >= 0 && x <= 1); }), cand.end());
  std::sort(cand.begin(), cand.end());
  cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
  auto uf = [&](double f) {
    double m = std::numeric_limits<double>::infinity();
    for (const Roc &r : rs) m = std::min(m, hat(r, r.up, rkrk(f * r.nn, r.nn), true).v / r.np);
    return m;
  };
  std::vector<double> h;
  for (double f : cand) h.push_back(N * f - ratio * P * uf(f));
  const double f = cand[first(h)], t = uf(f);
  for (const Roc &r : rs) {
    Mx a = hat(r, r.up, rkrk(f * r.nn, r.nn), true);
    if (std::fabs(a.v - t * r.np) <= 1e-9 * std::max(1.0, r.np)) {
      mix.push_back(a);
      continue;
    }
    const Mx b = hat(r, r.lo, rkrk(f * r.nn, r.nn), false);
    const double al = (t * r.np - b.v) / (a.v - b.v);
    for (double &w : a.w) w *= al;
    for (std::size_t k = 0; k < b.i.size(); ++k) {
      a.i.push_back(b.i[k]);
      a.w.push_back((1 - al) * b.w[k]);
    }
    mix.push_back(a);
  }
  return mix;
}

// .rkmix(): the rules used by each group (duplicates merged, zero weights
// dropped) as a table, and each case's probability p of being flagged;
// ix the cases of each group.
Node gmix(const std::vector<Roc> &rs, const std::vector<Mx> &mix, const std::vector<std::vector<std::size_t>> &ix,
          const std::vector<double> &s, const std::vector<std::string> &gl, std::vector<double> &p) {
  std::vector<std::string> gc;
  std::vector<double> cc, wc, fc, tc;
  p.assign(s.size(), 0.0);
  for (std::size_t q = 0; q < rs.size(); ++q) {
    const Roc &r = rs[q];
    std::vector<std::size_t> id(mix[q].i);
    std::sort(id.begin(), id.end());
    id.erase(std::unique(id.begin(), id.end()), id.end());
    std::vector<std::size_t> ki;
    std::vector<double> kw;
    for (std::size_t j : id) {
      long double w = 0;
      for (std::size_t k = 0; k < mix[q].i.size(); ++k) {
        if (mix[q].i[k] == j) w += mix[q].w[k];
      }
      if (!(static_cast<double>(w) > 0)) continue;
      ki.push_back(j);
      kw.push_back(static_cast<double>(w));
      gc.push_back(gl[q]);
      cc.push_back(r.cut[j]);
      wc.push_back(static_cast<double>(w));
      fc.push_back(r.fp[j] / r.nn);
      tc.push_back(r.tp[j] / r.np);
    }
    for (std::size_t i : ix[q]) {
      long double v = 0;
      for (std::size_t k = 0; k < ki.size(); ++k) v += static_cast<long double>(kw[k]) * (s[i] > r.cut[ki[k]] ? 1.0 : 0.0);
      p[i] = static_cast<double>(v);
    }
  }
  Node t = list();
  t.add("group", strs(gc));
  t.add("cut", vec(cc));
  t.add("w", vec(wc));
  t.add("fpr", vec(fc));
  t.add("tpr", vec(tc));
  t.df = true;
  return t;
}

// The expected cost per case of flag probabilities p: false positives
// plus ratio times false negatives.
double pcost(const std::vector<double> &y, const std::vector<double> &p, double ratio) {
  long double a = 0, b = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    a += static_cast<long double>(p[i]) * (1 - y[i]);
    b += static_cast<long double>(1 - p[i]) * y[i];
  }
  return (static_cast<double>(a) + ratio * static_cast<double>(b)) / static_cast<double>(y.size());
}

// The cases (0-based) of each of the G groups g (1-based).
std::vector<std::vector<std::size_t>> split(const std::vector<double> &g, std::size_t G) {
  std::vector<std::vector<std::size_t>> ix(G);
  for (std::size_t i = 0; i < g.size(); ++i) ix[static_cast<std::size_t>(g[i]) - 1].push_back(i);
  return ix;
}

// The path of crit of each group.
std::vector<Gp> gpaths(const std::vector<double> &s, const std::vector<double> &y,
                       const std::vector<std::vector<std::size_t>> &ix, int crit) {
  std::vector<Gp> ps;
  for (const std::vector<std::size_t> &i : ix) {
    std::vector<double> sg, yg;
    for (std::size_t k : i) {
      sg.push_back(s[k]);
      if (!y.empty()) yg.push_back(y[k]);
    }
    ps.push_back(gpath(sg, yg, crit));
  }
  return ps;
}

// .rkpol(): the five policies of Barocas, Hardt and Narayanan by group
// and in total; false when a group lacks an outcome.
bool pol(const std::vector<double> &s, const std::vector<double> &y, const std::vector<double> &g,
         const std::vector<std::string> &gl, const std::vector<std::vector<std::size_t>> &ix, double ratio, Node &pv,
         Node &tv) {
  const std::size_t n = s.size(), G = gl.size();
  for (const std::vector<std::size_t> &i : ix) {
    bool h0 = false, h1 = false;
    for (std::size_t k : i) (y[k] == 1 ? h1 : h0) = true;
    if (!h0 || !h1) return false;
  }
  const std::vector<Gp> pu = gpaths(s, y, ix, 2);
  std::vector<Roc> rs;
  for (const Gp &p : pu) rs.push_back(mkroc(p));
  const char *const pn[] = {"maxutil", "single", "parity", "opp", "odds"};
  std::vector<std::vector<double>> ps(5, std::vector<double>(n, 0.0));
  for (std::size_t q = 0; q < G; ++q) {
    const Roc &r = rs[q];
    std::size_t b = 0;
    for (std::size_t j = 1; j < r.fp.size(); ++j) {
      if (r.fp[j] + ratio * (r.np - r.tp[j]) < r.fp[b] + ratio * (r.np - r.tp[b])) b = j;
    }
    for (std::size_t i : ix[q]) ps[0][i] = s[i] > r.cut[b] ? 1.0 : 0.0;
  }
  std::vector<double> u(s);
  std::sort(u.begin(), u.end(), std::greater<double>());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  u.push_back(-std::numeric_limits<double>::infinity());
  double bc = 0, bu = 0;
  for (std::size_t k = 0; k < u.size(); ++k) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (s[i] > u[k]) a += 1 - y[i];
      else b += y[i];
    }
    const double cs = a + ratio * b;
    if (k == 0 || cs < bc) {
      bc = cs;
      bu = u[k];
    }
  }
  for (std::size_t i = 0; i < n; ++i) ps[1][i] = s[i] > bu ? 1.0 : 0.0;
  const std::vector<double> tau = fr1(pu, 0.0, ratio);
  for (std::size_t q = 0; q < G; ++q) {
    double t, qq, tp, fp;
    grq(pu[q], tau[q], t, qq, tp, fp);
    for (std::size_t i : ix[q]) ps[2][i] = (s[i] > t ? 1.0 : 0.0) + qq * (s[i] == t ? 1.0 : 0.0);
  }
  gmix(rs, hpp(rs, false, ratio), ix, s, gl, ps[3]);
  gmix(rs, hpp(rs, true, ratio), ix, s, gl, ps[4]);
  std::vector<std::string> pc, gc, tn;
  std::vector<double> uc, tc, fc, vc, ls, df;
  for (std::size_t k = 0; k < 5; ++k) {
    const Node tb = gtw(y, ps[k], g, gl);
    for (std::size_t q = 0; q < G; ++q) {
      pc.push_back(pn[k]);
      gc.push_back(gl[q]);
      uc.push_back(tb.at("use")->d[q]);
      tc.push_back(tb.at("tpr")->d[q]);
      fc.push_back(tb.at("fpr")->d[q]);
      vc.push_back(tb.at("ppv")->d[q]);
    }
    tn.push_back(pn[k]);
    ls.push_back(pcost(y, ps[k], ratio));
    df.push_back(ls.back() - ls[0]);
  }
  pv = list();
  pv.add("policy", strs(pc));
  pv.add("group", strs(gc));
  pv.add("use", vec(uc));
  pv.add("tpr", vec(tc));
  pv.add("fpr", vec(fc));
  pv.add("ppv", vec(vc));
  pv.df = true;
  tv = list();
  tv.add("policy", strs(tn));
  tv.add("loss", vec(ls));
  tv.add("diff", vec(df));
  tv.df = true;
  return true;
}

}  // namespace rkc

// fairfr(): for each gap d in the grid (11 from 0 to the gap of the
// unconstrained rules when not given, that gap always added) the least
// cost FP + ratio FN per case of rules with one cut and a probability at
// the cut per group whose rates of crit (0 fpr, 1 tpr, 2 use) lie within
// d of each other, the rules, and the five policies (when every group
// has both outcomes); y 0 or 1, g 1-based in the groups gl.
bool k_rkfair(const Node &a, Node &out, std::string &err) {
  std::vector<double> s, y, g, grid;
  double crit = 0, ratio = 1;
  if (!getv(a, "s", s, err) || !getv(a, "y", y, err) || !getv(a, "g", g, err) ||
      !getv(a, "grid", grid, err, false, true) || !getd(a, "crit", crit, err, 0, 2) ||
      !getd(a, "ratio", ratio, err, 0, std::numeric_limits<double>::infinity())) {
    return false;
  }
  const Node *ngl = a.at("gl");
  const std::size_t n = s.size();
  if (!ngl || ngl->k != Node::STR || y.size() != n || g.size() != n) {
    err = "the scores, outcomes and groups must agree in size.";
    return false;
  }
  const std::vector<std::string> &gl = ngl->s;
  const std::size_t G = gl.size();
  const int cr = static_cast<int>(crit);
  const std::vector<std::vector<std::size_t>> ix = rkc::split(g, G);
  const std::vector<rkc::Gp> ps = rkc::gpaths(s, y, ix, cr);
  std::vector<double> fd, fg, fl, fa, rd, rc, rq, rr, ru, rt, rf, rp;
  std::vector<std::string> rg;
  // .rkfrrow(): one row of the frontier at gap d and its rule
  auto row = [&](double d) {
    const std::vector<double> tau = rkc::fr1(ps, d >= 1 ? 1.0 : d, ratio);
    long double sfp = 0, sfn = 0;
    std::vector<double> rv(G);
    for (std::size_t q = 0; q < G; ++q) {
      double t, qq, tp, fp;
      rkc::grq(ps[q], tau[q], t, qq, tp, fp);
      const double ng = static_cast<double>(ix[q].size());
      rv[q] = cr == 0 ? fp / ps[q].nn : cr == 1 ? tp / ps[q].np : (tp + fp) / ng;
      rd.push_back(d);
      rg.push_back(gl[q]);
      rc.push_back(t);
      rq.push_back(qq);
      rr.push_back(rv[q]);
      ru.push_back((tp + fp) / ng);
      rt.push_back(tp / ps[q].np);
      rf.push_back(fp / ps[q].nn);
      rp.push_back(tp / (tp + fp));
      sfp += fp;
      sfn += ps[q].np - tp;
    }
    double mx = rv[0], mn = rv[0];
    for (double v : rv) {
      if (std::isnan(v) || std::isnan(mx)) {
        mx = mn = kutil::nan();
      } else {
        mx = std::max(mx, v);
        mn = std::min(mn, v);
      }
    }
    const double a1 = static_cast<double>(sfp), b1 = static_cast<double>(sfn), nd = static_cast<double>(n);
    fd.push_back(d);
    fg.push_back(mx - mn);
    fl.push_back((a1 + ratio * b1) / nd);
    fa.push_back(1 - (a1 + b1) / nd);
  };
  row(1);
  const double d0 = fg[0];
  fd.clear();
  fg.clear();
  fl.clear();
  fa.clear();
  rd.clear();
  rg.clear();
  rc.clear();
  rq.clear();
  rr.clear();
  ru.clear();
  rt.clear();
  rf.clear();
  rp.clear();
  std::vector<double> dl;
  if (has(a, "grid")) {
    dl = grid;
  } else {
    for (int k = 0; k < 11; ++k) dl.push_back(d0 == 0 ? 0.0 : k == 10 ? d0 : k * (d0 / 10));
  }
  dl.push_back(d0);
  std::vector<double> du, fu;
  for (double x : dl) {
    if (std::find(du.begin(), du.end(), x) == du.end()) du.push_back(x);
  }
  for (double d : du) {
    row(d);
    fu.push_back(d == d0 ? 1 : 0);
  }
  Node f = list();
  f.add("delta", vec(fd));
  f.add("gap", vec(fg));
  f.add("loss", vec(fl));
  f.add("acc", vec(fa));
  Node u = vec(fu);
  u.k = Node::LGL;
  f.add("unc", u);
  f.df = true;
  out.add("front", f);
  Node h = list();
  h.add("delta", vec(rd));
  h.add("group", strs(rg));
  h.add("cut", vec(rc));
  h.add("q", vec(rq));
  h.add("rate", vec(rr));
  h.add("use", vec(ru));
  h.add("tpr", vec(rt));
  h.add("fpr", vec(rf));
  h.add("ppv", vec(rp));
  h.df = true;
  out.add("rule", h);
  Node pv, tv;
  if (rkc::pol(s, y, g, gl, ix, ratio, pv, tv)) {
    out.add("pol", pv);
    out.add("tot", tv);
  }
  return true;
}

namespace rkc {

// .rkrocdf(): the ROC points of every group with their hull flags.
Node rocdf(const std::vector<Roc> &rs, const std::vector<std::string> &gl) {
  std::vector<std::string> gc;
  std::vector<double> cc, fc, tc, uc, lc;
  for (std::size_t q = 0; q < rs.size(); ++q) {
    const Roc &r = rs[q];
    for (std::size_t j = 0; j < r.fp.size(); ++j) {
      gc.push_back(gl[q]);
      cc.push_back(r.cut[j]);
      fc.push_back(r.fp[j] / r.nn);
      tc.push_back(r.tp[j] / r.np);
      uc.push_back(std::find(r.up.begin(), r.up.end(), j) != r.up.end() ? 1 : 0);
      lc.push_back(std::find(r.lo.begin(), r.lo.end(), j) != r.lo.end() ? 1 : 0);
    }
  }
  Node t = list();
  t.add("group", strs(gc));
  t.add("cut", vec(cc));
  t.add("fpr", vec(fc));
  t.add("tpr", vec(tc));
  Node u = vec(uc), l = vec(lc);
  u.k = l.k = Node::LGL;
  t.add("up", u);
  t.add("low", l);
  t.df = true;
  return t;
}

}  // namespace rkc

// eqthr(): the rule of each group gl (g 1-based) for the scores s: the
// cut and probability at the cut giving the target rate tg of crit (0
// fpr, 1 tpr, 2 use), or (3 opp, 4 odds) the least-cost randomised rules
// over the groups' ROC hulls; each case's probability p of being
// flagged, the tables under these rules and under the common cut, and
// (y given, 0 or 1) the ROC points and the cost per case.
bool k_rkeqth(const Node &a, Node &out, std::string &err) {
  std::vector<double> s, y, g, tg;
  double crit = 0, cut = 0, ratio = 1;
  if (!getv(a, "s", s, err) || !getv(a, "y", y, err, false, true) || !getv(a, "g", g, err) ||
      !getv(a, "tg", tg, err, false, true) || !getd(a, "crit", crit, err, 0, 4) ||
      !getd(a, "cut", cut, err, -std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity()) ||
      !getd(a, "ratio", ratio, err, 0, std::numeric_limits<double>::infinity())) {
    return false;
  }
  const Node *ngl = a.at("gl");
  const std::size_t n = s.size();
  const int cr = static_cast<int>(crit);
  if (!ngl || ngl->k != Node::STR || (!y.empty() && y.size() != n) || g.size() != n ||
      (cr < 3 && tg.size() != ngl->s.size()) || (cr >= 3 && y.empty())) {
    err = "the scores, outcomes, groups and targets must agree in size.";
    return false;
  }
  const std::vector<std::string> &gl = ngl->s;
  const std::size_t G = gl.size();
  const std::vector<std::vector<std::size_t>> ix = rkc::split(g, G);
  std::vector<rkc::Roc> rs;
  if (!y.empty()) {
    for (const rkc::Gp &p : rkc::gpaths(s, y, ix, 2)) rs.push_back(rkc::mkroc(p));
  }
  std::vector<double> p(n, 0.0), p0(n);
  if (cr >= 3) {
    out.add("mix", rkc::gmix(rs, rkc::hpp(rs, cr == 4, ratio), ix, s, gl, p));
  } else {
    const std::vector<rkc::Gp> ps = rkc::gpaths(s, y, ix, cr);
    std::vector<double> tc(G), tq(G);
    for (std::size_t q = 0; q < G; ++q) {
      const rkc::Gp &pt = ps[q];
      double tp, fp;
      rkc::grq(pt, rkc::gtau(pt, rkc::rkrk(tg[q] * pt.mr, pt.mr), cr == 1), tc[q], tq[q], tp, fp);
    }
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t q = static_cast<std::size_t>(g[i]) - 1;
      p[i] = (s[i] > tc[q] ? 1.0 : 0.0) + tq[q] * (s[i] == tc[q] ? 1.0 : 0.0);
    }
    Node r = list();
    r.add("group", strs(gl));
    r.add("target", vec(tg));
    r.add("cut", vec(tc));
    r.add("q", vec(tq));
    r.df = true;
    out.add("rule", r);
  }
  for (std::size_t i = 0; i < n; ++i) p0[i] = s[i] > cut ? 1.0 : 0.0;
  out.add("p", vec(p));
  out.add("tab", rkc::gtw(y, p, g, gl));
  out.add("tab0", rkc::gtw(y, p0, g, gl));
  if (!y.empty()) {
    out.add("roc", rkc::rocdf(rs, gl));
    long double u = 0;
    for (const rkc::Roc &r : rs) {
      double m = 0;
      for (std::size_t j = 0; j < r.fp.size(); ++j) {
        const double v = r.fp[j] + ratio * (r.np - r.tp[j]);
        if (j == 0 || v < m) m = v;
      }
      u += m;
    }
    const double con = rkc::pcost(y, p, ratio), un = static_cast<double>(u) / static_cast<double>(n);
    Node c = list();
    c.add("con", num(con));
    c.add("unc", num(un));
    c.add("price", num(con - un));
    c.df = true;
    out.add("cost", c);
  }
  return true;
}

// .rkroc(): the upper and lower hull chains (1-based, left to right) of
// the ROC points fp, tp by the monotone chain.
bool k_rkroc(const Node &a, Node &out, std::string &err) {
  rkc::Gp p;
  if (!getv(a, "fp", p.fp, err) || !getv(a, "tp", p.tp, err)) return false;
  if (p.fp.empty() || p.tp.size() != p.fp.size()) {
    err = "the false and true positive counts must agree in size.";
    return false;
  }
  p.u.assign(p.fp.size() - 1, 0.0);
  const rkc::Roc r = rkc::mkroc(p);
  std::vector<double> up, lo;
  for (std::size_t k : r.up) up.push_back(static_cast<double>(k + 1));
  for (std::size_t k : r.lo) lo.push_back(static_cast<double>(k + 1));
  out.add("up", ivec(up));
  out.add("lo", ivec(lo));
  return true;
}

// .rkhinv(): the least false positive count on the upper hull up
// (1-based) of the ROC points fp, tp at true positive count t: the points
// used (1-based), their weights and the count.
bool k_rkhinv(const Node &a, Node &out, std::string &err) {
  rkc::Roc r;
  std::vector<double> up;
  double t = 0;
  if (!getv(a, "fp", r.fp, err) || !getv(a, "tp", r.tp, err) || !getv(a, "up", up, err) ||
      !getd(a, "t", t, err, -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity())) {
    return false;
  }
  for (double k : up) {
    if (!(k >= 1 && k <= static_cast<double>(r.fp.size())) || r.tp.size() != r.fp.size()) {
      err = "the hull must index the ROC points.";
      return false;
    }
    r.up.push_back(static_cast<std::size_t>(k) - 1);
  }
  if (r.up.empty()) {
    err = "the hull must index the ROC points.";
    return false;
  }
  const rkc::Mx m = rkc::hinv(r, t);
  std::vector<double> i;
  for (std::size_t k : m.i) i.push_back(static_cast<double>(k + 1));
  out.add("i", ivec(i));
  out.add("w", vec(m.w));
  out.add("f", num(m.v));
  return true;
}

namespace rkc {

// R's plogis(v).
double plogis(double v) { return 1 / (1 + std::exp(-v)); }

// R's mean(): the long double sum over n, refined by a second pass.
double rmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double v : x) s += v;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double v : x) t += v - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// .rkls(): the mean weighted loss (logistic when lgt, else 0-1) of the
// scores z against the margins m (-1 or 1).
double sls(const double *z, std::size_t n, const std::vector<double> &m, const std::vector<double> &w, bool lgt) {
  long double s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double v = m[i] * z[i];
    const double l = lgt ? (v > 0 ? std::log1p(std::exp(-v)) : -v + std::log1p(std::exp(v))) : (v <= 0 ? 1.0 : 0.0);
    s += static_cast<long double>(w[i]) * l;
  }
  return static_cast<double>(s) / static_cast<double>(n);
}

// The settings of a fit.
struct Sa {
  double size, cmax, imax, c0;
  bool lgt;
};

// A fit: intercept b, points lam, objective, l1 size, lower bound.
struct Sf {
  double b = 0, obj = std::numeric_limits<double>::infinity(), l1 = std::numeric_limits<double>::infinity(),
         lower = 0;
  std::vector<double> lam;
};

// .rkbetter(): the incumbent best or the first least objective among ob
// (ties within 1e-12 relative broken by the least l1), made by mk.
template <class F>
void better(Sf &best, const std::vector<double> &ob, const std::vector<double> &l1, F mk) {
  double lo = std::numeric_limits<double>::infinity();
  for (double v : ob) lo = std::min(lo, v);
  const double tol = 1e-12 * std::max(1.0, std::fabs(lo));
  if (lo > best.obj + 1e-12 * std::max(1.0, std::fabs(best.obj))) return;
  std::size_t i = ob.size();
  for (std::size_t k = 0; k < ob.size(); ++k) {
    if (ob[k] <= lo + tol && (i == ob.size() || l1[k] < l1[i])) i = k;
  }
  if (lo < best.obj - 1e-12 * std::max(1.0, std::fabs(best.obj)) || l1[i] < best.l1) {
    best.obj = ob[i];
    best.l1 = l1[i];
    mk(i, best);
  }
}

// .rkenum(): every support up to size (combn order) and every set of
// nonzero points in [-cmax, cmax] (expand.grid order) and intercept in
// [-imax, imax]; x column-major n x d.
Sf senum(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
         const std::vector<double> &w, const Sa &a) {
  const int cm = static_cast<int>(a.cmax), im = static_cast<int>(a.imax);
  std::vector<double> vals;
  for (int v = -cm; v <= -1; ++v) vals.push_back(v);
  for (int v = 1; v <= cm; ++v) vals.push_back(v);
  Sf best;
  best.lam.assign(d, 0.0);
  const std::size_t smax = std::min(static_cast<std::size_t>(a.size), d);
  for (std::size_t s = 0; s <= smax; ++s) {
    std::size_t K = 1;
    for (std::size_t l = 0; l < s; ++l) K *= vals.size();
    std::vector<std::size_t> sup(s);
    for (std::size_t l = 0; l < s; ++l) sup[l] = l;
    while (true) {
      // the points of row r of the grid: digit l of r in base 2 cmax
      std::vector<double> z0(n * K, 0.0), l1k(K, 0.0);
      for (std::size_t r = 0; r < K; ++r) {
        std::size_t q = r;
        long double sa = 0;
        for (std::size_t l = 0; l < s; ++l) {
          const double kv = vals[q % vals.size()];
          q /= vals.size();
          sa += std::fabs(kv);
          for (std::size_t i = 0; i < n; ++i) z0[i + n * r] += x[i + n * sup[l]] * kv;
        }
        l1k[r] = static_cast<double>(sa);
      }
      for (int b = -im; b <= im; ++b) {
        std::vector<double> ob(K), l1(K), zc(n);
        for (std::size_t r = 0; r < K; ++r) {
          for (std::size_t i = 0; i < n; ++i) zc[i] = z0[i + n * r] + b;
          ob[r] = sls(zc.data(), n, m, w, a.lgt) + a.c0 * static_cast<double>(s);
          l1[r] = std::fabs(static_cast<double>(b)) + l1k[r];
        }
        better(best, ob, l1, [&](std::size_t i, Sf &f) {
          f.b = b;
          f.lam.assign(d, 0.0);
          std::size_t q = i;
          for (std::size_t l = 0; l < s; ++l) {
            f.lam[sup[l]] = vals[q % vals.size()];
            q /= vals.size();
          }
        });
      }
      // the next support in combn order
      std::size_t l = s;
      while (l > 0 && sup[l - 1] == d - s + l - 1) --l;
      if (l == 0) break;
      ++sup[l - 1];
      for (std::size_t k = l; k < s; ++k) sup[k] = sup[k - 1] + 1;
    }
  }
  return best;
}

// .rkrlx(): the logistic relaxation in the box |b| <= imax, |lam| <= cmax
// by coordinate descent; the point be, the loss f and the lower bound.
void srlx(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
          const std::vector<double> &w, double imax, double cmax, std::vector<double> &be, double &f, double &lb) {
  const std::size_t p = d + 1;
  auto xx = [&](std::size_t i, std::size_t j) { return j == 0 ? 1.0 : x[i + n * (j - 1)]; };
  std::vector<double> hi(p, cmax), z(n, 0.0), zn(n), pr(n);
  hi[0] = imax;
  be.assign(p, 0.0);
  const double nd = static_cast<double>(n);
  f = sls(z.data(), n, m, w, true);
  for (int it = 0; it < 500; ++it) {
    double mv = 0;
    for (std::size_t j = 0; j < p; ++j) {
      for (std::size_t i = 0; i < n; ++i) pr[i] = plogis(z[i]);
      long double sg = 0, sh = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const double xi = xx(i, j);
        sg += static_cast<long double>(w[i]) * (pr[i] - (m[i] + 1) / 2) * xi;
        sh += static_cast<long double>(w[i]) * pr[i] * (1 - pr[i]) * (static_cast<long double>(xi) * xi);
      }
      const double g = static_cast<double>(sg) / nd, h = static_cast<double>(sh) / nd;
      double st = g / (std::isnan(h) ? h : std::max(h, 1e-12));
      const double tl = 64 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::fabs(f));
      double nb = 0, fv = 0;
      for (int k = 0; k <= 30; ++k) {
        nb = std::min(hi[j], std::max(-hi[j], be[j] - st));
        for (std::size_t i = 0; i < n; ++i) zn[i] = z[i] + (nb - be[j]) * xx(i, j);
        fv = sls(zn.data(), n, m, w, true);
        if (fv <= f + tl) break;
        st = st / 2;
      }
      if (fv <= f + tl) {
        mv = std::max(mv, std::fabs(nb - be[j]));
        be[j] = nb;
        z.swap(zn);
        f = fv;
      }
    }
    if (mv < 1e-12) break;
  }
  for (std::size_t i = 0; i < n; ++i) pr[i] = plogis(z[i]);
  long double t = 0;
  for (std::size_t j = 0; j < p; ++j) {
    long double sg = 0;
    for (std::size_t i = 0; i < n; ++i) sg += static_cast<long double>(w[i]) * (pr[i] - (m[i] + 1) / 2) * xx(i, j);
    const double g = static_cast<double>(sg) / nd;
    t += g > 0 ? g * (-hi[j] - be[j]) : g * (hi[j] - be[j]);
  }
  lb = f + static_cast<double>(t);
}

// .rkdcd(): discrete coordinate descent from intercept b and points lam.
Sf sdcd(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &m,
        const std::vector<double> &w, const Sa &a, double b, const std::vector<double> &lam) {
  const std::size_t p = d + 1;
  auto xx = [&](std::size_t i, std::size_t j) { return j == 0 ? 1.0 : x[i + n * (j - 1)]; };
  std::vector<double> be(1, b), z(n, 0.0);
  be.insert(be.end(), lam.begin(), lam.end());
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < n; ++i) z[i] += be[j] * xx(i, j);
  }
  auto nnz = [&]() {
    double c = 0;
    for (std::size_t j = 1; j < p; ++j) c += be[j] != 0;
    return c;
  };
  double cur = sls(z.data(), n, m, w, a.lgt) + a.c0 * nnz();
  std::vector<double> zs(n);
  for (int it = 0; it < 100; ++it) {
    bool moved = false;
    for (std::size_t j = 0; j < p; ++j) {
      const int r = static_cast<int>(j == 0 ? a.imax : a.cmax);
      std::vector<double> v;
      const double nz = nnz();
      if (j > 0 && be[j] == 0 && nz >= a.size) {
        v.push_back(0);
      } else {
        for (int k = -r; k <= r; ++k) v.push_back(k);
      }
      std::size_t kb = v.size();
      double ob = 0;
      for (std::size_t k = 0; k < v.size(); ++k) {
        for (std::size_t i = 0; i < n; ++i) zs[i] = z[i] + xx(i, j) * (v[k] - be[j]);
        const double o = sls(zs.data(), n, m, w, a.lgt) +
                         a.c0 * (nz - ((j > 0 && be[j] != 0) ? 1 : 0) + (j > 0 ? 1 : 0) * (v[k] != 0 ? 1 : 0));
        if (!std::isnan(o) && (kb == v.size() || o < ob)) {
          ob = o;
          kb = k;
        }
      }
      if (kb < v.size() && ob < cur - 1e-12 * std::max(1.0, std::fabs(cur))) {
        for (std::size_t i = 0; i < n; ++i) z[i] = z[i] + xx(i, j) * (v[kb] - be[j]);
        be[j] = v[kb];
        cur = ob;
        moved = true;
      }
    }
    if (!moved) break;
  }
  Sf f;
  f.b = be[0];
  f.lam.assign(be.begin() + 1, be.end());
  f.obj = cur;
  return f;
}

// .rkslm1(): one fit, by enumeration (ex) or by the relaxation, rounding
// and descent; z the scores, loss and obj recomputed on them.
Sf slm1(const std::vector<double> &x, std::size_t n, std::size_t d, const std::vector<double> &y, const Sa &a,
        double wpos, bool ex, std::vector<double> &z, double &loss) {
  std::vector<double> m(n), w(n);
  for (std::size_t i = 0; i < n; ++i) {
    m[i] = 2 * y[i] - 1;
    w[i] = y[i] == 1 ? wpos : 1;
  }
  Sf r;
  if (ex) {
    r = senum(x, n, d, m, w, a);
    r.lower = r.obj;
  } else {
    std::vector<double> be;
    double f = 0, lb = 0;
    srlx(x, n, d, m, w, a.imax, a.cmax, be, f, lb);
    std::vector<std::size_t> o(d);
    for (std::size_t j = 0; j < d; ++j) o[j] = j;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) {
      return -std::fabs(be[u + 1]) < -std::fabs(be[v + 1]);
    });
    std::vector<double> l0(d, 0.0);
    for (std::size_t k = 0; k < std::min(static_cast<std::size_t>(a.size), d); ++k) {
      l0[o[k]] = std::nearbyint(be[o[k] + 1]);
    }
    r = sdcd(x, n, d, m, w, a, std::nearbyint(be[0]), l0);
    r.lower = a.lgt ? lb : kutil::nan();
  }
  z.assign(n, 0.0);
  for (std::size_t j = 0; j < d; ++j) {
    for (std::size_t i = 0; i < n; ++i) z[i] += x[i + n * j] * r.lam[j];
  }
  double nz = 0;
  for (std::size_t i = 0; i < n; ++i) z[i] = z[i] + r.b;
  for (double v : r.lam) nz += v != 0;
  loss = sls(z.data(), n, m, w, a.lgt);
  r.obj = loss + a.c0 * nz;
  return r;
}

// .rkauc(): the Mann-Whitney AUC of z for y (average ranks).
double sauc(const std::vector<double> &z, const std::vector<double> &y) {
  const std::size_t n = z.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) { return z[u] < z[v]; });
  std::vector<double> rk(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && z[o[j + 1]] == z[o[i]]) ++j;
    for (std::size_t k = i; k <= j; ++k) rk[o[k]] = static_cast<double>(i + j + 2) / 2;
    i = j + 1;
  }
  double np = 0, nn = 0;
  long double s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (y[i] == 1) {
      np += 1;
      s += rk[i];
    } else if (y[i] == 0) {
      nn += 1;
    }
  }
  return (static_cast<double>(s) - np * (np + 1) / 2) / (np * nn);
}

// .rkece(): the mean of |p_i - the share of y = 1 at the case's score|,
// scores grouped as R's factor() groups them (15 significant digits).
double sece(const std::vector<double> &z, const std::vector<double> &y, const std::vector<double> &p) {
  const std::size_t n = z.size();
  std::vector<std::string> key(n);
  char buf[64];
  for (std::size_t i = 0; i < n; ++i) {
    std::snprintf(buf, sizeof buf, "%.15g", z[i]);
    key[i] = buf;
  }
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) { return key[u] < key[v]; });
  std::vector<double> ob(n), d(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    std::vector<double> v;
    while (j < n && key[o[j]] == key[o[i]]) v.push_back(y[o[j++]]);
    const double mu = rmean(v);
    for (std::size_t k = i; k < j; ++k) ob[o[k]] = mu;
    i = j;
  }
  for (std::size_t i = 0; i < n; ++i) d[i] = std::fabs(p[i] - ob[i]);
  return rmean(d);
}

// The settings and data of a call: x (n x d), y, size, cmax, imax, c0,
// lgt.
bool sargs(const Node &a, Mat &x, std::vector<double> &y, Sa &s, std::string &err) {
  bool lgt = true;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getd(a, "size", s.size, err, 0, 1e9) ||
      !getd(a, "cmax", s.cmax, err, 1, 1e9) || !getd(a, "imax", s.imax, err, 0, 1e9) ||
      !getd(a, "c0", s.c0, err, 0, std::numeric_limits<double>::infinity()) || !getb(a, "lgt", lgt, err)) {
    return false;
  }
  s.lgt = lgt;
  if (y.size() != static_cast<std::size_t>(x.r)) {
    err = "`x` and `y` must agree in cases.";
    return false;
  }
  return true;
}

}  // namespace rkc

// rskslm(): the integer risk score of x (n x d) for y (0 or 1): by
// enumeration (ex) or the heuristic; its scores z, loss, objective and
// lower bound; the table of scores; AUC and (lgt) calibration error; and
// with fold (1..K) the cross-validated scores and their AUC and error
// (bad: the fold whose outside cases hold one outcome).
bool k_rkslm(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y, fold;
  rkc::Sa s;
  double wpos = 1;
  bool ex = false;
  if (!rkc::sargs(a, x, y, s, err) || !getd(a, "wpos", wpos, err, 0, std::numeric_limits<double>::infinity()) ||
      !getb(a, "ex", ex, err) || !getv(a, "fold", fold, err, false, true)) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(x.r), d = static_cast<std::size_t>(x.c);
  if (!fold.empty() && fold.size() != n) {
    err = "`fold` must have one fold per case.";
    return false;
  }
  std::vector<double> z;
  double loss = 0;
  const rkc::Sf r = rkc::slm1(x.v, n, d, y, s, wpos, ex, z, loss);
  std::vector<double> u(z);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> nn(u.size(), 0.0), ev(u.size(), 0.0), p(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), z[i]) - u.begin());
    nn[j] += 1;
    if (y[i] == 1) ev[j] += 1;
    p[i] = rkc::plogis(z[i]);
  }
  out.add("b", num(r.b));
  out.add("lam", vec(r.lam));
  out.add("z", vec(z));
  out.add("loss", num(loss));
  out.add("obj", num(r.obj));
  out.add("lower", num(r.lower));
  out.add("u", vec(u));
  out.add("n", ivec(nn));
  out.add("ev", ivec(ev));
  out.add("auc", num(rkc::sauc(z, y)));
  out.add("ece", num(s.lgt ? rkc::sece(z, y, p) : kutil::nan()));
  if (fold.empty()) return true;
  double K = 0;
  for (double f : fold) K = std::max(K, f);
  std::vector<double> zc(n, 0.0);
  for (double k = 1; k <= K; ++k) {
    std::vector<std::size_t> in, outk;
    for (std::size_t i = 0; i < n; ++i) (fold[i] == k ? in : outk).push_back(i);
    Mat xo(static_cast<int>(outk.size()), x.c);
    std::vector<double> yo;
    bool h0 = false, h1 = false;
    for (std::size_t q = 0; q < outk.size(); ++q) {
      for (int j = 0; j < x.c; ++j) xo(static_cast<int>(q), j) = x(static_cast<int>(outk[q]), j);
      yo.push_back(y[outk[q]]);
      (y[outk[q]] == 1 ? h1 : h0) = true;
    }
    if (!h0 || !h1) {
      out.add("bad", num(k));
      return true;
    }
    std::vector<double> zo;
    double lo = 0;
    const rkc::Sf f = rkc::slm1(xo.v, outk.size(), d, yo, s, wpos, ex, zo, lo);
    for (std::size_t i : in) {
      double v = 0;
      for (std::size_t j = 0; j < d; ++j) v += x(static_cast<int>(i), static_cast<int>(j)) * f.lam[j];
      zc[i] = v + f.b;
    }
  }
  std::vector<double> pc(n);
  for (std::size_t i = 0; i < n; ++i) pc[i] = rkc::plogis(zc[i]);
  out.add("cvz", vec(zc));
  out.add("cvauc", num(rkc::sauc(zc, y)));
  out.add("cvece", num(s.lgt ? rkc::sece(zc, y, pc) : kutil::nan()));
  return true;
}

// .rkauc(): the AUC of the scores z for y.
bool k_rkauc(const Node &a, Node &out, std::string &err) {
  std::vector<double> z, y;
  if (!getv(a, "z", z, err) || !getv(a, "y", y, err)) return false;
  if (y.size() != z.size()) {
    err = "the scores and outcomes must agree in size.";
    return false;
  }
  out.add("v", num(rkc::sauc(z, y)));
  return true;
}

// .rkece(): the calibration error of the probabilities p at the scores z.
bool k_rkece(const Node &a, Node &out, std::string &err) {
  std::vector<double> z, y, p;
  if (!getv(a, "z", z, err) || !getv(a, "y", y, err) || !getv(a, "p", p, err)) return false;
  if (y.size() != z.size() || p.size() != z.size()) {
    err = "the scores, outcomes and probabilities must agree in size.";
    return false;
  }
  out.add("v", num(rkc::sece(z, y, p)));
  return true;
}

// .rkrlx(): the logistic relaxation of x (n x d) with margins m and
// weights w in the box of imax and cmax.
bool k_rkrlx(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> m, w, be;
  double imax = 0, cmax = 0, f = 0, lb = 0;
  if (!getm(a, "x", x, err) || !getv(a, "m", m, err) || !getv(a, "w", w, err) ||
      !getd(a, "imax", imax, err, 0, std::numeric_limits<double>::infinity()) ||
      !getd(a, "cmax", cmax, err, 0, std::numeric_limits<double>::infinity())) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(x.r);
  if (m.size() != n || w.size() != n) {
    err = "`x`, the margins and the weights must agree in cases.";
    return false;
  }
  rkc::srlx(x.v, n, static_cast<std::size_t>(x.c), m, w, imax, cmax, be, f, lb);
  out.add("be", vec(be));
  out.add("f", num(f));
  out.add("lower", num(lb));
  return true;
}

namespace rvk {

using Vd = std::vector<double>;
using Vi = std::vector<std::size_t>;

// R's sum(): accumulated in long double.
double lsum(const Vd &x) {
  long double s = 0;
  for (double v : x) s += v;
  return static_cast<double>(s);
}

// sort(unique(x)) and match(x, u) (from 0).
Vd uniq(const Vd &x, Vi &j) {
  Vd u(x);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  j.resize(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) {
    j[i] = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin());
  }
  return u;
}

// .evtab(): the sums of w at the positions j (rowsum(), in double).
Vd tab(const Vi &j, const Vd &w, std::size_t J) {
  Vd r(J, 0.0);
  for (std::size_t i = 0; i < j.size(); ++i) r[j[i]] += w[i];
  return r;
}

// cumsum() and cumprod(): long double running values.
Vd csum(const Vd &x) {
  Vd r(x.size());
  long double s = 0;
  for (std::size_t i = 0; i < x.size(); ++i) r[i] = static_cast<double>(s += x[i]);
  return r;
}

double plg(double x) { return 1 / (1 + std::exp(-x)); }
double qlg(double p) { return std::log(p / (1 - p)); }

// .rvpsi()
struct Psi {
  Vd v;
  double auc = 0, m = 0, n = 0;
};
Psi psi(const Vd &s, const Vd &y, const Vd &w) {
  Vi j;
  const Vd u = uniq(s, j);
  const std::size_t U = u.size();
  Vd wy(s.size()), wn(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    wy[i] = w[i] * y[i];
    wn[i] = w[i] * (1 - y[i]);
  }
  const Vd a = tab(j, wy, U), b = tab(j, wn, U), ca = csum(a), cb = csum(b);
  Psi r;
  r.m = lsum(a);
  r.n = lsum(b);
  Vd v10(U), v01(U), av(U);
  for (std::size_t k = 0; k < U; ++k) {
    v10[k] = (cb[k] - b[k] / 2) / r.n;
    v01[k] = (r.m - ca[k] + a[k] / 2) / r.m;
    av[k] = a[k] * v10[k];
  }
  r.auc = lsum(av) / r.m;
  r.v.resize(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) r.v[i] = y[i] == 1 ? v10[j[i]] : v01[j[i]];
  return r;
}

// .rvvar()
double var(const Vd &v, double est, const Vd &y, const Vd &w, double m, double n) {
  if (m <= 1 || n <= 1) return kutil::nan();
  Vd e1, e0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double d = v[i] - est;
    (y[i] == 1 ? e1 : e0).push_back(w[i] * (d * d));
  }
  return lsum(e1) / (m - 1) / m + lsum(e0) / (n - 1) / n;
}

// .rvcp(): the exact interval of x in n (NA where n is 0).
void cp(double x, double n, double lv, double &lo, double &hi) {
  const double a = 1 - lv;
  if (!(n > 0)) {
    lo = hi = kutil::nan();
    return;
  }
  lo = x > 0 ? clab_qbeta(a / 2, x, n - x + 1, 1) : 0;
  hi = x < n ? clab_qbeta(1 - a / 2, x + 1, n - x, 1) : 1;
}

// .rvbin(): bins from 0.
Vi bin(const Vd &s, const Vd &w, double bins) {
  Vi j;
  const Vd u = uniq(s, j);
  if (static_cast<double>(u.size()) <= bins) return j;
  const Vd cw = csum(tab(j, w, u.size()));
  Vi m(u.size());
  double last = 0;
  std::size_t nb = 0;
  for (std::size_t k = 0; k < u.size(); ++k) {
    const double b = std::min(std::max(std::ceil(bins * cw[k] / cw.back() - 1e-9), 1.0), bins);
    // b rises with k: match(b, unique(b)) counts its changes
    if (k > 0 && b != last) ++nb;
    last = b;
    m[k] = nb;
  }
  Vi r(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) r[i] = m[j[i]];
  return r;
}

// .rvtab() into the frame columns: pred holds the sum of w s, which R
// divides by n (so an empty band keeps R's NaN).
struct Tab {
  Vd g, bin, n, ev, sp, lo, hi;
};
void rtab(const Vi &b, const Vd &s, const Vd &y, const Vd &w, double lv, std::size_t nb, double gi, Tab &t) {
  Vd wy(w.size()), ws(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) {
    wy[i] = w[i] * y[i];
    ws[i] = w[i] * s[i];
  }
  const Vd n = tab(b, w, nb), ev = tab(b, wy, nb), sp = tab(b, ws, nb);
  for (std::size_t k = 0; k < nb; ++k) {
    double lo, hi;
    cp(ev[k], n[k], lv, lo, hi);
    t.g.push_back(gi);
    t.bin.push_back(static_cast<double>(k + 1));
    t.n.push_back(n[k]);
    t.ev.push_back(ev[k]);
    t.sp.push_back(sp[k]);
    t.lo.push_back(lo);
    t.hi.push_back(hi);
  }
}

// .evinv(): chol() and chol2inv() as LAPACK's dpotrf and dpotri (dtrti2,
// dlauu2) do them; false when not finite or not positive definite.
bool spdinv(const Mat &a, Mat &v) {
  for (double x : a.v) {
    if (!std::isfinite(x)) return false;
  }
  Mat u;
  if (!chol(a, u)) return false;
  const int p = a.r;
  for (int j = 0; j < p; ++j) {
    u(j, j) = 1 / u(j, j);
    const double ajj = -u(j, j);
    for (int k = 0; k < j; ++k) {
      const double t = u(k, j);
      for (int i = 0; i < k; ++i) u(i, j) += t * u(i, k);
      u(k, j) *= u(k, k);
    }
    for (int i = 0; i < j; ++i) u(i, j) *= ajj;
  }
  for (int i = 0; i < p; ++i) {
    const double aii = u(i, i);
    if (i < p - 1) {
      double d = 0;
      for (int k = i; k < p; ++k) d += u(i, k) * u(i, k);
      u(i, i) = d;
      // dgemv: y = aii y first, then the columns added in turn
      for (int r = 0; r < i; ++r) {
        double t = aii * u(r, i);
        for (int k = i + 1; k < p; ++k) t += u(i, k) * u(r, k);
        u(r, i) = t;
      }
    } else {
      for (int r = 0; r <= i; ++r) u(r, i) *= aii;
    }
  }
  v = Mat(p, p);
  for (int i = 0; i < p; ++i) {
    kutil::intr(static_cast<double>(p));
    for (int j = i; j < p; ++j) v(i, j) = v(j, i) = u(i, j);
  }
  return true;
}

// .rvlgt(): Newton-Raphson for the logistic regression of y on X with
// offset off and counts w; false with no finite maximum.
bool lgt(const Mat &X, const Vd &y, const Vd &w, const Vd &off, Vd &b, Mat &v) {
  const int n = X.r, p = X.c;
  b.assign(static_cast<std::size_t>(p), 0.0);
  for (int it = 0; it < 100; ++it) {
    Vd wv(static_cast<std::size_t>(n)), r(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      double eta = 0;
      for (int j = 0; j < p; ++j) eta += X(i, j) * b[static_cast<std::size_t>(j)];
      const double pr = plg(off[static_cast<std::size_t>(i)] + eta);
      wv[static_cast<std::size_t>(i)] = w[static_cast<std::size_t>(i)] * pr * (1 - pr);
      r[static_cast<std::size_t>(i)] = w[static_cast<std::size_t>(i)] * (y[static_cast<std::size_t>(i)] - pr);
    }
    Mat I(p, p);
    Vd g(static_cast<std::size_t>(p), 0.0);
    for (int j = 0; j < p; ++j) {
      kutil::intr(static_cast<double>(p));
      for (int k = 0; k < p; ++k) {
        double t = 0;
        for (int i = 0; i < n; ++i) t += X(i, j) * wv[static_cast<std::size_t>(i)] * X(i, k);
        I(j, k) = t;
      }
      double t = 0;
      for (int i = 0; i < n; ++i) t += X(i, j) * r[static_cast<std::size_t>(i)];
      g[static_cast<std::size_t>(j)] = t;
    }
    if (!spdinv(I, v)) return false;
    double mx = 0;
    bool fin = true;
    for (int j = 0; j < p; ++j) {
      double st = 0;
      for (int k = 0; k < p; ++k) st += v(j, k) * g[static_cast<std::size_t>(k)];
      b[static_cast<std::size_t>(j)] += st;
      mx = std::max(mx, std::fabs(st));
    }
    for (double x : b) fin = fin && std::isfinite(x) && std::fabs(x) <= 30;
    if (!fin) return false;
    if (mx < 1e-10) return true;
  }
  return false;
}

// .rvam(): count, mean and standard error of alt in bin j of b for the
// rows of group k (0: all).
void am(const Vd &w0, const Vd &a0, const Vd &g, const Vi &b, double k, std::size_t j, double &n, double &m,
        double &se) {
  Vd w, wa;
  Vd a;
  for (std::size_t i = 0; i < w0.size(); ++i) {
    if (b[i] != j || !(k == 0 || g[i] == k)) continue;
    w.push_back(w0[i]);
    a.push_back(a0[i]);
    wa.push_back(w0[i] * a0[i]);
  }
  n = lsum(w);
  m = n > 0 ? lsum(wa) / n : kutil::nan();
  Vd e(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) e[i] = w[i] * ((a[i] - m) * (a[i] - m));
  se = n > 1 ? std::sqrt(lsum(e) / (n - 1) / n) : kutil::nan();
}

Node df() {
  Node d = list();
  d.df = true;
  return d;
}

// The labels of the group indices gi (0: all).
Node labs(const Vd &gi, const std::vector<std::string> &lab) {
  std::vector<std::string> s;
  for (double x : gi) s.push_back(lab[static_cast<std::size_t>(x)]);
  return strs(s);
}

}  // namespace rvk

// .rvhor(): the inverse of the Kaplan-Meier probability of staying
// uncensored, events before censorings at one time, at min(t, at) for
// each row.
bool k_rvipcw(const Node &a, Node &out, std::string &err) {
  using rvk::Vd;
  Vd t, e, w;
  double at = 0;
  if (!getv(a, "t", t, err) || !getv(a, "e", e, err) || !getv(a, "w", w, err) ||
      !getd(a, "at", at, err, 0, std::numeric_limits<double>::infinity())) {
    return false;
  }
  const std::size_t n = t.size();
  if (e.size() != n || w.size() != n) {
    err = "`t`, `e` and `w` must agree in size.";
    return false;
  }
  Vd tc, wc;
  for (std::size_t i = 0; i < n; ++i) {
    if (e[i] == 0) {
      tc.push_back(t[i]);
      wc.push_back(w[i]);
    }
  }
  rvk::Vi jc;
  const Vd cs = rvk::uniq(tc, jc);
  const std::size_t C = cs.size();
  const Vd m = rvk::tab(jc, wc, C);
  rvk::Vi o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&t](std::size_t p, std::size_t q) { return t[p] < t[q]; });
  Vd ts(n), wo(n);
  for (std::size_t i = 0; i < n; ++i) {
    ts[i] = t[o[i]];
    wo[i] = w[o[i]];
  }
  Vd cw = rvk::csum(wo);
  cw.insert(cw.begin(), 0.0);
  rvk::Vi ji;
  Vd wi;
  for (std::size_t i = 0; i < n; ++i) {
    const auto it = std::lower_bound(cs.begin(), cs.end(), t[i]);
    if (e[i] == 1 && it != cs.end() && *it == t[i]) {
      ji.push_back(static_cast<std::size_t>(it - cs.begin()));
      wi.push_back(w[i]);
    }
  }
  const Vd ie = rvk::tab(ji, wi, C);
  const double W = rvk::lsum(w);
  Vd g(C + 1);
  long double pr = 1;
  g[0] = 1;
  for (std::size_t q = 0; q < C; ++q) {
    const double lt = cw[static_cast<std::size_t>(std::lower_bound(ts.begin(), ts.end(), cs[q]) - ts.begin())];
    const double nr = W - lt - ie[q];
    g[q + 1] = static_cast<double>(pr *= 1 - m[q] / nr);
  }
  auto gm = [&](double u) { return g[static_cast<std::size_t>(std::lower_bound(cs.begin(), cs.end(), u) - cs.begin())]; };
  Vd hw(n);
  for (std::size_t i = 0; i < n; ++i) hw[i] = e[i] == 1 && t[i] <= at ? 1 / gm(t[i]) : 1 / gm(at);
  out.add("hw", vec(hw));
  return true;
}

// rskval(): every measure of the rows s, y, w (the scores, outcomes and
// weights), for all and for each group g (1..K, labels glev): the area
// and its variance, the paired comparison with s2, the table of the
// bins, the classification at each cut, the bands cut at cuts, and with
// prob the Brier score and the calibration; with alt the other measure
// in the bins of all. Ratios that can be 0/0 are left for R (NaN).
bool k_rvstat(const Node &a, Node &out, std::string &err) {
  using rvk::Vd;
  using rvk::Vi;
  const double inf = std::numeric_limits<double>::infinity();
  Vd s, y, w, g, s2, al, cut, cuts;
  double bins = 10, cost = 1, z = 0, lv = 0;
  bool prob = false;
  if (!getv(a, "s", s, err) || !getv(a, "y", y, err) || !getv(a, "w", w, err) || !getv(a, "g", g, err) ||
      !getv(a, "s2", s2, err, false, true) || !getv(a, "alt", al, err, false, true) || !getb(a, "prob", prob, err) ||
      !getd(a, "bins", bins, err, 2, inf) || !getv(a, "cut", cut, err, false, true) ||
      !getv(a, "cuts", cuts, err, false, true) || !getd(a, "cost", cost, err, 0, inf) ||
      !getd(a, "z", z, err, 0, inf) || !getd(a, "level", lv, err, 0, 1)) {
    return false;
  }
  const std::size_t n = s.size();
  if (y.size() != n || w.size() != n || g.size() != n || (!s2.empty() && s2.size() != n) ||
      (!al.empty() && al.size() != n)) {
    err = "`s`, `y`, `w`, `g`, `s2` and `alt` must agree in size.";
    return false;
  }
  std::vector<std::string> lab{"all"};
  if (const Node *gl = a.at("glev")) lab.insert(lab.end(), gl->s.begin(), gl->s.end());
  const std::size_t K = lab.size() - 1;
  const double nan = kutil::nan();
  // the frames' columns, with the group index (0: all)
  Vd ag, an, an1, an0, auc, ase, alo, ahi, avar, sws;
  Vd pg, p1, p2, pd, pse;
  rvk::Tab tb, bd;
  Vd hg, hc, htp, hfp, htn, hfn, hci[8], hce;
  Vd rg, rbs, rrel, rres, runc, rzero, rsc;
  Vd cg, cv[9], coe, cece, cmce, chl, chldf, chlp;
  for (std::size_t gk = 0; gk <= K; ++gk) {
    const double gi = static_cast<double>(gk);
    Vd S, Y, W, S2, wy, ws;
    for (std::size_t i = 0; i < n; ++i) {
      if (gk > 0 && g[i] != gi) continue;
      S.push_back(s[i]);
      Y.push_back(y[i]);
      W.push_back(w[i]);
      wy.push_back(w[i] * y[i]);
      ws.push_back(w[i] * s[i]);
      if (!s2.empty()) S2.push_back(s2[i]);
    }
    const std::size_t m = S.size();
    const double n1 = rvk::lsum(wy), N = rvk::lsum(W), n0 = N - n1;
    const bool both = n1 > 0 && n0 > 0;
    rvk::Psi ps;
    double est = nan, v = nan, lo = nan, hi = nan;
    if (both) {
      ps = rvk::psi(S, Y, W);
      est = ps.auc;
      v = rvk::var(ps.v, est, Y, W, n1, n0);
    }
    const double se = std::sqrt(v);
    if (!std::isnan(est) && !std::isnan(se) && est > 0 && est < 1) {
      const double h = z * se / (est * (1 - est));
      lo = rvk::plg(rvk::qlg(est) + -h);
      hi = rvk::plg(rvk::qlg(est) + h);
    }
    ag.push_back(gi);
    an.push_back(N);
    an1.push_back(n1);
    an0.push_back(n0);
    auc.push_back(est);
    ase.push_back(se);
    alo.push_back(lo);
    ahi.push_back(hi);
    avar.push_back(v);
    sws.push_back(rvk::lsum(ws));
    if (!s2.empty()) {
      double r[4] = {nan, nan, nan, nan};
      if (both) {
        const rvk::Psi q = rvk::psi(S2, Y, W);
        Vd dv(m);
        for (std::size_t i = 0; i < m; ++i) dv[i] = ps.v[i] - q.v[i];
        r[0] = ps.auc;
        r[1] = q.auc;
        r[2] = ps.auc - q.auc;
        r[3] = std::sqrt(rvk::var(dv, r[2], Y, W, ps.m, ps.n));
      }
      pg.push_back(gi);
      p1.push_back(r[0]);
      p2.push_back(r[1]);
      pd.push_back(r[2]);
      pse.push_back(r[3]);
    }
    const Vi b = rvk::bin(S, W, bins);
    std::size_t nb = 0;
    for (std::size_t k : b) nb = std::max(nb, k + 1);
    const std::size_t t0 = tb.n.size();
    rvk::rtab(b, S, Y, W, lv, nb, gi, tb);
    for (double k : cut) {
      Vd q[4];
      for (std::size_t i = 0; i < m; ++i) {
        const bool pos = S[i] > k;
        q[pos ? (Y[i] == 1 ? 0 : 1) : (Y[i] == 0 ? 2 : 3)].push_back(W[i]);
      }
      const double tp = rvk::lsum(q[0]), fp = rvk::lsum(q[1]), tn = rvk::lsum(q[2]), fn = rvk::lsum(q[3]);
      const double xs[4] = {tp, tn, tp, tn}, ns[4] = {tp + fn, tn + fp, tp + fp, tn + fn};
      for (int c = 0; c < 4; ++c) {
        double l, h;
        rvk::cp(xs[c], ns[c], lv, l, h);
        hci[2 * c].push_back(l);
        hci[2 * c + 1].push_back(h);
      }
      hg.push_back(gi);
      hc.push_back(k);
      htp.push_back(tp);
      hfp.push_back(fp);
      htn.push_back(tn);
      hfn.push_back(fn);
      hce.push_back((cost * fn + fp) / (cost * (tp + fn) + fp + tn));
    }
    if (!cuts.empty()) {
      Vi bc(m);
      for (std::size_t i = 0; i < m; ++i) {
        bc[i] = static_cast<std::size_t>(std::lower_bound(cuts.begin(), cuts.end(), S[i]) - cuts.begin());
      }
      rvk::rtab(bc, S, Y, W, lv, cuts.size() + 1, gi, bd);
    }
    if (!prob) continue;
    // .rvbrier() and .rvcal() on the bins
    Vd pr(nb), ob(nb), e2(m), r1(nb), r2(nb), gp(nb), ng(nb), hl(nb);
    const double o = n1 / N;
    for (std::size_t i = 0; i < m; ++i) {
      const double d = S[i] - Y[i];
      e2[i] = W[i] * (d * d);
    }
    double mce = -inf;
    for (std::size_t k = 0; k < nb; ++k) {
      const double nk = tb.n[t0 + k], ek = tb.ev[t0 + k];
      pr[k] = tb.sp[t0 + k] / nk;
      ob[k] = ek / nk;
      r1[k] = nk * ((pr[k] - ob[k]) * (pr[k] - ob[k]));
      r2[k] = nk * ((ob[k] - o) * (ob[k] - o));
      gp[k] = std::fabs(ob[k] - pr[k]);
      ng[k] = nk * gp[k];
      mce = std::isnan(gp[k]) || std::isnan(mce) ? nan : std::max(mce, gp[k]);
      const double E = nk * pr[k];
      hl[k] = E > 0 && pr[k] < 1 ? (ek - E) * (ek - E) / (E * (1 - pr[k])) : (ek == E ? 0 : inf);
    }
    const double bs = rvk::lsum(e2) / N, unc = o * (1 - o);
    rg.push_back(gi);
    rbs.push_back(bs);
    rrel.push_back(rvk::lsum(r1) / N);
    rres.push_back(rvk::lsum(r2) / N);
    runc.push_back(unc);
    rzero.push_back(o);
    rsc.push_back(unc > 0 ? 1 - bs / unc : nan);
    double c9[9] = {nan, nan, nan, nan, nan, nan, nan, nan, nan};
    bool in = true;
    for (double x : S) in = in && x > 0 && x < 1;
    if (in) {
      Mat X(static_cast<int>(m), 2), one(static_cast<int>(m), 1, 1.0);
      Vd lp(m), zero(m, 0.0), bb;
      for (std::size_t i = 0; i < m; ++i) {
        lp[i] = rvk::qlg(S[i]);
        X(static_cast<int>(i), 0) = 1;
        X(static_cast<int>(i), 1) = lp[i];
      }
      Mat vb;
      if (rvk::lgt(X, Y, W, zero, bb, vb)) {
        const double s0 = std::sqrt(vb(0, 0)), s1 = std::sqrt(vb(1, 1));
        const double r[6] = {bb[0] + 0 * s0, bb[0] + -z * s0, bb[0] + z * s0,
                             bb[1] + 0 * s1, bb[1] + -z * s1, bb[1] + z * s1};
        std::copy(r, r + 6, c9);
      }
      if (rvk::lgt(one, Y, W, lp, bb, vb)) {
        const double sq = std::sqrt(vb(0, 0));
        c9[6] = bb[0] + 0 * sq;
        c9[7] = bb[0] + -z * sq;
        c9[8] = bb[0] + z * sq;
      }
    }
    const double dfh = static_cast<double>(nb) - 2, h = rvk::lsum(hl);
    cg.push_back(gi);
    for (int k = 0; k < 9; ++k) cv[k].push_back(c9[k]);
    coe.push_back(n1);
    cece.push_back(rvk::lsum(ng) / N);
    cmce.push_back(mce);
    chl.push_back(h);
    chldf.push_back(dfh);
    chlp.push_back(dfh >= 1 ? clab_pchisq(h, dfh, 0) : nan);
  }
  Node fa = rvk::df();
  fa.add("grp", rvk::labs(ag, lab));
  fa.add("n", vec(an));
  fa.add("n1", vec(an1));
  fa.add("n0", vec(an0));
  fa.add("auc", vec(auc));
  fa.add("se", vec(ase));
  fa.add("lo", vec(alo));
  fa.add("hi", vec(ahi));
  fa.add("var", vec(avar));
  out.add("auc", fa);
  if (!s2.empty()) {
    Node f = rvk::df();
    f.add("grp", rvk::labs(pg, lab));
    f.add("auc1", vec(p1));
    f.add("auc2", vec(p2));
    f.add("dif", vec(pd));
    f.add("se", vec(pse));
    out.add("pair", f);
  }
  auto tnode = [&](const rvk::Tab &t, const char *bn) {
    Node f = rvk::df();
    f.add("grp", rvk::labs(t.g, lab));
    f.add(bn, ivec(t.bin));
    f.add("n", vec(t.n));
    f.add("events", vec(t.ev));
    f.add("pred", vec(t.sp));
    f.add("obs", vec(t.ev));
    f.add("lo", vec(t.lo));
    f.add("hi", vec(t.hi));
    return f;
  };
  out.add("tab", tnode(tb, "bin"));
  if (!cuts.empty()) out.add("band", tnode(bd, "band"));
  if (!cut.empty()) {
    static const char *nm[8] = {"senslo", "senshi", "speclo", "spechi", "ppvlo", "ppvhi", "npvlo", "npvhi"};
    static const char *rt[4] = {"sens", "spec", "ppv", "npv"};
    Node f = rvk::df();
    f.add("grp", rvk::labs(hg, lab));
    f.add("cut", vec(hc));
    f.add("tp", vec(htp));
    f.add("fp", vec(hfp));
    f.add("tn", vec(htn));
    f.add("fn", vec(hfn));
    for (int c = 0; c < 4; ++c) {
      f.add(rt[c], vec(Vd(hc.size(), 0.0)));
      f.add(nm[2 * c], vec(hci[2 * c]));
      f.add(nm[2 * c + 1], vec(hci[2 * c + 1]));
    }
    f.add("cerr", vec(hce));
    out.add("thr", f);
  }
  if (prob) {
    Node f = rvk::df();
    f.add("grp", rvk::labs(rg, lab));
    f.add("brier", vec(rbs));
    f.add("rel", vec(rrel));
    f.add("res", vec(rres));
    f.add("unc", vec(runc));
    f.add("zero", vec(rzero));
    f.add("scaled", vec(rsc));
    out.add("brier", f);
    static const char *nm[9] = {"int", "intlo", "inthi", "slope", "slopelo", "slopehi", "citl", "citllo", "citlhi"};
    Node c = rvk::df();
    c.add("grp", rvk::labs(cg, lab));
    for (int k = 0; k < 9; ++k) c.add(nm[k], vec(cv[k]));
    c.add("oe", vec(coe));
    c.add("ece", vec(cece));
    c.add("mce", vec(cmce));
    c.add("hl", vec(chl));
    c.add("hldf", vec(chldf));
    c.add("hlp", vec(chlp));
    out.add("cal", c);
  }
  out.add("sws", vec(sws));
  if (al.empty()) return true;
  // .rvalt() and .rvaltd(): the bins of the score for all cases
  const Vi b = rvk::bin(s, w, bins);
  std::size_t nb = 0;
  for (std::size_t k : b) nb = std::max(nb, k + 1);
  std::vector<Vd> N(K + 1, Vd(nb)), M(K + 1, Vd(nb)), SE(K + 1, Vd(nb));
  Vd xg, xb, xn, xm, xs, xl, xh;
  for (std::size_t k = 0; k <= K; ++k) {
    for (std::size_t j = 0; j < nb; ++j) {
      rvk::am(w, al, g, b, static_cast<double>(k), j, N[k][j], M[k][j], SE[k][j]);
      xg.push_back(static_cast<double>(k));
      xb.push_back(static_cast<double>(j + 1));
      xn.push_back(N[k][j]);
      xm.push_back(M[k][j]);
      xs.push_back(SE[k][j]);
      xl.push_back(M[k][j] - z * SE[k][j]);
      xh.push_back(M[k][j] + z * SE[k][j]);
    }
  }
  Node f = rvk::df();
  f.add("grp", rvk::labs(xg, lab));
  f.add("bin", ivec(xb));
  f.add("n", vec(xn));
  f.add("mean", vec(xm));
  f.add("se", vec(xs));
  f.add("lo", vec(xl));
  f.add("hi", vec(xh));
  out.add("alt", f);
  if (K < 2) return true;
  Vd db, g1, g2, dd, ds;
  for (std::size_t i = 1; i <= K; ++i) {
    for (std::size_t k = i + 1; k <= K; ++k) {
      for (std::size_t j = 0; j < nb; ++j) {
        db.push_back(static_cast<double>(j + 1));
        g1.push_back(static_cast<double>(i));
        g2.push_back(static_cast<double>(k));
        dd.push_back(M[i][j] - M[k][j]);
        ds.push_back(std::sqrt(SE[i][j] * SE[i][j] + SE[k][j] * SE[k][j]));
      }
    }
  }
  Node e = rvk::df();
  e.add("bin", ivec(db));
  e.add("g1", rvk::labs(g1, lab));
  e.add("g2", rvk::labs(g2, lab));
  e.add("dif", vec(dd));
  e.add("se", vec(ds));
  out.add("altdif", e);
  return true;
}

// R's qbinom(): the least k with pbinom(k) >= p (1 - 64 eps), by bisection.
double rqbinom(double p, double n, double pr) {
  const double t = p * (1 - 64 * std::numeric_limits<double>::epsilon());
  double lo = 0, hi = n;
  if (clab_pbinom(0, n, pr, 1) >= t) return 0;
  while (hi - lo > 1) {
    const double m = std::floor((lo + hi) / 2);
    if (clab_pbinom(m, n, pr, 1) >= t) {
      hi = m;
    } else {
      lo = m;
    }
  }
  return hi;
}

double rquant(const std::vector<double> &v, double p, int type) {
  const double n = static_cast<double>(v.size());
  if (type == 7) {
    const double index = 1 + std::max(n - 1, 0.0) * p;
    const double lo = std::floor(index), hi = std::ceil(index);
    double q = v[static_cast<std::size_t>(lo) - 1];
    const double xh = v[static_cast<std::size_t>(hi) - 1];
    if (index > lo && xh != q) {
      const double h = index - lo;
      q = (1 - h) * q + h * xh;
    }
    return q;
  }
  const double fuzz = 4 * std::numeric_limits<double>::epsilon();
  const double nppm = n * p;
  const double j = std::floor(nppm * (1 + fuzz));
  const bool h = nppm > j;
  // x padded as c(x1, x1, x, xn, xn): element j + 2 (from 1) is x_(j), x_(0) = x1
  auto at = [&](double k) {
    if (k < 1) return v.front();
    if (k > n) return v.back();
    return v[static_cast<std::size_t>(k) - 1];
  };
  return h ? at(j + 1) : at(j);
}

Rtq rtq(const std::vector<double> &v, double p, int type, double a) {
  const double m = static_cast<double>(v.size());
  Rtq r;
  r.l = rqbinom(a / 2, m, p);
  r.u = rqbinom(1 - a / 2, m, p) + 1;
  r.q = rquant(v, p, type);
  r.lo = r.l >= 1 ? v[static_cast<std::size_t>(r.l) - 1] : kutil::nan();
  r.hi = r.u <= m ? v[static_cast<std::size_t>(r.u) - 1] : kutil::nan();
  r.cover = clab_pbinom(r.u - 1, m, p, 1) - (r.l >= 1 ? clab_pbinom(r.l - 1, m, p, 1) : 0);
  return r;
}

void rtshr(const std::vector<double> &v, double tgt, double a, double &k, double &lo, double &hi) {
  const double m = static_cast<double>(v.size());
  k = 0;
  for (double y : v) k += y <= tgt ? 1 : 0;
  lo = k == 0 ? 0 : clab_qbeta(a / 2, k, m - k + 1, 1);
  hi = k == m ? 1 : clab_qbeta(1 - a / 2, k + 1, m - k, 1);
}

// rtpct(): for each group (codes g, 1..K, of the labels lev) the
// percentiles p of the sorted times with their distribution-free
// intervals at 1 - a, and with tgt the share within tgt.
bool k_rtpq(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, g, p, tg;
  double type = 7, al = 0.05;
  if (!getv(a, "x", x, err) || !getv(a, "g", g, err) || !getv(a, "p", p, err) ||
      !getv(a, "tgt", tg, err, false, true) || !getd(a, "type", type, err, 1, 7) || !getd(a, "a", al, err, 0, 1)) {
    return false;
  }
  if (g.size() != x.size()) {
    err = "`x` and `g` must agree in size.";
    return false;
  }
  std::vector<std::string> lev;
  if (const Node *l = a.at("lev")) lev = l->s;
  std::vector<std::string> rg, tg2;
  std::vector<double> rp, rn, rq, rlo, rhi, rl, ru, rc, tn, tk, ts, tlo, thi;
  for (std::size_t k = 0; k < lev.size(); ++k) {
    std::vector<double> v;
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (g[i] == static_cast<double>(k + 1)) v.push_back(x[i]);
    }
    std::sort(v.begin(), v.end());
    for (double pk : p) {
      const Rtq r = rtq(v, pk, static_cast<int>(type), al);
      rg.push_back(lev[k]);
      rp.push_back(pk);
      rn.push_back(static_cast<double>(v.size()));
      rq.push_back(r.q);
      rlo.push_back(r.lo);
      rhi.push_back(r.hi);
      rl.push_back(r.l);
      ru.push_back(r.u);
      rc.push_back(r.cover);
    }
    if (tg.empty()) continue;
    double kk, lo, hi;
    rtshr(v, tg[0], al, kk, lo, hi);
    tg2.push_back(lev[k]);
    tn.push_back(static_cast<double>(v.size()));
    tk.push_back(kk);
    ts.push_back(kk / static_cast<double>(v.size()));
    tlo.push_back(lo);
    thi.push_back(hi);
  }
  Node t = list();
  t.df = true;
  t.add("grp", strs(rg));
  t.add("p", vec(rp));
  t.add("n", ivec(rn));
  t.add("q", vec(rq));
  t.add("lo", vec(rlo));
  t.add("hi", vec(rhi));
  t.add("l", vec(rl));
  t.add("u", vec(ru));
  t.add("cover", vec(rc));
  out.add("tab", t);
  if (tg.empty()) return true;
  Node s = list();
  s.df = true;
  s.add("grp", strs(tg2));
  s.add("n", ivec(tn));
  s.add("k", ivec(tk));
  s.add("share", vec(ts));
  s.add("lo", vec(tlo));
  s.add("hi", vec(thi));
  out.add("tgt", s);
  return true;
}

namespace {

// log C(a, b) from log-gamma, -Inf outside 0..b..a.
double rnlch(double a, double b) {
  if (b < 0 || b > a) return -std::numeric_limits<double>::infinity();
  return std::lgamma(a + 1) - std::lgamma(b + 1) - std::lgamma(a - b + 1);
}

}  // namespace

Rns runst(int type, double n1, double n2, double n, double stat, int alt) {
  Rns o;
  if (type == 0) {
    const double lt = rnlch(n, n1), top = 2 * std::fmin(n1, n2) + (n1 != n2 ? 1 : 0);
    for (double x = 2; x <= top; x += 1) {
      const double k = std::floor(x / 2);
      o.r.push_back(x);
      o.p.push_back(std::fmod(x, 2) == 0
                        ? 2 * std::exp(rnlch(n1 - 1, k - 1) + rnlch(n2 - 1, k - 1) - lt)
                        : std::exp(rnlch(n1 - 1, k) + rnlch(n2 - 1, k - 1) - lt) +
                              std::exp(rnlch(n1 - 1, k - 1) + rnlch(n2 - 1, k) - lt));
    }
    o.mu = 1 + 2 * n1 * n2 / n;
    o.sd = std::sqrt(2 * n1 * n2 * (2 * n1 * n2 - n) / (n * n * (n - 1)));
  } else {
    // the runs up and down of n values, by the recursion over j values
    std::vector<double> p(1, 1.0);
    for (double j = 3; j <= n; j += 1) {
      std::vector<double> q(static_cast<std::size_t>(j) - 1);
      for (std::size_t i = 0; i < q.size(); ++i) {
        const double rr = static_cast<double>(i + 1);
        const double a = i < p.size() ? p[i] : 0.0;
        const double b = i >= 1 && i - 1 < p.size() ? p[i - 1] : 0.0;
        const double cc = i >= 2 && i - 2 < p.size() ? p[i - 2] : 0.0;
        q[i] = (rr * a + 2 * b + (j - rr) * cc) / j;
      }
      p = q;
    }
    o.p = p;
    for (std::size_t i = 0; i < p.size(); ++i) o.r.push_back(static_cast<double>(i + 1));
    o.mu = (2 * n - 1) / 3;
    o.sd = std::sqrt(n == 3 ? 2.0 / 9 : (16 * n - 29) / 90);
  }
  long double sl = 0, sg = 0;
  for (std::size_t i = 0; i < o.r.size(); ++i) {
    if (o.r[i] <= stat) sl += o.p[i];
    if (o.r[i] >= stat) sg += o.p[i];
  }
  const double pl = static_cast<double>(sl), pg = static_cast<double>(sg);
  const double zl = (stat + 0.5 - o.mu) / o.sd, zg = (stat - 0.5 - o.mu) / o.sd;
  if (alt == 1) {
    o.pv = pl;
    o.z = zl;
    o.pz = clab_pnorm(zl);
  } else if (alt == 2) {
    o.pv = pg;
    o.z = zg;
    o.pz = clab_pnorm(-zg);
  } else {
    o.pv = std::fmin(1, 2 * std::fmin(pl, pg));
    o.z = stat < o.mu ? zl : zg;
    o.pz = std::fmin(1, 2 * std::fmin(clab_pnorm(zl), clab_pnorm(-zg)));
  }
  o.pv = std::fmin(o.pv, 1);
  return o;
}

// runtst(): the exact distribution of the runs (type 0: of n1 and n2
// symbols; 1: up and down of n values), the statistic's mean and sd, the
// normal z and p-value and the exact p-value (alt 0 two, 1 less, 2 greater).
bool k_runst(const Node &a, Node &out, std::string &err) {
  double type = 0, n1 = 0, n2 = 0, n = 0, stat = 0, alt = 0;
  const double inf = std::numeric_limits<double>::infinity();
  if (!getd(a, "type", type, err, 0, 1) || !getd(a, "n1", n1, err, 0, inf) || !getd(a, "n2", n2, err, 0, inf) ||
      !getd(a, "n", n, err, 0, inf) || !getd(a, "stat", stat, err, 0, inf) || !getd(a, "alt", alt, err, 0, 2)) {
    return false;
  }
  const Rns o = runst(static_cast<int>(type), n1, n2, n, stat, static_cast<int>(alt));
  Node d = list();
  d.df = true;
  d.add("r", ivec(o.r));
  d.add("prob", vec(o.p));
  out.add("mean", num(o.mu));
  out.add("sd", num(o.sd));
  out.add("z", num(o.z));
  out.add("pz", num(o.pz));
  out.add("p", num(o.pv));
  out.add("dist", d);
  return true;
}

// ---- rvwtim(), entcmp(), dmvar() (R/rvw.R) ---------------------------

namespace {

std::size_t rvabv(const std::vector<double> &ct, double x) {
  std::size_t k = 0;
  for (double v : ct) k += x > v;
  return k;
}

// .sdcp(): the share k / n and its exact limits, NaN of no cases
void rvcp3(double k, double n, double lv, double &s, double &lo, double &hi) {
  s = n > 0 ? k / n : kutil::nan();
  rvk::cp(k, n, lv, lo, hi);
}

// median() of v: the middle value, or mean() of the middle two
double rvmed(std::vector<double> v) {
  const std::size_t m = v.size();
  if (m == 0) return kutil::nan();
  std::sort(v.begin(), v.end());
  if (m % 2) return v[m / 2];
  const double x = v[m / 2 - 1], y = v[m / 2];
  long double s = (static_cast<long double>(x) + y) / 2;
  if (std::isfinite(static_cast<double>(s))) s += ((x - s) + (y - s)) / 2;
  return static_cast<double>(s);
}

// .dmchi(): Pearson's chi-square that k of n is one rate (m, stat, df, p,
// low; NaN but m when m < 2 or the rate is 0 or 1)
void rvchi(const std::vector<double> &n, const std::vector<double> &k, double *o) {
  const std::size_t m = n.size();
  long double tot = 0.0L, tk = 0.0L;
  for (std::size_t j = 0; j < m; ++j) {
    tot += n[j];
    tk += k[j];
  }
  o[0] = static_cast<double>(m);
  o[1] = o[2] = o[3] = o[4] = kutil::nan();
  if (m < 2) return;
  const double p = static_cast<double>(tk) / static_cast<double>(tot);
  if (p == 0 || p == 1) return;
  long double st = 0.0L;
  double low = 0;
  for (int side = 0; side < 2; ++side) {
    for (std::size_t j = 0; j < m; ++j) {
      const double e = side == 0 ? n[j] * p : n[j] * (1 - p), ob = side == 0 ? k[j] : n[j] - k[j];
      st += (ob - e) * (ob - e) / e;
      low += e < 5;
    }
  }
  o[1] = static_cast<double>(st);
  o[2] = static_cast<double>(m) - 1;
  o[3] = clab_pchisq(o[1], o[2], 0);
  o[4] = low;
}

std::vector<double> rvarg(const Node &a, const char *nm) {
  const Node *p = a.at(nm);
  return p ? p->d : std::vector<double>();
}

std::vector<std::string> rvlev(const Node &a) {
  const Node *p = a.at("lev");
  return p ? p->s : std::vector<std::string>();
}

}  // namespace

std::vector<std::string> rvbnd(const std::vector<double> &ct, bool top) {
  auto f = [](double x) {
    char b[40];
    std::snprintf(b, sizeof b, "%.15g", x);
    return std::string(b);
  };
  std::vector<std::string> r;
  r.push_back((top ? "over 0 to " : "up to ") + f(ct[0]));
  for (std::size_t j = 1; j < ct.size(); ++j) r.push_back("over " + f(ct[j - 1]) + " to " + f(ct[j]));
  r.push_back("over " + f(ct.back()) + (top ? " to under 100" : ""));
  return r;
}

Rvw rvwtm(const std::vector<double> &days, const std::vector<double> &first, double due,
          const std::vector<double> &ct, const std::vector<double> &code, std::size_t ng, double lv) {
  Rvw o;
  const std::size_t nb = ct.size() + 1, n = days.size();
  for (std::size_t k = 0; k < ng; ++k) {
    std::vector<double> nn(nb, 0.0), rv(nb, 0.0), fr;
    double tn = 0, tr = 0, past = 0, pn = 0, late = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (k + 1 != ng && code[i] != static_cast<double>(k)) continue;
      const std::size_t b = rvabv(ct, days[i]);
      const bool r = !std::isnan(first[i]);
      nn[b] += 1;
      rv[b] += r;
      tn += 1;
      tr += r;
      past += days[i] > due;
      pn += days[i] > due && !r;
      late += r && first[i] > due;
      if (r) fr.push_back(first[i]);
    }
    for (std::size_t b = 0; b < nb; ++b) {
      double s, lo, hi;
      rvcp3(nn[b] - rv[b], nn[b], lv, s, lo, hi);
      o.n.push_back(nn[b]);
      o.rev.push_back(rv[b]);
      o.sh.push_back(s);
      o.lo.push_back(lo);
      o.hi.push_back(hi);
    }
    double s, lo, hi;
    rvcp3(pn, past, lv, s, lo, hi);
    o.sn.push_back(tn);
    o.sr.push_back(tr);
    o.sp.push_back(past);
    o.spn.push_back(pn);
    o.ss.push_back(s);
    o.sl.push_back(lo);
    o.sh2.push_back(hi);
    o.late.push_back(late);
    o.med.push_back(rvmed(fr));
  }
  return o;
}

Ent entcm(const std::vector<double> &miss, const std::vector<double> &days, const std::vector<double> &hours,
          const std::vector<double> &ref, const std::vector<double> &ct, const std::vector<double> &code,
          std::size_t ng, double lv) {
  Ent o;
  const std::size_t nb = ct.size() + 3, n = miss.size();
  const bool hd = !days.empty();
  for (std::size_t k = 0; k < ng; ++k) {
    std::vector<double> nn(nb, 0.0);
    double tot = 0, none = 0, all = 0, half = 0, most = 0, net = 0;
    long double md = 0.0L, dd = 0.0L;
    for (std::size_t i = 0; i < n; ++i) {
      if (k + 1 != ng && code[i] != static_cast<double>(k)) continue;
      nn[miss[i] == 0 ? 0 : miss[i] == 100 ? nb - 1 : 1 + rvabv(ct, miss[i])] += 1;
      tot += 1;
      none += miss[i] == 0;
      all += miss[i] == 100;
      half += miss[i] >= 50;
      if (hd) {
        md += static_cast<long double>(miss[i]) * days[i];
        dd += days[i];
      }
      if (!ref.empty()) {
        most += ref[i] > 50;
        net += miss[i] > ref[i];
      }
    }
    for (std::size_t b = 0; b < nb; ++b) {
      o.n.push_back(nn[b]);
      o.sh.push_back(nn[b] / tot);
    }
    double s, lo, hi;
    rvcp3(all, tot, lv, s, lo, hi);
    o.sn.push_back(tot);
    o.none.push_back(none);
    o.all.push_back(all);
    o.ss.push_back(s);
    o.sl.push_back(lo);
    o.sh2.push_back(hi);
    o.half.push_back(half);
    o.md.push_back(static_cast<double>(md));
    o.dd.push_back(static_cast<double>(dd));
    if (!ref.empty()) {
      o.rn.push_back(tot);
      o.most.push_back(most);
      o.net.push_back(net);
    }
  }
  if (!hours.empty()) {
    const std::vector<double> hc = {0.5, 1, 2, 3};
    o.hn.assign(5, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      if (miss[i] > 0 && !std::isnan(hours[i])) o.hn[rvabv(hc, hours[i])] += 1;
    }
  }
  return o;
}

Dmv dmvr(const std::vector<double> &code, const std::vector<double> &hit, std::size_t m, double nmin, double lv) {
  Dmv o;
  o.n.assign(m, 0.0);
  o.k.assign(m, 0.0);
  double tk = 0;
  for (std::size_t i = 0; i < code.size(); ++i) {
    const std::size_t j = static_cast<std::size_t>(code[i]);
    o.n[j] += 1;
    if (hit[i] != 0) {
      o.k[j] += 1;
      tk += 1;
    }
  }
  std::vector<double> bn, bk;
  for (std::size_t j = 0; j < m; ++j) {
    double s, lo, hi;
    rvcp3(o.k[j], o.n[j], lv, s, lo, hi);
    o.rate.push_back(s);
    o.lo.push_back(lo);
    o.hi.push_back(hi);
    o.share.push_back(o.k[j] / tk);
    if (o.n[j] >= nmin) {
      bn.push_back(o.n[j]);
      bk.push_back(o.k[j]);
    }
  }
  rvchi(o.n, o.k, o.tst[0]);
  rvchi(bn, bk, o.tst[1]);
  for (std::size_t i = 0; i < m; ++i) {
    std::vector<double> xn, xk;
    for (std::size_t j = 0; j < m; ++j) {
      if (j != i) {
        xn.push_back(o.n[j]);
        xk.push_back(o.k[j]);
      }
    }
    double r[5];
    rvchi(xn, xk, r);
    o.ds.push_back(r[1]);
    o.df.push_back(r[2]);
    o.dp.push_back(r[3]);
  }
  return o;
}

// rvwtim(): the stays by group and band of length, the shares never
// reviewed with their exact intervals, and the review times.
bool k_rvwtm(const Node &a, Node &out, std::string &err) {
  double due = 0, lv = 0;
  const double inf = std::numeric_limits<double>::infinity();
  if (!getd(a, "due", due, err, 0, inf) || !getd(a, "level", lv, err, 0, 1)) return false;
  const std::vector<double> days = rvarg(a, "days"), first = rvarg(a, "first"), ct = rvarg(a, "cuts"),
                            g = rvarg(a, "g");
  const std::vector<std::string> lev = rvlev(a);
  if (first.size() != days.size() || g.size() != days.size() || ct.empty() || lev.empty()) {
    err = "`days`, `first` and `g` must agree in size.";
    return false;
  }
  const Rvw o = rvwtm(days, first, due, ct, g, lev.size(), lv);
  const std::vector<std::string> lab = rvbnd(ct, false);
  std::vector<std::string> cg, cb;
  std::vector<double> nv;
  for (std::size_t k = 0; k < lev.size(); ++k) {
    for (const std::string &b : lab) {
      cg.push_back(lev[k]);
      cb.push_back(b);
    }
  }
  for (std::size_t i = 0; i < o.n.size(); ++i) nv.push_back(o.n[i] - o.rev[i]);
  Node c = list(), s = list();
  c.df = s.df = true;
  c.add("group", strs(cg));
  c.add("band", strs(cb));
  c.add("n", ivec(o.n));
  c.add("rev", ivec(o.rev));
  c.add("never", ivec(nv));
  c.add("share", vec(o.sh));
  c.add("lo", vec(o.lo));
  c.add("hi", vec(o.hi));
  s.add("group", strs(lev));
  s.add("n", ivec(o.sn));
  s.add("rev", ivec(o.sr));
  s.add("past", ivec(o.sp));
  s.add("pastnever", ivec(o.spn));
  s.add("share", vec(o.ss));
  s.add("lo", vec(o.sl));
  s.add("hi", vec(o.sh2));
  s.add("late", ivec(o.late));
  s.add("med", vec(o.med));
  out.add("cov", c);
  out.add("sum", s);
  return true;
}

// entcmp(): the stays by group and band of the share of days missed, the
// share that missed every day with its exact interval, the sums for the
// share of all days missed, and the hours and refusal tables.
bool k_entcm(const Node &a, Node &out, std::string &err) {
  double lv = 0;
  if (!getd(a, "level", lv, err, 0, 1)) return false;
  const std::vector<double> miss = rvarg(a, "miss"), days = rvarg(a, "days"), hours = rvarg(a, "hours"),
                            ref = rvarg(a, "ref"), ct = rvarg(a, "cuts"), g = rvarg(a, "g");
  const std::vector<std::string> lev = rvlev(a);
  const std::size_t n = miss.size();
  if (g.size() != n || ct.empty() || lev.empty() || (has(a, "days") && days.size() != n) ||
      (has(a, "hours") && hours.size() != n) || (has(a, "ref") && ref.size() != n)) {
    err = "`miss`, `days`, `hours`, `ref` and `g` must agree in size.";
    return false;
  }
  const Ent o = entcm(miss, days, hours, ref, ct, g, lev.size(), lv);
  std::vector<std::string> lab = rvbnd(ct, true), tg, tb;
  lab.insert(lab.begin(), "0");
  lab.push_back("100");
  for (std::size_t k = 0; k < lev.size(); ++k) {
    for (const std::string &b : lab) {
      tg.push_back(lev[k]);
      tb.push_back(b);
    }
  }
  Node t = list(), s = list();
  t.df = s.df = true;
  t.add("group", strs(tg));
  t.add("band", strs(tb));
  t.add("n", ivec(o.n));
  t.add("share", vec(o.sh));
  s.add("group", strs(lev));
  s.add("n", ivec(o.sn));
  s.add("none", ivec(o.none));
  s.add("all", ivec(o.all));
  s.add("share", vec(o.ss));
  s.add("lo", vec(o.sl));
  s.add("hi", vec(o.sh2));
  s.add("half", ivec(o.half));
  out.add("tab", t);
  out.add("sum", s);
  out.add("md", vec(o.md));
  out.add("dd", vec(o.dd));
  if (!o.hn.empty()) {
    Node h = list();
    h.df = true;
    h.add("band", strs(rvbnd({0.5, 1, 2, 3}, false)));
    h.add("n", ivec(o.hn));
    out.add("hrs", h);
  }
  if (has(a, "ref")) {
    Node r = list();
    r.df = true;
    r.add("group", strs(lev));
    r.add("n", ivec(o.rn));
    r.add("most", ivec(o.most));
    r.add("net", ivec(o.net));
    out.add("ref", r);
  }
  return true;
}

// dmvar(): each decision maker's rate with its exact interval and share,
// the chi-square tests over all and over those with nmin cases or more,
// and the test with each left out.
bool k_dmvr(const Node &a, Node &out, std::string &err) {
  double lv = 0, nmin = 1;
  const double inf = std::numeric_limits<double>::infinity();
  if (!getd(a, "nmin", nmin, err, 1, inf) || !getd(a, "level", lv, err, 0, 1)) return false;
  const std::vector<double> j = rvarg(a, "j"), y = rvarg(a, "y");
  const std::vector<std::string> lev = rvlev(a);
  bool ok = y.size() == j.size();
  for (std::size_t i = 0; ok && i < j.size(); ++i) ok = j[i] >= 0 && j[i] < static_cast<double>(lev.size());
  if (!ok) {
    err = "`j` must be codes of `lev`, one per `y`.";
    return false;
  }
  const Dmv o = dmvr(j, y, lev.size(), nmin, lv);
  Node t = list(), ts = list(), d = list();
  t.df = ts.df = d.df = true;
  t.add("dm", strs(lev));
  t.add("n", ivec(o.n));
  t.add("k", ivec(o.k));
  t.add("rate", vec(o.rate));
  t.add("lo", vec(o.lo));
  t.add("hi", vec(o.hi));
  t.add("share", vec(o.share));
  ts.add("set", strs({"all", "n >= nmin"}));
  ts.add("m", ivec({o.tst[0][0], o.tst[1][0]}));
  static const char *const tn[] = {"stat", "df", "p", "low"};
  for (int c = 1; c < 5; ++c) ts.add(tn[c - 1], vec({o.tst[0][c], o.tst[1][c]}));
  d.add("dm", strs(lev));
  d.add("stat", vec(o.ds));
  d.add("df", vec(o.df));
  d.add("p", vec(o.dp));
  out.add("tab", t);
  out.add("test", ts);
  out.add("drop", d);
  return true;
}

// ---- safbc() (R/safbc.R) ----------------------------------------------

Sfb sfbc(const std::vector<double> &b, const std::vector<double> &k, bool hi, double i, double y,
         const std::vector<double> &red) {
  const std::size_t m = b.size();
  Sfb o;
  o.pv = b;
  if (hi) {
    for (double &z : o.pv) z = i == 0 ? z * y : z * (std::pow(1 + i, y) - 1) / (i * std::pow(1 + i, y));
  }
  o.ce.assign(m, kutil::nan());
  for (std::size_t j = 0; j < red.size(); ++j) o.ce[j] = k[j] / red[j];
  o.npv.resize(m);
  o.bcr.resize(m);
  o.rn.resize(m);
  o.ri.assign(m, kutil::nan());
  for (std::size_t j = 0; j < m; ++j) {
    o.npv[j] = o.pv[j] - k[j];
    o.bcr[j] = o.pv[j] / k[j];
  }
  // rank(-npv, ties.method = "first")
  std::vector<std::size_t> ord(m);
  for (std::size_t j = 0; j < m; ++j) ord[j] = j;
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t z) { return o.npv[a] > o.npv[z]; });
  for (std::size_t j = 0; j < m; ++j) o.rn[ord[j]] = static_cast<double>(j + 1);
  std::vector<std::size_t> left;
  for (std::size_t j = 0; j < m; ++j) {
    if (o.bcr[j] > 1) left.push_back(j);
  }
  std::stable_sort(left.begin(), left.end(), [&](std::size_t a, std::size_t z) { return k[a] < k[z]; });
  double r = 1;
  while (!left.empty()) {
    std::size_t cur = left[0];
    for (std::size_t q = 1; q < left.size(); ++q) {
      const std::size_t h = left[q];
      const double dc = k[h] - k[cur];
      if (dc == 0) {
        if (o.pv[h] > o.pv[cur]) cur = h;
      } else if ((o.pv[h] - o.pv[cur]) / dc > 1) {
        cur = h;
      }
    }
    o.ri[cur] = r;
    r += 1;
    left.erase(std::find(left.begin(), left.end(), cur));
  }
  return o;
}

// safbc(): the present values, net values, ratios and the two rankings.
bool k_sfbc(const Node &a, Node &out, std::string &err) {
  const std::vector<double> b = rvarg(a, "ben"), k = rvarg(a, "cost"), red = rvarg(a, "red");
  const bool hi = has(a, "i");
  double i = 0, y = 0;
  const double inf = std::numeric_limits<double>::infinity();
  if (hi && (!getd(a, "i", i, err, 0, inf) || !getd(a, "y", y, err, 0, inf))) return false;
  if (k.size() != b.size() || (has(a, "red") && red.size() != b.size())) {
    err = "`ben`, `cost` and `red` must agree in size.";
    return false;
  }
  const Sfb o = sfbc(b, k, hi, i, y, red);
  out.add("pvb", vec(o.pv));
  out.add("npv", vec(o.npv));
  out.add("bcr", vec(o.bcr));
  out.add("ceff", vec(o.ce));
  out.add("rnpv", ivec(o.rn));
  out.add("rinc", ivec(o.ri));
  return true;
}

// ---- scrlr() (R/scrlr.R) ----------------------------------------------

namespace {

// mean() of R: a long double sum, then the correction pass
double scmean(const std::vector<double> &x) {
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

// dnorm(x) of R (nmath dnorm4 with mean 0, sd 1)
double scdn(double x) {
  const double s2pi = 0.398942280401432677939946059934;
  x = std::fabs(x);
  if (x >= 2 * std::sqrt(DBL_MAX)) return 0;
  if (x < 5) return s2pi * std::exp(-0.5 * x * x);
  if (x > std::sqrt(-2 * 0.693147180559945309417232121458 * (DBL_MIN_EXP + 1 - DBL_MANT_DIG))) return 0;
  const double x1 = std::ldexp(std::nearbyint(std::ldexp(x, 16)), -16), x2 = x - x1;
  return s2pi * (std::exp(-0.5 * x1 * x1) * std::exp((-0.5 * x2 - x1) * x2));
}

// solve(a, b) of R for a 2 x 2 a (column-major) and nb columns of b, as
// LAPACK's dgesv (dgetrf2, dgetrs) and dgecon do it: 0; 3 with rc = j
// when U[j, j] is 0; 2 with rc the reciprocal condition number (exact
// for 2 x 2, where dgecon estimates it) when it is below the machine
// epsilon.
int scsolve(const double *a, double *b, int nb, double &rc) {
  double m[4] = {a[0], a[1], a[2], a[3]};
  const bool sw = std::fabs(m[1]) > std::fabs(m[0]);
  if (sw) {
    std::swap(m[0], m[1]);
    std::swap(m[2], m[3]);
  }
  if (m[0] == 0) {
    rc = 1;
    return 3;
  }
  if (std::fabs(m[0]) >= DBL_MIN) m[1] *= 1 / m[0];
  else m[1] /= m[0];
  m[3] += -m[2] * m[1];
  if (m[3] == 0) {
    rc = 2;
    return 3;
  }
  // the 1-norm condition, exact for 2 x 2
  const double an = std::max(std::fabs(a[0]) + std::fabs(a[1]), std::fabs(a[2]) + std::fabs(a[3]));
  const double det = a[0] * a[3] - a[1] * a[2];
  const double in = std::max(std::fabs(a[3]) + std::fabs(a[1]), std::fabs(a[2]) + std::fabs(a[0])) / std::fabs(det);
  rc = (1 / in) / an;
  if (rc < DBL_EPSILON) return 2;
  for (int j = 0; j < nb; ++j) {
    double *v = b + 2 * j;
    if (sw) std::swap(v[0], v[1]);
    v[1] -= v[0] * m[1];
    v[1] /= m[3];
    v[0] -= v[1] * m[2];
    v[0] /= m[0];
  }
  return 0;
}

// crossprod(cbind(1, c), cbind(1, c) * h) as the reference dgemm forms it
void sccp(const std::vector<double> &c, const std::vector<double> &h, double *a) {
  double a00 = 0, a01 = 0, a11 = 0;
  for (std::size_t l = 0; l < c.size(); ++l) {
    const double ch = c[l] * h[l];
    a00 += h[l];
    a01 += ch;
    a11 += c[l] * ch;
  }
  a[0] = a00;
  a[1] = a01;
  a[2] = a01;
  a[3] = a11;
}

// x %*% y of 2 x 2 matrices as the reference dgemm forms it
void scmm(const double *x, const double *y, double *z) {
  for (int j = 0; j < 2; ++j) {
    kutil::intr(static_cast<double>(2));
    for (int i = 0; i < 2; ++i) z[i + 2 * j] = (0 + y[2 * j] * x[i]) + y[1 + 2 * j] * x[i + 2];
  }
}

}  // namespace

// scrlr(): the log likelihood ratios l at x and their variances v from
// the same-source s and different-source d scores, by mthd 0 (logistic),
// 1 (two Gaussians) or 2 (kernel densities with bandwidths bw; l the log
// density of s and l2 that of d); code 1: no spread within the classes,
// 2 or 3: solve() refused, computationally singular (rc the reciprocal
// condition number) or exactly (U[rc, rc] = 0).
bool k_scrl(const Node &a, Node &out, std::string &err) {
  double mt = 0;
  if (!getd(a, "mthd", mt, err, 0, 2)) return false;
  const std::vector<double> x = rvarg(a, "x"), s = rvarg(a, "s"), d = rvarg(a, "d"), bw = rvarg(a, "bw");
  if (s.size() < 2 || d.size() < 2 || (mt == 2 && bw.size() != 2)) {
    err = "`s` and `d` must have two scores or more, and `bw` two numbers.";
    return false;
  }
  const std::size_t nx = x.size();
  const double ns = static_cast<double>(s.size()), nd = static_cast<double>(d.size()), n = ns + nd;
  std::vector<double> l(nx), l2, v(nx, kutil::nan()), par(2);
  int code = 0;
  bool conv = true;
  double rc = 0;
  if (mt == 1) {
    const double ms = scmean(s), md = scmean(d);
    long double q = 0, q2 = 0;
    for (double e : s) q += static_cast<long double>(e - ms) * (e - ms);
    for (double e : d) q2 += static_cast<long double>(e - md) * (e - md);
    const double s2 = (static_cast<double>(q) + static_cast<double>(q2)) / (n - 2);
    if (s2 == 0) {
      code = 1;
    } else {
      const double b = (ms - md) / s2, a0 = -b * (ms + md) / 2;
      for (std::size_t i = 0; i < nx; ++i) {
        l[i] = a0 + b * x[i];
        v[i] = (x[i] - ms) * (x[i] - ms) / (s2 * ns) + (x[i] - md) * (x[i] - md) / (s2 * nd) +
               2 * (l[i] * l[i]) / (n - 2);
      }
      par = {a0, b};
    }
  } else if (mt == 0) {
    std::vector<double> c(s), y(s.size(), 1.0), w(s.size(), n / (2 * ns)), h(s.size() + d.size()), r(h.size());
    c.insert(c.end(), d.begin(), d.end());
    y.resize(c.size(), 0.0);
    w.resize(c.size(), n / (2 * nd));
    const std::size_t m = c.size();
    double b0 = 0, b1 = 0;
    std::vector<double> p(m);
    auto prob = [&]() {
      for (std::size_t i = 0; i < m; ++i) p[i] = 1 / (1 + std::exp(-((0 + b0) + b1 * c[i])));
    };
    conv = false;
    for (int it = 0; it < 100 && code == 0; ++it) {
      prob();
      double g[2] = {0, 0}, am[4];
      for (std::size_t i = 0; i < m; ++i) {
        h[i] = w[i] * p[i] * (1 - p[i]);
        r[i] = w[i] * (y[i] - p[i]);
        g[0] += r[i];
        g[1] += c[i] * r[i];
      }
      sccp(c, h, am);
      const int k = scsolve(am, g, 1, rc);
      if (k) {
        code = k;
        break;
      }
      b0 += g[0];
      b1 += g[1];
      if (std::max(std::fabs(g[0]) / (1 + std::fabs(b0)), std::fabs(g[1]) / (1 + std::fabs(b1))) < 1e-10) {
        conv = true;
        break;
      }
    }
    if (code == 0) {
      prob();
      double am[4], ai[4] = {1, 0, 0, 1}, bm[4], t[4], vm[4];
      for (std::size_t i = 0; i < m; ++i) {
        h[i] = w[i] * p[i] * (1 - p[i]);
        r[i] = (w[i] * w[i]) * ((y[i] - p[i]) * (y[i] - p[i]));
      }
      sccp(c, h, am);
      const int k = scsolve(am, ai, 2, rc);
      if (k) {
        code = k;
      } else {
        sccp(c, r, bm);
        scmm(ai, bm, t);
        scmm(t, ai, vm);
        for (std::size_t i = 0; i < nx; ++i) {
          l[i] = (0 + b0) + b1 * x[i];
          const double u0 = (0 + vm[0]) + vm[1] * x[i], u1 = (0 + vm[2]) + vm[3] * x[i];
          v[i] = static_cast<double>((0.0L + u0) + u1 * x[i]);
        }
      }
      par = {b0, b1};
    }
  } else {
    l2.resize(nx);
    auto dk = [](double u, const std::vector<double> &e, double hh) {
      std::vector<double> z(e.size());
      for (std::size_t i = 0; i < e.size(); ++i) z[i] = scdn((u - e[i]) / hh);
      return scmean(z) / hh;
    };
    for (std::size_t i = 0; i < nx; ++i) {
      l[i] = std::log(dk(x[i], s, bw[0]));
      l2[i] = std::log(dk(x[i], d, bw[1]));
    }
    par = bw;
  }
  out.add("l", vec(l));
  if (mt == 2) out.add("l2", vec(l2));
  out.add("v", vec(v));
  out.add("par", vec(par));
  out.add("code", ival(code));
  out.add("conv", lgl(conv));
  out.add("rc", num(rc));
  return true;
}

// ---- semilr() (R/semilr.R) --------------------------------------------

double semk(const std::vector<double> &p, const std::vector<double> &cnt, const std::vector<double> &m0, int u,
            double dd, double pc, double th) {
  const std::size_t na = p.size(), qi = na - 1, k = na * (na + 1) / 2;
  std::vector<std::array<std::size_t, 2>> gs;
  for (std::size_t i = 0; i < na; ++i) {
    kutil::intr(static_cast<double>(na));
    for (std::size_t j = i; j < na; ++j) gs.push_back({i, j});
  }
  std::size_t ncmb = 1;
  for (int i = 0; i < u; ++i) ncmb *= k;
  long double n0 = 0;
  for (double v : cnt) n0 += v;
  double tot = 0;
  for (std::size_t rr = 0; rr < ncmb; ++rr) {
    std::vector<double> cn(cnt), m(m0);
    double n = static_cast<double>(n0), pg = 1, nh = 0;
    std::size_t q = rr;
    for (int i = 0; i < u; ++i) {
      const auto &g = gs[q % k];
      q /= k;
      nh += g[0] != g[1];
      for (std::size_t al : g) {
        pg = pg * (cn[al] * th + (1 - th) * p[al]) / (1 + (n - 1) * th);
        cn[al] += 1;
        n += 1;
        m[al] += 1;
      }
    }
    pg *= std::pow(2.0, nh);
    long double pe = 1, dv = 1;
    bool din = false;
    for (std::size_t j = 0; j < qi; ++j) {
      if (m[j] > 0) {
        pe *= 1 - std::pow(dd, m[j]);
      } else {
        din = true;
        dv *= static_cast<long double>(pc) * p[j];
      }
    }
    const double pe2 = static_cast<double>(pe) * (m[qi] > 0 ? std::pow(dd, m[qi]) : 1);
    tot += pg * pe2 * (din ? static_cast<double>(dv) : 1 - pc);
  }
  return tot;
}

// semilr(): the likelihood of each marker under each account, p the
// frequencies of its alleles seen (the last: those not seen), cnt their
// counts in the reference profiles, m0 in the profiles of the account,
// u the unknown contributors.
bool k_semk(const Node &a, Node &out, std::string &err) {
  double dd = 0, pc = 0, th = 0;
  if (!getd(a, "d", dd, err, 0, 1) || !getd(a, "pc", pc, err, 0, 1) || !getd(a, "theta", th, err, 0, 1)) return false;
  const Node *p = a.at("p"), *cnt = a.at("cnt"), *m0 = a.at("m0");
  const std::vector<double> u = rvarg(a, "u");
  const std::size_t n = u.size();
  bool ok = p && cnt && m0 && p->l.size() == n && cnt->l.size() == n && m0->l.size() == n;
  for (std::size_t i = 0; ok && i < n; ++i) {
    const std::size_t na = p->l[i].d.size();
    ok = na > 0 && cnt->l[i].d.size() == na && m0->l[i].d.size() == na && u[i] >= 0 && u[i] <= 5;
  }
  if (!ok) {
    err = "`p`, `cnt`, `m0` and `u` must agree in size.";
    return false;
  }
  std::vector<double> tot(n);
  for (std::size_t i = 0; i < n; ++i) {
    tot[i] = semk(p->l[i].d, cnt->l[i].d, m0->l[i].d, static_cast<int>(u[i]), dd, pc, th);
  }
  out.add("tot", vec(tot));
  return true;
}

// ---- shfpr() (R/shfpr.R) ----------------------------------------------

// shfpr(): the shares of target collisions before (xb of nb) and after
// (xa of na), their differences, the ranks of the differences not zero
// (average ranks of ties), their mean, T+ and the exact two-sided p-value
// of the signed-rank test (.srexact()); code 1 when every difference is
// zero.
bool k_shfp(const Node &a, Node &out, std::string &err) {
  const std::vector<double> xb = rvarg(a, "xb"), nb = rvarg(a, "nb"), xa = rvarg(a, "xa"), na = rvarg(a, "na");
  const std::size_t n = xb.size();
  if (nb.size() != n || xa.size() != n || na.size() != n) {
    err = "`xb`, `nb`, `xa` and `na` must agree in size.";
    return false;
  }
  std::vector<double> pb(n), pa(n), d(n), rk(n, kutil::nan()), ad;
  for (std::size_t i = 0; i < n; ++i) {
    pb[i] = xb[i] / nb[i];
    pa[i] = xa[i] / na[i];
    d[i] = pa[i] - pb[i];
    if (d[i] != 0) ad.push_back(std::fabs(d[i]));
  }
  out.add("pb", vec(pb));
  out.add("pa", vec(pa));
  out.add("d", vec(d));
  if (ad.empty()) {
    out.add("code", ival(1));
    return true;
  }
  // rank(): average ranks of ties
  const std::size_t m = ad.size();
  std::vector<std::size_t> o(m);
  for (std::size_t i = 0; i < m; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return ad[x] < ad[y]; });
  std::vector<double> rz(m);
  for (std::size_t i = 0; i < m;) {
    std::size_t j = i;
    while (j + 1 < m && ad[o[j + 1]] == ad[o[i]]) ++j;
    for (std::size_t q = i; q <= j; ++q) rz[o[q]] = (static_cast<double>(i + j) + 2) / 2;
    i = j + 1;
  }
  long double tp = 0;
  for (std::size_t i = 0, q = 0; i < n; ++i) {
    if (d[i] != 0) {
      rk[i] = rz[q++];
      if (d[i] > 0) tp += rk[i];
    }
  }
  // .srexact(): the distribution of T+ over the half-ranks, by convolution
  std::vector<std::size_t> h;
  std::size_t s = 0;
  for (double x : rz) {
    h.push_back(static_cast<std::size_t>(std::nearbyint(2 * x)));
    s += h.back();
  }
  std::vector<double> f(s + 1, 0.0);
  f[0] = 1;
  for (std::size_t v : h) {
    std::vector<double> g = f;
    for (std::size_t q = v; q <= s; ++q) g[q] += f[q - v];
    for (std::size_t q = 0; q <= s; ++q) f[q] = g[q] / 2;
  }
  const std::size_t k = static_cast<std::size_t>(std::nearbyint(2 * static_cast<double>(tp)));
  long double up = 0, lo = 0;
  for (std::size_t q = k; q <= s; ++q) up += f[q];
  for (std::size_t q = 0; q <= k; ++q) lo += f[q];
  out.add("rank", vec(rk));
  out.add("dbar", num(scmean(d)));
  out.add("tplus", num(static_cast<double>(tp)));
  out.add("nstar", ival(static_cast<double>(m)));
  out.add("p", num(std::min(1.0, 2 * std::min(static_cast<double>(up), static_cast<double>(lo)))));
  out.add("code", ival(0));
  return true;
}

// ---- shmin() (R/shmin.R) ----------------------------------------------

namespace {

// .shfeas(): a feasible y (y_{-1} = 0 first) for the total s, by
// Bellman-Ford on the difference constraints, or false.
bool shfs(const std::vector<double> &d, int len, const std::vector<char> &ok, double s, std::vector<double> &y) {
  const int tt = static_cast<int>(d.size()), nv = tt + 1;
  struct E {
    int a, b;
    double w;
  };
  std::vector<E> e;
  for (int h = 0; h < tt; ++h) {
    const bool lo = h >= len - 1;
    const double dh = d[static_cast<std::size_t>(h)];
    e.push_back({h + 1, lo ? h - len + 1 : h - len + tt + 1, -(lo ? dh : dh - s)});
  }
  for (int i = 1; i <= tt; ++i) e.push_back({i, i - 1, 0});
  for (int j = 0; j < tt; ++j) {
    if (!ok[static_cast<std::size_t>(j)]) e.push_back({j, j + 1, 0});
  }
  e.push_back({tt, 0, -s});
  e.push_back({0, tt, s});
  std::vector<double> dist(static_cast<std::size_t>(nv), 0.0);
  for (int k = 0; k <= nv; ++k) {
    bool ch = false;
    for (const E &x : e) {
      const double v = dist[static_cast<std::size_t>(x.a)] + x.w;
      if (v < dist[static_cast<std::size_t>(x.b)]) {
        dist[static_cast<std::size_t>(x.b)] = v;
        ch = true;
      }
    }
    if (!ch) {
      y.assign(dist.size(), 0.0);
      for (std::size_t i = 0; i < dist.size(); ++i) y[i] = dist[i] - dist[0];
      return true;
    }
  }
  return false;
}

}  // namespace

Shm shmn(const std::vector<double> &d, int len, const std::vector<char> &ok) {
  Shm o;
  const int tt = static_cast<int>(d.size());
  for (int h = 0; h < tt && o.bad < 0; ++h) {
    bool cv = false;
    for (int k = 0; k < len; ++k) cv = cv || ok[static_cast<std::size_t>(((h - k) % tt + tt) % tt)];
    if (d[static_cast<std::size_t>(h)] > 0 && !cv) o.bad = h;
  }
  if (o.bad >= 0) return o;
  double sd = 0, md = 0;
  for (double x : d) {
    sd += x;
    md = std::max(md, x);
  }
  o.lb = std::max(md, std::ceil(sd / len));
  double lo = o.lb, hi = sd;
  std::vector<double> y, ym;
  shfs(d, len, ok, hi, y);
  while (lo < hi) {
    const double m = std::floor((lo + hi) / 2);
    if (!shfs(d, len, ok, m, ym)) {
      lo = m + 1;
    } else {
      hi = m;
      y = ym;
    }
  }
  o.x.assign(static_cast<std::size_t>(tt), kutil::nan());
  o.cov.assign(static_cast<std::size_t>(tt), 0.0);
  if (y.size() != static_cast<std::size_t>(tt) + 1) return o;
  for (int j = 0; j < tt; ++j) {
    o.x[static_cast<std::size_t>(j)] = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
    o.tot += o.x[static_cast<std::size_t>(j)];
  }
  for (int h = 0; h < tt; ++h) {
    for (int k = 0; k < len; ++k) o.cov[static_cast<std::size_t>(h)] += o.x[static_cast<std::size_t>(((h - k) % tt + tt) % tt)];
  }
  return o;
}

// shmin(): the fewest shifts of len hours that cover the demand d at the
// allowed starts ok (bad: the first hour no allowed start covers, or -1).
bool k_shmn(const Node &a, Node &out, std::string &err) {
  double len = 1;
  const std::vector<double> d = rvarg(a, "d"), okv = rvarg(a, "ok");
  if (!getd(a, "len", len, err, 1, static_cast<double>(d.size()))) return false;
  if (okv.size() != d.size()) {
    err = "`d` and `ok` must agree in size.";
    return false;
  }
  std::vector<char> ok(okv.size());
  for (std::size_t i = 0; i < ok.size(); ++i) ok[i] = okv[i] != 0;
  const Shm o = shmn(d, static_cast<int>(len), ok);
  out.add("bad", num(static_cast<double>(o.bad)));
  out.add("x", vec(o.x));
  out.add("cov", vec(o.cov));
  out.add("tot", num(o.tot));
  out.add("lb", num(o.lb));
  return true;
}

// ---- slwin() (R/slwin.R) ----------------------------------------------

// .slw(): the windows of length l from a to b, steps s apart (the last
// ends at b), with the count n of positions x in each, the sum of their
// weights w and its mean, and, with spf, the predicted count, the
// empirical Bayes estimate with overdispersion k (per unit length when
// kper), the excess and its coefficient of variation.
bool k_slwk(const Node &a, Node &out, std::string &err) {
  double lb = 0, ub = 0, l = 0, s = 0, spf = 0, k = 0;
  bool kper = false;
  const double inf = std::numeric_limits<double>::infinity();
  const bool hs = has(a, "spf");
  if (!getd(a, "a", lb, err, -inf, inf) || !getd(a, "b", ub, err, -inf, inf) || !getd(a, "l", l, err, 0, inf) ||
      !getd(a, "s", s, err, 0, inf) || !getb(a, "kper", kper, err) ||
      (hs && (!getd(a, "spf", spf, err, 0, inf) || !getd(a, "k", k, err, 0, inf)))) {
    return false;
  }
  const std::vector<double> x = rvarg(a, "x"), w = rvarg(a, "w");
  if (w.size() != x.size()) {
    err = "`x` and `w` must agree in size.";
    return false;
  }
  const double e = 1e-9 * (ub - lb);
  std::vector<double> lo;
  if (l >= ub - lb - e) {
    lo.push_back(lb);
  } else {
    const double nf = std::floor((ub - lb) / s);
    for (double j = 0; j <= nf; j += 1) {
      const double z = lb + s * j;
      if (z + l < ub - e) lo.push_back(z);
    }
    lo.push_back(ub - l);
  }
  const double nan = kutil::nan();
  std::vector<double> len, hi, n, sm, mn, p, eb, ex, cv;
  for (double z : lo) {
    const double h = std::min(z + l, ub), ln = h - z;
    double c = 0;
    long double t = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (x[i] >= z && x[i] <= h) {
        c += 1;
        t += w[i];
      }
    }
    len.push_back(ln);
    hi.push_back(h);
    n.push_back(c);
    sm.push_back(static_cast<double>(t));
    mn.push_back(c > 0 ? sm.back() / c : nan);
    if (!hs) {
      p.push_back(nan);
      eb.push_back(nan);
      ex.push_back(nan);
      cv.push_back(nan);
    } else {
      const double kk = kper ? k / ln : k, pp = spf * ln, v = 1 / (1 + kk * pp), e2 = v * pp + (1 - v) * c,
                   x2 = e2 - pp;
      p.push_back(pp);
      eb.push_back(e2);
      ex.push_back(x2);
      cv.push_back(x2 > 0 ? std::sqrt((1 - v) * e2) / x2 : nan);
    }
  }
  out.df = true;
  out.add("len", vec(len));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.add("n", vec(n));
  out.add("sum", vec(sm));
  out.add("mean", vec(mn));
  out.add("pred", vec(p));
  out.add("eb", vec(eb));
  out.add("excess", vec(ex));
  out.add("cv", vec(cv));
  return true;
}

}  // namespace svk
