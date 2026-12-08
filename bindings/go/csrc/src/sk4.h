// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels (svk.h) of ttcpet() (R/ttcpet.R), vodprp() (R/vodprp.R, vdk.h)
// and their neighbours, included once from svla.cpp. Nothing here knows
// about R.
#ifndef CLAB_SK4_H
#define CLAB_SK4_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"
#include "vdk.h"

namespace svk {

// ttcpet(): the time to collision ttc of each step from the gap d and the
// speeds vf and vl (Inf when the follower is not faster), its minimum,
// the time exposed tet and the time integrated tit below thr, steps dt;
// tit summed in long double as sum().
bool k_ttcpk(const Node &a, Node &out, std::string &err) {
  std::vector<double> d, f, l;
  double dt = 0, thr = 0;
  if (!getv(a, "d", d, err) || !getv(a, "vf", f, err) || !getv(a, "vl", l, err) ||
      !getd(a, "dt", dt, err, 0, HUGE_VAL) || !getd(a, "thr", thr, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = d.size();
  if (f.size() != n || l.size() != n) {
    err = "`vf` and `vl` must have one value per value of `d`.";
    return false;
  }
  std::vector<double> tt(n);
  double mn = HUGE_VAL;
  long double ti = 0;
  int nb = 0;
  for (std::size_t i = 0; i < n; ++i) {
    tt[i] = f[i] > l[i] ? d[i] / (f[i] - l[i]) : HUGE_VAL;
    if (tt[i] < mn) mn = tt[i];
    if (tt[i] <= thr) {
      ++nb;
      ti += thr - tt[i];
    }
  }
  out = list();
  out.add("ttc", vec(tt));
  out.add("min", num(mn));
  out.add("tet", num(static_cast<double>(nb) * dt));
  out.add("tit", num(static_cast<double>(ti) * dt));
  return true;
}


// .vdsun() and .vdcls() of vodprp(): from the Julian days jd, lat, lon
// and the offsets tz of the stops, the clock times tm and ok (the group
// present), the hours of rise, set, dawn and dusk (NaN when not reached)
// and the light of each stop lt (1 day, 2 night, 3 twilight, 4 outside,
// NaN missing) in the window (morn: the morning) with zen the twilight's
// zenith; win: lo, hi, n, kept, light, dark, twil, outside, miss, nodusk
// and midn of .vdwin().
bool k_vdsk(const Node &a, Node &out, std::string &err) {
  std::vector<double> jd, lat, lon, tz, tm, okv;
  double zen = 0;
  bool morn = false, drop = false;
  if (!getv(a, "jd", jd, err, true) || !getv(a, "lat", lat, err) || !getv(a, "lon", lon, err) ||
      !getv(a, "tz", tz, err) || !getv(a, "tm", tm, err, true) || !getv(a, "ok", okv, err) ||
      !getd(a, "zen", zen, err, 90, 108) || !getb(a, "morn", morn, err) || !getb(a, "drop", drop, err)) {
    return false;
  }
  const std::size_t n = jd.size();
  for (std::size_t m : {lat.size(), lon.size(), tz.size(), tm.size(), okv.size()}) {
    if (m != n) {
      err = "`lat`, `lon`, `tz`, `tm` and `ok` must have one value per value of `jd`.";
      return false;
    }
  }
  const double nan = vdk::NaN;
  std::vector<double> ev[4];
  std::vector<int> sh(n), stw(n);
  for (std::size_t i = 0; i < n; ++i) {
    int s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    const double e4[4] = {vdk::vdev(jd[i], lat[i], lon[i], 90.833, 1, s0),
                          vdk::vdev(jd[i], lat[i], lon[i], 90.833, -1, s1),
                          vdk::vdev(jd[i], lat[i], lon[i], zen, 1, s2), vdk::vdev(jd[i], lat[i], lon[i], zen, -1, s3)};
    for (int q = 0; q < 4; ++q) ev[q].push_back(std::isnan(e4[q]) || std::isnan(jd[i]) ? nan : e4[q] / 60 + tz[i]);
    sh[i] = s1;
    stw[i] = s3;
  }
  std::vector<double> tw(n), su(n);
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  for (std::size_t i = 0; i < n; ++i) {
    tw[i] = morn ? std::max(ev[2][i], 0.0) : std::min(ev[3][i], 24.0);
    su[i] = morn ? std::max(ev[0][i], 0.0) : std::min(ev[1][i], 24.0);
    if (std::isnan(ev[morn ? 2 : 3][i])) tw[i] = nan;
    if (std::isnan(ev[morn ? 0 : 1][i])) su[i] = nan;
    if (!std::isnan(tw[i])) {
      lo = std::min(lo, tw[i]);
      hi = std::max(hi, tw[i]);
    }
  }
  const bool nowin = !std::isfinite(lo);
  if (nowin) lo = hi = nan;
  const double sg = morn ? -1 : 1;
  std::vector<double> lt(n, nan);
  double nlight = 0, ndark = 0, ntw = 0, nout = 0, nmiss = 0, nnod = 0, nm0 = 0, ntm = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const bool ok = !std::isnan(jd[i]) && !std::isnan(tm[i]) && okv[i] != 0;
    if (!std::isnan(tm[i])) {
      ntm += 1;
      nm0 += tm[i] == 0;
    }
    if (!ok) {
      nmiss += 1;
      continue;
    }
    nnod += std::isnan(tw[i]);
    const bool dk = std::isnan(tw[i]) ? stw[i] == 1 : sg * (tm[i] - tw[i]) >= 0;
    const bool dy = std::isnan(su[i]) ? sh[i] == -1 : sg * (tm[i] - su[i]) <= 0;
    int v = dk ? 2 : dy ? 1 : drop ? 3 : 1;
    if (nowin || tm[i] < lo || tm[i] > hi) v = 4;
    lt[i] = v;
    (v == 1 ? nlight : v == 2 ? ndark : v == 3 ? ntw : nout) += 1;
  }
  out = list();
  out.add("rise", vec(ev[0]));
  out.add("set", vec(ev[1]));
  out.add("dawn", vec(ev[2]));
  out.add("dusk", vec(ev[3]));
  out.add("lt", ivec(lt));
  out.add("win", vec({lo, hi, static_cast<double>(n), nlight + ndark, nlight, ndark, ntw, nout, nmiss, nnod,
                      ntm > 0 ? nm0 / ntm : nan}));
  return true;
}

// .vdor() of vodprp(): the day and night counts of each group (ref r
// from 1), the group code (from 1) and dark of each stop in the window,
// the columns z (unless nosp) and the cluster codes clus (optional);
// with zq the normal quantile, the raw and the adjusted ratios of the
// table, n the stops of each fit and fail the groups without one.
bool k_vdor(const Node &a, Node &out, std::string &err) {
  std::vector<double> dy, nt, code, dark, clv;
  Mat z;
  int r = 0;
  double zq = 0;
  bool nosp = false;
  if (!getv(a, "day", dy, err) || !getv(a, "night", nt, err) || !geti(a, "r", r, err, 1) ||
      !getv(a, "code", code, err) || !getv(a, "dark", dark, err) || !getm(a, "z", z, err, false, true) ||
      !getv(a, "clus", clv, err, false, true) || !getd(a, "zq", zq, err, 0, HUGE_VAL) || !getb(a, "nosp", nosp, err)) {
    return false;
  }
  const int ng = static_cast<int>(dy.size());
  const std::size_t nu = code.size();
  const bool hascl = has(a, "clus");
  if (nt.size() != dy.size() || r > ng || dark.size() != nu || (!nosp && static_cast<std::size_t>(z.r) != nu) ||
      (hascl && clv.size() != nu)) {
    err = "`night`, `r`, `dark`, `z` and `clus` must match `day` and `code`.";
    return false;
  }
  --r;
  const double nan = vdk::NaN;
  const std::size_t g0 = dy.size();
  std::vector<double> raw(g0), rlo(g0), rhi(g0), adj(g0, nan), alo(adj), ahi(adj), bb(adj), bse(adj), bp(adj),
      bn(adj), fail;
  const double dr = dy[static_cast<std::size_t>(r)], nr0 = nt[static_cast<std::size_t>(r)];
  for (int g = 0; g < ng; ++g) {
    const std::size_t u = static_cast<std::size_t>(g);
    const double rw = (dy[u] / dr) / (nt[u] / nr0);
    const double rs = std::sqrt(1 / dy[u] + 1 / dr + 1 / nt[u] + 1 / nr0);
    const bool bad = !std::isfinite(rs) || !std::isfinite(rw) || rw == 0;
    raw[u] = std::isfinite(rw) ? rw : nan;
    const double s = bad ? nan : rs;
    rlo[u] = g == r ? nan : raw[u] * std::exp(-zq * s);
    rhi[u] = g == r ? nan : raw[u] * std::exp(zq * s);
  }
  const int nz = nosp ? 0 : z.c;
  for (int g = 0; !nosp && g < ng; ++g) {
    if (g == r) continue;
    std::vector<std::size_t> s;
    for (std::size_t j = 0; j < nu; ++j) {
      if (code[j] == g + 1 || code[j] == r + 1) s.push_back(j);
    }
    const int m = static_cast<int>(s.size()), k0 = 2 + nz;
    vdk::Mat x(static_cast<std::size_t>(m) * static_cast<std::size_t>(k0));
    for (int i = 0; i < m; ++i) {
      const std::size_t si = s[static_cast<std::size_t>(i)];
      x[static_cast<std::size_t>(i)] = 1;
      x[static_cast<std::size_t>(i + m)] = dark[si];
      for (int j = 0; j < nz; ++j) x[static_cast<std::size_t>(i + m * (2 + j))] = z.v[si + nu * static_cast<std::size_t>(j)];
    }
    // a term that is constant or aliased in these stops is left out
    const std::vector<int> kp = vdk::keep(x, m, k0);
    vdk::Mat xk;
    for (int j : kp) {
      const std::ptrdiff_t a = static_cast<std::ptrdiff_t>(m) * j, b = a + m;
      xk.insert(xk.end(), x.begin() + a, x.begin() + b);
    }
    bn[static_cast<std::size_t>(g)] = m;
    const auto di = std::find(kp.begin(), kp.end(), 1);
    std::vector<double> yv(static_cast<std::size_t>(m)), b;
    std::vector<int> cs;
    for (int i = 0; i < m; ++i) {
      const std::size_t si = s[static_cast<std::size_t>(i)];
      yv[static_cast<std::size_t>(i)] = code[si] == g + 1;
      if (hascl) cs.push_back(static_cast<int>(clv[si]));
    }
    vdk::Mat v;
    if (di == kp.end() || !vdk::vdlgt(xk, m, static_cast<int>(kp.size()), yv, cs, hascl, b, v)) {
      fail.push_back(g + 1);
      continue;
    }
    const int i = static_cast<int>(di - kp.begin());
    const double se = std::sqrt(vdk::at2(v, static_cast<int>(kp.size()), i, i)), be = b[static_cast<std::size_t>(i)];
    const std::size_t u = static_cast<std::size_t>(g);
    adj[u] = std::exp(-be);
    alo[u] = std::exp(-be - zq * se);
    ahi[u] = std::exp(-be + zq * se);
    bb[u] = be;
    bse[u] = se;
    bp[u] = 2 * pnorm(-std::fabs(be / se));
  }
  out = list();
  out.add("raw", vec(raw));
  out.add("rlo", vec(rlo));
  out.add("rhi", vec(rhi));
  out.add("adj", vec(adj));
  out.add("lo", vec(alo));
  out.add("hi", vec(ahi));
  out.add("b", vec(bb));
  out.add("se", vec(bse));
  out.add("p", vec(bp));
  out.add("n", vec(bn));
  out.add("fail", ivec(fail));
  return true;
}


// .vdpos(): the declination dec and the equation of time eq at each jd.
bool k_vdpk(const Node &a, Node &out, std::string &err) {
  std::vector<double> jd;
  if (!getv(a, "jd", jd, err, true)) return false;
  std::vector<double> dec(jd.size()), eq(jd.size());
  for (std::size_t i = 0; i < jd.size(); ++i) vdk::vdpos(jd[i], dec[i], eq[i]);
  out = list();
  out.add("dec", vec(dec));
  out.add("eq", vec(eq));
  return true;
}

// .vdsun(): rise, set, dawn and dusk in minutes UTC (NaN when not
// reached) at each jd (lat and lon one or one per day), and sh and st
// (-1 above, 1 below, 0 crossing; NaN for a missing day) at set and dusk.
bool k_vdsn(const Node &a, Node &out, std::string &err) {
  std::vector<double> jd, lat, lon;
  double zen = 0;
  if (!getv(a, "jd", jd, err, true) || !getv(a, "lat", lat, err) || !getv(a, "lon", lon, err) ||
      !getd(a, "zen", zen, err, 90, 108)) {
    return false;
  }
  const std::size_t n = jd.size();
  if ((lat.size() != 1 && lat.size() != n) || (lon.size() != 1 && lon.size() != n)) {
    err = "`lat` and `lon` must have one value, or one per value of `jd`.";
    return false;
  }
  std::vector<double> ev[4], sh(n), st(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double la = lat[lat.size() == 1 ? 0 : i], lo = lon[lon.size() == 1 ? 0 : i];
    int s[4] = {0, 0, 0, 0};
    ev[0].push_back(vdk::vdev(jd[i], la, lo, 90.833, 1, s[0]));
    ev[1].push_back(vdk::vdev(jd[i], la, lo, 90.833, -1, s[1]));
    ev[2].push_back(vdk::vdev(jd[i], la, lo, zen, 1, s[2]));
    ev[3].push_back(vdk::vdev(jd[i], la, lo, zen, -1, s[3]));
    sh[i] = std::isnan(jd[i]) ? vdk::NaN : s[1];
    st[i] = std::isnan(jd[i]) ? vdk::NaN : s[3];
  }
  out = list();
  out.add("rise", vec(ev[0]));
  out.add("set", vec(ev[1]));
  out.add("dawn", vec(ev[2]));
  out.add("dusk", vec(ev[3]));
  out.add("sh", vec(sh));
  out.add("st", vec(st));
  return true;
}

// .vdlgt(): the logistic fit of y (0, 1) on x by IRLS, with b and its
// variance v (clustered by the codes cl when given); ok FALSE without a
// fit.
bool k_vdlk(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y, clv;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getv(a, "cl", clv, err, false, true)) return false;
  const bool hascl = has(a, "cl");
  if (y.size() != static_cast<std::size_t>(x.r) || (hascl && clv.size() != y.size())) {
    err = "`y` and `cl` must have one value per row of `x`.";
    return false;
  }
  std::vector<int> cl(clv.size());
  for (std::size_t i = 0; i < clv.size(); i++) cl[i] = static_cast<int>(clv[i]);
  std::vector<double> b;
  vdk::Mat v;
  const bool ok = vdk::vdlgt(x.v, x.r, x.c, y, cl, hascl, b, v);
  Mat vm(x.c, x.c);
  if (ok) vm.v = v;
  out = list();
  out.add("b", vec(ok ? b : std::vector<double>(static_cast<std::size_t>(x.c), 0.0)));
  out.add("v", mnode(vm));
  out.add("ok", lgl(ok));
  return true;
}

}  // namespace svk

#endif  // CLAB_SK4_H
