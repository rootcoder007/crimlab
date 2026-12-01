// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(): plot() of the results of erlq, erlstf, erlcmp, rotcov,
// shmin, howprf, hwfc, fcroll, trfgr, crtrt and ebsafe, as their R
// methods draw them (R/opsplot.R): the same series, reference lines,
// titles, axis labels and keys. Included by jsvg.inc inside namespace sv,
// after jsvg5.inc.

// Erlang C at load a with c servers (the recursion of erlq()).
inline double erlc(double a, double c) {
  double b = 1;
  for (double k = 1; k <= c; k += 1) b = a * b / (k + a * b);
  return c * b / (c - a * (1 - b));
}

// .opswhere(): the emptiest corner for the key (SVG corner numbers:
// 1 top right, 0 top left, 3 bottom right, 2 bottom left, in that order
// of preference).
inline int wcorner(const std::vector<double> &x, const std::vector<double> &y) {
  std::vector<double> a, b;
  for (std::size_t i = 0; i < x.size() && i < y.size(); ++i) {
    if (std::isfinite(x[i]) && std::isfinite(y[i])) {
      a.push_back(x[i]);
      b.push_back(y[i]);
    }
  }
  if (a.empty()) return 1;
  const double x0 = *std::min_element(a.begin(), a.end()), x1 = *std::max_element(a.begin(), a.end());
  const double y0 = *std::min_element(b.begin(), b.end()), y1 = *std::max_element(b.begin(), b.end());
  int n[4] = {0, 0, 0, 0};
  for (std::size_t i = 0; i < a.size(); ++i) {
    const double fx = x1 > x0 ? (a[i] - x0) / (x1 - x0) : 0.5, fy = y1 > y0 ? (b[i] - y0) / (y1 - y0) : 0.5;
    n[0] += fx > 0.7 && fy > 0.7;
    n[1] += fx < 0.3 && fy > 0.7;
    n[2] += fx > 0.7 && fy < 0.3;
    n[3] += fx < 0.3 && fy < 0.3;
  }
  const int code[] = {1, 0, 3, 2};
  int best = 0;
  for (int k = 1; k < 4; ++k) {
    if (n[k] < n[best]) best = k;
  }
  return code[best];
}
inline int wcorner(const Grp &g) {
  std::vector<double> x = g.x, y = g.y;
  for (std::size_t i = 0; i < g.lo.size() && i < g.x.size(); ++i) {
    x.push_back(g.x[i]);
    y.push_back(g.lo[i]);
    x.push_back(g.x[i]);
    y.push_back(g.hi[i]);
  }
  return wcorner(x, y);
}

inline std::string fmt3(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%.3g", v);
  return b;
}

inline bool rerlq(In s) {
  CK(need(s, "erlq", {"tab"}));
  const Val &t = get(s.d, "tab");
  const std::vector<double> ld = nv(t, "load"), mu = nv(t, "mu");
  std::vector<double> u;
  for (double a : ld) {
    if (a > 0 && std::find(u.begin(), u.end(), a) == u.end() && u.size() < 6) u.push_back(a);
  }
  Grp g;
  for (double a : u) {
    for (double c = std::floor(a) + 1; c <= std::ceil(a + 4 * std::sqrt(a)) + 5; c += 1) {
      g.x.push_back(c);
      g.y.push_back(erlc(a, c));
      g.g.push_back("load " + fmt3(a));
    }
  }
  titled(g, "Probability of waiting by servers", "Servers", "P(wait)");
  g.corner = wcorner(g);
  push(s, grp(s.f, g));
  return true;
}

inline bool rerlstf(In s) {
  CK(need(s, "erlstf", {"tab"}));
  const Val &t = get(s.d, "tab");
  const std::vector<double> lam = nv(t, "lam"), c = nv(t, "c"), mu = nv(t, "mu");
  Grp g;
  for (int k = 0; k < 2; ++k) {
    for (std::size_t i = 0; i < lam.size(); ++i) {
      g.x.push_back(static_cast<double>(i + 1));
      g.y.push_back(k == 0 ? lam[i] : c[i] * mu[i]);
      g.g.push_back(k == 0 ? "arrival rate" : "capacity c mu");
    }
  }
  g.type = 's';
  titled(g, "Arrivals and staffing", "Period", "Rate");
  g.corner = wcorner(g);
  push(s, grp(s.f, g));
  if (has(s.d, "tv") && get(s.d, "tv").t == Val::OBJ) {
    const Val &v = get(s.d, "tv");
    Grp d;
    d.x = nv(v, "t");
    d.y = nv(v, "pd");
    d.g.assign(d.x.size(), "P(delay)");
    d.type = 'l';
    if (str(get(s.d, "by")) == "pw") d.ref = num1(get(s.d, "tgt"));
    titled(d, "Probability of delay over the cycle", "Time", "P(delay)");
    push(s, grp(s.f, d));
  }
  return true;
}

inline bool rerlcmp(In s) {
  CK(need(s, "erlcmp", {"tab", "curve"}));
  const Val &cv = get(s.d, "curve"), &t = get(s.d, "tab");
  Grp d;
  d.x = nv(cv, "t");
  d.y = nv(cv, "pd");
  d.g = sv_(cv, "rule");
  d.type = 'l';
  d.ref = num1(get(s.d, "tgt"));
  titled(d, "Probability of delay by rule", "Time", "P(delay)");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  push(s, bars(s.f, nv(t, "pdmax"), sv_(t, "rule"), "Largest probability of delay", "P(delay)",
               num1(get(s.d, "tgt"))));
  return true;
}

inline bool rrotcov(In s) {
  CK(need(s, "rotcov", {"how"}));
  Grp d;
  d.y = nv(s.d, "how");
  for (std::size_t i = 0; i < d.y.size(); ++i) {
    d.x.push_back(static_cast<double>(i));
    d.g.push_back("on duty");
  }
  d.type = 's';
  titled(d, "Officers on duty by hour of week", "Hour of week", "Officers");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rshmin(In s) {
  CK(need(s, "shmin", {"cov", "dem"}));
  const std::vector<double> cv = nv(s.d, "cov"), dm = nv(s.d, "dem");
  Grp d;
  for (int k = 0; k < 2; ++k) {
    const std::vector<double> &v = k == 0 ? cv : dm;
    for (std::size_t i = 0; i < v.size(); ++i) {
      d.x.push_back(static_cast<double>(i));
      d.y.push_back(v[i]);
      d.g.push_back(k == 0 ? "cover" : "demand");
    }
  }
  d.type = 's';
  titled(d, "Cover and demand by hour", "Hour", "Staff");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rhowprf(In s) {
  CK(need(s, "howprf", {"tab"}));
  const Val &t = get(s.d, "tab");
  const std::vector<double> m = nv(t, "mean");
  const ax::Cols dn = {"Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"};
  ax::Cols hr;
  for (int h = 0; h < 24; ++h) hr.push_back(std::to_string(h));
  std::vector<std::vector<double>> g(7, std::vector<double>(24, NA));
  for (std::size_t i = 0; i < m.size() && i < 168; ++i) g[i / 24][i % 24] = m[i];
  push(s, grid(s.f, g, dn, hr, "Mean events by hour of week", "Hour", "", false, 0));
  return true;
}

inline bool rhwfc(In s) {
  CK(need(s, "hwfc", {"y", "fit", "fc"}));
  const std::vector<double> y = nv(s.d, "y"), ft = nv(s.d, "fit");
  const Val &fc = get(s.d, "fc");
  const std::vector<double> ff = nv(fc, "fit"), lo = nv(fc, "lo"), hi = nv(fc, "hi");
  const double n = static_cast<double>(y.size()), f = static_cast<double>(ft.size());
  Grp d;
  for (std::size_t i = 0; i < y.size(); ++i) {
    d.x.push_back(static_cast<double>(i + 1));
    d.y.push_back(y[i]);
    d.g.push_back("observed");
    d.lo.push_back(NA);
    d.hi.push_back(NA);
  }
  for (std::size_t i = 0; i < ft.size(); ++i) {
    d.x.push_back(static_cast<double>(i + 1) + n - f);
    d.y.push_back(ft[i]);
    d.g.push_back("fitted");
    d.lo.push_back(NA);
    d.hi.push_back(NA);
  }
  for (std::size_t i = 0; i < ff.size(); ++i) {
    d.x.push_back(n + static_cast<double>(i + 1));
    d.y.push_back(ff[i]);
    d.g.push_back("forecast");
    d.lo.push_back(i < lo.size() ? lo[i] : NA);
    d.hi.push_back(i < hi.size() ? hi[i] : NA);
  }
  d.type = 'l';
  titled(d, "Holt-Winters forecast", "Time", "");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rfcroll(In s) {
  CK(need(s, "fcroll", {"tab"}));
  const Val &t = get(s.d, "tab");
  Grp d;
  d.x = nv(t, "h");
  d.y = nv(t, "mae");
  d.g = sv_(t, "mthd");
  titled(d, "Mean absolute error by horizon", "Horizon", "MAE");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rtrfgr(In s) {
  CK(need(s, "trfgr", {"tab", "dat"}));
  const Val &t = get(s.d, "tab"), &dt = get(s.d, "dat");
  const ax::Cols gs = sv_(t, "grp"), dg = sv_(dt, "grp");
  const std::vector<double> bb = nv(t, "b"), yr = nv(dt, "year"), aa = nv(dt, "aadt");
  Grp d;
  int k = 0;
  for (std::size_t j = 0; j < gs.size() && k < 6; ++j) {
    if (!std::isfinite(bb[j])) continue;
    ++k;
    std::vector<std::size_t> ix;
    for (std::size_t i = 0; i < dg.size(); ++i) {
      if (dg[i] == gs[j] && std::isfinite(aa[i]) && aa[i] > 0) ix.push_back(i);
    }
    std::stable_sort(ix.begin(), ix.end(), [&](std::size_t a, std::size_t b) { return yr[a] < yr[b]; });
    std::vector<double> ly, ty;
    for (std::size_t i : ix) {
      ly.push_back(std::log(aa[i]));
      ty.push_back(yr[i]);
    }
    double my = 0, mt = 0;
    for (std::size_t i = 0; i < ly.size(); ++i) {
      my += ly[i] / static_cast<double>(ly.size());
      mt += ty[i] / static_cast<double>(ty.size());
    }
    const double a0 = my - bb[j] * mt;
    for (int w = 0; w < 2; ++w) {
      for (std::size_t i : ix) {
        d.x.push_back(yr[i]);
        d.y.push_back(w == 0 ? aa[i] : std::exp(a0 + bb[j] * yr[i]));
        d.g.push_back(w == 0 ? gs[j] : gs[j] + " trend");
      }
    }
  }
  titled(d, "Volume by year", "Year", "AADT");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rcrtrt(In s) {
  CK(need(s, "crtrt", {"rate", "expo", "rc"}));
  const std::vector<double> r = nv(s.d, "rate"), ex = nv(s.d, "expo"), rc = nv(s.d, "rc"), ra = nv(s.d, "ra");
  const ax::Cols g = sv_(s.d, "grp");
  double pp = NA;
  for (std::size_t i = 0; i < r.size(); ++i) {
    const double v = (rc[i] - ra[i] - 1 / (2 * ex[i])) / std::sqrt(ra[i] / ex[i]);
    if (std::isfinite(v)) {
      pp = v;
      break;
    }
  }
  const double lo = *std::min_element(ex.begin(), ex.end()), hi = *std::max_element(ex.begin(), ex.end());
  Grp d;
  ax::Cols seen;
  for (std::size_t i = 0; i < g.size(); ++i) {
    if (std::find(seen.begin(), seen.end(), g[i]) != seen.end()) continue;
    seen.push_back(g[i]);
    for (int k = 0; k < 60; ++k) {
      const double m = std::exp(std::log(lo) + (std::log(hi) - std::log(lo)) * k / 59.0);
      d.x.push_back(m);
      d.y.push_back(ra[i] + pp * std::sqrt(ra[i] / m) + 1 / (2 * m));
      d.g.push_back("critical " + g[i]);
    }
  }
  d.type = 'l';
  titled(d, "Crash rate and critical rate", "Exposure", "Rate");
  d.corner = wcorner(cat(d.x, ex), cat(d.y, r));
  Pan p = grp(s.f, d);
  double y0 = p.y0, y1 = p.y1;
  for (double v : r) {
    if (std::isfinite(v)) {
      y0 = std::min(y0, v);
      y1 = std::max(y1, v);
    }
  }
  p.y0 = y0;
  p.y1 = y1;
  std::vector<double> fx, fy, ox, oy;
  const Val &flv = get(s.d, "flag");
  for (std::size_t i = 0; i < r.size(); ++i) {
    const bool f = flv.t == Val::ARR && i < flv.a.size() && flv.a[i].t == Val::BOOL && flv.a[i].b;
    (f ? fx : ox).push_back(ex[i]);
    (f ? fy : oy).push_back(r[i]);
  }
  p.it.push_back(pts(fx, fy, "#000000", 0));
  p.it.push_back(pts(ox, oy, "#000000", 2));
  push(s, p);
  return true;
}

inline bool rebsafe(In s) {
  CK(need(s, "ebsafe", {"tab"}));
  const Val &t = get(s.d, "tab");
  const bool ba = has(s.d, "theta");
  Grp d;
  const char *k1[] = {"expected without treatment", "observed"};
  const char *k2[] = {"EB estimate", "observed", "predicted"};
  const std::vector<std::vector<double>> v = ba ? std::vector<std::vector<double>>{nv(t, "lam"), nv(t, "xa")}
                                                : std::vector<std::vector<double>>{nv(t, "eb"), nv(t, "obs"), nv(t, "pred")};
  for (std::size_t k = 0; k < v.size(); ++k) {
    for (std::size_t i = 0; i < v[k].size(); ++i) {
      d.x.push_back(static_cast<double>(i + 1));
      d.y.push_back(v[k][i]);
      d.g.push_back(ba ? k1[k] : k2[k]);
    }
  }
  titled(d, ba ? "Expected and observed collisions after" : "Empirical Bayes estimates", "Site", "Collisions");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}
