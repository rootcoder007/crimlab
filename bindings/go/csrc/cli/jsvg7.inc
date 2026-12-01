// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// crimlab CLI plots of the tunnelling family (Groenen and Heiser 1996,
// Psychometrika 61, 529-550): smxtnl (Figures 1 and 2), smxtun (Figure 3
// as one line per pole width), smxloc (Figures 4, 5 and 6). Every number
// comes from the core.

// Column j of a matrix sent as rows.
inline std::vector<double> mcol(const Val &m, std::size_t j) {
  std::vector<double> o;
  for (const Val &r : m.a) o.push_back(j < r.a.size() ? num0(r.a[j]) : NA);
  return o;
}

// The finite points of (x, y), y within [y0, y1].
inline It fline(const std::vector<double> &x, const std::vector<double> &y, double y0, double y1,
                const std::string &col, int lty) {
  std::vector<double> u, v;
  for (std::size_t i = 0; i < x.size() && i < y.size(); ++i) {
    if (!std::isfinite(y[i]) || y[i] < y0 || y[i] > y1) continue;
    u.push_back(x[i]);
    v.push_back(y[i]);
  }
  return line(u, v, col, lty, 1.6);
}

// smxtnl: which = "slice" (Figure 2: log tau along X* + t (Xo - X*)) or
// "major" (Figure 1: the stress on that line and the SMACOF majorizers at
// t0 and t1).
inline bool rsmxtnl(In s) {
  const Val &S = get(s.d, "slice");
  if (S.a.empty()) return s.c.fail("plot: no tunnelling step was made (`ntun` = 0).");
  std::string w = "slice";
  if (!str1(opt(s, "which"), w) || (w != "slice" && w != "major")) {
    return s.c.fail("plot: `which` must be \"slice\" or \"major\".");
  }
  const std::vector<double> t = mcol(S, 0);
  const bool sl = w == "slice";
  const std::vector<double> y = mcol(S, sl ? 1 : 2);
  Pan p = frame(sl ? "Slice of the tunnelling function" : "Stress and two majorizing functions", "t",
                sl ? "log tau" : "Stress");
  std::vector<double> fy;
  for (double e : y) {
    if (std::isfinite(e)) fy.push_back(e);
  }
  rng(fy, p.y0, p.y1);
  if (!sl) p.y1 = p.y0 + 1.5 * (p.y1 - p.y0);
  p.x0 = t.front();
  p.x1 = t.back();
  p.it.push_back(fline(t, y, p.y0, p.y1, "#000000", 1));
  if (sl) {
    p.it.push_back(ref(0, p.y0, 0, p.y1, 3));
    p.it.push_back(ref(1, p.y0, 1, p.y1, 3));
    p.it.push_back(text(0, p.y1, "X*", 1));
    p.it.push_back(text(1, p.y1, "Xo", 1));
  } else {
    const std::vector<double> ts = nv(s.d, "tsup");
    p.it.push_back(fline(t, mcol(S, 3), p.y0, p.y1, "#000000", 2));
    p.it.push_back(fline(t, mcol(S, 4), p.y0, p.y1, "#000000", 3));
    for (std::size_t k = 0; k < ts.size() && k < 2; ++k) {
      p.it.push_back(ref(ts[k], p.y0, ts[k], p.y1, 3));
      p.it.push_back(text(ts[k], p.y0, k == 0 ? "t0" : "t1", 1));
    }
  }
  push(s, p);
  return true;
}

// smxtun: iterations of the tunnelling step against 1/lambda, one line per
// pole width (Figure 3 read as curves).
inline bool rsmxtun(In s) {
  const std::vector<double> x = nv(s.d, "x"), om = nv(s.d, "y");
  const Val &Z = get(s.d, "z");
  Pan p = frame("Iterations of the tunnelling step", "pole strength 1/lambda", "iterations");
  rng(x, p.x0, p.x1);
  rng(cat(flatm(Z), {0.0}), p.y0, p.y1);
  for (std::size_t j = 0; j < om.size(); ++j) {
    const std::vector<double> y = mcol(Z, j);
    p.it.push_back(line(x, y, "#000000", 1 + static_cast<int>(j % 6), 1.2));
    p.it.push_back(text(x.back(), y.back(), "omega " + gfmt(om[j], 4), 0));
  }
  push(s, p);
  return true;
}

// One configuration k (rows k n .. k n + n - 1 of conf) as labelled points.
inline Pan lconf(const Val &C, std::size_t k, std::size_t n, const ax::Cols &lb, const std::string &main) {
  std::vector<double> x, y;
  for (std::size_t i = 0; i < n && k * n + i < C.a.size(); ++i) {
    const Val &r = C.a[k * n + i];
    x.push_back(num0(r.a[0]));
    y.push_back(r.a.size() > 1 ? num0(r.a[1]) : 0.0);
  }
  Pan p = frame("", "", "");
  p.main = main;
  rng(x, p.x0, p.x1);
  rng(y, p.y0, p.y1);
  p.it.push_back(pts(x, y, "#000000", 16, 2));
  for (std::size_t i = 0; i < x.size(); ++i) {
    p.it.push_back(text(x[i], y[i], i < lb.size() ? lb[i] : std::to_string(i + 1), 0));
  }
  return p;
}

// smxloc: which = "hist" (Figure 4: the stress of the local minima),
// "minima" (Figure 5: the nine best, stress and percent of starts) or
// "config" (Figure 6: the best); lab: object labels.
inline bool rsmxloc(In s) {
  std::string w = "hist";
  if (!str1(opt(s, "which"), w) || (w != "hist" && w != "minima" && w != "config")) {
    return s.c.fail("plot: `which` must be \"hist\", \"minima\" or \"config\".");
  }
  const std::vector<double> ms = nv(s.d, "mstress"), pc = nv(s.d, "pct");
  const Val &C = get(s.d, "conf");
  const std::size_t nm = ms.size(), n = nm > 0 ? C.a.size() / nm : 0;
  const ax::Cols lb = sv_(s.a, "lab");
  if (w == "hist") {
    Pan p = frame("Local minima", "stress", "number of local minima");
    double a, b;
    rng(ms, a, b);
    const int nb = 30;
    std::vector<double> cn(nb, 0.0);
    for (double e : ms) cn[std::min<std::size_t>(nb - 1, static_cast<std::size_t>((e - a) / (b - a) * nb))] += 1;
    p.x0 = a;
    p.x1 = b;
    rng(cat(cn, {0.0}), p.y0, p.y1);
    for (int k = 0; k < nb; ++k) {
      const double l = a + (b - a) * k / nb, r = a + (b - a) * (k + 1) / nb;
      p.it.push_back(poly({l, r, r, l}, {0, 0, cn[static_cast<std::size_t>(k)], cn[static_cast<std::size_t>(k)]}, "#BDBDBD", 1, "#000000"));
    }
    push(s, p);
    return true;
  }
  const std::size_t nk = w == "config" ? 1 : std::min<std::size_t>(9, nm);
  for (std::size_t k = 0; k < nk; ++k) {
    push(s, lconf(C, k, n, lb, "stress = " + gfmt(ms[k], 8) + " (" + gfmt(pc[k], 3) + "%)"));
  }
  s.f.nc = nk > 1 ? 3 : 1;
  return true;
}
