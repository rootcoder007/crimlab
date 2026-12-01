// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(), fifth part: plot() of the results of cartr, cateq, cmprk,
// crcar, cstcrv, gbtrj, itsreg, locqt, mlvlgt, qntreg, ratetc, rfcls,
// rskval, sgbst and sndcmp, as their R methods draw them (R/lrncart.R,
// R/cateq.R, R/cmprk.R, R/plotm.R, R/cstcrv.R, R/itsreg.R, R/locqt.R,
// R/mlvlgt.R, R/qntreg.R, R/ratetc.R, R/lrnrf.R, R/rskval.R, R/lrnbst.R,
// R/sndcmp.R): the same series, intervals, reference lines, titles, axis
// labels and keys. The options of those methods are plotsvg()'s: `stack`
// (cmprk), `by` (cstcrv), `term` (qntreg). Included by jsvg.inc inside
// namespace sv, after jsvg4.inc.

// A plot option given to plotsvg() (null when left out).
inline const Val &opt(In s, const char *k) { return (*s.c.in).t == Val::OBJ ? s.c[k] : nul; }
inline It pts(const std::vector<double> &x, const std::vector<double> &y, const std::string &col, int pc = 0,
              double r = 3.4) {
  It i = line(x, y, col);
  i.kind = PTS;
  i.pch = pc;
  i.r = r;
  return i;
}
// segments from (x, lo) to (x, hi) where both ends are finite
inline It vsegs(const std::vector<double> &x, const std::vector<double> &l, const std::vector<double> &h,
                const std::string &col, double lw = 1.6) {
  It sg;
  sg.kind = SEG;
  sg.lw = lw;
  sg.col = col;
  for (std::size_t i = 0; i < x.size() && i < l.size() && i < h.size(); ++i) {
    if (!std::isfinite(l[i]) || !std::isfinite(h[i])) continue;
    sg.x.insert(sg.x.end(), {x[i], x[i]});
    sg.y.insert(sg.y.end(), {l[i], h[i]});
  }
  return sg;
}
inline std::vector<double> cat(std::vector<double> a, const std::vector<double> &b) {
  a.insert(a.end(), b.begin(), b.end());
  return a;
}

// cartr: the subtree kept, its leaves evenly spaced in their order, each
// split above the middle of its children, height by depth; the split
// above a node, the forecast and the rows below a leaf.
inline bool rcartr(In s) {
  CK(need(s, "cartr", {"tree", "cp"}));
  const Val &t = get(s.d, "tree");
  const std::vector<double> nd = nv(t, "node"), cut = nv(t, "cut"), nn = nv(t, "n");
  const ax::Cols var = sv_(t, "var"), yv = sv_(t, "yval"), lf_ = sv_(t, "left");
  const std::vector<double> yn = nv(t, "yval");
  const std::size_t n = nd.size();
  const bool reg = str(get(s.d, "type")) == "reg";
  std::vector<bool> lf(n);
  std::vector<std::size_t> pk(n, n);
  for (std::size_t i = 0; i < n; ++i) {
    lf[i] = var[i] == "<leaf>";
    const double up = std::floor(nd[i] / 2);
    for (std::size_t j = 0; j < i; ++j) {
      if (nd[j] == up) pk[i] = j;
    }
  }
  std::vector<double> xs(n, 0.0), ys(n);
  double nl = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (lf[i]) xs[i] = ++nl;
    ys[i] = -std::floor(std::log2(nd[i]));
  }
  for (std::size_t i = n; i-- > 0;) {
    if (lf[i]) continue;
    double sm = 0, k = 0;
    for (std::size_t j = 0; j < n; ++j) {
      if (pk[j] == i) {
        sm += xs[j];
        k += 1;
      }
    }
    if (k > 0) xs[i] = sm / k;
  }
  Pan p = frame("", "", "");
  p.x0 = 0.5;
  p.x1 = std::max(nl, 1.0) + 0.5;
  p.y0 = lo(ys) - 0.5;
  p.y1 = 0.3;
  p.pad = false;
  p.box = false;
  p.ax.none = p.ay.none = true;
  It sg;
  sg.kind = SEG;
  sg.lw = 1;
  for (std::size_t i = 1; i < n; ++i) {
    if (pk[i] >= n) continue;
    const double px = xs[pk[i]], py = ys[pk[i]];
    sg.x.insert(sg.x.end(), {px, xs[i], xs[i], xs[i]});
    sg.y.insert(sg.y.end(), {py, py, py, ys[i]});
  }
  p.it.push_back(sg);
  for (std::size_t i = 0; i < n; ++i) {
    if (!lf[i]) {
      const bool cs = i < lf_.size() && !lf_[i].empty() && lf_[i] != "NA";
      p.it.push_back(text(xs[i], ys[i] + 0.12, cs ? var[i] + " in {" + lf_[i] + "}" : var[i] + " <= " + gfmt(cut[i], 3),
                          1));
    } else {
      p.it.push_back(text(xs[i], ys[i] - 0.14, reg ? gfmt(yn[i], 3) : yv[i], 1));
      p.it.push_back(text(xs[i], ys[i] - 0.3, "n=" + gfmt(nn[i], 15), 1));
    }
  }
  push(s, p);
  return true;
}

// cateq: each group's effect with its interval, a dotted line at 0.
inline bool rcateq(In s) {
  CK(need(s, "cateq", {"grp"}));
  const Val &g = get(s.d, "grp");
  const std::vector<double> x = nv(g, "group"), e = nv(g, "est"), l = nv(g, "lo"), h = nv(g, "hi");
  Pan p = frame("", "Group by predicted effect", "Average treatment effect");
  rng(x, p.x0, p.x1);
  rng(cat(l, h), p.y0, p.y1);
  ax::Cols lb;
  for (double v : x) lb.push_back(gfmt(v, 15));
  labs(p.ax, lb, x, true);
  const double wx = p.x1 - p.x0;
  p.it.push_back(ref(p.x0 - wx, 0, p.x1 + wx, 0, 3));
  p.it.push_back(vsegs(x, l, h, "#000000", 1));
  p.it.push_back(pts(x, e, "#000000"));
  push(s, p);
  return true;
}

// cmprk: each cause's cumulative incidence as steps from (0, 0), a line
// type per group; with `stack` a panel per group with the causes stacked.
inline bool rcmprk(In s) {
  CK(need(s, "cmprk", {"cif"}));
  bool st = false;
  const Val &so = opt(s, "stack");
  if (so.t != Val::NUL && !(so.t == Val::BOOL || (so.t == Val::ARR && so.a.size() == 1 && so.a[0].t == Val::BOOL))) {
    return s.c.fail("`stack` must be TRUE or FALSE.");
  }
  if (so.t != Val::NUL) st = so.t == Val::BOOL ? so.b : so.a[0].b;
  const Val &d = get(s.d, "cif");
  const ax::Cols gr = sv_(d, "grp"), ca = sv_(d, "cause");
  const std::vector<double> tm = nv(d, "time"), ci = nv(d, "cif");
  const ax::Cols cs = lvls(ca), gs = lvls(gr), cl = cols(s.f, sat<int>(cs.size()));
  const std::vector<double> xs0 = cat({0.0}, tm);
  double x0, x1;
  rng(xs0, x0, x1);
  auto key = [&](Pan &p) {
    for (std::size_t k = 0; k < cs.size(); ++k) p.key.push_back({cs[k], cl[k], 1, -1});
  };
  if (!st) {
    Pan p = frame("Cumulative incidence", "Time", "Cumulative incidence");
    p.x0 = x0;
    p.x1 = x1;
    p.y0 = 0;
    p.y1 = hi(ci);
    if (!(p.y1 > 0)) p.y1 = 1;
    for (std::size_t g = 0; g < gs.size(); ++g) {
      for (std::size_t k = 0; k < cs.size(); ++k) {
        std::vector<double> x = {0}, y = {0};
        for (std::size_t i = 0; i < tm.size(); ++i) {
          if (gr[i] == gs[g] && ca[i] == cs[k]) {
            x.push_back(tm[i]);
            y.push_back(ci[i]);
          }
        }
        It ln = line(x, y, cl[k], sat<int>(g) + 1, 2);
        ln.kind = STEP;
        p.it.push_back(ln);
      }
    }
    key(p);
    if (gs.size() > 1) {
      for (std::size_t g = 0; g < gs.size(); ++g) p.key.push_back({gs[g], "#000000", sat<int>(g) + 1, -1});
    }
    p.corner = 0;
    push(s, p);
    return true;
  }
  for (std::size_t g = 0; g < gs.size(); ++g) {
    Pan p = frame(gs.size() > 1 ? gs[g].c_str() : "Cumulative incidence", "Time", "Cumulative incidence");
    p.x0 = x0;
    p.x1 = x1;
    p.y0 = 0;
    p.y1 = 1;
    std::vector<double> base;
    std::vector<double> tx;
    for (std::size_t k = 0; k < cs.size(); ++k) {
      std::vector<double> x = {0}, y = {0};
      for (std::size_t i = 0; i < tm.size(); ++i) {
        if (gr[i] == gs[g] && ca[i] == cs[k]) {
          x.push_back(tm[i]);
          y.push_back(ci[i]);
        }
      }
      if (base.size() != y.size()) base.assign(y.size(), 0.0);
      // the step outline of base + y over base, as .crdraw() fills it
      const std::size_t m = x.size();
      std::vector<double> qx, qh, ql;
      for (std::size_t i = 0; i < m; ++i) {
        if (i > 0) {
          qx.push_back(x[i]);
          qh.push_back(base[i - 1] + y[i - 1]);
          ql.push_back(base[i - 1]);
        }
        qx.push_back(x[i]);
        qh.push_back(base[i] + y[i]);
        ql.push_back(base[i]);
      }
      std::vector<double> px = qx, py = qh;
      for (std::size_t i = qx.size(); i-- > 0;) {
        px.push_back(qx[i]);
        py.push_back(ql[i]);
      }
      p.it.push_back(poly(px, py, cl[k], 1, "none"));
      for (std::size_t i = 0; i < m; ++i) base[i] += y[i];
    }
    key(p);
    p.corner = 0;
    push(s, p);
  }
  return true;
}

// crcar: the share of persons offending in each period and by it.
inline bool rcrcar(In s) {
  CK(need(s, "crcar", {"pop"}));
  const Val &d = get(s.d, "pop");
  Grp g = series(get(d, "time"), {"in the period", "by the period"}, {nv(d, "prev"), nv(d, "cum")});
  titled(g, "Participation in offending", "Period", "Share of persons observed");
  push(s, grp(s.f, g));
  return true;
}

// cstcrv (by "cost" or "share") and ratetc: the curve as points joined
// by lines, its interval dashed; cstcrv from (0, 0) with a dotted line to
// the gain of treating all, ratetc with a dotted line at 0.
inline Pan curve(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &l,
                 const std::vector<double> &h, const char *xlab, const char *ylab) {
  Pan p = frame("", xlab, ylab);
  rng(x, p.x0, p.x1);
  rng(cat(cat(cat({0.0}, y), l), h), p.y0, p.y1);
  p.it.push_back(line(x, y, "#000000", 1, 1.6));
  p.it.push_back(pts(x, y, "#000000"));
  bool na = false;
  for (double e : cat(l, h)) na = na || !std::isfinite(e);
  if (!na && !l.empty()) {
    std::vector<double> xl = x, ll = l, hh = h;
    if (xl.size() > ll.size()) xl.erase(xl.begin(), xl.begin() + sat<std::ptrdiff_t>(xl.size() - ll.size()));
    p.it.push_back(line(xl, ll, "#000000", 2, 1.2));
    p.it.push_back(line(xl, hh, "#000000", 2, 1.2));
  }
  return p;
}
inline bool rcstcrv(In s) {
  CK(need(s, "cstcrv", {"curve", "tot"}));
  std::string by = "cost";
  if (!str1(opt(s, "by"), by) || (by != "cost" && by != "share")) {
    return s.c.fail("`by` must be one of \"cost\", \"share\".");
  }
  const Val &t = get(s.d, "curve");
  const std::vector<double> h = nv(t, by == "cost" ? "cost" : "q"), gn = nv(t, "gain");
  const Val &tt = get(s.d, "tot");
  const double end = by == "cost" ? num1(get(tt, "cost")) : 1.0, tg = num1(get(tt, "gain"));
  Pan p = curve(cat({0.0}, h), cat({0.0}, gn), nv(t, "lo"), nv(t, "hi"),
                by == "cost" ? "Cost per row" : "Share treated, by priority", "Gain per row");
  p.it.push_back(ref(0, 0, end, tg, 3));
  push(s, p);
  return true;
}
inline bool rratetc(In s) {
  CK(need(s, "ratetc", {"toc"}));
  const Val &t = get(s.d, "toc");
  Pan p = curve(nv(t, "q"), nv(t, "est"), nv(t, "lo"), nv(t, "hi"), "Share treated, by priority",
                "Effect among the treated less the average effect");
  const double wx = p.x1 - p.x0;
  p.it.push_back(ref(p.x0 - wx, 0, p.x1 + wx, 0, 3));
  push(s, p);
  return true;
}

// gbtrj: each group's fitted line and its observed means, the key with
// each group's share.
inline bool rgbtrj(In s) {
  CK(need(s, "gbtrj", {"fit", "groups"}));
  const Val &d = get(s.d, "fit");
  const std::vector<double> tm = nv(d, "time"), gp = nv(d, "group"), ft = nv(d, "fit"), ob = nv(d, "obs");
  const std::vector<double> sh = nv(get(s.d, "groups"), "share");
  const ax::Cols cl = cols(s.f, sat<int>(sh.size()));
  Pan p = frame("Group trajectories: fitted lines, observed means", "Time", "Outcome");
  rng(tm, p.x0, p.x1);
  rng(cat(ft, ob), p.y0, p.y1);
  for (std::size_t j = 0; j < sh.size(); ++j) {
    std::vector<double> x, f, o;
    for (std::size_t i = 0; i < tm.size(); ++i) {
      if (gp[i] == static_cast<double>(j + 1)) {
        x.push_back(tm[i]);
        f.push_back(ft[i]);
        o.push_back(ob[i]);
      }
    }
    p.it.push_back(line(x, f, cl[j], sat<int>(j) + 1, 2));
    p.it.push_back(pts(x, o, cl[j], pch(j)));
    char b[64];
    std::snprintf(b, sizeof b, "group %zu (%.1f%%)", j + 1, 100 * sh[j]);
    p.key.push_back({b, cl[j], sat<int>(j) + 1, pch(j)});
  }
  p.corner = 1;
  push(s, p);
  return true;
}

// itsreg: the series, the fit and, after the interruption, the
// counterfactual with its band; a dotted line at the interruption.
inline bool ritsreg(In s) {
  CK(need(s, "itsreg", {"fit"}));
  const Val &d = get(s.d, "fit");
  const std::vector<double> t = nv(d, "t"), y = nv(d, "y"), f = nv(d, "fit"), cf = nv(d, "cf"), cl = nv(d, "cflo"),
                            ch = nv(d, "cfhi");
  const double at = ax::nums(get(s.d, "at")).empty() ? NA : ax::nums(get(s.d, "at"))[0];
  Grp g;
  const char *nm[] = {"observed", "fitted", "counterfactual"};
  for (int k = 0; k < 3; ++k) {
    for (std::size_t i = 0; i < t.size(); ++i) {
      const bool po = t[i] > at;
      g.x.push_back(t[i]);
      g.y.push_back(k == 0 ? y[i] : k == 1 ? f[i] : (po ? cf[i] : NA));
      g.lo.push_back(k == 2 && po ? cl[i] : NA);
      g.hi.push_back(k == 2 && po ? ch[i] : NA);
      g.g.push_back(nm[k]);
    }
  }
  titled(g, "Interrupted time series", "Period", "");
  g.vref = at;
  g.corner = 0;
  push(s, grp(s.f, g));
  return true;
}

// locqt: log2 of each quotient as diverging shades around 0, the
// quotient rounded to 2 decimals in each cell.
inline bool rlocqt(In s) {
  CK(need(s, "locqt", {"lq", "tab"}));
  const std::vector<std::vector<double>> q = mat(get(s.d, "lq"));
  const Val &t = get(s.d, "tab");
  const ax::Cols ar = lvls(sv_(t, "area")), ty = lvls(sv_(t, "type"));
  std::vector<std::vector<double>> l = q;
  std::vector<ax::Cols> lab(q.size());
  for (std::size_t i = 0; i < q.size(); ++i) {
    for (std::size_t j = 0; j < q[i].size(); ++j) {
      const double v = q[i][j] > 0 ? std::log2(q[i][j]) : NA;
      l[i][j] = std::isfinite(v) ? v : NA;
      lab[i].push_back(std::isfinite(q[i][j]) ? num(std::round(q[i][j] * 100) / 100, 2) : "NA");
    }
  }
  push(s, grid(s.f, l, ar, ty, "Location quotient", "Type", "", true, 0, lab));
  return true;
}

// mlvlgt: each group's random intercept with its interval, the largest
// first, a dashed line at 0.
inline bool rmlvlgt(In s) {
  CK(need(s, "mlvlgt", {"re"}));
  const Val &r = get(s.d, "re");
  const ax::Cols g = sv_(r, "grp");
  const std::vector<double> m = nv(r, "mean"), l = nv(r, "lo"), h = nv(r, "hi");
  std::vector<std::size_t> o = desc(m);
  Dots d;
  for (std::size_t i : o) {
    d.lab.push_back(g[i]);
    d.est.push_back(m[i]);
    d.lo.push_back(i < l.size() ? l[i] : NA);
    d.hi.push_back(i < h.size() ? h[i] : NA);
  }
  d.main = "Group effects with their intervals";
  d.xlab = "Random intercept (log odds)";
  d.ref = 0;
  push(s, dots(s.f, d));
  return true;
}

// qntreg: one term's coefficient over the quantiles with its intervals,
// the least-squares coefficient dashed.
inline bool rqntreg(In s) {
  CK(need(s, "qntreg", {"coef", "ols"}));
  const Val &ol = get(s.d, "ols");
  const ax::Cols tm = ol.k;
  std::string term = tm.empty() ? "" : tm[std::min<std::size_t>(1, tm.size() - 1)];
  const Val &to = opt(s, "term");
  if (to.t != Val::NUL && (!str1(to, term) || !ax::has(tm, term))) {
    std::string all;
    for (const std::string &e : tm) all += (all.empty() ? "" : ", ") + e;
    return s.c.fail("`term` must be one of %s.", all.c_str());
  }
  const Val &cf = get(s.d, "coef");
  const ax::Cols ct = sv_(cf, "term");
  const std::vector<double> ta = nv(cf, "tau"), es = nv(cf, "est"), lw = nv(cf, "lo"), hh = nv(cf, "hi");
  std::vector<double> t, e, l, h;
  for (std::size_t i = 0; i < ct.size(); ++i) {
    if (ct[i] != term) continue;
    t.push_back(ta[i]);
    e.push_back(es[i]);
    l.push_back(lw[i]);
    h.push_back(hh[i]);
  }
  const double o = num1(get(ol, term.c_str()));
  const ax::Cols cl = cols(s.f, 2);
  Pan p = frame(("Quantile coefficients of " + term).c_str(), "Quantile (tau)", "Coefficient");
  rng(t, p.x0, p.x1);
  rng(cat(cat(cat(e, l), h), {o}), p.y0, p.y1);
  const double wx = p.x1 - p.x0;
  p.it.push_back(line({p.x0 - wx, p.x1 + wx}, {o, o}, cl[1], 2, 1.6));
  p.it.push_back(vsegs(t, l, h, cl[0]));
  p.it.push_back(line(t, e, cl[0], 3, 1.6));
  p.it.push_back(pts(t, e, cl[0], 0, 4));
  p.key.push_back({"quantile regression", cl[0], 1, -1});
  p.key.push_back({"least squares", cl[1], 2, -1});
  p.corner = 0;
  push(s, p);
  return true;
}

// rfcls: the histogram of the out-of-bag vote margins (Sturges' number
// of cells, as hist() takes it) on [-1, 1], a dashed line at 0.
inline bool rrfcls(In s) {
  CK(need(s, "rfcls", {"margin"}));
  std::vector<double> z;
  for (double v : nv(s.d, "margin")) {
    if (std::isfinite(v)) z.push_back(v);
  }
  std::sort(z.begin(), z.end());
  Pan p = frame("Out-of-bag vote margins", "Margin", "Frequency");
  p.x0 = -1;
  p.x1 = 1;
  if (!z.empty()) {
    const int nc = sat<int>(std::ceil(std::log2(static_cast<double>(z.size())) + 1));
    const std::vector<double> b = pretty(z.front(), z.back(), nc);
    std::vector<double> cnt(b.size() - 1, 0.0);
    for (double v : z) {
      std::size_t j = 0;
      while (j + 2 < b.size() && v > b[j + 1]) ++j;
      cnt[j] += 1;
    }
    p.y1 = hi(cnt);
    for (std::size_t j = 0; j < cnt.size(); ++j) {
      p.it.push_back(poly({b[j], b[j + 1], b[j + 1], b[j]}, {0, 0, cnt[j], cnt[j]}, "#D5D5D5", 1, "#000000"));
    }
  }
  p.y0 = 0;
  if (!(p.y1 > 0)) p.y1 = 1;
  const double wy = p.y1 - p.y0;
  p.it.push_back(ref(0, -wy, 0, 2 * wy, 2));
  push(s, p);
  return true;
}

// rskval: for each group (the groups only, when there are several) the
// observed rate of each bin against its mean prediction, as points joined
// by lines with the bin's interval; the diagonal for probabilities.
inline bool rrskval(In s) {
  CK(need(s, "rskval", {"tab"}));
  const Val &d = get(s.d, "tab");
  ax::Cols gs = lvls(sv_(d, "grp"));
  if (gs.size() > 1) gs.erase(gs.begin());
  const ax::Cols gr = sv_(d, "grp");
  const std::vector<double> pr = nv(d, "pred"), ob = nv(d, "obs"), l = nv(d, "lo"), h = nv(d, "hi");
  const Val &pv = get(s.d, "prob");
  const bool prob = pv.t == Val::BOOL ? pv.b : (pv.t == Val::ARR && pv.a.size() == 1 && pv.a[0].t == Val::BOOL && pv.a[0].b);
  const ax::Cols cl = cols(s.f, sat<int>(gs.size()));
  Pan p = frame("Observed rate by score", prob ? "Predicted probability" : "Score", "Observed rate");
  std::vector<double> xs, hs;
  for (std::size_t i = 0; i < gr.size(); ++i) {
    if (!ax::has(gs, gr[i])) continue;
    xs.push_back(pr[i]);
    hs.push_back(h[i]);
  }
  if (prob) xs.insert(xs.end(), {0.0, 1.0});
  rng(xs, p.x0, p.x1);
  p.y0 = 0;
  p.y1 = std::max(hi(hs), prob ? 1.0 : 0.0);
  if (!(p.y1 > 0)) p.y1 = 1;
  if (prob) {
    It dg = line({-1, 2}, {-1, 2}, "#7F7F7F", 2, 1);
    p.it.push_back(dg);
  }
  for (std::size_t k = 0; k < gs.size(); ++k) {
    std::vector<double> x, o, lo_, hi_;
    for (std::size_t i = 0; i < gr.size(); ++i) {
      if (gr[i] != gs[k]) continue;
      x.push_back(pr[i]);
      o.push_back(ob[i]);
      lo_.push_back(l[i]);
      hi_.push_back(h[i]);
    }
    p.it.push_back(vsegs(x, lo_, hi_, cl[k], 1));
    p.it.push_back(line(x, o, cl[k], 1, 2));
    p.it.push_back(pts(x, o, cl[k]));
    if (gs.size() > 1) p.key.push_back({gs[k], cl[k], 1, -1});
  }
  p.corner = 0;
  push(s, p);
  return true;
}

// sgbst: the mean training loss after each tree and, with folds, the
// cross-validated loss of the setting chosen, a dotted line at its trees.
inline bool rsgbst(In s) {
  CK(need(s, "sgbst", {"dev"}));
  const std::vector<double> dv = nv(s.d, "dev");
  std::vector<double> cv;
  const bool hv = has(s.d, "cvpath") && has(s.d, "cvtab");
  if (hv) {
    const Val &ct = get(s.d, "cvtab");
    const std::vector<double> ns = nv(ct, "nsplit"), sh = nv(ct, "shr");
    const double n0 = num1(get(s.d, "nsplit")), s0 = num1(get(s.d, "shr"));
    std::size_t k = 0;
    while (k < ns.size() && !(ns[k] == n0 && sh[k] == s0)) ++k;
    for (const std::vector<double> &r : mat(get(s.d, "cvpath"))) cv.push_back(k < r.size() ? r[k] : NA);
  }
  std::vector<double> x;
  for (std::size_t i = 0; i < std::max(dv.size(), cv.size()); ++i) x.push_back(static_cast<double>(i) + 1);
  Pan p = frame("", "Trees", "Mean loss");
  rng(x, p.x0, p.x1);
  rng(cat(dv, cv), p.y0, p.y1);
  p.it.push_back(line(std::vector<double>(x.begin(), x.begin() + sat<std::ptrdiff_t>(dv.size())), dv, "#000000", 1,
                      1.6));
  if (hv) {
    p.it.push_back(line(std::vector<double>(x.begin(), x.begin() + sat<std::ptrdiff_t>(cv.size())), cv, "#000000",
                        2, 1.6));
    const double nt = num1(get(s.d, "ntree")), wy = p.y1 - p.y0;
    p.it.push_back(ref(nt, p.y0 - wy, nt, p.y1 + wy, 3));
    p.key.push_back({"training", "#000000", 1, -1});
    p.key.push_back({"cross-validated", "#000000", 2, -1});
    p.corner = 1;
  }
  push(s, p);
  return true;
}

// sndcmp: four panels over time, the series, the trend, the seasonal
// part and the remainder (as bars from the line at 0, or 1 for a
// multiplicative decomposition).
inline bool rsndcmp(In s) {
  CK(need(s, "sndcmp", {"comp"}));
  const Val &d = get(s.d, "comp");
  const std::vector<double> t = nv(d, "t");
  const std::string md = str(get(s.d, "mthd"));
  const double r0 = str(get(s.d, "type")) == "mult" ? 1 : 0;
  const ax::Cols cl = cols(s.f, 1);
  const char *nm[] = {"y", "trend", "seasonal", "remainder"}, *lb[] = {"Series", "Trend", "Seasonal", "Remainder"};
  for (int k = 0; k < 4; ++k) {
    const std::vector<double> v = nv(d, nm[k]);
    Pan p = frame(k == 0 ? (md == "stl" ? "Seasonal decomposition (STL)" : "Seasonal decomposition") : "", "", lb[k]);
    rng(t, p.x0, p.x1);
    std::vector<double> all = v;
    if (k == 3) all.push_back(r0);
    rng(k == 3 ? all : v, p.y0, p.y1);
    if (k < 3) {
      p.it.push_back(line(t, v, cl[0], 1, 1.5));
    } else {
      const double wx = p.x1 - p.x0;
      p.it.push_back(ref(p.x0 - wx, r0, p.x1 + wx, r0, 2));
      It sg;
      sg.kind = SEG;
      sg.lw = 1.5;
      sg.col = cl[0];
      for (std::size_t i = 0; i < t.size() && i < v.size(); ++i) {
        if (!std::isfinite(v[i])) continue;
        sg.x.insert(sg.x.end(), {t[i], t[i]});
        sg.y.insert(sg.y.end(), {0.0, v[i]});
      }
      p.it.push_back(sg);
    }
    push(s, p);
  }
  return true;
}
