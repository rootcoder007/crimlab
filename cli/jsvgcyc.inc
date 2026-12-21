// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(): plot() of the results of erlcyc, erlinf and erlisa as their R
// methods draw them (R/erlcycp.R): the figures of Green, Kolesar and Soares
// (2001). Included by jsvg.inc inside namespace sv, after jsvgops.inc.
// Options: `type` "pd" (default) or "rate"; `what` the rule (default the
// first of the result).

inline std::string cycnum(double v) {
  char b[64];
  std::snprintf(b, sizeof b, "%g", v);
  return b;
}
// the scenario line of the paper's figures
inline std::string cyctl(const Val &d, const std::string &lab) {
  const bool sn = str(get(d, "kind")) == "sin";
  return (sn ? "RA = " + cycnum(num1(get(d, "ra"))) + ", " : std::string("Grid rate, ")) + "PP = " +
         cycnum(num1(get(d, "plen"))) + ", T = " + cycnum(num1(get(d, "tgt"))) + ", Lam = " +
         cycnum(num1(get(d, "lbar"))) + ", Mu = " + cycnum(num1(get(d, "mu"))) + ", Method = " + lab;
}
// x positions of the rows of rule rl in a long table
inline std::vector<std::size_t> cycrows(const Val &t, const std::string &rl) {
  const ax::Cols r = sv_(t, "rule");
  std::vector<std::size_t> o;
  for (std::size_t i = 0; i < r.size(); ++i) {
    if (r[i] == rl) o.push_back(i);
  }
  return o;
}
inline bool rerlcyc(In s) {
  CK(need(s, "erlcyc", {"tab", "curve", "stf", "rate"}));
  const Val none;
  std::string ty = "pd", rl;
  const Val *in = s.c.in;
  if (!str1(in->t == Val::OBJ ? s.c["type"] : none, ty) || (ty != "pd" && ty != "rate")) {
    return s.c.fail("`type` must be one of \"pd\", \"rate\".");
  }
  const Val &tb = get(s.d, "tab");
  const ax::Cols rules = sv_(tb, "rule"), labs = sv_(tb, "lab");
  rl = rules.empty() ? "" : rules[0];
  if (!str1(in->t == Val::OBJ ? s.c["what"] : none, rl)) return s.c.fail("`what` must be one rule.");
  std::size_t k = rules.size();
  for (std::size_t i = 0; i < rules.size(); ++i) {
    if (rules[i] == rl) k = i;
  }
  if (k == rules.size()) return s.c.fail("`what` must be one of the rules of the result.");
  const double cyc = num1(get(s.d, "cyc")), tgt = num1(get(s.d, "tgt"));
  s.f.grid = true;  // the paper's dotted lines
  const ax::Cols cl = cols(s.f, 2);
  if (ty == "pd") {
    const Val &cv = get(s.d, "curve");
    const std::vector<double> t = nv(cv, "t"), pd = nv(cv, "pd");
    Grp d;
    for (std::size_t i : cycrows(cv, rl)) {
      d.x.push_back(t[i]);
      d.y.push_back(pd[i]);
    }
    if (!d.y.empty()) {  // the cycle closed
      d.x.push_back(cyc);
      d.y.push_back(d.y.front());
    }
    d.g.assign(d.x.size(), "P(delay)");
    d.type = 'l';
    titled(d, cyctl(s.d, labs[k]), "Time (Hour)", "Probability of Delay");
    Pan p = grp(s.f, d);
    p.y0 = 0;
    p.y1 = std::max(p.y1, 1.25 * tgt);
    p.it.insert(p.it.begin(), line({0, cyc}, {tgt, tgt}, cl[1], 1, 2.5));  // the target, solid
    // the label where the curve leaves most room (.erlcyl() of R)
    double bx = 0, bm = HUGE_VAL;
    for (int kw = 0; kw < 39; ++kw) {
      const double z = 0.8 * cyc * kw / 38;
      double m = -HUGE_VAL;
      for (std::size_t i = 0; i < d.x.size(); ++i) {
        if (d.x[i] >= z && d.x[i] <= z + 0.22 * cyc) m = std::max(m, d.y[i]);
      }
      if (bm >= tgt && m < bm) {  // the first window below the target, or the lowest
        bm = m;
        bx = z;
      }
    }
    const double ly = std::min(0.95 * p.y1, std::max(tgt + 0.05 * p.y1, bm + 0.07 * p.y1));
    p.it.push_back(text(bx, ly, "Target pD = " + cycnum(tgt), 0, "#000000"));
    if (ly > tgt + 0.09 * p.y1) {  // an arrow to the line, as R draws it
      It ar = line({bx + 0.1 * cyc, bx + 0.12 * cyc}, {ly - 0.03 * p.y1, tgt}, "#000000", 1, 1);
      p.it.push_back(ar);
    }
    push(s, p);
    return true;
  }
  const Val &r = get(s.d, "rate");
  const std::vector<double> rt = nv(r, "t"), rv = nv(r, "lam"), rf = nv(r, "fit");
  if (str(get(s.d, "kind")) == "grid") {
    // num1() returns the number as written: bound it before the cast
    const double ncell = num1(get(s.d, "ncell"));
    if (!(ncell >= 1) || ncell > static_cast<double>(INT_MAX)) {
      return s.c.fail("`ncell` must be a whole number of at least 1.");
    }
    const int nc = static_cast<int>(ncell);
    Grp a;
    a.x = rt;
    a.y = rf;
    a.g.assign(rt.size(), "Sinusoidal Model");
    a.type = 'l';
    titled(a, "", "Hour of Day", "Calls per Hour");
    Pan p = grp(s.f, a);
    std::vector<double> cx, cy;
    for (int j = 0; j < nc; ++j) {
      const double tc = cyc * j / nc;
      std::size_t i = 0;
      while (i + 1 < rt.size() && rt[i + 1] <= tc + 1e-9 * cyc) ++i;
      cx.push_back(tc);
      cy.push_back(rv[i]);
      p.y1 = std::max(p.y1, rv[i]);
    }
    p.y0 = 0;
    for (It &it : p.it) it.col = cl[1];
    p.it.push_back(line(cx, cy, cl[0], 1, 1.4));
    It pt = line(cx, cy, cl[0]);
    pt.kind = PTS;
    pt.pch = 3;
    pt.r = 2.6;
    p.it.push_back(pt);
    p.key.push_back({"Actual", cl[0], 1, 3});
    p.key.push_back({"Sinusoidal Model", cl[1], 1, -1});
    p.corner = 0;
    push(s, p);
    return true;
  }
  // figure 1: the rate (left axis) and the staffing as steps (right axis)
  const Val &st = get(s.d, "stf");
  const std::vector<double> t0 = nv(st, "t0"), sv = nv(st, "s");
  std::vector<double> sx, sy;
  double lm = 0, sm = 0;
  for (double v : rv) lm = std::max(lm, v);
  for (std::size_t i : cycrows(st, rl)) sm = std::max(sm, sv[i]);
  const double f = sm > 0 ? lm / sm : 1;
  for (std::size_t i : cycrows(st, rl)) {
    sx.push_back(t0[i]);
    sy.push_back(f * sv[i]);
  }
  if (!sy.empty()) {
    sx.push_back(cyc);
    sy.push_back(sy.back());
  }
  Grp a;
  a.x = rt;
  a.y = rv;
  a.g.assign(rt.size(), "Arrival Rate");
  a.type = 'l';
  titled(a, cyctl(s.d, labs[k]), "Time (Hour)", "Arrival Rate");
  Pan p = grp(s.f, a);
  p.y0 = 0;
  p.y1 = std::max(p.y1, 1.15 * lm);
  for (It &it : p.it) it.col = cl[1];
  It sl = line(sx, sy, cl[0], 1, 1.6);
  sl.kind = STEP;
  p.it.push_back(sl);
  // the right axis: server numbers at their heights
  const double top = p.y1 / f, stp = top > 40 ? 10 : top > 20 ? 5 : top > 8 ? 2 : 1;
  for (double v = 0; v <= top + 1e-9; v += stp) {
    It lb = text(0, f * v, cycnum(v), 0, "#000000");
    lb.edge = true;
    p.it.push_back(lb);
  }
  It an = text(0, p.y1, "Servers", 0, "#000000");
  an.edge = true;
  p.it.push_back(an);
  p.mr = 60;
  p.key.push_back({"Arrival Rate", cl[1], 1, -1});
  p.key.push_back({"Number of Servers on Duty (right)", cl[0], 1, -1});
  p.corner = 1;
  push(s, p);
  return true;
}

inline bool rerlinf(In s) {
  CK(need(s, "erlinf", {"curve"}));
  const Val &c = get(s.d, "curve");
  const std::vector<std::vector<double>> ys = {nv(c, "psa"), nv(c, "lpsa"), nv(c, "m")};
  Grp d = series(get(c, "t"), {"PSA", "lagged PSA", "Exact = MOL"}, ys);
  d.type = 'l';
  titled(d, "Infinite-server mean number in system", "Time", "Mean number in system m(t)");
  d.corner = wcorner(d);
  push(s, grp(s.f, d));
  return true;
}

inline bool rerlisa(In s) {
  CK(need(s, "erlisa", {"curve"}));
  const Val &c = get(s.d, "curve");
  const std::vector<double> t = nv(c, "t"), sv = nv(c, "s"), l = nv(c, "lam"), pd = nv(c, "pd");
  const double mu = num1(get(s.d, "mu"));
  Grp a;
  for (int k = 0; k < 2; ++k) {
    for (std::size_t i = 0; i < t.size(); ++i) {
      a.x.push_back(t[i]);
      a.y.push_back(k == 0 ? sv[i] : l[i] / mu);
      a.g.push_back(k == 0 ? "servers s(t)" : "offered load");
    }
  }
  a.type = 's';
  titled(a, "Iterative staffing", "Time", "Servers");
  a.corner = wcorner(a);
  push(s, grp(s.f, a));
  Grp b;
  b.x = t;
  b.y = pd;
  if (has(c, "pdlo")) {  // eval = "sim": the band of the estimate
    b.lo = nv(c, "pdlo");
    b.hi = nv(c, "pdhi");
  }
  b.g.assign(t.size(), "P(delay)");
  b.type = 'l';
  b.ref = num1(get(s.d, "tgt"));
  titled(b, "Probability of delay under the staffing", "Time", "Probability of Delay");
  push(s, grp(s.f, b));
  return true;
}
