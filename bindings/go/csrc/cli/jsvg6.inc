// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(), sixth part: the surfaces of srf3d(), smxsrf() and shpsrf() and
// the smoothers of smxcrv(), drawn from the geometry the core computes (the
// facets in back-to-front order with their shade, the box, the ticks, the
// floor contours), as R's plot methods draw the same rows. Included by
// jsvg.inc inside namespace sv, after jsvg5.inc. Options of plotsvg():
// `type` ("surface", the default, or "contour"), `theta`, `phi`, `shade`.

// Labels in R's plot notation: x[41] a subscript, sigma, epsilon, gamma,
// delta and lambda the Greek letters.
inline std::string pmath(const std::string &t) {
  static const char *const gk[][2] = {{"sigma", "\xCF\x83"}, {"epsilon", "\xCE\xB5"}, {"gamma", "\xCE\xB3"},
                                      {"delta", "\xCE\xB4"}, {"lambda", "\xCE\xBB"}};
  std::string s = t, o;
  for (const auto &g : gk) {
    for (std::size_t p = s.find(g[0]); p != std::string::npos; p = s.find(g[0], p + 1)) s.replace(p, std::strlen(g[0]), g[1]);
  }
  bool up = false;
  for (char ch : s) {
    if (ch == '[') o += "<tspan baseline-shift=\"sub\" font-size=\"9\">";
    else if (ch == ']') o += "</tspan>";
    else if (ch == '^') {
      o += "<tspan baseline-shift=\"super\" font-size=\"9\">";
      up = true;
      continue;
    } else if (ch == '*' || ch == '~') o += ch == '~' ? " " : "";
    else o += esc(std::string(1, ch));
    if (up) {
      o += "</tspan>";
      up = false;
    }
  }
  return o;
}

inline std::string grey(double s) {
  const int v = std::max(0, std::min(255, sat<int>(std::lround(255 * s))));
  char b[8];
  std::snprintf(b, sizeof b, "#%02X%02X%02X", v, v, v);
  return b;
}

// One number of a result (NaN for null, as the core writes NA).
inline double num0(const Val &e) {
  const std::vector<double> q = ax::nums(e);
  return q.empty() ? std::numeric_limits<double>::quiet_NaN() : q[0];
}

inline It segs(std::vector<double> x, std::vector<double> y, const std::string &col, int lty, double lw) {
  It i = line(std::move(x), std::move(y), col, lty, lw);
  i.kind = SEG;
  return i;
}

// The k-th pairs of v from the edges whose flag in f equals w.
inline std::vector<double> pick(const std::vector<double> &v, const std::vector<double> &f, double w) {
  std::vector<double> o;
  for (std::size_t e = 0; e < f.size() && 2 * e + 1 < v.size(); ++e) {
    if (f[e] == w) { o.push_back(v[2 * e]); o.push_back(v[2 * e + 1]); }
  }
  return o;
}

inline It ptext(double x, double y, const std::string &t, int anc) {
  It i = text(x, y, pmath(t), anc);
  i.pm = true;
  return i;
}

// Stars (R's pch 8) of half-widths rx, ry at (x, y).
inline It stars(const std::vector<double> &x, const std::vector<double> &y, double rx, double ry) {
  std::vector<double> sx, sy;
  for (std::size_t i = 0; i < x.size(); ++i) {
    for (int k = 0; k < 4; ++k) {
      const double a = k * 3.14159265358979323846 / 4, c = std::cos(a) * rx, d = std::sin(a) * ry;
      sx.insert(sx.end(), {x[i] - c, x[i] + c});
      sy.insert(sy.end(), {y[i] - d, y[i] + d});
    }
  }
  return segs(sx, sy, "#000000", 1, 1.1);
}

// One panel of the geometry g of srf3d(): back walls and box, floor
// contours, the marks as stars, the facets far to near, the front edges,
// ticks, labels and the axis titles xl, yl, zl.
inline Pan pan3d(const Val &g, const std::string &main, const std::string &xl, const std::string &yl,
                 const std::string &zl) {
  Pan p = frame("", "", "");
  p.main = main;
  p.box = p.pad = false;
  p.ax.none = p.ay.none = true;
  const std::vector<double> lim = nv(g, "lim");
  const double wx = lim[1] - lim[0], wy = lim[3] - lim[2];
  p.x0 = lim[0] - 0.08 * wx;
  p.x1 = lim[1] + 0.03 * wx;
  p.y0 = lim[2] - 0.03 * wy;
  p.y1 = lim[3] + 0.03 * wy;
  const std::vector<double> bx = nv(g, "bx"), by = nv(g, "by"), bf = nv(g, "bf");
  p.it.push_back(segs(nv(g, "gx"), nv(g, "gy"), "#9E9E9E", 3, 0.7));
  p.it.push_back(segs(pick(bx, bf, 0), pick(by, bf, 0), "#000000", 1, 0.9));
  p.it.push_back(segs(nv(g, "ux"), nv(g, "uy"), "#000000", 1, 0.8));
  const std::vector<double> mx = nv(g, "mx"), my = nv(g, "my");
  p.it.push_back(stars(mx, my, 0.009 * wx, 0.009 * wy * 1.4));
  const std::vector<double> fx = nv(g, "fx"), fy = nv(g, "fy"), fs = nv(g, "fs");
  for (std::size_t f = 0; f < fs.size(); ++f) {
    p.it.push_back(poly({fx.begin() + 4 * f, fx.begin() + 4 * f + 4}, {fy.begin() + 4 * f, fy.begin() + 4 * f + 4},
                        grey(fs[f]), 1, "#000000"));
    p.it.back().lw = 0.45;
  }
  p.it.push_back(segs(pick(bx, bf, 1), pick(by, bf, 1), "#000000", 1, 0.9));
  p.it.push_back(segs(nv(g, "tx"), nv(g, "ty"), "#000000", 1, 0.9));
  const std::vector<double> lx = nv(g, "lx"), ly = nv(g, "ly"), la = nv(g, "lanc");
  const ax::Cols lb = sv_(g, "lab");
  for (std::size_t i = 0; i < lx.size() && i < lb.size(); ++i) p.it.push_back(text(lx[i], ly[i], lb[i], sat<int>(la[i])));
  const std::vector<double> tx = nv(g, "ttx"), ty = nv(g, "tty");
  p.it.push_back(ptext(tx[0], ty[0], xl, 1));
  p.it.push_back(ptext(tx[1], ty[1], yl, 1));
  p.it.push_back(ptext(tx[2], ty[2], zl, 1));
  p.it.back().ang = 90;
  return p;
}

// The 2-D view: the contour segments (cx, cy) of the same geometry.
inline Pan pan2d(const Val &g, const std::vector<double> &x, const std::vector<double> &y, const std::string &main,
                 const std::string &xl, const std::string &yl) {
  Pan p = frame("", "", "");
  p.main = main;
  p.xlab = xl;
  p.ylab = yl;
  p.x0 = x.front();
  p.x1 = x.back();
  p.y0 = y.front();
  p.y1 = y.back();
  p.it.push_back(segs(nv(g, "cx"), nv(g, "cy"), "#000000", 1, 1));
  return p;
}

// A matrix as rows of numbers (nested arrays: row i at x[i]).
inline Val vmat(const std::vector<double> &v, std::size_t nr, std::size_t nc) {
  Val m = varr();
  for (std::size_t i = 0; i < nr; ++i) {
    Val r = varr();
    for (std::size_t j = 0; j < nc; ++j) r.a.push_back(vnum(v[j * nr + i]));
    m.a.push_back(r);
  }
  return m;
}

// srf3d() of z (and z2) over x by y with the plot options and marks.
inline bool geo(In s, const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &z,
                const std::vector<double> *z2, const std::vector<double> &px, const std::vector<double> &py,
                double fl, int nl, bool gd, bool sh, bool bx, double th, Val &g, double zh = 0) {
  Val a = vobj();
  put(a, "x", vnums(x));
  put(a, "y", vnums(y));
  put(a, "z", vmat(z, x.size(), y.size()));
  if (z2) put(a, "z2", vmat(*z2, x.size(), y.size()));
  put(a, "shade", vbool(sh));
  put(a, "theta", vnum(th));
  for (const char *k : {"theta", "phi", "shade"}) {
    if (opt(s, k).t != Val::NUL) put(a, k, opt(s, k));
  }
  if (!px.empty()) {
    put(a, "px", vnums(px));
    put(a, "py", vnums(py));
  }
  put(a, "floor", vnum(fl));
  put(a, "nlev", vnum(nl));
  put(a, "grid", vbool(gd));
  put(a, "box", vbool(bx));
  if (opt(s, "zlim").t != Val::NUL) put(a, "zlim", opt(s, "zlim"));
  else if (zh > 0) put(a, "zlim", vnums(std::vector<double>{0, zh}));
  Ctx q = s.c;
  q.fn = "srf3d";
  q.in = &a;
  if (!srf3d(q, g)) {
    s.c.err = q.err;
    return false;
  }
  return true;
}

inline bool type3d(In s, bool &sf) {
  std::string t = "surface";
  if (opt(s, "type").t != Val::NUL && (!str1(opt(s, "type"), t) || (t != "surface" && t != "contour"))) {
    return s.c.fail("`type` must be surface or contour.");
  }
  sf = t == "surface";
  return true;
}

// The (smoothed) stress as point k moves: one panel per epsilon, stacked.
inline bool rsmxsrf(In s) {
  bool sf = false;
  CK(type3d(s, sf));
  const std::vector<double> x = nv(s.d, "x"), y = nv(s.d, "y"), ep = nv(s.d, "eps");
  const Val &z = get(s.d, "z");
  const int k = sat<int>(opt(s.a, "k", 1));
  // the other points, marked on the floor
  std::vector<double> px, py;
  const Val &X = get(s.a, "X");
  for (std::size_t i = 0; i < X.a.size(); ++i) {
    if (sat<int>(i) + 1 == k || X.a[i].a.size() < 2) continue;
    px.push_back(ax::nums(X.a[i].a[0])[0]);
    py.push_back(ax::nums(X.a[i].a[1])[0]);
  }
  // the z title as R's plot method writes it
  const Val &jo = get(s.a, "j"), &ro = get(s.a, "root");
  const int j = jo.t == Val::NUL ? 0 : sat<int>(num1(jo));
  const bool rt = ro.t == Val::BOOL ? ro.b : (ro.t == Val::ARR && ro.a.size() == 1 && ro.a[0].b);
  auto zl = [&](double e) {
    if (j > 0) {
      const std::string kj = std::to_string(std::min(k, j)) + std::to_string(std::max(k, j));
      return "(delta[" + kj + "] - d[" + kj + "]" + (e > 0 ? "(epsilon)" : "") + ")^2";
    }
    const std::string b = e > 0 ? "sigma[epsilon]" : "sigma";
    return rt ? b + "(x[" + std::to_string(k) + "1], x[" + std::to_string(k) + "2])" : b + "^2";
  };
  for (std::size_t m = 0; m < ep.size(); ++m) {
    std::vector<double> v(x.size() * y.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      for (std::size_t jy = 0; jy < y.size(); ++jy) v[jy * x.size() + i] = num0(z.a[i].a[jy].a[m]);
    }
    Val g;
    CK(geo(s, x, y, v, nullptr, sf ? std::vector<double>() : px, sf ? std::vector<double>() : py, 0.5, sf ? 10 : 15,
            false, false, !sf, -30, g));
    const std::string e = ep.size() > 1 || ep[0] > 0 ? "\xCE\xB5 = " + gfmt(ep[m], 6) : "";
    const std::string kk = std::to_string(k);
    if (sf) {
      push(s, pan3d(g, e, "x[" + kk + "1]", "x[" + kk + "2]", zl(ep[m])));
    } else {
      Pan p = pan2d(g, x, y, "Stress, point " + kk + " moved (e = " + gfmt(ep[m], 6) + ")", "x[" + kk + ",1]",
                    "x[" + kk + ",2]");
      p.it.push_back(stars(px, py, 0.012 * (x.back() - x.front()), 0.012 * (y.back() - y.front())));
      const Val &xk = X.a[sat<std::size_t>(k - 1)];
      p.it.push_back(pts({ax::nums(xk.a[0])[0]}, {ax::nums(xk.a[1])[0]}, "#000000"));
      push(s, p);
    }
  }
  if (sf) s.f.nc = 1;
  return true;
}

// Figure 3 of Groenen, Heiser and Meulman (1999): left |t|, g_e (solid)
// and h_e (dashed), right |t|, g_e (dashed) and h_gamma (solid); guides at
// the knots; the curves labelled with the arrows the core placed.
inline bool rsmxcrv(In s) {
  const std::vector<double> t = nv(s.d, "t"), ab = nv(s.d, "abs"), g = nv(s.d, "g"), h = nv(s.d, "h"),
                            hg = nv(s.d, "hg");
  const double e = num1(get(s.d, "eps")), gm = num1(get(s.d, "gamma"));
  const std::vector<double> lp = nv(s.d, "lpan"), lx = nv(s.d, "lx"), ly = nv(s.d, "ly"), la = nv(s.d, "lanc"),
                            sx = nv(s.d, "sx"), sy = nv(s.d, "sy");
  const ax::Cols lt = sv_(s.d, "ltxt");
  auto at = [&](const std::vector<double> &v, double u) {
    std::size_t b = 0;
    for (std::size_t i = 0; i < t.size(); ++i) {
      if (std::fabs(t[i] - u) < std::fabs(t[b] - u)) b = i;
    }
    return v[b];
  };
  for (int r = 0; r < 2; ++r) {
    const std::vector<double> &hh = r ? hg : h;
    Pan p = frame("", "", "");
    p.main = r ? "h\xCE\xB3 with \xCE\xB3 = .6922\xCE\xB5, and g\xCE\xB5" : "|t|, g\xCE\xB5 (Pliner) and h\xCE\xB5 (Huber)";
    p.x0 = t.front();
    p.x1 = t.back();
    p.y0 = 0;
    p.y1 = t.back();
    p.pad = false;
    p.ay.none = true;
    std::vector<double> kn = {-e, 0, e};
    ax::Cols kl = {"-\xCE\xB5", "0", "\xCE\xB5"};
    if (r) {
      kn = {-e, -gm, 0, gm, e};
      kl = {"-\xCE\xB5", "-\xCE\xB3", "0", "\xCE\xB3", "\xCE\xB5"};
    }
    labs(p.ax, kl, kn, true);
    p.it.push_back(ref(0, 0, 0, p.y1, 3));
    for (double v : {-e, e}) p.it.push_back(line({v, v}, {0, at(ab, v)}, "#000000", 1, 1));
    if (r) {
      for (double v : {-gm, gm}) p.it.push_back(line({v, v}, {0, at(hh, v)}, "#000000", 1, 1));
    }
    p.it.push_back(line(t, ab, "#000000", 1, 1.3));
    p.it.push_back(line(t, g, "#000000", r ? 2 : 1, 1.8));
    p.it.push_back(line(t, hh, "#000000", r ? 1 : 2, 1.8));
    std::vector<double> ax2, ay2;
    for (std::size_t k = 0; k < lp.size(); ++k) {
      if (sat<int>(lp[k]) != r + 1) continue;
      p.it.push_back(ptext(lx[k], ly[k], lt[k], sat<int>(la[k])));
      ax2.insert(ax2.end(), sx.begin() + 6 * k, sx.begin() + 6 * k + 6);
      ay2.insert(ay2.end(), sy.begin() + 6 * k, sy.begin() + 6 * k + 6);
    }
    p.it.push_back(segs(ax2, ay2, "#000000", 1, 1));
    push(s, p);
  }
  return true;
}

// Van Deun and Groenen (2005), Figures 2 and 3: the variance of the
// distances over the centre (and its majoriser at x0), the points as stars.
inline bool rshpsrf(In s) {
  bool sf = false;
  CK(type3d(s, sf));
  const std::vector<double> x = nv(s.d, "x"), y = nv(s.d, "y");
  const Val &Z = get(s.d, "z"), &Z2 = get(s.d, "z2");
  auto flat = [&](const Val &m) {
    std::vector<double> v(x.size() * y.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      for (std::size_t j = 0; j < y.size(); ++j) v[j * x.size() + i] = num0(m.a[i].a[j]);
    }
    return v;
  };
  std::vector<double> px, py;
  const Val &zp = get(s.a, "z");
  for (const Val &r : zp.a) {
    if (r.a.size() < 2) continue;
    px.push_back(ax::nums(r.a[0])[0]);
    py.push_back(ax::nums(r.a[1])[0]);
  }
  const std::vector<double> v = flat(Z);
  std::vector<double> v2;
  if (Z2.t == Val::ARR) v2 = flat(Z2);
  Val g;
  CK(geo(s, x, y, v, v2.empty() ? nullptr : &v2, px, py, 0, sf ? 10 : 20, sf, true, !sf, 40, g));
  if (!sf) {
    Pan p = pan2d(g, x, y, "Variance of the distances", "x1", "x2");
    p.it.push_back(stars(px, py, 0.012 * (x.back() - x.front()), 0.012 * (y.back() - y.front())));
    push(s, p);
    return true;
  }
  push(s, pan3d(g, v2.empty() ? "Variance over the centre" : "Loss and majoriser at x0", "x[1]", "x[2]",
                "Variance"));
  return true;
}

inline bool rsrf3d(In s) {
  push(s, pan3d(s.d, "", "x", "y", "z"));
  return true;
}

inline std::vector<double> flatm(const Val &m);

// Rabinowitz (1976), Figures 1-3 on data: ideal points, objects, the line
// of sight of the pair; and losord()'s order against the true distances.
// Options: which (1, 2 or both), vlab (true: V1, ...; or strings), clab,
// line (false: no line, his Figures 2 and 3). Positions from the core.
inline bool rlosgeo(In s) {
  const Val &V = get(s.a, "V"), &C = get(s.a, "C");
  std::vector<double> vx, vy, cx, cy;
  for (const Val &r : V.a) {
    vx.push_back(ax::nums(r.a[0])[0]);
    vy.push_back(ax::nums(r.a[1])[0]);
  }
  for (const Val &r : C.a) {
    cx.push_back(ax::nums(r.a[0])[0]);
    cy.push_back(ax::nums(r.a[1])[0]);
  }
  std::vector<double> pr = ax::nums(get(s.a, "pair"));
  if (pr.size() != 2) pr = {1, 2};
  const std::size_t a = sat<std::size_t>(pr[0] - 1), b = sat<std::size_t>(pr[1] - 1);
  const std::size_t im = sat<std::size_t>(num1(get(s.d, "imax")) - 1), is = sat<std::size_t>(num1(get(s.d, "imin")) - 1);
  std::vector<double> wh = {1, 2};
  if (opt(s, "which").t != Val::NUL) wh = ax::nums(opt(s, "which"));
  ax::Cols vl, cl;
  const Val &ov = opt(s, "vlab"), &oc = opt(s, "clab");
  if (ov.t == Val::BOOL && ov.b) {
    for (std::size_t i = 0; i < vx.size(); ++i) vl.push_back("V" + std::to_string(i + 1));
  } else if (ov.t == Val::ARR) {
    for (const Val &e : ov.a) vl.push_back(e.s);
  }
  for (std::size_t j = 0; j < cx.size(); ++j) {
    cl.push_back(oc.t == Val::ARR && j < oc.a.size() ? oc.a[j].s : "C" + std::to_string(j + 1));
  }
  const bool ln = !(opt(s, "line").t == Val::BOOL && !opt(s, "line").b);
  const std::vector<double> bx = nv(s.d, "box"), lv = flatm(get(s.d, "lv"));
  if (std::find(wh.begin(), wh.end(), 1.0) != wh.end()) {
    Pan p = frame("", "First dimension", "Second dimension");
    p.main = "Line of sight of " + cl[a] + ", " + cl[b];
    rng({bx[0], bx[1]}, p.x0, p.x1);
    rng({bx[2], bx[3]}, p.y0, p.y1);
    p.it.push_back(pts(vx, vy, vl.empty() ? "#737373" : "#000000", 0, vl.empty() ? 1.6 : 3.4));
    if (ln) {
      p.it.push_back(line(nv(s.d, "lx"), nv(s.d, "ly"), "#000000", 2, 1.2));
      p.it.push_back(line({cx[a], cx[b]}, {cy[a], cy[b]}, "#000000", 1, 2.4));
      p.it.push_back(pts({vx[im], vx[is]}, {vy[im], vy[is]}, "#000000", 0, 4.2));
    }
    const std::size_t n = vx.size();
    for (std::size_t i = 0; i < vl.size() && i < n && lv.size() == 2 * n; ++i) {
      p.it.push_back(text(lv[i], lv[n + i], vl[i], 0));
    }
    p.it.push_back(pts(cx, cy, "#000000", 2, 11));
    p.it.push_back(pts(cx, cy, "#000000", 0, 2.4));
    for (std::size_t j = 0; j < cx.size(); ++j) p.it.push_back(text(cx[j], cy[j], "  " + cl[j], 0));
    push(s, p);
  }
  if (std::find(wh.begin(), wh.end(), 2.0) != wh.end()) {
    Pan q = frame("", "True distance of the pair", "Line-of-sight b-hat");
    q.main = "Order of the pairs, Spearman " + num(num1(get(s.d, "rtrue")), 3);
    const std::vector<double> dt = nv(s.d, "dtrue"), ds = nv(s.d, "diss");
    rng(dt, q.x0, q.x1);
    rng(ds, q.y0, q.y1);
    q.it.push_back(pts(dt, ds, "#000000"));
    push(s, q);
  }
  return true;
}

// Boxes at x = 1, 2, ... from the 5 by k statistics b (column-major): the
// box from the quartiles, the median, the whiskers, as bxp() draws them.
inline void boxes(Pan &p, const std::vector<double> &b, const std::vector<std::size_t> &cols, bool blk = false) {
  for (std::size_t k = 0; k < cols.size(); ++k) {
    const double *v = &b[5 * cols[k]], x = static_cast<double>(k + 1);
    p.it.push_back(poly({x - 0.3, x + 0.3, x + 0.3, x - 0.3}, {v[1], v[1], v[3], v[3]}, blk ? "#000000" : "#FFFFFF", 1,
                        "#000000"));
    p.it.push_back(line({x - 0.3, x + 0.3}, {v[2], v[2]}, blk ? "#FFFFFF" : "#000000", 1, 2.6));
    p.it.push_back(line({x, x}, {v[0], v[1]}, "#000000", blk ? 3 : 2, 1));
    p.it.push_back(line({x, x}, {v[3], v[4]}, "#000000", blk ? 3 : 2, 1));
    p.it.push_back(line({x - 0.15, x + 0.15}, {v[0], v[0]}, "#000000", 1, 1));
    p.it.push_back(line({x - 0.15, x + 0.15}, {v[4], v[4]}, "#000000", 1, 1));
  }
}

inline std::vector<double> flatm(const Val &m) {
  // rows of a matrix (5 rows) to column-major
  std::vector<double> o;
  if (m.a.empty()) return o;
  const std::size_t nc = m.a[0].a.size();
  for (std::size_t j = 0; j < nc; ++j) {
    for (const Val &r : m.a) o.push_back(num0(r.a[j]));
  }
  return o;
}

inline bool rsmxcmp(In s) {
  const std::vector<double> b = flatm(get(s.d, "box"));
  const ax::Cols ms = sv_(s.d, "methods");
  Pan p = frame("Stress over random starts", "", "Stress");
  std::vector<std::size_t> cl;
  std::vector<double> at;
  for (std::size_t k = 0; k < ms.size(); ++k) {
    cl.push_back(k);
    at.push_back(static_cast<double>(k + 1));
  }
  p.x0 = 0.4;
  p.x1 = ms.size() + 0.6;
  rng(b, p.y0, p.y1);
  labs(p.ax, ms, at, true);
  boxes(p, b, cl);
  push(s, p);
  return true;
}

// smxsim: per method a panel of boxes by Minkowski exponent for one ndim
// (`what`, the first by default), as their Figures 6-8.
inline bool rsmxsim(In s) {
  const std::vector<double> b = flatm(get(s.d, "box"));
  const Val &ce = get(s.d, "cells");
  const ax::Cols me = sv_(ce, "method");
  const std::vector<double> nd = nv(ce, "ndim"), pp = nv(ce, "p");
  double w = nd.empty() ? 1 : nd[0];
  if (opt(s, "what").t != Val::NUL) w = num1(opt(s, "what"));
  double y0, y1;
  rng(cat(cat(b, nv(s.d, "out")), {0.0}), y0, y1);
  for (const std::string &m : lvls(me)) {
    std::vector<std::size_t> cl;
    std::vector<double> at;
    ax::Cols lb;
    for (std::size_t i = 0; i < me.size(); ++i) {
      if (me[i] != m || nd[i] != w) continue;
      cl.push_back(i);
      at.push_back(static_cast<double>(cl.size()));
      lb.push_back(std::isinf(pp[i]) ? "Inf" : gfmt(pp[i], 6));
    }
    Pan p = frame("", "Minkowski parameter", "Stress");
    p.main = (m == "smooth" ? std::string("Smooth") : m == "smacof" ? std::string("SMACOF")
              : m == "kyst" ? std::string("KYST") : std::string("Tunnelling")) +
             ", " + gfmt(w, 3) + " dim";
    p.x0 = 0.4;
    p.x1 = cl.size() + 0.6;
    p.y0 = y0;
    p.y1 = y1;
    labs(p.ax, lb, at, true);
    boxes(p, b, cl);
    // the starts beyond the whiskers as rings
    const std::vector<double> ov = nv(s.d, "out"), oc = nv(s.d, "outc");
    std::vector<double> qx, qy;
    for (std::size_t q = 0; q < ov.size(); ++q) {
      const auto it = std::find(cl.begin(), cl.end(), sat<std::size_t>(oc[q] - 1));
      if (it == cl.end()) continue;
      qx.push_back(static_cast<double>(it - cl.begin() + 1));
      qy.push_back(ov[q]);
    }
    p.it.push_back(pts(qx, qy, "#000000", 2, 2.6));
    push(s, p);
  }
  s.f.nc = sat<int>(s.f.p.size());
  return true;
}

// Van Deun and Groenen (2005), Figure 4: the final L / n from each start of
// the grid, Newton-Raphson above, majorisation below (gaps: failures).
inline bool rshpnr(In s) {
  const std::vector<double> x = nv(s.d, "x"), y = nv(s.d, "y"), pz = flatm(get(s.d, "pts"));
  const std::vector<double> px(pz.begin(), pz.begin() + pz.size() / 2), py(pz.begin() + pz.size() / 2, pz.end());
  const char *nm[2] = {"znr", "zmaj"}, *tt[2] = {"(a) Newton-Raphson", "(b) Majorisation"};
  // one height scale for both panels, from 0 (as the paper draws them)
  double zh = 0;
  for (const char *k : nm) {
    for (const Val &r : get(s.d, k).a) {
      for (const Val &e : r.a) {
        const std::vector<double> v = ax::nums(e);
        if (!v.empty() && std::isfinite(v[0])) zh = std::max(zh, v[0]);
      }
    }
  }
  for (int m = 0; m < 2; ++m) {
    const Val &Z = get(s.d, nm[m]);
    std::vector<double> v(x.size() * y.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      for (std::size_t j = 0; j < y.size(); ++j) v[j * x.size() + i] = num0(Z.a[i].a[j]);
    }
    Val g;
    CK(geo(s, x, y, v, nullptr, px, py, 0, 10, true, true, false, 40, g, zh));
    push(s, pan3d(g, tt[m], "x[1]", "x[2]", "Variance"));
  }
  s.f.nc = 1;
  return true;
}

// Their Figures 5 and 6: per coverage angle a panel of boxes of the
// distance to the true centre by n (log scale), for one error level
// (`what`, the first by default).
inline bool rshpsim(In s) {
  const std::vector<double> b = flatm(get(s.d, "box"));
  const Val &ce = get(s.d, "cells");
  const std::vector<double> en = nv(ce, "err"), an = nv(ce, "angle"), nn = nv(ce, "n");
  double w = en.empty() ? 0 : en[0];
  if (opt(s, "what").t != Val::NUL) w = num1(opt(s, "what"));
  std::vector<double> as;
  for (double a : an) {
    if (std::find(as.begin(), as.end(), a) == as.end()) as.push_back(a);
  }
  double y0, y1;
  rng(cat(b, nv(s.d, "out")), y0, y1);
  for (double a : as) {
    std::vector<std::size_t> cl;
    std::vector<double> at;
    ax::Cols lb;
    for (std::size_t i = 0; i < en.size(); ++i) {
      if (en[i] != w || an[i] != a) continue;
      cl.push_back(i);
      at.push_back(static_cast<double>(cl.size()));
      lb.push_back(gfmt(nn[i], 6));
    }
    Pan p = frame("", "Number of points", "Distance to (0,0)");
    p.main = gfmt(a, 4) + " degrees";
    p.x0 = 0.4;
    p.x1 = cl.size() + 0.6;
    p.y0 = std::floor(y0);
    p.y1 = std::ceil(y1);
    labs(p.ax, lb, at, true);
    std::vector<double> ty;
    ax::Cols tl;
    for (double k = p.y0; k <= p.y1; k += 2) {
      ty.push_back(k);
      tl.push_back(k == 0 ? "1.0" : "1.0e" + gfmt(k, 3));
    }
    labs(p.ay, tl, ty, true);
    boxes(p, b, cl, true);
    // the values beyond the whiskers as short dashes
    const std::vector<double> ov = nv(s.d, "out"), oc = nv(s.d, "outc");
    std::vector<double> dx, dy;
    for (std::size_t q = 0; q < ov.size(); ++q) {
      const auto it = std::find(cl.begin(), cl.end(), sat<std::size_t>(oc[q] - 1));
      if (it == cl.end()) continue;
      const double xx = static_cast<double>(it - cl.begin() + 1);
      dx.insert(dx.end(), {xx - 0.12, xx + 0.12});
      dy.insert(dy.end(), {ov[q], ov[q]});
    }
    p.it.push_back(segs(dx, dy, "#000000", 1, 1));
    push(s, p);
  }
  s.f.nc = sat<int>(s.f.p.size());
  return true;
}

// lossim: Rabinowitz (1976), Figure 5: the ellipses holding probability .5
// of the objects and the individuals, one panel per distribution.
inline bool rlossim(In s) {
  const Val &e = get(s.d, "ell");
  const std::vector<double> x = nv(e, "x"), y = nv(e, "y"), pn = nv(e, "panel"), wh = nv(e, "who");
  const char *ti[3] = {"OVERLAPPING", "SHIFTED", "STRETCHED"};
  double x0, x1, y0, y1;
  rng(x, x0, x1);
  rng(y, y0, y1);
  for (int k = 1; k <= 3; ++k) {
    Pan p = frame(ti[k - 1], "", "");
    p.x0 = x0;
    p.x1 = x1;
    p.y0 = y0;
    p.y1 = y1;
    for (int w = 0; w < 2; ++w) {
      std::vector<double> ux, uy;
      for (std::size_t i = 0; i < x.size(); ++i) {
        if (pn[i] != k || wh[i] != w) continue;
        ux.push_back(x[i]);
        uy.push_back(y[i]);
      }
      if (ux.empty()) continue;
      p.it.push_back(line(ux, uy, "#000000", w == 0 ? 1 : 2, 1.4));
      // the label above the top of the curve
      const std::size_t t = static_cast<std::size_t>(std::max_element(uy.begin(), uy.end()) - uy.begin());
      p.it.push_back(text(ux[t] + (w == 0 ? -0.0 : 0.0), uy[t] + (y1 - y0) * (w == 0 ? 0.03 : 0.08),
                          k == 1 ? "object and individual" : w == 0 ? "object" : "individual", 1));
    }
    push(s, p);
  }
  s.f.nc = 3;
  return true;
}

// losjnt: Rabinowitz (1976), Figures 7-13. Options: which ("config": the
// objects, Figure 7; "joint": individuals and objects with the region
// boundaries, Figures 8-12, sub = one vote's individuals; "groups": the
// group means, Figure 13), clab, glab (labels), lines (false: none).
inline bool rlosjnt(In s) {
  const std::vector<double> C = flatm(get(s.d, "C")), X = flatm(get(s.d, "X")), bx = nv(s.d, "box");
  const std::size_t q = C.size() / 2, n = X.size() / 2;
  const std::string wh = opt(s, "which").t == Val::STR ? opt(s, "which").s : "joint";
  ax::Cols cl;
  const Val &oc = opt(s, "clab");
  for (std::size_t j = 0; j < q; ++j) cl.push_back(oc.t == Val::ARR && j < oc.a.size() ? oc.a[j].s : std::to_string(j + 1));
  Pan p = frame(wh == "config" ? "Configuration of the objects" : wh == "groups" ? "Groups and objects"
                                                                                 : "Individuals and objects",
                "First dimension", "Second dimension");
  rng({bx[0], bx[1]}, p.x0, p.x1);
  rng({bx[2], bx[3]}, p.y0, p.y1);
  if (wh == "joint") {
    const std::vector<double> vt = nv(s.a, "vote");
    const double sb = opt(s, "sub").t == Val::NUL ? 0 : num1(opt(s, "sub"));
    std::vector<double> ux, uy;
    for (std::size_t i = 0; i < n; ++i) {
      if (sb > 0 && (i >= vt.size() || vt[i] != sb)) continue;
      ux.push_back(X[i]);
      uy.push_back(X[n + i]);
    }
    p.it.push_back(pts(ux, uy, "#525252", 0, 1.2));
    const bool ln = !(opt(s, "lines").t == Val::BOOL && !opt(s, "lines").b);
    const std::vector<double> sg = flatm(get(s.d, "seg"));
    const std::size_t ns = sg.size() / 6;
    for (std::size_t r = 0; ln && r < ns; ++r) {
      p.it.push_back(line({sg[r], sg[2 * ns + r]}, {sg[ns + r], sg[3 * ns + r]}, "#000000", 1, 2.6));
    }
  }
  if (wh == "groups") {
    const Val &g = get(s.d, "groups");
    const std::vector<double> gx = flatm(get(g, "x")), gc = nv(g, "grp");
    const Val &ol = opt(s, "glab");
    const std::size_t ng = gx.size() / 2;
    for (std::size_t k = 0; k < ng; ++k) {
      const std::size_t c = static_cast<std::size_t>(gc[k]);
      const std::string t = ol.t == Val::ARR && c < ol.a.size() ? ol.a[c].s : c == 0 ? "*" : std::to_string(c);
      p.it.push_back(text(gx[k], gx[ng + k], t, 1));
    }
  }
  std::vector<double> cx(C.begin(), C.begin() + static_cast<std::ptrdiff_t>(q)), cy(C.begin() + static_cast<std::ptrdiff_t>(q), C.end());
  p.it.push_back(pts(cx, cy, "#000000", 2, 9));
  for (std::size_t j = 0; j < q; ++j) p.it.push_back(text(cx[j], cy[j], cl[j], 1));
  push(s, p);
  return true;
}
