// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
  p.it.push_back(stars(mx, my, 0.014 * wx, 0.014 * wy * 1.4));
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
                double fl, int nl, bool gd, bool sh, bool bx, double th, Val &g) {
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
  bool sf;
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
      for (std::size_t j = 0; j < y.size(); ++j) v[j * x.size() + i] = ax::nums(z.a[i].a[j].a[m])[0];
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

// Figure 3 of Groenen, Heiser and Meulman (1999): left |t|, g_e and h_e,
// right |t|, g_e and h_gamma; guides at the knots, curves labelled.
inline bool rsmxcrv(In s) {
  const std::vector<double> t = nv(s.d, "t"), ab = nv(s.d, "abs"), g = nv(s.d, "g"), h = nv(s.d, "h"),
                            hg = nv(s.d, "hg");
  const double e = num1(get(s.d, "eps")), gm = num1(get(s.d, "gamma"));
  auto at = [&](const std::vector<double> &v, double u) {
    std::size_t b = 0;
    for (std::size_t i = 0; i < t.size(); ++i) {
      if (std::fabs(t[i] - u) < std::fabs(t[b] - u)) b = i;
    }
    return v[b];
  };
  for (int r = 0; r < 2; ++r) {
    const std::vector<double> &hh = r ? hg : h;
    Pan p = frame(r ? "h with gamma = .6922 epsilon over g" : "|t|, Pliner's g and Huber's h", "t", "");
    p.main = r ? "h\xCE\xB3 (\xCE\xB3 = .6922\xCE\xB5) over g\xCE\xB5" : "|t|, g\xCE\xB5 (Pliner) and h\xCE\xB5 (Huber)";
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
      for (double v : {-gm, gm}) p.it.push_back(line({v, v}, {0, at(hh, v)}, "#636363", 2, 1));
    }
    p.it.push_back(line(t, ab, "#000000", 1, 1.4));
    p.it.push_back(line(t, g, "#000000", 2, 1.8));
    p.it.push_back(line(t, hh, "#000000", 3, 2.2));
    // labels with a leader to the curve
    const double u1 = -0.75 * e, u2 = 0.75 * e, u3 = -0.3 * e;
    p.it.push_back(line({u1 - 0.15 * e, u1}, {at(g, u1) + 0.3 * e, at(g, u1)}, "#000000", 1, 0.8));
    p.it.push_back(ptext(u1 - 0.17 * e, at(g, u1) + 0.36 * e, "g[epsilon](t)", 2));
    p.it.push_back(line({u2 + 0.15 * e, u2}, {at(hh, u2) + 0.3 * e, at(hh, u2)}, "#000000", 1, 0.8));
    p.it.push_back(ptext(u2 + 0.17 * e, at(hh, u2) + 0.36 * e, r ? "h[gamma](t)" : "h[epsilon](t)", 0));
    p.it.push_back(line({u3 - 0.2 * e, u3}, {0.08 * e, at(ab, u3)}, "#000000", 1, 0.8));
    p.it.push_back(ptext(u3 - 0.22 * e, 0.06 * e, "|t|", 2));
    push(s, p);
  }
  return true;
}

// Van Deun and Groenen (2005), Figures 2 and 3: the variance of the
// distances over the centre (and its majoriser at x0), the points as stars.
inline bool rshpsrf(In s) {
  bool sf;
  CK(type3d(s, sf));
  const std::vector<double> x = nv(s.d, "x"), y = nv(s.d, "y");
  const Val &Z = get(s.d, "z"), &Z2 = get(s.d, "z2");
  auto flat = [&](const Val &m) {
    std::vector<double> v(x.size() * y.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      for (std::size_t j = 0; j < y.size(); ++j) v[j * x.size() + i] = ax::nums(m.a[i].a[j])[0];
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
  CK(geo(s, x, y, v, v2.empty() ? nullptr : &v2, px, py, 0, sf ? 10 : 20, sf, true, true, 40, g));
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
