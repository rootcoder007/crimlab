// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(), fourth part: plot() of the explanations of a prediction
// function (xpimp, xppdp, xpale, xpcp, xpshap), of the elastic-net path
// (enpath) and smdbal(type = "hist"), as R/plotm.R draws them. Included by
// jsvg.inc inside namespace sv, after jsvg2.inc and jsvg3.inc.

// xpimp: each column's importance, its range over the shuffles as the bar,
// and with `by` each group's importance in its own colour and shape.
inline bool rxpimp(In s) {
  CK(need(s, "xpimp", {"imp", "rep"}));
  const Val &t = get(s.d, "imp");
  const ax::Cols tm = sv_(t, "term");
  const std::vector<double> im = nv(t, "imp");
  const std::vector<std::vector<double>> rp = mat(get(s.d, "rep"));
  Dots d;
  for (std::size_t i = 0; i < tm.size(); ++i) {
    d.lab.push_back(tm[i]);
    d.est.push_back(im[i]);
    const std::vector<double> &r = i < rp.size() ? rp[i] : std::vector<double>();
    d.lo.push_back(r.empty() ? NA : lo(r));
    d.hi.push_back(r.empty() ? NA : hi(r));
    d.grp.push_back("all");
  }
  const bool by = has(s.d, "byimp");
  if (by) {
    const Val &b = get(s.d, "byimp");
    const ax::Cols bt = sv_(b, "term"), bg = sv_(b, "grp");
    const std::vector<double> bm = nv(b, "imp");
    for (std::size_t i = 0; i < bt.size(); ++i) {
      d.lab.push_back(bt[i]);
      d.est.push_back(bm[i]);
      d.lo.push_back(NA);
      d.hi.push_back(NA);
      d.grp.push_back(bg[i]);
    }
  }
  // the rows in the order of the terms by falling importance (stable)
  const std::vector<std::size_t> o = desc(im);
  std::vector<std::size_t> rk(tm.size());
  for (std::size_t i = 0; i < o.size(); ++i) rk[o[i]] = i;
  std::vector<std::size_t> ord(d.lab.size());
  for (std::size_t i = 0; i < ord.size(); ++i) ord[i] = i;
  auto pos = [&](std::size_t i) {
    const auto f = std::find(tm.begin(), tm.end(), d.lab[i]);
    return f == tm.end() ? tm.size() : rk[sat<std::size_t>(f - tm.begin())];
  };
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return pos(a) < pos(b); });
  Dots e = d;
  for (std::size_t i = 0; i < ord.size(); ++i) {
    e.lab[i] = d.lab[ord[i]];
    e.est[i] = d.est[ord[i]];
    e.lo[i] = d.lo[ord[i]];
    e.hi[i] = d.hi[ord[i]];
    e.grp[i] = d.grp[ord[i]];
  }
  const Val &ra = get(s.d, "ratio");
  const bool rt = ra.t == Val::BOOL ? ra.b : (ra.t == Val::ARR && ra.a.size() == 1 && ra.a[0].t == Val::BOOL && ra.a[0].b);
  e.main = "Permutation importance (range of the shuffles)";
  e.xlab = rt ? "Loss after shuffling over loss before" : "Rise in the loss (" + str(get(s.d, "loss")) + ")";
  e.ref = rt ? 1 : 0;
  if (!by) e.grp.clear();
  push(s, dots(s.f, e));
  return true;
}

// xppdp, xpale: the curve over the grid; xpcp: one profile per row.
inline bool rxppdp(In s) {
  CK(need(s, "xppdp", {"pd"}));
  const Val &t = get(s.d, "pd");
  const std::string tm = str(get(s.d, "term"));
  // named, not braced temporaries: gcc 16 on arm64 took the inlined
  // destructor of a braced list of names for a delete inside its storage
  // (-Wfree-nonheap-object)
  const ax::Cols nm(1, "partial dependence");
  const std::vector<std::vector<double>> ys(1, nv(t, "pd"));
  Grp d = series(get(t, "grid"), nm, ys);
  titled(d, "Partial dependence on " + tm, tm.c_str(),
         str(get(s.d, "scale")) == "clogit" ? "Centred logit" : "Prediction");
  push(s, grp(s.f, d));
  return true;
}
inline bool rxpale(In s) {
  CK(need(s, "xpale", {"ale"}));
  const Val &t = get(s.d, "ale");
  const std::string tm = str(get(s.d, "term"));
  const ax::Cols nm(1, "accumulated effect");
  const std::vector<std::vector<double>> ys(1, nv(t, "ale"));
  Grp d = series(get(t, "z"), nm, ys);
  titled(d, "Accumulated local effect of " + tm, tm.c_str(), "Centred effect");
  d.ref = 0;
  push(s, grp(s.f, d));
  return true;
}
inline bool rxpcp(In s) {
  CK(need(s, "xpcp", {"prof", "grid"}));
  const std::vector<std::vector<double>> pr = mat(get(s.d, "prof"));
  const std::string tm = str(get(s.d, "term"));
  Grp d = series(get(s.d, "grid"), seqlab("row", pr.size()), pr);
  titled(d, "Profiles in " + tm, tm.c_str(), "Prediction");
  push(s, grp(s.f, d));
  return true;
}

// xpshap: each value with 1.96 standard errors, one colour per row.
inline bool rxpshap(In s) {
  CK(need(s, "xpshap", {"phi", "se"}));
  const std::vector<std::vector<double>> ph = mat(get(s.d, "phi")), se = mat(get(s.d, "se"));
  const double z = 1.959963984540054;
  Dots d;
  const std::size_t k = ph.size();
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < ph[i].size(); ++j) {
      const double e = j < (i < se.size() ? se[i].size() : 0) ? se[i][j] : NA;
      d.lab.push_back("x" + std::to_string(j + 1));
      d.est.push_back(ph[i][j]);
      d.lo.push_back(ph[i][j] - z * e);
      d.hi.push_back(ph[i][j] + z * e);
      if (k > 1) d.grp.push_back("row " + std::to_string(i + 1));
    }
  }
  d.main = "Shapley values with 95% intervals";
  d.xlab = "Contribution to the prediction";
  d.ref = 0;
  push(s, dots(s.f, d));
  return true;
}

// enpath: the coefficient paths against log(lambda) and, with folds, the
// cross-validated loss with one standard error either side, lmin dashed
// and l1se dotted.
inline bool renpath(In s) {
  CK(need(s, "enpath", {"lambda", "beta"}));
  const std::vector<double> lam = nv(s.d, "lambda");
  const std::vector<std::vector<double>> b = mat(get(s.d, "beta"));
  std::vector<double> ll;
  for (double e : lam) ll.push_back(std::log(e));
  Grp d;
  for (std::size_t j = 0; j < b.size(); ++j) {
    for (std::size_t q = 0; q < b[j].size() && q < ll.size(); ++q) {
      d.x.push_back(ll[q]);
      d.y.push_back(b[j][q]);
      d.g.push_back("x" + std::to_string(j + 1));
    }
  }
  titled(d, "Coefficient paths", "log(lambda)", "Coefficient");
  d.type = 'l';
  d.ref = 0;
  Pan p = grp(s.f, d);
  if (b.size() > 10) p.key.clear();
  push(s, p);
  if (!has(s.d, "cvm")) return true;
  const std::vector<double> cm = nv(s.d, "cvm"), cd = nv(s.d, "cvsd");
  std::vector<double> l, h;
  for (std::size_t q = 0; q < cm.size(); ++q) {
    l.push_back(cm[q] - (q < cd.size() ? cd[q] : NA));
    h.push_back(cm[q] + (q < cd.size() ? cd[q] : NA));
  }
  Pan c = frame("Cross-validated loss", "log(lambda)", "Mean held-out loss");
  rng(ll, c.x0, c.x1);
  std::vector<double> all = l;
  all.insert(all.end(), h.begin(), h.end());
  rng(all, c.y0, c.y1);
  const std::string c0 = cols(s.f, std::max<int>(1, sat<int>(b.size())))[0];
  It sg;
  sg.kind = SEG;
  sg.cap = 3;
  sg.lw = 1;
  sg.col = c0;
  for (std::size_t q = 0; q < cm.size() && q < ll.size(); ++q) {
    if (!std::isfinite(l[q]) || !std::isfinite(h[q])) continue;
    sg.x.insert(sg.x.end(), {ll[q], ll[q]});
    sg.y.insert(sg.y.end(), {l[q], h[q]});
  }
  c.it.push_back(sg);
  It pt = line(ll, cm, c0);
  pt.kind = PTS;
  pt.r = 2.2;
  c.it.push_back(pt);
  const double wy = c.y1 - c.y0;
  const double a = std::log(num1(get(s.d, "lmin"))), e = std::log(num1(get(s.d, "l1se")));
  if (std::isfinite(a)) c.it.push_back(ref(a, c.y0 - wy, a, c.y1 + wy, 2));
  if (std::isfinite(e)) c.it.push_back(ref(e, c.y0 - wy, e, c.y1 + wy, 3));
  push(s, c);
  return true;
}

// smdbal(type = "hist"): one panel per covariate and one for the
// propensity, the density of each arm over shared bins (R's pretty() of
// about 20 cells, bins closed on the right and the first on both sides):
// an arm's weight in a bin over its total weight and the bin's width, the
// propensity unweighted. The propensity is `ps`, or the logistic fit of d
// on x that smdbal() itself uses.
inline bool smhist(In s) {
  CK(need(s, "smdbal", {"tab"}));
  const std::size_t n = vlen(get(s.a, "d"));
  std::vector<int> d01;
  Ctx q = s.c;
  q.in = &s.a;
  CK(bin01(q, get(s.a, "d"), "d", n, d01));
  std::vector<double> xv;
  std::vector<std::string> nm;
  CK(cxmat(q, get(s.a, "x"), n, xv, nm));
  const ax::Cols tv = sv_(get(s.d, "tab"), "var");
  if (tv.size() == nm.size()) nm = tv;
  std::vector<double> w(n, 1.0), ps;
  const bool hw = has(s.a, "w");
  if (hw) w = ax::nums(get(s.a, "w"));
  if (has(s.a, "ps")) {
    ps = ax::nums(get(s.a, "ps"));
  } else {
    std::vector<double> dv(d01.begin(), d01.end());
    pev::cdat cd{dv.data(), dv.data(), xv.data(), sat<int>(n), sat<int>(nm.size())};
    std::vector<int> all(n);
    for (std::size_t i = 0; i < n; ++i) all[i] = sat<int>(i);
    if (!pev::pscore(cd, all, ps)) return s.c.fail("the logistic propensity has no finite fit; give `ps`.");
  }
  if (w.size() != n || ps.size() != n) return s.c.fail("`w` and `ps` must have one value per unit.");
  const std::size_t p = nm.size();
  for (std::size_t j = 0; j <= p; ++j) {
    const std::vector<double> z = j < p ? std::vector<double>(xv.begin() + sat<std::ptrdiff_t>(j * n),
                                                              xv.begin() + sat<std::ptrdiff_t>((j + 1) * n))
                                        : ps;
    const std::string lab = j < p ? nm[j] : "propensity";
    const std::vector<double> br = pretty(lo(z), hi(z), 20);
    Grp g;
    for (int a : {1, 0}) {
      const std::string arm = a == 1 ? "treated" : "control";
      std::vector<double> m(br.size() - 1, 0.0);
      double tot = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        if (d01[i] != a) continue;
        const double wi = j < p ? w[i] : 1.0;
        std::size_t b = 0;
        while (b + 2 < br.size() && z[i] > br[b + 1]) ++b;
        m[b] += wi;
        tot += wi;
      }
      for (std::size_t b = 0; b + 1 < br.size(); ++b) {
        g.x.push_back(br[b]);
        g.y.push_back(m[b] / (tot * (br[b + 1] - br[b])));
        g.g.push_back(arm);
      }
      g.x.push_back(br.back());
      g.y.push_back(g.y.back());
      g.g.push_back(arm);
    }
    titled(g, lab, lab.c_str(), "Density");
    g.type = 's';
    push(s, grp(s.f, g));
  }
  return true;
}
inline bool rsmdb(In s) {
  std::string ty = "dots";
  if (!str1((*s.c.in).t == Val::OBJ ? s.c["type"] : nul, ty) || (ty != "dots" && ty != "hist")) {
    return s.c.fail("`type` must be one of \"dots\", \"hist\".");
  }
  return ty == "hist" ? smhist(s) : rsmdbal(s);
}
