// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// ncvplt() (R/ncv.R) for clab_jrun(): the rows R's plot draws (what it
// returns invisibly), with the checks of R in its words, and their
// drawing for plotsvg(): the estimates over the years with their
// intervals as bands, one line per group, a "!" by a flagged estimate
// (BJS's mark, "interpret with care"); or the percent RSEs (or the
// p-values) of y against those of x with the line of equality. The
// drawing arguments (main, col, pal, ...) are plotsvg()'s. Included in
// namespace sv after jsvg3.inc.

// a data frame: an object of columns (arrays)
inline bool ncdf(const Val &x) {
  if (x.t != Val::OBJ || x.a.empty()) return false;
  for (const Val &e : x.a) {
    if (e.t != Val::ARR) return false;
  }
  return true;
}

inline const char *ncfirst(const Val &x, std::initializer_list<const char *> ks) {
  for (const char *k : ks) {
    if (x.t == Val::OBJ && std::find(x.k.begin(), x.k.end(), k) != x.k.end()) return k;
  }
  return nullptr;
}

// the trend's table: x itself, or the `est` of a result of ncvst()
inline const Val &nctab(const Val &x) {
  if (x.t == Val::OBJ && !ncdf(x) && ncdf(get(x, "est"))) return get(x, "est");
  return x;
}

bool ncvplt(Ctx &c, Val &out) {
  int ty = 0;
  CK(ckarg(c, "type", {"trend", "cmp"}, ty));
  out = vobj();
  if (ty == 0) {
    const Val &x = nctab(c["x"]);
    const char *tn = ncfirst(x, {"year", "pool"}), *vn = ncfirst(x, {"rate", "total", "pc", "prev", "incident"});
    if (!ncdf(x) || tn == nullptr || vn == nullptr || ncfirst(x, {"lo"}) == nullptr || ncfirst(x, {"hi"}) == nullptr) {
      return ckstop(c, "`x` must be a result of ncvrt(), ncvpc() or ncvst() for type = \"trend\"");
    }
    const std::size_t n = get(x, tn).a.size();
    Val g = varr(), fl = varr();
    const Val &gc = get(x, "group"), &fc = get(x, "flag");
    for (std::size_t i = 0; i < n; ++i) {
      g.a.push_back(gc.t == Val::ARR && i < gc.a.size() ? vstr(ax::vlab(gc.a[i])) : vstr(""));
      fl.a.push_back(vbool(fc.t == Val::ARR && i < fc.a.size() && fc.a[i].t == Val::BOOL && fc.a[i].b));
    }
    auto numc = [&](const char *k) {
      Val v = varr();
      for (double e : nv(x, k)) v.a.push_back(std::isnan(e) ? Val() : vnum(e));
      return v;
    };
    put(out, "x", get(x, tn));
    put(out, "series", g);
    put(out, "y", numc(vn));
    put(out, "lo", numc("lo"));
    put(out, "hi", numc("hi"));
    put(out, "flag", fl);
    return true;
  }
  const Val &x = c["x"], &y = c["y"];
  if (!ncdf(x)) return ckstop(c, "`x` must be a result of ncvrt(), ncvpc(), ncvgvf() or ncvdf()");
  if (y.t == Val::NUL) return ckstop(c, "`y` is needed for type = \"cmp\"");
  auto rows = [](const Val &t) {
    std::size_t n = 0;
    for (const Val &e : t.a) n = std::max(n, e.a.size());
    return n;
  };
  if (!ncdf(y) || rows(y) != rows(x)) return ckstop(c, "`y` must be a result with the rows of `x`");
  const char *vn = ncfirst(x, {"p"}) && ncfirst(y, {"p"}) ? "p" : "cv";
  if (!ncfirst(x, {vn}) || !ncfirst(y, {vn})) {
    return ckstop(c, "`x` and `y` must both have percent RSEs (`cv`) or p-values (`p`)");
  }
  auto numc = [&](const Val &t) {
    Val v = varr();
    for (double e : nv(t, vn)) v.a.push_back(std::isnan(e) ? Val() : vnum(e));
    return v;
  };
  put(out, "x", numc(x));
  put(out, "y", numc(y));
  return true;
}

inline bool rncvplt(In s) {
  int ty = 0;
  const Val &t = get(s.a, "type");
  const Val &t1 = t.t == Val::ARR && !t.a.empty() ? t.a[0] : t;
  if (t1.t == Val::STR && !t1.s.empty() && std::string("cmp").compare(0, t1.s.size(), t1.s) == 0) ty = 1;
  if (ty == 0) {
    CK(need(s, "ncvplt", {"x", "y", "lo", "hi", "series", "flag"}));
    const Val &x = nctab(get(s.a, "x"));
    const std::string vn = ncfirst(x, {"rate", "total", "pc", "prev", "incident"});
    static const char *const vk[] = {"rate", "total", "pc", "prev", "incident"};
    static const char *const tt[] = {"Victimization rate", "Number of victimizations", "Percent of victimizations",
                                     "Prevalence", "Number of incidents"};
    static const char *const yl[] = {"Rate per 1,000", "Victimizations", "Percent", "Percent victimized",
                                     "Incidents"};
    int k = 0;
    while (k < 4 && vn != vk[k]) ++k;
    Grp d;
    d.x = xpos(get(s.d, "x"), d.xa);
    d.y = nv(s.d, "y");
    d.lo = nv(s.d, "lo");
    d.hi = nv(s.d, "hi");
    d.g = sv_(s.d, "series");
    titled(d, tt[k], ncfirst(x, {"year"}) ? "Year" : "Years", yl[k]);
    Pan p = grp(s.f, d);
    bool any = false;
    const std::vector<Val> fl = plt::elems(get(s.d, "flag"));
    for (std::size_t i = 0; i < fl.size() && i < d.x.size(); ++i) {
      if (fl[i].t != Val::BOOL || !fl[i].b || !std::isfinite(d.y[i])) continue;
      p.it.push_back(text(d.x[i], d.y[i], " !", 0));
      any = true;
    }
    if (any) p.key.push_back({"! interpret with care", "#000000", 0, -1});
    push(s, p);
    return true;
  }
  CK(need(s, "ncvplt", {"x", "y"}));
  const bool pv = ncfirst(get(s.a, "x"), {"p"}) && ncfirst(get(s.a, "y"), {"p"});
  const std::string lab = pv ? "p-value" : "Percent RSE";
  Pan p = frame((lab + ": y against x").c_str(), (lab + ", x").c_str(), (lab + ", y").c_str());
  const std::vector<double> u = nv(s.d, "x"), v = nv(s.d, "y");
  std::vector<double> pu, pvv, all = {0};
  for (std::size_t i = 0; i < u.size() && i < v.size(); ++i) {
    if (!std::isfinite(u[i]) || !std::isfinite(v[i])) continue;
    pu.push_back(u[i]);
    pvv.push_back(v[i]);
    all.push_back(u[i]);
    all.push_back(v[i]);
  }
  if (pv) all = {0, 1};
  rng(all, p.x0, p.x1);
  p.y0 = p.x0;
  p.y1 = p.x1;
  const double w = p.x1 - p.x0;
  p.it.push_back(ref(p.x0 - w, p.x0 - w, p.x1 + w, p.x1 + w, 2));
  It pt = line(pu, pvv, cols(s.f, 1)[0]);
  pt.kind = PTS;
  p.it.push_back(pt);
  push(s, p);
  return true;
}
