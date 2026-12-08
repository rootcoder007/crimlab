// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Reviews, entitlements and decision makers (R/rvw.R): whether a review
// due by a set day was held, on how many days of a stay an entitlement was
// missed, and whether decision makers decide alike. The checks, their
// order and their messages are those of the R functions.

namespace rvw {

// numbers with NA for null; false when the argument is not numeric
inline bool nums(const Val &o, std::vector<double> &v) {
  if (!ax::numv(o)) return false;
  v = plt::vals(o);
  return true;
}
// numbers, or nothing but missing values
inline bool numsna(const Val &o, std::vector<double> &v) {
  if (nums(o, v)) return true;
  const std::vector<Val> e = plt::elems(o);
  for (const Val &x : e) {
    if (x.t != Val::NUL) return false;
  }
  v.assign(e.size(), NA);
  return true;
}
inline bool anyna(const std::vector<double> &v) {
  for (double x : v) {
    if (std::isnan(x)) return true;
  }
  return false;
}
// .sdnum(): numbers from 0, none missing
inline bool from0(Ctx &c, const Val &o, const char *nm, std::vector<double> &v) {
  bool ok = nums(o, v) && !v.empty() && !anyna(v);
  for (std::size_t i = 0; ok && i < v.size(); ++i) ok = v[i] >= 0;
  if (!ok) return c.fail("`%s` must be numbers from 0 with no missing value.", nm);
  return true;
}
// .sdpct(): percentages from 0 to 100, none missing
inline bool pct(Ctx &c, const Val &o, const char *nm, std::vector<double> &v) {
  bool ok = nums(o, v) && !v.empty() && !anyna(v);
  for (std::size_t i = 0; ok && i < v.size(); ++i) ok = v[i] >= 0 && v[i] <= 100;
  if (!ok) return c.fail("`%s` must be percentages from 0 to 100 with no missing value.", nm);
  return true;
}
// .sdcuts(): increasing numbers above 0 and below `top`
inline bool cuts(Ctx &c, const Val &o, double top, std::vector<double> &v) {
  bool ok = nums(o, v) && !v.empty() && !anyna(v);
  for (std::size_t i = 0; ok && i < v.size(); ++i) ok = v[i] > 0 && v[i] < top && (i == 0 || v[i] > v[i - 1]);
  if (!ok) {
    return std::isfinite(top) ? c.fail("`cuts` must be increasing numbers above 0 and below %.15g.", top)
                              : c.fail("`cuts` must be increasing numbers above 0.");
  }
  return true;
}
// .sdlev(): one number between 0 and 1
inline bool level(Ctx &c, double &lv) {
  const Val &o = c["level"];
  lv = 0.95;
  if (o.t == Val::NUL) return true;
  std::vector<double> v;
  if (!nums(o, v) || v.size() != 1 || !std::isfinite(v[0]) || v[0] <= 0 || v[0] >= 1) {
    return c.fail("`level` must be one number between 0 and 1.");
  }
  lv = v[0];
  return true;
}
// labels, one per row and none missing; false otherwise
inline bool labels(const Val &o, std::size_t n, ax::Cols &l) {
  const std::vector<Val> e = plt::elems(o);
  if (e.size() != n) return false;
  for (const Val &x : e) {
    if (ax::vna(x) || x.t == Val::ARR || x.t == Val::OBJ) return false;
    l.push_back(ax::vlab(x));
  }
  return true;
}
// .sdgrp(): the groups in the order they appear, then "all"; code[i] the
// group of row i
struct Grp {
  ax::Cols lev;
  std::vector<std::size_t> code;
  // each code converted on its own: MSVC warns (C4244) at size_t to double
  // inside the range constructor
  std::vector<double> codes() const {
    std::vector<double> v;
    v.reserve(code.size());
    for (const std::size_t k : code) v.push_back(static_cast<double>(k));
    return v;
  }
};
inline bool groups(Ctx &c, std::size_t n, Grp &g) {
  const Val &o = c["by"];
  g.code.assign(n, 0);
  if (o.t != Val::NUL) {
    ax::Cols l;
    if (!labels(o, n, l)) return c.fail("`by` must have one label per stay and no missing value.");
    for (std::size_t i = 0; i < n; ++i) {
      std::size_t k = 0;
      while (k < g.lev.size() && g.lev[k] != l[i]) ++k;
      if (k == g.lev.size()) g.lev.push_back(l[i]);
      g.code[i] = k;
    }
  }
  g.lev.push_back("all");
  return true;
}
}  // namespace rvw

// rvwtim()
bool rvwtim(Ctx &c, Val &out) {
  std::vector<double> days, first, dv, ct;
  CK(rvw::from0(c, c["days"], "days", days));
  const std::size_t n = days.size();
  bool ok = rvw::numsna(c["first"], first) && first.size() == n;
  for (std::size_t i = 0; ok && i < n; ++i) ok = std::isnan(first[i]) || first[i] >= 0;
  if (!ok) return c.fail("`first` must be numbers from 0 (NA: never reviewed), one per stay.");
  if (!rvw::nums(c["due"], dv) || dv.size() != 1 || !std::isfinite(dv[0]) || dv[0] <= 0) {
    return c.fail("`due` must be one number above 0.");
  }
  const double due = dv[0];
  if (c["cuts"].t == Val::NUL) ct.assign(1, due);
  else CK(rvw::cuts(c, c["cuts"], Inf, ct));
  rvw::Grp g;
  CK(rvw::groups(c, n, g));
  double lv = 0.0;
  CK(rvw::level(c, lv));
  const svk::Rvw o = svk::rvwtm(days, first, due, ct, g.codes(), g.lev.size(), lv);
  const ax::Cols lab = svk::rvbnd(ct, false);
  ax::Cols cg, cb;
  std::vector<double> cv;
  for (const std::string &k : g.lev) {
    for (const std::string &b : lab) {
      cg.push_back(k);
      cb.push_back(b);
    }
  }
  for (std::size_t i = 0; i < o.n.size(); ++i) cv.push_back(o.n[i] - o.rev[i]);
  Frame f, s;
  f.str("group", cg);
  f.str("band", cb);
  f.num("n", o.n);
  f.num("rev", o.rev);
  f.num("never", cv);
  f.num("share", o.sh);
  f.num("lo", o.lo);
  f.num("hi", o.hi);
  s.str("group", g.lev);
  s.num("n", o.sn);
  s.num("rev", o.sr);
  s.num("past", o.sp);
  s.num("pastnever", o.spn);
  s.num("share", o.ss);
  s.num("lo", o.sl);
  s.num("hi", o.sh2);
  s.num("late", o.late);
  s.num("med", o.med);
  out = vobj();
  put(out, "cov", f.o);
  put(out, "sum", s.o);
  put(out, "due", vnum(due));
  put(out, "level", vnum(lv));
  nana(out);
  return true;
}

// entcmp()
bool entcmp(Ctx &c, Val &out) {
  std::vector<double> miss, days, ct, hours, ref;
  CK(rvw::pct(c, c["miss"], "miss", miss));
  const std::size_t n = miss.size();
  const bool hd = c["days"].t != Val::NUL, hh = c["hours"].t != Val::NUL, hr = c["ref"].t != Val::NUL;
  if (hd) {
    CK(rvw::from0(c, c["days"], "days", days));
    if (days.size() != n) return c.fail("`days` must have one value per stay.");
  }
  if (c["cuts"].t == Val::NUL) ct = {20, 50};
  else CK(rvw::cuts(c, c["cuts"], 100, ct));
  rvw::Grp g;
  CK(rvw::groups(c, n, g));
  double lv = 0.0;
  CK(rvw::level(c, lv));
  if (hh) {
    bool ok = rvw::numsna(c["hours"], hours) && hours.size() == n;
    for (std::size_t i = 0; ok && i < n; ++i) ok = std::isnan(hours[i]) || hours[i] >= 0;
    if (!ok) return c.fail("`hours` must be numbers from 0 (NA: none missed), one per stay.");
  }
  if (hr) {
    CK(rvw::pct(c, c["ref"], "ref", ref));
    if (ref.size() != n) return c.fail("`ref` must have one value per stay.");
  }
  const svk::Ent o = svk::entcm(miss, days, hours, ref, ct, g.codes(), g.lev.size(), lv);
  ax::Cols lab = svk::rvbnd(ct, true), tg, tb;
  lab.insert(lab.begin(), "0");
  lab.push_back("100");
  for (const std::string &k : g.lev) {
    for (const std::string &b : lab) {
      tg.push_back(k);
      tb.push_back(b);
    }
  }
  std::vector<double> sday;
  for (std::size_t k = 0; k < o.md.size(); ++k) sday.push_back(hd ? o.md[k] / (100 * o.dd[k]) : NA);
  Frame t, s;
  t.str("group", tg);
  t.str("band", tb);
  t.num("n", o.n);
  t.num("share", o.sh);
  s.str("group", g.lev);
  s.num("n", o.sn);
  s.num("none", o.none);
  s.num("all", o.all);
  s.num("share", o.ss);
  s.num("lo", o.sl);
  s.num("hi", o.sh2);
  s.num("half", o.half);
  s.num("dayshr", sday);
  out = vobj();
  put(out, "tab", t.o);
  put(out, "sum", s.o);
  if (hh) {
    double tot = 0;
    for (double v : o.hn) tot += v;
    std::vector<double> sh2;
    for (double v : o.hn) sh2.push_back(v / tot);
    Frame h;
    h.str("band", svk::rvbnd({0.5, 1, 2, 3}, false));
    h.num("n", o.hn);
    h.num("share", sh2);
    put(out, "hrs", h.o);
  }
  if (hr) {
    Frame r;
    r.str("group", g.lev);
    r.num("n", o.rn);
    r.num("most", o.most);
    r.num("net", o.net);
    put(out, "ref", r.o);
  }
  put(out, "level", vnum(lv));
  return true;
}

// dmvar()
bool dmvar(Ctx &c, Val &out) {
  ax::Cols dec, dm, lev;
  const std::size_t n = plt::len(c["dec"]);
  if (n == 0 || !rvw::labels(c["dec"], n, dec)) return c.fail("`dec` must be labels with no missing value.");
  if (!rvw::labels(c["dm"], n, dm)) return c.fail("`dm` must have one label per case and no missing value.");
  const std::vector<Val> oe = plt::elems(c["out"]);
  const bool one = oe.size() == 1 && !ax::vna(oe[0]) && oe[0].t != Val::ARR && oe[0].t != Val::OBJ;
  const std::string ov = one ? ax::vlab(oe[0]) : "";
  if (!one || !ax::has(dec, ov)) return c.fail("`out` must be one of the decisions in `dec`.");
  std::vector<double> code(n), hit(n);
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t k = 0;
    while (k < lev.size() && lev[k] != dm[i]) ++k;
    if (k == lev.size()) lev.push_back(dm[i]);
    code[i] = static_cast<double>(k);
    hit[i] = dec[i] == ov;
  }
  if (lev.size() < 2) return c.fail("`dm` must name two or more decision makers.");
  double nmin = 5;
  if (c["nmin"].t != Val::NUL) {
    std::vector<double> v;
    if (!rvw::nums(c["nmin"], v) || v.size() != 1 || !std::isfinite(v[0]) || v[0] < 1 || v[0] != std::round(v[0])) {
      return c.fail("`nmin` must be one whole number from 1.");
    }
    nmin = v[0];
  }
  double lv = 0.0;
  CK(rvw::level(c, lv));
  const svk::Dmv o = svk::dmvr(code, hit, lev.size(), nmin, lv);
  Frame t, ts, d;
  t.str("dm", lev);
  t.num("n", o.n);
  t.num("k", o.k);
  t.num("rate", o.rate);
  t.num("lo", o.lo);
  t.num("hi", o.hi);
  t.num("share", o.share);
  ts.str("set", {"all", "n >= nmin"});
  ts.num("m", {o.tst[0][0], o.tst[1][0]});
  ts.num("stat", {o.tst[0][1], o.tst[1][1]});
  ts.num("df", {o.tst[0][2], o.tst[1][2]});
  ts.num("p", {o.tst[0][3], o.tst[1][3]});
  ts.num("low", {o.tst[0][4], o.tst[1][4]});
  d.str("dm", lev);
  d.num("stat", o.ds);
  d.num("df", o.df);
  d.num("p", o.dp);
  out = vobj();
  put(out, "tab", t.o);
  put(out, "test", ts.o);
  put(out, "drop", d.o);
  put(out, "out", vstr(ov));
  put(out, "level", vnum(lv));
  nana(out);
  return true;
}
