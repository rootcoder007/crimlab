// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// nigtst(), rsfac(), rndnum() and ssdup() (R/fat.R): tests of the amounts
// of transactions, in the words of R's refusals. Included after jval.inc
// (adnum) and jsar.inc (cknumd).

namespace vr {

// The amounts of x as R reads them: numbers, null missing; an empty
// array is no amounts.
inline bool fatx(Ctx &c, const char *nm, std::vector<double> &v) {
  const Val &o = c[nm];
  if (o.t == Val::ARR && o.a.empty()) {
    v.clear();
    return true;
  }
  return adnum(c, nm, v);
}

// The first nd digits of each amount (clab_bdig, positive values), 0 when
// set aside.
inline std::vector<int> fatdig(const std::vector<double> &v, int nd) {
  std::vector<int> d(v.size());
  int cnt[4];
  clab_bdig(v.data(), sat<int>(v.size()), nd, -1, 1, d.data(), cnt);
  return d;
}

// The mean absolute deviation of bnft() for the digits d of nd digits.
inline double fatmad(const std::vector<int> &d, int nd) {
  const int k = 9 * (nd == 1 ? 1 : 10);
  std::vector<double> obs(sat<std::size_t>(k)), wk(sat<std::size_t>(k));
  double o[6];
  if (clab_bnft(d.data(), sat<int>(d.size()), nd, 0, 0, obs.data(), wk.data(), o) != CLAB_OK) return NA;
  return o[5];
}

// The mean absolute deviation of the second digits from Benford's law.
inline double fatsec(const std::vector<int> &d2) {
  double cnt[10] = {0};
  double m = 0;
  for (int x : d2) {
    if (x <= 0) continue;
    cnt[x % 10] += 1;
    m += 1;
  }
  double s = 0;
  for (int d = 0; d < 10; ++d) {
    double e = 0;
    for (int k = 1; k <= 9; ++k) e += std::log10(1 + 1.0 / (10.0 * k + d));
    s += std::fabs(cnt[d] / m - e);
  }
  return s / 10;
}

bool nigtst(Ctx &c, Val &out) {
  std::vector<double> x;
  CK(fatx(c, "x", x));
  Nv lo, top;
  CK(cknumd(c, "lo", 10, lo, 0));
  CK(cknumd(c, "top", 10, top, 1, HUGE_VAL, false, true));
  std::vector<double> v;
  for (double a : x) {
    if (std::isfinite(a) && a > 0 && a >= lo[0]) v.push_back(a);
  }
  if (v.empty()) return ckstop(c, "`x` holds no positive amount of at least `lo`");
  const std::size_t n = v.size();
  const std::vector<int> d1 = fatdig(v, 1), d2 = fatdig(v, 2);
  const double mad[3] = {fatmad(d1, 1), fatsec(d2), fatmad(d2, 2)};
  static const double cut[3][3] = {{0.006, 0.012, 0.015}, {0.008, 0.010, 0.012}, {0.0012, 0.0018, 0.0022}};
  static const char *const lab[] = {"close", "acceptable", "marginal", "nonconformity"};
  static const char *const tn[] = {"first", "second", "firsttwo"};
  Val ts = varr(), cf = varr();
  for (int i = 0; i < 3; ++i) {
    ts.a.push_back(vstr(tn[i]));
    if (std::isnan(mad[i])) {
      cf.a.push_back(Val());
      continue;
    }
    int k = 0;
    for (int j = 0; j < 3; ++j) k += mad[i] >= cut[i][j];
    cf.a.push_back(vstr(lab[k]));
  }
  Frame fc;
  fc.add("test", ts);
  fc.num("mad", mad, 3);
  fc.add("conf", cf);
  // the summation test
  std::vector<double> dg(90), sn(90, 0), ss(90, 0), sh(90), se(90, 1.0 / 90);
  double tot = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (d2[i] <= 0) continue;
    sn[sat<std::size_t>(d2[i] - 10)] += 1;
    ss[sat<std::size_t>(d2[i] - 10)] += v[i];
  }
  for (std::size_t j = 0; j < 90; ++j) {
    dg[j] = 10.0 + static_cast<double>(j);
    tot += ss[j];
  }
  for (std::size_t j = 0; j < 90; ++j) sh[j] = ss[j] / tot;
  Frame fs;
  fs.num("digit", dg);
  fs.num("n", sn);
  fs.num("sum", ss);
  fs.num("share", sh);
  fs.num("exp", se);
  // the last-two digits test
  std::vector<double> ld(100), lc(100, 0);
  double m = 0;
  for (double a : v) {
    if (a < 10 || a >= 9007199254740992.0) continue;
    lc[static_cast<std::size_t>(std::fmod(std::floor(a), 100.0))] += 1;
    m += 1;
  }
  const double e = m / 100;
  double chi = NA, p = NA;
  if (m > 0) {
    chi = 0;
    for (double o : lc) chi += (o - e) * (o - e) / e;
    p = clab_pchisq(chi, 99, 0);
  }
  for (std::size_t j = 0; j < 100; ++j) ld[j] = static_cast<double>(j);
  Frame fl;
  fl.num("digit", ld);
  fl.num("count", lc);
  fl.num("exp", std::vector<double>(100, e));
  const double cs[3] = {chi, 99, p};
  static const char *const cn[] = {"chisq", "df", "p"};
  // the number duplication test
  std::vector<double> u;
  std::vector<double> uc;
  std::unordered_map<double, std::size_t> at;
  for (double a : v) {
    auto it = at.find(a);
    if (it == at.end()) {
      at.emplace(a, u.size());
      u.push_back(a);
      uc.push_back(1);
    } else {
      uc[it->second] += 1;
    }
  }
  std::vector<std::size_t> o;
  for (std::size_t i = 0; i < u.size(); ++i) {
    if (uc[i] > 1) o.push_back(i);
  }
  std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return uc[a] != uc[b] ? uc[a] > uc[b] : u[a] < u[b]; });
  if (static_cast<double>(o.size()) > top[0]) o.resize(static_cast<std::size_t>(top[0]));
  std::vector<double> da, dc, ds;
  for (std::size_t i : o) {
    da.push_back(u[i]);
    dc.push_back(uc[i]);
    ds.push_back(uc[i] / static_cast<double>(n));
  }
  Frame fd;
  fd.num("amount", da);
  fd.num("count", dc);
  fd.num("share", ds);
  out = vobj();
  put(out, "conf", fc.o);
  put(out, "sum", fs.o);
  put(out, "last", fl.o);
  put(out, "chisq", nvec(3, cn, cs));
  put(out, "dup", fd.o);
  put(out, "n", vnum(static_cast<double>(n)));
  return true;
}

// The labels of a subset argument, one per amount; ok[i] false where it
// is missing (null), as.character() of a number otherwise.
inline bool fatlab(Ctx &c, const char *nm, std::size_t n, std::vector<std::string> &g, std::vector<int> &ok) {
  const Val &o = c[nm];
  if (vlen(o) != n) return ckstop(c, "`%s` must have one label per amount, %d", nm, sat<int>(n));
  g.assign(n, std::string());
  ok.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    if (e.t == Val::NUL) continue;
    if (!lab(e, g[i])) return ckstop(c, "`%s` must be labels", nm);
    ok[i] = 1;
  }
  return true;
}

bool rsfac(Ctx &c, Val &out) {
  std::vector<double> x;
  CK(fatx(c, "x", x));
  std::vector<std::string> g;
  std::vector<int> ok;
  CK(fatlab(c, "by", x.size(), g, ok));
  Nv cut;
  const bool hc = c.has("cut");
  if (hc) CK(cknum(c, c["cut"], "cut", cut, true, 1));
  std::map<std::string, std::vector<double>> s;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (std::isfinite(x[i]) && x[i] > 0 && ok[i]) s[g[i]].push_back(x[i]);
  }
  if (s.empty()) return ckstop(c, "`x` holds no positive amount with a subset");
  struct Row {
    std::string g;
    double n, tot, mx, sec, rsf, rsfm;
  };
  std::vector<Row> r;
  for (auto &kv : s) {
    std::vector<double> &v = kv.second;
    double tot = 0;
    for (double a : v) tot += a;
    std::sort(v.begin(), v.end(), [](double a, double b) { return a > b; });
    const double n = static_cast<double>(v.size());
    Row w{kv.first, n, tot, v[0], NA, NA, NA};
    if (v.size() > 1) {
      double rest = 0;
      for (std::size_t j = 1; j < v.size(); ++j) rest += v[j];
      w.sec = v[1];
      w.rsf = v[0] / v[1];
      w.rsfm = v[0] / (rest / (n - 1));
    }
    r.push_back(w);
  }
  // decreasing factor, NA last, then the labels by their bytes (std::map)
  std::stable_sort(r.begin(), r.end(), [](const Row &a, const Row &b) {
    if (std::isnan(a.rsf) || std::isnan(b.rsf)) return !std::isnan(a.rsf) && std::isnan(b.rsf);
    return a.rsf > b.rsf;
  });
  std::vector<std::string> gs;
  std::vector<double> n, tot, mx, sec, rsf, rsfm;
  std::vector<int> fl;
  for (const Row &w : r) {
    gs.push_back(w.g);
    n.push_back(w.n);
    tot.push_back(w.tot);
    mx.push_back(w.mx);
    sec.push_back(w.sec);
    rsf.push_back(w.rsf);
    rsfm.push_back(w.rsfm);
    fl.push_back(!hc || std::isnan(w.rsf) ? -1 : w.rsf > cut[0]);
  }
  Frame f;
  f.str("group", gs);
  f.num("n", n);
  f.num("total", tot);
  f.num("max", mx);
  f.num("second", sec);
  f.num("rsf", rsf);
  f.num("rsfm", rsfm);
  f.lgl("flag", fl.data(), fl.size());
  out = f.o;
  return true;
}

bool rndnum(Ctx &c, Val &out) {
  std::vector<double> x;
  CK(fatx(c, "x", x));
  const bool hb = c.has("by");
  std::vector<std::string> g;
  std::vector<int> ok(x.size(), 1);
  if (hb) CK(fatlab(c, "by", x.size(), g, ok));
  Nv dp, mult, lim, w;
  CK(cknumd(c, "dp", 2, dp, 0, 6, false, true));
  if (c.has("mult")) {
    CK(cknum(c, c["mult"], "mult", mult, false, -HUGE_VAL, HUGE_VAL, true, true));
  } else {
    mult.v = {10, 100, 1000};
  }
  const bool hl = c.has("lim");
  if (hl) {
    CK(cknum(c, c["lim"], "lim", lim, true, -HUGE_VAL, HUGE_VAL, true));
    if (c.has("w")) {
      CK(cknum(c, c["w"], "w", w, true, -HUGE_VAL, HUGE_VAL, true));
    } else {
      w.v = {lim[0] / 10};
    }
  }
  std::map<std::string, std::vector<double>> s;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (std::isfinite(x[i]) && x[i] > 0 && ok[i]) s[hb ? g[i] : std::string()].push_back(x[i]);
  }
  if (s.empty()) return ckstop(c, "`x` holds no positive amount");
  const double pw = std::pow(10.0, dp[0]);
  double mx = 0;
  for (const auto &kv : s) {
    for (double a : kv.second) mx = std::fmax(mx, a);
  }
  if (mx * pw >= 9007199254740992.0) {
    return ckstop(c, "`x` holds amounts of 2^53 / 10^dp or more (%g with dp = %d), whose last digits a double does not hold",
                  mx, static_cast<int>(dp[0]));
  }
  Val rg = varr(), lg = varr();
  std::vector<double> rm, rn, rk, rs, re, rp, ll, lw, lb, la, lp, lt, lse, lpd;
  for (const auto &kv : s) {
    const std::vector<double> &v = kv.second;
    const double n = static_cast<double>(v.size());
    for (double m : mult.v) {
      double k = 0;
      for (double a : v) k += std::fmod(std::nearbyint(a * pw), m * pw) == 0;
      const double p0 = 1 / (m * pw);
      rg.a.push_back(hb ? vstr(kv.first) : Val());
      rm.push_back(m);
      rn.push_back(n);
      rk.push_back(k);
      rs.push_back(k / n);
      re.push_back(p0);
      rp.push_back(clab_pbinom(k - 1, n, p0, 0));
    }
    if (!hl) continue;
    const double L = lim[0], W = w[0];
    double nb = 0, na = 0;
    for (double a : v) {
      nb += a >= L - W && a < L;
      na += a >= L && a < L + W;
    }
    double st[7], th = NA, se = NA, pd = NA;
    if (v.size() >= 10) {
      std::vector<double> lv(v.size());
      for (std::size_t i = 0; i < v.size(); ++i) lv[i] = std::log(v[i]);
      if (clab_mccr(lv.data(), sat<int>(lv.size()), std::log(L), 0, 0, st) == CLAB_OK) {
        th = st[0];
        se = st[1];
        pd = 2 * clab_pnorm(-std::fabs(st[0] / st[1]));
      }
    }
    lg.a.push_back(hb ? vstr(kv.first) : Val());
    ll.push_back(L);
    lw.push_back(W);
    lb.push_back(nb);
    la.push_back(na);
    lp.push_back(nb + na > 0 ? clab_pbinom(nb - 1, nb + na, 0.5, 0) : NA);
    lt.push_back(th);
    lse.push_back(se);
    lpd.push_back(pd);
  }
  Frame fr;
  fr.add("group", rg);
  fr.num("mult", rm);
  fr.num("n", rn);
  fr.num("k", rk);
  fr.num("share", rs);
  fr.num("exp", re);
  fr.num("p", rp);
  out = vobj();
  put(out, "round", fr.o);
  if (hl) {
    Frame fl;
    fl.add("group", lg);
    fl.num("lim", ll);
    fl.num("w", lw);
    fl.num("below", lb);
    fl.num("above", la);
    fl.num("p", lp);
    fl.num("theta", lt);
    fl.num("se", lse);
    fl.num("pd", lpd);
    put(out, "lim", fl.o);
  } else {
    put(out, "lim", Val());
  }
  return true;
}

// Column names given as text, none missing (null: absent).
inline bool fatcols(Ctx &c, const char *nm, std::vector<std::string> &v) {
  v.clear();
  const Val &o = c[nm];
  if (o.t == Val::STR) {
    v.push_back(o.s);
    return true;
  }
  if (o.t != Val::ARR || o.a.empty()) return false;
  for (const Val &e : o.a) {
    if (e.t != Val::STR) return false;
    v.push_back(e.s);
  }
  return true;
}

// The key of row i over the columns at pos, as .clkey() writes it.
inline std::string fatkey(const std::vector<Dcol> &cs, const std::vector<std::size_t> &pos, std::size_t i) {
  std::string k;
  for (std::size_t q = 0; q < pos.size(); ++q) {
    if (q) k += '\r';
    const Dcol &d = cs[pos[q]];
    if (d.na[i]) {
      k += "\\N";
      continue;
    }
    for (char ch : d.s[i]) {
      if (ch == '\\') k += "\\\\";
      else if (ch == '\r') k += "\\r";
      else k += ch;
    }
  }
  return k;
}

// The rows (in order) whose key over pos occurs more than once.
inline std::vector<std::size_t> fatdups(const std::vector<std::string> &key) {
  std::unordered_map<std::string, int> ct;
  for (const std::string &k : key) ++ct[k];
  std::vector<std::size_t> r;
  for (std::size_t i = 0; i < key.size(); ++i) {
    if (ct[key[i]] > 1) r.push_back(i);
  }
  return r;
}

// The groups of rows by their keys: the group of each (from 1, in the
// order of its first row), rows ordered by group then row; appends to
// the result's columns.
inline void fatgrp(const std::vector<std::string> &key, std::vector<std::size_t> rows, const char *ty, Val &tv,
                   std::vector<double> &gv, std::vector<double> &rv, std::vector<double> &nv,
                   std::vector<std::size_t> &all) {
  std::unordered_map<std::string, int> at;
  std::vector<int> g(rows.size()), size;
  for (std::size_t q = 0; q < rows.size(); ++q) {
    auto it = at.find(key[rows[q]]);
    if (it == at.end()) {
      g[q] = sat<int>(size.size()) + 1;
      at.emplace(key[rows[q]], g[q]);
      size.push_back(1);
    } else {
      g[q] = it->second;
      ++size[sat<std::size_t>(it->second - 1)];
    }
  }
  std::vector<std::size_t> o(rows.size());
  for (std::size_t q = 0; q < o.size(); ++q) o[q] = q;
  std::stable_sort(o.begin(), o.end(), [&g](std::size_t a, std::size_t b) { return g[a] < g[b]; });
  for (std::size_t q : o) {
    tv.a.push_back(vstr(ty));
    gv.push_back(g[q]);
    rv.push_back(static_cast<double>(rows[q] + 1));
    nv.push_back(size[sat<std::size_t>(g[q] - 1)]);
    all.push_back(rows[q]);
  }
}

bool ssdup(Ctx &c, Val &out) {
  std::vector<Dcol> cs;
  std::size_t n = 0;
  CK(dframe(c, c["data"], cs, n, "`data` must be a data frame"));
  std::vector<std::string> same, diff;
  if (!fatcols(c, "same", same)) return ckstop(c, "`same` must be column names");
  const bool hd = c.has("diff");
  if (hd && !fatcols(c, "diff", diff)) return ckstop(c, "`diff` must be column names, or NULL");
  for (const std::string &a : same) {
    for (const std::string &b : diff) {
      if (a == b) return ckstop(c, "a column cannot be in both `same` and `diff`");
    }
  }
  std::vector<std::string> both = same;
  both.insert(both.end(), diff.begin(), diff.end());
  std::vector<std::size_t> pa, ps, pd;
  if (n > 0) {
    std::string miss;
    std::vector<std::string> seen;
    for (const std::string &s : both) {
      bool f = false;
      for (const Dcol &k : cs) f = f || k.nm == s;
      if (!f && std::find(seen.begin(), seen.end(), s) == seen.end()) {
        miss += (miss.empty() ? "" : ", ") + s;
        seen.push_back(s);
      }
    }
    if (!miss.empty()) return ckstop(c, "no such column(s): %s", miss.c_str());
    for (const std::string &s : both) {
      int m = 0;
      std::size_t at = 0;
      for (std::size_t j = 0; j < cs.size(); ++j) {
        if (cs[j].nm == s && !m++) at = j;
      }
      if (m > 1) {
        return ckstop(c, "`data` has two columns named %s: give the columns by position, or rename one", s.c_str());
      }
      pa.push_back(at);
    }
    ps.assign(pa.begin(), pa.begin() + static_cast<std::ptrdiff_t>(same.size()));
    pd.assign(pa.begin() + static_cast<std::ptrdiff_t>(same.size()), pa.end());
  }
  std::vector<std::string> ka(n), ks(n), kd(n);
  for (std::size_t i = 0; i < n; ++i) {
    ka[i] = fatkey(cs, pa, i);
    ks[i] = fatkey(cs, ps, i);
    kd[i] = fatkey(cs, pd, i);
  }
  Val tv = varr();
  std::vector<double> gv, rv, nv;
  std::vector<std::size_t> all;
  fatgrp(ka, fatdups(ka), "sss", tv, gv, rv, nv, all);
  if (hd) {
    std::vector<std::size_t> b = fatdups(ks), keep;
    std::unordered_map<std::string, std::vector<std::string>> dv;
    for (std::size_t i : b) {
      std::vector<std::string> &u = dv[ks[i]];
      if (std::find(u.begin(), u.end(), kd[i]) == u.end()) u.push_back(kd[i]);
    }
    for (std::size_t i : b) {
      if (dv[ks[i]].size() > 1) keep.push_back(i);
    }
    fatgrp(ks, keep, "ssd", tv, gv, rv, nv, all);
  }
  std::vector<char> every(cs.size(), 1);
  const Val d = subframe(cs, all, every);
  out = vobj();
  put(out, "type", tv);
  put(out, "grp", vnums(gv));
  put(out, "row", vnums(rv));
  put(out, "n", vnums(nv));
  for (std::size_t j = 0; j < d.k.size(); ++j) put(out, d.k[j].c_str(), d.a[j]);
  return true;
}

}  // namespace vr
