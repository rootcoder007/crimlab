// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
    std::sort(v.begin(), v.end(), std::greater<double>());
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

}  // namespace vr
