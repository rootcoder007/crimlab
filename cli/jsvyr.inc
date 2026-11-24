// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// svyrep() (R/svyrep.R), svyglr() (R/svyglr.R), svystd() (R/svystd.R) and
// panatt() (R/panatt.R) for clab_jrun(): the R code in C++, with its
// checks in its words. A data frame is an object of columns; a factor has
// no levels in JSON, so labels are always sorted byte by byte (R sorts the
// levels of a text column in its locale). The warning of svyglr() for a
// fit that did not converge is the result's "warnings".
// Included after jpnl.inc (Ptab, pnldf), jsar.inc (ckstop, cknum, ckarg),
// jdsc.inc (flagj), jxpr.inc (xopen) and jx.inc (Frame, na).

namespace vr {

// Labels, one per row; a null is missing.
struct Srl {
  std::vector<std::string> s;
  std::vector<char> na;
  bool has = false;
};

// .srlab(): labels, one per value of y (none missing unless na).
inline bool srlab(Ctx &c, const char *nm, std::size_t n, bool na, Srl &L) {
  L = Srl();
  const Val &o = c[nm];
  if (o.t == Val::NUL) return true;
  L.has = true;
  bool ok = o.t != Val::OBJ && vlen(o) == n;
  for (std::size_t i = 0; ok && i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    std::string t;
    if (e.t == Val::NUL) {
      ok = na;
    } else {
      ok = lab(e, t);
    }
    L.s.push_back(t);
    L.na.push_back(e.t == Val::NUL);
  }
  if (!ok) {
    return ckstop(c, "`%s` must be labels, one per value of `y`%s", nm, na ? "" : ", with no missing values");
  }
  return true;
}

// A numeric vector whose nulls are missing (NaN); false when it is not one.
inline bool srnumv(const Val &o, std::vector<double> &v) {
  Dv d;
  if (readd(o, d) != NUM || d.n() < 1) return false;
  v = d.v;
  return true;
}

// .srkeep() for one column: the rows that are bad leave keep, or the refusal.
inline bool srkeep(Ctx &c, const char *nm, const std::vector<char> &bad, bool narm, std::vector<char> &keep) {
  bool any = false;
  for (std::size_t i = 0; i < bad.size(); ++i) {
    any = any || bad[i];
    if (bad[i]) keep[i] = 0;
  }
  if (any && !narm) return ckstop(c, "`%s` has missing or infinite values: `narm = TRUE` drops their rows", nm);
  return true;
}

inline std::vector<char> srbad(const std::vector<double> &v) {
  std::vector<char> b(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) b[i] = !std::isfinite(v[i]);
  return b;
}

inline bool srany(const std::vector<char> &k) {
  for (char e : k) {
    if (e) return true;
  }
  return false;
}

// .srdf(): df, one number from 1, when given.
inline bool srdf(Ctx &c, bool &has, double &df) {
  has = c.has("df");
  df = NA;
  if (!has) return true;
  Nv d;
  CK(cknum(c, c["df"], "df", d, true, 1.0));
  df = d[0];
  return true;
}

// The sorted distinct labels of the rows kept, and the code of each row
// (-1 outside keep).
inline void srlev(const std::vector<std::string> &s, const std::vector<char> &keep, std::vector<std::string> &lev,
                  std::vector<int> &code) {
  lev.clear();
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (keep[i]) lev.push_back(s[i]);
  }
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  code.assign(s.size(), -1);
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (keep[i]) code[i] = sat<int>(std::lower_bound(lev.begin(), lev.end(), s[i]) - lev.begin());
  }
}

// .srpsu(): the first-stage units of the design (strata, psu): pi, the
// unit of each row in order of appearance; h, the stratum of each unit;
// st, the stratum of each row; nh, the units of each stratum.
struct Srp {
  std::vector<int> pi, h, st;
  std::vector<double> nh, fac;
  double df = 0;
  bool adj = false;
};

inline bool srpsu(Ctx &c, std::size_t n, Srp &u, bool fail = true) {
  Srl st, ps;
  CK(srlab(c, "strata", n, false, st));
  CK(srlab(c, "psu", n, false, ps));
  u = Srp();
  std::map<std::string, int> sm, pm;
  u.pi.resize(n);
  u.st.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::string sk = st.has ? st.s[i] : "1";
    const std::string pk = std::to_string(sk.size()) + ":" + sk + (ps.has ? ps.s[i] : std::to_string(i));
    const auto pf = pm.find(pk);
    if (pf != pm.end()) {
      u.pi[i] = pf->second;
      u.st[i] = u.h[sat<std::size_t>(pf->second)];
      continue;
    }
    auto sf = sm.find(sk);
    if (sf == sm.end()) {
      sf = sm.emplace(sk, sat<int>(sm.size())).first;
      u.nh.push_back(0.0);
    }
    const int k = sat<int>(u.h.size());
    pm.emplace(pk, k);
    u.h.push_back(sf->second);
    u.nh[sat<std::size_t>(sf->second)] += 1.0;
    u.pi[i] = k;
    u.st[i] = sf->second;
  }
  for (double v : u.nh) {
    if (v < 2 && fail) return ckstop(c, "a stratum has one first-stage unit: its variance cannot be estimated");
  }
  return true;
}

// The replicate design of .srdes(): W, the replicate weights (rows by
// replicates, column-major), the type and its factors.
struct Srd {
  std::vector<double> W;
  std::size_t n = 0, R = 0;
  int type = 0, ctr = 0;
  double mean = 1, fay = 0, scale = 1, dfd = 0;
  bool hasdfd = false;
  std::vector<double> rs;
};

inline const std::vector<std::string> &srtypes() {
  static const std::vector<std::string> t = {"boot", "brr", "fay", "jk1", "jkn", "other"};
  return t;
}

// .srrep(): the replicate weights, a matrix (an array of rows) or a data
// frame (an object of columns).
inline bool srrep(Ctx &c, const Val &r, std::size_t n, Srd &o) {
  bool ok = true;
  std::size_t nr = 0, nc = 0;
  std::vector<double> W;
  if (r.t == Val::OBJ) {
    nc = r.a.size();
    for (std::size_t j = 0; ok && j < nc; ++j) {
      std::vector<double> v;
      ok = srnumv(r.a[j], v);
      if (j == 0) nr = v.size();
      ok = ok && v.size() == nr;
      W.insert(W.end(), v.begin(), v.end());
    }
    ok = ok && nc > 0;
  } else if (r.t == Val::ARR && !r.a.empty() && r.a[0].t == Val::ARR) {
    nr = r.a.size();
    nc = r.a[0].a.size();
    W.assign(nr * nc, 0.0);
    for (std::size_t i = 0; ok && i < nr; ++i) {
      std::vector<double> v;
      ok = srnumv(r.a[i], v) && v.size() == nc;
      for (std::size_t j = 0; ok && j < nc; ++j) W[j * nr + i] = v[j];
    }
  } else {
    ok = false;
  }
  if (!ok) {
    return ckstop(c, "`rep` must be a numeric matrix or data frame of replicate weights, one column per replicate");
  }
  if (nr != n) return ckstop(c, "`rep` has %d rows and `w` %d weights", sat<int>(nr), sat<int>(n));
  if (nc < 2) return ckstop(c, "`rep` must hold two replicates or more");
  for (std::size_t j = 0; j < nc; ++j) {
    bool zero = true;
    for (std::size_t i = 0; i < nr; ++i) {
      if (!std::isfinite(W[j * nr + i])) return ckstop(c, "`rep` must be finite, with no missing values");
      zero = zero && W[j * nr + i] == 0;
    }
    if (zero) return ckstop(c, "replicate %d of `rep` is 0 throughout", sat<int>(j + 1));
  }
  o.W = W;
  o.n = n;
  o.R = nc;
  return true;
}

// .srkey(): rep as it is without id, or the rows of the data frame rep
// matched to the identifiers id by its column key (the first by default),
// that column left out: into out.
inline bool srkey(Ctx &c, std::size_t n, Val &out) {
  const Val &r = c["rep"];
  if (!c.has("id")) {
    if (c.has("key")) return ckstop(c, "`key` names a column matched by `id`");
    out = r;
    return true;
  }
  const Val &io = c["id"];
  std::vector<std::string> id;
  bool ok = io.t != Val::OBJ && vlen(io) == n && alabs(io, id);
  std::map<std::string, std::size_t> seen;
  for (std::size_t i = 0; ok && i < id.size(); ++i) ok = seen.emplace(id[i], i).second;
  if (!ok) return ckstop(c, "`id` must be one identifier per value of `y`, none missing or repeated");
  if (r.t != Val::OBJ || r.a.size() < 2) {
    return ckstop(c, "with `id`, `rep` must be a data frame with a column of identifiers");
  }
  std::size_t kc = 0;
  if (c.has("key")) {
    const Val &ko = c["key"];
    const Val *e = ko.t == Val::ARR && ko.a.size() == 1 ? &ko.a[0] : &ko;
    const auto f = e->t == Val::STR ? std::find(r.k.begin(), r.k.end(), e->s) : r.k.end();
    if (f == r.k.end()) return ckstop(c, "`key` must name the identifier column of `rep`");
    kc = sat<std::size_t>(f - r.k.begin());
  }
  std::vector<std::string> k;
  std::map<std::string, std::size_t> at;
  ok = alabs(r.a[kc], k);
  for (std::size_t i = 0; ok && i < k.size(); ++i) ok = at.emplace(k[i], i).second;
  if (!ok) {
    return ckstop(c, "the identifiers of `rep` (column %s) must not be missing or repeated", r.k[kc].c_str());
  }
  std::vector<std::size_t> m(n);
  std::string miss;
  int nm = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto f = at.find(id[i]);
    if (f == at.end()) {
      if (nm < 5) miss += (nm ? ", " : "") + id[i];
      ++nm;
    } else {
      m[i] = f->second;
    }
  }
  if (nm) return ckstop(c, "%d of the identifiers `id` have no row in `rep`: %s", nm, miss.c_str());
  out = vobj();
  for (std::size_t j = 0; j < r.a.size(); ++j) {
    if (j == kc) continue;
    Val col = varr();
    const Val &src = r.a[j];
    for (std::size_t i = 0; i < n; ++i) {
      if (src.t == Val::ARR && m[i] < src.a.size()) col.a.push_back(src.a[m[i]]);
      else if (src.t != Val::ARR && m[i] == 0) col.a.push_back(src);
      else col.a.push_back(Val());
    }
    put(out, r.k[j].c_str(), col);
  }
  return true;
}

// .srdes(): the replicate design from rep or, without it, the stratified
// jackknife of strata and psu on the weights w.
inline bool srdes(Ctx &c, const std::vector<double> &w, Srd &o) {
  o = Srd();
  CK(ckarg(c, "type", srtypes(), o.type));
  CK(ckarg(c, "ctr", {"est", "mean"}, o.ctr));
  Nv d;
  CK(cknumd(c, "mean", 1.0, d, 1.0));
  o.mean = d[0];
  CK(cknumd(c, "fay", 0.0, d, 0.0));
  o.fay = d[0];
  if (o.fay >= 1) return ckstop(c, "`fay` must be below 1");
  const std::size_t n = w.size();
  if (!c.has("rep")) {
    if (!c.has("strata") && !c.has("psu")) {
      return ckstop(c, "give `rep`, the replicate weights, or `strata` or `psu`, from which the jackknife is built");
    }
    Srp u;
    CK(srpsu(c, n, u));
    const std::size_t R = u.h.size();
    o.n = n;
    o.R = R;
    o.W.assign(n * R, 0.0);
    o.rs.resize(R);
    for (std::size_t r = 0; r < R; ++r) {
      const double nh = u.nh[sat<std::size_t>(u.h[r])];
      for (std::size_t i = 0; i < n; ++i) {
        double f = u.st[i] == u.h[r] ? nh / (nh - 1) : 1.0;
        if (u.pi[i] == sat<int>(r)) f = 0.0;
        o.W[r * n + i] = w[i] * f;
      }
      o.rs[r] = (nh - 1) / nh;
    }
    o.type = 4;
    o.mean = 1;
    o.fay = 0;
    o.scale = 1;
    o.hasdfd = true;
    o.dfd = static_cast<double>(R) - static_cast<double>(u.nh.size());
    return true;
  }
  Val rv;
  CK(srkey(c, n, rv));
  CK(srrep(c, rv, n, o));
  const bool own = o.type >= 4, hs = c.has("scale"), hr = c.has("rscales");
  if (!own && (hs || hr)) {
    return ckstop(c, "`scale` and `rscales` belong to `type = \"other\"` (`rscales` to \"jkn\" too)");
  }
  if (o.type == 5) {
    CK(cknum(c, c["scale"], "scale", d, true, -HUGE_VAL, HUGE_VAL, true));
    o.scale = d[0];
  }
  if (o.type == 4 && (!hr || hs)) return ckstop(c, "`type = \"jkn\"` needs `rscales`, and no `scale`");
  o.rs.assign(o.R, 1.0);
  if (hr) {
    CK(cknum(c, c["rscales"], "rscales", d, false, 0.0));
    if (d.n() != o.R) return ckstop(c, "`rscales` must have one factor per replicate, %d", sat<int>(o.R));
    o.rs = d.v;
  }
  return true;
}

// Whether the replicate machinery is asked for: rep given, or type "jkn"
// without it (svyglr() and svystd()).
inline bool srwant(Ctx &c) {
  if (c.has("rep")) return true;
  const Val &t = c["type"];
  const Val *e = t.t == Val::ARR && t.a.size() == 1 ? &t.a[0] : &t;
  return e->t == Val::STR && e->s == "jkn";
}

// .srq(): the weighted quantile q of the rows idx.
inline double srq(const std::vector<std::size_t> &idx, const double *y, const double *w, double q) {
  std::vector<std::pair<double, double>> v;
  for (std::size_t i : idx) {
    if (w[i] > 0) v.emplace_back(y[i], w[i]);
  }
  if (v.empty()) return NA;
  std::stable_sort(v.begin(), v.end(),
                   [](const std::pair<double, double> &a, const std::pair<double, double> &b) { return a.first < b.first; });
  std::vector<double> cw(v.size());
  long double s = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    s += v[i].second;
    cw[i] = static_cast<double>(s);
  }
  const double tot = cw.back();
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (cw[i] >= q * tot - 1e-12 * tot) return v[i].first;
  }
  return v.back().first;
}

// .srth(): the statistic sk (mean, total, prop, ratio, quantile) of the
// rows idx with the weights w; NA where it is undefined.
inline double srth(int sk, const std::vector<std::size_t> &idx, const double *y, const double *x, const double *w,
                   double q) {
  if (sk == 4) return srq(idx, y, w, q);
  double sw = 0, swy = 0, swx = 0;
  for (std::size_t i : idx) {
    sw += w[i];
    swy += w[i] * y[i];
    if (sk == 3) swx += w[i] * x[i];
  }
  const double t = sk == 1 ? swy : sk == 3 ? swy / swx : swy / sw;
  return std::isfinite(t) ? t : NA;
}

// .srfac(): the factor c of the replicate variance at r replicates.
inline double srfac(const Srd &o, double dr) {
  switch (o.type) {
    case 0: return o.mean / dr;
    case 1: return 1 / dr;
    case 2: return 1 / (dr * (1 - o.fay) * (1 - o.fay));
    case 3: return (dr - 1) / dr;
    case 4: return 1.0;
    default: return o.scale;
  }
}

// .srvar(): the replicate variance of the k estimates th0 from th
// (replicates by estimates, row-major; rows with a missing value are left
// out): v (k by k, NA below two replicates) and r, the replicates used.
inline void srvar(const std::vector<double> &th, std::size_t k, const std::vector<double> &th0, const Srd &o,
                  std::vector<double> &v, int &r) {
  const std::size_t R = o.R;
  std::vector<char> ok(R, 1);
  r = 0;
  for (std::size_t i = 0; i < R; ++i) {
    for (std::size_t j = 0; j < k; ++j) {
      if (std::isnan(th[i * k + j])) ok[i] = 0;
    }
    r += ok[i] ? 1 : 0;
  }
  v.assign(k * k, NA);
  if (r < 2) return;
  const double dr = r, c0 = srfac(o, dr);
  std::vector<double> ce = th0;
  if (o.ctr == 1) {
    for (std::size_t j = 0; j < k; ++j) {
      double s = 0;
      for (std::size_t i = 0; i < R; ++i) s += ok[i] ? th[i * k + j] : 0.0;
      ce[j] = s / dr;
    }
  }
  for (std::size_t a = 0; a < k; ++a) {
    for (std::size_t b = a; b < k; ++b) {
      double s = 0;
      for (std::size_t i = 0; i < R; ++i) {
        if (ok[i]) s += o.rs[i] * (th[i * k + a] - ce[a]) * (th[i * k + b] - ce[b]);
      }
      v[a * k + b] = v[b * k + a] = c0 * s;
    }
  }
}

// .srref(): the position (from 0) of the reference among lev.
inline bool srref(Ctx &c, const std::vector<std::string> &lev, const char *what, std::size_t &r0) {
  r0 = 0;
  const Val &r = c["ref"];
  if (r.t == Val::NUL) return true;
  const Val *e = r.t == Val::ARR && r.a.size() == 1 ? &r.a[0] : &r;
  std::string s;
  if (lab(*e, s)) {
    const auto f = std::find(lev.begin(), lev.end(), s);
    if (f != lev.end()) {
      r0 = sat<std::size_t>(f - lev.begin());
      return true;
    }
    if (e->t == Val::NUM && e->n == std::floor(e->n) && e->n >= 1 && e->n <= static_cast<double>(lev.size())) {
      r0 = sat<std::size_t>(e->n) - 1;
      return true;
    }
  }
  return ckstop(c, "`ref` must be one %s, by its label or its position", what);
}

inline double srqt(double p, double df) { return std::isnan(df) ? NA : clab_qt(p, df, 1); }
inline double srpt2(double t, double df) {
  return std::isnan(df) || std::isnan(t) ? NA : 2 * clab_pt(-std::fabs(t), df, 1);
}
// .ncvcv(): the coefficient of variation in percent, NA at 0.
inline double srcv(double e, double se) { return e == 0 || std::isnan(se) ? NA : 100 * se / std::fabs(e); }
// A value of R that may be NA or NaN, as NA.
inline double srn(double x) { return std::isnan(x) ? NA : x; }

// The degrees of freedom: those given, the design's, or the replicates
// used less 1.
inline double srdfs(bool hdf, double dfu, const Srd &o, int r) {
  if (hdf) return dfu;
  if (o.hasdfd) return o.dfd;
  return r > 1 ? r - 1.0 : NA;
}

// One replicate variance of a scalar: its standard error and the
// replicates used.
inline double srse1(const std::vector<double> &t, double t0, const Srd &o, int &r) {
  std::vector<double> v;
  srvar(t, 1, {t0}, o, v, r);
  return std::isnan(v[0]) ? NA : std::sqrt(v[0]);
}

bool svyrep(Ctx &c, Val &out) {
  static const std::vector<std::string> so = {"mean", "total", "prop", "ratio", "quantile"};
  int sk = 0, ci = 0;
  CK(ckarg(c, "stat", so, sk));
  CK(ckarg(c, "ci", {"t", "logit"}, ci));
  if (ci == 1 && sk != 2) return ckstop(c, "`ci = \"logit\"` is the interval of `stat = \"prop\"`");
  double lv = 0, q = 0, dfu = NA;
  CK(ax::xopen(c, "level", 0.95, lv));
  CK(ax::xopen(c, "q", 0.5, q));
  bool hdf = false, narm = false;
  CK(srdf(c, hdf, dfu));
  // .svythr(): cvlo, cvhi, nmin, dmin
  static const char *const tn[] = {"cvlo", "cvhi", "nmin", "dmin"};
  double th[4] = {16.6, 33.3, 10, 50};
  for (int i = 0; i < 4; ++i) {
    if (c.has(tn[i])) {
      Dv d;
      th[i] = readd(c[tn[i]], d) == NUM && d.n() == 1 ? d[0] : NaN;
    }
    if (!(std::isfinite(th[i]) && th[i] >= 0)) return ckstop(c, "`%s` must be one number from 0", tn[i]);
  }
  if (th[0] > th[1]) return ckstop(c, "`cvlo` must not be above `cvhi`");
  CK(flagj(c, "narm", false, narm));
  std::vector<double> y, x;
  if (!srnumv(c["y"], y)) return ckstop(c, "`y` must be a numeric vector with one value at least");
  const std::size_t n = y.size();
  Nv wv;
  CK(cknum(c, c["w"], "w", wv, false, 0.0));
  if (wv.n() != n) return ckstop(c, "`w` must have one weight per value of `y`");
  const bool hden = c.has("den");
  if ((sk == 3) != hden) {
    return ckstop(c, "%s", hden ? "`den` is the denominator of `stat = \"ratio\"`" : "`stat = \"ratio\"` needs `den`");
  }
  if (hden && (!srnumv(c["den"], x) || x.size() != n)) {
    return ckstop(c, "`den` must be numeric, one value per value of `y`");
  }
  Srl g;
  CK(srlab(c, "by", n, true, g));
  std::vector<char> keep(n, 1);
  CK(srkeep(c, "y", srbad(y), narm, keep));
  if (hden) CK(srkeep(c, "den", srbad(x), narm, keep));
  if (g.has) CK(srkeep(c, "by", g.na, narm, keep));
  if (!srany(keep)) return ckstop(c, "no complete row is left");
  for (std::size_t i = 0; i < n; ++i) {
    if (sk == 2 && keep[i] && y[i] != 0 && y[i] != 1) return ckstop(c, "`stat = \"prop\"` needs `y` of 0 and 1");
  }
  if (!hden) x.assign(n, 1.0);
  if (!g.has) g.s.assign(n, "all");
  Srd o;
  CK(srdes(c, wv.v, o));
  const std::size_t R = o.R;
  if (sk == 4) {
    for (double v : o.W) {
      if (v < 0) return ckstop(c, "`stat = \"quantile\"` needs replicate weights from 0");
    }
  }
  std::vector<std::string> lev;
  std::vector<int> code;
  srlev(g.s, keep, lev, code);
  std::size_t r0 = 0;
  CK(srref(c, lev, "domain", r0));
  const std::size_t nd = lev.size();
  const bool frac = sk == 2 || sk == 3;
  std::vector<double> th0(nd), se(nd), cn(nd, 0.0), cd(nd, 0.0), dfv(nd), TH(R * nd);
  std::vector<int> nr(nd);
  std::vector<std::vector<std::size_t>> idx(nd);
  for (std::size_t i = 0; i < n; ++i) {
    if (code[i] >= 0) idx[sat<std::size_t>(code[i])].push_back(i);
  }
  for (std::size_t k = 0; k < nd; ++k) {
    th0[k] = srth(sk, idx[k], y.data(), x.data(), wv.v.data(), q);
    if (std::isnan(th0[k])) {
      const std::string who = g.has ? "domain " + lev[k] : "the sample";
      return ckstop(c, "%s has no %s: its estimate is undefined", who.c_str(), sk == 3 ? "denominator" : "weight");
    }
  }
  for (std::size_t k = 0; k < nd; ++k) {
    std::vector<double> t(R);
    for (std::size_t r = 0; r < R; ++r) {
      t[r] = srth(sk, idx[k], y.data(), x.data(), o.W.data() + r * n, q);
      TH[r * nd + k] = t[r];
    }
    se[k] = srse1(t, th0[k], o, nr[k]);
    for (std::size_t i : idx[k]) {
      cn[k] += !frac || y[i] != 0 ? 1.0 : 0.0;
      cd[k] += x[i] != 0 ? 1.0 : 0.0;
    }
    if (!frac) cd[k] = NA;
    dfv[k] = srdfs(hdf, dfu, o, nr[k]);
  }
  const double a = 1 - lv;
  std::vector<double> lo(nd), hi(nd), cv(nd), nrv(nd);
  Val ql = varr();
  for (std::size_t k = 0; k < nd; ++k) {
    const double tq = srqt(1 - a / 2, dfv[k]), e = th0[k], s = se[k];
    if (ci == 1) {
      if (!std::isnan(s) && s == 0) {
        lo[k] = hi[k] = e;
      } else if (e > 0 && e < 1 && !std::isnan(s) && !std::isnan(tq)) {
        const double l = std::log(e / (1 - e)), h = tq * s / (e * (1 - e));
        lo[k] = 1 / (1 + std::exp(-(l - h)));
        hi[k] = 1 / (1 + std::exp(-(l + h)));
      } else {
        lo[k] = hi[k] = NA;
      }
    } else {
      lo[k] = srn(e - tq * s);
      hi[k] = srn(e + tq * s);
    }
    cv[k] = srcv(e, s);
    nrv[k] = nr[k];
    // svyqual()
    const bool few = cn[k] < th[2] || (frac && cd[k] < th[3]);
    if (few || (!std::isnan(cv[k]) && cv[k] > th[1])) ql.a.push_back(vstr("unacceptable"));
    else if (std::isnan(cv[k])) ql.a.push_back(Val());
    else ql.a.push_back(vstr(cv[k] <= th[0] ? "acceptable" : "marginal"));
  }
  Frame est;
  est.str("dom", lev);
  est.num("est", th0);
  est.num("se", se);
  est.num("lo", lo);
  est.num("hi", hi);
  est.num("cv", cv);
  est.num("n", cn);
  est.num("d", cd);
  est.num("df", dfv);
  est.num("nrep", nrv);
  est.add("qual", ql);
  Val cmp;
  if (nd > 1) {
    std::vector<std::string> kd;
    std::vector<double> kf, ks, kt, kp, kr, kl, kh;
    for (std::size_t k = 0; k < nd; ++k) {
      if (k == r0) continue;
      std::vector<double> t(R), u(R);
      for (std::size_t r = 0; r < R; ++r) {
        const double p = TH[r * nd + k], b = TH[r * nd + r0];
        const bool na = std::isnan(p) || std::isnan(b);
        t[r] = na ? NA : p - b;
        u[r] = na || !std::isfinite(p / b) ? NA : p / b;
      }
      int rd = 0, rr = 0;
      const double df0 = th0[k] - th0[r0], rt = std::isfinite(th0[k] / th0[r0]) ? th0[k] / th0[r0] : NA;
      const double s = srse1(t, df0, o, rd), sr = srse1(u, rt, o, rr);
      const double tq = srqt(0.5 + lv / 2, srdfs(hdf, dfu, o, rr));
      const double h = !std::isnan(rt) && rt > 0 ? srn(tq * sr / rt) : NA;
      kd.push_back(lev[k]);
      kf.push_back(df0);
      ks.push_back(s);
      kt.push_back(srn(df0 / s));
      kp.push_back(srpt2(df0 / s, srdfs(hdf, dfu, o, rd)));
      kr.push_back(rt);
      kl.push_back(srn(rt * std::exp(-h)));
      kh.push_back(srn(rt * std::exp(h)));
    }
    Frame k;
    k.str("dom", kd);
    k.num("diff", kf);
    k.num("se", ks);
    k.num("stat", kt);
    k.num("p", kp);
    k.num("ratio", kr);
    k.num("rlo", kl);
    k.num("rhi", kh);
    cmp = k.o;
  }
  Frame des;
  des.str("type", {srtypes()[sat<std::size_t>(o.type)]});
  const double rd = static_cast<double>(R), fc = srfac(o, rd);
  des.num("nrep", &rd, 1);
  des.str("ctr", {o.ctr == 1 ? "mean" : "est"});
  des.num("mean", &o.mean, 1);
  des.num("fay", &o.fay, 1);
  des.num("scale", &fc, 1);
  std::size_t nk = 0;
  for (char k : keep) nk += k ? 1 : 0;
  out = vobj();
  put(out, "est", est.o);
  put(out, "cmp", cmp);
  put(out, "des", des.o);
  put(out, "stat", vstr(so[sat<std::size_t>(sk)]));
  put(out, "level", vnum(lv));
  put(out, "nna", vnum(static_cast<double>(n - nk)));
  put(out, "note", o.type == 0 && o.mean == 1
                       ? vstr("`mean = 1`: the replicates were read as an ordinary bootstrap; mean bootstrap "
                              "weights, each the mean of C samples, need `mean = C`, or the standard errors are "
                              "too small by sqrt(C)")
                       : varr());
  return true;
}

// The inverse of the positive definite p by p matrix A (.srchol(),
// .srinv()): false when A is not positive definite to a relative 1e-10
// of its diagonal.
inline bool srinv(const std::vector<double> &A, std::size_t p, std::vector<double> &Ai) {
  std::vector<double> L(p * p, 0.0), Li(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    double s = A[j * p + j];
    for (std::size_t k = 0; k < j; ++k) s -= L[j * p + k] * L[j * p + k];
    if (!std::isfinite(s) || s <= 1e-10 * std::fabs(A[j * p + j])) return false;
    L[j * p + j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      double t = A[i * p + j];
      for (std::size_t k = 0; k < j; ++k) t -= L[i * p + k] * L[j * p + k];
      L[i * p + j] = t / L[j * p + j];
    }
  }
  for (std::size_t cc = 0; cc < p; ++cc) {
    for (std::size_t i = cc; i < p; ++i) {
      double t = i == cc ? 1.0 : 0.0;
      for (std::size_t k = cc; k < i; ++k) t -= L[i * p + k] * Li[k * p + cc];
      Li[i * p + cc] = t / L[i * p + i];
    }
  }
  Ai.assign(p * p, 0.0);
  for (std::size_t a = 0; a < p; ++a) {
    for (std::size_t b = 0; b < p; ++b) {
      double s = 0;
      for (std::size_t i = std::max(a, b); i < p; ++i) s += Li[i * p + a] * Li[i * p + b];
      Ai[a * p + b] = s;
    }
  }
  return true;
}

// The fit of .srfit(): fam 0 gaussian, 1 binomial, 2 poisson; X is n by p,
// row-major.
struct Srf {
  std::vector<double> b, Ai, mu;
  bool conv = false, hasAi = false;
  int it = 0;
};

inline void srmu(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &b,
                 const double *off, int fam, std::vector<double> &eta, std::vector<double> &mu, std::vector<double> &v) {
  eta.assign(n, 0.0);
  mu.resize(n);
  v.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    double e = 0;
    for (std::size_t j = 0; j < p; ++j) e += X[i * p + j] * b[j];
    e += off[i];
    eta[i] = e;
    if (fam == 0) {
      mu[i] = e;
      v[i] = 1.0;
    } else if (fam == 1) {
      mu[i] = 1 / (1 + std::exp(-e));
      v[i] = mu[i] * (1 - mu[i]);
    } else {
      mu[i] = v[i] = std::exp(e);
    }
  }
}

inline double srll(const double *y, const std::vector<double> &eta, const double *w, int fam) {
  double s = 0;
  for (std::size_t i = 0; i < eta.size(); ++i) {
    const double e = eta[i];
    if (fam == 0) s += w[i] * (y[i] - e) * (y[i] - e);
    else if (fam == 1) s += w[i] * (y[i] * e - (e > 0 ? e + std::log1p(std::exp(-e)) : std::log1p(std::exp(e))));
    else s += w[i] * (y[i] * e - std::exp(e));
  }
  return fam == 0 ? -s / 2 : s;
}

// X' diag(d) X and its inverse.
inline bool srxtx(const std::vector<double> &X, std::size_t n, std::size_t p, const double *w,
                  const std::vector<double> &v, std::vector<double> &Ai) {
  std::vector<double> A(p * p, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double d = w[i] * v[i];
    for (std::size_t a = 0; a < p; ++a) {
      const double xa = X[i * p + a] * d;
      for (std::size_t b = a; b < p; ++b) A[a * p + b] += xa * X[i * p + b];
    }
  }
  for (std::size_t a = 0; a < p; ++a) {
    for (std::size_t b = 0; b < a; ++b) A[a * p + b] = A[b * p + a];
  }
  return srinv(A, p, Ai);
}

inline void srfit(const std::vector<double> &X, std::size_t n, std::size_t p, const double *y, const double *w,
                  const double *off, int fam, double tol, int maxit, const std::vector<double> *b0, Srf &f) {
  f = Srf();
  std::vector<double> b(p, 0.0), eta, mu, v;
  if (b0 != nullptr) {
    b = *b0;
  } else if (fam == 2) {
    double sy = 0, se = 0;
    for (std::size_t i = 0; i < n; ++i) {
      sy += w[i] * y[i];
      se += w[i] * std::exp(off[i]);
    }
    const double r = sy / se;
    if (std::isfinite(r) && r > 0) b[0] = std::log(r);
  }
  srmu(X, n, p, b, off, fam, eta, mu, v);
  double l0 = srll(y, eta, w, fam);
  bool conv = false, has = false;
  int it = 0;
  std::vector<double> Ai;
  while (it < maxit && !conv) {
    ++it;
    srmu(X, n, p, b, off, fam, eta, mu, v);
    has = srxtx(X, n, p, w, v, Ai);
    if (!has) break;
    std::vector<double> g(p, 0.0), s(p, 0.0), bn(p);
    for (std::size_t i = 0; i < n; ++i) {
      const double r = w[i] * (y[i] - mu[i]);
      for (std::size_t j = 0; j < p; ++j) g[j] += X[i * p + j] * r;
    }
    for (std::size_t a = 0; a < p; ++a) {
      for (std::size_t j = 0; j < p; ++j) s[a] += Ai[a * p + j] * g[j];
    }
    double ln = 0;
    for (;;) {
      double ms = 0;
      for (std::size_t j = 0; j < p; ++j) {
        bn[j] = b[j] + s[j];
        ms = std::max(ms, std::fabs(s[j]));
      }
      std::vector<double> e2, m2, v2;
      srmu(X, n, p, bn, off, fam, e2, m2, v2);
      ln = srll(y, e2, w, fam);
      // a step that is NaN ends the halving too (R: max() is then NA and the
      // condition fails, which stops the fit; here the fit ends unconverged)
      if ((std::isfinite(ln) && ln >= l0 - 1e-10 * (std::fabs(l0) + 1)) || !(ms >= 1e-14)) break;
      for (double &e : s) e /= 2;
    }
    double md = 0, mb = 0;
    for (std::size_t j = 0; j < p; ++j) {
      md = std::max(md, std::fabs(bn[j] - b[j]));
      mb = std::max(mb, std::fabs(bn[j]));
    }
    conv = std::isfinite(ln) && md <= tol * (1 + mb);
    b = bn;
    l0 = ln;
  }
  srmu(X, n, p, b, off, fam, eta, mu, v);
  if (has) has = srxtx(X, n, p, w, v, Ai);
  f.b = b;
  f.mu = mu;
  f.Ai = Ai;
  f.hasAi = has;
  f.conv = conv && has;
  f.it = it;
}

// The columns of a data frame of predictors: names, values, and whether
// each is a factor (text or logical) or numbers.
struct Srcols {
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> col;
  std::vector<char> fac;
};

inline void srfacs(Srcols &x) {
  x.fac.assign(x.col.size(), 0);
  for (std::size_t j = 0; j < x.col.size(); ++j) {
    for (const Val &e : x.col[j]) {
      double t = 0;
      if (e.t == Val::BOOL || (e.t == Val::STR && !snum(e, t))) x.fac[j] = 1;
    }
  }
}

// The value of a numeric cell (NaN when missing).
inline double srcell(const Val &e) {
  double t = 0;
  if (e.t == Val::NUM) return e.n;
  return snum(e, t) ? t : NaN;
}

// x of svyglr(): a data frame (an object of columns) or a numeric matrix
// (an array of rows; columns V1, V2, ...), n rows.
inline bool srxcols(const Val &o, std::size_t n, Srcols &x) {
  x = Srcols();
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      const Val &e = o.a[j];
      std::vector<Val> v;
      if (e.t == Val::ARR) v = e.a;
      else if (e.t == Val::OBJ) return false;
      else v.push_back(e);
      if (v.size() != n) return false;
      for (const Val &z : v) {
        if (z.t == Val::ARR || z.t == Val::OBJ) return false;
      }
      x.nm.push_back(o.k[j]);
      x.col.push_back(v);
    }
  } else if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    if (o.a.size() != n) return false;
    const std::size_t k = o.a[0].a.size();
    x.col.assign(k, std::vector<Val>(n));
    for (std::size_t i = 0; i < n; ++i) {
      if (o.a[i].t != Val::ARR || o.a[i].a.size() != k) return false;
      for (std::size_t j = 0; j < k; ++j) {
        const Val &z = o.a[i].a[j];
        double t = 0;
        if (z.t != Val::NUM && z.t != Val::NUL && !snum(z, t)) return false;
        x.col[j][i] = z;
      }
    }
    for (std::size_t j = 0; j < k; ++j) x.nm.push_back("V" + std::to_string(j + 1));
  } else {
    return false;
  }
  srfacs(x);
  return !x.col.empty();
}

// .dsgn() on the rows given: an intercept, each numeric column, and for a
// factor an indicator of each level but the first (one level: a column of
// 1); X row-major, asg the column of x behind each column of X (0: the
// intercept).
struct Srx {
  std::vector<double> X;
  std::size_t n = 0, p = 0;
  std::vector<std::string> nm, tm;
  std::vector<int> asg;
};

inline bool srdsgn(Ctx &c, const Srcols &x, const std::vector<std::size_t> &rows, Srx &d) {
  d = Srx();
  d.n = rows.size();
  std::vector<std::string> nm = x.nm;
  for (std::size_t j = 0; j < nm.size(); ++j) {
    if (nm[j].empty()) nm[j] = "x" + std::to_string(j + 1);
  }
  for (std::size_t j = 1; j < nm.size(); ++j) {
    if (std::find(nm.begin(), nm.begin() + sat<std::ptrdiff_t>(j), nm[j]) != nm.begin() + sat<std::ptrdiff_t>(j)) {
      return ckstop(c, "`x` has two columns named %s", nm[j].c_str());
    }
  }
  d.tm = nm;
  std::vector<std::vector<double>> cols;
  cols.emplace_back(d.n, 1.0);
  d.nm.push_back("(Intercept)");
  d.asg.push_back(0);
  for (std::size_t j = 0; j < nm.size(); ++j) {
    if (!x.fac[j]) {
      std::vector<double> v(d.n);
      for (std::size_t i = 0; i < d.n; ++i) v[i] = srcell(x.col[j][rows[i]]);
      cols.push_back(v);
      d.nm.push_back(nm[j]);
      d.asg.push_back(sat<int>(j + 1));
      continue;
    }
    std::vector<std::string> s(d.n), lev;
    for (std::size_t i = 0; i < d.n; ++i) lab(x.col[j][rows[i]], s[i]);
    lev = s;
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
    if (lev.size() < 2) {
      cols.emplace_back(d.n, 1.0);
      d.nm.push_back(nm[j]);
      d.asg.push_back(sat<int>(j + 1));
      continue;
    }
    for (std::size_t l = 1; l < lev.size(); ++l) {
      std::vector<double> v(d.n);
      for (std::size_t i = 0; i < d.n; ++i) v[i] = s[i] == lev[l] ? 1.0 : 0.0;
      cols.push_back(v);
      d.nm.push_back(nm[j] + lev[l]);
      d.asg.push_back(sat<int>(j + 1));
    }
  }
  d.p = cols.size();
  d.X.assign(d.n * d.p, 0.0);
  for (std::size_t j = 0; j < d.p; ++j) {
    for (std::size_t i = 0; i < d.n; ++i) d.X[i * d.p + j] = cols[j][i];
  }
  return true;
}

// The columns keep of the design d.
inline void srxsub(Srx &d, const std::vector<char> &keep) {
  std::vector<std::size_t> k;
  for (std::size_t j = 0; j < d.p; ++j) {
    if (keep[j]) k.push_back(j);
  }
  std::vector<double> X(d.n * k.size());
  std::vector<std::string> nm;
  std::vector<int> asg;
  for (std::size_t a = 0; a < k.size(); ++a) {
    for (std::size_t i = 0; i < d.n; ++i) X[i * k.size() + a] = d.X[i * d.p + k[a]];
    nm.push_back(d.nm[k[a]]);
    asg.push_back(d.asg[k[a]]);
  }
  d.X = X;
  d.nm = nm;
  d.asg = asg;
  d.p = k.size();
}

// The columns of d that are not 0 throughout (and the intercept).
inline std::vector<char> srnz(const Srx &d) {
  std::vector<char> k(d.p, 0);
  for (std::size_t j = 0; j < d.p; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < d.n; ++i) s += std::fabs(d.X[i * d.p + j]);
    k[j] = s > 0 || d.asg[j] == 0;
  }
  return k;
}

// .sgdsg(): the design for linearisation, with fpc in the words of svymx().
inline bool sgdsg(Ctx &c, std::size_t n, int lonely, Srp &u) {
  CK(srpsu(c, n, u, lonely == 0));
  const std::size_t H = u.nh.size();
  std::vector<double> f(H, 0.0);
  if (c.has("fpc")) {
    Nv d;
    CK(cknum(c, c["fpc"], "fpc", d, false, -HUGE_VAL, HUGE_VAL, true));
    if (d.n() != n) return ckstop(c, "`fpc` must have one value per value of `y`");
    std::vector<double> lo(H, HUGE_VAL), hi(H, -HUGE_VAL);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t h = sat<std::size_t>(u.st[i]);
      lo[h] = std::min(lo[h], d[i]);
      hi[h] = std::max(hi[h], d[i]);
    }
    for (std::size_t h = 0; h < H; ++h) {
      if (lo[h] != hi[h]) return ckstop(c, "`fpc` must be constant within each stratum");
    }
    for (std::size_t h = 0; h < H; ++h) {
      if (lo[h] < u.nh[h]) return ckstop(c, "`fpc` must be at least the first-stage units sampled in its stratum");
      f[h] = u.nh[h] / lo[h];
    }
  }
  u.fac.resize(H);
  for (std::size_t h = 0; h < H; ++h) u.fac[h] = (1 - f[h]) * (u.nh[h] > 1 ? u.nh[h] / (u.nh[h] - 1) : 1.0);
  u.adj = lonely == 2;
  u.df = static_cast<double>(u.h.size()) - static_cast<double>(H);
  return true;
}

// .sgvar(): the design variance of the totals of the k columns of U (n
// rows, row-major): k by k.
inline std::vector<double> sgvar(const std::vector<double> &U, std::size_t n, std::size_t k, const Srp &u) {
  const std::size_t P = u.h.size(), H = u.nh.size();
  std::vector<double> Up(P * k, 0.0), Uh(H * k, 0.0), V(k * k, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < k; ++j) Up[sat<std::size_t>(u.pi[i]) * k + j] += U[i * k + j];
  }
  for (std::size_t a = 0; a < P; ++a) {
    for (std::size_t j = 0; j < k; ++j) Uh[sat<std::size_t>(u.h[a]) * k + j] += Up[a * k + j];
  }
  // a stratum of one unit: centred at the mean of all the units' totals
  std::vector<double> gm(k, 0.0);
  for (std::size_t a = 0; a < P; ++a) {
    for (std::size_t j = 0; j < k; ++j) gm[j] += Up[a * k + j] / static_cast<double>(P);
  }
  for (std::size_t a = 0; a < P; ++a) {
    const std::size_t h = sat<std::size_t>(u.h[a]);
    const bool lone = u.adj && u.nh[h] == 1;
    for (std::size_t j = 0; j < k; ++j) Up[a * k + j] -= lone ? gm[j] : Uh[h * k + j] / u.nh[h];
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = i; j < k; ++j) V[i * k + j] += u.fac[h] * Up[a * k + i] * Up[a * k + j];
    }
  }
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < i; ++j) V[i * k + j] = V[j * k + i];
  }
  return V;
}

// A B A for symmetric p by p matrices.
inline std::vector<double> srsand(const std::vector<double> &A, const std::vector<double> &B, std::size_t p) {
  std::vector<double> T(p * p, 0.0), V(p * p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) {
      for (std::size_t k = 0; k < p; ++k) T[i * p + j] += A[i * p + k] * B[k * p + j];
    }
  }
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < p; ++j) {
      for (std::size_t k = 0; k < p; ++k) V[i * p + j] += T[i * p + k] * A[k * p + j];
    }
  }
  return V;
}

bool svyglr(Ctx &c, Val &out) {
  static const std::vector<std::string> fo = {"gaussian", "binomial", "poisson"};
  int fam = 0, lonely = 0;
  CK(ckarg(c, "fam", fo, fam));
  CK(ckarg(c, "lonely", {"fail", "certainty", "adjust"}, lonely));
  double lv = 0, dfu = NA;
  CK(ax::xopen(c, "level", 0.95, lv));
  bool hdf = false, narm = false;
  CK(srdf(c, hdf, dfu));
  Nv t;
  CK(cknumd(c, "tol", 1e-10, t, -HUGE_VAL, HUGE_VAL, true));
  const double tol = t[0];
  CK(cknumd(c, "maxit", 50, t, 1.0, HUGE_VAL, false, true));
  const int maxit = sat<int>(t[0]);
  CK(flagj(c, "narm", false, narm));
  std::vector<double> y, w, ex;
  if (!srnumv(c["y"], y)) return ckstop(c, "`y` must be a numeric vector with one value at least");
  const std::size_t n = y.size();
  if (c.has("w")) {
    Nv d;
    CK(cknum(c, c["w"], "w", d, false, 0.0));
    w = d.v;
  } else {
    w.assign(n, 1.0);
  }
  if (w.size() != n) return ckstop(c, "`w` must have one weight per value of `y`");
  const bool hx = c.has("x"), he = c.has("expo");
  Srcols x;
  if (hx && !srxcols(c["x"], n, x)) {
    return ckstop(c, "`x` must be a data frame or numeric matrix, one row per value of `y`");
  }
  if (he) {
    if (fam != 2) return ckstop(c, "`expo` is for `fam = \"poisson\"`");
    if (!srnumv(c["expo"], ex) || ex.size() != n) {
      return ckstop(c, "`expo` must be numeric, one value per value of `y`");
    }
    for (double v : ex) {
      if (v <= 0) return ckstop(c, "`expo` must be positive");
    }
  }
  std::vector<char> keep(n, 1);
  CK(srkeep(c, "y", srbad(y), narm, keep));
  if (he) CK(srkeep(c, "expo", srbad(ex), narm, keep));
  if (!srany(keep)) return ckstop(c, "no complete row is left");
  if (hx) {
    std::vector<char> bad(n, 0);
    for (std::size_t j = 0; j < x.col.size(); ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        const Val &e = x.col[j][i];
        if (x.fac[j] ? e.t == Val::NUL : !std::isfinite(srcell(e))) bad[i] = 1;
      }
    }
    CK(srkeep(c, "x", bad, narm, keep));
  }
  std::vector<std::size_t> rows;
  std::size_t nk = 0;
  for (std::size_t i = 0; i < n; ++i) {
    nk += keep[i] ? 1 : 0;
    if (keep[i] && w[i] > 0) rows.push_back(i);
  }
  const std::size_t m = rows.size();
  if (m == 0) return ckstop(c, "no complete row with a positive weight is left");
  std::vector<double> yu(m), wu(m), off(m, 0.0);
  for (std::size_t i = 0; i < m; ++i) {
    yu[i] = y[rows[i]];
    wu[i] = w[rows[i]];
    if (he) off[i] = std::log(ex[rows[i]]);
    if (fam == 1 && yu[i] != 0 && yu[i] != 1) return ckstop(c, "`fam = \"binomial\"` needs `y` of 0 and 1");
  }
  for (std::size_t i = 0; i < m; ++i) {
    if (fam == 2 && yu[i] < 0) return ckstop(c, "`fam = \"poisson\"` needs `y` from 0");
  }
  Srx d;
  CK(srdsgn(c, x, rows, d));
  {
    const std::vector<char> k = srnz(d);
    std::size_t pk = 0;
    for (char e : k) pk += e ? 1 : 0;
    if (hx && m < pk) {
      return ckstop(c, "%d complete rows cannot give %d coefficients", sat<int>(m), sat<int>(pk));
    }
    srxsub(d, k);
  }
  const std::size_t p = d.p;
  const bool rp = srwant(c);
  Srp des;
  Srd o;
  if (!rp) {
    CK(sgdsg(c, n, lonely, des));
  } else {
    if (c.has("fpc")) return ckstop(c, "`fpc` is not used with replicates");
    if (lonely != 0) {
      return ckstop(c, "`lonely` is for the variance by linearisation: it is not used with replicates");
    }
    CK(srdes(c, w, o));
  }
  Srf ft;
  srfit(d.X, m, p, yu.data(), wu.data(), off.data(), fam, tol, maxit, nullptr, ft);
  if (!ft.conv) {
    bool edge = false;
    for (double v : ft.mu) edge = edge || v < 1e-6 || v > 1 - 1e-6;
    if (fam == 1 && edge) {
      return ckstop(c, "fitted probabilities reached 0 or 1 after %d iterations: a predictor separates the outcomes",
                    ft.it);
    }
    if (!ft.hasAi) {
      return ckstop(c, "the columns of `x` are linearly dependent (with the intercept, given the weights)");
    }
    c.warn.push_back("svyglr: the fit did not converge in " + std::to_string(maxit) + " iterations.");
  }
  std::vector<double> V;
  double dfd = NA;
  int rdrop = 0;
  if (!rp) {
    std::vector<double> U(n * p, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      const double r = wu[i] * (yu[i] - ft.mu[i]);
      for (std::size_t j = 0; j < p; ++j) U[rows[i] * p + j] = d.X[i * p + j] * r;
    }
    V = srsand(ft.Ai, sgvar(U, n, p, des), p);
    dfd = des.df;
  } else {
    std::vector<double> B(o.R * p, NA), wr(m);
    for (std::size_t r = 0; r < o.R; ++r) {
      for (std::size_t i = 0; i < m; ++i) wr[i] = o.W[r * n + rows[i]];
      Srf f;
      srfit(d.X, m, p, yu.data(), wr.data(), off.data(), fam, tol, maxit, &ft.b, f);
      if (!f.conv) continue;
      for (std::size_t j = 0; j < p; ++j) B[r * p + j] = f.b[j];
    }
    int r = 0;
    srvar(B, p, ft.b, o, V, r);
    rdrop = sat<int>(o.R) - r;
    dfd = o.hasdfd ? o.dfd : r - 1.0;
  }
  double df = hdf ? dfu : dfd;
  if (!std::isnan(df) && df < 1) df = NA;
  const double tq = srqt(0.5 + lv / 2, df);
  std::vector<double> se(p), tv(p), pv(p), lo(p), hi(p), ex2(p);
  for (std::size_t j = 0; j < p; ++j) {
    const double b = ft.b[j];
    se[j] = std::isnan(V[j * p + j]) ? NA : std::sqrt(V[j * p + j]);
    tv[j] = srn(b / se[j]);
    pv[j] = srpt2(b / se[j], df);
    lo[j] = srn(b - tq * se[j]);
    hi[j] = srn(b + tq * se[j]);
    ex2[j] = std::exp(b);
  }
  Frame cf;
  cf.str("term", d.nm);
  cf.num("est", ft.b);
  cf.num("se", se);
  cf.num("t", tv);
  cf.num("p", pv);
  cf.num("lo", lo);
  cf.num("hi", hi);
  if (fam != 0) cf.num(fam == 1 ? "or" : "irr", ex2);
  Val wald;
  if (hx) {
    std::vector<double> wq, wc, wf, wd, wp;
    for (std::size_t j = 0; j < d.tm.size(); ++j) {
      std::vector<std::size_t> k;
      for (std::size_t a = 0; a < p; ++a) {
        if (d.asg[a] == sat<int>(j + 1)) k.push_back(a);
      }
      const std::size_t q = k.size();
      double wv = NA;
      std::vector<double> S(q * q), Si;
      bool ok = q > 0;
      for (std::size_t a = 0; a < q; ++a) {
        for (std::size_t b = 0; b < q; ++b) {
          S[a * q + b] = V[k[a] * p + k[b]];
          ok = ok && !std::isnan(S[a * q + b]);
        }
      }
      if (ok && srinv(S, q, Si)) {
        wv = 0;
        for (std::size_t a = 0; a < q; ++a) {
          for (std::size_t b = 0; b < q; ++b) wv += ft.b[k[a]] * Si[a * q + b] * ft.b[k[b]];
        }
      }
      const double dq = static_cast<double>(q), d2 = srn(df - dq + 1);
      const double f = std::isnan(d2) || d2 < 1 ? NA : srn(d2 / (df * dq) * wv);
      wq.push_back(dq);
      wc.push_back(wv);
      wf.push_back(f);
      wd.push_back(d2);
      wp.push_back(std::isnan(f) ? NA : clab_pf(f, dq, d2, 0));
    }
    Frame wt;
    wt.str("term", d.tm);
    wt.num("q", wq);
    wt.num("chi2", wc);
    wt.num("f", wf);
    wt.num("df2", wd);
    wt.num("p", wp);
    wald = wt.o;
  }
  // vmat() reads column-major; V is symmetric
  for (double &v : V) v = srn(v);
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "vcov", vmat(V, sat<int>(p), sat<int>(p)));
  put(out, "wald", wald);
  put(out, "n", vnum(static_cast<double>(m)));
  put(out, "df", vnum(df));
  put(out, "conv", vbool(ft.conv));
  put(out, "iter", vnum(ft.it));
  put(out, "fam", vstr(fo[sat<std::size_t>(fam)]));
  put(out, "var", vstr(rp ? srtypes()[sat<std::size_t>(o.type)] : "taylor"));
  put(out, "rdrop", vnum(rdrop));
  put(out, "nna", vnum(static_cast<double>(n - nk)));
  put(out, "level", vnum(lv));
  return true;
}

// The cells of svystd(): the totals and rates of the levels (na) by the
// groups (ng), column-major, with the weights w (.ssfit()).
struct Ssf {
  std::vector<double> num, den, rate, S, R, cnt;
  std::vector<char> ren;
  int hole = -1, nocell = -1;
};

inline void ssfit(const std::vector<int> &a, const std::vector<int> &g, const std::vector<double> &y,
                  const std::vector<double> &x, const double *w, const std::vector<double> &sh, std::size_t ng,
                  bool stop, Ssf &f) {
  const std::size_t na = sh.size(), nc = na * ng;
  f = Ssf();
  f.num.assign(nc, 0.0);
  f.den.assign(nc, 0.0);
  f.cnt.assign(nc, 0.0);
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i] < 0) continue;
    const std::size_t k = sat<std::size_t>(g[i]) * na + sat<std::size_t>(a[i]);
    f.num[k] += w[i] * y[i];
    f.den[k] += w[i] * x[i];
    f.cnt[k] += 1.0;
  }
  f.S.assign(nc, 0.0);
  f.rate.assign(nc, 0.0);
  f.R.assign(ng, 0.0);
  f.ren.assign(ng, 0);
  for (std::size_t j = 0; j < ng; ++j) {
    double cs = 0;
    for (std::size_t i = 0; i < na; ++i) {
      const std::size_t k = j * na + i;
      const bool hole = f.den[k] == 0 && sh[i] > 0;
      if (hole && f.hole < 0) f.hole = sat<int>(k);
      if (hole) f.ren[j] = 1;
      f.S[k] = hole ? 0.0 : sh[i];
      cs += f.S[k];
    }
    if (cs <= 0 && f.nocell < 0) f.nocell = sat<int>(j);
    double r = 0;
    for (std::size_t i = 0; i < na; ++i) {
      const std::size_t k = j * na + i;
      f.S[k] /= cs;
      f.rate[k] = f.den[k] == 0 ? 0.0 : f.num[k] / f.den[k];
      r += f.S[k] * f.rate[k];
    }
    f.R[j] = stop && f.ren[j] ? NA : r;
  }
}

// .sscmp(): the rates, then the differences from and the ratios to r0.
inline std::vector<double> sscmp(const std::vector<double> &R, std::size_t r0) {
  std::vector<double> v = R;
  for (std::size_t k = 0; k < R.size(); ++k) {
    if (k != r0) v.push_back(R[k] - R[r0]);
  }
  for (std::size_t k = 0; k < R.size(); ++k) {
    if (k != r0) v.push_back(R[k] / R[r0]);
  }
  for (double &e : v) {
    if (!std::isfinite(e)) e = NA;
  }
  return v;
}

bool svystd(Ctx &c, Val &out) {
  int em = 0, lonely = 0;
  CK(ckarg(c, "empty", {"stop", "renorm"}, em));
  CK(ckarg(c, "lonely", {"fail", "certainty", "adjust"}, lonely));
  double lv = 0, dfu = NA;
  CK(ax::xopen(c, "level", 0.95, lv));
  Nv t;
  CK(cknumd(c, "per", 1.0, t, -HUGE_VAL, HUGE_VAL, true));
  const double per = t[0];
  bool hdf = false, narm = false;
  CK(srdf(c, hdf, dfu));
  CK(flagj(c, "narm", false, narm));
  std::vector<double> y, w, x;
  if (!srnumv(c["y"], y)) return ckstop(c, "`y` must be a numeric vector with one value at least");
  const std::size_t n = y.size();
  if (c.has("w")) {
    Nv d;
    CK(cknum(c, c["w"], "w", d, false, 0.0));
    w = d.v;
  } else {
    w.assign(n, 1.0);
  }
  if (w.size() != n) return ckstop(c, "`w` must have one weight per value of `y`");
  const bool hden = c.has("den");
  if (hden && (!srnumv(c["den"], x) || x.size() != n)) {
    return ckstop(c, "`den` must be numeric, one value per value of `y`");
  }
  if (!c.has("strat")) return ckstop(c, "`strat`, the standardising variable, must be given");
  Srl al, gl;
  CK(srlab(c, "strat", n, true, al));
  CK(srlab(c, "grp", n, true, gl));
  std::vector<char> keep(n, 1);
  CK(srkeep(c, "y", srbad(y), narm, keep));
  if (hden) CK(srkeep(c, "den", srbad(x), narm, keep));
  CK(srkeep(c, "strat", al.na, narm, keep));
  if (gl.has) CK(srkeep(c, "grp", gl.na, narm, keep));
  if (!srany(keep)) return ckstop(c, "no complete row is left");
  if (!hden) x.assign(n, 1.0);
  if (!gl.has) gl.s.assign(n, "all");
  std::vector<std::string> alev, glev;
  std::vector<int> a, g;
  srlev(al.s, keep, alev, a);
  srlev(gl.s, keep, glev, g);
  const std::size_t na = alev.size(), ng = glev.size();
  std::size_t nk = 0;
  for (char k : keep) nk += k ? 1 : 0;
  // .ssstd()
  std::vector<double> sh(na, 0.0);
  if (!c.has("std")) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (!keep[i]) continue;
      sh[sat<std::size_t>(a[i])] += w[i];
      s += w[i];
    }
    if (s <= 0) return ckstop(c, "`w` must have a positive total");
    for (double &e : sh) e /= s;
  } else {
    const Val &so = c["std"];
    Nv d;
    CK(cknum(c, so, "std", d, false, 0.0));
    std::vector<std::string> nm = so.t == Val::OBJ ? so.k : std::vector<std::string>();
    bool dup = nm.empty();
    for (std::size_t i = 0; i < nm.size(); ++i) {
      for (std::size_t j = 0; j < i; ++j) dup = dup || nm[i] == nm[j];
    }
    if (dup) return ckstop(c, "`std` must be named by the levels of `strat`, each once");
    std::string bad;
    for (const std::string &s : alev) {
      if (std::find(nm.begin(), nm.end(), s) == nm.end()) bad += (bad.empty() ? "" : ", ") + s;
    }
    for (const std::string &s : nm) {
      if (std::find(alev.begin(), alev.end(), s) == alev.end()) bad += (bad.empty() ? "" : ", ") + s;
    }
    if (!bad.empty()) return ckstop(c, "`std` and the levels of `strat` do not match: %s", bad.c_str());
    double s = 0;
    for (std::size_t i = 0; i < na; ++i) {
      sh[i] = d[sat<std::size_t>(std::find(nm.begin(), nm.end(), alev[i]) - nm.begin())];
      s += sh[i];
    }
    if (s <= 0) return ckstop(c, "`std` must have a positive total");
    for (double &e : sh) e /= s;
  }
  std::size_t r0 = 0;
  CK(srref(c, glev, "group", r0));
  const bool rp = srwant(c);
  Srp des;
  Srd o;
  if (!rp) {
    CK(sgdsg(c, n, lonely, des));
  } else {
    if (c.has("fpc")) return ckstop(c, "`fpc` is not used with replicates");
    if (lonely != 0) {
      return ckstop(c, "`lonely` is for the variance by linearisation: it is not used with replicates");
    }
    CK(srdes(c, w, o));
  }
  Ssf f;
  ssfit(a, g, y, x, w.data(), sh, ng, em == 0, f);
  if (f.hole >= 0 && em == 0) {
    return ckstop(c, "group %s has no respondents (or no denominator) in `strat` %s: `empty = \"renorm\"` rescales "
                     "its shares",
                  glev[sat<std::size_t>(f.hole) / na].c_str(), alev[sat<std::size_t>(f.hole) % na].c_str());
  }
  if (f.nocell >= 0) {
    return ckstop(c, "group %s has no cell with a denominator", glev[sat<std::size_t>(f.nocell)].c_str());
  }
  const std::vector<double> th0 = sscmp(f.R, r0);
  const std::size_t ns = th0.size(), nc = ng - 1;
  std::vector<double> var(ns, NA), dfv(ns, NA);
  if (!rp) {
    std::vector<double> U(n * ns, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      if (!keep[i]) continue;
      const std::size_t gi = sat<std::size_t>(g[i]), k = gi * na + sat<std::size_t>(a[i]);
      U[i * ns + gi] = f.den[k] == 0 ? 0.0 : f.S[k] * w[i] * (y[i] - f.rate[k] * x[i]) / f.den[k];
    }
    for (std::size_t i = 0; i < n; ++i) {
      std::size_t j = 0;
      const double zr = U[i * ns + r0];
      for (std::size_t k = 0; k < ng; ++k) {
        if (k == r0) continue;
        const double zk = U[i * ns + k];
        U[i * ns + ng + j] = zk - zr;
        U[i * ns + ng + nc + j] = (zk - zr * (f.R[k] / f.R[r0])) / f.R[r0];
        ++j;
      }
    }
    // the diagonal alone is needed: one column at a time
    for (std::size_t j = 0; j < ns; ++j) {
      std::vector<double> u(n);
      for (std::size_t i = 0; i < n; ++i) u[i] = U[i * ns + j];
      var[j] = srn(sgvar(u, n, 1, des)[0]);
      dfv[j] = des.df;
    }
  } else {
    std::vector<double> TH(o.R * ns);
    for (std::size_t r = 0; r < o.R; ++r) {
      Ssf fr;
      ssfit(a, g, y, x, o.W.data() + r * n, sh, ng, em == 0, fr);
      const std::vector<double> th = sscmp(fr.R, r0);
      for (std::size_t j = 0; j < ns; ++j) TH[r * ns + j] = th[j];
    }
    for (std::size_t j = 0; j < ns; ++j) {
      std::vector<double> tj(o.R), v;
      for (std::size_t r = 0; r < o.R; ++r) tj[r] = TH[r * ns + j];
      int r = 0;
      srvar(tj, 1, {th0[j]}, o, v, r);
      var[j] = v[0];
      dfv[j] = o.hasdfd ? o.dfd : (r > 1 ? r - 1.0 : NA);
    }
  }
  std::vector<double> se(ns), tq(ns);
  for (std::size_t j = 0; j < ns; ++j) {
    se[j] = std::isnan(var[j]) ? NA : std::sqrt(var[j]);
    if (hdf) dfv[j] = dfu;
    tq[j] = srqt(0.5 + lv / 2, dfv[j]);
  }
  std::vector<double> ee(ng), es(ng), el(ng), eh(ng), ec(ng), en(ng, 0.0), ed(ng);
  for (std::size_t j = 0; j < ng; ++j) {
    const double R = f.R[j];
    ee[j] = per * R;
    es[j] = srn(per * se[j]);
    el[j] = srn(per * (R - tq[j] * se[j]));
    eh[j] = srn(per * (R + tq[j] * se[j]));
    ec[j] = srcv(R, se[j]);
    for (std::size_t i = 0; i < na; ++i) en[j] += f.cnt[j * na + i];
    ed[j] = dfv[j];
  }
  Frame est;
  est.str("grp", glev);
  est.num("est", ee);
  est.num("se", es);
  est.num("lo", el);
  est.num("hi", eh);
  est.num("cv", ec);
  est.num("n", en);
  est.num("df", ed);
  Val cmp;
  if (ng > 1) {
    std::vector<std::string> kg;
    std::vector<double> kd, ks, kl, kh, kt, kp, kr, krl, krh;
    std::size_t j = 0;
    for (std::size_t k = 0; k < ng; ++k) {
      if (k == r0) continue;
      const std::size_t jd = ng + j, jr = ng + nc + j;
      const double df0 = f.R[k] - f.R[r0], rt = f.R[k] / f.R[r0];
      const double h = std::isfinite(rt) && rt > 0 ? srn(tq[jr] * se[jr] / rt) : NA;
      kg.push_back(glev[k]);
      kd.push_back(per * df0);
      ks.push_back(srn(per * se[jd]));
      kl.push_back(srn(per * (df0 - tq[jd] * se[jd])));
      kh.push_back(srn(per * (df0 + tq[jd] * se[jd])));
      kt.push_back(srn(df0 / se[jd]));
      kp.push_back(srpt2(df0 / se[jd], dfv[jd]));
      kr.push_back(rt);
      krl.push_back(srn(rt * std::exp(-h)));
      krh.push_back(srn(rt * std::exp(h)));
      ++j;
    }
    Frame k;
    k.str("grp", kg);
    k.num("diff", kd);
    k.num("se", ks);
    k.num("lo", kl);
    k.num("hi", kh);
    k.num("stat", kt);
    k.num("p", kp);
    k.num("ratio", kr);
    k.num("rlo", krl);
    k.num("rhi", krh);
    cmp = k.o;
  }
  std::vector<std::string> cg, ca, ren;
  std::vector<double> cr(na * ng);
  for (std::size_t j = 0; j < ng; ++j) {
    for (std::size_t i = 0; i < na; ++i) {
      cg.push_back(glev[j]);
      ca.push_back(alev[i]);
      cr[j * na + i] = f.den[j * na + i] == 0 ? NA : per * f.rate[j * na + i];
    }
    if (f.ren[j]) ren.push_back(glev[j]);
  }
  Frame cell;
  cell.str("grp", cg);
  cell.str("strat", ca);
  cell.num("share", f.S);
  cell.num("rate", cr);
  cell.num("n", f.cnt);
  out = vobj();
  put(out, "est", est.o);
  put(out, "cmp", cmp);
  put(out, "cell", cell.o);
  put(out, "std", nvec(alev, sh.data()));
  put(out, "renorm", unbox(vstrs(ren)));
  put(out, "var", vstr(rp ? srtypes()[sat<std::size_t>(o.type)] : "taylor"));
  put(out, "nna", vnum(static_cast<double>(n - nk)));
  put(out, "level", vnum(lv));
  return true;
}

// .pa2(): two increasing numbers (from lo to hi when bounded); has is
// false when the argument is left out.
inline bool pa2(Ctx &c, const char *nm, bool bounded, bool &has, double *v) {
  has = c.has(nm);
  if (!has) return true;
  Dv d;
  const bool ok = readd(c[nm], d) == NUM && d.n() == 2 && std::isfinite(d[0]) && std::isfinite(d[1]) && d[0] < d[1] &&
                  (!bounded || (d[0] >= 0 && d[1] <= 1));
  if (!ok) return ckstop(c, "`%s` must be two increasing numbers%s", nm, bounded ? " from 0 to 1" : "");
  v[0] = d[0];
  v[1] = d[1];
  return true;
}

// .pacol(): the column of d named by the argument what (-1 when it is
// left out and may be).
inline bool pacol(Ctx &c, const Ptab &d, const char *what, bool opt, int &j) {
  j = -1;
  const Val &o = c[what];
  if (o.t == Val::NUL && opt) return true;
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::STR) return ckstop(c, "`%s` must be the name of one column of `d`", what);
  j = d.at(e->s);
  if (j < 0) return ckstop(c, "`d` has no column named %s", e->s.c_str());
  return true;
}

// The value of a period or of a label, as R writes it.
inline Val patime(const std::vector<double> &tn, const std::vector<std::string> &ts, std::size_t t) {
  return tn.empty() ? vstr(ts[t]) : vnum(tn[t]);
}

// Type 7 quantile of the sorted x.
inline double paq7(const std::vector<double> &x, double p) {
  const double idx = 1 + static_cast<double>(x.size() - 1) * p;
  const double lo = std::floor(idx), hi = std::ceil(idx);
  const double a = x[sat<std::size_t>(lo) - 1], b = x[sat<std::size_t>(hi) - 1];
  if (idx > lo && b != a) {
    const double h = idx - lo;
    return (1 - h) * a + h * b;
  }
  return a;
}

bool panatt(Ctx &c, Val &out) {
  int meth = 0;
  CK(ckarg(c, "meth", {"logit", "class"}, meth));
  bool mono = true, stab = true, htrim = false, hrng = false;
  CK(flagj(c, "mono", true, mono));
  CK(flagj(c, "stab", true, stab));
  double lv = 0, trim[2] = {0.01, 0.99}, rng[2] = {0, 1};
  CK(ax::xopen(c, "level", 0.95, lv));
  // null is the same as left out in JSON: "no cut" is trim = [0, 1] here
  CK(pa2(c, "trim", true, htrim, trim));
  Ptab d;
  if (!pnldf(c, c["d"], "d", d) || d.n == 0) return ckstop(c, "`d` must be a data frame with one row at least");
  const std::size_t N = d.n;
  int ji = -1, jt = -1, jy = -1, jr = -1;
  CK(pacol(c, d, "id", false, ji));
  CK(pacol(c, d, "time", false, jt));
  const std::vector<Val> &iv = d.col[sat<std::size_t>(ji)], &tv = d.col[sat<std::size_t>(jt)];
  for (std::size_t i = 0; i < N; ++i) {
    if (iv[i].t == Val::NUL || tv[i].t == Val::NUL) {
      return ckstop(c, "the columns `id` and `time` must have no missing values");
    }
  }
  CK(pacol(c, d, "y", true, jy));
  CK(pacol(c, d, "resp", true, jr));
  if (jy < 0 && jr < 0) {
    return ckstop(c, "give `resp`, the response column, or `y`, whose missing values mark no response");
  }
  std::vector<double> yv(N, NaN);
  if (jy >= 0) {
    if (d.ty[sat<std::size_t>(jy)] != 1) return ckstop(c, "`y` must be numeric");
    const std::vector<Val> &v = d.col[sat<std::size_t>(jy)];
    for (std::size_t i = 0; i < N; ++i) yv[i] = v[i].t == Val::NUM && std::isfinite(v[i].n) ? v[i].n : NaN;
  }
  std::vector<char> rsp(N, 0);
  if (jr >= 0) {
    const std::vector<Val> &v = d.col[sat<std::size_t>(jr)];
    for (std::size_t i = 0; i < N; ++i) {
      const Val &e = v[i];
      const bool ok = e.t == Val::NUL || e.t == Val::BOOL || (e.t == Val::NUM && (e.n == 0 || e.n == 1));
      if (!ok) return ckstop(c, "`resp` must be 0 and 1, or TRUE and FALSE");
      rsp[i] = e.t == Val::BOOL ? e.b : e.t == Val::NUM && e.n == 1;
    }
  } else {
    for (std::size_t i = 0; i < N; ++i) rsp[i] = !std::isnan(yv[i]);
  }
  // the periods: numbers in their order, or labels sorted
  std::vector<double> tn;
  std::vector<std::string> ts;
  std::vector<std::size_t> tk(N);
  if (d.ty[sat<std::size_t>(jt)] == 1) {
    for (const Val &e : tv) tn.push_back(e.n);
    std::sort(tn.begin(), tn.end());
    tn.erase(std::unique(tn.begin(), tn.end()), tn.end());
    for (std::size_t i = 0; i < N; ++i) {
      tk[i] = sat<std::size_t>(std::lower_bound(tn.begin(), tn.end(), tv[i].n) - tn.begin());
    }
  } else {
    std::vector<std::string> s(N);
    for (std::size_t i = 0; i < N; ++i) lab(tv[i], s[i]);
    ts = s;
    std::sort(ts.begin(), ts.end());
    ts.erase(std::unique(ts.begin(), ts.end()), ts.end());
    for (std::size_t i = 0; i < N; ++i) {
      tk[i] = sat<std::size_t>(std::lower_bound(ts.begin(), ts.end(), s[i]) - ts.begin());
    }
  }
  const std::size_t nt = tn.empty() ? ts.size() : tn.size();
  if (nt < 2) return ckstop(c, "`time` must hold two periods or more");
  std::vector<std::string> ids(N);
  for (std::size_t i = 0; i < N; ++i) lab(iv[i], ids[i]);
  {
    std::map<std::pair<std::string, std::size_t>, int> seen;
    for (std::size_t i = 0; i < N; ++i) {
      if (!seen.emplace(std::make_pair(ids[i], tk[i]), 1).second) {
        return ckstop(c, "a person has two rows in one period: %s", ids[i].c_str());
      }
    }
  }
  // the baseline persons, in their order of appearance
  std::vector<std::size_t> r1;
  std::map<std::string, std::size_t> pos, every;
  for (std::size_t i = 0; i < N; ++i) {
    every.emplace(ids[i], i);
    if (tk[i] == 0 && rsp[i]) {
      pos.emplace(ids[i], r1.size());
      r1.push_back(i);
    }
  }
  if (r1.empty()) return ckstop(c, "no person responds in the first period");
  const std::size_t n = r1.size();
  std::vector<char> Rm(n * nt, 0);
  std::vector<double> Y(n * nt, NaN);
  for (std::size_t i = 0; i < N; ++i) {
    const auto f = pos.find(ids[i]);
    if (f == pos.end()) continue;
    const std::size_t k = f->second * nt + tk[i];
    Rm[k] = rsp[i];
    if (rsp[i]) Y[k] = yv[i];
  }
  // .pabase()
  std::vector<double> b(n, 1.0);
  if (c.has("base")) {
    int jb = -1;
    CK(pacol(c, d, "base", false, jb));
    const std::vector<Val> &v = d.col[sat<std::size_t>(jb)];
    for (std::size_t i = 0; i < n; ++i) {
      const Val &e = v[r1[i]];
      if (e.t != Val::NUM || !std::isfinite(e.n) || e.n <= 0) {
        return ckstop(c, "the baseline weights `base` must be positive numbers");
      }
      b[i] = e.n;
    }
  }
  Srcols xb;
  const bool hx = c.has("x");
  if (hx) {
    std::vector<std::string> xn;
    const Val &xo = c["x"];
    bool ok = xo.t == Val::STR || xo.t == Val::ARR;
    const std::vector<Val> one = {xo};
    for (const Val &e : xo.t == Val::ARR ? xo.a : one) {
      ok = ok && e.t == Val::STR && std::find(xn.begin(), xn.end(), e.s) == xn.end();
      xn.push_back(e.s);
    }
    if (!ok || xn.empty()) return ckstop(c, "`x` must be the names of columns of `d`, each once");
    for (const std::string &k : xn) {
      if (d.at(k) < 0) return ckstop(c, "`d` has no column named %s", k.c_str());
    }
    for (const std::string &k : xn) {
      const std::vector<Val> &v = d[k];
      std::vector<Val> col(n);
      for (std::size_t i = 0; i < n; ++i) col[i] = v[r1[i]];
      xb.nm.push_back(k);
      xb.col.push_back(col);
    }
    // a column is a factor by its type in the whole table, as in R
    xb.fac.assign(xn.size(), 0);
    for (std::size_t j = 0; j < xn.size(); ++j) xb.fac[j] = d.type(xn[j]) != 1;
    for (std::size_t j = 0; j < xn.size(); ++j) {
      for (const Val &e : xb.col[j]) {
        if (xb.fac[j] ? e.t == Val::NUL : !std::isfinite(srcell(e))) {
          return ckstop(c, "the baseline covariate %s has missing values", xn[j].c_str());
        }
      }
    }
  }
  std::vector<std::size_t> allr(n);
  for (std::size_t i = 0; i < n; ++i) allr[i] = i;
  Srx X;
  CK(srdsgn(c, xb, allr, X));
  // .parng()
  CK(pa2(c, "rng", false, hrng, rng));
  if (jy >= 0) {
    bool bin = true, in = true;
    for (double v : Y) {
      if (std::isnan(v)) continue;
      bin = bin && (v == 0 || v == 1);
      in = in && v >= rng[0] && v <= rng[1];
    }
    if (hrng && !in) return ckstop(c, "`rng` must hold every value of `y`");
    if (!hrng && bin) {
      hrng = true;
      rng[0] = 0;
      rng[1] = 1;
    }
  }
  // the classes of meth = "class": the cells of x crossed
  std::vector<int> cls(n, 0);
  if (hx) {
    std::map<std::string, int> cm;
    for (std::size_t i = 0; i < n; ++i) {
      std::string k;
      for (std::size_t j = 0; j < xb.col.size(); ++j) {
        std::string s;
        if (xb.fac[j]) lab(xb.col[j][i], s);
        else s = rfmt(srcell(xb.col[j][i]));
        k += std::to_string(s.size()) + ":" + s;
      }
      cls[i] = cm.emplace(k, sat<int>(cm.size())).first->second;
    }
  }
  const double z = clab_qnorm(0.5 + lv / 2);
  std::vector<double> A(n, 1.0);
  std::vector<char> E(n, 1);
  // per
  std::vector<double> pe, pr, prate, pcum, peff, pdeff, pcv, pny, praw, pest, plo, phi, pblo, pbhi;
  Val ptime = varr(), wid = varr(), wtime = varr(), ctime = varr(), btime = varr(), rtime = varr();
  std::vector<double> wp, wa, ww, cest, cse, cor, bbase, braw, badj, bs0, bs1, rel, rrate;
  std::vector<std::string> cterm, bterm, rvar, rlev;
  const std::size_t px = X.p;
  for (std::size_t t = 0; t < nt; ++t) {
    std::vector<char> R(n);
    for (std::size_t i = 0; i < n; ++i) R[i] = Rm[i * nt + t] && (!mono || E[i]);
    // .pastep()
    std::vector<double> p(n, 1.0), f(n, 1.0);
    double sbe = 0, sber = 0;
    std::size_t ne = 0, nr = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (E[i]) {
        sbe += b[i];
        ++ne;
      }
      if (E[i] && R[i]) sber += b[i];
      nr += R[i] ? 1 : 0;
    }
    const double rb = ne > 0 ? sber / sbe : 0.0;
    if (t > 0 && ne > 0 && meth == 1) {
      std::map<int, std::pair<double, double>> cr;
      for (std::size_t i = 0; i < n; ++i) {
        if (!E[i]) continue;
        std::pair<double, double> &e = cr[cls[i]];
        e.first += b[i] * (R[i] ? 1.0 : 0.0);
        e.second += b[i];
      }
      for (std::size_t i = 0; i < n; ++i) {
        if (E[i]) p[i] = cr[cls[i]].first / cr[cls[i]].second;
      }
    }
    if (t > 0 && ne > 0 && meth == 0) {
      // .palgt()
      std::vector<std::size_t> er;
      for (std::size_t i = 0; i < n; ++i) {
        if (E[i]) er.push_back(i);
      }
      Srx Xe;
      Xe.n = ne;
      Xe.p = px;
      Xe.nm = X.nm;
      Xe.asg = std::vector<int>(px, 1);
      Xe.X.resize(ne * px);
      for (std::size_t i = 0; i < ne; ++i) {
        for (std::size_t j = 0; j < px; ++j) Xe.X[i * px + j] = X.X[er[i] * px + j];
      }
      srxsub(Xe, srnz(Xe));
      const std::size_t q = Xe.p;
      std::vector<double> re(ne), be(ne), off(ne, 0.0);
      for (std::size_t i = 0; i < ne; ++i) {
        re[i] = R[er[i]] ? 1.0 : 0.0;
        be[i] = b[er[i]];
      }
      if (rb <= 0 || rb >= 1) {
        for (std::size_t i = 0; i < ne; ++i) p[er[i]] = rb;
        for (std::size_t j = 0; j < q; ++j) {
          ctime.a.push_back(patime(tn, ts, t));
          cterm.push_back(Xe.nm[j]);
          cest.push_back(NA);
          cse.push_back(NA);
          cor.push_back(NA);
        }
      } else {
        Srf ft;
        srfit(Xe.X, ne, q, re.data(), be.data(), off.data(), 1, 1e-10, 50, nullptr, ft);
        if (!ft.conv) {
          return ckstop(c, "the response model did not converge (a covariate may separate the respondents): use "
                           "fewer covariates or `meth = \"class\"`");
        }
        // each person a unit, one stratum
        std::vector<double> U(ne * q), um(q, 0.0), B(q * q, 0.0);
        for (std::size_t i = 0; i < ne; ++i) {
          const double r = be[i] * (re[i] - ft.mu[i]);
          for (std::size_t j = 0; j < q; ++j) {
            U[i * q + j] = Xe.X[i * q + j] * r;
            um[j] += U[i * q + j];
          }
        }
        const double dn = static_cast<double>(ne);
        for (std::size_t i = 0; i < ne; ++i) {
          for (std::size_t j = 0; j < q; ++j) {
            for (std::size_t k = 0; k < q; ++k) {
              B[j * q + k] += dn / (dn - 1) * (U[i * q + j] - um[j] / dn) * (U[i * q + k] - um[k] / dn);
            }
          }
        }
        const std::vector<double> V = srsand(ft.Ai, B, q);
        for (std::size_t i = 0; i < ne; ++i) p[er[i]] = ft.mu[i];
        for (std::size_t j = 0; j < q; ++j) {
          ctime.a.push_back(patime(tn, ts, t));
          cterm.push_back(Xe.nm[j]);
          cest.push_back(ft.b[j]);
          cse.push_back(srn(std::sqrt(V[j * q + j])));
          cor.push_back(std::exp(ft.b[j]));
        }
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (R[i]) f[i] = (stab && t > 0 ? rb : 1.0) / p[i];
      A[i] = mono ? A[i] * f[i] : f[i];
    }
    // .patrim()
    std::vector<double> a = A;
    {
      std::vector<double> s;
      for (std::size_t i = 0; i < n; ++i) {
        if (R[i]) s.push_back(A[i]);
      }
      if (!s.empty()) {
        std::sort(s.begin(), s.end());
        const double q0 = paq7(s, trim[0]), q1 = paq7(s, trim[1]);
        for (std::size_t i = 0; i < n; ++i) {
          if (R[i]) a[i] = std::min(std::max(A[i], q0), q1);
        }
      }
    }
    // .paper()
    double sw = 0, sw2 = 0, sb = 0, sbr = 0;
    for (std::size_t i = 0; i < n; ++i) {
      sb += b[i];
      if (!R[i]) continue;
      const double w = b[i] * a[i];
      sw += w;
      sw2 += w * w;
      sbr += b[i];
    }
    const double dnr = static_cast<double>(nr), deff = srn(dnr * sw2 / (sw * sw));
    ptime.a.push_back(patime(tn, ts, t));
    pe.push_back(static_cast<double>(ne));
    pr.push_back(dnr);
    prate.push_back(srn(sber / sbe));
    pcum.push_back(sbr / sb);
    peff.push_back(srn(dnr / deff));
    pdeff.push_back(deff);
    // equal weights: 0, not the rounding of deff
    pcv.push_back(std::isnan(deff) ? NA : deff - 1 < 1e-12 ? 0.0 : 100 * std::sqrt(deff - 1));
    if (jy >= 0) {
      double so = 0, soy = 0, swo = 0, swoy = 0;
      std::size_t no = 0;
      std::vector<char> ob(n);
      for (std::size_t i = 0; i < n; ++i) {
        const double yi = Y[i * nt + t];
        ob[i] = R[i] && !std::isnan(yi);
        if (!ob[i]) continue;
        ++no;
        so += b[i];
        soy += b[i] * yi;
        swo += b[i] * a[i];
        swoy += b[i] * a[i] * yi;
      }
      pny.push_back(static_cast<double>(no));
      praw.push_back(no > 0 ? srn(soy / so) : NA);
      pest.push_back(no > 0 ? srn(swoy / swo) : NA);
      double bd[4] = {NA, NA, NA, NA};
      if (hrng && no > 0) {
        double mm[2], ss[2];
        const double dn = static_cast<double>(n);
        for (int k = 0; k < 2; ++k) {
          double m = 0, s2 = 0;
          for (std::size_t i = 0; i < n; ++i) m += b[i] * (ob[i] ? Y[i * nt + t] : rng[k]);
          m /= sb;
          for (std::size_t i = 0; i < n; ++i) {
            const double e = b[i] * ((ob[i] ? Y[i * nt + t] : rng[k]) - m);
            s2 += e * e;
          }
          mm[k] = m;
          ss[k] = std::sqrt(dn / (dn - 1) * s2) / sb;
        }
        bd[0] = mm[0];
        bd[1] = mm[1];
        bd[2] = std::max(mm[0] - z * ss[0], rng[0]);
        bd[3] = std::min(mm[1] + z * ss[1], rng[1]);
        for (double &e : bd) {
          if (!std::isfinite(e)) e = NA;
        }
      }
      plo.push_back(bd[0]);
      phi.push_back(bd[1]);
      pblo.push_back(bd[2]);
      pbhi.push_back(bd[3]);
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (!R[i]) continue;
      wid.a.push_back(vstr(ids[r1[i]]));
      wtime.a.push_back(patime(tn, ts, t));
      wp.push_back(p[i]);
      wa.push_back(a[i]);
      ww.push_back(b[i] * a[i]);
    }
    if (t > 0 && px > 1 && nr > 0) {
      // .pabal()
      for (std::size_t j = 1; j < px; ++j) {
        double m0 = 0, m1 = 0, m2 = 0, v0 = 0;
        for (std::size_t i = 0; i < n; ++i) {
          const double xv = X.X[i * px + j];
          m0 += xv * b[i];
          if (R[i]) {
            m1 += xv * b[i];
            m2 += xv * b[i] * a[i];
          }
        }
        m0 /= sb;
        m1 /= sbr;
        m2 /= sw;
        for (std::size_t i = 0; i < n; ++i) v0 += (X.X[i * px + j] - m0) * (X.X[i * px + j] - m0) * b[i];
        double sd = std::sqrt(v0 / sb);
        if (sd == 0) sd = NA;
        btime.a.push_back(patime(tn, ts, t));
        bterm.push_back(X.nm[j]);
        bbase.push_back(m0);
        braw.push_back(m1);
        badj.push_back(m2);
        // a difference within rounding of 0 (exact balance) is 0
        const double z0 = (m1 - m0) / sd, z1 = (m2 - m0) / sd;
        bs0.push_back(std::fabs(z0) < 1e-12 ? 0.0 : srn(z0));
        bs1.push_back(std::fabs(z1) < 1e-12 ? 0.0 : srn(z1));
      }
    }
    if (t > 0 && hx && ne > 0) {
      // .parr()
      for (std::size_t j = 0; j < xb.col.size(); ++j) {
        std::vector<std::string> gl(n);
        if (xb.fac[j]) {
          for (std::size_t i = 0; i < n; ++i) lab(xb.col[j][i], gl[i]);
        } else {
          std::vector<double> v(n);
          for (std::size_t i = 0; i < n; ++i) v[i] = srcell(xb.col[j][i]);
          std::vector<double> s = v;
          std::sort(s.begin(), s.end());
          const double med = n % 2 ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
          for (std::size_t i = 0; i < n; ++i) gl[i] = v[i] <= med ? "low" : "high";
        }
        std::vector<std::string> lv2;
        std::vector<int> code;
        srlev(gl, E, lv2, code);
        std::vector<double> cn(lv2.size(), 0.0), cb(lv2.size(), 0.0), cbr(lv2.size(), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
          if (!E[i]) continue;
          const std::size_t k = sat<std::size_t>(code[i]);
          cn[k] += 1;
          cb[k] += b[i];
          if (R[i]) cbr[k] += b[i];
        }
        for (std::size_t k = 0; k < lv2.size(); ++k) {
          rtime.a.push_back(patime(tn, ts, t));
          rvar.push_back(xb.nm[j]);
          rlev.push_back(lv2[k]);
          rel.push_back(cn[k]);
          rrate.push_back(cbr[k] / cb[k]);
        }
      }
    }
    if (mono) E = R;
  }
  Frame per;
  per.add("time", ptime);
  per.num("elig", pe);
  per.num("resp", pr);
  per.num("rate", prate);
  per.num("cum", pcum);
  per.num("effn", peff);
  per.num("deff", pdeff);
  per.num("cv", pcv);
  if (jy >= 0) {
    per.num("ny", pny);
    per.num("raw", praw);
    per.num("est", pest);
    per.num("lo", plo);
    per.num("hi", phi);
    per.num("blo", pblo);
    per.num("bhi", pbhi);
  }
  Frame wt;
  wt.add("id", wid);
  wt.add("time", wtime);
  wt.num("p", wp);
  wt.num("a", wa);
  wt.num("w", ww);
  Val cf, bal, rr;
  if (!cterm.empty()) {
    Frame k;
    k.add("time", ctime);
    k.str("term", cterm);
    k.num("est", cest);
    k.num("se", cse);
    k.num("or", cor);
    cf = k.o;
  }
  if (!bterm.empty()) {
    Frame k;
    k.add("time", btime);
    k.str("term", bterm);
    k.num("base", bbase);
    k.num("raw", braw);
    k.num("adj", badj);
    k.num("smd0", bs0);
    k.num("smd1", bs1);
    bal = k.o;
  }
  if (!rvar.empty()) {
    Frame k;
    k.add("time", rtime);
    k.str("var", rvar);
    k.str("lev", rlev);
    k.num("elig", rel);
    k.num("rate", rrate);
    rr = k.o;
  }
  out = vobj();
  put(out, "per", per.o);
  put(out, "w", wt.o);
  put(out, "coef", cf);
  put(out, "bal", bal);
  put(out, "rr", rr);
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "ndrop", vnum(static_cast<double>(every.size() - n)));
  put(out, "meth", vstr(meth == 1 ? "class" : "logit"));
  put(out, "mono", vbool(mono));
  put(out, "level", vnum(lv));
  return true;
}

}  // namespace vr
