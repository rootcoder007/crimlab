// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// wdlng(), crcar() and gbtrj() (R/pnl.R) and ncvrt() (R/ncv.R) for
// clab_jrun(), in the order of the R code's floating-point operations: a
// sum() of R (long double) is a long double sum here, rowsum() and
// element-wise arithmetic plain doubles. ncvjn() is R only: the core has
// no join of tables. The attributes R adds ("unparsed" of wdlng(),
// "unmatched" of ncvrt()) are not part of a JSON result. A table is an
// object of columns; a column's type is R's: text when it holds a string,
// numbers when it holds a number, logical otherwise.
// Included after jsar.inc (ckstop, cknum, ckarg), japol.inc (rfmt7),
// jdsc.inc (flagj), jcnc.inc (cconc) and jsvy.inc (svymx).

namespace vr {

// A table of the arguments: names, values per column, rows, and each
// column's type (0 logical, 1 numbers, 2 text).
struct Ptab {
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> col;
  std::vector<int> ty;
  std::size_t n = 0;
  int at(const std::string &k) const {
    for (std::size_t j = 0; j < nm.size(); ++j) {
      if (nm[j] == k) return sat<int>(j);
    }
    return -1;
  }
  const std::vector<Val> &operator[](const std::string &k) const { return col[sat<std::size_t>(at(k))]; }
  int type(const std::string &k) const { return ty[sat<std::size_t>(at(k))]; }
};

inline int pnlty(const std::vector<Val> &v) {
  int t = 0;
  for (const Val &e : v) {
    if (e.t == Val::STR) return 2;
    if (e.t == Val::NUM) t = 1;
  }
  return t;
}

// .pnldf(): a data frame, an object of columns of one length.
inline bool pnldf(Ctx &c, const Val &o, const char *what, Ptab &d) {
  d = Ptab();
  bool ok = o.t == Val::OBJ;
  for (std::size_t j = 0; ok && j < o.a.size(); ++j) {
    const Val &e = o.a[j];
    std::vector<Val> v;
    if (e.t == Val::ARR) {
      for (const Val &x : e.a) {
        ok = ok && x.t != Val::ARR && x.t != Val::OBJ;
        v.push_back(x);
      }
    } else if (e.t == Val::OBJ) {
      ok = false;
    } else {
      v.push_back(e);
    }
    if (j == 0) d.n = v.size();
    ok = ok && v.size() == d.n;
    d.nm.push_back(o.k[j]);
    d.ty.push_back(pnlty(v));
    d.col.push_back(std::move(v));
  }
  if (!ok) return ckstop(c, "`%s` must be a data frame", what);
  return true;
}

// .pnltxt(): one piece of text (def when left out and def is given).
inline bool pnltxt(Ctx &c, const char *nm, const char *def, std::string &s) {
  const Val &o = c[nm];
  if (o.t == Val::NUL && def != nullptr) {
    s = def;
    return true;
  }
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::STR) return ckstop(c, "`%s` must be one piece of text", nm);
  s = e->s;
  return true;
}

// The labels of an argument of names (as.character()); false at a null.
inline bool pnlnms(const Val &o, std::vector<std::string> &s) {
  s.clear();
  if (o.t == Val::NUL) return true;
  std::string t;
  if (o.t == Val::ARR) {
    for (const Val &e : o.a) {
      if (!lab(e, t)) return false;
      s.push_back(t);
    }
    return true;
  }
  if (!lab(o, t)) return false;
  s.push_back(t);
  return true;
}

// .pnlcol(): every name a column.
inline bool pnlcol(Ctx &c, const Ptab &d, const std::vector<std::string> &nm, bool ok = true) {
  if (!ok) return ckstop(c, "column names must be text");
  std::string miss;
  std::vector<std::string> seen;
  for (const std::string &k : nm) {
    if (d.at(k) >= 0 || std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
    seen.push_back(k);
    miss += (miss.empty() ? "" : ", ") + k;
  }
  if (!miss.empty()) return ckstop(c, "no column named %s", miss.c_str());
  return true;
}

// "(k) label": true and k.
inline bool pnlisc(const std::string &s, double &k) {
  if (s.size() < 3 || s[0] != '(') return false;
  std::size_t i = 1;
  if (s[i] == '-') ++i;
  std::size_t j = i;
  while (j < s.size() && s[j] >= '0' && s[j] <= '9') ++j;
  if (j == i || j >= s.size() || s[j] != ')') return false;
  if (s.find('\n', j) != std::string::npos) return false;
  k = std::strtod(s.substr(1, j - 1).c_str(), nullptr);
  return true;
}

// .pnlcod() of one value: a number as it is, "(k) label" as k, a number
// written as text as that number, anything else NA.
inline double pcod(const Val &e) {
  if (e.t == Val::NUM) return e.n;
  if (e.t == Val::BOOL) return e.b ? 1.0 : 0.0;
  if (e.t != Val::STR) return NA;
  double k = 0;
  if (pnlisc(e.s, k)) return k;
  const std::string &s = e.s;
  std::size_t i = s.size() && s[0] == '-' ? 1 : 0, j = i;
  while (j < s.size() && s[j] >= '0' && s[j] <= '9') ++j;
  if (j == i) return NA;
  if (j < s.size()) {
    if (s[j] != '.') return NA;
    std::size_t q = j + 1;
    while (q < s.size() && s[q] >= '0' && s[q] <= '9') ++q;
    if (q == j + 1 || q != s.size()) return NA;
  }
  return std::strtod(s.c_str(), nullptr);
}

inline std::vector<double> pcods(const std::vector<Val> &v) {
  std::vector<double> r;
  for (const Val &e : v) r.push_back(pcod(e));
  return r;
}

// A column as R holds it, of type ty: text as text (a number written as
// as.character() writes it), anything else as it is.
inline Val pnlout(const std::vector<Val> &v, int ty) {
  Val o = varr();
  for (const Val &e : v) {
    if (ty == 2 && e.t == Val::NUM) o.a.push_back(vstr(rfmt(e.n)));
    else if (ty == 2 && e.t == Val::BOOL) o.a.push_back(vstr(e.b ? "TRUE" : "FALSE"));
    else o.a.push_back(e);
  }
  return o;
}

// .pnlcodes(): a text column of labelled codes (or empty values) as the
// numbers of the codes; any other column as it is.
inline Val pnlcodes(const std::vector<Val> &v, int ty, bool codes) {
  if (!codes || ty != 2) return pnlout(v, ty);
  double k = 0;
  for (const Val &e : v) {
    if (e.t == Val::NUL || (e.t == Val::STR && e.s.empty())) continue;
    if (e.t != Val::STR || !pnlisc(e.s, k)) return pnlout(v, ty);
  }
  Val o = varr();
  for (const Val &e : v) o.a.push_back(vnum(pcod(e)));
  return o;
}

// .clkey() of one value: its label, a missing value \N.
inline std::string pkey(const Val &e) {
  std::string s;
  if (!lab(e, s)) return "\\N";
  std::string r;
  for (char ch : s) {
    if (ch == '\\') r += "\\\\";
    else if (ch == '\r') r += "\\r";
    else r += ch;
  }
  return r;
}

// .pnlsplit() of one name: the item and the period token, false when the
// name does not have the pattern (the shortest item at the end; the
// longest run of digits at the start).
inline bool pnlsplit(const std::string &nm, const std::string &sep, const std::string &pre, bool end, std::string &item,
                     std::string &tok) {
  const std::string sp = end ? sep + pre : pre;
  auto digits = [](const std::string &s, std::size_t a, std::size_t b) {
    if (a >= b) return false;
    for (std::size_t i = a; i < b; ++i) {
      if (s[i] < '0' || s[i] > '9') return false;
    }
    return true;
  };
  if (end) {
    for (std::size_t L = 1; L < nm.size(); ++L) {
      if (nm.compare(L, sp.size(), sp) != 0 || !digits(nm, L + sp.size(), nm.size())) continue;
      item = nm.substr(0, L);
      tok = nm.substr(L + sp.size());
      return true;
    }
    return false;
  }
  if (nm.compare(0, pre.size(), pre) != 0) return false;
  std::size_t e = pre.size();
  while (e < nm.size() && nm[e] >= '0' && nm[e] <= '9') ++e;
  for (std::size_t q = e; q > pre.size(); --q) {
    if (nm.compare(q, sep.size(), sep) != 0 || q + sep.size() >= nm.size()) continue;
    tok = nm.substr(pre.size(), q - pre.size());
    item = nm.substr(q + sep.size());
    return true;
  }
  return false;
}

// wdlng() (R/pnl.R).

inline bool wdlwide(Ctx &c, const Ptab &d, const std::string &id, const std::string &time,
                    const std::vector<std::string> &keep, const std::string &sep, const std::string &pre, bool end,
                    Val &out) {
  CK(pnlcol(c, d, {time}));
  if (d.type(time) != 1) return ckstop(c, "`time` must name a numeric column");
  const std::vector<Val> &iv = d[id], &tv = d[time];
  std::vector<std::string> key(d.n);
  std::map<std::string, int> kt;
  for (std::size_t i = 0; i < d.n; ++i) {
    key[i] = pkey(iv[i]);
    if (!kt.emplace(key[i] + "\r" + pkey(tv[i]), 0).second) return ckstop(c, "a person has two rows for one period");
  }
  std::map<std::string, std::size_t> first;
  std::vector<std::size_t> u, at(d.n);
  for (std::size_t i = 0; i < d.n; ++i) {
    auto f = first.find(key[i]);
    if (f == first.end()) {
      f = first.emplace(key[i], u.size()).first;
      u.push_back(i);
    }
    at[i] = f->second;
  }
  std::vector<double> tm;
  for (const Val &e : tv) {
    if (e.t == Val::NUM) tm.push_back(e.n);
  }
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  out = vobj();
  std::vector<std::string> fixed = keep;
  fixed.insert(fixed.begin(), id);
  for (const std::string &k : fixed) {
    std::vector<Val> v;
    for (std::size_t i : u) v.push_back(d[k][i]);
    put(out, k.c_str(), pnlout(v, d.type(k)));
  }
  fixed.push_back(time);
  for (std::size_t j = 0; j < d.nm.size(); ++j) {
    if (std::find(fixed.begin(), fixed.end(), d.nm[j]) != fixed.end()) continue;
    for (double s : tm) {
      std::vector<Val> v(u.size());
      for (std::size_t i = 0; i < d.n; ++i) {
        if (tv[i].t == Val::NUM && tv[i].n == s) v[at[i]] = d.col[j][i];
      }
      const std::string ts = rfmt(s);
      const std::string nm = end ? d.nm[j] + sep + pre + ts : pre + ts + sep + d.nm[j];
      put(out, nm.c_str(), pnlout(v, d.ty[j]));
    }
  }
  return true;
}

bool wdlng(Ctx &c, Val &out) {
  int pos = 0;
  CK(ckarg(c, "pos", {"end", "start"}, pos));
  bool lng = true, codes = true;
  CK(flagj(c, "long", true, lng));
  CK(flagj(c, "codes", true, codes));
  Ptab d;
  CK(pnldf(c, c["d"], "d", d));
  std::string id, sep, pre, time;
  CK(pnltxt(c, "id", nullptr, id));
  std::vector<std::string> keep, ik;
  const bool kok = pnlnms(c["keep"], keep);
  ik = keep;
  ik.insert(ik.begin(), id);
  CK(pnlcol(c, d, ik, kok));
  CK(pnltxt(c, "sep", "_", sep));
  CK(pnltxt(c, "prefix", "CY", pre));
  CK(pnltxt(c, "time", "time", time));
  if (!lng) return wdlwide(c, d, id, time, keep, sep, pre, pos == 0, out);
  std::vector<std::size_t> src;
  std::vector<std::string> item;
  std::vector<double> tk;
  for (std::size_t j = 0; j < d.nm.size(); ++j) {
    if (std::find(ik.begin(), ik.end(), d.nm[j]) != ik.end()) continue;
    std::string it, tok;
    if (!pnlsplit(d.nm[j], sep, pre, pos == 0, it, tok)) continue;
    src.push_back(j);
    item.push_back(it);
    tk.push_back(std::strtod(tok.c_str(), nullptr));
  }
  if (src.empty()) {
    const std::string f = pos == 0 ? "<item>" + sep + pre + "<period>" : pre + "<period>" + sep + "<item>";
    return ckstop(c, "no column name has the form %s", f.c_str());
  }
  for (std::size_t a = 0; a < src.size(); ++a) {
    for (std::size_t b = a + 1; b < src.size(); ++b) {
      if (item[a] == item[b] && tk[a] == tk[b]) return ckstop(c, "two columns hold one item for one period");
    }
  }
  for (const std::string &it : item) {
    if (it == id || it == time || std::find(keep.begin(), keep.end(), it) != keep.end()) {
      return ckstop(c, "an item has the name of `id`, `time` or a `keep` column");
    }
  }
  std::vector<double> tm = tk;
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t n = d.n, k = tm.size();
  out = vobj();
  std::vector<Val> iv, tv;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t s = 0; s < k; ++s) {
      iv.push_back(d[id][i]);
      tv.push_back(vnum(tm[s]));
    }
  }
  put(out, id.c_str(), pnlout(iv, d.type(id)));
  put(out, time.c_str(), pnlout(tv, 1));
  for (const std::string &kc : keep) {
    std::vector<Val> v;
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t s = 0; s < k; ++s) v.push_back(d[kc][i]);
    }
    put(out, kc.c_str(), pnlcodes(v, d.type(kc), codes));
  }
  std::vector<std::string> done;
  for (std::size_t a = 0; a < src.size(); ++a) {
    if (std::find(done.begin(), done.end(), item[a]) != done.end()) continue;
    done.push_back(item[a]);
    std::vector<Val> v(n * k);
    int ty = 0;
    for (std::size_t b = a; b < src.size(); ++b) {
      if (item[b] != item[a]) continue;
      const std::size_t s = sat<std::size_t>(std::lower_bound(tm.begin(), tm.end(), tk[b]) - tm.begin());
      // .pnlcodes() of each period's column, then the merge
      // (text made numbers by it has no text left)
      const Val cv = pnlcodes(d.col[src[b]], d.ty[src[b]], codes);
      ty = std::max(ty, d.ty[src[b]] == 2 && pnlty(cv.a) != 2 ? 1 : d.ty[src[b]]);
      for (std::size_t i = 0; i < n; ++i) v[i * k + s] = cv.a[i];
    }
    put(out, item[a].c_str(), pnlout(v, ty));
  }
  return true;
}

// crcar() (R/pnl.R).

// .crcin(): the person-period rows, by person (first appearance) and
// time; idv the first id value of each person, idty its column's type.
struct Pp {
  std::vector<Val> idv;
  int idty = 0;
  std::vector<int> p;
  std::vector<double> t, y;
  int np = 0;
};

inline bool crcin(Ctx &c, Pp &a) {
  Ptab d;
  CK(pnldf(c, c["d"], "d", d));
  std::string id, y, time;
  CK(pnltxt(c, "id", nullptr, id));
  CK(pnltxt(c, "y", nullptr, y));
  CK(pnltxt(c, "time", "time", time));
  CK(pnlcol(c, d, {id, time, y}));
  const std::vector<Val> &tv = d[time], &yv = d[y], &iv = d[id];
  bool ok = d.type(time) == 1;
  for (const Val &e : tv) ok = ok && e.t == Val::NUM && std::isfinite(e.n);
  if (!ok) return ckstop(c, "`time` must name a column of numbers, none missing");
  const std::vector<double> v = pcods(yv);
  bool bad = false;
  for (std::size_t i = 0; i < d.n; ++i) {
    if (std::isnan(v[i])) {
      const Val &e = yv[i];
      bad = bad || (d.type(y) != 1 && e.t == Val::STR && !e.s.empty());
    } else {
      bad = bad || v[i] < 0 || !std::isfinite(v[i]);
    }
  }
  if (bad) return ckstop(c, "`y` must name a column of counts from 0, or NA");
  std::map<std::string, int> kt;
  std::map<std::string, int> who;
  std::vector<int> p(d.n);
  a = Pp();
  a.idty = d.type(id);
  for (std::size_t i = 0; i < d.n; ++i) {
    const std::string k = pkey(iv[i]);
    if (!kt.emplace(k + "\r" + rfmt(tv[i].n), 0).second) return ckstop(c, "a person has two rows for one period");
    auto f = who.find(k);
    if (f == who.end()) {
      f = who.emplace(k, a.np++).first;
      a.idv.push_back(iv[i]);
    }
    p[i] = f->second;
  }
  std::vector<std::size_t> o(d.n);
  for (std::size_t i = 0; i < d.n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t z) {
    return p[x] != p[z] ? p[x] < p[z] : tv[x].n < tv[z].n;
  });
  for (std::size_t i : o) {
    a.p.push_back(p[i]);
    a.t.push_back(tv[i].n);
    a.y.push_back(v[i]);
  }
  return true;
}

// R's sum(): a long double sum, rounded to a double.
inline double plsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// .crc1(): the 13 measures of one person.
inline void crc1(const std::vector<double> &t0, const std::vector<double> &v0, double k, double chr, double *m) {
  std::vector<double> t, v, of;
  for (std::size_t i = 0; i < t0.size(); ++i) {
    if (std::isnan(v0[i])) continue;
    t.push_back(t0[i]);
    v.push_back(v0[i]);
  }
  for (int j = 0; j < 13; ++j) m[j] = NA;
  const std::size_t n = t.size();
  m[0] = static_cast<double>(n);
  if (!n) return;
  for (std::size_t i = 0; i < n; ++i) {
    if (v[i] > 0) of.push_back(t[i]);
  }
  const double tot = plsum(v);
  m[1] = t[0];
  m[2] = t[n - 1];
  m[8] = tot;
  if (of.empty()) {
    m[3] = 0;
    m[7] = 0;
    m[11] = 0;
    m[12] = 0;
    return;
  }
  const std::size_t na = of.size();
  const double lo = of[na - 1];
  double after = 0;
  for (double e : t) after += e > lo;
  m[3] = 1;
  m[4] = of[0];
  m[5] = lo;
  m[6] = lo - of[0];
  m[7] = static_cast<double>(na);
  m[9] = tot / static_cast<double>(na);
  if (na > 1) {
    double g = of[1] - of[0];
    for (std::size_t i = 2; i < na; ++i) g = std::max(g, of[i] - of[i - 1]);
    m[10] = g;
  }
  m[11] = tot >= chr ? 1 : 0;
  m[12] = after >= k ? 1 : 2;
}

// .crcpop(): one row per period.
inline Val crcpop(const Pp &a) {
  std::vector<double> t, v;
  std::vector<int> ev;
  int last = -1, run = 0;
  for (std::size_t i = 0; i < a.y.size(); ++i) {
    if (std::isnan(a.y[i])) continue;
    if (a.p[i] != last) run = 0;
    last = a.p[i];
    run = std::max(run, a.y[i] > 0 ? 1 : 0);
    t.push_back(a.t[i]);
    v.push_back(a.y[i]);
    ev.push_back(run);
  }
  std::vector<double> tm = t;
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t G = tm.size();
  std::vector<double> n(G, 0), off(G, 0), sy(G, 0), cu(G, 0), prev(G), cum(G), lam(G), rate(G);
  for (std::size_t i = 0; i < t.size(); ++i) {
    const std::size_t g = sat<std::size_t>(std::lower_bound(tm.begin(), tm.end(), t[i]) - tm.begin());
    n[g] += 1;
    off[g] += v[i] > 0;
    sy[g] += v[i];
    cu[g] += ev[i];
  }
  for (std::size_t g = 0; g < G; ++g) {
    prev[g] = off[g] / n[g];
    cum[g] = cu[g] / n[g];
    lam[g] = off[g] > 0 ? sy[g] / off[g] : NA;
    rate[g] = sy[g] / n[g];
  }
  Frame f;
  f.num("time", tm);
  f.num("n", n);
  f.num("off", off);
  f.num("prev", prev);
  f.num("cum", cum);
  f.num("lambda", lam);
  f.num("rate", rate);
  return f.o;
}

bool crcar(Ctx &c, Val &out) {
  Pp a;
  CK(crcin(c, a));
  for (double v : a.y) {
    if (!std::isnan(v) && v != std::floor(v)) return ckstop(c, "`y` must name a column of counts from 0, or NA");
  }
  Nv kv, cv, tp;
  CK(cknumd(c, "k", 3, kv, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "chr", 5, cv, 1));
  if (c.has("top")) {
    CK(cknum(c, c["top"], "top", tp, false, -HUGE_VAL, 1, true));
  } else {
    tp.v = {0.05, 0.1, 0.2};
  }
  const double k = kv[0], chr = cv[0];
  const std::size_t np = sat<std::size_t>(a.np);
  std::vector<std::vector<double>> m(13, std::vector<double>(np));
  std::vector<std::vector<double>> pt(np), py(np);
  for (std::size_t i = 0; i < a.p.size(); ++i) {
    pt[sat<std::size_t>(a.p[i])].push_back(a.t[i]);
    py[sat<std::size_t>(a.p[i])].push_back(a.y[i]);
  }
  std::vector<double> tot, act, chs;
  double off = 0, nchr = 0;
  for (std::size_t i = 0; i < np; ++i) {
    double r[13];
    crc1(pt[i], py[i], k, chr, r);
    for (int j = 0; j < 13; ++j) m[sat<std::size_t>(j)][i] = r[j];
    if (r[0] > 0) tot.push_back(r[8]);
    if (!std::isnan(r[7])) act.push_back(r[7]);
    if (r[3] == 1) off += 1;
    if (r[11] == 1) {
      nchr += 1;
      chs.push_back(r[8]);
    }
  }
  static const char *const st[] = {"never", "desisted", "active"};
  Val ever = varr(), chron = varr(), stat = varr();
  for (std::size_t i = 0; i < np; ++i) {
    ever.a.push_back(std::isnan(m[3][i]) ? Val() : vbool(m[3][i] == 1));
    chron.a.push_back(std::isnan(m[11][i]) ? Val() : vbool(m[11][i] == 1));
    stat.a.push_back(std::isnan(m[12][i]) ? Val() : vstr(st[sat<std::size_t>(m[12][i])]));
  }
  Frame f;
  f.add("id", pnlout(a.idv, a.idty));
  static const char *const cn[] = {"nobs", "first", "last", "", "onset", "lastoff", "career",
                                   "active", "total", "lambda", "gap"};
  for (int j = 0; j < 11; ++j) {
    if (j == 3) f.add("ever", ever);
    else f.num(cn[j], m[sat<std::size_t>(j)]);
  }
  f.add("chronic", chron);
  f.add("status", stat);
  const double stot = plsum(tot);
  Val top, gini = Val();
  double gv = NA;
  if (stot > 0) {
    Val in = vobj();
    Val xa = varr(), fa = varr();
    for (double e : tot) xa.a.push_back(vnum(e));
    for (double e : tp.v) fa.a.push_back(vnum(e));
    put(in, "x", xa);
    put(in, "fracs", fa);
    put(in, "nsim", vnum(0));
    Ctx s{c.fn, &in, std::string(), {}};
    Val x;
    if (!cconc(s, x)) {
      c.err = s.err;
      return false;
    }
    for (const std::string &w : s.warn) c.warn.push_back(w);
    top = vget(x, "top");
    gv = num1(vget(vget(x, "stat"), "gini"), NA);
  }
  const double ps = static_cast<double>(tot.size());
  double sv[8] = {ps, off, off / ps, stot / plsum(act), stot / off, nchr, plsum(chs) / stot, gv};
  for (double &e : sv) {
    if (!std::isfinite(e)) e = NA;
  }
  static const char *const sn[] = {"persons", "offenders", "prev", "lambda", "mean", "chronic", "chrshare", "gini"};
  out = vobj();
  put(out, "per", f.o);
  put(out, "pop", crcpop(a));
  put(out, "top", top);
  put(out, "stat", nvec(8, sn, sv));
  put(out, "k", vnum(k));
  return true;
}

// ncvrt() (R/ncv.R).

// The type-of-crime codes of BJS (.ncvtoc in R/ncv.R).
struct Toc {
  const char *nm;
  std::vector<int> cd;
};
inline const std::vector<Toc> &ncvtoc() {
  static const std::vector<Toc> t = {
      {"violent", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20}},
      {"rsa", {1, 2, 3, 4, 15, 16, 18, 19}},
      {"robbery", {5, 6, 7, 8, 9, 10}},
      {"aggasl", {11, 12, 13}},
      {"smpasl", {14, 17, 20}},
      {"vxsa", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 18, 19}},
      {"ptheft", {21, 22, 23}},
      {"personal", {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23}},
      {"property", {31, 32, 33, 40, 41, 54, 55, 56, 57, 58, 59}},
      {"burglary", {31, 32, 33}},
      {"mvt", {40, 41}},
      {"theft", {54, 55, 56, 57, 58, 59}}};
  return t;
}

// .ncvtype(): the codes of `type` and whether they are personal crimes.
inline bool ncvtype(Ctx &c, std::vector<double> &cd, bool &pers) {
  const Val &o = c["type"];
  const Val *s = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  const std::vector<Toc> &t = ncvtoc();
  if (o.t == Val::NUL || s->t == Val::STR) {
    const std::string v = o.t == Val::NUL ? "violent" : s->s;
    int hit = -1, part = 0;
    for (std::size_t i = 0; i < t.size(); ++i) {
      if (v == t[i].nm) hit = sat<int>(i);
    }
    for (std::size_t i = 0; hit < 0 && !v.empty() && i < t.size(); ++i) {
      if (std::string(t[i].nm).compare(0, v.size(), v) == 0) ++part;
    }
    for (std::size_t i = 0; hit < 0 && part == 1 && i < t.size(); ++i) {
      if (std::string(t[i].nm).compare(0, v.size(), v) == 0) hit = sat<int>(i);
    }
    if (hit < 0) {
      std::string q;
      for (std::size_t i = 0; i < t.size(); ++i) q += std::string(i ? ", \"" : "\"") + t[i].nm + "\"";
      return ckstop(c, "`type` must be one of %s, or type-of-crime codes", q.c_str());
    }
    cd.assign(t[sat<std::size_t>(hit)].cd.begin(), t[sat<std::size_t>(hit)].cd.end());
  } else {
    Nv d;
    CK(cknum(c, o, "type", d, false, 1, HUGE_VAL, false, true));
    cd = d.v;
  }
  bool lo = true, hi = true;
  for (double e : cd) {
    lo = lo && e <= 23;
    hi = hi && e >= 31;
  }
  if (!lo && !hi) return ckstop(c, "`type` mixes personal (1 to 23) and property codes (31 on)");
  pers = lo;
  return true;
}

// .ncvtab(): a table with the columns nm.
inline bool ncvtab(Ctx &c, const char *what, const std::vector<std::string> &nm, Ptab &d) {
  CK(pnldf(c, c[what], what, d));
  std::string miss;
  std::vector<std::string> seen;
  for (const std::string &k : nm) {
    if (d.at(k) >= 0 || std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
    seen.push_back(k);
    miss += (miss.empty() ? "" : ", ") + k;
  }
  if (!miss.empty()) return ckstop(c, "`%s` has no column %s", what, miss.c_str());
  return true;
}

// .ncvkey(): text keys of the columns ks (YEARQ as the number it holds).
inline std::vector<std::string> ncvkey(const Ptab &d, const std::vector<std::string> &ks) {
  std::vector<std::string> r(d.n);
  for (std::size_t q = 0; q < ks.size(); ++q) {
    const std::vector<Val> &v = d[ks[q]];
    for (std::size_t i = 0; i < d.n; ++i) {
      std::string s;
      if (ks[q] == "YEARQ") {
        const double y = pcod(v[i]);
        s = std::isnan(y) ? "\\N" : pkey(vnum(y));
      } else {
        s = pkey(v[i]);
      }
      r[i] += (q ? "\r" : "") + s;
    }
  }
  return r;
}

bool ncvrt(Ctx &c, Val &out) {
  Nv capv;
  CK(cknumd(c, "cap", 10, capv, 6, HUGE_VAL, false, true));
  bool abroad = false;
  CK(flagj(c, "abroad", false, abroad));
  std::vector<double> cd;
  bool pers = true;
  CK(ncvtype(c, cd, pers));
  std::string by;
  const bool hasby = c.has("by");
  if (hasby) CK(pnltxt(c, "by", nullptr, by));
  std::vector<std::string> in = {"IDHH", "IDPER", "YEARQ", "WGTVICCY", "V4016", "V4017", "V4018", "V4019", "V4529"};
  if (!abroad) in.push_back("V4022");
  Ptab inc, pop;
  CK(ncvtab(c, "inc", in, inc));
  const std::vector<std::string> ks = {pers ? "IDPER" : "IDHH", "YEARQ"};
  const std::string wn = pers ? "WGTPERCY" : "WGTHHCY";
  std::vector<std::string> pn = {ks[0], ks[1], wn, "V2117", "V2118"};
  if (hasby) pn.push_back(by);
  CK(ncvtab(c, "pop", pn, pop));
  // the series count (.ncvinc())
  const double cap = capv[0];
  const std::vector<double> v16 = pcods(inc["V4016"]), v17 = pcods(inc["V4017"]), v18 = pcods(inc["V4018"]),
                            v19 = pcods(inc["V4019"]), wv = pcods(inc["WGTVICCY"]), toc = pcods(inc["V4529"]);
  const std::vector<double> loc = abroad ? std::vector<double>() : pcods(inc["V4022"]);
  std::vector<double> nser(inc.n), wser(inc.n);
  std::vector<int> keep(inc.n);
  for (std::size_t i = 0; i < inc.n; ++i) {
    const bool one = v17[i] == 1 || v17[i] == 8 || v18[i] == 2 || v18[i] == 8 || v19[i] == 1 || v19[i] == 8;
    double n = v16[i];
    if (n == 997 || n == 998) n = NA;
    if (!std::isnan(n)) n = std::fmin(n, cap);
    if (std::isnan(n)) n = 6;
    nser[i] = one ? 1 : n;
    wser[i] = wv[i] * nser[i];
    keep[i] = std::find(cd.begin(), cd.end(), toc[i]) != cd.end() && (abroad || loc[i] != 1);
  }
  const std::vector<double> w = pcods(pop[wn]), yq = pcods(pop["YEARQ"]);
  std::vector<std::size_t> pos;
  for (std::size_t i = 0; i < pop.n; ++i) {
    if (!std::isnan(w[i]) && w[i] > 0) pos.push_back(i);
  }
  // .ncvsum(): the incidents of each interview of positive weight
  const std::vector<std::string> ki = ncvkey(inc, ks), kp = ncvkey(pop, ks);
  std::map<std::string, std::size_t> at;
  for (std::size_t q = 0; q < pos.size(); ++q) at.emplace(kp[pos[q]], q);
  std::vector<double> sn(pos.size(), 0.0), sw(pos.size(), 0.0);
  double nout = 0;
  for (std::size_t i = 0; i < inc.n; ++i) {
    if (!keep[i]) continue;
    const auto f = at.find(ki[i]);
    if (f == at.end()) {
      nout += 1;
      continue;
    }
    sn[f->second] = sn[f->second] + nser[i];
    sw[f->second] = sw[f->second] + wser[i];
  }
  (void)nout;
  std::vector<double> yr(pos.size()), ys;
  for (std::size_t q = 0; q < pos.size(); ++q) yr[q] = std::floor(yq[pos[q]]);
  if (c.has("year")) {
    Nv d;
    CK(cknum(c, c["year"], "year", d, false));
    ys = d.v;
  } else {
    for (double e : yr) {
      if (!std::isnan(e)) ys.push_back(e);
    }
    std::sort(ys.begin(), ys.end());
    ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  }
  std::vector<std::string> g(pos.size());
  if (hasby) {
    for (std::size_t q = 0; q < pos.size(); ++q) {
      std::string s;
      g[q] = lab(pop[by][pos[q]], s) ? s : "(missing)";
    }
  }
  std::vector<double> oy, orate, ose, olo, ohi, ocv, onv, on, odf;
  std::vector<std::string> og;
  std::vector<int> ofl;
  for (double t : ys) {
    std::vector<std::size_t> u;
    for (std::size_t q = 0; q < pos.size(); ++q) {
      if (yr[q] == t) u.push_back(q);
    }
    if (u.empty()) return ckstop(c, "no interview of positive weight in %s", rfmt7(t).c_str());
    Val a = vobj(), yv = varr(), ww = varr(), sv = varr(), pv = varr(), bv = varr();
    for (std::size_t q : u) {
      std::string s1, s2;
      lab(pop["V2117"][pos[q]], s1);
      lab(pop["V2118"][pos[q]], s2);
      yv.a.push_back(vnum(sw[q] / w[pos[q]]));
      ww.a.push_back(vnum(w[pos[q]]));
      sv.a.push_back(pop["V2117"][pos[q]].t == Val::NUL ? Val() : vstr(s1));
      pv.a.push_back(pop["V2118"][pos[q]].t == Val::NUL ? Val() : vstr(s2));
      bv.a.push_back(vstr(g[q]));
    }
    put(a, "y", yv);
    put(a, "w", ww);
    put(a, "strata", sv);
    put(a, "psu", pv);
    put(a, "stat", vstr("mean"));
    if (hasby) put(a, "by", bv);
    if (c.has("level")) put(a, "level", c["level"]);
    Ctx s{c.fn, &a, std::string(), {}};
    Val x;
    if (!svymx(s, x)) {
      c.err = s.err;
      return false;
    }
    for (const std::string &m : s.warn) c.warn.push_back(m);
    const Val &e = vget(x, "est");
    const Val &dom = vget(e, "dom");
    for (std::size_t r = 0; r < vlen(dom); ++r) {
      auto cell = [&](const char *k) { return num1(vget(e, k).t == Val::ARR ? vget(e, k).a[r] : vget(e, k), NA); };
      std::string dl;
      if (hasby) lab(dom.t == Val::ARR ? dom.a[r] : dom, dl);
      long double nv = 0;
      for (std::size_t q : u) {
        if (!hasby || g[q] == dl) nv += sn[q];
      }
      const double cv = cell("cv");
      oy.push_back(t);
      og.push_back(dl);
      orate.push_back(1000 * cell("est"));
      ose.push_back(1000 * cell("se"));
      olo.push_back(1000 * cell("lo"));
      ohi.push_back(1000 * cell("hi"));
      ocv.push_back(cv);
      onv.push_back(static_cast<double>(nv));
      on.push_back(cell("n"));
      odf.push_back(cell("df"));
      ofl.push_back(!(cv <= 30) || static_cast<double>(nv) <= 10);
    }
  }
  Frame f;
  f.num("year", oy);
  if (hasby) f.str("group", og);
  f.num("rate", orate);
  f.num("se", ose);
  f.num("lo", olo);
  f.num("hi", ohi);
  f.num("cv", ocv);
  f.num("nvic", onv);
  f.num("n", on);
  f.num("df", odf);
  f.lgl("flag", ofl.data(), ofl.size());
  out = f.o;
  return true;
}

// gbtrj() (R/pnl.R).

// .gbdat(): the observed periods and the design.
struct Gb {
  int model = 0;  // poisson, zip, logit, cnorm
  std::vector<double> y, t, tm;
  std::vector<std::vector<double>> X;  // columns: the powers of x
  std::vector<int> pi;                 // the person (from 0) of each period
  std::vector<int> who;                // the persons with a period observed
  int n = 0, q = 1;
  double lo = 0, hi = 0, ce = 0, sc = 1, cst = 0;
};

struct Gpar {
  std::vector<std::vector<double>> b;  // b[j]: the coefficients of group j
  std::vector<double> g, pi;
  double phi = 0;
};

inline std::vector<std::vector<double>> gbx(const std::vector<double> &x, int deg) {
  std::vector<std::vector<double>> X(sat<std::size_t>(deg) + 1, std::vector<double>(x.size(), 1.0));
  for (std::size_t p = 1; p < X.size(); ++p) {
    for (std::size_t i = 0; i < x.size(); ++i) X[p][i] = X[p - 1][i] * x[i];
  }
  return X;
}

inline std::vector<double> gbeta(const std::vector<std::vector<double>> &X, const std::vector<double> &b) {
  std::vector<double> e(X[0].size());
  for (std::size_t i = 0; i < e.size(); ++i) e[i] = X[0][i] * b[0];
  for (std::size_t p = 1; p < X.size(); ++p) {
    for (std::size_t i = 0; i < e.size(); ++i) e[i] = e[i] + X[p][i] * b[p];
  }
  return e;
}

inline double gbl1p(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }

// log(pnorm(u)): R's pnorm(u, log.p = TRUE), by erfc, and far in the
// lower tail by the asymptotic series of the Mills ratio.
inline double gblphi(double u) {
  if (u > -37) return std::log(clab_pnorm(u));
  const double z = 1 / (u * u);
  double s = 1, t = 1;
  for (int k = 1; k <= 12; ++k) {
    t = -t * (2 * k - 1) * z;
    s += t;
  }
  return -0.5 * u * u - 0.918938533204672742 - std::log(-u) + std::log(s);
}

struct Gobs {
  std::vector<double> l, g1, h11, g2, h22, h12;
};

// .gbobs(): each period's log-density and its derivatives.
inline Gobs gbobs(const Gb &m, const std::vector<double> &eta, double z) {
  const std::size_t n = eta.size();
  Gobs o;
  o.l.resize(n);
  o.g1.resize(n);
  o.h11.resize(n);
  if (m.model == 1 || m.model == 3) {
    o.g2.resize(n);
    o.h22.resize(n);
    o.h12.resize(n);
  }
  const double om = 1 / (1 + std::exp(-z)), sg = std::exp(z);
  for (std::size_t i = 0; i < n; ++i) {
    const double y = m.y[i], e = eta[i];
    if (m.model == 0) {
      const double la = std::exp(e);
      o.l[i] = y * e - la;
      o.g1[i] = y - la;
      o.h11[i] = -la;
    } else if (m.model == 2) {
      const double p = 1 / (1 + std::exp(-e));
      o.l[i] = y * e - gbl1p(e);
      o.g1[i] = y - p;
      o.h11[i] = -p * (1 - p);
    } else if (m.model == 1) {
      const double la = std::exp(e), s = z + la, a = 1 / (1 + std::exp(-s)), b = 1 / (1 + std::exp(s));
      if (y == 0) {
        o.l[i] = std::max(z, -la) + std::log1p(std::exp(-std::fabs(s))) - gbl1p(z);
        o.g1[i] = -la * b;
        o.h11[i] = -la * b + la * la * a * b;
        o.g2[i] = a - om;
        o.h22[i] = a * b - om * (1 - om);
        o.h12[i] = la * a * b;
      } else {
        o.l[i] = y * e - la - gbl1p(z);
        o.g1[i] = y - la;
        o.h11[i] = -la;
        o.g2[i] = -om;
        o.h22[i] = -om * (1 - om);
        o.h12[i] = 0;
      }
    } else {
      const double w = (y - e) / sg;
      const bool lt = y <= m.lo, rt = y >= m.hi;
      if (lt || rt) {
        const double u = lt ? (m.lo - e) / sg : (e - m.hi) / sg, lp = gblphi(u);
        const double r = std::exp(-0.5 * u * u - 0.918938533204672742 - lp), sgn = lt ? -1.0 : 1.0;
        o.l[i] = lp;
        o.g1[i] = sgn * r / sg;
        o.h11[i] = -r * (u + r) / (sg * sg);
        o.g2[i] = -u * r;
        o.h22[i] = u * r - u * u * r * (u + r);
        o.h12[i] = sgn * (u * r * (u + r) / sg - r / sg);
      } else {
        o.l[i] = -z - 0.5 * w * w - 0.918938533204672742;
        o.g1[i] = w / sg;
        o.h11[i] = -1 / (sg * sg);
        o.g2[i] = w * w - 1;
        o.h22[i] = -2 * w * w;
        o.h12[i] = -2 * w / sg;
      }
    }
  }
  return o;
}

inline double gbz(const Gb &m, const Gpar &p, std::size_t j) {
  return m.model == 1 ? p.g[j] : (m.model == 3 ? p.phi : 0.0);
}

// Sums of products, as R's sum() of an element-wise product.
inline double gbs(const std::vector<double> &a, const std::vector<double> &b) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return static_cast<double>(s);
}
inline double gbs(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &c2) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i] * c2[i];
  return static_cast<double>(s);
}
inline double gbs(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &c2,
                  const std::vector<double> &d) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i] * c2[i] * d[i];
  return static_cast<double>(s);
}

// .gbe(): the posterior probabilities tau (n x k, by person) and the
// log-likelihood without its constant.
inline double gbe(const Gb &m, const Gpar &p, std::vector<std::vector<double>> &tau) {
  const std::size_t k = p.pi.size(), n = sat<std::size_t>(m.n);
  std::vector<std::vector<double>> a(k, std::vector<double>(n, 0.0));
  for (std::size_t j = 0; j < k; ++j) {
    const Gobs o = gbobs(m, gbeta(m.X, p.b[j]), gbz(m, p, j));
    std::vector<double> rs(n, 0.0);
    for (std::size_t i = 0; i < o.l.size(); ++i) rs[sat<std::size_t>(m.pi[i])] += o.l[i];
    const double lp = std::log(p.pi[j]);
    for (std::size_t i = 0; i < n; ++i) a[j][i] = lp + rs[i];
  }
  tau.assign(k, std::vector<double>(n));
  long double ll = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double mx = a[0][i];
    for (std::size_t j = 1; j < k; ++j) mx = std::fmax(mx, a[j][i]);
    long double s = 0;
    for (std::size_t j = 0; j < k; ++j) {
      tau[j][i] = std::exp(a[j][i] - mx);
      s += tau[j][i];
    }
    const double sd = static_cast<double>(s);
    for (std::size_t j = 0; j < k; ++j) tau[j][i] = tau[j][i] / sd;
    ll += mx + std::log(sd);
  }
  return static_cast<double>(ll);
}

// .gbsolve(): A x = b by Gaussian elimination with partial pivoting.
inline bool gbsolve(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double> &x) {
  const std::size_t n = b.size();
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t p = c;
    for (std::size_t r = c; r < n; ++r) {
      if (!std::isfinite(A[r][c])) return false;
      if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
    }
    if (std::fabs(A[p][c]) < 1e-300) return false;
    if (p != c) {
      std::swap(A[c], A[p]);
      std::swap(b[c], b[p]);
    }
    for (std::size_t r = c + 1; r < n; ++r) {
      const double f = A[r][c] / A[c][c];
      for (std::size_t s = c; s < n; ++s) A[r][s] = A[r][s] - f * A[c][s];
      b[r] = b[r] - f * b[c];
    }
  }
  x.assign(n, 0.0);
  for (std::size_t r = n; r-- > 0;) {
    double v = b[r];
    for (std::size_t s = r + 1; s < n; ++s) v = v - A[r][s] * x[s];
    x[r] = v / A[r][r];
  }
  for (double e : x) {
    if (!std::isfinite(e)) return false;
  }
  return true;
}

// The weights of group j on the periods.
inline std::vector<double> gbw(const Gb &m, const std::vector<std::vector<double>> &tau, std::size_t j) {
  std::vector<double> w(m.y.size());
  for (std::size_t i = 0; i < w.size(); ++i) w[i] = tau[j][sat<std::size_t>(m.pi[i])];
  return w;
}

// .gbq(): the weighted log-likelihood of group j at th, with gradient g
// and Hessian h when asked.
inline double gbq(const Gb &m, const Gpar &p, std::size_t j, const std::vector<double> &th,
                  const std::vector<double> &w, std::vector<double> *g, std::vector<std::vector<double>> *h,
                  Gobs *keep = nullptr) {
  const std::size_t q = sat<std::size_t>(m.q);
  const double z = m.model == 1 ? th[q] : gbz(m, p, j);
  const Gobs o = gbobs(m, gbeta(m.X, std::vector<double>(th.begin(), th.begin() + sat<std::ptrdiff_t>(q))), z);
  const double val = gbs(w, o.l);
  if (keep) *keep = o;
  if (!g) return val;
  const bool zp = m.model == 1;
  const std::size_t np = q + (zp ? 1 : 0);
  g->assign(np, 0.0);
  h->assign(np, std::vector<double>(np, 0.0));
  for (std::size_t a = 0; a < q; ++a) {
    (*g)[a] = gbs(w, o.g1, m.X[a]);
    for (std::size_t s = 0; s < q; ++s) (*h)[a][s] = gbs(w, o.h11, m.X[a], m.X[s]);
    if (zp) {
      (*h)[a][np - 1] = gbs(w, o.h12, m.X[a]);
      (*h)[np - 1][a] = (*h)[a][np - 1];
    }
  }
  if (zp) {
    (*g)[np - 1] = gbs(w, o.g2);
    (*h)[np - 1][np - 1] = gbs(w, o.h22);
  }
  return val;
}

// .gbhalf(): th - t st for the largest t of 1, 1/2, ..., 2^-30 whose value
// is not below q0; th when none is.
template <class F>
inline std::vector<double> gbhalf(F f, const std::vector<double> &th, const std::vector<double> *st, double q0) {
  if (!st) return th;
  double t = 1;
  for (int i = 0; i <= 30; ++i) {
    std::vector<double> v(th.size());
    for (std::size_t a = 0; a < v.size(); ++a) v[a] = th[a] - t * (*st)[a];
    const double fv = f(v);
    if (!std::isnan(fv) && fv >= q0) return v;
    t = t / 2;
  }
  return th;
}

// .gbnd(): -h positive definite, its Cholesky factor with positive pivots.
inline bool gbnd(const std::vector<std::vector<double>> &h) {
  const std::size_t n = h.size();
  std::vector<std::vector<double>> L(n, std::vector<double>(n, 0.0));
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t i = j; i < n; ++i) {
      double s = -h[i][j];
      for (std::size_t a = 0; a < j; ++a) s = s - L[i][a] * L[j][a];
      if (i == j) {
        if (!(s > 0)) return false;
        L[j][j] = std::sqrt(s);
      } else {
        L[i][j] = s / L[j][j];
      }
    }
  }
  return true;
}

// .gbstep(): h st = g, with h - c I in place of h for "zip" where -h is
// not positive definite.
inline bool gbstep(std::vector<std::vector<double>> h, const std::vector<double> &g, bool zip,
                   std::vector<double> &st) {
  const std::size_t n = g.size();
  bool fin = true;
  for (const std::vector<double> &r : h) {
    for (double e : r) fin = fin && std::isfinite(e);
  }
  if (zip && fin) {
    double c = 0, dm = 0;
    for (std::size_t a = 0; a < n; ++a) dm = std::fmax(dm, std::fabs(h[a][a]));
    for (int i = 0; i <= 60; ++i) {
      std::vector<std::vector<double>> hc = h;
      for (std::size_t a = 0; a < n; ++a) hc[a][a] = h[a][a] - c;
      if (gbnd(hc)) break;
      c = i == 0 ? 1e-4 * std::fmax(dm, 1.0) : 10 * c;
    }
    for (std::size_t a = 0; a < n; ++a) h[a][a] = h[a][a] - c;
  }
  return gbsolve(h, g, st);
}

// .gbm(): the M-step; true when a group took no step although the step
// promised more than tol.
inline bool gbm(const Gb &m, Gpar &p, const std::vector<std::vector<double>> &tau, double tol) {
  const std::size_t k = tau.size(), q = sat<std::size_t>(m.q);
  for (std::size_t j = 0; j < k; ++j) {
    long double s = 0;
    for (double e : tau[j]) s += e;
    p.pi[j] = static_cast<double>(s) / m.n;
  }
  bool stall = false;
  for (std::size_t j = 0; j < k; ++j) {
    const std::vector<double> w = gbw(m, tau, j);
    std::vector<double> th = p.b[j];
    if (m.model == 1) th.push_back(p.g[j]);
    std::vector<double> g, st;
    std::vector<std::vector<double>> h;
    const double q0 = gbq(m, p, j, th, w, &g, &h);
    const bool ok = gbstep(h, g, m.model == 1, st);
    const std::vector<double> v = gbhalf(
        [&](const std::vector<double> &x) { return gbq(m, p, j, x, w, nullptr, nullptr); }, th,
        ok ? &st : nullptr, q0);
    if (ok && v == th && -gbs(g, st) > tol * (std::fabs(q0) + tol)) stall = true;
    p.b[j].assign(v.begin(), v.begin() + sat<std::ptrdiff_t>(q));
    if (m.model == 1) p.g[j] = v[q];
  }
  if (m.model != 3) return stall;
  // .gbsig(): one Newton step on log sigma
  auto qf = [&](double phi, double *out) {
    out[0] = out[1] = out[2] = 0;
    for (std::size_t j = 0; j < k; ++j) {
      const std::vector<double> w = gbw(m, tau, j);
      const Gobs o = gbobs(m, gbeta(m.X, p.b[j]), phi);
      out[0] = out[0] + gbs(w, o.l);
      out[1] = out[1] + gbs(w, o.g2);
      out[2] = out[2] + gbs(w, o.h22);
    }
  };
  double s[3];
  qf(p.phi, s);
  const std::vector<double> st = {s[1] / s[2]};
  const std::vector<double> v = gbhalf(
      [&](const std::vector<double> &x) {
        double r[3];
        qf(x[0], r);
        return r[0];
      },
      {p.phi}, s[2] < 0 ? &st : nullptr, s[0]);
  p.phi = v[0];
  return stall;
}

// .gbstart(): start s.
inline void gbstart(const Gb &m, int k, int s, Gpar &p, std::vector<std::vector<double>> &tau) {
  const std::size_t n = sat<std::size_t>(m.n), K = sat<std::size_t>(k);
  std::vector<double> sy(n, 0.0), cnt(n, 0.0), mu(n);
  for (std::size_t i = 0; i < m.y.size(); ++i) {
    sy[sat<std::size_t>(m.pi[i])] += m.y[i];
    cnt[sat<std::size_t>(m.pi[i])] += 1;
  }
  for (std::size_t i = 0; i < n; ++i) mu[i] = sy[i] / cnt[i];
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return mu[a] < mu[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n; ++i) r[o[i]] = static_cast<double>(i + 1);
  static const double ex[] = {1, 2.0 / 3, 3.0 / 2, 1.0 / 2, 2};
  const double e = ex[s - 1];
  std::vector<std::size_t> g(n, 0);
  for (int j = 1; j < k; ++j) {
    const double f = static_cast<double>(j) / k, c = e == 2 ? f * f : std::pow(f, e);
    for (std::size_t i = 0; i < n; ++i) g[i] += (r[i] - 0.5) / static_cast<double>(n) >= c;
  }
  tau.assign(K, std::vector<double>(n, 0.0));
  for (std::size_t i = 0; i < n; ++i) tau[g[i]][i] = 1;
  p = Gpar();
  p.b.assign(K, std::vector<double>(sat<std::size_t>(m.q), 0.0));
  const double ny = static_cast<double>(m.y.size()), ally = plsum(m.y);
  for (std::size_t j = 0; j < K; ++j) {
    std::vector<double> yy;
    for (std::size_t i = 0; i < m.y.size(); ++i) {
      if (g[sat<std::size_t>(m.pi[i])] == j) yy.push_back(m.y[i]);
    }
    const double v = yy.empty() ? ally / ny : plsum(yy) / static_cast<double>(yy.size());
    const double cl = std::fmin(std::fmax(v, 0.05), 0.95);
    p.b[j][0] = m.model == 3 ? v : (m.model == 2 ? std::log(cl / (1 - cl)) : std::log(std::fmax(v, 0.05)));
  }
  double sd = 0;
  if (m.y.size() > 1) {
    const double mn = ally / ny;
    std::vector<double> d2;
    for (double y : m.y) d2.push_back((y - mn) * (y - mn));
    sd = std::sqrt(plsum(d2) / (ny - 1));
  }
  p.g.assign(K, -2.0);
  p.phi = sd > 0 ? std::log(sd) : 0;
  p.pi.assign(K, 1.0 / k);
}

struct Gbfit {
  Gpar p;
  std::vector<std::vector<double>> tau;
  double ll = 0;
  int iter = 0, conv = 0, start = 0;
  bool stall = false;
};

// .gbem(): the iterations from a start.
inline Gbfit gbem(const Gb &m, int k, int s, int maxit, double tol) {
  Gbfit f;
  gbstart(m, k, s, f.p, f.tau);
  double llo = -HUGE_VAL, ll = 0;
  int it = 1;
  for (; it <= maxit; ++it) {
    f.stall = gbm(m, f.p, f.tau, tol);
    ll = gbe(m, f.p, f.tau);
    if (it > 1 && std::fabs(ll - llo) <= tol * (std::fabs(llo) + tol)) {
      f.conv = f.stall ? 0 : 1;
      break;
    }
    llo = ll;
  }
  f.ll = ll;
  f.iter = std::min(it, maxit);
  f.start = s;
  return f;
}

// .gbvec() and .gbunvec().
inline std::vector<double> gbvec(const Gb &m, const Gpar &p) {
  std::vector<double> v;
  for (std::size_t j = 0; j < p.pi.size(); ++j) {
    v.insert(v.end(), p.b[j].begin(), p.b[j].end());
    if (m.model == 1) v.push_back(p.g[j]);
  }
  if (m.model == 3) v.push_back(p.phi);
  for (std::size_t j = 1; j < p.pi.size(); ++j) v.push_back(std::log(p.pi[j] / p.pi[0]));
  return v;
}
inline Gpar gbunvec(const Gb &m, const std::vector<double> &v, Gpar p) {
  const std::size_t k = p.pi.size(), q = sat<std::size_t>(m.q);
  std::size_t at = 0;
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t a = 0; a < q; ++a) p.b[j][a] = v[at + a];
    at += q;
    if (m.model == 1) p.g[j] = v[at++];
  }
  if (m.model == 3) p.phi = v[at++];
  std::vector<double> ea(k);
  ea[0] = std::exp(0.0);
  for (std::size_t j = 1; j < k; ++j) ea[j] = std::exp(v[at + j - 1]);
  const double s = plsum(ea);
  for (std::size_t j = 0; j < k; ++j) p.pi[j] = ea[j] / s;
  return p;
}

// .gbgrad(): the gradient of the log-likelihood at v.
inline std::vector<double> gbgrad(const Gb &m, const Gpar &p0, const std::vector<double> &v) {
  const Gpar p = gbunvec(m, v, p0);
  std::vector<std::vector<double>> tau;
  gbe(m, p, tau);
  const std::size_t k = tau.size(), q = sat<std::size_t>(m.q);
  std::vector<double> g;
  double gp = 0;
  for (std::size_t j = 0; j < k; ++j) {
    const std::vector<double> w = gbw(m, tau, j);
    std::vector<double> th = p.b[j];
    if (m.model == 1) th.push_back(p.g[j]);
    Gobs o;
    gbq(m, p, j, th, w, nullptr, nullptr, &o);
    for (std::size_t a = 0; a < q; ++a) g.push_back(gbs(w, o.g1, m.X[a]));
    if (m.model == 1) g.push_back(gbs(w, o.g2));
    if (m.model == 3) gp = gp + gbs(w, o.g2);
  }
  if (m.model == 3) g.push_back(gp);
  for (std::size_t j = 1; j < k; ++j) g.push_back(plsum(tau[j]) - m.n * p.pi[j]);
  return g;
}

// .gbvcov(): minus the inverse of the Hessian by central differences.
inline bool gbvcov(const Gb &m, const Gpar &p, std::vector<std::vector<double>> &vc) {
  const std::vector<double> v = gbvec(m, p);
  const std::size_t np = v.size();
  std::vector<std::vector<double>> h(np, std::vector<double>(np, 0.0));  // h[row][col]
  for (std::size_t i = 0; i < np; ++i) {
    const double d = 1e-4 * std::fmax(1.0, std::fabs(v[i]));
    std::vector<double> a = v, b = v;
    a[i] = v[i] + d;
    b[i] = v[i] - d;
    const std::vector<double> ga = gbgrad(m, p, a), gb = gbgrad(m, p, b);
    for (std::size_t r = 0; r < np; ++r) h[r][i] = (ga[r] - gb[r]) / (2 * d);
  }
  std::vector<std::vector<double>> s(np, std::vector<double>(np));
  for (std::size_t r = 0; r < np; ++r) {
    for (std::size_t c2 = 0; c2 < np; ++c2) s[r][c2] = -((h[r][c2] + h[c2][r]) / 2);
  }
  vc.assign(np, std::vector<double>(np, NA));  // vc[row][col]
  for (std::size_t i = 0; i < np; ++i) {
    std::vector<double> e(np, 0.0), x;
    e[i] = 1;
    if (!gbsolve(s, e, x)) return false;
    for (std::size_t r = 0; r < np; ++r) vc[r][i] = x[r];
  }
  return true;
}

// .gbdat().
inline bool gbdat(Ctx &c, const Pp &a, int model, int deg, Gb &m) {
  m = Gb();
  m.model = model;
  std::vector<int> pp;
  for (std::size_t i = 0; i < a.y.size(); ++i) {
    if (std::isnan(a.y[i])) continue;
    m.y.push_back(a.y[i]);
    m.t.push_back(a.t[i]);
    pp.push_back(a.p[i]);
  }
  static const char *const mn[] = {"poisson", "zip", "logit", "cnorm"};
  if (m.y.empty()) return ckstop(c, "`y` has no observed value");
  for (double y : m.y) {
    if (model <= 1 && y != std::floor(y)) return ckstop(c, "`y` must be whole numbers for model \"%s\"", mn[model]);
    if (model == 2 && y != 0 && y != 1) return ckstop(c, "`y` must be 0 or 1 for model \"logit\"");
  }
  double ymin = m.y[0], ymax = m.y[0];
  for (double y : m.y) {
    ymin = std::fmin(ymin, y);
    ymax = std::fmax(ymax, y);
  }
  Nv lv, hv;
  m.lo = ymin;
  m.hi = ymax;
  if (c.has("lo")) {
    CK(cknum(c, c["lo"], "lo", lv));
    m.lo = lv[0];
  }
  if (c.has("hi")) {
    CK(cknum(c, c["hi"], "hi", hv));
    m.hi = hv[0];
  }
  if (model == 3) {
    bool bad = m.lo >= m.hi;
    for (double y : m.y) bad = bad || y < m.lo || y > m.hi;
    if (bad) return ckstop(c, "`lo` must be below `hi`, with every `y` between them");
  }
  m.tm = m.t;
  std::sort(m.tm.begin(), m.tm.end());
  m.tm.erase(std::unique(m.tm.begin(), m.tm.end()), m.tm.end());
  const int nt = sat<int>(m.tm.size());
  if (deg >= nt) return ckstop(c, "`deg` must be below the number of distinct times, %d", nt);
  m.ce = (m.tm.front() + m.tm.back()) / 2;
  m.sc = nt > 1 ? (m.tm.back() - m.tm.front()) / 2 : 1;
  std::vector<double> x;
  for (double t : m.t) x.push_back((t - m.ce) / m.sc);
  m.X = gbx(x, deg);
  m.q = deg + 1;
  std::map<int, int> at;
  for (int p : pp) {
    if (at.emplace(p, sat<int>(m.who.size())).second) m.who.push_back(p);
  }
  for (int p : pp) m.pi.push_back(at[p]);
  m.n = sat<int>(m.who.size());
  if (model <= 1) {
    std::vector<double> lg;
    for (double y : m.y) lg.push_back(std::lgamma(y + 1));
    m.cst = -plsum(lg);
  }
  return true;
}

// .gbout(): the result.
inline void gbout(const Gb &m, const Gbfit &f, const Pp &a, Val &out) {
  const Gpar &p = f.p;
  const std::size_t k = p.pi.size(), n = sat<std::size_t>(m.n);
  const double ll = f.ll + m.cst;
  std::vector<std::vector<double>> vc;
  const bool hv = gbvcov(m, p, vc);
  const std::vector<double> v = gbvec(m, p);
  const std::size_t np = v.size();
  std::vector<double> se(np, NA);
  for (std::size_t i = 0; hv && i < np; ++i) {
    const double s = std::sqrt(std::fmax(vc[i][i], 0.0));
    se[i] = std::isfinite(s) ? s : NA;
  }
  std::vector<int> g(n);
  std::vector<double> cnt(k, 0.0), pp(k, NA), occ(k, NA), sse(k, NA);
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t b = 0;
    for (std::size_t j = 1; j < k; ++j) {
      if (f.tau[j][i] > f.tau[b][i]) b = j;
    }
    g[i] = sat<int>(b) + 1;
    cnt[b] += 1;
  }
  for (std::size_t j = 0; j < k; ++j) {
    std::vector<double> t;
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == sat<int>(j) + 1) t.push_back(f.tau[j][i]);
    }
    if (cnt[j] > 0) pp[j] = plsum(t) / cnt[j];
    if (k > 1) occ[j] = (pp[j] / (1 - pp[j])) / (p.pi[j] / (1 - p.pi[j]));
  }
  double ent = NA;
  if (k > 1) {
    std::vector<double> tl;
    for (std::size_t j = 0; j < k; ++j) {
      for (double e : f.tau[j]) {
        if (e > 0) tl.push_back(-e * std::log(e));
      }
    }
    ent = 1 - plsum(tl) / (static_cast<double>(n) * std::log(static_cast<double>(k)));
  }
  // .gbsese(): the shares' standard errors by the delta method
  for (std::size_t j = 0; j < k; ++j) {
    if (k == 1) {
      sse[j] = 0;
      continue;
    }
    if (!hv) continue;
    double s = 0;
    for (std::size_t l = 0; l + 1 < k; ++l) {
      for (std::size_t r = 0; r + 1 < k; ++r) {
        const double jl = p.pi[j] * ((j == l + 1 ? 1.0 : 0.0) - p.pi[l + 1]);
        const double jr = p.pi[j] * ((j == r + 1 ? 1.0 : 0.0) - p.pi[r + 1]);
        s = s + jl * vc[np - k + 1 + l][np - k + 1 + r] * jr;
      }
    }
    sse[j] = std::sqrt(std::fmax(s, 0.0));
  }
  std::vector<double> gi(k);
  for (std::size_t j = 0; j < k; ++j) gi[j] = static_cast<double>(j + 1);
  Frame gr;
  gr.num("group", gi);
  gr.num("share", p.pi);
  gr.num("se", sse);
  gr.num("n", cnt);
  gr.num("avepp", pp);
  gr.num("occ", occ);
  // .gbcoef()
  const std::size_t q = sat<std::size_t>(m.q), nt = q + (m.model == 1 ? 1 : 0);
  std::vector<double> cg, ce, cs, cz, cp;
  std::vector<std::string> ct;
  for (std::size_t i = 0; i < k * nt + (m.model == 3 ? 1 : 0); ++i) {
    const bool sig = i == k * nt;
    cg.push_back(sig ? NA : static_cast<double>(i / nt + 1));
    const std::size_t r = i % nt;
    ct.push_back(sig ? "logsigma" : (r < q ? "b" + std::to_string(r) : "gamma"));
    const double z = v[i] / se[i];
    ce.push_back(v[i]);
    cs.push_back(se[i]);
    cz.push_back(z);
    cp.push_back(2 * clab_pnorm(-std::fabs(z)));
  }
  Frame co;
  co.num("group", cg);
  co.str("term", ct);
  co.num("est", ce);
  co.num("se", cs);
  co.num("z", cz);
  co.num("p", cp);
  // the posterior probabilities
  Frame po;
  std::vector<Val> ids;
  for (int w : m.who) ids.push_back(a.idv[sat<std::size_t>(w)]);
  po.add("id", pnlout(ids, a.idty));
  for (std::size_t j = 0; j < k; ++j) po.num(("p" + std::to_string(j + 1)).c_str(), f.tau[j]);
  po.ints("group", g.data(), n);
  // .gbfit()
  std::vector<double> xg;
  for (double t : m.tm) xg.push_back((t - m.ce) / m.sc);
  const std::vector<std::vector<double>> Xg = gbx(xg, m.q - 1);
  std::vector<double> ft, fg, fv, fo;
  for (std::size_t j = 0; j < k; ++j) {
    const std::vector<double> e = gbeta(Xg, p.b[j]);
    for (std::size_t s = 0; s < m.tm.size(); ++s) {
      double y = e[s];
      if (m.model == 0) y = std::exp(e[s]);
      if (m.model == 1) y = (1 - 1 / (1 + std::exp(-p.g[j]))) * std::exp(e[s]);
      if (m.model == 2) y = 1 / (1 + std::exp(-e[s]));
      std::vector<double> yy;
      for (std::size_t i = 0; i < m.y.size(); ++i) {
        if (g[sat<std::size_t>(m.pi[i])] == sat<int>(j) + 1 && m.t[i] == m.tm[s]) yy.push_back(m.y[i]);
      }
      ft.push_back(m.tm[s]);
      fg.push_back(static_cast<double>(j + 1));
      fv.push_back(y);
      fo.push_back(yy.empty() ? NA : plsum(yy) / static_cast<double>(yy.size()));
    }
  }
  Frame fi;
  fi.num("time", ft);
  fi.num("group", fg);
  fi.num("fit", fv);
  fi.num("obs", fo);
  const double dn = static_cast<double>(n), dp = static_cast<double>(np);
  const double sv[10] = {ll, dp, dn, static_cast<double>(m.y.size()), -2 * ll + dp * std::log(dn),
                         -2 * ll + 2 * dp, ent, static_cast<double>(f.iter), static_cast<double>(f.conv),
                         static_cast<double>(f.start)};
  static const char *const sn[] = {"loglik", "npar", "n", "nobs", "bic", "aic", "entropy", "iter", "conv", "start"};
  static const char *const mn[] = {"poisson", "zip", "logit", "cnorm"};
  out = vobj();
  put(out, "groups", gr.o);
  put(out, "coef", co.o);
  put(out, "post", po.o);
  put(out, "fit", fi.o);
  put(out, "stat", nvec(10, sn, sv));
  put(out, "model", vstr(mn[m.model]));
  put(out, "center", vnum(m.ce));
  put(out, "scale", vnum(m.sc));
}

bool gbtrj(Ctx &c, Val &out) {
  int model = 0;
  CK(ckarg(c, "model", {"poisson", "zip", "logit", "cnorm"}, model));
  Pp a;
  CK(crcin(c, a));
  Nv kv, dv, sv, mv, tv;
  CK(cknumd(c, "k", 2, kv, 1, 10, false, true));
  CK(cknumd(c, "deg", 2, dv, 0, 5, false, true));
  CK(cknumd(c, "starts", 1, sv, 1, 5, false, true));
  CK(cknumd(c, "maxit", 500, mv, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "tol", 1e-10, tv, -HUGE_VAL, HUGE_VAL, true));
  Gb m;
  CK(gbdat(c, a, model, sat<int>(dv[0]), m));
  Gbfit best;
  bool have = false;
  for (int s = 1; s <= sat<int>(sv[0]); ++s) {
    Gbfit f = gbem(m, sat<int>(kv[0]), s, sat<int>(std::fmin(mv[0], 2147483647.0)), tv[0]);
    if (!have || f.ll > best.ll) {
      best = std::move(f);
      have = true;
    }
  }
  if (best.stall && best.conv == 0) {
    c.warn.push_back(std::string(c.fn) +
                     ": no step raised the log-likelihood although its gradient is not zero; the fit is not a "
                     "maximum (`conv` is 0).");
  }
  gbout(m, best, a, out);
  return true;
}

}  // namespace vr
