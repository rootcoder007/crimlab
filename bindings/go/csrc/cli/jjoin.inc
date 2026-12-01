// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The joins of survey and incident files for clab_jrun(): nibjn()
// (R/fbi.R), the NIBRS tables of one state and year joined at the
// incident, offense or victim, and ncvjn() (R/ncv.R), the NCVS incident,
// person and household files joined or summed, with the checks of R in
// its words. Every column the tables hold comes through as it was given;
// keys are compared as R's match() compares them (as text, a missing value
// matching a missing value). The count of unmatched rows R keeps as the
// attribute "unmatched" is not part of the JSON result, which, as for
// every data frame, holds its columns only.

namespace jn {

// A data frame: its column names and columns.
struct Df {
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> col;
  std::size_t n = 0;
  int at(const std::string &k) const {
    for (std::size_t j = 0; j < nm.size(); ++j) {
      if (nm[j] == k) return sat<int>(j);
    }
    return -1;
  }
  bool has(const std::string &k) const { return at(k) >= 0; }
  const std::vector<Val> &operator[](const std::string &k) const { return col[sat<std::size_t>(at(k))]; }
  // d[[k]] <- v: in place when the column exists, otherwise at the end
  void set(const std::string &k, std::vector<Val> v) {
    const int j = at(k);
    if (j >= 0) {
      col[sat<std::size_t>(j)] = std::move(v);
    } else {
      nm.push_back(k);
      col.push_back(std::move(v));
    }
  }
};

inline bool isdf(const Val &o) {
  if (o.t != Val::OBJ) return false;
  for (const Val &e : o.a) {
    if (e.t != Val::ARR) return false;
  }
  for (const Val &e : o.a) {
    if (e.a.size() != o.a[0].a.size()) return false;
  }
  return true;
}

inline Df todf(const Val &o, bool lower = false) {
  Df d;
  for (std::size_t j = 0; j < o.k.size(); ++j) {
    std::string k = o.k[j];
    if (lower) {
      for (char &ch : k) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    }
    d.nm.push_back(k);
    d.col.push_back(o.a[j].a);
  }
  d.n = d.col.empty() ? 0 : d.col[0].size();
  return d;
}

inline Val outdf(const Df &d) {
  Val o;
  o.t = Val::OBJ;
  for (std::size_t j = 0; j < d.nm.size(); ++j) {
    Val c = varr();
    c.a = d.col[j];
    o.k.push_back(d.nm[j]);
    o.a.push_back(c);
  }
  return o;
}

// The key of one value as match() compares it: its text, NA its own.
inline std::string key(const Val &e) {
  std::string s;
  double x = 0;
  if (e.t == Val::NUL || (e.t == Val::STR && snum(e, x) && std::isnan(x)) || !lab(e, s)) return std::string(1, '\0');
  return "t" + s;
}

// match(x, table): the first row of table for each value of x, -1 for none.
inline std::vector<long> match(const std::vector<std::string> &x, const std::vector<std::string> &tab) {
  std::unordered_map<std::string, long> first;
  for (std::size_t i = tab.size(); i-- > 0;) first[tab[i]] = sat<long>(i);
  std::vector<long> r;
  for (const std::string &s : x) {
    const auto it = first.find(s);
    r.push_back(it == first.end() ? -1 : it->second);
  }
  return r;
}

inline std::vector<std::string> keys(const std::vector<Val> &v) {
  std::vector<std::string> r;
  for (const Val &e : v) r.push_back(key(e));
  return r;
}

inline std::vector<Val> take(const std::vector<Val> &v, const std::vector<long> &i) {
  std::vector<Val> r;
  for (long j : i) r.push_back(j < 0 ? Val() : v[sat<std::size_t>(j)]);
  return r;
}

inline std::size_t nmiss(const std::vector<long> &i) {
  return sat<std::size_t>(std::count(i.begin(), i.end(), -1L));
}

// .nbadd(), .ncvadd(): the columns of e that d lacks, by d's rows matched
// to e on the keys kd and ke.
inline void add(Df &d, const Df &e, const std::vector<long> &i) {
  for (std::size_t j = 0; j < e.nm.size(); ++j) {
    if (!d.has(e.nm[j])) d.set(e.nm[j], take(e.col[j], i));
  }
}

inline std::vector<Val> ivals(const std::vector<double> &x) {
  std::vector<Val> r;
  for (double v : x) r.push_back(std::isnan(v) ? Val() : vnum(v));
  return r;
}

// NIBRS.

struct Nb {
  std::vector<std::string> nm;
  std::vector<Df> t;
  const Df *get(const char *k) const {
    for (std::size_t j = 0; j < nm.size(); ++j) {
      if (nm[j] == k) return &t[j];
    }
    return nullptr;
  }
};

inline bool nbcol(Ctx &c, const Df *d, const char *k, const char *nm, const std::vector<Val> *&v) {
  if (d == nullptr || !d->has(k)) return ckstop(c, "the table `%s` has no column `%s`", nm, k);
  v = &(*d)[k];
  return true;
}

inline bool nbkey(Ctx &c, const Nb &t, const char *nm, const char *k, std::vector<std::string> &out) {
  const std::vector<Val> *v = nullptr;
  CK(nbcol(c, t.get(nm), k, nm, v));
  out = keys(*v);
  std::vector<std::string> s;
  for (const std::string &x : out) {
    if (x[0] != '\0') s.push_back(x);
  }
  std::sort(s.begin(), s.end());
  if (std::adjacent_find(s.begin(), s.end()) != s.end()) {
    return ckstop(c, "`%s` holds a value of `%s` twice", nm, k);
  }
  return true;
}

// tabulate(match(x, o), length(o))[match(at, o)]
inline std::vector<Val> counts(const std::vector<Val> &x, const std::vector<std::string> &o,
                               const std::vector<Val> &at) {
  std::vector<double> n(o.size(), 0);
  for (long j : match(keys(x), o)) {
    if (j >= 0) n[sat<std::size_t>(j)] += 1;
  }
  std::vector<Val> r;
  for (long j : match(keys(at), o)) r.push_back(j < 0 ? Val() : vnum(n[sat<std::size_t>(j)]));
  return r;
}

// .nbcnt(): the rows of the segments that name each incident of d.
inline bool nbcnt(Ctx &c, Df &d, const Nb &t, const std::vector<std::string> &inc,
                  const std::vector<std::pair<const char *, const char *>> &seg) {
  for (const auto &s : seg) {
    const Df *e = t.get(s.second);
    if (e == nullptr) continue;
    const std::vector<Val> *v = nullptr;
    CK(nbcol(c, e, "incident_id", s.second, v));
    if (!d.has("incident_id")) return ckstop(c, "the table `%s` has no column `%s`", "offense", "incident_id");
    d.set(s.first, counts(*v, inc, d["incident_id"]));
  }
  return true;
}

// .nblab(): the offense code and the labels of offense_type.
inline bool nblab(Ctx &c, Df &off, const Nb &t, double &nolab) {
  const Df *ty = t.get("offense_type");
  const std::vector<Val> *v = nullptr;
  if (!off.has("offense_code")) {
    CK(nbcol(c, &off, "offense_type_id", "offense", v));
    if (ty == nullptr) return ckstop(c, "the table `offense` has no column `offense_code`");
    const std::vector<Val> *tid = nullptr;
    CK(nbcol(c, ty, "offense_type_id", "offense_type", tid));
    if (ty->has("offense_code")) off.set("offense_code", take((*ty)["offense_code"], match(keys(*v), keys(*tid))));
  }
  nolab = 0;
  if (ty == nullptr) return true;
  const std::vector<Val> *code = nullptr;
  CK(nbcol(c, ty, "offense_code", "offense_type", code));
  const std::vector<long> i = match(keys(off["offense_code"]), keys(*code));
  for (const char *k : {"offense_name", "crime_against", "offense_category_name"}) {
    if (ty->has(k) && !off.has(k)) off.set(k, take((*ty)[k], i));
  }
  nolab = static_cast<double>(nmiss(i));
  return true;
}

bool nibjn(Ctx &c, Val &out) {
  int unit = 0;
  CK(ckarg(c, "unit", {"offense", "incident", "victim"}, unit));
  const Val &tabs = c["tabs"];
  bool ok = tabs.t == Val::OBJ && !tabs.a.empty();
  for (const Val &e : tabs.a) ok = ok && isdf(e);
  if (!ok) return ckstop(c, "`tabs` must be a named list of data frames");
  Nb t;
  for (std::size_t j = 0; j < tabs.k.size(); ++j) {
    std::string k = tabs.k[j];
    for (char &ch : k) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (k.size() >= 4 && k.compare(k.size() - 4, 4, ".csv") == 0) k.resize(k.size() - 4);
    if (k.compare(0, 6, "nibrs_") == 0) k = k.substr(6);
    t.nm.push_back(k);
    t.t.push_back(todf(tabs.a[j], true));
  }
  static const char *const un[] = {"offense", "incident", "victim"};
  std::vector<const char *> need = {"incident"};
  if (unit != 1) need.push_back("offense");
  if (unit == 2) {
    need.push_back("victim");
    need.push_back("victim_offense");
  }
  for (const char *k : need) {
    if (t.get(k) == nullptr) return ckstop(c, "`tabs` has no table `%s`, which unit \"%s\" needs", k, un[unit]);
  }
  std::vector<std::string> inc;
  CK(nbkey(c, t, "incident", "incident_id", inc));
  // .nbseg(): the segment rows whose incident is not in `incident`
  for (const char *s : {"victim", "offender", "arrestee", "property"}) {
    const std::vector<Val> *v = nullptr;
    if (t.get(s) != nullptr) CK(nbcol(c, t.get(s), "incident_id", s, v));
  }
  const Df &id = *t.get("incident");
  Df res;
  if (unit == 1) {
    res = id;
    CK(nbcnt(c, res, t, inc,
             {{"noff", "offense"}, {"nvic", "victim"}, {"nofr", "offender"}, {"narr", "arrestee"},
              {"nprop", "property"}}));
    out = outdf(res);
    return true;
  }
  std::vector<std::string> o;
  CK(nbkey(c, t, "offense", "offense_id", o));
  Df off = *t.get("offense");
  double nolab = 0;
  CK(nblab(c, off, t, nolab));
  if (unit == 0) {
    if (t.get("victim_offense") != nullptr) {
      const std::vector<Val> *v = nullptr;
      CK(nbcol(c, t.get("victim_offense"), "offense_id", "victim_offense", v));
      off.set("nvic", counts(*v, o, off["offense_id"]));
    } else {
      CK(nbcnt(c, off, t, inc, {{"nvic", "victim"}}));
    }
    CK(nbcnt(c, off, t, inc, {{"nofr", "offender"}, {"narr", "arrestee"}}));
    if (!off.has("incident_id")) return ckstop(c, "the table `%s` has no column `%s`", "offense", "incident_id");
    add(off, id, match(keys(off["incident_id"]), keys(id["incident_id"])));
    out = outdf(off);
    return true;
  }
  const Df *vo = t.get("victim_offense");
  std::vector<std::string> vid;
  CK(nbkey(c, t, "victim", "victim_id", vid));
  const std::vector<Val> *pv = nullptr, *po = nullptr;
  CK(nbcol(c, vo, "victim_id", "victim_offense", pv));
  CK(nbcol(c, vo, "offense_id", "victim_offense", po));
  Df p;
  p.nm = {"victim_id", "offense_id"};
  p.col = {*pv, *po};
  p.n = pv->size();
  const Df &vt = *t.get("victim");
  add(p, vt, match(keys(p["victim_id"]), keys(vt["victim_id"])));
  const std::vector<long> i = match(keys(p["offense_id"]), o);
  if (!off.has("incident_id")) return ckstop(c, "the table `%s` has no column `%s`", "offense", "incident_id");
  const std::vector<Val> oi = take(off["incident_id"], i);
  if (!p.has("incident_id")) {
    p.set("incident_id", oi);
  } else {
    std::vector<Val> v = p["incident_id"];
    for (std::size_t r = 0; r < v.size(); ++r) {
      if (key(v[r])[0] == '\0') v[r] = oi[r];
    }
    p.set("incident_id", v);
  }
  add(p, off, match(keys(p["offense_id"]), keys(off["offense_id"])));
  add(p, id, match(keys(p["incident_id"]), keys(id["incident_id"])));
  out = outdf(p);
  return true;
}

// NCVS.

// .pnlcod(): the code of a value: a number, the number of a label "(n)
// text", or the text of a number; NA otherwise.
inline double pcode(const Val &e) {
  if (e.t == Val::NUM) return e.n;
  if (e.t == Val::BOOL) return e.b ? 1 : 0;
  double x = 0;
  if (e.t != Val::STR) return NA;
  if (snum(e, x)) return x;
  static const std::regex lb("^\\((-?[0-9]+)\\).*$"), nb("^-?[0-9]+(\\.[0-9]+)?$");
  std::smatch m;
  if (std::regex_match(e.s, m, lb)) return std::strtod(m[1].str().c_str(), nullptr);
  if (std::regex_match(e.s, nb)) return std::strtod(e.s.c_str(), nullptr);
  return NA;
}

inline std::vector<double> pcodes(const std::vector<Val> &v) {
  std::vector<double> r;
  for (const Val &e : v) r.push_back(pcode(e));
  return r;
}

// A column all text (R's character): .pnlcod() reads its labels; a
// column of numbers and nulls is numeric.
inline std::vector<double> pcol(const std::vector<Val> &v) {
  bool text = false;
  double x = 0;
  for (const Val &e : v) text = text || (e.t == Val::STR && !snum(e, x));
  std::vector<double> r;
  for (const Val &e : v) {
    if (!text) r.push_back(e.t == Val::NUM ? e.n : e.t == Val::BOOL ? (e.b ? 1 : 0) : snum(e, x) ? x : NA);
    else r.push_back(e.t == Val::STR ? pcode(e) : NA);
  }
  return r;
}

inline bool ncvtab(Ctx &c, const Val &o, const char *what, const std::vector<std::string> &nm, Df &d) {
  if (!isdf(o)) return ckstop(c, "`%s` must be a data frame", what);
  d = todf(o);
  std::vector<std::string> miss;
  for (const std::string &k : nm) {
    if (!d.has(k)) miss.push_back(k);
  }
  if (!miss.empty()) {
    std::string s;
    for (std::size_t j = 0; j < miss.size(); ++j) s += (j ? ", " : "") + miss[j];
    return ckstop(c, "`%s` has no column %s", what, s.c_str());
  }
  return true;
}

// .ncvkey(): YEARQ by its code, the other columns by their text.
inline std::vector<std::string> nkey(const Df &d, const std::vector<std::string> &ks) {
  std::vector<std::string> r(d.n);
  for (const std::string &k : ks) {
    const std::vector<Val> &v = d[k];
    std::vector<double> yq;
    if (k == "YEARQ") yq = pcol(v);
    for (std::size_t i = 0; i < d.n; ++i) {
      std::string s;
      if (k == "YEARQ") s = std::isnan(yq[i]) ? std::string(1, '\0') : "t" + rfmt(yq[i]);
      else s = key(v[i]);
      r[i] += s;
      r[i] += '\r';
      r[i] += std::to_string(s.size());
    }
  }
  return r;
}

bool ncvjn(Ctx &c, Val &out) {
  int unit = 0;
  CK(ckarg(c, "unit", {"incident", "person", "household"}, unit));
  Nv d;
  CK(cknumd(c, "cap", 10, d, 6, HUGE_VAL, false, true));
  const double cap = d[0];
  Df inc, per, hh;
  CK(ncvtab(c, c["inc"], "inc",
            {"IDHH", "IDPER", "YEARQ", "WGTVICCY", "V4016", "V4017", "V4018", "V4019"}, inc));
  {
    const std::vector<double> v1 = pcol(inc["V4016"]), v2 = pcol(inc["V4017"]), v3 = pcol(inc["V4018"]),
                              v4 = pcol(inc["V4019"]), wv = pcol(inc["WGTVICCY"]);
    std::vector<double> ns(inc.n), ws(inc.n);
    for (std::size_t i = 0; i < inc.n; ++i) {
      const bool one = v2[i] == 1 || v2[i] == 8 || v3[i] == 2 || v3[i] == 8 || v4[i] == 1 || v4[i] == 8;
      double n = v1[i];
      if (n == 997 || n == 998) n = NA;
      if (!std::isnan(n)) n = std::min(n, cap);
      if (std::isnan(n)) n = 6;
      ns[i] = one ? 1 : n;
      ws[i] = wv[i] * ns[i];
    }
    inc.set("wvic", ivals(wv));
    inc.set("nser", ivals(ns));
    inc.set("wser", ivals(ws));
    if (inc.has("SERIES_IWEIGHT")) inc.set("winc", ivals(pcol(inc["SERIES_IWEIGHT"])));
  }
  const bool hp = c.has("per"), hh2 = c.has("hh");
  if (hp) {
    CK(ncvtab(c, c["per"], "per", {"IDHH", "IDPER", "YEARQ", "WGTPERCY"}, per));
    per.set("wper", ivals(pcol(per["WGTPERCY"])));
  }
  if (hh2) {
    CK(ncvtab(c, c["hh"], "hh", {"IDHH", "YEARQ", "WGTHHCY"}, hh));
    hh.set("whh", ivals(pcol(hh["WGTHHCY"])));
  }
  auto join = [](Df &a, const Df &b, const std::vector<std::string> &ks) {
    add(a, b, match(nkey(a, ks), nkey(b, ks)));
  };
  if (unit == 0) {
    if (hp) join(inc, per, {"IDPER", "YEARQ"});
    if (hh2) join(inc, hh, {"IDHH", "YEARQ"});
    out = outdf(inc);
    return true;
  }
  if (unit == 1 ? !hp : !hh2) {
    return ckstop(c, "`%s` is needed for unit \"%s\"", unit == 1 ? "per" : "hh", unit == 1 ? "person" : "household");
  }
  Df &tab = unit == 1 ? per : hh;
  const std::vector<std::string> ks =
      unit == 1 ? std::vector<std::string>{"IDPER", "YEARQ"} : std::vector<std::string>{"IDHH", "YEARQ"};
  const std::vector<long> i = match(nkey(inc, ks), nkey(tab, ks));
  std::vector<double> n(tab.n, 0), w(tab.n, 0);
  const std::vector<Val> &ns = inc["nser"], &ws = inc["wser"];
  for (std::size_t j = 0; j < i.size(); ++j) {
    if (i[j] < 0) continue;
    const std::size_t r = sat<std::size_t>(i[j]);
    n[r] += ns[j].t == Val::NUM ? ns[j].n : NA;
    w[r] += ws[j].t == Val::NUM ? ws[j].n : NA;
  }
  tab.set("nvic", ivals(n));
  tab.set("vwt", ivals(w));
  if (unit == 1 && hh2) join(tab, hh, {"IDHH", "YEARQ"});
  std::vector<double> yr = pcol(tab["YEARQ"]);
  for (double &y : yr) y = std::isnan(y) ? NA : std::floor(y);
  tab.set("year", ivals(yr));
  out = outdf(tab);
  return true;
}

}  // namespace jn
