// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The person-year tables of the OTIS segregation data for clab_jrun():
// plcvol() and alrtcx() (R/plcvol.R), otpyr() (R/otpyr.R) and cxyoy()
// (R/cxvol.R), the R code in C++ with its checks in its words. otpyr()
// and cxyoy() read the table they are given; a table key, which R
// downloads, is refused here (the bridge does not use the network).
// Values are compared as R's as.character() writes them, and text is
// sorted by its bytes (R's method = "radix", the C locale).

namespace otp {

// The values of a vector argument; one value is a vector of one.
inline std::vector<const Val *> els(const Val &o) {
  std::vector<const Val *> r;
  if (o.t == Val::ARR || o.t == Val::OBJ) {
    for (const Val &e : o.a) r.push_back(&e);
  } else if (o.t != Val::NUL) {
    r.push_back(&o);
  }
  return r;
}

// as.character() of one value; false for NA (null, or a number NaN).
inline bool txt(const Val &e, std::string &s) {
  double x = 0;
  if (e.t == Val::STR && snum(e, x) && std::isnan(x)) return false;
  return lab(e, s);
}

inline Val col(const std::vector<const Val *> &v, const std::vector<std::size_t> &rows) {
  Val o = varr();
  for (std::size_t i : rows) o.a.push_back(*v[i]);
  return o;
}

// toString(x, width = w).
inline std::string tostr(const std::vector<std::string> &x, std::size_t w = 0) {
  std::string s;
  for (std::size_t i = 0; i < x.size(); ++i) s += (i ? ", " : "") + x[i];
  if (w > 0 && s.size() > w) s = s.substr(0, w - 4) + "....";
  return s;
}

// .pvgrp(): the label columns of `id` (a vector or a list of them), one
// label per record, and the key of each record (empty and na[i] when a
// label is missing), its rank of first appearance in code (-1 for none).
struct Grp {
  std::vector<std::string> nm;
  std::vector<std::vector<const Val *>> lab;
  std::vector<int> code;
  int nk = 0;
};

inline bool grp(Ctx &c, const Val &id, std::size_t n, Grp &g) {
  bool list = false;
  if (id.t == Val::OBJ) {
    // a named list; an object of single values is a named vector, but for
    // one value, where the two read the same
    list = id.a.size() == 1;
    for (const Val &e : id.a) list = list || e.t == Val::ARR || e.t == Val::OBJ;
  } else if (id.t == Val::ARR && !id.a.empty() && id.a[0].t == Val::ARR) {
    list = true;
  }
  std::vector<const Val *> l;
  if (list) {
    for (const Val &e : id.a) l.push_back(&e);
    if (id.t == Val::OBJ) g.nm = id.k;
    else g.nm.assign(l.size(), "");
  } else {
    l.push_back(&id);
    g.nm = {"id"};
  }
  bool ok = !l.empty() && n > 0;
  for (const Val *p : l) {
    g.lab.push_back(els(*p));
    ok = ok && g.lab.back().size() == n;
  }
  if (!ok) return ckstop(c, "`id` must give one label per record (a vector or a list)");
  bool named = true;
  for (const std::string &s : g.nm) named = named && !s.empty();
  if (!named) {
    for (std::size_t j = 0; j < g.nm.size(); ++j) {
      g.nm[j] = g.nm.size() == 1 ? std::string("id") : "id" + std::to_string(j + 1);
    }
  }
  std::unordered_map<std::string, int> seen;
  g.code.assign(n, -1);
  for (std::size_t i = 0; i < n; ++i) {
    std::string k, s;
    bool na = false;
    for (const auto &v : g.lab) {
      if (!txt(*v[i], s)) na = true;
      k += s;
      k += '\r';
      k += std::to_string(s.size());
    }
    if (na) continue;
    auto it = seen.emplace(k, g.nk);
    if (it.second) ++g.nk;
    g.code[i] = it.first->second;
  }
  return true;
}

// The label columns at the first record of each key among rows ok.
inline void labs(Val &out, const Grp &g, const std::vector<char> &ok) {
  std::vector<std::size_t> first(sat<std::size_t>(g.nk), SIZE_MAX);
  for (std::size_t i = g.code.size(); i-- > 0;) {
    if (ok[i]) first[sat<std::size_t>(g.code[i])] = i;
  }
  std::vector<std::size_t> rows;
  for (std::size_t r : first) {
    if (r != SIZE_MAX) rows.push_back(r);
  }
  for (std::size_t j = 0; j < g.nm.size(); ++j) put(out, g.nm[j].c_str(), col(g.lab[j], rows));
}

// The keys among rows ok, renumbered by first appearance there (R's
// factor(key[ok], unique(key[ok]))).
inline int recode(const Grp &g, const std::vector<char> &ok, std::vector<int> &k) {
  std::vector<int> map(sat<std::size_t>(g.nk), -1);
  int m = 0;
  k.assign(g.code.size(), -1);
  for (std::size_t i = 0; i < g.code.size(); ++i) {
    if (!ok[i]) continue;
    int &t = map[sat<std::size_t>(g.code[i])];
    if (t < 0) t = m++;
    k[i] = t;
  }
  return m;
}

inline Val ivec(const std::vector<double> &x) { return vnums(x); }

// plcvol() on records ra, rb (texts, ok where present) and their keys.
struct Pv {
  std::vector<char> ok;
  std::vector<int> k;
  int m = 0;
  std::vector<double> n, within, across;
};

inline bool pvcore(Ctx &c, const std::vector<const Val *> &ra, const std::vector<const Val *> &rb,
                   const Grp &g, bool region, Pv &r) {
  const std::size_t n = ra.size();
  std::vector<std::string> a(n), b(n);
  r.ok.assign(n, 0);
  bool any = false;
  for (std::size_t i = 0; i < n; ++i) {
    r.ok[i] = txt(*ra[i], a[i]) && txt(*rb[i], b[i]) && g.code[i] >= 0;
    any = any || r.ok[i];
  }
  if (!any) return ckstop(c, "no record has `id`, `ra` and `rb` all present");
  r.m = recode(g, r.ok, r.k);
  std::vector<std::size_t> o;
  for (std::size_t i = 0; i < n; ++i) {
    if (r.ok[i]) o.push_back(i);
  }
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) {
    if (r.k[x] != r.k[y]) return r.k[x] < r.k[y];
    return region && a[x] < a[y];
  });
  const std::size_t m = sat<std::size_t>(r.m);
  r.n.assign(m, 0);
  r.within.assign(m, 0);
  r.across.assign(m, 0);
  for (std::size_t j = 0; j < o.size(); ++j) {
    const std::size_t i = o[j], kk = sat<std::size_t>(r.k[i]);
    r.n[kk] += 1;
    if (a[i] != b[i]) r.within[kk] += 1;
    if (j > 0 && r.k[o[j - 1]] == r.k[i] && a[o[j - 1]] != a[i]) r.across[kk] += 1;
  }
  return true;
}

bool plcvol(Ctx &c, Val &out) {
  int ord = 0;
  CK(ckarg(c, "ord", {"region", "given"}, ord));
  const std::vector<const Val *> ra = els(c["ra"]), rb = els(c["rb"]);
  Grp g;
  CK(grp(c, c["id"], ra.size(), g));
  if (rb.size() != ra.size()) return ckstop(c, "`ra` and `rb` must have one value per record");
  Pv r;
  CK(pvcore(c, ra, rb, g, ord == 0, r));
  labs(out, g, r.ok);
  std::vector<double> vm(r.n.size());
  for (std::size_t j = 0; j < vm.size(); ++j) vm[j] = r.within[j] + r.across[j];
  put(out, "n", ivec(r.n));
  put(out, "within", ivec(r.within));
  put(out, "across", ivec(r.across));
  put(out, "vm", ivec(vm));
  return true;
}

// .acflags(): the flags as 0, 1 or -1 (missing), column after column.
struct Fl {
  std::size_t n = 0, p = 0;
  std::vector<int> v;  // n by p, column-major
};

inline int flag1(const Val &e, bool text) {
  if (text) {
    std::string s;
    if (!txt(e, s)) return -1;
    std::size_t a = 0, b = s.size();
    auto ws = [](char ch) { return ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n'; };
    while (a < b && ws(s[a])) ++a;
    while (b > a && ws(s[b - 1])) --b;
    s = s.substr(a, b - a);
    for (char &ch : s) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    static const char *const yes[] = {"yes", "y", "true", "1"}, *const no[] = {"no", "n", "false", "0"};
    for (const char *t : yes) {
      if (s == t) return 1;
    }
    for (const char *t : no) {
      if (s == t) return 0;
    }
    return -1;
  }
  if (e.t == Val::BOOL) return e.b ? 1 : 0;
  if (e.t == Val::NUM) return e.n == 0 ? 0 : e.n == 1 ? 1 : -1;
  return -1;
}

inline bool flags(Ctx &c, const Val &o, Fl &f) {
  std::vector<std::vector<const Val *>> cols;
  bool ok = (o.t == Val::OBJ || o.t == Val::ARR) && !o.a.empty();
  if (ok && o.t == Val::ARR && o.a[0].t == Val::ARR) {
    // a matrix: an array of its rows
    const std::size_t p = o.a[0].a.size();
    cols.assign(p, {});
    for (const Val &r : o.a) {
      ok = ok && r.t == Val::ARR && r.a.size() == p;
      for (std::size_t j = 0; ok && j < p; ++j) cols[j].push_back(&r.a[j]);
    }
  } else if (ok && o.t == Val::OBJ) {
    for (const Val &e : o.a) cols.push_back(els(e));
  } else {
    ok = false;
  }
  for (const auto &v : cols) ok = ok && v.size() == cols[0].size();
  ok = ok && !cols.empty() && !cols[0].empty();
  if (!ok) return ckstop(c, "`flags` must be columns of equal length, one per flag");
  f.p = cols.size();
  f.n = cols[0].size();
  f.v.clear();
  for (const auto &v : cols) {
    bool text = false;
    double x = 0;
    for (const Val *e : v) text = text || (e->t == Val::STR && !snum(*e, x));
    for (const Val *e : v) f.v.push_back(flag1(*e, text));
  }
  return true;
}

inline std::size_t u8len(const std::string &s) {
  std::size_t n = 0;
  for (unsigned char ch : s) n += (ch & 0xC0) != 0x80;
  return n;
}

struct Ac {
  std::vector<char> ok;
  std::vector<double> n, ac, cx, anyal;
};

// alrtcx() on flags f and keys g, keep the codes counted (all when none).
inline bool account(Ctx &c, const Fl &f, const Grp &g, const Val &keep, Ac &r) {
  std::vector<std::string> code(f.n);
  std::vector<char> cna(f.n, 0);
  r.ok.assign(f.n, 0);
  bool any = false;
  for (std::size_t i = 0; i < f.n; ++i) {
    for (std::size_t j = 0; j < f.p; ++j) {
      const int x = f.v[j * f.n + i];
      if (x < 0) cna[i] = 1;
      code[i] += x == 1 ? '1' : '0';
    }
    r.ok[i] = g.code[i] >= 0 && !cna[i];
    any = any || r.ok[i];
  }
  if (!any) return ckstop(c, "no record has `id` and every flag present");
  std::vector<std::string> kp;
  const bool haskeep = keep.t != Val::NUL;
  if (haskeep) {
    bool ok = true;
    for (const Val *e : els(keep)) {
      ok = ok && e->t == Val::STR && u8len(e->s) == f.p;
      if (ok) kp.push_back(e->s);
    }
    if (!ok) {
      return ckstop(c, "`keep` must be codes of %d digits such as \"%s\"", sat<int>(f.p),
                    std::string(f.p, '1').c_str());
    }
  }
  std::vector<int> k;
  const int m = recode(g, r.ok, k);
  std::vector<std::vector<std::string>> u(sat<std::size_t>(m));
  r.n.assign(sat<std::size_t>(m), 0);
  r.anyal.assign(sat<std::size_t>(m), 0);
  for (std::size_t i = 0; i < f.n; ++i) {
    if (!r.ok[i]) continue;
    const std::size_t kk = sat<std::size_t>(k[i]);
    r.n[kk] += 1;
    if (code[i].find('1') != std::string::npos) r.anyal[kk] = 1;
    if (haskeep && std::find(kp.begin(), kp.end(), code[i]) == kp.end()) continue;
    if (std::find(u[kk].begin(), u[kk].end(), code[i]) == u[kk].end()) u[kk].push_back(code[i]);
  }
  for (const auto &s : u) {
    r.ac.push_back(static_cast<double>(s.size()));
    r.cx.push_back(s.size() >= 2 ? 1 : 0);
  }
  return true;
}

bool alrtcx(Ctx &c, Val &out) {
  Fl f;
  CK(flags(c, c["flags"], f));
  Grp g;
  CK(grp(c, c["id"], f.n, g));
  Ac r;
  CK(account(c, f, g, c["keep"], r));
  labs(out, g, r.ok);
  put(out, "n", ivec(r.n));
  put(out, "ac", ivec(r.ac));
  put(out, "cx", ivec(r.cx));
  put(out, "anyal", ivec(r.anyal));
  return true;
}

// otpyr(): the columns it reads, by their role.
const char *const roles[] = {"year", "id", "ra", "rb", "gender", "age", "mh", "sr", "sw", "np"};
const char *const dflt[] = {"EndFiscalYear",
                            "UniqueIndividual_ID",
                            "Region_AtTimeOfPlacement",
                            "Region_MostRecentPlacement",
                            "Gender",
                            "Age_Category",
                            "MentalHealth_Alert",
                            "SuicideRisk_Alert",
                            "SuicideWatch_Alert",
                            "Number_Of_Placements"};

inline std::string norm(const std::string &s) {
  std::string r;
  for (char ch : s) {
    if (ch != '_') r += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  }
  return r;
}

// .otcn() and .otin(): the ten columns of x (a data frame) by role.
inline bool otin(Ctx &c, std::vector<std::vector<const Val *>> &d) {
  std::string cn[10];
  for (int j = 0; j < 10; ++j) cn[j] = dflt[j];
  const Val &cs = c["cols"];
  if (cs.t != Val::NUL) {
    bool ok = cs.t == Val::OBJ && !cs.a.empty();
    for (std::size_t i = 0; ok && i < cs.a.size(); ++i) {
      int r = -1;
      for (int j = 0; j < 10; ++j) {
        if (cs.k[i] == roles[j]) r = j;
      }
      ok = r >= 0 && cs.a[i].t == Val::STR;
      if (ok) cn[r] = cs.a[i].s;
    }
    if (!ok) {
      return ckstop(c, "`cols` must be named by year, id, ra, rb, gender, age, mh, sr, sw, np");
    }
  }
  const Val &x = c["x"];
  if (x.t == Val::STR) {
    return ckstop(c, "`x` names a table to download, which only the R package does: pass the table");
  }
  bool df = x.t == Val::OBJ && !x.a.empty();
  for (const Val &e : x.a) df = df && e.t == Val::ARR;
  if (!df) return ckstop(c, "`x` must be a data frame or a table key");
  for (const std::string &cl : cn) {
    std::size_t at = SIZE_MAX;
    for (std::size_t i = 0; i < x.k.size() && at == SIZE_MAX; ++i) {
      if (x.k[i] == cl) at = i;
    }
    if (at == SIZE_MAX) {
      std::vector<std::string> hit;
      for (std::size_t i = 0; i < x.k.size(); ++i) {
        if (norm(x.k[i]) == norm(cl)) {
          hit.push_back(x.k[i]);
          at = i;
        }
      }
      if (hit.size() > 1) {
        return ckstop(c, "`%s` matches more than one column: %s", cl.c_str(), tostr(hit).c_str());
      }
      if (hit.empty()) {
        return ckstop(c, "the table has no column `%s`; it has %s", cl.c_str(), tostr(x.k, 300).c_str());
      }
    }
    d.push_back(els(x.a[at]));
  }
  return true;
}

// The rows of x %in% the values of tab, as R's match() compares them.
inline std::vector<char> isin(const std::vector<const Val *> &x, const std::vector<const Val *> &tab) {
  std::vector<std::string> t;
  std::string s;
  bool tna = false;
  for (const Val *e : tab) {
    if (txt(*e, s)) t.push_back(s);
    else tna = true;
  }
  std::vector<char> r;
  for (const Val *e : x) {
    r.push_back(txt(*e, s) ? std::find(t.begin(), t.end(), s) != t.end() : tna);
  }
  return r;
}

// .otok() then the person-year table, as otpyr() returns it.
inline bool otpyr1(Ctx &c, Val &out) {
  std::vector<std::vector<const Val *>> d;
  CK(otin(c, d));
  const std::size_t n = d[0].size();
  Fl f;
  {
    Val fv;
    fv.t = Val::OBJ;
    for (int j = 6; j < 9; ++j) {
      Val cv = varr();
      for (const Val *e : d[sat<std::size_t>(j)]) cv.a.push_back(*e);
      fv.k.push_back(roles[j]);
      fv.a.push_back(cv);
    }
    CK(flags(c, fv, f));
  }
  std::vector<char> ok(n, 1);
  std::string s;
  for (std::size_t i = 0; i < n; ++i) {
    for (const auto &v : d) ok[i] = ok[i] && v.size() == n && txt(*v[i], s);
    for (std::size_t j = 0; j < 3; ++j) ok[i] = ok[i] && f.v[j * n + i] >= 0;
  }
  const Val &yr = c["years"];
  if (yr.t != Val::NUL) {
    bool atom = yr.t != Val::OBJ;
    for (const Val &e : yr.a) atom = atom && e.t != Val::ARR && e.t != Val::OBJ;
    if (!atom || els(yr).empty()) return ckstop(c, "`years` must be NULL or the fiscal years to keep");
    const std::vector<char> in = isin(d[0], els(yr));
    for (std::size_t i = 0; i < n; ++i) ok[i] = ok[i] && in[i];
  }
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < n; ++i) {
    if (ok[i]) rows.push_back(i);
  }
  if (rows.empty()) return ckstop(c, "no row has every column present in the years asked");
  std::vector<std::vector<const Val *>> e(d.size());
  for (std::size_t j = 0; j < d.size(); ++j) {
    for (std::size_t i : rows) e[j].push_back(d[j][i]);
  }
  Fl fk;
  fk.n = rows.size();
  fk.p = 3;
  for (std::size_t j = 0; j < 3; ++j) {
    for (std::size_t i : rows) fk.v.push_back(f.v[j * n + i]);
  }
  Val key;
  key.t = Val::OBJ;
  key.k = {"id", "year"};
  key.a = {col(e[1], {}), col(e[0], {})};
  for (std::size_t i = 0; i < rows.size(); ++i) {
    key.a[0].a.push_back(*e[1][i]);
    key.a[1].a.push_back(*e[0][i]);
  }
  Grp g;
  CK(grp(c, key, rows.size(), g));
  int ord = 0;
  CK(ckarg(c, "ord", {"region", "given"}, ord));
  Pv v;
  CK(pvcore(c, e[2], e[3], g, ord == 0, v));
  // keep = NULL given counts every code; left out, the six of R's default
  Val keep = vstrs({"100", "010", "110", "011", "111", "000"});
  for (std::size_t i = 0; i < c.in->k.size(); ++i) {
    if (c.in->k[i] == "keep") keep = c.in->a[i];
  }
  Ac a;
  CK(account(c, fk, g, keep, a));
  const std::size_t m = v.n.size();
  std::vector<double> np(m, 0), vm(m);
  std::vector<std::vector<std::string>> rg(m);
  std::vector<std::size_t> first(m, SIZE_MAX);
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const std::size_t k = sat<std::size_t>(v.k[i]);
    if (first[k] == SIZE_MAX) first[k] = i;
    double x = 0;
    const Val &p = *e[9][i];
    if (p.t == Val::NUM) x = p.n;
    else if (p.t == Val::STR) x = std::strtod(p.s.c_str(), nullptr);
    np[k] += x;
    for (int j = 2; j < 4; ++j) {
      txt(*e[sat<std::size_t>(j)][i], s);
      if (std::find(rg[k].begin(), rg[k].end(), s) == rg[k].end()) rg[k].push_back(s);
    }
  }
  std::vector<std::string> rc;
  for (auto &r : rg) {
    std::sort(r.begin(), r.end());
    std::string t;
    for (std::size_t j = 0; j < r.size(); ++j) t += (j ? " + " : "") + r[j];
    rc.push_back(t);
  }
  for (std::size_t j = 0; j < m; ++j) vm[j] = v.within[j] + v.across[j];
  labs(out, g, v.ok);
  put(out, "n", ivec(v.n));
  put(out, "np", vnums(np));
  put(out, "within", ivec(v.within));
  put(out, "across", ivec(v.across));
  put(out, "vm", ivec(vm));
  put(out, "ac", ivec(a.ac));
  put(out, "cx", ivec(a.cx));
  put(out, "anyal", ivec(a.anyal));
  put(out, "gender", col(e[4], first));
  put(out, "age", col(e[5], first));
  put(out, "rc", vstrs(rc));
  return true;
}

bool otpyr(Ctx &c, Val &out) { return otpyr1(c, out); }

// A column of a data frame argument (nullptr when it has none).
inline const Val *dfcol(const Val &x, const char *nm) {
  if (x.t != Val::OBJ) return nullptr;
  for (std::size_t i = 0; i < x.k.size(); ++i) {
    if (x.k[i] == nm) return &x.a[i];
  }
  return nullptr;
}

// The years of a column, as R's sort(unique()) orders them: numbers by
// value, text by its bytes. Out: the level of each row (from 0).
inline std::vector<std::string> levels(const std::vector<const Val *> &y, std::vector<std::size_t> &lv) {
  bool text = false;
  double x = 0;
  for (const Val *e : y) text = text || (e->t == Val::STR && !snum(*e, x)) || e->t == Val::BOOL;
  std::vector<std::pair<double, std::string>> u;
  std::string s;
  for (const Val *e : y) {
    txt(*e, s);
    std::pair<double, std::string> p(text ? 0.0 : e->n, s);
    if (std::find(u.begin(), u.end(), p) == u.end()) u.push_back(p);
  }
  std::sort(u.begin(), u.end(), [&](const auto &a, const auto &b) {
    return text ? a.second < b.second : a.first < b.first;
  });
  lv.clear();
  std::vector<std::string> out;
  for (const auto &p : u) out.push_back(p.second);
  for (const Val *e : y) {
    txt(*e, s);
    lv.push_back(sat<std::size_t>(std::find(out.begin(), out.end(), s) - out.begin()));
  }
  return out;
}

bool cxyoy(Ctx &c, Val &out) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d));
  const double level = d[0];
  if (level <= 0 || level >= 1) return ckstop(c, "`level` must be one number strictly between 0 and 1");
  const Val &x = c["x"];
  Val p;
  if (dfcol(x, "year") && dfcol(x, "vm") && dfcol(x, "np")) {
    p = x;
  } else {
    CK(otpyr1(c, p));
  }
  const std::vector<const Val *> y = els(*dfcol(p, "year"));
  std::string s;
  bool ok = !y.empty();
  for (const Val *e : y) ok = ok && txt(*e, s);
  if (!ok) return ckstop(c, "`x` must have a person-year or more, each with its `year`");
  Nv vm, np;
  CK(cknum(c, *dfcol(p, "vm"), "vm", vm, false, 0, HUGE_VAL, false, true));
  CK(cknum(c, *dfcol(p, "np"), "np", np, false, 0, HUGE_VAL, false, true));
  std::vector<std::size_t> lv;
  const std::vector<std::string> yl = levels(y, lv);
  const std::size_t k = yl.size();
  std::vector<double> sv(k, 0), sn(k, 0), py(k, 0);
  for (std::size_t i = 0; i < lv.size(); ++i) {
    // a column shorter than year: R recycles none of it either
    if (i >= vm.n() || i >= np.n()) break;
    sv[lv[i]] += vm[i];
    sn[lv[i]] += np[i];
    py[lv[i]] += 1;
  }
  for (std::size_t j = 0; j < k; ++j) {
    if (sn[j] == 0) return ckstop(c, "year %s has no placement: no rate per placement", yl[j].c_str());
  }
  const double a = (1 - level) / 2;
  double tot = 0;
  for (double v : sv) tot += v;
  std::vector<double> lo(k), hi(k), cols[7];
  for (std::size_t j = 0; j < k; ++j) {
    lo[j] = sv[j] == 0 ? 0 : clab_qgamma(a, sv[j], 1);
    hi[j] = clab_qgamma(1 - a, sv[j] + 1, 1);
  }
  auto pc = [&](const std::vector<double> &v) {
    std::vector<double> r(k, NA);
    for (std::size_t j = 1; j < k; ++j) r[j] = 100 * (v[j] / v[j - 1] - 1);
    return r;
  };
  std::vector<double> rn(k), rp(k);
  for (std::size_t j = 0; j < k; ++j) {
    cols[0].push_back(1000 * sv[j] / sn[j]);
    cols[1].push_back(1000 * lo[j] / sn[j]);
    cols[2].push_back(1000 * hi[j] / sn[j]);
    cols[3].push_back(1000 * sv[j] / py[j]);
    cols[4].push_back(1000 * lo[j] / py[j]);
    cols[5].push_back(1000 * hi[j] / py[j]);
    cols[6].push_back(sv[j] / tot);
    rn[j] = sv[j] / sn[j];
    rp[j] = sv[j] / py[j];
  }
  put(out, "year", vstrs(yl));
  put(out, "vm", vnums(sv));
  put(out, "np", vnums(sn));
  put(out, "py", vnums(py));
  const char *const nm[] = {"rnp", "rnplo", "rnphi", "rpy", "rpylo", "rpyhi", "share"};
  for (int j = 0; j < 7; ++j) put(out, nm[j], vnums(cols[j]));
  put(out, "dvm", vnums(pc(sv)));
  put(out, "drnp", vnums(pc(rn)));
  put(out, "drpy", vnums(pc(rp)));
  return true;
}

}  // namespace otp
