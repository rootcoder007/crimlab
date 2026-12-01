// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Sentencing arithmetic, synthetic example data, published tables and
// the coding of police oversight reports (src/psc.cpp, src/sfx.cpp,
// src/ovr.cpp) for clab_jrun(): the R wrappers of R/psc.R, R/sfx.R,
// R/tabrpt.R and R/ovr.R in C++, with their checks in their order and
// words, and their results written as dev/clref.R writes R's.

namespace ovr {

// .pscone(): one value, or one per value of `days`.
inline bool pone(Ctx &c, const Nv &x, std::size_t n, const char *w) {
  if (x.n() != 1 && x.n() != n) return ckstop(c, "`%s` must have one value or one per value of `days`", w);
  return true;
}

bool pscred(Ctx &c, Val &out) {
  Nv d, r, s;
  CK(cknum(c, c["days"], "days", d, false, 0));
  if (c.has("ratio")) {
    CK(cknum(c, c["ratio"], "ratio", r, false, 0, 1.5));
  } else {
    r.v.push_back(1.5);
  }
  const std::size_t n = d.n();
  CK(pone(c, r, n, "ratio"));
  const bool hs = c.has("sentence");
  if (hs) {
    CK(cknum(c, c["sentence"], "sentence", s, false, 0));
    CK(pone(c, s, n, "sentence"));
  }
  std::vector<double> cr(n), rm(n), rr(n), ss(n);
  const int rc = clab_pscred(d.p(), static_cast<int64_t>(n), r.p(), static_cast<int64_t>(r.n()),
                             hs ? s.p() : nullptr, hs ? static_cast<int64_t>(s.n()) : 0, cr.data(), rm.data());
  if (rc != CLAB_OK) return kchk(c, rc);
  for (std::size_t i = 0; i < n; ++i) {
    rr[i] = r[r.n() == 1 ? 0 : i];
    if (hs) ss[i] = s[s.n() == 1 ? 0 : i];
  }
  out = vobj();
  put(out, "days", vnums(d.v));
  put(out, "ratio", vnums(rr));
  put(out, "credit", vnums(cr));
  if (hs) {
    put(out, "sentence", vnums(ss));
    put(out, "remain", vnums(rm));
  }
  return true;
}

// The presets of synfix() (src/sfx.cpp), column by column.
struct Pcol {
  std::string kind, name;
  int type, lo, hi;
  std::string lev;
};
inline std::vector<Pcol> ptab() {
  std::vector<Pcol> t;
  const char *k, *nm, *lv;
  int ty, lo, hi;
  for (int j = 0; clab_sfxcol(j, &k, &nm, &ty, &lo, &hi, &lv) == CLAB_OK; ++j) t.push_back({k, nm, ty, lo, hi, lv});
  return t;
}

// n rows drawn from the values of each column (vals[j], as JSON values).
inline bool sdraw(Ctx &c, const std::vector<std::string> &nm, const std::vector<std::vector<Val>> &vals, double n,
                  double seed, Val &out) {
  const std::size_t k = nm.size(), nn = sat<std::size_t>(n);
  std::vector<double> dn(k);
  for (std::size_t j = 0; j < k; ++j) dn[j] = static_cast<double>(vals[j].size());
  std::vector<int> code(nn * k);
  const int rc = clab_synfix(dn.data(), sat<int>(k), static_cast<int64_t>(nn), static_cast<uint32_t>(seed),
                             code.data());
  if (rc != CLAB_OK) return kchk(c, rc);
  out = vobj();
  for (std::size_t j = 0; j < k; ++j) {
    Val a = varr();
    a.a.reserve(nn);
    for (std::size_t i = 0; i < nn; ++i) a.a.push_back(vals[j][sat<std::size_t>(code[j * nn + i])]);
    put(out, nm[j].c_str(), std::move(a));
  }
  return true;
}

// .sfxpre(): the values of the columns of preset kind.
inline void spre(const std::vector<Pcol> &t, const std::string &kind, double n, std::vector<std::string> &nm,
                 std::vector<std::vector<Val>> &vals) {
  nm.clear();
  vals.clear();
  for (const Pcol &p : t) {
    if (p.kind != kind) continue;
    nm.push_back(p.name);
    std::vector<Val> v;
    if (p.type == 0) {
      std::size_t a = 0;
      for (;;) {
        const std::size_t b = p.lev.find('|', a);
        v.push_back(vstr(p.lev.substr(a, b == std::string::npos ? std::string::npos : b - a)));
        if (b == std::string::npos) break;
        a = b + 1;
      }
    } else if (p.type == 1) {
      for (int x = p.lo; x <= p.hi; ++x) v.push_back(vnum(x));
    } else {
      const double m = std::max(2.0, std::floor(n / 4));
      char b[32];
      for (double x = 1; x <= m; ++x) {
        std::snprintf(b, sizeof b, "syn-%05.0f", x);
        v.push_back(vstr(b));
      }
    }
    vals.push_back(std::move(v));
  }
}

bool synfix(Ctx &c, Val &out) {
  Nv n, sd;
  CK(cknumd(c, "n", 100, n, 1, 1e7, false, true));
  CK(cknumd(c, "seed", 1, sd, 0, 2147483647.0, false, true));
  const std::vector<Pcol> t = ptab();
  const Val &k = c["kind"];
  std::vector<std::string> nm;
  std::vector<std::vector<Val>> vals;
  if (k.t == Val::NUL) {
    static const char *const ty[] = {"labels", "range", "id"};
    Val a = varr(), b = varr(), d = varr(), e = varr();
    for (const Pcol &p : t) {
      a.a.push_back(vstr(p.kind));
      b.a.push_back(vstr(p.name));
      d.a.push_back(vstr(ty[p.type]));
      e.a.push_back(vstr(p.type == 1 ? std::to_string(p.lo) + "|" + std::to_string(p.hi) : p.lev));
    }
    out = vobj();
    put(out, "kind", std::move(a));
    put(out, "column", std::move(b));
    put(out, "type", std::move(d));
    put(out, "values", std::move(e));
    return true;
  }
  if (k.t == Val::OBJ) {
    // .sfxlist()
    bool ok = !k.k.empty();
    for (std::size_t j = 0; ok && j < k.k.size(); ++j) {
      ok = !k.k[j].empty() && std::find(k.k.begin(), k.k.begin() + sat<std::ptrdiff_t>(j), k.k[j]) ==
                                  k.k.begin() + sat<std::ptrdiff_t>(j);
    }
    if (!ok) return ckstop(c, "a list `kind` must name each column once");
    for (std::size_t j = 0; j < k.k.size(); ++j) {
      const Val &v = k.a[j];
      std::vector<Val> e;
      if (v.t == Val::ARR) e = v.a;
      else e.push_back(v);
      bool good = !e.empty() && e[0].t != Val::NUL && e[0].t != Val::ARR && e[0].t != Val::OBJ;
      for (const Val &x : e) good = good && x.t == e[0].t;
      if (!good) {
        return ckstop(c, "column `%s` of `kind` must be a vector of the values it takes, with no missing values",
                      k.k[j].c_str());
      }
      nm.push_back(k.k[j]);
      vals.push_back(std::move(e));
    }
    return sdraw(c, nm, vals, n[0], sd[0], out);
  }
  const Val *s = k.t == Val::ARR && k.a.size() == 1 ? &k.a[0] : &k;
  if (s->t != Val::STR) {
    return ckstop(c, "`kind` must be the name of a preset, a named list of the values of each column, or NULL");
  }
  std::vector<std::string> fam;
  for (const Pcol &p : t) {
    const std::string f = p.kind.substr(0, p.kind.find('-'));
    if (f == s->s && (fam.empty() || fam.back() != p.kind)) fam.push_back(p.kind);
  }
  if (!fam.empty()) {
    out = vobj();
    for (std::size_t i = 0; i < fam.size(); ++i) {
      spre(t, fam[i], n[0], nm, vals);
      Val f;
      CK(sdraw(c, nm, vals, n[0], std::fmod(sd[0] + static_cast<double>(i + 1), 2147483648.0), f));
      put(out, fam[i].substr(fam[i].find('-') + 1).c_str(), std::move(f));
    }
    return true;
  }
  spre(t, s->s, n[0], nm, vals);
  if (nm.empty()) return ckstop(c, "`kind` names no preset: \"%s\"; synfix() lists them", s->s.c_str());
  return sdraw(c, nm, vals, n[0], sd[0], out);
}

// .ovrin(): text, an array of text and nulls (null missing in miss).
inline bool otxt(Ctx &c, const char *nm, std::vector<std::string> &s, std::vector<char> &miss) {
  s.clear();
  miss.clear();
  const Val &o = c[nm];
  std::vector<const Val *> e;
  if (o.t == Val::ARR) {
    for (const Val &v : o.a) e.push_back(&v);
  } else {
    e.push_back(&o);
  }
  for (const Val *v : e) {
    if (v->t != Val::STR && v->t != Val::NUL) {
      return ckstop(c, "`%s` must be text (a character vector), not %s", nm, ax::vcls(o));
    }
    s.push_back(v->t == Val::STR ? v->s : std::string());
    miss.push_back(v->t == Val::NUL);
  }
  return true;
}

// .ovrhtml(): null (left out), true or false; -1, 1 or 0.
inline bool ohtml(Ctx &c, int &h) {
  const Val &o = c["html"];
  const Val *v = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (v->t == Val::NUL && o.t != Val::ARR) {
    h = -1;
    return true;
  }
  if (v->t != Val::BOOL && v->t != Val::NUL) return ckstop(c, "`html` must be NA, TRUE or FALSE");
  h = v->t == Val::NUL ? -1 : v->b;
  return true;
}

// The text of s as the rules read it (src/ovr.cpp).
inline std::string otext(const std::string &s, int h) {
  std::string o(s.size() + 1, '\0');
  int64_t len = 0;
  clab_ovrtxt(s.data(), static_cast<int64_t>(s.size()), h, &o[0], &len);
  o.resize(sat<std::size_t>(len));
  return o;
}

// Text and nulls: one value is that value.
inline Val ostrs(const std::vector<std::string> &s, const std::vector<char> &miss) {
  Val v = varr();
  for (std::size_t i = 0; i < s.size(); ++i) v.a.push_back(miss[i] ? Val() : vstr(s[i]));
  return unbox(v);
}

bool ovrtxt(Ctx &c, Val &out) {
  std::vector<std::string> s;
  std::vector<char> m;
  CK(otxt(c, "x", s, m));
  int h = -1;
  CK(ohtml(c, h));
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (!m[i]) s[i] = otext(s[i], h);
  }
  out = ostrs(s, m);
  return true;
}

bool ovrdte(Ctx &c, Val &out) {
  std::vector<std::string> s;
  std::vector<char> m;
  CK(otxt(c, "x", s, m));
  Val v = varr();
  for (std::size_t i = 0; i < s.size(); ++i) {
    char b[16];
    if (!m[i]) clab_ovrdte(s[i].data(), static_cast<int64_t>(s[i].size()), b);
    v.a.push_back(m[i] || !b[0] ? Val() : vstr(b));
  }
  out = unbox(v);
  return true;
}

bool ovrsch(Ctx &c, Val &out) {
  int k = 0;
  CK(ckarg(c, "preset", {"siu"}, k));
  const char *v[6];
  static const char *const nms[] = {"name", "rule", "cue", "alt", "sect", "desc"};
  Val col[6];
  for (Val &a : col) a = varr();
  for (int i = 0; clab_ovrsch("siu", i, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == CLAB_OK; ++i) {
    for (int j = 0; j < 6; ++j) col[j].a.push_back(vstr(v[j]));
  }
  out = vobj();
  for (int j = 0; j < 6; ++j) put(out, nms[j], std::move(col[j]));
  return true;
}

const char *const kRules[] = {"after", "num", "date", "tag", "sent", "prev", "lines", "name", "flag", "before", "word"};

// A schema (.ovrschk()): the columns name, rule, cue, alt and sect, text
// with no missing value, known rules, names given once. Left out, the
// preset "siu".
struct Sch {
  std::vector<std::string> col[5];
  std::vector<int> rule;
};
inline bool osch(Ctx &c, Sch &s) {
  static const char *const cols[] = {"name", "rule", "cue", "alt", "sect"};
  if (!c.has("schema")) {
    const char *v[6];
    for (int i = 0; clab_ovrsch("siu", i, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == CLAB_OK; ++i) {
      for (int j = 0; j < 5; ++j) s.col[j].push_back(v[j]);
    }
  } else {
    const Val &o = c["schema"];
    bool ok = o.t == Val::OBJ;
    for (int j = 0; ok && j < 5; ++j) ok = ax::fc(o, cols[j]) != nullptr;
    if (!ok) return ckstop(c, "`schema` must be a data frame with the columns name, rule, cue, alt, sect");
    bool txt = true;
    for (int j = 0; j < 5; ++j) {
      const Val &a = *ax::fc(o, cols[j]);
      std::vector<const Val *> e;
      if (a.t == Val::ARR) {
        for (const Val &v : a.a) e.push_back(&v);
      } else {
        e.push_back(&a);
      }
      for (const Val *v : e) {
        txt = txt && v->t == Val::STR;
        s.col[j].push_back(v->t == Val::STR ? v->s : std::string());
      }
      txt = txt && s.col[j].size() == s.col[0].size() && !e.empty();
    }
    if (!txt) return ckstop(c, "the columns of `schema` must be text with no missing values");
  }
  for (const std::string &r : s.col[1]) {
    int k = -1;
    for (int q = 0; q < 11; ++q) {
      if (r == kRules[q]) k = q;
    }
    if (k < 0) {
      return ckstop(c, "`schema` has a rule that is not one of after, num, date, tag, sent, prev, lines, name, "
                       "flag, before, word: \"%s\"", r.c_str());
    }
    s.rule.push_back(k);
  }
  for (std::size_t i = 0; i < s.col[0].size(); ++i) {
    const std::string &nm = s.col[0][i];
    if (nm.empty() || std::find(s.col[0].begin(), s.col[0].begin() + sat<std::ptrdiff_t>(i), nm) !=
                          s.col[0].begin() + sat<std::ptrdiff_t>(i)) {
      return ckstop(c, "the names of `schema` must be given once each");
    }
  }
  return true;
}

// The field of rule k of the text t, null when not found, typed as R
// types it.
inline Val ofield(const std::string &t, const Sch &s, std::size_t j) {
  std::string b(2 * t.size() + 64, '\0');
  int64_t len = -1;
  clab_ovrfld(t.data(), static_cast<int64_t>(t.size()), s.rule[j], s.col[2][j].c_str(), s.col[3][j].c_str(),
              s.col[4][j].c_str(), &b[0], &len);
  if (len < 0) return Val();
  b.resize(sat<std::size_t>(len));
  const int r = s.rule[j];
  if (r == 1 || r == 3 || r == 9) return vnum(std::strtod(b.c_str(), nullptr));
  if (r == 8) return vbool(b == "TRUE");
  return vstr(b);
}

bool ovrpar(Ctx &c, Val &out) {
  std::vector<std::string> x;
  std::vector<char> m;
  CK(otxt(c, "x", x, m));
  int h = -1;
  CK(ohtml(c, h));
  Sch s;
  CK(osch(c, s));
  out = vobj();
  std::vector<Val> col(s.rule.size(), varr());
  for (std::size_t i = 0; i < x.size(); ++i) {
    const std::string t = m[i] ? std::string() : otext(x[i], h);
    for (std::size_t j = 0; j < s.rule.size(); ++j) col[j].a.push_back(m[i] ? Val() : ofield(t, s, j));
  }
  for (std::size_t j = 0; j < s.rule.size(); ++j) put(out, s.col[0][j].c_str(), std::move(col[j]));
  return true;
}

// .ovrwords(): text with no missing or empty value and no "|" (one when
// one), joined by "|"; def when left out.
inline bool owords(Ctx &c, const char *nm, bool one, const std::vector<std::string> &def, std::string &out) {
  std::vector<std::string> w = def;
  if (c.has(nm)) {
    const Val &o = c[nm];
    w.clear();
    bool ok = true;
    const std::vector<Val> e = o.t == Val::ARR ? o.a : std::vector<Val>{o};
    for (const Val &v : e) {
      ok = ok && v.t == Val::STR && !v.s.empty() && v.s.find('|') == std::string::npos;
      if (ok) w.push_back(v.s);
    }
    if (!ok || w.empty() || (one && w.size() != 1)) {
      return ckstop(c, "`%s` must be %s, not empty, with no \"|\"", nm, one ? "one text" : "text");
    }
  }
  out = ax::join(w, "|");
  return true;
}

bool ovrsoc(Ctx &c, Val &out) {
  std::vector<std::string> x;
  std::vector<char> m;
  CK(otxt(c, "x", x, m));
  std::string tg, tm, wt, hd;
  CK(owords(c, "tag", true, {"SO"}, tg));
  CK(owords(c, "term", false, {"subject official", "subject officer"}, tm));
  CK(owords(c, "wtag", true, {"WO"}, wt));
  CK(owords(c, "head", false, {"Subject Officials", "Subject Officers"}, hd));
  int h = -1;
  CK(ohtml(c, h));
  Val cnt = varr(), rul = varr(), why = varr();
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (m[i]) {
      cnt.a.emplace_back();
      rul.a.emplace_back();
      why.a.emplace_back();
      continue;
    }
    const std::string t = otext(x[i], h);
    int k = 0, r = 0;
    char w[1024];
    clab_ovrsoc(t.data(), static_cast<int64_t>(t.size()), tg.c_str(), tm.c_str(), wt.c_str(), hd.c_str(), &k, &r, w,
                sizeof w);
    cnt.a.push_back(k < 0 ? Val() : vnum(k));
    rul.a.push_back(vnum(r));
    why.a.push_back(vstr(w));
  }
  out = vobj();
  put(out, "count", std::move(cnt));
  put(out, "rule", std::move(rul));
  put(out, "reason", std::move(why));
  return true;
}

bool ovrkwd(Ctx &c, Val &out) {
  std::vector<std::string> x;
  std::vector<char> m;
  CK(otxt(c, "x", x, m));
  // .ovrvoc()
  std::vector<std::string> grp, trm;
  const Val &v = c["vocab"];
  const Val *v1 = v.t == Val::ARR && v.a.size() == 1 ? &v.a[0] : &v;
  bool ok = true;
  if (!c.has("vocab") || (v1->t == Val::STR && v1->s == "mhr")) {
    const char *g, *t;
    for (int i = 0; clab_ovrvoc("mhr", i, &g, &t) == CLAB_OK; ++i) {
      grp.push_back(g);
      trm.push_back(t);
    }
  } else if (v.t == Val::OBJ) {
    ok = !v.k.empty();
    for (std::size_t j = 0; ok && j < v.k.size(); ++j) {
      ok = !v.k[j].empty() && std::find(v.k.begin(), v.k.begin() + sat<std::ptrdiff_t>(j), v.k[j]) ==
                                  v.k.begin() + sat<std::ptrdiff_t>(j);
      const std::vector<Val> e = v.a[j].t == Val::ARR ? v.a[j].a : std::vector<Val>{v.a[j]};
      for (const Val &w : e) {
        ok = ok && w.t == Val::STR && !w.s.empty();
        if (ok) {
          grp.push_back(v.k[j]);
          trm.push_back(w.s);
        }
      }
    }
  } else {
    const std::vector<Val> e = v.t == Val::ARR ? v.a : std::vector<Val>{v};
    for (const Val &w : e) {
      ok = ok && w.t == Val::STR && !w.s.empty();
      if (ok) {
        grp.push_back(w.s);
        trm.push_back(w.s);
      }
    }
  }
  if (!ok || trm.empty()) return ckstop(c, "`vocab` must be \"mhr\", a list of words named by group, or words");
  int h = -1;
  CK(ohtml(c, h));
  std::vector<std::string> gs;
  for (const std::string &g : grp) {
    if (std::find(gs.begin(), gs.end(), g) == gs.end()) gs.push_back(g);
  }
  std::vector<Val> col(gs.size(), varr());
  Val terms = varr();
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (m[i]) {
      for (Val &cg : col) cg.a.emplace_back();
      terms.a.emplace_back();
      continue;
    }
    const std::string t = otext(x[i], h);
    std::vector<char> any(gs.size(), 0);
    std::string found;
    for (std::size_t j = 0; j < trm.size(); ++j) {
      int64_t k = 0;
      clab_ovrkwd(t.data(), static_cast<int64_t>(t.size()), trm[j].c_str(), &k);
      if (k <= 0) continue;
      any[sat<std::size_t>(std::find(gs.begin(), gs.end(), grp[j]) - gs.begin())] = 1;
      found += (found.empty() ? "" : "; ") + trm[j];
    }
    for (std::size_t g = 0; g < gs.size(); ++g) col[g].a.push_back(vbool(any[g] != 0));
    terms.a.push_back(vstr(found));
  }
  out = vobj();
  for (std::size_t g = 0; g < gs.size(); ++g) put(out, gs[g].c_str(), std::move(col[g]));
  put(out, "terms", std::move(terms));
  return true;
}

bool ovrchk(Ctx &c, Val &out) {
  Val d;
  const Val &o = c["data"];
  if (o.t != Val::OBJ) return ckstop(c, "`data` must be a data frame, not %s", ax::vcls(o));
  CK(ax::dat(c, o, "data", d));
  std::vector<std::string> nm, rl;
  if (c.has("schema")) {
    const Val &s = c["schema"];
    const Val *a = s.t == Val::OBJ ? ax::fc(s, "name") : nullptr, *b = s.t == Val::OBJ ? ax::fc(s, "rule") : nullptr;
    if (a == nullptr || b == nullptr) return ckstop(c, "`schema` must be a data frame with the columns name and rule");
    nm = ax::coll(ax::asarr(*a));
    rl = ax::coll(ax::asarr(*b));
  } else {
    const char *v[6];
    for (int i = 0; clab_ovrsch("siu", i, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == CLAB_OK; ++i) {
      nm.push_back(v[0]);
      rl.push_back(v[1]);
    }
  }
  std::vector<std::string> cols, pat;
  std::vector<int> kind;
  for (std::size_t j = 0; j < nm.size() && j < rl.size(); ++j) {
    const std::string &r = rl[j];
    const int k = r == "date" ? 0 : (r == "num" || r == "tag" || r == "before") ? 1 : r == "flag" ? 2 : -1;
    if (k < 0 || ax::fc(d, nm[j]) == nullptr) continue;
    cols.push_back(nm[j]);
    kind.push_back(k);
    pat.emplace_back();
  }
  if (c.has("shape")) {
    const Val &s = c["shape"];
    bool ok = s.t == Val::OBJ;
    for (std::size_t j = 0; ok && j < s.k.size(); ++j) {
      ok = s.a[j].t == Val::STR && !s.a[j].s.empty() && ax::fc(d, s.k[j]) != nullptr;
      if (ok) {
        cols.push_back(s.k[j]);
        kind.push_back(3);
        pat.push_back(s.a[j].s);
      }
    }
    if (!ok) return ckstop(c, "`shape` must be patterns named by columns of `data`");
  }
  static const char *const what[] = {"date", "count", "flag", "shape"};
  const std::size_t n = ax::nr(d);
  Val row = varr(), iss = varr(), wv = varr();
  std::vector<std::string> w(n);
  std::vector<int> cnt(n, 0);
  for (std::size_t j = 0; j < cols.size(); ++j) {
    const Val &col = *ax::fc(d, cols[j]);
    for (std::size_t i = 0; i < n; ++i) {
      const Val &e = col.a[i];
      std::string s;
      if (e.t == Val::NUL) continue;
      if (e.t == Val::NUM) {
        if (std::isnan(e.n)) continue;
        char b[64];
        if (e.n == std::nearbyint(e.n)) std::snprintf(b, sizeof b, "%.0f", e.n);
        s = e.n == std::nearbyint(e.n) ? std::string(b) : rfmt(e.n);
      } else if (e.t == Val::BOOL) {
        s = e.b ? "TRUE" : "FALSE";
      } else {
        s = e.t == Val::STR ? e.s : std::string();
      }
      std::size_t a = 0, z = s.size();
      while (a < z && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
      while (z > a && std::isspace(static_cast<unsigned char>(s[z - 1]))) --z;
      s = s.substr(a, z - a);
      if (s.empty()) continue;
      int ok = 0;
      clab_ovrchk(s.data(), static_cast<int64_t>(s.size()), kind[j], pat[j].c_str(), &ok);
      if (ok) continue;
      ++cnt[i];
      w[i] += (w[i].empty() ? "" : "; ") + cols[j] + ": " + what[kind[j]];
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    row.a.push_back(vnum(static_cast<double>(i + 1)));
    iss.a.push_back(vnum(cnt[i]));
    wv.a.push_back(vstr(w[i]));
  }
  out = vobj();
  put(out, "row", std::move(row));
  put(out, "issues", std::move(iss));
  put(out, "what", std::move(wv));
  return true;
}

// tabrpt(): catchk(), yoypx(), grprr() and trndrr() called as R/tabrpt.R
// calls them, their refusals and warnings given under tabrpt's name.
bool tabrpt(Ctx &c, Val &out) {
  Val d;
  {
    Ctx q{c.fn, c.in, std::string(), {}};
    if (c["data"].t != Val::OBJ || !ax::dat(q, c["data"], "data", d)) {
      return ckstop(c, "`data` must be a data frame with rows");
    }
  }
  auto names = [&](const char *w, bool many, std::vector<std::string> &v) {
    v.clear();
    const Val &o = c[w];
    const std::vector<Val> e = o.t == Val::ARR ? o.a : std::vector<Val>{o};
    bool ok = !e.empty() && (many || e.size() == 1);
    for (const Val &x : e) {
      ok = ok && x.t == Val::STR && ax::fc(d, x.s) != nullptr;
      if (ok) v.push_back(x.s);
    }
    return ok || ckstop(c, "`%s` must name %s of `data`", w, many ? "columns" : "one column");
  };
  std::vector<std::string> vn, pn, by, po;
  CK(names("value", false, vn));
  CK(names("prd", false, pn));
  const bool hb = c.has("by"), hp = c.has("pop");
  if (hb) CK(names("by", true, by));
  if (hp) CK(names("pop", false, po));
  // the columns checked under the names of tabrpt()'s arguments, as R does:
  // the steps would name their own (`x`, `n`)
  auto nums = [&](const char *w, const std::string &col, const char *rng, double lo, bool open) -> bool {
    for (const Val &e : ax::fc(d, col)->a) {
      if (e.t != Val::NUM || !std::isfinite(e.n) || (open ? e.n <= lo : e.n < lo)) {
        return ckstop(c, "`%s` must name a column of finite numbers%s with no missing values", w, rng);
      }
    }
    return true;
  };
  CK(nums("value", vn[0], " from 0", 0.0, false));
  CK(nums("prd", pn[0], "", -HUGE_VAL, false));
  if (hp) CK(nums("pop", po[0], " greater than 0", 0.0, true));
  const Val &xv = *ax::fc(d, vn[0]), &pv = *ax::fc(d, pn[0]);
  const std::size_t n = ax::nr(d);
  std::vector<std::string> g(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < by.size(); ++j) g[i] += (j ? " / " : "") + ax::vlab(ax::fc(d, by[j])->a[i]);
  }
  {
    // two groups with one label are refused, as R does: the steps would
    // take them for one group
    std::vector<std::string> kl, ll;
    for (std::size_t i = 0; hb && i < n; ++i) {
      std::string k;
      for (std::size_t j = 0; j < by.size(); ++j) {
        const Val &e = ax::fc(d, by[j])->a[i];
        k += (j ? "\r" : "") + ckey::esc(ax::vlab(e), ax::vna(e));
      }
      if (std::find(kl.begin(), kl.end(), k) != kl.end()) continue;
      if (std::find(ll.begin(), ll.end(), g[i]) != ll.end()) {
        return ckstop(c, "two groups of `by` have the label %s: rename a value", g[i].c_str());
      }
      kl.push_back(k);
      ll.push_back(g[i]);
    }
  }
  auto arg = [&](Val &a, const char *k) {
    if (c.has(k)) put(a, k, c[k]);
  };
  out = vobj();
  Val r;
  if (hb) {
    Val a = vobj(), x = vobj();
    for (const std::string &b : by) put(x, b.c_str(), *ax::fc(d, b));
    put(a, "x", std::move(x));
    CK(ax::call(c, c.fn, catchk, a, r));
    put(out, "check", std::move(r));
  } else {
    put(out, "check", Val());
  }
  {
    Val a = vobj();
    put(a, "x", xv);
    put(a, "prd", pv);
    if (hb) put(a, "by", vstrs(g));
    for (const char *k : {"rnd", "kind", "level", "adj", "alpha"}) arg(a, k);
    CK(ax::call(c, c.fn, yoypx, a, r));
    put(out, "change", std::move(r));
  }
  if (hp) {
    Val a = vobj();
    put(a, "x", xv);
    put(a, "n", *ax::fc(d, po[0]));
    std::vector<std::string> gl = g;
    if (!hb) {
      for (std::size_t i = 0; i < n; ++i) gl[i] = ax::vlab(pv.a[i]);
    }
    put(a, "grp", vstrs(gl));
    for (const char *k : {"per", "level"}) arg(a, k);
    if (!c.has("per")) put(a, "per", vnum(1000.0)); // tabrpt()'s default, not grprr()'s
    CK(ax::call(c, c.fn, grprr, a, r));
    put(out, "rates", std::move(r));
  } else {
    put(out, "rates", Val());
  }
  const std::vector<double> x = ax::colv(xv), p = ax::colv(pv);
  std::vector<double> e;
  if (hp) e = ax::colv(*ax::fc(d, po[0]));
  std::vector<std::string> gg = hb ? g : std::vector<std::string>(n, "all"), ug;
  for (const std::string &k : gg) {
    if (std::find(ug.begin(), ug.end(), k) == ug.end()) ug.push_back(k);
  }
  Val tr = vobj();
  for (const std::string &k : ug) {
    std::vector<double> t;
    for (std::size_t i = 0; i < n; ++i) {
      if (gg[i] == k) t.push_back(p[i]);
    }
    std::sort(t.begin(), t.end());
    t.erase(std::unique(t.begin(), t.end()), t.end());
    std::vector<double> y(t.size(), 0.0), ex(t.size(), 0.0);
    double sy = 0;
    for (std::size_t s = 0; s < t.size(); ++s) {
      for (std::size_t i = 0; i < n; ++i) {
        if (gg[i] != k || p[i] != t[s]) continue;
        y[s] += x[i];
        if (hp) ex[s] += e[i];
      }
      sy += y[s];
    }
    if (t.size() < 3 || !(sy > 0)) {
      put(tr, k.c_str(), Val());
      continue;
    }
    Val a = vobj();
    put(a, "y", vnums(y));
    put(a, "x", vnums(t));
    if (hp) put(a, "expo", vnums(ex));
    arg(a, "level");
    CK(ax::call(c, c.fn, trndrr, a, r));
    put(tr, k.c_str(), std::move(r));
  }
  put(out, "trend", std::move(tr));
  return true;
}

}  // namespace ovr
