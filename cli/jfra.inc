// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The forensic functions of 0.1.0 written in R (R/frau.R and one file
// each): lrfpp(), hapmp(), lrverb(), lrdec(), sslr(), scrlr(), lrperf(),
// bbxerr(), hwex(), betaw(), ncpost(), ncntst(), semilr(), alfreq() and
// dviscr(), for clab_jrun(), with the checks of R in their order and words
// and the arithmetic in R's order. Draws come from clab_unif(), the
// generator of cunif(), so a seed gives the numbers R gives; outside R a
// function that draws needs `seed`. A data frame is an object of columns.

namespace fra {

using Strs = std::vector<std::string>;

// R's sum() of doubles: added in long double.
inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

inline double lprod(const std::vector<double> &x) {
  long double s = 1;
  for (double e : x) s *= e;
  return static_cast<double>(s);
}

// mean() of R: long double sum, then the correction pass
inline double rmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double e : x) s += e;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double e : x) t += e - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// quantile(x, p, type = 7, names = FALSE) of the values that are not NaN
inline double q7(std::vector<double> x, double p) {
  x.erase(std::remove_if(x.begin(), x.end(), [](double v) { return std::isnan(v); }), x.end());
  if (x.empty()) return NA;
  std::sort(x.begin(), x.end());
  const double ix = 1 + static_cast<double>(x.size() - 1) * p;
  const double lo = std::floor(ix), hi = std::ceil(ix);
  const double a = x[static_cast<std::size_t>(lo) - 1], b = x[static_cast<std::size_t>(hi) - 1];
  const double h = ix - lo;
  if (ix > lo && b != a) return (1 - h) * a + h * b;
  return a;
}

// the uniforms of cunif(n, seed)
inline std::vector<double> unif(double seed, std::size_t n) {
  std::vector<double> u(n);
  if (n) clab_unif(seed, sat<int>(n), u.data());
  return u;
}

// "a, b and c"
inline std::string andl(const Strs &x) {
  std::string s;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (i) s += i + 1 == x.size() ? " and " : ", ";
    s += x[i];
  }
  return s;
}

// one value as R's as.character() writes it; false for NA
inline bool lab1(const Val &e, std::string &s) {
  if (e.t == Val::STR) s = e.s;
  else if (e.t == Val::NUM) s = rfmt(e.n);
  else if (e.t == Val::BOOL) s = e.b ? "TRUE" : "FALSE";
  else return false;
  return true;
}

// the elements of a vector (one value: itself)
inline std::vector<Val> elems(const Val &o) {
  if (o.t == Val::ARR) return o.a;
  if (o.t == Val::NUL) return {};
  if (o.t == Val::OBJ) return o.a;
  return {o};
}

// .frdf(): an object with the columns
inline bool df(Ctx &c, const Val &o, std::initializer_list<const char *> cols, const char *what, bool null = false) {
  bool ok = o.t == Val::OBJ;
  Strs cs;
  for (const char *k : cols) {
    cs.push_back(k);
    bool has = false;
    for (const std::string &n : o.k) has = has || n == k;
    ok = ok && has;
  }
  if (!ok) return ckstop(c, "`%s` must be %sa data frame with columns %s", what, null ? "NULL or " : "", andl(cs).c_str());
  /* The columns of a data frame are the same length by definition, and a
   * command is entitled to index one of them by another's length. A ragged
   * object reached betaw() that way and the shorter columns were read past
   * their end, which the fuzzer reported as a use-after-free. */
  std::size_t nrow = 0;
  bool seen = false;
  for (const char *k : cols) {
    for (std::size_t i = 0; i < o.k.size(); ++i) {
      if (o.k[i] != k) continue;
      const Val &colv = o.a[i];
      if (colv.t == Val::NUL) continue;
      const std::size_t n = colv.t == Val::ARR ? colv.a.size() : 1;
      if (!seen) {
        nrow = n;
        seen = true;
      } else if (n != nrow) {
        return ckstop(c, "`%s` columns differ in length: %lld and %lld (`%s`)",
                      what, static_cast<long long>(nrow),
                      static_cast<long long>(n), k);
      }
      break;
    }
  }
  return true;
}

inline const Val &col(const Val &o, const char *nm) {
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == nm) return o.a[i];
  }
  return nul;
}

// .frlab(): labels with no missing value
inline bool labs(Ctx &c, const Val &o, const std::string &what, Strs &s) {
  s.clear();
  for (const Val &e : elems(o)) {
    std::string x;
    if (!lab1(e, x)) return ckstop(c, "`%s` must be labels with no missing values", what.c_str());
    s.push_back(x);
  }
  return true;
}

inline int idx(const Strs &s, const std::string &x) {
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (s[i] == x) return sat<int>(i);
  }
  return -1;
}

// the frequency table by marker in order of first appearance
struct Fq {
  Strs loc;
  std::vector<Strs> al;
  std::vector<std::vector<double>> f;
  int at(const std::string &l) const { return idx(loc, l); }
  // the frequency of allele a at marker i; -1 when not listed
  double get(int i, const std::string &a) const {
    if (i < 0) return -1;
    const int j = idx(al[sat<std::size_t>(i)], a);
    return j < 0 ? -1 : f[sat<std::size_t>(i)][sat<std::size_t>(j)];
  }
};

// .frfq()
inline bool frfq(Ctx &c, const Val &o, Fq &q, const char *what = "freq", const char *cn = "freq") {
  q = Fq();
  CK(df(c, o, {"locus", "allele", cn}, what));
  Strs lc, al;
  CK(labs(c, col(o, "locus"), std::string(what) + "$locus", lc));
  CK(labs(c, col(o, "allele"), std::string(what) + "$allele", al));
  Dv f;
  const Val &fv = col(o, cn);
  bool bad = readd(fv, f) != NUM || f.n() != lc.size();
  for (double x : f.v) bad = bad || std::isnan(x) || x <= 0 || x > 1;
  for (const Val &e : elems(fv)) bad = bad || e.t == Val::BOOL;
  if (bad) return ckstop(c, "`%s$%s` must be numbers above 0 and at most 1", what, cn);
  if (f.n() == 0) return ckstop(c, "`%s` must have at least one row", what);
  for (std::size_t i = 0; i < lc.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (lc[i] == lc[j] && al[i] == al[j]) return ckstop(c, "`%s` lists an allele twice at one marker", what);
    }
  }
  for (std::size_t i = 0; i < lc.size(); ++i) {
    int k = q.at(lc[i]);
    if (k < 0) {
      q.loc.push_back(lc[i]);
      q.al.emplace_back();
      q.f.emplace_back();
      k = sat<int>(q.loc.size() - 1);
    }
    q.al[sat<std::size_t>(k)].push_back(al[i]);
    q.f[sat<std::size_t>(k)].push_back(f[i]);
  }
  for (std::size_t k = 0; k < q.loc.size(); ++k) {
    if (lsum(q.f[k]) > 1 + 1e-9) return ckstop(c, "`%s` sums above 1 at marker %s", what, q.loc[k].c_str());
  }
  return true;
}

// reference profiles by id (order of first appearance), each a list of
// markers with two alleles
struct Prof {
  Strs loc, a1, a2;
  const std::string *gt(const std::string &l, int k) const {
    const int i = idx(loc, l);
    if (i < 0) return nullptr;
    return k == 0 ? &a1[sat<std::size_t>(i)] : &a2[sat<std::size_t>(i)];
  }
};
struct Ref {
  Strs id;
  std::vector<Prof> p;
  int at(const std::string &x) const { return idx(id, x); }
};

// .frref()
inline bool frref(Ctx &c, const Val &o, Ref &r, const char *what = "ref") {
  r = Ref();
  if (o.t == Val::NUL) return true;
  CK(df(c, o, {"id", "locus", "a1", "a2"}, what, true));
  Strs id, lc, a1, a2;
  const std::string w(what);
  CK(labs(c, col(o, "id"), w + "$id", id));
  CK(labs(c, col(o, "locus"), w + "$locus", lc));
  CK(labs(c, col(o, "a1"), w + "$a1", a1));
  CK(labs(c, col(o, "a2"), w + "$a2", a2));
  for (std::size_t i = 0; i < id.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (id[i] == id[j] && lc[i] == lc[j]) {
        return ckstop(c, "`%s` gives one profile two genotypes at one marker", what);
      }
    }
  }
  for (std::size_t i = 0; i < id.size(); ++i) {
    int k = r.at(id[i]);
    if (k < 0) {
      r.id.push_back(id[i]);
      r.p.emplace_back();
      k = sat<int>(r.id.size() - 1);
    }
    Prof &p = r.p[sat<std::size_t>(k)];
    p.loc.push_back(lc[i]);
    p.a1.push_back(a1[i]);
    p.a2.push_back(a2[i]);
  }
  return true;
}

// .frids()
inline bool frids(Ctx &c, const Val &o, const Ref &r, const char *what, Strs &x) {
  x.clear();
  if (o.t == Val::NUL) return true;
  CK(labs(c, o, what, x));
  for (const std::string &s : x) {
    if (r.at(s) < 0) return ckstop(c, "`%s` names %s, not a profile of `ref`", what, s.c_str());
  }
  for (std::size_t i = 0; i < x.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (x[i] == x[j]) return ckstop(c, "`%s` names a profile twice", what);
    }
  }
  return true;
}

// .frgt()
inline bool frgt(Ctx &c, const Ref &r, const std::string &id, const std::string &l, Strs &g) {
  const Prof &p = r.p[sat<std::size_t>(r.at(id))];
  const std::string *a = p.gt(l, 0);
  if (a == nullptr) return ckstop(c, "profile %s has no genotype at marker %s", id.c_str(), l.c_str());
  g = {*a, *p.gt(l, 1)};
  return true;
}

// .frgts(): unordered genotypes (i <= j) by i then j, from 0
inline std::vector<std::array<int, 2>> gts(int k) {
  std::vector<std::array<int, 2>> g;
  for (int i = 0; i < k; ++i) {
    for (int j = i; j < k; ++j) g.push_back({i, j});
  }
  return g;
}

// .frpx(): inclusion and exclusion, subsets by size then as combn() lists them
inline double frpx(double P, const std::vector<double> &pu, int x) {
  const int k = sat<int>(pu.size());
  if (k > 2 * x) return 0;
  double s = 0;
  for (int m = 0; m <= k; ++m) {
    std::vector<int> t(sat<std::size_t>(m));
    for (int i = 0; i < m; ++i) t[sat<std::size_t>(i)] = i;
    while (true) {
      long double ss = 0;
      for (int i : t) ss += pu[sat<std::size_t>(i)];
      s = s + ((m % 2) ? -1.0 : 1.0) * rpow(P - static_cast<double>(ss), 2.0 * x);
      int i = m - 1;
      while (i >= 0 && t[sat<std::size_t>(i)] == k - m + i) --i;
      if (i < 0) break;
      ++t[sat<std::size_t>(i)];
      for (int j = i + 1; j < m; ++j) t[sat<std::size_t>(j)] = t[sat<std::size_t>(j - 1)] + 1;
    }
  }
  return std::max(s, 0.0);
}

// .frmix(): alleles seen by marker, first appearance
struct Mix {
  Strs loc;
  std::vector<Strs> e;
  Fq f;
};
inline bool frmix(Ctx &c, const Val &o, const Val &freq, Mix &m, const char *what = "mix") {
  m = Mix();
  CK(df(c, o, {"locus", "allele"}, what));
  const std::string w(what);
  if (elems(col(o, "locus")).empty()) return ckstop(c, "`%s` must have at least one allele", what);
  Strs lc, al;
  CK(labs(c, col(o, "locus"), w + "$locus", lc));
  CK(labs(c, col(o, "allele"), w + "$allele", al));
  CK(frfq(c, freq, m.f));
  for (std::size_t i = 0; i < lc.size(); ++i) {
    int k = idx(m.loc, lc[i]);
    if (k < 0) {
      m.loc.push_back(lc[i]);
      m.e.emplace_back();
      k = sat<int>(m.loc.size() - 1);
    }
    Strs &e = m.e[sat<std::size_t>(k)];
    if (idx(e, al[i]) < 0) e.push_back(al[i]);
  }
  for (std::size_t k = 0; k < m.loc.size(); ++k) {
    const int fi = m.f.at(m.loc[k]);
    for (const std::string &a : m.e[k]) {
      if (m.f.get(fi, a) < 0) {
        return ckstop(c, "allele %s at marker %s is not in `freq`", a.c_str(), m.loc[k].c_str());
      }
    }
  }
  return true;
}

// a level in (0, 1)
inline bool lev(Ctx &c, double &level) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d, 0, 1));
  level = d[0];
  if (level == 0 || level == 1) return ckstop(c, "`level` must be in (0, 1)");
  return true;
}

// .ckflag()
inline bool flag(Ctx &c, const char *nm, bool &b) {
  b = false;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  const Val *e = &o;
  if (o.t == Val::ARR && o.a.size() == 1) e = &o.a[0];
  if (e->t != Val::BOOL) return ckstop(c, "`%s` must be TRUE or FALSE", nm);
  b = e->b;
  return true;
}

// .frlr(): numbers from 0 (pos: positive finite), at least one
inline bool frlr(Ctx &c, const char *nm, bool pos, std::vector<double> &x) {
  Dv d;
  const Got g = readd(c[nm], d);
  bool bad = g != NUM || d.n() == 0;
  for (const Val &e : elems(c[nm])) bad = bad || e.t == Val::BOOL;
  for (double v : d.v) bad = bad || std::isnan(v) || v < 0 || (pos && (v == 0 || !std::isfinite(v)));
  if (bad) return ckstop(c, "`%s` must be %s numbers, at least one", nm, pos ? "positive finite" : "non-negative");
  x = d.v;
  return true;
}

inline Val strs(const Strs &s, const std::vector<char> &na) {
  Val v = varr();
  for (std::size_t i = 0; i < s.size(); ++i) v.a.push_back(na.empty() || !na[i] ? vstr(s[i]) : Val());
  return v;
}

inline Val lgls(const std::vector<int> &b) {
  Val v = varr();
  for (int x : b) v.a.push_back(x < 0 ? Val() : vbool(x != 0));
  return v;
}

inline Val named(const Strs &nm, const std::vector<double> &x) {
  Val o = vobj();
  for (std::size_t i = 0; i < nm.size(); ++i) put(o, nm[i].c_str(), vnum(na(x[i])));
  return o;
}

}  // namespace fra

namespace fra {

bool lrfpp(Ctx &c, Val &out) {
  Nv m, f, fn;
  CK(cknum(c, c["m"], "m", m, false, 0, 1));
  for (double x : m.v) {
    if (x == 0) return ckstop(c, "`m` must be above 0");
  }
  CK(cknum(c, c["f"], "f", f, false, 0, 1));
  if (c.has("fn")) {
    CK(cknum(c, c["fn"], "fn", fn, false, 0, 1));
  } else {
    fn.v.assign(1, 0.0);
  }
  for (double x : f.v) {
    if (x == 1) return ckstop(c, "`f` must be below 1");
  }
  for (double x : fn.v) {
    if (x == 1) return ckstop(c, "`fn` must be below 1");
  }
  const std::size_t k = std::max({m.n(), f.n(), fn.n()});
  for (std::size_t n : {m.n(), f.n(), fn.n()}) {
    if (n != 1 && n != k) return ckstop(c, "`m`, `f` and `fn` must have one length, or length 1");
  }
  std::vector<double> a(k), b(k), d(k), lr(k), l10(k);
  for (std::size_t i = 0; i < k; ++i) {
    a[i] = m[m.n() == 1 ? 0 : i];
    b[i] = f[f.n() == 1 ? 0 : i];
    d[i] = fn[fn.n() == 1 ? 0 : i];
    lr[i] = (1 - d[i]) / (a[i] * (1 - d[i]) + b[i] * (1 - a[i]));
    l10[i] = std::log10(lr[i]);
  }
  Frame fr;
  fr.num("m", a);
  fr.num("f", b);
  fr.num("fn", d);
  fr.num("lr", lr);
  fr.num("log10lr", l10);
  out = fr.o;
  return true;
}

bool hapmp(Ctx &c, Val &out) {
  int mt = 0;
  CK(ckarg(c, "mthd", {"aug", "count", "cp"}, mt));
  Nv x, n, th, lv;
  CK(cknum(c, c["x"], "x", x, false, 0, HUGE_VAL, false, true));
  CK(cknum(c, c["n"], "n", n, false, 1, HUGE_VAL, false, true));
  CK(cknumd(c, "theta", 0, th, 0, 1));
  if (th[0] == 1) return ckstop(c, "`theta` must be below 1");
  CK(cknumd(c, "level", 0.95, lv, 0, 1));
  const double level = lv[0];
  if (level == 0 || level == 1) return ckstop(c, "`level` must be in (0, 1)");
  const std::size_t k = std::max(x.n(), n.n());
  if ((x.n() != 1 && x.n() != k) || (n.n() != 1 && n.n() != k)) {
    return ckstop(c, "`x` and `n` must have one length, or length 1");
  }
  std::vector<double> xs(k), ns(k), p(k), mp(k), lr(k), l10(k);
  for (std::size_t i = 0; i < k; ++i) {
    xs[i] = x[x.n() == 1 ? 0 : i];
    ns[i] = n[n.n() == 1 ? 0 : i];
    if (xs[i] > ns[i]) return ckstop(c, "`x` must not be above `n`");
  }
  for (std::size_t i = 0; i < k; ++i) {
    if (mt == 1 && xs[i] == 0) return ckstop(c, "`x` must be above 0 with mthd \"count\"");
  }
  for (std::size_t i = 0; i < k; ++i) {
    p[i] = mt == 0 ? (xs[i] + 1) / (ns[i] + 1)
         : mt == 1 ? xs[i] / ns[i]
                   : (xs[i] < ns[i] ? clab_qbeta(level, xs[i] + 1, std::max(ns[i] - xs[i], 1.0), 1) : 1);
    mp[i] = th[0] + (1 - th[0]) * p[i];
    lr[i] = 1 / mp[i];
    l10[i] = -std::log10(mp[i]);
  }
  Frame fr;
  fr.num("x", xs);
  fr.num("n", ns);
  fr.num("pi", p);
  fr.num("mp", mp);
  fr.num("lr", lr);
  fr.num("log10lr", l10);
  out = fr.o;
  return true;
}

bool lrverb(Ctx &c, Val &out) {
  int sc = 0;
  CK(ckarg(c, "scale", {"enfsi", "nordgaard", "jeffreys"}, sc));
  Dv d;
  bool bad = readd(c["lr"], d) != NUM || d.n() == 0;
  for (const Val &e : elems(c["lr"])) bad = bad || e.t == Val::BOOL;
  for (double v : d.v) bad = bad || (!std::isnan(v) && v < 0);
  if (bad) return ckstop(c, "`lr` must be numbers from 0, at least one");
  static const char *const we[] = {"no support", "weak support", "moderate support", "moderately strong support",
                                   "strong support", "very strong support", "extremely strong support"};
  static const char *const wn[] = {"support neither one nor the other", "support to some extent", "support",
                                   "strong support", "extremely strong support"};
  static const char *const wj[] = {"second proposition supported", "not worth more than a bare mention",
                                   "substantial", "strong", "very strong", "decisive"};
  const std::size_t n = d.n();
  std::vector<double> lr(n), l10(n), g(n);
  Strs w(n), fv(n);
  std::vector<char> na1(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const double x = d[i];
    lr[i] = std::isnan(x) ? NA : x;
    l10[i] = std::isnan(x) ? NA : std::log10(x);
    if (std::isnan(x)) {
      g[i] = NA;
      na1[i] = 1;
      continue;
    }
    int k = 0;
    if (sc == 0) {
      // |log10| is compared with whole numbers, and an exact power of ten sits
      // on the boundary: std::log10(1000) is 3.0 to within an ulp either way,
      // so x87 graded 1000 as 4 where SSE grades it 3. Rounding to twelve
      // decimals puts both on the same side without moving any real value,
      // since the bands are a decade apart.
      const double a = std::round(std::fabs(l10[i]) * 1e12) / 1e12;
      const double br[] = {0, 1, 2, 3, 4, 6};
      for (double b : br) k += a > b;
      if (a == 0) k = 0;
      if (l10[i] < 0) k = -k;
      w[i] = we[std::abs(k)];
    } else if (sc == 1) {
      const double br[] = {1.0 / 6, 6, 100, 6000, 1e6};
      for (double b : br) k += x >= b;
      k -= 1;
      // br[0], a double: the constant 1.0 / 6 is a long double where the
      // arithmetic carries excess precision (x87), and 1/6 itself then fell
      // below it
      if (x < br[0]) {
        const double bn[] = {-1.0 / 100, -1.0 / 6000, -1e-6};
        int j = 0;
        for (double b : bn) j += -x >= b;
        k = -1 - j;
      }
      w[i] = wn[std::abs(k)];
    } else {
      const double br[] = {1, std::pow(10.0, 0.5), 10, std::pow(10.0, 1.5), 100};
      for (double b : br) k += x > b;
      w[i] = wj[k];
    }
    g[i] = k;
    fv[i] = k > 0 ? "first" : k < 0 ? "second" : sc == 2 ? "second" : "neither";
  }
  Frame fr;
  fr.num("lr", lr);
  fr.num("log10lr", l10);
  fr.num("grade", g);
  fr.add("words", strs(w, na1));
  fr.add("favours", strs(fv, na1));
  out = fr.o;
  return true;
}

bool lrdec(Ctx &c, Val &out) {
  std::vector<double> lr;
  CK(frlr(c, "lr", false, lr));
  Nv pr, al, as;
  CK(cknum(c, c["prior"], "prior", pr, false, 0, 1));
  for (double v : pr.v) {
    if (v == 0 || v == 1) return ckstop(c, "`prior` must be strictly between 0 and 1");
  }
  if (pr.n() != 1 && pr.n() != lr.size()) return ckstop(c, "`prior` must have length 1 or that of `lr`");
  CK(cknumd(c, "alpha", 0.001, al, 0, 1));
  CK(cknumd(c, "astar", 0.01, as, 0, 1));
  const double a = al[0], s = as[0];
  if (!(a > 0 && a < s && s < 1)) return ckstop(c, "`alpha` and `astar` must satisfy 0 < alpha < astar < 1");
  const std::size_t n = lr.size();
  std::vector<double> p(n), po(n), e1(n), e2(n), e3(n);
  Strs dec(n);
  for (std::size_t i = 0; i < n; ++i) {
    p[i] = pr[pr.n() == 1 ? 0 : i];
    po[i] = std::isinf(lr[i]) ? 1 : p[i] * lr[i] / (p[i] * lr[i] + 1 - p[i]);
    e1[i] = po[i];
    e2[i] = 1 - a;
    e3[i] = (1 - s) * po[i] + 1 - po[i];
    dec[i] = (e2[i] >= e3[i] && e2[i] >= e1[i]) ? "inc" : e3[i] >= e1[i] ? "excl" : "id";
  }
  Frame fr;
  fr.num("lr", lr);
  fr.num("prior", p);
  fr.num("post", po);
  fr.num("eu1", e1);
  fr.num("eu2", e2);
  fr.num("eu3", e3);
  fr.str("dec", dec);
  if (c.has("rl")) {
    Nv rl;
    CK(cknum(c, c["rl"], "rl", rl, true, -HUGE_VAL, HUGE_VAL, true));
    std::vector<double> lm(n);
    std::vector<int> act(n);
    for (std::size_t i = 0; i < n; ++i) {
      lm[i] = rl[0] * (1 - p[i]) / p[i];
      act[i] = p[i] / (1 - p[i]) * lr[i] > rl[0];
    }
    fr.num("lrmin", lm);
    fr.add("act", lgls(act));
  }
  const double lo = a / s;
  std::vector<double> cut = lo <= 1 - a ? std::vector<double>{lo, 1 - a, NA} : std::vector<double>{NA, NA, 1 / (1 + s)};
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "cut", named({"lo", "hi", "mid"}, cut));
  return true;
}

// .sscov(): a p x p symmetric matrix, column-major
inline bool sscov(Ctx &c, const char *what, int p, std::vector<double> &v) {
  Nv d;
  CK(cknum(c, c[what], what, d, false));
  if (d.nr < 0) {
    if (p != 1 || d.n() != 1) return ckstop(c, "`%s` must be a %d x %d matrix", what, p, p);
    d.nr = d.nc = 1;
  }
  bool sym = d.nr == p && d.nc == p;
  if (sym) {
    double mx = 0, dv = 0;
    for (double x : d.v) mx = std::max(mx, std::fabs(x));
    for (int i = 0; i < p; ++i) {
      for (int j = 0; j < p; ++j) dv = std::max(dv, std::fabs(d.v[sat<std::size_t>(i + j * p)] - d.v[sat<std::size_t>(j + i * p)]));
    }
    sym = dv <= 1e-10 * mx;
  }
  if (!sym) return ckstop(c, "`%s` must be a symmetric %d x %d matrix", what, p, p);
  v = d.v;
  return true;
}

// .ssld(): the normal log density by the Cholesky factor
inline bool ssld(Ctx &c, const std::vector<double> &x, const std::vector<double> &m, std::vector<double> v,
                 const char *what, double &ld) {
  const int p = sat<int>(x.size());
  auto at = [&](int i, int j) -> double & { return v[sat<std::size_t>(i + j * p)]; };
  for (int j = 0; j < p; ++j) {
    double s = at(j, j);
    for (int k = 0; k < j; ++k) s -= at(k, j) * at(k, j);
    if (!(s > 0)) return ckstop(c, "`%s` must be positive definite", what);
    at(j, j) = std::sqrt(s);
    for (int i = j + 1; i < p; ++i) {
      double t = at(j, i);
      for (int k = 0; k < j; ++k) t -= at(k, j) * at(k, i);
      at(j, i) = t / at(j, j);
    }
  }
  std::vector<double> z(sat<std::size_t>(p));
  double q = 0, lg = 0;
  for (int i = 0; i < p; ++i) {
    double t = x[sat<std::size_t>(i)] - m[sat<std::size_t>(i)];
    for (int k = 0; k < i; ++k) t -= at(k, i) * z[sat<std::size_t>(k)];
    z[sat<std::size_t>(i)] = t / at(i, i);
    q += z[sat<std::size_t>(i)] * z[sat<std::size_t>(i)];
    lg += std::log(at(i, i));
  }
  ld = -0.5 * p * std::log(2 * 3.14159265358979323846) - lg - 0.5 * q;
  return true;
}

bool sslr(Ctx &c, Val &out) {
  Nv eu, es, mu;
  CK(cknum(c, c["eu"], "eu", eu, false));
  const int p = sat<int>(eu.n());
  CK(cknum(c, c["es"], "es", es, false));
  if (es.nr < 0) {
    if (p != 1) return ckstop(c, "`es` must be a matrix with %d columns", p);
    es.nr = sat<int>(es.n());
    es.nc = 1;
  }
  if (es.nc != p) return ckstop(c, "`es` must have %d columns", p);
  CK(cknum(c, c["mu"], "mu", mu, false));
  if (sat<int>(mu.n()) != p) return ckstop(c, "`mu` must have one value per feature, %d", p);
  std::vector<double> cb, cu, cs;
  CK(sscov(c, "cb", p, cb));
  CK(sscov(c, "cu", p, cu));
  if (c.has("cs")) {
    CK(sscov(c, "cs", p, cs));
  } else {
    cs = cu;
  }
  const int m = es.nr;
  std::vector<double> mb(sat<std::size_t>(p)), v0(cu), v1(cu);
  for (int j = 0; j < p; ++j) {
    long double s = 0;
    for (int i = 0; i < m; ++i) s += es.v[sat<std::size_t>(i + j * m)];
    mb[sat<std::size_t>(j)] = static_cast<double>(s / m);
  }
  for (std::size_t i = 0; i < v0.size(); ++i) {
    v0[i] = cu[i] + cs[i] / m;
    v1[i] = cb[i] + cu[i];
  }
  double l0 = 0, l1 = 0;
  CK(ssld(c, eu.v, mb, v0, "cu + cs / m", l0));
  CK(ssld(c, eu.v, mu.v, v1, "cb + cu", l1));
  out = vobj();
  put(out, "lr", vnum(std::exp(l0 - l1)));
  put(out, "log10lr", vnum((l0 - l1) / std::log(10.0)));
  put(out, "ln0", vnum(l0));
  put(out, "ln1", vnum(l1));
  put(out, "m", vnum(m));
  return true;
}

// var() of R
inline double rvar(const std::vector<double> &x) {
  const double m = rmean(x);
  long double s = 0;
  for (double v : x) s += (v - m) * (v - m);
  return static_cast<double>(s / static_cast<long double>(x.size() - 1));
}

// stats::bw.nrd0()
inline double nrd0(const std::vector<double> &x) {
  const double hi = std::sqrt(rvar(x));
  const double iqr = q7(x, 0.75) - q7(x, 0.25);
  double lo = std::min(hi, iqr / 1.34);
  if (!(lo != 0)) {
    lo = hi;
    if (!(lo != 0)) lo = std::fabs(x[0]);
    if (!(lo != 0)) lo = 1;
  }
  return 0.9 * lo * std::pow(static_cast<double>(x.size()), -0.2);
}

bool scrlr(Ctx &c, Val &out) {
  int mt = 0;
  CK(ckarg(c, "mthd", {"logit", "gauss", "kde"}, mt));
  Nv xv, sv, dv;
  CK(cknum(c, c["x"], "x", xv, false));
  CK(cknum(c, c["same"], "same", sv, false));
  CK(cknum(c, c["diff"], "diff", dv, false));
  if (sv.n() < 2 || dv.n() < 2) return ckstop(c, "`same` and `diff` must have at least two scores each");
  double level = 0;
  CK(lev(c, level));
  std::vector<double> all(sv.v);
  all.insert(all.end(), dv.v.begin(), dv.v.end());
  if (rvar(all) == 0) return ckstop(c, "the calibration scores do not vary");
  const double z = clab_qnorm((1 + level) / 2);
  const std::vector<double> &x = xv.v, &s = sv.v, &d = dv.v;
  const std::size_t nx = x.size();
  const double ns = static_cast<double>(s.size()), nd = static_cast<double>(d.size()), n = ns + nd;
  std::vector<double> l(nx), se(nx, NA);
  Val par = vobj();
  if (mt == 1) {
    const double ms = rmean(s), md = rmean(d);
    long double q = 0;
    for (double v : s) q += (v - ms) * (v - ms);
    long double q2 = 0;
    for (double v : d) q2 += (v - md) * (v - md);
    const double s2 = (static_cast<double>(q) + static_cast<double>(q2)) / (n - 2);
    if (s2 == 0) return ckstop(c, "the scores do not vary within the classes");
    const double b = (ms - md) / s2, a = -b * (ms + md) / 2;
    for (std::size_t i = 0; i < nx; ++i) {
      l[i] = a + b * x[i];
      se[i] = std::sqrt((x[i] - ms) * (x[i] - ms) / (s2 * ns) + (x[i] - md) * (x[i] - md) / (s2 * nd) +
                        2 * l[i] * l[i] / (n - 2));
    }
    put(par, "a", vnum(a));
    put(par, "b", vnum(b));
  } else if (mt == 0) {
    const double smin = *std::min_element(s.begin(), s.end()), smax = *std::max_element(s.begin(), s.end());
    const double dmin = *std::min_element(d.begin(), d.end()), dmax = *std::max_element(d.begin(), d.end());
    if (smin >= dmax || smax <= dmin) {
      return ckstop(c, "the same-source and different-source scores are separated: logistic regression has no "
                       "finite fit; use mthd = \"gauss\"");
    }
    const std::size_t m = all.size();
    std::vector<double> y(m), w(m);
    for (std::size_t i = 0; i < m; ++i) {
      y[i] = i < s.size() ? 1 : 0;
      w[i] = i < s.size() ? n / (2 * ns) : n / (2 * nd);
    }
    double b0 = 0, b1 = 0;
    bool ok = false;
    auto info = [&](double &a00, double &a01, double &a11, double &g0, double &g1) {
      a00 = a01 = a11 = g0 = g1 = 0;
      for (std::size_t i = 0; i < m; ++i) {
        const double p = 1 / (1 + std::exp(-(b0 + b1 * all[i])));
        const double h = w[i] * p * (1 - p);
        a00 += h;
        a01 += h * all[i];
        a11 += h * all[i] * all[i];
        g0 += w[i] * (y[i] - p);
        g1 += w[i] * (y[i] - p) * all[i];
      }
    };
    for (int it = 0; it < 100; ++it) {
      double a00, a01, a11, g0, g1;
      info(a00, a01, a11, g0, g1);
      const double det = a00 * a11 - a01 * a01;
      const double s0 = (a11 * g0 - a01 * g1) / det, s1 = (a00 * g1 - a01 * g0) / det;
      b0 += s0;
      b1 += s1;
      if (std::max(std::fabs(s0) / (1 + std::fabs(b0)), std::fabs(s1) / (1 + std::fabs(b1))) < 1e-10) {
        ok = true;
        break;
      }
    }
    if (!ok) c.warn.push_back("scrlr: the fit did not converge in 100 steps.");
    double a00, a01, a11, g0, g1;
    info(a00, a01, a11, g0, g1);
    const double det = a00 * a11 - a01 * a01;
    const double i00 = a11 / det, i01 = -a01 / det, i11 = a00 / det;
    double b00 = 0, b01 = 0, b11 = 0;
    for (std::size_t i = 0; i < m; ++i) {
      const double p = 1 / (1 + std::exp(-(b0 + b1 * all[i])));
      const double r = w[i] * w[i] * (y[i] - p) * (y[i] - p);
      b00 += r;
      b01 += r * all[i];
      b11 += r * all[i] * all[i];
    }
    // V = A^-1 B A^-1
    const double t00 = i00 * b00 + i01 * b01, t01 = i00 * b01 + i01 * b11;
    const double t10 = i01 * b00 + i11 * b01, t11 = i01 * b01 + i11 * b11;
    const double v00 = t00 * i00 + t01 * i01, v01 = t00 * i01 + t01 * i11, v11 = t10 * i01 + t11 * i11;
    for (std::size_t i = 0; i < nx; ++i) {
      l[i] = b0 + b1 * x[i];
      se[i] = std::sqrt(v00 + 2 * x[i] * v01 + x[i] * x[i] * v11);
    }
    put(par, "a", vnum(b0));
    put(par, "b", vnum(b1));
  } else {
    double h[2];
    if (!c.has("bw")) {
      h[0] = nrd0(s);
      h[1] = nrd0(d);
    } else {
      Nv b;
      CK(cknum(c, c["bw"], "bw", b, false, -HUGE_VAL, HUGE_VAL, true));
      if (b.n() != 1 && b.n() != 2) return ckstop(c, "`bw` must be one or two numbers");
      h[0] = b[0];
      h[1] = b[b.n() - 1];
    }
    if (h[0] <= 0 || h[1] <= 0) return ckstop(c, "a class's scores do not vary: give `bw`");
    auto dk = [](double u, const std::vector<double> &v, double hh) {
      std::vector<double> e(v.size());
      for (std::size_t i = 0; i < v.size(); ++i) {
        const double t = (u - v[i]) / hh;
        e[i] = std::exp(-0.5 * t * t) / std::sqrt(2 * 3.14159265358979323846);
      }
      return rmean(e) / hh;
    };
    for (std::size_t i = 0; i < nx; ++i) l[i] = std::log(dk(x[i], s, h[0])) - std::log(dk(x[i], d, h[1]));
    put(par, "bws", vnum(h[0]));
    put(par, "bwd", vnum(h[1]));
  }
  const double rl = std::min(*std::min_element(s.begin(), s.end()), *std::min_element(d.begin(), d.end()));
  const double rh = std::max(*std::max_element(s.begin(), s.end()), *std::max_element(d.begin(), d.end()));
  std::vector<double> l10(nx), lr(nx), lo(nx), hi(nx);
  std::vector<int> ex(nx);
  for (std::size_t i = 0; i < nx; ++i) {
    l10[i] = l[i] / std::log(10.0);
    lr[i] = std::exp(l[i]);
    lo[i] = std::isnan(se[i]) ? NA : std::exp(l[i] - z * se[i]);
    hi[i] = std::isnan(se[i]) ? NA : std::exp(l[i] + z * se[i]);
    ex[i] = x[i] < rl || x[i] > rh;
  }
  Frame fr;
  fr.num("x", x);
  fr.num("llr", l);
  fr.num("log10lr", l10);
  fr.num("lr", lr);
  fr.num("lo", lo);
  fr.num("hi", hi);
  fr.add("extrap", lgls(ex));
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "par", par);
  put(out, "mthd", vstr(mt == 0 ? "logit" : mt == 1 ? "gauss" : "kde"));
  return true;
}

// Clopper-Pearson limits of x of n at alpha: lower, upper
inline void cp2(double x, double n, double a, double &lo, double &hi) {
  lo = x > 0 ? clab_qbeta(a / 2, x, n - x + 1, 1) : 0;
  hi = x < n ? clab_qbeta(1 - a / 2, x + 1, n - x, 1) : 1;
}

bool lrperf(Ctx &c, Val &out) {
  std::vector<double> s, d;
  CK(frlr(c, "same", true, s));
  CK(frlr(c, "diff", true, d));
  Nv p0v, kv;
  CK(cknumd(c, "p0", 0.5, p0v, 0, 1));
  const double p0 = p0v[0];
  if (p0 == 0 || p0 == 1) return ckstop(c, "`p0` must be in (0, 1)");
  if (c.has("k")) {
    CK(cknum(c, c["k"], "k", kv, false, 1));
  } else {
    kv.v = {10, 100, 1000};
  }
  double level = 0;
  CK(lev(c, level));
  Cal ck;
  CK(cal(c, ck));
  double cr[3];
  CK(kchk(c, clab_cllr(ck.s.p(), sat<int>(ck.s.n()), ck.d.p(), sat<int>(ck.d.n()), cr)));
  const std::size_t ns = s.size(), nd = d.size();
  std::vector<double> bs(ns), bd(nd);
  for (std::size_t i = 0; i < ns; ++i) {
    const double p = p0 * s[i] / (p0 * s[i] + 1 - p0);
    bs[i] = (1 - p) * (1 - p);
  }
  for (std::size_t j = 0; j < nd; ++j) {
    const double p = p0 * d[j] / (p0 * d[j] + 1 - p0);
    bd[j] = p * p;
  }
  const double br = p0 * rmean(bs) + (1 - p0) * rmean(bd);
  // AUC and DeLong
  std::vector<double> vi(ns), wj(nd), all;
  for (std::size_t i = 0; i < ns; ++i) {
    std::vector<double> r(nd);
    for (std::size_t j = 0; j < nd; ++j) r[j] = s[i] > d[j] ? 1 : s[i] == d[j] ? 0.5 : 0;
    vi[i] = rmean(r);
  }
  for (std::size_t j = 0; j < nd; ++j) {
    std::vector<double> r(ns);
    for (std::size_t i = 0; i < ns; ++i) r[i] = s[i] > d[j] ? 1 : s[i] == d[j] ? 0.5 : 0;
    wj[j] = rmean(r);
  }
  for (std::size_t j = 0; j < nd; ++j) {
    for (std::size_t i = 0; i < ns; ++i) all.push_back(s[i] > d[j] ? 1 : s[i] == d[j] ? 0.5 : 0);
  }
  const double auc = rmean(all);
  const double z = clab_qnorm((1 + level) / 2);
  const double se = std::sqrt((ns > 1 ? rvar(vi) / ns : 0) + (nd > 1 ? rvar(wj) / nd : 0));
  // DET points
  std::vector<double> t(s);
  t.insert(t.end(), d.begin(), d.end());
  std::sort(t.begin(), t.end());
  t.erase(std::unique(t.begin(), t.end()), t.end());
  std::vector<double> dl{-HUGE_VAL}, fp{1}, fnr{0};
  for (double u : t) {
    std::vector<double> a(nd), b(ns);
    for (std::size_t j = 0; j < nd; ++j) a[j] = d[j] >= u;
    for (std::size_t i = 0; i < ns; ++i) b[i] = s[i] < u;
    dl.push_back(std::log10(u));
    fp.push_back(rmean(a));
    fnr.push_back(rmean(b));
  }
  dl.push_back(HUGE_VAL);
  fp.push_back(0);
  fnr.push_back(1);
  // the lower hull and the EER
  std::vector<std::size_t> o(fp.size());
  for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) {
    return fp[i] < fp[j] || (fp[i] == fp[j] && -fnr[i] < -fnr[j]);
  });
  std::vector<double> hx, hy;
  for (std::size_t q : o) {
    const double xi = fp[q], yi = fnr[q];
    while (hx.size() >= 2) {
      const std::size_t a = hx.size() - 2, b = hx.size() - 1;
      const double cr2 = (hx[b] - hx[a]) * (yi - hy[a]) - (hy[b] - hy[a]) * (xi - hx[a]);
      if (cr2 <= 0) {
        hx.pop_back();
        hy.pop_back();
      } else {
        break;
      }
    }
    hx.push_back(xi);
    hy.push_back(yi);
  }
  double eer = NA;
  for (std::size_t j = 0; j < hx.size(); ++j) {
    const double f = hy[j] - hx[j];
    if (f <= 0) {
      if (j == 0) {
        eer = hx[0];
      } else {
        const double f0 = hy[j - 1] - hx[j - 1];
        const double tt = f0 / (f0 - f);
        eer = hx[j - 1] + tt * (hx[j] - hx[j - 1]);
      }
      break;
    }
  }
  // misleading evidence
  const double al = 1 - level;
  double xs = 0, xd = 0;
  for (double v : s) xs += v < 1;
  for (double v : d) xd += v > 1;
  std::vector<double> rx{xs, xd}, rn{static_cast<double>(ns), static_cast<double>(nd)}, rr(2), rlo(2), rhi(2);
  for (int i = 0; i < 2; ++i) {
    rr[sat<std::size_t>(i)] = rx[sat<std::size_t>(i)] / rn[sat<std::size_t>(i)];
    cp2(rx[sat<std::size_t>(i)], rn[sat<std::size_t>(i)], al, rlo[sat<std::size_t>(i)], rhi[sat<std::size_t>(i)]);
  }
  Frame rme;
  rme.str("kind", {"same", "diff"});
  rme.num("n", rn);
  rme.num("x", rx);
  rme.num("rate", rr);
  rme.num("lo", rlo);
  rme.num("hi", rhi);
  Frame det;
  det.num("log10lr", dl);
  det.num("fpr", fp);
  det.num("fnr", fnr);
  std::vector<double> bdf, bsm, bb;
  for (double k : kv.v) {
    std::vector<double> a(nd), b(ns);
    for (std::size_t j = 0; j < nd; ++j) a[j] = d[j] >= k;
    for (std::size_t i = 0; i < ns; ++i) b[i] = s[i] <= 1 / k;
    bdf.push_back(rmean(a));
    bsm.push_back(rmean(b));
    bb.push_back(1 / k);
  }
  Frame bd2;
  bd2.num("k", kv.v);
  bd2.num("diff", bdf);
  bd2.num("same", bsm);
  bd2.num("bound", bb);
  Strs src;
  std::vector<double> lv(s), cv(ck.cs);
  for (std::size_t i = 0; i < ns; ++i) src.push_back("same");
  for (std::size_t j = 0; j < nd; ++j) src.push_back("diff");
  lv.insert(lv.end(), d.begin(), d.end());
  cv.insert(cv.end(), ck.cd.begin(), ck.cd.end());
  Frame cf;
  cf.str("src", src);
  cf.num("lr", lv);
  cf.num("cal", cv);
  const std::vector<double> st{cr[0], ck.min, cr[0] - ck.min, br, auc, std::max(0.0, auc - z * se),
                               std::min(1.0, auc + z * se), eer};
  out = vobj();
  put(out, "stat", named({"cllr", "min", "cal", "brier", "auc", "auclo", "auchi", "eer"}, st));
  put(out, "rme", rme.o);
  put(out, "det", det.o);
  put(out, "bound", bd2.o);
  put(out, "cal", cf.o);
  return true;
}

}  // namespace fra

namespace fra {

// bbxerr(): the responses
struct Bb {
  std::vector<int> t;  // 1 mated
  Strs cl, ex;
  bool hasex = false;
};

inline bool bbin(Ctx &c, bool narm, Bb &b) {
  const Val &tv = c["truth"];
  std::vector<Val> te = elems(tv);
  std::vector<int> t;
  bool num0 = !te.empty(), lg = !te.empty();
  for (const Val &e : te) {
    num0 = num0 && (e.t == Val::NUM || e.t == Val::NUL);
    lg = lg && (e.t == Val::BOOL || e.t == Val::NUL);
  }
  bool allna = true;
  for (const Val &e : te) allna = allna && e.t == Val::NUL;
  if (num0 && !allna) {
    for (const Val &e : te) {
      if (e.t == Val::NUM && e.n != 0 && e.n != 1) num0 = false;
    }
    if (!num0) return ckstop(c, "`truth` must be TRUE/FALSE or 1/0, one per response");
    for (const Val &e : te) t.push_back(e.t == Val::NUL ? -1 : e.n == 1);
  } else if (lg) {
    for (const Val &e : te) t.push_back(e.t == Val::NUL ? -1 : e.b);
  } else {
    return ckstop(c, "`truth` must be TRUE/FALSE or 1/0, one per response");
  }
  const std::size_t n = t.size();
  std::vector<Val> ce = elems(c["call"]), ee = elems(c["examiner"]);
  b.hasex = c.has("examiner");
  if (ce.size() != n || (b.hasex && ee.size() != n)) {
    return ckstop(c, "`truth`, `call` and `examiner` must have one length");
  }
  std::vector<char> miss(n, 0);
  bool any = false;
  for (std::size_t i = 0; i < n; ++i) {
    miss[i] = t[i] < 0 || ce[i].t == Val::NUL || (b.hasex && ee[i].t == Val::NUL);
    any = any || miss[i];
  }
  if (any && !narm) return ckstop(c, "missing values: drop them or set `narm = TRUE`");
  Val cv = varr(), ev = varr();
  for (std::size_t i = 0; i < n; ++i) {
    if (miss[i]) continue;
    b.t.push_back(t[i]);
    cv.a.push_back(ce[i]);
    if (b.hasex) ev.a.push_back(ee[i]);
  }
  CK(labs(c, cv, "call", b.cl));
  bool m1 = false, m0 = false;
  for (int x : b.t) {
    m1 = m1 || x == 1;
    m0 = m0 || x == 0;
  }
  if (!m1 || !m0) return ckstop(c, "`truth` must have mated and non-mated responses");
  if (b.hasex) CK(labs(c, ev, "examiner", b.ex));
  return true;
}

// .bbrt() over the responses rows: x and n of the FPR and the FNR
inline void bbrt(const Bb &b, const std::vector<std::size_t> &rows, const std::string &pos, const std::string &neg,
                 int inc, double *x, double *n) {
  double fp = 0, tn = 0, fn = 0, tp = 0, nu = 0, nm = 0;
  for (std::size_t i : rows) {
    const bool m = b.t[i] == 1;
    (m ? nm : nu) += 1;
    if (b.cl[i] == pos) (m ? tp : fp) += 1;
    if (b.cl[i] == neg) (m ? fn : tn) += 1;
  }
  if (inc == 0) {
    x[0] = fp;
    n[0] = fp + tn;
    x[1] = fn;
    n[1] = fn + tp;
  } else if (inc == 1) {
    x[0] = fp;
    n[0] = nu;
    x[1] = fn;
    n[1] = nm;
  } else {
    x[0] = nu - tn;
    n[0] = nu;
    x[1] = nm - tp;
    n[1] = nm;
  }
}

// .bbsim(): estimate, lower, upper (NA when a cell is 0)
inline std::array<double, 3> bbsim(double a, double n1, double b, double n0, double z) {
  const double est = (a / n1) / (b / n0);
  if (a == 0 || b == 0 || n1 == 0 || n0 == 0) return {est, NA, NA};
  const double se = std::sqrt(1 / a - 1 / n1 + 1 / b - 1 / n0);
  return {est, est * std::exp(-z * se), est * std::exp(z * se)};
}

bool bbxerr(Ctx &c, Val &out) {
  int inc = 0;
  CK(ckarg(c, "inc", {"exclude", "include", "error"}, inc));
  bool narm = false;
  CK(flag(c, "narm", narm));
  Bb b;
  CK(bbin(c, narm, b));
  double level = 0;
  CK(lev(c, level));
  Nv nb;
  CK(cknumd(c, "nboot", 0, nb, 0, 1e6, false, true));
  std::string pos = "id", neg = "excl";
  Strs ps, ng;
  if (c.has("pos")) CK(labs(c, c["pos"], "pos", ps));
  else ps = {pos};
  if (c.has("neg")) CK(labs(c, c["neg"], "neg", ng));
  else ng = {neg};
  if (ps.size() != 1 || ng.size() != 1 || ps[0] == ng[0]) {
    return ckstop(c, "`pos` and `neg` must be two different labels");
  }
  pos = ps[0];
  neg = ng[0];
  const double nboot = nb[0];
  if (nboot > 0 && !b.hasex) return ckstop(c, "`nboot` above 0 needs `examiner`");
  std::vector<std::size_t> all(b.t.size());
  for (std::size_t i = 0; i < all.size(); ++i) all[i] = i;
  double x[2], n[2];
  bbrt(b, all, pos, neg, inc, x, n);
  const double al = 1 - level;
  std::vector<double> est(2), lo(2), hi(2), up(2);
  for (int i = 0; i < 2; ++i) {
    est[sat<std::size_t>(i)] = x[i] / n[i];
    cp2(x[i], n[i], al, lo[sat<std::size_t>(i)], hi[sat<std::size_t>(i)]);
    up[sat<std::size_t>(i)] = x[i] < n[i] ? clab_qbeta(level, x[i] + 1, n[i] - x[i], 1) : 1;
  }
  const double z = clab_qnorm(1 - al / 2);
  std::array<double, 3> lp = bbsim(n[1] - x[1], n[1], x[0], n[0], z);
  int mp = 0;
  if (x[0] == 0 && x[1] < n[1]) {
    lp = {HUGE_VAL, (1 - x[1] / n[1]) / up[0], HUGE_VAL};
    mp = 1;
  }
  const std::array<double, 3> ln = bbsim(x[1], n[1], n[0] - x[0], n[0], z);
  Frame rate;
  rate.str("kind", {"fpr", "fnr"});
  rate.num("x", std::vector<double>{x[0], x[1]});
  rate.num("n", std::vector<double>{n[0], n[1]});
  rate.num("est", est);
  rate.num("lo", lo);
  rate.num("hi", hi);
  rate.num("up", up);
  Val seed;
  if (nboot > 0) {
    unsigned int sd = 0;
    CK(ax::xseed(c, sd));
    Strs ex(b.ex);
    std::sort(ex.begin(), ex.end());
    ex.erase(std::unique(ex.begin(), ex.end()), ex.end());
    const std::size_t k = ex.size(), nbt = static_cast<std::size_t>(nboot);
    std::vector<std::vector<std::size_t>> rows(k);
    for (std::size_t i = 0; i < b.ex.size(); ++i) {
      rows[static_cast<std::size_t>(std::lower_bound(ex.begin(), ex.end(), b.ex[i]) - ex.begin())].push_back(i);
    }
    const std::vector<double> u = unif(sd, nbt * k);
    std::vector<double> r0(nbt), r1(nbt);
    for (std::size_t s = 0; s < nbt; ++s) {
      std::vector<std::size_t> ix;
      for (std::size_t j = 0; j < k; ++j) {
        const std::size_t pk = static_cast<std::size_t>(std::floor(u[s * k + j] * static_cast<double>(k)));
        ix.insert(ix.end(), rows[pk].begin(), rows[pk].end());
      }
      double bx[2], bn[2];
      bbrt(b, ix, pos, neg, inc, bx, bn);
      r0[s] = bx[0] / bn[0];
      r1[s] = bx[1] / bn[1];
    }
    rate.num("blo", std::vector<double>{q7(r0, al / 2), q7(r1, al / 2)});
    rate.num("bhi", std::vector<double>{q7(r0, 1 - al / 2), q7(r1, 1 - al / 2)});
    seed = vnum(sd);
  }
  Frame lr;
  lr.str("kind", {"lr+", "lr-"});
  lr.num("est", std::vector<double>{lp[0], ln[0]});
  lr.num("lo", std::vector<double>{lp[1], ln[1]});
  lr.num("hi", std::vector<double>{lp[2], ln[2]});
  lr.str("meth", {mp ? "bound" : "simel", "simel"});
  Strs lv(b.cl);
  std::sort(lv.begin(), lv.end());
  lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
  double nm = 0, nn = 0;
  for (int t : b.t) (t == 1 ? nm : nn) += 1;
  std::vector<double> cm, cn, ce, cl, ch;
  for (const std::string &k : lv) {
    double a = 0, bb = 0;
    for (std::size_t i = 0; i < b.cl.size(); ++i) {
      if (b.cl[i] == k) (b.t[i] == 1 ? a : bb) += 1;
    }
    const std::array<double, 3> r = bbsim(a, nm, bb, nn, z);
    cm.push_back(a);
    cn.push_back(bb);
    ce.push_back(r[0]);
    cl.push_back(r[1]);
    ch.push_back(r[2]);
  }
  Frame cat;
  cat.str("call", lv);
  cat.num("mated", cm);
  cat.num("nonmated", cn);
  cat.num("lr", ce);
  cat.num("lo", cl);
  cat.num("hi", ch);
  static const char *const incs[] = {"exclude", "include", "error"};
  out = vobj();
  put(out, "rate", rate.o);
  put(out, "lr", lr.o);
  put(out, "cat", cat.o);
  put(out, "inc", vstr(incs[inc]));
  put(out, "seed", seed);
  return true;
}

// .hwlp(): H log 2 - sum log n_uv! of paired codes
inline double hwlp(const std::vector<int> &x, const std::vector<int> &y, int k) {
  std::vector<double> cnt(sat<std::size_t>(k * k), 0);
  double h = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const int a = std::min(x[i], y[i]), b = std::max(x[i], y[i]);
    h += a != b;
    cnt[sat<std::size_t>(a * k + b)] += 1;
  }
  std::vector<double> lf;
  for (double v : cnt) {
    if (v > 0) lf.push_back(std::lgamma(v + 1));
  }
  return h * std::log(2.0) - lsum(lf);
}

bool hwex(Ctx &c, Val &out) {
  const Val &g = c["geno"];
  CK(df(c, g, {"locus", "a1", "a2"}, "geno"));
  bool narm = false;
  CK(flag(c, "narm", narm));
  Nv ns;
  CK(cknumd(c, "nsim", 10000, ns, 1, 1e7, false, true));
  const std::vector<Val> le = elems(col(g, "locus")), e1 = elems(col(g, "a1")), e2 = elems(col(g, "a2"));
  Val lv = varr(), v1 = varr(), v2 = varr();
  bool any = false;
  for (std::size_t i = 0; i < le.size(); ++i) {
    const bool m = e1[i].t == Val::NUL || e2[i].t == Val::NUL || le[i].t == Val::NUL;
    any = any || m;
    if (m) continue;
    lv.a.push_back(le[i]);
    v1.a.push_back(e1[i]);
    v2.a.push_back(e2[i]);
  }
  if (any && !narm) return ckstop(c, "missing alleles: drop them or set `narm = TRUE`");
  if (lv.a.empty()) return ckstop(c, "`geno` must have at least one genotype");
  Strs lc, a1, a2;
  CK(labs(c, lv, "geno$locus", lc));
  CK(labs(c, v1, "geno$a1", a1));
  CK(labs(c, v2, "geno$a2", a2));
  unsigned int sd = 0;
  CK(ax::xseed(c, sd));
  Strs ls;
  for (const std::string &l : lc) {
    if (idx(ls, l) < 0) ls.push_back(l);
  }
  const double nsim = ns[0];
  std::vector<double> cn, cal, ch, ce, cp, cs;
  Strs cm;
  for (std::size_t j = 0; j < ls.size(); ++j) {
    Strs al;
    std::vector<std::size_t> r;
    for (std::size_t i = 0; i < lc.size(); ++i) {
      if (lc[i] != ls[j]) continue;
      r.push_back(i);
      for (const std::string *a : {&a1[i], &a2[i]}) {
        if (idx(al, *a) < 0) al.push_back(*a);
      }
    }
    std::sort(al.begin(), al.end());
    const int k = sat<int>(al.size());
    const std::size_t n = r.size();
    std::vector<int> x(n), y(n);
    std::vector<double> cnt(al.size(), 0);
    double het = 0;
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = idx(al, a1[r[i]]);
      y[i] = idx(al, a2[r[i]]);
      cnt[sat<std::size_t>(x[i])] += 1;
      cnt[sat<std::size_t>(y[i])] += 1;
      het += x[i] != y[i];
    }
    const double dn = static_cast<double>(n);
    std::vector<double> sq;
    for (double v : cnt) sq.push_back((v / (2 * dn)) * (v / (2 * dn)));
    const double eh = dn * (1 - lsum(sq));
    double p = 1, se = 0;
    const char *mt = "mono";
    if (k == 1) {
      het = 0;
    } else if (k == 2) {
      mt = "exact";
      const double m = std::min(cnt[0], cnt[1]);
      std::vector<double> pr, hs;
      const double c0 = std::lgamma(dn + 1) + std::lgamma(cnt[0] + 1) + std::lgamma(cnt[1] + 1) - std::lgamma(2 * dn + 1);
      for (double h = std::fmod(m, 2.0); h <= m; h += 2) {
        hs.push_back(h);
        pr.push_back(std::exp(c0 + h * std::log(2.0) - std::lgamma((m - h) / 2 + 1) - std::lgamma(h + 1) -
                              std::lgamma(dn - h - (m - h) / 2 + 1)));
      }
      double po = 0;
      for (std::size_t i = 0; i < hs.size(); ++i) {
        if (hs[i] == het) po = pr[i];
      }
      std::vector<double> keep;
      for (double v : pr) {
        if (v <= po * (1 + 1e-7)) keep.push_back(v);
      }
      p = std::min(1.0, lsum(keep));
    } else {
      mt = "perm";
      const double ob = hwlp(x, y, k);
      std::vector<int> v(x);
      v.insert(v.end(), y.begin(), y.end());
      const std::size_t m = 2 * n;
      const std::vector<double> each = unif(static_cast<double>(sd) + static_cast<double>(j), static_cast<std::size_t>(nsim));
      double hit = 0;
      std::vector<std::size_t> o(m);
      std::vector<int> w1(n), w2(n);
      for (std::size_t s = 0; s < each.size(); ++s) {
        const std::vector<double> u = unif(std::floor(each[s] * 4503599627370496.0), m);
        for (std::size_t i = 0; i < m; ++i) o[i] = i;
        std::stable_sort(o.begin(), o.end(), [&u](std::size_t a, std::size_t b) { return u[a] < u[b]; });
        for (std::size_t i = 0; i < n; ++i) {
          w1[i] = v[o[2 * i]];
          w2[i] = v[o[2 * i + 1]];
        }
        if (hwlp(w1, w2, k) <= ob + 1e-7) hit += 1;
      }
      p = hit / nsim;
      se = std::sqrt(p * (1 - p) / nsim);
    }
    cn.push_back(dn);
    cal.push_back(k);
    ch.push_back(het);
    ce.push_back(k == 1 ? 0 : eh);
    cp.push_back(p);
    cs.push_back(se);
    cm.push_back(mt);
  }
  Frame t;
  t.str("locus", ls);
  t.num("n", cn);
  t.num("nall", cal);
  t.num("het", ch);
  t.num("ehet", ce);
  t.num("p", cp);
  t.num("se", cs);
  t.str("mthd", cm);
  out = vobj();
  put(out, "tab", t.o);
  put(out, "seed", vnum(sd));
  return true;
}

bool betaw(Ctx &c, Val &out) {
  if (c.has("cnt") == c.has("dose")) return ckstop(c, "give exactly one of `cnt` and `dose`");
  bool narm = false;
  CK(flag(c, "narm", narm));
  if (c.has("dose")) {
    const Val &o = c["dose"];
    int dim[2] = {-1, -1};
    std::vector<double> v;
    bool okm = o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR && shape(o, 2, dim, 0);
    if (okm) {
      v.assign(sat<std::size_t>(dim[0]) * sat<std::size_t>(dim[1]), 0.0);
      bool bad = false;
      fill(o, 2, dim, 0, 0, 1, v, bad, true);
      okm = dim[0] >= 2 && dim[1] >= 1;
    }
    if (!okm) return ckstop(c, "`dose` must be a numeric matrix, two rows or more");
    const int nr = dim[0];
    int nc = dim[1];
    std::vector<int> keep;
    bool any = false;
    for (int j = 0; j < nc; ++j) {
      bool na1 = false;
      for (int i = 0; i < nr; ++i) na1 = na1 || std::isnan(v[sat<std::size_t>(i + j * nr)]);
      any = any || na1;
      if (!na1) keep.push_back(j);
    }
    if (any) {
      if (!narm) return ckstop(c, "missing dosages: drop them or set `narm = TRUE`");
      if (keep.empty()) return ckstop(c, "every SNP has a missing dosage");
    }
    for (int j : keep) {
      for (int i = 0; i < nr; ++i) {
        const double x = v[sat<std::size_t>(i + j * nr)];
        if (x != 0 && x != 1 && x != 2) return ckstop(c, "`dose` must hold 0, 1 or 2");
      }
    }
    nc = sat<int>(keep.size());
    const double n = nr;
    std::vector<double> mb(sat<std::size_t>(nc));
    for (int q = 0; q < nc; ++q) {
      long double cs = 0, c2 = 0;
      for (int i = 0; i < nr; ++i) {
        const double y = v[sat<std::size_t>(i + keep[sat<std::size_t>(q)] * nr)] - 1;
        cs += y;
        c2 += y * y;
      }
      const double a = static_cast<double>(cs), b2 = static_cast<double>(c2);
      mb[sat<std::size_t>(q)] = (1 + (a * a - b2) / (n * (n - 1))) / 2;
    }
    const double smb = lsum(mb);
    std::vector<double> om(mb.size());
    for (std::size_t q = 0; q < mb.size(); ++q) om[q] = 1 - mb[q];
    const double den = lsum(om);
    Val B = varr();
    for (int i = 0; i < nr; ++i) {
      Val row = varr();
      for (int j = 0; j < nr; ++j) {
        if (i == j) {
          row.a.push_back(Val());
          continue;
        }
        double t = 0;
        for (int q = 0; q < nc; ++q) {
          const int cq = keep[sat<std::size_t>(q)];
          t += (v[sat<std::size_t>(i + cq * nr)] - 1) * (v[sat<std::size_t>(j + cq * nr)] - 1);
        }
        row.a.push_back(vnum(((nc + t) / 2 - smb) / den));
      }
      B.a.push_back(row);
    }
    out = vobj();
    put(out, "beta", B);
    put(out, "mb", unbox(vnums(mb)));
    put(out, "nsnp", vnum(nc));
    return true;
  }
  const Val &o = c["cnt"];
  CK(df(c, o, {"pop", "locus", "allele", "n"}, "cnt"));
  Strs pp, lc, al;
  CK(labs(c, col(o, "pop"), "cnt$pop", pp));
  CK(labs(c, col(o, "locus"), "cnt$locus", lc));
  CK(labs(c, col(o, "allele"), "cnt$allele", al));
  Dv nv;
  bool bad = readd(col(o, "n"), nv) != NUM;
  for (const Val &e : elems(col(o, "n"))) bad = bad || e.t == Val::BOOL;
  for (double x : nv.v) bad = bad || std::isnan(x) || x < 0 || x != std::round(x);
  if (bad) return ckstop(c, "`cnt$n` must be whole numbers from 0");
  Strs ps, ls;
  for (const std::string &x : pp) {
    if (idx(ps, x) < 0) ps.push_back(x);
  }
  if (ps.size() < 2) return ckstop(c, "`cnt` must have two populations or more");
  for (const std::string &x : lc) {
    if (idx(ls, x) < 0) ls.push_back(x);
  }
  const std::size_t np = ps.size();
  std::vector<std::vector<double>> num(np, std::vector<double>(ls.size(), NaN));
  std::vector<double> den(ls.size()), mb(ls.size());
  for (std::size_t k = 0; k < ls.size(); ++k) {
    Strs as;
    for (std::size_t i = 0; i < lc.size(); ++i) {
      if (lc[i] == ls[k] && idx(as, al[i]) < 0) as.push_back(al[i]);
    }
    std::sort(as.begin(), as.end());
    std::vector<std::vector<double>> tb(np, std::vector<double>(as.size(), 0));
    for (std::size_t i = 0; i < lc.size(); ++i) {
      if (lc[i] == ls[k]) tb[sat<std::size_t>(idx(ps, pp[i]))][sat<std::size_t>(idx(as, al[i]))] += nv[i];
    }
    std::vector<double> tot(np);
    std::vector<std::size_t> hv;
    for (std::size_t i = 0; i < np; ++i) {
      tot[i] = lsum(tb[i]);
      if (tot[i] > 0) hv.push_back(i);
    }
    for (std::size_t i : hv) {
      if (tot[i] < 2) return ckstop(c, "a population has fewer than two alleles at marker %s", ls[k].c_str());
    }
    if (hv.size() < 2) return ckstop(c, "marker %s is typed in fewer than two populations", ls[k].c_str());
    const double r = static_cast<double>(hv.size());
    std::vector<double> mw;
    long double s2 = 0, p2 = 0;
    std::vector<long double> s(as.size(), 0);
    for (std::size_t i : hv) {
      long double w = 0;
      for (std::size_t u = 0; u < as.size(); ++u) {
        w += tb[i][u] * (tb[i][u] - 1);
        const double p = tb[i][u] / tot[i];
        s[u] += p;
        p2 += static_cast<long double>(p) * p;
      }
      mw.push_back(static_cast<double>(w) / (tot[i] * (tot[i] - 1)));
    }
    for (long double x : s) s2 += x * x;
    mb[k] = static_cast<double>(s2 - p2) / (r * (r - 1));
    for (std::size_t q = 0; q < hv.size(); ++q) num[hv[q]][k] = mw[q] - mb[k];
    den[k] = 1 - mb[k];
  }
  std::vector<double> b(np);
  for (std::size_t j = 0; j < np; ++j) {
    std::vector<double> a, d;
    for (std::size_t k = 0; k < ls.size(); ++k) {
      if (std::isnan(num[j][k])) continue;
      a.push_back(num[j][k]);
      d.push_back(den[k]);
    }
    b[j] = lsum(a) / lsum(d);
  }
  Frame pf;
  pf.str("pop", ps);
  pf.num("beta", b);
  Frame lf;
  lf.str("locus", ls);
  lf.num("mb", mb);
  out = vobj();
  put(out, "pop", pf.o);
  put(out, "betaw", vnum(rmean(b)));
  put(out, "locus", lf.o);
  return true;
}

}  // namespace fra

namespace fra {

// the alleles of the known profiles at marker l, distinct, in order
inline bool kal(Ctx &c, const Ref &r, const Strs &ids, const std::string &l, Strs &ka) {
  ka.clear();
  for (const std::string &k : ids) {
    Strs g;
    CK(frgt(c, r, k, l, g));
    for (const std::string &a : g) {
      if (idx(ka, a) < 0) ka.push_back(a);
    }
  }
  return true;
}

inline bool within(const Strs &a, const Strs &e) {
  for (const std::string &x : a) {
    if (idx(e, x) < 0) return false;
  }
  return true;
}

bool ncpost(Ctx &c, Val &out) {
  Mix m;
  CK(frmix(c, c["mix"], c["freq"], m));
  Ref r;
  CK(frref(c, c["ref"], r));
  Strs known;
  CK(frids(c, c["known"], r, "known", known));
  Nv xm;
  CK(cknumd(c, "xmax", 4, xm, 1, 10, false, true));
  const int x0 = known.empty() ? 1 : 0, x1 = sat<int>(xm[0]);
  const std::size_t nx = sat<std::size_t>(x1 - x0 + 1);
  Nv pr;
  if (c.has("prior")) {
    CK(cknum(c, c["prior"], "prior", pr, false, 0));
  } else {
    pr.v.assign(nx, 1.0);
  }
  if (pr.n() != nx || lsum(pr.v) == 0) {
    return ckstop(c, "`prior` must have %d values from 0 with a positive sum", sat<int>(nx));
  }
  std::vector<double> ll(nx, 0.0);
  for (std::size_t k = 0; k < m.loc.size(); ++k) {
    const std::string &l = m.loc[k];
    const Strs &e = m.e[k];
    const int fi = m.f.at(l);
    Strs ka;
    CK(kal(c, r, known, l, ka));
    if (!within(ka, e)) {
      for (double &v : ll) v -= HUGE_VAL;
      continue;
    }
    std::vector<double> pe, pu;
    for (const std::string &a : e) {
      pe.push_back(m.f.get(fi, a));
      if (idx(ka, a) < 0) pu.push_back(m.f.get(fi, a));
    }
    if (pu.size() > 20) return ckstop(c, "more than 20 alleles to explain at %s", l.c_str());
    const double P = lsum(pe);
    for (std::size_t i = 0; i < nx; ++i) ll[i] += std::log10(frpx(P, pu, x0 + sat<int>(i)));
  }
  std::vector<double> lw(nx), xs(nx), ncs(nx), post(nx);
  double mx = -HUGE_VAL;
  for (std::size_t i = 0; i < nx; ++i) {
    lw[i] = ll[i] + std::log10(pr[i]);
    mx = std::max(mx, lw[i]);
  }
  if (mx == -HUGE_VAL) return ckstop(c, "no number of contributors up to `xmax` explains the alleles");
  std::vector<double> w(nx);
  for (std::size_t i = 0; i < nx; ++i) w[i] = std::pow(10.0, lw[i] - mx);
  const double sw = lsum(w);
  for (std::size_t i = 0; i < nx; ++i) {
    xs[i] = x0 + static_cast<double>(i);
    ncs[i] = xs[i] + static_cast<double>(known.size());
    post[i] = w[i] / sw;
  }
  Frame f;
  f.num("x", xs);
  f.num("nc", ncs);
  f.num("log10lik", ll);
  f.num("post", post);
  out = f.o;
  return true;
}

struct Ncl {
  double poi = 0;
  std::vector<double> v, p;
};

bool ncntst(Ctx &c, Val &out) {
  Mix m;
  CK(frmix(c, c["mix"], c["freq"], m));
  CK(df(c, c["ref"], {"id", "locus", "a1", "a2"}, "ref"));
  Ref r;
  CK(frref(c, c["ref"], r));
  Strs poi, known;
  CK(frids(c, c["poi"], r, "poi", poi));
  if (poi.size() != 1) return ckstop(c, "`poi` must be one id");
  CK(frids(c, c["known"], r, "known", known));
  Nv xp, xd, ns, em;
  CK(cknumd(c, "xp", 0, xp, 0, 10, false, true));
  CK(cknumd(c, "xd", 1, xd, 0, 10, false, true));
  CK(cknumd(c, "nsim", 10000, ns, 1, 1e7, false, true));
  CK(cknumd(c, "emax", 1e6, em, 1, 1e8, false, true));
  double level = 0;
  CK(lev(c, level));
  std::vector<Ncl> lv;
  for (std::size_t k = 0; k < m.loc.size(); ++k) {
    const std::string &l = m.loc[k];
    const Strs &e = m.e[k];
    const int fi = m.f.at(l);
    std::vector<double> p;
    for (const std::string &a : e) p.push_back(m.f.get(fi, a));
    Strs ka;
    CK(kal(c, r, known, l, ka));
    const double pt = lsum(p);
    auto pu = [&](const Strs &ex) {
      std::vector<double> q;
      for (std::size_t i = 0; i < e.size(); ++i) {
        if (idx(ex, e[i]) < 0) q.push_back(p[i]);
      }
      return q;
    };
    const double den = within(ka, e) ? frpx(pt, pu(ka), sat<int>(xd[0])) : 0;
    if (den == 0) return ckstop(c, "the alleles at marker %s cannot be explained under hd", l.c_str());
    bool big = false;
    auto lrg = [&](const Strs &g) {
      Strs kg(ka);
      kg.insert(kg.end(), g.begin(), g.end());
      if (!within(kg, e)) return 0.0;
      const std::vector<double> q = pu(kg);
      if (q.size() > 20) big = true;
      return frpx(pt, q, sat<int>(xp[0])) / den;
    };
    Ncl z;
    const auto gs = gts(sat<int>(e.size()));
    for (const auto &g : gs) {
      const double v = lrg({e[sat<std::size_t>(g[0])], e[sat<std::size_t>(g[1])]});
      if (big) return ckstop(c, "more than 20 alleles to explain at %s", l.c_str());
      const double a = p[sat<std::size_t>(g[0])], b = p[sat<std::size_t>(g[1])];
      if (v > 0) {
        z.v.push_back(v);
        z.p.push_back(g[0] == g[1] ? a * a : 2 * a * b);
      }
    }
    Strs gp;
    CK(frgt(c, r, poi[0], l, gp));
    z.poi = lrg(gp);
    if (big) return ckstop(c, "more than 20 alleles to explain at %s", l.c_str());
    lv.push_back(z);
  }
  std::vector<double> lp, mu, l10;
  double sz = 1;
  for (const Ncl &z : lv) {
    lp.push_back(z.poi);
    l10.push_back(std::log10(z.poi));
    std::vector<double> t(z.v.size());
    for (std::size_t i = 0; i < t.size(); ++i) t[i] = z.v[i] * z.p[i];
    mu.push_back(lsum(t));
    sz *= static_cast<double>(z.v.size());
  }
  const double lr = lprod(lp);
  double p = NA, lo = NA, hi = NA, nsim = 0;
  const char *mt = "exact";
  Val seed;
  if (lr == 0) {
    p = lo = hi = 1;
  } else if (sz <= em[0]) {
    std::vector<double> v{1}, q{1};
    for (const Ncl &z : lv) {
      std::vector<double> v2, q2;
      for (std::size_t j = 0; j < z.v.size(); ++j) {
        for (std::size_t i = 0; i < v.size(); ++i) {
          v2.push_back(v[i] * z.v[j]);
          q2.push_back(q[i] * z.p[j]);
        }
      }
      v.swap(v2);
      q.swap(q2);
    }
    std::vector<double> hit;
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (v[i] >= lr * (1 - 1e-9)) hit.push_back(q[i]);
    }
    p = lo = hi = lsum(hit);
  } else {
    unsigned int sd = 0;
    CK(ax::xseed(c, sd));
    nsim = ns[0];
    const std::size_t nl = lv.size(), n = static_cast<std::size_t>(nsim);
    const std::vector<double> u = unif(sd, n * nl);
    std::vector<std::vector<double>> cp(nl);
    for (std::size_t j = 0; j < nl; ++j) {
      long double s = 0;
      for (double x : lv[j].p) {
        s += x;
        cp[j].push_back(static_cast<double>(s));
      }
    }
    double k = 0;
    for (std::size_t s = 0; s < n; ++s) {
      double tot = 1;
      for (std::size_t j = 0; j < nl; ++j) {
        const double x = u[s * nl + j];
        const std::size_t kk = static_cast<std::size_t>(std::upper_bound(cp[j].begin(), cp[j].end(), x) - cp[j].begin());
        tot *= kk < lv[j].v.size() ? lv[j].v[kk] : 0;
      }
      k += tot >= lr * (1 - 1e-9);
    }
    const double a = 1 - level;
    p = k / nsim;
    lo = k > 0 ? clab_qbeta(a / 2, k, nsim - k + 1, 1) : 0;
    hi = k < nsim ? clab_qbeta(1 - a / 2, k + 1, nsim - k, 1) : 1;
    mt = "sim";
    seed = vnum(sd);
  }
  Frame f;
  f.str("locus", m.loc);
  f.num("lr", lp);
  f.num("mean", mu);
  out = vobj();
  put(out, "lr", vnum(lr));
  put(out, "log10lr", vnum(lsum(l10)));
  put(out, "p", vnum(p));
  put(out, "lo", vnum(lo));
  put(out, "hi", vnum(hi));
  put(out, "bound", vnum(std::min(1.0, 1 / lr)));
  put(out, "mean", vnum(lprod(mu)));
  put(out, "mthd", vstr(mt));
  put(out, "nsim", vnum(nsim));
  put(out, "seed", seed);
  put(out, "locus", f.o);
  return true;
}

// .scmk(): the likelihood of one marker under one account
inline bool scmk(Ctx &c, const Strs &e, const Fq &f, int fi, const Ref &r, const Strs &ids, int nc, double dd,
                 double pc, double th, const std::string &l, double &tot) {
  Strs a(e);
  a.push_back("\r");
  const std::size_t na = a.size(), qi = na - 1;
  std::vector<double> p;
  std::vector<double> fe;
  for (const std::string &x : e) {
    p.push_back(f.get(fi, x));
    fe.push_back(f.get(fi, x));
  }
  p.push_back(std::max(0.0, 1 - lsum(fe)));
  auto code = [&](const std::string &x) {
    const int i = idx(e, x);
    return i < 0 ? qi : sat<std::size_t>(i);
  };
  std::vector<double> cnt(na, 0), m0(na, 0);
  for (const Prof &pr : r.p) {
    const std::string *g = pr.gt(l, 0);
    if (g == nullptr) continue;
    cnt[code(*g)] += 1;
    cnt[code(*pr.gt(l, 1))] += 1;
  }
  for (const std::string &id : ids) {
    Strs g;
    CK(frgt(c, r, id, l, g));
    for (const std::string &x : g) m0[code(x)] += 1;
  }
  const int u = nc - sat<int>(ids.size());
  const auto gs = gts(sat<int>(na));
  const double ng = static_cast<double>(gs.size());
  if (std::pow(ng, u) > 2e6) {
    return ckstop(c, "too many genotype combinations at marker %s (%.0f)", l.c_str(), std::pow(ng, u));
  }
  std::size_t ncmb = 1;
  for (int i = 0; i < u; ++i) ncmb *= gs.size();
  tot = 0;
  std::vector<std::size_t> ix(sat<std::size_t>(u), 0);
  for (std::size_t rr = 0; rr < ncmb; ++rr) {
    std::size_t q = rr;
    for (int i = 0; i < u; ++i) {
      ix[sat<std::size_t>(i)] = q % gs.size();
      q /= gs.size();
    }
    std::vector<double> cn(cnt), m(m0);
    double n = lsum(cnt), pg = 1, nh = 0;
    for (int i = 0; i < u; ++i) {
      const auto &g = gs[ix[sat<std::size_t>(i)]];
      nh += g[0] != g[1];
      for (int k = 0; k < 2; ++k) {
        const std::size_t al = sat<std::size_t>(g[sat<std::size_t>(k)]);
        pg = pg * (cn[al] * th + (1 - th) * p[al]) / (1 + (n - 1) * th);
        cn[al] += 1;
        n += 1;
        m[al] += 1;
      }
    }
    pg *= std::pow(2.0, nh);
    std::vector<double> t;
    bool din = false;
    std::vector<double> dv;
    for (std::size_t j = 0; j < e.size(); ++j) {
      if (m[j] > 0) t.push_back(1 - std::pow(dd, m[j]));
      else {
        din = true;
        dv.push_back(pc * p[j]);
      }
    }
    const double pe = lprod(t) * (m[qi] > 0 ? std::pow(dd, m[qi]) : 1);
    tot += pg * pe * (din ? lprod(dv) : 1 - pc);
  }
  return true;
}

bool semilr(Ctx &c, Val &out) {
  Fq f;
  CK(frfq(c, c["freq"], f));
  const Val &ao = c["alle"];
  CK(df(c, ao, {"locus", "allele"}, "alle"));
  Strs la, aa;
  CK(labs(c, col(ao, "locus"), "alle$locus", la));
  CK(labs(c, col(ao, "allele"), "alle$allele", aa));
  for (const std::string &l : la) {
    if (f.at(l) < 0) return ckstop(c, "marker %s of `alle` is not in `freq`", l.c_str());
  }
  Ref r;
  CK(frref(c, c["ref"], r));
  Strs hp, hd;
  CK(frids(c, c["hp"], r, "hp", hp));
  CK(frids(c, c["hd"], r, "hd", hd));
  Nv nc;
  CK(cknum(c, c["nc"], "nc", nc, true, 1, 5, false, true));
  if (hp.size() > nc[0] || hd.size() > nc[0]) {
    return ckstop(c, "`nc` must be at least the number of profiles in `hp` and `hd`");
  }
  double pr[3];
  const char *pn[] = {"d", "pc", "theta"};
  const double pdf[] = {0.1, 0.05, 0};
  for (int i = 0; i < 3; ++i) {
    Nv v;
    CK(cknumd(c, pn[i], pdf[i], v, 0, 1));
    if (v[0] == 1) return ckstop(c, "`%s` must be below 1", pn[i]);
    pr[i] = v[0];
  }
  std::vector<double> lp, ld, l10;
  for (std::size_t k = 0; k < f.loc.size(); ++k) {
    const std::string &l = f.loc[k];
    Strs e;
    for (std::size_t i = 0; i < la.size(); ++i) {
      if (la[i] == l && idx(e, aa[i]) < 0) e.push_back(aa[i]);
    }
    for (const std::string &a : e) {
      if (f.get(sat<int>(k), a) < 0) return ckstop(c, "allele %s at marker %s is not in `freq`", a.c_str(), l.c_str());
    }
    double a = 0, b = 0;
    CK(scmk(c, e, f, sat<int>(k), r, hp, sat<int>(nc[0]), pr[0], pr[1], pr[2], l, a));
    CK(scmk(c, e, f, sat<int>(k), r, hd, sat<int>(nc[0]), pr[0], pr[1], pr[2], l, b));
    lp.push_back(a);
    ld.push_back(b);
    l10.push_back(std::log10(a) - std::log10(b));
  }
  const double s = lsum(l10);
  Frame fr;
  fr.str("locus", f.loc);
  fr.num("lp", lp);
  fr.num("ld", ld);
  fr.num("log10lr", l10);
  out = vobj();
  put(out, "lr", vnum(std::pow(10.0, s)));
  put(out, "log10lr", vnum(s));
  put(out, "locus", fr.o);
  return true;
}

// .afmp()
inline double afmp(double p, double q, bool hom, double th) {
  const double d = (1 + th) * (1 + 2 * th);
  if (hom) return (2 * th + (1 - th) * p) * (3 * th + (1 - th) * p) / d;
  return 2 * (th + (1 - th) * p) * (th + (1 - th) * q) / d;
}

bool alfreq(Ctx &c, Val &out) {
  const Val &po = c["prof"], &co = c["cnt"];
  CK(df(c, po, {"locus", "a1", "a2"}, "prof"));
  CK(df(c, co, {"locus", "allele", "n"}, "cnt"));
  Strs pl, g1, g2, cl, ca;
  CK(labs(c, col(po, "locus"), "prof$locus", pl));
  bool dup = pl.empty();
  for (std::size_t i = 0; i < pl.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) dup = dup || pl[i] == pl[j];
  }
  if (dup) return ckstop(c, "`prof` must give each marker once");
  CK(labs(c, col(po, "a1"), "prof$a1", g1));
  CK(labs(c, col(po, "a2"), "prof$a2", g2));
  CK(labs(c, col(co, "locus"), "cnt$locus", cl));
  CK(labs(c, col(co, "allele"), "cnt$allele", ca));
  Dv nv;
  bool bad = readd(col(co, "n"), nv) != NUM;
  for (const Val &e : elems(col(co, "n"))) bad = bad || e.t == Val::BOOL;
  for (double x : nv.v) bad = bad || std::isnan(x) || x < 0 || x != std::round(x);
  if (bad) return ckstop(c, "`cnt$n` must be whole numbers from 0");
  Nv th, av, qv, ns;
  CK(cknumd(c, "theta", 0, th, 0, 1));
  if (th[0] == 1) return ckstop(c, "`theta` must be below 1");
  CK(cknumd(c, "a", 0.5, av, -HUGE_VAL, HUGE_VAL, true));
  CK(cknumd(c, "q", 0.99, qv, 0, 1));
  if (qv[0] == 0 || qv[0] == 1) return ckstop(c, "`q` must be in (0, 1)");
  CK(cknumd(c, "nsim", 10000, ns, 100, 1e6, false, true));
  unsigned int sd = 0;
  CK(ax::xseed(c, sd));
  const double a = av[0];
  struct Cat {
    std::vector<double> al, p;
    bool hom = false;
  };
  std::vector<Cat> cats;
  for (std::size_t j = 0; j < pl.size(); ++j) {
    Strs al;
    std::vector<double> nn;
    for (std::size_t i = 0; i < cl.size(); ++i) {
      if (cl[i] != pl[j]) continue;
      if (idx(al, ca[i]) >= 0) return ckstop(c, "`cnt` lists an allele twice at marker %s", pl[j].c_str());
      al.push_back(ca[i]);
      nn.push_back(nv[i]);
    }
    if (al.empty()) return ckstop(c, "marker %s of `prof` is not in `cnt`", pl[j].c_str());
    Strs pa{g1[j]};
    if (g2[j] != g1[j]) pa.push_back(g2[j]);
    for (const std::string &v : pa) {
      if (idx(al, v) < 0) {
        al.push_back(v);
        nn.push_back(0);
      }
    }
    if (lsum(nn) == 0) return ckstop(c, "marker %s has no count in `cnt`", pl[j].c_str());
    Cat z;
    z.hom = g1[j] == g2[j];
    std::vector<double> rest;
    for (const std::string &v : pa) {
      const std::size_t k = sat<std::size_t>(idx(al, v));
      z.al.push_back(nn[k] + a);
      z.p.push_back(nn[k] / lsum(nn));
    }
    for (std::size_t i = 0; i < al.size(); ++i) {
      if (idx(pa, al[i]) < 0) rest.push_back(nn[i] + a);
    }
    if (!rest.empty()) z.al.push_back(lsum(rest));
    cats.push_back(z);
  }
  std::size_t tc = 0;
  for (const Cat &z : cats) tc += z.al.size();
  const std::size_t nsim = static_cast<std::size_t>(ns[0]), nl = cats.size();
  const std::vector<double> u = unif(sd, nsim * tc);
  std::vector<std::vector<double>> mpl(nl, std::vector<double>(nsim));
  for (std::size_t s = 0; s < nsim; ++s) {
    std::size_t off = s * tc;
    for (std::size_t j = 0; j < nl; ++j) {
      const Cat &z = cats[j];
      std::vector<double> gv(z.al.size());
      long double gs = 0;
      for (std::size_t r2 = 0; r2 < gv.size(); ++r2) {
        gv[r2] = clab_qgamma(u[off + r2], z.al[r2], 1);
        gs += gv[r2];
      }
      off += gv.size();
      const double sum = static_cast<double>(gs);
      mpl[j][s] = afmp(gv[0] / sum, z.hom ? 0 : gv[1] / sum, z.hom, th[0]);
    }
  }
  std::vector<double> tot(nsim), pt(nl), lm(nl), lu(nl);
  for (std::size_t s = 0; s < nsim; ++s) {
    std::vector<double> t(nl);
    for (std::size_t j = 0; j < nl; ++j) t[j] = mpl[j][s];
    tot[s] = lprod(t);
  }
  for (std::size_t j = 0; j < nl; ++j) {
    pt[j] = afmp(cats[j].p[0], cats[j].hom ? 0 : cats[j].p[1], cats[j].hom, th[0]);
    lm[j] = rmean(mpl[j]);
    lu[j] = q7(mpl[j], qv[0]);
  }
  const double mp = lprod(pt), up = q7(tot, qv[0]);
  Frame f;
  f.str("locus", pl);
  f.str("a1", g1);
  f.str("a2", g2);
  f.num("mp", pt);
  f.num("mean", lm);
  f.num("up", lu);
  out = vobj();
  put(out, "mp", vnum(mp));
  put(out, "mean", vnum(rmean(tot)));
  put(out, "up", vnum(up));
  put(out, "log10lr", vnum(-std::log10(mp)));
  put(out, "log10lo", vnum(-std::log10(up)));
  put(out, "locus", f.o);
  put(out, "nsim", vnum(static_cast<double>(nsim)));
  put(out, "seed", vnum(sd));
  return true;
}

bool dviscr(Ctx &c, Val &out) {
  CK(df(c, c["rem"], {"id", "locus", "a1", "a2"}, "rem"));
  Ref rm, rf;
  CK(frref(c, c["rem"], rm, "rem"));
  CK(df(c, c["refs"], {"id", "locus", "a1", "a2"}, "refs"));
  CK(frref(c, c["refs"], rf, "refs"));
  Fq f;
  CK(frfq(c, c["freq"], f));
  static const char *const kn[] = {"self", "parent", "sibling", "half", "cousin"};
  static const double ks[5][3] = {{0, 0, 1}, {0, 1, 0}, {0.25, 0.5, 0.25}, {0.5, 0.5, 0}, {0.75, 0.25, 0}};
  const Val &rv = c["rel"];
  Strs rel, rnm;
  bool ok = rv.t == Val::STR || rv.t == Val::ARR || rv.t == Val::OBJ;
  for (const Val &e : elems(rv)) {
    ok = ok && e.t == Val::STR;
    if (e.t == Val::STR) rel.push_back(e.s);
  }
  ok = ok && !rel.empty();
  for (const std::string &s : rel) {
    bool in = false;
    for (const char *k : kn) in = in || s == k;
    ok = ok && in;
  }
  if (!ok) {
    return ckstop(c, "`rel` must be among \"self\", \"parent\", \"sibling\", \"half\" and \"cousin\"");
  }
  if (rv.t == Val::OBJ) rnm = rv.k;
  if (rel.size() == 1 && rv.t != Val::OBJ) {
    rel = decltype(rel)(rf.id.size(), rel[0]);
    rnm = rf.id;
  }
  for (const std::string &id : rf.id) {
    if (idx(rnm, id) < 0) return ckstop(c, "`rel` must name the relationship of every reference");
  }
  struct Row {
    std::string rem, ref, rel;
    double nloc, l10;
  };
  std::vector<Row> rows;
  for (std::size_t j = 0; j < rf.id.size(); ++j) {
    const std::string &rl = rel[sat<std::size_t>(idx(rnm, rf.id[j]))];
    int kk = 0;
    for (int q = 0; q < 5; ++q) {
      if (rl == kn[q]) kk = q;
    }
    for (std::size_t i = 0; i < rm.id.size(); ++i) {
      const Prof &a = rm.p[i], &b = rf.p[j];
      std::vector<double> lg;
      double nloc = 0;
      for (std::size_t q = 0; q < a.loc.size(); ++q) {
        const std::string &l = a.loc[q];
        if (b.gt(l, 0) == nullptr) continue;
        nloc += 1;
        const Strs g2{a.a1[q], a.a2[q]}, g1{*b.gt(l, 0), *b.gt(l, 1)};
        const int fi = f.at(l);
        if (fi < 0 || f.get(fi, g2[0]) < 0 || f.get(fi, g2[1]) < 0) {
          return ckstop(c, "an allele of `rem` at marker %s is not in `freq`", l.c_str());
        }
        const double f0 = f.get(fi, g2[0]), f1 = f.get(fi, g2[1]);
        const double pg = g2[0] == g2[1] ? f0 * f0 : 2 * f0 * f1;
        auto qx = [&](const std::string &x) {
          if (x == g2[0]) return f1;
          if (x == g2[1]) return f0;
          return 0.0;
        };
        const double r1 = 0.5 * (qx(g1[0]) + qx(g1[1])) / pg;
        const bool same = ((g1[0] == g2[0] && g1[1] == g2[1]) || (g1[0] == g2[1] && g1[1] == g2[0]));
        const double r2 = same ? 1 / pg : 0;
        lg.push_back(std::log10(ks[kk][0] + ks[kk][1] * r1 + ks[kk][2] * r2));
      }
      rows.push_back({rm.id[i], rf.id[j], rl, nloc, lsum(lg)});
    }
  }
  std::stable_sort(rows.begin(), rows.end(), [](const Row &x, const Row &y) {
    if (-x.l10 != -y.l10) return -x.l10 < -y.l10;
    if (x.rem != y.rem) return x.rem < y.rem;
    return x.ref < y.ref;
  });
  Strs a, b, r2;
  std::vector<double> nl, l10, lr, nfp;
  const double n = static_cast<double>(rows.size());
  for (const Row &w : rows) {
    a.push_back(w.rem);
    b.push_back(w.ref);
    r2.push_back(w.rel);
    nl.push_back(w.nloc);
    l10.push_back(w.l10);
    lr.push_back(std::pow(10.0, w.l10));
    nfp.push_back(std::min(n, n / lr.back()));
  }
  Frame fr;
  fr.str("rem", a);
  fr.str("ref", b);
  fr.str("rel", r2);
  fr.num("nloc", nl);
  fr.num("log10lr", l10);
  fr.num("lr", lr);
  fr.num("nfp", nfp);
  out = fr.o;
  return true;
}

}  // namespace fra
