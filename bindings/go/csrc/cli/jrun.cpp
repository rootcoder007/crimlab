// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// clab_jrun(): every function of the Python package by name, its named
// arguments a JSON object, its result JSON. The checks, their order and
// their words, and the results follow the Python binding
// (py/ext/clab.cpp) and through it the R binding: a data frame is an
// object of columns, a named vector an object of numbers. A JSON object
// given for a per-group argument names its groups, as a named vector does
// in R; other named arguments are matched to the first one by name.
//
// Adding a function: its entry point below and one line in the table at
// the end. The command-line program and every binding pick it up from
// there.
// Standard getenv() and fopen() are used; MSVC warns of both in favour
// of functions only its own library has, and the Python build stops on a
// warning. This must come before the first header.
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS
#endif
#include "jrun.h"
#include "jweb.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <cstring>

// printf-style checking of variadic message functions
#if defined(__MINGW32__) && defined(__MINGW_PRINTF_FORMAT)
#define CLFMT(f, v) __attribute__((format(__MINGW_PRINTF_FORMAT, f, v)))
#elif defined(__GNUC__) || defined(__clang__)
#define CLFMT(f, v) __attribute__((format(printf, f, v)))
#else
#define CLFMT(f, v)
#endif
#include <fstream>
#include <functional>
#include <initializer_list>
#include <limits>
#include <type_traits>
#include <map>
#include <new>
#include <random>
#include <regex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <chrono>
#include <sys/stat.h>
#ifndef __wasi__
#include <thread>
#endif

#ifndef _WIN32
#include <dirent.h>
#include <unistd.h>
#endif

#include "cfr.h"
#include "ckey.h"
#include "crimlab.h"
#include "crimesch.h"
#include "dstd.h"
#include "hlm.h"
#include "gbt.h"
#include "hwf.h"
#include "its.h"
#include "vdk.h"
#include "jkn.h"
#include "jd2.h"
#include "lds.h"
#include "lqt.h"
#include "lrc.h"
#include "lrd.h"
#include "lpf.h"
#include "lrw.h"
#include "lan.h"
#include "ptwkt.h"
#include "svgmap.h"
#include "cyq.h"
#include "sgnl.h"
#include "csvrd.h"
#include "gunz.h"
#include "tabok.h"
#include "dgk.h"
#include "ebk.h"
#include "erk.h"
#include "edk.h"
#include "dpnd.h"
#include "dscd.h"
#include "adhk.h"
#include "axk.h"
#include "cmck.h"
#include "crstk.h"
#include "esak.h"
#include "estk.h"
#include "frak.h"
#include "peltk.h"
#include "frx.h"
#include "igh.h"
#include "igk.h"
#include "json.h"
#include "kutil.h"
#include "pqh.h"
#include "qn.h"
#include "rast.h"
#include "rsfk.h"
#include "sgk.h"
#include "srat.h"
#include "gfk.h"
#include "tsfk.h"
#include "trlk.h"
#include "learn.h"
#include "lrn.h"
#include "pev.h"
#include "pevc.h"
#include "pevs.h"
#include "pevw.h"
#include "ynum.h"
#include "svk.h"
#include "cbk.h"
#include "pwr.h"

extern "C" int clab_selftest(char *sink, int cap, int *nfail);

namespace {

// A number as an integer. A double outside the range of T becomes the
// nearest end of that range, and NaN becomes 0, where static_cast would be
// undefined behaviour: the numbers here are the caller's. Every other
// type converts as static_cast does.
template <class T, class U> constexpr T sat(U v) {
  if constexpr (std::is_floating_point<U>::value) {
    if (v != v) return T(0);
    if (v <= static_cast<U>(std::numeric_limits<T>::min())) return std::numeric_limits<T>::min();
    if (v >= static_cast<U>(std::numeric_limits<T>::max())) return std::numeric_limits<T>::max();
  }
  return static_cast<T>(v);
}

using namespace clabj;


// Building results.

Val vnum(double x) {
  Val v;
  v.t = Val::NUM;
  v.n = x;
  return v;
}
Val vbool(bool b) {
  Val v;
  v.t = Val::BOOL;
  v.b = b;
  return v;
}
Val vstr(const std::string &s) {
  Val v;
  v.t = Val::STR;
  v.s = s;
  return v;
}
Val varr() {
  Val v;
  v.t = Val::ARR;
  return v;
}
Val vnums(const double *x, std::size_t n) {
  Val v = varr();
  for (std::size_t i = 0; i < n; ++i) v.a.push_back(vnum(x[i]));
  return v;
}
Val vnums(const std::vector<double> &x) { return vnums(x.data(), x.size()); }
// Every NaN of a result as R's NA: for the functions whose R side passes
// the NaN of a shared kernel on as NA (src/svk.h), where the kernel itself
// cannot tell the two apart.
void nana(Val &v) {
  if (v.t == Val::NUM && std::isnan(v.n)) v.n = NA;
  for (Val &e : v.a) nana(e);
}
// An unnamed vector outside a data frame: one value is that value.
Val unbox(Val v) {
  if (v.t == Val::ARR && v.a.size() == 1) return v.a[0];
  return v;
}
Val vints(const std::vector<int> &x) {
  Val v = varr();
  for (int i : x) v.a.push_back(vnum(i));
  return v;
}
Val vstrs(const std::vector<std::string> &x) {
  Val v = varr();
  for (const std::string &s : x) v.a.push_back(vstr(s));
  return v;
}
void put(Val &o, const char *k, Val v) {
  o.t = Val::OBJ;
  o.k.push_back(k);
  o.a.push_back(std::move(v));
}
// A named vector; with no names an empty array, as R writes a vector of
// no values (put() makes it an object at the first name).
Val nvec(int n, const char *const *nm, const double *x) {
  Val o = varr();
  for (int i = 0; i < n; ++i) put(o, nm[i], vnum(x[i]));
  return o;
}
// True at the reference group i (from 1) of n.
Val refcol(int n, int i) {
  Val v = varr();
  for (int k = 0; k < n; ++k) v.a.push_back(vbool(k == i - 1));
  return v;
}

// One call: its function, its arguments and its message.

// A function of the caller (clab_jrunf()): runs the function tagged tag
// on the arguments args (an array); 0 with its result in res, 1 when it
// failed (err its message), 2 to stop the whole call.
using Cbf = std::function<int(const std::string &tag, const Val &args, Val &res, std::string &err)>;

struct Ctx {
  const char *fn;
  const Val *in;
  std::string err;
  // the warnings R would give: the result's "warnings", an array of text
  std::vector<std::string> warn;
  const Cbf *cb = nullptr;
  bool stop = false;  // a function of the caller asked to stop
  const Val &operator[](const char *k) const {
    for (std::size_t i = 0; i < in->k.size(); ++i) {
      if (in->k[i] == k) return in->a[i];
    }
    return nul;
  }
  // null is the same as left out
  bool has(const char *k) const { return (*this)[k].t != Val::NUL; }
  // printf-style, checked by the compiler (this is argument 1)
  CLFMT(2, 3) bool fail(const char *f, ...) {
    std::va_list ap, aq;
    va_start(ap, f);
    va_copy(aq, ap);
    std::vector<char> b(256);
    const int n = std::vsnprintf(b.data(), b.size(), f, ap);
    if (n >= sat<int>(b.size())) {
      b.resize(sat<std::size_t>(n) + 1);
      std::vsnprintf(b.data(), b.size(), f, aq);
    }
    va_end(aq);
    va_end(ap);
    err = std::string(fn) + ": " + b.data();
    return false;
  }
};

#define CK(x)               \
  do {                      \
    if (!(x)) return false; \
  } while (0)

// A function of the caller in the arguments: {"call": "<tag>"}.
bool isfn(const Val &v) { return v.t == Val::OBJ && v.k.size() == 1 && v.k[0] == "call" && v.a[0].t == Val::STR; }

// Runs the function f of the caller on args (an array): 0 with its result
// in res, 1 when it failed (err), 2 to stop (c.stop is then set). Outside
// clab_jrunf() there is no caller to run it: 1.
int callf(Ctx &c, const Val &f, const Val &args, Val &res, std::string &err) {
  if (c.cb == nullptr) {
    err = "a function {\"call\": tag} is run only through clab_jrunf() (a binding)";
    return 1;
  }
  const int rc = (*c.cb)(f.a[0].s, args, res, err);
  if (rc == 2) c.stop = true;
  return rc;
}

bool kchk(Ctx &c, int code) { return code == CLAB_OK || c.fail("%s", clab_strerror(code)); }

// The arithmetic helpers of the R binding (src/rchk.cpp).
double rd(double x) {
  volatile double v = x;
  return v;
}

double nsum(const double *x, std::size_t n) {
  double s = 0.0, c = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double t = s + x[i];
    c += std::fabs(s) >= std::fabs(x[i]) ? (s - t) + x[i] : (x[i] - t) + s;
    s = t;
  }
  return std::isfinite(s) ? s + c : s;
}

double nmean(const double *x, std::size_t n) {
  const double dn = static_cast<double>(n);
  double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += x[i];
  s /= dn;
  if (!std::isfinite(s)) return s;
  double t = 0.0;
  for (std::size_t i = 0; i < n; ++i) t += x[i] - s;
  return s + t / dn;
}

double rpow(double x, double y) { return y == 2.0 ? x * x : std::pow(x, y); }

// as.character() of one double, as R 4.3 and later writes it.
std::string rfmt(double x) {
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Inf" : "-Inf";
  if (x == 0) return "0";
  char b[64];
  const bool whole = x == std::floor(x) && std::fabs(x) <= 9007199254740992.0;
  const int top = whole ? 17 : 15;
  std::snprintf(b, sizeof b, "%.*e", top - 1, x);
  const double v = std::strtod(b, nullptr);
  int d = 1;
  for (; d < top; ++d) {
    std::snprintf(b, sizeof b, "%.*e", d - 1, x);
    if (std::strtod(b, nullptr) == v) break;
  }
  std::snprintf(b, sizeof b, "%.*e", d - 1, x);
  const int e = std::atoi(std::strchr(b, 'e') + 1);
  const int neg = x < 0;
  const int sci = neg + d + (d > 1) + (std::abs(e) >= 100 ? 5 : 4);
  const int rgt = std::max(0, d - e - 1);
  const int fix = neg + (e >= 0 ? e + 1 : 1) + (rgt > 0 ? rgt + 1 : 0);
  if (fix <= sci) std::snprintf(b, sizeof b, "%.*f", rgt, x);
  return b;
}

// Reading arguments.

enum Got { NUM, NOTNUM, MATRIX };

// Numbers and, when the argument was an object, their names.
struct Dv {
  std::vector<double> v;
  std::vector<std::string> nm;
  std::size_t n() const { return v.size(); }
  double operator[](std::size_t i) const { return v[i]; }
  const double *p() const { return v.data(); }
};

// The numbers JSON writes as text, as R's JSON writes them ("Inf", "-Inf",
// "NaN"): their value into x.
bool snum(const Val &o, double &x) {
  if (o.t != Val::STR) return false;
  if (o.s == "Inf") x = HUGE_VAL;
  else if (o.s == "-Inf") x = -HUGE_VAL;
  else if (o.s == "NaN") x = NaN;
  else return false;
  return true;
}

// A number, or an array or object of numbers and nulls (NaN).
Got readd(const Val &o, Dv &d) {
  d = Dv();
  double x = 0.0;
  if (o.t == Val::NUM || snum(o, x)) {
    d.v.push_back(o.t == Val::NUM ? o.n : x);
    return NUM;
  }
  if (o.t != Val::ARR && o.t != Val::OBJ) return NOTNUM;
  for (const Val &e : o.a) {
    if (e.t == Val::NUM) d.v.push_back(e.n);
    else if (snum(e, x)) d.v.push_back(x);
    else if (e.t == Val::NUL) d.v.push_back(NaN);
    else return e.t == Val::ARR && o.t == Val::ARR ? MATRIX : NOTNUM;
  }
  if (o.t == Val::OBJ) d.nm = o.k;
  return NUM;
}

// true, false and null (-1).
Got readb(const Val &o, std::vector<int> &b) {
  b.clear();
  if (o.t == Val::BOOL) {
    b.push_back(o.b);
    return NUM;
  }
  if (o.t != Val::ARR && o.t != Val::OBJ) return NOTNUM;
  for (const Val &e : o.a) {
    if (e.t == Val::BOOL) b.push_back(e.b);
    else if (e.t == Val::NUL) b.push_back(-1);
    else return e.t == Val::ARR && o.t == Val::ARR ? MATRIX : NOTNUM;
  }
  return NUM;
}

bool notvec(Ctx &c, const char *nm) {
  return c.fail("`%s` must be a vector, not a matrix with more than one row and column.", nm);
}

// .num(): finite numbers, len of them (any number when len < 0), all at
// least lo (above lo when open).
bool num(Ctx &c, const Val &o, const char *nm, Dv &d, std::int64_t len = -1, double lo = -HUGE_VAL,
         bool open = false) {
  const Got g = readd(o, d);
  if (g == NOTNUM) return c.fail("`%s` must be finite numbers with no missing values.", nm);
  if (d.n() < 1) return c.fail("`%s` must have at least one value.", nm);
  if (g == MATRIX) return notvec(c, nm);
  if (d.n() > INT_MAX) return c.fail("`%s` is too long for crimlab: more than %d values.", nm, INT_MAX);
  for (double x : d.v) {
    if (!std::isfinite(x)) return c.fail("`%s` must be finite numbers with no missing values.", nm);
  }
  if (len >= 0 && d.n() != sat<std::size_t>(len)) {
    return c.fail("`%s` must have length %lld, not %lld.", nm, sat<long long>(len), sat<long long>(d.n()));
  }
  for (double x : d.v) {
    if (open ? x <= lo : x < lo) {
      return c.fail("`%s` must be %s%s.", nm, open ? "greater than " : "at least ", rfmt(lo).c_str());
    }
  }
  return true;
}

// A per-group argument.
bool gnum(Ctx &c, const Val &o, const char *nm, Dv &d, std::int64_t len = -1, double lo = -HUGE_VAL,
          bool open = false) {
  if (readd(o, d) == NOTNUM) {
    return c.fail("`%s` must be finite numbers, one per group: an array of numbers or an object "
                  "from group to number.", nm);
  }
  return num(c, o, nm, d, len, lo, open);
}

// x[1] when o is one number, NaN otherwise; type: o was not numbers at all.
double val1(const Val &o) {
  Dv d;
  return readd(o, d) == NUM && d.n() == 1 ? d[0] : NaN;
}

// .one(): one number strictly between lo and hi.
bool one(Ctx &c, const Val &o, const char *nm, double lo, double hi, double &v) {
  v = val1(o);
  if (std::isnan(v) || v <= lo || v >= hi) {
    return c.fail("`%s` must be one number strictly between %s and %s.", nm, rfmt(lo).c_str(),
                  rfmt(hi).c_str());
  }
  return true;
}

// .p01(): one number from 0 to 1.
bool p01(Ctx &c, const Val &o, const char *nm, double &v) {
  v = val1(o);
  if (std::isnan(v) || v < 0 || v > 1) return c.fail("`%s` must be one number from 0 to 1.", nm);
  return true;
}

// .whole(): one whole number from lo up to INT_MAX.
bool whole(Ctx &c, const Val &o, const char *nm, int lo, int &r) {
  const double v = val1(o);
  if (std::isnan(v) || v != std::floor(v) || v < lo || v > INT_MAX) {
    return c.fail("`%s` must be one whole number from %d to 2147483647.", nm, lo);
  }
  r = sat<int>(v);
  return true;
}

// .lgl(): true or false, n of them (any number when n < 0), none missing.
bool lgl(Ctx &c, const Val &o, const char *nm, std::int64_t n, std::vector<int> &b) {
  const Got g = readb(o, b);
  bool na = false;
  for (int v : b) na = na || v < 0;
  if (g == NOTNUM || b.empty() || (n >= 0 && b.size() != sat<std::size_t>(n)) || na) {
    return c.fail("`%s` must be TRUE or FALSE, one per unit, with no missing values.", nm);
  }
  if (g == MATRIX) return notvec(c, nm);
  return true;
}

// The group names: those of the first argument given as an object. Every
// other argument given as an object is put in their order and must name
// the same groups. Null entries are arguments left out.
// note: quadratic matching, fine for the group counts these methods see
bool align(Ctx &c, std::vector<std::pair<const char *, Dv *>> as, std::vector<std::string> &g) {
  g.clear();
  const char *gn = nullptr;
  for (auto &a : as) {
    if (a.second == nullptr || a.second->nm.empty()) continue;
    Dv &d = *a.second;
    if (gn == nullptr) {
      gn = a.first;
      g = d.nm;
      std::vector<std::string> s = g;
      std::sort(s.begin(), s.end());
      const auto t = std::adjacent_find(s.begin(), s.end());
      if (t != s.end()) return c.fail("`%s` names a group twice: %s.", gn, t->c_str());
      continue;
    }
    std::vector<double> v(g.size());
    bool ok = d.nm.size() == g.size();
    for (std::size_t i = 0; ok && i < g.size(); ++i) {
      const auto j = std::find(d.nm.begin(), d.nm.end(), g[i]);
      ok = j != d.nm.end();
      if (ok) v[i] = d.v[sat<std::size_t>(j - d.nm.begin())];
    }
    if (!ok) return c.fail("`%s` must name the same groups as `%s`.", a.first, gn);
    d.v = v;
    d.nm = g;
  }
  return true;
}

// .grp(): the group names, or "1", "2", ...
std::vector<std::string> grp(std::vector<std::string> g, std::size_t n) {
  if (g.empty()) {
    for (std::size_t i = 0; i < n; ++i) g.push_back(std::to_string(i + 1));
  }
  return g;
}

// .ref(): the group named or numbered (from 1) by r; 1 when left out.
bool ref(Ctx &c, const Val &r, const std::vector<std::string> &g, int &i) {
  const int n = sat<int>(g.size());
  if (r.t == Val::NUL) {
    i = 1;
    return true;
  }
  if (r.t == Val::STR) {
    for (int k = 0; k < n; ++k) {
      if (g[sat<std::size_t>(k)] == r.s) {
        i = k + 1;
        return true;
      }
    }
    return c.fail("`ref` names no group: %s.", r.s.c_str());
  }
  const double v = val1(r);
  if (std::isnan(v) || v != std::floor(v) || v < 1 || v > n) {
    return c.fail("`ref` must be one group name or a position from 1 to %d.", n);
  }
  i = sat<int>(v);
  return true;
}

// Some p[i] > 0 (where keep[i], when keep is given).
bool pos(const Dv &p, const std::vector<int> *keep = nullptr) {
  for (std::size_t i = 0; i < p.n(); ++i) {
    if ((keep == nullptr || (*keep)[i]) && p[i] > 0) return true;
  }
  return false;
}

void ones(Dv &d, std::size_t n) { d.v.assign(n, 1.0); }

// The weights w, or rep(1, n) when left out.
bool wts(Ctx &c, Dv &w, std::size_t n) {
  if (!c.has("w")) {
    ones(w, n);
    return true;
  }
  return num(c, c["w"], "w", w, sat<std::int64_t>(n), 0.0);
}

// as.character() of one label: text, a number or a bool; false when
// missing or anything else.
bool lab(const Val &v, std::string &s) {
  switch (v.t) {
    case Val::STR: s = v.s; return true;
    case Val::NUM: s = rfmt(v.n); return true;
    case Val::BOOL: s = v.b ? "TRUE" : "FALSE"; return true;
    default: return false;
  }
}

// Labels: one, or an array of them.
bool labs(const Val &v, std::vector<std::string> &out) {
  out.clear();
  std::string s;
  if (lab(v, s)) {
    out.push_back(s);
    return true;
  }
  if (v.t != Val::ARR) return false;
  for (const Val &e : v.a) {
    if (!lab(e, s)) return false;
    out.push_back(s);
  }
  return true;
}

// Disparity.

bool vodtst(Ctx &c, Val &out) {
  Dv d, ni, sh;
  CK(gnum(c, c["day"], "day", d, -1, 0.0));
  const int n = sat<int>(d.n());
  CK(gnum(c, c["night"], "night", ni, n, 0.0, true));
  const bool has = c.has("shift");
  if (has) CK(gnum(c, c["shift"], "shift", sh, n, 0.0, true));
  std::vector<std::string> g;
  CK(align(c, {{"day", &d}, {"night", &ni}, {"shift", has ? &sh : nullptr}}, g));
  g = grp(g, d.n());
  int i = 1;
  CK(ref(c, c["ref"], g, i));
  if (d[sat<std::size_t>(i - 1)] <= 0) return c.fail("the reference group has no daylight stops.");
  const std::size_t un = d.n();
  std::vector<double> sd(un), sn(un), ra(un), adj(has ? un : 0);
  std::vector<int> sg(un);
  CK(kchk(c, clab_vod(d.p(), ni.p(), n, i - 1, has ? sh.p() : nullptr, sd.data(), sn.data(),
                      ra.data(), sg.data(), has ? adj.data() : nullptr)));
  put(out, "group", vstrs(g));
  put(out, "ref", refcol(n, i));
  put(out, "shday", vnums(sd));
  put(out, "shnight", vnums(sn));
  put(out, "ratio", vnums(ra));
  put(out, "sign", vints(sg));
  if (has) put(out, "adj", vnums(adj));
  if (!c.has("level")) return true;
  // Woolf's interval of the odds ratio and its Wald test (R/disp.R)
  Dv lv;
  CK(num(c, c["level"], "level", lv, 1));
  const double level = lv[0];
  if (!(level > 0 && level < 1)) return c.fail("`level` must be one number in (0, 1).");
  const double z = clab_qnorm(1 - (1 - level) / 2);
  const std::size_t r = sat<std::size_t>(i - 1);
  std::vector<double> se(un, NA), lo(un, NA), hi(un, NA), pv(un, NA), alo(un, NA), ahi(un, NA);
  for (std::size_t k = 0; k < un; ++k) {
    const double s = std::sqrt(1 / d[k] + 1 / d[r] + 1 / ni[k] + 1 / ni[r]);
    if (k == r || !std::isfinite(s)) continue;
    const double l = std::log(ra[k]);
    se[k] = s;
    lo[k] = std::exp(l - z * s);
    hi[k] = std::exp(l + z * s);
    pv[k] = 2 * clab_pnorm(-std::fabs(l) / s);
    if (has) {
      const double f = ra[k] / adj[k];
      alo[k] = lo[k] / f;
      ahi[k] = hi[k] / f;
    }
  }
  put(out, "se", vnums(se));
  put(out, "lo", vnums(lo));
  put(out, "hi", vnums(hi));
  put(out, "p", vnums(pv));
  if (has) {
    put(out, "adjlo", vnums(alo));
    put(out, "adjhi", vnums(ahi));
  }
  return true;
}

bool orrisk(Ctx &c, Val &out) {
  Dv o;
  CK(num(c, c["or"], "or", o, 1, 0.0, true));
  const double v = o[0];
  if (!std::isfinite(1 / v)) return c.fail("`or` is too small: its reciprocal is not finite.");
  double q = 0, s = 0;
  CK(one(c, c["rate"], "rate", 0, 1, q));
  CK(one(c, c["share"], "share", 0, 1, s));
  double r[4];
  CK(kchk(c, clab_orrisk(v, q, s, r, r + 1)));
  r[2] = r[0] / r[1];
  r[3] = v;
  static const char *const nm[] = {"exposed", "unexposed", "rr", "or"};
  out = nvec(4, nm, r);
  return true;
}

bool outtst(Ctx &c, Val &out) {
  Dv q, t, w;
  CK(num(c, c["q"], "q", q, -1, 0.0));
  for (double x : q.v) {
    if (x > 1) return c.fail("`q` must be at most 1.");
  }
  CK(num(c, c["t"], "t", t, 1));
  CK(wts(c, w, q.n()));
  if (!pos(w)) return c.fail("`w` must have a positive total.");
  double r[2];
  CK(kchk(c, clab_outtst(q.p(), w.p(), sat<int>(q.n()), t[0], r, r + 1)));
  static const char *const nm[] = {"stop", "hit"};
  out = nvec(2, nm, r);
  return true;
}

bool dspbm(Ctx &c, Val &out) {
  Dv p, ct, f;
  CK(gnum(c, c["pop"], "pop", p, -1, 0.0, true));
  const int n = sat<int>(p.n());
  CK(gnum(c, c["contact"], "contact", ct, n, 0.0, true));
  CK(gnum(c, c["force"], "force", f, n, 0.0, true));
  std::vector<std::string> g;
  CK(align(c, {{"pop", &p}, {"contact", &ct}, {"force", &f}}, g));
  g = grp(g, p.n());
  int i = 1;
  CK(ref(c, c["ref"], g, i));
  const std::size_t un = p.n();
  std::vector<double> cd(un), fd(un), rdv(un);
  CK(kchk(c, clab_dspbm(p.p(), ct.p(), f.p(), n, i - 1, cd.data(), fd.data(), rdv.data())));
  put(out, "group", vstrs(g));
  put(out, "ref", refcol(n, i));
  put(out, "cd", vnums(cd));
  put(out, "fd", vnums(fd));
  put(out, "rd", vnums(rdv));
  return true;
}

// count: rows of offending groups, columns of victim groups, both in the
// order of pop.
bool dyadrt(Ctx &c, Val &out) {
  Dv p, x;
  CK(gnum(c, c["pop"], "pop", p, -1, 0.0, true));
  const std::size_t g = p.n();
  std::vector<std::string> nm;
  CK(align(c, {{"pop", &p}}, nm));
  nm = grp(nm, g);
  const Val &t = c["count"];
  bool ok = t.t == Val::ARR && t.a.size() == g;
  for (std::size_t i = 0; ok && i < g; ++i) ok = t.a[i].t == Val::ARR && t.a[i].a.size() == g;
  if (!ok) return c.fail("`count` must be a %d by %d matrix.", sat<int>(g), sat<int>(g));
  Val flat = varr();  // column by column
  for (std::size_t j = 0; j < g; ++j) {
    for (std::size_t i = 0; i < g; ++i) flat.a.push_back(t.a[i].a[j]);
  }
  CK(num(c, flat, "count", x, -1, 0.0));
  if (!pos(x)) return c.fail("`count` holds no offences.");
  const std::size_t m = x.n();
  std::vector<int> off(m), vic(m);
  std::vector<std::string> so(m), sv(m);
  for (std::size_t k = 0; k < m; ++k) {
    off[k] = sat<int>(k % g);
    vic[k] = sat<int>(k / g);
    so[k] = nm[k % g];
    sv[k] = nm[k / g];
  }
  std::vector<double> ro(m), rp(m), no(m), ra(m);
  CK(kchk(c, clab_dyadrt(x.p(), off.data(), vic.data(), sat<int>(m), p.p(),
                         sat<int>(g), ro.data(), rp.data(), no.data(), ra.data())));
  put(out, "off", vstrs(so));
  put(out, "vic", vstrs(sv));
  put(out, "count", vnums(x.v));
  put(out, "rtoff", vnums(ro));
  put(out, "rtpair", vnums(rp));
  put(out, "nulloff", vnums(no));
  put(out, "ratio", vnums(ra));
  return true;
}

// Forensics.

bool kin(Ctx &c, double *k);
bool gtmpw(Ctx &c, Val &out);

// The match probability of a locus when the alternative source is a
// relative, or with f > 0 the genotype probability with inbreeding: as
// gtrel() of src/bind.cpp.
double gtrel(double p, double q, bool hom, double th, const double *k, double f, double mp) {
  if (f > 0) return hom ? p * p + f * p * (1 - p) : 2 * p * q * (1 - f);
  const double a = hom ? (2 * th + (1 - th) * p) / (1 + th) : (2 * th + (1 - th) * (p + q)) / (2 * (1 + th));
  return k[0] * mp + k[1] * a + k[2];
}

bool gtmp(Ctx &c, Val &out) {
  if (c.has("w")) return gtmpw(c, out);
  Dv p;
  CK(gnum(c, c["p"], "p", p, -1, 0.0, true));
  const std::size_t n = p.n();
  for (double x : p.v) {
    if (x > 1) return c.fail("`p` must be at most 1.");
  }
  std::vector<int> h0;
  if (c.has("hom")) {
    const Got gh = readb(c["hom"], h0);
    bool na = false;
    for (int v : h0) na = na || v < 0;
    if (gh == NOTNUM || na || (h0.size() != 1 && h0.size() != n)) {
      return c.fail("`hom` must be TRUE or FALSE, once or once per locus.");
    }
    if (gh == MATRIX) return notvec(c, "hom");
  } else {
    h0.assign(1, 0);
  }
  std::vector<int> h(n);
  for (std::size_t i = 0; i < n; ++i) h[i] = h0[h0.size() == 1 ? 0 : i];
  Dv qd;
  if (c.has("q")) {
    const Got gq = readd(c["q"], qd);
    if (gq == NOTNUM || qd.n() != n) return c.fail("`q` must be numbers, one per locus.");
    if (gq == MATRIX) return notvec(c, "q");
  } else {
    qd.v.assign(n, NaN);
  }
  std::vector<std::string> g;
  CK(align(c, {{"p", &p}, {"q", &qd}}, g));
  std::vector<double> q = qd.v;
  bool bad = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (h[i]) q[i] = 0;
    bad = bad || std::isnan(q[i]) || (!h[i] && (q[i] <= 0 || p[i] + q[i] > 1 + 1e-12));
  }
  if (bad) return c.fail("`q` must be above 0 with `p + q` at most 1 at every heterozygous locus.");
  double th = 0;
  if (c.has("theta")) {
    th = val1(c["theta"]);
    if (std::isnan(th) || th < 0 || th >= 1) {
      return c.fail("`theta` must be one number from 0 up to, not including, 1.");
    }
  }
  double kr[3] = {1, 0, 0};
  const bool hr = c.has("rel");
  if (hr) CK(kin(c, kr));
  double fv = 0;
  if (c.has("f")) {
    fv = val1(c["f"]);
    if (std::isnan(fv) || fv < 0 || fv > 1) return c.fail("`f` must be one number from 0 to 1.");
  }
  if (fv > 0 && (th > 0 || hr)) return c.fail("`f` applies only with `theta = 0` and no `rel`.");
  std::vector<double> mp(n);
  double l10 = 0;
  CK(kchk(c, clab_gtmp(p.p(), q.data(), h.data(), sat<int>(n), th, mp.data(), &l10)));
  if (hr || fv > 0) {
    l10 = 0;
    for (std::size_t i = 0; i < n; ++i) {
      mp[i] = gtrel(p[i], q[i], h[i] != 0, th, kr, fv, mp[i]);
      l10 += std::log10(mp[i]);
    }
  }
  Val loc, hl = varr();
  for (int v : h) hl.a.push_back(vbool(v != 0));
  put(loc, "locus", vstrs(grp(g, n)));
  put(loc, "hom", hl);
  put(loc, "mp", vnums(mp));
  put(out, "locus", loc);
  put(out, "log10mp", vnum(l10));
  put(out, "log10lr", vnum(-l10));
  return true;
}

// .gtmpw(): a reference population mixed of subpopulations, one column
// of p (and q) per subpopulation, weights w; gtmp() per column.
bool gtmpw(Ctx &c, Val &out) {
  Dv w;
  bool ok = readd(c["w"], w) == NUM && w.n() > 0;
  for (std::size_t s = 0; ok && s < w.n(); ++s) ok = !std::isnan(w[s]) && w[s] > 0;
  if (!ok || std::fabs(nsum(w.p(), w.n()) - 1) > 1e-9) {
    return c.fail("`w` must be positive weights that sum to 1, one per subpopulation.");
  }
  if ((c.has("theta") && val1(c["theta"]) != 0) || c.has("rel")) {
    return c.fail("`w` applies only with `theta = 0` and no `rel`.");
  }
  const std::size_t ns = w.n();
  // a matrix: an array of rows of ns numbers (null for NA)
  const auto mat = [ns](const Val &m) {
    bool g = m.t == Val::ARR && !m.a.empty();
    for (std::size_t i = 0; g && i < m.a.size(); ++i) {
      g = m.a[i].t == Val::ARR && m.a[i].a.size() == ns;
      for (std::size_t s = 0; g && s < ns; ++s) {
        const Val &e = m.a[i].a[s];
        g = e.t == Val::NUM || e.t == Val::NUL;
      }
    }
    return g;
  };
  const Val &pm = c["p"], &qm = c["q"];
  if (!mat(pm)) return c.fail("`p` must be a numeric matrix with one column per subpopulation (`w`).");
  const bool hq = c.has("q");
  if (hq && (!mat(qm) || qm.a.size() != pm.a.size())) return c.fail("`q` must be NULL or a matrix of the shape of `p`.");
  const std::size_t nl = pm.a.size();
  std::vector<double> mix(nl, 0.0), lg(ns);
  Val loc;
  for (std::size_t s = 0; s < ns; ++s) {
    Val a, pc = varr(), qc = varr();
    for (std::size_t i = 0; i < nl; ++i) {
      pc.a.push_back(pm.a[i].a[s]);
      if (hq) qc.a.push_back(qm.a[i].a[s]);
    }
    put(a, "p", pc);
    if (hq) put(a, "q", qc);
    if (c.has("hom")) put(a, "hom", c["hom"]);
    if (c.has("f")) put(a, "f", c["f"]);
    Ctx c2{"gtmp", &a, std::string(), {}};
    Val r;
    if (!gtmp(c2, r)) {
      c.err = c2.err;
      return false;
    }
    const Val &l = r.a[0];
    const Val &m = l.a[2];
    for (std::size_t i = 0; i < nl; ++i) mix[i] += w[s] * m.a[i].n;
    lg[s] = r.a[1].n;
    if (s == 0) loc = l;
  }
  double mx = -HUGE_VAL;
  for (double v : lg) mx = std::max(mx, v);
  std::vector<double> e(ns), po(ns);
  for (std::size_t s = 0; s < ns; ++s) e[s] = w[s] * std::pow(10.0, lg[s] - mx);
  const double se = nsum(e.data(), ns);
  const double tot = std::isfinite(mx) ? mx + std::log10(se) : -HUGE_VAL;
  for (std::size_t s = 0; s < ns; ++s) po[s] = e[s] / se;
  loc.a[2] = vnums(mix);
  std::vector<std::string> sn;
  for (std::size_t s = 0; s < ns; ++s) sn.push_back(w.nm.size() == ns ? w.nm[s] : std::to_string(s + 1));
  Val sb;
  put(sb, "sub", vstrs(sn));
  put(sb, "w", vnums(w.v));
  put(sb, "log10mp", vnums(lg));
  put(sb, "post", vnums(po));
  put(out, "locus", loc);
  put(out, "log10mp", vnum(tot));
  put(out, "log10lr", vnum(-tot));
  put(out, "sub", sb);
  return true;
}

bool cllr(Ctx &c, Val &out) {
  Dv s, d;
  CK(num(c, c["same"], "same", s, -1, 0.0, true));
  CK(num(c, c["diff"], "diff", d, -1, 0.0, true));
  double r = 0;
  CK(kchk(c, clab_cllr(s.p(), sat<int>(s.n()), d.p(), sat<int>(d.n()), &r)));
  out = vnum(r);
  return true;
}

bool lrpost(Ctx &c, Val &out) {
  Dv l, p;
  CK(num(c, c["lr"], "lr", l, -1, 0.0, true));
  CK(num(c, c["prior"], "prior", p, -1, 0.0, true));
  bool bad = p.n() != 1 && p.n() != l.n();
  for (std::size_t i = 0; i < p.n() && !bad; ++i) bad = p[i] >= 1;
  if (bad) return c.fail("`prior` must be below 1, once or once per ratio.");
  std::vector<double> o(l.n());
  for (std::size_t i = 0; i < l.n(); ++i) {
    const double q = p[p.n() == 1 ? 0 : i];
    o[i] = 1 / (1 + (1 - q) / (q * l[i]));
  }
  out = unbox(vnums(o));
  return true;
}

// .mix(): one side of a mixture ratio.
bool mix(Ctx &c, const Dv &p, const char *an, const char *bn, double &r) {
  std::vector<std::string> need;
  bool bad = !labs(c[an], need);
  for (std::size_t i = 0; i < need.size() && !bad; ++i) {
    bad = std::find(p.nm.begin(), p.nm.end(), need[i]) == p.nm.end();
  }
  std::sort(need.begin(), need.end());
  need.erase(std::unique(need.begin(), need.end()), need.end());
  if (bad || need.size() > 20) return c.fail("`%s` must be names of `p`, at most 20.", an);
  const double v = val1(c[bn]);
  if (std::isnan(v) || v < 0 || v != std::floor(v) || v > 50) {
    return c.fail("`%s` must be a whole number from 0 to 50.", bn);
  }
  std::vector<int> in(p.n());
  for (std::size_t i = 0; i < p.n(); ++i) {
    in[i] = std::binary_search(need.begin(), need.end(), p.nm[i]);
  }
  return kchk(c, clab_mixp(p.p(), in.data(), sat<int>(p.n()), sat<int>(v), &r));
}

// p: an object from allele to frequency.
bool mixlr(Ctx &c, Val &out) {
  Dv p;
  CK(num(c, c["p"], "p", p, -1, 0.0, true));
  std::vector<std::string> s = p.nm;
  std::sort(s.begin(), s.end());
  if (p.nm.empty() || std::adjacent_find(s.begin(), s.end()) != s.end() ||
      nsum(p.p(), p.n()) > 1 + 1e-12) {
    return c.fail("`p` must be uniquely named with a sum of at most 1.");
  }
  double r[3];
  CK(mix(c, p, "np", "xp", r[0]));
  CK(mix(c, p, "nd", "xd", r[1]));
  r[2] = r[0] / r[1];
  static const char *const nm[] = {"num", "den", "lr"};
  out = nvec(3, nm, r);
  return true;
}

bool dbsrch(Ctx &c, Val &out) {
  Dv m, nn;
  CK(num(c, c["mp"], "mp", m, 1, 0.0, true));
  const double mv = m[0];
  if (mv > 1) return c.fail("`mp` must be at most 1.");
  CK(num(c, c["n"], "n", nn, 1, 1.0));
  const double nv = nn[0];
  double r[3] = {0, 0, 0};
  const double e = nv * mv;
  r[0] = e < 1 ? e : 1;
  r[1] = -std::expm1(nv * std::log1p(-mv));
  const bool has = c.has("pop");
  double pop = 0;
  if (has) {
    Dv pp;
    CK(num(c, c["pop"], "pop", pp, 1, nv));
    pop = pp[0];
    r[2] = 1 / (1 + rd((pop - nv) * mv));
  }
  const bool hp = c.has("prior") || c.has("delta");
  if (hp && has) return c.fail("give `pop`, or `prior` and `delta`, not both.");
  double pi = 0, de = 0;
  if (hp) {
    pi = c.has("prior") ? val1(c["prior"]) : NaN;
    de = c.has("delta") ? val1(c["delta"]) : NaN;
    if (!(pi > 0 && de < 1 && pi <= de)) {
      return c.fail("`prior` and `delta` must be one number each, with 0 < `prior` <= `delta` < 1.");
    }
  } else if (has) {
    pi = 1 / pop;
    de = nv / pop;
  }
  std::vector<double> v = {r[0], r[1]};
  std::vector<const char *> nm = {"np", "any"};
  if (hp || has) {
    v.push_back(hp ? 1 / (1 + (1 - de) * mv / pi) : r[2]);
    v.push_back((1 - pi) / ((1 - de) * mv));
    v.push_back(pi / (de * mv));
    v.push_back((pi / (1 - pi)) / (de / (1 - de)));
    for (const char *s : {"post", "lrs", "lrd", "fac"}) nm.push_back(s);
  }
  // the chance of a matching pair in the database (Sjerps 2020, sec.
  // 14.4): the product exactly up to 1e7 profiles, then three terms of its
  // series, as .dbpair() of R/frns2.R
  double pr = 0;
  if (nv != std::floor(nv)) {
    pr = NA;
  } else if (nv < 2) {
    pr = 0;
  } else if ((nv - 1) * mv >= 1) {
    pr = 1;
  } else if (nv > 1e7) {
    const double s1 = nv * (nv - 1) / 2, s2 = (nv - 1) * nv * (2 * nv - 1) / 6;
    pr = -std::expm1(-(mv * s1 + mv * mv * s2 / 2 + mv * mv * mv * s1 * s1 / 3));
  } else {
    double s = 0, cc = 0;
    for (double k = 1; k <= nv - 1; ++k) {
      const double x = std::log1p(-mv * k), t = s + x;
      cc += std::fabs(s) >= std::fabs(x) ? (s - t) + x : (x - t) + s;
      s = t;
    }
    pr = -std::expm1(s + cc);
  }
  v.push_back(pr);
  nm.push_back("pair");
  out = nvec(sat<int>(v.size()), nm.data(), v.data());
  return true;
}

// .cal(): the ratios checked, and calibrated in the order given.
struct Cal {
  Dv s, d;
  std::vector<double> cs, cd;
  double min = 0;
};

bool cal(Ctx &c, Cal &k) {
  CK(num(c, c["same"], "same", k.s, -1, 0.0, true));
  CK(num(c, c["diff"], "diff", k.d, -1, 0.0, true));
  const std::size_t ns = k.s.n(), nd = k.d.n(), n = ns + nd;
  if (n > INT_MAX) return c.fail("`same` is too long for crimlab: more than %d values.", INT_MAX);
  std::vector<double> lr(k.s.v);
  lr.insert(lr.end(), k.d.v.begin(), k.d.v.end());
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&lr](std::size_t i, std::size_t j) { return lr[i] < lr[j]; });
  std::vector<int> is(n);
  std::vector<double> ls(n), post(n), work(2 * n);
  for (std::size_t i = 0; i < n; ++i) {
    is[i] = o[i] < ns;
    ls[i] = lr[o[i]];
  }
  CK(kchk(c, clab_lrcal(ls.data(), is.data(), sat<int>(n), post.data(), work.data(), &k.min)));
  k.cs.resize(ns);
  k.cd.resize(nd);
  for (std::size_t i = 0; i < n; ++i) {
    const double x = post[i] / (1 - post[i]) * static_cast<double>(nd) / static_cast<double>(ns);
    if (o[i] < ns) k.cs[o[i]] = x;
    else k.cd[o[i] - ns] = x;
  }
  return true;
}

bool cllrmin(Ctx &c, Val &out) {
  Cal k;
  CK(cal(c, k));
  double r[3];
  CK(kchk(c, clab_cllr(k.s.p(), sat<int>(k.s.n()), k.d.p(), sat<int>(k.d.n()), r)));
  r[1] = k.min;
  r[2] = r[0] - k.min;
  static const char *const nm[] = {"cllr", "min", "cal"};
  out = nvec(3, nm, r);
  return true;
}

bool lrcal(Ctx &c, Val &out) {
  Cal k;
  CK(cal(c, k));
  put(out, "same", unbox(vnums(k.cs)));
  put(out, "diff", unbox(vnums(k.cd)));
  return true;
}

// one curve of tipplt(): sorted log10 ratios and the share at or above
Val curve(const Dv &x) {
  const std::size_t n = x.n();
  std::vector<double> l(n), s(n);
  for (std::size_t i = 0; i < n; ++i) l[i] = std::log10(x[i]);
  std::sort(l.begin(), l.end());
  for (std::size_t i = 0; i < n; ++i) s[i] = static_cast<double>(n - i) / static_cast<double>(n);
  Val out;
  put(out, "log10lr", vnums(l));
  put(out, "share", vnums(s));
  return out;
}

bool tipplt(Ctx &c, Val &out) {
  Dv s, d;
  CK(num(c, c["same"], "same", s, -1, 0.0, true));
  CK(num(c, c["diff"], "diff", d, -1, 0.0, true));
  put(out, "same", curve(s));
  put(out, "diff", curve(d));
  return true;
}

// log(1 + e^z), without overflow for large z
double softplus(double z) { return z > 0 ? z + std::log1p(std::exp(-z)) : std::log1p(std::exp(z)); }

// One empirical cross-entropy, as src/bind.cpp computes it.
double ece(const double *s, std::size_t ns, const double *d, std::size_t nd, double lo,
           double odds, double pr, double *t) {
  const double lg = lo * std::log(10.0);
  const bool fin = std::isfinite(odds) && odds > 0;
  for (std::size_t k = 0; k < ns; ++k) {
    const double x = fin && std::isfinite(s[k]) && s[k] > 0 ? s[k] * odds : 0;
    if (std::isfinite(x) && x > 0) {
      t[k] = x < 1 ? std::log1p(x) - std::log(x) : std::log1p(1 / x);
    } else {
      t[k] = softplus(-(std::log(s[k]) + lg));
    }
  }
  const double a = nmean(t, ns);
  for (std::size_t k = 0; k < nd; ++k) {
    const double x = fin && std::isfinite(d[k]) && d[k] > 0 ? d[k] * odds : 0;
    t[k] = std::isfinite(x) && x > 0 ? std::log1p(x) : softplus(std::log(d[k]) + lg);
  }
  const double b = nmean(t, nd);
  return (rd(pr * a) + rd((1 - pr) * b)) / std::log(2.0);
}

// lo: log10 prior odds; by default -2.5 to 2.5 by 0.05, as in Python.
bool eceplt(Ctx &c, Val &out) {
  Cal k;
  CK(cal(c, k));
  Dv l;
  if (c.has("lo")) {
    CK(num(c, c["lo"], "lo", l));
  } else {
    // the product rounded before the sum, as Python computes it: a fused
    // multiply-add would give other grid points (1.4e-16 for 0)
    for (int i = 0; i <= 100; ++i) l.v.push_back(std::min(-2.5 + rd(i * 0.05), 2.5));
  }
  const std::size_t nl = l.n(), ns = k.s.n(), nd = k.d.n();
  std::vector<double> e(nl), m(nl), r(nl), t(ns > nd ? ns : nd);
  const double unit = 1.0;
  for (std::size_t i = 0; i < nl; ++i) {
    const double odds = rpow(10.0, l[i]);
    const double pr = std::isinf(odds) ? 1.0 : odds / (1 + odds);
    e[i] = ece(k.s.p(), ns, k.d.p(), nd, l[i], odds, pr, t.data());
    m[i] = ece(k.cs.data(), ns, k.cd.data(), nd, l[i], odds, pr, t.data());
    r[i] = ece(&unit, 1, &unit, 1, l[i], odds, pr, t.data());
  }
  put(out, "lo", vnums(l.v));
  put(out, "ece", vnums(e));
  put(out, "min", vnums(m));
  put(out, "ref", vnums(r));
  return true;
}

// A genotype table: one pair of alleles, an array of pairs (one per
// locus) or an object from locus to pair. Labels (num false) or numbers
// (num true), two per row, and the loci when the table names them.
struct Tab {
  std::vector<std::string> lab;
  std::vector<double> x;
  std::vector<std::string> loci;
  std::size_t rows() const { return (lab.empty() ? x.size() : lab.size()) / 2; }
};

bool tab1(const Val &v, bool num, Tab &t) {
  t = Tab();
  auto pair = [&](const Val &r) {
    if (r.t != Val::ARR || r.a.size() != 2) return false;
    for (const Val &e : r.a) {
      std::string s;
      if (num ? e.t != Val::NUM : !lab(e, s)) return false;
      if (num) t.x.push_back(e.n);
      else t.lab.push_back(s);
    }
    return true;
  };
  if (v.t == Val::OBJ) {
    t.loci = v.k;
  } else if (v.t != Val::ARR || v.a.empty()) {
    return false;
  } else if (v.a[0].t != Val::ARR) {
    return pair(v);
  }
  for (const Val &r : v.a) {
    if (!pair(r)) return false;
  }
  return true;
}

// A failed read leaves t empty: no loci without their rows.
bool tab(const Val &v, bool num, Tab &t) {
  if (tab1(v, num, t)) return true;
  t = Tab();
  return false;
}

bool gtab(Ctx &c, const char *an, const char *nm, Tab &t) {
  if (!tab(c[an], false, t)) {
    return c.fail("`%s` must be a genotype: a pair of allele labels, an array of pairs (one per "
                  "locus) or an object from locus to pair.", nm);
  }
  return true;
}

bool nrows(Ctx &c, const char *nm, const Tab &t, std::size_t n) {
  if (t.rows() != n) return c.fail("`%s` must have %d rows, not %d.", nm, sat<int>(n), sat<int>(t.rows()));
  return true;
}

// The tables matched by locus: the loci of the first that names them;
// every other table that names its loci is put in their order.
bool loci(Ctx &c, std::vector<std::pair<const char *, Tab *>> ts, std::vector<std::string> &loc) {
  loc.clear();
  const char *ln = nullptr;
  for (auto &a : ts) {
    Tab &t = *a.second;
    if (t.loci.empty()) continue;
    if (ln == nullptr) {
      ln = a.first;
      loc = t.loci;
      std::vector<std::string> s = loc;
      std::sort(s.begin(), s.end());
      const auto d = std::adjacent_find(s.begin(), s.end());
      if (d != s.end()) return c.fail("`%s` names a locus twice: %s.", ln, d->c_str());
      continue;
    }
    bool ok = t.loci.size() == loc.size();
    Tab u = t;
    for (std::size_t i = 0; ok && i < loc.size(); ++i) {
      const auto j = std::find(t.loci.begin(), t.loci.end(), loc[i]);
      ok = j != t.loci.end();
      if (!ok) break;
      const std::size_t k = sat<std::size_t>(j - t.loci.begin());
      for (std::size_t h = 0; h < 2; ++h) {
        if (t.lab.empty()) u.x[2 * i + h] = t.x[2 * k + h];
        else u.lab[2 * i + h] = t.lab[2 * k + h];
      }
    }
    if (!ok) return c.fail("`%s` must name the same loci as `%s`.", a.first, ln);
    u.loci = loc;
    t = u;
  }
  return true;
}

// The alleles of the tables as codes, one per distinct label, from 1.
std::vector<std::vector<int>> codes(const std::vector<const Tab *> &ts) {
  std::vector<std::string> u;
  std::vector<std::vector<int>> out;
  for (const Tab *t : ts) {
    std::vector<int> v;
    for (const std::string &s : t->lab) {
      auto j = std::find(u.begin(), u.end(), s);
      if (j == u.end()) j = u.insert(u.end(), s);
      v.push_back(sat<int>(j - u.begin()) + 1);
    }
    out.push_back(v);
  }
  return out;
}

// .gf(): the frequencies of the alleles of the table g, read by tab()
// into f (ok false when freq is no table of pairs of numbers).
bool gf(Ctx &c, const Tab &f, bool ok, const std::vector<int> &g, const char *gn) {
  const std::size_t nr = g.size() / 2;
  bool bad = !ok || f.x.size() != 2 * nr;
  for (std::size_t i = 0; !bad && i < f.x.size(); ++i) bad = std::isnan(f.x[i]) || f.x[i] <= 0 || f.x[i] > 1;
  if (bad) {
    return c.fail("`freq` must hold the frequencies of the alleles of `%s`, same shape, above 0 "
                  "and at most 1.", gn);
  }
  for (std::size_t i = 0; i < nr; ++i) {
    if (g[2 * i] == g[2 * i + 1] && f.x[2 * i] != f.x[2 * i + 1]) {
      return c.fail("`freq` gives two frequencies for one allele of a homozygote.");
    }
  }
  return true;
}

// .kin(): the identity-by-descent probabilities of a relationship.
bool kin(Ctx &c, double *k) {
  static const char *const nm[] = {"parent", "sibling", "half", "cousin"};
  static const double ks[4][3] = {{0, 1, 0}, {0.25, 0.5, 0.25}, {0.5, 0.5, 0}, {0.75, 0.25, 0}};
  const Val &rel = c["rel"];
  if (rel.t == Val::NUL || rel.t == Val::STR) {
    const std::string s = rel.t == Val::NUL ? "parent" : rel.s;
    for (int i = 0; i < 4; ++i) {
      if (s == nm[i]) {
        std::memcpy(k, ks[i], sizeof ks[i]);
        return true;
      }
    }
  } else {
    Dv v;
    if (readd(rel, v) == NUM && v.n() == 3) {
      bool ok = true;
      for (int i = 0; i < 3; ++i) ok = ok && !std::isnan(v[sat<std::size_t>(i)]) && v[sat<std::size_t>(i)] >= 0;
      if (ok && std::fabs(nsum(v.p(), 3) - 1) < 1e-9) {
        std::memcpy(k, v.p(), 3 * sizeof(double));
        return true;
      }
    }
  }
  return c.fail("`rel` must be one of parent, sibling, half, cousin, or three probabilities that "
                "sum to 1.");
}

// .idx(): the per-locus indices with their loci, their log10 total and the
// posterior at even prior odds.
void idx(const std::vector<std::string> &loc, const std::vector<double> &ix, Val &out) {
  const std::size_t nr = ix.size();
  std::vector<double> lg(nr);
  for (std::size_t i = 0; i < nr; ++i) lg[i] = std::log10(ix[i]);
  const double l10 = nsum(lg.data(), nr);
  Val l;
  put(l, "locus", vstrs(grp(loc, nr)));
  put(l, "idx", vnums(ix));
  put(out, "locus", l);
  put(out, "log10idx", vnum(l10));
  put(out, "post", vnum(1 / (1 + rpow(10.0, -l10))));
}

// The kinship index of one locus with coancestry th (Weir 2020, secs.
// 12.2.2.1 and 12.3): genotypes a b and c d (allele codes), pa and pb the
// frequencies of a and b, k the IBD probabilities. By the sampling formula
// Pr(y | n alleles seen) = (n_y th + (1 - th) p_y) / (1 + (n - 1) th),
// KI = k0 + k1 P1 / P0 + k2 P2 / P0 with P0 = P(G2 | G1, 0 IBD), P1 = P(G2 |
// G1, 1 IBD), P2 = 1 when G2 is G1. The frequency of an allele of G2 not in
// G1 cancels from every ratio, so 1 stands in for it.
double kinth(int a, int b, int c, int d, double pa, double pb, const double *k, double th) {
  const auto fr = [&](int y) { return y == a ? pa : y == b ? pb : 1.0; };
  const auto pr = [&](int y, const int *s, int n) {
    int m = 0;
    for (int i = 0; i < n; ++i) m += s[i] == y;
    return (m * th + (1 - th) * fr(y)) / (1 + (n - 1) * th);
  };
  const int g1[2] = {a, b}, s3[3] = {a, b, c};
  const double p0 = (c == d ? 1 : 2) * pr(c, g1, 2) * pr(d, s3, 3);
  double p1 = 0.5 * ((c == a) + (c == b)) * pr(d, g1, 2);
  if (c != d) p1 += 0.5 * ((d == a) + (d == b)) * pr(c, g1, 2);
  const bool eq = (a == c && b == d) || (a == d && b == c);
  return k[0] + k[1] * p1 / p0 + (eq ? k[2] / p0 : 0.0);
}

// The paternity index of one locus with coancestry th (Weir 2020, Table
// 12.4): child c1 c2 (frequencies p1 p2), mother m, alleged father af. The
// numerator is Mendel's; in the denominator the paternal allele is drawn
// after the four alleles of the mother and the alleged father.
double patth(int c1, int c2, double p1, double p2, const int *m, const int *af, double th) {
  const int s[4] = {m[0], m[1], af[0], af[1]};
  const auto pr = [&](int y, double py) {
    int n = 0;
    for (int v : s) n += v == y;
    return (n * th + (1 - th) * py) / (1 + 3 * th);
  };
  double num = 0.0, den = 0.0;
  for (int i = 0; i < 2; ++i) {
    const int g = m[i];
    if (c1 == c2) {
      if (g == c1) den += 0.5 * pr(c1, p1);
    } else {
      if (g == c1) den += 0.5 * pr(c2, p2);
      if (g == c2) den += 0.5 * pr(c1, p1);
    }
    for (int j = 0; j < 2; ++j) {
      const int h = af[j];
      if ((g == c1 && h == c2) || (g == c2 && h == c1)) num += 0.25;
    }
  }
  return den > 0.0 ? num / den : std::nan("");
}

// theta: one number from 0 up to 1 (0 when left out).
bool th01(Ctx &c, double &th) {
  th = 0;
  if (!c.has("theta")) return true;
  th = val1(c["theta"]);
  return !(std::isnan(th) || th < 0 || th >= 1) ||
         c.fail("`theta` must be one number from 0 up to, not including, 1.");
}

bool kinidx(Ctx &c, Val &out) {
  Tab a, b, f;
  CK(gtab(c, "g1", "g1", a));
  CK(gtab(c, "g2", "g2", b));
  CK(nrows(c, "g2", b, a.rows()));
  const bool fok = tab(c["freq"], true, f);
  std::vector<std::string> loc;
  CK(loci(c, {{"g1", &a}, {"g2", &b}, {"freq", &f}}, loc));
  const auto k = codes({&a, &b});
  CK(gf(c, f, fok, k[0], "g1"));
  double r[3];
  CK(kin(c, r));
  double th = 0;
  CK(th01(c, th));
  std::vector<double> ix(a.rows());
  CK(kchk(c, clab_kinidx(k[0].data(), k[1].data(), f.x.data(), sat<int>(a.rows()), r, ix.data())));
  for (std::size_t i = 0; th > 0 && i < ix.size(); ++i) {
    ix[i] = kinth(k[0][2 * i], k[0][2 * i + 1], k[1][2 * i], k[1][2 * i + 1], f.x[2 * i], f.x[2 * i + 1], r, th);
  }
  idx(loc, ix, out);
  return true;
}

bool patidx(Ctx &c, Val &out) {
  const bool hasm = c.has("mother");
  // without the mother: kinidx(child, father, freq, "parent"), its
  // messages naming g1 and g2
  const char *cn = hasm ? "child" : "g1", *fn = hasm ? "father" : "g2";
  Tab a, b, m, f;
  CK(gtab(c, "child", cn, a));
  CK(gtab(c, "father", fn, b));
  CK(nrows(c, fn, b, a.rows()));
  if (hasm) {
    CK(gtab(c, "mother", "mother", m));
    CK(nrows(c, "mother", m, a.rows()));
  }
  const bool fok = tab(c["freq"], true, f);
  std::vector<std::string> loc;
  CK(loci(c, {{cn, &a}, {fn, &b}, {"mother", &m}, {"freq", &f}}, loc));
  const auto k = hasm ? codes({&a, &b, &m}) : codes({&a, &b});
  CK(gf(c, f, fok, k[0], cn));
  double th = 0;
  CK(th01(c, th));
  const int nr = sat<int>(a.rows());
  std::vector<double> ix(a.rows());
  if (c.has("mu")) {
    if (!hasm) return c.fail("`mu` needs the mother's genotype.");
    if (th > 0) return c.fail("`mu` and `theta` above 0 cannot be combined.");
    // repeat numbers of the labels, the rates and the step shares
    std::vector<double> rc, rf, rm;
    const std::pair<decltype(&a), std::vector<double> *> prs[3] = {{&a, &rc}, {&b, &rf}, {&m, &rm}};
    for (const auto &pr : prs) {
      for (const std::string &l : pr.first->lab) {
        char *e = nullptr;
        const double v = std::strtod(l.c_str(), &e);
        if (l.empty() || *e != 0 || !std::isfinite(v)) return c.fail("with `mu` the alleles must be repeat numbers.");
        pr.second->push_back(v);
      }
      if (pr.first->lab.empty()) *pr.second = pr.first->x;
    }
    Dv dm, dw, ds;
    const bool okm = readd(c["mu"], dm) == NUM;
    const bool okw = !c.has("mum") || readd(c["mum"], dw) == NUM;
    const bool oks = !c.has("steps") || readd(c["steps"], ds) == NUM;
    const std::size_t n = a.rows();
    if (!okm || !okw || (dm.n() != 1 && dm.n() != n) || (c.has("mum") && dw.n() != 1 && dw.n() != n)) {
      return c.fail("`mu` and `mum` must have one value or one per locus.");
    }
    if (!oks || (c.has("steps") && ds.n() < 1)) return c.fail("`steps` must have one value at least.");
    std::vector<double> mu(n), mm(n, 0.0), st;
    for (std::size_t i = 0; i < n; ++i) {
      mu[i] = dm[dm.n() == 1 ? 0 : i];
      if (c.has("mum")) mm[i] = dw[dw.n() == 1 ? 0 : i];
    }
    if (c.has("steps")) {
      for (std::size_t i = 0; i < ds.n(); ++i) st.push_back(ds[i]);
    } else {
      st.push_back(0.9);
    }
    CK(kchk(c, clab_patmu(rc.data(), rm.data(), rf.data(), f.x.data(), nr, mu.data(), mm.data(), st.data(),
                          static_cast<int>(st.size()), ix.data())));
  } else if (hasm) {
    CK(kchk(c, clab_patidx(k[0].data(), k[2].data(), k[1].data(), f.x.data(), nr, ix.data())));
    for (std::size_t i = 0; th > 0 && i < ix.size(); ++i) {
      ix[i] = patth(k[0][2 * i], k[0][2 * i + 1], f.x[2 * i], f.x[2 * i + 1], k[2].data() + 2 * i,
                    k[1].data() + 2 * i, th);
    }
  } else {
    const double r[3] = {0, 1, 0};
    CK(kchk(c, clab_kinidx(k[0].data(), k[1].data(), f.x.data(), nr, r, ix.data())));
    for (std::size_t i = 0; th > 0 && i < ix.size(); ++i) {
      ix[i] = kinth(k[0][2 * i], k[0][2 * i + 1], k[1][2 * i], k[1][2 * i + 1], f.x[2 * i], f.x[2 * i + 1], r, th);
    }
  }
  idx(loc, ix, out);
  return true;
}

// Policing.

bool clrsmp(Ctx &c, Val &out) {
  Dv ca, ra, cb, rb;
  CK(gnum(c, c["clra"], "clra", ca, -1, 0.0));
  const int n = sat<int>(ca.n());
  CK(gnum(c, c["reca"], "reca", ra, n, 0.0, true));
  CK(gnum(c, c["clrb"], "clrb", cb, n, 0.0));
  CK(gnum(c, c["recb"], "recb", rb, n, 0.0, true));
  std::vector<std::string> g;
  CK(align(c, {{"clra", &ca}, {"reca", &ra}, {"clrb", &cb}, {"recb", &rb}}, g));
  std::vector<double> v[6];
  for (auto &x : v) x.resize(ca.n());
  double tot[8];
  int cnt[3];
  CK(kchk(c, clab_clrsmp(ca.p(), ra.p(), cb.p(), rb.p(), n, v[0].data(), v[1].data(), v[2].data(),
                         v[3].data(), v[4].data(), v[5].data(), tot, cnt)));
  static const char *const pnm[] = {"ratea", "rateb", "sharea", "shareb", "rateeff", "mixeff"};
  Val parts;
  put(parts, "part", vstrs(grp(g, ca.n())));
  for (int k = 0; k < 6; ++k) put(parts, pnm[k], vnums(v[k]));
  for (int k = 0; k < 3; ++k) tot[5 + k] = cnt[k];
  static const char *const tnm[] = {"ratea", "rateb", "change", "rateeff",
                                    "mixeff", "up",    "down",   "simpson"};
  put(out, "parts", parts);
  put(out, "total", nvec(8, tnm, tot));
  return true;
}

bool expbnd(Ctx &c, Val &out) {
  Dv y, m, gm;
  CK(gnum(c, c["y"], "y", y, -1, 0.0, true));
  const int n = sat<int>(y.n());
  CK(gnum(c, c["m"], "m", m, n, 0.0, true));
  CK(num(c, c["gamma"], "gamma", gm, 1, 1.0));
  std::vector<std::string> g;
  CK(align(c, {{"y", &y}, {"m", &m}}, g));
  g = grp(g, y.n());
  int i = 1;
  CK(ref(c, c["ref"], g, i));
  std::vector<double> v[6];
  for (auto &x : v) x.resize(y.n());
  std::vector<int> sg(y.n());
  CK(kchk(c, clab_expbnd(y.p(), m.p(), n, i - 1, gm[0], v[0].data(), v[1].data(), v[2].data(),
                         v[3].data(), v[4].data(), v[5].data(), sg.data())));
  static const char *const nm[] = {"rate", "lo", "hi", "ratio", "rlo", "rhi"};
  put(out, "group", vstrs(g));
  put(out, "ref", refcol(n, i));
  for (int k = 0; k < 6; ++k) put(out, nm[k], vnums(v[k]));
  put(out, "sign", vints(sg));
  return true;
}

bool misrd(Ctx &c, Val &out) {
  double r1 = 0, r0 = 0, p = 0, s = 0, sp = 0;
  CK(p01(c, c["r1"], "r1", r1));
  CK(p01(c, c["r0"], "r0", r0));
  CK(one(c, c["prev"], "prev", 0, 1, p));
  CK(p01(c, c["se"], "se", s));
  CK(p01(c, c["sp"], "sp", sp));
  const double d1 = rd(p * s) + rd((1 - p) * (1 - sp));
  if (d1 <= 0 || d1 >= 1) return c.fail("`se` and `sp` leave a recorded group empty.");
  double r[5];
  CK(kchk(c, clab_misrd(r1, r0, p, s, sp, r)));
  static const char *const nm[] = {"true", "measured", "factor", "d1", "d0"};
  out = nvec(5, nm, r);
  return true;
}

bool rtmhs(Ctx &c, Val &out) {
  Dv x1, x2, ct, w;
  CK(num(c, c["x1"], "x1", x1));
  const int n = sat<int>(x1.n());
  CK(num(c, c["x2"], "x2", x2, n));
  CK(num(c, c["cut"], "cut", ct, 1));
  CK(wts(c, w, x1.n()));
  bool any = false;
  for (std::size_t i = 0; i < x1.n() && !any; ++i) any = x1[i] > ct[0] && w[i] > 0;
  if (!any) return c.fail("no place with weight exceeds `cut`.");
  double r[7];
  CK(kchk(c, clab_rtmhs(x1.p(), x2.p(), w.p(), n, ct[0], r)));
  static const char *const nm[] = {"nsel", "change", "mirror", "sym", "excess", "low", "lowsym"};
  out = nvec(7, nm, r);
  return true;
}

// Corrections.

bool incap(Ctx &c, Val &out) {
  Dv l, q, s, sh;
  CK(gnum(c, c["lam"], "lam", l, -1, 0.0, true));
  const std::size_t n = l.n();
  CK(gnum(c, c["q"], "q", q, -1, 0.0, true));
  for (double x : q.v) {
    if (x > 1) return c.fail("`q` must be at most 1.");
  }
  CK(gnum(c, c["s"], "s", s, -1, 0.0));
  if (q.n() != 1 && q.n() != n) return c.fail("`q` must have length 1 or %d.", sat<int>(n));
  if (s.n() != 1 && s.n() != n) return c.fail("`s` must have length 1 or %d.", sat<int>(n));
  const bool has = c.has("share");
  if (has) {
    CK(gnum(c, c["share"], "share", sh, sat<std::int64_t>(n), 0.0));
    if (std::fabs(nsum(sh.p(), n) - 1) > 1e-9) return c.fail("`share` must sum to 1.");
  }
  std::vector<std::string> g;
  CK(align(c, {{"lam", &l}, {"q", q.n() == n ? &q : nullptr}, {"s", s.n() == n ? &s : nullptr},
               {"share", has ? &sh : nullptr}}, g));
  g = grp(g, n);
  const std::size_t nr = has ? n + 1 : n;
  std::vector<double> v[6];
  for (auto &x : v) x.resize(nr);
  for (std::size_t i = 0; i < n; ++i) {
    v[0][i] = l[i];
    v[1][i] = q[q.n() == 1 ? 0 : i];
    v[2][i] = s[s.n() == 1 ? 0 : i];
  }
  double agg[3];
  CK(kchk(c, clab_incap(v[0].data(), v[1].data(), v[2].data(), sat<int>(n),
                        has ? sh.p() : nullptr, v[3].data(), v[4].data(), v[5].data(), agg)));
  if (has) {
    v[0][n] = agg[0];
    v[1][n] = NA;
    v[2][n] = NA;
    v[3][n] = agg[1];
    v[4][n] = agg[2];
    v[5][n] = NA;
    g.push_back("all");
  }
  static const char *const nm[] = {"lam", "q", "s", "rate", "prev", "marg"};
  put(out, "group", vstrs(g));
  for (int k = 0; k < 6; ++k) put(out, nm[k], vnums(v[k]));
  return true;
}

bool incapr(Ctx &c, Val &out) {
  Dv l;
  CK(num(c, c["lam"], "lam", l, -1, 0.0));
  for (std::size_t i = 1; i < l.n(); ++i) {
    if (l[i] - l[i - 1] > 0) return c.fail("`lam` must never increase.");
  }
  int sv = 0, tv = 0;
  CK(whole(c, c["s"], "s", 1, sv));
  CK(whole(c, c["t0"], "t0", 0, tv));
  if (static_cast<double>(tv) + sv > static_cast<double>(l.n()) - 1) {
    return c.fail("`lam` must have length at least t0 + s + 1.");
  }
  double rv = 0;
  if (c.has("r")) CK(p01(c, c["r"], "r", rv));
  double o[5];
  CK(kchk(c, clab_incapr(l.p(), sat<int>(l.n()), tv, sv, rv, o)));
  static const char *const nm[] = {"prev", "net", "upper", "lower", "later"};
  out = nvec(5, nm, o);
  return true;
}

bool sellab(Ctx &c, Val &out) {
  std::vector<int> rel, rule;
  CK(lgl(c, c["rel"], "rel", -1, rel));
  const std::size_t n = rel.size();
  CK(lgl(c, c["rule"], "rule", sat<std::int64_t>(n), rule));
  Dv y;
  const Got gy = readd(c["y"], y);
  if (gy == NOTNUM || y.n() != n) return c.fail("`y` must be numbers, one per defendant.");
  if (gy == MATRIX) return notvec(c, "y");
  std::vector<double> yv = y.v;
  for (std::size_t i = 0; i < n; ++i) {
    if (rel[i] && !(yv[i] == 0 || yv[i] == 1)) {
      return c.fail("`y` must be 0 or 1 for every released defendant.");
    }
    if (!rel[i]) yv[i] = 0;
  }
  Dv w;
  CK(wts(c, w, n));
  if (!pos(w, &rel)) return c.fail("the judge released nobody.");
  if (!pos(w, &rule)) return c.fail("the rule releases nobody.");
  // .ckmarg("per"): "released" or "all"
  int pa = 0;
  if (c.has("per")) {
    const Val &pv = c["per"];
    const Val &p1 = pv.t == Val::ARR && pv.a.size() == 1 ? pv.a[0] : pv;
    if (p1.t == Val::STR && p1.s == "all") {
      pa = 1;
    } else if (!(p1.t == Val::STR && p1.s == "released")) {
      return c.fail("`per` must be one of \"released\", \"all\", not \"%s\".", p1.t == Val::STR ? p1.s.c_str() : "?");
    }
  }
  double r[6];
  CK(kchk(c, clab_sellab(yv.data(), rel.data(), rule.data(), w.p(), sat<int>(n), r)));
  if (pa == 1) {
    // per defendant heard: the rates over the weight of everyone
    double sw = 0, sr = 0, sj = 0;
    for (std::size_t i = 0; i < n; ++i) {
      sw += w[i];
      if (rule[i]) sr += w[i];
      if (rel[i]) sj += w[i];
    }
    r[0] *= sj / sw;
    for (int k = 2; k < 5; ++k) r[k] *= sr / sw;
  }
  static const char *const nm[] = {"obs", "unobs", "lower", "upper", "width", "naive"};
  out = nvec(6, nm, r);
  return true;
}

bool losbnd(Ctx &c, Val &out) {
  Dv d, o;
  CK(num(c, c["done"], "done", d, -1, 0.0));
  CK(num(c, c["open"], "open", o, -1, 0.0));
  double r[4];
  CK(kchk(c, clab_losbnd(d.p(), sat<int>(d.n()), o.p(), sat<int>(o.n()), r)));
  static const char *const nm[] = {"mean", "age", "lower", "bias"};
  out = nvec(4, nm, r);
  return true;
}

bool sntbnd(Ctx &c, Val &out) {
  Dv y;
  CK(num(c, c["y"], "y", y, -1, 0.0));
  const std::size_t n = y.n();
  for (double x : y.v) {
    if (!(x == 0 || x == 1)) return c.fail("`y` must be 0 or 1.");
  }
  // the labels of z, and its kind: 'l' (all bools), 'n' (numbers, bools
  // among them) or 's'
  const Val &zv = c["z"];
  std::vector<std::string> z;
  bool bad = zv.t != Val::ARR || zv.a.size() != n;
  bool alll = true, alln = true;
  for (std::size_t i = 0; !bad && i < n; ++i) {
    std::string s;
    bad = !lab(zv.a[i], s);
    alll = alll && zv.a[i].t == Val::BOOL;
    alln = alln && zv.a[i].t != Val::STR;
    z.push_back(s);
  }
  if (bad) return c.fail("`z` must have length %d and no missing values.", sat<int>(n));
  const char kind = alll ? 'l' : alln ? 'n' : 's';
  // lv <- sort(unique(z)): exactly two labels, in code-point order
  std::vector<std::string> lv = z;
  std::sort(lv.begin(), lv.end());
  lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
  if (lv.size() != 2) return c.fail("`z` must take exactly two values.");
  std::size_t tr = 1;
  if (!c.has("treat")) {
    const bool b = kind == 'n' && lv[0] == "0" && lv[1] == "1";
    if (kind != 'l' && !b) {
      return c.fail("`treat` must name the treatment, %s or %s: it is chosen by default only for a "
                    "logical `z` (TRUE) or a `z` of 0 and 1 (1).",
                    lv[0].c_str(), lv[1].c_str());
    }
  } else {
    std::string t;
    if (!lab(c["treat"], t) || (t != lv[0] && t != lv[1])) {
      return c.fail("`treat` must be one of the values of `z`.");
    }
    tr = t == lv[0] ? 0 : 1;
  }
  Dv w;
  CK(wts(c, w, n));
  if (!pos(w)) return c.fail("`w` must have a positive total.");
  std::vector<int> zi(n);
  for (std::size_t i = 0; i < n; ++i) zi[i] = z[i] == lv[tr];
  double r[11];
  CK(kchk(c, clab_sntbnd(y.p(), zi.data(), w.p(), sat<int>(n), r)));
  const double col[4][3] = {{r[2], r[3], NA},
                            {r[4], r[6], r[8]},
                            {r[5], r[7], r[9]},
                            {r[0] / r[2], r[1] / r[3], r[10]}};
  static const char *const nm[] = {"share", "lower", "upper", "observed"};
  put(out, "term", vstrs({lv[1 - tr], lv[tr], "effect"}));
  for (int k = 0; k < 4; ++k) put(out, nm[k], vnums(col[k], 3));
  return true;
}

bool hzdsel(Ctx &c, Val &out) {
  double s = 0, h = 0, l = 0;
  CK(one(c, c["s"], "s", 0, 1, s));
  CK(p01(c, c["h"], "h", h));
  CK(p01(c, c["l"], "l", l));
  if (l >= h) return c.fail("`l` must be below `h`.");
  Dv sa, sb;
  CK(gnum(c, c["surh"], "surh", sa, 2, 0.0, true));
  CK(gnum(c, c["surl"], "surl", sb, 2, 0.0, true));
  for (double x : sa.v) {
    if (x > 1) return c.fail("`surh` must be at most 1.");
  }
  for (double x : sb.v) {
    if (x > 1) return c.fail("`surl` must be at most 1.");
  }
  double r[5];
  CK(kchk(c, clab_hzdsel(s, h, l, sa.p(), sb.p(), r)));
  static const char *const nm[] = {"share0", "share1", "haz0", "haz1", "ratio"};
  out = nvec(5, nm, r);
  return true;
}

// .pick() (src/spin.cpp): one of the n strings opt, into k.
bool pick(Ctx &c, const Val &o, const char *nm, const char *const *opt, int n, int &k) {
  if (o.t == Val::STR) {
    for (k = 0; k < n; ++k) {
      if (o.s == opt[k]) return true;
    }
  }
  std::string all;
  for (int j = 0; j < n; ++j) all += std::string(j ? ", \"" : "\"") + opt[j] + "\"";
  return c.fail("`%s` must be one of %s.", nm, all.c_str());
}

// byname() (src/spin.cpp): when every argument given is an object, all of
// one length with names that do not repeat, and two or more are given,
// each later one is put in the order of the first, which must name the
// same units.
bool byname(Ctx &c, std::vector<std::pair<const char *, Dv *>> as) {
  std::vector<std::size_t> g;
  for (std::size_t j = 0; j < as.size(); ++j) {
    if (c.has(as[j].first)) g.push_back(j);
  }
  if (g.size() < 2) return true;
  const Dv &f = *as[g[0]].second;
  for (std::size_t j : g) {
    std::vector<std::string> s = as[j].second->nm;
    if (s.empty() || s.size() != f.n() || as[j].second->n() != f.n()) return true;
    std::sort(s.begin(), s.end());
    if (std::adjacent_find(s.begin(), s.end()) != s.end()) return true;
  }
  for (std::size_t q = 1; q < g.size(); ++q) {
    Dv &d = *as[g[q]].second;
    std::vector<double> v(f.n());
    for (std::size_t i = 0; i < f.n(); ++i) {
      const auto it = std::find(d.nm.begin(), d.nm.end(), f.nm[i]);
      if (it == d.nm.end()) {
        return c.fail("`%s` must name the same units as `%s`; `%s` has no %s.", as[g[q]].first,
                      as[g[0]].first, as[g[q]].first, f.nm[i].c_str());
      }
      v[i] = d.v[sat<std::size_t>(it - d.nm.begin())];
    }
    d.v = v;
    d.nm = f.nm;
  }
  return true;
}

// Fairness: the false positive rates the other two rates imply.
bool impfpr(Ctx &c, Val &out) {
  static const char *const un[] = {"p", "ppv", "fnr"};
  Dv v[3];
  for (int t = 0; t < 3; ++t) readd(c[un[t]], v[t]);
  CK(byname(c, {{un[0], &v[0]}, {un[1], &v[1]}, {un[2], &v[2]}}));
  std::size_t n = 1;
  for (int t = 0; t < 3; ++t) {
    const std::vector<double> keep = v[t].v;
    const std::vector<std::string> nm = v[t].nm;
    CK(num(c, c[un[t]], un[t], v[t]));
    v[t].v = keep;  // in the order byname() put them
    v[t].nm = nm;
    n = std::max(n, v[t].n());
  }
  for (int t = 0; t < 3; ++t) {
    if (v[t].n() != 1 && v[t].n() != n) {
      return c.fail("`p`, `ppv` and `fnr` must have one length (or length 1).");
    }
  }
  std::vector<double> x[3];
  for (int t = 0; t < 3; ++t) {
    x[t].resize(n);
    for (std::size_t i = 0; i < n; ++i) x[t][i] = v[t][v[t].n() == 1 ? 0 : i];
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!(x[0][i] > 0.0 && x[0][i] < 1.0)) return c.fail("`p` must be base rates in (0, 1).");
    if (!(x[1][i] > 0.0 && x[1][i] <= 1.0)) return c.fail("`ppv` must be in (0, 1].");
    if (!(x[2][i] >= 0.0 && x[2][i] < 1.0)) return c.fail("`fnr` must be in [0, 1).");
  }
  std::vector<double> o(n);
  CK(kchk(c, clab_impfpr(x[0].data(), x[1].data(), x[2].data(), sat<int>(n), o.data())));
  for (int t = 0; t < 3; ++t) {
    if (v[t].n() == n && !v[t].nm.empty()) {
      out = Val();
      out.t = Val::OBJ;
      for (std::size_t i = 0; i < n; ++i) put(out, v[t].nm[i].c_str(), vnum(o[i]));
      return true;
    }
  }
  out = unbox(vnums(o));
  return true;
}

// Policing: Kolesar and Blum's square-root law.
bool sqrtlw(Ctx &c, Val &out) {
  static const char *const ms[] = {"euclid", "grid"};
  Dv ar, un, bu;
  CK(num(c, c["area"], "area", ar, 1, 0.0, true));
  CK(num(c, c["units"], "units", un, 1, 0.0, true));
  if (c.has("busy")) {
    CK(num(c, c["busy"], "busy", bu, 1, 0.0));
  } else {
    bu.v.push_back(0.0);
  }
  if (!(bu[0] < 1)) return c.fail("`busy` must be below 1: some units must be free.");
  int mt = 0;
  if (c.has("metric")) CK(pick(c, c["metric"], "metric", ms, 2, mt));
  double d, k;
  CK(kchk(c, clab_sqrtlw(ar[0], un[0], bu[0], mt, &d, &k)));
  double tm = NA;
  if (c.has("speed")) {
    Dv sp;
    CK(num(c, c["speed"], "speed", sp, 1, 0.0, true));
    tm = d / sp[0];
  }
  out = Val();
  out.t = Val::OBJ;
  put(out, "dist", vnum(d));
  put(out, "const", vnum(k));
  put(out, "avail", vnum(un[0] * (1 - bu[0])));
  put(out, "time", vnum(tm));
  return true;
}

// The self-test (src/selftest.cpp): checks run, checks failed, report.
bool selftest(Ctx &, Val &out) {
  std::vector<char> sink(1 << 16);
  int nf = 0;
  const int n = clab_selftest(sink.data(), sat<int>(sink.size()), &nf);
  put(out, "n", vnum(n));
  put(out, "nfail", vnum(nf));
  put(out, "report", vstr(sink.data()));
  return true;
}

// The machine-checked theorems behind each function, from src/bind.cpp
// (cli/thm.inc, made by cli/thm.sh).
struct Thm {
  const char *fn, *mod, *thm;
};
const Thm thms[] = {
#include "thm.inc"
};

bool proof(Ctx &c, Val &out) {
  std::vector<std::string> fs;
  const Val &f = c["fn"];
  if (c.has("fn")) {
    bool ok = f.t == Val::STR || f.t == Val::ARR;
    if (f.t == Val::STR) fs.push_back(f.s);
    for (std::size_t i = 0; ok && i < f.a.size(); ++i) {
      ok = f.a[i].t == Val::STR;
      if (ok) fs.push_back(f.a[i].s);
    }
    if (!ok) return c.fail("`fn` must be function names.");
    std::vector<std::string> miss;
    for (const std::string &s : fs) {
      bool known = false;
      for (const Thm &t : thms) known = known || s == t.fn;
      if (!known && std::find(miss.begin(), miss.end(), s) == miss.end()) miss.push_back(s);
    }
    if (!miss.empty()) {
      std::string m = miss[0];
      for (std::size_t i = 1; i < miss.size(); ++i) m += ", " + miss[i];
      return c.fail("no proof recorded for: %s.", m.c_str());
    }
  }
  Val fn = varr(), th = varr(), fl = varr();
  for (const Thm &t : thms) {
    if (!fs.empty() && std::find(fs.begin(), fs.end(), t.fn) == fs.end()) continue;
    fn.a.push_back(vstr(t.fn));
    th.a.push_back(vstr(std::string("Crimlab.") + t.mod + "." + t.thm));
    fl.a.push_back(vstr(std::string("lean/") + t.mod + ".lean"));
  }
  put(out, "fn", fn);
  put(out, "theorem", th);
  put(out, "file", fl);
  return true;
}

// The families of the R package's other functions, each in its file.
// .ckpath() of R: a path no longer than a file path can be (PATH_MAX on
// Linux).
bool ckpath(Ctx &c, const std::string &p, const char *nm) {
  if (p.size() > 4096) return c.fail("`%s` is longer than a file path can be (4096 bytes).", nm);
  return true;
}

#include "jx.inc"
#include "jsgnl.inc"
#include "jshp.inc"

// .kmw(): the rows repeated by their frequencies w (kmrec(), rptvic()),
// whole numbers from 1, one per row; rep holds the row of each copy.
bool fwts(Ctx &c, std::size_t n, std::vector<std::size_t> &rep) {
  const Val &o = c["w"];
  bool ok = isnum(o) && vlen(o) == n;
  const std::vector<double> w = ok ? dbl(o) : std::vector<double>();
  double s = 0;
  for (std::size_t i = 0; ok && i < n; ++i) {
    ok = std::isfinite(w[i]) && w[i] >= 1 && w[i] == std::floor(w[i]);
    if (ok) s += w[i];
  }
  if (!ok) return c.fail("`w` must be whole numbers from 1, one per row.");
  if (s > 2147483647.0) return c.fail("`w` must add up to at most 2147483647.");
  rep.clear();
  rep.reserve(static_cast<std::size_t>(s));
  for (std::size_t i = 0; i < n; ++i) rep.insert(rep.end(), static_cast<std::size_t>(w[i]), i);
  return true;
}

#include "jfair.inc"
#include "jtrace.inc"
#include "jaor.inc"
#include "jsens.inc"
#include "jhot.inc"
#include "jtrj.inc"
#include "jnet.inc"
#include "jchk.inc"
#include "jsp.inc"
#include "jsp2.inc"
#include "jtox.inc"
#include "jdtr.inc"
#include "jcnc.inc"
#include "jxw.inc"
#include "jlearn.inc"
#include "jlrn.inc"
#include "jcnfprd.inc"
#include "jrcalib.inc"
#include "jrtm.inc"
#include "jcba.inc"
#include "jjdg.inc"
#include "jhwk.inc"
#include "jrat.inc"
#include "jaud.inc"
#include "jmnd.inc"
#include "jpub.inc"
#include "jflw.inc"
#include "jtm.inc"
#include "jdid.inc"
#include "jsvy.inc"
#include "jwcb.inc"
#include "jspx.inc"
#include "jthr.inc"
#include "jsar.inc"
#include "japol.inc"
#include "jskch.inc"
#include "jfp.inc"
#include "jaexp.inc"
#include "jdsc.inc"
#include "jcrimesch.inc"
#include "jdfit.inc"
#include "jibn.inc"
#include "jlnr.inc"
#include "jrpv.inc"
#include "jwdq.inc"
#include "jptwkt.inc"
#include "jsvgmap.inc"
#include "jhlm.inc"
#include "jkrg.inc"
#include "jsep.inc"
#include "jprh.inc"
#include "jlnk.inc"
#include "jspc.inc"
#include "japc.inc"
#include "jhsa.inc"
#include "jigh.inc"
#include "jmtr.inc"
#include "jprim.inc"
#include "jyoy.inc"
#include "jdrf.inc"
#include "jgeo.inc"
#include "jcat.inc"
#include "jshrs.inc"
#include "jtxt.inc"
#include "jprep.inc"
#include "jfrx.inc"
#include "jsvt.inc"
#include "japx.inc"
#include "jenv.inc"
#include "jdwn.inc"
#include "jrdd.inc"
#include "jax2.inc"
#include "jplt.inc"
#include "jspi.inc"
#include "jplt2.inc"
#include "jhw.inc"
#include "jfp2.inc"
#include "jpchk.inc"
#include "jyoyh.inc"
#include "jyoyp.inc"
#include "jvrf.inc"
#include "jovr.inc"
#include "jmap.inc"
#include "jxpl.inc"
#include "jgol.inc"
#include "jxpr.inc"
#include "jrvw.inc"
#include "jsvg.inc"
#include "jval.inc"
#include "jesta.inc"
#include "jestb.inc"
#include "jtrl.inc"
#include "jfat.inc"
#include "jpnl.inc"
#include "jlan.inc"
#include "jsvyr.inc"
#include "jmdl.inc"
#include "jevt.inc"
#include "jplc.inc"
#include "jrsk.inc"
#include "jpq.inc"
#include "jjdg2.inc"
#include "jfra.inc"
#include "jfrb.inc"
#include "jfml.inc"
#include "jotp.inc"
#include "jbnet.inc"
#include "jjoin.inc"
#include "jcnt.inc"
#include "jlcmp.inc"
#include "jcbk.inc"
#include "jrfp.inc"
#include "jlrp.inc"
#include "jweb.inc"
#include "jops.inc"
#include "jrsf.inc"
#include "jwp1.inc"
#include "jw6a.inc"
#include "jw6b.inc"
#include "jpng.inc"


// The table: name, arguments (? for an optional one), entry point.
using Fn = bool (*)(Ctx &, Val &);
struct Ent {
  const char *name, *args;
  Fn f;
};
const Ent ents[] = {
    {"cramerv", "tbl biascor? level?", vr::cramerv},
    {"drfttab", "ref cur alpha? psithr? psiminn? bins? seed?", vr::drfttab},
    {"drftcal", "data n? alpha? seed? psithr? psiminn? bins?", vr::drftcal},
    {"valrules", "data rules", vr::valrules},
    {"rul", "name expr col? sev? msg?", vr::rul},
    {"ruleinset", "col set napass? sev?", vr::ruleinset},
    {"rulebtw", "col lo hi napass? sev?", vr::rulebtw},
    {"rulenull", "col sev?", vr::rulenull},
    {"ruleuniq", "col sev?", vr::ruleuniq},
    {"rulerx", "col pat napass? sev?", vr::rulerx},
    {"ruleincr", "col strict? sev?", vr::ruleincr},
    {"rulemad", "col n? napass? sev?", vr::rulemad},
    {"rulecmpl", "sev?", vr::rulecmpl},
    {"ruledstn", "cols? sev?", vr::ruledstn},
    {"rulecolcnt", "n sev?", vr::rulecolcnt},
    {"ebac", "drinks weight hours? sex? height? r? beta? grams? unit?", vr::ebac},
    {"stddrk", "vol abv std? grams?", vr::stddrk},
    {"hvydrk", "drinks sex f? m?", vr::hvydrk},
    {"lrdg", "drinks sex f? m?", vr::lrdg},
    {"auditc", "x sex?", vr::auditc},
    {"dast10", "x", vr::dast10},
    {"cudit", "x", vr::cudit},
    {"canast", "x", vr::canast},
    {"svypci", "est se n df? method? level? trunc?", vr::svypci},
    {"svyqual", "cv n d? cvlo? cvhi? nmin? dmin?", vr::svyqual},
    {"altz", "wc re ebit eq ta tl sales? model?", vr::altz},
    {"benm", "rec sales cogs ca ppe ta dep sga debt ni cfo cut?", vr::benm},
    {"smlci", "x n? expo? method? level? per?", vr::smlci},
    {"mnarsn", "y d? delta? arm? lim? null? level?", vr::mnarsn},
    {"hjkipw", "y d ps? w? tgt? trim? level?", vr::hjkipw},
    {"aipwx", "y d ps? m1? m0? x? fam? trim? level?", vr::aipwx},
    {"psmtch", "d ps y? k? calip? level?", vr::psmtch},
    {"nbreg", "y x? expo? level? tol? maxit?", vr::nbreg},
    {"strsmp", "strata n alloc? sd? cost? nmin? seed?", vr::strsmp},
    {"clssmp", "cluster nclus m? frac? size? msize? rho? seed?", vr::clssmp},
    {"kalfl", "y model? var? h? level? init?", vr::kalfl},
    {"splfit", "y x type? k? nseg? lambda? newx? level?", vr::splfit},
    {"jdgdsp", "judge d strata? grp? nperm? seed? level? q?", vr::jdgdsp},
    {"rndtst", "y tr block? stat? alt? level? nperm? seed?", vr::rndtst},
    {"ltnsq", "k? y? row? col? trt? greek? graeco? level? seed?", vr::ltnsq},
    {"fct2k", "k gen? y? level?", vr::fct2k},
    {"blndix", "x level?", vr::blndix},
    {"rctanc", "y tr x? fam? level?", vr::rctanc},
    {"pkconc", "t dose weight? sub? route? f? vd? tabs? thalf? tdose? thr? unit?", vr::pkconc},
    {"psydose", "weight? dose? mush? unit?", vr::psydose},
    {"nigtst", "x lo? top?", vr::nigtst},
    {"rsfac", "x by cut?", vr::rsfac},
    {"rndnum", "x by? lim? w? dp? mult?", vr::rndnum},
    {"ssdup", "data same diff?", vr::ssdup},
    {"wdlng", "d id sep? prefix? pos? long? time? keep? codes?", vr::wdlng},
    {"crcar", "d id y time? k? chr? top?", vr::crcar},
    {"ncvrt", "inc pop type? by? year? abroad? cap? level? est? pool? var? fay? cvmax? ci? ygrp? prev? tis?", vr::ncvrt},
    {"ncvpc", "inc pop chr val? type? by? year? abroad? cap? level? pool? var? fay? cvmax? ygrp? est? na?", vr::ncvpc},
    {"ncvdf", "inc pop a b type? by? grp? est? abroad? cap? ygrp? prev? tis? var? chr? val? na?", vr::ncvdf},
    {"ncvgvf", "x n? a? b? c? est? np? rhoy? test? rho? level? ci? year? set? crime? table?", vr::ncvgvf},
    {"ncvst", "inc pop by? type? est? chr? val? pool? abroad? cap? level? cvmax? nmin? ci? ygrp? cov? rsp? rrmin? rbmax? test? var?", vr::ncvst},
    {"gbtrj", "d id y time? k? deg? model? lo? hi? starts? maxit? tol?", vr::gbtrj},
    {"goprob", "fit at ref? x? level? nsim? seed?", vr::goprob},
    {"acatlg", "data y x par? lev? level? maxit?", vr::acatlg},
    {"lmspd", "y x w int?", vr::lmspd},
    {"bayord", "data y x par? fam? lev? psd? chains? iter? warm? seed? level? keep?", vr::bayord},
    {"vodtst", "day night? ref? shift? level?", vodtst},
    {"orrisk", "or rate share", orrisk},
    {"outtst", "q t w?", outtst},
    {"dspbm", "pop contact force ref?", dspbm},
    {"dyadrt", "count pop", dyadrt},
    {"gtmp", "p q? hom? theta? rel? f? w?", gtmp},
    {"cllr", "same diff", cllr},
    {"lrpost", "lr prior", lrpost},
    {"mixlr", "p np xp nd xd", mixlr},
    {"dbsrch", "mp n pop? prior? delta?", dbsrch},
    {"cllrmin", "same diff", cllrmin},
    {"lrcal", "same diff", lrcal},
    {"tipplt", "same diff", tipplt},
    {"ncvplt", "x y? type?", sv::ncvplt},
    {"eceplt", "same diff lo?", eceplt},
    {"kinidx", "g1 g2 freq rel? theta?", kinidx},
    {"patidx", "child father freq mother? theta? mu? mum? steps?", patidx},
    {"clrsmp", "clra reca clrb recb", clrsmp},
    {"expbnd", "y m gamma ref?", expbnd},
    {"misrd", "r1 r0 prev se sp", misrd},
    {"rtmhs", "x1 x2 cut w?", rtmhs},
    {"incap", "lam q s share?", incap},
    {"incapr", "lam t0 s r?", incapr},
    {"sellab", "y rel rule w? per?", sellab},
    {"losbnd", "done open", losbnd},
    {"sntbnd", "y z treat? w?", sntbnd},
    {"hzdsel", "s h l surh surl", hzdsel},
    {"impfpr", "p ppv fnr", impfpr},
    {"sqrtlw", "area units busy? metric? speed?", sqrtlw},
    {"fair", "score y grp cut? base? conf? nboot? seed?", fair},
    {"fairdf", "pred grp? y? base? conf? nboot? seed?", fairdf},
    {"tmpaud", "pred grp? period? city? base?", tmpaud},
    {"lipaud", "h d? pairs? lip?", lipaud},
    {"nsbnd", "pobs a b", nsbnd},
    {"rnkres", "est hw", rnkres},
    {"nordet", "x off radius p? draw? seed?", nordet},
    {"fairsim", "n? groups? props? nareas? base? bias? seed?", fairsim},
    {"oaxbd", "y x grp ref? conf?", oaxbd},
    {"tlvc", "x item", tlvc},
    {"tlvlr", "xa xb na nb bg", tlvlr},
    {"aorwt", "from to bw? nb? origin? off? tt? toff? lo? hi? each?", aorwt},
    {"bdig", "x nd? dp? sgn?", bdig},
    {"bnft", "dig nd? nsim? seed?", bnft},
    {"skp", "x s2 alpha? nsim? seed?", skp},
    {"rptc", "unit year rep y0 y1 minrep?", rptc},
    {"rswp", "d gam? alpha?", rswp},
    {"rshl", "d gam?", rshl},
    {"lwss", "x y f? iter? delta?", lwss},
    {"chmb", "a b wopt wval coarse?", chmb},
    {"gstr", "cnt ex? rad? nsim? seed?", gstr},
    {"sptst", "a b nboot? seed? alpha? scale?", sptst},
    {"tfrp", "par deffect? tdist? ymax? nsim? seed? hl? nq?", tfrp},
    {"zgll", "y x z? par prob off?", zgll},
    {"zgem", "y x z? par prob off? maxit? tol?", zgem},
    {"mvtll", "y x beta sig prob", mvtll},
    {"mvtem", "y x beta sig prob maxit? tol?", mvtem},
    {"ntdeg", "from to w? nodes? dir?", ntdeg},
    {"ntbtw", "from to nodes? dir? norm?", ntbtw},
    {"ntcls", "from to nodes? dir?", ntcls},
    {"ntevc", "from to w? nodes? tol? maxit?", ntevc},
    {"ntcore", "from to nodes?", ntcore},
    {"ntcmp", "from to nodes? dir?", ntcmp},
    {"ntlvn", "from to w? nodes? res? seed?", ntlvn},
    {"ntmod", "from to memb w? nodes? res?", ntmod},
    {"ntbrk", "from to grp nodes? dir?", ntbrk},
    {"ntchg", "from to w? nodes? tol? maxit?", ntchg},
    {"coofg", "inc off", coofg},
    {"relchk", "x value type? group? ref? event? digits? tol?", relchk},
    {"catchk", "x ref? nmin?", catchk},
    {"hvdist", "from to r?", hvdist},
    {"eqproj", "x y? lon0? lat0? r?", eqproj},
    {"eqinv", "x y? lon0 lat0 r?", eqinv},
    {"cgstat", "x y? w? k? lonlat?", cgstat},
    {"cgmedn", "x y? lonlat?", cgmedn},
    {"webpt", "x y? w? start? tol? maxit? lonlat?", webpt},
    {"sdell", "x y? w? k? c? lonlat?", sdell},
    {"cvhull", "x y? lonlat?", cvhull},
    {"nnidx", "x y? win kmax? nsim? seed? dist? metric?", nnidx},
    {"ripk", "x y? win r corr? metric?", ripk},
    {"ripenv", "x y? win r corr? nsim? seed?", ripenv},
    {"fzmode", "x y? r count? metric? lonlat?", fzmode},
    {"kmpart", "x y? k init? cell? upd? maxit? seed? count? lonlat?", kmpart},
    {"nnhclu", "x y? area? fixd? p? minpts? minhi? maxord? k? c? count? lonlat?", nnhclu},
    {"stacel", "x y? win nx? ny? r top? minpts? k? c? count?", stacel},
    {"mantst", "x y? t cs? ct? nsim? seed? metric? lonlat?", mantst},
    {"stmavg", "x y? t span? lonlat?", stmavg},
    {"jtdecay", "d type par tab?", jtdecay},
    {"jtsurf", "x y? win nx ny type par tab? metric? mode?", jtsurf},
    {"jtcal", "d t h w? kern? refl?", jtcal},
    {"jtacc", "prob win base", jtacc},
    {"bjtc", "pj od dest", bjtc},
    {"spwt", "x? y? type? k? d? nb? idw? style? metric? lonlat?", spwt},
    {"gearc", "x w nsim? seed?", gearc},
    {"gorg", "x w nsim? seed?", gorg},
    {"lmorn", "x w nsim? seed?", lmorn},
    {"locgi", "x w star?", locgi},
    {"dirmn", "x? y? origin? w? angle? lonlat?", dirmn},
    {"hdbang", "x y? v w? nn? ang? ntrip? iter? lonlat?", hdbang},
    {"crwalk", "x y? h? nsim? seed? lonlat?", crwalk},
    {"rnnhcl", "x y? base bw? h p? minpts? k? c? lonlat?", rnnhcl},
    {"txcal", "conc resp w? unk? k?", txcal},
    {"lodimp", "x lod mthd?", lodimp},
    {"pmrrat", "cen per cut?", pmrrat},
    {"etohlr", "eth prop? but? etg? thr?", etohlr},
    {"mtxrel", "base dil days? stage? dmax? dcap? smax? scap?", mtxrel},
    {"detrsp", "x ben sanc p", detrsp},
    {"dtrid", "p s c y? log? rho?", dtrid},
    {"inspg", "a x steps? dt?", inspg},
    {"insphs", "temp? cost? steps? rate? x0? model? rew? noise? size? seed? pay?", insphs},
    {"colarr", "a e bg", colarr},
    {"crsev", "x off w unit? time? pop? per? base? sent?", crsev},
    {"zcomp", "x unit cat w?", zcomp},
    {"cconc", "x w? by? fracs? pop? nsim? seed?", cconc},
    {"hilltl", "x xmin? discrete? approx? mintl?", hilltl},
    {"crcap", "x kappa? int?", crcap},
    {"dkfig", "v? r? amax? bmax? thr? va? ra? rb? lam? k?", dkfig},
    {"bndxw", "from to x unit w?", bndxw},
    {"synexp", "y x ax pop", synexp},
    {"clrilr", "x type? ps?", clrilr},
    {"preslr", "x m1 s1 m2 s2", preslr},
    {"tpdmc", "pres? decay? mum? states? start? steps? seed?", tpdmc},
    {"tpbhm", "y x grp? pm? psd? level?", tpbhm},
    {"dirsim", "n alpha total? seed?", dirsim},
    {"enpath", "x y fam? alpha? lambda? nlam? lmr? fold? tol? maxit? scr? w?", enpath},
    {"lgtreg", "x y tol? maxit? w?", lgtreg},
    {"rfor", "x y newx? ntree? mtry? minnode? frac? repl? hon? imb? seed? w? keep?", rfor},
    {"cartr", "x y w? prior? loss? crit? minsplit? minbkt? maxdepth? cp? maxcat? fold? rule? newx? seed? sur?", cartr},
    {"rfcls", "x y w? nbag? repl? ntree? mtry? minnode? maxcat? imp? keep? newx? seed?", rfcls},
    {"sgbst", "x y fam? alpha? w? ntree? shr? nsplit? bag? minnode? fold? newx? seed?", sgbst},
    {"svmfit", "x y cost? gamma? cw? w? eps? maxit? newx?", svmfit},
    {"mlpfit", "x y size? fam? decay? w? wts? rang? maxit? abstol? reltol? newx? seed? finish?", mlpfit},
    {"bartfx", "x y fam? w? ntree? ndpost? nskip? base? power? k? nu? q? sigest? numcut? level? newx? seed? moves?", bartfx},
    {"crchyp", "x y home?", crchyp},
    {"hitscr", "s home", hitscr},
    {"rtmfit", "y lay cell? rad? kind? level?", rtmfit},
    {"agemix", "curves? shares? ages? panel? nperm? seed?", agemix},
    {"cumrsk", "age ev pop atrisk? dth? level?", cumrsk},
    {"jpipe", "num den win? lag? grp?", jpipe},
    {"smdbal", "x d w? ps? thr?", smdbal},
    {"evlx", "est lo? hi? type? rare? sd? true?", evlx},
    {"jdgiv", "z? d y w? dsh? deff?", jdgiv},
    {"mmshr", "sent min grp?", mmshr},
    {"hwkres", "times hor? par? kernel? base? per?", hwkres},
    {"hwksim", "par hor kernel? base? per? win? sigma? seed? nmax?", hwksim},
    {"stpcp", "y x? minseg? nperm? seed?", stpcp},
    {"cntreg", "y grp? adj? expo? clus? ref? gee? cadj? level?", cntreg},
    {"pexcs", "x n grp? pstar? lim? site?", rs::pexcs},
    {"slwin", "pos from to win? step? w? meth? spf? k? kper? cv? stat?", rs::slwin},
    {"cgba", "trt cmp yrs level?", rs::cgba},
    {"shfpr", "xb nb xa na level?", rs::shfpr},
    {"safbc", "ben cost i? y? red? proj?", rs::safbc},
    {"spfprd", "nspf cmf? cal? obs? k? proj?", rs::spfprd},
    {"curepl", "y mu x? z? adj?", rs::curepl},
    {"ttcpet", "gap? vf? vl? dt? thr? tout? tin?", rs::ttcpet},
    {"gpdmle", "x u? type? rp? level?", rs::gpdmle},
    {"zicnt", "y x? z? expo? dist? type? level? maxit?", rs::zicnt},
    {"cmpreg", "y x? z? expo? level? maxit?", rs::cmpreg},
    {"nbmix", "y x? k? expo? nstart? seed? level? maxit?", rs::nbmix},
    {"nstlgt", "y x? nest ref? common? level? maxit?", rs::nstlgt},
    {"mxlgt", "y x rand dist? ref? ndraw? level? maxit?", rs::mxlgt},
    {"grprr", "x n? grp? ref? type? per? level?", grprr},
    {"dastd", "x n strat grp? std ref? per? level?", dastd},
    {"sirex", "x n strat grp rates? level?", sirex},
    {"ctabx", "row col? w? agg? correct? exact? level?", ctabx},
    {"calaud", "area risk? outcome? group? population? nperm? seed?", calaud},
    {"scrdsp", "score group? ref? conf?", scrdsp},
    {"jmono", "judge d y? grp? w? lo? hi? minn? adj? alpha?", jmono},
    {"mndla", "days id? by? w? thr? hours? miss? alert? amin? elig? excl? level?", mndla},
    {"yoypx", "x prd by? lag? units? minbase? level? rnd? kind? adj? alpha?", yoypx},
    {"lostay", "days w? breaks? thr? flag? level?", lostay},
    {"dktflw", "recv? disp? pend? prd? win? level? span? mtime? shares? floors? mix? scores?", dktflw},
    {"stkflw", "people? days? adp? alos? t? prd? from? to? expo? per? base? rel? early?", stkflw},
    {"bklog", "arrive dispose horizon? target?", bklog},
    {"trnmat", "state id time?", trnmat},
    {"lftab", "breaks events? cens? level? ci? q?", lftab},
    {"bandx", "x cnts? rule? cap? fac? floor? clsup? intsca? drop?", bandx},
    {"pbbnd", "x rnd? kind? suplim? supmar? prev? pop? prepop? per?", pbbnd},
    {"hwkfit", "times hor kernel? base? per? start? res? seed? maxit?", hwkfit},
    {"trndrr", "y x? expo? seas? alt? level?", trndrr},
    {"cusrv", "y expd? start? k? h? trans? reset?", cusrv},
    {"xcser", "x y lagmax? dif? level?", xcser},
    {"kmrec", "time event? grp? unit? end? level? w?", kmrec},
    {"hypq", "lam pref mu? queue? tt?", hypq},
    {"sdbsim", "n steps mode? a0? omega? eta? gam? theta? dt? b? rho? dx? dif? eps? z? sup? seed?", sdbsim},
    {"sdbthr", "a0 omega eps dif gam eta z? k?", sdbthr},
    {"etasf", "times hor mag? m0? start? maxit?", etasf},
    {"mvhwk", "times type hor beta? start? maxit?", mvhwk},
    {"sthwk", "times x y hor win? par? at? start? maxit?", sthwk},
    {"didfe", "y unit time trt adj? clus? w? fe? fam? expo? loo? bacon? mtch? exact? calip? level?", didfe},
    {"evtst", "y unit time first leads? lags? ref? bin? adj? clus? w? ma? norm? mbar? target? draws? seed? level?", evtst},
    {"stgdid", "y unit time first? trt? mthd? ctrl? adj? est? clus? reps? seed? level?", stgdid},
    {"synthc", "y unit time first plac? x? v?", synthc},
    {"sdidx", "y unit time first reps? seed? level?", sdidx},
    {"cbatt", "y d x? est? tgt? ps? k? calip? nsub? reps? seed? level? norm? se? w? repl? calsc?", cbatt},
    {"svymx", "y w? strata? psu? fpc? stat? den? by? ref? level? lonely?", svymx},
    {"wcbx", "y unit time trt? adj? clus? mthd? reps? wtype? ties? stat? ntrt? adopt? eff? alpha? power? seed? level?", wcbx},
    {"wystep", "obs null", wystep},
    {"dmlx", "y d x? model? fold? z? s? t? score? lrn? lrnd? alpha? nlam? nfin? tol? scr? hon? ntree? mtry? trim? clu? pred? stk? nstk? disc? seed? arm?", dmlx},
    {"suplrn", "x y fam? lrns? nfold? fold? disc? newx? alpha? nlam? nfin? ntree? mtry? seed? w?", suplrn},
    {"ulcate", "y d x fold lrn? lrnd? lrnt? clip? alpha? nlam? nfin? tol? scr? hon? ntree? mtry? pred? stk? nstk? disc? seed? oof?", ulcate},
    {"knxnr", "x y? t ds dt nsim? seed? lonlat?", knxnr},
    {"kdsurf", "x y? w? h? win? nx? ny? edge? at? cover?", kdsurf},
    {"dbscn", "x y? eps minpts? border? lonlat?", dbscn},
    {"hsper", "x y? prd cell top? org? lonlat?", hsper},
    {"ebshr", "y v? w? b?", ebshr},
    {"kscan", "x y? t r tw minc? top? nsim? seed? lonlat?", kscan},
    {"gmoran", "x w nsim? seed?", gmoran},
    {"bvmor", "x y w nsim? seed?", bvmor},
    {"sarml", "y x w model? durbin? method? int?", sarml},
    {"spill", "fit? w? rho? b? th?", spill},
    {"crossk", "x y? marks i j win r sigma? nsim? seed?", crossk},
    {"qdrtst", "x y? win nx ny?", qdrtst},
    {"morsta", "counts crit?", morsta},
    {"dissix", "x delta? w?", dissix},
    {"pinpl", "x y? poly pop?", pinpl},
    {"arwt", "x from to area? id? top?", arwt},
    {"bufas", "x y? site comp r buf? lonlat?", bufas},
    {"thrtst", "stops srch hits grp area? off? ref? level? maxit? rank? fit? chains? iter? seed?", thrtst},
    {"ltrlrng", "x W model? m? navsd?", ltrlrng},
    {"swpwdth", "x p?", swpwdth},
    {"srchpod", "coverage? model? m? W? effort? area?", srchpod},
    {"pswppod", "W S model? m? navsd? npts? ntrk?", pswppod},
    {"srchscs", "poc pod", srchscs},
    {"datumpmap", "xedg yedg datum? center? sigma? end? nodes? wts?", datumpmap},
    {"optcrcsrch", "sigma W effort", optcrcsrch},
    {"opteffort", "poc area? W effort tol?", opteffort},
    {"optsqr", "effort model? m? E?", optsqr},
    {"srchfig", "fig? num?", srchfig},
    {"pgsig", "x stab? set?", pgsig},
    {"briggs", "x u diam exitvel stktmp ambtmp stab? dthdz? g?", briggs},
    {"gplume", "q u h rcpt stab? set? mixh? nimg?", gplume},
    {"gspuff", "mass u h rcpt t stab? set? mixh? nimg?", gspuff},
    {"advdif2d", "c0 u v kx ky dx dy dt nsteps source? maxwork?", advdif2d},
    {"lagrprt", "n x0 y0 u v kx ky dt nsteps seed? grid? maxwork?", lagrprt},
    {"plmfld", "q u h x y z? stab? set? mixh? nimg?", plmfld},
    {"crfpm25", "expo y? refconc?", crfpm25},
    {"crfno2", "expo y? refconc? betaper10?", crfno2},
    {"attrfrac", "rr expoprev rrlo? rrup?", attrfrac},
    {"mortdisp", "expdel pop brate betaperunit rare? hirate?", mortdisp},
    {"polbrdn", "expomean expoprev brate pop poll? y? refconc? rare? hirate?", polbrdn},
    {"polbrdarea", "areatab areacol? expcol? popcol? basratecol? poll? y? rare? hirate?", polbrdarea},
    {"expconcidx", "data expo income", expconcidx},
    {"onlsmry", "x?", onlsmry},
    {"smryupd", "acc x", smryupd},
    {"smrymrg", "a b", smrymrg},
    {"smrystat", "acc", smrystat},
    {"rsvidx", "n k seed?", rsvidx},
    {"rsvsmp", "x k seed?", rsvsmp},
    {"dstnskch", "x p? regstr?", dstnskch},
    {"dstncnt", "regstr", dstncnt},
    {"skchmrg", "a b", skchmrg},
    {"co2int", "loc?", co2int},
    {"co2inttab", "", co2inttab},
    {"dtctloc", "envloc? codloc? tz? locale?", dtctloc},
    {"raplok", "rapldir?", raplok},
    {"fpeqv", "co2eg", fpeqv},
    {"exprspplr", "data y expo confs nboot? rstate?", exprspplr},
    {"inlhist", "x bins?", inlhist},
    {"freqtbl", "data col? maxlvl? sort?", freqtbl},
    {"cortbl", "data mthd? minprs?", cortbl},
    {"topcors", "data n? mthd? minabs?", topcors},
    {"drpempty", "data which? quiet?", drpempty},
    {"drpconst", "data naasval? quiet?", drpconst},
    {"clncolnms", "data case? sep? quiet?", clncolnms},
    {"mahaoutl", "data alpha? robust?", mahaoutl},
    {"missruns", "data minrun?", missruns},
    {"missgrid", "data height? width?", missgrid},
    {"mcartst", "data maxit? tol?", mcartst},
    {"misspat", "data maxpat?", misspat},
    {"duprows", "data cols? quiet?", duprows},
    {"misssmry", "data", misssmry},
    {"profcols", "data qnts?", profcols},
    {"dstntst", "data grp est lower upper qual? conflvl? pooled?", dstntst},
    {"dstfit", "x fams? nboot? conflvl? seed? k?", dstfit},
    {"ibench", "y off x? minn? fdr? dr? local?", ibench},
    {"lnroc", "tp pick conf proc? size? far? nboot? seed? level? prev?", lnroc},
    {"lnsize", "choice k? susp? level?", lnsize},
    {"rptvic", "id t? pop? brk? w?", rptvic},
    {"wdqx", "a b c", wdqx},
    {"ptwkt", "lon lat", ptwktj},
    {"svgmap", "lon lat title? radius?", svgmapj},
    {"hlmfit", "y x grp reml? xn?", hlmfitj},
    {"crimesch", "d", crimeschj},
    {"bayout", "x freq? b? w? acty? alpha? at?", bayout},
    {"bufexp", "x y? src r w? lonlat?", bufexp},
    {"kerexp", "x y? src h w? kern?", kerexp},
    {"lerprc", "w rho tau?", lerprc},
    {"bym2sc", "w tau? phi? tol?", bym2sc},
    {"ecolrg", "y e x? family? z? tol? maxit?", ecolrg},
    {"spbias", "d b ub?", spbias},
    {"spsir", "i0 w? pop? beta? gamma? kappa? tmax? dt?", spsir},
    {"sfrail", "time event x? reg w tau? tol?", sfrail},
    {"sfcure", "time event x? reg w tau? tol?", sfcure},
    {"evfilt", "v w x? method? cand? tol? maxv?", evfilt},
    {"vgemp", "x y? v nbins? cutoff?", vgemp},
    {"vgfit", "x y? v model?", vgfit},
    {"okrge", "x y? v at vgm?", okrge},
    {"bkrig", "x y? v blocks nq? nugget? sill? range?", bkrig},
    {"krigcv", "x y? v nugget? sill? range?", krigcv},
    {"trsurf", "x y? v order?", trsurf},
    {"sglmx", "v z? x y?", sglmx},
    {"smixm", "v z? x y?", smixm},
    {"spobj", "data coords? crs?", spobj},
    {"spxy", "x", spxy},
    {"crsof", "x", crsof},
    {"lfspec", "x", lfspec},
    {"spsamp", "x size dens? seed?", spsamp},
    {"prohs", "x y? t at win cell bw? tw? tunit? top? ahead?", prohs},
    {"lnkpr", "x y? t series mo?", lnkpr},
    {"spcure", "time event x? dist? level? maxit?", spcure},
    {"apcie", "y expo level? maxit?", apcie},
    {"hsacc", "pred obs area? top? prev? ties?", hsacc},
    {"sctidy", "x", sctidy},
    {"qltyrcd", "x suppr? caution?", qltyrcd},
    {"limfrom", "est se? cv? moe? moelev? conflvl?", limfrom},
    {"indgap", "data grp est lower upper ref? qual? conflvl? pooled?", indgap},
    {"genexpo", "parent gparent partial?", genexpo},
    {"exptrnd", "cases n dose? conflvl?", exptrnd},
    {"trccmpl", "", trccmpl},
    {"trcprog", "done? yearend? total? start? conflvl?", trcprog},
    {"mhcont", "data grp ind est lower upper hope? belong? meaning? purp? qual? conflvl?", mhcont},
    {"cwbscr", "incpercap highsch20p uni25p notcro nomajrep partic empl bounds?", cwbscr},
    {"connassoc", "data place x y xlo? xup? ylo? yup? reps? seed? conflvl?", connassoc},
    {"healchg", "data grp ind prd est lower upper from to well? qual? conflvl? distress?", healchg},
    {"commidx", "data grp ind est lower upper w? qual? conflvl?", commidx},
    {"frmaud", "x", frmaud},
    {"scests", "x", scests},
    {"ordcmp", "data grp cat est lower upper lvls ref qual? conflvl? pooled?", ordcmp},
    {"stdprev", "est lower upper std grp? qual? conflvl? scale?", stdprev},
    {"welprof", "data grp ind est lower upper well distress domain? qual?", welprof},
    {"holbal", "data grp domain est lower upper w? qual? reps? seed? conflvl?", holbal},
    {"dualcont", "x well distress conflvl?", dualcont},
    {"cnsprof", "x", cnsprof},
    {"profshr", "x num den? smpfrac? deff? conflvl? roubase?", profshr},
    {"cnsstd", "x grp? geo? ages? resid?", cnsstd},
    {"cnscwb", "x dwell? groups? bounds? resid? minpop?", cnscwb},
    {"trcind", "", trcind},
    {"trchlthgap", "health? lifeexp? infmort? suiide? ref? agetot?", trchlthgap},
    {"polex", "seed?", polex},
    {"votagr", "x", votagr},
    {"amscal", "Z", amscal},
    {"bbscal", "X ndim? minscale?", bbscal},
    {"optcls", "votes ndim? maxit? nstart? seed?", optcls},
    {"dblctr", "D", dblctr},
    {"cmdsf", "D ndim?", cmdsf},
    {"smacf", "D ndim? maxit? tol? w? init? cons? nstart? p? seed? smooth? eps0? upd? relax?", smacf},
    {"nmdsf", "D ndim? maxit? tol?", nmdsf},
    {"mdsfit", "ev", mdsfit},
    {"unfstr", "xr xs D w?", unfstr},
    {"mlsmu", "D ndim? maxit? tol? nstart?", mlsmu},
    {"smunf", "D ndim? maxit? tol? type? pen? xs? cond?", smunf},
    {"ipsrec", "xr xs?", ipsrec},
    {"nomutl", "x zy zn beta? w?", nomutl},
    {"nompr", "x zy zn beta? w?", nompr},
    {"nomll", "votes x zy zn beta? w?", nomll},
    {"procrs", "X target", procrs},
    {"irtlik", "votes x alpha beta", irtlik},
    {"irtpst", "chain std?", irtpst},
    {"ordocl", "Y ndim? maxit?", ordocl},
    {"anchv", "y V ncat?", anchv},
    {"indscl", "D ndim? maxit? tol?", indscl},
    {"nrmvec", "x y", nrmvec},
    {"cutlns", "normals cuts xlim?", cutlns},
    {"dwnom", "votes ndim? maxit?", dwnom},
    {"nombt", "votes x normals cuts nboot? seed?", nombt},
    {"irtem", "votes ndim? maxit? tol? xprior? bprior? start? conv?", irtem},
    {"scboot", "Z method? nboot? seed? align?", scboot},
    {"wrdfsh", "dtm maxit? tol?", wrdfsh},
    {"bamscl", "Z nsamp? burn? polarity? seed?", bamscl},
    {"bmdsf", "D ndim? nsamp? burn? sigma? seed?", bmdsf},
    {"bunfld", "D ndim? nsamp? burn? seed?", bunfld},
    {"cjrirt", "votes ndim? nsamp? burn? bvar? start? seed? chains?", cjrirt},
    {"anomin", "votes ndim? nsamp? burn? seed? thin? lop? minvotes? polarity? fixalpha?", anomin},
    {"ordirt", "Y ndim? nsamp? burn? seed? lprec?", ordirt},
    {"dynirt", "votes period nsamp? burn? seed? thin? tau2? c0? d0? e0? E0? a0? A0? b0? B0? anchor?", dynirt},
    {"arimfc", "y h?", arimfc},
    {"sarfc", "y h? order? seasonal?", sarfc},
    {"catcor", "units", catcor},
    {"ousim", "y npath? days? dt? seed?", ousim},
    {"fpdens", "y ngrid? nstep?", fpdens},
    {"lvfit", "y year?", lvfit},
    {"spcorr", "x y? v breaks? nb? stat? wt? dmin? cum? nsim? seed? level?", spcorr},
    {"kdsurf2", "x y? x2 y2? w? w2? h? win? nx? ny? op? rel? edge?", kdsurf2},
    {"lnnidx", "x y? sx? sy? sid? len? dist?", lnnidx},
    {"grvty", "o d cost? par? fun? imp? cons? lam? tau? tol? maxit?", grvty},
    {"clgt", "y x case level? tol? maxit? xn?", clgt},
    {"grfsim", "x y? v ax ay model nugget psill range krig? mean? nsim? seed?", grfsim},
    {"mgwreg", "y x u v bw? nmin? tol? maxit? nm?", mgwreg},
    {"plncar", "y x? e? w nsamp? burn? thin? seed? a0? b0? level? nm?", plncar},
    {"udscl", "D w? nstart? seed? exact?", udscl},
    {"asymds", "P model? ndim? maxit? tol?", asymds},
    {"shpfit", "z p? weight? rotate? wmin? init? maxit? tol?", shpfit},
    {"losord", "R expo? rev?", losord},
    {"srf3d", "x y z z2? theta? phi? shade? ltheta? lphi? expand? levels? nlev? floor? px? py? zlim? grid? box?", srf3d},
    {"smxsrf", "X D k? j? eps? p? xlim? ylim? ngrid? full? root?", smxsrf},
    {"smxcrv", "eps? gamma? n? lim?", smxcrv},
    {"shpsrf", "z p? rot? w? xlim? ylim? ngrid? x0?", shpsrf},
    {"smxcmp", "D w? ndim? p? nstart? methods? smooth? maxit? seed? upd? relax? btol? init? lambda? omega? ntun?", smxcmp},
    {"smxsim", "n? ndim? p? err? nstart? nrep? methods? smooth? maxit? seed? upd? relax? btol? init? lambda? omega? ntun?", smxsim},
    {"smxtnl", "D w? X? ndim? p? init? lambda? omega? ntun? maxit? seed? relax? tmax? npole?", smxtnl},
    {"smxtun", "D w? X p? lambda? omega? maxit? seed? relax? tmax? npole?", smxtun},
    {"smxtau", "D w? p? X Xs Y? lambda? omega?", smxtau},
    {"smxloc", "D w? ndim? p? nstart? maxit? seed? tol? anchor?", smxloc},
    {"smxlsm", "n? ndim? err? p? nstart? maxit? seed? tol?", smxlsm},
    {"smxgrv", "N", smxgrv},
    {"losgeo", "V C pair? expo?", losgeo},
    {"lossim", "nind? nobj? ndim? expo? shift? stretch? seed?", lossim},
    {"losjnt", "R C? X? vote? grp? ndim? expo? rev?", losjnt},
    {"shpnr", "z lim? step? tol? maxit? nstart? rad? seed?", shpnr},
    {"shpsim", "n? err? angle? nrep? tol? maxit? seed?", shpsim},
    {"mdsbt", "V diss? method? ndim? nboot? level? seed? maxit? tol?", mdsbt},
    {"gproc", "X maxit? tol? scale?", gproc},
    {"corran", "tbl", corran},
    {"webip", "X D mass? maxit? tol?", webip},
    {"vecunf", "P ndim? ctr? xs? unit? maxit? tol?", vecunf},
    {"addcst", "D type? ndim? c0? maxit? tol?", addcst},
    {"ldafit", "x y type? prior? newx? mdl?", ldafit},
    {"knnfit", "x y task? k? scale? newx? mdl?", knnfit},
    {"nbfit", "x ncat? y laplace? prior? newx? mdl?", nbfit},
    {"qrfor", "x y newx? tau? ntree? seed? mtry? minnode? frac? repl? hon? imb? w? mdl?", qrfor},
    {"gamfit", "x y fam? nseg? lambda? w? newx? mdl?", gamfit},
    {"rsfor", "time event x ntree? mtry? minnode? nsplit? imp? nm? newx? seed?", rsfor},
    {"xgbst", "x y fam? ntree? eta? depth? lambda? alpha? gamma? minchild? subsample? colsample? lev? nm? newx? seed?", xgbst},
    {"dnnfit", "x y size? fam? act? decay? w? wts? rang? maxit? reltol? lev? nm? newx? seed?", dnnfit},
    {"svmkr", "x y kernel? cost? gamma? coef0? degree? eps? maxit? lev? nm? newx?", svmkr},
    {"mtrbnd", "y z ylo? yhi? assume? w?", mtrbnd},
    {"yoywr", "x file format? digits? na? meta? comment? pretty? align?", yoywr},
    {"yoymd", "x file? digits? align? meta?", yoymd},
    {"yoyjs", "x file? digits? pretty? meta? lag?", yoyjs},
    {"yoytsv", "x file? digits? na? meta? comment?", yoytsv},
    {"yoycsv", "x file? digits? na? meta? comment?", yoycsv},
    {"yoysmry", "x lag?", yoysmry},
    {"yoylbl", "x labels", yoylbl},
    {"fylbl", "endyear sep? short?", fylbl},
    {"drfthomog", "x y seed?", drfthomog},
    {"drftchisq", "obs expd", drftchisq},
    {"drftpsi", "x y bins? eps?", drftpsi},
    {"drftks", "x y", drftks},
    {"rgnmapalt", "map unit reg route known?", rgnmapalt},
    {"rgnmapcmp", "pub obs unit cols?", rgnmapcmp},
    {"rgnmapintg", "map unit reg regs?", rgnmapintg},
    {"xfrvrf", "imported soucnts codebook? tol? strict?", xfrvrf},
    {"vrfmrg", "x pub tol? strict?", vrfmrg},
    {"vrfrcd", "orig recd decl", vrfrcd},
    {"grdbin", "x col", grdbin},
    {"declbld", "x vlabs?", declbld},
    {"grdlvls", "x lvls ref?", grdlvls},
    {"relbl", "x map keep?", relbl},
    {"grdrcd", "x map keep?", grdrcd},
    {"deccodes", "x vlabs keepna?", deccodes},
    {"shrs", "x count? by? total? conflvl?", shrs},
    {"wrtxtfb", "text path", wrtxtfb},
    {"asciifb", "x force?", asciifb},
    {"toascii", "x", jtoasc},
    {"cunif", "n seed", cunif},
    {"cgamcdf", "shape x", cgamcdf},
    {"cipw", "treat ps trimlo? trimhi?", cipw},
    {"cbootmean", "x B? seed?", cbootmean},
    {"ccovm", "x", ccovm},
    {"cmidrk", "x", cmidrk},
    {"cspr", "x y", cspr},
    {"cwtd", "x w", cwtd},
    {"cwinsmean", "x trim?", cwinsmean},
    {"ctrmmean", "x trim?", ctrmmean},
    {"ctkyfnc", "x k?", ctkyfnc},
    {"ciqr", "x", ciqr},
    {"cmad", "x const?", cmad},
    {"cmed", "x", cmed},
    {"cqnt", "x probs?", cqnt},
    {"cmom", "x", cmom},
    {"cnormlpdf", "x mean? sd?", cnormlpdf},
    {"cnormpdf", "x mean? sd?", cnormpdf},
    {"cdistm", "a b", cdistm},
    {"csdev", "x ddof?", csdev},
    {"ccorr", "x y", ccorr},
    {"cvari", "x", cvari},
    {"cmn", "x", cmn},
    {"clprep", "data? preset?", clprep},
    {"pedlr", "ped geno freq alt? mut? rate? range?", pedlr},
    {"gmixlr", "peaks freq ref? hp? nc hd? at? pc? lambda? theta? stut? deg? par?", gmixlr},
    {"cmpsc", "a b len? npeaks? tx? full?", cmpsc},
    {"ppmlfe", "data y x fe expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd?", ax::ppmlfe},
    {"ivfe", "data y endo? inst? x? fe clus? se? ssc? time? lag? nboot? seed? level? tol? twc? psd?", ax::ivfe},
    {"ppmlcf", "data y endo inst x? fe expo? clus? how? se? ssc? nboot? seed? level? tol? maxit? family?", ax::ppmlcf},
    {"windiv", "dir width? start? area? base? sect? edges? by? avg? share? spd?", ax::windiv},
    {"invsn", "tlow tup sign? brk? by? rule?", ax::invsn},
    {"dwnexp", "sx sy sper? sdir rx ry rid? rule? half? rad? from? lonlat? wrap? dwt?", dwnexp},
    {"tailwd", "dir spd course? by? agg?", tailwd},
    {"idwint", "mx my mv tx ty p? k? rad? lonlat? zone?", idwint},
    {"gtwreg", "y x u v t? h tau? crit? lonlat? cons?", gtwreg},
    {"asrule", "x y minsup? minconf? empty? nm?", asrule},
    {"lrcce", "object x ylag? level?", ax::lrcce},
    {"cemtch", "data d x cut? lcut?", ax::cemtch},
    {"tabrpt", "data value prd by? pop? rnd? kind? per? level? adj? alpha?", ovr::tabrpt},
    {"ovrchk", "data schema? shape?", ovr::ovrchk},
    {"ovrkwd", "x vocab? html?", ovr::ovrkwd},
    {"ovrsoc", "x tag? term? wtag? head? html?", ovr::ovrsoc},
    {"ovrpar", "x schema? html?", ovr::ovrpar},
    {"ovrsch", "preset?", ovr::ovrsch},
    {"ovrdte", "x", ovr::ovrdte},
    {"ovrtxt", "x html?", ovr::ovrtxt},
    {"synfix", "kind? n? seed?", ovr::synfix},
    {"pscred", "days ratio? sentence?", ovr::pscred},
    {"chomap", "polys v brk? mthd?", chomap},
    {"smmap", "polys v brk? mthd?", smmap},
    {"ptmap", "x y? cl?", ptmap},
    {"prpmap", "x y? v rmax?", prpmap},
    {"eofst", "z k?", eofst},
    {"tpsurf", "x y z lam? nx? ny?", tpsurf},
    {"dagcol", "from to triple? x? y? adj? find? maxk?", dagcol},
    {"gologt", "data y x par? lev? level? maxit? fam?", gologt},
    {"gocoef", "object v?", gocoef},
    {"xpshap", "x f newx? y? nsamp? seed? lctl?", xpshap},
    {"xpale", "x f v y? nbin? lctl?", xpale},
    {"xpcp", "x f v newx? y? grid? gtype? lctl?", xpcp},
    {"xppdp", "x f v y? grid? gtype? lctl? scale?", xppdp},
    {"xpimp", "x f y nrep? loss? ratio? seed? lctl? by?", xpimp},
    {"rndalc", "n? arms? ratio? block? strata? seed? prefix?", ax::rndalc},
    {"blkprm", "data y d block stat? alt? nperm? exact? seed? ci? level?", ax::blkprm},
    {"pwranv", "k n? f alpha? power?", ax::pwranv},
    {"pwrsim", "n eff fam? sd? p0? mu0? ratio? test? alt? alpha? nsim? nperm? level? seed?", ax::pwrsim},
    {"falsctl", "data y? d nc x? se? nperm? adj? alpha? level? seed?", ax::falsctl},
    {"plntfx", "data y d x? eff nrep? se? level? tol? seed?", ax::plntfx},
    {"specrv", "data y d x? opt? se? level? null? nsim? seed?", ax::specrv},
    {"gensw", "data s x target? trim? bins?", ax::gensw},
    {"trnsp", "data y d s x target? trim? nboot? level? seed?", ax::trnsp},
    {"rcttml", "data y d x? fam? inter? g? gx? gbound? bounds? qbound? level? se?", ax::rcttml},
    {"rscchi", "x y w? strata? psu? fpc? lonely?", ax::rscchi},
    {"mipmm", "data y x? m? k? maxit? ridge? fy? fx? level? seed?", ax::mipmm},
    {"ifesc", "data y d unit time x? r? rmax? se? nboot? seed? level? tol? maxit?", ax::ifesc},
    {"updwn", "data y ax ay day wind src area? tol? band? dist? twin? agg? norm? wx? se? ssc? clus? lag? nboot? seed? offs? level?", ax::updwn},
    {"expjn", "expo outc by?", ax::expjn},
    {"smkiv", "data plume unit day pm? adj? nbr? z? seas? dens? cf? by?", ax::smkiv},
    {"exprun", "data var unit day thr? cap? step?", ax::exprun},
    {"lmdix", "y q unit time type? at? ref? zero? fnm?", lmdix},
    {"fepnl", "y x unit time int? clus? at? ssc? level?", fepnl},
    {"pcdtst", "x unit time", pcdtst},
    {"olsdx", "y x at? int? pred? level?", olsdx},
    {"gmmpnl", "y x? unit time ylag? gmm? iv? z? lagmin? lagmax? collapse? type? trans? steps? robust? wc? small? hmat? cons? tdum? ar? level?", gmmpnl},
    {"wsctst", "y x? unit time cons? ssc?", wsctst},
    {"ccepnl", "y x unit time fac? cons? w? avg? ylag? lags? bias? pool? pvar? level?", ccepnl},
    {"rdloc", "data y run cut? trt? bw? h? kern? ci? se? clus? ssc? plac? level?", rdloc},
    {"rddens", "r cut? b? h? level?", rddens},
    {"expgmm", "data y endo inst x? fe? expo? clus? err? step? se? ssc? level? tol? maxit?", ax::expgmm},
    {"runfx", "data y var unit day thr? cap? step? ctrl? est? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd? how?", runfx},
    {"hetfx", "data var mod est? how? y? x? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd?", hetfx},
    {"ccross", "data y unit day strat? ma? k? lagv? lag? ns? est? x? endo? inst? expo? clus? se? ssc? time? nboot? seed? sep? level? tol? maxit? twc? psd? how?", ccross},
    {"jntx", "data y x1 x2 form? k1? k2? p1? p2? ref? ngrid? ctrl? est? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd? how?", jntx},
    {"dosebin", "data y var nq? brk? ref? ctrl? est? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd? how?", dosebin},
    {"typefx", "data ys term est? adj? x? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd? how?", typefx},
    {"plcday", "data var unit day shifts? est? with? shift? y? x? endo? inst? fe? expo? clus? se? ssc? time? lag? nboot? seed? sep? level? tol? maxit? twc? psd? how?", plcday},
    {"blpal", "name? n?", blpal},
    {"yoypals", "", yoypals},
    {"plotcdfs", "x grp?", plotcdfs},
    {"plotlrnz", "x", plotlrnz},
    {"plotgain", "x grp?", plotgain},
    {"plotmult", "y prd grp?", plotmult},
    {"plothrz", "y prd grp? bands?", plothrz},
    {"plotbump", "y prd grp desc?", plotbump},
    {"plotfnl", "obs expd area? lvls? target?", plotfnl},
    {"plotcal", "x y", plotcal},
    {"plotrdg", "x grp? bw?", plotrdg},
    {"plotvln", "x grp? bw?", plotvln},
    {"hwpwr", "dt? since? step? rated? pid? skip? paths?", hwpwr},
    {"co2fp", "durs cputms? loc? mthd? cpupwrw? usage? loadcur? cores? memgb? mempwrwpergb? pue? devices? rapl? stat?", co2fp},
    {"plothex", "x y bins?", plothex},
    {"plotevgrid", "x", plotevgrid},
    {"plotcoh", "y unit time first win? ma? norm?", plotcoh},
    {"plotpng", "plot args main? xlab? ylab? palette? grid? width? height? type? what? units? terms? stack? by? term? theta? phi? shade? scale? dpi? file?", plotpng},
    {"svgpng", "svg scale? dpi? file?", svgpng},
    {"plotsvg", "plot args main? xlab? ylab? palette? grid? width? height? type? what? units? terms? stack? by? term? theta? phi? shade? zlim?", plotsvg},
    {"rvwtim", "days first due by? cuts? level?", rvwtim},
    {"entcmp", "miss days? by? hours? ref? cuts? level?", entcmp},
    {"dmvar", "dec dm out nmin? level?", dmvar},
    {"plotopt", "palette? grid? cex? las? bg? panel?", plotopt},
    {"prechk", "data preset codes?", prechk},
    {"yoyhtml", "x file? title? sub? pal? better? digits? bars? intv? notes? lag?", yoyhtml},
    {"yoypdf", "x file? title? sub? pal? better? digits? intv? notes? width? height? lag?", yoypdf},
    {"polrpttxt", "report", polrpttxt},
    {"vrfpol", "poll y? reg? years? demo? expcsv? expomean? expoprev? ref? brate? basrateper? pop? rare? hirate?", vrfpol},
    {"svyrep", "y w rep? stat? den? by? ref? type? mean? fay? scale? rscales? strata? psu? id? key? ctr? q? ci? df? level? narm? cvlo? cvhi? nmin? dmin?", vr::svyrep},
    {"svyglr", "y x? w? strata? psu? fpc? rep? fam? lonely? expo? df? level? tol? maxit? narm? type? mean? fay? scale? rscales? ctr? id? key?", vr::svyglr},
    {"svystd", "y w? strat? grp? std? strata? psu? fpc? rep? den? per? ref? empty? lonely? df? level? narm? type? mean? fay? scale? rscales? ctr? id? key?", vr::svystd},
    {"panatt", "d id time resp? x? y? base? meth? mono? trim? stab? rng? level?", vr::panatt},
    {"mnlogt", "data y x ref? clus? w? at? level? maxit?", vr::mnlogt},
    {"mlvlgt", "y x grp w? nq? at? level?", vr::mlvlgt},
    {"qntreg", "y x tau? se? nboot? clus? w? seed? level?", vr::qntreg},
    {"coxphr", "time event x strata? clus? ties? start? w? at? newx? coef? base? level? maxit? tol?", ev::coxphr},
    {"cmprk", "time cause grp? cens? w? level?", ev::cmprk},
    {"rskval", "score y? grp? w? score2? bins? cut? cuts? cost? time? event? at? cens? prob? alt? level?", ev::rskval},
    {"dynprb", "d id y time? x? nq? level? maxit? tol?", ev::dynprb},
    {"vodprp", "date time grp lat lon tz? ref? win? zen? drop? k? dow? by? x? clus? level?", pl::vodprp},
    {"itsreg", "y t? at? expo? seas? harm? per? ctl? cexpo? mthd? lag? k? level?", pl::itsreg},
    {"sndcmp", "y per? mthd? type? ns? nt? nl? ni? no? robust? sdeg? tdeg? ldeg? sjump? tjump? ljump? start?", pl::sndcmp},
    {"locqt", "area type? w? ref? pop? ci? level?", pl::locqt},
    {"erlq", "lam mu? c t? pat?", op::erlq},
    {"erlstf", "lam mu? tgt? t? by? pat? cmax? lag? plen? tv? nstep? pre? pfile? presets?", op::erlstf},
    {"srfac", "len? off? aww? days? cover? posts? wage? otx? short? pre? pfile? presets?", op::srfac},
    {"ptstaf", "cfs tpc? bkup? plen? days? share? srf? on? pre? pfile? presets?", op::ptstaf},
    {"shmin", "dem len? start? srf?", op::shmin},
    {"rotcov", "pat? len? start? off? size? need? runs? pre? pfile? presets?", op::rotcov},
    {"howprf", "time w? tz? from? to? level? narm?", op::howprf},
    {"rtpct", "x p? tgt? grp? type? level? narm?", op::rtpct},
    {"hwfc", "y per type? h? alpha? beta? gamma? trend? level? nsim? seed?", op::hwfc},
    {"fcacc", "y f ins? per? lo? hi? level? q? tau?", op::fcacc},
    {"opspre", "generic? pfile?", op::opspre},
    {"fcroll", "y per h? mthd? n0? step?", op::fcroll},
    {"trfx", "aadt? len? year? days? dhv? dsplit? trk? sadt? sawdt? wadt? n? yrs? tev?", op::trfx},
    {"crtrt", "n expo grp? level? p?", op::crtrt},
    {"ebsafe", "obs pred k site? year? after? level?", op::ebsafe},
    {"trfgr", "aadt year grp? h? level?", op::trfgr},
    {"ptintv", "miles units? speed fu? pi? wc? slen?", op::ptintv},
    {"erlpri", "lam mu c", op::erlpri},
    {"enfal", "w total min?", op::enfal},
    {"mtord", "file? keep9999? text?", op::mtord},
    {"erlcmp", "lam mu tgt? rules? plen? nstep?", op::erlcmp},
    {"snapln", "x y? seg? maxd? lonlat?", pl::snapln},
    {"cnftab", "y pred grp? loss? base? level? nboot? seed?", rk::cnftab},
    {"cstcut", "score y ratio? cap? grp? mthd? level? nboot? seed?", rk::cstcut},
    {"eqbase", "y grp target? ref? w? pred? pred2?", rk::eqbase},
    {"eqthr", "score y? grp? crit? target? cut? ratio?", rk::eqthr},
    {"fairfr", "score y? grp? crit? ratio? grid?", rk::fairfr},
    {"rskslm", "x y size? cmax? imax? c0? loss? wpos? exact? maxenum? fold?", rk::rskslm},
    {"tripod", "ans? type?", rk::tripod},
    {"polval", "y? d? pol pol2? m1? m0? ps? score? cost? level?", polval},
    {"blproj", "x? y? d? m1? m0? ps? score? level?", blproj},
    {"cateq", "tau fold? y? d? m1? m0? ps? score? q? nrep? seed? level?", cateq},
    {"catcal", "y? d? tau m? ps? m1? m0? score? level?", catcal},
    {"ratetc", "pri y? d? m1? m0? ps? score? q? nboot? seed? level?", ratetc},
    {"poltr", "x y? d? m1? m0? ps? score? cost? depth? minnode? bins?", poltr},
    {"cstcrv", "pri y? d? m1? m0? ps? score? cost? q? nboot? seed? level?", cstcrv},
    {"cfrst", "y? d? x fold m? ps? score? newx? ntree? mtry? minnode? frac? hon? imb? trim? seed? level?", cfrst},
    {"ctrhon", "x y? d? m1? m0? ps? score? split? frac? depth? minnode? seed? level?", ctrhon},
    {"mcnnm", "y unit time trt lam? nlam? nfold? tol? maxit? seed?", mcnnm},
    {"flgcmp", "a b y top? obs? w? more? grp? strata? nperm? seed? narm?", jd2::flgcmp},
    {"lckbox", "n? clus? time? after? hold? parts? seed?", jd2::lckbox},
    {"jdgbal", "idx len? strata? dm? rel? q? minj? nperm? seed? narm?", jd2::jdgbal},
    {"cntrct", "y rel pri len? dm? strata? q? minj? ref? grp? bins? w? nboot? seed? level? narm?", jd2::cntrct},
    {"rernkr", "y rel risk imp? rule? alpha? rmax? bins? len? dm? strata? q? minj? by? w? nboot? seed? level? narm?", jd2::rernkr},
    {"jdgdm", "y rel risk jhat imp? cells? alpha? rmax? bins? len? dm? strata? q? minj? nq? w? narm?", jd2::jdgdm},
    {"prxaud", "x y grp drop? lrn? nfold? cut? ntree? seed? nperm? strata? narm?", jd2::prxaud},
    {"lrfpp", "m f fn?", fra::lrfpp},
    {"hapmp", "x n theta? mthd? level?", fra::hapmp},
    {"lrverb", "lr scale?", fra::lrverb},
    {"lrdec", "lr prior rl? alpha? astar?", fra::lrdec},
    {"sslr", "eu es mu cb cu cs?", fra::sslr},
    {"scrlr", "x same diff mthd? bw? level?", fra::scrlr},
    {"lrperf", "same diff p0? k? level?", fra::lrperf},
    {"bbxerr", "truth call examiner? pos? neg? inc? level? nboot? seed? narm?", fra::bbxerr},
    {"hwex", "geno nsim? seed? narm?", fra::hwex},
    {"betaw", "cnt? dose? narm?", fra::betaw},
    {"ncpost", "mix freq ref? known? xmax? prior?", fra::ncpost},
    {"ncntst", "mix freq ref poi known? xp? xd? nsim? seed? level? emax?", fra::ncntst},
    {"semilr", "alle freq ref? hp? nc hd? d? pc? theta?", fra::semilr},
    {"alfreq", "prof cnt theta? a? q? nsim? seed?", fra::alfreq},
    {"dviscr", "rem refs freq rel", fra::dviscr},
    {"cnsamp", "z n thr? a? b? loss? nc? prob?", fb::cnsamp},
    {"ewacc", "x p1 p2 a1 level? narm?", fb::ewacc},
    {"glsmch", "k r nsd? rsd? mthd? level? log? sim?", fb::glsmch},
    {"frstat", "x same diff mthd? dir?", wp1::frstat},
    {"detcrv", "same diff", wp1::detcrv},
    {"cjpost", "x n fam? a? b? level? thr?", wp1::cjpost},
    {"pwr2s", "delta sd n1? n2? alpha? power? ratio? alt? test?", wp1::pwr2s},
    {"snpkin", "g method?", wp1::snpkin},
    {"bbxbay", "truth call examiner? level? ngrid? narm?", wp1::bbxbay},
    {"cmcnt", "a b cell ang? maxs? tccf? tang? ttr? minv?", wp1::cmcnt},
    {"pmeta", "y se? w? mod? ord? method? level? lab?", wp1::pmeta},
    {"adhpmi", "temp dt? ldt? udt? req? method? curv? tc? tg? y? post? nmax?", fb::adhpmi},
    {"blfeat", "a? b? scr? maxlag?", fb::blfeat},
    {"gmmubm", "bg kn q g? tau? init? maxit? tol? vfl? seed?", fb::gmmubm},
    {"dtamet", "tp fn tn fp method? level? nq?", fb::dtamet},
    {"gelbd", "y grp x keep? blocks? base? w? clus? level? nboot? seed? narm?", vr::gelbd},
    {"medpth", "y a m x? n? ref? mval? est? w? level? nboot? seed? narm?", vr::medpth},
    {"cfair", "data dag a f to? paths? link? tol? nboot? seed? level? narm?", vr::cfair},
    {"ldasrc", "pred y grp eps? loss? disp? cut? base? cost? nboot? seed? level? narm?", vr::ldasrc},
    {"fbloop", "lambda days? prior? fix? nrep? seed? level?", vr::fbloop},
    {"rcours", "x w b? t? act? lo? hi? step? cost? grp? maxcomb?", vr::rcours},
    {"roemer", "y type effort? probs? w? nboot? seed? level? narm?", vr::roemer},
    {"fdrep", "x grp lambda? narm?", vr::fdrep},
    {"ladrbd", "loss eta?", vr::ladrbd},
    {"plcvol", "ra rb id ord?", otp::plcvol},
    {"alrtcx", "flags id keep?", otp::alrtcx},
    {"otpyr", "x cols? years? ord? keep?", otp::otpyr},
    {"cxyoy", "x level? cols? years? ord? keep?", otp::cxyoy},
    {"bnet", "cpt ev?", bn::bnet},
    {"nibjn", "tabs unit?", jn::nibjn},
    {"ncvjn", "inc per? hh? unit? cap?", jn::ncvjn},
    {"cntmix", "y x grp fam? w? level? expo?", cm::cntmix},
    {"cxvol", "x by? yterm? fam? cols? years? ord? keep?", cm::cxvol},
    {"cxdml", "x by? yterm? lrn? ntree? nfold? trim? seed? cols? years? ord? keep?", cm::cxdml},
    {"cxsim", "reps? n? beta? ncl? sdcl? theta? b0? conf? seed?", cbj::cxsim},
    {"abcbf", "obs sim0 sim1 n? q? tol? prior? dist? seed?", cbj::abcbf},
    {"optbs", "fit perf data nboot? seed?", cbj::optbs},
    {"lrncmp", "x y lrns? test? nfold? cw? fold? cut? seed?", lc::lrncmp},
    {"rfprd", "mdl newx type?", rfprd},
    {"lrprd", "mdl newx type?", lrprd},
    {"ckanres", "portal id resp?", web::ckanres},
    {"ckanls", "portal q rows? resp?", web::ckanls},
    {"socres", "domain id resp?", web::socres},
    {"arcres", "layer resp?", web::arcres},
    {"scres", "pid lang? resp?", web::scres},
    {"srcls", "", web::srcls},
    {"srcurl", "key resp?", web::srcurl},
    {"srcget", "url dest over? wait? resp?", web::srcget},
    {"ovrget", "drid dest lang? over? wait? resp?", web::ovrget},
    {"odls", "base? resp?", web::odls},
    {"odtab", "key cols? refresh? base? resp?", web::odtab},
    {"indtabs", "pat? base? resp?", web::indtabs},
    {"indiex", "name? load? base? resp?", web::indiex},
    {"fbiget", "what? place? offense? from? to? type? key? wait? resp?", web::fbiget},
    {"fbiblk", "set? state? year? dir? over? wait? resp?", web::fbiblk},
    {"updchk", "resp?", web::updchk},
    {"selftest", "", selftest},
    {"proof", "fn?", proof},
    {"cnfprd", "pcal ycal pnew level? grp? newgrp? fold? bycls? ynew? lev?", cnfprd},
    {"rcalib", "score y newscore? method? link? w? ynew?", rcalib},
    {"runtst", "x thr? type? alt? narm?", w6::runtst},
    {"evfac", "p? y? trunc? alpha? alt? narm?", w6::evfac},
    {"svyrat", "y x tx? w? strata? psu? fpc? type? N? x1? level? lonely? narm?", w6::svyrat},
    {"ppssmp", "size n method? x? seed?", w6::ppssmp},
    {"gform", "y d x est? fam? int? reps? seed? level?", w6::gform},
    {"ebwt", "d x mom? q? y? tol? maxit?", w6::ebwt},
    {"wavrd", "file", sg::wavrd},
    {"spgrm", "x rate? wlen? step? pre? nfft?", sg::spgrm},
    {"mfccx", "x rate? nfilt? band? ncep? ord? k? wlen? step? pre? nfft?", sg::mfccx},
    {"vadrm", "x rate? thr? wlen? step?", sg::vadrm},
    {"cepnm", "x mthd? win?", sg::cepnm},
    {"ivtrn", "ubm trn r? maxit? md? new? seed?", sg::ivtrn},
    {"cldfr", "x spk k? new?", sg::cldfr},
    {"pldalr", "vq vk x? spk? par?", sg::pldalr},
    {"pnmrd", "file", sh::pnmrd},
    {"shprep", "x inv? mthd? blk? dmin? L? sig? lap? ord?", sh::shprep},
    {"thrbin", "x mthd?", sh::thrbin},
    {"cclab", "x conn?", sh::cclab},
    {"rgsl", "x h?", sh::rgsl},
    {"shacc", "x shape? minpx? swear? minwear? conn?", sh::shacc},
    {"phcorr", "a b mthd?", sh::phcorr},
    {"fmreg", "a b na? nr?", sh::fmreg},
    {"pngrd", "file", sh::pngrd},
    {"tvtspl", "n frac? strata? seed?", tvtspl},
    {"knnsm", "x y k? span? newx?", knnsm},
    {"splss", "x y w? lambda? df? newx?", splss},
    {"rspfit", "x y deg? k? knots? newx? level?", rspfit},
    {"tpsreg", "x y lambda? df? newx?", tpsreg},
    {"krrfit", "x y kern? sigma? degree? lambda? df? newx?", krrfit},
    {"ssinf", "x y frac? crit? maxp? level? seed?", ssinf},
    {"adlas", "x y gamma? init? pf? lambda? nlam? lmr? fold? seed? tol? maxit?", adlas},
    {"svrfit", "x y kern? cost? epsilon? gamma? coef0? degree? eps? maxit? newx?", svrfit},
    {"adbm1", "x y w? ntree? depth? minnode? newx?", adbm1},
    {"rfijv", "x y newx ntree? mtry? minnode? frac? repl? hon? imb? seed?", rfijv},
    {"marsfit", "x y degree? nk? nknot? thresh? penalty? newx?", marsfit},
    {"gastep", "nv pop? fit? gen? seed? type? lo? hi? popsize? pc? pm? elite? tour? xover? sigma?", gastep},
    {"gasel", "x y lrn? fold? popsize? maxgen? stall? pc? pm? elite? tour? xover? sigma? type? seed?", gasel},
    {"erlcyc", "lam? interp? lbar? ra? mu tgt? plen? rules? lag? mx? pat? cyc? ph? nrec? nint? eval? svc? patd? rel? room? tau? nrep? ncyc? nwarm? level? seed?", erlcyc},
    {"erlinf", "lam? interp? lbar? ra? mu cyc? ph? n?", erlinf},
    {"erlrel", "mu rho ra? plen? tgt? rules? lag? mx? cyc? nrec? nint?", erlrel},
    {"erlisa", "lam? interp? lbar? ra? mu tgt? plen? pat? cyc? ph? nrec? nint? maxit? tol? eval? svc? patd? rel? room? tau? nrep? ncyc? nwarm? level? seed?", erlisa},
    {"qdes", "lam? interp? lbar? ra? mu s svc? pat? patd? rel? room? tau? cyc? ph? plen? nrec? nrep? ncyc? nwarm? level? seed? trace?", qdes},
    {"qdesv", "lam? interp? lbar? ra? mu s cv2? law? pat? patd? rel? room? tau? cyc? ph? plen? nrec? nrep? ncyc? nwarm? level? seed?", qdesv},
    {"mgq", "lam mu cs2? c? ca2?", w6a::mgq},
    {"bdq", "lam mu c? k? src? mu0? ks?", w6a::bdq},
    {"jacknw", "gam rt mu c?", w6a::jacknw},
    {"fluidq", "tb lam mu", w6a::fluidq},
    {"qsamp", "at st c?", w6a::qsamp},
    {"erlcost", "lam mu cs cw on? cmax?", w6a::erlcost},
    {"qmlfit", "na nc t tb level?", w6a::qmlfit},
    {"crstn", "y a? b? type? h?", w6a::crstn},
    {"cpelt", "y pen? s2? minseg?", w6a::cpelt},
    {"prepri", "lam mu cs2?", w6a::prepri},
    {"jackcl", "rt mu c? n", w6a::jackcl},
    {"erltr", "lam mu c plen? tgt? days? nmax?", w6a::erltr},
    {"erlmap", "lbar ra mu tgt np? plen? days?", w6a::erlmap},
    {"ediv", "x sig? nperm? minseg? alpha? seed?", w6a::ediv},
    {"etsfit", "y per? model? damped? ic? h? level? nsim? seed?", w6a::etsfit},
    {"tfarim", "y x? tf? order? mean? xnew? level?", w6a::tfarim},
};

std::vector<std::string> words(const char *s) {
  std::vector<std::string> w;
  std::string t;
  for (const char *p = s;; ++p) {
    if (*p == ' ' || *p == '\0') {
      if (!t.empty()) w.push_back(t);
      t.clear();
      if (*p == '\0') return w;
    } else {
      t += *p;
    }
  }
}

// Text that is valid UTF-8 (RFC 3629: no overlong form, no surrogate,
// nothing past U+10FFFF): JSON text must be, and the output repeats the
// input's text.
bool u8ok(const std::string &s) {
  const unsigned char *p = reinterpret_cast<const unsigned char *>(s.data());
  const std::size_t n = s.size();
  for (std::size_t i = 0; i < n;) {
    const unsigned c = p[i];
    if (c < 0x80) {
      ++i;
      continue;
    }
    std::size_t k;
    unsigned lo = 0x80, hi = 0xBF;
    if (c >= 0xC2 && c <= 0xDF) {
      k = 1;
    } else if (c >= 0xE0 && c <= 0xEF) {
      k = 2;
      if (c == 0xE0) lo = 0xA0;
      if (c == 0xED) hi = 0x9F;
    } else if (c >= 0xF0 && c <= 0xF4) {
      k = 3;
      if (c == 0xF0) lo = 0x90;
      if (c == 0xF4) hi = 0x8F;
    } else {
      return false;
    }
    for (std::size_t j = 1; j <= k; ++j) {
      if (i + j >= n) return false;
      const unsigned d = p[i + j];
      if (d < (j == 1 ? lo : 0x80) || d > (j == 1 ? hi : 0xBF)) return false;
    }
    i += k + 1;
  }
  return true;
}

// Every string of v, keys included, valid UTF-8.
bool u8val(const Val &v) {
  if (v.t == Val::STR) return u8ok(v.s);
  for (const std::string &k : v.k) {
    if (!u8ok(k)) return false;
  }
  for (const Val &e : v.a) {
    if (!u8val(e)) return false;
  }
  return true;
}

int run(const char *fn, const char *in, std::string &res, const Cbf *cb = nullptr) {
  const Ent *e = nullptr;
  for (const Ent &x : ents) {
    if (fn != nullptr && std::strcmp(fn, x.name) == 0) e = &x;
  }
  if (e == nullptr) {
    res = std::string("crimlab: no function ") + (fn ? fn : "(null)") + ".";
    return CLAB_EARG;
  }
  Val v;
  v.t = Val::OBJ;
  if (in != nullptr && !Parser(in, std::strlen(in)).doc(v)) v.t = Val::NUL;
  Ctx c{e->name, &v, std::string(), {}, cb};
  if (v.t != Val::OBJ) {
    c.fail("the arguments must be one JSON object.");
    res = c.err;
    return CLAB_EARG;
  }
  const std::vector<std::string> as = words(e->args);
  for (std::size_t i = 0; i < v.k.size(); ++i) {
    const std::string &k = v.k[i];
    if (!u8ok(k)) {
      c.fail("the name of an argument is not valid UTF-8.");
      res = c.err;
      return CLAB_EARG;
    }
    bool ok = false;
    for (const std::string &a : as) ok = ok || a == k || a == k + "?";
    if (!ok) {
      c.fail("unknown argument `%s`; the arguments are: %s.", k.c_str(), e->args[0] ? e->args : "none");
      res = c.err;
      return CLAB_EARG;
    }
    if (std::find(v.k.begin(), v.k.begin() + sat<std::ptrdiff_t>(i), k) != v.k.begin() + sat<std::ptrdiff_t>(i)) {
      c.fail("`%s` is given twice.", k.c_str());
      res = c.err;
      return CLAB_EARG;
    }
    // once here for every data frame: an object of arrays has columns of
    // one length, and the functions index one column by the rows of
    // another. `units`, `polys` and `kind` are lists of vectors of any
    // lengths, and `args` holds the arguments of another function, which
    // plotsvg() checks one by one in the same way
    if (v.a[i].t == Val::OBJ && !v.a[i].a.empty() && k != "units" && k != "polys" && k != "kind" &&
        k != "args") {
      bool df = true, rag = false;
      for (const Val &x : v.a[i].a) df = df && x.t == Val::ARR;
      for (const Val &x : v.a[i].a) rag = rag || (df && x.a.size() != v.a[i].a[0].a.size());
      if (rag) {
        c.fail("the columns of `%s` differ in length.", k.c_str());
        res = c.err;
        return CLAB_EARG;
      }
    }
    // once here for every text argument (R's .cktxt())
    if (!u8val(v.a[i])) {
      c.fail("`%s` holds text that is not valid UTF-8.", k.c_str());
      res = c.err;
      return CLAB_EARG;
    }
  }
  // these refuse a missing argument themselves, where R does: smlci() takes
  // an x given as null for NA, co2fp() makes the refusals R makes before it
  // evaluates its expression first, ncvgvf(table = TRUE) needs no x, and a
  // learner given a kept model (mdl) needs no x or y. The table lists those
  // arguments as needed, so that the command line reads standard input for
  // them and its help shows them so.
  static const char *const own[] = {"smlci", "ncvgvf", "co2fp", "ldafit", "knnfit", "nbfit", "qrfor", "gamfit"};
  bool self = false;
  for (const char *o : own) self = self || std::strcmp(o, e->name) == 0;
  for (const std::string &a : as) {
    if (!self && a.back() != '?' && !c.has(a.c_str())) {
      c.fail("`%s` is missing.", a.c_str());
      res = c.err;
      return CLAB_EARG;
    }
  }
  Val out;
  if (!e->f(c, out)) {
    res = c.err;
    return c.stop ? CLAB_ESTOP : CLAB_EARG;
  }
  if (!c.warn.empty() && out.t == Val::OBJ) put(out, "warnings", vstrs(c.warn));
  res.clear();
  wval(res, out);
  return CLAB_OK;
}

#if !(defined(__cpp_exceptions) || defined(_CPPUNWIND))
// Without exceptions (the WebAssembly build) a failed allocation cannot be
// unwound: the new-handler records it and stops the module, and the host
// (bindings/npm/lib/wasm.js) reads clab_oomed() to report it in words.
volatile int oomed = 0;
[[noreturn]] void oomh() {
  oomed = 1;
  std::abort();
}
#endif

#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
// The message of a failed allocation, "fn: not enough memory for this
// size.", into out as clab_jrun() returns results; nothing is allocated.
int nomem(const char *fn, char *out, int cap, int *need) {
  char msg[192];
  std::snprintf(msg, sizeof msg, "%s: not enough memory for this size.", fn != nullptr ? fn : "crimlab");
  const std::size_t n = std::strlen(msg) + 1;
  if (need != nullptr) *need = sat<int>(n);
  if (out == nullptr || cap < 1) return CLAB_ESIZE;
  if (n > sat<std::size_t>(cap)) {
    out[0] = '\0';
    return CLAB_ESIZE;
  }
  std::memcpy(out, msg, n);
  return CLAB_ENOMEM;
}
#endif

}  // namespace

extern "C" int clab_oomed(void) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  return 0;
#else
  return oomed;
#endif
}

namespace {

// What a function of the caller handed to clab_jset().
struct Cbres {
  std::string s;
};

}  // namespace

extern "C" void clab_jset(void *res, const char *json) {
  if (res != nullptr) static_cast<Cbres *>(res)->s = json != nullptr ? json : "null";
}

namespace {

// run() with no exception out: CLAB_ENOMEM with res empty when an
// allocation failed (a build without exceptions stops the module instead)
int jrunx(const char *fn, const char *in, const Cbf *cbf, std::string &res) {
  int rc = CLAB_OK;
  kutil::oomtake();
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  // no exception crosses the C interface: a failed allocation here, or one
  // a kernel caught (kutil::oomtake()), is the message of nomem()
  bool full = false;
  try {
    rc = run(fn, in, res, cbf);
  } catch (const kutil::Stop &) {
    // a kernel's poll (kutil::intr()): the host asked to stop
    res = std::string(fn) + ": interrupted.";
    return CLAB_EINTR;
  } catch (...) {
    full = true;
  }
  if (full || (rc != CLAB_OK && kutil::oomtake())) {
    std::string().swap(res);
    return CLAB_ENOMEM;
  }
#else
  static const bool handler = (std::set_new_handler(oomh), true);
  (void)handler;
  rc = run(fn, in, res, cbf);
#endif
  return rc;
}

}  // namespace

extern "C" int clab_jrun(const char *fn, const char *in, char *out, int cap, int *need) {
  std::string res;
  const int rc = jrunx(fn, in, nullptr, res);
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  if (rc == CLAB_ENOMEM && res.empty()) return nomem(fn, out, cap, need);
#endif
  const std::size_t n = res.size() + 1;
  if (need != nullptr) *need = n > INT_MAX ? INT_MAX : sat<int>(n);
  if (out == nullptr || cap < 1) return CLAB_ESIZE;
  if (n > sat<std::size_t>(cap)) {
    out[0] = '\0';
    return CLAB_ESIZE;
  }
  std::memcpy(out, res.c_str(), n);
  return rc;
}

extern "C" int clab_jrunf(const char *fn, const char *in, clab_jcb cb, void *ud, char **out) {
  if (out == nullptr) return CLAB_EARG;
  *out = nullptr;
  const Cbf f = [cb, ud](const std::string &tag, const Val &args, Val &res, std::string &err) {
    std::string a;
    wval(a, args);
    Cbres r;
    const int rc = cb(ud, tag.c_str(), a.c_str(), &r);
    if (rc == CLAB_ESTOP) {
      err = r.s.empty() ? "interrupted" : r.s;
      return 2;
    }
    if (rc != CLAB_OK) {
      err = r.s.empty() ? "it failed" : r.s;
      return 1;
    }
    res = Val();
    if (!Parser(r.s.c_str(), r.s.size()).doc(res)) {
      err = "its result is not JSON";
      return 1;
    }
    return 0;
  };
  std::string res;
  int rc = jrunx(fn, in, cb != nullptr ? &f : nullptr, res);
  if (rc == CLAB_ENOMEM && res.empty()) {
    res = std::string(fn != nullptr ? fn : "crimlab") + ": not enough memory for this size.";
  }
  char *p = static_cast<char *>(std::malloc(res.size() + 1));
  if (p == nullptr) return CLAB_ENOMEM;
  std::memcpy(p, res.c_str(), res.size() + 1);
  *out = p;
  return rc;
}

extern "C" void clab_jfree(char *p) { std::free(p); }

#ifdef CLAB_HOSTCB
// The WebAssembly module (bindings/npm): the host's one callback, imported
// as crimlab.cb, behind clab_jrunh(), which is clab_jrunf() with it.
extern "C" __attribute__((import_module("crimlab"), import_name("cb"))) int clab_hostcb(void *ud, const char *tag,
                                                                                         const char *in, void *res);
extern "C" int clab_jrunh(const char *fn, const char *in, void *ud, char **out) {
  return clab_jrunf(fn, in, clab_hostcb, ud, out);
}
#endif

extern "C" const char *clab_jfns(void) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  try {
#endif
    static const std::string s = [] {
      Val o;
      o.t = Val::OBJ;
      for (const Ent &e : ents) put(o, e.name, vstrs(words(e.args)));
      std::string r;
      wval(r, o);
      return r;
    }();
    return s.c_str();
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  } catch (...) {
    return "{}";  // no memory for the table: an empty one, tried again on the next call
  }
#endif
}
