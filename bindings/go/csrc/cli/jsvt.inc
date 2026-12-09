// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Scaling, ideal points and counts over time (src/svk.h, src/bsvt.cpp):
// the JSON arguments into the kernels' node tree, R's defaults from the
// kernel table, and the result written as R's JSON writes the R value
// (a matrix as an array of rows, an array as an array of matrices, a
// vector of one as a scalar, NA as null).

std::vector<std::string> words(const char *s);

bool svscal(const Val &e) { return e.t == Val::NUM || e.t == Val::NUL || e.t == Val::BOOL || e.t == Val::STR; }

bool tonode(const Val &v, svk::Node &n) {
  double x = 0;
  n = svk::Node();
  switch (v.t) {
    case Val::NUL:
      return true;
    case Val::BOOL:
      n = svk::lgl(v.b);
      return true;
    case Val::NUM:
      n = svk::num(v.n);
      return true;
    case Val::STR:
      n = snum(v, x) ? svk::num(x) : svk::str(v.s);
      return true;
    case Val::OBJ:
      n = svk::list();
      for (std::size_t i = 0; i < v.a.size(); ++i) {
        svk::Node e;
        if (!tonode(v.a[i], e)) return false;
        n.add(v.k[i].c_str(), std::move(e));
      }
      return true;
    case Val::RAW:
      return false;
    case Val::ARR:
      break;
  }
  bool scal = true, arr = true, str = false, num = false, lg = false;
  for (const Val &e : v.a) {
    scal = scal && svscal(e);
    arr = arr && e.t == Val::ARR;
    if (e.t == Val::STR && !snum(e, x)) str = true;
    if (e.t == Val::NUM || (e.t == Val::STR && snum(e, x))) num = true;
    if (e.t == Val::BOOL) lg = true;
  }
  if (v.a.empty() || (scal && !str)) {
    n.k = lg && !num ? svk::Node::LGL : svk::Node::NUM;
    for (const Val &e : v.a) {
      if (e.t == Val::NUM) {
        n.d.push_back(e.n);
      } else if (e.t == Val::BOOL) {
        n.d.push_back(e.b ? 1.0 : 0.0);
      } else if (e.t == Val::STR && snum(e, x)) {
        n.d.push_back(x);
      } else {
        n.d.push_back(NaN);
      }
    }
    if (lg && num) return false;
    return true;
  }
  if (scal && str) {
    n.k = svk::Node::STR;
    for (const Val &e : v.a) {
      if (e.t != Val::STR) return false;
      n.s.push_back(e.s);
    }
    return true;
  }
  std::vector<svk::Node> el;
  for (const Val &e : v.a) {
    svk::Node t;
    if (!tonode(e, t)) return false;
    el.push_back(std::move(t));
  }
  // rows of one length make a matrix, matrices of one shape an array
  bool same = arr;
  for (const svk::Node &t : el) {
    same = same && (t.k == svk::Node::NUM || t.k == svk::Node::LGL) && t.dim.size() == el[0].dim.size() &&
           t.d.size() == el[0].d.size() && t.dim == el[0].dim && t.dim.size() <= 2;
  }
  if (same && !el.empty()) {
    const int nr = sat<int>(el.size());
    n.k = svk::Node::NUM;
    if (el[0].dim.empty()) {
      const int nc = sat<int>(el[0].d.size());
      n.d.assign(zz(nr) * zz(nc), 0.0);
      for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nc; ++j) n.d[zz(j) * zz(nr) + zz(i)] = el[zz(i)].d[zz(j)];
      }
      n.dim = {nr, nc};
    } else {
      const int b = el[0].dim[0], c = el[0].dim[1];
      n.d.assign(zz(nr) * zz(b) * zz(c), 0.0);
      for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < b; ++j) {
          for (int k = 0; k < c; ++k) n.d[zz(i) + zz(nr) * (zz(j) + zz(b) * zz(k))] = el[zz(i)].d[zz(j) + zz(b) * zz(k)];
        }
      }
      n.dim = {nr, b, c};
    }
    return true;
  }
  n = svk::list();
  n.l = std::move(el);
  return true;
}

Val svone(const svk::Node &n, double x) {
  if (std::isnan(x)) return Val();
  return n.k == svk::Node::LGL ? vbool(x != 0) : vnum(x);
}

Val toval(const svk::Node &n) {
  switch (n.k) {
    case svk::Node::NUL:
      return Val();
    case svk::Node::STR: {
      if (n.s.size() == 1) return vstr(n.s[0]);
      Val a = varr();
      for (const std::string &s : n.s) a.a.push_back(vstr(s));
      return a;
    }
    case svk::Node::LIST: {
      Val o = n.nm.empty() ? varr() : vobj();
      for (std::size_t i = 0; i < n.l.size(); ++i) {
        // a column of a table stays an array at one row, as R writes it
        Val e = toval(n.l[i]);
        if (n.df && e.t != Val::ARR) {
          Val a = varr();
          a.a.push_back(e);
          e = a;
        }
        if (n.nm.empty()) {
          o.a.push_back(e);
        } else {
          put(o, n.nm[i].c_str(), e);
        }
      }
      return o;
    }
    default:
      break;
  }
  if (n.dim.size() == 2 || n.dim.size() == 3) {
    const int a = n.dim[0], b = n.dim[1], c = n.dim.size() == 3 ? n.dim[2] : 1;
    Val o = varr();
    for (int i = 0; i < a; ++i) {
      if (n.dim.size() == 2) {
        Val r = varr();
        for (int j = 0; j < b; ++j) r.a.push_back(svone(n, n.d[zz(j) * zz(a) + zz(i)]));
        o.a.push_back(r);
      } else {
        Val m = varr();
        for (int j = 0; j < b; ++j) {
          Val r = varr();
          for (int k = 0; k < c; ++k) r.a.push_back(svone(n, n.d[zz(i) + zz(a) * (zz(j) + zz(b) * zz(k))]));
          m.a.push_back(r);
        }
        o.a.push_back(m);
      }
    }
    return o;
  }
  if (!n.nm.empty() && n.nm.size() == n.d.size()) {
    // a named vector: an object of values, as the JSON of R writes one
    Val o = vobj();
    for (std::size_t i = 0; i < n.d.size(); ++i) put(o, n.nm[i].c_str(), svone(n, n.d[i]));
    return o;
  }
  if (n.d.size() == 1) return svone(n, n.d[0]);
  Val o = varr();
  for (double x : n.d) o.a.push_back(svone(n, x));
  return o;
}

// A default of the kernel table: TRUE, FALSE, numbers (comma separated)
// or a string.
svk::Node svdef(const std::string &s) {
  if (s == "TRUE" || s == "FALSE") return svk::lgl(s == "TRUE");
  std::vector<double> v;
  std::size_t p = 0;
  bool ok = !s.empty();
  while (ok && p <= s.size()) {
    const std::size_t q = s.find(',', p);
    const std::string t = s.substr(p, q == std::string::npos ? std::string::npos : q - p);
    char *end = nullptr;
    const double x = std::strtod(t.c_str(), &end);
    ok = !t.empty() && end && *end == '\0';
    v.push_back(x);
    if (q == std::string::npos) break;
    p = q + 1;
  }
  if (!ok) return svk::str(s);
  return v.size() == 1 ? svk::num(v[0]) : svk::vec(v);
}

bool svrun1(Ctx &c, const svk::Fn *f, Val &out);

// .p4xy() of the R package: a pair of coordinates (x, y), or (x2, y2) of
// kdsurf2(), given as one two-column matrix in x when y is left out,
// split into the two the kernel takes. False, with R's refusal, when y is
// left out and x is not two columns.
bool svxy(Ctx &c, const svk::Fn *f, Val &in) {
  static const char *const pr[][2] = {{"x", "y"}, {"x2", "y2"}};
  const std::vector<std::string> w = words(f->args);
  for (const auto &q : pr) {
    bool want = false;
    for (const std::string &t : w) want = want || t == q[1];
    if (!want || c.has(q[1]) || !c.has(q[0])) continue;
    const Val &x = c[q[0]];
    bool two = x.t == Val::ARR && !x.a.empty();
    for (const Val &r : x.a) two = two && r.t == Val::ARR && r.a.size() == 2;
    if (!two) return c.fail("`%s` must be a two-column matrix when `%s` is NULL.", q[0], q[1]);
    Val a = varr(), b = varr();
    for (const Val &r : x.a) {
      a.a.push_back(r.a[0]);
      b.a.push_back(r.a[1]);
    }
    for (std::size_t i = 0; i < in.k.size(); ++i) {
      if (in.k[i] == q[0]) in.a[i] = a;
    }
    bool set = false;
    for (std::size_t i = 0; i < in.k.size(); ++i) {
      if (in.k[i] == q[1]) {
        in.a[i] = b;
        set = true;
      }
    }
    if (!set) {
      in.k.push_back(q[1]);
      in.a.push_back(b);
    }
  }
  return true;
}

// .lrncls() and .knnfity() of the learners knnfit() and ldafit(): the
// classes in y, text, logical values or numbers, coded from 0 in the
// order of their labels (bytes, FALSE before TRUE, numbers by value), lev
// their labels; numbers that are already codes from 0 (each with a row)
// are kept, as the kernel takes them. Nothing to do for a kept model
// (`mdl`).
bool svlrn(Ctx &c, Val &in, std::vector<std::string> &lev) {
  lev.clear();
  const std::string fn = c.fn;
  if ((fn != "knnfit" && fn != "ldafit") || c.has("mdl") || !c.has("y")) return true;
  const Val &y = c["y"];
  if (y.t != Val::ARR) return true;
  bool num = true, str = true, lg = true;
  for (const Val &e : y.a) {
    num = num && e.t == Val::NUM;
    str = str && e.t == Val::STR;
    lg = lg && e.t == Val::BOOL;
  }
  if (!num && !str && !lg) return true;
  auto set = [&](const char *k, const Val &v) {
    for (std::size_t i = 0; i < in.k.size(); ++i) {
      if (in.k[i] == k) {
        in.a[i] = v;
        return;
      }
    }
    in.k.push_back(k);
    in.a.push_back(v);
  };
  if (num) {
    // numbers that are already the kernel's class codes (0 to K - 1, each
    // with a row) are taken as they are, as the command line always took
    // them; a numeric outcome (task "numeric") is not recoded
    const Val &t = c["task"];
    if (t.t == Val::STR && t.s == "numeric") return true;
    double mx = -1;
    bool codes = true;
    for (const Val &e : y.a) {
      codes = codes && e.n >= 0 && e.n == std::floor(e.n) && e.n < 1e6;
      if (codes) mx = std::max(mx, e.n);
    }
    if (codes) {
      std::vector<char> seen(static_cast<std::size_t>(mx) + 1, 0);
      for (const Val &e : y.a) seen[static_cast<std::size_t>(e.n)] = 1;
      for (char h : seen) codes = codes && h;
    }
    if (codes) return true;
  }
  std::vector<std::size_t> o(y.a.size());
  for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
  auto lab = [&](const Val &e) {
    return e.t == Val::STR ? e.s : e.t == Val::BOOL ? std::string(e.b ? "TRUE" : "FALSE") : rfmt(e.n);
  };
  auto less = [&](std::size_t i, std::size_t j) {
    const Val &a = y.a[i], &b = y.a[j];
    if (num) return a.n < b.n;
    if (lg) return !a.b && b.b;
    return a.s < b.s;
  };
  std::stable_sort(o.begin(), o.end(), less);
  std::vector<std::size_t> code(y.a.size());
  for (std::size_t r = 0; r < o.size(); ++r) {
    if (r == 0 || less(o[r - 1], o[r])) lev.push_back(lab(y.a[o[r]]));
    code[o[r]] = lev.size() - 1;
  }
  Val k = varr();
  for (std::size_t v : code) k.a.push_back(vnum(static_cast<double>(v)));
  set("y", k);
  return true;
}

// The class codes of a learner's result (class, pred) as their labels lev,
// and lev itself, as the R functions give them.
void svlab(Val &out, const std::vector<std::string> &lev) {
  if (lev.empty() || out.t != Val::OBJ) return;
  for (std::size_t i = 0; i < out.k.size(); ++i) {
    if (out.k[i] != "class" && out.k[i] != "pred") continue;
    Val &v = out.a[i];
    if (v.t != Val::ARR) continue;
    for (Val &e : v.a) {
      if (e.t == Val::NUM && e.n >= 0 && e.n < static_cast<double>(lev.size()) && e.n == std::floor(e.n)) {
        e = vstr(lev[static_cast<std::size_t>(e.n)]);
      }
    }
  }
  put(out, "lev", vstrs(lev));
}

bool svrun(Ctx &c0, Val &out) {
  const svk::Fn *f = svk::find(c0.fn);
  Val in = *c0.in;
  std::vector<std::string> lev;
  if (!svxy(c0, f, in) || !svlrn(c0, in, lev)) return false;
  Ctx c{c0.fn, &in, std::string(), {}};
  const bool ok = svrun1(c, f, out);
  c0.err = c.err;
  c0.warn = c.warn;
  if (ok) svlab(out, lev);
  return ok;
}

bool svrun1(Ctx &c, const svk::Fn *f, Val &out) {
  svk::Node a = svk::list();
  for (const std::string &t : words(f->args)) {
    const std::size_t eq = t.find('=');
    const std::string nm = t.substr(0, std::min(eq, t.find('?')));
    svk::Node n;
    if (c.has(nm.c_str())) {
      if (!tonode(c[nm.c_str()], n)) return c.fail("`%s` must be numbers, strings or a list of them.", nm.c_str());
    } else if (eq != std::string::npos) {
      n = svdef(t.substr(eq + 1));
    }
    a.add(nm.c_str(), std::move(n));
  }
  svk::Node r;
  std::string err;
  if (!svk::run(c.fn, a, r, err)) return c.fail("%s", err.empty() ? "interrupted." : err.c_str());
  out = toval(r);
  return true;
}

// a kernel need not be a verb (lrpk is reached only through lrprd)
#define SVJ(n) \
  [[maybe_unused]] bool n(Ctx &c, Val &out) { return svrun(c, out); }
SVK_ALL(SVJ)
#undef SVJ
