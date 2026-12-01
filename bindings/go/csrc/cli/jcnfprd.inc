// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cnfprd() (R/cnfprd.R): split, CV+ and Mondrian conformal prediction,
// with the checks of R/cnfprd.R in their words. The JSON entry takes the
// class probabilities as a matrix (an array of rows) with the class
// labels in `lev`, one per column (R reads them from the column names).
// Included after jlearn.inc (lmat(), lfolds()) and jx.inc.

namespace jcnf {

// the k-th smallest of v (k from 1, from t guarded by 1e-9); Inf past the
// end, -Inf at 0
inline double kth(std::vector<double> v, double t, bool up) {
  const double k = up ? std::ceil(t - 1e-9) : std::floor(t + 1e-9);
  if (k > static_cast<double>(v.size())) return HUGE_VAL;
  if (k < 1) return -HUGE_VAL;
  const std::size_t i = static_cast<std::size_t>(k) - 1;
  std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(i), v.end());
  return v[i];
}

// labels as text, n of them (one label may be given bare)
inline bool labs(Ctx &c, const char *nm, std::size_t n, std::vector<std::string> &s) {
  Val a = c[nm];
  if (a.t == Val::STR || a.t == Val::NUM || a.t == Val::BOOL) {
    Val b = varr();
    b.a.push_back(a);
    a = b;
  }
  if (a.t != Val::ARR || vlen(a) != n || !alabs(a, s)) {
    return c.fail("`%s` must have one value per %s row, %d, none missing.", nm,
                  std::strcmp(nm, "newgrp") == 0 || std::strcmp(nm, "ynew") == 0 ? "new" : "calibration",
                  sat<int>(n));
  }
  return true;
}

// the groups: sorted labels of grp; gc, gn the group of each row
inline bool groups(Ctx &c, std::size_t n, std::size_t m, std::vector<std::string> &lv, std::vector<int> &gc,
                   std::vector<int> &gn) {
  lv.assign(1, "all");
  gc.assign(n, 0);
  gn.assign(m, 0);
  if (!c.has("grp")) {
    if (c.has("newgrp")) return c.fail("`newgrp` needs `grp`.");
    return true;
  }
  if (!c.has("newgrp")) return c.fail("`grp` needs `newgrp`.");
  std::vector<std::string> a, b;
  CK(labs(c, "grp", n, a));
  CK(labs(c, "newgrp", m, b));
  lv = a;
  std::sort(lv.begin(), lv.end());
  lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
  for (std::size_t i = 0; i < n; ++i) gc[i] = sat<int>(std::lower_bound(lv.begin(), lv.end(), a[i]) - lv.begin());
  for (std::size_t j = 0; j < m; ++j) {
    auto it = std::lower_bound(lv.begin(), lv.end(), b[j]);
    if (it == lv.end() || *it != b[j]) {
      return c.fail("`newgrp` holds a group with no calibration row: %s.", b[j].c_str());
    }
    gn[j] = sat<int>(it - lv.begin());
  }
  return true;
}

inline Val named(const std::vector<std::string> &nm, const std::vector<double> &v) {
  Val o = varr();
  for (std::size_t i = 0; i < nm.size(); ++i) put(o, nm[i].c_str(), vnum(v[i]));
  return o;
}

}  // namespace jcnf

bool cnfprd(Ctx &c, Val &out) {
  using namespace jcnf;
  double lv = 0;
  CK(oned(c, "level", 0.9, 0, 1, lv));
  const double a = 1 - lv;
  const Val &pc = c["pcal"];
  const bool cls = pc.t == Val::ARR && !pc.a.empty() && pc.a[0].t == Val::ARR;
  if (cls && c.has("fold")) return c.fail("`fold` (CV+) is for a numeric outcome only.");
  int n = 0, K = 0, m = 0, q = 0;
  std::vector<double> pcv, pnv, s;
  Dv p1, y1;
  std::vector<std::string> lev;
  std::vector<int> yk, fd;
  if (cls) {
    CK(lmat(c, pc, "pcal", n, K, pcv));
    if (!c.has("lev")) return c.fail("`lev` must name the class of each column of `pcal`.");
    CK(labs(c, "lev", sat<std::size_t>(K), lev));
    std::vector<std::string> sl = lev;
    std::sort(sl.begin(), sl.end());
    if (std::adjacent_find(sl.begin(), sl.end()) != sl.end()) {
      return c.fail("`pcal` must name its columns by class, each once.");
    }
    std::vector<std::string> yc;
    CK(labs(c, "ycal", sat<std::size_t>(n), yc));
    for (int i = 0; i < n; ++i) {
      const auto it = std::find(lev.begin(), lev.end(), yc[sat<std::size_t>(i)]);
      if (it == lev.end()) {
        return c.fail("`ycal` holds a class that is not a column of `pcal`: %s.", yc[sat<std::size_t>(i)].c_str());
      }
      const int k = sat<int>(it - lev.begin());
      yk.push_back(k);
      s.push_back(1 - pcv[sat<std::size_t>(i) + sat<std::size_t>(k) * sat<std::size_t>(n)]);
    }
    CK(lmat(c, c["pnew"], "pnew", m, q, pnv));
    if (q != K) return c.fail("`pnew` must be a matrix with the %d columns of `pcal`.", K);
  } else {
    CK(num(c, pc, "pcal", p1));
    n = sat<int>(p1.n());
    CK(num(c, c["ycal"], "ycal", y1));
    if (y1.n() != p1.n()) return c.fail("`ycal` must have one value per calibration row, %d.", n);
    for (int i = 0; i < n; ++i) s.push_back(std::fabs(y1[sat<std::size_t>(i)] - p1[sat<std::size_t>(i)]));
    if (c.has("fold")) {
      CK(lfolds(c, c["fold"], "fold", n, fd, K));
      CK(lmat(c, c["pnew"], "pnew", m, q, pnv));
      if (q != K) return c.fail("`pnew` must be a matrix with one column per fold, %d.", K);
    } else {
      Dv d;
      CK(num(c, c["pnew"], "pnew", d));
      pnv = d.v;
      m = sat<int>(d.n());
    }
  }
  std::vector<std::string> gl;
  std::vector<int> gc, gn;
  CK(groups(c, sat<std::size_t>(n), sat<std::size_t>(m), gl, gc, gn));
  const std::size_t G = gl.size();
  std::vector<double> nc(G, 0.0);
  for (int g : gc) nc[sat<std::size_t>(g)] += 1;
  out = vobj();
  std::vector<double> lo(sat<std::size_t>(m)), hi(sat<std::size_t>(m)), fit(sat<std::size_t>(m));
  std::vector<int> hit;
  const std::size_t N = sat<std::size_t>(n), M = sat<std::size_t>(m);
  if (cls) {
    int bi = 0;
    CK(lflag(c, "bycls", false, bi));
    const bool by = bi != 0;
    const std::size_t Kc = by ? sat<std::size_t>(K) : 1;
    std::vector<double> th(G * Kc);
    for (std::size_t g = 0; g < G; ++g) {
      for (std::size_t k = 0; k < Kc; ++k) {
        std::vector<double> v;
        for (std::size_t i = 0; i < N; ++i) {
          if (sat<std::size_t>(gc[i]) == g && (!by || sat<std::size_t>(yk[i]) == k)) v.push_back(s[i]);
        }
        th[g * Kc + k] = kth(v, (static_cast<double>(v.size()) + 1) * (1 - a), true);
      }
    }
    Val set = varr();
    std::vector<double> sz(M, 0.0);
    for (std::size_t j = 0; j < M; ++j) {
      Val r = varr();
      for (std::size_t k = 0; k < sat<std::size_t>(K); ++k) {
        const double t = th[sat<std::size_t>(gn[j]) * Kc + (by ? k : 0)];
        const bool in = 1 - pnv[j + k * M] <= t;
        r.a.push_back(vbool(in));
        sz[j] += in;
      }
      set.a.push_back(r);
    }
    put(out, "type", vstr("split"));
    put(out, "task", vstr("class"));
    put(out, "set", set);
    put(out, "size", vnums(sz));
    if (by) {
      Val qo = varr();
      for (std::size_t g = 0; g < G; ++g) {
        put(qo, gl[g].c_str(), named(lev, std::vector<double>(th.begin() + sat<std::ptrdiff_t>(g * Kc),
                                                              th.begin() + sat<std::ptrdiff_t>((g + 1) * Kc))));
      }
      put(out, "q", qo);
    } else {
      put(out, "q", named(gl, th));
    }
    if (c.has("ynew")) {
      std::vector<std::string> yn;
      CK(labs(c, "ynew", M, yn));
      for (std::size_t j = 0; j < M; ++j) {
        const auto it = std::find(lev.begin(), lev.end(), yn[j]);
        if (it == lev.end()) return c.fail("`ynew` holds a class that is not a column.");
        hit.push_back(set.a[j].a[sat<std::size_t>(it - lev.begin())].b ? 1 : 0);
      }
    }
  } else {
    std::vector<double> th(G, 0.0);
    for (std::size_t g = 0; g < G; ++g) {
      std::vector<double> v;
      for (std::size_t i = 0; i < N; ++i) {
        if (sat<std::size_t>(gc[i]) == g) v.push_back(s[i]);
      }
      th[g] = kth(v, (static_cast<double>(v.size()) + 1) * (1 - a), true);
    }
    for (std::size_t j = 0; j < M; ++j) {
      if (fd.empty()) {
        const double t = th[sat<std::size_t>(gn[j])];
        fit[j] = pnv[j];
        lo[j] = pnv[j] - t;
        hi[j] = pnv[j] + t;
        continue;
      }
      std::vector<double> l, h;
      double sm = 0;
      for (std::size_t k = 0; k < sat<std::size_t>(K); ++k) sm += pnv[j + k * M];
      fit[j] = sm / K;
      for (std::size_t i = 0; i < N; ++i) {
        if (gc[i] != gn[j]) continue;
        const double mu = pnv[j + sat<std::size_t>(fd[i]) * M];
        l.push_back(mu - s[i]);
        h.push_back(mu + s[i]);
      }
      const double nj = static_cast<double>(l.size());
      lo[j] = kth(l, a * (nj + 1), false);
      hi[j] = kth(h, (1 - a) * (nj + 1), true);
    }
    put(out, "type", vstr(fd.empty() ? "split" : "cvplus"));
    put(out, "task", vstr("numeric"));
    put(out, "lo", unbox(vnums(lo)));
    put(out, "hi", unbox(vnums(hi)));
    put(out, "fit", unbox(vnums(fit)));
    if (fd.empty()) put(out, "q", named(gl, th));
    if (c.has("ynew")) {
      Dv yn;
      CK(num(c, c["ynew"], "ynew", yn, m));
      for (std::size_t j = 0; j < M; ++j) hit.push_back(yn[j] >= lo[j] && yn[j] <= hi[j]);
    }
  }
  put(out, "ncal", named(gl, nc));
  std::vector<std::string> gs;
  for (int g : gn) gs.push_back(gl[sat<std::size_t>(g)]);
  put(out, "grp", unbox(vstrs(gs)));
  put(out, "level", vnum(lv));
  if (!hit.empty()) {
    Val hv = varr();
    for (int h : hit) hv.a.push_back(vbool(h != 0));
    put(out, "hit", unbox(hv));
    std::vector<std::string> cg(1, "all");
    if (G > 1) cg.insert(cg.end(), gl.begin(), gl.end());
    std::vector<double> cn, cc;
    for (std::size_t r = 0; r < cg.size(); ++r) {
      double k = 0, t = 0;
      for (std::size_t j = 0; j < M; ++j) {
        if (r == 0 || sat<std::size_t>(gn[j]) + 1 == r) {
          k += 1;
          t += hit[j];
        }
      }
      cn.push_back(k);
      cc.push_back(k > 0 ? t / k : NA);
    }
    Val cv = vobj();
    put(cv, "group", vstrs(cg));
    put(cv, "n", vnums(cn));
    put(cv, "cover", vnums(cc));
    put(out, "cover", cv);
  }
  return true;
}
