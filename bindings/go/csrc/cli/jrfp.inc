// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// rfprd(): forecasts from a kept forest, the model that rfor(keep = TRUE)
// and rfcls(keep = TRUE) write, in R (frmdl()) or here, as one JSON object
// (format "crimlab forest", version 1; the fields are documented in
// R/rfprd.R). The trees are walked by the kernels R's predict() calls
// (lrx::bstrun for rfor, lrx::rfrun for rfcls), so the forecasts agree with
// R's to the last bit. Every index of the model is checked before a walk:
// a child lies after its parent inside its own tree, so a walk ends.

namespace jrfp {

// A field of the model: whole numbers in [lo, hi].
inline bool ints(Ctx &c, const Val &m, const char *k, long long lo, long long hi, std::vector<int> &v) {
  Dv d;
  const Val &o = col(m, k);
  v.clear();
  if (o.t == Val::ARR && o.a.empty()) return true;
  if (o.t == Val::NUL || readd(o, d) != NUM) return c.fail("`mdl$%s` must be whole numbers.", k);
  for (double e : d.v) {
    if (!std::isfinite(e) || e != std::floor(e) || e < static_cast<double>(lo) || e > static_cast<double>(hi)) {
      return c.fail("`mdl$%s` must be whole numbers from %lld to %lld.", k, lo, hi);
    }
    v.push_back(static_cast<int>(e));
  }
  return true;
}
inline bool dbls(Ctx &c, const Val &m, const char *k, std::size_t n, std::vector<double> &v) {
  Dv d;
  const Val &o = col(m, k);
  if (o.t == Val::NUL || readd(o, d) != NUM || d.n() != n) {
    return c.fail("`mdl$%s` must be %zu numbers, one per node.", k, n);
  }
  for (double e : d.v) {
    if (!std::isfinite(e)) return c.fail("`mdl$%s` must be finite numbers.", k);
  }
  v = d.v;
  return true;
}
inline bool texts(Ctx &c, const Val &o, const char *k, std::vector<std::string> &s) {
  s.clear();
  const Val *e = &o;
  Val one;
  if (o.t == Val::STR) {
    one = varr();
    one.a.push_back(o);
    e = &one;
  }
  if (e->t != Val::ARR) return c.fail("`mdl$%s` must be texts.", k);
  for (const Val &v : e->a) {
    if (v.t != Val::STR) return c.fail("`mdl$%s` must be texts.", k);
    s.push_back(v.s);
  }
  return true;
}

}  // namespace jrfp

bool rfprd(Ctx &c, Val &out) {
  using namespace jrfp;
  const Val &m = c["mdl"];
  if (m.t != Val::OBJ || col(m, "fmt").t != Val::STR || col(m, "fmt").s != "crimlab forest") {
    return c.fail("`mdl` must be a kept forest: the `mdl` of rfor() or rfcls() with `keep = TRUE`.");
  }
  const double ver = val1(col(m, "ver"));
  if (ver != 1) return c.fail("`mdl` is a forest of format version %g; this crimlab reads version 1.", ver);
  const Val &kd = col(m, "kind");
  const bool cls = kd.t == Val::STR && kd.s == "rfcls";
  if (!cls && !(kd.t == Val::STR && kd.s == "rfor")) return c.fail("`mdl$kind` must be \"rfor\" or \"rfcls\".");
  std::vector<int> pv, off, var, rgt, lft, cat, cs, lc, ncat;
  CK(ints(c, m, "p", 1, 2147483647LL, pv));
  if (pv.size() != 1) return c.fail("`mdl$p` must be one whole number.");
  const int p = pv[0];
  CK(ints(c, m, "off", 0, 2147483647LL, off));
  CK(ints(c, m, "var", -1, p - 1, var));
  const std::size_t nn = var.size();
  if (off.size() < 2 || off[0] != 0 || sat<std::size_t>(off.back()) != nn) {
    return c.fail("`mdl$off` must start at 0 and end at the number of nodes, %zu.", nn);
  }
  for (std::size_t t = 1; t < off.size(); ++t) {
    if (off[t] <= off[t - 1]) return c.fail("`mdl$off` must rise: every tree has a node.");
  }
  const int B = sat<int>(off.size() - 1);
  std::vector<double> cut, val;
  CK(dbls(c, m, "cut", nn, cut));
  CK(ints(c, m, "rgt", -1, 2147483647LL, rgt));
  if (rgt.size() != nn) return c.fail("`mdl$rgt` must have one value per node.");
  std::vector<std::string> lev, nm;
  std::vector<std::vector<std::string>> xlev(sat<std::size_t>(p));
  if (cls) {
    CK(texts(c, col(m, "lev"), "lev", lev));
    if (lev.empty()) return c.fail("`mdl$lev` must name at least one class.");
    CK(texts(c, col(m, "nm"), "nm", nm));
    if (nm.size() != sat<std::size_t>(p)) return c.fail("`mdl$nm` must name the %d columns.", p);
    CK(ints(c, m, "ncat", 0, 2147483647LL, ncat));
    if (ncat.size() != sat<std::size_t>(p)) return c.fail("`mdl$ncat` must have one value per column.");
    const Val &xl = col(m, "xlev");
    if (xl.t != Val::ARR || xl.a.size() != sat<std::size_t>(p)) {
      return c.fail("`mdl$xlev` must hold the levels of each of the %d columns.", p);
    }
    for (int j = 0; j < p; ++j) {
      const Val &e = xl.a[sat<std::size_t>(j)];
      if (!(e.t == Val::ARR && e.a.empty())) CK(texts(c, e, "xlev", xlev[sat<std::size_t>(j)]));
      if (xlev[sat<std::size_t>(j)].size() != sat<std::size_t>(ncat[sat<std::size_t>(j)])) {
        return c.fail("`mdl$xlev` must hold `mdl$ncat` levels for column %d.", j + 1);
      }
    }
    CK(ints(c, m, "cat", -1, 2147483647LL, cat));
    CK(ints(c, m, "cs", 0, 1, cs));
    CK(ints(c, m, "lc", -1, sat<long long>(lev.size()) - 1, lc));
    if (cat.size() != nn || lc.size() != nn) return c.fail("`mdl$cat` and `mdl$lc` must have one value per node.");
  } else {
    CK(ints(c, m, "lft", -1, 2147483647LL, lft));
    if (lft.size() != nn) return c.fail("`mdl$lft` must have one value per node.");
    CK(dbls(c, m, "val", nn, val));
    ncat.assign(sat<std::size_t>(p), 0);
    cat.assign(nn, -1);
  }
  // every split's children after it in its own tree; leaves with a class
  for (int t = 0; t < B; ++t) {
    for (int k = off[sat<std::size_t>(t)]; k < off[sat<std::size_t>(t) + 1]; ++k) {
      const std::size_t q = sat<std::size_t>(k);
      const int end = off[sat<std::size_t>(t) + 1];
      if (var[q] < 0) {
        if (cls && lc[q] < 0) return c.fail("`mdl`: leaf %d has no class.", k);
        continue;
      }
      const int l = cls ? k + 1 : lft[q];
      if (l <= k || l >= end || rgt[q] <= k || rgt[q] >= end) {
        return c.fail("`mdl`: node %d has a child outside its tree.", k);
      }
      if (cat[q] >= 0 &&
          static_cast<long long>(cat[q]) + ncat[sat<std::size_t>(var[q])] + 1 > static_cast<long long>(cs.size())) {
        return c.fail("`mdl`: node %d has a category split outside `mdl$cs`.", k);
      }
    }
  }
  // newx: a matrix (an array of rows), or a data frame (an object of
  // columns named `mdl$nm`, in order; text in a column of categories)
  bool anyc = false;
  for (int e : ncat) anyc = anyc || e > 0;
  const Val &nx = c["newx"];
  int nt = 0;
  std::vector<double> xv;
  if (nx.t == Val::OBJ) {
    if (nx.k.size() != sat<std::size_t>(p)) return c.fail("`newx` must have the %d columns of `x`.", p);
    for (int j = 0; j < p; ++j) {
      const std::size_t sj = sat<std::size_t>(j);
      if (!nm.empty() && nx.k[sj] != nm[sj]) return c.fail("the columns of `newx` must be those of `x`, in order.");
      const Val &v = nx.a[sj];
      const std::size_t len = vlen(v);
      if (j == 0) {
        nt = sat<int>(len);
        if (nt < 1) return c.fail("`newx` must have at least one row.");
        xv.assign(sat<std::size_t>(nt) * sat<std::size_t>(p), 0.0);
      }
      if (len != sat<std::size_t>(nt)) return c.fail("the columns of `newx` differ in length.");
      for (std::size_t i = 0; i < len; ++i) {
        const Val &e = v.t == Val::ARR ? v.a[i] : v;
        double &d = xv[i + sat<std::size_t>(nt) * sj];
        if (ncat[sj] > 0) {
          if (e.t != Val::STR) return c.fail("column `%s` of `newx` must be categories, as in `x`.", nm[sj].c_str());
          // a level the forest did not see: -1, which no split sends left
          const auto &L = xlev[sj];
          const auto f = std::find(L.begin(), L.end(), e.s);
          d = f == L.end() ? -1.0 : static_cast<double>(f - L.begin());
        } else {
          if (e.t != Val::NUM || !std::isfinite(e.n)) {
            return c.fail("`newx` must have no missing or infinite value (column %d has some).", j + 1);
          }
          d = e.n;
        }
      }
    }
  } else {
    if (anyc) return c.fail("`newx` must be a data frame with the %d columns of `x` and at least one row.", p);
    int pt = 0;
    CK(lmat(c, nx, "newx", nt, pt, xv));
    if (pt != p) return c.fail("`newx` must be a numeric matrix with the %d columns of `x` and at least one row.", p);
  }
  out = vobj();
  if (!cls) {
    // predict.rfor(): the sum of the trees' leaf values over their number
    std::vector<double> f(sat<std::size_t>(nt));
    const std::vector<int> nc(sat<std::size_t>(p), 0);
    lrx::bstrun(xv.data(), nt, nc.data(), 0.0, B, off.data(), var.data(), cut.data(), cat.data(), nullptr, lft.data(),
                rgt.data(), val.data(), f.data());
    for (double &e : f) e /= B;
    put(out, "pred", vauto(f));
    return true;
  }
  static const char *const ty[] = {"class", "vote", "clogit"};
  int tk = 0;
  CK(pickd(c, "type", ty, 3, 0, tk));
  const int K = sat<int>(lev.size());
  std::vector<double> v(sat<std::size_t>(nt) * sat<std::size_t>(K));
  lrx::rfrun(xv.data(), nt, ncat.data(), K, B, off.data(), var.data(), cut.data(), cat.data(), cs.data(), rgt.data(),
             lc.data(), v.data());
  if (tk == 0) {
    // max.col(ties.method = "first")
    std::vector<int> k(sat<std::size_t>(nt), 0);
    for (int i = 0; i < nt; ++i) {
      for (int j = 1; j < K; ++j) {
        if (v[i + sat<std::size_t>(nt) * j] > v[i + sat<std::size_t>(nt) * k[sat<std::size_t>(i)]]) k[sat<std::size_t>(i)] = j;
      }
    }
    put(out, "pred", jlrn::labs(lev, k));
  } else {
    if (tk == 2) {
      // log(pmax(v, eps)) less its row mean, the mean summed in long
      // double and divided as R's rowMeans() does, for the same bits
      for (double &e : v) e = std::log(std::fmax(e, 2.220446049250313e-16));
      for (int i = 0; i < nt; ++i) {
        long double s = 0.0L;
        for (int j = 0; j < K; ++j) s += v[i + sat<std::size_t>(nt) * j];
        s /= K;
        const double mu = static_cast<double>(s);
        for (int j = 0; j < K; ++j) v[i + sat<std::size_t>(nt) * j] -= mu;
      }
    }
    put(out, "pred", vmat(v, nt, K));
  }
  put(out, "lev", vstrs(lev));
  return true;
}
