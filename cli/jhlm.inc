// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A random intercept by REML or ML (src/hlm.cpp), for every binding that is
// not R. The design arrives as an array of rows, one number per column, which
// is how a numeric matrix is written in this interface.

bool hlmfitj(Ctx &c, Val &out) {
  Dv y;
  CK(num(c, c["y"], "y", y));
  const std::size_t n = y.n();
  const Val &xm = c["x"];
  if (xm.t != Val::ARR || xm.a.empty() || xm.a.size() != n) {
    return c.fail("`x` must be an array of %lld rows, one per value of `y`.",
                  sat<long long>(n));
  }
  const std::size_t p = xm.a[0].a.size();
  if (p == 0) return c.fail("`x` must have at least one column.");
  std::vector<double> x(n * p);
  for (std::size_t i = 0; i < n; ++i) {
    if (xm.a[i].t != Val::ARR || xm.a[i].a.size() != p) {
      return c.fail("every row of `x` must have %lld numbers.",
                    sat<long long>(p));
    }
    for (std::size_t j = 0; j < p; ++j) {
      const Val &e = xm.a[i].a[j];
      if (e.t != Val::NUM) return c.fail("`x` must be finite numbers.");
      x[i + n * j] = e.n;
    }
  }
  const Val &gm = c["grp"];
  if (gm.t != Val::ARR || gm.a.size() != n) {
    return c.fail("`grp` must carry one label per row.");
  }
  std::vector<int> g(n);
  std::vector<std::string> lv;
  for (std::size_t i = 0; i < n; ++i) {
    std::string s;
    if (!lab(gm.a[i], s)) return c.fail("`grp` must be labels.");
    const auto it = std::find(lv.begin(), lv.end(), s);
    if (it == lv.end()) {
      g[i] = static_cast<int>(lv.size());
      lv.push_back(s);
    } else {
      g[i] = static_cast<int>(it - lv.begin());
    }
  }
  bool reml = true;
  if (c.has("reml")) {
    if (c["reml"].t != Val::BOOL) return c.fail("`reml` must be TRUE or FALSE.");
    reml = c["reml"].b;
  }
  const hlm::fit f = hlm::reml(y.v.data(), x.data(), n, p, g.data(),
                               lv.size(), reml);
  if (!f.ok) {
    return c.fail(
        "the design is singular, or no variance ratio could be estimated.");
  }
  Val o = varr();
  put(o, "coefficients", vnums(f.beta));
  put(o, "se", vnums(f.se));
  put(o, "sigma_b", vnum(std::sqrt(f.lambda * f.sigma2)));
  put(o, "sigma_e", vnum(std::sqrt(f.sigma2)));
  put(o, "logLik", vnum(f.loglik));
  put(o, "n", vnum(static_cast<double>(n)));
  put(o, "ngroups", vnum(static_cast<double>(lv.size())));
  out = o;
  return true;
}
