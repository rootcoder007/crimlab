// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// gelbd() (R/gelbd.R), medpth() (R/medpth.R), cfair() (R/cfair.R),
// ldasrc() (R/ldasrc.R), fbloop() (R/fbloop.R), rcours() (R/rcours.R),
// roemer() (R/roemer.R), fdrep() (R/fdrep.R) and ladrbd() (R/ladrbd.R)
// for clab_jrun(): the R code in C++, with its checks in its words.
// Differences from R, by design:
//  - labels are sorted numerically when all are numbers, otherwise byte by
//    byte (R sorts text in its locale; JSON has no factors);
//  - a list of label vectors (intersections) is not taken: give one vector;
//  - the bootstraps (nboot above 0) are not here: they draw from R's
//    generator, which the command line does not have; they are refused;
//  - fbloop() draws from the package's xorshift64* stream: its runs follow
//    the same model as R's but not the same draws;
//  - cfair() takes the score as coefficients only (no R function).
// Included after jx.inc (Frame, vlen, vobj, codes) and jsar.inc.

namespace vr {

// Labels with missing values (code -1), levels sorted as described above.
struct Fml {
  std::vector<std::string> lev;
  std::vector<int> code;
  int g() const { return sat<int>(lev.size()); }
};

inline bool fmlab(Ctx &c, const Val &o, const char *nm, std::size_t n, Fml &L) {
  L = Fml();
  std::vector<const Val *> e;
  if (o.t == Val::ARR) {
    for (const Val &v : o.a) e.push_back(&v);
  } else if (o.t == Val::NUM || o.t == Val::STR || o.t == Val::BOOL) {
    e.push_back(&o);
  } else {
    return c.fail("`%s` must be labels (text, numbers or a factor).", nm);
  }
  if (e.size() != n) return c.fail("`%s` must have one value per row (%d), not %d.", nm, sat<int>(n), sat<int>(e.size()));
  bool allnum = true;
  std::vector<std::string> s(n);
  std::vector<double> x(n, 0.0);
  std::vector<int> idx;
  for (std::size_t i = 0; i < n; ++i) {
    const Val &v = *e[i];
    if (v.t == Val::NUL) continue;
    if (!lab(v, s[i])) return c.fail("`%s` must be labels (text, numbers or a factor).", nm);
    if (v.t == Val::NUM) x[i] = v.n;
    else allnum = false;
    idx.push_back(sat<int>(i));
  }
  std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
    const std::size_t ia = sat<std::size_t>(a), ib = sat<std::size_t>(b);
    return allnum ? x[ia] < x[ib] : std::strcmp(s[ia].c_str(), s[ib].c_str()) < 0;
  });
  std::map<std::string, int> m;
  for (int i : idx) {
    const std::string &t = s[sat<std::size_t>(i)];
    if (m.find(t) == m.end()) {
      m.emplace(t, L.g());
      L.lev.push_back(t);
    }
  }
  L.code.assign(n, -1);
  for (int i : idx) L.code[sat<std::size_t>(i)] = m[s[sat<std::size_t>(i)]];
  return true;
}

// Only the levels that occur among the rows kept, recoded in order.
inline void fmdrop(Fml &L, const std::vector<char> &keep) {
  std::vector<int> use(L.lev.size(), 0);
  for (std::size_t i = 0; i < L.code.size(); ++i) {
    if (keep[i] && L.code[i] >= 0) use[sat<std::size_t>(L.code[i])] = 1;
  }
  std::vector<int> nw(L.lev.size(), -1);
  std::vector<std::string> lv;
  for (std::size_t k = 0; k < use.size(); ++k) {
    if (use[k]) {
      nw[k] = sat<int>(lv.size());
      lv.push_back(L.lev[k]);
    }
  }
  std::vector<int> cd;
  for (std::size_t i = 0; i < L.code.size(); ++i) {
    if (keep[i]) cd.push_back(L.code[i] < 0 ? -1 : nw[sat<std::size_t>(L.code[i])]);
  }
  L.lev = lv;
  L.code = cd;
}

// .fmref(): NULL gives 0; a label or a position from 1.
inline bool fmref(Ctx &c, const char *nm, const std::vector<std::string> &lev, int &k) {
  k = 0;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
  std::string t;
  if (e.t == Val::ARR || e.t == Val::OBJ || !lab(e, t)) return c.fail("`%s` must be one label or position.", nm);
  for (std::size_t j = 0; j < lev.size(); ++j) {
    if (lev[j] == t) {
      k = sat<int>(j);
      return true;
    }
  }
  if (e.t == Val::NUM && e.n == std::floor(e.n) && e.n >= 1 && e.n <= static_cast<double>(lev.size())) {
    k = sat<int>(e.n) - 1;
    return true;
  }
  return c.fail("`%s` names no group: %s.", nm, t.c_str());
}

// .fmnum(): numbers, null and non-finite values missing (NaN), n of them.
inline bool fmnum(Ctx &c, const Val &o, const char *nm, std::size_t n, std::vector<double> &v) {
  v.clear();
  std::vector<const Val *> e;
  if (o.t == Val::ARR) {
    for (const Val &x : o.a) e.push_back(&x);
  } else if (o.t != Val::OBJ && o.t != Val::NUL) {
    e.push_back(&o);
  } else if (o.t == Val::OBJ) {
    for (const Val &x : o.a) e.push_back(&x);
  } else {
    return c.fail("`%s` must be numeric.", nm);
  }
  for (const Val *x : e) {
    double d = 0.0;
    if (x->t == Val::NUM) d = x->n;
    else if (x->t == Val::BOOL) d = x->b ? 1.0 : 0.0;
    else if (x->t == Val::NUL || snum(*x, d)) d = x->t == Val::NUL ? NaN : d;
    else return c.fail("`%s` must be numeric.", nm);
    v.push_back(std::isfinite(d) ? d : NaN);
  }
  if (v.size() != n) return c.fail("`%s` must have one value per row (%d), not %d.", nm, sat<int>(n), sat<int>(v.size()));
  return true;
}

// .fmmat(): a numeric matrix (column-major), names and input column of
// each matrix column; with fac, text columns become indicators.
struct Fmm {
  std::size_t n = 0;
  std::vector<double> v;
  std::vector<std::string> nm, var;
  std::size_t p() const { return nm.size(); }
  double at(std::size_t i, std::size_t j) const { return v[j * n + i]; }
  void add(const std::string &a, const std::string &b, const std::vector<double> &x) {
    nm.push_back(a);
    var.push_back(b);
    v.insert(v.end(), x.begin(), x.end());
  }
};

inline bool fmcol(Ctx &c, const Val &col, const std::string &cn, const char *what, std::size_t n, bool fac, Fmm &M) {
  bool txt = false;
  const std::size_t m = vlen(col);
  if (m != n) return c.fail("`%s` must have one row per case (%d), not %d.", what, sat<int>(n), sat<int>(m));
  auto chk = [&](const Val &e) {
    if (e.t == Val::STR) txt = true;
    else if (e.t == Val::ARR || e.t == Val::OBJ) txt = true;
  };
  if (col.t == Val::ARR) {
    for (const Val &e : col.a) chk(e);
  } else {
    chk(col);
  }
  if (!txt) {
    std::vector<double> x;
    CK(fmnum(c, col, cn.c_str(), n, x));
    M.add(cn, cn, x);
    return true;
  }
  if (!fac) return c.fail("`%s`: column `%s` must be numeric.", what, cn.c_str());
  Fml L;
  CK(fmlab(c, col, cn.c_str(), n, L));
  for (int k = 1; k < L.g(); ++k) {
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) x[i] = L.code[i] < 0 ? NaN : (L.code[i] == k ? 1.0 : 0.0);
    M.add(cn + L.lev[sat<std::size_t>(k)], cn, x);
  }
  return true;
}

inline bool fmmat(Ctx &c, const Val &o, const char *what, std::size_t n, bool fac, Fmm &M) {
  M = Fmm();
  M.n = n;
  if (o.t == Val::NUL) return true;
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.k.size(); ++j) CK(fmcol(c, o.a[j], o.k[j], what, n, fac, M));
    return true;
  }
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    const std::size_t p = o.a[0].a.size();
    if (o.a.size() != n) return c.fail("`%s` must have one row per case (%d), not %d.", what, sat<int>(n), sat<int>(o.a.size()));
    for (std::size_t j = 0; j < p; ++j) {
      std::vector<double> x(n);
      for (std::size_t i = 0; i < n; ++i) {
        const Val &r = o.a[i];
        if (r.t != Val::ARR || r.a.size() != p) return c.fail("`%s` must be a vector, a matrix or a data frame.", what);
        const Val &e = r.a[j];
        double d = NaN;
        if (e.t == Val::NUM) d = e.n;
        else if (e.t == Val::BOOL) d = e.b;
        else if (e.t != Val::NUL && !snum(e, d)) return c.fail("`%s`: column `V%d` must be numeric.", what, sat<int>(j + 1));
        x[i] = std::isfinite(d) ? d : NaN;
      }
      const std::string cn = "V" + std::to_string(j + 1);
      M.add(cn, cn, x);
    }
    return true;
  }
  return fmcol(c, o, what, what, n, fac, M);
}

// .fmlev(): level, one number strictly between 0 and 1 (0.95 by default).
inline bool fmlev(Ctx &c, double &lv) {
  lv = 0.95;
  if (!c.has("level")) return true;
  lv = val1(c["level"]);
  if (!(lv > 0 && lv < 1)) return c.fail("`level` must be between 0 and 1.");
  return true;
}

// The bootstraps draw from R's generator: not here.
inline bool fmnoboot(Ctx &c) {
  if (!c.has("nboot")) return true;
  const double b = val1(c["nboot"]);
  if (b == 0) return true;
  return c.fail("the bootstrap (`nboot` above 0) draws from R's generator: use the R package for it.");
}

inline bool fmflag(Ctx &c, const char *nm, bool &b) {
  b = false;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
  if (e.t != Val::BOOL) return c.fail("`%s` must be TRUE or FALSE.", nm);
  b = e.b;
  return true;
}

// .ckarg(): one of the choices, matched partially (the first when left
// out), refused in R's words.
inline bool fmarg(Ctx &c, const char *nm, const char *const *opt, int n, int &k) {
  k = 0;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  int hit = -1, cnt = 0;
  if (o.t == Val::STR) {
    for (int j = 0; j < n; ++j) {
      if (o.s == opt[j]) {
        k = j;
        return true;
      }
      if (std::strncmp(opt[j], o.s.c_str(), o.s.size()) == 0 && !o.s.empty()) {
        hit = j;
        ++cnt;
      }
    }
    if (cnt == 1) {
      k = hit;
      return true;
    }
  }
  std::string all;
  for (int j = 0; j < n; ++j) all += std::string(j ? ", \"" : "\"") + opt[j] + "\"";
  std::string got;
  if (o.t == Val::STR) got = "\"" + o.s + "\"";
  else if (!lab(o, got)) got = "?";
  return c.fail("`%s` must be one of %s, not %s.", nm, all.c_str(), got.c_str());
}

// Weighted least squares with R's qr() (LINPACK dqrdc2, tolerance 1e-9):
// a column it moves to the end is collinear with the others and refused
// by name. b, e, A = (X'WX)^{-1} (q x q) and psi (n x q, column-major).
struct Fols {
  std::vector<double> b, e, A, psi;
};

inline bool fmols(Ctx &c, const std::vector<double> &y, const std::vector<double> &X, const std::vector<std::string> &nm,
                  std::size_t n, std::size_t q, const std::vector<double> &w, Fols &F) {
  std::vector<double> x(n * q), ys(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double s = std::sqrt(w[i]);
    ys[i] = y[i] * s;
    for (std::size_t j = 0; j < q; ++j) x[j * n + i] = X[j * n + i] * s;
  }
  auto nrm = [&](std::size_t j, std::size_t from) {
    double s = 0.0, scale = 0.0;
    for (std::size_t i = from; i < n; ++i) scale = std::max(scale, std::fabs(x[j * n + i]));
    if (scale == 0.0) return 0.0;
    for (std::size_t i = from; i < n; ++i) {
      const double t = x[j * n + i] / scale;
      s += t * t;
    }
    return scale * std::sqrt(s);
  };
  std::vector<double> qraux(q), work(q);
  std::vector<std::size_t> piv(q);
  for (std::size_t j = 0; j < q; ++j) {
    piv[j] = j;
    qraux[j] = nrm(j, 0);
    work[j] = qraux[j] == 0.0 ? 1.0 : qraux[j];
  }
  std::size_t k = q + 1;  // as dqrdc2, from 1
  const std::size_t lup = std::min(n, q);
  const double tol = 1e-9;
  for (std::size_t l = 0; l < lup; ++l) {
    while (l + 1 < k && qraux[l] < work[l] * tol) {
      const double qa = qraux[l], wk = work[l];
      const std::size_t pv = piv[l];
      std::vector<double> col(x.begin() + static_cast<std::ptrdiff_t>(l * n),
                              x.begin() + static_cast<std::ptrdiff_t>((l + 1) * n));
      for (std::size_t j = l; j + 1 < q; ++j) {
        std::copy(x.begin() + static_cast<std::ptrdiff_t>((j + 1) * n), x.begin() + static_cast<std::ptrdiff_t>((j + 2) * n),
                  x.begin() + static_cast<std::ptrdiff_t>(j * n));
        qraux[j] = qraux[j + 1];
        work[j] = work[j + 1];
        piv[j] = piv[j + 1];
      }
      std::copy(col.begin(), col.end(), x.begin() + static_cast<std::ptrdiff_t>((q - 1) * n));
      qraux[q - 1] = qa;
      work[q - 1] = wk;
      piv[q - 1] = pv;
      k -= 1;
    }
    if (l + 1 == n) break;
    double nx = nrm(l, l);
    if (nx == 0.0) continue;
    if (x[l * n + l] != 0.0) nx = std::copysign(nx, x[l * n + l]);
    for (std::size_t i = l; i < n; ++i) x[l * n + i] /= nx;
    x[l * n + l] += 1.0;
    for (std::size_t j = l + 1; j < q; ++j) {
      double t = 0.0;
      for (std::size_t i = l; i < n; ++i) t -= x[l * n + i] * x[j * n + i];
      t /= x[l * n + l];
      for (std::size_t i = l; i < n; ++i) x[j * n + i] += t * x[l * n + i];
      if (qraux[j] == 0.0) continue;
      double tt = 1.0 - std::pow(std::fabs(x[j * n + l]) / qraux[j], 2);
      tt = std::max(tt, 0.0);
      if (std::fabs(tt) < 1e-6) {
        qraux[j] = nrm(j, l + 1);
      } else {
        qraux[j] *= std::sqrt(tt);
      }
    }
    qraux[l] = x[l * n + l];
    x[l * n + l] = -nx;
  }
  const std::size_t rank = std::min(k - 1, n);
  if (rank < q) {
    std::string s;
    for (std::size_t j = rank; j < q; ++j) s += (j > rank ? ", `" : "`") + nm[piv[j]] + "`";
    const bool pl = q - rank > 1;
    return c.fail("the column%s %s %s collinear with the others: drop %s.", pl ? "s" : "", s.c_str(), pl ? "are" : "is",
                  pl ? "them" : "it");
  }
  // Q'y, then R b = Q'y
  for (std::size_t l = 0; l < std::min(lup, n - 1); ++l) {
    if (qraux[l] == 0.0) continue;
    const double d = x[l * n + l];
    x[l * n + l] = qraux[l];
    double t = 0.0;
    for (std::size_t i = l; i < n; ++i) t -= x[l * n + i] * ys[i];
    t /= x[l * n + l];
    for (std::size_t i = l; i < n; ++i) ys[i] += t * x[l * n + i];
    x[l * n + l] = d;
  }
  F.b.assign(q, 0.0);
  for (std::size_t jj = q; jj-- > 0;) {
    double s = ys[jj];
    for (std::size_t m = jj + 1; m < q; ++m) s -= x[m * n + jj] * F.b[m];
    F.b[jj] = s / x[jj * n + jj];
  }
  // R^{-1}, then A = R^{-1} R^{-T}
  std::vector<double> Ri(q * q, 0.0);
  for (std::size_t j = 0; j < q; ++j) {
    Ri[j * q + j] = 1.0 / x[j * n + j];
    for (std::size_t i = j; i-- > 0;) {
      double s = 0.0;
      for (std::size_t m = i + 1; m <= j; ++m) s += x[m * n + i] * Ri[j * q + m];
      Ri[j * q + i] = -s / x[i * n + i];
    }
  }
  F.A.assign(q * q, 0.0);
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j < q; ++j) {
      double s = 0.0;
      for (std::size_t m = std::max(i, j); m < q; ++m) s += Ri[m * q + i] * Ri[m * q + j];
      F.A[j * q + i] = s;
    }
  }
  F.e.assign(n, 0.0);
  F.psi.assign(n * q, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    double f = 0.0;
    for (std::size_t j = 0; j < q; ++j) f += X[j * n + i] * F.b[j];
    F.e[i] = y[i] - f;
    for (std::size_t j = 0; j < q; ++j) {
      double s = 0.0;
      for (std::size_t m = 0; m < q; ++m) s += F.A[j * q + m] * X[m * n + i];
      F.psi[j * n + i] = s * w[i] * F.e[i];
    }
  }
  return true;
}

// Normal interval and two-sided p.
inline void fmci(double est, double se, double z, double *o) {
  o[0] = est;
  o[1] = se;
  o[2] = est - z * se;
  o[3] = est + z * se;
  o[4] = 2.0 * clab_pnorm(-std::fabs(est / se));
}

inline double fmz(double lv) { return qnorm((1.0 + lv) / 2.0); }

// Rows missing in any input: refused unless narm.
inline bool fmbad(Ctx &c, const std::vector<char> &bad, bool narm, const char *what = "cases") {
  int nb = 0;
  for (char b : bad) nb += b != 0;
  if (nb > 0 && !narm) return c.fail("%d %s have missing values: `narm = TRUE` drops them.", nb, what);
  return true;
}

// ---- gelbd ---------------------------------------------------------------

struct Gbd {
  std::vector<double> y, w, Z, X2;
  std::vector<std::string> zn, xn, glev, blev;
  std::vector<int> blk, cl;
  std::size_t n = 0, nz = 0, nx = 0, nd = 0;
  int ncl = 0;
};

inline bool gbfit(Ctx &c, const Gbd &d, std::vector<double> &est, std::vector<double> &se, std::vector<double> &Gam,
                  std::vector<double> &gam) {
  const std::size_t n = d.n, nz = d.nz, nx = d.nx, nd = d.nd, nb = d.blev.size();
  Fols fb, ff;
  CK(fmols(c, d.y, d.Z, d.zn, n, nz, d.w, fb));
  std::vector<double> X(d.Z);
  X.insert(X.end(), d.X2.begin(), d.X2.end());
  std::vector<std::string> xn(d.zn);
  xn.insert(xn.end(), d.xn.begin(), d.xn.end());
  CK(fmols(c, d.y, X, xn, n, nz + nx, d.w, ff));
  // Bz = A_Z Z'W X2 (nz x nx); U = X2 - Z Bz
  std::vector<double> Bz(nz * nx, 0.0), U(d.X2);
  for (std::size_t j = 0; j < nx; ++j) {
    std::vector<double> zw(nz, 0.0);
    for (std::size_t m = 0; m < nz; ++m) {
      for (std::size_t i = 0; i < n; ++i) zw[m] += d.Z[m * n + i] * d.w[i] * d.X2[j * n + i];
    }
    for (std::size_t r = 0; r < nz; ++r) {
      double s = 0.0;
      for (std::size_t m = 0; m < nz; ++m) s += fb.A[m * nz + r] * zw[m];
      Bz[j * nz + r] = s;
    }
    for (std::size_t i = 0; i < n; ++i) {
      double s = 0.0;
      for (std::size_t m = 0; m < nz; ++m) s += d.Z[m * n + i] * Bz[j * nz + m];
      U[j * n + i] -= s;
    }
  }
  Gam.assign(nd * nx, 0.0);
  for (std::size_t j = 0; j < nx; ++j) {
    for (std::size_t g = 0; g < nd; ++g) Gam[j * nd + g] = Bz[j * nz + 1 + g];
  }
  gam.assign(nx, 0.0);
  for (std::size_t j = 0; j < nx; ++j) gam[j] = ff.b[nz + j];
  // Pd = (Z w) A_Z, the D columns
  std::vector<double> Pd(n * nd, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t g = 0; g < nd; ++g) {
      double s = 0.0;
      for (std::size_t m = 0; m < nz; ++m) s += d.Z[m * n + i] * d.w[i] * fb.A[(1 + g) * nz + m];
      Pd[g * n + i] = s;
    }
  }
  const std::size_t K = 3 * nd + nd * nb;
  est.assign(K, 0.0);
  std::vector<double> P(n * K, 0.0);
  for (std::size_t g = 0; g < nd; ++g) {
    est[g] = fb.b[1 + g];
    est[nd + g] = ff.b[1 + g];
    for (std::size_t i = 0; i < n; ++i) {
      P[g * n + i] = fb.psi[(1 + g) * n + i];
      P[(nd + g) * n + i] = ff.psi[(1 + g) * n + i];
    }
  }
  for (std::size_t k = 0; k < nb; ++k) {
    for (std::size_t j = 0; j < nx; ++j) {
      if (d.blk[j] != sat<int>(k)) continue;
      for (std::size_t g = 0; g < nd; ++g) {
        const std::size_t col = 3 * nd + k * nd + g;
        est[col] += Gam[j * nd + g] * gam[j];
        for (std::size_t i = 0; i < n; ++i) {
          P[col * n + i] += Pd[g * n + i] * (U[j * n + i] * gam[j]) + ff.psi[(nz + j) * n + i] * Gam[j * nd + g];
        }
      }
    }
  }
  for (std::size_t k = 0; k < nb; ++k) {
    for (std::size_t g = 0; g < nd; ++g) {
      const std::size_t col = 3 * nd + k * nd + g;
      est[2 * nd + g] += est[col];
      for (std::size_t i = 0; i < n; ++i) P[(2 * nd + g) * n + i] += P[col * n + i];
    }
  }
  const double q = static_cast<double>(nz + nx), dn = static_cast<double>(n);
  double cc = dn / (dn - q);
  se.assign(K, 0.0);
  if (d.cl.empty()) {
    for (std::size_t k = 0; k < K; ++k) {
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) s += P[k * n + i] * P[k * n + i];
      se[k] = std::sqrt(cc * s);
    }
  } else {
    const double G = d.ncl;
    cc = G / (G - 1) * (dn - 1) / (dn - q);
    for (std::size_t k = 0; k < K; ++k) {
      std::vector<double> s(sat<std::size_t>(d.ncl), 0.0);
      for (std::size_t i = 0; i < n; ++i) s[sat<std::size_t>(d.cl[i])] += P[k * n + i];
      double t = 0.0;
      for (double v : s) t += v * v;
      se[k] = std::sqrt(cc * t);
    }
  }
  return true;
}

bool gelbd(Ctx &c, Val &out) {
  CK(fmnoboot(c));
  double lv;
  CK(fmlev(c, lv));
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  const std::size_t n0 = vlen(c["y"]);
  if (n0 == 0) return c.fail("`y` must have at least one value.");
  std::vector<double> y, w(n0, 1.0);
  CK(fmnum(c, c["y"], "y", n0, y));
  Fml g;
  CK(fmlab(c, c["grp"], "grp", n0, g));
  Fmm X2, K;
  CK(fmmat(c, c["x"], "x", n0, true, X2));
  if (X2.p() == 0) return c.fail("`x` must have at least one column.");
  CK(fmmat(c, c["keep"], "keep", n0, true, K));
  if (c.has("w")) {
    CK(fmnum(c, c["w"], "w", n0, w));
    for (double v : w) {
      if (v < 0) return c.fail("`w` must be 0 or more.");
    }
  }
  Fml cl;
  const bool hcl = c.has("clus");
  if (hcl) CK(fmlab(c, c["clus"], "clus", n0, cl));
  std::vector<char> bad(n0, 0), keep(n0, 1);
  for (std::size_t i = 0; i < n0; ++i) {
    bool b = std::isnan(y[i]) || g.code[i] < 0 || std::isnan(w[i]) || (hcl && cl.code[i] < 0);
    for (std::size_t j = 0; j < X2.p(); ++j) b = b || std::isnan(X2.at(i, j));
    for (std::size_t j = 0; j < K.p(); ++j) b = b || std::isnan(K.at(i, j));
    bad[i] = b;
    keep[i] = !b;
  }
  CK(fmbad(c, bad, narm));
  fmdrop(g, keep);
  if (g.g() < 2) return c.fail("`grp` must hold at least two groups.");
  int b0;
  CK(fmref(c, "base", g.lev, b0));
  // blocks
  std::vector<std::string> uv;
  for (const std::string &v : X2.var) {
    if (std::find(uv.begin(), uv.end(), v) == uv.end()) uv.push_back(v);
  }
  Gbd d;
  if (!c.has("blocks")) {
    d.blev = uv;
  } else {
    const Val &B = c["blocks"];
    if (B.t != Val::OBJ) return c.fail("`blocks` must be a named list of column names of `x`.");
    std::vector<std::string> seen;
    for (std::size_t k = 0; k < B.k.size(); ++k) {
      std::vector<std::string> s;
      if (B.k[k].empty() || !labs(B.a[k], s)) return c.fail("`blocks` must be a named list of column names of `x`.");
      for (const std::string &t : s) {
        if (std::find(uv.begin(), uv.end(), t) == uv.end()) return c.fail("`blocks` names no column `%s` of `x`.", t.c_str());
        if (std::find(seen.begin(), seen.end(), t) != seen.end()) {
          return c.fail("`blocks`: column `%s` is in more than one block.", t.c_str());
        }
        seen.push_back(t);
      }
    }
    for (const std::string &t : uv) {
      if (std::find(seen.begin(), seen.end(), t) == seen.end()) return c.fail("`blocks`: column `%s` is in no block.", t.c_str());
    }
    d.blev = B.k;
  }
  std::vector<std::string> map(uv.size());
  if (!c.has("blocks")) {
    map = uv;
  } else {
    const Val &B = c["blocks"];
    for (std::size_t k = 0; k < B.k.size(); ++k) {
      std::vector<std::string> s;
      labs(B.a[k], s);
      for (const std::string &t : s) map[sat<std::size_t>(std::find(uv.begin(), uv.end(), t) - uv.begin())] = B.k[k];
    }
  }
  for (const std::string &v : X2.var) {
    const std::string &bn = map[sat<std::size_t>(std::find(uv.begin(), uv.end(), v) - uv.begin())];
    d.blk.push_back(sat<int>(std::find(d.blev.begin(), d.blev.end(), bn) - d.blev.begin()));
  }
  // the kept rows
  std::size_t n = 0;
  for (char k : keep) n += k != 0;
  d.n = n;
  d.nd = g.lev.size() - 1;
  d.zn.push_back("(const)");
  d.Z.assign(n, 1.0);
  for (int l = 0; l < g.g(); ++l) {
    if (l == b0) continue;
    d.zn.push_back("grp=" + g.lev[sat<std::size_t>(l)]);
    for (std::size_t i = 0; i < n; ++i) d.Z.push_back(g.code[i] == l ? 1.0 : 0.0);
    d.glev.push_back(g.lev[sat<std::size_t>(l)]);
  }
  for (std::size_t j = 0; j < K.p(); ++j) {
    d.zn.push_back(K.nm[j]);
    for (std::size_t i = 0; i < n0; ++i) {
      if (keep[i]) d.Z.push_back(K.at(i, j));
    }
  }
  for (std::size_t j = 0; j < X2.p(); ++j) {
    d.xn.push_back(X2.nm[j]);
    for (std::size_t i = 0; i < n0; ++i) {
      if (keep[i]) d.X2.push_back(X2.at(i, j));
    }
  }
  d.nz = d.zn.size();
  d.nx = d.xn.size();
  for (std::size_t i = 0; i < n0; ++i) {
    if (!keep[i]) continue;
    d.y.push_back(y[i]);
    d.w.push_back(w[i]);
  }
  if (hcl) {
    fmdrop(cl, keep);
    d.cl = cl.code;
    d.ncl = cl.g();
  }
  std::vector<double> est, se, Gam, gam;
  CK(gbfit(c, d, est, se, Gam, gam));
  const double z = fmz(lv);
  const std::size_t nd = d.nd, nb = d.blev.size();
  Frame gp;
  std::vector<double> col[9];
  for (std::size_t g2 = 0; g2 < nd; ++g2) {
    double o[5];
    fmci(est[2 * nd + g2], se[2 * nd + g2], z, o);
    col[0].push_back(est[g2]);
    col[1].push_back(se[g2]);
    col[2].push_back(est[nd + g2]);
    col[3].push_back(se[nd + g2]);
    for (int k = 0; k < 5; ++k) col[4 + k].push_back(o[k]);
  }
  gp.str("group", d.glev);
  static const char *const gnm[] = {"base", "basese", "full", "fullse", "diff", "se", "lo", "hi", "p"};
  for (int k = 0; k < 9; ++k) gp.num(gnm[k], col[k]);
  Frame pt;
  std::vector<std::string> pg, pb;
  std::vector<double> pc[6];
  for (std::size_t g2 = 0; g2 < nd; ++g2) {
    for (std::size_t k = 0; k < nb; ++k) {
      const std::size_t j = 3 * nd + k * nd + g2;
      double o[5];
      fmci(est[j], se[j], z, o);
      pg.push_back(d.glev[g2]);
      pb.push_back(d.blev[k]);
      for (int m = 0; m < 5; ++m) pc[m].push_back(o[m]);
      pc[5].push_back(est[j] / est[2 * nd + g2]);
    }
  }
  pt.str("group", pg);
  pt.str("block", pb);
  static const char *const pnm[] = {"delta", "se", "lo", "hi", "p", "share"};
  for (int k = 0; k < 6; ++k) pt.num(pnm[k], pc[k]);
  Val cf = varr();
  for (std::size_t j = 0; j < d.nx; ++j) put(cf, d.xn[j].c_str(), vnum(gam[j]));
  int nbad = 0;
  for (char b : bad) nbad += b != 0;
  put(out, "gap", gp.o);
  put(out, "parts", pt.o);
  put(out, "aux", vmat(Gam, sat<int>(nd), sat<int>(d.nx)));
  put(out, "coef", cf);
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "ndrop", vnum(nbad));
  put(out, "base", vstr(g.lev[sat<std::size_t>(b0)]));
  put(out, "vce", vstr(hcl ? "cluster" : "hc1"));
  put(out, "nboot", vnum(0));
  put(out, "nfail", vnum(0));
  return true;
}

// ---- medpth --------------------------------------------------------------

struct Mdp {
  std::vector<double> y, w, m;
  std::vector<int> a, mc, s;
  std::vector<std::string> alev, mlev, slev, mv;
  std::vector<double> mvn, X;
  std::vector<std::string> xn;
  int r = 0;
  bool plug = true;
};

// One effect: est and influence rows (se = sqrt(sum P^2)).
struct Mde {
  double est = NA;
  std::vector<double> P;
};

inline void mdplug(Ctx &c, const Mdp &d, std::vector<std::string> &gl, std::vector<std::string> &el,
                   std::vector<std::string> &ml, std::vector<Mde> &ef, Frame &cells) {
  const std::size_t n = d.y.size(), G = d.alev.size(), K = d.mlev.size(), S = d.slev.size();
  double N = 0.0;
  for (double v : d.w) N += v;
  std::vector<double> W(G * K * S, 0.0), Sy(G * K * S, 0.0);
  auto id = [&](std::size_t a, std::size_t m, std::size_t s) { return a + G * m + G * K * s; };
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = id(sat<std::size_t>(d.a[i]), sat<std::size_t>(d.mc[i]), sat<std::size_t>(d.s[i]));
    W[k] += d.w[i];
    Sy[k] += d.w[i] * d.y[i];
  }
  std::vector<double> mu(G * K * S), Was(G * S, 0.0), Ws(S, 0.0), pm(G * K * S);
  for (std::size_t k = 0; k < W.size(); ++k) mu[k] = Sy[k] / W[k];
  for (std::size_t a = 0; a < G; ++a) {
    for (std::size_t s = 0; s < S; ++s) {
      for (std::size_t m = 0; m < K; ++m) Was[a + G * s] += W[id(a, m, s)];
      Ws[s] += Was[a + G * s];
    }
  }
  for (std::size_t a = 0; a < G; ++a) {
    for (std::size_t m = 0; m < K; ++m) {
      for (std::size_t s = 0; s < S; ++s) pm[id(a, m, s)] = W[id(a, m, s)] / Was[a + G * s];
    }
  }
  auto Pas = [&](std::size_t a, std::size_t s) { return Was[a + G * s] / Ws[s]; };
  std::vector<std::string> miss;
  auto psi = [&](std::size_t g, std::size_t h) {
    Mde e;
    std::vector<double> th(S);
    bool ok = true;
    for (std::size_t k = 0; k < S; ++k) {
      if (!(Was[h + G * k] > 0) || !(Was[g + G * k] > 0)) {
        ok = false;
        th[k] = NaN;
        continue;
      }
      double t = 0.0;
      for (std::size_t m = 0; m < K; ++m) {
        if (pm[id(h, m, k)] > 0) t += mu[id(g, m, k)] * pm[id(h, m, k)];
      }
      th[k] = t;
      if (std::isnan(t)) ok = false;
    }
    if (!ok) {
      for (std::size_t k = 0; k < S; ++k) {
        for (std::size_t m = 0; m < K; ++m) {
          const double p = pm[id(h, m, k)];
          if (!(Was[h + G * k] > 0) || ((p > 0 || std::isnan(p)) && !(W[id(g, m, k)] > 0))) {
            miss.push_back("a = " + d.alev[g] + ", m = " + d.mlev[m] + ", x = " + d.slev[k]);
          }
        }
      }
      e.P.assign(n, NA);
      return e;
    }
    double P = 0.0;
    for (std::size_t k = 0; k < S; ++k) P += Ws[k] / N * th[k];
    e.est = P;
    e.P.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t ai = sat<std::size_t>(d.a[i]), mi = sat<std::size_t>(d.mc[i]), si = sat<std::size_t>(d.s[i]);
      double f = th[si] - P;
      if (ai == g) f += pm[id(h, mi, si)] / (Pas(g, si) * pm[id(g, mi, si)]) * (d.y[i] - mu[id(g, mi, si)]);
      if (ai == h) f += (mu[id(g, mi, si)] - th[si]) / Pas(h, si);
      e.P[i] = std::sqrt(d.w[i]) * f / N;
    }
    return e;
  };
  auto cde = [&](std::size_t g, std::size_t h, std::size_t j) {
    Mde e;
    bool ok = true;
    for (std::size_t k = 0; k < S; ++k) {
      if (!(W[id(g, j, k)] > 0 && W[id(h, j, k)] > 0)) {
        ok = false;
        miss.push_back("a = " + d.alev[g] + " or " + d.alev[h] + ", m = " + d.mlev[j] + ", x = " + d.slev[k]);
      }
    }
    if (!ok) {
      e.P.assign(n, NA);
      return e;
    }
    std::vector<double> dk(S);
    double E = 0.0;
    for (std::size_t k = 0; k < S; ++k) {
      dk[k] = mu[id(g, j, k)] - mu[id(h, j, k)];
      E += Ws[k] / N * dk[k];
    }
    e.est = E;
    e.P.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t ai = sat<std::size_t>(d.a[i]), mi = sat<std::size_t>(d.mc[i]), si = sat<std::size_t>(d.s[i]);
      double f = dk[si] - E;
      if (mi == j && ai == g) f += (d.y[i] - mu[id(g, j, si)]) / (Pas(g, si) * pm[id(g, j, si)]);
      if (mi == j && ai == h) f -= (d.y[i] - mu[id(h, j, si)]) / (Pas(h, si) * pm[id(h, j, si)]);
      e.P[i] = std::sqrt(d.w[i]) * f / N;
    }
    return e;
  };
  auto dif = [&](const Mde &u, const Mde &v) {
    Mde e;
    if (isna(u.est) || isna(v.est)) {
      e.P.assign(n, NA);
      return e;
    }
    e.est = u.est - v.est;
    e.P.resize(n);
    for (std::size_t i = 0; i < n; ++i) e.P[i] = u.P[i] - v.P[i];
    return e;
  };
  static const char *const nm[] = {"te", "nde0", "nie1", "nde1", "nie0", "int"};
  const std::size_t r = sat<std::size_t>(d.r);
  for (std::size_t g = 0; g < G; ++g) {
    if (g == r) continue;
    const Mde p11 = psi(g, g), p10 = psi(g, r), p01 = psi(r, g), p00 = psi(r, r);
    std::vector<Mde> e = {dif(p11, p00), dif(p10, p00), dif(p11, p10), dif(p11, p01), dif(p01, p00)};
    e.push_back(dif(e[3], e[1]));
    for (const std::string &v : d.mv) {
      e.push_back(cde(g, r, sat<std::size_t>(std::find(d.mlev.begin(), d.mlev.end(), v) - d.mlev.begin())));
    }
    for (std::size_t k = 0; k < e.size(); ++k) {
      gl.push_back(d.alev[g]);
      el.push_back(k < 6 ? nm[k] : "cde");
      ml.push_back(k < 6 ? std::string() : d.mv[k - 6]);
      ef.push_back(e[k]);
    }
  }
  if (!miss.empty()) {
    std::vector<std::string> u;
    for (const std::string &s : miss) {
      if (std::find(u.begin(), u.end(), s) == u.end()) u.push_back(s);
    }
    std::string t;
    for (std::size_t k = 0; k < u.size(); ++k) t += (k ? ", " : "") + u[k];
    c.warn.push_back("medpth: no one in the cells " + t + ": the effects that need them are NA");
  }
  // cells with people, in R's which(arr.ind = TRUE) order (first index fastest)
  std::vector<std::string> ca, cm, cx;
  std::vector<double> cw, cmu, csh;
  for (std::size_t s = 0; s < S; ++s) {
    for (std::size_t m = 0; m < K; ++m) {
      for (std::size_t a = 0; a < G; ++a) {
        const std::size_t k = id(a, m, s);
        if (!(W[k] > 0)) continue;
        ca.push_back(d.alev[a]);
        cm.push_back(d.mlev[m]);
        cx.push_back(d.slev[s]);
        cw.push_back(W[k]);
        cmu.push_back(mu[k]);
        csh.push_back(pm[k]);
      }
    }
  }
  cells.str("a", ca);
  cells.str("m", cm);
  cells.str("x", cx);
  cells.num("w", cw);
  cells.num("mean", cmu);
  cells.num("share", csh);
}

inline bool mdreg(Ctx &c, const Mdp &d, std::vector<std::string> &gl, std::vector<std::string> &el,
                  std::vector<std::string> &ml, std::vector<Mde> &ef, Val &coef) {
  const std::size_t n = d.y.size(), G = d.alev.size(), p = d.xn.size();
  std::vector<std::size_t> gs;
  for (std::size_t g = 0; g < G; ++g) {
    if (g != sat<std::size_t>(d.r)) gs.push_back(g);
  }
  const std::size_t nd = gs.size();
  std::vector<double> O(n, 1.0), Mx(n, 1.0);
  std::vector<std::string> on = {"(const)"}, mn = {"(const)"};
  for (std::size_t g : gs) {
    on.push_back("a=" + d.alev[g]);
    mn.push_back("a=" + d.alev[g]);
    for (std::size_t i = 0; i < n; ++i) {
      O.push_back(d.a[i] == sat<int>(g) ? 1.0 : 0.0);
      Mx.push_back(d.a[i] == sat<int>(g) ? 1.0 : 0.0);
    }
  }
  on.push_back("m");
  O.insert(O.end(), d.m.begin(), d.m.end());
  for (std::size_t g : gs) {
    on.push_back("a=" + d.alev[g] + ":m");
    for (std::size_t i = 0; i < n; ++i) O.push_back(d.a[i] == sat<int>(g) ? d.m[i] : 0.0);
  }
  for (std::size_t j = 0; j < p; ++j) {
    on.push_back(d.xn[j]);
    mn.push_back(d.xn[j]);
    O.insert(O.end(), d.X.begin() + static_cast<std::ptrdiff_t>(j * n), d.X.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
    Mx.insert(Mx.end(), d.X.begin() + static_cast<std::ptrdiff_t>(j * n), d.X.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
  }
  const std::size_t no = on.size(), nm = mn.size();
  Fols fo, fm;
  CK(fmols(c, d.y, O, on, n, no, d.w, fo));
  CK(fmols(c, d.m, Mx, mn, n, nm, d.w, fm));
  double N = 0.0;
  for (double v : d.w) N += v;
  std::vector<double> xb(p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < n; ++i) xb[j] += d.X[j * n + i] * d.w[i];
    xb[j] /= N;
  }
  const std::size_t np = no + nm + p;
  auto phi = [&](std::size_t i, std::size_t k) {
    if (k < no) return fo.psi[k * n + i];
    if (k < no + nm) return fm.psi[(k - no) * n + i];
    const std::size_t j = k - no - nm;
    return (d.X[j * n + i] - xb[j]) * d.w[i] / N;
  };
  const std::size_t i2 = 1 + nd;
  for (std::size_t k = 0; k < nd; ++k) {
    const std::size_t i1 = 1 + k, i3 = 2 + nd + k, j1 = 1 + k;
    double b = fm.b[0];
    for (std::size_t j = 0; j < p; ++j) b += fm.b[1 + nd + j] * xb[j];
    const double t1 = fo.b[i1], t2 = fo.b[i2], t3 = fo.b[i3], b1 = fm.b[j1];
    auto gr = [&](double a1, double a2, double a3, double c0, double c1, double cx, double xx) {
      std::vector<double> v(np, 0.0);
      v[i1] = a1;
      v[i2] = a2;
      v[i3] = a3;
      v[no] = c0;
      v[no + j1] = c1;
      for (std::size_t j = 0; j < p; ++j) {
        v[no + 1 + nd + j] = cx * xb[j];
        v[no + nm + j] = xx * fm.b[1 + nd + j];
      }
      return v;
    };
    std::vector<std::pair<double, std::vector<double>>> e;
    e.emplace_back(t1 + t3 * b, gr(1, 0, b, t3, 0, t3, t3));
    e.emplace_back(b1 * (t2 + t3), gr(0, b1, b1, 0, t2 + t3, 0, 0));
    e.emplace_back(t1 + t3 * (b + b1), gr(1, 0, b + b1, t3, t3, t3, t3));
    e.emplace_back(b1 * t2, gr(0, b1, 0, 0, t2, 0, 0));
    e.emplace_back(t3 * b1, gr(0, 0, b1, 0, t3, 0, 0));
    std::vector<double> te(np);
    for (std::size_t q = 0; q < np; ++q) te[q] = e[0].second[q] + e[1].second[q];
    e.insert(e.begin(), {e[0].first + e[1].first, te});
    for (double v : d.mvn) e.emplace_back(t1 + t3 * v, gr(1, 0, v, 0, 0, 0, 0));
    static const char *const nm6[] = {"te", "nde0", "nie1", "nde1", "nie0", "int"};
    for (std::size_t q = 0; q < e.size(); ++q) {
      Mde m;
      m.est = e[q].first;
      m.P.assign(n, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (std::size_t r = 0; r < np; ++r) {
          if (e[q].second[r] != 0.0) s += phi(i, r) * e[q].second[r];
        }
        m.P[i] = s;
      }
      gl.push_back(d.alev[gs[k]]);
      el.push_back(q < 6 ? nm6[q] : "cde");
      ml.push_back(q < 6 ? std::string() : rfmt(d.mvn[q - 6]));
      ef.push_back(m);
    }
  }
  Val vo = varr(), vm = varr();
  for (std::size_t j = 0; j < no; ++j) put(vo, on[j].c_str(), vnum(fo.b[j]));
  for (std::size_t j = 0; j < nm; ++j) put(vm, mn[j].c_str(), vnum(fm.b[j]));
  put(coef, "out", vo);
  put(coef, "med", vm);
  return true;
}

bool medpth(Ctx &c, Val &out) {
  CK(fmnoboot(c));
  int ek = 0;
  static const char *const eo[] = {"plug", "reg"};
  CK(fmarg(c, "est", eo, 2, ek));
  double lv;
  CK(fmlev(c, lv));
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  const std::size_t N = vlen(c["y"]);
  if (N == 0) return c.fail("`y` must have at least one value.");
  std::vector<double> y, w(N, 1.0), nn;
  CK(fmnum(c, c["y"], "y", N, y));
  Fml a;
  CK(fmlab(c, c["a"], "a", N, a));
  if (c.has("w")) {
    CK(fmnum(c, c["w"], "w", N, w));
    for (double v : w) {
      if (v < 0) return c.fail("`w` must be 0 or more.");
    }
  }
  Mdp d;
  d.plug = ek == 0;
  Fml m, s;
  std::vector<double> mn;
  Fmm X;
  std::vector<char> bad(N, 0);
  if (d.plug) {
    CK(fmlab(c, c["m"], "m", N, m));
    if (c.has("x")) {
      CK(fmlab(c, c["x"], "x", N, s));
    } else {
      s.lev = {"all"};
      s.code.assign(N, 0);
    }
    for (std::size_t i = 0; i < N; ++i) bad[i] = m.code[i] < 0 || s.code[i] < 0;
  } else {
    CK(fmnum(c, c["m"], "m", N, mn));
    CK(fmmat(c, c["x"], "x", N, true, X));
    for (std::size_t i = 0; i < N; ++i) {
      bad[i] = std::isnan(mn[i]);
      for (std::size_t j = 0; j < X.p(); ++j) bad[i] = bad[i] || std::isnan(X.at(i, j));
    }
  }
  const bool hn = c.has("n");
  if (hn) {
    if (!d.plug) return c.fail("`n` is for `est = \"plug\"` only.");
    CK(fmnum(c, c["n"], "n", N, nn));
    for (std::size_t i = 0; i < N; ++i) {
      if (!std::isnan(y[i]) && !std::isnan(nn[i]) && (y[i] < 0 || y[i] > nn[i])) {
        return c.fail("`y` must be counts from 0 to `n`.");
      }
    }
  }
  for (std::size_t i = 0; i < N; ++i) {
    bad[i] = bad[i] || std::isnan(y[i]) || a.code[i] < 0 || std::isnan(w[i]) || (hn && std::isnan(nn[i]));
  }
  CK(fmbad(c, bad, narm));
  std::vector<std::size_t> k;
  for (std::size_t i = 0; i < N; ++i) {
    if (!bad[i]) k.push_back(i);
  }
  std::vector<std::size_t> rows;
  if (hn) {
    for (std::size_t i : k) {
      rows.push_back(i);
      d.y.push_back(1.0);
      d.w.push_back(w[i] * y[i]);
    }
    for (std::size_t i : k) {
      rows.push_back(i);
      d.y.push_back(0.0);
      d.w.push_back(w[i] * (nn[i] - y[i]));
    }
  } else {
    for (std::size_t i : k) {
      rows.push_back(i);
      d.y.push_back(y[i]);
      d.w.push_back(w[i]);
    }
  }
  std::vector<char> kp(rows.size(), 1);
  auto sub = [&](Fml L) {
    Fml r;
    r.lev = L.lev;
    for (std::size_t i : rows) r.code.push_back(L.code[i]);
    fmdrop(r, kp);
    return r;
  };
  Fml as = sub(a);
  if (as.g() < 2) return c.fail("`a` must hold at least two groups.");
  CK(fmref(c, "ref", as.lev, d.r));
  d.a = as.code;
  d.alev = as.lev;
  if (d.plug) {
    Fml ms = sub(m), ss = sub(s);
    d.mc = ms.code;
    d.mlev = ms.lev;
    d.s = ss.code;
    d.slev = ss.lev;
    if (c.has("mval")) {
      if (!labs(c["mval"], d.mv)) return c.fail("`mval` must be labels.");
      for (const std::string &v : d.mv) {
        if (std::find(d.mlev.begin(), d.mlev.end(), v) == d.mlev.end()) {
          return c.fail("`mval` names no level of `m`: %s.", v.c_str());
        }
      }
    } else {
      d.mv = d.mlev;
    }
  } else {
    for (std::size_t i : rows) d.m.push_back(mn[i]);
    d.xn = X.nm;
    for (std::size_t j = 0; j < X.p(); ++j) {
      for (std::size_t i : rows) d.X.push_back(X.at(i, j));
    }
    if (c.has("mval")) {
      Dv mv;
      CK(num(c, c["mval"], "mval", mv));
      d.mvn = mv.v;
    }
  }
  double W = 0.0;
  for (double v : d.w) W += v;
  if (!(W > 0)) return c.fail("the weights sum to 0.");
  std::vector<std::string> gl, el, ml;
  std::vector<Mde> ef;
  Frame cells;
  Val coef = vobj();
  if (d.plug) {
    mdplug(c, d, gl, el, ml, ef, cells);
  } else {
    CK(mdreg(c, d, gl, el, ml, ef, coef));
  }
  const double z = fmz(lv);
  std::vector<double> col[6];
  Val mvc = varr();
  for (std::size_t q = 0; q < ef.size(); ++q) {
    double o[5] = {NA, NA, NA, NA, NA};
    if (!isna(ef[q].est)) {
      double s2 = 0.0;
      for (double v : ef[q].P) s2 += v * v;
      fmci(ef[q].est, std::sqrt(s2), z, o);
    }
    for (int j = 0; j < 5; ++j) col[j].push_back(o[j]);
    mvc.a.push_back(el[q] == "cde" ? vstr(ml[q]) : Val());
  }
  for (std::size_t q = 0; q < ef.size(); ++q) {
    double te = NA;
    for (std::size_t r = 0; r < ef.size(); ++r) {
      if (gl[r] == gl[q] && el[r] == "te") {
        te = col[0][r];
        break;
      }
    }
    col[5].push_back(isna(col[0][q]) || isna(te) ? NA : col[0][q] / te);
  }
  Frame eff;
  eff.str("group", gl);
  eff.str("effect", el);
  eff.add("mval", mvc);
  static const char *const cn[] = {"est", "se", "lo", "hi", "p", "pm"};
  for (int j = 0; j < 6; ++j) eff.num(cn[j], col[j]);
  static const char *const as5[] = {
      "no unmeasured confounding of group and outcome given x",
      "no unmeasured confounding of mediator and outcome given group and x",
      "no unmeasured confounding of group and mediator given x",
      "no confounder of mediator and outcome affected by the group (natural effects only)",
      "every mediator value occurs in every group within each cell of x (positivity)"};
  put(out, "eff", eff.o);
  put(out, "assum", vstrs(std::vector<std::string>(as5, as5 + 5)));
  if (d.plug) put(out, "cells", cells.o);
  else put(out, "coef", coef);
  int nb = 0;
  for (char b : bad) nb += b != 0;
  put(out, "ref", vstr(d.alev[sat<std::size_t>(d.r)]));
  put(out, "est", vstr(eo[ek]));
  put(out, "n", vnum(W));
  put(out, "ndrop", vnum(nb));
  put(out, "nboot", vnum(0));
  put(out, "nfail", vnum(0));
  return true;
}

// ---- cfair ---------------------------------------------------------------

bool cfair(Ctx &c, Val &out) {
  CK(fmnoboot(c));
  const Val &D = c["data"];
  if (D.t != Val::OBJ || D.a.empty() || vlen(D.a[0]) == 0) {
    return c.fail("`data` must be a data frame with at least one row.");
  }
  const std::size_t n0 = vlen(D.a[0]);
  std::string a;
  if (c["a"].t != Val::STR || col(D, c["a"].s.c_str()).t == Val::NUL) return c.fail("`a` must name a column of `data`.");
  a = c["a"].s;
  const Val &G = c["dag"];
  if (G.t != Val::OBJ || G.a.empty()) return c.fail("`dag` must be a named list of parent names.");
  std::vector<std::string> vs = G.k;
  std::vector<std::vector<std::string>> pa(vs.size());
  for (std::size_t j = 0; j < vs.size(); ++j) {
    if (G.a[j].t == Val::ARR && G.a[j].a.empty()) continue;
    if (!labs(G.a[j], pa[j])) return c.fail("`dag` must be a named list of parent names.");
  }
  if (std::find(vs.begin(), vs.end(), a) != vs.end()) {
    return c.fail("the group `%s` must have no parents (it is a root).", a.c_str());
  }
  for (std::size_t j = 0; j < vs.size(); ++j) {
    std::vector<std::string> all = {vs[j]};
    all.insert(all.end(), pa[j].begin(), pa[j].end());
    for (const std::string &t : all) {
      if (col(D, t.c_str()).t == Val::NUL) return c.fail("`dag` names no column `%s`.", t.c_str());
    }
  }
  // Kahn's order
  std::vector<std::string> ord;
  while (ord.size() < vs.size()) {
    std::vector<std::string> ready;
    for (std::size_t j = 0; j < vs.size(); ++j) {
      if (std::find(ord.begin(), ord.end(), vs[j]) != ord.end()) continue;
      bool ok = true;
      for (const std::string &t : pa[j]) {
        if (std::find(vs.begin(), vs.end(), t) != vs.end() && std::find(ord.begin(), ord.end(), t) == ord.end()) ok = false;
      }
      if (ok) ready.push_back(vs[j]);
    }
    if (ready.empty()) {
      std::string s;
      for (const std::string &v : vs) {
        if (std::find(ord.begin(), ord.end(), v) == ord.end()) s += (s.empty() ? "`" : ", `") + v + "`";
      }
      return c.fail("`dag` has a cycle through %s.", s.c_str());
    }
    ord.insert(ord.end(), ready.begin(), ready.end());
  }
  const Val &F = c["f"];
  if (F.t != Val::OBJ || F.a.empty()) return c.fail("`f` must be a function or named numeric coefficients.");
  std::vector<std::string> fc;
  std::vector<double> fv;
  double f0 = 0.0;
  for (std::size_t j = 0; j < F.k.size(); ++j) {
    if (F.a[j].t != Val::NUM) return c.fail("`f` must be a function or named numeric coefficients.");
    if (F.k[j] == "(const)") {
      f0 += F.a[j].n;
      continue;
    }
    if (col(D, F.k[j].c_str()).t == Val::NUL) return c.fail("`f` names no column `%s`.", F.k[j].c_str());
    fc.push_back(F.k[j]);
    fv.push_back(F.a[j].n);
  }
  std::vector<std::string> use = {a};
  auto addu = [&](const std::string &t) {
    if (std::find(use.begin(), use.end(), t) == use.end()) use.push_back(t);
  };
  for (const std::string &v : vs) addu(v);
  for (auto &p : pa) {
    for (const std::string &t : p) addu(t);
  }
  for (const std::string &t : fc) addu(t);
  std::map<std::string, std::vector<double>> num;
  for (std::size_t j = 1; j < use.size(); ++j) {
    std::vector<double> v;
    if (!fmnum(c, col(D, use[j].c_str()), use[j].c_str(), n0, v)) {
      c.err.clear();
      return c.fail("column `%s` must be numeric.", use[j].c_str());
    }
    num[use[j]] = v;
  }
  Fml g;
  CK(fmlab(c, col(D, a.c_str()), "a", n0, g));
  std::vector<char> bad(n0, 0), keep(n0, 1);
  for (std::size_t i = 0; i < n0; ++i) {
    bool b = g.code[i] < 0;
    for (auto &kv : num) b = b || std::isnan(kv.second[i]);
    bad[i] = b;
    keep[i] = !b;
  }
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  CK(fmbad(c, bad, narm, "rows"));
  std::size_t n = 0;
  for (char k : keep) n += k != 0;
  for (auto &kv : num) {
    std::vector<double> v;
    for (std::size_t i = 0; i < n0; ++i) {
      if (keep[i]) v.push_back(kv.second[i]);
    }
    kv.second = v;
  }
  for (const std::string &v : vs) {
    std::vector<double> u = num[v];
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    if (u.size() <= 2) {
      return c.fail("`%s` takes two values or fewer: additive noise cannot be recovered for it.", v.c_str());
    }
  }
  fmdrop(g, keep);
  if (g.g() < 2) return c.fail("`%s` must hold at least two groups.", a.c_str());
  std::vector<int> tgt(n);
  if (!c.has("to")) {
    if (g.g() != 2) return c.fail("`to` must be given when `%s` has more than two groups.", a.c_str());
    for (std::size_t i = 0; i < n; ++i) tgt[i] = 1 - g.code[i];
  } else {
    int t;
    {
      const Val &o = c["to"];
      std::string s;
      const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
      if (!lab(e, s)) return c.fail("`to` must be one label or position.");
      t = -1;
      for (int l = 0; l < g.g(); ++l) {
        if (g.lev[sat<std::size_t>(l)] == s) t = l;
      }
      if (t < 0 && e.t == Val::NUM && e.n == std::floor(e.n) && e.n >= 1 && e.n <= g.g()) t = sat<int>(e.n) - 1;
      if (t < 0) return c.fail("`to` names no group: %s.", s.c_str());
    }
    tgt.assign(n, t);
  }
  std::vector<std::string> paths;
  const bool hp = c.has("paths");
  if (hp) {
    if (!labs(c["paths"], paths)) return c.fail("`paths` must be names.");
    for (const std::string &t : paths) {
      if (t != a && std::find(vs.begin(), vs.end(), t) == vs.end()) {
        return c.fail("`paths` names `%s`, neither `a` nor a modelled variable.", t.c_str());
      }
    }
  }
  int lk = 0;
  static const char *const lo2[] = {"identity", "logit"};
  CK(fmarg(c, "link", lo2, 2, lk));
  double tol = 0.01;
  if (c.has("tol")) {
    tol = val1(c["tol"]);
    if (!(tol >= 0) || !std::isfinite(tol)) return c.fail("`tol` must be at least 0.");
  }
  // fits and counterfactuals
  std::map<std::string, std::vector<double>> cf = num;
  const int Gn = g.g();
  Val coef = vobj();
  auto desv = [&](const std::string &k, std::size_t i, bool cfv, std::vector<double> &row) {
    if (k == a) {
      const int lv = cfv ? tgt[i] : g.code[i];
      for (int l = 1; l < Gn; ++l) row.push_back(lv == l ? 1.0 : 0.0);
    } else {
      row.push_back(cfv ? cf[k][i] : num[k][i]);
    }
  };
  for (const std::string &v : ord) {
    const std::size_t j = sat<std::size_t>(std::find(vs.begin(), vs.end(), v) - vs.begin());
    std::vector<std::string> cn = {"(const)"};
    for (const std::string &k : pa[j]) {
      if (k == a) {
        for (int l = 1; l < Gn; ++l) cn.push_back(k + "=" + g.lev[sat<std::size_t>(l)]);
      } else {
        cn.push_back(k);
      }
    }
    const std::size_t q = cn.size();
    std::vector<double> X(n * q), Xc(n * q);
    for (std::size_t i = 0; i < n; ++i) {
      std::vector<double> r = {1.0}, rc = {1.0};
      for (const std::string &k : pa[j]) {
        desv(k, i, false, r);
        desv(k, i, true, rc);
      }
      for (std::size_t m = 0; m < q; ++m) {
        X[m * n + i] = r[m];
        Xc[m * n + i] = rc[m];
      }
    }
    Fols fo;
    CK(fmols(c, num[v], X, cn, n, q, std::vector<double>(n, 1.0), fo));
    Val cv = varr();
    for (std::size_t m = 0; m < q; ++m) put(cv, cn[m].c_str(), vnum(fo.b[m]));
    put(coef, v.c_str(), cv);
    if (!hp || std::find(paths.begin(), paths.end(), v) != paths.end()) {
      for (std::size_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (std::size_t m = 0; m < q; ++m) s += (Xc[m * n + i] - X[m * n + i]) * fo.b[m];
        cf[v][i] = num[v][i] + s;
      }
    }
  }
  const bool amove = !hp || std::find(paths.begin(), paths.end(), a) != paths.end();
  auto score = [&](bool cfm, std::size_t i) {
    double e = f0;
    for (std::size_t m = 0; m < fc.size(); ++m) {
      double v;
      if (fc[m] == a) {
        const int l = cfm && amove ? tgt[i] : g.code[i];
        v = std::strtod(g.lev[sat<std::size_t>(l)].c_str(), nullptr);
      } else {
        v = (cfm ? cf : num)[fc[m]][i];
      }
      e += fv[m] * v;
    }
    return lk ? 1.0 / (1.0 + std::exp(-e)) : e;
  };
  std::vector<double> fa(n), fcv(n), df(n);
  std::vector<std::string> gs(n), ts(n);
  for (std::size_t i = 0; i < n; ++i) {
    fa[i] = score(false, i);
    fcv[i] = score(true, i);
    gs[i] = g.lev[sat<std::size_t>(g.code[i])];
    ts[i] = g.lev[sat<std::size_t>(tgt[i])];
    df[i] = g.code[i] == tgt[i] ? NA : fa[i] - fcv[i];
  }
  Frame rows;
  rows.str("group", gs);
  rows.str("to", ts);
  rows.num("fact", fa);
  rows.num("cf", fcv);
  rows.num("diff", df);
  // summaries
  std::vector<std::string> sg = {"all"};
  sg.insert(sg.end(), g.lev.begin(), g.lev.end());
  std::vector<double> sn, sm, sa, sx, ss;
  for (int l = -1; l < Gn; ++l) {
    std::vector<double> v;
    for (std::size_t i = 0; i < n; ++i) {
      if (!isna(df[i]) && (l < 0 || g.code[i] == l)) v.push_back(df[i]);
    }
    sn.push_back(static_cast<double>(v.size()));
    if (v.empty()) {
      sm.push_back(NA);
      sa.push_back(NA);
      sx.push_back(NA);
      ss.push_back(NA);
      continue;
    }
    double m1 = 0, m2 = 0, mx = 0, sh = 0;
    for (double x : v) {
      m1 += x;
      m2 += std::fabs(x);
      mx = std::max(mx, std::fabs(x));
      sh += std::fabs(x) > tol;
    }
    const double k = static_cast<double>(v.size());
    sm.push_back(m1 / k);
    sa.push_back(m2 / k);
    sx.push_back(mx);
    ss.push_back(sh / k);
  }
  Frame sum;
  sum.str("group", sg);
  sum.num("n", sn);
  sum.num("mean", sm);
  sum.num("meanabs", sa);
  sum.num("maxabs", sx);
  sum.num("share", ss);
  // the counterfactual data: every column of data, rows kept
  Val cd = vobj();
  for (std::size_t j = 0; j < D.k.size(); ++j) {
    const std::string &k = D.k[j];
    Val v = varr();
    std::size_t r = 0;
    for (std::size_t i = 0; i < n0; ++i) {
      if (!keep[i]) continue;
      const Val &e = D.a[j].t == Val::ARR ? D.a[j].a[i] : D.a[j];
      if (k == a && amove) {
        const std::string &t = g.lev[sat<std::size_t>(tgt[r])];
        v.a.push_back(e.t == Val::NUM ? vnum(std::strtod(t.c_str(), nullptr))
                                      : e.t == Val::BOOL ? vbool(t == "TRUE") : vstr(t));
      } else if (cf.count(k) && std::find(vs.begin(), vs.end(), k) != vs.end()) {
        v.a.push_back(vnum(cf[k][r]));
      } else {
        v.a.push_back(e);
      }
      ++r;
    }
    put(cd, k.c_str(), v);
  }
  int nb = 0;
  for (char b : bad) nb += b != 0;
  put(out, "rows", rows.o);
  put(out, "sum", sum.o);
  put(out, "coef", coef);
  put(out, "cfdata", cd);
  put(out, "order", unbox(vstrs(ord)));
  put(out, "ndrop", vnum(nb));
  return true;
}

// ---- ldasrc --------------------------------------------------------------

bool ldasrc(Ctx &c, Val &out) {
  CK(fmnoboot(c));
  int lk = 0, dk = 0;
  static const char *const lo3[] = {"brier", "err", "cost"};
  static const char *const do4[] = {"dfpr", "dtpr", "dp", "di"};
  CK(fmarg(c, "loss", lo3, 3, lk));
  CK(fmarg(c, "disp", do4, 4, dk));
  double eps = 0.01, cut = 0.5;
  if (c.has("eps")) {
    eps = val1(c["eps"]);
    if (!(eps >= 0) || !std::isfinite(eps)) return c.fail("`eps` must be at least 0.");
  }
  if (c.has("cut")) {
    cut = val1(c["cut"]);
    if (!std::isfinite(cut)) return c.fail("`cut` must be a single number.");
  }
  double cfp = 1, cfn = 1;
  if (c.has("cost")) {
    Dv d;
    CK(num(c, c["cost"], "cost", d, -1, 0.0));
    if (d.n() != 2) return c.fail("`cost` must be two numbers.");
    cfp = d[0];
    cfn = d[1];
    if (d.nm.size() == 2 && ((d.nm[0] == "fn" && d.nm[1] == "fp"))) std::swap(cfp, cfn);
  }
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  const std::size_t n0 = vlen(c["y"]);
  if (n0 == 0) return c.fail("`y` must have at least one value.");
  std::vector<double> y;
  CK(fmnum(c, c["y"], "y", n0, y));
  for (double v : y) {
    if (!std::isnan(v) && v != 0 && v != 1) return c.fail("`y` must be 0 or 1.");
  }
  Fmm P;
  CK(fmmat(c, c["pred"], "pred", n0, false, P));
  if (P.p() == 0) return c.fail("`pred` must have at least one column.");
  if (c["pred"].t == Val::ARR && !c["pred"].a.empty() && c["pred"].a[0].t == Val::ARR) {
    for (std::size_t j = 0; j < P.p(); ++j) P.nm[j] = "m" + std::to_string(j + 1);
  }
  Fml g;
  CK(fmlab(c, c["grp"], "grp", n0, g));
  std::vector<char> bad(n0), keep(n0);
  for (std::size_t i = 0; i < n0; ++i) {
    bool b = std::isnan(y[i]) || g.code[i] < 0;
    for (std::size_t j = 0; j < P.p(); ++j) b = b || std::isnan(P.at(i, j));
    bad[i] = b;
    keep[i] = !b;
  }
  CK(fmbad(c, bad, narm));
  fmdrop(g, keep);
  if (g.g() < 2) return c.fail("`grp` must hold at least two groups.");
  int b;
  CK(fmref(c, "base", g.lev, b));
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < n0; ++i) {
    if (keep[i]) rows.push_back(i);
  }
  const std::size_t n = rows.size(), J = P.p(), Gn = g.lev.size();
  std::vector<double> loss(J), disp(J), gaps(J * (Gn - 1));
  for (std::size_t j = 0; j < J; ++j) {
    double L = 0.0;
    std::vector<double> num(Gn, 0.0), den(Gn, 0.0);
    for (std::size_t r = 0; r < n; ++r) {
      const std::size_t i = rows[r];
      const double p = P.at(i, j), yy = y[i], dc = p >= cut ? 1.0 : 0.0;
      L += lk == 0 ? (p - yy) * (p - yy) : lk == 1 ? (dc != yy) : cfp * dc * (1 - yy) + cfn * (1 - dc) * yy;
      const bool sel = dk == 0 ? yy == 0 : dk == 1 ? yy == 1 : true;
      if (sel) {
        num[sat<std::size_t>(g.code[r])] += dc;
        den[sat<std::size_t>(g.code[r])] += 1;
      }
    }
    loss[j] = L / static_cast<double>(n);
    const double rb = num[sat<std::size_t>(b)] / den[sat<std::size_t>(b)];
    double best = -1, val = NaN;
    bool anyna = false;
    std::size_t q = 0;
    for (std::size_t l = 0; l < Gn; ++l) {
      if (sat<int>(l) == b) continue;
      const double rl = num[l] / den[l];
      const double gp = dk == 3 ? rl / rb : rl - rb;
      gaps[q++ * J + j] = gp;
      const double key = dk == 3 ? std::fabs(std::log(gp)) : std::fabs(gp);
      if (std::isnan(key)) anyna = true;
      else if (key > best) {
        best = key;
        val = gp;
      }
    }
    disp[j] = anyna ? NaN : val;
  }
  double mn = HUGE_VAL;
  for (double v : loss) mn = std::min(mn, v);
  std::size_t jb = 0;
  for (std::size_t j = 0; j < J; ++j) {
    if (loss[j] < loss[jb]) jb = j;
  }
  long ja = -1;
  std::vector<int> near(J), isb(J), isa(J);
  double rlo = HUGE_VAL, rhi = -HUGE_VAL;
  for (std::size_t j = 0; j < J; ++j) {
    near[j] = loss[j] <= mn + eps;
    isb[j] = j == jb;
    const double key = dk == 3 ? std::fabs(std::log(disp[j])) : std::fabs(disp[j]);
    if (near[j] && std::isfinite(key)) {
      if (ja < 0) {
        ja = static_cast<long>(j);
      } else {
        const std::size_t u = sat<std::size_t>(ja);
        const double ku = dk == 3 ? std::fabs(std::log(disp[u])) : std::fabs(disp[u]);
        // ties within 1e-12 relative (as ldasrc()): +0.25 and -0.25 are
        // gaps of one size, and their last bits must not choose the model
        const bool kt = std::fabs(key - ku) <= 1e-12 * std::max(key, ku);
        const bool lt = loss[j] < loss[u] - 1e-12 * std::fabs(loss[u]);
        if ((!kt && key < ku) || (kt && lt)) ja = static_cast<long>(j);
      }
    }
    if (near[j] && std::isfinite(disp[j])) {
      rlo = std::min(rlo, disp[j]);
      rhi = std::max(rhi, disp[j]);
    }
  }
  for (std::size_t j = 0; j < J; ++j) isa[j] = ja >= 0 && j == sat<std::size_t>(ja);
  if (rlo > rhi) rlo = rhi = NaN;
  Frame tab;
  tab.str("model", P.nm);
  tab.num("loss", loss);
  tab.num("disp", disp);
  tab.lgl("near", near.data(), J);
  tab.lgl("best", isb.data(), J);
  tab.lgl("alt", isa.data(), J);
  int nb = 0;
  for (char x : bad) nb += x != 0;
  const double rg[2] = {rlo, rhi};
  put(out, "tab", tab.o);
  put(out, "best", vstr(P.nm[jb]));
  put(out, "alt", ja < 0 ? Val() : vstr(P.nm[sat<std::size_t>(ja)]));
  put(out, "range", vnums(rg, 2));
  put(out, "gaps", vmat(gaps, sat<int>(J), sat<int>(Gn - 1)));
  put(out, "base", vstr(g.lev[sat<std::size_t>(b)]));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "ndrop", vnum(nb));
  return true;
}

// ---- fbloop --------------------------------------------------------------

bool fbloop(Ctx &c, Val &out) {
  Dv lam;
  CK(num(c, c["lambda"], "lambda", lam, -1, 0.0));
  const std::size_t R = lam.n();
  for (double v : lam.v) {
    if (v > 1) return c.fail("`lambda` must be between 0 and 1.");
  }
  if (R < 2) return c.fail("`lambda` must have at least two regions.");
  std::vector<std::string> nm = lam.nm;
  if (nm.empty()) {
    for (std::size_t r = 0; r < R; ++r) nm.push_back("r" + std::to_string(r + 1));
  }
  // .cknum(days, min = 1, max = 1e7, whole = TRUE) of R, and so nrep
  Nv dv, nv;
  CK(cknumd(c, "days", 365, dv, 1, 1e7, false, true));
  CK(cknumd(c, "nrep", 100, nv, 1, 1e7, false, true));
  const int days = sat<int>(dv.v[0]), nrep = sat<int>(nv.v[0]);
  std::vector<double> pr(R, 1.0);
  if (c.has("prior")) {
    Dv p;
    CK(num(c, c["prior"], "prior", p, -1, 0.0, true));
    if (p.n() != 1 && p.n() != R) return c.fail("`prior` must be one number or one per region.");
    for (std::size_t r = 0; r < R; ++r) pr[r] = p[p.n() == 1 ? 0 : r];
  }
  bool fix = false;
  CK(fmflag(c, "fix", fix));
  double lv = 0.9;
  if (c.has("level")) {
    lv = val1(c["level"]);
    if (!(lv > 0 && lv < 1)) return c.fail("`level` must be between 0 and 1.");
  }
  if (static_cast<double>(days) * nrep * static_cast<double>(R) > 5e7) {
    return c.fail("`days` x `nrep` x regions must be at most 5e7 (the paths).");
  }
  bool pos = false;
  for (double v : lam.v) pos = pos || v > 0;
  if (!pos) return c.fail("`lambda` must have a rate above 0.");
  unsigned int sd = 0;
  CK(seed(c, sd));
  kutil::rng g(sd);
  const std::size_t D = sat<std::size_t>(days), M = sat<std::size_t>(nrep);
  std::vector<double> path(D * M * R);  // [day][run][region]
  for (std::size_t k = 0; k < M; ++k) {
    std::vector<double> N(pr);
    for (std::size_t t = 0; t < D; ++t) {
      double tot = 0.0;
      for (double v : N) tot += v;
      const double u = g.unif(), v = g.unif();
      double cp = 0.0;
      std::size_t r = R - 1;
      for (std::size_t q = 0; q < R; ++q) {
        cp += N[q] / tot;
        if (u < cp) {
          r = q;
          break;
        }
      }
      if (v < lam[r]) N[r] += fix ? tot / N[r] : 1.0;
      double t2 = 0.0;
      for (double x : N) t2 += x;
      for (std::size_t q = 0; q < R; ++q) path[(t * M + k) * R + q] = N[q] / t2;
    }
  }
  const double a = (1 - lv) / 2;
  auto qt = [](std::vector<double> x, double p) {  // R's type 7
    std::sort(x.begin(), x.end());
    const double h = (static_cast<double>(x.size()) - 1) * p;
    const std::size_t lo = sat<std::size_t>(std::floor(h));
    const std::size_t hi = std::min(lo + 1, x.size() - 1);
    return x[lo] + (h - std::floor(h)) * (x[hi] - x[lo]);
  };
  std::vector<double> dy, mn, lo, hi;
  std::vector<std::string> rg;
  for (std::size_t q = 0; q < R; ++q) {
    for (std::size_t t = 0; t < D; ++t) {
      std::vector<double> x(M);
      double s = 0.0;
      for (std::size_t k = 0; k < M; ++k) {
        x[k] = path[(t * M + k) * R + q];
        s += x[k];
      }
      dy.push_back(static_cast<double>(t + 1));
      rg.push_back(nm[q]);
      mn.push_back(s / static_cast<double>(M));
      lo.push_back(qt(x, a));
      hi.push_back(qt(x, 1 - a));
    }
  }
  Frame sh;
  sh.num("day", dy);
  sh.str("region", rg);
  sh.num("mean", mn);
  sh.num("lo", lo);
  sh.num("hi", hi);
  double lsum = 0.0;
  for (double v : lam.v) lsum += v;
  std::vector<double> tg, fm, fs, fl, fh, fin(M * R);
  for (std::size_t q = 0; q < R; ++q) {
    std::vector<double> x(M);
    double s = 0.0;
    for (std::size_t k = 0; k < M; ++k) {
      x[k] = path[((D - 1) * M + k) * R + q];
      fin[q * M + k] = x[k];
      s += x[k];
    }
    const double m = s / static_cast<double>(M);
    double v = 0.0;
    for (double e : x) v += (e - m) * (e - m);
    tg.push_back(lam[q] / lsum);
    fm.push_back(m);
    fs.push_back(M > 1 ? std::sqrt(v / static_cast<double>(M - 1)) : NA);
    fl.push_back(qt(x, a));
    fh.push_back(qt(x, 1 - a));
  }
  Frame tab;
  tab.str("region", nm);
  tab.num("lambda", lam.v);
  tab.num("target", tg);
  tab.num("mean", fm);
  tab.num("sd", fs);
  tab.num("lo", fl);
  tab.num("hi", fh);
  put(out, "share", sh.o);
  put(out, "tab", tab.o);
  put(out, "final", vmat(fin, nrep, sat<int>(R)));
  put(out, "fix", vbool(fix));
  put(out, "days", vnum(days));
  put(out, "nrep", vnum(nrep));
  return true;
}

// ---- rcours --------------------------------------------------------------

// One value per feature, matched by name when both are named.
inline bool rcvec(Ctx &c, const char *nm, const std::vector<std::string> &fn, double def, bool req, bool inf,
                  std::vector<double> &v) {
  const std::size_t p = fn.size();
  if (!c.has(nm)) {
    if (req) return c.fail("`%s` must be given.", nm);
    v.assign(p, def);
    return true;
  }
  Dv d;
  if (readd(c[nm], d) != NUM || d.n() < 1) return c.fail(inf ? "`%s` must be numbers." : "`%s` must be numeric.", nm);
  for (double x : d.v) {
    if (std::isnan(x) || (!inf && !std::isfinite(x))) {
      return c.fail(inf ? "`%s` must be numbers." : "`%s` must be finite, with no missing values.", nm);
    }
  }
  if (d.n() != p) return c.fail("`%s` must have one value per feature (%d).", nm, sat<int>(p));
  v = d.v;
  if (!d.nm.empty()) {
    for (std::size_t j = 0; j < p; ++j) {
      const auto it = std::find(d.nm.begin(), d.nm.end(), fn[j]);
      if (it == d.nm.end()) return c.fail("`%s` names no feature `%s`.", nm, fn[j].c_str());
      v[j] = d.v[sat<std::size_t>(it - d.nm.begin())];
    }
  }
  return true;
}

bool rcours(Ctx &c, Val &out) {
  const Val &xo = c["x"];
  Fmm X;
  std::size_t n = 1;
  bool named1 = false;
  if (xo.t == Val::ARR && !xo.a.empty() && xo.a[0].t == Val::ARR) n = xo.a.size();
  else if (xo.t == Val::OBJ && !xo.a.empty() && xo.a[0].t == Val::ARR) n = xo.a[0].a.size();
  else named1 = true;
  if (named1 && xo.t == Val::ARR) {
    // one person, unnamed: columns V1..
    Val o = vobj();
    for (std::size_t j = 0; j < xo.a.size(); ++j) put(o, ("V" + std::to_string(j + 1)).c_str(), xo.a[j]);
    CK(fmmat(c, o, "x", 1, false, X));
  } else {
    CK(fmmat(c, xo, "x", n, false, X));
  }
  for (double v : X.v) {
    if (std::isnan(v)) return c.fail("`x` must have no missing values.");
  }
  const std::size_t p = X.p();
  std::vector<double> w, lo, hi, st, cs;
  CK(rcvec(c, "w", X.nm, 0, true, false, w));
  double b = 0, t = 0;
  if (c.has("b")) CK(one(c, c["b"], "b", -HUGE_VAL, HUGE_VAL, b));
  if (c.has("t")) CK(one(c, c["t"], "t", -HUGE_VAL, HUGE_VAL, t));
  CK(rcvec(c, "lo", X.nm, -HUGE_VAL, false, true, lo));
  CK(rcvec(c, "hi", X.nm, HUGE_VAL, false, true, hi));
  for (std::size_t j = 0; j < p; ++j) {
    if (lo[j] > hi[j]) return c.fail("`lo` must not exceed `hi`.");
  }
  CK(rcvec(c, "step", X.nm, 0, false, false, st));
  CK(rcvec(c, "cost", X.nm, 1, false, false, cs));
  for (std::size_t j = 0; j < p; ++j) {
    if (st[j] < 0 || cs[j] < 0) return c.fail("`step` and `cost` must be 0 or more.");
  }
  std::vector<int> act(p, 1);
  if (c.has("act")) {
    const Val &o = c["act"];
    std::vector<int> bl;
    if (readb(o, bl) == NUM && bl.size() == p) {
      for (std::size_t j = 0; j < p; ++j) act[j] = bl[j] > 0;
    } else {
      std::vector<std::string> s;
      labs(o, s);
      act.assign(p, 0);
      for (std::size_t q = 0; q < s.size(); ++q) {
        const auto it = std::find(X.nm.begin(), X.nm.end(), s[q]);
        int k = -1;
        if (o.t == Val::ARR ? o.a[q].t == Val::STR : o.t == Val::STR) {
          if (it != X.nm.end()) k = sat<int>(it - X.nm.begin());
        } else {
          const double x = std::strtod(s[q].c_str(), nullptr);
          if (x == std::floor(x) && x >= 1 && x <= static_cast<double>(p)) k = sat<int>(x) - 1;
        }
        if (k < 0) {
          std::string all;
          for (std::size_t m = 0; m < s.size(); ++m) all += (m ? ", " : "") + s[m];
          return c.fail("`act` names no feature: %s.", all.c_str());
        }
        act[sat<std::size_t>(k)] = 1;
      }
    }
  }
  double maxc = 1e6;
  if (c.has("maxcomb")) {
    maxc = val1(c["maxcomb"]);
    if (!(maxc >= 1)) return c.fail("`maxcomb` must be at least 1.");
  }
  Fml g;
  if (c.has("grp")) {
    CK(fmlab(c, c["grp"], "grp", n, g));
    for (int k : g.code) {
      if (k < 0) return c.fail("`grp` must have no missing labels.");
    }
  } else {
    g.lev = {"all"};
    g.code.assign(n, 0);
  }
  std::vector<double> sc(n), cost(n, 0.0), nw(n), Dl(n * p, 0.0);
  std::vector<int> fl(n), fe(n);
  for (std::size_t i = 0; i < n; ++i) {
    double s = b;
    for (std::size_t j = 0; j < p; ++j) s += X.at(i, j) * w[j];
    sc[i] = s;
    fl[i] = s > t;
    if (!fl[i]) continue;
    const double gap = s - t;
    std::vector<double> rate(p), room(p);
    std::vector<std::size_t> ci, si;
    std::vector<int> km;
    double nc = 1;
    for (std::size_t j = 0; j < p; ++j) {
      rate[j] = std::fabs(w[j]);
      room[j] = std::max(0.0, w[j] > 0 ? X.at(i, j) - lo[j] : hi[j] - X.at(i, j));
      if (!(act[j] && rate[j] > 0 && room[j] > 0)) continue;
      if (st[j] == 0) {
        ci.push_back(j);
      } else {
        si.push_back(j);
        const double k = std::min(std::floor(room[j] / st[j] + 1e-9), std::ceil(gap / (rate[j] * st[j]) - 1e-9));
        km.push_back(sat<int>(k));
        nc *= k + 1;
      }
    }
    if (nc > maxc) {
      return c.fail("%s step combinations for one person exceed `maxcomb`.", rfmt(nc).c_str());
    }
    std::stable_sort(ci.begin(), ci.end(), [&](std::size_t u, std::size_t v) { return cs[u] / rate[u] < cs[v] / rate[v]; });
    double best = HUGE_VAL;
    std::vector<double> bd(p, 0.0);
    std::vector<int> kk(si.size(), 0);
    for (;;) {
      std::vector<double> d(p, 0.0);
      double left = gap;
      for (std::size_t q = 0; q < si.size(); ++q) {
        d[si[q]] = kk[q] * st[si[q]];
        left -= d[si[q]] * rate[si[q]];
      }
      for (std::size_t j : ci) {
        if (left <= 0) break;
        d[j] = std::min(room[j], left / rate[j]);
        left -= d[j] * rate[j];
      }
      if (!(left > 1e-12 * std::max(1.0, gap))) {
        double cc = 0.0;
        for (std::size_t j = 0; j < p; ++j) cc += cs[j] * d[j];
        if (cc < best) {
          best = cc;
          for (std::size_t j = 0; j < p; ++j) bd[j] = (w[j] > 0 ? -1.0 : w[j] < 0 ? 1.0 : 0.0) * d[j];
        }
      }
      // next combination, first index fastest (expand.grid's order)
      std::size_t q = 0;
      for (; q < kk.size(); ++q) {
        if (kk[q] < km[q]) {
          ++kk[q];
          break;
        }
        kk[q] = 0;
      }
      if (q == kk.size()) break;
    }
    cost[i] = best;
    for (std::size_t j = 0; j < p; ++j) Dl[j * n + i] = bd[j];
  }
  std::vector<std::string> gs(n);
  for (std::size_t i = 0; i < n; ++i) {
    double s = b;
    for (std::size_t j = 0; j < p; ++j) s += (X.at(i, j) + Dl[j * n + i]) * w[j];
    nw[i] = s;
    fe[i] = std::isfinite(cost[i]);
    gs[i] = g.lev[sat<std::size_t>(g.code[i])];
  }
  Frame tab;
  tab.str("group", gs);
  tab.num("score", sc);
  tab.lgl("flag", fl.data(), n);
  tab.lgl("feasible", fe.data(), n);
  tab.num("cost", cost);
  tab.num("new", nw);
  // summary
  std::vector<std::string> sg = {"all"};
  const bool one = g.lev.size() == 1 && g.lev[0] == "all";
  if (!one) sg.insert(sg.end(), g.lev.begin(), g.lev.end());
  std::vector<double> s1, s2, s3, s4, s5;
  for (std::size_t l = 0; l < sg.size(); ++l) {
    double a1 = 0, a2 = 0, a3 = 0, cc = 0, ok = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (l > 0 && g.code[i] != sat<int>(l - 1)) continue;
      a1 += 1;
      a2 += fl[i];
      a3 += fl[i] && !fe[i];
      if (fl[i] && fe[i]) {
        cc += cost[i];
        ok += 1;
      }
    }
    s1.push_back(a1);
    s2.push_back(a2);
    s3.push_back(a3);
    s4.push_back(a2 > 0 ? a3 / a2 : NaN);
    s5.push_back(ok > 0 ? cc / ok : NaN);
  }
  Frame sum;
  sum.str("group", sg);
  sum.num("n", s1);
  sum.num("nflag", s2);
  sum.num("ninf", s3);
  sum.num("shinf", s4);
  sum.num("cost", s5);
  put(out, "tab", tab.o);
  put(out, "delta", vmat(Dl, sat<int>(n), sat<int>(p)));
  put(out, "sum", sum.o);
  return true;
}

// ---- roemer --------------------------------------------------------------

// Weighted type-1 quantile at p.
inline double rmwq(const std::vector<double> &v, const std::vector<double> &w, double p) {
  std::vector<std::size_t> o(v.size());
  for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
  double W = 0.0;
  for (double x : w) W += x;
  double cw = 0.0;
  for (std::size_t i : o) {
    cw += w[i];
    if (cw / W >= p - 1e-12) return v[i];
  }
  return v[o.back()];
}

bool roemer(Ctx &c, Val &out) {
  CK(fmnoboot(c));
  const std::size_t n = vlen(c["y"]);
  if (n == 0) return c.fail("`y` must have at least one value.");
  std::vector<double> y, e, w(n, 1.0);
  CK(fmnum(c, c["y"], "y", n, y));
  Fml t;
  CK(fmlab(c, c["type"], "type", n, t));
  const bool he = c.has("effort");
  if (he) CK(fmnum(c, c["effort"], "effort", n, e));
  if (c.has("w")) {
    CK(fmnum(c, c["w"], "w", n, w));
    for (double v : w) {
      if (v < 0) return c.fail("`w` must be 0 or more.");
    }
  }
  std::vector<double> pr;
  if (c.has("probs")) {
    Dv d;
    CK(num(c, c["probs"], "probs", d));
    for (double v : d.v) {
      if (v < 0 || v > 1) return c.fail("`probs` must be between 0 and 1.");
      if (v <= 0) return c.fail("`probs` must be above 0.");
    }
    pr = d.v;
  } else {
    // seq(0.1, 0.9, 0.1) as R computes it: from + (0:8) * by
    for (int k = 0; k < 9; ++k) pr.push_back(0.1 + k * 0.1);
  }
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  std::vector<char> bad(n), keep(n);
  for (std::size_t i = 0; i < n; ++i) {
    bad[i] = std::isnan(y[i]) || t.code[i] < 0 || std::isnan(w[i]) || (he && std::isnan(e[i]));
    keep[i] = !bad[i];
  }
  CK(fmbad(c, bad, narm));
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < n; ++i) {
    if (keep[i]) rows.push_back(i);
  }
  fmdrop(t, keep);
  if (t.g() < 2) return c.fail("`type` must hold at least two types.");
  const std::size_t T = t.lev.size(), P = pr.size();
  std::vector<double> q(P * T);
  Val nv = varr();
  for (std::size_t l = 0; l < T; ++l) {
    std::vector<double> yy, ee, ww;
    for (std::size_t r = 0; r < rows.size(); ++r) {
      if (t.code[r] != sat<int>(l)) continue;
      yy.push_back(y[rows[r]]);
      ww.push_back(w[rows[r]]);
      if (he) ee.push_back(e[rows[r]]);
    }
    put(nv, t.lev[l].c_str(), vnum(static_cast<double>(yy.size())));
    for (std::size_t k = 0; k < P; ++k) {
      if (!he) {
        q[l * P + k] = rmwq(yy, ww, pr[k]);
        continue;
      }
      const double z = rmwq(ee, ww, pr[k]);
      double s = 0, sw = 0;
      for (std::size_t i = 0; i < yy.size(); ++i) {
        if (ee[i] == z) {
          s += ww[i] * yy[i];
          sw += ww[i];
        }
      }
      q[l * P + k] = s / sw;
    }
  }
  std::vector<double> rg(P), lw(P);
  double iop = 0, val = 0;
  for (std::size_t k = 0; k < P; ++k) {
    double mx = -HUGE_VAL, mn = HUGE_VAL;
    for (std::size_t l = 0; l < T; ++l) {
      mx = std::max(mx, q[l * P + k]);
      mn = std::min(mn, q[l * P + k]);
    }
    rg[k] = mx - mn;
    lw[k] = mn;
    iop += rg[k];
    val += mn;
  }
  Frame qf;
  qf.num("prob", pr);
  for (std::size_t l = 0; l < T; ++l) qf.num(t.lev[l].c_str(), std::vector<double>(q.begin() + static_cast<std::ptrdiff_t>(l * P), q.begin() + static_cast<std::ptrdiff_t>((l + 1) * P)));
  qf.num("range", rg);
  qf.num("low", lw);
  const double sv[2] = {iop / static_cast<double>(P), val / static_cast<double>(P)};
  static const char *const sn[] = {"iop", "value"};
  int nb = 0;
  for (char x : bad) nb += x != 0;
  put(out, "q", qf.o);
  put(out, "sum", nvec(2, sn, sv));
  put(out, "n", nv);
  put(out, "ndrop", vnum(nb));
  return true;
}

// ---- fdrep ---------------------------------------------------------------

inline void fdone(std::vector<double> &v, const Fml &g, double lam) {
  const std::size_t n = v.size();
  std::vector<int> lv;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isnan(v[i]) && g.code[i] >= 0 && std::find(lv.begin(), lv.end(), g.code[i]) == lv.end()) lv.push_back(g.code[i]);
  }
  if (lv.empty()) return;
  std::sort(lv.begin(), lv.end());
  std::vector<double> u(n, 0.0);
  std::vector<std::vector<double>> srt;
  for (int l : lv) {
    std::vector<std::size_t> k;
    for (std::size_t i = 0; i < n; ++i) {
      if (!std::isnan(v[i]) && g.code[i] == l) k.push_back(i);
    }
    std::vector<double> s;
    for (std::size_t i : k) s.push_back(v[i]);
    std::sort(s.begin(), s.end());
    // average ranks
    for (std::size_t i : k) {
      const double lt = static_cast<double>(std::lower_bound(s.begin(), s.end(), v[i]) - s.begin());
      const double le = static_cast<double>(std::upper_bound(s.begin(), s.end(), v[i]) - s.begin());
      u[i] = ((lt + 1 + le) / 2) / static_cast<double>(s.size());
    }
    srt.push_back(s);
  }
  std::vector<double> nv(v);
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(v[i]) || g.code[i] < 0) continue;
    std::vector<double> qs;
    for (const auto &s : srt) {
      const double m = std::ceil(u[i] * static_cast<double>(s.size()) - 1e-9);
      qs.push_back(s[sat<std::size_t>(std::max(1.0, m)) - 1]);
    }
    std::sort(qs.begin(), qs.end());
    const std::size_t K = qs.size();
    const double med = K % 2 ? qs[K / 2] : (qs[K / 2 - 1] + qs[K / 2]) / 2;
    nv[i] = (1 - lam) * v[i] + lam * med;
  }
  v = nv;
}

bool fdrep(Ctx &c, Val &out) {
  double lam = 1;
  if (c.has("lambda")) {
    lam = val1(c["lambda"]);
    if (!(lam >= 0 && lam <= 1)) return c.fail("`lambda` must be between 0 and 1.");
  }
  const Val &x = c["x"];
  bool narm = false;
  CK(fmflag(c, "narm", narm));
  // vector, matrix (rows) or data frame (columns)
  int form = 0;
  std::size_t n = 0;
  if (x.t == Val::OBJ) {
    form = 2;
    n = x.a.empty() ? 0 : vlen(x.a[0]);
  } else if (x.t == Val::ARR && !x.a.empty() && x.a[0].t == Val::ARR) {
    form = 1;
    n = x.a.size();
  } else {
    n = vlen(x);
  }
  if (n == 0) return c.fail("`x` must be a vector, a matrix or a data frame with rows.");
  Fml g;
  CK(fmlab(c, c["grp"], "grp", n, g));
  int nm = 0;
  for (int k : g.code) nm += k < 0;
  if (nm > 0 && !narm) return c.fail("%d groups are missing: `narm = TRUE` leaves those rows.", nm);
  std::vector<std::string> cols;
  if (form == 0) {
    std::vector<double> v;
    CK(fmnum(c, x, "x", n, v));
    fdone(v, g, lam);
    Val o = varr();
    for (double d : v) o.a.push_back(std::isnan(d) ? Val() : vnum(d));
    put(out, "x", unbox(o));
    cols.push_back("x");
  } else if (form == 1) {
    Fmm M;
    CK(fmmat(c, x, "x", n, false, M));
    std::vector<double> r(n * M.p());
    for (std::size_t j = 0; j < M.p(); ++j) {
      std::vector<double> v(M.v.begin() + static_cast<std::ptrdiff_t>(j * n), M.v.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
      fdone(v, g, lam);
      for (std::size_t i = 0; i < n; ++i) r[j * n + i] = std::isnan(v[i]) ? NA : v[i];
      cols.push_back(M.nm[j]);
    }
    put(out, "x", vmat(r, sat<int>(n), sat<int>(M.p())));
  } else {
    Val o = vobj();
    for (std::size_t j = 0; j < x.k.size(); ++j) {
      bool numc = x.a[j].t == Val::ARR;
      double dd = 0.0;
      for (const Val &e : x.a[j].a) numc = numc && (e.t == Val::NUM || e.t == Val::NUL || snum(e, dd));
      if (!numc) {
        put(o, x.k[j].c_str(), x.a[j]);
        continue;
      }
      std::vector<double> v;
      CK(fmnum(c, x.a[j], x.k[j].c_str(), n, v));
      fdone(v, g, lam);
      Val cv = varr();
      for (double d : v) cv.a.push_back(std::isnan(d) ? Val() : vnum(d));
      put(o, x.k[j].c_str(), cv);
      cols.push_back(x.k[j]);
    }
    if (cols.empty()) return c.fail("`x` must have a numeric column.");
    put(out, "x", o);
  }
  put(out, "cols", unbox(vstrs(cols)));
  put(out, "lambda", vnum(lam));
  return true;
}

// ---- ladrbd --------------------------------------------------------------

bool ladrbd(Ctx &c, Val &out) {
  Dv L;
  CK(num(c, c["loss"], "loss", L));
  double eta = 0.01;
  if (c.has("eta")) {
    eta = val1(c["eta"]);
    if (!(eta > 0) || !std::isfinite(eta)) return c.fail("`eta` must be positive.");
  }
  const std::size_t n = L.n();
  std::vector<double> t(n), rel(n);
  std::vector<int> nw(n);
  double best = HUGE_VAL;
  for (std::size_t i = 0; i < n; ++i) {
    // R's round(): to the even neighbour at an exact half. The bound is
    // rounded to a double first, as R stores it: with excess precision
    // (x87) best - eta would be compared unrounded, and a loss equal to
    // the rounded bound would count as below it
    const double lim = best - eta;
    if (L[i] < lim) best = eta * std::nearbyint(L[i] / eta);
    rel[i] = best;
    t[i] = static_cast<double>(i + 1);
    nw[i] = i == 0 || rel[i] != rel[i - 1];
  }
  Frame tab;
  tab.num("t", t);
  tab.num("loss", L.v);
  tab.num("released", rel);
  tab.lgl("new", nw.data(), n);
  put(out, "tab", tab.o);
  put(out, "best", vnum(rel[n - 1]));
  put(out, "eta", vnum(eta));
  return true;
}

}  // namespace vr
