// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Queues and forecasts from the operations books (R/mgq.R and the other
// R files of wp6a) for clab_jrun(): each entry mirrors the R function of
// its name, with the same checks in the same order and words and the
// same formulas in the same order of operations.

namespace w6a {

inline bool one(Ctx &c, const char *nm, double def, bool req, double &x, double mn = -HUGE_VAL,
                bool pos = false, bool whole = false) {
  Nv d;
  if (req) {
    CK(cknum(c, c[nm], nm, d, true, mn, HUGE_VAL, pos, whole));
  } else {
    CK(cknumd(c, nm, def, d, mn, HUGE_VAL, pos, whole));
  }
  x = d[0];
  return true;
}

// Erlang C probability of waiting from the Erlang B recursion (.w6erc).
inline double erc(double r, double cc) {
  double b = 1;
  for (double k = 1; k <= cc; ++k) b = r * b / (k + r * b);
  return b / (1 - r / cc * (1 - b));
}

bool mgq(Ctx &c, Val &out) {
  double lam, mu, cs2, cc, ca2;
  CK(one(c, "lam", 0, true, lam, -HUGE_VAL, true));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  CK(one(c, "cs2", 1, false, cs2, 0));
  CK(one(c, "c", 1, false, cc, 1, false, true));
  CK(one(c, "ca2", 1, false, ca2, 0));
  const double r = lam / mu, rho = r / cc;
  if (rho >= 1) {
    return ckstop(c, "the utilisation `lam / (c mu)` = %.15g is not below 1: the queue grows without bound", rho);
  }
  const double pw = erc(r, cc);
  const bool pk = cc == 1 && ca2 == 1;
  const double wq = (ca2 + cs2) / 2 * pw / (cc * (1 - rho)) / mu, w = wq + 1 / mu;
  out = vobj();
  put(out, "lam", vnum(lam));
  put(out, "mu", vnum(mu));
  put(out, "c", vnum(cc));
  put(out, "cs2", vnum(cs2));
  put(out, "ca2", vnum(ca2));
  put(out, "rho", vnum(rho));
  put(out, "pw", vnum(pw));
  put(out, "wq", vnum(wq));
  put(out, "w", vnum(w));
  put(out, "lq", vnum(lam * wq));
  put(out, "l", vnum(lam * w));
  put(out, "method", vstr(pk ? "PK" : "AC"));
  return true;
}

// A whole number from mn, or Inf (left out, or "Inf"): the `k` and `src`
// of bdq().
inline bool wholeinf(Ctx &c, const char *nm, double mn, double &x) {
  x = HUGE_VAL;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  if (o.t == Val::STR && o.s == "Inf") return true;
  return one(c, nm, 0, true, x, mn, false, true);
}

bool bdq(Ctx &c, Val &out) {
  double lam, mu, cc, k, src, mu0, ks;
  CK(one(c, "lam", 0, true, lam, -HUGE_VAL, true));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  CK(one(c, "c", 1, false, cc, 1, false, true));
  CK(wholeinf(c, "k", cc, k));
  CK(wholeinf(c, "src", 1, src));
  CK(one(c, "mu0", mu, false, mu0, -HUGE_VAL, true));
  CK(one(c, "ks", 0, false, ks, 0, false, true));
  const double top = std::min(k, src), rho = lam / (cc * mu);
  const bool fin = std::isfinite(top);
  if (!fin && rho >= 1) {
    return ckstop(c, "the utilisation `lam / (c mu)` = %.15g is not below 1 with no limit: give `k` or `src`", rho);
  }
  const std::size_t nn = static_cast<std::size_t>(fin ? top : std::max(cc, ks));
  std::vector<double> bir(nn + 1), lp(nn + 1, 0.0), p(nn + 1);
  for (std::size_t n = 0; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    bir[n] = std::isfinite(src) ? (src - dn) * lam : lam;
    if (n > 0) {
      const double de = std::min(dn, cc) * (dn < ks ? mu0 : mu);
      lp[n] = lp[n - 1] + (std::log(bir[n - 1]) - std::log(de));
    }
  }
  const double mx = *std::max_element(lp.begin(), lp.end());
  for (std::size_t n = 0; n <= nn; ++n) p[n] = std::exp(lp[n] - mx);
  const double g = fin ? 0 : rho / (1 - rho), g2 = fin ? 0 : rho / ((1 - rho) * (1 - rho));
  long double tot = 0;
  for (double e : p) tot += e;
  tot += p[nn] * g;
  for (double &e : p) e = static_cast<double>(e / tot);
  const double pn = p[nn], tl = pn * g, dnn = static_cast<double>(nn);
  long double l = 0, lq = 0, bs = 0, le = 0;
  for (std::size_t n = 0; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    l += dn * p[n];
    lq += std::max(dn - cc, 0.0) * p[n];
    bs += std::min(dn, cc) * p[n];
    if (n < nn) le += bir[n] * p[n];
  }
  const double L = static_cast<double>(l) + pn * (dnn * g + g2);
  const double Lq = static_cast<double>(lq) + pn * ((dnn - cc) * g + g2);
  const double B = static_cast<double>(bs) + cc * tl;
  const double leff = fin ? static_cast<double>(le) : lam;
  out = vobj();
  put(out, "p", vnums(p));
  put(out, "ptail", vnum(tl));
  put(out, "l", vnum(L));
  put(out, "lq", vnum(Lq));
  put(out, "w", vnum(L / leff));
  put(out, "wq", vnum(Lq / leff));
  put(out, "leff", vnum(leff));
  put(out, "pk", vnum(fin ? pn : 0));
  put(out, "lost", vnum(fin ? bir[nn] * pn : 0));
  put(out, "idle", vnum(1 - B / cc));
  put(out, "rho", vnum(rho));
  put(out, "lam", vnum(lam));
  put(out, "mu", vnum(mu));
  put(out, "c", vnum(cc));
  put(out, "k", vnum(k));
  put(out, "src", vnum(src));
  put(out, "mu0", vnum(mu0));
  put(out, "ks", vnum(ks));
  return true;
}

}  // namespace w6a
