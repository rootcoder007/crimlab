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

}  // namespace w6a
