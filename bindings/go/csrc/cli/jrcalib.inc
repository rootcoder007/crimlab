// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// rcalib() (R/rcalib.R): logistic (Platt), beta and isotonic
// recalibration of a risk score, with the checks of R/rcalib.R in their
// words. The logistic fits use clab_lgtregw() (Newton, tol 1e-10, 100
// steps) where R uses glm.fit(): they agree to about 1e-9. Included after
// jlearn.inc and jx.inc.

namespace jrcal {

// weighted logistic fit of y on the columns of x (n by p, column-major),
// rows of weight 0 left out; false when it fails (separation, collinear)
inline bool lfit(const std::vector<double> &x, int n, int p, const std::vector<double> &y,
                 const std::vector<double> &w, std::vector<double> &cf) {
  std::vector<double> xs, ys, ws;
  int m = 0;
  for (int i = 0; i < n; ++i) {
    if (w[sat<std::size_t>(i)] > 0) ++m;
  }
  xs.reserve(sat<std::size_t>(m) * sat<std::size_t>(p));
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) {
      if (w[sat<std::size_t>(i)] > 0) xs.push_back(x[sat<std::size_t>(i) + sat<std::size_t>(j) * sat<std::size_t>(n)]);
    }
  }
  for (int i = 0; i < n; ++i) {
    if (w[sat<std::size_t>(i)] > 0) {
      ys.push_back(y[sat<std::size_t>(i)]);
      ws.push_back(w[sat<std::size_t>(i)]);
    }
  }
  const std::size_t q = sat<std::size_t>(p) + 1;
  std::vector<double> wk(2 * q * q + 4 * q), se(q);
  std::vector<int> iw(sat<std::size_t>(m));
  cf.assign(q, 0.0);
  double dev = 0;
  if (m <= p + 1) return false;
  const int rc = clab_lgtregw(xs.data(), m, p, ys.data(), ws.data(), 1e-10, 100, cf.data(), se.data(), &dev,
                              wk.data(), iw.data());
  if (rc != CLAB_OK) return false;
  for (double v : cf) {
    if (!std::isfinite(v)) return false;
  }
  return true;
}

inline double plg(double e) { return 1 / (1 + std::exp(-e)); }
inline double qlg(double p) { return std::log(p / (1 - p)); }

struct Map {
  int meth = 0, link = 0;  // platt isotonic beta; logit identity
  std::vector<double> cf, lo, pr, bn;
  double at(double v) const {
    if (meth == 1) {
      const auto it = std::upper_bound(lo.begin(), lo.end(), v);
      const std::size_t k = it == lo.begin() ? 0 : sat<std::size_t>(it - lo.begin()) - 1;
      return pr[k];
    }
    if (meth == 0) return plg(cf[0] + cf[1] * (link == 0 ? qlg(v) : v));
    return plg(cf[0] + cf[1] * std::log(v) - cf[2] * std::log1p(-v));
  }
};

// pool adjacent violators over the distinct scores of positive weight
inline void iso(const std::vector<double> &s, const std::vector<double> &y, const std::vector<double> &w, Map &m) {
  std::vector<std::size_t> o;
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (w[i] > 0) o.push_back(i);
  }
  std::stable_sort(o.begin(), o.end(), [&s](std::size_t a, std::size_t b) { return s[a] < s[b]; });
  std::vector<double> bw, by;
  m.lo.clear();
  m.bn.clear();
  for (std::size_t q = 0; q < o.size(); ++q) {
    const std::size_t i = o[q];
    if (q > 0 && s[i] == s[o[q - 1]]) {
      bw.back() += w[i];
      by.back() += w[i] * y[i];
      m.bn.back() += 1;
    } else {
      m.lo.push_back(s[i]);
      bw.push_back(w[i]);
      by.push_back(w[i] * y[i]);
      m.bn.push_back(1);
    }
    while (bw.size() > 1 && by[bw.size() - 2] / bw[bw.size() - 2] >= by.back() / bw.back()) {
      const std::size_t t = bw.size() - 1;
      bw[t - 1] += bw[t];
      by[t - 1] += by[t];
      m.bn[t - 1] += m.bn[t];
      bw.pop_back();
      by.pop_back();
      m.bn.pop_back();
      m.lo.pop_back();
    }
  }
  m.pr.clear();
  for (std::size_t k = 0; k < bw.size(); ++k) m.pr.push_back(by[k] / bw[k]);
}

// brier, log loss, calibration intercept and slope
inline std::vector<double> meas(const std::vector<double> &p, const std::vector<double> &y,
                                const std::vector<double> &w) {
  bool ok = true;
  for (double v : p) ok = ok && v >= 0 && v <= 1;
  std::vector<double> r(4, NA);
  if (!ok) return r;
  double sw = 0, b = 0, l = 0;
  std::vector<double> lq(p.size());
  for (std::size_t i = 0; i < p.size(); ++i) {
    const double q = std::fmin(std::fmax(p[i], 1e-15), 1 - 1e-15);
    sw += w[i];
    b += w[i] * (y[i] - p[i]) * (y[i] - p[i]);
    l -= w[i] * (y[i] * std::log(q) + (1 - y[i]) * std::log1p(-q));
    lq[i] = qlg(q);
  }
  r[0] = b / sw;
  r[1] = l / sw;
  std::vector<double> cf;
  if (lfit(lq, sat<int>(p.size()), 1, y, w, cf)) {
    r[2] = cf[0];
    r[3] = cf[1];
  }
  return r;
}

inline bool y01(Ctx &c, const char *nm, std::size_t n, std::vector<double> &y) {
  std::vector<int> b;
  const Val &o = c[nm];
  Dv d;
  y.clear();
  if (readd(o, d) == NUM && d.n() == n) {
    for (double v : d.v) {
      if (v != 0 && v != 1) return c.fail("`%s` must be 0 or 1, one per score, %d, none missing.", nm, sat<int>(n));
    }
    y = d.v;
    return true;
  }
  if (readb(o, b) == NUM && b.size() == n) {
    for (int v : b) {
      if (v < 0) return c.fail("`%s` must be 0 or 1, one per score, %d, none missing.", nm, sat<int>(n));
      y.push_back(v);
    }
    return true;
  }
  return c.fail("`%s` must be 0 or 1, one per score, %d, none missing.", nm, sat<int>(n));
}

}  // namespace jrcal

bool rcalib(Ctx &c, Val &out) {
  using namespace jrcal;
  Map mp;
  CK(ckarg(c, "method", {"platt", "isotonic", "beta"}, mp.meth));
  CK(ckarg(c, "link", {"logit", "identity"}, mp.link));
  Dv sd;
  CK(num(c, c["score"], "score", sd));
  const std::size_t n = sd.n();
  std::vector<double> y, w(n, 1.0);
  CK(y01(c, "y", n, y));
  if (c.has("w")) {
    Dv wd;
    CK(num(c, c["w"], "w", wd, sat<std::int64_t>(n), 0.0));
    int pos = 0;
    for (double v : wd.v) pos += v > 0;
    if (pos < 2) return c.fail("`w` must be positive in at least two rows.");
    w = wd.v;
  }
  bool h0 = false, h1 = false;
  for (std::size_t i = 0; i < n; ++i) {
    h0 = h0 || (w[i] > 0 && y[i] == 0);
    h1 = h1 || (w[i] > 0 && y[i] == 1);
  }
  if (!(h0 && h1)) return c.fail("`y` must hold both 0 and 1 in rows of positive weight.");
  const bool p01 = mp.meth == 2 || (mp.meth == 0 && mp.link == 0);
  for (double v : sd.v) {
    if (p01 && (v <= 0 || v >= 1)) return c.fail("`score` must be strictly between 0 and 1 for this method.");
  }
  Dv nd;
  if (c.has("newscore")) {
    CK(num(c, c["newscore"], "newscore", nd));
    for (double v : nd.v) {
      if (p01 && (v <= 0 || v >= 1)) {
        return c.fail("`newscore` must be strictly between 0 and 1 for this method.");
      }
    }
  }
  const char *bad = "the logistic fit did not converge (separated outcomes?).";
  const int N = sat<int>(n);
  if (mp.meth == 1) {
    iso(sd.v, y, w, mp);
  } else if (mp.meth == 0) {
    std::vector<double> h(n);
    double mx0 = -HUGE_VAL, mn0 = HUGE_VAL, mx1 = -HUGE_VAL, mn1 = HUGE_VAL;
    for (std::size_t i = 0; i < n; ++i) {
      h[i] = mp.link == 0 ? qlg(sd[i]) : sd[i];
      if (w[i] <= 0) continue;
      if (y[i] == 0) {
        mx0 = std::fmax(mx0, h[i]);
        mn0 = std::fmin(mn0, h[i]);
      } else {
        mx1 = std::fmax(mx1, h[i]);
        mn1 = std::fmin(mn1, h[i]);
      }
    }
    if (mx0 <= mn1 || mx1 <= mn0 || !lfit(h, N, 1, y, w, mp.cf)) return c.fail("%s", bad);
  } else {
    std::vector<double> x(2 * n);
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = std::log(sd[i]);
      x[n + i] = -std::log1p(-sd[i]);
    }
    std::vector<double> cf;
    if (!lfit(x, N, 2, y, w, cf)) return c.fail("%s", bad);
    mp.cf = cf;
    if (mp.cf[1] < 0) {
      if (!lfit(std::vector<double>(x.begin() + sat<std::ptrdiff_t>(n), x.end()), N, 1, y, w, cf)) {
        return c.fail("%s", bad);
      }
      mp.cf = {cf[0], 0.0, cf[1]};
    }
    if (mp.cf[2] < 0) {
      if (mp.cf[1] == 0) {
        double sw = 0, sy = 0;
        for (std::size_t i = 0; i < n; ++i) {
          sw += w[i];
          sy += w[i] * y[i];
        }
        mp.cf = {qlg(sy / sw), 0.0, 0.0};
      } else {
        if (!lfit(std::vector<double>(x.begin(), x.begin() + sat<std::ptrdiff_t>(n)), N, 1, y, w, cf)) {
          return c.fail("%s", bad);
        }
        mp.cf = {cf[0], cf[1], 0.0};
      }
    }
  }
  std::vector<double> pc(n), pn(nd.n());
  for (std::size_t i = 0; i < n; ++i) pc[i] = mp.at(sd[i]);
  for (std::size_t i = 0; i < nd.n(); ++i) pn[i] = mp.at(nd[i]);
  std::vector<std::string> rows = {"calibration", "calibration"}, when = {"before", "after"};
  std::vector<std::vector<double>> ms = {meas(sd.v, y, w), meas(pc, y, w)};
  if (c.has("ynew")) {
    if (!c.has("newscore")) return c.fail("`ynew` needs `newscore`.");
    std::vector<double> yn, wn(nd.n(), 1.0);
    CK(y01(c, "ynew", nd.n(), yn));
    ms.push_back(meas(nd.v, yn, wn));
    ms.push_back(meas(pn, yn, wn));
    rows.insert(rows.end(), {"new", "new"});
    when.insert(when.end(), {"before", "after"});
  }
  static const char *const mn[] = {"platt", "isotonic", "beta"};
  static const char *const ln[] = {"logit", "identity"};
  out = vobj();
  put(out, "method", vstr(mn[mp.meth]));
  put(out, "link", vstr(ln[mp.link]));
  if (mp.meth == 0) {
    static const char *const nm[] = {"a", "b"};
    put(out, "coef", nvec(2, nm, mp.cf.data()));
    put(out, "knots", Val());
  } else if (mp.meth == 2) {
    static const char *const nm[] = {"c", "a", "b"};
    put(out, "coef", nvec(3, nm, mp.cf.data()));
    put(out, "knots", Val());
  } else {
    put(out, "coef", Val());
    Val k = vobj();
    put(k, "lo", vnums(mp.lo));
    put(k, "prob", vnums(mp.pr));
    put(k, "n", vnums(mp.bn));
    put(out, "knots", k);
  }
  put(out, "prob", unbox(vnums(pc)));
  put(out, "pnew", c.has("newscore") ? unbox(vnums(pn)) : Val());
  Val f = vobj();
  put(f, "rows", vstrs(rows));
  put(f, "when", vstrs(when));
  static const char *const fn[] = {"brier", "logloss", "cint", "cslope"};
  for (int k = 0; k < 4; ++k) {
    std::vector<double> col;
    for (const auto &m : ms) col.push_back(m[sat<std::size_t>(k)]);
    put(f, fn[k], vnums(col));
  }
  put(out, "fit", f);
  // as R: the scores, outcomes and weights the fit used
  put(out, "score", unbox(vnums(sd.v)));
  put(out, "y", unbox(vnums(y)));
  put(out, "w", unbox(vnums(w)));
  return true;
}
