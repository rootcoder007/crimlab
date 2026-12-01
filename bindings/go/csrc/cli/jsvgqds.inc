// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotsvg(): plot() of the results of qdes and qdesv as their R methods
// draw them (R/qdesp.R). Included by jsvg.inc inside namespace sv, after
// jsvgcyc.inc. Option: qdesv `what` "wq" (default) or "pd". (The target
// line of the R method plot.qdes(tgt = ) is not an option of plotsvg.)

// x, y, band and group of a series appended to a
inline void qdsadd(Grp &a, const std::vector<double> &x, const std::vector<double> &y,
                   const std::vector<double> &lo, const std::vector<double> &hi, const char *g) {
  for (std::size_t i = 0; i < x.size() && i < y.size(); ++i) {
    a.x.push_back(x[i]);
    a.y.push_back(y[i]);
    a.lo.push_back(i < lo.size() ? lo[i] : NA);
    a.hi.push_back(i < hi.size() ? hi[i] : NA);
    a.g.push_back(g);
  }
}
inline bool rqdes(In s) {
  CK(need(s, "qdes", {"curve"}));
  const Val &c = get(s.d, "curve");
  const std::vector<double> t = nv(c, "t");
  Grp a;
  qdsadd(a, t, nv(c, "pd"), nv(c, "pdlo"), nv(c, "pdhi"), "simulated");
  if (has(c, "px")) qdsadd(a, t, nv(c, "px"), {}, {}, "exact (Markov)");
  a.type = 'l';
  titled(a, "Probability of delay over the cycle", "Time", "P(N(t) >= s(t))");
  a.corner = wcorner(a);
  push(s, grp(s.f, a));
  return true;
}
inline bool rqdesv(In s) {
  CK(need(s, "qdesv", {"tab"}));
  const Val none;
  std::string w = "wq";
  if (!str1(s.c.in->t == Val::OBJ ? s.c["what"] : none, w) || (w != "wq" && w != "pd")) {
    return s.c.fail("`what` must be one of \"wq\", \"pd\".");
  }
  const Val &t = get(s.d, "tab");
  const std::vector<double> cv = nv(t, "cv2"), pk = nv(t, "pk");
  Grp a;
  qdsadd(a, cv, nv(t, w.c_str()), nv(t, (w + "lo").c_str()), nv(t, (w + "hi").c_str()), "simulated");
  bool any = false;
  for (double v : pk) any = any || std::isfinite(v);
  if (w == "wq" && any) qdsadd(a, cv, pk, {}, {}, "Pollaczek-Khinchine");
  a.type = 'o';
  const char *yl = w == "wq" ? "Mean wait" : "Probability of delay";
  titled(a, std::string(yl) + " against service variability", "Squared coefficient of variation of service", yl);
  a.corner = wcorner(a);
  push(s, grp(s.f, a));
  return true;
}
