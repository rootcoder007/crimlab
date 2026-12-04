// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The internal form of an incident table (src/crimesch.cpp), for every
// binding that is not R, with the checks of R/crimesch.R in their words.
//
// A data frame is an object of columns. The date is a day number, the days
// since 1970-01-01 that R's Date holds, or the ISO text "YYYY-MM-DD" that the
// internal form writes; a row without a coordinate is null, never a point at
// an origin that does not exist. The caller's other columns follow the twelve
// of the internal form unchanged.
#include "crimesch.h"

bool crimeschj(Ctx &c, Val &out) {
  std::vector<Dcol> cs;
  std::size_t n = 0;
  CK(dframe(c, c["d"], cs, n, "`d` must be a data frame"));
  std::vector<crimesch::Col> in(cs.size());
  for (std::size_t j = 0; j < cs.size(); ++j) {
    crimesch::Col &k = in[j];
    k.nm = cs[j].nm;
    k.x.assign(n, NaN);
    k.s.assign(n, std::string());
    k.m.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
      k.m[i] = cs[j].na[i];
      k.s[i] = cs[j].s[i];
      // a column of text is read as the numbers its text names, as R's
      // as.numeric() reads one
      if (!cs[j].na[i] && cs[j].ty == 0) k.x[i] = cs[j].x[i];
    }
  }
  crimesch::Frame f;
  std::string err;
  if (!crimesch::build(in, f, err)) return c.fail("%s", err.c_str());
  out = vobj();
  for (std::size_t j = 0; j < 12; ++j) {
    Val a = varr();
    for (std::size_t i = 0; i < f.n; ++i) {
      if (crimesch::Frame::istext(j)) {
        a.a.push_back(f.col[j].m[i] ? Val() : vstr(f.col[j].s[i]));
      } else {
        a.a.push_back(std::isnan(f.col[j].x[i]) ? Val() : vnum(f.col[j].x[i]));
      }
    }
    put(out, f.col[j].nm.c_str(), a);
  }
  // the caller's own columns, in their order, unchanged
  for (std::size_t j = 0; j < cs.size(); ++j) {
    bool isneed = false;
    for (const char *e : crimesch::need) isneed = isneed || cs[j].nm == e;
    if (!isneed) put(out, cs[j].nm.c_str(), *cs[j].v);
  }
  return true;
}
