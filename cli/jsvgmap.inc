// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The map specification as one self-contained HTML document (src/svgmap.cpp),
// for every binding that is not R.

bool svgmapj(Ctx &c, Val &out) {
  Dv a, b;
  CK(num(c, c["lon"], "lon", a));
  CK(num(c, c["lat"], "lat", b));
  if (a.n() != b.n()) {
    return c.fail("`lon` and `lat` differ in length: %lld and %lld.",
                  sat<long long>(a.n()), sat<long long>(b.n()));
  }
  std::string title = "Crime points";
  if (c.has("title")) {
    if (!lab(c["title"], title)) {
      return c.fail("`title` must be text.");
    }
  }
  double radius = 4;
  if (c.has("radius")) {
    radius = val1(c["radius"]);
    if (!(radius > 0)) return c.fail("`radius` must be one positive number.");
  }
  out = vstr(svgmap::html(a.v.data(), b.v.data(), a.n(), title, radius));
  return true;
}
