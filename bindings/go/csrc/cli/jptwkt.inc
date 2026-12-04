// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Points from coordinates (src/ptwkt.cpp), for every binding that is not R.
//
// ptwkt.h is named the way jrun.cpp names crimlab.h and cfr.h: the source
// directory is on the include path of every build, each of which copies or
// points at it, so no layout-specific relative path belongs here.
#include "ptwkt.h"

bool ptwktj(Ctx &c, Val &out) {
  Dv a, b;
  CK(num(c, c["lon"], "lon", a));
  CK(num(c, c["lat"], "lat", b));
  if (a.n() != b.n()) {
    return c.fail("`lon` and `lat` differ in length: %lld and %lld.",
                  sat<long long>(a.n()), sat<long long>(b.n()));
  }
  out = vstrs(ptwkt::wkt(a.v.data(), b.v.data(), a.n()));
  return true;
}
