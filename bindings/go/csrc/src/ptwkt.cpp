// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Point geometry as text (ptwkt.h).
#include "ptwkt.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace ptwkt {

namespace {

// the digits of x in exponent form, expanded to plain decimal
std::string expand(const std::string &s) {
  const std::size_t e = s.find('e');
  if (e == std::string::npos) return s;
  const int ex = std::atoi(s.c_str() + e + 1);
  std::string mant = s.substr(0, e);
  bool neg = false;
  if (!mant.empty() && mant[0] == '-') {
    neg = true;
    mant.erase(0, 1);
  }
  const std::size_t dot = mant.find('.');
  int at = dot == std::string::npos ? static_cast<int>(mant.size())
                                    : static_cast<int>(dot);
  std::string d = mant;
  if (dot != std::string::npos) d.erase(dot, 1);
  at += ex;
  std::string out;
  if (at <= 0) {
    out = "0." + std::string(static_cast<std::size_t>(-at), '0') + d;
  } else if (at >= static_cast<int>(d.size())) {
    out = d + std::string(static_cast<std::size_t>(at) - d.size(), '0');
  } else {
    out = d.substr(0, static_cast<std::size_t>(at)) + "." +
          d.substr(static_cast<std::size_t>(at));
  }
  return neg ? "-" + out : out;
}

} // namespace

std::string num(double x) {
  if (!std::isfinite(x)) return std::string();
  // the shortest form that reads back as the same double, which is what keeps
  // -73.95 as -73.95 rather than the nearest 15-digit decimal to it
  char buf[64];
  for (int p = 1; p <= 17; ++p) {
    std::snprintf(buf, sizeof buf, "%.*g", p, x);
    if (std::strtod(buf, nullptr) == x) break;
  }
  std::string s = expand(std::string(buf));
  const std::size_t dot = s.find('.');
  if (dot != std::string::npos) {
    std::size_t last = s.find_last_not_of('0');
    if (last == dot) --last;
    s.erase(last + 1);
  }
  if (s == "-0") s = "0";
  return s;
}

std::vector<std::string> wkt(const double *lon, const double *lat, std::size_t n) {
  std::vector<std::string> r(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double a = lon[i];
    const double b = lat[i];
    if (std::isnan(a) || std::isnan(b)) {
      r[i].clear();
      continue;
    }
    r[i] = "POINT (" + num(a) + " " + num(b) + ")";
  }
  return r;
}

} // namespace ptwkt
