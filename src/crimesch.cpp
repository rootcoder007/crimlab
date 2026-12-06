// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The incident table's schema (crimesch.h).
#include "crimesch.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include "kutil.h"
#include "ptwkt.h"

namespace crimesch {

const char *const need[11] = {"uid",            "year",       "month",        "day",    "date_single",
                              "offence_against", "offence_group", "offence_code", "location_type",
                              "longitude",      "latitude"};

namespace {

const Col *find(const std::vector<Col> &c, const char *nm) {
  for (const Col &k : c) {
    if (k.nm == nm) return &k;
  }
  return nullptr;
}

// The number a row of text names, as as.numeric() reads it (space around it
// ignored). False when it names none.
bool parse(const std::string &s, double &v) {
  const std::size_t a = s.find_first_not_of(" \t\n\r\f\v");
  if (a == std::string::npos) return false;
  const std::size_t b = s.find_last_not_of(" \t\n\r\f\v");
  const std::string t = s.substr(a, b - a + 1);
  char *end = nullptr;
  v = std::strtod(t.c_str(), &end);
  return end != t.c_str() && *end == '\0';
}

// The numbers of a column of n rows, NaN where the row holds nothing: the
// number it holds, or the number its text names.
bool nums(const Col *k, std::size_t n, std::vector<double> &o, const char *nm, std::string &err) {
  o.assign(n, kutil::nan());
  for (std::size_t i = 0; i < n && i < k->n(); ++i) {
    if (k->m[i]) continue;
    double v = i < k->x.size() ? k->x[i] : kutil::nan();
    if (std::isnan(v) && !parse(k->s[i], v)) {
      err = std::string("column `") + nm + "` does not hold numbers";
      return false;
    }
    o[i] = v;
  }
  return true;
}

// The whole numbers of a column of n rows, in the range of R's integer, NaN
// where the row holds nothing. A value that is not a whole number, or text
// that names no number, is an error naming the column rather than a silent NA.
bool wholes(const Col *k, std::size_t n, std::vector<double> &o, const char *nm, std::string &err) {
  o.assign(n, kutil::nan());
  for (std::size_t i = 0; i < n && i < k->n(); ++i) {
    if (k->m[i]) continue;
    double v = i < k->x.size() ? k->x[i] : kutil::nan();
    if (std::isnan(v) && !parse(k->s[i], v)) v = kutil::nan();
    if (std::isnan(v) || v != std::trunc(v) || v < std::numeric_limits<int>::min() ||
        v > std::numeric_limits<int>::max()) {
      err = std::string("column `") + nm + "` does not hold whole numbers";
      return false;
    }
    o[i] = v;
  }
  return true;
}

// The day number of the text "YYYY-MM-DD", and nothing else: the form the
// internal table writes a date in, and the form it reads one back from.
bool iso(const std::string &s, int &y, int &m, int &d) {
  if (s.size() != 10 || s[4] != '-' || s[7] != '-') return false;
  static const int at[3] = {0, 5, 8}, len[3] = {4, 2, 2};
  int v[3] = {0, 0, 0};
  for (int f = 0; f < 3; ++f) {
    for (int i = 0; i < len[f]; ++i) {
      const char c = s[static_cast<std::size_t>(at[f] + i)];
      if (c < '0' || c > '9') return false;
      v[f] = v[f] * 10 + (c - '0');
    }
  }
  y = v[0];
  m = v[1];
  d = v[2];
  return true;
}

}  // namespace

bool gday(int y, int m, int d, double &o) {
  static const int dm[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  if (m < 1 || m > 12) return false;
  const bool leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
  if (d < 1 || d > (m == 2 && leap ? 29 : dm[m - 1])) return false;
  // the days from the civil date to 1970-01-01 (Hinnant 2013): the era of
  // four hundred years holds 146097 days, and March opens its year so that
  // the leap day falls at its end
  const int yy = m <= 2 ? y - 1 : y;
  const int era = (yy >= 0 ? yy : yy - 399) / 400;
  const int yoe = yy - era * 400;
  const int doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const int doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  o = static_cast<double>(era) * 146097 + doe - 719468;
  return true;
}

bool check(const std::vector<Col> &c, std::string &err) {
  std::string miss;
  int nmiss = 0;
  for (const char *nm : need) {
    if (find(c, nm) != nullptr) continue;
    ++nmiss;
    if (!miss.empty()) miss += ", ";
    miss += nm;
  }
  if (nmiss > 0) {
    char n[16];
    std::snprintf(n, sizeof n, "%d", nmiss);
    err = std::string("`d` is missing ") + n + " of the eleven columns of an incident table: " + miss;
    return false;
  }
  const Col *ds = find(c, "date_single");
  for (std::size_t i = 0; i < ds->n(); ++i) {
    if (ds->m[i] || (i < ds->x.size() && !std::isnan(ds->x[i]))) continue;
    int y = 0, m = 0, d = 0;
    double o = 0;
    if (!iso(ds->s[i], y, m, d) || !gday(y, m, d, o)) {
      err = "column `date_single` does not hold dates";
      return false;
    }
  }
  const std::size_t n = ds->n();
  std::vector<double> tmp;
  for (int j = 1; j <= 3; ++j) {
    if (!wholes(find(c, need[j]), n, tmp, need[j], err)) return false;
  }
  for (int j = 9; j < 11; ++j) {
    if (!nums(find(c, need[j]), n, tmp, need[j], err)) return false;
  }
  return true;
}

bool build(const std::vector<Col> &c, Frame &f, std::string &err) {
  if (!check(c, err)) return false;
  const Col *k[11];
  std::size_t n = 0;
  for (int j = 0; j < 11; ++j) {
    k[j] = find(c, need[j]);
    n = std::max(n, k[j]->n());
  }
  // A table longer than this is not an incident table, and saying so keeps the
  // compiler from having to allow for a column of 2^63 rows: at -O3 it refuses
  // that as a possible overflow, which is a fair reading of an unbounded size.
  constexpr std::size_t kMaxRows = 100000000;
  if (n > kMaxRows) {
    err = "the table has more rows than the schema reader will take";
    return false;
  }
  // the order of the internal form: the eleven columns of the table, and the
  // geometry that ptwkt() makes of the two coordinates at their end
  static const char *const nm[12] = {"uid",    "date",          "year",          "month",
                                     "day",    "offence_against", "offence_group", "offence_code",
                                     "location_type", "longitude", "latitude",      "geometry"};
  f.n = n;
  f.col.assign(12, Col());
  for (int j = 0; j < 12; ++j) {
    f.col[static_cast<std::size_t>(j)].nm = nm[j];
    f.col[static_cast<std::size_t>(j)].m.assign(n, 0);
  }
  std::vector<double> year, month, day, lon, lat;
  for (int j = 1; j <= 3; ++j) {
    std::vector<double> &v = j == 1 ? year : j == 2 ? month : day;
    if (!wholes(k[j], n, v, need[j], err)) return false;
  }
  if (!nums(k[9], n, lon, "longitude", err) || !nums(k[10], n, lat, "latitude", err)) return false;
  // date_single where it gives one, otherwise the date of the three parts
  std::vector<double> date(n, kutil::nan());
  for (std::size_t i = 0; i < n; ++i) {
    if (k[4]->m[i]) continue;
    if (i < k[4]->x.size() && !std::isnan(k[4]->x[i])) {
      date[i] = k[4]->x[i];
      continue;
    }
    int y = 0, m = 0, d = 0;
    if (i < k[4]->s.size() && iso(k[4]->s[i], y, m, d) && gday(y, m, d, date[i])) continue;
    err = "column `date_single` does not hold dates";
    return false;
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isnan(date[i])) continue;
    if (std::isnan(year[i]) || std::isnan(month[i]) || std::isnan(day[i])) continue;
    if (!gday(static_cast<int>(year[i]), static_cast<int>(month[i]), static_cast<int>(day[i]), date[i])) {
      char at[32];
      std::snprintf(at, sizeof at, "%lld", static_cast<long long>(i + 1));
      err = std::string("`year`, `month` and `day` name no date in row ") + at;
      return false;
    }
  }
  // the identifier and the four descriptors, as the binding writes text
  for (int j : {0, 5, 6, 7, 8}) {
    const Col &s = *k[j];
    Col &o = f.col[static_cast<std::size_t>(j)];
    o.s.assign(n, std::string());
    for (std::size_t i = 0; i < n; ++i) {
      if (i < s.n() && !s.m[i]) {
        o.s[i] = s.s[i];
        continue;
      }
      o.m[i] = 1;
    }
  }
  f.col[1].x = date;
  f.col[2].x = year;
  f.col[3].x = month;
  f.col[4].x = day;
  f.col[9].x = lon;
  f.col[10].x = lat;
  for (int j : {1, 2, 3, 4, 9, 10}) {
    Col &o = f.col[static_cast<std::size_t>(j)];
    for (std::size_t i = 0; i < n; ++i) o.m[i] = std::isnan(o.x[i]) ? 1 : 0;
  }
  // the geometry: a POINT for each pair, nothing for a row without both
  Col &g = f.col[11];
  g.s = ptwkt::wkt(lon.data(), lat.data(), n);
  for (std::size_t i = 0; i < n; ++i) g.m[i] = g.s[i].empty() ? 1 : 0;
  return true;
}

}  // namespace crimesch
