// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// The CSV reader of the R package (bod.cpp) and of the network clients
// (cli/jweb.inc): one copy.
#ifndef CLAB_CSVRD_H
#define CLAB_CSVRD_H

#include <climits>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "crimlab.h"

namespace clab_csv {

inline bool utf8ok(const std::string &s) {
  return s.size() <= static_cast<std::size_t>(INT_MAX) &&
         clab_utf8ok(s.data(), static_cast<int>(s.size())) == 1;
}

// CSV (RFC 4180) from the bytes of a file: records end at LF or CRLF (the
// last may lack it), fields are separated by commas, a field in double
// quotes may hold commas, line ends and doubled quotes; a UTF-8 byte order
// mark is skipped. A blank line is a row of a one-column table (its value
// missing) and no row of a wider one, as read.csv() skips it. A field that
// is empty or NA is
// missing. Bytes that are not valid UTF-8 are written <xx>, as the
// package's messages write them. The first record is the header, its
// names as they are.
struct Csv {
  int code = 0;  // 0, or the refusal: 1 ragged, 2 a quote inside a field
                 // not quoted, 3 a quote never closed, 4 text after a
                 // closing quote, 5 a NUL byte, 6 no header, 7 more
                 // rows than the most asked for (line: where it starts)
  long line = 0, nf = 0, nh = 0;
  std::vector<std::vector<std::string>> col;  // the header's fields first
  std::vector<std::vector<char>> na;
};

// the field f, valid UTF-8 (invalid bytes as <xx>)
inline std::string u8fix(const std::string &f) {
  if (utf8ok(f)) return f;
  std::string o;
  for (std::size_t i = 0; i < f.size();) {
    // the longest valid prefix from i: one character, or the byte escaped
    std::size_t k = 1;
    const unsigned char c = static_cast<unsigned char>(f[i]);
    const std::size_t n = c >= 0xf0 ? 4 : c >= 0xe0 ? 3 : c >= 0xc0 ? 2 : 1;
    if (n > 1 && i + n <= f.size() && utf8ok(f.substr(i, n))) k = n;
    if (k == 1 && c >= 0x80) {
      char b[8];
      std::snprintf(b, sizeof b, "<%02x>", c);
      o += b;
    } else {
      o.append(f, i, k);
    }
    i += k;
  }
  return o;
}

// maxrows: the most rows to read (-1: no limit); the reader stops at the
// next one, before it is kept, with code 7.
inline void csv(const char *p, const char *e, Csv &r, long maxrows = -1) {
  if (e - p >= 3 && std::memcmp(p, "\xef\xbb\xbf", 3) == 0) p += 3;
  long line = 1, start = 1;
  std::vector<std::string> rec;
  std::vector<char> rna;
  std::string f;
  bool blank = false;  // the record is a blank line
  auto fail = [&](int c, long l) {
    r.code = c;
    r.line = l;
  };
  // the record just read: the header, or a row of as many fields
  auto put = [&]() {
    if (blank && r.nh > 1) {
      rec.clear();
      rna.clear();
      return;
    }
    if (r.col.empty()) {
      r.nh = static_cast<long>(rec.size());
      r.col.resize(rec.size());
      r.na.resize(rec.size());
      for (std::size_t j = 0; j < rec.size(); ++j) r.col[j].push_back(rec[j]);
      for (std::size_t j = 0; j < rec.size(); ++j) r.na[j].push_back(0);
    } else if (static_cast<long>(rec.size()) != r.nh) {
      fail(1, start);
      r.nf = static_cast<long>(rec.size());
      return;
    } else {
      for (std::size_t j = 0; j < rec.size(); ++j) {
        r.col[j].push_back(rec[j]);
        r.na[j].push_back(rna[j]);
      }
    }
    rec.clear();
    rna.clear();
  };
  while (p < e && r.code == 0) {
    // one field
    f.clear();
    blank = rec.empty() && (*p == '\n' || (*p == '\r' && p + 1 < e && p[1] == '\n'));
    if (*p == '"') {
      const long ql = line;
      ++p;
      for (;;) {
        if (p == e) return fail(3, ql);
        if (*p == '"') {
          if (p + 1 < e && p[1] == '"') {
            f += '"';
            p += 2;
            continue;
          }
          ++p;
          break;
        }
        if (*p == 0) return fail(5, line);
        if (*p == '\n') ++line;
        f += *p++;
      }
      if (p < e && *p != ',' && *p != '\n' && !(*p == '\r' && p + 1 < e && p[1] == '\n')) {
        return fail(4, line);
      }
    } else {
      while (p < e && *p != ',' && *p != '\n' && !(*p == '\r' && p + 1 < e && p[1] == '\n')) {
        if (*p == '"') return fail(2, line);
        if (*p == 0) return fail(5, line);
        f += *p++;
      }
    }
    rec.push_back(u8fix(f));
    rna.push_back(f.empty() || f == "NA");
    if (p < e && *p == ',') {
      ++p;
      if (p == e) {
        // a comma at the very end: one more, empty, field
        rec.emplace_back();
        rna.push_back(1);
      } else {
        continue;
      }
    } else if (p < e) {
      p += *p == '\r' ? 2 : 1;
      ++line;
    }
    put();
    if (maxrows >= 0 && r.code == 0 && !r.col.empty() && static_cast<long>(r.col[0].size()) - 1 > maxrows) {
      fail(7, start);
      return;
    }
    start = line;
  }
  if (r.code == 0 && r.col.empty()) r.code = 6;
}

}  // namespace clab_csv

#endif
