// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// The CSV reader of the R package (bod.cpp) and of the network clients
// (cli/jweb.inc): one copy. It reads a file whole (csv()) or as it is
// inflated (Rd::feed(), gunz::gunzips()), and keeps each column as one
// string of its cells and their ends, so that a table costs about its own
// text and 8 bytes a cell, never an object per cell.
#ifndef CLAB_CSVRD_H
#define CLAB_CSVRD_H

#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "crimlab.h"

namespace clab_csv {

inline bool utf8ok(const char *p, std::size_t n) {
  return n <= static_cast<std::size_t>(INT_MAX) && clab_utf8ok(p, static_cast<int>(n)) == 1;
}
inline bool utf8ok(const std::string &s) { return utf8ok(s.data(), s.size()); }

// One column: its cells one after another in t, cell i ending at e[i].
struct Col {
  std::string t;
  std::vector<std::size_t> e;
  std::size_t n() const { return e.size(); }
  std::size_t at(std::size_t i) const { return i == 0 ? 0 : e[i - 1]; }
  std::size_t len(std::size_t i) const { return e[i] - at(i); }
  const char *ptr(std::size_t i) const { return t.data() + at(i); }
  std::string str(std::size_t i) const { return t.substr(at(i), len(i)); }
  // a field that is empty or NA is missing
  bool na(std::size_t i) const {
    const std::size_t k = len(i);
    return k == 0 || (k == 2 && ptr(i)[0] == 'N' && ptr(i)[1] == 'A');
  }
};

// CSV (RFC 4180) from the bytes of a file: records end at LF or CRLF (the
// last may lack it), fields are separated by commas, a field in double
// quotes may hold commas, line ends and doubled quotes; a UTF-8 byte order
// mark is skipped. A blank line is a row of a one-column table (its value
// missing) and no row of a wider one, as read.csv() skips it. A field that
// is empty or NA is missing. Bytes that are not valid UTF-8 are written
// <xx>, as the package's messages write them. The first record is the
// header, its names as they are.
struct Csv {
  int code = 0;  // 0, or the refusal: 1 ragged, 2 a quote inside a field
                 // not quoted, 3 a quote never closed, 4 text after a
                 // closing quote, 5 a NUL byte, 6 no header, 7 more
                 // rows than the most asked for (line: where it starts),
                 // 8 more memory than the cap (Rd's cap: gunz::memcap())
  long line = 0, nf = 0, nh = 0;
  bool head = false;              // the header has been read
  std::vector<std::string> hdr;   // the header's fields
  std::vector<Col> col;           // the rows' fields, column by column
  std::size_t rows() const { return col.empty() ? 0 : col[0].n(); }
  std::string cell(std::size_t j, std::size_t i) const { return col[j].str(i); }
  bool na(std::size_t j, std::size_t i) const { return col[j].na(i); }
};

// the field f (n bytes), valid UTF-8 (invalid bytes as <xx>), appended to o
inline void u8put(const char *f, std::size_t n, std::string &o) {
  if (utf8ok(f, n)) {
    o.append(f, n);
    return;
  }
  for (std::size_t i = 0; i < n;) {
    // the longest valid prefix from i: one character, or the byte escaped
    std::size_t k = 1;
    const unsigned char c = static_cast<unsigned char>(f[i]);
    const std::size_t m = c >= 0xf0 ? 4 : c >= 0xe0 ? 3 : c >= 0xc0 ? 2 : 1;
    if (m > 1 && i + m <= n && utf8ok(f + i, m)) k = m;
    if (k == 1 && c >= 0x80) {
      char b[8];
      std::snprintf(b, sizeof b, "<%02x>", c);
      o += b;
    } else {
      o.append(f + i, k);
    }
    i += k;
  }
}
inline std::string u8fix(const std::string &f) {
  std::string o;
  u8put(f.data(), f.size(), o);
  return o;
}

// The reader as a machine fed the text in pieces of any size (feed()),
// then told the text has ended (end()). Whole records are parsed as soon as
// they are complete: a record ends at a line end outside quotes, which is a
// line end after an even number of quotes in the record (a doubled quote
// counts two), so the part held back is at most the record being read.
// maxrows: the most rows to read (-1: no limit); the reader stops at the
// next one, before it is kept, with code 7, and feed() is false from then.
// cap: the most memory the table may take, counted as its text, 16 bytes a
// cell and three copies of the record being read (held back, its fields
// and their copies): past it the reader stops with code 8, whatever the
// rows, so one endless line or quote is bounded as a table of many cells.
class Rd {
 public:
  Rd(Csv &r, long maxrows, std::size_t cap = static_cast<std::size_t>(-1)) : r_(r), max_(maxrows), cap_(cap) {}
  bool feed(const char *p, std::size_t n) {
    if (r_.code != 0) return false;
    if (over(buf_.size() + n)) return false;
    buf_.append(p, n);
    if (bom_) {
      if (buf_.size() < 3 && std::memcmp(buf_.data(), "\xef\xbb\xbf", buf_.size()) == 0) return true;
      if (buf_.size() >= 3 && std::memcmp(buf_.data(), "\xef\xbb\xbf", 3) == 0) buf_.erase(0, 3);
      bom_ = false;
    }
    // the last line end outside quotes
    std::size_t cut = 0;
    for (std::size_t i = scan_; i < buf_.size(); ++i) {
      if (buf_[i] == '"') {
        q_ = !q_;
      } else if (buf_[i] == '\n' && !q_) {
        cut = i + 1;
      }
    }
    scan_ = buf_.size();
    if (cut > 0) {
      run(buf_.data(), buf_.data() + cut, false);
      buf_.erase(0, cut);
      scan_ -= cut;
    }
    return r_.code == 0;
  }
  void end() {
    if (r_.code == 0) {
      if (bom_ && buf_.size() >= 3 && std::memcmp(buf_.data(), "\xef\xbb\xbf", 3) == 0) buf_.erase(0, 3);
      run(buf_.data(), buf_.data() + buf_.size(), true);
    }
    buf_.clear();
    if (r_.code == 0 && !r_.head) r_.code = 6;
  }

 private:
  Csv &r_;
  long max_;
  std::size_t cap_, held_ = 0;
  std::string buf_;
  std::size_t scan_ = 0;
  bool q_ = false, bom_ = true;
  long line_ = 1, start_ = 1;
  std::vector<std::string> rec_;
  std::string f_;

  void fail(int c, long l) {
    r_.code = c;
    r_.line = l;
  }
  // a record of k bytes being read on top of what is held passes the cap
  bool over(std::size_t k) {
    const double h = static_cast<double>(held_) + 3.0 * static_cast<double>(k);
    if (h <= static_cast<double>(cap_)) return false;
    fail(8, start_);
    return true;
  }
  // the record just read: the header, or a row of as many fields
  void put(bool blank) {
    if (blank && r_.nh > 1) {
      rec_.clear();
      return;
    }
    if (!r_.head) {
      r_.head = true;
      r_.nh = static_cast<long>(rec_.size());
      r_.hdr = rec_;
      r_.col.resize(rec_.size());
    } else if (static_cast<long>(rec_.size()) != r_.nh) {
      fail(1, start_);
      r_.nf = static_cast<long>(rec_.size());
      return;
    } else {
      for (std::size_t j = 0; j < rec_.size(); ++j) {
        Col &c = r_.col[j];
        c.t += rec_[j];
        c.e.push_back(c.t.size());
        held_ += rec_[j].size() + 16;
      }
      if (over(0)) return;
    }
    rec_.clear();
  }
  static bool eol(const char *p, const char *e) { return *p == '\n' || (*p == '\r' && p + 1 < e && p[1] == '\n'); }
  // the records of [p, e): whole records unless last, the end of the text
  void run(const char *p, const char *e, bool last) {
    bool blank = false;  // the record is a blank line
    while (p < e && r_.code == 0) {
      // one field
      f_.clear();
      blank = rec_.empty() && eol(p, e);
      if (*p == '"') {
        const long ql = line_;
        ++p;
        for (;;) {
          if (p == e) return fail(3, ql);
          if (*p == '"') {
            if (p + 1 < e && p[1] == '"') {
              f_ += '"';
              p += 2;
              continue;
            }
            ++p;
            break;
          }
          if (*p == 0) return fail(5, line_);
          if (*p == '\n') ++line_;
          f_ += *p++;
        }
        if (p < e && *p != ',' && !eol(p, e)) return fail(4, line_);
      } else {
        while (p < e && *p != ',' && !eol(p, e)) {
          if (*p == '"') return fail(2, line_);
          if (*p == 0) return fail(5, line_);
          f_ += *p++;
        }
      }
      rec_.emplace_back();
      u8put(f_.data(), f_.size(), rec_.back());
      if (p < e && *p == ',') {
        ++p;
        if (p == e && last) {
          // a comma at the very end: one more, empty, field
          rec_.emplace_back();
        } else {
          continue;
        }
      } else if (p < e) {
        p += *p == '\r' ? 2 : 1;
        ++line_;
      }
      put(blank);
      if (max_ >= 0 && r_.code == 0 && r_.head && static_cast<long>(r_.rows()) > max_) {
        fail(7, start_);
        return;
      }
      start_ = line_;
    }
  }
};

// The whole text [p, e).
inline void csv(const char *p, const char *e, Csv &r, long maxrows = -1) {
  Rd d(r, maxrows);
  d.feed(p, static_cast<std::size_t>(e - p));
  d.end();
}

// A column as numbers (R/odat.R .odnum()): 0 when it stays text, 1 when
// every value that is not missing is a plain decimal number
// (^-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?$) its double holds
// exactly (at most 15 significant digits, finite, and normal unless written
// as 0), 2 when they are moreover whole (^-?[0-9]+$) and within an int; a
// column of missing values only stays text. rd reads one number as the
// host does (R's R_strtod() in the package, strtod() in the command line),
// into x (NaN for a missing value) when x is not null.
template <class F>
int ctype(const Col &c, F rd, double *x) {
  bool any = false, whole = true;
  for (std::size_t i = 0; i < c.n(); ++i) {
    if (c.na(i)) {
      if (x != nullptr) x[i] = std::numeric_limits<double>::quiet_NaN();
      continue;
    }
    any = true;
    const char *s = c.ptr(i);
    const std::size_t m = c.len(i);
    std::size_t k = 0, sig = 0;
    bool lead = true;  // still in the leading zeros of the digits
    auto digits = [&](bool count) {
      const std::size_t k0 = k;
      for (; k < m && s[k] >= '0' && s[k] <= '9'; ++k) {
        if (!count) continue;
        if (s[k] != '0') lead = false;
        if (!lead) ++sig;
      }
      return k > k0;
    };
    if (k < m && s[k] == '-') ++k;
    const std::size_t d0 = k;
    if (!digits(true) || (s[d0] == '0' && k > d0 + 1)) return 0;
    if (k < m && s[k] == '.') {
      ++k;
      whole = false;
      if (!digits(true)) return 0;
    }
    if (k < m && (s[k] == 'e' || s[k] == 'E')) {
      ++k;
      whole = false;
      if (k < m && (s[k] == '+' || s[k] == '-')) ++k;
      if (!digits(false)) return 0;
    }
    if (k != m || sig > 15) return 0;
    const double v = rd(s, m);
    if (!std::isfinite(v) || (sig != 0 && std::fabs(v) < std::numeric_limits<double>::min())) return 0;
    if (whole && std::fabs(v) > 2147483647.0) whole = false;
    if (x != nullptr) x[i] = v;
  }
  if (!any) return 0;
  return whole ? 2 : 1;
}

}  // namespace clab_csv

#endif
