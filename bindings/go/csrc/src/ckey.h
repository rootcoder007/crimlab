// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One field of a composite key, written as .clkey() of R/ckx.R writes it:
// backslashes doubled, a carriage return as \r and a missing value as \N,
// so that fields joined by a carriage return cannot imitate the join (as
// "a\rb" and "a", "b" did) and a missing value is not the text "NA". The
// kernels and the command line share it.
#ifndef CLAB_CKEY_H
#define CLAB_CKEY_H

#include <string>

namespace ckey {

inline std::string esc(const std::string &s, bool na = false) {
  if (na) return "\\N";
  std::string o;
  o.reserve(s.size());
  for (const char ch : s) {
    if (ch == '\\') {
      o += "\\\\";
    } else if (ch == '\r') {
      o += "\\r";
    } else {
      o += ch;
    }
  }
  return o;
}

}  // namespace ckey

#endif
