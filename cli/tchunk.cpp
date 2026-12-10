// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// unchunk() on good and hostile chunked bodies (make check runs it).
#include <cstdio>
#include <string>

#include "chunk.h"

static int bad = 0;
static void t(const char *what, const std::string &in, int want, const std::string &body) {
  std::string out;
  const int got = unchunk(in, out);
  if (got != want || (want == 0 && out != body)) {
    std::printf("FAIL %s: %d, expected %d\n", what, got, want);
    ++bad;
  }
}

int main() {
  t("two chunks", "4\r\nWiki\r\n5\r\npedia\r\n0\r\n\r\n", 0, "Wikipedia");
  t("an extension", "4;x=y\r\nWiki\r\n0\r\n\r\n", 0, "Wiki");
  t("upper-case hex", "A\r\n0123456789\r\n0\r\n\r\n", 0, "0123456789");
  t("a size near 2^64", "ffffffffffffffff\r\nab\r\n0\r\n\r\n", 1, "");
  t("a negative size", "-1\r\nab\r\n0\r\n\r\n", 2, "");
  t("no digits", "\r\nab\r\n0\r\n\r\n", 2, "");
  t("no CRLF after the data", "2\r\nabXX1\r\nc\r\n0\r\n\r\n", 2, "");
  t("cut short", "9\r\nabc", 1, "");
  t("no terminating chunk", "2\r\nab\r\n", 1, "");
  t("a size that would loop forever", "-6-6\r\n", 2, "");
  t("a plus sign", "+2\r\nab\r\n0\r\n\r\n", 2, "");
  std::printf("tchunk: 11 checks, %d failed\n", bad);
  return bad != 0;
}
