// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// The body of a chunked HTTP/1.1 answer (RFC 9112 7.1): each chunk is a
// size in hex (an extension after ';' is ignored), CRLF, that many bytes,
// CRLF; a size of 0 ends it. The size is checked against what is left, so
// a huge one cannot wrap the bounds, and each chunk must end in CRLF.
#ifndef CRIMLAB_CHUNK_H
#define CRIMLAB_CHUNK_H

#include <cctype>
#include <cstddef>
#include <string>

// 0 done; 1 cut short; 2 malformed
inline int unchunk(const std::string &body, std::string &out) {
  std::size_t p = 0;
  out.clear();
  for (;;) {
    const std::size_t e = body.find("\r\n", p);
    if (e == std::string::npos) return 1;
    std::size_t q = p, n = 0;
    bool any = false;
    for (; q < e && std::isxdigit(static_cast<unsigned char>(body[q])); ++q) {
      const unsigned char c = static_cast<unsigned char>(body[q]);
      if (n > (body.size() >> 4)) return 1;
      n = n * 16 + static_cast<std::size_t>(c <= '9' ? c - '0' : (c | 0x20) - 'a' + 10);
      any = true;
    }
    if (!any || (q < e && body[q] != ';')) return 2;
    if (n == 0) return 0;
    const std::size_t d = e + 2;
    if (n > body.size() - d || body.size() - d - n < 2) return 1;
    if (body.compare(d + n, 2, "\r\n") != 0) return 2;
    out.append(body, d, n);
    p = d + n + 2;
  }
}

#endif
