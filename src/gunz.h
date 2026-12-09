// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// gzip (RFC 1951, 1952) for the .csv.gz files of odtab(): one copy, read
// by the R package (src/bod.cpp, .odbytes()) and the command line
// (cli/jweb.inc, odread()). Inflate after the method of Mark Adler's
// puff.c: canonical Huffman codes decoded a bit at a time. Members are read
// one after another, as gzip -dc reads them (pigz and bgzip write several),
// each checked against the CRC-32 and length at its end; the output is
// capped, so that a small file that would inflate to gigabytes (a gzip
// bomb) stops at the cap and is refused before anything is parsed.
#ifndef CLAB_GUNZ_H
#define CLAB_GUNZ_H

#include <cstddef>
#include <cstdint>
#include <string>

#include "crimlab.h"

namespace gunz {

struct Inf {
  const unsigned char *p = nullptr;
  std::size_t n = 0, i = 0;
  std::uint64_t bb = 0;
  int bc = 0;
  std::string o;
  // the most bytes o may hold; over: the data would inflate past it
  std::size_t cap = static_cast<std::size_t>(-1);
  bool over = false;
  bool room(std::size_t k) {
    over = over || k > cap || o.size() > cap - k;
    return !over;
  }
  struct Huf {
    short cnt[16];
    short sym[320];
  };
  int bits(int need) {
    while (bc < need) {
      if (i >= n) return -1;
      bb |= static_cast<std::uint64_t>(p[i++]) << bc;
      bc += 8;
    }
    const int v = static_cast<int>(bb & ((1u << need) - 1));
    bb >>= need;
    bc -= need;
    return v;
  }
  static int build(Huf &h, const short *len, int k) {
    for (short &x : h.cnt) x = 0;
    for (int s = 0; s < k; ++s) ++h.cnt[len[s]];
    if (h.cnt[0] == k) return 0;
    int left = 1;
    for (int l = 1; l < 16; ++l) {
      left <<= 1;
      left -= h.cnt[l];
      if (left < 0) return left;
    }
    short offs[16];
    offs[1] = 0;
    for (int l = 1; l < 15; ++l) offs[l + 1] = static_cast<short>(offs[l] + h.cnt[l]);
    for (int s = 0; s < k; ++s) {
      if (len[s] != 0) h.sym[offs[len[s]]++] = static_cast<short>(s);
    }
    return left;
  }
  int dec(const Huf &h) {
    int code = 0, first = 0, idx = 0;
    for (int l = 1; l < 16; ++l) {
      const int b = bits(1);
      if (b < 0) return -1;
      code |= b;
      const int cn = h.cnt[l];
      if (code - cn < first) return h.sym[idx + (code - first)];
      idx += cn;
      first += cn;
      first <<= 1;
      code <<= 1;
    }
    return -1;
  }
  bool codes(const Huf &lc, const Huf &dc) {
    static const short lb[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27,
                                 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
    static const short le[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
    static const int db[30] = {1,   2,   3,   4,   5,   7,    9,    13,   17,   25,   33,   49,   65,    97,    129,
                               193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
    static const short de[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
    for (;;) {
      int s = dec(lc);
      if (s < 0) return false;
      if (s < 256) {
        if (!room(1)) return false;
        o += static_cast<char>(s);
      } else if (s == 256) {
        return true;
      } else {
        s -= 257;
        if (s >= 29) return false;
        const int e1 = bits(le[s]);
        if (e1 < 0) return false;
        const int len = lb[s] + e1;
        const int ds = dec(dc);
        if (ds < 0 || ds >= 30) return false;
        const int e2 = bits(de[ds]);
        if (e2 < 0) return false;
        const std::size_t dist = static_cast<std::size_t>(db[ds] + e2);
        if (dist > o.size() || !room(static_cast<std::size_t>(len))) return false;
        for (int k = 0; k < len; ++k) o += o[o.size() - dist];
      }
    }
  }
  bool stored() {
    bb = 0;
    bc = 0;
    if (i + 4 > n) return false;
    const unsigned len = p[i] | (p[i + 1] << 8u), nl = p[i + 2] | (p[i + 3] << 8u);
    i += 4;
    if (len != (~nl & 0xffffu) || i + len > n || !room(len)) return false;
    o.append(reinterpret_cast<const char *>(p + i), len);
    i += len;
    return true;
  }
  bool fixed() {
    static Huf lc, dc;
    static bool made = false;
    if (!made) {
      short l[288];
      for (int s = 0; s < 288; ++s) l[s] = s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8;
      build(lc, l, 288);
      for (int s = 0; s < 30; ++s) l[s] = 5;
      build(dc, l, 30);
      made = true;
    }
    return codes(lc, dc);
  }
  bool dynamic() {
    static const short ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    const int nl = bits(5), nd = bits(5), nc = bits(4);
    if (nl < 0 || nd < 0 || nc < 0 || nl + 257 > 286 || nd + 1 > 30) return false;
    short len[320] = {0};
    for (int k = 0; k < nc + 4; ++k) {
      const int b = bits(3);
      if (b < 0) return false;
      len[ord[k]] = static_cast<short>(b);
    }
    Huf lc, dc;
    if (build(lc, len, 19) != 0) return false;
    const int tot = nl + 257 + nd + 1;
    for (int k = 0; k < tot;) {
      int s = dec(lc);
      if (s < 0) return false;
      if (s < 16) {
        len[k++] = static_cast<short>(s);
        continue;
      }
      short v = 0;
      int rep;
      if (s == 16) {
        if (k == 0) return false;
        v = len[k - 1];
        rep = bits(2);
        if (rep < 0) return false;
        rep += 3;
      } else if (s == 17) {
        rep = bits(3);
        if (rep < 0) return false;
        rep += 3;
      } else {
        rep = bits(7);
        if (rep < 0) return false;
        rep += 11;
      }
      if (k + rep > tot) return false;
      while (rep-- > 0) len[k++] = v;
    }
    if (len[256] == 0) return false;
    int e = build(lc, len, nl + 257);
    if (e < 0 || (e > 0 && nl + 257 - lc.cnt[0] != 1)) return false;
    e = build(dc, len + nl + 257, nd + 1);
    if (e < 0 || (e > 0 && nd + 1 - dc.cnt[0] != 1)) return false;
    return codes(lc, dc);
  }
  bool deflate() {
    for (;;) {
      const int last = bits(1), type = bits(2);
      if (last < 0 || type < 0) return false;
      const bool ok = type == 0 ? stored() : type == 1 ? fixed() : type == 2 ? dynamic() : false;
      if (!ok) return false;
      if (last == 1) return true;
    }
  }
};

// The data of the gzip bytes p (n) into o: 0, or 1 when p is not a gzip
// file (no magic number, or fewer than 18 bytes), 2 when it is truncated or
// damaged (a member that does not inflate, or whose CRC-32 or length at its
// end is not its data's), 3 when the data would be more than cap bytes.
// Bytes after the last member that do not start another are ignored, as
// gzip -dc ignores them.
inline int gunzip(const unsigned char *p, std::size_t n, std::size_t cap, std::string &o) {
  o.clear();
  if (n < 18 || p[0] != 0x1f || p[1] != 0x8b) return 1;
  std::size_t at = 0;
  while (at + 2 <= n && p[at] == 0x1f && p[at + 1] == 0x8b) {
    if (at + 10 > n || p[at + 2] != 8) return 2;
    const unsigned fl = p[at + 3];
    std::size_t i = at + 10;
    if (fl & 4u) {
      if (i + 2 > n) return 2;
      i += 2 + (p[i] | (p[i + 1] << 8u));
    }
    for (unsigned f : {8u, 16u}) {
      if (fl & f) {
        while (i < n && p[i] != 0) ++i;
        ++i;
      }
    }
    if (fl & 2u) i += 2;
    if (i > n) return 2;
    Inf z;
    z.p = p;
    z.n = n;
    z.i = i;
    z.cap = cap - o.size();
    if (!z.deflate()) return z.over ? 3 : 2;
    if (z.i + 8 > n) return 2;
    const unsigned char *t = p + z.i;
    const std::uint32_t crc = t[0] | (t[1] << 8u) | (t[2] << 16u) | (static_cast<std::uint32_t>(t[3]) << 24u);
    const std::uint32_t isz = t[4] | (t[5] << 8u) | (t[6] << 16u) | (static_cast<std::uint32_t>(t[7]) << 24u);
    if (clab_crc32(reinterpret_cast<const unsigned char *>(z.o.data()), z.o.size(), 0) != crc ||
        static_cast<std::uint32_t>(z.o.size()) != isz) {
      return 2;
    }
    if (o.empty()) {
      o.swap(z.o);
    } else {
      o += z.o;
    }
    at = z.i + 8;
  }
  return 0;
}

// The cap of odtab(): no deflate stream inflates by more than 1032 to 1, so
// a file of n bytes that holds more than about 1032 n bytes is not a gzip
// file a publisher wrote; never above 2^31 - 2, what R holds in one vector.
inline std::size_t gzcap(std::size_t n) {
  const double c = 1032.0 * static_cast<double>(n) + 65536.0;
  return c > 2147483646.0 ? static_cast<std::size_t>(2147483646.0) : static_cast<std::size_t>(c);
}

}  // namespace gunz

#endif
