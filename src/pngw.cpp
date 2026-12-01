// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab: the PNG writer of rast.h (PNG specification, ISO/IEC
// 15948:2004 / W3C PNG Third Edition). Chunks IHDR (8 bits a channel,
// colour type 2 RGB when every pixel is opaque, else 6 RGBA, no
// interlace), pHYs (pixels per metre = round(dpi / 0.0254), both axes),
// one IDAT and IEND, each with its CRC-32 (clab_crc32). Each scanline
// takes the filter, of None, Sub, Up and Paeth, with the least sum of
// |b| over its bytes b read as signed (the heuristic of the
// specification, section 12.8), the first of them on a tie. The zlib
// stream (RFC 1950: CMF 0x78, FLG 0x01, Adler-32 at the end) holds one
// DEFLATE block (RFC 1951) of the fixed Huffman codes: greedy LZ77
// matches of 3 to 258 bytes within 32768 bytes back, found through hash
// chains of 3-byte prefixes searched at most 64 deep, the longest (the
// nearest of equal length) taken, otherwise a literal. Everything is a
// function of the pixels and dpi: the bytes are the same on every
// platform.
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "rast.h"

namespace rast {

namespace {

using Bytes = std::vector<unsigned char>;

// DEFLATE bits: least significant first.
struct Bw {
  Bytes &o;
  std::uint32_t buf = 0;
  int n = 0;
  void put(std::uint32_t v, int k) {
    buf |= v << n;
    n += k;
    while (n >= 8) {
      o.push_back(static_cast<unsigned char>(buf & 0xFF));
      buf >>= 8;
      n -= 8;
    }
  }
  // a Huffman code of k bits, sent most significant bit first
  void code(std::uint32_t c, int k) {
    std::uint32_t r = 0;
    for (int i = 0; i < k; ++i) r |= ((c >> i) & 1u) << (k - 1 - i);
    put(r, k);
  }
  void flush() {
    if (n > 0) o.push_back(static_cast<unsigned char>(buf & 0xFF));
    buf = 0;
    n = 0;
  }
};

void lit(Bw &b, int s) {  // a literal/length symbol, fixed codes
  if (s < 144)
    b.code(0x30 + s, 8);
  else if (s < 256)
    b.code(0x190 + s - 144, 9);
  else if (s < 280)
    b.code(s - 256, 7);
  else
    b.code(0xC0 + s - 280, 8);
}

const int kLb[29] = {3,  4,  5,  6,   7,   8,   9,   10,  11, 13,
                     15, 17, 19, 23,  27,  31,  35,  43,  51, 59,
                     67, 83, 99, 115, 131, 163, 195, 227, 258};
const int kLx[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                     2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const int kDb[30] = {1,    2,    3,    4,     5,     7,    9,    13,
                     17,   25,   33,   49,    65,    97,   129,  193,
                     257,  385,  513,  769,   1025,  1537, 2049, 3073,
                     4097, 6145, 8193, 12289, 16385, 24577};
const int kDx[30] = {0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6,
                     6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

void match(Bw &b, int len, int dist) {
  int i = 28;
  while (kLb[i] > len) --i;
  lit(b, 257 + i);
  b.put(static_cast<std::uint32_t>(len - kLb[i]), kLx[i]);
  int j = 29;
  while (kDb[j] > dist) --j;
  b.code(static_cast<std::uint32_t>(j), 5);
  b.put(static_cast<std::uint32_t>(dist - kDb[j]), kDx[j]);
}

// The zlib stream of d.
void zlib(const Bytes &d, Bytes &o) {
  o.push_back(0x78);
  o.push_back(0x01);
  Bw b{o};
  b.put(1, 1);  // the last block
  b.put(1, 2);  // fixed Huffman codes
  constexpr int kW = 32768, kH = 1 << 15, kDepth = 64;
  std::vector<std::int64_t> head(kH, -1), prev(kW, -1);
  const std::int64_t n = static_cast<std::int64_t>(d.size());
  auto hash = [&](std::int64_t i) {
    return ((d[i] << 10) ^ (d[i + 1] << 5) ^ d[i + 2]) & (kH - 1);
  };
  auto add = [&](std::int64_t i) {
    if (i + 2 >= n) return;
    const int h = hash(i);
    prev[i % kW] = head[h];
    head[h] = i;
  };
  for (std::int64_t i = 0; i < n;) {
    int best = 0;
    std::int64_t bd = 0;
    if (i + 2 < n) {
      std::int64_t j = head[hash(i)];
      const std::int64_t mx = std::min<std::int64_t>(258, n - i);
      for (int k = 0; k < kDepth && j >= 0 && i - j <= kW; ++k) {
        int l = 0;
        while (l < mx && d[j + l] == d[i + l]) ++l;
        if (l > best) {
          best = l;
          bd = i - j;
          if (l == mx) break;
        }
        const std::int64_t pj = prev[j % kW];
        if (pj >= j) break;  // the slot was reused: the chain ends
        j = pj;
      }
    }
    if (best >= 3) {
      match(b, best, static_cast<int>(bd));
      for (int k = 0; k < best; ++k) add(i + k);
      i += best;
    } else {
      lit(b, d[i]);
      add(i);
      ++i;
    }
  }
  lit(b, 256);
  b.flush();
  std::uint32_t s1 = 1, s2 = 0;
  for (unsigned char c : d) {
    s1 = (s1 + c) % 65521u;
    s2 = (s2 + s1) % 65521u;
  }
  const std::uint32_t ad = s2 << 16 | s1;
  for (int k = 3; k >= 0; --k) o.push_back((ad >> (8 * k)) & 0xFF);
}

int paeth(int a, int b, int c) {
  const int p = a + b - c, pa = std::abs(p - a), pb = std::abs(p - b);
  const int pc = std::abs(p - c);
  return pa <= pb && pa <= pc ? a : pb <= pc ? b : c;
}

void be32(Bytes &o, std::uint32_t v) {
  for (int k = 3; k >= 0; --k) o.push_back((v >> (8 * k)) & 0xFF);
}

void chunk(Bytes &o, const char *t, const Bytes &d) {
  be32(o, static_cast<std::uint32_t>(d.size()));
  const std::size_t s = o.size();
  o.insert(o.end(), t, t + 4);
  o.insert(o.end(), d.begin(), d.end());
  be32(o, clab_crc32(o.data() + s, o.size() - s, 0));
}

}  // namespace

void pngw(const unsigned char *rgba, int w, int h, double dpi,
          std::vector<unsigned char> &out) {
  const std::size_t np = static_cast<std::size_t>(w) * h;
  bool opaque = true;
  for (std::size_t i = 0; i < np && opaque; ++i)
    opaque = rgba[4 * i + 3] == 255;
  const int bpp = opaque ? 3 : 4;
  const std::size_t rb = static_cast<std::size_t>(w) * bpp;
  Bytes raw, cur(rb), up(rb, 0), best, cand(rb);
  raw.reserve((rb + 1) * h);
  for (int y = 0; y < h; ++y) {
    const unsigned char *s = rgba + static_cast<std::size_t>(y) * w * 4;
    for (int x = 0; x < w; ++x) {
      for (int k = 0; k < bpp; ++k) cur[x * bpp + k] = s[4 * x + k];
    }
    long bs = -1;
    int bt = 0;
    for (int t : {0, 1, 2, 4}) {
      long sum = 0;
      for (std::size_t i = 0; i < rb; ++i) {
        const int a = i >= static_cast<std::size_t>(bpp) ? cur[i - bpp] : 0;
        const int c = i >= static_cast<std::size_t>(bpp) ? up[i - bpp] : 0;
        const int p = t == 0   ? 0
                      : t == 1 ? a
                      : t == 2 ? up[i]
                               : paeth(a, up[i], c);
        cand[i] = static_cast<unsigned char>((cur[i] - p) & 0xFF);
        sum += cand[i] < 128 ? cand[i] : 256 - cand[i];
      }
      if (bs < 0 || sum < bs) {
        bs = sum;
        bt = t;
        best = cand;
      }
    }
    raw.push_back(static_cast<unsigned char>(bt));
    raw.insert(raw.end(), best.begin(), best.end());
    up.swap(cur);
    cur.assign(rb, 0);
  }
  static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  out.assign(sig, sig + 8);
  Bytes d;
  be32(d, static_cast<std::uint32_t>(w));
  be32(d, static_cast<std::uint32_t>(h));
  d.insert(d.end(), {8, static_cast<unsigned char>(opaque ? 2 : 6), 0, 0, 0});
  chunk(out, "IHDR", d);
  d.clear();
  const std::uint32_t ppm =
      static_cast<std::uint32_t>(std::lround(dpi / 0.0254));
  be32(d, ppm);
  be32(d, ppm);
  d.push_back(1);  // the unit: the metre
  chunk(out, "pHYs", d);
  d.clear();
  zlib(raw, d);
  chunk(out, "IDAT", d);
  chunk(out, "IEND", Bytes());
}

}  // namespace rast
