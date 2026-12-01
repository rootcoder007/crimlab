// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, PNG images held in memory (clab_pngrd): chunk parsing with
// CRC-32 checks, a zlib/DEFLATE decoder of its own (stored, fixed and
// dynamic Huffman blocks, Adler-32 check), the five scanline filters, and
// grey, grey+alpha, RGB, RGBA and palette images of every PNG bit depth,
// turned to grey by BT.601 luma. Adam7-interlaced files are refused. The
// bytes are untrusted: every read is bounds-checked and the output size
// is fixed by the header before decoding, so a malformed file ends in an
// error code, never in a read or write outside the buffers.
#include <cstdint>
#include <cstring>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "sgnl.h"

namespace {

std::uint32_t be32(const unsigned char *p) {
  return static_cast<std::uint32_t>(p[0]) << 24 | static_cast<std::uint32_t>(p[1]) << 16 |
         static_cast<std::uint32_t>(p[2]) << 8 | static_cast<std::uint32_t>(p[3]);
}

std::uint32_t crc32(const unsigned char *p, std::size_t n) {
  static std::uint32_t tab[256];
  static bool init = false;
  if (!init) {
    for (std::uint32_t i = 0; i < 256; ++i) {
      std::uint32_t c = i;
      for (int k = 0; k < 8; ++k) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
      tab[i] = c;
    }
    init = true;
  }
  std::uint32_t c = 0xFFFFFFFFu;
  for (std::size_t i = 0; i < n; ++i) c = tab[(c ^ p[i]) & 0xFF] ^ (c >> 8);
  return c ^ 0xFFFFFFFFu;
}

// The DEFLATE bit reader (RFC 1951): bits taken least significant first;
// ok turns false on a read past the end, and stays false.
struct Bits {
  const unsigned char *p;
  std::size_t n, pos = 0;
  std::uint32_t buf = 0;
  int cnt = 0;
  bool ok = true;
  std::uint32_t get(int k) {
    while (cnt < k) {
      if (pos >= n) {
        ok = false;
        return 0;
      }
      buf |= static_cast<std::uint32_t>(p[pos++]) << cnt;
      cnt += 8;
    }
    const std::uint32_t v = buf & ((1u << k) - 1u);
    buf >>= k;
    cnt -= k;
    return v;
  }
};

// A canonical Huffman code (the counting scheme of zlib's puff.c):
// cnt[len] codes of each length, sym the symbols in code order.
struct Huff {
  short cnt[16];
  short sym[320];
};

// Build from code lengths; false when a length set is over-subscribed
// (incomplete sets are allowed, as zlib allows them).
bool build(Huff &h, const short *len, int n) {
  std::memset(h.cnt, 0, sizeof h.cnt);
  for (int s = 0; s < n; ++s) ++h.cnt[len[s]];
  if (h.cnt[0] == n) return true;  // no codes: decoding any symbol fails
  int left = 1;
  for (int l = 1; l < 16; ++l) {
    left <<= 1;
    left -= h.cnt[l];
    if (left < 0) return false;
  }
  short offs[16];
  offs[1] = 0;
  for (int l = 1; l < 15; ++l) offs[l + 1] = static_cast<short>(offs[l] + h.cnt[l]);
  for (int s = 0; s < n; ++s) {
    if (len[s]) h.sym[offs[len[s]]++] = static_cast<short>(s);
  }
  return true;
}

// One symbol, or -1 on a bad code or the end of the data.
int decode(Bits &b, const Huff &h) {
  int code = 0, first = 0, index = 0;
  for (int l = 1; l < 16; ++l) {
    code |= static_cast<int>(b.get(1));
    if (!b.ok) return -1;
    const int c = h.cnt[l];
    if (code - c < first) return h.sym[index + (code - first)];
    index += c;
    first += c;
    first <<= 1;
    code <<= 1;
  }
  return -1;
}

const short kLbase[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
                          131, 163, 195, 227, 258};
const short kLext[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const short kDbase[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
                          2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
const short kDext[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

// Literal/length and distance symbols of one block into out (at most
// cap bytes in all); false on any error.
bool codes(Bits &b, const Huff &lc, const Huff &dc, std::vector<unsigned char> &out, std::size_t cap) {
  for (;;) {
    int s = decode(b, lc);
    if (s < 0) return false;
    if (s < 256) {
      if (out.size() >= cap) return false;
      out.push_back(static_cast<unsigned char>(s));
      continue;
    }
    if (s == 256) return true;
    s -= 257;
    if (s >= 29) return false;
    const std::size_t len = kLbase[s] + b.get(kLext[s]);
    const int d = decode(b, dc);
    if (d < 0 || d >= 30 || !b.ok) return false;
    const std::size_t dist = kDbase[d] + b.get(kDext[d]);
    if (!b.ok || dist > out.size() || out.size() + len > cap) return false;
    const std::size_t from = out.size() - dist;
    for (std::size_t k = 0; k < len; ++k) out.push_back(out[from + k]);
  }
}

bool fixedblk(Bits &b, std::vector<unsigned char> &out, std::size_t cap) {
  static Huff lc, dc;
  static bool init = false;
  if (!init) {
    short len[288];
    for (int s = 0; s < 288; ++s) len[s] = static_cast<short>(s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8);
    build(lc, len, 288);
    for (int s = 0; s < 30; ++s) len[s] = 5;
    build(dc, len, 30);
    init = true;
  }
  return codes(b, lc, dc, out, cap);
}

bool dynblk(Bits &b, std::vector<unsigned char> &out, std::size_t cap) {
  static const short ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
  const int nlen = static_cast<int>(b.get(5)) + 257, ndist = static_cast<int>(b.get(5)) + 1;
  const int ncode = static_cast<int>(b.get(4)) + 4;
  if (!b.ok || nlen > 286 || ndist > 30) return false;
  short len[320] = {0};
  for (int k = 0; k < ncode; ++k) len[ord[k]] = static_cast<short>(b.get(3));
  Huff lc, dc;
  if (!b.ok || !build(lc, len, 19)) return false;
  int k = 0;
  while (k < nlen + ndist) {
    int s = decode(b, lc);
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
      rep = 3 + static_cast<int>(b.get(2));
    } else if (s == 17) {
      rep = 3 + static_cast<int>(b.get(3));
    } else {
      rep = 11 + static_cast<int>(b.get(7));
    }
    if (!b.ok || k + rep > nlen + ndist) return false;
    while (rep--) len[k++] = v;
  }
  if (len[256] == 0) return false;  // no end-of-block code
  if (!build(lc, len, nlen) || !build(dc, len + nlen, ndist)) return false;
  return codes(b, lc, dc, out, cap);
}

// A zlib stream (RFC 1950) of exactly cap bytes once inflated; false on
// a bad header, a preset dictionary, bad DEFLATE data, a wrong length or
// a wrong Adler-32.
bool inflate(const unsigned char *p, std::size_t n, std::vector<unsigned char> &out, std::size_t cap) {
  if (n < 6) return false;
  const unsigned cmf = p[0], flg = p[1];
  if ((cmf & 15) != 8 || (cmf >> 4) > 7 || (cmf * 256 + flg) % 31 != 0 || (flg & 32)) return false;
  Bits b{p + 2, n - 6};
  out.clear();
  out.reserve(cap);
  for (;;) {
    const std::uint32_t last = b.get(1), type = b.get(2);
    if (!b.ok) return false;
    if (type == 0) {  // stored: to a byte boundary, LEN, NLEN, the bytes
      b.buf = 0;
      b.cnt = 0;
      if (b.pos + 4 > b.n) return false;
      const unsigned ln = b.p[b.pos] | b.p[b.pos + 1] << 8, nl = b.p[b.pos + 2] | b.p[b.pos + 3] << 8;
      b.pos += 4;
      if ((ln ^ 0xFFFFu) != nl || b.pos + ln > b.n || out.size() + ln > cap) return false;
      out.insert(out.end(), b.p + b.pos, b.p + b.pos + ln);
      b.pos += ln;
    } else if (type == 1) {
      if (!fixedblk(b, out, cap)) return false;
    } else if (type == 2) {
      if (!dynblk(b, out, cap)) return false;
    } else {
      return false;
    }
    if (last) break;
  }
  if (out.size() != cap) return false;
  const unsigned char *ad = p + n - 4;  // Adler-32 at the end of the stream
  std::uint32_t s1 = 1, s2 = 0;
  for (unsigned char c : out) {
    s1 = (s1 + c) % 65521u;
    s2 = (s2 + s1) % 65521u;
  }
  return (s2 << 16 | s1) == be32(ad);
}

// The Paeth predictor of the PNG specification.
int paeth(int a, int b, int c) {
  const int p = a + b - c, pa = p > a ? p - a : a - p, pb = p > b ? p - b : b - p, pc = p > c ? p - c : c - p;
  return pa <= pb && pa <= pc ? a : pb <= pc ? b : c;
}

}  // namespace

namespace {

const double kPngMax = 33554432.0;  // 2^25 pixels: the largest image read

// Inflate the IDAT data, undo the filters and turn the samples into grey
// values in [0, 1] (img, H by W, column major).
int unfilter(const std::vector<unsigned char> &z, std::uint32_t W, std::uint32_t H, int bd, int ct, int ch,
             const unsigned char *pal, int npal, double *img, int *why) {
  const std::size_t bpp = static_cast<std::size_t>(ch) * bd, rb = (W * bpp + 7) / 8, st = bpp >= 8 ? bpp / 8 : 1;
  std::vector<unsigned char> raw;
  if (z.empty() || !inflate(z.data(), z.size(), raw, H * (rb + 1))) {
    *why = 6;
    return CLAB_EDOM;
  }
  std::vector<unsigned char> prev(rb, 0), cur(rb);
  const double mx = bd == 16 ? 65535.0 : static_cast<double>((1 << bd) - 1);
  for (std::size_t r = 0; r < H; ++r) {
    const unsigned char *q = raw.data() + r * (rb + 1);
    const int f = q[0];
    if (f > 4) {
      *why = 7;
      return CLAB_EDOM;
    }
    for (std::size_t i = 0; i < rb; ++i) {
      const int a = i >= st ? cur[i - st] : 0, up = prev[i], c = i >= st ? prev[i - st] : 0;
      const int pr = f == 0 ? 0 : f == 1 ? a : f == 2 ? up : f == 3 ? (a + up) / 2 : paeth(a, up, c);
      cur[i] = static_cast<unsigned char>(q[1 + i] + pr);
    }
    for (std::size_t x = 0; x < W; ++x) {
      double s[4];
      for (int k = 0; k < ch; ++k) {
        const std::size_t bit = (x * ch + k) * bd;
        if (bd == 16) {
          s[k] = cur[bit / 8] << 8 | cur[bit / 8 + 1];
        } else if (bd == 8) {
          s[k] = cur[bit / 8];
        } else {
          s[k] = (cur[bit / 8] >> (8 - bd - bit % 8)) & ((1 << bd) - 1);
        }
      }
      double g;
      if (ct == 3) {
        const int ix = static_cast<int>(s[0]);
        if (ix >= npal) {
          *why = 9;
          return CLAB_EDOM;
        }
        g = (0.299 * pal[3 * ix] + 0.587 * pal[3 * ix + 1] + 0.114 * pal[3 * ix + 2]) / 255.0;
      } else if (ct == 2 || ct == 6) {
        g = (0.299 * s[0] + 0.587 * s[1] + 0.114 * s[2]) / mx;  // alpha (ct 6) ignored
      } else {
        g = s[0] / mx;  // grey; alpha (ct 4) ignored
      }
      img[r + static_cast<std::size_t>(H) * x] = g;
    }
    prev.swap(cur);
  }
  return CLAB_OK;
}

}  // namespace

int clab_pngrd(const unsigned char *b, long long n, double *img, double *info, int *why) CLAB_TRY {
  static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  *why = 0;
  auto bad = [&](int w) {
    *why = w;
    return CLAB_EDOM;
  };
  if (n < 8 || std::memcmp(b, sig, 8) != 0) return bad(1);
  long long p = 8;
  std::uint32_t W = 0, H = 0;
  int bd = 0, ct = -1, il = 0, npal = 0;
  unsigned char pal[768];
  std::vector<unsigned char> z;
  bool end = false;
  while (!end) {
    if (n - p < 12) return bad(2);
    const std::uint32_t len = be32(b + p);
    if (len > 0x7FFFFFFFu || static_cast<long long>(len) > n - p - 12) return bad(2);
    const unsigned char *t = b + p + 4, *d = b + p + 8;
    if (crc32(t, len + 4) != be32(d + len)) return bad(2);
    if (std::memcmp(t, "IHDR", 4) == 0) {
      if (len != 13 || p != 8) return bad(3);
      W = be32(d);
      H = be32(d + 4);
      bd = d[8];
      ct = d[9];
      il = d[12];
      const bool okd = (ct == 0 && (bd == 1 || bd == 2 || bd == 4 || bd == 8 || bd == 16)) ||
                       (ct == 3 && (bd == 1 || bd == 2 || bd == 4 || bd == 8)) ||
                       ((ct == 2 || ct == 4 || ct == 6) && (bd == 8 || bd == 16));
      if (W < 1 || H < 1 || !okd || d[10] != 0 || d[11] != 0 || il > 1) return bad(3);
      if (il == 1) return bad(4);
      if (static_cast<double>(W) * H > kPngMax) return bad(5);
    } else if (ct < 0) {
      return bad(3);  // IHDR must come first
    } else if (std::memcmp(t, "PLTE", 4) == 0) {
      if (len % 3 != 0 || len < 3 || len > 768) return bad(3);
      npal = static_cast<int>(len / 3);
      std::memcpy(pal, d, len);
    } else if (std::memcmp(t, "IDAT", 4) == 0) {
      if (img) z.insert(z.end(), d, d + len);
    } else if (std::memcmp(t, "IEND", 4) == 0) {
      end = true;
    } else if (!(t[0] & 32)) {
      return bad(3);  // an unknown critical chunk
    }
    p += 12 + static_cast<long long>(len);
  }
  if (ct == 3 && npal == 0) return bad(8);
  static const int nch[7] = {1, 0, 3, 1, 2, 0, 4};
  info[0] = W;
  info[1] = H;
  info[2] = bd;
  info[3] = ct;
  if (!img) return CLAB_OK;
  return unfilter(z, W, H, bd, ct, nch[ct], pal, npal, img, why);
}
CLAB_CATCH(CLAB_ENOMEM)
