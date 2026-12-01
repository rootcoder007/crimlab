// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// libFuzzer target of rast::svgpng (src/svgr.cpp): the SVG reader, the
// rasteriser, the stroker, the stroke font and the PNG writer on untrusted
// bytes. The first byte picks the scale (1/16 to 1); the rest is the
// document. Whatever the bytes, the call must return an error code or a
// PNG of the size it announces: no read or write out of bounds, no
// undefined behaviour, no leak. Inputs holding a run of four digits are
// passed over only to keep each run fast (a root of 9999 x 9999 pixels is
// a large but valid image).
//   clang++ -std=c++17 -O1 -g -fsanitize=fuzzer,address,undefined \
//     -Isrc fuzz/fsvg.cpp src/svgr.cpp src/rast.cpp src/sfont.cpp \
//     src/pngw.cpp src/skch.cpp src/kutil.cpp -o fsvg
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <vector>

#include "../src/crimlab.h"
#include "../src/rast.h"

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *d, std::size_t n) {
  if (n < 1) return 0;
  int run = 0;
  for (std::size_t i = 1; i < n; ++i) {
    run = d[i] >= '0' && d[i] <= '9' ? run + 1 : 0;
    if (run >= 4) return 0;
  }
  const double sc = (1 + d[0] % 16) / 16.0;
  const char *s = reinterpret_cast<const char *>(d + 1);
  std::vector<unsigned char> png;
  int wh[2] = {0, 0};
  if (rast::svgpng(s, n - 1, sc, 0, png, wh) != CLAB_OK) return 0;
  // a PNG: signature, IHDR with the size announced
  const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  for (int i = 0; i < 8; ++i) {
    if (png.size() < 33 || png[i] != sig[i]) std::abort();
  }
  const long w = png[16] << 24 | png[17] << 16 | png[18] << 8 | png[19];
  const long h = png[20] << 24 | png[21] << 16 | png[22] << 8 | png[23];
  if (w != wh[0] || h != wh[1]) std::abort();
  return 0;
}
