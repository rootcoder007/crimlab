// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
// libFuzzer target of the file readers that parse untrusted bytes:
// clab_pngrd (PNG: chunks, CRC, inflate, filters), clab_pnmrd (PGM/PPM)
// and clab_wavrd (RIFF/WAVE). The first byte picks the reader, the rest
// is the file. Whatever the bytes, each call must return an error code or
// fill exactly the buffer its first (size-only) call announced: no read
// or write out of bounds, no undefined behaviour, no leak.
#include <cstddef>
#include <cstdint>
#include <vector>

#include "../src/crimlab.h"
#include "../src/sgnl.h"

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *d, std::size_t n) {
  if (n < 1) return 0;
  const unsigned char *b = d + 1;
  const long long m = static_cast<long long>(n - 1);
  double info[5] = {0, 0, 0, 0, 0};
  int why = 0;
  switch (d[0] % 3) {
    case 0:
      if (clab_pngrd(b, m, nullptr, info, &why) == CLAB_OK && info[0] * info[1] <= 4e6) {
        std::vector<double> img(static_cast<std::size_t>(info[0] * info[1]));
        clab_pngrd(b, m, img.data(), info, &why);
      }
      break;
    case 1:
      if (clab_pnmrd(b, m, nullptr, info, &why) == CLAB_OK && info[0] * info[1] <= 4e6) {
        std::vector<double> img(static_cast<std::size_t>(info[0] * info[1]));
        clab_pnmrd(b, m, img.data(), info, &why);
      }
      break;
    default:
      if (clab_wavrd(b, m, nullptr, info, &why) == CLAB_OK && info[4] <= 4e6) {
        std::vector<double> x(static_cast<std::size_t>(info[4]));
        clab_wavrd(b, m, x.data(), info, &why);
      }
  }
  return 0;
}
