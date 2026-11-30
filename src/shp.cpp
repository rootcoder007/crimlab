// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, shoeprint images (Wiesner, Kaplan-Damary, Eltzner and
// Huckemann 2021, Handbook of Forensic Statistics ch. 17): PGM/PPM files
// held in memory (clab_pnmrd), preprocessing with global or local
// contrast and Gaussian and Laplacian filters (clab_shprep), thresholds by
// minimum cross entropy and Otsu (clab_thrbin), connected regions
// (clab_cclab), single-linkage clusters of regions (clab_rgsl) and
// candidates for accidentals and wear (clab_shacc). Images are h by w,
// column major (R's matrices: row 0 at the top). No file is opened here.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "sgnl.h"
#include "svk.h"

namespace {

bool ws(unsigned char ch) { return ch == ' ' || ch == '\t' || ch == '\n' || ch == '\r' || ch == '\v' || ch == '\f'; }

// Skip white space and comments; read one decimal number (at most 9
// digits). false at the end or on another character.
bool pnum(const unsigned char *b, long long n, long long &p, long long &v) {
  for (;;) {
    while (p < n && ws(b[p])) ++p;
    if (p < n && b[p] == '#') {
      while (p < n && b[p] != '\n' && b[p] != '\r') ++p;
      continue;
    }
    break;
  }
  if (p >= n || b[p] < '0' || b[p] > '9') return false;
  v = 0;
  int k = 0;
  while (p < n && b[p] >= '0' && b[p] <= '9') {
    if (++k > 9) return false;
    v = v * 10 + (b[p++] - '0');
  }
  return true;
}

}  // namespace

int clab_pnmrd(const unsigned char *b, long long n, double *img, double *info, int *why) CLAB_TRY {
  *why = 0;
  if (n < 3 || b[0] != 'P' || b[1] < '1' || b[1] > '7') {
    *why = 1;
    return CLAB_EDOM;
  }
  const int t = b[1] - '0';
  if (t != 2 && t != 3 && t != 5 && t != 6) {
    *why = 2;
    return CLAB_EDOM;
  }
  long long p = 2, w = 0, h = 0, mx = 0;
  if (!pnum(b, n, p, w) || !pnum(b, n, p, h) || !pnum(b, n, p, mx)) {
    *why = 3;
    return CLAB_EDOM;
  }
  if (w < 1 || h < 1 || mx < 1 || mx > 65535 || w * h > 4503599627370496LL / 3) {
    *why = 3;
    return CLAB_EDOM;
  }
  const int ch = (t == 3 || t == 6) ? 3 : 1;
  info[0] = static_cast<double>(w);
  info[1] = static_cast<double>(h);
  info[2] = static_cast<double>(mx);
  info[3] = ch;
  const long long np = w * h;
  const int by = mx > 255 ? 2 : 1;
  if (t >= 5) {
    if (p >= n || !ws(b[p])) {
      *why = 3;
      return CLAB_EDOM;
    }
    ++p;  // the single white space after maxval
    if (n - p < np * ch * by) {
      *why = 4;
      return CLAB_EDOM;
    }
  }
  if (!img) return CLAB_OK;
  static const double lw[3] = {0.299, 0.587, 0.114};  // ITU-R BT.601 luma
  for (long long k = 0; k < np; ++k) {  // k runs along rows of the file
    double g = 0;
    for (int c = 0; c < ch; ++c) {
      long long v = 0;
      if (t >= 5) {
        v = by == 2 ? (static_cast<long long>(b[p]) << 8 | b[p + 1]) : b[p];
        p += by;
      } else if (!pnum(b, n, p, v)) {
        *why = 4;
        return CLAB_EDOM;
      }
      if (v > mx) {
        *why = 5;
        return CLAB_EDOM;
      }
      g += (ch == 3 ? lw[c] : 1.0) * static_cast<double>(v);
    }
    const long long r = k / w, cl = k % w;
    img[r + h * cl] = g / static_cast<double>(mx);
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)
