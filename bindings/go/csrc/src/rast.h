// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab: drawing to pixels. A raster canvas (RGBA, 8 bits a channel,
// straight alpha) filled by an anti-aliased scanline rasteriser, a stroker
// that turns lines into outlines, a stroke font of its own, a PNG writer
// and a reader of the SVG subset that plotsvg() writes (rast::svgpng), so
// that every plot of the bindings can be had as PNG as well as SVG.
// Deterministic: points are snapped to 1/256 pixel and coverage and
// compositing are integer arithmetic, so the bytes depend only on the input.
#ifndef CLAB_RAST_H
#define CLAB_RAST_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace rast {

constexpr double kPi = 3.14159265358979323846;

struct Pt {
  double x, y;
};
// A subpath: its points and whether it is closed.
struct Sub {
  std::vector<Pt> p;
  bool closed = false;
};
using Path = std::vector<Sub>;

// The pen of a stroke: width w in pixels; cap 0 butt, 1 round, 2 square;
// join 0 miter, 1 round, 2 bevel; miter limit; dash lengths and offset.
struct Pen {
  double w = 1;
  int cap = 0, join = 0;
  double miter = 4;
  std::vector<double> dash;
  double off = 0;
};

struct Canvas {
  int w = 0, h = 0;
  std::vector<unsigned char> px;  // w * h * 4: R, G, B, A, rows top down
  double cx0 = 0, cy0 = 0, cx1 = 0, cy1 = 0;  // the clip rectangle
  Canvas(int w_, int h_);
  void noclip();
  // The path filled (non-zero winding rule, or even-odd) with the colour
  // rgb (0xRRGGBB) at opacity a in [0, 1], over what is there.
  void fill(const Path &p, bool evenodd, std::uint32_t rgb, double a);
};

// The outline of the stroke of p with pen e: closed subpaths of one
// orientation, to be filled with the non-zero rule.
Path stroke(const Path &p, const Pen &e);
// A circle of radius r about (x, y) as a closed subpath.
Sub circle(double x, double y, double r);

// Text in the stroke font (bold: each glyph 0.05 em wider, as its stroke
// is): the advance of s (UTF-8) at size sz (the em in
// pixels) and its centre lines, the start of the baseline at (0, 0), y
// down, mapped by m (x' = m0 x + m2 y + m4, y' = m1 x + m3 y + m5).
double tadv(const std::string &s, double sz, bool bold);
void tpath(const std::string &s, double sz, bool bold, const double *m,
           Path &out);
// The stroke width of the font at size sz: bold or not.
double tpen(double sz, bool bold);

// A PNG file of the image (w * h RGBA pixels): RGB when every pixel is
// opaque, RGBA otherwise; pHYs states dpi.
void pngw(const unsigned char *rgba, int w, int h, double dpi,
          std::vector<unsigned char> &out);

// The SVG document s (n bytes, of the subset documented in svgr.cpp) drawn
// at scale pixels per SVG pixel into a PNG file with dpi in pHYs (dpi <= 0:
// 96 scale). wh: the width and height in pixels. CLAB_OK; CLAB_EARG for a
// scale or dpi out of range; CLAB_EDOM for a document without an <svg>
// root of positive size, or larger than 2^25 pixels once scaled.
int svgpng(const char *s, std::size_t n, double scale, double dpi,
           std::vector<unsigned char> &out, int *wh);

}  // namespace rast

#endif
