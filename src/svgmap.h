// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A map specification drawn as one self-contained HTML document (svgmap()),
// shared by the R binding (bsvgmap.cpp) and clab_jrun() (cli/jsvgmap.inc).
// Nothing here knows about R or JSON.
//
// The points are projected here rather than in the script: Web Mercator is
// arithmetic and belongs with the rest of the arithmetic. The script only
// scales and translates, and fits the points to the window on load, because a
// specification's zoom level says nothing about how tightly one particular set
// is clustered.
//
// There is no tile request, no library and no network reference anywhere in the
// document. That is the point rather than a limitation: a map that fetched
// tiles would fail in exactly the setting this is for, and would tell a tile
// server which places the analyst is studying.
#ifndef CLAB_SVGMAP_H
#define CLAB_SVGMAP_H

#include <cstddef>
#include <string>

namespace svgmap {

// one Web Mercator coordinate, in units of a 256-wide world
struct pt {
  double x, y;
};

pt merc(double lon, double lat);

// the document: points in inline SVG, panning, zooming and tooltips in inline
// script. A missing coordinate is dropped, not drawn at an origin that does
// not exist.
std::string html(const double *lon, const double *lat, std::size_t n,
                 const std::string &title, double radius);

} // namespace svgmap

#endif
