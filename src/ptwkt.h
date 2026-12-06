// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The text work of point geometry between the arguments and the results,
// shared by the R binding (bptwkt.cpp) and clab_jrun() (cli/jptwkt.inc): a
// longitude and a latitude in degrees to a WKT POINT, and an array of them.
// Nothing here knows about R or JSON.
//
// The number is written in plain decimal, never in exponent form, because WKT
// readers predate floating point printers that agreed on one and 1e-07 is not
// a coordinate they all accept. Trailing zeros are not written either, so a
// latitude of 40.8 stays 40.8 beside a 40.81 rather than being padded to a
// common width, which is what a printf loop over a whole vector of them would
// do if the format were chosen once for the column.
#ifndef CLAB_PTWKT_H
#define CLAB_PTWKT_H

#include <cstddef>
#include <string>
#include <vector>

namespace ptwkt {

// one number in plain decimal, no exponent, no trailing zeros, never "-0"
std::string num(double x);

// ptwkt(): a POINT for each pair; a missing coordinate gives an empty string,
// which the bindings report as NA, rather than a point at an origin that does
// not exist
std::vector<std::string> wkt(const double *lon, const double *lat, std::size_t n);

} // namespace ptwkt

#endif
