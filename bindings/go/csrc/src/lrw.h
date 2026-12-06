// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .lrwalk() (R/lrprd.R): the walk down a poltr() or ctrhon() tree, shared
// by the R package (src/rk.cpp) and the command line (cli/jlrp.inc).
#ifndef CLAB_LRW_H
#define CLAB_LRW_H

#include <cstddef>

namespace lrw {

// The node (from 0) that row i of x (nt rows, by column) reaches: var the
// column of each node (< 0 at a leaf), cut, lft and rgt its children. The
// model is checked first: a child lies after its parent, so a walk ends.
template <class I, class D>
inline int walk(const I &var, const D &cut, const I &lft, const I &rgt, const double *x, std::size_t nt,
                std::size_t i) {
  std::size_t k = 0;
  while (var[k] >= 0) {
    const std::size_t j = static_cast<std::size_t>(var[k]);
    k = static_cast<std::size_t>(x[i + nt * j] <= cut[k] ? lft[k] : rgt[k]);
  }
  return static_cast<int>(k);
}

}  // namespace lrw

#endif
