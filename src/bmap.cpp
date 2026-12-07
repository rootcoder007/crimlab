// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the map layouts (src/map.cpp) and of the kernels
// added beside them, each named above its entry. The R wrappers check the
// arguments and pass doubles, whole numbers and codes from 0; these call
// the kernels and return their arrays. Nothing calls back into the R
// evaluator.
#include <algorithm>

#include "crimlab.h"
#include "dgk.h"
#include "kutil.h"
#include "rchk.h"

namespace {

void kc(int rc, const char *dom = nullptr) {
  clab::ichk(rc);
  if (rc == CLAB_EDOM && dom) clab::fail("%s", dom);
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
}

SEXP lst(int n, const char *const *nm, SEXP *v) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP s = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; ++i) {
    SET_VECTOR_ELT(out, i, v[i]);
    SET_STRING_ELT(s, i, Rf_mkChar(nm[i]));
  }
  Rf_setAttrib(out, R_NamesSymbol, s);
  UNPROTECT(2);
  return out;
}

}  // namespace

// src/map.cpp: the breaks (br) and the class of each value (cls, 0 for
// none); mthd 0 equal widths, 1 quantiles, 2 the breaks br as given.
extern "C" {

SEXP C_clab_r_mapbrk(SEXP fn, SEXP v, SEXP k, SEXP mthd, SEXP br) {
  clab::who = CHAR(STRING_ELT(fn, 0));
  const int n = Rf_length(v), kk = Rf_asInteger(k), m = Rf_asInteger(mthd);
  int nb = m == 2 ? Rf_length(br) : kk + 1;
  SEXP b = PROTECT(Rf_allocVector(REALSXP, nb));
  if (m == 2) std::copy(REAL(br), REAL(br) + nb, REAL(b));
  SEXP v2[2];
  v2[1] = PROTECT(Rf_allocVector(INTSXP, n));
  kc(clab_mapbrk(REAL(v), n, kk, m, REAL(b), &nb, INTEGER(v2[1])), "`v` has no finite value.");
  v2[0] = PROTECT(Rf_allocVector(REALSXP, nb));
  std::copy(REAL(b), REAL(b) + nb, REAL(v2[0]));
  static const char *const nms[] = {"br", "cls"};
  SEXP out = lst(2, nms, v2);
  UNPROTECT(3);
  return out;
}

// src/map.cpp: the box of the points (xmin, xmax, ymin, ymax).
SEXP C_clab_r_mapbb(SEXP fn, SEXP x, SEXP y) {
  clab::who = CHAR(STRING_ELT(fn, 0));
  SEXP bb = PROTECT(Rf_allocVector(REALSXP, 4));
  kc(clab_mapbb(REAL(x), REAL(y), Rf_length(x), REAL(bb)), "no point has both coordinates.");
  UNPROTECT(1);
  return bb;
}

}  // extern "C"

// src/map.cpp: the centres (x, y) of the clusters 1 to k and their
// points (n); cl the cluster of each point, 0 for none.
extern "C" {

SEXP C_clab_r_ptcen(SEXP x, SEXP y, SEXP cl, SEXP k) {
  clab::who = "ptmap";
  const int n = Rf_length(x), kk = Rf_asInteger(k);
  SEXP v[3];
  v[0] = PROTECT(Rf_allocVector(REALSXP, kk));
  v[1] = PROTECT(Rf_allocVector(REALSXP, kk));
  v[2] = PROTECT(Rf_allocVector(INTSXP, kk));
  kc(clab_ptcen(REAL(x), REAL(y), INTEGER(cl), n, kk, REAL(v[0]), REAL(v[1]), INTEGER(v[2])));
  static const char *const nms[] = {"x", "y", "n"};
  SEXP out = lst(3, nms, v);
  UNPROTECT(3);
  return out;
}

}  // extern "C"

// src/map.cpp: the box widened by the largest radius (bb), the radii
// (r), the drawing order from 1 (ord) and the largest radius (rmax, from
// the box when NA).
extern "C" {

SEXP C_clab_r_mapsym(SEXP x, SEXP y, SEXP v, SEXP rmax) {
  clab::who = "prpmap";
  const int n = Rf_length(x);
  SEXP o[4];
  o[0] = PROTECT(Rf_allocVector(REALSXP, 4));
  o[1] = PROTECT(Rf_allocVector(REALSXP, n));
  SEXP od = PROTECT(Rf_allocVector(INTSXP, n));
  int no = 0;
  double rm = 0.0;
  kc(clab_mapsym(REAL(x), REAL(y), REAL(v), n, Rf_asReal(rmax), REAL(o[0]), REAL(o[1]), INTEGER(od), &no, &rm),
     "`v` must have a value.");
  o[2] = PROTECT(Rf_allocVector(INTSXP, no));
  for (int q = 0; q < no; ++q) INTEGER(o[2])[q] = INTEGER(od)[q] + 1;
  o[3] = PROTECT(Rf_ScalarReal(rm));
  static const char *const nms[] = {"bb", "r", "ord", "rmax"};
  SEXP out = lst(4, nms, o);
  UNPROTECT(5);
  return out;
}

}  // extern "C"

// src/eof.cpp: the column means (center), the EOFs (eofs, p x k), the
// series (pcs, m x k), the squared singular values (d2) and the total sum
// of squares (tot) of z (m x p); k 0 for every component.
extern "C" {

SEXP C_clab_r_eofst(SEXP z, SEXP k) {
  clab::who = "eofst";
  const int m = Rf_nrows(z), p = Rf_ncols(z), s = std::min(m, p);
  SEXP ctr = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP ev = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(p) * s));
  SEXP pc = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(m) * s));
  SEXP d2 = PROTECT(Rf_allocVector(REALSXP, s));
  double tot = 0.0;
  int kk = 0;
  kc(clab_eofst(REAL(z), m, p, Rf_asInteger(k), REAL(ctr), REAL(ev), REAL(pc), REAL(d2), &tot, &kk),
     "`z` has no variation: every column is constant.");
  SEXP v[5];
  v[0] = ctr;
  v[1] = PROTECT(Rf_allocMatrix(REALSXP, p, kk));
  std::copy(REAL(ev), REAL(ev) + static_cast<R_xlen_t>(p) * kk, REAL(v[1]));
  v[2] = PROTECT(Rf_allocMatrix(REALSXP, m, kk));
  std::copy(REAL(pc), REAL(pc) + static_cast<R_xlen_t>(m) * kk, REAL(v[2]));
  v[3] = PROTECT(Rf_allocVector(REALSXP, kk));
  std::copy(REAL(d2), REAL(d2) + kk, REAL(v[3]));
  v[4] = PROTECT(Rf_ScalarReal(tot));
  static const char *const nms[] = {"center", "eofs", "pcs", "d2", "tot"};
  SEXP out = lst(5, nms, v);
  UNPROTECT(8);
  return out;
}

}  // extern "C"

// src/tps.cpp: the basis coefficients (a), the plane (b: const, x, y),
// the surface at the points (fit) and on the grid gx by gy (z).
extern "C" {

SEXP C_clab_r_tpsurf(SEXP x, SEXP y, SEXP z, SEXP lam, SEXP gx, SEXP gy) {
  clab::who = "tpsurf";
  const int n = Rf_length(x), nx = Rf_length(gx), ny = Rf_length(gy);
  SEXP v[4];
  v[0] = PROTECT(Rf_allocVector(REALSXP, n));
  v[1] = PROTECT(Rf_allocVector(REALSXP, 3));
  v[2] = PROTECT(Rf_allocVector(REALSXP, n));
  v[3] = PROTECT(Rf_allocMatrix(REALSXP, nx, ny));
  kc(clab_tpsurf(REAL(x), REAL(y), REAL(z), n, Rf_asReal(lam), REAL(gx), nx, REAL(gy), ny, REAL(v[0]), REAL(v[1]),
                 REAL(v[2]), REAL(v[3])),
     "the system is singular: the points lie on one line, or repeat with `lam` 0.");
  static const char *const nms[] = {"a", "b", "fit", "z"};
  SEXP out = lst(4, nms, v);
  UNPROTECT(4);
  return out;
}

}  // extern "C"

// src/dag.cpp: the colliders a -> c <- b (codes from 0) and whether each
// is shielded (sh), and the distinct edges (nedge); nn nodes.
extern "C" {

SEXP C_clab_r_dagcol(SEXP from, SEXP to, SEXP nn) {
  clab::who = "dagcol";
  const int ne = Rf_length(from), n = Rf_asInteger(nn);
  int nc = 0, nd = 0;
  kc(clab_dagcol(INTEGER(from), INTEGER(to), ne, n, 0, nullptr, nullptr, nullptr, nullptr, &nc, &nd),
     "the edges have a cycle; a DAG has none.");
  SEXP v[5];
  v[0] = PROTECT(Rf_allocVector(INTSXP, nc));
  v[1] = PROTECT(Rf_allocVector(INTSXP, nc));
  v[2] = PROTECT(Rf_allocVector(INTSXP, nc));
  v[3] = PROTECT(Rf_allocVector(LGLSXP, nc));
  kc(clab_dagcol(INTEGER(from), INTEGER(to), ne, n, nc, INTEGER(v[0]), INTEGER(v[1]), INTEGER(v[2]), LOGICAL(v[3]),
                 &nc, &nd));
  v[4] = PROTECT(Rf_ScalarInteger(nd));
  static const char *const nms[] = {"a", "c", "b", "sh", "nedge"};
  SEXP out = lst(5, nms, v);
  UNPROTECT(5);
  return out;
}

// .dgbd() of dagcol() after its checks (src/dgk.h): the edges fc and tc
// and x and y (xi, yi) as codes from 0 of nn nodes, adj as sorted codes
// from 0 (NULL for none), find and maxk. list(over, big, valid, open,
// arw, desc, sets): over and big TRUE for more than 10000 back-door
// paths and for more than 100000 candidate sets; the paths left open by
// adj (codes from 1) with arw TRUE for each step along an edge; the
// descendants of x in adj and the minimal valid sets (codes from 1).
SEXP C_clab_r_dagbd(SEXP fc, SEXP tc, SEXP nn, SEXP xi, SEXP yi, SEXP adj, SEXP find, SEXP maxk) {
  const dgk::Iv f(INTEGER(fc), INTEGER(fc) + XLENGTH(fc)), t(INTEGER(tc), INTEGER(tc) + XLENGTH(tc));
  const int x = Rf_asInteger(xi), y = Rf_asInteger(yi);
  const dgk::G g = dgk::graph(f, t, static_cast<std::size_t>(Rf_asInteger(nn)));
  std::vector<dgk::Iv> ps, op, found;
  const bool ok = dgk::paths(g, x, y, ps);
  SEXP v[7];
  for (int k = 2; k < 7; ++k) v[k] = R_NilValue;
  // Rf_ScalarLogical() hands out R's shared TRUE and FALSE: never written to
  v[0] = Rf_ScalarLogical(!ok);
  bool big = false;
  const auto ivec = [](const dgk::Iv &a) {
    SEXP r = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(a.size()));
    for (std::size_t i = 0; i < a.size(); ++i) INTEGER(r)[i] = a[i] + 1;
    return r;
  };
  int np = 0;
  if (ok && !Rf_isNull(adj)) {
    const dgk::Iv z(INTEGER(adj), INTEGER(adj) + XLENGTH(adj));
    dgk::Iv dl;
    for (const auto &q : ps) {
      if (!dgk::blk(g, q, z)) op.push_back(q);
    }
    for (int k : z) {
      if (dgk::in(g.de[dgk::zz(x)], k)) dl.push_back(k);
    }
    v[2] = PROTECT(Rf_ScalarLogical(dl.empty() && op.empty()));
    v[3] = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(op.size())));
    v[4] = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(op.size())));
    for (std::size_t i = 0; i < op.size(); ++i) {
      SET_VECTOR_ELT(v[3], static_cast<R_xlen_t>(i), ivec(op[i]));
      SEXP a = Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(op[i].size() - 1));
      SET_VECTOR_ELT(v[4], static_cast<R_xlen_t>(i), a);
      for (std::size_t j = 0; j + 1 < op[i].size(); ++j) {
        LOGICAL(a)[j] = dgk::in(g.ch[dgk::zz(op[i][j])], op[i][j + 1]);
      }
    }
    v[5] = PROTECT(ivec(dl));
    np += 4;
  }
  if (ok && Rf_asLogical(find) == TRUE) {
    if (dgk::find(g, ps, x, y, Rf_asInteger(maxk), found)) {
      v[6] = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(found.size())));
      for (std::size_t i = 0; i < found.size(); ++i) SET_VECTOR_ELT(v[6], static_cast<R_xlen_t>(i), ivec(found[i]));
      ++np;
    } else {
      big = true;
    }
  }
  v[1] = Rf_ScalarLogical(big);
  static const char *const nms[] = {"over", "big", "valid", "open", "arw", "desc", "sets"};
  SEXP out = lst(7, nms, v);
  UNPROTECT(np);
  return out;
}

}  // extern "C"
