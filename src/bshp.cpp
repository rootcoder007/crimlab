// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the shoeprint image family (pnmrd, shprep,
// thrbin, cclab, rgsl, shacc): the R functions check the arguments in
// their own words and pass plain doubles and integers; these call the
// kernels of shp.cpp and build the results. Nothing calls back into R.
#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

#include "bcol.h"
#include "rchk.h"
#include "sgnl.h"

using clab::fail;

extern "C" {

SEXP C_clab_r_pnmrd(SEXP raw) {
  clab::who = "pnmrd";
  static const char *const why[] = {
      "",
      "the file is not a PGM or PPM image (convert PNG, JPEG or TIFF to PGM first).",
      "PBM bitmaps (P1, P4) and PAM (P7) files are not read: convert to PGM.",
      "the header (width, height, maxval) is not valid.",
      "the file is truncated: fewer values than width times height.",
      "a value is above the stated maxval."};
  if (TYPEOF(raw) != RAWSXP) fail("internal: the bytes must be raw.");
  double info[4];
  int w = 0;
  const unsigned char *b = RAW(raw);
  if (clab_pnmrd(b, XLENGTH(raw), nullptr, info, &w) != CLAB_OK) fail("%s", why[w]);
  if (info[0] * info[1] > R_XLEN_T_MAX || info[0] > INT_MAX || info[1] > INT_MAX) fail("the image is too large.");
  SEXP m = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(info[1]), static_cast<int>(info[0])));
  if (clab_pnmrd(b, XLENGTH(raw), REAL(m), info, &w) != CLAB_OK) fail("%s", why[w]);
  static const char *const nm[] = {"img", "maxval", "chan", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, m);
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(info[2]));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(info[3]));
  out = clab::nlist(out, nm);
  UNPROTECT(2);
  return out;
}

// shprep(): I a double matrix in [0, 1] and the settings, checked in R.
SEXP C_clab_r_shprep(SEXP I, SEXP inv, SEXP mthd, SEXP blk, SEXP dmin, SEXP L, SEXP sig, SEXP lap, SEXP ord) {
  clab::who = "shprep";
  const int h = Rf_nrows(I), w = Rf_ncols(I);
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, h, w));
  SEXP lo = PROTECT(Rf_allocMatrix(REALSXP, h, w));
  SEXP hi = PROTECT(Rf_allocMatrix(REALSXP, h, w));
  int iv = 0;
  const int rc = clab_shprep(REAL(I), h, w, Rf_asInteger(inv), Rf_asInteger(mthd), Rf_asInteger(blk), Rf_asReal(dmin),
                             Rf_asReal(L), Rf_asReal(sig), Rf_asReal(lap), Rf_asInteger(ord), REAL(o), REAL(lo),
                             REAL(hi), &iv);
  if (rc == CLAB_EDOM) fail("the image must lie in [0, 1], and `L` must not be tiny against `blk`.");
  if (rc != CLAB_OK) fail("the settings are not valid.");
  static const char *const nm[] = {"img", "lo", "hi", "inv", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, o);
  SET_VECTOR_ELT(out, 1, lo);
  SET_VECTOR_ELT(out, 2, hi);
  SET_VECTOR_ELT(out, 3, Rf_ScalarLogical(iv));
  out = clab::nlist(out, nm);
  UNPROTECT(4);
  return out;
}

// thrbin(): I a double matrix in [0, 1], checked in R.
SEXP C_clab_r_thrbin(SEXP I, SEXP mthd) {
  clab::who = "thrbin";
  const int h = Rf_nrows(I), w = Rf_ncols(I);
  SEXP b = PROTECT(Rf_allocMatrix(LGLSXP, h, w));
  SEXP cr = PROTECT(Rf_allocVector(REALSXP, 255));
  double t = 0;
  const int rc = clab_thrbin(REAL(I), XLENGTH(I), Rf_asInteger(mthd), LOGICAL(b), REAL(cr), &t);
  if (rc == CLAB_EDOM) fail("the image has a single grey level: there is nothing to threshold.");
  if (rc != CLAB_OK) fail("the image is empty.");
  static const char *const nm[] = {"img", "crit", "thr", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, b);
  SET_VECTOR_ELT(out, 1, cr);
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(t));
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// cclab(): bin a logical matrix, conn 4 or 8, checked in R.
SEXP C_clab_r_cclab(SEXP bin, SEXP conn) {
  clab::who = "cclab";
  const int h = Rf_nrows(bin), w = Rf_ncols(bin);
  SEXP lab = PROTECT(Rf_allocMatrix(INTSXP, h, w));
  int K = 0;
  if (clab_cclab(LOGICAL(bin), h, w, Rf_asInteger(conn), INTEGER(lab), &K) != CLAB_OK) fail("the image is empty.");
  SEXP st = PROTECT(Rf_allocMatrix(REALSXP, K, 9));
  clab_ccstat(INTEGER(lab), h, w, K, REAL(st));
  static const char *const nm[] = {"lab", "st", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, lab);
  SET_VECTOR_ELT(out, 1, st);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// rgsl(): lab an integer matrix of regions 1..K (cclab()), cut h or NaN.
SEXP C_clab_r_rgsl(SEXP lab, SEXP K, SEXP hcut) {
  clab::who = "rgsl";
  const int h = Rf_nrows(lab), w = Rf_ncols(lab), k = Rf_asInteger(K);
  SEXP mb = PROTECT(Rf_allocVector(INTSXP, k));
  SEXP ms = PROTECT(Rf_allocMatrix(REALSXP, k - 1, 3));
  double hc = Rf_asReal(hcut);
  if (clab_rgsl(INTEGER(lab), h, w, k, &hc, INTEGER(mb), REAL(ms)) != CLAB_OK) fail("the labels are not valid.");
  // the clusters as regions: hulls of their union
  int nc = 0;
  for (int i = 0; i < k; ++i) nc = std::max(nc, INTEGER(mb)[i]);
  std::vector<int> l2(static_cast<std::size_t>(h) * w);
  for (std::size_t p = 0; p < l2.size(); ++p) l2[p] = INTEGER(lab)[p] ? INTEGER(mb)[INTEGER(lab)[p] - 1] : 0;
  SEXP st = PROTECT(Rf_allocMatrix(REALSXP, nc, 9));
  clab_ccstat(l2.data(), h, w, nc, REAL(st));
  static const char *const nm[] = {"memb", "mst", "h", "st", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, mb);
  SET_VECTOR_ELT(out, 1, ms);
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(hc));
  SET_VECTOR_ELT(out, 3, st);
  out = clab::nlist(out, nm);
  UNPROTECT(4);
  return out;
}

// shacc(): lab an integer matrix of regions 1..K (cclab()).
SEXP C_clab_r_shacc(SEXP lab, SEXP K, SEXP shape, SEXP minpx) {
  clab::who = "shacc";
  const int h = Rf_nrows(lab), w = Rf_ncols(lab);
  SEXP cd = PROTECT(Rf_allocMatrix(INTSXP, h, w));
  std::vector<int> ty(static_cast<std::size_t>(h) * w), ow(static_cast<std::size_t>(h) * w);
  int nc = 0;
  if (clab_shacc(INTEGER(lab), h, w, Rf_asInteger(K), Rf_asInteger(shape), Rf_asInteger(minpx), INTEGER(cd), ty.data(),
                 ow.data(), &nc) != CLAB_OK) {
    fail("the labels or settings are not valid.");
  }
  SEXP st = PROTECT(Rf_allocMatrix(REALSXP, nc, 7));
  clab_shaccst(INTEGER(cd), ty.data(), ow.data(), h, w, nc, REAL(st));
  static const char *const nm[] = {"cand", "st", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, cd);
  SET_VECTOR_ELT(out, 1, st);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// phcorr(): a, b double matrices of one size, powers of 2 (padded in R).
SEXP C_clab_r_phcorr(SEXP a, SEXP b, SEXP mthd) {
  clab::who = "phcorr";
  const int h = Rf_nrows(a), w = Rf_ncols(a);
  SEXP s = PROTECT(Rf_allocMatrix(REALSXP, h, w));
  SEXP pk = PROTECT(Rf_allocVector(REALSXP, 3));
  const int rc = clab_phcorr(REAL(a), REAL(b), h, w, Rf_asInteger(mthd), REAL(s), REAL(pk));
  if (rc == CLAB_EDOM) fail("an image is constant: its correlation is not defined.");
  if (rc != CLAB_OK) fail("internal: the sizes must be powers of 2.");
  static const char *const nm[] = {"surf", "pk", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, s);
  SET_VECTOR_ELT(out, 1, pk);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// fmreg(): a, b square double matrices of one power-of-2 side (padded in R).
SEXP C_clab_r_fmreg(SEXP a, SEXP b, SEXP na, SEXP nr) {
  clab::who = "fmreg";
  const int n = Rf_nrows(a);
  SEXP bw = PROTECT(Rf_allocMatrix(REALSXP, n, n));
  SEXP est = PROTECT(Rf_allocVector(REALSXP, 6));
  const int rc = clab_fmreg(REAL(a), REAL(b), n, Rf_asInteger(na), Rf_asInteger(nr), REAL(est), REAL(bw));
  if (rc == CLAB_EDOM) fail("an image is constant or not finite: nothing to register.");
  if (rc != CLAB_OK) fail("internal: the sizes must be powers of 2, at least 4.");
  static const char *const nm[] = {"est", "bw", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, est);
  SET_VECTOR_ELT(out, 1, bw);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

SEXP C_clab_r_pngrd(SEXP raw) {
  clab::who = "pngrd";
  static const char *const why[] = {
      "",
      "the file is not a PNG image (no PNG signature).",
      "the file is damaged: a chunk is truncated or fails its CRC check.",
      "the PNG header or chunk order is not valid.",
      "Adam7-interlaced PNG files are not read: save the image without interlacing.",
      "the image is too large: more than 2^25 pixels.",
      "the compressed image data are damaged (zlib/DEFLATE stream, length or Adler-32).",
      "a scanline has an unknown filter type.",
      "a palette image has no PLTE chunk.",
      "a pixel refers to a palette entry that does not exist."};
  if (TYPEOF(raw) != RAWSXP) fail("internal: the bytes must be raw.");
  double info[4];
  int w = 0;
  const unsigned char *b = RAW(raw);
  if (clab_pngrd(b, XLENGTH(raw), nullptr, info, &w) != CLAB_OK) fail("%s", why[w]);
  SEXP m = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(info[1]), static_cast<int>(info[0])));
  if (clab_pngrd(b, XLENGTH(raw), REAL(m), info, &w) != CLAB_OK) fail("%s", why[w]);
  static const char *const nm[] = {"img", "bits", "ctype", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, m);
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(info[2]));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(info[3]));
  out = clab::nlist(out, nm);
  UNPROTECT(2);
  return out;
}

}  // extern "C"
