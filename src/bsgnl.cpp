// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the voice signal family (wavrd, spgrm, mfccx,
// vadrm, cepnm, and the FFT for the tests): the R functions check the
// arguments in their own words and pass plain doubles; these call the
// kernels of sgnl.cpp and build the results. Nothing calls back into R.
#include <algorithm>
#include <cmath>
#include <vector>

#include "bcol.h"
#include "rchk.h"
#include "sgnl.h"

using clab::fail;

extern "C" {

// fft() of the kernel: complex in, complex out (internal, for the tests).
SEXP C_clab_r_fft(SEXP z, SEXP inv) {
  clab::who = "fft";
  const R_xlen_t n = XLENGTH(z);
  if (TYPEOF(z) != CPLXSXP || n < 1 || n > (1 << 30)) fail("`z` must be a complex vector.");
  std::vector<double> re(static_cast<std::size_t>(n)), im(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    re[i] = COMPLEX(z)[i].r;
    im[i] = COMPLEX(z)[i].i;
  }
  if (clab_fft(re.data(), im.data(), static_cast<int>(n), Rf_asLogical(inv) == 1) != CLAB_OK) {
    fail("the length of `z` must be a power of 2.");
  }
  SEXP out = PROTECT(Rf_allocVector(CPLXSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    COMPLEX(out)[i].r = re[i];
    COMPLEX(out)[i].i = im[i];
  }
  UNPROTECT(1);
  return out;
}

SEXP C_clab_r_wavrd(SEXP raw) {
  clab::who = "wavrd";
  static const char *const why[] = {
      "",
      "the file is not a RIFF/WAVE file.",
      "the file has no fmt chunk.",
      "the file is not PCM or IEEE float (compressed audio: convert it to PCM WAV first).",
      "the bits per sample must be 8, 16, 24 or 32 (PCM) or 32 or 64 (float).",
      "the file has no data chunk.",
      "the file is truncated: a chunk runs past its end.",
      "the file states no channels or no sampling rate."};
  if (TYPEOF(raw) != RAWSXP) fail("internal: the bytes must be raw.");
  double info[5];
  int w = 0;
  const unsigned char *b = RAW(raw);
  if (clab_wavrd(b, XLENGTH(raw), nullptr, info, &w) != CLAB_OK) fail("%s", why[w]);
  if (info[4] > 4503599627370496.0 || info[4] > R_XLEN_T_MAX) fail("the file is too long.");
  SEXP x = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(info[4])));
  clab_wavrd(b, XLENGTH(raw), REAL(x), info, &w);
  static const char *const nm[] = {"x", "rate", "chan", "bits", "enc", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, x);
  for (int k = 0; k < 3; ++k) SET_VECTOR_ELT(out, k + 1, Rf_ScalarReal(info[k]));
  SET_VECTOR_ELT(out, 4, Rf_mkString(info[3] == 3 ? "float" : "pcm"));
  out = clab::nlist(out, nm);
  UNPROTECT(2);
  return out;
}

// spgrm(): x checked and finite in R; len, hop, nfft whole numbers.
SEXP C_clab_r_spgrm(SEXP x, SEXP len, SEXP hop, SEXP nfft, SEXP pre) {
  clab::who = "spgrm";
  const int L = Rf_asInteger(len), H = Rf_asInteger(hop), N = Rf_asInteger(nfft);
  const R_xlen_t n = XLENGTH(x);
  if (n < L) fail("the signal is shorter than one frame.");
  const R_xlen_t nf = 1 + (n - L) / H;
  SEXP P = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(nf), N / 2 + 1));
  SEXP w = PROTECT(Rf_allocVector(REALSXP, L));
  const int rc = clab_spgrm(REAL(x), n, L, H, N, Rf_asReal(pre), REAL(P), REAL(w));
  if (rc == CLAB_EDOM) fail("`x` must hold finite numbers.");
  if (rc != CLAB_OK) fail("the frame sizes are not valid.");
  static const char *const nm[] = {"P", "win", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, P);
  SET_VECTOR_ELT(out, 1, w);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// mfccx(): P a double matrix (frames by bins) checked in R; the rest whole
// numbers or numbers checked in R.
SEXP C_clab_r_mfccx(SEXP P, SEXP rate, SEXP nfilt, SEXP band, SEXP ncep, SEXP k, SEXP ord) {
  clab::who = "mfccx";
  SEXP dm = Rf_getAttrib(P, R_DimSymbol);
  if (TYPEOF(P) != REALSXP || TYPEOF(dm) != INTSXP || XLENGTH(dm) != 2) fail("internal: `P` must be a matrix.");
  const int nf = INTEGER(dm)[0], nb = INTEGER(dm)[1], J = Rf_asInteger(nfilt), C = Rf_asInteger(ncep);
  const int o = Rf_asInteger(ord);
  SEXP cc = PROTECT(Rf_allocMatrix(REALSXP, nf, C * (1 + o)));
  SEXP fb = PROTECT(Rf_allocMatrix(REALSXP, J, nb));
  SEXP lE = PROTECT(Rf_allocMatrix(REALSXP, nf, J));
  const int rc = clab_mfccx(REAL(P), nf, nb, Rf_asReal(rate), J, REAL(band)[0], REAL(band)[1], C, Rf_asInteger(k), o,
                            REAL(cc), REAL(fb), REAL(lE));
  if (rc == CLAB_EDOM) fail("the power spectra must be finite and not negative.");
  if (rc != CLAB_OK) fail("the filter bank or the sizes are not valid.");
  static const char *const nm[] = {"c", "fb", "lE", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, cc);
  SET_VECTOR_ELT(out, 1, fb);
  SET_VECTOR_ELT(out, 2, lE);
  out = clab::nlist(out, nm);
  UNPROTECT(4);
  return out;
}

// vadrm(): x finite in R; len, hop whole; thr <= 0.
SEXP C_clab_r_vadrm(SEXP x, SEXP len, SEXP hop, SEXP thr) {
  clab::who = "vadrm";
  const int L = Rf_asInteger(len), H = Rf_asInteger(hop);
  const R_xlen_t n = XLENGTH(x);
  if (n < L) fail("the signal is shorter than one frame.");
  const R_xlen_t nf = 1 + (n - L) / H;
  SEXP db = PROTECT(Rf_allocVector(REALSXP, nf));
  SEXP kp = PROTECT(Rf_allocVector(LGLSXP, nf));
  const int rc = clab_vadrm(REAL(x), n, L, H, Rf_asReal(thr), REAL(db), LOGICAL(kp));
  if (rc == CLAB_EDOM) fail("the signal is silent (all zero) or not finite.");
  if (rc != CLAB_OK) fail("the frame sizes are not valid.");
  static const char *const nm[] = {"db", "keep", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, db);
  SET_VECTOR_ELT(out, 1, kp);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// cepnm(): x a finite double matrix (frames by dimensions) from R.
SEXP C_clab_r_cepnm(SEXP x, SEXP mthd, SEXP win) {
  clab::who = "cepnm";
  SEXP dm = Rf_getAttrib(x, R_DimSymbol);
  if (TYPEOF(x) != REALSXP || TYPEOF(dm) != INTSXP || XLENGTH(dm) != 2) fail("internal: `x` must be a matrix.");
  const int n = INTEGER(dm)[0], d = INTEGER(dm)[1];
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, n, d));
  const int rc = clab_cepnm(REAL(x), n, d, Rf_asInteger(mthd), Rf_asInteger(win), REAL(o));
  if (rc == CLAB_EDOM) fail("a column has no variation within a window (CMVN).");
  if (rc != CLAB_OK) fail("`win` must be an odd whole number.");
  Rf_setAttrib(o, R_DimNamesSymbol, Rf_getAttrib(x, R_DimNamesSymbol));
  UNPROTECT(1);
  return o;
}

// ivtrn(): the UBM, the stacked frames and the offsets checked in R; Ti
// NULL (train from draws) or the G M by R matrix to extract with.
SEXP C_clab_r_ivtrn(SEXP w, SEXP mu, SEXP v, SEXP X, SEXP off, SEXP R, SEXP maxit, SEXP md, SEXP seed, SEXP Ti) {
  clab::who = "ivtrn";
  const int G = static_cast<int>(XLENGTH(w)), M = Rf_ncols(mu), J = static_cast<int>(XLENGTH(off)) - 1;
  const int r = Rf_asInteger(R);
  const long long nt = Rf_nrows(X);
  std::vector<long long> of(static_cast<std::size_t>(J) + 1);
  for (int j = 0; j <= J; ++j) of[j] = static_cast<long long>(REAL(off)[j]);
  SEXP T = PROTECT(Rf_allocMatrix(REALSXP, G * M, r));
  const int init = !Rf_isNull(Ti);
  if (init) std::copy(REAL(Ti), REAL(Ti) + XLENGTH(Ti), REAL(T));
  SEXP iv = PROTECT(Rf_allocMatrix(REALSXP, J, r));
  const int rc = clab_ivtrn(REAL(w), REAL(mu), REAL(v), G, M, REAL(X), nt, of.data(), J, r, Rf_asInteger(maxit),
                            Rf_asLogical(md) == 1, Rf_asInteger(seed), init, REAL(T), REAL(iv));
  if (rc == CLAB_EDOM) fail("a step of the EM algorithm is singular, or the UBM is not valid.");
  if (rc != CLAB_OK) fail("the recordings or the sizes are not valid.");
  static const char *const nm[] = {"T", "iv", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, T);
  SET_VECTOR_ELT(out, 1, iv);
  out = clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

// cldfr(): x a finite double matrix, g integer codes 0..S-1, checked in R.
SEXP C_clab_r_cldfr(SEXP x, SEXP g, SEXP S, SEXP k) {
  clab::who = "cldfr";
  const int n = Rf_nrows(x), p = Rf_ncols(x), kk = Rf_asInteger(k);
  SEXP W = PROTECT(Rf_allocMatrix(REALSXP, p, kk));
  SEXP ev = PROTECT(Rf_allocVector(REALSXP, kk));
  SEXP ct = PROTECT(Rf_allocVector(REALSXP, p));
  const int rc = clab_cldfr(REAL(x), n, p, INTEGER(g), Rf_asInteger(S), kk, REAL(W), REAL(ev), REAL(ct));
  if (rc == CLAB_EDOM) fail("the within-speaker covariance is singular: fewer dimensions or more recordings.");
  if (rc != CLAB_OK) fail("the sizes are not valid.");
  static const char *const nm[] = {"W", "ev", "ctr", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, W);
  SET_VECTOR_ELT(out, 1, ev);
  SET_VECTOR_ELT(out, 2, ct);
  out = clab::nlist(out, nm);
  UNPROTECT(4);
  return out;
}

// pldalr(): training x and codes g (or NULL with mu, Sw, Sb given), pairs
// vq, vk (m by p), all checked in R.
SEXP C_clab_r_pldalr(SEXP x, SEXP g, SEXP S, SEXP mu, SEXP Sw, SEXP Sb, SEXP vq, SEXP vk) {
  clab::who = "pldalr";
  const int p = Rf_ncols(vq), m = Rf_nrows(vq);
  SEXP pm = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP pw = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  SEXP pb = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  if (!Rf_isNull(x)) {
    if (clab_pldafit(REAL(x), Rf_nrows(x), p, INTEGER(g), Rf_asInteger(S), REAL(pm), REAL(pw), REAL(pb)) != CLAB_OK) {
      fail("the training vectors are not valid.");
    }
  } else {
    std::copy(REAL(mu), REAL(mu) + p, REAL(pm));
    std::copy(REAL(Sw), REAL(Sw) + p * p, REAL(pw));
    std::copy(REAL(Sb), REAL(Sb) + p * p, REAL(pb));
  }
  SEXP l = PROTECT(Rf_allocVector(REALSXP, m));
  if (clab_pldalr(REAL(pm), REAL(pw), REAL(pb), p, REAL(vq), REAL(vk), m, REAL(l)) != CLAB_OK) {
    fail("the covariances are not positive definite: more speakers or recordings, or fewer dimensions.");
  }
  static const char *const nm[] = {"llr", "mu", "sw", "sb", ""};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, l);
  SET_VECTOR_ELT(out, 1, pm);
  SET_VECTOR_ELT(out, 2, pw);
  SET_VECTOR_ELT(out, 3, pb);
  out = clab::nlist(out, nm);
  UNPROTECT(5);
  return out;
}

}  // extern "C"
