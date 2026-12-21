// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The voice signal family (src/sgnl.cpp, src/ivec.cpp; R/wavrd.R,
// R/spgrm.R, R/mfccx.R, R/vadrm.R, R/cepnm.R, R/ivtrn.R, R/cldfr.R,
// R/pldalr.R) for clab_jrun(): the checks of the R functions in their
// words, then the kernels. Included after jx.inc (vobj, vmat, nmat,
// flagd, seed, wholed) with sgnl.h included by jrun.cpp.

namespace sg {

// One string argument.
inline bool str1(Ctx &c, const char *nm, std::string &s) {
  const Val &o = c[nm];
  if (o.t == Val::ARR && o.a.size() == 1 && o.a[0].t == Val::STR) {
    s = o.a[0].s;
    return true;
  }
  if (o.t != Val::STR) return c.fail("`%s` must be one path.", nm);
  s = o.s;
  return true;
}

// The bytes of a file on this machine.
inline bool slurp(Ctx &c, const std::string &p, std::vector<unsigned char> &b) {
  std::FILE *h = std::fopen(p.c_str(), "rb");
  if (!h) return c.fail("`file` (%s) does not exist.", p.c_str());
  unsigned char buf[65536];
  std::size_t k;
  while ((k = std::fread(buf, 1, sizeof buf, h)) > 0) b.insert(b.end(), buf, buf + k);
  std::fclose(h);
  return true;
}

// A scalar number with its default.
inline bool nd(Ctx &c, const char *nm, double def, double &v, double lo = -HUGE_VAL, double hi = HUGE_VAL,
               bool open = false) {
  if (!c.has(nm)) {
    v = def;
    return true;
  }
  Dv d;
  CK(num(c, c[nm], nm, d, 1));
  v = d[0];
  if (v < lo || v > hi || (open && v == lo)) return c.fail("`%s` is out of range.", nm);
  return true;
}

bool wavrd(Ctx &c, Val &out) {
  static const char *const why[] = {
      "",
      "the file is not a RIFF/WAVE file.",
      "the file has no fmt chunk.",
      "the file is not PCM or IEEE float (compressed audio: convert it to PCM WAV first).",
      "the bits per sample must be 8, 16, 24 or 32 (PCM) or 32 or 64 (float).",
      "the file has no data chunk.",
      "the file is truncated: a chunk runs past its end.",
      "the file states no channels or no sampling rate."};
  std::string p;
  CK(str1(c, "file", p));
  std::vector<unsigned char> b;
  CK(slurp(c, p, b));
  double info[5];
  int w = 0;
  const long long n = static_cast<long long>(b.size());
  if (clab_wavrd(b.data(), n, nullptr, info, &w) != CLAB_OK) return c.fail("%s", why[w]);
  std::vector<double> x(static_cast<std::size_t>(info[4]));
  clab_wavrd(b.data(), n, x.data(), info, &w);
  out = vobj();
  put(out, "x", vnums(x));
  put(out, "rate", vnum(info[0]));
  put(out, "chan", vnum(info[1]));
  put(out, "bits", vnum(info[2]));
  put(out, "enc", vstr(info[3] == 3 ? "float" : "pcm"));
  return true;
}

// spgrm()'s framing: L, H and nfft from the arguments, as R computes them.
struct Frm {
  int L = 0, H = 0, K = 0;
  double rate = 0, pre = 0;
};
inline bool frm(Ctx &c, long long n, Frm &f) {
  double wl, st, nf;
  CK(nd(c, "rate", NAN, f.rate));
  if (!(f.rate > 0)) return c.fail("`rate` must be positive.");
  CK(nd(c, "wlen", 0.02, wl));
  CK(nd(c, "step", 0.01, st));
  CK(nd(c, "pre", 0, f.pre, 0, 1));
  if (!(wl > 0)) return c.fail("`wlen` must be positive.");
  if (!(st > 0)) return c.fail("`step` must be positive.");
  if (f.pre >= 1) return c.fail("`pre` must be below 1.");
  // A frame or hop this long fits no signal, and the cast below is undefined for
  // a value an int cannot hold: the fuzzer's mfccx asked for 1.07e15 samples in
  // a frame (rate = 1.07e17, wlen = 0.01).
  const double lraw = std::nearbyint(wl * f.rate);
  const double hraw = std::nearbyint(st * f.rate);
  if (lraw > static_cast<double>(INT_MAX)) {
    return c.fail("`wlen` x `rate` must be at most 2^31 - 1 samples.");
  }
  if (hraw > static_cast<double>(INT_MAX)) {
    return c.fail("`step` x `rate` must be at most 2^31 - 1 samples.");
  }
  f.L = static_cast<int>(lraw);
  f.H = static_cast<int>(hraw);
  if (f.L < 2) return c.fail("`wlen` must span at least 2 samples.");
  if (f.H < 1) return c.fail("`step` must span at least 1 sample.");
  if (n < f.L) return c.fail("`x` (%lld samples) is shorter than one frame (%d).", n, f.L);
  if (!c.has("nfft")) {
    f.K = 1;
    while (f.K < f.L) f.K *= 2;
    return true;
  }
  CK(nd(c, "nfft", 0, nf, f.L));
  if (nf != std::floor(nf) || nf > 1073741824.0) {
    return c.fail("`nfft` must be a power of 2 at least the frame (%d).", f.L);
  }
  f.K = static_cast<int>(nf);
  if (f.K & (f.K - 1)) return c.fail("`nfft` must be a power of 2 at least the frame (%d).", f.L);
  return true;
}

// The spectrogram of c["x"] as spgrm() in R returns it.
inline bool spg(Ctx &c, Frm &f, std::vector<double> &P, long long &nf) {
  Dv x;
  CK(num(c, c["x"], "x", x));
  const long long n = static_cast<long long>(x.n());
  CK(frm(c, n, f));
  nf = 1 + (n - f.L) / f.H;
  P.assign(static_cast<std::size_t>(nf) * (f.K / 2 + 1), 0.0);
  std::vector<double> w(static_cast<std::size_t>(f.L));
  if (clab_spgrm(x.p(), n, f.L, f.H, f.K, f.pre, P.data(), w.data()) != CLAB_OK) {
    return c.fail("the frame sizes are not valid.");
  }
  return true;
}

bool spgrm(Ctx &c, Val &out) {
  Frm f;
  std::vector<double> P;
  long long nf = 0;
  CK(spg(c, f, P, nf));
  const int nb = f.K / 2 + 1;
  std::vector<double> fq(static_cast<std::size_t>(nb)), tm(static_cast<std::size_t>(nf));
  std::vector<double> w(static_cast<std::size_t>(f.L));
  for (int k = 0; k < nb; ++k) fq[k] = k * f.rate / f.K;
  for (long long i = 0; i < nf; ++i) tm[i] = (static_cast<double>(i) * f.H + (f.L - 1) / 2.0) / f.rate;
  for (int i = 0; i < f.L; ++i) w[i] = 0.54 - 0.46 * std::cos(6.283185307179586476925286766559 * i / (f.L - 1));
  out = vobj();
  put(out, "P", vmat(P, static_cast<int>(nf), nb));
  put(out, "freq", vnums(fq));
  put(out, "time", vnums(tm));
  put(out, "win", vnums(w));
  put(out, "rate", vnum(f.rate));
  put(out, "len", vnum(f.L));
  put(out, "hop", vnum(f.H));
  put(out, "nfft", vnum(f.K));
  put(out, "pre", vnum(f.pre));
  return true;
}

bool mfccx(Ctx &c, Val &out) {
  Frm f;
  std::vector<double> P;
  long long nf = 0;
  CK(spg(c, f, P, nf));
  double J, C, o, k;
  CK(nd(c, "nfilt", 26, J, 2));
  CK(nd(c, "ncep", 14, C, 1));
  CK(nd(c, "ord", 2, o, 0, 2));
  CK(nd(c, "k", 2, k, 1));
  if (J != std::floor(J) || C != std::floor(C) || o != std::floor(o) || k != std::floor(k) || J > 1e6 || k > 1e6) {
    return c.fail("`nfilt`, `ncep`, `ord` and `k` must be whole numbers.");
  }
  if (C >= J) return c.fail("`ncep` must be below `nfilt` (%d).", static_cast<int>(J));
  double b[2] = {0, f.rate / 2};
  if (c.has("band")) {
    Dv bd;
    CK(num(c, c["band"], "band", bd, 2));
    b[0] = bd[0];
    b[1] = bd[1];
  }
  if (!(b[0] >= 0) || b[0] >= b[1] || b[1] > f.rate / 2) {
    return c.fail("`band` must be two increasing frequencies from 0 to %g Hz.", f.rate / 2);
  }
  const int nb = f.K / 2 + 1, Ji = static_cast<int>(J), Ci = static_cast<int>(C), oi = static_cast<int>(o);
  const int n = static_cast<int>(nf);
  std::vector<double> cc(static_cast<std::size_t>(n) * Ci * (1 + oi)), fb(static_cast<std::size_t>(Ji) * nb),
      lE(static_cast<std::size_t>(n) * Ji);
  if (clab_mfccx(P.data(), n, nb, f.rate, Ji, b[0], b[1], Ci, static_cast<int>(k), oi, cc.data(), fb.data(),
                 lE.data()) != CLAB_OK) {
    return c.fail("the filter bank or the sizes are not valid.");
  }
  std::vector<double> fq(static_cast<std::size_t>(nb)), tm(static_cast<std::size_t>(n));
  for (int q = 0; q < nb; ++q) fq[q] = q * f.rate / f.K;
  for (int i = 0; i < n; ++i) tm[i] = (static_cast<double>(i) * f.H + (f.L - 1) / 2.0) / f.rate;
  out = vobj();
  put(out, "c", vmat(cc, n, Ci * (1 + oi)));
  put(out, "time", vnums(tm));
  put(out, "fb", vmat(fb, Ji, nb));
  put(out, "lE", vmat(lE, n, Ji));
  put(out, "freq", vnums(fq));
  put(out, "band", vnums(b, 2));
  put(out, "ord", vnum(o));
  put(out, "k", vnum(k));
  return true;
}

bool vadrm(Ctx &c, Val &out) {
  Dv x;
  CK(num(c, c["x"], "x", x));
  double rate, thr, wl, st;
  CK(nd(c, "rate", NAN, rate));
  if (!(rate > 0)) return c.fail("`rate` must be positive.");
  CK(nd(c, "thr", -30, thr, -HUGE_VAL, 0));
  CK(nd(c, "wlen", 0.02, wl));
  CK(nd(c, "step", 0.01, st));
  if (!(wl > 0) || !(st > 0)) return c.fail("`wlen` and `step` must be positive.");
  // Bounded before the cast: a frame or hop this long fits no signal, and the
  // cast is undefined for a value an int cannot hold (the fuzzer's 1.07e15).
  const double lraw = std::nearbyint(wl * rate), hraw = std::nearbyint(st * rate);
  if (lraw > static_cast<double>(INT_MAX)) {
    return c.fail("`wlen` x `rate` must be at most 2^31 - 1 samples.");
  }
  if (hraw > static_cast<double>(INT_MAX)) {
    return c.fail("`step` x `rate` must be at most 2^31 - 1 samples.");
  }
  const int L = static_cast<int>(lraw), H = static_cast<int>(hraw);
  if (L < 1 || H < 1) return c.fail("`wlen` and `step` must span a sample.");
  const long long n = static_cast<long long>(x.n());
  if (n < L) return c.fail("`x` (%lld samples) is shorter than one frame (%d).", n, L);
  const long long nf = 1 + (n - L) / H;
  std::vector<double> db(static_cast<std::size_t>(nf)), tm(static_cast<std::size_t>(nf));
  std::vector<int> kp(static_cast<std::size_t>(nf));
  if (clab_vadrm(x.p(), n, L, H, thr, db.data(), kp.data()) != CLAB_OK) {
    return c.fail("the signal is silent (all zero) or not finite.");
  }
  for (long long i = 0; i < nf; ++i) tm[i] = (static_cast<double>(i) * H + (L - 1) / 2.0) / rate;
  out = vobj();
  put(out, "db", vnums(db));
  put(out, "keep", vlgls(kp.data(), kp.size()));
  put(out, "time", vnums(tm));
  put(out, "thr", vnum(thr));
  put(out, "rate", vnum(rate));
  put(out, "len", vnum(L));
  put(out, "hop", vnum(H));
  return true;
}

bool cepnm(Ctx &c, Val &out) {
  int n = 0, d = 0;
  std::vector<double> x;
  CK(nmat(c, c["x"], "x", n, d, x));
  std::string m = "cms";
  if (c.has("mthd")) CK(str1(c, "mthd", m));
  const int mi = m == "cms" ? 0 : m == "cmvn" ? 1 : m == "warp" ? 2 : -1;
  if (mi < 0) return c.fail("`mthd` must be one of \"cms\", \"cmvn\", \"warp\".");
  double w;
  CK(nd(c, "win", mi == 2 ? 301 : 0, w, 0));
  if (w != std::floor(w) || w > 2147483647.0 || (w > 0 && std::fmod(w, 2) == 0)) {
    return c.fail("`win` must be odd (or 0).");
  }
  std::vector<double> o(x.size());
  const int rc = clab_cepnm(x.data(), n, d, mi, static_cast<int>(w), o.data());
  if (rc == CLAB_EDOM) return c.fail("a column has no variation within a window (CMVN).");
  if (rc != CLAB_OK) return c.fail("`x` must be a numeric matrix of frames by dimensions.");
  out = vobj();
  put(out, "x", vmat(o, n, d));
  put(out, "raw", vmat(x, n, d));
  put(out, "mthd", vstr(m));
  put(out, "win", vnum(w));
  return true;
}

// A list of recordings (each a matrix of d columns) stacked column major,
// with the offsets.
inline bool recs(Ctx &c, const char *nm, int d, std::vector<double> &X, std::vector<long long> &off) {
  const Val &o = c[nm];
  if (o.t != Val::ARR || o.a.empty()) return c.fail("`%s` must be a list of numeric matrices.", nm);
  std::vector<std::vector<double>> ms;
  off.assign(1, 0);
  for (std::size_t k = 0; k < o.a.size(); ++k) {
    int nr = 0, nc = 0;
    std::vector<double> v;
    CK(nmat(c, o.a[k], nm, nr, nc, v));
    if (nc != d || nr < 1) return c.fail("`%s[[%d]]` must be a finite numeric matrix of %d columns.", nm, int(k + 1), d);
    off.push_back(off.back() + nr);
    ms.push_back(v);
  }
  const long long nt = off.back();
  X.assign(static_cast<std::size_t>(nt) * d, 0.0);
  for (std::size_t k = 0; k < ms.size(); ++k) {
    const long long nr = off[k + 1] - off[k];
    for (int j = 0; j < d; ++j) {
      for (long long i = 0; i < nr; ++i) X[off[k] + i + nt * j] = ms[k][i + nr * j];
    }
  }
  return true;
}

// The UBM object of gmmubm(): w, mu, var.
inline bool ubm(Ctx &c, std::vector<double> &w, std::vector<double> &mu, std::vector<double> &v, int &G, int &M) {
  const Val &u = c["ubm"];
  if (u.t != Val::OBJ) return c.fail("`ubm` must be a list of `w`, `mu` and `var` (gmmubm()$ubm).");
  const Val *pw = nullptr, *pm = nullptr, *pv = nullptr;
  for (std::size_t k = 0; k < u.k.size(); ++k) {
    if (u.k[k] == "w") pw = &u.a[k];
    if (u.k[k] == "mu") pm = &u.a[k];
    if (u.k[k] == "var") pv = &u.a[k];
  }
  if (!pw || !pm || !pv) return c.fail("`ubm` must be a list of `w`, `mu` and `var` (gmmubm()$ubm).");
  Dv dw;
  CK(num(c, *pw, "ubm$w", dw));
  w = dw.v;
  int r1 = 0, c1 = 0, r2 = 0, c2 = 0;
  CK(nmat(c, *pm, "ubm$mu", r1, c1, mu));
  CK(nmat(c, *pv, "ubm$var", r2, c2, v));
  G = static_cast<int>(w.size());
  M = c1;
  if (r1 != G || r2 != G || c2 != c1) {
    return c.fail("`ubm$mu` and `ubm$var` must be %d-row matrices of one size.", G);
  }
  for (double e : w) {
    if (!(e > 0)) return c.fail("`ubm$w` must be positive.");
  }
  for (double e : v) {
    if (!(e > 0)) return c.fail("`ubm` must have finite means and positive variances.");
  }
  return true;
}

bool ivtrn(Ctx &c, Val &out) {
  std::vector<double> w, mu, v, X, Y;
  int G = 0, M = 0;
  CK(ubm(c, w, mu, v, G, M));
  std::vector<long long> off, of2;
  CK(recs(c, "trn", M, X, off));
  const int J = static_cast<int>(off.size()) - 1;
  if (J < 2) return c.fail("`trn` must hold at least two recordings.");
  double r, mi, sd;
  bool md = true;
  CK(nd(c, "r", 10, r, 1, 10000));
  CK(nd(c, "maxit", 10, mi, 0, 1e6));
  CK(nd(c, "seed", 1, sd, -2147483647.0, 2147483647.0));
  CK(flagd(c, "md", true, md));
  if (r != std::floor(r) || mi != std::floor(mi) || sd != std::floor(sd)) {
    return c.fail("`r`, `maxit` and `seed` must be whole numbers.");
  }
  const int R = static_cast<int>(r);
  std::vector<double> T(static_cast<std::size_t>(G) * M * R), iv(static_cast<std::size_t>(J) * R);
  int rc = clab_ivtrn(w.data(), mu.data(), v.data(), G, M, X.data(), off.back(), off.data(), J, R,
                      static_cast<int>(mi), md, static_cast<int>(sd), 0, T.data(), iv.data());
  if (rc != CLAB_OK) return c.fail("a step of the EM algorithm is singular, or the UBM is not valid.");
  out = vobj();
  put(out, "T", vmat(T, G * M, R));
  put(out, "iv", vmat(iv, J, R));
  if (c.has("new")) {
    CK(recs(c, "new", M, Y, of2));
    const int J2 = static_cast<int>(of2.size()) - 1;
    std::vector<double> nv(static_cast<std::size_t>(J2) * R);
    rc = clab_ivtrn(w.data(), mu.data(), v.data(), G, M, Y.data(), of2.back(), of2.data(), J2, R, 0, 0, 0, 1,
                    T.data(), nv.data());
    if (rc != CLAB_OK) return c.fail("the new recordings are not valid.");
    put(out, "new", vmat(nv, J2, R));
  } else {
    put(out, "new", Val());
  }
  // as R: the background model as given
  put(out, "ubm", c["ubm"]);
  put(out, "r", vnum(r));
  put(out, "maxit", vnum(mi));
  put(out, "md", vbool(md));
  return true;
}

// Group labels (numbers or strings) as codes 0..S-1 in sorted order (as
// factor() for numbers; strings in byte order, which may differ from R's
// locale collation: the functions do not depend on the order).
inline bool grpcodes(Ctx &c, const char *nm, std::size_t n, std::vector<int> &g, int &S) {
  const Val &o = c[nm];
  if (o.t != Val::ARR || o.a.size() != n) return c.fail("`%s` must give the speaker of each row of `x`.", nm);
  bool numk = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (o.a[i].t == Val::STR) {
      numk = false;
    } else if (o.a[i].t != Val::NUM) {
      return c.fail("`%s` must give the speaker of each row of `x`.", nm);
    }
  }
  g.resize(n);
  if (numk) {
    std::vector<double> u(n);
    for (std::size_t i = 0; i < n; ++i) u[i] = o.a[i].n;
    std::vector<double> s = u;
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    S = static_cast<int>(s.size());
    for (std::size_t i = 0; i < n; ++i) g[i] = static_cast<int>(std::lower_bound(s.begin(), s.end(), u[i]) - s.begin());
    return true;
  }
  std::vector<std::string> u(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (o.a[i].t == Val::STR) {
      u[i] = o.a[i].s;
    } else {
      char b[40];
      std::snprintf(b, sizeof b, "%.15g", o.a[i].n);
      u[i] = b;
    }
  }
  std::vector<std::string> s = u;
  std::sort(s.begin(), s.end());
  s.erase(std::unique(s.begin(), s.end()), s.end());
  S = static_cast<int>(s.size());
  for (std::size_t i = 0; i < n; ++i) g[i] = static_cast<int>(std::lower_bound(s.begin(), s.end(), u[i]) - s.begin());
  return true;
}

bool cldfr(Ctx &c, Val &out) {
  int n = 0, p = 0, S = 0;
  std::vector<double> x;
  CK(nmat(c, c["x"], "x", n, p, x));
  std::vector<int> g;
  CK(grpcodes(c, "spk", static_cast<std::size_t>(n), g, S));
  if (S < 2) return c.fail("`spk` must have at least two speakers.");
  if (n - S < p) return c.fail("need at least %d rows (speakers + dimensions).", S + p);
  const int km = std::min(p, S - 1);
  double k;
  CK(nd(c, "k", km, k, 1, km));
  if (k != std::floor(k)) return c.fail("`k` must be a whole number.");
  const int K = static_cast<int>(k);
  std::vector<double> W(static_cast<std::size_t>(p) * K), ev(K), ct(p);
  if (clab_cldfr(x.data(), n, p, g.data(), S, K, W.data(), ev.data(), ct.data()) != CLAB_OK) {
    return c.fail("the within-speaker covariance is singular: fewer dimensions or more recordings.");
  }
  auto prj = [&](const std::vector<double> &m, int nr) {
    std::vector<double> z(static_cast<std::size_t>(nr) * K, 0.0);
    for (int i = 0; i < nr; ++i) {
      for (int r = 0; r < K; ++r) {
        for (int j = 0; j < p; ++j) z[i + static_cast<std::size_t>(nr) * r] += (m[i + static_cast<std::size_t>(nr) * j] - ct[j]) * W[j + static_cast<std::size_t>(p) * r];
      }
    }
    return z;
  };
  out = vobj();
  put(out, "W", vmat(W, p, K));
  put(out, "ev", vnums(ev));
  put(out, "ctr", vnums(ct));
  put(out, "z", vmat(prj(x, n), n, K));
  if (c.has("new")) {
    int n2 = 0, p2 = 0;
    std::vector<double> y;
    CK(nmat(c, c["new"], "new", n2, p2, y));
    if (p2 != p) return c.fail("`new` must be a finite numeric matrix of %d columns.", p);
    put(out, "new", vmat(prj(y, n2), n2, K));
  } else {
    put(out, "new", Val());
  }
  // as R: the speakers as given
  put(out, "spk", c["spk"]);
  return true;
}

bool pldalr(Ctx &c, Val &out) {
  int m = 0, p = 0, m2 = 0, p2 = 0;
  std::vector<double> vq, vk;
  auto rows = [&](const char *nm, int &nr, int &nc, std::vector<double> &v) -> bool {
    const Val &o = c[nm];
    if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) return nmat(c, o, nm, nr, nc, v);
    Dv d;
    CK(num(c, o, nm, d));
    v = d.v;
    nr = 1;
    nc = static_cast<int>(d.n());
    return true;
  };
  CK(rows("vq", m, p, vq));
  CK(rows("vk", m2, p2, vk));
  if (m != m2 || p != p2) return c.fail("`vq` and `vk` must have the same size.");
  if (c.has("x") == c.has("par")) return c.fail("give `x` and `spk`, or `par`.");
  std::vector<double> mu(p), sw(static_cast<std::size_t>(p) * p), sb(static_cast<std::size_t>(p) * p);
  if (c.has("x")) {
    int n = 0, px = 0, S = 0;
    std::vector<double> x;
    CK(rows("x", n, px, x));
    if (px != p) return c.fail("`x` must have %d columns.", p);
    std::vector<int> g;
    CK(grpcodes(c, "spk", static_cast<std::size_t>(n), g, S));
    if (S < 2 || n <= S) return c.fail("need at least two speakers and a speaker with two rows.");
    if (clab_pldafit(x.data(), n, p, g.data(), S, mu.data(), sw.data(), sb.data()) != CLAB_OK) {
      return c.fail("the training vectors are not valid.");
    }
  } else {
    const Val &o = c["par"];
    if (o.t != Val::OBJ) return c.fail("`par` must be a list of `mu`, `sw` and `sb`.");
    const char *const nm[] = {"mu", "sw", "sb"};
    std::vector<double> *dst[] = {&mu, &sw, &sb};
    for (int q = 0; q < 3; ++q) {
      bool got = false;
      for (std::size_t k = 0; k < o.k.size(); ++k) {
        if (o.k[k] != nm[q]) continue;
        std::vector<double> v;
        if (o.a[k].t == Val::ARR && !o.a[k].a.empty() && o.a[k].a[0].t == Val::ARR) {
          int a = 0, b = 0;
          CK(nmat(c, o.a[k], nm[q], a, b, v));
        } else {
          Dv d;
          CK(num(c, o.a[k], nm[q], d));
          v = d.v;
        }
        if (v.size() != dst[q]->size()) return c.fail("`par$%s` has the wrong size.", nm[q]);
        *dst[q] = v;
        got = true;
      }
      if (!got) return c.fail("`par` must be a list of `mu`, `sw` and `sb`.");
    }
  }
  std::vector<double> l(m), lr(m);
  if (clab_pldalr(mu.data(), sw.data(), sb.data(), p, vq.data(), vk.data(), m, l.data()) != CLAB_OK) {
    return c.fail("the covariances are not positive definite: more speakers or recordings, or fewer dimensions.");
  }
  for (int i = 0; i < m; ++i) lr[i] = std::exp(l[i]);
  out = vobj();
  // as R: one value is a number, and the result carries vq and vk (as matrices)
  put(out, "llr", vauto(l));
  put(out, "lr", vauto(lr));
  put(out, "mu", vauto(mu));
  put(out, "sw", vmat(sw, p, p));
  put(out, "sb", vmat(sb, p, p));
  put(out, "vq", vmat(vq, m, p));
  put(out, "vk", vmat(vk, m, p));
  return true;
}

}  // namespace sg
