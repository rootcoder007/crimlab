// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The shoeprint image family (src/shp.cpp; R/pnmrd.R, R/shprep.R,
// R/thrbin.R, R/cclab.R, R/rgsl.R, R/shacc.R) for clab_jrun(): the checks
// of the R functions in their words, then the kernels. Included after
// jsgnl.inc (sg::str1, sg::slurp, sg::nd).

namespace sh {

// An image argument: a matrix of finite numbers (h rows, w columns),
// column major.
// A string is the path of a PNG or PGM/PPM file, read and decoded here.
inline bool img(Ctx &c, const char *nm, int &h, int &w, std::vector<double> &v) {
  const Val &o = c[nm];
  if (o.t == Val::STR || (o.t == Val::ARR && o.a.size() == 1 && o.a[0].t == Val::STR)) {
    std::vector<unsigned char> b;
    CK(sg::slurp(c, o.t == Val::STR ? o.s : o.a[0].s, b));
    static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    const bool png = b.size() >= 8 && std::memcmp(b.data(), sig, 8) == 0;
    const long long n = static_cast<long long>(b.size());
    double info[4];
    int k = 0;
    auto rd = [&](double *m) {
      return png ? clab_pngrd(b.data(), n, m, info, &k) : clab_pnmrd(b.data(), n, m, info, &k);
    };
    if (rd(nullptr) != CLAB_OK || info[0] * info[1] > 1e9) {
      return c.fail("`%s`: the file is not a readable PNG, PGM or PPM image (reason %d).", nm, k);
    }
    v.assign(static_cast<std::size_t>(info[0] * info[1]), 0.0);
    if (rd(v.data()) != CLAB_OK) return c.fail("`%s`: the image data are damaged (reason %d).", nm, k);
    h = static_cast<int>(info[1]);
    w = static_cast<int>(info[0]);
    return true;
  }
  CK(nmat(c, o, nm, h, w, v));
  if (h < 1 || w < 1) return c.fail("`%s` must be an image: a numeric matrix.", nm);
  return true;
}

bool pnmrd(Ctx &c, Val &out) {
  static const char *const why[] = {
      "",
      "the file is not a PGM or PPM image (convert PNG, JPEG or TIFF to PGM first).",
      "PBM bitmaps (P1, P4) and PAM (P7) files are not read: convert to PGM.",
      "the header (width, height, maxval) is not valid.",
      "the file is truncated: fewer values than width times height.",
      "a value is above the stated maxval."};
  std::string p;
  CK(sg::str1(c, "file", p));
  std::vector<unsigned char> b;
  CK(sg::slurp(c, p, b));
  double info[4];
  int k = 0;
  const long long n = static_cast<long long>(b.size());
  if (clab_pnmrd(b.data(), n, nullptr, info, &k) != CLAB_OK) return c.fail("%s", why[k]);
  if (info[0] * info[1] > 1e9) return c.fail("the image is too large.");
  std::vector<double> m(static_cast<std::size_t>(info[0] * info[1]));
  if (clab_pnmrd(b.data(), n, m.data(), info, &k) != CLAB_OK) return c.fail("%s", why[k]);
  out = vobj();
  put(out, "img", vmat(m, static_cast<int>(info[1]), static_cast<int>(info[0])));
  put(out, "maxval", vnum(info[2]));
  put(out, "chan", vnum(info[3]));
  return true;
}

bool shprep(Ctx &c, Val &out) {
  int h = 0, w = 0;
  std::vector<double> I;
  CK(img(c, "x", h, w, I));
  for (double e : I) {
    if (!(e >= 0 && e <= 1)) return c.fail("`x` must have values in [0, 1].");
  }
  int inv = -1;
  if (c.has("inv") && c["inv"].t == Val::BOOL) inv = c["inv"].b ? 1 : 0;
  std::string m = "local", o = "gl";
  if (c.has("mthd")) CK(sg::str1(c, "mthd", m));
  if (c.has("ord")) CK(sg::str1(c, "ord", o));
  const int mi = m == "none" ? 0 : m == "global" ? 1 : m == "local" ? 2 : -1;
  if (mi < 0) return c.fail("`mthd` must be one of \"local\", \"global\", \"none\".");
  if (o != "gl" && o != "lg") return c.fail("`ord` must be one of \"gl\", \"lg\".");
  double blk, dmin, L, sig, lap;
  CK(sg::nd(c, "blk", 32, blk, 1, 1e6));
  if (blk != std::floor(blk)) return c.fail("`blk` must be a whole number.");
  CK(sg::nd(c, "dmin", 0.1, dmin, 0, 1, true));
  CK(sg::nd(c, "L", blk, L, 0, HUGE_VAL, true));
  CK(sg::nd(c, "sig", 0, sig, 0, 1e4));
  CK(sg::nd(c, "lap", 0, lap, 0));
  const std::size_t N = I.size();
  std::vector<double> r(N), lo(N), hi(N);
  int iv = 0;
  const int rc = clab_shprep(I.data(), h, w, inv, mi, static_cast<int>(blk), dmin, L, sig, lap, o == "lg", r.data(),
                             lo.data(), hi.data(), &iv);
  if (rc != CLAB_OK) return c.fail("the image must lie in [0, 1], and `L` must not be tiny against `blk`.");
  out = vobj();
  put(out, "img", vmat(r, h, w));
  put(out, "lo", vmat(lo, h, w));
  put(out, "hi", vmat(hi, h, w));
  put(out, "inv", vbool(iv != 0));
  put(out, "orig", vmat(I, h, w));
  put(out, "mthd", vstr(m));
  // as R: the settings used
  put(out, "blk", vnum(blk));
  put(out, "dmin", vnum(dmin));
  put(out, "L", vnum(L));
  put(out, "sig", vnum(sig));
  put(out, "lap", vnum(lap));
  put(out, "ord", vstr(o));
  return true;
}

bool thrbin(Ctx &c, Val &out) {
  int h = 0, w = 0;
  std::vector<double> I;
  CK(img(c, "x", h, w, I));
  for (double e : I) {
    if (!(e >= 0 && e <= 1)) return c.fail("`x` must have values in [0, 1].");
  }
  std::string m = "li";
  if (c.has("mthd")) CK(sg::str1(c, "mthd", m));
  if (m != "li" && m != "otsu") return c.fail("`mthd` must be one of \"li\", \"otsu\".");
  std::vector<int> b(I.size());
  std::vector<double> cr(255);
  double t = 0;
  if (clab_thrbin(I.data(), static_cast<long long>(I.size()), m == "otsu", b.data(), cr.data(), &t) != CLAB_OK) {
    return c.fail("the image has a single grey level: there is nothing to threshold.");
  }
  out = vobj();
  put(out, "img", vlmat(b.data(), h, w));
  put(out, "crit", vnums(cr));
  put(out, "thr", vnum(t));
  put(out, "mthd", vstr(m));
  return true;
}

// A binary image: true/false or 0/1 values.
inline bool bimg(Ctx &c, const char *nm, int &h, int &w, std::vector<int> &b) {
  const Val &o = c[nm];
  if (o.t != Val::ARR || o.a.empty() || o.a[0].t != Val::ARR) {
    return c.fail("`%s` must be a binary image: a logical or 0/1 matrix.", nm);
  }
  h = static_cast<int>(o.a.size());
  w = static_cast<int>(o.a[0].a.size());
  b.assign(static_cast<std::size_t>(h) * w, 0);
  for (int r = 0; r < h; ++r) {
    const Val &row = o.a[r];
    if (row.t != Val::ARR || static_cast<int>(row.a.size()) != w || w < 1) {
      return c.fail("`%s` must be a binary image: a logical or 0/1 matrix.", nm);
    }
    for (int k = 0; k < w; ++k) {
      const Val &e = row.a[k];
      int v = -1;
      if (e.t == Val::BOOL) v = e.b;
      if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) v = static_cast<int>(e.n);
      if (v < 0) return c.fail("`%s` must be a binary image: a logical or 0/1 matrix.", nm);
      b[r + static_cast<std::size_t>(h) * k] = v;
    }
  }
  return true;
}

// The regions of a binary image as cclab() in R returns them (1-based).
// The region table of cclab() (R's data frame): one row per region, or per
// region of keep (1-based), with nreg after id when given (rgsl()).
inline Val regs(const std::vector<int> &lab, int h, int w, int K, const std::vector<int> *keep = nullptr,
                const std::vector<double> *nreg = nullptr) {
  std::vector<double> st(static_cast<std::size_t>(K) * 9);
  clab_ccstat(lab.data(), h, w, K, st.data());
  std::vector<int> ix;
  if (keep) {
    ix = *keep;
  } else {
    for (int i = 1; i <= K; ++i) ix.push_back(i);
  }
  Val f = vobj();
  static const char *const nm[] = {"area", "row", "col", "rmin", "rmax", "cmin", "cmax", "hull", "solid"};
  put(f, "id", vnums(std::vector<double>(ix.begin(), ix.end())));
  if (nreg) put(f, "nreg", vnums(*nreg));
  for (int j = 0; j < 9; ++j) {
    std::vector<double> v;
    for (int i : ix) v.push_back(st[static_cast<std::size_t>(K) * j + (i - 1)] + (j >= 1 && j <= 6 ? 1 : 0));
    put(f, nm[j], vnums(v));
  }
  return f;
}

bool cclab(Ctx &c, Val &out) {
  int h = 0, w = 0, K = 0;
  std::vector<int> b;
  CK(bimg(c, "x", h, w, b));
  double cn;
  CK(sg::nd(c, "conn", 8, cn));
  if (cn != 4 && cn != 8) return c.fail("`conn` must be 4 or 8.");
  std::vector<int> lab(b.size());
  clab_cclab(b.data(), h, w, static_cast<int>(cn), lab.data(), &K);
  std::vector<double> ld(lab.begin(), lab.end());
  out = vobj();
  put(out, "lab", vmat(ld, h, w));
  put(out, "reg", regs(lab, h, w, K));
  put(out, "conn", vnum(cn));
  return true;
}

bool rgsl(Ctx &c, Val &out) {
  int h = 0, w = 0, K = 0;
  std::vector<int> b;
  CK(bimg(c, "x", h, w, b));
  std::vector<int> lab(b.size());
  clab_cclab(b.data(), h, w, 8, lab.data(), &K);
  if (K < 1) return c.fail("the image has no white region.");
  double hc = NAN;
  if (c.has("h")) {
    CK(sg::nd(c, "h", 0, hc));
    if (!(hc > 0)) return c.fail("`h` must be positive.");
  }
  std::vector<int> mb(K);
  std::vector<double> ms(static_cast<std::size_t>(K - 1) * 3);
  if (clab_rgsl(lab.data(), h, w, K, &hc, mb.data(), ms.data()) != CLAB_OK) return c.fail("the labels are not valid.");
  int nc = 0;
  for (int e : mb) nc = std::max(nc, e);
  std::vector<int> l2(lab.size());
  for (std::size_t p = 0; p < l2.size(); ++p) l2[p] = lab[p] ? mb[lab[p] - 1] : 0;
  std::vector<double> md(mb.begin(), mb.end());
  out = vobj();
  put(out, "memb", vnums(md));
  // as R: the tree a table of from, to and dist (the columns of ms), the
  // clusters with their region count, and the labels
  const std::size_t E = static_cast<std::size_t>(K - 1);
  Val mt = vobj();
  put(mt, "from", vnums(std::vector<double>(ms.begin(), ms.begin() + E)));
  put(mt, "to", vnums(std::vector<double>(ms.begin() + E, ms.begin() + 2 * E)));
  put(mt, "dist", vnums(std::vector<double>(ms.begin() + 2 * E, ms.end())));
  put(out, "mst", mt);
  put(out, "h", vnum(hc));
  std::vector<double> nr(nc, 0.0);
  for (int e : mb) nr[e - 1] += 1;
  put(out, "clus", regs(l2, h, w, nc, nullptr, &nr));
  put(out, "lab", vmat(std::vector<double>(lab.begin(), lab.end()), h, w));
  return true;
}

bool shacc(Ctx &c, Val &out) {
  int h = 0, w = 0, K = 0;
  std::vector<int> b;
  CK(bimg(c, "x", h, w, b));
  std::string s = "hull";
  if (c.has("shape")) CK(sg::str1(c, "shape", s));
  if (s != "hull" && s != "ellipse") return c.fail("`shape` must be one of \"hull\", \"ellipse\".");
  double mp, sw, mw, cn;
  CK(sg::nd(c, "minpx", 4, mp, 1, 1e9));
  CK(sg::nd(c, "swear", 0.8, sw, 0, 1));
  CK(sg::nd(c, "minwear", 50, mw, 0));
  CK(sg::nd(c, "conn", 8, cn));
  if (mp != std::floor(mp)) return c.fail("`minpx` must be a whole number.");
  if (cn != 4 && cn != 8) return c.fail("`conn` must be 4 or 8.");
  std::vector<int> lab(b.size()), cd(b.size()), ty(b.size()), ow(b.size());
  clab_cclab(b.data(), h, w, static_cast<int>(cn), lab.data(), &K);
  int nc = 0;
  if (clab_shacc(lab.data(), h, w, K, s == "ellipse", static_cast<int>(mp), cd.data(), ty.data(), ow.data(), &nc) !=
      CLAB_OK) {
    return c.fail("the labels or settings are not valid.");
  }
  std::vector<double> st(static_cast<std::size_t>(nc) * 7);
  clab_shaccst(cd.data(), ty.data(), ow.data(), h, w, nc, st.data());
  Val acc = vobj();
  static const char *const nm[] = {"region", "type", "area", "row", "col", "orient", "elong"};
  std::vector<double> id(nc);
  for (int i = 0; i < nc; ++i) id[i] = i + 1;
  put(acc, "id", vnums(id));
  for (int j = 0; j < 7; ++j) {
    std::vector<double> v(st.begin() + static_cast<long long>(nc) * j, st.begin() + static_cast<long long>(nc) * (j + 1));
    if (j == 1) {
      Val t = varr();
      for (double e : v) t.a.push_back(vstr(e == 1 ? "missing" : "excess"));
      put(acc, nm[j], t);
      continue;
    }
    if (j == 3 || j == 4) {
      for (double &e : v) e += 1;
    }
    put(acc, nm[j], vnums(v));
  }
  // wear: the rows of the region table with solidity below swear and area
  // at least minwear, as in R
  std::vector<double> rs(static_cast<std::size_t>(K) * 9);
  clab_ccstat(lab.data(), h, w, K, rs.data());
  std::vector<int> wk;
  for (int i = 0; i < K; ++i) {
    if (rs[i + static_cast<std::size_t>(K) * 8] < sw && rs[i] >= mw) wk.push_back(i + 1);
  }
  Val wr = regs(lab, h, w, K, &wk);
  std::vector<double> cdd(cd.begin(), cd.end());
  out = vobj();
  put(out, "acc", acc);
  put(out, "wear", wr);
  put(out, "cand", vmat(cdd, h, w));
  put(out, "lab", vmat(std::vector<double>(lab.begin(), lab.end()), h, w));
  put(out, "shape", vstr(s));
  return true;
}

bool phcorr(Ctx &c, Val &out) {
  int h = 0, w = 0, h2 = 0, w2 = 0;
  std::vector<double> a, b;
  CK(img(c, "a", h, w, a));
  CK(img(c, "b", h2, w2, b));
  if (h != h2 || w != w2) return c.fail("`a` and `b` must have the same size.");
  std::string m = "poc";
  if (c.has("mthd")) CK(sg::str1(c, "mthd", m));
  if (m != "poc" && m != "ncc") return c.fail("`mthd` must be one of \"poc\", \"ncc\".");
  int H = 1, W = 1;
  while (H < h) H *= 2;
  while (W < w) W *= 2;
  if (static_cast<double>(H) * W > 268435456.0) return c.fail("the images are too large.");
  auto pad = [&](const std::vector<double> &v) {
    double mn = 0;
    for (double e : v) mn += e;
    mn /= static_cast<double>(v.size());
    std::vector<double> o(static_cast<std::size_t>(H) * W, mn);
    for (int cc = 0; cc < w; ++cc) {
      for (int r = 0; r < h; ++r) o[r + static_cast<std::size_t>(H) * cc] = v[r + static_cast<std::size_t>(h) * cc];
    }
    return o;
  };
  const std::vector<double> pa = pad(a), pb = pad(b);
  std::vector<double> s(pa.size());
  double pk[3];
  if (clab_phcorr(pa.data(), pb.data(), H, W, m == "poc", s.data(), pk) != CLAB_OK) {
    return c.fail("an image is constant: its correlation is not defined.");
  }
  const double sr = pk[1] > H / 2.0 ? pk[1] - H : pk[1], sc = pk[2] > W / 2.0 ? pk[2] - W : pk[2];
  static const char *const sn[] = {"row", "col"};
  const double sv[2] = {sr, sc};
  const double dm[2] = {static_cast<double>(H), static_cast<double>(W)};
  out = vobj();
  put(out, "peak", vnum(pk[0]));
  put(out, "shift", nvec(2, sn, sv));
  put(out, "surf", vmat(s, H, W));
  put(out, "mthd", vstr(m));
  put(out, "dim", vnums(dm, 2));
  return true;
}

bool fmreg(Ctx &c, Val &out) {
  int h = 0, w = 0, h2 = 0, w2 = 0;
  std::vector<double> a, b;
  CK(img(c, "a", h, w, a));
  CK(img(c, "b", h2, w2, b));
  if (h != h2 || w != w2) return c.fail("`a` and `b` must have the same size.");
  double na, nr;
  CK(sg::nd(c, "na", 256, na, 4, 16384));
  CK(sg::nd(c, "nr", 128, nr, 4, 16384));
  const int ia = static_cast<int>(na), ir = static_cast<int>(nr);
  if (ia != na || (ia & (ia - 1))) return c.fail("`na` must be a power of 2.");
  if (ir != nr || (ir & (ir - 1))) return c.fail("`nr` must be a power of 2.");
  int n = 8;
  while (n < std::max(h, w)) n *= 2;
  if (n > 4096) return c.fail("the images are too large (side above 4096).");
  auto pad = [&](const std::vector<double> &v) {
    double m = 0;
    for (double e : v) m += e;
    m /= static_cast<double>(v.size());
    std::vector<double> o(static_cast<std::size_t>(n) * n, m);
    for (int cc = 0; cc < w; ++cc) {
      for (int r = 0; r < h; ++r) o[r + static_cast<std::size_t>(n) * cc] = v[r + static_cast<std::size_t>(h) * cc];
    }
    return o;
  };
  const std::vector<double> pa = pad(a), pb = pad(b);
  std::vector<double> bw(pa.size());
  double e[6];
  if (clab_fmreg(pa.data(), pb.data(), n, ia, ir, e, bw.data()) != CLAB_OK) {
    return c.fail("an image is constant or not finite: nothing to register.");
  }
  static const char *const sn[] = {"row", "col"};
  static const char *const rn[] = {"angle", "scale"};
  const double rv[2] = {180.0 / ia, std::pow(n / 2 - 1.0, 1.0 / ir)};
  out = vobj();
  put(out, "angle", vnum(e[0]));
  put(out, "scale", vnum(e[1]));
  put(out, "shift", nvec(2, sn, e + 2));
  put(out, "qual", vnum(e[4]));
  put(out, "lpeak", vnum(e[5]));
  put(out, "res", nvec(2, rn, rv));
  put(out, "aligned", vmat(bw, n, n));
  // as R: the two images as given
  put(out, "a", c["a"]);
  put(out, "b", c["b"]);
  return true;
}

bool pngrd(Ctx &c, Val &out) {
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
  std::string p;
  CK(sg::str1(c, "file", p));
  std::vector<unsigned char> b;
  CK(sg::slurp(c, p, b));
  double info[4];
  int k = 0;
  const long long n = static_cast<long long>(b.size());
  if (clab_pngrd(b.data(), n, nullptr, info, &k) != CLAB_OK) return c.fail("%s", why[k]);
  std::vector<double> m(static_cast<std::size_t>(info[0] * info[1]));
  if (clab_pngrd(b.data(), n, m.data(), info, &k) != CLAB_OK) return c.fail("%s", why[k]);
  out = vobj();
  put(out, "img", vmat(m, static_cast<int>(info[1]), static_cast<int>(info[0])));
  put(out, "bits", vnum(info[2]));
  put(out, "ctype", vnum(info[3]));
  return true;
}

}  // namespace sh
