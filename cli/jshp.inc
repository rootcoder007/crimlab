// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The shoeprint image family (src/shp.cpp; R/pnmrd.R, R/shprep.R,
// R/thrbin.R, R/cclab.R, R/rgsl.R, R/shacc.R) for clab_jrun(): the checks
// of the R functions in their words, then the kernels. Included after
// jsgnl.inc (sg::str1, sg::slurp, sg::nd).

namespace sh {

// An image argument: a matrix of finite numbers (h rows, w columns),
// column major.
inline bool img(Ctx &c, const char *nm, int &h, int &w, std::vector<double> &v) {
  CK(nmat(c, c[nm], nm, h, w, v));
  if (h < 1 || w < 1) return c.fail("`%s` must be an image: a numeric matrix", nm);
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
    if (!(e >= 0 && e <= 1)) return c.fail("`x` must have values in [0, 1]");
  }
  int inv = -1;
  if (c.has("inv") && c["inv"].t == Val::BOOL) inv = c["inv"].b ? 1 : 0;
  std::string m = "local", o = "gl";
  if (c.has("mthd")) CK(sg::str1(c, "mthd", m));
  if (c.has("ord")) CK(sg::str1(c, "ord", o));
  const int mi = m == "none" ? 0 : m == "global" ? 1 : m == "local" ? 2 : -1;
  if (mi < 0) return c.fail("`mthd` must be one of \"local\", \"global\", \"none\"");
  if (o != "gl" && o != "lg") return c.fail("`ord` must be one of \"gl\", \"lg\"");
  double blk, dmin, L, sig, lap;
  CK(sg::nd(c, "blk", 32, blk, 1, 1e6));
  if (blk != std::floor(blk)) return c.fail("`blk` must be a whole number");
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
  return true;
}

bool thrbin(Ctx &c, Val &out) {
  int h = 0, w = 0;
  std::vector<double> I;
  CK(img(c, "x", h, w, I));
  for (double e : I) {
    if (!(e >= 0 && e <= 1)) return c.fail("`x` must have values in [0, 1]");
  }
  std::string m = "li";
  if (c.has("mthd")) CK(sg::str1(c, "mthd", m));
  if (m != "li" && m != "otsu") return c.fail("`mthd` must be one of \"li\", \"otsu\"");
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
    return c.fail("`%s` must be a binary image: a logical or 0/1 matrix", nm);
  }
  h = static_cast<int>(o.a.size());
  w = static_cast<int>(o.a[0].a.size());
  b.assign(static_cast<std::size_t>(h) * w, 0);
  for (int r = 0; r < h; ++r) {
    const Val &row = o.a[r];
    if (row.t != Val::ARR || static_cast<int>(row.a.size()) != w || w < 1) {
      return c.fail("`%s` must be a binary image: a logical or 0/1 matrix", nm);
    }
    for (int k = 0; k < w; ++k) {
      const Val &e = row.a[k];
      int v = -1;
      if (e.t == Val::BOOL) v = e.b;
      if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) v = static_cast<int>(e.n);
      if (v < 0) return c.fail("`%s` must be a binary image: a logical or 0/1 matrix", nm);
      b[r + static_cast<std::size_t>(h) * k] = v;
    }
  }
  return true;
}

// The regions of a binary image as cclab() in R returns them (1-based).
inline Val regs(const std::vector<int> &lab, int h, int w, int K) {
  std::vector<double> st(static_cast<std::size_t>(K) * 9);
  clab_ccstat(lab.data(), h, w, K, st.data());
  Val f = vobj();
  static const char *const nm[] = {"area", "row", "col", "rmin", "rmax", "cmin", "cmax", "hull", "solid"};
  std::vector<double> id(K);
  for (int i = 0; i < K; ++i) id[i] = i + 1;
  put(f, "id", vnums(id));
  for (int j = 0; j < 9; ++j) {
    std::vector<double> v(st.begin() + static_cast<long long>(K) * j, st.begin() + static_cast<long long>(K) * (j + 1));
    if (j >= 1 && j <= 6) {
      for (double &e : v) e += 1;
    }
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
  if (cn != 4 && cn != 8) return c.fail("`conn` must be 4 or 8");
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
  if (K < 1) return c.fail("the image has no white region");
  double hc = NAN;
  if (c.has("h")) {
    CK(sg::nd(c, "h", 0, hc));
    if (!(hc > 0)) return c.fail("`h` must be positive");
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
  put(out, "mst", vmat(ms, K - 1, 3));
  put(out, "h", vnum(hc));
  put(out, "clus", regs(l2, h, w, nc));
  return true;
}

}  // namespace sh
