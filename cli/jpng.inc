// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plotpng() for clab_jrun(): the plot plotsvg() draws, as a PNG image. The
// SVG document of plotsvg() (same arguments, same picture) is drawn by
// rast::svgpng (src/svgr.cpp) at `scale` pixels per SVG pixel (2 by
// default), with `dpi` in its pHYs chunk (96 scale by default, so that
// the image has the nominal size of the SVG). Without `file` the image
// comes back as base64 text (RFC 4648) in `png`; with `file` it is written
// there and `png` is the path. Beside it: `width` and `height` in pixels,
// `dpi`, `bytes` (the length of the file), `sha256` (its digest, hex) and
// `data` (the rows drawn, as plotsvg() returns them). rast.h is included
// by jrun.cpp, outside its unnamed namespace.

namespace pn {

inline std::string b64(const std::vector<unsigned char> &d) {
  static const char a[] =
      "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::string o;
  o.reserve((d.size() + 2) / 3 * 4);
  for (std::size_t i = 0; i < d.size(); i += 3) {
    const std::uint32_t v = static_cast<std::uint32_t>(d[i]) << 16 |
                            (i + 1 < d.size() ? d[i + 1] << 8 : 0) |
                            (i + 2 < d.size() ? d[i + 2] : 0);
    o += a[v >> 18 & 63];
    o += a[v >> 12 & 63];
    o += i + 1 < d.size() ? a[v >> 6 & 63] : '=';
    o += i + 2 < d.size() ? a[v & 63] : '=';
  }
  return o;
}

inline bool opt(Ctx &c, const char *k, double lo, double hi, double &v) {
  const Val &o = c[k];
  if (o.t == Val::NUL) return true;
  if (!plt::num1(o, lo, hi, false)) {
    return c.fail("`%s` must be one number from %g to %g.", k, lo, hi);
  }
  v = ax::nums(o)[0];
  return true;
}

// The PNG of SVG text s into out (base64 or the file f) with its size,
// dpi, bytes and sha256; big is the refusal when it cannot be drawn.
inline bool emit(Ctx &c, const std::string &s, double sc, double dpi,
                 const std::string &f, const char *big, Val &out) {
  std::vector<unsigned char> png;
  int wh[2] = {0, 0};
  const int r = rast::svgpng(s.data(), s.size(), sc, dpi, png, wh);
  if (r == CLAB_EDOM) {
    return c.fail("%s", big);
  }
  CK(kchk(c, r));
  if (dpi <= 0) dpi = 96 * sc;
  out = vobj();
  if (f.empty()) {
    put(out, "png", vstr(b64(png)));
  } else {
    std::FILE *h = wfopen(f.c_str());
    if (h == nullptr) return c.fail("cannot open file '%s'.", f.c_str());
    const bool ok = std::fwrite(png.data(), 1, png.size(), h) == png.size();
    if (std::fclose(h) != 0 || !ok)
      return c.fail("cannot write file '%s'.", f.c_str());
    put(out, "png", vstr(f));
  }
  unsigned char dg[32];
  clab_sha256(png.data(), png.size(), dg);
  std::string hx;
  for (unsigned char b : dg) {
    hx += "0123456789abcdef"[b >> 4];
    hx += "0123456789abcdef"[b & 15];
  }
  put(out, "width", vnum(wh[0]));
  put(out, "height", vnum(wh[1]));
  put(out, "dpi", vnum(dpi));
  put(out, "bytes", vnum(static_cast<double>(png.size())));
  put(out, "sha256", vstr(hx));
  return true;
}

}  // namespace pn

bool plotpng(Ctx &c, Val &out) {
  double sc = 2, dpi = 0;
  std::string f;
  CK(pn::opt(c, "scale", 0.25, 16, sc));
  CK(pn::opt(c, "dpi", 1, 100000, dpi));
  CK(yh::y1file(c, f));
  Val sv;
  CK(plotsvg(c, sv));
  CK(pn::emit(c, sv::get(sv, "svg").s, sc, dpi, f,
                     "the image would be larger than 2^25 pixels: lower "
                     "`scale`, `width` or `height`.",
                     out));
  put(out, "data", sv::get(sv, "data"));
  return true;
}

// svgpng(): SVG text (any document of the subset src/svgr.cpp reads: the
// plots of plotsvg(), the line charts of clab_svgln) as PNG, the result
// as plotpng() gives it, without `data`.
bool svgpng(Ctx &c, Val &out) {
  double sc = 2, dpi = 0;
  std::string f;
  const Val &v = c["svg"];
  if (v.t != Val::STR || v.s.find('<') == std::string::npos)
    return c.fail("`svg` must be the text of an SVG document.");
  CK(pn::opt(c, "scale", 0.25, 16, sc));
  CK(pn::opt(c, "dpi", 1, 100000, dpi));
  CK(yh::y1file(c, f));
  return pn::emit(c, v.s, sc, dpi, f,
                  "`svg` has no <svg> root of positive size, or the image "
                  "would be larger than 2^25 pixels: lower `scale`.",
                  out);
}
