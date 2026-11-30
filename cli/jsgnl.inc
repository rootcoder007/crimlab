// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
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
  if (o.t != Val::STR) return c.fail("`%s` must be one path", nm);
  s = o.s;
  return true;
}

// The bytes of a file on this machine.
inline bool slurp(Ctx &c, const std::string &p, std::vector<unsigned char> &b) {
  std::FILE *h = std::fopen(p.c_str(), "rb");
  if (!h) return c.fail("`file` (%s) does not exist", p.c_str());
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
  if (v < lo || v > hi || (open && v == lo)) return c.fail("`%s` is out of range", nm);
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

}  // namespace sg
