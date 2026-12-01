// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab: rast::svgpng, an SVG document drawn on the raster canvas
// and written as PNG. It reads the subset of SVG 1.1 that plotsvg() writes
// (cli/jsvg.inc) and a little more, and nothing else:
//   <svg> width, height (user units or px; % or absent: the viewBox) and
//     viewBox; the device maps the viewBox onto width x height pixels
//     times `scale`;
//   <g>, <a> and nested <svg> (as groups); <clipPath id> with <rect>
//     children (the bounding box of each, in device pixels), applied by
//     clip-path="url(#id)";
//   <rect> (x, y, width, height; % of the viewBox), <circle>, <ellipse>,
//     <line>, <polyline>, <polygon>, <path> with the commands M L H V Z
//     (and m l h v z; another command ends the path where it stands);
//   <text> (with <tspan> content run together) at x, y with
//     text-anchor start | middle | end, font-size, font-weight (bold or
//     >= 600 drawn bold), in the stroke font of sfont.cpp;
//   the presentation attributes, also inside style="...": fill,
//     fill-opacity, fill-rule, stroke, stroke-opacity, stroke-width,
//     stroke-dasharray, stroke-dashoffset, stroke-linecap,
//     stroke-linejoin, stroke-miterlimit, opacity (multiplied down the
//     tree, not composited as a group), transform (matrix, translate,
//     scale, rotate, nested);
//   colours #rgb, #rrggbb, none, black, white, and the named grey/gray;
//     another paint (a gradient url(), a name not listed) is black.
//   <style> sheets (as clab_svgln writes them): rules whose selectors are
//     "*", an element name or ".class" (lists of them split by commas),
//     applied to the elements after the sheet in the order of CSS
//     specificity (attributes, then "*", names, classes, then style="");
//     the declarations are the presentation attributes above (others,
//     such as font-family, are passed over; !important is read as a
//     plain declaration; opacity multiplies, so a rule repeating an
//     opacity attribute applies it twice). Any other selector (ids,
//     descendants, pseudo-classes) and every @-rule with its block
//     (@media for a dark scheme among them: the light scheme is drawn)
//     are left out. Bounds: 256 rules, 512 declarations;
// <defs>, <title>, <desc>, <metadata> and every other element are not
// drawn, nor what they hold.
// Entities &amp; &lt; &gt; &quot; &apos; and &#n; / &#xn; are decoded.
// Each element is filled and then stroked; text is filled through its
// centre lines stroked at tpen(). Bounds: 256 nested elements, 2^22
// points; beyond them elements are left out. The document is untrusted:
// every read is bounds-checked.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "rast.h"

namespace rast {

namespace {

struct St {
  double m[6] = {1, 0, 0, 1, 0, 0};  // user to device
  std::uint32_t fill = 0, strk = 0;
  bool fnone = false, snone = true, eo = false, bold = false;
  double fop = 1, sop = 1, op = 1, sw = 1, miter = 4, doff = 0, fs = 16;
  int cap = 0, join = 0, anc = 0;
  std::vector<double> dash;
  double cl[4] = {-1e9, -1e9, 1e9, 1e9};  // the clip, device pixels
  bool skip = false, inclip = false;
  std::string cid;  // the clipPath being read
};

bool isws(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }

// A number at p (SVG syntax: sign, digits, point, exponent), p moved past
// it and the blanks and one comma after it; false when there is none. Read
// by integer arithmetic, so the locale's decimal point does not matter.
bool num(const char *&p, const char *e, double &v) {
  const char *q = p;
  while (q < e && isws(*q)) ++q;
  double s = 1, x = 0;
  if (q < e && (*q == '-' || *q == '+')) s = *q++ == '-' ? -1 : 1;
  int nd = 0, ex = 0;
  for (; q < e && *q >= '0' && *q <= '9'; ++q, ++nd) x = x * 10 + (*q - '0');
  if (q < e && *q == '.') {
    for (++q; q < e && *q >= '0' && *q <= '9'; ++q, ++nd) {
      x = x * 10 + (*q - '0');
      --ex;
    }
  }
  if (nd == 0) return false;
  if (q < e && (*q == 'e' || *q == 'E')) {
    const char *r = q + 1;
    int es = 1, ev = 0;
    if (r < e && (*r == '-' || *r == '+')) es = *r++ == '-' ? -1 : 1;
    if (r < e && *r >= '0' && *r <= '9') {
      for (; r < e && *r >= '0' && *r <= '9'; ++r)
        ev = std::min(ev * 10 + (*r - '0'), 9999);
      ex += es * ev;
      q = r;
    }
  }
  v = s * x * std::pow(10.0, ex);
  if (!std::isfinite(v)) v = 0;
  while (q < e && isws(*q)) ++q;
  if (q < e && *q == ',') ++q;
  p = q;
  return true;
}

double num1(const std::string &s, double def) {
  const char *p = s.c_str();
  double v;
  return num(p, p + s.size(), v) ? v : def;
}

// A length: a number, px, or % of ref.
double len(const std::string &s, double ref, double def) {
  const char *p = s.c_str();
  double v;
  if (!num(p, p + s.size(), v)) return def;
  return *p == '%' ? v / 100 * ref : v;
}

int hexd(char c) {
  return c >= '0' && c <= '9'   ? c - '0'
         : c >= 'a' && c <= 'f' ? c - 'a' + 10
         : c >= 'A' && c <= 'F' ? c - 'A' + 10
                                : -1;
}

// A paint: false for none.
bool paint(const std::string &s0, std::uint32_t &c) {
  std::string s;
  for (char ch : s0) {
    if (!isws(ch)) s += ch;
  }
  if (s == "none" || s == "transparent") return false;
  c = 0;
  if (s == "white") c = 0xFFFFFF;
  if (s == "grey" || s == "gray") c = 0x808080;
  if (s.size() == 7 && s[0] == '#') {
    for (int i = 1; i < 7 && hexd(s[i]) >= 0; ++i) c = c << 4 | hexd(s[i]);
  } else if (s.size() == 4 && s[0] == '#') {
    for (int i = 1; i < 4 && hexd(s[i]) >= 0; ++i) c = c << 8 | hexd(s[i]) * 17;
  }
  return true;
}

// m = m * t (t applied first).
void mul(double *m, const double *t) {
  const double r[6] = {
      m[0] * t[0] + m[2] * t[1],        m[1] * t[0] + m[3] * t[1],
      m[0] * t[2] + m[2] * t[3],        m[1] * t[2] + m[3] * t[3],
      m[0] * t[4] + m[2] * t[5] + m[4], m[1] * t[4] + m[3] * t[5] + m[5]};
  std::memcpy(m, r, sizeof r);
}

void xform(const std::string &s, double *m) {
  const char *p = s.c_str(), *e = p + s.size();
  while (p < e) {
    while (p < e && (isws(*p) || *p == ',')) ++p;
    const char *n = p;
    while (p < e && *p >= 'a' && *p <= 'z') ++p;
    const std::string f(n, p);
    while (p < e && isws(*p)) ++p;
    if (f.empty() || p >= e || *p != '(') return;
    ++p;
    double a[6];
    int k = 0;
    while (k < 6 && num(p, e, a[k])) ++k;
    if (p >= e || *p != ')') return;
    ++p;
    double t[6] = {1, 0, 0, 1, 0, 0};
    if (f == "matrix" && k == 6) {
      std::memcpy(t, a, sizeof t);
    } else if (f == "translate" && k >= 1) {
      t[4] = a[0];
      t[5] = k > 1 ? a[1] : 0;
    } else if (f == "scale" && k >= 1) {
      t[0] = a[0];
      t[3] = k > 1 ? a[1] : a[0];
    } else if (f == "rotate" && k >= 1) {
      const double r = a[0] * kPi / 180, c = std::cos(r), sn = std::sin(r);
      const double cx = k == 3 ? a[1] : 0, cy = k == 3 ? a[2] : 0;
      const double t1[6] = {1, 0, 0, 1, cx, cy}, t2[6] = {c, sn, -sn, c, 0, 0};
      const double t3[6] = {1, 0, 0, 1, -cx, -cy};
      mul(m, t1);
      mul(m, t2);
      std::memcpy(t, t3, sizeof t);
    } else {
      return;  // a function not read, or the wrong count: the rest too
    }
    mul(m, t);
  }
}

// The scale of lengths under m: the square root of |det m|.
double msc(const double *m) {
  return std::sqrt(std::fabs(m[0] * m[3] - m[1] * m[2]));
}

void dasharr(const std::string &s, std::vector<double> &d) {
  d.clear();
  const char *p = s.c_str(), *e = p + s.size();
  double v;
  while (d.size() < 64 && num(p, e, v)) {
    if (v < 0) {  // an error in SVG: the dashes are off
      d.clear();
      return;
    }
    d.push_back(v);
  }
}

using Clips = std::map<std::string, std::vector<double>>;

double clamp01(double v) { return v < 0 ? 0 : v > 1 ? 1 : v; }

// One presentation attribute k = v into the state.
void pres(St &s, const std::string &k, const std::string &v, const Clips &cs) {
  if (k == "fill")
    s.fnone = !paint(v, s.fill);
  else if (k == "stroke")
    s.snone = !paint(v, s.strk);
  else if (k == "fill-opacity")
    s.fop = clamp01(num1(v, 1));
  else if (k == "stroke-opacity")
    s.sop = clamp01(num1(v, 1));
  else if (k == "opacity")
    s.op *= clamp01(num1(v, 1));
  else if (k == "fill-rule")
    s.eo = v == "evenodd";
  else if (k == "stroke-width")
    s.sw = std::max(0.0, num1(v, 1));
  else if (k == "stroke-dasharray")
    dasharr(v, s.dash);
  else if (k == "stroke-dashoffset")
    s.doff = num1(v, 0);
  else if (k == "stroke-linecap")
    s.cap = v == "round" ? 1 : v == "square" ? 2 : 0;
  else if (k == "stroke-linejoin")
    s.join = v == "round" ? 1 : v == "bevel" ? 2 : 0;
  else if (k == "stroke-miterlimit")
    s.miter = std::max(1.0, num1(v, 4));
  else if (k == "font-size")
    s.fs = std::max(0.0, num1(v, s.fs));
  else if (k == "font-weight")
    s.bold = v == "bold" || v == "bolder" || num1(v, 400) >= 600;
  else if (k == "text-anchor")
    s.anc = v == "middle" ? 1 : v == "end" ? 2 : 0;
  else if (k == "transform")
    xform(v, s.m);
  else if (k == "clip-path" && v.size() > 6 && v.compare(0, 5, "url(#") == 0) {
    const auto it = cs.find(v.substr(5, v.size() - 6));
    if (it != cs.end()) {
      s.cl[0] = std::max(s.cl[0], it->second[0]);
      s.cl[1] = std::max(s.cl[1], it->second[1]);
      s.cl[2] = std::min(s.cl[2], it->second[2]);
      s.cl[3] = std::min(s.cl[3], it->second[3]);
    }
  }
}

std::string trim(const std::string &s) {
  std::size_t a = 0, b = s.size();
  while (a < b && isws(s[a])) ++a;
  while (b > a && isws(s[b - 1])) --b;
  return s.substr(a, b - a);
}

// style="k: v; ...".
void style(St &s, const std::string &v, const Clips &cs) {
  std::size_t i = 0;
  while (i < v.size()) {
    std::size_t j = v.find(';', i);
    if (j == std::string::npos) j = v.size();
    const std::string d = v.substr(i, j - i);
    const std::size_t c = d.find(':');
    if (c != std::string::npos)
      pres(s, trim(d.substr(0, c)), trim(d.substr(c + 1)), cs);
    i = j + 1;
  }
}

struct Dr {
  Canvas *cv = nullptr;
  double vw = 0, vh = 0;  // the viewBox size
  std::size_t npt = 0;    // points drawn so far
};
constexpr std::size_t kMaxPt = std::size_t(1) << 22;

void clip(Canvas &c, const St &s) {
  c.cx0 = s.cl[0];
  c.cy0 = s.cl[1];
  c.cx1 = s.cl[2];
  c.cy1 = s.cl[3];
}

// The path p in user units filled and stroked under s.
void draw(Dr &d, const St &s, Path p) {
  std::size_t n = 0;
  for (Sub &u : p) {
    n += u.p.size();
    for (Pt &q : u.p) {
      q = {s.m[0] * q.x + s.m[2] * q.y + s.m[4],
           s.m[1] * q.x + s.m[3] * q.y + s.m[5]};
    }
  }
  if (d.cv == nullptr || s.skip || n == 0 || d.npt + n > kMaxPt) return;
  d.npt += n;
  clip(*d.cv, s);
  if (!s.fnone) d.cv->fill(p, s.eo, s.fill, s.fop * s.op);
  if (s.snone || !(s.sw > 0)) return;
  const double k = msc(s.m);
  Pen e;
  e.w = s.sw * k;
  e.cap = s.cap;
  e.join = s.join;
  e.miter = s.miter;
  for (double v : s.dash) e.dash.push_back(v * k);
  e.off = s.doff * k;
  const Path o = stroke(p, e);
  d.cv->fill(o, false, s.strk, s.sop * s.op);
}

Sub ell(double cx, double cy, double rx, double ry, double k) {
  Sub u;
  const double c = 2 * kPi * std::max(rx, ry) * k;
  const int n =
      static_cast<int>(std::min(256.0, std::max(12.0, std::ceil(c / 1.5))));
  for (int i = 0; i < n; ++i) {
    const double t = 2 * kPi * i / n;
    u.p.push_back({cx + rx * std::cos(t), cy + ry * std::sin(t)});
  }
  u.closed = true;
  return u;
}

// The points of a polyline/polygon "x,y x,y ...".
Sub pts(const std::string &v, bool closed) {
  Sub u;
  const char *p = v.c_str(), *e = p + v.size();
  double x, y;
  while (num(p, e, x) && num(p, e, y)) u.p.push_back({x, y});
  u.closed = closed;
  return u;
}

// The path data d: M L H V Z, absolute and relative.
Path pathd(const std::string &v) {
  Path o;
  const char *p = v.c_str(), *e = p + v.size();
  char cmd = 0;
  double cx = 0, cy = 0, sx = 0, sy = 0;
  while (p < e) {
    while (p < e && (isws(*p) || *p == ',')) ++p;
    if (p >= e) break;
    if (std::strchr("MmLlHhVvZz", *p) != nullptr) {
      cmd = *p++;
    } else if (!((*p >= '0' && *p <= '9') || *p == '-' || *p == '+' ||
                 *p == '.') ||
               cmd == 0 || cmd == 'Z' || cmd == 'z') {
      break;  // a command not read: the path ends here
    }
    const bool rel = cmd >= 'a';
    double a, b;
    switch (cmd) {
      case 'Z':
      case 'z':
        if (!o.empty()) o.back().closed = true;
        cx = sx;
        cy = sy;
        break;
      case 'M':
      case 'm':
      case 'L':
      case 'l':
        if (!num(p, e, a) || !num(p, e, b)) return o;
        cx = rel ? cx + a : a;
        cy = rel ? cy + b : b;
        if (cmd == 'M' || cmd == 'm' || o.empty() || o.back().closed) {
          if (cmd == 'L' || cmd == 'l') o.push_back(Sub{{{sx, sy}}, false});
          if (cmd == 'M' || cmd == 'm') {
            o.push_back(Sub());
            sx = cx;
            sy = cy;
          }
        }
        o.back().p.push_back({cx, cy});
        if (cmd == 'M') cmd = 'L';  // more pairs are lines
        if (cmd == 'm') cmd = 'l';
        break;
      default:  // H h V v
        if (!num(p, e, a)) return o;
        if (cmd == 'H' || cmd == 'h')
          cx = cmd == 'h' ? cx + a : a;
        else
          cy = cmd == 'v' ? cy + a : a;
        if (o.empty() || o.back().closed) o.push_back(Sub{{{sx, sy}}, false});
        o.back().p.push_back({cx, cy});
    }
  }
  return o;
}

void utf8(std::string &o, std::uint32_t u) {
  if (u == 0 || u > 0x10FFFF || (u >= 0xD800 && u <= 0xDFFF)) {
    u = 0xFFFD;  // a surrogate is no character
  }
  if (u < 0x80) {
    o += static_cast<char>(u);
  } else if (u < 0x800) {
    o += static_cast<char>(0xC0 | u >> 6);
    o += static_cast<char>(0x80 | (u & 63));
  } else if (u < 0x10000) {
    o += static_cast<char>(0xE0 | u >> 12);
    o += static_cast<char>(0x80 | (u >> 6 & 63));
    o += static_cast<char>(0x80 | (u & 63));
  } else {
    o += static_cast<char>(0xF0 | u >> 18);
    o += static_cast<char>(0x80 | (u >> 12 & 63));
    o += static_cast<char>(0x80 | (u >> 6 & 63));
    o += static_cast<char>(0x80 | (u & 63));
  }
}

// Text and attribute values with their entities decoded.
std::string ents(const char *p, const char *e) {
  std::string o;
  while (p < e) {
    if (*p != '&') {
      o += *p++;
      continue;
    }
    const char *q = p + 1;
    while (q < e && q - p < 12 && *q != ';') ++q;
    if (q >= e || *q != ';') {
      o += *p++;
      continue;
    }
    const std::string n(p + 1, q);
    if (n == "amp")
      o += '&';
    else if (n == "lt")
      o += '<';
    else if (n == "gt")
      o += '>';
    else if (n == "quot")
      o += '"';
    else if (n == "apos")
      o += '\'';
    else if (n.size() > 1 && n[0] == '#') {
      const bool hx = n[1] == 'x' || n[1] == 'X';
      std::uint32_t u = 0;
      for (std::size_t i = hx ? 2 : 1; i < n.size(); ++i) {
        const int d = hexd(n[i]);
        if (d < 0 || (!hx && d > 9)) u = 0xFFFD;
        if (u != 0xFFFD)
          u = std::min<std::uint32_t>(u * (hx ? 16 : 10) + d, 0x110000);
      }
      utf8(o, u);
    } else {
      o.append(p, q + 1);  // not known: kept as written
    }
    p = q + 1;
  }
  return o;
}

// White space collapsed as SVG does without xml:space: runs of blanks
// are one space, none at either end.
std::string squash(const std::string &s) {
  std::string o;
  for (char c : s) {
    if (isws(c)) {
      if (!o.empty() && o.back() != ' ') o += ' ';
    } else {
      o += c;
    }
  }
  if (!o.empty() && o.back() == ' ') o.pop_back();
  return o;
}

struct Tag {
  std::string nm;
  std::vector<std::pair<std::string, std::string>> at;
  bool close = false;  // </nm>
  bool self = false;   // <nm ... />
  std::string get(const char *k) const {
    for (const auto &a : at) {
      if (a.first == k) return a.second;
    }
    return std::string();
  }
};

bool namech(char c) {
  return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
         (c >= '0' && c <= '9') || c == '-' || c == '_' || c == ':' || c == '.';
}

// A rule of a <style> sheet: selector kind (0 "*", 1 an element name,
// 2 a class) and name, and its declarations.
using Decl = std::vector<std::pair<std::string, std::string>>;
struct Rule {
  int k;
  std::string nm;
  Decl kv;
};
// Bounds of a document's sheets: rules, and declarations over all rules
// (each element is matched against every rule).
constexpr std::size_t kMaxRule = 256, kMaxDecl = 512;

// The declarations "k: v; ..." of d.
Decl decls(const std::string &d) {
  Decl o;
  for (std::size_t i = 0; i < d.size();) {
    std::size_t j = d.find(';', i);
    if (j == std::string::npos) j = d.size();
    std::size_t c = i;
    while (c < j && d[c] != ':') ++c;
    if (c < j) o.emplace_back(trim(d.substr(i, c - i)),
                              trim(d.substr(c + 1, j - c - 1)));
    i = j + 1;
  }
  return o;
}

// The '}' that closes the {...} block opening at or after i, or npos.
std::size_t block(const std::string &c, std::size_t i) {
  int dep = 0;
  for (i = c.find('{', i); i < c.size(); ++i) {
    if (c[i] == '{') ++dep;
    if (c[i] == '}' && --dep == 0) return i;
  }
  return std::string::npos;
}

// A name of a CSS selector: letters, digits, - and _, not a digit first.
bool cssnm(const std::string &s) {
  bool ok = !s.empty() && !(s[0] >= '0' && s[0] <= '9');
  for (char ch : s) {
    ok = ok && ((ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') ||
                (ch >= '0' && ch <= '9') || ch == '-' || ch == '_');
  }
  return ok;
}

// The rules of the CSS text c into rs. Read: comments, selector lists of
// "*", element names and ".class"; any other selector, and @-rules
// (@media for a dark scheme among them) with their blocks, are left out.
void sheet(const std::string &c0, std::vector<Rule> &rs, std::size_t &nd) {
  std::string c;  // without comments and "!important" (a plain rule here)
  for (std::size_t a = 0; a < c0.size();) {
    if (c0.compare(a, 2, "/*") == 0) {
      const std::size_t b = c0.find("*/", a + 2);
      a = b == std::string::npos ? c0.size() : b + 2;
    } else if (c0.compare(a, 10, "!important") == 0) {
      a += 10;
    } else {
      c += c0[a++];
    }
  }
  std::size_t i = 0;
  while (i < c.size() && rs.size() < kMaxRule) {
    while (i < c.size() && isws(c[i])) ++i;
    if (i >= c.size()) break;
    // an @-rule ends at its ';' or with its block
    std::size_t o = i;
    while (o < c.size() && c[o] != '{' && !(c[i] == '@' && c[o] == ';')) ++o;
    if (o >= c.size()) break;
    if (c[o] == ';') {
      i = o + 1;
      continue;
    }
    const std::size_t z = block(c, o);
    const std::size_t end = z == std::string::npos ? c.size() : z;
    if (c[i] == '@') {
      i = end + 1;
      continue;
    }
    const Decl d = decls(c.substr(o + 1, end - o - 1));
    for (std::size_t p = i; p < o && rs.size() < kMaxRule;) {
      std::size_t q = p;
      while (q < o && c[q] != ',') ++q;
      std::string s = trim(c.substr(p, q - p));
      const int k = s == "*" ? 0 : !s.empty() && s[0] == '.' ? 2 : 1;
      if (k == 2) s.erase(0, 1);
      if ((k == 0 || cssnm(s)) && nd + d.size() <= kMaxDecl) {
        rs.push_back({k, s, d});
        nd += d.size();
      }
      p = q + 1;
    }
    i = end + 1;
  }
}

// Whether the class list v names cl.
bool hascl(const std::string &v, const std::string &cl) {
  for (std::size_t i = 0; i < v.size();) {
    while (i < v.size() && isws(v[i])) ++i;
    std::size_t j = i;
    while (j < v.size() && !isws(v[j])) ++j;
    if (j > i && v.compare(i, j - i, cl) == 0 && j - i == cl.size())
      return true;
    i = j;
  }
  return false;
}

// The tag from p (at '<') to its '>', p moved past it; false when the
// document ends first.
bool tag(const char *&p, const char *e, Tag &t) {
  t = Tag();
  const char *q = p + 1;
  if (q < e && *q == '/') {
    t.close = true;
    ++q;
  }
  const char *n = q;
  while (q < e && namech(*q)) ++q;
  t.nm.assign(n, q);
  while (q < e && *q != '>') {
    if (*q == '/') {
      t.self = true;
      ++q;
      continue;
    }
    if (!namech(*q)) {
      ++q;
      continue;
    }
    const char *k = q;
    while (q < e && namech(*q)) ++q;
    std::string key(k, q);
    while (q < e && isws(*q)) ++q;
    if (q >= e || *q != '=') continue;  // an attribute without a value
    ++q;
    while (q < e && isws(*q)) ++q;
    if (q >= e || (*q != '"' && *q != '\'')) continue;
    const char quo = *q++;
    const char *v = q;
    while (q < e && *q != quo) ++q;
    if (q >= e) return false;
    t.at.emplace_back(key, ents(v, q));
    t.self = false;
    ++q;
  }
  if (q >= e) return false;
  p = q + 1;
  return true;
}

// Past the text s (from p), or to the end.
const char *past(const char *p, const char *e, const char *s) {
  const std::size_t k = std::strlen(s);
  for (; static_cast<std::size_t>(e - p) >= k; ++p) {
    if (std::memcmp(p, s, k) == 0) return p + k;
  }
  return e;
}

// The text of <text> drawn under s at (x, y).
void text(Dr &d, const St &s, double x, double y, const std::string &raw) {
  const std::string t = squash(raw);
  if (t.empty() || s.fnone || s.skip || d.cv == nullptr || !(s.fs > 0)) return;
  const double sh = s.anc * tadv(t, s.fs, s.bold) / 2;
  double m[6];
  std::memcpy(m, s.m, sizeof m);
  const double tr[6] = {1, 0, 0, 1, x - sh, y};
  mul(m, tr);
  Path c;
  tpath(t, s.fs, s.bold, m, c);
  std::size_t n = 0;
  for (const Sub &u : c) n += u.p.size();
  if (d.npt + n > kMaxPt) return;
  d.npt += n;
  Pen e;
  e.w = tpen(s.fs, s.bold) * msc(m);
  e.cap = 1;
  e.join = 1;
  clip(*d.cv, s);
  d.cv->fill(stroke(c, e), false, s.fill, s.fop * s.op);
}

// A shape element drawn.
void shape(Dr &d, const St &s, const Tag &t) {
  const std::string &n = t.nm;
  auto L = [&](const char *k, double ref) { return len(t.get(k), ref, 0); };
  const double dg = std::hypot(d.vw, d.vh) / std::sqrt(2.0);
  Path p;
  if (n == "rect") {
    const double x = L("x", d.vw), y = L("y", d.vh);
    const double w = L("width", d.vw), h = L("height", d.vh);
    if (!(w > 0 && h > 0)) return;
    p.push_back(Sub{{{x, y}, {x + w, y}, {x + w, y + h}, {x, y + h}}, true});
  } else if (n == "circle" || n == "ellipse") {
    const double rx = n == "circle" ? L("r", dg) : L("rx", d.vw);
    const double ry = n == "circle" ? rx : L("ry", d.vh);
    if (!(rx > 0 && ry > 0)) return;
    p.push_back(ell(L("cx", d.vw), L("cy", d.vh), rx, ry, msc(s.m)));
  } else if (n == "line") {
    p.push_back(
        Sub{{{L("x1", d.vw), L("y1", d.vh)}, {L("x2", d.vw), L("y2", d.vh)}},
            false});
  } else if (n == "polyline" || n == "polygon") {
    p.push_back(pts(t.get("points"), n == "polygon"));
  } else {
    p = pathd(t.get("d"));
  }
  St u = s;
  if (n == "line") u.fnone = true;  // no area to fill
  draw(d, u, std::move(p));
}

bool isshape(const std::string &n) {
  return n == "rect" || n == "circle" || n == "ellipse" || n == "line" ||
         n == "polyline" || n == "polygon" || n == "path";
}

}  // namespace

int svgpng(const char *s, std::size_t n, double scale, double dpi,
           std::vector<unsigned char> &out, int *wh) CLAB_TRY {
  if (!(scale > 0 && scale <= 64) || !(dpi >= 0 && dpi <= 1e6))
    return CLAB_EARG;
  const char *p = s, *e = s + n;
  std::vector<St> stk(1);
  std::vector<std::string> nms(1);
  std::vector<Canvas> cv;  // the canvas, once the root is read
  Clips cs;
  Dr d;
  int deep = 0;  // elements open beyond the depth bound
  bool intext = false;
  St ts;
  double tx = 0, ty = 0;
  std::string txt;
  std::vector<Rule> rs;  // the <style> rules read so far
  std::size_t nd = 0;
  while (p < e) {
    if (*p != '<') {
      const char *q = p;
      while (q < e && *q != '<') ++q;
      if (intext) txt += ents(p, q);
      p = q;
      continue;
    }
    if (e - p >= 4 && std::memcmp(p, "<!--", 4) == 0) {
      p = past(p + 4, e, "-->");
      continue;
    }
    if (e - p >= 9 && std::memcmp(p, "<![CDATA[", 9) == 0) {
      const char *q = past(p + 9, e, "]]>");
      if (intext) txt.append(p + 9, q - (q == e ? 0 : 3));
      p = q;
      continue;
    }
    if (e - p >= 2 && (p[1] == '?' || p[1] == '!')) {
      p = past(p + 2, e, p[1] == '?' ? "?>" : ">");
      continue;
    }
    Tag t;
    if (!tag(p, e, t)) break;
    if (t.close) {
      if (deep > 0) {
        --deep;
        continue;
      }
      if (t.nm == "text" && intext) {
        text(d, ts, tx, ty, txt);
        intext = false;
      }
      std::size_t k = nms.size();
      while (k > 1 && nms[k - 1] != t.nm) --k;
      if (k > 1) {
        stk.resize(k - 1);
        nms.resize(k - 1);
      }
      continue;
    }
    if (stk.size() > 256 || deep > 0) {
      if (!t.self) ++deep;
      continue;
    }
    if (t.nm == "style") {
      if (!t.self) {  // its text, to "</style" and that tag's '>'
        const char *q = past(p, e, "</style");
        std::string c;  // CDATA marks taken out
        for (const char *r = p, *z = q == e ? e : q - 7; r < z;) {
          if (z - r >= 9 && std::memcmp(r, "<![CDATA[", 9) == 0)
            r += 9;
          else if (z - r >= 3 && std::memcmp(r, "]]>", 3) == 0)
            r += 3;
          else
            c += *r++;
        }
        sheet(ents(c.data(), c.data() + c.size()), rs, nd);
        p = q == e ? e : past(q, e, ">");
      }
      continue;
    }
    St st = stk.back();
    const std::string &nm = t.nm;
    if (nm == "svg" && cv.empty()) {
      double vb[4] = {0, 0, 0, 0};
      const std::string v = t.get("viewBox");
      const char *q = v.c_str();
      int k = 0;
      while (k < 4 && num(q, q + v.size(), vb[k])) ++k;
      const double w0 = len(t.get("width"), -1, -1),
                   h0 = len(t.get("height"), -1, -1);
      const double w = w0 > 0 ? w0 : vb[2], h = h0 > 0 ? h0 : vb[3];
      d.vw = k == 4 && vb[2] > 0 ? vb[2] : w;
      d.vh = k == 4 && vb[3] > 0 ? vb[3] : h;
      if (!(w > 0 && h > 0 && d.vw > 0 && d.vh > 0)) return CLAB_EDOM;
      const double W = std::round(w * scale), H = std::round(h * scale);
      if (!(W >= 1 && H >= 1 && W * H <= 33554432.0)) return CLAB_EDOM;
      cv.emplace_back(static_cast<int>(W), static_cast<int>(H));
      d.cv = &cv[0];
      // preserveAspectRatio xMidYMid meet, the default
      const double f = std::min(W / d.vw, H / d.vh);
      const double m[6] = {f,
                           0,
                           0,
                           f,
                           (W - d.vw * f) / 2 - vb[0] * f,
                           (H - d.vh * f) / 2 - vb[1] * f};
      std::memcpy(st.m, m, sizeof m);
    } else if (cv.empty()) {
      st.skip = true;  // nothing is drawn before the root
    }
    for (const auto &a : t.at) {
      if (a.first != "style") pres(st, a.first, a.second, cs);
    }
    // the sheet's rules: "*", then element names, then classes; then
    // style="", each over the one before
    const std::string cl = t.get("class");
    for (int k = 0; k < 3; ++k) {
      for (const Rule &r : rs) {
        const bool on = k == 0 || (k == 1 ? r.nm == nm : hascl(cl, r.nm));
        if (r.k != k || !on) continue;
        for (const auto &kv : r.kv) pres(st, kv.first, kv.second, cs);
      }
    }
    style(st, t.get("style"), cs);
    if (st.inclip && nm == "rect") {
      const double x = len(t.get("x"), d.vw, 0), y = len(t.get("y"), d.vh, 0);
      const double w = len(t.get("width"), d.vw, 0),
                   h = len(t.get("height"), d.vh, 0);
      double b[4] = {1e9, 1e9, -1e9, -1e9};
      for (int c = 0; c < 4; ++c) {
        const double u = x + (c & 1 ? w : 0), v = y + (c & 2 ? h : 0);
        const double X = st.m[0] * u + st.m[2] * v + st.m[4];
        const double Y = st.m[1] * u + st.m[3] * v + st.m[5];
        b[0] = std::min(b[0], X);
        b[1] = std::min(b[1], Y);
        b[2] = std::max(b[2], X);
        b[3] = std::max(b[3], Y);
      }
      std::vector<double> &r = cs[st.cid];
      if (r.empty()) r.assign(b, b + 4);
      r[0] = std::min(r[0], b[0]);
      r[1] = std::min(r[1], b[1]);
      r[2] = std::max(r[2], b[2]);
      r[3] = std::max(r[3], b[3]);
    }
    if (nm == "clipPath") {
      st.inclip = true;
      st.skip = true;
      st.cid = t.get("id");
    } else if (nm == "text") {
      intext = true;
      txt.clear();
      ts = st;
      tx = len(t.get("x"), d.vw, 0);
      ty = len(t.get("y"), d.vh, 0);
    } else if (isshape(nm)) {
      shape(d, st, t);
    } else if (!(nm == "svg" || nm == "g" || nm == "a" || nm == "tspan")) {
      st.skip = true;  // not drawn, nor what it holds
    }
    if (!t.self) {
      stk.push_back(st);
      nms.push_back(nm);
    }
  }
  if (cv.empty()) return CLAB_EDOM;
  wh[0] = cv[0].w;
  wh[1] = cv[0].h;
  pngw(cv[0].px.data(), cv[0].w, cv[0].h, dpi > 0 ? dpi : 96 * scale, out);
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

}  // namespace rast
