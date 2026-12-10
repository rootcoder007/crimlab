// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// crimlab: the functions of the package from the command line. The
// arguments come as a JSON object or a CSV table (a file, or standard
// input) and as --name value options; the result is printed as a table,
// or with -j as JSON. Everything else is clab_jrun() (jrun.cpp).
#include <algorithm>
#include <cmath>
#ifndef __wasi__
#include <csignal>
#endif
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#include "fdoc.h"
#include "jrun.h"
#include "json.h"

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

// --update (below): not in the WebAssembly build, which has no network.
#if !defined(CLAB_CMAIN) && !defined(__wasi__) && !defined(__EMSCRIPTEN__)
#define CLAB_UPD 1
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <winhttp.h>
#ifdef _MSC_VER
#pragma comment(lib, "winhttp")
#endif
#elif !defined(CLAB_NODL)
#include <dlfcn.h>
#endif
#ifdef _WIN32
#include <process.h>
#else
#include <climits>
#include <cstdint>
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#endif
#include "jweb.h"
#endif

#ifndef CLAB_VER
#include "ver.h"
#define CLAB_VER CLAB_VERSION
#endif

using clabj::Val;

// The WebAssembly build (bindings/npm) exports the program as clab_cmain.
#ifdef CLAB_CMAIN
extern "C" int clab_cmain(int argc, char **argv);
#define main clab_cmain
#endif

namespace {

const char *const usage =
    "usage: crimlab FN [-j] [-f FILE] [-r FILE ...] [--ARG VALUE ...]\n"
    "       crimlab -l | -h | -V | --update | update [--insecure] | help FN\n"
    "\n"
    "Runs the crimlab function FN (the name of the R function, such as\n"
    "orrisk) and prints its result as a table, or as JSON with -j.\n"
    "\n"
    "Its arguments come from FILE (- for standard input), a JSON object of\n"
    "named arguments or a CSV table whose columns are arguments, and from\n"
    "--ARG VALUE options, which win. Without -f, the arguments the options\n"
    "leave out are read from standard input. A VALUE\n"
    "is JSON when it starts with [ { or \", a list when it holds a comma\n"
    "(1,2,3), else one number, true, false, NA or text. A CSV column named\n"
    "group names the rows: the other columns become per-group values.\n"
    "--preset-file FILE is --pfile FILE: a file of named settings of srfac,\n"
    "ptstaf, erlstf and rotcov (crimlab opspre lists the settings known).\n"
    "\n"
    "  -r  a saved answer for a network client (ckanres, odtab, fbiget, ...):\n"
    "      each -r FILE answers its next request, in order, instead of the\n"
    "      network; -V says whether this build can fetch over https\n"
    "  -l  the functions and their arguments ([optional])\n"
    "  -h  this help\n"
    "  -V  the version\n"
    "  help FN  what FN computes: its arguments, result, formulas and\n"
    "           references (crimlab-fn(7) holds them all)\n"
    "  --update  ask whether a newer release exists\n"
    "  update    install the newest release in place of this one (or say\n"
    "            which package manager owns this copy); --insecure skips\n"
    "            the check of who signed it, with a warning, never as root\n"
    "\n"
    "example: crimlab orrisk --or 2 --rate 0.1 --share 0.3\n"
    "         echo '{\"done\": [30, 45, 60], \"open\": [100, 150]}' | crimlab losbnd\n";

void put(Val &o, const std::string &k, Val v) {
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == k) {
      o.a[i] = std::move(v);
      return;
    }
  }
  o.k.push_back(k);
  o.a.push_back(std::move(v));
}

std::string fmt(const Val &v) {
  switch (v.t) {
    case Val::NUL: return "NA";
    case Val::BOOL: return v.b ? "TRUE" : "FALSE";
    case Val::STR: return v.s;
    case Val::NUM: {
      char b[32];
      std::snprintf(b, sizeof b, "%.7g", v.n);
      return b;
    }
    default: return "";
  }
}

// One CSV cell or option value: a number, a bool, NA (empty or "NA"),
// else text.
Val cell(const std::string &s) {
  Val v;
  if (s.empty() || s == "NA") return v;
  if (s == "true" || s == "TRUE" || s == "false" || s == "FALSE") {
    v.t = Val::BOOL;
    v.b = s[0] == 't' || s[0] == 'T';
    return v;
  }
  const char c = s[0];
  if ((c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.') {
    char *e = nullptr;
    const double d = std::strtod(s.c_str(), &e);
    if (*e == '\0' && std::isfinite(d)) {
      v.t = Val::NUM;
      v.n = d;
      return v;
    }
  }
  v.t = Val::STR;
  v.s = s;
  return v;
}

// An option's value.
bool optval(const std::string &s, Val &v) {
  if (!s.empty() && (s[0] == '[' || s[0] == '{' || s[0] == '"')) {
    return clabj::Parser(s.data(), s.size()).doc(v);
  }
  if (s.find(',') == std::string::npos) {
    v = cell(s);
    return true;
  }
  v = Val();
  v.t = Val::ARR;
  std::size_t b = 0;
  for (;;) {
    const std::size_t e = s.find(',', b);
    v.a.push_back(cell(s.substr(b, e == std::string::npos ? std::string::npos : e - b)));
    if (e == std::string::npos) return true;
    b = e + 1;
  }
}

// RFC 4180 CSV: rows of cells, each typed as an option's value is (a
// number, true/false, NA or text), quoted or not, as read.csv() reads them:
// "1" is the number 1, as a spreadsheet or Python's csv.QUOTE_ALL writes
// it. A NUL byte is
// refused, naming its row and column: the reader of a number stops at it,
// so "4<NUL>0" would be read as 4.
bool csv(const std::string &s, std::vector<std::vector<Val>> &rows, std::string &err) {
  std::vector<Val> row;
  std::string f;
  bool quoted = false, any = false;
  auto endcell = [&]() {
    row.push_back(cell(f));
    f.clear();
    quoted = false;
  };
  auto nul = [&]() {
    err = "CSV row " + std::to_string(rows.size() + 1) + ", column " + std::to_string(row.size() + 1) +
          " holds a NUL byte.";
    return false;
  };
  for (std::size_t i = 0; i < s.size(); ++i) {
    const char c = s[i];
    if (c == '\0') return nul();
    if (c == '"' && f.empty() && !quoted) {
      quoted = true;
      std::size_t j = i + 1;
      for (;; ++j) {
        if (j >= s.size()) return false;
        if (s[j] == '\0') return nul();
        if (s[j] == '"') {
          if (j + 1 < s.size() && s[j + 1] == '"') {
            f += '"';
            ++j;
          } else {
            break;
          }
        } else {
          f += s[j];
        }
      }
      i = j;
      any = true;
    } else if (c == ',') {
      endcell();
      any = true;
    } else if (c == '\n' || c == '\r') {
      if (c == '\r' && i + 1 < s.size() && s[i + 1] == '\n') ++i;
      if (any || !f.empty()) {
        endcell();
        rows.push_back(row);
      }
      row.clear();
      any = false;
    } else {
      if (quoted) return false;
      f += c;
      any = true;
    }
  }
  if (any || !f.empty()) {
    endcell();
    rows.push_back(row);
  }
  return true;
}

// A CSV table as named arguments: one column each, trailing NA cells
// dropped, a column of one value a single value. A column named group
// names the rows, and the other columns become objects from group to value.
bool table(const std::string &s, Val &o, std::string &err) {
  std::vector<std::vector<Val>> rows;
  if (!csv(s, rows, err) || rows.empty()) {
    if (err.empty()) err = "the CSV input cannot be read.";
    return false;
  }
  const std::vector<Val> &h = rows[0];
  std::size_t gi = h.size();
  for (std::size_t j = 0; j < h.size(); ++j) {
    if (h[j].t != Val::STR || h[j].s.empty()) {
      err = "the first CSV row must name every column.";
      return false;
    }
    if (h[j].s == "group") gi = j;
  }
  for (std::size_t r = 1; r < rows.size(); ++r) {
    if (rows[r].size() != h.size()) {
      err = "CSV row " + std::to_string(r + 1) + " has " + std::to_string(rows[r].size()) +
            " cells, not " + std::to_string(h.size()) + ".";
      return false;
    }
  }
  for (std::size_t j = 0; j < h.size(); ++j) {
    if (j == gi) continue;
    Val col;
    col.t = gi < h.size() ? Val::OBJ : Val::ARR;
    for (std::size_t r = 1; r < rows.size(); ++r) {
      if (gi < h.size()) {
        const Val &n = rows[r][gi];
        col.k.push_back(n.t == Val::NUM ? fmt(n) : n.s);
      }
      col.a.push_back(rows[r][j]);
    }
    if (gi == h.size()) {
      while (!col.a.empty() && col.a.back().t == Val::NUL) col.a.pop_back();
      if (col.a.size() == 1) col = Val(col.a[0]);
    }
    put(o, h[j].s, col);
  }
  return true;
}

bool slurp(std::FILE *f, std::string &s) {
  char b[1 << 16];
  std::size_t n;
  while ((n = std::fread(b, 1, sizeof b, f)) > 0) s.append(b, n);
  return !std::ferror(f);
}

// Printing a result.

// Text from a data server (a table's cells and column names, a redirect it
// asked for) never reaches the terminal as control sequences: C0 bytes, DEL
// and the C1 controls (UTF-8 C2 80..C2 9F) are written as \xNN. Newlines
// and tabs stay only where kept (error messages are several lines).
std::string tsafe(const std::string &s, bool keep = false) {
  std::string o;
  static const char hx[] = "0123456789abcdef";
  // w: the bytes the character at i takes; the counter moves only here
  std::size_t w = 1;
  for (std::size_t i = 0; i < s.size(); i += w) {
    const unsigned char c = static_cast<unsigned char>(s[i]);
    const bool c1 = c == 0xc2 && i + 1 < s.size() &&
                    static_cast<unsigned char>(s[i + 1]) >= 0x80 &&
                    static_cast<unsigned char>(s[i + 1]) <= 0x9f;
    if ((c < 0x20 && !(keep && (c == '\n' || c == '\t'))) || c == 0x7f || c1) {
      w = c1 ? 2 : 1;
      const unsigned char b = c1 ? static_cast<unsigned char>(s[i + 1]) : c;
      o += "\\x";
      o += hx[b >> 4];
      o += hx[b & 15];
    } else {
      w = 1;
      o += static_cast<char>(c);
    }
  }
  return o;
}

bool scalar(const Val &v) { return v.t != Val::ARR && v.t != Val::OBJ; }

bool frame(const Val &v) {
  if (v.t != Val::OBJ || v.a.empty()) return false;
  for (const Val &c : v.a) {
    if (c.t != Val::ARR || c.a.size() != v.a[0].a.size()) return false;
    for (const Val &x : c.a) {
      if (!scalar(x)) return false;
    }
  }
  return true;
}

void row(const std::vector<std::string> &cells, const std::vector<std::size_t> &w,
         const std::vector<bool> &left) {
  std::string l;
  for (std::size_t j = 0; j < cells.size(); ++j) {
    if (j) l += "  ";
    const std::string pad(w[j] - cells[j].size(), ' ');
    l += left[j] ? cells[j] + pad : pad + cells[j];
  }
  while (!l.empty() && l.back() == ' ') l.pop_back();
  std::printf("%s\n", l.c_str());
}

// Columns side by side: text left, numbers right.
void cols(const std::vector<std::string> &head, const std::vector<std::vector<Val>> &c) {
  const std::size_t nc = head.size(), nr = c.empty() ? 0 : c[0].size();
  std::vector<std::size_t> w(nc);
  std::vector<bool> left(nc, true);
  for (std::size_t j = 0; j < nc; ++j) {
    w[j] = tsafe(head[j]).size();
    for (const Val &x : c[j]) {
      w[j] = std::max(w[j], tsafe(fmt(x)).size());
      if (x.t == Val::NUM) left[j] = false;
    }
  }
  if (!head.empty() && !head[0].empty()) {
    std::vector<std::string> hs(nc);
    for (std::size_t j = 0; j < nc; ++j) hs[j] = tsafe(head[j]);
    row(hs, w, left);
  }
  for (std::size_t i = 0; i < nr; ++i) {
    std::vector<std::string> r(nc);
    for (std::size_t j = 0; j < nc; ++j) r[j] = tsafe(fmt(c[j][i]));
    row(r, w, left);
  }
}

void show(const Val &v) {
  if (scalar(v)) {
    std::printf("%s\n", tsafe(fmt(v)).c_str());
  } else if (v.t == Val::ARR) {
    for (const Val &x : v.a) show(x);
  } else if (frame(v)) {
    std::vector<std::vector<Val>> c;
    for (const Val &x : v.a) c.push_back(x.a);
    cols(v.k, c);
  } else {
    // named values first, as name and value; then each nested part
    std::vector<Val> nm, val;
    for (std::size_t i = 0; i < v.a.size(); ++i) {
      if (!scalar(v.a[i])) continue;
      Val k;
      k.t = Val::STR;
      k.s = v.k[i];
      nm.push_back(k);
      val.push_back(v.a[i]);
    }
    if (!nm.empty()) cols({"", ""}, {nm, val});
    for (std::size_t i = 0; i < v.a.size(); ++i) {
      if (scalar(v.a[i])) continue;
      std::printf("\n%s:\n", tsafe(v.k[i]).c_str());
      show(v.a[i]);
    }
  }
}

// The functions and their arguments, from clab_jfns().
Val fns() {
  Val v;
  const char *s = clab_jfns();
  clabj::Parser(s, std::strlen(s)).doc(v);
  return v;
}

// Whether the options o make a call of fn whole without the arguments its
// table lists as needed: a learner given a kept model (mdl) needs no x or
// y, and ncvgvf(table = TRUE) no x. smlci() and co2fp() have no such
// option. The command line then reads no standard input.
bool full(const std::string &fn, const Val &o) {
  static const char *const lrn[] = {"ldafit", "knnfit", "nbfit", "qrfor", "gamfit"};
  const auto at = [&o](const char *k) -> const Val * {
    const auto i = std::find(o.k.begin(), o.k.end(), k);
    return i == o.k.end() ? nullptr : &o.a[static_cast<std::size_t>(i - o.k.begin())];
  };
  if (fn == "ncvgvf") {
    const Val *t = at("table");
    return t != nullptr && t->t == Val::BOOL && t->b;
  }
  return std::find(std::begin(lrn), std::end(lrn), fn) != std::end(lrn) && at("mdl") != nullptr;
}

int fail(const std::string &m, int rc) {
  std::fprintf(stderr, "crimlab: %s\n", m.c_str());
  return rc;
}

#ifdef CLAB_UPD
// A newer release. The page of the latest release answers with the address
// of its tag. Nothing is sent but that request, nothing is kept, and the
// program asks only when told to (--update).
#define CLAB_REL "https://github.com/rootcoder007/crimlab/releases/"

/* The address the page of the latest release redirects to, in buf (cap
 * bytes, ended with 0); the length, or 0 when it cannot be had within secs
 * seconds. Nothing is linked for this: Windows asks through WinHTTP, which
 * is part of it; elsewhere the libcurl of the system is loaded when there
 * is one (not by a statically linked program, built with CLAB_NODL), and
 * the curl program is the last resort. */
#ifdef _WIN32
static size_t asknet(int secs, char *buf, size_t cap) {
  HINTERNET s, c = NULL, r = NULL;
  wchar_t w[200];
  DWORD n = sizeof w, nored = WINHTTP_DISABLE_REDIRECTS;
  size_t k = 0, i;
  const int ms = secs * 1000;
  s = WinHttpOpen(L"crimlab", WINHTTP_ACCESS_TYPE_DEFAULT_PROXY,
                  WINHTTP_NO_PROXY_NAME, WINHTTP_NO_PROXY_BYPASS, 0);
  if (s == NULL)
    return 0;
  WinHttpSetTimeouts(s, ms, ms, ms, ms);
  c = WinHttpConnect(s, L"github.com", INTERNET_DEFAULT_HTTPS_PORT, 0);
  if (c != NULL)
    r = WinHttpOpenRequest(c, L"HEAD", L"/rootcoder007/crimlab/releases/latest",
                           NULL, WINHTTP_NO_REFERER,
                           WINHTTP_DEFAULT_ACCEPT_TYPES, WINHTTP_FLAG_SECURE);
  if (r != NULL &&
      WinHttpSetOption(r, WINHTTP_OPTION_DISABLE_FEATURE, &nored,
                       sizeof nored) &&
      WinHttpSendRequest(r, WINHTTP_NO_ADDITIONAL_HEADERS, 0,
                         WINHTTP_NO_REQUEST_DATA, 0, 0, 0) &&
      WinHttpReceiveResponse(r, NULL) &&
      WinHttpQueryHeaders(r, WINHTTP_QUERY_LOCATION,
                          WINHTTP_HEADER_NAME_BY_INDEX, w, &n,
                          WINHTTP_NO_HEADER_INDEX)) {
    k = (size_t)n / sizeof w[0];
    if (k >= cap)
      k = 0;
    for (i = 0; i < k; i++) {
      /* an address is ASCII; anything else is not the answer looked for */
      if (w[i] < 0x21 || w[i] > 0x7e) {
        k = 0;
        break;
      }
      buf[i] = (char)w[i];
    }
  }
  if (r != NULL)
    WinHttpCloseHandle(r);
  if (c != NULL)
    WinHttpCloseHandle(c);
  WinHttpCloseHandle(s);
  buf[k] = '\0';
  return k;
}
#else
#ifndef CLAB_NODL
/* libcurl, by the numbers of its stable interface (curl/curl.h):
 * CURLOPT_URL 10002, NOBODY 44, TIMEOUT 13, NOSIGNAL 99, USERAGENT 10018,
 * CURLINFO_REDIRECT_URL 0x100000 + 31. */
typedef void *(*askinit)(void);
typedef int (*askset)(void *, int, ...);
typedef int (*askrun)(void *);
typedef int (*askinfo)(void *, int, ...);
typedef void (*askend)(void *);

static size_t asklib(int secs, char *buf, size_t cap) {
  static const char *const names[] = {"libcurl.so.4", "libcurl-gnutls.so.4",
                                      "libcurl.4.dylib", "libcurl.so"};
  void *h = NULL, *p[5], *c;
  askinit finit;
  askset fset;
  askrun frun;
  askinfo finfo;
  askend fend;
  const char *url = NULL;
  size_t i, k = 0;
  for (i = 0; h == NULL && i < sizeof names / sizeof names[0]; i++)
    h = dlopen(names[i], RTLD_NOW | RTLD_LOCAL);
  if (h == NULL)
    return 0;
  p[0] = dlsym(h, "curl_easy_init");
  p[1] = dlsym(h, "curl_easy_setopt");
  p[2] = dlsym(h, "curl_easy_perform");
  p[3] = dlsym(h, "curl_easy_getinfo");
  p[4] = dlsym(h, "curl_easy_cleanup");
  for (i = 0; i < 5; i++) {
    if (p[i] == NULL)
      return 0;
  }
  /* an object pointer to a function pointer, as POSIX has dlsym give it */
  memcpy(&finit, &p[0], sizeof finit);
  memcpy(&fset, &p[1], sizeof fset);
  memcpy(&frun, &p[2], sizeof frun);
  memcpy(&finfo, &p[3], sizeof finfo);
  memcpy(&fend, &p[4], sizeof fend);
  c = finit();
  if (c == NULL)
    return 0;
  fset(c, 10002, CLAB_REL "latest");
  fset(c, 44, 1L);
  fset(c, 13, (long)secs);
  fset(c, 99, 1L);
  fset(c, 10018, "crimlab");
  if (frun(c) == 0 && finfo(c, 0x100000 + 31, &url) == 0 && url != NULL) {
    k = strlen(url);
    if (k >= cap)
      k = 0;
    memcpy(buf, url, k);
  }
  fend(c);
  /* the library stays loaded: the program is about to end, and unloading
   * a TLS library is not safe everywhere */
  buf[k] = '\0';
  return k;
}
#endif

static size_t asknet(int secs, char *buf, size_t cap) {
  char cmd[256];
  size_t n = 0;
  FILE *f;
#ifndef CLAB_NODL
  /* not in a statically linked program, which cannot load a library */
  n = asklib(secs, buf, cap);
  if (n > 0)
    return n;
#endif
  /* the curl program; the command is a constant but for the seconds */
  snprintf(cmd, sizeof cmd,
           "curl -fsS -m %d -o /dev/null -w \"%%{redirect_url}\" " CLAB_REL
           "latest 2>/dev/null",
           secs);
  f = popen(cmd, "r");
  if (f == NULL)
    return 0;
  n = fread(buf, 1, cap - 1, f);
  pclose(f);
  buf[n] = '\0';
  return n;
}
#endif

// The version of the latest release, or "" when it cannot be had (no
// network within secs seconds, no way to ask, an answer of another form).
std::string latest(int secs) {
  char buf[160];
  std::string s(buf, asknet(secs, buf, sizeof buf));
  const std::string pre = CLAB_REL "tag/v";
  if (s.compare(0, pre.size(), pre) != 0) return "";
  s.erase(0, pre.size());
  if (s.empty() || s.size() > 24 || s.find_first_not_of("0123456789.") != std::string::npos) return "";
  return s;
}

// `crimlab update`: the newest release, put where this copy is and the way
// this copy came. A copy that a package manager owns (Homebrew, a system
// package, winget, Scoop) is left to that manager: brew is run, the others
// are named. A copy that install.sh or install.ps1 put in PREFIX/bin is
// replaced by that release's own installer, taken from GitHub or, when
// GitHub cannot be reached, from the copy kept at crimlab.dev/rel.
// The installer runs only once it matches the release's SHA256SUMS, and on
// Unix once SHA256SUMS matches its SSH signature; the installer then checks
// the archive the same way before it copies anything.
#define CLAB_SIGNER "crimlab ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIDCgdm/W6LtsPET14oTqb1lOFga52VG4HSJTtQHfLTFc"
#define CLAB_MIRROR "https://crimlab.dev/rel"

// The path of this program, or "".
std::string selfpath() {
#ifdef _WIN32
  char b[4096];
  const DWORD n = GetModuleFileNameA(NULL, b, sizeof b);
  return n > 0 && n < sizeof b ? std::string(b, n) : "";
#elif defined(__APPLE__)
  char b[4096], r[4096];
  uint32_t n = sizeof b;
  if (_NSGetExecutablePath(b, &n) != 0 || realpath(b, r) == NULL) return "";
  return r;
#else
  char b[4096];
  const ssize_t n = readlink("/proc/self/exe", b, sizeof b - 1);
  return n > 0 ? std::string(b, static_cast<std::size_t>(n)) : "";
#endif
}

bool has(const std::string &s, const char *t) { return s.find(t) != std::string::npos; }

#ifdef _WIN32
// PowerShell's -EncodedCommand: base64 of the script in UTF-16LE.
std::string b64u16(const std::string &s) {
  static const char *a = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::string u, o;
  for (unsigned char c : s) {
    u += static_cast<char>(c);
    u += '\0';
  }
  for (std::size_t i = 0; i < u.size(); i += 3) {
    const unsigned v = (static_cast<unsigned char>(u[i]) << 16) |
                       (i + 1 < u.size() ? static_cast<unsigned char>(u[i + 1]) << 8 : 0) |
                       (i + 2 < u.size() ? static_cast<unsigned char>(u[i + 2]) : 0);
    o += a[(v >> 18) & 63];
    o += a[(v >> 12) & 63];
    o += i + 1 < u.size() ? a[(v >> 6) & 63] : '=';
    o += i + 2 < u.size() ? a[v & 63] : '=';
  }
  return o;
}
#endif

// insec: --insecure, the only way to skip the check of who signed the
// release; the environment never turns it off nor names another signer
int selfupd(bool insec) {
  if (insec) {
#ifndef _WIN32
    if (geteuid() == 0 || getuid() != geteuid() || getgid() != getegid())
      return fail("--insecure is refused when run as root or set-ID.", 1);
#endif
    std::fprintf(stderr, "crimlab: WARNING: --insecure: who signed the release is NOT checked; anyone who can answer "
                         "for GitHub or the mirror can install a program in place of this one\n");
  }
  const std::string v = latest(10);
  if (!v.empty() && !vlater(v, CLAB_VER)) {
    std::printf("crimlab %s is up to date.\n", CLAB_VER);
    return 0;
  }
  const std::string exe = selfpath();
  if (exe.empty()) return fail("cannot tell where this program is, so it cannot be replaced.", 1);
  if (has(exe, "/Cellar/") || has(exe, "/homebrew/") || has(exe, "/linuxbrew/")) {
    std::fprintf(stderr, "crimlab: installed by Homebrew; running brew upgrade crimlab\n");
#ifndef _WIN32
    execlp("brew", "brew", "upgrade", "crimlab", static_cast<char *>(NULL));
#endif
    return fail("brew could not be run; run brew upgrade crimlab yourself.", 1);
  }
  if (exe.compare(0, 5, "/usr/") == 0 && exe.compare(0, 11, "/usr/local/") != 0)
    return fail("this copy (" + exe + ") belongs to the system's package manager; update it with that (apt, dnf, zypper, pacman, apk, ...).", 1);
  if (exe.compare(0, 5, "/nix/") == 0 || exe.compare(0, 6, "/snap/") == 0)
    return fail("this copy (" + exe + ") belongs to Nix or Snap; update it with that.", 1);
  if (has(exe, "\\WinGet\\")) return fail("installed by winget; run winget upgrade crimlab.", 1);
  if (has(exe, "\\scoop\\")) return fail("installed by Scoop; run scoop update crimlab.", 1);
  // PREFIX/bin/crimlab, as the installers lay it out
  const std::size_t e = exe.find_last_of("/\\");
  const std::string bin = e == std::string::npos ? "" : exe.substr(0, e);
  const std::size_t f = bin.find_last_of("/\\");
  if (f == std::string::npos || bin.substr(f + 1) != "bin")
    return fail("this copy (" + exe + ") is not in a PREFIX/bin that an installer made; update it the way it was installed.", 1);
  const std::string prefix = bin.substr(0, f);
  if (!v.empty()) std::fprintf(stderr, "crimlab: %s -> %s\n", CLAB_VER, v.c_str());
#ifdef _WIN32
  // A running program cannot be overwritten but can be renamed: the old one
  // steps aside for the installer and goes back if the installer fails.
  const std::string old = exe + ".old";
  DeleteFileA(old.c_str());
  if (!MoveFileExA(exe.c_str(), old.c_str(), MOVEFILE_REPLACE_EXISTING))
    return fail("cannot move " + exe + " aside to replace it.", 1);
  const std::string ps =
      "$ErrorActionPreference='Stop';$t=Join-Path $env:TEMP ('crimlab-upd-'+[guid]::NewGuid());"
      "New-Item -ItemType Directory $t|Out-Null;$base=$null;"
      "foreach($b in 'https://github.com/rootcoder007/crimlab/releases','" CLAB_MIRROR "'){"
      "try{Invoke-WebRequest -UseBasicParsing \"$b/latest/download/SHA256SUMS\" -OutFile \"$t\\S\";"
      "Invoke-WebRequest -UseBasicParsing \"$b/latest/download/SHA256SUMS.sig\" -OutFile \"$t\\S.sig\";"
      "Invoke-WebRequest -UseBasicParsing \"$b/latest/download/install.ps1\" -OutFile \"$t\\i.ps1\";$base=$b;break}"
      "catch{Write-Host \"crimlab: $b did not answer; trying the next source\"}};"
      "if(-not $base){throw 'neither GitHub nor crimlab.dev could be reached'};"
      // who signed SHA256SUMS, as on Unix: ssh-keygen against the key built
      // in (CLUPDSIGNER, set by this program), unless --insecure
      "if($env:CLUPDINSEC -ne '1'){$kg=Get-Command ssh-keygen -ErrorAction SilentlyContinue;"
      "if(-not $kg){throw 'ssh-keygen (OpenSSH) is needed to check who signed the release; install it, or run crimlab update --insecure'};"
      "[IO.File]::WriteAllText(\"$t\\a\",\"$env:CLUPDSIGNER`n\");"
      "$pr=Start-Process -FilePath $kg.Source -NoNewWindow -Wait -PassThru -ArgumentList @('-Y','verify','-f',\"`\"$t\\a`\"\",'-I','crimlab','-n','file','-s',\"`\"$t\\S.sig`\"\") "
      "-RedirectStandardInput \"$t\\S\" -RedirectStandardOutput \"$t\\o\" -RedirectStandardError \"$t\\e\";"
      "if($pr.ExitCode -ne 0){throw 'the signature of SHA256SUMS does not verify; nothing was changed'}};"
      "$w=Get-Content \"$t\\S\"|ForEach-Object{$p=$_ -split '\\s+';if($p[1] -eq 'install.ps1' -or $p[1] -eq '*install.ps1'){$p[0]}}|Select-Object -First 1;"
      "if($w -ne (Get-FileHash \"$t\\i.ps1\" -Algorithm SHA256).Hash.ToLower()){throw 'install.ps1 does not match SHA256SUMS; nothing was changed'};"
      // the release SHA256SUMS names; never one older than this copy (as on Unix)
      "$nv=$null;foreach($l in Get-Content \"$t\\S\"){if($l -match '^[0-9a-f]+\\s+\\*?crimlab-([0-9][0-9.]*[0-9])-'){$nv=$Matches[1];break}};"
      "if($nv -and -not ([version]$nv -gt [version]$env:CLUPDCUR)){Write-Host \"crimlab $env:CLUPDCUR is up to date (the newest release found is $nv)\";exit 0};"
      "$env:CRIMLAB_BASE=$base;& powershell -NoProfile -ExecutionPolicy Bypass -File \"$t\\i.ps1\";exit $LASTEXITCODE";
  _putenv_s("CRIMLAB_PREFIX", prefix.c_str());
  _putenv_s("CLUPDSIGNER", CLAB_SIGNER);
  _putenv_s("CLUPDCUR", CLAB_VER);
  _putenv_s("CLUPDINSEC", insec ? "1" : "");
  // the installer checks the archive with the key built in, or not at all
  // only with --insecure; never as the environment says
  _putenv_s("CRIMLAB_VERIFY", insec ? "0" : "");
  _putenv_s("CRIMLAB_SIGNER", "");
  const std::string enc = b64u16(ps);
  // powershell.exe by its full path in System32: a bare name is looked for
  // in the current folder first, where anyone could have put one
  // (no system folder: a failed run, so the program moved aside comes back)
  char ps1[MAX_PATH + 64];
  const UINT sl = GetSystemDirectoryA(ps1, MAX_PATH);
  intptr_t rc = -1;
  if (sl == 0 || sl >= MAX_PATH) {
    std::fprintf(stderr, "crimlab update: cannot find the Windows system folder\n");
  } else {
    std::strcat(ps1, "\\WindowsPowerShell\\v1.0\\powershell.exe");
    rc = _spawnl(_P_WAIT, ps1, "powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass",
                 "-EncodedCommand", enc.c_str(), static_cast<char *>(NULL));
  }
  if (rc != 0) {
    MoveFileExA(old.c_str(), exe.c_str(), MOVEFILE_REPLACE_EXISTING);
    return fail("the update did not finish; this copy was put back.", 1);
  }
  return 0;
#else
  static const char *const sh =
      "set -eu\n"
      "t=$(mktemp -d); trap 'rm -rf \"$t\"' EXIT\n"
      "base=\n"
      "for b in https://github.com/rootcoder007/crimlab/releases " CLAB_MIRROR "; do\n"
      "  if curl -fsSL --connect-timeout 15 -o \"$t/S\" \"$b/latest/download/SHA256SUMS\" &&\n"
      "     curl -fsSL --connect-timeout 15 -o \"$t/S.sig\" \"$b/latest/download/SHA256SUMS.sig\" &&\n"
      "     curl -fsSL --connect-timeout 15 -o \"$t/i.sh\" \"$b/latest/download/install.sh\"; then base=$b; break; fi\n"
      "  echo \"crimlab: $b did not answer; trying the next source\" >&2\n"
      "done\n"
      "[ -n \"$base\" ] || { echo 'crimlab: neither GitHub nor crimlab.dev could be reached' >&2; exit 1; }\n"
      "if [ \"$4\" != 0 ]; then\n"
      "  command -v ssh-keygen >/dev/null 2>&1 || { echo 'crimlab: ssh-keygen (OpenSSH) is needed to check who signed the release; install it, or run crimlab update --insecure' >&2; exit 1; }\n"
      "  printf '%s\\n' \"$2\" > \"$t/a\"\n"
      "  ssh-keygen -Y verify -f \"$t/a\" -I crimlab -n file -s \"$t/S.sig\" < \"$t/S\" >/dev/null 2>&1 ||\n"
      "    { echo 'crimlab: the signature of SHA256SUMS does not verify; nothing was changed' >&2; exit 1; }\n"
      "fi\n"
      "w=$(awk '$2==\"install.sh\"||$2==\"*install.sh\"{print $1}' \"$t/S\")\n"
      "g=$( (sha256sum \"$t/i.sh\" 2>/dev/null || shasum -a 256 \"$t/i.sh\") | cut -d' ' -f1)\n"
      "[ -n \"$w\" ] && [ \"$w\" = \"$g\" ] || { echo 'crimlab: install.sh does not match SHA256SUMS; nothing was changed' >&2; exit 1; }\n"
      "# the release SHA256SUMS names; never one older than this copy\n"
      "nv=$(sed -n 's/^[0-9a-f]*  \\*\\{0,1\\}crimlab-\\([0-9][0-9.]*[0-9]\\)-.*/\\1/p' \"$t/S\" | head -n 1)\n"
      "if [ -n \"$nv\" ] && ! awk -v a=\"$nv\" -v b=\"$3\" 'BEGIN{n=split(a,x,\".\");m=split(b,y,\".\");for(i=1;i<=(n>m?n:m);i++){if(x[i]+0>y[i]+0)exit 0;if(x[i]+0<y[i]+0)exit 1};exit 1}'; then\n"
      "  echo \"crimlab $3 is up to date (the newest release found is $nv)\" >&2; exit 0\n"
      "fi\n"
      "# the installer checks the archive with the key built in; only\n"
      "# --insecure (here, not the environment) turns that off\n"
      "unset CRIMLAB_VERIFY CRIMLAB_SIGNER\n"
      "[ \"$4\" != 0 ] || export CRIMLAB_VERIFY=0\n"
      "CRIMLAB_BASE=$base sh \"$t/i.sh\" --prefix \"$1\"\n";
  execl("/bin/sh", "sh", "-c", sh, "sh", prefix.c_str(), CLAB_SIGNER, CLAB_VER, insec ? "0" : "1",
        static_cast<char *>(NULL));
  return fail("/bin/sh could not be run.", 1);
#endif
}

#endif

}  // namespace

static int mainb(int argc, char **argv) {
#ifdef _WIN32
  // the same bytes on every system: \n ends a line
  _setmode(_fileno(stdout), _O_BINARY);
#endif
  if (argc < 2) {
    std::fputs(usage, stderr);
    return 2;
  }
  const std::string fn = argv[1];
  if (fn == "-h" || fn == "--help") {
    std::fputs(usage, stdout);
    return 0;
  }
  if (fn == "help") {
    if (argc != 3) return fail("help needs one function name (crimlab -l lists them).", 2);
    const std::string h = argv[2];
    for (const Fdoc &e : fdoc) {
      if (h == e.n) {
        std::fputs(e.d, stdout);
        return 0;
      }
    }
    return fail("no help for " + h + " (crimlab -l lists the functions).", 2);
  }
  if (fn == "-V" || fn == "--version") {
    std::printf("crimlab %s\n", CLAB_VER);
    const std::string tr = clab_wtrans();
    std::printf("https: %s\n", tr.empty() ? "none (built without noqtis, and no libcurl found)" : tr.c_str());
    return 0;
  }
  if (fn == "update") {
#ifdef CLAB_UPD
    const bool insec = argc == 3 && std::strcmp(argv[2], "--insecure") == 0;
    if (argc > 3 || (argc == 3 && !insec)) return fail("update takes only --insecure.", 2);
    return selfupd(insec);
#else
    return fail("this build cannot update itself.", 1);
#endif
  }
  if (fn == "--update") {
#ifdef CLAB_UPD
    const std::string v = latest(10);
    if (v.empty()) return fail("the latest release could not be asked for (no network, or nothing to ask with).", 1);
    if (vlater(v, CLAB_VER)) {
      std::printf("crimlab %s is available (this is %s): " CLAB_REL "latest\n", v.c_str(), CLAB_VER);
    } else {
      std::printf("crimlab %s is up to date.\n", CLAB_VER);
    }
    return 0;
#else
    return fail("this build cannot ask for the latest release.", 1);
#endif
  }
  const Val all = fns();
  if (fn == "-l") {
    for (std::size_t i = 0; i < all.k.size(); ++i) {
      std::string l = all.k[i];
      for (const Val &a : all.a[i].a) {
        l += a.s.back() == '?' ? " [" + a.s.substr(0, a.s.size() - 1) + "]" : " " + a.s;
      }
      std::printf("%s\n", l.c_str());
    }
    return 0;
  }
  std::size_t fi = all.k.size();
  for (std::size_t i = 0; i < all.k.size(); ++i) {
    if (all.k[i] == fn) fi = i;
  }
  if (fi == all.k.size()) return fail("no function " + fn + " (crimlab -l lists them).", 2);
  bool json = false;
  const char *file = nullptr;
  std::vector<const char *> saved;
  Val opts;
  opts.t = Val::OBJ;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "-j") {
      json = true;
    } else if (a == "-f" && i + 1 < argc) {
      file = argv[++i];
    } else if (a == "-r" && i + 1 < argc) {
      saved.push_back(argv[++i]);
    } else if (a.size() > 2 && a.compare(0, 2, "--") == 0) {
      std::string k = a.substr(2), s;
      const std::size_t eq = k.find('=');
      if (eq != std::string::npos) {
        s = k.substr(eq + 1);
        k.resize(eq);
      } else if (i + 1 < argc) {
        s = argv[++i];
      } else {
        return fail("--" + k + " needs a value.", 2);
      }
      // --preset-file FILE: the file of named settings (pfile of the
      // operations functions)
      if (k == "preset-file") k = "pfile";
      Val v;
      if (!optval(s, v)) return fail("--" + k + ": the value is not JSON: " + s, 2);
      put(opts, k, v);
    } else {
      return fail("unknown option " + a + " (crimlab -h for help).", 2);
    }
  }
  // standard input, without -f, when the options leave a needed argument out
  bool needs = false;
  for (const Val &a : all.a[fi].a) {
    needs = needs || (a.s.back() != '?' && std::find(opts.k.begin(), opts.k.end(), a.s) == opts.k.end());
  }
  if (file == nullptr && needs && !full(fn, opts)) file = "-";
  Val in;
  in.t = Val::OBJ;
  if (file != nullptr) {
    std::string s;
    std::FILE *f = std::strcmp(file, "-") == 0 ? stdin : std::fopen(file, "rb");
    if (f == nullptr) return fail(std::string("cannot open ") + file + ".", 2);
    const bool ok = slurp(f, s);
    if (f != stdin) std::fclose(f);
    if (!ok) return fail(std::string("cannot read ") + file + ".", 2);
    std::size_t b = s.find_first_not_of(" \t\r\n");
    if (b != std::string::npos && s.compare(b, 3, "\xef\xbb\xbf") == 0) b = s.find_first_not_of(" \t\r\n", b + 3);
    if (b != std::string::npos && s[b] == '{') {
      if (!clabj::Parser(s.data(), s.size()).doc(in) || in.t != Val::OBJ) {
        return fail("the JSON input is not one object.", 2);
      }
    } else if (b != std::string::npos) {
      std::string err;
      if (!table(s.substr(b), in, err)) return fail(err, 2);
    }
  }
  for (std::size_t i = 0; i < opts.k.size(); ++i) put(in, opts.k[i], opts.a[i]);
  std::string q;
  clabj::wval(q, in);
  std::vector<char> out(1 << 16);
  int need = 0;
  int rc = clab_jrun(fn.c_str(), q.c_str(), out.data(), static_cast<int>(out.size()), &need);
  if (rc == CLAB_ESIZE) {
    out.resize(static_cast<std::size_t>(need));
    rc = clab_jrun(fn.c_str(), q.c_str(), out.data(), need, &need);
  }
  // a network client: its requests fetched (or read from -r) until its result
  if (rc == CLAB_OK && std::strncmp(out.data(), "{\"_req\":", 8) == 0) {
    char *w = nullptr;
    rc = clab_wrun(fn.c_str(), q.c_str(), saved.data(), static_cast<int>(saved.size()), nullptr, nullptr, &w);
    const std::string ws = w == nullptr ? std::string() : std::string(w);
    std::free(w);
    out.assign(ws.begin(), ws.end());
    out.push_back('\0');
  }
  if (rc != CLAB_OK) {
    std::fprintf(stderr, "%s\n", tsafe(out.data(), true).c_str());
    return 1;
  }
  if (json) {
    std::printf("%s\n", out.data());
    return 0;
  }
  Val r;
  clabj::Parser(out.data(), std::strlen(out.data())).doc(r);
  show(r);
  return 0;
}

// The program: mainb(), with a failed allocation anywhere in it (reading
// the input, the call, the printing) reported in words and as status 1,
// never an abort. Without exceptions (WebAssembly) clab_jrun()'s
// new-handler answers instead.
int main(int argc, char **argv) {
  // Ctrl-C (SIGINT) ends the program, also when the shell that started it
  // in the background (sh's `crimlab ... &`) set SIGINT to be ignored, as R
  // and Python stop their own kernels: a kernel of minutes is never left
  // running after it was asked to stop. Nothing is kept half-written: a
  // download goes to a temporary file that only a whole one replaces.
#ifndef __wasi__  // no signals in WebAssembly
  std::signal(SIGINT, SIG_DFL);
#endif
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  try {
    return mainb(argc, argv);
  } catch (...) {
    std::fputs("crimlab: not enough memory for this size.\n", stderr);
    return 1;
  }
#else
  return mainb(argc, argv);
#endif
}
