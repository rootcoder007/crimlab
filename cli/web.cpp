// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The transport of the network clients for the command line and the Rust
// crate: clab_wrun() calls a client of clab_jrun() (cli/jweb.inc), fetches
// each request it gives back and calls it again with the answers, until
// it gives its result. crimlab holds no TLS code. A request goes out
//   1. over noqtis's TLS 1.3 client (nqtlnew(3)), when this file is built
//      with CLAB_NOQTIS and linked with a libnoqtis built with NQTLS;
//   2. else through the system's libcurl, loaded when it is first needed
//      (dlopen, LoadLibrary): nothing is linked, so a build never needs it;
//   3. else not at all: the client is refused with the words of NOHTTPS,
//      and still works from saved answers (`from`).
// CRIMLAB_TRANSPORT (noqtis or curl) picks one of those present. Either
// way: https:// only unless the address asked is http://, certificates
// and host names always verified (curl's defaults are kept), redirects
// followed here and only to the same host (www. added or dropped), never
// from https to http, at most as many as the request allows; the whole
// request within its `wait`; the body cut at its `max`; the User-Agent
// the request names and no other header of ours; no cookies, no cache.
#if defined(_MSC_VER) && !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS
#endif
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <cstring>
#include <string>
#ifndef __wasi__
#include <thread>
#endif
#include <vector>

#include "chunk.h"
#include "jrun.h"
#include "jweb.h"
#include "json.h"

#ifdef _WIN32
#ifdef CLAB_NOQTIS
#include <winsock2.h> // before windows.h, which would pull in the old winsock.h
#endif
#include <windows.h>
#elif !defined(CLAB_NODL) && !defined(__wasi__)
#include <dlfcn.h>
#endif

#ifdef CLAB_NOQTIS
#include <noqtis.h>
#ifdef _WIN32
#include <winsock2.h>
#include <ws2tcpip.h>
#else
#include <cerrno>
#include <fcntl.h>
#include <netdb.h>
#include <poll.h>
#include <sys/socket.h>
#include <unistd.h>
#endif
#endif

using clabj::Val;

namespace {

const char *const NOHTTPS =
    "built without HTTPS support: install noqtis and rebuild, or pass a saved response";

const Val &el(const Val &o, const char *k) {
  if (o.t == Val::OBJ) {
    for (std::size_t i = 0; i < o.k.size(); ++i) {
      if (o.k[i] == k) return o.a[i];
    }
  }
  return clabj::nul;
}
void put(Val &o, const char *k, Val v) {
  o.t = Val::OBJ;
  o.k.push_back(k);
  o.a.push_back(std::move(v));
}
Val vs(const std::string &s) {
  Val v;
  v.t = Val::STR;
  v.s = s;
  return v;
}
Val vn(double x) {
  Val v;
  v.t = Val::NUM;
  v.n = x;
  return v;
}
Val vb(bool b) {
  Val v;
  v.t = Val::BOOL;
  v.b = b;
  return v;
}
double num(const Val &v, double def) { return v.t == Val::NUM ? v.n : def; }

// one parsed address
struct Url {
  bool tls = false;
  std::string host, port, path;
};
bool parse(const std::string &u, Url &r) {
  // no space or control byte (a CR or LF would end the request line and
  // start a header of the server's choosing: a Location can carry them)
  for (char ch : u) {
    const unsigned char c = static_cast<unsigned char>(ch);
    if (c <= 0x20 || c == 0x7f) return false;
  }
  std::size_t at;
  if (u.compare(0, 8, "https://") == 0) {
    r.tls = true;
    at = 8;
  } else if (u.compare(0, 7, "http://") == 0) {
    r.tls = false;
    at = 7;
  } else {
    return false;
  }
  const std::size_t e = u.find_first_of("/?#", at);
  std::string hp = u.substr(at, e == std::string::npos ? std::string::npos : e - at);
  r.path = e == std::string::npos ? "/" : u.substr(e);
  if (!r.path.empty() && r.path[0] != '/') r.path = "/" + r.path;
  const std::size_t f = r.path.find('#');
  if (f != std::string::npos) r.path.resize(f);
  if (hp.find('@') != std::string::npos || hp.empty()) return false;  // no user:password@
  const std::size_t c = hp.rfind(':');
  if (c != std::string::npos && hp.find(']') == std::string::npos) {
    r.port = hp.substr(c + 1);
    hp.resize(c);
  } else {
    r.port = r.tls ? "443" : "80";
  }
  for (char &ch : hp) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  r.host = hp;
  return !r.host.empty();
}
bool samehost(const std::string &a, const std::string &b) {
  return a == b || "www." + a == b || a == "www." + b;
}
// the address a Location names, from the address cur
std::string resolve(const std::string &cur, const std::string &loc) {
  if (loc.compare(0, 8, "https://") == 0 || loc.compare(0, 7, "http://") == 0) return loc;
  Url u;
  parse(cur, u);
  const std::string base = (u.tls ? "https://" : "http://") + u.host +
                           ((u.tls && u.port == "443") || (!u.tls && u.port == "80") ? "" : ":" + u.port);
  if (loc.compare(0, 2, "//") == 0) return (u.tls ? "https:" : "http:") + loc;
  if (!loc.empty() && loc[0] == '/') return base + loc;
  std::string p = u.path.substr(0, u.path.find('?'));
  return base + p.substr(0, p.rfind('/') + 1) + loc;
}

// One exchange: status, the headers kept, the body (or into dest)
struct Ans {
  int code = 0;
  std::string body, loc, after, err;
  bool tmo = false;
  bool tls = false;  // the TLS handshake failed: not tried again
};
struct Opt {
  std::vector<std::pair<std::string, std::string>> hdr;
  double wait = 60, max = 67108864.0;
  bool head = false;
  std::FILE *dest = nullptr;
  std::chrono::steady_clock::time_point end;
};

// the body bytes, kept or written, cut at max
bool sink(Ans &a, const Opt &o, const char *b, std::size_t n, double &got) {
  got += static_cast<double>(n);
  if (got > o.max) {
    a.err = "the answer is larger than the " + std::to_string(static_cast<long long>(o.max)) + " bytes allowed";
    return false;
  }
  if (o.dest != nullptr) {
    if (std::fwrite(b, 1, n, o.dest) == n) return true;
    a.err = "the file could not be written";
    return false;
  }
  a.body.append(b, n);
  return true;
}

// ---- libcurl, loaded when needed, by the numbers of its stable interface
// (curl/curl.h): options URL 10002, WRITEFUNCTION 20011, WRITEDATA 10001,
// HEADERFUNCTION 20079, HEADERDATA 10029, HTTPHEADER 10023, TIMEOUT_MS 155,
// NOSIGNAL 99, NOBODY 44, FOLLOWLOCATION 52, PROTOCOLS_STR 10318,
// PROTOCOLS 181 (HTTP 1, HTTPS 2), USERAGENT 10018; info RESPONSE_CODE
// 0x200002; codes OK 0, WRITE_ERROR 23, OPERATION_TIMEDOUT 28.
struct Curl {
  void *(*init)(void) = nullptr;
  int (*set)(void *, int, ...) = nullptr;
  int (*run)(void *) = nullptr;
  int (*info)(void *, int, ...) = nullptr;
  void (*end)(void *) = nullptr;
  void *(*app)(void *, const char *) = nullptr;
  void (*sfree)(void *) = nullptr;
  const char *(*why)(int) = nullptr;
  bool ok = false;
};
#if !defined(CLAB_NODL) && !defined(__wasi__)
template <class F> void sym(F &f, void *p) { std::memcpy(&f, &p, sizeof f); }
#endif
const Curl &curl() {
  static const Curl c = [] {
    Curl k;
#if defined(CLAB_NODL) || defined(__wasi__)
    // a statically linked program cannot load a library
    return k;
#else
#if defined(_WIN32)
    static const char *const names[] = {"libcurl-x64.dll", "libcurl.dll"};
    HMODULE h = nullptr;
    for (const char *n : names) {
      // never the current folder: the program's own, System32 and added ones
      if (h == nullptr) h = LoadLibraryExA(n, nullptr, LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
    }
    auto get = [&](const char *s) {
      FARPROC f = h == nullptr ? nullptr : GetProcAddress(h, s);
      void *p = nullptr;
      std::memcpy(&p, &f, sizeof p);
      return p;
    };
#else
    static const char *const names[] = {"libcurl.so.4", "libcurl-gnutls.so.4", "libcurl.4.dylib", "libcurl.so",
                                        "libcurl.dylib"};
    void *h = nullptr;
    for (const char *n : names) {
      if (h == nullptr) h = dlopen(n, RTLD_NOW | RTLD_LOCAL);
    }
    auto get = [&](const char *s) { return h == nullptr ? nullptr : dlsym(h, s); };
#endif
    void *p[8] = {get("curl_easy_init"),    get("curl_easy_setopt"),   get("curl_easy_perform"),
                  get("curl_easy_getinfo"), get("curl_easy_cleanup"),  get("curl_slist_append"),
                  get("curl_slist_free_all"), get("curl_easy_strerror")};
    for (void *x : p) {
      if (x == nullptr) return k;
    }
    sym(k.init, p[0]);
    sym(k.set, p[1]);
    sym(k.run, p[2]);
    sym(k.info, p[3]);
    sym(k.end, p[4]);
    sym(k.app, p[5]);
    sym(k.sfree, p[6]);
    sym(k.why, p[7]);
    k.ok = true;
    return k;
#endif
  }();
  return c;
}

struct Cbd {
  Ans *a;
  const Opt *o;
  double got = 0;
};
std::size_t cwrite(char *b, std::size_t s, std::size_t n, void *u) {
  Cbd &d = *static_cast<Cbd *>(u);
  return sink(*d.a, *d.o, b, s * n, d.got) ? s * n : 0;
}
std::size_t chead(char *b, std::size_t s, std::size_t n, void *u) {
  Ans &a = *static_cast<Cbd *>(u)->a;
  std::string l(b, s * n);
  while (!l.empty() && (l.back() == '\r' || l.back() == '\n')) l.pop_back();
  const std::size_t c = l.find(':');
  if (l.compare(0, 5, "HTTP/") == 0) {
    a.loc.clear();
    a.after.clear();
  } else if (c != std::string::npos) {
    std::string k = l.substr(0, c), v = l.substr(c + 1);
    for (char &ch : k) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    while (!v.empty() && v[0] == ' ') v.erase(0, 1);
    if (k == "location") a.loc = v;
    if (k == "retry-after") a.after = v;
  }
  return s * n;
}

void bycurl(const std::string &url, const Url &u, const Opt &o, Ans &a) {
  const Curl &k = curl();
  void *h = k.init();
  if (h == nullptr) {
    a.err = "libcurl could not start a request";
    return;
  }
  Cbd d{&a, &o};
  const double left = std::chrono::duration<double>(o.end - std::chrono::steady_clock::now()).count();
  k.set(h, 10002, url.c_str());
  // the protocol of the address asked, and redirects followed here, not by curl
  if (k.set(h, 10318, u.tls ? "https" : "http") != 0) k.set(h, 181, u.tls ? 2L : 1L);
  k.set(h, 52, 0L);
  k.set(h, 99, 1L);
  k.set(h, 155, static_cast<long>(left > 0.001 ? left * 1000 : 1));
  if (o.head) k.set(h, 44, 1L);
  void *sl = nullptr;
  for (const auto &x : o.hdr) {
    if (x.first == "User-Agent") {
      k.set(h, 10018, x.second.c_str());
    } else {
      sl = k.app(sl, (x.first + ": " + x.second).c_str());
    }
  }
  if (sl != nullptr) k.set(h, 10023, sl);
  k.set(h, 20011, cwrite);
  k.set(h, 10001, &d);
  k.set(h, 20079, chead);
  k.set(h, 10029, &d);
  const int rc = k.run(h);
  long code = 0;
  k.info(h, 0x200002, &code);
  a.code = static_cast<int>(code);
  if (rc != 0) {
    a.tmo = rc == 28;
    if (a.err.empty()) a.err = k.why(rc);
    a.code = 0;
  }
  if (sl != nullptr) k.sfree(sl);
  k.end(h);
}

#ifdef CLAB_NOQTIS
// ---- noqtis: a socket, the TLS 1.3 client over it, HTTP/1.1 ----------------
#ifdef _WIN32
typedef SOCKET sock;
const sock NOSOCK = INVALID_SOCKET;
void sclose(sock s) { closesocket(s); }
#else
typedef int sock;
const sock NOSOCK = -1;
void sclose(sock s) { close(s); }
#endif
struct Io {
  sock s;
  std::chrono::steady_clock::time_point end;
};
int await(const Io &io, bool rd) {
  const long ms = static_cast<long>(
      std::chrono::duration_cast<std::chrono::milliseconds>(io.end - std::chrono::steady_clock::now()).count());
  if (ms <= 0) return 0;
#ifdef _WIN32
  WSAPOLLFD p{io.s, static_cast<SHORT>(rd ? POLLRDNORM : POLLWRNORM), 0};
  return WSAPoll(&p, 1, static_cast<INT>(ms));
#else
  pollfd p{io.s, static_cast<short>(rd ? POLLIN : POLLOUT), 0};
  return poll(&p, 1, static_cast<int>(ms));
#endif
}
// a socket's blocking mode on (1) or off (0)
bool blockm(sock s, bool on) {
#ifdef _WIN32
  u_long nb = on ? 0 : 1;
  return ioctlsocket(s, FIONBIO, &nb) == 0;
#else
  const int fl = fcntl(s, F_GETFL);
  return fl >= 0 && fcntl(s, F_SETFL, on ? (fl & ~O_NONBLOCK) : (fl | O_NONBLOCK)) == 0;
#endif
}
// connects within the request's deadline (a blocking connect waits the
// system's own minutes on a host that does not answer)
bool conn(const Io &io, const sockaddr *a, socklen_t n) {
  if (!blockm(io.s, false)) return false;
  if (connect(io.s, a, n) != 0) {
#ifdef _WIN32
    if (WSAGetLastError() != WSAEWOULDBLOCK) return false;
#else
    if (errno != EINPROGRESS) return false;
#endif
    int e = 0;
    socklen_t el = sizeof e;
    if (await(io, false) <= 0 || getsockopt(io.s, SOL_SOCKET, SO_ERROR, reinterpret_cast<char *>(&e), &el) != 0 ||
        e != 0)
      return false;
  }
  return blockm(io.s, true);
}
int nwr(void *u, const uint8_t *b, size_t n) {
  Io &io = *static_cast<Io *>(u);
  while (n > 0) {
    if (await(io, false) <= 0) return NQEIO;
    const auto k = send(io.s, reinterpret_cast<const char *>(b), static_cast<int>(n > 65536 ? 65536 : n), 0);
    if (k <= 0) return NQEIO;
    b += k;
    n -= static_cast<size_t>(k);
  }
  return NQOK;
}
int nrd(void *u, uint8_t *b, size_t cap, size_t *got) {
  Io &io = *static_cast<Io *>(u);
  if (await(io, true) <= 0) return NQEIO;
  const auto k = recv(io.s, reinterpret_cast<char *>(b), static_cast<int>(cap > 65536 ? 65536 : cap), 0);
  if (k < 0) return NQEIO;
  *got = static_cast<size_t>(k);
  return NQOK;
}
// the trust anchors: SSL_CERT_FILE, else the first system bundle found
bool anchors(std::string &b) {
  static const char *const sys[] = {"/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt",
                                    "/etc/ssl/certs/ca-bundle.crt",       "/etc/ssl/cert.pem",
                                    "/etc/ssl/ca-bundle.pem",             "/usr/local/share/certs/ca-root-nss.crt"};
  std::vector<std::string> fs;
  const char *e = std::getenv("SSL_CERT_FILE");
  if (e != nullptr && *e != '\0') {
    fs.push_back(e);
  } else {
    for (const char *s : sys) fs.push_back(s);
  }
  for (const std::string &f : fs) {
    std::FILE *p = std::fopen(f.c_str(), "rb");
    if (p == nullptr) continue;
    char buf[65536];
    std::size_t n;
    b.clear();
    while ((n = std::fread(buf, 1, sizeof buf, p)) > 0) b.append(buf, n);
    std::fclose(p);
    if (!b.empty()) return true;
  }
  return false;
}
// the reply of one exchange, read whole (head and body)
void bynq(const Url &u, const Opt &o, Ans &a) {
  if (!u.tls) {
    a.err = "noqtis carries https:// only here; give an https:// address";
    return;
  }
  std::string ca;
  if (!anchors(ca)) {
    a.err = "no trust anchors: set SSL_CERT_FILE to a PEM bundle of trusted roots";
    return;
  }
#ifdef _WIN32
  static const bool wsa = [] {
    WSADATA w;
    return WSAStartup(MAKEWORD(2, 2), &w) == 0;
  }();
  (void)wsa;
#endif
  addrinfo hi{}, *ai = nullptr;
  hi.ai_socktype = SOCK_STREAM;
  if (getaddrinfo(u.host.c_str(), u.port.c_str(), &hi, &ai) != 0 || ai == nullptr) {
    a.err = "the host " + u.host + " was not found";
    return;
  }
  Io io{NOSOCK, o.end};
  for (addrinfo *p = ai; p != nullptr && io.s == NOSOCK; p = p->ai_next) {
    sock s = socket(p->ai_family, p->ai_socktype, p->ai_protocol);
    if (s == NOSOCK) continue;
    const Io t{s, o.end};
    if (conn(t, p->ai_addr, static_cast<socklen_t>(p->ai_addrlen))) {
      io.s = s;
    } else {
      sclose(s);
    }
  }
  freeaddrinfo(ai);
  if (io.s == NOSOCK) {
    a.err = "no connection to " + u.host;
    return;
  }
  nqtlio cb{nwr, nrd, &io};
  nqtls *t = nullptr;
  int k = nqtlnew(&t, u.host.c_str(), reinterpret_cast<const uint8_t *>(ca.data()), ca.size(), &cb);
  if (k == NQOK) k = nqtlhs(t);
  if (k != NQOK) {
    a.err = std::string("TLS with ") + u.host + ": " + (t != nullptr ? nqtlwhy(t) : "no client");
    a.tmo = std::chrono::steady_clock::now() >= o.end;
    a.tls = !a.tmo;
    nqtlfree(t);
    sclose(io.s);
    return;
  }
  std::string rq = std::string(o.head ? "HEAD " : "GET ") + u.path + " HTTP/1.1\r\nHost: " + u.host +
                   ((u.port == "443") ? "" : ":" + u.port) +
                   "\r\nAccept-Encoding: identity\r\nConnection: close\r\n";
  for (const auto &x : o.hdr) rq += x.first + ": " + x.second + "\r\n";
  rq += "\r\n";
  k = nqtlwr(t, reinterpret_cast<const uint8_t *>(rq.data()), rq.size());
  std::string raw;
  double got = 0;
  uint8_t buf[16384];
  std::size_t hl = std::string::npos;
  while (k == NQOK) {
    size_t n = 0;
    k = nqtlrd(t, buf, sizeof buf, &n);
    if (k != NQOK || n == 0) break;
    raw.append(reinterpret_cast<char *>(buf), n);
    if (hl == std::string::npos) {
      hl = raw.find("\r\n\r\n");
      if (hl == std::string::npos && raw.size() > 65536) {
        a.err = "the answer's header is longer than 64 KiB";
        break;
      }
    }
    if (hl != std::string::npos && static_cast<double>(raw.size() - hl) > o.max + 65536) {
      a.err = "the answer is larger than the bytes allowed";
      break;
    }
  }
  // a read that ended in an error (a cut without close_notify, a record that
  // fails its check): the body counts only if its own framing says it is
  // whole (Content-Length met, or the last chunk seen) - checked below
  const bool broke = k != NQOK;
  nqtlfree(t);
  sclose(io.s);
  if (!a.err.empty()) return;
  if (hl == std::string::npos) {
    a.err = raw.empty() ? "the server sent nothing" : "the answer ended inside its header";
    a.tmo = std::chrono::steady_clock::now() >= o.end;
    return;
  }
  const std::string head = raw.substr(0, hl);
  std::string body = raw.substr(hl + 4);
  if (head.compare(0, 5, "HTTP/") != 0 || head.size() < 12) {
    a.err = "the answer is not HTTP";
    return;
  }
  a.code = std::atoi(head.c_str() + 9);
  long long len = -1;
  bool chunked = false;
  std::size_t at = head.find("\r\n");
  while (at != std::string::npos && at < head.size()) {
    const std::size_t e = head.find("\r\n", at + 2);
    const std::string l = head.substr(at + 2, e == std::string::npos ? std::string::npos : e - at - 2);
    at = e;
    const std::size_t c = l.find(':');
    if (c == std::string::npos) continue;
    std::string key = l.substr(0, c), v = l.substr(c + 1);
    for (char &ch : key) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    while (!v.empty() && (v[0] == ' ' || v[0] == '\t')) v.erase(0, 1);
    if (key == "location") a.loc = v;
    if (key == "retry-after") a.after = v;
    if (key == "content-length") {
      // digits only, and two different lengths are a malformed answer
      long long n = 0;
      bool ok = !v.empty();
      for (char ch : v) {
        if (ch < '0' || ch > '9' || n > 1000000000000000LL) {
          ok = false;
          break;
        }
        n = n * 10 + (ch - '0');
      }
      if (!ok || (len >= 0 && n != len)) {
        a.err = "the answer's Content-Length is not one number";
        return;
      }
      len = n;
    }
    if (key == "transfer-encoding" && v.find("chunked") != std::string::npos) chunked = true;
  }
  if (o.head || a.code == 204 || a.code == 304) body.clear();
  if (chunked && !body.empty()) {
    std::string out;
    const int u = unchunk(body, out);
    if (u != 0) {
      a.err = u == 1 ? "the chunked answer is cut short" : "the chunked answer is malformed";
      return;
    }
    body.swap(out);
  } else if (len >= 0 && !o.head) {
    if (static_cast<long long>(body.size()) < len) {
      a.err = "the answer is shorter than its Content-Length";
      a.tmo = std::chrono::steady_clock::now() >= o.end;
      return;
    }
    body.resize(static_cast<std::size_t>(len));
  } else if (broke && !o.head && a.code != 204 && a.code != 304) {
    // delimited only by the end of the connection, and that end was not clean
    a.err = "the connection broke before the answer ended";
    a.tmo = std::chrono::steady_clock::now() >= o.end;
    return;
  }
  sink(a, o, body.data(), body.size(), got);
}
#endif

std::string transports() {
  std::string s;
#ifdef CLAB_NOQTIS
  s = "noqtis";
#endif
  if (curl().ok) s += s.empty() ? "curl" : " curl";
  return s;
}

// one request of a client, its redirects followed
Val fetch(const Val &q) {
  Val a;
  std::string url = el(q, "url").s;
  put(a, "url", vs(url));
  Opt o;
  o.wait = num(el(q, "wait"), 60);
  o.max = num(el(q, "max"), 67108864.0);
  o.head = el(q, "head").t == Val::BOOL && el(q, "head").b;
  const Val &h = el(q, "hdr");
  for (std::size_t i = 0; i < h.k.size(); ++i) o.hdr.emplace_back(h.k[i], h.a[i].s);
  const int hops = static_cast<int>(num(el(q, "redir"), 5));
  o.end = std::chrono::steady_clock::now() + std::chrono::milliseconds(static_cast<long long>(o.wait * 1000));
  const char *pick = std::getenv("CRIMLAB_TRANSPORT");
  const std::string have = transports(), want = pick == nullptr ? "" : pick;
  if (have.empty()) {
    put(a, "err", vs(NOHTTPS));
    put(a, "nohttps", vb(true));
    return a;
  }
  const bool usenq = have.compare(0, 6, "noqtis") == 0 && want != "curl";
  if (!want.empty() && have.find(want) == std::string::npos) {
    put(a, "err", vs("CRIMLAB_TRANSPORT names " + want + ", which this build does not have (it has " + have + ")"));
    return a;
  }
  const Val &dv = el(q, "dest");
  Ans r;
  Url u0;
  if (!parse(url, u0)) {
    put(a, "err", vs("not an address the transport can ask: " + url));
    return a;
  }
  for (int hop = 0;; ++hop) {
    Url u;
    parse(url, u);
    r = Ans();
    if (dv.t == Val::STR) {
      o.dest = wfopenx(dv.s.c_str());
      if (o.dest == nullptr) {
        r.err = "cannot open destfile '" + dv.s + "'";
        break;
      }
    }
#ifdef CLAB_NOQTIS
    if (usenq) {
      bynq(u, o, r);
      // a server noqtis cannot speak to (TLS 1.2 only): libcurl, when it
      // is there and the transport was not named
      if (r.tls && want.empty() && curl().ok) {
        if (o.dest != nullptr) std::rewind(o.dest);
        r = Ans();
        bycurl(url, u, o, r);
      }
    } else {
      bycurl(url, u, o, r);
    }
#else
    (void)usenq;
    bycurl(url, u, o, r);
#endif
    if (o.dest != nullptr) {
      std::fclose(o.dest);
      o.dest = nullptr;
    }
    const bool re = r.err.empty() && r.code >= 300 && r.code < 400 && r.code != 304 && !r.loc.empty();
    if (!re || hops <= 0) break;
    const std::string nx = resolve(url, r.loc);
    Url v;
    if (hop >= hops) {
      r = Ans();
      r.err = "more than " + std::to_string(hops) + " redirects";
      break;
    }
    if (!parse(nx, v) || (u.tls && !v.tls)) {
      r = Ans();
      r.err = "a redirect from https:// to " + nx + " refused";
      break;
    }
    if (!samehost(u.host, v.host)) {
      r = Ans();
      r.err = "a redirect to another server refused: " + nx;
      break;
    }
    url = nx;
  }
  if (r.code > 0) put(a, "code", vn(r.code));
  if (dv.t != Val::STR && !r.body.empty()) put(a, "body", vs(r.body));
  if (!r.loc.empty()) put(a, "loc", vs(r.loc));
  if (!r.after.empty()) put(a, "after", vs(r.after));
  if (!r.err.empty()) put(a, "err", vs(r.err));
  if (r.tmo) put(a, "tmo", vb(true));
  if (r.tls) put(a, "fatal", vb(true));
  return a;
}

// a saved answer: the file's bytes as the body, or copied to dest
Val saved(const Val &q, const char *path) {
  Val a;
  std::FILE *f = std::fopen(path, "rb");
  if (f == nullptr) {
    put(a, "err", vs(std::string("cannot open the saved answer ") + path));
    return a;
  }
  std::string b;
  char buf[65536];
  std::size_t n;
  while ((n = std::fread(buf, 1, sizeof buf, f)) > 0) b.append(buf, n);
  std::fclose(f);
  const Val &dv = el(q, "dest");
  if (dv.t == Val::STR) {
    std::FILE *o = wfopenx(dv.s.c_str());
    if (o == nullptr || std::fwrite(b.data(), 1, b.size(), o) != b.size()) {
      if (o != nullptr) std::fclose(o);
      put(a, "err", vs("cannot open destfile '" + dv.s + "'"));
      return a;
    }
    std::fclose(o);
  } else {
    put(a, "body", vs(b));
  }
  put(a, "code", vn(200));
  return a;
}

int call(const char *fn, const std::string &in, std::string &out) {
  std::vector<char> b(1 << 16);
  int need = 0;
  int rc = clab_jrun(fn, in.c_str(), b.data(), static_cast<int>(b.size()), &need);
  if (rc == CLAB_ESIZE && need > 0) {
    b.resize(static_cast<std::size_t>(need));
    rc = clab_jrun(fn, in.c_str(), b.data(), need, &need);
  }
  out = b.data();
  return rc;
}

}  // namespace

// The client fn with its arguments args (a JSON object), its requests
// answered from the n files of from in order, then by get(user, request)
// (an answer malloc'd, which this frees) when get is given, else fetched;
// *out (malloc'd: free() it) the result or the refusal, as clab_jrun()
// gives it.
extern "C" int clab_wrun(const char *fn, const char *args, const char *const *from, int n,
                         char *(*get)(void *, const char *), void *user, char **out) {
  Val in;
  std::string a = args == nullptr ? "{}" : args, r;
  int rc = CLAB_OK;
  if (!clabj::Parser(a.data(), a.size()).doc(in) || in.t != Val::OBJ) {
    r = std::string(fn) + ": the arguments are not one JSON object.";
    rc = CLAB_EARG;
  }
  std::size_t ri = in.k.size();
  for (std::size_t i = 0; i < in.k.size(); ++i) {
    if (in.k[i] == "resp") ri = i;
  }
  if (ri == in.k.size()) {
    Val e;
    e.t = Val::ARR;
    put(in, "resp", e);
  }
  int used = 0;
  for (int step = 0; rc == CLAB_OK; ++step) {
    std::string q;
    clabj::wval(q, in);
    rc = call(fn, q, r);
    if (rc != CLAB_OK) break;
    // a result is parsed only when it is a request: a table of millions of
    // cells (odtab()) is not read back into a value a cell
    if (r.compare(0, 8, "{\"_req\":") != 0) break;
    Val v;
    clabj::Parser(r.data(), r.size()).doc(v);
    const Val &rq = el(v, "_req");
    if (v.k.size() != 1 || rq.t != Val::OBJ) break;
    if (step > 10000) {
      r = std::string(fn) + ": more than 10000 requests.";
      rc = CLAB_EARG;
      break;
    }
    const double p = num(el(rq, "pause"), 0);
    Val ans;
    if (used < n) {
      ans = saved(rq, from[used++]);
    } else {
#ifndef __wasi__
      if (p > 0) std::this_thread::sleep_for(std::chrono::milliseconds(static_cast<long long>(p * 1000)));
#else
      (void)p;  // note: no sleep in WebAssembly; the host fetch paces itself
#endif
      if (get != nullptr) {
        std::string qs;
        clabj::wval(qs, rq);
        char *g = get(user, qs.c_str());
        const std::string gs = g == nullptr ? std::string() : std::string(g);
        std::free(g);
        if (!clabj::Parser(gs.data(), gs.size()).doc(ans) || ans.t != Val::OBJ) {
          ans = Val();
          put(ans, "err", vs("the fetch function gave no answer object"));
        }
      } else {
        ans = fetch(rq);
      }
    }
    for (std::size_t i = 0; i < in.k.size(); ++i) {
      if (in.k[i] == "resp") in.a[i].a.push_back(ans);
    }
  }
  *out = static_cast<char *>(std::malloc(r.size() + 1));
  if (*out != nullptr) std::memcpy(*out, r.c_str(), r.size() + 1);
  return rc;
}

// The transports this build has ("noqtis", "curl", "noqtis curl"), or "".
extern "C" const char *clab_wtrans(void) {
  static const std::string s = transports();
  return s.c_str();
}

// One request (a JSON object, as a client gives it) fetched: its answer.
extern "C" char *clab_wfetch(const char *req) {
  Val q;
  std::string s = req == nullptr ? "" : req, r;
  if (clabj::Parser(s.data(), s.size()).doc(q) && q.t == Val::OBJ) clabj::wval(r, fetch(q));
  char *o = static_cast<char *>(std::malloc(r.size() + 1));
  if (o != nullptr) std::memcpy(o, r.c_str(), r.size() + 1);
  return o;
}
