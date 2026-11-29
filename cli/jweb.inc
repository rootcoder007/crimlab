// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The network clients of the R package (R/src.R, R/odat.R, R/fbi.R,
// R/upd.R): the requests each one makes and the reading of the answers,
// with no network code here. A client is called with its R arguments and
// `resp`, the answers received so far, in order. When it needs one more,
// its result is {"_req": request}; the caller fetches it (the command
// line through cli/web.cpp, each binding through its standard library),
// appends the answer to `resp` and calls again. A request is an object:
//   url    the address (https://, or http:// when the caller gave one)
//   hdr    the header lines to send (User-Agent always; X-Api-Key for
//          fbiget()), an object of strings
//   wait   seconds for the whole request
//   max    the most bytes of the body kept (for a dest: written)
//   redir  the most redirects followed, each to the same host (0: none)
//   head   true: a HEAD request (updchk())
//   dest   a file to write the body to, instead of returning it
//   pause  seconds to wait before sending it (a retry, as R waits)
//   mask   a secret the answer's messages must not show (fbiget()'s key)
// An answer is an object: url (the request's, checked when given), code
// (the HTTP status, 0 when none came), body (the text, for a request
// without dest), loc and after (the Location and Retry-After headers),
// err (the transport's reason, when it failed), tmo (true when it timed
// out), fatal (true: a failure not to try again, a refused TLS handshake)
// and nohttps (true: the build has no transport). file:// addresses are read here, not asked for. Retries,
// their pauses and the words of every refusal are those of R
// (.odone(), .odwhy(), .fbiwhy()). R itself keeps its own transport
// (download.file(), url(), curlGetHeaders()); the reference rows in
// cli/test.tsv hold R's results for the same saved answers.
namespace web {

bool utf8ok(const std::string &s) {
  return s.size() <= static_cast<std::size_t>(INT_MAX) && clab_utf8ok(s.data(), sat<int>(s.size())) == 1;
}

#define WEBUA "crimlab/" CLAB_VERSION " (+https://crimlab.dev)"

// a value or the only value of an array of one, as R reads a vector of one
const Val &v1(const Val &v) { return v.t == Val::ARR && v.a.size() == 1 ? v.a[0] : v; }

// .rlstr(): one non-empty string
bool rlstr(Ctx &c, const Val &o, const char *nm, std::string &s) {
  const Val &v = v1(o);
  if (v.t != Val::STR || v.s.empty() || !utf8ok(v.s)) return ckstop(c, "`%s` must be one non-empty string", nm);
  s = v.s;
  return true;
}

bool hasws(const std::string &s) {
  for (char ch : s) {
    if (ch == ' ' || (ch >= '\t' && ch <= '\r')) return true;
  }
  return false;
}
bool pre(const std::string &s, const char *p) { return s.compare(0, std::strlen(p), p) == 0; }

// .srweb(): one http:// or https:// address (file:// too with file), its
// trailing slashes dropped
bool srweb(Ctx &c, const Val &o, const char *nm, bool file, std::string &s) {
  const Val &v = v1(o);
  bool ok = v.t == Val::STR && utf8ok(v.s) && !hasws(v.s);
  std::size_t at = 0;
  if (ok) at = pre(v.s, "https://") ? 8 : pre(v.s, "http://") ? 7 : file && pre(v.s, "file://") ? 7 : 0;
  if (!ok || at == 0 || v.s.size() <= at) {
    return ckstop(c, "`%s` must be one address starting with http:// or https://", nm);
  }
  s = v.s;
  while (!s.empty() && s.back() == '/') s.pop_back();
  return true;
}

// sub("^(https?://[^/]*).*$", "\\1", url)
std::string host(const std::string &u) {
  const std::size_t at = pre(u, "https://") ? 8 : pre(u, "http://") ? 7 : 0;
  if (at == 0) return u;
  return u.substr(0, u.find('/', at));
}

// utils::URLencode(x, reserved = TRUE)
std::string enc(const std::string &s) {
  std::string o;
  for (unsigned char ch : s) {
    if (std::isalnum(ch) || ch == '-' || ch == '.' || ch == '_' || ch == '~') {
      o += static_cast<char>(ch);
    } else {
      char b[4];
      std::snprintf(b, sizeof b, "%%%02X", ch);
      o += b;
    }
  }
  return o;
}

// format(x, scientific = FALSE): 7 significant digits, no exponent
std::string rnum(double x) {
  char b[400];
  if (x == std::floor(x) && std::fabs(x) < 1e15) {
    std::snprintf(b, sizeof b, "%.0f", x);
    return b;
  }
  std::snprintf(b, sizeof b, "%.6e", x);
  const int e = std::atoi(std::strchr(b, 'e') + 1);
  std::snprintf(b, sizeof b, "%.*f", std::max(0, 6 - e), x);
  std::string s = b;
  if (s.find('.') != std::string::npos) {
    while (s.back() == '0') s.pop_back();
    if (s.back() == '.') s.pop_back();
  }
  return s;
}

// .srchr(): a string, a number as text, else NA (null)
Val chr(const Val &o) {
  if (o.t == Val::STR) return o;
  if (o.t == Val::NUM) return vstr(rnum(o.n));
  return Val();
}

// as.numeric() of one value (a string read as R reads it), else NA
double dbl1(const Val &o) {
  if (o.t == Val::NUM) return o.n;
  if (o.t == Val::BOOL) return o.b ? 1 : 0;
  if (o.t == Val::STR) {
    std::string s = o.s;
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
    std::size_t b = 0;
    while (b < s.size() && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    s.erase(0, b);
    if (s.empty()) return clabj::NA;
    char *e = nullptr;
    const double x = std::strtod(s.c_str(), &e);
    if (e != s.c_str() + s.size()) return clabj::NA;
    return x;
  }
  return clabj::NA;
}
// a list's element by name (R's x[[k]] on a named list): null when absent
const Val &el(const Val &o, const char *k) {
  if (o.t != Val::OBJ) return nul;
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == k) return o.a[i];
  }
  return nul;
}
bool islist(const Val &o) { return o.t == Val::OBJ || o.t == Val::ARR; }
// Filter(is.list, x): the elements that are lists
std::vector<const Val *> lists(const Val &o) {
  std::vector<const Val *> r;
  if (!islist(o)) return r;
  for (const Val &e : o.a) {
    if (islist(e)) r.push_back(&e);
  }
  return r;
}
Val strcol(const std::vector<Val> &x) {
  Val v = varr();
  v.a = x;
  return v;
}

// a whole file into b
bool slurpf(const std::string &p, std::string &b) {
  std::ifstream f(p, std::ios::binary);
  if (!f) return false;
  f.seekg(0, std::ios::end);
  const std::streamoff n = f.tellg();
  if (n < 0) return false;
  f.seekg(0, std::ios::beg);
  b.resize(static_cast<std::size_t>(n));
  if (n > 0) f.read(&b[0], static_cast<std::streamsize>(n));
  return static_cast<bool>(f);
}

// ---- requests and answers ------------------------------------------------

Val req(const std::string &url, double wait, double max) {
  Val q = vobj();
  put(q, "url", vstr(url));
  Val h = vobj();
  put(h, "User-Agent", vstr(WEBUA));
  put(q, "hdr", h);
  put(q, "wait", vnum(wait));
  put(q, "max", vnum(max));
  put(q, "redir", vnum(5));
  return q;
}
void set(Val &o, const char *k, Val v) {
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == k) {
      o.a[i] = std::move(v);
      return;
    }
  }
  put(o, k, std::move(v));
}
const double JMAX = 67108864.0;    // 64 MiB: the largest JSON answer kept
const double FMAX = 2147483647.0;  // the largest file .odhash() can check

int rcode(const Val &r) { return sat<int>(dbl1(el(r, "code"))); }
std::string rstr(const Val &r, const char *k) {
  const Val &v = el(r, k);
  return v.t == Val::STR ? v.s : std::string();
}
bool rok(const Val &r) { return rstr(r, "err").empty() && rcode(r) >= 200 && rcode(r) < 300; }

struct Web {
  Ctx &c;
  Val &out;
  const Val *rs = nullptr;
  std::size_t k = 0;
  std::map<int, Val> local;  // the answers of file:// requests (stable)
  Web(Ctx &cx, Val &o) : c(cx), out(o) {}
  bool stored() const { return rs != nullptr && k < rs->a.size(); }
  bool init() {
    const Val &r = c["resp"];
    if (r.t == Val::NUL) return true;
    bool ok = r.t == Val::ARR;
    for (std::size_t i = 0; ok && i < r.a.size(); ++i) ok = r.a[i].t == Val::OBJ;
    if (!ok) return ckstop(c, "`resp` must be an array of answers, each an object");
    rs = &r;
    return true;
  }
  // 1: the answer is in r; 0: the request is the result; -1: refused
  int ask(const Val &q, const Val *&r) {
    const std::string u = el(q, "url").s;
    if (pre(u, "file://")) return file(q, u.substr(7), r);
    if (rs != nullptr && k < rs->a.size()) {
      r = &rs->a[k++];
      // a transport that is not there: the one refusal, never retried
      const Val &nh = el(*r, "nohttps");
      if (nh.t == Val::BOOL && nh.b) {
        ckstop(c, "built without HTTPS support: install noqtis and rebuild, or pass a saved response");
        return -1;
      }
      const Val &ru = el(*r, "url");
      if (ru.t == Val::STR && ru.s != u) {
        ckstop(c, "answer %d of `resp` is to %s, not to %s", sat<int>(k), ru.s.c_str(), u.c_str());
        return -1;
      }
      return 1;
    }
    out = vobj();
    put(out, "_req", q);
    return 0;
  }
  // a file:// address, read (or copied to dest) as download.file() does
  int file(const Val &q, const std::string &p, const Val *&r) {
    Val &a = local[sat<int>(local.size())];
    a = vobj();
    std::string b;
    if (!slurpf(p, b)) {
      put(a, "err", vstr("cannot open file '" + p + "': it cannot be read"));
    } else if (el(q, "dest").t == Val::STR) {
      std::ofstream o(el(q, "dest").s, std::ios::binary);
      o.write(b.data(), static_cast<std::streamsize>(b.size()));
      if (!o) {
        put(a, "err", vstr("cannot open destfile '" + el(q, "dest").s + "'"));
      } else {
        put(a, "code", vnum(200));
      }
    } else {
      put(a, "code", vnum(200));
      put(a, "body", vstr(b));
    }
    r = &a;
    return 1;
  }
};

#define ASK(x)                       \
  do {                               \
    const int s_ = (x);              \
    if (s_ < 0) return false;        \
    if (s_ == 0) return true;        \
  } while (0)

// format(wait) of R's message
std::string wfmt(double w) { return rnum(w); }

// .odwhy(): the words for a failed answer r
std::string why(const Val &r, const std::string &url, const std::string &what, double wait) {
  const std::string h = host(url), m = rstr(r, "err");
  const int st = rcode(r);
  char b[1200];
  if (el(r, "tmo").t == Val::BOOL && el(r, "tmo").b) {
    std::snprintf(b, sizeof b, "%s did not answer within %s seconds; try again later", h.c_str(),
                  wfmt(wait).c_str());
  } else if (st == 404) {
    std::snprintf(b, sizeof b, "%s does not serve %s (404) at %s", h.c_str(), what.c_str(), url.c_str());
  } else if (st == 403) {
    std::snprintf(b, sizeof b, "%s refused %s (403); update crimlab or try later", h.c_str(), what.c_str());
  } else if (st == 410) {
    std::snprintf(b, sizeof b, "%s does not serve %s (410): its publisher's terms do not allow it", h.c_str(),
                  what.c_str());
  } else if (st == 429) {
    std::snprintf(b, sizeof b, "%s has had too many requests; wait a minute", h.c_str());
  } else if (st >= 500 && st < 600) {
    std::snprintf(b, sizeof b, "%s is unavailable (%d); try again in a few minutes", h.c_str(), st);
  } else {
    std::string why = m;
    if (why.empty() && st > 0) why = "HTTP status was '" + std::to_string(st) + "'";
    if (why.empty()) why = "no reason given";
    std::snprintf(b, sizeof b, "%s could not be downloaded from %s (%s)", what.c_str(), h.c_str(),
                  why.c_str());
  }
  return b;
}

// .odpause(): before try i + 1, min(60, 2^(i - 1)) seconds times a uniform
// draw from 0.5 to 1, at least Retry-After (to 600) after a 429 or 503
double pause(int i, const Val &r) {
  // note: a xorshift draw seeded by the clock; R draws runif(1) outside its seed
  static std::uint64_t g = static_cast<std::uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count()) | 1u;
  g ^= g << 13;
  g ^= g >> 7;
  g ^= g << 17;
  const double u = static_cast<double>(g >> 11) / 9007199254740992.0;
  double w = std::min(60.0, std::ldexp(1.0, i - 1)) * (0.5 + u / 2);
  const int st = rcode(r);
  const double a = dbl1(el(r, "after"));
  if ((st == 429 || st == 503) && std::isfinite(a)) w = std::max(w, std::min(a, 600.0));
  return w;
}

// .odone(): the request q, tried six times at most as R tries it (again
// after no answer, a 429 or a 5xx); 1 with the answer in r
int odone(Web &w, Val q, const std::string &what, double wait, const Val *&r) {
  const std::string url = el(q, "url").s;
  const bool webu = pre(url, "http://") || pre(url, "https://");
  for (int i = 1;; ++i) {
    const int s = w.ask(q, r);
    if (s <= 0) return s;
    if (rok(*r)) return 1;
    const int st = rcode(*r);
    // an answer marked fatal (a TLS handshake the server refused) is final
    const Val &fa = el(*r, "fatal");
    const bool again = webu && !(fa.t == Val::BOOL && fa.b) && (st == 0 || st == 429 || (st >= 500 && st < 600));
    if (i == 6 || !again) {
      std::string m = why(*r, url, what, wait);
      if (i > 1) m += "; stopped after " + std::to_string(i) + " attempts";
      ckstop(w.c, "%s", m.c_str());
      return -1;
    }
    set(q, "pause", vnum(pause(i, *r)));
  }
}

// a JSON text into v, as R's .odjson() reads it (10000 levels at most)
bool pjson(const std::string &s, Val &v) {
  v = Val();
  ValB b(v);
  return clabj::Parser(s.data(), s.size()).run(b, 10000);
}

// .srjson(): the JSON answer to url
int srjson(Web &w, const std::string &url, const std::string &what, Val &v) {
  const Val *r = nullptr;
  const int s = odone(w, req(url, 60, JMAX), what, 60, r);
  if (s <= 0) return s;
  if (!pjson(rstr(*r, "body"), v)) {
    ckstop(w.c, "%s answered %s with something that is not JSON", host(url).c_str(), what.c_str());
    return -1;
  }
  return 1;
}

// .srckan(): a CKAN answer's result
int srckan(Web &w, const std::string &url, const std::string &what, Val &res) {
  Val r;
  const int s = srjson(w, url, what, r);
  if (s <= 0) return s;
  const Val &ok = el(r, "success");
  if (r.t != Val::OBJ || ok.t != Val::BOOL || !ok.b || !islist(el(r, "result"))) {
    ckstop(w.c, "%s did not find %s", host(url).c_str(), what.c_str());
    return -1;
  }
  res = el(r, "result");
  return 1;
}

}  // namespace web

namespace web {

// ---- CKAN, Socrata, ArcGIS, Statistics Canada (R/src.R) -------------------

// ckanres(portal, id)
bool ckanres1(Ctx &c, Web &w, const std::string &portal, const std::string &id, Val &tab) {
  Val res;
  ASK(srckan(w, portal + "/api/3/action/package_show?id=" + enc(id), "the dataset `" + id + "`", res));
  std::vector<Val> nm, fo, ur, mo;
  Val by = varr();
  for (const Val *x : lists(el(res, "resources"))) {
    nm.push_back(chr(el(*x, "name")));
    fo.push_back(chr(el(*x, "format")));
    ur.push_back(chr(el(*x, "url")));
    const Val lm = chr(el(*x, "last_modified"));
    mo.push_back(lm.t == Val::NUL ? chr(el(*x, "created")) : lm);
    const Val sz = chr(el(*x, "size"));
    by.a.push_back(vnum(sz.t == Val::STR ? dbl1(sz) : clabj::NA));
  }
  Frame f;
  f.add("name", strcol(nm));
  f.add("format", strcol(fo));
  f.add("url", strcol(ur));
  f.add("modified", strcol(mo));
  f.add("bytes", by);
  tab = f.o;
  (void)c;
  return true;
}
// the result is out when the table is complete, else out holds the request
bool done(const Val &out) { return out.t != Val::OBJ || out.k.size() != 1 || out.k[0] != "_req"; }

bool ckanres(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  std::string portal, id;
  CK(srweb(c, c["portal"], "portal", false, portal));
  CK(rlstr(c, c["id"], "id", id));
  Val t;
  CK(ckanres1(c, w, portal, id, t));
  if (done(out)) out = t;
  return true;
}

// .srwhole(): a whole number from 1 to hi
bool srwhole(const Val &o, double hi, double &v) {
  const Val &x = v1(o);
  v = x.t == Val::NUM ? x.n : clabj::NaN;
  return std::isfinite(v) && v >= 1 && v <= hi && v == std::floor(v);
}

bool ckanls(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  std::string portal, q;
  CK(srweb(c, c["portal"], "portal", false, portal));
  CK(rlstr(c, c["q"], "q", q));
  double rows = 50;
  if (c.has("rows") && !srwhole(c["rows"], 1000, rows)) {
    return ckstop(c, "`rows` must be a whole number from 1 to 1000");
  }
  Val res;
  ASK(srckan(w, portal + "/api/3/action/package_search?q=" + enc(q) + "&rows=" + std::to_string(sat<int>(rows)),
             "the search", res));
  std::vector<Val> id, ti, li;
  Val nf = varr();
  for (const Val *x : lists(el(res, "results"))) {
    id.push_back(chr(el(*x, "name")));
    ti.push_back(chr(el(*x, "title")));
    const Val &r = el(*x, "resources");
    // length(): of a list its items, of one value 1, of null 0
    nf.a.push_back(vnum(islist(r) ? static_cast<double>(r.a.size()) : r.t == Val::NUL ? 0 : 1));
    li.push_back(chr(el(*x, "license_title")));
  }
  Frame f;
  f.add("id", strcol(id));
  f.add("title", strcol(ti));
  f.add("files", nf);
  f.add("licence", strcol(li));
  out = f.o;
  return true;
}

// .srhost(): a bare host name as https://host
Val srhost(const Val &o) {
  const Val &v = v1(o);
  if (v.t == Val::STR && !pre(v.s, "http://") && !pre(v.s, "https://")) return vstr("https://" + v.s);
  return o;
}

// one element as a list of one, or NA
Val unb(const std::vector<Val> &x) { return x.size() == 1 ? x[0] : strcol(x); }

bool socres1(Ctx &c, Web &w, const Val &domain, const Val &idv, Val &res) {
  std::string base, id;
  CK(srweb(c, srhost(domain), "domain", false, base));
  CK(rlstr(c, idv, "id", id));
  bool ok = id.size() == 9 && id[4] == '-';
  for (std::size_t i = 0; ok && i < 9; ++i) {
    ok = i == 4 || std::isdigit(static_cast<unsigned char>(id[i])) || (id[i] >= 'a' && id[i] <= 'z');
  }
  if (!ok) return ckstop(c, "`id` must be a Socrata identifier, such as \"ijzp-q8t2\"");
  Val m;
  ASK(srjson(w, base + "/api/views/" + id + ".json", "the dataset `" + id + "`", m));
  const Val mid = chr(el(m, "id"));
  if (m.t != Val::OBJ || mid.t != Val::STR || mid.s != id) {
    return ckstop(c, "%s did not describe the dataset `%s`", base.c_str(), id.c_str());
  }
  std::vector<Val> cols;
  for (const Val *x : lists(el(m, "columns"))) cols.push_back(chr(el(*x, "name")));
  const Val &u = el(m, "rowsUpdatedAt");
  const double up = u.t == Val::ARR ? (u.a.size() == 1 ? dbl1(u.a[0]) : clabj::NA) : dbl1(u);
  res = vobj();
  put(res, "name", chr(el(m, "name")));
  put(res, "url", vstr(base + "/api/views/" + id + "/rows.csv?accessType=DOWNLOAD"));
  put(res, "columns", unb(cols));
  put(res, "updated", vnum(up));
  return true;
}

bool socres(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  Val r;
  CK(socres1(c, w, c["domain"], c["id"], r));
  if (done(out)) out = r;
  return true;
}

bool arcres1(Ctx &c, Web &w, const Val &lv, Val &res) {
  std::string layer;
  CK(srweb(c, lv, "layer", false, layer));
  // /(FeatureServer|MapServer)/[0-9]+$
  std::size_t d = layer.size();
  while (d > 0 && std::isdigit(static_cast<unsigned char>(layer[d - 1]))) --d;
  const std::string head = layer.substr(0, d);
  auto ends = [&](const char *t) {
    const std::size_t n = std::strlen(t);
    return head.size() >= n && head.compare(head.size() - n, n, t) == 0;
  };
  if (d == layer.size() || !(ends("/FeatureServer/") || ends("/MapServer/"))) {
    return ckstop(c, "`layer` must end in a layer number, as .../FeatureServer/0");
  }
  Val m, n;
  ASK(srjson(w, layer + "?f=json", "the layer", m));
  if (!islist(m) || el(m, "error").t != Val::NUL || el(m, "name").t == Val::NUL) {
    return ckstop(c, "%s did not describe a layer", layer.c_str());
  }
  ASK(srjson(w, layer + "/query?where=1%3D1&returnCountOnly=true&f=json", "the layer's row count", n));
  std::vector<Val> cols;
  for (const Val *x : lists(el(m, "fields"))) cols.push_back(chr(el(*x, "name")));
  const Val &ed = el(m, "editingInfo");
  res = vobj();
  put(res, "name", chr(el(m, "name")));
  put(res, "url", vstr(layer + "/query?where=1%3D1&outFields=*&f=geojson"));
  put(res, "columns", unb(cols));
  put(res, "updated", vnum(islist(ed) ? dbl1(el(ed, "lastEditDate")) / 1000 : clabj::NA));
  put(res, "rows", vnum(islist(n) ? dbl1(el(n, "count")) : clabj::NA));
  put(res, "max", vnum(dbl1(el(m, "maxRecordCount"))));
  return true;
}

bool arcres(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  Val r;
  CK(arcres1(c, w, c["layer"], r));
  if (done(out)) out = r;
  return true;
}

// scres(pid, lang): the address of a table's zipped CSV file
bool scres1(Ctx &c, Web &w, const Val &pv, int lang, std::string &u) {
  Val p = v1(pv);
  if (p.t == Val::NUM && std::isfinite(p.n)) p = vstr(rnum(p.n));
  std::string pid;
  CK(rlstr(c, p, "pid", pid));
  pid.erase(std::remove(pid.begin(), pid.end(), '-'), pid.end());
  bool ok = pid.size() == 8 || pid.size() == 10;
  for (char ch : pid) ok = ok && std::isdigit(static_cast<unsigned char>(ch));
  if (!ok) return ckstop(c, "`pid` must be a table number of eight digits, such as \"35100177\"");
  pid.resize(8);
  Val r;
  ASK(srjson(w,
             "https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/" + pid + (lang ? "/fr" : "/en"),
             "the table `" + pid + "`", r));
  const Val st = chr(el(r, "status")), ob = chr(el(r, "object"));
  if (!islist(r) || st.t != Val::STR || st.s != "SUCCESS" || ob.t != Val::STR || !pre(ob.s, "https://")) {
    return ckstop(c, "Statistics Canada did not find the table `%s`", pid.c_str());
  }
  u = ob.s;
  return true;
}

bool scres(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  int lang = 0;
  CK(ckarg(c, "lang", {"en", "fr"}, lang));
  std::string u;
  CK(scres1(c, w, c["pid"], lang, u));
  if (done(out)) out = vstr(u);
  return true;
}

// ---- srcls() and srcurl() ----------------------------------------------

#define TPS "https://services.arcgis.com/S9th0jAJ7bqgIRjw/arcgis/rest/services"
#define TOR "https://ckan0.cf.opendata.inter.prod-toronto.ca"
#define ONT "https://data.ontario.ca"
#define SCA "https://www150.statcan.gc.ca"
#define ES "https://ec.europa.eu/eurostat/api/dissemination/sdmx/2.1/data/"
#define TP "Toronto Police Service"
#define SG "Ontario Ministry of the Solicitor General"
#define ST "Statistics Canada"
#define NY "New York City Police Department"
#define CH "Chicago Police Department"
// .srtab of R/src.R, row by row: key, publisher, what, kind, portal, id
const char *const srtab[][6] = {
    {"tps-mci", TP, "Major crime indicators",
     "arcgis", TPS, "Major_Crime_Indicators_Open_Data"},
    {"tps-homicides", TP, "Homicides",
     "arcgis", TPS, "Homicides_Open_Data_ASR_RC_TBL_002"},
    {"tps-shootings", TP, "Shootings and firearm discharges",
     "arcgis", TPS, "Shooting_and_Firearm_Discharges_Open_Data"},
    {"tps-rates", TP, "Neighbourhood crime rates",
     "arcgis", TPS, "Neighbourhood_Crime_Rates_Open_Data"},
    {"tps-uof", TP, "Race-based data: use of force",
     "arcgis", TPS, "RBDC_UOF_TBL_001"},
    {"tps-arrests", TP, "Race-based data: arrests and strip searches",
     "arcgis", TPS, "RBDC_ARR_TBL_001"},
    {"tps-mha", TP, "Mental Health Act apprehensions",
     "arcgis", TPS, "Mental_Health_Act_Apprehensions_Open_Data"},
    {"toronto-asr-crimes", "City of Toronto", "Police annual statistical report: reported crimes",
     "ckan", TOR, "police-annual-statistical-report-reported-crimes"},
    {"toronto-asr-arrests", "City of Toronto", "Police annual statistical report: arrested and charged persons",
     "ckan", TOR, "police-annual-statistical-report-arrested-and-charged-persons"},
    {"montreal-crimes", "Ville de Montreal", "Criminal acts (actes criminels)",
     "ckan", "https://donnees.montreal.ca", "actes-criminels"},
    {"siu-reports", "Special Investigations Unit of Ontario", "Director's reports, one page each (ovrget())",
     "page", "https://www.siu.on.ca/en/directors_reports.php", ""},
    {"vpd-crime", "Vancouver Police Department", "Crime data, behind a form that accepts its terms",
     "page", "https://geodash.vpd.ca/opendata/", ""},
    {"ontario-jahn", SG, "Jahn settlement: data on people in custody",
     "ckan", ONT, "jahn-settlement-data-inmates-ontario"},
    {"ontario-uof", SG, "Use of force in correctional institutions",
     "ckan", ONT, "use-of-force-in-correctional-institutions"},
    {"ontario-supervision", SG, "Profile of people under correctional supervision",
     "ckan", ONT, "people-under-correctional-supervision"},
    {"statcan-crime", ST, "Incident-based crime statistics, by detailed violations",
     "statcan", SCA, "35100177"},
    {"statcan-csi", ST, "Crime severity index and weighted clearance rates",
     "statcan", SCA, "35100026"},
    {"statcan-homicide", ST, "Homicide victims: number and rate",
     "statcan", SCA, "35100068"},
    {"statcan-hate", ST, "Police-reported hate crime",
     "statcan", SCA, "35100191"},
    {"statcan-courts", ST, "Adult criminal courts: cases and charges by type of decision",
     "statcan", SCA, "35100027"},
    {"statcan-admissions", ST, "Adult admissions to correctional services",
     "statcan", SCA, "35100014"},
    {"statcan-custody", ST, "Average counts of adults in correctional programs",
     "statcan", SCA, "35100154"},
    {"nypd-complaints", NY, "Complaints, historic",
     "socrata", "data.cityofnewyork.us", "qgea-i56i"},
    {"nypd-complaints-ytd", NY, "Complaints, year to date",
     "socrata", "data.cityofnewyork.us", "5uac-w243"},
    {"nypd-arrests", NY, "Arrests, historic",
     "socrata", "data.cityofnewyork.us", "8h9b-rp9u"},
    {"nypd-arrests-ytd", NY, "Arrests, year to date",
     "socrata", "data.cityofnewyork.us", "uip8-fykc"},
    {"nypd-hate", NY, "Hate crimes",
     "socrata", "data.cityofnewyork.us", "bqiq-cu78"},
    {"cpd-crimes", CH, "Crimes, 2001 to present",
     "socrata", "data.cityofchicago.org", "ijzp-q8t2"},
    {"cpd-arrests", CH, "Arrests",
     "socrata", "data.cityofchicago.org", "dpt3-jri9"},
    {"lapd-crimes", "Los Angeles Police Department", "Crime data, 2020 to 2024",
     "socrata", "data.lacity.org", "2nrs-mtv8"},
    {"fbi-cde", "Federal Bureau of Investigation", "Crime Data Explorer (downloads and an interface that needs a key)",
     "page", "https://cde.ucr.cjis.gov/LATEST/webapp/", ""},
    {"bjs-ncvs", "Bureau of Justice Statistics", "National Crime Victimization Survey",
     "page", "https://bjs.ojp.gov/data-collection/ncvs", ""},
    {"uk-police", "Home Office (data.police.uk)", "Street-level crime, outcomes and stop and search: the latest archive",
     "url", "https://data.police.uk/data/archive/latest.zip", ""},
    {"eurostat-crime", "Eurostat", "Police-recorded offences by offence category (crim_off_cat)",
     "url", ES "crim_off_cat?format=TSV&compressed=false", ""},
    {"nsw-bocsar", "NSW Bureau of Crime Statistics and Research", "Open datasets",
     "page", "https://bocsar.nsw.gov.au/statistics-dashboards/open-datasets.html", ""},
    {"portal-canada", "Government of Canada", "Open Government portal",
     "ckan", "https://open.canada.ca/data", ""},
    {"portal-ontario", "Government of Ontario", "Ontario data catalogue",
     "ckan", ONT, ""},
    {"portal-toronto", "City of Toronto", "Open data portal",
     "ckan", TOR, ""},
    {"portal-montreal", "Ville de Montreal", "Donnees ouvertes",
     "ckan", "https://donnees.montreal.ca", ""},
    {"portal-uk", "Government of the United Kingdom", "data.gov.uk",
     "ckan", "https://data.gov.uk", ""},
    {"portal-australia", "Australian Government", "data.gov.au",
     "ckan", "https://data.gov.au/data", ""},
};
#undef TPS
#undef TOR
#undef ONT
#undef SCA
#undef ES
#undef TP
#undef SG
#undef ST
#undef NY
#undef CH
const std::size_t nsrc = sizeof srtab / sizeof srtab[0];

bool srcls(Ctx &c, Val &out) {
  static const char *const nm[] = {"key", "publisher", "what", "kind", "portal", "id"};
  Frame f;
  for (int j = 0; j < 6; ++j) {
    std::vector<std::string> v;
    for (std::size_t i = 0; i < nsrc; ++i) v.push_back(srtab[i][j]);
    f.str(nm[j], v);
  }
  out = f.o;
  (void)c;
  return true;
}

bool srcurl(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  std::string key;
  CK(rlstr(c, c["key"], "key", key));
  std::size_t i = 0;
  while (i < nsrc && key != srtab[i][0]) ++i;
  if (i == nsrc) return ckstop(c, "`%s` is not a key of srcls()", key.c_str());
  const std::string kind = srtab[i][3], portal = srtab[i][4], id = srtab[i][5];
  std::string u;
  if (id.empty()) {
    u = portal;
  } else if (kind == "statcan") {
    CK(scres1(c, w, vstr(id), 0, u));
  } else if (kind == "ckan") {
    Val t;
    CK(ckanres1(c, w, portal, id, t));
    if (!done(out)) return true;
    const Val &fo = el(t, "format"), &ur = el(t, "url");
    if (fo.a.empty()) return ckstop(c, "%s lists no file for `%s`", portal.c_str(), id.c_str());
    std::size_t k = 0;
    while (k < fo.a.size()) {
      std::string s = fo.a[k].t == Val::STR ? fo.a[k].s : "";
      for (char &ch : s) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
      if (s == "CSV") break;
      ++k;
    }
    if (k == fo.a.size()) k = 0;
    out = ur.a[k];
    return true;
  } else if (kind == "socrata") {
    Val r;
    CK(socres1(c, w, vstr(portal), vstr(id), r));
    if (!done(out)) return true;
    out = el(r, "url");
    return true;
  } else {
    Val r;
    CK(arcres1(c, w, vstr(portal + "/" + id + "/FeatureServer/0"), r));
    if (!done(out)) return true;
    out = el(r, "url");
    return true;
  }
  if (done(out)) out = vstr(u);
  return true;
}

// ---- srcget() and ovrget() ---------------------------------------------

bool fexists(const std::string &p) {
  struct stat st;
  return ::stat(p.c_str(), &st) == 0;
}
std::string hex(const unsigned char *d, std::size_t n) {
  std::string s;
  char b[3];
  for (std::size_t i = 0; i < n; ++i) {
    std::snprintf(b, sizeof b, "%02x", d[i]);
    s += b;
  }
  return s;
}
std::string bname(const std::string &p) {
  const std::size_t k = p.find_last_of("/\\");
  return k == std::string::npos ? p : p.substr(k + 1);
}
// .odhash(): the SHA-256 of a file, as hex
bool odhash(Ctx &c, const std::string &p, std::string &h, double &n) {
  std::string b;
  if (!slurpf(p, b)) return ckstop(c, "%s could not be read", bname(p).c_str());
  if (b.size() > static_cast<std::size_t>(INT_MAX)) return ckstop(c, "%s is too large to check here", bname(p).c_str());
  unsigned char d[32];
  clab_sha256(reinterpret_cast<const unsigned char *>(b.data()), b.size(), d);
  h = hex(d, 32);
  n = static_cast<double>(b.size());
  return true;
}

// srcget(url, dest, over, wait), its checks in R's order; fn is the name
// the refusals carry (ovrget() calls it as R's .clas() renames them)
bool srcget1(Ctx &c, Web &w, const Val &uv, const Val &dv, bool over, double wait, Val &res) {
  std::string url;
  CK(srweb(c, uv, "url", true, url));
  const Val &d = v1(dv);
  if (d.t != Val::STR || d.s.empty()) return ckstop(c, "`dest` must be one file path");
  if (!std::isfinite(wait) || wait <= 0) return ckstop(c, "`wait` must be one positive number of seconds");
  const std::string dest = d.s, tmp = dest + ".part";
  // the check is made before the file is asked for; an answer followed by
  // others was put in place by an earlier call (a client that fetches
  // several files, fbiblk(), is called again with every answer so far)
  if (!w.stored() && fexists(dest) && !over) return ckstop(c, "%s exists; `over = TRUE` replaces it", dest.c_str());
  Val q = req(url, std::max(wait, 60.0), FMAX);
  put(q, "dest", vstr(tmp));
  const Val *r = nullptr;
  ASK(odone(w, q, "the file", std::max(wait, 60.0), r));
  const bool again = w.stored();
  if (!again) std::remove(dest.c_str());
  if (!again && std::rename(tmp.c_str(), dest.c_str()) != 0) {
    std::remove(tmp.c_str());
    return ckstop(c, "%s could not be written", dest.c_str());
  }
  std::string h;
  double n = 0;
  CK(odhash(c, dest, h, n));
  res = vobj();
  put(res, "path", vstr(dest));
  put(res, "bytes", vnum(n));
  put(res, "sha256", vstr(h));
  put(res, "url", vstr(url));
  return true;
}

bool flag(Ctx &c, const char *nm, bool def, bool &b) {
  if (!c.has(nm)) {
    b = def;
    return true;
  }
  const Val &v = v1(c[nm]);
  if (v.t != Val::BOOL) return ckstop(c, "`%s` must be TRUE or FALSE", nm);
  b = v.b;
  return true;
}
bool waitarg(Ctx &c, double def, double &wt) {
  wt = def;
  if (!c.has("wait")) return true;
  const Val &v = v1(c["wait"]);
  wt = v.t == Val::NUM ? v.n : clabj::NaN;
  if (!std::isfinite(wt) || wt <= 0) return ckstop(c, "`wait` must be one positive number of seconds");
  return true;
}

bool srcget(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  std::string url;
  CK(srweb(c, c["url"], "url", true, url));
  bool over = false;
  CK(flag(c, "over", false, over));
  double wt = 600;
  if (c.has("wait")) {
    const Val &v = v1(c["wait"]);
    wt = v.t == Val::NUM ? v.n : clabj::NaN;
  }
  Val r;
  CK(srcget1(c, w, c["url"], c["dest"], over, wt, r));
  if (done(out)) out = r;
  return true;
}

bool ovrget(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  int lang = 0;
  CK(ckarg(c, "lang", {"en", "fr"}, lang));
  double id = 0;
  if (!srwhole(c["drid"], 2147483647.0, id)) {
    return ckstop(c, "`drid` must be one positive report number (the drid of the report's address)");
  }
  bool over = false;
  CK(flag(c, "over", false, over));
  double wt = 120;
  if (c.has("wait")) {
    const Val &v = v1(c["wait"]);
    wt = v.t == Val::NUM ? v.n : clabj::NaN;
  }
  const std::string u = std::string("https://www.siu.on.ca/") + (lang ? "fr" : "en") +
                        "/directors_report_details.php?drid=" + std::to_string(sat<long>(id));
  Val r;
  CK(srcget1(c, w, vstr(u), c["dest"], over, wt, r));
  if (done(out)) out = r;
  return true;
}

}  // namespace web

namespace web {

// ---- gzip (RFC 1951, 1952): the .csv.gz files of odtab() -----------------

// Inflate after the method of Mark Adler's puff.c: canonical Huffman codes
// decoded a bit at a time. Members are read one after another, as gzfile()
// reads them; bytes without the gzip magic number are returned as they
// are, as gzfile() reads a plain file.
struct Inf {
  const unsigned char *p = nullptr;
  std::size_t n = 0, i = 0;
  std::uint64_t bb = 0;
  int bc = 0;
  std::string o;
  struct Huf {
    short cnt[16];
    short sym[320];
  };
  int bits(int need) {
    while (bc < need) {
      if (i >= n) return -1;
      bb |= static_cast<std::uint64_t>(p[i++]) << bc;
      bc += 8;
    }
    const int v = static_cast<int>(bb & ((1u << need) - 1));
    bb >>= need;
    bc -= need;
    return v;
  }
  static int build(Huf &h, const short *len, int k) {
    for (short &x : h.cnt) x = 0;
    for (int s = 0; s < k; ++s) ++h.cnt[len[s]];
    if (h.cnt[0] == k) return 0;
    int left = 1;
    for (int l = 1; l < 16; ++l) {
      left <<= 1;
      left -= h.cnt[l];
      if (left < 0) return left;
    }
    short offs[16];
    offs[1] = 0;
    for (int l = 1; l < 15; ++l) offs[l + 1] = static_cast<short>(offs[l] + h.cnt[l]);
    for (int s = 0; s < k; ++s) {
      if (len[s] != 0) h.sym[offs[len[s]]++] = static_cast<short>(s);
    }
    return left;
  }
  int dec(const Huf &h) {
    int code = 0, first = 0, idx = 0;
    for (int l = 1; l < 16; ++l) {
      const int b = bits(1);
      if (b < 0) return -1;
      code |= b;
      const int cn = h.cnt[l];
      if (code - cn < first) return h.sym[idx + (code - first)];
      idx += cn;
      first += cn;
      first <<= 1;
      code <<= 1;
    }
    return -1;
  }
  bool codes(const Huf &lc, const Huf &dc) {
    static const short lb[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27,
                                 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
    static const short le[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
    static const int db[30] = {1,   2,   3,   4,   5,   7,    9,    13,   17,   25,   33,   49,   65,    97,    129,
                               193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
    static const short de[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
    for (;;) {
      int s = dec(lc);
      if (s < 0) return false;
      if (s < 256) {
        o += static_cast<char>(s);
      } else if (s == 256) {
        return true;
      } else {
        s -= 257;
        if (s >= 29) return false;
        const int e1 = bits(le[s]);
        if (e1 < 0) return false;
        const int len = lb[s] + e1;
        const int ds = dec(dc);
        if (ds < 0 || ds >= 30) return false;
        const int e2 = bits(de[ds]);
        if (e2 < 0) return false;
        const std::size_t dist = static_cast<std::size_t>(db[ds] + e2);
        if (dist > o.size()) return false;
        for (int k = 0; k < len; ++k) o += o[o.size() - dist];
      }
    }
  }
  bool stored() {
    bb = 0;
    bc = 0;
    if (i + 4 > n) return false;
    const unsigned len = p[i] | (p[i + 1] << 8u), nl = p[i + 2] | (p[i + 3] << 8u);
    i += 4;
    if (len != (~nl & 0xffffu) || i + len > n) return false;
    o.append(reinterpret_cast<const char *>(p + i), len);
    i += len;
    return true;
  }
  bool fixed() {
    static Huf lc, dc;
    static bool made = false;
    if (!made) {
      short l[288];
      for (int s = 0; s < 288; ++s) l[s] = s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8;
      build(lc, l, 288);
      for (int s = 0; s < 30; ++s) l[s] = 5;
      build(dc, l, 30);
      made = true;
    }
    return codes(lc, dc);
  }
  bool dynamic() {
    static const short ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    const int nl = bits(5), nd = bits(5), nc = bits(4);
    if (nl < 0 || nd < 0 || nc < 0 || nl + 257 > 286 || nd + 1 > 30) return false;
    short len[320] = {0};
    for (int k = 0; k < nc + 4; ++k) {
      const int b = bits(3);
      if (b < 0) return false;
      len[ord[k]] = static_cast<short>(b);
    }
    Huf lc, dc;
    if (build(lc, len, 19) != 0) return false;
    const int tot = nl + 257 + nd + 1;
    for (int k = 0; k < tot;) {
      int s = dec(lc);
      if (s < 0) return false;
      if (s < 16) {
        len[k++] = static_cast<short>(s);
        continue;
      }
      short v = 0;
      int rep;
      if (s == 16) {
        if (k == 0) return false;
        v = len[k - 1];
        rep = bits(2);
        if (rep < 0) return false;
        rep += 3;
      } else if (s == 17) {
        rep = bits(3);
        if (rep < 0) return false;
        rep += 3;
      } else {
        rep = bits(7);
        if (rep < 0) return false;
        rep += 11;
      }
      if (k + rep > tot) return false;
      while (rep-- > 0) len[k++] = v;
    }
    if (len[256] == 0) return false;
    int e = build(lc, len, nl + 257);
    if (e < 0 || (e > 0 && nl + 257 - lc.cnt[0] != 1)) return false;
    e = build(dc, len + nl + 257, nd + 1);
    if (e < 0 || (e > 0 && nd + 1 - dc.cnt[0] != 1)) return false;
    return codes(lc, dc);
  }
  bool deflate() {
    for (;;) {
      const int last = bits(1), type = bits(2);
      if (last < 0 || type < 0) return false;
      const bool ok = type == 0 ? stored() : type == 1 ? fixed() : type == 2 ? dynamic() : false;
      if (!ok) return false;
      if (last == 1) return true;
    }
  }
};

// gunzip(): the bytes of b inflated into o, false for a damaged file
bool gunzip(const std::string &b, std::string &o) {
  const unsigned char *p = reinterpret_cast<const unsigned char *>(b.data());
  const std::size_t n = b.size();
  if (n < 2 || p[0] != 0x1f || p[1] != 0x8b) {
    o = b;
    return true;
  }
  o.clear();
  std::size_t at = 0;
  while (at + 2 <= n && p[at] == 0x1f && p[at + 1] == 0x8b) {
    if (at + 10 > n || p[at + 2] != 8) return false;
    const unsigned fl = p[at + 3];
    std::size_t i = at + 10;
    if (fl & 4u) {
      if (i + 2 > n) return false;
      i += 2 + (p[i] | (p[i + 1] << 8u));
    }
    for (unsigned f : {8u, 16u}) {
      if (fl & f) {
        while (i < n && p[i] != 0) ++i;
        ++i;
      }
    }
    if (fl & 2u) i += 2;
    if (i > n) return false;
    Inf z;
    z.p = p;
    z.n = n;
    z.i = i;
    if (!z.deflate() || z.i + 8 > n) return false;
    const unsigned char *t = p + z.i;
    const std::uint32_t crc = t[0] | (t[1] << 8u) | (t[2] << 16u) | (static_cast<std::uint32_t>(t[3]) << 24u);
    const std::uint32_t isz = t[4] | (t[5] << 8u) | (t[6] << 16u) | (static_cast<std::uint32_t>(t[7]) << 24u);
    if (clab_crc32(reinterpret_cast<const unsigned char *>(z.o.data()), z.o.size(), 0) != crc ||
        static_cast<std::uint32_t>(z.o.size()) != isz) {
      return false;
    }
    o += z.o;
    at = z.i + 8;
  }
  return true;
}

// CSV (RFC 4180) from the bytes of a file: records end at LF or CRLF (the
// last may lack it), fields are separated by commas, a field in double
// quotes may hold commas, line ends and doubled quotes; a UTF-8 byte order
// mark is skipped. A blank line is a row of a one-column table (its value
// missing) and no row of a wider one, as read.csv() skips it. A field that
// is empty or NA is
// missing. Bytes that are not valid UTF-8 are written <xx>, as the
// package's messages write them. The first record is the header, its
// names as they are.
struct Csv {
  int code = 0;  // 0, or the refusal: 1 ragged, 2 a quote inside a field
                 // not quoted, 3 a quote never closed, 4 text after a
                 // closing quote, 5 a NUL byte, 6 no header
  long line = 0, nf = 0, nh = 0;
  std::vector<std::vector<std::string>> col;  // the header's fields first
  std::vector<std::vector<char>> na;
};

// the field f, valid UTF-8 (invalid bytes as <xx>)
std::string u8fix(const std::string &f) {
  if (utf8ok(f)) return f;
  std::string o;
  for (std::size_t i = 0; i < f.size();) {
    // the longest valid prefix from i: one character, or the byte escaped
    std::size_t k = 1;
    const unsigned char c = static_cast<unsigned char>(f[i]);
    const std::size_t n = c >= 0xf0 ? 4 : c >= 0xe0 ? 3 : c >= 0xc0 ? 2 : 1;
    if (n > 1 && i + n <= f.size() && utf8ok(f.substr(i, n))) k = n;
    if (k == 1 && c >= 0x80) {
      char b[8];
      std::snprintf(b, sizeof b, "<%02x>", c);
      o += b;
    } else {
      o.append(f, i, k);
    }
    i += k;
  }
  return o;
}

void csv(const char *p, const char *e, Csv &r) {
  if (e - p >= 3 && std::memcmp(p, "\xef\xbb\xbf", 3) == 0) p += 3;
  long line = 1, start = 1;
  std::vector<std::string> rec;
  std::vector<char> rna;
  std::string f;
  bool blank = false;  // the record is a blank line
  auto fail = [&](int c, long l) {
    r.code = c;
    r.line = l;
  };
  // the record just read: the header, or a row of as many fields
  auto put = [&]() {
    if (blank && r.nh > 1) {
      rec.clear();
      rna.clear();
      return;
    }
    if (r.col.empty()) {
      r.nh = static_cast<long>(rec.size());
      r.col.resize(rec.size());
      r.na.resize(rec.size());
      for (std::size_t j = 0; j < rec.size(); ++j) r.col[j].push_back(rec[j]);
      for (std::size_t j = 0; j < rec.size(); ++j) r.na[j].push_back(0);
    } else if (static_cast<long>(rec.size()) != r.nh) {
      fail(1, start);
      r.nf = static_cast<long>(rec.size());
      return;
    } else {
      for (std::size_t j = 0; j < rec.size(); ++j) {
        r.col[j].push_back(rec[j]);
        r.na[j].push_back(rna[j]);
      }
    }
    rec.clear();
    rna.clear();
  };
  while (p < e && r.code == 0) {
    // one field
    f.clear();
    blank = rec.empty() && (*p == '\n' || (*p == '\r' && p + 1 < e && p[1] == '\n'));
    if (*p == '"') {
      const long ql = line;
      ++p;
      for (;;) {
        if (p == e) return fail(3, ql);
        if (*p == '"') {
          if (p + 1 < e && p[1] == '"') {
            f += '"';
            p += 2;
            continue;
          }
          ++p;
          break;
        }
        if (*p == 0) return fail(5, line);
        if (*p == '\n') ++line;
        f += *p++;
      }
      if (p < e && *p != ',' && *p != '\n' && !(*p == '\r' && p + 1 < e && p[1] == '\n')) {
        return fail(4, line);
      }
    } else {
      while (p < e && *p != ',' && *p != '\n' && !(*p == '\r' && p + 1 < e && p[1] == '\n')) {
        if (*p == '"') return fail(2, line);
        if (*p == 0) return fail(5, line);
        f += *p++;
      }
    }
    rec.push_back(u8fix(f));
    rna.push_back(f.empty() || f == "NA");
    if (p < e && *p == ',') {
      ++p;
      if (p == e) {
        // a comma at the very end: one more, empty, field
        rec.emplace_back();
        rna.push_back(1);
      } else {
        continue;
      }
    } else if (p < e) {
      p += *p == '\r' ? 2 : 1;
      ++line;
    }
    put();
    start = line;
  }
  if (r.code == 0 && r.col.empty()) r.code = 6;
}

// ---- the service's tables (R/odat.R) ----------------------------------

// .odbase(): one http://, https:// or file:// address
bool odbase(Ctx &c, std::string &b) {
  const Val &v = v1(c["base"]);
  if (!c.has("base")) {
    b = "https://data.crimlab.dev";
    return true;
  }
  const bool ok = v.t == Val::STR && (pre(v.s, "http://") || pre(v.s, "https://") || pre(v.s, "file://")) &&
                  v.s.size() > (pre(v.s, "https://") ? 8u : 7u);
  if (!ok) return ckstop(c, "`base` must be one http://, https:// or file:// address");
  b = v.s;
  while (!b.empty() && b.back() == '/') b.pop_back();
  return true;
}

// .odman(): the manifest
int odman(Web &w, const std::string &base, Val &m) {
  const Val *r = nullptr;
  const int s = odone(w, req(base + "/manifest.json", 60, JMAX), "the manifest", 60, r);
  if (s <= 0) return s;
  if (!pjson(rstr(*r, "body"), m) || !islist(m) || !islist(el(m, "datasets"))) {
    ckstop(w.c, "%s/manifest.json is not a manifest of tables", base.c_str());
    return -1;
  }
  return 1;
}

// .odsha(): the entry's SHA-256 as 64 hex digits, or NA
Val odsha(const Val &d) {
  const Val &s = el(d, "sha256");
  if (s.t != Val::STR) return Val();
  std::string h = s.s;
  for (char &ch : h) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  if (pre(h, "sha256:")) h.erase(0, 7);
  bool ok = h.size() == 64;
  for (char ch : h) ok = ok && std::isxdigit(static_cast<unsigned char>(ch));
  return ok ? vstr(h) : Val();
}

// as.character() of a number: 15 significant digits
std::string s15(double x) {
  char b[40];
  std::snprintf(b, sizeof b, "%.15g", x);
  return b;
}

// .odfld(): one field of each entry as a string (str) or a number
Val odfld(const std::vector<const Val *> &ds, const char *f, bool str) {
  Val v = varr();
  for (const Val *d : ds) {
    const Val &x = el(*d, f);
    if (x.t == Val::NUL || islist(x)) {
      v.a.push_back(str ? Val() : vnum(clabj::NA));
    } else if (str) {
      v.a.push_back(x.t == Val::BOOL ? vstr(x.b ? "TRUE" : "FALSE") : x.t == Val::NUM ? vstr(s15(x.n)) : x);
    } else {
      v.a.push_back(vnum(dbl1(x)));
    }
  }
  return v;
}

bool odls(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  std::string base;
  CK(odbase(c, base));
  Val m;
  ASK(odman(w, base, m));
  const std::vector<const Val *> ds = lists(el(m, "datasets"));
  Val sh = varr(), cols = varr();
  for (const Val *d : ds) {
    sh.a.push_back(odsha(*d));
    // as.character(unlist(d$columns))
    Val cl = varr();
    std::function<void(const Val &)> un = [&](const Val &x) {
      if (islist(x)) {
        for (const Val &e : x.a) un(e);
      } else if (x.t == Val::STR) {
        cl.a.push_back(x);
      } else if (x.t == Val::NUM) {
        cl.a.push_back(vstr(s15(x.n)));
      } else if (x.t == Val::BOOL) {
        cl.a.push_back(vstr(x.b ? "TRUE" : "FALSE"));
      }
    };
    un(el(*d, "columns"));
    cols.a.push_back(cl);
  }
  Frame f;
  f.add("key", odfld(ds, "key", true));
  f.add("rows", odfld(ds, "rows", false));
  f.add("bytes", odfld(ds, "bytes_gz", false));
  f.add("sha256", sh);
  f.add("columns", cols);
  out = f.o;
  return true;
}

// tools::R_user_dir("crimlab", "cache"), the folder R keeps the tables in
std::string cachedir() {
  auto env = [](const char *k) {
    const char *v = std::getenv(k);
    return std::string(v == nullptr ? "" : v);
  };
  if (!env("R_USER_CACHE_DIR").empty()) return env("R_USER_CACHE_DIR") + "/R/crimlab";
  if (!env("XDG_CACHE_HOME").empty()) return env("XDG_CACHE_HOME") + "/R/crimlab";
#ifdef _WIN32
  return env("LOCALAPPDATA") + "/R/cache/R/crimlab";
#elif defined(__APPLE__)
  return env("HOME") + "/Library/Caches/org.R-project.R/R/crimlab";
#else
  return env("HOME") + "/.cache/R/crimlab";
#endif
}
bool mkdirs(const std::string &d) {
  std::string p;
  for (std::size_t i = 0; i <= d.size(); ++i) {
    if (i == d.size() || ((d[i] == '/' || d[i] == '\\') && i > 0)) {
      p = d.substr(0, i);
      if (!fexists(p)) {
#ifdef _WIN32
        if (::_mkdir(p.c_str()) != 0 && !fexists(p)) return false;
#else
        if (::mkdir(p.c_str(), 0777) != 0 && !fexists(p)) return false;
#endif
      }
    }
  }
  return true;
}

// .odnum(): a column of text as integers or doubles when every value is a
// number written exactly, else as it is
Val odnum(const std::vector<std::string> &v, const std::vector<char> &na) {
  bool any = false, num = true;
  for (std::size_t i = 1; i < v.size() && num; ++i) {
    if (na[i]) continue;
    any = true;
    const std::string &s = v[i];
    // ^-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?$
    std::size_t k = 0;
    if (k < s.size() && s[k] == '-') ++k;
    const std::size_t d0 = k;
    while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) ++k;
    num = k > d0 && (s[d0] != '0' || k == d0 + 1);
    if (num && k < s.size() && s[k] == '.') {
      const std::size_t f0 = ++k;
      while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) ++k;
      num = k > f0;
    }
    if (num && k < s.size() && (s[k] == 'e' || s[k] == 'E')) {
      ++k;
      if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
      const std::size_t e0 = k;
      while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) ++k;
      num = k > e0;
    }
    num = num && k == s.size();
  }
  Val o = varr();
  if (!any || !num) {
    for (std::size_t i = 1; i < v.size(); ++i) o.a.push_back(na[i] ? Val() : vstr(v[i]));
    return o;
  }
  // .odexact(): at most 15 significant digits, finite, not subnormal
  std::vector<double> x(v.size(), clabj::NA);
  for (std::size_t i = 1; i < v.size(); ++i) {
    if (na[i]) continue;
    const std::string &s = v[i];
    std::string m = s.substr(0, s.find_first_of("eE"));
    m.erase(std::remove(m.begin(), m.end(), '-'), m.end());
    m.erase(std::remove(m.begin(), m.end(), '.'), m.end());
    const std::size_t z = m.find_first_not_of('0');
    const std::size_t sig = z == std::string::npos ? 0 : m.size() - z;
    x[i] = std::strtod(s.c_str(), nullptr);
    if (sig > 15 || !std::isfinite(x[i]) || (sig != 0 && std::fabs(x[i]) < std::numeric_limits<double>::min())) {
      o.a.clear();
      for (std::size_t j = 1; j < v.size(); ++j) o.a.push_back(na[j] ? Val() : vstr(v[j]));
      return o;
    }
  }
  for (std::size_t i = 1; i < v.size(); ++i) o.a.push_back(vnum(x[i]));
  return o;
}

// .odcol(): the columns asked for, by name or by name without _ and case
bool odcol(Ctx &c, const Val &cols, const std::vector<std::string> &have, std::vector<std::size_t> &ix) {
  bool ok = (cols.t == Val::STR) || (cols.t == Val::ARR && !cols.a.empty());
  if (cols.t == Val::ARR) {
    for (const Val &e : cols.a) ok = ok && e.t == Val::STR;
  }
  if (!ok) return ckstop(c, "`cols` must be column names, or NULL for all");
  auto norm = [](std::string s) {
    s.erase(std::remove(s.begin(), s.end(), '_'), s.end());
    for (char &ch : s) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return s;
  };
  std::vector<std::string> want;
  if (cols.t == Val::STR) {
    want.push_back(cols.s);
  } else {
    for (const Val &e : cols.a) want.push_back(e.s);
  }
  for (const std::string &cl : want) {
    auto it = std::find(have.begin(), have.end(), cl);
    if (it != have.end()) {
      ix.push_back(static_cast<std::size_t>(it - have.begin()));
      continue;
    }
    std::vector<std::size_t> hit;
    for (std::size_t j = 0; j < have.size(); ++j) {
      if (norm(have[j]) == norm(cl)) hit.push_back(j);
    }
    std::string all;
    if (hit.size() > 1) {
      for (std::size_t j : hit) all += (all.empty() ? "" : ", ") + have[j];
      return ckstop(c, "`%s` matches more than one column: %s", cl.c_str(), all.c_str());
    }
    if (hit.empty()) {
      for (const std::string &h : have) all += (all.empty() ? "" : ", ") + h;
      // toString(have, width = 300): cut to 300 characters with "...."
      if (all.size() > 300) all = all.substr(0, 296) + "....";
      return ckstop(c, "the table has no column `%s`; it has %s", cl.c_str(), all.c_str());
    }
    ix.push_back(hit[0]);
  }
  return true;
}

// .odread(): the table of the file at p
bool odread(Ctx &c, const std::string &p, const Val &cols, const Val &d, const std::string &key, Val &out) {
  std::string gz, txt;
  if (!slurpf(p, gz) || !gunzip(gz, txt)) {
    return ckstop(c, "`%s` could not be read: the file is not a complete gzip file", key.c_str());
  }
  Csv r;
  csv(txt.data(), txt.data() + txt.size(), r);
  static const char *const why[] = {"has a quote inside a field that is not in quotes",
                                    "opens a quoted field that is never closed",
                                    "has text after the quote that closes a field", "holds a NUL byte"};
  if (r.code == 6) return ckstop(c, "`%s` is empty: it has no header line", key.c_str());
  if (r.code == 1) {
    return ckstop(c, "line %ld of `%s` has %ld fields where its header has %ld", r.line, key.c_str(), r.nf, r.nh);
  }
  if (r.code != 0) return ckstop(c, "line %ld of `%s` %s", r.line, key.c_str(), why[r.code - 2]);
  std::vector<std::string> have;
  for (const auto &cl : r.col) have.push_back(cl[0]);
  std::vector<std::size_t> ix;
  if (cols.t == Val::NUL) {
    for (std::size_t j = 0; j < have.size(); ++j) ix.push_back(j);
  } else {
    CK(odcol(c, cols, have, ix));
  }
  const std::size_t nr = r.col.empty() ? 0 : r.col[0].size() - 1;
  const Val &n = el(d, "rows");
  if (n.t == Val::NUM && std::isfinite(n.n) && n.n != static_cast<double>(nr)) {
    return ckstop(c, "`%s` has %d rows where its manifest lists %s: not used", key.c_str(), sat<int>(nr),
                  rnum(n.n).c_str());
  }
  Frame f;
  for (std::size_t j : ix) f.add(have[j].c_str(), odnum(r.col[j], r.na[j]));
  out = f.o;
  return true;
}

// .odent(): the manifest's entry of key
bool odent(Ctx &c, const Val &m, const std::string &key, const std::string &base, const Val *&d) {
  for (const Val &e : el(m, "datasets").a) {
    const Val &k = el(e, "key");
    if (e.t == Val::OBJ && k.t == Val::STR && k.s == key) {
      for (const char *f : {"db", "table"}) {
        const Val &x = el(e, f);
        bool ok = x.t == Val::STR && !x.s.empty() && x.s != "." && x.s != "..";
        for (char ch : x.s) ok = ok && (std::isalnum(static_cast<unsigned char>(ch)) || ch == '_' || ch == '.' || ch == '-');
        if (!ok) return ckstop(c, "%s lists `%s` without a usable db and table", base.c_str(), key.c_str());
      }
      d = &e;
      return true;
    }
  }
  return ckstop(c, "`%s` is not a table of %s: odls() lists them", key.c_str(), base.c_str());
}

bool odtab1(Ctx &c, Web &w, const std::string &key, const Val &cols, bool refresh, const std::string &base,
            Val &tab) {
  Val m;
  ASK(odman(w, base, m));
  const Val *d = nullptr;
  CK(odent(c, m, key, base, d));
  const Val want = odsha(*d);
  if (want.t == Val::NUL) {
    return ckstop(c, "%s lists `%s` without a SHA-256: it cannot be checked, so is not used", base.c_str(),
                  key.c_str());
  }
  const std::string dir = cachedir() + "/" + el(*d, "db").s, path = dir + "/" + el(*d, "table").s + ".csv.gz";
  std::string have;
  double nb = 0;
  bool fresh = !refresh && fexists(path);
  if (fresh) {
    CK(odhash(c, path, have, nb));
    fresh = have == want.s;
  }
  if (!fresh) {
    if (!mkdirs(dir)) return ckstop(c, "the cache folder %s cannot be made", dir.c_str());
    const std::string tmp = path + ".part";
    Val q = req(base + "/" + el(*d, "db").s + "/" + el(*d, "table").s + ".csv.gz", 600, FMAX);
    put(q, "dest", vstr(tmp));
    const Val *r = nullptr;
    ASK(odone(w, q, "`" + key + "`", 600, r));
    CK(odhash(c, tmp, have, nb));
    std::string ok = want.s;
    if (have != ok) {
      // the manifest again: the table may have been replaced since
      Val m2;
      ASK(odman(w, base, m2));
      const Val *d2 = nullptr;
      CK(odent(c, m2, key, base, d2));
      const Val w2 = odsha(*d2);
      ok = w2.t == Val::STR ? w2.s : "";
    }
    if (have != ok) {
      std::remove(tmp.c_str());
      return ckstop(c,
                    "the file %s served for `%s` does not match the SHA-256 its manifest lists, also when read "
                    "again (%s... against %s...): it was not used; the table may be being replaced, so try again "
                    "in ten minutes",
                    base.c_str(), key.c_str(), have.substr(0, 12).c_str(), ok.empty() ? "none" : ok.substr(0, 12).c_str());
    }
    std::remove(path.c_str());
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
      std::remove(tmp.c_str());
      return ckstop(c, "the download could not be kept in %s", dir.c_str());
    }
  }
  return odread(c, path, cols, *d, key, tab);
}

bool odtab(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  const Val &k = v1(c["key"]);
  if (k.t != Val::STR) return ckstop(c, "`key` must be a single table key, as odls() lists them");
  bool refresh = false;
  CK(flag(c, "refresh", false, refresh));
  std::string base;
  CK(odbase(c, base));
  Val t;
  CK(odtab1(c, w, k.s, c["cols"], refresh, base, t));
  if (done(out)) out = t;
  return true;
}

// grepl(pat, x, ignore.case = TRUE): POSIX extended, as R's TRE reads it;
// 0, or 1 for a pattern that is not one, 2 for a build without them
int wrx(const std::string &pat, std::regex &re) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  try {
    auto fl = std::regex::extended | std::regex::icase | std::regex::nosubs;
#ifdef __GLIBCXX__
    fl |= std::regex_constants::__polynomial;
#endif
    re = std::regex(pat, fl);
    return 0;
  } catch (const std::regex_error &) {
    return 1;
  }
#else
  (void)pat;
  (void)re;
  return 2;
#endif
}
bool wrxck(Ctx &c, const std::string &pat, std::regex &re) {
  const int e = wrx(pat, re);
  if (e == 2) return ckstop(c, "this build has no regular expressions");
  if (e == 1) return ckstop(c, "`pat` is not a valid regular expression");
  return true;
}

// indtabs(pat, base): the service's tables of Indigenous statistics
bool indtabs1(Ctx &c, Web &w, const Val &pv, const std::string &base, Val &tab) {
  std::string pat;
  bool use = pv.t != Val::NUL;
  std::regex re;
  if (use) {
    CK(rlstr(c, pv, "pat", pat));
    CK(wrxck(c, pat, re));
  }
  Val m;
  ASK(odman(w, base, m));
  std::vector<const Val *> ds;
  for (const Val &d : el(m, "datasets").a) {
    const Val &k = el(d, "key");
    if (d.t == Val::OBJ && k.t == Val::STR && (pre(k.s, "statcan_indigenous/") || pre(k.s, "census2021_ipp/"))) {
      ds.push_back(&d);
    }
  }
  auto meta = [&](const Val &d, const char *f) {
    const Val &mt = el(d, "meta");
    const Val v = islist(mt) ? chr(el(mt, f)) : Val();
    return v.t == Val::STR ? v.s : std::string();
  };
  Val key = varr(), de = varr(), li = varr(), so = varr(), rows = varr();
  const Val rw = odfld(ds, "rows", false);
  for (std::size_t i = 0; i < ds.size(); ++i) {
    const std::string desc = meta(*ds[i], "description");
    if (use && !std::regex_search(desc, re)) continue;
    key.a.push_back(el(*ds[i], "key"));
    rows.a.push_back(rw.a[i]);
    de.a.push_back(vstr(desc));
    li.a.push_back(vstr(meta(*ds[i], "license")));
    so.a.push_back(vstr(meta(*ds[i], "source")));
  }
  Frame f;
  f.add("key", key);
  f.add("rows", rows);
  f.add("description", de);
  f.add("licence", li);
  f.add("source", so);
  tab = f.o;
  return true;
}

bool indtabs(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  if (c.has("pat")) {
    std::string p;
    CK(rlstr(c, c["pat"], "pat", p));
    std::regex re;
    CK(wrxck(c, p, re));
  }
  std::string base;
  CK(odbase(c, base));
  Val t;
  CK(indtabs1(c, w, c["pat"], base, t));
  if (done(out)) out = t;
  return true;
}

bool indiex(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  static const std::vector<std::string> nm = {"health",   "mentalhealth", "wellbeing", "suicide",
                                              "censuspop", "censushh",     "lifeexp",   "infantmort"};
  static const char *const pat[] = {"health indicator|chronic condition|health characteristic",
                                    "mental health",
                                    "well-?being|life satisfaction",
                                    "suicid",
                                    "population|identity",
                                    "household|dwelling",
                                    "life expectancy",
                                    "infant mortal"};
  int k = 0;
  CK(ckarg(c, "name", nm, k));
  bool load = false;
  CK(flag(c, "load", false, load));
  std::string base;
  CK(odbase(c, base));
  Val t;
  CK(indtabs1(c, w, vstr(pat[k]), base, t));
  if (!done(out)) return true;
  if (k == 4 || k == 5) {
    // the rows of census2021_ipp/ only
    Val u = vobj();
    const Val &key = el(t, "key");
    for (std::size_t j = 0; j < t.k.size(); ++j) {
      Val col = varr();
      for (std::size_t i = 0; i < key.a.size(); ++i) {
        if (pre(key.a[i].s, "census2021_ipp/")) col.a.push_back(t.a[j].a[i]);
      }
      put(u, t.k[j].c_str(), col);
    }
    t = u;
  }
  if (!load) {
    out = t;
    return true;
  }
  if (el(t, "key").a.empty()) return ckstop(c, "the service holds no table on `%s`", nm[k].c_str());
  Val r;
  CK(odtab1(c, w, el(t, "key").a[0].s, Val(), false, base, r));
  if (done(out)) out = r;
  return true;
}

}  // namespace web

namespace web {

// ---- the FBI's Crime Data Explorer (R/fbi.R) ----------------------------

const char *const FBIAPP = "https://cde.ucr.cjis.gov/LATEST";
const char *const FBIAPI = "https://api.usa.gov/crime/fbi/cde";

// .fbiplace(): a state ("VT") or an agency's ORI ("VT0090200")
bool fbiplace(Ctx &c, std::string &st, std::string &ori) {
  st.clear();
  ori.clear();
  if (!c.has("place")) return true;
  const Val &v = v1(c["place"]);
  auto alnum = [](const std::string &s, std::size_t a, std::size_t b, bool digits) {
    for (std::size_t i = a; i < b; ++i) {
      const unsigned char ch = static_cast<unsigned char>(s[i]);
      if (!(std::isalpha(ch) && ch < 128) && !(digits && std::isdigit(ch))) return false;
    }
    return true;
  };
  auto up = [](std::string s) {
    for (char &ch : s) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    return s;
  };
  if (v.t == Val::STR && v.s.size() == 2 && alnum(v.s, 0, 2, false)) {
    st = up(v.s);
  } else if (v.t == Val::STR && v.s.size() == 9 && alnum(v.s, 0, 2, false) && alnum(v.s, 2, 9, true)) {
    ori = up(v.s);
    st = ori.substr(0, 2);
  } else {
    return ckstop(c, "`place` must be a state abbreviation (\"VT\") or an agency's ORI (\"VT0090200\"), or NULL");
  }
  return true;
}

// .fbioff()
bool fbioff(Ctx &c, const std::string &what, std::string &off) {
  off.clear();
  if (what == "shr" || what == "pe" || what == "agency") {
    if (c.has("offense")) return ckstop(c, "`offense` is not used for what = \"%s\"", what.c_str());
    return true;
  }
  if (!c.has("offense")) {
    if (what == "arrest" || what == "hate") {
      off = "all";
      return true;
    }
    return ckstop(c, "`offense` is needed for what = \"%s\"", what.c_str());
  }
  const Val &v = v1(c["offense"]);
  bool ok = v.t == Val::STR && (v.s == "all" || (!v.s.empty() && v.s.size() <= 4));
  if (ok && v.s != "all") {
    for (char ch : v.s) ok = ok && (std::isalnum(static_cast<unsigned char>(ch)) || ch == '*');
  }
  if (!ok) return ckstop(c, "`offense` must be one code of the interface, such as \"V\"");
  off = v.s;
  return true;
}

// .fbiyears()
bool fbiyears(Ctx &c, int &y0, int &y1) {
  if (!c.has("from")) return ckstop(c, "`from` is needed: the first year");
  Nv f, t;
  CK(cknum(c, c["from"], "from", f, true, 1000, 9999, false, true));
  CK(cknum(c, c.has("to") ? c["to"] : c["from"], "to", t, true, 1000, 9999, false, true));
  if (f.v[0] > t.v[0]) return ckstop(c, "`from` must not be after `to`");
  y0 = sat<int>(f.v[0]);
  y1 = sat<int>(t.v[0]);
  return true;
}

bool fbiurl(Ctx &c, const std::string &what, const std::string &type, std::string &url) {
  std::string st, ori, off;
  CK(fbiplace(c, st, ori));
  CK(fbioff(c, what, off));
  const std::string api = FBIAPI;
  if (what == "agency") {
    if (st.empty() || !ori.empty()) return ckstop(c, "`place` must be a state for what = \"agency\"");
    url = api + "/agency/byStateAbbr/" + st;
    return true;
  }
  int y0 = 0, y1 = 0;
  CK(fbiyears(c, y0, y1));
  if (what == "pe") {
    std::string p = st.empty() ? "" : "/" + st;
    if (!ori.empty()) p += "/" + ori;
    url = api + "/pe" + p + "?from=" + std::to_string(y0) + "&to=" + std::to_string(y1);
    return true;
  }
  const std::string where = !ori.empty() ? "agency/" + ori : !st.empty() ? "state/" + st : "national";
  const std::string grp = what == "hate" ? "hate-crime" : what == "property" ? "supplemental" : what;
  std::string q = "from=01-" + std::to_string(y0) + "&to=12-" + std::to_string(y1);
  if (what != "summarized") q = "type=" + type + "&" + q;
  url = api + "/" + grp + "/" + (off.empty() ? where : where + "/" + off) + "?" + q;
  return true;
}

// .fbikey(): the key, or FBI_API_KEY
bool fbikey(Ctx &c, std::string &key) {
  const Val &v = v1(c["key"]);
  if (!c.has("key")) {
    const char *e = std::getenv("FBI_API_KEY");
    key = e == nullptr ? "" : e;
  } else if (v.t == Val::STR) {
    key = v.s;
  } else {
    key.clear();
  }
  if (key.empty()) {
    return ckstop(c, "no key: set the environment variable FBI_API_KEY, or give `key` (a free key from "
                     "https://api.data.gov/signup/)");
  }
  for (char ch : key) {
    if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '-' || ch == '_')) {
      return ckstop(c, "`key` must be letters, digits, - and _ only");
    }
  }
  return true;
}

// .fbiwalk(): the named lists of numbers in j, one row per number
void fbiwalk(const Val &x, std::vector<std::string> &path, std::vector<Val> &tb, std::vector<Val> &se,
             std::vector<Val> &pe, std::vector<double> &va) {
  if (x.t != Val::OBJ || x.k.empty()) return;
  bool num = true;
  for (const Val &v : x.a) num = num && (v.t == Val::NUL || v.t == Val::NUM);
  if (num && !path.empty()) {
    std::string t;
    for (std::size_t i = 0; i + 1 < path.size(); ++i) t += (i ? "/" : "") + path[i];
    for (std::size_t i = 0; i < x.k.size(); ++i) {
      tb.push_back(vstr(t));
      se.push_back(vstr(path.back()));
      pe.push_back(vstr(x.k[i]));
      va.push_back(x.a[i].t == Val::NUL ? clabj::NA : x.a[i].n);
    }
    return;
  }
  for (std::size_t i = 0; i < x.k.size(); ++i) {
    path.push_back(x.k[i]);
    fbiwalk(x.a[i], path, tb, se, pe, va);
    path.pop_back();
  }
}

// as.integer() of a string: the number truncated, NA outside int
double asint(const std::string &s) {
  const double x = dbl1(vstr(s));
  if (!std::isfinite(x) || std::fabs(x) >= 2147483648.0) return clabj::NA;
  return std::trunc(x);
}

Val fbitidy(const Val &j) {
  std::vector<std::string> path;
  std::vector<Val> tb, se, pe;
  std::vector<double> va, yr, mo;
  fbiwalk(j, path, tb, se, pe, va);
  for (const Val &p : pe) {
    const std::string &s = p.s;
    auto dg = [](char ch) { return std::isdigit(static_cast<unsigned char>(ch)) != 0; };
    const bool mm = s.size() == 7 && s[2] == '-' && std::all_of(s.begin(), s.begin() + 2, dg) &&
                    std::all_of(s.begin() + 3, s.end(), dg);
    yr.push_back(asint(mm ? s.substr(3, 4) : s));
    mo.push_back(mm ? asint(s.substr(0, 2)) : clabj::NA);
  }
  Frame f;
  f.add("table", strcol(tb));
  f.add("series", strcol(se));
  f.add("period", strcol(pe));
  f.num("year", yr);
  f.num("month", mo);
  f.num("value", va);
  return f.o;
}

// .fbiags(): the agencies as a table, a column per field
Val fbiags(const Val &j) {
  std::vector<const Val *> a;
  if (islist(j)) {
    for (const Val &e : j.a) {
      if (!islist(e)) continue;
      for (const Val &x : e.a) {
        if (islist(x)) a.push_back(&x);
      }
    }
  }
  std::vector<std::string> f;
  for (const Val *x : a) {
    if (x->t != Val::OBJ) continue;
    for (const std::string &k : x->k) {
      if (std::find(f.begin(), f.end(), k) == f.end()) f.push_back(k);
    }
  }
  Frame t;
  if (f.empty()) {
    t.add("ori", varr());
    return t.o;
  }
  for (const std::string &k : f) {
    std::vector<const Val *> v;
    for (const Val *x : a) {
      const Val &e = el(*x, k.c_str());
      // lengths(v) == 1: a value, or a list of one
      v.push_back(e.t == Val::NUL || (islist(e) && e.a.size() != 1) ? nullptr : &e);
    }
    bool num = true, lgl = true;
    for (const Val *e : v) {
      num = num && (e == nullptr || e->t == Val::NUM);
      lgl = lgl && (e == nullptr || e->t == Val::BOOL);
    }
    Val col = varr();
    for (const Val *e : v) {
      if (e == nullptr) {
        col.a.push_back(num ? vnum(clabj::NA) : Val());
      } else if (num || lgl) {
        col.a.push_back(*e);
      } else {
        col.a.push_back(chr(*e));
      }
    }
    t.add(k.c_str(), col);
  }
  return t.o;
}

// .fbiwhy() of .fbiapi(): the key never shown
std::string fbiwhy(const Val &r, const std::string &url, double wait) {
  const int st = rcode(r);
  if (st == 403) return "api.usa.gov refused the key (403): check FBI_API_KEY, or ask for a key at https://api.data.gov/signup/";
  if (st == 400) {
    return "api.usa.gov refused the request (400): an offense, place or year it does not serve, at " + url;
  }
  return why(r, url, "the data", wait);
}
std::string mask(std::string s, const std::string &key) {
  for (std::size_t at = 0; !key.empty() && (at = s.find(key, at)) != std::string::npos; at += 5) s.replace(at, key.size(), "<key>");
  return s;
}

bool fbiget(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  static const std::vector<std::string> ws = {"summarized", "arrest", "hate", "nibrs",
                                              "shr",        "property", "pe",  "agency"};
  int wk = 0, tk = 0;
  CK(ckarg(c, "what", ws, wk));
  CK(ckarg(c, "type", {"counts", "totals"}, tk));
  std::string url, key;
  CK(fbiurl(c, ws[wk], tk ? "totals" : "counts", url));
  CK(fbikey(c, key));
  double wt = 60;
  CK(waitarg(c, 60, wt));
  Val q = req(url, std::max(wt, 60.0), JMAX);
  Val &h = q.a[1];
  put(h, "X-Api-Key", vstr(key));
  put(q, "mask", vstr(key));
  const Val *r = nullptr;
  ASK(w.ask(q, r));
  if (!rok(*r)) return ckstop(c, "%s", mask(fbiwhy(*r, url, wt), key).c_str());
  Val j;
  if (!pjson(rstr(*r, "body"), j)) return ckstop(c, "api.usa.gov answered with something that is not JSON");
  out = ws[wk] == "agency" ? fbiags(j) : fbitidy(j);
  return true;
}

// the rows of fbiblk(): set, file, state, year, key, url, bytes
struct Blk {
  std::vector<Val> set, file, state, key, url;
  std::vector<double> year, bytes;
  void row(const std::string &s, const Val &f, const Val &st, double y, const std::string &k) {
    set.push_back(vstr(s));
    file.push_back(f);
    state.push_back(st);
    year.push_back(y);
    key.push_back(vstr(k));
    url.push_back(vstr(std::string(FBIAPP) + "/s3/signedurl?key=" + enc(k)));
    bytes.push_back(clabj::NA);
  }
};

int fbijs(Web &w, const std::string &f, Val &v) {
  return srjson(w, std::string(FBIAPP) + "/webapp/assets/JSON/" + f, "the list of files", v);
}
double fbinum(const Val &v) { return islist(v) ? (v.a.size() == 1 ? dbl1(v.a[0]) : clabj::NA) : dbl1(v); }

bool fbinib(Ctx &c, Web &w, Blk &b) {
  Val p, s;
  ASK(fbijs(w, "participation.json", p));
  ASK(fbijs(w, "states/states.json", s));
  const Val &st = el(s, "results"), &loc = el(p, "locations"), &py = el(p, "publication-year");
  if (!islist(loc) || py.t != Val::NUM || !islist(st)) {
    return ckstop(c, "the Crime Data Explorer sent a list of files it cannot read");
  }
  std::vector<std::string> nm, ab;
  for (const Val &x : st.a) {
    const Val n = chr(el(x, "state_name")), a = chr(el(x, "state_abbr"));
    std::string t = n.t == Val::STR ? n.s : "\x01";
    for (char &ch : t) ch = ch == ' ' ? '-' : static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    nm.push_back(t);
    ab.push_back(a.t == Val::STR ? a.s : "");
  }
  for (std::size_t i = 0; i < loc.k.size(); ++i) {
    std::size_t m = 0;
    while (m < nm.size() && nm[m] != loc.k[i]) ++m;
    const Val &n = el(loc.a[i], "nibrs");
    const double y0 = islist(n) ? fbinum(el(n, "initial-year")) : clabj::NA;
    if (m == nm.size() || ab[m].empty() || std::isnan(y0) || y0 > py.n) continue;
    std::vector<double> no;
    std::function<void(const Val &)> un = [&](const Val &x) {
      if (islist(x)) {
        for (const Val &e : x.a) un(e);
      } else {
        no.push_back(dbl1(x));
      }
    };
    un(el(n, "no-data-years"));
    for (double y = std::max(y0, 1985.0); y <= py.n; ++y) {
      if (std::find(no.begin(), no.end(), y) != no.end()) continue;
      char k[96];
      std::snprintf(k, sizeof k, "nibrs/incident/%d/%s-%d.zip", sat<int>(y), ab[m].c_str(), sat<int>(y));
      b.row("nibrs", vstr("incident"), vstr(ab[m]), y, k);
    }
  }
  return true;
}

bool fbisrs(Web &w, Blk &b) {
  Val m;
  ASK(fbijs(w, "downloads/masters.json", m));
  for (const Val *x : lists(m)) {
    const Val id = chr(el(*x, "id"));
    const double y0 = fbinum(el(*x, "minYear")), y1 = fbinum(el(*x, "maxYear"));
    if (id.t == Val::NUL || std::isnan(y0) || std::isnan(y1) || y1 < y0) continue;
    for (double y = y0; y <= y1; ++y) {
      b.row("srs", id, Val(), y, "master_files/" + id.s + "/" + id.s + "-" + std::to_string(sat<int>(y)) + ".zip");
    }
  }
  return true;
}

bool fbicol(Web &w, const std::string &set, Blk &b) {
  Val m;
  ASK(fbijs(w, std::string("downloads/") + (set == "hate" ? "hate-crime" : "leoka") + ".json", m));
  for (const Val *x : lists(el(m, "collections"))) {
    const Val &d = el(*x, "downloads");
    if (!islist(d)) continue;
    const Val id = chr(el(*x, "id"));
    for (std::size_t i = 0; i < d.a.size(); ++i) {
      if (d.a[i].t != Val::STR) continue;
      const std::string yr = d.t == Val::OBJ ? d.k[i] : "";
      const std::string k = set == "leoka" ? "leoka/" + yr + "/" + d.a[i].s : d.a[i].s;
      b.row(set, id, Val(), d.t == Val::OBJ ? asint(yr) : clabj::NA, k);
    }
  }
  return true;
}

Val fbialt() {
  const std::string k = "Jacob Kaplan's Concatenated Files: ", u = "Uniform Crime Reporting Program Data: ",
                    uu = "Uniform Crime Reporting (UCR) Program Data: ";
  Frame f;
  f.str("title", {"Uniform Crime Reporting Program Data Series",
                  "National Incident-Based Reporting System (NIBRS) Series",
                  k + u + "Offenses Known and Clearances by Arrest (Return A)",
                  k + "National Incident-Based Reporting System (NIBRS) Data", k + uu + "Arrests by Age, Sex, and Race",
                  k + uu + "Hate Crime Data", k + uu + "Supplementary Homicide Reports (SHR)",
                  k + u + "Law Enforcement Officers Killed and Assaulted (LEOKA)"});
  f.str("publisher", {"NACJD, ICPSR", "NACJD, ICPSR", "Kaplan, openICPSR", "Kaplan, openICPSR", "Kaplan, openICPSR",
                      "Kaplan, openICPSR", "Kaplan, openICPSR", "Kaplan, openICPSR"});
  static const char *const e[] = {"100707", "118281", "102263", "103500", "100699", "102180"};
  Val doi = varr(), url = varr();
  doi.a = {Val(), Val()};
  url.a = {vstr("https://www.icpsr.umich.edu/web/NACJD/series/57"),
           vstr("https://www.icpsr.umich.edu/web/NACJD/series/128")};
  for (const char *x : e) {
    doi.a.push_back(vstr(std::string("10.3886/E") + x));
    url.a.push_back(vstr(std::string("https://doi.org/10.3886/E") + x));
  }
  f.add("doi", doi);
  f.add("url", url);
  return f.o;
}

bool fbiblk(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  static const std::vector<std::string> ss = {"nibrs", "srs", "hate", "leoka", "alt"};
  int sk = 0;
  CK(ckarg(c, "set", ss, sk));
  const std::string set = ss[sk];
  // .fbistate()
  std::vector<std::string> states;
  if (c.has("state")) {
    if (set != "nibrs") return ckstop(c, "`state` is for the set \"nibrs\" only");
    const Val &s = c["state"];
    std::vector<const Val *> e;
    if (s.t == Val::ARR) {
      for (const Val &x : s.a) e.push_back(&x);
    } else {
      e.push_back(&s);
    }
    bool ok = !e.empty();
    for (const Val *x : e) {
      ok = ok && x->t == Val::STR && x->s.size() == 2 && std::isalpha(static_cast<unsigned char>(x->s[0])) &&
           std::isalpha(static_cast<unsigned char>(x->s[1]));
      if (ok) {
        std::string t = x->s;
        for (char &ch : t) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        states.push_back(t);
      }
    }
    if (!ok) return ckstop(c, "`state` must be two-letter state abbreviations");
  }
  Nv yr;
  if (c.has("year")) CK(cknum(c, c["year"], "year", yr, false, -HUGE_VAL, HUGE_VAL, false, true));
  std::string dir;
  if (c.has("dir")) {
    const Val &d = v1(c["dir"]);
    struct stat st;
    if (d.t != Val::STR || ::stat(d.s.c_str(), &st) != 0 || !(st.st_mode & S_IFDIR)) {
      return ckstop(c, "`dir` must be a folder that exists");
    }
    dir = d.s;
  }
  if (set == "alt") {
    out = fbialt();
    return true;
  }
  Blk b;
  if (set == "nibrs") {
    CK(fbinib(c, w, b));
  } else if (set == "srs") {
    CK(fbisrs(w, b));
  } else {
    CK(fbicol(w, set, b));
  }
  if (!done(out)) return true;
  Blk t;
  for (std::size_t i = 0; i < b.key.size(); ++i) {
    const bool sok = states.empty() || (b.state[i].t == Val::STR &&
                                        std::find(states.begin(), states.end(), b.state[i].s) != states.end());
    const bool yok = !c.has("year") || (!std::isnan(b.year[i]) &&
                                        std::find(yr.v.begin(), yr.v.end(), b.year[i]) != yr.v.end());
    if (!sok || !yok) continue;
    t.set.push_back(b.set[i]);
    t.file.push_back(b.file[i]);
    t.state.push_back(b.state[i]);
    t.year.push_back(b.year[i]);
    t.key.push_back(b.key[i]);
    t.url.push_back(b.url[i]);
    t.bytes.push_back(b.bytes[i]);
  }
  Val path = varr(), sha = varr();
  if (!dir.empty()) {
    double wt = 600;
    if (c.has("wait")) {
      const Val &v = v1(c["wait"]);
      wt = v.t == Val::NUM ? v.n : clabj::NaN;
    }
    for (std::size_t i = 0; i < t.key.size(); ++i) {
      const std::string k = t.key[i].s, p = dir + "/" + bname(k);
      Val s;
      ASK(srjson(w, t.url[i].s, "the file `" + k + "`", s));
      const Val u = s.t == Val::OBJ ? chr(el(s, k.c_str())) : Val();
      if (u.t == Val::NUL) return ckstop(c, "the FBI does not hold the file `%s`", k.c_str());
      bool over = false;
      CK(flag(c, "over", false, over));
      Val g;
      CK(srcget1(c, w, u, vstr(p), over, wt, g));
      if (!done(out)) return true;
      t.bytes[i] = el(g, "bytes").n;
      path.a.push_back(vstr(p));
      sha.a.push_back(el(g, "sha256"));
    }
  }
  Frame f;
  f.add("set", strcol(t.set));
  f.add("file", strcol(t.file));
  f.add("state", strcol(t.state));
  f.num("year", t.year);
  f.add("key", strcol(t.key));
  f.add("url", strcol(t.url));
  f.num("bytes", t.bytes);
  if (!dir.empty()) {
    f.add("path", path);
    f.add("sha256", sha);
  }
  out = f.o;
  return true;
}

// ---- updchk() (R/upd.R) --------------------------------------------------

// utils::compareVersion(a, b) > 0
bool vlater(const std::string &a, const std::string &b) {
  std::size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    long x = 0, y = 0;
    bool hx = i < a.size(), hy = j < b.size();
    while (i < a.size() && a[i] != '.') x = x * 10 + (a[i++] - '0');
    while (j < b.size() && b[j] != '.') y = y * 10 + (b[j++] - '0');
    if (hx && !hy) return true;
    if (!hx && hy) return false;
    if (x != y) return x > y;
    ++i;
    ++j;
  }
  return false;
}

// updver(): the version in a Location line, or ""
std::string updver(const std::string &loc) {
  std::string l = loc;
  while (!l.empty() && std::isspace(static_cast<unsigned char>(l.back()))) l.pop_back();
  const std::string t = "/releases/tag/v";
  const std::size_t at = l.rfind(t);
  if (at == std::string::npos) return "";
  const std::string v = l.substr(at + t.size());
  bool ok = !v.empty() && std::isdigit(static_cast<unsigned char>(v[0])) && v.back() != '.';
  for (std::size_t i = 0; ok && i < v.size(); ++i) {
    ok = std::isdigit(static_cast<unsigned char>(v[i])) || (v[i] == '.' && v[i + 1] != '.');
  }
  return ok ? v : "";
}

bool updchk(Ctx &c, Val &out) {
  Web w(c, out);
  CK(w.init());
  Val q = req("https://github.com/rootcoder007/crimlab/releases/latest", 2, 65536);
  set(q, "redir", vnum(0));
  put(q, "head", vbool(true));
  const Val *r = nullptr;
  ASK(w.ask(q, r));
  const std::string cur = CLAB_VERSION, v = updver(rstr(*r, "loc"));
  out = vobj();
  put(out, "current", vstr(cur));
  put(out, "latest", v.empty() ? Val() : vstr(v));
  put(out, "newer", vbool(!v.empty() && vlater(v, cur)));
  return true;
}

}  // namespace web
