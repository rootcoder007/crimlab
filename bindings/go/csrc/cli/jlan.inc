// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// goprob(), acatlg(), lmspd() and bayord() (R/lan.R) for clab_jrun(): the
// arguments checked and the results laid out as R's; the numbers are those
// of src/lan.h, which the R package computes too. In R a seed left out is
// drawn from R's generator; here it is needed.

namespace vr {
namespace ln {

using lan::bm;
using lan::chol;
using lan::cp;
using lan::Dat;
using lan::eta;
using lan::hess;
using lan::map;
using lan::Map;
using lan::Ml;
using lan::mm;
using lan::Mod;
using lan::Pr;
using lan::prob;
using lan::qf;
using lan::rs;
using lan::Strs;
using lan::tab;
using lan::Tab;
using lan::Vec;
using lan::vinv;
using lan::wald;

// The checks of gologt() for data, y, x, par and lev.
inline bool dat(Ctx &c, Dat &o) {
  Val d;
  CK(ax::dat(c, c["data"], "data", d));
  ax::Cols yc, x;
  CK(ax::acol(c, d, "y", {1}, false, yc));
  CK(ax::acol(c, d, "x", {}, false, x));
  Vec xm;
  CK(ax::amat(c, d, x, xm));
  o.pv.assign(x.size(), 0);
  if (c.has("par")) {
    const Val pa = ax::asarr(c["par"]);
    bool ok = !pa.a.empty();
    Strs seen;
    for (const Val &e : pa.a) {
      ok = ok && e.t == Val::STR && ax::has(x, e.s) && !ax::has(seen, e.s);
      if (ok) seen.push_back(e.s);
    }
    if (!ok) return ckstop(c, "`par` must name columns of `x`, each once");
    for (std::size_t k = 0; k < x.size(); ++k) o.pv[k] = ax::has(seen, x[k]) ? 1 : 0;
  }
  const Val &ya = *ax::fc(d, yc[0]);
  CK(gol::lev(c, ya, yc[0], o.lv));
  o.n = sat<int>(ax::nr(d));
  o.M = sat<int>(o.lv.size());
  o.xn = x;
  const std::size_t n = zz(o.n);
  o.y.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    o.y[i] = sat<int>(std::find(o.lv.begin(), o.lv.end(), ax::vlab(ya.a[i])) - o.lv.begin()) + 1;
  }
  o.x1.assign(n * (x.size() + 1), 1.0);
  for (std::size_t q = 0; q < xm.size(); ++q) o.x1[n + q] = xm[q];
  return true;
}

constexpr const char *npd =
    "the information matrix is not positive definite: collinear columns in `x`, or levels of `y` that the covariates "
    "separate";

inline bool ml(Ctx &c, const Dat &d, bool acat, double psd, int maxit, Ml &o) {
  return lan::ml(d, acat, psd, maxit, o) || ckstop(c, "%s", npd);
}

// The term and threshold labels of the parameters.
inline void labs(const Dat &d, const Map &mp, Strs &term, Strs &thr) {
  term.clear();
  thr.clear();
  for (std::size_t u = 0; u < mp.col.size(); ++u) {
    term.push_back(mp.col[u] == 0 ? "(Intercept)" : d.xn[zz(mp.col[u]) - 1]);
    const int t = mp.thr[u];
    thr.push_back(t == 0 ? "all" : d.lv[zz(t) - 1] + "|" + d.lv[zz(t)]);
  }
}

// The table of a fit laid out as gologt()'s (.lanout()).
inline Val coef(const Ml &k, const Dat &d, double z, Strs &term, Strs &thr, Vec &se) {
  labs(d, k.mp, term, thr);
  const std::size_t P = k.th.size();
  Vec zv(P), pr(P), lo(P), hi(P);
  se.assign(P, 0.0);
  for (std::size_t u = 0; u < P; ++u) {
    const double e = k.th[u], s = std::sqrt(k.v[u + P * u]);
    se[u] = s;
    zv[u] = e / s;
    pr[u] = 2 * clab_pnorm(-std::fabs(zv[u]));
    lo[u] = e - z * s;
    hi[u] = e + z * s;
  }
  Frame f;
  f.str("term", term);
  f.str("thr", thr);
  f.num("est", k.th);
  f.num("se", se);
  f.num("z", zv);
  f.num("p", pr);
  f.num("lo", lo);
  f.num("hi", hi);
  return f.o;
}

// level, strictly between 0 and 1.
inline bool level(Ctx &c, double &lv) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d));
  if (d[0] <= 0 || d[0] >= 1) return ckstop(c, "`level` must be strictly between 0 and 1");
  lv = d[0];
  return true;
}
// The seed of the package's generator: needed here.
inline bool seed(Ctx &c, double &s) {
  if (!c.has("seed")) return c.fail("`seed` is needed outside R: one whole number from 0.");
  const Val &o = c["seed"];
  const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
  const double v = e.t == Val::NUM ? e.n : NaN;
  if (std::isnan(v) || v < 0 || v != std::floor(v) || v >= 9007199254740992.0) {
    return c.fail("`seed` must be one whole number from 0, below 2^53.");
  }
  s = v;
  return true;
}

// A matrix given as an array of rows, without a refusal.
inline bool qmat(const Val &o, int &nr, int &nc, Vec &v) {
  int dim[2] = {-1, -1};
  if (o.t != Val::ARR || o.a.empty() || o.a[0].t != Val::ARR || !shape(o, 2, dim, 0)) return false;
  v.assign(zz(dim[0]) * zz(dim[1]), 0.0);
  bool bad = false;
  fill(o, 2, dim, 0, 0, 1, v, bad, true);
  nr = dim[0];
  nc = dim[1];
  return true;
}
inline bool strs(const Val &o, Strs &s) {
  s.clear();
  if (o.t != Val::ARR) return false;
  for (const Val &e : o.a) {
    if (e.t != Val::STR) return false;
    s.push_back(e.s);
  }
  return true;
}
constexpr const char *badfit = "`fit` must be a result of gologt(), acatlg(), bayord() or lgtreg()";

inline bool fmo(Ctx &c, const Val &fit, Mod &m) {
  const Val &cf = col(fit, "coef");
  Strs tm, tr;
  const Val &ev = col(cf, "est");
  int nr = 0, nc = 0;
  bool ok = strs(col(cf, "term"), tm) && strs(col(cf, "thr"), tr) && ev.t == Val::ARR && isnum(ev) &&
            !tm.empty() && tm.size() == tr.size() && vlen(ev) == tm.size() && qmat(col(fit, "vcov"), nr, nc, m.v) &&
            zz(nr) == tm.size() && zz(nc) == tm.size() && strs(ax::asarr(col(fit, "lev")), m.lev);
  const std::size_t P = tm.size();
  int J = 0;
  for (std::size_t u = 0; ok && u < P; ++u) J += tm[u] == "(Intercept)" ? 1 : 0;
  if (!ok || J < 1 || zz(J) != m.lev.size() - 1) return ckstop(c, "%s", badfit);
  std::vector<int> pv;
  for (std::size_t u = 0; u < P; ++u) {
    if (tm[u] == "(Intercept)" || ax::has(m.cov, tm[u])) continue;
    m.cov.push_back(tm[u]);
    int any = 0;
    for (std::size_t w = 0; w < P; ++w) any = any || (tm[w] == tm[u] && tr[w] == "all");
    pv.push_back(any);
  }
  m.mp = map(pv, J);
  m.J = J;
  m.th = dbl(ev);
  const Val &dv = col(fit, "draws");
  if (dv.t != Val::NUL) {
    ok = qmat(dv, nr, nc, m.dr) && zz(nc) == P;
    m.S = zz(nr);
  }
  if (m.mp.col.size() != P || !ok) return ckstop(c, "%s", badfit);
  const Val &fm = col(fit, "fam");
  const Val &fe = fm.t == Val::ARR && fm.a.size() == 1 ? fm.a[0] : fm;
  m.acat = fe.t == Val::STR && fe.s == "acat";
  return true;
}

inline bool fml(Ctx &c, const Val &fit, Mod &m) {
  const Val &cf = col(fit, "coef");
  bool ok = cf.t == Val::OBJ && cf.a.size() >= 2 && col(fit, "dev").t != Val::NUL;
  for (const Val &e : cf.a) ok = ok && e.t == Val::NUM;
  if (!ok) return ckstop(c, "%s", badfit);
  if (!c.has("x")) return ckstop(c, "`x` is needed with a fit of lgtreg(): the matrix it was given");
  Nv x;
  CK(cknum(c, c["x"], "x", x, false));
  const std::size_t n = x.nr < 0 ? x.n() : zz(x.nr), p = x.nr < 0 ? 1 : zz(x.nc);
  if (p != cf.a.size() - 1) return ckstop(c, "`x` must have the %d columns of the fit", sat<int>(cf.a.size()) - 1);
  Vec x1(n * (p + 1), 1.0);
  for (std::size_t q = 0; q < n * p; ++q) x1[n + q] = x.v[q];
  m.th.clear();
  for (const Val &e : cf.a) m.th.push_back(e.n);
  m.mp = map(std::vector<int>(p, 0), 1);
  m.J = 1;
  if (!lan::lgv(m.th, x1, n, m.v)) return ckstop(c, "the covariance of the fit is singular");
  m.lev = {"0", "1"};
  m.cov.assign(cf.k.begin() + 1, cf.k.end());
  m.acat = false;
  return true;
}

inline bool fm(Ctx &c, Mod &m) {
  const Val &fit = c["fit"];
  const Val &cf = fit.t == Val::OBJ ? col(fit, "coef") : nul;
  if (cf.t == Val::OBJ && col(cf, "term").t != Val::NUL && col(cf, "est").t != Val::NUL) return fmo(c, fit, m);
  return fml(c, fit, m);
}

// goprob()'s three tables.
inline Val tabs(std::size_t np, std::size_t ref, const Strs &lev, const Tab &t) {
  const std::vector<std::size_t> &ot = t.ot;
  const std::size_t M = lev.size();
  std::vector<int> pp, po, pr;
  Strs lp, lo;
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      pp.push_back(sat<int>(i) + 1);
      lp.push_back(lev[q]);
    }
  }
  for (std::size_t i : ot) {
    for (std::size_t q = 0; q < M; ++q) {
      po.push_back(sat<int>(i) + 1);
      pr.push_back(sat<int>(ref) + 1);
      lo.push_back(lev[q]);
    }
  }
  static const char *const pn[] = {"p", "se", "lo", "hi"}, *const dn[] = {"d", "se", "lo", "hi"},
                           *const rn[] = {"r", "se", "lo", "hi"};
  Frame a, b, r;
  a.ints("prof", pp.data(), pp.size());
  a.str("lev", lp);
  for (int k = 0; k < 4; ++k) a.num(pn[k], t.c[k]);
  for (Frame *f : {&b, &r}) {
    f->ints("prof", po.data(), po.size());
    f->ints("ref", pr.data(), pr.size());
    f->str("lev", lo);
  }
  for (int k = 0; k < 4; ++k) {
    b.num(dn[k], t.c[4 + k]);
    r.num(rn[k], t.c[8 + k]);
  }
  Val o = vobj();
  put(o, "prob", a.o);
  put(o, "diff", b.o);
  put(o, "ratio", r.o);
  return o;
}

// nsim coefficient vectors th + L z (.lansim()), nsim x P column-major.
inline bool sim(Ctx &c, const Mod &m, std::size_t nsim, double sd, Vec &out) {
  return lan::sim(m, nsim, sd, out) || ckstop(c, "the covariance of the fit is not positive definite");
}

}  // namespace ln

bool acatlg(Ctx &c, Val &out) {
  ln::Dat d;
  CK(ln::dat(c, d));
  double lvl = 0;
  CK(ln::level(c, lvl));
  Nv mi;
  CK(cknumd(c, "maxit", 100, mi, 1, 10000, false, true));
  const int mx = sat<int>(mi[0]);
  ln::Ml k;
  CK(ln::ml(c, d, true, Inf, mx, k));
  const int J = d.M - 1;
  int fr = 0;
  for (int v : d.pv) fr += v == 0 ? 1 : 0;
  double lr[3] = {NA, NA, NA};
  if (fr > 0) {
    ln::Dat d0 = d;
    d0.pv.assign(d.pv.size(), 1);
    ln::Ml k0;
    CK(ln::ml(c, d0, true, Inf, mx, k0));
    lr[0] = std::fmax(2 * (k.ll - k0.ll), 0.0);
    lr[1] = static_cast<double>(fr) * (J - 1);
    lr[2] = clab_pchisq(lr[0], lr[1], 0);
  }
  ln::Strs term, thr;
  ln::Vec se, ws, wf, wp;
  const Val cf = ln::coef(k, d, clab_qnorm(0.5 + 0.5 * lvl), term, thr, se);
  ln::wald(k, d, ws, wf, wp);
  Frame w;
  w.str("term", d.xn);
  w.num("stat", ws);
  w.num("df", wf);
  w.num("p", wp);
  const double np = static_cast<double>(k.th.size()), ll = k.ll;
  static const char *const lrn[] = {"stat", "df", "p"}, *const fn[] = {"loglik", "aic", "bic", "iter", "conv"};
  const double ft[5] = {ll, -2 * ll + 2 * np, -2 * ll + std::log(static_cast<double>(d.n)) * np,
                        static_cast<double>(k.iter), static_cast<double>(k.conv)};
  out = vobj();
  put(out, "coef", cf);
  put(out, "wald", w.o);
  put(out, "lr", nvec(3, lrn, lr));
  put(out, "fit", nvec(5, fn, ft));
  put(out, "vcov", vmat(k.v, sat<int>(k.th.size()), sat<int>(k.th.size())));
  put(out, "lev", vstrs(d.lv));
  put(out, "n", vnum(d.n));
  put(out, "fam", vstr("acat"));
  return true;
}

bool goprob(Ctx &c, Val &out) {
  ln::Mod m;
  CK(ln::fm(c, m));
  Val d;
  CK(ax::dat(c, c["at"], "at", d));
  ln::Strs miss;
  for (const std::string &v : m.cov) {
    if (!ax::fc(d, v)) miss.push_back(v);
  }
  if (!miss.empty()) return ckstop(c, "`at` has no column for %s", ax::join(miss, ", ").c_str());
  ln::Vec xm;
  CK(ax::amat(c, d, m.cov, xm));
  const std::size_t np = ax::nr(d);
  ln::Vec x1(np * (m.cov.size() + 1), 1.0);
  for (std::size_t q = 0; q < xm.size(); ++q) x1[np + q] = xm[q];
  Nv rf, ns;
  CK(cknumd(c, "ref", 1, rf, 1, static_cast<double>(np), false, true));
  double lvl = 0;
  CK(ln::level(c, lvl));
  CK(cknumd(c, "nsim", 0, ns, 0, 1e6, false, true));
  if (ns[0] == 1) return ckstop(c, "`nsim` must be 0 or at least 2");
  const std::size_t ref = static_cast<std::size_t>(rf[0]) - 1, nsim = static_cast<std::size_t>(ns[0]);
  if (m.S > 0) {
    out = ln::tabs(np, ref, m.lev, lan::sims(m, x1, np, ref, m.dr, m.S, lvl, true));
    return true;
  }
  if (nsim > 0) {
    double sd = 0;
    CK(ln::seed(c, sd));
    ln::Vec dr;
    CK(ln::sim(c, m, nsim, sd, dr));
    out = ln::tabs(np, ref, m.lev, lan::sims(m, x1, np, ref, dr, nsim, lvl, false));
    return true;
  }
  out = ln::tabs(np, ref, m.lev, lan::del(m, x1, np, ref, clab_qnorm(0.5 + 0.5 * lvl)));
  return true;
}

bool lmspd(Ctx &c, Val &out) {
  using ln::Vec;
  Nv yv, xv;
  CK(cknum(c, c["y"], "y", yv, false));
  CK(cknum(c, asmat(c["x"]), "x", xv, false));
  bool in = true;
  CK(flagd(c, "int", true, in));
  // int = NULL or NA is refused in R: a null that is given is not the
  // default here
  for (const std::string &k : c.in->k) {
    if (k == "int" && !c.has("int")) return ckstop(c, "`int` must be TRUE or FALSE");
  }
  const std::size_t n = yv.n(), xr = xv.nr < 0 ? xv.n() : zz(xv.nr), xc = xv.nr < 0 ? 1 : zz(xv.nc);
  if (xr != n) return ckstop(c, "`x` must have one row per value of `y`, %d", sat<int>(n));
  const std::size_t k = xc + (in ? 1 : 0);
  if (n < k + 2) return ckstop(c, "at least %d units are needed", sat<int>(k) + 2);
  Wcsr w;
  CK(wreadx(c, c["w"], sat<int>(n), w));
  Vec x1(n * k, 1.0);
  for (std::size_t q = 0; q < n * xc; ++q) x1[(in ? n : 0) + q] = xv.v[q];
  lan::Wt wt{w.rp, w.ci, w.w};
  lan::Lm o;
  switch (lan::lmsp(yv.v, x1, n, k, wt, o)) {
    case 3:
      return ckstop(c, "`w` has no positive weight: Moran's I is undefined");
    case 1:
      return ckstop(c, "the columns of `x` are collinear");
    case 2:
      return ckstop(c, "the fit leaves no residual: `y` is a combination of `x`");
    default:
      break;
  }
  const Vec &st = o.st;
  const double dn = static_cast<double>(n), dk = static_cast<double>(k);
  const Vec df = {1, 1, 1, 1, 2};
  Vec pv(5);
  for (std::size_t j = 0; j < 5; ++j) pv[j] = clab_pchisq(st[j], df[j], 0);
  Frame lm;
  lm.str("test", {"lmerr", "lmlag", "rlmerr", "rlmlag", "sarma"});
  lm.num("stat", st);
  lm.num("df", df);
  lm.num("p", pv);
  static const char *const mn[] = {"i", "e", "v", "z", "p"}, *const fn[] = {"n", "k", "s2", "s0"};
  const double mo[5] = {o.mi, o.ei, o.vi, o.z, clab_pnorm(-o.z)}, fv[4] = {dn, dk, o.s2, o.s0};
  out = vobj();
  put(out, "moran", nvec(5, mn, mo));
  put(out, "lm", lm.o);
  put(out, "fit", nvec(4, fn, fv));
  return true;
}

bool bayord(Ctx &c, Val &out) {
  using ln::Vec;
  int fam = 0;
  CK(ckarg(c, "fam", {"acat", "cum"}, fam));
  const bool acat = fam == 0;
  ln::Dat d;
  CK(ln::dat(c, d));
  double psd = 5;
  if (c.has("psd")) {
    const Val &o = c["psd"];
    const Vec v = isnum(o) ? dbl(o) : Vec();
    if (v.size() != 1 || std::isnan(v[0]) || !(v[0] > 0)) return ckstop(c, "`psd` must be one positive number, or Inf");
    psd = v[0];
  }
  Nv ch, it, wm;
  CK(cknumd(c, "chains", 4, ch, 1, 64, false, true));
  CK(cknumd(c, "iter", 1000, it, 4, 1e6, false, true));
  CK(cknumd(c, "warm", 500, wm, 0, 1e6, false, true));
  double lvl = 0;
  CK(ln::level(c, lvl));
  bool keep = false;
  CK(flagd(c, "keep", false, keep));
  double sd = 0;
  CK(ln::seed(c, sd));
  ln::Ml k;
  CK(ln::ml(c, d, acat, psd, 100, k));
  const std::size_t P = k.th.size(), C = static_cast<std::size_t>(ch[0]), S = static_cast<std::size_t>(it[0]);
  lan::Bay b;
  lan::bay(d, k, acat, psd, C, S, static_cast<std::size_t>(wm[0]), sd, lvl, b);
  const std::size_t N = S * C;
  ln::Strs term, thr;
  Vec se;
  ln::coef(k, d, clab_qnorm(0.5 + 0.5 * lvl), term, thr, se);
  static const char *const sn[] = {"est", "med", "sd", "lo", "hi", "rhat", "ess"};
  Frame cf, md;
  cf.str("term", term);
  cf.str("thr", thr);
  for (int j = 0; j < 7; ++j) cf.num(sn[j], b.st[j]);
  md.str("term", term);
  md.str("thr", thr);
  md.num("est", k.th);
  md.num("se", se);
  static const char *const fn[] = {"acc", "div", "eps", "steps", "chains", "iter", "warm", "psd", "seed"};
  const double fv[9] = {b.acc, b.div, b.eps, static_cast<double>(b.nl), ch[0], it[0], wm[0], psd, sd};
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "mode", md.o);
  put(out, "vcov", vmat(b.vc, sat<int>(P), sat<int>(P)));
  put(out, "lev", vstrs(d.lv));
  put(out, "n", vnum(d.n));
  put(out, "fit", nvec(9, fn, fv));
  put(out, "fam", vstr(acat ? "acat" : "cum"));
  if (keep) put(out, "draws", vmat(b.dr, sat<int>(N), sat<int>(P)));
  return true;
}

}  // namespace vr
