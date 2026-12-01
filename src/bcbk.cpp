// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the kernels of cbk.h (cxsim(), abcbf(), optbs())
// and of the draws of svk::rng that the tests compare with R's. Here R's
// evaluator is called back: the R functions of abcbf() and optbs() are
// evaluated as .cbkev(f, ...) of R/cbk.R inside R_ToplevelExec(), so no
// R jump ever crosses a C++ frame: an error or an interrupt in them comes
// back as a condition object, which stops the kernel through its own
// failure path and is raised again in R once the kernel has returned and
// no C++ object is alive (a plain longjmp over C++ frames killed the
// process on Windows). The kernels draw from the session's own stream when
// R's generator is of its default kinds: the state of .Random.seed is
// read into svk::rng (the same generator), and written back before each
// call of an R function and read again after it, so the draws are those
// R made when these functions were written in R. The arguments are
// checked in R (R/cxsim.R, R/abcbf.R, R/rskopt.R, R/cbk.R).
#include <R.h>
#include <Rinternals.h>

#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "cbk.h"

namespace bcbk {

// box, owned by guard(): list(value, held condition, the namespace). Once a
// condition is held, no further R code is run.
bool held(SEXP box) { return VECTOR_ELT(box, 1) != R_NilValue; }

struct Cl {
  SEXP call, box;
};
void ev1(void *d) {
  const Cl *c = static_cast<const Cl *>(d);
  SET_VECTOR_ELT(c->box, 0, Rf_eval(c->call, VECTOR_ELT(c->box, 2)));
}
// call, built as .cbkev(f, ...), evaluated with no jump out of it: its
// value (kept in box), or R_NilValue with the condition held in box.
// R_ToplevelExec() returning FALSE (something escaped .cbkev) is held as
// an interrupt.
SEXP reval(SEXP call, SEXP box) {
  if (held(box)) return R_NilValue;
  Cl c{call, box};
  SET_VECTOR_ELT(box, 0, R_NilValue);
  if (!R_ToplevelExec(ev1, &c)) {
    SET_VECTOR_ELT(box, 1, Rf_ScalarLogical(TRUE));
    return R_NilValue;
  }
  SEXP v = VECTOR_ELT(box, 0);
  if (Rf_inherits(v, "condition")) {
    SET_VECTOR_ELT(box, 1, v);
    return R_NilValue;
  }
  return v;
}
SEXP evf(SEXP) { return Rf_install(".cbkev"); }

// An R answer of the wrappers in R/: numbers, or one string (the failure)
int rget(SEXP v, std::vector<double> &x, std::string &err) {
  if (TYPEOF(v) == STRSXP) {
    err = Rf_length(v) > 0 ? Rf_translateCharUTF8(STRING_ELT(v, 0)) : "";
    return 1;
  }
  SEXP d = PROTECT(Rf_coerceVector(v, REALSXP));
  x.assign(REAL(d), REAL(d) + XLENGTH(d));
  UNPROTECT(1);
  return 0;
}

SEXP rows(const std::vector<int> *r) {
  if (r == nullptr) return R_NilValue;
  SEXP v = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(r->size()));
  for (std::size_t i = 0; i < r->size(); ++i) INTEGER(v)[i] = (*r)[i] + 1;
  return v;
}

SEXP dvec(const std::vector<double> &x) {
  SEXP v = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(x.size()));
  if (!x.empty()) std::memcpy(REAL(v), x.data(), x.size() * sizeof(double));
  return v;
}

SEXP nlist(const std::vector<const char *> &nm, const std::vector<SEXP> &el) {
  const int n = static_cast<int>(nm.size());
  SEXP o = PROTECT(Rf_allocVector(VECSXP, n)), s = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; ++i) {
    SET_VECTOR_ELT(o, i, el[static_cast<std::size_t>(i)]);
    SET_STRING_ELT(s, i, Rf_mkChar(nm[static_cast<std::size_t>(i)]));
  }
  Rf_setAttrib(o, R_NamesSymbol, s);
  UNPROTECT(2);
  return o;
}

SEXP fail(const std::string &e) {
  SEXP m = PROTECT(Rf_mkString(e.c_str()));
  SEXP o = nlist({"err"}, {m});
  UNPROTECT(1);
  return o;
}

void seedof(svk::rng &g, SEXP s) { cbk::seed(g, Rf_asReal(s)); }

// The session's stream through rsf (.cbrs() of R/cbk.R): st is its state,
// c(kind, position, 624 words), or a seed when R's generator is of other
// kinds (then the kernel draws from that seed and R's stream is not
// touched).
struct Rs {
  SEXP rsf, box;
  int kind = 0;
  bool on = false;
  void init(svk::rng &g, SEXP st) {
    on = TYPEOF(st) == INTSXP && XLENGTH(st) == 626;
    if (!on) {
      seedof(g, st);
      return;
    }
    kind = INTEGER(st)[0];
    load(g, st);
  }
  static void load(svk::rng &g, SEXP st) {
    g.mti = INTEGER(st)[1];
    for (int j = 0; j < 624; ++j) g.mt[j] = static_cast<std::uint32_t>(INTEGER(st)[j + 2]);
  }
  void give(const svk::rng &g) {
    if (!on) return;
    SEXP st = PROTECT(Rf_allocVector(INTSXP, 626));
    INTEGER(st)[0] = kind;
    INTEGER(st)[1] = g.mti;
    for (int j = 0; j < 624; ++j) INTEGER(st)[j + 2] = static_cast<int>(g.mt[j]);
    SEXP call = PROTECT(Rf_lang3(evf(box), rsf, st));
    reval(call, box);
    UNPROTECT(2);
  }
  void take(svk::rng &g) {
    if (!on) return;
    SEXP call = PROTECT(Rf_lang2(evf(box), rsf));
    SEXP st = PROTECT(reval(call, box));
    if (TYPEOF(st) == INTSXP && XLENGTH(st) == 626) load(g, st);
    UNPROTECT(2);
  }
};

// the user's function: 1 when it failed (err) or a condition is held
int rcall(SEXP call, SEXP box, std::vector<double> &x, std::string &err) {
  SEXP v = PROTECT(reval(call, box));
  const int rc = held(box) ? 1 : rget(v, x, err);
  UNPROTECT(1);
  return rc;
}

// a kernel run (see above): f(box) has returned, so its C++ objects are
// gone, before a held condition is raised again: an error as itself
// (message and classes kept), an interrupt as R's interrupt
template <class F>
SEXP guard(F f) {
  SEXP box = PROTECT(Rf_allocVector(VECSXP, 3));
  // the package's namespace, where .cbkev is found (no kernel alive yet)
  SET_VECTOR_ELT(box, 2, R_FindNamespace(PROTECT(Rf_mkString("crimlab"))));
  UNPROTECT(1);
  SEXP out = PROTECT(f(box));
  SEXP c = VECTOR_ELT(box, 1);
  if (c != R_NilValue) {
    if (TYPEOF(c) == LGLSXP || !Rf_inherits(c, "error")) {
      UNPROTECT(2);
      Rf_onintr();  // returns only while R holds interrupts back
      return R_NilValue;
    }
    SEXP call = PROTECT(Rf_lang2(Rf_install("stop"), c));
    Rf_eval(call, R_BaseEnv);
  }
  UNPROTECT(2);
  return out;
}

}  // namespace bcbk
using namespace bcbk;

// k draws of one of the samplers of svk::rng from seed: kind 0 rbinom(k,
// a, b), 1 rnbinom(k, size = a, mu = b), 2 rpois(k, a), 3 rnorm(k, a, b),
// 4 sample.int(length(a), k, TRUE, a)
extern "C" SEXP C_clab_r_rdraw(SEXP kind, SEXP seed, SEXP k, SEXP a, SEXP b) {
  svk::rng g(1);
  seedof(g, seed);
  const int kd = Rf_asInteger(kind), n = Rf_asInteger(k);
  SEXP o = PROTECT(Rf_allocVector(REALSXP, n));
  double *x = REAL(o);
  if (kd == 4) {
    std::vector<double> p(REAL(a), REAL(a) + XLENGTH(a));
    std::vector<int> r(static_cast<std::size_t>(n));
    g.psamp(p, n, r.data());
    for (int i = 0; i < n; ++i) x[i] = r[static_cast<std::size_t>(i)];
  } else {
    const double av = Rf_asReal(a), bv = Rf_asReal(b);
    for (int i = 0; i < n; ++i) {
      x[i] = kd == 0 ? g.binom(av, bv) : kd == 1 ? g.nbinom(av, bv) : kd == 2 ? g.pois(av) : g.rnorm(av, bv);
    }
  }
  UNPROTECT(1);
  return o;
}

// One table of cxsim() from st: a seed, or the state returned by the call
// before (the 624 words of the twister and its position)
extern "C" SEXP C_clab_r_cxdraw(SEXP st, SEXP n, SEXP beta, SEXP ncl, SEXP sdcl, SEXP theta, SEXP b0, SEXP conf) {
  svk::rng g(1);
  if (TYPEOF(st) == INTSXP && XLENGTH(st) == 625) {
    for (int j = 0; j < 624; ++j) g.mt[j] = static_cast<std::uint32_t>(INTEGER(st)[j]);
    g.mti = INTEGER(st)[624];
  } else {
    seedof(g, st);
  }
  cbk::Cxt t;
  cbk::cxdraw(g, Rf_asInteger(n), Rf_asReal(beta), Rf_asInteger(ncl), Rf_asReal(sdcl), Rf_asReal(theta),
              Rf_asReal(b0), Rf_asReal(conf), t);
  SEXP s = PROTECT(Rf_allocVector(INTSXP, 625));
  for (int j = 0; j < 624; ++j) INTEGER(s)[j] = static_cast<int>(g.mt[j]);
  INTEGER(s)[624] = g.mti;
  SEXP age = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(t.age.size())));
  SEXP rc = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(t.rc.size())));
  for (std::size_t i = 0; i < t.age.size(); ++i) {
    INTEGER(age)[i] = t.age[i];
    INTEGER(rc)[i] = t.rc[i];
  }
  SEXP vm = PROTECT(dvec(t.vm)), cx = PROTECT(dvec(t.cx)), ml = PROTECT(dvec(t.male));
  SEXP o = nlist({"vm", "cx", "age", "male", "rc", "state"}, {vm, cx, age, ml, rc, s});
  UNPROTECT(6);
  return o;
}

// abcbf(): simf(h, m) gives the m x k summaries row by row (or the
// message of a failure), distf(x, m) the distances (NULL: Euclidean)
extern "C" SEXP C_clab_r_abcbf(SEXP obs, SEXP n, SEXP pr0, SEXP tol, SEXP q, SEXP st, SEXP simf, SEXP distf, SEXP rsf) {
  return guard([&](SEXP box) -> SEXP {
    std::vector<double> o(REAL(obs), REAL(obs) + XLENGTH(obs));
    svk::rng g(1);
    Rs rs{rsf, box};
    rs.init(g, st);
    cbk::Sim sim = [&](int h, int m, std::vector<double> &x, std::string &err) {
      rs.give(g);
      // each argument protected before the next is allocated: a
      // collection between the two would free the first
      SEXP hv = PROTECT(Rf_ScalarInteger(h));
      SEXP mv = PROTECT(Rf_ScalarInteger(m));
      SEXP call = PROTECT(Rf_lang4(evf(box), simf, hv, mv));
      const int rc = rcall(call, box, x, err);
      UNPROTECT(3);
      rs.take(g);
      return rc;
    };
    cbk::Dist dist;
    if (!Rf_isNull(distf)) {
      dist = [&](const std::vector<double> &x, int m, std::vector<double> &d, std::string &err) {
        SEXP xv = PROTECT(dvec(x));
        SEXP mv = PROTECT(Rf_ScalarInteger(m));
        SEXP call = PROTECT(Rf_lang4(evf(box), distf, xv, mv));
        rs.give(g);
        const int rc = rcall(call, box, d, err);
        UNPROTECT(3);
        rs.take(g);
        return rc;
      };
    }
    cbk::Abc r;
    std::string err;
    const bool ht = !Rf_isNull(tol);
    const bool ok = cbk::abcbf(o, Rf_asInteger(n), Rf_asReal(pr0), ht, Rf_asReal(q), ht ? Rf_asReal(tol) : 0, g, sim,
                               dist, r, err);
    rs.give(g);
    if (!ok) return fail(err);
    std::vector<SEXP> el;
    for (double v : {r.bf, r.rr, r.tol, r.a0, r.a1, r.n0, r.n1}) el.push_back(PROTECT(Rf_ScalarReal(v)));
    for (const std::vector<double> *v : {&r.q, &r.ptol, &r.pa0, &r.pa1, &r.pbf, &r.prr}) el.push_back(PROTECT(dvec(*v)));
    SEXP out = nlist({"bf", "rr", "tol", "a0", "a1", "n0", "n1", "q", "ptol", "pa0", "pa1", "pbf", "prr"}, el);
    UNPROTECT(static_cast<int>(el.size()));
    return out;
  });
}

// optbs(): fitf(i) fits to the rows i (NULL: the data) and gives TRUE or
// the message of a failure; perff(i) the measures of that model on the
// rows i (NULL: the data)
extern "C" SEXP C_clab_r_optbs(SEXP n, SEXP nb, SEXP st, SEXP fitf, SEXP perff, SEXP rsf) {
  return guard([&](SEXP box) -> SEXP {
    svk::rng g(1);
    Rs rs{rsf, box};
    rs.init(g, st);
    cbk::Fit fit = [&](const std::vector<int> *r, std::string &err) {
      SEXP i = PROTECT(rows(r));
      SEXP call = PROTECT(Rf_lang3(evf(box), fitf, i));
      rs.give(g);
      std::vector<double> x;
      const int rc = rcall(call, box, x, err);
      UNPROTECT(2);
      rs.take(g);
      return rc;
    };
    cbk::Perf perf = [&](const std::vector<int> *r, std::vector<double> &x, std::string &err) {
      SEXP i = PROTECT(rows(r));
      SEXP call = PROTECT(Rf_lang3(evf(box), perff, i));
      rs.give(g);
      const int rc = rcall(call, box, x, err);
      UNPROTECT(2);
      rs.take(g);
      return rc;
    };
    cbk::Obs r;
    std::string err;
    const bool ok = cbk::optbs(Rf_asInteger(n), Rf_asInteger(nb), g, fit, perf, r, err);
    rs.give(g);
    if (!ok) return fail(err);
    SEXP a = PROTECT(dvec(r.app)), o = PROTECT(dvec(r.opt)), c = PROTECT(dvec(r.corr)), s = PROTECT(dvec(r.se)),
         rp = PROTECT(dvec(r.rep)), k = PROTECT(Rf_ScalarInteger(r.k)), nk = PROTECT(Rf_ScalarInteger(r.nok));
    SEXP out = nlist({"app", "opt", "corr", "se", "rep", "k", "nok"}, {a, o, c, s, rp, k, nk});
    UNPROTECT(7);
    return out;
  });
}
