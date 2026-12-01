// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The R entry points of the kernels of cbk.h (cxsim(), abcbf(), optbs())
// and of the draws of svk::rng that the tests compare with R's. Here R's
// evaluator is called back: the R functions of abcbf() and optbs() are
// evaluated inside R_UnwindProtect(), so that an error or an interrupt in
// them jumps back here first; the jump becomes a C++ exception that
// unwinds the kernel's frames, and the entry point then continues it
// with R_ContinueUnwind() once no C++ object is alive, so the caller sees
// the R error itself. The kernels draw from the session's own stream when
// R's generator is of its default kinds: the state of .Random.seed is
// read into svk::rng (the same generator), and written back before each
// call of an R function and read again after it, so the draws are those
// R made when these functions were written in R. The arguments are
// checked in R (R/cxsim.R, R/abcbf.R, R/rskopt.R, R/cbk.R).
#include <R.h>
#include <Rinternals.h>

#include <csetjmp>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "cbk.h"

namespace bcbk {

struct Jmp {};

SEXP doev(void *d) { return Rf_eval(static_cast<SEXP>(d), R_GlobalEnv); }
void undo(void *jb, Rboolean jump) {
  if (jump) std::longjmp(*static_cast<std::jmp_buf *>(jb), 1);
}
// call evaluated; Jmp thrown when R jumps out of it
SEXP reval(SEXP call, SEXP cont) {
  std::jmp_buf jb;
  if (setjmp(jb)) throw Jmp{};
  return R_UnwindProtect(doev, call, undo, &jb, cont);
}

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
  SEXP rsf, cont;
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
    SEXP call = PROTECT(Rf_lang2(rsf, st));
    reval(call, cont);
    UNPROTECT(2);
  }
  void take(svk::rng &g) {
    if (!on) return;
    SEXP call = PROTECT(Rf_lang1(rsf));
    SEXP st = PROTECT(reval(call, cont));
    if (TYPEOF(st) == INTSXP && XLENGTH(st) == 626) load(g, st);
    UNPROTECT(2);
  }
};

// a kernel run with R's jumps carried over its frames (see above)
template <class F>
SEXP guard(F f) {
  SEXP cont = PROTECT(R_MakeUnwindCont());
  SEXP out = R_NilValue;
  bool jumped = false;
  try {
    out = f(cont);
  } catch (const Jmp &) {
    jumped = true;
  }
  if (jumped) R_ContinueUnwind(cont);
  UNPROTECT(1);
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
  return guard([&](SEXP cont) -> SEXP {
    std::vector<double> o(REAL(obs), REAL(obs) + XLENGTH(obs));
    svk::rng g(1);
    Rs rs{rsf, cont};
    rs.init(g, st);
    cbk::Sim sim = [&](int h, int m, std::vector<double> &x, std::string &err) {
      rs.give(g);
      // each argument protected before the next is allocated: a
      // collection between the two would free the first
      SEXP hv = PROTECT(Rf_ScalarInteger(h));
      SEXP mv = PROTECT(Rf_ScalarInteger(m));
      SEXP call = PROTECT(Rf_lang3(simf, hv, mv));
      SEXP v = PROTECT(reval(call, cont));
      const int rc = rget(v, x, err);
      UNPROTECT(4);
      rs.take(g);
      return rc;
    };
    cbk::Dist dist;
    if (!Rf_isNull(distf)) {
      dist = [&](const std::vector<double> &x, int m, std::vector<double> &d, std::string &err) {
        SEXP xv = PROTECT(dvec(x));
        SEXP call = PROTECT(Rf_lang3(distf, xv, Rf_ScalarInteger(m)));
        rs.give(g);
        SEXP v = PROTECT(reval(call, cont));
        const int rc = rget(v, d, err);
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
  return guard([&](SEXP cont) -> SEXP {
    svk::rng g(1);
    Rs rs{rsf, cont};
    rs.init(g, st);
    cbk::Fit fit = [&](const std::vector<int> *r, std::string &err) {
      SEXP i = PROTECT(rows(r));
      SEXP call = PROTECT(Rf_lang2(fitf, i));
      rs.give(g);
      SEXP v = PROTECT(reval(call, cont));
      std::vector<double> x;
      const int rc = rget(v, x, err);
      UNPROTECT(3);
      rs.take(g);
      return rc;
    };
    cbk::Perf perf = [&](const std::vector<int> *r, std::vector<double> &x, std::string &err) {
      SEXP i = PROTECT(rows(r));
      SEXP call = PROTECT(Rf_lang2(perff, i));
      rs.give(g);
      SEXP v = PROTECT(reval(call, cont));
      const int rc = rget(v, x, err);
      UNPROTECT(3);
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
