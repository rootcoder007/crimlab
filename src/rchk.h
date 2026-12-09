// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Helpers of the R binding (bind.cpp): the argument checks the R wrappers
// made, word for word, and the builders of R results. Every check stops
// with the condition stop(..., call. = FALSE) gives, raised by the entry
// point (glue.cpp) once the binding's frames are gone: no R jump crosses a
// C++ frame. Nothing here calls back into the R evaluator.
#ifndef CLAB_RCHK_H
#define CLAB_RCHK_H

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

// With R_NO_REMAP_RMATH (set where Rmath.h is included, so that its short
// names do not replace identifiers here) older R headers declare the normal
// quantile function as qnorm5 only; the library has it as Rf_qnorm5, and
// newer headers declare that name themselves, identically.
extern "C" double Rf_qnorm5(double, double, double, int, int);
// The same holds for every other Rmath function called here by its Rf_
// name (R 4.1's Rmath.h declares only the short names under
// R_NO_REMAP_RMATH): declared as the library exports them; newer
// headers repeat the same declarations.
extern "C" {
double Rf_dbinom(double, double, double, int);
double Rf_fround(double, double);
double Rf_lbeta(double, double);
double Rf_lchoose(double, double);
double Rf_lgammafn(double);
double Rf_pbeta(double, double, double, int, int);
double Rf_pbinom(double, double, double, int, int);
double Rf_pchisq(double, double, int, int);
double Rf_pf(double, double, double, int, int);
double Rf_pgamma(double, double, double, int, int);
double Rf_plogis(double, double, double, int, int);
double Rf_pnbinom(double, double, double, int, int);
double Rf_ppois(double, double, int, int);
double Rf_pt(double, double, int, int);
double Rf_qbeta(double, double, double, int, int);
double Rf_qchisq(double, double, int, int);
double Rf_qgamma(double, double, double, int, int);
double Rf_qpois(double, double, int, int);
double Rf_qt(double, double, int, int);
}

// Declared by R_ext/GraphicsDevice.h, which is not included here: raises
// R's interrupt (an API entry point, as Writing R Extensions lists it).
extern "C" void Rf_onintr(void);

namespace clab {

// Thrown by the error paths below when a kernel was interrupted: it
// unwinds the binding to its entry point (glue.cpp), which raises R's
// interrupt there.
struct Intr {};

constexpr double ninf = -std::numeric_limits<double>::infinity();

// The function an error belongs to: each R entry point (bind.cpp, glue.cpp)
// sets it first, and fail() and kchk() put it in front of every message,
// "vodtst: ...", so that no two functions raise the same message.
extern const char *who;

// older R headers have no R_PRINTF_FORMAT
#ifndef R_PRINTF_FORMAT
#define R_PRINTF_FORMAT(M, N)
#endif

// stop(<message>, call. = FALSE), prefixed with who. R_PRINTF_FORMAT (R's own macro) lets the
// compiler check every format against its arguments.
[[noreturn]] void fail(const char *fmt, ...) R_PRINTF_FORMAT(1, 2);
// Rf_error(<message>) (the call of the R function that made the .Call), as
// an Err.
[[noreturn]] void err(const char *fmt, ...) R_PRINTF_FORMAT(1, 2);

// An error of the binding, thrown by fail(), err() and kchk() and raised
// by the entry point (glue.cpp, raise()) after the binding has unwound, so
// that no R jump crosses its C++ frames. msg is the whole message (in R's
// transient memory, alive until the .Call returns); how 0 raises it with
// no call (stop(call. = FALSE)), 1 with the call of the R function that
// made the .Call (Rf_error()), 2 with the call parsed from src.
struct Err {
  const char *msg, *src;
  int how;
};
[[noreturn]] void raise(const Err &e);

// A warning of the binding (src: the call shown, parsed, or nullptr): kept
// and issued by the entry point after the binding has returned, or before
// its error, so that options(warn = 2) never jumps over C++ frames either.
struct Warn {
  std::string msg, src;
  bool call;
};
void warn(const char *src, const char *fmt, ...) R_PRINTF_FORMAT(2, 3);
// the warnings kept so far, and those kept since mark n issued (in order)
std::size_t nwarn();
void flush(std::size_t n);
// s with every byte outside a valid UTF-8 sequence written as <xx> (as
// .ckstop() writes it), so that a message quoting the input is valid text;
// s itself when it is valid, else R's transient memory.
const char *u8esc(const char *s);
// The R call in src, parsed (for conditions rebuilt on error paths).
SEXP lang(const char *src);
// A kernel's error code, raised with the call the old R wrapper made, src.
void kchk(int code, const char *src);
// Throws Intr when the kernel that returned code was interrupted; for the
// paths that go on after a failed kernel (a warning, a fallback).
void ichk(int code);
// as.character(x) for one double, into a buffer of n bytes.
void fmt(double x, char *buf, int n);
// A length as R prints it, into a buffer of n bytes.
void lfmt(double x, char *buf, int n);
// A length the kernels can take (they count in int): n itself when it is
// at most INT_MAX; longer is refused, never truncated, naming argument nm,
// or with the kernels' own out-of-range error when nm is null. Lengths come
// in as doubles, exact up to 2^53, so the check never overflows.
int ilen(double n, const char *nm);
// The length of argument nm, as ilen(): NULL, a function, an environment
// or anything else that is not a vector is refused in words first (R's own
// error for XLENGTH() of such an object names no argument).
int xlen(SEXP x, const char *nm);
// x, rounded to a double: no fused multiply-add across it.
double rd(double x);

// is.numeric(x).
bool isnum(SEXP x);
// anyNA(x) for an atomic vector or a list.
bool anyna(SEXP x);
// as.double(x) of a numeric x: x itself when it is double already.
SEXP dbl(SEXP x);
// A fresh double copy of a double vector without its attributes.
SEXP dcopy(SEXP x);
// Rf_allocVector(t, n) for a vector of n values sized by argument nm (a
// result as long as the caller asked for): when R cannot allocate it,
// "fn: not enough memory for `nm` values." instead of R's own message.
// Unprotected, as Rf_allocVector() returns it.
SEXP xalloc(SEXPTYPE t, R_xlen_t n, const char *nm);

// UTF-8 without NUL.
bool u8ok(const char *s, std::size_t len);

// The total of non-negative counts nm: refused when it is 0 ("`nm` has no
// what: every count is 0.") or too large for a double (a sum past
// 1.8e308 is not 0, however its shares would read).
void tot0(double tot, const char *nm, const char *what);

// A labelled vector (one with a "labels" attribute, as haven makes) holds
// codes, not values: it is refused, naming argument nm, with a request to
// decode it first; so is text that is not UTF-8. num(), one(), p01(),
// whole(), lgl() and ref() call it.
void unlab(SEXP x, const char *nm);

// .num(): finite numbers, of length len (unless len < 0), all at least lo
// (above lo when open). Returns as.double(x).
SEXP num(SEXP x, const char *nm, R_xlen_t len = -1, double lo = ninf,
         bool open = false);
// A vector argument given as a matrix or array with more than one
// dimension above 1 is refused, naming argument nm; a one-row or
// one-column matrix is read as the vector it holds.
void vec(SEXP x, const char *nm);
// x[1] as a double when is.numeric(x) and length(x) == 1, NA otherwise.
double val1(SEXP x);
// .one(): one number strictly between lo and hi.
double one(SEXP x, const char *nm, double lo, double hi);
// .p01(): one number from 0 to 1.
double p01(SEXP x, const char *nm);
// .whole(): one whole number from lo up to .Machine$integer.max.
int whole(SEXP x, const char *nm, int lo);
// .lgl(): TRUE or FALSE, n of them, no NA.
void lgl(SEXP x, const char *nm, R_xlen_t n);
// .ref(): the group named or numbered by ref, one-based. A factor ref is
// read by its label, never by its code. an and what name the argument and
// what it picks in the messages ("`ref` names no group: x.").
int ref(SEXP r, SEXP nms, int n, const char *an = "ref", const char *what = "group");
// as.character(seq_len(n)).
SEXP seqs(R_xlen_t n);
// as.character(seq_len(n)) written into the first n elements of the
// character vector s, made at once (n at most INT_MAX).
void dec(SEXP s, R_xlen_t n);

// Sums in a fixed order, compensated (Neumaier) while finite: the same on
// every platform. R's sum() accumulates in long double where the platform
// has one, so the old values could differ from these in the last bits.
double nsum(const double *x, R_xlen_t n);
// mean(): the sum over n, then one correction pass, as R does (in double).
double nmean(const double *x, R_xlen_t n);
// 10^y as R's ^ gives it (y == 2 is x * x, otherwise R_pow).
double rpow(double x, double y);

// A string as a sort key: the text in UTF-8 (bytes for "bytes" strings,
// which equal only "bytes" strings), NA before all others.
struct Key {
  const char *s;  // nullptr for NA
  int b;          // 1 for a "bytes" string
};
Key key(SEXP c);
int kcmp(const Key &a, const Key &b);
// match() and == on two strings.
bool seql(SEXP a, SEXP b);
// Whether a character vector repeats a value, as seql() compares them:
// sorted keys, O(n log n) (a test of every pair took minutes at 1e5).
bool srep(SEXP x);
// as.character(x) of atomic or list x; R_NilValue for a classed object the
// old code converted only through an S3 method (Date, POSIXt, difftime).
SEXP labs(SEXP x);

// A data frame from the list of columns cols, named nm. Attributes are set
// in the order data.frame() sets them (names, class, row.names), or in the
// order a column added later leaves them (names, row.names, class) when
// late; row names are the compact c(NA, -n).
SEXP frame(SEXP cols, const char *const *nm, bool late = false);
// A named double vector.
SEXP nvec(int n, const char *const *nm, const double *v);
// A named list of the n elements already in x.
SEXP nlist(SEXP x, const char *const *nm);
// A named list of the n values v (unprotected, as Rf_allocVector()).
SEXP lst(int n, const char *const *nm, SEXP *v);
// A data frame of k double columns of length n, named nm; col[j] points
// at column j, to be filled.
SEXP dframe(int k, int n, const char *const *nm, double **col);
// The return code rc of a kernel: an interrupt is raised, and a failure
// is an error with the message of clab_strerror(), or with dom for
// CLAB_EDOM when dom is given.
void kc(int rc, const char *dom = nullptr);
// The same without the check for an interrupt: a failure is an error
// with msg, or with the message of clab_strerror() when msg is null.
void km(int rc, const char *msg = nullptr);

}  // namespace clab

#endif
