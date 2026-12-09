// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Small predicates and a compensated sum shared by the kernel families
// outside core.cpp, and the poll of the host's interrupt check. Nothing
// here allocates.
#ifndef CLAB_KUTIL_H
#define CLAB_KUTIL_H

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

// The C boundary. The body of every clab_* function stands between
// CLAB_TRY and CLAB_CATCH(v) (CLAB_CATCHV for a void one): a failed
// allocation inside it (std::bad_alloc, or any other exception) returns v
// (CLAB_ENOMEM, NaN or -1) and is recorded for clab_jrun() (kutil::oomset),
// so that no exception crosses into C, Python, Go, Rust or Java. In the R
// package (CLAB_R) the entry points of glue.cpp catch it instead, with the
// function's name; without exceptions (the WebAssembly build) there is
// nothing to catch and the program's new-handler answers (cli/jrun.cpp).
#if (defined(__cpp_exceptions) || defined(_CPPUNWIND)) && !defined(CLAB_R)
#define CLAB_TRY try
#define CLAB_CATCH(v)            \
  catch (const kutil::Stop &) {  \
    return v;                    \
  }                              \
  catch (...) {                  \
    kutil::oomset();             \
    return v;                    \
  }
#define CLAB_CATCHV              \
  catch (const kutil::Stop &) {  \
  }                              \
  catch (...) {                  \
    kutil::oomset();             \
  }
#else
#define CLAB_TRY
#define CLAB_CATCH(v)
#define CLAB_CATCHV
#endif

namespace kutil {

// An allocation failed in a clab_* function of this thread (oomset), and
// whether one has since the last oomtake(), which clears it.
void oomset() noexcept;
bool oomtake() noexcept;

// Counts are int after their checks against INT_MAX; the sizes made from
// them are 64-bit.
static_assert(sizeof(int) == 4 && sizeof(std::int64_t) == 8, "int is 32 bits, std::int64_t 64");

// The most cells (doubles or ints) that one object sized by a count of the
// caller may hold: 2^26, 512 MB of doubles, the bound of pedlr()'s tables.
// Counts whose product passes it (draws times the values of one draw,
// points per block times blocks, ...) are refused before anything is made.
constexpr double maxcell = 67108864.0;

// x, rounded to a double by a volatile store: a product passed through it
// is never fused into the sum that follows (arm64 and other targets with a
// fused multiply-add), so from + i * by is the double R's seq() gives.
inline double rd(double x) noexcept {
  volatile double v = x;
  return v;
}
inline bool pos(double x) noexcept { return std::isfinite(x) && x > 0.0; }
inline bool nonneg(double x) noexcept { return std::isfinite(x) && x >= 0.0; }
// Every value of v[0..n) the same: a variance computed from such data is
// rounding error (the mean of n copies of 0.1 is not 0.1), so a test of
// the sum of squares against 0 does not see it.
inline bool cnst(const double *v, long n) noexcept {
  for (long i = 1; i < n; ++i) {
    if (v[i] != v[0]) return false;
  }
  return true;
}
// One observation of the negative binomial log likelihood (mean mu,
// size th). For a whole count the ratio of gamma functions is written as
// a sum of log1p terms: lgamma(y + th) - lgamma(th) loses every digit of
// the answer once th is large (at th = 1e10 each lgamma is about 2e11),
// and the size is often at its upper bound when the counts are not
// overdispersed.
inline double nbll(double y, double mu, double th) noexcept {
  double a;
  if (y >= 0 && y == std::floor(y) && y <= 1e5) {
    a = 0;
    for (double j = 0; j < y; j += 1) a += std::log1p((j - mu) / (th + mu));
  } else {
    a = std::lgamma(y + th) - std::lgamma(th) - y * std::log(th + mu);
  }
  return a - std::lgamma(y + 1) - th * std::log1p(mu / th) + (y > 0 ? y * std::log(mu) : 0.0);
}

// The squared distance between the farthest corners of the box around
// the n points is finite: else the distances overflow and an optimiser fed
// them starts from infinite parameters.
inline bool span(const double *x, const double *y, int n) noexcept {
  if (n < 1) return true;
  double x0 = x[0], x1 = x[0], y0 = y[0], y1 = y[0];
  for (int i = 1; i < n; ++i) {
    x0 = std::fmin(x0, x[i]);
    x1 = std::fmax(x1, x[i]);
    y0 = std::fmin(y0, y[i]);
    y1 = std::fmax(y1, y[i]);
  }
  const double dx = x1 - x0, dy = y1 - y0;
  return std::isfinite(dx * dx + dy * dy);
}

inline double nan() noexcept {
  return std::numeric_limits<double>::quiet_NaN();
}

// Neumaier's compensated sum: s + c carries the exact sum of the terms to
// within one rounding of the result for any order of magnitudes (Neumaier
// 1974, doi:10.1002/zamm.19740540106).
struct ksum {
  double s = 0.0, c = 0.0;
  void add(double x) noexcept {
    const double t = s + x;
    c += std::fabs(s) >= std::fabs(x) ? (s - t) + x : (x - t) + s;
    s = t;
  }
  double val() const noexcept { return s + c; }
};

// A tail of Binomial(n, p) at g: P(X >= g) when up, P(X <= g) otherwise,
// as the incomplete beta ratio (src/dst.cpp), so its work does not grow
// with n; p >= 1 is a point mass at n.
double btail(double g, double n, double p, bool up);

// The quantile of the negative binomial (size s, probability p) at a in
// the lower tail: the smallest whole y with P(X <= y) >= a, as R's
// qnbinom(); NaN outside the domain or past 2^53. A bounded search (about
// 160 evaluations of the distribution function at most). Defined in
// dst.cpp.
double qnbin(double a, double s, double p);

// The poll of a long loop (resampling, simulation, iterative fitting, a
// scan over pairs): w is the work done since the last poll, in element
// operations roughly. The host's check (clab_onintr) runs once the work
// adds up to its interval, or once 0.2 s have passed since it last ran
// (the clock read on a poll of 2^14 operations or more and on every 64th
// poll), so a poll costs an addition and a loop whose polls undercount its
// work still reaches the host about five times a second. True once the host
// has asked to stop, and on every later poll until the host clears it
// (clab_intrd): the kernel then returns CLAB_EINTR at once, its outputs
// unspecified, every object it made destroyed on the way out. Without a
// check (the command-line program) never true. Defined in kutil.cpp.
bool stop(double w);

// The poll of a loop in a helper that has no code to return (a
// factorisation, a distance matrix, the steps of an optimiser called by
// many kernels): stop(w), and once the host has asked to stop, Stop is
// thrown. It unwinds the kernel, destroying what it made, to the host's
// entry point, which catches it (src/glue.cpp, py/ext/clab.cpp) and raises
// the host's interrupt; a clab_* function returns its CLAB_CATCH value for
// it, and the caller finds clab_intrd() set. Without exceptions (the
// WebAssembly build) there is no host check, and intr() only counts.
struct Stop {};
inline void intr(double w) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
  if (stop(w)) throw Stop{};
#else
  static_cast<void>(stop(w));
#endif
}

// The digamma and trigamma functions for x > 0 (NaN otherwise): the
// recurrence up to x >= 10, then the asymptotic series to the x^-12 term
// (error below 1e-14). Defined in cnt.cpp, where the negative binomial
// fits use them; for any kernel that needs them.
double digam(double x);
double trigam(double x);

// In-place heapsort of a[0..n) under the strict order less(a, b): no
// recursion, O(n log n), the same order on every platform.
template <class T, class L>
void hsort(T *a, int n, L less) {
  auto sift = [&](int i, int m) {
    for (;;) {
      int c = 2 * i + 1;
      if (c >= m) return;
      if (c + 1 < m && less(a[c], a[c + 1])) ++c;
      if (!less(a[i], a[c])) return;
      const T t = a[i];
      a[i] = a[c];
      a[c] = t;
      i = c;
    }
  };
  for (int i = n / 2 - 1; i >= 0; --i) sift(i, n);
  for (int m = n - 1; m > 0; --m) {
    const T t = a[0];
    a[0] = a[m];
    a[m] = t;
    sift(0, m);
  }
}

// The uniforms off .. off + n - 1 of clab_unif(seed) (splitmix64, whose
// k-th draw depends on seed and k alone) into out: a bootstrap takes the
// draws of one replicate at a time, never all R x n at once (16 GB for a
// bootstrap of 1e5 samples of 20000 rows, and an int count that wraps).
inline void unifs(double seed, std::uint64_t off, std::size_t n, double *out) {
  std::uint64_t s = static_cast<std::uint64_t>(seed) + off * 0x9E3779B97F4A7C15ULL;
  for (std::size_t i = 0; i < n; ++i) {
    s += 0x9E3779B97F4A7C15ULL;
    std::uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    out[i] = static_cast<double>(z >> 11) * 0x1.0p-53;
  }
}

// xorshift64* (Vigna 2016, doi:10.1145/2845077) seeded through splitmix64;
// 53-bit uniforms in [0, 1). Small, fast and identical everywhere.
struct rng {
  std::uint64_t s;
  explicit rng(std::uint64_t seed) {
    std::uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    s = (z ^ (z >> 31)) | 1ULL;  // never 0, the one fixed point
  }
  std::uint64_t next() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
  }
  double unif() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
  // an integer in [0, m), m >= 1, without modulo bias (Lemire's rejection
  // on the high bits would need 128-bit products; plain rejection instead)
  int below(int m) {
    const std::uint64_t mm = static_cast<std::uint64_t>(m);
    const std::uint64_t lim = (~0ULL) - (~0ULL) % mm;
    std::uint64_t v;
    do {
      v = next();
    } while (v >= lim);
    return static_cast<int>(v % mm);
  }
};

// R_zeroin2() of R's uniroot() (maxiter 1000), given f at both ends.
template <class F>
double zeroin(double a, double b, double fa, double fb, F f, double tol) {
  if (fa == 0.0) return a;
  if (fb == 0.0) return b;
  double c = a, fc = fa;
  for (int it = 0; it <= 1000; ++it) {
    const double prev = b - a;
    if (std::fabs(fc) < std::fabs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    const double tola = 2 * DBL_EPSILON * std::fabs(b) + tol / 2;
    double step = (c - b) / 2;
    if (std::fabs(step) <= tola || fb == 0.0) return b;
    if (std::fabs(prev) >= tola && std::fabs(fa) > std::fabs(fb)) {
      double p = 0., q = 0.;
      const double cb = c - b;
      if (a == c) {
        const double t1 = fb / fa;
        p = cb * t1;
        q = 1.0 - t1;
      } else {
        const double qq = fa / fc, t1 = fb / fc, t2 = fb / fa;
        p = t2 * (cb * qq * (qq - t1) - (b - a) * (t1 - 1.0));
        q = (qq - 1.0) * (t1 - 1.0) * (t2 - 1.0);
      }
      if (p > 0.0) {
        q = -q;
      } else {
        p = -p;
      }
      if (p < (0.75 * cb * q - std::fabs(tola * q) / 2) && p < std::fabs(prev * q / 2)) step = p / q;
    }
    if (std::fabs(step) < tola) step = step > 0.0 ? tola : -tola;
    a = b;
    fa = fb;
    b += step;
    fb = f(b);
    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
      c = a;
      fc = fa;
    }
  }
  return b;
}

// The Wilson score interval for x successes in m > 0 trials at normal
// quantile z (NaN ends for m not above 0): the set of p with
// (x - m p)^2 <= z^2 m p (1 - p). With d = m + z^2, centre
// c = (x + z^2 / 2) / d and half-width h = (z / d) sqrt(x (m - x) / m +
// z^2 / 4), c^2 - h^2 = x^2 / (m d), so the lower end is x^2 / (m d) /
// (c + h), with no cancellation, and the upper 1 minus the same for m - x:
// x = 0 gives lo = 0 and x = m gives hi = 1 exactly, on every platform
// (c - h formed directly is 1.6e-18 at x = 0 where a fused multiply-add
// rounds it). The one copy of every Wilson interval of the package.
inline void wilson(double x, double m, double z, double *lo, double *hi) {
  if (!(m > 0.0)) {
    *lo = *hi = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  const double z2 = z * z, d = m + z2, y = m - x;
  const double h = (z / d) * std::sqrt(x * y / m + 0.25 * z2);
  const double cx = (x + 0.5 * z2) / d, cy = (y + 0.5 * z2) / d;
  *lo = x * x / (m * d) / (cx + h);
  *hi = 1.0 - y * y / (m * d) / (cy + h);
}

}  // namespace kutil

#endif
