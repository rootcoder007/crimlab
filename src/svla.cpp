// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, the shared part of the scaling and count-dynamics kernels:
// the node tree of svk.h, dense algebra, R's random numbers and the
// distribution functions, the argument readers and the kernel table.
#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <limits>

#include "crimlab.h"
#include "kutil.h"
#include "sgk.h"
#include "srat.h"
#include "svk.h"

namespace svk {

const Node *Node::at(const char *name) const {
  for (std::size_t i = 0; i < nm.size() && i < l.size(); ++i) {
    if (nm[i] == name) return l[i].k == NUL ? nullptr : &l[i];
  }
  return nullptr;
}

Node &Node::add(const char *name, Node v) {
  k = LIST;
  nm.emplace_back(name);
  l.push_back(std::move(v));
  return l.back();
}

Node num(double x) {
  Node n;
  n.k = Node::NUM;
  n.d.assign(1, x);
  return n;
}

Node ival(double x) {
  Node n = num(x);
  n.k = Node::INT;
  return n;
}

Node lgl(bool b) {
  Node n = num(b ? 1.0 : 0.0);
  n.k = Node::LGL;
  return n;
}

Node str(const std::string &x) {
  Node n;
  n.k = Node::STR;
  n.s.assign(1, x);
  return n;
}

Node vec(const std::vector<double> &x) {
  Node n;
  n.k = Node::NUM;
  n.d = x;
  return n;
}

Node strs(const std::vector<std::string> &x) {
  Node n;
  n.k = Node::STR;
  n.s = x;
  return n;
}

Node ivec(const std::vector<double> &x) {
  Node n = vec(x);
  n.k = Node::INT;
  return n;
}

Node list() {
  Node n;
  n.k = Node::LIST;
  return n;
}

Node mnode(const Mat &m) {
  Node n = vec(m.v);
  n.dim = {m.r, m.c};
  return n;
}

Node anode(const std::vector<double> &x, int a, int b, int c) {
  Node n = vec(x);
  n.dim = {a, b, c};
  return n;
}

Mat mul(const Mat &a, const Mat &b) {
  Mat o(a.r, b.c);
  for (int j = 0; j < b.c; ++j) {
    kutil::intr(static_cast<double>(a.c) * a.r);
    for (int k = 0; k < a.c; ++k) {
      const double x = b(k, j);
      if (x == 0.0) continue;
      for (int i = 0; i < a.r; ++i) o(i, j) += a(i, k) * x;
    }
  }
  return o;
}

Mat tmul(const Mat &a, const Mat &b) {
  Mat o(a.c, b.c);
  for (int i = 0; i < a.c; ++i) {
    kutil::intr(static_cast<double>(b.c) * a.r);
    for (int j = 0; j < b.c; ++j) {
      double s = 0;
      for (int k = 0; k < a.r; ++k) s += a(k, i) * b(k, j);
      o(i, j) = s;
    }
  }
  return o;
}

Mat mult(const Mat &a, const Mat &b) { return mul(a, tr(b)); }

Mat tr(const Mat &a) {
  Mat o(a.c, a.r);
  for (int i = 0; i < a.r; ++i) {
    for (int j = 0; j < a.c; ++j) o(j, i) = a(i, j);
  }
  return o;
}

Mat eye(int n) {
  Mat o(n, n);
  for (int i = 0; i < n; ++i) o(i, i) = 1.0;
  return o;
}

namespace {

// The sign of column j of v (and of u, when given) such that the largest
// component of v's column is positive.
void sgn(Mat &v, int j, Mat *u) {
  int b = 0;
  for (int i = 1; i < v.r; ++i) {
    if (std::fabs(v(i, j)) > std::fabs(v(b, j)) * (1 + 1e-12)) b = i;
  }
  if (v(b, j) >= 0) return;
  for (int i = 0; i < v.r; ++i) v(i, j) = -v(i, j);
  if (u) {
    for (int i = 0; i < u->r; ++i) (*u)(i, j) = -(*u)(i, j);
  }
}

}  // namespace

void eigsym(const Mat &a0, std::vector<double> &val, Mat &vec) {
  const int n = a0.r;
  Mat a = a0;
  vec = eye(n);
  for (int sweep = 0; sweep < 100; ++sweep) {
    double off = 0, tot = 0;
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) {
        tot += a(i, j) * a(i, j);
        if (i != j) off += a(i, j) * a(i, j);
      }
    }
    if (off <= 1e-32 * tot || off == 0.0) break;
    for (int p = 0; p < n - 1; ++p) {
      kutil::intr(static_cast<double>(n - p) * 3 * n);
      for (int q = p + 1; q < n; ++q) {
        const double apq = a(p, q);
        if (apq == 0.0) continue;
        const double th = (a(q, q) - a(p, p)) / (2 * apq);
        const double t = (th >= 0 ? 1.0 : -1.0) / (std::fabs(th) + std::sqrt(th * th + 1));
        const double c = 1 / std::sqrt(t * t + 1), s = t * c;
        for (int k = 0; k < n; ++k) {
          const double akp = a(k, p), akq = a(k, q);
          a(k, p) = c * akp - s * akq;
          a(k, q) = s * akp + c * akq;
        }
        for (int k = 0; k < n; ++k) {
          const double apk = a(p, k), aqk = a(q, k);
          a(p, k) = c * apk - s * aqk;
          a(q, k) = s * apk + c * aqk;
        }
        for (int k = 0; k < n; ++k) {
          const double vkp = vec(k, p), vkq = vec(k, q);
          vec(k, p) = c * vkp - s * vkq;
          vec(k, q) = s * vkp + c * vkq;
        }
      }
    }
  }
  std::vector<int> o(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) o[static_cast<std::size_t>(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return a(x, x) > a(y, y); });
  Mat v2(n, n);
  val.assign(static_cast<std::size_t>(n), 0.0);
  for (int j = 0; j < n; ++j) {
    const int s = o[static_cast<std::size_t>(j)];
    val[static_cast<std::size_t>(j)] = a(s, s);
    for (int i = 0; i < n; ++i) v2(i, j) = vec(i, s);
    sgn(v2, j, nullptr);
  }
  vec = v2;
}

void svd(const Mat &a, Mat &u, std::vector<double> &d, Mat &v) {
  if (a.r < a.c) {
    svd(tr(a), v, d, u);
    for (int j = 0; j < static_cast<int>(d.size()); ++j) {
      sgn(v, j, &u);  // the sign rule is on the right vectors
    }
    return;
  }
  const int m = a.r, n = a.c;
  Mat w = a;
  Mat vv = eye(n);
  for (int sweep = 0; sweep < 100; ++sweep) {
    bool rot = false;
    for (int p = 0; p < n - 1; ++p) {
      kutil::intr(static_cast<double>(n - p) * 3 * (m + n));
      for (int q = p + 1; q < n; ++q) {
        double al = 0, be = 0, ga = 0;
        for (int i = 0; i < m; ++i) {
          al += w(i, p) * w(i, p);
          be += w(i, q) * w(i, q);
          ga += w(i, p) * w(i, q);
        }
        if (ga == 0.0 || std::fabs(ga) <= 1e-15 * std::sqrt(al * be)) continue;
        rot = true;
        const double ze = (be - al) / (2 * ga);
        const double t = (ze >= 0 ? 1.0 : -1.0) / (std::fabs(ze) + std::sqrt(1 + ze * ze));
        const double c = 1 / std::sqrt(1 + t * t), s = c * t;
        for (int i = 0; i < m; ++i) {
          const double x = w(i, p), y = w(i, q);
          w(i, p) = c * x - s * y;
          w(i, q) = s * x + c * y;
        }
        for (int i = 0; i < n; ++i) {
          const double x = vv(i, p), y = vv(i, q);
          vv(i, p) = c * x - s * y;
          vv(i, q) = s * x + c * y;
        }
      }
    }
    if (!rot) break;
  }
  std::vector<double> nr(static_cast<std::size_t>(n));
  for (int j = 0; j < n; ++j) {
    double s = 0;
    for (int i = 0; i < m; ++i) s += w(i, j) * w(i, j);
    nr[static_cast<std::size_t>(j)] = std::sqrt(s);
  }
  std::vector<int> o(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) o[static_cast<std::size_t>(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return nr[static_cast<std::size_t>(x)] > nr[static_cast<std::size_t>(y)]; });
  u = Mat(m, n);
  v = Mat(n, n);
  d.assign(static_cast<std::size_t>(n), 0.0);
  for (int j = 0; j < n; ++j) {
    const int s = o[static_cast<std::size_t>(j)];
    const double dj = nr[static_cast<std::size_t>(s)];
    d[static_cast<std::size_t>(j)] = dj;
    for (int i = 0; i < n; ++i) v(i, j) = vv(i, s);
    for (int i = 0; i < m; ++i) u(i, j) = dj > 0 ? w(i, s) / dj : 0.0;
    sgn(v, j, &u);
  }
}

bool chol(const Mat &a, Mat &r) {
  const int n = a.r;
  r = Mat(n, n);
  for (int j = 0; j < n; ++j) {
    kutil::intr(static_cast<double>(n) * (j + 1));
    double s = a(j, j);
    for (int k = 0; k < j; ++k) s -= r(k, j) * r(k, j);
    if (!(s > 0)) return false;
    r(j, j) = std::sqrt(s);
    for (int i = j + 1; i < n; ++i) {
      double t = a(j, i);
      for (int k = 0; k < j; ++k) t -= r(k, j) * r(k, i);
      r(j, i) = t / r(j, j);
    }
  }
  return true;
}

bool solve(const Mat &a0, const Mat &b, Mat &x) {
  const int n = a0.r;
  Mat a = a0;
  x = b;
  std::vector<int> piv(static_cast<std::size_t>(n));
  for (int k = 0; k < n; ++k) {
    kutil::intr(static_cast<double>(n - k) * (n + x.c));
    int p = k;
    for (int i = k + 1; i < n; ++i) {
      if (std::fabs(a(i, k)) > std::fabs(a(p, k))) p = i;
    }
    if (a(p, k) == 0.0) return false;
    if (p != k) {
      for (int j = 0; j < n; ++j) std::swap(a(k, j), a(p, j));
      for (int j = 0; j < x.c; ++j) std::swap(x(k, j), x(p, j));
    }
    for (int i = k + 1; i < n; ++i) {
      const double f = a(i, k) / a(k, k);
      if (f == 0.0) continue;
      for (int j = k; j < n; ++j) a(i, j) -= f * a(k, j);
      for (int j = 0; j < x.c; ++j) x(i, j) -= f * x(k, j);
    }
  }
  for (int j = 0; j < x.c; ++j) {
    for (int i = n - 1; i >= 0; --i) {
      double s = x(i, j);
      for (int k = i + 1; k < n; ++k) s -= a(i, k) * x(k, j);
      x(i, j) = s / a(i, i);
    }
  }
  double mx = 0, mn = std::numeric_limits<double>::infinity();
  for (int i = 0; i < n; ++i) {
    mx = std::max(mx, std::fabs(a(i, i)));
    mn = std::min(mn, std::fabs(a(i, i)));
  }
  return n == 0 || mn > mx * 1e-14;
}

bool inv(const Mat &a, Mat &x) { return solve(a, eye(a.r), x); }

bool lsq(const Mat &x0, const std::vector<double> &y0, std::vector<double> &b) {
  const int m = x0.r, n = x0.c;
  if (m < n) return false;
  Mat a = x0;
  std::vector<double> y = y0;
  // what is left of a column after those before it, against its own norm
  std::vector<double> on(static_cast<std::size_t>(n), 0.0);
  for (int k = 0; k < n; ++k) {
    for (int i = 0; i < m; ++i) on[static_cast<std::size_t>(k)] += a(i, k) * a(i, k);
  }
  for (int k = 0; k < n; ++k) {
    kutil::intr(static_cast<double>(n - k) * m);
    double nr = 0;
    for (int i = k; i < m; ++i) nr += a(i, k) * a(i, k);
    nr = std::sqrt(nr);
    if (!(nr > 1e-7 * std::sqrt(on[static_cast<std::size_t>(k)]))) return false;
    const double al = a(k, k) > 0 ? -nr : nr;
    std::vector<double> v(static_cast<std::size_t>(m - k));
    for (int i = k; i < m; ++i) v[static_cast<std::size_t>(i - k)] = a(i, k);
    v[0] -= al;
    double vn = 0;
    for (double e : v) vn += e * e;
    if (vn == 0.0) continue;
    for (int j = k; j < n; ++j) {
      double s = 0;
      for (int i = k; i < m; ++i) s += v[static_cast<std::size_t>(i - k)] * a(i, j);
      s = 2 * s / vn;
      for (int i = k; i < m; ++i) a(i, j) -= s * v[static_cast<std::size_t>(i - k)];
    }
    double s = 0;
    for (int i = k; i < m; ++i) s += v[static_cast<std::size_t>(i - k)] * y[static_cast<std::size_t>(i)];
    s = 2 * s / vn;
    for (int i = k; i < m; ++i) y[static_cast<std::size_t>(i)] -= s * v[static_cast<std::size_t>(i - k)];
  }
  b.assign(static_cast<std::size_t>(n), 0.0);
  for (int i = n - 1; i >= 0; --i) {
    double s = y[static_cast<std::size_t>(i)];
    for (int k = i + 1; k < n; ++k) s -= a(i, k) * b[static_cast<std::size_t>(k)];
    b[static_cast<std::size_t>(i)] = s / a(i, i);
  }
  return true;
}

Mat pinv(const Mat &a, double tol) {
  Mat u, v;
  std::vector<double> d;
  svd(a, u, d, v);
  Mat o(a.c, a.r);
  for (std::size_t k = 0; k < d.size(); ++k) {
    kutil::intr(static_cast<double>(a.c) * a.r);
    if (!(d[k] > tol)) continue;
    const int kk = static_cast<int>(k);
    for (int i = 0; i < a.c; ++i) {
      for (int j = 0; j < a.r; ++j) o(i, j) += v(i, kk) * u(j, kk) / d[k];
    }
  }
  return o;
}

double det(const Mat &a0) {
  const int n = a0.r;
  Mat a = a0;
  double s = 1;
  for (int k = 0; k < n; ++k) {
    kutil::intr(static_cast<double>(n - k) * n);
    int p = k;
    for (int i = k + 1; i < n; ++i) {
      if (std::fabs(a(i, k)) > std::fabs(a(p, k))) p = i;
    }
    if (a(p, k) == 0.0) return 0.0;
    if (p != k) {
      for (int j = 0; j < n; ++j) std::swap(a(k, j), a(p, j));
      s = -s;
    }
    s *= a(k, k);
    for (int i = k + 1; i < n; ++i) {
      const double f = a(i, k) / a(k, k);
      for (int j = k; j < n; ++j) a(i, j) -= f * a(k, j);
    }
  }
  return s;
}

// --- R's generators ------------------------------------------------------

rng::rng(int seed) {
  std::uint32_t w = static_cast<std::uint32_t>(seed);
  for (int j = 0; j < 50; ++j) w = 69069u * w + 1u;
  w = 69069u * w + 1u;  // the first word is the position, reset to 624
  for (int j = 0; j < 624; ++j) {
    w = 69069u * w + 1u;
    mt[j] = w;
  }
  mti = 624;
}

rng rng::big(double seed) {
  if (std::fabs(seed) <= 2147483647.0) return rng(static_cast<int>(seed));
  double r = std::fmod(seed, 2147483648.0);
  if (r < 0) r += 2147483648.0;
  rng lo(static_cast<int>(r));
  const rng hi(-static_cast<int>(std::floor(seed / 2147483648.0)));
  const std::uint32_t na = 0x80000000u;
  for (int j = 0; j < 624; ++j) {
    const std::uint32_t a = lo.mt[j], b = hi.mt[(j + 1) % 624], w = a ^ b;
    lo.mt[j] = (a == na || b == na || w == na) ? 1u : w;
  }
  lo.mti = 624;
  return lo;
}

double rng::unif() {
  static const std::uint32_t mag[2] = {0x0u, 0x9908b0dfu};
  std::uint32_t y;
  if (mti >= 624) {
    int kk;
    for (kk = 0; kk < 624 - 397; ++kk) {
      y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
      mt[kk] = mt[kk + 397] ^ (y >> 1) ^ mag[y & 0x1u];
    }
    for (; kk < 623; ++kk) {
      y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
      mt[kk] = mt[kk + (397 - 624)] ^ (y >> 1) ^ mag[y & 0x1u];
    }
    y = (mt[623] & 0x80000000u) | (mt[0] & 0x7fffffffu);
    mt[623] = mt[396] ^ (y >> 1) ^ mag[y & 0x1u];
    mti = 0;
  }
  y = mt[mti++];
  y ^= (y >> 11);
  y ^= (y << 7) & 0x9d2c5680u;
  y ^= (y << 15) & 0xefc60000u;
  y ^= (y >> 18);
  const double x = static_cast<double>(y) * 2.3283064365386963e-10;
  const double i2 = 2.328306437080797e-10;
  if (x <= 0.0) return 0.5 * i2;
  if (1.0 - x <= 0.0) return 1.0 - 0.5 * i2;
  return x;
}

namespace {

// qnorm() as R has it for norm_rand(): AS241 (Wichura 1988) with the
// coefficient 5226.495278852854561 of R's nmath where AS241 prints
// 5226.495278852545561 (clab_qnorm()), so that a normal draw is R's to
// the last bit; the two differ by about 1e-16 in the central branch.
double rqn(double p) {
  const double q = p - 0.5;
  if (std::fabs(q) > 0.425) return qnorm(p);
  const double r = 0.180625 - q * q;
  return q *
         (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r +
              45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r +
           133.14166789178437745) * r + 3.387132872796366608) /
         (((((((r * 5226.495278852854561 + 28729.085735721942674) * r + 39307.89580009271061) * r +
              21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r +
           42.313330701600911252) * r + 1.0);
}

}  // namespace

double rng::norm() {
  const double big = 134217728;  // 2^27
  double u = unif();
  u = static_cast<int>(big * u) + unif();
  return rqn(u / big);
}

double rng::expo() {
  static double q[16];
  static bool done = false;
  if (!done) {
    // q[k] = sum_{i = 1}^{k + 1} log(2)^i / i!
    double t = 1, acc = 0;
    for (int k = 0; k < 16; ++k) {
      t *= 0.693147180559945309417232121458 / (k + 1);
      acc += t;
      q[k] = acc;
    }
    q[15] = 1.0;
    done = true;
  }
  double a = 0;
  double u = unif();
  while (u <= 0.0 || u >= 1.0) u = unif();
  for (;;) {
    u += u;
    if (u > 1.0) break;
    a += q[0];
  }
  u -= 1.0;
  if (u <= q[0]) return a + u;
  int i = 0;
  double us = unif(), um = us;
  do {
    us = unif();
    if (um > us) um = us;
    ++i;
  } while (u > q[i]);
  return a + um * q[0];
}

double rng::gamma(double a, double scale) {
  const double sqrt32 = 5.656854, exp_m1 = 0.36787944117144233;
  const double q1 = 0.04166669, q2 = 0.02083148, q3 = 0.00801191, q4 = 0.00144121, q5 = -7.388e-5,
               q6 = 2.4511e-4, q7 = 2.424e-4;
  const double a1 = 0.3333333, a2 = -0.250003, a3 = 0.2000062, a4 = -0.1662921, a5 = 0.1423657,
               a6 = -0.1367177, a7 = 0.1233795;
  if (std::isnan(a) || std::isnan(scale)) return kutil::nan();
  if (a <= 0.0 || scale <= 0.0) {
    if (scale == 0.0 || a == 0.0) return 0.0;
    return kutil::nan();
  }
  if (!std::isfinite(a) || !std::isfinite(scale)) return std::numeric_limits<double>::infinity();
  double e, p, q, r, t, u, v, w, x, ret;
  if (a < 1.0) {
    e = 1.0 + exp_m1 * a;
    for (;;) {
      p = e * unif();
      if (p >= 1.0) {
        x = -std::log((e - p) / a);
        if (expo() >= (1.0 - a) * std::log(x)) break;
      } else {
        x = std::exp(std::log(p) / a);
        if (expo() >= x) break;
      }
    }
    return scale * x;
  }
  if (a != aa) {
    aa = a;
    s2 = a - 0.5;
    s = std::sqrt(s2);
    dd = sqrt32 - s * 12.0;
  }
  t = norm();
  x = s + 0.5 * t;
  ret = x * x;
  if (t >= 0.0) return scale * ret;
  u = unif();
  if (dd * u <= t * t * t) return scale * ret;
  if (a != aaa) {
    aaa = a;
    r = 1.0 / a;
    q0 = ((((((q7 * r + q6) * r + q5) * r + q4) * r + q3) * r + q2) * r + q1) * r;
    if (a <= 3.686) {
      b = 0.463 + s + 0.178 * s2;
      si = 1.235;
      c = 0.195 / s - 0.079 + 0.16 * s;
    } else if (a <= 13.022) {
      b = 1.654 + 0.0076 * s2;
      si = 1.68 / s + 0.275;
      c = 0.062 / s + 0.024;
    } else {
      b = 1.77;
      si = 0.75;
      c = 0.1515 / s;
    }
  }
  if (x > 0.0) {
    v = t / (s + s);
    if (std::fabs(v) <= 0.25) {
      q = q0 + 0.5 * t * t * ((((((a7 * v + a6) * v + a5) * v + a4) * v + a3) * v + a2) * v + a1) * v;
    } else {
      q = q0 - s * t + 0.25 * t * t + (s2 + s2) * std::log(1.0 + v);
    }
    if (std::log(1.0 - u) <= q) return scale * ret;
  }
  for (;;) {
    e = expo();
    u = unif();
    u = u + u - 1.0;
    t = u < 0.0 ? b - si * e : b + si * e;
    if (t >= -0.71874483771719) {
      v = t / (s + s);
      if (std::fabs(v) <= 0.25) {
        q = q0 + 0.5 * t * t * ((((((a7 * v + a6) * v + a5) * v + a4) * v + a3) * v + a2) * v + a1) * v;
      } else {
        q = q0 - s * t + 0.25 * t * t + (s2 + s2) * std::log(1.0 + v);
      }
      if (q > 0.0) {
        w = std::expm1(q);
        if (c * std::fabs(u) <= w * std::exp(e - 0.5 * t * t)) break;
      }
    }
  }
  x = s + 0.5 * t;
  return scale * x * x;
}

double rng::index(double dn) {
  if (dn <= 0) return 0.0;
  const int bits = static_cast<int>(std::ceil(std::log2(dn)));
  double dv;
  do {
    std::int64_t vv = 0;
    for (int n = 0; n <= bits; n += 16) {
      const int v1 = static_cast<int>(std::floor(unif() * 65536));
      vv = 65536 * vv + v1;
    }
    dv = static_cast<double>(vv & ((static_cast<std::int64_t>(1) << bits) - 1));
  } while (dn <= dv);
  return dv;
}

// --- distributions -------------------------------------------------------

double pnorm(double x, bool lg) {
  if (!lg) return clab_pnorm(x);
  if (x > 0) return std::log1p(-clab_pnorm(-x));
  if (x > -37) return std::log(clab_pnorm(x));
  // the Mills-ratio series of log Phi(x) far in the lower tail
  const double w = 1 / (x * x);
  return -0.5 * x * x - std::log(-x) - 0.91893853320467274178 +
         std::log(1 - w + 3 * w * w - 15 * w * w * w + 105 * w * w * w * w);
}

double qnorm(double p) { return clab_qnorm(p); }

double dnorm(double x, bool lg) {
  if (std::isnan(x)) return x;
  if (lg) return -(0.918938533204672741780329736406 + 0.5 * x * x);
  x = std::fabs(x);
  if (x >= 2 * std::sqrt(std::numeric_limits<double>::max())) return 0.0;
  if (x < 5) return 0.398942280401432677939946059934 * std::exp(-0.5 * x * x);
  if (x > std::sqrt(-2 * 0.693147180559945309417232121458 * (std::numeric_limits<double>::min_exponent + 1 - std::numeric_limits<double>::digits))) {
    return 0.0;
  }
  const double x1 = std::ldexp(std::nearbyint(std::ldexp(x, 16)), -16), x2 = x - x1;
  return 0.398942280401432677939946059934 * (std::exp(-0.5 * x1 * x1) * std::exp((-0.5 * x2 - x1) * x2));
}

double pgamma(double x, double shape, double rate) { return clab_pgamma(x * rate, shape, 1); }

double qgamma(double p, double shape, double rate) {
  if (!(p > 0)) return 0.0;
  if (!(p < 1)) return std::numeric_limits<double>::infinity();
  // bracket, then Newton steps on the log scale guarded by bisection
  double lo = 0, hi = std::max(1.0, shape);
  while (clab_pgamma(hi, shape, 1) < p) hi *= 2;
  double x = 0.5 * (lo + hi);
  for (int it = 0; it < 300; ++it) {
    const double f = clab_pgamma(x, shape, 1) - p;
    if (f == 0.0) break;
    if (f < 0) {
      lo = x;
    } else {
      hi = x;
    }
    const double dens = std::exp((shape - 1) * std::log(x) - x - std::lgamma(shape));
    double nx = dens > 0 ? x - f / dens : 0.5 * (lo + hi);
    if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
    if (std::fabs(nx - x) <= 1e-16 * x) {
      x = nx;
      break;
    }
    x = nx;
  }
  return x / rate;
}

double quant(std::vector<double> x, double p) {
  const std::size_t n = x.size();
  if (n == 0) return kutil::nan();
  std::sort(x.begin(), x.end());
  const double index = 1 + static_cast<double>(n - 1) * p;
  const double lo = std::floor(index), hi = std::ceil(index);
  const double ql = x[static_cast<std::size_t>(lo) - 1], qh = x[static_cast<std::size_t>(hi) - 1];
  if (index > lo && qh != ql) {
    const double h = index - lo;
    return (1 - h) * ql + h * qh;
  }
  return ql;
}

double sdv(const double *x, int n, int step) {
  if (n < 2) return kutil::nan();
  double m = 0;
  for (int i = 0; i < n; ++i) m += x[static_cast<std::size_t>(i) * step];
  m /= n;
  double s = 0;
  for (int i = 0; i < n; ++i) {
    const double e = x[static_cast<std::size_t>(i) * step] - m;
    s += e * e;
  }
  return std::sqrt(s / (n - 1));
}

// --- arguments -----------------------------------------------------------

std::string msg(const char *f, ...) {
  char b[512];
  std::va_list ap;
  va_start(ap, f);
  std::vsnprintf(b, sizeof b, f, ap);
  va_end(ap);
  return b;
}

bool has(const Node &a, const char *nm) { return a.at(nm) != nullptr; }

namespace {

bool isnum(const Node *n) { return n && (n->k == Node::NUM || n->k == Node::INT || n->k == Node::LGL); }

}  // namespace

bool getm(const Node &a, const char *nm, Mat &m, std::string &err, bool na, bool opt) {
  const Node *n = a.at(nm);
  if (!n && opt) {
    m = Mat();
    return true;
  }
  if (!isnum(n) || n->d.empty() || n->dim.size() > 2) {
    err = msg("`%s` must be a numeric matrix.", nm);
    return false;
  }
  if (n->dim.size() == 2) {
    m = Mat(n->dim[0], n->dim[1]);
  } else {
    m = Mat(static_cast<int>(n->d.size()), 1);
  }
  m.v = n->d;
  for (double x : m.v) {
    if (std::isinf(x) || (!na && std::isnan(x))) {
      err = na ? msg("`%s` must hold finite numbers or NA.", nm)
               : msg("`%s` must hold finite numbers with no missing values.", nm);
      return false;
    }
  }
  return true;
}

bool getvt(const Node &a, const char *nm, Mat &m, std::string &err) {
  if (!getm(a, nm, m, err, true)) return false;
  bool any = false;
  for (double x : m.v) {
    if (std::isnan(x)) continue;
    if (x != 0 && x != 1) {
      err = msg("`%s` must hold 1 (yea), 0 (nay) or NA (missing).", nm);
      return false;
    }
    any = true;
  }
  if (!any) {
    err = msg("`%s` must hold at least one vote, 1 (yea) or 0 (nay), not only NA (missing).", nm);
    return false;
  }
  return true;
}

bool getv(const Node &a, const char *nm, std::vector<double> &v, std::string &err, bool na, bool opt) {
  const Node *n = a.at(nm);
  if (!n && opt) {
    v.clear();
    return true;
  }
  if (!isnum(n) || n->d.empty()) {
    err = msg("`%s` must be a numeric vector.", nm);
    return false;
  }
  v = n->d;
  for (double x : v) {
    if (std::isinf(x) || (!na && std::isnan(x))) {
      err = na ? msg("`%s` must hold finite numbers or NA.", nm)
               : msg("`%s` must hold finite numbers with no missing values.", nm);
      return false;
    }
  }
  return true;
}

bool getd(const Node &a, const char *nm, double &x, std::string &err, double lo, double hi) {
  const Node *n = a.at(nm);
  if (!isnum(n) || n->d.size() != 1 || !(n->d[0] >= lo && n->d[0] <= hi)) {
    // an infinite bound is no bound: it is left out of the message
    err = std::isinf(lo) && std::isinf(hi) ? msg("`%s` must be one number.", nm)
          : std::isinf(lo)                 ? msg("`%s` must be one number of at most %g.", nm, hi)
          : std::isinf(hi)                 ? msg("`%s` must be one number of at least %g.", nm, lo)
                                           : msg("`%s` must be one number from %g to %g.", nm, lo, hi);
    return false;
  }
  x = n->d[0];
  return true;
}

bool geti(const Node &a, const char *nm, int &x, std::string &err, int lo) {
  const Node *n = a.at(nm);
  if (!isnum(n) || n->d.size() != 1 || !(n->d[0] >= lo && n->d[0] <= 2147483647.0) ||
      n->d[0] != std::floor(n->d[0])) {
    err = msg("`%s` must be one whole number of at least %d.", nm, lo);
    return false;
  }
  x = static_cast<int>(n->d[0]);
  return true;
}

bool getch(const Node &a, const char *nm, const std::vector<std::string> &ch, std::string &v, std::string &err) {
  const Node *n = a.at(nm);
  if (!n || n->k == Node::NUL) {
    v = ch[0];
    return true;
  }
  int hit = -1, nh = 0;
  if (n->k == Node::STR && n->s.size() == 1 && !n->s[0].empty()) {
    for (std::size_t i = 0; i < ch.size(); ++i) {
      if (ch[i] == n->s[0]) {
        hit = static_cast<int>(i);
        nh = 1;
        break;
      }
      if (ch[i].compare(0, n->s[0].size(), n->s[0]) == 0) {
        hit = static_cast<int>(i);
        ++nh;
      }
    }
  }
  if (nh == 1) {
    v = ch[static_cast<std::size_t>(hit)];
    return true;
  }
  std::string l;
  for (const std::string &c : ch) l += (l.empty() ? "\"" : ", \"") + c + "\"";
  const std::string got = n->k == Node::STR && n->s.size() == 1 ? "\"" + n->s[0] + "\"" : "that";
  err = "`" + std::string(nm) + "` must be one of " + l + ", not " + got + ".";
  return false;
}

bool getnms(const Node &a, const char *nm, int p, std::vector<std::string> &v, std::string &err) {
  const Node *n = a.at(nm);
  v.clear();
  if (!n || n->k == Node::NUL) {
    for (int j = 1; j <= p; ++j) v.push_back("x" + std::to_string(j));
    return true;
  }
  if (n->k != Node::STR || static_cast<int>(n->s.size()) != p) {
    err = msg("`%s` must be %d names, one per column.", nm, p);
    return false;
  }
  v = n->s;
  return true;
}

bool cap(double n, double lim, const char *what, std::string &err) {
  if (n <= lim) return true;
  err = msg("%s must be at most %.0f.", what, lim);
  return false;
}

bool getb(const Node &a, const char *nm, bool &x, std::string &err) {
  const Node *n = a.at(nm);
  if (!n || n->k != Node::LGL || n->d.size() != 1 || std::isnan(n->d[0])) {
    err = msg("`%s` must be TRUE or FALSE.", nm);
    return false;
  }
  x = n->d[0] != 0;
  return true;
}

// --- the table -----------------------------------------------------------

const Fn table[] = {
    {"votagr", "x", k_votagr},
    {"amscal", "Z", k_amscal},
    {"bbscal", "X ndim=2 minscale=8", k_bbscal},
    {"optcls", "votes ndim=1 maxit=500 nstart=10 seed=42", k_optcls},
    {"dblctr", "D", k_dblctr},
    {"cmdsf", "D ndim=2", k_cmdsf},
    {"smacf", "D ndim=2 maxit=300 tol=1e-6 w? init? cons? nstart=1 p=2 seed=42 smooth=0 eps0? upd=exact relax=FALSE", k_smacf},
    {"nmdsf", "D ndim=2 maxit=300 tol=1e-6", k_nmdsf},
    {"mdsfit", "ev", k_mdsfit},
    {"unfstr", "xr xs D w?", k_unfstr},
    {"mlsmu", "D ndim=2 maxit=200 tol=1e-6 nstart=5", k_mlsmu},
    {"smunf", "D ndim=2 maxit=300 tol=1e-6 type=ratio pen? xs? cond=matrix", k_smunf},
    {"ipsrec", "xr xs?", k_ipsrec},
    {"nomutl", "x zy zn beta=15 w?", k_nomutl},
    {"nompr", "x zy zn beta=15 w?", k_nompr},
    {"nomll", "votes x zy zn beta=15 w?", k_nomll},
    {"procrs", "X target", k_procrs},
    {"irtlik", "votes x alpha beta", k_irtlik},
    {"irtpst", "chain std=TRUE", k_irtpst},
    {"ordocl", "Y ndim=2 maxit=500", k_ordocl},
    {"anchv", "y V ncat=5", k_anchv},
    {"indscl", "D ndim=2 maxit=300 tol=1e-6", k_indscl},
    {"nrmvec", "x y", k_nrmvec},
    {"cutlns", "normals cuts xlim=-1,1", k_cutlns},
    {"dwnom", "votes ndim=2 maxit=100", k_dwnom},
    {"nombt", "votes x normals cuts nboot=100 seed=42", k_nombt},
    {"irtem", "votes ndim=1 maxit=500 tol=1e-6 xprior=0,1 bprior=0,25 start? conv=cor", k_irtem},
    {"scboot", "Z method=am nboot=200 seed=42 align=TRUE", k_scboot},
    {"wrdfsh", "dtm maxit=100 tol=1e-6", k_wrdfsh},
    {"bamscl", "Z nsamp=1000 burn=200 polarity=1 seed=42", k_bamscl},
    {"bmdsf", "D ndim=2 nsamp=1000 burn=200 sigma=1 seed=42", k_bmdsf},
    {"bunfld", "D ndim=2 nsamp=1000 burn=200 seed=42", k_bunfld},
    {"cjrirt", "votes ndim=1 nsamp=1000 burn=200 bvar=25 start? seed=0 chains=TRUE", k_cjrirt},
    {"anomin", "votes ndim=1 nsamp=500 burn=100 seed=42 thin=1 lop=0.025 minvotes=20 polarity=1 fixalpha=FALSE",
     k_anomin},
    {"ordirt", "Y ndim=1 nsamp=500 burn=100 seed=42 lprec=0", k_ordirt},
    {"dynirt",
     "votes period nsamp=500 burn=100 seed=42 thin=1 tau2=1 c0=-1 d0=-1 e0=0 E0=1 a0=0 A0=0.1 b0=0 B0=0.1 anchor?",
     k_dynirt},
    {"arimfc", "y h=12", k_arimfc},
    {"sarfc", "y h=12 order=1,1,1 seasonal=0,1,1,12", k_sarfc},
    {"catcor", "units", k_catcor},
    {"ousim", "y npath=100 days=365 dt=1 seed=42", k_ousim},
    {"fpdens", "y ngrid=64 nstep=200", k_fpdens},
    {"lvfit", "y year?", k_lvfit},
    {"spcorr", "x y v breaks? nb=10 stat=moran wt=binary dmin=0 cum=FALSE nsim=99 seed=42 level=0.95", k_spcorr},
    {"kdsurf2", "x y x2 y2 w? w2? h? win? nx=100 ny? op=ratio rel=FALSE edge=none", k_kdsurf2},
    {"lnnidx", "x y sx? sy? sid? len? dist=network", k_lnnidx},
    {"grvty", "o d cost? par? fun=negexp imp? cons=both lam=1 tau=1 tol=1e-10 maxit=1000", k_grvty},
    {"clgt", "y x case level=0.95 tol=1e-10 maxit=100 xn?", k_clgt},
    {"grfsim", "x y v ax ay model nugget psill range krig=ordinary mean? nsim=1 seed=42", k_grfsim},
    {"mgwreg", "y x u v bw? nmin=10 tol=1e-5 maxit=200 nm?", k_mgwreg},
    {"plncar", "y x? e? w nsamp=2000 burn=1000 thin=1 seed=42 a0=1 b0=0.01 level=0.95 nm?", k_plncar},
    {"udscl", "D w? nstart=10 seed=42 exact=FALSE", k_udscl},
    {"asymds", "P model=gower ndim=2 maxit=300 tol=1e-6", k_asymds},
    {"shpfit", "z p=2 weight=FALSE rotate=FALSE wmin=0.01 init? maxit=1000 tol=1e-10", k_shpfit},
    {"losord", "R expo=3 rev=FALSE", k_losord},
    {"srf3d", "x y z z2? theta=-30 phi=25 shade=TRUE ltheta=-60 lphi=20 expand=0.6 levels? nlev=10 floor=0.5 px? py? zlim? grid=FALSE box=TRUE", k_srf3d},
    {"smxsrf", "X D k=1 j? eps=0 p=2 xlim? ylim? ngrid=41 full=FALSE root=FALSE", k_smxsrf},
    {"smxcrv", "eps=1 gamma=0.692258 n=401 lim=1.6", k_smxcrv},
    {"shpsrf", "z p=2 rot? w? xlim? ylim? ngrid=41 x0?", k_shpsrf},
    {"smxcmp", "D w? ndim=2 p=2 nstart=100 methods=smooth,smacof,kyst smooth=20 maxit=1000 seed=42 upd=auto relax=TRUE btol=0.0001 init=random lambda=0.3333333333333333 omega=0 ntun=100", k_smxcmp},
    {"smxsim", "n=10 ndim=2 p=1,2,Inf err=0 nstart=100 nrep=1 methods=smooth,smacof,kyst smooth=20 maxit=1000 seed=42 upd=auto relax=TRUE btol=0.0001 init=random lambda=0.3333333333333333 omega=0 ntun=100", k_smxsim},
    {"smxtnl", "D w? X? ndim=2 p=2 init=random lambda=0.3333333333333333 omega=0 ntun=100 maxit=1000 seed=42 relax=TRUE tmax=1000 npole=10", k_smxtnl},
    {"smxtun", "D w? X p=2 lambda=0.6666666666666666,0.5,0.4,0.3333333333333333,0.2857142857142857,0.25,0.2222222222222222,0.2,0.18181818181818182,0.16666666666666666,0.15384615384615385,0.14285714285714285,0.13333333333333333,0.125,0.11764705882352941,0.1111111111111111,0.10526315789473684,0.1 omega=0.5,1,2,3,4,5,6,7,8 maxit=1000 seed=42 relax=TRUE tmax=1000 npole=10", k_smxtun},
    {"smxtau", "D w? p=2 X Xs Y? lambda=0.3333333333333333 omega=0", k_smxtau},
    {"smxloc", "D w? ndim=2 p=2 nstart=100 maxit=1000 seed=42 tol=1e-07 anchor?", k_smxloc},
    {"smxlsm", "n=5,10,20,40 ndim=1,2,3,5,10 err=0,50,100,250 p=2 nstart=100 maxit=1000 seed=42 tol=1e-07", k_smxlsm},
    {"smxgrv", "N", k_smxgrv},
    {"losgeo", "V C pair=1,2 expo=3", k_losgeo},
    {"lossim", "nind=1000 nobj=12 ndim=2 expo=3 shift=1.5 stretch=2 seed=42", k_lossim},
    {"losjnt", "R C? X? vote? grp? ndim=2 expo=3 rev=TRUE", k_losjnt},
    {"shpnr", "z lim=-20,20 step=2 tol=1e-5 maxit=1000 nstart=1000 rad=1 seed=42", k_shpnr},
    {"shpsim", "n=3,4,6,10,20 err=0,0.05 angle=90,180,360 nrep=100 tol=1e-5 maxit=10000 seed=42", k_shpsim},
    {"mdsbt", "V diss=rms method=cmds ndim=2 nboot=200 level=0.95 seed=42 maxit=300 tol=1e-6", k_mdsbt},
    {"gproc", "X maxit=100 tol=1e-10 scale=TRUE", k_gproc},
    {"corran", "tbl", k_corran},
    {"webip", "X D mass? maxit=1000 tol=1e-10", k_webip},
    {"vecunf", "P ndim=2 ctr=FALSE xs? unit=FALSE maxit=500 tol=1e-10", k_vecunf},
    {"addcst", "D type=cailliez ndim=2 c0? maxit=100 tol=1e-10", k_addcst},
    {"ldafit", "x? y? type=lda prior? newx? mdl?", k_ldafit},
    {"knnfit", "x? y? task=class k=5 scale=TRUE newx? mdl?", k_knnfit},
    {"nbfit", "x? ncat? y? laplace=0 prior? newx? mdl?", k_nbfit},
    {"qrfor",
     "x? y? newx? tau=0.1,0.5,0.9 ntree=500 seed=1 mtry? minnode=5 frac=1 repl=TRUE hon=FALSE imb=0 w? mdl?",
     k_qrfor},
    {"gamfit", "x? y? fam=gaussian nseg=20 lambda? w? newx? mdl?", k_gamfit},
    // the learners of lrn2.h
    {"rsfor", "time event x ntree=200 mtry? minnode=15 nsplit=10 imp=FALSE nm? newx? seed=1", k_rsfor},
    {"xgbst",
     "x y fam=gaussian ntree=100 eta=0.3 depth=6 lambda=1 alpha=0 gamma=0 minchild=1 subsample=1 colsample=1 lev? "
     "nm? newx? seed=1",
     k_xgbst},
    {"dnnfit", "x y size=5,5 fam=gaussian act=logistic decay=0 w? wts? rang=0.7 maxit=200 reltol=1e-8 lev? nm? newx? seed=1",
     k_dnnfit},
    {"svmkr", "x y kernel=radial cost=1 gamma? coef0=0 degree=3 eps=0.001 maxit=100000 lev? nm? newx?", k_svmkr},
    {"lrpk", "mdl newx type?", k_lrpk},
    {"tvtspl", "n frac=0.5,0.25,0.25 strata? seed=1", k_tvtspl},
    {"knnsm", "x y k? span=0.25 newx?", k_knnsm},
    {"splss", "x y w? lambda? df? newx?", k_splss},
    {"rspfit", "x y deg=1 k=3 knots? newx? level=0.95", k_rspfit},
    {"tpsreg", "x y lambda? df? newx?", k_tpsreg},
    {"krrfit", "x y kern=radial sigma? degree=1 lambda? df? newx?", k_krrfit},
    {"ssinf", "x y frac=0.5 crit=aic maxp? level=0.95 seed=1", k_ssinf},
    {"adlas", "x y gamma=1 init? pf? lambda? nlam=100 lmr=0.001 fold=10 seed=1 tol=1e-10 maxit=100000", k_adlas},
    {"svrfit", "x y kern=radial cost=1 epsilon=0.1 gamma=1 coef0=0 degree=3 eps=0.001 maxit=1000000 newx?", k_svrfit},
    {"adbm1", "x y w? ntree=100 depth=1 minnode=10 newx?", k_adbm1},
    {"adbvot", "off var cut lft rgt cls alpha z K", k_adbvot},
    {"rfijv", "x y newx ntree=500 mtry? minnode=5 frac=1 repl=TRUE hon=FALSE imb=0 seed=1", k_rfijv},
    {"marsfit", "x y degree=1 nk=21 nknot=50 thresh=0.001 penalty? newx?", k_marsfit},
    {"gastep", "nv pop? fit? gen=0 seed=1 type=binary lo? hi? popsize=50 pc=0.8 pm? elite=2 tour=3 xover=uniform sigma=0.1", k_gastep},
    {"gasel", "x y lrn=ols fold=5 popsize=50 maxgen=100 stall=20 pc=0.8 pm? elite=2 tour=3 xover=uniform sigma=0.1 type=binary seed=1", k_gasel},
    {"erlcyc", "lam? interp=step lbar? ra? mu tgt=0.2 plen=1 rules? lag=emw mx=grid pat? cyc=24 ph=0 nrec=288 nint=48 eval=exact svc? patd? rel=exh room? tau=0 nrep=20 ncyc=3 nwarm=1 level=0.95 seed=42", k_erlcyc},
    {"erlinf", "lam? interp=step lbar? ra? mu cyc=24 ph=0 n=288", k_erlinf},
    {"erlrel", "mu rho ra=1 plen=1 tgt=0.2 rules? lag=emw mx=grid cyc=24 nrec=288 nint=48", k_erlrel},
    // the fits of the road-safety models (rsfk.h)
    {"rszi", "y x z off nb hu maxit", k_rszi},
    {"rszip", "y x z off b nb hu", k_rszip},
    {"rscm", "y x z off maxit", k_rscm},
    {"rsnm", "y x off ex k nstart seed maxit", k_rsnm},
    {"rsnl", "yi x r id m fr? lid? maxit", k_rsnl},
    {"rsmx", "yi x jj r rc ln ndraw maxit", k_rsmx},
    {"rsgp", "y type", k_rsgp},
    {"curepl", "y mu x z adj", k_curepl},
    // the fit of tfarim() (tsfk.h)
    {"rstf", "y x? tf? p d q mean na", k_rstf},
    {"rstfc", "y x? xn? tf? p d q mean z s2 h", k_rstfc},
    // the fits of gform() and ebwt() (gfk.h)
    {"rsgf", "y d x nm? est fam int reps seed", k_rsgf},
    {"rseb", "x nm? mom d q y? tol maxit", k_rseb},
    {"erlisa", "lam? interp=step lbar? ra? mu tgt=0.2 plen=1 pat? cyc=24 ph=0 nrec=288 nint=48 maxit=50 tol? eval=exact svc? patd? rel=exh room? tau=0 nrep=20 ncyc=3 nwarm=1 level=0.95 seed=42", k_erlisa},
    {"qdes", "lam? interp=step lbar? ra? mu s svc? pat? patd? rel=exh room? tau=0 cyc=24 ph=0 plen=1 nrec=288 nrep=20 ncyc=3 nwarm=1 level=0.95 seed=42 trace=FALSE", k_qdes},
    {"qdesv", "lam? interp=step lbar? ra? mu s cv2=0,0.5,1,2,4 law=gamma pat? patd? rel=exh room? tau=0 cyc=24 ph=0 plen=1 nrec=288 nrep=20 ncyc=3 nwarm=1 level=0.95 seed=42", k_qdesv},
    // the kernels of ezk.h
    {"enfal", "w total f", k_enfal},
    {"erlcost", "lam mu cs cw on cmax", k_erlcost},
    {"erlmap", "lbar ra mu tgt np plen days", k_erlmap},
    {"erlpri", "lam mu c", k_erlpri},
    {"erl1", "lam mu c t th", k_erl1},
    {"erlq", "lam mu c t th", k_erlq},
    {"erlsrch", "lam mu th t by tgt cmax", k_erlsrch},
    {"erllag", "lam mu plen lag", k_erllag},
    {"erltv", "lam mu cs plen nstep", k_erltv},
    {"erltr", "lam mu c plen tgt days nmax", k_erltr},
    // the kernels of eszk.h
    {"esmlk", "m x n e a per", k_esmlk},
    {"esmnk", "y1 y0 two arm delta lim z null", k_esmnk},
    {"estpk", "e c q v z null", k_estpk},
    {"eshjk", "y d w att z", k_eshjk},
    {"eslnk", "x b off", k_eslnk},
    {"esolk", "x y a", k_esolk},
    {"esaik", "y d w m1 m0 z", k_esaik},
    {"espmk", "d ps y hy k calip", k_espmk},
    {"esnbl", "t y mu", k_esnbl},
    {"esnbd", "t y mu", k_esnbd},
    {"esnbn", "t y mu", k_esnbn},
    {"esnbk", "y x off tol maxit", k_esnbk},
    {"ebbsk", "x lo hi nseg", k_ebbsk},
    {"eb1sk", "size ms nclus u", k_eb1sk},
    {"ebjdk", "n o e vs z jc gc d hg", k_ebjdk},
    {"etsrk", "y m e t s p l0 b0 s0", k_etsrk},
    {"etsfk", "e t s par m n l b sv h level z nsim", k_etsfk},
    {"evtpk", "pm tau", k_evtpk},
    {"evrkk", "y", k_evrkk},
    {"ewfk", "x p1 p2 a1 q", k_ewfk},
    {"altzk", "m x", k_altzk},
    {"benmk", "x cut", k_benmk},
    {"fblpk", "lam days prior fix nrep level st", k_fblpk},
    {"fatnk", "v d2 top", k_fatnk},
    {"fatrk", "x g ng", k_fatrk},
    {"fatdk", "x g ng dp mult lim w", k_fatdk},
    {"fcack", "y f ins? per lo? hi? level q? tau?", k_fcack},
    {"fcrlk", "y per h mt orig hw?", k_fcrlk},
    {"fdrpk", "v g ng lambda", k_fdrpk},
    {"flgck", "sc y o w top g ng st ea?", k_flgck},
    {"fluqk", "tb lam mu", k_fluqk},
    {"fmpck", "rep level", k_fmpck},
    {"frpxk", "P pu? x", k_frpxk},
    {"dbprk", "m n", k_dbprk},
    {"frsek", "x same diff lo", k_frsek},
    // goprob(), acatlg(), lmspd() and bayord() (lan.h); R checks the arguments
    {"lanml", "x1 yc M pv fam psd maxit chains? iter? warm? seed? level? v0? eps? nl? sc?", k_lanml},
    {"lanvc", "th x1", k_lanvc},
    {"lanpg", "th v pv J fam x1 ref level z? dr? nsim? seed?", k_lanpg},
    {"lanlm", "y x1 i j w", k_lanlm},
    {"landg", "x p", k_landg},
    // gbtrj() (gbt.h)
    {"gbtrj", "y X pi n model lo hi k starts maxit tol half?", k_gbtrj},
    {"gmdec", "", k_gmdec},
    {"gmsim", "", k_gmsim},
    {"gmubm", "", k_gmubm},
    {"gpdrl", "", k_gpdrl},
    {"hapmp", "", k_hapmp},
    {"howtb", "", k_howtb},
    {"hwex", "", k_hwex},
    {"hwlp", "", k_hwlp},
    {"hwfc", "", k_hwfc},
    {"hwst", "", k_hwst},
    {"itsreg", "", k_itsreg},
    {"itlag", "", k_itlag},
    {"jacknw", "", k_jacknw},
    {"jackcl", "", k_jackcl},
    {"jdgk", "", k_jdgk},
    {"ldsk", "", k_ldsk},
    {"lqtk", "", k_lqtk},
    {"lrcek", "", k_lrcek},
    {"lrdk", "", k_lrdk},
    {"bartsk", "", k_bartsk},
    {"bartvk", "", k_bartvk},
    {"cartsk", "", k_cartsk},
    {"rfvk", "", k_rfvk},
    {"lpfk", "", k_lpfk},
    {"lpauk", "", k_lpauk},
    {"lpeek", "", k_lpeek},
    {"lrwk", "", k_lrwk},
    // lrverb() (rkb.h)
    {"lvgrd", "lr sc", k_lvgrd},
    // predict.marsfit() (rkb.h)
    {"mrspr", "z term sign knot vi coef", k_mrspr},
    // mcnnm() (rkb.h)
    {"pqmc1", "y o lam tol maxit", k_pqmc1},
    {"pqmccv", "y o lams fo nfold tol maxit", k_pqmccv},
    // plot() of MDS fits (rkb.h)
    {"mdsspp", "i j dhat dist n", k_mdsspp},
    // medpth() (rkb.h)
    {"mdplug", "y w a m s r la lm ls mvj", k_mdplug},
    // mgq() (rkb.h)
    {"w6erc", "r c", k_w6erc},
    {"mgq", "lam mu cs2 c ca2 r rho", k_mgq},
    // ncntst() (rkb.h)
    {"ncex", "v p lr", k_ncex},
    {"ncsim", "v p u lr", k_ncsim},
    // ncpost() (rkb.h)
    {"ncpll", "pu pt ok x prior", k_ncpll},
    // pexcs() (rkb.h)
    {"pxpop", "x n ps?", k_pxpop},
    {"pexcs", "x n a b pt lim", k_pexcs},
    // pkconc() (rkb.h)
    {"pkc", "tt p der", k_pkc},
    {"pkpeak", "p", k_pkpeak},
    {"pkbelow", "p thr", k_pkbelow},
    // plcvol(), alrtcx() (rkc.h)
    {"pvcnt", "k a b rg", k_pvcnt},
    {"acnt", "f k keep?", k_acnt},
    // plot.smdbal() (rkc.h)
    {"smhd", "z wj tr br", k_smhd},
    // plot.shpfit() (rkc.h)
    {"shball", "p radius x w T k", k_shball},
    // plothex(), plotcoh(), plotcal() (rkc.h)
    {"phex", "x y bins rx ry", k_phex},
    {"pcohrow", "y f lev g win ma norm", k_pcohrow},
    {"calsh", "y", k_calsh},
    // crcar(), gbtrj() (rkc.h, gbt.h)
    {"crcper", "t y p np k chr", k_crcper},
    {"crcpop", "p t y", k_crcpop},
    {"gbx", "x deg", k_gbx},
    {"gbout", "tau sh vc? np b g? model tm center scale y t pi", k_gbout},
    // poltr() (rkc.h)
    {"pqfit", "g x bins depth mn", k_pqfit},
    {"pqpred", "x col cut left right action", k_pqpred},
    // polval() (rkc.h)
    {"pqaipw", "y d m1 m0 ps", k_pqaipw},
    {"pqsv", "g p1 p2?", k_pqsv},
    {"pqmn", "y d cl pv1 pv2? cs", k_pqmn},
    // ppssmp() (rkc.h)
    {"pppik", "size n", k_pppik},
    {"ppdraw", "pik x? u method", k_ppdraw},
    // prepri() (rkc.h)
    {"prepri", "lam mu cs2", k_prepri},
    // ptintv() (rkc.h)
    {"ptintv", "mi sp fu v wc sl un", k_ptintv},
    // ptstaf() (rkc.h)
    {"ptstaf", "cfs tpc bkup plen days share srf on?", k_ptstaf},
    // mnlogt() (rkc.h)
    {"mnlp", "x b", k_mnlp},
    {"mnlcov", "x p w", k_mnlcov},
    {"mnlfit", "x yc w k maxit", k_mnlfit},
    // .mdlrk() of mnlogt(), qntreg(), mlvlgt(), cmpreg(), gologt() (rkc.h)
    {"dsrank", "x ext=FALSE", k_dsrank},
    {"mnlhalf", "x b s yc w ll", k_mnlhalf},
    {"mnlame", "x b wn fac asg v", k_mnlame},
    {"mnlprb", "xa b v", k_mnlprb},
    // mlvlgt() (rkc.h)
    {"mlvfit", "par x y w g ng z lw", k_mlvfit},
    {"mlvstp", "a g", k_mlvstp},
    // rndtst() (rnd.cpp)
    {"rndtk", "y tr cd stat alt level nperm seed? exact", k_rndtk},
    // qntreg() (qrfor.cpp)
    {"qntlp", "X y w? tau chain=TRUE", k_qntlp},
    {"qntbt", "X y tau g? nboot seed", k_qntbt},
    {"qntan", "X y R tau se", k_qntan},
    // sndcmp() (tsd.cpp)
    {"sdcls", "y per mult", k_sdcls},
    {"sdout", "y tr se per start mult", k_sdout},
    // snpkin() (svla.cpp)
    {"snpk", "g king", k_snpk},
    // spfprd() (rsfk.cpp)
    {"spfeb", "np nb x k? pj", k_spfeb},
    // srfac() (erlcyc.cpp) and sslr() (svla.cpp)
    {"srfk", "days len off aww? cover posts wage? otx short", k_srfk},
    {"ssld", "x m v", k_ssld},
    // lftab() (tsd.cpp)
    {"lfq", "lo hi q", k_lfq},
    // svypci() (svla.cpp)
    {"svpci", "est se n df method level trunc", k_svpci},
    // svyglr(), svystd() and panatt() (svla.cpp, sgk.h)
    {"sgfit", "X y w off fam tol maxit b? W?", k_sgfit},
    {"sginv", "A", k_sginv},
    {"sgvar", "U pi h nh fac adj", k_sgvar},
    // svyrat() (svla.cpp, srat.h)
    {"svrat", "y x w h j fpc? reg=FALSE tx=0 N? lonely=fail x1?", k_svrat},
    // svyrep() (svla.cpp, sgk.h)
    {"srth", "stat y x? k W q", k_srth},
    {"srvar", "th th0 type ctr mean fay scale rs", k_srvar},
    // svystd() (svla.cpp, sgk.h)
    {"ssfit", "y x w a g sh ng stop", k_ssfit},
    {"ssu", "y x w a g sh ng r0", k_ssu},
    {"ssrep", "y x w a g sh ng stop r0 W type ctr mean fay scale rs", k_ssrep},
    // tabrpt() (sk3.h)
    {"tbtr", "x p g pv?", k_tbtr},
    // trfgr() (sk3.h)
    {"trfg1", "t a h? q", k_trfg1},
    // R/trl.R (sk3.h, trlk.h)
    {"trlptk", "q k nu", k_trlptk},
    {"trlqtk", "level k nu", k_trlqtk},
    {"trlsq", "k graeco", k_trlsq},
    {"trlwht", "s n", k_trlwht},
    {"trljm", "x", k_trljm},
    {"trlbng", "r a", k_trlbng},
    {"trlchi", "a", k_trlchi},
    {"ttcpk", "d vf vl dt thr", k_ttcpk},
    {"vdsk", "jd lat lon tz tm ok zen morn drop", k_vdsk},
    {"vdor", "day night r code dark z? clus? zq nosp", k_vdor},
    {"vdpk", "jd", k_vdpk},
    {"vdsn", "jd lat lon zen", k_vdsn},
    {"vdlk", "x y cl?", k_vdlk},
    // snapln() (lnn.cpp)
    {"snnear", "px py ax ay bx by ln", k_snnear},
    {"runst", "type n1 n2 n stat alt", k_runst},
    {"rtpq", "x g lev p tgt? type a", k_rtpq},
    {"rvstat", "s y w g glev s2? alt? prob bins cut? cuts? cost z level", k_rvstat},
    {"rvipcw", "t e w at", k_rvipcw},
    {"rkrlx", "x m w imax cmax", k_rkrlx},
    {"rkece", "z y p", k_rkece},
    {"rkauc", "z y", k_rkauc},
    {"rkslm", "x y size cmax imax c0 lgt wpos ex fold?", k_rkslm},
    {"rkhinv", "fp tp up t", k_rkhinv},
    {"rkroc", "fp tp", k_rkroc},
    {"rkeqth", "s y? g gl tg? crit cut ratio", k_rkeqth},
    {"rkfair", "s y g gl crit ratio grid?", k_rkfair},
    {"eqbase", "y g gl w pred? pred2? target? ref?", k_eqbase},
    {"cstcut", "s y g gl md r? cap? z nboot st? seed?", k_cstcut},
    {"rkpct", "m z", k_rkpct},
    {"cnftab", "tab k l z b nboot lev glev st? seed?", k_cnftab},
    {"snap", "px py vx vy vl nl maxd", k_snap},
    // qmlfit() (erlcyc.cpp)
    {"qmlfit", "na nc t tb level=0.95", k_qmlfit},
    {"qsamp", "at st c=1", k_qsamp},
    // rotcov() (erlcyc.cpp)
    {"rotcov", "pat len start off size need?", k_rotcov},
    // ratetc() (rnd.cpp)
    {"pqrate", "g s q nboot=0 seed=1", k_pqrate},
    // rcalib() (lrpk.cpp)
    {"rciso", "s y w", k_rciso},
    {"rcmap", "v method link coef? lo? prob?", k_rcmap},
    // rcours() (lrpk.cpp)
    {"rcours", "X w b t act lo hi step cost maxcomb", k_rcours},
    // plot.rdloc(), plot.rddens() (rdd.cpp)
    {"rdplt", "y r cut h kern nb=20", k_rdplt},
    {"rddplt", "r cut b h ng=40", k_rddplt},
    // rfcls() (rfijv.cpp)
    {"rfwalk", "off var cut lft rgt cat? cs? ncat? x k? w? K=0", k_rfwalk},
    {"rfprx", "nd inb?", k_rfprx},
    {"rfgini", "off var rgt cnt p", k_rfgini},
    // roemer() (rnd.cpp)
    {"roemer", "y t e? w probs L nboot=0 st? seed?", k_roemer},
    // rvwtim(), entcmp(), dmvar() (rnd.cpp)
    {"rvwtm", "days first due cuts g lev level", k_rvwtm},
    {"entcm", "miss days? hours? ref? cuts g lev level", k_entcm},
    {"dmvr", "j y lev nmin level", k_dmvr},
    // safbc() (rnd.cpp)
    {"sfbc", "ben cost i? y? red?", k_sfbc},
    // scrlr() (rnd.cpp)
    {"scrl", "x s d mthd bw?", k_scrl},
    // semilr() (rnd.cpp)
    {"semk", "p cnt m0 u d pc theta", k_semk},
    // shfpr() (rnd.cpp)
    {"shfp", "xb nb xa na", k_shfp},
    // shmin() (rnd.cpp)
    {"shmn", "d len ok", k_shmn},
    // slwin() (rnd.cpp)
    {"slwk", "x w a b l s spf? k? kper", k_slwk},
};
const int ntable = static_cast<int>(sizeof table / sizeof table[0]);

const Fn *find(const char *name) {
  for (const Fn &f : table) {
    if (std::strcmp(f.name, name) == 0) return &f;
  }
  return nullptr;
}

bool run(const char *name, const Node &a, Node &out, std::string &err) {
  const Fn *f = find(name);
  if (!f) {
    err = msg("no kernel %s.", name);
    return false;
  }
  out = list();
  return f->f(a, out, err);
}

}  // namespace svk

// snpkin() (R/snpkin.R): the kinship of every pair of n individuals from
// L doses g (n x L, column-major, NaN missing), in the order of
// operations of the R function's matrix products; shared with the
// command-line program (cli/jwp1.inc).
namespace svk {

bool snpk(const std::vector<double> &g, std::size_t n, std::size_t L, bool king, std::vector<double> &k,
          std::vector<double> &ns) {
  auto ok = [&](std::size_t i, std::size_t l) { return !std::isnan(g[i + n * l]); };
  auto z = [&](std::size_t i, std::size_t l) { return ok(i, l) ? g[i + n * l] - 1 : 0.0; };
  k.assign(n * n, 0.0);
  ns.assign(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (std::size_t j = 0; j < n; ++j) {
      double t = 0;
      for (std::size_t l = 0; l < L; ++l) t += ok(i, l) && ok(j, l);
      ns[i + n * j] = t;
    }
  }
  if (!king) {
    // .snpwg(): (aa' + zz') / 2 - a diag(mb) a' over a diag(1 - mb) a'
    std::vector<double> mb(L, kutil::nan());
    std::vector<char> use(L, 0);
    bool any = false;
    for (std::size_t l = 0; l < L; ++l) {
      double m = 0, s = 0, s2 = 0;
      for (std::size_t i = 0; i < n; ++i) {
        m += ok(i, l);
        s += z(i, l);
        s2 += z(i, l) * z(i, l);
      }
      if (m >= 2) mb[l] = (1 + (s * s - s2) / (m * (m - 1))) / 2;
      use[l] = m >= 2 && mb[l] < 1;
      any = any || use[l];
    }
    if (!any) return false;
    for (std::size_t i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (std::size_t j = 0; j < n; ++j) {
        double aa = 0, zz = 0, am = 0, de = 0;
        for (std::size_t l = 0; l < L; ++l) {
          if (!use[l]) continue;
          const double b = ok(i, l) && ok(j, l) ? 1.0 : 0.0;
          aa += b;
          zz += z(i, l) * z(j, l);
          am += b * mb[l];
          de += b * (1 - mb[l]);
        }
        k[i + n * j] = ((aa + zz) / 2 - am) / de;
      }
    }
  } else {
    // .snpkg(): the KING-robust estimator from the counts of the pair
    for (std::size_t i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (std::size_t j = 0; j < n; ++j) {
        double hh = 0, op = 0, ni = 0, nj = 0;
        for (std::size_t l = 0; l < L; ++l) {
          if (!ok(i, l) || !ok(j, l)) continue;
          const double x = z(i, l), y = z(j, l);
          hh += x == 0 && y == 0;
          op += x * y == -1;
          ni += x == 0;
          nj += y == 0;
        }
        const double nm = std::min(ni, nj);
        k[i + n * j] = (hh - 2 * op) / (2 * nm) + 0.5 - (ni + nj) / (4 * nm);
      }
    }
  }
  return true;
}

// g and king: the kinship matrix kin, the shared SNPs nsnp of each pair,
// bad 1 when no SNP varies (Weir-Goudet).
bool k_snpk(const Node &a, Node &out, std::string &err) {
  Mat g;
  bool king = false;
  if (!getm(a, "g", g, err, true) || !getb(a, "king", king, err)) return false;
  std::vector<double> k, ns;
  const std::size_t n = static_cast<std::size_t>(g.r);
  const bool ok = snpk(g.v, n, static_cast<std::size_t>(g.c), king, k, ns);
  Mat km(g.r, g.r), nm(g.r, g.r);
  km.v = k;
  nm.v = ns;
  out = list();
  out.add("kin", mnode(km));
  out.add("nsnp", mnode(nm));
  out.add("bad", num(ok ? 0 : 1));
  return true;
}

}  // namespace svk

// sslr() (R/sslr.R): the normal log density by the Cholesky factor of the
// covariance (svk.h); shared with the command-line program (cli/jfra.inc).
namespace svk {

bool ssld(const std::vector<double> &x, const std::vector<double> &m, std::vector<double> v, double &ld) {
  const std::size_t p = x.size();
  auto at = [&](std::size_t i, std::size_t j) -> double & { return v[i + j * p]; };
  for (std::size_t j = 0; j < p; ++j) {
    double s = at(j, j);
    for (std::size_t k = 0; k < j; ++k) s -= at(k, j) * at(k, j);
    if (!(s > 0)) return false;
    at(j, j) = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      double t = at(j, i);
      for (std::size_t k = 0; k < j; ++k) t -= at(k, j) * at(k, i);
      at(j, i) = t / at(j, j);
    }
  }
  std::vector<double> z(p);
  double q = 0, lg = 0;
  for (std::size_t i = 0; i < p; ++i) {
    double t = x[i] - m[i];
    for (std::size_t k = 0; k < i; ++k) t -= at(k, i) * z[k];
    z[i] = t / at(i, i);
    q += z[i] * z[i];
    lg += std::log(at(i, i));
  }
  ld = -0.5 * static_cast<double>(p) * std::log(2 * 3.14159265358979323846) - lg - 0.5 * q;
  return true;
}

// x, m and v: the log density ld, or bad 1 when v is not positive
// definite.
bool k_ssld(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, m;
  Mat v;
  if (!getv(a, "x", x, err) || !getv(a, "m", m, err) || !getm(a, "v", v, err)) return false;
  if (m.size() != x.size() || v.r != static_cast<int>(x.size()) || v.c != v.r) {
    err = "`m` and `v` must match `x`.";
    return false;
  }
  double ld = 0;
  const bool ok = ssld(x, m, v.v, ld);
  out = list();
  out.add("ld", num(ok ? ld : kutil::nan()));
  out.add("bad", num(ok ? 0 : 1));
  return true;
}

}  // namespace svk

// svypci() (R/svyci.R): the intervals of survey proportions (svk.h);
// shared with the command-line program (cli/jval.inc).
namespace svk {

void svpci(int m, bool trunc, double level, const std::vector<double> &est, const std::vector<double> &se,
           const std::vector<double> &n, const std::vector<double> &df, std::vector<double> &lo,
           std::vector<double> &hi, std::vector<double> &ne) {
  const std::size_t k = est.size();
  const double a = 1 - level, z = clab_qnorm(1 - a / 2), na = kutil::nan();
  lo.assign(k, na);
  hi.assign(k, na);
  ne.assign(k, na);
  for (std::size_t i = 0; i < k; ++i) {
    const double p = est[i], s = se[i], nn = n[i], d = df[i];
    if (std::isnan(p) || std::isnan(s) || std::isnan(nn) || std::isnan(d)) continue;
    const double tq = clab_qt(1 - a / 2, d, 1);
    double e = nn;
    if (p > 0 && p < 1 && s > 0) {
      const double r = clab_qt(1 - a / 2, nn - 1, 1) / tq;
      e = p * (1 - p) / (s * s) * (r * r);
      if (trunc) e = std::fmin(nn, e);
    }
    ne[i] = e;
    const double x = p * e;
    if (m == 0) {
      lo[i] = x > 0 ? clab_qbeta(a / 2, x, e - x + 1, 1) : 0;
      hi[i] = x < e ? clab_qbeta(1 - a / 2, x + 1, e - x, 1) : 1;
    } else if (m == 1) {
      // kutil::wilson() of x = p e successes in e: exactly 0 at p = 0 and 1
      // at p = 1 on every platform
      kutil::wilson(x, e, z, &lo[i], &hi[i]);
    } else if (m == 2) {
      if (p > 0 && p < 1) {
        const double l = std::log(p / (1 - p)), h = tq * s / (p * (1 - p));
        lo[i] = 1 / (1 + std::exp(-(l - h)));
        hi[i] = 1 / (1 + std::exp(-(l + h)));
      }
    } else {
      lo[i] = p - tq * s;
      hi[i] = p + tq * s;
    }
  }
}

// est, se, n and df (of one length, NA allowed), method, level and trunc:
// the bounds lo and hi and the effective sizes neff.
bool k_svpci(const Node &a, Node &out, std::string &err) {
  std::vector<double> est, se, n, df, lo, hi, ne;
  std::string m;
  double level = 0;
  bool trunc = true;
  if (!getv(a, "est", est, err, true) || !getv(a, "se", se, err, true) || !getv(a, "n", n, err, true) ||
      !getv(a, "df", df, err, true) || !getch(a, "method", {"beta", "wilson", "logit", "wald"}, m, err) ||
      !getd(a, "level", level, err, 0, 1) || !getb(a, "trunc", trunc, err)) {
    return false;
  }
  if (se.size() != est.size() || n.size() != est.size() || df.size() != est.size()) {
    err = "`se`, `n` and `df` must have one value per value of `est`.";
    return false;
  }
  const int mi = m == "beta" ? 0 : m == "wilson" ? 1 : m == "logit" ? 2 : 3;
  svpci(mi, trunc, level, est, se, n, df, lo, hi, ne);
  out = list();
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.add("neff", vec(ne));
  return true;
}

}  // namespace svk

// svyglr(), svystd() and panatt() (R/svyglr.R): the fit, the inverse and
// the design variance of sgk.h on R's column-major matrices.
namespace svk {

namespace {
// The n x p column-major m as rows.
std::vector<double> rows(const Mat &m) {
  std::vector<double> v(m.v.size());
  for (int i = 0; i < m.r; ++i) {
    for (int j = 0; j < m.c; ++j) v[static_cast<std::size_t>(i) * m.c + j] = m(i, j);
  }
  return v;
}
}  // namespace

// .srfit(): b, conv, iter, Ai (NULL when X'WX is singular) and mu; with
// W (n x r replicate weights) the fit from b for each column instead, as
// the rows of B (NA where the fit did not converge).
bool k_sgfit(const Node &a, Node &out, std::string &err) {
  Mat X, W;
  std::vector<double> y, w, off, b0;
  std::string fam;
  double tol = 0, mx = 0;
  if (!getm(a, "X", X, err) || !getv(a, "y", y, err) || !getv(a, "off", off, err) ||
      !getch(a, "fam", {"gaussian", "binomial", "poisson"}, fam, err) || !getd(a, "tol", tol, err, 0, HUGE_VAL) ||
      !getd(a, "maxit", mx, err, 1, 2147483647.0) || !getv(a, "b", b0, err, false, true) ||
      !getm(a, "W", W, err, false, true) || (W.r == 0 && !getv(a, "w", w, err))) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(X.r), p = static_cast<std::size_t>(X.c);
  if (y.size() != n || off.size() != n || (W.r == 0 && w.size() != n) || (W.r != 0 && W.r != X.r) ||
      (!b0.empty() && b0.size() != p)) {
    err = "`y`, `w`, `off`, `W` and `b` must match `X`.";
    return false;
  }
  const int fm = fam == "gaussian" ? 0 : fam == "binomial" ? 1 : 2, maxit = static_cast<int>(mx);
  const std::vector<double> xr = rows(X);
  out = list();
  sgk::Srf f;
  if (W.r != 0) {
    Mat B(W.c, static_cast<int>(p), kutil::nan());
    for (int r = 0; r < W.c; ++r) {
      sgk::srfit(xr, n, p, y.data(), &W.v[static_cast<std::size_t>(r) * n], off.data(), fm, tol, maxit, &b0, f);
      if (f.conv) {
        for (std::size_t j = 0; j < p; ++j) B(r, static_cast<int>(j)) = f.b[j];
      }
    }
    out.add("B", mnode(B));
    return true;
  }
  sgk::srfit(xr, n, p, y.data(), w.data(), off.data(), fm, tol, maxit, b0.empty() ? nullptr : &b0, f);
  out.add("b", vec(f.b));
  // the standardised design, the inverse of its information and the map
  // back, for the sandwich of .sgtay() (row-major in the kernel)
  {
    Mat Z(static_cast<int>(n), static_cast<int>(p)), Tm(static_cast<int>(p), static_cast<int>(p)),
        Az(static_cast<int>(p), static_cast<int>(p));
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < p; ++j) Z(static_cast<int>(i), static_cast<int>(j)) = f.Z[i * p + j];
    }
    for (std::size_t i = 0; i < p; ++i) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t j = 0; j < p; ++j) {
        Tm(static_cast<int>(i), static_cast<int>(j)) = f.Tm[i * p + j];
        if (f.hasAi) Az(static_cast<int>(i), static_cast<int>(j)) = f.Aiz[i * p + j];
      }
    }
    out.add("Z", mnode(Z));
    out.add("T", mnode(Tm));
    if (f.hasAi) out.add("Aiz", mnode(Az));
  }
  out.add("conv", lgl(f.conv));
  out.add("iter", ival(f.it));
  if (f.hasAi) {
    Mat Ai(static_cast<int>(p), static_cast<int>(p));
    Ai.v = f.Ai;
    out.add("Ai", mnode(Ai));
  } else {
    out.add("Ai", Node());
  }
  out.add("mu", vec(f.mu));
  return true;
}

// .srinv(): the inverse Ai of A, NULL when A is not positive definite.
bool k_sginv(const Node &a, Node &out, std::string &err) {
  Mat A;
  if (!getm(a, "A", A, err)) return false;
  if (A.r != A.c) {
    err = "`A` must be a square matrix.";
    return false;
  }
  std::vector<double> Ai;
  out = list();
  if (sgk::srinv(A.v, static_cast<std::size_t>(A.r), Ai)) {
    Mat m(A.r, A.r);
    m.v = Ai;
    out.add("Ai", mnode(m));
  } else {
    out.add("Ai", Node());
  }
  return true;
}

// .sgvar(): U (n x k), the unit pi of each row and the stratum h of each
// unit (from 1), the units nh and the factor fac of each stratum, adj.
bool k_sgvar(const Node &a, Node &out, std::string &err) {
  Mat U;
  std::vector<double> pi, h;
  sgk::Srp u;
  if (!getm(a, "U", U, err) || !getv(a, "pi", pi, err) || !getv(a, "h", h, err) || !getv(a, "nh", u.nh, err) ||
      !getv(a, "fac", u.fac, err) || !getb(a, "adj", u.adj, err)) {
    return false;
  }
  const std::size_t P = h.size(), H = u.nh.size();
  bool ok = pi.size() == static_cast<std::size_t>(U.r) && u.fac.size() == H;
  for (double v : pi) ok = ok && v >= 1 && v <= static_cast<double>(P);
  for (double v : h) ok = ok && v >= 1 && v <= static_cast<double>(H);
  if (!ok) {
    err = "`pi`, `h`, `nh` and `fac` must describe the rows of `U`.";
    return false;
  }
  for (double v : pi) u.pi.push_back(static_cast<int>(v) - 1);
  for (double v : h) u.h.push_back(static_cast<int>(v) - 1);
  const std::size_t k = static_cast<std::size_t>(U.c);
  Mat V(U.c, U.c);
  V.v = sgk::sgvar(rows(U), static_cast<std::size_t>(U.r), k, u);
  out = mnode(V);
  return true;
}

}  // namespace svk

// svyrat() (R/svyrat.R): the estimators of srat.h.
namespace svk {

// The checked data (y, x, w, the stratum h and unit j of each row, fpc),
// with x1 the two-phase estimator, else the one-phase one (reg, tx, N,
// lonely): est, se, cf (b0, b1), xb, yb, xu, df, and bad, the refusal
// (srat.h, 0 for none).
bool k_svrat(const Node &a, Node &out, std::string &err) {
  srat::Sd d;
  std::vector<double> h, j, x1, nv;
  std::string lone;
  bool reg = false;
  double tx = 0;
  if (!getv(a, "y", d.y, err) || !getv(a, "x", d.x, err) || !getv(a, "w", d.w, err) || !getv(a, "h", h, err) ||
      !getv(a, "j", j, err) || !getv(a, "fpc", d.fpc, err, false, true) || !getb(a, "reg", reg, err) ||
      !getv(a, "tx", nv, err) || !getch(a, "lonely", {"fail", "certainty", "adjust"}, lone, err) ||
      !getv(a, "x1", x1, err, false, true)) {
    return false;
  }
  tx = nv[0];
  const std::size_t n = d.y.size();
  if (d.x.size() != n || d.w.size() != n || h.size() != n || j.size() != n || (!d.fpc.empty() && d.fpc.size() != n)) {
    err = "`x`, `w`, `h`, `j` and `fpc` must have one value per value of `y`.";
    return false;
  }
  d.hasf = !d.fpc.empty();
  for (std::size_t i = 0; i < n; ++i) {
    d.h.push_back(static_cast<int>(h[i]));
    d.j.push_back(static_cast<int>(j[i]));
  }
  double N = kutil::nan();
  if (has(a, "N")) {
    if (!getv(a, "N", nv, err)) return false;
    N = nv[0];
  }
  srat::Rat r{};
  const int lo = lone == "fail" ? 0 : lone == "certainty" ? 1 : 2;
  const int rc = x1.empty() ? srat::rat1(d, reg, tx, N, lo, r) : srat::rat2(d, x1, N, r);
  out = list();
  out.add("bad", num(rc));
  if (rc != srat::OK) return true;
  out.add("est", vec({r.est[0], r.est[1], r.est[2]}));
  out.add("se", vec({r.se[0], r.se[1], r.se[2]}));
  out.add("cf", vec({r.b0, r.b1}));
  out.add("xb", num(r.xb));
  out.add("yb", num(r.yb));
  out.add("xu", num(r.xu));
  out.add("df", num(r.df));
  return true;
}

}  // namespace svk

// svyrep() (R/svyrep.R): the statistics and the replicate variance of
// sgk.h.
namespace svk {

// .srth(): the statistic stat of the rows kept in each domain (k: the
// domain of each row from 1, 0 for a row left out) for each column of the
// weights W, a replicate by domain matrix, NA where undefined.
bool k_srth(const Node &a, Node &out, std::string &err) {
  std::string st;
  std::vector<double> y, x, k;
  Mat W;
  double q = 0;
  if (!getch(a, "stat", {"mean", "total", "prop", "ratio", "quantile"}, st, err) || !getv(a, "y", y, err, true) ||
      !getv(a, "x", x, err, true, true) || !getv(a, "k", k, err) || !getm(a, "W", W, err, true) ||
      !getd(a, "q", q, err, 0, 1)) {
    return false;
  }
  const int sk = st == "mean" ? 0 : st == "total" ? 1 : st == "prop" ? 2 : st == "ratio" ? 3 : 4;
  const std::size_t n = y.size();
  if (k.size() != n || static_cast<std::size_t>(W.r) != n || (sk == 3 && x.size() != n)) {
    err = "`k`, `x` and `W` must have one row per value of `y`.";
    return false;
  }
  int ng = 0;
  for (double v : k) ng = std::max(ng, static_cast<int>(v));
  std::vector<std::vector<std::size_t>> idx(static_cast<std::size_t>(ng));
  for (std::size_t i = 0; i < n; ++i) {
    if (k[i] >= 1) idx[static_cast<std::size_t>(k[i]) - 1].push_back(i);
  }
  Mat th(W.c, ng);
  for (int r = 0; r < W.c; ++r) {
    const double *w = &W.v[static_cast<std::size_t>(r) * n];
    for (int g = 0; g < ng; ++g) th(r, g) = sgk::srth(sk, idx[static_cast<std::size_t>(g)], y.data(), x.data(), w, q);
  }
  out = mnode(th);
  return true;
}

// .srvar(): the replicate variance v of th0 from th (replicates by
// estimates) and r, the replicates used.
bool k_srvar(const Node &a, Node &out, std::string &err) {
  Mat th;
  std::vector<double> th0;
  std::string ty, ctr;
  sgk::Srd o;
  if (!getm(a, "th", th, err, true) || !getv(a, "th0", th0, err, true) ||
      !getch(a, "type", {"boot", "brr", "fay", "jk1", "jkn", "other"}, ty, err) ||
      !getch(a, "ctr", {"est", "mean"}, ctr, err) || !getd(a, "mean", o.mean, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "fay", o.fay, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "scale", o.scale, err, -HUGE_VAL, HUGE_VAL) ||
      !getv(a, "rs", o.rs, err)) {
    return false;
  }
  const std::size_t k = static_cast<std::size_t>(th.c);
  if (th0.size() != k || o.rs.size() != static_cast<std::size_t>(th.r)) {
    err = "`th0` and `rs` must match `th`.";
    return false;
  }
  static const char *const tn[] = {"boot", "brr", "fay", "jk1", "jkn", "other"};
  for (int i = 0; i < 6; ++i) {
    if (ty == tn[i]) o.type = i;
  }
  o.ctr = ctr == "est" ? 0 : 1;
  o.R = static_cast<std::size_t>(th.r);
  std::vector<double> v;
  int r = 0;
  sgk::srvar(rows(th), k, th0, o, v, r);
  Mat vm(th.c, th.c);
  vm.v = v;
  out = list();
  out.add("v", mnode(vm));
  out.add("r", ival(r));
  return true;
}

}  // namespace svk

// svystd() (R/svystd.R): the cells, the influence values and the
// replicate variance of sgk.h.
namespace svk {

namespace {

// The data of .ssdat(): y, x, the level a and group g of each row from 1
// (0: a row left out) as sgk takes them (from 0, -1 left out), the shares
// sh and the groups ng.
bool ssargs(const Node &a, std::vector<double> &y, std::vector<double> &x, std::vector<int> &al,
            std::vector<int> &gl, std::vector<double> &sh, int &ng, std::string &err) {
  std::vector<double> av, gv;
  if (!getv(a, "y", y, err, true) || !getv(a, "x", x, err, true) || !getv(a, "a", av, err) ||
      !getv(a, "g", gv, err) || !getv(a, "sh", sh, err) || !geti(a, "ng", ng, err, 1)) {
    return false;
  }
  const std::size_t n = y.size();
  if (x.size() != n || av.size() != n || gv.size() != n) {
    err = "`x`, `a` and `g` must have one value per value of `y`.";
    return false;
  }
  al.resize(n);
  gl.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const bool in = av[i] >= 1 && av[i] <= static_cast<double>(sh.size()) && gv[i] >= 1 && gv[i] <= ng;
    al[i] = in ? static_cast<int>(av[i]) - 1 : -1;
    gl[i] = in ? static_cast<int>(gv[i]) - 1 : -1;
  }
  return true;
}

Node ssmat(const std::vector<double> &v, std::size_t r, std::size_t c) {
  Mat m(static_cast<int>(r), static_cast<int>(c));
  m.v = v;
  return mnode(m);
}

}  // namespace

// .ssfit(): the cells with the weights w; hole (the first empty cell)
// and nocell (the first group without a cell) from 1, 0 for none.
bool k_ssfit(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, x, w, sh;
  std::vector<int> al, gl;
  int ng = 0;
  bool stop = false;
  if (!ssargs(a, y, x, al, gl, sh, ng, err) || !getv(a, "w", w, err, true) || !getb(a, "stop", stop, err)) {
    return false;
  }
  if (w.size() != y.size()) {
    err = "`w` must have one value per value of `y`.";
    return false;
  }
  sgk::Ssf f;
  sgk::ssfit(al, gl, y, x, w.data(), sh, static_cast<std::size_t>(ng), stop, f);
  const std::size_t na = sh.size(), g = static_cast<std::size_t>(ng);
  Node ren;
  ren.k = Node::LGL;
  for (char r : f.ren) ren.d.push_back(r ? 1.0 : 0.0);
  out = list();
  out.add("num", ssmat(f.num, na, g));
  out.add("den", ssmat(f.den, na, g));
  out.add("rate", ssmat(f.rate, na, g));
  out.add("S", ssmat(f.S, na, g));
  out.add("R", vec(f.R));
  out.add("ren", ren);
  out.add("n", ssmat(f.cnt, na, g));
  out.add("hole", ival(f.hole + 1.0));
  out.add("nocell", ival(f.nocell + 1.0));
  return true;
}

// .sstay(): the influence values U (rows by the rates, differences and
// ratios) of the fit with the weights w and the reference group r0.
bool k_ssu(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, x, w, sh;
  std::vector<int> al, gl;
  int ng = 0, r0 = 0;
  if (!ssargs(a, y, x, al, gl, sh, ng, err) || !getv(a, "w", w, err, true) || !geti(a, "r0", r0, err, 1)) {
    return false;
  }
  if (w.size() != y.size() || r0 > ng) {
    err = "`w` must match `y` and `r0` the groups.";
    return false;
  }
  sgk::Ssf f;
  sgk::ssfit(al, gl, y, x, w.data(), sh, static_cast<std::size_t>(ng), false, f);
  const std::size_t g = static_cast<std::size_t>(ng), n = y.size(), ns = 3 * g - 2;
  const std::vector<double> U =
      sgk::ssu(al, gl, y, x, w.data(), f, sh.size(), g, static_cast<std::size_t>(r0) - 1);
  Mat m(static_cast<int>(n), static_cast<int>(ns));
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < ns; ++j) m(static_cast<int>(i), static_cast<int>(j)) = U[i * ns + j];
  }
  out = mnode(m);
  return true;
}

// .ssrep(): the replicate variance v of the rates, differences and
// ratios with the weights W (rows by replicates), and r, the replicates
// used for each.
bool k_ssrep(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, x, w, sh;
  std::vector<int> al, gl;
  int ng = 0, r0 = 0;
  bool stop = false;
  Mat W;
  std::string ty, ctr;
  sgk::Srd o;
  if (!ssargs(a, y, x, al, gl, sh, ng, err) || !getv(a, "w", w, err, true) || !getb(a, "stop", stop, err) ||
      !geti(a, "r0", r0, err, 1) || !getm(a, "W", W, err, true) ||
      !getch(a, "type", {"boot", "brr", "fay", "jk1", "jkn", "other"}, ty, err) ||
      !getch(a, "ctr", {"est", "mean"}, ctr, err) || !getd(a, "mean", o.mean, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "fay", o.fay, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "scale", o.scale, err, -HUGE_VAL, HUGE_VAL) ||
      !getv(a, "rs", o.rs, err)) {
    return false;
  }
  const std::size_t n = y.size(), g = static_cast<std::size_t>(ng), R = static_cast<std::size_t>(W.c);
  if (w.size() != n || static_cast<std::size_t>(W.r) != n || o.rs.size() != R || r0 > ng) {
    err = "`W` must have one row per value of `y` and `rs` one value per replicate.";
    return false;
  }
  static const char *const tn[] = {"boot", "brr", "fay", "jk1", "jkn", "other"};
  for (int i = 0; i < 6; ++i) {
    if (ty == tn[i]) o.type = i;
  }
  o.ctr = ctr == "est" ? 0 : 1;
  o.R = R;
  const std::size_t q = static_cast<std::size_t>(r0) - 1;
  sgk::Ssf f;
  sgk::ssfit(al, gl, y, x, w.data(), sh, g, stop, f);
  const std::vector<double> th0 = sgk::sscmp(f.R, q, false);
  const std::size_t ns = th0.size();
  std::vector<double> TH(R * ns);
  for (std::size_t r = 0; r < R; ++r) {
    sgk::ssfit(al, gl, y, x, W.v.data() + r * n, sh, g, stop, f);
    const std::vector<double> th = sgk::sscmp(f.R, q, true);
    for (std::size_t j = 0; j < ns; ++j) TH[r * ns + j] = th[j];
  }
  std::vector<double> v(ns), rr(ns);
  for (std::size_t j = 0; j < ns; ++j) {
    std::vector<double> tj(R), vj;
    for (std::size_t r = 0; r < R; ++r) tj[r] = TH[r * ns + j];
    int k = 0;
    sgk::srvar(tj, 1, {th0[j]}, o, vj, k);
    v[j] = vj[0];
    rr[j] = k;
  }
  out = list();
  out.add("v", vec(v));
  out.add("r", ivec(rr));
  return true;
}

}  // namespace svk

// The kernels of sk3.h.
#include "sk3.h"

// The kernels of sk4.h.
#include "sk4.h"
