// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, learning: the perceptron of one hidden layer of logistic
// units (the network of 'nnet'), fitted by minimising the weighted sum of
// squares or the weighted entropy plus decay times the sum of squared
// weights, by the variable-metric (BFGS) method of R's optim() (vmmin,
// after Nash 1990). Weights are laid out as 'nnet' lays them out: for
// each hidden unit its bias and its p input weights, then the output's
// bias and its h hidden weights.
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

namespace {

inline double lgs(double f) { return f >= 0.0 ? 1.0 / (1.0 + std::exp(-f)) : std::exp(f) / (1.0 + std::exp(f)); }

struct Net {
  const MlpIn &in;
  std::vector<double> hv;
  explicit Net(const MlpIn &i) : in(i), hv(static_cast<std::size_t>(i.h)) {}
  // the output at row k of z (nz rows); hv the hidden values
  double out(const double *w, const double *z, std::int64_t nz, int k) {
    const int p = in.p, h = in.h;
    double o = w[h * (p + 1)];
    for (int u = 0; u < h; ++u) {
      const double *wu = w + u * (p + 1);
      double a = wu[0];
      for (int j = 0; j < p; ++j) a += wu[j + 1] * z[j * nz + k];
      hv[u] = lgs(a);
      o += w[h * (p + 1) + 1 + u] * hv[u];
    }
    return in.ent ? lgs(o) : o;
  }
  // the objective, and its gradient into g when g is not null
  static double cfg(const double *w, double *g, void *c) { return static_cast<Net *>(c)->fg(w, g); }
  double fg(const double *w, double *g) {
    const int p = in.p, h = in.h, nw = h * (p + 2) + 1;
    double f = 0.0;
    if (g) {
      for (int q = 0; q < nw; ++q) g[q] = 0.0;
    }
    for (int i = 0; i < in.n; ++i) {
      if (!(in.w[i] > 0.0)) continue;
      const double o = out(w, in.x, in.n, i), y = in.y[i];
      double d;
      if (in.ent) {
        f -= in.w[i] * (y > 0.0 ? y * std::log(o) : 0.0) + in.w[i] * (y < 1.0 ? (1.0 - y) * std::log(1.0 - o) : 0.0);
        d = in.w[i] * (o - y);  // d f / d (output's input)
      } else {
        f += in.w[i] * (y - o) * (y - o);
        d = 2.0 * in.w[i] * (o - y);
      }
      if (!g) continue;
      const int ob = h * (p + 1);
      g[ob] += d;
      for (int u = 0; u < h; ++u) {
        g[ob + 1 + u] += d * hv[u];
        const double e = d * w[ob + 1 + u] * hv[u] * (1.0 - hv[u]);
        g[u * (p + 1)] += e;
        for (int j = 0; j < p; ++j) g[u * (p + 1) + j + 1] += e * in.x[static_cast<std::int64_t>(j) * in.n + i];
      }
    }
    for (int q = 0; q < nw; ++q) {
      f += in.decay * w[q] * w[q];
      if (g) g[q] += 2.0 * in.decay * w[q];
    }
    return f;
  }
};

}  // namespace

// vmmin of R (src/appl/optim.c): BFGS from b (n0 values, overwritten with
// the minimum), every parameter free, as optim(method = "BFGS") runs it
int vmmin(int n0, double *b, Fg fg, void *ctx, int maxit, double abstol, double reltol, double work, double &fv,
          int &it) {
  std::vector<double> g(static_cast<std::size_t>(n0)), t(g), X(g), c(g);
  std::vector<double> B(static_cast<std::size_t>(n0) * n0);
  const double stepredn = 0.2, acctol = 0.0001, reltest = 10.0;
  double f = fg(b, nullptr, ctx);
  if (!std::isfinite(f)) return CLAB_EDOM;
  double fmin = f;
  int fc = 1, gc = 1, iter = 0, count = 0, ilast = 0;
  fg(b, g.data(), ctx);
  if (maxit > 0) {
    ++iter;
    ilast = gc;
    do {
      if (kutil::stop(work)) return CLAB_EINTR;
      if (ilast == gc) {
        for (int i = 0; i < n0; ++i) {
          for (int j = 0; j < i; ++j) B[static_cast<std::size_t>(i) * n0 + j] = 0.0;
          B[static_cast<std::size_t>(i) * n0 + i] = 1.0;
        }
      }
      for (int i = 0; i < n0; ++i) {
        X[i] = b[i];
        c[i] = g[i];
      }
      double gp = 0.0;
      for (int i = 0; i < n0; ++i) {
        double s = 0.0;
        for (int j = 0; j <= i; ++j) s -= B[static_cast<std::size_t>(i) * n0 + j] * g[j];
        for (int j = i + 1; j < n0; ++j) s -= B[static_cast<std::size_t>(j) * n0 + i] * g[j];
        t[i] = s;
        gp += s * g[i];
      }
      if (gp < 0.0) {
        double sl = 1.0;
        bool acc = false;
        do {
          count = 0;
          for (int i = 0; i < n0; ++i) {
            b[i] = X[i] + sl * t[i];
            if (reltest + X[i] == reltest + b[i]) ++count;
          }
          if (count < n0) {
            f = fg(b, nullptr, ctx);
            ++fc;
            acc = std::isfinite(f) && (f <= fmin + gp * sl * acctol);
            if (!acc) sl *= stepredn;
          }
        } while (!(count == n0 || acc));
        const bool enough = (f > abstol) && std::fabs(f - fmin) > reltol * (std::fabs(fmin) + reltol);
        if (!enough) {
          count = n0;
          fmin = f;
        }
        if (count < n0) {
          fmin = f;
          fg(b, g.data(), ctx);
          ++gc;
          ++iter;
          double D1 = 0.0;
          for (int i = 0; i < n0; ++i) {
            t[i] *= sl;
            c[i] = g[i] - c[i];
            D1 += t[i] * c[i];
          }
          if (D1 > 0.0) {
            double D2 = 0.0;
            for (int i = 0; i < n0; ++i) {
              double s = 0.0;
              for (int j = 0; j <= i; ++j) s += B[static_cast<std::size_t>(i) * n0 + j] * c[j];
              for (int j = i + 1; j < n0; ++j) s += B[static_cast<std::size_t>(j) * n0 + i] * c[j];
              X[i] = s;
              D2 += s * c[i];
            }
            D2 = 1.0 + D2 / D1;
            for (int i = 0; i < n0; ++i) {
              for (int j = 0; j <= i; ++j) {
                B[static_cast<std::size_t>(i) * n0 + j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1;
              }
            }
          } else {
            ilast = gc;
          }
        } else if (ilast < gc) {
          count = 0;
          ilast = gc;
        }
      } else {
        count = 0;
        if (ilast == gc) count = n0;
        else ilast = gc;
      }
      if (iter >= maxit) break;
      if (gc - ilast > 2 * n0) ilast = gc;
    } while (count != n0 || ilast != gc);
  }
  fv = fmin;
  it = iter;
  (void)fc;
  return CLAB_OK;
}

int mlpfit(const MlpIn &in, MlpOut &o) {
  const int n0 = in.h * (in.p + 2) + 1;
  if (in.n < 1 || in.p < 1 || in.h < 1 || !(in.decay >= 0.0) || in.maxit < 0) return CLAB_EARG;
  Net net(in);
  std::vector<double> b(in.w0, in.w0 + n0);
  double fmin = 0.0;
  int iter = 0;
  const int rc = vmmin(n0, b.data(), &Net::cfg, &net, in.maxit, in.abstol, in.reltol, static_cast<double>(in.n) * n0,
                       fmin, iter);
  if (rc != CLAB_OK) return rc;
  o = MlpOut();
  o.wts = b;
  o.value = fmin;
  o.iter = iter;
  o.conv = in.maxit == 0 || iter < in.maxit;  // maxit 0: no iteration was asked
  o.fit.resize(static_cast<std::size_t>(in.n));
  mlprun(in.p, in.h, in.ent, b.data(), in.x, in.n, o.fit.data());
  return CLAB_OK;
}

void mlprun(int p, int h, int ent, const double *w, const double *z, int nz, double *f) {
  MlpIn in = {};
  in.p = p;
  in.h = h;
  in.ent = ent;
  Net net(in);
  for (int k = 0; k < nz; ++k) f[k] = net.out(w, z, nz, k);
}

}  // namespace lrx
