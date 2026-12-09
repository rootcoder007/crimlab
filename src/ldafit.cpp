// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, ldafit(): linear and quadratic discriminant analysis (Hastie,
// Tibshirani and Friedman 2009, The Elements of Statistical Learning, 2nd
// ed., section 4.3). Class means, the pooled (LDA) or per-class (QDA)
// covariance with denominators n - K and n_k - 1, its upper Cholesky
// factor R, posteriors from log pi_k - sum log R_jj - |R'^-1 (x - mu_k)|^2
// / 2 by softmax, and for LDA the canonical variates: the eigenvectors of
// R'^-1 S_B R^-1 mapped back by R^-1, so that a' S a = I. A kept model
// ("crimlab model", kind "ldafit") forecasts new rows without a refit.
#include <cmath>
#include <string>
#include <vector>

#include "lrn2k.h"
#include "svk.h"
#include "kutil.h"

namespace ldak {
using svk::Mat;
using svk::Node;

// The upper factor of S, refused when S is not positive definite or a
// column is (nearly) a combination of the ones before it.
bool fac(const Mat &S, Mat &R, std::string &err) {
  bool ok = svk::chol(S, R);
  for (int j = 0; ok && j < S.r; ++j) ok = S(j, j) > 0 && R(j, j) / std::sqrt(S(j, j)) >= 1e-6;
  if (!ok) err = "the covariance matrix is not positive definite: collinear or constant columns of `x`.";
  return ok;
}

// z = R'^-1 d (R upper p x p, at column offset o of ch), in place.
void fsolve(const Mat &ch, int o, double *z) {
  const int p = ch.r;
  for (int j = 0; j < p; ++j) {
    double s = z[j];
    for (int i = 0; i < j; ++i) s -= ch(i, o + j) * z[i];
    z[j] = s / ch(j, o + j);
  }
}

// Posteriors of the rows of X: means K x p, ch p x pK (one factor per
// class, or one for all when ch has p columns), prior K.
Mat post(const Mat &X, const Mat &mu, const Mat &ch, const std::vector<double> &pr) {
  const int K = mu.r, p = mu.c;
  const bool one = ch.c == p;
  Mat P(X.r, K);
  std::vector<double> d(static_cast<std::size_t>(K)), z(static_cast<std::size_t>(p));
  for (int i = 0; i < X.r; ++i) {
    for (int k = 0; k < K; ++k) {
      const int o = one ? 0 : k * p;
      double ld = 0, q = 0;
      for (int j = 0; j < p; ++j) {
        z[static_cast<std::size_t>(j)] = X(i, j) - mu(k, j);
        ld += std::log(ch(j, o + j));
      }
      fsolve(ch, o, z.data());
      for (double v : z) q += v * v;
      d[static_cast<std::size_t>(k)] = std::log(pr[static_cast<std::size_t>(k)]) - ld - q / 2;
    }
    lrn2k::smax(d.data(), K);
    for (int k = 0; k < K; ++k) P(i, k) = d[static_cast<std::size_t>(k)];
  }
  return P;
}

// The canonical variates of LDA: scaling V (p x q), scores, eigenvalues.
void canon(const Mat &X, const Mat &mu, const std::vector<int> &nk, const Mat &ch, Node &out) {
  const int n = X.r, p = X.c, K = mu.r, q = std::min(p, K - 1);
  std::vector<double> xb(static_cast<std::size_t>(p), 0.0);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) xb[static_cast<std::size_t>(j)] += X(i, j);
    xb[static_cast<std::size_t>(j)] /= n;
  }
  Mat B(p, p);  // R'^-1 S_B, column by column
  for (int c = 0; c < p; ++c) {
    kutil::intr(static_cast<double>(p));
    for (int r = 0; r < p; ++r) {
      double s = 0;
      for (int k = 0; k < K; ++k) {
        s += nk[static_cast<std::size_t>(k)] * (mu(k, r) - xb[static_cast<std::size_t>(r)]) *
             (mu(k, c) - xb[static_cast<std::size_t>(c)]);
      }
      B(r, c) = s / (K - 1);
    }
    fsolve(ch, 0, &B.v[static_cast<std::size_t>(c) * p]);
  }
  Mat A = svk::tr(B);  // R'^-1 (R'^-1 S_B)' = R'^-1 S_B R^-1
  for (int c = 0; c < p; ++c) fsolve(ch, 0, &A.v[static_cast<std::size_t>(c) * p]);
  for (int r = 0; r < p; ++r) {
    for (int c = 0; c < r; ++c) A(r, c) = A(c, r) = (A(r, c) + A(c, r)) / 2;
  }
  std::vector<double> ev;
  Mat E;
  svk::eigsym(A, ev, E);
  Mat V(p, q), S(n, q);
  for (int c = 0; c < q; ++c) {
    for (int j = p - 1; j >= 0; --j) {  // V = R^-1 E by back substitution
      double s = E(j, c);
      for (int i = j + 1; i < p; ++i) s -= ch(j, i) * V(i, c);
      V(j, c) = s / ch(j, j);
    }
    int f = 0;
    while (f < p - 1 && V(f, c) == 0) ++f;
    if (V(f, c) < 0) {
      for (int j = 0; j < p; ++j) V(j, c) = -V(j, c);
    }
    for (int i = 0; i < n; ++i) {
      double s = 0;
      for (int j = 0; j < p; ++j) s += (X(i, j) - xb[static_cast<std::size_t>(j)]) * V(j, c);
      S(i, c) = s;
    }
  }
  ev.resize(static_cast<std::size_t>(q));
  out.add("scaling", svk::mnode(V));
  out.add("scores", svk::mnode(S));
  out.add("eig", svk::vec(ev));
}

// Forecasts at the rows of z into out: ppost (posteriors) and pred (codes).
void fore(const Mat &z, const Mat &mu, const Mat &ch, const std::vector<double> &pr, Node &out, const char *pn,
          const char *cn) {
  const Mat P = post(z, mu, ch, pr);
  std::vector<double> c(static_cast<std::size_t>(z.r));
  for (int i = 0; i < z.r; ++i) c[static_cast<std::size_t>(i)] = lrn2k::amax(P, i);
  out.add(pn, svk::mnode(P));
  out.add(cn, svk::ivec(c));
}

}  // namespace ldak

namespace svk {

// ldafit: x (n x p), y (codes 0..K-1), type "lda" or "qda", prior NULL
// (the class shares) or K positive numbers summing to 1, newx NULL or rows
// to forecast; or mdl (a kept model) and newx.
bool k_ldafit(const Node &a, Node &out, std::string &err) {
  using namespace ldak;
  Mat mu, ch, z;
  std::vector<double> pr;
  int p = 0;
  if (has(a, "mdl")) {
    const Node *m = nullptr;
    if (!lrn2k::mread(a, "ldafit", m, p, err) || !getm(*m, "means", mu, err) || !getm(*m, "ch", ch, err) ||
        !getv(*m, "prior", pr, err))
      return false;
    if (mu.c != p || ch.r != p || (ch.c != p && ch.c != p * mu.r) || static_cast<int>(pr.size()) != mu.r) {
      err = "`mdl`: `means`, `ch` and `prior` do not match its classes and columns.";
      return false;
    }
    for (int j = 0; j < ch.c; ++j) {
      if (!(ch(j % p, j) > 0)) {
        err = "`mdl$ch` must hold Cholesky factors with a positive diagonal.";
        return false;
      }
    }
    if (!lrn2k::newx(a, p, z, err)) return false;
    if (z.r == 0) {
      err = "`newx` must be a numeric matrix.";
      return false;
    }
    fore(z, mu, ch, pr, out, "post", "class");
    return true;
  }
  Mat X;
  std::vector<int> y;
  int K = 0;
  if (!getm(a, "x", X, err) || !lrn2k::ycode(a, "y", X.r, K, y, err)) return false;
  const int n = X.r;
  p = X.c;
  std::string type;
  if (!getch(a, "type", {"lda", "qda"}, type, err)) return false;
  std::vector<int> nk(static_cast<std::size_t>(K), 0);
  for (int c : y) ++nk[static_cast<std::size_t>(c)];
  if (has(a, "prior")) {
    if (!getv(a, "prior", pr, err)) return false;
    double s = 0;
    bool ok = static_cast<int>(pr.size()) == K;
    for (double v : pr) ok = ok && v > 0, s += v;
    if (!ok || std::fabs(s - 1) > 1e-8) {
      err = msg("`prior` must be %d positive numbers that sum to 1.", K);
      return false;
    }
  } else {
    for (int k = 0; k < K; ++k) pr.push_back(static_cast<double>(nk[static_cast<std::size_t>(k)]) / n);
  }
  mu = Mat(K, p);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) mu(y[static_cast<std::size_t>(i)], j) += X(i, j);
    for (int k = 0; k < K; ++k) mu(k, j) /= nk[static_cast<std::size_t>(k)];
  }
  const bool lda = type == "lda";
  if (lda && n <= K) {
    err = "`x` needs more rows than classes.";
    return false;
  }
  const int G = lda ? 1 : K;
  ch = Mat(p, p * G);
  Mat cv(p, p * G);
  for (int g = 0; g < G; ++g) {
    const double den = lda ? n - K : nk[static_cast<std::size_t>(g)] - 1;
    if (!lda && nk[static_cast<std::size_t>(g)] <= p) {
      err = msg("class %d has %d rows, no more than the %d columns.", g, nk[static_cast<std::size_t>(g)], p);
      return false;
    }
    Mat S(p, p), R;
    for (int i = 0; i < n; ++i) {
      const int c = y[static_cast<std::size_t>(i)];
      if (!lda && c != g) continue;
      for (int r = 0; r < p; ++r) {
        for (int s = 0; s <= r; ++s) S(r, s) += (X(i, r) - mu(c, r)) * (X(i, s) - mu(c, s));
      }
    }
    for (int r = 0; r < p; ++r) {
      for (int s = 0; s <= r; ++s) S(s, r) = S(r, s) = S(r, s) / den;
    }
    if (!fac(S, R, err)) return false;
    for (int r = 0; r < p; ++r) {
      kutil::intr(static_cast<double>(p));
      for (int s = 0; s < p; ++s) {
        ch(r, g * p + s) = R(r, s);
        double t = 0;  // crossprod(R), as the R side reports it
        for (int u = 0; u <= std::min(r, s); ++u) t += R(u, r) * R(u, s);
        cv(r, g * p + s) = t;
      }
    }
  }
  out.add("prior", vec(pr));
  out.add("means", mnode(mu));
  out.add("cov", mnode(cv));
  out.add("ch", mnode(ch));
  fore(X, mu, ch, pr, out, "post", "class");
  if (lda) canon(X, mu, nk, ch, out);
  if (!lrn2k::newx(a, p, z, err)) return false;
  if (z.r > 0) fore(z, mu, ch, pr, out, "ppost", "pred");
  Node m = lrn2k::mhead("ldafit", p, a);
  m.add("type", str(type));
  m.add("prior", vec(pr));
  m.add("means", mnode(mu));
  m.add("ch", mnode(ch));
  lrn2k::mlev(m, a, K);
  out.add("mdl", m);
  return true;
}

}  // namespace svk
