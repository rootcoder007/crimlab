// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The tree learners of libcrimlab and the other learners added with them
// (classification and regression trees, classification forests,
// stochastic gradient boosting, support vector machines, multilayer
// perceptrons, Bayesian additive regression trees). The kernels are C++:
// results of unknown size come back in vectors, so a failed allocation
// throws and the boundary of the caller answers (CLAB_TRY in the JSON
// entry, the entry points of glue.cpp in R). Each returns CLAB_OK,
// CLAB_EARG, CLAB_EDOM or CLAB_EINTR. One thread, and every random draw
// from kutil::rng, so a seed gives the same result on every platform.
//
// A matrix of predictors is column-major doubles; ncat[j] is 0 for a
// numeric column and the number of levels L of a categorical one, whose
// values are the level codes 0..L-1 (any other value: a level not seen).
#ifndef CLAB_LRN_H
#define CLAB_LRN_H

#include <cstdint>
#include <vector>

#include "kutil.h"

namespace lrx {

// The columns of a matrix coded for the split search. A numeric column j
// with u distinct values keeps them (ex[j] = 1; the code of a value is
// its rank, 0..u-1) when maxb < 1 or u <= maxb; otherwise it keeps maxb - 1
// or fewer cut points at its order statistics (ex[j] = 0; the code of a
// value is the number of cut points below it). A split "codes <= a to
// the left" is then a split "x <= thr(j, a, b)" of the values, b the next
// code present. A categorical column (ex[j] = 2) is coded by its levels.
struct Cod {
  int n = 0, p = 0;
  std::vector<int> c;     // n p codes, column-major
  std::vector<double> v;  // column j: v[off[j]..off[j + 1])
  std::vector<int> off;   // p + 1
  std::vector<int> nc;    // levels of column j (0: numeric)
  std::vector<char> ex;
  int nb(int j) const { return ex[j] == 2 ? nc[j] : off[j + 1] - off[j] + (ex[j] ? 0 : 1); }
  // the cut between the codes a < b of column j: the midpoint of the two
  // values (the lower value when the midpoint rounds to the upper one), or
  // the upper edge of bin a
  double thr(int j, int a, int b) const {
    const double *q = v.data() + off[j];
    if (!ex[j]) return q[a];
    const double m = q[a] + 0.5 * (q[b] - q[a]);
    return m < q[b] ? m : q[a];
  }
};
// CLAB_EDOM for a categorical value outside 0..L-1. na: a missing value
// (NaN) is allowed and coded -1, which best1() leaves out.
int code(const double *x, int n, int p, const int *ncat, int maxb, Cod &o, bool na = false);

// What a split is judged on. crit 0: Gini, 1: entropy (K classes, cls the
// class of each row); 2: the sum of squares of y. wt: the weight of each
// row; ct: the rows each row stands for (nullptr: one), which the least
// size of a child counts. maxcat: with more than two classes, a
// categorical column with at most maxcat levels present in a node is
// split by the best of all divisions of them into two sets; with more, by
// the best cut of the levels ordered by the share of each class in turn.
struct Tgt {
  int crit, K;
  const int *cls;
  const double *y, *wt;
  const int *ct;
  int maxcat;
};
// The sums a node keeps: the weight of each class, or (w, wy, wyy).
inline int nst(const Tgt &t) { return t.crit == 2 ? 3 : t.K; }
void stat(const Tgt &t, const int *idx, int lo, int hi, double *s, int *cnt);
// The impurity mass of a node with sums s: W - sum_k s_k^2 / W (Gini),
// -sum_k s_k log(s_k / W) (entropy), wyy - wy^2 / w (squares).
double imp(const Tgt &t, const double *s);

struct Wk {
  std::vector<double> hw, lf, rt, key;
  std::vector<int> hn, tch, ord;
};
void wkinit(const Cod &cd, const Tgt &t, Wk &w);

// A split of column j. Numeric: rows with code <= a go left, b the next
// code present. Categorical (cat): lv[c] is 1 for a level that goes left,
// 0 for one that goes right, 2 for one the node does not hold. gain: the
// decrease of the impurity mass.
struct Spl {
  double gain = 0.0;
  int j = -1, a = 0, b = 0;
  bool cat = false;
  std::vector<unsigned char> lv;
};
// The best split of the rows idx[lo..hi) on column j, each child holding
// at least minb rows, kept in sp when its gain passes sp.gain by more than
// tol (so of equal splits the first found stays). s, cnt: the sums and the
// rows of the node. Rows missing column j (code -1) are left out: the gain
// is then that of the rows observed, times their share of the node's
// weight, and minb counts the rows observed (rpart's rule).
void best1(const Cod &cd, const Tgt &t, const int *idx, int lo, int hi, int j,
           int minb, const double *s, int cnt, double tol, Spl &sp, Wk &w);
// idx[lo..hi) with the rows that go left first, in their order; returns
// where the rest starts.
int part(const Cod &cd, int *idx, int lo, int hi, const Spl &sp);

// Splits as a model keeps them. A node splits on column var (-1: a leaf)
// at cut, or, when cat >= 0, by the block of 1 + L flags at cs[cat]: the
// first for a level not seen, then one per level, 1 for left. A level the
// node did not hold when it was split goes where most of its rows went.
inline bool goleft(double xv, double cut, int cat, const int *cs, int L) {
  if (cat < 0) return xv <= cut;
  const int c = xv >= 0.0 && xv < L ? static_cast<int>(xv) : -1;
  return cs[cat + c + 1] != 0;
}
// The block of a categorical split appended to cs; returns its offset.
int catblk(const Spl &sp, int L, bool lbig, std::vector<int> &cs);

// cartr(): a classification or regression tree.
struct CartIn {
  const double *x;
  int n, p;
  const int *ncat;
  int reg;              // 1: regression on y; 0: classes cls in 0..K-1
  int K;
  const int *cls;
  const double *y;
  const double *w;      // case weights, positive
  const double *prior;  // K, summing to 1
  const double *loss;   // K x K, loss[k + K j]: true k forecast as j
  int crit;             // 0 Gini, 1 entropy
  int minsplit, minb, maxdepth, maxcat;
  double cp;
  int nf;               // folds (0: no cross-validation)
  const int *fold;      // the fold of each row, 0..nf-1
  int sur = 0;          // the most surrogate splits kept per split (0: none)
};
struct CartOut {
  // the nodes in depth-first order, the left child of node i at i + 1
  std::vector<double> id, cut, wt, risk, cmpl, gain, yval, cnt;
  std::vector<int> var, rgt, n, cat, cs;
  // the table of nested subtrees
  std::vector<double> cp, rel, xerr, xstd;
  std::vector<int> nsplit;
  // with sur > 0: the surrogate splits of node i at soff[i]..soff[i + 1)
  // (numeric columns, scat -1: x <= scut goes left when sdir is 1, x > scut
  // when 0; categorical columns: level c goes as scs[scat[q] + c] says, 1
  // left, 0 right, -1 a level the node did not hold: the next surrogate),
  // best agreement first (sagr: the share of the node's weight sent as the
  // primary split sends it); maj 1 when the left child holds at least half
  std::vector<int> soff, svar, sdir, maj, scat, scs;
  std::vector<double> scut, sagr;
};
int cart(const CartIn &in, CartOut &o);
// cartrun() where a missing value (NaN) of a split's column sends the row
// by the first surrogate whose column is not missing, else the majority way
void cartruns(const double *x, int n, const int *ncat, int nn, const int *var, const double *cut, const int *cat,
              const int *cs, const int *rgt, const double *cmpl, double cp, const int *soff, const int *svar,
              const double *scut, const int *sdir, const int *maj, const int *scat, const int *scs, int *node);
// The node each row of x (n rows) reaches in the subtree kept at
// complexity cp (a node is split further while its cmpl > cp).
void cartrun(const double *x, int n, const int *ncat, int nn, const int *var,
             const double *cut, const int *cat, const int *cs, const int *rgt,
             const double *cmpl, double cp, int *node);

// rfcls(): a classification forest (Breiman 2001) with bags stratified by
// class.
struct RfIn {
  const double *x;
  int n, p;
  const int *ncat;
  int K;
  const int *cls;     // classes 0..K-1
  const double *w;    // the chance of a row in its stratum (nullptr: equal)
  int strat;          // 1: nbag[k] draws from class k; 0: nbag[0] from all
  const int *nbag;
  int repl;           // draws with replacement
  int ntree, mtry, minnode, maxcat;
  int imp, keep;
  unsigned int seed;
  const double *xt;   // nt rows to forecast
  int nt;
};
// A stored forest: the trees one after another, tree t at nodes
// off[t]..off[t + 1); the left child of node i is i + 1, the right one
// rgt[i]; lc the class of a leaf.
struct RfMdl {
  std::vector<int> off, var, cat, cs, rgt, lc;
  std::vector<double> cut;
};
struct RfOut {
  std::vector<double> vote;   // n x K: out-of-bag vote shares (NaN: none)
  std::vector<int> noob;      // n: the trees that left the row out
  std::vector<double> pvote;  // nt x K
  std::vector<double> imp;    // p x (K + 1)
  RfMdl m;
  std::vector<int> inb;       // with keep, n x ntree: the draws of each row in each tree's bag
};
int rfcls(const RfIn &in, RfOut &o);
// The vote shares (n x K, column-major) of a stored forest at n rows.
void rfrun(const double *x, int n, const int *ncat, int K, int ntree,
           const int *off, const int *var, const double *cut, const int *cat,
           const int *cs, const int *rgt, const int *lc, double *vote);

// sgbst(): stochastic gradient boosting (Friedman 2001, 2002) of
// regression trees grown best first to nsplit splits, as 'gbm' grows
// them. dist 0 gaussian, 1 bernoulli, 2 poisson, 3 laplace, 4 quantile
// (at alpha), 5 adaboost; y is 0/1 for 1 and 5.
struct BstIn {
  const double *x;
  int n, p;
  const int *ncat;
  int dist;
  double alpha;
  const double *y, *w;  // w: case weights, none negative
  int ntree, nsplit, minnode, maxcat;
  double shr, bag;
  unsigned int seed;
  int nf;           // folds (0: none)
  const int *fold;  // the fold of each row, 0..nf-1
  // dist 6, multinomial (Friedman 2001, algorithm 6): y the class codes
  // 0..K-1; each round grows K trees on y_k - p_k, softmax p
  int K = 0;
};
// A stored ensemble: tree t at nodes off[t]..off[t + 1); lft, rgt the
// children (-1 at a leaf); val the leaf value times the shrinkage.
struct BstMdl {
  std::vector<int> off, var, cat, cs, lft, rgt;
  std::vector<double> cut, val;
};
struct BstOut {
  double f0 = 0.0;
  std::vector<double> fit;   // n: F at the rows after ntree trees
  std::vector<double> dev;   // ntree: mean loss of the rows of positive weight
  std::vector<double> cv;    // ntree: mean loss of each fold's rows under the
                             // trees grown without them (nf > 0)
  std::vector<double> infl;  // p: the summed gains of the splits on a column
  BstMdl m;                  // dist 6: K x ntree trees, class by class
  std::vector<double> f0k;   // dist 6: the K starting values; fit is then n x K
};
// nf > 0: the cross-validated path only (o.cv); nf 0: the fit on all rows
int sgbst(const BstIn &in, BstOut &o);
// F at n rows of x from the first ntree trees of a stored ensemble.
void bstrun(const double *x, int n, const int *ncat, double f0, int ntree,
            const int *off, const int *var, const double *cut, const int *cat,
            const int *cs, const int *lft, const int *rgt, const double *val,
            double *f);

// svmfit(): C-classification with the radial kernel, y in {-1, 1}, a bound
// c[i] for each row; eps the tolerance of the maximal violating pair.
struct SvmIn {
  const double *x;
  int n, p;
  const int *y;
  const double *c;
  double gamma, eps;
  int maxit;
  // the kernel: 0 radial, 1 linear u'v, 2 polynomial (gamma u'v + coef0)^degree,
  // 3 sigmoid tanh(gamma u'v + coef0)
  int kern = 0;
  double coef0 = 0.0;
  int degree = 3;
};
struct SvmOut {
  double rho = 0.0, obj = 0.0;
  int iter = 0, conv = 0;
  std::vector<int> sv;        // the rows with alpha > 0
  std::vector<double> coef;   // y_i alpha_i at them
  std::vector<double> dec;    // n: the decision values of the rows
};
int svmfit(const SvmIn &in, SvmOut &o);
// sum_q coef_q K(x_sv[q], z_k) - rho at the nz rows of z
void svmrun(const double *x, int n, int p, const int *sv, int ns, const double *coef, double rho, double gamma,
            const double *z, int nz, double *dec);
// svmrun() for any kernel of SvmIn (kern, gamma, coef0, degree)
void svmrunk(const double *x, int n, int p, const int *sv, int ns, const double *coef, double rho, int kern,
             double gamma, double coef0, int degree, const double *z, int nz, double *dec);

// mlpfit(): one hidden layer of h logistic units; ent 1: logistic output
// and entropy, 0: linear output and squares; w0 the starting weights
// (h (p + 2) + 1 of them, in the order of 'nnet'); fin 0: the weights
// where BFGS stops (those of 'nnet'), 1: Newton steps after it.
struct MlpIn {
  const double *x;
  int n, p, h, ent;
  const double *y, *w, *w0;
  double decay;
  int maxit;
  double abstol, reltol;
  int fin;
};
// fin: the finish of the weights returned (1 Newton, 0 BFGS); note, when
// the Newton finish was asked and not applied, why (a static text)
struct MlpOut {
  std::vector<double> wts, fit;
  double value = 0.0;
  int iter = 0, conv = 0, fin = 0;
  const char *note = nullptr;
};
int mlpfit(const MlpIn &in, MlpOut &o);
// The BFGS of R's optim() (vmmin), used by mlpfit() and dnnfit(): fg(b, g, ctx)
// returns the objective at b and, when g is not null, writes its gradient;
// b (n0 values) is overwritten with the minimum, fv its value, it the
// gradients evaluated (0 when maxit is 0); work, one evaluation's work for
// kutil::stop. CLAB_OK, CLAB_EDOM (not finite at the start) or CLAB_EINTR.
using Fg = double (*)(const double *b, double *g, void *ctx);
int vmmin(int n0, double *b, Fg fg, void *ctx, int maxit, double abstol, double reltol, double work, double &fv,
          int &it);
void mlprun(int p, int h, int ent, const double *w, const double *z, int nz, double *f);

// bartfx(): Bayesian additive regression trees; bin 1: y is 0/1 (probit).
struct BartIn {
  const double *x;
  int n, p;
  const double *y, *w;
  int bin, ntree, ndpost, nskip, numcut;
  double base, power, k, nu, q, sigest;
  unsigned int seed;
  const double *xt;
  int nt;
  // the probabilities of a change and of a swap proposal (Chipman, George
  // and McCulloch 1998); birth or death otherwise. 0, 0: birth and death only
  double pchg = 0.0, pswp = 0.0;
};
struct BartOut {
  std::vector<double> ftr, fte, sig;  // draws: ndpost x n, ndpost x nt (row by row), ndpost
  std::vector<double> vcnt;           // ndpost x p (row by row): the splits on each column in a kept draw
  double off = 0.0;
  long acc = 0;
};
int bartfx(const BartIn &in, BartOut &o);

}  // namespace lrx

#endif
