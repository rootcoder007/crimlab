// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The scaling, ideal-point and count-dynamics kernels (svt.cpp, svb.cpp,
// tsd.cpp) take their arguments and give their results as one small tree
// of named nodes, so that the R entry (bsvt.cpp) and clab_jrun()
// (cli/jsvt.inc) each convert once for all of them. The dense algebra
// (symmetric eigenproblem, singular values, Cholesky, LU, least squares)
// and the random numbers live in svla.cpp. Nothing here knows about R.
#ifndef CLAB_SVK_H
#define CLAB_SVK_H

#include <cstdint>
#include <string>
#include <vector>

#include "rpois.h"

namespace svk {

// One argument or one part of a result. NUM: doubles (NaN for a missing
// value) with dim empty for a vector, two or three extents (column-major)
// for a matrix or an array; INT and LGL: whole numbers and truth values
// held as doubles; STR: strings; LIST: the named (or unnamed) nodes l,
// with df a table of columns of one length (a data frame in R, and in
// JSON an object of arrays even for one row).
struct Node {
  enum K { NUL, NUM, INT, LGL, STR, LIST } k = NUL;
  std::vector<double> d;
  std::vector<int> dim;
  std::vector<std::string> s;
  std::vector<std::string> nm;
  std::vector<Node> l;
  bool df = false;
  const Node *at(const char *name) const;
  Node &add(const char *name, Node v);
};

Node num(double x);
Node ival(double x);
Node lgl(bool b);
Node str(const std::string &x);
Node vec(const std::vector<double> &x);
// Strings x.
Node strs(const std::vector<std::string> &x);
Node ivec(const std::vector<double> &x);
Node list();

// A dense column-major matrix.
struct Mat {
  int r = 0, c = 0;
  std::vector<double> v;
  Mat() = default;
  Mat(int nr, int nc, double x = 0.0) : r(nr), c(nc), v(static_cast<std::size_t>(nr) * nc, x) {}
  double &operator()(int i, int j) { return v[static_cast<std::size_t>(j) * r + i]; }
  double operator()(int i, int j) const { return v[static_cast<std::size_t>(j) * r + i]; }
};
Node mnode(const Mat &m);
Node anode(const std::vector<double> &x, int a, int b, int c);

Mat mul(const Mat &a, const Mat &b);
Mat tmul(const Mat &a, const Mat &b);  // t(a) %*% b
Mat mult(const Mat &a, const Mat &b);  // a %*% t(b)
Mat tr(const Mat &a);
Mat eye(int n);
// Symmetric eigenproblem by cyclic Jacobi: values decreasing, vectors in
// the columns, each with its largest component (the first of equals)
// positive: the sign of an eigenvector is arbitrary.
void eigsym(const Mat &a, std::vector<double> &val, Mat &vec);
// Thin singular value decomposition a = u diag(d) v' by one-sided Jacobi,
// d decreasing; the sign of each pair as eigsym() fixes it on v.
void svd(const Mat &a, Mat &u, std::vector<double> &d, Mat &v);
// Upper Cholesky factor (a = r'r); false unless a is positive definite.
bool chol(const Mat &a, Mat &r);
// a^-1 b by LU with partial pivoting; false when a is singular.
bool solve(const Mat &a, const Mat &b, Mat &x);
bool inv(const Mat &a, Mat &x);
// The least-squares solution of x b = y (Householder QR, full column
// rank); false when x is rank deficient.
bool lsq(const Mat &x, const std::vector<double> &y, std::vector<double> &b);
// The Moore-Penrose inverse with singular values above tol kept.
Mat pinv(const Mat &a, double tol);
double det(const Mat &a);

// The random numbers of R: the Mersenne twister seeded as set.seed()
// seeds it, uniforms as unif_rand(), normals by inversion as norm_rand(),
// exponentials as exp_rand(), gammas by Ahrens and Dieter (1974, 1982) as
// rgamma(), and indices as R_unif_index() with rejection sampling; so a
// kernel given a seed draws exactly what R draws after set.seed(seed).
struct rng {
  std::uint32_t mt[624];
  int mti = 624;
  double aa = 0, aaa = 0, s = 0, s2 = 0, dd = 0, q0 = 0, b = 0, si = 0, c = 0;
  explicit rng(int seed);
  // .clseed(): a seed up to 2^53 in magnitude; past 2147483647 the state
  // of the low 31 bits XORed with that of minus the high bits, one word on
  static rng big(double seed);
  double unif();
  double norm();
  double expo();
  double gamma(double a, double scale);
  double chisq(double df) { return gamma(df / 2.0, 2.0); }
  double index(double dn);
  // rpois(), rbinom(), rnbinom(size, mu = ), rnorm() and
  // sample.int(length(p), k, TRUE, p) (1-based, into out) as R draws them
  // (svdrw.cpp); the state R keeps in static variables is kept below.
  double pois(double mu);
  double binom(double n, double p);
  double nbinom(double size, double mu);
  double rnorm(double mu, double sd);
  void psamp(std::vector<double> p, int k, int *out);
  rpo::St ps;
  double bc = 0, bfm = 0, bnpq = 0, bp1 = 0, bp2 = 0, bp3 = 0, bp4 = 0, bqn = 0, bxl = 0, bxll = 0, bxlr = 0,
         bxm = 0, bxr = 0, bpsave = -1;
  int bnsave = -1, bm = 0;
};

// Distribution functions as R's: pnorm (with log), qnorm, dnorm, pgamma
// and qgamma (scale 1 / rate).
double pnorm(double x, bool lg = false);
double qnorm(double p);
double dnorm(double x, bool lg = false);
double pgamma(double x, double shape, double rate);
double qgamma(double p, double shape, double rate);
// The linear quantile regression of qntreg() (qrfor.cpp): the exact
// minimiser b of sum_i rho_tau(y_i - x_i'b) over the n x p X (column-major)
// by the simplex method of its help, from the basis h0 (rows from 0) or,
// empty, the first p independent rows; ok false when X is not of full
// column rank or the steps do not end. qrho(): sum_i rho_tau(r_i).
struct Qlp {
  std::vector<double> b, r;
  std::vector<std::size_t> h;
  int iter = 0;
  bool uniq = true, ok = false;
};
// w: case weights; X is then the design as it is and y the rows times
// their weights (the simplex runs on diag(w) X, standardised before it is
// weighted).
Qlp qlp(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &y, double tau,
        const std::vector<std::size_t> &h0, const std::vector<double> *w = nullptr);
double qrho(const std::vector<double> &r, double tau);
// stats::quantile(type = 7) and the sample standard deviation.
double quant(std::vector<double> x, double p);
double sdv(const double *x, int n, int step = 1);
// rtpct(): R's qbinom() and quantile(type = 1 or 7) of sorted v; the
// percentile p of sorted v with its distribution-free interval at 1 - a
// (lo, hi NaN out of range, order statistics l and u, coverage); and the
// count k of v within tgt with its exact limits.
double rqbinom(double p, double n, double pr);
double rquant(const std::vector<double> &v, double p, int type);
struct Rtq {
  double q = 0, lo = 0, hi = 0, l = 0, u = 0, cover = 0;
};
Rtq rtq(const std::vector<double> &v, double p, int type, double a);
void rtshr(const std::vector<double> &v, double tgt, double a, double &k, double &lo, double &hi);
// runtst(): the exact distribution r, p of the runs (type 0: of n1 and
// n2 symbols, n = n1 + n2; 1: up and down of n values) and, for the
// statistic stat, mu, sd, the normal z and pz and the exact p-value pv
// (alt 0 two-sided, 1 less, 2 greater).
struct Rns {
  std::vector<double> r, p;
  double mu = 0, sd = 0, z = 0, pz = 0, pv = 0;
};
Rns runst(int type, double n1, double n2, double n, double stat, int alt);
// rvwtim(), entcmp(), dmvar() (R/rvw.R), shared with cli/jrvw.inc. Rows
// i carry the group code[i] (0..ng - 2; group ng - 1 is "all"), lv is
// the level; the per-band columns run band within group.
// rvbnd(): the names of the bands the cuts ct part (.sdband()).
std::vector<std::string> rvbnd(const std::vector<double> &ct, bool top);
struct Rvw {
  std::vector<double> n, rev, sh, lo, hi;                       // cov
  std::vector<double> sn, sr, sp, spn, ss, sl, sh2, late, med;  // sum
};
Rvw rvwtm(const std::vector<double> &days, const std::vector<double> &first, double due,
          const std::vector<double> &ct, const std::vector<double> &code, std::size_t ng, double lv);
// entcmp(): dayshr is md / (100 dd), left to the caller (0 / 0 is NaN);
// hn the counts of hours in their five bands when hours is not empty,
// the ref columns when ref is not empty.
struct Ent {
  std::vector<double> n, sh;                                    // tab
  std::vector<double> sn, none, all, ss, sl, sh2, half, md, dd;  // sum
  std::vector<double> hn, rn, most, net;
};
Ent entcm(const std::vector<double> &miss, const std::vector<double> &days, const std::vector<double> &hours,
          const std::vector<double> &ref, const std::vector<double> &ct, const std::vector<double> &code,
          std::size_t ng, double lv);
// dmvar(): decision maker code[i] (0..m - 1), hit[i] the decision is
// `out`; tst the rows "all" and "n >= nmin" (m, stat, df, p, low).
struct Dmv {
  std::vector<double> n, k, rate, lo, hi, share;
  double tst[2][5];
  std::vector<double> ds, df, dp;
};
Dmv dmvr(const std::vector<double> &code, const std::vector<double> &hit, std::size_t m, double nmin, double lv);
// safbc(): the present values pv of the benefits b (with interest i over
// y years when hi), net present values, benefit-cost ratios, cost per
// unit of reduction (red empty: NaN), the ranks by net present value and
// the incremental ranks of the projects with a ratio above 1 (NaN: none).
struct Sfb {
  std::vector<double> pv, npv, bcr, ce, rn, ri;
};
Sfb sfbc(const std::vector<double> &b, const std::vector<double> &k, bool hi, double i, double y,
         const std::vector<double> &red);
// semilr(): the likelihood of one marker under one account: p the
// frequencies of the alleles seen and, last, of those not seen, cnt their
// counts in the reference profiles, m0 in the account's profiles, u the
// unknown contributors, dd the drop-out, pc the drop-in, th theta.
double semk(const std::vector<double> &p, const std::vector<double> &cnt, const std::vector<double> &m0, int u,
            double dd, double pc, double th);
// shmin(): the fewest shifts of len hours that cover the demand d with
// starts at the hours ok allows: bad the first hour with demand that no
// allowed start covers (-1: none, and then the rest), x the shifts at
// each start, cov the staff at each hour, tot the shifts, lb the bound.
struct Shm {
  long bad = -1;
  std::vector<double> x, cov;
  double lb = 0, tot = 0;
};
Shm shmn(const std::vector<double> &d, int len, const std::vector<char> &ok);

// sndcmp() (tsd.cpp): the classical decomposition as stats::decompose()
// gives it, the centred moving average tr (NaN where it does not reach)
// and the seasonal part se of y (NaN missing) with period p,
// multiplicative when mult; false when a season has no value with a
// trend. sdout(): the season of each value counted from start, the
// remainder, the adjusted series, the figure (the mean of se by season)
// and the strengths of trend and season (NaN when not defined).
bool sdcls(const std::vector<double> &y, long p, bool mult, std::vector<double> &tr, std::vector<double> &se);
struct Sdo {
  std::vector<double> sn, rem, adj, fig;
  double st = 0, ss = 0;
};
Sdo sdout(const std::vector<double> &y, const std::vector<double> &tr, const std::vector<double> &se, long p,
          long start, bool mult);

// snpkin() (svla.cpp): the kinship of each pair of the n rows of the doses
// g (n x L, column-major, NaN missing), Weir-Goudet or KING-robust (king),
// into k (n x n), and the SNPs each pair shares into ns; false when no SNP
// varies (Weir-Goudet).
bool snpk(const std::vector<double> &g, std::size_t n, std::size_t L, bool king, std::vector<double> &k,
          std::vector<double> &ns);

// srfac() (erlcyc.cpp): the shift-relief factor of each scheme from the
// lengths len, days off off, weekly hours aww (empty: Wilson and Weiss),
// cover, posts, wage (empty: none), overtime factor otx and short hours
// sh, all of one length; bad is the first scheme (from 1) with no
// available hours, else 0.
struct Srf {
  std::vector<double> need, av, srf, nper, nall, ot, st, fte;
  std::size_t bad = 0;
};
Srf srfk(double days, const std::vector<double> &len, const std::vector<double> &off, const std::vector<double> &aww,
         const std::vector<double> &cover, const std::vector<double> &posts, const std::vector<double> &wage,
         const std::vector<double> &otx, const std::vector<double> &sh);
// sslr() (svla.cpp): the normal log density ld of x with mean m and the
// p x p covariance v (column-major); false unless v is positive definite.
bool ssld(const std::vector<double> &x, const std::vector<double> &m, std::vector<double> v, double &ld);

// lftab() with q (tsd.cpp): from the conditional probabilities q of
// ending in the bands [lo, hi) (hi infinite for an open band), the
// survival s, the hazard h (NaN in an open band) and the median (infinite
// when the survival stays above one half or reaches it in an open band).
double lfq(const std::vector<double> &lo, const std::vector<double> &hi, const std::vector<double> &q,
           std::vector<double> &s, std::vector<double> &h);

// svypci() (svla.cpp): the interval of each proportion est with standard
// error se from n cases and df degrees of freedom (all of one length, NaN
// missing) by method m (0 beta, 1 Wilson, 2 logit, 3 Wald) at level, with
// the effective sample size ne (at most n when trunc); NaN where missing.
void svpci(int m, bool trunc, double level, const std::vector<double> &est, const std::vector<double> &se,
           const std::vector<double> &n, const std::vector<double> &df, std::vector<double> &lo,
           std::vector<double> &hi, std::vector<double> &ne);

// The kernel table: R name, arguments in R's order (space separated:
// "name" required, "name?" NULL by default, "name=v" with the default v,
// a number, TRUE, FALSE, numbers separated by commas, or a string) and
// the kernel. A kernel reads a (a LIST) and fills out, or
// writes the reason into err and returns false ("" for an interrupt).
using Kfn = bool (*)(const Node &a, Node &out, std::string &err);
struct Fn {
  const char *name, *args;
  Kfn f;
};
const Fn *find(const char *name);
extern const Fn table[];
extern const int ntable;
// Run the kernel name on a; false with err set on a refusal.
bool run(const char *name, const Node &a, Node &out, std::string &err);

// Argument readers: false with err set ("`nm` must be ...").
bool getm(const Node &a, const char *nm, Mat &m, std::string &err, bool na = false, bool opt = false);
// A matrix of votes: 1 (yea), 0 (nay) or NA, with at least one vote.
bool getvt(const Node &a, const char *nm, Mat &m, std::string &err);
bool getv(const Node &a, const char *nm, std::vector<double> &v, std::string &err, bool na = false,
          bool opt = false);
bool getd(const Node &a, const char *nm, double &x, std::string &err, double lo, double hi);
bool geti(const Node &a, const char *nm, int &x, std::string &err, int lo);
bool getb(const Node &a, const char *nm, bool &x, std::string &err);
// The choice `nm` among ch as R's .ckarg() takes it: left out, the
// first; else the one choice it is a unique prefix of (an exact match
// first); refused in R's words ("must be one of ..., not ...").
bool getch(const Node &a, const char *nm, const std::vector<std::string> &ch, std::string &v, std::string &err);
// The column names `nm` (p strings), or x1, ..., xp when not given.
bool getnms(const Node &a, const char *nm, int p, std::vector<std::string> &v, std::string &err);
bool has(const Node &a, const char *nm);
// A size checked before anything is made: false with err "<what> must be
// at most <lim>." when n, the cells it would make (or the iterations it
// counts in int), is past lim (kutil::maxcell, or INT_MAX).
bool cap(double n, double lim, const char *what, std::string &err);
std::string msg(const char *f, ...);

// The EM fit of the binary IRT model (svt.cpp), also the start of the
// Clinton-Jackman-Rivers sampler (svb.cpp): priors xp and bp (mean,
// variance), start NULL or a list (intercepts, slopes, ideal points), ab
// for the largest absolute change as the convergence measure.
struct Em {
  Mat x, b;
  std::vector<double> a;
  double ll = 0;
  int it = 0;
  bool conv = false;
};
bool emfit(const Mat &Y, int D, int mi, double tol, const double *xp, const double *bp, const Node *start, bool ab,
           Em &r, std::string &err);

// The kernels' families, defined in svt.cpp, svb.cpp and tsd.cpp.
#define SVK_DECL(n) bool k_##n(const Node &a, Node &out, std::string &err);
#define SVK_ALL(X)                                                                                      \
  X(votagr) X(amscal) X(bbscal) X(optcls) X(dblctr) X(cmdsf) X(smacf) X(nmdsf) X(mdsfit) X(unfstr)     \
  X(mlsmu) X(smunf) X(ipsrec) X(nomutl) X(nompr) X(nomll) X(procrs) X(irtlik) X(irtpst) X(ordocl)       \
  X(anchv) X(indscl) X(nrmvec) X(cutlns) X(dwnom) X(nombt) X(irtem) X(scboot) X(wrdfsh) X(bamscl)       \
  X(bmdsf) X(bunfld) X(cjrirt) X(anomin) X(ordirt) X(dynirt) X(arimfc) X(sarfc) X(catcor) X(ousim)      \
  X(fpdens) X(lvfit) X(spcorr) X(kdsurf2) X(lnnidx) X(grvty) X(clgt) X(grfsim) X(mgwreg) X(plncar)       \
  X(udscl) X(asymds) X(shpfit) X(losord) X(srf3d) X(smxsrf) X(smxcrv) X(shpsrf) X(smxcmp) X(smxsim) X(smxtnl) X(smxtun) X(smxtau) X(smxloc) X(smxlsm) X(smxgrv) X(losgeo) X(lossim) X(losjnt) X(shpnr) X(shpsim) X(mdsbt) X(gproc) X(corran) X(webip) X(vecunf) X(addcst)                            \
  X(ldafit) X(knnfit) X(nbfit) X(qrfor) X(gamfit)                                                        \
  X(rsfor) X(xgbst) X(dnnfit) X(svmkr) X(lrpk)                                                           \
  X(tvtspl) X(knnsm) X(splss) X(rspfit) X(tpsreg) X(krrfit) X(ssinf) X(adlas) X(svrfit) X(adbm1) X(adbvot) X(rfijv) X(marsfit) X(gastep) X(gasel) \
  X(erlcyc) X(erlinf) X(erlrel) X(erlisa)                                                                \
  X(rszi) X(rscm) X(rsnm) X(rsnl) X(rsmx) X(rsgp) X(rstf) X(rsgf) X(rseb) X(curepl) X(qdes) X(qdesv) \
  X(enfal) X(erlcost) X(erlmap) X(erlpri) X(erl1) X(erlq) X(erlsrch) X(erllag) X(erltv) X(erltr) X(esmlk) X(esmnk) \
  X(estpk) X(eshjk) X(eslnk) X(esolk) X(esaik) X(espmk) X(esnbl) X(esnbd) X(esnbn) X(esnbk) X(ebbsk) X(eb1sk) \
  X(ebjdk) X(etsrk) X(etsfk) X(evtpk) X(evrkk) X(ewfk) X(altzk) X(benmk) X(fblpk) X(fatnk) X(fatrk) X(fatdk) \
  X(fcack) X(fcrlk) X(fdrpk) X(flgck) X(fluqk) X(fmpck) X(frpxk) X(dbprk) X(frsek) X(lanml) X(lanvc) X(lanpg) \
  X(lanlm) X(landg) X(gbtrj) X(gmdec) X(gmsim) X(gmubm) X(gpdrl) X(hapmp) X(howtb) X(hwex) X(hwlp) X(hwfc) \
  X(hwst) X(itsreg) X(itlag) X(jacknw) X(jackcl) X(jdgk) X(ldsk) X(lqtk) X(lrcek) X(lrdk) X(bartsk) X(bartvk) \
  X(cartsk) X(rfvk) X(lpfk) X(lpauk) X(lpeek) X(lrwk) X(lvgrd) X(mrspr) X(pqmc1) X(pqmccv) X(mdsspp) X(mdplug) \
  X(w6erc) X(mgq) X(ncex) X(ncsim) X(ncpll) X(pxpop) X(pexcs) X(pkc) X(pkpeak) X(pkbelow) X(pvcnt) X(acnt) \
  X(smhd) X(shball) X(phex) X(pcohrow) X(calsh) X(crcper) X(crcpop) X(gbx) X(gbout) X(pqfit) X(pqpred) X(pqaipw) \
  X(pqsv) X(pqmn) X(pppik) X(ppdraw) X(prepri) X(ptintv) X(ptstaf) X(mnlp) X(mnlcov) X(mnlfit) X(dsrank) X(mnlhalf) X(mnlame) \
  X(mnlprb) X(mlvfit) X(mlvstp) X(rndtk) X(qntlp) X(qntbt) X(snnear) X(runst) X(rtpq) X(rvstat) X(rvipcw) X(rkrlx) \
  X(rkece) X(rkauc) X(rkslm) X(rkhinv) X(rkroc) X(rkeqth) X(rkfair) X(eqbase) X(cstcut) X(rkpct) X(cnftab) X(snap) \
  X(qmlfit) X(qntan) X(qsamp) X(pqrate) X(rciso) X(rcmap) X(rcours) X(rdplt) X(rddplt) X(rfwalk) X(rfprx) X(rfgini) \
  X(roemer) X(rotcov) X(rvwtm) X(entcm) X(dmvr) X(sfbc) X(scrl) X(semk) X(shfp) X(shmn) X(slwk) X(rszip) \
  X(rstfc) X(sdcls) X(sdout) X(snpk) X(spfeb) X(srfk) X(ssld) X(lfq) X(svpci) X(sgfit) X(sginv) X(sgvar) \
  X(svrat) X(srth) X(srvar) X(ssfit) X(ssu) X(ssrep) X(tbtr) X(trfg1) X(trlptk) X(trlqtk) X(trlsq) X(trlwht) \
  X(trljm) X(trlbng) X(trlchi) X(ttcpk) X(vdsk) X(vdor) X(vdpk) X(vdsn) X(vdlk)
SVK_ALL(SVK_DECL)
#undef SVK_DECL

// The queue of qsamp() (erlcyc.cpp): per customer the start u, departure
// d, server sv (from 1), wait wq and time in the system w; the sample path
// (pt, pn); the horizon h and the averages of the R function.
struct Qs {
  std::vector<double> u, d, sv, wq, w, pt, pn;
  double h = 0, mwq = 0, mw = 0, lq = 0, l = 0, lam = 0, util = 0, pwait = 0, wqmax = 0;
};
Qs qsmp(const std::vector<double> &at, const std::vector<double> &st, double c);

// smacf() with cons, p or nstart and smunf() with type, pen or xs (smx.cpp):
// the existing kernels pass to these when one of the options is used.
bool smxwant(const Node &a);
bool smacx(const Node &a, Node &out, std::string &err);
bool smuxwant(const Node &a);
bool smunfx(const Node &a, Node &out, std::string &err);

}  // namespace svk

#endif
