// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The checks and the arithmetic of pedlr() and gmixlr() as C++ shared by
// the R binding (src/bfrx.cpp) and clab_jrun() (cli/jfrx.inc): the
// arguments come in as columns of labels and numbers, the results go out
// as vectors, and a refusal is a message without the function's name,
// which each front end puts in front. Defined in ped.cpp and gmx.cpp.
#ifndef CLAB_FRX_H
#define CLAB_FRX_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace frx {

// A column as text (as.character()), with its missing values.
struct Lab {
  std::vector<std::string> s;
  std::vector<char> na;
};

// pedlr(): the pedigree (ped) and the alternative (alt, or every typed
// person unrelated when hasalt is false) as id, father and mother; the
// genotypes as id, locus and two alleles; the frequencies as locus,
// allele and frequency; the mutation model by name, its rates (maternal
// then paternal, or one for both) and the range of the stepwise model.
struct PedIn {
  Lab id, fid, mid;
  bool hasalt = false;
  Lab aid, afid, amid;
  Lab gid, gloc, ga1, ga2;
  Lab floc, fal;
  std::vector<double> fq;
  std::string mut;
  std::vector<double> rate;
  double range = 0.5;
};

// By locus: the base-10 log likelihoods under ped (l1) and alt (l2) and
// their ratio; log10lr, the base-10 log of the product of the ratios.
struct PedOut {
  std::vector<std::string> loc;
  std::vector<double> l1, l2, lr;
  double log10lr = 0.0;
};

// CLAB_OK, or an error code with err the message.
int pedlr(const PedIn &in, PedOut &out, std::string &err);

// gmixlr(): the peaks (locus, allele, height), the frequencies (locus,
// allele, frequency, and the fragment size when hassz), the reference
// profiles (id, locus, two alleles), the contributors named under each
// account, the number of contributors and the settings; par, when
// haspar, the parameters by name (mu, omega, beta, xi, m1, ...).
struct GmxIn {
  Lab ploc, pal;
  std::vector<double> ph;
  Lab floc, fal;
  std::vector<double> fq, fsz;
  bool hassz = false;
  Lab rid, rloc, ra1, ra2;
  std::vector<std::string> hp, hd;
  double nc = 0, at = 0, pc = 0, lambda = 0, theta = 0;
  bool stut = false, deg = false, haspar = false;
  std::vector<std::string> parnm;
  std::vector<double> par;
};

// Per account (0 hp, 1 hd): the log likelihood at its fitted (or given)
// parameters, mu, omega, beta and xi (NaN when not modelled), the
// convergence code of the fit (1 converged, 0 not, -1 given) and its
// steps, the contributors and their proportions. By locus: the base-10
// log likelihood ratio.
struct GmxOut {
  double loglik[2] = {0, 0}, mu[2] = {0, 0}, omega[2] = {0, 0}, beta[2] = {0, 0}, xi[2] = {0, 0};
  int conv[2] = {0, 0}, iter[2] = {0, 0};
  std::vector<std::string> who[2];
  std::vector<double> m[2];
  std::vector<std::string> loc;
  std::vector<double> llr;
  double log10lr = 0.0;
};

int gmixlr(const GmxIn &in, GmxOut &out, std::string &err);

// detcrv() (R/detcrv.R once, with .dethull() and .deteer()): at the
// thresholds thr (-Inf, then the distinct scores) the false-alarm and
// miss rates pf and pm, precision pr (NaN where nothing is called same
// source) and recall rc; the lower convex hull hx, hy of the (pf, pm)
// points, its turns taken on the counts behind the rates, and the equal
// error rate eer where the hull crosses pm = pf.
struct Det {
  std::vector<double> thr, pf, pm, pr, rc, hx, hy;
  double eer = NAN;
};

inline Det detc(const std::vector<double> &s, const std::vector<double> &d) {
  std::vector<double> u(s);
  u.insert(u.end(), d.begin(), d.end());
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> ss(s), sd(d);
  std::sort(ss.begin(), ss.end());
  std::sort(sd.begin(), sd.end());
  const double ns = static_cast<double>(s.size()), nd = static_cast<double>(d.size());
  const std::size_t m = u.size() + 1;
  Det r;
  std::vector<double> ca(m), cb(m);
  for (std::size_t k = 0; k < m; ++k) {
    const double t = k == 0 ? -HUGE_VAL : u[k - 1];
    const double a = k == 0 ? 0 : static_cast<double>(std::upper_bound(ss.begin(), ss.end(), t) - ss.begin());
    const double b = k == 0 ? 0 : static_cast<double>(std::upper_bound(sd.begin(), sd.end(), t) - sd.begin());
    ca[k] = a;
    cb[k] = nd - b;
    r.thr.push_back(t);
    r.pm.push_back(a / ns);
    r.pf.push_back(1 - b / nd);
    const double tp = ns * (1 - r.pm[k]), fp = nd * r.pf[k];
    r.pr.push_back(tp + fp > 0 ? tp / (tp + fp) : NAN);
    r.rc.push_back(1 - r.pm[k]);
  }
  // the monotone chain, points by pfa then pmiss; the counts behind the
  // rates are whole numbers, so a point on an edge is collinear exactly
  std::vector<std::size_t> o(m);
  for (std::size_t k = 0; k < m; ++k) o[k] = k;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) {
    return cb[i] < cb[j] || (cb[i] == cb[j] && ca[i] < ca[j]);
  });
  std::vector<std::size_t> hv;
  for (std::size_t i : o) {
    while (hv.size() >= 2) {
      const std::size_t q = hv[hv.size() - 1], w = hv[hv.size() - 2];
      if ((cb[q] - cb[w]) * (ca[i] - ca[w]) - (ca[q] - ca[w]) * (cb[i] - cb[w]) > 0) break;
      hv.pop_back();
    }
    hv.push_back(i);
  }
  // the chain ends with the vertical edge up from (1, 0) when the lowest
  // scores are same source: that end is not on the lower hull
  while (hv.size() >= 2 && cb[hv[hv.size() - 1]] == cb[hv[hv.size() - 2]]) hv.pop_back();
  for (std::size_t i : hv) {
    r.hx.push_back(r.pf[i]);
    r.hy.push_back(r.pm[i]);
  }
  // the hull always ends at (1, 0), so a crossing is found
  for (std::size_t k = 0; k < r.hx.size(); ++k) {
    const double dk = r.hy[k] - r.hx[k];
    if (dk <= 0) {
      if (k == 0 || dk == 0) {
        r.eer = r.hx[k];
      } else {
        const double dp = r.hy[k - 1] - r.hx[k - 1], l = dp / (dp - dk);
        r.eer = r.hx[k - 1] + l * (r.hx[k] - r.hx[k - 1]);
      }
      break;
    }
  }
  return r;
}

}  // namespace frx

#endif
