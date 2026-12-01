// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// bnet() (R/bnet.R) for clab_jrun(): the posterior marginals of a discrete
// Bayesian network by enumeration of the joint table, with the checks of
// R in its words. JSON carries no dimension names, so a table with
// parents is an object {"dim": {node: states, parent: states, ...}, "p":
// its probabilities in R's order (the first dimension fastest)}; a table
// without parents may also be a named vector {state: probability}.

namespace bn {

struct Tab {
  std::vector<std::string> dn;               // its dimensions: the node, then its parents
  std::vector<std::vector<std::string>> st;  // the states along each
  std::vector<double> p;
};

inline bool probs(const Val &o, std::vector<double> &p) {
  p.clear();
  for (const Val &e : o.a) {
    if (e.t != Val::NUM) return false;
    p.push_back(e.n);
  }
  return true;
}

inline bool tab1(Ctx &c, const std::string &v, const Val &o, Tab &t) {
  const char *vn = v.c_str();
  const Val *dim = nullptr, *pv = nullptr;
  if (o.t == Val::OBJ) {
    for (std::size_t i = 0; i < o.k.size(); ++i) {
      if (o.k[i] == "dim") dim = &o.a[i];
      if (o.k[i] == "p") pv = &o.a[i];
    }
  }
  const bool arr = dim != nullptr && pv != nullptr && o.k.size() == 2;
  std::vector<double> p;
  if (arr) {
    Val pa = pv->t == Val::ARR ? *pv : varr();
    if (pv->t == Val::NUM) pa.a.push_back(*pv);
    if (!probs(pa, p)) return ckstop(c, "the table of %s must hold probabilities", vn);
  } else if (o.t == Val::OBJ || o.t == Val::ARR || o.t == Val::NUM) {
    Val pa = o.t == Val::NUM ? varr() : o;
    if (o.t == Val::NUM) pa.a.push_back(o);
    if (!probs(pa, p)) return ckstop(c, "the table of %s must hold probabilities", vn);
  } else {
    return ckstop(c, "the table of %s must hold probabilities", vn);
  }
  for (double x : p) {
    if (!(x >= 0 && x <= 1)) return ckstop(c, "the table of %s must hold probabilities", vn);
  }
  t.p = p;
  if (!arr) {
    if (o.t != Val::OBJ) return ckstop(c, "the table of %s must name its states", vn);
    t.dn = {v};
    t.st = {o.k};
    return true;
  }
  bool ok = dim->t == Val::OBJ && !dim->a.empty();
  std::size_t cells = 1;
  for (std::size_t k = 0; ok && k < dim->a.size(); ++k) {
    std::vector<std::string> s;
    ok = labs(dim->a[k], s) && !s.empty() && !dim->k[k].empty();
    t.dn.push_back(dim->k[k]);
    t.st.push_back(s);
    cells *= s.size();
  }
  ok = ok && t.dn[0] == v && cells == p.size();
  if (!ok) {
    return ckstop(c, "the table of %s must have named dimnames, the first dimension named %s", vn, vn);
  }
  return true;
}

// .bnord(): the parents' states in the order of their own tables.
inline bool reord(Ctx &c, const std::string &v, Tab &t, const std::vector<std::string> &nd,
                  const std::vector<std::vector<std::string>> &st) {
  std::vector<std::vector<std::size_t>> idx(t.dn.size());
  for (std::size_t s = 0; s < t.st[0].size(); ++s) idx[0].push_back(s);
  for (std::size_t k = 1; k < t.dn.size(); ++k) {
    const auto it = std::find(nd.begin(), nd.end(), t.dn[k]);
    if (it == nd.end()) {
      return ckstop(c, "%s has a parent that is no node: %s", v.c_str(), t.dn[k].c_str());
    }
    const auto &own = st[sat<std::size_t>(it - nd.begin())];
    std::vector<std::string> a = t.st[k], b = own;
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    a.erase(std::unique(a.begin(), a.end()), a.end());
    b.erase(std::unique(b.begin(), b.end()), b.end());
    if (a != b || t.st[k].size() != own.size()) {
      return ckstop(c, "the states of %s in the table of %s differ from its own", t.dn[k].c_str(), v.c_str());
    }
    for (const std::string &s : own) {
      idx[k].push_back(sat<std::size_t>(std::find(t.st[k].begin(), t.st[k].end(), s) - t.st[k].begin()));
    }
  }
  const std::size_t nd2 = t.dn.size();
  std::vector<std::size_t> dims(nd2), at(nd2, 0);
  std::size_t cells = 1;
  for (std::size_t k = 0; k < nd2; ++k) {
    dims[k] = idx[k].size();
    cells *= dims[k];
  }
  std::vector<double> q(cells);
  for (std::size_t i = 0; i < cells; ++i) {
    std::size_t src = 0, mul = 1;
    for (std::size_t k = 0; k < nd2; ++k) {
      src += idx[k][at[k]] * mul;
      mul *= t.st[k].size();
    }
    q[i] = t.p[src];
    for (std::size_t k = 0; k < nd2 && ++at[k] == dims[k]; ++k) at[k] = 0;
  }
  t.p = q;
  for (std::size_t k = 1; k < nd2; ++k) {
    t.st[k] = st[sat<std::size_t>(std::find(nd.begin(), nd.end(), t.dn[k]) - nd.begin())];
  }
  const std::size_t m = dims[0];
  for (std::size_t j = 0; j < cells / m; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < m; ++i) s += t.p[j * m + i];
    if (std::fabs(s - 1) > 1e-9) return ckstop(c, "the table of %s must sum to 1 over its states", v.c_str());
  }
  return true;
}

bool bnet(Ctx &c, Val &out) {
  const Val &cpt = c["cpt"];
  bool ok = cpt.t == Val::OBJ && !cpt.a.empty();
  for (std::size_t i = 0; ok && i < cpt.k.size(); ++i) {
    ok = !cpt.k[i].empty() && std::count(cpt.k.begin(), cpt.k.end(), cpt.k[i]) == 1;
  }
  if (!ok) return ckstop(c, "`cpt` must be a list of tables named by node, each once");
  const std::vector<std::string> nd = cpt.k;
  const std::size_t nn = nd.size();
  std::vector<Tab> tab(nn);
  std::vector<std::vector<std::string>> st(nn);
  for (std::size_t v = 0; v < nn; ++v) {
    CK(tab1(c, nd[v], cpt.a[v], tab[v]));
    st[v] = tab[v].st[0];
  }
  for (std::size_t v = 0; v < nn; ++v) CK(reord(c, nd[v], tab[v], nd, st));
  // .bncyc(): take away the nodes with no parent left until none is left
  std::vector<char> left(nn, 1);
  for (std::size_t cnt = nn; cnt > 0;) {
    std::vector<std::size_t> fr;
    for (std::size_t v = 0; v < nn; ++v) {
      if (!left[v]) continue;
      bool free = true;
      for (std::size_t k = 1; k < tab[v].dn.size(); ++k) {
        const std::size_t u = sat<std::size_t>(std::find(nd.begin(), nd.end(), tab[v].dn[k]) - nd.begin());
        free = free && !left[u];
      }
      if (free) fr.push_back(v);
    }
    if (fr.empty()) {
      std::string s;
      for (std::size_t v = 0; v < nn; ++v) {
        if (left[v]) s += (s.empty() ? "" : ", ") + nd[v];
      }
      return ckstop(c, "the network has a directed cycle among %s", s.c_str());
    }
    for (std::size_t v : fr) left[v] = 0;
    cnt -= fr.size();
  }
  double cells = 1;
  for (const auto &s : st) cells *= static_cast<double>(s.size());
  if (cells > 1e6) {
    return ckstop(c, "the joint table has %s cells: at most 1e6 can be enumerated", rfmt(cells).c_str());
  }
  const std::size_t nc = static_cast<std::size_t>(cells);
  // each node's parents by their place in nd
  std::vector<std::vector<std::size_t>> par(nn);
  for (std::size_t v = 0; v < nn; ++v) {
    for (const std::string &u : tab[v].dn) {
      par[v].push_back(sat<std::size_t>(std::find(nd.begin(), nd.end(), u) - nd.begin()));
    }
  }
  std::vector<int> ev(nn, -1);
  const Val &e = c["ev"];
  if (e.t != Val::NUL) {
    bool good = e.t == Val::OBJ;
    for (const Val &x : e.a) good = good && x.t == Val::STR;
    if (!good) return ckstop(c, "`ev` must be a named list or vector from node to state");
    for (std::size_t i = 0; i < e.k.size(); ++i) {
      const auto it = std::find(nd.begin(), nd.end(), e.k[i]);
      if (it == nd.end()) return ckstop(c, "`ev` names no node: %s", e.k[i].c_str());
      const std::size_t v = sat<std::size_t>(it - nd.begin());
      // ev[[v]]: the first value of that name
      std::size_t f = 0;
      while (e.k[f] != e.k[i]) ++f;
      const auto s = std::find(st[v].begin(), st[v].end(), e.a[f].s);
      if (s == st[v].end()) {
        return ckstop(c, "`ev`: %s has no state %s", e.k[i].c_str(), e.a[f].s.c_str());
      }
      const int si = sat<int>(s - st[v].begin());
      ev[v] = si;
    }
  }
  std::vector<std::size_t> at(nn, 0);
  std::vector<std::vector<double>> mg(nn);
  for (std::size_t v = 0; v < nn; ++v) mg[v].assign(st[v].size(), 0);
  double pe = 0;
  std::vector<double> pcell(nc);
  std::vector<char> keep(nc);
  std::vector<std::size_t> code(nc * nn);
  for (std::size_t i = 0; i < nc; ++i) {
    double p = 1;
    for (std::size_t v = 0; v < nn; ++v) {
      std::size_t off = 0, mul = 1;
      for (std::size_t k = 0; k < par[v].size(); ++k) {
        off += at[par[v][k]] * mul;
        mul *= st[par[v][k]].size();
      }
      p *= tab[v].p[off];
    }
    bool kp = true;
    for (std::size_t v = 0; v < nn; ++v) {
      kp = kp && (ev[v] == -1 || ev[v] == sat<int>(at[v]));
      code[i * nn + v] = at[v];
    }
    pcell[i] = p;
    keep[i] = kp;
    for (std::size_t v = 0; v < nn && ++at[v] == st[v].size(); ++v) at[v] = 0;
  }
  bool anyev = false;
  for (std::size_t v = 0; v < nn; ++v) anyev = anyev || ev[v] != -1;
  for (std::size_t i = 0; i < nc; ++i) {
    if (keep[i]) pe += pcell[i];
  }
  // without evidence P(E) is 1 by definition, as in R/bnet.R (the sum is 1
  // only up to rounding)
  if (!anyev) pe = 1;
  if (!(pe > 0)) return ckstop(c, "the evidence has probability 0");
  Val marg;
  marg.t = Val::OBJ;
  for (std::size_t v = 0; v < nn; ++v) {
    for (std::size_t i = 0; i < nc; ++i) {
      if (keep[i]) mg[v][code[i * nn + v]] += pcell[i];
    }
    Val m = varr();
    for (std::size_t s = 0; s < st[v].size(); ++s) put(m, st[v][s].c_str(), vnum(mg[v][s] / pe));
    marg.k.push_back(nd[v]);
    marg.a.push_back(m);
  }
  put(out, "marg", marg);
  put(out, "pev", vnum(pe));
  return true;
}

}  // namespace bn
