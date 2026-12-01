#' Exact inference in a small discrete Bayesian network
#'
#' Gives the marginal distribution of every node of a discrete Bayesian
#' network, before or after evidence on some nodes, and the probability of
#' that evidence, by exact enumeration of the joint distribution: the
#' computation that software such as HUGIN or gRain performs, for networks
#' small enough to tabulate (Dawid and Mortera 2020, sec. 8.3).
#'
#' Errors: tables that are not probabilities or do not sum to 1 over the
#' node's states (to within 1e-9) for each parent configuration; a parent
#' that is not a node; parent states that differ from the parent's own; a
#' directed cycle; evidence naming an unknown node or state; evidence of
#' probability 0; a joint table above 1e6 cells.
#'
#' @section Setting and notation:
#' Discrete variables \eqn{X_1, \dots, X_V}{X_1, ..., X_V} (the nodes) on a
#' directed acyclic graph; \eqn{\mathrm{pa}(v)}{pa(v)} are the parents of
#' \eqn{v}{v}. Each node carries a conditional probability table
#' \eqn{P(X_v = x \mid X_{\mathrm{pa}(v)} = z)}{P(X_v = x | X_pa(v) = z)},
#' a table of prior probabilities for a node without parents. The joint
#' distribution is the product (the factorisation that defines the network)
#' \deqn{P(x_1, \dots, x_V) = \prod_{v=1}^{V} P(x_v \mid
#' x_{\mathrm{pa}(v)}).}{P(x_1, ..., x_V) = prod over v of P(x_v | x_pa(v)).}
#' Evidence \eqn{E}{E} fixes some nodes at observed states ("hard"
#' evidence).
#'
#' @section Computation:
#' \deqn{P(E) = \sum_{x \in E} P(x), \quad P(X_v = s \mid E) =
#' \frac{\sum_{x \in E, x_v = s} P(x)}{P(E)},}{P(E) = sum over x consistent
#' with E of P(x), P(X_v = s | E) = (sum over x consistent with E with x_v
#' = s of P(x)) / P(E),}
#' summing over every configuration of the joint table: exact, with cost
#' proportional to the product of the numbers of states, so networks whose
#' joint table exceeds \eqn{10^6}{1e6} cells are refused (junction-tree
#' propagation, which handles large sparse networks, is not implemented).
#' A likelihood ratio for evidence \eqn{E}{E} between two states \eqn{a,
#' b}{a, b} of a node \eqn{h}{h} is \eqn{P(E \mid h = a) / P(E \mid h =
#' b)}{P(E | h = a) / P(E | h = b)}: run `bnet()` with \eqn{h}{h} fixed at
#' each state and divide the two `pev`, or, as Dawid and Mortera do, put a
#' uniform prior on \eqn{h}{h} and take the posterior odds.
#'
#' @section Algorithm:
#' The tables are checked (probabilities from 0 summing to 1 within
#' \eqn{10^{-9}}{1e-9} over the node's states for each parent
#' configuration; parents' states matched by name; no directed cycle).
#' Every configuration of the \eqn{\prod_v K_v}{prod_v K_v} cells
#' (\eqn{K_v}{K_v} the states of node \eqn{v}{v}) is listed, its
#' probability formed as the product of one entry of each table, the
#' configurations inconsistent with the evidence set aside, and the sums
#' above taken. Cost \eqn{O(V \prod_v K_v)}{O(V prod_v K_v)} in time and
#' memory; no approximation.
#'
#' @section Assumptions:
#' The graph and its tables are the model: each node independent of its
#' non-descendants given its parents. The answers are exact for that
#' model; whether the tables (the witness's accuracy, the frequency of a
#' trait) are right for the case is outside the computation. Evidence of
#' probability 0 under the model is refused rather than conditioned on.
#'
#' @section Worked example:
#' Hit-and-run cab (Tables 8.1-8.6): prior P(cab blue) 0.38, witness right
#' 80 percent for white and 70 percent for blue cabs: P(witness says blue)
#' = 0.39 and P(blue | says blue) = 0.6821; with the paint flake (right 90
#' percent) also blue, 0.9508; with the fleet node, P(WHITE fleet | both)
#' = 0.645; with a uniform prior on the cab colour, P(says blue) = 0.45 and
#' P(blue | says blue) = 0.78 (the likelihood ratio 0.7 / 0.2 = 3.5).
#'
#' @section What is not done:
#' Soft (likelihood) evidence, continuous nodes, object-oriented networks,
#' learning tables from data, and decision or utility nodes are not provided.
#'
#' @param cpt A named list, one element per node, named by the node. A node
#'   without parents: a numeric vector of its state probabilities named by
#'   its states. A node with parents: a numeric array (or matrix) whose
#'   first dimension is the node's states and whose further dimensions are
#'   its parents', with named `dimnames`: the names of the dimensions are
#'   the node then its parents, the names within each dimension the states.
#'   A parent's states must be those of its own table (any order).
#' @param ev `NULL` (no evidence), or evidence: a named list or named
#'   character vector from node to observed state.
#' @return A list of class `bnet` (plot method: the marginals as bars,
#'   [plot.bnet()]):
#'   \item{marg}{A named list, one named numeric vector per node: its
#'     distribution given the evidence (the prior marginal without evidence).}
#'   \item{pev}{\eqn{P(E)}{P(E)}, the probability of the evidence (1
#'     without evidence).}
#' @references
#'   Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
#'   science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, 165-197. Chapman and
#'   Hall/CRC, Boca Raton. Section 8.3. \doi{10.1201/9780367527709-8}
#'
#'   Lauritzen, S. L. and Spiegelhalter, D. J. (1988). Local computations
#'   with probabilities on graphical structures and their application to
#'   expert systems. *Journal of the Royal Statistical Society, Series B*,
#'   50(2), 157-194. \doi{10.1111/j.2517-6161.1988.tb01721.x}
#' @seealso [lrpost()], [pedlr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' st <- c("white", "blue")
#' cab <- c(white = 0.62, blue = 0.38)
#' wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
#'              list(witness = st, cab = st))
#' bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))
#' @export
bnet <- function(cpt, ev = NULL) {
  fn <- "bnet"
  g <- .bnck(cpt, fn)
  nd <- names(g$st)
  ns <- lengths(g$st)
  if (prod(ns) > 1e6) {
    .ckstop(fn, "the joint table has %s cells: at most 1e6 can be enumerated",
            format(prod(ns)))
  }
  ix <- arrayInd(seq_len(prod(ns)), ns)
  colnames(ix) <- nd
  p <- rep(1, nrow(ix))
  for (v in nd) {
    a <- g$tab[[v]]
    p <- p * a[ix[, names(dimnames(a)), drop = FALSE]]
  }
  keep <- rep(TRUE, length(p))
  if (!is.null(ev)) {
    if (is.list(ev)) ev <- unlist(ev)
    if (!is.character(ev) || is.null(names(ev))) {
      .ckstop(fn, "`ev` must be a named list or vector from node to state")
    }
    for (v in names(ev)) {
      if (!v %in% nd) .ckstop(fn, "`ev` names no node: %s", v)
      s <- match(ev[[v]], g$st[[v]])
      if (is.na(s)) .ckstop(fn, "`ev`: %s has no state %s", v, ev[[v]])
      keep <- keep & ix[, v] == s
    }
  }
  # without evidence P(E) is 1 by definition; the sum of the joint table
  # gives 1 only up to rounding (to the last bit where sum() accumulates in
  # long double, not where long double is double, as on arm64)
  pe <- if (is.null(ev)) 1 else sum(p[keep])
  if (pe <= 0) .ckstop(fn, "the evidence has probability 0")
  mg <- lapply(nd, function(v) {
    m <- vapply(seq_along(g$st[[v]]),
                function(s) sum(p[keep & ix[, v] == s]), 0) / pe
    stats::setNames(m, g$st[[v]])
  })
  structure(list(marg = stats::setNames(mg, nd), pev = pe), class = "bnet")
}

#' The checked network of bnet(): the states of each node and each table as
#' an array over the node and its parents, parent states in the parent's order.
#' @noRd
.bnck <- function(cpt, fn) {
  if (!is.list(cpt) || !length(cpt) || is.null(names(cpt)) ||
        anyDuplicated(names(cpt)) || !all(nzchar(names(cpt)))) {
    .ckstop(fn, "`cpt` must be a list of tables named by node, each once")
  }
  nd <- names(cpt)
  st <- list()
  tab <- list()
  for (v in nd) {
    a <- cpt[[v]]
    if (!is.numeric(a) || anyNA(a) || any(a < 0 | a > 1)) {
      .ckstop(fn, "the table of %s must hold probabilities", v)
    }
    if (is.null(dim(a)) || length(dim(a)) == 1L) {
      if (is.null(names(a))) {
        .ckstop(fn, "the table of %s must name its states", v)
      }
      a <- array(as.numeric(a), length(a), stats::setNames(list(names(a)), v))
    }
    dn <- dimnames(a)
    if (is.null(dn) || is.null(names(dn)) || any(vapply(dn, is.null, NA)) ||
          names(dn)[1L] != v) {
      .ckstop(fn, paste("the table of %s must have named dimnames, the",
                        "first dimension named %s"), v, v)
    }
    st[[v]] <- dn[[1L]]
    tab[[v]] <- a
  }
  for (v in nd) {
    tab[[v]] <- .bnord(tab[[v]], st, v, fn)
    s <- colSums(matrix(tab[[v]], nrow = dim(tab[[v]])[1L]))
    if (any(abs(s - 1) > 1e-9)) {
      .ckstop(fn, "the table of %s must sum to 1 over its states", v)
    }
  }
  .bncyc(lapply(tab, function(a) names(dimnames(a))[-1L]), fn)
  list(st = st, tab = tab)
}

#' A table with its parent dimensions in each parent's own state order.
#' @noRd
.bnord <- function(a, st, v, fn) {
  dn <- dimnames(a)
  for (k in seq_along(dn)[-1L]) {
    u <- names(dn)[k]
    if (!u %in% names(st)) .ckstop(fn, "%s has a parent that is no node: %s",
                                    v, u)
    if (!setequal(dn[[k]], st[[u]]) || length(dn[[k]]) != length(st[[u]])) {
      .ckstop(fn, "the states of %s in the table of %s differ from its own",
              u, v)
    }
  }
  idx <- lapply(seq_along(dn), function(k) {
    if (k == 1L) seq_along(dn[[1L]]) else match(st[[names(dn)[k]]], dn[[k]])
  })
  do.call(`[`, c(list(a), idx, list(drop = FALSE)))
}

#' Refuses a directed cycle (repeatedly removing nodes without parents).
#' @noRd
.bncyc <- function(pa, fn) {
  left <- names(pa)
  while (length(left)) {
    free <- left[vapply(left, function(v) !any(pa[[v]] %in% left), NA)]
    if (!length(free)) {
      .ckstop(fn, "the network has a directed cycle among %s",
              toString(left))
    }
    left <- setdiff(left, free)
  }
  invisible(NULL)
}
