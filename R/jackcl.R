# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Closed Jackson network: a fixed population cycling through stages
#'
#' The stationary law of a closed network of M/M/c nodes holding a fixed
#' number of customers (units that fail and are repaired, cars that
#' patrol and return to the depot), by Buzen's convolution algorithm: the
#' distribution of the number at each node, throughputs, mean numbers
#' and times at each node.
#'
#' @section Setting and notation:
#' \eqn{k} nodes, \eqn{N} customers that never leave; node \eqn{i} has
#' \eqn{c_i} servers of rate \eqn{\mu_i}{mu_i}; a customer leaving node
#' \eqn{i} goes to \eqn{j} with probability \eqn{r_{ij}}, \eqn{\sum_j
#' r_{ij} = 1}{sum_j r_ij = 1}. A node whose servers are the units at
#' work (a node of operating machines) has \eqn{c_i} = the units wanted
#' at work and \eqn{\mu_i}{mu_i} = their failure rate.
#'
#' @section Estimator:
#' Visit ratios \eqn{v = vR}{v = v R}, \eqn{v_1 = 1};
#' \eqn{\rho_i = v_i/\mu_i}{rho_i = v_i / mu_i};
#' \eqn{f_i(n) = \rho_i^n / a_i(n)}{f_i(n) = rho_i^n / a_i(n)},
#' \eqn{a_i(n) = n!}{a_i(n) = n!} for \eqn{n < c_i},
#' \eqn{c_i^{n-c_i} c_i!}{c_i^(n - c_i) c_i!} otherwise; then
#' (Shortle et al. 2018, equations 5.17-5.20)
#' \deqn{p(n_1, \dots, n_k) = \frac{1}{G(N)} \prod_i f_i(n_i),\qquad
#'   G(N) = \sum_{n_1 + \dots + n_k = N} \prod_i f_i(n_i).}{p(n) = prod_i
#'   f_i(n_i) / G(N), G(N) = sum over n_1 + ... + n_k = N of prod_i
#'   f_i(n_i).}
#' The law of node \eqn{i} is \eqn{p_i(n) = f_i(n)\, G_{-i}(N - n) /
#' G(N)}{p_i(n) = f_i(n) G_(-i)(N - n) / G(N)} with \eqn{G_{-i}} the
#' constant of the network without node \eqn{i}; its throughput
#' \eqn{X_i = \mu_i \sum_n \min(n, c_i) p_i(n)}{X_i = mu_i sum_n min(n,
#' c_i) p_i(n)}, \eqn{L_i = \sum_n n p_i(n)}{L_i = sum_n n p_i(n)},
#' \eqn{W_i = L_i/X_i}{W_i = L_i / X_i}.
#'
#' @section Algorithm:
#' Buzen's recursion \eqn{g_m(n) = \sum_{j=0}^{n} f_m(j)\, g_{m-1}(n -
#' j)}{g_m(n) = sum_(j = 0..n) f_m(j) g_(m-1)(n - j)}, once over all
#' nodes and once leaving out each node in turn; the \eqn{\rho_i}{rho_i} are
#' scaled by their largest (which leaves every probability unchanged) and
#' the \eqn{f_i} computed in logarithms, so large \eqn{N} does not
#' overflow. \eqn{O(k^2 N^2)}.
#'
#' @section Assumptions:
#' Exponential service, routing independent of the past, every node
#' reachable from every other (\eqn{R} irreducible: refused otherwise).
#'
#' @section Relation to other software:
#' Reproduces Shortle et al. (2018) Example 5.4 (\eqn{G(2) = 2.3086}) and
#' the availabilities of Table 7.2 (Example 7.6).
#'
#' @param rt The routing matrix: square, entries from 0, rows summing to 1.
#' @param mu The service rate of one server at each node: numbers above 0.
#' @param c The servers of each node: whole numbers from 1 (default 1).
#' @param n The customers in the network: one whole number from 1.
#' @return A list of class `jackcl`: `tab`, a data frame with a row per
#'   node (`node`, `v`, `c`, `mu`, `x`, `l`, `w`, `util`); `marg`, a
#'   matrix of the law of each node (rows nodes, columns 0 to `n`);
#'   `n`; `rt`.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 5.3 (closed Jackson networks, Buzen's
#' algorithm, Example 5.4) and Section 7.6.1 (Example 7.6, Table 7.2).
#'
#' Buzen, J. P. (1973). Computational algorithms for closed queueing
#' networks with exponential servers. *Communications of the ACM* 16(9),
#' 527-531. \doi{10.1145/362342.362345}
#'
#' Gordon, W. J. and Newell, G. F. (1967). Closed queuing systems with
#' exponential servers. *Operations Research* 15(2), 254-265.
#' \doi{10.1287/opre.15.2.254}
#' @seealso [jacknw()] for the open network.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Example 5.4: two machines, local and specialist repair
#' rt <- rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0))
#' jackcl(rt, mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
#' @export
jackcl <- function(rt, mu, c = 1, n) {
  fn <- "jackcl"
  if (!is.matrix(rt) || nrow(rt) != ncol(rt) || nrow(rt) < 1L) {
    .ckstop(fn, "`rt` must be a square matrix")
  }
  k <- nrow(rt)
  rt <- matrix(.cknum(as.vector(rt), "rt", fn, scalar = FALSE, min = 0,
                      max = 1), k, k)
  if (any(abs(rowSums(rt) - 1) > 1e-9)) {
    .ckstop(fn, "the rows of `rt` must sum to 1 (a closed network)")
  }
  mu <- rep_len(.cknum(mu, "mu", fn, scalar = FALSE, positive = TRUE), k)
  c <- rep_len(.cknum(c, "c", fn, scalar = FALSE, min = 1, whole = TRUE),
               k)
  n <- .cknum(n, "n", fn, min = 1, whole = TRUE)
  a <- t(diag(k) - rt)
  a[1, ] <- c(1, rep(0, k - 1))
  if (rcond(a) < 1e-12) {
    .ckstop(fn, "`rt` must let every node reach every other")
  }
  v <- drop(solve(a, c(1, rep(0, k - 1))))
  if (any(v <= 1e-12)) {
    .ckstop(fn, "`rt` must let every node reach every other")
  }
  lr <- log(v / mu) - max(log(v / mu))
  j <- 0:n
  lf <- vapply(seq_len(k), function(i) {
    la <- ifelse(j < c[i], lfactorial(j),
                 (j - c[i]) * log(c[i]) + lfactorial(c[i]))
    j * lr[i] - la
  }, numeric(n + 1))
  f <- exp(lf - rep(apply(lf, 2, max), each = n + 1))
  cv <- function(g, h) {
    vapply(j, function(m) sum(g[1:(m + 1)] * h[(m + 1):1]), 0)
  }
  oth <- function(i) {
    g <- c(1, rep(0, n))
    for (m in setdiff(seq_len(k), i)) g <- cv(g, f[, m])
    g
  }
  marg <- t(vapply(seq_len(k), function(i) {
    p <- f[, i] * rev(oth(i))
    p / sum(p)
  }, numeric(n + 1)))
  dimnames(marg) <- list(seq_len(k), j)
  .jackcl2(rt, mu, c, n, k, v, j, marg)
}

#' @export
print.jackcl <- function(x, ...) {
  cat("jackcl: closed Jackson network of ", nrow(x$tab), " nodes and ",
      x$n, " customers\n", sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}

#' jackcl() from here on, split off to keep it short.
#' @noRd
.jackcl2 <- function(rt, mu, c, n, k, v, j, marg) {
  x <- mu * vapply(seq_len(k), function(i) sum(pmin(j, c[i]) * marg[i, ]),
                   0)
  l <- drop(marg %*% j)
  tab <- data.frame(node = seq_len(k), v = v, c = c, mu = mu, x = x, l = l,
                    w = l / x, util = x / (mu * c))
  structure(list(tab = tab, marg = marg, n = n, rt = rt), class = "jackcl")
}
