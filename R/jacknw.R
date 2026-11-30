# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Open Jackson network of service stages
#'
#' Throughput and queue at each stage of an open network of M/M/c nodes
#' (for example intake, investigation and court), with probabilistic
#' routing between stages: the traffic equations, then each node as an
#' independent M/M/c queue (Jackson's theorem).
#'
#' @section Setting and notation:
#' \eqn{k} nodes; node \eqn{i} has \eqn{c_i} servers of rate \eqn{\mu_i}{mu_i}
#' and receives external Poisson arrivals at rate \eqn{\gamma_i}{gamma_i}; a
#' customer leaving node \eqn{i} goes to node \eqn{j} with probability
#' \eqn{r_{ij}} and leaves with \eqn{1 - \sum_j r_{ij}}{1 - sum_j r_ij}.
#'
#' @section Estimator:
#' The total arrival rates solve the traffic equations
#' \deqn{\lambda_j = \gamma_j + \sum_i \lambda_i r_{ij},\qquad
#'   \lambda = \gamma (I - R)^{-1}.}{lam_j = gam_j + sum_i lam_i r_ij,
#'   lam = gam (I - R)^-1.}
#' With \eqn{r_i = \lambda_i/\mu_i}{r_i = lam_i / mu_i} and
#' \eqn{\rho_i = r_i/c_i < 1}{rho_i = r_i / c_i < 1}, node \eqn{i} is an
#' M/M/\eqn{c_i} queue:
#' \eqn{L_{q,i} = C(c_i, r_i)\rho_i/(1-\rho_i)}{Lq_i = C(c_i, r_i) rho_i /
#' (1 - rho_i)}, \eqn{L_i = L_{q,i} + r_i}{L_i = Lq_i + r_i},
#' \eqn{W_i = L_i/\lambda_i}{W_i = L_i / lam_i}; the network holds
#' \eqn{L = \sum L_i}{L = sum L_i} and a customer spends
#' \eqn{W = L / \sum_i \gamma_i}{W = L / sum gam_i} in it (Little's law).
#'
#' @section Algorithm:
#' One linear solve of \eqn{(I - R)^\top \lambda = \gamma}{t(I - R) lam =
#' gam} (LU, `solve()`), then the Erlang C probability \eqn{C(c, r)} of
#' each node from the Erlang B recursion. \eqn{O(k^3 + \sum c_i)}{O(k^3 + sum
#' c_i)}.
#'
#' @section Assumptions:
#' Poisson external arrivals, exponential service, first-come
#' first-served, unlimited waiting room, routing independent of the past;
#' every customer eventually leaves (\eqn{I - R} invertible, refused
#' otherwise) and every node is stable (refused otherwise, naming the
#' node). Only means are returned; the nodes are independent in
#' stationarity, so the variance of the number present is the sum of the
#' node variances, which is not computed.
#'
#' @section Relation to other software:
#' Each node agrees with `bdq(lam_i, mu_i, c_i)`. Reproduces Shortle et
#' al. (2018) Example 5.2.
#'
#' @param gam The external arrival rate of each node: numbers from 0, not
#'   all 0.
#' @param rt The routing matrix: `length(gam)` square, entries from 0,
#'   rows summing to at most 1.
#' @param mu The service rate of one server at each node: numbers above 0.
#' @param c The servers of each node: whole numbers from 1 (default 1).
#' @return A list of class `jacknw`: `tab`, a data frame with a row per
#'   node (`node`, `gam`, `lam`, `c`, `mu`, `r`, `rho`, `pw`, `lq`, `l`,
#'   `wq`, `w`); `l` the mean number in the network; `w` the mean time a
#'   customer spends in it; `rt` the routing matrix.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 5.2 (open Jackson networks, equation
#' 5.10b, Example 5.2).
#'
#' Jackson, J. R. (1957). Networks of waiting lines. *Operations
#' Research* 5, 518-521. \doi{10.1287/opre.5.4.518}
#' @seealso [bdq()], [mgq()].
#' @examples
#' # Example 5.2: menu, claims and policy service of a call centre (per h)
#' rt <- rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0))
#' jacknw(gam = c(35, 0, 0), rt = rt, mu = c(120, 10, 3), c = c(1, 3, 7))
#' @export
jacknw <- function(gam, rt, mu, c = 1) {
  fn <- "jacknw"
  gam <- .cknum(gam, "gam", fn, scalar = FALSE, min = 0)
  k <- length(gam)
  if (sum(gam) <= 0) .ckstop(fn, "`gam` must not be all 0")
  if (!is.matrix(rt) || nrow(rt) != k || ncol(rt) != k) {
    .ckstop(fn, "`rt` must be a %d by %d matrix", k, k)
  }
  rt <- matrix(.cknum(as.vector(rt), "rt", fn, scalar = FALSE, min = 0,
                      max = 1), k, k)
  if (any(rowSums(rt) > 1 + 1e-12)) {
    .ckstop(fn, "the rows of `rt` must sum to at most 1")
  }
  mu <- rep_len(.cknum(mu, "mu", fn, scalar = FALSE, positive = TRUE), k)
  c <- rep_len(.cknum(c, "c", fn, scalar = FALSE, min = 1, whole = TRUE),
               k)
  a <- diag(k) - rt
  if (rcond(a) < 1e-12) {
    .ckstop(fn, "`I - rt` is singular: some customers never leave")
  }
  lam <- drop(solve(t(a), gam))
  r <- lam / mu
  rho <- r / c
  bad <- which(rho >= 1)
  if (length(bad)) {
    .ckstop(fn, "node %d is not stable: `lam / (c mu)` = %s", bad[1],
            format(rho[bad[1]], digits = 15))
  }
  pw <- vapply(seq_len(k), function(i) .w6erc(r[i], c[i]), 0)
  lq <- pw * rho / (1 - rho)
  l <- lq + r
  tab <- data.frame(node = seq_len(k), gam = gam, lam = lam, c = c,
                    mu = mu, r = r, rho = rho, pw = pw, lq = lq, l = l,
                    wq = lq / lam, w = l / lam)
  structure(list(tab = tab, l = sum(l), w = sum(l) / sum(gam), rt = rt),
            class = "jacknw")
}

#' @export
print.jacknw <- function(x, ...) {
  cat("jacknw: open Jackson network of ", nrow(x$tab), " nodes; L = ",
      format(x$l, digits = 4), ", W = ", format(x$w, digits = 4), "\n",
      sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}
