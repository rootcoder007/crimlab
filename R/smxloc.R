#' Local minima of SMACOF from random starts
#'
#' Runs SMACOF from `nstart` random starts and groups the solutions into
#' distinct local minima, as Groenen and Heiser (1996, section 6 and Case
#' 4) do: the number of local minima, how many starts end in each, and
#' the configuration of each (placed as their Figure 5). Computed in the
#' C++ core.
#'
#' @param D,w,ndim,p,maxit,seed As for [smxtnl()].
#' @param nstart The number of random starts (standard normal
#'   coordinates; the paper does not state the distribution). Default 100.
#' @param tol Two solutions are one local minimum when the congruence of
#'   their distances exceeds `1 - tol` (\eqn{10^{-7}}{1e-7} in the paper).
#'   Default 1e-7.
#' @param anchor `NULL` (the default: centred configurations), or up to
#'   three object numbers \eqn{a, b, c}{a, b,
#'   c} (two dimensions): \eqn{a}{a} is placed at the origin, \eqn{b}{b} on
#'   the positive first axis and \eqn{c}{c} on the positive side of the
#'   second (their Figure 5); otherwise the configurations are centred.
#' @details Every start is iterated by SMACOF (the updates of [smacf()],
#' the relaxed update when it is lower) until \eqn{s = \sigma/\eta_\delta^2}{s
#' = sigma / eta_delta^2} changes by less than \eqn{10^{-10}}{1e-10} or
#' `maxit` iterations. Two solutions \eqn{X_1, X_2}{X1, X2} are the same
#' minimum when Tucker's congruence of their distances (their eq. 28)
#' \deqn{\frac{\sum_{i<j} w_{ij} d_{ij}(X_1) d_{ij}(X_2)}{(\sum_{i<j}
#' w_{ij} d_{ij}^2(X_1))^{1/2} (\sum_{i<j} w_{ij}
#' d_{ij}^2(X_2))^{1/2}}}{sum w d(X1) d(X2) / ((sum w d(X1)^2)^(1/2) (sum
#' w d(X2)^2)^(1/2))}
#' exceeds `1 - tol`; a solution joins the first minimum (in order of
#' discovery) it matches. Minima are numbered by increasing stress; the
#' stress of a minimum is the lowest of its starts, its configuration the
#' first. With few starts the count is a lower bound and the best minimum
#' need not be global.
#' @return A list of class `smxloc`: `stress` and `class` (per start),
#'   `mstress`, `count`, `pct` (per minimum, by increasing stress), `conf`
#'   (the configurations stacked: rows \eqn{(k-1)n + 1, \dots, kn}{(k-1) n
#'   + 1, ..., k n} for minimum \eqn{k}{k}), `nmin` and `nbest` (starts in
#'   the lowest minimum).
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553} (eq. 28 cites Tucker 1951 for the
#' congruence coefficient).
#' @seealso [smxlsm()], [smxtnl()], [plot.smxloc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
#' D <- (D + t(D)) / 2
#' r <- smxloc(D, nstart = 20, anchor = 1:3)
#' r
#' @export
smxloc <- function(D, ndim = 2, p = 2, nstart = 100, maxit = 1000,
                   seed = 42, tol = 1e-7, anchor = NULL, w = NULL) {
  r <- .sv("smxloc", list(D = .asmat(D, "D"), w = w, ndim = ndim, p = p,
                          nstart = nstart, maxit = maxit, seed = seed,
                          tol = tol, anchor = anchor), "list")
  r$conf <- matrix(r$conf, ncol = ndim)
  if (!is.null(rownames(D))) r$lab <- rownames(D)
  class(r) <- "smxloc"
  r
}

#' @export
print.smxloc <- function(x, ...) {
  cat(x$nmin, "local minima of", length(x$stress), "starts\n")
  print(data.frame(stress = x$mstress, starts = x$count, pct = x$pct),
        digits = 8)
  invisible(x)
}

#' Plot the local minima of random starts
#'
#' From the numbers [smxloc()] computed in the core: `which = "hist"`, a
#' histogram of the stress of the distinct local minima (Groenen and
#' Heiser 1996, Figure 4); `"minima"`, the nine best configurations with
#' their stress and percentage of starts (Figure 5); `"config"`, the best
#' one with labels (Figure 6).
#'
#' @param x A [smxloc()] result (two dimensions for the configurations).
#' @param which `"hist"`, `"minima"` or `"config"` (default `"hist"`).
#' @param lab Object labels (default: the row names of `D`, else numbers).
#' @inheritParams adlas
#' @inheritParams plot.losgeo
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
#' r <- smxloc((D + t(D)) / 2, nstart = 20, anchor = 1:3)
#' plot(r, which = "hist")
#' plot(r, which = "minima")
#' @export
plot.smxloc <- function(x, which = c("hist", "minima", "config"),
                        lab = x$lab, ..., main = NULL) {
  .pck(x, "smxloc", c("mstress", "conf", "pct"))
  which <- .ckmarg("which", "plot")
  n <- nrow(x$conf) %/% x$nmin
  if (is.null(lab)) lab <- as.character(seq_len(n))
  if (which == "hist") {
    op <- .ppar()
    on.exit(graphics::par(op), add = TRUE)
    graphics::hist(x$mstress, breaks = 30, xlab = "stress",
                   ylab = "number of local minima", col = "grey80",
                   main = .pmain(main, "Local minima"))
    return(invisible(x))
  }
  if (ncol(x$conf) < 2) {
    stop("plot: the configurations need two dimensions.", call. = FALSE)
  }
  k <- if (which == "config") 1L else seq_len(min(9L, x$nmin))
  op <- .ppar(mfrow = if (length(k) > 1) c(3L, 3L) else c(1L, 1L))
  on.exit(graphics::par(op), add = TRUE)
  for (m in k) {
    y <- x$conf[(m - 1) * n + seq_len(n), 1:2, drop = FALSE]
    graphics::plot(y, type = "n", asp = 1, xlab = "", ylab = "",
                   main = .pmain(main, sprintf("stress = %.8f (%g%%)",
                                               x$mstress[m], x$pct[m])))
    graphics::points(y, pch = 16, cex = 0.6)
    graphics::text(y, labels = lab, pos = 3, cex = 0.8)
  }
  invisible(x)
}

#' Simulation of the number of local minima of SMACOF
#'
#' The experiment of Groenen and Heiser (1996, section 6, Tables 2 and 3):
#' for every dimensionality, number of objects and error level a gauge is
#' generated and SMACOF is run from `nstart` random starts; the table
#' reports the number of distinct local minima and, in parentheses, the
#' starts that ended in the lowest. Computed in the C++ core.
#'
#' @param n Numbers of objects (the paper: 5, 10, 20, 40; city-block 5,
#'   10). Default `c(5, 10, 20, 40)`.
#' @param ndim Dimensionalities (the paper: 1, 2, 3, 5, 10).
#'   Default `c(1, 2, 3, 5, 10)`.
#' @param err Error levels \eqn{a}{a} in percent (the paper: 0, 50, 100,
#'   250). Default `c(0, 50, 100, 250)`.
#' @param p 2 (Table 2) or 1 (Table 3), or any exponent from 1 to 2 (default 2).
#' @param nstart,maxit,seed,tol As for [smxloc()] (100 starts in the paper).
#' @details A gauge: coordinates uniform on \eqn{[0, 1)}{[0, 1)} (\eqn{n
#' \times}{n x} `ndim`), their Minkowski distances, each multiplied by
#' \eqn{e^{a\varepsilon/100}}{exp(a e / 100)} with \eqn{\varepsilon}{e}
#' standard normal per pair (log-normal error, Wagenaar and Padmos 1971,
#' as the paper uses). Minima are counted as in [smxloc()]. The cells are
#' run in the order `ndim`, `n`, `err` from one generator, so the
#' paper's random gauges are not reproduced: the design is theirs, the
#' numbers differ.
#' @return A list of class `smxlsm`: a data frame `cells` (`ndim`, `n`,
#'   `err`, `nmin`, `nbest`, `best` the lowest stress) and `p`.
#'   [print.smxlsm()] prints it in the layout of their Tables 2 and 3.
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#'
#' Wagenaar, W. A. and Padmos, P. (1971). Quantitative interpretation of
#' stress in Kruskal's multidimensional scaling technique. British Journal
#' of Mathematical and Statistical Psychology, 24(1), 101-110.
#' \doi{10.1111/j.2044-8317.1971.tb00452.x}
#' @seealso [smxloc()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- smxlsm(n = c(5, 6), ndim = 1:2, err = c(0, 50), nstart = 10)
#' s
#' @export
smxlsm <- function(n = c(5, 10, 20, 40), ndim = c(1, 2, 3, 5, 10),
                   err = c(0, 50, 100, 250), p = 2, nstart = 100,
                   maxit = 1000, seed = 42, tol = 1e-7) {
  r <- .sv("smxlsm", list(n = n, ndim = ndim, err = err, p = p,
                          nstart = nstart, maxit = maxit, seed = seed,
                          tol = tol), "list")
  out <- list(cells = as.data.frame(r$cells), p = r$p)
  class(out) <- "smxlsm"
  out
}

#' Print the local-minimum simulation in the paper's layout
#'
#' @param x A [smxlsm()] result.
#' @inheritParams adlas
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' print(smxlsm(n = 5, ndim = 1:2, err = c(0, 50), nstart = 5))
#' @export
print.smxlsm <- function(x, ...) {
  ce <- x$cells
  cl <- sprintf("%d (%d)", ce$nmin, ce$nbest)
  key <- paste(ce$ndim, ce$n)
  rk <- unique(ce[, c("ndim", "n")])
  m <- vapply(unique(ce$err), function(e) {
    cl[ce$err == e][match(paste(rk$ndim, rk$n), key[ce$err == e])]
  }, FUN.VALUE = character(nrow(rk)))
  m <- matrix(m, nrow = nrow(rk))
  colnames(m) <- paste0(unique(ce$err), "%")
  cat("Local minima (starts in the lowest), Minkowski p =", x$p, "\n")
  print(cbind(rk, m), row.names = FALSE)
  invisible(x)
}

#' Gravity-model dissimilarities from a table of counts
#'
#' Turns a square table of counts \eqn{n_{ij}}{n_ij} (for example
#' citations of journal \eqn{i}{i} by journal \eqn{j}{j}) into
#' dissimilarities and weights for metric scaling by the gravity model of
#' Groenen and Heiser (1996, eqs. 29-30, Case 4). Computed in the C++ core.
#'
#' @param N A square matrix of non-negative counts (rows cited, columns
#'   citing); the diagonal (self-citations) is ignored.
#' @details The model \eqn{d_{ij}^2(X) = m_i m_j / n_{ij}}{d_ij^2(X) = m_i
#' m_j / n_ij} (the force between two masses falls with the squared
#' distance) gives, on the symmetric part \eqn{s_{ij} = (n_{ij} +
#' n_{ji})/2}{s_ij = (n_ij + n_ji) / 2} without the diagonal, with
#' \eqn{m_i = \sum_{j \ne i} s_{ij}}{m_i = sum_{j != i} s_ij},
#' \deqn{\delta_{ij} = \Big(\frac{m_i m_j}{s_{ij}}\Big)^{1/2},\quad
#' w_{ij} = 1 \ (s_{ij} > 0),\quad w_{ij} = 0,\ \delta_{ij} =
#' \mathrm{NA} \ (s_{ij} = 0).}{delta_ij = (m_i m_j / s_ij)^(1/2), w_ij =
#' 1 if s_ij > 0; w_ij = 0 and delta_ij = NA if s_ij = 0.}
#' The paper symmetrises the table before applying the model but does not
#' print how; the mean of the two directions is used here. Its citation
#' table (Table 4, 28 journals, CWTS) is not shipped.
#' @return A list: `D` (dissimilarities, `NA` where \eqn{s_{ij} = 0}{s_ij
#'   = 0}), `w`, `S` (the symmetric part) and `m` (the masses), with the
#'   names of `N`.
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#' @seealso [smxloc()], [smxtnl()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' N <- matrix(rpois(36, 8), 6)
#' g <- smxgrv(N)
#' smxloc(g$D, w = g$w, nstart = 10, anchor = 1:3)
#' @export
smxgrv <- function(N) {
  N <- .asmat(N, "N")
  r <- .sv("smxgrv", list(N = N), "list")
  for (k in c("D", "w", "S")) dimnames(r[[k]]) <- dimnames(N)
  names(r$m) <- rownames(N)
  r
}
