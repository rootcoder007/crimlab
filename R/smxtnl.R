#' Tunnelling method for the global minimum of Minkowski stress
#'
#' Minimises the raw stress of metric multidimensional scaling by the
#' tunnelling method of Groenen and Heiser (1996): a local search by
#' SMACOF alternates with a tunnelling step that looks for another
#' configuration with the same stress as the last local minimum, so that
#' the local minima found never increase. The tunnelling step minimises
#' their tunnelling function by their iterative majorization. Computed in
#' the C++ core.
#'
#' @param D An \eqn{n \times n}{n x n} symmetric matrix of dissimilarities
#'   \eqn{\delta_{ij}}{delta_ij}; `NA` for a missing one (weight 0).
#' @param ndim The dimensionality (their \eqn{p}{p}). Default 2.
#' @param p The Minkowski exponent (their \eqn{q}{q}), from 1 to 2 (default 2).
#' @param X `NULL` (the default) to start as `init` says, or a start
#'   configuration (\eqn{n}{n} rows; its columns fix the dimensionality).
#' @param init Without `X`: `"random"` (standard normal coordinates) or
#'   `"classical"` (classical scaling of `D`). Default `"random"`.
#' @param lambda The pole strength \eqn{\lambda}{lambda}, in (0, 1]; 1/3
#'   as the paper recommends (default `1/3`).
#' @param omega The pole width \eqn{\omega}{omega} on the normalised scale
#'   below; `NULL` (the default) for \eqn{n/4}{n/4}, as the paper
#'   recommends.
#' @param ntun The most tunnelling steps (a safeguard: the method stops at
#'   its first failed step). Default 100.
#' @param maxit The most iterations of each SMACOF local search (default 1000).
#' @param seed The seed of the random start and the perturbations (default 42).
#' @param relax The relaxed SMACOF update (De Leeuw and Heiser 1980) when
#'   it gives the lower stress (default `TRUE`).
#' @param tmax The most iterations of one tunnelling step (1000 in the
#'   paper, section 5). Default 1000.
#' @param npole The most poles of one tunnelling step (10: Groenen 1993,
#'   p. 79). Default 10.
#' @inheritParams smxcmp
#' @details
#' \strong{Notation.} Objects \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n};
#' \eqn{X}{X} an \eqn{n \times}{n x} `ndim` configuration;
#' \eqn{d_{ij}(X) = (\sum_s |x_{is} - x_{js}|^q)^{1/q}}{d_ij(X) = (sum_s
#' |x_is - x_js|^q)^(1/q)} with \eqn{q}{q} = `p`. The paper's \eqn{p}{p}
#' (dimensionality) is `ndim` here and its \eqn{q}{q} is `p`. The raw
#' stress \deqn{\sigma(X) = \sum_{i<j} w_{ij}(\delta_{ij} -
#' d_{ij}(X))^2}{sigma(X) = sum_{i<j} w_ij (delta_ij - d_ij(X))^2} (their
#' eq. 1) is reported as \eqn{\sigma(X)/\eta_\delta^2}{sigma(X) /
#' eta_delta^2}, \eqn{\eta_\delta^2 = \sum_{i<j} w_{ij}
#' \delta_{ij}^2}{eta_delta^2 = sum_{i<j} w_ij delta_ij^2} (`stress`; the
#' paper's STRESS), with Kruskal's stress-1 as [smxcmp()] (`stress1`).
#' Internally \eqn{\delta}{delta} and \eqn{X}{X} are multiplied by
#' \eqn{c = (\sum_{i<j} w_{ij}/\eta_\delta^2)^{1/2}}{c = (sum w /
#' eta_delta^2)^(1/2)} (`scale`), so that \eqn{\eta_\delta^2 = \sum_{i<j}
#' w_{ij}}{eta_delta^2 = sum w} (\eqn{n(n-1)/2}{n(n-1)/2} for unit weights,
#' the normalisation of Groenen 1993, p. 79); \eqn{\omega}{omega} and the
#' poles below are on this scale; the stress ratio is unchanged.
#'
#' \strong{Tunnelling function} (their eq. 12 with \eqn{r}{r} poles, Table
#' 1 item 8). With the local minimum \eqn{X^*_1 = X^*}{X*_1 = X*}, further
#' poles \eqn{X^*_2, \dots, X^*_r}{X*_2, ..., X*_r},
#' \eqn{s(X) = \sigma(X)/\eta_\delta^2}{s(X) = sigma(X) / eta_delta^2} and
#' \eqn{P_k(X) = \sum_{i<j} w_{ij}(d_{ij}(X^*_k) - d_{ij}(X))^2}{P_k(X) =
#' sum_{i<j} w_ij (d_ij(X*_k) - d_ij(X))^2},
#' \deqn{\tau(X) = |s(X) - s(X^*)|^\lambda \prod_{k=1}^r \Big(1 +
#' \frac{\omega}{P_k(X)}\Big)^{1/r}.}{tau(X) = |s(X) - s(X*)|^lambda
#' prod_k (1 + omega / P_k(X))^(1/r).}
#' Its zeros are the configurations with the stress of \eqn{X^*}{X*}; it
#' is infinite on the poles (also at rotations, reflections and
#' translations of them, as \eqn{P_k}{P_k} uses distances only) and tends
#' to \eqn{|s - s^*|^\lambda}{|s - s*|^lambda} for large configurations.
#' [smxtau()] evaluates it and the elements of their Table 1.
#'
#' \strong{Majorization} (their section 4). With \eqn{N(X) = |s(X) -
#' s^*|^\lambda}{N(X) = |s(X) - s*|^lambda}, \eqn{\tau}{tau} is the ratio
#' \eqn{M(X)/P(X)}{M(X) / P(X)}, and \eqn{\tau^{1/2}}{tau^(1/2)} is
#' decreased by decreasing \eqn{F(q, X) = M(X)^{1/2} - q P(X)^{1/2}}{F(q,
#' X) = M(X)^(1/2) - q P(X)^(1/2)} below 0 for \eqn{q =
#' \tau(Y)^{1/2}}{q = tau(Y)^(1/2)} (their eqs. 13-14, Dinkelbach's
#' fractional programming). For \eqn{s(X) > s^*}{s(X) > s*} it is
#' majorized at \eqn{Y}{Y} by a quadratic (their eqs. 15-25), and the
#' update (their eq. 27), for every dimension \eqn{s}{s}, is
#' \deqn{x_s = A_s(T, Y)^{-} B_s(U, Y)\, y_s,}{x_s = A_s(T, Y)^- B_s(U, Y)
#' y_s,} with the SMACOF matrices of their eq. 5 (weights
#' \eqn{w_{ij}t_{ij}}{w_ij t_ij} and dissimilarities
#' \eqn{u_{ij}/t_{ij}}{u_ij / t_ij}) and
#' \deqn{t_{ij} = \alpha + \sum_k \Big[\beta_k + \phi_k +
#' \tilde\phi_k \frac{d_{ij}(X^*_k)}{d_{ij}(Y)}\Big],\quad u_{ij} =
#' \alpha\delta_{ij} + \sum_k \big[(\beta_k + \phi_k) d_{ij}(X^*_k) +
#' \tilde\phi_k d_{ij}(Y)\big],}{t_ij = alpha + sum_k [beta_k + phi_k +
#' phi~_k d_ij(X*_k) / d_ij(Y)], u_ij = alpha delta_ij + sum_k [(beta_k +
#' phi_k) d_ij(X*_k) + phi~_k d_ij(Y)],}
#' \eqn{\alpha = \lambda / ((s(Y) - s^*)\eta_\delta^2)}{alpha = lambda /
#' ((s(Y) - s*) eta_delta^2)}, \eqn{\beta_k = 1/(r(\omega +
#' P_k(Y)))}{beta_k = 1 / (r (omega + P_k(Y)))}, \eqn{\phi_k = 2(1 -
#' 1/r)/P_k(Y)}{phi_k = 2 (1 - 1/r) / P_k(Y)}, \eqn{\tilde\phi_k = (2 -
#' 1/r)/P_k(Y)}{phi~_k = (2 - 1/r) / P_k(Y)}; \eqn{A^- = (A +
#' 11'/n)^{-1}}{A^- = (A + 11'/n)^-1} on centred right-hand sides. Two
#' printed slips were corrected by re-deriving eq. 24: the factor
#' \eqn{e}{e} has \eqn{\omega + P_k(Y)}{omega + P_k(Y)} (printed \eqn{1 +
#' P_k(Y)}{1 + P_k(Y)}) and \eqn{\tilde\phi_k}{phi~_k} has no sum over
#' \eqn{k}{k}. \eqn{d_{ij}(Y) = 0}{d_ij(Y) = 0} is replaced by
#' \eqn{10^{-8}}{1e-8} in \eqn{t_{ij}}{t_ij} (Heiser 1991, as the paper
#' says). For \eqn{q < 2}{q < 2}, a zero coordinate difference uses the
#' bound of [smacf()] (the difference raised to \eqn{\max(|y_{is} -
#' y_{js}|, \epsilon)}{max(|y_is - y_js|, eps)}).
#'
#' \strong{Algorithm.} (1) SMACOF ([smacf()] updates for \eqn{1 \le q \le
#' 2}{1 <= q <= 2}) from the start until \eqn{s}{s} changes by less than
#' \eqn{10^{-8}}{1e-8} or `maxit` iterations: \eqn{X^*}{X*}. (2) A
#' tunnelling step starts at \eqn{X^*}{X*} plus independent
#' \eqn{N(0, h^2)}{N(0, h^2)} noise, \eqn{h}{h} one tenth of the root mean
#' square coordinate of \eqn{X^*}{X*} (the paper adds "a small random
#' perturbation" of unstated size: this size is the package's choice), and
#' iterates the update. It succeeds as soon as \eqn{s(X) \le
#' s^*}{s(X) <= s*} (their step 3b). When \eqn{|F(q, X)| <
#' 10^{-7}}{|F(q, X)| < 1e-7} with \eqn{s(X) > s^*}{s(X) > s*} (a
#' stationary point of \eqn{\tau}{tau} that is not a zero) a pole is added
#' there and the step goes on from it plus a new perturbation (their
#' Table 1 item 8; the threshold is Groenen 1993, p. 79). It fails after
#' `tmax` iterations, when more than `npole` poles would be needed or when
#' the majorization system of an update is singular. (3)
#' After a success, SMACOF from the step's end gives the next
#' \eqn{X^*}{X*}, whose stress is not higher. (4) The method stops at the
#' first failed step (the last \eqn{X^*}{X*} is the candidate global
#' minimum), at zero stress or after `ntun` steps. Each update costs
#' \eqn{O(n^2 r\,}{O(n^2 r} `ndim`\eqn{)}{)} plus a linear system of order
#' \eqn{n}{n} per dimension. The acceleration of Groenen (1993, section
#' 3.2.5) is not part of the paper and is not used.
#'
#' \strong{Assumptions and limits.} Metric scaling, \eqn{1 \le q \le
#' 2}{1 <= q <= 2}, an irreducible weight matrix. The result is a local
#' minimum not above the first; it is not guaranteed to be global, and the
#' paper shows that success depends on \eqn{\omega}{omega} and the data
#' (their Cases 2-4). Nonmetric scaling is not done.
#'
#' \strong{Figures and tables.} `trace` reports the paper's case studies
#' (iterations of each tunnelling step, the stress where it ended and the
#' stress of the local minimum after it); `elements` is their Table 1 at
#' the start \eqn{Y_0}{Y0} of the first tunnelling step: \eqn{s - s^*}{s -
#' s*}, \eqn{|s - s^*|}{|s - s*|}, \eqn{|s - s^*|/P}{|s - s*| / P},
#' \eqn{P}{P}, \eqn{|s - s^*|^\lambda/P}{|s - s*|^lambda / P},
#' \eqn{|s - s^*|^\lambda(1 + 1/P)}{|s - s*|^lambda (1 + 1/P)},
#' \eqn{|s - s^*|^\lambda(1 + \omega/P)}{|s - s*|^lambda (1 + omega/P)}
#' and \eqn{\tau}{tau} (\eqn{P = P_1(Y_0)}{P = P_1(Y0)}); `slice` holds,
#' on the line \eqn{X(t) = X^* + t(X^o - X^*)}{X(t) = X* + t (Xo - X*)}
#' from the first local minimum to the end \eqn{X^o}{Xo} of the first
#' successful step (or to \eqn{Y_0}{Y0}), \eqn{t \in [-0.5, 2.5]}{t in
#' [-0.5, 2.5]}: \eqn{\log\tau}{log tau} (their Figure 2), \eqn{s}{s} and
#' the SMACOF majorizers \eqn{s(Y) + \mu(X, Y) - \mu(Y, Y)}{s(Y) + mu(X,
#' Y) - mu(Y, Y)} at \eqn{Y = X(t_0)}{Y = X(t0)}, \eqn{t_0 = 2}{t0 = 2},
#' and at \eqn{X(t_1)}{X(t1)}, \eqn{t_1}{t1} the minimum of the first on
#' the line (their Figure 1); see [plot.smxtnl()].
#' Reproduces Groenen and Heiser (1996), Case 1 (de Leeuw's four objects:
#' the square, stress .02859548, from the line, .16666667).
#' @return A list of class `smxtnl`: `X` (the candidate global minimum),
#'   `stress` (\eqn{s}{s}), `stress1`, `trace` (a matrix: `step`, `iter`,
#'   `poles`, `stun` (stress where the step ended), `sloc` (stress of the
#'   local minimum after it), `lit` (its SMACOF iterations), `ok`; step 0
#'   is the first local search), `x1` (the first local minimum), `y0`,
#'   `xo` (start and end of the first tunnelling step; `xo` only after a
#'   success), `elements` (Table 1), `slice` (columns `t`, `ltau`, `s`,
#'   `mu0`, `mu1`), `tsup` (\eqn{t_0, t_1}{t0, t1}), `lambda`, `omega` and
#'   `scale`.
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#'
#' Groenen, P. J. F. (1993). The Majorization Approach to Multidimensional
#' Scaling: Some Problems and Extensions. DSWO Press, Leiden, chapter 3.
#'
#' Heiser, W. J. (1991). A generalized majorization method for least
#' squares multidimensional scaling of pseudodistances that may be
#' negative. Psychometrika, 56(1), 7-27. \doi{10.1007/BF02294582}
#'
#' Groenen, P. J. F., Mathar, R. and Heiser, W. J. (1995). The
#' majorization approach to multidimensional scaling for Minkowski
#' distances. Journal of Classification, 12(1), 3-19.
#' \doi{10.1007/BF01202265}
#' @seealso [smxtau()], [smxtun()], [smxloc()], [smxcmp()], [smacf()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # their Case 1: four objects, all dissimilarities 1/sqrt(6), from the
#' # four points on a line (a saddle point in two dimensions)
#' D <- matrix(1 / sqrt(6), 4, 4)
#' diag(D) <- 0
#' X1 <- cbind(c(-3, -1, 1, 3), 0) / 6
#' r <- smxtnl(D, X = X1, ntun = 3)
#' r$stress
#' r$trace
#' @export
smxtnl <- function(D, ndim = 2, p = 2, X = NULL, init = "random",
                   lambda = 1 / 3, omega = NULL, ntun = 100, maxit = 1000,
                   seed = 42, relax = TRUE, tmax = 1000, npole = 10,
                   w = NULL) {
  r <- .sv("smxtnl", list(D = .asmat(D, "D"), w = w, X = X, ndim = ndim,
                          p = p, init = init, lambda = lambda,
                          omega = if (is.null(omega)) 0 else omega,
                          ntun = ntun, maxit = maxit, seed = seed,
                          relax = relax, tmax = tmax, npole = npole),
           "list")
  colnames(r$trace) <- c("step", "iter", "poles", "stun", "sloc", "lit",
                         "ok")
  if (!is.null(r$elements)) {
    r$elements <- unlist(r$elements)
    colnames(r$slice) <- c("t", "ltau", "s", "mu0", "mu1")
  }
  r
}

#' @export
print.smxtnl <- function(x, ...) {
  digits <- 8
  cat("Tunnelling: stress", format(x$stress, digits = digits),
      "(stress-1", format(x$stress1, digits = 4), ") after",
      sum(x$trace[, "step"] > 0), "tunnelling steps\n")
  print(as.data.frame(x$trace), digits = digits, row.names = FALSE)
  invisible(x)
}

#' Plot the tunnelling function and iterative majorization on a line
#'
#' Draws, from the numbers [smxtnl()] computed in the core, the shapes of
#' Groenen and Heiser (1996): `which = "slice"`, their Figure 2, the
#' logarithm of the tunnelling function on the line from the first local
#' minimum \eqn{X^*}{X*} (\eqn{t = 0}{t = 0}, the pole) through the end
#' \eqn{X^o}{Xo} of the first tunnelling step (\eqn{t = 1}{t = 1}, a zero)
#' and beyond (towards the horizon); `which = "major"`, their Figure 1,
#' the stress on that line with two SMACOF majorizing functions, touching
#' at \eqn{t_0}{t0} and at the minimum \eqn{t_1}{t1} of the first.
#'
#' @param x A [smxtnl()] result with at least one tunnelling step.
#' @param which `"slice"` or `"major"` (default `"slice"`).
#' @inheritParams adlas
#' @inheritParams plot.losgeo
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' D <- matrix(1 / sqrt(6), 4, 4)
#' diag(D) <- 0
#' r <- smxtnl(D, X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 1)
#' plot(r, which = "slice")
#' plot(r, which = "major")
#' @export
plot.smxtnl <- function(x, which = c("slice", "major"), ..., main = NULL) {
  .pck(x, "smxtnl", c("trace", "lambda"))
  which <- .ckmarg("which", "plot")
  if (is.null(x$slice)) {
    stop("plot: no tunnelling step was made (`ntun` = 0).", call. = FALSE)
  }
  s <- x$slice
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  if (which == "slice") {
    ok <- is.finite(s[, "ltau"])
    graphics::plot(s[ok, "t"], s[ok, "ltau"], type = "l", xlab = "t",
                   ylab = expression(log ~ tau), xlim = range(s[, "t"]),
                   main = .pmain(main, "Slice of the tunnelling function"))
    graphics::abline(v = c(0, 1), lty = 3)
    graphics::mtext(c("X*", "Xo"), side = 3, at = c(0, 1), line = 0.2)
    return(invisible(x))
  }
  yl <- range(s[, "s"])
  yl[2] <- yl[1] + 1.5 * diff(yl)
  graphics::plot(s[, "t"], s[, "s"], type = "l", ylim = yl, xlab = "t",
                 ylab = "Stress",
                 main = .pmain(main, "Stress and two majorizing functions"))
  graphics::lines(s[, "t"], s[, "mu0"], lty = 2)
  graphics::lines(s[, "t"], s[, "mu1"], lty = 3)
  graphics::abline(v = x$tsup, lty = 3, col = "grey40")
  graphics::mtext(c("t0", "t1"), side = 1, at = x$tsup, line = -1.2)
  invisible(x)
}

#' Tunnelling function, its majorizer and one update
#'
#' Evaluates the tunnelling function of Groenen and Heiser (1996, eq. 12,
#' with the poles of their Table 1, item 8) at a configuration, the
#' elements of their Table 1, and, given a supporting configuration
#' \eqn{Y}{Y}, the majorization of their eqs. 24-25 and the update of
#' their eq. 27, exactly as [smxtnl()] uses them. Computed in the C++ core.
#'
#' @param D,w,p As for [smxtnl()].
#' @param X The configuration where the function is evaluated.
#' @param Xs The poles: one configuration (the local minimum
#'   \eqn{X^*}{X*}, which also gives \eqn{s^*}{s*}) or several stacked by
#'   rows (\eqn{rn}{r n} rows, \eqn{X^*}{X*} first).
#' @param Y `NULL` (the default) for the function and Table 1 only, or a
#'   supporting configuration with a stress above \eqn{s^*}{s*}.
#' @param lambda,omega Pole strength (default 1/3) and width (`NULL`, the
#'   default, for \eqn{n/4}{n/4}).
#' @details All quantities are on the normalised scale of [smxtnl()]
#' (\eqn{\delta}{delta} and the configurations multiplied by \eqn{c = (\sum
#' w_{ij} / \eta_\delta^2)^{1/2}}{c = (sum w / eta_delta^2)^(1/2)}). With
#' \eqn{N = |s - s^*|^\lambda}{N = |s - s*|^lambda}, \eqn{G =
#' \prod_k(\omega + P_k)^{1/r}}{G = prod_k (omega + P_k)^(1/r)} and
#' \eqn{H = \prod_k P_k^{1/r}}{H = prod_k P_k^(1/r)},
#' \deqn{eF(q, X) = 2\Big[\Big(\frac{N(X)G(X)}{N(Y)G(Y)}\Big)^{1/2} -
#' \Big(\frac{H(X)}{H(Y)}\Big)^{1/2}\Big]}{e F(q, X) = 2 [(N(X) G(X) /
#' (N(Y) G(Y)))^(1/2) - (H(X) / H(Y))^(1/2)]}
#' (their \eqn{F(q, X)}{F(q, X)} for \eqn{\tau^{1/2}}{tau^(1/2)}, \eqn{q =
#' \tau(Y)^{1/2}}{q = tau(Y)^(1/2)}, times \eqn{e = 2 N(Y)^{-1/2}
#' G(Y)^{-1/2}}{e = 2 N(Y)^(-1/2) G(Y)^(-1/2)}); it is 0 at \eqn{X =
#' Y}{X = Y} and negative exactly when \eqn{\tau(X) < \tau(Y)}{tau(X) <
#' tau(Y)}. `dq` is \eqn{Q(X) - Q(Y)}{Q(X) - Q(Y)} for the quadratic
#' \eqn{Q(X) = \sum_s [x_s' A_s(T, Y) x_s - 2 x_s' B_s(U, Y) y_s]}{Q(X) =
#' sum_s [x_s' A_s(T, Y) x_s - 2 x_s' B_s(U, Y) y_s]} of their eq. 25;
#' the majorization says \eqn{eF(q, X) \le Q(X) - Q(Y)}{e F(q, X) <= Q(X)
#' - Q(Y)} whenever \eqn{s(X) > s^*}{s(X) > s*}. `upd` minimises
#' \eqn{Q}{Q} (eq. 27), so `taun` is at most `tauy`.
#' @return A list: `s`, `sstar`, `P` (one per pole), `tau`, `ltau`,
#'   `elements` (their Table 1 at `X`, as `elements` of [smxtnl()]); with
#'   `Y` also `ef`, `dq`, `tauy`, `taun` and `upd` (the update, on the
#'   input scale).
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#' @seealso [smxtnl()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' D <- as.matrix(dist(matrix(runif(12), 6)))
#' Xs <- smxtnl(D, ntun = 0)$X
#' Y <- Xs + matrix(rnorm(12, sd = 0.1), 6)
#' X <- Xs + matrix(rnorm(12, sd = 0.1), 6)
#' r <- smxtau(D, X, Xs, Y)
#' c(r$ef, r$dq)
#' @export
smxtau <- function(D, X, Xs, Y = NULL, p = 2, lambda = 1 / 3,
                   omega = NULL, w = NULL) {
  r <- .sv("smxtau", list(D = .asmat(D, "D"), w = w, p = p,
                          X = .asmat(X, "X"), Xs = .asmat(Xs, "Xs"),
                          Y = if (is.null(Y)) NULL else .asmat(Y, "Y"),
                          lambda = lambda,
                          omega = if (is.null(omega)) 0 else omega), "list")
  r$elements <- unlist(r$elements)
  r
}

#' Iterations of a tunnelling step over pole strengths and widths
#'
#' The tuning experiment of Groenen and Heiser (1996, section 5, Figure
#' 3): SMACOF from `X` gives a local minimum \eqn{X^*}{X*}; for every pole
#' strength \eqn{\lambda}{lambda} and width \eqn{\omega}{omega} one
#' tunnelling step of [smxtnl()] is made from the same perturbed start
#' (the generator restarted from `seed` in every cell), and its iterations
#' are counted (`tmax` when it fails by iterations). Computed in the C++ core.
#'
#' @param D,w,p,maxit,seed,relax,tmax,npole As for [smxtnl()].
#' @param X The start of the local search.
#' @param lambda Pole strengths in (0, 1] (the paper: \eqn{1/1.5, 1/2,
#'   \dots, 1/10}{1/1.5, 1/2, ..., 1/10}). Default `1/seq(1.5, 10, by = 0.5)`.
#' @param omega Pole widths (the paper: .5, 1, 2, ..., 8), on the
#'   normalised scale of [smxtnl()] (default `c(0.5, 1:8)`).
#' @details The paper's data are the Mani collection (Robinson 1951; not
#' printed in the paper) and nine points on a regular 3 by 3 grid
#' (Figure 3b; global minimum stress 0, a local minimum .05670459); the
#' grid is in the examples. Each cell repeats the tunnelling step of
#' [smxtnl()] exactly; see there for the update and the stopping rules.
#' @return A list of class `smxtun`: `x` (\eqn{1/\lambda}{1/lambda}), `y`
#'   (\eqn{\omega}{omega}), `z` (iterations, `lambda` by `omega`), `ok`
#'   (1 success, 0 failure), `poles`, `send` (the stress where each step
#'   ended) and `sstar` (the stress of \eqn{X^*}{X*}).
#' @references
#' Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
#' global optimization in multidimensional scaling. Psychometrika, 61(3),
#' 529-550. \doi{10.1007/BF02294553}
#' @seealso [smxtnl()], [plot.smxtun()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- as.matrix(expand.grid(1:3, 1:3))
#' D <- as.matrix(dist(g))
#' set.seed(3)
#' r <- smxtun(D, X = matrix(rnorm(18), 9), lambda = 1 / c(2, 3),
#'             omega = c(1, 2), tmax = 200)
#' r$z
#' @export
smxtun <- function(D, X, lambda = 1 / seq(1.5, 10, by = 0.5),
                   omega = c(0.5, 1:8), p = 2, maxit = 1000, seed = 42,
                   relax = TRUE, tmax = 1000, npole = 10, w = NULL) {
  r <- .sv("smxtun", list(D = .asmat(D, "D"), w = w, X = .asmat(X, "X"), p = p,
                          lambda = lambda, omega = omega, maxit = maxit,
                          seed = seed, relax = relax, tmax = tmax,
                          npole = npole), "list")
  for (k in c("z", "ok", "poles", "send")) {
    r[[k]] <- matrix(r[[k]], length(lambda), length(omega))
  }
  class(r) <- "smxtun"
  r
}

#' Plot the tuning experiment of the tunnelling step
#'
#' A perspective plot of the iterations against \eqn{1/\lambda}{1/lambda}
#' and \eqn{\omega}{omega}, as Groenen and Heiser (1996), Figure 3.
#'
#' @param x A [smxtun()] result.
#' @param theta,phi Viewing angles of [graphics::persp()] (defaults 40
#'   and 25).
#' @inheritParams adlas
#' @inheritParams plot.losgeo
#' @return Invisibly, `x`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' g <- as.matrix(expand.grid(1:3, 1:3))
#' set.seed(3)
#' r <- smxtun(as.matrix(dist(g)), X = matrix(rnorm(18), 9),
#'             lambda = 1 / c(2, 3, 4), omega = c(1, 2), tmax = 200)
#' plot(r)
#' @export
plot.smxtun <- function(x, theta = 40, phi = 25, ..., main = NULL) {
  .pck(x, "smxtun", c("x", "y", "z"))
  op <- .ppar(mar = c(0.5, 0.5, 2.5, 0.5))
  on.exit(graphics::par(op), add = TRUE)
  o <- order(x$x)
  # persp() refuses a flat surface: every cell the same count of iterations
  zl <- range(x$z, finite = TRUE)
  if (zl[1] == zl[2]) zl <- zl + c(-1, 1)
  graphics::persp(x$x[o], x$y, x$z[o, , drop = FALSE], theta = theta,
                  phi = phi, zlim = zl, xlab = "pole strength",
                  ylab = "pole width", zlab = "iterations",
                  ticktype = "detailed",
                  main = .pmain(main, "Iterations of the tunnelling step"))
  invisible(x)
}
