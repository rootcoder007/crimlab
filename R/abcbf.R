#' Bayes factor by approximate Bayesian computation
#'
#' Estimates the Bayes factor between two propositions whose likelihoods
#' cannot be written down but can be simulated from, by rejection ABC model
#' choice: draw a proposition from its prior, simulate a pseudo-observation
#' under it, and count how often the pseudo-observations fall within a
#' tolerance of the observed summary under each proposition (Neumann,
#' Hendricks and Ausdemore 2021, sec. 13.4.3, eq. 13.13 and Algorithm 1).
#'
#' @section Setting and notation:
#' Two propositions \eqn{H_0}{H0} and \eqn{H_1}{H1} (for fingerprints, the
#' same-source proposition and the different-source one) with prior
#' probabilities \eqn{\pi_0, \pi_1}{pi0, pi1} (`prior`). Under
#' \eqn{H_h}{Hh} the data arise from \eqn{f(e \mid \theta)}{f(e | theta)}
#' with \eqn{\theta \sim \pi(\theta \mid H_h)}{theta ~ pi(theta | Hh)}; the
#' user's simulator `sim0` or `sim1` does both draws and returns the
#' summary \eqn{\eta(e^*)}{eta(e*)} of each pseudo-observation.
#' \eqn{\eta(e_u)}{eta(e_u)}
#' (`obs`) is the summary of the observed trace and \eqn{\kappa}{kappa} a
#' distance between summaries (`dist`; Euclidean by default).
#'
#' @section Estimator:
#' \eqn{N}{N} iterations; \eqn{N_0 \sim \mathrm{Bin}(N, \pi_0)}{N0 ~ Bin(N,
#' pi0)} of them draw \eqn{H_0}{H0} and \eqn{N_1 = N - N_0}{N1 = N - N0}
#' draw \eqn{H_1}{H1} (the same as drawing the proposition at each
#' iteration). With \eqn{d_i = \kappa(\eta(e_u), \eta(e^{*(i)}))}{d_i =
#' kappa(eta(e_u), eta(e*_i))} and the accepted counts \eqn{A_h(t) =
#' \#\{i : H^{(i)} = H_h, d_i \le t\}}{A_h(t) = #{i : H_i = Hh, d_i <= t}},
#' \deqn{\widehat{\mathrm{BF}}_{abc}(t) = \frac{A_0(t)}{A_1(t)} \cdot
#' \frac{\pi_1}{\pi_0}}{BF_abc(t) = (A_0(t) / A_1(t)) (pi1 / pi0)}
#' (eq. 13.13 at finite \eqn{N}{N} and tolerance \eqn{t}{t}), and the ratio
#' of acceptance rates
#' \deqn{\widehat{\mathrm{rr}}(t) = \frac{A_0(t) / N_0}{A_1(t) /
#' N_1},}{rr(t) = (A_0(t) / N0) / (A_1(t) / N1),}
#' which is \eqn{\mathrm{ROC}(p) / p}{ROC(p) / p} at the false-positive
#' rate \eqn{p = A_1(t) / N_1}{p = A_1(t) / N1} of eq. 13.14 (Hendricks et
#' al. 2019); the two differ only through \eqn{N_0 / N_1}{N0 / N1} versus
#' \eqn{\pi_0 / \pi_1}{pi0 / pi1}. The tolerance is `tol` when given,
#' otherwise the `q` quantile (type 1, an observed distance) of all
#' \eqn{N}{N} distances. When \eqn{A_1(t) = 0}{A_1(t) = 0} the estimates are
#' `Inf` (`NaN` when \eqn{A_0(t)}{A_0(t)} is 0 too). `prof` gives both at a
#' range of tolerances (the quantiles 0.001, 0.002, 0.005, 0.01, 0.02,
#' 0.05, 0.1, 0.2 of the distances) to show whether they have settled as
#' \eqn{t}{t} decreases.
#'
#' @section Properties and assumptions:
#' As \eqn{N \to \infty}{N -> Inf} and then \eqn{t \to 0}{t -> 0} the
#' estimate tends to the Bayes factor of the summaries,
#' \eqn{f(\eta(e_u) \mid H_0) / f(\eta(e_u) \mid H_1)}{f(eta(e_u) | H0) /
#' f(eta(e_u) | H1)}; that equals the Bayes factor of the data only when
#' \eqn{\eta}{eta} is sufficient across both propositions (Didelot et al.
#' 2011; Robert et al. 2011). At a fixed \eqn{t > 0}{t > 0} it is the ratio
#' of the probabilities of a ball of radius \eqn{t}{t}, biased towards 1
#' as \eqn{t}{t} grows; with few acceptances it is noisy. No standard
#' error is given; rerun with other seeds or look at `prof`. The
#' cost is \eqn{N}{N} simulations and distances.
#'
#' @param obs The observed summary \eqn{\eta(e_u)}{eta(e_u)}: a numeric
#'   vector.
#' @param sim0,sim1 Simulators under \eqn{H_0}{H0} and \eqn{H_1}{H1}:
#'   functions of one argument `n` returning `n` simulated summaries, as the
#'   rows of a numeric matrix with `length(obs)` columns (or a vector of `n`
#'   numbers when `obs` is one number). Each draws its parameters from
#'   their prior and then the data.
#' @param n \eqn{N}{N}, the number of iterations: a whole number at least 2.
#' @param q The share of all draws accepted: one number strictly between 0
#'   and 1 (not read when `tol` is given).
#' @param tol `NULL`, or the tolerance \eqn{t}{t}: one number at least 0.
#' @param prior \eqn{(\pi_0, \pi_1)}{(pi0, pi1)}: two positive numbers,
#'   scaled to sum to 1.
#' @param dist `NULL` for the Euclidean distance, or a function of the
#'   observed summary and the matrix of simulated summaries returning one
#'   distance per row.
#' @param seed `NULL`, or a seed for R's generator (the caller's stream is
#'   restored).
#' @return A list: `bf` and `rr` at the tolerance, `tol`, `acc` (named
#'   `h0`, `h1`: \eqn{A_0, A_1}{A_0, A_1}), `n` (named `h0`, `h1`:
#'   \eqn{N_0, N_1}{N0, N1}) and `prof`, a data frame of `q`, `tol`, `a0`,
#'   `a1`, `bf` and `rr`.
#'
#'   Errors: simulators that are not functions or return the wrong shape
#'   or non-finite values; `prior` not two positive numbers; distances that
#'   are not finite numbers at least 0.
#' @references
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2021). Statistical
#'   support for conclusions in fingerprint examinations. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 277-324. Chapman and Hall/CRC, Boca Raton. Section 13.4.3.
#'
#'   Didelot, X., Everitt, R. G., Johansen, A. M. and Lawson, D. J. (2011).
#'   Likelihood-free estimation of model evidence. *Bayesian Analysis*,
#'   6(1), 49-76. \doi{10.1214/11-BA602}
#' @seealso [lrpost()], [tlvlr()]
#' @examples
#' s0 <- function(n) rnorm(n, 1)
#' s1 <- function(n) rnorm(n, 0)
#' r <- abcbf(0.8, s0, s1, n = 2e4, q = 0.02, seed = 1)
#' c(r$bf, exact = dnorm(0.8, 1) / dnorm(0.8, 0))
#' @export
abcbf <- function(obs, sim0, sim1, n = 1e4, q = 0.01, tol = NULL,
                  prior = c(0.5, 0.5), dist = NULL, seed = NULL) {
  fn <- "abcbf"
  obs <- .cknum(obs, "obs", fn, scalar = FALSE)
  if (!is.function(sim0) || !is.function(sim1)) {
    .ckstop(fn, "`sim0` and `sim1` must be functions of `n`")
  }
  n <- .cknum(n, "n", fn, min = 2, max = 1e8, whole = TRUE)
  prior <- .cknum(prior, "prior", fn, scalar = FALSE, positive = TRUE)
  if (length(prior) != 2L) .ckstop(fn, "`prior` must be two numbers")
  prior <- prior / sum(prior)
  if (is.null(tol)) {
    q <- .cknum(q, "q", fn)
    if (q <= 0 || q >= 1) {
      .ckstop(fn, "`q` must be one number strictly between 0 and 1")
    }
  } else {
    tol <- .cknum(tol, "tol", fn, min = 0)
  }
  if (!is.null(dist) && !is.function(dist)) {
    .ckstop(fn, "`dist` must be NULL or a function")
  }
  if (!is.null(seed)) seed <- .ckseed(seed, "seed", fn)
  run <- function() .abrun(obs, sim0, sim1, n, prior, dist, fn)
  d <- if (is.null(seed)) run() else .clseed(seed, run())
  .abest(d, prior, q, tol)
}

#' The draws of abcbf(): the proposition of each and its distance.
#' @noRd
.abrun <- function(obs, sim0, sim1, n, prior, dist, fn) {
  n0 <- stats::rbinom(1L, n, prior[1L])
  one <- function(f, m, w) {
    if (m == 0) {
      return(numeric(0))
    }
    x <- f(m)
    if (is.null(dim(x)) && length(obs) == 1L) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x) || !is.numeric(x) || nrow(x) != m ||
          ncol(x) != length(obs) || any(!is.finite(x))) {
      .ckstop(fn, paste("`%s(n)` must return n finite summaries, a matrix",
                        "of n rows and %d columns"), w, length(obs))
    }
    dd <- if (is.null(dist)) {
      sqrt(rowSums((x - rep(obs, each = m))^2))
    } else {
      dist(obs, x)
    }
    if (!is.numeric(dd) || length(dd) != m || any(!is.finite(dd) | dd < 0)) {
      .ckstop(fn, "`dist` must return one finite distance, at least 0, per row")
    }
    dd
  }
  list(d0 = one(sim0, n0, "sim0"), d1 = one(sim1, n - n0, "sim1"))
}

#' Accepted counts and the two estimates at the tolerance and over a range.
#' @noRd
.abest <- function(d, prior, q, tol) {
  all <- c(d$d0, d$d1)
  qs <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
  n0 <- length(d$d0)
  n1 <- length(d$d1)
  at <- function(t) {
    a0 <- sum(d$d0 <= t)
    a1 <- sum(d$d1 <= t)
    c(t, a0, a1, a0 / a1 * prior[2L] / prior[1L], (a0 / n0) / (a1 / n1))
  }
  if (is.null(tol)) tol <- stats::quantile(all, q, type = 1L, names = FALSE)
  r <- at(tol)
  pr <- t(vapply(stats::quantile(all, qs, type = 1L, names = FALSE), at,
                 numeric(5)))
  list(bf = r[4L], rr = r[5L], tol = tol, acc = c(h0 = r[2L], h1 = r[3L]),
       n = c(h0 = n0, h1 = n1),
       prof = data.frame(q = qs, tol = pr[, 1L], a0 = pr[, 2L],
                         a1 = pr[, 3L], bf = pr[, 4L], rr = pr[, 5L]))
}
