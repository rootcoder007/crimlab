#' Bayes factor by approximate Bayesian computation
#'
#' Estimates the Bayes factor between two propositions whose likelihoods
#' cannot be written down but can be simulated from, by rejection ABC model
#' choice: draw a proposition from its prior, simulate a pseudo-observation
#' under it, and count how often the pseudo-observations fall within a
#' tolerance of the observed summary under each proposition (Neumann,
#' Hendricks and Ausdemore 2020, sec. 13.4.3, eq. 13.13 and Algorithm 1).
#' \if{latex}{\out{\global\emergencystretch=8em}}
#'
#' Errors: simulators that are not functions or return the wrong shape or
#' non-finite values; `prior` not two positive numbers; distances that are
#' not finite numbers at least 0.
#'
#' The user's functions run apart from the calling code: a restart or a
#' calling handler established outside the call cannot be reached from
#' inside them; an error or an interrupt in them is passed on unchanged
#' once the core has stopped.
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
#' @section Algorithm:
#' \eqn{N_0}{N0} is drawn by the package's C++ core as R's `rbinom(1, N,
#' pi0)` draws it (inversion of the distribution function below \eqn{N
#' \min(\pi_0, 1 - \pi_0) = 30}{N min(pi0, 1 - pi0) = 30}, BTPE of
#' Kachitvichyanukul and Schmeiser (1988) from 30, the corrected Stirling
#' term of R 4.7), from the session's stream (set from `seed` when it is
#' given), which then passes on to `sim0(N0)` and `sim1(N - N0)`: the
#' draws of R's own `rbinom()` followed by the simulators. (With
#' `RNGkind()` not the default, the core draws \eqn{N_0}{N0} from its own
#' copy of the default generator, seeded from the session's stream.) The
#' distances, the quantile and the counts are computed in the core;
#' `sim0`, `sim1` and `dist` are called back from it, and an error in them
#' is that error. Then \eqn{O(N k)}{O(N k)} work for \eqn{k}{k} =
#' `length(obs)` beyond the simulations, and \eqn{O(N \log N)}{O(N log N)}
#' for the sort.
#'
#' Outside R (the command line, Python, Go, Rust, Java, JavaScript) the
#' same core runs: `sim0`, `sim1` and `dist` are functions of that
#' language, or the built-in simulators `{"norm": {"mean": m, "sd": s}}`,
#' `{"pois": {"mean": m}}` and `{"binom": {"size": k, "prob": p}}`
#' (independent coordinates, drawn on the core's stream after
#' \eqn{N_0}{N0}, row by row: one coordinate draws what `function(n)
#' rnorm(n, m, s)`, `rpois(n, m)` or `rbinom(n, k, p)` draws in R) and the
#' distances `"manhattan"` and `"max"`; a seed left out there is drawn
#' from the operating system.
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
#'   Default `10000`.
#' @param q The share of all draws accepted: one number strictly between 0
#'   and 1 (not read when `tol` is given). Default `0.01`.
#' @param tol `NULL` (the `q` quantile of the distances), or the tolerance
#'   \eqn{t}{t}: one number at least 0.
#' @param prior \eqn{(\pi_0, \pi_1)}{(pi0, pi1)}: two positive numbers,
#'   scaled to sum to 1. Default `c(0.5, 0.5)`.
#' @param dist `NULL` for the Euclidean distance, or a function of the
#'   observed summary and the matrix of simulated summaries returning one
#'   distance per row.
#' @param seed `NULL` (the session's stream, which is then left where the
#'   draws end), or a seed for R's generator (the caller's stream is restored).
#' @return A list: `bf` and `rr` at the tolerance, `tol`, `acc` (named
#'   `h0`, `h1`: \eqn{A_0, A_1}{A_0, A_1}), `n` (named `h0`, `h1`:
#'   \eqn{N_0, N_1}{N0, N1}) and `prof`, a data frame of `q`, `tol`, `a0`,
#'   `a1`, `bf` and `rr`.
#' @references
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 277-324. Chapman and Hall/CRC, Boca Raton. Section 13.4.3.
#'   \doi{10.1201/9780367527709-13}
#'
#'   Kachitvichyanukul, V. and Schmeiser, B. W. (1988). Binomial random
#'   variate generation. *Communications of the ACM*, 31(2), 216-222.
#'   \doi{10.1145/42372.42381}
#'
#'   Didelot, X., Everitt, R. G., Johansen, A. M. and Lawson, D. J. (2011).
#'   Likelihood-free estimation of model evidence. *Bayesian Analysis*,
#'   6(1), 49-76. \doi{10.1214/11-BA602}
#'
#'   Robert, C. P., Cornuet, J.-M., Marin, J.-M. and Pillai, N. S. (2011).
#'   Lack of confidence in approximate Bayesian computation model choice.
#'   *Proceedings of the National Academy of Sciences*, 108(37),
#'   15112-15117. \doi{10.1073/pnas.1102900108}
#'
#'   Hendricks, J. H., Neumann, C. and Saunders, C. P. (2019). A ROC-based
#'   approximate Bayesian computation algorithm for model selection:
#'   application to fingerprint comparisons in forensic science. Technical
#'   report, arXiv:1803.10121. \doi{10.48550/arXiv.1803.10121}
#' @seealso [lrpost()], [tlvlr()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s0 <- function(n) rnorm(n, 1)
#' s1 <- function(n) rnorm(n, 0)
#' r <- abcbf(0.8, s0, s1, n = 2e4, q = 0.02, seed = 1)
#' c(r$bf, exact = dnorm(0.8, 1) / dnorm(0.8, 0))
#' @export
abcbf <- function(obs, sim0, sim1, n = 1e4, q = 0.01, tol = NULL,
                  prior = c(0.5, 0.5), dist = NULL, seed = NULL) {
  fn <- "abcbf"
  a <- .abin(obs, sim0, sim1, n, q, tol, prior, dist, seed, fn)
  obs <- a$obs
  k <- length(obs)
  simf <- .absim(sim0, sim1, k)
  distf <- .abdst(dist, obs, k)
  run <- function() {
    .Call(C_clab_r_abcbf, as.double(obs), as.integer(a$n), a$prior[1L],
          if (!is.null(a$tol)) as.double(a$tol), as.double(a$q), .cbst(),
          simf, distf, .cbrs)
  }
  r <- if (is.null(a$seed)) run() else .clseed(a$seed, run())
  if (!is.null(r$err)) .ckstop(fn, "%s", r$err)
  list(bf = r$bf, rr = r$rr, tol = r$tol,
       acc = c(h0 = as.integer(r$a0), h1 = as.integer(r$a1)),
       n = c(h0 = as.integer(r$n0), h1 = as.integer(r$n1)),
       prof = data.frame(q = r$q, tol = r$ptol, a0 = r$pa0, a1 = r$pa1,
                         bf = r$pbf, rr = r$prr))
}

#' The argument checks of abcbf(): `obs`, `n`, `prior` (scaled to sum to
#' 1), `q` (only when `tol` is NULL) or `tol`, `dist` and `seed`.
#' @keywords internal
#' @noRd
.abin <- function(obs, sim0, sim1, n, q, tol, prior, dist, seed, fn) {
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
  list(obs = obs, n = n, prior = prior, q = q, tol = tol, seed = seed)
}

#' The simulator callback of abcbf(): `m` draws under hypothesis `h` as one
#' row-major vector, or the message naming the simulator of the wrong shape.
#' @keywords internal
#' @noRd
.absim <- function(sim0, sim1, k) {
  force(sim0)
  force(sim1)
  force(k)
  function(h, m) {
    w <- if (h == 0L) "sim0" else "sim1"
    x <- (if (h == 0L) sim0 else sim1)(m)
    if (is.null(dim(x)) && is.atomic(x) && k == 1L) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x) || !is.numeric(x) || nrow(x) != m || ncol(x) != k) {
      return(sprintf(paste("`%s(n)` must return n finite summaries, a matrix",
                           "of n rows and %d columns"), w, k))
    }
    as.double(t(x))
  }
}

#' The distance callback of abcbf(), or NULL when `dist` is NULL.
#' @keywords internal
#' @noRd
.abdst <- function(dist, obs, k) {
  if (is.null(dist)) return(NULL)
  force(obs)
  force(k)
  function(x, m) {
    d <- dist(obs, matrix(x, m, k, byrow = TRUE))
    if (!is.numeric(d)) {
      return("`dist` must return one finite distance, at least 0, per row")
    }
    as.double(d)
  }
}
