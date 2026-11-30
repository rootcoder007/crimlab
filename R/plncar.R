#' Poisson-lognormal regression with a CAR area effect by MCMC
#'
#' Counts of crimes (or crashes) by area regressed on area covariates with
#' two random effects, an unstructured lognormal one (overdispersion) and
#' an intrinsic conditional autoregressive one (spatial smoothing between
#' neighbouring areas), fitted by Markov chain Monte Carlo: the
#' Poisson-lognormal-CAR model of CrimeStat IV and Lord, Qin and
#' Geedipally (2021).
#'
#' @section Setting and notation:
#' Areas \eqn{i = 1, \dots, n}{i = 1, ..., n} with counts \eqn{y_i}{y_i},
#' exposures \eqn{E_i > 0}{E_i > 0} (population, traffic; 1 without `e`),
#' covariates \eqn{x_i}{x_i} (first an intercept) and neighbours
#' \eqn{\partial i}{N(i)}, \eqn{m_i = |\partial i|}{m_i = |N(i)|}, from the
#' symmetric binary weights `w`. The model is
#' \deqn{y_i \mid \mu_i \sim \mathrm{Poisson}(E_i \mu_i), \quad \log\mu_i =
#'   x_i^\top\beta + \phi_i + \varepsilon_i, \quad \varepsilon_i \sim
#'   N(0, \tau_\varepsilon^{-1}),}{y_i ~ Poisson(E_i mu_i), log mu_i = x_i'b
#'   + phi_i + e_i, e_i ~ N(0, 1 / tau_e),}
#' \deqn{\phi_i \mid \phi_{-i} \sim N\Big(\frac{1}{m_i}\sum_{k \in \partial
#'   i}\phi_k,\ \frac{1}{\tau_\phi m_i}\Big)}{phi_i | rest ~ N(mean of the
#'   neighbours' phi, 1 / (tau_p m_i))}
#' (the intrinsic CAR of Besag, York and Mollie 1991, identified by
#' \eqn{\sum_i \phi_i = 0}{sum phi = 0}), flat priors on \eqn{\beta}{b} and
#' \eqn{\tau_\varepsilon, \tau_\phi \sim \mathrm{Gamma}(a_0, b_0)}{tau ~
#' Gamma(a0, rate b0)}. `rr` summarises the area relative risk
#' \eqn{e^{\phi_i + \varepsilon_i}}{exp(phi_i + e_i)} and `coef`
#' \eqn{\beta}{b}; \eqn{e^{\beta_j}}{exp(b_j)} is the rate ratio of a unit
#' of covariate \eqn{j}{j}.
#'
#' @section Algorithm:
#' Each sweep: a random-walk Metropolis step for each \eqn{\beta_j}{b_j};
#' for each area a random-walk Metropolis step for \eqn{\varepsilon_i}{e_i}
#' and one for \eqn{\phi_i}{phi_i} given its neighbours; \eqn{\phi}{phi}
#' centred (its mean moved into the intercept, leaving every
#' \eqn{\mu_i}{mu_i} unchanged); then the conjugate draws
#' \eqn{\tau_\varepsilon \sim \mathrm{Gamma}(a_0 + n/2, b_0 + \sum
#' \varepsilon_i^2/2)}{tau_e ~ Gamma(a0 + n / 2, b0 + sum e^2 / 2)} and
#' \eqn{\tau_\phi \sim \mathrm{Gamma}(a_0 + (n-1)/2, b_0 + \sum_{i \sim k}
#' (\phi_i - \phi_k)^2/2)}{tau_p ~ Gamma(a0 + (n - 1) / 2, b0 + sum over
#' neighbour pairs (phi_i - phi_k)^2 / 2)}. Starting values:
#' \eqn{\beta_0 = \log((\sum y + 0.5)/\sum E)}{b0 = log((sum y + 0.5) /
#' sum E)}, all else 0, precisions 1. During the burn-in the proposal
#' scales are multiplied by 1.2 or 0.83 every 50 sweeps towards an
#' acceptance of 0.44; after it they are fixed. `nsamp` draws are kept,
#' one every `thin` sweeps; summaries are the posterior mean, standard
#' deviation and the equal-tailed interval of level `level` (quantiles of
#' type 7). `dic` holds DIC \eqn{= \bar D + p_D}{= Dbar + pD}, \eqn{p_D =
#' \bar D - D(\bar\eta)}{pD = Dbar - D(mean eta)} and \eqn{\bar D}{Dbar},
#' with \eqn{D = -2 \log p(y \mid \eta)}{D = -2 log p(y | eta)} (Spiegelhalter
#' et al. 2002). Random numbers are R's for `seed`, so a run is
#' reproducible across languages. \eqn{O(n p + \sum_i m_i)}{O(n p + sum
#' m_i)} per sweep.
#'
#' @section Assumptions and failure cases:
#' The chain is not checked for convergence here: inspect `draws` (trace,
#' several seeds) and the acceptance rates `acc`. The intrinsic CAR needs
#' a connected neighbour graph with no isolated area (refused otherwise);
#' the result depends on the priors of the precisions when areas are few.
#' The full-Bayes before-after evaluation of Lord et al. (ch. 9) is not
#' done: fit the model to the before period and compare the predicted
#' with the observed after counts. No proper CAR, no Leroux or BYM2
#' parameterisation (see [bym2sc()] for the BYM2 scaling).
#'
#' @section Relation to other software:
#' The model of `CARBayes::S.CARbym()` (which uses the same ICAR, with
#' inverse-gamma priors on the variances and other proposal schemes): the
#' posteriors agree up to Monte Carlo error.
#'
#' @param y The counts: whole numbers from 0, one per area.
#' @param x `NULL` or the covariates: a numeric matrix or data frame, one
#'   row per area.
#' @param w The neighbours: a symmetric `n x n` matrix (nonzero for
#'   neighbours), an [spwt()] list or an spdep `listw` object.
#' @param e `NULL` or the exposures: positive numbers, one per area.
#' @param nsamp,burn,thin Draws kept, sweeps discarded first, and the
#'   thinning.
#' @param seed The seed of the chain.
#' @param a0,b0 The shape and rate of the gamma priors of the precisions.
#' @param level The level of the posterior intervals.
#' @return A list of class `plncar`: `coef` (a data frame: `term`, `mean`,
#'   `sd`, `lo`, `hi`, and `rr = exp(mean)`), `rr` (the area relative
#'   risks: `mean`, `sd`, `lo`, `hi`), `tau` (the two precisions), `draws`
#'   (the kept draws of the coefficients), `dic` (`dic`, `pd`, `dbar`),
#'   `acc` (acceptance rates of the coefficients, the lognormal and the CAR
#'   effects), `nsamp`.
#' @references Levine, N. (2015). *CrimeStat IV: A Spatial Statistics
#'   Program for the Analysis of Crime Incident Locations*, version 4.02,
#'   ch. 17 and 19. Ned Levine & Associates, Houston, and the National
#'   Institute of Justice, Washington, DC.
#'
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*, ch. 7 and 9. Elsevier, Amsterdam.
#'
#'   Besag, J., York, J. and Mollie, A. (1991). Bayesian image restoration,
#'   with two applications in spatial statistics. *Annals of the Institute
#'   of Statistical Mathematics*, 43(1), 1-20. \doi{10.1007/BF00116466}
#'
#'   Spiegelhalter, D. J., Best, N. G., Carlin, B. P. and van der Linde, A.
#'   (2002). Bayesian measures of model complexity and fit. *Journal of
#'   the Royal Statistical Society, Series B*, 64(4), 583-639.
#'   \doi{10.1111/1467-9868.00353}
#' @seealso [bym2sc()], [nbreg()], [spwt()]
#' @examples
#' g <- expand.grid(r = 1:6, c = 1:6)
#' w <- as.matrix(dist(g)) == 1
#' set.seed(1)
#' x1 <- rnorm(36)
#' y <- rpois(36, 20 * exp(0.4 * x1 + 0.1 * g$r - 0.35))
#' f <- plncar(y, cbind(x1 = x1), w, nsamp = 500, burn = 500)
#' f$coef
#' @export
plncar <- function(y, x = NULL, w, e = NULL, nsamp = 2000, burn = 1000,
                   thin = 1, seed = 42, a0 = 1, b0 = 0.01, level = 0.95) {
  f <- "plncar"
  n <- length(y)
  X <- if (is.null(x)) matrix(0, n, 0) else as.matrix(x)
  if (!is.numeric(X)) .ckstop(f, "`x` must be numeric.")
  if (ncol(X) && is.null(colnames(X))) {
    colnames(X) <- paste0("x", seq_len(ncol(X)))
  }
  X <- cbind(`(Intercept)` = 1, X)
  storage.mode(X) <- "double"
  r <- .sv(f, list(y = y, x = X, e = e, w = .p4w(w, n, f), nsamp = nsamp,
                   burn = burn, thin = thin, seed = seed, a0 = a0, b0 = b0,
                   level = level), "spfit")
  cf <- as.data.frame(r$coef)
  r$coef <- data.frame(term = colnames(X), cf, rr = exp(cf$mean),
                       stringsAsFactors = FALSE)
  r$rr <- as.data.frame(r$rr)
  r$tau <- data.frame(par = c("tau_e", "tau_phi"), as.data.frame(r$tau))
  colnames(r$draws) <- colnames(X)
  names(r$dic) <- c("dic", "pd", "dbar")
  r
}

#' Neighbours as a binary matrix: from a matrix, an spwt() list or listw.
#' @noRd
.p4w <- function(w, n, fn) {
  if (inherits(w, "listw")) {
    m <- matrix(0, n, n)
    for (i in seq_len(n)) m[i, w$neighbours[[i]][w$neighbours[[i]] > 0]] <- 1
    return(m)
  }
  if (is.list(w) && all(c("i", "j") %in% names(w))) {
    m <- matrix(0, n, n)
    m[cbind(w$i, w$j)] <- 1
    return(m)
  }
  m <- as.matrix(w)
  if (!is.numeric(m) && !is.logical(m)) {
    .ckstop(fn, "`w` must be a matrix, an spwt() list or a listw object.")
  }
  m <- (m != 0) * 1
  diag(m) <- 0
  m
}
