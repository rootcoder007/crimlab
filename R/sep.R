#' Bayes outbreak detection
#'
#' The Bayes detector of `surveillance::algo.bayes()` (Riebler 2004;
#' Hoehle 2007) for a series of counts: at each time `t` the reference counts
#' are the `w` before it (`acty = TRUE`) and, in each of the `b` years before,
#' the `2 w + 1` counts around the same time of year (`freq` counts per
#' year); missing counts are left out. With \eqn{s} their sum and \eqn{n}
#' their number, the posterior predictive distribution of the count
#' \eqn{x_t} under a Poisson model with the Jeffreys prior is
#' \deqn{x_t \sim \mathrm{NegBin}\left(\mathrm{size} = s + \tfrac12,\;
#'   \mathrm{prob} = \frac{n}{n + 1}\right),}{x_t ~ NegBin(size = s + 1/2,
#'   prob = n / (n + 1)),}
#' as [stats::qnbinom()] names its parameters; its \eqn{1 - \alpha}{1 -
#' alpha} quantile is the upper bound `ub` (the smallest count whose
#' predictive distribution function is at least \eqn{1 - \alpha}{1 -
#' alpha}), and a count strictly above it raises an alarm:
#' \eqn{\mathrm{alarm}_t = 1\{x_t > \mathrm{ub}\}}{alarm_t = [x_t > ub]},
#' so a count equal to `ub` raises none. This is the rule of the code of
#' `surveillance::algo.bayes()`; Hoehle (2007, sec. 3.1) and the package
#' manual write the rule as \eqn{x_t \ge \mathrm{ub}}{x_t >= ub}, which
#' alarms at equality as well. Notation: counts
#' \eqn{x_1, \dots, x_n}{x_1, ..., x_n}, \eqn{f} = `freq`; the reference
#' set of \eqn{t} is \eqn{\{t - w, \dots, t - 1\}}{{t - w, ..., t - 1}}
#' (with `acty`) and \eqn{\{t - i f - w, \dots, t - i f + w\}}{{t - i f
#' - w, ..., t - i f + w}}, \eqn{i = 1, \dots, b}{i = 1, ..., b}.
#' Algorithm: one sum per time and the negative binomial quantile, no
#' iteration; a time whose reference set is empty or runs before the
#' series is refused. Assumptions: the reference counts are Poisson with
#' the same mean as \eqn{x_t} (no trend, no outbreak in the past
#' windows); a trend or a past outbreak raises the bound.
#' An alarm says the count is unusual against its own past, a
#' reason to look at the records, not evidence of a cause. The series may
#' be calls for service, emergency visits or reported crimes of one kind.
#'
#' @param x The counts: numbers from 0, `NA` for a missing count.
#' @param freq The counts per year: one whole number from 1 (52 for weeks).
#'   Default 52.
#' @param b The number of past years: one whole number from 0 (default 0).
#' @param w The half-width of the window: one whole number from 0 (default 6).
#' @param acty `TRUE` to use the `w` counts just before `t` (default `TRUE`).
#' @param alpha The level: one number strictly between 0 and 1 (default 0.05).
#' @param at `NULL` for every time from `b freq + w + 1` on, or the times
#'   to evaluate (from 1).
#' @return A data frame with one row per time: `t`, `ub` (the upper bound)
#'   and `alarm` (`NA` where the count is missing).
#' @references Hoehle, M. (2007). surveillance: an R package for the
#'   monitoring of infectious diseases. *Computational Statistics*, 22(4),
#'   571-582, section 3.1. \doi{10.1007/s00180-007-0074-8}
#'
#'   Riebler, A. (2004). *Empirischer Vergleich von statistischen Methoden
#'   zur Ausbruchserkennung bei Surveillance Daten*. Bachelor's thesis,
#'   Department of Statistics, University of Munich. Not publicly
#'   available; cited as in Hoehle (2007, ref. 18), the surveillance
#'   package manual (`algo.bayes`, Source) and Salmon, Schumacher and
#'   Hoehle (2016, Table 1).
#'
#'   Salmon, M., Schumacher, D. and Hoehle, M. (2016). Monitoring count
#'   time series in R: aberration detection in public health
#'   surveillance. *Journal of Statistical Software*, 70(10).
#'   \doi{10.18637/jss.v070.i10}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' bayout(c(3, 5, 2, 4, 6, 3, 4, 12), w = 6, at = 8)
#' @family spatial epidemiology
#' @export
bayout <- function(
  x,
  freq = 52,
  b = 0,
  w = 6,
  acty = TRUE,
  alpha = 0.05,
  at = NULL
) {
  .Call(C_clab_r_bayout, x, freq, b, w, acty, alpha, at)
}

#' Exposure within a buffer
#'
#' For each receptor (a home, a school), the number of sources (bars,
#' polluting sites, hot spots) within distance `r`, their summed weights
#' and the distance to the nearest: the buffer measure of exposure
#' assessment. Distances are planar, or great-circle metres when `lonlat =
#' TRUE` (the coordinates then longitude and latitude in degrees).
#'
#' @details
#' For receptor \eqn{i} and sources \eqn{j = 1, \dots, m}{j = 1, ..., m}
#' with weights \eqn{w_j} and distance \eqn{d_{ij}},
#' \deqn{\mathrm{count}_i = \sum_j \mathbf{1}\{d_{ij} \le r\}, \quad
#' \mathrm{wsum}_i = \sum_j w_j \mathbf{1}\{d_{ij} \le r\}, \quad
#' \mathrm{near}_i = \min_j d_{ij},}{count_i = #{j : d_ij <= r}, wsum_i
#' = sum_j w_j [d_ij <= r], near_i = min_j d_ij,}
#' \eqn{d_{ij}} Euclidean, or with `lonlat = TRUE` the haversine distance
#' on a sphere of radius \eqn{R = 6371008.8}{R = 6371008.8} m,
#' \eqn{d = 2R \arcsin\sqrt{\sin^2(\Delta\varphi/2) + \cos\varphi_1
#' \cos\varphi_2 \sin^2(\Delta\lambda/2)}}{d = 2 R asin(sqrt(sin^2(dphi /
#' 2) + cos(phi1) cos(phi2) sin^2(dlambda / 2)))} (latitudes
#' \eqn{\varphi}{phi}, longitudes \eqn{\lambda}{lambda} in radians). A
#' source at exactly \eqn{r} counts. This is a crude exposure measure: it
#' ignores the distance within the buffer (see the kernel measures of the
#' same family) and the time spent at the receptor. \eqn{O(nm)}{O(n m)}.
#' Notation: receptors \eqn{i = 1, \dots, n}{i = 1, ..., n}, sources
#' \eqn{j}. Algorithm: every pair once, no index, no iteration.
#' Assumptions: exposure is where the receptor is, and every source
#' within \eqn{r} acts alike.
#'
#' @inheritParams cgstat
#' @param src The sources: a matrix or data frame of two coordinate
#'   columns, as `x`.
#' @param r The radius: one number from 0, in the unit of the coordinates
#'   (metres when `lonlat = TRUE`).
#' @param w `NULL` for a weight of 1 per source, or one weight from 0 per
#'   source.
#' @param lonlat `TRUE` when the receptors and sources are longitude and
#'   latitude in degrees (default `FALSE`).
#' @return A data frame with one row per receptor: `count`, `wsum` and
#'   `near`.
#' @references Nuckols, J. R., Ward, M. H. and Jarup, L. (2004). Using
#'   geographic information systems for exposure assessment in
#'   environmental epidemiology studies. *Environmental Health
#'   Perspectives*, 112(9), 1007-1015. \doi{10.1289/ehp.6738}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' rec <- cbind(x = c(0, 1, 5), y = c(0, 1, 5))
#' src <- cbind(x = c(0.5, 4), y = c(0.5, 4))
#' bufexp(rec, src = src, r = 1.5)
#' @family spatial epidemiology
#' @export
bufexp <- function(x, y = NULL, src, r, w = NULL, lonlat = FALSE) {
  .Call(C_clab_r_bufexp, x, y, src, r, w, lonlat)
}

#' Exposure by kernel
#'
#' The kernel-weighted density of sources at each receptor,
#' \deqn{\lambda_i = \frac{1}{h^2} \sum_j w_j K\left(\frac{d_{ij}}{h}
#'   \right),}{lambda_i = sum_j w_j K(d_ij / h) / h^2,}
#' \eqn{d_{ij}}{d_ij} the planar distance from receptor \eqn{i} to source
#' \eqn{j} and \eqn{w_j} its weight (1 without `w`), with the bivariate
#' normal kernel \eqn{K(u) = e^{-u^2/2} / (2\pi)}{K(u) = exp(-u^2 / 2) / (2
#' pi)} or the quartic kernel \eqn{K(u) = \frac{3}{\pi} (1 -
#' u^2)^2}{K(u) = 3 / pi (1 - u^2)^2} for \eqn{u < 1}, 0 beyond (Bailey
#' and Gatrell 1995). Planar coordinates. Notation as in [bufexp()];
#' algorithm: every pair once, \eqn{O(n m)}{O(n m)}, closed form;
#' assumptions: exposure falls off with distance as the kernel says, the
#' same in every direction.
#'
#' @inheritParams bufexp
#' @param h The bandwidth: one positive number.
#' @param kern `"gaussian"` or `"quartic"` (default `"gaussian"`).
#' @return A numeric vector, one value per receptor.
#' @references Bailey, T. C. and Gatrell, A. C. (1995). *Interactive Spatial
#'   Data Analysis*. Longman, Harlow.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' kerexp(rbind(c(0.2, 0.3)), src = rbind(c(0.25, 0.35), c(0.6, 0.8)),
#'        h = 0.5, kern = "quartic")
#' @family spatial epidemiology
#' @export
kerexp <- function(x, y = NULL, src, h, w = NULL, kern = "gaussian") {
  .Call(C_clab_r_kerexp, x, y, src, h, w, kern)
}

#' The Leroux precision matrix
#'
#' The precision of the area effects in the model of Leroux, Lei and
#' Breslow (2000),
#' \deqn{\tau \left(\rho Q + (1 - \rho) I\right), \qquad Q = D - W,}{tau
#'   (rho Q + (1 - rho) I), Q = D - W,}
#' with \eqn{W} the neighbour weights, \eqn{D} the diagonal of their row
#' sums and \eqn{Q} the Laplacian: independent effects at `rho = 0`,
#' the intrinsic conditional autoregression at `rho = 1`. Notation:
#' areas \eqn{i, j = 1, \dots, n}{i, j = 1, ..., n}, \eqn{W = (w_{ij})},
#' \eqn{D = \mathrm{diag}(\sum_j w_{ij})}{D = diag(rowSums(W))}.
#' Algorithm: the dense matrix written out, \eqn{O(n^2)}{O(n^2)}.
#' Assumptions: symmetric weights (the Laplacian is then positive
#' semi-definite and the precision positive definite for `rho < 1`).
#'
#' @param w The neighbours: [spwt()]'s list, an spdep `listw` or an
#'   `n x n` matrix of weights from 0 (its non-zero entries off the diagonal).
#' @param rho The spatial parameter: one number from 0 to 1.
#' @param tau The precision: one positive number (default 1).
#' @return The `n x n` precision matrix.
#' @references Leroux, B. G., Lei, X. and Breslow, N. (2000). Estimation of
#'   disease rates in small areas: a new mixed model for spatial
#'   dependence. In M. E. Halloran and D. Berry (eds), *Statistical Models
#'   in Epidemiology, the Environment, and Clinical Trials*, 179-191.
#'   Springer, New York. \doi{10.1007/978-1-4612-1284-3_4}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lerprc(rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0)), 0.5, 2)
#' @family spatial epidemiology
#' @export
lerprc <- function(w, rho, tau = 1) {
  .Call(C_clab_r_lerprc, w, rho, tau)
}

#' The BYM2 area structure
#'
#' The scaled structure of the BYM2 model of Riebler et al. (2016), the
#' reparametrised model of Besag, York and Mollie (1991): the generalised
#' inverse \eqn{G} of the Laplacian \eqn{Q = D - W} of the neighbour
#' weights (from its eigenvalues above `tol` times the largest), the
#' scaling factor
#' \eqn{s = \exp\left(\frac1n \sum_i \log G_{ii}\right)}{s = exp(mean(log
#' diag(G)))}, the geometric mean of the diagonal of \eqn{G}, so that the
#' structured effect has a generalised variance of 1, and the covariance
#' of the area effects
#' \deqn{\frac{1}{\tau}\left((1 - \phi) I + \phi \frac{G}{s}\right).}{((1 -
#'   phi) I + phi G / s) / tau.} The graph must be
#' connected and every area must have a neighbour. Notation as in
#' [lerprc()]. Algorithm: the eigen decomposition of \eqn{Q} by Jacobi
#' rotations, \eqn{G = \sum_{k: \lambda_k > \mathrm{tol}\,\lambda_{\max}}
#' \lambda_k^{-1} v_k v_k^\top}{G = sum over the eigenvalues above tol
#' times the largest of v_k v_k' / lambda_k}, \eqn{O(n^3)}{O(n^3)}.
#' Assumptions: symmetric weights of a connected graph (one zero
#' eigenvalue), for which the scaling makes priors comparable across graphs.
#'
#' @inheritParams lerprc
#' @param phi The share of the variance that is structured: one number from
#'   0 to 1 (default 0.5).
#' @param tol The relative eigenvalue tolerance: one number strictly
#'   between 0 and 1 (default 1e-10).
#' @return A list: `scale`, `ginv` and `cov`.
#' @references Riebler, A., Sorbye, S. H., Simpson, D. and Rue, H. (2016).
#'   An intuitive Bayesian spatial model for disease mapping that accounts
#'   for scaling. *Statistical Methods in Medical Research*, 25(4),
#'   1145-1165. \doi{10.1177/0962280216660421}
#'
#'   Besag, J., York, J. and Mollie, A. (1991). Bayesian image restoration,
#'   with two applications in spatial statistics. *Annals of the Institute
#'   of Statistical Mathematics*, 43(1), 1-20. \doi{10.1007/BF00116466}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' w <- rbind(c(0, 1, 1, 0), c(1, 0, 1, 0), c(1, 1, 0, 1), c(0, 0, 1, 0))
#' bym2sc(w, 2, 0.4)$scale
#' @family spatial epidemiology
#' @export
bym2sc <- function(w, tau = 1, phi = 0.5, tol = 1e-10) {
  .Call(C_clab_r_bym2sc, w, tau, phi, tol)
}

#' Ecological regression with expected counts
#'
#' Regression of area counts `y` on covariates with the offset `log(e)`, `e`
#' the expected counts (from indirect standardisation, say), so that the
#' coefficients act on the standardised ratio: Poisson by iteratively
#' reweighted least squares; negative binomial, alternating Newton steps on
#' the score of `theta` with reweighted fits of the coefficients; or
#' zero-inflated Poisson (Lambert 1992) by EM, the zero part logistic on an
#' intercept and the columns of `z`. With \eqn{e_i} the expected count of
#' area \eqn{i} and \eqn{x_i} its covariates (an intercept first),
#' \deqn{\log \mu_i = \log e_i + x_i^\top \beta,}{log mu_i = log e_i + x_i'
#'   beta,}
#' so that \eqn{e^{\beta_k}}{exp(beta_k)} multiplies the standardised
#' ratio \eqn{\mu_i / e_i}{mu_i / e_i} per unit of covariate \eqn{k}. The
#' negative
#' binomial has variance \eqn{\mu_i + \mu_i^2 / \theta}{mu_i + mu_i^2 /
#' theta}, as `MASS::glm.nb()` (whose estimates it reproduces); the
#' zero-inflated Poisson has
#' \eqn{P(Y_i = 0) = \pi_i + (1 - \pi_i) e^{-\mu_i}}{P(Y_i = 0) = pi_i + (1
#' - pi_i) exp(-mu_i)} with \eqn{\mathrm{logit}\, \pi_i = z_i^\top
#' \gamma}{logit pi_i = z_i' gamma} (`zcoef`). The coefficients describe
#' areas, not the people in them: reading them as effects on individuals
#' is the ecological fallacy.
#'
#' Notation: areas \eqn{i = 1, \dots, n}{i = 1, ..., n}, counts \eqn{y_i}.
#' Algorithm: as above, stopped when the change of \eqn{\theta}{theta}
#' or of the zero-inflated log-likelihood is below `tol` (relative), or
#' after `maxit` rounds. Assumptions: the counts are independent given
#' the covariates (no spatial dependence; [bym2sc()] and [lerprc()] give
#' the structures that model it), the expected counts known, the log
#' link correct.
#'
#' @param y The counts: numbers from 0.
#' @param e The expected counts: positive numbers, one per count.
#' @param x `NULL` (the default) for an intercept only, or the covariates:
#'   a numeric matrix (or vector) with one row per count. An intercept is
#'   added, so a column that does not vary is refused.
#' @param family `"poisson"`, `"negbin"` or `"zip"` (default `"poisson"`).
#' @param z For `"zip"`: `NULL` (the default) for a zero part on an
#'   intercept only, or the covariates of the zero part, as `x`.
#' @param tol The convergence tolerance of `theta` and of the zero-inflated
#'   log-likelihood: one number strictly between 0 and 1 (default 1e-12).
#' @param maxit The rounds: one whole number from 1 (default 500). The
#'   zero-inflated fit runs at most `20 * maxit` EM rounds.
#' @return A list of class `ecolrg`: `coef` (the intercept first), `theta`
#'   (negative binomial), `zcoef` (zero-inflated), `fitted` (the means of
#'   the count part) and `loglik`.
#' @references Lambert, D. (1992). Zero-inflated Poisson regression, with an
#'   application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
#'   \doi{10.2307/1269547}
#'
#'   Lawson, A. B. (2018). *Bayesian Disease Mapping: Hierarchical Modeling in
#'   Spatial Epidemiology*, third edition.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9781351271769}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated counts and expected counts
#' set.seed(1)
#' x <- rnorm(30)
#' e <- runif(30, 3, 8)
#' y <- rpois(30, e * exp(0.2 + 0.4 * x))
#' ecolrg(y, e, x)
#' @family spatial epidemiology
#' @export
ecolrg <- function(
  y,
  e,
  x = NULL,
  family = "poisson",
  z = NULL,
  tol = 1e-12,
  maxit = 500
) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  if (is.data.frame(z)) {
    z <- as.matrix(z)
  }
  .Call(C_clab_r_ecolrg, y, e, x, family, z, tol, maxit)
}

#' @export
print.ecolrg <- function(x, ...) {
  cat(
    "ecolrg: ",
    length(x[["fitted"]]),
    " counts, log-likelihood ",
    format(signif(x[["loglik"]], 6)),
    "\n",
    sep = ""
  )
  print(x[["coef"]])
  invisible(x)
}

#' The spatial encoding of graph attention
#'
#' Turns a matrix of hop distances between the nodes of a network (areas,
#' places, people) into the bias that Graphormer (Ying et al. 2021) adds to
#' the attention logits: a learnable value per distance, `b[d + 1]` (the
#' last for every larger distance), and `ub` for pairs that cannot reach
#' each other (distance `-1`). A bias inside the softmax keeps distant
#' nodes reachable but discouraged.
#'
#' @details
#' With \eqn{b = (b_0, \dots, b_{K-1})}{b = (b_0, ..., b_(K-1))} (`b[1]`
#' is \eqn{b_0}), the result is
#' \deqn{B_{ij} = \begin{cases} u_b & d_{ij} = -1 \\ b_{\min(d_{ij}, K -
#' 1)} & d_{ij} \ge 0, \end{cases}}{B_ij = ub if d_ij = -1, else
#' b[min(d_ij, K - 1) + 1],}
#' a lookup: no parameter is learned here (in a model the \eqn{b_k} are
#' trained with the network). In Graphormer the attention of node
#' \eqn{i} to \eqn{j} is \eqn{\mathrm{softmax}_j(q_i^\top k_j / \sqrt{d_k} +
#' B_{ij})}{softmax_j(q_i'k_j / sqrt(d_k) + B_ij)}. Notation: nodes
#' \eqn{i, j}, \eqn{d_{ij}}{d_ij} the hop distance, \eqn{K} the length of
#' `b`, \eqn{u_b} = `ub`. Algorithm: one lookup per entry, \eqn{O(n^2)}.
#' Assumptions: none; the distances are taken as given (the table is a
#' learned quantity in a model, not estimated here).
#'
#' @param d The hop distances: a matrix of whole numbers from 0, `-1` for
#'   an unreachable pair.
#' @param b The bias table, indexed by distance from 0.
#' @param ub The bias of an unreachable pair: one number (default -10).
#' @return A list: `bias` (a matrix the shape of `d`) and `ub`.
#' @references Ying, C., Cai, T., Luo, S., Zheng, S., Ke, G., He, D.,
#'   Shen, Y. and Liu, T.-Y. (2021). Do transformers really perform badly
#'   for graph representation? *Advances in Neural Information Processing
#'   Systems*, 34, 28877-28888. \doi{10.48550/arXiv.2106.05234}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- rbind(c(0, 1, 2), c(1, 0, -1), c(2, -1, 0))
#' spbias(d, b = c(1, 0.5, 0.25))
#' @family spatial epidemiology
#' @export
spbias <- function(d, b, ub = -10) {
  .Call(C_clab_r_spbias, d, b, ub)
}

#' The metapopulation SIR model
#'
#' The deterministic SIR model on patches (Keeling and Rohani 2008, sec.
#' 7.3). With \eqn{S_i}, \eqn{I_i}, \eqn{R_i} and \eqn{N_i} the
#' susceptible, infected, recovered and population of patch \eqn{i},
#' \deqn{\frac{dS_i}{dt} = -\lambda_i S_i, \quad \frac{dI_i}{dt} =
#'   \lambda_i S_i - \gamma I_i, \quad \frac{dR_i}{dt} = \gamma I_i, \quad
#'   \lambda_i = \beta \sum_j C_{ij} \frac{I_j}{N_j},}{dS_i/dt = -lambda_i
#'   S_i, dI_i/dt = lambda_i S_i - gamma I_i, dR_i/dt = gamma I_i,
#'   lambda_i = beta sum_j C_ij I_j / N_j,}
#' with the coupling \eqn{C = (1 - \kappa) I + \kappa \tilde W}{C = (1 -
#' kappa) I + kappa W~}, \eqn{\tilde W}{W~} the row-standardised neighbour
#' weights, so that a share \eqn{\kappa}{kappa} of the pressure comes from
#' neighbours; \eqn{R_0 = \beta / \gamma}{R0 = beta / gamma}. Integrated
#' by the classical fourth-order Runge-Kutta method in steps of `dt`. The
#' same equations describe the spread of an outbreak of violence between
#' neighbourhoods in contagion models. Notation: patches \eqn{i, j},
#' times \eqn{t = 0, \delta t, \dots}{t = 0, dt, ...} up to `tmax`.
#' Algorithm: \eqn{\lceil t_{\max} / \delta t \rceil}{ceiling(tmax / dt)}
#' fixed Runge-Kutta steps, no step control, \eqn{O(\text{steps} \cdot
#' n^2)}{O(steps n^2)}; `attack` is taken at the last time. Assumptions:
#' closed, well-mixed patches of constant size, homogeneous rates, the
#' coupling as above; a deterministic model, with no chance extinction
#' of a small outbreak.
#'
#' @param i0 The infected at time 0, one number from 0 per patch.
#' @param w `NULL` for isolated patches, or the neighbours, as in [lerprc()].
#' @param pop `NULL` for 1000 per patch, or the populations (positive, at
#'   least `i0`).
#' @param beta,gamma The transmission and recovery rates: numbers from 0
#'   (defaults 0.5 and 0.2).
#' @param kappa The share of the pressure from neighbours: from 0 to 1
#'   (default 0.1).
#' @param tmax,dt The horizon and the step: positive; at most 1e6 steps
#'   (defaults 100 and 0.1).
#' @return A list of class `spsir`: `attack` (the final attack rate, `sum
#'   R / sum N`), `r0` (`beta / gamma`), `t` (the times) and `S`, `I`, `R`
#'   (matrices: a row per time, a column per patch).
#' @references Keeling, M. J. and Rohani, P. (2008). *Modeling Infectious
#'   Diseases in Humans and Animals*. Princeton University Press,
#'   Princeton. \doi{10.1515/9781400841035}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' w <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
#' spsir(c(10, 0, 0), w, rep(1000, 3), beta = 0.6, gamma = 0.2,
#'       tmax = 60, dt = 0.5)
#' @family spatial epidemiology
#' @export
spsir <- function(
  i0,
  w = NULL,
  pop = NULL,
  beta = 0.5,
  gamma = 0.2,
  kappa = 0.1,
  tmax = 100,
  dt = 0.1
) {
  .Call(C_clab_r_spsir, i0, w, pop, beta, gamma, kappa, tmax, dt)
}

#' @export
print.spsir <- function(x, ...) {
  cat(
    "spsir: ",
    ncol(x[["S"]]),
    " patches to time ",
    format(x[["t"]][length(x[["t"]])]),
    ", attack rate ",
    format(signif(x[["attack"]], 4)),
    ", R0 ",
    format(signif(x[["r0"]], 4)),
    "\n",
    sep = ""
  )
  invisible(x)
}

#' Spatial frailty and cure models
#'
#' `sfrail()` fits the Weibull proportional hazards model with log-frailties
#' of the areas under an intrinsic conditional autoregression (Banerjee,
#' Wall and Carlin 2003), for subject \eqn{i} in area \eqn{a(i)},
#' \deqn{h_i(t) = \rho t^{\rho - 1} \exp(x_i^\top \beta + u_{a(i)});}{h_i(t)
#'   = rho t^(rho - 1) exp(x_i' beta + u_a(i));}
#' `sfcure()` the promotion-time cure model (Chen, Ibrahim and Sinha 1999),
#' \deqn{S_i(t) = \exp\left(-\theta_i \left(1 - e^{-G(t)}\right)\right),
#'   \quad \theta_i = \exp(x_i^\top \beta + u_{a(i)}), \quad G(t) = \exp(c
#'   + \rho \log t),}{S_i(t) = exp(-theta_i (1 - exp(-G(t)))), theta_i =
#'   exp(x_i' beta + u_a(i)), G(t) = exp(c + rho log t),}
#' whose cure fraction is \eqn{e^{-\theta_i}}{exp(-theta_i)}. With
#' \eqn{d_i} the event indicator and \eqn{\eta_i = x_i^\top \beta +
#' u_{a(i)}}{eta_i = x_i' beta + u_a(i)}, the log-likelihoods are
#' \deqn{\ell = \sum_i d_i \{\log\rho + (\rho - 1) \log t_i + \eta_i\} -
#'   t_i^\rho e^{\eta_i}}{l = sum_i d_i (log rho + (rho - 1) log t_i +
#'   eta_i) - t_i^rho exp(eta_i)}
#' for `sfrail()` and
#' \deqn{\ell = \sum_i d_i \{\eta_i + \log\rho + c + (\rho - 1) \log t_i -
#'   G(t_i)\} - e^{\eta_i} \{1 - e^{-G(t_i)}\}}{l = sum_i d_i (eta_i + log
#'   rho + c + (rho - 1) log t_i - G(t_i)) - exp(eta_i) (1 - exp(-G(t_i)))}
#' for `sfcure()` (the log of the population density \eqn{\theta_i f(t)
#' S_i(t)}{theta_i f(t) S_i(t)} for an event and of \eqn{S_i(t)} for a
#' censored time, \eqn{f} the Weibull density of \eqn{1 - e^{-G}}{1 -
#' exp(-G)}). There is no intercept: the area effects \eqn{u} hold the
#' level. Both maximise the penalised log-likelihood \eqn{\ell(\beta, \rho,
#' u) - \tau u^\top Q u / 2}{l(beta, rho, u) - tau u'Qu / 2}, with \eqn{Q
#' = \mathrm{diag}(W \mathbf{1}) - W}{Q = diag(rowSums(W)) - W} the
#' Laplacian of the neighbour weights \eqn{W}, over \eqn{(\log\rho, c,
#' \beta, u)}{(log rho, c, beta, u)} (\eqn{c} for `sfcure()` only), by
#' Newton-Raphson from 0 on the analytic gradient with a Hessian by central
#' differences, the step halved while the objective falls, until a step is below
#' `tol` (200 iterations at most). The standard errors come from the last
#' Hessian; the first is that of the log shape.
#'
#' Notation: subjects \eqn{i} with times \eqn{t_i}, events \eqn{d_i},
#' covariates \eqn{x_i}; areas \eqn{a = 1, \dots, A}{a = 1, ..., A} with
#' effects \eqn{u_a}; \eqn{\tau}{tau} fixed, not estimated. Assumptions:
#' independent censoring given the covariates and the area; the Weibull
#' (or promotion-time) form correct; the area effects smooth over
#' neighbours as the intrinsic prior says. The standard errors are those
#' of the penalised fit (a Laplace-type approximation), conditional on
#' \eqn{\tau}{tau}; the model is not fitted by MCMC.
#'
#' @param time The times: positive numbers.
#' @param event The events: 1 (or `TRUE`) for a failure, 0 for a censored time.
#' @param x `NULL` (the default) for none, the area effects alone, or the
#'   covariates (no intercept: the area effects hold the level), a numeric
#'   matrix (or vector) with one row per subject.
#' @param reg The area of each subject: whole numbers from 1 to the number
#'   of areas of `w`.
#' @inheritParams lerprc
#' @param tau The precision of the area effects: one number from 0 (default 1).
#' @param tol The convergence tolerance: one number strictly between 0 and
#'   1 (default 1e-10).
#' @return For `sfrail()`, a list of class `sfrail`: `pll` (the penalised
#'   log-likelihood), `shape`, `coef`, `frail`, `se`, `iter`, `tau`. For
#'   `sfcure()`, of class `sfcure`: `pll`, `shape`, `lscale`, `coef`,
#'   `effect`, `se`, `cure` (each subject's cure fraction), `iter`, `tau`.
#'   [summary()] gives the table of estimates.
#' @references Banerjee, S., Wall, M. M. and Carlin, B. P. (2003). Frailty
#'   modeling for spatially correlated survival data, with application to
#'   infant mortality in Minnesota. *Biostatistics*, 4(1), 123-142.
#'   \doi{10.1093/biostatistics/4.1.123}
#'
#'   Chen, M.-H., Ibrahim, J. G. and Sinha, D. (1999). A new Bayesian model
#'   for survival data with a surviving fraction. *Journal of the American
#'   Statistical Association*, 94(447), 909-919.
#'   \doi{10.1080/01621459.1999.10474196}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # simulated survival times in three areas
#' w <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
#' i <- 0:29
#' x <- sin(i)
#' t <- 0.5 + ((i * 7) %% 11) / 5 * exp(-0.5 * x - 0.3 * (i %% 3))
#' f <- sfrail(t, as.numeric(i %% 5 != 0), x, i %% 3 + 1, w)
#' f
#' summary(f)
#' @family spatial epidemiology
#' @export
sfrail <- function(time, event, x = NULL, reg, w, tau = 1, tol = 1e-10) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  .Call(C_clab_r_sfrail, time, event, x, reg, w, tau, tol)
}

#' @rdname sfrail
#' @export
sfcure <- function(time, event, x = NULL, reg, w, tau = 1, tol = 1e-10) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  .Call(C_clab_r_sfcure, time, event, x, reg, w, tau, tol)
}

#' @export
print.sfrail <- function(x, ...) {
  cat(
    "sfrail: Weibull frailty model, shape ",
    format(signif(x[["shape"]], 4)),
    ", penalised log-likelihood ",
    format(signif(x[["pll"]], 6)),
    "\n",
    sep = ""
  )
  print(c(x[["coef"]], x[["frail"]]))
  invisible(x)
}

#' @export
summary.sfrail <- function(object, ...) {
  b <- c(log(object[["shape"]]), object[["coef"]], object[["frail"]])
  data.frame(
    term = .sfnames(object, "logshape", "frail"),
    est = b,
    se = object[["se"]],
    z = b / object[["se"]]
  )
}

#' @export
print.sfcure <- function(x, ...) {
  cat(
    "sfcure: promotion-time cure model, shape ",
    format(signif(x[["shape"]], 4)),
    ", penalised log-likelihood ",
    format(signif(x[["pll"]], 6)),
    "\n",
    sep = ""
  )
  print(summary(x[["cure"]]))
  invisible(x)
}

#' @export
summary.sfcure <- function(object, ...) {
  b <- c(
    log(object[["shape"]]),
    object[["lscale"]],
    object[["coef"]],
    object[["effect"]]
  )
  data.frame(
    term = c("logshape", .sfnames(object, "lscale", "effect")),
    est = b,
    se = object[["se"]],
    z = b / object[["se"]]
  )
}

#' Eigenvector spatial filtering
#'
#' Adds Moran eigenvectors of the neighbour weights to the regression of
#' `v` on an intercept and `x` by forward selection, so that the residuals
#' lose their spatial autocorrelation (Griffith 2003; Tiefelsdorf and
#' Griffith 2007). The Moran eigenvectors are the eigenvectors of the
#' symmetrised weights \eqn{(W + W^\top) / 2}{(W + W') / 2} orthogonal to
#' the constant (computed in the Helmert basis), each with Moran's I
#' \eqn{(n / S_0) \lambda_k}{(n / S0) lambda_k}, \eqn{\lambda_k}{lambda_k} its
#' eigenvalue and \eqn{S_0} the sum of the weights; the candidates are
#' those with Moran's I above \eqn{-1 / (n - 1)} (`"positive"`,
#' the usual choice), below it, or all. Selection by `method`: `"moran"`
#' takes the vector that most reduces the absolute residual Moran's I until
#' it is below `tol`; `"aic"` and `"press"` (the leave-one-out prediction
#' error) while they fall; `"r2"` while R-squared rises by `tol` or more.
#' At least two residual degrees of freedom are kept.
#'
#' Notation: areas \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{H} the
#' \eqn{n \times (n - 1)}{n x (n - 1)} Helmert basis orthogonal to
#' \eqn{\mathbf{1}}{1}, \eqn{e_k = H v_k}{e_k = H v_k} with \eqn{v_k} an
#' eigenvector of \eqn{H^\top \{(W + W^\top)/2\} H}{H' ((W + W') / 2)
#' H}. Algorithm: one symmetric eigen decomposition (\eqn{O(n^3)}), then
#' greedy forward selection, each step refitting least squares on every
#' remaining candidate. Assumptions: a linear model with independent
#' errors once the filter is in; the selected vectors are treated as
#' fixed, so the standard errors after selection are optimistic.
#'
#' @param v The outcome: finite numbers, one per area, not all the same.
#' @param w The neighbours, as in [lerprc()], for as many areas as `v`.
#' @param x `NULL` (the default) for an intercept only, or covariates: a
#'   numeric matrix (or vector) with one row per area. An intercept is
#'   added, so a column that does not vary is refused.
#' @param method `"moran"`, `"aic"`, `"press"` or `"r2"` (default `"moran"`).
#' @param cand `"positive"`, `"negative"` or `"all"` (default `"positive"`).
#' @param tol The stopping tolerance of `"moran"` and `"r2"`: one positive
#'   number (default 0.1). `"aic"` and `"press"` do not use it.
#' @param maxv `NULL` (the default) for no limit other than the two
#'   residual degrees of freedom kept, or the largest number of vectors.
#' @return A list of class `evfilt`: `sel` (the selected eigenvectors in
#'   the order they were added, numbered by decreasing eigenvalue), `coef`
#'   (the intercept, `x`, then the vectors), `imoran`
#'   (the residual Moran's I), `aic`, `r2`, `fr2` (the gain in R-squared
#'   from the filter), `resid` and `mi` (the Moran's I of every eigenvector).
#' @references Griffith, D. A. (2003). *Spatial Autocorrelation and Spatial
#'   Filtering*. Springer, Berlin. \doi{10.1007/978-3-540-24806-4}
#'
#'   Tiefelsdorf, M. and Griffith, D. A. (2007). Semiparametric filtering of
#'   spatial autocorrelation: the eigenvector approach. *Environment and
#'   Planning A*, 39(5), 1193-1221. \doi{10.1068/a37378}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' w <- 1 * (abs(outer(1:8, 1:8, "-")) == 1)
#' v <- c(1, 2, 2.5, 4, 3.5, 3, 1.5, 1)
#' evfilt(v, w, method = "aic")
#' @family spatial epidemiology
#' @export
evfilt <- function(
  v,
  w,
  x = NULL,
  method = "moran",
  cand = "positive",
  tol = 0.1,
  maxv = NULL
) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  .Call(C_clab_r_evfilt, v, w, x, method, cand, tol, maxv)
}

#' @export
print.evfilt <- function(x, ...) {
  cat(
    "evfilt: ",
    length(x[["sel"]]),
    " eigenvectors selected, residual ",
    "Moran's I ",
    format(signif(x[["imoran"]], 4)),
    ", R-squared ",
    format(signif(x[["r2"]], 4)),
    "\n",
    sep = ""
  )
  invisible(x)
}

#' The names of the parameters of a fit: `a`, then x1, x2 and so on, then `b`
#'   numbered.
#' @noRd
.sfnames <- function(x, a, b) {
  c(
    a,
    if (length(x[["coef"]])) paste0("x", seq_along(x[["coef"]])),
    paste0(b, seq_along(x[[b]]))
  )
}
