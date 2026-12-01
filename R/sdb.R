#' Hot-spot dynamics: the Short-D'Orsogna-Brantingham model
#'
#' Simulates the model of residential burglary of Short et al. (2008) on
#' an `n` by `n` grid of houses that wraps at its edges, so that
#' burglaries draw further burglaries (repeat and near-repeat
#' victimisation). Each site \eqn{s} has an attractiveness \eqn{A_s = a_0
#' + B_s}{A_s = a0 + B_s}, with \eqn{B_s} the dynamic part `b`.
#'
#' In the `"agent"` model each offender at \eqn{s} (`rho`, whole numbers
#' per site) burgles with probability \eqn{1 - e^{-A_s \delta t}}{1 -
#' exp(-A_s dt)} and leaves, or else moves to one of the four neighbours
#' \eqn{s'} with probability \eqn{A_{s'} / \sum_{s'' \sim s}
#' A_{s''}}{A_s' / sum of the neighbours' A}. Then, with \eqn{E_s} the
#' burglaries at \eqn{s} in the step,
#' \deqn{B_s \leftarrow \Big\{(1 - \eta) B_s + \frac{\eta}{4} \sum_{s' \sim
#'   s} B_{s'}\Big\} (1 - \omega\, \delta t) + \theta E_s,}{B_s <- ((1 - eta)
#'   B_s + eta / 4 sum of the neighbours' B) (1 - omega dt) + theta E_s,}
#' and new offenders arrive at each site as a Poisson count of mean
#' \eqn{\gamma\, \delta t}{gam dt}.
#'
#' In the `"pde"` model the densities follow the continuum limit
#' \deqn{\partial_t B = \frac{\eta D}{z} \Delta B - \omega B + \epsilon D
#'   \rho A, \qquad \partial_t \rho = \frac{D}{z} \Big\{\Delta \rho - 2
#'   \nabla \cdot \Big(\frac{\rho}{A} \nabla A\Big)\Big\} - \rho A +
#'   \gamma,}{dB/dt = (eta D / z) Lap(B) - omega B + eps D rho A, drho/dt =
#'   (D / z)(Lap(rho) - 2 div(rho grad(A) / A)) - rho A + gam,}
#' with \eqn{D} = `dif`, \eqn{\epsilon}{eps} = `eps`, \eqn{\Delta}{Lap} the
#' five-point Laplacian on a grid of spacing `dx` and explicit Euler steps;
#' `sup` marks sites where policing suppresses crime (the crime rate
#' \eqn{\rho A}{rho A} is 0 there). The step must satisfy
#' \eqn{\delta t \le z\, \delta x^2 / (4 D \max(1, \eta))}{dt <= z dx^2 / (4
#' dif max(1, eta))}. `tot` is the burglaries at each site (`"agent"`) or
#' \eqn{\sum_t \rho A\, \delta t}{sum of rho A dt} (`"pde"`).
#'
#' Notation: sites \eqn{s} of the \eqn{n \times n}{n x n} torus
#' (column-major), \eqn{s' \sim s}{s' ~ s} its four neighbours,
#' \eqn{\rho_s}{rho_s} the offenders, \eqn{\delta t}{dt} = `dt`.
#' Algorithm (`"agent"`): each step computes \eqn{A} from \eqn{B},
#' visits the sites in order and each offender in turn (one uniform for
#' the burglary, a second for the move, from one xorshift64* stream at
#' `seed`), then updates every \eqn{B_s} from the old values (a Jacobi
#' step), and sets \eqn{\rho_s}{rho_s} to the arrivals by moves plus a Poisson
#' draw; offenders who burgled leave. \eqn{O(n^2 + \text{offenders})}{O(n^2
#' + offenders)} per step. Assumptions: the model's own (homogeneous
#' constants, nearest-neighbour moves, a torus without edges).
#'
#' The model is a stylised mechanism for how hot spots form; its constants
#' are not estimated from data, and a simulated hot spot is not a
#' forecast for a real place.
#'
#' Errors: constants outside the ranges below, or \eqn{\omega\, \delta t
#' > 1}{omega dt > 1}; `b`, `rho` or `sup` not `n` by `n`, or below 0;
#' for `"pde"`, a step too large for the bound above, or a field that goes
#' below 0 during the run (take a smaller `dt`).
#'
#' Started at the uniform steady state [sdbthr()] gives, the `"pde"`
#' model stays there; started near it, a mode grows or dies at the rate
#' [sdbthr()] predicts for its wavenumber. Without offenders the
#' attractiveness only decays: each step multiplies its largest value by
#' at most `1 - omega dt` (`proof("sdbsim")`) and its mean by exactly that.
#'
#' @param n The side of the grid: one whole number from 3 (at most 2000).
#' @param steps The number of steps: one whole number from 0 to 67108864 (2^26).
#' @param mode `"agent"` or `"pde"` (default `"agent"`).
#' @param a0 The static attractiveness: one positive number (default `1/30`).
#' @param omega The decay rate of `b`: one number from 0 (`omega dt` at
#'   most 1). Default `1/15`.
#' @param eta The spread of `b` to neighbours: one number from 0 to 1
#'   (default 0.03).
#' @param gam The arrival rate of offenders per site: one number from 0
#'   (default 0.002).
#' @param theta The rise of `b` per burglary (`"agent"`): one number from
#'   0 (default 1).
#' @param dt The time step: one positive number; `NULL` for 1 (`"agent"`)
#'   or 0.01 (`"pde"`).
#' @param b,rho `NULL` or `n` by `n` matrices of numbers from 0: the
#'   starting attractiveness (0 by default) and offenders (`"agent"`:
#'   whole numbers, none by default; `"pde"`: a density, `gam / a0` by default).
#' @param dx,dif,eps,z The grid spacing, the offenders' diffusion, the
#'   rise of `b` per unit of crime and the lattice's neighbour count of
#'   the `"pde"` model: positive numbers (`eps` from 0). Defaults 1, 1, 1
#'   and 4.
#' @param sup `NULL` (the default: no site suppressed) or an `n` by `n`
#'   logical matrix of suppressed sites (`"pde"`).
#' @param seed `NULL` to draw the seed from R's generator, or one whole
#'   number from 0 (`"agent"`).
#' @return An object of class `sdbsim`, a list: `b` and `rho`, the fields
#'   at the end; `tot`, the burglaries at each site over the run (the
#'   integrated crime rate for `"pde"`); `burg` and `meanb`, the
#'   burglaries and the mean of `b` at each step; and `mode`.
#' @references
#'   Short, M. B., D'Orsogna, M. R., Pasour, V. B., Tita, G. E.,
#'   Brantingham, P. J., Bertozzi, A. L. and Chayes, L. B. (2008). A
#'   statistical model of criminal behavior. *Mathematical Models and
#'   Methods in Applied Sciences*, 18(supp01), 1249-1267.
#'   \doi{10.1142/S0218202508003029}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- sdbsim(20, 50, a0 = 1 / 30, omega = 1 / 15, eta = 0.03,
#'             gam = 0.02, theta = 0.5, seed = 1)
#' s
#' p <- sdbsim(16, 200, mode = "pde", eps = 2, dt = 0.05,
#'             rho = matrix(0.07, 16, 16))
#' range(p$b)
#' @export
sdbsim <- function(
  n,
  steps,
  mode = "agent",
  a0 = 1 / 30,
  omega = 1 / 15,
  eta = 0.03,
  gam = 0.002,
  theta = 1,
  dt = NULL,
  b = NULL,
  rho = NULL,
  dx = 1,
  dif = 1,
  eps = 1,
  z = 4,
  sup = NULL,
  seed = NULL
) {
  if (is.null(dt)) dt <- if (identical(mode, "pde")) 0.01 else 1
  .Call(C_clab_r_sdbsim, n, steps, mode, a0, omega, eta, gam, theta, dt, b,
        rho, dx, dif, eps, z, sup, seed)
}

#' @export
print.sdbsim <- function(x, ...) {
  k <- length(x[["burg"]])
  cat("sdbsim: ", x[["mode"]], " model, ", nrow(x[["b"]]), " x ",
      ncol(x[["b"]]), " grid, ", k, " steps; burglaries ",
      format(sum(x[["burg"]])), "; mean attractiveness at the end ",
      if (k) format(x[["meanb"]][k]) else format(mean(x[["b"]])), "\n",
      sep = "")
  invisible(x)
}

#' Hot-spot threshold of the Short-D'Orsogna-Brantingham model
#'
#' The continuum model of [sdbsim()] has one uniform steady state,
#' \deqn{\bar B = \frac{\epsilon D \gamma}{\omega}, \qquad \bar A = a_0 +
#'   \bar B, \qquad \bar\rho = \frac{\gamma}{\bar A}.}{Bbar = eps D gam /
#'   omega, Abar = a0 + Bbar, rhobar = gam / Abar.}
#' Linearised about it, a disturbance of wavenumber-squared \eqn{k} evolves
#' by the 2 by 2 matrix
#' \deqn{M(k) = \begin{pmatrix} -\omega + \epsilon D \bar\rho - \frac{\eta
#'   D}{z} k & \epsilon D \bar A \\ -\bar\rho + \frac{2 D \bar\rho}{z \bar A}
#'   k & -\bar A - \frac{D}{z} k \end{pmatrix},}{M(k) = [-omega + eps D
#'   rhobar - eta D k / z, eps D Abar; -rhobar + 2 D rhobar k / (z Abar),
#'   -Abar - D k / z],}
#' whose trace is negative at every \eqn{k} and whose determinant is
#' \eqn{P k^2 - Q k + R}{P k^2 - Q k + R}, with
#' \deqn{P = \frac{\eta D^2}{z^2}, \qquad Q = \frac{D}{z} (3 \epsilon D
#'   \bar\rho - \omega - \eta \bar A), \qquad R = \omega \bar A > 0:}{P = eta
#'   D^2 / z^2, Q = (D / z)(3 eps D rhobar - omega - eta Abar), R = omega
#'   Abar > 0:}
#' a mode grows exactly when the determinant is negative. So hot spots
#' form when \eqn{Q > 0}, that is \eqn{3 \epsilon D \bar\rho > \omega +
#' \eta \bar A}{3 eps D rhobar > omega + eta Abar} (repeat victimisation
#' outweighs decay and spreading), and \eqn{Q^2 > 4 P R}{Q^2 > 4 P R} (or
#' \eqn{Q > 0} alone when \eqn{\eta = 0}{eta = 0}); the fastest-growing
#' mode is near \eqn{k^* = Q / (2 P)}{k* = Q / (2 P)}. `growth` is the
#' larger real part of the eigenvalues of \eqn{M(k)}. Without
#' reinforcement (`eps = 0`) the uniform state is stable at every
#' wavelength (`proof("sdbthr")`). Notation as in [sdbsim()];
#' algorithm: closed forms and the eigenvalues of a 2 by 2 matrix (its
#' trace and determinant); assumptions: the linearisation holds for
#' small disturbances of the uniform state only. `z` places the
#' lattice's neighbour count on both diffusion terms, as [sdbsim()]
#' does: the default 4 is its four-neighbour grid, `z = 1` the continuum form.
#'
#' @param a0,omega,eps,dif,gam,eta,z The model's constants, as for
#'   [sdbsim()]: one number each, `eps` and `eta` from 0, the others
#'   positive. `z` has the default 1 here, 4 in [sdbsim()].
#' @param k `NULL` (the default; `disp` is then `NULL`) or
#'   wavenumbers-squared (numbers from 0) at which to tabulate the trace,
#'   the determinant and the growth rate.
#' @return An object of class `sdbthr`, a list: `steady` (`b`, `a`,
#'   `rho`); `p`, `q`, `r`, the determinant's coefficients; `thr`, the two
#'   sides of the threshold (`lhs` \eqn{3 \epsilon D \bar\rho}{3 eps D
#'   rhobar}, `rhs` \eqn{\omega + \eta \bar A}{omega + eta Abar});
#'   `unstable`; `kcrit`, `detcrit`,
#'   `grcrit`, the critical mode, its determinant and growth rate (`NA`
#'   unless `p` and `q` are positive); and `disp`, `NULL` or a data frame
#'   (`k`, `trace`, `det`, `growth`).
#' @references
#'   Short, M. B., Bertozzi, A. L. and Brantingham, P. J. (2010). Nonlinear
#'   patterns in urban crime: hotspots, bifurcations, and suppression.
#'   *SIAM Journal on Applied Dynamical Systems*, 9(2), 462-483.
#'   \doi{10.1137/090759069}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' sdbthr(a0 = 1, omega = 1, eps = 2, dif = 1, gam = 1, eta = 0.01)
#' sdbthr(a0 = 1, omega = 1, eps = 0, dif = 1, gam = 1, eta = 0.01)$unstable
#' @export
sdbthr <- function(a0, omega, eps, dif, gam, eta, z = 4, k = NULL) {
  .Call(C_clab_r_sdbthr, a0, omega, eps, dif, gam, eta, z, k)
}

#' @export
print.sdbthr <- function(x, ...) {
  cat("sdbthr: steady b ", format(x[["steady"]][["b"]]), ", rho ",
      format(x[["steady"]][["rho"]]), "; 3 eps dif rho = ",
      format(x[["thr"]][["lhs"]]), " against omega + eta A = ",
      format(x[["thr"]][["rhs"]]), "\n",
      if (x[["unstable"]]) "hot spots form" else "the uniform state is stable",
      if (!is.na(x[["kcrit"]])) {
        paste0("; critical k ", format(x[["kcrit"]]))
      },
      "\n", sep = "")
  invisible(x)
}
