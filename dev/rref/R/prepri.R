# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Preemptive-resume priority queue with one server
#'
#' Mean numbers present and times in system by class when a call of a
#' higher class interrupts the service of a lower one, which later
#' resumes where it stopped: exponential, Erlang-k or any service with a
#' given squared coefficient of variation.
#'
#' @section Setting and notation:
#' Classes \eqn{i = 1, \dots, r}{i = 1..r} in order of priority (1
#' highest), Poisson arrivals \eqn{\lambda_i}{lam_i}, service times
#' \eqn{S_i} with mean \eqn{1/\mu_i}{1/mu_i} and squared coefficient of
#' variation \eqn{C_i^2}{cs2_i}, so \eqn{E[S_i^2] = (1 + C_i^2)/\mu_i^2}{E
#' S_i^2 = (1 + cs2_i) / mu_i^2} (Erlang-\eqn{k}: \eqn{C^2 = 1/k}{cs2 =
#' 1/k}); \eqn{\rho_i = \lambda_i/\mu_i}{rho_i = lam_i / mu_i},
#' \eqn{\sigma_i = \sum_{j \le i}\rho_j}{sigma_i = sum_(j <= i) rho_j},
#' \eqn{\sigma_0 = 0}{sigma_0 = 0}.
#'
#' @section Estimator:
#' (Shortle et al. 2018, section 4.4.3; Avi-Itzhak and Naor 1963)
#' \deqn{L^{(i)} = \frac{\rho_i}{1-\sigma_{i-1}} + \frac{\lambda_i
#'   \sum_{j \le i}\lambda_j E[S_j^2]}{2(1-\sigma_{i-1})(1-\sigma_i)},}{L_i =
#'   rho_i / (1 - sigma_(i-1)) + lam_i sum_(j <= i) lam_j E S_j^2 / (2 (1 -
#'   sigma_(i-1)) (1 - sigma_i)),}
#' \eqn{W^{(i)} = L^{(i)}/\lambda_i}{W_i = L_i / lam_i}, and the
#' delay beyond the class's own service \eqn{W^{(i)} - 1/\mu_i}{W_i -
#' 1/mu_i} (`wq`: time waiting or interrupted). Class 1 is an M/G/1
#' queue on its own. For two exponential classes this is the White and
#' Christie (1958) result \eqn{L^{(2)} = [\rho_2 - \rho_1\rho_2 +
#' \rho_1\rho_2\mu_2/\mu_1]/[(1-\rho_1)(1-\rho_1-\rho_2)]}{L_2 = (rho_2 -
#' rho_1 rho_2 + rho_1 rho_2 mu_2 / mu_1) / ((1 - rho_1) (1 - rho_1 - rho_2))}.
#'
#' @section Algorithm:
#' Closed form, \eqn{O(r)}.
#'
#' @section Assumptions:
#' Poisson arrivals, independent service times, preemptive resume (with
#' exponential service, resume and repeat are the same), one server,
#' stability \eqn{\sigma_r < 1}{sigma_r < 1} (refused otherwise). Means
#' only.
#'
#' @section Relation to other software:
#' `erlpri()` gives the non-preemptive discipline. The book prints no
#' worked numbers for this case; the tests check the White-Christie form
#' and the M/G/1 limit.
#'
#' @param lam The arrival rate of each class, highest priority first:
#'   numbers from 0, at least one above 0.
#' @param mu The service rate of each class: numbers above 0 (recycled).
#' @param cs2 The squared coefficient of variation of service of each
#'   class: numbers from 0 (recycled; 1, the default, exponential; `1/k`
#'   Erlang-k).
#' @return A list of class `prepri`: `tab`, a data frame with a row per
#'   class (`cls`, `lam`, `mu`, `cs2`, `rho`, `sig`, `l`, `w`, `wq`);
#'   `l` the total number present; `w` the mean time in system over all
#'   arrivals.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 4.4.3 (preemptive priorities).
#'
#' Avi-Itzhak, B. and Naor, P. (1963). Some queuing problems with the
#' service station subject to breakdown. *Operations Research* 11(3),
#' 303-320. \doi{10.1287/opre.11.3.303}
#'
#' White, H. and Christie, L. S. (1958). Queuing with preemptive
#' priorities or with breakdown. *Operations Research* 6(1), 79-95.
#' \doi{10.1287/opre.6.1.79}
#' @seealso [erlpri()], [mgq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # trims (5 min) interrupt full cuts (12.5 min), 5 customers an hour
#' prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5))
#' # Erlang-3 service for the lower class
#' prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5), cs2 = c(1, 1 / 3))
#' @export
prepri <- function(lam, mu, cs2 = 1) {
  fn <- "prepri"
  lam <- .cknum(lam, "lam", fn, scalar = FALSE, min = 0)
  r <- length(lam)
  if (sum(lam) <= 0) .ckstop(fn, "`lam` must not be all 0")
  mu <- rep_len(.cknum(mu, "mu", fn, scalar = FALSE, positive = TRUE), r)
  cs2 <- rep_len(.cknum(cs2, "cs2", fn, scalar = FALSE, min = 0), r)
  rho <- lam / mu
  sig <- cumsum(rho)
  if (sig[r] >= 1) {
    .ckstop(fn, "the total load `sum(lam / mu)` = %s is not below 1",
            format(sig[r], digits = 15))
  }
  s0 <- c(0, sig[-r])
  es2 <- (1 + cs2) / mu^2
  l <- rho / (1 - s0) +
    lam * cumsum(lam * es2) / (2 * (1 - s0) * (1 - sig))
  w <- ifelse(lam > 0, l / lam, NA_real_)
  tab <- data.frame(cls = seq_len(r), lam = lam, mu = mu, cs2 = cs2,
                    rho = rho, sig = sig, l = l, w = w, wq = w - 1 / mu)
  structure(list(tab = tab, l = sum(l), w = sum(l) / sum(lam)),
            class = "prepri")
}

#' @export
print.prepri <- function(x, ...) {
  cat("prepri: preemptive-resume priority, ", nrow(x$tab),
      " classes; L = ", format(x$l, digits = 4), ", W = ",
      format(x$w, digits = 4), "\n", sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}
