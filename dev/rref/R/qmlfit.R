# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Maximum-likelihood rates of an observed M/M/1 queue
#'
#' The arrival and service rates and the traffic intensity of a
#' single-server exponential queue estimated from one observation period,
#' with exact intervals from the gamma and F laws.
#'
#' @section Setting and notation:
#' A queue watched for a time \eqn{t}: \eqn{n_a}{na} arrivals,
#' \eqn{n_c}{nc} service completions, and \eqn{t_b}{tb} the total time
#' the server was busy.
#'
#' @section Estimator:
#' The likelihood \eqn{\lambda^{n_a} e^{-\lambda t} \mu^{n_c} e^{-\mu
#' t_b}}{lam^na exp(-lam t) mu^nc exp(-mu tb)} (initial state ignored)
#' gives (Shortle et al. 2018, equation 7.33)
#' \deqn{\hat\lambda = n_a/t,\quad \hat\mu = n_c/t_b,\quad \hat\rho =
#'   \hat\lambda/\hat\mu.}{lam = na / t, mu = nc / tb, rho = lam / mu.}
#'
#' @section Intervals:
#' \eqn{2\lambda t \sim \chi^2_{2n_a}}{2 lam t ~ chisq(2 na)} and
#' \eqn{2\mu t_b \sim \chi^2_{2n_c}}{2 mu tb ~ chisq(2 nc)}, so
#' \eqn{\lambda \in [\chi^2_{2n_a, \alpha/2}, \chi^2_{2n_a, 1-\alpha/2}]
#' / (2t)}{lam in [qchisq(a/2, 2 na), qchisq(1 - a/2, 2 na)] / (2 t)}, and
#' likewise for \eqn{\mu}{mu}; and \eqn{(n_c/n_a)\hat\rho/\rho \sim F_{2n_c,
#' 2n_a}}{(nc/na) rho.hat / rho ~ F(2 nc, 2 na)}, so
#' \deqn{\rho_u = \frac{n_c\hat\rho}{n_a F_{2n_c,2n_a}(\alpha/2)},\qquad
#'   \rho_l = \frac{n_c\hat\rho}{n_a F_{2n_c,2n_a}(1-\alpha/2)},}{rho_u =
#'   nc rho.hat / (na qf(a/2, 2 nc, 2 na)), rho_l = nc rho.hat / (na
#'   qf(1 - a/2, 2 nc, 2 na)),}
#' with \eqn{F(p)} the lower \eqn{p} quantile and \eqn{\alpha = 1 -}{alpha = 1
#' -}
#' `level` (Cox 1965; Lilliefors 1966).
#'
#' @section Assumptions:
#' Poisson arrivals and exponential service; the intervals are exact when
#' the stopping rule makes \eqn{n_a} and \eqn{n_c} fixed and independent
#' (for example, stop after given counts) and approximate otherwise.
#' The interval for \eqn{\rho}{rho} may pass 1: the data do not then rule
#' out an unstable queue.
#'
#' @section Relation to other software:
#' Reproduces Shortle et al. (2018) Example 7.7 (\eqn{\hat\rho = 3/4}{rho_hat =
#' 3/4},
#' interval (0.52, 1.07)).
#'
#' @param na The arrivals seen: one whole number from 1.
#' @param nc The service completions seen: one whole number from 1.
#' @param t The length of the observation: one number above 0.
#' @param tb The time the server was busy: a number above 0, not above `t`.
#' @param level The confidence level: one number in (0, 1). Default 0.95.
#' @return A list of class `qmlfit`: `tab`, a data frame with rows `lam`,
#'   `mu`, `rho` and columns `par`, `est`, `lo`, `hi`; and the arguments.
#' @references
#' Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
#' *Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken.
#' ISBN 9781118943526. Section 7.7 (statistical inference in queueing,
#' equation 7.33, Example 7.7).
#'
#' Clarke, A. B. (1957). Maximum likelihood estimates in a simple queue.
#' *Annals of Mathematical Statistics* 28(4), 1036-1040.
#' \doi{10.1214/aoms/1177706808}
#'
#' Cox, D. R. (1965). Some problems of statistical analysis connected
#' with congestion. In W. L. Smith and W. E. Wilkinson (eds.),
#' *Proceedings of the Symposium on Congestion Theory*. University of
#' North Carolina Press, Chapel Hill.
#'
#' Lilliefors, H. W. (1966). Some confidence intervals for queues.
#' *Operations Research*, 14(4), 723-727. \doi{10.1287/opre.14.4.723}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Example 7.7: 60 served in 400 hours, server busy 300 hours
#' qmlfit(na = 60, nc = 60, t = 400, tb = 300)
#' @export
qmlfit <- function(na, nc, t, tb, level = 0.95) {
  fn <- "qmlfit"
  na <- .cknum(na, "na", fn, min = 1, whole = TRUE)
  nc <- .cknum(nc, "nc", fn, min = 1, whole = TRUE)
  t <- .cknum(t, "t", fn, positive = TRUE)
  tb <- .cknum(tb, "tb", fn, positive = TRUE)
  level <- .cknum(level, "level", fn, positive = TRUE, max = 1)
  if (level >= 1) .ckstop(fn, "`level` must be below 1")
  if (tb > t) .ckstop(fn, "`tb` must not exceed `t`")
  a <- 1 - level
  lam <- na / t
  mu <- nc / tb
  rho <- lam / mu
  ql <- stats::qchisq(c(a / 2, 1 - a / 2), 2 * na) / (2 * t)
  qm <- stats::qchisq(c(a / 2, 1 - a / 2), 2 * nc) / (2 * tb)
  fq <- stats::qf(c(1 - a / 2, a / 2), 2 * nc, 2 * na)
  qr <- nc * rho / (na * fq)
  tab <- data.frame(par = c("lam", "mu", "rho"), est = c(lam, mu, rho),
                    lo = c(ql[1], qm[1], qr[1]),
                    hi = c(ql[2], qm[2], qr[2]), stringsAsFactors = FALSE)
  structure(list(tab = tab, na = na, nc = nc, t = t, tb = tb,
                 level = level),
            class = "qmlfit")
}

#' @export
print.qmlfit <- function(x, ...) {
  cat("qmlfit: M/M/1 rates from ", x$na, " arrivals and ", x$nc,
      " completions in ", format(x$t), " (busy ", format(x$tb), "); ",
      format(100 * x$level), "% intervals\n", sep = "")
  print(format(x$tab, digits = 4), row.names = FALSE)
  invisible(x)
}
