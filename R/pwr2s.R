#' Power and sample size of a two-sample comparison of means
#'
#' The power and the chance of a false acceptance (\eqn{\beta}{beta}) of the
#' test that two means are equal, against a true difference `delta`, for a
#' z test (known standard deviation) or a two-sample t test (pooled
#' standard deviation); or, given the power wanted, the smallest sample
#' sizes that reach it. The test of the equality of the refractive indices
#' of known and questioned glass of Kaye (2020, sec. 2.6.1) is the z case.
#'
#' @section Setting and notation:
#' Two independent samples of sizes \eqn{n_1}{n1} and \eqn{n_2}{n2} from
#' normal distributions with means \eqn{\theta_1, \theta_2}{theta1,
#' theta2} and one standard deviation \eqn{\sigma}{sigma} (`sd`); the
#' statistic is the difference of the sample means \eqn{D}, with standard
#' error \eqn{\sigma_d = \sigma \sqrt{1/n_1 + 1/n_2}}{sigma_d = sigma
#' sqrt(1/n1 + 1/n2)}. \eqn{H_0: \delta = \theta_2 - \theta_1 = 0}{H0:
#' delta = theta2 - theta1 = 0}; the power is computed at the alternative
#' \eqn{\delta}{delta} = `delta`, \eqn{\Delta = \delta / \sigma_d}{Delta =
#' delta / sigma_d} standard errors from 0.
#'
#' @section Power:
#' `test = "z"`, with \eqn{\Phi}{Phi} the standard normal distribution
#' function and \eqn{z_q = \Phi^{-1}(q)}{z_q = qnorm(q)}:
#' \deqn{\mathrm{power} = \begin{cases} \Phi(\Delta - z_{1-\alpha/2}) +
#' \Phi(-\Delta - z_{1-\alpha/2}) & \text{two-sided} \\ \Phi(\Delta -
#' z_{1-\alpha}) & \text{greater} \\ \Phi(-\Delta - z_{1-\alpha}) &
#' \text{less} \end{cases}}{power = Phi(Delta - z_(1-alpha/2)) + Phi(-Delta
#' - z_(1-alpha/2)) (two-sided); Phi(Delta - z_(1-alpha)) (greater);
#' Phi(-Delta - z_(1-alpha)) (less)}
#' and \eqn{\beta = 1 - \mathrm{power}}{beta = 1 - power}; the rejection
#' region is \eqn{|D| \ge c\,\sigma_d}{|D| >= c sigma_d}, `crit` = \eqn{c}
#' and `dcrit` = \eqn{c\,\sigma_d}{c sigma_d}. `test = "t"`: the
#' statistic \eqn{D / (s_p \sqrt{1/n_1 + 1/n_2})}{D / (s_p sqrt(1/n1 +
#' 1/n2))} has the noncentral t distribution with \eqn{\nu = n_1 + n_2 -
#' 2}{nu = n1 + n2 - 2} degrees of freedom and noncentrality
#' \eqn{\Delta}{Delta}; with \eqn{F_{\nu,\Delta}}{F_(nu, Delta)} its
#' distribution function and \eqn{c = t_{\nu, 1-\alpha/2}}{c =
#' qt(1 - alpha/2, nu)} (two-sided) or \eqn{t_{\nu, 1-\alpha}}{qt(1 - alpha,
#' nu)},
#' \deqn{\mathrm{power} = 1 - F_{\nu,\Delta}(c) + F_{\nu,\Delta}(-c)}{power
#' = 1 - F(c; nu, Delta) + F(-c; nu, Delta)}
#' (two-sided; one tail for the one-sided tests). `dcrit` is then
#' \eqn{c\,\sigma_d}{c sigma_d} with `sd` in place of \eqn{s_p}{s_p}.
#'
#' @section Sample size:
#' With `power`, \eqn{n_2 = \lceil r\, n_1 \rceil}{n2 = ceiling(r n1)},
#' \eqn{r} = `ratio`, and \eqn{n_1}{n1} is the smallest whole number from 2
#' whose power reaches `power` (the power rises with \eqn{n_1}{n1}): found
#' by doubling and then bisection over whole numbers, at most
#' \eqn{10^7}{1e7}.
#'
#' @section Algorithm and assumptions:
#' The noncentral t distribution is [stats::pt()] with `ncp` (algorithm
#' AS 243 of Lenth 1989; the command line has the same algorithm).
#' Independent normal observations with one known (`"z"`) or common
#' (`"t"`) standard deviation; power is a prospective quantity, and the
#' power at the observed difference ("post hoc power") is not a measure of
#' the evidence (Kaye 2020, sec. 2.6.1.2).
#'
#' Reproduces Kaye (2020) Table 2.7: power 0.17, 0.058 and 0.011 and
#' \eqn{\beta}{beta} 0.83, 0.94 and 0.99 at \eqn{\alpha}{alpha} 0.05,
#' 0.01 and 0.001 for \eqn{\delta = \sigma_d}{delta = sigma_d}
#' (\eqn{\sigma = 4 \times 10^{-5}}{sigma = 4e-5}, 10 known and 5
#' questioned fragments).
#'
#' @param delta The true differences to compute the power at: finite
#'   numbers (one row each).
#' @param sd The standard deviation of one observation: one positive number.
#' @param n1,n2 The sample sizes: whole numbers from 1 (with `n1 + n2`
#'   above 2 for `"t"`); `n2` defaults to `n1`. `NULL` for `n1` with
#'   `power` given.
#' @param alpha The sizes of the test: numbers strictly between 0 and 1
#'   (one row each). Default 0.05.
#' @param power `NULL`, or the power wanted: one number above `alpha` and
#'   below 1; the sample sizes are then solved for.
#' @param ratio With `power`: \eqn{n_2 / n_1}{n2 / n1}, one positive
#'   number. Default 1.
#' @param alt `"two.sided"` (the default), `"greater"` (the second mean
#'   higher) or `"less"`.
#' @param test `"z"` (known `sd`, the default) or `"t"`.
#' @return A data frame of class `pwr2s`, one row per `delta` and `alpha`
#'   (`delta` varying fastest): `delta`, `sd`, `n1`, `n2`, `alpha`, `se`
#'   (\eqn{\sigma_d}{sigma_d}), `crit`, `dcrit`, `power`, `beta`; with
#'   attributes `alt` and `test`. Its plot method draws the power against
#'   the true difference, one curve per `alpha`, the rows' differences
#'   marked by dotted lines.
#'
#'   Errors: values out of range; `power` with `n1`, or neither; `delta` of
#'   0 with `power` (no size reaches it); no size up to 1e7 reaching it.
#' @references
#'   Kaye, D. H. (2020). Frequentist methods for statistical inference. In
#'   Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of
#'   Forensic Statistics*, chapter 2, sections 2.5.1 and 2.6.1, Table 2.7,
#'   Figure 2.6. Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-2}
#'
#'   Lenth, R. V. (1989). Algorithm AS 243: cumulative distribution function
#'   of the non-central t distribution. *Journal of the Royal Statistical
#'   Society, Series C*, 38(1), 185-189. \doi{10.2307/2347693}
#' @seealso [pwranv()], [pwrsim()], [rndtst()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # Table 2.7: delta one standard error, 10 known and 5 questioned
#' s <- 4e-5
#' sdd <- s * sqrt(1 / 10 + 1 / 5)
#' pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01, 0.001))
#' # fragments per side for 80% power at that difference
#' pwr2s(sdd, s, power = 0.8)[c("n1", "n2", "power")]
#' op <- par(no.readonly = TRUE)
#' plot(pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01)))
#' par(op)
#' @export
pwr2s <- function(delta, sd, n1 = NULL, n2 = n1, alpha = 0.05, power = NULL,
                  ratio = 1, alt = c("two.sided", "greater", "less"),
                  test = c("z", "t")) {
  fn <- "pwr2s"
  alt <- .ckmarg("alt", fn)
  test <- .ckmarg("test", fn)
  dv <- .cknum(delta, "delta", fn, scalar = FALSE)
  sd <- .cknum(sd, "sd", fn, positive = TRUE)
  av <- .cknum(alpha, "alpha", fn, scalar = FALSE)
  if (any(av <= 0 | av >= 1)) {
    .ckstop(fn, "`alpha` must be numbers strictly between 0 and 1")
  }
  if (is.null(n1) == is.null(power)) {
    .ckstop(fn, "give one of `n1` and `power`")
  }
  g <- expand.grid(delta = dv, alpha = av)
  if (!is.null(n1)) {
    n1 <- .cknum(n1, "n1", fn, min = 1, max = 1e7, whole = TRUE)
    n2 <- .cknum(n2, "n2", fn, min = 1, max = 1e7, whole = TRUE)
    if (test == "t" && n1 + n2 < 3) {
      .ckstop(fn, "a t test needs `n1 + n2` of at least 3")
    }
    nn <- matrix(c(n1, n2), nrow(g), 2L, byrow = TRUE)
  } else {
    power <- .cknum(power, "power", fn)
    ratio <- .cknum(ratio, "ratio", fn, positive = TRUE)
    if (power <= max(av) || power >= 1) {
      .ckstop(fn, "`power` must be above `alpha` and below 1")
    }
    if (any(g$delta == 0)) {
      .ckstop(fn, "no sample size gives power at `delta` = 0")
    }
    nn <- t(vapply(seq_len(nrow(g)), function(i) {
      .p2n(g$delta[i], sd, g$alpha[i], power, ratio, alt, test, fn)
    }, c(0, 0)))
  }
  o <- .p2pw(g$delta, sd, nn[, 1L], nn[, 2L], g$alpha, alt, test)
  r <- data.frame(delta = g$delta, sd = sd, n1 = nn[, 1L], n2 = nn[, 2L],
                  alpha = g$alpha, se = o$se, crit = o$crit,
                  dcrit = o$crit * o$se, power = o$pw, beta = 1 - o$pw)
  structure(r, class = c("pwr2s", "data.frame"), alt = alt, test = test)
}

#' @rdname pwr2s
#' @param main,col,pal The title, colours and palette, as for the package's
#'   other plots, for `plot.pwr2s()`.
#' @param ... Further graphical arguments, for `plot.pwr2s()`.
#' @param x A `pwr2s` result.
#' @export
plot.pwr2s <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "pwr2s", c("delta", "alpha", "power"))
  alt <- attr(x, "alt")
  test <- attr(x, "test")
  se <- x$se[1L]
  m <- max(4 * se, 1.2 * abs(x$delta))
  dg <- seq(if (alt == "greater") 0 else -m, if (alt == "less") 0 else m,
            length.out = 201L)
  av <- unique(x$alpha)
  ys <- lapply(av, function(a) {
    .p2pw(dg, x$sd[1L], x$n1[1L], x$n2[1L], a, alt, test)$pw
  })
  names(ys) <- paste("alpha =", format(av))
  d <- .plines(dg, ys, .pmain(main, "Power against the true difference"),
               "True difference", "Power", col, pal, type = "l",
               where = "bottomright", vref = unique(x$delta), ...)
  invisible(d)
}

#' Power of the z or t test at delta: se, critical value, power.
#' @noRd
.p2pw <- function(d, sd, n1, n2, a, alt, test) {
  se <- sd * sqrt(1 / n1 + 1 / n2)
  q <- if (alt == "two.sided") 1 - a / 2 else 1 - a
  dl <- d / se
  if (test == "z") {
    cr <- stats::qnorm(q)
    up <- stats::pnorm(dl - cr)
    lo <- stats::pnorm(-dl - cr)
  } else {
    nu <- n1 + n2 - 2
    cr <- stats::qt(q, nu)
    up <- stats::pt(cr, nu, dl, lower.tail = FALSE)
    lo <- stats::pt(-cr, nu, dl)
  }
  pw <- switch(alt, two.sided = up + lo, greater = up, less = lo)
  list(se = se, crit = cr, pw = pw)
}

#' The smallest n1 (n2 = ceiling(ratio n1)) with power at least pw.
#' @noRd
.p2n <- function(d, sd, a, pw, r, alt, test, fn) {
  f <- function(k) {
    .p2pw(d, sd, k, max(1, ceiling(r * k)), a, alt, test)$pw >= pw
  }
  lo <- 1
  hi <- 2
  while (!f(hi)) {
    lo <- hi
    hi <- 2 * hi
    if (hi > 1e7) .ckstop(fn, "no sample size up to 1e7 reaches `power`")
  }
  while (hi - lo > 1) {
    m <- floor((lo + hi) / 2)
    if (f(m)) hi <- m else lo <- m
  }
  c(hi, max(1, ceiling(r * hi)))
}
