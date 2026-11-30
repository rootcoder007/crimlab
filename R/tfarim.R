# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Transfer-function and intervention ARIMA models
#'
#' The Box-Jenkins transfer-function model: a series driven by one or
#' more inputs through rational distributed lags (an intervention such
#' as a new law or a patrol change entered as a step or pulse, or a
#' leading series such as calls for service), plus ARIMA noise; fitted
#' by conditional least squares, with the estimated effect path of each
#' input and forecasts when future inputs are given.
#'
#' @section Setting and notation:
#' Series \eqn{y_t}, \eqn{t = 1, \dots, n}{t = 1..n}; inputs
#' \eqn{x_{k,t}}{x_kt}, \eqn{k = 1, \dots, K}{k = 1..K} (0 before
#' \eqn{t = 1}); \eqn{B} the backshift operator,
#' \eqn{\nabla = 1 - B}{nabla = 1 - B}. Input \eqn{k} has orders
#' \eqn{(r_k, s_k, b_k)}{(r_k, s_k, b_k)}: denominator, numerator, delay.
#'
#' @section Estimator:
#' \deqn{y_t = \mu + \sum_k \frac{\omega_k(B)}{\delta_k(B)}
#'   B^{b_k} x_{k,t} + N_t,\qquad \phi(B)\nabla^d N_t =
#'   \theta(B) a_t,}{y_t = mu + sum_k omega_k(B) / delta_k(B) B^b_k x_kt +
#'   N_t, phi(B) nabla^d N_t = theta(B) a_t,}
#' with \eqn{\omega(B) = \omega_0 - \omega_1 B - \dots - \omega_s
#' B^s}{omega(B) = omega_0 - omega_1 B - ... - omega_s B^s},
#' \eqn{\delta(B) = 1 - \delta_1 B - \dots - \delta_r B^r}{delta(B) = 1 -
#' delta_1 B - ... - delta_r B^r} (Box, Jenkins and Reinsel 2008,
#' Chapters 11-13), \eqn{\phi(B) = 1 - \phi_1 B - \dots}{phi(B) = 1 -
#' phi_1 B - ...}, \eqn{\theta(B) = 1 + \theta_1 B + \dots}{theta(B) = 1 +
#' theta_1 B + ...} (the sign of [stats::arima()]), \eqn{a_t} white noise
#' of variance \eqn{\sigma^2}{s2}, and \eqn{\mu}{mu} present only when
#' \eqn{d = 0}. The effect of input \eqn{k},
#' \eqn{u_{k,t} = \sum_i \delta_{k,i} u_{k,t-i} + \omega_{k,0} x_{k,t-b}
#' - \sum_j \omega_{k,j} x_{k,t-b-j}}{u_kt = sum_i delta_ki u_k(t-i) +
#' omega_k0 x_k(t-b) - sum_j omega_kj x_k(t-b-j)}, starts from 0. With
#' \eqn{w_t = \nabla^d(y_t - \sum_k u_{k,t})}{w_t = nabla^d (y_t - sum_k
#' u_kt)}, the residuals \eqn{a_t = w_t - \mu - \sum_i \phi_i(w_{t-i} -
#' \mu) - \sum_j \theta_j a_{t-j}}{a_t = w_t - mu - sum_i phi_i (w_(t-i) -
#' mu) - sum_j theta_j a_(t-j)} for \eqn{t > p} (earlier \eqn{a} = 0),
#' and the parameters minimise \eqn{S = \sum a_t^2}{S = sum a_t^2}
#' (conditional sum of squares). \eqn{\hat\sigma^2 = S/(n_a - k)}{s2 =
#' S / (n_a - k)} over the \eqn{n_a} residuals and \eqn{k} parameters.
#'
#' @section Variance:
#' The covariance of the estimates is the inverse of the numerical
#' Hessian of \eqn{\tfrac{n_a}{2}\log(S/n_a)}{n_a / 2 log(S / n_a)}
#' (central differences), the large-sample result for conditional least
#' squares; `z` and `p` are the Wald statistics against 0 (normal).
#' Forecasts given future inputs `xnew` continue the effect recursion
#' and the ARIMA noise with future \eqn{a} = 0; their standard errors
#' are \eqn{\hat\sigma(\sum_{j<h}\psi_j^2)^{1/2}}{s sqrt(sum_(j<h)
#' psi_j^2)} with \eqn{\psi}{psi} the weights of \eqn{\theta(B)/(\phi(B)
#' \nabla^d)}{theta(B) / (phi(B) nabla^d)} (input coefficients taken as
#' known).
#'
#' @section Algorithm:
#' Starting values: \eqn{\omega_{k,0}}{omega_k0} and \eqn{\mu}{mu} from
#' least squares of \eqn{\nabla^d y_t}{nabla^d y_t} on the differenced
#' delayed inputs, every other parameter 0. The Nelder-Mead search of
#' `hwfc()` (tolerance \eqn{10^{-10}}, at most 5000 evaluations)
#' minimises \eqn{\tfrac{n_a}{2}\log(S/n_a)}{n_a / 2 log(S / n_a)} over
#' the raw parameters; stationarity and invertibility are not imposed
#' (check the estimates). \eqn{O(n k)} per evaluation.
#'
#' @section Assumptions:
#' Inputs fixed (exogenous) and known for the whole period; the noise
#' independent of the inputs; Gaussian or at least homoscedastic white
#' innovations; correct orders (identify them from the cross-correlation
#' of prewhitened series, or from the shape the intervention is
#' expected to have: a step through \eqn{\omega_0/(1 - \delta_1 B)}{omega_0
#' / (1 - delta_1 B)} rises gradually to \eqn{\omega_0/(1 -
#' \delta_1)}{omega_0 / (1 - delta_1)}). Conditional least squares
#' ignores the first \eqn{d + p} values in the fit.
#'
#' @section Relation to other software:
#' With every input of orders (0, 0, 0) the model is regression with
#' ARIMA errors, the model of `stats::arima(y, order, xreg = x, method =
#' "CSS")`, whose estimates it reproduces up to the optimiser's
#' tolerance; `TSA::arimax()` fits the same transfer functions by
#' maximum likelihood. [itsreg()] gives segmented regression for an
#' interrupted series; [sarfc()] seasonal ARIMA without inputs.
#'
#' @param y The series, oldest first: finite numbers.
#' @param x `NULL`, or the inputs: a numeric vector, matrix or data frame
#'   with a row per time (a step: `as.numeric(seq_along(y) >= t0)`).
#' @param tf The orders of each input: `NULL` (all (0, 0, 0)), or a
#'   matrix (or one vector) with a row `c(r, s, b)` per input, whole
#'   numbers from 0.
#' @param order The ARIMA orders `c(p, d, q)` of the noise.
#' @param mean `TRUE` to fit \eqn{\mu}{mu} (default when `d` is 0).
#' @param xnew `NULL`, or the inputs of the periods to forecast (a row
#'   per period; with no inputs, `matrix(0, h, 0)` for `h` periods).
#' @param level The level of the forecast intervals: one number in (0,
#'   1).
#' @return A list of class `tfarim`: `coef`, a data frame (`term`, `est`,
#'   `se`, `z`, `p`); `vcov`; `sigma2`; `sse`; `n` the residuals used;
#'   `res`; `fit` (\eqn{y_t - a_t}{y_t - a_t}, `NA` before the residuals
#'   start); `eff`, a matrix of the effect path \eqn{u_{k,t}}{u_kt} of
#'   each input; `fc` (`h`, `mean`, `se`, `lo`, `hi`) when `xnew` is
#'   given; `conv`; `y`, `tf`, `order`.
#' @references
#' Box, G. E. P., Jenkins, G. M. and Reinsel, G. C. (2008). *Time Series
#' Analysis: Forecasting and Control*, 4th ed. Wiley, Hoboken. Chapters
#' 11-13 (transfer function models, their fitting, intervention
#' analysis).
#'
#' Box, G. E. P. and Tiao, G. C. (1975). Intervention analysis with
#' applications to economic and environmental problems. *Journal of the
#' American Statistical Association* 70, 70-79.
#' \doi{10.1080/01621459.1975.10480264}
#' @seealso [itsreg()], [sarfc()], [arimfc()].
#' @examples
#' set.seed(3)
#' n <- 120
#' st <- as.numeric(seq_len(n) >= 61)
#' u <- stats::filter(5 * st, 0.6, method = "recursive")
#' y <- 20 + u + stats::arima.sim(list(ar = 0.5), n)
#' m <- tfarim(y, st, tf = c(1, 0, 0), order = c(1, 0, 0),
#'             xnew = matrix(1, 6, 1))
#' m
#' plot(m)
#' @export
tfarim <- function(y, x = NULL, tf = NULL, order = c(0, 0, 0),
                   mean = order[2] == 0, xnew = NULL, level = 0.95) {
  fn <- "tfarim"
  y <- .cknum(y, "y", fn, scalar = FALSE)
  n <- length(y)
  order <- .cknum(order, "order", fn, scalar = FALSE, min = 0, whole = TRUE)
  if (length(order) != 3L) .ckstop(fn, "`order` must be c(p, d, q)")
  mean <- .ckflag(mean, "mean", fn)
  if (mean && order[2] > 0) .ckstop(fn, "`mean` needs `d` = 0")
  xm <- .tfx(x, n, "x", fn)
  nk <- ncol(xm)
  tf <- if (is.null(tf)) matrix(0, nk, 3L) else
    matrix(.cknum(as.vector(t(tf)), "tf", fn, scalar = FALSE, min = 0,
                  whole = TRUE), ncol = 3L, byrow = TRUE)
  if (nrow(tf) != nk) {
    .ckstop(fn, "`tf` must have a row c(r, s, b) per input")
  }
  level <- .cknum(level, "level", fn, positive = TRUE, max = 1)
  if (level >= 1) .ckstop(fn, "`level` must be below 1")
  sp <- list(tf = tf, p = order[1], d = order[2], q = order[3], mean = mean)
  nm <- .tfnames(colnames(xm), sp)
  na <- n - sp$d - sp$p
  if (na <= length(nm) + 1) .ckstop(fn, "`y` is too short for the model")
  z0 <- .tfstart(y, xm, sp, length(nm))
  obj <- function(z) {
    s <- .tfcss(z, y, xm, sp)$sse
    if (!is.finite(s) || s <= 0) Inf else na / 2 * log(s / na)
  }
  o <- .nmin(obj, z0, maxf = 5000)
  z <- o$par
  r <- .tfcss(z, y, xm, sp)
  hs <- .tfhess(obj, z)
  vc <- tryCatch(solve(hs), error = function(e) NULL)
  if (is.null(vc)) vc <- matrix(NA_real_, length(z), length(z))
  dimnames(vc) <- list(nm, nm)
  se <- sqrt(pmax(diag(vc), 0))
  zs <- z / se
  coef <- data.frame(term = nm, est = z, se = se, z = zs,
                     p = 2 * stats::pnorm(-abs(zs)), stringsAsFactors = FALSE)
  s2 <- r$sse / (na - length(z))
  fit <- rep(NA_real_, n)
  fit[(sp$d + sp$p + 1):n] <- y[(sp$d + sp$p + 1):n] - r$a
  out <- list(coef = coef, vcov = vc, sigma2 = s2, sse = r$sse, n = na,
              res = r$a, fit = fit, eff = r$u, conv = o$conv, y = y,
              tf = tf, order = order, mean = mean, level = level)
  if (!is.null(xnew)) {
    out$fc <- .tffc(z, y, xm, .tfx(xnew, NA, "xnew", fn, nk), sp, r, s2,
                    level)
  }
  structure(out, class = "tfarim")
}

#' Inputs as a finite numeric matrix with n rows (any rows when n is NA)
#' and nk columns (when given).
#' @noRd
.tfx <- function(x, n, what, fn, nk = NULL) {
  if (is.null(x)) return(matrix(0, if (is.na(n)) 0 else n, 0L))
  m <- if (is.data.frame(x)) as.matrix(x) else
    if (is.matrix(x)) x else matrix(x, ncol = 1L)
  if (ncol(m) > 0L) {
    v <- .cknum(as.vector(m), what, fn, scalar = FALSE)
    m <- matrix(v, nrow(m), ncol(m), dimnames = dimnames(m))
  }
  if (!is.na(n) && nrow(m) != n) {
    .ckstop(fn, "`%s` must have a row per value of `y` (%d)", what, n)
  }
  if (!is.null(nk) && ncol(m) != nk) {
    .ckstop(fn, "`%s` must have %d columns, as `x`", what, nk)
  }
  m
}

#' Parameter names: per input w0..ws, d1..dr; then mu, ar, ma.
#' @noRd
.tfnames <- function(cn, sp) {
  nk <- nrow(sp$tf)
  if (is.null(cn)) cn <- paste0("x", seq_len(nk))
  nm <- character(0)
  for (k in seq_len(nk)) {
    nm <- c(nm, paste0(cn[k], ".w", 0:sp$tf[k, 2]),
            if (sp$tf[k, 1] > 0) paste0(cn[k], ".d", seq_len(sp$tf[k, 1])))
  }
  c(nm, if (sp$mean) "mu", if (sp$p) paste0("ar", seq_len(sp$p)),
    if (sp$q) paste0("ma", seq_len(sp$q)))
}

#' The parameter vector split into its parts.
#' @noRd
.tfunp <- function(z, sp) {
  nt <- nrow(sp$tf)
  # lengths of the parts in order: omega and delta of each input, mu, ar, ma
  len <- c(rbind(sp$tf[, 2] + 1, sp$tf[, 1]), if (sp$mean) 1, sp$p, sp$q)
  st <- cumsum(len) - len
  pt <- lapply(seq_along(len), function(j) z[st[j] + seq_len(len[j])])
  w <- pt[2 * seq_len(nt) - 1]
  dl <- pt[2 * seq_len(nt)]
  r <- pt[seq_along(pt) > 2 * nt]
  mu <- if (sp$mean) r[[1]] else 0
  if (sp$mean) r <- r[-1]
  list(w = w, dl = dl, mu = mu, ar = r[[1]], ma = r[[2]])
}

#' The effect path of input k: delta recursion of omega-filtered x.
#' @noRd
.tfeff1 <- function(x, w, dl, b) {
  n <- length(x)
  u <- numeric(n)
  for (t in seq_len(n)) {
    v <- 0
    for (j in seq_along(w)) {
      s <- t - b - (j - 1)
      if (s >= 1) v <- v + (if (j == 1) w[j] else -w[j]) * x[s]
    }
    for (i in seq_along(dl)) if (t - i >= 1) v <- v + dl[i] * u[t - i]
    u[t] <- v
  }
  u
}

#' Conditional sum of squares: effects, residuals a_t (t > d + p), SSE.
#' @noRd
.tfcss <- function(z, y, xm, sp) {
  pr <- .tfunp(z, sp)
  n <- length(y)
  u <- matrix(0, n, nrow(sp$tf))
  for (k in seq_len(nrow(sp$tf))) {
    u[, k] <- .tfeff1(xm[, k], pr$w[[k]], pr$dl[[k]], sp$tf[k, 3])
  }
  nt <- y - rowSums(u)
  w <- if (sp$d > 0) diff(nt, differences = sp$d) else nt
  m <- length(w)
  a <- numeric(m)
  for (t in seq_len(m)) {
    if (t <= sp$p) next
    v <- w[t] - pr$mu
    for (i in seq_len(sp$p)) v <- v - pr$ar[i] * (w[t - i] - pr$mu)
    for (j in seq_len(sp$q)) if (t - j >= 1) v <- v - pr$ma[j] * a[t - j]
    a[t] <- v
  }
  a <- a[(sp$p + 1):m]
  list(a = a, sse = sum(a^2), u = u, w = w, nt = nt, pr = pr)
}

#' Start: omega_k0 and mu by least squares on the differenced series.
#' @noRd
.tfstart <- function(y, xm, sp, np) {
  z <- numeric(np)
  nk <- nrow(sp$tf)
  dfx <- function(v) if (sp$d > 0) diff(v, differences = sp$d) else v
  if (nk == 0 && !sp$mean) return(z)
  xl <- vapply(seq_len(nk), function(k) {
    b <- sp$tf[k, 3]
    dfx(c(rep(0, b), xm[, k])[seq_along(y)])
  }, numeric(length(y) - sp$d))
  xl <- matrix(xl, ncol = nk)
  a <- cbind(if (sp$mean) 1, xl)
  cf <- tryCatch(qr.coef(qr(a), dfx(y)), error = function(e) NULL)
  if (is.null(cf)) return(z)
  cf[is.na(cf)] <- 0
  i <- 0
  for (k in seq_len(nk)) {
    z[i + 1] <- cf[(sp$mean) + k]
    i <- i + sp$tf[k, 2] + 1 + sp$tf[k, 1]
  }
  if (sp$mean) z[i + 1] <- cf[1]
  z
}

#' Central-difference Hessian of f at z.
#' @noRd
.tfhess <- function(f, z) {
  k <- length(z)
  h <- 1e-4 * pmax(1, abs(z))
  hs <- matrix(0, k, k)
  f0 <- f(z)
  for (i in seq_len(k)) for (j in i:k) {
    ei <- replace(numeric(k), i, h[i])
    ej <- replace(numeric(k), j, h[j])
    hs[i, j] <- if (i == j) (f(z + ei) - 2 * f0 + f(z - ei)) / h[i]^2 else
      (f(z + ei + ej) - f(z + ei - ej) - f(z - ei + ej) + f(z - ei - ej)) /
        (4 * h[i] * h[j])
    hs[j, i] <- hs[i, j]
  }
  hs
}

#' Forecasts given future inputs, with psi-weight standard errors.
#' @noRd
.tffc <- function(z, y, xm, xn, sp, r, s2, level) {
  n <- length(y)
  h <- nrow(xn)
  pr <- r$pr
  if (h < 1L) return(NULL)
  xe <- rbind(xm, xn)
  ue <- matrix(0, n + h, nrow(sp$tf))
  for (k in seq_len(nrow(sp$tf))) {
    ue[, k] <- .tfeff1(xe[, k], pr$w[[k]], pr$dl[[k]], sp$tf[k, 3])
  }
  w <- r$w
  m <- length(w)
  a <- c(rep(0, sp$p), r$a, rep(0, h))
  for (t in m + seq_len(h)) {
    v <- pr$mu
    for (i in seq_len(sp$p)) v <- v + pr$ar[i] * (w[t - i] - pr$mu)
    for (j in seq_len(sp$q)) if (t - j >= 1) v <- v + pr$ma[j] * a[t - j]
    w[t] <- v
  }
  nt <- r$nt
  cd <- if (sp$d > 0) (-1)^(seq_len(sp$d) + 1) * choose(sp$d, seq_len(sp$d))
  for (t in n + seq_len(h)) {
    nt[t] <- w[t - sp$d] + sum(cd * nt[t - seq_len(sp$d)])
  }
  # phi*(B) = phi(B) (1 - B)^d = 1 - sum phi*_i B^i
  pp <- c(1, -pr$ar)
  for (i in seq_len(sp$d)) pp <- c(pp, 0) - c(0, pp)
  ph <- -pp[-1]
  ps <- numeric(h)
  ps[1] <- 1
  for (j in seq_len(h - 1)) {
    v <- if (j <= sp$q) pr$ma[j] else 0
    for (i in seq_len(min(j, length(ph)))) v <- v + ph[i] * ps[j - i + 1]
    ps[j + 1] <- v
  }
  se <- sqrt(s2 * cumsum(ps^2))
  mn <- nt[n + seq_len(h)] + rowSums(ue[n + seq_len(h), , drop = FALSE])
  zq <- stats::qnorm(0.5 + level / 2)
  data.frame(h = seq_len(h), mean = mn, se = se, lo = mn - zq * se,
             hi = mn + zq * se)
}

#' @export
print.tfarim <- function(x, ...) {
  o <- x$order
  cat("tfarim: transfer-function model with ARIMA(", o[1], ",", o[2], ",",
      o[3], ") noise, ", nrow(x$tf), " input", if (nrow(x$tf) != 1) "s",
      "; sigma2 = ", format(x$sigma2, digits = 4), " on ", x$n,
      " residuals\n", sep = "")
  print(format(x$coef, digits = 4), row.names = FALSE)
  if (!is.null(x$fc)) print(format(x$fc, digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname tfarim
#' @param ... Graphical parameters passed to `plot()`.
#' @param main The title (default a description).
#' @param col Colours: the series, the fit, then one per input effect.
#' @param pal A palette name for the colours.
#' @details `plot()` draws the series with the fitted values and, below,
#'   the estimated effect path of each input (the dynamic response to an
#'   intervention); it returns the effect matrix.
#' @export
plot.tfarim <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "tfarim", c("y", "eff"))
  fn <- "tfarim"
  k <- ncol(x$eff)
  cl <- .pcols(2L + k, col, pal, fn)
  op <- .ppanels(if (k) 2L else 1L)
  on.exit(graphics::par(op), add = TRUE)
  n <- length(x$y)
  graphics::plot(seq_len(n), x$y, type = "l", col = cl[1], xlab = "Time",
                 ylab = "Value", ...)
  graphics::lines(seq_len(n), x$fit, col = cl[2], lty = 2)
  graphics::title(main = .pmain(main, "Transfer-function model", fn),
                  font.main = 2, cex.main = 1.05)
  if (k) {
    graphics::matplot(seq_len(n), x$eff, type = "l", lty = 1,
                      col = cl[2 + seq_len(k)], xlab = "Time",
                      ylab = "Effect of the input")
    graphics::abline(h = 0, lty = 3)
  }
  invisible(x$eff)
}
