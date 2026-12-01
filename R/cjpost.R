#' Conjugate posterior of a proportion or a rate
#'
#' Updates a beta prior for a proportion with a binomial count, or a gamma
#' prior for a Poisson rate with a count over an exposure, and summarises
#' the posterior: mean, variance, median, an equal-tailed credible
#' interval, the posterior probability above a threshold, the weight of
#' the prior in the posterior mean, and the prior predictive probability of
#' a count at least as large as the one observed (the computation of Banks
#' and Tackett 2020, sec. 3.2.2, for a nurse with many deaths on his shifts).
#'
#' @section Setting and notation:
#' `fam = "binom"`: \eqn{x} successes in \eqn{n} independent trials with
#' probability \eqn{\theta}{theta}, prior \eqn{\theta \sim
#' \mathrm{Beta}(\alpha, \beta)}{theta ~ Beta(alpha, beta)} (`a`, `b`),
#' density \eqn{\pi(\theta) = \theta^{\alpha-1}(1-\theta)^{\beta-1} /
#' B(\alpha, \beta)}{pi(theta) = theta^(alpha-1) (1-theta)^(beta-1) /
#' B(alpha, beta)}. `fam = "pois"`: a total count \eqn{x} over an exposure
#' \eqn{n} (periods, person-years), \eqn{x \sim \mathrm{Poisson}(n
#' \theta)}{x ~ Poisson(n theta)}, prior \eqn{\theta \sim
#' \mathrm{Gamma}(\alpha, \beta)}{theta ~ Gamma(alpha, beta)} with rate
#' \eqn{\beta}{beta}: density \eqn{\beta^\alpha \theta^{\alpha-1}
#' e^{-\beta\theta} / \Gamma(\alpha)}{beta^alpha theta^(alpha-1)
#' exp(-beta theta) / Gamma(alpha)} (mean \eqn{\alpha/\beta}{alpha /
#' beta}; a scale parameterisation uses \eqn{1/\beta}{1 / beta}).
#'
#' @section Posterior:
#' \deqn{\theta \mid x \sim \mathrm{Beta}(\alpha + x, \beta + n - x)
#' \quad\text{or}\quad \mathrm{Gamma}(\alpha + x, \beta + n).}{theta | x ~
#' Beta(alpha + x, beta + n - x) or Gamma(alpha + x, beta + n).}
#' With \eqn{(\alpha^*, \beta^*)}{(alpha*, beta*)} the posterior parameters,
#' the mean is \eqn{\alpha^*/(\alpha^* + \beta^*)}{alpha* / (alpha* +
#' beta*)} (beta) or \eqn{\alpha^*/\beta^*}{alpha* / beta*} (gamma), the
#' variance \eqn{\alpha^*\beta^* / \{(\alpha^*+\beta^*)^2 (\alpha^* +
#' \beta^* + 1)\}}{alpha* beta* / ((alpha* + beta*)^2 (alpha* + beta* +
#' 1))} or \eqn{\alpha^*/\beta^{*2}}{alpha* / beta*^2}. The posterior mean
#' is \eqn{c\,m_0 + (1 - c)\,x/n}{c m0 + (1 - c) x / n}, \eqn{m_0}{m0} the
#' prior mean, with prior weight `wt` \eqn{c = (\alpha + \beta)/(\alpha +
#' \beta + n)}{c = (alpha + beta) / (alpha + beta + n)} (beta) or
#' \eqn{\beta/(\beta + n)}{beta / (beta + n)} (gamma). The interval is
#' equal-tailed: the \eqn{(1 \mp \mathrm{level})/2}{(1 -/+ level) / 2}
#' quantiles of the posterior. `pthr` is \eqn{P(\theta > \theta_0 \mid
#' x)}{P(theta > thr | x)}.
#'
#' @section Prior predictive tail:
#' `ptail` is \eqn{P(X \ge x)}{P(X >= x)} for \eqn{X} drawn from the prior
#' predictive distribution: beta-binomial,
#' \eqn{P(X = k) = \binom{n}{k} B(k + \alpha, n - k + \beta) / B(\alpha,
#' \beta)}{P(X = k) = choose(n, k) B(k + alpha, n - k + beta) / B(alpha,
#' beta)}, summed over \eqn{k \ge x}{k >= x}; or negative binomial,
#' \deqn{P(X = k) = \frac{\Gamma(\alpha + k)}{k!\,\Gamma(\alpha)}
#' \left(\frac{\beta}{\beta + n}\right)^\alpha \left(\frac{n}{\beta +
#' n}\right)^k}{P(X = k) = Gamma(alpha + k) / (k! Gamma(alpha)) (beta /
#' (beta + n))^alpha (n / (beta + n))^k}
#' (equation of sec. 3.2.2 at \eqn{n = 1}), computed as one minus the
#' distribution function at \eqn{x - 1}. It asks how surprising the count
#' is for a unit whose rate is drawn from the prior; it is not a posterior
#' quantity (Banks and Tackett 2020 call it a hybrid).
#'
#' @section Algorithm and assumptions:
#' Closed forms; quantiles by [stats::qbeta()] and [stats::qgamma()],
#' sums on the log scale. Independent trials with one probability, or a
#' Poisson count with one rate per unit of exposure; the prior is the
#' analyst's, and the posterior means nothing without it. No
#' highest-density interval is given.
#'
#' @param x The count: a whole number from 0 (at most `n` for `"binom"`);
#'   for the methods, a `cjpost` result.
#' @param n The trials (`"binom"`, a whole number from 0) or the exposure
#'   (`"pois"`, a number from 0).
#' @param fam `"binom"` (beta prior, the default) or `"pois"` (gamma prior).
#' @param a,b The prior parameters \eqn{\alpha, \beta}{alpha, beta}:
#'   positive numbers (for `"pois"` `b` is the rate). Defaults `a = 1`, `b = 1`.
#' @param level The level of the credible interval. Default `0.95`.
#' @param thr `NULL` (no `thr` table), or thresholds
#'   \eqn{\theta_0}{theta0} for `pthr`.
#' @return A list of class `cjpost`: `fam`; `prior` and `post`, named
#'   parameters `a`, `b`; `tab`, a data frame of one row: `mean`, `var`,
#'   `sd`, `median`, `lo`, `hi`, `wt`, `ptail`; `thr`, a data frame `thr`,
#'   `pthr` (`NULL` without `thr`); `level`. Its plot method draws the
#'   prior and posterior densities with the interval's ends marked (the
#'   figure type of Handbook Figures 3.1 and 3.2).
#'
#'   Errors: counts that are not whole numbers from 0, `x` above `n`,
#'   non-positive prior parameters, `level` outside (0, 1).
#' @references
#'   Banks, D. and Tackett, M. (2020). Bayesian methods and forensic
#'   inference. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
#'   (eds.), *Handbook of Forensic Statistics*, chapter 3, sections 3.2.1
#'   and 3.2.2, Figures 3.1 and 3.2. Chapman and Hall/CRC, Boca Raton.
#'   ISBN 978-1-138-29540-7. \doi{10.1201/9780367527709-3}
#'
#'   Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A.
#'   and Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed., chapter 2.
#'   Chapman and Hall/CRC, Boca Raton.
#' @seealso [smlci()], [cnsamp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # 3 fraudulent claims in 50 audited, flat prior: P(rate > 3%)?
#' cjpost(3, 50, thr = 0.03)$thr
#' # 9 deaths in a year; prior rate 4 per year, 95% range 2 to 6 (eq. 3.4)
#' cjpost(9, 1, "pois", a = 16, b = 4)$tab
#' op <- par(no.readonly = TRUE)
#' plot(cjpost(3, 50, a = 0.5, b = 0.5))
#' par(op)
#' @export
cjpost <- function(x, n, fam = c("binom", "pois"), a = 1, b = 1,
                   level = 0.95, thr = NULL) {
  fn <- "cjpost"
  fam <- .ckmarg("fam", fn)
  x <- .cknum(x, "x", fn, min = 0, whole = TRUE)
  n <- .cknum(n, "n", fn, min = 0, whole = fam == "binom")
  if (fam == "binom" && x > n) .ckstop(fn, "`x` must be at most `n`")
  a <- .cknum(a, "a", fn, positive = TRUE)
  b <- .cknum(b, "b", fn, positive = TRUE)
  level <- .xpopen(level, "level", fn)
  q <- (1 - level) / 2
  .cjpost2(x, n, fam, a, b, level, thr, fn, q)
}

#' @rdname cjpost
#' @param ... Further graphical arguments.
#' @param main,col,pal The title, colours and palette, as for the package's
#'   other plots.
#' @export
plot.cjpost <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "cjpost", c("fam", "prior", "post", "tab"))
  pr <- x$prior
  po <- x$post
  if (x$fam == "binom") {
    g <- seq(0.0005, 0.9995, length.out = 400L)
    dn <- function(p) stats::dbeta(g, p[["a"]], p[["b"]])
    xl <- "Proportion"
  } else {
    hi <- max(stats::qgamma(0.999, pr[["a"]], pr[["b"]]),
              stats::qgamma(0.999, po[["a"]], po[["b"]]))
    g <- seq(0, hi, length.out = 400L)
    dn <- function(p) stats::dgamma(g, p[["a"]], p[["b"]])
    xl <- "Rate"
  }
  d <- .plines(g, list(prior = dn(pr), posterior = dn(po)),
               .pmain(main, "Prior and posterior densities"), xl, "Density",
               col, pal, type = "l", vref = c(x$tab$lo, x$tab$hi), ...)
  invisible(d)
}

#' @rdname cjpost
#' @export
print.cjpost <- function(x, ...) {
  cat(sprintf("%s posterior: a = %s, b = %s (prior a = %s, b = %s)\n",
              if (x$fam == "binom") "Beta" else "Gamma",
              format(x$post[["a"]]), format(x$post[["b"]]),
              format(x$prior[["a"]]), format(x$prior[["b"]])))
  print(x$tab, ...)
  if (!is.null(x$thr)) print(x$thr, ...)
  invisible(x)
}

#' cjpost() from here on, split off to keep it short.
#' @noRd
.cjpost2 <- function(x, n, fam, a, b, level, thr, fn, q) {
  if (fam == "binom") {
    pa <- a + x
    pb <- b + n - x
    qf <- function(p) stats::qbeta(p, pa, pb)
    up <- function(t) stats::pbeta(t, pa, pb, lower.tail = FALSE)
    mu <- pa / (pa + pb)
    v <- pa * pb / ((pa + pb)^2 * (pa + pb + 1))
    wt <- (a + b) / (a + b + n)
    k <- x:n
    lp <- lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)
    pt <- min(1, sum(exp(lp)))
  } else {
    pa <- a + x
    pb <- b + n
    qf <- function(p) stats::qgamma(p, pa, pb)
    up <- function(t) stats::pgamma(t, pa, pb, lower.tail = FALSE)
    mu <- pa / pb
    v <- pa / pb^2
    wt <- b / (b + n)
    pt <- if (x == 0) {
      1
    } else {
      stats::pnbinom(x - 1, size = a, prob = b / (b + n), lower.tail = FALSE)
    }
  }
  tb <- NULL
  if (!is.null(thr)) {
    thr <- .cknum(thr, "thr", fn, scalar = FALSE, min = 0,
                  max = if (fam == "binom") 1 else Inf)
    tb <- data.frame(thr = thr, pthr = up(thr))
  }
  tab <- data.frame(mean = mu, var = v, sd = sqrt(v), median = qf(0.5),
                    lo = qf(q), hi = qf(1 - q), wt = wt, ptail = pt)
  structure(list(fam = fam, prior = c(a = a, b = b), post = c(a = pa, b = pb),
                 tab = tab, thr = tb, level = level), class = "cjpost")
}
