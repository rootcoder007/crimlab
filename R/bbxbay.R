#' Bayesian population rates of a black-box study with examiner effects
#'
#' The rate of each conclusion (identification, exclusion, inconclusive,
#' no value, ...) among mated and among non-mated presentations of a
#' black-box study, as the posterior of the population mean of a
#' beta-binomial model in which every examiner has an own rate: the
#' dependence of one examiner's responses, which binomial intervals
#' ignore, widens the interval. A deterministic grid posterior; it answers
#' the question of Hendricks and Neumann's approximate Bayesian computation
#' (Neumann et al. 2020, sec. 13.5.3, Table 13.4) for the examiner level of
#' dependence, not for the dependence between test items.
#'
#' Errors: those of [bbxerr()]; no `examiner`; `ngrid` out of range.
#'
#' @section Setting and notation:
#' Within one truth class (mated or non-mated) and one conclusion
#' \eqn{c}, examiner \eqn{j = 1, \dots, J}{j = 1, ..., J} gave \eqn{y_j}
#' conclusions \eqn{c} among \eqn{n_j} responses. Model:
#' \eqn{y_j \mid \pi_j \sim \mathrm{Bin}(n_j, \pi_j)}{y_j | pi_j ~ Bin(n_j,
#' pi_j)}, \eqn{\pi_j \sim \mathrm{Beta}(\mu\kappa, (1 - \mu)\kappa)}{pi_j ~
#' Beta(mu kappa, (1 - mu) kappa)}, independent; \eqn{\mu}{mu} is the
#' population mean rate (the estimand), \eqn{\kappa}{kappa} the
#' concentration (large: examiners alike). Priors: \eqn{\mu \sim U(0,
#' 1)}{mu ~ U(0, 1)} and \eqn{p(\kappa) = (1 + \kappa)^{-2}}{p(kappa) = (1 +
#' kappa)^-2} (\eqn{\kappa/(1 + \kappa)}{kappa / (1 + kappa)} uniform),
#' independent.
#'
#' @section Estimator:
#' The marginal likelihood of examiner \eqn{j} is beta-binomial, so
#' \deqn{p(\mu, \kappa \mid y) \propto p(\kappa) \prod_{j=1}^J
#' \frac{B(y_j + \mu\kappa, n_j - y_j + (1 - \mu)\kappa)}{B(\mu\kappa, (1 -
#' \mu)\kappa)},}{p(mu, kappa | y) proportional to p(kappa) prod_j B(y_j +
#' mu kappa, n_j - y_j + (1 - mu) kappa) / B(mu kappa, (1 - mu) kappa),}
#' and `est` is the median, `mean` the mean and `lo`, `hi` the
#' highest-posterior-density interval at `level` of the marginal of
#' \eqn{\mu}{mu}. Medians of the categories need not sum to 1 (the note of
#' Table 13.4). `raw` is the pooled share \eqn{\sum y_j / \sum n_j}{sum y_j
#' / sum n_j}.
#'
#' @section Algorithm:
#' A product grid of `ngrid` midpoints in \eqn{\mathrm{logit}\,\mu}{logit
#' mu} over \eqn{[\mathrm{logit}\,10^{-7}, \mathrm{logit}(1 -
#' 10^{-7})]}{[logit 1e-7, logit(1 - 1e-7)]} and `ngrid` in \eqn{\log
#' \kappa}{log kappa} over \eqn{[\log 10^{-3}, \log 10^{6}]}{[log 1e-3, log
#' 1e6]}, the priors times the Jacobians \eqn{\mu(1 - \mu)}{mu (1 - mu)}
#' and \eqn{\kappa/(1 + \kappa)^2}{kappa / (1 + kappa)^2}; log-likelihoods
#' by [lbeta()], summed over the distinct \eqn{(y_j, n_j)} pairs with
#' their multiplicity, normalised after subtracting the maximum. The
#' median is interpolated within its cell (mass uniform in the logit);
#' the HPD interval is the span of the highest cells holding `level`,
#' which assumes a unimodal marginal, with a resolution of one cell
#' (\eqn{32.2 / \mathrm{ngrid}}{32.2 / ngrid} on the logit scale). Mass
#' outside the grid is ignored. \eqn{O(\mathrm{ngrid}^2 \times
#' \text{pairs})}{O(ngrid^2 pairs)} per category.
#'
#' @section Assumptions:
#' Exchangeable examiners and, given an examiner's rate, independent
#' responses; items that several examiners saw add a dependence the model
#' does not have, so the interval is still too narrow when some items are
#' harder than others. The priors are weak but not neutral for rates near
#' 0, where few events carry little information.
#'
#' @inheritParams bbxerr
#' @param examiner The examiner of each response: labels (required; the
#'   `NULL` default is refused).
#' @param ngrid The grid points per parameter: a whole number from 20 to
#'   2000. Default `100`.
#' @return A list: `tab`, a data frame with one row per truth class and
#'   conclusion (`truth` `"mated"`/`"nonmated"`, `call` in byte order, `x`,
#'   `n`, `nexam` (examiners with responses in the class), `raw`, `est`,
#'   `mean`, `lo`, `hi`); `level`; `ngrid`.
#' @references
#'   Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical
#'   support for conclusions in fingerprint examinations. In Banks, D.,
#'   Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, chapter 13, section 13.5.3, Table 13.4. Chapman and
#'   Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
#'   \doi{10.1201/9780367527709-13}
#'
#'   Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A.
#'   and Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed., section
#'   5.3 (the hierarchical beta-binomial model). Chapman and Hall/CRC, Boca
#'   Raton.
#' @seealso [bbxerr()], [smlci()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' ex <- rep(1:30, each = 20)
#' truth <- rep(c(TRUE, FALSE), 300)
#' p <- ifelse(truth, 0.6 + rnorm(30, 0, 0.1)[ex], 0.02)
#' u <- runif(600) < p
#' call <- ifelse(runif(600) < 0.5, "inc", "excl")
#' call[u] <- "id"
#' bbxbay(truth, call, ex)$tab
#' @export
bbxbay <- function(truth, call, examiner = NULL, level = 0.95, ngrid = 100,
                   narm = FALSE) {
  fn <- "bbxbay"
  narm <- .ckflag(narm, "narm", fn)
  if (is.null(examiner)) {
    .ckstop(fn, "`examiner` must give the examiner of each response")
  }
  d <- .bbin(truth, call, examiner, narm, fn)
  level <- .xpopen(level, "level", fn)
  ngrid <- .cknum(ngrid, "ngrid", fn, min = 20, max = 2000, whole = TRUE)
  cs <- sort(unique(d$c), method = "radix")
  g <- .bbygrid(ngrid)
  rows <- list()
  for (tv in c(TRUE, FALSE)) {
    k <- d$t == tv
    e <- d$e[k]
    nj <- table(e)
    for (cc in cs) {
      yj <- table(factor(e[d$c[k] == cc], levels = names(nj)))
      f <- .bbypost(as.vector(yj), as.vector(nj), g, level)
      rows[[length(rows) + 1L]] <- data.frame(
        truth = if (tv) "mated" else "nonmated", call = cc, x = sum(yj),
        n = sum(nj), nexam = length(nj), raw = sum(yj) / sum(nj),
        est = f[["est"]], mean = f[["mean"]], lo = f[["lo"]], hi = f[["hi"]],
        stringsAsFactors = FALSE)
    }
  }
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  list(tab = tab, level = level, ngrid = ngrid)
}

#' The grid: logit(mu) and log(kappa) midpoints with log prior weights.
#' @noRd
.bbygrid <- function(m) {
  lr <- stats::qlogis(c(1e-7, 1 - 1e-7))
  h <- diff(lr) / m
  t <- lr[1L] + h * (seq_len(m) - 0.5)
  mu <- stats::plogis(t)
  kr <- log(c(1e-3, 1e6))
  lk <- kr[1L] + diff(kr) / m * (seq_len(m) - 0.5)
  ka <- exp(lk)
  list(t = t, h = h, mu = mu, lwm = log(mu) + log1p(-mu), ka = ka,
       lwk = lk - 2 * log1p(ka))
}

#' Posterior median, mean and HPD interval of mu on the grid.
#' @noRd
.bbypost <- function(y, n, g, level) {
  pr <- paste(y, n)
  u <- !duplicated(pr)
  mult <- as.vector(table(factor(pr, levels = pr[u])))
  y <- y[u]
  n <- n[u]
  m <- length(g$mu)
  lp <- matrix(0, m, m)
  for (l in seq_len(m)) {
    a <- g$mu * g$ka[l]
    b <- (1 - g$mu) * g$ka[l]
    ll <- outer(a, y, "+")
    lq <- outer(b, n - y, "+")
    z <- (lbeta(ll, lq) - lbeta(a, b)) %*% mult
    lp[, l] <- z + g$lwm + g$lwk[l]
  }
  pm <- rowSums(exp(lp - max(lp)))
  pm <- pm / sum(pm)
  cu <- cumsum(pm)
  i <- which(cu >= 0.5)[1L]
  fr <- (0.5 - (cu[i] - pm[i])) / pm[i]
  med <- stats::plogis(g$t[i] - g$h / 2 + fr * g$h)
  o <- order(pm, decreasing = TRUE)
  top <- o[seq_len(which(cumsum(pm[o]) >= level)[1L])]
  c(est = med, mean = sum(pm * g$mu),
    lo = stats::plogis(g$t[min(top)] - g$h / 2),
    hi = stats::plogis(g$t[max(top)] + g$h / 2))
}
