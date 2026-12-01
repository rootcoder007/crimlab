#' Fit and rank candidate distributions
#'
#' Fits candidate distributions to one numeric variable by maximum
#' likelihood, ranks them by AIC, and reports for each the BIC, a
#' Kolmogorov-Smirnov distance, an Anderson-Darling statistic and percentile
#' bootstrap intervals for its parameters. A Hill estimate of the tail index
#' is added for positive data. Use it to choose the model of a count of
#' offences, a sentence length or a time to reoffending before modelling it.
#'
#' @details The families and their parameters: \code{normal} (\code{mean},
#'   \code{sd}), \code{lognormal} (\code{meanlog}, \code{sdlog}),
#'   \code{exponential} (\code{rate}), \code{gamma} (\code{shape},
#'   \code{rate}), \code{weibull} (\code{shape}, \code{scale}), \code{t}
#'   (\code{location}, \code{scale}, \code{df}: a location-scale Student t),
#'   \code{pareto} (\code{xmin}, \code{alpha}, with \code{xmin} the smallest
#'   value, its maximum likelihood estimate), \code{beta} (\code{shape1},
#'   \code{shape2}) for proportions, and for counts \code{poisson}
#'   (\code{lambda}), \code{negbin} (\code{size}, \code{mu}), \code{zip}
#'   (\code{pi}, \code{lambda}) and \code{zinb} (\code{pi}, \code{size},
#'   \code{mu}), the zero-inflated forms with \code{pi} the share of
#'   structural zeros. The normal, lognormal, exponential, Pareto and Poisson
#'   estimates are closed form; the negative binomial searches its size alone
#'   (its mu estimate is the mean) by Brent's method on the log scale over
#'   (-10, 15), as \code{optimize()}; the rest are maximised on a log or logit
#'   scale by the Nelder-Mead simplex (at most 4000 evaluations, relative
#'   tolerance 1e-12) and then BFGS (at most 500 iterations, relative
#'   tolerance 1e-14, central-difference gradients), the algorithms of
#'   \code{optim()}, in the compiled core. For counts whose variance is at
#'   most their mean the negative binomial likelihood rises with the size
#'   without bound (the Poisson limit), so the maximum likelihood size is
#'   infinite and the size reported is a large finite number near the
#'   upper end of the search, \eqn{e^{15}}{exp(15)} (about 3.3e6).
#'
#' With \code{fams = NULL} every family the data allow is fitted: for whole
#' numbers of 0 or more the count families (\code{zip} and \code{zinb} only
#' when a value is 0); otherwise the positive families
#' for values above 0 (\code{exponential} for values of 0 or more) and
#' \code{beta} for values strictly between 0 and 1; and \code{normal} and
#' \code{t} always. A family named in \code{fams} that the data do not allow
#' is refused. A fit that fails (the optimiser stops at a non-finite
#' likelihood) is a row with \code{converged = FALSE} and no statistics.
#'
#' AIC is \eqn{2p - 2\ell}{2p - 2 loglik} and BIC \eqn{p \log n -
#' 2\ell}{p log n - 2 loglik}, \eqn{p} the parameters and \eqn{\ell}{loglik} the
#' maximised log-likelihood; the smaller, the better the trade of fit
#' against parameters. With \eqn{u_i = \hat F(x_{(i)})}{u_i = F(x_(i))}
#' the fitted distribution function at the sorted values,
#' \deqn{KS = \max_i \max\Big(\frac{i}{n} - u_i, \ u_i - \frac{i - 1}{n}\Big),
#'   \qquad AD = -n - \frac{1}{n} \sum_{i=1}^{n} (2i - 1)\big[\log u_i +
#'   \log(1 - u_{n+1-i})\big];}{KS = max_i max(i/n - u_i, u_i - (i - 1)/n),
#'   AD = -n - (1/n) sum_i (2i - 1) [log u_i + log(1 - u_(n+1-i))];}
#' for the count families `ks` is the largest \eqn{|F_n(k) - \hat F(k)|}{|Fn(k)
#' - F(k)|} over the whole numbers \eqn{k} and `ad` is `NA`. The
#' Kolmogorov-Smirnov and Anderson-Darling statistics use the fitted
#' parameters, so their usual null distributions do not apply; they rank
#' fits, they are not tests. The bootstrap resamples the data \code{nboot}
#' times and refits; the interval is the percentile interval at
#' \code{conflvl}. The Hill estimator uses the \code{k} largest values
#' (default \eqn{\lfloor\sqrt n\rfloor}{floor(sqrt(n))}):
#' \deqn{\hat\alpha = \frac{k}{\sum_{i=1}^{k} \log(x_{(n-i+1)} /
#'   x_{(n-k)})},}{alpha = k / sum_(i = 1..k) log(x_(n-i+1) / x_(n-k)),}
#' with the asymptotic interval \eqn{\hat\alpha (1 \pm z / \sqrt k)}{alpha
#' (1 +- z / sqrt(k))}. A smaller \eqn{\hat\alpha}{alpha} is a heavier
#' tail: below 2 the variance is infinite and means of samples are unstable.
#'
#' Missing values are dropped and counted (\code{nmiss}). Errors: \code{x}
#' not numeric, an infinite value, fewer than five values, all values equal,
#' an unknown family or one the data do not allow. The bootstrap is drawn
#' from R's generator seeded with \code{seed} for this call only; the
#' session's random stream is left as it was.
#'
#' @param x Numeric vector, the variable.
#' @param fams Character vector of families (see Details), or \code{NULL}
#'   for every family the data allow.
#' @param nboot Whole number from 0 to 100,000, default 200: bootstrap
#'   resamples (0 for none).
#' @param conflvl Number in (0, 1), default 0.95: the bootstrap and Hill
#'   interval level.
#' @param seed Whole number, default 1: the seed of the bootstrap.
#' @param k Whole number from 2 to \eqn{n - 1}{n - 1} or \code{NULL}: the
#'   upper order statistics of the Hill estimate. \code{NULL}, the default,
#'   takes \eqn{\lfloor\sqrt n\rfloor}{floor(sqrt(n))}.
#' @section Setting and notation:
#' Values \eqn{x_1, \dots, x_n}{x_1, ..., x_n} (the non-missing ones), taken as
#' independent draws from one distribution; a family \eqn{F(\cdot;
#' \vartheta)}{F(.; theta)} with \eqn{p}{p} parameters,
#' \eqn{\hat\vartheta}{theta_hat} its maximum likelihood estimate,
#' \eqn{\ell}{loglik} the maximised log-likelihood, \eqn{x_{(i)}}{x_(i)} the
#' order statistics, \eqn{F_n}{Fn} the empirical distribution function,
#' \eqn{B}{B} = `nboot` resamples.
#'
#' @section Assumptions:
#' The values are independent and identically distributed; AIC and BIC
#' compare the families as approximations, and the best by AIC need not be
#' adequate (look at `ks` and `ad`, and at the data). The Hill estimator
#' assumes a Pareto-type tail above the \eqn{k}{k}-th largest value; its
#' interval is asymptotic and its value moves with \eqn{k}{k}. The
#' percentile bootstrap intervals are rough for \eqn{B}{B} below about
#' 1000 and for parameters near a boundary.
#'
#' @inheritParams freqtbl
#' @return A list of class \code{c("dstfit", "list")}:
#'   \describe{
#'     \item{\code{table}}{data frame, one row per family ranked by AIC:
#'       \code{rank}, \code{family}, \code{npar}, \code{loglik}, \code{aic},
#'       \code{bic}, \code{ks}, \code{ad}, \code{converged} and
#'       \code{params} (the estimates as text).}
#'     \item{\code{fits}}{named list of the estimates (named numeric vectors)
#'       of the converged fits.}
#'     \item{\code{boot}}{data frame: \code{family}, \code{param},
#'       \code{estimate}, \code{lower}, \code{upper} (\code{NA} without a
#'       bootstrap).}
#'     \item{\code{hill}}{list: \code{k}, \code{alpha}, \code{lower},
#'       \code{upper}, or \code{NULL} for data that are not all positive or
#'       fewer than ten values.}
#'     \item{\code{x}, \code{nmiss}, \code{discrete}, \code{conflvl}}{the
#'       data used (sorted), the count dropped, whether the data are counts,
#'       and the level.}
#'   }
#' @references
#'   Hill, B. M. (1975). A simple general approach to inference about the
#'   tail of a distribution. \emph{The Annals of Statistics}, 3(5),
#'   1163-1174. \doi{10.1214/aos/1176343247}
#'
#'   Anderson, T. W. and Darling, D. A. (1954). A test of goodness of fit.
#'   \emph{Journal of the American Statistical Association}, 49(268),
#'   765-769. \doi{10.1080/01621459.1954.10501232}
#'
#'   Nelder, J. A. and Mead, R. (1965). A simplex method for function
#'   minimization. \emph{The Computer Journal}, 7(4), 308-313.
#'   \doi{10.1093/comjnl/7.4.308}
#'
#'   Akaike, H. (1974). A new look at the statistical model identification.
#'   \emph{IEEE Transactions on Automatic Control}, 19(6), 716-723.
#'   \doi{10.1109/TAC.1974.1100705}
#' @seealso \code{\link{profcols}} for the column's summaries.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- stats::rgamma(300, shape = 2, rate = 0.5) # simulated
#' f <- dstfit(x, nboot = 20)
#' f
#' f$fits$gamma
#'
#' # simulated counts with extra zeros
#' n <- ifelse(stats::runif(300) < 0.3, 0, stats::rpois(300, 4))
#' dstfit(n, nboot = 0)$table[, c("family", "aic")]
#'
#' # a family the data do not allow
#' try(dstfit(c(-1, 2, 3, 4, 5), fams = "gamma"))
#' @export
dstfit <- function(x, fams = NULL, nboot = 200L, conflvl = 0.95, seed = 1L,
                   k = NULL) {
  f <- "dstfit"
  v <- .dfx(x, f)
  x <- v$x
  nboot <- .dfnb(nboot, f)
  conflvl <- .dfcl(conflvl, f)
  fm <- .dfams()
  disc <- all(x >= 0 & x == round(x))
  fams <- .dffams(fams, x, fm, f)
  fits <- list()
  rows <- lapply(fams, .dfone, x = x, fm = fm)
  for (r in rows) if (!is.null(r$p)) fits[[r$row$family]] <- r$p
  tab <- do.call(rbind, lapply(rows, `[[`, "row"))
  tab <- tab[order(tab$aic, na.last = TRUE), , drop = FALSE]
  tab <- cbind(rank = seq_len(nrow(tab)), tab)
  rownames(tab) <- NULL
  fits <- fits[intersect(tab$family, names(fits))]
  boot <- .dfboot(fits, x, fm, nboot, conflvl, seed, f)
  hill <- .dfhill(x, k, conflvl, f)
  structure(
    list(table = tab, fits = fits, boot = boot, hill = hill, x = x,
         nmiss = v$nmiss, discrete = disc, conflvl = conflvl),
    class = c("dstfit", "list")
  )
}

#' @rdname dstfit
#' @export
print.dstfit <- function(x, ...) {
  t <- x$table
  cat("Distributions fitted by maximum likelihood:", length(x$x), "values\n")
  print(t[c("rank", "family", "npar", "loglik", "aic", "bic", "ks", "ad",
            "params")], row.names = FALSE, digits = 4)
  if (!is.null(x$hill)) {
    cat(sprintf("Hill tail index (k = %d): %.3g (%.3g to %.3g)\n", x$hill$k,
                x$hill$alpha, x$hill$lower, x$hill$upper))
  }
  invisible(x)
}

#' The families: names, whether they are for counts, what they need, their
#' parameters.
#' @noRd
.dfams <- function() {
  pos <- "every value above 0"
  cn <- "counts (whole numbers, 0 or more)"
  z <- "counts with at least one zero"
  list(
    name = c("normal", "lognormal", "exponential", "gamma", "weibull", "t",
             "pareto", "beta", "poisson", "negbin", "zip", "zinb"),
    disc = c(rep(FALSE, 8L), rep(TRUE, 4L)),
    need = c("numbers", pos, "no value below 0", pos, pos, "numbers", pos,
             "every value between 0 and 1, exclusive", cn, cn, z, z),
    par = list(
      c("mean", "sd"), c("meanlog", "sdlog"), "rate", c("shape", "rate"),
      c("shape", "scale"), c("location", "scale", "df"), c("xmin", "alpha"),
      c("shape1", "shape2"), "lambda", c("size", "mu"), c("pi", "lambda"),
      c("pi", "size", "mu")
    )
  )
}

#' dstfit(): `x` checked, its missing values counted and dropped, sorted
#' @noRd
.dfx <- function(x, f) {
  if (!is.numeric(x) || is.object(x)) {
    .ckstop(f, "`x` must be a numeric vector")
  }
  if (any(is.infinite(x))) .ckstop(f, "`x` has an infinite value")
  nmiss <- sum(is.na(x))
  x <- sort(as.numeric(x[!is.na(x)]))
  if (length(x) < 5L) {
    .ckstop(f, "`x` needs at least five values that are not missing")
  }
  if (length(unique(x)) < 2L) {
    .ckstop(
      f,
      "every value of `x` is the same; there is no distribution to fit"
    )
  }
  list(x = x, nmiss = nmiss)
}

#' `nboot` checked as one whole number from 0 to 100,000.
#' @noRd
.dfnb <- function(nboot, f) {
  nboot <- .ckn(nboot, "nboot", f, integer = TRUE)
  if (length(nboot) != 1L || is.na(nboot) || nboot < 0 || nboot > 1e5) {
    .ckstop(f, "`nboot` must be one whole number from 0 to 1e+05")
  }
  nboot
}

#' `conflvl` checked as one number strictly between 0 and 1.
#' @noRd
.dfcl <- function(conflvl, f) {
  conflvl <- .ckn(conflvl, "conflvl", f)
  if (length(conflvl) != 1L || is.na(conflvl) || conflvl <= 0 ||
        conflvl >= 1) {
    .ckstop(f, "`conflvl` must be a single number strictly between 0 and 1")
  }
  conflvl
}

#' the families asked for (by default every one the data allow), each
#' checked against what it needs
#' @noRd
.dffams <- function(fams, x, fm, f) {
  pos <- all(x > 0)
  cnt <- all(x >= 0 & x == round(x))
  okf <- c(TRUE, pos, all(x >= 0), pos, pos, TRUE, pos, all(x > 0 & x < 1),
           cnt, cnt, cnt && any(x == 0), cnt && any(x == 0))
  if (is.null(fams)) {
    fams <- fm$name[okf & (fm$disc | !cnt | fm$name %in% c("normal", "t"))]
  }
  fams <- .ckargs(fams, fm$name, "fams", f)
  for (nm in fams) {
    if (!okf[fm$name == nm]) {
      .ckstop(f, "`%s` needs %s", nm, fm$need[fm$name == nm])
    }
  }
  fams
}

#' one family fitted: its row of the table and its parameters (NULL when
#' the fit failed)
#' @noRd
.dfone <- function(nm, x, fm) {
  n <- length(x)
  i <- match(nm, fm$name)
  p <- .Call(C_clab_r_dfit, i - 1L, x)
  if (is.null(p)) {
    return(list(row = data.frame(
      family = nm, npar = NA_integer_, loglik = NA_real_, aic = NA_real_,
      bic = NA_real_, ks = NA_real_, ad = NA_real_, converged = FALSE,
      params = "", stringsAsFactors = FALSE
    ), p = NULL))
  }
  names(p) <- fm$par[[i]]
  g <- .Call(C_clab_r_dfgof, i - 1L, x, p)
  list(row = data.frame(
    family = nm, npar = length(p), loglik = g[1L],
    aic = 2 * length(p) - 2 * g[1L], bic = log(n) * length(p) - 2 * g[1L],
    ks = g[2L], ad = g[3L], converged = TRUE,
    params = toString(sprintf("%s = %s", names(p), format(signif(p, 4)))),
    stringsAsFactors = FALSE
  ), p = p)
}

#' the bootstrap intervals of every fitted family's parameters
#' @noRd
.dfboot <- function(fits, x, fm, nboot, conflvl, seed, f) {
  n <- length(x)
  a <- (1 - conflvl) / 2
  idx <- if (nboot > 0L) {
    seed <- .ckseed(seed, "seed", f)
    .clseed(seed, lapply(names(fits), function(nm) {
      vapply(seq_len(nboot), function(b) sample.int(n, n, replace = TRUE),
             integer(n))
    }))
  }
  do.call(rbind, c(
    list(data.frame(family = character(), param = character(),
                    estimate = numeric(), lower = numeric(), upper = numeric(),
                    stringsAsFactors = FALSE)),
    lapply(seq_along(fits), function(j) {
      p <- fits[[j]]
      lim <- if (nboot > 0L) {
        .Call(C_clab_r_dfboot, match(names(fits)[j], fm$name) - 1L, x,
              matrix(idx[[j]], nrow = n), a)
      } else {
        matrix(NA_real_, 2L, length(p))
      }
      data.frame(family = names(fits)[j], param = names(p),
                 estimate = unname(p), lower = lim[1L, ], upper = lim[2L, ],
                 stringsAsFactors = FALSE)
    })
  ))
}

#' the Hill estimate of the tail index, for ten or more positive values
#' @noRd
.dfhill <- function(x, k, conflvl, f) {
  n <- length(x)
  if (n < 10L || !all(x > 0)) {
    return(NULL)
  }
  kk <- if (is.null(k)) floor(sqrt(n)) else .dfk(k, n, f)
  h <- .Call(C_clab_r_dfhill, x, as.integer(kk), conflvl)
  if (is.na(h[1L])) {
    warning(f, ": the ", kk, " largest values equal the value below them: ",
            "no Hill estimate.", call. = FALSE)
  }
  list(k = as.integer(kk), alpha = h[1L], lower = h[2L], upper = h[3L])
}

#' `k` checked as one whole number from 2 to n - 1.
#' @noRd
.dfk <- function(k, n, f) {
  v <- .ckn(k, "k", f, integer = TRUE)
  if (length(v) != 1L || is.na(v) || v < 2 || v > n - 1) {
    .ckstop(f, "`k` must be one whole number from 2 to %s", format(n - 1))
  }
  v
}
