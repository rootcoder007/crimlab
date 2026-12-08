#' Average treatment effects by ranked predicted effect
#'
#' Sorts the rows into `q` groups by their predicted treatment effect
#' (quintiles by default), within each fold of the cross-fitting, and
#' estimates the average treatment effect of each group by the mean of
#' the doubly robust (AIPW) scores of its rows, with the differences from
#' the first group, their tests and Romano-Wolf adjusted p-values from
#' [wystep()] (Chernozhukov et al. 2025; Golub Capital Social Impact Lab
#' 2023, sec. 4.2.2.1). Rising group effects are evidence that the predicted
#' effects sort the rows by their true effects.
#'
#' The predicted effect `tau` of a row must come from a model fitted
#' without that row's fold (as [cfrst()] returns): then no row's outcome
#' is used both to rank it and to estimate its group's effect. The
#' function cannot check this. A `tau` fitted on the same rows (the `tau`
#' of [ulcate()]) ranks rows by their own noise and exaggerates the
#' spread of the group effects. The function does not fit `tau` or the
#' nuisances.
#'
#' @section Setting and notation:
#' Row \eqn{i} has covariates \eqn{X_i}, treatment \eqn{D_i}, potential
#' outcomes \eqn{Y_i(0), Y_i(1)} (SUTVA), fold \eqn{k(i)} and a predicted
#' effect \eqn{\hat\tau_i = \hat\tau_{-k(i)}(X_i)}{tau_i = tau_-k(i)(X_i)}
#' from a model fitted without fold \eqn{k(i)}. With \eqn{n_k} rows in
#' fold \eqn{k} and \eqn{r_i} the rank of \eqn{\hat\tau_i}{tau_i} among
#' them (tied rows share the mean of their ranks), the group of row
#' \eqn{i} is
#' \deqn{G_i = \min\{q, \lceil q\, r_i / n_k \rceil\},}{G_i = min(q,
#'   ceiling(q r_i / n_k)),}
#' group 1 holding the smallest predicted effects. Given the fitted
#' ranking, the estimand of group \eqn{g} is \eqn{\theta_g = E[Y_i(1) -
#' Y_i(0) \mid G_i = g]}{theta_g = E[Y_i(1) - Y_i(0) | G_i = g]}.
#'
#' @section Estimator, variance and intervals:
#' With the effect score \eqn{\hat\Gamma_i}{G_i} of [blproj()] and
#' \eqn{n_g} rows in group \eqn{g},
#' \deqn{\hat\theta_g = \frac{1}{n_g} \sum_{i: G_i = g} \hat\Gamma_i,
#'   \quad \widehat{se}_g^2 = \frac{1}{n_g (n_g - 1)} \sum_{i: G_i = g}
#'   (\hat\Gamma_i - \hat\theta_g)^2,}{theta_g = mean of G_i over the
#'   group, se_g^2 = var(G_i over the group) / n_g,}
#' which is the regression of the scores on the group indicators with
#' the HC2 covariance, as the tutorial computes it. The interval is
#' \eqn{\hat\theta_g \pm z_{1 - (1 - level)/2}\, \widehat{se}_g}{theta_g
#' +- qnorm(1 - (1 - level) / 2) se_g}. Consistency needs
#' unconfoundedness given \eqn{X_i}, overlap and cross-fitted nuisances,
#' as in [polval()].
#'
#' @section Tests of differences:
#' For \eqn{g = 2, \dots, q}{g = 2..q}, \eqn{\hat\delta_g = \hat\theta_g
#' - \hat\theta_1}{delta_g = theta_g - theta_1} with \eqn{\widehat{se}^2 =
#' \widehat{se}_g^2 + \widehat{se}_1^2}{se^2 = se_g^2 + se_1^2} (the
#' groups share no row), \eqn{z_g = \hat\delta_g /
#' \widehat{se}}{z_g = delta_g / se} and the two-sided normal p-value
#' `p` of \eqn{H_0: \theta_g = \theta_1}{H0: theta_g = theta_1}
#' (asymptotic). The adjusted p-values `padj` control the family-wise
#' error rate over the \eqn{q - 1} differences by the stepdown of Romano
#' and Wolf (2005) as [wystep()] computes it: `nrep` draws
#' \eqn{\delta^*}{delta^(*)}
#' from the estimated joint null distribution of the differences,
#' \deqn{\delta^* \sim N(0, \Sigma), \quad \Sigma_{gg} =
#'   \widehat{se}_g^2 + \widehat{se}_1^2, \quad \Sigma_{gh} =
#'   \widehat{se}_1^2 \; (g \ne h),}{delta* ~ N(0, S), S_gg = se_g^2 +
#'   se_1^2, S_gh = se_1^2 for g != h,}
#' each divided by its standard error, are passed as the null statistics
#' with the \eqn{z_g} as the observed ones. With `nrep = 0` no draws are
#' made and `padj` is `NA`.
#'
#' @section Algorithm:
#' (1) The scores \eqn{\hat\Gamma_i}{G_i} (or `score` as given). (2) In
#' each fold the mid-ranks of \eqn{\hat\tau}{tau} and the groups
#' \eqn{G_i}{G_i}. (3) The group means and standard errors, the
#' differences and their \eqn{z}{z}. (4) With `nrep` above 0, the normal
#' draws from R's generator seeded with `seed` (the caller's stream
#' restored) and the stepdown of [wystep()]. Closed forms besides the
#' draws; \eqn{O(n \log n + \mathrm{nrep}\, q^2)}{O(n log n + nrep q^2)}.
#'
#' @section Assumptions:
#' Unconfoundedness given \eqn{X_i}{X_i}, overlap, independent rows, and
#' rankings and nuisances fitted without the row's fold. The groups are
#' defined by the fitted ranking, so \eqn{\theta_g}{theta_g} is an effect
#' of that ranking, not of a population subgroup fixed in advance; the
#' normal intervals ignore the randomness of the ranking itself.
#'
#' @section Edge cases:
#' Missing values are refused. Rows with equal `tau` in a fold fall in
#' one group, so groups can differ in size; a group with fewer than two
#' rows is refused. The groups do not depend on the order of the rows.
#'
#' @param tau The predicted effect of each row, from a model fitted
#'   without the row's fold.
#' @param fold `NULL` for one ranking of all the rows, or the fold of
#'   each row (numbers, text or a factor): rows are ranked within folds.
#' @inheritParams blproj
#' @inheritParams polval
#' @param q The number of groups: a whole number, at least 2. Default `5`.
#' @param nrep The draws for the adjusted p-values: a whole number, 0
#'   for none. Default `10000`.
#' @param seed The seed of the draws; the random number state is
#'   restored afterwards. Default `1`.
#' @return An object of class `cateq`, a list: `grp`, a data frame with
#'   a row per group: `group`, `n`, `tau` (the mean predicted effect),
#'   `est`, `se`, `lo`, `hi`; `dif`, a data frame with a row per group
#'   from the second: `group`, `est` (the difference from group 1), `se`,
#'   `z`, `p`, `padj`; `group`, the group of each row; `q`; `nrep`;
#'   `level`.
#' @references
#'   Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I.
#'   (2025). Fisher-Schultz lecture: generic machine learning inference
#'   on heterogeneous treatment effects in randomized experiments, with
#'   an application to immunization in India. *Econometrica*, 93(4),
#'   1121-1164. \doi{10.3982/ECTA19303}
#'
#'   Romano, J. P. and Wolf, M. (2005). Stepwise multiple testing as
#'   formalized data snooping. *Econometrica*, 73(4), 1237-1282.
#'   \doi{10.1111/j.1468-0262.2005.00615.x}
#'
#'   Golub Capital Social Impact Lab (2023). *Machine Learning-based
#'   Causal Inference Tutorial* (version of 11 May 2023).
#'   <https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>
#' @seealso [cfrst()] for out-of-fold effects, [catcal()], [blproj()],
#'   [ratetc()], [wystep()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' n <- 600
#' x <- runif(n)
#' d <- rbinom(n, 1, 0.5)
#' y <- d * 2 * x + rnorm(n)
#' fold <- rep(1:3, length.out = n)
#' tau <- 2 * x + rnorm(n, sd = 0.3)  # stands for an out-of-fold fit
#' r <- cateq(tau, fold, y, d, m1 = 1, m0 = 0, ps = 0.5, nrep = 500)
#' r
#' plot(r)
#' @export
cateq <- function(tau, fold = NULL, y = NULL, d = NULL, m1 = NULL,
                  m0 = NULL, ps = NULL, score = NULL, q = 5, nrep = 10000,
                  seed = 1, level = 0.95) {
  fn <- "cateq"
  lv <- .pqlv(level, fn)
  q <- .cknum(q, "q", fn, min = 2, whole = TRUE)
  nrep <- .cknum(nrep, "nrep", fn, min = 0, whole = TRUE)
  seed <- .ckseed(seed, "seed", fn)
  g <- .pqdf(fn, y, d, m1, m0, ps, score)
  n <- length(g)
  tau <- .pqvec(tau, "tau", fn, n)
  grp <- .pqgrp(fn, tau, .pqfold(fn, fold, n), q)
  # the means and variances of each group (src/bgrpmv.cpp)
  a <- .Call(C_clab_r_grpmv, as.double(g), grp, as.integer(q))
  ng <- a$n
  est <- a$mean
  se <- sqrt(a$var / ng)
  tb <- cbind(group = seq_len(q), n = ng,
              tau = .Call(C_clab_r_grpmv, as.double(tau), grp,
                          as.integer(q))$mean,
              .pqci(seq_len(q), est, se, lv)[, 2:5])
  de <- est[-1L] - est[1L]
  ds <- sqrt(se[-1L]^2 + se[1L]^2)
  z <- de / ds
  dif <- data.frame(group = seq_len(q)[-1L], est = de, se = ds, z = z,
                    p = 2 * stats::pnorm(-abs(z)), padj = NA_real_)
  if (nrep > 0 && all(is.finite(z))) {
    s <- diag(se[-1L]^2, q - 1L) + se[1L]^2
    nul <- .clseed(seed, matrix(stats::rnorm(nrep * (q - 1L)), nrep) %*%
                     chol(s))
    dif$padj <- wystep(z, sweep(nul, 2L, ds, "/"))[["padj"]]
  }
  structure(list(grp = tb, dif = dif, group = grp, q = q, nrep = nrep,
                 level = lv), class = "cateq")
}

#' @rdname cateq
#' @param x A result of `cateq()`.
#' @param ... For `plot()`, graphical parameters passed on.
#' @export
print.cateq <- function(x, ...) {
  cat("cateq: average treatment effects in ", x[["q"]],
      " groups ranked by predicted effect, ", length(x[["group"]]),
      " rows\n", sep = "")
  print(x[["grp"]], row.names = FALSE, digits = 4)
  cat("differences from group 1:\n")
  print(x[["dif"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' @rdname cateq
#' @export
plot.cateq <- function(x, ...) {
  .pck(x, "cateq", "grp")
  g <- x[["grp"]]
  graphics::plot(g$group, g$est, ylim = range(g$lo, g$hi), pch = 19,
                 xaxt = "n", xlab = "Group by predicted effect",
                 ylab = "Average treatment effect", ...)
  graphics::axis(1, g$group)
  graphics::segments(g$group, g$lo, g$group, g$hi)
  graphics::abline(h = 0, lty = 3)
  invisible(x)
}

# The group of each row: within each fold, the rows ranked by `tau`
# (ties share a rank) and cut into q groups of equal size.
.pqgrp <- function(fn, tau, fold, q) {
  # the ranks within each fold and their groups (C_clab_r_pqgrp, src/bwcb.cpp)
  g <- .Call(C_clab_r_pqgrp, as.double(tau), as.integer(fold), as.double(q))
  if (any(tabulate(g, q) < 2L)) {
    .ckstop(fn, "group %d has fewer than two rows: `tau` has too few %s",
            which(tabulate(g, q) < 2L)[1L],
            "distinct values or rows for `q` groups")
  }
  g
}

# The fold of each row as whole numbers from 1; NULL is one fold.
.pqfold <- function(fn, fold, n) {
  if (is.null(fold)) return(rep(1L, n))
  if (is.factor(fold) || is.character(fold)) {
    fold <- match(fold, unique(fold))
  }
  f <- as.vector(.cknum(fold, "fold", fn, scalar = FALSE))
  if (length(f) != n) {
    .ckstop(fn, "`fold` must have one value per observation, %d", n)
  }
  as.integer(match(f, sort(unique(f))))
}
