#' Support vector machines with a choice of kernel and several classes
#'
#' C-classification (Cortes and Vapnik 1995) with the linear,
#' polynomial, radial or sigmoid kernel, for two or more classes (one
#' machine per pair of classes and a vote, as LIBSVM does). It extends
#' [svmfit()], which is compiled but has the radial kernel and two
#' classes only (James et al. 2021, ch. 9; Hastie et al. 2009, ch. 12).
#'
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns), no missing values.
#' @param y The classes: a factor, text, logical or numeric values.
#' @param kernel `"radial"`, `"linear"`, `"polynomial"` or `"sigmoid"`.
#' @param cost The bound \eqn{C}: one positive number.
#' @param gamma,coef0,degree The kernel's parameters: `gamma` `NULL` for
#'   \eqn{1/p}, `coef0` a number, `degree` a whole number from 1.
#' @param eps The tolerance of the optimality conditions.
#' @param maxit The most iterations of each machine.
#' @param newx `NULL`, or rows to forecast.
#' @param object,x A `svmkr` object (for the methods).
#' @param type For `predict()`: `"class"` or `"dec"` (the decision values,
#'   one column per pair).
#' @param ... Not used.
#' @details
#' \section{Kernels and estimator}{
#' \eqn{K(u, v)} is \eqn{u^\top v}{u'v} (linear), \eqn{(\gamma u^\top v +
#' c_0)^d}{(gamma u'v + coef0)^degree} (polynomial), \eqn{\exp(-\gamma
#' \lVert u - v \rVert^2)}{exp(-gamma ||u - v||^2)} (radial) or
#' \eqn{\tanh(\gamma u^\top v + c_0)}{tanh(gamma u'v + coef0)} (sigmoid,
#' not positive semi-definite for every parameter). For a pair of
#' classes, coded \eqn{y_i = +1} (the later class) and \eqn{-1}, the
#' coefficients solve
#' \deqn{\min_\alpha \tfrac12 \sum_{i,j} \alpha_i \alpha_j y_i y_j
#' K(x_i, x_j) - \sum_i \alpha_i, \quad 0 \le \alpha_i \le C, \ \sum_i
#' y_i \alpha_i = 0}{min (1/2) sum_ij a_i a_j y_i y_j K(x_i, x_j) - sum_i
#' a_i, 0 <= a_i <= C, sum_i y_i a_i = 0}
#' and the decision value is \eqn{f(x) = \sum_i \alpha_i y_i K(x_i, x) -
#' \rho}{f(x) = sum_i a_i y_i K(x_i, x) - rho}: positive for the later
#' class. Each row's class is that of most pairwise wins, the first in
#' level order among ties (LIBSVM's rule).
#' }
#' \section{Algorithm, assumptions and what is not done}{
#' Sequential minimal optimisation with the second-order working-set
#' selection of Fan, Chen and Lin (2005): the pair \eqn{(i, j)} of
#' largest violation and largest second-order decrease is updated in
#' closed form, a non-positive curvature replaced by \eqn{10^{-12}}{1e-12},
#' until the maximal violation is below `eps`; \eqn{\rho}{rho} is the mean
#' of \eqn{y_i \nabla_i}{y_i grad_i} over the free coefficients (the
#' midpoint of the bounds when none is free). Written in R: each machine
#' holds its kernel matrix (\eqn{n_{kl}^2}{n^2} numbers), so it suits a
#' few thousand rows. No probabilities (Platt scaling: use [rcalib()] on
#' the decision values), no class weights, no regression (SVR), no
#' scaling of `x`: standardise it first. With `kernel = "radial"` and two
#' classes it solves the problem [svmfit()] solves.
#' }
#' @return An object of class `svmkr`, a list: `class` (forecasts at the
#'   rows of `x`), `conf`, `pairs` (a data frame of the pairs of classes
#'   and, for each, `nsv`, `rho`, `iter` and `conv`), `mdl` (per pair the
#'   support vectors and their \eqn{\alpha_i y_i}{a_i y_i}), `kernel`,
#'   `cost`, `gamma`, `coef0`, `degree`, `lev`; with `newx`, `pred`.
#'   `predict()` returns the classes or decision values at `newx`;
#'   `print()` returns the object invisibly.
#' @references
#'   Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
#'   Learning*, 20(3), 273-297. \doi{10.1007/BF00994018}
#'
#'   Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
#'   using second order information for training support vector machines.
#'   *Journal of Machine Learning Research*, 6, 1889-1918.
#'
#'   Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support
#'   vector machines. *ACM Transactions on Intelligent Systems and
#'   Technology*, 2(3), 27. \doi{10.1145/1961189.1961199}
#'
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, ch. 9. \doi{10.1007/978-1-0716-1418-1}
#' @seealso [svmfit()], [rcalib()].
#' @examples
#' set.seed(1)
#' x <- cbind(a = rnorm(120), b = rnorm(120))
#' y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 > 1.5, "far",
#'                    ifelse(x[, 1] > 0, "east", "west")))
#' f <- svmkr(x, y, "polynomial", degree = 2, cost = 5)
#' f$conf
#' @export
svmkr <- function(x, y, kernel = c("radial", "linear", "polynomial",
                                   "sigmoid"),
                  cost = 1, gamma = NULL, coef0 = 0, degree = 3,
                  eps = 0.001, maxit = 1e5, newx = NULL) {
  fn <- "svmkr"
  kernel <- .ckmarg("kernel", fn)
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  cl <- .lrncls(y, nrow(X), fn)
  kp <- list(kernel = kernel,
             gamma = if (is.null(gamma)) 1 / ncol(X) else
               .cknum(gamma, "gamma", fn, positive = TRUE),
             coef0 = .cknum(coef0, "coef0", fn),
             degree = .cknum(degree, "degree", fn, min = 1, whole = TRUE))
  cost <- .cknum(cost, "cost", fn, positive = TRUE)
  eps <- .cknum(eps, "eps", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  K <- length(cl$lev)
  pr <- utils::combn(K, 2L)
  mdl <- vector("list", ncol(pr))
  for (q in seq_len(ncol(pr))) {
    i <- which((cl$k + 1L) %in% pr[, q])
    yy <- ifelse(cl$k[i] + 1L == pr[2L, q], 1, -1)
    mdl[[q]] <- .svsmo(X[i, , drop = FALSE], yy, cost, kp, eps, maxit)
  }
  if (!all(vapply(mdl, `[[`, NA, "conv"))) {
    warning("svmkr: a machine did not converge in ", maxit, " iterations",
            call. = FALSE)
  }
  o <- c(kp, list(cost = cost, lev = cl$lev, pr = pr, mdl = mdl, xi = xi))
  o$pairs <- data.frame(first = cl$lev[pr[1L, ]], second = cl$lev[pr[2L, ]],
                        nsv = vapply(mdl, function(m) nrow(m$sv), 0),
                        rho = vapply(mdl, `[[`, 0, "rho"),
                        iter = vapply(mdl, `[[`, 0, "iter"),
                        conv = vapply(mdl, `[[`, NA, "conv"))
  class(o) <- "svmkr"
  o$class <- predict.svmkr(o, X)
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], cl$lev),
                  forecast = o$class)
  if (!is.null(newx)) o$pred <- predict.svmkr(o, newx)
  o
}

#' the kernel between the rows of A and of B
#' @noRd
.svk <- function(A, B, kp) {
  if (kp$kernel == "radial") {
    # squared distances summed directly, not by norm expansion
    D <- apply(B, 1L, function(b) colSums((t(A) - b)^2))
    return(exp(-kp$gamma * matrix(D, nrow(A))))
  }
  G <- tcrossprod(A, B)
  switch(kp$kernel, linear = G,
         polynomial = (kp$gamma * G + kp$coef0)^kp$degree,
         sigmoid = tanh(kp$gamma * G + kp$coef0))
}

#' one machine by SMO with second-order working-set selection
#' @noRd
.svsmo <- function(X, y, C, kp, eps, maxit) {
  n <- length(y)
  Kx <- .svk(X, X, kp)
  Q <- Kx * outer(y, y)
  a <- numeric(n)
  G <- rep(-1, n)
  it <- 0L
  conv <- FALSE
  while (it < maxit) {
    up <- (y > 0 & a < C) | (y < 0 & a > 0)
    lo <- (y > 0 & a > 0) | (y < 0 & a < C)
    v <- -y * G
    if (!any(up) || !any(lo)) {
      conv <- TRUE
      break
    }
    i <- which(up)[which.max(v[up])]
    if (v[i] - min(v[lo]) < eps) {
      conv <- TRUE
      break
    }
    cand <- which(lo & v < v[i])
    b <- v[i] - v[cand]
    ai <- Kx[i, i] + diag(Kx)[cand] - 2 * Kx[i, cand]
    ai[ai <= 0] <- 1e-12
    j <- cand[which.min(-b^2 / ai)]
    it <- it + 1L
    a <- .svstep(a, G, Q, y, i, j, C)
    G <- G + Q[, c(i, j)] %*% (a[c(i, j)] - attr(a, "old"))
    G <- drop(G)
    attr(a, "old") <- NULL
  }
  # rho as LIBSVM computes it: the mean over free coefficients, else the
  # midpoint of the bounds the others give
  v <- y * G
  fr <- a > 0 & a < C
  ub <- c((a >= C & y < 0) | (a <= 0 & y > 0))
  lb <- c((a >= C & y > 0) | (a <= 0 & y < 0))
  rho <- if (any(fr)) mean(v[fr]) else {
    (min(c(v[ub], Inf)) + max(c(v[lb], -Inf))) / 2
  }
  sv <- a > 0
  list(sv = X[sv, , drop = FALSE], ay = (a * y)[sv], rho = rho, iter = it,
       conv = conv)
}

#' the analytic update of the pair (i, j) (LIBSVM's), with the old values
#' in the attribute "old"
#' @noRd
.svstep <- function(a, G, Q, y, i, j, C) {
  old <- a[c(i, j)]
  ai <- a[i]
  aj <- a[j]
  if (y[i] != y[j]) {
    qd <- Q[i, i] + Q[j, j] + 2 * Q[i, j]
    if (qd <= 0) qd <- 1e-12
    d <- (-G[i] - G[j]) / qd
    df <- ai - aj
    ai <- ai + d
    aj <- aj + d
    if (df > 0) {
      if (aj < 0) {
        aj <- 0
        ai <- df
      }
    } else if (ai < 0) {
      ai <- 0
      aj <- -df
    }
    if (df > 0) {
      if (ai > C) {
        ai <- C
        aj <- C - df
      }
    } else if (aj > C) {
      aj <- C
      ai <- C + df
    }
  } else {
    qd <- Q[i, i] + Q[j, j] - 2 * Q[i, j]
    if (qd <= 0) qd <- 1e-12
    d <- (G[i] - G[j]) / qd
    sm <- ai + aj
    ai <- ai - d
    aj <- aj + d
    if (sm > C) {
      if (ai > C) {
        ai <- C
        aj <- sm - C
      }
    } else if (aj < 0) {
      aj <- 0
      ai <- sm
    }
    if (sm > C) {
      if (aj > C) {
        aj <- C
        ai <- sm - C
      }
    } else if (ai < 0) {
      ai <- 0
      aj <- sm
    }
  }
  a[i] <- ai
  a[j] <- aj
  attr(a, "old") <- old
  a
}

#' @rdname svmkr
#' @export
predict.svmkr <- function(object, newx, type = c("class", "dec"), ...) {
  fn <- "predict.svmkr"
  type <- .ckmarg("type", fn)
  Z <- .lrnnew(newx, object$xi, fn)
  D <- vapply(object$mdl, function(m) {
    drop(.svk(Z, m$sv, object) %*% m$ay) - m$rho
  }, numeric(nrow(Z)))
  D <- matrix(D, nrow(Z))
  colnames(D) <- paste(object$lev[object$pr[2L, ]], object$lev[object$pr[1L, ]],
                       sep = ":")
  if (type == "dec") {
    return(D)
  }
  K <- length(object$lev)
  win <- matrix(0, nrow(Z), K)
  for (q in seq_len(ncol(D))) {
    k <- ifelse(D[, q] > 0, object$pr[2L, q], object$pr[1L, q])
    win[cbind(seq_len(nrow(Z)), k)] <- win[cbind(seq_len(nrow(Z)), k)] + 1
  }
  factor(object$lev[max.col(win, "first")], object$lev)
}

#' @rdname svmkr
#' @export
print.svmkr <- function(x, ...) {
  cat("Support vector machines, ", x$kernel, " kernel, cost ", format(x$cost),
      ": ", nrow(x$pairs), " pair(s) of classes\n", sep = "")
  print(x$pairs, row.names = FALSE)
  invisible(x)
}
