# bartfx(fam = "multinom") and predict.bartfx().

#' @rdname bartfx
#' @section Several classes:
#' With `fam = "multinom"` and classes \eqn{1, \dots, K}{1, ..., K} (in
#' the order of `y`'s levels) the model is the continuation-ratio probit
#' model \eqn{P(y = k \mid y \ge k, x) = \Phi(f_k(x))}{P(y = k | y >= k,
#' x) = Phi(f_k(x))}, \eqn{k < K}, with independent BART priors on
#' \eqn{f_1, \dots, f_{K-1}}{f_1, ..., f_(K-1)}. Its likelihood is the
#' product of \eqn{K - 1} binary likelihoods, the \eqn{k}-th over the
#' rows with \eqn{y \ge k}{y >= k}, so the posterior is that of \eqn{K -
#' 1} independent binary BART fits (as `BART::mbart()` does), run with
#' seeds `seed`, `seed + 1`, .... Draw \eqn{d} of the class probabilities
#' is
#' \deqn{p_k = q_k \prod_{j < k} (1 - q_j), \quad p_K = \prod_{j < K} (1
#' - q_j)}{p_k = q_k prod_(j < k) (1 - q_j), p_K = prod_(j < K) (1 - q_j)}
#' with \eqn{q_j} draw \eqn{d} of \eqn{\Phi(f_j(x))}{Phi(f_j(x))}; the
#' summaries are those of these draws, and `class` the class of largest
#' posterior mean probability. The order of the classes matters (it is
#' part of the model); a different order is a different prior.
#' @param draws For `predict()`: `TRUE` for the kept draws at `newx` (a
#'   matrix, one row per draw; for several classes a list of them by
#'   class), `FALSE` for their summaries. Default `FALSE`.
#' @export
predict.bartfx <- function(object, newx, draws = FALSE, ...) {
  fn <- "predict.bartfx"
  draws <- .ckflag(draws, "draws", fn)
  if (object$fam == "multinom") {
    if (is.null(object$sub)) {
      .ckstop(fn, "the data were not kept: fit it with `keep = TRUE`")
    }
    q <- lapply(object$sub, predict.bartfx, newx = newx, draws = TRUE)
    p <- .bartcr(q, object$lev)
    if (draws) {
      return(p)
    }
    return(lapply(p, .bartsm, level = object$level))
  }
  k <- object$keep
  if (is.null(k)) {
    .ckstop(fn, "the data were not kept: fit it with `keep = TRUE`")
  }
  newx <- .lrnnew(newx, k$xi, fn)
  r <- .Call(C_clab_r_bartfx, k$x, k$y, k$w, k$ctl, k$par, k$seed, newx)
  d <- if (object$fam == "binomial") stats::pnorm(r$fte) else r$fte
  if (draws) d else .bartsm(d, object$level)
}

#' class probability draws from the continuation-ratio draws q (a list of
#' K - 1 matrices, draws by rows): a list of K matrices named by class
#' @noRd
.bartcr <- function(q, lev) {
  K <- length(lev)
  rest <- 1
  p <- vector("list", K)
  for (j in seq_len(K - 1L)) {
    p[[j]] <- q[[j]] * rest
    rest <- rest * (1 - q[[j]])
  }
  p[[K]] <- rest
  names(p) <- lev
  p
}

#' bartfx(fam = "multinom"): K - 1 binary fits on the nested rows
#' @noRd
.bartmn <- function(a) {
  fn <- "bartfx"
  xi <- .lrnx(a$x, fn, cat = FALSE)
  n <- nrow(xi$x)
  cl <- .lrncls(a$y, n, fn)
  w <- .lrnw(a$w, n, fn)
  K <- length(cl$lev)
  seed <- .lrnseed(a$seed, fn)
  nx <- if (!is.null(a$newx)) .lrnnew(a$newx, xi, fn)
  xa <- rbind(xi$x, nx)
  colnames(xa) <- xi$nm
  sub <- vector("list", K - 1L)
  q <- vector("list", K - 1L)
  acc <- numeric(K - 1L)
  for (j in seq_len(K - 1L)) {
    r <- cl$k >= j - 1L
    yj <- factor(ifelse(cl$k[r] == j - 1L, "in", "out"), c("out", "in"))
    xr <- xi$x[r, , drop = FALSE]
    colnames(xr) <- xi$nm
    f <- bartfx(xr, yj, "binomial", w[r], a$ntree, a$ndpost, a$nskip,
                a$base, a$power, a$k, a$nu, a$q, NULL, a$numcut, a$level,
                newx = xa, seed = (seed + j - 1) %% 4294967296,
                keep = a$keep, moves = a$moves)
    q[[j]] <- f$dte
    acc[j] <- f$acc
    f$dtr <- f$dte <- f$fit <- f$pred <- NULL
    sub[[j]] <- f
  }
  p <- .bartcr(q, cl$lev)
  tr <- seq_len(n)
  dtr <- lapply(p, function(m) m[, tr, drop = FALSE])
  dte <- if (!is.null(nx)) lapply(p, function(m) m[, -tr, drop = FALSE])
  pm <- vapply(dtr, colMeans, numeric(n))
  o <- list(fit = lapply(dtr, .bartsm, level = a$level),
            pred = if (!is.null(nx)) lapply(dte, .bartsm, level = a$level),
            dtr = dtr, dte = dte, prob = matrix(pm, n, K,
                                                dimnames = list(NULL, cl$lev)),
            class = factor(cl$lev[max.col(matrix(pm, n, K), "first")],
                           cl$lev),
            acc = mean(acc), off = vapply(sub, `[[`, 0, "off"),
            fam = "multinom", lev = cl$lev, ntree = sub[[1L]]$ntree,
            ndpost = sub[[1L]]$ndpost, level = a$level,
            sub = if (a$keep) sub, moves = sub[[1L]]$moves,
            varcount = Reduce(`+`, lapply(sub, `[[`, "varcount")))
  o$vip <- .bartvp(o$varcount)
  class(o) <- "bartfx"
  o
}
