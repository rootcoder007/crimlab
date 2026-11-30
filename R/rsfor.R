#' Random survival forests
#'
#' A forest of survival trees for censored times, such as time to
#' rearrest: each tree is grown on a bootstrap sample with log-rank
#' splits, each leaf holds the Nelson-Aalen cumulative hazard of its rows,
#' and the forest's cumulative hazard is the mean over the trees
#' (Ishwaran et al. 2008). Returns out-of-bag cumulative hazards, survival
#' curves and mortality, Harrell's concordance, permutation importance and
#' forecasts at new rows.
#'
#' @param time The follow-up times: positive numbers.
#' @param event 1 (or `TRUE`) for an event at `time`, 0 for censoring.
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns), one row per time, no missing values.
#' @param ntree The trees.
#' @param mtry The columns tried at each split; `NULL` for
#'   \eqn{\lceil \sqrt p \rceil}{ceiling(sqrt(p))}.
#' @param minnode The fewest rows of a node that may be split is
#'   `2 * minnode`, and each child keeps at least `minnode` rows.
#' @param nsplit The cut points tried per column at a node, drawn at
#'   random among its distinct values (0: every distinct value).
#' @param imp `TRUE` for the permutation importance of each column.
#' @param newx `NULL`, or rows to forecast, with the columns of `x`.
#' @param seed The seed of R's generator for the bootstrap samples, the
#'   columns and the cuts (the caller's random stream is restored).
#' @param object,x A `rsfor` object (for the methods).
#' @param digits Significant digits printed.
#' @param main,col,pal Title, colours and palette of the plot.
#' @param rows For `plot()`: the rows of `newx` (or, without `newx`, of
#'   `x`, out of bag) whose survival curves are drawn.
#' @param ... Not used.
#' @details
#' \section{Splits and leaves}{
#' At a node, for a column \eqn{j} and cut \eqn{c}, the rows with
#' \eqn{x_j \le c}{x_j <= c} go left. With distinct event times
#' \eqn{t} of the node, \eqn{Y_t}, \eqn{d_t} the rows at risk and the
#' events, and \eqn{Y_{Lt}, d_{Lt}}{Y_Lt, d_Lt} those of the left
#' child, the log-rank statistic is
#' \deqn{L = \frac{\sum_t (d_{Lt} - Y_{Lt} d_t / Y_t)}{\sqrt{\sum_t
#' \frac{Y_{Lt}}{Y_t} (1 - \frac{Y_{Lt}}{Y_t}) \frac{Y_t - d_t}{Y_t - 1}
#' d_t}}}{L = sum_t (d_Lt - Y_Lt d_t / Y_t) / sqrt(sum_t (Y_Lt / Y_t)
#' (1 - Y_Lt / Y_t) ((Y_t - d_t) / (Y_t - 1)) d_t)}
#' (terms with \eqn{Y_t = 1} contribute 0 to the variance), and the split
#' of largest \eqn{|L|} is taken (Segal 1988; LeBlanc and Crowley 1993).
#' A node is a leaf when it has fewer than `2 * minnode` rows, no event,
#' or no split with two children of `minnode` rows. Leaf \eqn{h} holds
#' the Nelson-Aalen estimate \eqn{\hat H_h(t) = \sum_{s \le t} d_{hs} /
#' Y_{hs}}{H_h(t) = sum_(s <= t) d_hs / Y_hs} of its bootstrap rows, on
#' the grid of all distinct event times of the data.
#' }
#' \section{Ensemble, out-of-bag error and importance}{
#' The forest's cumulative hazard at \eqn{x} is \eqn{\hat H(t \mid x) =
#' B^{-1} \sum_b \hat H_{h_b(x)}(t)}{H(t | x) = (1 / B) sum_b
#' H_(h_b(x))(t)}, its survival \eqn{\exp\{-\hat H(t \mid x)\}}{exp(-H(t
#' | x))}, and the mortality \eqn{M(x) = \sum_{t} \hat H(t \mid x)}{M(x)
#' = sum_t H(t | x)} over the event-time grid (Ishwaran et al. 2008,
#' sec. 4.1). For a row of `x` the out-of-bag values average only the
#' trees whose bootstrap sample left it out. Harrell's concordance is the
#' share, among usable pairs (the shorter time is an event), of pairs in
#' which the row with the shorter time has the larger mortality, ties in
#' mortality counting one half; the out-of-bag error is one minus it.
#' The importance of column \eqn{j} is the out-of-bag concordance less
#' that with column \eqn{j} permuted among the out-of-bag rows of each
#' tree (Breiman 2001; Ishwaran et al. 2008, sec. 6).
#' }
#' \section{Algorithm, assumptions and what is not done}{
#' Written in R: bootstrap samples of \eqn{n} rows with replacement, at
#' each node `mtry` columns and `nsplit` cuts per column, each log-rank
#' statistic in \eqn{O(m \log m)}{O(m log m)} for a node of \eqn{m}
#' rows. Censoring must be independent of the time given the
#' predictors (non-informative). Survival from the ensemble hazard
#' (\eqn{e^{-H}}{exp(-H)}) is used, not the ensemble of Kaplan-Meier
#' curves; it is a little higher than the latter. Not done: competing
#' risks, other split rules, case weights, missing values, categorical
#' predictors. Forests from `randomForestSRC::rfsrc()` and `ranger()`
#' differ in their random draws and so agree only in distribution.
#' }
#' @return An object of class `rsfor`, a list: `times`, the event-time
#'   grid; `chf` and `surv`, the out-of-bag cumulative hazard and survival
#'   of the rows of `x` (rows by times; `NA` for a row in every bag);
#'   `mort`, their out-of-bag mortality; `cindex` and `err`; with `imp =
#'   TRUE`, `imp`; with `newx`, `pchf`, `psurv` and `pmort`; `trees` and
#'   `nm` for `predict()`. `predict()` returns a list of `chf`, `surv`
#'   and `mort` at `newx`. `print()` and `plot()` (survival curves of
#'   chosen rows) return the object invisibly.
#' @references
#'   Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S.
#'   (2008). Random survival forests. *The Annals of Applied Statistics*,
#'   2(3), 841-860. \doi{10.1214/08-AOAS169}
#'
#'   Segal, M. R. (1988). Regression trees for censored data.
#'   *Biometrics*, 44(1), 35-47. \doi{10.2307/2531894}
#'
#'   LeBlanc, M. and Crowley, J. (1993). Survival trees by goodness of
#'   split. *Journal of the American Statistical Association*, 88(422),
#'   457-467. \doi{10.1080/01621459.1993.10594332}
#'
#'   Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati,
#'   R. A. (1982). Evaluating the yield of medical tests. *JAMA*,
#'   247(18), 2543-2546. \doi{10.1001/jama.1982.03320430047030}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [kmrec()], [rfor()].
#' @examples
#' set.seed(1)
#' x <- cbind(age = runif(150, 18, 60), prior = rpois(150, 2))
#' t0 <- rexp(150, exp(-4 + 0.4 * x[, 2] - 0.02 * x[, 1]))
#' cn <- runif(150, 0, 150)
#' f <- rsfor(pmin(t0, cn), as.numeric(t0 <= cn), x, ntree = 30)
#' f
#' @export
rsfor <- function(time, event, x, ntree = 200, mtry = NULL, minnode = 15,
                  nsplit = 10, imp = FALSE, newx = NULL, seed = 1) {
  fn <- "rsfor"
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  n <- nrow(X)
  p <- ncol(X)
  tm <- as.numeric(.cknum(time, "time", fn, scalar = FALSE, positive = TRUE))
  if (is.logical(event)) event <- as.numeric(event)
  if (length(tm) != n || length(event) != n || !all(event %in% c(0, 1))) {
    .ckstop(fn, "`time` and `event` (0 or 1) must have one value per row, %d",
            n)
  }
  if (!any(event == 1)) .ckstop(fn, "`event` has no event")
  ntree <- .cknum(ntree, "ntree", fn, min = 1, whole = TRUE)
  mtry <- if (is.null(mtry)) ceiling(sqrt(p)) else {
    .cknum(mtry, "mtry", fn, min = 1, max = p, whole = TRUE)
  }
  ctl <- list(mtry = mtry,
              minnode = .cknum(minnode, "minnode", fn, min = 1, whole = TRUE),
              nsplit = .cknum(nsplit, "nsplit", fn, min = 0, whole = TRUE))
  imp <- .ckflag(imp, "imp", fn)
  grid <- sort(unique(tm[event == 1]))
  nx <- if (!is.null(newx)) .lrnnew(newx, xi, fn)
  .clseed(.ckseed(seed, "seed", fn), {
    tr <- vector("list", ntree)
    inb <- matrix(0L, n, ntree)
    for (b in seq_len(ntree)) {
      s <- sample.int(n, n, replace = TRUE)
      inb[, b] <- tabulate(s, n)
      tr[[b]] <- .rsgrow(X[s, , drop = FALSE], tm[s], event[s], grid, ctl)
    }
    o <- list(times = grid, trees = tr, nm = xi$nm, xi = xi)
    lv <- vapply(tr, function(t) .rsleaf(t, X), integer(n))
    lv <- matrix(lv, n, ntree)
    oob <- inb == 0L
    H <- .rsens(tr, lv, oob)
    o$chf <- H
    o$surv <- exp(-H)
    o$mort <- rowSums(H)
    o$cindex <- .rscon(tm, event, o$mort)
    o$err <- 1 - o$cindex
    if (imp) o$imp <- stats::setNames(.rsimp(o, X, tm, event, oob), xi$nm)
  })
  if (!is.null(nx)) {
    pr <- predict.rsfor(o, nx)
    o$pchf <- pr$chf
    o$psurv <- pr$surv
    o$pmort <- pr$mort
  }
  class(o) <- "rsfor"
  o
}

#' the log-rank statistic of the split g (TRUE: left) of times t, events d
#' @noRd
.rslr <- function(t, d, g) {
  o <- order(t)
  t <- t[o]
  d <- d[o]
  g <- g[o]
  m <- length(t)
  first <- !duplicated(t)
  # at risk at each distinct time: rows with time >= t
  Y <- (m:1)[first]
  YL <- rev(cumsum(rev(g)))[first]
  dt <- rowsum(d, t)[, 1L]
  dL <- rowsum(d * g, t)[, 1L]
  e <- dt > 0
  Y <- Y[e]
  YL <- YL[e]
  dt <- dt[e]
  dL <- dL[e]
  r <- YL / Y
  v <- ifelse(Y > 1, r * (1 - r) * (Y - dt) / (Y - 1) * dt, 0)
  V <- sum(v)
  if (V <= 0) {
    return(0)
  }
  sum(dL - YL * dt / Y) / sqrt(V)
}

#' Nelson-Aalen cumulative hazard of times t, events d on the grid
#' @noRd
.rsna <- function(t, d, grid) {
  ev <- sort(unique(t[d == 1]))
  if (!length(ev)) {
    return(numeric(length(grid)))
  }
  h <- vapply(ev, function(s) sum(d[t == s]) / sum(t >= s), 0)
  c(0, cumsum(h))[findInterval(grid, ev) + 1L]
}

#' one survival tree on the rows given, nodes in depth-first order: var
#' (0 for a leaf), cut, lf (the leaf's row in H), rgt (see .rsnum()) and
#' H, the leaves' hazards (leaves by grid)
#' @noRd
.rsgrow <- function(X, t, d, grid, ctl) {
  var <- cut <- lf <- numeric(0)
  H <- list()
  stack <- list(seq_along(t))
  id <- 1L
  while (length(stack)) {
    r <- stack[[1L]]
    stack <- stack[-1L]
    sp <- .rsbest(X[r, , drop = FALSE], t[r], d[r], ctl)
    k <- length(var) + 1L
    if (is.null(sp)) {
      var[k] <- 0
      cut[k] <- 0
      H[[length(H) + 1L]] <- .rsna(t[r], d[r], grid)
      lf[k] <- length(H)
      next
    }
    var[k] <- sp$j
    cut[k] <- sp$c
    lf[k] <- 0
    # the left child next on the stack: nodes come out depth first
    l <- X[r, sp$j] <= sp$c
    stack <- c(list(r[l], r[!l]), stack)
  }
  .rsnum(list(var = var, cut = cut, lf = lf, H = do.call(rbind, H)))
}

#' children of a tree stored depth first: the left child is the next node,
#' the right one follows the left subtree
#' @noRd
.rsnum <- function(tr) {
  m <- length(tr$var)
  rgt <- integer(m)
  end <- function(k) {
    if (tr$var[k] == 0) {
      return(k)
    }
    end(end(k + 1L) + 1L)
  }
  for (k in which(tr$var > 0)) rgt[k] <- end(k + 1L) + 1L
  tr$rgt <- rgt
  tr
}

#' the best split of a node, or NULL
#' @noRd
.rsbest <- function(X, t, d, ctl) {
  m <- length(t)
  if (m < 2 * ctl$minnode || !any(d == 1)) {
    return(NULL)
  }
  best <- NULL
  bs <- 0
  for (j in sample.int(ncol(X), ctl$mtry)) {
    u <- sort(unique(X[, j]))
    u <- u[-length(u)]
    if (!length(u)) next
    if (ctl$nsplit > 0 && length(u) > ctl$nsplit) {
      u <- u[sample.int(length(u), ctl$nsplit)]
    }
    for (c in u) {
      g <- X[, j] <= c
      if (sum(g) < ctl$minnode || m - sum(g) < ctl$minnode) next
      s <- abs(.rslr(t, d, g))
      if (s > bs) {
        bs <- s
        best <- list(j = j, c = c)
      }
    }
  }
  best
}

#' the leaf (row of H) of each row of X in tree tr
#' @noRd
.rsleaf <- function(tr, X) {
  at <- rep(1L, nrow(X))
  repeat {
    i <- which(tr$var[at] > 0)
    if (!length(i)) break
    a <- at[i]
    l <- X[cbind(i, tr$var[a])] <= tr$cut[a]
    at[i] <- ifelse(l, a + 1L, tr$rgt[a])
  }
  as.integer(tr$lf[at])
}

#' mean hazard over the trees marked in use (rows by trees)
#' @noRd
.rsens <- function(tr, lv, use) {
  H <- matrix(0, nrow(lv), ncol(tr[[1L]]$H))
  for (b in seq_along(tr)) {
    i <- which(use[, b])
    if (length(i)) {
      H[i, ] <- H[i, ] + tr[[b]]$H[lv[i, b], , drop = FALSE]
    }
  }
  H / rowSums(use)
}

#' Harrell's concordance of mortality m (larger: earlier event)
#' @noRd
.rscon <- function(t, d, m) {
  ok <- is.finite(m)
  t <- t[ok]
  d <- d[ok]
  m <- m[ok]
  num <- den <- 0
  for (i in which(d == 1)) {
    j <- t > t[i]
    den <- den + sum(j)
    num <- num + sum(m[i] > m[j]) + 0.5 * sum(m[i] == m[j])
  }
  if (den == 0) NA_real_ else num / den
}

#' permutation importance: out-of-bag concordance less that with column
#' j permuted among each tree's out-of-bag rows
#' @noRd
.rsimp <- function(o, X, t, d, oob) {
  vapply(seq_len(ncol(X)), function(j) {
    H <- matrix(0, nrow(X), length(o$times))
    for (b in seq_along(o$trees)) {
      i <- which(oob[, b])
      if (!length(i)) next
      Xp <- X[i, , drop = FALSE]
      Xp[, j] <- Xp[sample.int(length(i)), j]
      H[i, ] <- H[i, ] + o$trees[[b]]$H[.rsleaf(o$trees[[b]], Xp), ,
                                        drop = FALSE]
    }
    o$cindex - .rscon(t, d, rowSums(H / rowSums(oob)))
  }, 0)
}

#' @rdname rsfor
#' @export
predict.rsfor <- function(object, newx, ...) {
  Z <- .lrnnew(newx, object$xi, "predict.rsfor")
  lv <- matrix(vapply(object$trees, function(tr) .rsleaf(tr, Z),
                      integer(nrow(Z))),
               nrow(Z))
  H <- .rsens(object$trees, lv, matrix(TRUE, nrow(Z), ncol(lv)))
  list(chf = H, surv = exp(-H), mort = rowSums(H))
}

#' @rdname rsfor
#' @export
print.rsfor <- function(x, digits = 4L, ...) {
  cat("Random survival forest:", length(x$trees), "trees,",
      length(x$times), "event times\n")
  cat("Out-of-bag concordance:", format(x$cindex, digits = digits),
      "(error", format(x$err, digits = digits), ")\n")
  if (!is.null(x$imp)) {
    cat("Permutation importance:\n")
    print(x$imp, digits = digits)
  }
  invisible(x)
}

#' @rdname rsfor
#' @export
plot.rsfor <- function(x, rows = 1:3, main = NULL, col = NULL, pal = NULL,
                       ...) {
  .pck(x, "rsfor", c("times", "surv"))
  S <- if (!is.null(x$psurv)) x$psurv else x$surv
  rows <- .cknum(rows, "rows", "plot", scalar = FALSE, min = 1,
                 max = nrow(S), whole = TRUE)
  cl <- .pcols(length(rows), col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(c(0, max(x$times)), c(0, 1), .pmain(main, "Forest survival curves"),
        "Time", "Survival")
  for (k in seq_along(rows)) {
    graphics::lines(c(0, x$times), c(1, S[rows[k], ]), type = "s",
                    col = cl[k])
  }
  .pkey("bottomleft", paste("row", rows), cl, lty = 1)
  invisible(x)
}
