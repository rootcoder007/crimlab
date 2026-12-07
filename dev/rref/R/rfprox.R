# Proximities and Gini importance of rfcls() forests, and forest
# imputation of missing predictors (rfimp()).

#' Impute missing predictors with a classification forest's proximities
#'
#' Breiman's forest imputation: missing values of the predictors are first
#' filled with the column's median (numbers) or most frequent category,
#' then, `iter` times, a forest [rfcls()] is grown on the filled data and
#' each missing value is replaced by the proximity-weighted mean of the
#' observed values of its column (numbers) or the category of largest
#' proximity-weighted count (categories).
#'
#' @param x The predictors with missing values: a numeric matrix or a data
#'   frame (numeric, factor, text or logical columns), at least two rows.
#' @param y The class of each row, no missing values.
#' @param iter The rounds of growing and imputing: one whole number, at
#'   least 1. Default 5.
#' @param ntree The trees of each forest. Default 300.
#' @param seed The seed of the first forest; round \eqn{r} uses `seed + r
#'   - 1`. Default 1.
#' @param ... Further arguments of [rfcls()] (not `prox`, `keep`,
#'   `newx`).
#' @section Notation and algorithm:
#' Column \eqn{j} has observed rows \eqn{O_j} and missing rows \eqn{M_j}.
#' Start: \eqn{x_{ij}}{x_ij}, \eqn{i \in M_j}{i in M_j}, is the median of
#' \eqn{\{x_{kj} : k \in O_j\}}{{x_kj : k in O_j}} (numbers; type 7, as
#' [stats::median()]) or its most frequent category (the first in level
#' order among ties). Round \eqn{r}: grow [rfcls()] on the filled data,
#' with proximities \eqn{P_{ik}}{P_ik} (see [rfcls()]); then for \eqn{i
#' \in M_j}{i in M_j}
#' \deqn{x_{ij} \leftarrow \frac{\sum_{k \in O_j} P_{ik} x_{kj}}{\sum_{k
#' \in O_j} P_{ik}}}{x_ij <- sum_(k in O_j) P_ik x_kj / sum_(k in O_j)
#' P_ik}
#' for numbers, and \eqn{x_{ij} \leftarrow \arg\max_c \sum_{k \in O_j,
#' x_{kj} = c} P_{ik}}{x_ij <- argmax_c sum_(k in O_j, x_kj = c) P_ik}
#' for categories (the first level among ties). A row with no proximity
#' to any observed row keeps its value. All columns are updated from the
#' same forest (Breiman 2003; Liaw and Wiener 2002, `rfImpute()`).
#' @section Assumptions and what is not done:
#' The imputation uses the outcome `y` (through the forest), so imputed
#' values are fit for growing forests on `x` and `y`, not for other
#' analyses; and forecasts for new rows, whose outcome is unknown, cannot
#' be imputed this way. It assumes the values are missing at random given
#' the other columns and the class. Imputed values are single values: no
#' account is taken of their uncertainty. The proximities are those of all
#' rows, not only out of bag (as [rfcls()] computes them). The result
#' depends on `seed`.
#' @return A list: `x`, the predictors with the missing values imputed
#'   (the type of the input); `err`, the out-of-bag error of the forest of
#'   each round; `miss`, the number of missing values of each column.
#' @references
#'   Breiman, L. (2003). *Manual on setting up, using, and understanding
#'   random forests V4.0*. University of California, Berkeley, Department
#'   of Statistics.
#'   <https://www.stat.berkeley.edu/~breiman/Using_random_forests_v4.0.pdf>
#'
#'   Liaw, A. and Wiener, M. (2002). Classification and regression by
#'   randomForest. *R News*, 2(3), 18-22.
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [rfcls()] with `prox = TRUE`; [cartr()] for one tree.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- data.frame(a = rnorm(150), b = rnorm(150))
#' y <- factor(ifelse(x$a + x$b > 0, "yes", "no"))
#' x$a[sample(150, 20)] <- NA
#' r <- rfimp(x, y, iter = 2, ntree = 50)
#' r$err
#' anyNA(r$x)
#' @export
rfimp <- function(x, y, iter = 5, ntree = 300, seed = 1, ...) {
  fn <- "rfimp"
  df <- is.data.frame(x)
  .rfimp2(x, y, iter, ntree, seed, fn, df, ...)
}

#' rfimp() from here on, split off to keep it short.
#' @noRd
.rfimp2 <- function(x, y, iter, ntree, seed, fn, df, ...) {
  if (!(df || (is.matrix(x) && (is.numeric(x) || is.logical(x)))) ||
        nrow(x) < 2L || !ncol(x)) {
    .ckstop(fn, paste("`x` must be a numeric matrix or a data frame with",
                      "at least two rows and one column"))
  }
  iter <- .cknum(iter, "iter", fn, min = 1, whole = TRUE)
  seed <- .lrnseed(seed, fn)
  d <- if (df) x else as.data.frame(x)
  miss <- vapply(d, function(v) sum(is.na(v)), 0)
  names(miss) <- names(d)
  if (any(miss == nrow(d))) {
    .ckstop(fn, "`x` has a column with no observed value: %s",
            names(d)[miss == nrow(d)][1L])
  }
  na <- lapply(d, is.na)
  for (j in which(miss > 0)) d[[j]] <- .rfi0(d[[j]], na[[j]])
  err <- numeric(iter)
  for (r in seq_len(iter)) {
    f <- rfcls(d, y, ntree = ntree, seed = (seed + r - 1) %% 4294967296,
               prox = TRUE, ...)
    err[r] <- 1 - sum(diag(f$conf)) / sum(f$conf)
    for (j in which(miss > 0)) d[[j]] <- .rfi1(d[[j]], na[[j]], f$prox)
  }
  if (!df) {
    d <- as.matrix(d)
    dimnames(d) <- dimnames(x)
  }
  list(x = d, err = err, miss = miss)
}

#' the starting fill of a column: median, or most frequent value
#' @noRd
.rfi0 <- function(v, na) {
  if (is.numeric(v)) {
    v[na] <- stats::median(v[!na])
    return(v)
  }
  u <- if (is.factor(v)) levels(v) else sort(unique(v[!na]))
  tb <- table(factor(v[!na], u))
  v[na] <- u[which.max(tb)]
  v
}

#' one proximity-weighted update of the missing rows of a column
#' @noRd
.rfi1 <- function(v, na, P) {
  o <- which(!na)
  for (i in which(na)) {
    pw <- P[i, o]
    if (sum(pw) <= 0) next
    if (is.numeric(v)) {
      v[i] <- sum(pw * v[o]) / sum(pw)
    } else {
      u <- if (is.factor(v)) levels(v) else sort(unique(v[o]))
      s <- tapply(pw, factor(v[o], u), sum)
      s[is.na(s)] <- 0
      v[i] <- u[which.max(s)]
    }
  }
  v
}

#' The node (from 0, over the forest) each row of the coded matrix x
#' reaches in each tree of a kept rfcls or rfor model: an n by B matrix.
#' With k (classes from 0) and w, also the weighted class counts of every
#' node, `cnt` (nodes by classes), counted once per row and tree.
#' @noRd
.rfwalk <- function(m, x, ncat = NULL, k = NULL, w = NULL, K = 0L) {
  n <- nrow(x)
  B <- length(m$off) - 1L
  nd <- matrix(m$off[-(B + 1L)], n, B, byrow = TRUE)
  rr <- row(nd)
  cnt <- NULL
  add <- function(at, cnt, i) {
    if (is.null(k)) {
      return(cnt)
    }
    g <- as.integer(at) * as.integer(K) + as.integer(k[rr[i]])
    # w: one weight per row, or (a matrix) per row and tree
    z <- rowsum(if (is.matrix(w)) w[i] else w[rr[i]], g)
    j <- as.integer(rownames(z))
    cnt[j + 1L] <- cnt[j + 1L] + z[, 1L]
    cnt
  }
  if (!is.null(k)) {
    cnt <- numeric(length(m$var) * K)
    cnt <- add(nd, cnt, seq_along(nd))
  }
  cls <- !is.null(m$cat)
  repeat {
    i <- which(m$var[nd + 1L] >= 0L)
    if (!length(i)) break
    at <- nd[i]
    xv <- x[cbind(rr[i], m$var[at + 1L] + 1L)]
    if (cls) {
      ct <- m$cat[at + 1L]
      L <- ncat[m$var[at + 1L] + 1L]
      c0 <- ifelse(xv >= 0 & xv < L, floor(xv), -1)
      lf <- ifelse(ct < 0L, xv <= m$cut[at + 1L],
                   m$cs[pmax(ct, 0L) + c0 + 2L] != 0L)
      nd[i] <- ifelse(lf, at + 1L, m$rgt[at + 1L])
    } else {
      nd[i] <- ifelse(xv <= m$cut[at + 1L], m$lft[at + 1L], m$rgt[at + 1L])
    }
    cnt <- add(nd[i], cnt, i)
  }
  list(node = nd, cnt = if (!is.null(k)) {
    matrix(cnt, ncol = K, byrow = TRUE)
  })
}

#' Proximities: the share of trees in which two rows share a leaf; with
#' inb (the bag counts, rows by trees), over the trees that left both rows
#' out of their bag (0 for a pair never out together; 1 on the diagonal).
#' @noRd
.rfprx <- function(nd, inb = NULL) {
  n <- nrow(nd)
  P <- matrix(0, n, n)
  if (!is.null(inb)) {
    D <- P
    for (b in seq_len(ncol(nd))) {
      o <- inb[, b] == 0
      P[o, o] <- P[o, o] + outer(nd[o, b], nd[o, b], "==")
      D[o, o] <- D[o, o] + 1
    }
    P <- ifelse(D > 0, P / pmax(D, 1), 0)
    diag(P) <- 1
    return(P)
  }
  # note: n^2 per tree, O(n^2 B) time and n^2 memory; a sparse leaf
  # indicator would cut both for large n
  for (b in seq_len(ncol(nd))) P <- P + outer(nd[, b], nd[, b], "==")
  P / ncol(nd)
}

#' Gini importance from the class counts of every node (rows of x with
#' weights w), per column: the weighted decrease of Gini impurity at
#' its splits, summed over the trees, over the number of trees and the
#' total weight.
#' @noRd
.rfgini <- function(m, cnt, p) {
  W <- rowSums(cnt)
  G <- W * (1 - rowSums((cnt / pmax(W, .Machine$double.xmin))^2))
  s <- which(m$var >= 0L)
  d <- G[s] - G[s + 1L] - G[m$rgt[s] + 1L]
  imp <- numeric(p)
  z <- rowsum(d, as.integer(m$var[s] + 1L))
  imp[as.integer(rownames(z))] <- z[, 1L]
  imp / (length(m$off) - 1L) / W[1L]
}
