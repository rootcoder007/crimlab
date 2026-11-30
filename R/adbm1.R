# sgbst(fam = "adam1"): discrete AdaBoost.M1 (src/adbm1.cpp).

#' @rdname sgbst
#' @export
predict.adbm1 <- function(object, newx, type = c("class", "votes"), ...) {
  fn <- "predict.adbm1"
  type <- .ckmarg("type", fn)
  v <- .adbvot(object, .lrnnew(newx, object$xi, fn))
  if (type == "votes") return(v)
  factor(object$lev[max.col(v, "first")], levels = object$lev)
}

#' @rdname sgbst
#' @export
print.adbm1 <- function(x, ...) {
  cat("AdaBoost.M1: ", x$ntree, " trees of depth ", x$depth,
      "; weighted errors from ", format(min(x$err), digits = 3), " to ",
      format(max(x$err), digits = 3), "\n", sep = "")
  print(x$conf)
  invisible(x)
}

#' sgbst() for fam "adam1": the kernel's ensemble as an `adbm1` object.
#' @noRd
.adbm1 <- function(x, y, w, ntree, depth, minnode, newx, fn) {
  xi <- .lrnx(x, fn, cat = FALSE)
  x <- xi$x
  n <- nrow(x)
  cl <- .lrncls(y, n, fn)
  w <- .lrnw(w, n, fn)
  newx <- if (is.null(newx)) x else .lrnnew(newx, xi, fn)
  r <- .sv("adbm1", list(x = x, y = cl$k, w = w, ntree = ntree,
                         depth = depth, minnode = minnode, newx = newx))
  vt <- matrix(r$votes, n, dimnames = list(NULL, cl$lev))
  o <- list(alpha = r$alpha, err = r$err, votes = vt,
            class = factor(cl$lev[max.col(vt, "first")], levels = cl$lev),
            pred = NULL, ntree = length(r$alpha), depth = depth,
            lev = cl$lev, xi = xi[-1L],
            trees = list(off = r$off, var = r$var, cut = r$cut,
                         lft = r$lft, rgt = r$rgt, cls = r$cls))
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], levels = cl$lev),
                  forecast = o$class)
  pv <- matrix(r$pvotes, nrow(newx))
  o$pred <- factor(cl$lev[max.col(pv, "first")], levels = cl$lev)
  class(o) <- "adbm1"
  o
}

#' The votes of the stored trees at the rows of z.
#' @noRd
.adbvot <- function(object, z) {
  t <- object$trees
  v <- matrix(0, nrow(z), length(object$lev))
  for (m in seq_along(object$alpha)) {
    nd <- rep(t$off[m], nrow(z))
    repeat {
      j <- t$var[nd + 1L]
      go <- j >= 0L
      if (!any(go)) break
      left <- z[cbind(which(go), j[go] + 1L)] <= t$cut[nd[go] + 1L]
      nd[go] <- ifelse(left, t$lft[nd[go] + 1L], t$rgt[nd[go] + 1L])
    }
    k <- t$cls[nd + 1L] + 1L
    v[cbind(seq_len(nrow(z)), k)] <- v[cbind(seq_len(nrow(z)), k)] +
      object$alpha[m]
  }
  colnames(v) <- object$lev
  v
}
