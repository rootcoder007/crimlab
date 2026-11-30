# The network functions checked against their definitions, by brute force.

test_that("ntcore() is the largest k whose k-core holds the node", {
  set.seed(12)
  e <- t(combn(9, 2))
  e <- e[runif(nrow(e)) < 0.4, ]
  a <- matrix(0, 9, 9)
  a[e] <- 1
  a <- a + t(a)
  core <- function(k) {
    keep <- rep(TRUE, 9)
    repeat {
      d <- rowSums(a[, keep, drop = FALSE]) * keep
      out <- keep & d < k
      if (!any(out)) return(keep)
      keep[out] <- FALSE
    }
  }
  ref <- vapply(1:9, function(v) {
    max(c(0, Filter(function(k) core(k)[v], 1:8)))
  }, 0)
  r <- ntcore(e[, 1], e[, 2], nodes = 1:9)
  expect_equal(r$core, ref, tolerance = testthat_tolerance())
})

test_that("ntcmp() components are the mutual-reachability classes", {
  f <- c(1, 2, 3, 4, 5, 6, 7)
  t <- c(2, 3, 1, 5, 4, 7, 8)
  r <- ntcmp(f, t, nodes = 1:9, dir = TRUE)
  a <- matrix(FALSE, 9, 9)
  a[cbind(f, t)] <- TRUE
  reach <- a | diag(9) > 0
  for (k in 1:9) reach <- reach | (reach %*% reach > 0)
  s <- reach & t(reach)
  first <- apply(s, 1, which.max)
  expect_equal(r$strong, match(first, unique(first)),
      tolerance = testthat_tolerance())
  w <- (a | t(a)) | diag(9) > 0
  for (k in 1:9) w <- w | (w %*% w > 0)
  fw <- apply(w, 1, which.max)
  expect_equal(r$weak, match(fw, unique(fw)), tolerance = testthat_tolerance())
})

test_that("ntbrk() counts the two-paths of its help by role", {
  f <- c("a", "b", "b", "c", "d", "e", "a")
  t <- c("b", "c", "d", "a", "e", "b", "e")
  g <- c(a = "x", b = "y", c = "y", d = "x", e = "z")
  r <- ntbrk(f, t, grp = g, dir = TRUE)
  nd <- r$node
  a <- matrix(0, 5, 5, dimnames = list(nd, nd))
  a[cbind(f, t)] <- 1
  role <- function(i, v, j) {
    gi <- g[i]
    gv <- g[v]
    gj <- g[j]
    if (gi == gv && gv == gj) return("coord")
    if (gi == gj) return("itin")
    if (gi == gv) return("repr")
    if (gv == gj) return("gate")
    "liais"
  }
  cnt <- matrix(0, 5, 5, dimnames = list(nd, c("coord", "itin", "repr",
                                               "gate", "liais")))
  for (v in nd) for (i in nd) for (j in nd) {
    if (i != j && a[i, v] == 1 && a[v, j] == 1 && a[i, j] == 0) {
      cnt[v, role(i, v, j)] <- cnt[v, role(i, v, j)] + 1
    }
  }
  expect_equal(unname(as.matrix(r[, c("coord", "itin", "repr", "gate",
                                      "liais")])), unname(cnt),
                                          tolerance = testthat_tolerance())
  expect_equal(r$total, unname(rowSums(cnt)), tolerance = testthat_tolerance())
})

test_that("ntlvn() local moves and modularity are those of its help", {
  f <- c(1, 1, 2, 4, 4, 5, 3, 7, 7, 8)
  t <- c(2, 3, 3, 5, 6, 6, 4, 8, 9, 9)
  w <- c(1, 2, 1, 1, 1, 3, 0.5, 1, 1, 2)
  n <- 9
  a <- matrix(0, n, n)
  a[cbind(f, t)] <- w
  a <- a + t(a)
  k <- rowSums(a)
  m2 <- sum(k)
  # one level of local moving in node order
  cm <- 1:n
  repeat {
    mv <- 0
    for (i in 1:n) {
      ci <- cm[i]
      tot <- tapply(k, factor(cm, levels = 1:n), sum)
      tot[ci] <- tot[ci] - k[i]
      nb <- which(a[i, ] > 0)
      cs <- unique(cm[nb])
      kic <- vapply(cs, function(c) sum(a[i, nb[cm[nb] == c]]), 0)
      own <- if (ci %in% cs) kic[cs == ci] else 0
      own <- own - tot[ci] * k[i] / m2
      best <- ci
      bg <- own
      for (u in seq_along(cs)) {
        c <- cs[u]
        if (c == ci) next
        gc <- kic[u] - tot[c] * k[i] / m2
        if (if (best == ci) gc > own + 1e-12 * k[i] else gc > bg) {
          best <- c
          bg <- gc
        }
      }
      if (best != ci) {
        cm[i] <- best
        mv <- mv + 1
      }
    }
    if (mv == 0) break
  }
  ref <- match(cm, unique(cm))
  r <- ntlvn(f, t, w = w, nodes = 1:9)
  expect_identical(r$levels, 1L)
  expect_equal(r$memb$comm, ref, tolerance = testthat_tolerance())
  q <- sum(vapply(unique(ref), function(c) {
    s <- ref == c
    sum(a[s, s]) / m2 - (sum(k[s]) / m2)^2
  }, 0))
  expect_equal(r$q, q, tolerance = 1e-12)
})
