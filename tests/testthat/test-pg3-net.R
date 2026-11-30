# The network pages against definitions computed by hand.

fr <- c("a", "a", "b", "c", "d", "e", "b")
to <- c("b", "c", "c", "d", "e", "f", "a")

test_that("coofg(), ntdeg(), ntbtw() and ntcls() follow their help", {
  g <- coofg(inc = c(1, 1, 1, 2, 2, 3), off = c("a", "b", "c", "a", "b", "d"))
  e <- g$edges
  expect_equal(e$w[e$from == "a" & e$to == "b"], 2,
      tolerance = testthat_tolerance())
  d <- ntdeg(fr, to)
  expect_equal(d$deg[match(c("a", "c", "f"), d$node)], c(2, 3, 1),
      tolerance = testthat_tolerance())
  # path graph a-b-c: b on the one shortest path between a and c
  b <- ntbtw(c("a", "b"), c("b", "c"))
  expect_equal(b$btw[match("b", b$node)], 1, tolerance = testthat_tolerance())
  cl <- ntcls(c("a", "b"), c("b", "c"))
  expect_equal(cl$cls[match("a", cl$node)], 1 / 3,
      tolerance = testthat_tolerance())
  expect_equal(cl$hrm[match("a", cl$node)], 1 + 1 / 2,
      tolerance = testthat_tolerance())
})

test_that("ntevc(), ntcore(), ntcmp(), ntmod() follow their help", {
  u <- unique(c(fr, to))
  A <- matrix(0, length(u), length(u), dimnames = list(u, u))
  # repeated edges merge by adding their weights (a-b appears twice)
  for (k in seq_along(fr)) {
    A[fr[k], to[k]] <- A[fr[k], to[k]] + 1
    A[to[k], fr[k]] <- A[fr[k], to[k]]
  }
  ev <- eigen(A, symmetric = TRUE)
  x <- abs(ev$vectors[, 1])
  x <- x / max(x)
  r <- ntevc(fr, to)
  expect_equal(r$cent$evc[match(u, r$cent$node)], x, tolerance = 1e-8)
  expect_equal(r$value, ev$values[1], tolerance = 1e-10)
  co <- ntcore(fr, to)
  expect_equal(co$core[match(c("a", "f"), co$node)], c(2, 1),
      tolerance = testthat_tolerance())
  cm <- ntcmp(c("a", "b", "x"), c("b", "a", "y"), dir = TRUE)
  expect_length(unique(cm$strong), 3)
  memb <- c(a = 1, b = 1, c = 1, d = 2, e = 2, f = 2)
  k <- rowSums(A)
  m2 <- sum(k)
  q <- sum(vapply(1:2, function(cc) {
    s <- names(memb)[memb == cc]
    sum(A[s, s]) / m2 - (sum(k[s]) / m2)^2
  }, FUN.VALUE = 0))
  expect_equal(ntmod(fr, to, memb), q, tolerance = 1e-12)
  lv <- ntlvn(fr, to)
  expect_equal(lv$q, ntmod(fr, to, setNames(lv$memb$comm, lv$memb$node)),
               tolerance = 1e-12)
})

test_that("ntbrk() roles and ntchg() bounds follow their help", {
  b <- ntbrk(c("a", "b", "b"), c("b", "c", "d"), grp = c(a = 1, b = 1,
                                                          c = 1, d = 2),
             dir = TRUE)
  rb <- b[b$node == "b", ]
  expect_equal(c(rb$coord, rb$repr, rb$total), c(1, 1, 2),
      tolerance = testthat_tolerance())
  h <- ntchg(c(1, 1, 2, 3, 4, 4, 5), c(2, 3, 3, 4, 5, 6, 6))
  bd <- h$bound
  expect_equal(unname(bd["lower"]), unname(bd["lambda2"]) / 2,
      tolerance = testthat_tolerance())
  expect_lte(bd[["lower"]], bd[["sweep"]] + 1e-12)
  expect_lte(bd[["sweep"]], bd[["upper"]] + 1e-12)
  w <- matrix(0, 6, 6)
  for (k in 1:7) {
    i <- c(1, 1, 2, 3, 4, 4, 5)[k]
    j <- c(2, 3, 3, 4, 5, 6, 6)[k]
    w[i, j] <- w[j, i] <- 1
  }
  dg <- rowSums(w)
  L <- diag(6) - diag(1 / sqrt(dg)) %*% w %*% diag(1 / sqrt(dg))
  l2 <- sort(eigen(L, symmetric = TRUE)$values)[2]
  expect_equal(unname(bd["lambda2"]), l2, tolerance = 1e-6)
})
