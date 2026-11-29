# hdbang() recomputed from the triples and screens of its help.

test_that("hdbang() takes the head-bang pass of its help", {
  set.seed(19)
  p <- cbind(runif(25), runif(25))
  v <- rnorm(25)
  w <- runif(25, 1, 3)
  d <- as.matrix(dist(p))
  pass <- function(cur, ang, wt) {
    out <- cur
    for (i in 1:25) {
      nb <- order(replace(d[i, ], i, Inf))[1:6]
      tr <- NULL
      for (a in 1:5) for (b in (a + 1):6) {
        u <- p[nb[a], ] - p[i, ]
        z <- p[nb[b], ] - p[i, ]
        cs <- sum(u * z) / sqrt(sum(u^2) * sum(z^2))
        if (cs <= cos(ang * pi / 180) + 1e-12) tr <- rbind(tr, nb[c(a, b)])
      }
      if (is.null(tr)) next
      lo <- pmin(cur[tr[, 1]], cur[tr[, 2]])
      hi <- pmax(cur[tr[, 1]], cur[tr[, 2]])
      if (is.null(wt)) {
        l <- median(lo)
        h <- median(hi)
      } else {
        wl <- ifelse(cur[tr[, 1]] <= cur[tr[, 2]], wt[tr[, 1]], wt[tr[, 2]])
        wh <- ifelse(cur[tr[, 1]] <= cur[tr[, 2]], wt[tr[, 2]], wt[tr[, 1]])
        wm <- function(x, u) {
          o <- order(x)
          x[o][which(cumsum(u[o]) >= sum(u) / 2)[1]]
        }
        l <- wm(lo, wl)
        h <- wm(hi, wh)
      }
      out[i] <- median(c(l, cur[i], h))
    }
    out
  }
  r1 <- pass(pass(v, 135, NULL), 135, NULL)
  expect_equal(hdbang(p, v = v, nn = 6, iter = 2), r1, tolerance = 1e-12)
  r2 <- pass(v, 120, w)
  expect_equal(hdbang(p, v = v, w = w, nn = 6, ang = 120), r2,
               tolerance = 1e-12)
})
