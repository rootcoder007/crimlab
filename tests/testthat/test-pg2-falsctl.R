# The formulas of the falsctl() help page, computed from their
# definitions in plain R and compared with the function.

test_that("falsctl() estimates, HC1 and iid errors and adjustment", {
  set.seed(5)
  n <- 80
  d <- data.frame(age = runif(n, 18, 60), u = rnorm(n))
  d$t <- rbinom(n, 1, plogis(0.8 * d$u))
  d$arrest <- 0.4 * d$t + 0.5 * d$u + rnorm(n)
  d$prior <- 0.5 * d$u + rnorm(n)
  d$height <- rnorm(n)
  r <- falsctl(d, "arrest", "t", c("prior", "height"), x = "age")
  ri <- falsctl(d, "arrest", "t", c("prior", "height"), x = "age",
                se = "iid", adj = "BH")
  x <- cbind(1, d$age, d$t)
  xi <- solve(crossprod(x))
  p <- numeric(3)
  for (k in 1:3) {
    y <- d[[c("arrest", "prior", "height")[k]]]
    b <- xi %*% crossprod(x, y)
    e <- drop(y - x %*% b)
    v <- n / (n - 3) * xi %*% crossprod(x * e) %*% xi
    expect_equal(r$tab$est[k], b[3], tolerance = 1e-10)
    expect_equal(r$tab$se[k], sqrt(v[3, 3]), tolerance = 1e-10)
    s2 <- sum(e^2) / (n - 3)
    expect_equal(ri$tab$se[k], sqrt(s2 * xi[3, 3]), tolerance = 1e-10)
    tq <- stats::qt(0.975, n - 3)
    expect_equal(r$tab$lo[k], b[3] - tq * sqrt(v[3, 3]), tolerance = 1e-10)
    p[k] <- 2 * stats::pt(-abs(b[3] / sqrt(s2 * xi[3, 3])), n - 3)
  }
  expect_equal(ri$tab$p, p, tolerance = 1e-10)
  expect_equal(ri$tab$padj[2:3], stats::p.adjust(p[2:3], "BH"),
               tolerance = 1e-10)
})
