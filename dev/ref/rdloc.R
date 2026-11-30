# Reference values of tests/testthat/test-rdloc.R: the HC1 standard error
# of the jump of sandwich::vcovCL() (one cluster per row, and clusters g)
# for the triangle-weighted local fit at h = 0.3 on simrd()'s data. From
# the package root:
#   Rscript dev/ref/rdloc.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "sandwich"
source(file.path("dev", "ref", "put.R"))

set.seed(20261120)
n <- 1500
d <- data.frame(r = runif(n, -1, 1))
d$y <- 1 + 0.8 * d$r + 2 * d$r^2 * (d$r >= 0) + 0.5 * (d$r >= 0) +
  rnorm(n, 0, 0.3)
d$t <- as.numeric(runif(n) < 0.2 + 0.6 * (d$r >= 0))
d$y2 <- 1 + 0.8 * d$r + 0.7 * d$t + rnorm(n, 0, 0.3)
d$g <- sample(1:60, n, TRUE)
h <- 0.3
w <- pmax(1 - abs(d$r / h), 0)
k <- w > 0
dd <- as.numeric(d$r >= 0)
wk <- w[k]
m <- sum(k)
dk <- data.frame(y = d$y[k], dd = dd[k], r = d$r[k], g = d$g[k])
l <- stats::lm(y ~ dd * r, dk, weights = wk)
put(list(
  inp = c(sum(d$y), sum(d$g)),
  hc1 = sqrt(sandwich::vcovCL(l, cluster = seq_len(m),
                              type = "HC1")["dd", "dd"]),
  cr1 = sqrt(sandwich::vcovCL(l, cluster = ~g, type = "HC1")["dd", "dd"])
), "rdloc", need)
