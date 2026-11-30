# Reference values of tests/testthat/test-synthc.R: the simplex-weight
# solution of quadprog::solve.QP() for the augmented synthetic-control
# problem (outcomes before 2019 and the two predictors scaled by sqrt(v))
# of the test "synthc(x =): the weights solve the augmented problem".
# From the package root:
#   Rscript dev/ref/synthc.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "quadprog"
source(file.path("dev", "ref", "put.R"))

d <- expand.grid(year = 2010:2024, town = LETTERS[1:8])
i <- match(d$town, LETTERS)
d$rate <- 20 + i + (d$year - 2010) * (0.2 + i / 20) +
  sin(seq_len(120)) - 3 * (d$town == "A" & d$year >= 2019)
d$x1 <- cos(i) + (d$year - 2010) / 50
d$x2 <- (i %% 3) + 0.1 * sin(d$year)
xm <- cbind(d$x1, d$x2)
pre <- d$year < 2019
ym <- matrix(d$rate[pre], ncol = 8)
xb <- apply(xm[pre, ], 2, tapply, d$town[pre], mean)
xs <- sweep(xb, 2, apply(xb, 2, sd), "/") %*% diag(sqrt(c(2, 0.5)))
a <- rbind(ym[, -1], t(xs[-1, ]))
b <- c(ym[, 1], xs[1, ])
D <- crossprod(a) + diag(1e-10, 7)
q <- quadprog::solve.QP(D, crossprod(a, b), cbind(1, diag(7)),
                        c(1, rep(0, 7)), meq = 1)
put(list(inp = c(sum(a), sum(b)), w = q$solution), "synthc", need)
