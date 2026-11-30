# ldafit(): LDA and QDA against the Gaussian discriminant written out and
# against MASS::lda() / MASS::qda().

set.seed(12)
lx <- cbind(a = rnorm(90), b = rnorm(90), c = rnorm(90))
ly <- factor(sample(c("p", "q", "r"), 90, TRUE))
lx[ly == "q", 1] <- lx[ly == "q", 1] + 1.5
lx[ly == "r", 2] <- lx[ly == "r", 2] * 2 - 1

dens <- function(x, m, S, p) {
  z <- x - m
  log(p) - 0.5 * log(det(S)) - 0.5 * sum(z * solve(S, z))
}

test_that("LDA posteriors are those of the pooled Gaussian model", {
  f <- ldafit(lx, ly, newx = lx[1:4, ])
  M <- t(sapply(levels(ly), function(k) colMeans(lx[ly == k, ])))
  R <- lx - M[as.integer(ly), ]
  S <- crossprod(R) / (90 - 3)
  pr <- as.numeric(table(ly)) / 90
  expect_equal(unname(f$cov), unname(S), tolerance = 1e-12)
  for (i in c(1, 17, 50)) {
    d <- sapply(1:3, function(k) dens(lx[i, ], M[k, ], S, pr[k]))
    expect_equal(unname(f$post[i, ]), exp(d) / sum(exp(d)),
                 tolerance = 1e-12)
  }
  expect_equal(f$ppost, f$post[1:4, ])
  expect_equal(predict(f, lx[5, , drop = FALSE])$post,
               f$post[5, , drop = FALSE])
  # the scaling is whitened: a' S a = I
  expect_equal(unname(crossprod(f$scaling, S %*% f$scaling)), diag(2),
               tolerance = 1e-10)
})

test_that("QDA uses one covariance per class", {
  f <- ldafit(lx, ly, "qda", prior = c(p = 0.2, q = 0.3, r = 0.5))
  M <- t(sapply(levels(ly), function(k) colMeans(lx[ly == k, ])))
  Sk <- lapply(levels(ly), function(k) cov(lx[ly == k, ]))
  i <- 33
  d <- sapply(1:3, function(k) dens(lx[i, ], M[k, ], Sk[[k]],
                                    c(0.2, 0.3, 0.5)[k]))
  expect_equal(unname(f$post[i, ]), exp(d) / sum(exp(d)), tolerance = 1e-12)
  expect_equal(unname(f$prior), c(0.2, 0.3, 0.5))
})

test_that("ldafit agrees with MASS", {
  skip_if_not_installed("MASS")
  m <- MASS::lda(lx, ly)
  expect_equal(unname(ldafit(lx, ly)$post),
               unname(predict(m, lx)$posterior), tolerance = 1e-8)
  expect_equal(abs(unname(ldafit(lx, ly)$scaling)), abs(unname(m$scaling)),
               tolerance = 1e-8)
  q <- MASS::qda(lx, ly)
  expect_equal(unname(ldafit(lx, ly, "qda")$post),
               unname(predict(q, lx)$posterior), tolerance = 1e-8)
})

test_that("ldafit refuses what it cannot fit", {
  x2 <- cbind(lx, d = lx[, 1] * 2)
  expect_error(ldafit(x2, ly), "not positive definite")
  expect_error(ldafit(lx[1:6, ], ly[1:6], "qda"), "no more than the 3 columns")
  expect_error(ldafit(lx, ly, prior = c(0.5, 0.5, 0.5)), "sum to 1")
  expect_error(ldafit(lx, ly[-1]), "one value per row")
})

test_that("print and plot return the object", {
  f <- ldafit(lx, ly)
  expect_output(print(f), "Linear discriminant analysis")
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(plot(f), f)
  g <- ldafit(lx, ly, "qda")
  expect_identical(plot(g), g)
  two <- ldafit(lx, factor(ly == "p"))
  expect_identical(plot(two), two)
})

test_that("the kept model forecasts as the fit, in R, lrprd() and JSON", {
  for (ty in c("lda", "qda")) {
    f <- ldafit(lx, ly, ty, newx = lx[1:7, ])
    expect_identical(f$mdl$kind, "ldafit")
    expect_identical(f$mdl$nm, colnames(lx))
    expect_equal(f$ppost, f$post[1:7, ], tolerance = 0)
    g <- lrprd(f, lx[1:7, ])
    expect_identical(g$pred, f$pred)
    expect_equal(g$prob, f$ppost, tolerance = 0)
    h <- lrprd(lrmdl(f), lx[1:7, ])
    expect_identical(h$pred, f$pred)
    expect_equal(h$prob, f$ppost, tolerance = 1e-14)
  }
  m <- f$mdl
  m$ch[1, 1] <- -1
  expect_error(lrprd(m, lx[1:2, ]), "positive diagonal")
})
