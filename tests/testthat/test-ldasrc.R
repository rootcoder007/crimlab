# ldasrc(): the map's worked example (errors and false positive rate gaps
# by hand), Brier and cost losses, three groups, ratios, bootstrap and
# refusals.

ly <- c(1, 1, 0, 0, 1, 0, 1, 0)
lg <- rep(c("a", "b"), each = 4)
lp <- cbind(m1 = c(1, 1, 1, 0, 1, 1, 1, 0), m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
            m3 = c(1, 0, 0, 0, 1, 1, 1, 1))

test_that("ldasrc: the worked example", {
  r <- ldasrc(lp, ly, lg, eps = 0, loss = "err")
  expect_s3_class(r, "ldasrc")
  expect_equal(r$tab$loss, c(0.25, 0.25, 0.375))
  expect_equal(r$tab$disp, c(0, 0.5, 1))
  expect_identical(r$tab$near, c(TRUE, TRUE, FALSE))
  expect_identical(c(r$best, r$alt), c("m1", "m1"))
  expect_equal(r$range, c(0, 0.5))
  expect_identical(r$base, "a")
  expect_output(print(r), "ldasrc: 3 models, 8 cases; best m1, alternative m1")
  r2 <- ldasrc(lp[, c(2, 1, 3)], ly, lg, eps = 0, loss = "err")
  expect_identical(c(r2$best, r2$alt), c("m2", "m1"))
  r3 <- ldasrc(lp, ly, lg, eps = 0.2, loss = "err")
  expect_identical(r3$tab$near, rep(TRUE, 3))
  expect_equal(r3$range, c(0, 1), tolerance = testthat_tolerance())
})

test_that("ldasrc: losses and disparities by hand", {
  set.seed(3)
  n <- 200
  g <- sample(c("x", "y", "z"), n, TRUE)
  y <- rbinom(n, 1, 0.4)
  P <- vapply(1:4, function(k) {
    plogis(qlogis(0.4) + 1.5 * (y - 0.4) + rnorm(n, 0, k / 2) +
             0.3 * k * (g == "z"))
  }, numeric(n))
  colnames(P) <- paste0("s", 1:4)
  r <- ldasrc(P, y, g, eps = 0.02, disp = "dp", base = "y")
  br <- colMeans((P - y)^2)
  expect_equal(r$tab$loss, unname(br), tolerance = 1e-14)
  dec <- P >= 0.5
  rate <- function(j, l) mean(dec[g == l, j])
  gx <- vapply(1:4, function(j) rate(j, "x") - rate(j, "y"), 0)
  gz <- vapply(1:4, function(j) rate(j, "z") - rate(j, "y"), 0)
  expect_equal(unname(r$gaps), unname(cbind(gx, gz)), tolerance = 1e-14)
  expect_equal(r$tab$disp, ifelse(abs(gx) >= abs(gz), gx, gz),
      tolerance = testthat_tolerance())
  near <- br <= min(br) + 0.02
  expect_identical(r$tab$near, unname(near))
  k <- which(near)
  expect_identical(r$alt, colnames(P)[k[which.min(abs(r$tab$disp[k]))]])
  rc <- ldasrc(P, y, g, loss = "cost", cost = c(fn = 3, fp = 1),
               disp = "di", cut = 0.4)
  dc <- P >= 0.4
  expect_equal(rc$tab$loss, unname(colMeans(dc * (1 - y) + 3 * (1 - dc) * y)),
      tolerance = testthat_tolerance())
  ry <- function(j, l) mean(dc[g == l, j])
  di <- cbind(vapply(1:4, function(j) ry(j, "y") / ry(j, "x"), 0),
              vapply(1:4, function(j) ry(j, "z") / ry(j, "x"), 0))
  expect_equal(unname(rc$gaps), unname(di), tolerance = 1e-14)
  o <- sample(n)
  expect_equal(ldasrc(P[o, ], y[o], g[o], eps = 0.02, disp = "dp",
                      base = "y")$tab, r$tab, tolerance = 1e-14)
})

test_that("ldasrc: undefined rates, bootstrap, missing values, refusals", {
  y0 <- c(1, 1, 0, 0, 1, 1, 1, 1)
  r <- ldasrc(lp, y0, lg, loss = "err")
  expect_true(all(is.nan(r$tab$disp)))
  expect_true(is.na(r$alt))
  b1 <- ldasrc(lp, ly, lg, eps = 0.2, loss = "err", nboot = 50, seed = 2)
  expect_identical(b1$boot, ldasrc(lp, ly, lg, eps = 0.2, loss = "err",
                                   nboot = 50, seed = 2)$boot)
  expect_identical(b1$boot$stat, c("dloss", "ddisp"))
  expect_error(ldasrc(lp, c(ly[-1], NA), lg), "narm")
  expect_identical(ldasrc(lp, c(ly[-1], NA), lg, narm = TRUE)$ndrop, 1L)
  expect_error(ldasrc(lp, ly + 1, lg), "0 or 1")
  expect_error(ldasrc(lp, ly, lg, loss = "auc"), "must be one of")
  expect_error(ldasrc(lp, ly, rep("a", 8)), "two groups")
  expect_error(ldasrc(lp, ly, lg, cost = 1), "two numbers")
  expect_error(ldasrc(lp[-1, ], ly, lg), "one row per case")
})

test_that("ldasrc refuses two prediction columns of one name", {
  # one name twice used to keep only the last such column, silently
  p2 <- lp[, 1:2]
  colnames(p2) <- c("a", "a")
  expect_error(ldasrc(p2, ly, lg, eps = 0, loss = "err"),
               "`pred` has two columns named a", fixed = TRUE)
})
