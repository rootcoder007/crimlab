lam4 <- c(2, 5, 3, 1)

test_that("erlinf averages the offered load to the mean arrival rate", {
  for (ip in c("step", "linear")) {
    r <- erlinf(lam = lam4, interp = ip, mu = 1, cyc = 4, n = 400)
    # mu m(t) is a periodic average of lam(t), whose mean is mean(lam4)
    expect_equal(r$mbar, mean(lam4), tolerance = 1e-8)
    expect_gt(r$mpk, r$mbar)
    expect_lte(r$mpk, max(lam4))
  }
})

test_that("erlcyc staffs a piecewise rate by the offered-load rules", {
  for (ip in c("step", "linear")) {
    e <- erlcyc(lam = lam4, interp = ip, mu = 1.5, tgt = 0.3, cyc = 4,
                nrec = 48, rules = c("lmax", "mmax", "mavg", "lmix"))
    expect_s3_class(e, "erlcyc")
    expect_identical(e$interp, ip)
  }
})

test_that("erlisa stops at `maxit` or when the staffing settles", {
  a <- erlisa(lbar = 3, ra = 0.9, mu = 1.5, tgt = 0.3, cyc = 4, nrec = 48,
              maxit = 1)
  b <- erlisa(lbar = 3, ra = 0.9, mu = 1.5, tgt = 0.3, cyc = 4, nrec = 48,
              maxit = 50)
  expect_false(a$conv)
  expect_true(b$conv)
})
