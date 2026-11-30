# spcure(): the note of a fit that stopped before converging.

test_that("spcure prints a fit stopped by maxit as not converged", {
  set.seed(10)
  n <- 200
  prior <- rbinom(n, 1, 0.4)
  fail <- rbinom(n, 1, stats::plogis(-0.5 + 1.2 * prior))
  tt <- ifelse(fail == 1, rweibull(n, 1.3, 300), Inf)
  cens <- runif(n, 365, 1500)
  r <- spcure(pmin(tt, cens), as.numeric(tt <= cens), data.frame(prior))
  # stopped short by construction (a count of iterations would do so on
  # one platform only)
  r$fit[["conv"]] <- 0
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_match(out[1], " \\(not converged\\)")
})
