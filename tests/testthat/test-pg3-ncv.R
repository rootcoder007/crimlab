# The intervals of the ncvrt() help page (ci = "bjs" is the dfix branch's).

ncvfx <- function() {
  n <- 96
  i <- seq_len(n)
  pop <- data.frame(
    IDPER = sprintf("p%02d", (i - 1) %% 48 + 1), IDHH = sprintf("h%02d", i),
    YEARQ = rep(c(2021.1, 2022.2), each = 48),
    WGTPERCY = 1000 + 10 * ((i * 7) %% 13), WGTHHCY = 2000 + i,
    V2117 = rep(rep(1:4, each = 12), 2), V2118 = rep(rep(1:2, each = 6), 8),
    V3018 = rep(c("(1) Male", "(2) Female"), 48)
  )
  pop$WGTPERCY[[3L]] <- 0
  v <- c(1, 5, 9, 14, 20, 27, 33, 40, 49, 50, 58, 66, 77, 90, 3)
  inc <- data.frame(
    IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
    WGTVICCY = 2 * pop$WGTPERCY[v] + 1, V4016 = c(rep(1, 14), 1),
    V4017 = 1, V4018 = NA, V4019 = NA,
    V4529 = c(17, 11, 5, 20, 1, 56, 31, 17, 17, 14, 40, 20, 13, 12, 17),
    V4022 = c(3, 3, 3, 1, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3)
  )
  inc$V4016[[2L]] <- 12
  inc$V4017[[2L]] <- 2
  inc$V4019[[2L]] <- 2
  list(pop = pop, inc = inc)
}


test_that("ncvrt() log, wald and bjs intervals follow the help", {
  s <- ncvfx()
  for (ci in c("log", "wald", "bjs")) {
    r <- ncvrt(s$inc, s$pop, "violent", ci = ci)
    q <- if (ci == "bjs") qnorm(0.975) else qt(0.975, r$df)
    lo <- switch(ci, log = r$rate * exp(-q * r$se / r$rate),
                 r$rate - q * r$se)
    hi <- switch(ci, log = r$rate * exp(q * r$se / r$rate),
                 r$rate + q * r$se)
    expect_equal(r$lo, lo, tolerance = 1e-12)
    expect_equal(r$hi, hi, tolerance = 1e-12)
  }
  j <- ncvjn(s$inc, s$pop, unit = "incident")
  expect_equal(j$wser, j$wvic * j$nser, tolerance = testthat_tolerance())
})
