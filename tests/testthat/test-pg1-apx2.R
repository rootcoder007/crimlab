# The formulas of the apx2 pages (smkiv, exprun, hetfx, ccross, jntx,
# dosebin, typefx), from their definitions.

test_that("smkiv: S = h 1{p > mean + z sd} by place and season", {
  set.seed(6)
  d <- data.frame(place = rep(c("a", "b"), each = 60),
                  day = rep(as.Date("2024-06-01") + 0:59, 2))
  d$plume <- rbinom(120, 1, 0.3)
  d$pm <- rnorm(120, 8, 2) + d$plume * 6
  s <- smkiv(d, "plume", "place", "day", pm = "pm", adj = "own", z = 1.64)
  mo <- as.integer(format(d$day, "%m"))
  se <- c(1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 1)[mo]
  k <- paste(d$place, se)
  cl <- d$plume == 0
  mu <- tapply(d$pm[cl], k[cl], mean)[k]
  sdv <- tapply(d$pm[cl], k[cl], sd)[k]
  ex <- d$plume * (d$pm > mu + 1.64 * sdv)
  expect_equal(s$smoke, unname(as.numeric(ex)),
      tolerance = testthat_tolerance())
  expect_equal(s$spm, as.numeric(ex * pmax(d$pm - mu, 0)),
               tolerance = 1e-12)
})

test_that("exprun: r_it = e_it (1 + r_i,t-step)", {
  d <- data.frame(area = 1, day = c(1:5, 7, 8), x = c(0, 1, 1, 1, 1, 1, 1))
  r <- exprun(d, "x", "area", "day")
  expect_equal(r$run, c(0, 1, 2, 3, 4, 1, 2), tolerance = testthat_tolerance())
  expect_equal(r$run3p, as.numeric(r$run >= 3),
      tolerance = testthat_tolerance())
})

test_that("hetfx and dosebin: the Wald statistics (R b)'(R V R')^-1 (R b)", {
  set.seed(8)
  d <- expand.grid(day = 1:20, area = 1:10)
  d$pm <- rnorm(nrow(d), 20, 5)
  d$g <- ifelse(d$area <= 5, "lo", "hi")
  d$crimes <- rpois(nrow(d), exp(0.5 + 0.03 * d$pm))
  # fewer than ten clusters here: the warning about that is expected
  h <- suppressWarnings(hetfx(d, "pm", "g", y = "crimes", x = "pm",
                              fe = c("area", "day"), how = "split"))
  b <- h$tab$est
  v <- diag(h$tab$se^2)
  R <- matrix(c(1, -1), 1)
  w <- drop(t(R %*% b) %*% solve(R %*% v %*% t(R)) %*% (R %*% b))
  expect_equal(h$test$stat, w, tolerance = 1e-10)
  expect_equal(h$test$p, pchisq(w, 1, lower.tail = FALSE), tolerance = 1e-10)
  db <- dosebin(d, "crimes", "pm", nq = 4, fe = c("area", "day"))
  br <- quantile(d$pm, 0:4 / 4)
  bn <- cut(d$pm, br, include.lowest = TRUE)
  expect_equal(db$tab$n, as.integer(table(bn)),
      tolerance = testthat_tolerance())
  expect_equal(db$tab$mid, as.numeric(tapply(d$pm, bn, median)),
      tolerance = testthat_tolerance())
  b <- db$tab$est[-1]
  v <- db$fit$vcov[paste0("bin:", levels(bn))[-1],
                   paste0("bin:", levels(bn))[-1]]
  wa <- drop(t(b) %*% solve(v) %*% b)
  ta <- db$test
  expect_equal(ta$stat[ta$test == "all"], wa, tolerance = 1e-8)
})

test_that("jntx: the restricted cubic spline basis of the page", {
  x <- seq(0, 10, by = 0.5)
  t <- c(1, 4, 8)
  pp <- function(u) pmax(u, 0)^3
  b1 <- (pp(x - t[1]) - pp(x - t[2]) * (t[3] - t[1]) / (t[3] - t[2]) +
           pp(x - t[3]) * (t[2] - t[1]) / (t[3] - t[2])) / (t[3] - t[1])^2
  rcs <- get(".axrcs", envir = asNamespace("crimlab"))
  m <- as.matrix(rcs(x, t))
  expect_equal(unname(m[, ncol(m)]), b1, tolerance = 1e-12)
})

test_that("typefx: the adjusted p-values are p.adjust's", {
  set.seed(9)
  d <- expand.grid(day = 1:20, area = 1:8)
  d$pm <- rnorm(nrow(d), 20, 5)
  for (k in 1:3) d[[paste0("c", k)]] <- rpois(nrow(d), 2)
  # fewer than ten clusters here: the warning about that is expected
  r <- suppressWarnings(typefx(d, paste0("c", 1:3), "pm", x = "pm",
                               fe = c("area", "day")))
  expect_equal(r$tab$padj, p.adjust(r$tab$p, "holm"),
      tolerance = testthat_tolerance())
})
