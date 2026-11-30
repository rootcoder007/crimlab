# stgdid(): group-time effects, their aggregation and DID_M recomputed in R
# from the formulas of its help.

test_that("stgdid() csa cells and aggregates are those of its help", {
  set.seed(1)
  nu <- 12
  tt <- 6
  g <- rep(c(3, 5, Inf), each = 4)
  d <- expand.grid(t = 1:tt, i = 1:nu)
  d$g <- g[d$i]
  d$y <- rnorm(nu)[d$i] + 0.3 * d$t + ifelse(d$t >= d$g, 1 + 0.2 * d$t, 0) +
    rnorm(nrow(d), 0, 0.2)
  r <- stgdid(d$y, d$i, d$t, first = ifelse(is.finite(d$g), d$g, 0),
              mthd = "csa", ctrl = "notyet", reps = 0)
  y <- matrix(d$y, tt)
  att <- function(gg, t) {
    b <- if (t >= gg) gg - 1 else t - 1
    dl <- y[t, ] - y[b, ]
    co <- g != gg & g > max(t, b)
    mean(dl[g == gg]) - mean(dl[co])
  }
  a <- r$att
  for (k in seq_len(nrow(a))) {
    expect_equal(a$est[k], att(a$cohort[k], a$period[k]), tolerance = 1e-10)
  }
  post <- a$period >= a$cohort & is.finite(a$est)
  expect_equal(r$overall$est[1],
               sum(a$ncoh[post] * a$est[post]) / sum(a$ncoh[post]),
               tolerance = 1e-10)
  e1 <- a[a$evtm == 1 & is.finite(a$est), ]
  dy <- r$dynamic
  expect_equal(dy$est[dy$evtm == 1], sum(e1$ncoh * e1$est) / sum(e1$ncoh),
               tolerance = 1e-10)
})

test_that("stgdid() dcdh is DID_M of its help", {
  set.seed(2)
  nu <- 10
  tt <- 4
  tr <- matrix(0, tt, nu)
  tr[3:4, 1:3] <- 1
  tr[2:3, 4:5] <- 1
  tr[2:4, 6] <- 1
  y <- matrix(rnorm(tt * nu), tt) + tr
  d <- data.frame(i = rep(1:nu, each = tt), t = rep(1:tt, nu),
                  y = c(y), trt = c(tr))
  r <- stgdid(d$y, d$i, d$t, trt = d$trt, mthd = "dcdh", reps = 0)
  num <- 0
  den <- 0
  for (t in 2:tt) {
    dl <- y[t, ] - y[t - 1, ]
    j <- tr[t - 1, ] == 0 & tr[t, ] == 1
    s0 <- tr[t - 1, ] == 0 & tr[t, ] == 0
    l <- tr[t - 1, ] == 1 & tr[t, ] == 0
    s1 <- tr[t - 1, ] == 1 & tr[t, ] == 1
    if (any(j) && any(s0)) {
      num <- num + sum(j) * (mean(dl[j]) - mean(dl[s0]))
      den <- den + sum(j)
    }
    if (any(l) && any(s1)) {
      num <- num + sum(l) * (mean(dl[s1]) - mean(dl[l]))
      den <- den + sum(l)
    }
  }
  o <- r$overall
  expect_equal(o$est[o$term == "effect"], num / den, tolerance = 1e-10)
  expect_equal(o$n[o$term == "effect"], den, tolerance = testthat_tolerance())
})
