test_that("tabrpt() gives the check, change, rates and trend of a table", {
  d <- data.frame(year = rep(2019:2023, 2),
                  svc = rep(c("A", "B"), each = 5),
                  n = c(120, 131, 98, 105, 140, 30, 28, 41, 25, 33),
                  pop = rep(c(50000, 12000), each = 5))
  r <- tabrpt(d, "n", "year", by = "svc", pop = "pop", rnd = 5)
  expect_s3_class(r, "tabrpt")
  expect_named(r, c("check", "change", "rates", "trend"))
  # each step is the function it calls, on the columns written out
  expect_identical(r$check, catchk(d["svc"]))
  expect_identical(r$change, yoypx(d$n, d$year, by = d$svc, rnd = 5))
  expect_identical(r$rates, grprr(d$n, d$pop, grp = d$svc, per = 1000))
  expect_identical(r$trend$A, trndrr(d$n[1:5], 2019:2023,
                                     expo = rep(50000, 5)))
  expect_identical(r$trend$B, trndrr(d$n[6:10], 2019:2023,
                                     expo = rep(12000, 5)))
  expect_output(print(r), "^tabrpt: 10 group-periods")
})

test_that("tabrpt() sums a period's rows and passes over short groups", {
  d <- data.frame(t = c(1, 1, 2, 3, 4, 1, 2),
                  g1 = c("a", "a", "a", "a", "a", "b", "b"),
                  g2 = "x", n = c(3, 4, 6, 9, 12, 5, 6))
  r <- tabrpt(d, "n", "t", by = c("g1", "g2"))
  expect_named(r$trend, c("a / x", "b / x"))
  # written out: the two rows of period 1 of group a summed, 3 + 4 = 7
  expect_identical(r$trend[["a / x"]], trndrr(c(7, 6, 9, 12), c(1, 2, 3, 4)))
  expect_null(r$trend[["b / x"]])
  expect_null(r$rates)
  one <- tabrpt(d[1:5, ], "n", "t")
  expect_null(one$check)
  expect_named(one$trend, "all")
})

test_that("tabrpt() refuses what it cannot read, and says so as itself", {
  d <- data.frame(t = 1:3, n = c(1, 2, 3))
  expect_error(tabrpt(list(t = 1), "n", "t"),
               "tabrpt: `data` must be a data frame with rows.", fixed = TRUE)
  expect_error(tabrpt(d, "m", "t"),
               "tabrpt: `value` must name one column of `data`.",
               fixed = TRUE)
  expect_error(tabrpt(d, "n", c("t", "n")),
               "tabrpt: `prd` must name one column of `data`.", fixed = TRUE)
  expect_error(tabrpt(d, "n", "t", by = "z"),
               "tabrpt: `by` must name columns of `data`.", fixed = TRUE)
  expect_error(tabrpt(d, "n", "t", pop = 3),
               "tabrpt: `pop` must name one column of `data`.", fixed = TRUE)
  expect_error(tabrpt(transform(d, n = c(1, -2, 3)), "n", "t"), "^tabrpt: ")
})

test_that("tabrpt() refuses two groups that would share one label", {
  d <- data.frame(t = rep(1:3, 2), g1 = rep(c("a / b", "a"), each = 3),
                  g2 = rep(c("c", "b / c"), each = 3), n = 1:6,
                  stringsAsFactors = FALSE)
  expect_error(tabrpt(d, "n", "t", by = c("g1", "g2")),
               paste("tabrpt: two groups of `by` have the label a / b / c:",
                     "rename a value."), fixed = TRUE)
  d <- data.frame(t = rep(1:3, 2), g = rep(c(NA, "NA"), each = 3), n = 1:6,
                  stringsAsFactors = FALSE)
  expect_error(tabrpt(d, "n", "t", by = "g"),
               "tabrpt: two groups of `by` have the label NA: rename a value.",
               fixed = TRUE)
})

test_that("tabrpt() names its own arguments when a column is refused", {
  d <- data.frame(t = 1:3, n = c(1, 2, 3), p = c(10, 20, 30))
  e <- function(expr, m) expect_error(expr, paste0("tabrpt: ", m), fixed = TRUE)
  mv <- paste("`value` must name a column of finite numbers from 0 with no",
              "missing values.")
  e(tabrpt(transform(d, n = c(-1, 2, 3)), "n", "t"), mv)
  e(tabrpt(transform(d, n = c(NA, 2, 3)), "n", "t"), mv)
  e(tabrpt(transform(d, n = c("a", "b", "c")), "n", "t"), mv)
  e(tabrpt(transform(d, n = c(Inf, 2, 3)), "n", "t"), mv)
  mp <- "`prd` must name a column of finite numbers with no missing values."
  e(tabrpt(transform(d, t = c("a", "b", "c")), "n", "t"), mp)
  e(tabrpt(transform(d, t = c(1, NA, 3)), "n", "t"), mp)
  mo <- paste("`pop` must name a column of finite numbers greater than 0",
              "with no missing values.")
  e(tabrpt(transform(d, p = c(0, 20, 30)), "n", "t", pop = "p"), mo)
  e(tabrpt(transform(d, p = c(-5, 20, 30)), "n", "t", pop = "p"), mo)
  e(tabrpt(transform(d, p = c(NA, 20, 30)), "n", "t", pop = "p"), mo)
  # a count of 0 is a count; the other arguments are refused by the steps
  expect_s3_class(tabrpt(transform(d, n = c(0, 2, 3)), "n", "t"), "tabrpt")
  e(tabrpt(d, "n", "t", level = 2),
    "`level` must be one number strictly between 0 and 1.")
})
