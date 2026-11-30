# detcrv(): DET points, ROCCH equal error rate, precision and recall.

test_that("detcrv by hand on a small set", {
  r <- detcrv(c(2, 4, 5), c(1, 3, 4))
  expect_s3_class(r, "detcrv")
  expect_equal(r$tab$thr, c(-Inf, 1, 2, 3, 4, 5),
      tolerance = testthat_tolerance())
  expect_equal(r$tab$pmiss, c(0, 0, 1, 1, 2, 3) / 3,
      tolerance = testthat_tolerance())
  expect_equal(r$tab$pfa, c(3, 2, 2, 1, 0, 0) / 3,
      tolerance = testthat_tolerance())
  expect_equal(r$tab$rec, 1 - r$tab$pmiss, tolerance = testthat_tolerance())
  expect_equal(r$tab$prec[4], 2 / 3, tolerance = testthat_tolerance())
  expect_true(is.na(r$tab$prec[6]))
  expect_equal(r$eer, 1 / 3, tolerance = 1e-14)
  expect_equal(r$hull$pfa, c(0, 2 / 3, 1), tolerance = testthat_tolerance())
})

# the definition: max over w of the minimum weighted error, on a fine grid
eerw <- function(pf, pm) {
  w <- seq(0, 1, length.out = 20001)
  max(vapply(w, function(v) min(v * pf + (1 - v) * pm), 0))
}

test_that("detcrv EER equals max-min of the weighted errors", {
  set.seed(7)
  for (k in 1:5) {
    s <- round(rnorm(25, 1.5), 1)
    d <- round(rnorm(40), 1)
    r <- detcrv(s, d)
    expect_equal(r$eer, eerw(r$tab$pfa, r$tab$pmiss), tolerance = 1e-4)
    # rates from the definition at each threshold
    expect_equal(r$tab$pmiss, vapply(r$tab$thr, function(t) mean(s <= t), 0),
        tolerance = testthat_tolerance())
    expect_equal(r$tab$pfa, vapply(r$tab$thr, function(t) mean(d > t), 0),
        tolerance = testthat_tolerance())
  }
})

test_that("detcrv edge cases", {
  # separated classes: EER 0
  expect_equal(detcrv(c(5, 6), c(1, 2))$eer, 0,
      tolerance = testthat_tolerance())
  # reversed classes: the hull holds the trivial decisions, EER 1/2
  expect_equal(detcrv(c(1, 2), c(5, 6))$eer, 0.5)
  # identical classes: EER 1/2
  expect_equal(detcrv(c(1, 2, 3), c(1, 2, 3))$eer, 0.5)
  # one score each
  expect_equal(nrow(detcrv(1, 2)$tab), 3, tolerance = testthat_tolerance())
  set.seed(2)
  s <- rnorm(20, 1)
  d <- rnorm(20)
  expect_equal(detcrv(s, d)$eer, detcrv(rev(s), sample(d))$eer,
      tolerance = testthat_tolerance())
})

test_that("detcrv refuses impossible inputs", {
  expect_error(detcrv(numeric(0), 1), "at least one")
  expect_error(detcrv(c(1, NA), 1))
  expect_error(detcrv(c(1, Inf), 1), "finite")
})

test_that("detcrv plots", {
  pdf(NULL)
  on.exit(dev.off())
  set.seed(1)
  r <- detcrv(rnorm(100, 2), rnorm(100))
  d <- plot(r)
  expect_true(all(d$pfa > 0 & d$pfa < 1))
  h <- plot(r, type = "hist")
  expect_equal(sum(h$same * (h$hi - h$lo)), 1, tolerance = 1e-12)
  p <- plot(r, type = "pr")
  expect_setequal(unique(p$series), c("precision", "recall"))
})

test_that("detcrv hull is the lower hull, ending at (1, 0)", {
  # the lowest score is same source: points (1, 0) and (1, 1/2)
  r <- detcrv(c(0, 2), 1)
  expect_equal(r$hull$pfa, c(0, 1), tolerance = testthat_tolerance())
  expect_equal(r$hull$pmiss, c(0.5, 0))
  expect_equal(r$eer, 1 / 3, tolerance = testthat_tolerance())
  set.seed(3)
  for (k in 1:50) {
    r <- detcrv(sample(0:4, 5, TRUE), sample(0:4, 6, TRUE))
    h <- r$hull
    expect_true(all(h$pfa + h$pmiss <= 1 + 1e-12))
    expect_true(all(diff(h$pfa) > 0))
    expect_lte(r$eer, 0.5)
  }
})
