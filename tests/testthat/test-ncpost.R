# ncpost(): the likelihoods by hand and from mixlr(), the posterior by
# Bayes' rule.

test_that("ncpost on one marker with two alleles, by hand", {
  mix <- data.frame(locus = "L", allele = c("a", "b"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c"),
                     freq = c(0.1, 0.2, 0.7))
  r <- ncpost(mix, freq, xmax = 3)
  l <- c(2 * 0.1 * 0.2, 0.3^4 - 0.1^4 - 0.2^4, 0.3^6 - 0.1^6 - 0.2^6)
  expect_equal(r$log10lik, log10(l), tolerance = 1e-12)
  expect_equal(r$post, l / sum(l), tolerance = 1e-12)
  pr <- c(0.5, 0.3, 0.2)
  expect_equal(ncpost(mix, freq, xmax = 3, prior = pr)$post,
               pr * l / sum(pr * l), tolerance = 1e-12)
})

test_that("ncpost agrees with mixlr over markers and a known contributor", {
  mix <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                    allele = c(14, 15, 16, 17, 16, 17, 18))
  freq <- data.frame(locus = rep(c("D3", "vWA"), c(5, 4)),
                     allele = c(13, 14, 15, 16, 17, 15, 16, 17, 18),
                     freq = c(0.05, 0.1, 0.25, 0.25, 0.2, 0.1, 0.2, 0.3, 0.2))
  ref <- data.frame(id = "V", locus = c("D3", "vWA"), a1 = c(14, 16),
                    a2 = c(16, 16))
  r <- ncpost(mix, freq, ref, known = "V", xmax = 3)
  expect_identical(r$x, 0:3)
  expect_identical(r$nc, 1:4)
  p1 <- c(`14` = 0.1, `15` = 0.25, `16` = 0.25, `17` = 0.2)
  p2 <- c(`16` = 0.2, `17` = 0.3, `18` = 0.2)
  want <- vapply(0:3, function(x) {
    mixlr(p1, c("15", "17"), x, character(0), 0)[["num"]] *
      mixlr(p2, c("17", "18"), x, character(0), 0)[["num"]]
  }, 0)
  expect_equal(10^r$log10lik, want, tolerance = 1e-12)
  expect_identical(r$post[1], 0)
})

test_that("ncpost gives 0 to a known profile the mixture excludes", {
  mix <- data.frame(locus = "L", allele = c("a", "b"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c"),
                     freq = c(0.1, 0.2, 0.7))
  ref <- data.frame(id = c("K", "J"), locus = "L", a1 = c("a", "c"),
                    a2 = c("c", "c"))
  expect_error(ncpost(mix, freq, ref, known = "K"),
               "ncpost: no number of contributors", fixed = TRUE)
})

test_that("ncpost refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  mix <- data.frame(locus = "L", allele = c("a", "z"))
  freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2))
  e(ncpost(mix, freq), "ncpost: allele z at marker L is not in `freq`.")
  e(ncpost(mix[1, ], freq, prior = 1), "`prior` must have 4 values")
  e(ncpost(mix[1, ], freq, xmax = 0), "ncpost: `xmax` must be between 1")
  e(ncpost(mix[1, ], freq, known = "K"), "`known` names K")
  e(ncpost(data.frame(a = 1), freq), "ncpost: `mix` must be a data frame")
})
