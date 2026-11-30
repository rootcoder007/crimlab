# The counts of the plcvol(), alrtcx() and otpyr() help pages, from their
# definitions.

test_that("plcvol() is within plus across in the stated order", {
  ra <- c("W", "E", "E", "N", "N", "S")
  rb <- c("W", "W", "E", "N", "E", "S")
  id <- c(1, 1, 1, 2, 2, 3)
  ref <- function(o) {
    t(vapply(split(seq_along(ra), id), function(i) {
      if (o == "region") i <- i[order(ra[i], method = "radix")]
      w <- sum(ra[i] != rb[i])
      a <- sum(ra[i][-1] != ra[i][-length(i)])
      c(w, a, w + a)
    }, FUN.VALUE = numeric(3)))
  }
  for (o in c("region", "given")) {
    r <- plcvol(ra, rb, id, ord = o)
    expect_equal(unname(as.matrix(r[c("within", "across", "vm")])),
                 unname(ref(o)), tolerance = testthat_tolerance())
  }
  r <- plcvol(ra, rb, id)
  expect_equal(r$across, tapply(ra, id, function(z) length(unique(z)) - 1),
               ignore_attr = TRUE)
})

test_that("alrtcx() counts the distinct kept configurations", {
  f <- data.frame(mh = c(1, 0, 0, 1, 1), sr = c(0, 0, 1, 1, 0),
                  sw = c(0, 0, 0, 1, 0))
  id <- c(1, 1, 2, 2, 3)
  kp <- c("100", "000", "011")
  r <- alrtcx(f, id, keep = kp)
  code <- do.call(paste0, f)
  ac <- tapply(code, id, function(z) length(unique(z[z %in% kp])))
  expect_equal(r$ac, unname(c(ac)), tolerance = testthat_tolerance())
  expect_equal(r$cx, as.integer(c(ac) >= 2), tolerance = testthat_tolerance())
  expect_equal(r$anyal, unname(c(tapply(rowSums(f) > 0, id, any))) + 0L,
      tolerance = testthat_tolerance())
})

test_that("otpyr() sums the placements and joins the sorted regions", {
  d <- data.frame(
    EndFiscalYear = c(2025, 2025, 2025, 2026, 2026),
    UniqueIndividual_ID = c("a", "a", "b", "a", "c"),
    Region_AtTimeOfPlacement = c("West", "East", "East", "North", "East"),
    Region_MostRecentPlacement = c("West", "West", "East", "East", "East"),
    Gender = "Male", Age_Category = "25 to 49",
    MentalHealth_Alert = c("Yes", "No", "No", "No", "Yes"),
    SuicideRisk_Alert = "No", SuicideWatch_Alert = "No",
    Number_Of_Placements = c(3, 1, 2, 4, 1)
  )
  r <- otpyr(d)
  k <- paste(r$id, r$year)
  expect_equal(r$np[k == "a 2025"], 4, tolerance = testthat_tolerance())
  expect_identical(r$rc[k == "a 2025"], "East + West")
  expect_identical(r$rc[k == "a 2026"], "East + North")
  expect_equal(r$vm[k == "a 2025"], 1 + 1, tolerance = testthat_tolerance())
})
