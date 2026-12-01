# bnet(): the hit-and-run cab network of Dawid and Mortera (2020, Tables
# 8.1-8.6, Figures 8.2-8.8), each printed value also derived by hand.

cabnet <- function(prior = c(white = 0.62, blue = 0.38), fleet = FALSE) {
  st <- c("white", "blue")
  wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2), list(witness = st, cab = st))
  flk <- array(c(0.9, 0.1, 0.1, 0.9), c(2, 2), list(flake = st, cab = st))
  if (!fleet) {
    return(list(cab = prior, witness = wit, flake = flk))
  }
  fl <- c(WHITE = 0.8, BLUE = 0.2)
  cab <- array(c(0.7, 0.3, 0.3, 0.7), c(2, 2),
               list(cab = st, fleet = c("WHITE", "BLUE")))
  list(witness = wit, flake = flk, cab = cab, fleet = fl)
}

test_that("bnet reproduces the cab example", {
  r <- bnet(cabnet())
  expect_output(print(r))
  expect_equal(r$marg$witness[["blue"]], 0.2 * 0.62 + 0.7 * 0.38,
      tolerance = testthat_tolerance())
  expect_equal(round(r$marg$witness[["blue"]], 2), 0.39)
  expect_equal(round(r$marg$flake[["blue"]], 4), 0.404)
  expect_identical(r$pev, 1)
  r <- bnet(cabnet(), ev = c(witness = "blue"))
  expect_equal(r$marg$cab[["blue"]],
               0.38 * 0.7 / (0.2 * 0.62 + 0.7 * 0.38), tolerance = 1e-14)
  expect_equal(round(100 * r$marg$cab, 2), c(white = 31.79, blue = 68.21))
  expect_equal(r$pev, 0.39, tolerance = 1e-14)
  expect_equal(r$marg$witness, c(white = 0, blue = 1),
      tolerance = testthat_tolerance())
  r <- bnet(cabnet(c(white = 0.5, blue = 0.5)), ev = list(witness = "blue"))
  expect_equal(r$pev, 0.45, tolerance = 1e-14)
  expect_equal(r$marg$cab[["blue"]] / r$marg$cab[["white"]], 3.5,
               tolerance = 1e-13)
  expect_equal(round(r$marg$cab[["blue"]], 2), 0.78)
  both <- c(witness = "blue", flake = "blue")
  r <- bnet(cabnet(), ev = both)
  b <- 0.38 * 0.7 * 0.9
  w <- 0.62 * 0.2 * 0.1
  expect_equal(r$marg$cab[["blue"]], b / (b + w), tolerance = 1e-14)
  expect_equal(round(100 * r$marg$cab, 2), c(white = 4.92, blue = 95.08))
  r <- bnet(cabnet(fleet = TRUE), ev = both)
  expect_equal(round(100 * r$marg$fleet, 2), c(WHITE = 64.50, BLUE = 35.50))
  expect_equal(round(100 * r$marg$cab, 2), c(white = 4.92, blue = 95.08))
  pw <- 0.8 * (0.7 * w / 0.62 + 0.3 * b / 0.38)
  expect_equal(r$marg$fleet[["WHITE"]], pw / (b + w), tolerance = 1e-13)
  expect_equal(round(100 * bnet(cabnet(fleet = TRUE))$marg$cab, 2),
               c(white = 62, blue = 38), tolerance = testthat_tolerance())
})

test_that("bnet parent states in another order and node order", {
  n <- cabnet(fleet = TRUE)
  n$cab <- n$cab[, 2:1]
  n <- n[c("fleet", "cab", "flake", "witness")]
  r <- bnet(n, ev = c(witness = "blue", flake = "blue"))
  expect_equal(round(100 * r$marg$fleet, 2), c(WHITE = 64.50, BLUE = 35.50))
  n2 <- cabnet()
  n2$witness <- n2$witness[, c("blue", "white")]
  expect_equal(bnet(n2, ev = c(witness = "blue"))$marg$cab,
               bnet(cabnet(), ev = c(witness = "blue"))$marg$cab,
               tolerance = 1e-15)
})

test_that("bnet refusals", {
  e <- function(m, ...) expect_error(bnet(...), m, fixed = TRUE)
  n <- cabnet()
  e("bnet: the evidence has probability 0.",
    list(a = c(x = 1, y = 0)), ev = c(a = "y"))
  e("bnet: `ev`: witness has no state green.", n, ev = c(witness = "green"))
  e("bnet: `ev` names no node: dog.", n, ev = c(dog = "x"))
  m <- n
  m$witness[1, 1] <- 0.7
  e("bnet: the table of witness must sum to 1 over its states.", m)
  m <- n
  m$cab <- c(0.5, 0.5)
  e("bnet: the table of cab must name its states.", m)
  m <- n
  names(dimnames(m$witness))[2] <- "car"
  e("bnet: witness has a parent that is no node: car.", m)
  m <- n
  dimnames(m$witness)[[2]] <- c("white", "red")
  e("bnet: the states of cab in the table of witness differ from its own.", m)
  st <- c("x", "y")
  cyc <- list(
    a = array(c(0.5, 0.5, 0.5, 0.5), c(2, 2), list(a = st, b = st)),
    b = array(c(0.5, 0.5, 0.5, 0.5), c(2, 2), list(b = st, a = st))
  )
  e("bnet: the network has a directed cycle among a, b.", cyc)
  e("bnet: `cpt` must be a list of tables named by node, each once.",
    list(1))
  big <- lapply(stats::setNames(nm = letters[1:7]),
                function(v) stats::setNames(rep(0.1, 10), paste0("s", 1:10)))
  e("bnet: the joint table has 1e+07 cells: at most 1e6 can be", big)
})
