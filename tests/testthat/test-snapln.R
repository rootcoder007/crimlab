# snapln(): the worked example of the specification and a brute-force
# search over every piece written here, which the grid index must equal.

sseg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
                   y = c(0, 0, 0, 8))

# every point against every piece: the least distance, the first line
# within the tolerance, the number of lines tied
brute <- function(px, py, ln) {
  pcs <- do.call(rbind, lapply(seq_along(ln), function(k) {
    m <- ln[[k]]
    cbind(k, m[-nrow(m), 1], m[-nrow(m), 2], m[-1, 1], m[-1, 2])
  }))
  t(vapply(seq_along(px), function(i) {
    dx <- pcs[, 4] - pcs[, 2]
    dy <- pcs[, 5] - pcs[, 3]
    l2 <- dx^2 + dy^2
    u <- ifelse(l2 > 0, ((px[i] - pcs[, 2]) * dx + (py[i] - pcs[, 3]) * dy) /
                  l2, 0)
    u <- pmin(1, pmax(0, u))
    d <- sqrt((px[i] - pcs[, 2] - u * dx)^2 + (py[i] - pcs[, 3] - u * dy)^2)
    tie <- d^2 <= min(d)^2 * (1 + 2e-9)
    c(min(pcs[tie, 1]), min(d), length(unique(pcs[tie, 1])))
  }, numeric(3)))
}

test_that("snapln: the worked example", {
  r <- snapln(c(3, 9, 12, 5), c(2, 1, 4, -1), seg = sseg)
  expect_identical(r$pts$seg, c("s1", "s1", "s2", "s1"))
  expect_equal(r$pts$dist, c(2, 1, 2, 1), tolerance = testthat_tolerance())
  expect_equal(r$pts$pos, c(0.3, 0.9, 0.5, 0.5))
  expect_equal(r$pts$ties, c(1L, 2L, 1L, 1L), tolerance = testthat_tolerance())
  expect_equal(r$pts$fx, c(3, 9, 10, 5), tolerance = testthat_tolerance())
  expect_equal(r$pts$fy, c(0, 0, 4, 0), tolerance = testthat_tolerance())
  expect_equal(r$cnt$n, c(3, 1), tolerance = testthat_tolerance())
  expect_equal(r$cnt$len, c(10, 8), tolerance = testthat_tolerance())
  expect_equal(r$cnt$rate, c(0.3, 1 / 8))
  expect_identical(r$ties, 1L)
  expect_equal(r$conc[["half"]], 0.5)
  # the list form, a matrix of points and the cut-off
  ln <- list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8)))
  m <- snapln(cbind(x = c(3, 30, NA), y = c(2, 2, 1)), seg = ln, maxd = 5)
  expect_identical(m$pts$seg, c("s1", NA, NA))
  expect_equal(m$pts$dist[1:2], c(2, 20), tolerance = testthat_tolerance())
  expect_identical(c(m$out, m$miss), c(1L, 1L))
  expect_equal(m$cnt$n, c(1, 0), tolerance = testthat_tolerance())
  # the place along a polyline of several pieces
  pl <- list(a = cbind(c(0, 4, 4), c(0, 0, 6)))
  expect_equal(snapln(5, 3, seg = pl)$pts$pos, 7 / 10,
      tolerance = testthat_tolerance())
})

test_that("snapln: the grid search equals the brute-force search", {
  set.seed(21)
  for (rep in 1:4) {
    k <- c(40, 300, 5, 120)[rep]
    ln <- lapply(seq_len(k), function(j) {
      v <- sample(2:4, 1)
      x0 <- runif(1, 0, 1000)
      y0 <- runif(1, 0, 1000)
      cbind(x0 + cumsum(c(0, rnorm(v - 1, 0, 30 * rep))),
            y0 + cumsum(c(0, rnorm(v - 1, 0, 30))))
    })
    names(ln) <- sprintf("L%03d", seq_len(k))
    np <- 500
    px <- runif(np, -200, 1200)
    py <- runif(np, -200, 1200)
    # points on vertices and far away
    px[1:3] <- c(ln[[1]][1, 1], ln[[2]][2, 1], 1e5)
    py[1:3] <- c(ln[[1]][1, 2], ln[[2]][2, 2], -1e5)
    r <- snapln(px, py, seg = ln)
    b <- brute(px, py, ln)
    expect_identical(r$pts$seg, names(ln)[b[, 1]], info = rep)
    expect_equal(r$pts$dist, b[, 2], tolerance = 1e-12, info = rep)
    expect_equal(r$pts$ties, as.integer(b[, 3]), info = rep)
    expect_equal(r$pts$dist, sqrt((px - r$pts$fx)^2 + (py - r$pts$fy)^2),
        tolerance = testthat_tolerance())
  }
  # one line made of many collinear pieces and a grid of points on it
  g <- list(z = cbind(0:50, rep(0, 51)))
  r <- snapln(seq(0, 50, 0.5), rep(1, 101), seg = g)
  expect_equal(r$pts$pos, seq(0, 50, 0.5) / 50,
      tolerance = testthat_tolerance())
  expect_true(all(r$pts$ties == 1L))
})

test_that("snapln: the data frame form, lonlat, ties and errors", {
  # data frame vertices in order within each line; lines sorted by label
  df <- data.frame(id = c("b", "b", "a", "a"), x = c(0, 0, 0, 10),
                   y = c(0, 10, 0, 0))
  r <- snapln(1, 1, seg = df)
  expect_identical(r$cnt$id, c("a", "b"))
  expect_identical(r$pts$seg, "a")
  expect_identical(r$pts$ties, 2L)
  # degrees: projected about the lines' centre, distances in metres
  ll <- data.frame(id = c(1, 1), lon = c(-79.40, -79.38),
                   lat = c(43.65, 43.65))
  r <- snapln(data.frame(lon = -79.39, lat = 43.651), seg = ll,
              lonlat = TRUE)
  expect_equal(r$pts$dist, 6371008.8 * 0.001 * pi / 180, tolerance = 1e-3)
  expect_equal(r$pts$pos, 0.5, tolerance = 1e-6)
  expect_output(print(r), "snapln: 1 of 1 points")
  errs("snapln", list(
    list("`y` is missing", 1:3, seg = sseg),
    list("one pair per point", 1:3, 1:2, seg = sseg),
    list("`seg` is missing", 1, 1),
    list("`seg` must be", 1, 1, seg = list(1:3)),
    list("two or more vertices", 1, 1, seg = list(a = cbind(1, 1))),
    list("finite", 1, 1, seg = list(a = cbind(c(1, NA), c(1, 2)))),
    list("`maxd`", 1, 1, seg = sseg, maxd = -1),
    list("lonlat = TRUE", data.frame(lon = 1, lat = 1), seg = sseg),
    list("labels", 1, 1, seg = stats::setNames(list(cbind(1:2, 1:2),
                                                   cbind(1:2, 1:2)),
                                              c("a", "a"))),
    list("`lonlat`", 1, 1, seg = sseg, lonlat = NA)
  ))
})
