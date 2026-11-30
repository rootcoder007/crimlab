# Defects found while documenting (CODE-DOUBTS 8, 11-13), with tests of
# the corrected behaviour.

# the map lines from the definition in the help: blocks cut at
# unique(round(seq(0, n, length.out = b + 1))), shade ceiling(4 m / k)
mgref <- function(d, height) {
  n <- nrow(d)
  e <- unique(as.integer(round(seq(0, n, length.out = min(height, n) + 1))))
  sh <- c(" ", ".", "-", "+", "#")
  vapply(seq_len(length(e) - 1L), function(i) {
    r <- (e[i] + 1L):e[i + 1L]
    m <- colSums(is.na(d[r, , drop = FALSE]))
    paste0(sprintf("  %6d ", e[i] + 1L),
           paste(sh[ceiling(4 * m / length(r)) + 1L], collapse = ""))
  }, "")
}

test_that("missgrid() marks a block with one missing cell", {
  old <- Sys.getenv("CRIMLAB_ASCII_ONLY", NA)
  Sys.setenv(CRIMLAB_ASCII_ONLY = "1")
  on.exit(if (is.na(old)) Sys.unsetenv("CRIMLAB_ASCII_ONLY") else
    Sys.setenv(CRIMLAB_ASCII_ONLY = old))
  # 16 rows in 2 blocks of 8: one NA in block 1 of column a
  d <- data.frame(a = c(NA, 2:16), b = 1:16)
  capture.output(r <- missgrid(d, height = 2))
  m <- grep("^ +[0-9]+ ", r, value = TRUE)
  expect_identical(m, c("       1 . ", "       9   "))
  expect_identical(m, mgref(d, 2))
  expect_identical(
    r[length(r) - 1L],
    paste0("  legend: ' ' none  '.' >0-25%  '-' >25-50%  '+' >50-75%  ",
           "'#' >75-100% missing")
  )
  # every share 0..8 of an 8-row block: the shade is ceiling(4 m / 8)
  for (k in 0:8) {
    d <- data.frame(a = c(rep(NA, k), seq_len(8 - k)))
    capture.output(r <- missgrid(d, height = 1))
    expect_identical(grep("^ +1 ", r, value = TRUE), mgref(d, 1))
  }
  set.seed(3)
  d <- data.frame(x = ifelse(stats::runif(37) < 0.1, NA, 1),
                  y = ifelse(stats::runif(37) < 0.6, NA, 1))
  capture.output(r <- missgrid(d, height = 6))
  expect_identical(grep("^ +[0-9]+ ", r, value = TRUE), mgref(d, 6))
})

test_that("rgnmapalt() names a unit whose region is missing", {
  cw <- data.frame(inst = c("N", "S", "W", "E"),
                   cd = c(NA, "3520", " ", "3506"))
  d <- rgnmapalt(cw, "inst", "cd", c(N = "1", S = "2", W = "3", E = "3506"))
  expect_identical(d$unit, c("N", "S", "W"))
  expect_identical(d$primary, c(NA, "3520", NA))
  expect_identical(d$second, c("1", "2", "3"))
  expect_identical(d$known, rep(FALSE, 3))
  expect_false(anyNA(d$unit))
  d <- rgnmapalt(cw, "inst", "cd", c(N = "1"), known = "N")
  expect_identical(d$unit, "N")
  expect_true(d$known)
})

test_that("every srchfig() line runs; 5-9 is an approximation", {
  tab <- srchfig()
  expect_identical(nrow(tab), 36L)
  expect_identical(srchfig("5-9")$how, "approximation")
  expect_identical(as.vector(table(tab$how)[c("model", "schematic",
                                              "approximation")]),
                   c(28L, 4L, 4L))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (i in seq_len(nrow(tab))) {
    res <- tryCatch({
      eval(parse(text = tab$yours[i]), new.env())
      "runs"
    }, condition = function(e) conditionMessage(e))
    expect_identical(paste(tab$fig[i], res), paste(tab$fig[i], "runs"))
  }
})

# The fewest classification errors of a one-dimensional configuration, by
# definition: each vote split once between distinct positions, either side
# yea, or not split.
ocverr <- function(pos, y) {
  k <- !is.na(y)
  pos <- pos[k]
  y <- y[k] == 1
  u <- sort(unique(pos))
  cut <- c(-Inf, (u[-1L] + u[-length(u)]) / 2)
  min(vapply(cut, function(cc) {
    a <- pos > cc
    min(sum(a != y), sum(a == y))
  }, 0))
}
octot <- function(pos, V) sum(apply(V, 2L, function(y) ocverr(pos, y)))
# in one dimension the errors depend only on the order of the points:
# the minimum over all orders is the minimum over all configurations
ocperm <- function(n) {
  if (n == 1L) return(matrix(1L))
  p <- ocperm(n - 1L)
  do.call(rbind, lapply(seq_len(n), function(i) {
    cbind(i, ifelse(p >= i, p + 1L, p))
  }))
}

test_that("optcls() errors are the criterion, and can exceed its minimum", {
  P <- ocperm(6L)
  set.seed(11)
  gaps <- integer(0)
  for (r in 1:6) {
    V <- matrix(stats::rbinom(48, 1, 0.5), 6, 8)
    V[sample(48, 3)] <- NA
    f <- optcls(V, maxit = 50, nstart = 5, seed = r)
    best <- min(apply(P, 1L, function(o) octot(order(o), V)))
    expect_equal(f$errors, octot(f$ideal[, 1L], V),
        tolerance = testthat_tolerance())
    expect_equal(f$null,
                     sum(apply(V, 2L, function(y) {
                       min(sum(y == 1, na.rm = TRUE), sum(y == 0, na.rm = TRUE))
                     })), tolerance = testthat_tolerance())
    expect_gte(f$errors, best)
    gaps <- c(gaps, f$errors - best)
  }
  # the search is a heuristic: on these tables it stops above the minimum
  expect_true(any(gaps > 0))
  # votes cut without error along one dimension: the minimum, 0, is found
  x <- c(-1.2, -0.4, 0.1, 0.5, 1.3, 2)
  V <- outer(x, c(-1, -0.2, 0.3, 0.8, 1.5, 0, 0.9, -0.5), ">") * 1
  f <- optcls(V, maxit = 50, nstart = 5)
  expect_equal(f$errors, 0, tolerance = testthat_tolerance())
  expect_identical(octot(f$ideal[, 1L], V), 0)
})
