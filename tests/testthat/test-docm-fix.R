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

