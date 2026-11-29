# The help pages are the source of every binding's reference
# (dev/rdoc.R): a sample of them carries a displayed formula with its
# ASCII form, a reference with its DOI, and the shared notation ships.

pg <- function(n) {
  db <- tools::Rd_db("crimlab")
  al <- lapply(db, function(rd) {
    tg <- vapply(rd, function(x) attr(x, "Rd_tag"), "")
    unlist(lapply(rd[tg == "\\alias"], as.character))
  })
  db[[which(vapply(al, function(a) n %in% a, NA))[1L]]]
}
dq <- function(rd) {
  r <- list()
  walk <- function(e) {
    if (identical(attr(e, "Rd_tag"), "\\deqn")) r[[length(r) + 1L]] <<- e
    else if (is.list(e)) for (k in e) walk(k)
  }
  walk(rd)
  r
}

test_that("sample pages carry formulas in LaTeX and ASCII and a DOI", {
  ref <- c(vodtst = "10.1198/016214506000000168",
           tfrp = "10.1016/S1355-0306(98)72068-4",
           bnet = "10.1111/j.2517-6161.1988.tb01721.x",
           abcbf = "10.1145/42372.42381")
  for (n in names(ref)) {
    rd <- pg(n)
    eq <- dq(rd)
    expect_gt(length(eq), 0L)
    expect_true(all(lengths(eq) == 2L), info = n)
    tg <- vapply(rd, function(x) attr(x, "Rd_tag"), "")
    rf <- paste(capture.output(print(rd[tg == "\\references"])),
                collapse = " ")
    expect_true(grepl(ref[[n]], rf, fixed = TRUE), info = n)
  }
})

test_that("the shared notation table is installed", {
  f <- system.file("doc-src", "notation.md", package = "crimlab")
  expect_true(nzchar(f))
  expect_true(any(grepl("theta_hat", readLines(f), fixed = TRUE)))
})
