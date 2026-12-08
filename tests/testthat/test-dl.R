# The download engine of R/odat.R (.odget()): chunks, resume, retries and
# the pool, on a server written below. Nothing here reaches the network
# but the last test, which runs only with CRIMLAB_LIVE=1.

# A server of the bytes `body`: .odhead() answers with its size and tag,
# .odpull() serves ranges of it. `fail` maps the first byte of a range to
# the messages its next requests get, one each, before they succeed.
# What was asked is kept in `log`.
dlsrv <- function(body, tag = "\"v1\"", ranges = TRUE, fail = list(),
                  log = new.env()) {
  log$from <- list()
  log$heads <- 0L
  log$fail <- fail
  list(
    .odhead = function(url, hdr) {
      log$heads <- log$heads + 1L
      list(status = 200L, len = length(body), ranges = ranges, tag = tag,
           enc = NA_character_, after = NA_real_)
    },
    .odpull = function(url, dest, from, to, hdr) {
      log$from[[length(log$from) + 1L]] <- from
      vapply(seq_along(dest), function(k) {
        f <- log$fail[[sprintf("%.0f", from[k])]]
        if (length(f)) {
          log$fail[[sprintf("%.0f", from[k])]] <- f[-1L]
          if (nzchar(f[[1L]])) {
            return(f[[1L]])
          }
          writeBin(body[seq_len(to[k] - from[k])], dest[k])
          return("")
        }
        writeBin(body[seq.int(from[k] + 1, to[k] + 1)], dest[k])
        ""
      }, "")
    }
  )
}

dlbody <- function(n) as.raw(seq_len(n) %% 251)


# .odget() of body by the server above, with chunks of 16 bytes and the
# pauses written into log$waits instead of slept.
dlrun <- function(dest, log, pool = 4, retries = 5, size = NA) {
  old <- options(crimlab.dl.chunk = 16, crimlab.dl.pool = pool,
                 crimlab.dl.retries = retries,
                 crimlab.dl.dir = file.path(dirname(dest), "dlp"))
  on.exit(options(old))
  log$waits <- numeric()
  log$from <- list()
  .odget("https://x.test/f.gz", dest, 60, "`db/t`", "odtab", size = size,
         sleep = function(s) log$waits <- c(log$waits, s))
}

dltmp <- function() {
  d <- tempfile("dl")
  dir.create(d)
  d
}

# the parts kept for dest (in the download folder dlrun() names)
dlleft <- function(dest) {
  list.files(file.path(dirname(dest), "dlp"), "^\\.crimlab-",
             all.files = TRUE)
}

test_that("a file of several chunks is fetched in ranges and joined", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(100)
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(body, log = log), .package = "crimlab")
  dest <- file.path(d, "t.gz")
  expect_invisible(dlrun(dest, log))
  expect_identical(readBin(dest, "raw", 200), body)
  expect_identical(log$from, list(c(0, 16, 32, 48), c(64, 80, 96)))
  expect_identical(log$heads, 1L)
  expect_length(log$waits, 0L)
  expect_length(dlleft(dest), 0L)
})

test_that("pools of 1 and 4 give the same bytes", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(1000)
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(body, log = log), .package = "crimlab")
  a <- file.path(d, "a")
  b <- file.path(d, "b")
  dlrun(a, log, pool = 1)
  expect_length(log$from, 63L)
  dlrun(b, log, pool = 4)
  expect_length(log$from, 16L)
  expect_identical(readBin(a, "raw", 2000), readBin(b, "raw", 2000))
  expect_identical(readBin(a, "raw", 2000), body)
})

test_that("a file of exactly k chunks has k full parts", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(64)
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(body, log = log), .package = "crimlab")
  dest <- file.path(d, "t")
  dlrun(dest, log)
  expect_identical(log$from, list(c(0, 16, 32, 48)))
  expect_identical(readBin(dest, "raw", 100), body)
})

test_that("a small, an empty or an unranged file comes in one stream", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  seen <- new.env()
  seen$n <- 0L
  one <- function(body) {
    function(url, destfile, ...) {
      seen$n <- seen$n + 1L
      writeBin(body, destfile)
      0L
    }
  }
  for (n in c(0L, 10L, 100L)) {
    body <- dlbody(n)
    log <- new.env()
    srv <- dlsrv(body, ranges = n != 100L, log = log)
    local_mocked_bindings(!!!srv, .package = "crimlab")
    local_mocked_bindings(download.file = one(body), .package = "utils")
    dest <- file.path(d, sprintf("f%d", n))
    dlrun(dest, log)
    expect_identical(readBin(dest, "raw", 200), body)
    expect_length(log$from, 0L)
  }
  expect_identical(seen$n, 3L)
  # a size known to fit one chunk is not asked about
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(dlbody(10), log = log), .package = "crimlab")
  dlrun(file.path(d, "g"), log, size = 10)
  expect_identical(log$heads, 0L)
  # nor is a file whose size is not asked for (size = NULL)
  dlrun(file.path(d, "h"), log, size = NULL)
  expect_identical(log$heads, 0L)
  expect_identical(seen$n, 5L)
})

test_that("a server that ignores ranges gets one stream", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(100)
  log <- new.env()
  srv <- dlsrv(body, log = log)
  srv$.odpull <- function(url, dest, from, to, hdr) {
    log$from[[length(log$from) + 1L]] <- from
    for (f in dest) writeBin(body, f)
    character(length(dest))
  }
  local_mocked_bindings(!!!srv, .package = "crimlab")
  local_mocked_bindings(download.file = function(url, destfile, ...) {
    writeBin(body, destfile)
    0L
  }, .package = "utils")
  dest <- file.path(d, "t")
  dlrun(dest, log)
  expect_length(log$from, 1L)
  expect_identical(readBin(dest, "raw", 200), body)
  expect_length(dlleft(dest), 0L)
})

test_that("a failed chunk is tried again after a growing pause", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(100)
  log <- new.env()
  busy <- "cannot open URL: HTTP status was '503 Service Unavailable'"
  local_mocked_bindings(
    !!!dlsrv(body, fail = list("32" = c(busy, "Timeout was reached", busy)),
             log = log),
    .package = "crimlab"
  )
  dest <- file.path(d, "t")
  dlrun(dest, log)
  expect_identical(readBin(dest, "raw", 200), body)
  # the failed range goes first in the next batch, alone once the rest is in
  expect_identical(log$from, list(c(0, 16, 32, 48), c(32, 64, 80, 96), 32,
                                  32))
  expect_length(log$waits, 3L)
  expect_true(all(log$waits >= c(1, 2, 4) / 2 & log$waits <= c(1, 2, 4)))
  # 503 asks for Retry-After (none here) once per pause after it
  expect_identical(log$heads, 3L)
})

test_that("Retry-After is waited for after 429", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(40)
  log <- new.env()
  srv <- dlsrv(body, fail = list("16" = "status was '429 Too Many'"),
               log = log)
  head <- srv$.odhead
  srv$.odhead <- function(url, hdr) {
    h <- head(url, hdr)
    h$after <- 7
    h
  }
  local_mocked_bindings(!!!srv, .package = "crimlab")
  dlrun(file.path(d, "t"), log)
  expect_identical(log$waits, 7)
})

test_that("a refused file is not asked for again and leaves no part", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  log <- new.env()
  gone <- "cannot open URL: HTTP status was '404 Not Found'"
  local_mocked_bindings(
    !!!dlsrv(dlbody(100), fail = list("48" = gone), log = log),
    .package = "crimlab"
  )
  dest <- file.path(d, "t")
  expect_error(dlrun(dest, log),
               "^odtab: https://x.test does not serve `db/t` \\(404\\)")
  expect_length(log$from, 1L)
  expect_length(log$waits, 0L)
  expect_false(file.exists(dest))
  expect_length(dlleft(dest), 0L)
})

test_that("an interrupted download continues where it stopped", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(100)
  log <- new.env()
  srv <- dlsrv(body, log = log)
  pull <- srv$.odpull
  # the second batch: one part whole, one short, then the line drops
  srv$.odpull <- function(url, dest, from, to, hdr) {
    if (length(log$from)) {
      log$from[[length(log$from) + 1L]] <- from
      writeBin(body[65:80], dest[1L])
      writeBin(body[81:85], dest[2L])
      stop("interrupted")
    }
    pull(url, dest, from, to, hdr)
  }
  local_mocked_bindings(!!!srv, .package = "crimlab")
  dest <- file.path(d, "t")
  expect_error(dlrun(dest, log), "interrupted")
  expect_false(file.exists(dest))
  expect_length(dlleft(dest), 7L)
  # a later call fetches only the short part and those never begun
  log2 <- new.env()
  local_mocked_bindings(!!!dlsrv(body, log = log2), .package = "crimlab")
  dlrun(dest, log2)
  expect_identical(log2$from, list(c(80, 96)))
  expect_identical(readBin(dest, "raw", 200), body)
  expect_length(dlleft(dest), 0L)
})

test_that("parts of another version of the file are not used", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  log <- new.env()
  srv <- dlsrv(dlbody(100), log = log)
  pull <- srv$.odpull
  srv$.odpull <- function(url, dest, from, to, hdr) {
    if (length(log$from)) stop("interrupted")
    pull(url, dest, from, to, hdr)
  }
  local_mocked_bindings(!!!srv, .package = "crimlab")
  dest <- file.path(d, "t")
  expect_error(dlrun(dest, log), "interrupted")
  new <- rev(dlbody(100))
  log2 <- new.env()
  local_mocked_bindings(!!!dlsrv(new, tag = "\"v2\"", log = log2),
                        .package = "crimlab")
  dlrun(dest, log2)
  expect_identical(log2$from, list(c(0, 16, 32, 48), c(64, 80, 96)))
  expect_identical(readBin(dest, "raw", 200), new)
  # nor parts kept without a tag to tell versions apart
  log3 <- new.env()
  srv <- dlsrv(new, tag = NA_character_, log = log3)
  pull <- srv$.odpull
  srv$.odpull <- function(url, dest, from, to, hdr) {
    if (length(log3$from)) stop("interrupted")
    pull(url, dest, from, to, hdr)
  }
  local_mocked_bindings(!!!srv, .package = "crimlab")
  expect_error(dlrun(file.path(d, "u"), log3), "interrupted")
  log4 <- new.env()
  local_mocked_bindings(!!!dlsrv(new, tag = NA_character_, log = log4),
                        .package = "crimlab")
  dlrun(file.path(d, "u"), log4)
  expect_length(log4$from, 2L)
  expect_identical(log4$from[[1L]], c(0, 16, 32, 48))
})

test_that("parts put beside dest by someone else are never joined", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  body <- dlbody(100)
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(body, log = log), .package = "crimlab")
  dest <- file.path(d, "t")
  # where the parts of this address went before, of the right lengths
  # and with a side file naming the version the server serves
  u <- "https://x.test/f.gz"
  id <- paste(.Call(C_clab_r_sha256, charToRaw(u)), collapse = "")
  pre <- file.path(d, paste0(".crimlab-", substr(id, 1L, 16L)))
  writeLines(c(u, "100", "16", "\"v1\""), paste0(pre, ".txt"))
  for (k in 1:7) {
    writeBin(as.raw(rep(0xee, if (k < 7L) 16L else 4L)),
             sprintf("%s.%d", pre, k))
  }
  dlrun(dest, log)
  expect_identical(readBin(dest, "raw", 200), body)
  expect_identical(log$from, list(c(0, 16, 32, 48), c(64, 80, 96)))
})

test_that("the download folder must be the user's alone", {
  skip_on_os("windows")
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- file.path(d, "open")
  dir.create(p)
  Sys.chmod(p, "0777", use_umask = FALSE)
  old <- options(crimlab.dl.dir = p)
  on.exit(options(old), add = TRUE)
  expect_error(.oddl("odtab"), "is not the user's alone")
  Sys.chmod(p, "0700", use_umask = FALSE)
  expect_identical(.oddl("odtab"), p)
})

test_that("a part that stays short stops, keeps the rest, says how far", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  log <- new.env()
  local_mocked_bindings(
    !!!dlsrv(dlbody(100), fail = list("96" = c("", "", "")), log = log),
    .package = "crimlab"
  )
  dest <- file.path(d, "t")
  expect_error(
    dlrun(dest, log, retries = 2),
    paste0("sent less than asked for\\); stopped after 3 attempts; call ",
           "again to continue from 0.0 of 0.0 MB\\.$")
  )
  expect_length(log$waits, 2L)
  expect_false(file.exists(dest))
  expect_length(dlleft(dest), 7L)
  # the joined length is checked too
  p <- list(pre = file.path(d, ".crimlab-x"), part = file.path(d, "p"),
            side = file.path(d, "s"))
  writeBin(dlbody(5), p$part)
  expect_error(.odjoin(p, dest, 6, "odtab"),
               "add up to 5 bytes where the server serves 6; they are kept")
  expect_true(file.exists(p$part))
  expect_false(file.exists(dest))
})

test_that("one stream is tried again on a timeout, not on a 404", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  n <- new.env()
  n$n <- 0L
  local_mocked_bindings(download.file = function(url, destfile, ...) {
    n$n <- n$n + 1L
    if (n$n < 3L) stop("Timeout was reached")
    writeLines("x", destfile)
    0L
  }, .package = "utils")
  got <- new.env()
  got$waits <- numeric()
  o <- list(tries = 6, wait = 60)
  .odone("https://x.test/f", file.path(d, "a"), c("User-Agent" = "t"),
         "the file", "srcget", o, function(s) got$waits <- c(got$waits, s))
  expect_identical(n$n, 3L)
  expect_length(got$waits, 2L)
  local_mocked_bindings(download.file = function(url, destfile, ...) {
    n$n <- n$n + 1L
    stop("cannot open URL: HTTP status was '404 Not Found'")
  }, .package = "utils")
  expect_error(
    .odone("https://x.test/f", file.path(d, "b"), c("User-Agent" = "t"),
           "the file", "srcget", o, function(s) stop("no pause expected")),
    "does not serve the file \\(404\\) at https://x.test/f\\.$"
  )
  expect_identical(n$n, 4L)
  local_mocked_bindings(download.file = function(...) stop("Timeout"),
                        .package = "utils")
  expect_error(
    .odone("https://x.test/f", file.path(d, "c"), c("User-Agent" = "t"),
           "the file", "srcget", list(tries = 2, wait = 0), function(s) NULL),
    paste0("within ", getOption("timeout"),
           " seconds; try again later; stopped after 2 attempts\\.$")
  )
  # a local file is not tried again
  expect_false(.odagain("cannot open", "file:///x"))
  # nor a host that cannot be found or reached (no network); a timeout is
  expect_false(.odagain("Could not resolve host", "https://x.test"))
  expect_false(.odagain("Could not connect to server", "https://x.test"))
  expect_true(.odagain("Timeout was reached", "https://x.test"))
  expect_false(.odagain("status was '410 Gone'", "https://x.test"))
})

test_that("the options are read with their defaults", {
  old <- options(crimlab.dl.chunk = NULL, crimlab.dl.pool = NULL,
                 crimlab.dl.retries = NULL, crimlab.dl.wait = NULL)
  on.exit(options(old), add = TRUE)
  expect_identical(.odopt(),
                   list(chunk = 8388608, pool = 4, tries = 6, wait = 60))
  options(crimlab.dl.chunk = 0, crimlab.dl.pool = 99,
          crimlab.dl.retries = "x", crimlab.dl.wait = -1)
  expect_identical(.odopt(), list(chunk = Inf, pool = 8, tries = 6,
                                  wait = 60))
  options(crimlab.dl.chunk = Inf, crimlab.dl.pool = 0)
  expect_identical(.odopt()[c("chunk", "pool")], list(chunk = Inf, pool = 1))
})

test_that("the pause leaves the session's random numbers alone", {
  e <- globalenv()
  had <- exists(".Random.seed", e, inherits = FALSE)
  if (had) seed <- get(".Random.seed", e)
  on.exit(if (had) assign(".Random.seed", seed, envir = e), add = TRUE)
  set.seed(1)
  a <- stats::runif(2)
  set.seed(1)
  j <- .odjit()
  expect_identical(stats::runif(2), a)
  expect_gte(j, 0)
  expect_lte(j, 1)
  rm(".Random.seed", envir = globalenv())
  .odjit()
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
})

test_that("the headers of a reply are read", {
  h <- c("HTTP/1.1 301 Moved\r\n", "Location: /b\r\n", "\r\n",
         "HTTP/2 200 \r\n", "Content-Length: 13084534\r\n",
         "accept-ranges: bytes\r\n", "Last-Modified: Sun, 1 Nov 2026\r\n",
         "Retry-After: 5\r\n", "\r\n")
  attr(h, "status") <- 200L
  r <- .odhdr(h)
  expect_identical(r$len, 13084534)
  expect_true(r$ranges)
  expect_identical(r$tag, "Sun, 1 Nov 2026")
  expect_identical(r$after, 5)
  expect_identical(r$enc, NA_character_)
  h <- c("HTTP/2 200 \r\n", "etag: \"a1\"\r\n", "content-encoding: gzip\r\n")
  attr(h, "status") <- 200L
  r <- .odhdr(h)
  expect_identical(r$tag, "\"a1\"")
  expect_false(r$ranges)
  expect_identical(r$enc, "gzip")
  expect_identical(r$len, NA_real_)
})

test_that("the pull reads its connections in turn and cuts a long reply", {
  skip_if_not(isTRUE(capabilities("libcurl")[[1L]]))
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  src <- file.path(d, "src")
  writeBin(dlbody(600000), src)
  u <- paste0("file://", if (!startsWith(src, "/")) "/",
              normalizePath(src, winslash = "/"))
  # a file:// address sends the whole file whatever the Range: so it is
  # cut one block past the range
  out <- file.path(d, c("a", "b"))
  m <- .odpull(u, out, c(0, 10), c(9, 19), c("User-Agent" = "t"))
  expect_identical(m, c("", ""))
  expect_identical(file.size(out), c(262144, 262144))
  m <- .odpull(paste0(u, "-none"), out[1L], 0, 9, c("User-Agent" = "t"))
  expect_true(nzchar(m))
})

test_that("chunked and one-stream downloads of a real table are the same", {
  skip_on_cran()
  skip_if(Sys.getenv("CRIMLAB_LIVE") != "1")
  skip_if_offline("data.crimlab.dev")
  base <- "https://data.crimlab.dev"
  key <- "tps_open_data/assault_open_data_0"
  u <- sprintf("%s/%s.csv.gz", base, key)
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old <- options(crimlab.dl.chunk = Inf)
  on.exit(options(old), add = TRUE)
  .odget(u, file.path(d, "one"), 600, "`t`", "odtab", size = NA)
  options(crimlab.dl.chunk = 1048576, crimlab.dl.pool = 4)
  .odget(u, file.path(d, "four"), 600, "`t`", "odtab", size = NA)
  expect_identical(.odhash(file.path(d, "one"), "t"),
                   .odhash(file.path(d, "four"), "t"))
})

test_that("a size from the server is checked before parts are planned", {
  d <- dltmp()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  log <- new.env()
  local_mocked_bindings(!!!dlsrv(dlbody(100), log = log),
                        .package = "crimlab")
  dest <- file.path(d, "t.gz")
  # not the manifest's size: refused, nothing asked for
  expect_error(dlrun(dest, log, size = 90), "where the manifest lists 90")
  expect_length(log$from, 0L)
  # more than a table can have: refused without making a plan
  o <- list(chunk = 16, pool = 1, tries = 1, wait = 1)
  old <- options(crimlab.dl.dir = file.path(d, "dlp"))
  on.exit(options(old), add = TRUE)
  h <- list(len = 1e13, tag = "\"x\"")
  expect_error(.odplan("http://x/y.csv.gz", dest, h, o, "odtab"),
               "more than a table can have")
})
