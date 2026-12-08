# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# One case of dev/race/run.sh: crimlab's downloads and cache, run once
# or again and again for some seconds while run.sh plants and swaps
# links. A refusal (an R error crimlab raises) is a fine outcome and is
# printed; what came back is printed too, so run.sh can look for the
# canary in it. Exits 0 unless R itself fails.
#   Rscript dev/race/race.R <case> <base> <dest> <seconds>
a <- commandArgs(TRUE)
lib <- Sys.getenv("CRIMLAB_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(crimlab))
options(crimlab.update = FALSE, crimlab.dl.retries = 0)
case <- a[[1L]]
base <- a[[2L]]
dest <- a[[3L]]
secs <- as.numeric(a[[4L]])

one <- switch(
  case,
  get = function() srcget(paste0(base, "/f.csv"), dest, over = TRUE),
  # in ranges of 1000 bytes: part files beside dest, then one joined
  chunk = function() {
    options(crimlab.dl.chunk = 1000)
    srcget(paste0(base, "/f.csv"), dest, over = TRUE)
  },
  tab = function() odtab("k1", refresh = TRUE, base = base),
  bad = function() odtab("k2", refresh = TRUE, base = base),
  upd = function() {
    crimlab:::updmsg("0.0.1", dest, get = function() "9.9.9")
  },
  stop("no case ", case)
)
run <- function() {
  r <- tryCatch(one(), error = function(e) {
    cat("refused:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(r)) print(utils::head(as.data.frame(r)), digits = 3)
}
end <- Sys.time() + secs
n <- 0L
repeat {
  run()
  n <- n + 1L
  if (Sys.time() >= end) break
}
cat("runs:", n, "\n")
