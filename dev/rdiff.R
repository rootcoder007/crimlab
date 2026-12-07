# SPDX-License-Identifier: GPL-3.0-or-later
# Differential test of two builds of crimlab: the R of main (the reference
# kept in dev/rref) against the C++ of a port. Not part of the package.
#
#   Rscript dev/rdiff.R record LIB CASES.rds     # calls seen in tests + examples
#   Rscript dev/rdiff.R run    LIB CASES.rds OUT.rds   # replay them on LIB
#   Rscript dev/rdiff.R cmp    A.rds B.rds            # compare two replays
#
# record traces every exported function of the build in LIB while the tests
# and examples run, and keeps up to CAP calls of each: the arguments as
# values and the random seed at entry. run calls each case with do.call on
# the build in LIB, so both sides are replayed the same way and names that
# come from the call itself cannot differ. cmp reports per function: equal,
# equal to 1e-10, to 1e-6, different, or an error on one side only.
a <- commandArgs(TRUE)
mode <- a[1]; lib <- a[2]
.libPaths(c(lib, .libPaths()))
CAP <- as.integer(Sys.getenv("RDIFF_CAP", "25"))
MAXB <- 4e6

if (mode == "record") {
  suppressMessages(library(crimlab))
  ns <- asNamespace("crimlab")
  ex <- getNamespaceExports("crimlab")
  ex <- ex[vapply(ex, function(n) is.function(get(n, ns)), TRUE)]
  rec <- new.env(); rec$cases <- list(); rec$n <- list(); rec$busy <- FALSE
  grab <- function(fn, env) {
    if (rec$busy || (!is.null(rec$n[[fn]]) && rec$n[[fn]] >= CAP)) return()
    rec$busy <- TRUE; on.exit(rec$busy <- FALSE)
    seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
    args <- tryCatch({
      f <- names(formals(sys.function(-1L)))
      v <- list()
      for (p in setdiff(f, "...")) {
        if (eval(call("missing", as.name(p)), env)) next
        v[p] <- list(get(p, env))
      }
      if ("..." %in% f) v <- c(v, eval(quote(list(...)), env))
      v
    }, error = function(e) NULL)
    if (is.null(args) || utils::object.size(args) > MAXB) return()
    rec$n[[fn]] <- (if (is.null(rec$n[[fn]])) 0 else rec$n[[fn]]) + 1
    rec$cases[[length(rec$cases) + 1]] <- list(fn = fn, args = args, seed = seed)
  }
  for (n in ex)
    suppressMessages(trace(n, where = ns, print = FALSE,
      tracer = bquote(get("grab", .(environment(grab)))(.(n), environment()))))
  # the examples, then the tests
  db <- tools::Rd_db("crimlab", lib.loc = lib)
  for (r in names(db)) {
    f <- tempfile(fileext = ".R")
    tools::Rd2ex(db[[r]], f, commentDonttest = FALSE)
    if (file.exists(f)) try(suppressWarnings(sys.source(f, new.env(parent = globalenv()))), silent = TRUE)
    grDevices::graphics.off()
  }
  td <- a[4]
  if (!is.na(td) && dir.exists(td))
    try(testthat::test_dir(td, package = "crimlab", load_package = "installed",
                           reporter = "silent", stop_on_failure = FALSE), silent = TRUE)
  saveRDS(rec$cases, a[3])
  cat(length(rec$cases), "cases over", length(rec$n), "functions\n")
} else if (mode == "run") {
  suppressMessages(library(crimlab))
  ns <- asNamespace("crimlab")
  cases <- readRDS(a[3])
  pdf(NULL)
  # cases FROM..TO (a[5], a[6]) of them, so that a run can be split
  from <- if (length(a) >= 5) as.integer(a[5]) else 1L
  to <- if (length(a) >= 6) min(as.integer(a[6]), length(cases)) else length(cases)
  idx <- seq.int(from, to); n <- length(idx); t00 <- proc.time()[[3]]
  # the limit is set and lifted inside one function, so that one reached in
  # compiled code, which R signals only when the call returns, is caught
  call1 <- function(k) {
    setTimeLimit(elapsed = 30, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf))
    suppressMessages(suppressWarnings(do.call(get(k$fn, ns), k$args)))
  }
  # saved every 250 calls (OUT-FROM.rds for the calls from FROM on), and
  # the index of the call under way in OUT.cur, so that a run R cannot
  # survive is taken up again past that call (dev/rdiffrun.sh)
  out <- list(); seg <- from
  save1 <- function() if (length(out))
    saveRDS(out, sprintf("%s-%06d.rds", sub("[.]rds$", "", a[4]), seg))
  for (j in seq_len(n)) {
    k <- cases[[idx[j]]]
    writeLines(as.character(idx[j]), paste0(a[4], ".cur"))
    if (!is.null(k$seed)) assign(".Random.seed", k$seed, globalenv())
    t0 <- proc.time()[[3]]
    v <- tryCatch(call1(k), error = function(e) structure(conditionMessage(e), class = "rdifferr"))
    out[[length(out) + 1]] <- list(i = idx[j], fn = k$fn, v = v, t = proc.time()[[3]] - t0)
    if (j %% 250 == 0 || j == n) {
      save1(); out <- list(); seg <- idx[j] + 1L
      message(sprintf("%s %d..%d: %d/%d (%.0f%%) %.0fs", basename(lib), from, to, j, n,
                      100 * j / n, proc.time()[[3]] - t00))
    }
  }
  writeLines("done", paste0(a[4], ".cur"))

} else if (mode == "cmp") {
  rd <- function(pre) {
    fs <- Sys.glob(paste0(pre, "-*.rds"))
    x <- do.call(c, lapply(fs, readRDS))
    cr <- Sys.glob(paste0(pre, "*.crashed"))
    for (f in cr) for (i in as.integer(readLines(f)))
      x[[length(x) + 1]] <- list(i = i, fn = "?", v = structure("crashed R", class = "rdifferr"), t = NA)
    x <- x[!duplicated(vapply(x, `[[`, 0, "i"))]
    x[order(vapply(x, `[[`, 0, "i"))]
  }
  A <- rd(a[2]); B <- rd(a[3])
  # what a result is made of, without the parts that hold no result
  clean <- function(x, d = 0) {
    if (d > 30) return(NULL)
    if (is.function(x) || is.environment(x) || inherits(x, "externalptr")) return(NULL)
    if (inherits(x, c("formula", "terms"))) { attributes(x) <- NULL; return(x) }
    if (is.list(x)) { at <- attributes(x); x <- lapply(x, clean, d + 1); attributes(x) <- at }
    for (n in setdiff(names(attributes(x)), c("names", "dim", "dimnames", "class", "row.names", "levels")))
      attr(x, n) <- if (is.environment(attr(x, n)) || is.function(attr(x, n))) NULL else clean(attr(x, n), d + 1)
    x
  }
  lvl <- function(x, y) {
    ex <- inherits(x, "rdifferr"); ey <- inherits(y, "rdifferr")
    if (ex && ey) return(if (grepl("time limit", x) || grepl("time limit", y)) "time limit" else "both error")
    if (ex != ey) return(if (ex) "error in A only" else "error in B only")
    x <- clean(x); y <- clean(y)
    if (identical(x, y)) return("identical")
    if (isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = TRUE))) return("1e-10")
    if (isTRUE(all.equal(x, y, tolerance = 1e-6))) return("1e-6")
    "DIFFERENT"
  }
  ia <- vapply(A, `[[`, 0, "i"); ib <- vapply(B, `[[`, 0, "i")
  both <- intersect(ia, ib); A <- A[match(both, ia)]; B <- B[match(both, ib)]
  fnb <- vapply(B, `[[`, "", "fn"); fna <- vapply(A, `[[`, "", "fn")
  for (q in which(fna == "?")) A[[q]]$fn <- fnb[q]
  cat(length(both), "calls on both sides\n")
  r <- data.frame(fn = vapply(A, `[[`, "", "fn"),
                  lv = mapply(function(p, q) lvl(p$v, q$v), A, B),
                  ta = vapply(A, function(x) if (is.na(x$t)) 0 else x$t, 0), tb = vapply(B, function(x) if (is.na(x$t)) 0 else x$t, 0))
  print(table(r$lv))
  bad <- r[r$lv %in% c("DIFFERENT", "error in A only", "error in B only", "1e-6"), ]
  if (nrow(bad)) { cat("\nper function, needing a look:\n"); print(table(bad$fn, bad$lv)) }
  s <- aggregate(cbind(ta, tb) ~ fn, r, sum); s <- s[s$ta > 0.05, ]
  s$speedup <- round(s$ta / pmax(s$tb, 1e-3), 1)
  cat("\nslowest in A and their speed-up in B:\n"); print(head(s[order(-s$ta), ], 25), row.names = FALSE)
  cat("\ntotal time A", round(sum(r$ta), 1), "s, B", round(sum(r$tb), 1), "s\n")
  saveRDS(r, "rdiff-cmp.rds")
}
