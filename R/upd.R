# The notice of a newer release, when the package is attached.

#' Ask whether a newer release exists
#'
#' Asks the project's release page once, now, for the number of the
#' latest release, and says whether it is newer than the installed
#' package. Nothing is sent but that request (a limit of two seconds), and
#' nothing is kept.
#'
#' Attaching the package in an interactive session asks too, at most once
#' a day, unless the notice has been turned off (see the section "Notice
#' of a newer release" of [crimlab-package]).
#'
#' The request is one HTTP HEAD of
#' <https://github.com/rootcoder007/crimlab/releases/latest>
#' ([curlGetHeaders()], redirects not followed, `timeout` 2 seconds); the
#' version is read from the `Location` header (`.../releases/tag/v<x.y.z>`)
#' and compared with [utils::compareVersion()]. Any failure (no network,
#' a timeout, an answer without that header) gives `latest = NA` and no
#' error or warning.
#'
#' @return Invisibly, a list: `current` (character, the installed
#'   version), `latest` (character, the latest release, `NA` when the page
#'   could not be reached) and `newer` (logical, `TRUE` when `latest` is
#'   above `current`; `FALSE` when `latest` is `NA`). One line is printed.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' \donttest{
#' # needs the internet
#' updchk()
#' }
#' @section Other languages:
#' The function is in the command line (`crimlab updchk ...`) and in the
#' Python, Go, Rust, Java and JavaScript bindings, by the same name and
#' arguments. There the request it makes and the reading of each answer
#' are the package's C++ code (cli/jweb.inc; R keeps its own reading and
#' base R's download functions, and reference cases check that both give
#' the same result from the same answers). The bytes are moved by each
#' language's standard library (Python `urllib`, Go `net/http`, Java
#' `java.net.http`, JavaScript `fetch()`); the command line and the Rust
#' crate fetch over https through noqtis when built with it, else through
#' the system's libcurl, loaded when needed, else refuse with "built
#' without HTTPS support: install noqtis and rebuild, or pass a saved
#' response" (`crimlab -V` names the transport). Each also runs from saved
#' answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
#' function of the caller's. Each sends the User-Agent
#' `crimlab/<version> (+https://crimlab.dev)` and no other header of its
#' own, verifies certificates and host names, follows redirects only to
#' the same host and never from https to http, and keeps nothing but what
#' R keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its
#' transport cannot reach the hosts that offer nothing newer (Statistics
#' Canada's www150.statcan.gc.ca and the Socrata portals of New York City,
#' Chicago and Los Angeles, as of November 2026); libcurl and the standard
#' libraries can. R's fetching of a large file in chunks that a later call
#' continues is R's alone: elsewhere a file comes in one request, tried
#' again as R tries it.
#' @export
updchk <- function() {
  cur <- as.character(utils::packageVersion("crimlab"))
  v <- updget()
  ok <- !is.na(v) && grepl("^[0-9]+(\\.[0-9]+)*$", v)
  new <- ok && updgt(v, cur)
  cat(
    if (!ok) {
      "crimlab: the release page could not be reached\n"
    } else if (new) {
      sprintf("crimlab %s is available (this is %s): %s\n", v, cur, updurl)
    } else {
      sprintf("crimlab %s is the latest release\n", cur)
    }
  )
  invisible(list(
    current = cur,
    latest = if (ok) v else NA_character_,
    newer = new
  ))
}

# Whether version a is above version b, both digits and dots: as
# utils::compareVersion(a, b) > 0, which turns a part above the largest
# integer into NA. Parts are compared as text without leading zeros, the
# longer one the larger.
updgt <- function(a, b) {
  x <- strsplit(c(a, b), ".", fixed = TRUE)
  k <- max(lengths(x))
  x <- lapply(x, function(p) {
    sub("^0+(?=.)", "", c(p, rep("0", k - length(p))), perl = TRUE)
  })
  d <- which(x[[1L]] != x[[2L]])
  if (!length(d)) {
    return(FALSE)
  }
  p <- x[[1L]][d[1L]]
  q <- x[[2L]][d[1L]]
  if (nchar(p) != nchar(q)) nchar(p) > nchar(q) else p > q
}

# The address that answers with the address of the latest release.
updurl <- "https://github.com/rootcoder007/crimlab/releases/latest"

# The version in the header lines of that answer, or NA.
updver <- function(h) {
  l <- grep("^location:", h, ignore.case = TRUE, value = TRUE)
  m <- regmatches(l, regexec("/releases/tag/v([0-9]+(\\.[0-9]+)*)\\s*$", l))
  v <- unlist(lapply(m, function(x) x[2L]))
  v <- v[!is.na(v)]
  if (length(v) == 0L) NA_character_ else v[[1L]]
}

# The version of the latest release, or NA when it cannot be had: two
# seconds at most, and no error or warning leaves this function.
updget <- function(url = updurl) {
  op <- options(timeout = 2)
  on.exit(options(op), add = TRUE)
  tryCatch(
    suppressWarnings(updver(curlGetHeaders(url, redirect = FALSE))),
    error = function(e) NA_character_
  )
}

# Is the notice turned off. It is on in an interactive session; a session
# that is not interactive never asks. options(crimlab.update = FALSE), the
# variable CRIMLAB_NO_UPDATE_CHECK set to anything, or CRIMLAB_UPDATE_CHECK
# set to 0, false, no or off turn it off.
updoff <- function(live = interactive()) {
  !live || isFALSE(getOption("crimlab.update")) ||
    nzchar(Sys.getenv("CRIMLAB_NO_UPDATE_CHECK")) ||
    tolower(Sys.getenv("CRIMLAB_UPDATE_CHECK")) %in%
      c("0", "false", "no", "off")
}

# The text of the notice, or NULL. The answer and its time are kept in
# `file`; the question is asked again after a day, by `get` (a test
# gives its own) or by updget().
updmsg <- function(cur, file, now = as.numeric(Sys.time()), get = NULL) {
  # a link at the file is never read through, nor written through
  old <- if (.odlnk(file)) character() else tryCatch(
    scan(file, what = "", n = 2L, quiet = TRUE),
    error = function(e) character(),
    warning = function(w) character()
  )
  t <- suppressWarnings(as.numeric(old[1L]))
  v <- old[2L]
  if (is.na(t) || now < t || now - t >= 86400) {
    v <- if (is.null(get)) updget() else get()
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    # written in a new private folder and renamed over the name
    p <- tryCatch(.odpriv(dirname(file), "updmsg"), error = function(e) "")
    if (nzchar(p)) {
      f <- file.path(p, "f")
      tryCatch({
        writeLines(paste(format(now, scientific = FALSE), v), f)
        .odkeep(f, file)
      }, error = function(e) NULL, warning = function(w) NULL,
      finally = unlink(p, recursive = TRUE))
    }
  }
  ok <- !is.na(v) && grepl("^[0-9]+(\\.[0-9]+)*$", v)
  if (!ok || !updgt(v, cur)) {
    return(NULL)
  }
  paste0(
    "crimlab ", v, " is available (this is ", cur, "): ", updurl,
    "\noptions(crimlab.update = FALSE) stops this notice."
  )
}

# The notice for this installation, or NULL.
updrun <- function() {
  if (updoff()) {
    return(NULL)
  }
  updmsg(
    as.character(utils::packageVersion("crimlab")),
    file.path(tools::R_user_dir("crimlab", "cache"), "update")
  )
}

# Whether the help-page examples run (each one is wrapped in @examplesIf
# isTRUE(getOption("crimlab.examples"))): in an interactive session, in the
# project's CI (NOT_CRAN), on r-universe (MY_UNIVERSE) and on the package
# website (IN_PKGDOWN), but not in CRAN's check, which runs them within a
# ten-minute limit. An option the user has set is left as it is.
.onLoad <- function(libname, pkgname) {
  if (is.null(getOption("crimlab.examples"))) {
    options(crimlab.examples = interactive() ||
      any(nzchar(Sys.getenv(c("NOT_CRAN", "MY_UNIVERSE", "IN_PKGDOWN")))))
  }
}

.onAttach <- function(libname, pkgname) {
  # the notice never stops the package from attaching
  m <- tryCatch(updrun(), error = function(e) NULL)
  if (!is.null(m)) {
    packageStartupMessage(m)
  }
}
