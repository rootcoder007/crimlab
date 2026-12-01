# The session's random stream for the package's C++ core (src/bcbk.cpp):
# abcbf() and optbs() draw from R's own Mersenne-Twister through it, so
# that their draws are R's and interleave with those of the R functions
# they call.

#' The state of R's generator as the core reads it: `.Random.seed` (made
#' as R makes it when the session has none), or NULL when `RNGkind()` is
#' not the default ("Mersenne-Twister", "Inversion", "Rejection"), whose
#' draws the core does not make; with `s`, the state set to `s`.
#' @noRd
.cbrs <- function(s = NULL) {
  ge <- globalenv()
  if (!is.null(s)) {
    assign(".Random.seed", s, envir = ge)
    return(invisible(NULL))
  }
  if (!exists(".Random.seed", envir = ge, inherits = FALSE)) set.seed(NULL)
  r <- get(".Random.seed", envir = ge, inherits = FALSE)
  if (!is.integer(r) || length(r) != 626L || r[[1L]] %% 100000L != 10403L) {
    return(NULL)
  }
  r
}

#' The stream the core starts from: the session's state, or, for other
#' kinds of generator, a seed drawn from it (the core then draws from its
#' own copy of the default generator).
#' @noRd
.cbst <- function() {
  s <- .cbrs()
  if (is.null(s)) sample.int(2147483647L, 1L) else s
}

#' One call of a user's function from the core: `f(...)`, or the condition
#' object of an error or an interrupt in it, returned as a value. The core
#' evaluates this inside `R_ToplevelExec()`, so no R jump crosses its C++
#' frames; it raises the condition again once the kernel has returned.
#' @noRd
.cbkev <- function(f, ...) {
  tryCatch(f(...), error = function(e) e, interrupt = function(e) e)
}
