# The whole suite takes minutes. A check of CRAN runs none of it, so that
# the check stays inside its ten minutes; r-universe (MY_UNIVERSE) runs
# the whole suite, as the project's own checks do. With
# NOT_CRAN set (the project's own checks on every push, a developer) the
# whole suite runs, with a line per file as it ends, so that a process
# that dies leaves in testthat.Rout.fail the last file it finished. On
# Windows each test also writes its name as it starts, so that the output
# names the test a dying process was in (R6 comes with testthat, which is
# built on it).
# testthat and the package are loaded only when the suite runs: a check
# of CRAN, which runs none of it, does not spend the seconds loading them.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  library(testthat)
  library(crimlab)
  options(testthat.progress.max_fails = Inf)
  rep <- ProgressReporter$new(show_praise = FALSE)
  if (.Platform$OS.type == "windows") {
    named <- get("R6Class", envir = asNamespace("R6"))(
      "named", inherit = Reporter,
      public = list(start_test = function(context, test) {
        if (!is.null(test)) {
          cat("\n>> start:", test, "\n")
          flush(stdout())
        }
      })
    )
    rep <- MultiReporter$new(list(named$new(), rep))
  }
  test_check("crimlab", reporter = rep)
} else if (nzchar(Sys.getenv("MY_UNIVERSE"))) {
  library(testthat)
  library(crimlab)
  test_check("crimlab")
}
