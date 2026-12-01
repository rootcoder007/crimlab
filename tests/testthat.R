library(testthat)
library(crimlab)

# The whole suite takes minutes. A check of CRAN runs one file of it,
# test-crimlab.R: the compiled self-test of every kernel, and one valid
# call of every exported function with the shape of its result. With
# NOT_CRAN set (the project's own checks on every push, a developer) the
# whole suite runs, with a line per file as it ends, so that a process
# that dies leaves in testthat.Rout.fail the last file it finished.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  options(testthat.progress.max_fails = Inf)
  test_check("crimlab", reporter = ProgressReporter$new(show_praise = FALSE))
} else {
  test_check("crimlab", filter = "^crimlab$")
}
