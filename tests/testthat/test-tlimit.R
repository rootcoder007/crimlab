# A time limit (setTimeLimit(), as R.utils::withTimeout(), callr and Shiny
# set it) that expires while a kernel runs is R's ordinary error after the
# kernel has stopped, which tryCatch(error = ) catches, not an interrupt
# (src/glue.cpp rintr(), Safe).

test_that("a time limit inside a kernel is an error tryCatch catches", {
  r <- tryCatch({
    setTimeLimit(elapsed = 0.5, transient = TRUE)
    cconc(1:1e5 / 7)
    "finished"
  }, error = function(e) conditionMessage(e),
  interrupt = function(i) "interrupt")
  setTimeLimit()
  expect_match(r, "time limit")
  # the next call runs as usual: nothing is left held
  expect_s3_class(cconc(c(1, 2, 3, 4)), "cconc")
})

test_that("an interrupt is still an interrupt", {
  ns <- asNamespace("crimlab")
  .Call(ns$C_clab_r_intrt, TRUE)
  on.exit(.Call(ns$C_clab_r_intrt, FALSE))
  r <- tryCatch(cconc(1:5000 / 7),
                error = function(e) "error",
                interrupt = function(i) "interrupt")
  expect_identical(r, "interrupt")
})
