# Interrupts, round 3: the kernels found running on after Ctrl-C now poll,
# in the shared factorisations (src/gla.cpp, src/svla.cpp), the pair finder
# of the spatial kernels (src/swt.cpp), the pair loops of every kernel
# (kutil::intr) and their own loops; a poll that cannot return a code
# throws kutil::Stop, which the entry point turns into R's interrupt.

stops3 <- function(e) {
  ns <- asNamespace("crimlab")
  .Call(ns$C_clab_r_intrt, TRUE)
  on.exit(.Call(ns$C_clab_r_intrt, FALSE))
  tryCatch({
    force(e)
    FALSE
  }, interrupt = function(i) TRUE)
}

test_that("the kernels of stress round 3 stop at an interrupt", {
  set.seed(1)
  n <- 60
  p <- cbind(runif(n), runif(n))
  v <- rnorm(n)
  calls <- list(
    vgfit = quote(vgfit(x = p, v = v)),
    sglmx = quote(sglmx(v = v, z = cbind(1, p[, 1]), x = p)),
    smixm = quote(smixm(v = v, z = cbind(1, p[, 1]), x = p)),
    okrge = quote(okrge(x = p, v = v, at = p[1:5, ])),
    vgemp = quote(vgemp(x = p, v = v)),
    apcie = quote(apcie(y = matrix(rpois(40, 50), 10),
                        expo = matrix(1000, 10, 4))),
    optsqr = quote(optsqr(effort = rep(c(4, 8), 10), E = 2)),
    smunf = quote(smunf(D = matrix(sample(1:7, 40, TRUE), 10), maxit = 5)),
    dbscn = quote(dbscn(p, eps = 0.2)),
    erlstf = quote(erlstf(lam = 2e6, mu = 1, tgt = 0.8, t = 0.1))
  )
  for (nm in names(calls)) {
    expect_true(stops3(eval(calls[[nm]])), info = nm)
  }
})

test_that("erlstf refuses a load whose staffing cannot be counted", {
  for (l in c(1e308, 2^31)) {
    tm <- system.time(m <- tryCatch(erlstf(lam = l), error = conditionMessage))
    expect_match(m, "^erlstf: the load `lam / mu` = .* needs more servers")
    expect_lt(tm[["elapsed"]], 5)
  }
})
