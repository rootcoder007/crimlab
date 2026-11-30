# Reference values of tests/testthat/test-ratetc.R: the estimates (and
# bootstrap errors, set.seed(2)) of grf::rank_average_treatment_effect.fit()
# for AUTOC and QINI with the AUTOC curve, and the AUTOC estimate on the
# priorities rounded to one decimal, on the data of the test "ratetc:
# scores from nuisances, bootstrap, grf". From the package root:
#   Rscript dev/ref/ratetc.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "grf"
source(file.path("dev", "ref", "put.R"))

set.seed(8)
n <- 400
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
g <- 1 + d * (y - 1) / 0.5 - (1 - d) * y / 0.5
out <- list(inp = c(sum(x), sum(g)))
for (tg in c("AUTOC", "QINI")) {
  set.seed(2)
  f <- grf::rank_average_treatment_effect.fit(g, x, target = tg)
  out[[tg]] <- c(f$estimate, f$std.err)
  if (tg == "AUTOC") out$toc <- f$TOC$estimate
}
out$round <- grf::rank_average_treatment_effect.fit(g, round(x, 1))$estimate
put(out, "ratetc", need)
