# Reference cases of the spatial kernels of branch wp4 (spcorr, ...), in
# the format of dev/clref.R: source after its ok() and bad() helpers.
set.seed(11)
sp4p <- round(cbind(runif(20), runif(20)), 3)
sp4v <- round(sp4p[, 1] * 3 + rnorm(20), 3)
ok("spcorr", x = sp4p[, 1], y = sp4p[, 2], v = sp4v, nb = 4, nsim = 19,
   seed = 1)
ok("spcorr", x = sp4p[, 1], y = sp4p[, 2], v = sp4v - min(sp4v),
   breaks = c(0, 0.3, 0.8, 1.5), stat = "getis", nsim = 0)
ok("spcorr", x = sp4p[, 1], y = sp4p[, 2], v = sp4v, nb = 3, stat = "geary",
   wt = "inverse", dmin = 0.05, cum = TRUE, nsim = 0)
bad("spcorr", x = sp4p[, 1], y = sp4p[, 2], v = rep(1, 20))
