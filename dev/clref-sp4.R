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
ok("kdsurf2", x = sp4p[1:10, 1], y = sp4p[1:10, 2], x2 = sp4p[, 1],
   y2 = sp4p[, 2], h = 0.2, nx = 4, op = "logratio", rel = TRUE)
ok("kdsurf2", x = sp4p[1:10, 1], y = sp4p[1:10, 2], x2 = sp4p[, 1],
   y2 = sp4p[, 2], nx = 3, ny = 4, op = "diff", win = c(0, 1, 0, 1),
   edge = "uniform")
bad("kdsurf2", x = sp4p[, 1], y = sp4p[, 2], x2 = sp4p[, 1], y2 = sp4p[, 2],
    edge = "uniform")
ok("lnnidx", x = c(9, 10, 2, 4), y = c(0, 1, 0, 0.3), sx = c(0, 10, 10, 10),
   sy = c(0, 0, 0, 10), sid = c(1, 1, 2, 2))
ok("lnnidx", x = c(0, 3, 3), y = c(0, 0, 4), len = 50, dist = "manhattan")
bad("lnnidx", x = c(0, 3, 3), y = c(0, 0, 4))
ok("grvty", o = c(40, 10, 25), d = c(20, 30, 20),
   cost = matrix(c(0.5, 1.5, 2.7, 1.5, 0.5, 1.9, 2.7, 1.9, 0.5), 3), par = 0.8)
ok("grvty", o = c(40, 10, 25), d = c(20, 30, 20),
   cost = matrix(c(0.5, 1.5, 2.7, 1.5, 0.5, 1.9, 2.7, 1.9, 0.5), 3), par = 1.5,
   fun = "power", cons = "origin", tau = 0.8)
bad("grvty", o = c(40, 10, 25), d = c(20, 30, 20))
ok("clgt", y = c(1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0),
   x = cbind(c(1, 2, 3, 2, 1, 3, 3, 2, 1, 1, 2, 2), c(5, 3, 4, 2, 6, 1, 3, 5, 4, 2, 2, 7)),
   case = rep(1:4, each = 3))
bad("clgt", y = c(1, 1, 0, 0), x = cbind(1:4), case = c(1, 1, 2, 2))
ok("grfsim", x = c(0, 1, 0, 1, 0.5), y = c(0, 0, 1, 1, 0.2), v = c(1, 2, 2, 3, 1.4),
   ax = c(0.5, 0.2), ay = c(0.5, 0.8), model = "exponential", nugget = 0.1,
   psill = 1, range = 1, nsim = 3, seed = 5)
bad("grfsim", x = c(0, 1, 0, 1), y = c(0, 0, 1, 1), v = c(1, 2, 2, 3), ax = 0.5,
    ay = 0.5, model = "exponential", nugget = 0, psill = 1, range = 1, krig = "simple")
ok("mgwreg", y = c(1, 2, 3, 2, 4, 3, 5, 4, 6, 5),
   x = cbind(1, c(0, 1, 2, 1, 3, 2, 4, 3, 5, 4)), u = 0:9,
   v = c(0, 1, 0, 1, 0, 1, 0, 1, 0, 1), bw = c(10, 6))
bad("mgwreg", y = 1:4, x = cbind(1, 1:4), u = 1:4, v = 1:4)
ok("plncar", y = c(3, 5, 4, 8, 6), x = matrix(1, 5, 1),
   w = rbind(c(0, 1, 0, 0, 0), c(1, 0, 1, 0, 0), c(0, 1, 0, 1, 0),
             c(0, 0, 1, 0, 1), c(0, 0, 0, 1, 0)), nsamp = 30, burn = 20, seed = 2)
bad("plncar", y = c(3, 5, 4), x = matrix(1, 3, 1), w = diag(3))
