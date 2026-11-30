# Reference cases of the wp6a functions (queues and forecasts); in the
# format of dev/clref.R (ok() and bad() of its prelude), appended to its
# cases at integration.

# mgq()
ok("mgq", lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
ok("mgq", lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
ok("mgq", lam = 0.1, mu = 0.25, cs2 = 0.5, ca2 = 2)
bad("mgq", lam = 1, mu = 1)
bad("mgq", lam = 1, mu = 2, c = 1.5)

# bdq()
ok("bdq", lam = 1, mu = 1 / 6, c = 3, k = 7)
ok("bdq", lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
ok("bdq", lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
ok("bdq", lam = 2, mu = 1, c = 3)
ok("bdq", lam = 3, mu = 1, k = 5)
bad("bdq", lam = 3, mu = 1)
bad("bdq", lam = 1, mu = 1, c = 3, k = 2)

# jacknw()
ok("jacknw", gam = c(35, 0, 0), rt = rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0)),
   mu = c(120, 10, 3), c = c(1, 3, 7))
ok("jacknw", gam = c(1, 0), rt = rbind(c(0, 1), c(0, 0)), mu = c(2, 3))
bad("jacknw", gam = c(1, 0), rt = rbind(c(0, 1), c(1, 0)), mu = c(9, 9))

# fluidq()
ok("fluidq", tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
ok("fluidq", tb = c(0, 5, 15), lam = 5, mu = c(0, 10))
ok("fluidq", tb = c(0, 10), lam = 5, mu = 2)
bad("fluidq", tb = c(0, 2, 1), lam = 1, mu = 1)

# qsamp()
ok("qsamp", at = c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26), st = c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3))
ok("qsamp", at = c(0, 1, 1, 2, 5), st = c(3, 2, 2, 1, 1), c = 2)
ok("qsamp", at = 5, st = 2)
bad("qsamp", at = c(1, 0), st = c(1, 1))

# erlcost()
ok("erlcost", lam = 12, mu = 4, cs = 30, cw = 40)
ok("erlcost", lam = 12, mu = 4, cs = 30, cw = 40, on = "lq", cmax = 9)
bad("erlcost", lam = 5, mu = 1, cs = 1, cw = 1, cmax = 4)

# qmlfit()
ok("qmlfit", na = 60, nc = 60, t = 400, tb = 300)
ok("qmlfit", na = 25, nc = 22, t = 50, tb = 30, level = 0.9)
bad("qmlfit", na = 1, nc = 1, t = 1, tb = 2)

# crstn()
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, h = 3)
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, type = "sba")
ok("crstn", y = c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0), a = 0.2, b = 0.1, type = "tsb")
ok("crstn", y = c(0, 0, 5))
bad("crstn", y = c(0, 0))

# cpelt()
ok("cpelt", y = c(0.1, -0.2, 0.3, 0, 5.2, 4.9, 5.1, 5, 1.1, 0.8, 1, 1.2), s2 = 0.05)
ok("cpelt", y = c(0.1, -0.2, 0.3, 0, 5.2, 4.9, 5.1, 5, 1.1, 0.8, 1, 1.2), pen = 3, s2 = 1, minseg = 3)
ok("cpelt", y = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5))
bad("cpelt", y = 1)

# prepri()
ok("prepri", lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5))
ok("prepri", lam = c(0.2, 0.3), mu = c(1, 2), cs2 = c(1 / 3, 0.5))
ok("prepri", lam = c(0.5, 0), mu = 1)
bad("prepri", lam = c(0.6, 0.5), mu = 1)

# jackcl()
ok("jackcl", rt = rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0)), mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
ok("jackcl", rt = rbind(c(0, 0.5, 0.5), c(0.5, 0, 0.5), c(1, 0, 0)), mu = c(1, 5, 5), c = c(5, 2, 2), n = 8)
bad("jackcl", rt = diag(2), mu = 1, n = 2)

# erltr(), erlmap()
ok("erltr", lam = c(6, 6, 6, 6), mu = 1, c = 8, days = 1)
ok("erltr", lam = c(1, 3), mu = 1, c = c(2, 3), days = 1, nmax = 40, tgt = 0.3)
bad("erltr", lam = 1, mu = 0, c = 1)
ok("erlmap", lbar = 6, ra = c(0, 0.6), mu = 1, tgt = 0.2, np = 6, plen = 2)
bad("erlmap", lbar = 10, ra = 1.5, mu = 1, tgt = 0.2)

# ediv()
ok("ediv", x = c(0.1, -0.3, 0.2, 0.4, -0.1, 0, 0.3, -0.2, 3.1, 2.8, 3.3, 2.9, 3, 3.2, 2.7, 3.1),
   nperm = 19, minseg = 4, seed = 5)
ok("ediv", x = rep(1:4, 20), nperm = 39, minseg = 20, seed = 2)
bad("ediv", x = c(1, 2, 3), minseg = 2)

# etsfit()
ok("etsfit", y = c(10, 12, 11, 13, 12, 14, 13, 15, 14, 16, 15, 17), model = "AAN", h = 3, nsim = 50, seed = 1)
ok("etsfit", y = c(5, 9, 6, 10, 6, 11, 7, 12, 7, 13, 8, 14, 8, 15), per = 2, h = 4, nsim = 50, seed = 2)
bad("etsfit", y = c(1, -2, 3, 4, 5), model = "MNN", seed = 1)

# tfarim()
ok("tfarim", y = c(20.1, 19.6, 20.4, 20.2, 19.8, 25.3, 23.1, 23.9, 24.6, 25.4, 24.8, 25.6, 25.1, 24.7, 25.3, 25.2),
   x = as.numeric(1:16 >= 6), tf = c(1, 0, 0), xnew = matrix(1, 3, 1))
ok("tfarim", y = cumsum(c(0.3, -0.1, 0.4, 0.2, -0.3, 0.1, 0.5, -0.2, 0.3, 0.1, 0.2, -0.4, 0.3, 0.2)), order = c(1, 1, 0),
   xnew = matrix(0, 2, 0))
bad("tfarim", y = 1:20, order = c(1, 0))
