# Reference cases of the surfaces, comparisons and simulations of Groenen,
# Heiser and Meulman (1999), Van Deun and Groenen (2005) and Rabinowitz
# (1976), and of smacf()'s update options and patidx(mu); in the format of
# dev/clref.R (ok() and bad() of its prelude), appended to its cases.

r3_x4 <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
r3_d4 <- rbind(c(0, 0, 0, 5), c(0, 0, 0, 3), c(0, 0, 0, 2), c(5, 3, 2, 0))
r3_z9 <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10), c(2, -1, 10, -10, 9, -5, 7, -7, 1))
r3_dm <- as.matrix(dist(cbind(c(0, 1, 3, 4, 2), c(0, 2, 1, 3, 4))))

# shpfit(), losord() (Van Deun and Groenen 2005, Table 1; Rabinowitz 1976)
ok("shpfit", z = r3_z9)
ok("shpfit", z = r3_z9, p = Inf, rotate = TRUE)
ok("losord", R = rbind(c(1, 3, 5, 6), c(2, 3, 4, 7), c(1, 2, 6, 6), c(3, 4, 5, 7), c(2, 4, 4, 6), c(1, 3, 6, 7)))
# srf3d()
ok("srf3d", x = c(0, 0.5, 1), y = c(0, 1), z = rbind(c(0, 1), c(1, 2), c(2, 4)), levels = 1.5)
ok("srf3d", x = c(0, 0.5, 1), y = c(0, 1, 2), z = rbind(c(0, 1, 0), c(1, 2, 1), c(2, 4, 3)),
   shade = FALSE, box = FALSE, px = 0.5, py = 0.5, grid = TRUE, theta = 40)
bad("srf3d", x = c(1, 0), y = c(0, 1), z = matrix(1, 2, 2))
# smxsrf()
ok("smxsrf", X = r3_x4, D = r3_d4, k = 4, eps = c(0, 2), xlim = c(-2, 8), ylim = c(-4, 4), ngrid = 3)
ok("smxsrf", X = r3_x4, D = r3_d4, k = 4, j = 1, root = TRUE, ngrid = 3)
bad("smxsrf", X = r3_x4, D = r3_d4, k = 5)
# smxcrv()
ok("smxcrv", eps = 2, n = 5)
# shpsrf()
ok("shpsrf", z = r3_z9, ngrid = 3, x0 = c(2, 0))
ok("shpsrf", z = r3_z9, p = Inf, ngrid = 3)
# smacf() with the bound and relaxed updates and eps0
ok("smacf", D = r3_dm, upd = "bound", relax = TRUE, maxit = 20)
ok("smacf", D = r3_dm, p = 1, smooth = 2, eps0 = 1, maxit = 20)
bad("smacf", D = r3_dm, upd = "fast")
# smxcmp(), smxsim()
ok("smxcmp", D = r3_dm, nstart = 2, smooth = 2, maxit = 50)
bad("smxcmp", D = r3_dm, p = 3, methods = "tunnel")
ok("smxsim", n = 5, p = c(1, Inf), nstart = 2, smooth = 2, maxit = 50)
# losgeo()
ok("losgeo", V = rbind(c(-2, 0), c(3, 0), c(0, 0), c(0, 2), c(1, -1), c(2, 2)),
   C = rbind(c(-1, 0), c(1, 0), c(0, 1)))
bad("losgeo", V = rbind(c(-2, 0), c(3, 0)), C = rbind(c(-1, 0), c(1, 0)), pair = c(1, 1))
# shpnr(), shpsim()
ok("shpnr", z = r3_z9, step = 20, nstart = 5)
ok("shpsim", n = c(3, 4), angle = c(90, 360), nrep = 3)
# patidx(mu =)
ok("patidx", child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2), mother = c(12, 12), mu = 0.002)
ok("patidx", child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2), mother = c(12, 12), mu = 0.002,
   steps = c(0.9, 0.08))
