# Reference cases of the wp6b functions (runtst, evfac, svyrat, ppssmp,
# gform, ebwt); in the format of dev/clref.R (ok() and bad() of its
# prelude), appended to its cases at integration.

# runtst()
ok("runtst", x = c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B"), alt = "greater")
ok("runtst", x = c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610, 19842, 20310, 22500, 23080, 21916),
   type = "ud", alt = "less")
ok("runtst", x = c(5, 1, 7, 3, 3, 9, 2, 8))
ok("runtst", x = c(1, 5, 3, 5, 9), thr = 5, alt = "less")
ok("runtst", x = c(0, 0, 1, 1, 0, NA, 1), narm = TRUE)
ok("runtst", x = c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE))
bad("runtst", x = c(1, NA, 2, 3))
bad("runtst", x = c("a", "b", "c"))
bad("runtst", x = c(1, 2, 3), thr = 5)
bad("runtst", x = c(1, 2, 3, 4), type = "ud", thr = 2)
bad("runtst", x = c(1, 2, 2), type = "ud")
bad("runtst", x = c(1, 2, 3), alt = "up")

# evfac()
ok("evfac", p = c(0.0505, 0.0601))
ok("evfac", p = c(0.0505, 0.0601), trunc = 0.1)
ok("evfac", p = list(c(`1` = 0.0022, `1.4` = 0.0214, `Inf` = 1), c(`3` = 0.0030, `3.5` = 0.0304, `Inf` = 1)),
   trunc = 0.1)
ok("evfac", p = c(0.01, 0.3, 0.04, 0.9), trunc = 0.2, alpha = 0.01)
ok("evfac", y = data.frame(e1 = c(3.02, 6.6, 4.32, 10.7, 5.57), e2 = c(1.79, 2.15, 5.15, 7.46, 2.59),
                      c = c(1.45, 2.48, 0.2, 0.35, 0.29)))
ok("evfac", y = rbind(c(1, 1, 0, 2), c(2, 3, 3, 1), c(5, 4, 6, 6)), alt = "greater")
bad("evfac")
bad("evfac", p = c(0.2, 1.5))
bad("evfac", p = 0.2)
bad("evfac", p = c(0.1, 0.2), trunc = 0)
bad("evfac", y = rbind(c(1, 2), c(3, 4)))
bad("evfac", y = rbind(c(1, 1, 1), c(2, 2, 2)))

# svyrat()
px <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10, 9, 6, 11, 7, 9, 11, 10, 10)
py <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12, 9, 12, 13, 11, 10, 9, 8)
ok("svyrat", y = py, x = px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), type = "reg", N = 100)
ok("svyrat", y = py, x = px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)
ok("svyrat", y = py, x = px, tx = 1130)
ok("svyrat", y = py, x = px, x1 = c(px, 8, 14, 9, 12, 11, 13, 7, 10, 15, 6), N = 100)
ok("svyrat", y = py, x = px, tx = 1500, w = rep(c(3, 5), c(12, 13)), strata = rep(c("a", "b"), c(12, 13)),
   psu = rep(1:5, 5), type = "reg", level = 0.9)
ok("svyrat", y = py, x = px, tx = 1500, strata = rep(c("a", "b"), c(1, 24)), lonely = "adjust")
ok("svyrat", y = c(py[1:24], NA), x = px, tx = 1130, narm = TRUE)
bad("svyrat", y = py, x = px)
bad("svyrat", y = py, x = px[-1], tx = 1)
bad("svyrat", y = py, x = rep(0, 25), tx = 1)
bad("svyrat", y = py, x = rep(3, 25), tx = 75, type = "reg")
bad("svyrat", y = py, x = px, tx = 1, N = 10)
bad("svyrat", y = py, x = px, x1 = px)
bad("svyrat", y = py, x = px, tx = 1, strata = rep(1:2, c(1, 24)))
bad("svyrat", y = py, x = px, tx = 1, fpc = c(rep(100, 24), 90))
bad("svyrat", y = c(py[1:24], NA), x = px, tx = 1130)

# ppssmp()
ok("ppssmp", size = c(4, 7, 1, 9, 3, 6, 2, 8), n = 3, seed = 1)
ok("ppssmp", size = c(100, 1, 1, 1, 1), n = 2, seed = 5)
ok("ppssmp", size = c(3, 0, 5, 2, 10, 4), n = 3, method = "pivot", seed = 2)
ok("ppssmp", size = rep(1, 12), n = 4, method = "lpm", x = data.frame(e = c(0:5, 0:5), n = rep(0:1, each = 6)),
   seed = 7)
ok("ppssmp", size = c(2, 3, 1, 4, 2, 5, 3, 2, 1, 4), n = 4, method = "cube",
   x = data.frame(calls = c(12, 30, 5, 41, 9, 50, 22, 18, 3, 35), area = c(1, 2, 1, 3, 2, 3, 1, 2, 2, 1)), seed = 11)
ok("ppssmp", size = c(1, 1, 1, 1, 1, 1), n = 2, method = "cube", x = c(1, 2, 3, 4, 5, 6), seed = 3)
bad("ppssmp", size = c(1, 0, 0), n = 2, seed = 1)
bad("ppssmp", size = c(1, -1), n = 1, seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 1.5, seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, method = "lpm", seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, x = c(1, 2, 3, 4, 5), seed = 1)
bad("ppssmp", size = c(1, 2, 3, 4, 5), n = 2, method = "cube", x = c(1, 2, 3, 4), seed = 1)

# gform()
hl <- rep(c(0, 1), c(8, 12))
ha <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
hy <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)
ok("gform", y = hy, d = ha, x = hl, fam = "binom", int = TRUE, reps = 20, seed = 1)
ok("gform", y = hy, d = ha, x = hl, est = "gest", reps = 20, seed = 1)
ok("gform", y = c(3.1, 2.2, 5.4, 4.1, 6.3, 2.9, 7.7, 5.2, 4.8, 6.1), d = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1),
   x = data.frame(a = c(1, 0, 2, 1, 3, 0, 4, 2, 2, 3), b = c(0, 1, 1, 0, 0, 1, 1, 0, 1, 0)), int = TRUE, reps = 10,
   seed = 4)
# a = 2 holds both arms and every other value one: quasi-complete
# separation of d, refused
bad("gform", y = c(3.1, 2.2, 5.4, 4.1, 6.3, 2.9, 7.7, 5.2, 4.8, 6.1), d = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1),
   x = data.frame(a = c(1, 0, 2, 1, 3, 0, 4, 2, 2, 3)), est = "gest", int = TRUE, reps = 0, seed = 4)
bad("gform", y = hy + 1, d = ha, x = hl, fam = "binom", reps = 0, seed = 1)
bad("gform", y = hy, d = rep(1, 20), x = hl, reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = hl[-1], reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = data.frame(a = hl, b = hl), reps = 0, seed = 1)
bad("gform", y = hy, d = ha, x = hl, reps = 1.5, seed = 1)

# ebwt()
ok("ebwt", d = c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0), x = c(1, 1, 1, 0, 1, 0, 0, 0, 0, 1))
ok("ebwt", d = c(1, 0, 1, 0, 0, 0, 1, 0, 0, 0), x = data.frame(a = c(2, 1, 4, 3, 5, 2, 3, 6, 1, 4),
   b = c(0, 1, 1, 0, 1, 0, 1, 1, 0, 0)), y = c(5, 3, 7, 4, 6, 2, 6, 7, 1, 4))
ok("ebwt", d = c(1, 0, 1, 0, 0, 0, 1, 0, 0, 0), x = c(2, 1, 4, 3, 5, 2, 3, 6, 1, 4), mom = 2,
   q = c(1, 2, 1, 1, 0.5, 1, 1, 2, 1, 1))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = data.frame(a = c(1, 2, 3, 4, 5, 6), b = c(2, 4, 6, 8, 10, 12)))
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6), mom = 4)
bad("ebwt", d = c(1, 1, 0, 0, 0, 0), x = c(1, 2, 3, 4, 5, 6), q = c(1, 2, 3, 4, 5))
