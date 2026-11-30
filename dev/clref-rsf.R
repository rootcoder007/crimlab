# Reference cases of the road-safety functions (wp3): pexcs(), ... ; in
# the format of dev/clref.R (ok() and bad() of its prelude), appended to
# its cases at integration.

# pexcs()
ok("pexcs", x = c(4, 21, 2, 3, 2, 3, 5, 1, 17, 2, 23, 14, 2, 1, 1, 7, 2, 3, 0, 2), n = c(22, 35, 23, 13, 15, 9, 34, 9, 37, 17, 38, 32, 6, 10, 17, 21, 13, 19, 11, 8), grp = c("s", "t", "t", "s", "s", "s", "t", "s", "s", "t", "s", "s", "s", "s", "t", "s", "t", "s", "t", "s"), lim = 0.6)
ok("pexcs", x = c(21, 5, 2, 2, 2), n = c(35, 34, 23, 17, 13), pstar = 0.3)
bad("pexcs", x = c(2, 3), n = c(1, 5))
bad("pexcs", x = c(2, 2, 2), n = c(4, 4, 4))

# slwin()
ok("slwin", pos = c(0.02, 0.05, 0.06, 0.08, 0.31, 0.33, 0.9), from = 0, to = 1, win = 0.2, step = 0.1, spf = 5, k = 0.4)
ok("slwin", pos = c(0.02, 0.05, 0.06, 0.08, 0.31, 0.33, 0.9), from = 0, to = 1, win = 0.1, meth = "peak", spf = 5, k = 0.4, cv = 0.9)
ok("slwin", pos = c(1.25, 1.5, 1.66, 1.9), from = 1.2, to = 2, win = 0.3, step = 0.1, w = c(1, 5, 2, 9))
bad("slwin", pos = 3, from = 0, to = 1)
bad("slwin", pos = 0.5, from = 0, to = 1, meth = "peak")

# cgba()
ok("cgba", trt = data.frame(xb = c(10, 4, 0), xa = c(3, 5, 2), pb = c(6, 3, 2), pa = c(2, 1.5, 1)), cmp = data.frame(xb = c(20, 8, 5), xa = c(9, 2, 3), pb = c(10, 4, 3), pa = c(4, 2, 1)), yrs = c(3, 1, 4, 2))
bad("cgba", trt = data.frame(xb = 1, xa = 1, pb = 1, pa = 1), cmp = data.frame(xb = 1, xa = 1, pb = 1, pa = 1), yrs = 1:3)

# shfpr()
ok("shfpr", xb = c(9, 3, 2, 6, 1, 2, 12, 3, 1, 3, 1, 3, 4), nb = c(17, 6, 6, 17, 1, 5, 18, 12, 8, 4, 10, 10, 18), xa = c(3, 2, 2, 2, 1, 0, 3, 1, 1, 0, 2, 1, 1), na = c(3, 3, 3, 3, 2, 3, 10, 2, 1, 1, 6, 7, 1))
ok("shfpr", xb = c(1, 2, 1, 1, 1, 2, 1), nb = rep(10, 7), xa = c(4, 2, 6, 8, 8, 3, 2), na = rep(20, 7))
bad("shfpr", xb = 1, nb = 2, xa = 1, na = 2)

# safbc()
ok("safbc", ben = c(33437850, 7829600, 7e6, 6.5e6, 3517400, 2936700, 1.8e6, 1.4e6, 1.2e6), cost = c(695000, 3.5e6, 3.1e6, 2.75e6, 250000, 225000, 1e5, 230000, 2e5))
ok("safbc", ben = c(20000, 50000), cost = c(1e5, 3e5), i = 0.04, y = 20, red = c(2, 4), proj = c("a", "b"))
bad("safbc", ben = 1, cost = 0)

# spfprd()
ok("spfprd", nspf = 4.0080249, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.1)
ok("spfprd", nspf = c(2.1, 3.4, 0.8), cmf = matrix(c(1, 1.1, 0.9, 1.2, 1, 1), 3), cal = 1.2, obs = c(4, 2, 1), k = c(0.2, 0.3, 0.4))
bad("spfprd", nspf = 1, k = 1)

# curepl()
ok("curepl", y = c(3, 0, 5, 2, 7, 1), mu = c(2.5, 1, 3, 2.2, 4, 1.5), x = c(5, 1, 4, 2, 6, 3))
ok("curepl", y = c(3, 0, 5, 2, 7, 1), mu = c(2.5, 1, 3, 2.2, 4, 1.5), adj = TRUE)
bad("curepl", y = 1:3, mu = 1:3)

# ttcpet()
ok("ttcpet", gap = c(30, 25, 20, 15, 12, 10, 11, 13), vf = c(20, 20, 20, 20, 19, 17, 15, 14), vl = rep(14, 8), dt = 0.5, thr = 3, tout = c(10.2, 33), tin = c(11.5, 33.8))
bad("ttcpet", tout = 2, tin = 1)

# gpdfit()
ok("gpdfit", x = c(0.3, 5.1, 2.2, 7.9, 4.4, 1.0, 6.3, 12.5, 4.9, 3.1, 8.8, 5.5, 0.7, 9.6, 4.2), u = 4, rp = c(20, 50))
ok("gpdfit", x = c(3.1, 4.7, 2.9, 5.6, 3.8, 4.1, 6.9, 3.3, 4.4, 5.0, 3.6, 4.9), type = "gev", rp = 50)
bad("gpdfit", x = 1:10)

# zicnt()
ok("zicnt", y = c(0, 3, 0, 0, 1, 0, 3, 0, 0, 0, 0, 3, 0, 1, 0, 0, 2, 0, 5, 6, 2, 2, 0, 0, 1, 0, 1, 0, 0, 2), x = data.frame(x1 = c(0.91, 0.94, 0.29, 0.83, 0.64, 0.52, 0.74, 0.13, 0.66, 0.71, 0.46, 0.72, 0.93, 0.26, 0.46, 0.94, 0.98, 0.12, 0.47, 0.56, 0.9, 0.14, 0.99, 0.95, 0.08, 0.51, 0.39, 0.91, 0.45, 0.84)))
ok("zicnt", y = c(0, 3, 0, 0, 1, 0, 3, 0, 0, 0, 0, 3, 0, 1, 0, 0, 2, 0, 5, 6, 2, 2, 0, 0, 1, 0, 1, 0, 0, 2), z = c(0.91, 0.94, 0.29, 0.83, 0.64, 0.52, 0.74, 0.13, 0.66, 0.71, 0.46, 0.72, 0.93, 0.26, 0.46, 0.94, 0.98, 0.12, 0.47, 0.56, 0.9, 0.14, 0.99, 0.95, 0.08, 0.51, 0.39, 0.91, 0.45, 0.84), dist = "negbin", type = "hurdle")
bad("zicnt", y = c(1, 2, 3))
bad("zicnt", y = c(0, 1, 2), z = c(1, 2))
