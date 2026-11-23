# Reference cases of the risk-assessment family (R/rsk*.R) for the
# command line, the JSON entry and the Python package, in the format of
# dev/clref.R: source this file after the helpers of dev/clref.R (js(),
# ok(), bad()) are defined, before the cases are written. Bootstrap cases
# are left out: the command line draws from its own stream.

# cnftab()
ry <- c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1)
rp <- c(0, 0, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0)
rg <- rep(c("a", "b"), each = 6)
ok("cnftab", y = ry, pred = rp)
ok("cnftab", y = ry, pred = rp, grp = rg, base = "b", level = 0.9)
ok("cnftab", y = c("lo", "mid", "hi", "hi", "lo", "mid", "lo"),
   pred = c("lo", "hi", "hi", "mid", "lo", "mid", "mid"),
   loss = matrix(c(0, 2, 5, 1, 0, 2, 1, 1, 0), 3))
ok("cnftab", y = c(1, 1), pred = c(1, 1))
ok("cnftab", y = ry, pred = rp, grp = rep("z", 12))
bad("cnftab", y = c(0, NA), pred = c(0, 1))
bad("cnftab", y = c(0, 1), pred = 1)
bad("cnftab", y = ry, pred = rp, level = 1)
bad("cnftab", y = ry, pred = rp, grp = rg, base = "c")
bad("cnftab", y = ry, pred = rp, loss = diag(2))
bad("cnftab", y = ry, pred = rp, nboot = 2.5)

# cstcut()
rs <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
rz <- c(0, 0, 0, 1, 0, 0, 1, 0, 1, 1)
rh <- rep(c("u", "v"), 5)
ok("cstcut", score = rs, y = rz, ratio = 3)
ok("cstcut", score = rs, y = rz, ratio = 3, cap = 0.3, grp = rh)
ok("cstcut", score = rs, y = rz, cap = 0.3)
ok("cstcut", score = rs, y = rz, cap = 1)
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "cost", level = 0.9)
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "bayes")
ok("cstcut", score = rs, y = rz, ratio = 3, mthd = "bayes", cap = 0.5, grp = rh)
ok("cstcut", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), ratio = 1)
bad("cstcut", score = rs, y = rz)
bad("cstcut", score = 1:6, y = c(0, 0, 0, 1, 1, 1), ratio = 1)
bad("cstcut", score = rs, y = rep(1, 10), cap = 0.5)
bad("cstcut", score = rs, y = rz, ratio = 0)
bad("cstcut", score = rs, y = rz, cap = 1.5)
bad("cstcut", score = rs * 10, y = rz, ratio = 2, mthd = "bayes")
bad("cstcut", score = c(rs[-1], NA), y = rz, cap = 0.5)

# eqbase()
ey <- c(1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1)
eg <- rep(c("a", "b", "c"), each = 4)
ok("eqbase", y = ey, grp = eg)
ok("eqbase", y = ey, grp = eg, target = 0.2)
ok("eqbase", y = ey, grp = eg, ref = "b", w = c(1, 2, 1, 1, 3, 1, 1, 1, 2, 2, 1, 1),
   pred = c(1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 1), pred2 = c(1, 0, 0, 0, 0, 1, 1, 0, 1, 0, 1, 0))
ok("eqbase", y = c(0, 1, 1, 0), grp = rep("a", 4))
bad("eqbase", y = c(0, 1, 0, 0), grp = c("a", "a", "b", "b"))
bad("eqbase", y = ey, grp = eg, target = 0.3, ref = "a")
bad("eqbase", y = ey, grp = eg, ref = "d")
bad("eqbase", y = ey, grp = eg, target = 1)
bad("eqbase", y = c(0, 2), grp = c("a", "b"))

# eqthr()
ts <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
ty <- c(1, 0, 1, 0, 1, 1, 0, 0)
tg <- rep(c("a", "b"), each = 4)
ok("eqthr", score = ts, grp = tg, crit = "use", target = c(0.25, 0.5))
ok("eqthr", score = ts, y = ty, grp = tg, crit = "fpr", target = 0.5)
ok("eqthr", score = ts, y = ty, grp = tg, crit = "tpr", target = 0.5)
ok("eqthr", score = ts, y = ty, grp = tg, cut = 0.35)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   target = 0.5)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   target = 1)
ok("eqthr", score = c(1, 1, 1, 2, 2, 2), y = c(0, 0, 1, 0, 1, 1), grp = rep("a", 6),
   crit = "use", target = 0.3)
bad("eqthr", score = ts, grp = tg)
bad("eqthr", score = ts, y = c(0, 1, 1, 1, 1, 1, 1, 1), grp = tg)
bad("eqthr", score = ts, y = ty, grp = tg, target = 1.5)
bad("eqthr", score = ts, y = ty, grp = tg, target = c(0.1, 0.2, 0.3))
bad("eqthr", score = ts, y = ty)

# fairfr()
fs <- rep(4:1, 2)
fy <- c(1, 1, 0, 0, 1, 0, 0, 0)
fg <- rep(c("a", "b"), each = 4)
ok("fairfr", score = fs, y = fy, grp = fg, crit = "use")
ok("fairfr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1), grp = c("x", "y", "z", "x", "y", "z", "x", "y", "z", "x"),
   crit = "tpr", ratio = 2, grid = c(0, 0.25, 0.5))
ok("fairfr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1), grp = rep(c("u", "v"), each = 5))
ok("fairfr", score = fs, y = fy, grp = rep("a", 8))
bad("fairfr", score = fs, grp = fg)
bad("fairfr", score = fs, y = fy, grp = fg, ratio = 0)
bad("fairfr", score = fs, y = fy, grp = fg, grid = c(0, 2))
bad("fairfr", score = fs, y = c(1, 1, 1, 1, 1, 0, 0, 0), grp = fg)

# rskslm()
kx <- cbind(c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0), c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
ky <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, wpos = 3)
ok("rskslm", x = kx, y = ky, size = 2, cmax = 2, imax = 3, c0 = 0.01, exact = FALSE)
ok("rskslm", x = kx, y = ky, size = 1, cmax = 2, imax = 3, c0 = 0.01, exact = FALSE, loss = "01")
ok("rskslm", x = data.frame(a = kx[, 1], b = kx[, 2]), y = ky, size = 1, cmax = 3, imax = 2,
   fold = rep(1:3, 4))
ok("rskslm", x = cbind(kx, c(0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0), rep(1, 12)), y = ky, size = 2,
   cmax = 3, imax = 4, c0 = 0.001, maxenum = 100, fold = rep(1:2, 6))
bad("rskslm", x = kx, y = rep(1, 12))
bad("rskslm", x = kx, y = ky, size = -1)
bad("rskslm", x = kx, y = ky, cmax = 0)
bad("rskslm", x = kx, y = ky, wpos = 0)
bad("rskslm", x = kx, y = ky, fold = rep(c(1, 3), 6))
bad("rskslm", x = data.frame(a = letters[1:12]), y = ky)

# eqthr() at least cost under equal opportunity and equalised odds
hs <- c(rep(3:1, c(15, 9, 6)), rep(3:1, c(7, 14, 49)), rep(3:1, c(20, 20, 10)), rep(3:1, c(10, 15, 25)))
hy <- c(rep(1, 30), rep(0, 70), rep(1, 50), rep(0, 50))
hg <- rep(c("a", "b"), each = 100)
ok("eqthr", score = hs, y = hy, grp = hg, crit = "odds")
ok("eqthr", score = hs, y = hy, grp = hg, crit = "opp")
ok("eqthr", score = hs, y = hy, grp = hg, crit = "opp", ratio = 4)
ok("eqthr", score = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7, 0.5, 0.5, 0.1, 0.9, 0.6, 0.2),
   y = c(0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 1, 0), grp = rep(c("x", "y", "z"), 4), crit = "odds",
   ratio = 2)
ok("eqthr", score = ts, y = ty, grp = tg, crit = "use", target = 0.5)
bad("eqthr", score = hs, y = hy, grp = hg, crit = "odds", ratio = -1)
bad("eqthr", score = ts, y = c(1, 1, 1, 1, 1, 1, 0, 0), grp = tg, crit = "odds")

# fairfr() policies
pl <- c(0.2, 0.4, 0.6, 0.8)
pe <- function(n) c(rep(pl, n * pl), rep(pl, n - n * pl))
pz <- function(n) rep(c(1, 0), c(sum(n * pl), sum(n - n * pl)))
ok("fairfr", score = c(pe(c(40, 30, 20, 10)), pe(c(10, 20, 30, 40))),
   y = c(pz(c(40, 30, 20, 10)), pz(c(10, 20, 30, 40))), grp = rep(c("a", "b"), each = 100), ratio = 2,
   grid = c(0, 0.1))
ok("fairfr", score = hs, y = hy, grp = hg, crit = "tpr", grid = 0)

# tripod()
ok("tripod")
ok("tripod", ans = list("1" = "title", "10B" = "sec. 2.3", "16" = TRUE, "17" = "Table 4", "2" = "",
                        "3a" = FALSE), type = "DV")
ok("tripod", ans = c("12" = "p. 4"), type = "V")
bad("tripod", ans = c("23" = "x"))
bad("tripod", ans = c("1" = "a", "1" = "b"))
