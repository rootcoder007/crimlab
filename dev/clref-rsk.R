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
