# Reference cases of the police operations and traffic functions (wops):
# erlq(), ... ; in the format of dev/clref.R (ok() and bad() of its
# prelude), appended to its cases at integration.

# erlq()
ok("erlq", lam = c(20, 40, 80), mu = 15, c = c(3, 5, 8), t = 15 / 3600)
ok("erlq", lam = c(a = 5, b = 0, c = 9), mu = 1, c = c(7, 7, 12), t = 0.2)
ok("erlq", lam = 8, mu = 2, c = 4, t = 0.4, pat = 1 / 6)
ok("erlq", lam = 30, mu = 1, c = 20, t = 0.1, pat = 0.5)
ok("erlq", lam = 9500, mu = 1, c = 10000, t = 0.01)
bad("erlq", lam = 10, mu = 1, c = 10)
bad("erlq", lam = c(1, 12), mu = 1, c = 10)
bad("erlq", lam = -1, mu = 1, c = 2)
bad("erlq", lam = 1, mu = 1, c = 2.5)
bad("erlq", lam = 1:3, mu = 1, c = 1:2)
bad("erlq", lam = 1, mu = 1, c = 2, pat = 0)

# erlstf()
ok("erlstf", lam = c(20, 15, 40, 80, 0), mu = 15, tgt = 0.9, t = 15 / 3600)
ok("erlstf", lam = c(100, 400), mu = 1, tgt = 0.2, by = "pw")
ok("erlstf", lam = 80, mu = 15, tgt = 10 / 3600, by = "wq")
ok("erlstf", lam = 80, mu = 15, tgt = 0.05, by = "pab", pat = 1 / 60)
bad("erlstf", lam = 10, mu = 1, by = "x")
bad("erlstf", lam = 10, mu = 1, tgt = 1)
bad("erlstf", lam = 10, mu = 1, tgt = 0, by = "wq")
bad("erlstf", lam = 10, mu = 1, by = "pab")
bad("erlstf", lam = 10, mu = 1, tgt = 0.99, cmax = 11)

# srfac()
ok("srfac", len = c(8, 10, 12), off = c(1222.5, 1950.5, 2704))
ok("srfac", len = 8, off = 413.9, aww = 40, wage = 50, short = 2000, posts = 4)
bad("srfac", len = 8, off = 3000)
bad("srfac", len = 0, off = 10)
bad("srfac", len = 25, off = 10)
bad("srfac", len = c(8, 10, 12), off = c(1, 2))

# ptstaf()
ok("ptstaf", cfs = c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365, share = 0.25,
   srf = 1.8)
ok("ptstaf", cfs = c(7.52, 7.12), tpc = 1, plen = 1, days = 1, share = 0.6, srf = 1 / 0.75,
   on = c(10, 12))
ok("ptstaf", cfs = 36517, tpc = 31 / 60, bkup = 0.25)
bad("ptstaf", cfs = -1, tpc = 1)
bad("ptstaf", cfs = 1, tpc = 1, share = 0)
bad("ptstaf", cfs = 1:3, tpc = 1:2)

# shmin()
dd <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10, 11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
ok("shmin", dem = dd, len = 8)
ok("shmin", dem = dd, len = 8, start = c(6, 14, 22), srf = 1.7)
ok("shmin", dem = c(2, 0, 3, 1, 0, 2), len = 3, start = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE))
ok("shmin", dem = rep(0, 24))
ok("shmin", dem = c(1.2, 0, 0), len = 1)
bad("shmin", dem = c(1, -1))
bad("shmin", dem = 1:6, len = 7)
bad("shmin", dem = c(0, 1, 0, 0), len = 1, start = 0)
bad("shmin", dem = 1:4, len = 2, start = c(TRUE, FALSE))

