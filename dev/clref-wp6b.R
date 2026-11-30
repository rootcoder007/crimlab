# Reference cases of the wp6b functions (runtst, evfac, svyrat, ppssmp,
# gform, ebal); in the format of dev/clref.R (ok() and bad() of its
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
