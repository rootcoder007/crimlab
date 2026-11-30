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
