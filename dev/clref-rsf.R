# Reference cases of the road-safety functions (wp3): pexcs(), ... ; in
# the format of dev/clref.R (ok() and bad() of its prelude), appended to
# its cases at integration.

# pexcs()
ok("pexcs", x = c(4, 21, 2, 3, 2, 3, 5, 1, 17, 2, 23, 14, 2, 1, 1, 7, 2, 3, 0, 2), n = c(22, 35, 23, 13, 15, 9, 34, 9, 37, 17, 38, 32, 6, 10, 17, 21, 13, 19, 11, 8), grp = c("s", "t", "t", "s", "s", "s", "t", "s", "s", "t", "s", "s", "s", "s", "t", "s", "t", "s", "t", "s"), lim = 0.6)
ok("pexcs", x = c(21, 5, 2, 2, 2), n = c(35, 34, 23, 17, 13), pstar = 0.3)
bad("pexcs", x = c(2, 3), n = c(1, 5))
bad("pexcs", x = c(2, 2, 2), n = c(4, 4, 4))
