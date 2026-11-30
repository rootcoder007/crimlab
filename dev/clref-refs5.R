# Reference cases of refs5: the tunnelling method of Groenen and Heiser
# (1996), Psychometrika 61(3), 529-550 (Case 1, Table 1, Figures 1-6,
# Tables 2-3, eqs. 29-30); in the format of dev/clref.R (ok() and bad() of
# its prelude), appended to its cases.

r5_d4 <- matrix(1 / sqrt(6), 4, 4)
diag(r5_d4) <- 0
r5_x1 <- cbind(c(-3, -1, 1, 3), 0) / 6
r5_dg <- as.matrix(dist(as.matrix(expand.grid(1:3, 1:3))))
r5_xg <- cbind(c(0.3, 1, -0.4, 0.8, -1, 0.1, 0.5, -0.7, 0.2),
               c(-1, 0.2, 0.5, 1, -0.2, 0.9, -0.6, 0.4, 0.1))
r5_dm <- as.matrix(dist(cbind(c(0, 1, 3, 4, 2, 5), c(0, 2, 1, 3, 4, 1))))
r5_n <- matrix(c(0, 4, 0, 2, 6, 9, 1, 3, 0, 1, 0, 5, 2, 1, 7, 0), 4,
               byrow = TRUE)
# smxtnl(): Case 1, Minkowski p = 1.5, one dimension, no tunnelling step
ok("smxtnl", D = r5_d4, X = r5_x1, ntun = 3)
ok("smxtnl", D = r5_dm, p = 1.5, ntun = 2, tmax = 200)
ok("smxtnl", D = r5_dm, ndim = 1, ntun = 2, lambda = 0.5, omega = 2)
ok("smxtnl", D = r5_dm, ntun = 0)
bad("smxtnl", D = r5_dm, p = 3)
bad("smxtnl", D = r5_dm, X = r5_x1)
# smxtau(): Table 1, the majorizer and the update
ok("smxtau", D = r5_d4, X = r5_x1 + 0.1, Xs = r5_x1)
ok("smxtau", D = r5_d4, X = cbind(c(-.5, -.2, .2, .5), c(.1, 0, 0, -.1)),
   Xs = r5_x1, Y = cbind(c(-.4, -.1, .1, .4), c(.05, 0, .1, -.1)))
bad("smxtau", D = r5_d4, X = r5_x1, Xs = r5_x1, Y = r5_x1)
# smxtun(): Figure 3b design on the 3 x 3 grid
ok("smxtun", D = r5_dg, X = r5_xg, lambda = c(0.5, 1 / 3), omega = c(1, 2),
   tmax = 100)
bad("smxtun", D = r5_dg, X = r5_xg, lambda = 2, omega = 1)
# smxloc(), smxlsm(), smxgrv(): Figures 4-6, Tables 2-3, eqs. 29-30
ok("smxloc", D = r5_dm, nstart = 6, anchor = c(1, 2, 3))
ok("smxloc", D = r5_dm, p = 1, nstart = 4)
bad("smxloc", D = r5_dm, anchor = 9)
ok("smxlsm", n = c(5, 6), ndim = c(1, 2), err = c(0, 50), nstart = 4)
ok("smxlsm", n = 5, ndim = 2, p = 1, nstart = 3)
bad("smxlsm", n = 2)
ok("smxgrv", N = r5_n)
bad("smxgrv", N = matrix(-1, 2, 2))
