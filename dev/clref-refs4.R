# Reference cases of refs4: tunnelling, the classical start, missing data
# and the tables of Groenen, Heiser and Meulman (1999), Tables 2, 4-6, and
# Rabinowitz (1976), Tables 2-4 and Figures 5, 7-13; in the format of
# dev/clref.R (ok() and bad() of its prelude), appended to its cases.

r4_d1 <- as.matrix(dist(c(0, 1, 3, 4, 7, 9)))
r4_dm <- as.matrix(dist(cbind(c(0, 1, 3, 4, 2), c(0, 2, 1, 3, 4))))
r4_dn <- r4_dm
r4_dn[1, 2] <- r4_dn[2, 1] <- NA
r4_c <- cbind(cos(1:5), sin(1:5)) * 2
r4_v <- cbind(c(-1.2, 0.3, 1.1, -0.4, 0.8, 1.5, -1.6, 0.1),
              c(0.5, -1.1, 0.9, 1.4, -0.2, -1.3, -0.7, 0.2))
r4_r <- round(100 - 25 * as.matrix(dist(rbind(r4_v, r4_c)))[1:8, 9:13])
# smxcmp(): tunnelling, several p, nstart per method, missing, classical
ok("smxcmp", D = r4_d1, ndim = 1, nstart = 3, methods = c("smacof", "tunnel"))
ok("smxcmp", D = r4_dm, p = c(1, 2), nstart = 2, smooth = 2, maxit = 50,
   methods = c("smooth", "smacof"))
ok("smxcmp", D = r4_dn, nstart = c(1, 3), smooth = 2, maxit = 50,
   methods = c("smooth", "smacof"))
ok("smxcmp", D = r4_dm, init = "classical", smooth = 2, maxit = 50)
bad("smxcmp", D = r4_dn, methods = "kyst")
bad("smxcmp", D = r4_dm, nstart = c(1, 2), methods = "smacof")
# smxsim(): the analysis of variance and the wide tables
ok("smxsim", n = c(5, 6), p = c(1, 2), err = c(0.15, 0.3), nstart = 2,
   smooth = 2, maxit = 50, methods = c("smooth", "smacof"))
ok("smxsim", n = 5, p = c(1, 2), err = 0.15, smooth = 2, maxit = 50,
   init = "classical")
# lossim(), losjnt()
ok("lossim", nind = 40, nobj = 5)
bad("lossim", nobj = 3, ndim = 3)
ok("losjnt", R = r4_r, C = r4_c, X = r4_v, vote = c(1, 2, 1, 3, 2, 2, 3, 1),
   grp = c(1, 1, 2, 2, 1, 2, 1, 2))
ok("losjnt", R = r4_r)
bad("losjnt", R = r4_r, vote = rep(1, 8))
