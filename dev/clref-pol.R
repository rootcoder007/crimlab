# Reference cases of polval(), blproj(), cateq(), catcal(), ratetc(),
# poltr(), cstcrv(), cfrst(), ctrhon() and mcnnm() for cli/test.tsv, in
# the format of dev/clref.R: paste after its last case (the helpers ok()
# and bad() are defined there). The data are written out or built from
# formulas, no generator; the draws of the cases with nboot, nrep, a
# random split or folds are R's after set.seed(seed), which the C++ entry
# reproduces.

pqn <- 40
pqi <- seq_len(pqn)
pqx <- cbind(sin(pqi), cos(pqi / 3), (pqi %% 5) / 4)
pqd <- as.numeric((pqi * 7) %% 3 == 0)
pqm1 <- 1 + pqx[, 1] / 2
pqm0 <- pqx[, 2] / 3
pqps <- 0.3 + 0.4 * (pqi %% 2)
pqy <- ifelse(pqd == 1, pqm1, pqm0) + sin(pqi * 1.7) / 2
pqg <- cbind(pqm0 + (1 - pqd) * (pqy - pqm0) / (1 - pqps),
             pqm1 + pqd * (pqy - pqm1) / pqps)
pqt <- pqx[, 1] / 2 + cos(pqi) / 5
pqf <- rep(1:2, length.out = pqn)

# polval
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0)
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0, pol2 = 0.5, cost = 0.1,
   level = 0.9)
ok("polval", y = pqy, d = pqd, pol = pqx[, 1] > 0, pol2 = pqx[, 2] > 0,
   m1 = pqm1, m0 = pqm0, ps = pqps)
ok("polval", score = pqg, pol = (pqi %% 3) / 2, pol2 = 1, cost = pqi / 100)
ok("polval", score = cbind(pqg, pqg[, 2] + 0.2), pol = 1 + pqi %% 3,
   pol2 = 1, cost = c(0, 0.1, 0.3))
bad("polval", y = pqy, d = pqd + 1, pol = 1)
bad("polval", y = pqy[1:4], d = c(1, 1, 0, 0), pol = c(1, 1, 1, 0))
bad("polval", score = pqg, pol = 2)
bad("polval", y = pqy, d = pqd, pol = 1, m1 = pqm1)
bad("polval", score = pqg[, 1], pol = 1)
bad("polval", y = pqy, d = pqd, pol = 1, level = 1)

# blproj
ok("blproj", x = pqx, score = pqg)
ok("blproj", x = pqx[, 1:2], y = pqy, d = pqd, m1 = pqm1, m0 = pqm0,
   ps = pqps, level = 0.9)
ok("blproj", score = pqg[, 2] - pqg[, 1])
bad("blproj", x = cbind(pqx, 2 * pqx[, 1]), score = pqg)
bad("blproj", x = pqx[1:5, ], score = pqg)
bad("blproj", score = pqg[1:2, ], x = pqx[1:2, ])

# cateq
ok("cateq", tau = pqt, fold = pqf, score = pqg, q = 4, nrep = 0)
ok("cateq", tau = pqt, y = pqy, d = pqd, m1 = pqm1, m0 = pqm0, ps = pqps,
   q = 3, nrep = 500, seed = 7, level = 0.9)
ok("cateq", tau = pqt, fold = c("a", "b")[pqf], score = pqg[, 2] - pqg[, 1],
   q = 2, nrep = 0)
bad("cateq", tau = rep(1, pqn), score = pqg, q = 5)
bad("cateq", tau = pqt, score = pqg, q = 1)
bad("cateq", tau = pqt, score = pqg, fold = 1:3)

# catcal
ok("catcal", y = pqy, d = pqd, tau = pqt, m = (pqm1 + pqm0) / 2, ps = pqps)
ok("catcal", y = pqy, d = pqd, tau = pqt, ps = pqps, m1 = pqm1, m0 = pqm0,
   level = 0.8)
ok("catcal", tau = pqt, score = pqg)
bad("catcal", y = pqy, d = pqd, tau = pqt)
bad("catcal", y = pqy, d = pqd, tau = pqt, ps = pqps)
bad("catcal", tau = rep(2, pqn), score = pqg)

# ratetc
ok("ratetc", pri = c(6, 5, 4, 3, 2, 1), score = c(4, 3, -1, 2, -2, 0),
   nboot = 0)
ok("ratetc", pri = pqt, score = pqg, q = c(0.25, 0.5, 1), nboot = 50,
   seed = 3)
ok("ratetc", pri = round(pqt, 1), y = pqy, d = pqd, m1 = pqm1, m0 = pqm0,
   ps = pqps, nboot = 0, level = 0.9)
bad("ratetc", pri = 1:3, score = c(1, 2, 3))
bad("ratetc", pri = pqt, score = pqg, q = 1.5)

# poltr
ok("poltr", x = 1:8, score = cbind(0, c(-1, -2, -1, 3, 2, -1, 4, 1)),
   depth = 1)
ok("poltr", x = pqx, score = pqg, depth = 2, minnode = 3)
ok("poltr", x = pqx, score = pqg, depth = 2, bins = 8, cost = 0.2)
ok("poltr", x = pqx[, 1:2], score = cbind(pqg, pqg[, 2] - 0.3), depth = 1,
   cost = c(0, 0, -0.1))
bad("poltr", x = pqx, score = pqg, depth = 3)
bad("poltr", x = pqx[1:3, ], score = pqg)

# cstcrv
ok("cstcrv", pri = pqt, score = pqg, cost = 1 + (pqi %% 4), nboot = 0)
ok("cstcrv", pri = pqt, score = pqg, q = c(0.2, 0.6, 1), nboot = 40,
   seed = 11, level = 0.8)
bad("cstcrv", pri = pqt, score = pqg, cost = -1)
bad("cstcrv", pri = pqt, score = pqg, cost = 0)

# cfrst
pqcx <- cbind(sin(pqi * 0.37), cos(pqi * 0.71), ((pqi * 13) %% 17) / 17)
pqcx <- rbind(pqcx, pqcx * 0.9 + 0.05, pqcx * 1.1 - 0.05)
pqcn <- nrow(pqcx)
pqcd <- as.numeric(((seq_len(pqcn) * 5) %% 7) < 3)
pqcy <- pqcx[, 1] + pqcd * (1 + pqcx[, 2]) + sin(seq_len(pqcn) * 2.3) / 3
pqcf <- rep(1:3, length.out = pqcn)
ok("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, ntree = 20,
   minnode = 3, m = pqcx[, 1], ps = 3 / 7)
ok("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, ntree = 10,
   minnode = 3, seed = 4, newx = pqcx[1:3, ])
ok("cfrst", x = pqcx, fold = pqcf, score = cbind(0, 1 + pqcx[, 2]),
   ntree = 10, minnode = 3, hon = FALSE)
ok("cfrst", x = pqcx, fold = pqcf, score = 1 + pqcx[, 2], ntree = 10,
   minnode = 3, frac = 0.3)
bad("cfrst", y = pqcy, d = pqcd + 1, x = pqcx, fold = pqcf)
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, m = 0)
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = rep(1, pqcn))
bad("cfrst", y = pqcy, d = pqcd, x = pqcx, fold = pqcf, frac = 0.6)
bad("cfrst", x = pqcx, fold = pqcf, score = pqcy, ps = 0.5)

# ctrhon
pqs <- (pqi %% 2) == 0
ok("ctrhon", x = pqx, score = pqg, split = pqs, depth = 2, minnode = 3)
ok("ctrhon", x = pqx, y = pqy, d = pqd, m1 = 0, m0 = 0, ps = pqps,
   split = pqs, depth = 1, minnode = 4, level = 0.9)
ok("ctrhon", x = pqx, score = pqg[, 2] - pqg[, 1], frac = 0.6, seed = 5,
   depth = 3, minnode = 2)
bad("ctrhon", x = pqx, score = pqg, split = rep(TRUE, pqn))
bad("ctrhon", x = pqx, score = pqg, minnode = 1)
bad("ctrhon", x = pqx, score = pqg, split = pqs[-1])

# mcnnm
pqp <- expand.grid(unit = 1:8, time = 1:6)
pqp$trt <- as.numeric(pqp$unit <= 2 & pqp$time >= 5)
pqp$y <- sin(pqp$unit) * cos(pqp$time) + pqp$unit / 4 + pqp$time / 10 +
  pqp$trt
ok("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
   lam = 0.05, tol = 1e-12, maxit = 50000)
ok("mcnnm", y = pqp$y, unit = letters[pqp$unit],
   time = pqp$time, trt = pqp$trt == 1, nlam = 4, nfold = 2, seed = 9,
   tol = 1e-10, maxit = 50000)
ok("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
   lam = 0.01, maxit = 2)
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = 0)
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time,
    trt = as.numeric(pqp$unit == 1))
bad("mcnnm", y = c(pqp$y, 1), unit = c(pqp$unit, 1), time = c(pqp$time, 1),
    trt = c(pqp$trt, 0))
bad("mcnnm", y = pqp$y, unit = pqp$unit, time = pqp$time, trt = pqp$trt,
    lam = 0)
