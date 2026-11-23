# The reference cases of cnsamp(), ewacc(), glsmch(), adhpmi(), blfeat(),
# gmmubm() and dtamet() for cli/test.tsv, in the form of dev/clref.R (ok():
# a call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. bnet() and abcbf()
# have no cases (not reached through clab_jrun()); nor have glsmch(sim = ),
# gmmubm() from k-means and dtamet(method = "ml"), which R alone computes.

# Consignment inspection (Taroni, Bozza and Biedermann 2021, sec. 5.3.2.3)
ok("cnsamp", z = 0, n = 0, loss = c(1e5, 1e5))
ok("cnsamp", z = 0, n = 0, a = 3, b = 0.3, loss = c(1e5, 1e5))
ok("cnsamp", z = 18, n = 20, thr = 0.8, a = 2, b = 1, loss = c(3, 1))
ok("cnsamp", z = 9, n = 10, thr = 0.7, a = 1.5, b = 0.7, nc = 40)
ok("cnsamp", z = 95, n = 100, nc = 100)
ok("cnsamp", z = 0, n = 0, thr = 0.9, nc = 60, prob = 0.9)
bad("cnsamp", z = 3, n = 2)
bad("cnsamp", z = 1, n = 2, thr = 1)
bad("cnsamp", z = 1, n = 2, loss = 1)
bad("cnsamp", z = 1, n = 5, nc = 4)

# Eyewitness accuracy (Liu et al. 2021, sec. 21.7)
ok("ewacc", x = rep(c(TRUE, FALSE), 50), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = c(1, 0, 0, 1, 0), p1 = 0.6, p2 = 0.1, a1 = 0.7, level = 0.9)
ok("ewacc", x = c(1, 1, 1, 0), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = rep(0, 10), p1 = 0.6, p2 = 0.1, a1 = 0.7)
ok("ewacc", x = c(1, 0, 1, 1, 0, 0, 1, 0), p1 = c(0.5, 0.6, 0.7, 0.4, 0.55, 0.65, 0.45, 0.6),
   p2 = 0.1, a1 = c(0.6, 0.7, 0.8, 0.7, 0.6, 0.75, 0.65, 0.7))
ok("ewacc", x = c(1, NA, 0, 1), p1 = 0.6, p2 = 0.1, a1 = 0.7, narm = TRUE)
bad("ewacc", x = c(1, NA), p1 = 0.6, p2 = 0.1, a1 = 0.7)
bad("ewacc", x = 1, p1 = 0.9, p2 = 0.2, a1 = 0.7)
bad("ewacc", x = c(1, 0), p1 = 0.5, p2 = 0.2, a1 = 0.3)
bad("ewacc", x = 2, p1 = 0.6, p2 = 0.1, a1 = 0.7)

# Glass (Pan, Chen and Kafadar 2021, Table 18.1)
K181 <- rbind(c(30500, 2217, 4169, 206, 112, 2.994, 5.728, 2.54, 0.542, 1.086),
              c(30110, 2150, 4213, 194, 111, 3.034, 5.648, 2.81, 0.68, 1.056),
              c(30580, 2226, 4155, 208, 115, 2.954, 5.69, 2.58, 0.89, 1.13))
R181 <- c(30400, 2321, 4590, 240, 112, 2.4, 5.8, 3, 0.7, 1.3)
ok("glsmch", k = K181, r = R181)
ok("glsmch", k = K181, r = R181, log = TRUE, nsd = 3)
ok("glsmch", k = as.data.frame(K181[, 1:3]), r = R181[1:3])
Kg <- cbind(c(5.1, 4.8, 5.3, 5.0, 4.9, 5.2, 5.05, 4.95), c(2.0, 2.2, 1.9, 2.1, 2.05, 1.95, 2.15, 2.0),
            c(7.1, 6.9, 7.3, 7.0, 7.2, 6.8, 7.05, 7.15))
Rg <- cbind(c(5.4, 5.6, 5.3, 5.5, 5.45, 5.35), c(2.1, 2.0, 2.2, 2.05, 2.15, 1.95),
            c(7.0, 7.2, 6.9, 7.1, 7.05, 6.95))
ok("glsmch", k = Kg, r = Rg, mthd = "t", level = 0.998)
ok("glsmch", k = Kg, r = Rg, mthd = "t2")
bad("glsmch", k = Kg[1:2, ], r = Rg[1:2, ], mthd = "t2")
bad("glsmch", k = Kg, r = Rg[1, ], mthd = "t")
bad("glsmch", k = Kg[1, ], r = Rg)
bad("glsmch", k = -Kg, r = Rg, log = TRUE)

# Insect age (Pigoli, Hall and Aston 2021, sec. 19.3, 19.6)
ok("adhpmi", temp = rep(16, 240), ldt = 1, req = c(3600, 1800))
ok("adhpmi", temp = c(5, 10, 20), dt = 2, ldt = 4, req = c(40, 50, 32))
ok("adhpmi", temp = rep(30, 3), ldt = 1, udt = 25)
tg20 <- seq(0, 200, by = 10)
ok("adhpmi", temp = c(rep(12, 30), rep(18, 20)), method = "curve",
   curv = cbind(0.1 * tg20, 0.2 * tg20), tc = c(10, 20), tg = tg20, y = c(4, 4.2))
c20 <- ifelse(tg20 <= 100, 0.1 * tg20, pmax(8, 10 - 0.04 * (tg20 - 100)))
ok("adhpmi", temp = rep(15, 180), method = "curve", curv = cbind(c20, c20), tc = c(10, 20),
   tg = tg20, y = c(8.9, 9.1), post = TRUE)
ok("adhpmi", temp = rep(c(12, 18), each = 40), method = "curve",
   curv = cbind(pmin(tg20 / 10, 15), pmin(tg20 / 5, 15)), tc = c(10, 20), tg = tg20,
   y = c(8.4, 9.2, 9.6, 8.8), nmax = 60)
bad("adhpmi", temp = 1:3)
bad("adhpmi", temp = 1:3, ldt = 5, udt = 5)
bad("adhpmi", temp = c(5, 12), method = "curve", curv = cbind(0.1 * tg20, 0.2 * tg20),
    tc = c(10, 20), tg = tg20, y = 1)

# Bullets (VanderPlas et al. 2021, sec. 16.5.1)
s40 <- c(0.3, -1.2, 0.8, 2.1, -0.4, 0.9, -1.7, 0.2, 1.4, -0.6, 0.5, -0.9, 1.8, 0.1, -1.1, 0.7,
         -0.3, 1.2, -1.5, 0.4, 0.95, -0.25, 1.6, -0.8, 0.05, -1.35, 0.65, 1.1, -0.45, 0.85)
ok("blfeat", a = s40[1:24], b = c(NA, s40[4:27], NA), maxlag = 5)
ok("blfeat", a = s40, b = s40[c(8:30, 1:7)])
ok("blfeat", scr = matrix(1:16, 4, 4))
ok("blfeat", a = s40[1:20], b = s40[3:22], scr = diag(3) * 0.8 + 0.1, maxlag = 4)
bad("blfeat")
bad("blfeat", a = c(1, 1, 1, 1), b = 1:4)

# GMM-UBM (Morrison et al. 2021, sec. 20.4)
bg2 <- cbind(c(-0.6, 0.4, -1.1, 0.2, 0.9, -0.3, 2.4, 3.1, 2.7, 3.6, 2.2, 2.9),
             c(0.5, -0.2, 0.1, -0.8, 0.3, 0.7, 2.6, 2.1, 3.3, 2.8, 2.4, 3.0))
kn2 <- cbind(c(0.1, 0.6, -0.2, 0.4, 0.9), c(0.3, 0.0, 0.5, -0.1, 0.4))
q2 <- cbind(c(0.2, 0.5, -0.1, 1.2), c(0.1, 0.4, 0.2, 1.0))
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 2, init = rbind(c(0, 0), c(3, 3)), tau = 4)
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 1)
ok("gmmubm", bg = bg2, kn = kn2, q = q2, g = 2, init = rbind(c(0, 0), c(3, 3)), maxit = 2)
bad("gmmubm", bg = bg2, kn = kn2[, 1, drop = FALSE], q = q2)
bad("gmmubm", bg = bg2[c(1, 2, 1, 2), ], kn = kn2, q = q2, g = 3)

# Meta-analysis (Liu et al. 2021, sec. 21.4.2)
ok("dtamet", tp = c(46, 23, 73, 59, 67), fn = c(16, 9, 13, 12, 9), tn = c(79, 66, 82, 85, 79),
   fp = c(32, 11, 19, 20, 27), method = "np")
ok("dtamet", tp = c(10, 0, 5), fn = c(0, 6, 2), tn = c(20, 15, 9), fp = c(1, 0, 3), method = "np",
   level = 0.9)
bad("dtamet", tp = c(1, 0, 2), fn = c(1, 0, 2), tn = c(3, 3, 3), fp = c(1, 1, 1), method = "np")
bad("dtamet", tp = 1, fn = 1, tn = 1, fp = 1, method = "np")
