# The reference cases of the forensic functions of 0.1.0 (lrfpp, hapmp,
# lrverb, lrdec, sslr, scrlr, lrperf, bbxerr, hwex, betaw, ncpost, ncntst,
# sclr, alfreq, dvisc) for cli/test.tsv, in the form of dev/clref.R (ok(): a
# call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. Draws need `seed`.

# lrfpp, hapmp, lrverb, lrdec
ok("lrfpp", m = 1e-9, f = c(0, 1e-4, 1e-3))
ok("lrfpp", m = c(0.01, 0.2), f = 0.02, fn = 0.1)
bad("lrfpp", m = 0, f = 0.1)
bad("lrfpp", m = 0.1, f = 1)
bad("lrfpp", m = c(0.1, 0.2), f = c(0.1, 0.2, 0.3))
ok("hapmp", x = 0, n = 2e5, theta = 1e-5, mthd = "cp")
ok("hapmp", x = c(0, 3, 9), n = c(100, 1000, 9))
ok("hapmp", x = c(3, 7), n = 1000, mthd = "count", theta = 0.001)
ok("hapmp", x = 3, n = 1000, mthd = "cp", level = 0.99)
bad("hapmp", x = 0, n = 10, mthd = "count")
bad("hapmp", x = 11, n = 10)
bad("hapmp", x = 1, n = 10, mthd = "x")
ok("lrverb", lr = c(1, 10, 10.0001, 100, 1e3, 1e4, 1e6, 1.1e6, 0.1, 1e-7, 0))
ok("lrverb", lr = c(1e6, 6000, 5999, 100, 6, 1 / 6, 0.16, 0.01, 1 / 6000,
                    1e-6, 0), scale = "nordgaard")
ok("lrverb", lr = c(0.5, 1, 1.0001, sqrt(10), 3.2, 31, 32, 101),
   scale = "jeffreys")
ok("lrverb", lr = c(NA, 5))
bad("lrverb", lr = -1)
ok("lrdec", lr = 0.9989 / 0.0011, prior = 0.5)
ok("lrdec", lr = c(0.25, 1 / 3, 1, 19, 24), prior = 0.5, alpha = 0.05,
   astar = 0.2)
ok("lrdec", lr = c(99.9, 100.1), prior = 0.1 / 1.1, rl = 10)
ok("lrdec", lr = c(0.5, 2), prior = c(0.5, 0.3), alpha = 0.3, astar = 0.35)
bad("lrdec", lr = 10, prior = 0)
bad("lrdec", lr = 10, prior = 0.5, alpha = 0.1, astar = 0.05)
bad("lrdec", lr = -1, prior = 0.5)

# sslr, scrlr, lrperf
ok("sslr", eu = 9.5, es = c(9.2, 8.8, 9.1), mu = 10, cb = 10, cu = 2, cs = 1)
ok("sslr", eu = c(1.1, 2.4), es = rbind(c(1, 2), c(1.4, 1.8), c(0.9, 2.3)),
   mu = c(0, 0), cb = matrix(c(4, 1, 1, 3), 2),
   cu = matrix(c(1, 0.3, 0.3, 0.5), 2))
bad("sslr", eu = 1, es = 1, mu = 1, cb = -1, cu = 1)
bad("sslr", eu = c(1, 2), es = 1, mu = c(0, 0), cb = diag(2), cu = diag(2))
s6 <- c(0.3, 1.2, 0.8, 2.1, 1.7, -0.4)
d8 <- c(-1.1, -0.2, -1.9, 0.4, 0.9, -0.7, -1.3, 0.1)
ok("scrlr", x = c(-1, 0.5, 2), same = s6, diff = d8)
ok("scrlr", x = c(-1, 0.7, 3), same = s6, diff = d8, mthd = "gauss",
   level = 0.9)
ok("scrlr", x = 0.5, same = c(-0.5, 0.5, 1.5), diff = c(-2.5, -1.5, -0.5),
   mthd = "gauss")
ok("scrlr", x = c(0, 1), same = s6, diff = d8, mthd = "kde")
ok("scrlr", x = c(0, 1), same = s6, diff = d8, mthd = "kde", bw = c(0.5, 0.7))
bad("scrlr", x = 0, same = c(1, 2), diff = c(-1, 0))
bad("scrlr", x = 0, same = 1, diff = c(-1, 0))
bad("scrlr", x = 0, same = c(1, 1), diff = c(0, 0), mthd = "gauss")
ok("lrperf", same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
ok("lrperf", same = c(5, 0.5, 30, 2, 0.9, 9, 1.2),
   diff = c(0.1, 2, 0.4, 0.05, 3, 0.7, 0.2, 1.1), p0 = 0.2, k = c(2, 10),
   level = 0.9)
bad("lrperf", same = 1, diff = 0)
bad("lrperf", same = 1, diff = 1, p0 = 1)

# bbxerr, hwex, betaw
ul <- rep(c("id", "inc", "excl", "id", "inc", "excl"),
          c(3663, 1856, 450, 6, 455, 3622))
ut <- rep(c(TRUE, FALSE), c(5969, 4083))
ok("bbxerr", truth = ut, call = ul)
ok("bbxerr", truth = ut, call = ul, inc = "include", level = 0.9)
ok("bbxerr", truth = as.numeric(ut), call = ul, inc = "error")
bt <- rep(c(TRUE, FALSE), 60)
bc <- rep(c("id", "excl", "id", "id", "inc", "excl", "excl", "id"), 15)
ok("bbxerr", truth = bt, call = bc, examiner = rep(sprintf("e%02d", 1:12),
                                                    each = 10),
   nboot = 200, seed = 4)
ok("bbxerr", truth = c(rep(TRUE, 20), rep(FALSE, 30)),
   call = c(rep("id", 18), "excl", "inc", rep("excl", 30)))
ok("bbxerr", truth = c(TRUE, NA, FALSE, TRUE), call = c("id", "id", "excl",
                                                        "excl"),
   narm = TRUE)
bad("bbxerr", truth = c(TRUE, NA, FALSE), call = c("id", "id", "excl"))
bad("bbxerr", truth = c(TRUE, TRUE), call = c("id", "id"))
bad("bbxerr", truth = c(TRUE, FALSE), call = c("id", "x"), nboot = 5)
g10 <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
                  a2 = c("a", rep("b", 8), "b"))
ok("hwex", geno = g10, seed = 1)
ok("hwex", geno = data.frame(locus = rep(c("M", "N"), c(6, 3)),
                             a1 = c("a", "a", "b", "b", "c", "a", 1, 1, 1),
                             a2 = c("a", "a", "b", "b", "c", "b", 1, 1, 1)),
   nsim = 500, seed = 3)
bad("hwex", geno = data.frame(locus = "A", a1 = c("a", NA), a2 = "a"),
    seed = 1)
ok("betaw", cnt = data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                             allele = c("a", "b", "a", "b"),
                             n = c(50, 50, 90, 10)))
ok("betaw", cnt = data.frame(
  pop = c("A", "A", "B", "B", "C", "C", "A", "A", "B", "B", "B"),
  locus = rep(c("L1", "L2"), c(6, 5)),
  allele = c(1, 2, 1, 2, 1, 2, 7, 8, 7, 8, 9),
  n = c(30, 10, 12, 28, 20, 20, 5, 15, 6, 6, 8)
))
ok("betaw", dose = rbind(c(0, 1, 2, 1, 0), c(0, 1, 2, 2, 0), c(2, 1, 0, 0, 1),
                         c(1, 1, 1, 0, 2)))
bad("betaw")
bad("betaw", dose = matrix(c(0, 3), 2))

# ncpost, ncntst, sclr, alfreq, dvisc
mx <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                 allele = c(14, 15, 16, 17, 16, 17, 18))
fq <- data.frame(locus = rep(c("D3", "vWA"), c(5, 4)),
                 allele = c(13, 14, 15, 16, 17, 15, 16, 17, 18),
                 freq = c(0.05, 0.1, 0.25, 0.25, 0.2, 0.1, 0.2, 0.3, 0.2))
rf <- data.frame(id = rep(c("V", "S"), each = 2), locus = c("D3", "vWA"),
                 a1 = c(14, 16, 15, 17), a2 = c(16, 16, 17, 18))
ok("ncpost", mix = mx, freq = fq)
ok("ncpost", mix = mx, freq = fq, ref = rf, known = "V", xmax = 3,
   prior = c(1, 2, 2, 1))
bad("ncpost", mix = data.frame(locus = "L", allele = c("a", "z")),
    freq = data.frame(locus = "L", allele = "a", freq = 0.1))
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 0,
   xd = 1)
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 1,
   xd = 2)
ok("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xp = 1,
   xd = 2, emax = 1, nsim = 2000, seed = 5)
bad("ncntst", mix = mx, freq = fq, ref = rf, poi = "S", known = "V", xd = 0)
ok("sclr", alle = data.frame(locus = "L", allele = "a"),
   freq = data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2)),
   ref = data.frame(id = "S", locus = "L", a1 = "a", a2 = "b"), hp = "S",
   nc = 1, d = 0.3, pc = 0.05)
ok("sclr", alle = mx[1:4, ], freq = fq, ref = rf, hp = c("V", "S"), nc = 2,
   hd = "V", d = 0.1, pc = 0.02, theta = 0.02)
ok("sclr", alle = mx[-7, ], freq = fq, ref = rf, hp = c("V", "S"), nc = 3,
   hd = "V", d = 0.2)
bad("sclr", alle = data.frame(locus = "K", allele = "a"), freq = fq, ref = rf,
    hp = "S", nc = 1)
ok("alfreq", prof = data.frame(locus = "L", a1 = "a", a2 = "b"),
   cnt = data.frame(locus = "L", allele = c("a", "b", "c"),
                    n = c(20, 40, 140)), nsim = 2000, seed = 7)
ok("alfreq", prof = data.frame(locus = c("L", "M"), a1 = c("a", "x"),
                               a2 = c("z", "x")),
   cnt = data.frame(locus = c("L", "L", "M", "M"),
                    allele = c("a", "b", "x", "y"), n = c(10, 90, 30, 70)),
   theta = 0.02, a = 1, q = 0.95, nsim = 1000, seed = 1)
bad("alfreq", prof = data.frame(locus = "L", a1 = "a", a2 = "b"),
    cnt = data.frame(locus = "M", allele = "a", n = 1), seed = 1)
fd <- data.frame(locus = rep(c("L", "M"), each = 3),
                 allele = c("a", "b", "c", "x", "y", "z"),
                 freq = c(0.1, 0.3, 0.6, 0.2, 0.3, 0.5))
rm2 <- data.frame(id = c("R1", "R1", "R2"), locus = c("L", "M", "L"),
                  a1 = c("a", "x", "b"), a2 = c("b", "y", "c"))
rf2 <- data.frame(id = rep(c("F1", "F2"), each = 2), locus = c("L", "M"),
                  a1 = c("a", "x", "c", "y"), a2 = c("c", "x", "c", "z"))
ok("dvisc", rem = rm2, refs = rf2, freq = fd,
   rel = c(F1 = "parent", F2 = "sibling"))
ok("dvisc", rem = rm2, refs = rf2, freq = fd, rel = "half")
bad("dvisc", rem = rm2, refs = rf2, freq = fd, rel = "aunt")
