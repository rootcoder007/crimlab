# The reference cases of flgcmp(), lckbox(), jdgbal(), cntrct(), rerank(),
# jdgdm() and prxaud() for cli/test.tsv, in the form of dev/clref.R (ok():
# a call and its result; bad(): a call and its refusal): to be read by
# dev/clref.R after its own cases, or pasted into it. Every case that
# draws gives its seed (outside R a seed is needed).

# flgcmp: the hand example, weights, unknown outcomes, three systems
fa <- c(10, 9, 8, 1, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
fb <- c(1, 9, 8, 10, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
fy <- c(1, 1, 0, 1, 0, 0, 0, 0, 0, 0)
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.3)
ok("flgcmp", a = fa, b = fb, y = c(1, 1, NA, 1, 0, 0, NA, 0, 0, 0),
   top = c(0.2, 0.5, 1), w = c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1))
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.5,
   obs = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE))
m1 <- c(1, 1, 0, 0, 0, 1, 0, 0, 0, 0)
m2 <- c(1, 0, 1, 0, 0, 1, 0, 0, 0, 0)
m3 <- c(1, 1, 0, 1, 0, 0, 0, 0, 0, 0)
ok("flgcmp", a = m1, b = m2, y = rep(0, 10), top = 0.3, more = m3,
   grp = rep(c("u", "v"), 5))
ok("flgcmp", a = fa, b = fb, y = fy, top = 0.3, more = cbind(rev(fa), fa),
   strata = rep(c("s", "t"), each = 5), nperm = 19, seed = 4)
ok("flgcmp", a = c(NA, fa[-1]), b = fb, y = fy, top = 0.5, narm = TRUE)
bad("flgcmp", a = c(NA, fa[-1]), b = fb, y = fy)
bad("flgcmp", a = fa, b = fb, y = fy, top = 0)
bad("flgcmp", a = fa, b = fb, y = c(1, 1, NA, 1, 0, 0, NA, 0, 0, 0),
    obs = rep(TRUE, 10))

# lckbox
lj <- rep(paste0("j", 1:10), each = 4)
ok("lckbox", clus = lj, hold = c(clus = 0.2, case = 0), seed = 3)
ok("lckbox", clus = lj, time = rep(1:4, 10), after = 3, seed = 3)
ok("lckbox", n = 11, hold = c(case = 0), parts = c(a = 1, b = 1), seed = 0)
ok("lckbox", clus = c(NA, "a", "a", "b"), hold = c(clus = 0.5, case = 0),
   seed = 2)
bad("lckbox")
bad("lckbox", time = 1:5)
bad("lckbox", n = 5, parts = c(lock = 1))

# jdgbal
ok("jdgbal", idx = c(1, 2, 3, 4), len = c("a", "a", "b", "b"), seed = 1)
ok("jdgbal", idx = c(1, 1, 2, 2), len = c(1, 1, 2, 2), seed = 1)
bx <- c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, 2.2, -0.9, 0.6, -0.3, 1.1, 0.05)
ok("jdgbal", idx = bx, len = rep(c("L1", "L2", "L3"), 4),
   strata = rep(c("c1", "c2"), each = 6), nperm = 50, seed = 8)
ok("jdgbal", idx = bx, len = rep(c("L1", "L2", "L3"), 4), nperm = 30,
   seed = 2)
ok("jdgbal", idx = bx, dm = rep(c("d1", "d2", "d3", "d4"), 3),
   rel = c(1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0), q = 2, nperm = 1000,
   seed = 1)
bad("jdgbal", idx = 1:4)
bad("jdgbal", idx = c(1, NA, 3, 4), len = c(1, 1, 2, 2), seed = 1)

# cntrct: the hand example, a followed group, groups formed, intervals
cy <- c(1, 1, 0, 1, 0, 0, 0, 0, NA, NA, 1, 1, 0, 0, 0, 0, NA, NA, NA, NA)
crel <- c(rep(TRUE, 8), FALSE, FALSE, rep(TRUE, 6), rep(FALSE, 4))
cpri <- c(0.9, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.95, 0.7,
          0.9, 0.2, 0.3, 0.4, 0.5, 0.6, 0.1, 0.2, 0.3, 0.4)
clen <- rep(c("a", "b"), each = 10)
cgr <- rep("x", 20)
cgr[c(1, 3, 9, 17, 18)] <- "y"
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen)
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen, grp = cgr, bins = 2)
ok("cntrct", y = cy, rel = crel, pri = cpri, len = clen, ref = "b")
cdm <- rep(paste0("d", 1:5), 4)
ok("cntrct", y = cy, rel = crel, pri = cpri, dm = cdm, q = 2, bins = 3,
   w = rep(c(1, 2), 10))
ok("cntrct", y = cy, rel = crel, pri = cpri, dm = cdm, q = 2, nboot = 20,
   seed = 5, level = 0.9)
bad("cntrct", y = cy, rel = crel, pri = cpri)
bad("cntrct", y = cy, rel = crel, pri = cpri, len = clen, nboot = 5,
    seed = 1)
bad("cntrct", y = cy, rel = crel, pri = cpri, len = clen, ref = "z")

# rerank: the hand example, sellab's bound, budgets, outcomes, by
ry <- c(1, 0, 0, 0, 0, 1, 0, NA, NA, NA)
rrel <- c(rep(TRUE, 7), FALSE, FALSE, FALSE)
rrisk <- c(0.1, 0.11, 0.12, 0.13, 0.14, 0.8, 0.9, 0.3, 0.5, 0.95)
ok("rerank", y = ry, rel = rrel, risk = rrisk, alpha = c(1, 2, Inf))
ok("rerank", y = ry, rel = rrel, risk = rrisk, rule = rrisk < 0.6,
   alpha = Inf)
by <- c(0, 1, NA, NA, NA, 0, NA, NA, NA, NA)
brel <- c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
bimp <- c(0.1, 0.1, 0.2, 0.3, 0.4, 0.6, 0.6, 0.7, 0.8, 0.9)
ok("rerank", y = by, rel = brel, risk = (1:10) / 10, imp = bimp,
   rule = c(rep(TRUE, 7), rep(FALSE, 3)), alpha = c(1, 3), bins = 2,
   rmax = c(0.6, 0.2))
ok("rerank", y = by, rel = brel, risk = (1:10) / 10, imp = bimp,
   alpha = 3, bins = 2, len = c("a", "a", "b", "b", "b", "a", "b", "a",
                                "b", "b"))
ok("rerank", y = data.frame(fta = ry, arr = c(0, 0, 1, 0, 0, 0, 1, NA, NA,
                                            NA)),
   rel = rrel, risk = rrisk, imp = cbind(rrisk, rrisk / 2), alpha = c(1, 2),
   by = rep(c("j1", "j2"), 5))
ok("rerank", y = ry, rel = rrel, risk = rrisk, alpha = c(1, Inf),
   dm = rep(c("d1", "d2", "d3"), length.out = 10), nboot = 15, seed = 7)
bad("rerank", y = ry, rel = rrel, risk = rrisk, alpha = 0.5)
bad("rerank", y = ry, rel = rrel, risk = rrisk, rmax = 0.5)
bad("rerank", y = ry, rel = rrel, risk = rrisk, imp = rrisk * 2)

# jdgdm: the hand example
dy <- c(1, 0, 0, NA, NA, NA)
drel <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
drisk <- c(0.6, 0.1, 0.2, 0.3, 0.4, 0.5)
djh <- c(0.8, 0.3, 0.6, 0.5, 0.4, 0.7)
ok("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, cells = 2,
   bins = 1, nq = 2)
ok("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, cells = 3,
   alpha = 2, bins = 2, w = c(1, 2, 1, 1, 2, 1))
bad("jdgdm", y = dy, rel = drel, risk = drisk, jhat = djh, alpha = 0.5)

# prxaud (logit; forest only through the same kernel and seed)
pi40 <- 1:40
px <- data.frame(p = round(sin(pi40), 3), q = round(cos(1.7 * pi40), 3))
pa <- rep(c(0, 1), 20)
py <- as.numeric(sin(3 * pi40) + 0.5 * px$p + 0.3 * pa > 0)
ok("prxaud", x = px, y = py, grp = pa, lrn = "logit", nfold = 4, seed = 3)
ok("prxaud", x = px, y = py, grp = pa, lrn = "logit", nfold = 4, seed = 3,
   nperm = 9, strata = rep(c("s", "t"), 20))
ok("prxaud", x = px, y = py, grp = pa, ntree = 20, nfold = 2,
   drop = list(c("p", "q")))
ok("prxaud", x = px, y = py, grp = pa, ntree = 10, nfold = 3, seed = 2,
   cut = 0.5)
bad("prxaud", x = px, y = py, grp = rep(1, 40))
bad("prxaud", x = cbind(px, d = 2 * px$q), y = py, grp = pa, lrn = "logit")
