# Reference cases of the wp1 functions (rndtst alt = "abs", frstat,
# detcrv, cjpost, pwr2s, pmeta, bbxbay, snpkin, cmcnt) for cli/test.tsv,
# in the form of dev/clref.R (ok(): a call and its result; bad(): a call
# and its refusal). Sourced by dev/clref.R after its own cases.

gk <- c(1.51844, 1.51848, 1.51844, 1.51850, 1.51840, 1.51848, 1.51846,
        1.51846, 1.51844, 1.51848)
gq <- c(1.51848, 1.51850, 1.51848, 1.51844, 1.51846)
ok("rndtst", y = c(gk, gq), tr = rep(0:1, c(10, 5)), alt = "abs", nperm = 5000)
bad("rndtst", y = c(1, 0, 1, 1, 0, 0, 1, 0), tr = rep(c(1, 0), 4), block = rep(1:4, each = 2),
    stat = "ratio", alt = "abs")

fs <- c(5, 6, 7, 8, 9)
fd <- c(1, 2, 3, 4, 6, 7)
ok("frstat", x = c(6, 4.5, 10, 0, 3), same = fs, diff = fd)
ok("frstat", x = 6, same = fs, diff = fd, dir = "low")
ok("frstat", x = c(0.5, 2, 8), same = c(1.2, 2.5, 3.1, 2.2, 1.9), diff = c(-1, 0.3, -0.4, 0.8, -1.5, 0.1),
   mthd = "gauss")
bad("frstat", x = 1, same = 1, diff = c(1, 2))
bad("frstat", x = 1, same = c(1, 1), diff = c(1, 2), mthd = "gauss")

ok("detcrv", same = c(2, 4, 5), diff = c(1, 3, 4))
ok("detcrv", same = c(1.2, 0.4, 2.2, 1.9, 0.8, 3.1, 1.2), diff = c(-0.5, 0.4, 1.1, -1.2, 0.3, 0.9))
ok("detcrv", same = c(5, 6), diff = c(1, 2))
ok("detcrv", same = c(1, 2), diff = c(5, 6))
bad("detcrv", same = c(1, Inf), diff = 1)

ok("cjpost", x = 3, n = 50, a = 2, b = 5, level = 0.9, thr = c(0.03, 0.1))
ok("cjpost", x = 9, n = 1, fam = "pois", a = 16, b = 4, thr = 4)
ok("cjpost", x = 0, n = 0)
ok("cjpost", x = 0, n = 2, fam = "pois")
bad("cjpost", x = 5, n = 3)
bad("cjpost", x = 1, n = 3, level = 1)

ok("pwr2s", delta = 4e-5 * sqrt(0.3), sd = 4e-5, n1 = 10, n2 = 5, alpha = c(0.05, 0.01, 0.001))
ok("pwr2s", delta = c(0.5, 1), sd = 2, n1 = 10, test = "t")
ok("pwr2s", delta = 1, sd = 2, n1 = 10, alt = "greater", test = "t")
ok("pwr2s", delta = -1, sd = 2, n1 = 8, n2 = 12, alt = "less", test = "t")
ok("pwr2s", delta = 1, sd = 2, power = 0.9, test = "t")
ok("pwr2s", delta = 1, sd = 2, power = 0.8, ratio = 2)
bad("pwr2s", delta = 1, sd = 1)
bad("pwr2s", delta = 0, sd = 1, power = 0.8)
bad("pwr2s", delta = 1, sd = 1, n1 = 1, n2 = 1, test = "t")

sg <- rbind(c(0, 1, 2, 1, 1), c(1, 1, 2, 0, NA), c(2, 1, 0, 1, 1), c(1, 0, 1, 1, 2))
ok("snpkin", g = sg)
ok("snpkin", g = sg, method = "king")
ok("snpkin", g = rbind(c(1, 1), c(1, 1)), method = "king")
bad("snpkin", g = rbind(c(0, 0), c(0, 0)))
bad("snpkin", g = rbind(c(0, 3), c(1, 1)))
bad("snpkin", g = matrix(1, 1, 3))

bx <- c(rep("a", 10), rep("b", 8), rep("c", 6), "a", "b", "c", "c")
bt <- c(rep(TRUE, 24), rep(FALSE, 4))
bc <- c(rep("id", 7), rep("inc", 3), rep("id", 2), rep("excl", 6), rep("id", 5), "inc", "excl", "excl",
        "excl", "id")
ok("bbxbay", truth = bt, call = bc, examiner = bx)
ok("bbxbay", truth = bt, call = bc, examiner = bx, level = 0.9, ngrid = 40)
bad("bbxbay", truth = bt, call = bc)
bad("bbxbay", truth = bt, call = bc, examiner = bx, ngrid = 5)

ca <- round(outer(sin(1:12), cos(0.7 * (1:12))) + outer(cos(1.3 * (1:12)), sin(0.4 * (1:12))), 3)
cb <- matrix(NA_real_, 12, 12)
cb[1:11, ] <- ca[2:12, ] + 0.01 * cos(1:132)
ok("cmcnt", a = ca, b = cb, cell = 4, ang = 0, maxs = 2)
ok("cmcnt", a = ca, b = cb, cell = 4, ang = c(-5, 0, 5), maxs = 1, tccf = 0.3, ttr = 1)
ok("cmcnt", a = ca, b = t(ca), cell = 6, ang = 90, maxs = 1)
bad("cmcnt", a = ca, b = ca[1:11, ], cell = 4)
bad("cmcnt", a = ca, b = ca, cell = 13)
bad("cmcnt", a = ca, b = ca, cell = 4, minv = 0)

py <- c(1.31112, 1.72983, 0.92546, 1.87643, 1.49344, 1.22774, 1.08798, 1.58875, 1.70316, 0.98262, 0.65719,
        1.49344)
pw <- c(47.6, 33.3, 55.6, 45.5, 47.6, 47.6, 52.6, 41.7, 38.5, 58.8, 66.7, 55.6)
pm <- data.frame(proc = rep(c("sim", "seq2", "seq5"), each = 4), weapon = rep(rep(c("yes", "no"), each = 2), 3),
                 feature = rep(c("yes", "no"), 6), stringsAsFactors = FALSE)
ok("pmeta", y = py, w = pw, mod = pm, ord = 2)
ok("pmeta", y = py, w = pw)
ok("pmeta", y = c(0.2, 0.5, 0.1, 0.4, 0.9), se = c(0.1, 0.2, 0.15, 0.1, 0.3))
ok("pmeta", y = c(0.2, 0.5, 0.1, 0.4, 0.9), se = c(0.1, 0.2, 0.15, 0.1, 0.3), method = "dl", level = 0.9,
   lab = c("a", "b", "c", "d", "e"))
ok("pmeta", y = c(0.2, 0.5, 0.1, 0.4, 0.9, 0.3), se = c(0.1, 0.2, 0.15, 0.1, 0.3, 0.2),
   mod = data.frame(g = c("a", "a", "b", "b", "c", "c"), x = c(1, 2, 3, 1, 2, 4)), method = "dl")
bad("pmeta", y = 1, se = 1)
bad("pmeta", y = c(1, 2))
bad("pmeta", y = c(1, 2), w = c(1, 1), method = "dl")
bad("pmeta", y = c(1, 2), se = c(1, 0))
bad("pmeta", y = c(1, 2, 3), w = c(1, 1, 1), mod = data.frame(a = c("x", "y", "z")))
bad("pmeta", y = c(1, 2, 3, 4), se = rep(1, 4), mod = data.frame(a = 1:4, b = 2 * (1:4)))
