# The reference cases of gelbd(), mdpath(), cfair(), ldasrc(), fbloop(),
# rcours(), roemer(), fdrep() and ladder() for cli/test.tsv, in the form
# of dev/clref.R (ok(): a call and its result; bad(): a call and its
# refusal): to be read by dev/clref.R after its own cases, or pasted into
# it. Labels are given sorted (the command line sorts text byte by byte);
# no case uses nboot above 0 or an R function as cfair()'s score, which
# the command line does not take; fbloop() is left out (its draws differ
# from R's by design).

# gelbd: the worked example of the fairness map, three groups, factors,
# blocks, keep, weights and clusters
gy <- c(1, 0, 1, 1, 0, 1, 1, 1, 0, 1)
ga <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
gx <- data.frame(x1 = c(0, 0, 1, 1, 0, 1, 2, 2, 1, 2),
                 x2 = c(1, 0, 0, 1, 0, 0, 1, 1, 0, 1))
ok("gelbd", y = gy, grp = ga, x = gx)
ok("gelbd", y = gy, grp = ga, x = gx, level = 0.9, base = 2)
g3 <- c("a", "b", "c", "a", "b", "c", "a", "b", "c", "a", "b", "c")
y3 <- c(3.1, 2.2, 4.5, 3.3, 1.9, 5.2, 2.8, 2.5, 4.9, 3.6, 2.1, 4.4)
x3 <- data.frame(p = c(1, 0, 2, 2, 1, 3, 0, 1, 2, 1, 0, 3),
                 s = c("lo", "hi", "hi", "lo", "mid", "hi", "mid", "lo",
                       "hi", "mid", "lo", "mid"),
                 t = c(0.5, 1.2, -0.3, 0.8, 1.1, 0.2, -0.6, 0.4, 0.9, 1.5,
                       -0.2, 0.7))
k3 <- c(1, 2, 1, 3, 2, 2, 1, 3, 3, 1, 2, 2)
w3 <- c(1, 2, 1, 1.5, 1, 2, 0.5, 1, 1, 2, 1, 1)
ok("gelbd", y = y3, grp = g3, x = x3, keep = k3, w = w3,
   blocks = list(one = c("p", "t"), two = "s"), base = "b")
ok("gelbd", y = y3, grp = g3, x = x3[c("p", "t")],
   clus = rep(1:6, each = 2))
ok("gelbd", y = c(gy, NA), grp = c(ga, 1), x = rbind(gx, gx[1, ]),
   narm = TRUE)
bad("gelbd", y = gy, grp = rep(1, 10), x = gx)
bad("gelbd", y = gy, grp = ga, x = cbind(gx, x3 = gx$x1 * 2))
bad("gelbd", y = gy, grp = ga, x = gx, blocks = list(a = "x1"))
bad("gelbd", y = gy, grp = ga, x = gx, base = "z")
bad("gelbd", y = c(gy[-1], NA), grp = ga, x = gx)
bad("gelbd", y = gy, grp = ga, x = gx, w = -gy)

# mdpath: Berkeley 1973 (Barocas, Hardt and Narayanan 2023, Table 5.1),
# a covariate, the regression forms, an empty cell
app <- c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341)
rate <- c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100
sex <- rep(c("men", "women"), each = 6)
dep <- rep(LETTERS[1:6], 2)
ok("mdpath", y = app * rate, a = sex, m = dep, n = app)
ok("mdpath", y = app * rate, a = sex, m = dep, n = app, ref = "women",
   mval = c("A", "F"), level = 0.9)
ma <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1)
mm <- c(0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0)
mx <- c("p", "p", "q", "q", "p", "q", "q", "p", "p", "q", "q", "p", "q",
        "p", "p", "q")
my <- c(1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1)
ok("mdpath", y = my, a = ma, m = mm, x = mx)
mz <- c(1.2, 0.4, 2.2, 1.1, 2.9, 3.1, 1.7, 2.4, 0.3, 0.9, 2.6, 3.3, 1.4,
        2.8, 0.7, 1.9)
yz <- c(2.1, 0.9, 3.3, 2.0, 4.8, 4.1, 2.9, 3.9, 0.8, 1.6, 4.4, 5.0, 2.3,
        4.2, 1.2, 3.0)
cz <- c(0.1, -0.4, 0.8, 0.2, 0.5, 1.1, -0.3, 0.6, -0.9, 0.0, 0.7, 1.0, 0.3,
        0.4, -0.5, 0.2)
ok("mdpath", y = yz, a = ma, m = mz, x = cz, est = "reg", mval = c(0, 2))
ok("mdpath", y = yz, a = ma, m = mz, est = "re")
ok("mdpath", y = c(1, 0, 1, 1, 0, 1, 0, 1), a = c(0, 0, 0, 0, 1, 1, 1, 1),
   m = c("u", "u", "v", "v", "u", "u", "u", "u"))
bad("mdpath", y = my, a = rep(1, 16), m = mm)
bad("mdpath", y = my, a = ma, m = mm, est = "ipw")
bad("mdpath", y = my, a = ma, m = mm, mval = "w")
bad("mdpath", y = my, a = ma, m = mm, n = rep(0, 16))
bad("mdpath", y = c(my[-1], NA), a = ma, m = mm)

# cfair: the worked example, paths, three groups
cd <- data.frame(g = c(0, 0, 0, 1, 1, 1), x = c(0.5, 1, 1.5, 2.5, 3, 3.5))
ok("cfair", data = cd, dag = list(x = "g"), a = "g",
   f = c("(const)" = -2, x = 1), link = "logit")
ch <- data.frame(
  g = c("p", "q", "p", "q", "p", "q", "p", "q", "p", "q"),
  z = c(0.3, -1.1, 0.8, 0.1, -0.4, 1.2, 0.6, -0.2, 1.4, 0.9),
  v1 = c(1.4, 1.2, 2.1, 2.3, 0.6, 3.1, 1.9, 1.8, 2.5, 2.9),
  v2 = c(1.9, 3.8, 2.4, 4.6, 0.9, 6.2, 2.2, 3.9, 3.1, 5.4)
)
dg <- list(v1 = c("g", "z"), v2 = c("v1", "g"))
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1, v1 = 0.5))
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1), paths = "v2",
   tol = 1)
ok("cfair", data = ch, dag = dg, a = "g", f = c(v2 = 1), paths = "v1",
   to = "p")
bad("cfair", data = cd, dag = list(g = "x", x = "g"), a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "h"), a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "g"), a = "g", f = c(w = 1))
bad("cfair", data = data.frame(g = cd$g, x = cd$g), dag = list(x = "g"),
    a = "g", f = c(x = 1))
bad("cfair", data = cd, dag = list(x = "g"), a = "g", f = c(x = 1),
    paths = "q")

# ldasrc: the worked example, Brier, cost, ratios
ly <- c(1, 1, 0, 0, 1, 0, 1, 0)
lg <- rep(c("a", "b"), each = 4)
lp <- data.frame(m1 = c(1, 1, 1, 0, 1, 1, 1, 0),
                 m2 = c(1, 1, 0, 0, 1, 1, 0, 0),
                 m3 = c(1, 0, 0, 0, 1, 1, 1, 1))
ok("ldasrc", pred = lp, y = ly, grp = lg, eps = 0, loss = "err")
pp <- data.frame(s1 = c(0.8, 0.7, 0.4, 0.2, 0.9, 0.6, 0.55, 0.3),
                 s2 = c(0.6, 0.65, 0.5, 0.3, 0.7, 0.45, 0.6, 0.35))
ok("ldasrc", pred = pp, y = ly, grp = lg, eps = 0.05, disp = "dp")
ok("ldasrc", pred = pp, y = ly, grp = lg, loss = "cost",
   cost = c(fn = 3, fp = 1), disp = "di", cut = 0.5, eps = 1)
ok("ldasrc", pred = lp, y = c(1, 1, 0, 0, 1, 1, 1, 1), grp = lg,
   loss = "err")
bad("ldasrc", pred = lp, y = ly + 1, grp = lg)
bad("ldasrc", pred = lp, y = ly, grp = rep("a", 8))
bad("ldasrc", pred = lp, y = ly, grp = lg, cost = 1)

# rcours: the worked example, steps, bounds, groups
ok("rcours", x = c(prior = 4, prog = 0), w = c(prior = 0.3, prog = -0.8),
   b = -1, act = "prog")
ok("rcours", x = c(prior = 4, prog = 0), w = c(prior = 0.3, prog = -0.8),
   b = -1, act = "prog", step = c(0, 1))
rx <- data.frame(f1 = c(5, 1, 9, 2), f2 = c(1, 0, 3, 2), f3 = c(0, 2, 1, 4))
ok("rcours", x = rx, w = c(1, -2, 0.5), t = 0.5, hi = c(Inf, 2, Inf),
   cost = c(2, 1, 1), lo = c(0, -Inf, -10), grp = c("u", "v", "u", "v"))
ok("rcours", x = rx, w = c(1, -2, 0.5), b = 1, step = c(1, 0, 0.5),
   lo = c(0, -1, -1), hi = c(9, 5, 5))
bad("rcours", x = rx, w = c(1, 2))
bad("rcours", x = rx, w = c(1, -2, 0.5), act = "z")
bad("rcours", x = rx, w = c(1, -2, 0.5), lo = c(1, 1, 1), hi = c(0, 2, 2))

# roemer: the worked example, effort, weights
ry <- c(10, 12, 15, 20, 5, 8, 9, 14)
rt <- rep(c("t1", "t2"), each = 4)
ok("roemer", y = ry, type = rt, probs = c(0.25, 0.5, 0.75, 1))
ok("roemer", y = ry, type = rt)
ok("roemer", y = ry, type = rt, effort = c(2, 1, 3, 3, 1, 1, 2, 4),
   probs = c(0.25, 0.5, 1))
ok("roemer", y = ry, type = rt, w = c(1, 1, 1, 3, 2, 1, 1, 1),
   probs = c(0.3, 0.5, 0.7))
bad("roemer", y = ry, type = rep("t", 8))
bad("roemer", y = ry, type = rt, probs = 0)

# fdrep: the worked example, partial, three groups, a data frame
fx <- c(1, 2, 3, 4, 3, 4, 5, 6)
fg <- rep(c("a", "b"), each = 4)
ok("fdrep", x = fx, grp = fg)
ok("fdrep", x = fx, grp = fg, lambda = 0.5)
ok("fdrep", x = c(3, 7, 7, 1, 4, 9, 2, 2, 8, 5, 6), grp = c("p", "q", "r",
   "p", "q", "r", "p", "q", "r", "p", "q"))
ok("fdrep", x = data.frame(u = fx, v = rev(fx), s = letters[1:8]), grp = fg)
bad("fdrep", x = fx, grp = fg, lambda = 2)

# ladder
ok("ladder", loss = c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
ok("ladder", loss = c(0.5, 0.48, 0.47, 0.44, 0.445, 0.3), eta = 0.02)
bad("ladder", loss = 0.1, eta = 0)
