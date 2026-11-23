# The reference cases of coxreg(), cmprk(), rskval() and dynprb() for
# cli/test.tsv, in the form of dev/clref.R (ok(): a call and its result;
# bad(): a call and its refusal): to be read by dev/clref.R after its own
# cases, or pasted into it.

# Competing risks
crt <- c(1, 2, 2, 3, 4, 5, 5, 6, 7, 8)
crc <- c("A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B")
crg <- c("x", "y", "x", "y", "x", "y", "x", "y", "x", "y")
ok("cmprk", time = crt, cause = crc, cens = "cens")
ok("cmprk", time = crt, cause = crc, cens = "cens", grp = crg, level = 0.9)
ok("cmprk", time = crt, cause = c(1, 2, 0, 1, 1, 0, 2, 1, 0, 2))
ok("cmprk", time = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8),
   cause = c("p", "t", "p", "o", "w", "p", "t", "o", "p", "w", "o", "t"),
   grp = rep(c("a", "b", "c"), 4), cens = "o", w = c(1, 2, 1, 3, 1, 1, 2, 1, 1, 2, 1, 1))
ok("cmprk", time = c(0, 2, 2, 2, 4, 4), cause = c("d", "d", "e", "c", "d", "e"), cens = "c",
   grp = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
ok("cmprk", time = c(5, 3, 3, 1), cause = c("k", "k", "k", "z"), cens = "z")
bad("cmprk", time = c(1, 2), cause = c("o", "o"), cens = "o")
bad("cmprk", time = c(1, -2), cause = c("a", "b"))
bad("cmprk", time = c(1, 2), cause = c("a", NA))
bad("cmprk", time = c(1, 2), cause = c("a", "b", "c"))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), cens = c("a", "b"))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), w = c(1, 0))
bad("cmprk", time = c(1, 2), cause = c("a", "b"), level = 1)

# Validation of a risk score
sc <- c(0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9)
yy <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1)
gg <- rep(c("u", "v", "w"), 4)
ok("rskval", score = sc, y = yy)
ok("rskval", score = sc, y = yy, bins = 3)
ok("rskval", score = sc, y = yy, grp = gg, bins = 2, level = 0.9)
ok("rskval", score = sc, y = yy, score2 = rev(sc), cut = c(0.3, 0.5), cost = 3)
ok("rskval", score = sc, y = yy, cuts = c(0.25, 0.5, 0.75))
ok("rskval", score = c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3), y = c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1))
ok("rskval", score = plogis(-2 + c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3)),
   y = c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1))
ok("rskval", score = c(0.1, 0.2, 0.7, 0.3, 0.6), y = c(0, 0, 1, 0, 1))
ok("rskval", score = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8), y = c(0, 0, 0, 1, 1, 1),
   w = c(40, 25, 10, 5, 15, 30), grp = c("a", "a", "b", "b", "a", "b"))
ok("rskval", score = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8), y = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE),
   prob = FALSE)
tm8 <- c(2, 6, 3, 8, 1, 9, 4, 7, 5, 10, 3, 6)
ev8 <- c(1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5, cens = "drop", cut = 0.5)
bad("rskval", score = c(0.1, 0.2), y = c(1, 1))
bad("rskval", score = c(0.1, 0.2), y = c(1, 2))
bad("rskval", score = c(0.1, 0.2), y = c(1, 0), prob = TRUE, w = c(1, 1), score2 = 1)
bad("rskval", score = c(1.1, 0.2), y = c(1, 0), prob = TRUE)
bad("rskval", score = sc, y = yy, cuts = c(0.5, 0.2))
bad("rskval", score = sc, y = yy, bins = 1)
bad("rskval", score = sc, y = yy, cost = 0)
bad("rskval", score = sc, y = yy, time = tm8, event = ev8, at = 5)
bad("rskval", score = sc, time = tm8, event = ev8)
bad("rskval", score = sc, y = yy, cens = "km")

# Cox regression
cxt <- c(2, 3, 3, 5, 6, 7, 8, 8, 9, 12)
cxe <- c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1)
cxx <- data.frame(x = c(1, 0, 1, 1, 0, 0, 1, 0, 0, 1), a = c(30, 25, 41, 22, 35, 50, 28, 33, 45, 38))
ok("coxreg", time = cxt, event = cxe, x = cxx)
ok("coxreg", time = cxt, event = cxe, x = cxx, ties = "breslow", level = 0.9)
ok("coxreg", time = cxt, event = cxe, x = cxx, strata = rep(c("s", "t"), 5))
ok("coxreg", time = cxt, event = cxe, x = cxx, clus = c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5),
   w = c(1, 2, 1, 1, 3, 1, 2, 1, 1, 1))
ok("coxreg", time = cxt, event = cxe, x = cxx["a"], start = c(0, 1, 0, 2, 0, 1, 3, 0, 4, 2))
ok("coxreg", time = cxt, event = cxe, x = cxx, at = c(5, 8))
ok("coxreg", time = cxt, event = cxe, x = cxx, at = c(4, 10),
   newx = data.frame(x = c(1, 0), a = c(30, 40)))
ok("coxreg", time = cxt, event = c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1) == 1,
   x = data.frame(g = c("lo", "hi", "mid", "hi", "lo", "mid", "lo", "mid", "hi", "lo"),
                  b = c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE),
                  stringsAsFactors = FALSE))
ok("coxreg", time = cxt, event = cxe, x = cxx$a)
ok("coxreg", time = cxt, event = cxe, x = cxx, coef = c(x = -1, a = -0.2))
ok("coxreg", time = cxt, event = cxe, x = cxx, coef = c(a = -0.2, x = -1), at = c(3, 9),
   base = data.frame(time = c(2, 5, 9), haz = c(0.1, 0.5, 2)))
ok("coxreg", time = cxt, event = cxe, x = cxx, maxit = 2)
ok("coxreg", time = c(4, 4, 4, 2, 2, 7, 7, 7, 7, 1), event = c(1, 1, 0, 1, 1, 1, 1, 0, 1, 0),
   x = data.frame(u = c(0.5, -1, 2, 0, 1.5, -0.5, 1, 0, 0.25, 3)))
bad("coxreg", time = cxt, event = rep(0, 10), x = cxx)
bad("coxreg", time = cxt, event = cxe, x = data.frame(x = cxx$x, y = 2 * cxx$x))
bad("coxreg", time = cxt, event = cxe, x = data.frame(k = rep(1, 10)))
bad("coxreg", time = cxt, event = cxe, x = cxx, strata = rep(1:2, each = 5),
    clus = rep(1, 10))
bad("coxreg", time = cxt, event = cxe, x = cxx, start = cxt)
bad("coxreg", time = cxt, event = cxe, x = cxx, ties = "exact")
bad("coxreg", time = cxt, event = cxe, x = cxx, coef = c(-1, 2))
bad("coxreg", time = cxt, event = cxe, x = cxx, coef = c(x = -1, q = 2))
bad("coxreg", time = cxt, event = cxe, x = cxx, base = data.frame(time = 1, haz = 1))
bad("coxreg", time = cxt, event = cxe, x = cxx, coef = c(x = -1, a = -0.2),
    base = data.frame(time = c(1, 2), haz = c(1, 0.5)))
bad("coxreg", time = cxt, event = cxe, x = data.frame(x = c(NA, cxx$x[-1])))
bad("coxreg", time = cxt[-1], event = cxe, x = cxx)

# Dynamic random-effects probit
set.seed(5)
dpn <- 40
dpd <- do.call(rbind, lapply(seq_len(dpn), function(i) {
  ci <- rnorm(1, 0, 0.8)
  z <- round(rnorm(5), 3)
  y <- numeric(5)
  y[1] <- as.numeric(rnorm(1) < -0.3 + ci)
  for (t in 2:5) y[t] <- as.numeric(rnorm(1) < -0.8 + 0.7 * y[t - 1] + 0.4 * z[t] + ci)
  data.frame(id = paste0("p", i), wave = 2 * (1:5), y = y, z = z)
}))
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 8)
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "z", nq = 6, level = 0.9)
dpg <- dpd[-c(3, 17, 40), ]
dpg$y[c(5, 50)] <- NA
dpg$z[60] <- NA
ok("dynprb", d = dpg, id = "id", y = "y", time = "wave", x = "z", nq = 6)
ok("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 4, maxit = 1)
bad("dynprb", d = dpd, id = "id", y = "y", time = "z")
bad("dynprb", d = dpd, id = "id", y = "z", time = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", x = "q")
bad("dynprb", d = dpd[dpd$wave == 2, ], id = "id", y = "y", time = "wave")
bad("dynprb", d = rbind(dpd, dpd[1, ]), id = "id", y = "y", time = "wave")
bad("dynprb", d = dpd, id = "id", y = "y", time = "wave", nq = 1)
bad("dynprb", d = dpd, id = 1, y = "y", time = "wave")

# rskval: the other measure by bin and group (label choice)
ok("rskval", score = c(0.1, 0.2, 0.2, 0.4, 0.5, 0.5, 0.7, 0.8, 0.9, 0.9),
   y = c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1), grp = rep(c("a", "b"), 5), bins = 3,
   alt = c(2, 5, 1, 4, 3, 7, 2, 6, 4, 8), w = c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1))
ok("rskval", score = sc, y = yy, grp = gg, bins = 2, alt = seq_along(sc)^2)
ok("rskval", score = sc, time = tm8, event = ev8, at = 5, alt = tm8)
bad("rskval", score = sc, y = yy, alt = 1:3)
