# The reference cases of svyrep(), svyreg(), svystd() and panatt() for
# cli/test.tsv, in the form of dev/clref.R (ok(): a call and its result;
# bad(): a call and its refusal): to be read by dev/clref.R after its own
# cases, or pasted into it.

# Replicate weights
y8 <- c(1, 0, 1, 1, 0, 1, 0, 0)
w8 <- c(10, 12, 8, 15, 11, 9, 14, 13)
gr8 <- rep(c("a", "b"), each = 4)
x8 <- c(2, 3, 1, 4, 2, 5, 3, 2)
z8 <- c(3.1, 4.7, 1.2, 8.8, 5.5, 2.4, 9.1, 6.3)
R8 <- cbind(c(12, 0, 9, 20, 13, 0, 15, 14), c(0, 14, 10, 16, 0, 11, 17, 15),
            c(11, 13, 0, 0, 12, 10, 16, 0), c(13, 12, 9, 17, 12, 10, 0, 16))
R8z <- R8
R8z[1:4, 2] <- 0
ok("svyrep", y = y8, w = w8, rep = R8)
ok("svyrep", y = y8, w = w8, rep = R8, stat = "total", type = "jk1")
ok("svyrep", y = y8, w = w8, rep = R8, mean = 12)
ok("svyrep", y = y8, w = w8, rep = R8, type = "fay", fay = 0.5, by = gr8, ctr = "mean")
ok("svyrep", y = y8, w = w8, rep = R8, stat = "prop", by = gr8, ci = "logit", ref = "b", df = 7,
   level = 0.9)
ok("svyrep", y = y8, w = w8, rep = R8, stat = "ratio", den = x8, type = "brr")
ok("svyrep", y = z8, w = w8, rep = R8, stat = "quantile", q = 0.25)
ok("svyrep", y = z8, w = w8, rep = R8, type = "jkn", rscales = c(0.5, 0.5, 0.75, 0.25), by = gr8,
   ref = 2)
ok("svyrep", y = z8, w = w8, rep = R8, type = "other", scale = 1 / 3, rscales = c(1, 2, 1, 0),
   ctr = "mean")
ok("svyrep", y = y8, w = w8, rep = as.data.frame(R8), stat = "prop")
ok("svyrep", y = y8, w = w8, rep = R8z, by = gr8, type = "jk1")
ok("svyrep", y = c(NA, z8[-1]), w = w8, rep = R8, by = c(gr8[-8], NA), narm = TRUE)
T8 <- data.frame(pid = c("h", "g", "zz", "f", "e", "d", "c", "b", "a"), R8[c(8:7, 1, 6:1), ],
                 stringsAsFactors = FALSE)
ok("svyrep", y = y8, w = w8, rep = T8, id = letters[1:8], by = gr8, stat = "prop", mean = 12,
   nmin = 2, dmin = 4, cvhi = 60)
ok("svyrep", y = y8, w = w8, rep = T8[c(2:5, 1)], id = letters[1:8], key = "pid", stat = "total",
   type = "jk1")
bad("svyrep", y = y8, w = w8, rep = T8[-1, ], id = letters[1:8])
bad("svyrep", y = y8, w = w8, rep = T8, id = c("a", "a", letters[3:8]))
bad("svyrep", y = y8, w = w8, rep = R8, key = "pid")
bad("svyrep", y = y8, w = w8, rep = R8, cvlo = 50)
st10 <- c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2)
ps10 <- c(1, 1, 2, 2, 1, 1, 2, 2, 3, 3)
w10 <- c(3, 4, 5, 2, 6, 3, 4, 5, 2, 4)
y10 <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
ok("svyrep", y = y10, w = w10, strata = st10, psu = ps10)
ok("svyrep", y = y10, w = w10, strata = st10, psu = ps10, stat = "total", by = rep(c("u", "v"), 5))
ok("svyrep", y = y10, w = w10, psu = ps10 + 10 * st10, stat = "prop")
bad("svyrep", y = y8, w = w8)
bad("svyrep", y = y8, w = w8, rep = R8[, 1, drop = FALSE])
bad("svyrep", y = y8, w = w8, rep = cbind(R8, 0))
bad("svyrep", y = y8, w = w8, rep = R8[-1, ])
bad("svyrep", y = z8, w = w8, rep = R8, stat = "prop")
bad("svyrep", y = y8, w = w8, rep = R8, stat = "ratio")
bad("svyrep", y = y8, w = w8, rep = R8, type = "jkn")
bad("svyrep", y = y8, w = w8, rep = R8, scale = 2)
bad("svyrep", y = y8, w = w8, rep = R8, type = "fay", fay = 1)
bad("svyrep", y = c(NA, y8[-1]), w = w8, rep = R8)
bad("svyrep", y = y10, w = w10, strata = st10, psu = st10)
bad("svyrep", y = y8, w = w8, rep = R8, by = gr8, ref = "z")
bad("svyrep", y = y8, w = w8, rep = R8, ci = "logit")
bad("svyrep", y = y8, w = w8, rep = R8, level = 1)

# Regression under a design
s12 <- data.frame(st = rep(1:2, each = 6), psu = rep(1:6, each = 2),
                  w = c(2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6), x = rep(1:6, 2),
                  y = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
                  z = c(2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6),
                  f = rep(c("k", "u", "v", "u"), 3), n = c(1, 0, 2, 3, 2, 4, 0, 2, 1, 3, 5, 2),
                  e = c(1, 2, 1.5, 2, 1, 2.5, 1, 1.5, 2, 1, 3, 1.5), stringsAsFactors = FALSE)
# delete-one-unit replicates of the six units, as one group
J12 <- sapply(1:6, function(k) s12$w * ifelse(s12$psu == k, 0, 6 / 5))
ok("svyreg", y = s12$z, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu)
ok("svyreg", y = s12$y, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fam = "binomial")
ok("svyreg", y = s12$n, x = s12[c("x", "f")], w = s12$w, strata = s12$st, psu = s12$psu,
   fam = "poisson", expo = s12$e, level = 0.9)
ok("svyreg", y = s12$z, x = s12[c("x", "f")], w = s12$w, strata = s12$st, psu = s12$psu,
   fpc = rep(c(10, 20), each = 6))
ok("svyreg", y = s12$z, x = s12[c("f", "x")], w = s12$w)
ok("svyreg", y = s12$z, w = s12$w, strata = s12$st, psu = s12$psu)
ok("svyreg", y = s12$y, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fam = "binomial",
   type = "jkn")
ok("svyreg", y = s12$n, x = s12["x"], w = s12$w, rep = J12, fam = "poisson", type = "jk1", df = 4)
ok("svyreg", y = c(NA, s12$z[-1]), x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu,
   narm = TRUE)
ok("svyreg", y = s12$z, x = s12["x"], w = c(0, s12$w[-1]), strata = s12$st, psu = s12$psu)
ok("svyreg", y = s12$y, x = s12["x"], w = s12$w, fam = "binomial", maxit = 2)
st3 <- c(rep(1, 6), rep(2, 4), 3, 3)
ok("svyreg", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, lonely = "certainty")
ok("svyreg", y = s12$y, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, fam = "binomial",
   lonely = "adjust", fpc = c(rep(9, 6), rep(8, 4), 5, 5))
ok("svyreg", y = s12$z, x = s12["x"], w = s12$w, rep = J12, mean = 12)
bad("svyreg", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu)
bad("svyreg", y = s12$z, x = s12["x"], w = s12$w, strata = st3, psu = s12$psu, lonely = "adjust",
    type = "jkn")
bad("svyreg", y = c(0, 0, 0, 1, 1, 1), x = data.frame(x = 1:6), fam = "binomial")
bad("svyreg", y = s12$z, x = data.frame(a = s12$x, b = 2 * s12$x))
bad("svyreg", y = s12$z, x = s12["x"], expo = s12$e)
bad("svyreg", y = s12$z, x = s12["x"], strata = s12$st, psu = s12$st)
bad("svyreg", y = s12$z, x = s12["x"], fam = "binomial")
bad("svyreg", y = s12$z, x = s12[1:5, "x", drop = FALSE])
bad("svyreg", y = s12$z, x = s12["x"], w = s12$w, strata = s12$st, psu = s12$psu, fpc = rep(2, 12))
bad("svyreg", y = s12$z, x = s12["x"], w = s12$w, rep = J12, fpc = rep(9, 12))

# Standardised rates
age12 <- rep(c("y", "o"), 6)
sh2 <- c(o = 0.4, y = 0.6)
ok("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, strata = s12$st, psu = s12$psu)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, strata = s12$st,
   psu = s12$psu)
ok("svystd", y = s12$n, w = s12$w, strat = age12, grp = s12$f, strata = s12$st, psu = s12$psu,
   den = s12$e, per = 1000, ref = "u", empty = "renorm")
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = c(y = 3, o = 1),
   strata = s12$st, psu = s12$psu, type = "jkn", ref = 2, level = 0.9)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, rep = J12,
   type = "jk1", df = 3)
ok("svystd", y = c(s12$y[-12], NA), w = s12$w, strat = age12, grp = s12$st, std = sh2,
   strata = s12$st, psu = s12$psu, narm = TRUE)
ok("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$st, std = sh2, strata = st3,
   psu = s12$psu, lonely = "adjust")
ok("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, rep = J12, mean = 12)
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = c(o = 1, z = 1))
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = c(1, 1))
bad("svystd", y = s12$y, w = s12$w, strat = age12, grp = s12$f, std = sh2)
bad("svystd", y = s12$y, w = s12$w)
bad("svystd", y = s12$y, w = s12$w, strat = age12, std = sh2, per = 0)

# Panel attrition: 24 persons, three waves
pa <- data.frame(id = rep(1:24, 3), wave = rep(1:3, each = 24),
                 age = rep(18 + (seq_len(24) * 7) %% 40, 3),
                 sex = rep(rep(c("f", "m", "m", "f", "m", "f"), 4), 3),
                 bw = rep(1 + (seq_len(24) %% 5) / 4, 3), stringsAsFactors = FALSE)
pa$y <- as.numeric((pa$id * pa$wave) %% 3 == 1)
pa$y[pa$wave == 2 & pa$id %in% c(2, 5, 9, 14, 16, 19, 24)] <- NA
pa$y[pa$wave == 3 & pa$id %in% c(2, 5, 9, 14, 16, 19, 24, 1, 7, 12, 22, 3, 17)] <- NA
pa$r <- !is.na(pa$y)
pa$s <- 1 + 2 * pa$y
ok("panatt", d = pa, id = "id", time = "wave", x = c("age", "sex"), y = "y", base = "bw")
ok("panatt", d = pa, id = "id", time = "wave", x = "sex", y = "y", meth = "class", stab = FALSE,
   trim = c(0, 1))
ok("panatt", d = pa, id = "id", time = "wave", x = c("age", "sex"), y = "y", mono = FALSE,
   trim = c(0.1, 0.9), level = 0.9)
ok("panatt", d = pa, id = "id", time = "wave", y = "y")
ok("panatt", d = pa, id = "id", time = "wave", resp = "r", x = "age")
ok("panatt", d = pa, id = "id", time = "wave", y = "s", x = "sex", rng = c(1, 3), base = "bw")
ok("panatt", d = transform(pa[-(60:62), ], wave = c("a", "b", "c")[wave]), id = "id",
   time = "wave", y = "y", x = "sex", meth = "class")
bad("panatt", d = pa, id = "id", time = "wave")
bad("panatt", d = rbind(pa, pa[1, ]), id = "id", time = "wave", y = "y")
bad("panatt", d = pa[pa$wave == 1, ], id = "id", time = "wave", y = "y")
bad("panatt", d = transform(pa, age = replace(age, 3, NA)), id = "id", time = "wave", y = "y",
    x = "age")
bad("panatt", d = pa, id = "id", time = "wave", y = "y", trim = c(0.9, 0.1))
bad("panatt", d = pa, id = "id", time = "wave", y = "y", x = "zip")
