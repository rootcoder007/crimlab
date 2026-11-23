# Reference cases of mnlogt(), mlvlgt() and qntreg() for cli/test.tsv, in
# the format of dev/clref.R: paste after its last case (the helpers ok()
# and bad() are defined there). The data are written out or built from
# formulas, no generator.

# Multinomial logit
mnd <- data.frame(
  y = c("a", "a", "a", "b", "b", "c", "a", "b", "b", "c", "c", "c", "a", "b", "c", "c", "a", "b"),
  x = c(1, 2, 1, 3, 2, 4, 1, 3, 4, 5, 4, 6, 2, 2, 5, 3, 3, 5),
  z = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1),
  k = rep(c("p", "q", "r", "s", "t", "u"), 3),
  f = rep(c("lo", "mid", "hi"), length.out = 18),
  w = rep(c(1, 2, 1.5), 6),
  n = rep(c(3, 1, 2), each = 6)
)
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"))
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"), ref = "b", level = 0.9,
   at = data.frame(x = c(2, 4), z = c(0, 1)))
ok("mnlogt", data = mnd, y = "y", x = "x", clus = "k", w = "w")
ok("mnlogt", data = mnd, y = "n", x = c("x", "f"), ref = 2, at = data.frame(x = 3, f = "mid"))
ok("mnlogt", data = mnd, y = "z", x = "x")
ok("mnlogt", data = mnd, y = "y", x = c("x", "z"), maxit = 2)
ok("mnlogt", data = data.frame(mnd, s = as.numeric(mnd$y == "c")), y = "y", x = c("x", "s"))
bad("mnlogt", data = mnd, y = "y", x = "x", ref = "d")
bad("mnlogt", data = data.frame(mnd, x2 = 2 * mnd$x), y = "y", x = c("x", "x2"))
bad("mnlogt", data = mnd, y = "y", x = "q")
bad("mnlogt", data = mnd, y = "y", x = "x", w = "y")
bad("mnlogt", data = mnd, y = "y", x = "x", maxit = 0)
bad("mnlogt", data = mnd, y = "y", x = c("x", "f"), at = data.frame(x = 1, f = "top"))
bad("mnlogt", data = mnd, y = "y", x = "x", level = 1)

# Random-intercept logistic regression
mli <- 1:48
mlg <- rep(c("g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8"), each = 6)
mlx <- round(((mli * 37) %% 23) / 10 - 1, 1)
mly <- as.numeric(sin(mli * 1.7) + 0.6 * mlx + c(-0.9, 0.2, 0.8, -0.3, 1.1, -0.6, 0.4, 0)[rep(1:8, each = 6)] > 0)
mlb <- as.numeric(cos(mli * 2.3) + 0.5 * mlx > 0)
ok("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg)
ok("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, nq = 1, level = 0.9)
ok("mlvlgt", y = mly, x = data.frame(x = mlx, h = rep(c("u", "v"), 24)), grp = rep(1:8, each = 6), nq = 5,
   w = rep(c(1, 2, 1), 16), at = data.frame(x = c(0, 1), h = c("u", "v")))
ok("mlvlgt", y = mly, x = matrix(mlx, ncol = 1), grp = mlg, nq = 3)
ok("mlvlgt", y = mlb, x = data.frame(x = mlx), grp = mlg, nq = 4, at = data.frame(x = 0.5))
bad("mlvlgt", y = mly + 1, x = data.frame(x = mlx), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = rep("a", 48))
bad("mlvlgt", y = mly, x = data.frame(x = mlx, x2 = 1 - mlx), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, nq = 0)
bad("mlvlgt", y = mly, x = data.frame(x = mlx[-1]), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(s = mly), grp = mlg)
bad("mlvlgt", y = mly, x = data.frame(x = mlx), grp = mlg, at = data.frame(q = 1))

# Quantile regression
qny <- c(12, 24, 18, 36, 60, 30, 48, 120, 6, 72, 24, 96)
qnx <- data.frame(x = c(1, 2, 1, 3, 4, 2, 3, 5, 1, 4, 2, 5), g = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1))
qni <- 1:31
qnz <- data.frame(x1 = round((qni * sqrt(2)) %% 3, 4), x2 = as.numeric(qni %% 4 == 0))
qnv <- round(2 + 1.5 * qnz$x1 - qnz$x2 + (1 + 0.3 * qnz$x1) * qt(((qni * 17) %% 31 + 0.5) / 31, 5) +
               sin(qni^2) / 50, 5)
ok("qntreg", y = qny, x = qnx, tau = c(0.25, 0.75), se = "iid")
ok("qntreg", y = qnv, x = qnz, tau = c(0.3, 0.7), se = "nid")
ok("qntreg", y = qnv, x = qnz, tau = 0.4, se = "iid", w = 1 + (qni %% 4) / 3, level = 0.9)
ok("qntreg", y = qnv, x = qnz, tau = c(0.3, 0.7), nboot = 20, seed = 7)
ok("qntreg", y = qnv, x = data.frame(x1 = qnz$x1), tau = 0.5, nboot = 15, seed = 3, clus = rep(1:8, length.out = 31))
ok("qntreg", y = qnv, x = data.frame(x1 = qnz$x1, f = rep(c("a", "b", "c"), length.out = 31)), tau = 0.6, se = "nid")
ok("qntreg", y = 1 + 2 * qnz$x1, x = data.frame(x1 = qnz$x1), tau = 0.5, se = "iid")
bad("qntreg", y = qny, x = qnx, tau = 1, se = "iid")
bad("qntreg", y = qny, x = qnx, se = "rank")
bad("qntreg", y = qny, x = data.frame(qnx, x3 = qnx$x - qnx$g), se = "iid")
bad("qntreg", y = qny, x = qnx, se = "iid", clus = rep(1:2, 6))
bad("qntreg", y = qny, x = qnx, nboot = 1, seed = 1)
bad("qntreg", y = qny[1:3], x = qnx[1:3, ], se = "iid")
bad("qntreg", y = qny, x = qnx, se = "iid", w = rep(0, 12))
