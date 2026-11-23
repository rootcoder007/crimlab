# Reference cases of the learners cartr(), rfcls(), sgbst(), svmfit(),
# mlpfit() and bartfx() for cli/test.tsv, in the form of dev/clref.R (its
# ok(), bad(), js(), arr() and add(); to append after the learners
# there). The JSON entry takes numeric predictors and returns no stored
# model, so okl() writes only the components it returns: those named in
# `keep`, and for cartr() the columns of `tree` without `left`, `cmpl` and
# `gain`.
okl <- function(.f, keep, ...) {
  args <- list(...)
  w <- character(0)
  r <- withCallingHandlers(do.call(.f, args), warning = function(m) {
    w <<- c(w, conditionMessage(m))
    invokeRestart("muffleWarning")
  })
  r <- unclass(r)[keep]
  if (!is.null(r$tree)) {
    r$tree <- r$tree[setdiff(names(r$tree), c("left", "cmpl", "gain"))]
  }
  v <- js(r)
  if (length(w)) v <- sub("\\}$", paste0(',"warnings":', arr(w), "}"), v)
  add(.f, args, v)
}
kc <- c("tree", "cptab", "cp", "pred", "type")
kr <- c("vote", "class", "margin", "noob", "conf", "err", "imp", "pred", "pvote", "lev", "nbag")
kg <- c("f0", "fit", "pred", "dev", "cvtab", "ntree", "shr", "nsplit", "fam", "lev", "infl")
ks <- c("dec", "class", "pred", "sv", "coef", "rho", "obj", "iter", "conv", "conf")
km <- c("fit", "pred", "wts", "value", "iter", "conv")
kb <- c("fit", "pred", "sigma", "acc", "off")
set.seed(41)
tx <- matrix(round(rnorm(80 * 3), 3), 80)
tc <- ifelse(tx[, 1] - tx[, 2] + rnorm(80, sd = 0.5) > 0, "fail", "none")
ty <- round(tx[, 1] + 2 * (tx[, 3] > 0) + rnorm(80, sd = 0.3), 3)
tb <- as.integer(tc == "fail")
tw <- round(runif(80, 0.5, 2), 2)
tf <- rep(1:4, 20)
tp <- rpois(80, 2)
okl("cartr", kc, x = tx, y = tc, minsplit = 10, cp = 0.001)
okl("cartr", kc, x = tx, y = tc, w = tw, loss = matrix(c(0, 1, 4, 0), 2), crit = "entropy", fold = tf, rule = "1se")
okl("cartr", kc, x = tx, y = ty, minsplit = 8, fold = 5, seed = 3, newx = tx[1:4, ])
bad("cartr", x = tx, y = tc, prior = c(0.5, 0.6))
bad("cartr", x = tx, y = ty, loss = diag(2))
okl("rfcls", kr, x = tx, y = tc, ntree = 25, seed = 2)
okl("rfcls", kr, x = tx, y = tc, nbag = c(20, 10), repl = FALSE, ntree = 15, mtry = 2, imp = TRUE, newx = tx[1:3, ])
okl("rfcls", kr, x = tx, y = tc, w = tw, nbag = c(30, 30), ntree = 10, minnode = 3)
bad("rfcls", x = tx, y = tc, nbag = c(500, 5), repl = FALSE)
bad("rfcls", x = tx, y = tc, mtry = 4)
okl("sgbst", kg, x = tx, y = tb, ntree = 30, nsplit = 2, bag = 1, minnode = 3)
okl("sgbst", kg, x = tx, y = ty, fam = "gaussian", w = tw, ntree = 20, shr = c(0.1, 0.3), nsplit = c(1, 3), fold = tf, seed = 4)
okl("sgbst", kg, x = tx, y = ty, fam = "quantile", alpha = 0.3, ntree = 15, bag = 0.6, newx = tx[1:5, ])
okl("sgbst", kg, x = tx, y = tp, fam = "poisson", ntree = 10, minnode = 5)
okl("sgbst", kg, x = tx, y = tc, fam = "adaboost", ntree = 10)
bad("sgbst", x = tx, y = ty, fam = "gaussian", shr = c(0.1, 0.2))
bad("sgbst", x = tx, y = tb, bag = 0.001)
okl("svmfit", ks, x = tx, y = tc, cost = 2, gamma = 0.5, eps = 1e-6)
okl("svmfit", ks, x = tx, y = tc, cw = c(3, 1), w = tw, newx = tx[1:4, ])
okl("svmfit", ks, x = tx, y = tc, maxit = 3)
bad("svmfit", x = tx, y = ty)
bad("svmfit", x = tx, y = tc, cost = 0)
okl("mlpfit", km, x = tx, y = ty, size = 3, decay = 0.01, maxit = 200)
okl("mlpfit", km, x = tx, y = tc, size = 2, fam = "binomial", decay = 0.1, w = tw, newx = tx[1:4, ], seed = 7)
okl("mlpfit", km, x = tx, y = ty, size = 2, wts = seq(-0.5, 0.5, length.out = 11), maxit = 5)
bad("mlpfit", x = tx, y = ty, wts = 1:3)
okl("bartfx", kb, x = tx, y = ty, ntree = 10, ndpost = 50, nskip = 20, newx = tx[1:3, ])
okl("bartfx", kb, x = tx, y = tc, fam = "binomial", w = tw, ntree = 10, ndpost = 40, nskip = 10, level = 0.8, seed = 5)
bad("bartfx", x = tx, y = ty, base = 1)
