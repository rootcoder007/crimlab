# Reference values of tests/testthat/test-learn.R: glmnet::glmnet() and
# glmnet::cv.glmnet() with case weights on the first 80 rows of
# ref-learn.rds (Gaussian and binomial, alpha 1 and 0.3), at the six
# penalties of glmnet's own path (nlambda = 6, lambda.min.ratio = 0.05),
# which the test checks against enpath()'s. From the package root:
#   Rscript dev/ref/learn.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "glmnet"
source(file.path("dev", "ref", "put.R"))

rf <- readRDS(file.path("tests", "testthat", "ref-learn.rds"))
x <- rf$x[1:80, ]
fd <- rep(1:4, 20)
v <- 0.5 + (seq_len(80) %% 7) / 3
ctl <- list(thresh = 1e-20, maxit = 1e7)
out <- list(inp = c(sum(x), sum(rf$y[1:80]), sum(rf$yb[1:80])))
for (fam in c("gaussian", "binomial")) {
  yy <- if (fam == "gaussian") rf$y[1:80] else rf$yb[1:80]
  for (a in c(1, 0.3)) {
    lam <- glmnet::glmnet(x, yy, family = fam, alpha = a, weights = v,
                          nlambda = 6, lambda.min.ratio = 0.05)$lambda
    g <- glmnet::glmnet(x, yy, family = fam, alpha = a, lambda = lam,
                        weights = v, control = ctl)
    cv <- glmnet::cv.glmnet(x, yy, family = fam, alpha = a, lambda = lam,
                            weights = v, foldid = fd, control = ctl)
    out[[paste0(substr(fam, 1, 3), a)]] <- list(
      lam = lam, beta = unname(as.matrix(g$beta)), a0 = unname(g$a0),
      cvm = cv$cvm, cvsd = cv$cvsd
    )
  }
}
put(out, "learn", need)
