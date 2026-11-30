# Reference values of tests/testthat/test-lrncart.R: rpart::rpart() fits
# (cp tables, split points, predictions) on cdat() of the test file
# (taken from it unchanged) and on the factor data of the test "cartr:
# rpart with factors". From the package root:
#   Rscript dev/ref/lrncart.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- "rpart"
source(file.path("dev", "ref", "put.R"))

for (e in parse(file.path("tests", "testthat", "test-lrncart.R"))) {
  if (is.call(e) && identical(e[[2L]], as.name("cdat"))) eval(e)
}
d <- cdat()
ctl <- function(...) {
  utils::modifyList(rpart::rpart.control(maxcompete = 0, maxsurrogate = 0,
                                         xval = 0), list(...))
}
dc <- data.frame(y = d$y3, d$x)
dr <- data.frame(y = d$yr, d$x)
pk <- function(r, dd, reg = FALSE) {
  list(cp = unname(r$cptable), cut = sort(unname(r$splits[, "index"])),
       pred = if (reg) unname(predict(r, dd)) else
         unname(predict(r, dd, type = "prob")))
}
x <- list(inp = c(sum(d$x), sum(d$yr), sum(d$w)), live = list(
  pk(rpart::rpart(y ~ ., dc, control = ctl(xval = d$fd)), dc),
  pk(rpart::rpart(y ~ ., dc, weights = d$w,
                  parms = list(prior = d$pr, loss = d$L),
                  control = ctl(cp = 0.005)), dc),
  pk(rpart::rpart(y ~ ., dc, parms = list(prior = d$pr, loss = d$Ls),
                  control = ctl(xval = d$fd)), dc),
  pk(rpart::rpart(y ~ ., dc, parms = list(split = "information"),
                  control = ctl(cp = 0.005)), dc),
  pk(rpart::rpart(y ~ ., dr, weights = d$w,
                  control = ctl(xval = d$fd, cp = 0.02)), dr, TRUE),
  pk(rpart::rpart(y ~ ., dr, control = ctl(minsplit = 6, minbucket = 2,
                                           maxdepth = 4, cp = 0)), dr, TRUE)
))
set.seed(7)
n <- 400
d <- data.frame(g = factor(sample(letters[1:8], n, TRUE)),
                h = factor(sample(c("u", "v", "w"), n, TRUE)),
                z = round(rnorm(n), 3))
eff <- c(-1, 1, 0, 2, -2, 0.5, 1.5, -0.5)
eta <- eff[as.integer(d$g)] + d$z + (d$h == "w")
y3 <- cut(eta + rlogis(n), c(-Inf, -1, 1, Inf), labels = c("l", "m", "h"))
yr <- round(eta + rnorm(n), 3)
ct <- rpart::rpart.control(maxcompete = 0, maxsurrogate = 0, xval = 0,
                           cp = 0.005)
r3 <- rpart::rpart(y ~ ., cbind(y = y3, d), control = ct)
rr <- rpart::rpart(y ~ ., cbind(y = yr, d), control = ct)
x$fac <- list(inp = c(sum(d$z), sum(yr)),
              cp3 = unname(r3$cptable),
              p3 = unname(predict(r3, d, type = "prob")),
              cpr = unname(rr$cptable), pr = unname(predict(rr, d)))
put(x, "lrncart", need)
