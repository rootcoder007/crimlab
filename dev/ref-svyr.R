# The stored reference values of tests/testthat/test-svyrep.R,
# test-svyglr.R, test-svystd.R and test-panatt.R, from the 'survey'
# package and stats::glm() on the data of tests/testthat/helper-svyr.R.
# From the package root:
#   Rscript dev/ref-svyr.R
for (f in c("helper-svy.R", "helper-svyr.R")) {
  sys.source(file.path("tests", "testthat", f), envir = environment())
}
suppressMessages(library(survey))
d <- svrdata()
RW <- svrboot(d)
p <- function(nm, x) cat(nm, "=", deparse(signif(unname(x), 15), 500), "\n")
cat("survey", format(packageVersion("survey")), "\n")
rs <- rep(c(0.5, 0.8, 1), 10)
dsn <- list(
  boot = svrepdesign(data = d, weights = ~w, repweights = RW, type = "other",
                     scale = 1 / 30, rscales = rep(1, 30), mse = TRUE,
                     combined.weights = TRUE),
  mboot = svrepdesign(data = d, weights = ~w, repweights = RW, type = "other",
                      scale = 12 / 30, rscales = rep(1, 30), mse = TRUE,
                      combined.weights = TRUE),
  brr = svrepdesign(data = d, weights = ~w, repweights = RW, type = "BRR",
                    mse = TRUE, combined.weights = TRUE),
  fay = svrepdesign(data = d, weights = ~w, repweights = RW, type = "Fay",
                    rho = 0.3, mse = TRUE, combined.weights = TRUE),
  jk1 = svrepdesign(data = d, weights = ~w, repweights = RW, type = "JK1",
                    scale = 29 / 30, mse = TRUE, combined.weights = TRUE),
  jkn = svrepdesign(data = d, weights = ~w, repweights = RW, type = "JKn",
                    scale = 1, rscales = rs, mse = TRUE,
                    combined.weights = TRUE),
  sboot = svrepdesign(data = d, weights = ~w, repweights = RW,
                      type = "bootstrap", mse = FALSE,
                      combined.weights = TRUE)
)
for (k in names(dsn)) {
  s <- dsn[[k]]
  b <- svyby(~y, ~region, s, svymean, covmat = TRUE)
  p(k, c(SE(svymean(~y, s)), SE(svytotal(~y, s)), SE(svyratio(~y, ~x, s)),
         SE(svymean(~v, s)), SE(b), SE(svycontrast(b, c(-1, 1, 0)))))
}
p("est", c(coef(svymean(~y, dsn$boot)), coef(svytotal(~y, dsn$boot)),
           coef(svyratio(~y, ~x, dsn$boot)), coef(svymean(~v, dsn$boot))))
q <- svyquantile(~e, dsn$boot, c(0.5), interval.type = "quantile")
p("quantile", c(coef(q), SE(q)))
ds <- svydesign(ids = ~block, strata = ~region, weights = ~w, data = d)
dj <- as.svrepdesign(ds, type = "JKn", mse = TRUE)
p("jkbuilt", c(SE(svymean(~y, dj)), SE(svytotal(~y, dj)),
               SE(svytotal(~y, ds)), degf(dj)))
# regressions
g <- function(nm, m) p(nm, c(coef(m), SE(m)))
ctl <- glm.control(epsilon = 1e-14, maxit = 100)
g("lin", svyglm(yg ~ a + sex, ds))
mb <- svyglm(yb ~ a + age, ds, family = quasibinomial(), control = ctl)
g("logit", mb)
tt <- regTermTest(mb, ~age, method = "Wald")
p("wald", c(tt$Ftest * tt$df, tt$df))
g("pois", svyglm(yc ~ a + sex + offset(log(e)), ds, family = quasipoisson(),
                 control = ctl))
dsf <- svydesign(ids = ~block, strata = ~region, weights = ~w, fpc = ~N,
                 data = d)
g("linfpc", svyglm(yg ~ a + sex, dsf))
g("logitjkn", svyglm(yb ~ a + age, dj, family = quasibinomial(),
                     control = ctl))
g("poisboot", svyglm(yc ~ a + sex, dsn$boot, family = quasipoisson(),
                     control = ctl))
g("linsrs", svyglm(yg ~ a, svydesign(ids = ~1, weights = ~w, data = d)))
# standardisation
pop <- c(a1 = 300, a2 = 500, a3 = 200)
st <- function(s) {
  b <- svyby(~v, ~sex, svystandardize(s, by = ~age, over = ~sex,
                                      population = pop), svymean,
             covmat = TRUE)
  k <- svycontrast(b, c(-1, 1))
  r <- svycontrast(b, quote(m / f))
  c(coef(b), SE(b), coef(k), SE(k), coef(r), SE(r))
}
p("std", st(ds))
p("stdjkn", st(dj))
a <- svyby(~v, ~age, ds, svymean, covmat = TRUE)
p("stdall", c(sum(coef(a) * pop / 1000),
              sqrt(drop(pop %*% vcov(a) %*% pop)) / 1000))
r <- svyby(~y, ~sex + age, ds, denominator = ~x, svyratio, covmat = TRUE)
A <- sapply(c("f", "m"), function(s) {
  ifelse(sub("\\..*", "", names(coef(r))) == s,
         pop[sub(".*\\.", "", names(coef(r)))] / 1000, 0)
})
p("stdratio", c(coef(r) %*% A, sqrt(diag(t(A) %*% vcov(r) %*% A))))
# panel: the weights of wave 3 from stats::glm()
pn <- svrpanel()
b <- pn[pn$wave == 1, ]
b$R2 <- b$id %in% pn$id[pn$wave == 2 & !is.na(pn$y)]
b$R3 <- b$R2 & b$id %in% pn$id[pn$wave == 3 & !is.na(pn$y)]
m2 <- suppressWarnings(glm(R2 ~ age + sex, binomial, b, weights = bw,
                           control = ctl))
e <- b[b$R2, ]
m3 <- suppressWarnings(glm(R3 ~ age + sex, binomial, e, weights = bw,
                           control = ctl))
A3 <- (weighted.mean(b$R2, b$bw) / fitted(m2))[b$R2] *
  weighted.mean(e$R3, e$bw) / fitted(m3)
k <- e$R3
w3 <- (e$bw * A3)[k]
y3 <- pn$y[pn$wave == 3][match(e$id[k], pn$id[pn$wave == 3])]
cc <- sum(e$bw[k]) / sum(b$bw)
raw <- weighted.mean(y3, e$bw[k])
p("pan", c(coef(m3), weighted.mean(y3, w3), raw, cc,
           length(w3) * sum(w3^2) / sum(w3)^2, cc * raw, cc * raw + 1 - cc,
           sum(w3), w3[1:3]))
# strata of one first-stage unit: survey's lonely.psu choices
d$st2 <- ifelse(d$block == 18, "lone", ifelse(d$block == 17, "lone2",
                                              d$region))
d$N2 <- ifelse(d$st2 %in% c("lone", "lone2"), 4, d$N)
for (lp in c("certainty", "adjust")) {
  options(survey.lonely.psu = lp)
  dl <- svydesign(ids = ~block, strata = ~st2, weights = ~w, data = d)
  dlf <- svydesign(ids = ~block, strata = ~st2, weights = ~w, fpc = ~N2,
                   data = d)
  b <- svyby(~v, ~sex, svystandardize(dl, by = ~age, over = ~sex,
                                      population = c(a1 = 3, a2 = 5, a3 = 2)),
             svymean)
  p(lp, c(SE(svyglm(yg ~ a + sex, dl)), SE(svymean(~y, dl)),
          SE(svymean(~y, dlf)), SE(b)))
}
