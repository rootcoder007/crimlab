# Reference values of tests/testthat/test-evt.R: survival::coxph() fits
# (Efron, Breslow, strata, weights, clusters, delayed entry, a covariate
# that changes over time) with cox.zph(), concordance(), the Schoenfeld
# residuals and basehaz(); survival::survfit() with competing causes and
# cmprsk::cuminc() with Gray's test, on the synthetic data of the tests
# "coxphr: agrees with survival on synthetic data" and "cmprk: agrees
# with survival and cmprsk on synthetic data"; pROC's DeLong variances
# and tests for rskval(); the robust weighted Cox fit, the risk at 6 of
# survfit() on a stratified fit, prodlim's reverse Kaplan-Meier for the
# censoring weights and cuminc()'s Gray test on the hand data. From the
# package root:
#   Rscript dev/ref/evt.R
# the packages it needs (dev/ref/all.R skips it without them)
need <- c("survival", "cmprsk", "pROC", "prodlim")
source(file.path("dev", "ref", "put.R"))

set.seed(11)
n <- 300
z1 <- rnorm(n)
z2 <- rbinom(n, 1, 0.4)
g <- c("a", "b", "c")[1 + (seq_len(n) %% 3)]
tt <- ceiling(rexp(n, 0.05 * exp(0.6 * z1 - 0.5 * z2)))
cn <- 5 + (seq_len(n) * 7) %% 36
tm <- pmin(tt, cn)
ev <- as.numeric(tt <= cn)
ww <- runif(n, 0.5, 2)
cl <- 1 + (seq_len(n) * 13) %% 50
st <- c("s1", "s2")[1 + (seq_len(n) %% 2)]
t0 <- pmax(tm - 1 - (seq_len(n) %% 9), 0) - 0.5
X <- data.frame(z1, z2, g)
ctl <- survival::coxph.control(eps = 1e-13, toler.chol = 1e-14,
                               iter.max = 50)
S <- survival::Surv
pk <- function(m) {
  z <- survival::cox.zph(m, terms = FALSE)$table
  cc <- survival::concordance(m)
  b <- survival::basehaz(m, centered = FALSE)
  list(est = unname(coef(m)), var = unname(m$var), loglik = m$loglik,
       score = m$score, zchi = unname(z[, 1L]), zp = unname(z[, 3L]),
       conc = c(cc$concordance, sqrt(cc$var)),
       sch = sort(residuals(m, "schoenfeld")),
       nvar = if (!is.null(m$naive.var)) unname(m$naive.var),
       base = list(lab = if (is.null(b$strata)) "all" else
                     sub(".*=", "", as.character(b$strata)),
                   time = b$time, haz = b$hazard))
}
cx <- list(
  inp = c(sum(z1), sum(tm), sum(ww)),
  efron = pk(survival::coxph(S(tm, ev) ~ z1 + z2 + g, control = ctl)),
  bres = pk(survival::coxph(S(tm, ev) ~ z1 + z2 + g, ties = "breslow",
                            control = ctl)),
  strat = pk(survival::coxph(S(tm, ev) ~ z1 + z2 + g + survival::strata(st),
                             weights = ww, cluster = cl, control = ctl)),
  entry = pk(survival::coxph(S(t0, tm, ev) ~ z1 + z2 + g, control = ctl)),
  all = pk(survival::coxph(S(t0, tm, ev) ~ z1 + z2 + g +
                             survival::strata(st), weights = ww,
                           cluster = cl, ties = "breslow", control = ctl))
)
late <- tm > 6
id <- c(seq_len(n), which(late))
s2 <- c(rep(0, n), rep(6, sum(late))) - 0.5
e2 <- c(ifelse(late, 0, ev), ev[late])
t2 <- c(pmin(tm, 6), tm[late])
X2 <- rbind(cbind(X[c("z1", "z2")], per = 0),
            cbind(X[late, c("z1", "z2")], per = 1))
X2$zl <- X2$z1 * X2$per
m <- survival::coxph(S(s2, t2, e2) ~ z1 + z2 + zl, data = X2,
                     cluster = id, control = ctl)
cx$tv <- list(est = unname(coef(m)), se = unname(sqrt(diag(m$var))))
set.seed(8)
n <- 300
tt <- ceiling(10 * rexp(n))
cs <- c("0", "a", "b", "c")[findInterval(runif(n), c(0.3, 0.6, 0.85)) + 1]
g <- c("x", "y", "z")[1 + seq_len(n) %% 3]
sf <- survival::survfit(
  survival::Surv(tt, factor(cs, c("0", "a", "b", "c"))) ~ g
)
ss <- summary(sf, times = sort(unique(tt)), extend = FALSE)
ci <- cmprsk::cuminc(tt, cs, g, cencode = "0")
tg <- sort(unique(tt))
t2 <- rexp(n)
c2 <- cmprsk::cuminc(t2, cs, g == "x", cencode = "0")
cr <- list(
  inp = c(sum(tt), sum(cs == "a"), sum(t2)),
  sf = list(strata = as.character(ss$strata), time = ss$time,
            pstate = unname(ss$pstate[, 2:4]),
            se = unname(ss$std.err[, 2:4])),
  gray = list(stat = unname(ci$Tests[, "stat"]),
              p = unname(ci$Tests[, "pv"]),
              time = tg,
              yb = as.numeric(cmprsk::timepoints(ci["y b"], tg)$est)),
  gray2 = unname(c2$Tests[, "stat"])
)
set.seed(5)
n <- 500
lp <- rnorm(n)
y <- rbinom(n, 1, plogis(lp - 0.3))
p <- round(plogis(1.3 * lp + rnorm(n, 0, 0.5)), 2) * 0.98 + 0.01
p2 <- plogis(lp + rnorm(n))
g <- c("a", "b", "c")[1 + seq_len(n) %% 3]
roc <- function(y, p) pROC::roc(y, p, quiet = TRUE, direction = "<")
ro <- roc(y, p)
tt <- pROC::roc.test(ro, roc(y, p2), method = "delong", paired = TRUE)
tu <- pROC::roc.test(roc(y[g == "a"], p[g == "a"]),
                     roc(y[g == "b"], p[g == "b"]), method = "delong",
                     paired = FALSE)
tb <- data.frame(level = rep(1:5, 2), recon = rep(0:1, each = 5),
                 n = c(4210, 3105, 1840, 905, 310, 390, 720, 980, 890, 520))
i <- rep(seq_len(nrow(tb)), tb$n)
rk <- list(
  inp = c(sum(y), sum(p), sum(p2)),
  auc = as.numeric(pROC::auc(ro)),
  var = pROC::var(ro, method = "delong"),
  pair = c(unname(tt$statistic), tt$p.value),
  dif = unname(tu$statistic),
  tbvar = pROC::var(roc(tb$recon[i], tb$level[i]), method = "delong")
)
set.seed(32)
n <- 120
z <- rnorm(n)
u <- rbinom(n, 1, 0.5)
tm <- ceiling(rexp(n, 0.1 * exp(0.4 * z - 0.3 * u)))
ev <- rbinom(n, 1, 0.8)
k <- 1 + seq_len(n) %% 4
m <- survival::coxph(survival::Surv(tm, ev) ~ z + u, weights = k,
                     robust = TRUE,
                     control = survival::coxph.control(
                       eps = 1e-13, toler.chol = 1e-14, iter.max = 50
                     ))
cx$rob <- list(inp = c(sum(z), sum(tm), sum(ev)), var = unname(m$var),
               nvar = unname(m$naive.var))
set.seed(41)
n <- 120
g <- c("a", "b", "c")[1 + seq_len(n) %% 3]
z <- rnorm(n)
st <- rep(c("u", "v"), each = n / 2)
tm <- ceiling(rexp(n, 0.1 * exp(0.5 * z + 0.4 * (g == "c"))))
ev <- rbinom(n, 1, 0.8)
d <- data.frame(tm, ev, z, g, st)
m <- survival::coxph(survival::Surv(tm, ev) ~ z + g + survival::strata(st), d)
sf <- summary(survival::survfit(
  m, newdata = data.frame(z = c(0.5, -1), g = c("c", "a"), st = "u")
), times = 6)
cx$risk <- list(inp = c(sum(z), sum(tm), sum(ev)),
                risk = as.numeric(1 - sf$surv))
set.seed(3)
n <- 4000
lp <- rnorm(n)
tt <- rexp(n, 0.3 * exp(lp))
cc <- pmin(rexp(n, 0.25), 4)
tm <- pmin(tt, cc)[1:300]
ev <- as.numeric(tt <= cc)[1:300]
G <- prodlim::prodlim(prodlim::Hist(tm, ev) ~ 1, reverse = TRUE)
gm <- function(u) stats::predict(G, times = u - 1e-9)
rk$cens <- list(inp = c(sum(tm), sum(ev)), g2 = gm(2),
                gt = vapply(tm, gm, 0))
tm <- c(1, 2, 2, 3, 3, 3, 4, 5, 5, 6, 6, 7, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8,
        1, 3, 3, 4, 5, 5, 6, 7, 7, 8, 9, 9)
cs <- c(1, 1, 2, 1, 1, 0, 2, 1, 2, 1, 0, 1, 2, 1, 1, 1, 2, 0, 1, 1, 2, 1,
        1, 2, 1, 0, 1, 1, 2, 2, 1, 1, 0, 1)
gp <- rep(c("a", "b", "c"), c(12, 10, 12))
cr$hand <- unname(cmprsk::cuminc(tm, cs, gp)$Tests[, "stat"])
put(list(cox = cx, cr = cr, rk = rk), "evt", need)
