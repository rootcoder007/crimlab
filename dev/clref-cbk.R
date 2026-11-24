# The reference cases of cxsim(), abcbf(), optbs(), rul() (through
# valrules()) and ncvplt() on the JSON bridge. Where R takes a function,
# the line gives the built-in choice that draws or computes the same
# (cli/jcbk.inc, cli/jval.inc): rnorm(n, m) is {"norm": {"mean": m}},
# glm(y ~ x, binomial) {"logit": ...}, function(v) is.na(v) | v >= 0
# {"cmp": ">=", "val": 0}. (Read after the helpers of dev/clref.R and
# the okj() and badj() of dev/clref-f3e.R.)
grDevices::pdf(NULL)

ok("cxsim", reps = 2, n = 200, ncl = 5, seed = 1)
ok("cxsim", reps = 1, n = 300, ncl = 6, beta = -0.3, sdcl = 0, theta = 5, b0 = -1, conf = 0.5, seed = 2^40)
bad("cxsim", reps = 0)
bad("cxsim", n = 20)
bad("cxsim", n = 100, ncl = 11)
bad("cxsim", theta = 0)
bad("cxsim", seed = 0.5)

okj("abcbf", list(obs = 0.8, sim0 = function(n) rnorm(n, 1), sim1 = function(n) rnorm(n, 0),
                  n = 2000, q = 0.05, seed = 3),
    list(obs = 0.8, sim0 = list(norm = list(mean = 1)), sim1 = list(norm = list(mean = 0)),
         n = 2000, q = 0.05, seed = 3))
okj("abcbf", list(obs = c(0.5, -0.2),
                  sim0 = function(n) matrix(rnorm(2 * n, c(1, 0), c(1, 2)), n, 2, byrow = TRUE),
                  sim1 = function(n) matrix(rnorm(2 * n, 0, 1), n, 2, byrow = TRUE),
                  n = 1500, tol = 0.4, prior = c(1, 3), seed = 2^35,
                  dist = function(o, x) rowSums(abs(x - rep(o, each = nrow(x))))),
    list(obs = c(0.5, -0.2), sim0 = list(norm = list(mean = c(1, 0), sd = c(1, 2))),
         sim1 = list(norm = list(mean = 0, sd = 1)), n = 1500, tol = 0.4, prior = c(1, 3),
         seed = 2^35, dist = "manhattan"))
okj("abcbf", list(obs = 4, sim0 = function(n) rpois(n, 3), sim1 = function(n) rbinom(n, 10, 0.6),
                  n = 3000, q = 0.2, seed = 11),
    list(obs = 4, sim0 = list(pois = list(mean = 3)), sim1 = list(binom = list(size = 10, prob = 0.6)),
         n = 3000, q = 0.2, seed = 11))
badj("abcbf", list(obs = 0.8, sim0 = 1, sim1 = 1), list(obs = 0.8, sim0 = 1, sim1 = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, n = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), n = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, prior = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), prior = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, q = 1),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), q = 1))
badj("abcbf", list(obs = 0.8, sim0 = function(n) n, sim1 = function(n) n, dist = 2),
     list(obs = 0.8, sim0 = list(norm = list()), sim1 = list(norm = list()), dist = 2))

set.seed(4)
obd <- data.frame(x = round(rnorm(60), 3))
obd$y <- as.numeric(runif(60) < plogis(0.5 + obd$x))
obf <- function(d) stats::glm(y ~ x, stats::binomial, d)
obp <- function(m, d) {
  p <- stats::predict(m, d, type = "response")
  eta <- stats::predict(m, d)
  auc <- mean(outer(eta[d$y == 1], eta[d$y == 0], function(a, b) (a > b) + 0.5 * (a == b)))
  c(auc = auc, brier = mean((d$y - p)^2))
}
okj("optbs", list(fit = obf, perf = function(m, d) obp(m, d)["brier"], data = obd, nboot = 20, seed = 2),
    list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = obd, nboot = 20, seed = 2))
okj("optbs", list(fit = obf, perf = obp, data = obd, nboot = 15, seed = 2^40),
    list(fit = list(logit = list(y = "y", x = "x")), perf = c("auc", "brier"), data = obd, nboot = 15,
         seed = 2^40))
badj("optbs", list(fit = 1, perf = obp, data = obd), list(fit = 1, perf = "brier", data = obd))
badj("optbs", list(fit = obf, perf = 1, data = obd),
     list(fit = list(logit = list(y = "y", x = "x")), perf = 1, data = obd))
badj("optbs", list(fit = obf, perf = obp, data = "x"),
     list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = "x"))
badj("optbs", list(fit = obf, perf = obp, data = obd, nboot = 0),
     list(fit = list(logit = list(y = "y", x = "x")), perf = "brier", data = obd, nboot = 0))

vrd <- data.frame(id = c(1, 2, 2, 4), age = c(34, -1, 51, NA), sc = c(3, 7, 9, 1))
okj("valrules",
    list(data = vrd, rules = list(rul("age_ok", function(v) is.na(v) | v >= 0, col = "age",
                                      msg = "an age is negative"), ruleuniq("id"))),
    list(data = vrd, rules = list(list(rule = "fn", name = "age_ok", col = "age", sev = "warning",
                                       msg = "an age is negative",
                                       expr = list(cmp = ">=", val = 0, napass = TRUE)),
                                  unclass(ruleuniq("id")))))
okj("valrules",
    list(data = vrd, rules = list(rul("sc_small", function(v) v < 8, col = "sc", sev = "fatal"),
                                  rul("no_col", function(v) v < 8, col = "none"))),
    list(data = vrd, rules = list(list(rule = "fn", name = "sc_small", col = "sc", sev = "fatal",
                                       expr = list(cmp = "<", val = 8)),
                                  list(rule = "fn", name = "no_col", col = "none",
                                       expr = list(cmp = "<", val = 8)))))
badj("rul", list(name = "", expr = function(v) TRUE), list(name = "", expr = list(cmp = "==", val = 1)))

ntr <- data.frame(year = c(2019, 2020, 2021, 2019, 2020, 2021),
                  group = rep(c("Male", "Female"), each = 3),
                  rate = c(20.1, 18.4, 19.9, 22.3, 21.0, 17.5), lo = c(18, 16, 17.5, 19, 18.2, 15),
                  hi = c(22.2, 20.8, 22.3, 25.6, 23.8, 20), flag = c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE))
ok("ncvplt", x = ntr)
ok("ncvplt", x = list(est = data.frame(pool = c("2017-2019", "2020-2022"), prev = c(1.2, 1.1),
                                       lo = c(0.9, NA), hi = c(1.5, NA))))
ok("ncvplt", x = data.frame(cv = c(5.1, 8.2, 12)), y = data.frame(cv = c(5.3, 9, 11.1)), type = "cmp")
ok("ncvplt", x = data.frame(cv = c(5.1, 8.2), p = c(0.2, 0.01)), y = data.frame(cv = c(5, 9), p = c(0.25, 0.02)),
   type = "cmp")
bad("ncvplt", x = data.frame(year = 2019, rate = 1))
bad("ncvplt", x = data.frame(cv = 1), type = "cmp")
bad("ncvplt", x = data.frame(cv = 1), y = data.frame(cv = 1:2), type = "cmp")
bad("ncvplt", x = data.frame(a = 1), y = data.frame(a = 1), type = "cmp")
bad("ncvplt", x = ntr, type = "pie")
grDevices::dev.off()
