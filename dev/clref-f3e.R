# The reference cases of the functions F3e brings to the JSON entry:
# plcvol(), alrtcx(), otpyr(), cxyoy(), bnet(), nibjn(), ncvjn().
# (Read after the helpers of dev/clref.R: ok(), bad(), add(), js().)

# A case whose JSON arguments differ from its R arguments (arrays with
# dimension names, which JSON does not carry): R gets rargs, the line
# jargs.
okj <- function(.f, rargs, jargs) {
  w <- character(0)
  r <- withCallingHandlers(do.call(.f, rargs), warning = function(m) {
    w <<- c(w, conditionMessage(m))
    invokeRestart("muffleWarning")
  })
  v <- js(r)
  if (length(w)) v <- sub("\\}$", paste0(',"warnings":', arr(w), "}"), v)
  add(.f, jargs, v)
}
badj <- function(.f, rargs, jargs) {
  m <- tryCatch({
    do.call(.f, rargs)
    NULL
  }, error = conditionMessage)
  if (is.null(m)) stop("no error from ", .f, call. = FALSE)
  add(.f, jargs, paste0("!", gsub("\n", "\\n", m, fixed = TRUE)))
}

# Placement volatility and alert complexity (OTIS person-years)
pid <- c(1, 1, 1, 2, 2, 3, 3, 3, 3, 4)
pra <- c("East", "East", "Ont", "Pac", "Pac", "Que", "Ont", "Que", NA, "East")
prb <- c("East", "Ont", "Ont", "Pac", "Pra", "Que", "Que", "Ont", "Ont", "East")
ok("plcvol", ra = pra, rb = prb, id = pid)
ok("plcvol", ra = pra, rb = prb, id = pid, ord = "given")
ok("plcvol", ra = pra, rb = prb, id = list(person = pid, fy = rep(c(2019, 2020), 5)))
ok("plcvol", ra = c(1, 2, 2, 1), rb = c(1, 1, 2, 2), id = c("a", "a", "b", NA))
bad("plcvol", ra = pra, rb = prb[-1], id = pid)
bad("plcvol", ra = pra, rb = prb, id = pid[-1])
bad("plcvol", ra = c(NA, "a"), rb = c("x", NA), id = 1:2)
bad("plcvol", ra = pra, rb = prb, id = pid, ord = "x")
pfl <- data.frame(mh = c("Yes", "No", "yes ", "N", "1", "0", "TRUE", NA, "no", "Y"),
                  sr = c(0, 0, 1, 0, 1, 1, 0, 0, 2, 1),
                  sw = c(FALSE, FALSE, TRUE, FALSE, NA, FALSE, FALSE, TRUE, FALSE, TRUE))
ok("alrtcx", flags = pfl, id = pid)
ok("alrtcx", flags = pfl, id = pid, keep = c("100", "011", "101"))
ok("alrtcx", flags = cbind(c(1, 0, 1, 1), c(0, 0, 1, 0)), id = c("p", "p", "q", "q"))
ok("alrtcx", flags = pfl, id = pid, keep = character(0))
bad("alrtcx", flags = pfl, id = pid, keep = c("10", "011"))
bad("alrtcx", flags = 1:2, id = 1:2)
bad("alrtcx", flags = data.frame(a = NA, b = 1), id = 1)
otx <- data.frame(
  EndFiscalYear = rep(c(2019, 2020), each = 6),
  UniqueIndividual_ID = c(1, 1, 2, 2, 3, 3, 1, 2, 2, 3, 3, 4),
  Region_AtTimeOfPlacement = c("Ont", "Que", "Pac", "Pac", "East", "Ont", "Ont", "Que", "Pac",
                               "East", "East", NA),
  Region_MostRecentPlacement = c("Ont", "Ont", "Pac", "Pra", "East", "Que", "Que", "Que", "Pac",
                                 "Ont", "East", "Pac"),
  Gender = c("Male", "Male", "Female", "Female", "Male", "Male", "Male", "Female", "Female",
             "Male", "Male", "Male"),
  Age_Category = c("25 to 49", "25 to 49", "50+", "50+", "18 to 24", "18 to 24", "25 to 49",
                   "50+", "50+", "18 to 24", "18 to 24", "25 to 49"),
  MentalHealth_Alert = c("Yes", "No", "No", "No", "Yes", "Yes", "Yes", "No", "Yes", "No", "No", "Yes"),
  SuicideRisk_Alert = c("No", "No", "No", "Yes", "No", "Yes", "No", "No", "No", "No", "Yes", "No"),
  SuicideWatch_Alert = c("No", "No", "No", "No", "No", "No", "No", "No", "No", "No", "No", "Yes"),
  Number_Of_Placements = c(2, 2, 1, 1, 3, 3, 1, 2, 2, 1, 1, 1)
)
ok("otpyr", x = otx)
ok("otpyr", x = otx, years = 2020, ord = "given")
ok("otpyr", x = otx, keep = NULL)
ok("otpyr", x = setNames(otx, tolower(names(otx))))
otx2 <- otx
names(otx2)[1] <- "FY"
ok("otpyr", x = otx2, cols = c(year = "FY"))
bad("otpyr", x = otx2)
bad("otpyr", x = otx, cols = c(when = "FY"))
bad("otpyr", x = otx, years = 2031)
bad("otpyr", x = 1)
ok("cxyoy", x = otx)
ok("cxyoy", x = data.frame(year = c(2018, 2018, 2019, 2019, 2020), vm = c(0, 0, 3, 1, 2),
                           np = c(2, 3, 1, 1, 4)), level = 0.9)
ok("cxyoy", x = data.frame(year = c("2019-20", "2018-19", "2019-20"), vm = c(1, 2, 0), np = 1))
bad("cxyoy", x = data.frame(year = c(2018, 2019), vm = c(1, 2), np = c(0, 3)))
bad("cxyoy", x = data.frame(year = 2018, vm = 1.5, np = 2))
bad("cxyoy", x = otx, level = 1)

# Bayesian networks by enumeration
bnj <- function(cpt) {
  lapply(cpt, function(a) {
    if (is.null(dim(a))) return(a)
    list(dim = dimnames(a), p = as.vector(a))
  })
}
bnc <- list(
  burg = c(yes = 0.01, no = 0.99),
  alarm = array(c(0.95, 0.05, 0.02, 0.98), c(2, 2),
                list(alarm = c("on", "off"), burg = c("yes", "no"))),
  call = array(c(0.9, 0.1, 0.05, 0.95), c(2, 2),
               list(call = c("yes", "no"), alarm = c("on", "off")))
)
okj("bnet", list(cpt = bnc), list(cpt = bnj(bnc)))
okj("bnet", list(cpt = bnc, ev = c(call = "yes")), list(cpt = bnj(bnc), ev = c(call = "yes")))
okj("bnet", list(cpt = bnc, ev = list(call = "yes", alarm = "off")),
    list(cpt = bnj(bnc), ev = list(call = "yes", alarm = "off")))
bnc2 <- bnc
bnc2$alarm <- array(c(0.95, 0.05, 0.02, 0.98, 0.3, 0.7, 0.01, 0.99), c(2, 2, 2),
                    list(alarm = c("on", "off"), quake = c("y", "n"), burg = c("no", "yes")))
bnc2$quake <- c(n = 0.98, y = 0.02)
okj("bnet", list(cpt = bnc2, ev = c(call = "yes")), list(cpt = bnj(bnc2), ev = c(call = "yes")))
badj("bnet", list(cpt = bnc, ev = c(call = "maybe")), list(cpt = bnj(bnc), ev = c(call = "maybe")))
badj("bnet", list(cpt = bnc, ev = c(dog = "yes")), list(cpt = bnj(bnc), ev = c(dog = "yes")))
bnc3 <- bnc
bnc3$burg <- array(c(0.5, 0.5, 0.5, 0.5), c(2, 2), list(burg = c("yes", "no"), call = c("yes", "no")))
badj("bnet", list(cpt = bnc3), list(cpt = bnj(bnc3)))
bnc4 <- bnc
bnc4$burg <- c(yes = 0.2, no = 0.7)
badj("bnet", list(cpt = bnc4), list(cpt = bnj(bnc4)))
badj("bnet", list(cpt = list(a = c(0.5, 0.5))), list(cpt = list(a = c(0.5, 0.5))))
badj("bnet", list(cpt = list(a = c(x = 1.5, y = -0.5))), list(cpt = list(a = c(x = 1.5, y = -0.5))))
bnc5 <- list(a = c(x = 1, y = 0), b = array(c(0, 1, 1, 0), c(2, 2), list(b = c("u", "v"), a = c("x", "y"))))
badj("bnet", list(cpt = bnc5, ev = c(a = "y")), list(cpt = bnj(bnc5), ev = c(a = "y")))

# NIBRS tables joined
nbt <- list(
  NIBRS_incident = data.frame(INCIDENT_ID = c(10, 11, 12), agency_id = c(7, 7, 8),
                              incident_hour = c(3, NA, 22)),
  nibrs_offense.csv = data.frame(offense_id = c(100, 101, 102, 103), incident_id = c(10, 10, 11, 99),
                                 offense_code = c("13A", "23H", "13B", "90Z")),
  offense_type = data.frame(offense_code = c("13A", "13B", "23H"),
                            offense_name = c("Aggravated Assault", "Simple Assault", "All Other Larceny"),
                            crime_against = c("Person", "Person", "Property")),
  victim = data.frame(victim_id = c(1000, 1001, 1002), incident_id = c(10, 11, 13),
                      age_num = c(34, 19, NA)),
  victim_offense = data.frame(victim_id = c(1000, 1000, 1001, 1003), offense_id = c(100, 101, 102, 102)),
  offender = data.frame(offender_id = 1:3, incident_id = c(10, 10, 12)),
  arrestee = data.frame(arrestee_id = 1, incident_id = 11)
)
ok("nibjn", tabs = nbt)
ok("nibjn", tabs = nbt, unit = "incident")
ok("nibjn", tabs = nbt, unit = "victim")
ok("nibjn", tabs = nbt[-5])
nbt2 <- nbt
nbt2$nibrs_offense.csv <- data.frame(offense_id = 1:2, incident_id = c(10, 12), offense_type_id = c(2, 1))
nbt2$offense_type <- data.frame(offense_type_id = 1:2, offense_code = c("13B", "13A"),
                                offense_category_name = c("Assault", "Assault"))
ok("nibjn", tabs = nbt2[-5])
bad("nibjn", tabs = nbt[-2])
bad("nibjn", tabs = nbt, unit = "arrest")
nbt3 <- nbt
nbt3$NIBRS_incident$INCIDENT_ID <- c(10, 10, 12)
bad("nibjn", tabs = nbt3)
bad("nibjn", tabs = list(1))
nbt4 <- nbt
nbt4$offender <- data.frame(offender_id = 1)
bad("nibjn", tabs = nbt4)

# NCVS files joined
ncinc <- data.frame(
  IDHH = c("h1", "h1", "h2", "h3"), IDPER = c("p1", "p2", "p3", "p9"),
  YEARQ = c("2016.1", "2016.1", "2016.2", "2017.1"), WGTVICCY = c(1000, 1200.5, 800, 950),
  V4016 = c(1, 12, 997, 3), V4017 = c("(2) No", "(2) No", "(2) No", "(1) Yes"),
  V4018 = c(1, 1, 1, 1), V4019 = c(2, 2, 8, 2), SERIES_IWEIGHT = c(500, 600, 400, 475)
)
ncper <- data.frame(IDHH = c("h1", "h1", "h2", "h4"), IDPER = c("p1", "p2", "p3", "p4"),
                    YEARQ = c(2016.1, 2016.1, 2016.2, 2016.2), WGTPERCY = c(1500, 1600, 1100, 900),
                    sex = c("(1) Male", "(2) Female", "(1) Male", "(2) Female"))
nchh <- data.frame(IDHH = c("h1", "h2", "h4"), YEARQ = c("(2016.1)", "2016.2", "2016.2"),
                   WGTHHCY = c(2000, 1800, 1700), V2026 = c(14, 5, NA))
ok("ncvjn", inc = ncinc)
ok("ncvjn", inc = ncinc, per = ncper, hh = nchh)
ok("ncvjn", inc = ncinc, per = ncper, hh = nchh, unit = "person", cap = 6)
ok("ncvjn", inc = ncinc, hh = nchh, unit = "household")
bad("ncvjn", inc = ncinc, unit = "person")
bad("ncvjn", inc = ncinc[-4], per = ncper)
bad("ncvjn", inc = ncinc, cap = 5)
bad("ncvjn", inc = 1)

# Counts with a random intercept per cluster, and the OTIS analyses
set.seed(7)
cmg <- rep(letters[1:6], each = 8)
cmx <- data.frame(t = rbinom(48, 1, 0.4), age = sample(c("18 to 24", "25 to 49", "50+"), 48, TRUE),
                  male = sample(c(TRUE, FALSE), 48, TRUE))
cmu <- rnorm(6, 0, 0.5)[match(cmg, letters[1:6])]
cmy <- rnbinom(48, size = 2, mu = exp(0.2 + 0.5 * cmx$t + cmu))
ok("cntmix", y = cmy, x = cmx, grp = cmg)
ok("cntmix", y = cmy, x = cmx, grp = cmg, fam = "poisson", level = 0.9)
ok("cntmix", y = cmy, x = cmx[c("t")], grp = cmg, w = rep(c(1, 2), 24), expo = rep(c(1, 1.5, 2), 16))
ok("cntmix", y = cmy, x = cbind(cmx$t, 1 - cmx$t), grp = cmg)
ok("cntmix", y = cmy * cmx$t, x = cmx["t"], grp = cmg, fam = "poisson")
bad("cntmix", y = cmy, x = cmx, grp = rep(1, 48))
bad("cntmix", y = 0 * cmy, x = cmx, grp = cmg)
bad("cntmix", y = cmy + 0.5, x = cmx, grp = cmg)
bad("cntmix", y = cmy, x = cmx[-1, ], grp = cmg)
set.seed(11)
cxn <- 160
cxd <- data.frame(year = rep(c(2019, 2020), each = cxn / 2),
                  gender = sample(c("Male", "Female"), cxn, TRUE, c(0.8, 0.2)),
                  age = sample(c("18 to 24", "25 to 49", "50+"), cxn, TRUE),
                  rc = sample(c("Ont", "Que", "Pac", "Ont + Que"), cxn, TRUE))
cxd$cx <- rbinom(cxn, 1, plogis(-1 + 0.5 * (cxd$age == "18 to 24")))
cxre <- c(Ont = -0.8, Que = 0.5, Pac = 1, "Ont + Que" = 0)
cxd$vm <- rnbinom(cxn, size = 3, mu = exp(-0.3 + 0.4 * cxd$cx + cxre[cxd$rc]))
cxd$np <- 1 + rpois(cxn, 1)
ok("cxvol", x = cxd)
ok("cxvol", x = cxd, by = "year", fam = "poisson")
ok("cxvol", x = cxd, yterm = FALSE)
bad("cxvol", x = cxd[cxd$year == 2019, ])
bad("cxvol", x = transform(cxd, cx = 1))
ok("cxyoy", x = cxd)
ok("cxdml", x = cxd, ntree = 50, seed = 3)
ok("cxdml", x = cxd, by = "year", lrn = "lasso", nfold = 2)
bad("cxdml", x = cxd, nfold = 100)

# Learners compared on held-out cases
set.seed(5)
lcx <- data.frame(a = round(rnorm(60), 3), b = round(rnorm(60), 3), c = rbinom(60, 1, 0.5))
lcy <- rbinom(60, 1, plogis(-0.3 + 1.2 * lcx$a - 0.8 * lcx$c))
ok("lrncmp", x = lcx, y = lcy, lrns = "glm")
ok("lrncmp", x = as.matrix(lcx), y = lcy, lrns = c("glm", "lasso"), cw = c(1, 2), seed = 9, cut = 0.4)
ok("lrncmp", x = lcx, y = lcy, lrns = c(f = "forest"), test = rep(c(TRUE, FALSE, FALSE), 20),
   fold = rep(1:4, 10))
bad("lrncmp", x = lcx, y = lcy, lrns = "tree")
bad("lrncmp", x = lcx, y = rep(1, 60))
bad("lrncmp", x = lcx, y = lcy, cut = 1)
bad("lrncmp", x = lcx, y = lcy, test = 0.99)
bad("lrncmp", x = lcx, y = lcy, lrns = "glm", test = rep(c(TRUE, FALSE, FALSE), 20), fold = rep(2:3, 20))
