# Refusals of bad input across the package: each call names what is wrong
# with its argument (messages from the R checks and from the kernels).

test_that("cnfprd refuses what it cannot calibrate", {
  pc <- c(1, 2, 3, 4, 5, 6)
  yc <- c(1.5, 2.5, 2.5, 4.5, 5.5, 5.5)
  P <- cbind(a = c(0.7, 0.2, 0.6, 0.1), b = c(0.3, 0.8, 0.4, 0.9))
  expect_error(
    cnfprd(pc, c(1, NA, 3, 4, 5, 6), 1),
    "`ycal` must have no missing values.", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, NaN),
    "`pnew` must be finite numbers.", fixed = TRUE
  )
  expect_error(
    cnfprd(P, c("a", "b", "a", "b"), cbind(0.5, 0.2, 0.3)),
    "`pnew` must be a matrix with the 2 columns o", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, cbind(1, 2)),
    "`pnew` must be a vector without `fold`.", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, cbind(1, 2), fold = 1:2),
    "`fold` must have one value per calibration r", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, cbind(1, 2, 3), fold = rep(1:2, 3)),
    "`pnew` must be a matrix with one column per", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, 1, newgrp = "a"),
    "`newgrp` needs `grp`.", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, 1, grp = c("a", "b"), newgrp = "a"),
    "`grp` must have one value per calibration ro", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, 1, grp = rep("a", 6), newgrp = c("a", "a")),
    "`newgrp` must have one value per new row, 1,", fixed = TRUE
  )
  expect_error(
    cnfprd(unname(P), c("a", "b", "a", "b"), P),
    "`pcal` must name its columns by class, each", fixed = TRUE
  )
  expect_error(
    cnfprd(P, c("a", "b", "a", "b"), P[, 2:1]),
    "`pnew` must have the columns of `pcal`, in t", fixed = TRUE
  )
  expect_error(
    cnfprd(pc, yc, c(1, 2), ynew = 1),
    "`ynew` must have one value per new row, 2, n", fixed = TRUE
  )
  expect_error(
    cnfprd(P, c("a", "b", "a", "b"), P, ynew = c("a", "b", "c", "a")),
    "`ynew` holds a class that is not a column.", fixed = TRUE
  )
})

test_that("lrprd refuses a kept model that does not hold together", {
  set.seed(5)
  x <- matrix(round(rnorm(180), 3), 60)
  yc <- ifelse(x[, 1] - x[, 2] > 0, "a", "b")
  yr <- round(x[, 1] + 2 * (x[, 3] > 0), 3)
  mk <- function(f) lrmdl(lrmdl(f))$mdl
  ct <- mk(cartr(x, yc))
  bs <- mk(sgbst(x, yc, ntree = 3))
  sv <- mk(svmfit(x, yc))
  ml <- mk(suppressWarnings(mlpfit(x, yr, size = 2)))
  pq <- mk(poltr(x, yr, rbinom(60, 1, 0.5), m1 = 0, m0 = 0, ps = 0.5))
  expect_error(
    lrprd(modifyList(ct, list(p = c(3, 3))), x),
    "`mdl$p` must be one whole number.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ct, list(nm = "a")), x),
    "`mdl$nm` must name the 3 columns.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ct, list(rgt = 1)), x),
    "`mdl$rgt` must have 5 values.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ct, list(lev = 1)), x),
    "`mdl$lev` must be texts.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ct, list(cp = -1)), x),
    "`mdl$cp` must not be negative.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ct, list(var = integer())), x),
    "`mdl$var` must have a value per node.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(bs, list(fam = "nope")), x),
    "`mdl$fam` must be one of \"binomial\", \"gaussi", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(bs, list(lev = "a")), x),
    "`mdl$lev` must name two classes.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(bs, list(ntree = c(1, 2))), x),
    "`mdl$ntree` must be one whole number.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(bs, list(off = c(0, 1, 2))), x),
    "`mdl$ntree` must be whole numbers from 0 to", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(bs, list(off = c(0, 0, length(bs$var)))), x),
    "`mdl$ntree` must be whole numbers from 0 to", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(sv, list(gamma = 0)), x),
    "`mdl$gamma` must be positive.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(sv, list(coef = numeric())), x),
    "`mdl$coef` must have a support vector.", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(ml, list(fam = "nope")), x),
    "`mdl$fam` must be \"gaussian\" or \"binomial\".", fixed = TRUE
  )
  expect_error(
    lrprd(modifyList(pq, list(var = integer())), x),
    "`mdl$var` must have a value per node.", fixed = TRUE
  )
})

test_that("the learners and fits refuse bad input", {
  set.seed(3)
  x <- matrix(round(runif(60), 3), 30)
  y <- round(x[, 1] * 3 + rnorm(30), 3)
  expect_error(
    gamfit(x, y[1:5]),
    "`y` must have one value per row of `x`, 30.", fixed = TRUE
  )
  expect_error(
    gamfit(x, y, fam = "poisson"),
    "`y` must be counts, whole numbers from 0.", fixed = TRUE
  )
  expect_error(
    gamfit(x, y, w = 1:3),
    "`w` must have one value per row of `x`, 30.", fixed = TRUE
  )
  expect_error(
    gamfit(x[1:3, ], y[1:3], nseg = 20),
    "column `x1` has fewer than four distinct val", fixed = TRUE
  )
  expect_error(
    gaopt(function(v) c(1, 2), nv = 2, type = "real", lo = 0, hi = 1,
        maxgen = 2),
    "`lo` and `hi` must have one bound per gene,", fixed = TRUE
  )
  expect_error(
    gasel(letters, y),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    gform(letters[1:4], c(0, 1, 0, 1), x = 1:4),
    "`y` must be numbers.", fixed = TRUE
  )
  expect_error(
    gform(1:4, c(0, 1, 2, 1), x = 1:4),
    "`d` must be 0 and 1, with both arms present.", fixed = TRUE
  )
  expect_error(
    gform(c(1, 2, Inf, 4), c(0, 1, 0, 1), x = 1:4),
    "`y` and `x` must be finite.", fixed = TRUE
  )
  expect_error(
    glsmch(2, 1, 1, 1, level = 2),
    "`level` must be one number strictly between", fixed = TRUE
  )
  expect_error(
    gpdmle(rep(3, 40), type = "gev"),
    "`x` is constant.", fixed = TRUE
  )
  expect_error(
    gpdmle(rnorm(50), rp = 0.5),
    "`u` is needed with type gpd.", fixed = TRUE
  )
  expect_error(
    hapmp(c(1, 2), c(3, 4, 5)),
    "`x` and `n` must have one length, or length", fixed = TRUE
  )
  expect_error(
    howprf(numeric()),
    "there are no events: give `from` and `to`.", fixed = TRUE
  )
  expect_error(
    howprf(c(1, Inf)),
    "`time` must be finite.", fixed = TRUE
  )
  expect_error(
    hwex(integer()),
    "`geno` must be a data frame with columns loc", fixed = TRUE
  )
  expect_error(
    hwfc(rnorm(24), per = 4, trend = NA),
    "`trend` must be TRUE or FALSE.", fixed = TRUE
  )
  expect_error(
    itsreg(rnorm(10), t = 1:10, at = 5, expo = 1:3),
    "`expo` and `cexpo` go with \"poisson\" and \"qu", fixed = TRUE
  )
  expect_error(
    jackcl(matrix(1, 2, 3), mu = 1, c = 1),
    "`rt` must be a square matrix.", fixed = TRUE
  )
  expect_error(
    jackcl(matrix(c(0, 0, 1, 0), 2), mu = c(1, 1), c = 1),
    "the rows of `rt` must sum to 1 (a closed net", fixed = TRUE
  )
  expect_error(
    knnfit(x, y[1:5]),
    "`y` must have one value per row of `x`, 30.", fixed = TRUE
  )
  expect_error(
    knnsm(letters, y),
    "`x` must be a numeric vector or matrix.", fixed = TRUE
  )
  expect_error(
    krrfit(letters, y),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    ldafit(x[1:2, ], c("a", "b")),
    "`x` needs more rows than classes.", fixed = TRUE
  )
  expect_error(
    lrperf(rnorm(5), rnorm(5), level = 2),
    "`same` must be positive finite numbers, at l", fixed = TRUE
  )
  expect_error(
    marsfit(letters, y),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    mtord(file = tempfile()),
    "`file` must be the path of a file that exist", fixed = TRUE
  )
  expect_error(
    mxlgt(c(1, NA, 2), cbind(1:3)),
    "`y` must have no missing values.", fixed = TRUE
  )
  expect_error(
    nbmix(c(1.5, 2, 3, 4), k = 2),
    "`y` must be whole numbers from 0.", fixed = TRUE
  )
  expect_error(
    nbmix(rpois(20, 3), k = 2, maxit = 0),
    "`maxit` must be one whole number from 1.", fixed = TRUE
  )
  expect_error(
    ncntst(list(1), list(1), level = 2),
    "`mix` must be a data frame with columns locu", fixed = TRUE
  )
  expect_error(
    frstat(1, same = c(1, Inf), diff = 1:2),
    "`same` must be finite, with no missing value", fixed = TRUE
  )
})

test_that("more refusals of bad input", {
  set.seed(4)
  x2 <- matrix(rnorm(40), 20)
  expect_error(
    nstlgt(c(1, NA, 2), cbind(1:3)),
    "`y` must have no missing values.", fixed = TRUE
  )
  expect_error(
    nstlgt(rep(1:3, 5), cbind(rnorm(15)), nest = 1),
    "`nest` must be a list of category labels.", fixed = TRUE
  )
  expect_error(
    pexcs(1:3, 1:2),
    "`n` must have one value per value of `x`, 3.", fixed = TRUE
  )
  expect_error(
    pexcs(c(2, 3), c(10, 10), pstar = 1:3),
    "`pstar` must be between 0 and 1.", fixed = TRUE
  )
  expect_error(
    pldalr(matrix(c(1, Inf), 1), matrix(1, 1, 2)),
    "`vq` must hold finite numbers.", fixed = TRUE
  )
  expect_error(
    pmeta(1:3, rep(1, 3), lab = "a"),
    "`lab` must have one label per study.", fixed = TRUE
  )
  expect_error(
    pngrd(c("a", "b")),
    "`file` must be one path.", fixed = TRUE
  )
  expect_error(
    pngrd(tempfile()),
    "does not exist", fixed = TRUE
  )
  expect_error(
    pnmrd(c("a", "b")),
    "`file` must be one path.", fixed = TRUE
  )
  expect_error(
    pnmrd(tempfile()),
    "does not exist", fixed = TRUE
  )
  expect_error(
    polval(1:4, c(0, 1, 2, 1), pol = c(0, 1, 0, 1)),
    "`d` must be 0 or 1.", fixed = TRUE
  )
  expect_error(
    polval(1:4, c(0, 1), pol = c(0, 1, 0, 1)),
    "`d` must have one value or one per observati", fixed = TRUE
  )
  expect_error(
    prxaud(x2, cbind(1:20, 1:20)),
    "`y` must be 0 or 1, one row per case, 20.", fixed = TRUE
  )
  expect_error(
    prxaud(letters[1:20], rep(0:1, 10)),
    "`x` must be numbers (a numeric matrix or dat", fixed = TRUE
  )
  expect_error(
    prxaud(cbind(x2[, 1], Inf), rep(0:1, 10)),
    "`x` must be finite.", fixed = TRUE
  )
  expect_error(
    ptintv(1, 1, 1, fu = 0),
    "`fu` must be positive.", fixed = TRUE
  )
  expect_error(
    ptintv(1, 1, 1, wc = 0),
    "`wc` must be positive.", fixed = TRUE
  )
  expect_error(
    ptintv(1, 1, 1, slen = 0),
    "`slen` must be positive.", fixed = TRUE
  )
  expect_error(
    ptintv(1:2, 1:3, 1),
    "the arguments must have lengths that recycle", fixed = TRUE
  )
  expect_error(
    ptstaf(10, 1, plen = 0),
    "`plen` must be positive.", fixed = TRUE
  )
  expect_error(
    qsamp(numeric()),
    "`at` must have at least one value.", fixed = TRUE
  )
  expect_error(
    rcalib(c(0.2, 0.8, 0.5, 0.4), c(0, 1, 1, 0), newscore = 1.5,
        method = "beta"),
    "`newscore` must be strictly between 0 and 1", fixed = TRUE
  )
  expect_error(
    roemer(numeric()),
    "`y` must have at least one value.", fixed = TRUE
  )
  expect_error(
    rsfor(1:3, c(0, 1), cbind(1:3)),
    "`time` and `event` (0 or 1) must have one va", fixed = TRUE
  )
  expect_error(
    rspfit(letters, 1:26),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    rtpct(numeric()),
    "`x` must have at least one value.", fixed = TRUE
  )
  expect_error(
    runtst(c(1, Inf, 2)),
    "`x` must be finite.", fixed = TRUE
  )
  expect_error(
    safbc(1, 1, 0.05, 10, proj = c("a", "b")),
    "`proj` must name each project, 1.", fixed = TRUE
  )
  expect_error(
    sndcmp(c(1, Inf, 2, 3, 4, 5, 6, 7, 8), per = 2),
    "`y` must be finite, with no missing values.", fixed = TRUE
  )
  expect_error(
    spfprd(1, 1, obs = 1:2, proj = 1),
    "`proj` must be TRUE or FALSE.", fixed = TRUE
  )
  expect_error(
    spgrm(c(1, Inf)),
    "`x` must be finite, with no missing values.", fixed = TRUE
  )
  expect_error(
    spgrm(rnorm(100), rate = 10, wlen = 0.1),
    "`wlen` must span at least 2 samples.", fixed = TRUE
  )
  expect_error(
    spgrm(rnorm(100), rate = 10, wlen = 1, step = 0.01),
    "`step` must span at least 1 sample.", fixed = TRUE
  )
  expect_error(
    srfac(8, 1, 1, 1, cover = 0),
    "`cover` must be positive.", fixed = TRUE
  )
  expect_error(
    ssinf(letters, 1:26),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    sslr(1, matrix(1, 2, 2)),
    "`es` must have 1 columns.", fixed = TRUE
  )
  expect_error(
    svrfit(letters, 1:26),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    svyrat(1:3, 1:3, level = 2),
    "`level` must be between 0 and 1.", fixed = TRUE
  )
  expect_error(
    svyrat(c(1, 2, Inf), 1:3),
    "`y` and `x` must be finite.", fixed = TRUE
  )
  expect_error(
    svyrat(1:3, 1:2),
    "`x` must have one value per `y`, 3.", fixed = TRUE
  )
  expect_error(
    svyrat(1, 1),
    "`y` must have at least two values.", fixed = TRUE
  )
  expect_error(
    tfarim(rnorm(30), level = 1),
    "`level` must be below 1.", fixed = TRUE
  )
  expect_error(
    tpsurf(runif(5000), runif(5000), runif(5000)),
    "at most 4000 points.", fixed = TRUE
  )
  expect_error(
    trfgr(1:3, year = 1:2),
    "`year` must have one value per volume, 3.", fixed = TRUE
  )
  expect_error(
    trfx(),
    "give `aadt` and `len` (sections) or `tev` (i", fixed = TRUE
  )
  expect_error(
    ttcpet(1, 1, 1, 0.1, tout = 1:3, tin = 1),
    "`tin` must have one value per value of `tout", fixed = TRUE
  )
  expect_error(
    vadrm(c(1, Inf), rate = 10),
    "`x` must be finite, with no missing values.", fixed = TRUE
  )
  expect_error(
    vadrm(rnorm(100), rate = 10, wlen = 0.01),
    "`wlen` and `step` must span a sample.", fixed = TRUE
  )
  expect_error(
    xgbst(x2, 1:3),
    "`y` must have one value per row of `x`, 20.", fixed = TRUE
  )
  expect_error(
    zicnt(rpois(20, 2), maxit = 0),
    "`maxit` must be one whole number from 1.", fixed = TRUE
  )
  expect_error(
    cpelt(c(1, 2, 3), minseg = 5),
    "`minseg` must be between 1 and 3.", fixed = TRUE
  )
  expect_error(
    ebsafe(1:3, 1:2),
    "`pred` must have one value per value of `obs", fixed = TRUE
  )
  expect_error(
    enfal(c(0, 0)),
    "`w` must have a positive total.", fixed = TRUE
  )
  expect_error(
    erlpri(c(0, 0), 1, 1),
    "`lam` must have a positive total.", fixed = TRUE
  )
  expect_error(
    evfac(c(0.1, 0.2), y = c(Inf, 1)),
    "give one of `p` and `y`.", fixed = TRUE
  )
  expect_error(
    fmreg(matrix(0, 5000, 5000), matrix(0, 5000, 5000)),
    "the images are too large (side above 4096).", fixed = TRUE
  )
  expect_error(
    cldfr("a", 1),
    "`x` must be a finite numeric matrix.", fixed = TRUE
  )
  expect_error(
    clgt(1:3, "y"),
    "`data` must be a data frame..", fixed = TRUE
  )
  expect_error(
    cepnm(c(1, Inf, 3)),
    "`x` must be a numeric matrix of frames by di", fixed = TRUE
  )
  expect_error(
    detcrv(numeric(), 1),
    "`same` must have at least one value.", fixed = TRUE
  )
  expect_error(
    detcrv(c(1, Inf), 1),
    "`same` must be finite, with no missing value", fixed = TRUE
  )
  expect_error(
    dnnfit(x2, rep("a", 20), fam = "binomial"),
    "`y` is constant.", fixed = TRUE
  )
  expect_error(
    dtamet(1, 1, 1, 1, level = 2),
    "`level` must be one number strictly between", fixed = TRUE
  )
  expect_error(
    adlas(letters, 1:26),
    "`x` must be numeric.", fixed = TRUE
  )
  expect_error(
    bnet(list(a = c(x = 0.5, y = 0.5)), ev = 1),
    "`ev` must be a named list or vector from nod", fixed = TRUE
  )
})

test_that("the learners refuse settings they cannot use", {
  set.seed(6)
  x3 <- matrix(rnorm(60), 20)
  yk <- rep(c("a", "b"), 10)
  expect_error(
    knnfit(x3, yk, k = 50),
    "`k` must be between 1 and 19.", fixed = TRUE
  )
  expect_error(
    knnfit(x3, yk, k = 1.5),
    "`k` must be a whole number.", fixed = TRUE
  )
  expect_error(
    knnfit(x3, yk, task = "nope"),
    "`task` must be \"class\" or \"numeric\".", fixed = TRUE
  )
  expect_error(
    ldafit(x3, yk, prior = c(0.5, 0.6)),
    "`prior` must be positive and sum to 1.", fixed = TRUE
  )
  ldafit(x3[1:5, ], c("a", "a", "a", "a", "b"))
  expect_error(
    nbfit(x3, yk, prior = c(0.2, 0.2)),
    "`prior` must be positive and sum to 1.", fixed = TRUE
  )
  expect_error(
    nbfit(x3[1:3, ], c("a", "b", "b")),
    "class a has one row.", fixed = TRUE
  )
  expect_error(
    nbfit(cbind(rep(1, 20), rnorm(20)), yk),
    "column `x1` is constant in class a.", fixed = TRUE
  )
  expect_error(
    qrfor(x3[1, , drop = FALSE], 1),
    "`x` must have at least two rows.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, 1:3),
    "`y` must have one value per row of `x`, 20.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, rnorm(20), tau = 1),
    "`tau` must be strictly between 0 and 1.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, rnorm(20), mtry = 10),
    "`mtry` must be at most the 3 columns of `x`.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, rnorm(20), frac = 0),
    "`frac` must be above 0.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, rnorm(20), frac = 0.01),
    "`frac` leaves too few rows in a bag.", fixed = TRUE
  )
  expect_error(
    qrfor(x3, rnorm(20), w = rep(-1, 20)),
    "`w` must be 20 positive finite numbers.", fixed = TRUE
  )
  expect_error(
    lossim(nind = 10, nobj = 3, ndim = 3),
    "`ndim` must be below `nobj`.", fixed = TRUE
  )
  expect_error(
    grvty(1:2, 1:2, cost = matrix(1, 3, 3)),
    "`cost` must be 2 by 2 (origins by destinatio", fixed = TRUE
  )
  expect_error(
    grvty(1:2, c(-1, 2), cost = matrix(1, 2, 2)),
    "`d` must hold attractions from 0.", fixed = TRUE
  )
  expect_error(
    grvty(1:2, 1:2, cost = matrix(-1, 2, 2)),
    "`par` must be one decay parameter from 0.", fixed = TRUE
  )
  expect_error(
    grfsim(1:3, 1:3, c(1, 2, 3), at = cbind(1, 1), vgm = list(model = "exp",
        psill = 1, range = 1), krig = TRUE),
    "`vgm` must be a vgfit() result or a list wit", fixed = TRUE
  )
  expect_error(
    mgwreg(rnorm(3), cbind(1:3, 2:4), u = 1:3, v = 1:3),
    "at least 6 observations are needed for 3 col", fixed = TRUE
  )
  expect_error(
    mgwreg(rnorm(20), cbind(1:20, 2 * (1:20)), u = runif(20), v = runif(20)),
    "the columns of `x` are collinear.", fixed = TRUE
  )
})

test_that("kernel refusals of learners, splines and scaling", {
  set.seed(7)
  x4 <- matrix(rnorm(80), 40)
  expect_error(
    rspfit(x4[, 1], rnorm(40), level = 2),
    "`level` must be one number from 0 to 1.", fixed = TRUE
  )
  expect_error(
    rspfit(x4, rnorm(40), knots = list(1)),
    "`knots` must be a list of 2 vectors of knots", fixed = TRUE
  )
  expect_error(
    spcorr(runif(20), runif(20), v = c(1, rep(0, 19)), stat = "g"),
    "`stat` must be one of: moran geary getis.", fixed = TRUE
  )
  expect_error(
    ssinf(x4, rnorm(40), crit = "nope"),
    "`crit` must be one of \"aic\", \"bic\", not \"nop", fixed = TRUE
  )
  expect_error(
    ssinf(x4, rnorm(40), level = 2),
    "`level` must be one number from 0 to 1.", fixed = TRUE
  )
  expect_error(
    svmkr(x4, rep(1, 40)),
    "`y` is constant.", fixed = TRUE
  )
  svmkr(x4, c(rep("a", 39), "b"))
  expect_error(
    indscl(list(matrix(c(0, 1, NA, 0), 2), matrix(c(0, 1, 1, 0),
        2))),
    "`D` must hold finite numbers with no missing", fixed = TRUE
  )
  expect_error(
    indscl(list(as.matrix(dist(1:3)), as.matrix(dist(1:3))), ndim = 3),
    "the mean scalar products have fewer than `nd", fixed = TRUE
  )
  expect_error(
    tvtspl(10, frac = c(0, 0.5, 0.5)),
    "`frac` must be three shares, the first posit", fixed = TRUE
  )
  expect_error(
    tvtspl(10, strata = 1:3),
    "`strata` must have one value per row, 10, no", fixed = TRUE
  )
  expect_error(
    xgbst(x4, rnorm(40), eta = 2),
    "`eta` must be between 0 and 1.", fixed = TRUE
  )
  expect_error(
    xgbst(x4, rnorm(40), depth = 50),
    "`depth` must be between 1 and 20.", fixed = TRUE
  )
  expect_error(
    shpnr(cbind(1:3, 1:3), lim = c(1, 0)),
    "`z` must have two columns and three rows, `l", fixed = TRUE
  )
  expect_error(
    tfarim(rnorm(30), x = cbind(rnorm(30)), tf = cbind(1, 1, 99)),
    "`tf` must hold whole numbers from 0 below th", fixed = TRUE
  )
  expect_error(
    tfarim(rnorm(30), x = cbind(rnorm(20)), tf = cbind(0, 0, 0)),
    "`x` must have a row per value of `y` (30).", fixed = TRUE
  )
  expect_error(
    clgt(data.frame(y = c(1, 0, 1, 0), a = 1:4, case = c(1, 1, 2,
        2)), "y", "a", "case", level = 2),
    "`level` must be one number from 0 to 1.", fixed = TRUE
  )
})

test_that("refusals of the data-frame front ends", {
  set.seed(8)
  dd <- data.frame(y = rnorm(30), d = rep(0:1, 15), s = rep(0:1,
      each = 15), x = rnorm(30), g = letters[1:30])
  expect_error(
    trnsp(dd, "y", "d", "s", "x", trim = 0.6),
    "`trim` must be below 0.5.", fixed = TRUE
  )
  expect_error(
    trnsp(dd, NULL, "d", "s", "x"),
    "`y` must name columns of `data`, got NULL.", fixed = TRUE
  )
  expect_error(
    trnsp(dd, 1, "d", "s", "x"),
    "`y` must name columns of `data`.", fixed = TRUE
  )
  expect_error(
    trnsp(dd, c("y", "x"), "d", "s", "x"),
    "`y` must name 1 column(s).", fixed = TRUE
  )
  expect_error(
    trnsp(dd, "g", "d", "s", "x"),
    "column `g` must be numeric, got character.", fixed = TRUE
  )
  expect_error(
    trnsp(transform(dd, d = 2), "y", "d", "s", "x"),
    "column `d` must hold 0 or 1 in the trial.", fixed = TRUE
  )
  expect_error(
    mipmm(dd, NULL, "x"),
    "`y` must name columns of `data`, got NULL.", fixed = TRUE
  )
  expect_error(
    mipmm(dd, 1, "x"),
    "`y` must name columns of `data`.", fixed = TRUE
  )
  expect_error(
    mipmm(dd, "zz", "x"),
    "`y` names columns not in `data`: zz.", fixed = TRUE
  )
  expect_error(
    mipmm(dd, c("y", "y"), "x"),
    "`y` names a column twice.", fixed = TRUE
  )
  expect_error(
    mipmm(dd, "g", "x"),
    "column `g` must be numeric, got character.", fixed = TRUE
  )
  expect_error(
    mnlogt(dd, "d", "g"),
    "column `g` has missing values.", fixed = TRUE
  )
  expect_error(
    mnlogt(cbind(dd, x2 = dd$x)[, c("y", "d", "x", "x")], "d", c("x",
        "x")),
    "`x` names a column twice.", fixed = TRUE
  )
  expect_error(
    coxphr(1:4, c(1, 0, 1, 1), x = data.frame(a = c(1, 2, Inf, 4))),
    "column `a` of `x` must be finite.", fixed = TRUE
  )
  expect_error(
    coxphr(1:4, c(1, 0, 1, 1), x = data.frame(a = I(list(1, 2, 3,
        4)))),
    "column `a` of `x` must be numbers, text, log", fixed = TRUE
  )
  expect_error(
    coxphr(1:4, c(1, 0, 1, 1), x = list(a = 1:4, b = 1:3)),
    "`x` must be columns of one length.", fixed = TRUE
  )
  expect_error(
    cpelt(rnorm(10), minseg = 20),
    "`minseg` must be between 1 and 10.", fixed = TRUE
  )
  expect_error(
    etsfit(rnorm(20), level = 1),
    "`level` must be below 1.", fixed = TRUE
  )
  expect_error(
    evfac(c(0.1, 0.2, 0.3), y = matrix(NA, 2, 2)),
    "give one of `p` and `y`.", fixed = TRUE
  )
  expect_error(
    otpyr(data.frame(a = 1:2)),
    "the table has no column `EndFiscalYear`; it", fixed = TRUE
  )
  expect_error(
    gelbd(numeric(), 1),
    "`y` must have at least one value.", fixed = TRUE
  )
  expect_error(
    hwex(data.frame(locus = character(), a1 = character(), a2 = character())),
    "`geno` must have at least one genotype.", fixed = TRUE
  )
  expect_error(
    betaw(data.frame(), dose = matrix(1, 1, 1)),
    "give exactly one of `cnt` and `dose`.", fixed = TRUE
  )
  expect_error(
    locqt(data.frame(a = "x")),
    "`area` as a data frame must hold numeric col", fixed = TRUE
  )
  scrlr(1, same = rep(1, 5), diff = rnorm(5))
  expect_error(
    cfrst(rnorm(20), rep(0:1, 10), matrix(rnorm(40), 20), imb = 0.6),
    "`imb` must be at least 0 and below 0.5.", fixed = TRUE
  )
  expect_error(
    cfrst(rnorm(20), rep(0:1, 10), matrix(rnorm(40), 20), trim = 0.6),
    "`trim` must be at least 0 and below 0.5.", fixed = TRUE
  )
  dagcol("a", "b", maxk = 0)
  expect_error(
    medpth(numeric(), 1, 1),
    "`y` must have at least one value.", fixed = TRUE
  )
  expect_error(
    lnnidx(1, 1, seg = 1),
    "`seg` must be a data frame or a list of vert", fixed = TRUE
  )
})

test_that("the queue designs and simulations refuse bad settings", {
  expect_error(
    qdes(lbar = 20, ra = 0, mu = 2, s = 12, svc = list(d = c("exp",
        "gamma")), nrec = 24, ncyc = 2, nwarm = 0, nrep = 1),
    "`svc$d` must be one law name.", fixed = TRUE
  )
  expect_error(
    qdes(lbar = 20, ra = 0, mu = 2, s = 12, svc = TRUE, nrec = 24,
        ncyc = 2, nwarm = 0, nrep = 1),
    "`svc` must be NULL, a law name, a list or du", fixed = TRUE
  )
  expect_error(
    qdes(lbar = 20, ra = 0, mu = 2, s = 12, cyc = 24, plen = 5, nrec = 24,
        ncyc = 2, nwarm = 0, nrep = 1),
    "`plen` must divide the cycle `cyc` into whol", fixed = TRUE
  )
  expect_error(
    qdes(lbar = 20, ra = 0, mu = 2, s = 12, cyc = 24, plen = 1, nrec = 25,
        ncyc = 2, nwarm = 0, nrep = 1),
    "`nrec` must be a multiple of the periods, at", fixed = TRUE
  )
  expect_error(
    qdesv(lbar = 5, ra = 0, mu = 1, s = 6, cv2 = numeric(), cyc = 50,
        nrec = 10, ncyc = 2, nwarm = 0, nrep = 1),
    "`nrec` must be a multiple of the periods, at", fixed = TRUE
  )
  expect_error(
    qdesv(lbar = 5, ra = 0, mu = 1, s = 6, cv2 = 0.1, law = "exp",
        cyc = 50, nrec = 10, ncyc = 2, nwarm = 0, nrep = 1),
    "`nrec` must be a multiple of the periods, at", fixed = TRUE
  )
  expect_error(
    erlstf(10, 1, 0.2, lag = "nope"),
    "`lag` must be one of \"none\", \"mean\", \"max\",", fixed = TRUE
  )
  expect_error(
    erlcyc(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, rules = character()),
    "`rules` must name one rule at least.", fixed = TRUE
  )
  expect_error(
    erlcyc(lbar = 20, ra = 0.8, mu = 1e-09, tgt = 1e-09, rules = "savg"),
    "no number of servers up to 1e6 meets the tar", fixed = TRUE
  )
  expect_error(
    losjnt(matrix(c(1:3, 3:1, 2, 1, 3), 3), grp = c(0, 1, 1)),
    "`grp` must hold group numbers from 1 or NA.", fixed = TRUE
  )
  expect_error(
    tvtspl(10, frac = c(-1, 1, 1)),
    "`frac` must be at least 0.", fixed = TRUE
  )
})

test_that("predictions refuse a kept model that does not hold together", {
  set.seed(10)
  x5 <- matrix(rnorm(60), 30)
  y5 <- rep(c("a", "b"), 15)
  f1 <- knnfit(x5, y5)
  f1$mdl$k <- 99
  expect_error(
    predict(f1, x5),
    "`mdl`: `x`, `y`, `ctr`, `scl`, `k` and `K` d", fixed = TRUE
  )
  expect_error(
    predict(knnfit(x5, y5), matrix("a", 2, 2)),
    "`newx` must be a numeric matrix with the 2 c", fixed = TRUE
  )
  f2 <- ldafit(x5, y5)
  f2$mdl$prior <- 1
  expect_error(
    predict(f2, x5),
    "`mdl`: `means`, `ch` and `prior` do not matc", fixed = TRUE
  )
  expect_error(
    predict(ldafit(x5, y5), matrix("a", 2, 2)),
    "`newx` must be a numeric matrix with the 2 c", fixed = TRUE
  )
  f3 <- nbfit(x5, y5)
  f3$mdl$prior <- c(1, 1, 1)
  expect_error(
    predict(f3, x5),
    "`mdl`: `ncat`, `tab` and `prior` do not matc", fixed = TRUE
  )
  expect_error(
    predict(nbfit(x5, y5), matrix("a", 2, 2)),
    "`newx` must be a numeric matrix with the 2 c", fixed = TRUE
  )
  xg <- matrix(rnorm(120), 60)
  f4 <- gamfit(xg, rnorm(60))
  f4$mdl$nseg <- 99
  expect_error(
    predict(f4, xg),
    "`mdl`: `fam`, `nseg`, `lo`, `hi`, `Z` and `c", fixed = TRUE
  )
  expect_error(
    predict(gamfit(xg, rnorm(60)), matrix("a", 2, 2)),
    "`newx` must be a numeric matrix with the 2 c", fixed = TRUE
  )
  expect_error(
    predict(gamfit(xg, rnorm(60)), xg * 100),
    "column `x1` of `newx` lies outside the range", fixed = TRUE
  )
  expect_error(
    gamfit(x5, rnorm(30), lambda = c(1, 2, 3)),
    "`x` needs more rows than basis columns, 45.", fixed = TRUE
  )
  expect_error(
    gamfit(x5, rnorm(30), nseg = 500),
    "`nseg` must be between 1 and 100.", fixed = TRUE
  )
  expect_error(
    gamfit(x5, rnorm(30), fam = "nope"),
    "`fam` must be one of \"gaussian\", \"binomial\",", fixed = TRUE
  )
  expect_error(
    dnnfit(x5, rnorm(30), size = 0),
    "`size` must be between 1 and 1000.", fixed = TRUE
  )
  expect_error(
    dnnfit(x5, rnorm(30), w = rep(-1, 30)),
    "`w` must be at least 0.", fixed = TRUE
  )
  expect_error(
    dnnfit(x5, rnorm(3)),
    "`y` must have one value per row of `x`, 30.", fixed = TRUE
  )
  expect_error(
    dnnfit(x5, rnorm(30), wts = 1:3),
    "`wts` must have 51 values.", fixed = TRUE
  )
  f5 <- suppressWarnings(dnnfit(x5, rep(0:1, 15), fam = "binomial",
                              size = 2, maxit = 5))
  f5$mdl$lev <- "z"
  predict(f5, x5)
  suppressWarnings(predict(dnnfit(x5, rnorm(30), size = 2, maxit = 5), x5,
                           type = "class"))
  expect_error(
    svmkr(x5, y5, kernel = "nope"),
    "`kernel` must be one of \"radial\", \"linear\",", fixed = TRUE
  )
})

test_that("lists and raw bytes are refused in crimlab's words", {
  y <- c("a", "b", "c", "a")
  x <- data.frame(v = 1:4)
  expect_error(mxlgt(list(1, "a"), x, rand = "v"),
               "^mxlgt: `y` must be a vector of categories")
  expect_error(nstlgt(list(1, "a"), x, nest = list(a = "a")),
               "^nstlgt: `y` must be a vector of categories")
  for (bad in list(list(1, "a"), as.raw(1:2))) {
    expect_error(spcorr(bad, c(1, 2), v = y[1:2]),
                 "^spcorr: `x` and `y` must be numeric coordinates")
    expect_error(lnnidx(bad, c(1, 2)),
                 "^lnnidx: `x` and `y` must be numeric coordinates")
  }
})
