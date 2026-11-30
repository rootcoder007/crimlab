# Values of the disparity kernels are checked in C++ (src/t_disp.cpp); here
# what only R can show: labels, messages, the proofs and rmorie parity
# (rmorie's values stored in ref/disp.txt by dev/ref/disp.R, version named
# there).

test_that("vodtst and dyadrt label what they return", {
  r <- vodtst(c(w = 60, b = 40), c(w = 50, b = 50))
  expect_false("adj" %in% names(r))
  pop <- c(a = 800, b = 150, c = 50)
  r <- dyadrt(outer(pop, pop) * 0.002, pop)
  expect_identical(r[["off"]][2], "b")
  expect_identical(r[["vic"]][2], "a")
})

test_that("vodtst(level = ) gives Woolf's interval and the Wald test", {
  day <- c(w = 600, b = 400, a = 90)
  night <- c(w = 700, b = 300, a = 0.5 + 99.5)
  r <- vodtst(day, night, level = 0.9)
  # independent: the interaction of a Poisson log-linear model of the
  # four cells of each group and the reference has the same estimate and
  # Wald standard error (both are the log odds ratio of the table)
  for (g in c("b", "a")) {
    cnt <- c(day[["w"]], night[["w"]], day[[g]], night[[g]])
    grp <- factor(c(0, 0, 1, 1))
    dk <- factor(c(0, 1, 0, 1))
    f <- summary(stats::glm(cnt ~ grp * dk, family = stats::poisson(),
                            control = list(epsilon = 1e-12, maxit = 100)))
    b <- f$coefficients[4L, 1:2] * c(-1, 1)
    k <- match(g, r$group)
    expect_equal(log(r$ratio[k]), b[[1L]], tolerance = 1e-8)
    expect_equal(r$se[k], b[[2L]], tolerance = 1e-8)
    expect_equal(r$lo[k], exp(b[[1L]] - stats::qnorm(0.95) * b[[2L]]),
                 tolerance = 1e-8)
    expect_equal(r$p[k], 2 * stats::pnorm(-abs(b[[1L]]) / b[[2L]]),
                 tolerance = 1e-8)
  }
  # by hand: 1/600 + 1/400 + 1/700 + 1/300
  expect_equal(r$se[2], sqrt(1 / 600 + 1 / 400 + 1 / 700 + 1 / 300),
               tolerance = 1e-12)
  expect_true(all(is.na(unlist(r[1L, c("se", "lo", "hi", "p")]))))
  # shift is taken as known: the interval divided by its ratio
  s <- vodtst(day, night, shift = c(w = 1, b = 1.2, a = 1), level = 0.9)
  expect_equal(s$adjlo, r$lo / c(1, 1.2, 1), tolerance = 1e-12)
  expect_equal(s$adjhi, r$hi / c(1, 1.2, 1), tolerance = 1e-12)
  # no daylight stops: ratio 0, no interval
  z <- vodtst(c(x = 5, y = 0), c(x = 4, y = 3), level = 0.95)
  expect_true(is.na(z$se[2]))
  expect_true(is.na(z$lo[2]))
  # the one-table form gives the same
  t <- data.frame(night = night, day = day, row.names = names(day))
  expect_equal(vodtst(t, level = 0.9), r, tolerance = 1e-12)
  expect_named(vodtst(day, night),
               c("group", "ref", "shday", "shnight", "ratio", "sign"))
  expect_error(vodtst(day, night, level = 1), "`level` must be one number")
})

test_that("orrisk: the relative risk sits between 1 and the odds ratio", {
  # Crimlab.RelRisk.or_overstates; rr is formed in R
  for (or in c(0.05, 0.5, 1, 3, 400)) {
    for (q in c(0.01, 0.4, 0.99)) {
      for (s in c(0.02, 0.5, 0.9)) {
        r <- orrisk(or, q, s)
        expect_lte(abs(log(r[["rr"]])), abs(log(or)) + 1e-12)
      }
    }
  }
})

test_that("bad input stops in R with the argument named", {
  errs("vodtst", list(
    list("`day`", c(1, NA), c(1, 1)),
    list("`night`", c(1, 1), c(1, 0)),
    list("length 2", c(1, 1), c(1, 1, 1)),
    list("no daylight", c(0, 1), c(1, 1)),
    list("`ref`", c(1, 1), c(1, 1), ref = 3),
    list("names no group", c(a = 1, b = 1), c(1, 1), ref = "z"),
    list("`shift`", c(1, 1), c(1, 1), shift = c(1, -1))
  ))
  errs("orrisk", list(
    list("`or`", 0, 0.5, 0.5),
    list("`rate`", 2, 1, 0.5),
    list("`share`", 2, 0.5, 0)
  ))
  errs("outtst", list(
    list("at most 1", c(0.5, 1.5), 0.2),
    list("positive total", c(0.5, 0.6), 0.2, w = c(0, 0)),
    list("`q`", "a", 0.2)
  ))
  errs("dspbm", list(list("`contact`", c(1, 1), c(1, 0), c(1, 1))))
  errs("dyadrt", list(
    list("2 by 2", matrix(1, 2, 3), c(1, 1)),
    list("no offences", matrix(0, 2, 2), c(1, 1)),
    list("`count`", matrix(-1, 2, 2), c(1, 1))
  ))
})

test_that("proof names real theorems", {
  p <- proof()
  expect_true(all(c("vodtst", "orrisk", "outtst", "dspbm", "dyadrt", "gtmp",
                    "kinidx") %in% p[["fn"]]))
  expect_identical(nrow(proof("dspbm")), 2L)
  expect_error(proof("nope"), "no proof recorded")
  expect_error(proof(1), "function names")
  # every function proof() names is exported
  expect_true(all(p[["fn"]] %in% getNamespaceExports("crimlab")))
  for (k in seq_len(nrow(p))) {
    f <- system.file(p[["file"]][k], package = "crimlab")
    expect_true(nzchar(f), info = p[["file"]][k])
    src <- readLines(f, warn = FALSE)
    nm <- sub(".*\\.", "", p[["theorem"]][k])
    expect_true(any(grepl(paste0("^theorem ", nm, "\\b"), src)), info = nm)
    # the namespace in the file is the one proof() gives: opened whole, or
    # as a namespace opened inside the file's own
    ns <- sub("\\.[^.]*$", "", p[["theorem"]][k])
    inner <- sub(".*\\.", "", ns)
    outer <- sub("\\.[^.]*$", "", ns)
    whole <- any(src == paste("namespace", ns))
    nested <- any(src == paste("namespace", outer)) &&
      any(src == paste("namespace", inner))
    expect_true(whole || nested, info = ns)
  }
  expect_false(any(grepl("sorry", unlist(lapply(
    list.files(system.file("lean", package = "crimlab"), "\\.lean$",
               full.names = TRUE),
    readLines, warn = FALSE
  )), fixed = TRUE)))
})

test_that("results agree with rmorie", {
  ref <- refget("disp")
  day <- c(w = 600, b = 400)
  night <- c(w = 700, b = 300)
  # from rmorie's morie_veil_of_darkness(day, night)
  v <- vodtst(day, night)
  expect_equal(v[["ratio"]], ref$vod$ratio, tolerance = 1e-14)
  expect_equal(v[["shday"]], ref$vod$shday, tolerance = 1e-14)

  # from rmorie's morie_relative_risk_from_or(3, 0.4, 0.5)[["risks"]]
  r <- orrisk(3, 0.4, 0.5)
  # rmorie finds the root numerically; the closed form here is the reference
  expect_equal(unname(r[c("exposed", "unexposed", "rr")]), ref$orr,
               tolerance = 1e-6)

  g <- list(A = list(q = c(0.3, 0.9), w = c(1, 1), t = 0.5),
            B = list(q = 0.9, w = 1, t = 0.2))
  # from rmorie's morie_outcome_test(g)
  m <- ref$out
  for (k in seq_along(g)) {
    o <- outtst(g[[k]][["q"]], g[[k]][["t"]], g[[k]][["w"]])
    expect_equal(o[["stop"]], m$stop[k], tolerance = 1e-14)
    expect_equal(o[["hit"]], m$hit[k], tolerance = 1e-14)
  }

  pop <- c(a = 9000, b = 1000)
  con <- c(a = 900, b = 300)
  frc <- c(a = 9, b = 6)
  # from rmorie's morie_disparity_benchmark(pop, con, frc, reference = "a")
  d <- dspbm(pop, con, frc)
  expect_equal(d[["cd"]], ref$bm$cd, tolerance = 1e-14)
  expect_equal(d[["fd"]], ref$bm$fd, tolerance = 1e-14)
  expect_equal(d[["rd"]], ref$bm$rd, tolerance = 1e-14)

  pop <- c(A = 80000, B = 20000)
  # rmorie's morie_interracial_rates(c(A_on_A = 900, B_on_A = 200,
  #   A_on_B = 120, B_on_B = 300), pop)
  m <- ref$dy
  d <- dyadrt(matrix(c(900, 200, 120, 300), 2), pop)
  expect_identical(d[["off"]], m$off)
  expect_identical(d[["vic"]], m$vic)
  expect_equal(d[["rtoff"]], m$rtoff, tolerance = 1e-13)
  expect_equal(d[["rtpair"]], m$rtpair, tolerance = 1e-13)
  expect_equal(d[["nulloff"]], m$nulloff, tolerance = 1e-13)
  expect_equal(d[["ratio"]], m$ratio, tolerance = 1e-13)
})

test_that("text that is not UTF-8 is refused as the command line refuses it", {
  expect_error(dspbm(c(9, 1), c(3, 1), c(2, 1), ref = "\xff\xfe"),
               "^dspbm: `ref` holds text that is not valid UTF-8\\.$")
  expect_error(dspbm(c(9, 1), c(3, 1), c(2, 1), ref = factor("\xff")),
               "^dspbm: `ref` holds text that is not valid UTF-8\\.$")
  expect_identical(nrow(dspbm(c(a = 9, b = 1), c(a = 3, b = 1),
                              c(a = 2, b = 1), ref = "a")), 2L)
})
